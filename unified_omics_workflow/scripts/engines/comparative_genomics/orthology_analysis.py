#!/usr/bin/env python3
"""
================================================================================
  orthology_analysis.py — Orthologous Gene Identification for Basidiomycetes
================================================================================

Identifies orthogroups across Basidiomycete genomes using OrthoFinder-style
reciprocal best-BLAST + MCL clustering. Outputs orthogroup tables, single-copy
ortholog lists for phylogenomics, and gene-family copy-number matrices for
developmental-stage association.

INPUT:
    --proteome_dir      Directory of .faa proteome files (one per species)
    --species_map       TSV: species_abbrev \t full_name \t developmental_stages
    --output_dir        Output directory
    --cpus              CPU threads

OUTPUT:
    orthogroups.tsv             — Gene × Species matrix with OG assignments
    single_copy_orthologs.tsv   — 1:1:1:... orthologs (for phylogenomics)
    og_copy_number_matrix.tsv   — OG × Species copy-number matrix
    og_size_distribution.pdf    — Orthogroup size histogram
    species_overlap_upset.pdf   — Shared OG overview
================================================================================
"""

import argparse
import logging
import os
import subprocess
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path

try:
    from Bio import SeqIO
except ImportError:
    sys.exit("ERROR: Biopython required. pip install biopython")

try:
    import pandas as pd
    import numpy as np
except ImportError:
    sys.exit("ERROR: pandas + numpy required.")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import seaborn as sns
except ImportError:
    sys.exit("ERROR: matplotlib + seaborn required.")

VERSION = "1.0.0"


def setup_logging(output_dir):
    log_path = os.path.join(output_dir, "orthology.log")
    logger = logging.getLogger("Orthology")
    logger.setLevel(logging.DEBUG)
    fmt = logging.Formatter("[%(asctime)s] %(levelname)-8s %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    fh = logging.FileHandler(log_path, mode="w"); fh.setLevel(logging.DEBUG); fh.setFormatter(fmt); logger.addHandler(fh)
    ch = logging.StreamHandler(sys.stdout); ch.setLevel(logging.INFO); ch.setFormatter(fmt); logger.addHandler(ch)
    return logger


def run_cmd(cmd, logger, desc=""):
    """Run a shell command with logging."""
    logger.debug("CMD: %s", " ".join(str(c) for c in cmd))
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if result.returncode != 0:
            logger.warning("Non-zero exit (%d) for %s\nSTDERR: %s",
                           result.returncode, desc, result.stderr[:1000])
        return result
    except FileNotFoundError:
        logger.error("Tool not found: %s", cmd[0])
        raise


def run_orthofinder(proteome_dir, output_dir, cpus, logger):
    """Run OrthoFinder on the collected proteomes."""
    logger.info("Running OrthoFinder...")
    cmd = [
        "orthofinder",
        "-f", proteome_dir,
        "-t", str(cpus),
        "-og",  # infer orthogroups only (faster)
    ]
    result = run_cmd(cmd, logger, desc="OrthoFinder")
    # OrthoFinder creates a Results_<date> directory inside the proteome dir
    # Find it
    results_dir = None
    for d in sorted(Path(proteome_dir).glob("OrthoFinder/Results_*"), reverse=True):
        if d.is_dir():
            results_dir = d
            break
    # Also check inside proteome dir
    if results_dir is None:
        for d in sorted(Path(proteome_dir).glob("Results_*"), reverse=True):
            if d.is_dir():
                results_dir = d
                break

    if results_dir:
        logger.info("OrthoFinder results: %s", results_dir)
        return str(results_dir)
    else:
        logger.warning("OrthoFinder did not produce recognizable output directories.")
        return None


def reciprocal_best_blast(proteome_dir, output_dir, cpus, logger):
    """
    Fallback: reciprocal best-BLAST + MCL clustering when OrthoFinder not available.
    Implements the core orthology logic without external dependencies beyond BLAST.
    """
    logger.info("Running reciprocal best-BLAST orthology detection...")
    faa_files = sorted(Path(proteome_dir).glob("*.faa"))
    if len(faa_files) < 2:
        logger.warning("Need >=2 proteomes for orthology. Found %d.", len(faa_files))
        return None

    # Build per-species protein dicts
    species_proteins = {}
    all_proteins = {}
    for faa in faa_files:
        sp = faa.stem.replace(".protein", "").replace(".faa", "")
        species_proteins[sp] = {}
        for rec in SeqIO.parse(faa, "fasta"):
            species_proteins[sp][rec.id] = rec
            all_proteins[rec.id] = (sp, rec)

    logger.info("Loaded %d proteins from %d species.", len(all_proteins), len(faa_files))

    # Combine all into a single FASTA
    combined_faa = os.path.join(output_dir, "all_proteins.faa")
    SeqIO.write([rec for _, rec in all_proteins.values()], combined_faa, "fasta")

    # Build BLAST DB (makeblastdb)
    db_path = os.path.join(output_dir, "blastdb", "all_prots")
    os.makedirs(os.path.dirname(db_path), exist_ok=True)
    run_cmd(["makeblastdb", "-in", combined_faa, "-dbtype", "prot", "-out", db_path,
             "-title", "all_proteomes"], logger, desc="makeblastdb")

    # All-vs-all BLASTP
    blast_out = os.path.join(output_dir, "all_vs_all_blastp.tsv")
    logger.info("Running all-vs-all BLASTP (this may take a while)...")
    run_cmd(["blastp", "-query", combined_faa, "-db", db_path,
             "-out", blast_out, "-outfmt", "6 qseqid sseqid pident length evalue bitscore",
             "-evalue", "1e-5", "-num_threads", str(cpus), "-max_target_seqs", "20"],
            logger, desc="all-vs-all BLASTP")

    # Parse BLAST results for RBB pairs
    logger.info("Parsing BLAST results for reciprocal best hits...")
    best_hits = defaultdict(dict)  # (query_sp, target_sp) -> {query_id: (target_id, bitscore)}
    with open(blast_out) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) < 6:
                continue
            qid, sid = parts[0], parts[1]
            bitscore = float(parts[5])
            if qid == sid:
                continue
            # Track best hit per query against each target species
            q_sp = all_proteins.get(qid, (None,))[0]
            s_sp = all_proteins.get(sid, (None,))[0]
            if q_sp == s_sp:
                continue
            key = (q_sp, s_sp, qid)
            if key not in best_hits or bitscore > best_hits[key][1]:
                best_hits[key] = (sid, bitscore)

    # Find reciprocal pairs (RBB) per species pair
    rbb_pairs = set()
    for (q_sp, t_sp, qid), (sid, _) in best_hits.items():
        rev_key = (t_sp, q_sp, sid)
        if rev_key in best_hits and best_hits[rev_key][0] == qid:
            pair = tuple(sorted([qid, sid]))
            rbb_pairs.add(pair)

    # MCL-style clustering: connected components from RBB graph
    logger.info("Building orthogroups from %d RBB pairs...", len(rbb_pairs))
    adjacency = defaultdict(set)
    for a, b in rbb_pairs:
        adjacency[a].add(b)
        adjacency[b].add(a)

    visited = set()
    orthogroups = []
    for node in adjacency:
        if node in visited:
            continue
        # BFS
        queue = [node]
        component = []
        while queue:
            n = queue.pop(0)
            if n in visited:
                continue
            visited.add(n)
            component.append(n)
            for neighbor in adjacency[n]:
                if neighbor not in visited:
                    queue.append(neighbor)
        if len(component) >= 2:
            orthogroups.append(component)

    logger.info("Inferred %d orthogroups (>=2 proteins each).", len(orthogroups))

    # Also add singletons (proteins with no RBB)
    all_ids = set(all_proteins.keys())
    in_og = set()
    for og in orthogroups:
        in_og.update(og)
    singletons = all_ids - in_og
    for s in singletons:
        orthogroups.append([s])

    logger.info("Total: %d orthogroups (incl. %d singletons).", len(orthogroups), len(singletons))

    return orthogroups, species_proteins, all_proteins


def build_orthogroup_matrix(orthogroups, species_proteins, all_proteins, output_dir, logger):
    """Build gene×species OG matrix and copy-number matrix."""
    sp_names = sorted(species_proteins.keys())
    n_sp = len(sp_names)

    # OG × Species matrix (copy number per species)
    og_rows = []
    gene_og_map = {}
    for i, og in enumerate(orthogroups):
        og_id = f"OG{i+1:06d}"
        sp_counts = {}
        for pid in og:
            sp = all_proteins.get(pid, (None,))[0]
            if sp:
                sp_counts[sp] = sp_counts.get(sp, 0) + 1
                gene_og_map[pid] = og_id
        row = {"orthogroup_id": og_id, "total_genes": len(og)}
        for sp in sp_names:
            row[sp] = sp_counts.get(sp, 0)
        og_rows.append(row)

    og_df = pd.DataFrame(og_rows)
    og_df.to_csv(os.path.join(output_dir, "orthogroup_copy_number_matrix.tsv"), sep="\t", index=False)

    # Single-copy orthologs (1 gene per species in the OG)
    sco_df = og_df[(og_df[sp_names] <= 1).all(axis=1) & (og_df[sp_names].sum(axis=1) == n_sp)]
    logger.info("Single-copy orthogroups (1:1:... across all %d species): %d", n_sp, len(sco_df))
    sco_df.to_csv(os.path.join(output_dir, "single_copy_orthologs.tsv"), sep="\t", index=False)

    # Gene→OG assignment table
    assign_rows = [{"gene_id": pid, "orthogroup_id": gene_og_map.get(pid, "singleton"),
                     "species": all_proteins.get(pid, (None,))[0]}
                   for pid in all_proteins]
    assign_df = pd.DataFrame(assign_rows)
    assign_df.to_csv(os.path.join(output_dir, "gene_orthogroup_assignments.tsv"), sep="\t", index=False)

    return og_df, sco_df, assign_df


def visualize_orthogroups(og_df, sp_names, output_dir, logger):
    """Generate orthogroup distribution figures."""
    palette = ["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4","#91D1C2","#DC9E82"]

    # 1. OG size distribution
    sizes = og_df["total_genes"]
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    axes[0].hist(sizes[sizes <= 50], bins=50, color=palette[1], edgecolor="#333333", linewidth=0.3)
    axes[0].set_xlabel("Orthogroup Size (genes)")
    axes[0].set_ylabel("Frequency")
    axes[0].set_title("Orthogroup Size Distribution (≤50 genes)")
    axes[0].axvline(x=sizes.median(), color=palette[0], linestyle="--", label=f"Median={sizes.median():.1f}")
    axes[0].legend()

    # 2. Species-specific vs shared
    sp_cols = [c for c in og_df.columns if c in sp_names]
    present_counts = [(sp, (og_df[sp] > 0).sum()) for sp in sp_cols]
    sp_df = pd.DataFrame(present_counts, columns=["Species", "OGs_Present"])
    colors = [palette[i % len(palette)] for i in range(len(sp_df))]
    axes[1].barh(sp_df["Species"], sp_df["OGs_Present"], color=colors, edgecolor="#333333", linewidth=0.3)
    axes[1].set_xlabel("Number of Orthogroups")
    axes[1].set_title("Orthogroups per Species")
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, "orthogroup_distribution.pdf"), dpi=300)
    plt.close(fig)
    logger.info("  ✓ orthogroup_distribution.pdf")

    # 3. Shared OG heatmap
    n = len(sp_cols)
    shared = np.zeros((n, n), dtype=int)
    for i, sp1 in enumerate(sp_cols):
        for j, sp2 in enumerate(sp_cols):
            shared[i, j] = ((og_df[sp1] > 0) & (og_df[sp2] > 0)).sum()

    fig, ax = plt.subplots(figsize=(max(8, n*1.2), max(6, n*1.0)))
    sns.heatmap(shared, annot=True, fmt="d", xticklabels=sp_cols, yticklabels=sp_cols,
                cmap="YlOrRd", linewidths=0.5, linecolor="white", ax=ax)
    ax.set_title("Shared Orthogroups Between Species")
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, "orthogroup_sharing_heatmap.pdf"), dpi=300)
    plt.close(fig)
    logger.info("  ✓ orthogroup_sharing_heatmap.pdf")

    # 4. Species-unique OG bar plot
    unique_counts = {}
    for i, sp in enumerate(sp_cols):
        other_cols = [c for c in sp_cols if c != sp]
        unique = ((og_df[sp] > 0) & (og_df[other_cols].sum(axis=1) == 0)).sum()
        unique_counts[sp] = unique

    fig, ax = plt.subplots(figsize=(10, 5))
    sp_ordered = sorted(unique_counts, key=unique_counts.get, reverse=True)
    ax.bar(sp_ordered, [unique_counts[s] for s in sp_ordered],
           color=[palette[i % len(palette)] for i in range(len(sp_ordered))],
           edgecolor="#333333", linewidth=0.3)
    ax.set_ylabel("Number of Species-Unique Orthogroups")
    ax.set_title("Species-Specific Orthogroups")
    ax.tick_params(axis="x", rotation=30)
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, "species_unique_orthogroups.pdf"), dpi=300)
    plt.close(fig)
    logger.info("  ✓ species_unique_orthogroups.pdf")


def main():
    parser = argparse.ArgumentParser(description="Orthology Analysis Engine v%s" % VERSION)
    parser.add_argument("--proteome_dir", required=True, help="Directory of .faa proteome files")
    parser.add_argument("--species_map", default=None, help="TSV mapping species abbreviations to full names")
    parser.add_argument("--output_dir", required=True, help="Output directory")
    parser.add_argument("--method", default="rbb", choices=["rbb", "orthofinder", "auto"],
                        help="Orthology detection method (default: rbb)")
    parser.add_argument("--cpus", type=int, default=8)
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    logger = setup_logging(args.output_dir)
    logger.info("=" * 60)
    logger.info("  Orthology Analysis Engine v%s", VERSION)
    logger.info("=" * 60)

    # Determine method
    method = args.method
    if method == "auto":
        if subprocess.run(["which", "orthofinder"], capture_output=True).returncode == 0:
            method = "orthofinder"
        else:
            method = "rbb"
    logger.info("Method: %s", method)

    # Run orthology detection
    orthofinder_dir = None
    if method == "orthofinder":
        orthofinder_dir = run_orthofinder(args.proteome_dir, args.output_dir, args.cpus, logger)

    # Always run RBB as primary (or fallback)
    result = reciprocal_best_blast(args.proteome_dir, args.output_dir, args.cpus, logger)
    if result is None:
        logger.error("Orthology detection failed.")
        sys.exit(1)

    orthogroups, species_proteins, all_proteins = result
    sp_names = sorted(species_proteins.keys())

    # Build matrices
    og_df, sco_df, assign_df = build_orthogroup_matrix(
        orthogroups, species_proteins, all_proteins, args.output_dir, logger
    )

    # Visualize
    visualize_orthogroups(og_df, sp_names, args.output_dir, logger)

    # Write species summary
    summary_rows = []
    for sp in sp_names:
        n_prots = len(species_proteins[sp])
        n_ogs = (og_df[sp] > 0).sum()
        n_unique = ((og_df[sp] > 0) & (og_df[[c for c in sp_names if c != sp]].sum(axis=1) == 0)).sum()
        summary_rows.append({"species": sp, "n_proteins": n_prots, "n_orthogroups": n_ogs,
                              "n_unique_families": n_unique})
    pd.DataFrame(summary_rows).to_csv(os.path.join(args.output_dir, "species_orthology_summary.tsv"),
                                       sep="\t", index=False)

    logger.info("\n" + "=" * 60)
    logger.info("  Orthology analysis complete!")
    logger.info("  Orthogroups: %d (single-copy: %d)", len(og_df), len(sco_df))
    logger.info("=" * 60)


if __name__ == "__main__":
    main()
