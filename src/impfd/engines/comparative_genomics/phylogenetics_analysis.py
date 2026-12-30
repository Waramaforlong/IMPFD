#!/usr/bin/env python3
"""
================================================================================
  phylogenetics_analysis.py — Phylogenomic Tree Construction for Basidiomycetes
================================================================================

Builds species trees from single-copy ortholog concatenation and gene-family
trees for each orthogroup with expansion/contraction analysis.

INPUT:
    --proteome_dir      Directory of proteome .faa files
    --orthogroups_tsv   Orthogroup copy-number matrix from orthology_analysis.py
    --single_copy_tsv   Single-copy ortholog list
    --output_dir        Output directory
    --cpus              CPU threads

METHOD:
    1. Extract single-copy ortholog protein sequences
    2. MAFFT alignment per OG
    3. Trimalign (gap threshold)
    4. Concatenate into supermatrix
    5. IQ-TREE (ModelFinder + ultrafast bootstrap)
    6. Visualize tree with ete3

OUTPUT:
    species_tree.pdf / .nwk     — ML species tree
    gene_trees/                  — Per-OG gene trees
    og_expansion_contraction.tsv — Gene family dynamics
================================================================================
"""

import argparse
import logging
import os
import re
import subprocess
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path

try:
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
except ImportError:
    sys.exit("ERROR: Biopython required.")

try:
    import pandas as pd
    import numpy as np
except ImportError:
    sys.exit("ERROR: pandas + numpy required.")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit("ERROR: matplotlib required.")

try:
    from ete3 import Tree, TreeStyle, NodeStyle, TextFace, CircleFace, faces
    HAS_ETE3 = True
except ImportError:
    HAS_ETE3 = False

VERSION = "1.0.0"


def setup_logging(output_dir):
    log_path = os.path.join(output_dir, "phylogenetics.log")
    logger = logging.getLogger("Phylogenetics")
    logger.setLevel(logging.DEBUG)
    fmt = logging.Formatter("[%(asctime)s] %(levelname)-8s %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    for handler in [logging.FileHandler(log_path, mode="w"), logging.StreamHandler(sys.stdout)]:
        handler.setLevel(logging.DEBUG if isinstance(handler, logging.FileHandler) else logging.INFO)
        handler.setFormatter(fmt)
        logger.addHandler(handler)
    return logger


def run_cmd(cmd, logger, desc="", check=False):
    logger.debug("CMD: %s", " ".join(str(c) for c in cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        logger.warning("Non-zero exit for %s: %s", desc, result.stderr[:500])
    return result


def tool_available(name):
    return subprocess.run(["which", name], capture_output=True).returncode == 0


def extract_single_copy_sequences(sco_tsv, proteome_dir, output_dir, logger):
    """Extract FASTA sequences for single-copy orthologs, one file per OG."""
    logger.info("Extracting single-copy ortholog sequences...")
    sco_df = pd.read_csv(sco_tsv, sep="\t")
    sp_cols = [c for c in sco_df.columns if c not in ("orthogroup_id", "total_genes")]

    # Load proteomes
    proteomes = {}
    for faa in sorted(Path(proteome_dir).glob("*.faa")):
        sp_match = None
        for sp in sp_cols:
            if sp.lower() in faa.stem.lower():
                sp_match = sp
                break
        if sp_match is None:
            sp_match = faa.stem.replace(".protein", "").replace(".faa", "")
        proteomes[sp_match] = SeqIO.to_dict(SeqIO.parse(faa, "fasta"))
    logger.info("Loaded proteomes: %s", list(proteomes.keys()))

    # Also check orthogroup assignments
    assign_file = os.path.join(os.path.dirname(sco_tsv), "gene_orthogroup_assignments.tsv")
    gene_to_og = {}
    protein_to_species = {}
    if os.path.isfile(assign_file):
        assign_df = pd.read_csv(assign_file, sep="\t")
        for _, row in assign_df.iterrows():
            gene_to_og[row["gene_id"]] = row.get("orthogroup_id", "")
            protein_to_species[row["gene_id"]] = row.get("species", "")

    # Write one FASTA per single-copy OG
    sco_dir = os.path.join(output_dir, "single_copy_alignments")
    os.makedirs(sco_dir, exist_ok=True)

    selected_ogs = sco_df["orthogroup_id"].tolist()[:100]  # Cap at 100 for speed
    n_written = 0
    for og_id in selected_ogs:
        # Get genes in this OG from the copy-number matrix
        proteins_in_og = []
        for sp in sp_cols:
            if gene_to_og:
                # Use assignments file
                sp_genes = [g for g, og in gene_to_og.items()
                           if og == og_id and protein_to_species.get(g) == sp]
            else:
                sp_genes = []

            if sp_genes:
                pid = sp_genes[0]  # Take first if multiple
            else:
                continue

            # Find in proteome
            found = False
            for sp_key, prots in proteomes.items():
                if sp_key.lower() in sp.lower() or sp.lower() in sp_key.lower():
                    if pid in prots:
                        rec = prots[pid]
                        rec.id = sp  # Rename to species abbreviation
                        rec.description = ""
                        proteins_in_og.append(rec)
                        found = True
                        break
            if not found:
                # Try direct lookup
                for sp_key, prots in proteomes.items():
                    if pid in prots:
                        rec = prots[pid]
                        rec.id = sp_key
                        rec.description = ""
                        proteins_in_og.append(rec)
                        break

        if len(proteins_in_og) >= 3:  # 3+ taxa is the minimum for a meaningful tree
            og_fasta = os.path.join(sco_dir, f"{og_id}.fasta")
            SeqIO.write(proteins_in_og, og_fasta, "fasta")
            n_written += 1

    logger.info("Wrote %d single-copy OG FASTA files.", n_written)
    return sco_dir, selected_ogs[:n_written]


def run_mafft_alignments(sco_dir, output_dir, cpus, logger):
    """Align each single-copy OG with MAFFT."""
    logger.info("Running MAFFT alignments...")
    aln_dir = os.path.join(output_dir, "alignments")
    os.makedirs(aln_dir, exist_ok=True)

    fasta_files = sorted(Path(sco_dir).glob("*.fasta"))
    n_done = 0
    for faa in fasta_files:
        aln_out = os.path.join(aln_dir, faa.name)
        if os.path.isfile(aln_out) and os.path.getsize(aln_out) > 0:
            n_done += 1
            continue
        result = subprocess.run(
            ["mafft", "--auto", "--thread", str(min(cpus, 4)), str(faa)],
            capture_output=True, text=True
        )
        with open(aln_out, "w") as fh:
            fh.write(result.stdout)
        n_done += 1
    logger.info("Aligned %d OG FASTA files.", n_done)
    return aln_dir


def trim_alignments(aln_dir, output_dir, gap_threshold=0.8, logger=None):
    """Trim alignment columns with >gap_threshold gaps."""
    logger.info("Trimming alignments (gap threshold: %.1f)...", gap_threshold)
    trim_dir = os.path.join(output_dir, "alignments_trimmed")
    os.makedirs(trim_dir, exist_ok=True)

    for aln_file in sorted(Path(aln_dir).glob("*.fasta")):
        records = list(SeqIO.parse(aln_file, "fasta"))
        if not records or len(records) < 3:
            continue
        aln_len = len(records[0].seq)
        n_seqs = len(records)
        keep_cols = []
        for i in range(aln_len):
            gap_frac = sum(1 for r in records if r.seq[i] == "-") / n_seqs
            if gap_frac <= gap_threshold:
                keep_cols.append(i)

        trimmed = []
        for r in records:
            new_seq = "".join(r.seq[i] for i in keep_cols)
            trimmed.append(SeqRecord(Seq(new_seq), id=r.id, description=""))

        SeqIO.write(trimmed, os.path.join(trim_dir, aln_file.name), "fasta")

    n_trimmed = len(list(Path(trim_dir).glob("*.fasta")))
    logger.info("Trimmed %d alignments.", n_trimmed)
    return trim_dir


def concatenate_supermatrix(trim_dir, output_dir, logger):
    """Concatenate trimmed alignments into a supermatrix."""
    logger.info("Concatenating supermatrix...")
    aln_files = sorted(Path(trim_dir).glob("*.fasta"))

    aln_records = []
    for aln_file in aln_files:
        records = list(SeqIO.parse(aln_file, "fasta"))
        if records:
            aln_records.append((aln_file.stem, records))

    species_seqs = defaultdict(list)
    total_len = 0
    partitions = []

    for name, records in aln_records:
        aln_len = len(records[0].seq)
        partitions.append((name, total_len + 1, total_len + aln_len))
        total_len += aln_len
        present = {rec.id: str(rec.seq) for rec in records}
        for sp in species_seqs:
            if sp not in present:
                species_seqs[sp].append("-" * aln_len)
        for sp, seq in present.items():
            # Species first seen in this partition need gaps for earlier ones
            if sp not in species_seqs:
                species_seqs[sp] = [
                    "-" * (p[2] - p[1] + 1) for p in partitions[:-1]]
            species_seqs[sp].append(seq)

    # Write supermatrix
    supermatrix_file = os.path.join(output_dir, "supermatrix.fasta")
    with open(supermatrix_file, "w") as fh:
        for sp, seqs in sorted(species_seqs.items()):
            concat_seq = "".join(seqs)
            fh.write(f">{sp}\n")
            for i in range(0, len(concat_seq), 60):
                fh.write(concat_seq[i:i+60] + "\n")

    # Write partition file for IQ-TREE
    part_file = os.path.join(output_dir, "partitions.nex")
    with open(part_file, "w") as fh:
        fh.write("#nexus\nbegin sets;\n")
        for name, start, end in partitions:
            fh.write(f"  charset {name} = {start}-{end};\n")
        fh.write("end;\n")

    logger.info("Supermatrix: %d species × %d aa positions × %d partitions.",
                len(species_seqs), total_len, len(partitions))
    return supermatrix_file, part_file


def run_iqtree(supermatrix, partitions, output_dir, cpus, logger):
    """Run IQ-TREE with ModelFinder + ultrafast bootstrap."""
    logger.info("Running IQ-TREE phylogenomic inference...")
    prefix = os.path.join(output_dir, "species_tree")

    n_taxa = len(list(SeqIO.parse(supermatrix, "fasta")))
    cmd = [
        "iqtree2" if tool_available("iqtree2") else "iqtree",
        "-s", supermatrix,
        "-p", partitions,
        "-m", "MFP",          # ModelFinder Plus
    ]
    if n_taxa >= 4:
        cmd += ["-B", "1000"]  # Ultrafast bootstrap needs >=4 sequences
    else:
        logger.info("Only %d taxa; running ML tree without bootstrap.", n_taxa)
    cmd += ["-nt", str(cpus), "-pre", prefix, "-redo"]
    run_cmd(cmd, logger, desc="IQ-TREE")

    treefile = prefix + ".treefile"
    if os.path.isfile(treefile):
        logger.info("Species tree: %s", treefile)
        return treefile
    else:
        logger.warning("IQ-TREE did not produce a tree file.")
        return None


def visualize_tree(treefile, output_dir, logger):
    """Render a beautiful phylogenetic tree with ete3."""
    if not treefile or not os.path.isfile(treefile):
        return

    if not HAS_ETE3:
        logger.warning("ete3 not installed — basic matplotlib tree placeholder.")
        _render_placeholder_tree(treefile, output_dir)
        return

    logger.info("Rendering species tree with ete3...")
    # ete3 renders through Qt; force the headless backend so it works over SSH
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    try:
        t = Tree(treefile)
        # Style
        ts = TreeStyle()
        ts.mode = "r"  # rectangular
        ts.show_leaf_name = True
        ts.show_branch_length = True
        ts.show_branch_support = True
        ts.min_leaf_separation = 10
        ts.branch_vertical_margin = 15
        ts.title.add_face(TextFace("Basidiomycete Species Phylogeny (IQ-TREE ML)",
                                    fsize=14, fgcolor="#2D2D2D"), column=0)

        # Style nodes
        for n in t.traverse():
            nstyle = NodeStyle()
            nstyle["size"] = 0
            nstyle["fgcolor"] = "#333333"
            if n.is_leaf():
                nstyle["fgcolor"] = "#E64B35"
                nstyle["size"] = 6
            n.set_style(nstyle)

        # Add bootstrap support labels
        for n in t.traverse():
            if not n.is_leaf() and n.support > 0:
                face = TextFace(f"{int(n.support)}", fsize=8, fgcolor="#4DBBD5",
                                fstyle="italic")
                n.add_face(face, column=0, position="branch-top")

        img_path = os.path.join(output_dir, "species_tree.pdf")
        t.render(img_path, tree_style=ts, dpi=300, units="mm", w=250, h=200)
        logger.info("  ✓ species_tree.pdf")
    except Exception as exc:
        logger.warning("ete3 tree rendering failed: %s", exc)
        _render_placeholder_tree(treefile, output_dir)


def _render_placeholder_tree(treefile, output_dir):
    """Headless matplotlib tree drawing (fallback when ete3 cannot render)."""
    try:
        from Bio import Phylo
        tree = Phylo.read(treefile, "newick")
        fig, ax = plt.subplots(figsize=(12, 8))
        Phylo.draw(tree, axes=ax, do_show=False)
        ax.set_title("Species Phylogeny (IQ-TREE ML)")
        fig.savefig(os.path.join(output_dir, "species_tree.pdf"), dpi=300,
                    bbox_inches="tight")
        plt.close(fig)
    except Exception:
        pass


def gene_family_expansion_analysis(og_tsv, sp_names, sco_df, output_dir, logger):
    """Analyze orthogroup expansion/contraction patterns across species."""
    logger.info("Analyzing gene family expansion/contraction...")
    og_df = pd.read_csv(og_tsv, sep="\t")

    # For each OG, compute copy-number deviation from mean
    cn_cols = [c for c in og_df.columns if c in sp_names]
    cn_data = og_df[cn_cols].values
    cn_mean = cn_data.mean(axis=1, keepdims=True)
    cn_mean[cn_mean == 0] = 1
    cn_deviation = (cn_data - cn_mean) / cn_mean

    deviation_df = pd.DataFrame(cn_deviation, columns=cn_cols)
    deviation_df["orthogroup_id"] = og_df["orthogroup_id"]

    # Count expanded families (>2x mean) per species
    expansion_counts = {}
    for sp in cn_cols:
        n_expanded = (deviation_df[sp] > 2.0).sum()
        n_contracted = (deviation_df[sp] < -0.5).sum()
        expansion_counts[sp] = {"expanded": int(n_expanded), "contracted": int(n_contracted)}

    # Plot
    palette = ["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4","#91D1C2"]
    fig, ax = plt.subplots(figsize=(12, 6))
    species_list = sorted(expansion_counts.keys())
    x = range(len(species_list))
    width = 0.35
    expanded_vals = [expansion_counts[s]["expanded"] for s in species_list]
    contracted_vals = [expansion_counts[s]["contracted"] for s in species_list]

    ax.bar([i - width/2 for i in x], expanded_vals, width, label="Expanded (>2× mean)",
           color=palette[0], edgecolor="#333333", linewidth=0.3)
    ax.bar([i + width/2 for i in x], contracted_vals, width, label="Contracted (<0.5× mean)",
           color=palette[1], edgecolor="#333333", linewidth=0.3)
    ax.set_xticks(x)
    ax.set_xticklabels(species_list, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("Number of Orthogroups")
    ax.set_title("Gene Family Expansion and Contraction Across Basidiomycetes")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, "gene_family_expansion.pdf"), dpi=300)
    plt.close(fig)
    logger.info("  ✓ gene_family_expansion.pdf")

    # Write deviation matrix
    deviation_df.to_csv(os.path.join(output_dir, "og_expansion_contraction.tsv"), sep="\t", index=False)
    return deviation_df


def main():
    parser = argparse.ArgumentParser(description="Phylogenomics Analysis Engine v%s" % VERSION)
    parser.add_argument("--proteome_dir", required=True)
    parser.add_argument("--orthogroups_tsv", default=None)
    parser.add_argument("--single_copy_tsv", default=None)
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--cpus", type=int, default=8)
    parser.add_argument("--max_ogs", type=int, default=100, help="Max single-copy OGs to use")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    logger = setup_logging(args.output_dir)
    logger.info("=" * 60)
    logger.info("  Phylogenomics Analysis Engine v%s", VERSION)
    logger.info("=" * 60)

    # Auto-detect orthogroup files
    if args.orthogroups_tsv is None:
        candidates = [
            os.path.join(args.output_dir, "..", "orthogroups", "orthogroup_copy_number_matrix.tsv"),
            os.path.join(args.output_dir, "orthogroup_copy_number_matrix.tsv"),
        ]
        for c in candidates:
            if os.path.isfile(c):
                args.orthogroups_tsv = c
                break
    if args.single_copy_tsv is None:
        candidates = [
            os.path.join(args.output_dir, "..", "orthogroups", "single_copy_orthologs.tsv"),
            os.path.join(args.output_dir, "single_copy_orthologs.tsv"),
        ]
        for c in candidates:
            if os.path.isfile(c):
                args.single_copy_tsv = c
                break

    # Check tools
    required = ["mafft"]
    for tool in required:
        if not tool_available(tool):
            logger.error("Missing required tool: %s", tool)
            sys.exit(1)

    sp_names = sorted([f.stem.replace(".protein","").replace(".faa","")
                       for f in Path(args.proteome_dir).glob("*.faa")])

    # If SCO file exists, do full phylogenomics
    if args.single_copy_tsv and os.path.isfile(args.single_copy_tsv):
        sco_dir, og_list = extract_single_copy_sequences(
            args.single_copy_tsv, args.proteome_dir, args.output_dir, logger
        )
        aln_dir = run_mafft_alignments(sco_dir, args.output_dir, args.cpus, logger)
        trim_dir = trim_alignments(aln_dir, args.output_dir, logger=logger)
        supermatrix, partitions = concatenate_supermatrix(trim_dir, args.output_dir, logger)
        taxa = list(SeqIO.parse(supermatrix, "fasta"))
        if len(taxa) >= 3 and len(taxa[0].seq) > 0:
            treefile = run_iqtree(supermatrix, partitions, args.output_dir, args.cpus, logger)
            visualize_tree(treefile, args.output_dir, logger)
        else:
            logger.warning("Supermatrix has %d taxa and %d sites; need >=3 taxa "
                           "with aligned positions. Skipping species tree.",
                           len(taxa), len(taxa[0].seq) if taxa else 0)

    # Expansion analysis (always run if OG matrix exists)
    if args.orthogroups_tsv and os.path.isfile(args.orthogroups_tsv):
        sco_df = pd.read_csv(args.single_copy_tsv, sep="\t") if args.single_copy_tsv and os.path.isfile(args.single_copy_tsv) else pd.DataFrame()
        gene_family_expansion_analysis(args.orthogroups_tsv, sp_names, sco_df, args.output_dir, logger)

    logger.info("\n" + "=" * 60)
    logger.info("  Phylogenomics analysis complete!")
    logger.info("=" * 60)


if __name__ == "__main__":
    main()
