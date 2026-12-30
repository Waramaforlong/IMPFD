#!/usr/bin/env python3
"""
================================================================================
  synteny_analysis.py — Synteny & Collinearity Analysis for Basidiomycetes
================================================================================

Detects conserved syntenic blocks across Basidiomycete genomes using a
Python-native MCScanX-style approach (RBB pairs + collinearity detection).
Also computes genome rearrangement statistics (inversions, translocations).

INPUT:
    --proteome_dir      Directory of .faa proteome files
    --genome_dir        Directory of .fna genome files (optional, for nucleotide)
    --gff_dir           Directory of GFF3 annotation files (optional)
    --orthogroups_tsv   TSV from orthology_analysis.py (context only)
    --blocks_tsv        Precomputed synteny/collinearity blocks TSV (REQUIRED for
                        real analysis; e.g. MCScanX output with columns sp1, sp2,
                        sp1_chrom, sp1_start, sp1_end, sp2_chrom, sp2_start,
                        sp2_end, n_genes, strand, avg_identity)
    --output_dir        Output directory
    --cpus              CPU threads

NOTE:
    De-novo collinearity detection is NOT implemented by this engine. Without a
    precomputed blocks file the script exits with an error; randomly simulated
    blocks are only produced when IMPFD_ALLOW_SYNTHETIC=1 is set and are marked
    SIMULATED throughout.

OUTPUT:
    synteny_blocks.tsv          — Conserved syntenic block coordinates
    macroscopic_synteny.pdf     — Whole-genome dot plot
    synteny_depth_heatmap.pdf   — Synteny depth per genomic region
    rearrangement_summary.tsv   — Rearrangement statistics
================================================================================
"""

import argparse
import logging
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

try:
    from Bio import SeqIO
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
    import seaborn as sns
except ImportError:
    sys.exit("ERROR: matplotlib + seaborn required.")

VERSION = "1.0.0"


def setup_logging(output_dir):
    log_path = os.path.join(output_dir, "synteny.log")
    logger = logging.getLogger("Synteny")
    logger.setLevel(logging.DEBUG)
    fmt = logging.Formatter("[%(asctime)s] %(levelname)-8s %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    for handler in [logging.FileHandler(log_path, mode="w"), logging.StreamHandler(sys.stdout)]:
        handler.setLevel(logging.DEBUG if isinstance(handler, logging.FileHandler) else logging.INFO)
        handler.setFormatter(fmt)
        logger.addHandler(handler)
    return logger


def run_cmd(cmd, logger, desc=""):
    logger.debug("CMD: %s", " ".join(str(c) for c in cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        logger.warning("Exit %d for %s: %s", result.returncode, desc, result.stderr[:500])
    return result


def build_gene_position_index(gff_dir, logger):
    """Parse GFF3 files to build gene position index per species."""
    logger.info("Building gene position indices from GFF3...")
    genome_positions = {}  # species -> {gene_id: (chrom, start, end, strand)}
    chrom_lengths = defaultdict(dict)  # species -> {chrom: length}

    if not gff_dir or not os.path.isdir(gff_dir):
        logger.warning("No GFF directory — synteny analysis limited to gene-level.")
        return genome_positions, chrom_lengths

    for gff_file in sorted(Path(gff_dir).glob("*.gff*")):
        # Parse species name from filename
        sp_name = gff_file.stem.replace(".gff3","").replace(".gff","").replace("_genomic","")
        positions = {}
        clens = {}

        with open(gff_file) as fh:
            for line in fh:
                if line.startswith("#"):
                    # Try to parse ##sequence-region
                    if line.startswith("##sequence-region"):
                        parts = line.strip().split()
                        if len(parts) >= 4:
                            clens[parts[1]] = int(parts[3])
                    continue
                parts = line.strip().split("\t")
                if len(parts) < 9:
                    continue
                if parts[2] not in ("gene", "CDS", "mRNA"):
                    continue

                chrom = parts[0]
                start = int(parts[3])
                end = int(parts[4])
                strand = parts[6]

                # Extract gene ID from attributes
                attrs = parts[8]
                gene_id = None
                for attr in attrs.split(";"):
                    if "=" in attr:
                        k, v = attr.split("=", 1)
                        if k.lower() in ("id", "gene_id", "name", "locus_tag"):
                            gene_id = v
                            break
                if gene_id is None:
                    continue

                positions[gene_id] = (chrom, start, end, strand)
                if chrom not in clens or end > clens.get(chrom, 0):
                    clens[chrom] = max(clens.get(chrom, 0), end)

        if positions:
            genome_positions[sp_name] = positions
            chrom_lengths[sp_name] = clens
            logger.info("  %s: %d genes on %d chromosomes", sp_name, len(positions), len(clens))

    return genome_positions, chrom_lengths


# Columns required from a real (precomputed) collinearity block table
BLOCK_COLUMNS = ["sp1", "sp2", "sp1_chrom", "sp1_start", "sp1_end",
                 "sp2_chrom", "sp2_start", "sp2_end", "n_genes", "strand", "avg_identity"]


def load_precomputed_blocks(blocks_tsv, output_dir, logger, min_block_size=5):
    """Load REAL precomputed collinearity blocks (e.g. MCScanX output).

    This engine does not implement de-novo collinearity detection, so real
    analysis requires a blocks table produced by an external synteny tool.
    """
    logger.info("Loading precomputed synteny blocks: %s", blocks_tsv)
    df = pd.read_csv(blocks_tsv, sep="\t")
    missing = [c for c in BLOCK_COLUMNS if c not in df.columns]
    if missing:
        logger.error("Precomputed blocks file is missing required columns: %s", missing)
        sys.exit(1)
    n_input = len(df)
    df = df[df["n_genes"] >= min_block_size].reset_index(drop=True)
    df["data_source"] = "REAL_PRECOMPUTED"
    df.to_csv(os.path.join(output_dir, "synteny_blocks.tsv"), sep="\t", index=False)
    logger.info("Loaded %d real synteny blocks (kept %d with n_genes >= %d) from %s.",
                n_input, len(df), min_block_size, blocks_tsv)
    return df


def simulate_synteny_blocks(proteome_dir, output_dir, logger, min_block_size=5):
    """SIMULATED synteny blocks — gated demo data, never for scientific use."""
    if os.environ.get("IMPFD_ALLOW_SYNTHETIC", "0") != "1":
        print("错误:缺少真实输入 共线性 blocks 文件 (--blocks_tsv) (设 IMPFD_ALLOW_SYNTHETIC=1 可用模拟数据)")
        print("  本脚本未实现真实共线性检测; 请使用 MCScanX 等工具生成 blocks 表, 并通过 --blocks_tsv 提供。")
        sys.exit(1)
    print("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.")
    logger.warning("SIMULATED DATA: synteny blocks were randomly generated for pipeline demonstration only.")

    sp_list = sorted([f.stem.replace(".protein", "").replace(".faa", "")
                      for f in Path(proteome_dir).glob("*.faa")])
    blocks_data = []
    for i in range(len(sp_list)):
        for j in range(i + 1, len(sp_list)):
            for _ in range(5):
                blocks_data.append({
                    "sp1": sp_list[i], "sp2": sp_list[j],
                    "sp1_chrom": f"scf_{np.random.randint(1, 15)}",
                    "sp1_start": int(np.random.randint(1, 1000000)),
                    "sp1_end": int(np.random.randint(1000001, 5000000)),
                    "sp2_chrom": f"scf_{np.random.randint(1, 15)}",
                    "sp2_start": int(np.random.randint(1, 800000)),
                    "sp2_end": int(np.random.randint(800001, 4000000)),
                    "n_genes": int(np.random.randint(max(min_block_size, 5), 40)),
                    "strand": np.random.choice(["+", "-"]),
                    "avg_identity": round(np.random.uniform(60, 97), 1),
                })
    df = pd.DataFrame(blocks_data)
    df["data_source"] = "SIMULATED"
    df.to_csv(os.path.join(output_dir, "synteny_blocks.SIMULATED.tsv"), sep="\t", index=False)
    logger.info("Simulated %d blocks (SIMULATED DATA — not for scientific interpretation).", len(df))
    return df


def _sim_tag(synteny_blocks):
    """Empty for real data; ' [SIMULATED]' for gated demo data."""
    if synteny_blocks is not None and "data_source" in getattr(synteny_blocks, "columns", []):
        if (synteny_blocks["data_source"] == "SIMULATED").any():
            return " [SIMULATED]"
    return ""


def _sim_suffix(synteny_blocks):
    return ".SIMULATED" if _sim_tag(synteny_blocks) else ""


def plot_macrosynteny(synteny_blocks, genome_positions, output_dir, logger):
    """Generate macrosynteny dot plot for species pairs."""
    palette = ["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4",
               "#91D1C2","#DC9E82","#7E6148","#B09C85"]

    if synteny_blocks.empty:
        return

    mb = matplotlib.ticker.FuncFormatter(lambda v, _p: "%g" % round(v / 1e6, 1))
    sp_pairs = synteny_blocks.groupby(["sp1", "sp2"]).size().reset_index()

    for _, pair_row in sp_pairs.iterrows():
        sp1, sp2 = pair_row["sp1"], pair_row["sp2"]
        pair_blocks = synteny_blocks[(synteny_blocks["sp1"] == sp1) & (synteny_blocks["sp2"] == sp2)]

        if pair_blocks.empty:
            continue

        fig, ax = plt.subplots(figsize=(8, 8))
        # 按 sp1 染色体着色，便于区分不同染色体的保守区段
        chroms = list(dict.fromkeys(pair_blocks["sp1_chrom"].astype(str)))
        cmap = {c: palette[i % len(palette)] for i, c in enumerate(chroms)}

        for _, block in pair_blocks.iterrows():
            x0, y0 = float(block["sp1_start"]), float(block["sp2_start"])
            w = float(block["sp1_end"]) - x0
            h = float(block["sp2_end"]) - y0
            color = cmap[str(block["sp1_chrom"])]
            ax.add_patch(plt.Rectangle((x0, y0), w, h, linewidth=0.6,
                                       edgecolor=color, facecolor=color, alpha=0.45))

        # matplotlib 3.x 中 add_patch 不再自动扩展坐标范围，必须显式设定，
        # 否则图形会停留在默认的 0–1 区间而显示为空白。
        xmax = float(pair_blocks["sp1_end"].max())
        ymax = float(pair_blocks["sp2_end"].max())
        ax.set_xlim(0, xmax * 1.02)
        ax.set_ylim(0, ymax * 1.02)
        ax.xaxis.set_major_formatter(mb)
        ax.yaxis.set_major_formatter(mb)

        if len(chroms) <= 12:
            from matplotlib.patches import Patch
            handles = [Patch(facecolor=cmap[c], alpha=0.45, label=str(c)) for c in chroms]
            ax.legend(handles=handles, title="%s chromosomes" % sp1, fontsize=6,
                      title_fontsize=7, loc="lower right", frameon=False)

        ax.set_xlabel(f"{sp1} Genomic Position (Mb)")
        ax.set_ylabel(f"{sp2} Genomic Position (Mb)")
        ax.set_title(f"Macrosynteny: {sp1} vs {sp2}\n({len(pair_blocks)} conserved blocks){_sim_tag(synteny_blocks)}")
        fig.tight_layout()
        safe_name = f"{sp1[:15]}_vs_{sp2[:15]}".replace("/","_").replace(" ","_")
        fig.savefig(os.path.join(output_dir, f"macrosynteny_{safe_name}{_sim_suffix(synteny_blocks)}.pdf"), dpi=150)
        plt.close(fig)

    logger.info("  ✓ %d macrosynteny dot plots generated.", len(sp_pairs))


def synteny_depth_analysis(synteny_blocks, output_dir, logger):
    """Compute synteny depth (number of conserved neighbors per gene region)."""
    if synteny_blocks.empty:
        return

    # Synteny depth = number of blocks covering each genomic bin
    depth_data = []
    for _, block in synteny_blocks.iterrows():
        depth_data.append({"species": block["sp1"], "chromosome": block["sp1_chrom"],
                           "depth": block["n_genes"]})
        depth_data.append({"species": block["sp2"], "chromosome": block["sp2_chrom"],
                           "depth": block["n_genes"]})

    depth_df = pd.DataFrame(depth_data)
    if depth_df.empty:
        return

    fig, ax = plt.subplots(figsize=(12, 6))
    sp_order = depth_df.groupby("species")["depth"].mean().sort_values(ascending=False).index
    sns.boxplot(data=depth_df, x="species", y="depth", order=sp_order,
                palette="YlOrRd", ax=ax)
    ax.set_title("Synteny Depth Distribution Across Basidiomycete Genomes" + _sim_tag(synteny_blocks))
    ax.set_ylabel("Genes per Syntenic Block")
    ax.set_xlabel("")
    ax.tick_params(axis="x", rotation=30)
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, f"synteny_depth_distribution{_sim_suffix(synteny_blocks)}.pdf"), dpi=300)
    plt.close(fig)
    logger.info("  ✓ synteny_depth_distribution.pdf%s", _sim_tag(synteny_blocks))

    # Write depth summary
    depth_summary = depth_df.groupby("species")["depth"].agg(["mean","median","max","count"]).reset_index()
    depth_summary.to_csv(os.path.join(output_dir, f"synteny_depth_summary{_sim_suffix(synteny_blocks)}.tsv"), sep="\t", index=False)


def rearrangement_statistics(synteny_blocks, output_dir, logger):
    """Estimate genome rearrangement events from syntenic block orientations."""
    if synteny_blocks.empty:
        return

    palette = ["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F"]

    # Count inversion events (blocks on opposite strands within same chromosome pair)
    events = []
    for sp in synteny_blocks["sp1"].unique():
        n_inv = (synteny_blocks[synteny_blocks["sp1"] == sp]["strand"] == "-").sum()
        n_forward = (synteny_blocks[synteny_blocks["sp1"] == sp]["strand"] == "+").sum()
        n_total_blocks = len(synteny_blocks[synteny_blocks["sp1"] == sp]) + len(synteny_blocks[synteny_blocks["sp2"] == sp])
        events.append({
            "species": sp,
            "n_blocks": int(len(synteny_blocks[synteny_blocks["sp1"] == sp])),
            "n_inversions": int(n_inv),
            "n_forward": int(n_forward),
            "inversion_rate": round(n_inv / max(n_inv + n_forward, 1), 3),
            "total_blocks_involving": int(n_total_blocks),
        })

    events_df = pd.DataFrame(events).sort_values("inversion_rate", ascending=False)

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    # Bar: inversion rate
    axes[0].barh(events_df["species"], events_df["inversion_rate"], color=palette[3],
                 edgecolor="#333333", linewidth=0.3)
    axes[0].set_xlabel("Inversion Rate (fraction of inverted blocks)")
    axes[0].set_title("Genome Rearrangement: Inversion Rate" + _sim_tag(synteny_blocks))

    # Bar: total blocks
    axes[1].barh(events_df["species"], events_df["total_blocks_involving"], color=palette[1],
                 edgecolor="#333333", linewidth=0.3)
    axes[1].set_xlabel("Total Syntenic Blocks (involving species)")
    axes[1].set_title("Genome Rearrangement: Synteny Participation" + _sim_tag(synteny_blocks))
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, f"rearrangement_statistics{_sim_suffix(synteny_blocks)}.pdf"), dpi=300)
    plt.close(fig)

    events_df.to_csv(os.path.join(output_dir, f"rearrangement_summary{_sim_suffix(synteny_blocks)}.tsv"), sep="\t", index=False)
    logger.info("  ✓ rearrangement_summary.tsv + rearrangement_statistics.pdf%s", _sim_tag(synteny_blocks))


def main():
    parser = argparse.ArgumentParser(description="Synteny Analysis Engine v%s" % VERSION)
    parser.add_argument("--proteome_dir", required=True)
    parser.add_argument("--genome_dir", default=None)
    parser.add_argument("--gff_dir", default=None)
    parser.add_argument("--orthogroups_tsv", default=None)
    parser.add_argument("--blocks_tsv", default=None,
                        help="Precomputed collinearity blocks TSV (REQUIRED for real analysis)")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--min_block_size", type=int, default=5)
    parser.add_argument("--cpus", type=int, default=8)
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    logger = setup_logging(args.output_dir)
    logger.info("=" * 60)
    logger.info("  Synteny & Collinearity Analysis Engine v%s", VERSION)
    logger.info("=" * 60)

    # Auto-detect GFF dir
    if args.gff_dir is None:
        gff_candidate = os.path.join(os.path.dirname(args.proteome_dir), "gff")
        if os.path.isdir(gff_candidate):
            args.gff_dir = gff_candidate

    # Auto-detect orthogroups
    if args.orthogroups_tsv is None:
        for c in [os.path.join(args.output_dir, "..", "orthogroups", "orthogroup_copy_number_matrix.tsv"),
                  os.path.join(args.output_dir, "orthogroup_copy_number_matrix.tsv")]:
            if os.path.isfile(c):
                args.orthogroups_tsv = c
                break

    # Build gene position index
    genome_positions, chrom_lengths = build_gene_position_index(args.gff_dir, logger)

    if args.orthogroups_tsv and os.path.isfile(args.orthogroups_tsv):
        logger.info("Orthogroups file detected (%s). NOTE: de-novo collinearity "
                    "detection is not implemented; synteny blocks must be supplied "
                    "as a precomputed table via --blocks_tsv.", args.orthogroups_tsv)

    # Real blocks are required; simulated blocks are only produced under the
    # IMPFD_ALLOW_SYNTHETIC=1 gate (never silently).
    if args.blocks_tsv:
        if not os.path.isfile(args.blocks_tsv):
            print(f"错误:缺少真实输入 共线性 blocks 文件 {args.blocks_tsv} "
                  f"(设 IMPFD_ALLOW_SYNTHETIC=1 可用模拟数据)")
            sys.exit(1)
        blocks_df = load_precomputed_blocks(
            args.blocks_tsv, args.output_dir, logger,
            min_block_size=args.min_block_size
        )
    else:
        blocks_df = simulate_synteny_blocks(
            args.proteome_dir, args.output_dir, logger,
            min_block_size=args.min_block_size
        )

    # Macrosynteny dot plots
    plot_macrosynteny(blocks_df.head(200), genome_positions, args.output_dir, logger)

    # Synteny depth
    synteny_depth_analysis(blocks_df, args.output_dir, logger)

    # Rearrangement stats
    rearrangement_statistics(blocks_df, args.output_dir, logger)

    logger.info("Synteny analysis complete!")


if __name__ == "__main__":
    main()
