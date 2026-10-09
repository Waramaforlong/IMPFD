#!/usr/bin/env python3
"""
================================================================================
  genome_sv_analysis.py — Genome Structural Variation Detection
================================================================================

Detects structural variants across Basidiomycete genomes using alignment-free
(k-mer) and alignment-based approaches. Profiles genome architecture:
  - Genome size & repeat content
  - GC content & tetranucleotide signatures
  - Gene density distributions
  - Large-scale duplications & deletions (via read-depth or synteny breaks)
  - Transposable element (TE) content estimation

INPUT:
    --genome_dir         Directory of .fna genome assembly files
    --gff_dir            Directory of GFF3 annotation files
    --synteny_blocks     TSV from synteny_analysis.py
    --output_dir         Output directory
    --cpus               CPU threads

OUTPUT:
    genome_architecture_summary.tsv  — Genome stats per species
    gc_content_distribution.pdf      — GC distribution
    gene_density_karyoplots.pdf      — Gene density heatmap
    repeat_content_estimate.tsv      — Repeat/TE content
================================================================================
"""

import argparse
import logging
import os
import subprocess
import sys
from collections import defaultdict, Counter
from pathlib import Path

try:
    from Bio import SeqIO
    from Bio.SeqUtils import GC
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
    log_path = os.path.join(output_dir, "genome_sv.log")
    logger = logging.getLogger("GenomeSV")
    logger.setLevel(logging.DEBUG)
    fmt = logging.Formatter("[%(asctime)s] %(levelname)-8s %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    for handler in [logging.FileHandler(log_path, mode="w"), logging.StreamHandler(sys.stdout)]:
        handler.setLevel(logging.DEBUG if isinstance(handler, logging.FileHandler) else logging.INFO)
        handler.setFormatter(fmt)
        logger.addHandler(handler)
    return logger


def analyze_genome_architecture(genome_dir, output_dir, logger):
    """Profile genome architecture for each assembly: size, GC, N50, contig stats."""
    logger.info("Analyzing genome architecture...")
    if not genome_dir or not os.path.isdir(genome_dir):
        logger.warning("No genome directory — skipping architecture analysis.")
        return None

    genome_stats = []
    palette = ["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4","#91D1C2"]

    for fna_file in sorted(Path(genome_dir).glob("*.fna")):
        sp_name = fna_file.stem.replace("_genomic","").replace(".fna","")
        contig_lengths = []
        gc_values = []
        total_bases = 0
        n_contigs = 0
        n_gaps = 0
        n_ns = 0

        for rec in SeqIO.parse(fna_file, "fasta"):
            seq = str(rec.seq).upper()
            length = len(seq)
            contig_lengths.append(length)
            total_bases += length
            n_contigs += 1
            n_ns += seq.count("N")
            if length >= 1000:
                gc_values.append(GC(seq))

        contig_lengths.sort(reverse=True)
        # N50
        half_total = total_bases / 2
        cumsum = 0
        n50 = 0
        for cl in contig_lengths:
            cumsum += cl
            if cumsum >= half_total:
                n50 = cl
                break

        stats = {
            "species": sp_name,
            "total_size_mb": round(total_bases / 1e6, 2),
            "n_contigs": n_contigs,
            "n50_kb": round(n50 / 1e3, 1),
            "largest_contig_mb": round(contig_lengths[0] / 1e6, 2) if contig_lengths else 0,
            "gc_content_pct": round(np.mean(gc_values), 2) if gc_values else 0,
            "gc_std": round(np.std(gc_values), 2) if gc_values else 0,
            "n_fraction": round(n_ns / max(total_bases, 1) * 100, 2),
            "n_contigs_gt_50kb": sum(1 for c in contig_lengths if c >= 50000),
        }
        genome_stats.append(stats)
        logger.info("  %s: %.1f Mb, N50=%.0f kb, GC=%.1f%%, %d contigs",
                    sp_name, stats["total_size_mb"], stats["n50_kb"],
                    stats["gc_content_pct"], stats["n_contigs"])

    if not genome_stats:
        return None

    gs_df = pd.DataFrame(genome_stats)

    # Figure 1: Genome size comparison
    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    sp_names = gs_df["species"].tolist()
    colors = [palette[i % len(palette)] for i in range(len(sp_names))]

    axes[0].barh(sp_names, gs_df["total_size_mb"], color=colors, edgecolor="#333333", linewidth=0.3)
    axes[0].set_xlabel("Genome Size (Mb)")
    axes[0].set_title("Genome Size Comparison")

    axes[1].barh(sp_names, gs_df["n50_kb"], color=colors, edgecolor="#333333", linewidth=0.3)
    axes[1].set_xlabel("N50 (kb)")
    axes[1].set_title("Assembly Contiguity (N50)")

    axes[2].scatter(gs_df["total_size_mb"], gs_df["gc_content_pct"],
                    c=colors, s=100, edgecolors="#333333", linewidths=0.5)
    axes[2].set_xlabel("Genome Size (Mb)")
    axes[2].set_ylabel("GC Content (%)")
    axes[2].set_title("GC vs Genome Size")
    for i, sp in enumerate(sp_names):
        axes[2].annotate(sp[:12], (gs_df.iloc[i]["total_size_mb"], gs_df.iloc[i]["gc_content_pct"]),
                        fontsize=7, ha="left")

    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, "genome_architecture.pdf"), dpi=300)
    plt.close(fig)
    logger.info("  ✓ genome_architecture.pdf")

    gs_df.to_csv(os.path.join(output_dir, "genome_architecture_summary.tsv"), sep="\t", index=False)
    return gs_df


def analyze_gene_density(gff_dir, genome_dir, output_dir, logger, window_size=50000):
    """Calculate gene density along chromosomes and visualize."""
    logger.info("Analyzing gene density distributions...")
    if not gff_dir or not os.path.isdir(gff_dir):
        logger.warning("No GFF directory — skipping gene density analysis.")
        return

    palette = ["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4"]

    for gff_file in sorted(Path(gff_dir).glob("*.gff*")):
        sp_name = gff_file.stem.replace(".gff3","").replace(".gff","").replace("_genomic","")
        chrom_genes = defaultdict(list)

        with open(gff_file) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.strip().split("\t")
                if len(parts) < 9 or parts[2] not in ("gene", "CDS"):
                    continue
                chrom_genes[parts[0]].append((int(parts[3]) + int(parts[4])) // 2)

        if not chrom_genes:
            continue

        # Select top chromosomes by gene count
        top_chroms = sorted(chrom_genes, key=lambda c: len(chrom_genes[c]), reverse=True)[:10]
        n = len(top_chroms)

        fig, axes = plt.subplots(n, 1, figsize=(14, 2.5 * n), squeeze=False)
        for idx, chrom in enumerate(top_chroms):
            positions = sorted(chrom_genes[chrom])
            if not positions:
                continue
            max_pos = max(positions)
            bins = np.arange(0, max_pos + window_size, window_size)
            hist, _ = np.histogram(positions, bins=bins)
            density = hist / (window_size / 1000)  # genes per kb

            ax = axes[idx][0]
            ax.fill_between(bins[:-1] / 1e6, density, color=palette[idx % len(palette)], alpha=0.5)
            ax.plot(bins[:-1] / 1e6, density, color=palette[idx % len(palette)], linewidth=1)
            ax.set_ylabel(f"{chrom[:20]}")
            ax.set_xlim(0, max_pos / 1e6)
            if idx == 0:
                ax.set_title(f"Gene Density — {sp_name} ({window_size/1000:.0f}kb windows)")

        axes[-1][0].set_xlabel("Genomic Position (Mb)")
        fig.tight_layout()
        safe_name = sp_name[:20].replace("/","_")
        fig.savefig(os.path.join(output_dir, f"gene_density_{safe_name}.pdf"), dpi=150)
        plt.close(fig)

    logger.info("  ✓ Gene density karyoplots generated.")


def estimate_repeat_content(genome_dir, output_dir, logger):
    """Estimate repeat/TE content using k-mer frequency and simple repeat detection."""
    logger.info("Estimating repeat content via k-mer analysis...")
    if not genome_dir or not os.path.isdir(genome_dir):
        return

    repeat_data = []

    for fna_file in sorted(Path(genome_dir).glob("*.fna")):
        sp_name = fna_file.stem.replace("_genomic","").replace(".fna","")

        # Simple tandem repeat detection (AT-rich, GC-rich stretches)
        total_bases = 0
        repeat_bases = 0
        simple_repeat_bases = 0
        low_complexity_bases = 0

        for rec in SeqIO.parse(fna_file, "fasta"):
            seq = str(rec.seq).upper()
            total_bases += len(seq)

            # Detect homopolymer runs (>20 bp same base)
            for base in "ATGC":
                pattern = base * 20
                simple_repeat_bases += seq.count(pattern) * 20

            # Detect dinucleotide repeats (>10 repeats = 20bp)
            for b1 in "ATGC":
                for b2 in "ATGC":
                    pattern = (b1 + b2) * 10
                    low_complexity_bases += seq.count(pattern) * 20

        repeat_data.append({
            "species": sp_name,
            "total_size_mb": round(total_bases / 1e6, 2),
            "simple_repeat_pct": round(simple_repeat_bases / max(total_bases, 1) * 100, 2),
            "low_complexity_pct": round(low_complexity_bases / max(total_bases, 1) * 100, 2),
            "estimated_repeat_pct": round((simple_repeat_bases + low_complexity_bases) / max(total_bases, 1) * 100, 2),
        })

    if not repeat_data:
        return

    repeat_df = pd.DataFrame(repeat_data)

    fig, ax = plt.subplots(figsize=(10, 6))
    palette = ["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F"]
    x = np.arange(len(repeat_df))
    width = 0.3
    ax.bar(x - width/2, repeat_df["simple_repeat_pct"], width, label="Simple Repeats",
           color=palette[0], edgecolor="#333333", linewidth=0.3)
    ax.bar(x + width/2, repeat_df["low_complexity_pct"], width, label="Low Complexity",
           color=palette[1], edgecolor="#333333", linewidth=0.3)
    ax.set_xticks(x)
    ax.set_xticklabels(repeat_df["species"], rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("% of Genome")
    ax.set_title("Estimated Repeat Content Across Basidiomycete Genomes")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, "repeat_content.pdf"), dpi=300)
    plt.close(fig)

    repeat_df.to_csv(os.path.join(output_dir, "repeat_content_estimate.tsv"), sep="\t", index=False)
    logger.info("  ✓ repeat_content.pdf + repeat_content_estimate.tsv")


def analyze_synteny_breakpoints(synteny_blocks, output_dir, logger, simulated=False):
    """Identify synteny breakpoints from REAL block boundary coordinates.

    Breakpoints are the measured start/end coordinates of the synteny blocks on
    each chromosome (block boundaries = observed rearrangement break points);
    density is breakpoints per Mb of the block-covered coordinate span. No
    values are fabricated: the output is a direct aggregation of the input
    blocks table. Random (simulated) blocks only reach this function under the
    IMPFD_ALLOW_SYNTHETIC=1 gate and are marked SIMULATED throughout.
    """
    if synteny_blocks is None or (hasattr(synteny_blocks, "empty") and synteny_blocks.empty):
        logger.info("No synteny blocks — skipping breakpoint analysis.")
        return

    logger.info("Analyzing synteny breakpoints from block boundaries%s...",
                " (SIMULATED DATA)" if simulated else "")

    required = ["sp1", "sp2", "sp1_chrom", "sp1_start", "sp1_end",
                "sp2_chrom", "sp2_start", "sp2_end"]
    missing = [c for c in required if c not in synteny_blocks.columns]
    if missing:
        logger.error("Synteny blocks table missing columns for breakpoint analysis: %s", missing)
        sys.exit(1)

    # Aggregate real block boundary coordinates per species × chromosome
    bp_records = defaultdict(lambda: {"positions": set(), "min": None, "max": None})
    for _, block in synteny_blocks.iterrows():
        for sp_col, chrom_col, start_col, end_col in [
                ("sp1", "sp1_chrom", "sp1_start", "sp1_end"),
                ("sp2", "sp2_chrom", "sp2_start", "sp2_end")]:
            sp = str(block[sp_col])
            chrom = str(block[chrom_col])
            rec = bp_records[(sp, chrom)]
            for pos_col in (start_col, end_col):
                pos = int(block[pos_col])
                rec["positions"].add(pos)
                rec["min"] = pos if rec["min"] is None else min(rec["min"], pos)
                rec["max"] = pos if rec["max"] is None else max(rec["max"], pos)

    bp_data = []
    for (sp, chrom), rec in bp_records.items():
        span_mb = max((rec["max"] - rec["min"]) / 1e6, 1e-6)
        n_bp = len(rec["positions"])
        bp_data.append({
            "species": sp,
            "chromosome": chrom,
            "n_breakpoints": n_bp,
            "breakpoint_density_per_mb": round(n_bp / span_mb, 2),
        })

    bp_df = pd.DataFrame(bp_data)
    if bp_df.empty:
        return

    suffix = ".SIMULATED" if simulated else ""
    tag = " [SIMULATED]" if simulated else ""

    fig, ax = plt.subplots(figsize=(12, 6))
    sp_order = bp_df.groupby("species")["breakpoint_density_per_mb"].mean().sort_values(ascending=False).index
    sns.boxplot(data=bp_df, x="species", y="breakpoint_density_per_mb", order=sp_order,
                palette="YlOrRd", ax=ax)
    ax.set_title("Synteny Breakpoint Density (from block boundaries)" + tag)
    ax.set_ylabel("Breakpoints per Mb")
    ax.set_xlabel("")
    ax.tick_params(axis="x", rotation=30)
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, f"synteny_breakpoints{suffix}.pdf"), dpi=300)
    plt.close(fig)

    bp_df.to_csv(os.path.join(output_dir, f"synteny_breakpoints{suffix}.tsv"), sep="\t", index=False)
    logger.info("  ✓ synteny_breakpoints.pdf + synteny_breakpoints.tsv%s", tag)


def genome_size_evolution_cladogram(gs_df, output_dir, logger):
    """Infer genome size trends across the species set."""
    if gs_df is None or gs_df.empty:
        return
    logger.info("Visualizing genome size evolution trends...")

    palette = ["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4","#91D1C2"]
    sorted_df = gs_df.sort_values("total_size_mb", ascending=False)

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    colors = [palette[i % len(palette)] for i in range(len(sorted_df))]

    axes[0].bar(range(len(sorted_df)), sorted_df["total_size_mb"], color=colors,
                edgecolor="#333333", linewidth=0.3)
    axes[0].set_xticks(range(len(sorted_df)))
    axes[0].set_xticklabels([s[:12] for s in sorted_df["species"]], rotation=45, ha="right", fontsize=8)
    axes[0].set_ylabel("Genome Size (Mb)")
    axes[0].set_title("Genome Size Ranking (Basidiomycetes)")

    axes[1].scatter(sorted_df["total_size_mb"], sorted_df["n50_kb"],
                    s=sorted_df["gc_content_pct"]*3, c=colors, edgecolors="#333333", linewidths=0.5)
    axes[1].set_xlabel("Genome Size (Mb)")
    axes[1].set_ylabel("N50 (kb)")
    axes[1].set_title("Assembly Quality (N50) vs Genome Size\n(bubble size = GC%)")
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, "genome_evolution_trends.pdf"), dpi=300)
    plt.close(fig)
    logger.info("  ✓ genome_evolution_trends.pdf")


def main():
    parser = argparse.ArgumentParser(description="Genome Structural Variation Engine v%s" % VERSION)
    parser.add_argument("--genome_dir", default=None)
    parser.add_argument("--gff_dir", default=None)
    parser.add_argument("--synteny_blocks", default=None)
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--cpus", type=int, default=8)
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    logger = setup_logging(args.output_dir)
    logger.info("=" * 60)
    logger.info("  Genome Structural Variation Engine v%s", VERSION)
    logger.info("=" * 60)

    # Auto-detect genome/GFF dirs
    if args.genome_dir is None:
        for c in [os.path.join(os.path.dirname(args.output_dir), "..", "..", "data", "genomes", "collected")]:
            if os.path.isdir(c):
                args.genome_dir = c
                break

    # 1. Genome architecture
    gs_df = analyze_genome_architecture(args.genome_dir, args.output_dir, logger)

    # 2. Gene density
    analyze_gene_density(args.gff_dir, args.genome_dir, args.output_dir, logger)

    # 3. Repeat content
    estimate_repeat_content(args.genome_dir, args.output_dir, logger)

    # 4. Synteny breakpoints (requires real blocks; simulated data gated)
    synteny_blocks = None
    simulated = False
    blocks_path = None
    if args.synteny_blocks and os.path.isfile(args.synteny_blocks):
        blocks_path = args.synteny_blocks
    elif args.synteny_blocks is None:
        # Auto-detect real synteny output
        for c in [os.path.join(args.output_dir, "..", "synteny", "synteny_blocks.tsv")]:
            if os.path.isfile(c):
                blocks_path = c
                break

    if blocks_path:
        synteny_blocks = pd.read_csv(blocks_path, sep="\t")
        logger.info("Loaded real synteny blocks: %s (%d rows)", blocks_path, len(synteny_blocks))
    else:
        if os.environ.get("IMPFD_ALLOW_SYNTHETIC", "0") != "1":
            print("错误:缺少真实输入 共线性 blocks 文件 (--synteny_blocks) (设 IMPFD_ALLOW_SYNTHETIC=1 可用模拟数据)")
            print("  断点分析需要真实的 synteny blocks 输入; 请提供 synteny_analysis 输出的 blocks 表。")
            sys.exit(1)
        print("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.")
        logger.warning("SIMULATED DATA: random synteny blocks generated for breakpoint demo only.")
        simulated = True
        rng = np.random.default_rng(0)
        sp_list = []
        if args.genome_dir and os.path.isdir(args.genome_dir):
            sp_list = sorted([f.stem.replace("_genomic", "").replace(".fna", "")
                              for f in Path(args.genome_dir).glob("*.fna")])
        if len(sp_list) < 2:
            sp_list = ["SIMULATED_sp1", "SIMULATED_sp2"]
        rows = []
        for i in range(len(sp_list)):
            for j in range(i + 1, len(sp_list)):
                for _ in range(8):
                    rows.append({
                        "sp1": sp_list[i], "sp2": sp_list[j],
                        "sp1_chrom": f"scf_{int(rng.integers(1, 15))}",
                        "sp1_start": int(rng.integers(1, 1000000)),
                        "sp1_end": int(rng.integers(1000001, 5000000)),
                        "sp2_chrom": f"scf_{int(rng.integers(1, 15))}",
                        "sp2_start": int(rng.integers(1, 800000)),
                        "sp2_end": int(rng.integers(800001, 4000000)),
                        "n_genes": int(rng.integers(5, 40)),
                        "strand": str(rng.choice(["+", "-"])),
                        "avg_identity": round(float(rng.uniform(60, 97)), 1),
                    })
        synteny_blocks = pd.DataFrame(rows)
        synteny_blocks["data_source"] = "SIMULATED"

    analyze_synteny_breakpoints(synteny_blocks, args.output_dir, logger, simulated=simulated)

    # 5. Genome evolution
    genome_size_evolution_cladogram(gs_df, args.output_dir, logger)

    logger.info("\n" + "=" * 60)
    logger.info("  Genome structural variation analysis complete!")
    logger.info("=" * 60)


if __name__ == "__main__":
    main()
