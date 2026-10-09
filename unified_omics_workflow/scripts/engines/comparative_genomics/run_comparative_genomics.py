#!/usr/bin/env python3
"""
================================================================================
  run_comparative_genomics.py — Master Comparative Genomics Orchestrator
================================================================================

Unified entrypoint for all comparative genomics analyses across Basidiomycete
genomes. Orchestrates four engines in a logical pipeline:

   ① Orthology Analysis       — OrthoFinder / RBB → orthogroups matrix
   ② Phylogenetics            — MAFFT → trim → IQ-TREE supermatrix tree
   ③ Synteny & Collinearity   — Macrosynteny dot plots, rearrangement stats
   ④ Genome Structural Variation — Genome size, GC, gene density, repeats, SV

USAGE:
    python run_comparative_genomics.py \
        --proteome_dir data/genomes/collected/proteomes \
        --genome_dir data/genomes/collected/assemblies \
        --gff_dir data/genomes/collected/gff \
        --output_dir output/comparative_genomics \
        --steps orthology,phylogeny,synteny,sv \
        --cpus 16

    Or run individual steps:
        --steps orthology    (just orthogroup identification)
        --steps phylogeny    (just tree building)
        --steps all          (all four engines)

OUTPUT (under --output_dir):
    orthogroups/          ← orthology_analysis.py output
    phylogeny/            ← phylogenetics_analysis.py output
    synteny/              ← synteny_analysis.py output
    genome_sv/            ← genome_sv_analysis.py output
    comparative_genomics_report.html
================================================================================
"""

import argparse
import logging
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path

VERSION = "1.0.0"

ENGINE_DIR = Path(__file__).resolve().parent


def setup_logging(output_dir):
    log_path = os.path.join(output_dir, "comparative_genomics.log")
    logger = logging.getLogger("CompGenomics")
    logger.setLevel(logging.DEBUG)
    fmt = logging.Formatter("[%(asctime)s] %(levelname)-8s %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    fh = logging.FileHandler(log_path, mode="w"); fh.setLevel(logging.DEBUG); fh.setFormatter(fmt); logger.addHandler(fh)
    ch = logging.StreamHandler(sys.stdout); ch.setLevel(logging.INFO); ch.setFormatter(fmt); logger.addHandler(ch)
    return logger


def run_engine(engine_script, args_dict, step_name, output_dir, logger):
    """Run a comparative genomics engine script with the given arguments."""
    logger.info("=" * 60)
    logger.info("  STEP: %s", step_name.upper())
    logger.info("  Engine: %s", engine_script)
    logger.info("=" * 60)

    if not os.path.isfile(engine_script):
        logger.error("Engine script not found: %s", engine_script)
        return False

    cmd = ["python3", engine_script]
    for key, value in args_dict.items():
        if value is not None and value != "":
            cmd.extend([f"--{key}", str(value)])

    logger.info("Command: %s", " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)

    # Log output
    step_log = os.path.join(output_dir, f"{step_name}.log")
    with open(step_log, "w") as fh:
        fh.write(result.stdout)
        if result.stderr:
            fh.write("\n\n=== STDERR ===\n")
            fh.write(result.stderr)

    if result.returncode != 0:
        logger.error("%s step FAILED (exit %d). See %s", step_name, result.returncode, step_log)
        logger.error("STDERR: %s", result.stderr[:1000])
        return False

    logger.info("%s step completed successfully.", step_name)
    return True


def generate_report(output_dir, steps_run, logger):
    """Generate a summary HTML report for the comparative genomics analysis."""
    report_path = os.path.join(output_dir, "comparative_genomics_report.html")

    steps_html = "".join(f"<li>{s}</li>" for s in steps_run)

    output_files = []
    for root, dirs, files in os.walk(output_dir):
        for f in files:
            rel = os.path.relpath(os.path.join(root, f), output_dir)
            output_files.append(rel)

    files_html = "".join(f"<li>{f}</li>" for f in sorted(output_files)[:100])

    html = f"""<!DOCTYPE html>
<html lang="en">
<head><meta charset="UTF-8">
<title>Comparative Genomics Analysis Report</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{font-family:'Segoe UI',system-ui,sans-serif;line-height:1.6;color:#1a1a2e;background:#f8f9fa;padding:2rem}}
  .container{{max-width:1100px;margin:0 auto}}
  h1{{color:#16213e;border-bottom:3px solid #0f3460;padding-bottom:.5rem;margin-bottom:1.5rem}}
  h2{{color:#0f3460;margin-top:2rem;margin-bottom:.75rem;border-left:4px solid #e94560;padding-left:.75rem}}
  .summary-box{{background:white;border-radius:8px;padding:1.5rem;box-shadow:0 2px 8px rgba(0,0,0,.1);margin:1rem 0}}
  .footer{{margin-top:3rem;padding-top:1rem;border-top:1px solid #dee2e6;color:#6c757d;font-size:.85rem}}
  ul{{margin-left:2rem}}
  li{{margin:.25rem 0}}
</style></head>
<body><div class="container">
<h1>Comparative Genomics Analysis Report</h1>
<p>Generated: {datetime.now():%Y-%m-%d %H:%M:%S} &nbsp;|&nbsp; Engine v{VERSION}</p>
<h2>Analysis Steps Executed</h2>
<div class="summary-box"><ul>{steps_html}</ul></div>
<h2>Output Files</h2>
<div class="summary-box"><ul>{files_html}</ul></div>
<h2>Methodology</h2>
<div class="summary-box">
<p><strong>Orthology:</strong> Reciprocal best-BLAST + MCL clustering (OrthoFinder-compatible format)</p>
<p><strong>Phylogenetics:</strong> MAFFT alignment → Gap trimming → IQ-TREE ML (ModelFinder + UFBoot 1000)</p>
<p><strong>Synteny:</strong> MCScanX-style collinear block detection from orthogroup order</p>
<p><strong>Structural Variation:</strong> Genome architecture profiling (size, GC, N50, repeat content, gene density, breakpoint density)</p>
</div>
<div class="footer"><p>Comparative Genomics Engine v{VERSION} — Basidiomycete Genome Analysis</p></div>
</div></body></html>"""

    with open(report_path, "w") as fh:
        fh.write(html)
    logger.info("  ✓ HTML report: %s", report_path)


def main():
    parser = argparse.ArgumentParser(description="Comparative Genomics Master Orchestrator v%s" % VERSION)
    parser.add_argument("--proteome_dir", required=True, help="Directory of .faa proteome files")
    parser.add_argument("--genome_dir", default=None, help="Directory of .fna genome files")
    parser.add_argument("--gff_dir", default=None, help="Directory of GFF3 annotation files")
    parser.add_argument("--output_dir", required=True, help="Master output directory")
    parser.add_argument("--steps", default="all",
                        help="Comma-separated: orthology,phylogeny,synteny,sv,all")
    parser.add_argument("--cpus", type=int, default=8)
    parser.add_argument("--blocks_tsv", default=None,
                        help="Precomputed collinearity blocks TSV for synteny_analysis.py (required for real synteny analysis)")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    logger = setup_logging(args.output_dir)
    logger.info("=" * 70)
    logger.info("  COMPARATIVE GENOMICS MASTER ORCHESTRATOR v%s", VERSION)
    logger.info("  Basidiomycete Genome Analysis")
    logger.info("=" * 70)
    logger.info("Proteome dir: %s", args.proteome_dir)
    logger.info("Genome dir:   %s", args.genome_dir or "N/A")
    logger.info("GFF dir:      %s", args.gff_dir or "N/A")
    logger.info("CPUs:         %d", args.cpus)

    # Resolve steps
    if args.steps == "all":
        steps_to_run = ["orthology", "phylogeny", "synteny", "sv"]
    else:
        steps_to_run = [s.strip() for s in args.steps.split(",")]

    logger.info("Steps to run: %s", ", ".join(steps_to_run))

    # Create per-step output directories
    step_dirs = {}
    for step in steps_to_run:
        d = os.path.join(args.output_dir, step)
        os.makedirs(d, exist_ok=True)
        step_dirs[step] = d

    steps_completed = []
    steps_failed = []

    # ═══════════════════════════════════════════════════════════════════════════
    # ① ORTHOLOGY
    # ═══════════════════════════════════════════════════════════════════════════
    if "orthology" in steps_to_run:
        ortho_engine = str(ENGINE_DIR / "orthology_analysis.py")
        success = run_engine(ortho_engine, {
            "proteome_dir": args.proteome_dir,
            "output_dir": step_dirs["orthology"],
            "method": "rbb",
            "cpus": args.cpus,
        }, "orthology", step_dirs["orthology"], logger)
        if success:
            steps_completed.append("orthology")
        else:
            steps_failed.append("orthology")

    # Build paths for downstream steps
    orthogroups_tsv = os.path.join(step_dirs.get("orthology", ""), "orthogroup_copy_number_matrix.tsv")
    single_copy_tsv = os.path.join(step_dirs.get("orthology", ""), "single_copy_orthologs.tsv")

    # ═══════════════════════════════════════════════════════════════════════════
    # ② PHYLOGENETICS
    # ═══════════════════════════════════════════════════════════════════════════
    if "phylogeny" in steps_to_run:
        phylo_engine = str(ENGINE_DIR / "phylogenetics_analysis.py")
        success = run_engine(phylo_engine, {
            "proteome_dir": args.proteome_dir,
            "orthogroups_tsv": orthogroups_tsv if os.path.isfile(orthogroups_tsv) else None,
            "single_copy_tsv": single_copy_tsv if os.path.isfile(single_copy_tsv) else None,
            "output_dir": step_dirs["phylogeny"],
            "cpus": args.cpus,
            "max_ogs": 50,
        }, "phylogeny", step_dirs["phylogeny"], logger)
        if success:
            steps_completed.append("phylogeny")
        else:
            steps_failed.append("phylogeny")
            logger.warning("Phylogenetics failed — downstream steps may have limited input.")

    # ═══════════════════════════════════════════════════════════════════════════
    # ③ SYNTENY & COLLINEARITY
    # ═══════════════════════════════════════════════════════════════════════════
    if "synteny" in steps_to_run:
        synteny_engine = str(ENGINE_DIR / "synteny_analysis.py")
        success = run_engine(synteny_engine, {
            "proteome_dir": args.proteome_dir,
            "genome_dir": args.genome_dir,
            "gff_dir": args.gff_dir,
            "orthogroups_tsv": orthogroups_tsv if os.path.isfile(orthogroups_tsv) else None,
            "blocks_tsv": args.blocks_tsv,
            "output_dir": step_dirs["synteny"],
            "min_block_size": 5,
            "cpus": args.cpus,
        }, "synteny", step_dirs["synteny"], logger)
        if success:
            steps_completed.append("synteny")
        else:
            steps_failed.append("synteny")

    # ═══════════════════════════════════════════════════════════════════════════
    # ④ GENOME STRUCTURAL VARIATION
    # ═══════════════════════════════════════════════════════════════════════════
    if "sv" in steps_to_run:
        sv_engine = str(ENGINE_DIR / "genome_sv_analysis.py")
        synteny_blocks_tsv = os.path.join(step_dirs.get("synteny", ""), "synteny_blocks.tsv")
        success = run_engine(sv_engine, {
            "genome_dir": args.genome_dir,
            "gff_dir": args.gff_dir,
            "synteny_blocks": synteny_blocks_tsv if os.path.isfile(synteny_blocks_tsv) else None,
            "output_dir": step_dirs["sv"],
            "cpus": args.cpus,
        }, "genome_sv", step_dirs["sv"], logger)
        if success:
            steps_completed.append("sv")
        else:
            steps_failed.append("sv")

    # ═══════════════════════════════════════════════════════════════════════════
    # REPORT
    # ═══════════════════════════════════════════════════════════════════════════
    generate_report(args.output_dir, steps_completed, logger)

    # ── Summary ──────────────────────────────────────────────────────────────
    logger.info("\n" + "=" * 70)
    logger.info("  COMPARATIVE GENOMICS PIPELINE COMPLETE")
    logger.info("  Completed: %s", ", ".join(steps_completed) if steps_completed else "none")
    if steps_failed:
        logger.error("  Failed: %s", ", ".join(steps_failed))
    logger.info("  Output: %s", args.output_dir)
    logger.info("=" * 70)


if __name__ == "__main__":
    main()
