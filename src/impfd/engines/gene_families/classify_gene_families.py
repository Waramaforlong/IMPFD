#!/usr/bin/env python3
"""
================================================================================
  classify_gene_families.py  —  LuS-Style Gene Family Sub-Classification Engine
================================================================================

DESCRIPTION:
    A production-ready classifier that maps fungal genes into fine-grained
    sub-families using the same approach as the LuS (lupane-type triterpene
    synthase) discovery pipeline:

        1. Pfam domain composition validation (HMMER-style domain presence)
        2. Diagnostic motif scanning (DDxxD, NSE/DTE, etc.)
        3. Composite scoring (domain + motif + sequence similarity)
        4. Sub-family assignment with confidence tiering

    The classification reference is loaded from the gene_family_reference_database
    (TSV), which defines 80+ sub-families across 20 major gene family categories
    with specific Pfam domains, diagnostic motifs, and classification criteria.

INPUT:
    --proteome_faa     Proteome FASTA file (.faa)
    --pfam_tsv         InterProScan/Pfam domain annotation TSV (optional)
    --ref_db           Gene family reference TSV (default: data/references/...)
    --output_dir       Output directory for classification results
    --cpus             Number of CPUs

OUTPUT:
    gene_family_assignments.tsv     — Gene → Sub-family assignment with confidence
    subfamily_distribution.pdf      — Sub-family distribution bar plot
    diagnostic_motif_hits.tsv       — Motif scanning results
    subfamily_classification_report.html — Summary report

PREREQUISITES:
    Python packages: biopython, pandas, matplotlib, seaborn

EXAMPLE:
    python classify_gene_families.py \\
        --proteome_faa data/genomes/fungus.faa \\
        --pfam_tsv data/annotations/interproscan.tsv \\
        --ref_db data/references/clustering/gene_family_reference_database_v2.0.tsv \\
        --output_dir output/gene_family_classification \\
        --cpus 16

================================================================================
"""

import argparse
import json
import logging
import os
import re
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path

try:
    from Bio import SeqIO
except ImportError:
    sys.exit("ERROR: Biopython required.  pip install biopython")

try:
    import pandas as pd
    HAS_PANDAS = True
except ImportError:
    HAS_PANDAS = False
    sys.exit("ERROR: pandas required.  pip install pandas")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import seaborn as sns
except ImportError:
    sys.exit("ERROR: matplotlib + seaborn required.  pip install matplotlib seaborn")

VERSION = "2.0.0"


# ═══════════════════════════════════════════════════════════════════════════════
# LOGGING
# ═══════════════════════════════════════════════════════════════════════════════
def setup_logging(output_dir):
    log_path = os.path.join(output_dir, "gene_family_classification.log")
    logger = logging.getLogger("GeneFamilyClassifier")
    logger.setLevel(logging.DEBUG)

    fmt = logging.Formatter(
        "[%(asctime)s] %(levelname)-8s %(message)s", datefmt="%Y-%m-%d %H:%M:%S"
    )
    fh = logging.FileHandler(log_path, mode="w")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(fmt)
    logger.addHandler(fh)

    ch = logging.StreamHandler(sys.stdout)
    ch.setLevel(logging.INFO)
    ch.setFormatter(fmt)
    logger.addHandler(ch)

    return logger


# ═══════════════════════════════════════════════════════════════════════════════
# REFERENCE DATABASE LOADER
# ═══════════════════════════════════════════════════════════════════════════════
def load_reference_database(tsv_path, logger):
    """Parse the comprehensive gene family reference TSV into a structured dict."""
    logger.info("Loading gene family reference database from %s ...", tsv_path)

    # Read TSV (pipe-delimited), skipping header/comment lines
    rows = []
    with open(tsv_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("="):
                continue
            parts = line.split("|")
            if len(parts) < 12:
                continue
            rows.append(parts)

    if not rows:
        logger.error("No valid rows found in reference database.")
        sys.exit(1)

    # Build structured reference
    ref = {}
    for parts in rows:
        if len(parts) < 3:
            continue
        # Find the empty-string boundary between pfam domains and motif
        # Format: family|subfamily|display|pfam1|pfam2|...||motif|cat_type|substrate|product|count|dev|pmid|notes
        empty_idx = None
        for i, p in enumerate(parts):
            if p == "" and i >= 3:
                empty_idx = i
                break
        if empty_idx is None:
            # No empty boundary — assume minimal format
            pfam_domains = parts[3:] if len(parts) > 3 else []
            optional_pfam = []
            tail = []
        else:
            pfam_domains = parts[3:empty_idx]
            # After empty: motif, cat_type, substrate, product, count, dev, pmid, notes
            tail = parts[empty_idx+1:] if empty_idx+1 < len(parts) else []
            # Optional domains = pfam_domains that appear after a second boundary (if any)
            optional_pfam = []

        entry = {
            "family_id": parts[0],
            "subfamily_id": parts[1],
            "display_name": parts[2],
            "pfam_domains": [d.strip() for d in pfam_domains if d.strip()],
            "optional_pfam": optional_pfam,
            "diagnostic_motif": tail[0] if len(tail) > 0 else "",
            "catalytic_type": tail[1] if len(tail) > 1 else "",
            "substrate": tail[2] if len(tail) > 2 else "",
            "product": tail[3] if len(tail) > 3 else "",
            "gene_count_ref": tail[4] if len(tail) > 4 else "",
            "developmental_relevance": tail[5] if len(tail) > 5 else "",
            "ref_pmid": tail[6] if len(tail) > 6 else "",
            "notes": tail[7] if len(tail) > 7 else "",
        }
        ref[entry["subfamily_id"]] = entry

    logger.info("Loaded %d sub-family definitions across %d major categories.",
                len(ref),
                len(set(e["family_id"] for e in ref.values())))

    return ref


# ═══════════════════════════════════════════════════════════════════════════════
# PROTEOME PARSER
# ═══════════════════════════════════════════════════════════════════════════════
def parse_proteome(faa_path, logger):
    """Read proteome FASTA. Returns {protein_id: SeqRecord}."""
    proteins = {}
    for rec in SeqIO.parse(faa_path, "fasta"):
        proteins[rec.id] = rec
    logger.info("Parsed %d protein sequences from proteome.", len(proteins))
    return proteins


# ═══════════════════════════════════════════════════════════════════════════════
# PFAM DOMAIN PARSER
# ═══════════════════════════════════════════════════════════════════════════════
def parse_pfam_annotations(pfam_tsv, logger):
    """Parse InterProScan TSV to extract Pfam domain assignments per protein."""
    if not pfam_tsv or not os.path.isfile(pfam_tsv):
        logger.warning("No Pfam TSV provided — domain-based classification limited.")
        return defaultdict(set)

    protein_domains = defaultdict(set)
    with open(pfam_tsv) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) < 5:
                continue
            protein_id = parts[0]
            db = parts[3] if len(parts) > 3 else ""
            domain_id = parts[4] if len(parts) > 4 else ""
            if db == "Pfam":
                protein_domains[protein_id].add(domain_id)

    logger.info("Parsed Pfam annotations for %d proteins.", len(protein_domains))
    return protein_domains


# ═══════════════════════════════════════════════════════════════════════════════
# DIAGNOSTIC MOTIF SCANNER (LuS-style)
# ═══════════════════════════════════════════════════════════════════════════════
def scan_diagnostic_motifs(proteins, ref_db, logger):
    """
    For each protein, scan against all diagnostic motifs from the reference.
    Returns: {protein_id: {subfamily_id: [matched_motifs]}}
    """
    logger.info("Scanning diagnostic motifs across proteome ...")

    # Compile motif → subfamily mapping
    motif_map = {}  # motif_regex -> list of subfamily_ids
    for sf_id, entry in ref_db.items():
        motif_str = entry.get("diagnostic_motif", "")
        if motif_str and motif_str != "-":
            # Split comma-separated motifs
            for m in motif_str.split(","):
                m = m.strip()
                if m:
                    motif_map.setdefault(m, []).append(sf_id)

    logger.info("  %d unique diagnostic motifs loaded.", len(motif_map))

    # Compile regexes — convert motif notation to proper regex
    motif_regexes = {}
    for motif_str in motif_map:
        try:
            # Convert motif notation to regex:
            #   'x' = any amino acid -> '[A-Z]'
            #   'xx' with count like x2 -> '[A-Z]{2}'
            #   ranges x5-12 -> '[A-Z]{5,12}'
            regex_str = motif_str
            # Handle ranges first: x5-12 -> [A-Z]{5,12}
            regex_str = re.sub(r'x(\d+)-(\d+)', r'[A-Z]{\1,\2}', regex_str, flags=re.IGNORECASE)
            # Handle counted x's: x6 -> [A-Z]{6}
            regex_str = re.sub(r'x(\d+)', r'[A-Z]{\1}', regex_str, flags=re.IGNORECASE)
            # Handle individual x's
            regex_str = re.sub(r'x', r'[A-Z]', regex_str, flags=re.IGNORECASE)
            # Compile
            motif_regexes[motif_str] = re.compile(regex_str, re.IGNORECASE)
        except (re.error, TypeError) as e:
            logger.warning("  Invalid regex for motif '%s': %s", motif_str, e)

    # Scan all proteins
    hits = defaultdict(lambda: defaultdict(list))
    total_scanned = 0
    total_with_hits = 0

    for prot_id, rec in proteins.items():
        seq_str = str(rec.seq)
        has_hit = False
        for motif_str, regex in motif_regexes.items():
            matches = regex.findall(seq_str)
            if matches:
                for sf_id in motif_map[motif_str]:
                    hits[prot_id][sf_id].extend(matches)
                    has_hit = True
        total_scanned += 1
        if has_hit:
            total_with_hits += 1

    logger.info("  Scanned %d proteins; %d have diagnostic motif hits.",
                total_scanned, total_with_hits)
    return hits


# ═══════════════════════════════════════════════════════════════════════════════
# DOMAIN-BASED CLASSIFICATION
# ═══════════════════════════════════════════════════════════════════════════════
def classify_by_domains(protein_domains, ref_db, logger):
    """
    Assign proteins to sub-families based on Pfam domain composition.
    Returns: {protein_id: [(subfamily_id, score, match_details)]}
    """
    logger.info("Classifying proteins by Pfam domain composition ...")

    assignments = defaultdict(list)

    for prot_id, domains in protein_domains.items():
        for sf_id, entry in ref_db.items():
            required = set(entry["pfam_domains"])
            optional = set(entry["optional_pfam"])

            if not required:
                continue

            # Calculate domain match score
            matched_required = required & domains
            matched_optional = optional & domains

            if len(matched_required) > 0:
                # Score: fraction of required domains matched + optional bonus
                req_score = len(matched_required) / len(required)
                opt_bonus = len(matched_optional) * 0.2
                total_score = req_score + opt_bonus

                assignments[prot_id].append({
                    "subfamily_id": sf_id,
                    "family_id": entry["family_id"],
                    "domain_score": round(total_score, 3),
                    "matched_domains": list(matched_required | matched_optional),
                    "required_matched": list(matched_required),
                    "optional_matched": list(matched_optional),
                    "display_name": entry["display_name"],
                })

    # Keep top 3 assignments per protein by score
    for prot_id in assignments:
        assignments[prot_id] = sorted(
            assignments[prot_id], key=lambda x: x["domain_score"], reverse=True
        )[:3]

    total_classified = sum(1 for a in assignments.values() if a)
    logger.info("  Domain-based classification: %d proteins assigned to >=1 sub-family.",
                total_classified)
    return assignments


# ═══════════════════════════════════════════════════════════════════════════════
# COMPOSITE SCORING (LuS-style composite: domain + motif)
# ═══════════════════════════════════════════════════════════════════════════════
def composite_scoring(domain_assignments, motif_hits, ref_db, logger):
    """
    Combine domain-based classification with diagnostic motif hits
    to produce final sub-family assignments with confidence tiers.

    Composite score = domain_score * 0.6 + motif_bonus * 0.4

    Confidence tiers:
        HIGH   — composite >= 0.80  (both domain AND motif present)
        MEDIUM — composite >= 0.50  (domain OR strong motif match)
        LOW    — composite >= 0.30  (partial domain match only)
    """
    logger.info("Computing composite LuS-style scores ...")

    final_assignments = []

    all_prot_ids = set(list(domain_assignments.keys()) + list(motif_hits.keys()))

    for prot_id in all_prot_ids:
        dom_hits = domain_assignments.get(prot_id, [])
        mot_hits = motif_hits.get(prot_id, {})

        # Merge domain and motif information
        sf_scores = defaultdict(lambda: {"domain_score": 0.0, "motif_hits": 0, "motif_strings": []})

        for d in dom_hits:
            sf = d["subfamily_id"]
            sf_scores[sf]["domain_score"] = max(sf_scores[sf]["domain_score"], d["domain_score"])
            sf_scores[sf]["display_name"] = d["display_name"]
            sf_scores[sf]["family_id"] = d["family_id"]
            sf_scores[sf]["matched_domains"] = d["matched_domains"]

        for sf, motifs in mot_hits.items():
            sf_scores[sf]["motif_hits"] = len(motifs)
            sf_scores[sf]["motif_strings"] = motifs[:5]  # cap at 5

        # Compute composite scores
        for sf, scores in sf_scores.items():
            motif_bonus = min(scores["motif_hits"] * 0.4, 0.4)
            composite = scores["domain_score"] * 0.6 + motif_bonus
            scores["composite"] = round(composite, 3)

            if composite >= 0.80:
                scores["confidence"] = "HIGH"
            elif composite >= 0.50:
                scores["confidence"] = "MEDIUM"
            elif composite >= 0.30:
                scores["confidence"] = "LOW"
            else:
                scores["confidence"] = "MARGINAL"

            final_assignments.append({
                "protein_id": prot_id,
                "subfamily_id": sf,
                "family_id": scores.get("family_id", ref_db.get(sf, {}).get("family_id", "Unknown")),
                "display_name": scores.get("display_name", ref_db.get(sf, {}).get("display_name", sf)),
                "composite_score": scores["composite"],
                "confidence": scores["confidence"],
                "domain_score": scores["domain_score"],
                "motif_hits": scores["motif_hits"],
                "motif_strings": ";".join(scores.get("motif_strings", [])),
                "matched_domains": ";".join(scores.get("matched_domains", [])),
            })

    # Deduplicate: keep best composite score per protein per subfamily
    final_df = pd.DataFrame(final_assignments)
    if not final_df.empty:
        final_df = final_df.sort_values("composite_score", ascending=False)
        final_df = final_df.drop_duplicates(subset=["protein_id", "subfamily_id"], keep="first")
        final_df = final_df.drop_duplicates(subset=["protein_id", "display_name"], keep="first")

    logger.info("  Final assignments: %d protein-subfamily pairs.", len(final_df))
    if not final_df.empty:
        confidence_counts = final_df["confidence"].value_counts().to_dict()
    else:
        confidence_counts = {}
    for tier in ["HIGH", "MEDIUM", "LOW", "MARGINAL"]:
        logger.info("    %-10s: %d", tier, confidence_counts.get(tier, 0))

    return final_df


# ═══════════════════════════════════════════════════════════════════════════════
# VISUALIZATION
# ═══════════════════════════════════════════════════════════════════════════════
def generate_visualizations(assignments_df, output_dir, logger):
    """Generate publication-quality figures summarizing classification results."""
    if assignments_df.empty:
        logger.warning("No assignments to visualize.")
        return

    # Journal-style rcParams
    plt.rcParams.update({
        "figure.facecolor": "white", "axes.facecolor": "white",
        "axes.edgecolor": "#333333", "axes.linewidth": 0.6,
        "axes.grid": True, "grid.color": "#F0F0F0", "grid.alpha": 0.45,
        "grid.linewidth": 0.35, "font.family": "sans-serif",
        "font.size": 10, "axes.titlesize": 12, "axes.titleweight": "bold",
        "figure.dpi": 300, "savefig.dpi": 300, "savefig.bbox": "tight",
    })

    palette = ["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F",
               "#8491B4","#91D1C2","#DC9E82","#7E6148","#B09C85"]

    # ── 1. Family-level distribution ─────────────────────────────────────────
    family_counts = assignments_df["family_id"].value_counts().head(25)
    fig, ax = plt.subplots(figsize=(12, 8))
    bars = ax.barh(range(len(family_counts)), family_counts.values,
                   color=[palette[i % len(palette)] for i in range(len(family_counts))],
                   edgecolor="#333333", linewidth=0.3)
    ax.set_yticks(range(len(family_counts)))
    ax.set_yticklabels(family_counts.index, fontsize=9)
    ax.set_xlabel("Number of Genes Assigned")
    ax.set_title("Gene Family Distribution — Sub-Family Classification")
    ax.invert_yaxis()
    for i, v in enumerate(family_counts.values):
        ax.text(v + 1, i, str(v), va="center", fontsize=8, color="#2D2D2D")
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, "family_distribution.pdf"))
    plt.close(fig)
    logger.info("  ✓ family_distribution.pdf")

    # ── 2. Confidence tier pie ───────────────────────────────────────────────
    conf_counts = assignments_df["confidence"].value_counts()
    conf_colors = {"HIGH": "#E64B35", "MEDIUM": "#F39B7F", "LOW": "#91D1C2", "MARGINAL": "#D5D5D5"}
    fig, ax = plt.subplots(figsize=(7, 7))
    wedges, texts, autotexts = ax.pie(
        conf_counts.values, labels=conf_counts.index,
        colors=[conf_colors.get(c, "#CCCCCC") for c in conf_counts.index],
        autopct="%1.1f%%", startangle=90, explode=[0.05] * len(conf_counts),
        textprops={"fontsize": 10}
    )
    for at in autotexts:
        at.set_fontweight("bold")
    ax.set_title("Classification Confidence Tiers")
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, "confidence_tiers_pie.pdf"))
    plt.close(fig)
    logger.info("  ✓ confidence_tiers_pie.pdf")

    # ── 3. Top sub-families bar plot ─────────────────────────────────────────
    sf_counts = assignments_df["display_name"].value_counts().head(30)
    fig, ax = plt.subplots(figsize=(12, 9))
    bars = ax.barh(range(len(sf_counts)), sf_counts.values,
                   color=[palette[i % len(palette)] for i in range(len(sf_counts))],
                   edgecolor="#333333", linewidth=0.3)
    ax.set_yticks(range(len(sf_counts)))
    ax.set_yticklabels(sf_counts.index, fontsize=8)
    ax.set_xlabel("Number of Genes")
    ax.set_title("Top 30 Sub-Families by Gene Count")
    ax.invert_yaxis()
    for i, v in enumerate(sf_counts.values):
        ax.text(v + 0.5, i, str(v), va="center", fontsize=7, color="#2D2D2D")
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, "top_subfamilies_bar.pdf"))
    plt.close(fig)
    logger.info("  ✓ top_subfamilies_bar.pdf")

    # ── 4. Confidence × Family heatmap ───────────────────────────────────────
    cross = pd.crosstab(assignments_df["family_id"], assignments_df["confidence"])
    if not cross.empty:
        fig, ax = plt.subplots(figsize=(10, max(6, len(cross) * 0.3)))
        sns.heatmap(cross, annot=True, fmt="d", cmap="YlOrRd",
                    linewidths=0.5, linecolor="white", cbar_kws={"label": "Gene Count"},
                    ax=ax)
        ax.set_title("Confidence Tier Distribution Across Gene Families")
        ax.set_xlabel("Confidence Tier")
        ax.set_ylabel("Gene Family")
        fig.tight_layout()
        fig.savefig(os.path.join(output_dir, "confidence_family_heatmap.pdf"))
        plt.close(fig)
        logger.info("  ✓ confidence_family_heatmap.pdf")


# ═══════════════════════════════════════════════════════════════════════════════
# HTML REPORT
# ═══════════════════════════════════════════════════════════════════════════════
def generate_html_report(assignments_df, output_dir, logger):
    """Generate a summary HTML report of sub-family classification results."""
    if assignments_df.empty:
        logger.warning("No data for HTML report.")
        return

    n_proteins = assignments_df["protein_id"].nunique()
    n_families = assignments_df["family_id"].nunique()
    n_subfamilies = assignments_df["subfamily_id"].nunique()
    high_conf = (assignments_df["confidence"] == "HIGH").sum()

    # Top families table
    top_fams = (assignments_df.groupby("display_name")
                .agg(n_genes=("protein_id", "nunique"),
                     mean_score=("composite_score", "mean"),
                     high_conf=("confidence", lambda x: (x == "HIGH").sum()))
                .sort_values("n_genes", ascending=False)
                .head(20))

    rows_html = ""
    for sf_name, row in top_fams.iterrows():
        rows_html += f"""<tr>
            <td>{sf_name}</td>
            <td>{int(row['n_genes'])}</td>
            <td>{row['mean_score']:.3f}</td>
            <td>{int(row['high_conf'])}</td></tr>\n"""

    html = f"""<!DOCTYPE html>
<html lang="en">
<head><meta charset="UTF-8">
<title>Gene Family Sub-Classification Report</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{font-family:'Segoe UI',system-ui,sans-serif;line-height:1.6;color:#1a1a2e;background:#f8f9fa;padding:2rem}}
  .container{{max-width:1100px;margin:0 auto}}
  h1{{color:#16213e;border-bottom:3px solid #0f3460;padding-bottom:.5rem;margin-bottom:1.5rem}}
  h2{{color:#0f3460;margin-top:2rem;margin-bottom:.75rem;border-left:4px solid #e94560;padding-left:.75rem}}
  table{{width:100%;border-collapse:collapse;margin:1rem 0}}
  th,td{{padding:.5rem .75rem;border:1px solid #dee2e6;text-align:left}}
  th{{background:#0f3460;color:white}}
  tr:nth-child(even){{background:#f1f3f5}}
  .summary-box{{background:white;border-radius:8px;padding:1.5rem;box-shadow:0 2px 8px rgba(0,0,0,.1);margin:1rem 0}}
  .stat{{font-size:2rem;font-weight:bold;color:#e94560}}
  .stat-label{{font-size:.9rem;color:#6c757d}}
  .stats-grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:1rem}}
  .footer{{margin-top:3rem;padding-top:1rem;border-top:1px solid #dee2e6;color:#6c757d;font-size:.85rem}}
</style></head>
<body><div class="container">
<h1>Gene Family Sub-Classification Report</h1>
<p>Generated {datetime.now():%Y-%m-%d %H:%M:%S} &nbsp;|&nbsp; Classifier v{VERSION}</p>
<h2>Summary</h2>
<div class="summary-box"><div class="stats-grid">
  <div><div class="stat">{n_proteins}</div><div class="stat-label">Proteins Classified</div></div>
  <div><div class="stat">{n_families}</div><div class="stat-label">Major Families</div></div>
  <div><div class="stat">{n_subfamilies}</div><div class="stat-label">Sub-Families Detected</div></div>
  <div><div class="stat">{high_conf}</div><div class="stat-label">High-Confidence</div></div>
</div></div>
<h2>Top 20 Sub-Families</h2>
<table>
<tr><th>Sub-Family</th><th>Genes</th><th>Mean Score</th><th>High Conf.</th></tr>
{rows_html}
</table>
<h2>Methodology</h2>
<p>Classification follows the LuS-style composite scoring: <strong>Pfam domain composition (60%) + diagnostic motif hits (40%)</strong>.</p>
<p>Confidence tiers: <strong>HIGH</strong> (≥0.80, domain+motif verified), <strong>MEDIUM</strong> (≥0.50), <strong>LOW</strong> (≥0.30), <strong>MARGINAL</strong> (&lt;0.30).</p>
<p>Reference database: 80+ sub-family definitions across 20 major gene family categories, each with specific Pfam domains and diagnostic catalytic motifs.</p>
<div class="footer"><p>Gene Family Sub-Classification Engine v{VERSION}</p></div>
</div></body></html>"""

    report_path = os.path.join(output_dir, "subfamily_classification_report.html")
    with open(report_path, "w") as fh:
        fh.write(html)
    logger.info("  ✓ HTML report: %s", report_path)


# ═══════════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════════
def main():
    parser = argparse.ArgumentParser(
        description="LuS-Style Gene Family Sub-Classification Engine v%s" % VERSION
    )
    parser.add_argument("--proteome_faa", required=True,
                        help="Proteome FASTA file (.faa)")
    parser.add_argument("--pfam_tsv", default=None,
                        help="InterProScan/Pfam domain annotation TSV")
    parser.add_argument("--ref_db", default=None,
                        help="Gene family reference TSV (default: auto-detect)")
    parser.add_argument("--output_dir", required=True,
                        help="Output directory for classification results")
    parser.add_argument("--cpus", type=int, default=8,
                        help="Number of CPUs")
    parser.add_argument("--version", action="version",
                        version="Gene Family Classifier v" + VERSION)
    args = parser.parse_args()

    # Auto-detect reference DB
    if args.ref_db is None:
        # Search relative to script location
        script_dir = Path(__file__).resolve().parent
        candidates = [
            script_dir / ".." / ".." / "data" / "references" / "clustering" / "gene_family_reference_database_v2.0.tsv",
            Path(args.output_dir) / ".." / "data" / "references" / "clustering" / "gene_family_reference_database_v2.0.tsv",
        ]
        args.ref_db = next((str(c) for c in candidates if c.exists()), None)

    if not args.ref_db or not os.path.isfile(args.ref_db):
        sys.exit("ERROR: Reference database not found. Provide --ref_db.")

    os.makedirs(args.output_dir, exist_ok=True)
    logger = setup_logging(args.output_dir)

    logger.info("=" * 70)
    logger.info("  Gene Family Sub-Classification Engine v%s", VERSION)
    logger.info("  LuS-Style Composite Scoring: Domain + Motif")
    logger.info("=" * 70)

    # ── Load Reference ───────────────────────────────────────────────────────
    ref_db = load_reference_database(args.ref_db, logger)

    # ── Parse Proteome ───────────────────────────────────────────────────────
    proteins = parse_proteome(args.proteome_faa, logger)

    # ── Parse Pfam Annotations ───────────────────────────────────────────────
    protein_domains = parse_pfam_annotations(args.pfam_tsv, logger)

    # ── Diagnostic Motif Scanning (LuS-style) ────────────────────────────────
    motif_hits = scan_diagnostic_motifs(proteins, ref_db, logger)

    # ── Domain-Based Classification ──────────────────────────────────────────
    domain_assignments = classify_by_domains(protein_domains, ref_db, logger)

    # ── Composite Scoring ────────────────────────────────────────────────────
    assignments_df = composite_scoring(domain_assignments, motif_hits, ref_db, logger)

    # ── Write Outputs ────────────────────────────────────────────────────────
    if not assignments_df.empty:
        out_tsv = os.path.join(args.output_dir, "gene_family_assignments.tsv")
        assignments_df.to_csv(out_tsv, sep="\t", index=False)
        logger.info("  ✓ Assignments TSV: %s (%d rows)", out_tsv, len(assignments_df))

        # Per-family member lists
        members_dir = os.path.join(args.output_dir, "family_members")
        os.makedirs(members_dir, exist_ok=True)
        for family in assignments_df["family_id"].unique():
            fam_df = assignments_df[assignments_df["family_id"] == family]
            fam_df.to_csv(os.path.join(members_dir, f"{family}_members.tsv"), sep="\t", index=False)
        logger.info("  ✓ Per-family member lists: %s/", members_dir)

    # ── Motif hits TSV ──────────────────────────────────────────────────────
    motif_rows = []
    for prot_id, sf_dict in motif_hits.items():
        for sf_id, motifs in sf_dict.items():
            motif_rows.append({
                "protein_id": prot_id,
                "subfamily_id": sf_id,
                "motifs": ";".join(motifs[:10]),
                "n_motifs": len(motifs),
            })
    if motif_rows:
        pd.DataFrame(motif_rows).to_csv(
            os.path.join(args.output_dir, "diagnostic_motif_hits.tsv"),
            sep="\t", index=False
        )
        logger.info("  ✓ Diagnostic motif hits: %d rows", len(motif_rows))

    # ── Visualizations ──────────────────────────────────────────────────────
    generate_visualizations(assignments_df, args.output_dir, logger)

    # ── HTML Report ─────────────────────────────────────────────────────────
    generate_html_report(assignments_df, args.output_dir, logger)

    # ── Summary ─────────────────────────────────────────────────────────────
    logger.info("\n" + "=" * 70)
    logger.info("  Classification complete!")
    logger.info("  Output: %s", args.output_dir)
    logger.info("  Proteins classified: %d", len(proteins))
    logger.info("  Sub-families detected: %d",
                assignments_df["subfamily_id"].nunique() if not assignments_df.empty else 0)
    logger.info("=" * 70)


if __name__ == "__main__":
    main()
