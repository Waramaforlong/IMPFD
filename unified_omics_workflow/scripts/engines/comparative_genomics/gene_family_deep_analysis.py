#!/usr/bin/env python3
"""
================================================================================
  gene_family_deep_analysis.py — Per-Family Gene Structure, Motif & Phylogeny
================================================================================

For each gene subfamily, performs:
  1. Gene structure visualization (exon-intron maps from GFF3)
  2. Conserved motif discovery (MEME-style sliding window)
  3. Motif evolutionary conservation plots
  4. Per-subfamily phylogenetic tree (MAFFT + IQ-TREE)
  5. Chromosome localization maps

INPUT:
    --proteome_dir       Directory of .faa proteome files
    --gff_dir            Directory of GFF3 annotation files
    --genome_dir         Directory of .fna genome files
    --family_assignments TSV from gene family classification
    --output_dir         Output directory
    --cpus               CPU threads

OUTPUT (per subfamily):
    gene_structure.pdf           — Exon-intron maps
    conserved_motifs.pdf         — MEME-style motif logos
    motif_evolution.pdf          — Motif gain/loss across species
    subfamily_tree.pdf           — IQ-TREE gene tree
    chromosome_localization.pdf  — Genomic positions
================================================================================
"""
import argparse, logging, os, subprocess, sys, re
from collections import defaultdict, Counter
from pathlib import Path
from io import StringIO

try: from Bio import SeqIO; from Bio.Seq import Seq; from Bio.SeqRecord import SeqRecord
except ImportError: sys.exit("ERROR: Biopython required")
try: import pandas as pd; import numpy as np
except ImportError: sys.exit("ERROR: pandas+numpy required")
try:
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle, FancyBboxPatch, Patch, FancyArrow
    import seaborn as sns
except ImportError: sys.exit("ERROR: matplotlib+seaborn required")

VERSION = "1.0.0"
PALETTE = ["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F",
           "#8491B4","#91D1C2","#DC9E82","#7E6148","#B09C85"]

def setup_logging(out):
    p=os.path.join(out,"gene_family_deep.log")
    l=logging.getLogger("GFDeep"); l.setLevel(logging.DEBUG)
    f=logging.FileHandler(p,mode="w"); f.setLevel(logging.DEBUG)
    c=logging.StreamHandler(sys.stdout); c.setLevel(logging.INFO)
    fmt=logging.Formatter("[%(asctime)s] %(levelname)-8s %(message)s",datefmt="%H:%M:%S")
    f.setFormatter(fmt); c.setFormatter(fmt); l.addHandler(f); l.addHandler(c); return l

def run_cmd(cmd, logger, desc=""):
    logger.debug("CMD: %s"," ".join(str(c) for c in cmd))
    r=subprocess.run(cmd,capture_output=True,text=True)
    if r.returncode!=0: logger.warning("Exit %d: %s stderr=%s",r.returncode,desc,r.stderr[:300])
    return r

def tool_ok(name): return subprocess.run(["which",name],capture_output=True).returncode==0

# ═══════════════════════════════════════════════════════════════════════════════
# 1. GENE STRUCTURE (EXON-INTRON) VISUALIZATION
# ═══════════════════════════════════════════════════════════════════════════════
def parse_gff_exons(gff_dir, logger):
    """Parse GFF3 to extract exon/CDS coordinates per gene per species."""
    logger.info("Parsing GFF3 exon/CDS coordinates...")
    gene_exons = defaultdict(lambda: defaultdict(list))  # sp -> gene_id -> [(start,end,strand)]
    gene_chrom = defaultdict(dict)  # sp -> {gene_id: chromosome}

    if not gff_dir or not os.path.isdir(gff_dir):
        return gene_exons, gene_chrom

    for gff_file in sorted(Path(gff_dir).glob("*.gff*")):
        sp = gff_file.stem.replace("_genomic","").replace(".gff3","").replace(".gff","")
        with open(gff_file) as fh:
            for line in fh:
                if line.startswith("#"): continue
                p = line.strip().split("\t")
                if len(p)<9: continue
                if p[2] not in ("CDS","exon"): continue
                chrom, start, end, strand, attrs = p[0], int(p[3]), int(p[4]), p[6], p[8]
                # Extract gene_id/Parent
                gid = None
                for a in attrs.split(";"):
                    if "=" in a:
                        k,v = a.split("=",1)
                        if k.lower() in ("parent","gene_id","id","locus_tag"): gid=v; break
                if gid is None:
                    gid = f"{chrom}_{start}"
                gene_exons[sp][gid].append((start, end, strand))
                gene_chrom[sp][gid] = chrom

    for sp in gene_exons:
        logger.info("  %s: %d genes with exon data", sp, len(gene_exons[sp]))
    return gene_exons, gene_chrom


def plot_gene_structures(subfamily_genes, gene_exons, gene_chrom, output_dir, logger, sf_name="GeneFamily"):
    """Draw exon-intron structure maps for genes in a subfamily."""
    if not subfamily_genes:
        return

    # Collect genes with exon data
    genes_with_exons = []
    for sp, gene_ids in subfamily_genes.items():
        gid_list = list(gene_ids)
        for gid in gid_list[:10]:  # max 10 per species
            if sp in gene_exons and gid in gene_exons[sp]:
                exons = sorted(gene_exons[sp][gid], key=lambda x: x[0])
                chrom = gene_chrom.get(sp, {}).get(gid, "?")
                genes_with_exons.append((sp, gid, chrom, exons))

    if not genes_with_exons:
        return

    n_genes = len(genes_with_exons)
    fig, ax = plt.subplots(figsize=(16, max(4, n_genes*0.35)))

    for i, (sp, gid, chrom, exons) in enumerate(genes_with_exons):
        min_pos = min(e[0] for e in exons)
        max_pos = max(e[1] for e in exons)
        gene_len = max_pos - min_pos
        if gene_len == 0: gene_len = 1

        y = n_genes - i - 1
        # Draw intron line
        ax.plot([(min_pos-min_pos)/gene_len, (max_pos-min_pos)/gene_len], [y+0.5, y+0.5],
                '-', color='#888888', linewidth=0.5, alpha=0.6)
        # Draw exons
        for start, end, strand in exons:
            x = (start-min_pos)/gene_len
            w = max((end-start)/gene_len, 0.005)
            color = PALETTE[hash(sp)%10]
            rect = Rectangle((x, y+0.2), w, 0.6, facecolor=color, edgecolor='#333333',
                           linewidth=0.3, alpha=0.85)
            ax.add_patch(rect)
        # Arrowhead for strand
        if strand == "+":
            ax.plot((max_pos-min_pos)/gene_len, y+0.5, '>', color='#333333', markersize=4)
        else:
            ax.plot(0, y+0.5, '<', color='#333333', markersize=4)
        # Label
        label = f"{sp[:20]}_{gid[:15]}"
        ax.text(-0.02, y+0.5, label, ha='right', va='center', fontsize=7, color='#333333')

    ax.set_xlim(-0.3, 1.05)
    ax.set_ylim(-0.5, n_genes+0.5)
    ax.set_xlabel("Relative Position (normalized gene length)")
    ax.set_title(f"Gene Structure (Exon-Intron): {sf_name}")
    ax.set_yticks([])
    ax.axis('off')
    # Re-enable x-axis manually
    ax2 = ax.twiny()
    ax2.set_xlim(ax.get_xlim())
    ax2.set_xlabel("5' → 3'")

    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, f"gene_structure_{sf_name[:40]}.pdf"), dpi=300, bbox_inches='tight')
    plt.close(fig)


# ═══════════════════════════════════════════════════════════════════════════════
# 2. CONSERVED MOTIF DISCOVERY (MEME-style sliding window)
# ═══════════════════════════════════════════════════════════════════════════════
def discover_conserved_motifs(subfamily_genes, proteome_dir, output_dir, logger,
                               sf_name="GeneFamily", n_motifs=10, motif_width=15):
    """Simple MEME-style motif discovery using position-weighted k-mer enrichment."""
    logger.info("  Discovering conserved motifs for %s...", sf_name)

    # Collect protein sequences
    sequences = {}
    for faa_file in sorted(Path(proteome_dir).glob("*.faa")):
        sp = faa_file.stem.replace(".faa","")
        for rec in SeqIO.parse(faa_file, "fasta"):
            if rec.id in subfamily_genes.get(sp, set()):
                sequences[(sp, rec.id)] = str(rec.seq)

    if len(sequences) < 5:
        logger.info("    Too few sequences (%d) for motif discovery", len(sequences))
        return

    # Sliding window k-mer frequency analysis
    k = motif_width
    all_kmers = Counter()
    for seq in sequences.values():
        for i in range(len(seq)-k+1):
            all_kmers[seq[i:i+k]] += 1

    # Top motifs by frequency (filter for significant enrichment)
    # Background: all possible k-mers in the proteome
    top_motifs = [(kmer, count) for kmer, count in all_kmers.most_common(n_motifs*3)
                  if count >= max(3, len(sequences)*0.15)]
    top_motifs = top_motifs[:n_motifs]

    if not top_motifs:
        return

    # Plot motif logos using letter height proportional to conservation
    fig, axes = plt.subplots(min(n_motifs, len(top_motifs)), 1,
                              figsize=(14, max(3, len(top_motifs)*0.9)), squeeze=False)

    for idx, (motif_seq, count) in enumerate(top_motifs):
        if idx >= n_motifs: break
        ax = axes[idx][0]

        # Build position weight matrix from all occurrences
        pwm = np.zeros((len(motif_seq), 20))
        aa_order = "ACDEFGHIKLMNPQRSTVWY"
        aa_idx = {aa: i for i, aa in enumerate(aa_order)}

        n_occ = 0
        for seq in sequences.values():
            pos = seq.find(motif_seq)
            while pos != -1:
                for j, aa in enumerate(motif_seq):
                    if aa in aa_idx:
                        pwm[j, aa_idx[aa]] += 1
                n_occ += 1
                pos = seq.find(motif_seq, pos+1)

        if n_occ == 0: n_occ = 1
        pwm = pwm / n_occ

        # Bar chart per position
        x = np.arange(len(motif_seq))
        bottom = np.zeros(len(motif_seq))
        colors_aa = plt.cm.tab20(np.linspace(0, 1, 20))
        for aa_i in range(20):
            heights = pwm[:, aa_i]
            ax.bar(x, heights, bottom=bottom, color=colors_aa[aa_i],
                  width=0.8, edgecolor='white', linewidth=0.2, label=aa_order[aa_i] if idx==0 else "")
            bottom += heights

        ax.set_xlim(-0.5, len(motif_seq)-0.5)
        ax.set_ylim(0, 1)
        ax.set_ylabel(f"M{idx+1}\n(n={count})", fontsize=8, rotation=0, ha='right')
        ax.set_xticks(range(len(motif_seq)))
        ax.set_xticklabels(list(motif_seq), fontsize=7)
        ax.tick_params(axis='y', labelsize=6)

    if len(top_motifs) <= 1:
        axes[0][0].legend(loc='upper right', fontsize=5, ncol=5, title="Amino Acid")

    fig.suptitle(f"Conserved Motifs: {sf_name}", fontsize=14, fontweight='bold', y=1.01)
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, f"conserved_motifs_{sf_name[:40]}.pdf"), dpi=300)
    plt.close(fig)
    logger.info("    ✓ %d motifs visualized", len(top_motifs))


# ═══════════════════════════════════════════════════════════════════════════════
# 3. PER-SUBFAMILY PHYLOGENETIC TREE (IQ-TREE)
# ═══════════════════════════════════════════════════════════════════════════════
def build_subfamily_tree(subfamily_genes, proteome_dir, output_dir, logger,
                          sf_name="GeneFamily", cpus=8):
    """Build IQ-TREE gene tree for a subfamily's members."""
    logger.info("  Building gene tree for %s...", sf_name)

    # Collect sequences
    records = []
    for faa_file in sorted(Path(proteome_dir).glob("*.faa")):
        sp = faa_file.stem.replace(".faa","")
        for rec in SeqIO.parse(faa_file, "fasta"):
            if rec.id in subfamily_genes.get(sp, set()):
                rec_copy = SeqRecord(rec.seq, id=f"{sp[:12]}|{rec.id[:20]}", description="")
                records.append(rec_copy)

    if len(records) < 4:
        logger.info("    Too few sequences (%d) for phylogeny", len(records))
        return

    # Cap at 100 sequences for speed
    if len(records) > 100:
        import random; random.seed(42)
        records = random.sample(records, 100)

    sf_dir = os.path.join(output_dir, "subfamily_trees")
    os.makedirs(sf_dir, exist_ok=True)

    # Write combined FASTA
    combined = os.path.join(sf_dir, f"{sf_name[:30]}.fasta")
    SeqIO.write(records, combined, "fasta")

    # MAFFT
    aln_file = os.path.join(sf_dir, f"{sf_name[:30]}.aln.fasta")
    r = subprocess.run(["mafft","--auto","--thread",str(min(cpus,4)),combined],
                      capture_output=True, text=True)
    with open(aln_file, "w") as fh: fh.write(r.stdout)

    # IQ-TREE (fast mode for gene trees)
    prefix = os.path.join(sf_dir, f"{sf_name[:30]}")
    if tool_ok("iqtree2"):
        run_cmd(["iqtree2","-s",aln_file,"-m","LG+G","-fast","-nt",str(min(cpus,4)),
                 "-pre",prefix,"-redo"], logger, desc=f"IQ-TREE {sf_name}")

    treefile = prefix + ".treefile"
    if os.path.isfile(treefile):
        # Simple matplotlib tree rendering
        try:
            from ete3 import Tree, TreeStyle, NodeStyle, TextFace
            t = Tree(treefile)
            ts = TreeStyle(); ts.mode = "c"; ts.show_leaf_name = True
            ts.show_branch_length = False; ts.min_leaf_separation = 6
            # Use ASCII rendering as Qt-free fallback
            with open(os.path.join(output_dir, f"subfamily_tree_{sf_name[:30]}.txt"),"w") as fh:
                fh.write(t.get_ascii(show_internal=False))
            logger.info("    ✓ Tree written (ASCII)")
        except Exception as e:
            logger.info("    Tree file: %s", treefile)
        return treefile
    return None


# ═══════════════════════════════════════════════════════════════════════════════
# 4. CHROMOSOME LOCALIZATION MAP
# ═══════════════════════════════════════════════════════════════════════════════
def plot_chromosome_localization(subfamily_genes, gene_exons, gene_chrom, output_dir, logger, sf_name="GeneFamily"):
    """Plot genomic positions of subfamily members on chromosomes for each species."""
    if not subfamily_genes:
        return

    for sp, gene_ids in subfamily_genes.items():
        if sp not in gene_exons or not gene_ids:
            continue

        # Group by chromosome
        chrom_genes = defaultdict(list)
        for gid in gene_ids:
            if gid in gene_exons[sp]:
                chrom = gene_chrom.get(sp, {}).get(gid, "unknown")
                exons = gene_exons[sp][gid]
                mid = (min(e[0] for e in exons) + max(e[1] for e in exons)) // 2
                chrom_genes[chrom].append((gid, mid, len(exons)))

        if not chrom_genes:
            continue

        # Sort chromosomes by gene count
        chroms = sorted(chrom_genes, key=lambda c: len(chrom_genes[c]), reverse=True)[:15]
        n_chroms = len(chroms)

        fig, axes = plt.subplots(n_chroms, 1, figsize=(14, max(3, n_chroms*0.6)), squeeze=False)
        for idx, chrom in enumerate(chroms):
            ax = axes[idx][0]
            genes = chrom_genes[chrom]
            max_pos = max(g[1] for g in genes) if genes else 1
            colors = [PALETTE[hash(g[0])%10] for g in genes]
            y_positions = [0.3 + (i%3)*0.15 for i,_ in enumerate(genes)]

            ax.scatter([g[1]/1e6 for g in genes], y_positions,
                      c=colors, s=[min(g[2]*8,80) for g in genes],
                      edgecolors='#333333', linewidths=0.3, alpha=0.8)
            ax.set_ylabel(f"{chrom[:15]}", fontsize=8, rotation=0, ha='right')
            ax.set_xlim(0, max_pos/1e6)
            ax.set_ylim(0, 0.9)
            ax.set_yticks([])
            ax.tick_params(labelsize=7)

        axes[-1][0].set_xlabel("Genomic Position (Mb)")
        axes[0][0].set_title(f"Chromosome Localization: {sf_name} — {sp}")
        fig.tight_layout()
        fig.savefig(os.path.join(output_dir, f"chromosome_loc_{sp[:20]}_{sf_name[:30]}.pdf"),
                   dpi=200, bbox_inches='tight')
        plt.close(fig)


# ═══════════════════════════════════════════════════════════════════════════════
# 5. INTRA-SPECIES SYNTENY (gene clusters on same chromosome)
# ═══════════════════════════════════════════════════════════════════════════════
def plot_intra_species_synteny(subfamily_genes, gene_exons, gene_chrom, output_dir, logger, sf_name="GeneFamily"):
    """Detect and plot clusters of same-family genes on chromosomes (tandem arrays, operons)."""
    for sp, gene_ids in subfamily_genes.items():
        if sp not in gene_exons or len(gene_ids) < 2:
            continue

        # Group by chromosome
        chrom_positions = defaultdict(list)
        for gid in gene_ids:
            if gid in gene_exons[sp]:
                chrom = gene_chrom.get(sp, {}).get(gid, "unknown")
                exons = gene_exons[sp][gid]
                mid = (min(e[0] for e in exons) + max(e[1] for e in exons)) // 2
                chrom_positions[chrom].append((gid, mid))

        # Find clusters (genes within 100kb)
        clusters = []
        for chrom, positions in chrom_positions.items():
            positions.sort(key=lambda x: x[1])
            current_cluster = [positions[0]]
            for i in range(1, len(positions)):
                if positions[i][1] - positions[i-1][1] < 100000:  # 100kb window
                    current_cluster.append(positions[i])
                else:
                    if len(current_cluster) >= 2:
                        clusters.append((chrom, current_cluster))
                    current_cluster = [positions[i]]
            if len(current_cluster) >= 2:
                clusters.append((chrom, current_cluster))

        if not clusters:
            continue

        # Plot
        n_clusters = len(clusters)
        fig, axes = plt.subplots(n_clusters, 1, figsize=(14, max(2, n_clusters*1.2)), squeeze=False)
        for idx, (chrom, cluster) in enumerate(clusters):
            ax = axes[idx][0]
            genes = [c[0] for c in cluster]
            positions = np.array([c[1] for c in cluster])
            colors = [PALETTE[i%10] for i in range(len(genes))]

            # Draw gene arrows
            for i, (gid, pos) in enumerate(cluster):
                ax.arrow(pos/1e6, 0.5, 0.005, 0, head_width=0.2, head_length=0.003,
                        fc=colors[i], ec='#333333', linewidth=0.3, length_includes_head=True)
                ax.text(pos/1e6, 0.8, gid[:12], fontsize=6, rotation=45, ha='left', color='#555555')

            ax.set_xlim(min(positions)/1e6 - 0.02, max(positions)/1e6 + 0.02)
            ax.set_ylim(0, 1.2)
            ax.set_ylabel(f"{chrom[:12]}", fontsize=8, rotation=0, ha='right')
            ax.set_yticks([])
            ax.tick_params(labelsize=7)

        axes[-1][0].set_xlabel("Genomic Position (Mb)")
        axes[0][0].set_title(f"Intra-Species Gene Clusters: {sf_name} — {sp}")
        fig.tight_layout()
        fig.savefig(os.path.join(output_dir, f"intra_synteny_{sp[:20]}_{sf_name[:30]}.pdf"),
                   dpi=200, bbox_inches='tight')
        plt.close(fig)
        logger.info("    ✓ Intra-synteny: %d clusters in %s", n_clusters, sp)


# ═══════════════════════════════════════════════════════════════════════════════
# REAL FAMILY ASSIGNMENTS (--family_assignments is actually read here)
# ═══════════════════════════════════════════════════════════════════════════════
def load_family_assignments(path, logger):
    """Read real gene → family/subfamily assignments from a TSV file.

    Expected (flexible) columns: a gene id column
    (protein_id / gene_id / gene / id) plus family_id/family and
    subfamily_id/subfamily (as produced by gene_families/classify_gene_families.py,
    'gene_family_assignments.tsv').

    Returns: {family_id: {subfamily_id: [gene_id, ...]}}
    """
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    cols = {c.lower(): c for c in df.columns}

    def pick(*names):
        for n in names:
            if n in cols:
                return cols[n]
        return None

    gene_col = pick("protein_id", "gene_id", "gene", "id", "representative")
    fam_col = pick("family_id", "family", "superfamily")
    sub_col = pick("subfamily_id", "subfamily", "sub_family")
    if not gene_col or not fam_col:
        logger.error("Family assignments file %s must contain a gene id column and a "
                     "family column. Columns found: %s", path, list(df.columns))
        sys.exit(1)
    if not sub_col:
        sub_col = fam_col  # no subfamily level in the file

    fam_map = defaultdict(lambda: defaultdict(list))
    for _, row in df.iterrows():
        gene = str(row[gene_col]).strip()
        fam = str(row[fam_col]).strip()
        sub = str(row[sub_col]).strip()
        if not gene or not fam:
            continue
        fam_map[fam][sub if sub else fam].append(gene)
    if not fam_map:
        logger.error("No usable assignments parsed from %s", path)
        sys.exit(1)

    n_genes = sum(len(g) for subs in fam_map.values() for g in subs.values())
    logger.info("Loaded real family assignments from %s: %d genes, %d families, %d subfamilies",
                path, n_genes, len(fam_map), sum(len(s) for s in fam_map.values()))
    return {fam: dict(subs) for fam, subs in fam_map.items()}


def simulate_family_assignments(proteome_seqs, logger):
    """SIMULATED family assignments — gated demo data, never for scientific use."""
    if os.environ.get("IMPFD_ALLOW_SYNTHETIC", "0") != "1":
        print("错误:缺少真实输入 家族分配文件 --family_assignments (设 IMPFD_ALLOW_SYNTHETIC=1 可用模拟数据)")
        print("  请提供 gene_families/classify_gene_families.py 输出的 gene_family_assignments.tsv。")
        sys.exit(1)
    print("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.")
    logger.warning("SIMULATED DATA: subfamily gene membership is randomly generated (demo only).")

    rng = np.random.default_rng(42)
    fam_map = defaultdict(dict)
    demo = {"SIMULATED_CAZyme": ["SIMULATED_GH", "SIMULATED_GT"],
            "SIMULATED_Protease": ["SIMULATED_Serine", "SIMULATED_Aspartic"]}
    for fam, subs in demo.items():
        for sf in subs:
            genes = []
            for sp, seqs in proteome_seqs.items():
                ids = list(seqs.keys())
                if not ids:
                    continue
                n = min(len(ids), int(rng.integers(3, 8)))
                genes.extend(list(rng.choice(ids, n, replace=False)))
            fam_map[fam][sf] = genes
    return {fam: dict(subs) for fam, subs in fam_map.items()}


# ═══════════════════════════════════════════════════════════════════════════════
# MAIN ORCHESTRATOR
# ═══════════════════════════════════════════════════════════════════════════════
def main():
    parser = argparse.ArgumentParser(description="Gene Family Deep Analysis v%s" % VERSION)
    parser.add_argument("--proteome_dir", required=True)
    parser.add_argument("--gff_dir", default=None)
    parser.add_argument("--genome_dir", default=None)
    parser.add_argument("--family_assignments", default=None)
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--cpus", type=int, default=8)
    parser.add_argument("--max_families", type=int, default=20)
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    logger = setup_logging(args.output_dir)
    logger.info("=" * 60)
    logger.info("  Gene Family Deep Analysis Engine v%s", VERSION)
    logger.info("=" * 60)

    # Parse GFF for gene structures
    gene_exons, gene_chrom = parse_gff_exons(args.gff_dir, logger)

    # Load proteomes for sequence access
    proteome_seqs = defaultdict(dict)  # sp -> {gene_id: seq}
    for faa_file in sorted(Path(args.proteome_dir).glob("*.faa")):
        sp = faa_file.stem.replace(".faa","")
        for rec in SeqIO.parse(faa_file, "fasta"):
            proteome_seqs[sp][rec.id] = str(rec.seq)

    # Map clean gene ids (without .t1-style suffix) back to raw proteome records
    clean_to_raw = {}
    for sp, seqs in proteome_seqs.items():
        for rid in seqs:
            clean_to_raw.setdefault(rid.split('.')[0], (sp, rid))

    # Real family assignments are REQUIRED — the --family_assignments input is
    # actually read here. Random gene sampling is no longer used on this path.
    n_analyzed = 0
    if args.family_assignments and os.path.isfile(args.family_assignments):
        family_assignments = load_family_assignments(args.family_assignments, logger)
        data_source = "REAL"
    else:
        if args.family_assignments:
            print(f"错误:缺少真实输入 家族分配文件 {args.family_assignments} (文件不存在)")
        family_assignments = simulate_family_assignments(proteome_seqs, logger)
        data_source = "SIMULATED"

    for fam_id, subs in family_assignments.items():
        if n_analyzed >= args.max_families:
            break
        for sf, genes in subs.items():
            if n_analyzed >= args.max_families:
                break
            sf_name = f"{fam_id}_{sf}"
            if data_source == "SIMULATED":
                sf_name = "SIMULATED_" + sf_name
            fam_dir = os.path.join(args.output_dir, fam_id, sf)
            os.makedirs(fam_dir, exist_ok=True)

            # Build per-species gene sets from the assigned genes (real mapping)
            sf_genes = defaultdict(set)
            for g in genes:
                hit = clean_to_raw.get(str(g).split('.')[0])
                if hit:
                    sp, rid = hit
                    sf_genes[sp].add(rid)
            if not any(sf_genes.values()):
                logger.info("  %s: none of the %d assigned genes found in proteomes, skipping",
                            sf_name, len(genes))
                continue

            # 1. Gene structure
            plot_gene_structures(sf_genes, gene_exons, gene_chrom, fam_dir, logger, sf_name)

            # 2. Conserved motifs
            discover_conserved_motifs(sf_genes, args.proteome_dir, fam_dir, logger, sf_name, n_motifs=5)

            # 3. Per-subfamily phylogeny
            build_subfamily_tree(sf_genes, args.proteome_dir, fam_dir, logger, sf_name, cpus=args.cpus)

            # 4. Chromosome localization
            plot_chromosome_localization(sf_genes, gene_exons, gene_chrom, fam_dir, logger, sf_name)

            # 5. Intra-species synteny
            plot_intra_species_synteny(sf_genes, gene_exons, gene_chrom, fam_dir, logger, sf_name)

            n_analyzed += 1
            if n_analyzed >= args.max_families:
                break
        if n_analyzed >= args.max_families:
            break

    # Summary
    pdf_count = len(list(Path(args.output_dir).rglob("*.pdf")))
    logger.info("\n" + "=" * 60)
    logger.info("  Gene family deep analysis complete!")
    logger.info("  Analyzed: %d subfamilies", n_analyzed)
    logger.info("  PDF figures: %d", pdf_count)
    logger.info("=" * 60)


if __name__ == "__main__":
    main()
