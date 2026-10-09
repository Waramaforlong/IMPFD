#!/usr/bin/env python3
"""
Pathway Mapper — gene/metabolite → KEGG pathway mapping with per-stage
visualization and correlation-network extraction.

Note: despite earlier naming, this module contains NO neural network / GNN.
Networks are built from the real pathway annotation (KEGG_Pathway / KEGG_ko
columns) plus co-expression and gene-metabolite correlations, and are used
only for visualization.
"""
import os, json, re, sys, numpy as np, pandas as pd
import networkx as nx
from collections import defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

PALETTE = ['#E64B35','#4DBBD5','#00A087','#3C5488','#F39B7F','#8491B4','#91D1C2','#DC0000',
           '#7E6148','#B09C85','#D4AC0D','#5D6D7E','#2ECC71','#E67E22','#1ABC9C']

# ── KEGG Pathway database (embedded) ─────────────────────────────────
# Key fungal developmental pathways with KEGG IDs
KEGG_PATHWAYS = {
    # Primary metabolism
    'map00010': 'Glycolysis / Gluconeogenesis',
    'map00020': 'Citrate cycle (TCA cycle)',
    'map00030': 'Pentose phosphate pathway',
    'map00190': 'Oxidative phosphorylation',
    'map00620': 'Pyruvate metabolism',
    # Amino acid metabolism
    'map00250': 'Alanine, aspartate and glutamate metabolism',
    'map00260': 'Glycine, serine and threonine metabolism',
    'map00270': 'Cysteine and methionine metabolism',
    'map00290': 'Valine, leucine and isoleucine biosynthesis',
    'map00330': 'Arginine and proline metabolism',
    'map00360': 'Phenylalanine metabolism',
    'map00380': 'Tryptophan metabolism',
    'map00400': 'Phenylalanine, tyrosine and tryptophan biosynthesis',
    # Lipid metabolism
    'map00061': 'Fatty acid biosynthesis',
    'map00071': 'Fatty acid degradation',
    'map00561': 'Glycerolipid metabolism',
    'map00564': 'Glycerophospholipid metabolism',
    'map00100': 'Steroid biosynthesis',
    'map00900': 'Terpenoid backbone biosynthesis',
    # Secondary metabolism
    'map00940': 'Phenylpropanoid biosynthesis',
    'map00941': 'Flavonoid biosynthesis',
    'map00945': 'Stilbenoid, diarylheptanoid and gingerol biosynthesis',
    'map00950': 'Isoquinoline alkaloid biosynthesis',
    'map00960': 'Tropane, piperidine and pyridine alkaloid biosynthesis',
    'map00965': 'Betacyanin metabolism',
    'map00966': 'Glucosinolate biosynthesis',
    'map00253': 'Tetracycline biosynthesis',
    'map00401': 'Novobiocin biosynthesis',
    'map00521': 'Streptomycin biosynthesis',
    'map01051': 'Biosynthesis of ansamycins',
    'map01055': 'Biosynthesis of vancomycin group antibiotics',
    'map01056': 'Biosynthesis of type II polyketide backbone',
    'map01057': 'Biosynthesis of type II polyketide products',
    # Fungal-specific
    'map00906': 'Carotenoid biosynthesis',
    'map00909': 'Sesquiterpenoid and triterpenoid biosynthesis',
    'map00904': 'Diterpenoid biosynthesis',
    'map00902': 'Monoterpenoid biosynthesis',
    'map00908': 'Zeatin biosynthesis',
    'map00981': 'Fungal type I polyketide biosynthesis',
    # Cell wall / membrane / development
    'map00500': 'Starch and sucrose metabolism',
    'map00520': 'Amino sugar and nucleotide sugar metabolism',
    'map00550': 'Peptidoglycan biosynthesis',
    'map00600': 'Sphingolipid metabolism',
    'map00604': 'Glycosphingolipid biosynthesis',
    'map00562': 'Inositol phosphate metabolism',
    'map04011': 'MAPK signaling pathway - yeast',
    'map04013': 'MAPK signaling pathway - fly',
    'map04111': 'Cell cycle - yeast',
    'map04113': 'Meiosis - yeast',
    'map04120': 'Ubiquitin mediated proteolysis',
    'map04130': 'SNARE interactions in vesicular transport',
    'map04136': 'Autophagy - yeast',
    'map04138': 'Autophagy - animal',
    'map04140': 'Regulation of autophagy',
    'map04146': 'Peroxisome',
    'map04211': 'Longevity regulating pathway',
    'map04212': 'Longevity regulating pathway - worm',
    'map04310': 'Wnt signaling pathway',
    'map04350': 'TGF-beta signaling pathway',
    'map04626': 'Plant-pathogen interaction',
    # Stress response
    'map04071': 'Sphingolipid signaling pathway',
    'map04141': 'Protein processing in endoplasmic reticulum',
    'map04151': 'PI3K-Akt signaling pathway',
    'map04621': 'NOD-like receptor signaling pathway',
}

def build_gene_pathway_map(eggnog_annot_file, rna_genes, ko2pathway_file=None):
    """
    Map genes to KEGG pathways using a REAL functional annotation file
    (eggNOG-mapper '.emapper.annotations' or an equivalent KEGG annotation TSV).

    Real data requirements (no hand-made KO-prefix table is used):
      * the annotation file must contain either
          - a 'KEGG_Pathway' column (e.g. 'map00900,map01100'), or
          - a 'KEGG_ko' column together with a real KO→pathway mapping file
            (--ko2pathway, TSV: <ko>\t<map_id>).
      * if neither is available the function exits with an error stating that
        a real annotation is required.

    Returns: (gene_to_pathway, gene_to_ko)
    """
    if not eggnog_annot_file or not os.path.exists(eggnog_annot_file):
        print("错误:缺少真实输入 eggNOG/KEGG 注释文件 (--eggnog)")
        print("  build_gene_pathway_map 需要真实功能注释 (含 KEGG_Pathway 或 KEGG_ko 列);")
        print("  请先用 eggNOG-mapper / KEGG 注释流程生成注释文件后重试。")
        sys.exit(1)

    # Optional real KO→pathway mapping (e.g. KEGG ko00001 hierarchy export)
    ko2pathway = defaultdict(set)
    if ko2pathway_file:
        if not os.path.exists(ko2pathway_file):
            print(f"错误:缺少真实输入 KO→pathway 映射文件 {ko2pathway_file}")
            sys.exit(1)
        with open(ko2pathway_file) as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.rstrip('\n').split('\t')
                if len(parts) >= 2:
                    ko2pathway[parts[0].strip().lower()].add(parts[1].strip())

    gene_to_ko = defaultdict(set)
    gene_to_pathway = defaultdict(set)
    header = None
    col = {}
    n_data = 0

    def _token_add(sets, tokens):
        for tok in tokens:
            tok = tok.strip().lower()
            if not tok:
                continue
            if tok.startswith('ko:'):
                tok = tok[3:]
            if re.fullmatch(r'k\d{5}', tok):          # KEGG ortholog id
                sets['ko'].add(tok)
            elif re.fullmatch(r'(map|ko)\d{5}', tok):  # KEGG pathway id
                sets['pathway'].add(tok if tok.startswith('map') else 'map' + tok[2:])

    with open(eggnog_annot_file) as f:
        for line in f:
            if line.startswith('##'):
                continue
            if line.startswith('#'):
                header = line.lstrip('#').strip().split('\t')
                col = {name.strip(): i for i, name in enumerate(header)}
                continue
            if not line.strip():
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 2:
                continue
            n_data += 1
            gene_id = parts[col.get('query', 0)].split('.')[0]

            sets = {'ko': set(), 'pathway': set()}
            if 'KEGG_ko' in col and col['KEGG_ko'] < len(parts):
                _token_add(sets, re.split(r'[,;]', parts[col['KEGG_ko']]))
            if 'KEGG_Pathway' in col and col['KEGG_Pathway'] < len(parts):
                _token_add(sets, re.split(r'[,;]', parts[col['KEGG_Pathway']]))
            if header is None:
                # Headerless file: scan all fields for real KEGG identifiers
                field_sets = {'ko': set(), 'pathway': set()}
                _token_add(field_sets, parts)
                sets = field_sets

            gene_to_ko[gene_id] |= sets['ko']
            gene_to_pathway[gene_id] |= sets['pathway']

    if n_data == 0:
        print(f"错误:注释文件没有数据行: {eggnog_annot_file}")
        sys.exit(1)

    has_kegg_cols = ('KEGG_ko' in col) or ('KEGG_Pathway' in col) or (header is None)
    if not has_kegg_cols:
        print(f"错误:注释文件缺少 KEGG 注释列 (KEGG_Pathway / KEGG_ko): {eggnog_annot_file}")
        print("  请提供含 KEGG 注释的 eggNOG/KEGG 文件。")
        sys.exit(1)

    # KO → pathway can only come from a real mapping file
    if ko2pathway:
        for gene, kos in gene_to_ko.items():
            for ko in kos:
                gene_to_pathway[gene] |= ko2pathway.get(ko, set())

    if not gene_to_pathway:
        print("错误:未从注释文件解析到任何真实通路映射 (KEGG_Pathway 为空, 且未提供 --ko2pathway 映射)。")
        print("  手工 KO 前缀表已移除; 请补充 KEGG_Pathway 注释列或提供真实 KO→pathway 映射文件。")
        sys.exit(1)

    return gene_to_pathway, gene_to_ko

def compute_pathway_activity_per_stage(gene_expr, gene_to_pathway, stages=['A','B','C','D','E']):
    """
    Calculate pathway activity scores per developmental stage.
    Returns: DataFrame [pathway × stage]
    """
    pathway_genes = defaultdict(list)
    for gene, pathways in gene_to_pathway.items():
        for pw in pathways:
            if gene in gene_expr.index:
                pathway_genes[pw].append(gene)

    pathway_activity = {}
    for pw, genes in pathway_genes.items():
        if len(genes) < 2:
            continue
        pw_expr = gene_expr.loc[[g for g in genes if g in gene_expr.index]]
        pw_name = KEGG_PATHWAYS.get(pw, pw)
        stage_means = {}
        for s in stages:
            cols = [f'{s}-{r}' for r in range(1, 6)]
            stage_means[s] = pw_expr[cols].values.mean()
        pathway_activity[pw_name] = stage_means

    df = pd.DataFrame(pathway_activity).T
    df.index.name = 'Pathway'
    return df, pathway_genes

def plot_pathway_stage_heatmap(pathway_activity, output_path):
    """Heatmap: pathway × developmental stage"""
    fig, ax = plt.subplots(figsize=(10, max(8, len(pathway_activity) * 0.35)))
    data = pathway_activity.values
    # Z-score per row
    data_z = (data - data.mean(axis=1, keepdims=True)) / (data.std(axis=1, keepdims=True) + 1e-8)

    sns.heatmap(data_z, ax=ax, cmap='RdBu_r', center=0,
               xticklabels=pathway_activity.columns,
               yticklabels=pathway_activity.index,
               cbar_kws={'shrink': 0.5, 'label': 'Activity Z-score'},
               linewidths=0.5, linecolor='#EEEEEE')
    ax.set_title('Pathway Activity Across Developmental Stages', fontsize=14, fontweight='bold', color='#2E7D32')
    ax.set_xlabel('Developmental Stage')
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()
    return output_path

def plot_gene_metabolite_pathway_network(gene_expr, meta_abund, gene_to_pathway,
                                          stage, output_path, top_n_genes=50):
    """Network graph: genes → pathways ← metabolites for a specific stage"""
    cols = [f'{stage}-{r}' for r in range(1, 6)]

    # Top expressed genes
    gene_means = gene_expr[cols].mean(axis=1).sort_values(ascending=False)
    top_genes = gene_means.head(top_n_genes).index

    G = nx.Graph()
    # Add pathway nodes
    pw_genes = defaultdict(list)
    for gene in top_genes:
        g = gene.split('.')[0]
        pathways = gene_to_pathway.get(g, set())
        if not pathways:
            continue
        G.add_node(gene, type='gene', size=gene_means[gene])
        for pw in pathways:
            pw_name = KEGG_PATHWAYS.get(pw, pw)
            G.add_node(pw_name, type='pathway', size=5)
            G.add_edge(gene, pw_name, type='in_pathway')
            pw_genes[pw_name].append(gene)

    # Connect pathways that share genes
    pw_list = list(pw_genes.keys())
    for i in range(len(pw_list)):
        for j in range(i+1, len(pw_list)):
            shared = set(pw_genes[pw_list[i]]) & set(pw_genes[pw_list[j]])
            if len(shared) >= 2:
                G.add_edge(pw_list[i], pw_list[j], type='shared_genes', weight=len(shared))

    # Top metabolites correlated with pathway genes
    top_metabs = meta_abund[cols].mean(axis=1).sort_values(ascending=False).head(20).index
    for metab in top_metabs:
        G.add_node(metab[:50], type='metabolite', size=meta_abund.loc[metab, cols].mean())
        # Connect to most correlated pathway
        for pw_name in pw_list[:5]:
            pw_gene_expr = gene_expr.loc[[g for g in pw_genes[pw_name] if g in gene_expr.index], cols].mean()
            metab_vals = meta_abund.loc[metab, cols]
            if len(pw_gene_expr) > 0:
                corr = np.corrcoef(pw_gene_expr, metab_vals)[0,1]
                if abs(corr) > 0.7:
                    G.add_edge(metab[:50], pw_name, type='correlation', weight=abs(corr))

    if G.number_of_nodes() == 0:
        return None

    # Plot
    fig, ax = plt.subplots(figsize=(14, 10), facecolor='white')
    pos = nx.spring_layout(G, k=1.5, iterations=50, seed=42)

    type_colors = {'gene': '#4DBBD5', 'pathway': '#E64B35', 'metabolite': '#00A087'}
    type_sizes = {'gene': 80, 'pathway': 200, 'metabolite': 100}

    for ntype in ['pathway', 'gene', 'metabolite']:
        nodes = [n for n, d in G.nodes(data=True) if d.get('type') == ntype]
        if nodes:
            sizes = [G.nodes[n].get('size', type_sizes[ntype]) * (3 if ntype == 'pathway' else 1) for n in nodes]
            sizes = [max(s * 0.05, 30) for s in sizes]
            nx.draw_networkx_nodes(G, pos, nodelist=nodes, node_color=type_colors[ntype],
                                  node_size=sizes, alpha=0.85, ax=ax, label=ntype)

    edge_colors = {'in_pathway': '#CCCCCC', 'shared_genes': '#F39B7F', 'correlation': '#2E7D32'}
    for etype, color in edge_colors.items():
        edges = [(u,v) for u,v,d in G.edges(data=True) if d.get('type') == etype]
        if edges:
            nx.draw_networkx_edges(G, pos, edgelist=edges, edge_color=color, alpha=0.4, width=1.5, ax=ax)

    labels = {n: n[:40] for n in G.nodes() if G.nodes[n].get('type') == 'pathway'}
    nx.draw_networkx_labels(G, pos, labels, font_size=7, font_color='#333333', ax=ax)

    ax.set_title(f'Gene-Pathway-Metabolite Network — Stage {stage}', fontsize=14,
                fontweight='bold', color='#2E7D32')
    ax.legend(fontsize=8, loc='upper right')
    ax.axis('off')
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()
    return G

def plot_pathway_cascade(pathway_activity, association_edges, output_path):
    """Pathway activity cascade diagram (association-level annotations only;
    no causal arrows are drawn)."""
    fig, ax = plt.subplots(figsize=(12, 8), facecolor='white')

    stages = pathway_activity.columns.tolist()
    n_pw = min(len(pathway_activity), 10)
    top_pws = pathway_activity.abs().sum(axis=1).sort_values(ascending=False).head(n_pw).index

    # Time series as line plot
    for i, pw in enumerate(top_pws):
        vals = pathway_activity.loc[pw].values
        color = PALETTE[i % len(PALETTE)]
        ax.plot(range(len(stages)), vals, 'o-', color=color, linewidth=2, markersize=8, label=pw[:45])
        # Annotate peak stage
        peak_idx = np.argmax(vals)
        ax.annotate(pw[:20], (peak_idx, vals[peak_idx]), fontsize=6,
                   color=color, ha='center', va='bottom')

    ax.set_xticks(range(len(stages)))
    ax.set_xticklabels(stages, fontsize=11)
    ax.set_xlabel('Developmental Stage', fontsize=12)
    ax.set_ylabel('Pathway Activity', fontsize=12)
    ax.set_title('Pathway Activity Cascades Across Development', fontsize=14,
                fontweight='bold', color='#2E7D32')
    ax.legend(fontsize=7, loc='upper left', ncol=2)
    ax.set_facecolor('#FAFAFA')
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()

def run_pathway_analysis(gene_expr, meta_abund, eggnog_file, output_dir, stages=['A','B','C','D','E'],
                          ko2pathway_file=None):
    """Complete pathway mapping + visualization pipeline (requires real KEGG annotation)"""
    os.makedirs(output_dir, exist_ok=True)
    results = {}

    print("  Building gene→pathway map...")
    gene_to_pathway, gene_to_ko = build_gene_pathway_map(eggnog_file, gene_expr.index,
                                                         ko2pathway_file=ko2pathway_file)

    n_mapped = sum(1 for g in gene_expr.index if gene_to_pathway.get(g.split('.')[0]))
    print(f"  Mapped {n_mapped}/{len(gene_expr.index)} genes to pathways")

    print("  Computing pathway activity per stage...")
    pw_activity, pw_genes = compute_pathway_activity_per_stage(gene_expr, gene_to_pathway, stages)
    pw_activity.to_csv(f"{output_dir}/pathway_activity_detailed.csv")
    results['pathway_activity'] = pw_activity
    results['pathway_genes'] = pw_genes

    print("  Plotting pathway heatmap...")
    plot_pathway_stage_heatmap(pw_activity, f"{output_dir}/pathway_stage_heatmap.png")

    print("  Plotting gene-pathway-metabolite networks per stage...")
    for stage in stages:
        G = plot_gene_metabolite_pathway_network(
            gene_expr, meta_abund, gene_to_pathway, stage,
            f"{output_dir}/network_stage_{stage}.png"
        )
        results[f'network_{stage}'] = G

    print("  Plotting pathway cascades...")
    plot_pathway_cascade(pw_activity, None, f"{output_dir}/pathway_cascade.png")

    return results
