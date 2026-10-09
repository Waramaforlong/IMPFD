"""Shared utilities: academic palette, plotting helpers, data loading"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.preprocessing import StandardScaler
from sklearn.impute import KNNImputer
from sklearn.decomposition import PCA
import warnings, os, json, pickle
warnings.filterwarnings('ignore')

# ── Academic coordinated color palette ──────────────────────────────
PALETTE = {
    'primary':   '#2E7D32',  # Forest green — biology
    'secondary': '#1565C0',  # Deep blue — data/tech
    'accent':    '#E64B35',  # Warm red — nature palette highlight
    'timepoint': ['#2E7D32','#4DBBD5','#F39B7F','#DC0000','#7E6148','#B09C85','#D4AC0D','#5D6D7E'],
    'module':    ['#E64B35','#4DBBD5','#00A087','#3C5488','#F39B7F','#8491B4','#91D1C2','#DC0000'],
    'pathway':   sns.color_palette("vlag", 10).as_hex(),
    'heatmap':   sns.color_palette("RdBu_r", 100).as_hex(),
    'umap_bg':   '#F5F7FA',
    'association': {'positive':'#E64B35','negative':'#1565C0','neutral':'#B0B0B0'},
}

def set_style():
    """Academic matplotlib style"""
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans','Arial'],
        'font.size': 10, 'axes.titlesize': 13, 'axes.labelsize': 11,
        'axes.spines.top': False, 'axes.spines.right': False,
        'figure.facecolor': 'white', 'axes.facecolor': '#FAFAFA',
        'legend.frameon': False, 'figure.dpi': 150,
    })

def set_seed(seed=42):
    np.random.seed(seed)
    try:
        import torch; torch.manual_seed(seed)
        if torch.cuda.is_available(): torch.cuda.manual_seed_all(seed)
    except: pass

def load_data(rna_csv, meta_csv, metadata_csv):
    """Load and validate input data"""
    rna = pd.read_csv(rna_csv, index_col=0)
    meta = pd.read_csv(meta_csv, index_col=0)
    mdata = pd.read_csv(metadata_csv)
    # Validate
    common = set(rna.columns) & set(meta.columns)
    if len(common) < 5:
        raise ValueError(f"Only {len(common)} common samples between RNA and metabolome")
    rna = rna[list(common)]
    meta = meta[list(common)]
    # Ensure metadata matches
    mdata = mdata[mdata['SampleID'].isin(common)].set_index('SampleID').loc[list(common)].reset_index()
    return rna, meta, mdata

def impute_and_scale(rna, meta):
    """KNN impute metabolome, fill zeros for RNA, then StandardScale"""
    # RNA: fill 0 for missing (already log-transformed)
    rna_filled = rna.fillna(0).replace([np.inf, -np.inf], 0)
    # Metabolome: KNN impute
    imputer = KNNImputer(n_neighbors=5)
    meta_imputed = pd.DataFrame(
        imputer.fit_transform(meta), index=meta.index, columns=meta.columns
    )
    # Scale
    rna_scaled = pd.DataFrame(
        StandardScaler().fit_transform(rna_filled.T).T,
        index=rna_filled.index, columns=rna_filled.columns
    )
    meta_scaled = pd.DataFrame(
        StandardScaler().fit_transform(meta_imputed.T).T,
        index=meta_imputed.index, columns=meta_imputed.columns
    )
    return rna_scaled, meta_scaled

def quick_o2pls_screening(rna, meta, n_joint=3, n_gene=300, n_metab=100):
    """Simplified O2PLS-like screening using SVD on concatenated data"""
    from scipy.linalg import svd
    # Combine scaled data
    X = np.hstack([rna.values.T, meta.values.T])  # [samples, genes+metabs]
    U, S, Vt = svd(X, full_matrices=False)
    # Joint scores
    joint_scores = U[:, :n_joint] * S[:n_joint]
    # Loadings for genes and metabs
    gene_loadings = np.abs(Vt[:n_joint, :rna.shape[0]]).sum(axis=0)
    metab_loadings = np.abs(Vt[:n_joint, rna.shape[0]:]).sum(axis=0)
    # Top N
    top_genes = gene_loadings.argsort()[::-1][:n_gene]
    top_metabs = metab_loadings.argsort()[::-1][:n_metab]
    return (joint_scores, top_genes, top_metabs,
            pd.DataFrame(joint_scores, index=rna.columns,
                        columns=[f'JC{i+1}' for i in range(n_joint)]))

def plot_umap_with_time(Z, time_labels, save_path, title="Developmental Latent Space"):
    from sklearn.manifold import TSNE
    try:
        import umap; reducer = umap.UMAP(random_state=42, n_neighbors=5)
    except:
        reducer = TSNE(n_components=2, random_state=42, perplexity=5)
    Z_2d = reducer.fit_transform(Z)
    fig, ax = plt.subplots(figsize=(8, 6), facecolor='white')
    times = sorted(time_labels.unique())
    colors = PALETTE['timepoint'][:len(times)]
    for i, t in enumerate(times):
        mask = time_labels.values == t
        ax.scatter(Z_2d[mask, 0], Z_2d[mask, 1], c=colors[i], s=80, alpha=0.85,
                  edgecolors='white', linewidth=0.5, label=f'T{t}' if isinstance(t,(int,float)) else str(t))
    # Add trajectory arrow
    centroids = np.array([Z_2d[time_labels.values==t].mean(0) for t in times])
    for i in range(len(centroids)-1):
        ax.arrow(centroids[i,0], centroids[i,1],
                centroids[i+1,0]-centroids[i,0], centroids[i+1,1]-centroids[i,1],
                head_width=0.3, head_length=0.4, fc='gray', ec='gray', alpha=0.6, width=0.05)
    ax.set_title(title, fontweight='bold', color=PALETTE['primary'])
    ax.set_xlabel('UMAP 1'); ax.set_ylabel('UMAP 2')
    ax.legend(fontsize=8, title='Timepoint', title_fontsize=9)
    ax.set_facecolor(PALETTE['umap_bg'])
    plt.tight_layout(); plt.savefig(save_path, dpi=150, bbox_inches='tight'); plt.close()
    return Z_2d

def create_pathway_prior(rna, meta, pathway_json=None):
    """Build prior network: co-expression + KEGG/MetaCyc if available"""
    import networkx as nx
    G = nx.Graph()
    gene_names = list(rna.index)
    metab_names = list(meta.index)

    # Add nodes
    for g in gene_names: G.add_node(g, type='gene')
    for m in metab_names: G.add_node(m, type='metabolite')

    # Co-expression edges (top correlations)
    rna_corr = rna.T.corr().values
    n = len(gene_names)
    for i in range(n):
        for j in range(i+1, n):
            if abs(rna_corr[i,j]) > 0.85:
                G.add_edge(gene_names[i], gene_names[j], type='coexpression', weight=abs(rna_corr[i,j]))

    # Gene-metabolite correlations
    gm_corr = pd.concat([rna.T, meta.T], axis=1).corr().values
    for i in range(n):
        for j in range(len(metab_names)):
            if abs(gm_corr[i, n+j]) > 0.7:
                G.add_edge(gene_names[i], metab_names[j], type='catalytic', weight=abs(gm_corr[i, n+j]))

    # Load external pathway info if provided
    if pathway_json and os.path.exists(pathway_json):
        with open(pathway_json) as f:
            ext = json.load(f)
            for edge in ext.get('edges', []):
                G.add_edge(edge['source'], edge['target'],
                          type=edge.get('type', 'pathway'),
                          weight=edge.get('weight', 0.5))
    return G
