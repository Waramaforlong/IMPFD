#!/usr/bin/env python3
"""
真菌发育多组学深度学习关联分析流水线 v4.0
Modules A-F: O2PLS → VAE → Attention → GNN → Predictive association (exploratory) → Report
Author: Unified Fungal Multi-Omics Workflow
"""
import os, sys, json, time, pickle, warnings, argparse
import numpy as np
import pandas as pd
import networkx as nx
from scipy import stats
from collections import defaultdict, Counter
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader, TensorDataset
from torch.optim import AdamW
from torch.optim.lr_scheduler import ReduceLROnPlateau

from sklearn.cluster import SpectralClustering
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import train_test_split
from sklearn.metrics import mean_squared_error

# Import shared utils
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from developmental_dl.utils import *

# ═══════════════════════════════════════════════════════════════════════
# Module B: VAE — Joint Latent Space Learning
# ═══════════════════════════════════════════════════════════════════════
class JointVAE(nn.Module):
    """Multi-omics Variational Autoencoder with dual encoders"""
    def __init__(self, gene_dim, metab_dim, latent_dim=16, dropout=0.3):
        super().__init__()
        # Gene encoder
        self.gene_enc = nn.Sequential(
            nn.Linear(gene_dim, 128), nn.BatchNorm1d(128), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(128, 64), nn.BatchNorm1d(64), nn.ReLU(), nn.Dropout(dropout),
        )
        # Metab encoder
        self.metab_enc = nn.Sequential(
            nn.Linear(metab_dim, 64), nn.BatchNorm1d(64), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(64, 32), nn.BatchNorm1d(32), nn.ReLU(), nn.Dropout(dropout),
        )
        # Latent space
        self.fc_mu = nn.Linear(64+32, latent_dim)
        self.fc_logvar = nn.Linear(64+32, latent_dim)
        # Decoders
        self.gene_dec = nn.Sequential(
            nn.Linear(latent_dim, 64), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(64, 128), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(128, gene_dim),
        )
        self.metab_dec = nn.Sequential(
            nn.Linear(latent_dim, 32), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(32, 64), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(64, metab_dim),
        )

    def encode(self, g, m):
        h_g = self.gene_enc(g)
        h_m = self.metab_enc(m)
        h = torch.cat([h_g, h_m], dim=1)
        return self.fc_mu(h), self.fc_logvar(h)

    def reparameterize(self, mu, logvar):
        std = torch.exp(0.5 * logvar)
        eps = torch.randn_like(std)
        return mu + eps * std

    def forward(self, g, m):
        mu, logvar = self.encode(g, m)
        z = self.reparameterize(mu, logvar)
        g_recon = self.gene_dec(z)
        m_recon = self.metab_dec(z)
        return g_recon, m_recon, mu, logvar, z

    def loss(self, g, m, g_recon, m_recon, mu, logvar, beta=0.01):
        recon_loss = F.mse_loss(g_recon, g) + F.mse_loss(m_recon, m)
        kl_loss = -0.5 * torch.sum(1 + logvar - mu.pow(2) - logvar.exp()) / g.size(0)
        return recon_loss + beta * kl_loss, recon_loss, kl_loss

# ═══════════════════════════════════════════════════════════════════════
# Module C: Self-Attention Gene Module Discovery
# ═══════════════════════════════════════════════════════════════════════
class GeneSelfAttention(nn.Module):
    """Single-head Self-Attention for gene co-regulation discovery"""
    def __init__(self, d_model=32, dropout=0.3):
        super().__init__()
        self.query = nn.Linear(d_model, d_model, bias=False)
        self.key = nn.Linear(d_model, d_model, bias=False)
        self.value = nn.Linear(d_model, d_model, bias=False)
        self.dropout = nn.Dropout(dropout)
        self.scale = d_model ** -0.5

    def forward(self, x):
        """x: [batch, n_genes, d_model]"""
        Q, K, V = self.query(x), self.key(x), self.value(x)
        attn = (Q @ K.transpose(-2, -1)) * self.scale
        attn = F.softmax(attn, dim=-1)
        attn = self.dropout(attn)
        out = attn @ V
        return out, attn

def discover_gene_modules(expression_matrix, n_modules=5, top_pct=0.10):
    """Use self-attention + spectral clustering to find gene modules"""
    n_genes, n_samples = expression_matrix.shape
    # Project genes into embedding space via PCA
    n_pca = min(32, n_samples - 1, n_genes - 1)
    proj = PCA(n_components=n_pca).fit_transform(expression_matrix.values)
    proj_tensor = torch.tensor(proj, dtype=torch.float32).unsqueeze(0)  # [1, n_genes, d]

    attention = GeneSelfAttention(d_model=n_pca)
    _, attn_weights = attention(proj_tensor)
    attn_mat = attn_weights.squeeze(0).detach().numpy()  # [n_genes, n_genes]

    # Row-normalize and threshold
    attn_mat = attn_mat / (attn_mat.sum(axis=1, keepdims=True) + 1e-8)
    threshold = np.percentile(attn_mat, 100 * (1 - top_pct))
    attn_thresh = attn_mat * (attn_mat > threshold)

    # Spectral clustering
    if n_genes > n_modules:
        clustering = SpectralClustering(n_clusters=n_modules, affinity='precomputed',
                                        random_state=42, assign_labels='cluster_qr')
        clusters = clustering.fit_predict(attn_thresh + attn_thresh.T)
    else:
        clusters = np.arange(n_genes) % n_modules

    # Module assignment
    gene_names = expression_matrix.index.tolist()
    module_assign = {gene_names[i]: int(clusters[i]) for i in range(n_genes)}

    # Hub genes per module (top attention sum)
    hubs = {}
    for mod in range(n_modules):
        mod_indices = np.where(clusters == mod)[0]
        if len(mod_indices) > 0:
            scores = attn_mat[mod_indices].sum(axis=1)
            top3 = mod_indices[scores.argsort()[::-1][:3]]
            hubs[mod] = [gene_names[i] for i in top3]

    # Average expression per module over time
    mod_curves = {}
    for mod in range(n_modules):
        mod_genes = [g for g, m in module_assign.items() if m == mod]
        if mod_genes:
            mod_curves[mod] = expression_matrix.loc[mod_genes].mean(axis=0)

    return module_assign, hubs, mod_curves, attn_mat

# ═══════════════════════════════════════════════════════════════════════
# Module D: GNN Pathway Activity Scoring (GraphSAGE-like)
# ═══════════════════════════════════════════════════════════════════════
class SimpleGraphSAGE(nn.Module):
    """2-layer GraphSAGE for heterogeneous graph node embedding"""
    def __init__(self, in_dim=32, hidden=32, out_dim=8, dropout=0.3):
        super().__init__()
        self.conv1 = nn.Linear(in_dim * 2, hidden)  # self + neighbor mean
        self.conv2 = nn.Linear(hidden * 2, out_dim)
        self.dropout = nn.Dropout(dropout)
        self.norm1 = nn.LayerNorm(hidden)
        self.norm2 = nn.LayerNorm(out_dim)

    def forward(self, x, adj):
        """x: [N, in_dim], adj: [N, N] normalized"""
        neigh = adj @ x  # mean aggregate
        h1 = self.conv1(torch.cat([x, neigh], dim=1))
        h1 = self.norm1(F.relu(h1))
        h1 = self.dropout(h1)
        neigh2 = adj @ h1
        h2 = self.conv2(torch.cat([h1, neigh2], dim=1))
        h2 = self.norm2(F.relu(h2))
        return h2

def score_pathway_activity(rna, meta, module_assign, prior_graph, pathway_map=None, n_pathways=20):
    """GNN-embedding-weighted pathway activity scoring.

    Requires a real pathway → gene-set map {pathway_id: [gene_id, ...]}
    (e.g. exported from KEGG / eggNOG annotations). Pathway activity of each
    sample is the GNN-embedding-weighted mean expression of the pathway's
    member genes. No random values are produced.
    """
    if not pathway_map:
        print("错误:缺少真实输入 通路基因集映射文件 (--pathway-map, JSON: {pathway_id: [gene_id, ...]})")
        print("  score_pathway_activity 需要真实通路-基因映射才能计算通路活性;请提供 KEGG/eggNOG 导出的映射文件。")
        sys.exit(1)

    # Build heterogeneous graph from prior network
    gene_list = list(rna.index)
    metab_list = list(meta.index)

    # Real pathway nodes taken from the provided mapping (no pseudo-pathways)
    pw_names = [pw for pw in pathway_map
                if len([g for g in pathway_map[pw] if g in rna.index]) >= 2][:n_pathways]
    if not pw_names:
        print("错误:缺少真实输入 有效通路基因集 (通路映射中没有任何通路在表达矩阵中拥有 >=2 个基因)")
        sys.exit(1)

    all_nodes = gene_list + metab_list + pw_names
    N = len(all_nodes)
    node_idx = {n: i for i, n in enumerate(all_nodes)}

    # Feature matrix: real gene expression, real metabolite abundance, pathway zero-init
    X = np.zeros((N, 32))
    for i, g in enumerate(gene_list):
        vals = np.asarray(rna.loc[g].values, dtype=float).ravel()
        k = min(8, len(vals))
        X[i, :k] = vals[:k]
        X[i, 8] = np.mean(vals)
        X[i, 9] = np.std(vals)
    for i, m in enumerate(metab_list):
        idx = len(gene_list) + i
        vals = np.asarray(meta.loc[m].values, dtype=float).ravel()
        k = min(8, len(vals))
        X[idx, 16:16+k] = vals[:k]
        X[idx, 24] = np.mean(vals)
        X[idx, 25] = np.std(vals)

    # Adjacency: co-expression + module co-membership + prior graph + pathway membership
    adj = np.zeros((N, N))
    for gi, g in enumerate(gene_list):
        gv = np.asarray(rna.loc[g].values, dtype=float).ravel()
        for gj, g2 in enumerate(gene_list):
            if gi != gj:
                g2v = np.asarray(rna.loc[g2].values, dtype=float).ravel()
                if np.std(gv) > 0 and np.std(g2v) > 0:
                    corr = np.corrcoef(gv, g2v)[0, 1]
                    if not np.isnan(corr) and abs(corr) > 0.7:
                        adj[gi, gj] = abs(corr)
                if module_assign.get(g) is not None and module_assign.get(g) == module_assign.get(g2):
                    adj[gi, gj] = max(adj[gi, gj], 0.5)
    # Use prior graph edges
    if prior_graph is not None:
        for u, v, d in prior_graph.edges(data=True):
            if u in node_idx and v in node_idx:
                i, j = node_idx[u], node_idx[v]
                adj[i, j] = max(adj[i, j], d.get('weight', 0.5))
    # Pathway membership edges (from the real pathway map)
    membership = {}
    for pw in pw_names:
        members = [g for g in pathway_map[pw] if g in node_idx]
        membership[pw] = members
        for g in members:
            i, j = node_idx[pw], node_idx[g]
            adj[i, j] = max(adj[i, j], 1.0)
            adj[j, i] = max(adj[j, i], 1.0)

    # Normalize adjacency
    rowsum = adj.sum(axis=1, keepdims=True) + 1e-8
    adj_norm = adj / rowsum

    # GNN forward (real node embeddings)
    gnn = SimpleGraphSAGE(in_dim=32)
    x_tensor = torch.tensor(X, dtype=torch.float32)
    adj_tensor = torch.tensor(adj_norm, dtype=torch.float32)
    with torch.no_grad():
        embeddings = gnn(x_tensor, adj_tensor).numpy()

    # Pathway activity = embedding-weighted mean member-gene expression per sample
    pathway_activity = {}
    for pw in pw_names:
        members = membership[pw]
        if len(members) < 2:
            continue
        pw_emb = embeddings[node_idx[pw]]
        w = embeddings[[node_idx[g] for g in members]] @ pw_emb
        w = np.abs(w)
        if not np.isfinite(w).all() or w.sum() <= 0:
            w = np.ones(len(members))
        w = w / w.sum()
        expr = np.asarray(rna.loc[members].values, dtype=float)  # [genes, samples]
        pathway_activity[pw] = (expr.T * w).sum(axis=1)          # [samples]
    if not pathway_activity:
        print("错误:通路映射与表达矩阵无有效重叠基因,无法计算通路活性")
        sys.exit(1)
    return pathway_activity

# ═══════════════════════════════════════════════════════════════════════
# Module E: Temporal Predictive Association (Granger-style, exploratory)
# ═══════════════════════════════════════════════════════════════════════
def granger_association_test(pathway_activity, association_lag=1, n_perm=100, seed=42,
                             min_improvement=0.10):
    """Granger-style predictive association test between pathway pairs (exploratory).

    For each ordered pathway pair (i → j):
      1. Fit a lagged autoregressive baseline predicting j from j's own past.
      2. Fit a full model that additionally uses i's past.
      3. Permutation test: shuffle the predictor's (i) time course, refit the
         full model and recompute the prediction error; the p-value is the
         fraction of shuffles whose error improvement is >= the observed one.

    p-values are computed from real permutations of the predictor (they are not
    constant). Results describe *predictive association*, not causation.
    """
    rng = np.random.default_rng(seed)
    pw_names = list(pathway_activity.keys())
    n_pw = len(pw_names)
    # Extract activity matrix [timepoints, pathways]
    act_mat = np.column_stack([pathway_activity[pw] for pw in pw_names])
    n_time = act_mat.shape[0]

    def _rss(design, target):
        coef, *_ = np.linalg.lstsq(design, target, rcond=None)
        resid = target - design @ coef
        return float(np.sum(resid ** 2))

    association_edges = []
    for i in range(n_pw):
        for j in range(n_pw):
            if i == j: continue
            # Prepare data: predict j's present from j's and i's past
            y, x_self, x_pred = [], [], []
            for t in range(association_lag, n_time):
                y.append(act_mat[t, j])
                x_self.append(act_mat[t-association_lag, j])
                x_pred.append(act_mat[t-association_lag, i])
            if len(y) < 4:
                continue
            y = np.asarray(y, dtype=float)
            D_base = np.column_stack([np.ones(len(y)), x_self])
            D_full = np.column_stack([np.ones(len(y)), x_self, x_pred])

            rss_base = _rss(D_base, y)
            rss_full = _rss(D_full, y)
            improvement = rss_base - rss_full
            if rss_base <= 0 or improvement <= 0:
                continue
            if improvement < min_improvement * rss_base:  # >=10% error reduction
                continue

            # Permutation test: shuffle the predictor, refit, recompute error
            n_ge = 0
            x_pred_arr = np.asarray(x_pred, dtype=float)
            for _ in range(n_perm):
                D_perm = np.column_stack([np.ones(len(y)), x_self,
                                          x_pred_arr[rng.permutation(len(x_pred_arr))]])
                if (rss_base - _rss(D_perm, y)) >= improvement:
                    n_ge += 1
            p_val = (n_ge + 1) / (n_perm + 1)
            if p_val < 0.05:
                association_edges.append((pw_names[i], pw_names[j],
                                          association_lag, float(p_val)))

    # Build DiGraph
    G = nx.DiGraph()
    G.add_nodes_from(pw_names)
    for src, dst, lag, pval in association_edges:
        G.add_edge(src, dst, lag=lag, pvalue=pval)
    return G, association_edges

# ═══════════════════════════════════════════════════════════════════════
# Module F: Report & Interpretability
# ═══════════════════════════════════════════════════════════════════════
def compute_shap_like_importance(vae, rna_data, meta_data, n_top=20):
    """Simplified feature importance via gradient saliency"""
    vae.eval()
    g_tensor = torch.tensor(rna_data.values.T, dtype=torch.float32)
    m_tensor = torch.tensor(meta_data.values.T, dtype=torch.float32)
    g_tensor.requires_grad = True
    m_tensor.requires_grad = True

    _, _, mu, _, z = vae(g_tensor, m_tensor)
    z_norm = torch.norm(z)

    # Gradient w.r.t. input
    z_norm.backward()
    gene_importance = g_tensor.grad.abs().mean(dim=0).detach().numpy()
    metab_importance = m_tensor.grad.abs().mean(dim=0).detach().numpy()

    top_genes = np.argsort(gene_importance)[::-1][:n_top]
    top_metabs = np.argsort(metab_importance)[::-1][:n_top]

    return (list(zip(rna_data.index[top_genes], gene_importance[top_genes])),
            list(zip(meta_data.index[top_metabs], metab_importance[top_metabs])))

def latent_time_consistency(Z, time_labels):
    """Fraction of samples whose nearest neighbour in latent space shares the
    same timepoint, with the random-chance level, computed from the real
    latent embedding (used instead of a hard-coded trajectory claim)."""
    Z = np.asarray(Z, dtype=float)
    labels = np.asarray(list(time_labels))
    n = Z.shape[0]
    if n < 3:
        return None
    d = np.sqrt(((Z[:, None, :] - Z[None, :, :]) ** 2).sum(axis=2))
    np.fill_diagonal(d, np.inf)
    nn = d.argmin(axis=1)
    same = float(np.mean(labels[nn] == labels))
    counts = Counter(labels)
    chance = float(sum((c / n) ** 2 for c in counts.values()))
    return {'same_timepoint_nn_fraction': round(same, 4),
            'chance_level': round(chance, 4),
            'n_samples': int(n)}

def generate_report(results, output_dir, metadata):
    """Generate comprehensive Markdown report"""
    report_path = os.path.join(output_dir, "developmental_dl_report.md")
    with open(report_path, 'w') as f:
        f.write(f"# 真菌发育多组学深度学习关联分析报告\n\n")
        f.write(f"**生成时间**: {time.strftime('%F %T')}\n\n")
        f.write(f"## 1. 数据概况\n\n")
        f.write(f"- 时间点: {sorted(metadata['TimePoint'].unique())}\n")
        f.write(f"- 样本数: {len(metadata)}\n")
        f.write(f"- 潜变量维度: {results.get('latent_dim', 16)}\n\n")

        f.write(f"## 2. 发育潜空间 (VAE)\n\n")
        f.write(f"![Developmental Trajectory](umap_developmental.png)\n\n")
        tc = results.get('latent_time_consistency')
        if tc:
            f.write(f"潜空间最近邻同一时间点比例: {tc['same_timepoint_nn_fraction']:.1%} "
                    f"(随机基线 {tc['chance_level']:.1%}, n={tc['n_samples']})。\n")
            if tc['same_timepoint_nn_fraction'] > tc['chance_level']:
                f.write("(该指标提示潜空间与时间点存在关联, 属探索性指标)\n\n")
            else:
                f.write("(该指标未高于随机基线, 潜空间未见明显时间结构)\n\n")
        else:
            f.write("样本数不足, 未计算潜空间-时间点一致性指标。\n\n")

        f.write(f"## 3. 基因共调控模块\n\n")
        f.write(f"共识别 {results.get('n_modules', 5)} 个功能模块。\n\n")
        if 'hubs' in results:
            f.write("### Hub基因\n\n")
            for mod, genes in results['hubs'].items():
                f.write(f"- **模块 {mod}**: {', '.join(genes[:3])}\n")

        f.write(f"\n## 4. 通路活性与级联\n\n")
        f.write(f"![Pathway Activity](pathway_heatmap.png)\n\n")

        f.write(f"## 5. 时序预测关联 (探索性, 非因果)\n\n")
        if 'association_edges' in results and results['association_edges']:
            f.write(f"识别到 {len(results['association_edges'])} 条显著关联边 "
                    f"(Granger-style predictive association, exploratory; 不可解释为因果关系)。\n\n")
            for src, dst, lag, pval in results['association_edges'][:5]:
                f.write(f"- **{src}** → **{dst}** (滞后={lag}时间点, permutation p={pval:.3f})\n")
        else:
            f.write("未检测到显著的时序预测关联边。\n\n")

        f.write(f"\n## 6. 推荐验证靶点\n\n")
        f.write("### Top 5 基因\n")
        for g, score in results.get('top_genes', [])[:5]:
            f.write(f"- {g} (importance={score:.4f})\n")
        f.write("\n### Top 5 代谢物\n")
        for m, score in results.get('top_metabs', [])[:5]:
            f.write(f"- {m} (importance={score:.4f})\n")

        f.write(f"\n---\n*Generated by Developmental DL Pipeline v4.0*\n")

    return report_path

# ═══════════════════════════════════════════════════════════════════════
# Main Pipeline Entry (v4.0 — gene-level)
# ═══════════════════════════════════════════════════════════════════════
def run_developmental_dl(rna_csv, meta_csv, metadata_csv, pathway_json=None,
                          bgc_gff=None, output_dir="./results", n_joint_genes=300,
                          n_joint_metabs=100, latent_dim=16, n_modules=5,
                          association_lag=1, seed=42,
                          gene_families=None, superfamilies=None,
                          pathway_gene_map=None):
    """
    v4.5 — 支持基因家族模式
    若提供 gene_families ({fam_id: [gene_ids]})，则先聚合到家族级别再分析
    pathway_gene_map: 真实通路基因集映射 JSON 文件 ({pathway_id: [gene_id, ...]});
                      通路活性评分必需 (KEGG/eggNOG 导出), 缺失时报错退出。
    """
    set_seed(seed); set_style()
    os.makedirs(output_dir, exist_ok=True)
    results = {'latent_dim': latent_dim, 'n_modules': n_modules}

    print("="*60)
    print("  Fungal Developmental Multi-Omics DL Pipeline v4.5")
    print(f"  Output: {output_dir}  |  Seed: {seed}")
    print("="*60)

    # ═══ Module A: Data loading + Family aggregation (if provided) ═══
    print("\n[A] Loading data...")
    rna, meta, mdata = load_data(rna_csv, meta_csv, metadata_csv)
    rna_s, meta_s = impute_and_scale(rna, meta)

    # Real pathway → gene-set map (required for pathway activity scoring)
    pathway_map = None
    if pathway_gene_map:
        if not os.path.exists(pathway_gene_map):
            print(f"错误:缺少真实输入 通路基因集映射文件 {pathway_gene_map}")
            sys.exit(1)
        with open(pathway_gene_map) as f:
            loaded_map = json.load(f)
        if isinstance(loaded_map, dict) and loaded_map:
            pathway_map = {str(k): list(v) for k, v in loaded_map.items()}
        else:
            print(f"错误:通路基因集映射文件格式错误 (需为 JSON dict: {{pathway_id: [gene_id, ...]}}): {pathway_gene_map}")
            sys.exit(1)

    if gene_families:
        # ── Gene-family mode: aggregate to families first ──
        print(f"  Gene-family mode: {len(gene_families)} families provided")
        fam_expr = {}
        valid_fams = {}
        for fam_id, genes in gene_families.items():
            valid = [g for g in genes if g in rna_s.index]
            if len(valid) >= 2:
                fam_expr[fam_id] = rna_s.loc[valid].mean()
                valid_fams[fam_id] = valid

        fam_expr_df = pd.DataFrame(fam_expr).T
        print(f"  Family expression: {fam_expr_df.shape[0]} families × {fam_expr_df.shape[1]} samples")

        # O2PLS on families × metabolites
        joint_scores, top_fam_idx, top_metabs, jc_df = quick_o2pls_screening(
            fam_expr_df.T, meta_s, n_gene=min(200, len(fam_expr_df)), n_metab=n_joint_metabs
        )
        rna_top = fam_expr_df.iloc[top_fam_idx[:min(200, len(top_fam_idx))]]
        meta_top = meta_s.iloc[top_metabs]
        results['family_mode'] = True
        results['family_expr'] = fam_expr_df
        results['family_map'] = valid_fams
        print(f"  Selected: {rna_top.shape[0]} families, {meta_top.shape[0]} metabolites")
    else:
        # ── Standard gene-level mode ──
        joint_scores, top_genes, top_metabs, jc_df = quick_o2pls_screening(
            rna_s, meta_s, n_gene=n_joint_genes, n_metab=n_joint_metabs
        )
        rna_top = rna_s.iloc[top_genes]
        meta_top = meta_s.iloc[top_metabs]
        results['family_mode'] = False
        print(f"  Selected: {len(top_genes)} genes, {len(top_metabs)} metabolites")

    jc_df.to_csv(f"{output_dir}/joint_components.csv")

    # ═══ Module B: VAE joint latent space ═══
    print("\n[B] Training Joint VAE...")
    g_data = torch.tensor(rna_top.values.T, dtype=torch.float32)
    m_data = torch.tensor(meta_top.values.T, dtype=torch.float32)
    n_samples = g_data.shape[0]

    vae = JointVAE(rna_top.shape[0], meta_top.shape[0], latent_dim=latent_dim)
    opt = AdamW(vae.parameters(), lr=0.001, weight_decay=1e-4)
    scheduler = ReduceLROnPlateau(opt, patience=5, factor=0.5)
    best_loss = float('inf'); patience = 10; no_improve = 0

    for epoch in range(200):
        vae.train(); opt.zero_grad()
        g_r, m_r, mu, lv, z = vae(g_data, m_data)
        loss, r_loss, kl = vae.loss(g_data, m_data, g_r, m_r, mu, lv)
        loss.backward(); opt.step(); scheduler.step(loss.item())

        if loss.item() < best_loss:
            best_loss = loss.item(); no_improve = 0
            torch.save(vae.state_dict(), f"{output_dir}/vae_model.pt")
        else:
            no_improve += 1
            if no_improve >= patience: break
        if epoch % 50 == 0:
            print(f"  Epoch {epoch}: loss={loss.item():.4f} (recon={r_loss.item():.4f}, kl={kl.item():.4f})")

    # Extract latent Z
    vae.eval()
    with torch.no_grad():
        _, _, _, _, Z = vae(g_data, m_data)
    Z_np = Z.numpy()
    results['latent_z'] = Z_np
    np.save(f"{output_dir}/latent_z.npy", Z_np)

    # UMAP
    time_labels = mdata['TimePoint'] if 'TimePoint' in mdata.columns else pd.Series(range(n_samples))
    plot_umap_with_time(Z_np, time_labels, f"{output_dir}/umap_developmental.png")

    # Quantitative latent-space metric (replaces hard-coded trajectory claims)
    results['latent_time_consistency'] = latent_time_consistency(Z_np, time_labels)
    if results['latent_time_consistency']:
        tc = results['latent_time_consistency']
        print(f"  Latent/timepoint NN consistency: {tc['same_timepoint_nn_fraction']:.1%} "
              f"(chance {tc['chance_level']:.1%})")

    # ═══ Module C: Attention gene modules ═══
    print("\n[C] Attention-based gene module discovery...")
    mod_assign, hubs, mod_curves, attn_mat = discover_gene_modules(rna_top, n_modules=n_modules)
    results['hubs'] = hubs
    results['module_assignment'] = mod_assign
    with open(f"{output_dir}/module_assignment.json", 'w') as f:
        json.dump(mod_assign, f, indent=2)

    # Module expression curves plot
    fig, ax = plt.subplots(figsize=(10, 5))
    for mod, curve in mod_curves.items():
        ax.plot(range(len(curve)), curve.values, 'o-', label=f'M{mod}', linewidth=2,
               color=PALETTE['module'][mod % len(PALETTE['module'])])
    ax.set_title("Module Expression Time Curves", fontweight='bold', color=PALETTE['primary'])
    ax.set_xlabel("Time Point"); ax.set_ylabel("Mean Expression")
    ax.legend(fontsize=8)
    plt.tight_layout(); plt.savefig(f"{output_dir}/module_curves.png", dpi=150); plt.close()

    # ═══ Module D: GNN pathway activity ═══
    print("\n[D] GNN pathway activity scoring...")
    prior_graph = create_pathway_prior(rna_top, meta_top, pathway_json)
    pw_activity = score_pathway_activity(rna_top, meta_top, mod_assign, prior_graph,
                                         pathway_map=pathway_map)
    pw_df = pd.DataFrame(pw_activity).T
    pw_df.to_csv(f"{output_dir}/pathway_activity.csv")
    results['pathway_activity'] = pw_df

    # Heatmap
    fig, ax = plt.subplots(figsize=(12, 8))
    sns.heatmap(pw_df.iloc[:30], cmap=PALETTE['heatmap'], center=0,
               xticklabels=True, yticklabels=True, ax=ax, cbar_kws={'shrink': 0.6})
    ax.set_title("Pathway Activity Heatmap", fontweight='bold', color=PALETTE['primary'])
    plt.tight_layout(); plt.savefig(f"{output_dir}/pathway_heatmap.png", dpi=150); plt.close()

    # ═══ Module E: Temporal predictive association (exploratory) ═══
    print("\n[E] Temporal predictive association (Granger-style, exploratory)...")
    assoc_G, assoc_edges = granger_association_test(pw_activity, association_lag, seed=seed)
    results['association_graph'] = assoc_G
    results['association_edges'] = assoc_edges
    nx.write_gml(assoc_G, f"{output_dir}/association_graph.gml")
    print(f"  Found {len(assoc_edges)} significant association edges (exploratory, not causal)")

    # ═══ Module F: Report ═══
    print("\n[F] Generating report...")
    top_genes, top_metabs = compute_shap_like_importance(vae, rna_top, meta_top)
    results['top_genes'] = top_genes
    results['top_metabs'] = top_metabs
    results['verification_targets'] = [(g, s, 'gene') for g, s in top_genes[:5]] + \
                                       [(m, s, 'metabolite') for m, s in top_metabs[:5]]

    generate_report(results, output_dir, mdata)

    print("\n" + "="*60)
    print(f"  ✅ Pipeline complete!")
    print(f"  Results: {output_dir}/")
    print(f"  Report:  {output_dir}/developmental_dl_report.md")
    print("="*60)
    return results

# ── CLI ──────────────────────────────────────────────────────────────
if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Developmental DL Multi-Omics Pipeline')
    parser.add_argument('--rna', required=True, help='RNA expression matrix CSV')
    parser.add_argument('--meta', required=True, help='Metabolome abundance CSV')
    parser.add_argument('--metadata', required=True, help='Sample metadata CSV')
    parser.add_argument('--pathway', default=None, help='Pathway prior JSON (graph edges)')
    parser.add_argument('--pathway-map', default=None,
                        help='REQUIRED for pathway activity: real pathway gene-set map JSON {pathway_id: [gene_id, ...]}')
    parser.add_argument('--bgc', default=None, help='BGC GFF file')
    parser.add_argument('--output', default='./developmental_results', help='Output directory')
    parser.add_argument('--genes', type=int, default=300, help='Top N genes from O2PLS')
    parser.add_argument('--metabs', type=int, default=100, help='Top N metabolites from O2PLS')
    parser.add_argument('--latent-dim', type=int, default=16, help='VAE latent dimension')
    parser.add_argument('--modules', type=int, default=5, help='Number of gene modules')
    parser.add_argument('--lag', type=int, default=1, help='Association lag (exploratory Granger-style test)')
    parser.add_argument('--seed', type=int, default=42, help='Random seed')
    args = parser.parse_args()

    run_developmental_dl(
        args.rna, args.meta, args.metadata, args.pathway, args.bgc,
        args.output, args.genes, args.metabs, args.latent_dim,
        args.modules, args.lag, args.seed,
        pathway_gene_map=args.pathway_map
    )
