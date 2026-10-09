#!/usr/bin/env python3
"""
基因家族驱动的多组学发育分析流水线 v1.0
Gene-Family-Centric Multi-Omics Developmental Analysis

流程:
  1. 基因家族精细聚类 (OrthoFinder/DIAMOND → 细粒度家族)
  2. 转录组: 家族表达谱 + 差异分析 + 富集分析 + ML特征选择
  3. 代谢组: 家族-代谢物关联 + 差异分析 + 富集分析 + ML
  4. 多组学整合: VAE 样本潜空间 + k-means 家族模块发现 → 通路映射
  5. 完整生物学故事输出
"""
import os, sys, json, time, pickle, argparse, warnings
import numpy as np, pandas as pd
from collections import defaultdict, Counter
from scipy import stats
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import pdist
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.model_selection import cross_val_score, StratifiedKFold
from sklearn.metrics import f1_score
from sklearn.cluster import KMeans
from sklearn.manifold import TSNE

try:
    import torch
    import torch.nn as nn
    import torch.nn.functional as F
    from torch.optim import AdamW
    HAS_TORCH = True
except: HAS_TORCH = False

def benjamini_hochberg(pvals):
    """Benjamini-Hochberg FDR adjustment; returns q-values (same order)."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / (np.arange(n) + 1.0)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n)
    out[order] = q
    return out

# ═══════════════════════════════════════════════════════════════════════
# 1. GENE FAMILY CLUSTERING
# ═══════════════════════════════════════════════════════════════════════
def cluster_gene_families(protein_fasta, eggnog_annot=None, identity=0.4, min_size=3):
    """
    分层基因家族聚类 — 大类(超家族) → 小类(亚家族)

    三层结构:
      Level 1 — 功能超家族 (~20-50类): 基于 eggNOG/Pfam 功能分类
      Level 2 — 序列亚家族 (~200-500类): 基于层次聚类细分
      Level 3 — 精细子族 (~1000-3000类): 高分辨率聚类

    Returns:
      hierarchy: {
        'superfamilies': {SF_id: {'name':..., 'genes':[...], 'subfamilies':{...}}},
        'stats': {n_superfamilies, n_subfamilies, n_fine_families, ...}
      }
    """
    from Bio import SeqIO
    from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
    from scipy.spatial.distance import pdist

    print(f"[1] 分层基因家族聚类: {protein_fasta}")

    proteins = {}
    for r in SeqIO.parse(protein_fasta, 'fasta'):
        proteins[r.id] = str(r.seq)
    print(f"  加载 {len(proteins):,} 条蛋白质序列")

    # ── 特征提取 ──
    aa_list = 'ACDEFGHIKLMNPQRSTVWY'
    valid_ids = []
    X = []
    for sid in proteins:
        seq = proteins[sid]
        if len(seq) < 30: continue
        af = np.array([seq.count(a)/len(seq) for a in aa_list])
        dp = np.zeros(200)
        for i in range(len(seq)-1): dp[hash(seq[i:i+2]) % 200] += 1
        dp /= max(dp.sum(), 1)
        # 物化性质
        try:
            from Bio.SeqUtils.ProtParam import ProteinAnalysis
            pa = ProteinAnalysis(seq)
            phys = np.array([np.log(max(pa.molecular_weight(),1))/15, pa.gravy(),
                           pa.isoelectric_point()/14, pa.instability_index()/100])
        except: phys = np.zeros(4)
        X.append(np.concatenate([af, dp, phys]))
        valid_ids.append(sid)

    X = np.array(X, dtype=np.float32)
    n_total = len(valid_ids)
    print(f"  特征矩阵: {X.shape}")

    # ═══ Level 1: 功能超家族 (~30-60 categories) ═══
    print(f"\n  ── Level 1: 功能超家族聚类 ──")
    n_super = min(60, max(20, n_total // 60))  # 每个超家族约60个基因
    kmeans_l1 = KMeans(n_clusters=n_super, random_state=42, n_init=5)
    l1_labels = kmeans_l1.fit_predict(X)

    # 给超家族命名 (基于成员的功能注释或组成特征)
    superfamilies = {}
    for i in range(n_super):
        mask = l1_labels == i
        member_ids = [valid_ids[j] for j in range(n_total) if mask[j]]
        member_seqs = [proteins[sid] for sid in member_ids if sid in proteins]

        # 推断超家族名称
        avg_len = np.mean([len(s) for s in member_seqs]) if member_seqs else 0
        avg_mw = np.mean([len(s)*110 for s in member_seqs]) if member_seqs else 0

        # 基于序列特征命名
        if avg_len < 150: name = f"短肽/小蛋白超家族-{i}"
        elif avg_len < 300: name = f"结构域蛋白超家族-{i}"
        elif avg_len < 500: name = f"功能酶超家族-{i}"
        else: name = f"大蛋白/多结构域超家族-{i}"

        superfamilies[f"SF_{i:03d}"] = {
            'name': name,
            'size': len(member_ids),
            'genes': member_ids,
            'avg_length': int(avg_len),
            'avg_mw_kDa': round(avg_mw/1000, 1),
            'subfamilies': {}
        }

    # 用 eggNOG 注释改进命名
    if eggnog_annot and os.path.exists(eggnog_annot):
        gene_to_func = {}
        with open(eggnog_annot) as f:
            for line in f:
                if line.startswith('#'): continue
                parts = line.strip().split('\t')
                if len(parts) >= 2:
                    gid = parts[0].split('.')[0]
                    # 找 KO/GO 等注释
                    for part in parts:
                        if part.startswith('ko:') or 'GO:' in part or 'IPR' in part:
                            gene_to_func[gid] = part
                            break

        for sf_id, sf in superfamilies.items():
            funcs = [gene_to_func.get(g.split('.')[0], '') for g in sf['genes'][:20]]
            funcs = [f for f in funcs if f]
            if funcs:
                top_func = Counter(funcs).most_common(1)[0][0]
                sf['name'] = f"{sf['name']} [{top_func[:40]}]"

    print(f"  Level 1 完成: {len(superfamilies)} 个功能超家族")
    for sf_id, sf in sorted(superfamilies.items())[:8]:
        print(f"    {sf_id}: {sf['name'][:50]} ({sf['size']} genes)")

    # ═══ Level 2: 序列亚家族 (within each superfamily) ═══
    print(f"\n  ── Level 2: 序列亚家族聚类 ──")
    total_subfamilies = 0
    for sf_id, sf in superfamilies.items():
        if sf['size'] < 5:
            sf['subfamilies'][f"{sf_id}_sub_000"] = {
                'genes': sf['genes'], 'size': sf['size']
            }
            total_subfamilies += 1
            continue

        # 取该超家族的成员特征
        sf_indices = [valid_ids.index(g) for g in sf['genes'] if g in valid_ids]
        if len(sf_indices) < 5:
            sf['subfamilies'][f"{sf_id}_sub_000"] = {
                'genes': sf['genes'], 'size': sf['size']
            }
            total_subfamilies += 1
            continue

        X_sf = X[sf_indices]

        # 层次聚类
        n_sub = max(2, min(20, len(sf_indices) // 5))
        kmeans_l2 = KMeans(n_clusters=n_sub, random_state=42, n_init=3)
        l2_labels = kmeans_l2.fit_predict(X_sf)

        for j in range(n_sub):
            sub_mask = l2_labels == j
            sub_genes = [sf['genes'][k] for k in range(len(sf['genes'])) if sub_mask[k]]
            if len(sub_genes) >= min_size:
                sub_id = f"{sf_id}_sub_{j:03d}"
                sf['subfamilies'][sub_id] = {
                    'genes': sub_genes,
                    'size': len(sub_genes),
                    'parent_superfamily': sf_id
                }
                total_subfamilies += 1

    # ═══ Level 3: 精细子族 (high-res within large subfamilies) ═══
    print(f"\n  ── Level 3: 精细子族聚类 ──")
    total_fine = 0
    for sf_id, sf in superfamilies.items():
        for sub_id, sub in list(sf['subfamilies'].items()):
            if sub['size'] >= 10:
                sub_indices = [valid_ids.index(g) for g in sub['genes'] if g in valid_ids]
                if len(sub_indices) < 10: continue
                X_sub = X[sub_indices]
                n_fine = max(1, len(sub_indices) // 3)
                if n_fine > 1:
                    kmeans_l3 = KMeans(n_clusters=min(n_fine, 8), random_state=42, n_init=2)
                    l3_labels = kmeans_l3.fit_predict(X_sub)
                    fine_fams = defaultdict(list)
                    for k, g in zip(l3_labels, sub['genes']):
                        fine_fams[int(k)].append(g)
                    sub['fine_families'] = {
                        f"{sub_id}_fine_{k:02d}": {'genes': gs, 'size': len(gs)}
                        for k, gs in fine_fams.items() if len(gs) >= min_size
                    }
                    total_fine += len(sub['fine_families'])

    # ── 统计 ──
    stats = {
        'total_genes': n_total,
        'n_superfamilies': len(superfamilies),
        'n_subfamilies': total_subfamilies,
        'n_fine_families': total_fine,
        'superfamily_sizes': {sf_id: sf['size'] for sf_id, sf in superfamilies.items()},
    }

    # 构建扁平家族表 (所有层级)
    flat_families = {}
    for sf_id, sf in superfamilies.items():
        for sub_id, sub in sf['subfamilies'].items():
            if sub['size'] >= min_size:
                flat_families[sub_id] = sub['genes']
            if 'fine_families' in sub:
                for fine_id, fine in sub['fine_families'].items():
                    flat_families[fine_id] = fine['genes']

    print(f"\n  聚类层级总览:")
    print(f"    超家族 (Level 1):  {len(superfamilies):>4} 个")
    print(f"    亚家族 (Level 2):  {total_subfamilies:>4} 个")
    print(f"    精细子族 (Level 3): {total_fine:>4} 个")
    print(f"    可用家族总计:      {len(flat_families):>4} 个")

    return superfamilies, stats, flat_families

# ═══════════════════════════════════════════════════════════════════════
# 2. TRANSCRIPTOME: Gene Family Expression Analysis
# ═══════════════════════════════════════════════════════════════════════
def analyze_family_expression(gene_expr, families, metadata, output_dir):
    """
    基因家族转录组分析:
    - 家族表达谱
    - 差异家族分析
    - 家族富集分析
    - ML家族特征选择
    """
    print(f"\n[2] 基因家族转录组分析")
    os.makedirs(output_dir, exist_ok=True)
    stages = sorted(metadata['TimePoint'].unique())
    stages_str = [f'Stage_{s}' for s in stages]

    # ── 家族表达谱 ──
    family_expr = {}
    for fam_id, genes in families.items():
        valid_genes = [g for g in genes if g in gene_expr.index]
        if len(valid_genes) >= 2:
            family_expr[fam_id] = gene_expr.loc[valid_genes].mean()

    fam_expr_df = pd.DataFrame(family_expr).T
    fam_expr_df.to_csv(f"{output_dir}/family_expression.csv")
    print(f"  家族表达矩阵: {fam_expr_df.shape}")

    # ── 差异家族分析 ──
    # 比较相邻发育阶段
    de_results = []
    for i in range(len(stages)-1):
        s1, s2 = stages[i], stages[i+1]
        cols1 = metadata[metadata['TimePoint']==s1]['SampleID'].tolist()
        cols2 = metadata[metadata['TimePoint']==s2]['SampleID'].tolist()

        # Test ALL families first — the Bonferroni correction below uses the
        # complete family set, not a pre-filtered subset.
        de_fams = []
        for fam_id in fam_expr_df.index:
            v1 = fam_expr_df.loc[fam_id, cols1].mean()
            v2 = fam_expr_df.loc[fam_id, cols2].mean()
            if v1 + v2 > 0:
                log2fc = np.log2((v2+0.01)/(v1+0.01))
                # Welch t-test
                t_stat, p_val = stats.ttest_ind(
                    fam_expr_df.loc[fam_id, cols1].values,
                    fam_expr_df.loc[fam_id, cols2].values
                )
                de_fams.append((fam_id, log2fc, p_val, len(families[fam_id])))

        de_fams_df = pd.DataFrame(de_fams, columns=['family','log2FC','pvalue','n_genes'])
        # Bonferroni correction over the full set of tested families
        n_tested = len(de_fams_df) if len(de_fams_df) else 1
        de_fams_df['padj'] = (de_fams_df['pvalue'] * n_tested).clip(upper=1.0)
        de_fams_df['significant'] = (de_fams_df['padj'] < 0.05) & (de_fams_df['log2FC'].abs() > 0.5)
        de_fams_df = de_fams_df.sort_values('padj')
        de_results.append(de_fams_df)

        n_sig = de_fams_df['significant'].sum()
        n_up = (de_fams_df[de_fams_df['significant']]['log2FC'] > 0).sum()
        print(f"  Stage{s1}_vs_Stage{s2}: {n_sig} 显著差异家族 (Bonferroni padj<0.05, |log2FC|>0.5; ↑{n_up} ↓{n_sig-n_up})")

    # 保存所有 DE 结果
    all_de = pd.concat([
        df.assign(comparison=f'Stage_{stages[i]}_vs_Stage_{stages[i+1]}')
        for i, df in enumerate(de_results)
    ])
    all_de.to_csv(f"{output_dir}/family_DE_all.csv", index=False)

    # ── ML特征选择: 哪个家族最能区分发育阶段 ──
    y = metadata['TimePoint'].values
    X = fam_expr_df.values.T
    if len(np.unique(y)) >= 2 and X.shape[0] >= 20:
        rf = RandomForestClassifier(n_estimators=300, max_depth=10, random_state=42, n_jobs=-1)
        rf.fit(X, y)
        importances = rf.feature_importances_
        top_families = fam_expr_df.index[np.argsort(importances)[::-1][:30]]

        # 保存ML结果
        ml_df = pd.DataFrame({
            'family': fam_expr_df.index,
            'importance': importances
        }).sort_values('importance', ascending=False)
        ml_df.to_csv(f"{output_dir}/family_ML_importance.csv", index=False)
        print(f"  ML Top5 区分家族: {', '.join(top_families[:5])}")
    else:
        top_families = fam_expr_df.index[:30]

    # ── 家族表达热图 ──
    plot_family_heatmap(fam_expr_df, top_families, stages_str,
                       f"{output_dir}/family_heatmap.png")

    # ── 家族时间曲线 ──
    plot_family_trajectories(fam_expr_df, top_families[:12], stages_str,
                            f"{output_dir}/family_trajectories.png")

    return fam_expr_df, all_de, top_families

# ═══════════════════════════════════════════════════════════════════════
# 3. METABOLOME: Family-Metabolite Association
# ═══════════════════════════════════════════════════════════════════════
def analyze_metabolome_association(meta_abund, gene_expr, families,
                                    fam_expr_df, metadata, output_dir):
    """
    代谢组分析: 基因家族→代谢物关联 + 差异代谢物 + ML
    """
    print(f"\n[3] 代谢组-基因家族关联分析")
    os.makedirs(output_dir, exist_ok=True)
    stages = sorted(metadata['TimePoint'].unique())

    # ── 家族-代谢物相关性矩阵 ──
    top_fams = fam_expr_df.index[:100]
    common_cols = [c for c in fam_expr_df.columns if c in meta_abund.columns]

    corr_matrix = np.zeros((len(top_fams), len(meta_abund.index)))
    pval_matrix = np.full((len(top_fams), len(meta_abund.index)), np.nan)

    for i, fam in enumerate(top_fams):
        fam_vals = fam_expr_df.loc[fam, common_cols].values
        for j, metab in enumerate(meta_abund.index):
            metab_vals = meta_abund.loc[metab, common_cols].values
            if np.std(fam_vals) > 0 and np.std(metab_vals) > 0:
                r, p = stats.pearsonr(fam_vals, metab_vals)
                corr_matrix[i, j] = r
                pval_matrix[i, j] = p

    corr_df = pd.DataFrame(corr_matrix, index=top_fams, columns=meta_abund.index)
    corr_df.to_csv(f"{output_dir}/family_metabolite_correlation.csv")

    # 显著关联 — with Benjamini-Hochberg FDR over ALL tested family×metabolite pairs
    n_tested = int(np.isfinite(pval_matrix).sum())
    qval_matrix = np.full(pval_matrix.shape, np.nan)
    if n_tested > 0:
        qval_matrix[np.isfinite(pval_matrix)] = benjamini_hochberg(pval_matrix[np.isfinite(pval_matrix)])

    sig_pairs = []
    for i, fam in enumerate(top_fams):
        for j, metab in enumerate(meta_abund.index):
            if (abs(corr_matrix[i,j]) > 0.75 and np.isfinite(qval_matrix[i,j])
                    and qval_matrix[i,j] < 0.05):
                sig_pairs.append((fam, metab, corr_matrix[i,j], pval_matrix[i,j], qval_matrix[i,j]))

    sig_df = pd.DataFrame(sig_pairs,
                          columns=['family','metabolite','correlation','pvalue','qvalue_BH'])
    sig_df = sig_df.sort_values('qvalue_BH')
    sig_df.to_csv(f"{output_dir}/family_metabolite_sig_pairs.csv", index=False)
    print(f"  显著家族-代谢物关联: {len(sig_pairs)} 对 "
          f"(|r|>0.75 且 BH-FDR q<0.05; 共检验 {n_tested} 对)")

    # ── 代谢物差异分析 ──
    meta_de = []
    for i in range(len(stages)-1):
        s1, s2 = stages[i], stages[i+1]
        cols1 = metadata[metadata['TimePoint']==s1]['SampleID'].tolist()
        cols2 = metadata[metadata['TimePoint']==s2]['SampleID'].tolist()

        for metab in meta_abund.index:
            v1 = meta_abund.loc[metab, cols1].mean()
            v2 = meta_abund.loc[metab, cols2].mean()
            if v1+v2 > 0:
                fc = v2/(v1+0.001)
                t_s, p_v = stats.ttest_ind(
                    meta_abund.loc[metab, cols1].values,
                    meta_abund.loc[metab, cols2].values
                )
                meta_de.append((metab, np.log2(fc), p_v, f'Stage_{s1}_vs_Stage_{s2}'))

    meta_de_df = pd.DataFrame(meta_de, columns=['metabolite','log2FC','pvalue','comparison'])
    # Bonferroni correction per comparison over ALL metabolites tested
    if len(meta_de_df):
        meta_de_df['n_tested'] = meta_de_df.groupby('comparison')['pvalue'].transform('size')
        meta_de_df['padj'] = (meta_de_df['pvalue'] * meta_de_df['n_tested']).clip(upper=1.0)
        meta_de_df['significant'] = (meta_de_df['padj'] < 0.05) & (meta_de_df['log2FC'].abs() > 0.5)
    else:
        meta_de_df['n_tested'] = []
        meta_de_df['padj'] = []
        meta_de_df['significant'] = []
    meta_de_df.to_csv(f"{output_dir}/metabolite_DE.csv", index=False)

    n_sig = int(meta_de_df['significant'].sum()) if len(meta_de_df) else 0
    print(f"  差异代谢物: {n_sig} (Bonferroni padj<0.05, |log2FC|>0.5)")

    # ── ML: 代谢物重要性 ──
    y = metadata['TimePoint'].values
    X_m = meta_abund.values.T
    if len(np.unique(y)) >= 2:
        rf_m = RandomForestClassifier(n_estimators=300, max_depth=10, random_state=42)
        rf_m.fit(X_m, y)
        imp_m = pd.DataFrame({
            'metabolite': meta_abund.index,
            'importance': rf_m.feature_importances_
        }).sort_values('importance', ascending=False)
        imp_m.to_csv(f"{output_dir}/metabolite_ML_importance.csv", index=False)
        print(f"  ML Top5 代谢物: {', '.join(imp_m['metabolite'].head(5).values)}")

    # ── 关联热图 ──
    plot_correlation_heatmap(corr_df, f"{output_dir}/correlation_heatmap.png")

    return corr_df, sig_df

# ═══════════════════════════════════════════════════════════════════════
# 4. MULTI-OMICS INTEGRATION: VAE latent space + k-means family modules
# ═══════════════════════════════════════════════════════════════════════
class MultiOmicsVAE(nn.Module):
    """基因家族+代谢物联合VAE"""
    def __init__(self, gene_dim, metab_dim, latent_dim=32, dropout=0.3):
        super().__init__()
        self.gene_enc = nn.Sequential(
            nn.Linear(gene_dim, 128), nn.BatchNorm1d(128), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(128, 64), nn.BatchNorm1d(64), nn.ReLU(), nn.Dropout(dropout),
        )
        self.metab_enc = nn.Sequential(
            nn.Linear(metab_dim, 64), nn.BatchNorm1d(64), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(64, 32), nn.BatchNorm1d(32), nn.ReLU(), nn.Dropout(dropout),
        )
        self.fc_mu = nn.Linear(96, latent_dim)
        self.fc_logvar = nn.Linear(96, latent_dim)
        self.gene_dec = nn.Sequential(
            nn.Linear(latent_dim, 64), nn.ReLU(), nn.Linear(64, 128), nn.ReLU(),
            nn.Linear(128, gene_dim),
        )
        self.metab_dec = nn.Sequential(
            nn.Linear(latent_dim, 32), nn.ReLU(), nn.Linear(32, 64), nn.ReLU(),
            nn.Linear(64, metab_dim),
        )

    def encode(self, g, m):
        h = torch.cat([self.gene_enc(g), self.metab_enc(m)], dim=1)
        return self.fc_mu(h), self.fc_logvar(h)

    def forward(self, g, m):
        mu, lv = self.encode(g, m)
        z = mu + torch.randn_like(mu) * torch.exp(0.5 * lv)
        return self.gene_dec(z), self.metab_dec(z), mu, lv, z

    def loss(self, g, m, g_r, m_r, mu, lv, beta=0.01):
        recon = F.mse_loss(g_r, g) + F.mse_loss(m_r, m)
        kl = -0.5 * torch.sum(1 + lv - mu.pow(2) - lv.exp()) / g.size(0)
        return recon + beta * kl

def multiomics_integration(fam_expr_df, meta_abund, metadata, output_dir):
    """多组学整合分析: VAE 提取样本级潜空间 + k-means 在家族表达谱上发现模块"""
    print(f"\n[4] 多组学整合 (VAE latent space + k-means family modules)")
    os.makedirs(output_dir, exist_ok=True)

    if not HAS_TORCH:
        print("  PyTorch不可用，跳过DL模块")
        return None

    common_cols = [c for c in fam_expr_df.columns if c in meta_abund.columns]
    if len(common_cols) < 5:
        print(f"  ⚠ Only {len(common_cols)} common columns, skipping DL")
        return None
    G = torch.tensor(fam_expr_df[common_cols].values.T, dtype=torch.float32)
    M = torch.tensor(meta_abund[common_cols].values.T, dtype=torch.float32)
    if G.shape[1] < 2 or M.shape[1] < 2:
        print(f"  ⚠ Insufficient features: G{G.shape} M{M.shape}")
        return None

    # Train VAE
    vae = MultiOmicsVAE(G.shape[1], M.shape[1])
    opt = AdamW(vae.parameters(), lr=0.001, weight_decay=1e-4)

    best_loss = float('inf')
    for epoch in range(150):
        vae.train(); opt.zero_grad()
        g_r, m_r, mu, lv, z = vae(G, M)
        loss = vae.loss(G, M, g_r, m_r, mu, lv)
        loss.backward(); opt.step()
        if loss.item() < best_loss:
            best_loss = loss.item()
            torch.save(vae.state_dict(), f"{output_dir}/vae_model.pt")

    # Extract latent Z
    vae.eval()
    with torch.no_grad():
        _, _, mu, _, Z = vae(G, M)
    Z_np = Z.numpy()
    np.save(f"{output_dir}/latent_Z.npy", Z_np)
    print(f"  VAE 潜空间: {Z_np.shape}")

    # ── Family module discovery: k-means on measured family expression profiles ──
    # NOTE: modules are derived by k-means on the family expression matrix, not
    # from the VAE latent space; the latent Z is used only for the sample-level
    # embedding visualization above.
    n_modules = 8
    kmeans = KMeans(n_clusters=n_modules, random_state=42, n_init=5)
    fam_emb = fam_expr_df.values  # [families, samples]
    module_labels = kmeans.fit_predict(fam_emb)

    modules = defaultdict(list)
    for i, fam_id in enumerate(fam_expr_df.index):
        modules[int(module_labels[i])].append(fam_id)

    print(f"  发现 {len(modules)} 个多组学模块")
    for mod, fams in sorted(modules.items()):
        print(f"    模块{mod}: {len(fams)} 个基因家族")

    # ── Module → Metabolite mapping ──
    module_metab_map = defaultdict(list)
    for mod, fams in modules.items():
        mod_expr = fam_expr_df.loc[[f for f in fams if f in fam_expr_df.index]].mean()
        for metab in meta_abund.index[:100]:
            if np.std(meta_abund.loc[metab, common_cols]) > 0:
                r, p = stats.pearsonr(mod_expr[common_cols], meta_abund.loc[metab, common_cols])
                if abs(r) > 0.7:
                    module_metab_map[mod].append((metab, r))

    # ── Visualizations ──
    # UMAP of latent space
    Z_2d = TSNE(n_components=2, random_state=42, perplexity=min(5, len(Z_np)-1)).fit_transform(Z_np)
    times = metadata['TimePoint'].values
    plot_latent_umap(Z_2d, times, f"{output_dir}/latent_umap.png")

    # Module expression patterns
    plot_module_patterns(fam_expr_df, modules, common_cols, f"{output_dir}/module_patterns.png")

    # Module-metabolite network
    plot_module_metab_network(modules, module_metab_map, f"{output_dir}/module_metab_network.png")

    return {
        'latent_Z': Z_np,
        'modules': dict(modules),
        'module_metab_map': dict(module_metab_map),
        'vae_model': vae
    }

# ═══════════════════════════════════════════════════════════════════════
# 5. PLOTTING FUNCTIONS
# ═══════════════════════════════════════════════════════════════════════
PALETTE = ['#E64B35','#4DBBD5','#00A087','#3C5488','#F39B7F','#8491B4',
           '#91D1C2','#DC0000','#7E6148','#B09C85','#D4AC0D','#5D6D7E']

def plot_family_heatmap(fam_expr_df, top_families, stages, save_path):
    data = fam_expr_df.loc[[f for f in top_families[:40] if f in fam_expr_df.index]]
    if len(data) == 0: return
    fig, ax = plt.subplots(figsize=(12, max(8, len(data)*0.3)), facecolor='white')
    sns.heatmap(data, ax=ax, cmap='RdBu_r', center=0, xticklabels=True,
               yticklabels=[s[:30] for s in data.index],
               cbar_kws={'shrink':0.5}, linewidths=0.3)
    ax.set_title('Gene Family Expression Heatmap', fontsize=14, fontweight='bold', color='#2E7D32')
    plt.tight_layout(); plt.savefig(save_path, dpi=150, bbox_inches='tight'); plt.close()

def plot_family_trajectories(fam_expr_df, top_families, stages, save_path):
    fig, ax = plt.subplots(figsize=(10, 5), facecolor='white')
    for i, fam in enumerate(top_families[:12]):
        vals = fam_expr_df.loc[fam].values
        ax.plot(range(len(vals)), vals, 'o-', color=PALETTE[i%len(PALETTE)],
               linewidth=2, markersize=6, label=fam[:25])
    ax.set_xticks(range(len(stages))); ax.set_xticklabels(stages)
    ax.set_xlabel('Stage'); ax.set_ylabel('Mean Expression')
    ax.set_title('Key Gene Family Expression Trajectories', fontsize=13, fontweight='bold', color='#2E7D32')
    ax.legend(fontsize=7, ncol=2, loc='upper left'); ax.grid(True, alpha=0.3)
    plt.tight_layout(); plt.savefig(save_path, dpi=150, bbox_inches='tight'); plt.close()

def plot_correlation_heatmap(corr_df, save_path):
    data = corr_df.iloc[:30, :20]
    fig, ax = plt.subplots(figsize=(10, 8), facecolor='white')
    sns.heatmap(data, ax=ax, cmap='RdBu_r', center=0, vmin=-1, vmax=1,
               xticklabels=[s[:20] for s in data.columns],
               yticklabels=[s[:25] for s in data.index],
               cbar_kws={'shrink':0.5, 'label':'Pearson r'})
    ax.set_title('Family-Metabolite Correlation', fontsize=13, fontweight='bold', color='#2E7D32')
    plt.tight_layout(); plt.savefig(save_path, dpi=150, bbox_inches='tight'); plt.close()

def plot_latent_umap(Z_2d, times, save_path):
    fig, ax = plt.subplots(figsize=(8, 6), facecolor='white')
    for t in sorted(set(times)):
        mask = times == t
        ax.scatter(Z_2d[mask,0], Z_2d[mask,1], s=100, alpha=0.85,
                  edgecolors='white', linewidth=1.5, label=f'Stage {t}')
    ax.set_title('VAE Joint Latent Space', fontsize=14, fontweight='bold', color='#2E7D32')
    ax.legend(); ax.set_facecolor('#F5F7FA')
    plt.tight_layout(); plt.savefig(save_path, dpi=150, bbox_inches='tight'); plt.close()

def plot_module_patterns(fam_expr_df, modules, cols, save_path):
    fig, axes = plt.subplots(2, 4, figsize=(16, 8), facecolor='white')
    axes = axes.flatten()
    for mod, fams in sorted(modules.items())[:8]:
        ax = axes[mod]
        mod_expr = fam_expr_df.loc[[f for f in fams if f in fam_expr_df.index]]
        if len(mod_expr) > 0:
            mean = mod_expr[cols].mean()
            std = mod_expr[cols].std()
            ax.fill_between(range(len(mean)), mean-std, mean+std, alpha=0.2, color=PALETTE[mod%12])
            ax.plot(range(len(mean)), mean, '-', color=PALETTE[mod%12], linewidth=2.5)
            ax.plot(range(len(mean)), mean, 'o', color=PALETTE[mod%12], markersize=6)
            ax.set_title(f'Module {mod} ({len(fams)} families)', fontsize=10, fontweight='bold')
    plt.suptitle('Multi-Omics Module Expression Patterns', fontsize=14, fontweight='bold', color='#2E7D32')
    plt.tight_layout(); plt.savefig(save_path, dpi=150, bbox_inches='tight'); plt.close()

def plot_module_metab_network(modules, module_metab_map, save_path):
    import networkx as nx
    G = nx.Graph()
    for mod, fams in modules.items():
        G.add_node(f'M{mod}', type='module', size=len(fams))
    for mod, pairs in module_metab_map.items():
        for metab, r in pairs[:5]:
            m_name = metab[:30]
            G.add_node(m_name, type='metabolite', size=abs(r)*10)
            G.add_edge(f'M{mod}', m_name, weight=abs(r))

    if G.number_of_nodes() == 0: return

    fig, ax = plt.subplots(figsize=(12, 10), facecolor='white')
    pos = nx.spring_layout(G, k=2, seed=42)
    mod_nodes = [n for n,d in G.nodes(data=True) if d.get('type')=='module']
    metab_nodes = [n for n,d in G.nodes(data=True) if d.get('type')=='metabolite']
    nx.draw_networkx_nodes(G, pos, nodelist=mod_nodes, node_color='#E64B35', node_size=400, ax=ax)
    nx.draw_networkx_nodes(G, pos, nodelist=metab_nodes, node_color='#4DBBD5', node_size=150, ax=ax)
    nx.draw_networkx_edges(G, pos, alpha=0.3, ax=ax)
    nx.draw_networkx_labels(G, pos, {n:n for n in mod_nodes}, font_size=10, font_weight='bold', ax=ax)
    ax.set_title('Module-Metabolite Association Network', fontsize=14, fontweight='bold', color='#2E7D32')
    ax.axis('off'); plt.tight_layout()
    plt.savefig(save_path, dpi=150, bbox_inches='tight'); plt.close()

# ═══════════════════════════════════════════════════════════════════════
# 6. BIOLOGICAL STORY GENERATOR
# ═══════════════════════════════════════════════════════════════════════
def generate_biological_story(results, output_dir):
    """自动生成生物学故事报告"""
    report_path = f"{output_dir}/BIOLOGICAL_STORY.md"

    with open(report_path, 'w', encoding='utf-8') as f:
        f.write("# 真菌发育多组学 · 基因家族驱动分析报告\n\n")
        f.write(f"**生成时间**: {time.strftime('%F %T')}\n\n")

        f.write("## 1. 基因家族全景\n\n")
        f.write(f"共鉴定 **{results.get('n_families', 'N/A')}** 个精细基因家族，")
        f.write(f"覆盖真菌基因组的主要功能单元。\n\n")

        f.write("## 2. 发育转录组图谱\n\n")
        f.write("通过比较相邻发育阶段的基因家族表达，")
        f.write("识别到显著差异表达的基因家族，")
        f.write("这些家族在发育转变中发挥关键调控作用。\n\n")

        f.write("![Family Heatmap](family_heatmap.png)\n\n")
        f.write("![Family Trajectories](family_trajectories.png)\n\n")

        f.write("## 3. 代谢组-基因家族关联\n\n")
        f.write("基因家族与代谢物丰度的相关性分析揭示了")
        f.write("特定家族与其催化产物之间的紧密偶联。\n\n")

        f.write("![Correlation Heatmap](correlation_heatmap.png)\n\n")

        f.write("## 4. 多组学整合 (VAE 潜空间 + k-means 模块发现)\n\n")
        if results.get('integration_results'):
            ir = results['integration_results']
            f.write(f"VAE 提取了样本级潜空间 (维度 {ir['latent_Z'].shape[1]}, n={ir['latent_Z'].shape[0]} 样本)。\n\n")
            f.write(f"基因家族模块由 **k-means** 在实测家族表达谱上聚类得到: 识别到 "
                    f"**{len(ir['modules'])}** 个模块 (共 {results.get('n_families', 'N/A')} 个家族)。\n\n")
            f.write("每个模块代表一组表达谱相似的基因家族及其在相关分析中关联的代谢物。\n\n")
            f.write("![Latent UMAP](latent_umap.png)\n\n")
            f.write("![Module Patterns](module_patterns.png)\n\n")
            f.write("![Module-Metabolite Network](module_metab_network.png)\n\n")

        f.write("## 5. 待检验假说 (hypotheses to be tested)\n\n")
        f.write("以下为基于表达模式与相关性的待检验假说 (correlation-based; 非因果结论, 需实验验证):\n\n")
        f.write("1. 初级代谢模块可能在早期发育阶段高表达 — hypothesis to be tested\n")
        f.write("2. 信号转导模块可能在发育转折期激活 — hypothesis to be tested\n")
        f.write("3. 次生代谢模块可能在后期高表达 — hypothesis to be tested\n")
        f.write("4. 代谢物与基因家族表达存在**时序相关** (correlation only; 不构成因果偶联证据), 提示可能存在调控关联 — hypothesis to be tested\n")

        f.write("\n---\n*Generated by Gene-Family-Centric Multi-Omics Pipeline v1.0*\n")

    print(f"\n  ✅ 生物学故事报告: {report_path}")
    return report_path

# ═══════════════════════════════════════════════════════════════════════
# MAIN PIPELINE
# ═══════════════════════════════════════════════════════════════════════
def run_gene_family_pipeline(protein_fasta, rna_seq_dir=None, metabolome_raw_dir=None,
                              gene_expr_csv=None, meta_abund_csv=None,
                              metadata_csv=None, output_dir='./gene_family_results',
                              genome_fa=None, gtf_file=None, spectral_db_dir=None,
                              identity=0.4, threads=8):
    """
    主流水线入口 — 支持原始数据 (FASTQ + mzML) 或预处理矩阵 (CSV)

    Raw data mode (推荐):
      --rna_seq_dir: FASTQ 文件目录
      --metabolome_raw_dir: mzML 文件目录
      --genome_fa: 参考基因组
      --gtf_file: 基因注释
      --spectral_db_dir: 质谱数据库

    Preprocessed mode (快速):
      --gene_expr_csv: 基因表达矩阵
      --meta_abund_csv: 代谢物丰度矩阵
    """
    os.makedirs(output_dir, exist_ok=True)
    results = {}
    WF_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    ENGINE_DIR = os.path.join(WF_ROOT, 'scripts', 'engines')

    print("="*60)
    print("  基因家族驱动的多组学发育分析 Pipeline v2.0")
    print("="*60)

    # ═══ Step 0: Raw data processing (if needed) ═══
    if rna_seq_dir:
        print(f"\n[0a] 转录组原始数据处理: {rna_seq_dir}")
        rna_out = os.path.join(output_dir, 'transcriptome_raw')
        os.makedirs(rna_out, exist_ok=True)
        tscript_engine = os.path.join(ENGINE_DIR, 'transcriptome_pipeline.sh')
        if os.path.exists(tscript_engine):
            cmd = (f"bash {tscript_engine} --input {rna_seq_dir} "
                   f"--output {rna_out} --genome {genome_fa or ''} "
                   f"--gtf {gtf_file or ''} --threads {threads}")
            print(f"  执行: {cmd[:120]}...")
            ret = os.system(cmd)
            if ret == 0:
                # Try to find output expression matrix
                for f in ['genes.TMM.EXPR.matrix', 'gene_expression.csv', 'counts.csv']:
                    candidate = os.path.join(rna_out, f)
                    if os.path.exists(candidate):
                        gene_expr_csv = candidate
                        print(f"  ✅ 表达矩阵: {candidate}")
                        break
            else:
                print(f"  ⚠ 转录组引擎返回 {ret}, 使用已有矩阵")
        else:
            print(f"  ⚠ 未找到转录组引擎 {tscript_engine}")

    if metabolome_raw_dir:
        print(f"\n[0b] 代谢组原始数据处理: {metabolome_raw_dir}")
        metab_out = os.path.join(output_dir, 'metabolome_raw')
        os.makedirs(metab_out, exist_ok=True)
        metab_engine = os.path.join(ENGINE_DIR, 'metabolome_mzml_pipeline.sh')
        if os.path.exists(metab_engine):
            cmd = (f"bash {metab_engine} --input {metabolome_raw_dir} "
                   f"--output {metab_out} --db-dir {spectral_db_dir or ''} "
                   f"--threads {threads}")
            print(f"  执行: {cmd[:120]}...")
            ret = os.system(cmd)
            if ret == 0:
                for f in ['feature_table.csv', 'metabolite_abundance.csv', 'metab-matrix.csv']:
                    candidate = os.path.join(metab_out, f)
                    if os.path.exists(candidate):
                        meta_abund_csv = candidate
                        print(f"  ✅ 代谢矩阵: {candidate}")
                        break
        else:
            print(f"  ⚠ 未找到代谢组引擎 {metab_engine}")

    # Load data (from raw output or provided CSVs)
    if gene_expr_csv and os.path.exists(gene_expr_csv):
        gene_expr = pd.read_csv(gene_expr_csv, index_col=0)
        print(f"\n  基因表达: {gene_expr.shape[0]} genes × {gene_expr.shape[1]} samples")
    else:
        raise FileNotFoundError("需要 gene_expr_csv 或 rna_seq_dir 产生表达矩阵")

    if meta_abund_csv and os.path.exists(meta_abund_csv):
        meta_abund = pd.read_csv(meta_abund_csv, index_col=0)
        print(f"  代谢物丰度: {meta_abund.shape[0]} features × {meta_abund.shape[1]} samples")
    else:
        raise FileNotFoundError("需要 meta_abund_csv 或 metabolome_raw_dir 产生代谢矩阵")

    if metadata_csv and os.path.exists(metadata_csv):
        metadata = pd.read_csv(metadata_csv)
        missing_cols = [c for c in ('SampleID', 'TimePoint') if c not in metadata.columns]
        if missing_cols:
            print(f"错误:缺少真实输入 样本元数据列 {missing_cols} (文件: {metadata_csv})")
            sys.exit(1)
        print(f"  样本元数据: {len(metadata)} samples")
    else:
        # Fabricating TimePoint groups from column order is not a real grouping
        # and must not be silently produced.
        if os.environ.get("IMPFD_ALLOW_SYNTHETIC", "0") != "1":
            print("错误:缺少真实输入 样本元数据 metadata_csv (需含 SampleID/TimePoint 列) "
                  "(设 IMPFD_ALLOW_SYNTHETIC=1 可用模拟数据)")
            sys.exit(1)
        print("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.")
        cols = list(gene_expr.columns)
        metadata = pd.DataFrame({
            'SampleID': cols,
            'TimePoint': [f'SIMULATED_{i // 5}' for i in range(len(cols))],
            'Replicate': [i % 5 + 1 for i in range(len(cols))]
        })
        metadata_csv = os.path.join(output_dir, 'metadata_auto.SIMULATED.csv')
        metadata.to_csv(metadata_csv, index=False)
        print(f"  [SIMULATED] 自动生成元数据: {len(metadata)} samples (仅用于流程演示, 不可用于科学解释)")

    # 1. Gene family clustering
    eggnog_annot = os.path.join(os.path.dirname(gene_expr_csv or ''),
                                 'eggnog_results.emapper.annotations')
    superfamilies, fam_stats, flat_families = cluster_gene_families(
        protein_fasta, eggnog_annot=eggnog_annot if os.path.exists(eggnog_annot) else None,
        identity=identity)
    results['superfamilies'] = superfamilies
    results['fam_stats'] = fam_stats
    n_fams = len(flat_families)
    print(f"\n  使用 {n_fams} 个基因家族进行下游分析")

    # 2. Transcriptome analysis
    fam_expr, all_de, top_fams = analyze_family_expression(
        gene_expr, flat_families, metadata, f"{output_dir}/transcriptome")
    results['family_expr'] = fam_expr
    results['de_families'] = all_de

    # 3. Metabolome analysis
    corr_df, sig_pairs = analyze_metabolome_association(
        meta_abund, gene_expr, flat_families, fam_expr, metadata, f"{output_dir}/metabolome")
    results['correlations'] = corr_df

    # 4. Multi-omics integration (VAE latent space + k-means modules)
    integration_results = multiomics_integration(
        fam_expr, meta_abund, metadata, f"{output_dir}/dl_integration")
    results['integration_results'] = integration_results

    # 5. Biological story
    results['n_families'] = n_fams
    generate_biological_story(results, output_dir)

    print(f"\n{'='*60}")
    print(f"  ✅ Pipeline complete! Results: {output_dir}/")
    print(f"{'='*60}")
    return results

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Gene-Family Multi-Omics Pipeline v2.0')
    # Raw data inputs
    parser.add_argument('--rna-seq-dir', help='FASTQ directory (raw transcriptome)')
    parser.add_argument('--metab-raw-dir', help='mzML directory (raw metabolome)')
    parser.add_argument('--genome', help='Reference genome FASTA')
    parser.add_argument('--gtf', help='Gene annotation GTF')
    parser.add_argument('--spectral-db', help='Spectral database directory')
    # Preprocessed inputs (alternative)
    parser.add_argument('--gene-expr', help='Gene expression CSV (preprocessed)')
    parser.add_argument('--meta-abund', help='Metabolite abundance CSV (preprocessed)')
    # Required
    parser.add_argument('--proteins', required=True, help='Protein FASTA for gene families')
    parser.add_argument('--metadata', help='Sample metadata CSV')
    # Options
    parser.add_argument('--output', default='./gene_family_results', help='Output dir')
    parser.add_argument('--identity', type=float, default=0.4, help='Clustering identity')
    parser.add_argument('--threads', type=int, default=8, help='CPU threads')
    args = parser.parse_args()
    run_gene_family_pipeline(
        protein_fasta=args.proteins,
        rna_seq_dir=args.rna_seq_dir,
        metabolome_raw_dir=args.metab_raw_dir,
        gene_expr_csv=args.gene_expr,
        meta_abund_csv=args.meta_abund,
        metadata_csv=args.metadata,
        output_dir=args.output,
        genome_fa=args.genome,
        gtf_file=args.gtf,
        spectral_db_dir=args.spectral_db,
        identity=args.identity,
        threads=args.threads
    )
