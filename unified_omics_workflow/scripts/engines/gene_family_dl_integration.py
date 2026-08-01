#!/usr/bin/env python3
"""
基因家族 + 深度学习 联合分析流水线
= gene_family_multiomics clustering → developmental_dl_pipeline analysis
"""
import os, sys, json, time, argparse
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gene_family_multiomics import cluster_gene_families
from developmental_dl_pipeline import run_developmental_dl

def run_integrated_pipeline(protein_fasta, rna_csv=None, meta_csv=None, metadata_csv=None,
                             output_dir='./integrated_results',
                             rna_seq_dir=None, genome_fa=None, gtf_file=None,
                             metabolome_raw_dir=None, spectral_db_dir=None,
                             eggnog_annot=None, identity=0.4, threads=8,
                             latent_dim=16, n_modules=6, seed=42,
                             run_full_transcriptome=False):
    """
    基因家族 + 完整转录组引擎 + DL 一体化流水线

    若 run_full_transcriptome=True 且有 rna_seq_dir + genome + gtf:
      先跑 transcriptome_pipeline.sh (21步: QC→比对→定量→DE→ML→共识聚类→WGCNA→时序)
      再用其输出做基因家族+DL分析
    """
    os.makedirs(output_dir, exist_ok=True)
    WF_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    ENGINES = os.path.join(WF_ROOT, 'scripts', 'engines')
    print("="*60)
    print("  基因家族 + 完整转录组引擎 + DL 联合分析 v3.0")
    print("="*60)

    # ═══ Phase 0: Full transcriptome pipeline (optional but recommended) ═══
    tscript_out = None
    if run_full_transcriptome and rna_seq_dir and genome_fa:
        print(f"\n{'─'*40}")
        print("  Phase 0: 完整转录组流水线 (21步)")
        print(f"{'─'*40}")
        tscript_out = os.path.join(output_dir, 'transcriptome_full')
        os.makedirs(tscript_out, exist_ok=True)
        tscript_engine = os.path.join(ENGINES, 'transcriptome_pipeline.sh')
        if os.path.exists(tscript_engine):
            cmd = (f"bash {tscript_engine} "
                   f"--input {rna_seq_dir} --output {tscript_out} "                   f"--genome {genome_fa} --gtf {gtf_file or ''} "
                   f"--threads {threads} --palette nature")
            print(f"  执行: transcriptome_pipeline.sh (21步, ~5934行)")
            print(f"  步骤: QC→比对→定量→DESeq2→EggNOG→ML(8模型)→共识聚类→时序→WGCNA→Sankey→报告")
            ret = os.system(cmd)
            if ret == 0:
                print(f"  ✅ 转录组流水线完成 → {tscript_out}")
            else:
                print(f"  ⚠ 返回码 {ret}, 尝试使用已有表达矩阵")
        else:
            print(f"  ⚠ 未找到 {tscript_engine}")

    # ═══ Phase 0b: Metabolome pipeline ═══
    if metabolome_raw_dir:
        print(f"\n{'─'*40}")
        print("  Phase 0b: 代谢组流水线")
        print(f"{'─'*40}")
        metab_out = os.path.join(output_dir, 'metabolome_full')
        os.makedirs(metab_out, exist_ok=True)
        metab_engine = os.path.join(ENGINES, 'metabolome_mzml_pipeline.sh')
        if os.path.exists(metab_engine):
            cmd = (f"bash {metab_engine} --input {metabolome_raw_dir} "
                   f"--output {metab_out} --db-dir {spectral_db_dir or ''} "
                   f"--threads {threads}")
            ret = os.system(cmd)
            if ret == 0:
                # Find metabolome output
                for f in ['feature_table.csv', 'metabolite_abundance.csv',
                          '../metab_results/pos/features/feature_table_raw.csv']:
                    candidate = os.path.join(metab_out, f)
                    if os.path.exists(candidate):
                        meta_csv = candidate
                        print(f"  ✅ 代谢矩阵: {candidate}")
                        break

    # ═══ Phase 1: Gene family clustering ═══
    print(f"\n{'─'*40}")
    print("  Phase 1: 分层基因家族聚类")
    print(f"{'─'*40}")
    superfamilies, fam_stats, flat_families = cluster_gene_families(
        protein_fasta, eggnog_annot=eggnog_annot, identity=identity, min_size=3
    )

    # Save family hierarchy
    fam_output = f"{output_dir}/gene_families"    os.makedirs(fam_output, exist_ok=True)

    # 超家族表
    sf_rows = []
    for sf_id, sf in superfamilies.items():
        sf_rows.append({
            'superfamily_id': sf_id, 'name': sf['name'][:80], 'size': sf['size'],
            'avg_length': sf['avg_length'], 'n_subfamilies': len(sf['subfamilies'])
        })
    pd.DataFrame(sf_rows).to_csv(f"{fam_output}/superfamilies.csv", index=False)

    # 亚家族+精细族 → 基因ID映射
    fam_gene_rows = []
    for fam_id, genes in flat_families.items():
        # 找到所属超家族
        parent_sf = fam_id.split('_sub_')[0] if '_sub_' in fam_id else fam_id.split('_fine_')[0]
        for gene in genes:
            fam_gene_rows.append({
                'family_id': fam_id, 'gene_id': gene,
                'parent_superfamily': parent_sf
            })
    pd.DataFrame(fam_gene_rows).to_csv(f"{fam_output}/family_gene_map.csv", index=False)

    print(f"\n  家族层级保存到: {fam_output}/")

    # ═══ Phase 2: DL developmental analysis ═══
    print(f"\n{'─'*40}")
    print("  Phase 2: 深度学习发育分析")
    print(f"{'─'*40}")
    dl_output = f"{output_dir}/dl_analysis"

    # Load data for DL
    rna = pd.read_csv(rna_csv, index_col=0)
    meta = pd.read_csv(meta_csv, index_col=0)
    mdata = pd.read_csv(metadata_csv)

    # Build family expression matrix
    fam_expr = {}
    valid_fams = {}
    gene_set = set(rna.index)
    for fam_id, genes in flat_families.items():
        # Match genes by ID — try exact match + prefix stripping
        valid = []
        for g in genes:
            if g in gene_set:                valid.append(g)
            else:
                # Try stripped versions
                g_clean = g.split('.')[0].split('|')[0]
                for rg in gene_set:
                    if rg.split('.')[0] == g_clean:
                        valid.append(rg)
                        break
        if len(valid) >= 2:
            fam_expr[fam_id] = rna.loc[valid].mean()
            valid_fams[fam_id] = valid

    fam_expr_df = pd.DataFrame(fam_expr).T
    print(f"  家族表达矩阵: {fam_expr_df.shape}")

    if fam_expr_df.shape[0] < 5:
        print(f"  ⚠ 匹配到的家族太少 ({fam_expr_df.shape[0]}), 直接用基因级别分析")
        dl_results = run_developmental_dl(
            rna_csv=rna_csv, meta_csv=meta_csv, metadata_csv=metadata_csv,
            output_dir=dl_output, latent_dim=latent_dim, n_modules=n_modules,
            causal_lag=1, seed=seed,
            gene_families=None, superfamilies=None  # fallback to gene mode
        )
        results['dl_results'] = dl_results

    fam_rna_csv = f"{output_dir}/family_expression_matrix.csv"
    if fam_expr_df.shape[0] < 5:
        print(f"  ⚠ 匹配到的家族太少 ({fam_expr_df.shape[0]}), 直接用基因级别分析")
        dl_results = run_developmental_dl(
            rna_csv=rna_csv, meta_csv=meta_csv, metadata_csv=metadata_csv,
            output_dir=dl_output, latent_dim=latent_dim, n_modules=n_modules,
            causal_lag=1, seed=seed,
            gene_families=None, superfamilies=None
        )
    else:
        # Save family-level expression for DL input
        fam_rna_csv = f"{output_dir}/family_expression_matrix.csv"
        fam_expr_df.to_csv(fam_rna_csv)

        dl_results = run_developmental_dl(
            rna_csv=rna_csv, meta_csv=meta_csv, metadata_csv=metadata_csv,
            output_dir=dl_output, latent_dim=latent_dim, n_modules=n_modules,
            causal_lag=1, seed=seed,
            gene_families=flat_families, superfamilies=superfamilies
        )
    # ═══ Phase 3: Pathway storytelling ═══
    from developmental_dl.pathway_storyteller import run_pathway_analysis
    pathway_out = f"{output_dir}/pathway_analysis"
    step_act, pw_fam_map = run_pathway_analysis(
        flat_families, rna, meta, fam_expr_df if fam_expr_df.shape[0] >= 5
        else pd.DataFrame(fam_expr).T, metadata, eggnog_annot, pathway_out)

    # ═══ Phase 4: Integrated report ═══
    print(f"\n{'─'*40}")
    print("  Phase 3: 综合报告")
    print(f"{'─'*40}")

    report = f"""# 基因家族 + 深度学习 联合多组学发育分析报告

**生成时间**: {time.strftime('%F %T')}

## 基因家族全景

| 层级 | 数量 |
|------|------|
| 功能超家族 (Level 1) | {fam_stats['n_superfamilies']} |
| 序列亚家族 (Level 2) | {fam_stats['n_subfamilies']} |
| 精细子族 (Level 3) | {fam_stats['n_fine_families']} |
| 可用家族总计 | {len(flat_families)} |

## 超家族分布 (Top 10)
"""
    for sf_id, sf in sorted(superfamilies.items(), key=lambda x: -x[1]['size'])[:10]:
        report += f"- **{sf_id}**: {sf['name'][:60]} ({sf['size']} genes, {len(sf['subfamilies'])} subfamilies)\n"

    report += f"""
## 发育多组学分析

- VAE 联合潜空间维度: {latent_dim}
- 基因家族模块数: {n_modules}
- 分析模式: {'家族级别' if fam_expr_df.shape[0] >= 5 else '基因级别(家族匹配不足)'}
- 详细分析结果: `{dl_output}/`

## 文件输出

| 文件 | 内容 |
|------|------|
| `{fam_output}/superfamilies.csv` | 超家族分类表 |
| `{fam_output}/family_gene_map.csv` | 家族-基因映射 || `{dl_output}/` | DL 分析完整结果 |

---
*Generated by Gene-Family + DL Integrated Pipeline v1.0*
"""
    with open(f"{output_dir}/INTEGRATED_REPORT.md", 'w', encoding='utf-8') as f:
        f.write(report)

    print(f"\n✅ 综合报告: {output_dir}/INTEGRATED_REPORT.md")
    print(f"   家族数据: {fam_output}/")
    print(f"   DL 结果:  {dl_output}/")

    return {
        'superfamilies': superfamilies,
        'flat_families': flat_families,
        'fam_stats': fam_stats,
        'dl_results': dl_results
    }

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Gene-Family + DL Integrated Pipeline')
    parser.add_argument('--proteins', required=True, help='Protein FASTA')
    parser.add_argument('--rna', required=True, help='Gene expression CSV')
    parser.add_argument('--meta', required=True, help='Metabolome CSV')
    parser.add_argument('--metadata', required=True, help='Sample metadata CSV')
    parser.add_argument('--eggnog', help='eggNOG annotation file')
    parser.add_argument('--output', default='./integrated_results')
    parser.add_argument('--identity', type=float, default=0.4)
    parser.add_argument('--latent-dim', type=int, default=16)
    parser.add_argument('--modules', type=int, default=6)
    parser.add_argument('--seed', type=int, default=42)
    args = parser.parse_args()
    run_integrated_pipeline(
        args.proteins, args.rna, args.meta, args.metadata,
        args.output, args.eggnog, args.identity,
        args.latent_dim, args.modules, args.seed
    )
