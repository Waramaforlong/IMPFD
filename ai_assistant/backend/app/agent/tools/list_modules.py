"""Tool: list_modules — enumerate available pipeline modules."""

from __future__ import annotations

from langchain.tools import tool


@tool
def list_modules() -> str:
    """List all available analysis modules with their descriptions and required inputs.

    Use this tool when the user asks "what can you do?" or "what analyses are available?"
    or when you need to confirm which modules to use.
    """
    modules = {
        "transcriptome": {
            "name": "转录组 / Transcriptome (RNA-seq)",
            "desc": "FastQC → HISAT2 → featureCounts → DESeq2 → PCA/heatmaps → WGCNA → ML → GO/KEGG",
            "modes": "basic (标准21步) | family-aware (+12基因家族)",
            "inputs": "rna_seq_dir + ref_dir  或  gene_matrix (跳过上游)",
        },
        "metabolome": {
            "name": "代谢组 / Metabolome (LC-MS)",
            "desc": "特征检测 → 多DB鉴定 → 5种归一化 → PCA/OPLS-DA → KEGG Sankey → ML",
            "modes": "mzml (原始数据) | matrix-standard (MS-DIAL) | matrix-extended (+XGBoost)",
            "inputs": "raw_dir + db_dir  或  metab_input (CSV表)",
        },
        "integration": {
            "name": "整合分析 / Integration",
            "desc": "O2PLS → Pearson相关 → 九象限 → WGCNA 模块-代谢物关联",
            "inputs": "gene_matrix + metab_input",
        },
        "comparative-trans": {
            "name": "比较转录组 / Comparative Transcriptomics",
            "desc": "直系同源 → 系统发育 → 共线性 → 基因组SV → 基因家族扩张",
            "inputs": "species_config.csv",
        },
        "comparative-metab": {
            "name": "比较代谢组 / Comparative Metabolomics",
            "desc": "跨批次RT对齐 → ComBat校正 → 特征合并 → 比较PCA/OPLS-DA",
            "inputs": "species_config.csv",
        },
        "comparative-integ": {
            "name": "比较整合 / Comparative Integration",
            "desc": "逐组O2PLS → 比较载荷 → 分面九象限 → WGCNA模块保存Z-score",
            "inputs": "species_config.csv + species_tree (optional)",
        },
        "spatial-trans": {
            "name": "空间转录组 / Spatial Transcriptomics",
            "desc": "数据QC → 空间归一化 → 降维 → 空间聚类 → SVG检测 → 空间DE → 轨迹推断 → 3D重建",
            "modes": "visium / stereoseq / generic (自动检测)",
            "inputs": "spatial_input (10X Visium / Stereo-seq 数据目录)",
        },
        "epitrans": {
            "name": "表观转录组 / Epitranscriptomics",
            "desc": "peak calling → 注释 → 差异甲基化 → DRACH motif → GO/KEGG富集 → Writer/Reader/Eraser分析",
            "modes": "m6A / m5C / hm5C / psi / all",
            "inputs": "epitrans_input (MeRIP-seq / m6A-seq 数据目录)",
        },
        "proteome": {
            "name": "蛋白质组 / Proteomics",
            "desc": "MaxQuant/FragPipe/DIA-NN → QC → 归一化 → 差异蛋白 → 火山图 → PCA → GO/KEGG → PPI → PTM → ML",
            "modes": "label-free / TMT / DIA",
            "inputs": "proteome_input (proteinGroups.txt 或 protein matrix CSV)",
        },
        "integration-3d": {
            "name": "三维多组学交联 / 3D Multi-Omics Integration",
            "desc": "时序转录组×代谢组×蛋白组：multi-block PCA → 3-way O2PLS → 3D tensor → time-lag → 调控级联",
            "modes": "2-omics / 3-omics",
            "inputs": "integ3d_gene + integ3d_metab + integ3d_protein (三个矩阵CSV)",
        },
        "comparative-association": {
            "name": "比较组学关联 / Comparative Multi-Omics Association",
            "desc": "cross-species(跨物种): orthogroup保守性→系统发育信号→物种签名 | cross-condition(跨条件): 条件×时间交互→条件响应→环境网络",
            "modes": "cross-species / cross-condition (同一物种不同栽培条件×相同发育时序)",
            "inputs": "species_config/condition_config + compar_assoc_gene + compar_assoc_metab",
        },
    }

    lines = ["# 📋 可用分析模块 / Available Modules\n"]
    for key, m in modules.items():
        lines.append(f"## `{key}` — {m['name']}")
        lines.append(f"- **功能**: {m['desc']}")
        lines.append(f"- **模式**: {m.get('modes', '默认模式')}")
        lines.append(f"- **所需输入**: `{m['inputs']}`")
        lines.append("")

    lines.append("---")
    lines.append("💡 常用组合 / Common combinations:")
    lines.append("- 完整多组学: `transcriptome + metabolome + integration`")
    lines.append("- 仅转录组: `transcriptome`")
    lines.append("- 仅代谢组: `metabolome`")
    lines.append("- 多物种比较: `comparative-trans + comparative-metab + comparative-integ`")
    lines.append("- 空间转录组: `spatial-trans`")
    lines.append("- 表观转录组: `epitrans`")
    lines.append("- 蛋白质组分析: `proteome`")
    lines.append("- 三维交联: `transcriptome + metabolome + proteome + integration-3d`")
    lines.append("- 跨物种比较关联: `comparative-trans + comparative-metab + comparative-association`")
    lines.append("- 仅整合已有数据: `integration`")

    return "\n".join(lines)
