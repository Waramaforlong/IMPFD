#!/usr/bin/env python3
"""
通 路 故 事 讲 述 者 — Pathway Storyteller
将基因家族 + 代谢物映射到KEGG通路, 逐步骤讲述发育生物学故事
"""
import os, sys, json, re, csv, numpy as np, pandas as pd
from collections import defaultdict, Counter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import seaborn as sns

PAL = ['#E64B35','#4DBBD5','#00A087','#3C5488','#F39B7F','#8491B4',
       '#91D1C2','#DC0000','#7E6148','#B09C85','#D4AC0D','#5D6D7E',
       '#2ECC71','#E67E22','#1ABC9C','#9B59B6','#F1C40F','#E74C3C']

# ═══════════════════════════════════════════════════════════════════════
# KEGG Pathway Definitions — step-by-step reactions
# ═══════════════════════════════════════════════════════════════════════
PATHWAY_STEPS = {
    "萜类骨架合成 (Terpenoid Backbone)": {
        "pathway_id": "map00900",
        "steps": [
            ("Step1", "乙酰CoA → 甲羟戊酸", "Acetyl-CoA → MVA", ["ACAT","HMGS","HMGR"], ["acetyl-CoA","HMG-CoA","mevalonate"]),
            ("Step2", "甲羟戊酸 → IPP/DMAPP", "MVA → IPP", ["MVK","PMK","MVD","IDI"], ["mevalonate","IPP","DMAPP"]),
            ("Step3", "IPP → GPP (C10)", "IPP→GPP", ["GPS/GPPS"], ["IPP","DMAPP","GPP"]),
            ("Step4", "IPP+GPP → FPP (C15)", "GPP→FPP", ["FPS/FPPS"], ["GPP","IPP","FPP"]),
            ("Step5", "IPP+FPP → GGPP (C20)", "FPP→GGPP", ["GGPS"], ["FPP","IPP","GGPP"]),
            ("Step6", "2×FPP → 氧化鲨烯 (C30)", "FPP→Squalene", ["SQS"], ["FPP","squalene"]),
            ("Step7", "氧化鲨烯 → 三萜骨架", "OS→Triterpene", ["OSC/LSS"], ["2,3-oxidosqualene","triterpene"]),
        ],
        "developmental_role": "提供所有萜类产物的碳骨架前体—早期激活支撑膜甾醇合成,后期供给次生萜类"
    },
    "麦角甾醇合成 (Ergosterol Biosynthesis)": {
        "pathway_id": "map00100",
        "steps": [
            ("Step1", "羊毛甾醇 → 酵母甾醇", "Lanosterol→Zymosterol", ["CYP51","ERG24","ERG25","ERG26","ERG27"], ["lanosterol","zymosterol"]),
            ("Step2", "酵母甾醇 → 麦角甾醇", "Zymosterol→Ergosterol", ["ERG2","ERG3","ERG4","ERG5","ERG6"], ["zymosterol","ergosterol"]),
        ],
        "developmental_role": "真菌细胞膜必需组分—菌丝生长和孢子形成均依赖麦角甾醇"
    },
    "MAPK信号通路 (MAPK Signaling)": {
        "pathway_id": "map04011",
        "steps": [
            ("Step1", "膜受体感知 → Ras激活", "Receptor→Ras", ["RAS1","RAS2","CDC25"], ["signal","Ras-GTP"]),
            ("Step2", "Ras → MAPKKK磷酸化", "Ras→Ste11", ["STE11","STE20"], ["Ras-GTP","Ste11-P"]),
            ("Step3", "MAPKKK → MAPKK → MAPK级联", "Cascade→Fus3/Kss1", ["STE7","FUS3","KSS1"], ["Ste7-P","Fus3-P"]),
            ("Step4", "MAPK → 转录因子激活", "MAPK→TF", ["STE12","TEC1","DIG1"], ["Fus3-P","Ste12-P"]),
            ("Step5", "转录因子 → 发育/交配基因表达", "TF→Targets", ["FUS1","AGA1","FIG1"], ["mating/development genes"]),
        ],
        "developmental_role": "发育信号转导核心—调控菌丝融合、有性生殖和致病性"
    },
    "自噬调控 (Autophagy Regulation)": {
        "pathway_id": "map04140",
        "steps": [
            ("Step1", "TOR感知营养 → ATG1激活", "TOR→ATG1", ["TOR1","TOR2","ATG1","ATG13"], ["nutrients","Atg1-P"]),
            ("Step2", "ATG1复合物 → 吞噬泡形成", "ATG1→Phagophore", ["ATG17","ATG29","ATG31"], ["Atg1-P","phagophore"]),
            ("Step3", "PI3K复合物 → 自噬体延伸", "PI3K→Autophagosome", ["VPS34","ATG14","ATG6"], ["PI3P","autophagosome"]),
            ("Step4", "ATG8/LC3脂化 → 自噬体闭合", "ATG8→Closure", ["ATG8","ATG3","ATG4","ATG7"], ["ATG8-PE","closed autophagosome"]),
            ("Step5", "自噬体-液泡融合 → 内容物降解", "Fusion→Degradation", ["VAM3","VAM7","YPT7"], ["autophagic bodies","amino acids"]),
        ],
        "developmental_role": "发育转型期的细胞重塑—孢子形成前降解冗余细胞器,回收营养"
    },
    "聚酮生物合成 (Polyketide Biosynthesis)": {
        "pathway_id": "map01051",
        "steps": [
            ("Step1", "乙酰CoA → PKS加载", "Acetyl-CoA→PKS", ["PKS"], ["acetyl-CoA","malonyl-CoA"]),
            ("Step2", "PKS链延伸 → 聚酮骨架", "C-chain→Polyketide", ["PKS"], ["malonyl-CoA","polyketide"]),
            ("Step3", "环化/芳构化 → 芳香聚酮", "Cyclization→Aromatic", ["CYC","ARO"], ["polyketide","aromatic"]),
            ("Step4", "后修饰 → 最终产物", "Tailoring→Product", ["MT","GT","OXR"], ["intermediate","melanin/aflatoxin"]),
        ],
        "developmental_role": "次生代谢—黑色素沉积保护孢子,黄曲霉毒素等防御化合物"
    },
}

# ═══════════════════════════════════════════════════════════════════════
# Pathway → Gene Family Mapping
# ═══════════════════════════════════════════════════════════════════════
def map_families_to_pathways(flat_families, gene_expr, eggnog_annot):
    """
    将基因家族映射到通路步骤 (需要真实 eggNOG/KEGG 功能注释)

    Matching rules (real annotation only):
      - enzyme symbol/name ↔ annotation 'Preferred_name' (exact) or
        'Description' (whole-word, case-insensitive)
      - EC tokens (e.g. '1.1.1.1' / 'EC:1.1.1.1') ↔ annotation 'EC' column
      - KO tokens (e.g. 'K01641') ↔ annotation 'KEGG_ko' column

    The previous "enzyme symbol in KO number" substring test could never match
    (enzyme names are not substrings of KO ids) and has been removed.

    Returns: pathway_steps[pathway][step] = {families, genes, metabolites}
    """
    if not eggnog_annot or not os.path.exists(eggnog_annot):
        print("错误:缺少真实输入 eggNOG/KEGG 注释文件 (--eggnog)")
        print("  map_families_to_pathways 需要真实功能注释进行酶-基因匹配, 缺少注释时无法生成通路叙事。")
        sys.exit(1)

    gene_to_preferred = defaultdict(set)
    gene_to_desc = defaultdict(set)
    gene_to_ec = defaultdict(set)
    gene_to_ko = defaultdict(set)

    header = None
    col = {}
    n_data = 0
    with open(eggnog_annot) as f:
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
            gid = parts[col.get('query', 0)].split('.')[0]

            def _field(name):
                i = col.get(name, -1)
                return parts[i] if 0 <= i < len(parts) else ''

            pn = _field('Preferred_name').strip()
            if pn:
                gene_to_preferred[gid].add(pn)
            desc = _field('Description').strip()
            if desc:
                gene_to_desc[gid].add(desc)
            for tok in re.split(r'[,;]', _field('EC')):
                tok = tok.strip().lower()
                if tok:
                    gene_to_ec[gid].add(tok)
            for tok in re.split(r'[,;]', _field('KEGG_ko')):
                tok = tok.strip().lower()
                if tok.startswith('ko:'):
                    tok = tok[3:]
                if tok:
                    gene_to_ko[gid].add(tok)

    if n_data == 0:
        print(f"错误:注释文件没有数据行: {eggnog_annot}")
        sys.exit(1)

    def _enzyme_match_kind(enz, gid):
        """Return the real match type ('EC'|'KO'|'NAME') or None."""
        e = enz.strip()
        el = e.lower()
        if el.startswith('ec:') or re.fullmatch(r'\d+\.\d+\.\d+\.\d+', el):
            ec_norm = el[3:] if el.startswith('ec:') else el
            for ec in gene_to_ec.get(gid, set()):
                ecn = ec[3:] if ec.startswith('ec:') else ec
                if ecn == ec_norm:
                    return 'EC'
            return None
        if re.fullmatch(r'k\d{5}', el):
            return 'KO' if el in gene_to_ko.get(gid, set()) else None
        for pn in gene_to_preferred.get(gid, set()):
            if el == pn.lower():
                return 'NAME'
        for desc in gene_to_desc.get(gid, set()):
            if re.search(r'(?<![a-z0-9])' + re.escape(el) + r'(?![a-z0-9])', desc.lower()):
                return 'NAME'
        return None

    # Map families → enzymes in each pathway step
    pathway_family_map = {}
    for pw_name, pw_data in PATHWAY_STEPS.items():
        pathway_family_map[pw_name] = {}
        for step_name, step_cn, step_en, enzymes, metabolites in pw_data['steps']:
            matched_fams = set()
            matched_genes = []
            for fam_id, genes in flat_families.items():
                for g in genes:
                    g_clean = g.split('.')[0]
                    for enz in enzymes:
                        kind = _enzyme_match_kind(enz, g_clean)
                        if kind:
                            matched_fams.add(fam_id)
                            matched_genes.append((g, enz, kind))
            pathway_family_map[pw_name][step_name] = {
                'families': matched_fams,
                'genes': matched_genes,
                'metabolites': metabolites
            }
    return pathway_family_map

# ═══════════════════════════════════════════════════════════════════════
# Pathway Activity Per Stage
# ═══════════════════════════════════════════════════════════════════════
def compute_pathway_step_activity(pathway_family_map, flat_families, fam_expr_df, meta_abund, stages):
    """
    计算每个通路步骤在每个发育阶段的活性
    """
    step_activity = {}
    for pw_name, steps in pathway_family_map.items():
        step_activity[pw_name] = {}
        for step_name, data in steps.items():
            stage_vals = {}
            for s in stages:
                cols = [f'{s}-{r}' for r in range(1,6)]
                act = 0
                # Family expression as activity
                for fam_id in data['families']:
                    if fam_id in fam_expr_df.index:
                        act += fam_expr_df.loc[fam_id, cols].mean()
                # Metabolite abundance as substrate availability
                for metab_keyword in data['metabolites'][:2]:
                    matches = meta_abund.index[meta_abund.index.str.contains(metab_keyword, case=False)]
                    for m in matches[:2]:
                        act += meta_abund.loc[m, cols].mean() * 0.1  # weight
                stage_vals[s] = act
            step_activity[pw_name][step_name] = stage_vals
    return step_activity

# ═══════════════════════════════════════════════════════════════════════
# MAIN PLOTTING: Pathway Flow Diagram
# ═══════════════════════════════════════════════════════════════════════
def plot_pathway_flow_diagram(pw_name, pw_data, step_activity, pathway_family_map,
                               flat_families, fam_expr_df, meta_abund, stages,
                               gene_expr_raw, output_path):
    """
    绘制通路详图: 每一步 → 具体基因(带表达热图) → 具体代谢物(带丰度热图) → 阶段活性
    Layout per step: [Step label] | [Gene heatmap] | [Metab heatmap] | [Activity bar]
    """
    steps = pw_data['steps']
    n_steps = len(steps)
    fig = plt.figure(figsize=(22, max(10, n_steps * 2.2)), facecolor='white')
    gs = fig.add_gridspec(n_steps, 4, width_ratios=[0.10, 0.35, 0.25, 0.30],
                          hspace=0.55, left=0.04, right=0.96, top=0.93, bottom=0.04)

    for i, (step_name, cn_desc, en_desc, enzymes, metabolites) in enumerate(steps):
        data = pathway_family_map[pw_name].get(step_name, {})
        families = data.get('families', set())
        matched_genes = data.get('genes', [])
        act = step_activity[pw_name].get(step_name, {s: 0 for s in stages})

        # ── Col 0: Step label ──
        ax0 = fig.add_subplot(gs[i, 0]); ax0.axis('off')
        ax0.text(0.5, 0.5, f'Step{i+1}\n{cn_desc[:25]}',
                transform=ax0.transAxes, ha='center', va='center',
                fontsize=8, fontweight='bold', color=PAL[i%18])

        # ── Col 1: Gene expression heatmap ──
        ax1 = fig.add_subplot(gs[i, 1])
        gene_names = [g[0] for g in matched_genes[:8]]  # top 8 matched genes
        if gene_names and gene_expr_raw is not None:
            valid_genes = [g for g in gene_names if g in gene_expr_raw.index]
            if valid_genes:
                gene_data = gene_expr_raw.loc[valid_genes]
                # Z-score per gene
                gene_z = gene_data.subtract(gene_data.mean(axis=1), axis=0).divide(
                    gene_data.std(axis=1)+1e-8, axis=0)
                sns.heatmap(gene_z, ax=ax1, cmap='RdBu_r', center=0,
                           xticklabels=True, yticklabels=True,
                           cbar_kws={'shrink':0.5, 'label':'Z'},
                           linewidths=0.3, linecolor='#EEE')
                ax1.set_title(f'Gene Expression ({len(valid_genes)} genes)', fontsize=8, fontweight='bold')
                ax1.set_xticklabels([s.split('-')[0] for s in gene_data.columns], fontsize=6, rotation=0)
                ax1.set_yticklabels(ax1.get_yticklabels(), fontsize=6)
            else:
                ax1.text(0.5,0.5,'No matched\ngenes',ha='center',va='center',fontsize=9,color='#999')
                ax1.axis('off')
        else:
            ax1.text(0.5,0.5,'No genes\nmapped',ha='center',va='center',fontsize=9,color='#999')
            ax1.axis('off')

        # ── Col 2: Metabolite abundance heatmap ──
        ax2 = fig.add_subplot(gs[i, 2])
        met_names = metabolites[:6]  # top 6 metabolites involved
        matched_mets = []
        for mkw in met_names:
            matches = meta_abund.index[meta_abund.index.str.contains(mkw, case=False, na=False)]
            matched_mets.extend(list(matches[:2]))
        matched_mets = list(set(matched_mets))[:8]

        if matched_mets:
            met_data = meta_abund.loc[matched_mets]
            met_z = met_data.subtract(met_data.mean(axis=1), axis=0).divide(
                met_data.std(axis=1)+1e-8, axis=0)
            sns.heatmap(met_z, ax=ax2, cmap='YlOrRd', center=0,
                       xticklabels=True, yticklabels=True,
                       cbar_kws={'shrink':0.5, 'label':'Z'},
                       linewidths=0.3, linecolor='#EEE')
            ax2.set_title(f'Metabolite Abundance ({len(matched_mets)} mets)', fontsize=8, fontweight='bold')
            ax2.set_xticklabels([s.split('-')[0] for s in met_data.columns], fontsize=6, rotation=0)
            ax2.set_yticklabels([m[:25] for m in ax2.get_yticklabels()], fontsize=6)
        else:
            ax2.text(0.5,0.5,f'Metabolites:\n{chr(10).join(met_names[:4])}',
                    ha='center',va='center',fontsize=7,color='#8B4513', transform=ax2.transAxes)
            ax2.axis('off')

        # ── Col 3: Stage activity + enzyme info ──
        ax3 = fig.add_subplot(gs[i, 3])
        # Activity bar
        bar_vals = [act.get(s, 0) for s in stages]
        ax3.bar(range(len(stages)), bar_vals, color=[PAL[j%18] for j in range(len(stages))],
               alpha=0.7, edgecolor='white')
        ax3.set_xticks(range(len(stages))); ax3.set_xticklabels(stages, fontsize=8)
        ax3.set_ylabel('Activity', fontsize=8)
        ax3.set_title(f'Stage Activity', fontsize=9, color=PAL[i%18])
        ax3.set_facecolor('#FAFAFA')

        # Enzyme & family annotations below bars
        y_bottom = min(bar_vals) * 0.5 if bar_vals else 0
        fam_list = list(families)[:4]
        enzyme_text = f"Enzymes: {', '.join(enzymes[:3])}\nFamilies: {', '.join(fam_list) if fam_list else 'none'}"
        ax3.text(0.5, -0.35, enzyme_text, transform=ax3.transAxes, fontsize=7,
                ha='center', va='top', color='#555', linespacing=1.3)

    fig.suptitle(f'{pw_name}\n{pw_data["developmental_role"]}',
                fontsize=14, fontweight='bold', color='#2E7D32', y=0.998)
    plt.savefig(output_path, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()
    return output_path

# ═══════════════════════════════════════════════════════════════════════
# Pathway Cascade Overview (all pathways × stages)
# ═══════════════════════════════════════════════════════════════════════
def plot_pathway_cascade_overview(step_activity, stages, output_path):
    """多通路发育级联总览图"""
    pw_names = list(step_activity.keys())
    n_pw = len(pw_names)

    fig, axes = plt.subplots(2, 3, figsize=(18, 10), facecolor='white')
    axes = axes.flatten()

    for idx, pw_name in enumerate(pw_names[:6]):
        ax = axes[idx]
        # Aggregate per step
        all_stage_vals = defaultdict(list)
        for step_name, stage_vals in step_activity[pw_name].items():
            for s, v in stage_vals.items():
                all_stage_vals[s].append(v)

        stage_avg = {s: np.mean(vs) for s, vs in all_stage_vals.items()}
        x = range(len(stages))
        y = [stage_avg.get(s, 0) for s in stages]

        ax.fill_between(x, 0, y, alpha=0.2, color=PAL[idx])
        ax.plot(x, y, '-', color=PAL[idx], linewidth=3, marker='o', markersize=10)
        ax.set_xticks(x); ax.set_xticklabels(stages, fontsize=9)
        ax.set_title(pw_name[:40], fontsize=11, fontweight='bold', color=PAL[idx])
        ax.set_ylabel('Pathway Activity', fontsize=9)
        ax.set_facecolor('#FAFAFA'); ax.grid(True, alpha=0.3)

    # Hide extra axes
    for idx in range(n_pw, 6):
        axes[idx].set_visible(False)

    fig.suptitle('Developmental Pathway Cascade Overview', fontsize=15,
                fontweight='bold', color='#2E7D32', y=1.01)
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()

# ═══════════════════════════════════════════════════════════════════════
# Biological Story Generator
# ═══════════════════════════════════════════════════════════════════════
def generate_pathway_story(step_activity, pathway_family_map, stages, output_path):
    """生成通路发育生物学故事"""
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write("# 真菌发育通路解析报告\n\n")
        f.write(f"## 发育阶段: {' → '.join(stages)}\n\n")

        for pw_name, steps in step_activity.items():
            f.write(f"## {pw_name}\n\n")
            pw_data = PATHWAY_STEPS[pw_name]
            f.write(f"**发育角色**: {pw_data['developmental_role']}\n\n")
            f.write(f"**通路ID**: {pw_data['pathway_id']}\n\n")

            f.write("### 逐步骤解析\n\n")
            for step_name, cn_desc, en_desc, enzymes, metabolites in pw_data['steps']:
                stage_vals = steps[step_name]
                peak_stage = max(stage_vals, key=stage_vals.get)
                families = pathway_family_map[pw_name].get(step_name, {}).get('families', set())
                genes = pathway_family_map[pw_name].get(step_name, {}).get('genes', [])

                f.write(f"**{cn_desc}**\n\n")
                f.write(f"- 酶: {', '.join(enzymes[:3])}\n")
                f.write(f"- 匹配基因家族: {len(families)} 个 ({', '.join(list(families)[:5])})\n")
                f.write(f"- 代谢物: {' → '.join(metabolites)}\n")
                f.write(f"- 活性峰值阶段: **Stage {peak_stage}**\n")
                f.write(f"- 阶段活性: {', '.join(f'{s}={stage_vals[s]:.1f}' for s in stages)}\n\n")

            f.write("---\n\n")

        # Overall narrative — derived from the actual per-stage activity statistics
        f.write("## 综合发育叙事\n\n")
        pw_stage_activity = {}
        for pw_name, steps in step_activity.items():
            stage_vals = defaultdict(list)
            for step_name, sv in steps.items():
                for s, v in sv.items():
                    stage_vals[s].append(v)
            pw_stage_activity[pw_name] = {s: float(np.mean(vs)) for s, vs in stage_vals.items()}

        has_signal = any(
            any(abs(v) > 0 for v in d.values()) for d in pw_stage_activity.values()
        ) if pw_stage_activity else False

        if not pw_stage_activity or not has_signal:
            f.write("insufficient data for narrative\n")
        else:
            f.write("基于实际通路步骤活性统计 (每阶段活性最高的通路, 按步骤平均活性排序):\n\n")
            for s in stages:
                ranked = sorted(pw_stage_activity.items(),
                                key=lambda kv: kv[1].get(s, float('-inf')), reverse=True)
                if not ranked:
                    continue
                top_pw, top_vals = ranked[0]
                line = f"- **{s}**: 活性最高通路 = {top_pw} (activity={top_vals.get(s, 0.0):.3f})"
                if len(ranked) > 1:
                    second_pw, second_vals = ranked[1]
                    line += f"; 次高 = {second_pw} (activity={second_vals.get(s, 0.0):.3f})"
                f.write(line + "\n")
            f.write("\n注: 以上排序基于该数据集中测得的通路步骤活性, 仅为描述性统计, 不代表因果调控关系。\n")

    return output_path

# ═══════════════════════════════════════════════════════════════════════
# Main Entry
# ═══════════════════════════════════════════════════════════════════════
def run_pathway_analysis(flat_families, gene_expr, meta_abund, fam_expr_df,
                          metadata, eggnog_annot, output_dir):
    """运行完整通路解析"""
    os.makedirs(output_dir, exist_ok=True)
    stages = sorted(metadata['TimePoint'].unique())
    stages_str = [f'{s}' for s in stages]

    print(f"\n[通路解析] 映射基因家族到 {len(PATHWAY_STEPS)} 条通路...")

    # Map families to pathway steps
    pw_fam_map = map_families_to_pathways(flat_families, gene_expr, eggnog_annot)
    for pw_name, steps in pw_fam_map.items():
        n_matched = sum(1 for s in steps.values() if s['families'])
        n_total = len(steps)
        print(f"  {pw_name[:40]}: {n_matched}/{n_total} steps matched")

    # Compute step activity
    step_act = compute_pathway_step_activity(pw_fam_map, flat_families, fam_expr_df,
                                              meta_abund, stages_str)

    # Generate plots for each pathway
    for pw_name in PATHWAY_STEPS:
        plot_pathway_flow_diagram(pw_name, PATHWAY_STEPS[pw_name], step_act,
                                   pw_fam_map, flat_families, fam_expr_df,
                                   meta_abund, stages_str, gene_expr,
                                   f"{output_dir}/pathway_{pw_name[:20]}.png")

    # Cascade overview
    plot_pathway_cascade_overview(step_act, stages_str,
                                   f"{output_dir}/pathway_cascade_overview.png")

    # Story
    generate_pathway_story(step_act, pw_fam_map, stages_str,
                           f"{output_dir}/PATHWAY_STORY.md")

    print(f"  ✅ 通路解析完成: {output_dir}/")
    return step_act, pw_fam_map
