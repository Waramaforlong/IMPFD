#!/usr/bin/env python3
"""
COMPARATIVE METABOLOMICS PIPELINE v2.0 — Two-Mode Cross-Comparison Analysis
============================================================================
Mode A: single-species-multi-treatment  (same species, different conditions, same stage)
Mode B: multi-species-same-condition   (different species, same treatment, same stage)

Implemented modules (this is the actual scope of the script):
  M1  config parsing & mode detection (SPECIES_CONFIG or auto-detected result dirs)
  M2  feature table + annotation loading
  M3  feature merging by m/z + RT (union / intersection / reference-guided)
  M4  median-based PQN normalization across datasets
  M5  annotation merge + chemical class comparison
  M6  species/condition-specific metabolites (unique InChIKeys)
  M7  comparative PCA input preparation (sample metadata only; PCA itself not run)
  M8  metabolite-species bipartite network
  M9  chemical diversity indices (Shannon, Margalef)
  M10 summary report (JSON)

NOTE: batch-correction, RT alignment, shared-differential, OPLS-DA, pathway
enrichment and comparative-ML steps are NOT implemented by this script and are
no longer claimed here.
"""
import os, sys, glob, json, warnings, re
import numpy as np
import pandas as pd
from collections import Counter, defaultdict
warnings.filterwarnings("ignore")

OUTPUT_DIR  = os.environ.get("OUTPUT_DIR",   "./comparative_metab_results")
SPEC_CONFIG = os.environ.get("SPECIES_CONFIG", "")
COMPARATIVE_MODE = os.environ.get("COMPARATIVE_MODE", "single")  # single | multi
MERGE_MODE  = os.environ.get("FEATURE_MERGE_MODE", "union")
REF_SPECIES = os.environ.get("REFERENCE_SPECIES", "")
PPM_TOL     = float(os.environ.get("MASS_ERROR_PPM", "10"))
RT_TOL      = float(os.environ.get("RT_TOLERANCE", "0.3"))
PALETTE     = os.environ.get("COLOR_PALETTE", "coastal")

COASTAL = ["#006D77","#83C5BE","#EDF6F9","#FFDDD2","#E29578",
           "#264653","#2A9D8F","#E9C46A","#F4A261","#E76F51"]

os.makedirs(OUTPUT_DIR, exist_ok=True)

def log(msg): print(f"[comp-metab] {msg}", flush=True)

# ═══════════════════════════════════════════════════════════════════════════════
# M1. CONFIG PARSING & MODE DETECTION
# ═══════════════════════════════════════════════════════════════════════════════
log("="*60)
log(f"M1. Comparative Metabolomics v2.0 — Mode: {COMPARATIVE_MODE}")
log("="*60)

species_list = []
if SPEC_CONFIG and os.path.exists(SPEC_CONFIG):
    spec_df = pd.read_csv(SPEC_CONFIG)
    for _, row in spec_df.iterrows():
        sid = str(row.get('species_id', row.get('condition_id', '')))
        raw_dir = str(row.get('raw_dir', row.get('metab_dir', '')))
        label = str(row.get('label', sid))
        stage = str(row.get('stage', row.get('developmental_stage', '')))
        treatment = str(row.get('treatment', row.get('condition', '')))
        species_list.append({
            'id': sid, 'raw_dir': raw_dir, 'label': label,
            'stage': stage, 'treatment': treatment
        })
else:
    # Auto-detect: search results directories
    for d in sorted(glob.glob("results_*/metab_results")):
        sid = os.path.basename(os.path.dirname(d))
        ft = glob.glob(os.path.join(d, "**/feature_table_raw.csv"), recursive=True)
        if ft: species_list.append({'id': sid, 'raw_dir': d, 'label': sid, 'stage': '', 'treatment': ''})

if len(species_list) < 2:
    print("错误:缺少真实输入 至少 2 个物种/条件分组; 无法进行跨组比较分析")
    print("  请提供真实分组表 (SPECIES_CONFIG, 含 species_id/condition_id 等列),")
    print("  或准备 >=2 个 results_*/metab_results 数据目录。")
    print("  本流程不再把单一数据集按样本名拆分为伪分组 (Group_X); 模拟分组不可用于科学解释。")
    sys.exit(1)

log(f"  Species/conditions loaded: {len(species_list)}")
for sp in species_list:
    log(f"    {sp['id']}: label={sp['label']}, stage={sp.get('stage','N/A')}, treatment={sp.get('treatment','N/A')}")

# ═══════════════════════════════════════════════════════════════════════════════
# M2. LOAD FEATURE TABLES & ANNOTATIONS
# ═══════════════════════════════════════════════════════════════════════════════
log("M2. Loading feature tables and annotations")
all_features = {}
all_annotations = {}
per_species_stats = []

for sp in species_list:
    sid = sp['id']
    # Find feature tables
    ft_files = glob.glob(os.path.join(sp['raw_dir'], "**/feature_table_raw.csv"), recursive=True)
    if not ft_files:
        ft_files = glob.glob(os.path.join(sp['raw_dir'], "**/pos/features/feature_table_raw.csv"), recursive=True)

    ft = None
    for f in ft_files:
        try:
            tmp = pd.read_csv(f)
            if 'feature_id' in tmp.columns and 'mz' in tmp.columns:
                ft = tmp; break
        except: pass

    if ft is None:
        log(f"  {sid}: No valid feature table found, skipping")
        continue

    ft['feature_id'] = f"{sid}__{ft['feature_id']}"
    all_features[sid] = ft

    # Find annotations
    ann = None
    ann_paths = glob.glob(os.path.join(sp['raw_dir'], "**/metabolite_annotations.csv"), recursive=True)
    for ap in ann_paths:
        try:
            tmp = pd.read_csv(ap)
            if 'feature_id' in tmp.columns:
                tmp['feature_id'] = f"{sid}__{tmp['feature_id']}"
                ann = tmp; break
        except: pass

    if ann is not None:
        all_annotations[sid] = ann

    n_named = 0
    if ann is not None and 'matched_name' in ann.columns:
        n_named = (ann['matched_name'].notna() & (ann['matched_name'] != '')).sum()

    per_species_stats.append({
        'species_id': sid, 'label': sp['label'],
        'n_features': len(ft), 'n_named': n_named,
        'stage': sp.get('stage',''), 'treatment': sp.get('treatment','')
    })
    log(f"  {sid} ({sp['label']}): {len(ft)} features, {n_named} named")

if len(all_features) < 2:
    log("ERROR: Need >=2 species/conditions with valid feature tables.")
    sys.exit(1)

# Save per-species stats
pd.DataFrame(per_species_stats).to_csv(os.path.join(OUTPUT_DIR, "per_species_stats.csv"), index=False)

# ═══════════════════════════════════════════════════════════════════════════════
# M3. FEATURE MERGING (Union | Intersection | Reference-guided)
# ═══════════════════════════════════════════════════════════════════════════════
log(f"M3. Feature merging — mode: {MERGE_MODE}")
species_ids = list(all_features.keys())

def merge_by_mz_rt(feats_dict, merge_mode='union', ppm_tol=PPM_TOL, rt_tol=RT_TOL):
    """Cross-species/condition feature matching by m/z + RT proximity."""
    ref_id = REF_SPECIES if (merge_mode == 'ref-guided' and REF_SPECIES in feats_dict) else list(feats_dict.keys())[0]
    ref_ft = feats_dict[ref_id]
    merged = []

    for _, ref_row in ref_ft.iterrows():
        rmz, rrt = ref_row['mz'], ref_row.get('rt', 0)
        row = {'mz': rmz, 'rt': rrt, 'ref_feature': ref_row['feature_id']}
        present = [ref_id]

        for sid in species_ids:
            if sid == ref_id: continue
            other = feats_dict.get(sid)
            if other is None: continue
            delta = rmz * ppm_tol / 1e6
            matches = other[(other['mz'] >= rmz - delta) & (other['mz'] <= rmz + delta)]
            if matches.empty: continue
            if 'rt' in matches.columns:
                best = matches.loc[(matches['rt'] - rrt).abs().idxmin()]
            else:
                best = matches.iloc[0]
            row[f'feature_{sid}'] = best['feature_id']
            present.append(sid)

        row['n_present'] = len(present)
        row['species_present'] = '|'.join(present)

        if merge_mode == 'intersection' and len(present) < len(species_ids):
            continue
        merged.append(row)

    return pd.DataFrame(merged)

merged_ft = merge_by_mz_rt(all_features, MERGE_MODE)
log(f"  Merged features: {len(merged_ft)} ({MERGE_MODE} mode)")
merged_ft.to_csv(os.path.join(OUTPUT_DIR, "merged_feature_table.csv"), index=False)

# ═══════════════════════════════════════════════════════════════════════════════
# M4. BATCH CORRECTION (simple median-based)
# ═══════════════════════════════════════════════════════════════════════════════
log("M4. Cross-batch normalization (median-PQN)")

def pqn_normalize(feats_dict):
    """Probabilistic Quotient Normalization across batches."""
    normalized = {}
    for sid, ft in feats_dict.items():
        sample_cols = [c for c in ft.columns if c not in ('feature_id','mz','rt')]
        data = ft[sample_cols].values.astype(float)
        data[data == 0] = np.nan
        ref_profile = np.nanmedian(data, axis=1)
        ref_profile[ref_profile == 0] = 1
        quotients = data / ref_profile[:, np.newaxis]
        scale_factors = np.nanmedian(quotients, axis=0)
        scale_factors[scale_factors == 0] = 1
        norm_data = data / scale_factors[np.newaxis, :]
        norm_data = np.nan_to_num(norm_data, nan=np.nanmin(norm_data)/2)
        norm_df = ft.copy()
        norm_df[sample_cols] = norm_data
        normalized[sid] = norm_df
    return normalized

all_features_norm = pqn_normalize(all_features)
log(f"  PQN normalization applied to {len(all_features_norm)} datasets")

# ═══════════════════════════════════════════════════════════════════════════════
# M5. ANNOTATION MERGE & CHEMICAL CLASS COMPARISON
# ═══════════════════════════════════════════════════════════════════════════════
log("M5. Annotation merging and chemical class comparison")

# Merge annotations
all_ann_list = []
for sid, ann in all_annotations.items():
    ann_copy = ann.copy()
    ann_copy['species'] = sid
    all_ann_list.append(ann_copy)

if all_ann_list:
    combined_ann = pd.concat(all_ann_list, ignore_index=True)
    combined_ann.to_csv(os.path.join(OUTPUT_DIR, "combined_annotations.csv"), index=False)

# Chemical class comparison
FUNGAL_CLASSES = {
    "Amino acid": ["glycine","alanine","serine","threonine","valine","leucine","isoleucine","proline","phenylalanine","tyrosine","tryptophan","histidine","lysine","arginine","glutamate","glutamine"],
    "Lipid": ["lipid","fatty acid","phospholipid","sphingolipid","ceramide"],
    "Nucleotide": ["adenine","guanine","cytosine","uracil","purine","pyrimidine","adenosine","nucleotide"],
    "Carbohydrate": ["glucose","fructose","trehalose","mannitol","chitin","glucan","sugar"],
    "Organic acid": ["organic acid","oxalate","benzoate","acetate","citrate","succinate","fumarate","malate","pyruvate","lactate"],
    "Alkaloid": ["alkaloid","ergot","indole","psilocybin","lysergic"],
    "Terpenoid": ["terpenoid","terpene","sesquiterpene","diterpene","sterol","ergosterol"],
    "Phenylpropanoid": ["phenylpropanoid","flavonoid","coumarin","phenol","stilbene"],
    "Polyketide": ["polyketide","aflatoxin","ochratoxin","lovastatin"],
    "NRP": ["nonribosomal","cyclosporin","gliotoxin","siderophore"],
    "Vitamin/Cofactor": ["vitamin","riboflavin","niacin","folate","biotin","thiamine"],
    "TCA/Energy": ["tca","citrate","succinate","fumarate","malate","atp","nad","fad"],
}

class_by_species = {}
for sid, ann in all_annotations.items():
    if 'matched_name' not in ann.columns: continue
    cls_counts = Counter()
    for _, row in ann.iterrows():
        name = str(row.get('matched_name', '')).lower()
        cls_str = str(row.get('metabolite_class', ''))
        for c in cls_str.split(';'):
            c = c.strip()
            if c and c != 'Unclassified': cls_counts[c] += 1
        # Also keyword match
        for cls, kws in FUNGAL_CLASSES.items():
            if any(kw in name for kw in kws):
                cls_counts[cls] += 1
    class_by_species[sid] = dict(cls_counts)
    log(f"  {sid}: {sum(cls_counts.values())} class assignments across {len(cls_counts)} classes")

if class_by_species:
    class_df = pd.DataFrame(class_by_species).fillna(0).astype(int)
    class_df.to_csv(os.path.join(OUTPUT_DIR, "chemical_class_comparison.csv"))
    log(f"  Class comparison: {class_df.shape[0]} classes × {class_df.shape[1]} species")

# ═══════════════════════════════════════════════════════════════════════════════
# M6. SPECIES-SPECIFIC METABOLITES
# ═══════════════════════════════════════════════════════════════════════════════
log("M6. Species/condition-specific metabolites")
specific_metabs = {}
for sid in all_annotations:
    own_iks = set()
    ann = all_annotations[sid]
    if 'inchikey' in ann.columns:
        own_iks = set(ann['inchikey'].dropna().unique())

    other_iks = set()
    for osid, oann in all_annotations.items():
        if osid == sid: continue
        if 'inchikey' in oann.columns:
            other_iks.update(oann['inchikey'].dropna().unique())

    unique = own_iks - other_iks
    specific_metabs[sid] = {'n_unique_inchikeys': len(unique), 'n_total': len(own_iks)}
    log(f"  {sid}: {len(unique)}/{len(own_iks)} unique InChIKeys")

pd.DataFrame(specific_metabs).T.to_csv(os.path.join(OUTPUT_DIR, "species_specific_metabolites.csv"))

# ═══════════════════════════════════════════════════════════════════════════════
# M7. COMPARATIVE PCA DATA
# ═══════════════════════════════════════════════════════════════════════════════
log("M7. Comparative PCA preparation")
# Build combined matrix for PCA across species
pca_data = {}
for sid, ft in all_features_norm.items():
    sample_cols = [c for c in ft.columns if c not in ('feature_id','mz','rt')]
    for sc in sample_cols:
        key = f"{sid}|{sc}"
        pca_data[key] = {'species': sid, 'sample': sc}

pca_info = {
    'n_samples_total': len(pca_data),
    'samples_per_species': {sid: len([c for c in ft.columns if c not in ('feature_id','mz','rt')])
                            for sid, ft in all_features_norm.items()}
}
with open(os.path.join(OUTPUT_DIR, "pca_input_info.json"), 'w') as f:
    json.dump(pca_info, f, indent=2)

# ═══════════════════════════════════════════════════════════════════════════════
# M8. METABOLITE-SPECIES BIPARTITE NETWORK
# ═══════════════════════════════════════════════════════════════════════════════
log("M8. Metabolite-species/condition bipartite network")
edges = []
for _, row in merged_ft.iterrows():
    species_present = str(row.get('species_present', '')).split('|')
    fid = row.get('ref_feature', '')
    for sp in species_present:
        if sp: edges.append({'feature_id': fid, 'species': sp, 'weight': 1})

edge_df = pd.DataFrame(edges)
if not edge_df.empty:
    edge_df.to_csv(os.path.join(OUTPUT_DIR, "metabolite_species_network.csv"), index=False)
    log(f"  Network: {len(edge_df)} edges, {edge_df['feature_id'].nunique()} features, {edge_df['species'].nunique()} species")
else:
    log("  Network: no cross-species edges found")

# ═══════════════════════════════════════════════════════════════════════════════
# M9. CHEMICAL DIVERSITY INDICES
# ═══════════════════════════════════════════════════════════════════════════════
log("M9. Chemical diversity indices")
diversity = {}
for sid, cls_counts in class_by_species.items():
    counts = np.array(list(cls_counts.values()))
    total = counts.sum()
    if total > 0:
        props = counts / total
        shannon = float(-np.sum(props * np.log(props + 1e-10)))
        margalef = float((len(cls_counts) - 1) / np.log(total + 1))
        diversity[sid] = {
            'shannon_index': round(shannon, 3),
            'margalef_index': round(margalef, 3),
            'n_classes': len(cls_counts),
            'n_classified': int(total)
        }
        log(f"  {sid}: Shannon={shannon:.3f}, Margalef={margalef:.3f}, {len(cls_counts)} classes")

pd.DataFrame(diversity).T.to_csv(os.path.join(OUTPUT_DIR, "chemical_diversity.csv"))

# ═══════════════════════════════════════════════════════════════════════════════
# M10. COMPARATIVE SUMMARY & REPORT
# ═══════════════════════════════════════════════════════════════════════════════
summary = {
    'pipeline': 'comparative_metabolome_v2.0',
    'comparative_mode': COMPARATIVE_MODE,
    'merge_mode': MERGE_MODE,
    'n_species': len(species_list),
    'species_ids': [sp['id'] for sp in species_list],
    'per_species_stats': per_species_stats,
    'n_merged_features': len(merged_ft),
    'n_network_edges': len(edges) if not edge_df.empty else 0,
    'chemical_diversity': diversity,
    'output_directory': OUTPUT_DIR,
    'mode_description': {
        'single': 'Same species, different treatments/conditions, same developmental stage',
        'multi': 'Different species, same treatment/condition, same developmental stage'
    }.get(COMPARATIVE_MODE, 'unknown')
}

with open(os.path.join(OUTPUT_DIR, "comparative_summary.json"), 'w') as f:
    json.dump(summary, f, indent=2, default=str)

log("="*60)
log("COMPARATIVE METABOLOMICS PIPELINE COMPLETE")
log(f"  Mode: {COMPARATIVE_MODE} — {summary['mode_description']}")
log(f"  Species/conditions: {summary['n_species']} ({', '.join(summary['species_ids'])})")
log(f"  Merged features: {summary['n_merged_features']}")
log(f"  Output: {OUTPUT_DIR}")
log("="*60)
