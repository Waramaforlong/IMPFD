#!/usr/bin/env python3
"""
MS2 SPECTRAL MATCHING — Metabolite Identification
===================================================
Matches experimental MS2 spectra against reference spectral libraries
using cosine similarity of fragment intensity vectors.

Pipeline:
  1. Build spectral library from MSP database (WITH fragment peaks!)
  2. Extract MS2 spectra from mzML files
  3. Group MS2 by precursor m/z → associate with MS1 features
  4. For each feature: cosine match MS2 vs database entries within ppm tolerance
  5. Output: feature_id, matched_name, InChIKey, Formula, similarity_score, etc.

This is TRUE spectral matching, not just m/z lookup.
The original workflow skipped fragment peaks (elif in_peaks: pass) — this does NOT.

Identification levels: level 2 = real MS2 spectral cosine match. The m/z-only
fallback (no MS2 available) is reported at level 4 with a "putative class only"
note (no fragment verification).
"""
import os, sys, re, glob, bisect, json
import numpy as np
import pandas as pd
from collections import defaultdict
import warnings
warnings.filterwarnings("ignore")

# ── Config ────────────────────────────────────────────────────────────────────
RAW_DIR     = os.environ.get("RAW_DIR",         "./metabolomics_mzml_v2")
DB_DIR      = os.environ.get("DB_DIR",          "./spectral_databases")
OUTPUT_DIR  = os.environ.get("OUTPUT_DIR",      "./results/metab_results")
ION_MODE    = os.environ.get("CURRENT_ION_MODE", "pos")
PPM_TOL     = float(os.environ.get("MASS_ERROR_PPM", "10"))
FRAG_PPM    = float(os.environ.get("FRAG_MASS_TOL",   "20"))  # wider for fragments
MIN_COSINE  = float(os.environ.get("MIN_COSINE", "0.3"))      # minimum similarity
TOP_N_MATCH = int(os.environ.get("TOP_N_MATCH", "3"))         # report top N hits
MZML_GLOB   = os.environ.get("MZML_DIR", RAW_DIR)

# ── Fungal metabolite classes ──────────────────────────────────────────────────
FUNGAL_CLASSES = {
    "Polyketide":      ["polyketide","aflatoxin","ochratoxin","lovastatin",
                        "citrinin","patulin","zearalenone","fumonisin"],
    "Terpenoid":       ["terpenoid","terpene","sesquiterpene","diterpene",
                        "sterol","ergosterol","trichothecene","gibberellin","carotenoid"],
    "NRP":             ["nonribosomal","cyclosporin","gliotoxin","siderophore",
                        "echinocandin","peptaibol","beauvericin","enniatin"],
    "Alkaloid":        ["alkaloid","ergot","indole","psilocybin","lysergic",
                        "chaetoglobosin","cytochalasin"],
    "Amino acid":      ["glycine","alanine","serine","threonine","valine","leucine",
                        "isoleucine","proline","phenylalanine","tyrosine","tryptophan",
                        "histidine","lysine","arginine","glutamate","glutamine"],
    "Lipid":           ["lipid","fatty acid","phospholipid","sphingolipid","ceramide",
                        "phosphatidyl","glycerolipid","diacylglycerol"],
    "Carbohydrate":    ["glucose","fructose","trehalose","mannitol","arabitol",
                        "chitin","glucan","sugar","galactose","maltose","sucrose"],
    "Nucleotide":      ["adenine","guanine","cytosine","uracil","purine","pyrimidine",
                        "adenosine","nucleotide","inosine","guanosine"],
    "TCA / Energy":    ["citrate","succinate","fumarate","malate","oxaloacetate",
                        "pyruvate","lactate","acetyl-coa","nad","fad","atp"],
    "Phenylpropanoid": ["phenylpropanoid","flavonoid","coumarin","phenol","stilbene"],
    "Vitamin/Cofactor":["vitamin","riboflavin","niacin","folate","biotin","thiamine"],
    "Organic acid":    ["organic acid","oxalate","benzoate","acetate","propionate",
                        "gluconate","glucuronate"],
}

def classify(name):
    nl = name.lower()
    hits = [cls for cls, kws in FUNGAL_CLASSES.items() if any(kw in nl for kw in kws)]
    return hits if hits else ["Unclassified"]

# ═══════════════════════════════════════════════════════════════════════════════
# 1. BUILD SPECTRAL LIBRARY FROM MSP/MGF DATABASE
# ═══════════════════════════════════════════════════════════════════════════════
print("=" * 60)
print("STAGE 1: Building spectral library from MSP/MGF database")
print("=" * 60)

db_files = sorted(glob.glob(os.path.join(DB_DIR, "*.msp")) +
                  glob.glob(os.path.join(DB_DIR, "*.mgf")))

print(f"Database files found: {len(db_files)}")
for dbf in db_files:
    print(f"  {os.path.basename(dbf)} ({os.path.getsize(dbf)/1024**2:.0f} MB)")

library = []  # [{mz, name, formula, inchikey, fragments: [(mz, int), ...], source}]

for dbf in db_files:
    fname = os.path.basename(dbf)
    cur = {}
    in_peaks = False
    peaks = []
    count = 0
    skipped_no_mz = 0

    with open(dbf, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()

            # MGF format
            if dbf.endswith(".mgf"):
                if line.upper() == "BEGIN IONS":
                    cur = {}; peaks = []; in_peaks = False
                elif line.upper() == "END IONS":
                    if cur and peaks:
                        pm = cur.get("PEPMASS", "0").split()[0]
                        try:
                            mz_val = float(pm)
                            if mz_val > 0:
                                # Normalize intensities
                                ints = np.array([p[1] for p in peaks], dtype=float)
                                if ints.max() > 0:
                                    ints /= ints.max()
                                library.append({
                                    "mz": mz_val,
                                    "name": cur.get("NAME", cur.get("TITLE", "Unknown")),
                                    "formula": cur.get("FORMULA", ""),
                                    "inchikey": cur.get("INCHIKEY", ""),
                                    "fragments": [(p[0], ints[i]) for i, p in enumerate(peaks)],
                                    "source": fname
                                })
                                count += 1
                            else:
                                skipped_no_mz += 1
                        except ValueError:
                            skipped_no_mz += 1
                    cur = {}
                elif "=" in line:
                    k, _, v = line.partition("=")
                    cur[k.strip().upper()] = v.strip()
                elif in_peaks or line and not line.startswith("#"):
                    parts = line.split()
                    if len(parts) >= 2:
                        try:
                            peaks.append((float(parts[0]), float(parts[1])))
                        except ValueError:
                            in_peaks = True  # might be "BEGIN IONS" like marker

            # MSP format
            else:
                if not line:
                    if cur and peaks:
                        pm = cur.get("PRECURSORMZ", cur.get("PRECURSOR_MZ",
                                   cur.get("MW", cur.get("PEPMASS", "0"))))
                        pm = pm.split()[0]
                        try:
                            mz_val = float(pm)
                            if mz_val > 0:
                                ints = np.array([p[1] for p in peaks], dtype=float)
                                if ints.max() > 0:
                                    ints /= ints.max()
                                library.append({
                                    "mz": mz_val,
                                    "name": cur.get("NAME", "Unknown"),
                                    "formula": cur.get("FORMULA", ""),
                                    "inchikey": cur.get("INCHIKEY", ""),
                                    "fragments": [(p[0], ints[i]) for i, p in enumerate(peaks)],
                                    "source": fname
                                })
                                count += 1
                            else:
                                skipped_no_mz += 1
                        except ValueError:
                            skipped_no_mz += 1
                    cur = {}; peaks = []; in_peaks = False
                elif in_peaks:
                    parts = line.split()
                    if len(parts) >= 2:
                        try:
                            peaks.append((float(parts[0]), float(parts[1])))
                        except ValueError:
                            pass
                elif line.upper().startswith("NUM PEAKS"):
                    in_peaks = True
                elif ":" in line:
                    k, _, v = line.partition(":")
                    cur[k.strip().upper()] = v.strip()

    # Handle last entry
    if cur and peaks and dbf.endswith(".msp"):
        pm = cur.get("PRECURSORMZ", cur.get("PRECURSOR_MZ", "0")).split()[0]
        try:
            mz_val = float(pm)
            if mz_val > 0:
                ints = np.array([p[1] for p in peaks], dtype=float)
                if ints.max() > 0: ints /= ints.max()
                library.append({"mz": mz_val, "name": cur.get("NAME","Unknown"),
                                "formula": cur.get("FORMULA",""),
                                "inchikey": cur.get("INCHIKEY",""),
                                "fragments": [(p[0], ints[i]) for i, p in enumerate(peaks)],
                                "source": fname})
                count += 1
        except ValueError:
            pass

    print(f"  {fname}: {count} spectra loaded ({skipped_no_mz} skipped)")

print(f"\nTotal spectral library: {len(library)} reference spectra")

# ── Sort by m/z for binary search ─────────────────────────────────────────────
library.sort(key=lambda x: x["mz"])
lib_mz = np.array([e["mz"] for e in library])

# Separate entries with vs without fragment peaks
lib_with_frags = [e for e in library if len(e["fragments"]) > 0]
lib_no_frags   = [e for e in library if len(e["fragments"]) == 0]
print(f"  With fragment peaks: {len(lib_with_frags)}")
print(f"  Without fragments (m/z-only fallback): {len(lib_no_frags)}")

# ═══════════════════════════════════════════════════════════════════════════════
# 2. EXTRACT MS2 SPECTRA FROM mzML FILES
# ═══════════════════════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("STAGE 2: Extracting MS2 spectra from mzML files")
print("=" * 60)

import pymzml
mzml_files = sorted(glob.glob(os.path.join(MZML_GLOB, f"{ION_MODE}-*.mzML")) +
                    glob.glob(os.path.join(MZML_GLOB, f"{ION_MODE}-*.mzml")))
if not mzml_files:
    mzml_files = sorted(glob.glob(os.path.join(RAW_DIR, f"{ION_MODE}-*.mzML")) +
                        glob.glob(os.path.join(RAW_DIR, f"{ION_MODE}-*.mzml")))
print(f"mzML files: {len(mzml_files)}")

# Extract all MS2 spectra, grouped by precursor m/z (binned)
all_ms2 = defaultdict(list)  # {precursor_bin_mz: [(fragments, sample_id, rt), ...]}

for i, fp in enumerate(mzml_files):
    bn = os.path.basename(fp)
    sid = re.sub(rf'^{ION_MODE}[-_]', '', re.sub(r'\.(mzML|mzml)$', '', bn, flags=re.I))
    ms2_count = 0

    try:
        run = pymzml.run.Reader(fp, MS_precisions={1: 5e-6, 2: 20e-6})
        for spec in run:
            if spec.ms_level != 2:
                continue
            # Get precursor m/z
            pre_mz = None
            if spec.selected_precursors and len(spec.selected_precursors) > 0:
                pre_mz = spec.selected_precursors[0].get('mz', None)

            if pre_mz is None or pre_mz <= 0:
                continue

            peaks = spec.peaks("centroided")
            if peaks is None or len(peaks) == 0:
                continue

            # Normalize fragment intensities
            ints = peaks[:, 1].astype(float)
            if ints.max() > 0:
                ints /= ints.max()

            rt = spec.scan_time_in_minutes()
            if rt is None:
                rt = 0.0

            # Bin by rounded precursor m/z (0.01 Da resolution)
            bin_key = round(pre_mz, 2)
            all_ms2[bin_key].append({
                "precursor_mz": pre_mz,
                "fragments": list(zip(peaks[:, 0].astype(float), ints)),
                "sample_id": sid,
                "rt": float(rt)
            })
            ms2_count += 1

    except Exception as e:
        print(f"  [{i+1}/{len(mzml_files)}] {sid}: ERROR - {e}")
        continue

    if (i+1) % 5 == 0 or i == 0:
        print(f"  [{i+1}/{len(mzml_files)}] {sid}: {ms2_count} MS2 spectra")

total_ms2 = sum(len(v) for v in all_ms2.values())
print(f"\nTotal MS2 spectra extracted: {total_ms2}")
print(f"Unique precursor bins: {len(all_ms2)}")

# ═══════════════════════════════════════════════════════════════════════════════
# 3. COSINE SPECTRAL SIMILARITY FUNCTION
# ═══════════════════════════════════════════════════════════════════════════════
def cosine_similarity(exp_frags, ref_frags, frag_ppm=FRAG_PPM):
    """
    Compute cosine similarity between experimental and reference MS2 spectra.
    Matches fragment peaks within frag_ppm tolerance.

    Scoring:
      - matched reference peaks are aligned to the experimental spectrum and
        contribute to the dot product;
      - UNMATCHED experimental peaks are penalized by adding their intensity
        energy to the experimental norm (they contribute nothing to the dot
        product), so extra unexplained peaks lower the score;
      - the match count is one-way (number of matched REFERENCE peaks).

    Returns: (cosine_score, num_matched_ref_peaks, total_exp_peaks, total_ref_peaks)
    """
    if not exp_frags or not ref_frags:
        return 0.0, 0, len(exp_frags), len(ref_frags)

    ref_mz  = np.array([f[0] for f in ref_frags])
    ref_int = np.array([f[1] for f in ref_frags])
    exp_mz_arr  = np.array([f[0] for f in exp_frags])
    exp_int_arr = np.array([f[1] for f in exp_frags])

    # Align: for each reference peak, find the most intense experimental peak within ppm
    aligned_exp = np.zeros(len(ref_frags))
    aligned_ref = ref_int.copy()

    for j, (rmz, rint) in enumerate(ref_frags):
        delta = rmz * frag_ppm / 1e6
        mask = (exp_mz_arr >= rmz - delta) & (exp_mz_arr <= rmz + delta)
        if mask.any():
            aligned_exp[j] = exp_int_arr[mask].max()

    # Cosine similarity over the aligned vectors
    dot = np.dot(aligned_exp, aligned_ref)
    norm_exp = np.linalg.norm(aligned_exp)
    norm_ref = np.linalg.norm(aligned_ref)

    if norm_exp == 0 or norm_ref == 0:
        return 0.0, 0, len(exp_frags), len(ref_frags)

    # Penalty: unmatched experimental peaks add their energy to the
    # experimental norm (real penalty — replaces the previous no-op loop).
    unmatched_energy = 0.0
    for emz, eint in exp_frags:
        delta = emz * frag_ppm / 1e6
        if not np.any((ref_mz >= emz - delta) & (ref_mz <= emz + delta)):
            unmatched_energy += float(eint) ** 2
    norm_exp_penalized = np.sqrt(norm_exp ** 2 + unmatched_energy)
    if norm_exp_penalized == 0:
        return 0.0, 0, len(exp_frags), len(ref_frags)

    cosine = dot / (norm_exp_penalized * norm_ref)

    # One-way match count: number of matched reference peaks
    matched = int(np.count_nonzero(aligned_exp))

    return float(cosine), matched, len(exp_frags), len(ref_frags)


# ═══════════════════════════════════════════════════════════════════════════════
# 4. MATCH FEATURES AGAINST SPECTRAL LIBRARY
# ═══════════════════════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("STAGE 3: MS2 spectral matching")
print("=" * 60)

# Load feature table
ft_path = os.path.join(OUTPUT_DIR, "features", "feature_table_raw.csv")
ft = pd.read_csv(ft_path)
print(f"Features to annotate: {len(ft)}")

# Track which features get MS2-based identification
annotations = []
ms2_matched = 0
ms2_missed = 0
mz_only_fallback = 0

for i, (_, row) in enumerate(ft.iterrows()):
    if (i + 1) % 250 == 0:
        print(f"  {i+1}/{len(ft)}... (MS2: {ms2_matched}, fallback: {mz_only_fallback})")

    feat_mz = row["mz"]
    feat_rt = row.get("rt", 0)

    # Find MS2 spectra matching this feature's precursor m/z
    bin_key = round(feat_mz, 2)
    ms2_candidates = all_ms2.get(bin_key, [])

    if ms2_candidates:
        # ── MS2 SPECTRAL MATCHING ──────────────────────────────────────────
        # Average the experimental MS2 spectra for this feature
        all_frags = []
        for ms2 in ms2_candidates:
            all_frags.extend(ms2["fragments"])

        if all_frags:
            # Normalize combined fragment intensities
            all_ints = np.array([f[1] for f in all_frags])
            if all_ints.max() > 0:
                all_ints /= all_ints.max()
            all_frags_norm = [(all_frags[k][0], all_ints[k]) for k in range(len(all_frags))]

            # Find library entries within precursor m/z tolerance
            delta = feat_mz * PPM_TOL / 1e6
            idx_lo = bisect.bisect_left(lib_mz, feat_mz - delta)
            idx_hi = bisect.bisect_right(lib_mz, feat_mz + delta)

            best_matches = []
            for j in range(idx_lo, idx_hi):
                entry = library[j]
                if not entry["fragments"]:
                    continue  # Skip entries without fragment peaks

                cosine, n_match, n_exp, n_ref = cosine_similarity(
                    all_frags_norm, entry["fragments"])

                if cosine >= MIN_COSINE:
                    best_matches.append({
                        **entry,
                        "cosine": round(cosine, 4),
                        "matched_peaks": n_match,
                        "exp_peaks": n_exp,
                        "ref_peaks": n_ref,
                        "ppm_error": round(abs(feat_mz - entry["mz"]) / max(entry["mz"], 1e-9) * 1e6, 2)
                    })

            # Sort by cosine similarity (descending)
            best_matches.sort(key=lambda x: -x["cosine"])

            if best_matches:
                ms2_matched += 1
                top = best_matches[0]
                cls = classify(top["name"])
                level = 2 if top.get("inchikey") else 3

                annotations.append({
                    "feature_id": row["feature_id"],
                    "mz": feat_mz, "rt": feat_rt,
                    "matched_name": top["name"],
                    "matched_formula": top.get("formula", ""),
                    "inchikey": top.get("inchikey", ""),
                    "matched_db": top.get("source", ""),
                    "cosine_similarity": top["cosine"],
                    "matched_peaks": top["matched_peaks"],
                    "ppm_error": top["ppm_error"],
                    "identification_level": level,
                    "method": "MS2_cosine",
                    "metabolite_class": ";".join(cls),
                    "ion_mode": ION_MODE
                })
                # Also record alt matches
                for rank, alt in enumerate(best_matches[1:TOP_N_MATCH], 2):
                    annotations[-1][f"alt_name_{rank}"] = alt["name"]
                    annotations[-1][f"alt_cosine_{rank}"] = alt["cosine"]
                continue

    # ── Fallback: m/z-only matching (for features without good MS2) ──────────
    delta = feat_mz * PPM_TOL / 1e6
    idx_lo = bisect.bisect_left(lib_mz, feat_mz - delta)
    idx_hi = bisect.bisect_right(lib_mz, feat_mz + delta)

    best = None; best_ppm = float("inf")
    for j in range(max(0, idx_lo), min(len(lib_mz), idx_hi)):
        e = library[j]
        dppm = abs(feat_mz - e["mz"]) / max(e["mz"], 1e-9) * 1e6
        if dppm < best_ppm:
            best_ppm = dppm; best = e

    if best:
        mz_only_fallback += 1
        cls = classify(best["name"])
        annotations.append({
            "feature_id": row["feature_id"],
            "mz": feat_mz, "rt": feat_rt,
            "matched_name": best["name"],
            "matched_formula": best.get("formula", ""),
            "inchikey": best.get("inchikey", ""),
            "matched_db": best.get("source", ""),
            "cosine_similarity": np.nan,
            "matched_peaks": 0,
            "ppm_error": round(best_ppm, 2),
            # m/z-only: no MS2 verification → level 4; the candidate name is
            # reported as a putative class-level hint only.
            "identification_level": 4,
            "method": "mz_only",
            "annotation_note": "putative class only (accurate-mass match; no MS2)",
            "metabolite_class": ";".join(cls),
            "ion_mode": ION_MODE
        })
    else:
        ms2_missed += 1
        annotations.append({
            "feature_id": row["feature_id"],
            "mz": feat_mz, "rt": feat_rt,
            "matched_name": "", "matched_formula": "", "inchikey": "",
            "matched_db": "", "cosine_similarity": np.nan,
            "matched_peaks": 0, "ppm_error": np.nan,
            "identification_level": 4, "method": "none",
            "metabolite_class": "Unclassified", "ion_mode": ION_MODE
        })

# ═══════════════════════════════════════════════════════════════════════════════
# 5. WRITE RESULTS
# ═══════════════════════════════════════════════════════════════════════════════
ann_df = pd.DataFrame(annotations)

# Fill NaN for alt columns
for col in ann_df.columns:
    if col.startswith("alt_"):
        ann_df[col] = ann_df[col].fillna("")

os.makedirs(os.path.join(OUTPUT_DIR, "identification"), exist_ok=True)
out_path = os.path.join(OUTPUT_DIR, "identification", "metabolite_annotations.csv")
ann_df.to_csv(out_path, index=False)

# Also write a combined annotated feature table
ft_ann = ft.merge(
    ann_df[["feature_id","matched_name","matched_formula","inchikey",
             "cosine_similarity","identification_level","metabolite_class","method"]],
    on="feature_id", how="left"
)
ft_ann_path = os.path.join(OUTPUT_DIR, "features", "feature_table_annotated.csv")
ft_ann.to_csv(ft_ann_path, index=False)

# ── Summary ────────────────────────────────────────────────────────────────────
print(f"\n{'='*60}")
print(f"IDENTIFICATION SUMMARY [{ION_MODE}]")
print(f"{'='*60}")
print(f"  Total features:       {len(ft)}")
print(f"  MS2 cosine matched (level 2): {ms2_matched} ({100*ms2_matched/len(ft):.1f}%)")
print(f"  m/z-only fallback (level 4, putative class only — no MS2): "
      f"{mz_only_fallback} ({100*mz_only_fallback/len(ft):.1f}%)")
print(f"  Unmatched (level 4):  {ms2_missed} ({100*ms2_missed/len(ft):.1f}%)")
print(f"  Total level 4:        {int((ann_df['identification_level'] == 4).sum())}")
n_inchikey = (ann_df["inchikey"] != "").sum()
print(f"  With InChIKey:        {n_inchikey}")
print(f"  Annotations:          {out_path}")
print(f"  Annotated table:      {ft_ann_path}")

# Unique InChIKeys for downstream KEGG/Sankey
inchikeys = ann_df[ann_df["inchikey"] != ""]["inchikey"].unique()
ik_out = os.path.join(OUTPUT_DIR, "identification", "unique_inchikeys.txt")
with open(ik_out, "w") as f:
    for ik in inchikeys:
        name = ann_df[ann_df["inchikey"]==ik]["matched_name"].values[0]
        f.write(f"{ik}\t{name}\n")
print(f"  InChIKey list:        {ik_out} ({len(inchikeys)} unique)")
