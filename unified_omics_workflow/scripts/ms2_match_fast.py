#!/usr/bin/env python3
"""
Optimized MS2 Spectral Matching — STREAMING + PRE-FILTERING
============================================================
Strategy:
  1. Load feature m/z values from feature table (just m/z, no MS2 yet)
  2. STREAM through MSP database, keeping ONLY entries whose precursor m/z
     matches any feature within ppm tolerance
  3. Extract MS2 spectra from mzML files, group by precursor m/z
  4. For features with MS2: cosine-match against pre-filtered lib candidates
  5. For features without MS2: use m/z-only match from pre-filtered lib
"""
import os, sys, re, glob, bisect
import numpy as np
import pandas as pd
from collections import defaultdict
import warnings; warnings.filterwarnings("ignore")
import pymzml

# ── Config ────────────────────────────────────────────────────────────────────
RAW_DIR     = os.environ.get("RAW_DIR",         "./metabolomics_mzml_v2")
DB_DIR      = os.environ.get("DB_DIR",          "./spectral_databases")
OUTPUT_DIR  = os.environ.get("OUTPUT_DIR",      "./results/metab_results")
ION_MODE    = os.environ.get("CURRENT_ION_MODE", "pos")
PPM_TOL     = float(os.environ.get("MASS_ERROR_PPM", "10"))
FRAG_PPM    = float(os.environ.get("FRAG_MASS_TOL",   "20"))
MIN_COSINE  = float(os.environ.get("MIN_COSINE", "0.2"))
TOP_N       = int(os.environ.get("TOP_N_MATCH", "3"))

# Fungal classes (same as before)
FUNGAL_CLASSES = {
    "Polyketide":["polyketide","aflatoxin","ochratoxin","lovastatin","citrinin","patulin","zearalenone","fumonisin"],
    "Terpenoid":["terpenoid","terpene","sesquiterpene","diterpene","sterol","ergosterol","trichothecene","gibberellin","carotenoid"],
    "NRP":["nonribosomal","cyclosporin","gliotoxin","siderophore","echinocandin","peptaibol","beauvericin","enniatin"],
    "Alkaloid":["alkaloid","ergot","indole","psilocybin","lysergic","chaetoglobosin","cytochalasin"],
    "Amino acid":["glycine","alanine","serine","threonine","valine","leucine","isoleucine","proline","phenylalanine","tyrosine","tryptophan","histidine","lysine","arginine","glutamate","glutamine"],
    "Lipid":["lipid","fatty acid","phospholipid","sphingolipid","ceramide","phosphatidyl","glycerolipid"],
    "Carbohydrate":["glucose","fructose","trehalose","mannitol","arabitol","chitin","glucan","sugar"],
    "Nucleotide":["adenine","guanine","cytosine","uracil","purine","pyrimidine","adenosine","nucleotide","inosine"],
    "TCA/Energy":["citrate","succinate","fumarate","malate","oxaloacetate","pyruvate","lactate","acetyl-coa","nad","fad","atp"],
    "Phenylpropanoid":["phenylpropanoid","flavonoid","coumarin","phenol","stilbene"],
    "Vitamin/Cofactor":["vitamin","riboflavin","niacin","folate","biotin","thiamine"],
    "Organic acid":["organic acid","oxalate","benzoate","acetate","propionate","gluconate","glucuronate"],
}
def classify(name):
    nl = name.lower()
    hits = [c for c, kws in FUNGAL_CLASSES.items() if any(k in nl for k in kws)]
    return hits if hits else ["Unclassified"]

def cosine_sim(exp_frags, ref_frags, frag_ppm=FRAG_PPM):
    """Cosine similarity between two fragment lists [(mz, intensity), ...].

    Scoring (consistent with ms2_spectral_match.py):
      - matched reference peaks are aligned to the experimental spectrum and
        contribute to the dot product;
      - unmatched experimental peaks are penalized by adding their intensity
        energy to the experimental norm (they add nothing to the dot product);
      - the returned match count is one-way: the number of matched REFERENCE
        peaks (no forward/reverse double counting).
    """
    if not exp_frags or not ref_frags:
        return 0.0, 0
    ref_mz  = np.array([f[0] for f in ref_frags])
    ref_int = np.array([f[1] for f in ref_frags])
    exp_mz  = np.array([f[0] for f in exp_frags])
    exp_int = np.array([f[1] for f in exp_frags])

    aligned = np.zeros(len(ref_frags))
    matched = 0
    for j, (rmz, _) in enumerate(ref_frags):
        delta = rmz * frag_ppm / 1e6
        mask = (exp_mz >= rmz - delta) & (exp_mz <= rmz + delta)
        if mask.any():
            aligned[j] = exp_int[mask].max()
            matched += 1  # one-way: matched reference peaks only

    dot = np.dot(aligned, ref_int)
    n1, n2 = np.linalg.norm(aligned), np.linalg.norm(ref_int)
    if n1 == 0 or n2 == 0:
        return 0.0, matched

    # Penalty for unmatched experimental peaks: their energy inflates the
    # experimental norm while contributing nothing to the dot product.
    unmatched_energy = 0.0
    for emz, eint in exp_frags:
        delta = emz * frag_ppm / 1e6
        if not np.any((ref_mz >= emz - delta) & (ref_mz <= emz + delta)):
            unmatched_energy += float(eint) ** 2
    norm_exp_penalized = np.sqrt(n1 ** 2 + unmatched_energy)
    if norm_exp_penalized == 0:
        return 0.0, matched
    return float(dot / (norm_exp_penalized * n2)), matched

# ═══════════════════════════════════════════════════════════════════════════════
# STAGE 1: Load feature m/z values
# ═══════════════════════════════════════════════════════════════════════════════
print("=" * 60)
print(f"STAGE 1: Loading features [{ION_MODE}]")
ft_path = os.path.join(OUTPUT_DIR, "features", "feature_table_raw.csv")
ft = pd.read_csv(ft_path)
feat_mz_set = set(round(m, 4) for m in ft["mz"].values)
feat_mz_arr = np.array(sorted(feat_mz_set))
print(f"  Features: {len(ft)}, unique m/z: {len(feat_mz_set)}")
print(f"  m/z range: {feat_mz_arr[0]:.4f} - {feat_mz_arr[-1]:.4f}")

# ═══════════════════════════════════════════════════════════════════════════════
# STAGE 2: Stream through MSP database, keep only matching entries
# ═══════════════════════════════════════════════════════════════════════════════
print(f"\nSTAGE 2: Streaming MSP database (pre-filtering by feature m/z)")

db_files = sorted(glob.glob(os.path.join(DB_DIR, "*.msp")) +
                  glob.glob(os.path.join(DB_DIR, "*.mgf")))

def is_in_feature_range(pm, tol_ppm=PPM_TOL):
    """Check if precursor m/z is within tolerance of any feature"""
    delta = pm * tol_ppm / 1e6
    idx = bisect.bisect_left(feat_mz_arr, pm - delta)
    return idx < len(feat_mz_arr) and feat_mz_arr[idx] <= pm + delta

lib_filtered = []  # Only entries matching feature m/z range
total_parsed = 0
total_kept = 0

for dbf in db_files:
    fname = os.path.basename(dbf)
    cur = {}; peaks = []; in_peaks = False
    count = 0; kept = 0

    with open(dbf, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            is_mgf = dbf.endswith(".mgf")

            if is_mgf:
                if line.upper() == "BEGIN IONS":
                    cur = {}; peaks = []; in_peaks = False
                elif line.upper() == "END IONS":
                    if cur and peaks:
                        pm = float(cur.get("PEPMASS","0").split()[0])
                        if pm > 0 and is_in_feature_range(pm):
                            ints = np.array([p[1] for p in peaks], dtype=float)
                            if ints.max() > 0: ints /= ints.max()
                            lib_filtered.append({
                                "mz": pm, "name": cur.get("NAME",cur.get("TITLE","Unknown")),
                                "formula": cur.get("FORMULA",""),
                                "inchikey": cur.get("INCHIKEY",""),
                                "fragments": [(p[0], ints[i]) for i, p in enumerate(peaks)],
                                "source": fname
                            }); kept += 1
                        count += 1
                    cur = {}
                elif "=" in line and not in_peaks:
                    k, _, v = line.partition("=")
                    cur[k.strip().upper()] = v.strip()
                elif line and not line.startswith("#"):
                    parts = line.split()
                    if len(parts) >= 2:
                        try: peaks.append((float(parts[0]), float(parts[1])))
                        except ValueError: pass
            else:  # MSP
                if not line:
                    if cur and peaks:
                        pm_str = cur.get("PRECURSORMZ", cur.get("PRECURSOR_MZ",
                                   cur.get("MW", cur.get("PEPMASS","0")))).split()[0]
                        try:
                            pm = float(pm_str)
                            if pm > 0 and is_in_feature_range(pm):
                                ints = np.array([p[1] for p in peaks], dtype=float)
                                if ints.max() > 0: ints /= ints.max()
                                lib_filtered.append({
                                    "mz": pm, "name": cur.get("NAME","Unknown"),
                                    "formula": cur.get("FORMULA",""),
                                    "inchikey": cur.get("INCHIKEY",""),
                                    "fragments": [(p[0],ints[i]) for i,p in enumerate(peaks)],
                                    "source": fname
                                }); kept += 1
                            count += 1
                        except ValueError: pass
                    cur = {}; peaks = []; in_peaks = False
                elif in_peaks:
                    parts = line.split()
                    if len(parts) >= 2:
                        try: peaks.append((float(parts[0]), float(parts[1])))
                        except ValueError: pass
                elif line.upper().startswith("NUM PEAKS"):
                    in_peaks = True
                elif ":" in line:
                    k, _, v = line.partition(":")
                    cur[k.strip().upper()] = v.strip()
    total_parsed += count; total_kept += kept
    print(f"  {fname}: parsed {count}, kept {kept} (matching feature m/z range)")

print(f"\n  Total parsed: {total_parsed}, kept: {total_kept}")
print(f"  Filtered library size: {len(lib_filtered)}")

if not lib_filtered:
    print("ERROR: No database entries match any feature m/z. Check PPM tolerance.")
    sys.exit(1)

lib_filtered.sort(key=lambda x: x["mz"])
lib_mz = np.array([e["mz"] for e in lib_filtered])

# ═══════════════════════════════════════════════════════════════════════════════
# STAGE 3: Extract MS2 from mzML files
# ═══════════════════════════════════════════════════════════════════════════════
print(f"\nSTAGE 3: Extracting MS2 spectra from mzML files [{ION_MODE}]")

mzml_files = sorted(glob.glob(os.path.join(RAW_DIR, f"{ION_MODE}-*.mzML")) +
                    glob.glob(os.path.join(RAW_DIR, f"{ION_MODE}-*.mzml")))
print(f"  mzML files: {len(mzml_files)}")

# Group MS2 by precursor bin
ms2_by_bin = defaultdict(list)
total_ms2 = 0

for i, fp in enumerate(mzml_files):
    bn = os.path.basename(fp)
    sid = re.sub(rf'^{ION_MODE}[-_]', '', re.sub(r'\.(mzML|mzml)$', '', bn, flags=re.I))
    try:
        run = pymzml.run.Reader(fp, MS_precisions={1: 5e-6, 2: 20e-6})
        for spec in run:
            if spec.ms_level != 2: continue
            pre = spec.selected_precursors
            if not pre or len(pre) == 0: continue
            pm = pre[0].get('mz', None)
            if pm is None or pm <= 0: continue
            peaks = spec.peaks("centroided")
            if peaks is None or len(peaks) == 0: continue
            ints = peaks[:,1].astype(float)
            if ints.max() > 0: ints /= ints.max()
            rt = spec.scan_time_in_minutes() or 0.0
            ms2_by_bin[round(pm, 2)].append({
                "precursor_mz": pm, "rt": float(rt),
                "fragments": list(zip(peaks[:,0].astype(float), ints)),
                "sample_id": sid
            })
            total_ms2 += 1
    except Exception as e:
        print(f"  [{i+1}] {sid}: ERROR {e}")
    if (i+1) % 10 == 0:
        print(f"  [{i+1}/{len(mzml_files)}] {sid}: collected")

print(f"  Total MS2 spectra: {total_ms2}, unique bins: {len(ms2_by_bin)}")

# ═══════════════════════════════════════════════════════════════════════════════
# STAGE 4: Match each feature
# ═══════════════════════════════════════════════════════════════════════════════
print(f"\nSTAGE 4: Matching features (MS2 cosine + m/z fallback)")

annotations = []
stats = {"ms2_cosine": 0, "mz_fallback": 0, "none": 0}

for i, (_, row) in enumerate(ft.iterrows()):
    if (i+1) % 500 == 0:
        print(f"  {i+1}/{len(ft)} (MS2:{stats['ms2_cosine']} m/z:{stats['mz_fallback']})")

    fmz = row["mz"]; frt = row.get("rt", 0); fid = row["feature_id"]

    # Find MS2 spectra for this feature
    bin_key = round(fmz, 2)
    ms2_list = ms2_by_bin.get(bin_key, [])

    # Find lib entries within precursor ppm
    delta = fmz * PPM_TOL / 1e6
    ilo = bisect.bisect_left(lib_mz, fmz - delta)
    ihi = bisect.bisect_right(lib_mz, fmz + delta)
    candidates = list(range(ilo, ihi))

    best_result = None

    if ms2_list and candidates:
        # ── MS2 COSINE MATCHING ──
        # Merge all MS2 for this feature
        all_frags = []
        for m in ms2_list: all_frags.extend(m["fragments"])
        if all_frags:
            ints = np.array([f[1] for f in all_frags])
            if ints.max() > 0: ints /= ints.max()
            exp_frags_norm = [(all_frags[k][0], ints[k]) for k in range(len(all_frags))]

            best_cos = 0; best_entry = None
            for j in candidates:
                e = lib_filtered[j]
                if not e["fragments"]: continue
                cos, n_match = cosine_sim(exp_frags_norm, e["fragments"])
                if cos > best_cos:
                    best_cos = cos; best_entry = e; best_entry["cosine"] = cos
                    best_entry["n_match"] = n_match

            if best_entry and best_cos >= MIN_COSINE:
                best_result = {**best_entry, "method": "MS2_cosine"}
                stats["ms2_cosine"] += 1

    if best_result is None and candidates:
        # ── m/z-only fallback ──
        best = min(candidates, key=lambda j: abs(fmz - lib_filtered[j]["mz"]))
        e = lib_filtered[best]
        best_result = {
            **e, "cosine": np.nan, "n_match": 0,
            "method": "mz_only",
            "ppm_error": round(abs(fmz - e["mz"])/max(e["mz"],1e-9)*1e6, 2)
        }
        stats["mz_fallback"] += 1

    if best_result is None:
        best_result = {
            "mz": fmz, "name": "", "formula": "", "inchikey": "",
            "fragments": [], "source": "", "cosine": np.nan,
            "n_match": 0, "method": "none"
        }
        stats["none"] += 1

    cls = classify(best_result.get("name", ""))
    # MSI-style levels: level 2 = real MS2 cosine library match; m/z-only
    # fallback = level 3 (putative); no hit = level 4.
    if best_result["method"] == "MS2_cosine":
        level = 2  # verified by real MS2 spectral cosine match
    elif best_result["method"] == "mz_only" and best_result.get("name"):
        level = 3  # putative: precursor m/z match only, no MS2 verification
    else:
        level = 4

    annotations.append({
        "feature_id": fid, "mz": fmz, "rt": frt,
        "matched_name": best_result.get("name", ""),
        "matched_formula": best_result.get("formula", ""),
        "inchikey": best_result.get("inchikey", ""),
        "matched_db": best_result.get("source", ""),
        "cosine_similarity": round(best_result.get("cosine", np.nan), 4) if not np.isnan(best_result.get("cosine", np.nan)) else "",
        "matched_peaks": best_result.get("n_match", 0),
        "ppm_error": round(best_result.get("ppm_error", np.nan), 2) if "ppm_error" in best_result else "",
        "identification_level": level,
        "method": best_result["method"],
        "metabolite_class": ";".join(cls),
        "ion_mode": ION_MODE
    })

# ═══════════════════════════════════════════════════════════════════════════════
# STAGE 5: Write results
# ═══════════════════════════════════════════════════════════════════════════════
ann_df = pd.DataFrame(annotations)
os.makedirs(os.path.join(OUTPUT_DIR, "identification"), exist_ok=True)
out_path = os.path.join(OUTPUT_DIR, "identification", "metabolite_annotations.csv")
ann_df.to_csv(out_path, index=False)

# Write InChIKey list for Sankey
inchikeys = ann_df[ann_df["inchikey"].astype(str).str.len() > 5]["inchikey"].unique()
ik_out = os.path.join(OUTPUT_DIR, "identification", "unique_inchikeys.txt")
with open(ik_out, "w") as f:
    for ik in inchikeys:
        name = ann_df[ann_df["inchikey"]==ik]["matched_name"].values[0]
        f.write(f"{ik}\t{name}\n")

# Summary
n_ms2 = stats["ms2_cosine"]; n_mz = stats["mz_fallback"]; n_no = stats["none"]
n_level2 = (ann_df["identification_level"] <= 2).sum()
print(f"\n{'='*60}")
print(f"IDENTIFICATION COMPLETE [{ION_MODE}]")
print(f"{'='*60}")
print(f"  MS2 cosine matched:  {n_ms2} ({100*n_ms2/len(ft):.1f}%)")
print(f"  m/z-only fallback:   {n_mz} ({100*n_mz/len(ft):.1f}%)")
print(f"  Unmatched:           {n_no} ({100*n_no/len(ft):.1f}%)")
print(f"  Level 2 (MS2 cosine verified): {n_level2}")
print(f"  Unique InChIKeys:    {len(inchikeys)}")
print(f"  Output: {out_path}")
