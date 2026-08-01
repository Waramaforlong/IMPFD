#!/usr/bin/env python3
"""
Fast metabolite identification via indexed m/z lookup.
Parses MSP databases, builds sorted m/z index, then binary-searches
each feature against the database (O(n*log(m)) instead of O(n*m)).

Usage:
  python3 fast_identify.py <feature_table.csv> <db_dir> <output.csv> [ion_mode] [ppm_tol]
"""
import os, sys, re, glob, bisect
import numpy as np
import pandas as pd
from collections import defaultdict

# ── Config ────────────────────────────────────────────────────────────────────
ft_path   = sys.argv[1]
db_dir    = sys.argv[2]
out_path  = sys.argv[3]
ion_mode  = sys.argv[4] if len(sys.argv) > 4 else "positive"
ppm_tol   = float(sys.argv[5]) if len(sys.argv) > 5 else 10.0

# ── Parse MSP database ────────────────────────────────────────────────────────
print(f"Parsing MSP databases from: {db_dir}")
entries = []
msp_files = sorted(glob.glob(os.path.join(db_dir, "*.msp")) +
                   glob.glob(os.path.join(db_dir, "*.mgf")))

for dbf in msp_files:
    fsize_mb = os.path.getsize(dbf) / (1024*1024)
    print(f"  Reading {os.path.basename(dbf)} ({fsize_mb:.0f} MB)...")

    cur = {}
    in_peaks = False
    count = 0

    with open(dbf, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                if cur:
                    # Extract precursor m/z
                    pm_str = cur.get("PRECURSORMZ", cur.get("PRECURSOR_MZ",
                                   cur.get("MW", cur.get("PEPMASS", "0"))))
                    # PEPMASS format: "123.45 678.90" (m/z intensity)
                    pm_str = pm_str.split()[0]                    try:
                        pm = float(pm_str)
                        if pm > 0:
                            entries.append({
                                "mz": pm,
                                "name": cur.get("NAME", "Unknown"),
                                "formula": cur.get("FORMULA", ""),
                                "inchikey": cur.get("INCHIKEY", ""),
                                "ion_mode": cur.get("IONMODE", cur.get("ION_MODE", "")).lower(),
                                "source": os.path.basename(dbf).replace(".msp","").replace(".mgf","")
                            })
                            count += 1
                    except ValueError:
                        pass
                cur = {}
                in_peaks = False
            elif in_peaks:
                continue  # skip fragment peaks
            elif line.upper().startswith("NUM PEAKS"):
                in_peaks = True
            elif ":" in line and not in_peaks:
                k, _, v = line.partition(":")
                cur[k.strip().upper()] = v.strip()

    print(f"    Parsed {count} entries")

print(f"Total DB entries: {len(entries)}")

# Filter by ion mode (if available)
mode_kw = "positive" if ion_mode.lower() in ("pos", "positive") else "negative"
entries_filtered = [e for e in entries
                    if not e["ion_mode"] or e["ion_mode"] == mode_kw]
print(f"After ion-mode filter ({mode_kw}): {len(entries_filtered)} entries")

if not entries_filtered:
    print("WARNING: No DB entries match ion mode. Using all entries.")
    entries_filtered = entries

# ── Build sorted m/z index ────────────────────────────────────────────────────
entries_filtered.sort(key=lambda x: x["mz"])
db_mz = np.array([e["mz"] for e in entries_filtered])
print(f"Building m/z index: {len(db_mz)} entries, range [{db_mz[0]:.4f} - {db_mz[-1]:.4f}]")

# ── Load feature table ─────────────────────────────────────────────────────────
ft = pd.read_csv(ft_path)print(f"Features to annotate: {len(ft)}")
print(f"Columns: {list(ft.columns[:5])}...")

# ── Fungal metabolite classes ──────────────────────────────────────────────────
FUNGAL_CLASSES = {
    "Polyketide":      ["polyketide","aflatoxin","ochratoxin","lovastatin",
                        "citrinin","patulin","zearalenone","fumonisin",
                        "alternariol","deoxynivalenol","nivalenol"],
    "Terpenoid":       ["terpenoid","terpene","sesquiterpene","diterpene",
                        "sterol","ergosterol","trichothecene","gibberellin",
                        "carotenoid","lanosterol","squalene"],
    "NRP":             ["nonribosomal","cyclosporin","gliotoxin",
                        "siderophore","echinocandin","peptaibol",
                        "beauvericin","enniatin"],
    "Alkaloid":        ["alkaloid","ergot","indole","psilocybin",
                        "lysergic","chaetoglobosin","cytochalasin"],
    "Amino acid":      ["glycine","alanine","serine","threonine","valine",
                        "leucine","isoleucine","proline","phenylalanine",
                        "tyrosine","tryptophan","histidine","lysine",
                        "arginine","glutamate","glutamine","cysteine",
                        "methionine","aspartate","asparagine"],
    "Lipid":           ["lipid","fatty acid","phospholipid","sphingolipid",
                        "ceramide","phosphatidyl","glycerolipid",
                        "diacylglycerol","triacylglycerol","lysophospho"],
    "Carbohydrate":    ["glucose","fructose","trehalose","mannitol",
                        "arabitol","glycerol","chitin","glucan","sugar"],
    "Nucleotide":      ["adenine","guanine","cytosine","uracil","purine",
                        "pyrimidine","adenosine","nucleotide","inosine"],
    "TCA/Energy":      ["citrate","succinate","fumarate","malate",
                        "oxaloacetate","pyruvate","lactate","acetyl-coa",
                        "nad","fad","atp","isocitrate","alpha-ketoglutarate"],
    "Phenylpropanoid": ["phenylpropanoid","flavonoid","coumarin","lignin",
                        "phenol","stilbene","resveratrol","quercetin"],
    "Vitamin/Cofactor":["vitamin","riboflavin","niacin","folate","biotin",
                        "thiamine","pantothenate","coenzyme","pyridoxal"],
    "Organic acid":    ["organic acid","oxalate","benzoate","acetate",
                        "propionate","butyrate","gluconate","glucuronate"],
}

def classify(name):
    nl = name.lower()
    hits = [cls for cls, kws in FUNGAL_CLASSES.items()
            if any(kw in nl for kw in kws)]
    return hits if hits else ["Unclassified"]
# ── Fast binary search annotation ─────────────────────────────────────────────
print(f"Annotating features (ppm tolerance: {ppm_tol})...")

annotations = []
for i, (_, row) in enumerate(ft.iterrows()):
    if (i + 1) % 500 == 0:
        print(f"  {i+1}/{len(ft)}...")

    feat_mz = row["mz"]

    # Calculate m/z window for ppm tolerance
    delta = feat_mz * ppm_tol / 1e6
    lo, hi = feat_mz - delta, feat_mz + delta

    # Binary search for range
    idx_lo = bisect.bisect_left(db_mz, lo)
    idx_hi = bisect.bisect_right(db_mz, hi)

    best = None
    best_ppm = float("inf")

    for j in range(max(0, idx_lo), min(len(db_mz), idx_hi)):
        e = entries_filtered[j]
        dppm = abs(feat_mz - e["mz"]) / max(e["mz"], 1e-9) * 1e6
        if dppm < best_ppm:
            best_ppm = dppm
            best = e

    name = best["name"] if best else ""
    formula = best["formula"] if best else ""
    inchikey = best["inchikey"] if best else ""
    source = best["source"] if best else ""
    cls = classify(name) if name else ["Unclassified"]

    # Identification level
    if best and inchikey:
        level = 2  # InChIKey match
    elif best and formula:
        level = 3  # Formula match
    elif best:
        level = 3  # Name-only match via m/z
    else:
        level = 4  # Unknown

    annotations.append({        "feature_id": row["feature_id"],
        "mz": feat_mz,
        "rt": row.get("rt", 0),
        "matched_name": name,
        "matched_formula": formula,
        "inchikey": inchikey,
        "matched_db": source,
        "ppm_error": round(best_ppm, 3) if best else np.nan,
        "identification_level": level,
        "metabolite_class": ";".join(cls),
        "ion_mode": ion_mode
    })

ann_df = pd.DataFrame(annotations)

# ── Write outputs ─────────────────────────────────────────────────────────────
ann_df.to_csv(out_path, index=False)

n_level2 = (ann_df["identification_level"] <= 2).sum()
n_level3 = (ann_df["identification_level"] <= 3).sum()
print(f"\nAnnotation complete!")
print(f"  Level ≤2 (InChIKey): {n_level2}/{len(ann_df)} ({100*n_level2/len(ann_df):.1f}%)")
print(f"  Level ≤3 (formula/name): {n_level3}/{len(ann_df)} ({100*n_level3/len(ann_df):.1f}%)")
print(f"  Unknown (level 4): {len(ann_df) - n_level3}")
print(f"  Output: {out_path}")

# Show top classes
from collections import Counter
class_counts = Counter()
for cls_str in ann_df["metabolite_class"]:
    for c in cls_str.split(";"):
        if c != "Unclassified":
            class_counts[c] += 1
print(f"\nTop metabolite classes:")
for cls, cnt in class_counts.most_common(10):
    print(f"  {cls}: {cnt}")
