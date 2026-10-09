#!/usr/bin/env python3
"""
Standalone feature detection for ABSciex mzML files.
Uses pymzml for centroid extraction + intelligent binning across samples.
Outputs a feature table compatible with the metabolomics pipeline.

Strategy:
  1. Extract centroided peaks from each mzML file (pymzml)
  2. Apply noise threshold
  3. Bin features by m/z (10 ppm) and RT (0.3 min) windows across ALL samples
  4. Keep bins with signal in >= min_samples
  5. Output feature_table_raw.csv
"""
import os, sys, glob, warnings
import numpy as np
import pandas as pd
from collections import defaultdict
warnings.filterwarnings("ignore")

# ── Configuration ─────────────────────────────────────────────────────────────
RAW_DIR         = os.environ.get("RAW_DIR",         "./metabolomics_mzml")
OUTPUT_DIR      = os.environ.get("OUTPUT_DIR",      "./features_out")
ION_MODE        = os.environ.get("CURRENT_ION_MODE","pos")
NOISE_THRESHOLD = float(os.environ.get("NOISE_THRESHOLD", "1000"))
MASS_ERROR_PPM  = float(os.environ.get("MASS_ERROR_PPM",  "10"))
RT_TOLERANCE    = float(os.environ.get("RT_TOLERANCE",    "0.3"))
MIN_SAMPLES     = int(os.environ.get("MIN_SAMPLES_PRESENT", "2"))
MIN_FEATURES    = int(os.environ.get("MIN_FEATURES", "100"))

# ── Find mzML files ───────────────────────────────────────────────────────────
mzml_files = sorted(glob.glob(os.path.join(RAW_DIR, f"{ION_MODE}-*.mzML")) +
                    glob.glob(os.path.join(RAW_DIR, f"{ION_MODE}-*.mzml")))
print(f"[{ION_MODE}] Found {len(mzml_files)} mzML files")
if not mzml_files:
    print(f"ERROR: No {ION_MODE} mzML files in {RAW_DIR}")
    sys.exit(1)

# ── Extract sample IDs ────────────────────────────────────────────────────────
import re
sample_ids = []
for fp in mzml_files:
    bn = os.path.basename(fp)
    bn = re.sub(r'\.(mzML|mzml)$', '', bn)
    # Strip ion mode prefix
    sid = re.sub(rf'^{ION_MODE}[-_]', '', bn)
    sample_ids.append(sid)

print(f"[{ION_MODE}] Samples: {sample_ids}")

# ── Stage 1: Extract all centroided peaks ─────────────────────────────────────
print(f"[{ION_MODE}] Stage 1: Extracting centroided peaks...")
import pymzml

all_peaks = []  # list of (mz, rt, intensity, sample_idx)

for i, (sid, fp) in enumerate(zip(sample_ids, mzml_files)):
    count = 0
    try:
        run = pymzml.run.Reader(fp, MS_precisions={1: 5e-6, 2: 20e-6})
        for spec in run:
            if spec.ms_level != 1:
                continue
            rt_min = spec.scan_time_in_minutes()
            if rt_min is None:
                continue
            peaks = spec.peaks("centroided")
            if peaks is None or len(peaks) == 0:
                continue
            for mz, intensity in zip(peaks[:,0], peaks[:,1]):
                if intensity < NOISE_THRESHOLD:
                    continue
                all_peaks.append((float(mz), float(rt_min), float(intensity), i))
                count += 1
        print(f"  [{i+1}/{len(mzml_files)}] {sid}: {count} peaks above noise")
    except Exception as e:
        print(f"  [{i+1}/{len(mzml_files)}] {sid}: ERROR - {e}")

print(f"[{ION_MODE}] Total raw peaks: {len(all_peaks)}")

# ── Stage 2: Bin by m/z and RT ────────────────────────────────────────────────
print(f"[{ION_MODE}] Stage 2: Binning by m/z ({MASS_ERROR_PPM} ppm) and RT ({RT_TOLERANCE} min)...")

# Sort by m/z for efficient binning
all_peaks.sort(key=lambda x: x[0])

# Create bins
bins = []  # list of {mz, rt, intensities: [0]*n_samples, sample_present: set()}
bin_mz_start = all_peaks[0][0]
bin_peaks_in_range = []

for mz, rt, intensity, sidx in all_peaks:
    ppm_diff = (mz - bin_mz_start) / max(bin_mz_start, 1e-9) * 1e6
    if ppm_diff <= MASS_ERROR_PPM:
        bin_peaks_in_range.append((mz, rt, intensity, sidx))
    else:
        # Process current bin: split by RT
        if bin_peaks_in_range:
            bin_peaks_in_range.sort(key=lambda x: x[1])  # sort by RT
            rt_start = bin_peaks_in_range[0][1]
            rt_group = []
            for pmz, prt, pint, psidx in bin_peaks_in_range:
                if prt - rt_start <= RT_TOLERANCE:
                    rt_group.append((pmz, prt, pint, psidx))
                else:
                    if rt_group:
                        intensities = [0.0] * len(sample_ids)
                        samples_present = set()
                        mz_sum = 0.0; rt_sum = 0.0
                        for gmz, grt, gint, gsidx in rt_group:
                            intensities[gsidx] = max(intensities[gsidx], gint)
                            samples_present.add(gsidx)
                            mz_sum += gmz; rt_sum += grt
                        if len(samples_present) >= MIN_SAMPLES:
                            bins.append({
                                'mz': mz_sum / len(rt_group),
                                'rt': rt_sum / len(rt_group),
                                'intensities': intensities,
                                'n_samples': len(samples_present)
                            })
                    rt_start = prt
                    rt_group = [(pmz, prt, pint, psidx)]
            # Handle last RT group
            if rt_group:
                intensities = [0.0] * len(sample_ids)
                samples_present = set()
                mz_sum = 0.0; rt_sum = 0.0
                for gmz, grt, gint, gsidx in rt_group:
                    intensities[gsidx] = max(intensities[gsidx], gint)
                    samples_present.add(gsidx)
                    mz_sum += gmz; rt_sum += grt
                if len(samples_present) >= MIN_SAMPLES:
                    bins.append({
                        'mz': mz_sum / len(rt_group),
                        'rt': rt_sum / len(rt_group),
                        'intensities': intensities,
                        'n_samples': len(samples_present)
                    })
        # Start new m/z bin
        bin_mz_start = mz
        bin_peaks_in_range = [(mz, rt, intensity, sidx)]

print(f"[{ION_MODE}] Feature bins after filtering: {len(bins)}")

# ── Stage 3: Assemble feature table ───────────────────────────────────────────
print(f"[{ION_MODE}] Stage 3: Assembling feature table...")
rows = []
for j, b in enumerate(bins):
    row = {
        'feature_id': f"FT{j+1:06d}",
        'mz': round(b['mz'], 4),
        'rt': round(b['rt'], 3),
    }
    for sidx, sid in enumerate(sample_ids):
        # Use sample_id directly (e.g., "A-1") to match pipeline expectations
        row[sid] = b['intensities'][sidx]
    rows.append(row)

ft = pd.DataFrame(rows)
if not ft.empty:
    ft = ft.sort_values(['mz', 'rt']).reset_index(drop=True)

print(f"[{ION_MODE}] Final feature count: {len(ft)}")

# ── Quality gate ──────────────────────────────────────────────────────────────
if len(ft) < MIN_FEATURES:
    print(f"\n{'='*70}")
    print(f"FEATURE EXTRACTION FAILED: {len(ft)} features < MIN_FEATURES={MIN_FEATURES}")
    print(f"Try lowering NOISE_THRESHOLD (currently {NOISE_THRESHOLD}) or RT_TOLERANCE.")
    print(f"{'='*70}")
    sys.exit(3)

# ── Write output ──────────────────────────────────────────────────────────────
os.makedirs(os.path.join(OUTPUT_DIR, "features"), exist_ok=True)
out_path = os.path.join(OUTPUT_DIR, "features", "feature_table_raw.csv")
ft.to_csv(out_path, index=False)
print(f"[{ION_MODE}] Feature table saved → {out_path}")
print(f"[{ION_MODE}] Distribution of features per sample:")
for sidx, sid in enumerate(sample_ids):
    n_present = (ft[sid] > 0).sum()
    print(f"  {sid}: {n_present} features with signal")
