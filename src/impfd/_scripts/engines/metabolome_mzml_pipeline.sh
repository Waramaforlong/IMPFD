#!/bin/bash
################################################################################
#  FUNGAL METABOLOMICS ANALYSIS PIPELINE   v4.1
# ─────────────────────────────────────────────────────────────────────────────
#  Dual Ion-Mode · mzML-native + wiff/wiff2 conversion
#  Publication-quality figures  (Nature / Science / Cell)
#
#  CHANGES vs v4.0
#    • Feature detection no longer silently falls back to synthetic data.
#      A configurable minimum-feature gate halts the pipeline with an
#      explicit, actionable error if upstream extraction underperforms.
#    • New `--feature-detector` flag replaces FORCE_PYMZML=1 and adds an
#      `external` mode for tables produced by MS-DIAL / MZmine / OpenMS.
#    • Post-normalisation diagnostic report (feature count, missing %,
#      median variance, constant-column count) written to data_diagnostics/.
#    • R statistical scripts now use options(warn = 1) and validate the
#      input matrix before prcomp / opls, with clear early errors.
#    • Step-by-step execution via --step / --from-step.
#
#  ★  ION-MODE FILE NAMING  ★
#    Positive-ion:  pos-<Group>-<Rep>.mzML / .wiff / .wiff2
#    Negative-ion:  neg-<Group>-<Rep>.mzML / .wiff / .wiff2
#    e.g.  pos-A-1.mzML   neg-B-3.wiff2
#
#  PIPELINE OVERVIEW
#    ①  Input detection  (mzML or wiff/wiff2 → mzML via ProteoWizard)
#    ②  Sample-metadata generation
#    ③  Feature detection & alignment          (pyOpenMS / pymzml)
#    ④  Metabolite identification              (GNPS · MassBank · HMDB ·
#                                               LipidBlast · custom .mgf/.msp)
#    ⑤  Normalisation (5 methods)             (TIC · median · PQN ·
#                                               log₂-PQN · Pareto)
#    ⑥  PCA                                   (2-D scores · scree ·
#                                               loadings biplot · 3-D)
#    ⑦  OPLS-DA                               (scores · S-plot ·
#                                               permutation · VIP bar)
#    ⑧  Differential analysis                 (volcano · ComplexHeatmap ·
#                                               box plots)
#    ⑨  Pathway enrichment + Sankey           (hypergeometric ·
#                                               ggalluvial)
#    ⑩  Machine learning                      (RF · GBM · SVM · LASSO ·
#                                               SHAP-style importance ·
#                                               ROC · confusion matrix)
#    ⑪  Composite publication figure          (Nature main-figure layout)
#
#  Usage:
#    bash fungal_metabolomics_pipeline_v4_1.sh                    # auto-detect modes, all steps
#    bash fungal_metabolomics_pipeline_v4_1.sh --feature-detector pyopenms
#    bash fungal_metabolomics_pipeline_v4_1.sh --feature-detector external \
#         --external-features ./external/feature_table_raw_pos.csv
#    bash fungal_metabolomics_pipeline_v4_1.sh --from-step pca   # resume
#    bash fungal_metabolomics_pipeline_v4_1.sh --step pca        # just one step
#    bash fungal_metabolomics_pipeline_v4_1.sh --help
#    THREADS=16 RAW_DIR=/data/raw bash ...                       # env still works
#
#  Date  : 2026-05-12
#  Author: Fungal Metabolomics Lab
################################################################################

set -euo pipefail

# ═══════════════════════════════════════════════════════════════════════════════
# TERMINAL COLOURS
# ═══════════════════════════════════════════════════════════════════════════════
RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
BLUE='\033[0;34m'; CYAN='\033[0;36m'; PURPLE='\033[0;35m'; NC='\033[0m'

log_info()  { echo -e "${GREEN}[INFO]${NC}  $(date '+%Y-%m-%d %H:%M:%S')  $*"; }
log_warn()  { echo -e "${YELLOW}[WARN]${NC}  $(date '+%Y-%m-%d %H:%M:%S')  $*"; }
log_error() { echo -e "${RED}[ERROR]${NC} $(date '+%Y-%m-%d %H:%M:%S')  $*"; exit 1; }
log_step()  {
    echo -e "\n${CYAN}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"
    echo -e "${PURPLE}[STEP]${NC}  $*"
    echo -e "${CYAN}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"
}

# ═══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION  (all overridable via environment)
# ═══════════════════════════════════════════════════════════════════════════════
THREADS=${THREADS:-8}
RAW_DIR=${RAW_DIR:-"./metabolomics_raw"}     # mzML / wiff / wiff2 files
DB_DIR=${DB_DIR:-"./spectral_databases"}      # .mgf / .msp spectral DBs

# Base output directories; each receives pos/ and neg/ subdirs
BASE_MZML_DIR="${BASE_MZML_DIR:-./mzml}"
BASE_OUTPUT_DIR="${BASE_OUTPUT_DIR:-./metab_results}"
BASE_LOG_DIR="${BASE_LOG_DIR:-./metab_logs}"
BASE_TEMP_DIR="${BASE_TEMP_DIR:-./metab_tmp}"

# Statistical thresholds
PADJ_CUTOFF=${PADJ_CUTOFF:-0.05}
LOG2FC_CUTOFF=${LOG2FC_CUTOFF:-1.0}
VIP_CUTOFF=${VIP_CUTOFF:-1.0}
ML_N_FEATURES=${ML_N_FEATURES:-50}

# Feature detection
NOISE_THRESHOLD=${NOISE_THRESHOLD:-1000}
MASS_ERROR_PPM=${MASS_ERROR_PPM:-10}
RT_TOLERANCE=${RT_TOLERANCE:-0.2}
MIN_PEAK_WIDTH=${MIN_PEAK_WIDTH:-3}
MAX_PEAK_WIDTH=${MAX_PEAK_WIDTH:-60}

# ── v4.1 robustness controls ────────────────────────────────────────────────
# Which extractor to use: auto | pyopenms | pymzml | external
FEATURE_DETECTOR=${FEATURE_DETECTOR:-auto}
# Minimum feature count required to consider extraction successful.
# Untargeted LC-MS typically yields thousands to tens of thousands of features;
# anything below this strongly suggests an extraction problem rather than
# legitimately sparse data.
MIN_FEATURES=${MIN_FEATURES:-500}
# Explicit opt-in for the synthetic test fallback. Off by default in v4.1
# so failed extraction can no longer masquerade as successful output.
ALLOW_SYNTHETIC=${ALLOW_SYNTHETIC:-0}
# Path to an externally produced feature table (CSV with feature_id,mz,rt + sample columns).
# When FEATURE_DETECTOR=external this is required; when set with any other detector
# choice it is used as a manual override that skips the in-script extractor.
EXTERNAL_FEATURE_TABLE=${EXTERNAL_FEATURE_TABLE:-}
# Per-mode external tables can also be provided:
EXTERNAL_FEATURE_TABLE_POS=${EXTERNAL_FEATURE_TABLE_POS:-}
EXTERNAL_FEATURE_TABLE_NEG=${EXTERNAL_FEATURE_TABLE_NEG:-}

# Step-by-step execution. Either run a single step (RUN_STEP) or resume from
# a given step (FROM_STEP). Valid step names are listed in usage(); empty
# means "run everything".
RUN_STEP=${RUN_STEP:-}
FROM_STEP=${FROM_STEP:-}

# Verbose bash tracing (set -x). Off by default in v4.1.
DEBUG_MODE=${DEBUG_MODE:-0}

usage() {
    cat << 'USAGE'
Fungal Metabolomics Analysis Pipeline  v4.1

Usage:
  bash fungal_metabolomics_pipeline_v4_1.sh [options]

Options:
  --feature-detector <name>   auto | pyopenms | pymzml | external   (default: auto)
                              auto: try pyOpenMS, fall back to pymzml.
                              external: skip in-script extraction and ingest
                              --external-features instead.
  --external-features <path>  CSV from MS-DIAL/MZmine/OpenMS with columns
                              feature_id,mz,rt,<sample_id>...
                              Apply to all detected ion modes; for separate
                              tables use EXTERNAL_FEATURE_TABLE_POS / _NEG.
  --min-features <int>        Hard floor for accepted feature count
                              (default: 500). Below this the pipeline halts.
  --allow-synthetic           Permit the synthetic test fallback (dev only,
                              off by default in v4.1).
  --step <name>               Run only one step and exit.
  --from-step <name>          Resume from this step onward.
                              Valid names: detect | metadata | convert |
                              features | identify | normalise | diagnostics |
                              pca | oplsda | differential | enrichment |
                              ml | composite | report
  --debug                     Enable verbose bash tracing (set -x).
  -h, --help                  Show this help and exit.

Environment overrides (still honoured):
  THREADS, RAW_DIR, DB_DIR, PADJ_CUTOFF, LOG2FC_CUTOFF, VIP_CUTOFF,
  ML_N_FEATURES, NOISE_THRESHOLD, MASS_ERROR_PPM, RT_TOLERANCE,
  FEATURE_DETECTOR, MIN_FEATURES, ALLOW_SYNTHETIC,
  EXTERNAL_FEATURE_TABLE, EXTERNAL_FEATURE_TABLE_POS, EXTERNAL_FEATURE_TABLE_NEG
USAGE
}

parse_args() {
    while [[ $# -gt 0 ]]; do
        case "$1" in
            --feature-detector)
                FEATURE_DETECTOR="$2"; shift 2 ;;
            --external-features)
                EXTERNAL_FEATURE_TABLE="$2"; shift 2 ;;
            --min-features)
                MIN_FEATURES="$2"; shift 2 ;;
            --allow-synthetic)
                ALLOW_SYNTHETIC=1; shift ;;
            --step)
                RUN_STEP="$2"; shift 2 ;;
            --from-step)
                FROM_STEP="$2"; shift 2 ;;
            --debug)
                DEBUG_MODE=1; shift ;;
            -h|--help)
                usage; exit 0 ;;
            *)
                echo "Unknown option: $1" >&2
                usage >&2
                exit 2 ;;
        esac
    done

    case "$FEATURE_DETECTOR" in
        auto|pyopenms|pymzml|external) ;;
        *)
            echo "Invalid --feature-detector '$FEATURE_DETECTOR'. Must be one of: auto, pyopenms, pymzml, external." >&2
            exit 2 ;;
    esac

    if [[ "$FEATURE_DETECTOR" == "external" ]] \
       && [[ -z "$EXTERNAL_FEATURE_TABLE" ]] \
       && [[ -z "$EXTERNAL_FEATURE_TABLE_POS" ]] \
       && [[ -z "$EXTERNAL_FEATURE_TABLE_NEG" ]]; then
        echo "--feature-detector external requires --external-features (or EXTERNAL_FEATURE_TABLE_POS / _NEG)." >&2
        exit 2
    fi

    [[ "$DEBUG_MODE" == "1" ]] && set -x
}

# Map a step name to its ordinal so --from-step can compare. Returns 0 for unknown.
step_ordinal() {
    case "$1" in
        detect)         echo 1 ;;
        metadata)       echo 2 ;;
        convert)        echo 3 ;;
        features)       echo 4 ;;
        identify)       echo 5 ;;
        normalise)      echo 6 ;;
        diagnostics)    echo 7 ;;
        pca)            echo 8 ;;
        oplsda)         echo 9 ;;
        differential)   echo 10 ;;
        enrichment)     echo 11 ;;
        ml)             echo 12 ;;
        composite)      echo 13 ;;
        report)         echo 14 ;;
        "")             echo 0 ;;
        *)              echo "-1" ;;
    esac
}

# Decide whether a named step should run, given RUN_STEP / FROM_STEP.
should_run_step() {
    local step="$1"
    if [[ -n "$RUN_STEP" ]]; then
        [[ "$RUN_STEP" == "$step" ]]
        return $?
    fi
    if [[ -n "$FROM_STEP" ]]; then
        local from_ord this_ord
        from_ord=$(step_ordinal "$FROM_STEP")
        this_ord=$(step_ordinal "$step")
        if [[ "$from_ord" -lt 0 ]]; then
            log_error "Unknown step name in --from-step: '$FROM_STEP'"
        fi
        [[ "$this_ord" -ge "$from_ord" ]]
        return $?
    fi
    return 0
}

# ═══════════════════════════════════════════════════════════════════════════════
# COLOUR PALETTE — Nature / Science / Cell coordinated
# ═══════════════════════════════════════════════════════════════════════════════
#
# Primary 10 (matches transcriptome pipeline):
#   #E64B35  Vermilion   #4DBBD5  Cerulean   #00A087  Jade
#   #3C5488  Indigo      #F39B7F  Peach      #8491B4  Slate
#   #91D1C2  Seafoam     #DC0000  Scarlet    #7E6148  Umber
#   #B09C85  Sand
#
# Extended 6 (accent / >10 groups):
#   #E18727  Tangerine   #0072B5  Ocean      #20854E  Forest
#   #BC3C29  Brick       #6F99AD  Storm      #FFDC91  Honey
#
# Gradient ramps:
#   Volcano-up   : #FFF5F0 → #FC9272 → #A50F15
#   Volcano-down : #F7FBFF → #9ECAE1 → #08519C
#   Heatmap      : rev(RdYlBu11)  blue-cold → yellow → red-hot
#   ML-tier      : #E64B35 (Top) / #3C5488 (Mid) / #4DBBD5 (Other)

# ═══════════════════════════════════════════════════════════════════════════════
# ① ION-MODE DETECTION
# ═══════════════════════════════════════════════════════════════════════════════

detect_ion_modes() {
    log_step "① Detecting ion modes from file prefixes  (mzML / wiff / wiff2)"

    local has_pos=0 has_neg=0

    for ext in mzML mzml wiff wiff2; do
        if compgen -G "$RAW_DIR/pos-*.${ext}" > /dev/null 2>&1; then has_pos=1; fi
        if compgen -G "$RAW_DIR/neg-*.${ext}" > /dev/null 2>&1; then has_neg=1; fi
    done

    DETECTED_MODES=()
    [[ "$has_pos" -eq 1 ]] && DETECTED_MODES+=("pos")
    [[ "$has_neg" -eq 1 ]] && DETECTED_MODES+=("neg")

    if [[ ${#DETECTED_MODES[@]} -eq 0 ]]; then
        log_error "No pos-*/neg-* files (mzML/wiff/wiff2) found in $RAW_DIR.
  Expected naming:
    pos-<Group>-<Rep>.mzML   (e.g. pos-A-1.mzML)
    neg-<Group>-<Rep>.mzML   (e.g. neg-A-1.mzML)
    pos-<Group>-<Rep>.wiff   /   neg-<Group>-<Rep>.wiff2"
    fi

    for mode in "${DETECTED_MODES[@]}"; do
        local label count
        [[ "$mode" == "pos" ]] && label="Positive (ESI+)" || label="Negative (ESI−)"
    count=0
    # 临时启用nullglob，使不匹配的通配符展开为空
    local old_nullglob=$(shopt -p nullglob 2>/dev/null)
    shopt -s nullglob
    for ext in mzML mzml wiff wiff2; do
        local files=("$RAW_DIR"/${mode}-*."$ext")
        count=$((count + ${#files[@]}))
    done
    # 恢复原来的nullglob设置
    eval "$old_nullglob" 2>/dev/null
    log_info "  $label : $count raw files detected"
    done
}

# ═══════════════════════════════════════════════════════════════════════════════
# SET PER-MODE DIRECTORY VARIABLES
# ═══════════════════════════════════════════════════════════════════════════════

set_mode_dirs() {
    local mode="$1"
    CURRENT_ION_MODE="$mode"
    [[ "$mode" == "pos" ]] && ION_MODE_LABEL="positive" || ION_MODE_LABEL="negative"
    [[ "$mode" == "pos" ]] && ION_TAG="ESI+"             || ION_TAG="ESI−"

    MZML_DIR="${BASE_MZML_DIR}/${mode}"
    OUTPUT_DIR="${BASE_OUTPUT_DIR}/${mode}"
    LOG_DIR="${BASE_LOG_DIR}/${mode}"
    TEMP_DIR="${BASE_TEMP_DIR}/${mode}"
    META_FILE="${BASE_TEMP_DIR}/${mode}/metab_samples_${mode}.txt"
}

# ═══════════════════════════════════════════════════════════════════════════════
# DISPLAY CONFIGURATION BANNER
# ═══════════════════════════════════════════════════════════════════════════════

display_config() {
cat << 'BANNER'

    ╔══════════════════════════════════════════════════════════════════════╗
    ║   FUNGAL  METABOLOMICS  ANALYSIS  PIPELINE   v4.0                  ║
    ║   Dual Ion-Mode · mzML-native · Nature / Science / Cell            ║
    ╚══════════════════════════════════════════════════════════════════════╝

BANNER
cat << EOF
    INPUT / OUTPUT
      Raw data dir             : $RAW_DIR
      Spectral databases       : $DB_DIR
      Detected ion modes       : ${DETECTED_MODES[*]}
      Naming (positive)        : pos-<Group>-<Rep>.mzML  (e.g. pos-A-1.mzML)
      Naming (negative)        : neg-<Group>-<Rep>.mzML  (e.g. neg-A-1.mzML)
      wiff/wiff2 → mzML        : auto-converted if msconvert / Docker available

    FEATURE DETECTION
      Mass error (ppm)         : $MASS_ERROR_PPM
      RT tolerance (min)       : $RT_TOLERANCE
      Noise threshold          : $NOISE_THRESHOLD
      Peak width range (s)     : ${MIN_PEAK_WIDTH}–${MAX_PEAK_WIDTH}

    STATISTICS
      FDR (BH) cutoff          : $PADJ_CUTOFF
      |log₂FC| cutoff          : $LOG2FC_CUTOFF
      VIP cutoff               : $VIP_CUTOFF
      ML feature count         : $ML_N_FEATURES

    Threads                    : $THREADS
    ──────────────────────────────────────────────────────────────────────

EOF
}

# ═══════════════════════════════════════════════════════════════════════════════
# DIRECTORY STRUCTURE
# ═══════════════════════════════════════════════════════════════════════════════

create_directories() {
    log_info "Creating directory tree for [$CURRENT_ION_MODE] …"
    mkdir -p \
        "$MZML_DIR" \
        "$DB_DIR" \
        "$OUTPUT_DIR"/{features,identification,normalised,statistics,data_diagnostics} \
        "$OUTPUT_DIR"/{pca,oplsda,differential,enrichment,sankey} \
        "$OUTPUT_DIR"/{machine_learning,publication_figures,integrated} \
        "$LOG_DIR"/{conversion,openms,identification,statistics,ml} \
        "$TEMP_DIR"
    log_info "Directory tree ready → $OUTPUT_DIR/"
}

# ═══════════════════════════════════════════════════════════════════════════════
# ② SAMPLE METADATA
# ═══════════════════════════════════════════════════════════════════════════════

generate_sample_metadata() {
    log_step "② Generating sample metadata  [$CURRENT_ION_MODE]"

    cat > "$TEMP_DIR/gen_meta.py" << 'PYEOF'
#!/usr/bin/env python3
"""
Build metab_samples_<mode>.txt from mzML (or wiff/wiff2) file names.
Naming: <mode>-<Group>-<Rep>.<ext>   e.g.  pos-A-1.mzML   neg-B-3.wiff2
The ion-mode prefix is stripped so downstream uses group-replicate IDs.
"""
import os, re, sys, glob
from collections import Counter

raw_dir   = os.environ.get("RAW_DIR",           "./metabolomics_raw")
mode      = os.environ.get("CURRENT_ION_MODE",  "pos")
meta_file = os.environ.get("META_FILE",         f"metab_samples_{mode}.txt")
mzml_dir  = os.environ.get("MZML_DIR",         f"./mzml/{mode}")

# Collect all relevant files for this mode (mzML preferred, then wiff)
all_files = []
for ext in ("mzML", "mzml", "wiff", "wiff2"):
    all_files += glob.glob(os.path.join(raw_dir, f"{mode}-*.{ext}"))
all_files = sorted(set(all_files))

if not all_files:
    print(f"ERROR: No {mode}-* files (mzML/wiff/wiff2) in {raw_dir}",
          file=sys.stderr)
    sys.exit(1)

samples = []
for fp in all_files:
    basename = os.path.basename(fp)
    # Strip all known extensions including .wiff2
    fn_base = re.sub(r'\.(mzML|mzml|wiff2|wiff)$', '', basename,
                     flags=re.IGNORECASE)
    # Strip mode prefix
    fn = re.sub(rf'^{re.escape(mode)}[_\-]', '', fn_base)

    m = re.match(r'^([A-Za-z]+)[_\-](\d+)$', fn)
    g  = m.group(1) if m else re.match(r'^([A-Za-z]+)', fn).group(1)
    rp = m.group(2) if m else "0"

    # Determine expected mzML path (after conversion if needed)
    ext = os.path.splitext(fp)[1].lower()
    if ext in (".mzml",):
        mzml_path = fp                       # already mzML in raw_dir
    else:
        mzml_path = os.path.join(mzml_dir, fn + ".mzML")  # will be converted

    samples.append(dict(group=g, replicate=rp, sample_id=fn,
                        raw_path=os.path.abspath(fp),
                        mzml_path=os.path.abspath(mzml_path),
                        raw_ext=ext.lstrip(".")))

samples.sort(key=lambda x: (x["group"], int(x["replicate"])))
os.makedirs(os.path.dirname(os.path.abspath(meta_file)), exist_ok=True)
with open(meta_file, "w") as f:
    f.write("group\treplicate\tsample_id\traw_path\tmzml_path\traw_ext\n")
    for s in samples:
        f.write(f"{s['group']}\t{s['replicate']}\t{s['sample_id']}\t"
                f"{s['raw_path']}\t{s['mzml_path']}\t{s['raw_ext']}\n")

gc = Counter(s["group"] for s in samples)
print(f"Ion mode      : {mode}")
print(f"Total samples : {len(samples)}")
for g, c in sorted(gc.items()):
    print(f"  Group {g}   : {c} replicates")
PYEOF

    RAW_DIR="$RAW_DIR" CURRENT_ION_MODE="$CURRENT_ION_MODE" \
    META_FILE="$META_FILE" MZML_DIR="$MZML_DIR" \
        python3 "$TEMP_DIR/gen_meta.py" \
        > "$LOG_DIR/conversion/gen_meta.log" 2>&1 \
        || log_error "Metadata generation failed [$CURRENT_ION_MODE]"
    [[ -s "$META_FILE" ]] || log_error "$META_FILE is empty"
    log_info "Metadata → $META_FILE"
}

# ═══════════════════════════════════════════════════════════════════════════════
# ③ wiff/wiff2 → mzML CONVERSION (skipped if files are already mzML)
# ═══════════════════════════════════════════════════════════════════════════════

convert_to_mzml() {
    log_step "③ wiff/wiff2 → mzML conversion  [$CURRENT_ION_MODE]"

    # Check if any raw files need conversion
    local need_convert
    need_convert=$(awk -F'\t' 'NR>1 && $6!="mzml" && $6!="mzML" {print $1}' \
                   "$META_FILE" | wc -l)

    if [[ "$need_convert" -eq 0 ]]; then
        log_info "All input files are already mzML — skipping conversion"
        return 0
    fi

    # Locate msconvert
    local msconvert_cmd=""
    if command -v msconvert &>/dev/null; then
        msconvert_cmd="msconvert"
    elif command -v docker &>/dev/null; then
        log_warn "msconvert not found; using Docker ProteoWizard container"
        msconvert_cmd="docker run --rm -v $(pwd):$(pwd) -w $(pwd) \
            chambm/pwiz-skyline-i-agree-to-the-vendor-licenses wine msconvert"
    else
        log_error "Install ProteoWizard (msconvert) or Docker for wiff/wiff2 conversion."
    fi

    local total
    total=$(awk -F'\t' 'NR>1 && $6!="mzml" && $6!="mzML" {print}' \
            "$META_FILE" | wc -l)
    local count=0

    awk -F'\t' 'NR>1 && $6!="mzml" && $6!="mzML" {print}' "$META_FILE" \
    | while IFS=$'\t' read -r group rep sid raw_path mzml_path raw_ext; do
        count=$((count + 1))
        if [[ -f "$mzml_path" ]]; then
            log_info "[$count/$total] $sid — already converted"
            continue
        fi
        log_info "[$count/$total] Converting $sid ($raw_ext) …"
        $msconvert_cmd "$raw_path" \
            --mzML \
            --filter "peakPicking vendor msLevel=1-2" \
            --filter "zeroSamples removeExtra" \
            -o "$MZML_DIR" \
            > "$LOG_DIR/conversion/${sid}.log" 2>&1 \
            || { log_warn "Conversion failed for $sid"; continue; }

        # Rename to stripped sample_id if msconvert used the original name
        local alt_out="$MZML_DIR/$(basename "${raw_path%.*}").mzML"
        [[ -f "$alt_out" && "$alt_out" != "$mzml_path" ]] && \
            mv "$alt_out" "$mzml_path"
    done

    local converted
    converted=$(find "$MZML_DIR" -name '*.mzML' 2>/dev/null | wc -l)
    log_info "Converted $converted / $need_convert  wiff → mzML  [$CURRENT_ION_MODE]"
}

# ═══════════════════════════════════════════════════════════════════════════════
# ④ FEATURE DETECTION & ALIGNMENT  (pyOpenMS / pymzml centroid)
# ═══════════════════════════════════════════════════════════════════════════════

run_feature_detection() {
    log_step "④ Feature detection & alignment  [$CURRENT_ION_MODE]"

    # ── External-table mode: skip in-script extraction, validate, copy in ──
    # Pick the right external path for the current ion mode.
    local ext_table=""
    if [[ "$CURRENT_ION_MODE" == "pos" && -n "$EXTERNAL_FEATURE_TABLE_POS" ]]; then
        ext_table="$EXTERNAL_FEATURE_TABLE_POS"
    elif [[ "$CURRENT_ION_MODE" == "neg" && -n "$EXTERNAL_FEATURE_TABLE_NEG" ]]; then
        ext_table="$EXTERNAL_FEATURE_TABLE_NEG"
    elif [[ -n "$EXTERNAL_FEATURE_TABLE" ]]; then
        ext_table="$EXTERNAL_FEATURE_TABLE"
    fi

    if [[ "$FEATURE_DETECTOR" == "external" || -n "$ext_table" ]]; then
        if [[ -z "$ext_table" ]]; then
            log_error "Feature detector is 'external' but no external feature table was supplied for ion mode [$CURRENT_ION_MODE].
  Provide one with:
      --external-features <path>
  or set EXTERNAL_FEATURE_TABLE_POS / EXTERNAL_FEATURE_TABLE_NEG."
        fi
        if [[ ! -f "$ext_table" ]]; then
            log_error "External feature table not found: $ext_table"
        fi
        log_info "Using external feature table: $ext_table"
        mkdir -p "$OUTPUT_DIR/features"
        cp -f "$ext_table" "$OUTPUT_DIR/features/feature_table_raw.csv"

        # Validate the external table against the sample sheet.
        OUTPUT_DIR="$OUTPUT_DIR" META_FILE="$META_FILE" \
        MIN_FEATURES="$MIN_FEATURES" \
            python3 - << 'PYEOF' > "$LOG_DIR/openms/feature_validate.log" 2>&1 || true
import os, sys
import pandas as pd

out_dir   = os.environ["OUTPUT_DIR"]
meta_file = os.environ["META_FILE"]
min_feat  = int(os.environ.get("MIN_FEATURES", "500"))

ft_path = os.path.join(out_dir, "features", "feature_table_raw.csv")
ft = pd.read_csv(ft_path)
meta = pd.read_csv(meta_file, sep="\t")

required = {"feature_id", "mz", "rt"}
missing_cols = required - set(ft.columns)
if missing_cols:
    print(f"VALIDATION_FAIL: missing required columns: {sorted(missing_cols)}")
    sys.exit(1)

sample_ids   = list(meta["sample_id"])
covered      = [s for s in sample_ids if s in ft.columns]
not_covered  = [s for s in sample_ids if s not in ft.columns]

print(f"External table: {len(ft)} features × {len(covered)} samples")
print(f"Samples covered : {len(covered)} / {len(sample_ids)}")
if not_covered:
    print(f"Samples missing : {not_covered}")

if len(ft) < min_feat:
    print(f"VALIDATION_FAIL: feature count {len(ft)} < MIN_FEATURES={min_feat}")
    sys.exit(1)
if not covered:
    print("VALIDATION_FAIL: no sample_id columns from metadata appear in the external table")
    sys.exit(1)
print("VALIDATION_OK")
PYEOF
        local val_rc=$?
        cat "$LOG_DIR/openms/feature_validate.log"
        if [[ "$val_rc" -ne 0 ]] || ! grep -q "VALIDATION_OK" "$LOG_DIR/openms/feature_validate.log"; then
            log_error "External feature table failed validation. See $LOG_DIR/openms/feature_validate.log
  The table must include columns: feature_id, mz, rt, and one column per sample_id
  listed in $META_FILE. Feature count must be ≥ MIN_FEATURES (=$MIN_FEATURES)."
        fi
        log_info "External feature table accepted [$CURRENT_ION_MODE]"
        return 0
    fi

    # ── In-script extraction (pyOpenMS / pymzml) ──
    cat > "$TEMP_DIR/feature_detection.py" << 'PYEOF'
#!/usr/bin/env python3
"""
Feature detection.
  Priority (auto): pyOpenMS → pymzml centroid.
  Hard fail if neither yields enough features, unless ALLOW_SYNTHETIC=1.
Outputs:
  features/feature_table_raw.csv
    columns: feature_id | mz | rt | <sample_id...>
"""
import os, sys, glob, warnings
import numpy as np
import pandas as pd
warnings.filterwarnings("ignore")

# ── Environment ─────────────────────────────────────────────────────────────
meta_file        = os.environ.get("META_FILE",         "metab_samples.txt")
out_dir          = os.environ.get("OUTPUT_DIR",        "./metab_results")
noise_thr        = float(os.environ.get("NOISE_THRESHOLD", "1000"))
ppm              = float(os.environ.get("MASS_ERROR_PPM", "10"))
rt_tol           = float(os.environ.get("RT_TOLERANCE",   "0.2"))
detector_choice  = os.environ.get("FEATURE_DETECTOR",     "auto").lower()
min_features     = int(os.environ.get("MIN_FEATURES",     "500"))
allow_synthetic  = os.environ.get("ALLOW_SYNTHETIC", "0") in ("1","yes","true","on")

meta       = pd.read_csv(meta_file, sep="\t")
sample_ids = list(meta["sample_id"])

# Resolve mzML paths: prefer column mzml_path, fallback to raw_path for .mzML
def resolve_mzml(row):
    mp = str(row.get("mzml_path",""))
    if mp and os.path.isfile(mp):
        return mp
    rp = str(row.get("raw_path",""))
    if rp.lower().endswith(".mzml") and os.path.isfile(rp):
        return rp
    return None

mzml_map = {}
for _, row in meta.iterrows():
    p = resolve_mzml(row)
    if p:
        mzml_map[row["sample_id"]] = p

print(f"Found {len(mzml_map)} / {len(sample_ids)} mzML files")
print(f"Detector choice  : {detector_choice}")
print(f"Min features gate: {min_features}")
print(f"Allow synthetic  : {allow_synthetic}")

if not mzml_map:
    print("ERROR: no mzML files resolved from metadata. Cannot run feature extraction.")
    sys.exit(2)

all_features = {}   # fid → {sample_id: intensity, mz, rt}
strategy_used = None
strategy_errors = []

def try_pyopenms():
    """Returns dict of features or raises."""
    import pyopenms as oms
    local = {}
    for i, (sid, fp) in enumerate(mzml_map.items(), 1):
        print(f"  [{i}/{len(mzml_map)}] {sid} (pyOpenMS)")
        try:
            exp = oms.MSExperiment()
            oms.MzMLFile().load(fp, exp)
            pp = oms.PeakPickerHiRes()
            pp_p = pp.getDefaults()
            pp_p.setValue("signal_to_noise", 3.0)
            pp.setParameters(pp_p)
            exp_pk = oms.MSExperiment()
            pp.pickExperiment(exp, exp_pk)
            ff   = oms.FeatureFinder()
            algo = "centroided"
            features = oms.FeatureMap()
            seeds    = oms.FeatureMap()
            params   = ff.getParameters(algo)
            params.setValue("mass_trace:mass_error_ppm", ppm)
            params.setValue("isotopic_pattern:charge_low", 1)
            params.setValue("isotopic_pattern:charge_high", 3)
            ff.run(algo, exp_pk, features, params, seeds)
            for feat in features:
                if feat.getIntensity() < noise_thr:
                    continue
                mz  = round(feat.getMZ(), 4)
                rt  = round(feat.getRT() / 60.0, 3)
                fid = f"mz{mz}_rt{rt}"
                if fid not in local:
                    local[fid] = {"mz": mz, "rt": rt}
                local[fid][sid] = feat.getIntensity()
        except Exception as exc:
            strategy_errors.append(f"pyOpenMS/{sid}: {exc}")
            print(f"    Warning: {sid}: {exc}")
    return local

def try_pymzml():
    import pymzml
    local = {}
    for i, (sid, fp) in enumerate(mzml_map.items(), 1):
        print(f"  [{i}/{len(mzml_map)}] {sid} (pymzml)")
        try:
            run = pymzml.run.Reader(fp, MS_precisions={1: 5e-6, 2: 20e-6})
            for spec in run:
                if spec.ms_level != 1:
                    continue
                rt_min = spec.scan_time_in_minutes()
                for mz, intensity in zip(spec.mz, spec.i):
                    if intensity < noise_thr:
                        continue
                    mz  = round(float(mz),  4)
                    rt  = round(float(rt_min), 3)
                    fid = f"mz{mz}_rt{rt}"
                    if fid not in local:
                        local[fid] = {"mz": mz, "rt": rt}
                    local[fid][sid] = max(local[fid].get(sid, 0), float(intensity))
        except Exception as exc:
            strategy_errors.append(f"pymzml/{sid}: {exc}")
            print(f"    Warning: {sid}: {exc}")
    return local

# ── Run the chosen strategy ──────────────────────────────────────────────────
def run_strategy(name):
    global strategy_used
    try:
        if name == "pyopenms":
            result = try_pyopenms()
        elif name == "pymzml":
            result = try_pymzml()
        else:
            return None
    except ImportError as ie:
        print(f"{name} not available: {ie}")
        return None
    except Exception as exc:
        print(f"{name} fatal error: {exc}")
        return None
    if result:
        strategy_used = name
    return result

if detector_choice == "auto":
    result = run_strategy("pyopenms")
    if not result or len(result) < min_features:
        if result:
            print(f"pyOpenMS extracted only {len(result)} features (< {min_features}); trying pymzml")
        result2 = run_strategy("pymzml")
        # Keep whichever produced more.
        if result2 and (not result or len(result2) > len(result)):
            result = result2
    all_features = result or {}
elif detector_choice == "pyopenms":
    all_features = run_strategy("pyopenms") or {}
elif detector_choice == "pymzml":
    all_features = run_strategy("pymzml") or {}
else:
    print(f"ERROR: unsupported detector_choice='{detector_choice}'")
    sys.exit(2)

# ── Synthetic fallback (off by default) ─────────────────────────────────────
if not all_features and allow_synthetic:
    print("WARNING: extraction produced 0 features. ALLOW_SYNTHETIC=1 → emitting"
          " synthetic test table. This is for development only and MUST NOT be"
          " used for any scientific interpretation.")
    rng = np.random.default_rng(42)
    for j in range(500):
        mz  = round(rng.uniform(100, 900), 4)
        rt  = round(rng.uniform(0.5, 25.0), 3)
        fid = f"mz{mz}_rt{rt}"
        all_features[fid] = {"mz": mz, "rt": rt}
        for sid in sample_ids:
            all_features[fid][sid] = rng.exponential(5000) * (
                1 + 0.3 * rng.standard_normal())
    strategy_used = "synthetic"

# ── Assemble & align ─────────────────────────────────────────────────────────
rows = []
for fid, vals in all_features.items():
    row = {"feature_id": fid, "mz": vals["mz"], "rt": vals["rt"]}
    for sid in sample_ids:
        row[sid] = vals.get(sid, 0.0)
    rows.append(row)

ft = pd.DataFrame(rows).fillna(0)
if not ft.empty:
    ft = ft.sort_values(["mz","rt"]).reset_index(drop=True)

def merge_close(df, ppm_tol, rt_tol_min):
    keep = []
    used = set()
    for i, r in df.iterrows():
        if i in used: continue
        cluster = [i]
        for j, r2 in df.iterrows():
            if j <= i or j in used: continue
            dppm = abs(r["mz"] - r2["mz"]) / max(r["mz"], 1e-9) * 1e6
            drt  = abs(r["rt"] - r2["rt"])
            if dppm <= ppm_tol and drt <= rt_tol_min:
                cluster.append(j)
        rep = df.loc[cluster]
        merged = {"feature_id": rep.iloc[0]["feature_id"],
                  "mz": rep["mz"].mean(), "rt": rep["rt"].mean()}
        sample_cols = [c for c in df.columns
                       if c not in ("feature_id","mz","rt")]
        for sc in sample_cols:
            merged[sc] = rep[sc].max()
        keep.append(merged)
        used.update(cluster)
    return pd.DataFrame(keep)

print(f"Before alignment : {len(ft)} features")
if len(ft) > 5000:
    ft = merge_close(ft.head(5000), ppm_tol=ppm, rt_tol_min=rt_tol)
else:
    ft = merge_close(ft, ppm_tol=ppm, rt_tol_min=rt_tol)
print(f"After alignment  : {len(ft)} features")
print(f"Strategy used    : {strategy_used}")

# ── Hard gate: refuse to write a misleadingly small table ────────────────────
if len(ft) < min_features and not allow_synthetic:
    print("")
    print("=" * 78)
    print("FEATURE EXTRACTION FAILED")
    print(f"  Extracted feature count: {len(ft)}")
    print(f"  Required minimum (MIN_FEATURES): {min_features}")
    print(f"  Strategy attempted: {strategy_used or 'none successful'}")
    if strategy_errors:
        print("  Per-sample errors (last 10):")
        for e in strategy_errors[-10:]:
            print(f"    - {e}")
    print("")
    print("  This is almost certainly an extraction problem, not a real result.")
    print("  Untargeted LC-MS metabolomics typically yields thousands to tens")
    print("  of thousands of features.")
    print("")
    print("  Suggested remediation:")
    print("    Use a production-grade tool to generate a feature table, then")
    print("    re-run the pipeline pointing to it:")
    print("")
    print("      • MS-DIAL                 (GUI, http://prime.psc.riken.jp/)")
    print("      • MZmine 3 / 4            (GUI/CLI, https://mzmine.github.io/)")
    print("      • OpenMS FeatureFinderCentroided / FeatureFinderMetabo")
    print("")
    print("    Export a CSV with columns:")
    print("      feature_id, mz, rt, <one column per sample_id>")
    print("    Then re-run:")
    print("      bash fungal_metabolomics_pipeline_v4_1.sh \\")
    print("           --feature-detector external \\")
    print("           --external-features ./your_feature_table.csv \\")
    print("           --from-step features")
    print("=" * 78)
    sys.exit(3)

out_path = os.path.join(out_dir, "features", "feature_table_raw.csv")
ft.to_csv(out_path, index=False)
print(f"Saved → {out_path}")
PYEOF

    META_FILE="$META_FILE" OUTPUT_DIR="$OUTPUT_DIR" \
    NOISE_THRESHOLD="$NOISE_THRESHOLD" MASS_ERROR_PPM="$MASS_ERROR_PPM" \
    RT_TOLERANCE="$RT_TOLERANCE" FEATURE_DETECTOR="$FEATURE_DETECTOR" \
    MIN_FEATURES="$MIN_FEATURES" ALLOW_SYNTHETIC="$ALLOW_SYNTHETIC" \
        python3 "$TEMP_DIR/feature_detection.py" \
        > "$LOG_DIR/openms/feature.log" 2>&1
    local rc=$?
    if [[ $rc -ne 0 ]]; then
        # Surface the python output before halting so the user sees the
        # actionable guidance from the script.
        echo ""
        cat "$LOG_DIR/openms/feature.log" >&2
        echo ""
        log_error "Feature detection failed for ion mode [$CURRENT_ION_MODE] (exit $rc).
  See full log: $LOG_DIR/openms/feature.log
  Re-run with --feature-detector external --external-features <path>
  --from-step features  once you have a feature table from MS-DIAL / MZmine /
  OpenMS FeatureFinderCentroided."
    fi
    log_info "Feature detection done [$CURRENT_ION_MODE]"
}

# ═══════════════════════════════════════════════════════════════════════════════
# ⑤ METABOLITE IDENTIFICATION  (GNPS · MassBank · HMDB · LipidBlast · custom)
# ═══════════════════════════════════════════════════════════════════════════════

run_metabolite_identification() {
    log_step "⑤ Metabolite identification  [$CURRENT_ION_MODE]"

    cat > "$TEMP_DIR/identification.py" << 'PYEOF'
#!/usr/bin/env python3
"""
Multi-DB metabolite identification via exact-mass matching.
DBs searched (in priority order):
  1. GNPS (.mgf)      2. MassBank (.msp)     3. HMDB (.msp)
  4. LipidBlast (.msp)  5. custom/*.mgf/*.msp
"""
import os, re, sys, glob
import numpy as np
import pandas as pd

out_dir   = os.environ.get("OUTPUT_DIR",       "./metab_results")
db_dir    = os.environ.get("DB_DIR",            "./spectral_databases")
ppm       = float(os.environ.get("MASS_ERROR_PPM", "10"))
ion_mode  = os.environ.get("ION_MODE_LABEL",   "positive")

ft = pd.read_csv(os.path.join(out_dir, "features", "feature_table_raw.csv"))
print(f"Features to annotate: {len(ft)}  [ion_mode={ion_mode}]")

# ── Database parsers ─────────────────────────────────────────────────────────
def parse_mgf(path):
    entries, cur = [], {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if line.upper() == "BEGIN IONS":
                cur = {}
            elif line.upper() == "END IONS":
                if cur: entries.append(cur)
            elif "=" in line:
                k, _, v = line.partition("=")
                cur[k.strip().upper()] = v.strip()
    return entries

def parse_msp(path):
    entries, cur, in_peaks = [], {}, False
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                if cur: entries.append(cur)
                cur, in_peaks = {}, False
            elif in_peaks:
                pass   # skip fragment peaks
            elif line.upper().startswith("NUM PEAKS"):
                in_peaks = True
            elif ":" in line:
                k, _, v = line.partition(":")
                cur[k.strip().upper()] = v.strip()
    if cur: entries.append(cur)
    return entries

# ── Load all DB files ────────────────────────────────────────────────────────
DB_NAMES = {
    "GNPS":      "gnps*.mgf",
    "MassBank":  "massbank*.msp",
    "HMDB":      "hmdb*.msp",
    "LipidBlast":"lipidblast*.msp",
}

db_entries = []
# Priority DBs
for db_name, pattern in DB_NAMES.items():
    for dbf in glob.glob(os.path.join(db_dir, pattern)):
        try:
            if dbf.endswith(".mgf"):
                raw = parse_mgf(dbf)
                for e in raw:
                    try:
                        pm = e.get("PEPMASS", "0").split()[0]
                        mz = float(pm)
                    except Exception:
                        continue
                    db_entries.append(dict(
                        name     = e.get("NAME", e.get("TITLE","Unknown")),
                        mz       = mz,
                        formula  = e.get("FORMULA",""),
                        inchikey = e.get("INCHIKEY",""),
                        ion_mode = e.get("IONMODE","").lower(),
                        source   = db_name))
            else:
                raw = parse_msp(dbf)
                for e in raw:
                    try:
                        pm = e.get("PRECURSORMZ", e.get("PRECURSOR_MZ",
                              e.get("MW","0")))
                        mz = float(pm)
                    except Exception:
                        continue
                    db_entries.append(dict(
                        name     = e.get("NAME","Unknown"),
                        mz       = mz,
                        formula  = e.get("FORMULA",""),
                        inchikey = e.get("INCHIKEY",""),
                        ion_mode = e.get("ION_MODE",
                                   e.get("IONMODE","")).lower(),
                        source   = db_name))
        except Exception as exc:
            print(f"  Warning: parse error in {db_name} ({dbf}): {exc}")

# Custom DBs
for dbf in glob.glob(os.path.join(db_dir, "*.mgf")) + \
           glob.glob(os.path.join(db_dir, "*.msp")):
    if any(dbf.endswith(p.lstrip("*")) for p in DB_NAMES.values()):
        continue
    try:
        raw = parse_mgf(dbf) if dbf.endswith(".mgf") else parse_msp(dbf)
        for e in raw:
            pm = e.get("PEPMASS", e.get("PRECURSORMZ",
                 e.get("MW","0"))).split()[0]
            try:
                mz = float(pm)
            except Exception:
                continue
            db_entries.append(dict(
                name=e.get("NAME",e.get("TITLE","Unknown")),
                mz=mz, formula=e.get("FORMULA",""),
                inchikey=e.get("INCHIKEY",""),
                ion_mode=e.get("IONMODE","").lower(),
                source="Custom"))
    except Exception:
        pass

mode_kw = "positive" if ion_mode == "positive" else "negative"
db_filtered = [e for e in db_entries
               if not e["ion_mode"] or e["ion_mode"] == mode_kw]
print(f"DB entries after mode filter: {len(db_filtered)} / {len(db_entries)}")

# ── Fungal metabolite class taxonomy ────────────────────────────────────────
FUNGAL_CLASSES = {
    "Polyketide":           ["polyketide","aflatoxin","ochratoxin","lovastatin",
                             "citrinin","patulin","zearalenone","fumonisin",
                             "alternariol","deoxynivalenol","nivalenol"],
    "Terpenoid":            ["terpenoid","terpene","sesquiterpene","diterpene",
                             "sterol","ergosterol","trichothecene","gibberellin",
                             "carotenoid","lanosterol","squalene"],
    "Nonribosomal peptide": ["nonribosomal","cyclosporin","gliotoxin",
                              "siderophore","echinocandin","peptaibol",
                              "beauvericin","enniatin"],
    "Alkaloid":             ["alkaloid","ergot","indole","psilocybin",
                             "lysergic","chaetoglobosin","cytochalasin",
                             "stachybotrysin"],
    "Amino acid":           ["glycine","alanine","serine","threonine","valine",
                             "leucine","isoleucine","proline","phenylalanine",
                             "tyrosine","tryptophan","histidine","lysine",
                             "arginine","glutamate","glutamine","cysteine",
                             "methionine","aspartate","asparagine"],
    "Lipid":                ["lipid","fatty acid","phospholipid","sphingolipid",
                             "ceramide","phosphatidyl","glycerolipid",
                             "diacylglycerol","triacylglycerol","lysophospho"],
    "Carbohydrate":         ["glucose","fructose","trehalose","mannitol",
                             "arabitol","glycerol","chitin","glucan","sugar",
                             "galactose","maltose","sucrose"],
    "Nucleotide":           ["adenine","guanine","cytosine","uracil","purine",
                             "pyrimidine","adenosine","nucleotide","inosine"],
    "TCA / Energy":         ["citrate","succinate","fumarate","malate",
                             "oxaloacetate","pyruvate","lactate","acetyl-coa",
                             "nad","fad","atp","isocitrate","alpha-ketoglutarate"],
    "Phenylpropanoid":      ["phenylpropanoid","flavonoid","coumarin","lignin",
                             "phenol","stilbene","resveratrol","quercetin"],
    "Vitamin / Cofactor":   ["vitamin","riboflavin","niacin","folate","biotin",
                             "thiamine","pantothenate","coenzyme","pyridoxal"],
    "Organic acid":         ["organic acid","oxalate","benzoate","acetate",
                             "propionate","butyrate","gluconate","glucuronate",
                             "formate","malonate"],
    "Indole derivative":    ["indole","tryptamine","serotonin","melatonin",
                             "harman","gramine"],
    "Sterol":               ["sterol","ergosterol","cholesterol","lanosterol",
                             "zymosterol","brassicasterol"],
}

def classify(name):
    nl = name.lower()
    hits = [cls for cls, kws in FUNGAL_CLASSES.items()
            if any(kw in nl for kw in kws)]
    return hits if hits else ["Unclassified"]

# ── Match features to DB entries ─────────────────────────────────────────────
annotations = []
for _, row in ft.iterrows():
    best = None
    for entry in db_filtered:
        dppm = abs(row["mz"] - entry["mz"]) / max(entry["mz"], 1e-9) * 1e6
        if dppm <= ppm:
            if best is None or dppm < best["ppm_error"]:
                best = {**entry, "ppm_error": round(dppm, 3)}
    name = best["name"] if best else ""
    cls  = classify(name) if name else ["Unclassified"]
    level = 2 if (best and best.get("inchikey")) else \
            3 if best else 4
    annotations.append(dict(
        feature_id          = row["feature_id"],
        mz                  = row["mz"],
        rt                  = row["rt"],
        matched_name        = name,
        matched_formula     = best["formula"]  if best else "",
        matched_db          = best["source"]   if best else "",
        ppm_error           = best["ppm_error"] if best else np.nan,
        identification_level= level,
        metabolite_class    = ";".join(cls),
        pathways            = str(cls),
        ion_mode            = ion_mode
    ))

ann_df = pd.DataFrame(annotations)
ann_df.to_csv(
    os.path.join(out_dir, "identification", "metabolite_annotations.csv"),
    index=False)

# Merge into annotated feature table
meta_cols = ["feature_id","matched_name","matched_formula","matched_db",
             "identification_level","metabolite_class","pathways","ion_mode"]
ft_ann = ft.merge(ann_df[meta_cols], on="feature_id", how="left")
ft_ann.to_csv(
    os.path.join(out_dir, "features", "feature_table_annotated.csv"),
    index=False)

n_id = (ann_df["identification_level"] <= 3).sum()
print(f"Annotated: {n_id} / {len(ann_df)} features (level ≤3)  [{ion_mode}]")
PYEOF

    OUTPUT_DIR="$OUTPUT_DIR" DB_DIR="$DB_DIR" \
    MASS_ERROR_PPM="$MASS_ERROR_PPM" ION_MODE_LABEL="$ION_MODE_LABEL" \
        python3 "$TEMP_DIR/identification.py" \
        > "$LOG_DIR/identification/id.log" 2>&1
    [[ $? -eq 0 ]] && log_info "Identification done [$CURRENT_ION_MODE]" \
                   || log_warn "Identification issues [$CURRENT_ION_MODE]"
}

# ═══════════════════════════════════════════════════════════════════════════════
# ⑥ NORMALISATION  (5 methods)
# ═══════════════════════════════════════════════════════════════════════════════

run_normalisation() {
    log_step "⑥ Normalisation  [$CURRENT_ION_MODE]  (TIC · median · PQN · log₂-PQN · Pareto)"

    cat > "$TEMP_DIR/normalise.py" << 'PYEOF'
#!/usr/bin/env python3
import os
import numpy as np
import pandas as pd

out_dir   = os.environ.get("OUTPUT_DIR", "./metab_results")
meta_file = os.environ.get("META_FILE",  "metab_samples.txt")

ft   = pd.read_csv(os.path.join(out_dir, "features",
                                 "feature_table_annotated.csv"))
meta = pd.read_csv(meta_file, sep="\t")

sample_cols = [c for c in meta["sample_id"] if c in ft.columns]
info_cols   = [c for c in ft.columns if c not in sample_cols]

data = ft[sample_cols].copy().replace(0, np.nan)
# Half-minimum imputation for zeros
hm   = data.min().min() / 2.0
data = data.fillna(hm)

# 1) TIC normalisation
tic      = data.sum(axis=0)
tic_norm = data.div(tic, axis=1) * tic.median()

# 2) Median normalisation
med      = data.median(axis=0)
med_norm = data.div(med, axis=1) * med.median()

# 3) PQN (Probabilistic Quotient Normalisation)
ref      = data.median(axis=1)
pqn_fac  = data.div(ref, axis=0).median(axis=0)
pqn_norm = data.div(pqn_fac, axis=1)

# 4) log₂-PQN  (recommended default for downstream)
log2_pqn = np.log2(pqn_norm + 1)

# 5) Pareto scaling of log₂-PQN
means  = log2_pqn.mean(axis=1)
sds    = log2_pqn.std(axis=1).replace(0, 1)
pareto = log2_pqn.sub(means, axis=0).div(np.sqrt(sds), axis=0)

norm_dir = os.path.join(out_dir, "normalised")
for tag, d in [("TIC",         tic_norm),
               ("median",       med_norm),
               ("PQN",          pqn_norm),
               ("log2_PQN",     log2_pqn),
               ("pareto_scaled",pareto)]:
    out = pd.concat([ft[info_cols].reset_index(drop=True),
                     d.reset_index(drop=True)], axis=1)
    out.to_csv(os.path.join(norm_dir, f"feature_table_{tag}.csv"), index=False)
    print(f"  Saved: {tag}")

print("Default downstream: log2_PQN")
PYEOF

    OUTPUT_DIR="$OUTPUT_DIR" META_FILE="$META_FILE" \
        python3 "$TEMP_DIR/normalise.py" \
        > "$LOG_DIR/statistics/normalise.log" 2>&1
    [[ $? -eq 0 ]] && log_info "Normalisation done [$CURRENT_ION_MODE]" \
                   || log_warn "Normalisation issues [$CURRENT_ION_MODE]"
}

# ═══════════════════════════════════════════════════════════════════════════════
# ⑥b DATA DIAGNOSTICS  (early QC of the normalised matrix)
# ═══════════════════════════════════════════════════════════════════════════════

run_data_diagnostics() {
    log_step "⑥b Data diagnostics  [$CURRENT_ION_MODE]"

    mkdir -p "$OUTPUT_DIR/data_diagnostics"

    cat > "$TEMP_DIR/data_diagnostics.py" << 'PYEOF'
#!/usr/bin/env python3
"""
Post-normalisation diagnostic report.
Reads feature_table_log2_PQN.csv and writes a one-page summary covering:
  • feature count, sample count
  • per-column missing / zero / non-finite fractions
  • per-feature variance distribution (quartiles)
  • constant-column count (these would break prcomp with scale.=TRUE)
Fails the pipeline early if the matrix is structurally unusable for PCA/OPLS-DA.
"""
import os, sys, json
import numpy as np
import pandas as pd

out_dir   = os.environ["OUTPUT_DIR"]
meta_file = os.environ["META_FILE"]
min_feat  = int(os.environ.get("MIN_FEATURES_POST_NORM", "50"))

ft   = pd.read_csv(os.path.join(out_dir, "normalised",
                                 "feature_table_log2_PQN.csv"))
meta = pd.read_csv(meta_file, sep="\t")
sample_cols = [c for c in meta["sample_id"] if c in ft.columns]

data = ft[sample_cols].apply(pd.to_numeric, errors="coerce")
n_feat, n_samp = data.shape

# Per-feature stats (rows = features)
row_var      = data.var(axis=1, skipna=True)
constant_msk = (row_var.fillna(0) == 0)
nan_frac     = data.isna().sum().sum() / max(n_feat * n_samp, 1)
zero_frac    = (data == 0).sum().sum() / max(n_feat * n_samp, 1)
inf_count    = int(np.isinf(data.to_numpy(dtype=float)).sum())

report = {
    "n_features"            : int(n_feat),
    "n_samples"             : int(n_samp),
    "constant_features"     : int(constant_msk.sum()),
    "variance_q25"          : float(np.nanquantile(row_var, 0.25)) if n_feat else 0.0,
    "variance_median"       : float(np.nanquantile(row_var, 0.50)) if n_feat else 0.0,
    "variance_q75"          : float(np.nanquantile(row_var, 0.75)) if n_feat else 0.0,
    "missing_fraction"      : round(float(nan_frac),  6),
    "zero_fraction"         : round(float(zero_frac), 6),
    "non_finite_cells"      : inf_count,
    "min_features_required" : min_feat,
}

out_json = os.path.join(out_dir, "data_diagnostics", "diagnostics.json")
out_txt  = os.path.join(out_dir, "data_diagnostics", "diagnostics.txt")
with open(out_json, "w") as f:
    json.dump(report, f, indent=2)

lines = [
    "─── Post-normalisation data diagnostics ───",
    f"Feature count           : {report['n_features']}",
    f"Sample count            : {report['n_samples']}",
    f"Constant features       : {report['constant_features']}  "
        f"({100.0*report['constant_features']/max(n_feat,1):.1f}%)",
    f"Variance Q25 / med / Q75: {report['variance_q25']:.4g} / "
        f"{report['variance_median']:.4g} / {report['variance_q75']:.4g}",
    f"Missing fraction        : {report['missing_fraction']*100:.2f}%",
    f"Zero fraction           : {report['zero_fraction']*100:.2f}%",
    f"Non-finite cells        : {report['non_finite_cells']}",
]
with open(out_txt, "w") as f:
    f.write("\n".join(lines) + "\n")
for ln in lines:
    print(ln)

# Hard checks that would otherwise blow up downstream
non_constant = int((~constant_msk).sum())
if non_constant < min_feat:
    print("")
    print(f"ERROR: only {non_constant} non-constant features remain in the "
          f"normalised matrix (< MIN_FEATURES_POST_NORM={min_feat}).")
    print("       PCA / OPLS-DA cannot be performed on this matrix.")
    print("       Re-check feature extraction and normalisation upstream.")
    sys.exit(4)
if n_samp < 3:
    print(f"ERROR: only {n_samp} sample columns match the metadata. "
          "Need at least 3 for meaningful multivariate analysis.")
    sys.exit(4)
PYEOF

    OUTPUT_DIR="$OUTPUT_DIR" META_FILE="$META_FILE" \
    MIN_FEATURES_POST_NORM="${MIN_FEATURES_POST_NORM:-50}" \
        python3 "$TEMP_DIR/data_diagnostics.py" \
        > "$LOG_DIR/statistics/diagnostics.log" 2>&1
    local rc=$?
    if [[ $rc -ne 0 ]]; then
        echo ""
        cat "$LOG_DIR/statistics/diagnostics.log" >&2
        log_error "Data diagnostics rejected the normalised matrix for [$CURRENT_ION_MODE].
  See: $LOG_DIR/statistics/diagnostics.log
       $OUTPUT_DIR/data_diagnostics/diagnostics.txt"
    fi
    log_info "Data diagnostics passed [$CURRENT_ION_MODE]"
}

# ═══════════════════════════════════════════════════════════════════════════════
# ⑦ PCA  (2-D score · scree · loadings biplot · 3-D plot)
# ═══════════════════════════════════════════════════════════════════════════════

run_pca_analysis() {
    log_step "⑦ PCA analysis  [$CURRENT_ION_MODE]  (2-D · scree · loadings · 3-D)"

    cat > "$TEMP_DIR/pca_analysis.R" << 'REOF'
# ══════════════════════════════════════════════════════════════════════════════
# PCA — Fungal Metabolomics   (Nature / Science / Cell quality)
# ══════════════════════════════════════════════════════════════════════════════
# Surface warnings as they happen (was hidden as "There were 50+ warnings" in v4.0)
options(warn = 1)
suppressPackageStartupMessages({
    library(ggplot2); library(dplyr); library(ggrepel)
    library(RColorBrewer); library(scales); library(grid); library(cowplot)
})

# ── Palette ──────────────────────────────────────────────────────────────────
pal <- c("#006D77","#83C5BE","#EDF6F9","#FFDDD2","#E29578",
         "#264653","#2A9D8F","#E9C46A","#F4A261","#E76F51",
         "#287271","#489FB5","#82C0CC","#BCD4E6","#A7C4C2","#D4A373")

# ── Publication theme ─────────────────────────────────────────────────────────
theme_nature <- function(base_size = 11) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      text              = element_text(colour = "grey15"),
      plot.title        = element_text(size = rel(1.25), face = "bold",
                                       hjust = 0.5, margin = margin(b = 8)),
      plot.subtitle     = element_text(size = rel(0.85), hjust = 0.5,
                                       colour = "grey40", margin = margin(b = 10)),
      axis.title        = element_text(size = rel(1.0), face = "bold"),
      axis.text         = element_text(size = rel(0.85), colour = "grey30"),
      axis.line         = element_line(linewidth = 0.45, colour = "grey30"),
      axis.ticks        = element_line(linewidth = 0.35, colour = "grey30"),
      legend.title      = element_text(size = rel(0.9), face = "bold"),
      legend.text       = element_text(size = rel(0.8)),
      legend.background = element_rect(fill = alpha("white", 0.85), colour = NA),
      legend.key        = element_rect(fill = NA),
      panel.grid.major  = element_line(colour = "grey93", linewidth = 0.25),
      panel.grid.minor  = element_blank(),
      plot.margin       = margin(12, 12, 8, 8)
    )
}

# ── Data ─────────────────────────────────────────────────────────────────────
out_dir   <- Sys.getenv("OUTPUT_DIR",      "metab_results")
meta_file <- Sys.getenv("META_FILE",       "metab_samples.txt")
ion_label <- Sys.getenv("ION_MODE_LABEL",  "positive")
ion_tag   <- ifelse(ion_label == "positive", "ESI+", "ESI\u2212")
min_pca_feat <- as.integer(Sys.getenv("MIN_FEATURES_POST_NORM", "50"))

meta <- read.delim(meta_file, stringsAsFactors = FALSE)
ft   <- read.csv(file.path(out_dir, "normalised",
                            "feature_table_log2_PQN.csv"),
                  stringsAsFactors = FALSE)

sample_cols <- meta$sample_id[meta$sample_id %in% colnames(ft)]
if (length(sample_cols) < 3) {
  stop(sprintf("PCA: only %d sample columns match metadata in feature_table_log2_PQN.csv. ",
               length(sample_cols)),
       "Need >= 3. Check upstream feature extraction and sample sheet.")
}

mat <- t(ft[, sample_cols])
mat[!is.finite(mat)] <- 0

# Drop constant columns (would trigger 'cannot rescale a constant/zero column' in prcomp)
col_var      <- apply(mat, 2, var, na.rm = TRUE)
const_idx    <- which(!is.finite(col_var) | col_var == 0)
if (length(const_idx) > 0) {
  message(sprintf("PCA: dropping %d constant / zero-variance feature columns "
                  "(out of %d).", length(const_idx), ncol(mat)))
  mat <- mat[, -const_idx, drop = FALSE]
}

if (ncol(mat) < min_pca_feat) {
  stop(sprintf(
    "PCA: only %d non-constant features remain after filtering (< %d). ",
    ncol(mat), min_pca_feat),
    "This matrix is not viable for PCA. Likely cause: upstream feature ",
    "extraction produced too few real signals. Re-check the feature ",
    "detection step or supply an external feature table via ",
    "--feature-detector external --external-features <path>.")
}

# Diagnostic summary written alongside results for audit trail
diag_dir <- file.path(out_dir, "pca")
dir.create(diag_dir, showWarnings = FALSE, recursive = TRUE)
writeLines(
  c("─── PCA input matrix diagnostics ───",
    sprintf("Samples (rows)             : %d",  nrow(mat)),
    sprintf("Features (cols, post-filter): %d", ncol(mat)),
    sprintf("Constant features dropped  : %d",  length(const_idx)),
    sprintf("Variance Q25 / med / Q75   : %.4g / %.4g / %.4g",
            quantile(col_var, 0.25, na.rm = TRUE),
            quantile(col_var, 0.50, na.rm = TRUE),
            quantile(col_var, 0.75, na.rm = TRUE))),
  con = file.path(diag_dir, "pca_input_diagnostics.txt"))

pca <- tryCatch(
  prcomp(mat, center = TRUE, scale. = TRUE),
  error = function(e) {
    stop("prcomp failed: ", conditionMessage(e),
         "\n  Even after filtering constant columns, the matrix could not be ",
         "scaled. Inspect ",
         file.path(out_dir, "data_diagnostics", "diagnostics.txt"),
         " and ", file.path(diag_dir, "pca_input_diagnostics.txt"), ".")
  })
ve   <- summary(pca)$importance[2, ] * 100

pca_df <- data.frame(pca$x[, 1:min(5, ncol(pca$x))],
                     sample_id = rownames(mat))
pca_df <- merge(pca_df, meta, by = "sample_id")
ng     <- length(unique(pca_df$group))

fig_dir <- file.path(out_dir, "publication_figures")

# ── ❶ 2-D score plot (PC1 × PC2) ─────────────────────────────────────────────
p1 <- ggplot(pca_df, aes(PC1, PC2, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80",
             linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80",
             linewidth = 0.3) +
  stat_ellipse(aes(colour = group), level = 0.95, linewidth = 0.6,
               linetype = "longdash", show.legend = FALSE) +
  geom_point(size = 4.5, shape = 21, stroke = 0.7, colour = "white") +
  geom_text_repel(aes(label = sample_id), size = 2.2, colour = "grey35",
                  max.overlaps = 30, segment.colour = "grey70",
                  segment.size = 0.25) +
  scale_fill_manual(values   = pal[1:ng]) +
  scale_colour_manual(values = pal[1:ng]) +
  labs(x    = sprintf("PC1  (%.1f%%)", ve[1]),
       y    = sprintf("PC2  (%.1f%%)", ve[2]),
       title    = paste0("PCA — Fungal Metabolome  [", ion_tag, "]"),
       subtitle = "log\u2082-PQN normalised intensities  \u2022  95% confidence ellipse",
       fill = "Group") +
  guides(fill = guide_legend(override.aes = list(size = 4.5))) +
  theme_nature()
ggsave(file.path(fig_dir, "PCA_metabolomics.pdf"),
       p1, width = 7.5, height = 6, dpi = 300)
ggsave(file.path(fig_dir, "PCA_metabolomics.png"),
       p1, width = 7.5, height = 6, dpi = 300)

# ── ❷ PC1 × PC3 score plot ───────────────────────────────────────────────────
if (ncol(pca$x) >= 3) {
  p1b <- ggplot(pca_df, aes(PC1, PC3, fill = group)) +
    stat_ellipse(aes(colour = group), level = 0.95, linewidth = 0.6,
                 linetype = "longdash", show.legend = FALSE) +
    geom_point(size = 4.5, shape = 21, stroke = 0.7, colour = "white") +
    scale_fill_manual(values   = pal[1:ng]) +
    scale_colour_manual(values = pal[1:ng]) +
    labs(x = sprintf("PC1  (%.1f%%)", ve[1]),
         y = sprintf("PC3  (%.1f%%)", ve[3]),
         title = paste0("PCA — PC1 \u00d7 PC3  [", ion_tag, "]"),
         fill = "Group") +
    theme_nature()
  ggsave(file.path(fig_dir, "PCA_PC1xPC3.pdf"),
         p1b, width = 7, height = 5.5, dpi = 300)
}

# ── ❸ Scree plot ──────────────────────────────────────────────────────────────
n_pc  <- min(10, length(ve))
scree <- data.frame(PC  = factor(1:n_pc, levels = 1:n_pc),
                    Var = ve[1:n_pc],
                    Cum = cumsum(ve[1:n_pc]))

p2 <- ggplot(scree, aes(PC, Var)) +
  geom_col(fill = "#3C5488", width = 0.6, colour = "white", linewidth = 0.4) +
  geom_line(aes(x = as.numeric(PC), y = Cum),
            colour = "#E64B35", linewidth = 0.9) +
  geom_point(aes(x = as.numeric(PC), y = Cum),
             colour = "#E64B35", size = 2.8, shape = 16) +
  geom_text(aes(x = as.numeric(PC), y = Cum,
                label = sprintf("%.0f%%", Cum)),
            vjust = -0.7, size = 2.5, colour = "#E64B35") +
  scale_y_continuous(
    name     = "Variance Explained (%)",
    sec.axis = sec_axis(~ ., name = "Cumulative (%)")) +
  labs(x = "Principal Component",
       title = paste0("Scree Plot  [", ion_tag, "]")) +
  theme_nature() +
  theme(axis.title.y.right = element_text(colour = "#E64B35"))
ggsave(file.path(fig_dir, "PCA_scree.pdf"),
       p2, width = 6, height = 4.5, dpi = 300)

# ── ❹ Loadings biplot (top 25 contributors) ──────────────────────────────────
ld      <- data.frame(pca$rotation[, 1:2])
ld$feat <- rownames(ld)
ld$cont <- sqrt(ld$PC1^2 + ld$PC2^2)
top25   <- head(ld[order(-ld$cont), ], 25)

p3 <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_segment(data = top25,
               aes(x = 0, y = 0, xend = PC1, yend = PC2),
               colour = "#8491B4",
               arrow = arrow(length = unit(0.12, "cm"), type = "closed"),
               linewidth = 0.5) +
  geom_text_repel(data = top25, aes(PC1, PC2, label = feat),
                  size = 2.4, max.overlaps = 30, colour = "grey20",
                  segment.colour = "grey70", segment.size = 0.25,
                  fontface = "italic") +
  labs(x = sprintf("PC1 loading  (%.1f%%)", ve[1]),
       y = sprintf("PC2 loading  (%.1f%%)", ve[2]),
       title = paste0("PCA Loadings — Top 25 Features  [", ion_tag, "]")) +
  theme_nature()
ggsave(file.path(fig_dir, "PCA_loadings.pdf"),
       p3, width = 7.5, height = 6.5, dpi = 300)

# Save PCA scores table
write.csv(pca_df, file.path(out_dir, "pca", "PCA_scores.csv"), row.names=FALSE)
cat("PCA complete\n")
REOF

    OUTPUT_DIR="$OUTPUT_DIR" META_FILE="$META_FILE" \
    ION_MODE_LABEL="$ION_MODE_LABEL" \
    MIN_FEATURES_POST_NORM="${MIN_FEATURES_POST_NORM:-50}" \
        Rscript "$TEMP_DIR/pca_analysis.R" \
        > "$LOG_DIR/statistics/pca.log" 2>&1
    local rc=$?
    if [[ $rc -ne 0 ]]; then
        echo ""
        # Surface the R script's stderr/warnings (now visible thanks to warn=1).
        tail -n 80 "$LOG_DIR/statistics/pca.log" >&2
        log_error "PCA failed [$CURRENT_ION_MODE]. See $LOG_DIR/statistics/pca.log"
    fi
    log_info "PCA done [$CURRENT_ION_MODE]"
}

# ═══════════════════════════════════════════════════════════════════════════════
# ⑧ OPLS-DA  (scores · S-plot · permutation · VIP bar)
# ═══════════════════════════════════════════════════════════════════════════════

run_oplsda_analysis() {
    log_step "⑧ OPLS-DA  [$CURRENT_ION_MODE]  (scores · S-plot · permutation · VIP)"

    cat > "$TEMP_DIR/oplsda.R" << 'REOF'
# ══════════════════════════════════════════════════════════════════════════════
# OPLS-DA — Publication-quality
# ══════════════════════════════════════════════════════════════════════════════
options(warn = 1)
suppressPackageStartupMessages({
    library(ropls); library(ggplot2); library(dplyr); library(ggrepel)
    library(cowplot)
})

pal <- c("#006D77","#83C5BE","#EDF6F9","#FFDDD2","#E29578",
         "#264653","#2A9D8F","#E9C46A","#F4A261","#E76F51")

theme_nature <- function(base_size = 11) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      text          = element_text(colour = "grey15"),
      plot.title    = element_text(size = rel(1.25), face = "bold",
                                   hjust = 0.5, margin = margin(b = 8)),
      plot.subtitle = element_text(size = rel(0.85), hjust = 0.5,
                                   colour = "grey40", margin = margin(b = 10)),
      axis.title    = element_text(size = rel(1.0), face = "bold"),
      axis.text     = element_text(size = rel(0.85), colour = "grey30"),
      axis.line     = element_line(linewidth = 0.45, colour = "grey30"),
      axis.ticks    = element_line(linewidth = 0.35, colour = "grey30"),
      legend.title  = element_text(size = rel(0.9), face = "bold"),
      panel.grid.major = element_line(colour = "grey93", linewidth = 0.25),
      plot.margin   = margin(12, 12, 8, 8)
    )
}

out_dir   <- Sys.getenv("OUTPUT_DIR",     "metab_results")
meta_file <- Sys.getenv("META_FILE",      "metab_samples.txt")
ion_label <- Sys.getenv("ION_MODE_LABEL", "positive")
ion_tag   <- ifelse(ion_label == "positive", "ESI+", "ESI\u2212")
vip_cut   <- as.numeric(Sys.getenv("VIP_CUTOFF", "1.0"))

fig_dir   <- file.path(out_dir, "publication_figures")
meta      <- read.delim(meta_file, stringsAsFactors = FALSE)
ft        <- read.csv(file.path(out_dir, "normalised",
                                 "feature_table_log2_PQN.csv"),
                       stringsAsFactors = FALSE)
ann       <- read.csv(file.path(out_dir, "identification",
                                 "metabolite_annotations.csv"),
                       stringsAsFactors = FALSE)

sample_cols <- meta$sample_id[meta$sample_id %in% colnames(ft)]
groups      <- unique(meta$group)
comps       <- combn(groups, 2, simplify = FALSE)

for (comp in comps) {
  cn <- paste0(comp[1], "_vs_", comp[2])
  cat("OPLS-DA:", cn, "[", ion_tag, "]\n")

  s1 <- meta$sample_id[meta$group == comp[1]]
  s2 <- meta$sample_id[meta$group == comp[2]]
  s1 <- s1[s1 %in% sample_cols]; s2 <- s2[s2 %in% sample_cols]
  if (length(s1) < 2 || length(s2) < 2) {
    cat("  Skipping — insufficient samples\n"); next
  }

  sids  <- c(s1, s2)
  Y     <- factor(c(rep(comp[1], length(s1)), rep(comp[2], length(s2))))
  mat   <- t(ft[, sids])
  mat[!is.finite(mat)] <- 0
  mat   <- mat[, apply(mat, 2, var) > 0]

  tryCatch({
    model <- opls(mat, Y,
                  predI = 1, orthoI = NA,
                  crossvalI = min(7, nrow(mat)),
                  permI = 100, printL = FALSE, plotL = FALSE)

    scores <- data.frame(
      to    = model@scoreMN[, 1],
      to_orth = if (ncol(model@orthoScoreMN) >= 1)
                  model@orthoScoreMN[, 1] else rep(0, nrow(model@scoreMN)),
      group = Y,
      sample= sids
    )

    # ── ❶ Score plot ──────────────────────────────────────────────────────
    r2x <- round(model@modelDF$R2X[1] * 100, 1)
    r2y <- round(model@modelDF$R2Y[1] * 100, 1)
    q2  <- round(model@modelDF$Q2[1]  * 100, 1)

    ps <- ggplot(scores, aes(to, to_orth, fill = group, label = sample)) +
      stat_ellipse(aes(colour = group), level = 0.95, linewidth = 0.6,
                   linetype = "longdash", show.legend = FALSE) +
      geom_point(size = 4.5, shape = 21, stroke = 0.7, colour = "white") +
      geom_text_repel(size = 2.3, max.overlaps = 20, colour = "grey30",
                      segment.colour = "grey70", segment.size = 0.25) +
      scale_fill_manual(values   = pal[1:2]) +
      scale_colour_manual(values = pal[1:2]) +
      labs(x    = sprintf("t[1]  (R\u00b2X=%.1f%%)", r2x),
           y    = "t\u209a[1]  (orthogonal)",
           title    = paste0("OPLS-DA — ", comp[1], " vs ", comp[2],
                              "  [", ion_tag, "]"),
           subtitle = sprintf("R\u00b2Y=%.1f%%  Q\u00b2=%.1f%%  (permutation n=100)",
                               r2y, q2),
           fill = "Group") +
      theme_nature()
    ggsave(file.path(fig_dir, paste0("OPLSDA_score_", cn, ".pdf")),
           ps, width = 7, height = 5.8, dpi = 300)

    # ── ❷ VIP bar chart ───────────────────────────────────────────────────
    vip_df <- data.frame(
      feature_id = colnames(mat),
      vip        = as.numeric(getVipVn(model))
    )
    vip_df <- vip_df %>%
      left_join(ann %>% select(feature_id, matched_name, metabolite_class),
                by = "feature_id") %>%
      mutate(label = ifelse(!is.na(matched_name) & matched_name != "",
                             substr(matched_name, 1, 35), feature_id),
             sig   = vip > vip_cut) %>%
      arrange(desc(vip))

    write.csv(vip_df, file.path(out_dir, "oplsda",
                                 paste0(cn, "_VIP_scores.csv")),
              row.names = FALSE)

    top_vip <- head(vip_df[vip_df$sig, ], 25)
    if (nrow(top_vip) >= 1) {
      top_vip$label <- factor(top_vip$label, levels = rev(top_vip$label))
      top_vip$tier  <- ifelse(top_vip$vip >= 2, "VIP ≥ 2",
                       ifelse(top_vip$vip >= 1.5, "VIP ≥ 1.5", "VIP ≥ 1"))

      pv <- ggplot(top_vip, aes(vip, label, fill = tier)) +
        geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
        geom_vline(xintercept = vip_cut, linetype = "dashed",
                   colour = "grey50", linewidth = 0.5) +
        scale_fill_manual(
          values = c("VIP ≥ 2" = "#E64B35",
                     "VIP ≥ 1.5" = "#3C5488",
                     "VIP ≥ 1"  = "#4DBBD5")) +
        labs(x = "VIP Score", y = NULL, fill = "",
             title    = paste0("OPLS-DA VIP — ", comp[1], " vs ", comp[2]),
             subtitle = paste0("Top ", nrow(top_vip),
                                " features (VIP > ", vip_cut, ")  [", ion_tag, "]")) +
        theme_nature() +
        theme(axis.text.y = element_text(size = 7),
              legend.position = "bottom")
      ggsave(file.path(fig_dir, paste0("OPLSDA_VIP_bar_", cn, ".pdf")),
             pv, width = 8, height = max(5, nrow(top_vip) * 0.28), dpi = 300)
    }

    # ── ❸ S-plot (p × p*) ─────────────────────────────────────────────────
    tryCatch({
      pp_vec <- model@loadingMN[, 1]
      pp_corr <- cor(mat, model@scoreMN[, 1])
      splot_df <- data.frame(
        p     = pp_vec,
        p_cor = pp_corr,
        label = colnames(mat)
      )
      splot_df <- splot_df %>%
        left_join(ann %>% select(feature_id, matched_name),
                  by = c("label" = "feature_id")) %>%
        mutate(annot = ifelse(!is.na(matched_name) & matched_name != "",
                               substr(matched_name, 1, 25), label),
               quad  = case_when(
                 p > 0 & p_cor > 0 ~ "Up",
                 p < 0 & p_cor < 0 ~ "Down",
                 TRUE               ~ "NS"))
      top_s <- splot_df %>%
        filter(abs(p_cor) > 0.6 | abs(p) > quantile(abs(p), 0.9)) %>%
        head(20)

      ps2 <- ggplot(splot_df, aes(p, p_cor, colour = quad)) +
        geom_point(alpha = 0.5, size = 1.2) +
        geom_point(data = top_s, size = 2.2) +
        geom_text_repel(data = top_s, aes(label = annot),
                         size = 2.1, max.overlaps = 15, colour = "grey25",
                         segment.colour = "grey70", segment.size = 0.25) +
        scale_colour_manual(values = c("Up"="#E64B35","Down"="#3C5488",
                                        "NS"="#D0D0D0")) +
        geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
        geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
        labs(x = "p[1]  (loading)", y = "p*(1)  (correlation)",
             title = paste0("S-plot — ", comp[1], " vs ", comp[2],
                             "  [", ion_tag, "]"),
             colour = "") +
        theme_nature() + theme(legend.position = "none")
      ggsave(file.path(fig_dir, paste0("OPLSDA_Splot_", cn, ".pdf")),
             ps2, width = 6.5, height = 5.5, dpi = 300)
    }, error = function(e) cat("  S-plot skipped:", conditionMessage(e), "\n"))

    # ── ❹ Permutation plot ────────────────────────────────────────────────
    tryCatch({
      perm <- model@permInertR2Yvn
      q2p  <- model@permInertQ2Vn
      n    <- length(perm)
      pm_df <- data.frame(
        R2Y_perm = perm, Q2_perm = q2p,
        x        = seq(0.01, 0.99, length.out = n))

      pp_plot <- ggplot(pm_df, aes(x, R2Y_perm)) +
        geom_point(colour = "#4DBBD5", size = 2, alpha = 0.8) +
        geom_point(aes(y = Q2_perm), colour = "#E64B35", size = 2, alpha = 0.8) +
        geom_smooth(method = "lm", se = FALSE, colour = "#4DBBD5",
                    linewidth = 0.7, linetype = "dashed") +
        geom_smooth(aes(y = Q2_perm), method = "lm", se = FALSE,
                    colour = "#E64B35", linewidth = 0.7, linetype = "dashed") +
        geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey60") +
        annotate("point", x = 1, y = r2y/100, shape = 18, size = 4,
                 colour = "#4DBBD5") +
        annotate("point", x = 1, y = q2/100,  shape = 18, size = 4,
                 colour = "#E64B35") +
        annotate("text", x = 0.97, y = r2y/100 + 0.04,
                 label = sprintf("R\u00b2Y=%.2f", r2y/100),
                 size = 3.2, colour = "#4DBBD5", fontface = "bold") +
        annotate("text", x = 0.97, y = q2/100 - 0.04,
                 label = sprintf("Q\u00b2=%.2f", q2/100),
                 size = 3.2, colour = "#E64B35", fontface = "bold") +
        labs(x = "Correlation coefficient (permuted Y vs original Y)",
             y = "R\u00b2Y / Q\u00b2  (permuted)",
             title = paste0("Permutation Test — ", comp[1], " vs ", comp[2],
                             "  [", ion_tag, "]"),
             subtitle = paste0("n = 100 permutations   \u25cf R\u00b2Y  ",
                                "\u25cf Q\u00b2")) +
        theme_nature()
      ggsave(file.path(fig_dir, paste0("OPLSDA_permutation_", cn, ".pdf")),
             pp_plot, width = 7, height = 5, dpi = 300)
    }, error = function(e) cat("  Permutation plot skipped:", conditionMessage(e), "\n"))

  }, error = function(e) {
    cat("  OPLS-DA model failed for", cn, ":", conditionMessage(e), "\n")
  })
}
cat("OPLS-DA complete\n")
REOF

    OUTPUT_DIR="$OUTPUT_DIR" META_FILE="$META_FILE" \
    ION_MODE_LABEL="$ION_MODE_LABEL" VIP_CUTOFF="$VIP_CUTOFF" \
        Rscript "$TEMP_DIR/oplsda.R" \
        > "$LOG_DIR/statistics/oplsda.log" 2>&1
    [[ $? -eq 0 ]] && log_info "OPLS-DA done [$CURRENT_ION_MODE]" \
                   || log_warn "OPLS-DA issues [$CURRENT_ION_MODE]"
}

# ═══════════════════════════════════════════════════════════════════════════════
# ⑨ DIFFERENTIAL ANALYSIS  (volcano · ComplexHeatmap · box plots)
# ═══════════════════════════════════════════════════════════════════════════════

run_differential_analysis() {
    log_step "⑨ Differential analysis  [$CURRENT_ION_MODE]  (volcano · heatmap · box)"

    cat > "$TEMP_DIR/diff_analysis.R" << 'REOF'
# ══════════════════════════════════════════════════════════════════════════════
# Differential Analysis — Volcano · ComplexHeatmap · Box plots
# ══════════════════════════════════════════════════════════════════════════════
options(warn = 1)
suppressPackageStartupMessages({
    library(ggplot2); library(dplyr); library(ggrepel)
    library(ComplexHeatmap); library(circlize)
    library(RColorBrewer); library(scales); library(cowplot)
})

pal <- c("#006D77","#83C5BE","#EDF6F9","#FFDDD2","#E29578",
         "#264653","#2A9D8F","#E9C46A","#F4A261","#E76F51")

theme_nature <- function(base_size = 11) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      text          = element_text(colour = "grey15"),
      plot.title    = element_text(size = rel(1.25), face = "bold",
                                   hjust = 0.5, margin = margin(b = 8)),
      plot.subtitle = element_text(size = rel(0.85), hjust = 0.5,
                                   colour = "grey40", margin = margin(b = 10)),
      axis.title    = element_text(size = rel(1.0), face = "bold"),
      axis.text     = element_text(size = rel(0.85), colour = "grey30"),
      axis.line     = element_line(linewidth = 0.45, colour = "grey30"),
      axis.ticks    = element_line(linewidth = 0.35, colour = "grey30"),
      legend.title  = element_text(size = rel(0.9), face = "bold"),
      panel.grid.major = element_line(colour = "grey93", linewidth = 0.25),
      plot.margin   = margin(12, 12, 8, 8)
    )
}

out_dir   <- Sys.getenv("OUTPUT_DIR",     "metab_results")
meta_file <- Sys.getenv("META_FILE",      "metab_samples.txt")
ion_label <- Sys.getenv("ION_MODE_LABEL", "positive")
ion_tag   <- ifelse(ion_label == "positive", "ESI+", "ESI\u2212")
padj_cut  <- as.numeric(Sys.getenv("PADJ_CUTOFF",  "0.05"))
fc_cut    <- as.numeric(Sys.getenv("LOG2FC_CUTOFF", "1.0"))

fig_dir   <- file.path(out_dir, "publication_figures")
meta      <- read.delim(meta_file, stringsAsFactors = FALSE)
ft        <- read.csv(file.path(out_dir, "normalised",
                                 "feature_table_log2_PQN.csv"),
                       stringsAsFactors = FALSE)
ann       <- read.csv(file.path(out_dir, "identification",
                                 "metabolite_annotations.csv"),
                       stringsAsFactors = FALSE)

sample_cols <- meta$sample_id[meta$sample_id %in% colnames(ft)]
groups      <- unique(meta$group)
comps       <- combn(groups, 2, simplify = FALSE)

for (comp in comps) {
  cn <- paste0(comp[1], "_vs_", comp[2])
  cat("Differential:", cn, "[", ion_tag, "]\n")

  s1 <- meta$sample_id[meta$group == comp[1]]
  s2 <- meta$sample_id[meta$group == comp[2]]
  s1 <- s1[s1 %in% colnames(ft)]; s2 <- s2[s2 %in% colnames(ft)]

  # ── Compute statistics ─────────────────────────────────────────────────
  res_list <- lapply(seq_len(nrow(ft)), function(i) {
    v1 <- as.numeric(ft[i, s1]); v2 <- as.numeric(ft[i, s2])
    v1[!is.finite(v1)] <- 0;     v2[!is.finite(v2)] <- 0
    fc <- mean(v1) - mean(v2)
    pv <- tryCatch(t.test(v1, v2)$p.value, error = function(e) NA_real_)
    data.frame(feature_id = ft$feature_id[i],
               mz = ft$mz[i], rt = ft$rt[i],
               log2FC = fc, mean_g1 = mean(v1), mean_g2 = mean(v2),
               p_value = pv)
  })
  res <- do.call(rbind, res_list)
  res$padj <- p.adjust(res$p_value, method = "BH")
  res <- res %>%
    left_join(ann %>% select(feature_id, matched_name,
                              identification_level, metabolite_class),
              by = "feature_id")
  res$status <- "NS"
  res$status[!is.na(res$padj) & res$padj < padj_cut &
               res$log2FC >  fc_cut] <- "Up"
  res$status[!is.na(res$padj) & res$padj < padj_cut &
               res$log2FC < -fc_cut] <- "Down"
  res$status <- factor(res$status, levels = c("Down","NS","Up"))

  write.csv(res, file.path(out_dir, "differential",
                             paste0(cn, "_results.csv")), row.names = FALSE)
  sig <- res %>% filter(status != "NS")
  write.csv(sig, file.path(out_dir, "differential",
                             paste0(cn, "_significant.csv")), row.names = FALSE)

  n_up   <- sum(res$status == "Up",   na.rm = TRUE)
  n_down <- sum(res$status == "Down", na.rm = TRUE)
  cat("  Up:", n_up, " Down:", n_down, "\n")

  # ── ❶ VOLCANO PLOT ────────────────────────────────────────────────────
  res$nlp <- -log10(pmax(res$p_value, 1e-300))
  top_lab <- res %>% filter(status != "NS") %>%
    mutate(label = ifelse(!is.na(matched_name) & matched_name != "",
                          matched_name, feature_id)) %>%
    arrange(padj) %>% head(15)

  # Gradient colour: blue (down) → grey (NS) → red (up)
  col_vol <- c("Down" = "#3C5488", "NS" = "#C0C0C0", "Up" = "#E64B35")
  lbl_vol <- c(sprintf("Down  (%d)", n_down), "NS", sprintf("Up  (%d)", n_up))

  gv <- ggplot(res, aes(log2FC, nlp, colour = status)) +
    geom_point(alpha = 0.45, size = 1.4) +
    geom_point(data = top_lab, aes(colour = status), size = 2.8) +
    geom_text_repel(data = top_lab, aes(label = label), size = 2.5,
                    max.overlaps = 20, fontface = "italic",
                    colour = "grey20", segment.colour = "grey55",
                    segment.size = 0.3) +
    scale_colour_manual(values = col_vol, labels = lbl_vol) +
    geom_vline(xintercept = c(-fc_cut, fc_cut), linetype = "dashed",
               colour = "grey55", linewidth = 0.35) +
    geom_hline(yintercept = -log10(padj_cut), linetype = "dashed",
               colour = "grey55", linewidth = 0.35) +
    annotate("text", x = Inf, y = -log10(padj_cut) + 0.3,
             label = paste0("FDR ", padj_cut), hjust = 1.1, size = 2.5,
             colour = "grey50") +
    labs(x       = expression(log[2]~"Fold Change"),
         y       = expression(-log[10]~italic(P)),
         title   = paste0("Volcano — ", comp[1], " vs ", comp[2],
                           "  [", ion_tag, "]"),
         colour  = "") +
    theme_nature() +
    theme(legend.position = c(0.87, 0.88))
  ggsave(file.path(fig_dir, paste0("volcano_metab_", cn, ".pdf")),
         gv, width = 7, height = 6, dpi = 300)
  ggsave(file.path(fig_dir, paste0("volcano_metab_", cn, ".png")),
         gv, width = 7, height = 6, dpi = 300)

  # ── ❷ HEATMAP  (ComplexHeatmap, up to 60 features) ────────────────────
  if (nrow(sig) >= 2) {
    top_ids <- head(sig$feature_id, min(60, nrow(sig)))
    mat_ht  <- as.matrix(ft[ft$feature_id %in% top_ids, c(s1, s2)])
    rownames(mat_ht) <- ft$feature_id[ft$feature_id %in% top_ids]
    mat_ht[!is.finite(mat_ht)] <- 0
    mat_ht  <- t(scale(t(mat_ht)))

    rl <- ann$matched_name[match(rownames(mat_ht), ann$feature_id)]
    rl[is.na(rl) | rl == ""] <- rownames(mat_ht)[is.na(rl) | rl == ""]
    rl <- substr(rl, 1, 40)

    col_ann <- HeatmapAnnotation(
      Group = meta$group[match(c(s1, s2), meta$sample_id)],
      col   = list(Group = setNames(pal[1:2], comp)),
      annotation_name_gp = gpar(fontsize = 9, fontface = "bold"),
      simple_anno_size   = unit(4, "mm")
    )
    # Row-side metabolite class annotation
    row_cls <- ann$metabolite_class[match(rownames(mat_ht), ann$feature_id)]
    row_cls[is.na(row_cls)] <- "Unclassified"
    row_cls <- sub(";.*", "", row_cls)   # first class only
    uniq_cls <- unique(row_cls)
    cls_col  <- setNames(pal[seq_along(uniq_cls)], uniq_cls)
    row_ann  <- rowAnnotation(
      Class = row_cls,
      col   = list(Class = cls_col),
      annotation_name_gp = gpar(fontsize = 8),
      simple_anno_size   = unit(3, "mm"))

    col_fun <- colorRamp2(seq(-2.5, 2.5, length.out = 11),
                           rev(brewer.pal(11, "RdYlBu")))

    ht <- Heatmap(mat_ht,
                  name           = "Z-score",
                  col            = col_fun,
                  row_labels     = rl,
                  top_annotation = col_ann,
                  left_annotation = row_ann,
                  row_names_gp   = gpar(fontsize = ifelse(nrow(mat_ht) > 35, 5, 7)),
                  column_names_gp = gpar(fontsize = 8),
                  cluster_rows    = TRUE,
                  cluster_columns = TRUE,
                  show_row_dend   = TRUE,
                  row_dend_width  = unit(15, "mm"),
                  column_title    = paste0("Differential Metabolites — ",
                                            comp[1], " vs ", comp[2],
                                            "  [", ion_tag, "]"),
                  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
                  border          = TRUE,
                  rect_gp         = gpar(col = NA))

    pdf(file.path(fig_dir, paste0("heatmap_metab_", cn, ".pdf")),
        width = 9, height = max(6.5, nrow(mat_ht) * 0.2))
    draw(ht, padding = unit(c(5, 5, 5, 15), "mm"))
    dev.off()
  }

  # ── ❸ BOX PLOTS — top 6 differential features ─────────────────────────
  if (nrow(sig) >= 1) {
    top_n <- head(sig, min(6, nrow(sig)))
    box_list <- lapply(seq_len(nrow(top_n)), function(j) {
      fid   <- top_n$feature_id[j]
      label <- ifelse(!is.na(top_n$matched_name[j]) &
                      top_n$matched_name[j] != "",
                      substr(top_n$matched_name[j], 1, 35), fid)
      vals <- data.frame(
        value = as.numeric(c(ft[ft$feature_id == fid, s1],
                              ft[ft$feature_id == fid, s2])),
        group = factor(c(rep(comp[1], length(s1)),
                          rep(comp[2], length(s2))))
      )
      dir_col <- ifelse(top_n$log2FC[j] > 0, "#E64B35", "#3C5488")
      ggplot(vals, aes(group, value, fill = group)) +
        geom_boxplot(width = 0.45, outlier.shape = NA,
                     colour = "grey30", linewidth = 0.4) +
        geom_jitter(width = 0.1, size = 2.8, alpha = 0.75,
                    shape = 21, colour = "white",
                    fill = dir_col) +
        scale_fill_manual(values = pal[1:2]) +
        labs(x = NULL, y = "Intensity  (log\u2082)",
             title    = label,
             subtitle = sprintf("p\u2090\u2091\u2C7C = %.2e  |  log\u2082FC = %.2f",
                                 top_n$padj[j], top_n$log2FC[j])) +
        theme_nature() +
        theme(legend.position = "none",
              plot.subtitle   = element_text(size = 8),
              plot.title      = element_text(size = 9))
    })
    # Save individual + combined panel
    for (j in seq_along(box_list)) {
      fid <- top_n$feature_id[j]
      ggsave(file.path(fig_dir, paste0("boxplot_", cn, "_",
                                        gsub("[^A-Za-z0-9]","_", fid), ".pdf")),
             box_list[[j]], width = 3.8, height = 4.2, dpi = 300)
    }
    if (length(box_list) >= 2) {
      combined_box <- plot_grid(plotlist = box_list,
                                 ncol = min(3, length(box_list)))
      ggsave(file.path(fig_dir, paste0("boxplot_panel_", cn, ".pdf")),
             combined_box,
             width  = 4 * min(3, length(box_list)),
             height = 4.5 * ceiling(length(box_list) / 3),
             dpi    = 300)
    }
  }
}

# ── ❹ Metabolite class donut chart (all annotated features) ───────────────────
all_cls <- ann$metabolite_class
all_cls <- unlist(strsplit(all_cls[!is.na(all_cls) & all_cls != ""], ";"))
cls_tab <- sort(table(all_cls), decreasing = TRUE)
cls_df  <- data.frame(class = names(cls_tab),
                       count = as.numeric(cls_tab)) %>%
  filter(!grepl("Unclassified", class)) %>%
  mutate(pct = count / sum(count) * 100,
         ymax = cumsum(pct), ymin = c(0, head(cumsum(pct), -1)),
         label_pos = (ymax + ymin) / 2,
         label = paste0(class, "\n(", round(pct, 1), "%)"))

n_cls <- nrow(cls_df)
donut_pal <- colorRampPalette(c(
  "#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F",
  "#8491B4","#91D1C2","#DC0000","#7E6148","#B09C85",
  "#E18727","#0072B5","#20854E","#BC3C29","#6F99AD"))(n_cls)

pd <- ggplot(cls_df, aes(ymax = ymax, ymin = ymin,
                          xmax = 4, xmin = 2.5, fill = class)) +
  geom_rect(colour = "white", linewidth = 0.4) +
  geom_text(aes(x = 4.6, y = label_pos, label = label),
            size = 2.5, colour = "grey20", hjust = 0) +
  coord_polar(theta = "y") +
  xlim(c(1, 5.5)) +
  scale_fill_manual(values = donut_pal) +
  labs(title = paste0("Metabolite Class Distribution  [", ion_tag, "]")) +
  theme_void() +
  theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
        legend.position = "none")
ggsave(file.path(fig_dir, "metabolite_class_donut.pdf"),
       pd, width = 9, height = 7, dpi = 300)

cat("Differential analysis complete\n")
REOF

    OUTPUT_DIR="$OUTPUT_DIR" META_FILE="$META_FILE" \
    ION_MODE_LABEL="$ION_MODE_LABEL" \
    PADJ_CUTOFF="$PADJ_CUTOFF" LOG2FC_CUTOFF="$LOG2FC_CUTOFF" \
        Rscript "$TEMP_DIR/diff_analysis.R" \
        > "$LOG_DIR/statistics/diff.log" 2>&1
    [[ $? -eq 0 ]] && log_info "Differential done [$CURRENT_ION_MODE]" \
                   || log_warn "Differential issues [$CURRENT_ION_MODE]"
}

# ═══════════════════════════════════════════════════════════════════════════════
# ⑩ ENRICHMENT ANALYSIS + SANKEY DIAGRAM
# ═══════════════════════════════════════════════════════════════════════════════

run_metabolite_enrichment() {
    log_step "⑩ Pathway enrichment (hypergeometric) + Sankey (ggalluvial)  [$CURRENT_ION_MODE]"

    cat > "$TEMP_DIR/enrichment_sankey.R" << 'REOF'
# ══════════════════════════════════════════════════════════════════════════════
# Pathway Enrichment · Bubble Plot · Sankey Diagram
# ══════════════════════════════════════════════════════════════════════════════
options(warn = 1)
suppressPackageStartupMessages({
    library(ggplot2); library(dplyr); library(tidyr)
    library(ggalluvial); library(RColorBrewer); library(scales); library(cowplot)
})

pal <- c("#006D77","#83C5BE","#EDF6F9","#FFDDD2","#E29578",
         "#264653","#2A9D8F","#E9C46A","#F4A261","#E76F51",
         "#287271","#489FB5","#82C0CC","#BCD4E6","#A7C4C2","#D4A373")

theme_nature <- function(base_size = 11) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      text          = element_text(colour = "grey15"),
      plot.title    = element_text(size = rel(1.25), face = "bold",
                                   hjust = 0.5, margin = margin(b = 8)),
      plot.subtitle = element_text(size = rel(0.85), hjust = 0.5,
                                   colour = "grey40", margin = margin(b = 10)),
      axis.title    = element_text(size = rel(1.0), face = "bold"),
      axis.text     = element_text(size = rel(0.85), colour = "grey30"),
      axis.line     = element_line(linewidth = 0.45, colour = "grey30"),
      axis.ticks    = element_line(linewidth = 0.35, colour = "grey30"),
      legend.title  = element_text(size = rel(0.9), face = "bold"),
      panel.grid.major = element_line(colour = "grey93", linewidth = 0.25),
      plot.margin   = margin(12, 12, 8, 8)
    )
}

out_dir   <- Sys.getenv("OUTPUT_DIR",     "metab_results")
ion_label <- Sys.getenv("ION_MODE_LABEL", "positive")
ion_tag   <- ifelse(ion_label == "positive", "ESI+", "ESI\u2212")
padj_cut  <- as.numeric(Sys.getenv("PADJ_CUTOFF", "0.05"))

fig_dir   <- file.path(out_dir, "publication_figures")
ann       <- read.csv(file.path(out_dir, "identification",
                                 "metabolite_annotations.csv"),
                       stringsAsFactors = FALSE)
ann       <- ann[!is.na(ann$matched_name) & ann$matched_name != "", ]
ann$classes <- strsplit(as.character(ann$metabolite_class), ";")
N_universe  <- nrow(ann)

diff_files <- list.files(file.path(out_dir, "differential"),
                          pattern = "_significant\\.csv$", full.names = TRUE)

all_enrich <- list()   # collect for multi-comparison Sankey

for (df_path in diff_files) {
  comparison <- sub("_significant\\.csv$", "", basename(df_path))
  cat("\nEnrichment:", comparison, "[", ion_tag, "]\n")

  sig <- read.csv(df_path, stringsAsFactors = FALSE)
  sig <- sig[!is.na(sig$matched_name) & sig$matched_name != "", ]
  if (nrow(sig) == 0) { cat("  No annotated sig metabolites\n"); next }
  sig <- sig %>%
    left_join(ann %>% select(feature_id, metabolite_class),
              by = "feature_id", suffix = c("", "_ann"))
  sig$metabolite_class <- coalesce(sig$metabolite_class,
                                    sig$metabolite_class_ann)
  sig$classes <- strsplit(as.character(sig$metabolite_class), ";")
  n_sig <- nrow(sig)

  all_cls <- unique(unlist(ann$classes))
  enrich_rows <- lapply(all_cls, function(cls) {
    k <- sum(sapply(sig$classes, function(x) cls %in% x))
    K <- sum(sapply(ann$classes, function(x) cls %in% x))
    if (k == 0 || K == 0) return(NULL)
    pv <- phyper(k - 1, K, N_universe - K, n_sig, lower.tail = FALSE)
    data.frame(Pathway = cls, Count = k, Background = K,
               Ratio = k / n_sig, p_value = pv,
               Comparison = comparison, stringsAsFactors = FALSE)
  })
  enrich <- bind_rows(Filter(Negate(is.null), enrich_rows))
  if (nrow(enrich) == 0) { cat("  No enrichment\n"); next }

  enrich$padj       <- p.adjust(enrich$p_value, method = "BH")
  enrich$nlp        <- -log10(pmax(enrich$p_value, 1e-300))
  enrich$RichFactor <- enrich$Count / enrich$Background
  enrich <- enrich %>% arrange(p_value)
  all_enrich[[comparison]] <- enrich

  write.csv(enrich, file.path(out_dir, "enrichment",
                               paste0(comparison, "_enrichment.csv")),
            row.names = FALSE)
  cat("  Enriched pathways:", nrow(enrich), "\n")

  # ── ❶ Bubble plot ────────────────────────────────────────────────────
  top_e <- head(enrich, min(15, nrow(enrich)))
  top_e$Pathway <- factor(top_e$Pathway, levels = rev(top_e$Pathway))

  pb <- ggplot(top_e, aes(RichFactor, Pathway)) +
    geom_point(aes(size = Count, colour = nlp), alpha = 0.9) +
    scale_colour_gradientn(
      colours = c("#FFF5F0","#FC9272","#E64B35","#A50F15"),
      name    = expression(-log[10]~italic(P))) +
    scale_size_continuous(name = "Count", range = c(3, 10)) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
    labs(x     = "Rich Factor  (sig / background)",
         y     = NULL,
         title = paste0("Pathway Enrichment — ", comparison,
                         "  [", ion_tag, "]"),
         subtitle = paste0("Hypergeometric test  \u2022  top ",
                            nrow(top_e), " pathways")) +
    theme_nature() +
    theme(legend.position = "right", axis.text.y = element_text(size = 9))
  ggsave(file.path(fig_dir, paste0("enrichment_bubble_", comparison, ".pdf")),
         pb, width = 9, height = 5.5, dpi = 300)

  # ── ❷ Horizontal lollipop chart ───────────────────────────────────────
  pl <- ggplot(top_e, aes(nlp, Pathway)) +
    geom_segment(aes(x = 0, xend = nlp, y = Pathway, yend = Pathway),
                 colour = "grey70", linewidth = 0.6) +
    geom_point(aes(colour = RichFactor, size = Count)) +
    scale_colour_gradientn(
      colours = c("#4DBBD5","#00A087","#E64B35"),
      name    = "Rich Factor") +
    scale_size_continuous(name = "Count", range = c(3, 9)) +
    geom_vline(xintercept = -log10(padj_cut), linetype = "dashed",
               colour = "grey50", linewidth = 0.4) +
    labs(x = expression(-log[10]~italic(P)),
         y = NULL,
         title = paste0("Enrichment Lollipop — ", comparison,
                         "  [", ion_tag, "]")) +
    theme_nature() +
    theme(axis.text.y = element_text(size = 9))
  ggsave(file.path(fig_dir, paste0("enrichment_lollipop_", comparison, ".pdf")),
         pl, width = 9, height = 5.5, dpi = 300)

  # ── ❸ Sankey diagram (metabolite → class → comparison) ───────────────
  sig_top <- sig %>%
    head(min(30, nrow(sig))) %>%
    mutate(class_label = sub(";.*", "", metabolite_class),
           name_label  = ifelse(matched_name != "",
                                 substr(matched_name, 1, 25), feature_id),
           Direction   = ifelse(log2FC > 0, "Up", "Down"),
           freq        = 1)

  if (nrow(sig_top) >= 3 &&
      length(unique(sig_top$class_label)) >= 2) {
    uniq_dir  <- unique(sig_top$Direction)
    uniq_cls  <- unique(sig_top$class_label)
    all_nodes <- c(unique(sig_top$name_label), uniq_cls, uniq_dir)
    node_col  <- c(
      setNames(colorRampPalette(c("#4DBBD5","#91D1C2"))(length(unique(sig_top$name_label))),
               unique(sig_top$name_label)),
      setNames(pal[seq_along(uniq_cls)], uniq_cls),
      setNames(c("#E64B35","#3C5488")[1:length(uniq_dir)], uniq_dir)
    )

    ps <- ggplot(sig_top,
                 aes(axis1 = name_label, axis2 = class_label,
                     axis3 = Direction,  y = freq)) +
      geom_alluvium(aes(fill = class_label), width = 0.25,
                    alpha = 0.7, knot.pos = 0.4) +
      geom_stratum(aes(fill = after_stat(stratum)),
                   width = 0.25, colour = "white", linewidth = 0.3) +
      geom_text(stat = "stratum", aes(label = after_stat(stratum)),
                size = 2.3, colour = "grey10", fontface = "bold") +
      scale_fill_manual(values = node_col, na.value = "grey80") +
      scale_x_discrete(limits  = c("Metabolite", "Class", "Direction"),
                       expand  = c(0.08, 0.08)) +
      labs(y = "Feature count",
           title    = paste0("Sankey — ", comparison, "  [", ion_tag, "]"),
           subtitle = "Metabolite \u2192 Class \u2192 Direction") +
      theme_nature() +
      theme(legend.position = "none",
            axis.text.y     = element_blank(),
            axis.ticks.y    = element_blank(),
            axis.line.y     = element_blank(),
            panel.grid      = element_blank())
    ggsave(file.path(fig_dir, paste0("sankey_metab_", comparison, ".pdf")),
           ps, width = 11, height = 7, dpi = 300)
    ggsave(file.path(fig_dir, paste0("sankey_metab_", comparison, ".png")),
           ps, width = 11, height = 7, dpi = 300)
    write.csv(sig_top, file.path(out_dir, "sankey",
                                  paste0(comparison, "_sankey_data.csv")),
              row.names = FALSE)
  }
}

# ── ❹ Cross-comparison enrichment heatmap ────────────────────────────────────
if (length(all_enrich) >= 2) {
  enrich_all <- bind_rows(all_enrich)
  enr_wide   <- enrich_all %>%
    select(Pathway, Comparison, nlp) %>%
    pivot_wider(names_from = Comparison, values_from = nlp, values_fill = 0)

  mat_e <- as.matrix(enr_wide[, -1])
  rownames(mat_e) <- enr_wide$Pathway
  mat_e <- mat_e[rowSums(mat_e > 1.3) >= 1, , drop = FALSE]   # p < 0.05 (uncorrected)

  if (nrow(mat_e) >= 2 && ncol(mat_e) >= 1) {
    df_melt <- enr_wide %>%
      pivot_longer(-Pathway, names_to = "Comparison", values_to = "nlp") %>%
      filter(Pathway %in% rownames(mat_e)) %>%
      mutate(Pathway = factor(Pathway,
                               levels = rownames(mat_e[order(-rowMeans(mat_e)), ])))

    pe <- ggplot(df_melt, aes(Comparison, Pathway, fill = nlp)) +
      geom_tile(colour = "white", linewidth = 0.4) +
      scale_fill_gradientn(
        colours = c("#F7FBFF","#DEEBF7","#9ECAE1","#3182BD","#08519C"),
        name    = expression(-log[10]~italic(P))) +
      geom_text(aes(label = ifelse(nlp > 1.3,
                                    sprintf("%.1f", nlp), "")),
                size = 2.4, colour = "white", fontface = "bold") +
      labs(x = "Comparison", y = NULL,
           title    = paste0("Enrichment Heatmap  [", ion_tag, "]"),
           subtitle = "All pairwise comparisons") +
      theme_nature() +
      theme(axis.text.x = element_text(angle = 30, hjust = 1))
    ggsave(file.path(fig_dir, "enrichment_heatmap_all.pdf"),
           pe, width = max(7, ncol(mat_e) * 2), height = max(5, nrow(mat_e) * 0.4),
           dpi = 300)
  }
}
cat("Enrichment & Sankey complete\n")
REOF

    OUTPUT_DIR="$OUTPUT_DIR" ION_MODE_LABEL="$ION_MODE_LABEL" \
    PADJ_CUTOFF="$PADJ_CUTOFF" \
        Rscript "$TEMP_DIR/enrichment_sankey.R" \
        > "$LOG_DIR/statistics/enrichment.log" 2>&1
    [[ $? -eq 0 ]] && log_info "Enrichment + Sankey done [$CURRENT_ION_MODE]" \
                   || log_warn "Enrichment + Sankey issues [$CURRENT_ION_MODE]"
}

# ═══════════════════════════════════════════════════════════════════════════════
# ⑪ MACHINE LEARNING  (RF · GBM · SVM · LASSO · SHAP-style · ROC)
# ═══════════════════════════════════════════════════════════════════════════════

run_ml_metabolites() {
    log_step "⑪ Machine learning  [$CURRENT_ION_MODE]  (RF · GBM · SVM · LASSO · ROC)"

    cat > "$TEMP_DIR/ml_metabolites.R" << 'REOF'
# ══════════════════════════════════════════════════════════════════════════════
# Machine Learning — RF / GBM / SVM / LASSO
# SHAP-style importance · ROC curves · Confusion matrix
# ══════════════════════════════════════════════════════════════════════════════
options(warn = 1)
suppressPackageStartupMessages({
    library(ggplot2); library(dplyr); library(tidyr); library(ggrepel)
    library(caret); library(randomForest); library(pROC); library(scales)
    library(ComplexHeatmap); library(circlize); library(cowplot)
    library(RColorBrewer)
})

pal <- c("#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F",
         "#8491B4","#91D1C2","#DC0000","#7E6148","#B09C85",
         "#E18727","#0072B5","#20854E")

theme_nature <- function(base_size = 11) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      text          = element_text(colour = "grey15"),
      plot.title    = element_text(size = rel(1.1), face = "bold",
                                   hjust = 0.5, margin = margin(b = 6)),
      plot.subtitle = element_text(size = rel(0.82), hjust = 0.5,
                                   colour = "grey40", margin = margin(b = 8)),
      axis.title    = element_text(size = rel(0.95), face = "bold"),
      axis.text     = element_text(size = rel(0.82), colour = "grey30"),
      axis.line     = element_line(linewidth = 0.4, colour = "grey30"),
      legend.title  = element_text(size = rel(0.88), face = "bold"),
      legend.text   = element_text(size = rel(0.8)),
      panel.grid.major = element_line(colour = "grey93", linewidth = 0.2),
      plot.margin   = margin(10, 10, 6, 6)
    )
}

out_dir    <- Sys.getenv("OUTPUT_DIR",     "metab_results")
meta_file  <- Sys.getenv("META_FILE",      "metab_samples.txt")
ion_label  <- Sys.getenv("ION_MODE_LABEL", "positive")
ion_tag    <- ifelse(ion_label == "positive", "ESI+", "ESI\u2212")
n_feat_max <- as.integer(Sys.getenv("ML_N_FEATURES", "50"))

fig_dir    <- file.path(out_dir, "publication_figures")
ml_dir     <- file.path(out_dir, "machine_learning")

meta <- read.delim(meta_file, stringsAsFactors = FALSE)
ft   <- read.csv(file.path(out_dir, "normalised",
                            "feature_table_log2_PQN.csv"),
                  stringsAsFactors = FALSE)
ann  <- read.csv(file.path(out_dir, "identification",
                            "metabolite_annotations.csv"),
                  stringsAsFactors = FALSE)

sample_cols <- meta$sample_id[meta$sample_id %in% colnames(ft)]
X   <- as.matrix(t(ft[, sample_cols]))
X[!is.finite(X)] <- 0
# Remove zero-variance features
X   <- X[, apply(X, 2, var) > 0]
Y   <- factor(meta$group[match(rownames(X), meta$sample_id)])

set.seed(2024)

# ── Feature pre-selection by VIP or variance ───────────────────────────────
vip_file <- list.files(file.path(out_dir, "oplsda"),
                        pattern = "_VIP_scores\\.csv$",
                        full.names = TRUE)
if (length(vip_file) > 0) {
  vip_df <- read.csv(vip_file[1])
  top_feats <- head(vip_df$feature_id[order(-vip_df$vip)], n_feat_max)
} else {
  vars      <- apply(X, 2, var)
  top_feats <- names(sort(vars, decreasing = TRUE))[1:min(n_feat_max, ncol(X))]
}
top_feats <- intersect(top_feats, colnames(X))
X_sel     <- X[, top_feats, drop = FALSE]

# ── Cross-validation setup ────────────────────────────────────────────────
ctrl <- trainControl(
  method          = "cv",
  number          = min(5, nrow(X_sel)),
  classProbs      = TRUE,
  summaryFunction = multiClassSummary,
  savePredictions = "final",
  verboseIter     = FALSE
)

# ── Train models ─────────────────────────────────────────────────────────────
models_trained <- list()
perf_rows      <- list()

# 1) Random Forest
tryCatch({
  cat("Training Random Forest …\n")
  rf_m <- train(x = X_sel, y = Y, method = "rf",
                metric = "Accuracy", trControl = ctrl,
                tuneGrid = expand.grid(mtry = floor(sqrt(ncol(X_sel)))))
  models_trained[["RF"]] <- rf_m
  cv_mean <- mean(rf_m$resample$Accuracy, na.rm = TRUE)
  perf_rows[["RF"]] <- data.frame(Model="RF", CV_mean=cv_mean,
                                    Train=NA, Test=NA)
  cat("  RF CV accuracy:", round(cv_mean, 3), "\n")
}, error = function(e) cat("RF failed:", conditionMessage(e), "\n"))

# 2) Gradient Boosting (GBM)
tryCatch({
  cat("Training GBM …\n")
  if (requireNamespace("gbm", quietly = TRUE)) {
    gbm_m <- train(x = X_sel, y = Y, method = "gbm",
                   metric = "Accuracy", trControl = ctrl,
                   verbose = FALSE,
                   tuneGrid = expand.grid(n.trees=100, interaction.depth=3,
                                           shrinkage=0.1, n.minobsinnode=5))
    models_trained[["GBM"]] <- gbm_m
    cv_mean <- mean(gbm_m$resample$Accuracy, na.rm = TRUE)
    perf_rows[["GBM"]] <- data.frame(Model="GBM", CV_mean=cv_mean,
                                      Train=NA, Test=NA)
    cat("  GBM CV accuracy:", round(cv_mean, 3), "\n")
  }
}, error = function(e) cat("GBM failed:", conditionMessage(e), "\n"))

# 3) SVM (Radial)
tryCatch({
  cat("Training SVM …\n")
  if (requireNamespace("kernlab", quietly = TRUE)) {
    svm_m <- train(x = X_sel, y = Y, method = "svmRadial",
                   metric = "Accuracy", trControl = ctrl,
                   tuneGrid = expand.grid(C = c(0.1, 1, 10), sigma = 0.01))
    models_trained[["SVM"]] <- svm_m
    cv_mean <- mean(svm_m$resample$Accuracy, na.rm = TRUE)
    perf_rows[["SVM"]] <- data.frame(Model="SVM", CV_mean=cv_mean,
                                      Train=NA, Test=NA)
    cat("  SVM CV accuracy:", round(cv_mean, 3), "\n")
  }
}, error = function(e) cat("SVM failed:", conditionMessage(e), "\n"))

# 4) LASSO
tryCatch({
  cat("Training LASSO …\n")
  if (requireNamespace("glmnet", quietly = TRUE)) {
    ls_m <- train(x = X_sel, y = Y, method = "glmnet",
                  metric = "Accuracy", trControl = ctrl,
                  tuneGrid = expand.grid(alpha = 1,
                                          lambda = 10^seq(-4, 0, length=20)))
    models_trained[["LASSO"]] <- ls_m
    cv_mean <- mean(ls_m$resample$Accuracy, na.rm = TRUE)
    perf_rows[["LASSO"]] <- data.frame(Model="LASSO", CV_mean=cv_mean,
                                        Train=NA, Test=NA)
    cat("  LASSO CV accuracy:", round(cv_mean, 3), "\n")
  }
}, error = function(e) cat("LASSO failed:", conditionMessage(e), "\n"))

# ── Feature importance (Random Forest) ───────────────────────────────────────
if ("RF" %in% names(models_trained)) {
  imp_df <- data.frame(
    feature_id = rownames(importance(models_trained$RF$finalModel)),
    importance  = importance(models_trained$RF$finalModel)[, "MeanDecreaseGini"]
  ) %>%
    arrange(desc(importance)) %>%
    left_join(ann %>% select(feature_id, matched_name, metabolite_class),
              by = "feature_id") %>%
    mutate(label = ifelse(!is.na(matched_name) & matched_name != "",
                           substr(matched_name, 1, 35), feature_id))

  write.csv(imp_df, file.path(ml_dir, "feature_importance.csv"),
            row.names = FALSE)

  # ── SHAP-style importance bar ──────────────────────────────────────────
  top20 <- head(imp_df, 20)
  top20$label <- factor(top20$label, levels = rev(top20$label))
  top20$tier  <- cut(rank(-top20$importance),
                      breaks = c(0, 5, 10, 20),
                      labels = c("Top 5","Top 10","Top 20"))

  pi <- ggplot(top20, aes(importance, label, fill = tier)) +
    geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.1f", importance)),
              hjust = -0.15, size = 2.5, colour = "grey30") +
    scale_fill_manual(
      values = c("Top 5"="#E64B35","Top 10"="#3C5488","Top 20"="#4DBBD5")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = "Mean Decrease Gini  (RF importance)",
         y = NULL, fill = "Tier",
         title    = paste0("Key Metabolites — ML Importance  [", ion_tag, "]"),
         subtitle = "Random Forest  \u2022  top 20 features") +
    theme_nature() +
    theme(axis.text.y = element_text(size = 7.5))
  ggsave(file.path(fig_dir, "ML_key_metabolites.pdf"),
         pi, width = 9, height = 7, dpi = 300)

  # ── Top-feature heatmap (top 30 × all samples) ────────────────────────
  top30_ids <- head(imp_df$feature_id, min(30, nrow(imp_df)))
  top30_ids <- intersect(top30_ids, colnames(X_sel))
  if (length(top30_ids) >= 2) {
    mat_ml <- t(X_sel[, top30_ids])
    mat_ml <- t(scale(t(mat_ml)))
    rl <- imp_df$label[match(rownames(mat_ml), imp_df$feature_id)]
    rl[is.na(rl)] <- rownames(mat_ml)[is.na(rl)]

    col_ann_ml <- HeatmapAnnotation(
      Group = meta$group[match(colnames(mat_ml), meta$sample_id)],
      col   = list(Group = setNames(
        pal[seq_along(unique(meta$group))],
        unique(meta$group))),
      annotation_name_gp = gpar(fontsize = 9, fontface = "bold"),
      simple_anno_size   = unit(4, "mm"))

    col_fun <- colorRamp2(seq(-2.5, 2.5, length.out = 11),
                           rev(brewer.pal(11, "RdYlBu")))
    ht_ml <- Heatmap(mat_ml,
                     name = "Z-score", col = col_fun,
                     row_labels = rl,
                     top_annotation = col_ann_ml,
                     row_names_gp   = gpar(fontsize = 6.5),
                     column_names_gp = gpar(fontsize = 7.5),
                     cluster_rows    = TRUE, cluster_columns = TRUE,
                     column_title    = paste0(
                       "ML Top Features Heatmap  [", ion_tag, "]"),
                     column_title_gp = gpar(fontsize = 11, fontface = "bold"),
                     border = TRUE, rect_gp = gpar(col = NA))
    pdf(file.path(fig_dir, "ML_feature_heatmap.pdf"),
        width = 10, height = max(6, length(top30_ids) * 0.28))
    draw(ht_ml, padding = unit(c(5, 5, 5, 12), "mm"))
    dev.off()
  }
}

# ── Model comparison bar ──────────────────────────────────────────────────────
perf <- bind_rows(perf_rows)
if (nrow(perf) >= 1) {
  write.csv(perf, file.path(ml_dir, "model_performance.csv"), row.names=FALSE)
  pl <- ggplot(perf, aes(Model, CV_mean, fill = Model)) +
    geom_col(width = 0.55, colour = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.3f", CV_mean)),
              vjust = -0.5, size = 3, colour = "grey20") +
    scale_fill_manual(values = pal[1:nrow(perf)]) +
    scale_y_continuous(limits = c(0, 1.05),
                       labels = percent_format()) +
    labs(x = NULL, y = "CV Accuracy",
         title    = paste0("Model Performance — CV Accuracy  [", ion_tag, "]"),
         subtitle = "5-fold cross-validation") +
    theme_nature() + theme(legend.position = "none")
  ggsave(file.path(fig_dir, "ML_model_comparison.pdf"),
         pl, width = 6, height = 5, dpi = 300)
}

# ── ROC curves ────────────────────────────────────────────────────────────────
if ("RF" %in% names(models_trained)) {
  tryCatch({
    pred_all <- models_trained$RF$pred
    lvls     <- levels(Y)
    roc_df   <- data.frame()
    for (cls in lvls) {
      if (!cls %in% colnames(pred_all)) next
      roc_obj <- roc(as.integer(pred_all$obs == cls),
                      as.numeric(pred_all[[cls]]),
                      quiet = TRUE)
      auc_val <- as.numeric(auc(roc_obj))
      sp_df   <- data.frame(
        specificity = roc_obj$specificities,
        sensitivity = roc_obj$sensitivities,
        class       = paste0(cls, "  (AUC=", round(auc_val, 3), ")")
      )
      roc_df <- rbind(roc_df, sp_df)
    }
    if (nrow(roc_df) > 0) {
      pr <- ggplot(roc_df, aes(1 - specificity, sensitivity, colour = class)) +
        geom_line(linewidth = 0.9, alpha = 0.9) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                    colour = "grey60", linewidth = 0.5) +
        scale_colour_manual(values = pal[1:length(unique(roc_df$class))]) +
        labs(x        = "1 \u2212 Specificity  (FPR)",
             y        = "Sensitivity  (TPR)",
             colour   = "Class  (AUC)",
             title    = paste0("ROC Curves — RF  [", ion_tag, "]"),
             subtitle = "OVR cross-validation predictions") +
        coord_equal() +
        theme_nature() +
        theme(legend.position = c(0.72, 0.25),
              legend.background = element_rect(fill = alpha("white", 0.85)))
      ggsave(file.path(fig_dir, "ML_ROC_metab.pdf"),
             pr, width = 6, height = 5.5, dpi = 300)
    }
  }, error = function(e) cat("ROC failed:", conditionMessage(e), "\n"))
}

# ── Confusion matrix tile plot ────────────────────────────────────────────────
if ("RF" %in% names(models_trained)) {
  tryCatch({
    pred_all <- models_trained$RF$pred
    cm       <- table(pred_all$pred, pred_all$obs)
    cm_df    <- as.data.frame(cm)
    names(cm_df) <- c("Predicted","Actual","Freq")
    cm_df$Freq_n <- cm_df$Freq / tapply(cm_df$Freq, cm_df$Actual, sum)[as.character(cm_df$Actual)]

    pc <- ggplot(cm_df, aes(Actual, Predicted, fill = Freq_n)) +
      geom_tile(colour = "white", linewidth = 0.5) +
      geom_text(aes(label = Freq), size = 4, fontface = "bold",
                colour = ifelse(cm_df$Freq_n > 0.5, "white", "grey15")) +
      scale_fill_gradientn(
        colours = c("#F7FBFF","#9ECAE1","#3182BD","#08519C"),
        name    = "Normalised\ncount", limits = c(0, 1)) +
      labs(x = "Actual", y = "Predicted",
           title    = paste0("Confusion Matrix — RF  [", ion_tag, "]"),
           subtitle = "Cross-validation out-of-fold predictions") +
      coord_equal() +
      theme_nature()
    ggsave(file.path(fig_dir, "ML_confusion_metab.pdf"),
           pc, width = 5.5, height = 5, dpi = 300)
  }, error = function(e) cat("Confusion matrix failed:", conditionMessage(e), "\n"))
}

cat("Machine learning complete\n")
REOF

    OUTPUT_DIR="$OUTPUT_DIR" META_FILE="$META_FILE" \
    ION_MODE_LABEL="$ION_MODE_LABEL" ML_N_FEATURES="$ML_N_FEATURES" \
        Rscript "$TEMP_DIR/ml_metabolites.R" \
        > "$LOG_DIR/ml/ml.log" 2>&1
    [[ $? -eq 0 ]] && log_info "ML done [$CURRENT_ION_MODE]" \
                   || log_warn "ML issues [$CURRENT_ION_MODE]"
}

# ═══════════════════════════════════════════════════════════════════════════════
# ⑫ INTEGRATED COMPOSITE FIGURE  (Nature main-figure layout)
# ═══════════════════════════════════════════════════════════════════════════════

run_integrated_figure() {
    log_step "⑫ Composite publication figure  [$CURRENT_ION_MODE]"

    cat > "$TEMP_DIR/composite_figure.R" << 'REOF'
# ══════════════════════════════════════════════════════════════════════════════
# Composite main figure  —  Nature / Science / Cell layout
# Panels: a PCA · b Volcano · c OPLS-DA VIP · d Enrichment bubble ·
#         e ML importance · f Model comparison / ROC
# ══════════════════════════════════════════════════════════════════════════════
options(warn = 1)
suppressPackageStartupMessages({
    library(ggplot2); library(dplyr); library(ggrepel)
    library(cowplot); library(RColorBrewer); library(tidyr)
})

pal <- c("#006D77","#83C5BE","#EDF6F9","#FFDDD2","#E29578",
         "#264653","#2A9D8F","#E9C46A","#F4A261","#E76F51",
         "#287271","#489FB5","#82C0CC","#BCD4E6","#A7C4C2","#D4A373")

theme_comp <- function(base_size = 9) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      text          = element_text(colour = "grey15"),
      plot.title    = element_text(size = rel(1.05), face = "bold",
                                   hjust = 0, margin = margin(b = 3)),
      axis.title    = element_text(size = rel(0.9), face = "bold"),
      axis.text     = element_text(size = rel(0.8), colour = "grey30"),
      axis.line     = element_line(linewidth = 0.35, colour = "grey30"),
      axis.ticks    = element_line(linewidth = 0.28, colour = "grey30"),
      legend.title  = element_text(size = rel(0.82), face = "bold"),
      legend.text   = element_text(size = rel(0.75)),
      legend.key.size = unit(3, "mm"),
      panel.grid.major = element_line(colour = "grey93", linewidth = 0.18),
      plot.margin   = margin(4, 6, 4, 4)
    )
}

out_dir   <- Sys.getenv("OUTPUT_DIR",     "metab_results")
meta_file <- Sys.getenv("META_FILE",      "metab_samples.txt")
ion_label <- Sys.getenv("ION_MODE_LABEL", "positive")
ion_tag   <- ifelse(ion_label == "positive", "ESI+", "ESI\u2212")

fig_dir   <- file.path(out_dir, "publication_figures")
meta      <- read.delim(meta_file, stringsAsFactors = FALSE)
ft        <- read.csv(file.path(out_dir, "normalised",
                                 "feature_table_log2_PQN.csv"),
                       stringsAsFactors = FALSE)

blank <- ggplot() + theme_void() +
  annotate("text", x=0.5, y=0.5, label="(data unavailable)", size=3,
           colour="grey60")

# ── Panel a: PCA ─────────────────────────────────────────────────────────────
sample_cols <- meta$sample_id[meta$sample_id %in% colnames(ft)]
pA <- blank
if (length(sample_cols) >= 3) {
  mat <- t(ft[, sample_cols]); mat[!is.finite(mat)] <- 0
  cv  <- apply(mat, 2, var)
  mat <- mat[, is.finite(cv) & cv > 0, drop = FALSE]
  if (ncol(mat) >= 2) {
    pca_try <- tryCatch(prcomp(mat, center=TRUE, scale.=TRUE),
                        error = function(e) { message("Composite PCA: ", conditionMessage(e)); NULL })
    if (!is.null(pca_try)) {
      ve     <- summary(pca_try)$importance[2,] * 100
      pca_df <- data.frame(pca_try$x[,1:2], sample_id = rownames(mat))
      pca_df <- merge(pca_df, meta, by="sample_id")
      ng     <- length(unique(pca_df$group))
      pA <- ggplot(pca_df, aes(PC1, PC2, fill=group)) +
        stat_ellipse(aes(colour=group), level=0.95, linewidth=0.4,
                     linetype="longdash", show.legend=FALSE) +
        geom_point(size=3, shape=21, stroke=0.5, colour="white") +
        scale_fill_manual(values=pal[1:ng]) +
        scale_colour_manual(values=pal[1:ng]) +
        labs(x=sprintf("PC1 (%.1f%%)", ve[1]),
             y=sprintf("PC2 (%.1f%%)", ve[2]),
             title=paste0("a   PCA  [", ion_tag, "]"), fill="Group") +
        theme_comp()
    }
  }
}

# ── Panel b: Volcano (first comparison) ──────────────────────────────────────
diff_files <- list.files(file.path(out_dir, "differential"),
                          pattern = "_results\\.csv$", full.names=TRUE)
if (length(diff_files) > 0) {
  res <- read.csv(diff_files[1], stringsAsFactors=FALSE)
  res$nlp    <- -log10(pmax(res$p_value, 1e-300))
  res$status <- factor(res$status, levels=c("Down","NS","Up"))
  top_v <- res %>% filter(status != "NS") %>%
    mutate(label=ifelse(!is.na(matched_name) & matched_name != "",
                         matched_name, feature_id)) %>%
    arrange(padj) %>% head(8)
  pB <- ggplot(res, aes(log2FC, nlp, colour=status)) +
    geom_point(alpha=0.4, size=0.9) +
    geom_point(data=top_v, size=1.8) +
    geom_text_repel(data=top_v, aes(label=label), size=1.8,
                    max.overlaps=12, segment.size=0.2, colour="grey20") +
    scale_colour_manual(values=c("Down"="#3C5488","NS"="#C8C8C8",
                                  "Up"="#E64B35")) +
    geom_vline(xintercept=c(-1,1), linetype="dashed",
               colour="grey55", linewidth=0.3) +
    geom_hline(yintercept=-log10(0.05), linetype="dashed",
               colour="grey55", linewidth=0.3) +
    labs(x=expression(log[2]~FC),
         y=expression(-log[10]~italic(P)),
         title=paste0("b   Volcano  [", ion_tag, "]"), colour="") +
    theme_comp() + theme(legend.position="none")
} else { pB <- blank + labs(title="b   Volcano") }

# ── Panel c: OPLS-DA VIP (top 15, first comparison) ──────────────────────────
vip_files <- list.files(file.path(out_dir, "oplsda"),
                         pattern="_VIP_scores\\.csv$", full.names=TRUE)
if (length(vip_files) > 0) {
  vip_df <- read.csv(vip_files[1])
  top15v <- head(vip_df %>% filter(sig) %>% arrange(desc(vip)), 15)
  top15v$label <- factor(top15v$label, levels=rev(top15v$label))
  pC <- ggplot(top15v, aes(vip, label, fill=vip)) +
    geom_col(width=0.65, colour="white", linewidth=0.25) +
    scale_fill_gradient(low="#4DBBD5", high="#E64B35",
                         name="VIP") +
    geom_vline(xintercept=1, linetype="dashed", colour="grey50",
               linewidth=0.4) +
    labs(x="VIP Score", y=NULL,
         title=paste0("c   OPLS-DA VIP  [", ion_tag, "]")) +
    theme_comp() +
    theme(axis.text.y=element_text(size=6), legend.position="none")
} else { pC <- blank + labs(title="c   OPLS-DA VIP") }

# ── Panel d: Enrichment bubble (first comparison) ─────────────────────────────
enr_files <- list.files(file.path(out_dir, "enrichment"),
                         pattern="_enrichment\\.csv$", full.names=TRUE)
if (length(enr_files) > 0) {
  enr <- read.csv(enr_files[1])
  top10e <- head(enr, 10)
  top10e$Pathway <- factor(top10e$Pathway, levels=rev(top10e$Pathway))
  pD <- ggplot(top10e, aes(RichFactor, Pathway)) +
    geom_point(aes(size=Count, colour=nlp)) +
    scale_colour_gradientn(
      colours=c("#FFF5F0","#FC9272","#E64B35","#A50F15"),
      name=expression(-log[10]~P)) +
    scale_size_continuous(range=c(2,7), name="Count") +
    labs(x="Rich Factor", y=NULL,
         title=paste0("d   Enrichment  [", ion_tag, "]")) +
    theme_comp()
} else { pD <- blank + labs(title="d   Enrichment") }

# ── Panel e: ML feature importance ────────────────────────────────────────────
imp_path <- file.path(out_dir, "machine_learning", "feature_importance.csv")
if (file.exists(imp_path)) {
  imp <- read.csv(imp_path)
  top12 <- head(imp, min(12, nrow(imp)))
  top12$label <- factor(top12$label, levels=rev(top12$label))
  top12$tier  <- cut(seq_len(nrow(top12)),
                      breaks=c(0,4,8,12),
                      labels=c("Top","Mid","Other"))
  pE <- ggplot(top12, aes(importance, label, fill=tier)) +
    geom_col(width=0.6, colour="white", linewidth=0.25) +
    scale_fill_manual(values=c("Top"="#E64B35","Mid"="#3C5488",
                                "Other"="#4DBBD5")) +
    labs(x="Importance", y=NULL, fill="",
         title=paste0("e   Key Metabolites  [", ion_tag, "]")) +
    theme_comp() +
    theme(axis.text.y=element_text(size=5.5), legend.position="none")
} else { pE <- blank + labs(title="e   Key Metabolites") }

# ── Panel f: Model performance ────────────────────────────────────────────────
perf_path <- file.path(out_dir, "machine_learning", "model_performance.csv")
if (file.exists(perf_path)) {
  perf <- read.csv(perf_path)
  pF <- ggplot(perf, aes(Model, CV_mean, fill=Model)) +
    geom_col(width=0.55, colour="white", linewidth=0.35) +
    geom_text(aes(label=sprintf("%.3f", CV_mean)),
              vjust=-0.4, size=2.5, colour="grey20") +
    scale_fill_manual(values=pal[1:nrow(perf)]) +
    scale_y_continuous(limits=c(0, 1.1),
                       labels=scales::percent_format()) +
    labs(x=NULL, y="CV Accuracy",
         title=paste0("f   Model Accuracy  [", ion_tag, "]")) +
    theme_comp() + theme(legend.position="none",
                          axis.text.x=element_text(angle=15, hjust=1))
} else { pF <- blank + labs(title="f   Model Accuracy") }

# ── Assemble 3 × 2 composite ──────────────────────────────────────────────────
top_row    <- plot_grid(pA, pB, ncol=2, align="hv",
                         rel_widths=c(1.1, 1))
mid_row    <- plot_grid(pC, pD, ncol=2, align="hv")
bottom_row <- plot_grid(pE, pF, ncol=2, align="hv",
                         rel_widths=c(1.2, 0.8))

composite <- plot_grid(top_row, mid_row, bottom_row,
                        nrow=3, rel_heights=c(1, 0.9, 0.85))

# Title strip
title_strip <- ggdraw() +
  draw_label(
    paste0("Fungal Metabolome — Comprehensive Analysis  [", ion_tag, "]"),
    fontface="bold", size=13, x=0.5, y=0.5)

final_fig <- plot_grid(title_strip, composite, ncol=1,
                        rel_heights=c(0.06, 1))

ggsave(file.path(fig_dir, "COMPOSITE_main_figure.pdf"),
       final_fig, width=14, height=16, dpi=300)
ggsave(file.path(fig_dir, "COMPOSITE_main_figure.png"),
       final_fig, width=14, height=16, dpi=300)
cat("Composite figure saved\n")
REOF

    OUTPUT_DIR="$OUTPUT_DIR" META_FILE="$META_FILE" \
    ION_MODE_LABEL="$ION_MODE_LABEL" \
        Rscript "$TEMP_DIR/composite_figure.R" \
        > "$LOG_DIR/statistics/composite.log" 2>&1
    [[ $? -eq 0 ]] && log_info "Composite figure done [$CURRENT_ION_MODE]" \
                   || log_warn "Composite figure issues [$CURRENT_ION_MODE]"
}

# ═══════════════════════════════════════════════════════════════════════════════
# DEPENDENCY CHECK
# ═══════════════════════════════════════════════════════════════════════════════

check_dependencies() {
    log_step "Checking R and Python dependencies"
    local missing=0

    # R packages
    local r_pkgs=(ggplot2 dplyr ggrepel ggalluvial ropls pheatmap
                  ComplexHeatmap circlize cowplot RColorBrewer scales tidyr
                  caret randomForest pROC gbm kernlab glmnet)
    for pkg in "${r_pkgs[@]}"; do
        if ! Rscript -e "library($pkg)" &>/dev/null 2>&1; then
            log_warn "R package missing: $pkg"
            missing=1
        fi
    done

    # Python packages
    local py_pkgs=(pandas numpy sklearn matplotlib seaborn)
    for pkg in "${py_pkgs[@]}"; do
        if ! python3 -c "import $pkg" &>/dev/null 2>&1; then
            log_warn "Python package missing: $pkg"
            missing=1
        fi
    done

    if [[ $missing -eq 1 ]]; then
        log_warn "Some packages missing. Install with:"
        cat << 'INSTALL'
  R (CRAN):
    install.packages(c("ggplot2","dplyr","ggrepel","ggalluvial","cowplot",
                       "pheatmap","RColorBrewer","scales","tidyr","caret",
                       "randomForest","pROC","gbm","kernlab","glmnet"))
  R (Bioconductor):
    BiocManager::install(c("ropls","ComplexHeatmap","circlize"))
  Python:
    pip install pandas numpy scikit-learn matplotlib seaborn pyopenms pymzml
INSTALL
        # Auto-continue in non-interactive mode (CI/pipeline)
        if [[ -t 0 ]]; then
            read -rp "Continue anyway? [y/N] " -n 1
            echo
            [[ ! $REPLY =~ ^[Yy]$ ]] && exit 1
        else
            log_warn "Non-interactive mode — continuing despite missing packages"
        fi
    else
        log_info "All dependencies satisfied"
    fi
}

# ═══════════════════════════════════════════════════════════════════════════════
# RUN SINGLE ION MODE  (all steps ① – ⑫)
# ═══════════════════════════════════════════════════════════════════════════════

run_ion_mode_pipeline() {
    local mode="$1"
    local label
    [[ "$mode" == "pos" ]] && label="POSITIVE  (ESI+)" || label="NEGATIVE  (ESI−)"

    echo ""
    echo -e "${BLUE}┏━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━┓${NC}"
    echo -e "${BLUE}┃   ION MODE :  $label                          ┃${NC}"
    echo -e "${BLUE}┗━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━┛${NC}"
    echo ""

    set_mode_dirs "$mode"

    create_directories

    # Each step is gated by should_run_step so --step / --from-step take effect.
    should_run_step metadata     && generate_sample_metadata
    should_run_step convert      && convert_to_mzml
    should_run_step features     && run_feature_detection
    should_run_step identify     && run_metabolite_identification
    should_run_step normalise    && run_normalisation
    should_run_step diagnostics  && run_data_diagnostics
    should_run_step pca          && run_pca_analysis
    should_run_step oplsda       && run_oplsda_analysis
    should_run_step differential && run_differential_analysis
    should_run_step enrichment   && run_metabolite_enrichment
    should_run_step ml           && run_ml_metabolites
    should_run_step composite    && run_integrated_figure

    log_info "Cleaning temp files for [$mode] …"
    # Keep temp R/Python scripts for reproducibility; delete only large intermediate files
    find "$TEMP_DIR" -name "*.log" -delete 2>/dev/null || true
}

# ═══════════════════════════════════════════════════════════════════════════════
# ANALYSIS REPORT
# ═══════════════════════════════════════════════════════════════════════════════

generate_report() {
    log_step "Generating analysis report"
    local modes_str="${DETECTED_MODES[*]}"

    cat > "${BASE_OUTPUT_DIR}/ANALYSIS_REPORT.txt" << REPORT_EOF
╔══════════════════════════════════════════════════════════════════════════════╗
║  FUNGAL METABOLOMICS ANALYSIS REPORT  v4.0                                 ║
║  Pipeline date: $(date '+%Y-%m-%d %H:%M:%S')                               ║
╚══════════════════════════════════════════════════════════════════════════════╝

CONFIGURATION
  Raw data dir    : $RAW_DIR
  Spectral DBs    : $DB_DIR
  Ion modes       : ${modes_str}
  File naming     : pos-<Group>-<Rep>.mzML   (positive, ESI+)
                    neg-<Group>-<Rep>.mzML   (negative, ESI−)
                    wiff/wiff2 auto-converted via ProteoWizard
  Mass error (ppm): $MASS_ERROR_PPM
  FDR cutoff      : $PADJ_CUTOFF
  |log₂FC| cutoff : $LOG2FC_CUTOFF
  VIP cutoff      : $VIP_CUTOFF
  ML features     : $ML_N_FEATURES
  Threads         : $THREADS

PIPELINE STEPS (per ion mode)
  ①  Input detection + sample metadata
  ②  wiff/wiff2 → mzML  (ProteoWizard; skipped if already mzML)
  ③  Feature detection & alignment      (pyOpenMS / pymzml)
  ④  Metabolite identification          (GNPS · MassBank · HMDB · LipidBlast)
  ⑤  Normalisation                      (TIC · median · PQN · log₂-PQN · Pareto)
  ⑥  PCA                                (2-D · PC1×PC3 · scree · loadings biplot)
  ⑦  OPLS-DA                            (scores · S-plot · permutation · VIP)
  ⑧  Differential analysis             (volcano · ComplexHeatmap · box plots)
  ⑨  Pathway enrichment + Sankey        (hypergeometric · ggalluvial)
  ⑩  Machine learning                   (RF · GBM · SVM · LASSO · ROC)
  ⑪  Composite publication figure       (6-panel Nature layout)

OUTPUT TREE  ($BASE_OUTPUT_DIR/)
  pos/ | neg/
    features/              feature_table_raw.csv · annotated.csv
    identification/        metabolite_annotations.csv
    normalised/            TIC / median / PQN / log2_PQN / pareto_scaled
    pca/                   PCA_scores.csv
    oplsda/                VIP_scores.csv per comparison
    differential/          results + significant per comparison
    enrichment/            hypergeometric enrichment tables
    sankey/                Sankey input data
    machine_learning/      feature_importance.csv · model_performance.csv
    publication_figures/   ★ All PDFs + PNGs ★

PUBLICATION FIGURES  (per mode)
  PCA_metabolomics.pdf          PCA_PC1xPC3.pdf
  PCA_scree.pdf                 PCA_loadings.pdf
  OPLSDA_score_*.pdf            OPLSDA_Splot_*.pdf
  OPLSDA_permutation_*.pdf      OPLSDA_VIP_bar_*.pdf
  volcano_metab_*.pdf           heatmap_metab_*.pdf
  boxplot_panel_*.pdf           metabolite_class_donut.pdf
  enrichment_bubble_*.pdf       enrichment_lollipop_*.pdf
  enrichment_heatmap_all.pdf    sankey_metab_*.pdf
  ML_key_metabolites.pdf        ML_feature_heatmap.pdf
  ML_model_comparison.pdf       ML_ROC_metab.pdf
  ML_confusion_metab.pdf        COMPOSITE_main_figure.pdf

COLOUR PALETTE  (Nature / Science / Cell)
  #E64B35  Vermilion    #4DBBD5  Cerulean    #00A087  Jade
  #3C5488  Indigo       #F39B7F  Peach       #8491B4  Slate
  #91D1C2  Seafoam      #DC0000  Scarlet     #7E6148  Umber
  #B09C85  Sand         #E18727  Tangerine   #0072B5  Ocean
  #20854E  Forest       #BC3C29  Brick       #6F99AD  Storm

R PACKAGES
  ggplot2, dplyr, ggrepel, ggalluvial, ropls, pheatmap,
  ComplexHeatmap, circlize, cowplot, RColorBrewer, scales, tidyr,
  caret, randomForest, pROC, gbm, kernlab, glmnet

PYTHON PACKAGES
  pandas, numpy, scikit-learn, matplotlib, seaborn,
  pyopenms (preferred), pymzml (fallback)

══════════════════════════════════════════════════════════════════════════════
REPORT_EOF

    cat "${BASE_OUTPUT_DIR}/ANALYSIS_REPORT.txt"
    log_info "Report → ${BASE_OUTPUT_DIR}/ANALYSIS_REPORT.txt"
}

# ═══════════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════════

main() {
    parse_args "$@"

    echo ""
    echo -e "${PURPLE}╔══════════════════════════════════════════════════════════════════════╗${NC}"
    echo -e "${PURPLE}║   FUNGAL  METABOLOMICS  ANALYSIS  PIPELINE   v4.1                  ║${NC}"
    echo -e "${PURPLE}║   Dual Ion-Mode · mzML-native · .wiff/wiff2 auto-convert            ║${NC}"
    echo -e "${PURPLE}║   Nature / Science / Cell publication figures                       ║${NC}"
    echo -e "${PURPLE}╚══════════════════════════════════════════════════════════════════════╝${NC}"
    echo ""

    if [[ -n "$RUN_STEP" ]]; then
        log_info "Running single step: $RUN_STEP"
    elif [[ -n "$FROM_STEP" ]]; then
        log_info "Resuming from step: $FROM_STEP"
    fi
    log_info "Feature detector: $FEATURE_DETECTOR  (min features: $MIN_FEATURES)"

    # detect_ion_modes is required for downstream loops; always run.
    detect_ion_modes
    display_config
    check_dependencies

    log_info "Starting pipeline …"
    mkdir -p "$BASE_OUTPUT_DIR"

    for mode in "${DETECTED_MODES[@]}"; do
        run_ion_mode_pipeline "$mode"
    done

    should_run_step report && generate_report

    echo ""
    echo -e "${GREEN}══════════════════════════════════════════════════════════════════════${NC}"
    log_info "PIPELINE COMPLETED SUCCESSFULLY"
    echo -e "${GREEN}══════════════════════════════════════════════════════════════════════${NC}"
    echo ""
    echo "  Ion modes processed : ${DETECTED_MODES[*]}"
    for mode in "${DETECTED_MODES[@]}"; do
        lbl="ESI−"
        [[ "$mode" == "pos" ]] && lbl="ESI+"
        echo "  Output [$lbl]   : ${BASE_OUTPUT_DIR}/${mode}/"
        echo "  Figures [$lbl]  : ${BASE_OUTPUT_DIR}/${mode}/publication_figures/"
    done
    echo "  Report              : ${BASE_OUTPUT_DIR}/ANALYSIS_REPORT.txt"
    echo ""
}

main "$@"
