#!/bin/bash
################################################################################
# Comprehensive Fungal Transcriptome Analysis Pipeline  v3.2
# - Stepwise execution (--step, --from, --to, --list)
# - Academic journal color palettes (Nature, Science, Cell, Coastal)
# - Integrated EggNOG enrichment, advanced ML, exploratory stage-wise
#   association analysis (NOT survival analysis), ceRNA network,
#   consensus clustering, WGCNA, and RNA processing analyses
# Date: 2026-04-26
#
# ── v3.2 changes ──────────────────────────────────────────────────────────────
#   1. New "coastal" custom color palette ("Coastal Soft Waves · Fresh Natural")
#      built from the user-supplied palette figure (4 base hues) plus a
#      blue/rose diverging pair for heatmaps.  Select with --palette coastal.
#   2. featureCounts (Step 6) now auto-detects GTF vs GFF/GFF3 annotation
#      formats and resolves the feature type (-t: exon/CDS/...) and grouping
#      attribute (-g: gene_id/Parent/ID/...) accordingly.  Overridable via
#      FC_FORMAT / FC_FEATURE_TYPE / FC_ATTRIBUTE_TYPE.
#   3. Sankey diagrams (Step 20) rebuilt as publication-grade flow plots:
#      throughput-proportional node heights, true filled ribbons, barycentre
#      crossing-reduction, source-coloured flows, plus a companion
#      Sankey + enrichment dot-plot in the style used by peer-reviewed papers.
#   4. The final HTML report (Step 21) now auto-discovers every run log and
#      every generated figure, embeds them with methodological rationale and
#      per-figure interpretation, and adds a consolidated run-log dashboard.
################################################################################

set -euo pipefail

# Color output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
CYAN='\033[0;36m'
MAGENTA='\033[0;35m'
BOLD='\033[1m'
NC='\033[0m'

# Logging functions
log_info()  { echo -e "${GREEN}[INFO]${NC}  $(date '+%Y-%m-%d %H:%M:%S') - $1"; }
log_warn()  { echo -e "${YELLOW}[WARN]${NC}  $(date '+%Y-%m-%d %H:%M:%S') - $1"; }
log_error() { echo -e "${RED}[ERROR]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1"; exit 1; }
log_step()  { echo -e "${BLUE}[STEP]${NC}  $(date '+%Y-%m-%d %H:%M:%S') - $1"; }

################################################################################
# STEP REGISTRY
# Each step has: number, internal name, display name, function, category
################################################################################

declare -a STEP_NUMBERS=()
declare -A STEP_NAMES=()
declare -A STEP_DISPLAY=()
declare -A STEP_FUNCTIONS=()
declare -A STEP_CATEGORY=()

register_step() {
    local num="$1" name="$2" display="$3" func="$4" category="$5"
    STEP_NUMBERS+=("$num")
    STEP_NAMES["$num"]="$name"
    STEP_DISPLAY["$num"]="$display"
    STEP_FUNCTIONS["$num"]="$func"
    STEP_CATEGORY["$num"]="$category"
}

# ---- Register all pipeline steps ----
# Category: SETUP
register_step  0  "setup"               "Create Directory Structure"              "create_directories"            "SETUP"
# Category: UPSTREAM (Core RNA-seq)
register_step  1  "samples"             "Generate Sample Metadata"                "generate_samples"              "UPSTREAM"
register_step  2  "qc"                  "FastQC Quality Control"                  "run_fastqc"                    "UPSTREAM"
register_step  3  "annotation"          "Genome Annotation (Augustus)"            "run_genome_annotation"         "UPSTREAM"
register_step  4  "reference"           "Prepare Reference Genome"                "prepare_reference"             "UPSTREAM"
register_step  5  "alignment"           "Read Alignment (HISAT2)"                 "run_alignment"                 "UPSTREAM"
register_step  6  "quantification"      "Gene Quantification (featureCounts)"     "run_quantification"            "UPSTREAM"
register_step  7  "matrices"            "Create Expression Matrices"              "merge_matrices"                "UPSTREAM"
register_step  8  "de"                  "Differential Expression (DESeq2)"        "run_DE_analysis"               "UPSTREAM"
# Category: DOWNSTREAM — New in v3
register_step  9  "eggnog"              "EggNOG Enrichment + Bubble Plots"        "run_eggnog_enrichment"         "DOWNSTREAM_v3"
register_step 10  "ml"                  "Enhanced ML (8 Models, RFE, stage-wise)" "run_machine_learning_analysis" "DOWNSTREAM_v3"
register_step 11  "survival"            "Stage-wise assoc. (KM-style + LASSO)"    "run_survival_analysis"         "DOWNSTREAM_v3"
register_step 12  "cerna"               "ceRNA Regulatory Network"                "run_cerna_network"             "DOWNSTREAM_v3"
register_step 13  "consensus"           "Consensus Clustering"                    "run_consensus_clustering"      "DOWNSTREAM_v3"
# Category: DOWNSTREAM — Carried from v2
register_step 14  "timeseries"          "Time-Series Analysis + ML"               "run_timeseries_analysis"       "DOWNSTREAM_v2"
register_step 15  "wgcna"               "WGCNA Co-expression Networks"            "run_wgcna_analysis"            "DOWNSTREAM_v2"
register_step 16  "splicing"            "Alternative Splicing (rMATS)"             "run_alternative_splicing"      "DOWNSTREAM_v2"
register_step 17  "apa"                 "Alternative Polyadenylation"             "run_apa_analysis"              "DOWNSTREAM_v2"
register_step 18  "editing"             "RNA Editing Detection"                   "run_rna_editing"               "DOWNSTREAM_v2"
register_step 19  "splicfreq"           "Differential Splicing Frequency"         "run_splicing_frequency"        "DOWNSTREAM_v2"
# Category: VISUALIZATION & REPORT
register_step 20  "sankey"              "Sankey Diagram Generation"               "generate_sankey_diagrams"      "VISUALIZATION"
register_step 21  "report"              "Comprehensive Report"                    "generate_comprehensive_report" "REPORT"

################################################################################
# STEP EXECUTION INFRASTRUCTURE
################################################################################

STEP_STATUS_DIR=""

init_step_tracking() {
    STEP_STATUS_DIR="$OUTPUT_DIR/.step_status"
    mkdir -p "$STEP_STATUS_DIR"
}

mark_step_done() {
    local step_num="$1"
    [ -n "$STEP_STATUS_DIR" ] && date '+%Y-%m-%d %H:%M:%S' > "$STEP_STATUS_DIR/step_${step_num}.done"
}

is_step_done() {
    local step_num="$1"
    [ -f "$STEP_STATUS_DIR/step_${step_num}.done" ]
}

list_steps() {
    echo ""
    echo -e "${BOLD}=================================================================================${NC}"
    echo -e "${BOLD}  Comprehensive Fungal Transcriptome Pipeline v3.2 — Step Registry${NC}"
    echo -e "${BOLD}=================================================================================${NC}"
    echo ""
    local prev_cat=""
    for num in "${STEP_NUMBERS[@]}"; do
        local cat="${STEP_CATEGORY[$num]}"
        if [ "$cat" != "$prev_cat" ]; then
            echo ""
            case "$cat" in
                SETUP)           echo -e "  ${CYAN}── SETUP ──────────────────────────────────────────────────${NC}" ;;
                UPSTREAM)        echo -e "  ${CYAN}── UPSTREAM (Core RNA-seq) ────────────────────────────────${NC}" ;;
                DOWNSTREAM_v3)   echo -e "  ${CYAN}── DOWNSTREAM (New in v3) ─────────────────────────────────${NC}" ;;
                DOWNSTREAM_v2)   echo -e "  ${CYAN}── DOWNSTREAM (Carried from v2) ───────────────────────────${NC}" ;;
                VISUALIZATION)   echo -e "  ${CYAN}── VISUALIZATION ──────────────────────────────────────────${NC}" ;;
                REPORT)          echo -e "  ${CYAN}── REPORT ─────────────────────────────────────────────────${NC}" ;;
            esac
            prev_cat="$cat"
        fi
        local status_mark=" "
        if [ -n "$STEP_STATUS_DIR" ] && is_step_done "$num"; then
            status_mark="${GREEN}✓${NC}"
        fi
        printf "  [%s] ${BOLD}%2d${NC}  %-18s  %s\n" "$status_mark" "$num" "${STEP_NAMES[$num]}" "${STEP_DISPLAY[$num]}"
    done
    echo ""
    echo -e "  ${BOLD}Usage Examples:${NC}"
    echo "    ./pipeline.sh                          # Run all steps"
    echo "    ./pipeline.sh --step 8                 # Run only step 8 (DE analysis)"
    echo "    ./pipeline.sh --step de                # Same, by name"
    echo "    ./pipeline.sh --step 9,10,11           # Run steps 9, 10, 11"
    echo "    ./pipeline.sh --step eggnog,ml,survival # Same, by name"
    echo "    ./pipeline.sh --from 5 --to 10         # Run steps 5 through 10"
    echo "    ./pipeline.sh --from alignment          # Run from alignment to end"
    echo "    ./pipeline.sh --resume                  # Skip completed steps"
    echo "    ./pipeline.sh --palette nature           # Use Nature palette (default)"
    echo "    ./pipeline.sh --palette science          # Use Science palette"
    echo "    ./pipeline.sh --palette cell             # Use Cell palette"
    echo "    ./pipeline.sh --palette coastal          # Use Coastal custom palette"
    echo "    ./pipeline.sh --list                     # Show this step list"
    echo ""
}

# Resolve a step identifier (number or name) to its step number
resolve_step() {
    local id="$1"
    # If it's a number, validate it
    if [[ "$id" =~ ^[0-9]+$ ]]; then
        if [[ -n "${STEP_NAMES[$id]+x}" ]]; then
            echo "$id"
            return 0
        fi
    fi
    # Try matching by name
    for num in "${STEP_NUMBERS[@]}"; do
        if [ "${STEP_NAMES[$num]}" = "$id" ]; then
            echo "$num"
            return 0
        fi
    done
    echo ""
    return 1
}

# Execute a single step with timing and logging
execute_step() {
    local step_num="$1"
    local step_name="${STEP_NAMES[$step_num]}"
    local step_display="${STEP_DISPLAY[$step_num]}"
    local step_func="${STEP_FUNCTIONS[$step_num]}"

    echo ""
    echo -e "${MAGENTA}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"
    echo -e "${BOLD}  Step $step_num: $step_display${NC}"
    echo -e "${MAGENTA}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"

    local start_time=$(date +%s)

    # Execute the function
    $step_func

    local end_time=$(date +%s)
    local elapsed=$((end_time - start_time))
    local mins=$((elapsed / 60))
    local secs=$((elapsed % 60))

    mark_step_done "$step_num"
    log_info "Step $step_num ($step_name) completed in ${mins}m ${secs}s"
}

################################################################################
# CONFIGURATION
################################################################################

THREADS=${THREADS:-8}
export THREADS
RNA_SEQ_DIR="./rna-seq"
REF_DIR="./gene-seq"
OUTPUT_DIR="./output"
LOG_DIR="./logs"
TEMP_DIR="./temp"

# Analysis cutoffs
PADJ_CUTOFF=${PADJ_CUTOFF:-0.05}
LOG2FC_CUTOFF=${LOG2FC_CUTOFF:-1.0}
TOP_GENES=${TOP_GENES:-50}
export PADJ_CUTOFF LOG2FC_CUTOFF TOP_GENES

# Fungal-specific configuration
ORGANISM_DB="custom"
KEGG_ORGANISM="ko"
GENE_ID_TYPE="ENSEMBL"

# EggNOG configuration
EGGNOG_DB=${EGGNOG_DB:-"fungi"}
EGGNOG_DATA_DIR=${EGGNOG_DATA_DIR:-"$HOME/.local/share/eggnog-mapper"}
EGGNOG_SENSMODE=${EGGNOG_SENSMODE:-"more-sensitive"}

# Machine Learning parameters
ML_CV_FOLDS=${ML_CV_FOLDS:-5}
ML_TEST_SIZE=${ML_TEST_SIZE:-0.2}
ML_RANDOM_STATE=${ML_RANDOM_STATE:-42}
ML_N_FEATURES=${ML_N_FEATURES:-100}

# WGCNA parameters
WGCNA_POWER=${WGCNA_POWER:-6}
WGCNA_MIN_MODULE_SIZE=${WGCNA_MIN_MODULE_SIZE:-30}
WGCNA_MERGE_CUT_HEIGHT=${WGCNA_MERGE_CUT_HEIGHT:-0.25}

# Alternative splicing parameters
AS_MIN_READS=${AS_MIN_READS:-10}
AS_MIN_JUNCTIONS=${AS_MIN_JUNCTIONS:-3}
AS_FDR=${AS_FDR:-0.05}

# RNA editing parameters
EDIT_MIN_COVERAGE=${EDIT_MIN_COVERAGE:-10}
EDIT_MIN_QUALITY=${EDIT_MIN_QUALITY:-20}
EDIT_MIN_VARIANT_FREQ=${EDIT_MIN_VARIANT_FREQ:-0.1}

# Consensus clustering
CC_MAX_K=${CC_MAX_K:-6}
CC_REPS=${CC_REPS:-500}

# Genome annotation parameters
AUGUSTUS_SPECIES=${AUGUSTUS_SPECIES:-"fusarium_graminearum"}
AUGUSTUS_GENEMODEL=${AUGUSTUS_GENEMODEL:-"complete"}
ANNOTATION_MIN_CONTIG=${ANNOTATION_MIN_CONTIG:-500}
ANNOTATION_MIN_PROTEIN=${ANNOTATION_MIN_PROTEIN:-30}
ANNOTATION_SOFTMASK=${ANNOTATION_SOFTMASK:-"yes"}
ANNOTATION_TRNA=${ANNOTATION_TRNA:-"yes"}

# ---- featureCounts (quantification) parameters ----
# The pipeline accepts GTF, GFF and GFF3 annotations. featureCounts needs to
# know (a) which feature rows to count over (-t, e.g. exon or CDS) and
# (b) which attribute groups those rows into genes (-g, e.g. gene_id for GTF
# or Parent/ID for GFF3). These are auto-detected from the annotation file by
# detect_annotation_format(); the values below override that when not "auto".
#   FC_FORMAT          : auto | GTF | GFF        (annotation flavour)
#   FC_FEATURE_TYPE    : auto | exon | CDS | gene | transcript | mRNA | ...
#   FC_ATTRIBUTE_TYPE  : auto | gene_id | Parent | ID | transcript_id | gene | ...
#   FC_EXTRA_ATTRIBUTES: optional comma-separated attributes (--extraAttributes)
#   FC_STRAND          : 0 unstranded | 1 forward | 2 reverse (matches RF libraries)
FC_FORMAT=${FC_FORMAT:-"auto"}
FC_FEATURE_TYPE=${FC_FEATURE_TYPE:-"auto"}
FC_ATTRIBUTE_TYPE=${FC_ATTRIBUTE_TYPE:-"auto"}
FC_EXTRA_ATTRIBUTES=${FC_EXTRA_ATTRIBUTES:-""}
FC_STRAND=${FC_STRAND:-2}
export FC_FORMAT FC_FEATURE_TYPE FC_ATTRIBUTE_TYPE FC_EXTRA_ATTRIBUTES FC_STRAND

# ---- Academic Journal Color Palette Selection ----
# Options: nature, science, cell, coastal
COLOR_PALETTE=${COLOR_PALETTE:-"nature"}

################################################################################
# ACADEMIC JOURNAL COLOR PALETTES
# Shared definitions for Python (matplotlib/seaborn) and R (ggplot2/pheatmap)
################################################################################

# Define palettes as bash arrays — these get injected into Python/R scripts
# Each palette: 10 discrete colors, 2 diverging anchors, sequential ramp,
# plus special up/down/highlight colors
set_palette() {
    local palette="${1:-nature}"
    case "$palette" in
        nature)
            # Nature journal palette — Based on Nature Reviews color scheme
            PAL_DISCRETE='["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4","#91D1C2","#DC9E82","#7E6148","#B09C85"]'
            PAL_UP="#E64B35"            # red for upregulated
            PAL_DOWN="#4DBBD5"          # cyan for downregulated
            PAL_HIGHLIGHT="#00A087"     # teal accent
            PAL_NS="#D5D5D5"           # non-significant (volcano plots)
            PAL_CMAP_SEQ="YlOrRd"      # sequential heatmap
            PAL_CMAP_DIV="RdBu_r"      # diverging heatmap
            PAL_GRADIENT_LOW="#4DBBD5"
            PAL_GRADIENT_HIGH="#E64B35"
            PAL_BG="#FFFFFF"
            PAL_GRID="#F0F0F0"
            PAL_TEXT="#2D2D2D"
            PAL_BORDER="#333333"
            PAL_NAME="Nature"
            # Alternative splicing event type colors (SE, A3SS, A5SS, MXE, RI)
            PAL_AS_COLORS='["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F"]'
            PAL_AS_LABELS='["SE","A3SS","A5SS","MXE","RI"]'
            # RNA editing type colors
            PAL_EDIT_COLORS='["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4","#91D1C2","#DC9E82","#7E6148","#B09C85","#CE4257","#6B9AC4"]'
            # R color vector
            PAL_R_DISCRETE='c("#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4","#91D1C2","#DC9E82","#7E6148","#B09C85")'
            ;;
        science)
            # Science / AAAS palette
            PAL_DISCRETE='["#3B4992","#EE0000","#008B45","#631879","#008280","#BB0021","#5F559B","#A20056","#808180","#1B1919"]'
            PAL_UP="#EE0000"
            PAL_DOWN="#3B4992"
            PAL_HIGHLIGHT="#008B45"
            PAL_NS="#C8C8C8"
            PAL_CMAP_SEQ="YlGnBu"
            PAL_CMAP_DIV="PiYG"
            PAL_GRADIENT_LOW="#3B4992"
            PAL_GRADIENT_HIGH="#EE0000"
            PAL_BG="#FFFFFF"
            PAL_GRID="#EFEFEF"
            PAL_TEXT="#1B1919"
            PAL_BORDER="#2A2A2A"
            PAL_NAME="Science"
            PAL_AS_COLORS='["#3B4992","#EE0000","#008B45","#631879","#008280"]'
            PAL_AS_LABELS='["SE","A3SS","A5SS","MXE","RI"]'
            PAL_EDIT_COLORS='["#3B4992","#EE0000","#008B45","#631879","#008280","#BB0021","#5F559B","#A20056","#808180","#1B1919","#D62728","#2CA02C"]'
            PAL_R_DISCRETE='c("#3B4992","#EE0000","#008B45","#631879","#008280","#BB0021","#5F559B","#A20056","#808180","#1B1919")'
            ;;
        cell)
            # Cell Press palette
            PAL_DISCRETE='["#1F77B4","#D62728","#2CA02C","#FF7F0E","#9467BD","#8C564B","#E377C2","#17BECF","#BCBD22","#7F7F7F"]'
            PAL_UP="#D62728"
            PAL_DOWN="#1F77B4"
            PAL_HIGHLIGHT="#2CA02C"
            PAL_NS="#CCCCCC"
            PAL_CMAP_SEQ="Oranges"
            PAL_CMAP_DIV="coolwarm"
            PAL_GRADIENT_LOW="#1F77B4"
            PAL_GRADIENT_HIGH="#D62728"
            PAL_BG="#FFFFFF"
            PAL_GRID="#F5F5F5"
            PAL_TEXT="#333333"
            PAL_BORDER="#2D2D2D"
            PAL_NAME="Cell"
            PAL_AS_COLORS='["#1F77B4","#D62728","#2CA02C","#FF7F0E","#9467BD"]'
            PAL_AS_LABELS='["SE","A3SS","A5SS","MXE","RI"]'
            PAL_EDIT_COLORS='["#1F77B4","#D62728","#2CA02C","#FF7F0E","#9467BD","#8C564B","#E377C2","#17BECF","#BCBD22","#7F7F7F","#AEC7E8","#FF9896"]'
            PAL_R_DISCRETE='c("#1F77B4","#D62728","#2CA02C","#FF7F0E","#9467BD","#8C564B","#E377C2","#17BECF","#BCBD22","#7F7F7F")'
            ;;
        coastal)
            # ─────────────────────────────────────────────────────────────────
            # "Coastal Soft Waves · Fresh Natural" custom palette
            # Built from the user-supplied palette figure. Four base hues:
            #   Deep-sea ink green  #2F4F4F  rgb(47,79,79)
            #   Wave teal green     #00A585  rgb(0,165,133)
            #   Soft sand pink      #EDB1B0  rgb(237,177,176)
            #   Coral pink          #D7767F  rgb(215,118,127)
            # Diverging anchors taken from the supplied reference figure:
            #   Soft blue  #84B4DA  rgb(132,180,218)   (low)
            #   Rose       #CC5289  rgb(204,82,137)    (high)
            # The 10-colour discrete vector interleaves the base hues with
            # harmonised tints so categorical plots stay legible and
            # colour-vision-deficiency friendly (cool/warm alternation).
            # ─────────────────────────────────────────────────────────────────
            PAL_DISCRETE='["#2F4F4F","#00A585","#D7767F","#84B4DA","#EDB1B0","#CC5289","#5F9EA0","#A8CBB7","#B6D2E2","#8C8C8C"]'
            PAL_UP="#CC5289"            # rose       — upregulated
            PAL_DOWN="#84B4DA"          # soft blue  — downregulated
            PAL_HIGHLIGHT="#00A585"     # wave teal accent
            PAL_NS="#C9CDCE"            # cool grey — non-significant
            PAL_CMAP_SEQ="BuGn"         # blue-green sequential (coastal feel)
            PAL_CMAP_DIV="journal_div"  # custom blue→white→rose (registered below)
            PAL_GRADIENT_LOW="#84B4DA"
            PAL_GRADIENT_HIGH="#CC5289"
            PAL_BG="#FFFFFF"
            PAL_GRID="#EEF3F2"
            PAL_TEXT="#2F4F4F"
            PAL_BORDER="#3A5A5A"
            PAL_NAME="Coastal"
            # Alternative splicing event type colors (SE, A3SS, A5SS, MXE, RI)
            PAL_AS_COLORS='["#2F4F4F","#00A585","#D7767F","#84B4DA","#EDB1B0"]'
            PAL_AS_LABELS='["SE","A3SS","A5SS","MXE","RI"]'
            PAL_EDIT_COLORS='["#2F4F4F","#00A585","#D7767F","#84B4DA","#EDB1B0","#CC5289","#5F9EA0","#A8CBB7","#B6D2E2","#8C8C8C","#3C7E73","#C98A93"]'
            PAL_R_DISCRETE='c("#2F4F4F","#00A585","#D7767F","#84B4DA","#EDB1B0","#CC5289","#5F9EA0","#A8CBB7","#B6D2E2","#8C8C8C")'
            ;;
        *)
            log_warn "Unknown palette '$palette'. Falling back to 'nature'."
            set_palette "nature"
            return
            ;;
    esac

    export PAL_DISCRETE PAL_UP PAL_DOWN PAL_HIGHLIGHT PAL_NS PAL_CMAP_SEQ PAL_CMAP_DIV
    export PAL_GRADIENT_LOW PAL_GRADIENT_HIGH PAL_BG PAL_GRID PAL_TEXT PAL_BORDER PAL_NAME
    export PAL_AS_COLORS PAL_AS_LABELS PAL_EDIT_COLORS
    export PAL_R_DISCRETE
}

# Generate a Python palette preamble that embedded scripts can source
generate_python_palette_block() {
    cat << 'PYPAL_HEADER'
# ──────────────────────────────────────────────────────────────────────
# Academic Journal Color Palette (auto-injected by pipeline)
# ──────────────────────────────────────────────────────────────────────
import os as _os, json as _json, matplotlib as _mpl, matplotlib.pyplot as _plt

_PALETTE_NAME   = _os.environ.get("PAL_NAME", "Nature")
PALETTE         = _json.loads(_os.environ.get("PAL_DISCRETE",
                    '["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4","#91D1C2","#DC9E82","#7E6148","#B09C85"]'))
COLOR_UP        = _os.environ.get("PAL_UP",       "#E64B35")
COLOR_DOWN      = _os.environ.get("PAL_DOWN",     "#4DBBD5")
COLOR_HIGHLIGHT = _os.environ.get("PAL_HIGHLIGHT", "#00A087")
COLOR_NS        = _os.environ.get("PAL_NS",       "#D5D5D5")
CMAP_SEQ        = _os.environ.get("PAL_CMAP_SEQ", "YlOrRd")
CMAP_DIV        = _os.environ.get("PAL_CMAP_DIV", "RdBu_r")
GRADIENT_LOW    = _os.environ.get("PAL_GRADIENT_LOW",  "#4DBBD5")
GRADIENT_HIGH   = _os.environ.get("PAL_GRADIENT_HIGH", "#E64B35")
COLOR_GRID      = _os.environ.get("PAL_GRID", "#F0F0F0")
COLOR_TEXT       = _os.environ.get("PAL_TEXT", "#2D2D2D")
COLOR_BORDER    = _os.environ.get("PAL_BORDER", "#333333")
# Splicing event type colors
AS_COLORS       = _json.loads(_os.environ.get("PAL_AS_COLORS",
                    '["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F"]'))
AS_LABELS       = _json.loads(_os.environ.get("PAL_AS_LABELS",
                    '["SE","A3SS","A5SS","MXE","RI"]'))
EDIT_COLORS     = _json.loads(_os.environ.get("PAL_EDIT_COLORS",
                    '["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4"]'))

from matplotlib.colors import LinearSegmentedColormap as _LSC
_cmap_journal = _LSC.from_list("journal", [GRADIENT_LOW, "#FFFFFF", GRADIENT_HIGH])

# Build & register custom journal colormaps derived from the palette's
# gradient anchors so any palette (e.g. "coastal") can reference them by name.
_cmap_div_obj = _LSC.from_list("journal_div", [GRADIENT_LOW, "#FFFFFF", GRADIENT_HIGH])
_cmap_seq_obj = _LSC.from_list("journal_seq", ["#FFFFFF", GRADIENT_HIGH])
for _cm in (_cmap_div_obj, _cmap_seq_obj):
    try:
        _mpl.colormaps.register(_cm, force=True)          # matplotlib >= 3.6
    except Exception:
        try:
            _plt.register_cmap(cmap=_cm)                  # legacy matplotlib
        except Exception:
            pass

def _resolve_cmap(name, fallback):
    """Return `name` if it is a usable colormap, else `fallback`."""
    try:
        _plt.get_cmap(name)
        return name
    except Exception:
        return fallback

# Resolve heatmap colormaps now that custom maps are registered. A palette may
# request a custom name ("journal_div"/"journal_seq") or a matplotlib builtin;
# unknown names fall back gracefully to the registered journal colormaps.
CMAP_SEQ = _resolve_cmap(CMAP_SEQ, "journal_seq")
CMAP_DIV = _resolve_cmap(CMAP_DIV, "journal_div")

# Apply publication-quality rcParams  (Nature / Science / Cell standards)
_plt.rcParams.update({
    "figure.facecolor":    "#FFFFFF",
    "axes.facecolor":      "#FFFFFF",
    "axes.edgecolor":      COLOR_BORDER,
    "axes.labelcolor":     COLOR_TEXT,
    "axes.linewidth":      0.6,
    "axes.grid":           True,
    "grid.color":          COLOR_GRID,
    "grid.alpha":          0.45,
    "grid.linewidth":      0.35,
    "xtick.color":         COLOR_TEXT,
    "ytick.color":         COLOR_TEXT,
    "xtick.major.width":   0.5,
    "ytick.major.width":   0.5,
    "xtick.minor.width":   0.3,
    "ytick.minor.width":   0.3,
    "text.color":          COLOR_TEXT,
    "font.family":         "sans-serif",
    "font.sans-serif":     ["Arial", "Helvetica Neue", "Helvetica", "DejaVu Sans"],
    "font.size":           10,
    "axes.titlesize":      12,
    "axes.titleweight":    "bold",
    "axes.labelsize":      11,
    "axes.labelweight":    "medium",
    "figure.dpi":          300,
    "savefig.dpi":         300,
    "savefig.bbox":        "tight",
    "savefig.pad_inches":  0.08,
    "legend.framealpha":   0.92,
    "legend.edgecolor":    "#CCCCCC",
    "legend.fontsize":     9,
    "legend.handlelength": 1.2,
    "lines.linewidth":     1.2,
    "patch.edgecolor":     "white",
    "patch.linewidth":     0.4,
})

import seaborn as _sns
_sns.set_style("ticks", {
    "axes.facecolor": "#FFFFFF",
    "axes.edgecolor": COLOR_BORDER,
    "axes.linewidth": 0.6,
    "grid.color": COLOR_GRID,
    "grid.linewidth": 0.35,
})

def palette_cycle(n=None):
    """Return n colors from the palette, cycling if n > len(PALETTE)."""
    if n is None: return PALETTE
    return [PALETTE[i % len(PALETTE)] for i in range(n)]

def despine_ax(ax, top=True, right=True, offset=3):
    """Cleanly despine axes for journal aesthetics."""
    _sns.despine(ax=ax, top=top, right=right, offset=offset)

print(f"  [Palette] {_PALETTE_NAME} academic color scheme loaded")
PYPAL_HEADER
}

# Generate an R palette preamble
generate_r_palette_block() {
    cat << RPAL_HEADER
# ──────────────────────────────────────────────────────────────────────
# Academic Journal Color Palette (auto-injected by pipeline)
# ──────────────────────────────────────────────────────────────────────
journal_palette <- ${PAL_R_DISCRETE}
color_up        <- "${PAL_UP}"
color_down      <- "${PAL_DOWN}"
color_highlight <- "${PAL_HIGHLIGHT}"
color_ns        <- "${PAL_NS}"
cmap_seq        <- "${PAL_CMAP_SEQ}"
cmap_div        <- "${PAL_CMAP_DIV}"
gradient_low    <- "${PAL_GRADIENT_LOW}"
gradient_high   <- "${PAL_GRADIENT_HIGH}"
color_border    <- "${PAL_BORDER}"
color_text      <- "${PAL_TEXT}"
palette_name    <- "${PAL_NAME}"
as_colors       <- c("SE"="${PAL_UP}", "A3SS"="${PAL_DOWN}", "A5SS"="${PAL_HIGHLIGHT}",
                      "MXE"=journal_palette[4], "RI"=journal_palette[5])

# ggplot2 theme for publication quality (Nature / Science / Cell)
theme_journal <- function(base_size = 11) {
    theme_bw(base_size = base_size) %+replace%
    theme(
        plot.title       = element_text(face = "bold", size = rel(1.15), hjust = 0.5,
                                         margin = margin(b = 8)),
        plot.subtitle    = element_text(size = rel(0.85), hjust = 0.5, color = "#666666",
                                         margin = margin(b = 6)),
        axis.title       = element_text(face = "bold", size = rel(1.0)),
        axis.text        = element_text(size = rel(0.85), color = "${PAL_TEXT}"),
        axis.line        = element_line(colour = "${PAL_BORDER}", linewidth = 0.4),
        legend.title     = element_text(face = "bold", size = rel(0.9)),
        legend.text      = element_text(size = rel(0.8)),
        legend.background = element_rect(fill = "white", colour = "#CCCCCC", linewidth = 0.25),
        legend.key.size  = unit(0.35, "cm"),
        panel.border     = element_rect(colour = "${PAL_BORDER}", fill = NA, linewidth = 0.5),
        panel.grid.major = element_line(colour = "${PAL_GRID}", linewidth = 0.25),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = journal_palette[4], colour = "${PAL_BORDER}"),
        strip.text       = element_text(colour = "white", face = "bold", size = rel(0.85)),
        plot.margin      = margin(t = 8, r = 8, b = 8, l = 8)
    )
}

scale_color_journal <- function(...) {
    ggplot2::scale_color_manual(values = journal_palette, ...)
}
scale_fill_journal <- function(...) {
    ggplot2::scale_fill_manual(values = journal_palette, ...)
}

cat(sprintf("  [Palette] %s academic color scheme loaded\n", palette_name))
RPAL_HEADER
}

################################################################################
# DISPLAY CONFIGURATION
################################################################################

display_config() {
    cat << EOF

================================================================================
Comprehensive Fungal Transcriptome Analysis Pipeline v3.2
================================================================================

BASIC SETTINGS:
  RNA-seq Directory:    $RNA_SEQ_DIR
  Reference Directory:  $REF_DIR
  Output Directory:     $OUTPUT_DIR
  Threads:              $THREADS

COLOR PALETTE:           ${PAL_NAME}

DIFFERENTIAL EXPRESSION:
  FDR Cutoff:           $PADJ_CUTOFF
  Log2FC Cutoff:        $LOG2FC_CUTOFF

EGGNOG ENRICHMENT:
  Taxonomy scope:       $EGGNOG_DB
  Sensitivity:          $EGGNOG_SENSMODE

MACHINE LEARNING:
  CV Folds:             $ML_CV_FOLDS
  Test Size:            $ML_TEST_SIZE
  Top Features:         $ML_N_FEATURES

WGCNA:
  Soft Power:           $WGCNA_POWER
  Min Module Size:      $WGCNA_MIN_MODULE_SIZE

CONSENSUS CLUSTERING:
  Max K:                $CC_MAX_K
  Repetitions:          $CC_REPS

GENOME ANNOTATION:
  Augustus Species:     $AUGUSTUS_SPECIES
  Gene Model:           $AUGUSTUS_GENEMODEL
  Min Contig Length:    ${ANNOTATION_MIN_CONTIG} bp
  Min Protein Length:   ${ANNOTATION_MIN_PROTEIN} aa
  Repeat Masking:       $ANNOTATION_SOFTMASK
  tRNA Prediction:      $ANNOTATION_TRNA

================================================================================

EOF
}

################################################################################
# CREATE DIRECTORY STRUCTURE
################################################################################

create_directories() {
    log_step "Creating directory structure..."
    mkdir -p $OUTPUT_DIR/{qc,alignment,quantification,DE_results,figures,annotations} \
             $OUTPUT_DIR/{machine_learning,wgcna,time_series,alternative_splicing} \
             $OUTPUT_DIR/{apa_analysis,rna_editing,splicing_frequency,sankey_data} \
             $OUTPUT_DIR/{eggnog_enrichment,survival_analysis,cerna_network} \
             $OUTPUT_DIR/{consensus_clustering,genome_annotation} \
             $LOG_DIR/{fastqc,hisat2,featurecounts,deseq2,ml,wgcna,advanced} \
             $TEMP_DIR
    log_info "Directories created successfully"
}

################################################################################
# GENOME ANNOTATION MODULE
################################################################################

run_genome_annotation() {
    log_step "=== GENOME ANNOTATION: Generating GFF from raw genomic FASTA ==="

    EXISTING_ANNOT=$(find "$REF_DIR" -maxdepth 1 \
        \( -name "*.gtf" -o -name "*.gff" -o -name "*.gff3" \
           -o -name "*.gtf.gz" -o -name "*.gff.gz" -o -name "*.gff3.gz" \) \
        2>/dev/null | head -1)

    if [ -n "$EXISTING_ANNOT" ]; then
        log_info "Annotation file already exists: $EXISTING_ANNOT — skipping de novo annotation."
        return 0
    fi

    log_info "No existing annotation found in $REF_DIR. Starting de novo gene prediction..."

    GENOME_FASTA=$(find "$REF_DIR" -maxdepth 1 \
        \( -name "*.fa" -o -name "*.fasta" -o -name "*.fa.gz" -o -name "*.fasta.gz" \) \
        | head -1)
    [ -z "$GENOME_FASTA" ] && log_error "No genome FASTA found in $REF_DIR"

    if [[ "$GENOME_FASTA" == *.gz ]]; then
        log_info "Decompressing genome FASTA..."
        gunzip -c "$GENOME_FASTA" > "$REF_DIR/genome_raw.fa"
        GENOME_FASTA="$REF_DIR/genome_raw.fa"
    fi

    ANNOT_WORK="$TEMP_DIR/annotation_work"
    mkdir -p "$ANNOT_WORK"

    # ---- Contig filtering ----
    log_info "Filtering contigs shorter than ${ANNOTATION_MIN_CONTIG} bp..."

    cat > "$TEMP_DIR/filter_contigs.py" << 'PYEOF'
#!/usr/bin/env python3
"""Filter FASTA contigs by minimum length and compute assembly statistics."""
import sys, os

min_len   = int(os.environ.get("ANNOTATION_MIN_CONTIG", 500))
fasta_in  = sys.argv[1]
fasta_out = sys.argv[2]
stats_out = sys.argv[3]

lengths_all, lengths_kept = [], []
name, seq = None, []

def flush(name, seq, fout, min_len, lengths_all, lengths_kept):
    if name is None:
        return
    s = "".join(seq)
    lengths_all.append(len(s))
    if len(s) >= min_len:
        fout.write(f">{name}\n")
        for i in range(0, len(s), 80):
            fout.write(s[i:i+80] + "\n")
        lengths_kept.append(len(s))

with open(fasta_in) as fin, open(fasta_out, "w") as fout:
    for line in fin:
        line = line.rstrip()
        if line.startswith(">"):
            flush(name, seq, fout, min_len, lengths_all, lengths_kept)
            name = line[1:].split()[0]
            seq = []
        else:
            seq.append(line.upper())
    flush(name, seq, fout, min_len, lengths_all, lengths_kept)

lengths_kept.sort(reverse=True)
total = sum(lengths_kept)
cum, n50 = 0, 0
for l in lengths_kept:
    cum += l
    if cum >= total / 2:
        n50 = l
        break

with open(stats_out, "w") as f:
    f.write(f"Total contigs (input):\t{len(lengths_all)}\n")
    f.write(f"Contigs kept (>= {min_len} bp):\t{len(lengths_kept)}\n")
    f.write(f"Total assembly size:\t{total:,} bp\n")
    f.write(f"Longest contig:\t{max(lengths_kept):,} bp\n")
    f.write(f"Shortest contig:\t{min(lengths_kept):,} bp\n")
    f.write(f"N50:\t{n50:,} bp\n")

print(f"  Kept {len(lengths_kept)}/{len(lengths_all)} contigs "
      f"(>= {min_len} bp), total {total:,} bp, N50 = {n50:,} bp")
PYEOF

    python3 "$TEMP_DIR/filter_contigs.py" \
        "$GENOME_FASTA" \
        "$ANNOT_WORK/genome_filtered.fa" \
        "$OUTPUT_DIR/genome_annotation/assembly_statistics.tsv" \
        > "$LOG_DIR/advanced/annotation_filter.log" 2>&1 || \
        log_error "Contig filtering failed"

    WORK_GENOME="$ANNOT_WORK/genome_filtered.fa"

    # ---- Repeat masking (optional) ----
    if [ "$ANNOTATION_SOFTMASK" = "yes" ]; then
        if command -v RepeatMasker &> /dev/null; then
            log_info "Running RepeatMasker for repeat soft-masking..."
            RepeatMasker -pa "$THREADS" -species fungi -xsmall -dir "$ANNOT_WORK" \
                "$WORK_GENOME" \
                > "$LOG_DIR/advanced/repeatmasker.log" 2>&1

            MASKED_FA="$ANNOT_WORK/$(basename "$WORK_GENOME").masked"
            if [ -f "$MASKED_FA" ]; then
                WORK_GENOME="$MASKED_FA"
                cp "$ANNOT_WORK"/*.tbl "$OUTPUT_DIR/genome_annotation/repeat_summary.tbl" 2>/dev/null || true
                log_info "Repeat masking completed — using soft-masked genome"
            else
                log_warn "RepeatMasker produced no masked output — continuing with unmasked genome"
            fi
        else
            log_warn "RepeatMasker not found — skipping repeat masking"
        fi
    else
        log_info "Repeat masking disabled (ANNOTATION_SOFTMASK=no)"
    fi

    # ---- Augustus ----
    if ! command -v augustus &> /dev/null; then
        log_error "Augustus not found. Install: conda install -c bioconda augustus"
    fi

    AUGUSTUS_CONFIG_PATH="${AUGUSTUS_CONFIG_PATH:-$(augustus --help 2>&1 | grep -oP '(?<=config directory : ).*' || echo "")}"
    if [ -n "$AUGUSTUS_CONFIG_PATH" ] && [ ! -d "$AUGUSTUS_CONFIG_PATH/species/$AUGUSTUS_SPECIES" ]; then
        log_warn "Augustus species '$AUGUSTUS_SPECIES' not found. Falling back to 'fusarium_graminearum'."
        AVAILABLE_FUNGI=$(ls "$AUGUSTUS_CONFIG_PATH/species/" 2>/dev/null | grep -iE 'fusarium|aspergillus|neurospora|botrytis|magnaporthe|saccharomyces|candida|ustilago|cryptococcus|schizosaccharomyces' | head -1)
        if [ -n "$AVAILABLE_FUNGI" ]; then
            AUGUSTUS_SPECIES="$AVAILABLE_FUNGI"
            log_info "Using available fungal model: $AUGUSTUS_SPECIES"
        else
            AUGUSTUS_SPECIES="fusarium_graminearum"
        fi
    fi

    log_info "Running Augustus gene prediction (species=$AUGUSTUS_SPECIES, model=$AUGUSTUS_GENEMODEL)..."

    augustus --species="$AUGUSTUS_SPECIES" \
        --genemodel="$AUGUSTUS_GENEMODEL" \
        --gff3=on \
        --protein=on \
        --codingseq=on \
        --outfile="$ANNOT_WORK/augustus_raw.gff3" \
        --errfile="$LOG_DIR/advanced/augustus_stderr.log" \
        --softmasking=$( [ "$ANNOTATION_SOFTMASK" = "yes" ] && echo "1" || echo "0" ) \
        "$WORK_GENOME" \
        > "$LOG_DIR/advanced/augustus.log" 2>&1 || {
            log_warn "Augustus failed. Retrying without softmasking..."
            augustus --species="$AUGUSTUS_SPECIES" \
                --genemodel="$AUGUSTUS_GENEMODEL" \
                --gff3=on --protein=on --codingseq=on \
                --outfile="$ANNOT_WORK/augustus_raw.gff3" \
                --errfile="$LOG_DIR/advanced/augustus_stderr_retry.log" \
                "$WORK_GENOME" \
                > "$LOG_DIR/advanced/augustus_retry.log" 2>&1 || \
                log_error "Augustus gene prediction failed"
        }

    [ -f "$ANNOT_WORK/augustus_raw.gff3" ] || log_error "Augustus produced no GFF3 output"

    # ---- tRNA prediction (optional) ----
    if [ "$ANNOTATION_TRNA" = "yes" ]; then
        if command -v tRNAscan-SE &> /dev/null; then
            log_info "Running tRNAscan-SE for tRNA gene prediction..."
            tRNAscan-SE -o "$ANNOT_WORK/trnascan_results.txt" \
                        -f "$ANNOT_WORK/trnascan_structures.txt" \
                        --gff "$ANNOT_WORK/trnascan.gff3" \
                        --thread "$THREADS" \
                        "$WORK_GENOME" \
                        > "$LOG_DIR/advanced/trnascan.log" 2>&1
            if [ -f "$ANNOT_WORK/trnascan.gff3" ]; then
                log_info "tRNAscan-SE completed"
                cp "$ANNOT_WORK/trnascan_results.txt" \
                   "$OUTPUT_DIR/genome_annotation/tRNA_predictions.tsv" 2>/dev/null || true
            else
                log_warn "tRNAscan-SE produced no GFF3 output"
            fi
        else
            log_warn "tRNAscan-SE not found — skipping tRNA prediction"
        fi
    fi

    # ---- Post-processing ----
    log_info "Post-processing predicted annotations..."

    cat > "$TEMP_DIR/postprocess_annotation.py" << 'PYEOF'
#!/usr/bin/env python3
"""Post-process Augustus GFF3: filter, assign IDs, merge tRNA, produce GFF3+GTF."""
import sys, os, re
from collections import defaultdict

min_prot    = int(os.environ.get("ANNOTATION_MIN_PROTEIN", 30))
aug_gff     = sys.argv[1]
trna_gff    = sys.argv[2]
out_gff3    = sys.argv[3]
out_gtf     = sys.argv[4]
stats_file  = sys.argv[5]

genes = []
current_gene = None
current_mrna = None

with open(aug_gff) as fh:
    for line in fh:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) != 9:
            continue
        seqid, source, ftype, start, end, score, strand, phase, attrs = parts
        start, end = int(start), int(end)

        if ftype == "gene":
            if current_gene is not None:
                genes.append(current_gene)
            gid_match = re.search(r'ID=([^;]+)', attrs)
            gid = gid_match.group(1) if gid_match else f"gene_{len(genes)+1}"
            current_gene = {
                "seqid": seqid, "source": source, "start": start, "end": end,
                "score": score, "strand": strand, "gene_id": gid,
                "mrnas": [], "features": [(seqid, source, ftype, start, end, score, strand, phase, attrs)]
            }
            current_mrna = None
        elif ftype in ("mRNA", "transcript"):
            mid_match = re.search(r'ID=([^;]+)', attrs)
            mid = mid_match.group(1) if mid_match else f"mrna_{len(current_gene['mrnas'])+1}"
            current_mrna = {"mrna_id": mid, "cds_len": 0, "features": []}
            current_gene["mrnas"].append(current_mrna)
            current_gene["features"].append(
                (seqid, source, ftype, start, end, score, strand, phase, attrs))
        elif ftype == "CDS" and current_mrna is not None:
            current_mrna["cds_len"] += (end - start + 1)
            current_gene["features"].append(
                (seqid, source, ftype, start, end, score, strand, phase, attrs))
        elif current_gene is not None:
            current_gene["features"].append(
                (seqid, source, ftype, start, end, score, strand, phase, attrs))

    if current_gene is not None:
        genes.append(current_gene)

print(f"  Parsed {len(genes)} raw gene models from Augustus")

kept_genes = []
for g in genes:
    if g["mrnas"]:
        max_prot = max(m["cds_len"] // 3 for m in g["mrnas"])
    else:
        gene_span = g["end"] - g["start"] + 1
        max_prot = gene_span // 3
    if max_prot >= min_prot:
        kept_genes.append(g)

print(f"  Kept {len(kept_genes)} genes after protein length filter (>= {min_prot} aa)")

gene_counter = 0
mrna_counter = 0
stats = defaultdict(int)
chroms_with_genes = set()

with open(out_gff3, "w") as gff_out, open(out_gtf, "w") as gtf_out:
    gff_out.write("##gff-version 3\n")
    gff_out.write(f"# Generated by Fungal Transcriptome Pipeline — Augustus ab-initio prediction\n")
    gff_out.write(f"# Species model: {os.environ.get('AUGUSTUS_SPECIES', 'unknown')}\n")
    gff_out.write(f"# Minimum protein length: {min_prot} aa\n\n")

    for g in kept_genes:
        gene_counter += 1
        stable_gid = f"FUNG_{gene_counter:05d}"
        seqid = g["seqid"]
        chroms_with_genes.add(seqid)

        gff_out.write(f"{seqid}\tAugustus\tgene\t{g['start']}\t{g['end']}\t"
                       f"{g['score']}\t{g['strand']}\t.\t"
                       f"ID={stable_gid};Name={stable_gid}\n")
        stats["genes"] += 1

        exon_count = 0
        cds_count = 0
        local_mrna_idx = 0

        for feat in g["features"]:
            f_seqid, f_src, f_type, f_start, f_end, f_score, f_strand, f_phase, f_attrs = feat

            if f_type == "gene":
                continue
            elif f_type in ("mRNA", "transcript"):
                local_mrna_idx += 1
                mrna_counter += 1
                stable_mid = f"{stable_gid}.t{local_mrna_idx}"
                gff_out.write(f"{f_seqid}\tAugustus\tmRNA\t{f_start}\t{f_end}\t"
                               f"{f_score}\t{f_strand}\t.\t"
                               f"ID={stable_mid};Parent={stable_gid};Name={stable_mid}\n")
                gtf_out.write(f'{f_seqid}\tAugustus\ttranscript\t{f_start}\t{f_end}\t'
                               f'{f_score}\t{f_strand}\t.\t'
                               f'gene_id "{stable_gid}"; transcript_id "{stable_mid}";\n')
                exon_count = 0
                cds_count = 0
                stats["mRNAs"] += 1
            elif f_type == "exon":
                exon_count += 1
                stable_eid = f"{stable_gid}.t{max(local_mrna_idx,1)}.exon{exon_count}"
                parent_mrna = f"{stable_gid}.t{max(local_mrna_idx,1)}"
                gff_out.write(f"{f_seqid}\tAugustus\texon\t{f_start}\t{f_end}\t"
                               f"{f_score}\t{f_strand}\t.\t"
                               f"ID={stable_eid};Parent={parent_mrna}\n")
                gtf_out.write(f'{f_seqid}\tAugustus\texon\t{f_start}\t{f_end}\t'
                               f'{f_score}\t{f_strand}\t.\t'
                               f'gene_id "{stable_gid}"; transcript_id "{parent_mrna}"; '
                               f'exon_number "{exon_count}";\n')
                stats["exons"] += 1
            elif f_type == "CDS":
                cds_count += 1
                stable_cid = f"{stable_gid}.t{max(local_mrna_idx,1)}.CDS{cds_count}"
                parent_mrna = f"{stable_gid}.t{max(local_mrna_idx,1)}"
                gff_out.write(f"{f_seqid}\tAugustus\tCDS\t{f_start}\t{f_end}\t"
                               f"{f_score}\t{f_strand}\t{f_phase}\t"
                               f"ID={stable_cid};Parent={parent_mrna}\n")
                gtf_out.write(f'{f_seqid}\tAugustus\tCDS\t{f_start}\t{f_end}\t'
                               f'{f_score}\t{f_strand}\t{f_phase}\t'
                               f'gene_id "{stable_gid}"; transcript_id "{parent_mrna}";\n')
                stats["CDS_segments"] += 1
            elif f_type in ("start_codon", "stop_codon", "intron",
                            "five_prime_utr", "three_prime_utr"):
                parent_mrna = f"{stable_gid}.t{max(local_mrna_idx,1)}"
                gff_out.write(f"{f_seqid}\tAugustus\t{f_type}\t{f_start}\t{f_end}\t"
                               f"{f_score}\t{f_strand}\t{f_phase}\t"
                               f"Parent={parent_mrna}\n")
                stats[f_type] += 1

    # Merge tRNAscan-SE
    trna_count = 0
    if trna_gff != "none" and os.path.exists(trna_gff):
        gff_out.write("\n# tRNA predictions from tRNAscan-SE\n")
        with open(trna_gff) as tfh:
            for line in tfh:
                if line.startswith("#"):
                    continue
                parts = line.strip().split("\t")
                if len(parts) == 9 and parts[2] in ("tRNA", "gene", "exon"):
                    trna_count += 1
                    gff_out.write(line)
        stats["tRNA_features"] = trna_count
        print(f"  Merged {trna_count} tRNA features from tRNAscan-SE")

with open(stats_file, "w") as sf:
    sf.write("Feature\tCount\n")
    for k in ["genes", "mRNAs", "exons", "CDS_segments",
              "intron", "start_codon", "stop_codon",
              "five_prime_utr", "three_prime_utr", "tRNA_features"]:
        if stats[k] > 0:
            sf.write(f"{k}\t{stats[k]}\n")
    sf.write(f"scaffolds_with_genes\t{len(chroms_with_genes)}\n")
    if stats["mRNAs"] > 0:
        sf.write(f"mean_exons_per_mRNA\t{stats['exons']/stats['mRNAs']:.1f}\n")
        sf.write(f"mean_CDS_per_mRNA\t{stats['CDS_segments']/stats['mRNAs']:.1f}\n")

print(f"\n  Annotation summary:")
print(f"    Genes:              {stats['genes']}")
print(f"    mRNAs:              {stats['mRNAs']}")
print(f"    Exons:              {stats['exons']}")
print(f"    CDS segments:       {stats['CDS_segments']}")
if stats["tRNA_features"] > 0:
    print(f"    tRNA features:      {stats['tRNA_features']}")
print(f"    Scaffolds w/ genes: {len(chroms_with_genes)}")
if stats['mRNAs'] > 0:
    print(f"    Mean exons/mRNA:    {stats['exons']/stats['mRNAs']:.1f}")
PYEOF

    TRNA_GFF="none"
    [ -f "$ANNOT_WORK/trnascan.gff3" ] && TRNA_GFF="$ANNOT_WORK/trnascan.gff3"

    python3 "$TEMP_DIR/postprocess_annotation.py" \
        "$ANNOT_WORK/augustus_raw.gff3" \
        "$TRNA_GFF" \
        "$OUTPUT_DIR/genome_annotation/predicted_annotation.gff3" \
        "$OUTPUT_DIR/genome_annotation/predicted_annotation.gtf" \
        "$OUTPUT_DIR/genome_annotation/annotation_statistics.tsv" \
        > "$LOG_DIR/advanced/annotation_postprocess.log" 2>&1 || \
        log_error "Annotation post-processing failed"

    # Extract proteins
    if command -v gffread &> /dev/null; then
        log_info "Extracting predicted protein sequences with gffread..."
        gffread "$OUTPUT_DIR/genome_annotation/predicted_annotation.gff3" \
            -g "$WORK_GENOME" \
            -y "$OUTPUT_DIR/genome_annotation/predicted_proteins.fa" \
            > "$LOG_DIR/advanced/gffread_proteins.log" 2>&1 || \
            log_warn "gffread protein extraction had issues"
        gffread "$OUTPUT_DIR/genome_annotation/predicted_annotation.gff3" \
            -g "$WORK_GENOME" \
            -x "$OUTPUT_DIR/genome_annotation/predicted_cds.fa" \
            >> "$LOG_DIR/advanced/gffread_proteins.log" 2>&1 || true
    fi

    # Copy to gene-seq/
    cp "$OUTPUT_DIR/genome_annotation/predicted_annotation.gff3" "$REF_DIR/annotation.gff3"
    cp "$OUTPUT_DIR/genome_annotation/predicted_annotation.gtf"  "$REF_DIR/annotation.gtf"
    log_info "Genome annotation placed in $REF_DIR/"

    # ---- Annotation QC visualization with journal palette ----
    cat > "$TEMP_DIR/annotation_viz.py" << PYEOF
#!/usr/bin/env python3
"""Annotation summary plots with journal-quality palette."""
import os, sys, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from collections import defaultdict

$(generate_python_palette_block)

gff_file = sys.argv[1]
out_dir  = sys.argv[2]

gene_lengths = []
exons_per_gene = []
genes_per_scaffold = defaultdict(int)
current_gene_len = 0
current_exon_count = 0

with open(gff_file) as fh:
    for line in fh:
        if line.startswith("#") or not line.strip(): continue
        parts = line.strip().split("\t")
        if len(parts) != 9: continue
        seqid, src, ftype, start, end = parts[0], parts[1], parts[2], int(parts[3]), int(parts[4])
        if ftype == "gene":
            if current_gene_len > 0:
                gene_lengths.append(current_gene_len)
                exons_per_gene.append(current_exon_count)
            current_gene_len = end - start + 1
            current_exon_count = 0
            genes_per_scaffold[seqid] += 1
        elif ftype == "exon":
            current_exon_count += 1
    if current_gene_len > 0:
        gene_lengths.append(current_gene_len)
        exons_per_gene.append(current_exon_count)

if not gene_lengths:
    print("No genes to plot."); sys.exit(0)

fig, axes = plt.subplots(1, 3, figsize=(16, 5))

axes[0].hist(gene_lengths, bins=50, color=PALETTE[0], edgecolor="white", alpha=0.85)
axes[0].set_xlabel("Gene Length (bp)")
axes[0].set_ylabel("Count")
axes[0].set_title("Gene Length Distribution")
axes[0].axvline(np.median(gene_lengths), color=PALETTE[3], ls="--", lw=1.5,
                label=f"Median: {int(np.median(gene_lengths)):,} bp")
axes[0].legend(fontsize=8)

max_exon = min(max(exons_per_gene), 30)
axes[1].hist(exons_per_gene, bins=range(0, max_exon+2), color=PALETTE[1], edgecolor="white", alpha=0.85)
axes[1].set_xlabel("Exons per Gene")
axes[1].set_ylabel("Count")
axes[1].set_title("Exon Count Distribution")
axes[1].axvline(np.mean(exons_per_gene), color=PALETTE[3], ls="--", lw=1.5,
                label=f"Mean: {np.mean(exons_per_gene):.1f}")
axes[1].legend(fontsize=8)

gps = sorted(genes_per_scaffold.items(), key=lambda x: -x[1])[:20]
scaff_names = [g[0][:20] for g in gps]
scaff_counts = [g[1] for g in gps]
axes[2].barh(range(len(gps)), scaff_counts[::-1], color=PALETTE[2], alpha=0.85)
axes[2].set_yticks(range(len(gps)))
axes[2].set_yticklabels(scaff_names[::-1], fontsize=7)
axes[2].set_xlabel("Number of Genes")
axes[2].set_title("Genes per Scaffold (Top 20)")

plt.suptitle(f"Genome Annotation Summary [{_PALETTE_NAME}]", fontsize=14, fontweight="bold", y=1.02)
plt.tight_layout()
plt.savefig(os.path.join(out_dir, "annotation_summary_plots.pdf"), dpi=300, bbox_inches="tight")
plt.savefig(os.path.join(out_dir, "annotation_summary_plots.png"), dpi=200, bbox_inches="tight")
plt.close()
print("  Annotation summary plots saved.")
PYEOF

    python3 "$TEMP_DIR/annotation_viz.py" \
        "$OUTPUT_DIR/genome_annotation/predicted_annotation.gff3" \
        "$OUTPUT_DIR/genome_annotation" \
        > "$LOG_DIR/advanced/annotation_viz.log" 2>&1 || \
        log_warn "Annotation visualization had issues"

    log_info "Genome annotation module completed successfully"
}

################################################################################
# UPSTREAM ANALYSIS FUNCTIONS
################################################################################

generate_samples() {
    log_step "=== STEP 1: Generating sample metadata ==="

    cat > $TEMP_DIR/generate_samples.py << 'PYTHON_EOF'
#!/usr/bin/env python3
import os, glob, re, sys
from collections import Counter

def find_paired_files(rna_dir):
    r1_patterns = [
        "*_R1.fq.gz","*_R1.fastq.gz","*_1.fq.gz","*_1.fastq.gz",
        "*_R1.fq","*_R1.fastq","*_1.fq","*_1.fastq"
    ]
    samples, seen = [], set()
    for pattern in r1_patterns:
        for r1_file in glob.glob(os.path.join(rna_dir, pattern)):
            if r1_file in seen: continue
            seen.add(r1_file)
            r1_path = os.path.abspath(r1_file)
            filename = os.path.basename(r1_file)
            r2_file = None
            for r1m, r2m in [('_R1.','_R2.'),('_1.','_2.'),('-R1.','-R2.'),('-1.','-2.')]:
                if r1m in filename:
                    r2c = r1_file.replace(r1m, r2m)
                    if os.path.exists(r2c):
                        r2_file = r2c; break
            if not r2_file:
                print(f"WARNING: No R2 for {filename}", file=sys.stderr); continue
            r2_path = os.path.abspath(r2_file)
            sample_name = re.sub(r'[_-]?[R]?[12]\.f(ast)?q(\.gz)?$', '', filename)
            gm = re.match(r'^([A-Za-z]+)[_-]', sample_name)
            if gm: group = gm.group(1)
            else:
                gm = re.match(r'^([A-Za-z]+)', sample_name)
                group = gm.group(1) if gm else "Unknown"
            samples.append({'group':group,'sample':sample_name,
                            'r1_path':r1_path,'r2_path':r2_path})
    return samples

rna_dir = "./rna-seq"
if not os.path.exists(rna_dir):
    print(f"ERROR: {rna_dir} missing", file=sys.stderr); sys.exit(1)
samples = find_paired_files(rna_dir)
if not samples:
    print("ERROR: No paired-end samples found", file=sys.stderr); sys.exit(1)
samples.sort(key=lambda x: (x['group'], x['sample']))
with open("samples.txt",'w') as f:
    f.write("group\tsample_id\tfastq1\tfastq2\n")
    for s in samples:
        f.write(f"{s['group']}\t{s['sample']}\t{s['r1_path']}\t{s['r2_path']}\n")
print(f"Generated samples.txt  ({len(samples)} samples)")
gc = Counter(s['group'] for s in samples)
for g,c in sorted(gc.items()): print(f"  {g}: {c}")
PYTHON_EOF

    python3 $TEMP_DIR/generate_samples.py > $LOG_DIR/generate_samples.log 2>&1 || \
        log_error "Failed to generate sample metadata"
    [ -s "samples.txt" ] || log_error "samples.txt is empty or missing"
    log_info "Sample metadata generated successfully"
}

run_fastqc() {
    log_step "=== STEP 2: Running FastQC quality control ==="
    if ! command -v fastqc &> /dev/null; then
        log_warn "FastQC not found, skipping QC step"; return 0
    fi
    local counter=0; local max_parallel=$((THREADS / 2))
    tail -n +2 samples.txt | while IFS=$'\t' read -r group sample_id fastq1 fastq2; do
        fastqc -o $OUTPUT_DIR/qc -t 2 $fastq1 $fastq2 \
            > $LOG_DIR/fastqc/${sample_id}.log 2>&1 &
        counter=$((counter + 1))
        [ $((counter % max_parallel)) -eq 0 ] && wait
    done; wait
    log_info "FastQC completed"
}

prepare_reference() {
    log_step "=== STEP 3: Preparing reference genome ==="
    GENOME_FILE=$(find $REF_DIR -maxdepth 1 \( -name "*.fa" -o -name "*.fasta" -o -name "*.fa.gz" -o -name "*.fasta.gz" \) | head -1)
    GTF_FILE=$(find $REF_DIR -maxdepth 1 \( -name "*.gtf" -o -name "*.gff" -o -name "*.gff3" -o -name "*.gtf.gz" \) | head -1)
    [ -z "$GENOME_FILE" ] && log_error "No genome file found in $REF_DIR"
    [ -z "$GTF_FILE" ] && log_error "No annotation file found in $REF_DIR"
    if [[ $GENOME_FILE == *.gz ]]; then
        gunzip -c $GENOME_FILE > $REF_DIR/genome.fa; GENOME_FILE=$REF_DIR/genome.fa
    fi
    if [[ $GTF_FILE == *.gz ]]; then
        gunzip -c $GTF_FILE > $REF_DIR/annotation.gtf; GTF_FILE=$REF_DIR/annotation.gtf
    fi
    if [ ! -f "$REF_DIR/genome_index.1.ht2" ]; then
        log_info "Building HISAT2 index..."
        hisat2-build -p $THREADS $GENOME_FILE $REF_DIR/genome_index \
            > $LOG_DIR/hisat2/build_index.log 2>&1 || log_error "Failed to build HISAT2 index"
    fi
    log_info "Reference preparation completed"
}

run_alignment() {
    log_step "=== STEP 4: Aligning reads with HISAT2 ==="
    tail -n +2 samples.txt | while IFS=$'\t' read -r group sample_id fastq1 fastq2; do
        log_info "Aligning $sample_id..."
        hisat2 -p $THREADS -x $REF_DIR/genome_index \
            -1 $fastq1 -2 $fastq2 --dta --rna-strandness RF \
            -S $OUTPUT_DIR/alignment/${sample_id}.sam \
            2> $LOG_DIR/hisat2/${sample_id}.log || { log_warn "Alignment failed for $sample_id"; continue; }
        samtools view -@ $THREADS -bS $OUTPUT_DIR/alignment/${sample_id}.sam | \
            samtools sort -@ $THREADS -o $OUTPUT_DIR/alignment/${sample_id}.sorted.bam
        samtools index $OUTPUT_DIR/alignment/${sample_id}.sorted.bam
        rm $OUTPUT_DIR/alignment/${sample_id}.sam
    done
    log_info "Alignment completed"
}

################################################################################
# ANNOTATION FORMAT DETECTION  (used by featureCounts / Step 6)
# Inspects a GTF/GFF/GFF3 file and resolves the featureCounts feature type
# (-t) and grouping attribute (-g). Honours the FC_* overrides; otherwise
# auto-detects. Sets the globals:
#   FC_DETECTED_FORMAT      GTF | GFF
#   FC_RESOLVED_FEATURE     the resolved -t value (e.g. exon, CDS)
#   FC_RESOLVED_ATTRIBUTE   the resolved -g value (e.g. gene_id, Parent)
#   FC_AVAILABLE_FEATURES   human-readable census of feature types found
#   FC_AVAILABLE_ATTRIBUTES human-readable list of attribute keys found
################################################################################

detect_annotation_format() {
    local annot="$1"
    [ -z "$annot" ] && { log_warn "detect_annotation_format: no annotation file given"; return 1; }
    [ -f "$annot" ] || { log_warn "detect_annotation_format: file not found — $annot"; return 1; }

    # Stream gz-compressed annotations transparently
    local reader="cat"
    case "$annot" in
        *.gz) reader="zcat" ;;
    esac

    # Sample up to 5000 real feature lines (skip comments / pragmas / blanks)
    local sample
    sample=$($reader "$annot" 2>/dev/null | grep -v '^#' | awk -F'\t' 'NF>=8' | head -5000)
    if [ -z "$sample" ]; then
        log_warn "Annotation '$annot' contains no parseable 9-column feature lines."
        return 1
    fi

    # ---- 1. Flavour: GTF uses  key "value";  — GFF3 uses  key=value; ----
    if [ "$FC_FORMAT" != "auto" ]; then
        FC_DETECTED_FORMAT=$(echo "$FC_FORMAT" | tr '[:lower:]' '[:upper:]')
        [ "$FC_DETECTED_FORMAT" = "GFF3" ] && FC_DETECTED_FORMAT="GFF"
    else
        local col9
        col9=$(echo "$sample" | awk -F'\t' '{print $9}' | head -300)
        if echo "$col9" | grep -qE '[A-Za-z_][A-Za-z0-9_]* +"[^"]*"'; then
            FC_DETECTED_FORMAT="GTF"
        elif echo "$col9" | grep -qE '[A-Za-z_][A-Za-z0-9_]*='; then
            FC_DETECTED_FORMAT="GFF"
        else
            case "$annot" in
                *.gtf|*.gtf.gz) FC_DETECTED_FORMAT="GTF" ;;
                *)              FC_DETECTED_FORMAT="GFF" ;;
            esac
        fi
    fi

    # ---- 2. Census of feature types present in column 3 ----
    local feat_list
    feat_list=$(echo "$sample" | awk -F'\t' '{print $3}' | sort -u)
    FC_AVAILABLE_FEATURES=$(echo "$sample" | awk -F'\t' '{print $3}' \
        | sort | uniq -c | sort -rn | awk '{printf "%s(%s) ", $2, $1}')

    _has_feature() { printf '%s\n' "$feat_list" | grep -qxF "$1"; }

    # ---- 3. Resolve -t (feature type) ----
    if [ "$FC_FEATURE_TYPE" != "auto" ]; then
        FC_RESOLVED_FEATURE="$FC_FEATURE_TYPE"
        _has_feature "$FC_RESOLVED_FEATURE" || \
            log_warn "Requested feature type '$FC_RESOLVED_FEATURE' is absent from $annot — counts may be empty."
    else
        if   _has_feature "exon";       then FC_RESOLVED_FEATURE="exon"
        elif _has_feature "CDS";        then FC_RESOLVED_FEATURE="CDS"
        elif _has_feature "gene";       then FC_RESOLVED_FEATURE="gene"
        elif _has_feature "transcript"; then FC_RESOLVED_FEATURE="transcript"
        elif _has_feature "mRNA";       then FC_RESOLVED_FEATURE="mRNA"
        else FC_RESOLVED_FEATURE=$(printf '%s\n' "$feat_list" | head -1)
        fi
    fi

    # ---- 4. Census of attribute keys present on the chosen feature rows ----
    local attr_keys
    if [ "$FC_DETECTED_FORMAT" = "GTF" ]; then
        attr_keys=$(echo "$sample" | awk -F'\t' -v ft="$FC_RESOLVED_FEATURE" '$3==ft{print $9}' \
            | grep -oE '[A-Za-z_][A-Za-z0-9_]* +"' | sed -E 's/ +"$//' | sort -u)
    else
        attr_keys=$(echo "$sample" | awk -F'\t' -v ft="$FC_RESOLVED_FEATURE" '$3==ft{print $9}' \
            | grep -oE '[A-Za-z_][A-Za-z0-9_]*=' | sed 's/=$//' | sort -u)
    fi
    [ -z "$attr_keys" ] && attr_keys=$(echo "$sample" | awk -F'\t' '{print $9}' \
        | grep -oE '[A-Za-z_][A-Za-z0-9_]*[ =]' | sed -E 's/[ =]$//' | sort -u)
    FC_AVAILABLE_ATTRIBUTES=$(printf '%s ' $attr_keys)

    _has_attr() { printf '%s\n' "$attr_keys" | grep -qxF "$1"; }

    # ---- 5. Resolve -g (grouping attribute) ----
    if [ "$FC_ATTRIBUTE_TYPE" != "auto" ]; then
        FC_RESOLVED_ATTRIBUTE="$FC_ATTRIBUTE_TYPE"
        _has_attr "$FC_RESOLVED_ATTRIBUTE" || \
            log_warn "Requested attribute '$FC_RESOLVED_ATTRIBUTE' not found on '$FC_RESOLVED_FEATURE' rows in $annot."
    elif [ "$FC_DETECTED_FORMAT" = "GTF" ]; then
        # Standard GTF (Ensembl/GENCODE/StringTie): genes keyed by gene_id
        if   _has_attr "gene_id";       then FC_RESOLVED_ATTRIBUTE="gene_id"
        elif _has_attr "gene";          then FC_RESOLVED_ATTRIBUTE="gene"
        elif _has_attr "transcript_id"; then FC_RESOLVED_ATTRIBUTE="transcript_id"
        else FC_RESOLVED_ATTRIBUTE=$(printf '%s\n' $attr_keys | head -1)
        fi
    else
        # GFF3 (Augustus / NCBI / Ensembl-GFF3): exon & CDS rows carry Parent,
        # gene rows carry ID. Prefer the key that rolls features up to a locus.
        if   [ "$FC_RESOLVED_FEATURE" = "gene" ] && _has_attr "ID"; then FC_RESOLVED_ATTRIBUTE="ID"
        elif _has_attr "gene_id"; then FC_RESOLVED_ATTRIBUTE="gene_id"
        elif _has_attr "Parent";  then FC_RESOLVED_ATTRIBUTE="Parent"
        elif _has_attr "gene";    then FC_RESOLVED_ATTRIBUTE="gene"
        elif _has_attr "ID";      then FC_RESOLVED_ATTRIBUTE="ID"
        else FC_RESOLVED_ATTRIBUTE=$(printf '%s\n' $attr_keys | head -1)
        fi
    fi

    export FC_DETECTED_FORMAT FC_RESOLVED_FEATURE FC_RESOLVED_ATTRIBUTE
    export FC_AVAILABLE_FEATURES FC_AVAILABLE_ATTRIBUTES
    return 0
}

run_quantification() {
    log_step "=== STEP 5: Quantifying gene expression with featureCounts ==="
    GTF_FILE=$(find "$REF_DIR" -maxdepth 1 \
        \( -name "*.gtf" -o -name "*.gff" -o -name "*.gff3" \
           -o -name "*.gtf.gz" -o -name "*.gff.gz" -o -name "*.gff3.gz" \) \
        2>/dev/null | head -1)
    [ -z "$GTF_FILE" ] && log_error "No annotation (GTF/GFF/GFF3) file found in $REF_DIR"

    # ---- Auto-detect annotation format and resolve featureCounts -t / -g ----
    if detect_annotation_format "$GTF_FILE"; then
        log_info "Annotation file      : $(basename "$GTF_FILE")"
        log_info "  Detected format    : ${FC_DETECTED_FORMAT}"
        log_info "  Feature types found: ${FC_AVAILABLE_FEATURES}"
        log_info "  Attribute keys     : ${FC_AVAILABLE_ATTRIBUTES}"
        log_info "  Resolved -t (feature)   : '${FC_RESOLVED_FEATURE}'"
        log_info "  Resolved -g (attribute) : '${FC_RESOLVED_ATTRIBUTE}'"
    else
        log_warn "Annotation auto-detection failed — using safe defaults (-t exon -g gene_id)."
        FC_DETECTED_FORMAT="GTF"
        FC_RESOLVED_FEATURE="exon"
        FC_RESOLVED_ATTRIBUTE="gene_id"
        FC_AVAILABLE_FEATURES="(detection failed)"
        FC_AVAILABLE_ATTRIBUTES="(detection failed)"
    fi

    bam_files=$(tail -n +2 samples.txt | awk -F'\t' '{print "'"$OUTPUT_DIR"'/alignment/"$2".sorted.bam"}' | tr '\n' ' ')

    # Assemble optional featureCounts arguments
    local fc_extra=()
    [ -n "$FC_EXTRA_ATTRIBUTES" ] && fc_extra+=( --extraAttributes "$FC_EXTRA_ATTRIBUTES" )
    # Subread >= 2.0.2 requires --countReadPairs to count fragments for -p libraries
    if featureCounts 2>&1 | grep -q -- '--countReadPairs'; then
        fc_extra+=( --countReadPairs )
    fi

    log_info "Running featureCounts (-F GTF parser handles both GTF and GFF3 attribute syntax)..."
    featureCounts -T "$THREADS" -p ${fc_extra[@]+"${fc_extra[@]}"} \
        -F GTF \
        -t "$FC_RESOLVED_FEATURE" \
        -g "$FC_RESOLVED_ATTRIBUTE" \
        -s "$FC_STRAND" \
        -a "$GTF_FILE" \
        -o "$OUTPUT_DIR/quantification/gene_counts.txt" \
        $bam_files \
        > "$LOG_DIR/featurecounts/featurecounts.log" 2>&1 \
        || log_error "featureCounts failed (see $LOG_DIR/featurecounts/featurecounts.log)"

    # Persist resolved settings so the HTML report can document them
    cat > "$OUTPUT_DIR/quantification/featurecounts_settings.txt" << FC_SETTINGS_EOF
Annotation file              : $GTF_FILE
Detected annotation format   : $FC_DETECTED_FORMAT
Feature types in file        : $FC_AVAILABLE_FEATURES
Attribute keys in file       : $FC_AVAILABLE_ATTRIBUTES
Resolved -t (feature type)   : $FC_RESOLVED_FEATURE
Resolved -g (group attribute): $FC_RESOLVED_ATTRIBUTE
Strandedness -s              : $FC_STRAND
FC_SETTINGS_EOF

    log_info "Gene quantification completed (format=$FC_DETECTED_FORMAT, -t $FC_RESOLVED_FEATURE, -g $FC_RESOLVED_ATTRIBUTE)"
}

merge_matrices() {
    log_step "=== STEP 6: Creating expression matrices ==="
    cat > $TEMP_DIR/merge_matrices.R << 'R_EOF'
library(edgeR)
counts_data <- read.delim("output/quantification/gene_counts.txt",
                          comment.char = "#", stringsAsFactors = FALSE)
count_cols <- grep("\\.sorted\\.bam$", colnames(counts_data))
counts <- counts_data[, count_cols]
genes  <- counts_data[, c("Geneid","Chr","Start","End","Strand","Length")]
colnames(counts) <- gsub(".*alignment[./]|[.]sorted[.]bam","", colnames(counts))
colnames(counts) <- gsub("^\\.+","", colnames(counts))
rownames(counts) <- genes$Geneid
output_counts <- cbind(genes, counts)
write.table(output_counts,"output/genes.counts.matrix",sep="\t",quote=FALSE,row.names=FALSE)
tpm <- counts
for (i in 1:ncol(tpm)) {
    tpm[,i] <- (counts[,i]/genes$Length)*1e6 / sum(counts[,i]/genes$Length)
}
write.table(cbind(genes,tpm),"output/genes.TPM.matrix",sep="\t",quote=FALSE,row.names=FALSE)
dge <- DGEList(counts=counts)
dge <- calcNormFactors(dge, method="TMM")
tmm_counts <- cpm(dge, log=FALSE)
write.table(cbind(genes,tmm_counts),"output/genes.TMM.EXPR.matrix",sep="\t",quote=FALSE,row.names=FALSE)
cat("Expression matrices created successfully\n")
R_EOF
    Rscript $TEMP_DIR/merge_matrices.R > $LOG_DIR/merge_matrices.log 2>&1 || \
        log_error "Failed to create expression matrices"
    log_info "Expression matrices created"
}

run_DE_analysis() {
    log_step "=== STEP 7: Running differential expression analysis ==="
    cat > $TEMP_DIR/de_analysis.R << 'R_EOF'
library(DESeq2); library(dplyr)
padj_cut <- as.numeric(Sys.getenv("PADJ_CUTOFF", "0.05"))
lfc_cut  <- as.numeric(Sys.getenv("LOG2FC_CUTOFF", "1.0"))
samples <- read.delim("samples.txt", stringsAsFactors=FALSE)
counts_data <- read.delim("output/genes.counts.matrix", stringsAsFactors=FALSE)
colnames(counts_data) <- gsub("^\\.\\.","", colnames(counts_data))
count_matrix <- counts_data %>% select(-Chr,-Start,-End,-Strand,-Length)

# ==== 新增：调试代码块 ====
cat("\n=== 调试信息：样本名匹配检查 ===\n")
cat("1. samples$sample_id 的内容:\n")
print(samples$sample_id)
cat("\n2. count_matrix 的列名:\n")
print(colnames(count_matrix))
cat("\n3. 检查 samples$sample_id 中的每个样本是否都在 count_matrix 的列名中:\n")
match_check <- samples$sample_id %in% colnames(count_matrix)
names(match_check) <- samples$sample_id
print(match_check)
cat("\n4. 不在 count_matrix 列名中的样本:\n")
missing_samples <- setdiff(samples$sample_id, colnames(count_matrix))
print(missing_samples)
if (length(missing_samples) > 0) {
  cat("!!! 发现不匹配的样本。请检查上述输出。\n")
  # 可在此处停止执行，以便检查
  # stop("存在样本不匹配，请检查。")
}
# ==== 调试结束 ====

rownames(count_matrix) <- count_matrix$Geneid; count_matrix$Geneid <- NULL
count_matrix <- count_matrix[, samples$sample_id]
dds <- DESeqDataSetFromMatrix(countData=count_matrix, colData=samples, design=~group)
dds <- DESeq(dds)
groups <- unique(samples$group)
comparisons <- combn(groups, 2, simplify=FALSE)
for (comp in comparisons) {
    cn <- paste0(comp[1],"_vs_",comp[2])
    res <- results(dds, contrast=c("group",comp[1],comp[2]))
    res_df <- as.data.frame(res) %>% tibble::rownames_to_column("gene_id") %>% arrange(padj)
    write.table(res_df, paste0("output/DE_results/",cn,".all_genes.txt"),
                sep="\t",quote=FALSE,row.names=FALSE)
    sig <- res_df %>% filter(!is.na(padj), padj < padj_cut, abs(log2FoldChange) > lfc_cut)
    write.table(sig, paste0("output/DE_results/",cn,".significant.txt"),
                sep="\t",quote=FALSE,row.names=FALSE)
    cat(sprintf("  %s: %d significant DEGs (padj<%g, |log2FC|>%g)\n", cn, nrow(sig), padj_cut, lfc_cut))
}
# Save normalized counts for downstream use
vsd <- vst(dds, blind=FALSE)
write.table(as.data.frame(assay(vsd)) %>% tibble::rownames_to_column("gene_id"),
            "output/DE_results/vst_normalized_counts.txt",
            sep="\t", quote=FALSE, row.names=FALSE)
cat("Differential expression analysis completed\n")
R_EOF
    Rscript $TEMP_DIR/de_analysis.R > $LOG_DIR/deseq2/de_analysis.log 2>&1 || \
        log_error "DESeq2 analysis failed"

    # ---- DE Visualization: Volcano plots, Heatmaps, PCA ----
    cat > $TEMP_DIR/de_visualization.py << PYTHON_EOF
#!/usr/bin/env python3
"""Publication-quality DE visualizations: volcano plots, heatmaps, PCA."""
import os, sys, glob, warnings
import pandas as pd
import numpy as np
warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap

$(generate_python_palette_block)

print("=" * 80)
print(f"DE Visualization (Volcano · Heatmap · PCA)  [{_PALETTE_NAME} palette]")
print("=" * 80)

de_dir   = "output/DE_results"
fig_dir  = "output/figures"
os.makedirs(fig_dir, exist_ok=True)

padj_cut  = float(os.environ.get("PADJ_CUTOFF", "0.05"))
lfc_cut   = float(os.environ.get("LOG2FC_CUTOFF", "1.0"))
samples   = pd.read_csv("samples.txt", sep="\t")

# ──────────────────────────────────────────────────────────────
# Helper: annotate top genes on volcano
# ──────────────────────────────────────────────────────────────
def _annotate_top(ax, df, n=10):
    """Label the n most significant DEGs."""
    top = df.nsmallest(n, "padj")
    for _, r in top.iterrows():
        ax.annotate(r["gene_id"],
                     xy=(r["log2FoldChange"], r["neg_log10_padj"]),
                     fontsize=5.5, fontstyle="italic", color="#333333",
                     xytext=(4, 4), textcoords="offset points",
                     arrowprops=dict(arrowstyle="-", color="#999999", lw=0.4))

# ══════════════════════════════════════════════════════════════
# 1. VOLCANO PLOTS
# ══════════════════════════════════════════════════════════════
all_files = sorted(glob.glob(os.path.join(de_dir, "*.all_genes.txt")))
if all_files:
    n_comp = len(all_files)
    cols = min(3, n_comp)
    rows = int(np.ceil(n_comp / cols))
    fig_w = 5.5 * cols
    fig_h = 5.0 * rows

    # ---- Individual volcano plots (high-res, one per comparison) ----
    for de_file in all_files:
        comp = os.path.basename(de_file).replace(".all_genes.txt", "")
        df = pd.read_csv(de_file, sep="\t")
        df = df.dropna(subset=["padj", "log2FoldChange"])
        df["neg_log10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))

        # Classify genes
        df["category"] = "NS"
        df.loc[(df["padj"] < padj_cut) & (df["log2FoldChange"] >  lfc_cut), "category"] = "Up"
        df.loc[(df["padj"] < padj_cut) & (df["log2FoldChange"] < -lfc_cut), "category"] = "Down"

        n_up   = (df["category"] == "Up").sum()
        n_down = (df["category"] == "Down").sum()
        color_map = {"Up": COLOR_UP, "Down": COLOR_DOWN, "NS": COLOR_NS}

        fig, ax = plt.subplots(figsize=(6.5, 5.5))
        for cat in ["NS", "Down", "Up"]:  # draw NS first so it's behind
            sub = df[df["category"] == cat]
            ax.scatter(sub["log2FoldChange"], sub["neg_log10_padj"],
                       s=6, alpha=0.55 if cat == "NS" else 0.78,
                       c=color_map[cat], edgecolors="none",
                       label=f"{cat} ({len(sub):,})", rasterized=True)

        ax.axhline(-np.log10(padj_cut), color="#888888", ls="--", lw=0.6, alpha=0.7)
        ax.axvline( lfc_cut, color="#888888", ls="--", lw=0.6, alpha=0.7)
        ax.axvline(-lfc_cut, color="#888888", ls="--", lw=0.6, alpha=0.7)

        _annotate_top(ax, df[df["category"].isin(["Up", "Down"])], n=12)

        ax.set_xlabel("log₂(Fold Change)", fontsize=11)
        ax.set_ylabel("−log₁₀(adjusted p-value)", fontsize=11)
        ax.set_title(f"{comp.replace('_', ' ')}   (↑{n_up}  ↓{n_down})",
                      fontsize=12, fontweight="bold")
        ax.legend(loc="upper right", fontsize=8, framealpha=0.9, markerscale=2)
        sns.despine(ax=ax)
        plt.tight_layout()
        plt.savefig(f"{fig_dir}/{comp}_volcano.pdf", dpi=300)
        plt.savefig(f"{fig_dir}/{comp}_volcano.png", dpi=200)
        plt.close()
        print(f"  Volcano: {comp}  (Up={n_up}, Down={n_down})")

    # ---- Combined volcano panel ----
    if n_comp > 1:
        fig, axes = plt.subplots(rows, cols, figsize=(fig_w, fig_h), squeeze=False)
        axes_flat = axes.flatten()
        for idx, de_file in enumerate(all_files):
            ax = axes_flat[idx]
            comp = os.path.basename(de_file).replace(".all_genes.txt", "")
            df = pd.read_csv(de_file, sep="\t").dropna(subset=["padj", "log2FoldChange"])
            df["neg_log10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))
            df["category"] = "NS"
            df.loc[(df["padj"] < padj_cut) & (df["log2FoldChange"] >  lfc_cut), "category"] = "Up"
            df.loc[(df["padj"] < padj_cut) & (df["log2FoldChange"] < -lfc_cut), "category"] = "Down"
            cm = {"Up": COLOR_UP, "Down": COLOR_DOWN, "NS": COLOR_NS}
            for cat in ["NS", "Down", "Up"]:
                sub = df[df["category"] == cat]
                ax.scatter(sub["log2FoldChange"], sub["neg_log10_padj"],
                           s=4, alpha=0.5 if cat == "NS" else 0.75,
                           c=cm[cat], edgecolors="none", rasterized=True)
            ax.axhline(-np.log10(padj_cut), color="#888", ls="--", lw=0.5)
            ax.axvline( lfc_cut, color="#888", ls="--", lw=0.5)
            ax.axvline(-lfc_cut, color="#888", ls="--", lw=0.5)
            n_up   = (df["category"] == "Up").sum()
            n_down = (df["category"] == "Down").sum()
            ax.set_title(f"{comp.replace('_',' ')}  (↑{n_up} ↓{n_down})", fontsize=9, fontweight="bold")
            ax.set_xlabel("log₂FC", fontsize=8); ax.set_ylabel("−log₁₀(padj)", fontsize=8)
            ax.tick_params(labelsize=7)
            sns.despine(ax=ax)
        for j in range(idx + 1, len(axes_flat)):
            axes_flat[j].set_visible(False)
        plt.suptitle(f"Volcano Plots — All Comparisons  [{_PALETTE_NAME}]",
                      fontsize=14, fontweight="bold", y=1.01)
        plt.tight_layout()
        plt.savefig(f"{fig_dir}/all_volcano_combined.pdf", dpi=300)
        plt.close()

# ══════════════════════════════════════════════════════════════
# 2. DE HEATMAP (top DEGs across all comparisons)
# ══════════════════════════════════════════════════════════════
sig_files = sorted(glob.glob(os.path.join(de_dir, "*.significant.txt")))
all_sig_genes = set()
for sf in sig_files:
    try:
        sdf = pd.read_csv(sf, sep="\t")
        # Take top 25 per comparison by |log2FC| to avoid overcrowding
        top = sdf.reindex(sdf["log2FoldChange"].abs().nlargest(25).index)
        all_sig_genes.update(top["gene_id"].tolist())
    except Exception:
        pass

if all_sig_genes:
    vst_file = os.path.join(de_dir, "vst_normalized_counts.txt")
    tpm_file = "output/genes.TPM.matrix"
    expr_file = vst_file if os.path.exists(vst_file) else tpm_file
    expr = pd.read_csv(expr_file, sep="\t")
    expr.columns = [c.lstrip('.') for c in expr.columns]
    _meta = {'Geneid','Chr','Start','End','Strand','Length'}
    gene_col = "Geneid" if "Geneid" in expr.columns else "gene_id"
    sample_cols = [c for c in expr.columns if c not in _meta and c != gene_col]
    valid_samples = [s for s in samples["sample_id"] if s in sample_cols]
    expr.set_index(gene_col, inplace=True)
    genes_present = [g for g in all_sig_genes if g in expr.index]

    if genes_present and valid_samples:
        heat_data = expr.loc[genes_present, valid_samples].astype(float)
        # Z-score per gene
        heat_z = heat_data.subtract(heat_data.mean(axis=1), axis=0).divide(
                    heat_data.std(axis=1).clip(lower=1e-9), axis=0)
        heat_z = heat_z.clip(-3, 3)

        # Limit to top 60 genes for readability
        if len(genes_present) > 60:
            gene_var = heat_z.var(axis=1)
            genes_present = gene_var.nlargest(60).index.tolist()
            heat_z = heat_z.loc[genes_present]

        # Build column annotation colors
        group_map = samples.set_index("sample_id")["group"].to_dict()
        group_labels = [group_map.get(s, "?") for s in valid_samples]
        unique_groups = sorted(set(group_labels))
        group_color_map = {g: PALETTE[i % len(PALETTE)] for i, g in enumerate(unique_groups)}
        col_colors = pd.Series([group_color_map[g] for g in group_labels], index=valid_samples)

        fig_height = max(8, len(heat_z) * 0.18 + 2)
        fig_width  = max(8, len(valid_samples) * 0.5 + 3)
        g = sns.clustermap(heat_z, cmap=CMAP_DIV, center=0,
                            col_colors=col_colors,
                            figsize=(fig_width, fig_height),
                            linewidths=0.15, linecolor="#EEEEEE",
                            xticklabels=True, yticklabels=True,
                            cbar_kws={"label": "z-score", "shrink": 0.6},
                            dendrogram_ratio=(0.08, 0.12),
                            row_cluster=True, col_cluster=True)
        g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontsize=5.5, fontstyle="italic")
        g.ax_heatmap.set_xticklabels(g.ax_heatmap.get_xticklabels(), fontsize=7, rotation=45, ha="right")
        g.fig.suptitle(f"Top DEGs Heatmap  [{_PALETTE_NAME}]", fontsize=13, fontweight="bold", y=1.02)
        # Add legend for group colors
        from matplotlib.patches import Patch
        handles = [Patch(facecolor=group_color_map[g], label=g) for g in unique_groups]
        g.ax_heatmap.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.06, 1.0),
                             fontsize=7, title="Group", title_fontsize=8, framealpha=0.9)
        plt.savefig(f"{fig_dir}/DEG_heatmap.pdf", dpi=300, bbox_inches="tight")
        plt.savefig(f"{fig_dir}/DEG_heatmap.png", dpi=200, bbox_inches="tight")
        plt.close()
        print(f"  Heatmap: {len(heat_z)} DEGs × {len(valid_samples)} samples")

# ══════════════════════════════════════════════════════════════
# 3. PCA of all samples
# ══════════════════════════════════════════════════════════════
try:
    tpm = pd.read_csv("output/genes.TPM.matrix", sep="\t")
    tpm.columns = [c.lstrip('.') for c in tpm.columns]
    _meta = {'Geneid','Chr','Start','End','Strand','Length'}
    s_cols = [c for c in tpm.columns if c not in _meta]
    valid_s = [s for s in samples["sample_id"] if s in s_cols]
    if len(valid_s) >= 3:
        X = tpm[valid_s].T.values
        from sklearn.decomposition import PCA as _PCA
        pca = _PCA(n_components=min(2, len(valid_s)))
        coords = pca.fit_transform(X)
        grp = samples.set_index("sample_id").loc[valid_s, "group"]
        unique_g = sorted(grp.unique())
        g_cmap = {g: PALETTE[i % len(PALETTE)] for i, g in enumerate(unique_g)}

        fig, ax = plt.subplots(figsize=(7, 5.5))
        for g in unique_g:
            mask = grp == g
            ax.scatter(coords[mask, 0], coords[mask, 1],
                       s=70, c=g_cmap[g], label=g, edgecolors="white", linewidths=0.6, alpha=0.85)
            for j, sid in enumerate(grp.index[mask]):
                ax.annotate(sid, (coords[mask, 0][j], coords[mask, 1][j]),
                            fontsize=5.5, alpha=0.7, xytext=(4, 4), textcoords="offset points")
        ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)", fontsize=11)
        if pca.n_components_ >= 2:
            ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)", fontsize=11)
        ax.set_title(f"PCA — All Samples  [{_PALETTE_NAME}]", fontsize=12, fontweight="bold")
        ax.legend(fontsize=9, framealpha=0.9)
        sns.despine(ax=ax)
        plt.tight_layout()
        plt.savefig(f"{fig_dir}/PCA_all_samples.pdf", dpi=300)
        plt.savefig(f"{fig_dir}/PCA_all_samples.png", dpi=200)
        plt.close()
        print(f"  PCA: {len(valid_s)} samples, {len(unique_g)} groups")
except Exception as e:
    print(f"  PCA skipped: {e}")

# ══════════════════════════════════════════════════════════════
# 4. DEG bar summary
# ══════════════════════════════════════════════════════════════
if sig_files:
    summary_rows = []
    for sf in sig_files:
        comp = os.path.basename(sf).replace(".significant.txt", "")
        try:
            sdf = pd.read_csv(sf, sep="\t")
            n_up   = (sdf["log2FoldChange"] > 0).sum()
            n_down = (sdf["log2FoldChange"] < 0).sum()
            summary_rows.append({"Comparison": comp, "Up": n_up, "Down": n_down})
        except Exception:
            pass
    if summary_rows:
        sdf = pd.DataFrame(summary_rows)
        fig, ax = plt.subplots(figsize=(max(5, len(sdf)*1.2), 4.5))
        x = np.arange(len(sdf))
        ax.bar(x - 0.18, sdf["Up"],  0.35, color=COLOR_UP,   edgecolor="white", label="Upregulated")
        ax.bar(x + 0.18, sdf["Down"], 0.35, color=COLOR_DOWN, edgecolor="white", label="Downregulated")
        ax.set_xticks(x)
        ax.set_xticklabels(sdf["Comparison"].str.replace("_", " "), rotation=30, ha="right", fontsize=8)
        ax.set_ylabel("Number of DEGs")
        ax.set_title(f"Differentially Expressed Genes Summary  [{_PALETTE_NAME}]",
                      fontsize=12, fontweight="bold")
        ax.legend(framealpha=0.9)
        for i, row in sdf.iterrows():
            ax.text(i - 0.18, row["Up"]  + 0.5, str(row["Up"]),   ha="center", va="bottom", fontsize=7)
            ax.text(i + 0.18, row["Down"] + 0.5, str(row["Down"]), ha="center", va="bottom", fontsize=7)
        sns.despine(ax=ax)
        plt.tight_layout()
        plt.savefig(f"{fig_dir}/DEG_summary_barplot.pdf", dpi=300)
        plt.close()
        print(f"  Summary bar: {len(sdf)} comparisons")

print("\nDE visualization completed")
PYTHON_EOF

    python3 $TEMP_DIR/de_visualization.py > $LOG_DIR/deseq2/de_visualization.log 2>&1 || \
        log_warn "DE visualization had issues. Check: $LOG_DIR/deseq2/de_visualization.log"

    log_info "Differential expression analysis completed"
}

################################################################################
# EGGNOG ENRICHMENT + BUBBLE PLOTS  (with journal palette)
################################################################################

run_eggnog_enrichment() {
    log_step "=== EggNOG annotation & enrichment with bubble plots ==="

    # ---- Run EggNOG-mapper ----
    cat > $TEMP_DIR/run_eggnog.sh << 'BASH_INNER'
#!/bin/bash
set -euo pipefail
GENOME_FA=$(find gene-seq -maxdepth 1 \( -name "*.fa" -o -name "*.fasta" \) | head -1)
GTF_FILE=$(find gene-seq -maxdepth 1 \( -name "*.gtf" -o -name "*.gff" -o -name "*.gff3" \) | head -1)
if [ -f "output/eggnog_enrichment/eggnog_results.emapper.annotations" ]; then
    echo "EggNOG annotations already exist. Skipping."; exit 0
fi
if command -v gffread &> /dev/null; then
    echo "Extracting protein sequences with gffread..."
    gffread "$GTF_FILE" -g "$GENOME_FA" -y output/eggnog_enrichment/proteins.fa
    sed -i '/^[^>]/s/\./X/g' output/eggnog_enrichment/proteins.fa
    QUERY_FA="output/eggnog_enrichment/proteins.fa"
elif [ -f gene-seq/cds.fa ] || [ -f gene-seq/proteins.fa ]; then
    QUERY_FA=$(find gene-seq -maxdepth 1 \( -name "proteins.fa" -o -name "cds.fa" \) | head -1)
else
    QUERY_FA="$GENOME_FA"
fi
if command -v emapper.py &> /dev/null; then
    emapper.py -i "$QUERY_FA" \
        --output output/eggnog_enrichment/eggnog_results \
        --cpu ${THREADS:-8} \
        --tax_scope ${EGGNOG_DB:-fungi} \
        --sensmode ${EGGNOG_SENSMODE:-more-sensitive} \
        --go_evidence non-electronic --override \
        2>&1 | tee logs/advanced/eggnog_mapper.log
else
    echo "ERROR: emapper.py not found."; exit 1
fi
BASH_INNER

    chmod +x $TEMP_DIR/run_eggnog.sh
    $TEMP_DIR/run_eggnog.sh > $LOG_DIR/advanced/eggnog_run.log 2>&1 || {
        log_warn "EggNOG-mapper failed. Check: $LOG_DIR/advanced/eggnog_run.log"
    }

    # ---- Enrichment + bubble plots ----
    cat > $TEMP_DIR/eggnog_enrich_bubble.py << PYTHON_EOF
#!/usr/bin/env python3
"""EggNOG enrichment with journal-quality bubble plots."""
import os, sys, re, warnings
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
warnings.filterwarnings("ignore")

$(generate_python_palette_block)

print("="*80)
print(f"EggNOG Functional Enrichment & Bubble Plots  [{_PALETTE_NAME} palette]")
print("="*80)

EGGNOG_FILE = "output/eggnog_enrichment/eggnog_results.emapper.annotations"
if not os.path.exists(EGGNOG_FILE):
    print(f"ERROR: {EGGNOG_FILE} not found."); sys.exit(1)

print("\nParsing EggNOG annotations...")
eggnog_rows = []
with open(EGGNOG_FILE) as fh:
    for line in fh:
        if line.startswith("#"): continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 12: continue
        query   = parts[0].strip()
        kos_raw = parts[11].strip()
        desc    = parts[7].strip()
        if kos_raw in ("", "-"): continue
        for ko_entry in kos_raw.split(","):
            ko = ko_entry.replace("ko:","").strip()
            if re.match(r'^K\d{5}$', ko):
                eggnog_rows.append({"gene_id": query, "KO": ko, "function": desc})

eggnog_df = pd.DataFrame(eggnog_rows)
print(f"  Parsed {len(eggnog_df)} gene-KO mappings")
if eggnog_df.empty: sys.exit(0)

eggnog_df.to_csv("output/eggnog_enrichment/gene_ko_function_mapping.tsv", sep="\t", index=False)
ko_func = (eggnog_df.groupby("KO")["function"].agg(lambda x: x.value_counts().index[0]).to_dict())
background_genes = set(eggnog_df["gene_id"].unique())
background_ko    = eggnog_df.groupby("KO")["gene_id"].apply(set).to_dict()

de_dir = "output/DE_results"
de_files = sorted([f for f in os.listdir(de_dir) if f.endswith(".significant.txt")])
if not de_files: sys.exit(0)

for de_file in de_files:
    comparison = de_file.replace(".significant.txt","")
    print(f"\n--- {comparison} ---")
    de = pd.read_csv(os.path.join(de_dir, de_file), sep="\t")
    if de.empty: continue

    de["gene_id"] = de["gene_id"].astype(str)
    de_genes = set(de["gene_id"].unique())
    de_with_ko = eggnog_df[eggnog_df["gene_id"].isin(de_genes)].copy()
    if de_with_ko.empty: continue

    de_dir_map = de.set_index("gene_id")["log2FoldChange"].to_dict()
    de_with_ko["direction"] = de_with_ko["gene_id"].map(lambda g: "up" if de_dir_map.get(g,0)>0 else "down")
    de_with_ko["log2FC"] = de_with_ko["gene_id"].map(lambda g: de_dir_map.get(g,0))

    n_bg = len(background_genes)
    n_de = len(de_genes & background_genes)
    enrich_rows = []
    for ko, bg_set in background_ko.items():
        k = len(de_genes & bg_set)
        K = len(bg_set)
        if k == 0: continue
        table = [[k, n_de - k], [K - k, n_bg - n_de - (K - k)]]
        odds, pval = fisher_exact(table, alternative="greater")
        enrich_rows.append({"KO":ko, "Function":ko_func.get(ko,""), "DEG_count":k,
                            "Background_count":K, "GeneRatio":f"{k}/{n_de}",
                            "BgRatio":f"{K}/{n_bg}", "pvalue":pval, "OddsRatio":odds})

    if not enrich_rows: continue
    enrich_df = pd.DataFrame(enrich_rows)
    _, padj, _, _ = multipletests(enrich_df["pvalue"], method="fdr_bh")
    enrich_df["padj"] = padj
    enrich_df = enrich_df.sort_values("pvalue")
    enrich_df.to_csv(f"output/eggnog_enrichment/{comparison}_ko_enrichment.tsv", sep="\t", index=False)

    sig_enrich = enrich_df[enrich_df["padj"] < 0.05].copy()

    # ---- Bubble plot with journal palette ----
    plot_df = sig_enrich.head(30).copy() if len(sig_enrich) > 0 else enrich_df.head(20).copy()
    plot_df["neg_log10_padj"] = -np.log10(plot_df["padj"].clip(lower=1e-300))
    plot_df["GeneRatio_num"] = plot_df.apply(
        lambda r: int(r["GeneRatio"].split("/")[0]) / max(int(r["GeneRatio"].split("/")[1]),1), axis=1)
    plot_df["label"] = plot_df["KO"] + " | " + plot_df["Function"].str[:50]

    fig, ax = plt.subplots(figsize=(12, max(6, len(plot_df)*0.35)))
    scatter = ax.scatter(
        plot_df["GeneRatio_num"], range(len(plot_df)),
        s=plot_df["DEG_count"]*40,
        c=plot_df["neg_log10_padj"],
        cmap=CMAP_SEQ,
        edgecolors="#333333", linewidths=0.5, alpha=0.85)
    ax.set_yticks(range(len(plot_df)))
    ax.set_yticklabels(plot_df["label"].values, fontsize=8)
    ax.set_xlabel("Gene Ratio", fontsize=11)
    ax.set_title(f"EggNOG KO Enrichment — {comparison}  [{_PALETTE_NAME}]", fontsize=13, fontweight="bold")
    ax.invert_yaxis()
    cbar = plt.colorbar(scatter, ax=ax, pad=0.02)
    cbar.set_label("-log₁₀(padj)", fontsize=10)
    for sz in [2,5,10]:
        ax.scatter([],[], s=sz*40, c=PALETTE[5], edgecolors="#333333", linewidths=0.5, label=f"{sz} DEGs")
    ax.legend(title="DEG count", loc="lower right", framealpha=0.9, fontsize=8)
    plt.tight_layout()
    plt.savefig(f"output/eggnog_enrichment/{comparison}_bubble_plot.pdf", dpi=300)
    plt.savefig(f"output/eggnog_enrichment/{comparison}_bubble_plot.png", dpi=200)
    plt.close()
    print(f"  Bubble plot saved.")

    three_col = de_with_ko[["gene_id","KO","function","direction","log2FC"]].copy()
    three_col.rename(columns={"gene_id":"GeneName"}, inplace=True)
    three_col.to_csv(f"output/eggnog_enrichment/{comparison}_gene_ko_function.tsv", sep="\t", index=False)

    sankey_rows = []
    for ko in sig_enrich["KO"].values:
        sub = de_with_ko[de_with_ko["KO"] == ko]
        func_name = ko_func.get(ko,"")
        for _, row in sub.iterrows():
            sankey_rows.append({"Pathway":func_name[:60], "KO":ko, "gene_id":row["gene_id"],
                                "direction":row["direction"], "Strain":comparison})
    if sankey_rows:
        pd.DataFrame(sankey_rows).to_csv(f"output/sankey_data/{comparison}_sankey_input.csv", index=False)

print("\nEggNOG enrichment completed")
PYTHON_EOF

    python3 $TEMP_DIR/eggnog_enrich_bubble.py > $LOG_DIR/advanced/eggnog_enrich.log 2>&1
    if [ $? -eq 0 ]; then log_info "EggNOG enrichment & bubble plots completed"
    else log_warn "EggNOG enrichment had issues. Check: $LOG_DIR/advanced/eggnog_enrich.log"; fi
}

################################################################################
# ENHANCED MACHINE LEARNING MODULE  (with journal palette)
################################################################################

run_machine_learning_analysis() {
    log_step "=== Enhanced ML for key regulatory factors ==="

    cat > $TEMP_DIR/ml_analysis_v3.py << PYTHON_EOF
#!/usr/bin/env python3
"""Enhanced ML module v3 with journal-quality visualizations."""
import os, re, warnings, sys
import pandas as pd
import numpy as np
from collections import OrderedDict
warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

$(generate_python_palette_block)

from sklearn.ensemble import (RandomForestClassifier, GradientBoostingClassifier,
                               AdaBoostClassifier, ExtraTreesClassifier)
from sklearn.svm import SVC
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.neural_network import MLPClassifier
from sklearn.model_selection import (cross_val_score, train_test_split,
                                      StratifiedKFold, LeaveOneOut)
from sklearn.preprocessing import StandardScaler, LabelEncoder
from sklearn.feature_selection import SelectKBest, mutual_info_classif, RFE
from sklearn.metrics import confusion_matrix, classification_report, accuracy_score

print("="*80)
print(f"Enhanced ML Analysis  [{_PALETTE_NAME} palette]")
print("="*80)

expr_data = pd.read_csv("output/genes.TPM.matrix", sep="\t")
samples_data = pd.read_csv("samples.txt", sep="\t")
_meta = {'Geneid','Chr','Start','End','Strand','Length'}
expr_data.columns = [c.lstrip('.') if c not in _meta else c for c in expr_data.columns]
meta_cols = list(_meta)
gene_cols = [c for c in expr_data.columns if c not in meta_cols]
valid_samples = [s for s in samples_data['sample_id'] if s in gene_cols]
if not valid_samples: sys.exit(1)
samples_data = samples_data[samples_data['sample_id'].isin(valid_samples)].reset_index(drop=True)

gene_ids = expr_data['Geneid'].values
X_full = expr_data[valid_samples].T
X_full.columns = gene_ids
X_full.index = valid_samples
y = samples_data.set_index('sample_id').loc[valid_samples, 'group']

print(f"Samples: {X_full.shape[0]}  Genes: {X_full.shape[1]}")

var = X_full.var(axis=0)
X_filt = X_full.loc[:, var > var.quantile(0.25)]

n_feat = min(int(os.environ.get("ML_N_FEATURES","100")), X_filt.shape[1])
sel = SelectKBest(mutual_info_classif, k=n_feat)
X_sel = pd.DataFrame(sel.fit_transform(X_filt, y), index=X_filt.index,
                     columns=X_filt.columns[sel.get_support()])
selected_genes = list(X_sel.columns)

do_strat = all(y.value_counts() >= 2)
X_train, X_test, y_train, y_test = train_test_split(
    X_sel, y, test_size=float(os.environ.get("ML_TEST_SIZE", "0.2")), random_state=42, stratify=y if do_strat else None)

scaler = StandardScaler()
X_tr = scaler.fit_transform(X_train)
X_te = scaler.transform(X_test)

models = OrderedDict([
    ("Random Forest",       RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=-1)),
    ("Extra Trees",         ExtraTreesClassifier(n_estimators=200, random_state=42, n_jobs=-1)),
    ("Gradient Boosting",   GradientBoostingClassifier(n_estimators=150, random_state=42)),
    ("AdaBoost",            AdaBoostClassifier(n_estimators=100, random_state=42)),
    ("Logistic Regression", LogisticRegression(max_iter=2000, random_state=42, multi_class="multinomial")),
    ("SVM (RBF)",           SVC(kernel='rbf', probability=True, random_state=42)),
    ("KNN",                 KNeighborsClassifier(n_neighbors=min(5, len(X_train)-1))),
    ("MLP",                 MLPClassifier(hidden_layer_sizes=(64,32), max_iter=500, random_state=42)),
])

min_class = y_train.value_counts().min()
if len(X_tr) < 6:
    cv = LeaveOneOut(); cv_label = "LOO"
elif min_class < 2:
    cv = min(3, len(X_tr)); cv_label = f"{cv}-fold"
else:
    ns = min(5, min_class, len(X_tr))
    cv = StratifiedKFold(ns, shuffle=True, random_state=42); cv_label = f"Stratified {ns}-fold"

results = []
fitted_models = {}
for name, mdl in models.items():
    try:
        cv_scores = cross_val_score(mdl, X_tr, y_train, cv=cv, scoring='accuracy')
    except Exception:
        mdl.fit(X_tr, y_train)
        cv_scores = np.array([mdl.score(X_tr, y_train)])
    mdl.fit(X_tr, y_train)
    tr_acc = mdl.score(X_tr, y_train)
    te_acc = mdl.score(X_te, y_test)
    results.append({"Model":name, "CV_mean":cv_scores.mean(),
                    "CV_std":cv_scores.std(), "Train":tr_acc, "Test":te_acc})
    fitted_models[name] = mdl
    print(f"  {name:25s}  CV={cv_scores.mean():.3f}±{cv_scores.std():.3f}  "
          f"Train={tr_acc:.3f}  Test={te_acc:.3f}")

res_df = pd.DataFrame(results).sort_values("Test", ascending=False)
res_df.to_csv("output/machine_learning/model_performance.csv", index=False)

# ---- Model comparison bar chart with journal palette ----
fig, ax = plt.subplots(figsize=(10,6))
x = np.arange(len(res_df))
w = 0.25
ax.bar(x-w, res_df["CV_mean"], w, yerr=res_df["CV_std"], label="CV", capsize=3, color=PALETTE[0], edgecolor="white")
ax.bar(x,   res_df["Train"],   w, label="Train", color=PALETTE[1], edgecolor="white")
ax.bar(x+w, res_df["Test"],    w, label="Test",  color=PALETTE[2], edgecolor="white")
ax.set_xticks(x); ax.set_xticklabels(res_df["Model"], rotation=35, ha="right", fontsize=8)
ax.set_ylabel("Accuracy"); ax.set_title(f"Model Comparison  [{_PALETTE_NAME}]")
ax.legend(framealpha=0.9); ax.set_ylim(0,1.05)
plt.tight_layout()
plt.savefig("output/machine_learning/model_comparison.pdf", dpi=300); plt.close()

# ---- Feature importance ----
imp_arrays = []
for mname in ["Random Forest","Extra Trees","Gradient Boosting"]:
    imp_arrays.append(fitted_models[mname].feature_importances_)
avg_imp = np.mean(imp_arrays, axis=0)
imp_df = pd.DataFrame({"Gene":selected_genes, "Importance":avg_imp}).sort_values("Importance", ascending=False)
imp_df.to_csv("output/machine_learning/feature_importance.csv", index=False)

top_n = min(30, len(imp_df))
top = imp_df.head(top_n)
fig, ax = plt.subplots(figsize=(8, max(5, top_n*0.3)))
colors = palette_cycle(top_n)
ax.barh(range(top_n), top["Importance"].values[::-1], color=colors[::-1], edgecolor="white")
ax.set_yticks(range(top_n)); ax.set_yticklabels(top["Gene"].values[::-1], fontsize=7)
ax.set_xlabel("Mean Importance (RF+ET+GB)"); ax.set_title("Top Regulatory Factors")
plt.tight_layout()
plt.savefig("output/machine_learning/top_regulatory_factors.pdf", dpi=300); plt.close()

# ---- Confusion matrix ----
best_name = res_df.iloc[0]["Model"]
best_mdl = fitted_models[best_name]
y_pred = best_mdl.predict(X_te)
cm = confusion_matrix(y_test, y_pred)
fig, ax = plt.subplots(figsize=(7,5))
sns.heatmap(cm, annot=True, fmt='d', cmap=CMAP_SEQ,
            xticklabels=best_mdl.classes_, yticklabels=best_mdl.classes_, ax=ax)
ax.set_title(f"Confusion Matrix — {best_name}"); ax.set_ylabel("True"); ax.set_xlabel("Predicted")
plt.tight_layout(); plt.savefig("output/machine_learning/confusion_matrix.pdf", dpi=300); plt.close()

# ---- RFE ----
print("\nRunning RFE...")
rfe_estimator = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
n_rfe = min(30, len(selected_genes))
rfe = RFE(estimator=rfe_estimator, n_features_to_select=n_rfe, step=5)
rfe.fit(X_tr, y_train)
rfe_genes = [selected_genes[i] for i in range(len(selected_genes)) if rfe.support_[i]]
rfe_rank = pd.DataFrame({"Gene":selected_genes, "RFE_Rank":rfe.ranking_}).sort_values("RFE_Rank")
rfe_rank.to_csv("output/machine_learning/rfe_ranking.csv", index=False)

# ---- Univariate stage-wise association ranking ----
# Exploratory stage-wise association ranking, NOT survival analysis: genes are
# ranked by Spearman correlation against the ordinal developmental-stage labels
# (pseudo-time), not against real time-to-event data.
print("Univariate stage-wise association ranking...")
groups_ordered = sorted(y.unique())
time_map = {g: i for i, g in enumerate(groups_ordered)}
pseudo_time = y.map(time_map).values.astype(float)
from scipy.stats import spearmanr
cox_rows = []
for gene in selected_genes:
    vals = X_sel[gene].values
    rho, pval = spearmanr(vals, pseudo_time)
    cox_rows.append({"Gene":gene, "Spearman_rho":rho, "pvalue":pval, "abs_rho":abs(rho)})
cox_df = pd.DataFrame(cox_rows).sort_values("abs_rho", ascending=False)
from statsmodels.stats.multitest import multipletests
_, padj, _, _ = multipletests(cox_df["pvalue"], method="fdr_bh")
cox_df["padj"] = padj
cox_df.to_csv("output/machine_learning/univariate_association_ranking.csv", index=False)

# ---- Consensus ----
top_imp = set(imp_df.head(50)["Gene"])
top_rfe = set(rfe_rank.head(50)["Gene"])
top_cox = set(cox_df.head(50)["Gene"])
consensus = top_imp & top_rfe & top_cox
if not consensus: consensus = top_imp & top_rfe
if not consensus: consensus = top_imp
consensus_list = sorted(consensus)
pd.DataFrame({"Gene":consensus_list}).to_csv("output/machine_learning/consensus_key_regulators.csv", index=False)

# ---- Stage heatmap with journal palette ----
heat_genes = imp_df.head(min(40, len(imp_df)))["Gene"].tolist()
heat_data = X_sel[heat_genes].copy()
heat_data["Group"] = y.values
group_means = heat_data.groupby("Group").mean().T
group_z = group_means.apply(lambda r: (r - r.mean())/max(r.std(),1e-9), axis=1)

fig, ax = plt.subplots(figsize=(max(6, len(group_z.columns)*1.2), max(8, len(group_z)*0.25)))
sns.heatmap(group_z, cmap=CMAP_DIV, center=0, linewidths=0.3,
            xticklabels=True, yticklabels=True, ax=ax, cbar_kws={"label":"z-score"})
ax.set_title(f"Key Regulators across Developmental Stages  [{_PALETTE_NAME}]", fontsize=12, fontweight="bold")
ax.set_ylabel("Gene"); ax.set_xlabel("Stage")
plt.tight_layout()
plt.savefig("output/machine_learning/regulators_stage_heatmap.pdf", dpi=300); plt.close()

# ---- Method comparison scatter ----
merge = imp_df.merge(rfe_rank, on="Gene").merge(cox_df[["Gene","abs_rho","padj"]], on="Gene")
fig, axes = plt.subplots(1,2, figsize=(12,5))
axes[0].scatter(merge["Importance"], merge["RFE_Rank"], alpha=0.6, s=18, c=PALETTE[0], edgecolors="white", lw=0.3)
axes[0].set_xlabel("Ensemble Importance"); axes[0].set_ylabel("RFE Rank (lower=better)")
axes[0].set_title("Importance vs RFE")
axes[1].scatter(merge["Importance"], merge["abs_rho"], alpha=0.6, s=18, c=PALETTE[1], edgecolors="white", lw=0.3)
axes[1].set_xlabel("Ensemble Importance"); axes[1].set_ylabel("|Spearman ρ| (pseudo-time)")
axes[1].set_title("Importance vs Stage-wise Association")
plt.tight_layout()
plt.savefig("output/machine_learning/method_comparison_scatter.pdf", dpi=300); plt.close()

print(f"\nBest model: {best_name}  (Test acc = {res_df.iloc[0]['Test']:.3f})")
print(f"Consensus key regulators: {len(consensus_list)}")
PYTHON_EOF

    python3 $TEMP_DIR/ml_analysis_v3.py > $LOG_DIR/ml/ml_analysis.log 2>&1
    if [ $? -eq 0 ]; then log_info "Enhanced ML analysis completed"
    else log_warn "ML analysis had issues. Check: $LOG_DIR/ml/ml_analysis.log"; fi
}

################################################################################
# STAGE-WISE ASSOCIATION  (KM-style curves + LASSO-penalised model)
# NOTE: developmental stage is used as an ordinal pseudo-time. This module is
# an exploratory stage-wise association ranking, NOT survival analysis.
################################################################################

run_survival_analysis() {
    log_step "=== Stage-wise association analysis (exploratory, NOT survival analysis) ==="

    cat > $TEMP_DIR/survival_analysis.py << PYTHON_EOF
#!/usr/bin/env python3
"""Stage-wise association analysis (KM-style curves + LASSO-penalised model),
journal-quality palette.

Exploratory stage-wise association ranking, NOT survival analysis: developmental
stage supplies an ordinal pseudo-time ordering; no real time-to-event data are
involved. Outputs describe association with developmental stage only.
"""
import os, sys, warnings
import pandas as pd
import numpy as np
warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

$(generate_python_palette_block)

print("="*80)
print(f"Stage-wise association (KM-style + LASSO; exploratory, NOT survival analysis)  [{_PALETTE_NAME} palette]")
print("="*80)

expr = pd.read_csv("output/genes.TPM.matrix", sep="\t")
samples = pd.read_csv("samples.txt", sep="\t")
_meta = {'Geneid','Chr','Start','End','Strand','Length'}
expr.columns = [c.lstrip('.') if c not in _meta else c for c in expr.columns]
valid = [s for s in samples['sample_id'] if s in expr.columns]
samples = samples[samples['sample_id'].isin(valid)].reset_index(drop=True)

gene_ids = expr['Geneid'].values
X = expr[valid].T; X.columns = gene_ids; X.index = valid
groups = samples.set_index('sample_id').loc[valid, 'group']

groups_sorted = sorted(groups.unique())
time_map = {g: i+1 for i, g in enumerate(groups_sorted)}
last_stage = groups_sorted[-1]
# Exploratory stage-wise association ranking, NOT survival analysis: the
# ordinal developmental stage is mapped to a pseudo-time and "event" merely
# marks the last sampled stage. No real time-to-event data are involved.
pseudo_time = groups.map(time_map).values.astype(float)
event = (groups == last_stage).astype(int).values

print(f"Stages: {groups_sorted}")

try:
    from lifelines import KaplanMeierFitter, CoxPHFitter
    from lifelines.utils import concordance_index
    HAS_LIFELINES = True
except ImportError:
    HAS_LIFELINES = False

var = X.var(axis=0)
top_idx = var.nlargest(500).index
X_top = X[top_idx]
os.makedirs("output/survival_analysis", exist_ok=True)

if HAS_LIFELINES:
    print("\nGenerating KM-style curves over developmental pseudo-time (exploratory; not survival analysis)...")
    km_genes = list(var.nlargest(12).index)
    fig, axes = plt.subplots(3, 4, figsize=(18, 12))
    axes = axes.flatten()
    km_results = []
    for idx, gene in enumerate(km_genes):
        ax = axes[idx]
        median_expr = X[gene].median()
        high = X[gene] >= median_expr
        kmf_high = KaplanMeierFitter()
        kmf_low  = KaplanMeierFitter()
        kmf_high.fit(pseudo_time[high], event[high], label="High expr")
        kmf_low.fit(pseudo_time[~high], event[~high], label="Low expr")
        kmf_high.plot_survival_function(ax=ax, ci_show=False, color=COLOR_UP)
        kmf_low.plot_survival_function(ax=ax, ci_show=False, color=COLOR_DOWN)
        ax.set_title(gene, fontsize=9, fontweight="bold")
        ax.set_xlabel("Dev. stage"); ax.set_ylabel("Stage-wise association prob.")
        from lifelines.statistics import logrank_test
        lr = logrank_test(pseudo_time[high], pseudo_time[~high], event[high], event[~high])
        km_results.append({"Gene":gene, "logrank_p":lr.p_value})
    plt.suptitle(f"Kaplan-Meier-style Stage Association Curves (exploratory; not survival)  [{_PALETTE_NAME}]", fontsize=14, fontweight="bold")
    plt.tight_layout(rect=[0,0,1,0.96])
    plt.savefig("output/survival_analysis/kaplan_meier_top_genes.pdf", dpi=300); plt.close()
    pd.DataFrame(km_results).to_csv("output/survival_analysis/km_logrank_results.csv", index=False)

    print("\nFitting LASSO-penalised Cox model on stage pseudo-time (exploratory; not a survival model of real events)...")
    from sklearn.preprocessing import StandardScaler
    scaler = StandardScaler()
    X_scaled = pd.DataFrame(scaler.fit_transform(X_top), columns=X_top.columns, index=X_top.index)
    X_scaled["T"] = pseudo_time; X_scaled["E"] = event
    cph = CoxPHFitter(penalizer=0.1, l1_ratio=1.0)
    try:
        cph.fit(X_scaled, duration_col="T", event_col="E")
        cox_summary = cph.summary.sort_values("p", ascending=True)
        cox_summary.to_csv("output/survival_analysis/lasso_cox_results.csv")
        nonzero = cox_summary[cox_summary["coef"].abs() > 1e-6]
        plot_n = min(30, len(nonzero))
        plot_data = nonzero.head(plot_n).copy()
        fig, ax = plt.subplots(figsize=(8, max(5, plot_n*0.3)))
        colors = [COLOR_UP if c > 0 else COLOR_DOWN for c in plot_data["coef"]]
        ax.barh(range(plot_n), plot_data["coef"].values[::-1], color=colors[::-1], edgecolor="white")
        ax.set_yticks(range(plot_n)); ax.set_yticklabels(plot_data.index[::-1], fontsize=7)
        ax.set_xlabel("LASSO Cox coefficient (pseudo-time association)")
        ax.set_title(f"LASSO Cox on Developmental Pseudo-time — Exploratory Association, not Survival Risk  [{_PALETTE_NAME}]")
        ax.axvline(0, color="#555555", linewidth=0.5)
        plt.tight_layout()
        plt.savefig("output/survival_analysis/lasso_cox_coefficients.pdf", dpi=300); plt.close()
        ci = concordance_index(pseudo_time, -cph.predict_partial_hazard(
            X_scaled.drop(columns=["T","E"])).values.ravel(), event)
        print(f"  Concordance of the pseudo-time ordering: {ci:.3f}")
    except Exception as e:
        print(f"  LASSO Cox failed: {e}. Running univariate Cox fallback on pseudo-time (exploratory)...")
        uni_results = []
        for gene in list(X_top.columns)[:200]:
            try:
                df_uni = pd.DataFrame({"T":pseudo_time, "E":event, gene:X_scaled[gene]})
                cph_uni = CoxPHFitter(); cph_uni.fit(df_uni, duration_col="T", event_col="E")
                s = cph_uni.summary.iloc[0]
                # exp_coef is reported for interpretability only; it is NOT a
                # hazard ratio (pseudo-time model, no real event data).
                uni_results.append({"Gene":gene, "coef":s["coef"], "exp_coef":s["exp(coef)"], "p":s["p"]})
            except: pass
        if uni_results:
            pd.DataFrame(uni_results).sort_values("p").to_csv(
                "output/survival_analysis/univariate_cox_results.csv", index=False)
else:
    from scipy.stats import spearmanr
    print("\nUsing Spearman correlation against developmental pseudo-time as an exploratory stage-association proxy...")
    surv_rows = []
    for gene in X_top.columns:
        rho, pval = spearmanr(X_top[gene].values, pseudo_time)
        surv_rows.append({"Gene":gene, "rho":rho, "pvalue":pval})
    surv_df = pd.DataFrame(surv_rows).sort_values("pvalue")
    from statsmodels.stats.multitest import multipletests
    _, padj, _, _ = multipletests(surv_df["pvalue"], method="fdr_bh")
    surv_df["padj"] = padj
    # File name kept for backward compatibility; contents are an exploratory
    # stage-wise association ranking, NOT survival statistics.
    surv_df.to_csv("output/survival_analysis/pseudo_survival_ranking.csv", index=False)

print("\nStage-wise association analysis completed (exploratory; not survival analysis)")
PYTHON_EOF

    python3 $TEMP_DIR/survival_analysis.py > $LOG_DIR/advanced/survival.log 2>&1
    if [ $? -eq 0 ]; then log_info "Stage-wise association analysis completed (exploratory; not survival analysis)"
    else log_warn "Stage-wise association analysis had issues. Check: $LOG_DIR/advanced/survival.log"; fi
}

################################################################################
# ceRNA REGULATORY NETWORK  (with journal palette)
################################################################################

run_cerna_network() {
    log_step "=== ceRNA regulatory network ==="

    cat > $TEMP_DIR/cerna_network.py << PYTHON_EOF
#!/usr/bin/env python3
"""ceRNA network with journal-quality palette."""
import os, sys, re, warnings
import pandas as pd
import numpy as np
from scipy.stats import pearsonr
from collections import defaultdict
warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

$(generate_python_palette_block)

print("="*80)
print(f"ceRNA Regulatory Network  [{_PALETTE_NAME} palette]")
print("="*80)

expr = pd.read_csv("output/genes.TPM.matrix", sep="\t")
samples = pd.read_csv("samples.txt", sep="\t")
_meta = {'Geneid','Chr','Start','End','Strand','Length'}
expr.columns = [c.lstrip('.') if c not in _meta else c for c in expr.columns]
valid = [s for s in samples['sample_id'] if s in expr.columns]
samples = samples[samples['sample_id'].isin(valid)].reset_index(drop=True)

gene_info = expr[['Geneid','Length']].copy()
gene_info.columns = ['gene_id','length']
X = expr[valid].T; X.columns = expr['Geneid'].values

mean_expr = X.mean(axis=0); var_expr = X.var(axis=0)
expr_threshold = mean_expr.quantile(0.2)
potential_lnc = set(mean_expr[mean_expr < expr_threshold].index)
mrna_genes = set(mean_expr.index) - potential_lnc
print(f"  mRNA: {len(mrna_genes)}  lncRNA candidates: {len(potential_lnc)}")

top_mrna = sorted(mrna_genes, key=lambda g: var_expr[g], reverse=True)[:500]
top_lnc  = sorted(potential_lnc, key=lambda g: var_expr[g], reverse=True)[:200]

cor_threshold = 0.8
edges = []
for lnc in top_lnc:
    lnc_vals = X[lnc].values
    for mrna in top_mrna:
        mrna_vals = X[mrna].values
        if len(lnc_vals) < 3: continue
        r, p = pearsonr(lnc_vals, mrna_vals)
        if abs(r) >= cor_threshold and p < 0.05:
            edges.append({"lncRNA":lnc, "mRNA":mrna, "correlation":round(r,4),
                          "pvalue":p, "type":"ceRNA"})

if not edges:
    cor_threshold = 0.6
    for lnc in top_lnc[:100]:
        lnc_vals = X[lnc].values
        for mrna in top_mrna[:200]:
            mrna_vals = X[mrna].values
            if len(lnc_vals) < 3: continue
            r, p = pearsonr(lnc_vals, mrna_vals)
            if abs(r) >= cor_threshold and p < 0.05:
                edges.append({"lncRNA":lnc, "mRNA":mrna, "correlation":round(r,4),
                              "pvalue":p, "type":"ceRNA"})

os.makedirs("output/cerna_network", exist_ok=True)

if edges:
    edge_df = pd.DataFrame(edges)
    edge_df.to_csv("output/cerna_network/cerna_edges.tsv", sep="\t", index=False)

    degree = defaultdict(int)
    for _, row in edge_df.iterrows():
        degree[row["lncRNA"]] += 1; degree[row["mRNA"]] += 1
    degree_df = pd.DataFrame([{"node":k, "degree":v,
        "type":"lncRNA" if k in potential_lnc else "mRNA"} for k,v in degree.items()
    ]).sort_values("degree", ascending=False)
    degree_df.to_csv("output/cerna_network/hub_nodes.tsv", sep="\t", index=False)
    top_hubs = degree_df.head(20)

    try:
        import networkx as nx
        G = nx.Graph()
        for _, row in edge_df.iterrows():
            G.add_edge(row["lncRNA"], row["mRNA"], weight=abs(row["correlation"]))

        node_colors = [COLOR_UP if n in potential_lnc else COLOR_DOWN for n in G.nodes()]
        node_sizes = [max(30, degree.get(n,1)*8) for n in G.nodes()]

        fig, ax = plt.subplots(figsize=(14, 10))
        pos = nx.spring_layout(G, k=0.3, iterations=50, seed=42)
        nx.draw_networkx_edges(G, pos, alpha=0.15, ax=ax)
        nx.draw_networkx_nodes(G, pos, node_color=node_colors,
                               node_size=node_sizes, alpha=0.7, ax=ax)
        hub_labels = {n: n for n in top_hubs.head(15)["node"]}
        nx.draw_networkx_labels(G, pos, hub_labels, font_size=6, ax=ax)
        ax.set_title(f"ceRNA Regulatory Network  [{_PALETTE_NAME}]", fontsize=14, fontweight="bold")
        from matplotlib.lines import Line2D
        legend_elements = [
            Line2D([0],[0], marker='o', color='w', markerfacecolor=COLOR_UP, markersize=10, label='lncRNA'),
            Line2D([0],[0], marker='o', color='w', markerfacecolor=COLOR_DOWN, markersize=10, label='mRNA'),
        ]
        ax.legend(handles=legend_elements, loc="upper left")
        ax.axis("off"); plt.tight_layout()
        plt.savefig("output/cerna_network/cerna_network_plot.pdf", dpi=300); plt.close()
        nx.write_graphml(G, "output/cerna_network/cerna_network.graphml")
    except ImportError:
        print("  networkx not installed; skipping plot.")
else:
    pd.DataFrame(columns=["lncRNA","mRNA","correlation","pvalue","type"]).to_csv(
        "output/cerna_network/cerna_edges.tsv", sep="\t", index=False)

print("\nceRNA network completed")
PYTHON_EOF

    python3 $TEMP_DIR/cerna_network.py > $LOG_DIR/advanced/cerna.log 2>&1
    if [ $? -eq 0 ]; then log_info "ceRNA network completed"
    else log_warn "ceRNA network had issues. Check: $LOG_DIR/advanced/cerna.log"; fi
}

################################################################################
# CONSENSUS CLUSTERING  (with journal palette)
################################################################################

run_consensus_clustering() {
    log_step "=== Consensus clustering for molecular subtyping ==="

    cat > $TEMP_DIR/consensus_clustering.R << R_EOF
$(generate_r_palette_block)

cat(strrep("=",80),"\n")
cat(sprintf("Consensus Clustering  [%s palette]\n", palette_name))
cat(strrep("=",80),"\n\n")

suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(pheatmap) })

if (!requireNamespace("ConsensusClusterPlus", quietly=TRUE)) {
    if (!requireNamespace("BiocManager", quietly=TRUE))
        install.packages("BiocManager", repos="https://cloud.r-project.org")
    BiocManager::install("ConsensusClusterPlus", ask=FALSE, update=FALSE)
}
library(ConsensusClusterPlus)

samples <- read.delim("samples.txt", stringsAsFactors=FALSE)
expr    <- read.delim("output/genes.TPM.matrix", stringsAsFactors=FALSE)
colnames(expr) <- gsub("^\\\\.\\\\.","", colnames(expr))
expr_mat <- expr %>% select(-Chr,-Start,-End,-Strand,-Length)
rownames(expr_mat) <- expr_mat\$Geneid; expr_mat\$Geneid <- NULL
expr_mat <- expr_mat[, samples\$sample_id]

gene_var <- apply(expr_mat, 1, var, na.rm=TRUE)
top_genes <- names(sort(gene_var, decreasing=TRUE))[1:min(2000, length(gene_var))]
mat <- as.matrix(expr_mat[top_genes, ])
mat_scaled <- t(scale(t(mat))); mat_scaled[is.na(mat_scaled)] <- 0

maxK <- as.integer(Sys.getenv("CC_MAX_K", "6"))
reps <- as.integer(Sys.getenv("CC_REPS", "500"))

results <- ConsensusClusterPlus(d=mat_scaled, maxK=maxK, reps=reps,
    pItem=0.8, pFeature=1, clusterAlg="hc", distance="pearson",
    innerLinkage="ward.D2", finalLinkage="ward.D2", seed=42,
    plot="pdf", title="output/consensus_clustering")

icl <- calcICL(results, title="output/consensus_clustering/icl", plot="pdf")

for (k in 2:maxK) {
    cl <- results[[k]]\$consensusClass
    assign_df <- data.frame(sample_id=names(cl), cluster=paste0("C",cl), stringsAsFactors=FALSE)
    write.table(assign_df, sprintf("output/consensus_clustering/cluster_assignments_k%d.tsv", k),
                sep="\t", quote=FALSE, row.names=FALSE)
}

best_k <- min(3, maxK)
best_cl <- results[[best_k]]\$consensusClass
samples\$cluster <- paste0("C", best_cl[samples\$sample_id])

ann_col <- data.frame(Cluster=samples\$cluster, Group=samples\$group, row.names=samples\$sample_id)
sample_order <- samples\$sample_id[order(samples\$cluster, samples\$group)]

# Heatmap with journal palette
ann_colors <- list(Cluster = setNames(journal_palette[1:length(unique(samples\$cluster))],
                                       sort(unique(samples\$cluster))))

pdf(sprintf("output/consensus_clustering/subtype_heatmap_k%d.pdf", best_k), width=12, height=10)
pheatmap(mat_scaled[1:min(100, nrow(mat_scaled)), sample_order],
         annotation_col=ann_col, annotation_colors=ann_colors,
         cluster_cols=FALSE, cluster_rows=TRUE, show_rownames=FALSE,
         show_colnames=TRUE, fontsize_col=7,
         main=sprintf("Molecular Subtypes (K=%d) [%s]", best_k, palette_name))
dev.off()

# PCA with journal palette
pca <- prcomp(t(mat_scaled), scale.=FALSE)
pca_df <- data.frame(PC1=pca\$x[,1], PC2=pca\$x[,2],
                     Cluster=ann_col\$Cluster, Group=ann_col\$Group)
var_explained <- summary(pca)\$importance[2,1:2]*100

pdf(sprintf("output/consensus_clustering/pca_clusters_k%d.pdf", best_k), width=8, height=6)
print(ggplot(pca_df, aes(PC1, PC2, color=Cluster, shape=Group)) +
    geom_point(size=3, alpha=0.8) +
    scale_color_journal() +
    labs(title=sprintf("PCA — Molecular Subtypes (K=%d) [%s]", best_k, palette_name),
         x=sprintf("PC1 (%.1f%%)", var_explained[1]),
         y=sprintf("PC2 (%.1f%%)", var_explained[2])) +
    theme_journal())
dev.off()

# Marker genes
pvals <- apply(mat, 1, function(x) tryCatch(kruskal.test(x ~ as.factor(best_cl))\$p.value, error=function(e) 1))
marker_df <- data.frame(gene=names(pvals), pvalue=pvals) %>% arrange(pvalue)
marker_df\$padj <- p.adjust(marker_df\$pvalue, method="BH")
write.table(marker_df, "output/consensus_clustering/cluster_marker_genes.tsv",
            sep="\t", quote=FALSE, row.names=FALSE)

cat("\nConsensus clustering completed\n")
R_EOF

    Rscript $TEMP_DIR/consensus_clustering.R > $LOG_DIR/advanced/consensus_cluster.log 2>&1
    if [ $? -eq 0 ]; then log_info "Consensus clustering completed"
    else log_warn "Consensus clustering had issues. Check: $LOG_DIR/advanced/consensus_cluster.log"; fi
}

################################################################################
# TIME-SERIES ANALYSIS (with journal palette)
################################################################################

run_timeseries_analysis() {
    log_step "=== Time-series analysis with ML prediction ==="

    cat > $TEMP_DIR/timeseries_ml.R << R_EOF
$(generate_r_palette_block)

suppressPackageStartupMessages({
    library(DESeq2); library(dplyr); library(ggplot2); library(pheatmap)
    library(tibble); library(randomForest); library(caret)
})

cat(strrep("=",80),"\n")
cat(sprintf("Time-Series Analysis  [%s palette]\n", palette_name))
cat(strrep("=",80),"\n\n")

# ---- Load samples and counts ----
samples <- read.delim("samples.txt", stringsAsFactors=FALSE)
counts  <- read.delim("output/genes.counts.matrix", stringsAsFactors=FALSE)
colnames(counts) <- gsub("^\\\\.\\\\.","", colnames(counts))
count_matrix <- counts %>% select(-Chr,-Start,-End,-Strand,-Length)
rownames(count_matrix) <- count_matrix\$Geneid; count_matrix\$Geneid <- NULL
count_matrix <- count_matrix[, samples\$sample_id]

# ---- Map groups to time points ----
groups <- unique(samples\$group)
time_map <- setNames(seq_along(groups)-1, groups)
samples\$time <- time_map[samples\$group]
cat("Time-point mapping:\n"); print(time_map); cat("\n")

# ---- Normalize with DESeq2 size factors ----
dds <- DESeqDataSetFromMatrix(countData=count_matrix, colData=samples, design=~group)
dds <- estimateSizeFactors(dds)
nc  <- counts(dds, normalized=TRUE)

# ---- Likelihood-ratio test (LRT) for time/group dependence ----
# Tests genes whose expression depends on group beyond the intercept-only model.
dds2 <- DESeqDataSetFromMatrix(countData=count_matrix, colData=samples, design=~group)
dds2 <- DESeq(dds2, test="LRT", reduced=~1)
res  <- results(dds2)

sig <- as.data.frame(res) %>%
    tibble::rownames_to_column("gene_id") %>%
    filter(!is.na(padj), padj < 0.05) %>%
    arrange(padj)

write.table(sig, "output/time_series/significant_timeseries_genes.txt",
            sep="\t", quote=FALSE, row.names=FALSE)
cat(sprintf("LRT-significant time-dependent genes: %d\n", nrow(sig)))

# ---- Figure 1: Temporal-cluster heatmap of top LRT genes ----
if (nrow(sig) >= 10) {
    n_show <- min(60, nrow(sig))
    top_ids <- head(sig\$gene_id, n_show)
    # Mean expression per group, z-scored across groups
    grp_mean <- sapply(groups, function(g) rowMeans(nc[top_ids, samples\$sample_id[samples\$group==g], drop=FALSE]))
    grp_mean <- grp_mean[, order(time_map[colnames(grp_mean)])]
    zmat <- t(scale(t(log2(grp_mean + 1))))

    pdf("output/time_series/timeseries_heatmap.pdf", width=8, height=10)
    pheatmap(zmat,
             cluster_rows=TRUE, cluster_cols=FALSE,
             color=colorRampPalette(c(color_down,"white",color_up))(100),
             border_color=NA, fontsize_row=6,
             main=sprintf("Top %d time-dependent genes  [%s]", n_show, palette_name))
    dev.off()

    png("output/time_series/timeseries_heatmap.png", width=900, height=1100, res=120)
    pheatmap(zmat,
             cluster_rows=TRUE, cluster_cols=FALSE,
             color=colorRampPalette(c(color_down,"white",color_up))(100),
             border_color=NA, fontsize_row=6,
             main=sprintf("Top %d time-dependent genes  [%s]", n_show, palette_name))
    dev.off()
}

# ---- Figure 2: PCA over time on VST-stabilized counts ----
vsd <- tryCatch(vst(dds2, blind=FALSE), error=function(e) varianceStabilizingTransformation(dds2, blind=FALSE))
pca_data <- plotPCA(vsd, intgroup=c("group"), returnData=TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))
pca_data\$time <- samples\$time[match(rownames(pca_data), samples\$sample_id)]

p_pca <- ggplot(pca_data, aes(PC1, PC2, color=group)) +
    geom_point(size=4, alpha=0.85) +
    geom_path(aes(group=1), data=pca_data %>% group_by(group) %>%
              summarise(PC1=mean(PC1), PC2=mean(PC2), time=mean(time)) %>%
              arrange(time),
              arrow=arrow(length=unit(0.25,"cm")), color="grey40", linewidth=0.7) +
    scale_color_manual(values=journal_palette) +
    xlab(sprintf("PC1: %d%% variance", percentVar[1])) +
    ylab(sprintf("PC2: %d%% variance", percentVar[2])) +
    ggtitle(sprintf("Developmental trajectory (PCA)  [%s]", palette_name)) +
    theme_bw(base_size=12) + theme(legend.title=element_blank())

ggsave("output/time_series/timeseries_pca_trajectory.pdf", p_pca, width=8, height=6)
ggsave("output/time_series/timeseries_pca_trajectory.png", p_pca, width=8, height=6, dpi=150)

# ---- ML: predict developmental stage from expression ----
samples\$stage <- ifelse(samples\$time <= median(samples\$time), "Early", "Late")
ml_data <- as.data.frame(t(nc)); ml_data\$stage <- samples\$stage
gv <- apply(nc, 1, var)
top_g <- names(sort(gv, decreasing=TRUE)[1:min(500, length(gv))])
ml_f <- ml_data[, c(top_g, "stage")]

# Fixed seed: the train/test partition is stochastic but operates on REAL input
# data (this is not a synthetic-data fallback), so a fixed seed is kept for
# reproducibility.
set.seed(42)
idx <- createDataPartition(ml_f\$stage, p=0.7, list=FALSE)
rf <- randomForest(as.factor(stage) ~ ., data=ml_f[idx,], importance=TRUE, ntree=500)
imp <- importance(rf)[,"MeanDecreaseGini"]
imp_df <- data.frame(gene_id=names(imp), importance=imp) %>% arrange(desc(importance))
write.table(imp_df, "output/time_series/ml_developmental_factors.txt",
            sep="\t", quote=FALSE, row.names=FALSE)

# Out-of-bag and held-out accuracy
oob_err <- rf\$err.rate[nrow(rf\$err.rate), "OOB"]
pred <- predict(rf, ml_f[-idx,])
test_acc <- mean(pred == ml_f\$stage[-idx])
cat(sprintf("Random Forest  OOB error = %.3f   Held-out accuracy = %.3f\n", oob_err, test_acc))
writeLines(c(
    sprintf("oob_error\t%.4f", oob_err),
    sprintf("test_accuracy\t%.4f", test_acc),
    sprintf("n_trees\t%d", 500),
    sprintf("n_features_used\t%d", length(top_g))
), "output/time_series/ml_metrics.txt")

# ---- Figure 3: Top developmental factor importance (bar) ----
pdf("output/time_series/top_developmental_factors.pdf", width=10, height=8)
top20 <- head(imp_df, 20)
par(mar=c(5,10,4,2))
barplot(rev(top20\$importance), names.arg=rev(top20\$gene_id), horiz=TRUE, las=1,
        main=sprintf("Top 20 Developmental Factors [%s]", palette_name),
        xlab="Mean Decrease in Gini", col=rev(journal_palette[1:min(20, length(journal_palette))]))
dev.off()

png("output/time_series/top_developmental_factors.png", width=1000, height=800, res=120)
par(mar=c(5,10,4,2))
barplot(rev(top20\$importance), names.arg=rev(top20\$gene_id), horiz=TRUE, las=1,
        main=sprintf("Top 20 Developmental Factors [%s]", palette_name),
        xlab="Mean Decrease in Gini", col=rev(journal_palette[1:min(20, length(journal_palette))]))
dev.off()

cat("\nTime-Series completed\n")
R_EOF

    Rscript $TEMP_DIR/timeseries_ml.R > $LOG_DIR/timeseries.log 2>&1
    if [ $? -eq 0 ]; then log_info "Time-series completed"
    else log_warn "Time-series had issues. Check: $LOG_DIR/timeseries.log"; fi
}

################################################################################
# WGCNA ANALYSIS (with journal palette)
################################################################################

run_wgcna_analysis() {
    log_step "=== WGCNA for developmental stages ==="

    cat > $TEMP_DIR/wgcna_analysis.R << R_EOF
$(generate_r_palette_block)

library(WGCNA); library(dplyr); library(ggplot2)
options(stringsAsFactors=FALSE); enableWGCNAThreads()

cat(strrep("=",80),"\n")
cat(sprintf("WGCNA Analysis  [%s palette]\n", palette_name))
cat(strrep("=",80),"\n\n")

samples <- read.delim("samples.txt", stringsAsFactors=FALSE)
expr    <- read.delim("output/genes.TPM.matrix", stringsAsFactors=FALSE)
colnames(expr) <- gsub("^\\\\.\\\\.","", colnames(expr))
em <- expr %>% select(-Chr,-Start,-End,-Strand,-Length)
rownames(em) <- em\$Geneid; em\$Geneid <- NULL
em <- em[, samples\$sample_id]
datExpr <- as.data.frame(t(em))

gg <- goodSamplesGenes(datExpr, verbose=3)
if (!gg\$allOK) datExpr <- datExpr[gg\$goodSamples, gg\$goodGenes]

powers <- c(1:10, seq(12,20,2))
sft <- pickSoftThreshold(datExpr, powerVector=powers, verbose=5)

pdf("output/wgcna/scale_free_topology.pdf", width=12, height=5)
par(mfrow=c(1,2))
plot(sft\$fitIndices[,1], -sign(sft\$fitIndices[,3])*sft\$fitIndices[,2],
     xlab="Power", ylab="R²", type="n", main="Scale Independence")
text(sft\$fitIndices[,1], -sign(sft\$fitIndices[,3])*sft\$fitIndices[,2],
     labels=powers, col=color_up); abline(h=0.9, col=color_down)
plot(sft\$fitIndices[,1], sft\$fitIndices[,5],
     xlab="Power", ylab="Mean Connectivity", type="n", main="Connectivity")
text(sft\$fitIndices[,1], sft\$fitIndices[,5], labels=powers, col=color_up)
dev.off()

sp <- ifelse(is.na(sft\$powerEstimate), 6, sft\$powerEstimate)
net <- blockwiseModules(datExpr, power=sp, TOMType="unsigned", minModuleSize=30,
                        reassignThreshold=0, mergeCutHeight=0.25,
                        numericLabels=TRUE, pamRespectsDendro=FALSE,
                        saveTOMs=FALSE, verbose=3)
mc <- labels2colors(net\$colors); MEs <- net\$MEs

pdf("output/wgcna/gene_dendrogram_and_modules.pdf", width=12, height=9)
plotDendroAndColors(net\$dendrograms[[1]], mc[net\$blockGenes[[1]]],
                    "Module", dendroLabels=FALSE, hang=0.03, addGuide=TRUE)
dev.off()

dt <- model.matrix(~0+group, data=samples); colnames(dt) <- gsub("group","", colnames(dt))
MEs0 <- moduleEigengenes(datExpr, mc)\$eigengenes; MEs <- orderMEs(MEs0)
mtc <- cor(MEs, dt, use="p"); mtp <- corPvalueStudent(mtc, nrow(datExpr))

pdf("output/wgcna/module_trait_relationships.pdf", width=10, height=8)
tm <- paste(signif(mtc,2),"\n(",signif(mtp,1),")",sep=""); dim(tm) <- dim(mtc)
par(mar=c(6,8.5,3,3))
labeledHeatmap(Matrix=mtc, xLabels=colnames(dt), yLabels=names(MEs),
               colorLabels=FALSE, colors=blueWhiteRed(50),
               textMatrix=tm, setStdMargins=FALSE, cex.text=0.5,
               zlim=c(-1,1), main=sprintf("Module-Trait Relationships [%s]", palette_name))
dev.off()

write.table(data.frame(gene_id=colnames(datExpr), module=mc),
            "output/wgcna/gene_module_assignments.txt", sep="\t", quote=FALSE, row.names=FALSE)
hubs <- chooseTopHubInEachModule(datExpr, mc)
write.table(data.frame(module=names(hubs), hub_gene=hubs),
            "output/wgcna/hub_genes.txt", sep="\t", quote=FALSE, row.names=FALSE)

cat("\nWGCNA completed\n")
R_EOF

    Rscript $TEMP_DIR/wgcna_analysis.R > $LOG_DIR/wgcna/wgcna.log 2>&1
    if [ $? -eq 0 ]; then log_info "WGCNA completed"
    else log_warn "WGCNA had issues. Check: $LOG_DIR/wgcna/wgcna.log"; fi
}

################################################################################
# ALTERNATIVE SPLICING (rMATS)
################################################################################

run_alternative_splicing() {
    log_step "=== Alternative Splicing (rMATS) ==="

    cat > $TEMP_DIR/alt_splicing.sh << 'BASH_EOF'
#!/bin/bash
# NOTE: Do NOT use 'set -eo pipefail' here — samtools | head triggers SIGPIPE
#       which pipefail treats as fatal, killing the script silently.
set -u
echo "Alternative Splicing Analysis"
BASE_DIR="$(pwd)"

rm -rf output/alternative_splicing/bam_lists
mkdir -p output/alternative_splicing/bam_lists

# ---- 1. Ensure all BAM files are indexed ----
for bam in output/alignment/*.sorted.bam; do
    [ ! -f "$bam" ] && continue
    if [ ! -f "${bam}.bai" ] && [ ! -f "${bam%%.bam}.bai" ]; then
        echo "Indexing $bam"
        samtools index "$bam"
    fi
done

# ---- 2. Build rMATS BAM list files (COMMA-separated on ONE line per group) ----
# rMATS requires:  /path/A_1.bam,/path/A_2.bam,/path/A_3.bam   (single line)
declare -A GROUP_BAMS
while IFS=$'\t' read -r group sample_id fastq1 fastq2; do
    abs_bam="${BASE_DIR}/output/alignment/${sample_id}.sorted.bam"
    if [ ! -f "$abs_bam" ]; then
        echo "WARNING: BAM not found: $abs_bam — skipping"
        continue
    fi
    if [ -z "${GROUP_BAMS[$group]+x}" ]; then
        GROUP_BAMS[$group]="$abs_bam"
    else
        GROUP_BAMS[$group]="${GROUP_BAMS[$group]},$abs_bam"
    fi
done < <(tail -n +2 samples.txt)

for group in "${!GROUP_BAMS[@]}"; do
    echo "${GROUP_BAMS[$group]}" > "output/alternative_splicing/bam_lists/${group}.txt"
    echo "  Group $group: $(echo "${GROUP_BAMS[$group]}" | tr ',' '\n' | wc -l) BAM files"
    echo "    -> $(cat output/alternative_splicing/bam_lists/${group}.txt)"
done

# ---- 3. Find GTF file ----
GTF_FILE=$(find gene-seq -maxdepth 1 -name "*.gtf" 2>/dev/null | head -1)
if [ -z "$GTF_FILE" ]; then
    echo "ERROR: No GTF file found in gene-seq/ — rMATS requires GTF format"
    exit 1
fi
echo "Using GTF: $GTF_FILE"

# ---- 4. Detect read length from first BAM (SIGPIPE-safe) ----
FIRST_BAM=$(tail -n +2 samples.txt | head -1 | awk -F'\t' '{print "output/alignment/"$2".sorted.bam"}')
READ_LEN=150
if [ -f "$FIRST_BAM" ]; then
    # Write first 1000 reads to temp file to avoid SIGPIPE from head
    _tmp_reads=$(mktemp)
    samtools view "$FIRST_BAM" 2>/dev/null | awk 'NR<=1000{print length($10)}' > "$_tmp_reads" || true
    if [ -s "$_tmp_reads" ]; then
        READ_LEN=$(sort "$_tmp_reads" | uniq -c | sort -rn | head -1 | awk '{print $2}')
        [ -z "$READ_LEN" ] && READ_LEN=150
    fi
    rm -f "$_tmp_reads"
fi
echo "Detected read length: $READ_LEN"

# ---- 5. Run rMATS pairwise comparisons ----
groups=($(tail -n +2 samples.txt | cut -f1 | sort -u))
n_comparisons=0
n_success=0
for ((i=0; i<${#groups[@]}; i++)); do
    for ((j=i+1; j<${#groups[@]}; j++)); do
        g1=${groups[$i]}; g2=${groups[$j]}
        b1="output/alternative_splicing/bam_lists/${g1}.txt"
        b2="output/alternative_splicing/bam_lists/${g2}.txt"
        if [ ! -f "$b1" ] || [ ! -f "$b2" ]; then
            echo "  Skipping ${g1}_vs_${g2}: BAM list missing"
            continue
        fi
        n_comparisons=$((n_comparisons + 1))
        outdir="output/alternative_splicing/${g1}_vs_${g2}"
        rm -rf "$outdir/tmp"
        mkdir -p "$outdir" "$outdir/tmp"
        echo ""
        echo "  ── Running rMATS: ${g1} vs ${g2} ──"
        echo "    b1: $(cat $b1)"
        echo "    b2: $(cat $b2)"
        echo "    GTF: $GTF_FILE"
        echo "    Read length: $READ_LEN"
        if command -v rmats.py &>/dev/null; then
            if rmats.py --b1 "$b1" --b2 "$b2" \
                     --gtf "$GTF_FILE" \
                     -t paired \
                     --readLength "$READ_LEN" \
                     --nthread ${THREADS:-8} \
                     --od "$outdir" \
                     --tmp "$outdir/tmp" \
                     --allow-clipping \
                     2>&1 | tee "logs/advanced/${g1}_vs_${g2}_rmats.log"; then
                echo "  ✓ ${g1}_vs_${g2} completed"
                n_success=$((n_success + 1))
            else
                echo "  ✗ WARNING: rMATS ${g1}_vs_${g2} exited with errors"
            fi
        else
            echo "  rMATS not available, skipping..."
        fi
    done
done
echo ""
echo "Alternative splicing analysis completed: $n_success / $n_comparisons comparisons successful"
BASH_EOF

    chmod +x $TEMP_DIR/alt_splicing.sh
    $TEMP_DIR/alt_splicing.sh > $LOG_DIR/advanced/alt_splicing.log 2>&1

    # ---- Visualization: rMATS results with journal palette ----
    cat > $TEMP_DIR/as_visualization.py << PYTHON_EOF
#!/usr/bin/env python3
"""Publication-quality visualizations for rMATS alternative splicing results.
Generates: (1) AS event type stacked bar, (2) ΔΨ volcano plots,
(3) Splicing heatmap, (4) Event-type summary across comparisons."""
import os, sys, glob, warnings
import pandas as pd
import numpy as np
warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

$(generate_python_palette_block)

print("=" * 80)
print(f"Alternative Splicing Visualization  [{_PALETTE_NAME} palette]")
print("=" * 80)

as_dir  = "output/alternative_splicing"
fig_dir = "output/figures"
os.makedirs(fig_dir, exist_ok=True)

EVENT_TYPES = ["SE", "A3SS", "A5SS", "MXE", "RI"]
EVENT_LABELS = {
    "SE":   "Skipped Exon",
    "A3SS": "Alt. 3' Splice Site",
    "A5SS": "Alt. 5' Splice Site",
    "MXE":  "Mutually Excl. Exon",
    "RI":   "Retained Intron"
}
as_color_map = dict(zip(EVENT_TYPES, AS_COLORS))
fdr_cut = float(os.environ.get("AS_FDR", "0.05"))
dpsi_cut = 0.05  # |ΔPSI| threshold

# ── Collect rMATS results across all comparisons ──
comp_dirs = sorted([d for d in glob.glob(os.path.join(as_dir, "*_vs_*"))
                    if os.path.isdir(d)])

if not comp_dirs:
    print("  No rMATS comparison directories found — skipping visualization.")
    sys.exit(0)

summary_rows = []   # for stacked bar
all_sig_events = [] # for heatmap
volcano_data = {}   # per comparison

for comp_dir in comp_dirs:
    comp = os.path.basename(comp_dir)
    print(f"\n--- {comp} ---")
    comp_sig_total, comp_total = 0, 0

    for etype in EVENT_TYPES:
        # rMATS uses JCEC (junction + exon count) files as the primary output
        jcec_file = os.path.join(comp_dir, f"{etype}.MATS.JCEC.txt")
        jc_file   = os.path.join(comp_dir, f"{etype}.MATS.JC.txt")
        result_file = jcec_file if os.path.exists(jcec_file) else jc_file

        if not os.path.exists(result_file):
            continue

        try:
            df = pd.read_csv(result_file, sep="\t")
        except Exception:
            continue

        if df.empty:
            continue

        n_total = len(df)
        comp_total += n_total

        # Significant events: FDR < cutoff and |IncLevelDifference| > dpsi_cut
        if "FDR" in df.columns and "IncLevelDifference" in df.columns:
            sig = df[(df["FDR"] < fdr_cut) & (df["IncLevelDifference"].abs() > dpsi_cut)]
            n_sig = len(sig)
        elif "PValue" in df.columns and "IncLevelDifference" in df.columns:
            sig = df[(df["PValue"] < fdr_cut) & (df["IncLevelDifference"].abs() > dpsi_cut)]
            n_sig = len(sig)
        else:
            sig = pd.DataFrame()
            n_sig = 0

        comp_sig_total += n_sig
        summary_rows.append({"Comparison": comp.replace("_", " "),
                              "Event_Type": etype, "Total": n_total,
                              "Significant": n_sig})

        # Collect for volcano
        if "IncLevelDifference" in df.columns:
            fdr_col = "FDR" if "FDR" in df.columns else "PValue"
            df_v = df[["IncLevelDifference", fdr_col]].copy()
            df_v.columns = ["dpsi", "fdr"]
            df_v["event_type"] = etype
            df_v["comparison"] = comp
            if comp not in volcano_data:
                volcano_data[comp] = []
            volcano_data[comp].append(df_v)

        # Collect significant events with inclusion levels for heatmap
        if not sig.empty and "IncLevel1" in sig.columns and "IncLevel2" in sig.columns:
            for _, row in sig.head(10).iterrows():
                gene_name = str(row.get("GeneID", row.get("geneSymbol", "")))
                ev_id = f"{gene_name}|{etype}"
                inc1 = np.mean([float(x) for x in str(row["IncLevel1"]).split(",") if x.strip()])
                inc2 = np.mean([float(x) for x in str(row["IncLevel2"]).split(",") if x.strip()])
                all_sig_events.append({"event": ev_id, "comparison": comp,
                                        "dpsi": row.get("IncLevelDifference", inc1-inc2),
                                        "inc1": inc1, "inc2": inc2, "type": etype})

    print(f"  Total events: {comp_total}  Significant: {comp_sig_total}")

if not summary_rows:
    print("  No rMATS results to visualize."); sys.exit(0)

summary_df = pd.DataFrame(summary_rows)

# ══════════════════════════════════════════════════════════════
# 1. STACKED BAR CHART — AS event types per comparison
# ══════════════════════════════════════════════════════════════
comps = summary_df["Comparison"].unique()
fig, axes = plt.subplots(1, 2, figsize=(14, max(4.5, len(comps)*0.65)), gridspec_kw={"width_ratios":[1,1]})

# Total events (left panel)
ax = axes[0]
bottoms = np.zeros(len(comps))
for etype in EVENT_TYPES:
    vals = []
    for comp in comps:
        sub = summary_df[(summary_df["Comparison"]==comp) & (summary_df["Event_Type"]==etype)]
        vals.append(sub["Total"].sum() if not sub.empty else 0)
    ax.barh(range(len(comps)), vals, left=bottoms, height=0.6,
            color=as_color_map[etype], edgecolor="white", linewidth=0.3,
            label=f"{etype} ({EVENT_LABELS[etype]})")
    bottoms += vals
ax.set_yticks(range(len(comps)))
ax.set_yticklabels(comps, fontsize=8)
ax.set_xlabel("Number of Events", fontsize=10)
ax.set_title("All Detected AS Events", fontsize=11, fontweight="bold")
ax.legend(fontsize=7, loc="lower right", framealpha=0.9)
despine_ax(ax)

# Significant events (right panel)
ax = axes[1]
bottoms = np.zeros(len(comps))
for etype in EVENT_TYPES:
    vals = []
    for comp in comps:
        sub = summary_df[(summary_df["Comparison"]==comp) & (summary_df["Event_Type"]==etype)]
        vals.append(sub["Significant"].sum() if not sub.empty else 0)
    ax.barh(range(len(comps)), vals, left=bottoms, height=0.6,
            color=as_color_map[etype], edgecolor="white", linewidth=0.3,
            label=f"{etype}")
    bottoms += vals
ax.set_yticks(range(len(comps)))
ax.set_yticklabels(comps, fontsize=8)
ax.set_xlabel("Number of Events", fontsize=10)
ax.set_title(f"Significant AS Events (FDR<{fdr_cut}, |ΔΨ|>{dpsi_cut})",
             fontsize=11, fontweight="bold")
despine_ax(ax)

plt.suptitle(f"Alternative Splicing Summary  [{_PALETTE_NAME}]",
             fontsize=13, fontweight="bold", y=1.02)
plt.tight_layout()
plt.savefig(f"{as_dir}/AS_event_summary.pdf", dpi=300, bbox_inches="tight")
plt.savefig(f"{as_dir}/AS_event_summary.png", dpi=200, bbox_inches="tight")
plt.close()
print("\n  AS event summary bar chart saved.")

# ══════════════════════════════════════════════════════════════
# 2. ΔΨ VOLCANO PLOTS — per comparison
# ══════════════════════════════════════════════════════════════
if volcano_data:
    n_comp = len(volcano_data)
    cols = min(3, n_comp)
    rows = int(np.ceil(n_comp / cols))

    # Individual high-res volcanos
    for comp, dfs in volcano_data.items():
        vdf = pd.concat(dfs, ignore_index=True)
        vdf = vdf.dropna(subset=["dpsi", "fdr"])
        vdf["neg_log10_fdr"] = -np.log10(vdf["fdr"].clip(lower=1e-300))

        fig, ax = plt.subplots(figsize=(7, 5.5))
        for etype in EVENT_TYPES:
            sub = vdf[vdf["event_type"] == etype]
            if sub.empty:
                continue
            ax.scatter(sub["dpsi"], sub["neg_log10_fdr"],
                       s=12, alpha=0.6, c=as_color_map[etype],
                       edgecolors="none", label=f"{etype} ({len(sub):,})",
                       rasterized=True)

        ax.axhline(-np.log10(fdr_cut), color="#888888", ls="--", lw=0.6, alpha=0.7)
        ax.axvline( dpsi_cut, color="#888888", ls="--", lw=0.6, alpha=0.7)
        ax.axvline(-dpsi_cut, color="#888888", ls="--", lw=0.6, alpha=0.7)
        ax.set_xlabel("ΔΨ (Inclusion Level Difference)", fontsize=11)
        ax.set_ylabel("−log₁₀(FDR)", fontsize=11)
        ax.set_title(f"{comp.replace('_', ' ')}  — Splicing Volcano",
                      fontsize=12, fontweight="bold")
        ax.legend(fontsize=7.5, loc="upper right", framealpha=0.9, markerscale=1.8)
        despine_ax(ax)
        plt.tight_layout()
        plt.savefig(f"{as_dir}/{comp}_dpsi_volcano.pdf", dpi=300)
        plt.savefig(f"{as_dir}/{comp}_dpsi_volcano.png", dpi=200)
        plt.close()
        print(f"  ΔΨ volcano: {comp}")

    # Combined panel
    if n_comp > 1:
        fig, axes_arr = plt.subplots(rows, cols, figsize=(5.5*cols, 5*rows), squeeze=False)
        axes_flat = axes_arr.flatten()
        for idx, (comp, dfs) in enumerate(volcano_data.items()):
            ax = axes_flat[idx]
            vdf = pd.concat(dfs, ignore_index=True).dropna(subset=["dpsi","fdr"])
            vdf["neg_log10_fdr"] = -np.log10(vdf["fdr"].clip(lower=1e-300))
            for etype in EVENT_TYPES:
                sub = vdf[vdf["event_type"]==etype]
                if sub.empty: continue
                ax.scatter(sub["dpsi"], sub["neg_log10_fdr"],
                           s=8, alpha=0.55, c=as_color_map[etype],
                           edgecolors="none", label=etype, rasterized=True)
            ax.axhline(-np.log10(fdr_cut), color="#888", ls="--", lw=0.5)
            ax.axvline(dpsi_cut, color="#888", ls="--", lw=0.5)
            ax.axvline(-dpsi_cut, color="#888", ls="--", lw=0.5)
            ax.set_title(comp.replace("_"," "), fontsize=9, fontweight="bold")
            ax.set_xlabel("ΔΨ", fontsize=8); ax.set_ylabel("−log₁₀(FDR)", fontsize=8)
            ax.tick_params(labelsize=7)
            despine_ax(ax)
        for j in range(idx+1, len(axes_flat)):
            axes_flat[j].set_visible(False)
        plt.suptitle(f"ΔΨ Volcano — All Comparisons  [{_PALETTE_NAME}]",
                      fontsize=13, fontweight="bold", y=1.01)
        plt.tight_layout()
        plt.savefig(f"{as_dir}/all_dpsi_volcano_combined.pdf", dpi=300)
        plt.close()

# ══════════════════════════════════════════════════════════════
# 3. HEATMAP of significant splicing events
# ══════════════════════════════════════════════════════════════
if all_sig_events:
    sig_df = pd.DataFrame(all_sig_events)
    # Pivot: events × comparisons, values = ΔΨ
    heat_pivot = sig_df.pivot_table(index="event", columns="comparison",
                                     values="dpsi", aggfunc="mean")
    heat_pivot = heat_pivot.fillna(0)

    # Limit to top 50 events by max |ΔΨ|
    if len(heat_pivot) > 50:
        max_dpsi = heat_pivot.abs().max(axis=1)
        heat_pivot = heat_pivot.loc[max_dpsi.nlargest(50).index]

    # Row annotation: event type
    event_types = sig_df.drop_duplicates("event").set_index("event")["type"]
    row_type = event_types.reindex(heat_pivot.index).fillna("?")
    row_colors = row_type.map(as_color_map).fillna("#CCCCCC")

    fig_h = max(6, len(heat_pivot) * 0.22 + 2)
    fig_w = max(6, len(heat_pivot.columns) * 1.5 + 3)

    g = sns.clustermap(heat_pivot, cmap=CMAP_DIV, center=0,
                        row_colors=row_colors.values,
                        figsize=(fig_w, fig_h),
                        linewidths=0.2, linecolor="#F0F0F0",
                        xticklabels=True, yticklabels=True,
                        cbar_kws={"label": "ΔΨ", "shrink": 0.6},
                        dendrogram_ratio=(0.08, 0.1),
                        row_cluster=True, col_cluster=True)
    g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontsize=5.5)
    g.ax_heatmap.set_xticklabels(g.ax_heatmap.get_xticklabels(), fontsize=7.5,
                                  rotation=35, ha="right")
    g.fig.suptitle(f"Differential Splicing Heatmap  [{_PALETTE_NAME}]",
                    fontsize=13, fontweight="bold", y=1.02)
    # Legend for event types
    from matplotlib.patches import Patch
    handles = [Patch(facecolor=as_color_map[et], label=f"{et} ({EVENT_LABELS[et]})")
               for et in EVENT_TYPES if et in row_type.values]
    g.ax_heatmap.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.06, 1.0),
                         fontsize=6.5, title="Event Type", title_fontsize=7.5, framealpha=0.9)
    plt.savefig(f"{as_dir}/AS_heatmap.pdf", dpi=300, bbox_inches="tight")
    plt.savefig(f"{as_dir}/AS_heatmap.png", dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  AS heatmap: {len(heat_pivot)} events × {len(heat_pivot.columns)} comparisons")

# ══════════════════════════════════════════════════════════════
# 4. PIE / DONUT — proportion of event types (aggregate)
# ══════════════════════════════════════════════════════════════
type_totals = summary_df.groupby("Event_Type")["Total"].sum()
type_sig    = summary_df.groupby("Event_Type")["Significant"].sum()

fig, axes = plt.subplots(1, 2, figsize=(12, 5))
for ax_idx, (data, title) in enumerate([
        (type_totals, "All Events"), (type_sig, "Significant Events")]):
    ax = axes[ax_idx]
    data_filt = data[data > 0]
    if data_filt.empty:
        ax.text(0.5, 0.5, "No events", ha="center", va="center"); continue
    colors = [as_color_map.get(et, "#CCCCCC") for et in data_filt.index]
    wedges, texts, autotexts = ax.pie(
        data_filt, labels=data_filt.index, autopct="%1.1f%%",
        colors=colors, startangle=90, pctdistance=0.75,
        wedgeprops=dict(width=0.45, edgecolor="white", linewidth=1.2))
    for t in autotexts:
        t.set_fontsize(8); t.set_fontweight("bold")
    for t in texts:
        t.set_fontsize(9)
    ax.set_title(title, fontsize=11, fontweight="bold", pad=10)

plt.suptitle(f"AS Event Type Distribution  [{_PALETTE_NAME}]",
             fontsize=13, fontweight="bold", y=1.02)
plt.tight_layout()
plt.savefig(f"{as_dir}/AS_event_type_donut.pdf", dpi=300, bbox_inches="tight")
plt.savefig(f"{as_dir}/AS_event_type_donut.png", dpi=200, bbox_inches="tight")
plt.close()
print("  AS event type donut chart saved.")

# ── Save summary table ──
summary_df.to_csv(f"{as_dir}/AS_summary_statistics.tsv", sep="\t", index=False)
print("\nAlternative splicing visualization completed")
PYTHON_EOF

    python3 $TEMP_DIR/as_visualization.py > $LOG_DIR/advanced/as_visualization.log 2>&1 || \
        log_warn "AS visualization had issues. Check: $LOG_DIR/advanced/as_visualization.log"

    log_info "Alternative splicing completed"
}

################################################################################
# APA ANALYSIS
################################################################################

run_apa_analysis() {
    log_step "=== Alternative polyadenylation ==="

    cat > $TEMP_DIR/apa_analysis.py << 'PYTHON_EOF'
#!/usr/bin/env python3
import pysam, pandas as pd, numpy as np, os, sys
from collections import defaultdict
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

print("="*80); print("APA Analysis"); print("="*80)
samples = pd.read_csv("samples.txt", sep="\t")
gtf_candidates = [f for f in os.listdir("gene-seq") if f.endswith(('.gtf','.gff','.gff3'))]
if not gtf_candidates:
    print("No GTF/GFF file found in gene-seq/ — skipping APA."); sys.exit(0)
gtf_file = gtf_candidates[0]
utr_regions = defaultdict(list)
with open(os.path.join("gene-seq", gtf_file)) as f:
    for line in f:
        if line.startswith('#'): continue
        flds = line.strip().split('\t')
        if len(flds)<9: continue
        if flds[2] in ['three_prime_UTR','3UTR','three_prime_utr']:
            gid = None
            for item in flds[8].split(';'):
                if 'gene_id' in item: gid=item.split('"')[1]; break
            if gid:
                utr_regions[gid].append({'chrom':flds[0],'start':int(flds[3]),
                                         'end':int(flds[4]),'strand':flds[6]})
print(f"Genes with 3'UTR: {len(utr_regions)}")
utr_cov = defaultdict(dict)
for _, row in samples.iterrows():
    s = row['sample_id']; bam_f = f"output/alignment/{s}.sorted.bam"
    if not os.path.exists(bam_f): continue
    bam = pysam.AlignmentFile(bam_f,'rb')
    for gid, utrs in utr_regions.items():
        utr_cov[gid][s] = sum(bam.count(u['chrom'],u['start'],u['end']) for u in utrs)
    bam.close()
cov_df = pd.DataFrame(utr_cov).T.fillna(0)
cov_df.to_csv("output/apa_analysis/utr_coverage_matrix.txt", sep="\t")
groups = samples['group'].unique(); apa_res = []
for i, g1 in enumerate(groups):
    for g2 in groups[i+1:]:
        s1=samples[samples['group']==g1]['sample_id'].tolist()
        s2=samples[samples['group']==g2]['sample_id'].tolist()
        for gid in cov_df.index:
            v1=cov_df.loc[gid,s1].values; v2=cov_df.loc[gid,s2].values
            if np.sum(v1)>0 or np.sum(v2)>0:
                try:
                    _,p=mannwhitneyu(v1,v2,alternative='two-sided')
                    fc=(np.mean(v1)+1)/(np.mean(v2)+1)
                    apa_res.append({'gene_id':gid,'comparison':f"{g1}_vs_{g2}",
                                    'mean_g1':np.mean(v1),'mean_g2':np.mean(v2),
                                    'log2fc':np.log2(fc),'pvalue':p})
                except: pass
adf = pd.DataFrame(apa_res)
if not adf.empty:
    adf['padj']=multipletests(adf['pvalue'],method='fdr_bh')[1]
    adf.to_csv("output/apa_analysis/differential_apa_results.txt",sep="\t",index=False)
    sig=adf[adf['padj']<0.05]
    sig.to_csv("output/apa_analysis/significant_apa_events.txt",sep="\t",index=False)
    print(f"Tested: {len(adf)}  Significant: {len(sig)}")
print("APA completed")
PYTHON_EOF
    python3 $TEMP_DIR/apa_analysis.py > $LOG_DIR/advanced/apa_analysis.log 2>&1

    # ---- APA Visualization with journal palette ----
    cat > $TEMP_DIR/apa_visualization.py << PYTHON_EOF
#!/usr/bin/env python3
"""Publication-quality APA visualizations:
(1) Volcano plot of APA changes, (2) Box/violin plots of UTR usage by group,
(3) Summary bar chart, (4) Heatmap of significant APA events."""
import os, sys, warnings
import pandas as pd
import numpy as np
warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

$(generate_python_palette_block)

print("=" * 80)
print(f"APA Visualization  [{_PALETTE_NAME} palette]")
print("=" * 80)

apa_dir = "output/apa_analysis"
fig_dir = "output/figures"
os.makedirs(fig_dir, exist_ok=True)

# ── Load results ──
all_file = os.path.join(apa_dir, "differential_apa_results.txt")
sig_file = os.path.join(apa_dir, "significant_apa_events.txt")
cov_file = os.path.join(apa_dir, "utr_coverage_matrix.txt")

if not os.path.exists(all_file):
    print("  No APA results found — skipping visualization.")
    sys.exit(0)

apa_all = pd.read_csv(all_file, sep="\t")
if apa_all.empty:
    print("  APA results are empty — skipping."); sys.exit(0)

apa_sig = pd.read_csv(sig_file, sep="\t") if os.path.exists(sig_file) else pd.DataFrame()
samples = pd.read_csv("samples.txt", sep="\t")

# ══════════════════════════════════════════════════════════════
# 1. VOLCANO PLOT — log2FC vs -log10(padj) for APA events
# ══════════════════════════════════════════════════════════════
comparisons = apa_all["comparison"].unique()
n_comp = len(comparisons)
cols_per_row = min(3, n_comp)
n_rows = int(np.ceil(n_comp / cols_per_row))

# Individual volcanos
for comp in comparisons:
    sub = apa_all[apa_all["comparison"] == comp].copy()
    sub = sub.dropna(subset=["log2fc", "padj"])
    if sub.empty:
        continue
    sub["neg_log10_padj"] = -np.log10(sub["padj"].clip(lower=1e-300))

    # Classify: lengthened / shortened / NS
    sub["category"] = "NS"
    sub.loc[(sub["padj"] < 0.05) & (sub["log2fc"] > 0.5), "category"]  = "Lengthened"
    sub.loc[(sub["padj"] < 0.05) & (sub["log2fc"] < -0.5), "category"] = "Shortened"
    n_len  = (sub["category"] == "Lengthened").sum()
    n_short = (sub["category"] == "Shortened").sum()

    color_map = {"Lengthened": COLOR_UP, "Shortened": COLOR_DOWN, "NS": COLOR_NS}
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    for cat in ["NS", "Shortened", "Lengthened"]:
        s = sub[sub["category"] == cat]
        ax.scatter(s["log2fc"], s["neg_log10_padj"],
                   s=10, alpha=0.5 if cat == "NS" else 0.75,
                   c=color_map[cat], edgecolors="none",
                   label=f"{cat} ({len(s):,})", rasterized=True)

    ax.axhline(-np.log10(0.05), color="#888888", ls="--", lw=0.6, alpha=0.7)
    ax.axvline( 0.5, color="#888888", ls="--", lw=0.6, alpha=0.7)
    ax.axvline(-0.5, color="#888888", ls="--", lw=0.6, alpha=0.7)

    # Annotate top events
    top = sub[sub["category"] != "NS"].nsmallest(8, "padj")
    for _, r in top.iterrows():
        ax.annotate(r["gene_id"],
                     xy=(r["log2fc"], r["neg_log10_padj"]),
                     fontsize=5.5, fontstyle="italic", color="#333333",
                     xytext=(4, 4), textcoords="offset points",
                     arrowprops=dict(arrowstyle="-", color="#999999", lw=0.4))

    ax.set_xlabel("log₂(3'UTR Coverage Fold Change)", fontsize=11)
    ax.set_ylabel("−log₁₀(adjusted p-value)", fontsize=11)
    ax.set_title(f"APA Volcano — {comp.replace('_', ' ')}   (↑{n_len}  ↓{n_short})",
                  fontsize=12, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8, framealpha=0.9, markerscale=2)
    despine_ax(ax)
    plt.tight_layout()
    plt.savefig(f"{apa_dir}/{comp}_apa_volcano.pdf", dpi=300)
    plt.savefig(f"{apa_dir}/{comp}_apa_volcano.png", dpi=200)
    plt.close()
    print(f"  APA volcano: {comp}  (lengthened={n_len}, shortened={n_short})")

# ══════════════════════════════════════════════════════════════
# 2. SUMMARY BAR — significant APA events per comparison
# ══════════════════════════════════════════════════════════════
if not apa_sig.empty and "comparison" in apa_sig.columns:
    bar_data = []
    for comp in apa_sig["comparison"].unique():
        sub = apa_sig[apa_sig["comparison"] == comp]
        n_len  = (sub["log2fc"] > 0).sum()
        n_short = (sub["log2fc"] < 0).sum()
        bar_data.append({"Comparison": comp.replace("_", " "),
                          "Lengthened": n_len, "Shortened": n_short})
    bdf = pd.DataFrame(bar_data)

    fig, ax = plt.subplots(figsize=(max(5, len(bdf)*1.4), 4.5))
    x = np.arange(len(bdf))
    ax.bar(x - 0.18, bdf["Lengthened"], 0.35, color=COLOR_UP,   edgecolor="white", label="Lengthened 3'UTR")
    ax.bar(x + 0.18, bdf["Shortened"],  0.35, color=COLOR_DOWN, edgecolor="white", label="Shortened 3'UTR")
    ax.set_xticks(x)
    ax.set_xticklabels(bdf["Comparison"], rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("Number of APA Events")
    ax.set_title(f"Significant APA Events (padj < 0.05)  [{_PALETTE_NAME}]",
                  fontsize=12, fontweight="bold")
    ax.legend(framealpha=0.9, fontsize=9)
    for i, row in bdf.iterrows():
        ax.text(i - 0.18, row["Lengthened"] + 0.3, str(row["Lengthened"]), ha="center", va="bottom", fontsize=7)
        ax.text(i + 0.18, row["Shortened"]  + 0.3, str(row["Shortened"]),  ha="center", va="bottom", fontsize=7)
    despine_ax(ax)
    plt.tight_layout()
    plt.savefig(f"{apa_dir}/APA_summary_barplot.pdf", dpi=300)
    plt.savefig(f"{apa_dir}/APA_summary_barplot.png", dpi=200)
    plt.close()
    print("  APA summary bar chart saved.")

# ══════════════════════════════════════════════════════════════
# 3. BOX + STRIP — 3'UTR coverage distribution by group (top genes)
# ══════════════════════════════════════════════════════════════
if os.path.exists(cov_file):
    cov = pd.read_csv(cov_file, sep="\t", index_col=0)
    valid_samples = [s for s in samples["sample_id"] if s in cov.columns]
    if valid_samples and not apa_sig.empty:
        # Pick top 9 significant genes by smallest padj
        top_genes = apa_sig.nsmallest(min(9, len(apa_sig)), "pvalue")["gene_id"].unique()[:9]
        top_genes = [g for g in top_genes if g in cov.index]

        if top_genes:
            group_map = samples.set_index("sample_id")["group"].to_dict()
            n_g = len(top_genes)
            cols_box = min(3, n_g)
            rows_box = int(np.ceil(n_g / cols_box))
            fig, axes = plt.subplots(rows_box, cols_box, figsize=(4*cols_box, 3.5*rows_box), squeeze=False)
            axes_flat = axes.flatten()

            for idx, gene in enumerate(top_genes):
                ax = axes_flat[idx]
                vals = cov.loc[gene, valid_samples]
                plot_data = pd.DataFrame({"coverage": vals.values,
                                           "group": [group_map.get(s,"?") for s in valid_samples]})
                unique_groups = sorted(plot_data["group"].unique())
                group_colors = {g: PALETTE[i % len(PALETTE)] for i, g in enumerate(unique_groups)}

                sns.boxplot(data=plot_data, x="group", y="coverage", ax=ax,
                            palette=group_colors, width=0.5, linewidth=0.7,
                            fliersize=0, boxprops=dict(alpha=0.7))
                sns.stripplot(data=plot_data, x="group", y="coverage", ax=ax,
                              palette=group_colors, size=5, alpha=0.8, jitter=0.15, edgecolor="white", linewidth=0.3)
                ax.set_title(gene, fontsize=9, fontweight="bold", fontstyle="italic")
                ax.set_xlabel(""); ax.set_ylabel("3'UTR Coverage" if idx % cols_box == 0 else "")
                ax.tick_params(labelsize=7)
                despine_ax(ax)

            for j in range(idx+1, len(axes_flat)):
                axes_flat[j].set_visible(False)

            plt.suptitle(f"3'UTR Coverage — Top APA Genes  [{_PALETTE_NAME}]",
                          fontsize=13, fontweight="bold", y=1.02)
            plt.tight_layout()
            plt.savefig(f"{apa_dir}/APA_top_genes_boxplot.pdf", dpi=300, bbox_inches="tight")
            plt.savefig(f"{apa_dir}/APA_top_genes_boxplot.png", dpi=200, bbox_inches="tight")
            plt.close()
            print(f"  APA box plots: {len(top_genes)} genes")

# ══════════════════════════════════════════════════════════════
# 4. HEATMAP — log2FC of significant APA events
# ══════════════════════════════════════════════════════════════
if not apa_sig.empty and len(apa_sig) > 1:
    heat_pivot = apa_sig.pivot_table(index="gene_id", columns="comparison",
                                      values="log2fc", aggfunc="mean")
    heat_pivot = heat_pivot.fillna(0)
    if len(heat_pivot) > 50:
        max_fc = heat_pivot.abs().max(axis=1)
        heat_pivot = heat_pivot.loc[max_fc.nlargest(50).index]

    fig_h = max(6, len(heat_pivot)*0.2 + 2)
    fig_w = max(5, len(heat_pivot.columns)*1.2 + 3)
    g = sns.clustermap(heat_pivot, cmap=CMAP_DIV, center=0,
                        figsize=(fig_w, fig_h),
                        linewidths=0.2, linecolor="#F0F0F0",
                        xticklabels=True, yticklabels=True,
                        cbar_kws={"label": "log₂FC (3'UTR)", "shrink": 0.6},
                        dendrogram_ratio=(0.08, 0.1))
    g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontsize=6, fontstyle="italic")
    g.ax_heatmap.set_xticklabels(g.ax_heatmap.get_xticklabels(), fontsize=8, rotation=35, ha="right")
    g.fig.suptitle(f"APA Events Heatmap  [{_PALETTE_NAME}]",
                    fontsize=13, fontweight="bold", y=1.02)
    plt.savefig(f"{apa_dir}/APA_heatmap.pdf", dpi=300, bbox_inches="tight")
    plt.savefig(f"{apa_dir}/APA_heatmap.png", dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  APA heatmap: {len(heat_pivot)} genes")

print("\nAPA visualization completed")
PYTHON_EOF

    python3 $TEMP_DIR/apa_visualization.py > $LOG_DIR/advanced/apa_visualization.log 2>&1 || \
        log_warn "APA visualization had issues. Check: $LOG_DIR/advanced/apa_visualization.log"

    log_info "APA analysis completed"
}

################################################################################
# RNA EDITING
################################################################################

run_rna_editing() {
    log_step "=== RNA editing ==="

    cat > $TEMP_DIR/rna_editing.sh << 'BASH_EOF'
#!/bin/bash
if ! command -v bcftools &>/dev/null; then echo "bcftools not found."; exit 0; fi
ref=$(find gene-seq \( -name "*.fa" -o -name "*.fasta" \) | head -1)
[ -z "$ref" ] && { echo "No ref genome."; exit 0; }
mkdir -p output/rna_editing/vcfs
while IFS=$'\t' read -r g s f1 f2; do
    bam="output/alignment/${s}.sorted.bam"
    [ ! -f "$bam" ] && continue
    bcftools mpileup -Ou -f "$ref" "$bam" | \
        bcftools call -mv -Oz -o "output/rna_editing/vcfs/${s}.vcf.gz" && \
    bcftools index "output/rna_editing/vcfs/${s}.vcf.gz" || continue
done < <(tail -n +2 samples.txt)
vcfs=$(ls output/rna_editing/vcfs/*.vcf.gz 2>/dev/null || true)
[ -z "$vcfs" ] && exit 0
bcftools merge -Oz -o output/rna_editing/merged_variants.vcf.gz output/rna_editing/vcfs/*.vcf.gz && \
bcftools index output/rna_editing/merged_variants.vcf.gz || exit 0
bcftools view -i 'REF="A" && ALT="G"' output/rna_editing/merged_variants.vcf.gz | \
    bcftools view -i 'QUAL>20 && INFO/DP>10' -Oz -o output/rna_editing/editing_candidates_A_to_G.vcf.gz
bcftools view -i 'REF="C" && ALT="T"' output/rna_editing/merged_variants.vcf.gz | \
    bcftools view -i 'QUAL>20 && INFO/DP>10' -Oz -o output/rna_editing/editing_candidates_C_to_U.vcf.gz
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP[\t%GT]\n' \
    output/rna_editing/editing_candidates_A_to_G.vcf.gz > output/rna_editing/A_to_G_editing_sites.txt
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP[\t%GT]\n' \
    output/rna_editing/editing_candidates_C_to_U.vcf.gz > output/rna_editing/C_to_U_editing_sites.txt
echo "RNA editing completed"
BASH_EOF
    chmod +x $TEMP_DIR/rna_editing.sh
    $TEMP_DIR/rna_editing.sh > $LOG_DIR/advanced/rna_editing.log 2>&1

    # ---- RNA Editing Visualization with journal palette ----
    cat > $TEMP_DIR/editing_visualization.py << PYTHON_EOF
#!/usr/bin/env python3
"""Publication-quality RNA editing visualizations:
(1) Editing type bar chart, (2) Chromosomal distribution, (3) Editing frequency
violin plot by sample/group, (4) Editing site density plot."""
import os, sys, warnings
import pandas as pd
import numpy as np
warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from collections import defaultdict

$(generate_python_palette_block)

print("=" * 80)
print(f"RNA Editing Visualization  [{_PALETTE_NAME} palette]")
print("=" * 80)

edit_dir = "output/rna_editing"
fig_dir  = "output/figures"
os.makedirs(fig_dir, exist_ok=True)
samples = pd.read_csv("samples.txt", sep="\t")

# ── Load editing sites ──
atog_file = os.path.join(edit_dir, "A_to_G_editing_sites.txt")
ctou_file = os.path.join(edit_dir, "C_to_U_editing_sites.txt")

edit_types = {}
for label, path in [("A→G (A-to-I)", atog_file), ("C→U (C-to-U)", ctou_file)]:
    if os.path.exists(path):
        try:
            # columns: CHROM, POS, REF, ALT, QUAL, DP, [GT per sample...]
            df = pd.read_csv(path, sep="\t", header=None)
            if not df.empty:
                df.columns = ["chrom", "pos", "ref", "alt", "qual", "dp"] + \
                             [f"gt_{i}" for i in range(len(df.columns) - 6)]
                edit_types[label] = df
                print(f"  {label}: {len(df)} sites")
        except Exception as e:
            print(f"  Failed to read {path}: {e}")

# Also try to parse merged VCF for broader statistics
merged_vcf = os.path.join(edit_dir, "merged_variants.vcf.gz")
all_variants = None
if os.path.exists(merged_vcf):
    try:
        import subprocess
        result = subprocess.run(
            ["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP\n", merged_vcf],
            capture_output=True, text=True, timeout=120)
        if result.returncode == 0 and result.stdout.strip():
            lines = result.stdout.strip().split("\n")
            rows = [l.split("\t") for l in lines if len(l.split("\t")) >= 4]
            all_variants = pd.DataFrame(rows, columns=["chrom","pos","ref","alt","qual","dp"][:len(rows[0])])
            print(f"  Total merged variants: {len(all_variants)}")
    except Exception:
        pass

if not edit_types and all_variants is None:
    print("  No RNA editing results found — skipping visualization.")
    sys.exit(0)

# ══════════════════════════════════════════════════════════════
# 1. BAR CHART — editing site counts by type
# ══════════════════════════════════════════════════════════════
# Classify all variant types if merged VCF available
if all_variants is not None and "ref" in all_variants.columns and "alt" in all_variants.columns:
    substitution_types = all_variants.apply(
        lambda r: f"{r['ref']}→{r['alt']}" if len(str(r['ref']))==1 and len(str(r['alt']))==1 else "other",
        axis=1)
    type_counts = substitution_types.value_counts()
    type_counts = type_counts[type_counts.index != "other"].head(12)

    if not type_counts.empty:
        fig, ax = plt.subplots(figsize=(max(6, len(type_counts)*0.7), 5))
        colors = [COLOR_UP if "A→G" in t else COLOR_DOWN if "C→T" in t else
                  PALETTE[i % len(PALETTE)] for i, t in enumerate(type_counts.index)]
        bars = ax.bar(range(len(type_counts)), type_counts.values,
                       color=colors, edgecolor="white", linewidth=0.5, alpha=0.85)
        ax.set_xticks(range(len(type_counts)))
        ax.set_xticklabels(type_counts.index, fontsize=9, fontweight="bold")
        ax.set_ylabel("Number of Sites", fontsize=11)
        ax.set_title(f"RNA Variant Type Distribution  [{_PALETTE_NAME}]",
                      fontsize=12, fontweight="bold")
        # Add count labels
        for bar_obj, val in zip(bars, type_counts.values):
            ax.text(bar_obj.get_x() + bar_obj.get_width()/2, val + max(type_counts.values)*0.01,
                    f"{val:,}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
        despine_ax(ax)
        plt.tight_layout()
        plt.savefig(f"{edit_dir}/editing_type_distribution.pdf", dpi=300)
        plt.savefig(f"{edit_dir}/editing_type_distribution.png", dpi=200)
        plt.close()
        print("  Variant type bar chart saved.")

elif edit_types:
    # Fallback: just plot A→G vs C→U counts
    type_names = list(edit_types.keys())
    type_vals  = [len(df) for df in edit_types.values()]
    fig, ax = plt.subplots(figsize=(5, 4))
    colors = [COLOR_UP, COLOR_DOWN][:len(type_names)]
    bars = ax.bar(type_names, type_vals, color=colors, edgecolor="white", width=0.5, alpha=0.85)
    for bar_obj, val in zip(bars, type_vals):
        ax.text(bar_obj.get_x() + bar_obj.get_width()/2, val + max(type_vals)*0.02,
                f"{val:,}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax.set_ylabel("Number of Editing Sites", fontsize=11)
    ax.set_title(f"RNA Editing Sites  [{_PALETTE_NAME}]", fontsize=12, fontweight="bold")
    despine_ax(ax)
    plt.tight_layout()
    plt.savefig(f"{edit_dir}/editing_type_distribution.pdf", dpi=300)
    plt.savefig(f"{edit_dir}/editing_type_distribution.png", dpi=200)
    plt.close()
    print("  Editing type bar chart saved.")

# ══════════════════════════════════════════════════════════════
# 2. CHROMOSOMAL DISTRIBUTION — editing sites per chromosome
# ══════════════════════════════════════════════════════════════
combined_sites = pd.concat(list(edit_types.values()), ignore_index=True) if edit_types else None

if combined_sites is not None and "chrom" in combined_sites.columns and len(combined_sites) > 0:
    chrom_counts = combined_sites["chrom"].value_counts().head(30)
    fig, ax = plt.subplots(figsize=(max(7, len(chrom_counts)*0.4), 5))
    colors = palette_cycle(len(chrom_counts))
    ax.bar(range(len(chrom_counts)), chrom_counts.values,
           color=colors, edgecolor="white", linewidth=0.4, alpha=0.85)
    ax.set_xticks(range(len(chrom_counts)))
    ax.set_xticklabels(chrom_counts.index, rotation=45, ha="right", fontsize=7)
    ax.set_ylabel("Number of Editing Sites", fontsize=11)
    ax.set_title(f"Editing Sites per Chromosome/Scaffold  [{_PALETTE_NAME}]",
                  fontsize=12, fontweight="bold")
    despine_ax(ax)
    plt.tight_layout()
    plt.savefig(f"{edit_dir}/editing_chromosomal_distribution.pdf", dpi=300)
    plt.savefig(f"{edit_dir}/editing_chromosomal_distribution.png", dpi=200)
    plt.close()
    print("  Chromosomal distribution saved.")

# ══════════════════════════════════════════════════════════════
# 3. QUALITY & DEPTH DISTRIBUTIONS
# ══════════════════════════════════════════════════════════════
if combined_sites is not None and len(combined_sites) > 5:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))

    # Quality score distribution
    if "qual" in combined_sites.columns:
        qual_vals = pd.to_numeric(combined_sites["qual"], errors="coerce").dropna()
        if len(qual_vals) > 0:
            axes[0].hist(qual_vals.clip(upper=qual_vals.quantile(0.99)), bins=40,
                         color=PALETTE[0], edgecolor="white", alpha=0.8)
            axes[0].axvline(qual_vals.median(), color=PALETTE[3], ls="--", lw=1.2,
                            label=f"Median: {qual_vals.median():.0f}")
            axes[0].set_xlabel("Quality Score", fontsize=10)
            axes[0].set_ylabel("Count", fontsize=10)
            axes[0].set_title("Variant Quality Distribution", fontsize=11, fontweight="bold")
            axes[0].legend(fontsize=8, framealpha=0.9)
            despine_ax(axes[0])

    # Read depth distribution
    if "dp" in combined_sites.columns:
        dp_vals = pd.to_numeric(combined_sites["dp"], errors="coerce").dropna()
        if len(dp_vals) > 0:
            axes[1].hist(dp_vals.clip(upper=dp_vals.quantile(0.99)), bins=40,
                         color=PALETTE[1], edgecolor="white", alpha=0.8)
            axes[1].axvline(dp_vals.median(), color=PALETTE[3], ls="--", lw=1.2,
                            label=f"Median: {dp_vals.median():.0f}")
            axes[1].set_xlabel("Read Depth", fontsize=10)
            axes[1].set_ylabel("Count", fontsize=10)
            axes[1].set_title("Read Depth at Editing Sites", fontsize=11, fontweight="bold")
            axes[1].legend(fontsize=8, framealpha=0.9)
            despine_ax(axes[1])

    plt.suptitle(f"RNA Editing Site Quality  [{_PALETTE_NAME}]",
                  fontsize=13, fontweight="bold", y=1.02)
    plt.tight_layout()
    plt.savefig(f"{edit_dir}/editing_quality_depth.pdf", dpi=300, bbox_inches="tight")
    plt.savefig(f"{edit_dir}/editing_quality_depth.png", dpi=200, bbox_inches="tight")
    plt.close()
    print("  Quality/depth distribution saved.")

# ══════════════════════════════════════════════════════════════
# 4. GENOMIC DENSITY — editing site positions along scaffolds
# ══════════════════════════════════════════════════════════════
if combined_sites is not None and "pos" in combined_sites.columns and len(combined_sites) > 10:
    # Pick top 6 chromosomes by number of editing sites
    top_chroms = combined_sites["chrom"].value_counts().head(6).index

    if len(top_chroms) > 0:
        n_panels = len(top_chroms)
        fig, axes = plt.subplots(n_panels, 1, figsize=(12, 2.2*n_panels), sharex=False)
        if n_panels == 1:
            axes = [axes]

        for idx, chrom in enumerate(top_chroms):
            ax = axes[idx]
            chrom_data = combined_sites[combined_sites["chrom"] == chrom]
            positions = pd.to_numeric(chrom_data["pos"], errors="coerce").dropna()
            if len(positions) < 2:
                continue
            ax.hist(positions, bins=min(100, len(positions)//2),
                    color=PALETTE[idx % len(PALETTE)], edgecolor="none", alpha=0.75)
            ax.set_ylabel("Sites", fontsize=8)
            ax.set_title(f"{chrom}  ({len(positions)} sites)", fontsize=9,
                          fontweight="bold", loc="left")
            ax.tick_params(labelsize=7)
            despine_ax(ax)

        axes[-1].set_xlabel("Genomic Position (bp)", fontsize=10)
        plt.suptitle(f"Editing Site Density Along Scaffolds  [{_PALETTE_NAME}]",
                      fontsize=13, fontweight="bold", y=1.01)
        plt.tight_layout()
        plt.savefig(f"{edit_dir}/editing_genomic_density.pdf", dpi=300, bbox_inches="tight")
        plt.savefig(f"{edit_dir}/editing_genomic_density.png", dpi=200, bbox_inches="tight")
        plt.close()
        print("  Genomic density plot saved.")

print("\nRNA editing visualization completed")
PYTHON_EOF

    python3 $TEMP_DIR/editing_visualization.py > $LOG_DIR/advanced/editing_visualization.log 2>&1 || \
        log_warn "RNA editing visualization had issues. Check: $LOG_DIR/advanced/editing_visualization.log"

    log_info "RNA editing completed"
}

################################################################################
# SPLICING FREQUENCY
################################################################################

run_splicing_frequency() {
    log_step "=== Differential splicing frequency ==="

    cat > $TEMP_DIR/splicing_freq.py << 'PYTHON_EOF'
#!/usr/bin/env python3
import pandas as pd, numpy as np, pysam, os
from collections import defaultdict
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

print("="*80); print("Splicing Frequency Analysis"); print("="*80)
samples = pd.read_csv("samples.txt", sep="\t")
jc = defaultdict(lambda: defaultdict(int))
for _, row in samples.iterrows():
    s=row['sample_id']; bf=f"output/alignment/{s}.sorted.bam"
    if not os.path.exists(bf): continue
    bam=pysam.AlignmentFile(bf,'rb')
    for read in bam:
        if read.is_unmapped or read.is_secondary: continue
        if 'N' in read.cigarstring:
            rp=read.reference_start
            for op,l in read.cigartuples:
                if op==3: jc[f"{read.reference_name}:{rp}-{rp+l}"][s]+=1
                if op in [0,2,3]: rp+=l
    bam.close()
jdf=pd.DataFrame(jc).T.fillna(0)
jdf=jdf[[s for s in samples['sample_id'] if s in jdf.columns]]
jdf.to_csv("output/splicing_frequency/junction_counts.txt",sep="\t")
grouped=samples.groupby('group')['sample_id'].apply(list).to_dict()
groups=list(grouped.keys()); ds=[]
for i,g1 in enumerate(groups):
    for g2 in groups[i+1:]:
        s1,s2=grouped[g1],grouped[g2]
        for j in jdf.index:
            v1,v2=jdf.loc[j,s1].values,jdf.loc[j,s2].values
            if np.mean(v1)>3 or np.mean(v2)>3:
                try:
                    _,p=mannwhitneyu(v1,v2,alternative='two-sided')
                    ds.append({'junction':j,'comparison':f"{g1}_vs_{g2}",
                               'mean_g1':np.mean(v1),'mean_g2':np.mean(v2),
                               'delta_psi':np.mean(v1)-np.mean(v2),'pvalue':p})
                except: pass
sdf=pd.DataFrame(ds)
if sdf.empty:
    sdf.to_csv("output/splicing_frequency/differential_splicing_results.txt",sep="\t",index=False)
else:
    sdf['padj']=multipletests(sdf['pvalue'],method='fdr_bh')[1]
    sdf.to_csv("output/splicing_frequency/differential_splicing_results.txt",sep="\t",index=False)
    sig=sdf[(sdf['padj']<0.05)&(abs(sdf['delta_psi'])>10)]
    sig.to_csv("output/splicing_frequency/significant_splicing_events.txt",sep="\t",index=False)
    print(f"Tested: {len(sdf)}  Significant: {len(sig)}")
print("Splicing frequency completed")
PYTHON_EOF
    python3 $TEMP_DIR/splicing_freq.py > $LOG_DIR/advanced/splicing_freq.log 2>&1

    # ---- Splicing Frequency Visualization with journal palette ----
    cat > $TEMP_DIR/splicfreq_visualization.py << PYTHON_EOF
#!/usr/bin/env python3
"""Publication-quality splicing frequency visualizations:
(1) ΔΨ volcano, (2) Junction usage heatmap, (3) Summary bar chart,
(4) Junction count distribution violin plots."""
import os, sys, warnings
import pandas as pd
import numpy as np
warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

$(generate_python_palette_block)

print("=" * 80)
print(f"Splicing Frequency Visualization  [{_PALETTE_NAME} palette]")
print("=" * 80)

sf_dir  = "output/splicing_frequency"
fig_dir = "output/figures"
os.makedirs(fig_dir, exist_ok=True)

all_file = os.path.join(sf_dir, "differential_splicing_results.txt")
sig_file = os.path.join(sf_dir, "significant_splicing_events.txt")
jc_file  = os.path.join(sf_dir, "junction_counts.txt")

if not os.path.exists(all_file):
    print("  No splicing frequency results — skipping."); sys.exit(0)

sf_all = pd.read_csv(all_file, sep="\t")
if sf_all.empty:
    print("  Splicing frequency results empty — skipping."); sys.exit(0)

sf_sig = pd.read_csv(sig_file, sep="\t") if os.path.exists(sig_file) else pd.DataFrame()
samples = pd.read_csv("samples.txt", sep="\t")

# ══════════════════════════════════════════════════════════════
# 1. ΔΨ VOLCANO — per comparison
# ══════════════════════════════════════════════════════════════
comparisons = sf_all["comparison"].unique()
for comp in comparisons:
    sub = sf_all[sf_all["comparison"] == comp].copy()
    sub = sub.dropna(subset=["delta_psi", "padj"])
    if sub.empty:
        continue
    sub["neg_log10_padj"] = -np.log10(sub["padj"].clip(lower=1e-300))

    sub["category"] = "NS"
    sub.loc[(sub["padj"] < 0.05) & (sub["delta_psi"] >  10), "category"] = "Inclusion ↑"
    sub.loc[(sub["padj"] < 0.05) & (sub["delta_psi"] < -10), "category"] = "Inclusion ↓"
    n_up   = (sub["category"] == "Inclusion ↑").sum()
    n_down = (sub["category"] == "Inclusion ↓").sum()
    color_map = {"Inclusion ↑": COLOR_UP, "Inclusion ↓": COLOR_DOWN, "NS": COLOR_NS}

    fig, ax = plt.subplots(figsize=(7, 5.5))
    for cat in ["NS", "Inclusion ↓", "Inclusion ↑"]:
        s = sub[sub["category"] == cat]
        ax.scatter(s["delta_psi"], s["neg_log10_padj"],
                   s=10, alpha=0.5 if cat == "NS" else 0.75,
                   c=color_map[cat], edgecolors="none",
                   label=f"{cat} ({len(s):,})", rasterized=True)

    ax.axhline(-np.log10(0.05), color="#888", ls="--", lw=0.6, alpha=0.7)
    ax.axvline( 10, color="#888", ls="--", lw=0.6, alpha=0.7)
    ax.axvline(-10, color="#888", ls="--", lw=0.6, alpha=0.7)

    # Annotate top junctions
    top_j = sub[sub["category"] != "NS"].nsmallest(8, "padj")
    for _, r in top_j.iterrows():
        jlabel = str(r["junction"]).split(":")[-1] if ":" in str(r["junction"]) else str(r["junction"])[:20]
        ax.annotate(jlabel, xy=(r["delta_psi"], r["neg_log10_padj"]),
                     fontsize=5, color="#444444", xytext=(4, 4),
                     textcoords="offset points",
                     arrowprops=dict(arrowstyle="-", color="#999999", lw=0.3))

    ax.set_xlabel("ΔΨ (Junction Usage Difference)", fontsize=11)
    ax.set_ylabel("−log₁₀(adjusted p-value)", fontsize=11)
    ax.set_title(f"Differential Junction Usage — {comp.replace('_',' ')}   (↑{n_up}  ↓{n_down})",
                  fontsize=11, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8, framealpha=0.9, markerscale=2)
    despine_ax(ax)
    plt.tight_layout()
    plt.savefig(f"{sf_dir}/{comp}_junction_volcano.pdf", dpi=300)
    plt.savefig(f"{sf_dir}/{comp}_junction_volcano.png", dpi=200)
    plt.close()
    print(f"  Junction volcano: {comp}  (↑{n_up} ↓{n_down})")

# ══════════════════════════════════════════════════════════════
# 2. SUMMARY BAR — significant junctions per comparison
# ══════════════════════════════════════════════════════════════
bar_data = []
for comp in sf_all["comparison"].unique():
    sub_all = sf_all[sf_all["comparison"] == comp]
    sub_sig = sf_sig[sf_sig["comparison"] == comp] if not sf_sig.empty and "comparison" in sf_sig.columns else pd.DataFrame()
    n_up = (sub_sig["delta_psi"] > 0).sum() if not sub_sig.empty else 0
    n_down = (sub_sig["delta_psi"] < 0).sum() if not sub_sig.empty else 0
    bar_data.append({"Comparison": comp.replace("_"," "),
                      "Tested": len(sub_all), "Increased": n_up, "Decreased": n_down})
bdf = pd.DataFrame(bar_data)

if not bdf.empty:
    fig, ax = plt.subplots(figsize=(max(6, len(bdf)*1.5), 5))
    x = np.arange(len(bdf))
    ax.bar(x - 0.2, bdf["Increased"], 0.35, color=COLOR_UP,   edgecolor="white", label="Increased Usage")
    ax.bar(x + 0.2, bdf["Decreased"], 0.35, color=COLOR_DOWN, edgecolor="white", label="Decreased Usage")
    ax.set_xticks(x)
    ax.set_xticklabels(bdf["Comparison"], rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("Number of Differential Junctions")
    ax.set_title(f"Differential Junction Usage Summary  [{_PALETTE_NAME}]",
                  fontsize=12, fontweight="bold")
    ax.legend(framealpha=0.9, fontsize=9)

    # Add tested count as text annotation at the top
    for i, row in bdf.iterrows():
        total_sig = row["Increased"] + row["Decreased"]
        if total_sig > 0:
            ax.text(i, max(row["Increased"], row["Decreased"]) + 1,
                    f"({row['Tested']:,} tested)", ha="center", fontsize=6.5, color="#666666")
    despine_ax(ax)
    plt.tight_layout()
    plt.savefig(f"{sf_dir}/junction_summary_barplot.pdf", dpi=300)
    plt.savefig(f"{sf_dir}/junction_summary_barplot.png", dpi=200)
    plt.close()
    print("  Junction summary bar chart saved.")

# ══════════════════════════════════════════════════════════════
# 3. HEATMAP — top differential junctions across samples
# ══════════════════════════════════════════════════════════════
if os.path.exists(jc_file) and not sf_sig.empty:
    jc = pd.read_csv(jc_file, sep="\t", index_col=0)
    valid_samples = [s for s in samples["sample_id"] if s in jc.columns]

    if valid_samples and len(sf_sig) > 0:
        top_junctions = sf_sig.nsmallest(min(40, len(sf_sig)), "pvalue")["junction"].unique()
        top_junctions = [j for j in top_junctions if j in jc.index][:40]

        if top_junctions:
            heat_data = jc.loc[top_junctions, valid_samples].astype(float)
            # Log-transform for visualization
            heat_log = np.log2(heat_data + 1)
            # Z-score per junction
            heat_z = heat_log.subtract(heat_log.mean(axis=1), axis=0).divide(
                        heat_log.std(axis=1).clip(lower=1e-9), axis=0).clip(-3, 3)

            group_map = samples.set_index("sample_id")["group"].to_dict()
            group_labels = [group_map.get(s, "?") for s in valid_samples]
            unique_groups = sorted(set(group_labels))
            group_color_map = {g: PALETTE[i % len(PALETTE)] for i, g in enumerate(unique_groups)}
            col_colors = pd.Series([group_color_map[g] for g in group_labels], index=valid_samples)

            fig_h = max(6, len(heat_z) * 0.2 + 2)
            fig_w = max(7, len(valid_samples) * 0.5 + 3)
            g = sns.clustermap(heat_z, cmap=CMAP_DIV, center=0,
                                col_colors=col_colors,
                                figsize=(fig_w, fig_h),
                                linewidths=0.15, linecolor="#F0F0F0",
                                xticklabels=True, yticklabels=True,
                                cbar_kws={"label": "z-score (log₂ counts)", "shrink": 0.6},
                                dendrogram_ratio=(0.08, 0.1))
            # Shorten junction labels for readability
            ylabels = [l.get_text()[-25:] if len(l.get_text()) > 25 else l.get_text()
                        for l in g.ax_heatmap.get_yticklabels()]
            g.ax_heatmap.set_yticklabels(ylabels, fontsize=5.5)
            g.ax_heatmap.set_xticklabels(g.ax_heatmap.get_xticklabels(), fontsize=7, rotation=45, ha="right")
            g.fig.suptitle(f"Differential Junction Heatmap  [{_PALETTE_NAME}]",
                            fontsize=13, fontweight="bold", y=1.02)
            from matplotlib.patches import Patch
            handles = [Patch(facecolor=group_color_map[g_name], label=g_name) for g_name in unique_groups]
            g.ax_heatmap.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.06, 1.0),
                                 fontsize=7, title="Group", title_fontsize=8, framealpha=0.9)
            plt.savefig(f"{sf_dir}/junction_heatmap.pdf", dpi=300, bbox_inches="tight")
            plt.savefig(f"{sf_dir}/junction_heatmap.png", dpi=200, bbox_inches="tight")
            plt.close()
            print(f"  Junction heatmap: {len(heat_z)} junctions × {len(valid_samples)} samples")

# ══════════════════════════════════════════════════════════════
# 4. VIOLIN — junction count distributions by group
# ══════════════════════════════════════════════════════════════
if os.path.exists(jc_file):
    jc = pd.read_csv(jc_file, sep="\t", index_col=0)
    valid_samples = [s for s in samples["sample_id"] if s in jc.columns]

    if valid_samples:
        # Total junction counts per sample
        total_per_sample = jc[valid_samples].sum(axis=0)
        n_junctions_per_sample = (jc[valid_samples] > 0).sum(axis=0)
        group_map = samples.set_index("sample_id")["group"].to_dict()

        plot_data = pd.DataFrame({
            "sample": total_per_sample.index,
            "total_reads": total_per_sample.values,
            "n_junctions": n_junctions_per_sample.values,
            "group": [group_map.get(s, "?") for s in total_per_sample.index]
        })

        unique_groups = sorted(plot_data["group"].unique())
        group_colors = {g: PALETTE[i % len(PALETTE)] for i, g in enumerate(unique_groups)}

        fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))

        # Total junction reads
        sns.violinplot(data=plot_data, x="group", y="total_reads", ax=axes[0],
                       palette=group_colors, inner=None, alpha=0.3, cut=0)
        sns.stripplot(data=plot_data, x="group", y="total_reads", ax=axes[0],
                      palette=group_colors, size=6, alpha=0.85, edgecolor="white", linewidth=0.3)
        axes[0].set_ylabel("Total Junction Reads", fontsize=10)
        axes[0].set_xlabel("")
        axes[0].set_title("Junction Read Support by Group", fontsize=11, fontweight="bold")
        despine_ax(axes[0])

        # Number of detected junctions
        sns.violinplot(data=plot_data, x="group", y="n_junctions", ax=axes[1],
                       palette=group_colors, inner=None, alpha=0.3, cut=0)
        sns.stripplot(data=plot_data, x="group", y="n_junctions", ax=axes[1],
                      palette=group_colors, size=6, alpha=0.85, edgecolor="white", linewidth=0.3)
        axes[1].set_ylabel("Detected Junctions", fontsize=10)
        axes[1].set_xlabel("")
        axes[1].set_title("Junction Diversity by Group", fontsize=11, fontweight="bold")
        despine_ax(axes[1])

        plt.suptitle(f"Junction Usage Overview  [{_PALETTE_NAME}]",
                      fontsize=13, fontweight="bold", y=1.02)
        plt.tight_layout()
        plt.savefig(f"{sf_dir}/junction_violin_by_group.pdf", dpi=300, bbox_inches="tight")
        plt.savefig(f"{sf_dir}/junction_violin_by_group.png", dpi=200, bbox_inches="tight")
        plt.close()
        print("  Junction violin plots saved.")

print("\nSplicing frequency visualization completed")
PYTHON_EOF

    python3 $TEMP_DIR/splicfreq_visualization.py > $LOG_DIR/advanced/splicfreq_viz.log 2>&1 || \
        log_warn "Splicing frequency visualization had issues. Check: $LOG_DIR/advanced/splicfreq_viz.log"

    log_info "Splicing frequency completed"
}

################################################################################
# SANKEY DIAGRAMS (with journal palette)
################################################################################

generate_sankey_diagrams() {
    log_step "=== Generating publication-grade Sankey / flow diagrams ==="

    cat > $TEMP_DIR/sankey_gen.py << PYTHON_EOF
#!/usr/bin/env python3
"""
Publication-grade Sankey / flow diagrams for DEG functional enrichment.

Flow model:  Comparison -> Gene -> KO -> Function

Design conventions adopted from peer-reviewed practice
------------------------------------------------------
A survey of Sankey/alluvial figures in recent journals (e.g. crossing-reduction
work such as NeatSankey/OmicsSankey, and the now-standard "Sankey + enrichment
dot-plot" layout popularised by SRplot/bioinformatics.com.cn and used widely in
transcriptomics papers) converges on a small set of rules. This module applies
all of them, replacing the previous thin-line alluvial sketch:

  1. THROUGHPUT-PROPORTIONAL NODES — every node's height encodes the number of
     genes flowing through it (true Sankey convention), not a fixed-size box.
  2. TRUE FILLED RIBBONS — flows are filled cubic-Bezier ribbons whose width is
     proportional to the gene count they carry, not constant-width strokes.
  3. CROSSING REDUCTION — node order within each column is optimised with an
     iterative barycentre (median-of-neighbours) sweep, the standard heuristic
     for minimising edge crossings and "swing amplitude".
  4. SOURCE-COLOURED, SEMI-TRANSPARENT FLOWS — ribbons inherit the colour of
     their source node at moderate alpha so overlaps stay legible.
  5. GESTALT GROUPING & CLEAN TYPOGRAPHY — nodes stacked as aligned lists,
     value annotations on labels, generous white space, journal palette.
  6. COMPANION SANKEY + DOT-PLOT — the canonical enrichment figure: genes flow
     into pathways on the left, a dot plot on the right encodes gene count
     (dot size) and significance (dot colour) per pathway.
"""
import pandas as pd, os, sys, glob, warnings
import numpy as np
warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, FancyBboxPatch
import matplotlib.patches as mpatches

$(generate_python_palette_block)

print("=" * 80)
print(f"Sankey / flow diagrams  [{_PALETTE_NAME} palette]")
print("=" * 80)

de_dir     = "output/DE_results"
eggnog_dir = "output/eggnog_enrichment"
sankey_dir = "output/sankey_data"
fig_dir    = "output/figures"
os.makedirs(sankey_dir, exist_ok=True)
os.makedirs(fig_dir, exist_ok=True)

# ──────────────────────────────────────────────────────────────────────────
# 1. COLLECT DATA  (Comparison -> Gene -> KO -> Function)
# ──────────────────────────────────────────────────────────────────────────
all_rows = []
gkf_files = sorted(glob.glob(os.path.join(eggnog_dir, "*_gene_ko_function.tsv")))
if gkf_files:
    for gkf in gkf_files:
        comp = os.path.basename(gkf).replace("_gene_ko_function.tsv", "")
        try:
            df = pd.read_csv(gkf, sep="\t")
            for _, r in df.iterrows():
                all_rows.append({
                    "Comparison": comp.replace("_", " "),
                    "GeneName":   str(r.get("GeneName", r.get("gene_id", ""))),
                    "KO":         str(r.get("KO", "")),
                    "Function":   str(r.get("function", ""))[:48],
                    "direction":  str(r.get("direction", "")),
                })
        except Exception as e:
            print(f"  Skipping {gkf}: {e}")
else:
    csvs = sorted(glob.glob(os.path.join(sankey_dir, "*_sankey_input.csv")))
    for csv_f in csvs:
        comp = os.path.basename(csv_f).replace("_sankey_input.csv", "")
        try:
            df = pd.read_csv(csv_f)
            for _, r in df.iterrows():
                all_rows.append({
                    "Comparison": comp.replace("_", " "),
                    "GeneName":   str(r.get("gene_id", "")),
                    "KO":         str(r.get("KO", "")),
                    "Function":   str(r.get("Pathway", ""))[:48],
                    "direction":  str(r.get("direction", "")),
                })
        except Exception:
            pass

if not all_rows:
    print("  No data for Sankey diagram — skipping.")
    sys.exit(0)

full_df = pd.DataFrame(all_rows)
full_df = full_df[(full_df["GeneName"] != "") & (full_df["KO"] != "")].drop_duplicates()
print(f"  Total flow rows before filtering: {len(full_df)}")

# ── Filter top DEGs per comparison for readability ──
MAX_GENES_PER_COMP = 8
MAX_FUNCTIONS      = 18
filtered_frames = []
for comp in full_df["Comparison"].unique():
    sub = full_df[full_df["Comparison"] == comp]
    keep_genes = sub.groupby("GeneName").size().nlargest(MAX_GENES_PER_COMP).index
    filtered_frames.append(sub[sub["GeneName"].isin(keep_genes)])
filt_df = pd.concat(filtered_frames, ignore_index=True)
top_funcs = filt_df["Function"].value_counts().head(MAX_FUNCTIONS).index
filt_df = filt_df[filt_df["Function"].isin(top_funcs)].reset_index(drop=True)
print(f"  Filtered to {len(filt_df)} rows "
      f"({filt_df['Comparison'].nunique()} comparisons, "
      f"{filt_df['GeneName'].nunique()} genes, "
      f"{filt_df['KO'].nunique()} KOs, {filt_df['Function'].nunique()} functions)")
filt_df.to_csv(os.path.join(sankey_dir, "sankey_filtered_data.tsv"), sep="\t", index=False)

# ──────────────────────────────────────────────────────────────────────────
# 2. SANKEY ENGINE  (barycentre ordering + proportional filled ribbons)
# ──────────────────────────────────────────────────────────────────────────
def build_graph(df, columns):
    """node_val[(layer,name)] = throughput; links = list of dicts."""
    node_val = {}
    for li, col in enumerate(columns):
        for name, cnt in df[col].astype(str).value_counts().items():
            node_val[(li, name)] = int(cnt)
    links = []
    for li in range(len(columns) - 1):
        a, b = columns[li], columns[li + 1]
        grp = df.astype({a: str, b: str}).groupby([a, b]).size().reset_index(name="w")
        for _, r in grp.iterrows():
            links.append({"l": li, "src": str(r[a]), "dst": str(r[b]), "w": int(r["w"])})
    return node_val, links

def order_nodes(columns, node_val, links, iterations=10):
    """Iterative barycentre sweeps to minimise edge crossings."""
    order = {}
    for li in range(len(columns)):
        names = [n for (l, n) in node_val if l == li]
        order[li] = sorted(names, key=lambda n: -node_val[(li, n)])
    out_adj, in_adj = {}, {}
    for lk in links:
        out_adj.setdefault((lk["l"], lk["src"]), []).append((lk["dst"], lk["w"]))
        in_adj.setdefault((lk["l"] + 1, lk["dst"]), []).append((lk["src"], lk["w"]))
    for it in range(iterations):
        forward = (it % 2 == 0)
        cols = range(1, len(columns)) if forward else range(len(columns) - 2, -1, -1)
        for li in cols:
            ref = li - 1 if forward else li + 1
            pos = {n: i for i, n in enumerate(order[ref])}
            adj = in_adj if forward else out_adj
            def bary(n):
                nb = adj.get((li, n), [])
                if not nb:
                    return len(order[li])
                num = sum(pos.get(m, 0) * w for m, w in nb)
                den = sum(w for m, w in nb)
                return num / den if den else 0.0
            order[li] = sorted(order[li], key=bary)
    return order

def layout_nodes(columns, node_val, order, height=1.0, gap_frac=0.025):
    """Assign (y0, y1) per node; node height proportional to throughput."""
    pos = {}
    for li in range(len(columns)):
        names = order[li]
        total = sum(node_val[(li, n)] for n in names) or 1
        n = len(names)
        gap = gap_frac * height
        avail = max(height - gap * (n - 1), height * 0.45)
        y = height
        for name in names:
            h = avail * node_val[(li, name)] / total
            pos[(li, name)] = (y - h, y)
            y -= (h + gap)
    return pos

def ribbon_path(xs, xd, s0, s1, d0, d1):
    """Filled cubic-Bezier ribbon between source band [s0,s1] and dest [d0,d1]."""
    mx = (xs + xd) / 2.0
    verts = [(xs, s1), (mx, s1), (mx, d1), (xd, d1),
             (xd, d0), (mx, d0), (mx, s0), (xs, s0), (xs, s1)]
    codes = [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
             MplPath.LINETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
             MplPath.CLOSEPOLY]
    return MplPath(verts, codes)

def draw_sankey(ax, df, columns, col_labels, layer_colors,
                title="", node_w=0.028, label_val=True):
    node_val, links = build_graph(df, columns)
    order = order_nodes(columns, node_val, links)
    pos   = layout_nodes(columns, node_val, order)
    n_col = len(columns)
    xs_col = np.linspace(0.08, 0.92, n_col)
    center = {k: (v[0] + v[1]) / 2.0 for k, v in pos.items()}

    # order links at each node by the partner's centre to reduce local crossings
    out_links, in_links = {}, {}
    for lk in links:
        out_links.setdefault((lk["l"], lk["src"]), []).append(lk)
        in_links.setdefault((lk["l"] + 1, lk["dst"]), []).append(lk)
    for k in out_links:
        out_links[k].sort(key=lambda lk: center[(lk["l"] + 1, lk["dst"])])
    for k in in_links:
        in_links[k].sort(key=lambda lk: center[(lk["l"], lk["src"])])

    # ---- draw ribbons ----
    src_off = {k: pos[k][1] for k in pos}   # running offset from node top
    dst_off = {k: pos[k][1] for k in pos}
    for li in range(n_col - 1):
        xs = xs_col[li] + node_w / 2.0
        xd = xs_col[li + 1] - node_w / 2.0
        for src in order[li]:
            key = (li, src)
            nv = node_val[key]
            span = pos[key][1] - pos[key][0]
            for lk in out_links.get(key, []):
                frac = lk["w"] / nv if nv else 0
                h = frac * span
                s1 = src_off[key]; s0 = s1 - h; src_off[key] = s0
                dkey = (li + 1, lk["dst"])
                dnv = node_val[dkey]
                dspan = pos[dkey][1] - pos[dkey][0]
                dh = (lk["w"] / dnv if dnv else 0) * dspan
                d1 = dst_off[dkey]; d0 = d1 - dh; dst_off[dkey] = d0
                col = layer_colors[li % len(layer_colors)]
                ax.add_patch(PathPatch(ribbon_path(xs, xd, s0, s1, d0, d1),
                                       facecolor=col, edgecolor="none", alpha=0.42))

    # ---- draw nodes + labels ----
    for li in range(n_col):
        x = xs_col[li]
        col = layer_colors[li % len(layer_colors)]
        for name in order[li]:
            y0, y1 = pos[(li, name)]
            h = max(y1 - y0, 0.004)
            ax.add_patch(FancyBboxPatch((x - node_w / 2.0, y0), node_w, h,
                          boxstyle="round,pad=0.0008,rounding_size=0.004",
                          facecolor=col, edgecolor="white", linewidth=0.6,
                          mutation_aspect=0.6, zorder=3))
            val = node_val[(li, name)]
            txt = name if not (label_val) else f"{name}  ({val})"
            yc = (y0 + y1) / 2.0
            if li == 0:
                ax.text(x - node_w / 2.0 - 0.012, yc, txt, ha="right", va="center",
                        fontsize=7.5, fontweight="bold", color=COLOR_TEXT)
            elif li == n_col - 1:
                ax.text(x + node_w / 2.0 + 0.012, yc, txt, ha="left", va="center",
                        fontsize=6.8, color=COLOR_TEXT)
            else:
                style = "italic" if columns[li] == "GeneName" else "normal"
                ax.text(x + node_w / 2.0 + 0.010, yc, txt, ha="left", va="center",
                        fontsize=6.6, fontstyle=style, color=COLOR_TEXT)

    # ---- column headers ----
    for li, lab in enumerate(col_labels):
        ax.text(xs_col[li], 1.045, lab, ha="center", va="bottom",
                fontsize=11, fontweight="bold",
                color=layer_colors[li % len(layer_colors)])
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.03, 1.10)
    ax.axis("off")
    if title:
        ax.set_title(title, fontsize=13.5, fontweight="bold", pad=16, color=COLOR_TEXT)

# ──────────────────────────────────────────────────────────────────────────
# 3. MAIN 4-LAYER SANKEY  (matplotlib, publication PDF + PNG)
# ──────────────────────────────────────────────────────────────────────────
print("  Drawing 4-layer Sankey (matplotlib)...")
columns    = ["Comparison", "GeneName", "KO", "Function"]
col_labels = ["Comparison", "Gene", "KEGG KO", "Function"]
layer_cols = [PALETTE[0], PALETTE[2], PALETTE[3], PALETTE[5 % len(PALETTE)]]

n_nodes = sum(filt_df[c].nunique() for c in columns)
fig_h   = max(8.5, n_nodes * 0.30 + 2.0)
fig, ax = plt.subplots(figsize=(15, fig_h))
draw_sankey(ax, filt_df, columns, col_labels, layer_cols,
            title=f"DEG Functional-Enrichment Flow  ·  Comparison → Gene → KO → Function  [{_PALETTE_NAME}]")
# flow-direction legend
handles = [mpatches.Patch(facecolor=layer_cols[i], alpha=0.6,
                          label=f"{col_labels[i]} → {col_labels[i+1]} flow")
           for i in range(len(columns) - 1)]
ax.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
          fontsize=8, bbox_to_anchor=(0.5, -0.035))
plt.tight_layout()
plt.savefig(os.path.join(sankey_dir, "enrichment_sankey.pdf"), bbox_inches="tight")
plt.savefig(os.path.join(sankey_dir, "enrichment_sankey.png"), dpi=220, bbox_inches="tight")
plt.savefig(os.path.join(fig_dir, "enrichment_sankey.png"), dpi=220, bbox_inches="tight")
plt.close()
print(f"  Saved: {sankey_dir}/enrichment_sankey.pdf / .png")

# ── Per-comparison Sankey figures (capped) ──
comps = list(filt_df["Comparison"].unique())
for comp in comps[:6]:
    cdf = filt_df[filt_df["Comparison"] == comp]
    if cdf["GeneName"].nunique() < 2:
        continue
    comp_safe = comp.replace(" ", "_")
    cn = sum(cdf[c].nunique() for c in columns)
    fh = max(6.5, cn * 0.34 + 1.5)
    fig, ax = plt.subplots(figsize=(13, fh))
    draw_sankey(ax, cdf, columns, col_labels, layer_cols,
                title=f"Enrichment Flow — {comp}  [{_PALETTE_NAME}]")
    plt.tight_layout()
    plt.savefig(os.path.join(sankey_dir, f"{comp_safe}_sankey.pdf"), bbox_inches="tight")
    plt.savefig(os.path.join(sankey_dir, f"{comp_safe}_sankey.png"), dpi=200, bbox_inches="tight")
    plt.close()
    cdf.to_csv(os.path.join(sankey_dir, f"{comp_safe}_sankey_data.tsv"), sep="\t", index=False)
    print(f"  Per-comparison Sankey: {comp_safe}")

# ──────────────────────────────────────────────────────────────────────────
# 4. COMPANION SANKEY + ENRICHMENT DOT-PLOT
#    (gene → pathway ribbons on the left, dot plot of the same pathways right)
# ──────────────────────────────────────────────────────────────────────────
def gene_ratio_num(s):
    try:
        a, b = str(s).split("/")
        return float(a) / max(float(b), 1.0)
    except Exception:
        return np.nan

enr_files = sorted(glob.glob(os.path.join(eggnog_dir, "*_ko_enrichment.tsv")))
made_dotplot = False
for enr in enr_files[:6]:
    comp = os.path.basename(enr).replace("_ko_enrichment.tsv", "")
    try:
        edf = pd.read_csv(enr, sep="\t")
    except Exception:
        continue
    if edf.empty or "Function" not in edf.columns:
        continue
    pcol = "padj" if "padj" in edf.columns else ("pvalue" if "pvalue" in edf.columns else None)
    if pcol is None:
        continue
    edf = edf.sort_values(pcol).head(14).copy()
    edf["Function"] = edf["Function"].astype(str).str.slice(0, 46)
    edf["ratio"] = edf["GeneRatio"].map(gene_ratio_num) if "GeneRatio" in edf.columns else np.nan
    edf["nlp"]   = -np.log10(edf[pcol].clip(lower=1e-300))
    cnt_col = "DEG_count" if "DEG_count" in edf.columns else None

    # gene -> function membership for this comparison
    gkf = os.path.join(eggnog_dir, f"{comp}_gene_ko_function.tsv")
    if not os.path.exists(gkf):
        continue
    gdf = pd.read_csv(gkf, sep="\t")
    gdf["function"] = gdf["function"].astype(str).str.slice(0, 46)
    gdf = gdf[gdf["function"].isin(set(edf["Function"]))]
    if gdf.empty:
        continue
    keep_g = gdf.groupby("GeneName").size().nlargest(14).index
    gdf = gdf[gdf["GeneName"].isin(keep_g)]
    flow = gdf.rename(columns={"GeneName": "Gene", "function": "Pathway"})[["Gene", "Pathway"]]
    if flow.empty:
        continue

    n_path = edf["Function"].nunique()
    n_gene = flow["Gene"].nunique()
    fh = max(6.0, max(n_path, n_gene) * 0.46 + 1.6)
    fig = plt.figure(figsize=(14, fh))
    gsL = fig.add_axes([0.04, 0.08, 0.52, 0.84])   # Sankey panel
    gsR = fig.add_axes([0.62, 0.08, 0.30, 0.84])   # dot-plot panel

    draw_sankey(gsL, flow, ["Gene", "Pathway"], ["Gene", "Pathway"],
                [PALETTE[2], PALETTE[1]], title="", label_val=False)
    gsL.set_title("Gene → Pathway flow", fontsize=11, fontweight="bold", color=COLOR_TEXT)

    # dot plot — pathways ordered by significance (most significant on top)
    dd = edf.sort_values("nlp", ascending=True).reset_index(drop=True)
    yv = np.arange(len(dd))
    sizes = (dd[cnt_col] if cnt_col else dd["nlp"]).astype(float)
    smin, smax = sizes.min(), sizes.max()
    s_scaled = 60 + 320 * ((sizes - smin) / (smax - smin) if smax > smin else 0.5)
    xv = dd["ratio"].fillna(dd["nlp"] / dd["nlp"].max())
    sc = gsR.scatter(xv, yv, s=s_scaled, c=dd["nlp"], cmap=CMAP_SEQ,
                     edgecolors=COLOR_BORDER, linewidths=0.5, alpha=0.92, zorder=3)
    gsR.set_yticks(yv)
    gsR.set_yticklabels(dd["Function"], fontsize=7.5)
    gsR.set_ylim(-0.7, len(dd) - 0.3)
    gsR.set_xlabel("Gene ratio", fontsize=9.5, fontweight="bold")
    gsR.set_title("Enrichment significance", fontsize=11, fontweight="bold", color=COLOR_TEXT)
    gsR.grid(axis="x", color=COLOR_GRID, linewidth=0.4, alpha=0.7)
    for spine in ("top", "right"):
        gsR.spines[spine].set_visible(False)
    cb = fig.colorbar(sc, ax=gsR, pad=0.02, fraction=0.045)
    cb.set_label("−log₁₀(FDR)", fontsize=8.5)
    if cnt_col:
        for sv in sorted(set([int(sizes.min()), int(sizes.mean()), int(sizes.max())])):
            ss = 60 + 320 * ((sv - smin) / (smax - smin) if smax > smin else 0.5)
            gsR.scatter([], [], s=ss, c=PALETTE[1], edgecolors=COLOR_BORDER,
                        linewidths=0.5, label=f"{sv} genes")
        gsR.legend(title="DEG count", loc="lower right", fontsize=7,
                   title_fontsize=7.5, framealpha=0.9)
    fig.suptitle(f"Functional Enrichment — {comp}  [{_PALETTE_NAME}]",
                 fontsize=13, fontweight="bold", color=COLOR_TEXT, y=1.0)
    plt.savefig(os.path.join(sankey_dir, f"{comp}_sankey_dotplot.pdf"), bbox_inches="tight")
    plt.savefig(os.path.join(sankey_dir, f"{comp}_sankey_dotplot.png"), dpi=210, bbox_inches="tight")
    if not made_dotplot:
        plt.savefig(os.path.join(sankey_dir, "enrichment_sankey_dotplot.png"),
                    dpi=210, bbox_inches="tight")
        plt.savefig(os.path.join(sankey_dir, "enrichment_sankey_dotplot.pdf"),
                    bbox_inches="tight")
    plt.close()
    made_dotplot = True
    print(f"  Sankey + dot-plot companion: {comp}")

# ──────────────────────────────────────────────────────────────────────────
# 5. INTERACTIVE pyecharts SANKEY  (locked layer depths, gradient flows)
# ──────────────────────────────────────────────────────────────────────────
try:
    from pyecharts.charts import Sankey
    from pyecharts import options as opts
    print("  Building interactive Sankey (pyecharts)...")

    nv, lk = build_graph(filt_df, columns)
    depth_of = {}
    for (li, name) in nv:
        depth_of[name] = li   # last writer wins; names are unique per layer here
    layer_color = {0: PALETTE[0], 1: PALETTE[2], 2: PALETTE[3],
                   3: PALETTE[5 % len(PALETTE)]}
    seen, nodes = set(), []
    for (li, name) in sorted(nv.keys()):
        if name in seen:
            continue
        seen.add(name)
        nodes.append({"name": name, "depth": li,
                      "itemStyle": {"color": layer_color.get(li, PALETTE[0]),
                                    "borderColor": "#FFFFFF", "borderWidth": 1}})
    links = [{"source": e["src"], "target": e["dst"],
              "value": e["w"],
              "lineStyle": {"color": "source", "opacity": 0.42, "curveness": 0.55}}
             for e in lk]
    ch = max(640, len(nodes) * 20 + 140)
    chart = (
        Sankey(init_opts=opts.InitOpts(width="1500px", height=f"{ch}px",
                                       bg_color="#FFFFFF", renderer="svg"))
        .add("", nodes, links,
             node_align="justify", node_gap=12, node_width=16,
             layout_iterations=64, orient="horizontal",
             linestyle_opt=opts.LineStyleOpts(opacity=0.42, curve=0.55, color="source"),
             label_opts=opts.LabelOpts(position="right", font_size=11,
                                       font_weight="bold", color="#2D2D2D"),
             tooltip_opts=opts.TooltipOpts(trigger="item",
                                           trigger_on="mousemove"))
        .set_series_opts(emphasis_opts=opts.EmphasisOpts(focus="adjacency"))
        .set_global_opts(
            title_opts=opts.TitleOpts(
                title=f"DEG Functional-Enrichment Sankey  [{_PALETTE_NAME}]",
                subtitle="Comparison → Gene → KEGG KO → Function   ·   hover a node to trace its flow",
                pos_top="1.5%", pos_left="center",
                title_textstyle_opts=opts.TextStyleOpts(font_size=17, font_weight="bold")))
    )
    chart.render(os.path.join(sankey_dir, "enrichment_sankey.html"))
    print(f"  Saved: {sankey_dir}/enrichment_sankey.html")
except ImportError:
    print("  pyecharts not installed — interactive HTML Sankey skipped "
          "(static PDF/PNG already generated).")
except Exception as e:
    print(f"  pyecharts Sankey skipped: {e}")

print("\nSankey diagram generation completed")
PYTHON_EOF
    python3 $TEMP_DIR/sankey_gen.py > $LOG_DIR/sankey_generation.log 2>&1
    if [ $? -eq 0 ]; then log_info "Publication-grade Sankey diagrams generated"
    else log_warn "Sankey generation had issues. Check: $LOG_DIR/sankey_generation.log"; fi
}

################################################################################
# COMPREHENSIVE HTML REPORT GENERATOR
# Builds a single self-contained HTML report:
#   • per-module methodological principles
#   • dynamic results pulled from output files
#   • every PDF figure auto-converted to PNG and embedded as base64
#   • per-figure interpretation guidance
################################################################################

generate_comprehensive_report() {
    log_step "=== Generating comprehensive HTML analysis report ==="

    # ---- 1. Convert all PDF figures to PNG so they embed in HTML ----
    log_info "Rasterising PDF figures for HTML embedding..."
    local converter=""
    if command -v pdftoppm >/dev/null 2>&1; then
        converter="pdftoppm"
    elif command -v convert >/dev/null 2>&1; then
        converter="imagemagick"
    else
        log_warn "Neither pdftoppm nor ImageMagick found; PDF-only figures will be linked, not embedded."
    fi

    if [ -n "$converter" ]; then
        while IFS= read -r pdf; do
            local base="${pdf%.pdf}"
            local png="${base}.png"
            if [ ! -f "$png" ]; then
                if [ "$converter" = "pdftoppm" ]; then
                    pdftoppm -png -r 150 -singlefile "$pdf" "$base" 2>/dev/null || true
                else
                    convert -density 150 "$pdf"[0] "$png" 2>/dev/null || true
                fi
            fi
        done < <(find "$OUTPUT_DIR" -type f -name "*.pdf" 2>/dev/null)
    fi

    # ---- 2. Hand off to Python for the heavy lifting ----
    local report_py="$TEMP_DIR/build_report.py"
    cat > "$report_py" << 'PY_EOF'
#!/usr/bin/env python3
"""Build the comprehensive HTML report. All inputs are read from disk."""
import base64
import datetime
import html
import os
import sys
from pathlib import Path

OUT      = Path("output")
PAL_NAME = os.environ.get("PAL_NAME", "Nature")
THREADS  = os.environ.get("THREADS", "?")
PADJ     = os.environ.get("PADJ_CUTOFF", "0.05")
L2FC     = os.environ.get("LOG2FC_CUTOFF", "1.0")
EGGNOG   = os.environ.get("EGGNOG_DB", "fungi")
LOG_DIR  = Path(os.environ.get("LOG_DIR", "logs"))
VERSION  = os.environ.get("PIPELINE_VERSION", "3.2")
NOW      = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")

# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------
EMBEDDED = set()   # absolute paths of every figure already shown in a module section

def _norm(p):
    try:
        return str(Path(p).resolve())
    except Exception:
        return str(p)

def b64_png(path: Path) -> str:
    """Return a data: URI for a PNG file, or '' if missing."""
    if not path.exists():
        return ""
    try:
        with open(path, "rb") as fh:
            data = base64.b64encode(fh.read()).decode("ascii")
        return f"data:image/png;base64,{data}"
    except Exception:
        return ""

def figure(png_path, caption, interp, fallback_pdf=None):
    """Render a <figure> block. If PNG missing but PDF exists, link to PDF."""
    if png_path:
        EMBEDDED.add(_norm(png_path))
        # a PDF sibling of an embedded PNG counts as covered too
        EMBEDDED.add(_norm(str(Path(png_path).with_suffix(".pdf"))))
    if fallback_pdf:
        EMBEDDED.add(_norm(fallback_pdf))
        EMBEDDED.add(_norm(str(Path(fallback_pdf).with_suffix(".png"))))
    uri = b64_png(Path(png_path)) if png_path else ""
    if uri:
        body = f'<img src="{uri}" alt="{html.escape(caption)}"/>'
    elif fallback_pdf and Path(fallback_pdf).exists():
        body = (f'<div class="pdf-link">📄 Figure available as PDF only — '
                f'<a href="{fallback_pdf}" target="_blank">{fallback_pdf}</a></div>')
    else:
        body = '<div class="missing">— figure not generated —</div>'
    return f"""
<figure class="plot">
  {body}
  <figcaption><strong>Figure.</strong> {html.escape(caption)}</figcaption>
  <div class="interp"><strong>How to read it:</strong> {interp}</div>
</figure>"""

def read_tsv_head(path, n=10):
    """Read first n rows of a TSV/CSV; return list of lists (header + rows)."""
    p = Path(path)
    if not p.exists():
        return None
    sep = "," if p.suffix.lower() == ".csv" else "\t"
    rows = []
    try:
        with open(p, encoding="utf-8", errors="replace") as fh:
            for i, line in enumerate(fh):
                if i > n: break
                rows.append(line.rstrip("\n").split(sep))
    except Exception:
        return None
    return rows

def html_table(rows, max_cols=8):
    if not rows: return ""
    header, *body = rows
    header = header[:max_cols]
    body = [r[:max_cols] for r in body]
    th = "".join(f"<th>{html.escape(c)}</th>" for c in header)
    tr = "".join("<tr>" + "".join(f"<td>{html.escape(str(c))}</td>" for c in r) + "</tr>"
                 for r in body)
    return f'<table class="data"><thead><tr>{th}</tr></thead><tbody>{tr}</tbody></table>'

def file_summary(path, label):
    """Return a small inline 'N rows in X' badge if the file exists."""
    p = Path(path)
    if not p.exists():
        return f'<span class="badge missing-badge">{label}: not generated</span>'
    try:
        n = sum(1 for _ in open(p, encoding="utf-8", errors="replace")) - 1
        return f'<span class="badge">{label}: {n:,} entries</span>'
    except Exception:
        return f'<span class="badge">{label}: present</span>'

def count_lines(path, header=True):
    p = Path(path)
    if not p.exists(): return None
    try:
        n = sum(1 for _ in open(p, encoding="utf-8", errors="replace"))
        return max(0, n - (1 if header else 0))
    except Exception:
        return None

def section(num, anchor, title, body):
    return f"""
<section id="{anchor}">
  <h2><span class="num">{num}.</span> {html.escape(title)}</h2>
  {body}
</section>"""

def principle(text):
    return f'<div class="principle"><strong>Methodological principle.</strong> {text}</div>'

# ----------------------------------------------------------------------------
# Provenance helpers — log discovery & figure auto-discovery
# ----------------------------------------------------------------------------
def discover_logs():
    """Recursively collect every *.log file under LOG_DIR, classified by status."""
    found = []
    if not LOG_DIR.exists():
        return found
    for p in sorted(LOG_DIR.rglob("*.log")):
        if not p.is_file():
            continue
        text = ""
        try:
            text = p.read_text(encoding="utf-8", errors="replace")
        except Exception:
            pass
        low = text.lower()
        n_err  = low.count("error") + low.count("traceback") + low.count("exception")
        n_warn = low.count("warning") + low.count("warn")
        if n_err:
            status = "error"
        elif n_warn:
            status = "warn"
        elif text.strip():
            status = "ok"
        else:
            status = "empty"
        try:
            size = p.stat().st_size
        except Exception:
            size = 0
        # last ~40 non-empty lines as an excerpt
        lines = [ln for ln in text.splitlines() if ln.strip()]
        excerpt = "\n".join(lines[-40:]) if lines else "(log file is empty)"
        rel = p.relative_to(LOG_DIR) if LOG_DIR in p.parents or p.parent == LOG_DIR else p
        found.append({
            "path": str(p), "rel": str(rel), "status": status,
            "errors": n_err, "warnings": n_warn, "size": size, "excerpt": excerpt,
        })
    return found

def collapsible(summary, inner, open_=False):
    op = " open" if open_ else ""
    return (f'<details class="logbox"{op}><summary>{html.escape(summary)}</summary>'
            f'<div class="logbody">{inner}</div></details>')

def discover_figures():
    """Glob every PNG/PDF under OUT, return those not already embedded in a section."""
    if not OUT.exists():
        return []
    seen, extra = set(), []
    for ext in ("*.png", "*.pdf"):
        for p in sorted(OUT.rglob(ext)):
            if not p.is_file():
                continue
            norm = _norm(str(p))
            if norm in EMBEDDED or norm in seen:
                continue
            # if a PNG twin of a PDF (or vice-versa) is already embedded, skip
            twin = _norm(str(p.with_suffix(".png" if p.suffix == ".pdf" else ".pdf")))
            if twin in EMBEDDED:
                continue
            seen.add(norm)
            extra.append(p)
    # de-duplicate PDF when a PNG twin exists in the extras themselves
    png_stems = {_norm(str(p.with_suffix(""))) for p in extra if p.suffix == ".png"}
    return [p for p in extra
            if not (p.suffix == ".pdf" and _norm(str(p.with_suffix(""))) in png_stems)]

def humansize(n):
    f = float(n)
    for unit in ("B", "KB", "MB", "GB"):
        if f < 1024 or unit == "GB":
            return (f"{int(f)} {unit}" if unit == "B" else f"{f:.1f} {unit}")
        f /= 1024
    return f"{f:.1f} GB"

# ----------------------------------------------------------------------------
# Per-module content builders
# ----------------------------------------------------------------------------
def s_annotation():
    stats = Path("output/genome_annotation/annotation_statistics.tsv")
    body = principle(
        "Ab-initio gene prediction with <em>Augustus</em> on a soft-masked, "
        "length-filtered genome assembly. Augustus uses a generalized hidden "
        "Markov model trained on species-specific gene structure (here "
        f"<code>{os.environ.get('AUGUSTUS_SPECIES','fusarium_graminearum')}</code>) "
        "to call coding genes, with optional tRNA scanning. The output GFF "
        "feeds downstream quantification."
    )
    if stats.exists():
        rows = read_tsv_head(stats, n=200)
        body += "<h4>Annotation statistics</h4>" + html_table(rows)
    body += figure(
        "output/genome_annotation/annotation_summary_plots.png",
        "Genome annotation summary (gene length distribution, exon counts, GC content, feature breakdown).",
        "Gene-length distributions should show a single broad peak in the kilobase range; multi-exon "
        "gene fractions typical for fungi sit between 40–70%. Bimodal length distributions or extreme "
        "GC outliers can signal mis-prediction or contamination.",
        fallback_pdf="output/genome_annotation/annotation_summary_plots.pdf"
    )
    return body

def s_qc():
    qc_dir = Path("output/qc")
    n_reports = len(list(qc_dir.glob("*_fastqc.html"))) if qc_dir.exists() else 0
    body = principle(
        "FastQC profiles each FASTQ for per-base quality, adapter content, "
        "duplication, GC bias, and over-represented k-mers. It does not modify "
        "reads; it flags samples that require trimming or removal before alignment."
    )
    body += f'<p>Generated <strong>{n_reports}</strong> FastQC reports under <code>output/qc/</code>.</p>'
    body += ('<p class="note">Individual per-sample FastQC HTML reports are not embedded here — '
             'open them directly from the <code>output/qc/</code> folder.</p>')
    return body

def s_alignment():
    body = principle(
        "<em>HISAT2</em> performs splice-aware alignment of reads to the reference genome "
        "using a graph FM-index and a hierarchical small-index strategy. Output is "
        "coordinate-sorted BAM ready for feature counting. Alignment rate is the key "
        "QC metric — fungal libraries should achieve &gt;85% overall alignment."
    )
    body += '<p>BAM files and HISAT2 summary logs are under <code>output/alignment/</code> and <code>logs/hisat2/</code>.</p>'
    return body

def s_quantification():
    body = principle(
        "<em>featureCounts</em> (Subread) tallies reads overlapping annotated features defined in the "
        "GFF/GTF, producing a gene × sample raw-count matrix. The pipeline now <strong>auto-detects the "
        "annotation format</strong> (GTF vs GFF/GFF3) and inspects column 3 and the attribute column to "
        "resolve the correct feature type (<code>-t</code>, e.g. exon / CDS) and grouping attribute "
        "(<code>-g</code>, e.g. gene_id / Parent / ID), so the same step works unmodified across "
        "annotation styles. Both raw counts and TPM-normalized matrices are exported."
    )
    settings = Path("output/quantification/featurecounts_settings.txt")
    if settings.exists():
        try:
            txt = settings.read_text(encoding="utf-8", errors="replace").strip()
        except Exception:
            txt = ""
        if txt:
            body += ('<h4>Auto-detected annotation settings</h4>'
                     f'<pre class="settings">{html.escape(txt)}</pre>')
    body += '<div class="badges">'
    body += file_summary("output/genes.counts.matrix", "Count matrix")
    body += file_summary("output/genes.TPM.matrix", "TPM matrix")
    body += '</div>'
    return body

def s_de():
    body = principle(
        "<em>DESeq2</em> models counts with a negative-binomial GLM, shrinks dispersion across genes "
        "via empirical-Bayes, and tests the Wald statistic for each pairwise contrast between groups. "
        f"Genes with FDR &lt; <code>{PADJ}</code> and |log<sub>2</sub>FC| ≥ <code>{L2FC}</code> are called DEGs. "
        "TPM-normalised values are used for visualisation, raw counts for inference."
    )
    body += '<div class="badges">'
    de_files = sorted(Path("output/DE_results").glob("*_vs_*.csv")) if Path("output/DE_results").exists() else []
    for f in de_files[:8]:
        n = count_lines(f)
        body += f'<span class="badge">{f.stem}: {n if n is not None else "?"} DEGs</span>'
    body += '</div>'

    body += figure(
        "output/figures/PCA_all_samples.png",
        "Principal-component analysis of all samples on variance-stabilised counts.",
        "Samples from the same biological group should cluster together; PC1 typically captures the "
        "dominant developmental or treatment axis. Outliers far from their group cluster suggest "
        "technical artefacts or sample mislabelling.",
        fallback_pdf="output/figures/PCA_all_samples.pdf"
    )

    # Show up to 3 volcano plots
    vols = sorted(Path("output/figures").glob("*_volcano.png")) if Path("output/figures").exists() else []
    for v in vols[:3]:
        comp = v.stem.replace("_volcano", "")
        body += figure(
            str(v),
            f"Volcano plot for contrast {comp}: −log<sub>10</sub>(FDR) vs log<sub>2</sub>(fold change).",
            "Genes in the upper-left and upper-right corners are significantly down- and up-regulated. "
            f"Horizontal threshold marks FDR = {PADJ}; vertical thresholds mark |log<sub>2</sub>FC| = {L2FC}. "
            "A symmetric cloud indicates balanced regulation; a skewed cloud points to global activation or repression."
        )

    body += figure(
        "output/figures/DEG_heatmap.png",
        "Hierarchically clustered expression heatmap of top DEGs across all samples.",
        "Rows are genes (z-scored across samples), columns are samples. Block-diagonal structure aligning "
        "with the column annotation bar confirms group-specific expression programs.",
        fallback_pdf="output/figures/DEG_heatmap.pdf"
    )

    body += figure(
        "output/figures/DEG_summary_barplot.png",
        "Number of up- and down-regulated DEGs per pairwise contrast.",
        "Quickly summarises the magnitude of transcriptional response per contrast. Strongly imbalanced "
        "bars (one direction dominating) suggest a directional regulator (e.g. a master repressor).",
        fallback_pdf="output/figures/DEG_summary_barplot.pdf"
    )
    return body

def s_eggnog():
    body = principle(
        f"Orthology-based functional annotation via <em>eggNOG-mapper</em> against the <code>{EGGNOG}</code> "
        "database, followed by over-representation testing of GO terms, KEGG pathways, and COG categories "
        "for each DEG list (hypergeometric test, BH-adjusted). Bubble plots integrate three statistics "
        "per term: count, FDR, and fold enrichment."
    )
    bubble = sorted(Path("output/eggnog_enrichment").glob("*_bubble_plot.png")) if Path("output/eggnog_enrichment").exists() else []
    for b in bubble[:3]:
        comp = b.stem.replace("_bubble_plot", "")
        body += figure(
            str(b),
            f"Functional-enrichment bubble plot — {comp}.",
            "X-axis = gene-ratio (DEGs in term / DEGs total); Y-axis = enriched terms; "
            "bubble size = gene count; bubble colour = −log<sub>10</sub>(FDR). "
            "Look for clusters of related GO/KEGG terms reinforcing each other — e.g. multiple cell-wall "
            "or secondary-metabolism terms co-enriched signal a coherent biological program."
        )
    return body

def s_ml():
    body = principle(
        "Eight classifiers (logistic regression, SVM, random forest, gradient boosting, XGBoost, "
        "LightGBM, k-NN, naive Bayes) are trained with 5-fold cross-validation on TPM features, "
        "compared by AUC/accuracy/F1, then combined with recursive feature elimination (RFE) and "
        "a stage-wise association ranking (Spearman correlation against the ordinal developmental "
        "stage ordering — exploratory, NOT survival analysis) to identify consensus regulators "
        "robust across algorithms."
    )
    body += figure(
        "output/machine_learning/model_comparison.png",
        "Cross-validated performance comparison across the eight classifiers.",
        "Bars give mean ± SD CV-AUC. Models within one SD of the best are statistically indistinguishable; "
        "favour simpler models (logistic, linear SVM) when they tie tree ensembles for interpretability.",
        fallback_pdf="output/machine_learning/model_comparison.pdf"
    )
    body += figure(
        "output/machine_learning/top_regulatory_factors.png",
        "Top regulatory factors by consensus importance across models.",
        "Genes ranked by importance averaged across all classifiers that report feature weights. "
        "High-consensus genes are robust biomarker candidates — their signal is not tied to one model's quirks.",
        fallback_pdf="output/machine_learning/top_regulatory_factors.pdf"
    )
    body += figure(
        "output/machine_learning/confusion_matrix.png",
        "Confusion matrix of the best-performing model on the held-out test set.",
        "Diagonal cells are correct calls; off-diagonal cells are confusions. A heavy off-diagonal between "
        "two specific groups often indicates biologically continuous (rather than discrete) phenotypes.",
        fallback_pdf="output/machine_learning/confusion_matrix.pdf"
    )
    body += figure(
        "output/machine_learning/regulators_stage_heatmap.png",
        "Expression heatmap of consensus regulators across developmental stages.",
        "Z-scored expression of the top regulators — stage-specific bands reveal the temporal logic "
        "of the regulatory program identified by the ML ensemble.",
        fallback_pdf="output/machine_learning/regulators_stage_heatmap.pdf"
    )
    body += figure(
        "output/machine_learning/method_comparison_scatter.png",
        "Pairwise comparison of feature-importance rankings across methods.",
        "Each point is a gene; axes are importance ranks from two methods. Strong diagonal correlation "
        "= methods agree; scatter = method-specific noise. Genes near the top-left/top-right consistently "
        "are the safest biomarker calls.",
        fallback_pdf="output/machine_learning/method_comparison_scatter.pdf"
    )
    reg_csv = "output/machine_learning/consensus_key_regulators.csv"
    rows = read_tsv_head(reg_csv, n=10)
    if rows:
        body += "<h4>Top 10 consensus key regulators</h4>" + html_table(rows)
    return body

def s_survival():
    body = principle(
        "Developmental stage is used as an ordinal pseudo-time, NOT as survival time — this section is an "
        "exploratory stage-wise association ranking, NOT survival analysis. Kaplan-Meier-style curves stratify "
        "samples by high/low expression of candidate genes (median split, log-rank test on the stage "
        "ordering) and a LASSO-penalised Cox model is fitted to the same ordinal pseudo-time. Both describe "
        "association of gene expression with developmental progression only; they do not estimate survival, "
        "hazard ratios, or prognosis."
    )
    body += figure(
        "output/survival_analysis/kaplan_meier_top_genes.png",
        "Kaplan-Meier-style curves for top stage-associated genes (exploratory; not survival).",
        "Separated curves with small log-rank p-values indicate genes whose expression tracks the "
        "developmental ordering of the samples; overlapping curves indicate weak association. These curves "
        "are a visualisation of stage association only and carry no survival or prognostic interpretation.",
        fallback_pdf="output/survival_analysis/kaplan_meier_top_genes.pdf"
    )
    body += figure(
        "output/survival_analysis/lasso_cox_coefficients.png",
        "LASSO-penalised Cox coefficients fitted to developmental pseudo-time (exploratory association).",
        "Genes retained at the optimal λ form a multi-gene signature associated with the developmental "
        "ordering. Coefficient sign indicates direction only (positive = later-stage trend, negative = "
        "earlier-stage trend); it is not a hazard ratio.",
        fallback_pdf="output/survival_analysis/lasso_cox_coefficients.pdf"
    )
    return body

def s_cerna():
    body = principle(
        "A ceRNA (competing endogenous RNA) network is reconstructed under the miRNA-sponge hypothesis: "
        "RNAs sharing miRNA response elements compete for miRNA binding, so their expression is positively "
        "correlated when controlled for the shared miRNA. Edges are filtered by hypergeometric MRE overlap "
        "and Pearson correlation; hub nodes are scored by weighted degree."
    )
    body += figure(
        "output/cerna_network/cerna_network_plot.png",
        "ceRNA network — competing endogenous RNA interactions.",
        "Nodes = RNAs (mRNA, lncRNA, circRNA); edges = significant ceRNA coupling. Hub nodes (high degree) "
        "are master post-transcriptional regulators; tightly clustered communities often share a small set "
        "of co-targeting miRNAs and may participate in the same pathway.",
        fallback_pdf="output/cerna_network/cerna_network_plot.pdf"
    )
    hubs = read_tsv_head("output/cerna_network/hub_nodes.tsv", n=10)
    if hubs:
        body += "<h4>Top 10 ceRNA hubs</h4>" + html_table(hubs)
    return body

def s_consensus():
    body = principle(
        "<em>ConsensusClusterPlus</em> performs unsupervised molecular subtyping: it repeatedly subsamples "
        f"(here {os.environ.get('CC_REPS','500')} iterations) features and samples, clusters each subsample, "
        "and aggregates pairwise co-clustering frequencies. Stable subtypes correspond to k values whose "
        "consensus matrix is sharply block-diagonal and whose CDF area changes minimally on increasing k."
    )
    # Find any consensus heatmap that exists for k = 2..6
    for k in range(2, int(os.environ.get('CC_MAX_K','6')) + 1):
        png = Path(f"output/consensus_clustering/subtype_heatmap_k{k}.png")
        if png.exists():
            body += figure(
                str(png),
                f"Consensus subtype heatmap, k = {k}.",
                "Rows/columns = samples ordered by cluster; cell colour = consensus co-clustering frequency "
                "across resampling iterations. Tight, blue (high) diagonal blocks against a white off-diagonal "
                "indicate the chosen k is well supported."
            )
            break
    pca_files = sorted(Path("output/consensus_clustering").glob("pca_clusters_k*.png")) if Path("output/consensus_clustering").exists() else []
    if pca_files:
        f = pca_files[0]
        body += figure(
            str(f),
            f"PCA projection coloured by consensus subtype ({f.stem.split('_k')[-1]} clusters).",
            "If subtypes separate cleanly in PC space they reflect a major source of transcriptomic "
            "variance — likely a real biological axis rather than a clustering artefact."
        )
    return body

def s_timeseries():
    body = principle(
        "A likelihood-ratio test (DESeq2 LRT) compares a full model with the group/time factor against "
        "an intercept-only reduced model, identifying genes whose expression depends significantly on "
        "developmental stage. A random-forest classifier then learns to predict early/late stage from "
        "the 500 most variable genes; mean decrease in Gini ranks 'developmental factor' genes."
    )
    n_sig = count_lines("output/time_series/significant_timeseries_genes.txt")
    if n_sig is not None:
        body += f'<p class="metric">Time-dependent genes (LRT, FDR &lt; 0.05): <strong>{n_sig:,}</strong></p>'

    metrics = Path("output/time_series/ml_metrics.txt")
    if metrics.exists():
        try:
            kv = dict(line.strip().split("\t",1) for line in open(metrics) if "\t" in line)
            body += ('<p class="metric">Random Forest: '
                     f'OOB error = <strong>{kv.get("oob_error","?")}</strong>, '
                     f'held-out accuracy = <strong>{kv.get("test_accuracy","?")}</strong></p>')
        except Exception:
            pass

    body += figure(
        "output/time_series/timeseries_heatmap.png",
        "Z-scored expression of top LRT-significant time-dependent genes across developmental groups.",
        "Rows = genes (hierarchically clustered); columns = developmental groups in temporal order. "
        "Vertical colour bands moving left-to-right correspond to wave-like transcriptional programs; "
        "the row-clustering separates these waves into co-expressed gene cohorts.",
        fallback_pdf="output/time_series/timeseries_heatmap.pdf"
    )
    body += figure(
        "output/time_series/timeseries_pca_trajectory.png",
        "PCA trajectory through developmental time (arrows connect successive group centroids).",
        "A smooth, monotonic arc through PC space supports a continuous developmental trajectory. "
        "Loops or reversals can indicate cyclic regulation or that two groups are transcriptionally similar despite different labels.",
        fallback_pdf="output/time_series/timeseries_pca_trajectory.pdf"
    )
    body += figure(
        "output/time_series/top_developmental_factors.png",
        "Top 20 developmental-factor genes ranked by Random-Forest mean-decrease-in-Gini.",
        "Higher importance = larger impurity reduction when splitting on that gene. The top genes "
        "are strong predictors of developmental stage and are prime targets for functional follow-up.",
        fallback_pdf="output/time_series/top_developmental_factors.pdf"
    )
    return body

def s_wgcna():
    body = principle(
        "Weighted gene co-expression network analysis (<em>WGCNA</em>) raises the Pearson correlation "
        "matrix to a soft-threshold power chosen so the network is approximately scale-free, then clusters "
        "genes into modules via topological-overlap dissimilarity and dynamic tree cutting. Module eigengenes "
        "(first PC of each module) are correlated with sample traits to assign biological meaning."
    )
    body += figure(
        "output/wgcna/scale_free_topology.png",
        "Scale-free topology fit and mean connectivity vs soft-threshold power.",
        "Pick the smallest power where R² ≥ 0.9 (left panel) — this is the elbow at which the network "
        "becomes approximately scale-free. Mean connectivity (right) drops monotonically; we want the "
        "lowest power compatible with the scale-free criterion to preserve information.",
        fallback_pdf="output/wgcna/scale_free_topology.pdf"
    )
    body += figure(
        "output/wgcna/gene_dendrogram_and_modules.png",
        "Gene clustering dendrogram with module colour assignments.",
        "Each leaf is a gene; coloured bands underneath show module membership. Grey = unassigned. "
        "The biological-meaningfulness of modules is then assessed in the module-trait heatmap.",
        fallback_pdf="output/wgcna/gene_dendrogram_and_modules.pdf"
    )
    body += figure(
        "output/wgcna/module_trait_relationships.png",
        "Module–trait correlation heatmap (Pearson r, p-value in parentheses).",
        "Each cell shows the correlation between a module eigengene and a sample group. Strong red/blue "
        "cells with small p-values identify modules whose collective expression tracks a specific developmental "
        "stage — these modules likely contain the regulators and effectors of that program.",
        fallback_pdf="output/wgcna/module_trait_relationships.pdf"
    )
    hubs = read_tsv_head("output/wgcna/hub_genes.txt", n=20)
    if hubs:
        body += "<h4>Module hub genes</h4>" + html_table(hubs)
    return body

def s_splicing():
    body = principle(
        "<em>rMATS</em> detects five canonical alternative-splicing event classes (SE, MXE, A5SS, A3SS, RI) "
        "from BAM files using a hierarchical model on inclusion-junction reads. Differential splicing is "
        f"tested per event; significant events use FDR &lt; <code>{os.environ.get('AS_FDR','0.05')}</code> "
        "and |ΔPSI| ≥ 0.1 by convention."
    )
    body += figure(
        "output/alternative_splicing/AS_event_summary.png",
        "Counts of significant AS events per category per contrast.",
        "Tall SE (skipped-exon) bars are typical in metazoans; in fungi, intron retention (RI) often "
        "dominates instead. Disproportionate categories per contrast highlight stage-specific splicing strategies.",
        fallback_pdf="output/alternative_splicing/AS_event_summary.pdf"
    )
    body += figure(
        "output/alternative_splicing/AS_event_type_donut.png",
        "Proportional composition of AS event types across all detected events.",
        "Donut wedges show the global breakdown of splicing modalities used by the organism. "
        "Compare against the per-contrast bar chart to spot stage-specific over-use of one event class.",
        fallback_pdf="output/alternative_splicing/AS_event_type_donut.pdf"
    )
    vols = sorted(Path("output/alternative_splicing").glob("*_dpsi_volcano.png"))
    for v in vols[:2]:
        comp = v.stem.replace("_dpsi_volcano", "")
        body += figure(
            str(v),
            f"ΔPSI volcano for contrast {comp}.",
            "X-axis = ΔPSI (change in percent-spliced-in); Y-axis = −log<sub>10</sub>(FDR). Events in the "
            "upper-left/right are the strongest stage-specific splicing switches and merit RT-PCR validation."
        )
    body += figure(
        "output/alternative_splicing/AS_heatmap.png",
        "Sample-level PSI heatmap of top differential events.",
        "Block-diagonal structure aligning with group labels confirms reproducible splicing programs. "
        "Single-sample outliers may indicate technical artefacts in junction-read counting.",
        fallback_pdf="output/alternative_splicing/AS_heatmap.pdf"
    )
    return body

def s_apa():
    body = principle(
        "Alternative polyadenylation (APA) shifts 3′-UTR length, modulating miRNA-target sites and "
        "mRNA stability. We score relative usage of proximal vs distal poly(A) sites and test for "
        "differential usage across groups — gene-level PDUI (Percentage of Distal poly(A) site Usage Index) "
        "shifts reveal stage-specific 3′-UTR remodelling."
    )
    vols = sorted(Path("output/apa_analysis").glob("*_apa_volcano.png"))
    for v in vols[:2]:
        comp = v.stem.replace("_apa_volcano", "")
        body += figure(str(v),
            f"APA volcano for contrast {comp} (ΔPDUI vs FDR).",
            "Negative ΔPDUI = 3′-UTR shortening (proximal site favoured), often associated with proliferation; "
            "positive ΔPDUI = lengthening, often associated with differentiation in metazoans.")
    body += figure(
        "output/apa_analysis/APA_summary_barplot.png",
        "Number of significant APA events per contrast, split by lengthening vs shortening.",
        "Directional imbalance (e.g. global shortening at one stage) suggests a coordinated 3′-end "
        "remodelling program rather than gene-by-gene regulation.",
        fallback_pdf="output/apa_analysis/APA_summary_barplot.pdf"
    )
    body += figure(
        "output/apa_analysis/APA_top_genes_boxplot.png",
        "PDUI distribution for the top APA-regulated genes across sample groups.",
        "Boxes group samples by stage; clear vertical separation between groups marks high-confidence APA targets.",
        fallback_pdf="output/apa_analysis/APA_top_genes_boxplot.pdf"
    )
    body += figure(
        "output/apa_analysis/APA_heatmap.png",
        "Heatmap of top APA events across all samples.",
        "Rows = events (z-scored PDUI); columns = samples. Group-aligned blocks confirm reproducibility "
        "of the 3′-UTR remodelling signal.",
        fallback_pdf="output/apa_analysis/APA_heatmap.pdf"
    )
    return body

def s_editing():
    body = principle(
        "RNA editing sites are called from BAM pileups by contrasting RNA reads against the reference "
        f"genome at well-covered (≥{os.environ.get('EDIT_MIN_COVERAGE','10')}×), high-quality "
        f"(Q≥{os.environ.get('EDIT_MIN_QUALITY','20')}) positions. Variant fraction ≥ "
        f"{os.environ.get('EDIT_MIN_VARIANT_FREQ','0.1')} is required. In fungi, A-to-I editing during "
        "sexual development is the canonical signal; C-to-U has been reported in some lineages."
    )
    body += figure(
        "output/rna_editing/editing_type_distribution.png",
        "Distribution of RNA-editing substitution types.",
        "A strong A→G (= A-to-I edited then read as G after reverse transcription) signal supports active "
        "ADAR-like editing. Roughly uniform substitution rates instead point to sequencing error or SNPs.",
        fallback_pdf="output/rna_editing/editing_type_distribution.pdf"
    )
    body += figure(
        "output/rna_editing/editing_chromosomal_distribution.png",
        "Genome-wide distribution of editing sites by chromosome.",
        "Uniform density per Mb is expected for an active editing program; hotspots are often associated "
        "with retrotransposon-derived dsRNA structures that recruit the editing machinery.",
        fallback_pdf="output/rna_editing/editing_chromosomal_distribution.pdf"
    )
    body += figure(
        "output/rna_editing/editing_quality_depth.png",
        "Joint distribution of variant-quality vs read depth at edited sites.",
        "Sites passing both depth and quality filters cluster in the upper-right region. A long low-quality "
        "tail flags candidate false-positive calls.",
        fallback_pdf="output/rna_editing/editing_quality_depth.pdf"
    )
    body += figure(
        "output/rna_editing/editing_genomic_density.png",
        "Editing-site density along the genome (sliding-window).",
        "Peaks identify candidate editing hotspots — overlap with annotated dsRNA-forming regions "
        "(inverted repeats) strengthens the biological interpretation.",
        fallback_pdf="output/rna_editing/editing_genomic_density.pdf"
    )
    return body

def s_splicfreq():
    body = principle(
        "Beyond canonical AS event categories, we quantify junction-usage frequency directly from "
        "spliced-alignment tags and test for differential junction usage between groups. This catches "
        "novel and cryptic junctions that rMATS event classes miss."
    )
    body += figure(
        "output/splicing_frequency/junction_summary_barplot.png",
        "Number of differentially used junctions per contrast.",
        "Captures the breadth of splicing remodelling per stage transition. Combined with the AS event "
        "summary, it disentangles canonical vs novel splicing changes.",
        fallback_pdf="output/splicing_frequency/junction_summary_barplot.pdf"
    )
    vols = sorted(Path("output/splicing_frequency").glob("*_junction_volcano.png"))
    for v in vols[:2]:
        comp = v.stem.replace("_junction_volcano","")
        body += figure(str(v),
            f"Junction-usage volcano for contrast {comp}.",
            "Significant junctions in the upper-tail are candidate alternative or cryptic splice sites whose "
            "activation/repression discriminates the two stages.")
    body += figure(
        "output/splicing_frequency/junction_heatmap.png",
        "Heatmap of top differentially used junctions across samples.",
        "Group-aligned banding confirms reproducibility; isolated samples diverging from their group can "
        "flag library-prep-induced junction-counting noise.",
        fallback_pdf="output/splicing_frequency/junction_heatmap.pdf"
    )
    body += figure(
        "output/splicing_frequency/junction_violin_by_group.png",
        "Violin plots of junction usage rates by sample group for top events.",
        "Non-overlapping violins between groups confirm high-confidence stage-specific junction usage.",
        fallback_pdf="output/splicing_frequency/junction_violin_by_group.pdf"
    )
    return body

def s_sankey():
    body = principle(
        "Sankey (flow) diagrams trace genes through the multi-layered analysis: differential-expression "
        "contrast → gene → KO ortholog → functional category. Following peer-reviewed conventions, the "
        "rewritten module draws <strong>true magnitude-proportional ribbons</strong> (flow width ∝ gene "
        "count), applies an <strong>iterative barycentre ordering</strong> heuristic to minimise edge "
        "crossings, sizes node heights by total throughput, and colours semi-transparent ribbons by their "
        "source node. A companion <strong>Sankey + enrichment dot-plot</strong> pairs the flow view with a "
        "right-hand dot plot where dot size encodes gene count and colour encodes enrichment significance — "
        "the canonical bioinformatics enrichment figure."
    )
    body += figure(
        "output/figures/enrichment_sankey.png",
        "Four-layer Sankey integrating DEG contrasts, genes, KEGG orthologs (KO) and functional categories.",
        "Read left to right. A thick, low-crossing stream from one contrast converging into a single "
        "functional category marks a stage-specific module of co-regulated, functionally related genes. "
        "Ribbons that fan out from one gene into several categories flag pleiotropic regulators.",
        fallback_pdf="output/sankey_data/enrichment_sankey.pdf"
    )
    body += figure(
        "output/sankey_data/enrichment_sankey_dotplot.png",
        "Sankey + enrichment dot-plot: gene-to-pathway flows beside a significance-scaled dot plot.",
        "The dot plot on the right ranks enriched pathways: larger dots = more DEGs in the pathway, "
        "warmer/− log-scaled colour = stronger statistical enrichment. Pathways at the top combine high "
        "gene count with high significance and are the most robust functional signals.",
        fallback_pdf="output/sankey_data/enrichment_sankey_dotplot.pdf"
    )
    # per-comparison Sankeys are auto-discovered and shown if present
    percomp = sorted(Path("output/sankey_data").glob("*_sankey.png")) if Path("output/sankey_data").exists() else []
    percomp = [p for p in percomp if p.name != "enrichment_sankey.png"]
    if percomp:
        body += ('<h4>Per-comparison flow diagrams</h4>'
                 '<p class="note">One Sankey per differential-expression contrast '
                 f'({len(percomp)} generated; capped at 6 shown).</p>')
        for p in percomp[:6]:
            comp = p.stem.replace("_sankey", "")
            body += figure(
                str(p),
                f"Per-comparison Sankey — contrast {comp}.",
                "Restricting the flow to a single contrast isolates the genes and pathways that respond "
                "specifically in that comparison, without dilution from other stages.",
                fallback_pdf=str(p.with_suffix(".pdf"))
            )
    interactive = Path("output/sankey_data/enrichment_sankey.html")
    if interactive.exists():
        body += ('<p class="note">An interactive version with hover-to-highlight adjacency '
                 'is available at <code>output/sankey_data/enrichment_sankey.html</code>.</p>')
    return body

def s_runlogs():
    """Auto-discovered run-log dashboard with per-module collapsible excerpts."""
    logs = discover_logs()
    body = principle(
        "Every analytical module writes a timestamped log to <code>logs/</code>. This section is built by "
        "recursively scanning that directory at report time, so it reflects exactly what ran. Each log is "
        "classified by scanning its text for error / warning markers, giving a fast provenance check "
        "before the scientific results are trusted."
    )
    if not logs:
        body += ('<div class="missing">No log files were found under '
                 f'<code>{html.escape(str(LOG_DIR))}</code>.</div>')
        return body
    n_ok    = sum(1 for l in logs if l["status"] == "ok")
    n_warn  = sum(1 for l in logs if l["status"] == "warn")
    n_err   = sum(1 for l in logs if l["status"] == "error")
    n_empty = sum(1 for l in logs if l["status"] == "empty")
    body += ('<div class="badges">'
             f'<span class="badge">{len(logs)} log files</span>'
             f'<span class="badge log-ok">{n_ok} clean</span>'
             f'<span class="badge log-warn">{n_warn} with warnings</span>'
             f'<span class="badge log-err">{n_err} with errors</span>'
             + (f'<span class="badge missing-badge">{n_empty} empty</span>' if n_empty else '')
             + '</div>')
    # dashboard table
    icon = {"ok": "✓", "warn": "⚠", "error": "✕", "empty": "∅"}
    rows = ""
    for l in logs:
        cls = {"ok": "log-ok", "warn": "log-warn", "error": "log-err", "empty": "missing-badge"}[l["status"]]
        rows += (f'<tr><td><span class="badge {cls}">{icon[l["status"]]} {l["status"]}</span></td>'
                 f'<td><code>{html.escape(l["rel"])}</code></td>'
                 f'<td style="text-align:right">{l["warnings"]}</td>'
                 f'<td style="text-align:right">{l["errors"]}</td>'
                 f'<td style="text-align:right">{humansize(l["size"])}</td></tr>')
    body += ('<table class="data"><thead><tr><th>Status</th><th>Log file</th>'
             '<th>Warnings</th><th>Errors</th><th>Size</th></tr></thead>'
             f'<tbody>{rows}</tbody></table>')
    # collapsible excerpts — errors first and opened, then the rest
    body += '<h4>Log excerpts</h4>'
    body += ('<p class="note">Last lines of each log. Logs flagged with errors are expanded by '
             'default; click any header to expand the others.</p>')
    for l in sorted(logs, key=lambda x: {"error": 0, "warn": 1, "ok": 2, "empty": 3}[x["status"]]):
        pre = f'<pre class="logexcerpt">{html.escape(l["excerpt"])}</pre>'
        body += collapsible(f'[{l["status"].upper()}] {l["rel"]}', pre,
                            open_=(l["status"] == "error"))
    return body

def s_gallery():
    """Appendix: every figure on disk that was not embedded in a module section."""
    extras = discover_figures()
    body = principle(
        "To guarantee completeness, the report scans the entire <code>output/</code> tree for image files "
        "and embeds any figure that was not already shown in a module section above. Nothing a module "
        "produced is silently dropped from the report."
    )
    if not extras:
        body += ('<p class="note">All generated figures were already embedded in their module '
                 'sections — no additional figures to show.</p>')
        return body
    body += f'<p class="note">{len(extras)} additional figure(s) discovered on disk.</p>'
    for p in extras:
        rel = p.relative_to(OUT) if OUT in p.parents else p
        module = rel.parts[0] if len(rel.parts) > 1 else "output"
        cap = (f"{rel.name} — produced by the <code>{html.escape(module)}</code> module. "
               "Auto-discovered figure not explicitly catalogued above.")
        if p.suffix == ".png":
            body += figure(str(p), f"{rel}",
                            "Supplementary figure located by the report's figure scan. "
                            f"Source module: {html.escape(module)}.")
        else:
            body += (f'<figure class="plot"><div class="pdf-link">📄 PDF figure — '
                     f'<a href="{html.escape(str(p))}" target="_blank">{html.escape(str(rel))}</a></div>'
                     f'<figcaption><strong>Figure.</strong> {cap}</figcaption></figure>')
    return body

# ----------------------------------------------------------------------------
# Assemble report
# ----------------------------------------------------------------------------
SECTIONS = [
    ("1",  "annot",      "Genome Annotation",                 s_annotation),
    ("2",  "qc",         "Read Quality Control",              s_qc),
    ("3",  "align",      "Read Alignment",                    s_alignment),
    ("4",  "quant",      "Gene-level Quantification",         s_quantification),
    ("5",  "de",         "Differential Expression",           s_de),
    ("6",  "eggnog",     "Functional Enrichment (EggNOG)",    s_eggnog),
    ("7",  "ml",         "Machine-Learning Biomarker Mining", s_ml),
    ("8",  "survival",   "Stage-Wise Association Analysis (exploratory; not survival)", s_survival),
    ("9",  "cerna",      "ceRNA Regulatory Network",          s_cerna),
    ("10", "consensus",  "Consensus Molecular Subtyping",     s_consensus),
    ("11", "timeseries", "Time-Series Dynamics + ML",         s_timeseries),
    ("12", "wgcna",      "WGCNA Co-expression Modules",       s_wgcna),
    ("13", "splicing",   "Alternative Splicing (rMATS)",      s_splicing),
    ("14", "apa",        "Alternative Polyadenylation",       s_apa),
    ("15", "editing",    "RNA Editing",                       s_editing),
    ("16", "splicfreq",  "Differential Splicing Frequency",   s_splicfreq),
    ("17", "sankey",     "Integrated Sankey View",            s_sankey),
    ("18", "runlogs",    "Run Logs & Provenance",             s_runlogs),
    ("19", "gallery",    "Figure Gallery (auto-discovered)",  s_gallery),
]

toc = "<ol>" + "".join(
    f'<li><a href="#{a}">{t}</a></li>' for _, a, t, _ in SECTIONS
) + "</ol>"

sections_html = "".join(section(n, a, t, f()) for n, a, t, f in SECTIONS)

# ---- Top-level summary block ----
summary_rows = []
for path, label in [
    ("output/genes.counts.matrix",                              "Genes quantified"),
    ("output/DE_results",                                       "DE contrasts"),
    ("output/time_series/significant_timeseries_genes.txt",     "Time-dependent genes"),
    ("output/wgcna/hub_genes.txt",                              "WGCNA hub genes"),
    ("output/cerna_network/hub_nodes.tsv",                      "ceRNA hubs"),
    ("output/machine_learning/consensus_key_regulators.csv",    "Consensus regulators"),
]:
    p = Path(path)
    if p.is_dir():
        n = len(list(p.glob("*_vs_*.csv")))
    elif p.exists():
        n = count_lines(path)
    else:
        n = None
    summary_rows.append((label, "—" if n is None else f"{n:,}"))

summary_html = (
    '<table class="summary"><tbody>' +
    "".join(f'<tr><td>{html.escape(l)}</td><td>{v}</td></tr>' for l, v in summary_rows) +
    "</tbody></table>"
)

# ---- Final HTML ----
HTML = f"""<!DOCTYPE html>
<html lang="en"><head>
<meta charset="utf-8">
<title>Fungal Transcriptome — Comprehensive Report</title>
<style>
:root {{
  --fg:#1f2933; --muted:#52606d; --line:#e4e7eb; --bg:#fafbfc;
  --accent:#2c5282; --accent-soft:#ebf4ff;
  --principle:#fffbe6; --principle-bd:#ffe58f;
  --warn:#fff1f0; --warn-bd:#ffa39e;
}}
* {{ box-sizing:border-box; }}
body {{
  margin:0; font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;
  color:var(--fg); background:var(--bg); line-height:1.55;
}}
header.banner {{
  background:linear-gradient(135deg,#2c5282 0%, #4299e1 100%);
  color:white; padding:2.5rem 2rem;
}}
header.banner h1 {{ margin:0 0 .4rem; font-size:1.9rem; font-weight:600; }}
header.banner p  {{ margin:.2rem 0; opacity:.92; }}
nav.toc {{
  position:sticky; top:0; background:white; border-bottom:1px solid var(--line);
  padding:.7rem 2rem; font-size:.92rem; z-index:10;
}}
nav.toc ol {{ display:flex; flex-wrap:wrap; gap:.4rem 1rem; margin:0; padding:0; list-style:none; counter-reset:tocn; }}
nav.toc li {{ counter-increment:tocn; }}
nav.toc li::before {{ content:counter(tocn) ". "; color:var(--muted); margin-right:.2rem; }}
nav.toc a {{ color:var(--accent); text-decoration:none; }}
nav.toc a:hover {{ text-decoration:underline; }}
main {{ max-width:1100px; margin:0 auto; padding:2rem; }}
section {{ margin:2.4rem 0; padding-top:.5rem; }}
section h2 {{ font-size:1.45rem; border-bottom:2px solid var(--accent); padding-bottom:.3rem; }}
section h2 .num {{ color:var(--accent); margin-right:.4rem; }}
h4 {{ margin-top:1.4rem; color:var(--muted); }}
.principle {{
  background:var(--principle); border-left:4px solid var(--principle-bd);
  padding:.7rem 1rem; margin:1rem 0; border-radius:3px; font-size:.95rem;
}}
figure.plot {{
  margin:1.4rem 0; padding:1rem; background:white; border:1px solid var(--line); border-radius:6px;
}}
figure.plot img {{ display:block; max-width:100%; height:auto; margin:0 auto; }}
figcaption {{ margin-top:.7rem; font-size:.9rem; color:var(--muted); }}
.interp {{
  margin-top:.6rem; padding:.6rem .8rem; background:var(--accent-soft);
  font-size:.88rem; border-radius:3px;
}}
.missing {{
  padding:2rem; text-align:center; color:var(--muted); font-style:italic;
  background:#f5f7fa; border-radius:4px;
}}
.pdf-link {{ padding:1.4rem; text-align:center; background:#f5f7fa; border-radius:4px; font-size:.95rem; }}
.pdf-link a {{ color:var(--accent); }}
table.data, table.summary {{
  border-collapse:collapse; width:100%; margin:1rem 0; font-size:.88rem;
}}
table.data th, table.data td, table.summary td {{
  border:1px solid var(--line); padding:.4rem .6rem; text-align:left;
}}
table.data th {{ background:var(--accent-soft); color:var(--accent); font-weight:600; }}
table.summary td:first-child {{ color:var(--muted); width:55%; }}
table.summary td:last-child  {{ font-weight:600; text-align:right; }}
.badges {{ display:flex; flex-wrap:wrap; gap:.4rem; margin:.6rem 0; }}
.badge {{
  display:inline-block; padding:.18rem .55rem; background:var(--accent-soft);
  color:var(--accent); border-radius:10px; font-size:.82rem;
}}
.missing-badge {{ background:var(--warn); color:#a8071a; }}
.metric {{ font-size:1rem; color:var(--fg); }}
.note {{ font-size:.88rem; color:var(--muted); font-style:italic; }}
footer {{
  text-align:center; padding:1.5rem; color:var(--muted); font-size:.85rem;
  border-top:1px solid var(--line); margin-top:3rem;
}}
.exec-grid {{ display:grid; grid-template-columns:1fr 1fr; gap:1.5rem; }}
@media (max-width:700px) {{ .exec-grid {{ grid-template-columns:1fr; }} }}
.log-ok   {{ background:#e6fffb; color:#006d5b; }}
.log-warn {{ background:#fffbe6; color:#ad6800; }}
.log-err  {{ background:#fff1f0; color:#a8071a; }}
details.logbox {{
  margin:.4rem 0; border:1px solid var(--line); border-radius:4px; background:white;
}}
details.logbox summary {{
  cursor:pointer; padding:.45rem .7rem; font-size:.86rem; font-family:ui-monospace,Menlo,Consolas,monospace;
  color:var(--accent); user-select:none;
}}
details.logbox summary:hover {{ background:var(--accent-soft); }}
details.logbox[open] summary {{ border-bottom:1px solid var(--line); }}
.logbody {{ padding:.3rem .6rem .6rem; }}
pre.logexcerpt, pre.settings {{
  background:#1f2933; color:#e4e7eb; padding:.8rem 1rem; border-radius:4px;
  font-size:.78rem; line-height:1.4; overflow-x:auto; white-space:pre-wrap; word-break:break-word;
}}
pre.settings {{ background:#f5f7fa; color:var(--fg); border:1px solid var(--line); }}
</style>
</head><body>

<header class="banner">
  <h1>Comprehensive Fungal Transcriptome Analysis Report</h1>
  <p>Pipeline v{html.escape(VERSION)} &nbsp;|&nbsp; Palette: <strong>{html.escape(PAL_NAME)}</strong> &nbsp;|&nbsp; Generated {html.escape(NOW)}</p>
  <p>FDR threshold: <strong>{html.escape(PADJ)}</strong> &nbsp;|&nbsp;
     |log<sub>2</sub>FC| threshold: <strong>{html.escape(L2FC)}</strong> &nbsp;|&nbsp;
     Threads: <strong>{html.escape(str(THREADS))}</strong> &nbsp;|&nbsp;
     EggNOG scope: <strong>{html.escape(EGGNOG)}</strong></p>
</header>

<nav class="toc">{toc}</nav>

<main>

<section id="executive">
  <h2><span class="num">0.</span> Executive Summary</h2>
  <p>
    This report integrates 17 analytical modules — from raw-read QC through ab-initio
    annotation, differential expression, functional enrichment, machine-learning
    biomarker discovery, network analysis, consensus subtyping, time-series modelling,
    co-expression networks, and the full spectrum of post-transcriptional regulation
    (alternative splicing, alternative polyadenylation, and RNA editing) — into a
    unified developmental portrait of the fungal transcriptome. It closes with an
    auto-generated run-log dashboard and a complete figure gallery, so the report is
    both a scientific summary and a provenance record of the analysis.
  </p>
  <div class="exec-grid">
    <div>
      <h4>At-a-glance counts</h4>
      {summary_html}
    </div>
    <div>
      <h4>How to navigate this report</h4>
      <p>Each module section is organised as:</p>
      <ul>
        <li><strong>Methodological principle</strong> — yellow box, the algorithm and what it tests.</li>
        <li><strong>Key results</strong> — top hits and counts pulled live from the output files.</li>
        <li><strong>Figures</strong> — every visualization with caption and <em>how-to-read-it</em> guidance.</li>
        <li><strong>Provenance</strong> — Sections 18–19 dashboard the run logs and gather any
            remaining figures so nothing is lost.</li>
      </ul>
      <p>Use the sticky navigation bar at the top to jump between modules. All figures are
      embedded; the report is fully self-contained and shareable as one file.</p>
    </div>
  </div>
</section>

{sections_html}

<section id="integrated">
  <h2><span class="num">20.</span> Integrated Interpretation</h2>
  <p>
    This pipeline deliberately interrogates the transcriptome at multiple, complementary levels —
    transcript abundance (Sections 4–6), predictive structure (Sections 7–11), network architecture
    (Sections 9, 12) and post-transcriptional regulation (Sections 13–16). No single module is decisive
    on its own; the scientific value comes from <strong>convergence</strong>. A gene that is merely a
    statistical DEG may be a passenger of a broad stress response, whereas a gene that is simultaneously
    differentially expressed, functionally coherent with the phenotype, predictive across independent
    classifiers, time-structured, a network hub, and remodelled at the splicing or polyadenylation level
    is far more likely to be a genuine regulator of the developmental programme under study.
  </p>
  <p>
    When prioritising candidates for follow-up, weight genes that satisfy multiple of the following:
  </p>
  <ul>
    <li>Significant DEG in the contrast of interest (Section 5).</li>
    <li>Member of an enriched functional category aligning with the expected phenotype (Section 6).</li>
    <li>High consensus-importance rank across ML classifiers (Section 7).</li>
    <li>Time-dependent under LRT and high RF Gini importance (Section 11).</li>
    <li>WGCNA hub of a module correlating with the trait (Section 12).</li>
    <li>ceRNA-network hub (Section 9) — flags post-transcriptional regulators.</li>
    <li>Subject to AS/APA/editing remodelling at the relevant stage (Sections 13–16) — indicates
        an additional layer of regulation beyond transcript abundance.</li>
  </ul>
  <p>
    Genes scoring positive on ≥ 3 of the above are the highest-confidence candidates and
    warrant biochemical or genetic validation. The integrated Sankey view (Section 17) is the
    fastest way to see these convergences: streams that stay thick from contrast to pathway mark
    coherent, stage-specific modules. Before acting on any result, confirm in the Run Logs dashboard
    (Section 18) that the contributing modules completed without errors.
  </p>
</section>

<section id="outputs">
  <h2><span class="num">21.</span> Output File Structure</h2>
  <pre>output/
  ├── genome_annotation/           Ab-initio gene prediction
  ├── qc/                          FastQC reports
  ├── alignment/                   Sorted BAMs (HISAT2)
  ├── quantification/              featureCounts output + auto-detected settings
  ├── DE_results/                  DESeq2 differential expression tables
  ├── figures/                     PCA, volcano, DEG heatmaps, Sankey
  ├── eggnog_enrichment/           EggNOG annotations + bubble plots
  ├── machine_learning/            Eight-classifier ensemble + RFE
  ├── survival_analysis/           Stage-wise association (KM-style + LASSO; exploratory)
  ├── cerna_network/               ceRNA edges, hubs, network plot
  ├── consensus_clustering/        Subtype calls and heatmaps
  ├── time_series/                 LRT, RF importance, trajectory
  ├── wgcna/                       Modules, eigengenes, module-trait, hubs
  ├── alternative_splicing/        rMATS event tables + plots
  ├── apa_analysis/                APA events
  ├── rna_editing/                 Editing sites + QC
  ├── splicing_frequency/          Junction-usage tables
  └── sankey_data/                 Multi-layer Sankey, Sankey+dot-plot, interactive HTML
logs/                              Per-module run logs (scanned for Section 18)</pre>
</section>

</main>

<footer>
  Generated by Comprehensive Fungal Transcriptome Analysis Pipeline v{html.escape(VERSION)} &nbsp;·&nbsp;
  {html.escape(NOW)}
</footer>

</body></html>
"""

out_html = Path("comprehensive_analysis_report.html")
out_html.write_text(HTML, encoding="utf-8")
size_mb = out_html.stat().st_size / (1024*1024)
print(f"Report written: {out_html}  ({size_mb:.2f} MB)")
PY_EOF

    # ---- 3. Run the Python report builder ----
    PAL_NAME="$PAL_NAME" THREADS="$THREADS" LOG_DIR="$LOG_DIR" \
    OUTPUT_DIR="$OUTPUT_DIR" PIPELINE_VERSION="3.2" \
    PADJ_CUTOFF="$PADJ_CUTOFF" LOG2FC_CUTOFF="$LOG2FC_CUTOFF" \
    EGGNOG_DB="$EGGNOG_DB" \
    CC_REPS="${CC_REPS:-500}" CC_MAX_K="${CC_MAX_K:-6}" \
    AS_FDR="${AS_FDR:-0.05}" \
    EDIT_MIN_COVERAGE="${EDIT_MIN_COVERAGE:-10}" \
    EDIT_MIN_QUALITY="${EDIT_MIN_QUALITY:-20}" \
    EDIT_MIN_VARIANT_FREQ="${EDIT_MIN_VARIANT_FREQ:-0.1}" \
    AUGUSTUS_SPECIES="${AUGUSTUS_SPECIES:-fusarium_graminearum}" \
    python3 "$report_py"

    # ---- 4. Also write the classic plain-text summary for backward compatibility ----
    cat > comprehensive_analysis_report.txt << REPORT_EOF
================================================================================
COMPREHENSIVE FUNGAL TRANSCRIPTOME ANALYSIS REPORT  (v3.2)
================================================================================

Analysis Date: $(date '+%Y-%m-%d %H:%M:%S')
Color Palette: ${PAL_NAME}

CONFIGURATION
  Threads:      $THREADS
  FDR:          $PADJ_CUTOFF
  Log2FC:       $LOG2FC_CUTOFF
  EggNOG scope: $EGGNOG_DB

STEPS EXECUTED
$(for num in "${STEP_NUMBERS[@]}"; do
    if is_step_done "$num"; then
        ts=$(cat "$STEP_STATUS_DIR/step_${num}.done" 2>/dev/null)
        printf "  ✓ Step %2d  %-20s  %s  (%s)\n" "$num" "${STEP_NAMES[$num]}" "${STEP_DISPLAY[$num]}" "$ts"
    fi
done)

The detailed report with embedded figures and interpretations is in:
  comprehensive_analysis_report.html
================================================================================
REPORT_EOF

    log_info "HTML report saved: comprehensive_analysis_report.html"
    log_info "Text summary saved: comprehensive_analysis_report.txt"
}

################################################################################
# MAIN PIPELINE
################################################################################

main() {
    # ---- Parse CLI arguments ----
    local run_steps=""
    local from_step=""
    local to_step=""
    local resume_mode=false
    local show_list=false
    local palette_arg=""

    while [[ $# -gt 0 ]]; do
        case "$1" in
            --step|-s)
                run_steps="$2"; shift 2 ;;
            --from)
                from_step="$2"; shift 2 ;;
            --to)
                to_step="$2"; shift 2 ;;
            --resume|-r)
                resume_mode=true; shift ;;
            --list|-l)
                show_list=true; shift ;;
            --palette|-p)
                palette_arg="$2"; shift 2 ;;
            --help|-h)
                list_steps; exit 0 ;;
            *)
                log_error "Unknown argument: $1. Use --help for usage." ;;
        esac
    done

    # ---- Set palette ----
    set_palette "${palette_arg:-${COLOR_PALETTE}}"

    # ---- Create directories and init tracking before listing steps ----
    mkdir -p "$OUTPUT_DIR" "$LOG_DIR" "$TEMP_DIR"
    init_step_tracking

    # ---- Show list and exit if requested ----
    if [ "$show_list" = true ]; then
        list_steps
        exit 0
    fi

    # ---- Banner ----
    echo ""
    echo "================================================================================"
    echo "COMPREHENSIVE FUNGAL TRANSCRIPTOME ANALYSIS PIPELINE  v3.2"
    echo -e "  Color Palette: ${BOLD}${PAL_NAME}${NC}"
    echo "================================================================================"
    echo ""

    display_config

    log_info "Starting pipeline..."

    # ---- Ensure directories exist ----
    create_directories
    init_step_tracking

    # ---- Determine which steps to run ----
    local steps_to_run=()

    if [ -n "$run_steps" ]; then
        # Comma-separated list of steps
        IFS=',' read -ra step_tokens <<< "$run_steps"
        for token in "${step_tokens[@]}"; do
            token=$(echo "$token" | xargs)  # trim whitespace
            local resolved
            resolved=$(resolve_step "$token") || log_error "Unknown step: '$token'. Use --list to see available steps."
            steps_to_run+=("$resolved")
        done
    elif [ -n "$from_step" ]; then
        local from_num
        from_num=$(resolve_step "$from_step") || log_error "Unknown step: '$from_step'"
        local to_num="${STEP_NUMBERS[-1]}"
        if [ -n "$to_step" ]; then
            to_num=$(resolve_step "$to_step") || log_error "Unknown step: '$to_step'"
        fi
        for num in "${STEP_NUMBERS[@]}"; do
            if [ "$num" -ge "$from_num" ] && [ "$num" -le "$to_num" ]; then
                steps_to_run+=("$num")
            fi
        done
    else
        # Run all steps
        steps_to_run=("${STEP_NUMBERS[@]}")
    fi

    # ---- Display planned steps ----
    echo ""
    log_info "Steps to execute: ${#steps_to_run[@]}"
    for num in "${steps_to_run[@]}"; do
        local skip_mark=""
        if [ "$resume_mode" = true ] && is_step_done "$num"; then
            skip_mark=" ${YELLOW}(skip — already done)${NC}"
        fi
        echo -e "    ${BOLD}$num${NC}  ${STEP_DISPLAY[$num]}${skip_mark}"
    done
    echo ""

    # ---- Execute steps ----
    local total=${#steps_to_run[@]}
    local current=0
    local pipeline_start=$(date +%s)

    for num in "${steps_to_run[@]}"; do
        current=$((current + 1))

        # Skip completed steps in resume mode
        if [ "$resume_mode" = true ] && is_step_done "$num"; then
            log_info "Skipping step $num (${STEP_NAMES[$num]}) — already completed"
            continue
        fi

        echo ""
        echo -e "${CYAN}  [$current/$total]${NC}"

        execute_step "$num"
    done

    # ---- Cleanup ----
    log_info "Cleaning up temporary files..."
    rm -rf "$TEMP_DIR"

    # ---- Summary ----
    local pipeline_end=$(date +%s)
    local total_time=$((pipeline_end - pipeline_start))
    local total_mins=$((total_time / 60))
    local total_secs=$((total_time % 60))

    echo ""
    echo "================================================================================"
    log_info "PIPELINE COMPLETED SUCCESSFULLY!"
    log_info "Total time: ${total_mins}m ${total_secs}s"
    log_info "Palette: ${PAL_NAME}"
    log_info "Steps executed: $current / $total"
    echo "================================================================================"
    echo ""
}

main "$@"
