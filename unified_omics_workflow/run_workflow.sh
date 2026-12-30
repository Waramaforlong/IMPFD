#!/usr/bin/env bash
###############################################################################
#  UNIFIED FUNGAL MULTI-OMICS WORKFLOW
#  Transcriptome · Metabolome · Two-Omics Integration   (single entrypoint)
# ----------------------------------------------------------------------------
#  This orchestrator chains the three original analysis modules into one
#  automated pipeline for fungal developmental research, WITHOUT altering any
#  of their scientific functionality:
#
#     [TRANSCRIPTOME]  comprehensive_fungal_transcriptome_pipeline_v3.2
#     [METABOLOME]     auto-routed between two engines:
#                        - mzML raw files   -> metabolome_mzml_pipeline (v4.1)
#                        - MS-DIAL table /   -> metabolome_matrix_standard.R
#                          pre-made matrix      (+ extended .sh variant)
#     [INTEGRATION]    integration_association.R
#                        (O2PLS · correlation · nine-quadrant · WGCNA)
#
#  KEY FEATURE — automatic metabolomics input recognition:
#     The two metabolomic raw-data formats the brief calls out are detected
#     automatically:
#        (a) MS-DIAL metabolite-identification table (CSV export)
#        (b) raw mzML files (also wiff/wiff2, converted upstream)
#     Detection is by content/extension; the right engine is dispatched with
#     no user intervention.
#
#  Usage:
#     bash run_workflow.sh [options]
#     bash run_workflow.sh --help
#
#  Date  : 2026-06-02
###############################################################################
set -euo pipefail

# ─────────────────────────────────────────────────────────────────────────────
# Resolve paths (workflow is fully relocatable)
# ─────────────────────────────────────────────────────────────────────────────
WF_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"   # unified_omics_workflow/
SCRIPTS_DIR="$WF_ROOT/scripts"
ENGINE_DIR="$SCRIPTS_DIR/engines"
CONFIG_FILE_DEFAULT="$WF_ROOT/config/workflow.config"

# ─────────────────────────────────────────────────────────────────────────────
# Colours / logging
# ─────────────────────────────────────────────────────────────────────────────
RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
BLUE='\033[0;34m'; CYAN='\033[0;36m'; BOLD='\033[1m'; NC='\033[0m'
log_info()  { echo -e "${GREEN}[INFO]${NC}  $(date '+%F %T')  $*"; }
log_warn()  { echo -e "${YELLOW}[WARN]${NC}  $(date '+%F %T')  $*"; }
log_error() { echo -e "${RED}[ERROR]${NC} $(date '+%F %T')  $*" >&2; exit 1; }
log_step()  {
  echo -e "\n${CYAN}════════════════════════════════════════════════════════════════${NC}"
  echo -e "${BOLD}  $*${NC}"
  echo -e "${CYAN}════════════════════════════════════════════════════════════════${NC}"
}
# ─────────────────────────────────────────────────────────────────────────────
# CONFIGURATION  (all overridable via environment or config file)
# ─────────────────────────────────────────────────────────────────────────────
# Which modules to run: comma list of {transcriptome,metabolome,integration,
#   comparative-trans,comparative-metab,comparative-integ,spatial-trans,epitrans}
# or "auto" to decide from available inputs.
MODULES="${MODULES:-auto}"
# Transcriptome analysis depth: basic (standard 22-step) | family-aware (+ gene family dissection)
TRANSCRIPTOME_MODE="${TRANSCRIPTOME_MODE:-basic}"
# Comparative mode: single (same species, multi-stage) | multi (multi-species) | both
COMPARATIVE_MODE="${COMPARATIVE_MODE:-single}"
# Gene families to analyse (only in family-aware mode): all | CAZymes,TFs,kinases,...
GENE_FAMILIES="${GENE_FAMILIES:-all}"

# Output root
OUTPUT_ROOT="${OUTPUT_ROOT:-$WF_ROOT/results_$(date +%Y%m%d_%H%M%S)}"

# ── Transcriptome inputs ─────────────────────────────────────────────────────
RNA_SEQ_DIR="${RNA_SEQ_DIR:-}"          # dir of paired FASTQ files
REF_DIR="${REF_DIR:-}"                   # dir with genome FASTA (+ optional GTF/GFF)
GENE_MATRIX="${GENE_MATRIX:-}"           # pre-computed gene matrix (skip RNA-seq upstream)
TRANSCRIPTOME_STEPS="${TRANSCRIPTOME_STEPS:-}"   # passes through to engine --step/--from

# ── Metabolome inputs ────────────────────────────────────────────────────────
METAB_INPUT="${METAB_INPUT:-}"           # MS-DIAL table OR pre-made matrix CSV
RAW_DIR="${RAW_DIR:-}"                    # dir of mzML / wiff / wiff2 files
DB_DIR="${DB_DIR:-}"                      # spectral DBs for mzML engine
SANKEY_FILE="${SANKEY_FILE:-}"            # optional InChIKey list for KEGG/Sankey
METAB_ENGINE="${METAB_ENGINE:-auto}"      # auto | mzml | matrix-standard | matrix-extended

# ── Integration inputs / params ──────────────────────────────────────────────
NQ_REF="${NQ_REF:-}"                      # nine-quadrant reference group (auto if empty)
NQ_TREAT="${NQ_TREAT:-}"                  # nine-quadrant treatment group (auto if empty)

# ── Comparative / multi-species inputs ─────────────────────────────────────
SPECIES_CONFIG="${SPECIES_CONFIG:-}"          # multi-species config CSV
SPECIES_TREE="${SPECIES_TREE:-}"              # Newick species tree for phylo-aware analysis
SYNTENY_BLOCKS="${SYNTENY_BLOCKS:-}"          # precomputed MCScanX collinearity blocks (TSV)
FAMILY_ASSIGNMENTS="${FAMILY_ASSIGNMENTS:-}"  # gene family assignment TSV from classify_gene_families.py
FEATURE_MERGE_MODE="${FEATURE_MERGE_MODE:-union}"  # union | intersection | ref-guided
REFERENCE_SPECIES="${REFERENCE_SPECIES:-}"    # ref species for ref-guided merge
BATCH_CORRECTION="${BATCH_CORRECTION:-combat}" # combat | none
# ── Spatial transcriptomics inputs ──────────────────────────────────────────
SPATIAL_INPUT="${SPATIAL_INPUT:-}"              # spatial data dir (10X Visium / Stereo-seq)
SPATIAL_TECHNOLOGY="${SPATIAL_TECHNOLOGY:-auto}" # visium | stereoseq | generic | auto
SPATIAL_RESOLUTION="${SPATIAL_RESOLUTION:-0.8}" # clustering resolution
# ── Epitranscriptomics inputs ───────────────────────────────────────────────
EPITRANS_INPUT="${EPITRANS_INPUT:-}"            # MeRIP-seq / m6A-seq data dir
EPITRANS_MODIFICATION="${EPITRANS_MODIFICATION:-m6A}" # m6A | m5C | hm5C | psi | all
EPITRANS_PEAK_FDR="${EPITRANS_PEAK_FDR:-0.05}"  # peak calling FDR
# ── Comparative association params ────────────────────────────────────────────
COMPARATIVE_ASSOC_MODE="${COMPARATIVE_ASSOC_MODE:-cross-species}"  # cross-species | cross-condition
CONDITION_CONFIG="${CONDITION_CONFIG:-}"           # condition config CSV for cross-condition mode
# ── Proteomics inputs ─────────────────────────────────────────────────────────
PROTEOME_INPUT="${PROTEOME_INPUT:-}"               # proteinGroups.txt / generic matrix
PROTEOME_DESIGN="${PROTEOME_DESIGN:-}"             # experimental design CSV (sample,group)
PROTEOME_SPECIES="${PROTEOME_SPECIES:-fungus}"     # species name for annotation
PROTEOME_PTM="${PROTEOME_PTM:-none}"               # PTM analysis: phospho|acetyl|ubiquitin|none
PROTEOME_ANNOTATION="${PROTEOME_ANNOTATION:-}"     # protein -> term table (GO/KEGG/KOG)
PROTEOME_DOMAINS="${PROTEOME_DOMAINS:-}"           # protein -> domain table (InterPro/Pfam)
PROTEOME_LOCALIZATION="${PROTEOME_LOCALIZATION:-}" # protein -> compartment table
PROTEOME_PPI="${PROTEOME_PPI:-}"                   # STRING-style interaction edge table
PROTEOME_PTM_FILE="${PROTEOME_PTM_FILE:-}"         # PTM site table for step 11
# ── 3D Integration inputs ─────────────────────────────────────────────────────
INTEG3D_GENE="${INTEG3D_GENE:-}"                   # gene matrix for 3D integration
INTEG3D_METAB="${INTEG3D_METAB:-}"                 # metabolite matrix for 3D integration
INTEG3D_PROTEIN="${INTEG3D_PROTEIN:-}"             # protein matrix for 3D integration
INTEG3D_TIMEPOINTS="${INTEG3D_TIMEPOINTS:-}"       # comma-separated time points (A,B,C,D,E)
INTEG3D_COR_THRESH="${INTEG3D_COR_THRESH:-0.6}"   # correlation threshold
# ── Comparative association inputs ────────────────────────────────────────────
COMPARATIVE_ASSOC_GENE="${COMPARATIVE_ASSOC_GENE:-}"     # per-species gene matrices dir
COMPARATIVE_ASSOC_METAB="${COMPARATIVE_ASSOC_METAB:-}"   # per-species metab matrices dir
COMPARATIVE_ASSOC_PROTEIN="${COMPARATIVE_ASSOC_PROTEIN:-}" # per-species protein matrices dir
COMPARATIVE_ASSOC_ORTHO="${COMPARATIVE_ASSOC_ORTHO:-}"   # OrthoFinder orthogroups TSV
PATHWAY_ANNOT="${PATHWAY_ANNOT:-}"                       # pathway<TAB>gene annotation for real phyper enrichment
# ── Integrity switch ─────────────────────────────────────────────────────────
# Engines hard-fail on missing real input. Setting ALLOW_SYNTHETIC=1 lets them
# fall back to simulated demo data — the resulting output MUST NOT be used for
# scientific interpretation. It is forwarded to every engine below.
ALLOW_SYNTHETIC="${ALLOW_SYNTHETIC:-0}"
export ALLOW_SYNTHETIC
# ── Shared params (forwarded to engines that accept them) ────────────────────
THREADS="${THREADS:-8}"
PADJ_CUTOFF="${PADJ_CUTOFF:-0.05}"
LOG2FC_CUTOFF="${LOG2FC_CUTOFF:-1.0}"
COLOR_PALETTE="${COLOR_PALETTE:-nature}"
DRY_RUN="${DRY_RUN:-0}"
CONFIG_FILE="${CONFIG_FILE:-$CONFIG_FILE_DEFAULT}"

usage() {
  cat <<'USAGE'
Unified Fungal Multi-Omics Workflow

Usage:
  bash run_workflow.sh [options]

Module selection:
  --modules <list>        Comma list: transcriptome,metabolome,integration,
                          comparative-trans,comparative-metab,comparative-integ,
                          spatial-trans,epitrans
                          or "auto" (default) to infer from provided inputs.
  --transcriptome-mode <m> basic | family-aware (default: basic)
                          basic: standard 22-step developmental pipeline
                          family-aware: + gene family dissection (15 families)
  --comparative-mode <m>   single | multi | both (default: single)
                          single = same-species × multi-stage
                          multi  = multi-species × same-condition
  --gene-families <list>   Comma list or "all" (default: all)
                          CAZymes,proteases,TFs,transporters,kinases,CYP450,
                          BGCs,HSPs,mating,ubiquitin,epigenetic,RasGTPase,
                          ROS,autophagy,terpene
  --species-config <csv>   Multi-species config table (for comparative mode)

Transcriptome inputs (choose ONE source):
  --rna-seq-dir <dir>     Directory of paired-end FASTQ files (runs full
                          upstream RNA-seq + downstream analysis).
  --ref-dir <dir>         Reference genome dir (FASTA, optional GTF/GFF).
  --gene-matrix <csv>     Pre-computed gene expression matrix
                          (gene_id + sample columns); skips RNA-seq upstream.
  --transcriptome-steps <s>   Forwarded to the transcriptome engine
                          (e.g. "--from de" or "--step wgcna").

Metabolome inputs (auto-detected; choose ONE source):
  --metab-input <csv>     MS-DIAL identification table OR a pre-made
                          metabolite x sample matrix CSV. Format is
                          auto-detected.
  --raw-dir <dir>         Directory of raw mzML / wiff / wiff2 files
                          (pos-<Grp>-<Rep>.mzML / neg-<Grp>-<Rep>.mzML).
  --db-dir <dir>          Spectral databases (.msp/.mgf) for the mzML engine.
  --sankey-file <txt>     InChIKey list for KEGG/Sankey (matrix engine).
  --metab-engine <name>   auto | mzml | matrix-standard | matrix-extended

Integration parameters:
  --nq-ref <group>        Nine-quadrant reference group (default: first group).
  --nq-treat <group>      Nine-quadrant treatment group (default: last group).

Comparative & multi-species parameters:
  --species-config <csv>   Multi-species config (species_id, raw_dir, label)
  --species-tree <nwk>     Newick-format species tree for phylo-aware analysis
  --feature-merge-mode <m> union | intersection | ref-guided (default: union)
  --reference-species <id> Reference species for ref-guided merging
  --batch-correction <m>   combat | none (default: combat)

Spatial transcriptomics inputs:
  --spatial-input <dir>    Spatial data directory (10X Visium / Stereo-seq).
                           Expected: counts.csv + coords.csv (or Visium layout).
  --spatial-technology <t> visium | stereoseq | generic | auto (default: auto).
  --spatial-resolution <r> Clustering resolution (default: 0.8).

Epitranscriptomics inputs (MeRIP-seq / m6A-seq):
  --epitrans-input <dir>   Epitranscriptomics data directory.
                           Expected: peaks.bed + counts.csv (or BAM for peak calling).
  --epitrans-modification <m> m6A | m5C | hm5C | psi | all (default: m6A).
  --epitrans-peak-fdr <f>  Peak calling FDR cutoff (default: 0.05).


Proteomics inputs (MaxQuant / FragPipe / DIA-NN / generic CSV):
  --proteome-input <file>  Protein expression matrix or MaxQuant proteinGroups.txt.
  --proteome-design <csv>  Experimental design CSV (sample,group columns).
  --proteome-species <s>   Species name for annotation (default: fungus).
  --proteome-ptm <list>    PTM analysis: phospho, acetyl, ubiquitin, none (default: none).
  --proteome-annotation <tsv>  Protein -> GO/KEGG/KOG term table (long format).
  --proteome-domains <tsv>     Protein -> InterPro/Pfam domain table.
  --proteome-localization <tsv> Protein -> subcellular compartment table.
  --proteome-ppi <tsv>         STRING-style interaction edge table.
  --proteome-ptm-file <tsv>    PTM site table for step 11.

3D Multi-Omics Integration (time-series transcriptome × metabolome × proteome):
  --integ3d-gene <csv>     Gene expression matrix CSV for 3D integration.
  --integ3d-metab <csv>    Metabolite matrix CSV for 3D integration.
  --integ3d-protein <csv>  Protein expression matrix CSV for 3D integration.
  --integ3d-timepoints <s> Comma-separated time points (e.g., A,B,C,D,E).
  --integ3d-cor-thresh <f> Correlation threshold (default: 0.6).

Comparative Multi-Omics Association (cross-species):
  --compar-assoc-gene <d>  Per-species gene matrices directory (or CSV).
  --compar-assoc-metab <d> Per-species metab matrices directory (or CSV).
  --compar-assoc-protein <d> Per-species protein matrices directory (or CSV).
  --compar-assoc-ortho <f> OrthoFinder orthogroups TSV file.
Shared:
  --output <dir>          Output root (default: results_<timestamp>).
  --threads <int>         Threads (default: 8).
  --palette <name>        nature | science | cell | coastal (default: nature).
  --padj <f>              BH-adjusted p-value cutoff (default: 0.05).
  --log2fc <f>            |log2 fold-change| cutoff (default: 1.0).
  --config <file>         Source extra KEY=VALUE overrides from a file.
  --dry-run               Print the plan and validate inputs without executing.
  -h, --help              Show this help.

Examples:
  # Full run: RNA-seq + mzML metabolome + integration
  bash run_workflow.sh --rna-seq-dir ./rna --ref-dir ./genome \
       --raw-dir ./metabolomics_raw --db-dir ./spectral_databases

  # Metabolome from an MS-DIAL export + integration with an existing gene matrix
  bash run_workflow.sh --metab-input ./msdial_export.csv \
       --gene-matrix ./gene-matrix.csv

  # Integration only, from two pre-made matrices
  bash run_workflow.sh --modules integration \
       --gene-matrix ./gene-matrix.csv --metab-input ./meta-matrix.csv
USAGE
}
parse_args() {
  while [[ $# -gt 0 ]]; do
    case "$1" in
      --modules)             MODULES="$2";               shift 2 ;;
      --output)              OUTPUT_ROOT="$2";           shift 2 ;;
      --rna-seq-dir)         RNA_SEQ_DIR="$2";           shift 2 ;;
      --ref-dir)             REF_DIR="$2";               shift 2 ;;
      --gene-matrix)         GENE_MATRIX="$2";           shift 2 ;;
      --transcriptome-steps) TRANSCRIPTOME_STEPS="$2";  shift 2 ;;
      --transcriptome-mode)  TRANSCRIPTOME_MODE="$2";   shift 2 ;;
      --metab-input)         METAB_INPUT="$2";           shift 2 ;;
      --raw-dir)             RAW_DIR="$2";               shift 2 ;;
      --db-dir)              DB_DIR="$2";                shift 2 ;;
      --sankey-file)         SANKEY_FILE="$2";           shift 2 ;;
      --metab-engine)        METAB_ENGINE="$2";          shift 2 ;;
      --nq-ref)              NQ_REF="$2";                shift 2 ;;
      --nq-treat)            NQ_TREAT="$2";              shift 2 ;;
      --threads)             THREADS="$2";               shift 2 ;;
      --palette)             COLOR_PALETTE="$2";         shift 2 ;;
      --padj)                PADJ_CUTOFF="$2";           shift 2 ;;
      --log2fc)              LOG2FC_CUTOFF="$2";         shift 2 ;;
      --comparative-mode)    COMPARATIVE_MODE="$2";      shift 2 ;;
      --gene-families)       GENE_FAMILIES="$2";         shift 2 ;;
      --species-config)      SPECIES_CONFIG="$2";        shift 2 ;;
      --species-tree)        SPECIES_TREE="$2";          shift 2 ;;
      --synteny-blocks)      SYNTENY_BLOCKS="$2";        shift 2 ;;
      --family-assignments)  FAMILY_ASSIGNMENTS="$2";    shift 2 ;;
      --feature-merge-mode)  FEATURE_MERGE_MODE="$2";    shift 2 ;;
      --reference-species)   REFERENCE_SPECIES="$2";     shift 2 ;;
      --batch-correction)    BATCH_CORRECTION="$2";      shift 2 ;;
      --spatial-input)       SPATIAL_INPUT="$2";         shift 2 ;;
      --spatial-technology)  SPATIAL_TECHNOLOGY="$2";    shift 2 ;;
      --spatial-resolution)  SPATIAL_RESOLUTION="$2";    shift 2 ;;
      --epitrans-input)      EPITRANS_INPUT="$2";        shift 2 ;;
      --epitrans-modification) EPITRANS_MODIFICATION="$2"; shift 2 ;;
      --epitrans-peak-fdr)   EPITRANS_PEAK_FDR="$2";     shift 2 ;;
      --config)              CONFIG_FILE="$2";           shift 2 ;;
      --proteome-input)      PROTEOME_INPUT="$2";        shift 2 ;;
      --proteome-design)     PROTEOME_DESIGN="$2";       shift 2 ;;
      --proteome-species)    PROTEOME_SPECIES="$2";      shift 2 ;;
      --proteome-ptm)        PROTEOME_PTM="$2";          shift 2 ;;
      --proteome-annotation) PROTEOME_ANNOTATION="$2";   shift 2 ;;
      --proteome-domains)    PROTEOME_DOMAINS="$2";      shift 2 ;;
      --proteome-localization) PROTEOME_LOCALIZATION="$2"; shift 2 ;;
      --proteome-ppi)        PROTEOME_PPI="$2";          shift 2 ;;
      --proteome-ptm-file)   PROTEOME_PTM_FILE="$2";     shift 2 ;;
      --integ3d-gene)        INTEG3D_GENE="$2";          shift 2 ;;
      --integ3d-metab)       INTEG3D_METAB="$2";         shift 2 ;;
      --integ3d-protein)     INTEG3D_PROTEIN="$2";       shift 2 ;;
      --integ3d-timepoints)  INTEG3D_TIMEPOINTS="$2";    shift 2 ;;
      --integ3d-cor-thresh)  INTEG3D_COR_THRESH="$2";    shift 2 ;;
      --compar-assoc-gene)   COMPARATIVE_ASSOC_GENE="$2";  shift 2 ;;
      --compar-assoc-metab)  COMPARATIVE_ASSOC_METAB="$2"; shift 2 ;;
      --compar-assoc-protein) COMPARATIVE_ASSOC_PROTEIN="$2"; shift 2 ;;
      --compar-assoc-ortho)  COMPARATIVE_ASSOC_ORTHO="$2"; shift 2 ;;
      --compar-assoc-mode)   COMPARATIVE_ASSOC_MODE="$2";  shift 2 ;;
      --condition-config)    CONDITION_CONFIG="$2";         shift 2 ;;
      --dry-run)             DRY_RUN=1;                  shift ;;
      -h|--help)             usage; exit 0 ;;
      *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
    esac
  done
}

# ─────────────────────────────────────────────────────────────────────────────
# PREREQUISITE CHECKS
# ─────────────────────────────────────────────────────────────────────────────
check_prereqs() {
  local missing=()
  command -v Rscript  >/dev/null 2>&1 || missing+=("R/Rscript")
  command -v python3  >/dev/null 2>&1 || missing+=("python3")
  if [[ ${#missing[@]} -gt 0 ]]; then
    log_error "Missing prerequisites: ${missing[*]}. Install them before running."
  fi
  # Check R packages critical for integration (soft check — warn, don't abort)
  Rscript --no-save -e \
    'p<-c("OmicsPLS","WGCNA","ComplexHeatmap","ggplot2","dplyr");
     miss<-p[!sapply(p,requireNamespace,quietly=TRUE)];
     if(length(miss))cat("[WARN] Missing R packages:",paste(miss,collapse=","),"\n")' 2>/dev/null || true
}

# ─────────────────────────────────────────────────────────────────────────────
# AUTO-DETECT MODULES
# ─────────────────────────────────────────────────────────────────────────────
auto_detect_modules() {
  local mods=""
  # Transcriptome: either raw FASTQ dir or pre-made gene matrix
  if [[ -n "$RNA_SEQ_DIR" ]] || [[ -n "$GENE_MATRIX" ]]; then
    mods="${mods},transcriptome"
  fi
  # Metabolome: either mzML raw dir or a CSV table
  if [[ -n "$RAW_DIR" ]] || [[ -n "$METAB_INPUT" ]]; then
    mods="${mods},metabolome"
  fi
  # Spatial transcriptomics
  if [[ -n "${SPATIAL_INPUT:-}" ]]; then
    mods="${mods},spatial-trans"
  fi
  # Epitranscriptomics
  if [[ -n "${EPITRANS_INPUT:-}" ]]; then
    mods="${mods},epitrans"
  fi
  if [[ -n "${SPECIES_CONFIG:-}" ]]; then
    mods="${mods},comparative-trans"
    mods="${mods},comparative-metab"
  fi
  # Integration: needs at least one omics source
  if [[ -n "$mods" ]]; then
    mods="${mods},integration"
  fi
  # Strip leading comma
  MODULES="${mods#,}"
  [[ -n "$MODULES" ]] || log_error "No inputs provided. Use --help for usage."
}

# ─────────────────────────────────────────────────────────────────────────────
# DETECT METABOLOME INPUT TYPE
# Returns: METAB_FORMAT  (MZML | MSDIAL | MATRIX)
#          METAB_MATRIX_CSV  (path to ready-to-use feature × sample matrix)
#          SANKEY_FILE  (populated if not already set and InChIKeys were found)
# ─────────────────────────────────────────────────────────────────────────────
detect_metabolome() {
  log_step "[METABOLOME] Detecting input format"

  # ── Priority 1: raw mzML / wiff directory ──────────────────────────────────
  if [[ -n "$RAW_DIR" ]] && [[ -d "$RAW_DIR" ]]; then
    local n_raw
    n_raw=$(find "$RAW_DIR" -maxdepth 1 \
              \( -iname "pos-*.mzML" -o -iname "neg-*.mzML" \
                -o -iname "pos-*.wiff" -o -iname "neg-*.wiff" \
                -o -iname "pos-*.wiff2" -o -iname "neg-*.wiff2" \) \
              2>/dev/null | wc -l)
    if [[ "$n_raw" -gt 0 ]]; then
      log_info "Raw LC-MS files: $n_raw files in $RAW_DIR"
      if [[ "$METAB_ENGINE" == "auto" ]] || [[ "$METAB_ENGINE" == "mzml" ]]; then
        METAB_FORMAT="MZML"
        return 0
      fi
    fi
  fi

  # ── Priority 2: CSV table (MS-DIAL export or pre-made matrix) ─────────────
  if [[ -n "$METAB_INPUT" ]] && [[ -f "$METAB_INPUT" ]]; then
    mkdir -p "$METAB_OUT_DIR"
    local detect_out
    detect_out="$METAB_OUT_DIR/meta-matrix-standardised.csv"
    local sankey_tmp="$METAB_OUT_DIR/sankey_inchikeys_auto.txt"
    local detect_log="$METAB_OUT_DIR/detect.log"

    log_info "Running format detection on $METAB_INPUT …"
    # Run once; capture all output, then parse the FORMAT: line from it.
    Rscript --no-save "$SCRIPTS_DIR/detect_metabolome_input.R" \
          "$METAB_INPUT" "$detect_out" "$sankey_tmp" > "$detect_log" 2>&1 || \
          log_error "Metabolome format detection failed. See $detect_log"
    grep -v "^FORMAT:" "$detect_log" || true   # show progress lines
    local fmt
    fmt=$(grep "^FORMAT:" "$detect_log" | head -1 | cut -d: -f2 | tr -d '[:space:]')

    [[ -f "$detect_out" ]] || log_error "Detection did not produce $detect_out. See $detect_log"

    METAB_FORMAT="${fmt:-MATRIX}"
    METAB_MATRIX_CSV="$detect_out"
    log_info "Metabolome format detected: $METAB_FORMAT → $METAB_MATRIX_CSV"

    # Auto-populate SANKEY_FILE from InChIKey extraction if not already set
    if [[ -z "$SANKEY_FILE" ]] && [[ -s "$sankey_tmp" ]]; then
      SANKEY_FILE="$sankey_tmp"
      log_info "InChIKey list auto-extracted: $SANKEY_FILE"
    fi
    return 0
  fi

  log_error "No metabolome input found. Provide --raw-dir or --metab-input."
}

# ─────────────────────────────────────────────────────────────────────────────
# MODULE: TRANSCRIPTOME
# ─────────────────────────────────────────────────────────────────────────────
run_transcriptome() {
  log_step "[TRANSCRIPTOME] Launching transcriptome pipeline"
  mkdir -p "$TRANS_OUT_DIR"

  if [[ -n "$GENE_MATRIX" ]]; then
    log_info "Pre-computed gene matrix provided ($GENE_MATRIX) — copying to output."
    cp -f "$GENE_MATRIX" "$TRANS_OUT_DIR/gene-matrix.csv"
    log_info "Transcriptome upstream steps skipped."
    return 0
  fi

  [[ -n "$RNA_SEQ_DIR" ]] || log_error "Transcriptome module: --rna-seq-dir or --gene-matrix required."

  local engine="$ENGINE_DIR/transcriptome_pipeline.sh"
  [[ -f "$engine" ]] || log_error "Transcriptome engine not found: $engine"

  # Resolve RNA_SEQ_DIR and REF_DIR to absolute paths so the engine can run
  # from a different working directory.
  local abs_rna abs_ref abs_out
  abs_rna=$(realpath "$RNA_SEQ_DIR")
  abs_out=$(realpath "$TRANS_OUT_DIR")

  local cmd_args=()
  [[ -n "$TRANSCRIPTOME_STEPS" ]] && read -ra cmd_args <<< "$TRANSCRIPTOME_STEPS"
  cmd_args+=("--palette" "$COLOR_PALETTE")

  # The transcriptome engine reads RNA_SEQ_DIR / REF_DIR / OUTPUT_DIR from env
  RNA_SEQ_DIR="$abs_rna" \
  OUTPUT_DIR="$abs_out" \
  THREADS="$THREADS" \
  PADJ_CUTOFF="$PADJ_CUTOFF" \
  LOG2FC_CUTOFF="$LOG2FC_CUTOFF" \
  FC_STRAND="${FC_STRAND:-2}" \
  COLOR_PALETTE="$COLOR_PALETTE" \
  REF_DIR="${abs_ref:-$REF_DIR}" \
    bash "$engine" "${cmd_args[@]}" \
    2>&1 | tee "$TRANS_OUT_DIR/transcriptome.log"

  # Locate the gene matrix produced by the engine
  local produced_matrix=""
  for candidate in \
      "$TRANS_OUT_DIR/genes.TMM.EXPR.matrix" \
      "$TRANS_OUT_DIR/genes.TPM.matrix" \
      "$TRANS_OUT_DIR/genes.counts.matrix"; do
    if [[ -f "$candidate" ]]; then
      produced_matrix="$candidate"
      break
    fi
  done

  if [[ -z "$produced_matrix" ]]; then
    # Engine places matrices alongside samples.txt at the root of OUTPUT_DIR
    produced_matrix=$(find "$TRANS_OUT_DIR" -maxdepth 2 \
      -name "*.TMM.EXPR.matrix" -o -name "*.TPM.matrix" 2>/dev/null | head -1)
  fi

  if [[ -n "$produced_matrix" ]]; then
    cp -f "$produced_matrix" "$TRANS_OUT_DIR/gene-matrix.csv"
    log_info "Gene matrix → $TRANS_OUT_DIR/gene-matrix.csv"
  else
    log_warn "Transcriptome engine did not produce a recognisable gene matrix. \
Check $TRANS_OUT_DIR/transcriptome.log. The integration step will fail unless \
you supply --gene-matrix manually."
  fi
}

# ─────────────────────────────────────────────────────────────────────────────
# Gene-family-aware transcriptome extension (v2.0)
# Runs AFTER the core transcriptome pipeline, adding systematic gene-family
# dissection: annotation, differential expression, heatmaps, trajectories
# ─────────────────────────────────────────────────────────────────────────────
run_transcriptome_family_aware() {
  log_step "[TRANSCRIPTOME · FAMILY-AWARE] Gene-family dissection mode"
  local gf_dir="$TRANS_OUT_DIR/gene_families"
  mkdir -p "$gf_dir"

  local gene_mat="$TRANS_OUT_DIR/gene-matrix.csv"
  if [[ ! -f "$gene_mat" ]]; then
    log_warn "Gene matrix not found at $gene_mat — skipping family-aware analysis."
    return 0
  fi

  local gff_file prot_faa
  gff_file=$(find "${REF_DIR:-.}" -maxdepth 2 \( -name "*.gff3" -o -name "*.gtf" \) 2>/dev/null | head -1)
  if [[ -z "$gff_file" ]]; then
    gff_file="${REF_DIR:-}"
    log_warn "No GFF/GTF annotation found — family annotation may be limited."
  fi
  prot_faa=$(find "${REF_DIR:-.}" -maxdepth 2 \( -name "*.faa" -o -name "*.fasta" \) 2>/dev/null | head -1)

  # ── Resolve the harness paths the gene_families engines read from the
  # ── environment (they do NOT accept positional arguments).
  local annot_dir samples_csv de_dir
  if [[ -f "$gff_file" ]]; then annot_dir="$(dirname "$gff_file")"; else annot_dir="${REF_DIR:-}"; fi
  [[ -d "$annot_dir" ]] || annot_dir="${REF_DIR:-}"
  samples_csv="$TRANS_OUT_DIR/samples.txt"
  [[ -f "$samples_csv" ]] || samples_csv=$(find "$TRANS_OUT_DIR" -maxdepth 2 -name "samples.txt" 2>/dev/null | head -1)
  de_dir="$TRANS_OUT_DIR/DE_results"
  [[ -d "$de_dir" ]] || de_dir="$TRANS_OUT_DIR/output/DE_results"
  log_info "[GF] env: MATRIX_CSV=$gene_mat ANNOT_DIR=${annot_dir:-<none>} DE_DIR=${de_dir:-<none>} SAMPLES_CSV=${samples_csv:-<none>} PROT_FASTA=${prot_faa:-<none>}"

  # 1) Gene-family annotation scan
  log_info "[GF-1] Systematic gene-family annotation scan ($GENE_FAMILIES)"
  MATRIX_CSV="$gene_mat" ANNOT_DIR="$annot_dir" SAMPLES_CSV="$samples_csv" \
  OUTPUT_DIR="$gf_dir" GENE_FAMILIES="$GENE_FAMILIES" PROT_FASTA="${prot_faa:-}" \
    Rscript --no-save "$ENGINE_DIR/gene_families/gene_family_annotation.R" \
    "$gene_mat" "${gff_file:-}" "$gf_dir" "$GENE_FAMILIES" \
    2>&1 | tee "$gf_dir/family_annotation.log" || \
    log_warn "Gene-family annotation had issues — see $gf_dir/family_annotation.log"

  # 2) Per-family differential expression
  log_info "[GF-2] Per-family differential expression analysis"
  MATRIX_CSV="$gene_mat" DE_DIR="$de_dir" ANNOT_DIR="$annot_dir" \
  SAMPLES_CSV="$samples_csv" OUTPUT_DIR="$gf_dir" \
  PADJ_CUTOFF="${PADJ_CUTOFF:-0.05}" LOG2FC_CUTOFF="${LOG2FC_CUTOFF:-1.0}" \
    Rscript --no-save "$ENGINE_DIR/gene_families/family_de_analysis.R" \
    "$gene_mat" "$gf_dir" "${PADJ_CUTOFF:-0.05}" "${LOG2FC_CUTOFF:-1.0}" \
    2>&1 | tee "$gf_dir/family_de.log" || \
    log_warn "Family DE had issues — see $gf_dir/family_de.log"

  # 3) Gene-family coordinated heatmaps
  log_info "[GF-3] Gene-family coordinated expression heatmaps"
  MATRIX_CSV="$gene_mat" SAMPLES_CSV="$samples_csv" OUTPUT_DIR="$gf_dir" \
  COLOR_PALETTE="$COLOR_PALETTE" \
    Rscript --no-save "$ENGINE_DIR/gene_families/stage_heatmaps.R" \
    "$gene_mat" "$gf_dir" "$COLOR_PALETTE" \
    2>&1 | tee "$gf_dir/family_heatmaps.log" || \
    log_warn "Family heatmaps had issues — see $gf_dir/family_heatmaps.log"

  # 4) Developmental trajectory clustering (Mfuzz/STEM)
  log_info "[GF-4] Developmental trajectory clustering"
  if command -v Rscript &>/dev/null; then
    MATRIX_CSV="$gene_mat" SAMPLES_CSV="$samples_csv" DE_DIR="$de_dir" \
    OUTPUT_DIR="$gf_dir" DEVEL_STAGES="${DEVEL_STAGES:-}" \
    PADJ_CUTOFF="${PADJ_CUTOFF:-0.05}" \
      Rscript --no-save "$ENGINE_DIR/gene_families/dev_trajectory_clustering.R" \
      "$gene_mat" "$gf_dir" "${DEVEL_STAGES:-}" \
      2>&1 | tee "$gf_dir/trajectory_clustering.log" || \
      log_warn "Trajectory clustering had issues"
  fi

  # 5) Sub-family classification (LuS-style for CYP450s, TFs, CAZymes)
  log_info "[GF-5] Sub-family classification (LuS-style)"
  if [[ -f "$ENGINE_DIR/gene_families/classify_gene_families.py" ]]; then
    python3 "$ENGINE_DIR/gene_families/classify_gene_families.py" \
      "$gene_mat" "$gf_dir" "$GENE_FAMILIES" \
      2>&1 | tee "$gf_dir/subfamily_classification.log" || \
      log_warn "Sub-family classification had issues"
  fi

  log_info "Gene-family dissection complete → $gf_dir"
}

# ─────────────────────────────────────────────────────────────────────────────
# MODULE: COMPARATIVE TRANSCRIPTOME  (multi-species mode)
# ─────────────────────────────────────────────────────────────────────────────
run_comparative_transcriptome() {
  log_step "[COMPARATIVE-TRANS] Multi-species transcriptome analysis"
  mkdir -p "$TRANS_OUT_DIR/comparative"

  if [[ "$COMPARATIVE_MODE" == "single" ]]; then
    log_info "Comparative mode=single — running family-aware developmental transcriptome"
    run_transcriptome_family_aware
    return 0
  fi

  # Multi-species mode
  local spec_config="${SPECIES_CONFIG:-}"
  if [[ -z "$spec_config" || ! -f "$spec_config" ]]; then
    log_warn "No --species-config provided. Multi-species mode requires a species config table."
    log_warn "Falling back to single-species family-aware mode."
    run_transcriptome_family_aware
    return 0
  fi

  log_info "Multi-species config: $spec_config"

  # Build one staging dir per file type; each species gets a single stem
  # (species_id) shared by its .faa/.fna/.gff3, which the engines rely on
  # to match proteomes with genomes and annotations.
  local stage="$TRANS_OUT_DIR/comparative/_staging"
  mkdir -p "$stage/proteomes" "$stage/genomes" "$stage/gff"
  python3 - "$spec_config" "$stage" <<'PY' || log_warn "Species staging had issues"
import csv, glob, os, sys

cfg, stage = sys.argv[1], sys.argv[2]
patterns = {
    "proteomes": (["*.faa", "*.pep"], ".faa"),
    "genomes": (["*.fna", "*.fa"], ".fna"),
    "gff": (["*.gff3", "*.gff"], ".gff3"),
}
for row in csv.DictReader(open(cfg)):
    sid = (row.get("species_id") or "").strip()
    raw = (row.get("raw_dir") or "").strip()
    if not sid or not raw or not os.path.isdir(raw):
        continue
    for kind, (pats, ext) in patterns.items():
        hits = []
        for pat in pats:
            hits.extend(sorted(glob.glob(os.path.join(raw, pat))))
        if not hits:
            continue
        dst = os.path.join(stage, kind, sid + ext)
        if not os.path.lexists(dst):
            os.symlink(os.path.abspath(hits[0]), dst)
        print("[stage] %-10s %s <- %s" % (kind, sid, hits[0]))
PY

  local comp_dir="$TRANS_OUT_DIR/comparative"
  local ortho_dir="$comp_dir/orthology"

  # 1) Orthology analysis (reciprocal best BLAST + MCL)
  log_info "[COMP-1] Orthologous gene identification"
  if [[ -f "$ENGINE_DIR/comparative_genomics/orthology_analysis.py" ]]; then
    python3 "$ENGINE_DIR/comparative_genomics/orthology_analysis.py" \
      --proteome_dir "$stage/proteomes" \
      --output_dir "$ortho_dir" \
      --method rbb --cpus "$THREADS" \
      2>&1 | tee "$comp_dir/orthology.log" || \
      log_warn "Orthology analysis had issues"
  fi

  # 2) Phylogenomic analysis
  log_info "[COMP-2] Phylogenomic tree construction"
  if [[ -f "$ENGINE_DIR/comparative_genomics/phylogenetics_analysis.py" ]]; then
    python3 "$ENGINE_DIR/comparative_genomics/phylogenetics_analysis.py" \
      --proteome_dir "$stage/proteomes" \
      --orthogroups_tsv "$ortho_dir/orthogroup_copy_number_matrix.tsv" \
      --single_copy_tsv "$ortho_dir/single_copy_orthologs.tsv" \
      --output_dir "$comp_dir/phylogeny" \
      --cpus "$THREADS" \
      2>&1 | tee "$comp_dir/phylogeny.log" || \
      log_warn "Phylogeny analysis had issues"
  fi

  # 3) Synteny & collinearity
  log_info "[COMP-3] Synteny and collinearity analysis"
  if [[ -f "$ENGINE_DIR/comparative_genomics/synteny_analysis.py" ]]; then
    local blocks_opt=()
    if [[ -n "${SYNTENY_BLOCKS:-}" && -f "${SYNTENY_BLOCKS:-}" ]]; then
      blocks_opt=(--blocks_tsv "$SYNTENY_BLOCKS")
      log_info "Using precomputed collinearity blocks: $SYNTENY_BLOCKS"
    else
      log_warn "No --synteny-blocks provided; de-novo collinearity detection is not implemented."
    fi
    python3 "$ENGINE_DIR/comparative_genomics/synteny_analysis.py" \
      --proteome_dir "$stage/proteomes" \
      --genome_dir "$stage/genomes" \
      --gff_dir "$stage/gff" \
      --orthogroups_tsv "$ortho_dir/orthogroup_copy_number_matrix.tsv" \
      "${blocks_opt[@]}" \
      --output_dir "$comp_dir/synteny" \
      --cpus "$THREADS" \
      2>&1 | tee "$comp_dir/synteny.log" || \
      log_warn "Synteny analysis had issues"
  fi

  # 4) Genome structural variation
  log_info "[COMP-4] Genome structural variation analysis"
  if [[ ! -f "$comp_dir/synteny/synteny_blocks.tsv" ]]; then
    log_warn "Skipping genome SV analysis: no synteny blocks table was produced."
  elif [[ -f "$ENGINE_DIR/comparative_genomics/genome_sv_analysis.py" ]]; then
    python3 "$ENGINE_DIR/comparative_genomics/genome_sv_analysis.py" \
      --genome_dir "$stage/genomes" \
      --gff_dir "$stage/gff" \
      --synteny_blocks "$comp_dir/synteny/synteny_blocks.tsv" \
      --output_dir "$comp_dir/genome_sv" \
      --cpus "$THREADS" \
      2>&1 | tee "$comp_dir/genome_sv.log" || \
      log_warn "Genome SV analysis had issues"
  fi

  # 5) Gene family deep dissection
  log_info "[COMP-5] Gene family deep dissection"
  if [[ -f "$ENGINE_DIR/comparative_genomics/gene_family_deep_analysis.py" ]]; then
    local fam_opt=()
    if [[ -n "${FAMILY_ASSIGNMENTS:-}" && -f "${FAMILY_ASSIGNMENTS:-}" ]]; then
      fam_opt=(--family_assignments "$FAMILY_ASSIGNMENTS")
      log_info "Using gene family assignments: $FAMILY_ASSIGNMENTS"
    else
      log_warn "No --family-assignments provided; run classify_gene_families.py first."
    fi
    python3 "$ENGINE_DIR/comparative_genomics/gene_family_deep_analysis.py" \
      --proteome_dir "$stage/proteomes" \
      --genome_dir "$stage/genomes" \
      --gff_dir "$stage/gff" \
      "${fam_opt[@]}" \
      --output_dir "$comp_dir/gene_family" \
      --cpus "$THREADS" \
      2>&1 | tee "$comp_dir/gene_family.log" || \
      log_warn "Gene family deep analysis had issues"
  fi

  log_info "Comparative transcriptomics complete → $comp_dir"
}

# ─────────────────────────────────────────────────────────────────────────────
# MODULE: COMPARATIVE METABOLOME  (multi-species)
# ─────────────────────────────────────────────────────────────────────────────
run_comparative_metabolome() {
  log_step "[COMPARATIVE-METAB] Multi-species metabolome analysis"
  mkdir -p "$METAB_OUT_DIR/comparative"

  if [[ "$COMPARATIVE_MODE" == "single" ]]; then
    log_info "Comparative mode=single — standard developmental metabolome covers this."
    return 0
  fi

  local spec_config="${SPECIES_CONFIG:-}"
  if [[ -z "$spec_config" ]] || [[ ! -f "$spec_config" ]]; then
    log_warn "No valid --species-config provided. Multi-species comparison needs a config CSV."
    log_warn "Format: species_id,raw_dir,label"
    return 0
  fi

  local engine="$ENGINE_DIR/comparative_metabolome_pipeline.py"
  if [[ ! -f "$engine" ]]; then
    log_warn "Comparative metabolome engine not found: $engine"
    return 0
  fi

  log_info "Running comparative metabolome pipeline (14 steps)..."
  SPECIES_CONFIG="$spec_config" \
  COMPARATIVE_MODE="$COMPARATIVE_MODE" \
  OUTPUT_DIR="$METAB_OUT_DIR/comparative" \
  FEATURE_MERGE_MODE="${FEATURE_MERGE_MODE:-union}" \
  REFERENCE_SPECIES="${REFERENCE_SPECIES:-}" \
  BATCH_CORRECTION="${BATCH_CORRECTION:-combat}" \
  MASS_ERROR_PPM="${MASS_ERROR_PPM:-10}" \
  RT_TOLERANCE="${RT_TOLERANCE:-0.3}" \
  COLOR_PALETTE="$COLOR_PALETTE" \
    python3 "$engine" \
    2>&1 | tee "$METAB_OUT_DIR/comparative/comparative_metabolome.log"

  log_info "Comparative metabolome complete → $METAB_OUT_DIR/comparative"
}

# ─────────────────────────────────────────────────────────────────────────────
# MODULE: COMPARATIVE INTEGRATION  (multi-species transcriptome × metabolome)
# ─────────────────────────────────────────────────────────────────────────────
run_comparative_integration() {
  log_step "[COMPARATIVE-INTEG] Multi-species transcriptome-metabolome integration"
  mkdir -p "$INTEG_OUT_DIR/comparative"

  if [[ "$COMPARATIVE_MODE" == "single" ]]; then
    log_info "Comparative mode=single — standard O2PLS+WGCNA integration covers this."
    return 0
  fi

  local spec_config="${SPECIES_CONFIG:-}"
  local species_tree="${SPECIES_TREE:-}"

  local engine="$ENGINE_DIR/comparative_integration.R"
  if [[ ! -f "$engine" ]]; then
    log_warn "Comparative integration engine not found: $engine"
    return 0
  fi

  # Locate per-species matrices
  local gene_csv="${GENE_MATRIX:-}"
  local metab_csv="${METAB_MATRIX_CSV:-}"
  # For multi-species, matrices come from harmonised per-species outputs
  if [[ -z "$gene_csv" ]] && [[ -f "$INTEG_OUT_DIR/harmonised/gene-matrix.csv" ]]; then
    gene_csv="$INTEG_OUT_DIR/harmonised/gene-matrix.csv"
  fi
  if [[ -z "$metab_csv" ]] && [[ -f "$INTEG_OUT_DIR/harmonised/meta-matrix.csv" ]]; then
    metab_csv="$INTEG_OUT_DIR/harmonised/meta-matrix.csv"
  fi

  log_info "Running comparative integration (6 steps: O2PLS loadings, 9-quadrant, WGCNA preservation, conserved pairs, phylo signal)..."
  Rscript --no-save "$engine" \
    "$INTEG_OUT_DIR/comparative" \
    "${gene_csv:-}" \
    "${metab_csv:-}" \
    "${species_tree:-}" \
    "$INTEG_OUT_DIR/comparative/results" \
    2>&1 | tee "$INTEG_OUT_DIR/comparative/comparative_integration.log"

  log_info "Comparative integration complete → $INTEG_OUT_DIR/comparative"
}

# ─────────────────────────────────────────────────────────────────────────────

# ─────────────────────────────────────────────────────────────────────────────
# MODULE: SPATIAL TRANSCRIPTOMICS
# ─────────────────────────────────────────────────────────────────────────────
run_spatial_transcriptome() {
  log_step "[SPATIAL-TRANS] Spatial Transcriptomics Analysis"
  mkdir -p "$SPATIAL_OUT_DIR"

  [[ -n "$SPATIAL_INPUT" ]] || log_error "Spatial transcriptome module: --spatial-input required."

  local engine="$ENGINE_DIR/spatial_transcriptome_pipeline.R"
  [[ -f "$engine" ]] || log_error "Spatial transcriptome engine not found: $engine"

  log_info "Technology: $SPATIAL_TECHNOLOGY | Resolution: $SPATIAL_RESOLUTION"

  SPATIAL_INPUT="$(realpath "$SPATIAL_INPUT")" \
    Rscript --no-save "$engine" \
      --input "$SPATIAL_INPUT" \
      --output "$SPATIAL_OUT_DIR" \
      --palette "$COLOR_PALETTE" \
      --technology "$SPATIAL_TECHNOLOGY" \
      --resolution "$SPATIAL_RESOLUTION" \
      --threads "$THREADS" \
      2>&1 | tee "$SPATIAL_OUT_DIR/spatial_transcriptome.log"

  log_info "Spatial transcriptomics complete → $SPATIAL_OUT_DIR"
}

# ─────────────────────────────────────────────────────────────────────────────
# MODULE: EPITRANSCRIPTOMICS
# ─────────────────────────────────────────────────────────────────────────────
run_epitrans() {
  log_step "[EPITRANS] Epitranscriptomics Analysis (${EPITRANS_MODIFICATION})"
  mkdir -p "$EPITRANS_OUT_DIR"

  [[ -n "$EPITRANS_INPUT" ]] || log_error "Epitranscriptomics module: --epitrans-input required."

  local engine="$ENGINE_DIR/epitrans_pipeline.R"
  [[ -f "$engine" ]] || log_error "Epitranscriptomics engine not found: $engine"

  log_info "Modification: $EPITRANS_MODIFICATION | Peak FDR: $EPITRANS_PEAK_FDR"

  EPITRANS_INPUT="$(realpath "$EPITRANS_INPUT")" \
    Rscript --no-save "$engine" \
      --input "$EPITRANS_INPUT" \
      --output "$EPITRANS_OUT_DIR" \
      --genome "${REF_DIR:-}" \
      --gtf "${GTF_FILE:-}" \
      --modification "$EPITRANS_MODIFICATION" \
      --palette "$COLOR_PALETTE" \
      --peak-fdr "$EPITRANS_PEAK_FDR" \
      --threads "$THREADS" \
      2>&1 | tee "$EPITRANS_OUT_DIR/epitrans.log"

  log_info "Epitranscriptomics analysis complete → $EPITRANS_OUT_DIR"
}


# ─────────────────────────────────────────────────────────────────────────────
# MODULE: PROTEOMICS
# ─────────────────────────────────────────────────────────────────────────────
run_proteome() {
  log_step "[PROTEOME] Proteomics Analysis"
  mkdir -p "$PROTEOME_OUT_DIR"

  [[ -n "$PROTEOME_INPUT" ]] || log_error "Proteome module: --proteome-input required."

  local engine="$ENGINE_DIR/proteome_pipeline.R"
  [[ -f "$engine" ]] || log_error "Proteome engine not found: $engine"

  log_info "Input: $PROTEOME_INPUT | Species: $PROTEOME_SPECIES"

  PROTEOME_INPUT="$(realpath "$PROTEOME_INPUT")" \
    Rscript --no-save "$engine" \
      --input "$PROTEOME_INPUT" \
      --output "$PROTEOME_OUT_DIR" \
      --design "${PROTEOME_DESIGN:-}" \
      --species "$PROTEOME_SPECIES" \
      --palette "$COLOR_PALETTE" \
      --ptm "$PROTEOME_PTM" \
      --annotation "${PROTEOME_ANNOTATION:-}" \
      --domains "${PROTEOME_DOMAINS:-}" \
      --localization "${PROTEOME_LOCALIZATION:-}" \
      --ppi "${PROTEOME_PPI:-}" \
      --ptm-file "${PROTEOME_PTM_FILE:-}" \
      --padj "$PADJ_CUTOFF" \
      --log2fc "$LOG2FC_CUTOFF" \
      --threads "$THREADS" \
      2>&1 | tee "$PROTEOME_OUT_DIR/proteome.log"

  log_info "Proteomics analysis complete → $PROTEOME_OUT_DIR"
}

# ─────────────────────────────────────────────────────────────────────────────
# MODULE: 3D MULTI-OMICS INTEGRATION
# ─────────────────────────────────────────────────────────────────────────────
run_integration_3d() {
  log_step "[INTEGRATION-3D] 3D Multi-Omics Integration (Transcriptome × Metabolome × Proteome)"
  mkdir -p "$INTEG3D_OUT_DIR"

  local engine="$ENGINE_DIR/integration_3d.R"
  [[ -f "$engine" ]] || log_error "3D integration engine not found: $engine"

  # Locate matrices: use dedicated inputs or fall back to pipeline outputs
  local gene_mat="${INTEG3D_GENE:-}"
  local metab_mat="${INTEG3D_METAB:-}"
  local protein_mat="${INTEG3D_PROTEIN:-}"
  [[ -z "$gene_mat" && -f "$TRANS_OUT_DIR/gene-matrix.csv" ]] && gene_mat="$TRANS_OUT_DIR/gene-matrix.csv"
  [[ -z "$metab_mat" && -n "$METAB_MATRIX_CSV" && -f "$METAB_MATRIX_CSV" ]] && metab_mat="$METAB_MATRIX_CSV"
  [[ -z "$protein_mat" && -f "$PROTEOME_OUT_DIR/tables/protein_matrix_normalized.csv" ]] && protein_mat="$PROTEOME_OUT_DIR/tables/protein_matrix_normalized.csv"

  [[ -n "$gene_mat" ]] || log_warn "No gene matrix found for 3D integration"
  [[ -n "$metab_mat" ]] || log_warn "No metabolite matrix found for 3D integration"
  [[ -n "$protein_mat" ]] || log_warn "No protein matrix found for 3D integration"

  log_info "Gene matrix : ${gene_mat:-N/A}"
  log_info "Metab matrix: ${metab_mat:-N/A}"
  log_info "Protein mat: ${protein_mat:-N/A}"
  log_info "Time points : ${INTEG3D_TIMEPOINTS:-auto-detect}"

  Rscript --no-save "$engine" \
    --gene-matrix "${gene_mat:-}" \
    --metab-matrix "${metab_mat:-}" \
    --protein-matrix "${protein_mat:-}" \
    --time-points "$INTEG3D_TIMEPOINTS" \
    --output "$INTEG3D_OUT_DIR" \
    --palette "$COLOR_PALETTE" \
    --cor-threshold "$INTEG3D_COR_THRESH" \
    --padj "$PADJ_CUTOFF" \
    --threads "$THREADS" \
    2>&1 | tee "$INTEG3D_OUT_DIR/integration_3d.log"

  log_info "3D integration complete → $INTEG3D_OUT_DIR"
}

# ─────────────────────────────────────────────────────────────────────────────
# MODULE: COMPARATIVE MULTI-OMICS ASSOCIATION
# ─────────────────────────────────────────────────────────────────────────────
run_comparative_association() {
  log_step "[COMPARATIVE-ASSOC] Comparative Multi-Omics Association (mode: ${COMPARATIVE_ASSOC_MODE})"
  mkdir -p "$COMPARATIVE_ASSOC_OUT_DIR"

  local engine="$ENGINE_DIR/comparative_association.R"
  [[ -f "$engine" ]] || log_error "Comparative association engine not found: $engine"

  if [[ "$COMPARATIVE_ASSOC_MODE" == "cross-condition" ]]; then
    log_info "Mode: cross-condition | Config: ${CONDITION_CONFIG:-auto-generated}"
  else
    log_info "Mode: cross-species | Config: ${SPECIES_CONFIG:-auto-generated}"
  fi

  Rscript --no-save "$engine" \
    --mode "$COMPARATIVE_ASSOC_MODE" \
    --species-config "${SPECIES_CONFIG:-}" \
    --species-tree "${SPECIES_TREE:-}" \
    --condition-config "${CONDITION_CONFIG:-}" \
    --gene-dir "${COMPARATIVE_ASSOC_GENE:-}" \
    --metab-dir "${COMPARATIVE_ASSOC_METAB:-}" \
    --protein-dir "${COMPARATIVE_ASSOC_PROTEIN:-}" \
    --orthogroups "${COMPARATIVE_ASSOC_ORTHO:-}" \
    --pathway-annotation "${PATHWAY_ANNOT:-}" \
    --output "$COMPARATIVE_ASSOC_OUT_DIR" \
    --palette "$COLOR_PALETTE" \
    --threads "$THREADS" \
    2>&1 | tee "$COMPARATIVE_ASSOC_OUT_DIR/comparative_association.log"

  log_info "Comparative association complete → $COMPARATIVE_ASSOC_OUT_DIR"
}

# MODULE: METABOLOME
# ─────────────────────────────────────────────────────────────────────────────
run_metabolome() {
  log_step "[METABOLOME] Launching metabolome pipeline (format: $METAB_FORMAT)"
  mkdir -p "$METAB_OUT_DIR"

  # ── mzML / wiff path ──────────────────────────────────────────────────────
  if [[ "$METAB_FORMAT" == "MZML" ]]; then
    local engine="$ENGINE_DIR/metabolome_mzml_pipeline.sh"
    [[ -f "$engine" ]] || log_error "mzML engine not found: $engine"

    # Build feature-detector flag
    local fd_flag="auto"
    [[ "$METAB_ENGINE" == "mzml" ]] && fd_flag="pyopenms"

    RAW_DIR="$(realpath "$RAW_DIR")" \
    BASE_OUTPUT_DIR="$METAB_OUT_DIR/metab_results" \
    BASE_MZML_DIR="$METAB_OUT_DIR/mzml" \
    BASE_LOG_DIR="$METAB_OUT_DIR/metab_logs" \
    BASE_TEMP_DIR="$METAB_OUT_DIR/metab_tmp" \
    THREADS="$THREADS" \
    PADJ_CUTOFF="$PADJ_CUTOFF" \
    LOG2FC_CUTOFF="$LOG2FC_CUTOFF" \
    DEBUG_MODE="1" \
      bash "$engine" --feature-detector "$fd_flag" \
      2>&1 | tee "$METAB_OUT_DIR/metabolome.log"

    # Harvest the log2-PQN normalised matrix from *both* ion modes and merge
    log_info "Harvesting normalised metabolome matrix …"
    _harvest_mzml_matrix
    return 0
  fi

  # ── Pre-made matrix / MS-DIAL export path ─────────────────────────────────
  # METAB_MATRIX_CSV was already set by detect_metabolome().
  # Select the analysis engine based on --metab-engine or AUTO:
  #   matrix-extended  → metabolome_matrix_extended.sh  (more models, interactive Sankey)
  #   matrix-standard  → metabolome_matrix_standard.R   (stable, API-backed KEGG)
  local chosen_engine="$METAB_ENGINE"
  if [[ "$chosen_engine" == "auto" ]] || [[ "$chosen_engine" == "mzml" ]]; then
    # "matrix-standard" has API-backed KEGG and is the feature-complete reference;
    # "matrix-extended" adds LASSO, XGBoost, interactive Sankey.
    # Default: matrix-standard (compatible, minimal deps).
    chosen_engine="matrix-standard"
  fi

  local sankey_arg="${SANKEY_FILE:-}"
  local out_dir="$METAB_OUT_DIR/stats_results"
  mkdir -p "$out_dir"

  if [[ "$chosen_engine" == "matrix-extended" ]]; then
    local engine="$ENGINE_DIR/metabolome_matrix_extended.sh"
    [[ -f "$engine" ]] || log_error "matrix-extended engine not found: $engine"
    bash "$engine" "$METAB_MATRIX_CSV" 2>&1 | tee "$METAB_OUT_DIR/metabolome.log"
  else
    local engine="$ENGINE_DIR/metabolome_matrix_standard.R"
    [[ -f "$engine" ]] || log_error "matrix-standard engine not found: $engine"
    Rscript --no-save "$engine" \
      "$METAB_MATRIX_CSV" "$out_dir" "${sankey_arg:-}" \
      2>&1 | tee "$METAB_OUT_DIR/metabolome.log"
  fi

  # Standardised matrix is already at METAB_MATRIX_CSV from detect step.
  log_info "Metabolome analysis complete → $out_dir"
}

# Merge metabolome matrices from both ion modes (pos + neg) into one CSV
# suitable for the integration engine (rows = metabolites, cols = samples).
_harvest_mzml_matrix() {
  local merge_script
  merge_script=$(cat <<'PYEOF'
import sys, os, glob, pandas as pd

metab_out = sys.argv[1]
out_csv   = sys.argv[2]

dfs = []
for mode in ("pos", "neg"):
    pat = os.path.join(metab_out, "metab_results", mode,
                       "normalised", "feature_table_log2_PQN.csv")
    files = glob.glob(pat)
    if not files:
        print(f"  [harvest] No log2_PQN table for {mode} mode – skipping.", flush=True)
        continue
    df = pd.read_csv(files[0])
    # First column is feature_id; rename to distinguish modes
    df.iloc[:, 0] = f"{mode}_" + df.iloc[:, 0].astype(str)
    dfs.append(df)

if not dfs:
    print("ERROR: no normalised metabolome tables found.", file=sys.stderr)
    sys.exit(1)

if len(dfs) == 1:
    merged = dfs[0]
else:
    # Align on sample columns that appear in BOTH modes
    s1 = set(dfs[0].columns[1:])
    s2 = set(dfs[1].columns[1:])
    common_s = sorted(s1 & s2)
    if not common_s:
        # Fall back: concatenate all samples
        merged = pd.concat([d.set_index(d.columns[0]) for d in dfs], axis=0,
                           sort=False).reset_index()
        merged.columns = ["feature_id"] + list(merged.columns[1:])
    else:
        parts = [d.set_index(d.columns[0])[common_s] for d in dfs]
        merged = pd.concat(parts, axis=0).reset_index()
        merged.columns = ["feature_id"] + common_s

merged.to_csv(out_csv, index=False)
print(f"  [harvest] Merged matrix: {len(merged)} features × {len(merged.columns)-1} samples → {out_csv}", flush=True)
PYEOF
)
  python3 <(echo "$merge_script") \
    "$METAB_OUT_DIR" \
    "$METAB_OUT_DIR/meta-matrix-mzml-merged.csv" \
    2>&1 | tee -a "$METAB_OUT_DIR/metabolome.log"

  if [[ -f "$METAB_OUT_DIR/meta-matrix-mzml-merged.csv" ]]; then
    METAB_MATRIX_CSV="$METAB_OUT_DIR/meta-matrix-mzml-merged.csv"
    log_info "Harvested metabolome matrix: $METAB_MATRIX_CSV"
  else
    log_warn "Matrix harvest failed – integration step may not find metabolome data."
  fi
}

# ─────────────────────────────────────────────────────────────────────────────
# MODULE: INTEGRATION
# ─────────────────────────────────────────────────────────────────────────────
run_integration() {
  log_step "[INTEGRATION] Launching O2PLS · Correlation · Nine-Quadrant · WGCNA"
  mkdir -p "$INTEG_OUT_DIR"

  # Locate gene matrix
  local gene_csv=""
  if [[ -n "$GENE_MATRIX" ]] && [[ -f "$GENE_MATRIX" ]]; then
    gene_csv="$GENE_MATRIX"
  elif [[ -f "$TRANS_OUT_DIR/gene-matrix.csv" ]]; then
    gene_csv="$TRANS_OUT_DIR/gene-matrix.csv"
  fi

  # Locate metabolome matrix
  local metab_csv=""
  [[ -n "$METAB_MATRIX_CSV" ]] && [[ -f "$METAB_MATRIX_CSV" ]] && metab_csv="$METAB_MATRIX_CSV"

  if [[ -z "$gene_csv" ]]; then
    log_error "Integration: no gene matrix found. Run transcriptome module first or supply --gene-matrix."
  fi
  if [[ -z "$metab_csv" ]]; then
    log_error "Integration: no metabolome matrix found. Run metabolome module first or supply --metab-input."
  fi

  log_info "Gene matrix : $gene_csv"
  log_info "Metab matrix: $metab_csv"

  # Harmonise sample names and intersect
  local harm_dir="$INTEG_OUT_DIR/harmonised"
  Rscript --no-save "$SCRIPTS_DIR/harmonize_for_integration.R" \
    "$gene_csv" "$metab_csv" "$harm_dir" "${NQ_REF:-}" "${NQ_TREAT:-}" \
    2>&1 | tee "$INTEG_OUT_DIR/harmonize.log"

  if [[ ! -f "$harm_dir/gene-matrix.csv" ]] || [[ ! -f "$harm_dir/meta-matrix.csv" ]]; then
    log_error "Harmonization failed. See $INTEG_OUT_DIR/harmonize.log for details."
  fi

  local results_dir="$INTEG_OUT_DIR/association_results"
  mkdir -p "$results_dir"

  INTEGRATION_GENE_CSV="$harm_dir/gene-matrix.csv" \
  INTEGRATION_META_CSV="$harm_dir/meta-matrix.csv" \
  INTEGRATION_RESULTS_DIR="$results_dir" \
  INTEGRATION_NQ_REF="${NQ_REF:-}" \
  INTEGRATION_NQ_TREAT="${NQ_TREAT:-}" \
    Rscript --no-save "$ENGINE_DIR/integration_association.R" \
    2>&1 | tee "$INTEG_OUT_DIR/integration.log"

  log_info "Integration results → $results_dir"
}

# ─────────────────────────────────────────────────────────────────────────────
# MAIN
# ─────────────────────────────────────────────────────────────────────────────
main() {
  parse_args "$@"

  # Load optional config file (KEY=VALUE pairs)
  if [[ -f "$CONFIG_FILE" ]]; then
    log_info "Sourcing config: $CONFIG_FILE"
    # shellcheck disable=SC1090
    source "$CONFIG_FILE"
  fi

  if [[ "$MODULES" == "auto" ]]; then
    auto_detect_modules
  fi

  # Output directories
  TRANS_OUT_DIR="$OUTPUT_ROOT/transcriptome"
  METAB_OUT_DIR="$OUTPUT_ROOT/metabolome"
  INTEG_OUT_DIR="$OUTPUT_ROOT/integration"
  SPATIAL_OUT_DIR="$OUTPUT_ROOT/spatial_transcriptome"
  EPITRANS_OUT_DIR="$OUTPUT_ROOT/epitranscriptomics"
  PROTEOME_OUT_DIR="$OUTPUT_ROOT/proteomics"
  INTEG3D_OUT_DIR="$OUTPUT_ROOT/integration_3d"
  COMPARATIVE_ASSOC_OUT_DIR="$OUTPUT_ROOT/comparative_association"
  mkdir -p "$OUTPUT_ROOT"

  # Banner
  cat <<BANNER

  ╔══════════════════════════════════════════════════════════════════════════╗
  ║   UNIFIED FUNGAL MULTI-OMICS WORKFLOW                                  ║
  ║   Transcriptome · Metabolome · Proteome · Integration · 3D · Comp-Assoc    ║
  ╚══════════════════════════════════════════════════════════════════════════╝

  Modules     : $MODULES
  Trans mode  : $TRANSCRIPTOME_MODE
  Comp mode   : $COMPARATIVE_MODE
  Gene families: $GENE_FAMILIES
  Output root : $OUTPUT_ROOT
  Threads     : $THREADS
  Palette     : $COLOR_PALETTE

BANNER

  check_prereqs

  # Validate flags early for integration-only runs
  local run_trans=0 run_metab=0 run_integ=0
  local run_comp_trans=0 run_comp_metab=0 run_comp_integ=0
  local run_spatial=0 run_epitrans=0
  local run_proteome=0 run_integ3d=0 run_comp_assoc=0
  IFS=',' read -ra _mods <<< "$MODULES"
  for m in "${_mods[@]}"; do
    case "${m// /}" in
      transcriptome)       run_trans=1 ;;
      metabolome)          run_metab=1 ;;
      integration)         run_integ=1 ;;
      comparative-trans)   run_comp_trans=1 ;;
      comparative-metab)   run_comp_metab=1 ;;
      comparative-integ)   run_comp_integ=1 ;;
      spatial-trans)       run_spatial=1 ;;
      epitrans)               run_epitrans=1 ;;
      proteome)               run_proteome=1 ;;
      integration-3d)         run_integ3d=1 ;;
      comparative-association) run_comp_assoc=1 ;;
      *) log_error "Unknown module: $m. Valid: transcriptome,metabolome,integration,comparative-trans,comparative-metab,comparative-integ,spatial-trans,epitrans,proteome,integration-3d,comparative-association" ;;
    esac
  done

  # ── DRY RUN: describe plan without executing ─────────────────────────────
  if [[ "$DRY_RUN" == "1" ]]; then
    log_info "[DRY RUN] Plan validated. The following modules would be executed:"
    [[ "$run_trans" -eq 1 ]]       && log_info "  • TRANSCRIPTOME (mode: $TRANSCRIPTOME_MODE)"
    [[ "$run_metab" -eq 1 ]]       && log_info "  • METABOLOME"
    [[ "$run_integ" -eq 1 ]]       && log_info "  • INTEGRATION"
    [[ "$run_comp_trans" -eq 1 ]]  && log_info "  • COMPARATIVE-TRANSCRIPTOME (mode: $COMPARATIVE_MODE)"
    [[ "$run_comp_metab" -eq 1 ]]  && log_info "  • COMPARATIVE-METABOLOME (mode: $COMPARATIVE_MODE)"
    [[ "$run_comp_integ" -eq 1 ]]  && log_info "  • COMPARATIVE-INTEGRATION"
    [[ "$run_spatial" -eq 1 ]]     && log_info "  • SPATIAL-TRANSCRIPTOMICS"
    [[ "$run_epitrans" -eq 1 ]]    && log_info "  • EPITRANSCRIPTOMICS ($EPITRANS_MODIFICATION)"
    [[ "$run_proteome" -eq 1 ]]     && log_info "  • PROTEOMICS (${PROTEOME_SPECIES:-fungus})"
    [[ "$run_integ3d" -eq 1 ]]      && log_info "  • 3D MULTI-OMICS INTEGRATION"
    [[ "$run_comp_assoc" -eq 1 ]]   && log_info "  • COMPARATIVE MULTI-OMICS ASSOCIATION"
    log_info "Gene families: $GENE_FAMILIES"
    log_info "Re-run without --dry-run to execute."
    exit 0
  fi

  METAB_FORMAT="" METAB_MATRIX_CSV=""

  # Detect metabolome input early (needed even if only integration is running,
  # since the user may have supplied --metab-input and skipped the metabolome module).
  if [[ "$run_metab" -eq 1 ]] || { [[ "$run_integ" -eq 1 ]] && [[ -n "$METAB_INPUT" ]]; }; then
    detect_metabolome
  fi

  # ── Execute modules ──────────────────────────────────────────────────────
  if [[ "$run_trans" -eq 1 ]]; then
    run_transcriptome
    # If family-aware mode, append gene-family dissection
    if [[ "$TRANSCRIPTOME_MODE" == "family-aware" ]]; then
      run_transcriptome_family_aware
    fi
  fi
  [[ "$run_metab" -eq 1 ]]       && run_metabolome
  [[ "$run_integ" -eq 1 ]]       && run_integration
  [[ "$run_comp_trans" -eq 1 ]]  && run_comparative_transcriptome
  [[ "$run_comp_metab" -eq 1 ]]  && run_comparative_metabolome
  [[ "$run_comp_integ" -eq 1 ]]  && run_comparative_integration
  [[ "$run_spatial" -eq 1 ]]      && run_spatial_transcriptome
  [[ "$run_epitrans" -eq 1 ]]     && run_epitrans
  [[ "$run_proteome" -eq 1 ]]      && run_proteome
  [[ "$run_integ3d" -eq 1 ]]       && run_integration_3d
  [[ "$run_comp_assoc" -eq 1 ]]    && run_comparative_association

  # ── Summary ─────────────────────────────────────────────────────────────
  cat <<DONE

  ════════════════════════════════════════════════════════════════
    WORKFLOW COMPLETE
    All results are in: $OUTPUT_ROOT
  ════════════════════════════════════════════════════════════════

DONE
  find "$OUTPUT_ROOT" -type f -name "*.pdf" | sort | while read -r f; do
    echo "  PDF  $f"
  done
  find "$OUTPUT_ROOT" -type f -name "*.csv" | sort | while read -r f; do
    echo "  CSV  $f"
  done
}

main "$@"

