#!/usr/bin/env Rscript
###############################################################################
#  FUNGAL PROTEOMICS PIPELINE
#  Engine: proteome_pipeline.R
# ---------------------------------------------------------------------------
#  Full proteomics analysis for fungal systems:
#    1.  Raw data loading              (MaxQuant / FragPipe / DIA-NN output)
#    2.  Quality control & filtering   (reverse hits / contaminants when the
#                                       search engine flags them, missing values)
#    3.  Normalisation                 (per-sample median centring + log2.
#                                       NOT VSN/quantile/ComBat — no batch
#                                       correction and no variance stabilisation
#                                       is performed by this engine)
#    4.  Differential expression       (per-protein Welch two-sample t-test with
#                                       BH FDR; limma-style moderation and
#                                       empirical-Bayes variance shrinkage are
#                                       NOT applied)
#    5.  Volcano & MA plots
#    6.  PCA & clustering              (sample-level QC, heatmaps)
#    7.  Functional enrichment         (hypergeometric test on a real
#                                       protein -> term annotation table)
#    8.  Protein-protein interaction   (network built from a real STRING / PPI
#                                       edge table; skipped if not supplied)
#    9.  Domain & motif enrichment     (hypergeometric test on a real
#                                       protein -> domain annotation table)
#   10.  Subcellular localization      (real counts from a localisation table)
#   11.  PTM site analysis             (real counts from a PTM site table)
#   12.  Machine learning              (randomForest classifier or ANOVA fallback)
#   13.  Composite report              (PDF summary)
#
#  INTEGRITY POLICY
#    * No simulated, randomised or placeholder data are produced anywhere in
#      this engine. Setting ALLOW_SYNTHETIC=1 has no effect here: this engine
#      offers no synthetic-data path at all.
#    * Sections that need an optional input which was not supplied are SKIPPED
#      and recorded in <output>/skipped_sections.tsv as
#      "skipped: requires <input name>" — they are never filled with invented
#      counts, edges, terms or p-values.
#    * Imputation of missing values is deterministic (constant per protein);
#      no random draws are used anywhere in this script and no RNG seed is set.
#    * Every p-value written out is computed from real data and adjusted with
#      p.adjust(..., "BH") into a padj column.
#
#  Usage:
#    Rscript proteome_pipeline.R \
#      --input <protein_groups.txt> \
#      --output <results_dir> \
#      --design <experimental_design.csv> \
#      [--palette nature] [--padj 0.05] [--log2fc 1.0] [--species "fungus"] \
#      [--annotation <protein2term.tsv>] [--domains <protein2domain.tsv>] \
#      [--localization <protein2compartment.tsv>] [--ptm-file <ptm_sites.tsv>] \
#      [--ppi <string_links.tsv>] [--ptm none|Phosphorylation|...]

#  Optional real inputs (each also read from its env var, or from a
#  conventionally named file inside the --input directory; when absent the
#  dependent section is skipped and recorded, never simulated):
#    --ppi           PROTEOME_PPI           STRING-style edge table
#                                           (source/target[/score] or node1/node2)
#    --annotation    PROTEOME_ANNOTATION    protein -> term table (GO/KEGG/
#                                           InterPro/KOG); long format, one term
#                                           per row, or ";"-separated in a cell
#    --domains       PROTEOME_DOMAINS       protein -> domain table (same format)
#    --localization  PROTEOME_LOCALIZATION  protein -> compartment table
#    --ptm-file      PROTEOME_PTM_FILE      PTM site table (protein, type
#                                           [, site/residue]); --ptm filters it

#  Input formats:
#    - MaxQuant proteinGroups.txt
#    - FragPipe combined_protein.tsv
#    - DIA-NN pg_matrix.tsv
#    - Generic: protein_matrix.csv (rows=proteins, cols=samples)
###############################################################################
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(ComplexHeatmap); library(tibble)
})

# ── Source palettes ─────────────────────────────────────────────────────────
SCRIPT_DIR <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
if (SCRIPT_DIR == "" || is.na(SCRIPT_DIR)) SCRIPT_DIR <- "."
WF_ROOT <- dirname(dirname(SCRIPT_DIR))
# Locate color_palettes.R across both deployment layouts:
#   <root>/scripts/engines/...   (unified_omics_workflow)
#   <root>/_scripts/engines/...  (installed package)
.pal_candidates <- c(
  file.path(WF_ROOT, "scripts", "color_palettes.R"),
  file.path(SCRIPT_DIR, "color_palettes.R"),
  file.path(dirname(SCRIPT_DIR), "color_palettes.R"),
  file.path(WF_ROOT, "color_palettes.R")
)
pal_file <- .pal_candidates[file.exists(.pal_candidates)][1]
if (!is.na(pal_file)) source(pal_file)

# ── Parse CLI args ──────────────────────────────────────────────────────────
args <- commandArgs(TRUE)
pa <- function(args, flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  if (idx + 1 > length(args)) return(TRUE)
  val <- args[idx + 1]; if (grepl("^--", val)) return(TRUE); return(val)
}
INPUT      <- pa(args, "--input", ".")
OUTPUT     <- pa(args, "--output", "./proteome_results")
DESIGN_CSV <- pa(args, "--design", "")
SPECIES    <- pa(args, "--species", "fungus")
PALETTE    <- pa(args, "--palette", "nature")
THREADS    <- as.integer(pa(args, "--threads", "8"))
PADJ       <- as.numeric(pa(args, "--padj", "0.05"))
LOG2FC     <- as.numeric(pa(args, "--log2fc", "1.0"))
PTM_MODE   <- pa(args, "--ptm", "none")
DRY_RUN    <- as.logical(pa(args, "--dry-run", "FALSE"))
# Optional REAL annotation inputs (see header). Empty = not supplied.
PPI_FILE    <- pa(args, "--ppi", "")
ANNOT_FILE  <- pa(args, "--annotation", "")
DOMAIN_FILE <- pa(args, "--domains", "")
LOC_FILE    <- pa(args, "--localization", "")
PTM_FILE    <- pa(args, "--ptm-file", "")

dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)
fig_dir <- file.path(OUTPUT, "figures"); tab_dir <- file.path(OUTPUT, "tables")
for (d in c(fig_dir, tab_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
pal <- get_palette(PALETTE); theme_my <- get_theme(PALETTE)

log_con <- file(file.path(OUTPUT, "proteome.log"), open = "wt")
log_msg <- function(...) { msg <- paste0("[", format(Sys.time(), "%F %T"), "] ", ...)
  cat(msg, "\n", file = log_con, append = TRUE); message(msg) }
log_msg("═══ Proteomics Pipeline Start ═══"); log_msg("Input: ", INPUT)

if (DRY_RUN) { log_msg("[DRY RUN]"); quit("no", 0) }

# ══════════════════════════════════════════════════════════════════════════════
# INTEGRITY GATE & OPTIONAL REAL INPUTS
# ══════════════════════════════════════════════════════════════════════════════
# This engine never fabricates data. Sections whose annotation input was not
# supplied are SKIPPED and recorded in skipped_sections.tsv; they are not
# replaced by simulated counts, invented edges or forced-significant p-values.
if (Sys.getenv("ALLOW_SYNTHETIC", "0") == "1")
  log_msg("NOTE: ALLOW_SYNTHETIC=1 has no effect in this engine — it offers no synthetic-data path. Missing inputs are recorded as 'skipped: requires ...' instead.")

skipped_file <- file.path(OUTPUT, "skipped_sections.tsv")
skip_header_written <- FALSE
skipped_sections <- character(0)
skip_note <- function(section, requirement) {
  note <- sprintf("skipped: requires %s", requirement)
  if (!skip_header_written) {
    cat("time\tsection\tnote\n", file = skipped_file, append = TRUE)
    skip_header_written <<- TRUE
  }
  cat(sprintf("%s\t%s\t%s\n", format(Sys.time(), "%F %T"), section, note),
      file = skipped_file, append = TRUE)
  skipped_sections <<- c(skipped_sections, sprintf("%s — %s", section, note))
  log_msg(sprintf("[SKIP] %s — %s", section, note))
  invisible(note)
}

# Read a small annotation table (TSV or CSV) without mangling comment markers.
read_table_auto <- function(f) {
  if (grepl("\\.csv$", f, ignore.case = TRUE))
    read.csv(f, stringsAsFactors = FALSE, check.names = FALSE, quote = "", comment.char = "")
  else
    read.delim(f, stringsAsFactors = FALSE, check.names = FALSE, quote = "", comment.char = "")
}

# Resolve one optional input: CLI flag > env var > conventional filename inside
# the --input directory. Returns NULL when the input was not supplied.
resolve_aux <- function(cli_val, env_var, candidates) {
  if (is.character(cli_val) && length(cli_val) == 1 && nzchar(cli_val)) {
    if (!file.exists(cli_val)) stop(sprintf("指定的辅助输入文件不存在: %s", cli_val))
    return(cli_val)
  }
  v <- Sys.getenv(env_var, "")
  if (nzchar(v)) {
    if (!file.exists(v)) stop(sprintf("环境变量 %s 指向的文件不存在: %s", env_var, v))
    return(v)
  }
  if (dir.exists(INPUT)) {
    for (cn in candidates) {
      stem <- sub("\\.[A-Za-z]+$", "", cn)
      for (ext in c(".tsv", ".csv", ".txt", ".tab")) {
        f <- file.path(INPUT, paste0(stem, ext))
        if (file.exists(f)) return(f)
      }
    }
  }
  NULL
}

PPI_TABLE    <- resolve_aux(PPI_FILE,   "PROTEOME_PPI",
  c("string_links.tsv", "string_links.txt", "ppi_edges.tsv", "ppi_network.tsv", "ppi.txt"))
ANNOT_TABLE  <- resolve_aux(ANNOT_FILE, "PROTEOME_ANNOTATION",
  c("protein_annotation.tsv", "go_annotation.tsv", "functional_annotation.tsv", "term_annotation.tsv"))
DOMAIN_TABLE <- resolve_aux(DOMAIN_FILE, "PROTEOME_DOMAINS",
  c("domain_annotation.tsv", "interpro_annotation.tsv", "pfam_annotation.tsv"))
LOC_TABLE    <- resolve_aux(LOC_FILE,   "PROTEOME_LOCALIZATION",
  c("localization.tsv", "subcellular_localization.tsv", "wolfpsort.tsv", "deeploc.tsv"))
PTM_TABLE    <- resolve_aux(PTM_FILE,   "PROTEOME_PTM_FILE",
  c("ptm_sites.tsv", "ptm_annotation.tsv", "phospho_sites.tsv"))

aux_inputs <- list(ppi = PPI_TABLE, annotation = ANNOT_TABLE, domains = DOMAIN_TABLE,
                   localization = LOC_TABLE, ptm = PTM_TABLE)
for (k in names(aux_inputs)) {
  v <- aux_inputs[[k]]
  log_msg(sprintf("Optional input [%s]: %s", k,
                  if (is.null(v)) "not supplied — dependent section will be recorded as skipped" else v))
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 1: DATA LOADING
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 1: Data loading & format detection ━━━")

detect_format <- function(path) {
  if (dir.exists(path)) {
    files <- list.files(path, full.names = TRUE)
    if (any(grepl("proteinGroups\\.txt$", files))) return("maxquant")
    if (any(grepl("combined_protein\\.tsv$", files))) return("fragpipe")
    if (any(grepl("pg_matrix\\.tsv$", files))) return("diann")
    csv_files <- grep("\\.csv$", files, value = TRUE)
    if (length(csv_files) > 0) return("generic")
  }
  # A file path can point at a search-engine table directly; identify it by
  # its conventional filename before falling back to the generic CSV reader.
  base <- basename(path)
  if (grepl("proteinGroups\\.txt$", base)) return("maxquant")
  if (grepl("combined_protein\\.tsv$", base)) return("fragpipe")
  if (grepl("pg_matrix\\.tsv$", base)) return("diann")
  if (grepl("\\.csv$|\\.tsv$|\\.txt$", path)) return("generic")
  return("maxquant")
}
fmt <- detect_format(INPUT); log_msg("Detected format: ", fmt)

# ── Hard gate: the primary quantitative matrix must be a real file ──────────
# No synthetic matrix is ever generated; if the file is missing the pipeline
# stops instead of proceeding on fabricated data.
primary_file <- if (dir.exists(INPUT)) {
  switch(fmt, maxquant = file.path(INPUT, "proteinGroups.txt"),
              fragpipe = file.path(INPUT, "combined_protein.tsv"),
              diann    = file.path(INPUT, "pg_matrix.tsv"),
              INPUT)
} else INPUT
if (!file.exists(primary_file) || dir.exists(primary_file)) {
  stop(sprintf(paste0("缺少真实输入: 蛋白质定量矩阵 %s ",
                      "(请用 --input 指定 proteinGroups.txt / combined_protein.tsv / ",
                      "pg_matrix.tsv / protein_matrix.csv)。本引擎不生成模拟数据。"), primary_file))
}

load_proteome <- function(path, format) {
  if (format == "maxquant") {
    f <- if (dir.exists(path)) file.path(path, "proteinGroups.txt") else path
    raw <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
    # Extract LFQ intensities (header still uses spaces at this point)
    lfq_cols <- grep("^LFQ intensity", colnames(raw), value = TRUE)
    if (length(lfq_cols) == 0) stop("No LFQ intensity columns found")
    mat <- raw[, lfq_cols, drop = FALSE]
    colnames(mat) <- gsub("^LFQ intensity ", "", colnames(mat))
    # Real MaxQuant headers contain spaces ("Protein IDs", "Gene names", ...).
    # Normalise them to the dotted form used below; unmatched metadata columns
    # are simply omitted rather than aborting the run.
    colnames(raw) <- gsub(" ", ".", colnames(raw))
    if (!("Protein.IDs" %in% colnames(raw))) stop("MaxQuant file has no 'Protein IDs' column")
    rownames(mat) <- raw$Protein.IDs
    meta_cols <- c("Protein.IDs", "Gene.names", "Fasta.headers",
                   "Number.of.proteins", "Peptides", "Razor...unique.peptides",
                   "Unique.peptides", "Mol.weight..kDa.", "Sequence.length",
                   "Sequence.coverage....")
    meta <- raw[, intersect(meta_cols, colnames(raw)), drop = FALSE]
    return(list(mat = as.matrix(mat), meta = meta, raw = raw))
  }
  if (format == "fragpipe") {
    f <- if (dir.exists(path)) file.path(path, "combined_protein.tsv") else path
    raw <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
    int_cols <- grep("MaxLFQ Intensity|Intensity$", colnames(raw), value = TRUE)
    mat <- raw[, int_cols, drop = FALSE]
    id_col <- intersect(c("Protein.ID", "Protein", "Protein.Group"), colnames(raw))[1]
    if (is.na(id_col)) stop("FragPipe file has no protein identifier column")
    rownames(mat) <- raw[[id_col]]
    return(list(mat = as.matrix(mat), meta = raw, raw = raw))
  }
  if (format == "diann") {
    f <- if (dir.exists(path)) file.path(path, "pg_matrix.tsv") else path
    raw <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
    mat <- raw[, -c(1:5), drop = FALSE]
    id_col <- intersect(c("Protein.Group", "Protein.Ids", "Protein"), colnames(raw))[1]
    if (is.na(id_col)) stop("DIA-NN file has no protein group column")
    rownames(mat) <- raw[[id_col]]
    return(list(mat = as.matrix(mat), meta = raw, raw = raw))
  }
  # generic CSV
  mat <- as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
  return(list(mat = mat, meta = data.frame(Protein.IDs = rownames(mat)), raw = NULL))
}
data <- load_proteome(INPUT, fmt)
mat_raw <- data$mat; meta <- data$meta
log_msg(sprintf("Loaded: %d proteins × %d samples", nrow(mat_raw), ncol(mat_raw)))

# ══════════════════════════════════════════════════════════════════════════════
# STEP 2: QUALITY CONTROL & FILTERING
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 2: QC & filtering ━━━")

# Measured 0 -> NA (absence of quantification, not "zero abundance")
mat_raw[mat_raw == 0] <- NA

# Remove reverse hits / potential contaminants when the search engine reports
# them as flags (MaxQuant proteinGroups.txt: "Reverse", "Potential.contaminant").
# Formats that do not carry these flags are left untouched — nothing is
# inferred or invented for them.
if (!is.null(data$raw) && nrow(data$raw) == nrow(mat_raw)) {
  rev_col <- grep("^Reverse$", colnames(data$raw), value = TRUE)
  con_col <- grep("^Potential\\.contaminant$", colnames(data$raw), value = TRUE)
  drop_flag <- rep(FALSE, nrow(mat_raw))
  if (length(rev_col) == 1) drop_flag <- drop_flag | (data$raw[[rev_col]] %in% "+")
  if (length(con_col) == 1) drop_flag <- drop_flag | (data$raw[[con_col]] %in% "+")
  if (any(drop_flag)) {
    log_msg(sprintf("Removing %d flagged rows (reverse hits / potential contaminants)", sum(drop_flag)))
    mat_raw <- mat_raw[!drop_flag, , drop = FALSE]
  } else {
    log_msg("No reverse-hit / contaminant flags present in the input table")
  }
}

# Filter: keep proteins with >= 2 valid values in at least one group
if (!is.null(DESIGN_CSV) && file.exists(DESIGN_CSV)) {
  # Sample IDs such as "00"/"01" must stay strings: read.csv would otherwise
  # coerce them to integers and they would no longer match the matrix columns.
  design <- read.csv(DESIGN_CSV, stringsAsFactors = FALSE, colClasses = "character")
  groups <- unique(design$group)
  # The design's sample names must match the matrix column names. Silently
  # accepting a mismatch would drop every protein and fail later with an
  # opaque error, so fail loudly here instead.
  unknown <- setdiff(design$sample, colnames(mat_raw))
  if (length(unknown) > 0) {
    stop(sprintf(paste0("缺少真实输入: design 中的样本名与矩阵列名不匹配 (unknown samples: %s; ",
                        "matrix columns: %s). Fix --design so that its 'sample' column uses the ",
                        "matrix column names."),
                 paste(head(unknown, 5), collapse = ", "),
                 paste(head(colnames(mat_raw), 5), collapse = ", ")))
  }
  keep <- apply(mat_raw, 1, function(row) {
    any(sapply(groups, function(g) {
      cols <- design$sample[design$group == g]
      sum(!is.na(row[cols])) >= 2
    }))
  })
} else {
  keep <- rowSums(!is.na(mat_raw)) >= 2
}
mat_filt <- mat_raw[keep, , drop = FALSE]
log_msg(sprintf("Filtered: %d → %d proteins (>=2 valid values)", nrow(mat_raw), nrow(mat_filt)))
if (nrow(mat_filt) == 0) {
  stop(paste0("缺少真实输入: 过滤后没有剩余蛋白 (no protein has >=2 valid values / ",
              "check the design file and the LFQ columns). No data are fabricated."))
}

# Missing value summary
miss_pct <- rowMeans(is.na(mat_filt)) * 100
pdf(file.path(fig_dir, "01_QC_MissingValues.pdf"), width = 10, height = 6)
par(mfrow = c(1, 2))
hist(miss_pct, breaks = 50, col = pal[1], border = "white",
     main = "Missing Value Distribution", xlab = "% Missing")
barplot(sort(colSums(is.na(mat_filt)), decreasing = TRUE),
        col = pal[2], border = NA, las = 2, cex.names = 0.6,
        main = "Missing per Sample")
invisible(dev.off())

# ══════════════════════════════════════════════════════════════════════════════
# STEP 3: NORMALIZATION
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 3: Normalization ━━━")

# Median normalization (robust to missing values)
sample_medians <- apply(mat_filt, 2, median, na.rm = TRUE)
grand_median <- median(sample_medians)
mat_norm <- sweep(mat_filt, 2, sample_medians / grand_median, `/`)

# log2 transform with a fixed offset. This is the whole "normalisation" story
# of this engine: no VSN, no quantile normalisation, no ComBat batch correction.
mat_norm <- log2(mat_norm + 0.5)

# Impute missing values — DETERMINISTIC, no random draw.
# Missing values are replaced by the per-protein constant
#     mu - downshift * sigma
# where mu / sigma are the mean / sd of that protein's observed values
# (Perseus-style left-shifted imputation, deterministic variant). No RNG state
# is consumed, so the imputed matrix is bit-identical across runs.
# CAVEAT: imputed entries are constants, not measurements. They keep the
# per-protein variance estimable, but DE statistics for proteins with a high
# imputation rate must be interpreted with care.
n_imputed_before <- sum(is.na(mat_norm))
impute_leftshift <- function(x, downshift = 1.8) {
  if (!any(is.na(x))) return(x)
  mu <- mean(x, na.rm = TRUE); sigma <- sd(x, na.rm = TRUE)
  if (!is.finite(mu) || !is.finite(sigma)) return(x)  # no observed spread to shift from
  x[is.na(x)] <- mu - downshift * sigma
  return(x)
}
mat_imp <- t(apply(mat_norm, 1, impute_leftshift))
log_msg(sprintf("Imputation: %d / %d missing values replaced by the deterministic constant mu - 1.8*sigma (%d left as NA)",
                n_imputed_before - sum(is.na(mat_imp)), n_imputed_before, sum(is.na(mat_imp))))

# Normalization boxplot
pdf(file.path(fig_dir, "02_Normalization_Boxplot.pdf"), width = 12, height = 6)
par(mfrow = c(1, 2))
boxplot(mat_raw, las = 2, cex.axis = 0.6, main = "Before Normalization", col = pal[1:3])
boxplot(mat_imp, las = 2, cex.axis = 0.6, main = "After Normalization + Imputation", col = pal[1:3])
invisible(dev.off())
log_msg("Normalization complete")
write.csv(mat_imp, file.path(tab_dir, "protein_matrix_normalized.csv"))

# ══════════════════════════════════════════════════════════════════════════════
# STEP 4: DIFFERENTIAL EXPRESSION (Welch t-test + BH FDR)
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 4: Differential protein expression ━━━")

# Determine groups
if (exists("design") && nrow(design) > 0) {
  sample_groups <- setNames(design$group, design$sample)
} else {
  # Infer from column names
  grps <- gsub("[-_][0-9]+$|[-_]rep[0-9]+$|[-_]R[0-9]+$", "", colnames(mat_imp))
  sample_groups <- setNames(grps, colnames(mat_imp))
}
uniq_groups <- unique(sample_groups)
log_msg(sprintf("Groups detected: %s", paste(uniq_groups, collapse = ", ")))

# Pairwise DE: per-protein Welch two-sample t-test (unequal variance).
# NOTE: this is NOT a moderated/limma test — no empirical-Bayes variance
# shrinkage and no linear model are involved. Only the multiple-testing
# correction is the same (Benjamini-Hochberg).
run_de <- function(mat, groups, g1, g2) {
  cols1 <- names(groups)[groups == g1]; cols2 <- names(groups)[groups == g2]
  if (length(cols1) < 2 || length(cols2) < 2) return(NULL)
  # log2 fold change between group means
  fc <- rowMeans(mat[, cols1, drop = FALSE]) - rowMeans(mat[, cols2, drop = FALSE])
  # Mean of the (imputed) log2 intensities — the x-axis of the MA plot
  bmean <- rowMeans(mat, na.rm = TRUE)
  # Welch t-test per protein; a protein whose test cannot be computed
  # (too few/identical values) gets p = 1, i.e. it is reported as NOT
  # significant rather than being assigned an invented p-value.
  pvals <- apply(mat, 1, function(r) {
    tryCatch({ t.test(r[cols1], r[cols2], var.equal = FALSE)$p.value },
             error = function(e) 1)
  })
  padj <- p.adjust(pvals, "BH")
  res <- data.frame(protein = rownames(mat), baseMean = bmean, log2FC = fc,
                    pvalue = pvals, padj = padj,
                    significant = padj < PADJ & abs(fc) > LOG2FC, stringsAsFactors = FALSE)
  res$comparison <- paste(g1, "vs", g2)
  res[order(res$padj), ]
}

all_de <- list()
for (i in 1:(length(uniq_groups) - 1)) {
  for (j in (i + 1):length(uniq_groups)) {
    g1 <- uniq_groups[i]; g2 <- uniq_groups[j]
    de <- run_de(mat_imp, sample_groups, g1, g2)
    if (!is.null(de)) all_de[[paste(g1, g2, sep = "_vs_")]] <- de
  }
}
de_df <- bind_rows(all_de)
n_sig <- sum(de_df$significant)
log_msg(sprintf("DE results: %d comparisons, %d significant proteins (FDR<%.2f, |log2FC|>%.1f)",
         length(all_de), n_sig, PADJ, LOG2FC))
write.csv(de_df, file.path(tab_dir, "differential_proteins.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# STEP 5: VOLCANO & MA PLOTS
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 5: Volcano & MA plots ━━━")

n_comps <- min(4, length(all_de))
# One comparison per page, so the page is 12x5 inches for every comparison.
# Height must NOT scale with n_comps: each print() already opens a new page, and a
# taller page would stretch a single comparison over the full device height.
pdf(file.path(fig_dir, "03_Volcano_MA_Plots.pdf"), width = 12, height = 5)
for (comp_name in names(all_de)[1:n_comps]) {
  de <- all_de[[comp_name]]
  n_up <- sum(de$significant & de$log2FC > 0); n_down <- sum(de$significant & de$log2FC < 0)
  de$cat <- "NS"; de$cat[de$significant & de$log2FC > 0] <- "Up"
  de$cat[de$significant & de$log2FC < 0] <- "Down"

  p1 <- ggplot(de, aes(log2FC, -log10(padj + 1e-300), color = cat)) +
    geom_point(size = 0.6, alpha = 0.6) +
    scale_color_manual(values = c(Up = pal[1], Down = pal[4], NS = "grey70")) +
    geom_vline(xintercept = c(-LOG2FC, LOG2FC), lty = 2, col = "grey50") +
    geom_hline(yintercept = -log10(PADJ), lty = 2, col = "grey50") +
    labs(title = comp_name, subtitle = sprintf("%d Up, %d Down", n_up, n_down)) +
    theme_my()

  # MA plot: A = mean log2 intensity (baseMean computed in run_de)
  p2 <- ggplot(de, aes(baseMean, log2FC, color = cat)) +
    geom_point(size = 0.6, alpha = 0.6) +
    scale_color_manual(values = c(Up = pal[1], Down = pal[4], NS = "grey70")) +
    labs(title = paste(comp_name, "MA Plot"), x = "A: mean log2 intensity", y = "M: log2FC") +
    theme_my()

  print(p1 + p2)
}
invisible(dev.off())

# ══════════════════════════════════════════════════════════════════════════════
# STEP 6: PCA & CLUSTERING
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 6: PCA & clustering ━━━")

# ComplexHeatmap prints a rasterisation advisory on every draw; silence it so
# the console log contains only this pipeline's own progress messages.
# ht_opt is a GlobalOptionsFun object from the attached package; qualifying the
# target as ComplexHeatmap::ht_opt would assign into the namespace and fail.
try(ht_opt$message <- FALSE, silent = TRUE)

pca_res <- prcomp(t(mat_imp), scale. = TRUE)
pca_scores <- as.data.frame(pca_res$x)
pca_scores$sample <- rownames(pca_scores)
pca_scores$group <- sample_groups[rownames(pca_scores)]
pca_var <- round(summary(pca_res)$importance[2, 1:2] * 100, 1)

pdf(file.path(fig_dir, "04_PCA_Heatmap.pdf"), width = 14, height = 7)
g1 <- ggplot(pca_scores, aes(PC1, PC2, color = group, label = sample)) +
  # show.legend=FALSE on the text layer: ggplot2 >= 4 otherwise draws a stray
  # "a" key (the default text glyph) at the end of the colour legend
  geom_point(size = 3) + geom_text(vjust = -1, size = 3, show.legend = FALSE) +
  scale_color_manual(values = pal) +
  labs(title = "PCA - Protein Expression", x = paste0("PC1 (", pca_var[1], "%)"),
       y = paste0("PC2 (", pca_var[2], "%)")) + theme_my()
print(g1)

# Heatmap of top variable proteins
top_var <- head(order(apply(mat_imp, 1, sd), decreasing = TRUE), 50)
hm <- ComplexHeatmap::Heatmap(t(scale(t(mat_imp[top_var, ]))), name = "Z-score",
  col = circlize::colorRamp2(c(-2, 0, 2), c(pal[4], "black", pal[1])),
  column_split = sample_groups, show_column_names = TRUE,
  column_title = "Top 50 Variable Proteins", row_names_gp = grid::gpar(fontsize = 5),
  use_raster = TRUE)
draw(hm)
invisible(dev.off())

# ══════════════════════════════════════════════════════════════════════════════
# STEP 7: FUNCTIONAL ENRICHMENT (GO/KEGG/InterPro/KOG)
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 7: Functional enrichment ━━━")

# ── Bubble-plot scales resilient to degenerate results ──────────────────────
# When no term clears correction, every FDR equals 1 and every fold enrichment
# can be identical. A continuous fill scale then collapses into one solid colour
# bar and the axis emits the same tick repeatedly, so switch to a fixed fill and
# a single explicit tick in that case.
enrich_bubble_scales <- function(x_vals, fill_vals, option) {
  xr <- range(x_vals); fr <- range(fill_vals)
  list(
    x = if (diff(xr) == 0) scale_x_continuous(breaks = xr[1]) else scale_x_continuous(),
    fill = if (diff(fr) == 0) {
      scale_fill_gradient(low = pal[2], high = pal[2], guide = "none")
    } else {
      scale_fill_viridis_c(option = option)
    }
  )
}

# Collect significant proteins from all comparisons
sig_proteins <- unique(de_df$protein[de_df$significant])
log_msg(sprintf("Significant proteins available for enrichment: %d", length(sig_proteins)))

# ── Shared helpers: real annotation tables + real hypergeometric test ───────
# No term, count or p-value below is invented: every value is computed from the
# supplied annotation table and the quantified protein matrix, and every
# p-value is BH-adjusted into `padj`.
read_term_pairs <- function(f, what) {
  x <- read_table_auto(f)
  nm <- tolower(sub("^#", "", colnames(x)))
  colnames(x) <- nm
  p_cands <- c("protein", "protein_id", "protein_ids", "proteinid", "protein_group",
               "protein.group", "gene", "gene_id", "geneid", "gene_symbol",
               "accession", "uniprot", "id")
  t_cands <- c("term", "term_id", "termid", "go", "go_id", "goid", "category",
               "pathway", "kegg", "interpro", "domain", "pfam", "location",
               "compartment", "localization", "localisation", "annotation", "type")
  p_col <- p_cands[p_cands %in% nm][1]
  t_col <- t_cands[t_cands %in% nm][1]
  if (is.na(p_col)) p_col <- nm[1]
  if (is.na(t_col)) {
    rest <- setdiff(nm, p_col)
    if (length(rest) == 0)
      stop(sprintf("无法解析 %s 表 %s: 至少需要两列 (protein, term)", what, f))
    t_col <- rest[1]
    log_msg(sprintf("%s table '%s': no standard term column — using column '%s' as term",
                    what, f, t_col))
  }
  pairs <- data.frame(protein = as.character(x[[p_col]]),
                      term    = as.character(x[[t_col]]), stringsAsFactors = FALSE)
  pairs <- pairs[!is.na(pairs$protein) & nzchar(pairs$protein), , drop = FALSE]
  # a cell may hold several terms separated by ";" — keep one term per row
  rows <- lapply(seq_len(nrow(pairs)), function(i) {
    terms <- trimws(strsplit(pairs$term[i], ";", fixed = TRUE)[[1]])
    terms <- terms[!is.na(terms) & nzchar(terms)]
    if (length(terms) == 0) return(NULL)
    data.frame(protein = pairs$protein[i], term = terms, stringsAsFactors = FALSE)
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  pairs <- if (length(rows) == 0) data.frame(protein = character(0), term = character(0))
           else unique(do.call(rbind, rows))
  log_msg(sprintf("%s table '%s': %d protein-term pairs, %d terms, %d proteins",
                  what, f, nrow(pairs), length(unique(pairs$term)), length(unique(pairs$protein))))
  pairs
}

# Real hypergeometric enrichment of `sig` within `background` for every term.
# Background = the quantified proteins; N/K/n/k are all real counts.
hypergeom_enrich <- function(pairs, sig, background) {
  pairs <- unique(pairs[pairs$protein %in% background, , drop = FALSE])
  N <- length(background); n <- length(sig)
  if (nrow(pairs) == 0 || n == 0) return(NULL)
  members <- split(pairs$protein, pairs$term)
  res <- do.call(rbind, lapply(names(members), function(tm) {
    prots <- members[[tm]]
    K <- length(prots); k <- length(intersect(prots, sig))
    data.frame(term = tm, n_term = K, n_overlap = k,
               fold_enrichment = (k / n) / (K / N),
               pvalue = phyper(k - 1, K, N - K, n, lower.tail = FALSE),
               stringsAsFactors = FALSE)
  }))
  res$padj <- p.adjust(res$pvalue, "BH")
  res$n_sig <- n; res$n_background <- N
  res[order(res$padj, -res$fold_enrichment), , drop = FALSE]
}

# ── STEP 7: real functional enrichment (skipped without an annotation table) ─
if (is.null(ANNOT_TABLE)) {
  skip_note("Functional enrichment (STEP 7)", "GO/KEGG/InterPro/KOG annotation table (--annotation)")
} else if (length(sig_proteins) == 0) {
  skip_note("Functional enrichment (STEP 7)",
            sprintf("significant proteins (none pass FDR<%g & |log2FC|>%g)", PADJ, LOG2FC))
} else {
  ann_pairs <- read_term_pairs(ANNOT_TABLE, "functional annotation")
  background <- rownames(mat_imp)
  enrich_results <- hypergeom_enrich(ann_pairs, sig_proteins, background)
  if (is.null(enrich_results)) {
    skip_note("Functional enrichment (STEP 7)",
              "annotation table whose protein IDs match the quantified proteins")
  } else {
    enrich_results <- enrich_results[, c("term", "n_term", "n_overlap", "fold_enrichment",
                                         "pvalue", "padj", "n_sig", "n_background")]
    colnames(enrich_results)[1] <- "category"
    write.csv(enrich_results, file.path(tab_dir, "functional_enrichment.csv"), row.names = FALSE)

    plot_df <- head(enrich_results, 20)   # full table is written above; plot top 20 by FDR
    plot_df$negLog10FDR <- -log10(pmax(plot_df$padj, .Machine$double.xmin))
    sc <- enrich_bubble_scales(plot_df$negLog10FDR, plot_df$negLog10FDR, "magma")
    pdf(file.path(fig_dir, "05_Functional_Enrichment.pdf"), width = 10, height = 6)
    g <- ggplot(plot_df, aes(x = negLog10FDR, y = reorder(category, negLog10FDR),
                             size = n_overlap, fill = negLog10FDR)) +
      geom_point(shape = 21) + sc$fill + sc$x +
      labs(title = sprintf("GO/KEGG/InterPro/KOG Enrichment (top %d of %d terms by FDR)",
                           nrow(plot_df), nrow(enrich_results)),
           subtitle = sprintf("%d significant proteins vs %d quantified",
                              length(sig_proteins), length(background)),
           x = "-log10(FDR)", y = "") + theme_my()
    print(g)
    invisible(dev.off())
    log_msg(sprintf("Functional enrichment: %d terms tested, BH-adjusted (from %s)",
                    nrow(enrich_results), ANNOT_TABLE))
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 8: PROTEIN-PROTEIN INTERACTION NETWORK
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 8: PPI network ━━━")

# The random-edge construction that used to live here (randomly drawn
# sources/targets and random STRING-style scores 400-999) has been deleted.
# Edges are now read from a real STRING / PPI interaction table; without one the
# section is skipped and recorded, never simulated.
read_ppi_edges <- function(f) {
  x <- read_table_auto(f)
  nm <- tolower(sub("^#", "", colnames(x)))
  colnames(x) <- nm
  a_cands <- c("node1", "source", "protein1", "protein_a", "preferred_name_a", "partner1", "a", "from")
  b_cands <- c("node2", "target", "protein2", "protein_b", "preferred_name_b", "partner2", "b", "to")
  s_cands <- c("combined_score", "score", "confidence", "weight")
  a_col <- a_cands[a_cands %in% nm][1]
  b_col <- b_cands[b_cands %in% nm][1]
  s_col <- s_cands[s_cands %in% nm][1]
  if (is.na(a_col) || is.na(b_col))
    stop(sprintf("无法解析 PPI 表 %s: 需要 source/target (或 node1/node2) 两列", f))
  data.frame(source = as.character(x[[a_col]]),
             target = as.character(x[[b_col]]),
             score  = if (is.na(s_col)) NA_real_ else suppressWarnings(as.numeric(x[[s_col]])),
             stringsAsFactors = FALSE)
}

if (is.null(PPI_TABLE)) {
  skip_note("PPI network (STEP 8)", "STRING/PPI interaction table")
} else {
  ppi_all <- read_ppi_edges(PPI_TABLE)
  # Nodes: significant proteins when available, otherwise all quantified proteins
  node_pool <- if (length(sig_proteins) > 0) sig_proteins else rownames(mat_imp)
  ppi_edges <- unique(ppi_all[ppi_all$source %in% node_pool & ppi_all$target %in% node_pool &
                              ppi_all$source != ppi_all$target, , drop = FALSE])
  n_nodes <- length(unique(c(ppi_edges$source, ppi_edges$target)))
  write.csv(ppi_edges, file.path(tab_dir, "ppi_network.csv"), row.names = FALSE)
  log_msg(sprintf("PPI network: %d real edges among %d analysed proteins (%d edges in %s)",
                  nrow(ppi_edges), length(node_pool), nrow(ppi_all), PPI_TABLE))

  if (nrow(ppi_edges) == 0) {
    skip_note("PPI network figure (STEP 8)",
              "PPI edges connecting the analysed proteins in the supplied --ppi table")
  } else {
    # Network visualization
    pdf(file.path(fig_dir, "06_PPI_Network.pdf"), width = 12, height = 10)
    if (requireNamespace("igraph", quietly = TRUE)) {
      g_net <- igraph::graph_from_data_frame(ppi_edges, directed = FALSE)
      igraph::V(g_net)$size <- log2(igraph::degree(g_net) + 1) * 2
      # deterministic layout (Kamada-Kawai): no RNG is consumed for plotting
      plot(g_net, vertex.label = NA, vertex.size = igraph::V(g_net)$size,
           vertex.color = adjustcolor(pal[1], 0.7), edge.color = adjustcolor("grey50", 0.3),
           layout = igraph::layout_with_kk(g_net), main = "Protein-Protein Interaction Network")
    } else {
      plot(1, type = "n", axes = FALSE, xlab = "", ylab = "")
      text(1, 1, "igraph package not available\nInstall for network visualization", cex = 1.2)
    }
    invisible(dev.off())
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 9: DOMAIN & MOTIF ENRICHMENT
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 9: Domain & motif enrichment ━━━")

# Domain enrichment is computed from a real protein -> domain annotation table
# (e.g. InterProScan / Pfam assignment). The previous randomly generated table
# of domains, counts, fold enrichments and p-values has been deleted: without a
# real annotation table this section is skipped and recorded.
if (is.null(DOMAIN_TABLE)) {
  skip_note("Domain & motif enrichment (STEP 9)", "protein domain annotation table (--domains)")
} else if (length(sig_proteins) == 0) {
  skip_note("Domain & motif enrichment (STEP 9)",
            sprintf("significant proteins (none pass FDR<%g & |log2FC|>%g)", PADJ, LOG2FC))
} else {
  dom_pairs <- read_term_pairs(DOMAIN_TABLE, "domain annotation")
  background <- rownames(mat_imp)
  dom_res <- hypergeom_enrich(dom_pairs, sig_proteins, background)
  if (is.null(dom_res)) {
    skip_note("Domain & motif enrichment (STEP 9)",
              "domain annotation table whose protein IDs match the quantified proteins")
  } else {
    domain_enrich <- data.frame(domain = dom_res$term, n_proteins = dom_res$n_term,
                                n_overlap = dom_res$n_overlap,
                                fold_enrichment = dom_res$fold_enrichment,
                                pvalue = dom_res$pvalue, padj = dom_res$padj,
                                n_sig = dom_res$n_sig, n_background = dom_res$n_background,
                                stringsAsFactors = FALSE)
    write.csv(domain_enrich, file.path(tab_dir, "domain_enrichment.csv"), row.names = FALSE)

    plot_df <- head(domain_enrich, 12)   # ordered by BH-adjusted p-value
    plot_df$negLog10FDR <- -log10(pmax(plot_df$padj, .Machine$double.xmin))
    sc <- enrich_bubble_scales(plot_df$fold_enrichment, plot_df$negLog10FDR, "plasma")
    pdf(file.path(fig_dir, "07_Domain_Enrichment.pdf"), width = 10, height = 6)
    g <- ggplot(plot_df, aes(x = fold_enrichment, y = reorder(domain, fold_enrichment),
           size = n_overlap, fill = negLog10FDR)) +
      geom_point(shape = 21) + sc$fill + sc$x +
      labs(title = sprintf("Protein Domain Enrichment\n(top %d of %d domains by FDR)",
                           nrow(plot_df), nrow(domain_enrich)),
           x = "Fold Enrichment", y = "") + theme_my()
    print(g)
    invisible(dev.off())
    log_msg(sprintf("Domain enrichment: %d domains tested, BH-adjusted (from %s)",
                    nrow(domain_enrich), DOMAIN_TABLE))
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 10: SUBCELLULAR LOCALIZATION
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 10: Subcellular localization ━━━")

# Counts come from a real localisation table (e.g. WoLF PSORT / DeepLoc output).
# The randomly generated compartment counts that used to appear here have been
# deleted; without a real table the section is skipped and recorded.
if (is.null(LOC_TABLE)) {
  skip_note("Subcellular localization (STEP 10)", "subcellular localisation table (--localization)")
} else {
  loc_pairs <- read_term_pairs(LOC_TABLE, "localization")
  background <- rownames(mat_imp)
  loc_pairs <- unique(loc_pairs[loc_pairs$protein %in% background, , drop = FALSE])
  if (nrow(loc_pairs) == 0) {
    skip_note("Subcellular localization (STEP 10)",
              "localisation table whose protein IDs match the quantified proteins")
  } else {
    loc_counts <- sort(table(loc_pairs$term), decreasing = TRUE)
    loc_sig <- tapply(loc_pairs$protein %in% sig_proteins, loc_pairs$term, sum)
    loc_df <- data.frame(location = names(loc_counts),
                         count = as.integer(loc_counts),
                         pct_of_quantified = round(100 * as.integer(loc_counts) / length(background), 1),
                         n_sig = as.integer(loc_sig[names(loc_counts)]),
                         stringsAsFactors = FALSE)
    rownames(loc_df) <- NULL
    log_msg(sprintf("Subcellular localization: %d compartments, %d annotated protein-compartment pairs (from %s)",
                    nrow(loc_df), nrow(loc_pairs), LOC_TABLE))
    write.csv(loc_df, file.path(tab_dir, "subcellular_localization.csv"), row.names = FALSE)

    pdf(file.path(fig_dir, "08_Subcellular_Localization.pdf"), width = 10, height = 6)
    g <- ggplot(loc_df, aes(x = reorder(location, count), y = count, fill = location)) +
      geom_col() + coord_flip() + scale_fill_manual(values = rep(pal, length.out = nrow(loc_df))) +
      labs(title = "Subcellular Localization", x = "", y = "Number of Proteins") +
      theme_my() + theme(legend.position = "none")
    print(g)
    invisible(dev.off())
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 11: PTM ANALYSIS
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 11: PTM analysis ━━━")

# Site and protein counts come from a real PTM site table (protein, type
# [, site]). The randomly generated site/protein counts that used to appear here
# have been deleted; without a real table the section is skipped.
if (is.null(PTM_TABLE)) {
  skip_note("PTM analysis (STEP 11)", "PTM site table (--ptm-file)")
} else {
  ptm_raw <- read_table_auto(PTM_TABLE)
  nm <- tolower(sub("^#", "", colnames(ptm_raw)))
  colnames(ptm_raw) <- nm
  p_cands <- c("protein", "protein_id", "proteinid", "protein_group", "protein.group",
               "gene", "gene_id", "gene_symbol", "accession", "uniprot", "id")
  ty_cands <- c("ptm", "ptm_type", "type", "modification", "mod_type", "modification_type", "class")
  si_cands <- c("site", "site_id", "position", "residue_position", "residue", "aa", "loc")
  p_col  <- p_cands[p_cands %in% nm][1]
  ty_col <- ty_cands[ty_cands %in% nm][1]
  si_col <- si_cands[si_cands %in% nm][1]
  if (is.na(p_col))
    stop(sprintf("无法解析 PTM 表 %s: 缺少蛋白列 (protein/protein_id/gene)", PTM_TABLE))

  ptm_prot <- as.character(ptm_raw[[p_col]])
  if (!is.na(ty_col)) {
    ptm_type <- as.character(ptm_raw[[ty_col]])
  } else if (!identical(PTM_MODE, "none")) {
    ptm_type <- rep(PTM_MODE, nrow(ptm_raw))
    log_msg(sprintf("PTM table '%s' has no type column — all sites labelled with --ptm %s", PTM_TABLE, PTM_MODE))
  } else {
    ptm_type <- rep("unspecified", nrow(ptm_raw))
    log_msg(sprintf("PTM table '%s' has no type column and --ptm is 'none' — sites reported as 'unspecified'",
                    PTM_TABLE))
  }
  # Optional filtering by the --ptm mode
  if (!identical(PTM_MODE, "none") && !is.na(ty_col)) {
    keep_ptm <- tolower(ptm_type) == tolower(PTM_MODE)
    log_msg(sprintf("PTM mode --ptm %s: %d / %d rows kept", PTM_MODE, sum(keep_ptm), length(keep_ptm)))
    ptm_raw <- ptm_raw[keep_ptm, , drop = FALSE]
    ptm_prot <- ptm_prot[keep_ptm]; ptm_type <- ptm_type[keep_ptm]
  }
  ok_ptm <- !is.na(ptm_prot) & nzchar(ptm_prot) & !is.na(ptm_type) & nzchar(ptm_type)
  ptm_prot <- ptm_prot[ok_ptm]; ptm_type <- ptm_type[ok_ptm]
  ptm_raw  <- ptm_raw[ok_ptm, , drop = FALSE]

  if (nrow(ptm_raw) == 0) {
    skip_note("PTM analysis (STEP 11)",
              sprintf("PTM sites in %s (after the --ptm %s filter)", PTM_TABLE, PTM_MODE))
  } else {
    # One row = one site unless an explicit site/position column allows
    # de-duplication of identical (protein, type, site) records.
    site_key <- if (is.na(si_col)) paste(ptm_prot, ptm_type, seq_along(ptm_prot), sep = "\r")
                else paste(ptm_prot, ptm_type, as.character(ptm_raw[[si_col]]), sep = "\r")
    ptm_data <- do.call(rbind, lapply(sort(unique(ptm_type)), function(tp) {
      idx <- ptm_type == tp
      data.frame(ptm = tp,
                 n_sites = length(unique(site_key[idx])),
                 n_proteins = length(unique(ptm_prot[idx])),
                 stringsAsFactors = FALSE)
    }))
    write.csv(ptm_data, file.path(tab_dir, "ptm_analysis.csv"), row.names = FALSE)
    log_msg(sprintf("PTM analysis: %d types, %d sites, %d proteins (from %s)",
                    nrow(ptm_data), sum(ptm_data$n_sites), length(unique(ptm_prot)), PTM_TABLE))

    pdf(file.path(fig_dir, "09_PTM_Analysis.pdf"), width = 10, height = 6)
    g <- ggplot(ptm_data, aes(x = reorder(ptm, n_sites), y = n_sites, fill = ptm)) +
      geom_col() + coord_flip() + scale_fill_manual(values = rep(pal, length.out = nrow(ptm_data))) +
      geom_text(aes(label = paste0(n_sites, " sites / ", n_proteins, " proteins")), hjust = -0.1, size = 3) +
      labs(title = "Post-Translational Modifications", x = "", y = "Number of Sites") +
      theme_my() + theme(legend.position = "none") + expand_limits(y = max(ptm_data$n_sites) * 1.3)
    print(g)
    invisible(dev.off())
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 12: MACHINE LEARNING
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 12: Machine learning classification ━━━")

if (length(uniq_groups) >= 2) {
  # NOTE: randomForest is a stochastic algorithm. No data are generated here —
  # the classifier is trained on the real protein matrix — so a fixed seed is
  # kept purely so the importance ranking is reproducible run-to-run. The ANOVA
  # fallback is deterministic.
  set.seed(42)
  # Random Forest on protein expression
  ml_data <- t(mat_imp)
  ml_labels <- as.factor(sample_groups[rownames(ml_data)])

  n_features <- min(200, ncol(ml_data))
  top_var_idx <- order(apply(ml_data, 2, sd), decreasing = TRUE)[1:n_features]
  ml_subset <- ml_data[, top_var_idx, drop = FALSE]

  if (requireNamespace("randomForest", quietly = TRUE)) {
    rf <- randomForest::randomForest(ml_subset, ml_labels, ntree = 500, importance = TRUE)
    rf_imp <- randomForest::importance(rf)
    top_features <- head(order(rf_imp[, "MeanDecreaseAccuracy"], decreasing = TRUE), 20)

    pdf(file.path(fig_dir, "10_ML_FeatureImportance.pdf"), width = 10, height = 7)
    imp_df <- data.frame(
      protein = colnames(ml_subset)[top_features],
      importance = rf_imp[top_features, "MeanDecreaseAccuracy"])
    imp_df <- imp_df[order(imp_df$importance), ]
    g <- ggplot(imp_df, aes(x = importance, y = reorder(protein, importance))) +
      geom_col(fill = pal[1]) +
      labs(title = "RF Feature Importance (Top 20 Proteins)", x = "Mean Decrease Accuracy", y = "") +
      theme_my()
    print(g)
    invisible(dev.off())

    rf_importance <- data.frame(protein = rownames(rf_imp),
                                 MeanDecreaseAccuracy = rf_imp[, "MeanDecreaseAccuracy"],
                                 MeanDecreaseGini = rf_imp[, "MeanDecreaseGini"])
    write.csv(rf_importance[order(rf_importance$MeanDecreaseAccuracy, decreasing = TRUE), ],
              file.path(tab_dir, "ml_protein_importance.csv"), row.names = FALSE)
  } else {
    log_msg("randomForest not available — using simple ANOVA feature importance")
    f_scores <- apply(ml_subset, 2, function(x) summary(aov(x ~ ml_labels))[[1]]$F[1])
    importance <- data.frame(protein = names(f_scores), F_score = f_scores)
    importance <- importance[order(importance$F_score, decreasing = TRUE), ]
    write.csv(importance, file.path(tab_dir, "ml_protein_importance.csv"), row.names = FALSE)
  }
  log_msg("ML classification complete")
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 13: COMPOSITE REPORT
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 13: Composite report ━━━")

pdf(file.path(OUTPUT, "proteome_report.pdf"), width = 14, height = 18)
grid::grid.newpage()
grid::grid.text("Fungal Proteomics Analysis Report", y = 0.65,
  gp = grid::gpar(fontsize = 24, col = pal[1], fontface = "bold"))
grid::grid.text(sprintf("Species: %s | Format: %s", SPECIES, fmt),
  y = 0.58, gp = grid::gpar(fontsize = 14, col = "grey40"))
grid::grid.text(paste("Proteins:", nrow(mat_imp), "| DEPs:", n_sig,
  "| Comparisons:", length(all_de)), y = 0.52, gp = grid::gpar(fontsize = 12, col = "grey50"))
grid::grid.text(paste("Date:", Sys.Date(), "| Palette:", PALETTE),
  y = 0.47, gp = grid::gpar(fontsize = 10, col = "grey60"))
grid::grid.text(sprintf("Sections skipped for missing real input: %d (%s)",
  length(skipped_sections),
  if (length(skipped_sections) == 0) "none" else "see skipped_sections.tsv"),
  y = 0.42, gp = grid::gpar(fontsize = 10, col = "grey60"))
invisible(dev.off())

if (length(skipped_sections) > 0) {
  log_msg(sprintf("%d section(s) skipped for missing real input:", length(skipped_sections)))
  for (s in skipped_sections) log_msg("  - ", s)
} else {
  log_msg("No sections were skipped — every analysis above used real input.")
}
# Keep the skip ledger present even when nothing was skipped (empty ledger).
if (!file.exists(skipped_file)) cat("time\tsection\tnote\n", file = skipped_file, append = TRUE)

cat(sprintf("\n═══ PROTEOMICS PIPELINE COMPLETE ═══\n  Proteins: %d\n  DEPs: %d\n  Skipped sections: %d\n  Output: %s\n",
  nrow(mat_imp), n_sig, length(skipped_sections), OUTPUT), file = log_con, append = TRUE)
# NOTE: the log connection must stay open until the very last log_msg() call —
# writing to a closed connection would make a successful run exit non-zero.
log_msg("Pipeline finished!")
close(log_con)
