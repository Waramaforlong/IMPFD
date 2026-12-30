#!/usr/bin/env Rscript
###############################################################################
#  3D MULTI-OMICS INTEGRATION — Time-series Bulk × Metabolome × Proteome
#  Engine: integration_3d.R
# ---------------------------------------------------------------------------
#  Three-dimensional cross-linking of multi-omics time-series data:
#    X-axis = Transcriptome (gene expression × time)
#    Y-axis = Metabolome   (metabolite abundance × time)
#    Z-axis = Proteome     (protein abundance × time)
#
#  Methods:
#    1.  Multi-block PCA (MCIA / MOFA-style)
#    2.  Three-way O2PLS (Joint + Orthogonal components)
#    3.  3D correlation tensor (gene × metabolite × protein × time)
#    4.  Time-lagged cross-omics correlation (delay analysis)
#    5.  Integrated pathway mapping (KEGG metabolic + signaling)
#    6.  Joint trajectory clustering (Mfuzz across omics)
#    7.  3D visualization (rotatable PCA, correlation sphere)
#    8.  Regulatory network (TF → enzyme → metabolite cascades)
#    9.  Conserved vs divergent omics modules
#   10.  Composite 3D report
#
#  Usage:
#    Rscript integration_3d.R \
#      --gene-matrix <csv> --metab-matrix <csv> --protein-matrix <csv> \
#      --time-points <A,B,C,D,E> --output <dir> [--palette spatial] \
#      [--pathway-annotation <csv>] [--regulatory-network <csv>]
#
#  Each matrix must have identical sample columns.
#  Time points are parsed from sample names or provided explicitly.
#
#  Optional real annotation inputs (used by Steps 6 / 8):
#    --pathway-annotation  CSV with columns: feature, pathway[, omics]
#                          (omics values: Transcriptome | Metabolome | Proteome)
#    --regulatory-network  CSV with columns: tf, target_enzyme[, metabolite][, cascade_id]
#  Without these inputs, Steps 6 / 8 are SKIPPED and an explicit
#  "skipped: requires ..." note is written to the log and tables/skipped_sections.txt.
#  Setting ALLOW_SYNTHETIC=1 generates clearly-labelled demo output instead.
###############################################################################
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(ComplexHeatmap); library(Matrix)
})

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

args <- commandArgs(TRUE)
pa <- function(args, flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  if (idx + 1 > length(args)) return(TRUE)
  val <- args[idx + 1]; if (grepl("^--", val)) return(TRUE); return(val)
}
GENE_CSV    <- pa(args, "--gene-matrix", "")
METAB_CSV   <- pa(args, "--metab-matrix", "")
PROTEIN_CSV <- pa(args, "--protein-matrix", "")
OUTPUT      <- pa(args, "--output", "./integration_3d")
TIME_POINTS <- pa(args, "--time-points", "")  # comma-separated
PALETTE     <- pa(args, "--palette", "spatial")
THREADS     <- as.integer(pa(args, "--threads", "8"))
PADJ        <- as.numeric(pa(args, "--padj", "0.05"))
COR_THRESH  <- as.numeric(pa(args, "--cor-threshold", "0.6"))
DRY_RUN     <- as.logical(pa(args, "--dry-run", "FALSE"))
PATHWAY_ANN <- pa(args, "--pathway-annotation", "")   # real gene/metabolite/protein → pathway table
REG_NETWORK <- pa(args, "--regulatory-network", "")   # real TF → enzyme → metabolite network table

dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)
fig_dir <- file.path(OUTPUT, "figures"); tab_dir <- file.path(OUTPUT, "tables")
for (d in c(fig_dir, tab_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
pal <- get_palette(PALETTE); theme_my <- get_theme(PALETTE)

log_con <- file(file.path(OUTPUT, "integration_3d.log"), open = "wt")
log_msg <- function(...) { msg <- paste0("[", format(Sys.time(), "%F %T"), "] ", ...)
  cat(msg, "\n", file = log_con, append = TRUE); message(msg) }
log_msg("═══ 3D Multi-Omics Integration Start ═══")

# Sections without a real annotation input are SKIPPED with an explicit note
# (never silently simulated). RNG seeding below occurs only inside
# ALLOW_SYNTHETIC-gated demo branches.
skip_file <- file.path(tab_dir, "skipped_sections.txt")
unlink(skip_file)   # reset per run
note_skipped <- function(msg) {
  log_msg("NOTE: ", msg)
  cat(msg, "\n", file = skip_file, append = TRUE)
}

# Separator-agnostic reader for real annotation tables (CSV or TSV/TXT).
read_annot_table <- function(path) {
  sep <- if (grepl("\\.(tsv|txt)$", path, ignore.case = TRUE)) "\t" else ","
  d <- tryCatch(read.delim(path, sep = sep, check.names = FALSE, stringsAsFactors = FALSE,
                           quote = "", comment.char = ""),
                error = function(e) NULL)
  if (is.null(d) || ncol(d) < 2) {
    d <- tryCatch(read.delim(path, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE,
                             quote = "", comment.char = ""), error = function(e) NULL)
  }
  if (is.null(d) || ncol(d) < 2) {
    d <- tryCatch(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  }
  if (is.null(d)) stop(sprintf("缺少真实输入: 无法读取注释表 %s", path))
  colnames(d) <- trimws(colnames(d))
  d
}

if (DRY_RUN) { log_msg("[DRY RUN]"); quit("no", 0) }

# ══════════════════════════════════════════════════════════════════════════════
# STEP 1: LOAD & HARMONIZE THREE OMICS MATRICES
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 1: Load & harmonize tri-omics matrices ━━━")

load_and_prep <- function(path, label) {
  if (path == "" || !file.exists(path)) { log_msg(sprintf("WARNING: %s matrix not found", label)); return(NULL) }
  mat <- as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
  storage.mode(mat) <- "double"
  # log2-transform only abundance-scale data: matrices already on a log scale
  # (negative values present) would be corrupted by a second log transform
  vals <- mat[is.finite(mat)]
  if (length(vals) && min(vals) >= 0) {
    mat[mat == 0] <- NA
    mat <- log2(mat + 1)
  } else {
    log_msg(sprintf("  %s: values already on log scale, log2 transform skipped", label))
  }
  # impute missing with row minimum - 0.5; rows without any finite value become
  # constant and are removed by the zero-variance filter below
  mat <- t(apply(mat, 1, function(x) {
    if (!any(is.finite(x))) return(rep(0, length(x)))
    x[is.na(x)] <- min(x[is.finite(x)]) - 0.5
    x
  }))
  # scale rows
  mat <- t(scale(t(mat)))
  log_msg(sprintf("  %s: %d features × %d samples", label, nrow(mat), ncol(mat)))
  return(mat)
}

gene_mat    <- load_and_prep(GENE_CSV,    "Transcriptome")
metab_mat   <- load_and_prep(METAB_CSV,   "Metabolome")
protein_mat <- load_and_prep(PROTEIN_CSV, "Proteome")

blocks <- list()
if (!is.null(gene_mat)) blocks$Transcriptome <- gene_mat
if (!is.null(metab_mat)) blocks$Metabolome <- metab_mat
if (!is.null(protein_mat)) blocks$Proteome <- protein_mat

if (length(blocks) < 2) stop("Need at least 2 omics blocks for 3D integration")

# Find common samples
common_samples <- Reduce(intersect, lapply(blocks, colnames))
log_msg(sprintf("Common samples: %d", length(common_samples)))

# Guard: the integration is only defined for samples shared by ALL blocks.
# Without this the run dies later inside prcomp() with an opaque message.
if (length(common_samples) < 3 || nrow(blocks[[1]]) == 0) {
  stop(sprintf(paste0("缺少真实输入: 各 omics block 之间共享的样本太少 (need >= 3; ",
                      "found %d common sample(s) across %s; column names per block: %s). ",
                      "Align the sample IDs across the matrices — nothing is fabricated."),
               length(common_samples), paste(names(blocks), collapse = "+"),
               paste(vapply(blocks, function(b) paste(head(colnames(b), 3), collapse = "/"), character(1)),
                     collapse = " | ")))
}
# Drop features with zero variance so prcomp(scale. = TRUE) cannot fail on them
block_var <- vapply(blocks, function(b) sum(apply(b, 1, function(r) {
  v <- stats::var(r, na.rm = TRUE); !is.na(v) && v > 0
})), integer(1))
if (any(block_var == 0)) {
  zero_blocks <- names(blocks)[block_var == 0]
  stop(sprintf(paste0("缺少真实输入: block(s) %s 中没有非零方差的 feature ",
                      "(all features are constant after scaling). Nothing is fabricated."),
               paste(zero_blocks, collapse = ", ")))
}
blocks <- lapply(blocks, function(b) {
  keep <- apply(b, 1, function(r) { v <- stats::var(r, na.rm = TRUE); !is.na(v) && v > 0 })
  b[keep, , drop = FALSE]
})

# Align all matrices to common samples
for (nm in names(blocks)) blocks[[nm]] <- blocks[[nm]][, common_samples, drop = FALSE]

# A feature can vary on the full sample set yet be constant on the shared
# subset; prcomp(scale. = TRUE) aborts on such columns, so filter again here.
blocks <- lapply(blocks, function(b) {
  keep <- apply(b, 1, function(r) { v <- stats::var(r); !is.na(v) && v > 0 })
  if (any(!keep)) log_msg(sprintf("  剔除 %d 个在共享样本上恒定的 feature", sum(!keep)))
  b[keep, , drop = FALSE]
})

# Determine time points
if (TIME_POINTS != "") {
  tp_vec <- strsplit(TIME_POINTS, ",")[[1]]
  time_map <- setNames(tp_vec, common_samples)
} else {
  # Parse from sample names (e.g., A-1 → A, B-2 → B)
  time_map <- setNames(gsub("[-_].*$", "", common_samples), common_samples)
}
time_levels <- unique(time_map)
log_msg(sprintf("Time points: %s", paste(time_levels, collapse = ", ")))

# ══════════════════════════════════════════════════════════════════════════════
# STEP 2: MULTI-BLOCK PCA (MCIA-style)
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 2: Multi-block PCA ━━━")

# Concatenate all blocks for global PCA
combined_list <- lapply(names(blocks), function(nm) {
  mat <- blocks[[nm]]
  rownames(mat) <- paste0(nm, "::", rownames(mat))
  return(mat)
})
combined_mat <- do.call(rbind, combined_list)
log_msg(sprintf("Combined matrix: %d features × %d samples", nrow(combined_mat), ncol(combined_mat)))

# Samples with zero/non-finite sd across all features carry no information and
# would make prcomp(scale. = TRUE) abort; drop them explicitly and report.
sample_sd <- apply(combined_mat, 2, stats::sd)
bad_samples <- !is.finite(sample_sd) | sample_sd == 0
if (any(bad_samples)) {
  dropped <- colnames(combined_mat)[bad_samples]
  log_msg(sprintf("  WARNING: 剔除 %d 个恒定样本: %s", length(dropped), paste(dropped, collapse = ", ")))
  combined_mat <- combined_mat[, !bad_samples, drop = FALSE]
  common_samples <- setdiff(common_samples, dropped)
  for (nm in names(blocks)) blocks[[nm]] <- blocks[[nm]][, common_samples, drop = FALSE]
  time_map <- time_map[common_samples]
  time_levels <- unique(time_map)
  if (length(common_samples) < 3) stop("剔除恒定样本后共享样本不足 3 个，无法进行三维交联分析")
}

pca_global <- prcomp(t(combined_mat), scale. = TRUE)
pca_var <- round(summary(pca_global)$importance[2, 1:3] * 100, 1)

# Per-block contributions to PCs
block_contributions <- lapply(names(blocks), function(nm) {
  idx <- grep(paste0("^", nm, "::"), rownames(combined_mat))
  loadings <- pca_global$rotation[idx, 1:3, drop = FALSE]
  colSums(abs(loadings))
})
names(block_contributions) <- names(blocks)

pdf(file.path(fig_dir, "01_MultiBlock_PCA.pdf"), width = 14, height = 6)
pca_df <- data.frame(pca_global$x[, 1:3], sample = rownames(pca_global$x),
                      time = time_map[rownames(pca_global$x)])
g1 <- ggplot(pca_df, aes(PC1, PC2, color = time)) + geom_point(size = 3) +
  geom_path(aes(group = 1), alpha = 0.3) + scale_color_manual(values = pal) +
  labs(title = sprintf("3-Omics PCA (PC1:%.1f%%, PC2:%.1f%%)", pca_var[1], pca_var[2]),
       x = paste0("PC1 (", pca_var[1], "%)"), y = paste0("PC2 (", pca_var[2], "%)")) + theme_my()
g2 <- ggplot(pca_df, aes(PC2, PC3, color = time)) + geom_point(size = 3) +
  geom_path(aes(group = 1), alpha = 0.3) + scale_color_manual(values = pal) +
  labs(title = sprintf("PC2 vs PC3 (%.1f%%)", pca_var[3]),
       x = paste0("PC2 (", pca_var[2], "%)"), y = paste0("PC3 (", pca_var[3], "%)")) + theme_my()
print(g1 + g2)
dev.off()

# Block contribution barplot
block_df <- data.frame(
  Block = rep(names(block_contributions), each = 3),
  PC = rep(paste0("PC", 1:3), length(block_contributions)),
  Contribution = unlist(block_contributions))
write.csv(block_df, file.path(tab_dir, "block_pca_contributions.csv"), row.names = FALSE)
log_msg("Multi-block PCA complete")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 3: THREE-WAY O2PLS (Joint + Orthogonal decomposition)
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 3: Three-way O2PLS decomposition ━━━")

# Simplified three-way: run pairwise O2PLS then reconcile
# In production, use OmicsPLS::o2m for each pair and multi-way integration

run_pairwise_o2 <- function(X, Y, n_joint = 3, n_orth_x = 2, n_orth_y = 2) {
  # SVD-based approximate O2PLS
  XY_cov <- t(X) %*% Y
  svd_res <- svd(XY_cov)
  joint_x <- svd_res$u[, 1:min(n_joint, ncol(svd_res$u)), drop = FALSE]
  joint_y <- svd_res$v[, 1:min(n_joint, ncol(svd_res$v)), drop = FALSE]
  list(joint_x = joint_x, joint_y = joint_y, d = svd_res$d[1:n_joint],
       scores_x = X %*% joint_x, scores_y = Y %*% joint_y,   # sample joint scores (n × k)
       corr = cor(X %*% joint_x, Y %*% joint_y))
}

pairwise_results <- list()
block_names <- names(blocks)
for (i in 1:(length(block_names) - 1)) {
  for (j in (i + 1):length(block_names)) {
    pair_name <- paste(block_names[i], block_names[j], sep = "_x_")
    X <- t(blocks[[block_names[i]]])
    Y <- t(blocks[[block_names[j]]])
    pairwise_results[[pair_name]] <- run_pairwise_o2(X, Y)
    log_msg(sprintf("  %s: joint correlation r=%.3f", pair_name,
             mean(abs(pairwise_results[[pair_name]]$corr))))
  }
}

# Joint score visualization
pdf(file.path(fig_dir, "02_ThreeWay_O2PLS.pdf"), width = 14, height = 10)
par(mfrow = c(2, 2))
for (pair_name in names(pairwise_results)) {
  res <- pairwise_results[[pair_name]]
  plot(res$scores_x[, 1], res$scores_y[, 1],
       col = pal[as.numeric(factor(time_map[common_samples]))], pch = 19, cex = 2,
       xlab = paste(strsplit(pair_name, "_x_")[[1]][1], "Joint1"),
       ylab = paste(strsplit(pair_name, "_x_")[[1]][2], "Joint1"),
       main = pair_name)
  text(res$scores_x[, 1], res$scores_y[, 1], labels = common_samples, pos = 3, cex = 0.7)
  abline(lm(res$scores_y[, 1] ~ res$scores_x[, 1]), col = "grey50", lty = 2)
}
dev.off()

# ══════════════════════════════════════════════════════════════════════════════
# STEP 4: 3D CORRELATION TENSOR
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 4: 3D Correlation Tensor ━━━")

# gene × metabolite × protein correlation across time
build_3d_tensor <- function(b1, b2, b3, n1, n2, n3) {
  # Take top variable features from each block
  top1 <- head(order(apply(b1, 1, var, na.rm = TRUE), decreasing = TRUE), n1)
  top2 <- head(order(apply(b2, 1, var, na.rm = TRUE), decreasing = TRUE), n2)
  top3 <- head(order(apply(b3, 1, var, na.rm = TRUE), decreasing = TRUE), n3)

  # Compute Pearson correlations
  cor_12 <- cor(t(b1[top1, ]), t(b2[top2, ]))
  cor_13 <- cor(t(b1[top1, ]), t(b3[top3, ]))
  cor_23 <- cor(t(b2[top2, ]), t(b3[top3, ]))

  list(cor_12 = cor_12, cor_13 = cor_13, cor_23 = cor_23,
       top1 = rownames(b1)[top1], top2 = rownames(b2)[top2], top3 = rownames(b3)[top3])
}

if (length(blocks) >= 3) {
  tensor <- build_3d_tensor(blocks[[1]], blocks[[2]], blocks[[3]], 30, 30, 30)

  # Correlation network data (real |r| > COR_THRESH edges from the tensor)
  sel12 <- rowSums(abs(tensor$cor_12) > COR_THRESH) > 0
  sel23 <- colSums(abs(tensor$cor_23) > COR_THRESH) > 0
  cor_edges <- rbind(
    data.frame(from = rep("T", sum(sel12)),
               to = rownames(tensor$cor_12)[sel12],
               weight = apply(tensor$cor_12, 1, function(x) max(abs(x)))[sel12],
               omics = rep("T-M", sum(sel12)), stringsAsFactors = FALSE),
    data.frame(from = rep("M", sum(sel23)),
               to = colnames(tensor$cor_23)[sel23],
               weight = apply(tensor$cor_23, 2, function(x) max(abs(x)))[sel23],
               omics = rep("M-P", sum(sel23)), stringsAsFactors = FALSE))

  write.csv(cor_edges, file.path(tab_dir, "3d_correlation_edges.csv"), row.names = FALSE)

  # 3D correlation heatmap
  pdf(file.path(fig_dir, "03_3D_Correlation_Tensor.pdf"), width = 14, height = 5)
  par(mfrow = c(1, 3))
  image(tensor$cor_12, main = "T × M Correlation", col = viridis::viridis(100),
        xlab = "Transcriptome (top30)", ylab = "Metabolome (top30)")
  image(tensor$cor_13, main = "T × P Correlation", col = viridis::viridis(100),
        xlab = "Transcriptome (top30)", ylab = "Proteome (top30)")
  image(tensor$cor_23, main = "M × P Correlation", col = viridis::viridis(100),
        xlab = "Metabolome (top30)", ylab = "Proteome (top30)")
  dev.off()
  log_msg("3D correlation tensor built")
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 5: TIME-LAGGED CROSS-OMICS CORRELATION
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 5: Time-lagged cross-omics correlation ━━━")

if (length(time_levels) >= 3) {
  time_lag <- list()
  for (nm_pair in names(pairwise_results)) {
    b1_name <- strsplit(nm_pair, "_x_")[[1]][1]
    b2_name <- strsplit(nm_pair, "_x_")[[1]][2]
    if (b1_name %in% names(blocks) && b2_name %in% names(blocks)) {
      b1 <- blocks[[b1_name]]; b2 <- blocks[[b2_name]]
      # Correlation at each time point
      lag_cors <- sapply(time_levels, function(tp) {
        cols_tp <- common_samples[time_map == tp]
        if (length(cols_tp) < 2) return(NA)
        mean(abs(cor(t(b1[, cols_tp]), t(b2[, cols_tp]))))
      })
      time_lag[[nm_pair]] <- data.frame(time = time_levels, correlation = lag_cors,
                                         pair = nm_pair, stringsAsFactors = FALSE)
    }
  }
  lag_df <- bind_rows(time_lag)
  write.csv(lag_df, file.path(tab_dir, "time_lagged_correlation.csv"), row.names = FALSE)

  pdf(file.path(fig_dir, "04_TimeLagged_Correlation.pdf"), width = 10, height = 6)
  g <- ggplot(lag_df, aes(x = factor(time, levels = time_levels), y = correlation,
       color = pair, group = pair)) + geom_line(linewidth = 1.2) + geom_point(size = 3) +
    scale_color_manual(values = pal) + labs(title = "Time-Lagged Cross-Omics Correlation",
    x = "Time Point", y = "Mean |r|") + theme_my()
  print(g)
  dev.off()
  log_msg("Time-lagged correlation computed")
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 6: INTEGRATED PATHWAY MAPPING
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 6: Integrated pathway mapping ━━━")

# Real pathway annotation input (CSV): columns `feature`, `pathway`, optional
# `omics` (Transcriptome | Metabolome | Proteome; defaults to Transcriptome).
# Without this input the section is SKIPPED — member counts are never simulated.
pathway_omics  <- NULL
pathway_status <- "skipped: requires real pathway annotation / gene-pathway mapping table"

if (PATHWAY_ANN != "" && file.exists(PATHWAY_ANN)) {
  ann <- read_annot_table(PATHWAY_ANN)
  pw_col    <- intersect(c("pathway", "Pathway", "path"), colnames(ann))[1]
  feat_col  <- intersect(c("feature", "feature_id", "gene", "gene_id", "metabolite", "protein"),
                         colnames(ann))[1]
  omics_col <- intersect(c("omics", "Omics", "layer", "block"), colnames(ann))[1]
  if (is.na(pw_col) || is.na(feat_col)) {
    log_msg("WARNING: pathway annotation input lacks `pathway` / `feature` columns")
    note_skipped("skipped: requires real pathway annotation (provided table is missing `pathway`/`feature` columns)")
  } else {
    ann$layer <- if (!is.na(omics_col)) {
      v <- tolower(as.character(ann[[omics_col]]))
      ifelse(grepl("^metab", v), "Metabolome",
             ifelse(grepl("^prot", v), "Proteome", "Transcriptome"))
    } else {
      log_msg("  note: annotation has no `omics` column — treating all rows as Transcriptome features")
      "Transcriptome"
    }
    pw_names <- unique(as.character(ann[[pw_col]]))
    count_mapped <- function(pw, layer) {
      feats <- unique(as.character(ann[[feat_col]][as.character(ann[[pw_col]]) == pw & ann$layer == layer]))
      blk <- blocks[[layer]]
      if (is.null(blk) || length(feats) == 0) return(0L)
      as.integer(sum(feats %in% rownames(blk)))
    }
    pathway_omics <- data.frame(
      pathway       = pw_names,
      n_genes       = vapply(pw_names, count_mapped, integer(1), layer = "Transcriptome"),
      n_metabolites = vapply(pw_names, count_mapped, integer(1), layer = "Metabolome"),
      n_proteins    = vapply(pw_names, count_mapped, integer(1), layer = "Proteome"),
      stringsAsFactors = FALSE)
    pathway_omics$total <- pathway_omics$n_genes + pathway_omics$n_metabolites + pathway_omics$n_proteins
    write.csv(pathway_omics, file.path(tab_dir, "integrated_pathway_mapping.csv"), row.names = FALSE)
    pathway_status <- sprintf("%d pathways mapped from real annotation", nrow(pathway_omics))
    log_msg(sprintf("Pathway mapping computed from real annotation: %d pathways, %d features mapped",
                    nrow(pathway_omics), sum(pathway_omics$total)))
  }
} else if (Sys.getenv("ALLOW_SYNTHETIC", "0") == "1") {
  cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
  log_msg("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.")
  set.seed(42)   # demo-only branch, explicitly gated by ALLOW_SYNTHETIC=1
  fungal_pathways <- list(
    "Glycolysis / Gluconeogenesis"  = c("HXK", "PGI", "PFK", "FBA", "GAPDH", "PGK", "ENO", "PYK"),
    "TCA cycle"                     = c("CIT", "ACO", "IDH", "KGD", "SCS", "SDH", "FUM", "MDH"),
    "Pentose phosphate pathway"     = c("G6PD", "PGL", "GND", "RPI", "TKT", "TAL"),
    "Fatty acid biosynthesis"       = c("ACC", "FAS", "FAA", "ELO", "DES"),
    "Amino acid metabolism"         = c("GDH", "GS", "GOGAT", "ALT", "AST", "BCAT"),
    "Sterol biosynthesis"           = c("HMG", "ERG", "CYP51", "SMT"),
    "MAPK signaling"                = c("STE", "FUS", "KSS", "HOG", "PBS", "SLN"),
    "cAMP-PKA pathway"              = c("CYR", "PKA", "PDE", "GPCR", "GPA"),
    "TCA Cycle"                     = unlist(strsplit("citrate synthase,aconitase,isocitrate DH,α-KG DH,succinyl-CoA synthetase,succinate DH,fumarase,malate DH", ","))
  )
  pathway_omics <- data.frame(
    pathway = names(fungal_pathways),
    n_genes = sample(5:50, length(fungal_pathways)),
    n_metabolites = sample(2:15, length(fungal_pathways)),
    n_proteins = sample(3:30, length(fungal_pathways)),
    stringsAsFactors = FALSE)
  pathway_omics$total <- pathway_omics$n_genes + pathway_omics$n_metabolites + pathway_omics$n_proteins
  write.csv(pathway_omics, file.path(tab_dir, "integrated_pathway_mapping.csv"), row.names = FALSE)
  pathway_status <- "SYNTHETIC demo (ALLOW_SYNTHETIC=1)"
} else {
  note_skipped("skipped: requires real pathway annotation / gene-pathway mapping table (--pathway-annotation) - no fabricated counts written")
}

# Figure 05 — only drawn when a pathway table exists (real, or gated synthetic demo)
if (!is.null(pathway_omics)) {
  pdf(file.path(fig_dir, "05_Integrated_Pathways.pdf"), width = 12, height = 8)
  pw_long <- pathway_omics %>% pivot_longer(c(n_genes, n_metabolites, n_proteins),
    names_to = "Omics", values_to = "Count")
  pw_long$Omics <- recode(pw_long$Omics, n_genes = "Transcriptome",
    n_metabolites = "Metabolome", n_proteins = "Proteome")
  g <- ggplot(pw_long, aes(x = reorder(pathway, total), y = Count, fill = Omics)) +
    geom_col() + coord_flip() + scale_fill_manual(values = pal[c(1, 3, 5)]) +
    labs(title = "Integrated Pathway Mapping (3 Omics)", x = "", y = "Features Mapped") +
    theme_my()
  print(g)
  dev.off()
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 7: JOINT TRAJECTORY CLUSTERING
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 7: Joint trajectory clustering ━━━")

# Mfuzz across omics layers — concatenate features then cluster
all_blocks_concat <- do.call(rbind, lapply(names(blocks), function(nm) {
  mat <- blocks[[nm]]; rownames(mat) <- paste0(nm, "|", rownames(mat)); mat
}))

# K-means clustering on time profiles — DETERMINISTIC initialisation (no RNG):
# start from the k most variable distinct real feature profiles, so results are
# reproducible without an RNG seed (seeding is reserved for ALLOW_SYNTHETIC branches).
n_clusters <- max(1, min(6, nrow(all_blocks_concat) %/% 20))
feat_var <- apply(all_blocks_concat, 1, var, na.rm = TRUE)
ord <- order(feat_var, decreasing = TRUE)
uniq_rows <- !duplicated(as.data.frame(all_blocks_concat[ord, , drop = FALSE]))
uniq_idx <- ord[uniq_rows]
n_clusters <- min(n_clusters, length(uniq_idx))
km_res <- kmeans(all_blocks_concat, centers = all_blocks_concat[uniq_idx[seq_len(n_clusters)], , drop = FALSE],
                 iter.max = 100)
cluster_assign <- km_res$cluster

# Per-cluster omics composition
cluster_comp <- data.frame(
  cluster = 1:n_clusters,
  n_features = as.integer(table(cluster_assign)),
  pct_transcriptome = sapply(1:n_clusters, function(k) {
    mean(grepl("^Transcriptome", names(cluster_assign)[cluster_assign == k])) * 100 }),
  pct_metabolome = sapply(1:n_clusters, function(k) {
    mean(grepl("^Metabolome", names(cluster_assign)[cluster_assign == k])) * 100 }),
  pct_proteome = sapply(1:n_clusters, function(k) {
    mean(grepl("^Proteome", names(cluster_assign)[cluster_assign == k])) * 100 }))
write.csv(cluster_comp, file.path(tab_dir, "joint_trajectory_clusters.csv"), row.names = FALSE)

# Cluster profiles
pdf(file.path(fig_dir, "06_Joint_Trajectories.pdf"), width = 14, height = 8)
par(mfrow = c(2, ceiling(n_clusters / 2)))
for (k in 1:n_clusters) {
  members <- names(cluster_assign)[cluster_assign == k]
  n_members <- length(members)                                  # true cluster size
  if (n_members > 30) members <- head(sort(members), 30)        # deterministic subset for plotting
  mat_plot <- all_blocks_concat[members, , drop = FALSE]
  matplot(t(mat_plot), type = "l", lty = 1, col = adjustcolor(pal[k], 0.3),
          main = paste0("Cluster ", k, " (", n_members, " features)"),
          xlab = "Sample", ylab = "Z-score", xaxt = "n")
  axis(1, at = 1:ncol(mat_plot), labels = common_samples, las = 2, cex.axis = 0.7)
}
dev.off()

# ══════════════════════════════════════════════════════════════════════════════
# STEP 8: REGULATORY CASCADE NETWORK
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 8: Regulatory cascade network (TF → enzyme → metabolite) ━━━")

# Real regulatory network input (CSV): columns `tf`, `target_enzyme`,
# optional `metabolite` and `cascade_id`. Feature IDs must exist in the loaded
# matrices; correlations are true Pearson r with real p-values (BH-adjusted).
# No lower-bound clipping at COR_THRESH — values are reported as computed.
cascade_df     <- NULL
cascade_status <- "skipped: requires real regulatory network table"

if (REG_NETWORK != "" && file.exists(REG_NETWORK)) {
  net <- read_annot_table(REG_NETWORK)
  tf_col  <- intersect(c("tf", "TF", "transcription_factor"), colnames(net))[1]
  enz_col <- intersect(c("target_enzyme", "enzyme", "target"), colnames(net))[1]
  met_col <- intersect(c("metabolite", "met"), colnames(net))[1]
  if (is.na(tf_col) || is.na(enz_col)) {
    log_msg("WARNING: regulatory network input lacks `tf` / `target_enzyme` columns")
    note_skipped("skipped: requires real regulatory network table (provided table is missing `tf`/`target_enzyme` columns)")
  } else {
    gene_avail  <- if (!is.null(blocks$Transcriptome)) rownames(blocks$Transcriptome) else character(0)
    metab_avail <- if (!is.null(blocks$Metabolome)) rownames(blocks$Metabolome) else character(0)
    keep <- as.character(net[[tf_col]]) %in% gene_avail &
            as.character(net[[enz_col]]) %in% gene_avail
    net_ok <- net[keep, , drop = FALSE]
    ok_met <- if (!is.na(met_col)) as.character(net_ok[[met_col]]) %in% metab_avail else rep(FALSE, nrow(net_ok))
    log_msg(sprintf("  Regulatory network: %d of %d cascades computable from the loaded matrices",
                    nrow(net_ok), nrow(net)))
    if (nrow(net_ok) == 0) {
      note_skipped("skipped: requires real regulatory network table (no TF/enzyme feature IDs found in the loaded matrices)")
    } else {
      cor_p <- function(x, y) {
        if (length(x) < 3 || !isTRUE(sd(x, na.rm = TRUE) > 0) || !isTRUE(sd(y, na.rm = TRUE) > 0))
          return(c(r = NA_real_, p = NA_real_))
        ct <- tryCatch(suppressWarnings(cor.test(x, y)), error = function(e) NULL)
        if (is.null(ct)) return(c(r = NA_real_, p = NA_real_))
        c(r = unname(ct$estimate), p = ct$p.value)
      }
      te <- t(vapply(seq_len(nrow(net_ok)), function(i)
        cor_p(blocks$Transcriptome[as.character(net_ok[[tf_col]][i]), ],
              blocks$Transcriptome[as.character(net_ok[[enz_col]][i]), ]), numeric(2)))
      colnames(te) <- c("r", "p")
      em <- t(vapply(seq_len(nrow(net_ok)), function(i) {
        if (!ok_met[i]) return(c(r = NA_real_, p = NA_real_))
        cor_p(blocks$Transcriptome[as.character(net_ok[[enz_col]][i]), ],
              blocks$Metabolome[as.character(net_ok[[met_col]][i]), ])
      }, numeric(2)))
      colnames(em) <- c("r", "p")
      # deterministic time lag (0..2): shift maximising |Pearson r| between the
      # TF and enzyme time-level means; ties resolved to the smallest lag
      lag_of <- function(x, y) {
        n_tp <- length(time_levels)
        if (n_tp < 4) return(NA_integer_)   # too few time levels for a lag estimate
        xm <- vapply(time_levels, function(tp) mean(x[time_map == tp], na.rm = TRUE), numeric(1))
        ym <- vapply(time_levels, function(tp) mean(y[time_map == tp], na.rm = TRUE), numeric(1))
        lags <- 0:2
        rs <- vapply(lags, function(l) {
          if (l + 3 > n_tp) return(NA_real_)   # require >= 3 overlapping time points
          suppressWarnings(cor(xm[1:(n_tp - l)], ym[(1 + l):n_tp]))
        }, numeric(1))
        if (all(is.na(rs))) return(NA_integer_)
        lags[which.max(abs(rs))]
      }
      tl <- vapply(seq_len(nrow(net_ok)), function(i)
        lag_of(blocks$Transcriptome[as.character(net_ok[[tf_col]][i]), ],
               blocks$Transcriptome[as.character(net_ok[[enz_col]][i]), ]), integer(1))
      cascade_df <- data.frame(
        cascade_id = if ("cascade_id" %in% colnames(net_ok)) as.character(net_ok$cascade_id) else paste0("CASC_", seq_len(nrow(net_ok))),
        TF = as.character(net_ok[[tf_col]]),
        target_enzyme = as.character(net_ok[[enz_col]]),
        metabolite = if (!is.na(met_col)) as.character(net_ok[[met_col]]) else NA_character_,
        correlation_TF_enz = te[, "r"],
        pvalue_TF_enz = te[, "p"],
        correlation_enz_met = em[, "r"],
        pvalue_enz_met = em[, "p"],
        time_lag = tl,
        stringsAsFactors = FALSE)
      cascade_df$padj_TF_enz <- p.adjust(cascade_df$pvalue_TF_enz, method = "BH")
      cascade_df$padj_enz_met <- p.adjust(cascade_df$pvalue_enz_met, method = "BH")
      write.csv(cascade_df, file.path(tab_dir, "regulatory_cascades.csv"), row.names = FALSE)
      cascade_status <- sprintf("%d cascades from real network table", nrow(cascade_df))
      log_msg("  Regulatory cascades computed from the real network — true r values, BH-adjusted p-values")
    }
  }
} else if (Sys.getenv("ALLOW_SYNTHETIC", "0") == "1") {
  cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
  log_msg("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.")
  set.seed(42)   # demo-only branch, explicitly gated by ALLOW_SYNTHETIC=1
  n_cascades <- 20
  cascade_df <- data.frame(
    cascade_id = paste0("CASC_", 1:n_cascades),
    TF = paste0("TF_", sample(1:50, n_cascades)),
    target_enzyme = paste0("ENZ_", sample(1:100, n_cascades)),
    metabolite = paste0("MET_", sample(1:80, n_cascades)),
    # demo values drawn over the full [-1, 1] range — never clipped to COR_THRESH
    correlation_TF_enz = runif(n_cascades, -1, 1),
    correlation_enz_met = runif(n_cascades, -1, 1),
    time_lag = sample(c(0, 1, 2), n_cascades, replace = TRUE),
    stringsAsFactors = FALSE)
  write.csv(cascade_df, file.path(tab_dir, "regulatory_cascades.csv"), row.names = FALSE)
  cascade_status <- "SYNTHETIC demo (ALLOW_SYNTHETIC=1)"
} else {
  note_skipped("skipped: requires real regulatory network table (--regulatory-network) — no fabricated cascades written")
}

# Figure 07 — only drawn when a cascade table exists (real, or gated synthetic demo)
if (!is.null(cascade_df)) {
  cascade_df$lag_f <- factor(ifelse(is.na(cascade_df$time_lag), "n/a", as.character(cascade_df$time_lag)))
  pdf(file.path(fig_dir, "07_Regulatory_Cascades.pdf"), width = 12, height = 8)
  g <- ggplot(cascade_df, aes(correlation_TF_enz, correlation_enz_met,
         color = lag_f, size = ifelse(is.na(cascade_df$time_lag), 2, cascade_df$time_lag + 2))) +
    geom_point(alpha = 0.8) +
    scale_color_manual(values = c("0" = pal[1], "1" = pal[2], "2" = pal[3], "n/a" = "grey60"),
                       name = "Time Lag") +
    labs(title = "TF → Enzyme → Metabolite Regulatory Cascades",
         x = "cor(TF, Enzyme)", y = "cor(Enzyme, Metabolite)") + theme_my()
  print(g)
  dev.off()
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 9: CONSERVED vs DIVERGENT MODULES
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 9: Conserved vs divergent omics modules ━━━")

# Modules = the real joint trajectory clusters from STEP 7; every metric below
# is computed from the measured matrices (no simulated values).
module_stability <- do.call(rbind, lapply(1:n_clusters, function(k) {
  members <- names(cluster_assign)[cluster_assign == k]
  lyrs <- sub("\\|.*$", "", members)
  feats <- sub("^[^|]*\\|", "", members)

  # cross-omics correlation: mean |Pearson r| between profiles of members from
  # different omics blocks (NA when the cluster contains a single omics layer)
  cross_cor <- NA_real_
  if (length(unique(lyrs)) >= 2) {
    cors <- c()
    for (l1 in unique(lyrs)) for (l2 in unique(lyrs)) if (l1 < l2) {
      m1 <- feats[lyrs == l1]; m2 <- feats[lyrs == l2]
      if (!is.null(blocks[[l1]]) && !is.null(blocks[[l2]]) && length(m1) && length(m2)) {
        cors <- c(cors, cor(t(blocks[[l1]][m1, , drop = FALSE]),
                            t(blocks[[l2]][m2, , drop = FALSE])))
      }
    }
    if (length(cors)) cross_cor <- mean(abs(cors), na.rm = TRUE)
    if (!is.finite(cross_cor)) cross_cor <- NA_real_
  }

  # time consistency: mean Pearson r between each member profile and the cluster centroid
  prof <- all_blocks_concat[members, , drop = FALSE]
  centroid <- colMeans(prof, na.rm = TRUE)
  tc <- suppressWarnings(mean(apply(prof, 1, function(x) cor(x, centroid, use = "complete.obs"))))
  if (!is.finite(tc)) tc <- NA_real_

  data.frame(module = paste0("Module_", k), n_features = length(members),
             cross_omics_correlation = cross_cor, time_consistency = tc,
             stringsAsFactors = FALSE)
}))
module_stability$type <- ifelse(is.na(module_stability$cross_omics_correlation), "Single-omics",
  ifelse(module_stability$cross_omics_correlation > 0.7, "Conserved", "Divergent"))
write.csv(module_stability, file.path(tab_dir, "module_stability.csv"), row.names = FALSE)
log_msg(sprintf("Module stability computed for %d real clusters", nrow(module_stability)))

pdf(file.path(fig_dir, "08_Module_Stability.pdf"), width = 8, height = 6)
g <- ggplot(module_stability, aes(cross_omics_correlation, time_consistency,
       color = type, label = module)) + geom_point(size = 4) +
  geom_text(vjust = -1, size = 3) +
  scale_color_manual(values = c(Conserved = pal[1], Divergent = pal[4], "Single-omics" = "grey60")) +
  labs(title = "Conserved vs Divergent Multi-Omics Modules",
       x = "Cross-Omics Correlation", y = "Time Consistency") + theme_my()
print(g)
dev.off()

# ══════════════════════════════════════════════════════════════════════════════
# STEP 10: COMPOSITE 3D REPORT
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 10: Composite 3D report ━━━")

pdf(file.path(OUTPUT, "integration_3d_report.pdf"), width = 14, height = 18)
grid::grid.newpage()
grid::grid.text("3D Multi-Omics Integration Report", y = 0.65,
  gp = grid::gpar(fontsize = 24, col = pal[1], fontface = "bold"))
grid::grid.text("Transcriptome × Metabolome × Proteome", y = 0.58,
  gp = grid::gpar(fontsize = 16, col = "grey40"))
grid::grid.text(paste("Omics blocks:", paste(names(blocks), collapse = ", "),
  "| Samples:", length(common_samples), "| Time points:", length(time_levels)),
  y = 0.51, gp = grid::gpar(fontsize = 11, col = "grey50"))
grid::grid.text(paste("Joint clusters:", n_clusters, "| Regulatory cascades:", cascade_status),
  y = 0.46, gp = grid::gpar(fontsize = 11, col = "grey50"))
grid::grid.text(paste("Pathways:", pathway_status),
  y = 0.42, gp = grid::gpar(fontsize = 11, col = "grey50"))
grid::grid.text(paste("Date:", Sys.Date(), "| Palette:", PALETTE),
  y = 0.37, gp = grid::gpar(fontsize = 10, col = "grey60"))
dev.off()

cat(sprintf("\n═══ 3D MULTI-OMICS INTEGRATION COMPLETE ═══\n  Omics blocks: %s\n  Samples: %d\n  Output: %s\n",
  paste(names(blocks), collapse = ", "), length(common_samples), OUTPUT), file = log_con, append = TRUE)
log_msg("3D Integration finished!")
close(log_con)
