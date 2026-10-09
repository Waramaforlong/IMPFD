#!/usr/bin/env Rscript
# ============================================================================
# stage_heatmaps.R
# Stage-Specific Expression Heatmaps for Fungal Development
#
# Generates: (1) Top DE gene heatmaps per stage transition
#            (2) Stage-specific marker gene heatmaps
#            (3) K-means clustered expression heatmap (all stages)
#
# Input (env vars):
#   MATRIX_CSV  — expression matrix (genes × samples)          [REQUIRED]
#   SAMPLES_CSV — sample table with sample_id + stage columns  [REQUIRED]
#   OUTPUT_DIR  — output directory
#
# Hard-fails when real inputs are missing, unless ALLOW_SYNTHETIC=1 is set
# (demo data only — never use for science).
# ============================================================================

options(warn = 1)
suppressPackageStartupMessages({
  library(pheatmap)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
})

# ── Shared palette / theme definitions ───────────────────────────────────────
.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
.script_dir  <- if (length(.script_file) > 0L) {
  tryCatch(dirname(normalizePath(.script_file[1], mustWork = FALSE)),
           error = function(e) NA_character_)
} else {
  NA_character_
}
.palette_candidates <- character(0)
if (!is.na(.script_dir)) {
  .palette_candidates <- c(
    file.path(dirname(dirname(dirname(.script_dir))), "scripts", "color_palettes.R"),
    file.path(dirname(dirname(.script_dir)), "color_palettes.R")
  )
}
.palette_candidates <- c(.palette_candidates,
                         file.path(getwd(), "scripts", "color_palettes.R"),
                         file.path(getwd(), "color_palettes.R"))
for (.pf in .palette_candidates) {
  if (file.exists(.pf)) { source(.pf); break }
}
# Fallbacks so the script still parses/runs if the shared palette file is absent.
if (!exists("journal_palette")) journal_palette <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488",
  "#F39B7F", "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85",
  "#5D6D7E", "#D4AC0D", "#7D3C98", "#2ECC71", "#E67E22")
if (!exists("color_up"))        color_up        <- "#E64B35"
if (!exists("color_down"))      color_down      <- "#4DBBD5"
if (!exists("color_highlight")) color_highlight <- "#00A087"
if (!exists("color_ns"))        color_ns        <- "#8491B4"
if (!exists("gradient_low"))    gradient_low    <- "#2166AC"
if (!exists("gradient_high"))   gradient_high   <- "#B2182B"
if (!exists("color_border"))    color_border    <- "#2D3047"
if (!exists("color_text"))      color_text      <- "#2D3047"
if (!exists("theme_journal")) {
  theme_journal <- function(base_size = 11) {
    ggplot2::theme_bw(base_size = base_size) +
      ggplot2::theme(
        plot.title        = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.15), hjust = 0.5),
        plot.subtitle     = ggplot2::element_text(size = ggplot2::rel(0.85), hjust = 0.5, colour = "#666666"),
        axis.title        = ggplot2::element_text(face = "bold"),
        axis.text         = ggplot2::element_text(colour = color_text),
        legend.title      = ggplot2::element_text(face = "bold"),
        legend.background = ggplot2::element_rect(fill = "white", colour = "#CCCCCC", linewidth = 0.25),
        panel.border      = ggplot2::element_rect(colour = color_border, fill = NA, linewidth = 0.5),
        panel.grid.major  = ggplot2::element_line(colour = "#ECECEC", linewidth = 0.25),
        panel.grid.minor  = ggplot2::element_blank(),
        strip.background  = ggplot2::element_rect(fill = journal_palette[4], colour = color_border),
        strip.text        = ggplot2::element_text(colour = "white", face = "bold"),
        plot.margin       = ggplot2::margin(8, 8, 8, 8)
      )
  }
}

# Deterministic k-means: Ward-hierarchical initial centres, then Lloyd updates.
# Avoids run-to-run randomness (and any seeding on real data).
deterministic_kmeans <- function(x, k, iter.max = 100) {
  grp <- cutree(hclust(dist(x), method = "ward.D2"), k = k)
  centers <- do.call(rbind, lapply(seq_len(k), function(i) {
    idx <- which(grp == i)
    if (length(idx) == 0L) x[i, , drop = FALSE] else colMeans(x[idx, , drop = FALSE])
  }))
  kmeans(x, centers = centers, iter.max = iter.max)
}

# ── Configuration (env-var interface) ────────────────────────────────────────
mat_csv     <- Sys.getenv("MATRIX_CSV", "")
samples_csv <- Sys.getenv("SAMPLES_CSV", "")
out_dir     <- Sys.getenv("OUTPUT_DIR", ".")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

allow_synth <- Sys.getenv("ALLOW_SYNTHETIC", "0") == "1"
synth_mode <- FALSE

if (!file.exists(mat_csv)) {
  if (!allow_synth) {
    stop("缺少真实输入: expression matrix (MATRIX_CSV) (如需演示数据请设 ALLOW_SYNTHETIC=1)")
  }
  cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
  synth_mode <- TRUE

  # ── Synthetic demo branch (gated) ──────────────────────────────────────────
  n_genes <- 500
  stages <- rep(c("Mycelium","Primordium","YoungFB","MatureFB","Spore"), each = 4)
  n_samp <- length(stages)
  set.seed(88)
  mat <- matrix(rnorm(n_genes * n_samp, mean = 8, sd = 2), nrow = n_genes)
  # Add stage-specific patterns
  for (i in seq_len(n_samp)) {
    s <- which(c("Mycelium","Primordium","YoungFB","MatureFB","Spore") == stages[i])
    mat[, i] <- mat[, i] + rnorm(n_genes, mean = s, sd = 0.8)
  }
  colnames(mat) <- paste0(stages, "_", rep(1:4, 5))
  rownames(mat) <- paste0("Gene", seq_len(n_genes))
  stage_vec <- stages
} else {
  mat <- as.matrix(read.csv(mat_csv, row.names = 1, check.names = FALSE))

  if (!file.exists(samples_csv)) {
    if (!allow_synth) {
      stop("缺少真实输入: sample stage table (SAMPLES_CSV) (如需演示数据请设 ALLOW_SYNTHETIC=1)")
    }
    cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
    synth_mode <- TRUE
    stage_vec <- rep(c("Mycelium","Primordium","YoungFB","MatureFB","Spore"),
                     length.out = ncol(mat))
    names(stage_vec) <- colnames(mat)
  } else {
    samples <- read.csv(samples_csv, stringsAsFactors = FALSE)
    sid_col   <- intersect(c("sample_id","sample","Sample","id"), colnames(samples))[1]
    stage_col <- intersect(c("stage","Stage","condition","group","developmental_stage","tissue"),
                           colnames(samples))[1]
    if (is.na(sid_col) || is.na(stage_col)) {
      stop(sprintf("缺少真实输入: SAMPLES_CSV needs sample-id and stage columns (found: %s) (如需演示数据请设 ALLOW_SYNTHETIC=1)",
                   paste(colnames(samples), collapse = ", ")))
    }
    stage_vec <- setNames(as.character(samples[[stage_col]]), as.character(samples[[sid_col]]))
    shared <- intersect(colnames(mat), names(stage_vec))
    if (length(shared) == 0L) {
      stop("缺少真实输入: no overlap between MATRIX_CSV sample names and SAMPLES_CSV sample ids")
    }
    mat <- mat[, shared, drop = FALSE]
    stage_vec <- stage_vec[shared]
  }
}

# ── 1. Top Variable Genes Heatmap ────────────────────────────────────────────
rv <- apply(mat, 1, var, na.rm = TRUE)
top_var <- head(order(rv, decreasing = TRUE), 200)
mat_var <- mat[top_var, , drop = FALSE]
mat_var_scaled <- t(scale(t(mat_var)))

# Annotation
ann_col <- data.frame(Stage = factor(stage_vec), row.names = colnames(mat))
stage_levels <- levels(ann_col$Stage)
stage_cols <- setNames(rep(journal_palette, length.out = length(stage_levels)), stage_levels)
ann_colors <- list(Stage = stage_cols)

pheatmap(mat_var_scaled, annotation_col = ann_col, annotation_colors = ann_colors,
         show_rownames = FALSE, show_colnames = TRUE,
         color = colorRampPalette(c(gradient_low, "#FFFFFF", gradient_high))(100),
         clustering_method = "ward.D2", scale = "none",
         main = "Top 200 Variable Genes Across Fungal Development",
         filename = file.path(out_dir, "top200_variable_genes.pdf"),
         width = 14, height = 9)

# ── 2. Stage-Specific Marker Genes ──────────────────────────────────────────
# Find genes with highest expression in each stage
stage_means <- matrix(NA, nrow = nrow(mat), ncol = length(stage_levels))
rownames(stage_means) <- rownames(mat)
colnames(stage_means) <- stage_levels
for (i in seq_along(stage_levels)) {
  cols <- colnames(mat)[stage_vec == stage_levels[i]]
  if (length(cols) > 0) {
    stage_means[, i] <- rowMeans(mat[, cols, drop = FALSE], na.rm = TRUE)
  }
}

n_markers_per_stage <- 30
markers <- list()
for (s in stage_levels) {
  s_means <- stage_means[, s]
  other_max <- apply(stage_means[, setdiff(colnames(stage_means), s), drop = FALSE], 1, max, na.rm = TRUE)
  specificity <- s_means - other_max
  top <- head(order(specificity, decreasing = TRUE), n_markers_per_stage)
  markers[[s]] <- rownames(stage_means)[top]
}
all_markers <- unique(unlist(markers))
mat_markers <- mat[all_markers, , drop = FALSE]
mat_markers_scaled <- t(scale(t(mat_markers)))

# Row annotation for which stage each gene marks
gene_stage <- rep(NA, length(all_markers))
names(gene_stage) <- all_markers
for (s in stage_levels) {
  gene_stage[markers[[s]]] <- s
}
ann_row <- data.frame(Marker_For = factor(gene_stage), row.names = all_markers)
ann_row_colors <- list(Marker_For = stage_cols, Stage = stage_cols)

pheatmap(mat_markers_scaled, annotation_col = ann_col, annotation_row = ann_row,
         annotation_colors = ann_colors, show_rownames = TRUE, fontsize_row = 5,
         color = colorRampPalette(c(gradient_low, "#FFFFFF", gradient_high))(100),
         clustering_method = "ward.D2", scale = "none", cluster_rows = TRUE,
         main = "Stage-Specific Marker Genes (Top 30 per Stage)",
         filename = file.path(out_dir, "stage_marker_genes.pdf"),
         width = 14, height = 12)

# ── 3. K-means Clustered Heatmap ────────────────────────────────────────────
k <- max(1L, min(8L, nrow(mat) - 1L))
km <- deterministic_kmeans(t(scale(t(mat))), k)
gene_order <- order(km$cluster)
mat_kmeans <- mat[gene_order, , drop = FALSE]
mat_kmeans_scaled <- t(scale(t(mat_kmeans)))

# Cluster annotation
km_ann <- data.frame(Cluster = factor(km$cluster[gene_order]), row.names = rownames(mat_kmeans))
cluster_cols <- setNames(rep(journal_palette, length.out = k), levels(km_ann$Cluster))
km_colors <- list(Cluster = cluster_cols, Stage = stage_cols)

# Gap rows between clusters
gaps <- which(diff(km$cluster[gene_order]) != 0)

pheatmap(mat_kmeans_scaled, annotation_col = ann_col, annotation_row = km_ann,
         annotation_colors = c(km_colors, ann_colors),
         show_rownames = FALSE, gaps_row = gaps,
         color = colorRampPalette(c(gradient_low, "#FFFFFF", gradient_high))(100),
         clustering_method = "ward.D2", scale = "none",
         main = paste("K-means (k =", k, ") Clustered Expression Heatmap"),
         filename = file.path(out_dir, "kmeans_clustered_heatmap.pdf"),
         width = 14, height = 10)

cat(sprintf("[heatmaps] 3 heatmaps generated — %d markers, k=%d clusters%s\n",
            length(all_markers), k, if (synth_mode) " (SYNTHETIC DEMO)" else ""))
