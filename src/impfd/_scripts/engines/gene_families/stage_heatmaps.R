#!/usr/bin/env Rscript
# ============================================================================
# stage_heatmaps.R
# Stage-Specific Expression Heatmaps for Fungal Development
#
# Generates: (1) Top DE gene heatmaps per stage transition
#            (2) Stage-specific marker gene heatmaps
#            (3) K-means clustered expression heatmap (all stages)
# ============================================================================

options(warn = 1)
suppressPackageStartupMessages({
  library(pheatmap)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
})

mat_csv    <- Sys.getenv("MATRIX_CSV", "")
samples_csv <- Sys.getenv("SAMPLES_CSV", "")
out_dir    <- Sys.getenv("OUTPUT_DIR", ".")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(mat_csv)) {
  cat("[heatmaps] No input matrix — generating demo.\n")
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
  samples <- read.csv(samples_csv, stringsAsFactors = FALSE)
  stage_vec <- samples$stage
  names(stage_vec) <- samples$sample_id
  shared <- intersect(colnames(mat), names(stage_vec))  mat <- mat[, shared, drop = FALSE]
  stage_vec <- stage_vec[shared]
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
}all_markers <- unique(unlist(markers))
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
set.seed(42)
k <- min(8, nrow(mat) - 1)
km <- kmeans(t(scale(t(mat))), centers = k, nstart = 25)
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
cat(sprintf("[heatmaps] 3 heatmaps generated — %d markers, k=%d clusters\n",
            length(all_markers), k))
