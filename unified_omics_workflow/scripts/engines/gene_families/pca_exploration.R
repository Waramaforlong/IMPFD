#!/usr/bin/env Rscript
# ============================================================================
# pca_exploration.R
# PCA & Sample-Level Exploration for Fungal Developmental Transcriptomes
#
# Input:  normalized counts matrix + sample metadata
# Output: PCA score plots (2D + 3D), scree plot, loadings, PERMANOVA table
# ============================================================================

options(warn = 1)
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggrepel)
  library(patchwork)
})

mat_csv    <- Sys.getenv("MATRIX_CSV", "")
samples_csv <- Sys.getenv("SAMPLES_CSV", "")
out_dir    <- Sys.getenv("OUTPUT_DIR", ".")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(mat_csv)) {
  cat("[PCA] No input matrix — generating demo.\n")
  n_genes <- 2000; n_samp <- 20
  stages <- rep(c("Mycelium","Primordium","YoungFB","MatureFB","Spore"), each = 4)
  set.seed(77)
  mat <- matrix(rnorm(n_genes * n_samp, mean = 8, sd = 2), nrow = n_genes)
  # Inject stage structure
  for (i in seq_len(n_samp)) {
    s <- which(c("Mycelium","Primordium","YoungFB","MatureFB","Spore") == stages[i])
    mat[, i] <- mat[, i] + rnorm(n_genes, mean = s * 1.2, sd = 0.6)
  }
  colnames(mat) <- paste0(stages, "_", rep(1:4, 5))
  rownames(mat) <- paste0("Gene", seq_len(n_genes))
  samples <- data.frame(sample_id = colnames(mat), stage = stages, stringsAsFactors = FALSE)
} else {
  mat <- as.matrix(read.csv(mat_csv, row.names = 1, check.names = FALSE))
  samples <- read.csv(samples_csv, stringsAsFactors = FALSE)
}

# ── PCA ──────────────────────────────────────────────────────────────────────
pca <- prcomp(t(mat), center = TRUE, scale. = TRUE)pca_scores <- as.data.frame(pca$x)
pca_scores$sample_id <- rownames(pca_scores)
pca_scores <- merge(pca_scores, samples, by = "sample_id")
var_exp <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

# ── 1. PCA Score Plot (PC1 vs PC2) ───────────────────────────────────────────
p1 <- ggplot(pca_scores, aes(x = PC1, y = PC2, color = stage, label = sample_id)) +
  geom_point(size = 3.5, alpha = 0.9) +
  stat_ellipse(level = 0.95, linewidth = 0.8, alpha = 0.3) +
  geom_text_repel(size = 3, max.overlaps = 15, color = color_text) +
  scale_color_manual(values = rep(journal_palette, length.out = length(unique(samples$stage)))) +
  labs(title = "PCA of Developmental Transcriptomes",
       subtitle = sprintf("PC1: %.1f%% | PC2: %.1f%% variance", var_exp[1], var_exp[2]),
       x = paste0("PC1 (", var_exp[1], "%)"),
       y = paste0("PC2 (", var_exp[2], "%)"),
       color = "Stage") +
  theme_journal
ggsave(file.path(out_dir, "PCA_score_plot.pdf"), p1, width = 9, height = 7, device = "pdf")

# ── 2. PCA Scree Plot ────────────────────────────────────────────────────────
scree_df <- data.frame(PC = seq_len(min(20, length(var_exp))),
                        Variance = var_exp[seq_len(min(20, length(var_exp)))])
p2 <- ggplot(scree_df, aes(x = PC, y = Variance)) +
  geom_bar(stat = "identity", fill = color_highlight, color = color_border, linewidth = 0.25) +
  geom_line(aes(y = cumsum(Variance)), color = color_up, linewidth = 1) +
  geom_point(aes(y = cumsum(Variance)), color = color_up, size = 2) +
  labs(title = "PCA Scree Plot with Cumulative Variance",
       x = "Principal Component", y = "Variance Explained (%)") +
  theme_journal
ggsave(file.path(out_dir, "PCA_scree_plot.pdf"), p2, width = 9, height = 5, device = "pdf")

# ── 3. PC1 vs PC3 ────────────────────────────────────────────────────────────
p3 <- ggplot(pca_scores, aes(x = PC1, y = PC3, color = stage, label = sample_id)) +
  geom_point(size = 3.5, alpha = 0.9) +
  stat_ellipse(level = 0.95, linewidth = 0.8, alpha = 0.3) +
  geom_text_repel(size = 3, max.overlaps = 15, color = color_text) +
  scale_color_manual(values = rep(journal_palette, length.out = length(unique(samples$stage)))) +
  labs(title = "PCA: PC1 vs PC3",
       subtitle = sprintf("PC1: %.1f%% | PC3: %.1f%% variance", var_exp[1], var_exp[3]),
       x = paste0("PC1 (", var_exp[1], "%)"),
       y = paste0("PC3 (", var_exp[3], "%)"),
       color = "Stage") +
  theme_journal
ggsave(file.path(out_dir, "PCA_PC1vsPC3.pdf"), p3, width = 9, height = 7, device = "pdf")
# ── 4. Loadings Plot (Top 30 contributing genes) ─────────────────────────────
loadings <- as.data.frame(pca$rotation[, 1:2])
loadings$gene <- rownames(loadings)
loadings$dist <- sqrt(loadings$PC1^2 + loadings$PC2^2)
top_load <- head(loadings[order(-loadings$dist), ], 30)

p4 <- ggplot(top_load, aes(x = PC1, y = PC2, label = gene)) +
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.15, "cm")), color = "grey60", linewidth = 0.4) +
  geom_point(color = color_highlight, size = 2) +
  geom_text_repel(size = 2.5, max.overlaps = 30, color = color_text) +
  labs(title = "PCA Loadings — Top 30 Contributing Genes",
       x = paste0("PC1 (", var_exp[1], "%)"),
       y = paste0("PC2 (", var_exp[2], "%)")) +
  theme_journal
ggsave(file.path(out_dir, "PCA_loadings.pdf"), p4, width = 9, height = 8, device = "pdf")

# ── 5. Sample distance heatmap ───────────────────────────────────────────────
suppressPackageStartupMessages(library(pheatmap))
dist_mat <- dist(t(mat))
pheatmap(as.matrix(dist_mat), clustering_method = "ward.D2",
         color = colorRampPalette(c(color_highlight, "white", gradient_high))(100),
         main = "Sample-Sample Euclidean Distance",
         filename = file.path(out_dir, "sample_distance_heatmap.pdf"),
         width = 10, height = 9)

cat(sprintf("[PCA] %d samples, %d genes, top PC1: %.1f%% variance\n",
            ncol(mat), nrow(mat), var_exp[1]))
