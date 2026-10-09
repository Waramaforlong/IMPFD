#!/usr/bin/env Rscript
# ============================================================================
# pca_exploration.R
# PCA & Sample-Level Exploration for Fungal Developmental Transcriptomes
#
# Input (env vars):
#   MATRIX_CSV  — expression matrix (genes × samples)          [REQUIRED]
#   SAMPLES_CSV — sample table with sample_id + stage columns  [REQUIRED]
#   OUTPUT_DIR  — output directory
# Output: PCA score plots (2D), scree plot, loadings, sample-distance heatmap
#
# Hard-fails when real inputs are missing, unless ALLOW_SYNTHETIC=1 is set
# (demo data only — never use for science).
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

  if (!file.exists(samples_csv)) {
    if (!allow_synth) {
      stop("缺少真实输入: sample stage table (SAMPLES_CSV) (如需演示数据请设 ALLOW_SYNTHETIC=1)")
    }
    cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
    synth_mode <- TRUE
    samples <- data.frame(sample_id = colnames(mat),
                          stage = rep(c("Mycelium","Primordium","YoungFB","MatureFB","Spore"),
                                      length.out = ncol(mat)),
                          stringsAsFactors = FALSE)
  } else {
    samples <- read.csv(samples_csv, stringsAsFactors = FALSE)
    sid_col   <- intersect(c("sample_id","sample","Sample","id"), colnames(samples))[1]
    stage_col <- intersect(c("stage","Stage","condition","group","developmental_stage","tissue"),
                           colnames(samples))[1]
    if (is.na(sid_col) || is.na(stage_col)) {
      stop(sprintf("缺少真实输入: SAMPLES_CSV needs sample-id and stage columns (found: %s) (如需演示数据请设 ALLOW_SYNTHETIC=1)",
                   paste(colnames(samples), collapse = ", ")))
    }
    samples <- data.frame(sample_id = as.character(samples[[sid_col]]),
                          stage     = as.character(samples[[stage_col]]),
                          stringsAsFactors = FALSE)
  }
}

# ── PCA ──────────────────────────────────────────────────────────────────────
pca <- prcomp(t(mat), center = TRUE, scale. = TRUE)
pca_scores <- as.data.frame(pca$x)
pca_scores$sample_id <- rownames(pca_scores)
pca_scores <- merge(pca_scores, samples, by = "sample_id")
if (nrow(pca_scores) == 0L) {
  stop("缺少真实输入: no overlap between MATRIX_CSV sample names and SAMPLES_CSV sample ids")
}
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
  theme_journal()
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
  theme_journal()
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
  theme_journal()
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
  theme_journal()
ggsave(file.path(out_dir, "PCA_loadings.pdf"), p4, width = 9, height = 8, device = "pdf")

# ── 5. Sample distance heatmap ───────────────────────────────────────────────
suppressPackageStartupMessages(library(pheatmap))
dist_mat <- dist(t(mat))
pheatmap(as.matrix(dist_mat), clustering_method = "ward.D2",
         color = colorRampPalette(c(color_highlight, "white", gradient_high))(100),
         main = "Sample-Sample Euclidean Distance",
         filename = file.path(out_dir, "sample_distance_heatmap.pdf"),
         width = 10, height = 9)

cat(sprintf("[PCA] %d samples, %d genes, top PC1: %.1f%% variance%s\n",
            ncol(mat), nrow(mat), var_exp[1],
            if (synth_mode) " (SYNTHETIC DEMO)" else ""))
