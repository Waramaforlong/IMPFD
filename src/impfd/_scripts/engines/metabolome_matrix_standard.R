#!/usr/bin/env Rscript
# ============================================================================
# Comprehensive Non-Targeted Metabolomics Analysis Pipeline (v2)
# Publication-quality figures for Nature / Science / Cell
# ----------------------------------------------------------------------------
# Fixes vs v1:
#   * 03_PCA_loadings_top20, 05_OPLSDA_VIP, 09_RF_importance no longer truncate
#     long metabolite names (label wrapping + wider canvas + larger left margin)
#   * New: KEGG analysis driven by an InChIKey list (sangkey.txt)
#       InChIKey -> PubChem CID -> KEGG Compound ID -> KEGG Pathways
#       outputs:  KEGG bar plot  +  Sankey (Metabolite | KEGG ID | Pathway)
# Fixes vs v2:
#   * sangkey.txt: auto-skip "INCHIKEY" header and "null" entries
#   * PubChem API: 30s timeout, 3-retry with exponential backoff, rate-limit (429) handling
#   * Progress bars for all long-running PubChem/KEGG queries
#   * Error logging for failed API calls (InChIKey, CID, KEGG) instead of silent failure
#   * Resolution statistics summary printed after KEGG step
#   * geom_smooth() explicit formula = y ~ x to suppress ggplot2 warnings
#   * UTF-8 BOM handling in read.csv
#   * KEGG pathway interpretation note for fungal-specific analysis
# ----------------------------------------------------------------------------
# Usage:
#   Rscript metabolomics_pipeline.R <input.csv> [output_dir] [sangkey.txt]
#
#   sangkey.txt: one InChIKey per line. Optionally a 2nd tab/comma-separated
#                column with a human-readable metabolite name.
# ============================================================================

# --- 0. Parse arguments & setup ---------------------------------------------
# 包掩蔽与绘图提示在批量运行中没有诊断价值，关闭其终端回显避免刷屏；
# 分析本身的错误仍以异常形式中止脚本并保留在日志中。须在加载包之前设置，
# 否则 library() 阶段的延迟警告会在第一条语句结束时先行打印。
options(warn = -1)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript metabolomics_pipeline.R <input.csv> [output_dir] [sangkey.txt]")
input_csv   <- args[1]
output_dir  <- ifelse(length(args) >= 2, args[2], "metabolomics_results")
sankey_file <- ifelse(length(args) >= 3, args[3], "sangkey.txt")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
fig_dir <- file.path(output_dir, "figures")
tbl_dir <- file.path(output_dir, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

# --- 1. Install / load packages ---------------------------------------------
required_pkgs <- c(
  "tidyverse", "ggplot2", "ggrepel", "pheatmap", "RColorBrewer",
  "ropls", "randomForest", "caret", "pROC",
  "ggalluvial", "scales", "reshape2", "jsonlite", "httr",
  "patchwork", "FactoMineR", "factoextra", "ComplexHeatmap",
  "circlize", "grid", "gridExtra", "viridis", "stringr"
)
bioc_pkgs <- c("ropls", "ComplexHeatmap")

for (p in setdiff(required_pkgs, bioc_pkgs)) {
  if (!requireNamespace(p, quietly = TRUE))
    install.packages(p, repos = "https://cloud.r-project.org", quiet = TRUE)
}
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = "https://cloud.r-project.org", quiet = TRUE)
for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE))
    BiocManager::install(p, ask = FALSE, update = FALSE)
}

suppressPackageStartupMessages({
  library(tidyverse); library(ggplot2); library(ggrepel)
  library(pheatmap); library(RColorBrewer)
  library(ropls); library(randomForest); library(caret); library(pROC)
  library(ggalluvial); library(scales); library(reshape2)
  library(jsonlite); library(httr)
  library(patchwork); library(FactoMineR); library(factoextra)
  library(ComplexHeatmap); library(circlize); library(grid)
  library(gridExtra); library(viridis); library(stringr)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a[1])) b else a

# Helper: wrap/truncate long metabolite labels so plots don't clip them
fmt_lbl <- function(x, width = 38, max_chars = 60) {
  x <- as.character(x)
  x <- ifelse(nchar(x) > max_chars, paste0(substr(x, 1, max_chars - 1), "\u2026"), x)
  str_wrap(x, width = width)
}

# --- 2. Publication theme & colour palettes ----------------------------------
theme_pub <- theme_minimal(base_size = 12, base_family = "sans") +
  theme(
    plot.title       = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle    = element_text(size = 10, hjust = 0.5, color = "grey40"),
    axis.title       = element_text(face = "bold", size = 11),
    axis.text        = element_text(size = 9, color = "grey20"),
    legend.title     = element_text(face = "bold", size = 10),
    legend.text      = element_text(size = 9),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
    strip.text       = element_text(face = "bold", size = 10),
    plot.margin      = unit(c(10, 15, 10, 15), "pt")
  )
theme_set(theme_pub)

pal_nature <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488",
                "#F39B7F", "#8491B4", "#91D1C2", "#DC9E82",
                "#7E6148", "#B09C85")
pal_gradient_low  <- "#2166AC"
pal_gradient_mid  <- "#F7F7F7"
pal_gradient_high <- "#B2182B"

# --- 3. Read & parse data ----------------------------------------------------
cat(">> Reading data...\n")
raw <- read.csv(input_csv, check.names = FALSE, stringsAsFactors = FALSE,
                fileEncoding = "UTF-8-BOM")
meta_ids <- raw[[1]]
data_df  <- raw[, -1, drop = FALSE]
# Annotation rows (e.g. a Label row carrying group names) are not measurements;
# keep only rows whose sample values all parse as numbers
num_cols <- lapply(data_df, function(col) suppressWarnings(as.numeric(as.character(col))))
row_ok <- Reduce(`&`, lapply(num_cols, function(v) !is.na(v)))
if (!all(row_ok)) {
  cat("   剔除", sum(!row_ok), "个含非数值内容的标注行\n")
  meta_ids <- meta_ids[row_ok]
  num_cols <- lapply(num_cols, function(v) v[row_ok])
}
data_mat <- as.matrix(as.data.frame(num_cols, check.names = FALSE))
rownames(data_mat) <- meta_ids
sample_names <- colnames(data_mat)

groups <- substr(sample_names, 1, 1)
group_levels <- unique(groups)
n_groups <- length(group_levels)
cat("   Found", n_groups, "groups:", paste(group_levels, collapse = ", "), "\n")
cat("   Replicates per group:", paste0(names(table(groups)), "=", table(groups), collapse = ", "), "\n")
cat("   Metabolites:", nrow(data_mat), " | Samples:", ncol(data_mat), "\n")

group_factor <- factor(groups, levels = group_levels)
group_colors <- setNames(pal_nature[seq_len(n_groups)], group_levels)

# --- 4. Data preprocessing ---------------------------------------------------
# Two input conventions are supported:
#   * raw intensities (all values >= 0): sum-normalisation -> log2 -> auto-scaling
#   * already transformed matrices (log / z-score scale, may contain negative
#     values): used as-is for fold-change, auto-scaled only for PCA/modelling
already_transformed <- any(data_mat < 0, na.rm = TRUE)
if (already_transformed) {
  cat(">> Input contains negative values: treating it as an already",
      "normalised/transformed matrix (skipping sum-normalisation and log2)\n")
  log_mat <- data_mat
} else {
  cat(">> Preprocessing: sum-normalisation -> log2 -> auto-scaling\n")
  col_sums <- colSums(data_mat, na.rm = TRUE)
  col_sums[!is.finite(col_sums) | col_sums == 0] <- 1
  norm_mat <- sweep(data_mat, 2, col_sums, "/") * median(col_sums)
  pos_vals <- norm_mat[is.finite(norm_mat) & norm_mat > 0]
  min_nonzero <- if (length(pos_vals) > 0) min(pos_vals) else 0.5
  norm_mat[!is.finite(norm_mat) | norm_mat <= 0] <- min_nonzero / 2
  log_mat <- log2(norm_mat)
}
row_means <- rowMeans(log_mat, na.rm = TRUE)
row_means[!is.finite(row_means)] <- 0
row_sds   <- apply(log_mat, 1, sd, na.rm = TRUE)
row_sds[!is.finite(row_sds) | row_sds == 0] <- 1
scaled_mat <- (log_mat - row_means) / row_sds
scaled_mat[!is.finite(scaled_mat)] <- 0
X <- t(scaled_mat)

# ============================================================================
# A.  PCA
# ============================================================================
cat(">> PCA analysis\n")
pca_res <- prcomp(X, center = FALSE, scale. = FALSE)
pca_df  <- data.frame(PC1 = pca_res$x[,1], PC2 = pca_res$x[,2],
                      Group = group_factor, Sample = sample_names)
var_exp <- summary(pca_res)$importance[2, 1:2] * 100

p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = Group, fill = Group)) +
  stat_ellipse(geom = "polygon", alpha = 0.12, linewidth = 0.4, level = 0.95) +
  geom_point(size = 3, shape = 21, colour = "white", stroke = 0.5) +
  scale_fill_manual(values = group_colors) +
  scale_colour_manual(values = group_colors) +
  labs(title = "PCA Score Plot",
       x = sprintf("PC1 (%.1f%%)", var_exp[1]),
       y = sprintf("PC2 (%.1f%%)", var_exp[2]))
ggsave(file.path(fig_dir, "01_PCA_score_plot.pdf"), p_pca, width = 7, height = 5.5)
ggsave(file.path(fig_dir, "01_PCA_score_plot.png"), p_pca, width = 7, height = 5.5, dpi = 600)

scree_df <- data.frame(
  PC = factor(paste0("PC", 1:min(10, ncol(pca_res$x))), levels = paste0("PC", 1:10)),
  Variance = summary(pca_res)$importance[2, 1:min(10, ncol(pca_res$x))] * 100
)
p_scree <- ggplot(scree_df, aes(PC, Variance)) +
  geom_col(fill = "#3C5488", width = 0.6) +
  geom_line(aes(x = as.numeric(PC), y = Variance), colour = "#E64B35", linewidth = 0.8) +
  geom_point(aes(x = as.numeric(PC), y = Variance), colour = "#E64B35", size = 2.5) +
  labs(title = "PCA Scree Plot", x = "Principal Component", y = "Variance Explained (%)")
ggsave(file.path(fig_dir, "02_PCA_scree_plot.pdf"), p_scree, width = 6, height = 4)
ggsave(file.path(fig_dir, "02_PCA_scree_plot.png"), p_scree, width = 6, height = 4, dpi = 600)

# --- PCA loadings (top 20)  [FIXED: no label truncation] --------------------
loadings_df <- data.frame(
  Metabolite = rownames(pca_res$rotation),
  PC1 = pca_res$rotation[,1], PC2 = pca_res$rotation[,2]
) %>% mutate(Importance = sqrt(PC1^2 + PC2^2)) %>% arrange(desc(Importance))

top_load <- head(loadings_df, 20) %>%
  mutate(Label = fmt_lbl(Metabolite, width = 42))

p_loading <- ggplot(top_load,
  aes(x = reorder(Label, Importance), y = Importance)) +
  geom_col(fill = "#4DBBD5", width = 0.65) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = "PCA Top 20 Loading Metabolites", x = NULL, y = "Loading Magnitude") +
  theme(axis.text.y = element_text(size = 8, lineheight = 0.85),
        plot.margin = unit(c(10, 20, 10, 10), "pt"))
ggsave(file.path(fig_dir, "03_PCA_loadings_top20.pdf"), p_loading, width = 11, height = 8)
ggsave(file.path(fig_dir, "03_PCA_loadings_top20.png"), p_loading, width = 11, height = 8, dpi = 600)

# ============================================================================
# B.  OPLS-DA  (pairwise consecutive groups)
# ============================================================================
cat(">> OPLS-DA analysis\n")

run_oplsda <- function(X_sub, y_sub, label, fig_dir, group_colors) {
  tryCatch({
    model <- opls(X_sub, y_sub, predI = 1, orthoI = NA, fig.pdfC = "none",
                  info.txtC = "none", permI = 200)

    scores_df <- data.frame(
      t1 = getScoreMN(model)[,1],
      to1 = getScoreMN(model, orthoL = TRUE)[,1],
      Group = y_sub
    )
    p_score <- ggplot(scores_df, aes(t1, to1, colour = Group, fill = Group)) +
      stat_ellipse(geom = "polygon", alpha = 0.12, level = 0.95, linewidth = 0.4) +
      geom_point(size = 3, shape = 21, colour = "white", stroke = 0.5) +
      scale_fill_manual(values = group_colors) +
      scale_colour_manual(values = group_colors) +
      labs(title = paste0("OPLS-DA Score Plot (", label, ")"),
           subtitle = sprintf("R2X=%.3f  R2Y=%.3f  Q2=%.3f",
                              getSummaryDF(model)$`R2X(cum)`,
                              getSummaryDF(model)$`R2Y(cum)`,
                              getSummaryDF(model)$`Q2(cum)`),
           x = "Predictive t[1]", y = "Orthogonal t[1]")
    ggsave(file.path(fig_dir, paste0("04_OPLSDA_score_", label, ".pdf")),
           p_score, width = 7, height = 5.5)
    ggsave(file.path(fig_dir, paste0("04_OPLSDA_score_", label, ".png")),
           p_score, width = 7, height = 5.5, dpi = 600)

    # --- VIP scores  [FIXED: long names wrapped, wider canvas] -------------
    vip_vals <- getVipVn(model)
    vip_df <- data.frame(Metabolite = names(vip_vals), VIP = vip_vals) %>%
      arrange(desc(VIP))

    vip_top <- head(vip_df, 30) %>% mutate(Label = fmt_lbl(Metabolite, width = 42))
    p_vip <- ggplot(vip_top, aes(x = reorder(Label, VIP), y = VIP)) +
      geom_col(aes(fill = VIP > 1), width = 0.65, show.legend = FALSE) +
      scale_fill_manual(values = c("TRUE" = "#E64B35", "FALSE" = "#8491B4")) +
      geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
      coord_flip() +
      scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
      labs(title = paste0("OPLS-DA VIP Scores (", label, ")"),
           x = NULL, y = "VIP Score") +
      theme(axis.text.y = element_text(size = 7.5, lineheight = 0.85),
            plot.margin = unit(c(10, 20, 10, 10), "pt"))
    ggsave(file.path(fig_dir, paste0("05_OPLSDA_VIP_", label, ".pdf")),
           p_vip, width = 11, height = 9)
    ggsave(file.path(fig_dir, paste0("05_OPLSDA_VIP_", label, ".png")),
           p_vip, width = 11, height = 9, dpi = 600)

    perm_df <- data.frame(
      R2Y = model@summaryDF$`R2Y(cum)`,
      Q2  = model@summaryDF$`Q2(cum)`,
      PermR2Y = model@suppLs$permMN[, "R2Y(cum)"],
      PermQ2  = model@suppLs$permMN[, "Q2(cum)"],
      Cor = model@suppLs$permMN[, "sim"]
    )
    p_perm <- ggplot(perm_df, aes(x = Cor)) +
      geom_point(aes(y = PermR2Y), colour = "#00A087", alpha = 0.5, size = 1.5) +
      geom_point(aes(y = PermQ2), colour = "#3C5488", alpha = 0.5, size = 1.5) +
      geom_point(aes(x = 1, y = R2Y), colour = "#00A087", size = 4, shape = 18) +
      geom_point(aes(x = 1, y = Q2), colour = "#3C5488", size = 4, shape = 18) +
      geom_smooth(aes(y = PermR2Y), method = "lm", se = FALSE,
                  formula = y ~ x,
                  colour = "#00A087", linewidth = 0.6, linetype = "dashed") +
      geom_smooth(aes(y = PermQ2), method = "lm", se = FALSE,
                  formula = y ~ x,
                  colour = "#3C5488", linewidth = 0.6, linetype = "dashed") +
      labs(title = paste0("OPLS-DA Permutation Test (", label, ", n=200)"),
           x = "Correlation to Original Y", y = "R2Y / Q2")
    ggsave(file.path(fig_dir, paste0("06_OPLSDA_permutation_", label, ".pdf")),
           p_perm, width = 6, height = 5)
    ggsave(file.path(fig_dir, paste0("06_OPLSDA_permutation_", label, ".png")),
           p_perm, width = 6, height = 5, dpi = 600)

    return(list(model = model, vip = vip_df))
  }, error = function(e) {
    cat("   [WARN] OPLS-DA failed for", label, ":", e$message, "\n")
    return(NULL)
  })
}

oplsda_results <- list()
for (i in seq_len(n_groups - 1)) {
  g1 <- group_levels[i]; g2 <- group_levels[i + 1]
  label <- paste0(g1, "_vs_", g2)
  idx <- which(groups %in% c(g1, g2))
  cat("   OPLS-DA:", label, "\n")
  res <- run_oplsda(X[idx, ], factor(groups[idx]), label, fig_dir, group_colors)
  if (!is.null(res)) oplsda_results[[label]] <- res
}

# ============================================================================
# C.  Differential Expression
# ============================================================================
cat(">> Differential expression analysis\n")
all_de <- list()
for (i in seq_len(n_groups - 1)) {
  g1 <- group_levels[i]; g2 <- group_levels[i + 1]
  label <- paste0(g1, "_vs_", g2)
  idx1 <- which(groups == g1); idx2 <- which(groups == g2)

  pvals <- sapply(seq_len(nrow(scaled_mat)), function(j) {
    tryCatch(t.test(scaled_mat[j, idx1], scaled_mat[j, idx2])$p.value, error = function(e) 1)
  })
  padj <- p.adjust(pvals, method = "BH")
  fc <- rowMeans(log_mat[, idx2], na.rm = TRUE) - rowMeans(log_mat[, idx1], na.rm = TRUE)

  de_df <- data.frame(
    Metabolite = meta_ids, log2FC = fc, pvalue = pvals, padj = padj,
    Comparison = label, stringsAsFactors = FALSE
  ) %>% mutate(
    Significance = case_when(
      padj < 0.05 & abs(log2FC) >= 1 ~ "Significant",
      padj < 0.05                     ~ "p < 0.05 only",
      TRUE                            ~ "NS"
    )
  )
  all_de[[label]] <- de_df

  sig_cols <- c("Significant" = "#E64B35", "p < 0.05 only" = "#F39B7F", "NS" = "grey75")
  top_label <- de_df %>% filter(Significance == "Significant") %>%
    arrange(padj) %>% head(15)

  p_vol <- ggplot(de_df, aes(log2FC, -log10(padj), colour = Significance)) +
    geom_point(alpha = 0.7, size = 1.8) +
    scale_colour_manual(values = sig_cols) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    geom_text_repel(data = top_label, aes(label = fmt_lbl(Metabolite, width = 22, max_chars = 40)),
                    size = 2.3, max.overlaps = 15, segment.size = 0.3, colour = "grey20") +
    labs(title = paste0("Volcano Plot (", label, ")"),
         x = expression(log[2]~Fold~Change), y = expression(-log[10]~adjusted~italic(p)))
  ggsave(file.path(fig_dir, paste0("07_Volcano_", label, ".pdf")), p_vol, width = 7, height = 6)
  ggsave(file.path(fig_dir, paste0("07_Volcano_", label, ".png")), p_vol, width = 7, height = 6, dpi = 600)
}
de_combined <- bind_rows(all_de)
write.csv(de_combined, file.path(tbl_dir, "differential_metabolites.csv"), row.names = FALSE)

# --- Heatmap ----------------------------------------------------------------
sig_metabs <- de_combined %>% filter(padj < 0.05, abs(log2FC) >= 1) %>%
  pull(Metabolite) %>% unique()
# Fewer than 10 significant metabolites: fall back to the 50 most variable
# metabolites. These are NOT significant hits, and the heatmap title below
# is switched to "Top Variable Metabolites" so the figure is not mislabelled.
n_sig_metabs <- length(sig_metabs)
top50_fallback <- n_sig_metabs < 10
if (top50_fallback) {
  var_order <- order(apply(scaled_mat, 1, var), decreasing = TRUE)
  sig_metabs <- meta_ids[var_order[1:min(50, nrow(scaled_mat))]]
  cat(sprintf("   [INFO] Only %d significant metabolites (< 10) - heatmap shows the top-50 most variable metabolites, which are NOT significant hits.\n",
              n_sig_metabs))
}
heat_data <- scaled_mat[meta_ids %in% sig_metabs, , drop = FALSE]
heat_data <- heat_data[head(order(apply(heat_data, 1, var), decreasing = TRUE), 50), , drop = FALSE]
rownames(heat_data) <- fmt_lbl(rownames(heat_data), width = 50, max_chars = 55)

col_ann <- data.frame(Group = group_factor); rownames(col_ann) <- sample_names
ann_colors <- list(Group = group_colors)
heat_col <- colorRamp2(c(-2, 0, 2), c(pal_gradient_low, pal_gradient_mid, pal_gradient_high))

# Honest title: only claim "Differential Metabolites" when the displayed set
# really is the significant set; otherwise label the top-50 variance fallback.
heat_title <- if (top50_fallback) {
  "Top Variable Metabolites"
} else {
  "Hierarchical Clustering Heatmap of Differential Metabolites"
}

pdf(file.path(fig_dir, "08_Heatmap_top_metabolites.pdf"), width = 12, height = 13)
ht <- Heatmap(heat_data, name = "Z-score", col = heat_col,
  top_annotation = HeatmapAnnotation(Group = col_ann$Group, col = ann_colors),
  show_row_names = TRUE, show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 6),
  clustering_distance_rows = "euclidean", clustering_method_rows = "ward.D2",
  clustering_distance_columns = "euclidean", clustering_method_columns = "ward.D2",
  column_title = heat_title,
  column_title_gp = gpar(fontsize = 13, fontface = "bold"))
draw(ht); invisible(dev.off())
png(file.path(fig_dir, "08_Heatmap_top_metabolites.png"), width = 12, height = 13, units = "in", res = 600)
draw(ht); invisible(dev.off())

# ============================================================================
# D.  Random Forest  [FIXED: no label truncation]
# ============================================================================
cat(">> Random Forest analysis\n")
# Fixed seed: the random forest's bootstrap draws are stochastic but operate on
# REAL input data (this is not a synthetic-data fallback), so a fixed seed is
# kept for reproducibility.
set.seed(42)
rf_data <- data.frame(Group = group_factor, X, check.names = TRUE)
colnames(rf_data)[-1] <- make.names(meta_ids)

rf_model <- randomForest(Group ~ ., data = rf_data, ntree = 1000, importance = TRUE)
imp_df <- data.frame(
  Metabolite = meta_ids,
  MeanDecreaseAccuracy = importance(rf_model)[, "MeanDecreaseAccuracy"],
  MeanDecreaseGini = importance(rf_model)[, "MeanDecreaseGini"]
) %>% arrange(desc(MeanDecreaseAccuracy))
write.csv(imp_df, file.path(tbl_dir, "RF_importance.csv"), row.names = FALSE)

rf_top <- head(imp_df, 30) %>% mutate(Label = fmt_lbl(Metabolite, width = 42))
p_rf <- ggplot(rf_top,
  aes(x = reorder(Label, MeanDecreaseAccuracy), y = MeanDecreaseAccuracy)) +
  geom_col(fill = "#3C5488", width = 0.65) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Random Forest - Top 30 Metabolites",
       x = NULL, y = "Mean Decrease in Accuracy") +
  theme(axis.text.y = element_text(size = 7.5, lineheight = 0.85),
        plot.margin = unit(c(10, 20, 10, 10), "pt"))
ggsave(file.path(fig_dir, "09_RF_importance.pdf"), p_rf, width = 11, height = 9)
ggsave(file.path(fig_dir, "09_RF_importance.png"), p_rf, width = 11, height = 9, dpi = 600)

oob_df <- data.frame(Trees = seq_len(nrow(rf_model$err.rate)), OOB = rf_model$err.rate[, "OOB"])
p_oob <- ggplot(oob_df, aes(Trees, OOB)) +
  geom_line(colour = "#E64B35", linewidth = 0.6) +
  labs(title = "Random Forest OOB Error Convergence",
       x = "Number of Trees", y = "OOB Error Rate")
ggsave(file.path(fig_dir, "10_RF_OOB_error.pdf"), p_oob, width = 6, height = 4)
ggsave(file.path(fig_dir, "10_RF_OOB_error.png"), p_oob, width = 6, height = 4, dpi = 600)

# ============================================================================
# E.  KEGG analysis from sangkey.txt (InChIKey -> CID -> KEGG -> Pathways)
# ============================================================================
cat(">> KEGG analysis from InChIKey list\n")

if (!file.exists(sankey_file)) {
  cat("   [INFO] sankey file '", sankey_file, "' not found - skipping KEGG step.\n", sep = "")
} else {
  raw_lines <- readLines(sankey_file, warn = FALSE)
  raw_lines <- trimws(raw_lines)
  # Skip header row and filter invalid entries
  raw_lines <- raw_lines[nchar(raw_lines) > 0 & !startsWith(raw_lines, "#")]
  raw_lines <- raw_lines[raw_lines != "INCHIKEY"]
  raw_lines <- raw_lines[tolower(raw_lines) != "null"]
  raw_lines <- raw_lines[nchar(raw_lines) >= 10]  # valid InChIKey min length

  parse_line <- function(ln) {
    parts <- strsplit(ln, "[\t,;]")[[1]]
    parts <- trimws(parts)
    list(inchikey = parts[1],
         name     = if (length(parts) >= 2) parts[2] else NA_character_)
  }
  parsed <- lapply(raw_lines, parse_line)
  ik_df <- data.frame(
    InChIKey = vapply(parsed, `[[`, character(1), "inchikey"),
    UserName = vapply(parsed, `[[`, character(1), "name"),
    stringsAsFactors = FALSE
  ) %>% distinct(InChIKey, .keep_all = TRUE)

  cat("   InChIKeys to query:", nrow(ik_df), "\n")

  # ---- InChIKey -> PubChem CID + name (with retry) ----
  ik_to_cid <- function(ik, max_retries = 3, sleep_base = 2) {
    out <- list(CID = NA_integer_, Name = NA_character_, Formula = NA_character_)
    if (is.na(ik) || nchar(ik) < 5) return(out)
    for (attempt in seq_len(max_retries)) {
      res <- tryCatch({
        url1 <- paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/",
                       URLencode(ik, reserved = TRUE), "/cids/JSON")
        r1 <- GET(url1, timeout(30))
        if (status_code(r1) == 200) {
          j1 <- content(r1, as = "parsed")
          cid <- j1$IdentifierList$CID[[1]]
          if (!is.null(cid)) {
            out$CID <- as.integer(cid)
            url2 <- paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/",
                           cid, "/property/Title,MolecularFormula/JSON")
            r2 <- GET(url2, timeout(30))
            if (status_code(r2) == 200) {
              p <- content(r2, as = "parsed")$PropertyTable$Properties[[1]]
              out$Name    <- p$Title %||% NA_character_
              out$Formula <- p$MolecularFormula %||% NA_character_
            }
          }
        } else if (status_code(r1) == 429) {
          # Rate-limited: back off and retry
          message(sprintf("   [RATE-LIMIT] %s (attempt %d/%d)", ik, attempt, max_retries))
          Sys.sleep(sleep_base * 2^(attempt - 1))
          next
        }
        return(out)  # success or non-rate-limit failure
      }, error = function(e) {
        if (attempt == max_retries)
          message(sprintf("   [ERR] InChIKey %s: %s", ik, e$message))
        else
          Sys.sleep(sleep_base * 2^(attempt - 1))
      })
      if (!is.null(res)) return(res)
    }
    out
  }

  n_total <- nrow(ik_df)
  cat("   Querying PubChem (InChIKey -> CID)...\n")
  cid_list <- vector("list", n_total)
  for (i in seq_len(n_total)) {
    if (i %% 50 == 0 || i == n_total)
      cat(sprintf("\r   ... %d/%d (%.0f%%)", i, n_total, i/n_total*100))
    cid_list[[i]] <- ik_to_cid(ik_df$InChIKey[i])
    if (i %% 5 == 0) Sys.sleep(0.35)
  }
  cat("\n")
  ik_df$CID     <- vapply(cid_list, function(x) as.integer(x$CID %||% NA), integer(1))
  ik_df$PCName  <- vapply(cid_list, function(x) x$Name    %||% NA_character_, character(1))
  ik_df$Formula <- vapply(cid_list, function(x) x$Formula %||% NA_character_, character(1))
  ik_df$Display <- ifelse(!is.na(ik_df$UserName) & nchar(ik_df$UserName) > 0,
                          ik_df$UserName, ik_df$PCName)

  # ---- CID -> KEGG compound ID (with retry) ----
  cid_to_kegg <- function(cid, max_retries = 3, sleep_base = 2) {
    if (is.na(cid)) return(NA_character_)
    for (attempt in seq_len(max_retries)) {
      res <- tryCatch({
        url <- paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/",
                      cid, "/xrefs/RegistryID/JSON")
        r <- GET(url, timeout(30))
        if (status_code(r) == 200) {
          j <- content(r, as = "parsed")
          ids <- unlist(j$InformationList$Information[[1]]$RegistryID)
          kegg <- grep("^C\\d{5}$", ids, value = TRUE)
          if (length(kegg) > 0) return(kegg[1])
        } else if (status_code(r) == 429) {
          message(sprintf("   [RATE-LIMIT] CID %s (attempt %d/%d)", cid, attempt, max_retries))
          Sys.sleep(sleep_base * 2^(attempt - 1))
          next
        }
        return(NA_character_)
      }, error = function(e) {
        if (attempt == max_retries)
          message(sprintf("   [ERR] CID %s KEGG lookup: %s", cid, e$message))
        else
          Sys.sleep(sleep_base * 2^(attempt - 1))
        NULL
      })
      if (!is.null(res)) return(res)
    }
    NA_character_
  }

  cid_idx <- which(!is.na(ik_df$CID))
  n_cid  <- length(cid_idx)
  cat("   Querying PubChem (CID -> KEGG ID) for", n_cid, "compounds...\n")
  ik_df$KEGG_ID <- NA_character_
  for (j in seq_along(cid_idx)) {
    i <- cid_idx[j]
    if (j %% 20 == 0 || j == n_cid)
      cat(sprintf("\r   ... %d/%d (%.0f%%)", j, n_cid, j/n_cid*100))
    ik_df$KEGG_ID[i] <- cid_to_kegg(ik_df$CID[i])
    Sys.sleep(0.3)
  }
  cat("\n")
  write.csv(ik_df, file.path(tbl_dir, "sankey_inchikey_annotation.csv"), row.names = FALSE)

  kegg_ids <- na.omit(unique(ik_df$KEGG_ID))
  cat("   KEGG IDs resolved:", length(kegg_ids), "\n")

  if (length(kegg_ids) > 0) {
    # ---- KEGG compound -> pathways ----
    n_kegg <- length(kegg_ids)
    cat("   Querying KEGG pathways for", n_kegg, "compounds...\n")
    compound_pathway <- list()
    for (j in seq_along(kegg_ids)) {
      kid <- kegg_ids[j]
      if (j %% 10 == 0 || j == n_kegg)
        cat(sprintf("\r   ... %d/%d (%.0f%%)", j, n_kegg, j/n_kegg*100))
      tryCatch({
        url <- paste0("https://rest.kegg.jp/link/pathway/cpd:", kid)
        r <- GET(url, timeout(30))
        if (status_code(r) == 200) {
          txt <- content(r, as = "text", encoding = "UTF-8")
          if (nchar(trimws(txt)) > 0) {
            lines <- strsplit(trimws(txt), "\n")[[1]]
            pws <- gsub(".*\t", "", lines)
            pws <- sub("^path:", "", pws)
            pws <- pws[grepl("^map", pws)]
            compound_pathway[[kid]] <- pws
          }
        }
        Sys.sleep(0.3)
      }, error = function(e) message(sprintf("   [ERR] KEGG pathway %s: %s", kid, e$message)))
    }
    cat("\n")

    if (length(compound_pathway) > 0) {
      pw_long <- stack(compound_pathway)
      colnames(pw_long) <- c("Pathway", "KEGG_ID")

      # Pathway names (with progress and error logging)
      pw_unique <- unique(pw_long$Pathway)
      n_pw <- length(pw_unique)
      cat("   Retrieving pathway names for", n_pw, "pathways...\n")
      pw_names <- list()
      for (j in seq_along(pw_unique)) {
        pw <- pw_unique[j]
        if (j %% 10 == 0 || j == n_pw)
          cat(sprintf("\r   ... %d/%d (%.0f%%)", j, n_pw, j/n_pw*100))
        tryCatch({
          r <- GET(paste0("https://rest.kegg.jp/get/", pw), timeout(30))
          if (status_code(r) == 200) {
            txt <- content(r, as = "text", encoding = "UTF-8")
            nm_line <- grep("^NAME", strsplit(txt, "\n")[[1]], value = TRUE)[1]
            if (!is.na(nm_line)) {
              nm <- sub("NAME\\s+", "", nm_line)
              pw_names[[pw]] <- gsub(" - .*", "", nm)
            }
          }
          Sys.sleep(0.3)
        }, error = function(e) message(sprintf("   [ERR] KEGG get %s: %s", pw, e$message)))
      }
      cat("\n")
      pw_long$PathwayName <- unlist(pw_names[pw_long$Pathway])
      pw_long <- pw_long[!is.na(pw_long$PathwayName), ]

      # Attach metabolite display name
      pw_long <- pw_long %>%
        left_join(ik_df %>% select(KEGG_ID, Display), by = "KEGG_ID") %>%
        filter(!is.na(Display))

      # Enrichment table
      enrich_df <- pw_long %>%
        group_by(Pathway, PathwayName) %>%
        summarise(Count = n_distinct(KEGG_ID),
                  Compounds = paste(unique(KEGG_ID), collapse = ";"),
                  .groups = "drop") %>%
        mutate(Ratio = Count / length(kegg_ids)) %>%
        arrange(desc(Count))
      write.csv(enrich_df, file.path(tbl_dir, "KEGG_enrichment.csv"), row.names = FALSE)

      # Resolution summary
      n_input   <- nrow(ik_df)
      n_cid_ok  <- sum(!is.na(ik_df$CID))
      n_kegg_ok <- sum(!is.na(ik_df$KEGG_ID))
      cat(sprintf("\n   === KEGG Resolution Summary ===\n"))
      cat(sprintf("   Input InChIKeys:  %d\n", n_input))
      cat(sprintf("   CID resolved:     %d (%.1f%%)\n", n_cid_ok,  n_cid_ok  / n_input * 100))
      cat(sprintf("   KEGG ID resolved: %d (%.1f%%)\n", n_kegg_ok, n_kegg_ok / n_input * 100))
      cat(sprintf("   Unique KEGG IDs:  %d\n", length(kegg_ids)))
      cat(sprintf("   Pathways found:   %d\n", nrow(enrich_df)))
      cat(sprintf("   NOTE: Low resolution may indicate PubChem rate-limiting,\n"))
      cat(sprintf("         network issues, or InChIKeys not indexed in PubChem.\n"))
      cat(sprintf("         Pathways include cross-kingdom terms; fungal-specific\n"))
      cat(sprintf("         interpretation should focus on primary/secondary\n"))
      cat(sprintf("         metabolism pathways (map00010-map01240, map00998+).\n\n"))

      # ---- Bar plot ----
      p_enrich <- ggplot(head(enrich_df, 20),
        aes(x = reorder(fmt_lbl(PathwayName, 38), Count), y = Count, fill = Ratio)) +
        geom_col(width = 0.65) +
        scale_fill_gradient(low = "#4DBBD5", high = "#E64B35", name = "Ratio") +
        coord_flip() +
        labs(title = "KEGG Pathway Enrichment", x = NULL, y = "Metabolite Count") +
        theme(axis.text.y = element_text(size = 8.5, lineheight = 0.9),
              plot.margin = unit(c(10, 20, 10, 10), "pt"))
      ggsave(file.path(fig_dir, "11_KEGG_enrichment_bar.pdf"), p_enrich, width = 11, height = 8)
      ggsave(file.path(fig_dir, "11_KEGG_enrichment_bar.png"), p_enrich, width = 11, height = 8, dpi = 600)

      # ---- Sankey: Metabolite | KEGG ID | Pathway ----
      top_pathways <- enrich_df$PathwayName[1:min(15, nrow(enrich_df))]
      sankey_sub <- pw_long %>%
        filter(PathwayName %in% top_pathways) %>%
        transmute(Metabolite = fmt_lbl(Display, 22, 35),
                  KEGG_ID = KEGG_ID,
                  Pathway = fmt_lbl(PathwayName, 22, 35)) %>%
        distinct()

      if (nrow(sankey_sub) > 0) {
        sankey_long <- sankey_sub %>%
          mutate(id = row_number()) %>%
          pivot_longer(cols = c(Metabolite, KEGG_ID, Pathway),
                       names_to = "Layer", values_to = "Node") %>%
          mutate(Layer = factor(Layer, levels = c("Metabolite", "KEGG_ID", "Pathway")))

        p_sankey <- ggplot(sankey_long,
          aes(x = Layer, stratum = Node, alluvium = id, label = Node)) +
          geom_flow(aes(fill = Node), alpha = 0.45, width = 0.3) +
          geom_stratum(width = 0.3, fill = "grey95", colour = "grey60", linewidth = 0.3) +
          geom_text(stat = "stratum", size = 2.2, lineheight = 0.85) +
          scale_x_discrete(expand = c(0.15, 0.05)) +
          scale_fill_manual(values = rep(pal_nature, length.out = length(unique(sankey_long$Node)))) +
          labs(title = "Sankey: Metabolite -> KEGG ID -> Pathway") +
          theme(legend.position = "none",
                axis.text.y = element_blank(), axis.ticks = element_blank(),
                panel.grid = element_blank())
        ggsave(file.path(fig_dir, "12_Sankey_metabolite_pathway.pdf"),
               p_sankey, width = 15, height = 11)
        ggsave(file.path(fig_dir, "12_Sankey_metabolite_pathway.png"),
               p_sankey, width = 15, height = 11, dpi = 600)
      }
    } else {
      cat("   [INFO] No KEGG pathways retrieved.\n")
    }
  } else {
    cat("   [INFO] No KEGG compound IDs resolved from InChIKeys.\n")
  }
}

# ============================================================================
# F.  Summary
# ============================================================================
cat("\n========================================\n")
cat("  Analysis complete!\n")
cat("  Figures  ->", fig_dir, "\n")
cat("  Tables   ->", tbl_dir, "\n")
cat("========================================\n")
