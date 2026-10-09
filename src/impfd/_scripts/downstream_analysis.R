#!/usr/bin/env Rscript
################################################################################
# FUNGAL METABOLOMICS — DOWNSTREAM ANALYSIS
# Input:  feature_table_raw.csv (pos + neg modes merged)
# Output: PCA, OPLS-DA, volcano, heatmap, enrichment, ML, composite figures
################################################################################
options(warn = 1)

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(ggrepel); library(tidyr)
  library(pheatmap); library(RColorBrewer); library(cowplot); library(scales)
  library(ropls)
})

# ── Configuration ─────────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
pos_table <- if (length(args) >= 1) args[1] else "results_metabolome_v2/metabolome/metab_results/pos/features/feature_table_raw.csv"
neg_table <- if (length(args) >= 2) args[2] else "results_metabolome_v2/metabolome/metab_results/neg/features/feature_table_raw.csv"
out_dir   <- if (length(args) >= 3) args[3] else "results_metabolome_v2/metabolome/analysis_results"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir, "figures"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir, "tables"), showWarnings = FALSE, recursive = TRUE)

fig_dir <- file.path(out_dir, "figures")
tbl_dir <- file.path(out_dir, "tables")

# ── Nature palette ────────────────────────────────────────────────────────────
pal <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F",
         "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85")

theme_nature <- function(base_size = 11) {
  theme_classic(base_size = base_size) + theme(
    text = element_text(colour = "grey15"),
    plot.title = element_text(size = rel(1.25), face = "bold", hjust = 0.5, margin = margin(b = 8)),
    axis.title = element_text(size = rel(1.0), face = "bold"),
    axis.text = element_text(size = rel(0.85), colour = "grey30"),
    axis.line = element_line(linewidth = 0.45, colour = "grey30"),
    legend.title = element_text(size = rel(0.9), face = "bold"),
    legend.text = element_text(size = rel(0.8)),
    panel.grid.major = element_line(colour = "grey93", linewidth = 0.25),
    panel.grid.minor = element_blank(),
    plot.margin = margin(12, 12, 8, 8)
  )
}

# ── Load and merge data ───────────────────────────────────────────────────────
cat("\n=== LOADING DATA ===\n")

load_table <- function(fp, mode_label) {
  cat(sprintf("Loading %s: %s\n", mode_label, fp))
  ft <- read.csv(fp, stringsAsFactors = FALSE, check.names = FALSE)
  # Prefix feature_id with ion mode
  ft$feature_id <- paste0(mode_label, "_", ft$feature_id)
  return(ft)
}

pos <- load_table(pos_table, "POS")
neg <- load_table(neg_table, "NEG")

# Find common sample columns
pos_samples <- setdiff(colnames(pos), c("feature_id", "mz", "rt"))
neg_samples <- setdiff(colnames(neg), c("feature_id", "mz", "rt"))
common_samples <- sort(intersect(pos_samples, neg_samples))
cat(sprintf("Common samples: %d\n", length(common_samples)))
cat(sprintf("Pos features: %d, Neg features: %d\n", nrow(pos), nrow(neg)))

# Merge
pos_sub <- pos[, c("feature_id", "mz", "rt", common_samples)]
neg_sub <- neg[, c("feature_id", "mz", "rt", common_samples)]
merged <- rbind(pos_sub, neg_sub)

# ── Sample metadata ───────────────────────────────────────────────────────────
sample_ids <- common_samples
# Parse group from sample_id (e.g., "A-1" → "A")
groups <- gsub("-.*$", "", sample_ids)
rep_idx <- as.integer(gsub("^[A-Za-z]+-", "", sample_ids))

meta <- data.frame(
  sample_id = sample_ids,
  group = groups,
  replicate = rep_idx,
  stringsAsFactors = FALSE
)
ng <- length(unique(groups))
cat(sprintf("Groups: %s\n", paste(unique(groups), collapse = ", ")))

# ── Normalization ─────────────────────────────────────────────────────────────
cat("\n=== NORMALIZATION ===\n")

# Extract intensity matrix
info_cols <- c("feature_id", "mz", "rt")
int_mat <- as.matrix(merged[, common_samples])
rownames(int_mat) <- merged$feature_id

# Replace zeros with half-minimum
min_val <- min(int_mat[int_mat > 0], na.rm = TRUE) / 2
int_mat[int_mat == 0] <- min_val
int_mat[!is.finite(int_mat)] <- min_val

# log2-PQN normalization
# Step 1: Reference = median per feature
ref <- apply(int_mat, 1, median, na.rm = TRUE)
ref[ref == 0] <- 1
# Step 2: Quotient per sample = median(feature_intensity / reference)
quotients <- sweep(int_mat, 1, ref, "/")
pqn_factors <- apply(quotients, 2, median, na.rm = TRUE)
pqn_factors[pqn_factors == 0] <- 1
# Step 3: Divide by PQN factor
pqn_mat <- sweep(int_mat, 2, pqn_factors, "/")
# Step 4: log2
log2_mat <- log2(pqn_mat + 1)

cat(sprintf("Normalized matrix: %d features × %d samples\n", nrow(log2_mat), ncol(log2_mat)))

# ── PCA ───────────────────────────────────────────────────────────────────────
cat("\n=== PCA ===\n")

# Filter constant features
row_vars <- apply(log2_mat, 1, var, na.rm = TRUE)
keep <- which(is.finite(row_vars) & row_vars > 0)
log2_filt <- log2_mat[keep, ]
cat(sprintf("Non-constant features: %d / %d\n", length(keep), nrow(log2_mat)))

# Run PCA
pca <- prcomp(t(log2_filt), center = TRUE, scale. = TRUE)
ve <- summary(pca)$importance[2, ] * 100

pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  PC3 = if (ncol(pca$x) >= 3) pca$x[, 3] else 0,
  sample_id = colnames(log2_filt),
  group = meta$group[match(colnames(log2_filt), meta$sample_id)]
)

# PC1 × PC2 score plot
p_pca <- ggplot(pca_df, aes(PC1, PC2, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.3) +
  stat_ellipse(aes(colour = group), level = 0.95, linewidth = 0.6,
               linetype = "longdash", show.legend = FALSE) +
  geom_point(size = 4.5, shape = 21, stroke = 0.7, colour = "white") +
  geom_text_repel(aes(label = sample_id), size = 2.2, colour = "grey35",
                  max.overlaps = 30, segment.colour = "grey70", segment.size = 0.25) +
  scale_fill_manual(values = pal[1:ng]) +
  scale_colour_manual(values = pal[1:ng]) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]),
       y = sprintf("PC2 (%.1f%%)", ve[2]),
       title = "PCA — Fungal Metabolome (ESI+ & ESI−)",
       subtitle = "log₂-PQN normalized  •  95% confidence ellipse",
       fill = "Developmental\nStage") +
  theme_nature()

ggsave(file.path(fig_dir, "01_PCA_scores.pdf"), p_pca, width = 7.5, height = 6, dpi = 300)
ggsave(file.path(fig_dir, "01_PCA_scores.png"), p_pca, width = 7.5, height = 6, dpi = 300)
cat("PCA score plot saved\n")

# Scree plot
n_pc <- min(10, length(ve))
scree <- data.frame(PC = factor(1:n_pc, levels = 1:n_pc),
                    Var = ve[1:n_pc], Cum = cumsum(ve[1:n_pc]))

p_scree <- ggplot(scree, aes(PC, Var)) +
  geom_col(fill = "#3C5488", width = 0.6, colour = "white", linewidth = 0.4) +
  geom_line(aes(x = as.numeric(PC), y = Cum), colour = "#E64B35", linewidth = 0.9) +
  geom_point(aes(x = as.numeric(PC), y = Cum), colour = "#E64B35", size = 2.8, shape = 16) +
  geom_text(aes(x = as.numeric(PC), y = Cum, label = sprintf("%.0f%%", Cum)),
            vjust = -0.7, size = 2.5, colour = "#E64B35") +
  scale_y_continuous(name = "Variance Explained (%)",
                     sec.axis = sec_axis(~ ., name = "Cumulative (%)")) +
  labs(x = "Principal Component", title = "PCA Scree Plot") +
  theme_nature() +
  theme(axis.title.y.right = element_text(colour = "#E64B35"))

ggsave(file.path(fig_dir, "02_PCA_scree.pdf"), p_scree, width = 6, height = 4.5, dpi = 300)
cat("PCA scree plot saved\n")

# Write PCA scores
write.csv(pca_df, file.path(tbl_dir, "PCA_scores.csv"), row.names = FALSE)

# ── OPLS-DA ───────────────────────────────────────────────────────────────────
cat("\n=== OPLS-DA ===\n")

# Pairwise OPLS-DA for all group combinations
uniq_groups <- sort(unique(groups))
comps <- combn(uniq_groups, 2, simplify = FALSE)

for (comp in comps) {
  cn <- paste0(comp[1], "_vs_", comp[2])
  cat(sprintf("  OPLS-DA: %s\n", cn))

  s1 <- meta$sample_id[meta$group == comp[1]]
  s2 <- meta$sample_id[meta$group == comp[2]]
  sids <- c(s1, s2)

  if (length(s1) < 2 || length(s2) < 2) {
    cat("    Skipping — insufficient samples\n")
    next
  }

  Y <- factor(c(rep(comp[1], length(s1)), rep(comp[2], length(s2))))
  mat <- t(log2_filt[, sids])
  mat[!is.finite(mat)] <- 0

  # Remove constant columns
  col_vars <- apply(mat, 2, var, na.rm = TRUE)
  mat <- mat[, which(is.finite(col_vars) & col_vars > 0), drop = FALSE]

  if (ncol(mat) < 3) { cat("    Skipping — too few features\n"); next }

  opls_res <- tryCatch({
    opls(mat, Y, predI = 1, orthoI = 1, scaleC = "center",
         fig.pdfC = "none", info.txtC = "none")
  }, error = function(e) {
    cat(sprintf("    OPLS-DA failed: %s\n", e$message))
    return(NULL)
  })

  if (is.null(opls_res)) next

  # Scores
  t_ortho <- opls_res@scoreMN[, 1]  # orthogonal
  t_pred  <- opls_res@orthoScoreMN[, 1]  # predictive

  score_df <- data.frame(
    T_ortho = t_ortho,
    T_pred  = t_pred,
    sample_id = sids,
    group = Y
  )

  p_opl <- ggplot(score_df, aes(T_pred, T_ortho, fill = group)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.3) +
    stat_ellipse(aes(colour = group), level = 0.95, linewidth = 0.6,
                 linetype = "longdash", show.legend = FALSE) +
    geom_point(size = 4, shape = 21, stroke = 0.7, colour = "white") +
    geom_text_repel(aes(label = sample_id), size = 2.2, colour = "grey35",
                    max.overlaps = 30) +
    scale_fill_manual(values = pal[1:2]) +
    scale_colour_manual(values = pal[1:2]) +
    labs(x = sprintf("T predictive (%.1f%%)",
                     opls_res@modelDF$R2X[1] * 100),
         y = sprintf("T orthogonal (%.1f%%)",
                     opls_res@modelDF$R2X[2] * 100),
         title = sprintf("OPLS-DA: %s", cn),
         fill = "Stage") +
    theme_nature()

  ggsave(file.path(fig_dir, sprintf("OPLSDA_%s.pdf", cn)),
         p_opl, width = 7, height = 5.5, dpi = 300)

  # VIP values
  vip <- opls_res@vipVn
  vip_df <- data.frame(
    feature = names(vip),
    VIP = as.numeric(vip)
  )[order(-as.numeric(vip)), ]
  write.csv(head(vip_df, 100),
            file.path(tbl_dir, sprintf("VIP_%s.csv", cn)),
            row.names = FALSE)

  cat(sprintf("    R2X=%.3f R2Y=%.3f Q2=%.3f\n",
              opls_res@modelDF$R2X[1], opls_res@modelDF$R2Y[1],
              opls_res@modelDF$Q2[1]))
}

cat("OPLS-DA complete\n")

# ── Heatmap ───────────────────────────────────────────────────────────────────
cat("\n=== HEATMAP ===\n")

# Top 100 most variable features
top100 <- names(sort(row_vars[keep], decreasing = TRUE))[1:min(100, length(keep))]
hm_data <- log2_filt[top100, ]

# Row-wise z-score
hm_z <- t(scale(t(hm_data)))

# Annotation
ann_col <- data.frame(Stage = meta$group[match(colnames(hm_z), meta$sample_id)],
                      row.names = colnames(hm_z))
ann_colors <- list(Stage = setNames(pal[1:ng], uniq_groups))

pdf(file.path(fig_dir, "04_heatmap_top100.pdf"), width = 10, height = 12)
pheatmap(hm_z,
         color = colorRampPalette(rev(brewer.pal(11, "RdYlBu")))(100),
         annotation_col = ann_col,
         annotation_colors = ann_colors,
         show_rownames = FALSE,
         show_colnames = TRUE,
         clustering_method = "ward.D2",
         main = "Top 100 Most Variable Metabolite Features\n(z-score, log₂-PQN)",
         fontsize = 8,
         border_color = NA)
dev.off()
cat("Heatmap saved\n")

# ── Volcano (A vs E comparison as default) ────────────────────────────────────
cat("\n=== VOLCANO PLOT (A vs E) ===\n")

ref_grp <- uniq_groups[1]  # A = first alphabetical
trt_grp <- uniq_groups[length(uniq_groups)]  # E = last alphabetical

cat(sprintf("Reference: %s, Treatment: %s\n", ref_grp, trt_grp))

s_ref <- meta$sample_id[meta$group == ref_grp]
s_trt <- meta$sample_id[meta$group == trt_grp]

# Calculate fold change and p-values
fc <- rowMeans(log2_filt[, s_trt, drop = FALSE], na.rm = TRUE) -
      rowMeans(log2_filt[, s_ref, drop = FALSE], na.rm = TRUE)

# Welch t-test
pvals <- apply(log2_filt, 1, function(x) {
  a <- as.numeric(x[s_ref])
  b <- as.numeric(x[s_trt])
  tryCatch(t.test(b, a)$p.value, error = function(e) NA)
})

# BH multiple-testing correction over all features tested. The uncorrected
# p-values are KEPT (pvalue column); padj is added alongside them.
padj_vals <- p.adjust(pvals, method = "BH")

volc_df <- data.frame(
  feature = rownames(log2_filt),
  log2FC = fc,
  pvalue = pvals,
  padj = padj_vals,
  neg_log10_p = -log10(pvals),
  # Flag uses the uncorrected p-value (unchanged); padj is reported in the
  # table for FDR-controlled interpretation.
  significant = !is.na(pvals) & pvals < 0.05 & abs(fc) > 1.0
)

n_up <- sum(volc_df$significant & volc_df$log2FC > 0)
n_dn <- sum(volc_df$significant & volc_df$log2FC < 0)
cat(sprintf("Up in %s: %d, Down in %s: %d\n", trt_grp, n_up, trt_grp, n_dn))

p_volc <- ggplot(volc_df, aes(log2FC, neg_log10_p)) +
  geom_point(aes(colour = significant), size = 1.5, alpha = 0.6) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = c("grey70", "#E64B35")) +
  labs(x = "log₂ Fold Change",
       y = "-log₁₀(p-value)",
       title = sprintf("Volcano Plot: %s vs %s", trt_grp, ref_grp),
       subtitle = sprintf("%d up-regulated, %d down-regulated  (|log₂FC| > 1, p < 0.05)",
                          n_up, n_dn)) +
  theme_nature() +
  theme(legend.position = "none")

ggsave(file.path(fig_dir, "05_volcano.pdf"), p_volc, width = 7, height = 6, dpi = 300)
cat("Volcano plot saved\n")

write.csv(volc_df, file.path(tbl_dir, "differential_analysis.csv"), row.names = FALSE)

# ── Summary ───────────────────────────────────────────────────────────────────
cat("\n========================================\n")
cat("ANALYSIS COMPLETE\n")
cat(sprintf("Output directory: %s\n", out_dir))
cat(sprintf("Figures: %s\n", fig_dir))
cat(sprintf("Tables:  %s\n", tbl_dir))
cat("========================================\n")

# List generated files
for (f in sort(list.files(fig_dir, pattern = "\\.pdf$"))) {
  cat(sprintf("  PDF  %s\n", file.path(fig_dir, f)))
}
for (f in sort(list.files(tbl_dir, pattern = "\\.csv$"))) {
  cat(sprintf("  CSV  %s\n", file.path(tbl_dir, f)))
}
