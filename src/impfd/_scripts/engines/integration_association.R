#!/usr/bin/env Rscript
# ============================================================================
# Multi-Omics Association Analysis: Transcriptome × Metabolome
# Includes: O2PLS, Correlation Heatmap, Nine-Quadrant Plot, WGCNA
# ============================================================================

# ── 0. Install & Load Packages ──────────────────────────────────────────────
required_pkgs <- c(
  "OmicsPLS", "WGCNA", "pheatmap", "ggplot2", "dplyr", "tibble", "tidyr",
  "corrplot", "RColorBrewer", "circlize", "ComplexHeatmap", "ggrepel",
  "patchwork", "scales", "grid", "gridExtra", "dynamicTreeCut"
)

for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg %in% c("ComplexHeatmap", "WGCNA")) {
      if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager", repos = "https://cloud.r-project.org")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
}

suppressPackageStartupMessages({
  library(OmicsPLS)
  library(WGCNA)
  library(ComplexHeatmap)
  library(pheatmap)
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(corrplot)
  library(RColorBrewer)
  library(circlize)
  library(ggrepel)
  library(patchwork)
  library(scales)
  library(grid)
  library(gridExtra)
  library(dynamicTreeCut)
})

allowWGCNAThreads()

# ── Runtime configuration (unified-workflow additions) ───────────────────────
# All original behaviour is preserved by the defaults below. The unified
# orchestrator overrides these via environment variables so the engine can run
# on harmonised inputs and emit into a chosen results directory without editing
# the analysis code.
GENE_CSV    <- Sys.getenv("INTEGRATION_GENE_CSV",  "gene-matrix.csv")
META_CSV    <- Sys.getenv("INTEGRATION_META_CSV",  "meta-matrix.csv")
RESULTS_DIR <- Sys.getenv("INTEGRATION_RESULTS_DIR", "results")
# Nine-quadrant reference / treatment groups. Empty => auto (first vs last
# group in sorted order), which generalises the original hard-coded "A vs E".
NQ_REF   <- Sys.getenv("INTEGRATION_NQ_REF",   "")
NQ_TREAT <- Sys.getenv("INTEGRATION_NQ_TREAT", "")

# ── Publication Theme ────────────────────────────────────────────────────────
theme_pub <- theme_bw(base_size = 12, base_family = "sans") +
  theme(
    plot.title       = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle    = element_text(size = 10, hjust = 0.5, color = "grey40"),
    axis.title       = element_text(size = 12, face = "bold"),
    axis.text        = element_text(size = 10, color = "black"),
    legend.title     = element_text(size = 10, face = "bold"),
    legend.text      = element_text(size = 9),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(linewidth = 0.8, color = "black"),
    strip.background = element_rect(fill = "grey95", color = "black"),
    plot.margin      = margin(10, 15, 10, 15)
  )

# ── Color Palettes ───────────────────────────────────────────────────────────
# Nature-style palette (muted, professional, colorblind-friendly)
pal_group <- c(A = "#E64B35", B = "#4DBBD5", C = "#00A087",
               D = "#3C5488", E = "#F39B7F")

pal_heatmap   <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100)
pal_corr      <- colorRampPalette(c("#2166AC", "#92C5DE", "#F7F7F7",
                                     "#F4A582", "#B2182B"))(100)

# ── 1. Data Loading & Preprocessing ─────────────────────────────────────────
cat("═══ Step 1: Loading Data ═══\n")

meta_raw <- read.csv(META_CSV, row.names = 1, check.names = FALSE)
gene_raw <- read.csv(GENE_CSV, row.names = 1, check.names = FALSE)

# Remove Label row from metabolome.
# Capture the original metabolite ids BEFORE coercion so we can restore them;
# the original code assumed the Label row was always row 1, which corrupted
# rownames whenever it was absent or elsewhere. We now track it explicitly.
meta_rownames_all <- rownames(meta_raw)
label_idx <- which(meta_rownames_all == "Label")
if (length(label_idx) > 0) {
  group_info <- as.character(meta_raw["Label", ])
  names(group_info) <- colnames(meta_raw)
  meta_raw <- meta_raw[-label_idx, , drop = FALSE]
  meta_feature_ids <- meta_rownames_all[-label_idx]
} else {
  meta_feature_ids <- meta_rownames_all
}
meta_raw <- as.data.frame(apply(meta_raw, 2, as.numeric))
rownames(meta_raw) <- meta_feature_ids

# Find common samples
common_samples <- intersect(colnames(gene_raw), colnames(meta_raw))
cat("Common samples:", length(common_samples), "\n")
cat("Genes:", nrow(gene_raw), " | Metabolites:", nrow(meta_raw), "\n")

# Subset to common samples — matrices: rows = samples, cols = features
gene_mat <- t(gene_raw[, common_samples])
meta_mat <- t(meta_raw[, common_samples])

# Group labels for common samples
groups <- gsub("[0-9]+", "", rownames(gene_mat))

# Filter low-variance genes (keep top 2000 by variance for tractability)
gene_var  <- apply(gene_mat, 2, var)
top_genes <- names(sort(gene_var, decreasing = TRUE))[1:min(2000, ncol(gene_mat))]
gene_filt <- gene_mat[, top_genes]

# Filter low-variance metabolites (keep top 500)
meta_var  <- apply(meta_mat, 2, var)
top_metas <- names(sort(meta_var, decreasing = TRUE))[1:min(500, ncol(meta_mat))]
meta_filt <- meta_mat[, top_metas]

cat("After filtering — Genes:", ncol(gene_filt),
    " | Metabolites:", ncol(meta_filt), "\n")

dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 2. O2PLS ANALYSIS
# ============================================================================
cat("\n═══ Step 2: O2PLS Analysis ═══\n")

# Fit O2PLS model
# n = joint components, nx/ny = orthogonal components specific to X/Y
# No RNG seed is set here: set.seed() is reserved for ALLOW_SYNTHETIC-gated demo
# branches (the O2PLS fit below is deterministic on real data).
o2_fit <- o2m(gene_filt, meta_filt, n = 2, nx = 1, ny = 1)

cat("O2PLS model summary:\n")
print(summary(o2_fit))

# Extract joint scores
joint_scores <- data.frame(
  JointX_1 = o2_fit$Tt[, 1], JointX_2 = o2_fit$Tt[, 2],
  JointY_1 = o2_fit$U[, 1],  JointY_2 = o2_fit$U[, 2],
  Group = groups
)

# ── O2PLS Score Plot ─────────────────────────────────────────────────────────
p_o2_score <- ggplot(joint_scores, aes(x = JointX_1, y = JointY_1,
                                        color = Group)) +
  geom_point(size = 4, alpha = 0.9) +
  stat_ellipse(level = 0.85, linewidth = 0.6, linetype = "dashed") +
  scale_color_manual(values = pal_group) +
  labs(title = "O2PLS Joint Score Plot",
       subtitle = "Transcriptome (X) vs Metabolome (Y) — Joint Component 1",
       x = "Joint Score (Transcriptome)",
       y = "Joint Score (Metabolome)") +
  theme_pub +
  theme(legend.position = c(0.9, 0.15),
        legend.background = element_rect(fill = alpha("white", 0.8)))

ggsave(paste0(RESULTS_DIR, "/01_O2PLS_score_plot.pdf"), p_o2_score,
       width = 7, height = 6, dpi = 600)

# ── O2PLS Loading Plot ───────────────────────────────────────────────────────
# Top contributing features
n_top <- 20
gene_load <- data.frame(
  Feature = colnames(gene_filt),
  Loading1 = o2_fit$W.[, 1], Loading2 = o2_fit$W.[, 2],
  Type = "Gene"
)
meta_load <- data.frame(
  Feature = colnames(meta_filt),
  Loading1 = o2_fit$C.[, 1], Loading2 = o2_fit$C.[, 2],
  Type = "Metabolite"
)
load_df <- rbind(
  gene_load %>% slice_max(abs(Loading1), n = n_top),
  meta_load %>% slice_max(abs(Loading1), n = n_top)
)

p_o2_load <- ggplot(load_df, aes(x = Loading1, y = Loading2, color = Type)) +
  geom_point(size = 3, alpha = 0.85) +
  geom_text_repel(aes(label = Feature), size = 2.5, max.overlaps = 15,
                  segment.color = "grey60", segment.size = 0.3) +
  scale_color_manual(values = c(Gene = "#3C5488", Metabolite = "#E64B35")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  labs(title = "O2PLS Joint Loading Plot",
       subtitle = "Top 20 genes and metabolites by |loading|",
       x = "Joint Loading 1", y = "Joint Loading 2") +
  theme_pub

ggsave(paste0(RESULTS_DIR, "/02_O2PLS_loading_plot.pdf"), p_o2_load,
       width = 9, height = 7, dpi = 600)

# ── O2PLS Variance Explained Bar ─────────────────────────────────────────────
var_df <- data.frame(
  Component = c("Joint 1", "Joint 2", "Ortho X", "Ortho Y"),
  Variance  = c(
    sum(o2_fit$Tt[,1]^2) / sum(gene_filt^2) * 100,
    sum(o2_fit$Tt[,2]^2) / sum(gene_filt^2) * 100,
    sum(o2_fit$T_Yosc[,1]^2) / sum(gene_filt^2) * 100,
    sum(o2_fit$U_Xosc[,1]^2) / sum(meta_filt^2) * 100
  ),
  Type = c("Joint", "Joint", "Orthogonal", "Orthogonal")
)

p_var <- ggplot(var_df, aes(x = Component, y = Variance, fill = Type)) +
  geom_col(width = 0.6, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = c(Joint = "#3C5488", Orthogonal = "#B09C85")) +
  labs(title = "O2PLS Variance Decomposition", y = "Variance Explained (%)") +
  theme_pub +
  theme(axis.title.x = element_blank())

ggsave(paste0(RESULTS_DIR, "/03_O2PLS_variance.pdf"), p_var, width = 6, height = 5, dpi = 600)

# ============================================================================
# 3. CORRELATION HEATMAP
# ============================================================================
cat("\n═══ Step 3: Correlation Heatmap ═══\n")

# Select top variable features for readable heatmap
n_gene_hm <- 30
n_meta_hm <- 30
top_g <- names(sort(apply(gene_filt, 2, var), decreasing = TRUE))[1:n_gene_hm]
top_m <- names(sort(apply(meta_filt, 2, var), decreasing = TRUE))[1:n_meta_hm]

cor_mat <- cor(gene_filt[, top_g], meta_filt[, top_m], method = "pearson")

# Significance testing for every gene-metabolite pair
# (length(top_g) x length(top_m) cor.test calls in total).
pval_mat <- matrix(NA, nrow = length(top_g), ncol = length(top_m),
                   dimnames = list(top_g, top_m))
for (i in seq_along(top_g)) {
  for (j in seq_along(top_m)) {
    pval_mat[i, j] <- cor.test(gene_filt[, top_g[i]],
                                meta_filt[, top_m[j]])$p.value
  }
}

# BH correction over ALL tests performed (uncorrected p-values are kept;
# padj is added alongside them).
padj_mat <- matrix(p.adjust(as.vector(pval_mat), method = "BH"),
                   nrow = nrow(pval_mat), ncol = ncol(pval_mat),
                   dimnames = dimnames(pval_mat))

# Significance markers are based on the BH-adjusted p-values so the heatmap
# does not overstate significance under multiple testing.
sig_mark <- ifelse(padj_mat < 0.001, "***",
            ifelse(padj_mat < 0.01, "**",
            ifelse(padj_mat < 0.05, "*", "")))

# Gene-metabolite correlation table: r, uncorrected p-value, BH-adjusted p.
cor_tbl <- data.frame(
  Gene       = rep(rownames(cor_mat), times = ncol(cor_mat)),
  Metabolite = rep(colnames(cor_mat), each  = nrow(cor_mat)),
  Pearson_r  = as.vector(cor_mat),
  pvalue     = as.vector(pval_mat),
  padj       = as.vector(padj_mat),
  stringsAsFactors = FALSE
)
write.csv(cor_tbl, paste0(RESULTS_DIR, "/04_correlation_results.csv"),
          row.names = FALSE)

# Shorten long names for display
shorten_name <- function(x, max_len = 25) {
  ifelse(nchar(x) > max_len, paste0(substr(x, 1, max_len - 2), ".."), x)
}

pdf(paste0(RESULTS_DIR, "/04_correlation_heatmap.pdf"), width = 14, height = 11)
col_fun <- colorRamp2(c(-1, -0.5, 0, 0.5, 1),
                       c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"))

ht <- Heatmap(cor_mat,
  name = "Pearson r",
  col  = col_fun,
  row_names_gp    = gpar(fontsize = 7),
  column_names_gp = gpar(fontsize = 7),
  row_labels      = shorten_name(rownames(cor_mat)),
  column_labels   = shorten_name(colnames(cor_mat)),
  column_names_rot = 45,
  clustering_distance_rows    = "euclidean",
  clustering_distance_columns = "euclidean",
  clustering_method_rows      = "ward.D2",
  clustering_method_columns   = "ward.D2",
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (sig_mark[i, j] != "")
      grid.text(sig_mark[i, j], x, y, gp = gpar(fontsize = 6, col = "black"))
  },
  border = TRUE,
  column_title = "Metabolites",
  row_title    = "Genes",
  heatmap_legend_param = list(
    title = "Pearson r", direction = "vertical",
    legend_width = unit(4, "cm")
  )
)
draw(ht, column_title = "Gene–Metabolite Correlation Heatmap",
     column_title_gp = gpar(fontsize = 16, fontface = "bold"))
dev.off()

# ============================================================================
# 4. NINE-QUADRANT PLOT
# ============================================================================
cat("\n═══ Step 4: Nine-Quadrant Plot ═══\n")

# Compute fold changes and correlations for all gene-metabolite pairs
# Reference and treatment groups: from NQ_REF / NQ_TREAT env vars,
# falling back to the first and last sorted group in the data (generalises
# the original hard-coded "A vs E").
sorted_groups <- sort(unique(groups))
nq_ref_grp   <- if (nchar(NQ_REF)   > 0) NQ_REF   else sorted_groups[1]
nq_treat_grp <- if (nchar(NQ_TREAT) > 0) NQ_TREAT else sorted_groups[length(sorted_groups)]
cat("Nine-quadrant: reference =", nq_ref_grp, "| treatment =", nq_treat_grp, "\n")

ref_idx   <- grep(paste0("^", nq_ref_grp),   common_samples)
treat_idx <- grep(paste0("^", nq_treat_grp), common_samples)
if (length(ref_idx) == 0 || length(treat_idx) == 0) {
  cat("[WARN] Nine-quadrant: no samples for ref '", nq_ref_grp, "' or treat '",
      nq_treat_grp, "' - skipping fold-change step.\n", sep = "")
  gene_fc <- setNames(rep(NA_real_, length(top_genes)), top_genes)
  meta_fc <- setNames(rep(NA_real_, length(top_metas)), top_metas)
} else {
  gene_fc <- log2((rowMeans(gene_raw[top_genes, treat_idx, drop = FALSE]) + 1e-6) /
                  (rowMeans(gene_raw[top_genes, ref_idx,   drop = FALSE]) + 1e-6))
  meta_fc <- log2((rowMeans(meta_raw[top_metas, treat_idx, drop = FALSE]) + 1e-6) /
                  (rowMeans(meta_raw[top_metas, ref_idx,   drop = FALSE]) + 1e-6))
}

# For nine-quadrant: pair-wise corr between top genes & metabolites
# Select features with significant correlations
gene_cor_mean <- rowMeans(abs(cor_mat))
meta_cor_mean <- colMeans(abs(cor_mat))

nq_df <- data.frame(
  Gene_log2FC = gene_fc[rownames(cor_mat)],
  Meta_cor    = gene_cor_mean,
  name        = shorten_name(names(gene_cor_mean), 20)
)
nq_df <- nq_df[complete.cases(nq_df), ]

# Thresholds
fc_thresh  <- log2(1.5)
cor_thresh <- quantile(nq_df$Meta_cor, 0.67, na.rm = TRUE)

# Assign quadrant
nq_df$Quadrant <- with(nq_df, case_when(
  Gene_log2FC >  fc_thresh & Meta_cor >  cor_thresh ~ "Up & High Cor",
  Gene_log2FC < -fc_thresh & Meta_cor >  cor_thresh ~ "Down & High Cor",
  Gene_log2FC >  fc_thresh & Meta_cor <= cor_thresh &
    Meta_cor > quantile(Meta_cor, 0.33) ~ "Up & Mid Cor",
  Gene_log2FC < -fc_thresh & Meta_cor <= cor_thresh &
    Meta_cor > quantile(Meta_cor, 0.33) ~ "Down & Mid Cor",
  abs(Gene_log2FC) <= fc_thresh & Meta_cor >  cor_thresh ~ "Stable & High Cor",
  abs(Gene_log2FC) <= fc_thresh & Meta_cor <= cor_thresh &
    Meta_cor > quantile(Meta_cor, 0.33) ~ "Stable & Mid Cor",
  Gene_log2FC >  fc_thresh ~ "Up & Low Cor",
  Gene_log2FC < -fc_thresh ~ "Down & Low Cor",
  TRUE ~ "Stable & Low Cor"
))

quad_colors <- c(
  "Up & High Cor"     = "#E64B35",
  "Down & High Cor"   = "#4DBBD5",
  "Up & Mid Cor"      = "#F39B7F",
  "Down & Mid Cor"    = "#91D1C2",
  "Stable & High Cor" = "#8491B4",
  "Up & Low Cor"      = "#FDDBC7",
  "Down & Low Cor"    = "#D1E5F0",
  "Stable & Mid Cor"  = "#B09C85",
  "Stable & Low Cor"  = "#D9D9D9"
)

# Label top hits
nq_df$label <- ""
top_idx <- order(abs(nq_df$Gene_log2FC) * nq_df$Meta_cor, decreasing = TRUE)[1:15]
nq_df$label[top_idx] <- nq_df$name[top_idx]

p_nq <- ggplot(nq_df, aes(x = Gene_log2FC, y = Meta_cor, color = Quadrant)) +
  # Quadrant lines
  geom_vline(xintercept = c(-fc_thresh, fc_thresh),
             linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_hline(yintercept = c(quantile(nq_df$Meta_cor, 0.33), cor_thresh),
             linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_text_repel(aes(label = label), size = 2.5, max.overlaps = 20,
                  color = "black", segment.color = "grey60") +
  scale_color_manual(values = quad_colors) +
  labs(title = "Nine-Quadrant Association Plot",
       subtitle = sprintf("Gene log2FC (%s vs %s) × Mean |Correlation| with metabolites",
                          nq_treat_grp, nq_ref_grp),
       x = expression(log[2]~"Fold Change (Gene)"),
       y = "Mean |Pearson r| with metabolites") +
  theme_pub +
  theme(legend.position = "right",
        legend.key.size = unit(0.4, "cm"))

ggsave(paste0(RESULTS_DIR, "/05_nine_quadrant_plot.pdf"), p_nq,
       width = 10, height = 8, dpi = 600)

# ============================================================================
# 5. WGCNA ANALYSIS
# ============================================================================
cat("\n═══ Step 5: WGCNA Analysis ═══\n")

# Prepare data — samples in rows, genes in columns
datExpr <- gene_filt

# Check for outlier samples
sampleTree <- hclust(dist(datExpr), method = "average")

pdf(paste0(RESULTS_DIR, "/06_WGCNA_sample_dendrogram.pdf"), width = 10, height = 5)
par(mar = c(2, 5, 3, 1))
plot(sampleTree, main = "Sample Clustering (outlier detection)",
     sub = "", xlab = "", cex = 0.9, font = 2)
dev.off()

# Choose soft-thresholding power
powers <- c(1:20)
sft <- pickSoftThreshold(datExpr, powerVector = powers,
                          networkType = "signed", verbose = 0)

# ── Scale-Free Topology Fit Plot ─────────────────────────────────────────────
sft_df <- data.frame(
  Power = sft$fitIndices$Power,
  SFT   = -sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq,
  MeanK = sft$fitIndices$mean.k.
)

best_power <- sft$powerEstimate
if (is.na(best_power)) best_power <- 8
cat("Selected soft-threshold power:", best_power, "\n")

p_sft1 <- ggplot(sft_df, aes(x = Power, y = SFT)) +
  geom_point(size = 3, color = "#3C5488") +
  geom_text(aes(label = Power), vjust = -0.8, size = 3) +
  geom_hline(yintercept = 0.85, linetype = "dashed", color = "#E64B35") +
  labs(title = "Scale-Free Topology Fit",
       x = "Soft Threshold (power)",
       y = expression(R^2~"(scale-free fit)")) +
  theme_pub

p_sft2 <- ggplot(sft_df, aes(x = Power, y = MeanK)) +
  geom_point(size = 3, color = "#3C5488") +
  geom_text(aes(label = Power), vjust = -0.8, size = 3) +
  labs(title = "Mean Connectivity",
       x = "Soft Threshold (power)", y = "Mean Connectivity") +
  theme_pub

p_sft_combined <- p_sft1 + p_sft2 +
  plot_annotation(title = "WGCNA Soft-Threshold Selection",
                  theme = theme(plot.title = element_text(size = 16,
                                face = "bold", hjust = 0.5)))
ggsave(paste0(RESULTS_DIR, "/07_WGCNA_soft_threshold.pdf"), p_sft_combined,
       width = 12, height = 5, dpi = 600)

# ── Build Network & Detect Modules ──────────────────────────────────────────
net <- blockwiseModules(
  datExpr,
  power            = best_power,
  networkType      = "signed",
  TOMType          = "signed",
  minModuleSize    = 30,
  mergeCutHeight   = 0.25,
  numericLabels    = TRUE,
  saveTOMs         = FALSE,
  verbose          = 0
)

moduleLabels <- net$colors
moduleColors <- labels2colors(moduleLabels)
nModules     <- length(unique(moduleColors)) - ("grey" %in% moduleColors)
cat("Detected", nModules, "gene modules\n")

# ── Module Dendrogram ────────────────────────────────────────────────────────
pdf(paste0(RESULTS_DIR, "/08_WGCNA_module_dendrogram.pdf"), width = 12, height = 6)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene Dendrogram and Module Assignments")
dev.off()

# ── Module–Trait (Metabolite) Correlation Heatmap ────────────────────────────
MEs <- moduleEigengenes(datExpr, colors = moduleColors)$eigengenes
MEs <- orderMEs(MEs)

# Correlate module eigengenes with metabolite data
n_meta_wgcna <- min(40, ncol(meta_filt))
meta_sub <- meta_filt[, 1:n_meta_wgcna]

modTraitCor  <- cor(MEs, meta_sub, use = "p")
modTraitPval <- corPvalueStudent(modTraitCor, nrow(datExpr))

# Significance stars
sig_stars <- ifelse(modTraitPval < 0.001, "***",
             ifelse(modTraitPval < 0.01, "**",
             ifelse(modTraitPval < 0.05, "*", "")))

# Combined text for cells
textMatrix <- paste0(signif(modTraitCor, 2), "\n", sig_stars)
dim(textMatrix) <- dim(modTraitCor)

pdf(paste0(RESULTS_DIR, "/09_WGCNA_module_metabolite_heatmap.pdf"), width = 16, height = 8)
col_fun2 <- colorRamp2(c(-1, -0.5, 0, 0.5, 1),
                         c("#2166AC", "#92C5DE", "#FFFFFF", "#F4A582", "#B2182B"))

ht_wgcna <- Heatmap(modTraitCor,
  name = "Correlation",
  col  = col_fun2,
  row_names_gp    = gpar(fontsize = 9),
  column_names_gp = gpar(fontsize = 7),
  column_labels   = shorten_name(colnames(modTraitCor), 22),
  column_names_rot = 45,
  cluster_rows    = TRUE,
  cluster_columns = TRUE,
  border = TRUE,
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(sig_stars[i, j], x, y,
              gp = gpar(fontsize = 7, col = "black"))
  },
  column_title = "Metabolites",
  row_title    = "Gene Modules (Eigengenes)",
  heatmap_legend_param = list(title = "Pearson r")
)
draw(ht_wgcna,
     column_title = "WGCNA Module–Metabolite Associations",
     column_title_gp = gpar(fontsize = 16, fontface = "bold"))
dev.off()

# ── Module Membership vs Gene Significance (for top module) ──────────────────
# Find the module most correlated with any metabolite
max_idx <- which(abs(modTraitCor) == max(abs(modTraitCor)), arr.ind = TRUE)
best_module <- gsub("^ME", "", rownames(modTraitCor)[max_idx[1, 1]])
best_meta   <- colnames(modTraitCor)[max_idx[1, 2]]

cat("Strongest module-metabolite pair:", best_module, "~", best_meta, "\n")

# Gene significance & module membership
geneSignif  <- as.numeric(cor(datExpr, meta_filt[, best_meta], use = "p"))
moduleMembr <- as.numeric(cor(datExpr, MEs[, paste0("ME", best_module)], use = "p"))

mm_gs_df <- data.frame(
  MM = moduleMembr,
  GS = abs(geneSignif),
  Module = moduleColors,
  InModule = (moduleColors == best_module)
)

p_mmgs <- ggplot(mm_gs_df, aes(x = abs(MM), y = GS)) +
  geom_point(aes(color = InModule), size = 1.8, alpha = 0.7) +
  scale_color_manual(values = c("TRUE" = "#E64B35", "FALSE" = "grey75"),
                     labels = c("Other", best_module),
                     name = "Module") +
  geom_smooth(data = filter(mm_gs_df, InModule),
              method = "lm", se = TRUE, color = "#E64B35",
              fill = "#FDDBC7", linewidth = 0.8) +
  labs(title = paste0("Module Membership vs Gene Significance"),
       subtitle = paste0("Module: ", best_module, " | Metabolite: ",
                         shorten_name(best_meta, 30)),
       x = paste0("|Module Membership| (", best_module, ")"),
       y = paste0("|Gene Significance| for ", shorten_name(best_meta, 20))) +
  theme_pub

ggsave(paste0(RESULTS_DIR, "/10_WGCNA_MM_vs_GS.pdf"), p_mmgs,
       width = 8, height = 7, dpi = 600)

# ── Module Eigengene Bar Plot by Group ───────────────────────────────────────
me_long <- MEs %>%
  mutate(Sample = rownames(MEs), Group = groups) %>%
  pivot_longer(starts_with("ME"), names_to = "Module", values_to = "Eigengene") %>%
  group_by(Group, Module) %>%
  summarise(Mean = mean(Eigengene), SE = sd(Eigengene)/sqrt(n()), .groups = "drop")

p_me_bar <- ggplot(me_long, aes(x = Group, y = Mean, fill = Group)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.2) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.25) +
  facet_wrap(~ Module, scales = "free_y") +
  scale_fill_manual(values = pal_group) +
  labs(title = "Module Eigengene Expression Across Groups",
       y = "Eigengene Value") +
  theme_pub +
  theme(axis.title.x = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 8))

ggsave(paste0(RESULTS_DIR, "/11_WGCNA_eigengene_barplot.pdf"), p_me_bar,
       width = 12, height = 8, dpi = 600)

# ============================================================================
# 6. SUMMARY COMPOSITE FIGURE
# ============================================================================
cat("\n═══ Step 6: Composite Figure ═══\n")

p_composite <- (p_o2_score | p_nq) / (p_sft1 | p_mmgs) +
  plot_annotation(
    title    = "Multi-Omics Association Analysis: Transcriptome × Metabolome",
    subtitle = "O2PLS · Correlation · Nine-Quadrant · WGCNA",
    tag_levels = "A",
    theme = theme(
      plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 12, hjust = 0.5, color = "grey40")
    )
  )

ggsave(paste0(RESULTS_DIR, "/12_composite_figure.pdf"), p_composite,
       width = 16, height = 14, dpi = 600)

cat("\n════════════════════════════════════════════════\n")
cat("  All analyses complete! Results in ./results/\n")
cat("════════════════════════════════════════════════\n")
cat("Output files:\n")
cat("  01  O2PLS score plot\n")
cat("  02  O2PLS loading plot\n")
cat("  03  O2PLS variance decomposition\n")
cat("  04  Correlation heatmap (Gene × Metabolite)\n")
cat("  05  Nine-quadrant plot\n")
cat("  06  WGCNA sample dendrogram\n")
cat("  07  WGCNA soft-threshold selection\n")
cat("  08  WGCNA module dendrogram\n")
cat("  09  WGCNA module-metabolite heatmap\n")
cat("  10  WGCNA module membership vs gene significance\n")
cat("  11  WGCNA module eigengene barplot\n")
cat("  12  Composite summary figure\n")
