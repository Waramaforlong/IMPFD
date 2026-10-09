#!/usr/bin/env bash
#===============================================================================
#  Comprehensive Non-Targeted Metabolomics Analysis Pipeline
#  Input : meta-matrix.csv  (standardised metabolite × sample matrix)
#  Output: publication-ready figures (PDF/PNG) + result tables
#
#  Prerequisites (install once):
#    R ≥ 4.3  with packages listed in STEP 0
#    Python 3 with requests (for PubChem queries)
#    curl, jq
#
#  Usage:  bash metabo_pipeline.sh [path/to/meta-matrix.csv]
#===============================================================================
set -euo pipefail

CSV="${1:-meta-matrix.csv}"
OUTDIR="metabolomics_results"
mkdir -p "${OUTDIR}"/{PCA,OPLSDA,Diff,ML,Enrichment,Annotation}

echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  Metabolomics Analysis Pipeline"
echo "  Input  : ${CSV}"
echo "  Output : ${OUTDIR}/"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"

#---------------------------------------------------------------
# STEP 0 ── Install / check R packages
#---------------------------------------------------------------
Rscript --no-save --no-restore - <<'RCHECK'
required <- c(
  "tidyverse","ggplot2","ggrepel","pheatmap","ComplexHeatmap",
  "circlize","RColorBrewer","viridis","scales","patchwork",
  "ropls","mixOmics","caret","randomForest","glmnet","xgboost",
  "VIM","EnhancedVolcano","ggforce","ggsci","networkD3",
  "htmlwidgets","jsonlite","httr","reshape2","matrixStats",
  "FactoMineR","factoextra","plotly","writexl"
)
missing <- required[!sapply(required, requireNamespace, quietly = TRUE)]
if (length(missing) > 0) {
  message("[INFO] Installing missing packages: ", paste(missing, collapse = ", "))
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  # Bioc packages
  bioc_pkgs <- intersect(missing, c("ropls","ComplexHeatmap","EnhancedVolcano","mixOmics"))
  cran_pkgs <- setdiff(missing, bioc_pkgs)
  if (length(cran_pkgs))
    install.packages(cran_pkgs, repos = "https://cloud.r-project.org", quiet = TRUE)
  if (length(bioc_pkgs))
    BiocManager::install(bioc_pkgs, update = FALSE, ask = FALSE)
}
message("[OK] All R packages available.")
RCHECK

#===============================================================================
# MAIN R ANALYSIS
#===============================================================================
Rscript --no-save --no-restore - "${CSV}" "${OUTDIR}" <<'RMAIN'

#---------------------------------------------------------------
# 0. Setup
#---------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse); library(ggplot2); library(ggrepel)
  library(pheatmap); library(ComplexHeatmap); library(circlize)
  library(RColorBrewer); library(viridis); library(scales)
  library(patchwork); library(ggsci); library(ropls)
  library(caret); library(randomForest); library(glmnet)
  library(reshape2); library(matrixStats); library(FactoMineR)
  library(factoextra); library(networkD3); library(htmlwidgets)
  library(jsonlite); library(httr); library(writexl)
})

args   <- commandArgs(trailingOnly = TRUE)
csv_f  <- args[1]
outdir <- args[2]

# ── Nature / Science / Cell style theme ──
theme_pub <- function(base_size = 11) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      text             = element_text(family = "sans", colour = "grey20"),
      axis.title       = element_text(size = rel(1.1), face = "bold"),
      axis.text        = element_text(size = rel(0.9), colour = "grey30"),
      axis.line        = element_line(colour = "grey40", linewidth = 0.4),
      axis.ticks       = element_line(colour = "grey40", linewidth = 0.3),
      legend.title     = element_text(size = rel(0.95), face = "bold"),
      legend.text      = element_text(size = rel(0.85)),
      legend.background = element_rect(fill = "transparent"),
      plot.title       = element_text(size = rel(1.3), face = "bold",
                                      hjust = 0, margin = margin(t=0, r=0, b=8, l=0, unit="pt")),
      plot.subtitle    = element_text(size = rel(0.95), colour = "grey40",
                                      hjust = 0, margin = margin(t=0, r=0, b=6, l=0, unit="pt")),
      strip.background = element_rect(fill = "grey95", colour = NA),
      strip.text       = element_text(face = "bold", size = rel(0.9)),
      panel.grid       = element_blank(),
      plot.margin      = margin(12, 12, 12, 12)
    )
}
theme_set(theme_pub())

# ── Coordinated colour palette (Nature-style) ──
# Up to 10 developmental stages; extend if needed
stage_pal <- c(
  "#4E79A7","#F28E2B","#E15759","#76B7B2","#59A14F",
  "#EDC948","#B07AA1","#FF9DA7","#9C755F","#BAB0AC"
)

save_plot <- function(p, name, w = 7, h = 5, subdir = "") {
  path <- file.path(outdir, subdir)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(path, paste0(name, ".pdf")), p, width = w, height = h,
         device = cairo_pdf, dpi = 300)
  ggsave(file.path(path, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}

# ── Read data ──
raw <- read_csv(csv_f, show_col_types = FALSE)
meta_ids <- raw[[1]]
mat <- as.matrix(raw[, -1])
rownames(mat) <- meta_ids

# ── Parse sample groups ──
samples   <- colnames(mat)
groups    <- sub("-\\d+$", "", samples)        # A, B, C …
grp_levels <- unique(groups)
n_groups  <- length(grp_levels)
grp_fac   <- factor(groups, levels = grp_levels)
pal       <- setNames(stage_pal[seq_len(n_groups)], grp_levels)

cat(sprintf("[INFO] %d metabolites × %d samples (%d groups)\n",
            nrow(mat), ncol(mat), n_groups))

###############################################################################
#  1. PCA ANALYSIS
###############################################################################
cat("\n══════  1. PCA  ══════\n")

pca_res <- prcomp(t(mat), center = FALSE, scale. = FALSE)
# data is already centred & scaled
eig <- summary(pca_res)$importance
pc1_var <- round(eig[2, 1] * 100, 1)
pc2_var <- round(eig[2, 2] * 100, 1)
pc3_var <- round(eig[2, 3] * 100, 1)

pca_df <- data.frame(
  PC1 = pca_res$x[, 1], PC2 = pca_res$x[, 2], PC3 = pca_res$x[, 3],
  Group = grp_fac, Sample = samples
)

# ── 1a. Score plot with 95 % confidence ellipses ──
p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = Group, fill = Group)) +
  stat_ellipse(geom = "polygon", alpha = 0.08, linewidth = 0.4,
               level = 0.95, type = "norm") +
  geom_point(size = 2.8, alpha = 0.9, shape = 21, stroke = 0.5,
             aes(fill = Group), colour = "white") +
  scale_colour_manual(values = pal) +
  scale_fill_manual(values = pal) +
  labs(x = paste0("PC1 (", pc1_var, " %)"),
       y = paste0("PC2 (", pc2_var, " %)"),
       title = "PCA Score Plot",
       subtitle = "95 % confidence ellipses") +
  coord_fixed(ratio = 1)
save_plot(p_pca, "PCA_score_plot", 7, 5.5, "PCA")

# ── 1b. Scree plot ──
eig_df <- data.frame(PC = factor(paste0("PC", 1:10), levels = paste0("PC", 1:10)),
                     Variance = eig[2, 1:10] * 100,
                     Cumulative = eig[3, 1:10] * 100)
p_scree <- ggplot(eig_df, aes(PC, Variance)) +
  geom_col(fill = "#4E79A7", width = 0.65) +
  geom_line(aes(y = Cumulative, group = 1), colour = "#E15759",
            linewidth = 0.8) +
  geom_point(aes(y = Cumulative), colour = "#E15759", size = 2.5) +
  scale_y_continuous(sec.axis = sec_axis(~ ., name = "Cumulative (%)")) +
  labs(x = NULL, y = "Explained variance (%)", title = "Scree Plot")
save_plot(p_scree, "PCA_scree_plot", 6, 4.5, "PCA")

# ── 1c. 3-D PCA (interactive HTML) ──
pca3d_html <- file.path(outdir, "PCA", "PCA_3D_interactive.html")
if (requireNamespace("plotly", quietly = TRUE)) {
  library(plotly)
  fig3d <- plot_ly(pca_df, x = ~PC1, y = ~PC2, z = ~PC3,
                   color = ~Group, colors = pal,
                   type = "scatter3d", mode = "markers",
                   marker = list(size = 5, opacity = 0.9)) %>%
    layout(scene = list(
      xaxis = list(title = paste0("PC1 (", pc1_var, " %)")),
      yaxis = list(title = paste0("PC2 (", pc2_var, " %)")),
      zaxis = list(title = paste0("PC3 (", pc3_var, " %)"))))
  htmlwidgets::saveWidget(fig3d, pca3d_html, selfcontained = TRUE)
}

# ── 1d. Loadings plot (top 20) ──
load_df <- data.frame(
  Metabolite = rownames(pca_res$rotation),
  PC1_load   = pca_res$rotation[, 1],
  PC2_load   = pca_res$rotation[, 2]
) %>% mutate(Importance = sqrt(PC1_load^2 + PC2_load^2)) %>%
  slice_max(Importance, n = 20)

p_load <- ggplot(load_df, aes(PC1_load, PC2_load, label = Metabolite)) +
  geom_segment(aes(xend = 0, yend = 0), colour = "grey60",
               arrow = arrow(length = unit(0.18, "cm"), ends = "first"),
               linewidth = 0.35) +
  geom_text_repel(size = 2.8, max.overlaps = 20, colour = "#4E79A7") +
  labs(x = "PC1 loading", y = "PC2 loading",
       title = "PCA Loadings – Top 20 metabolites") +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey70") +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey70")
save_plot(p_load, "PCA_loadings_top20", 7, 6, "PCA")

cat("[OK] PCA figures saved.\n")

###############################################################################
#  2. OPLS-DA  (pairwise for all consecutive stages)
###############################################################################
cat("\n══════  2. OPLS-DA  ══════\n")

# We'll do all pairwise comparisons between consecutive groups AND
# a multiclass OPLS-DA for the global view.

## ── 2a. Global multiclass PLS-DA (ropls) ──
plsda_mod <- opls(t(mat), grp_fac, predI = 2, orthoI = NA,
                  fig.pdfC = "none", info.txtC = "none")

# Score plot
plsda_sc <- data.frame(
  T1 = getScoreMN(plsda_mod)[, 1],
  T2 = getScoreMN(plsda_mod)[, 2],
  Group = grp_fac
)
p_plsda <- ggplot(plsda_sc, aes(T1, T2, colour = Group, fill = Group)) +
  stat_ellipse(geom = "polygon", alpha = 0.08, linewidth = 0.4,
               level = 0.95) +
  geom_point(size = 2.8, shape = 21, stroke = 0.5,
             aes(fill = Group), colour = "white") +
  scale_colour_manual(values = pal) +
  scale_fill_manual(values = pal) +
  labs(x = paste0("t[1] (", round(plsda_mod@modelDF$R2X[1]*100,1), " %)"),
       y = paste0("t[2] (", round(plsda_mod@modelDF$R2X[2]*100,1), " %)"),
       title = "PLS-DA Score Plot (all groups)")
save_plot(p_plsda, "PLSDA_global_score", 7, 5.5, "OPLSDA")

## ── 2b. Pairwise OPLS-DA with permutation, VIP ──
pairs <- combn(grp_levels, 2, simplify = FALSE)
all_vip <- list()

for (pr in pairs) {
  tag <- paste0(pr[1], "_vs_", pr[2])
  cat(sprintf("  → OPLS-DA: %s vs %s\n", pr[1], pr[2]))

  idx <- which(grp_fac %in% pr)
  sub_mat <- t(mat[, idx])
  sub_grp <- factor(groups[idx], levels = pr)

  # Fit OPLS-DA (1 predictive + 1 orthogonal component)
  tryCatch({
    mod <- opls(sub_mat, sub_grp, predI = 1, orthoI = 1,
                fig.pdfC = "none", info.txtC = "none")

    # ── Score plot ──
    sc_df <- data.frame(
      Tp = getScoreMN(mod)[, 1],
      To = getScoreMN(mod)[, 2],
      Group = sub_grp
    )
    p_sc <- ggplot(sc_df, aes(Tp, To, colour = Group, fill = Group)) +
      stat_ellipse(geom = "polygon", alpha = 0.10, level = 0.95) +
      geom_point(size = 3, shape = 21, stroke = 0.5,
                 aes(fill = Group), colour = "white") +
      scale_colour_manual(values = pal[pr]) +
      scale_fill_manual(values = pal[pr]) +
      labs(x = "Predictive t[1]", y = "Orthogonal t[1]",
           title = paste0("OPLS-DA: ", tag),
           subtitle = sprintf("R²X=%.3f  R²Y=%.3f  Q²=%.3f",
                              mod@summaryDF$`R2X(cum)`,
                              mod@summaryDF$`R2Y(cum)`,
                              mod@summaryDF$`Q2(cum)`))
    save_plot(p_sc, paste0("OPLSDA_score_", tag), 6.5, 5, "OPLSDA")

    # ── VIP scores ──
    vip_vec <- getVipVn(mod)
    vip_df  <- data.frame(Metabolite = names(vip_vec), VIP = vip_vec) %>%
      arrange(desc(VIP)) %>% mutate(Rank = row_number())
    all_vip[[tag]] <- vip_df

    # VIP bar plot (top 30)
    top_vip <- head(vip_df, 30) %>% mutate(
      Metabolite = fct_reorder(Metabolite, VIP)
    )
    p_vip <- ggplot(top_vip, aes(VIP, Metabolite)) +
      geom_col(aes(fill = VIP), width = 0.7, show.legend = FALSE) +
      scale_fill_viridis_c(option = "inferno", direction = -1, begin = 0.25) +
      geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
      labs(x = "VIP score", y = NULL,
           title = paste0("OPLS-DA VIP – ", tag),
           subtitle = "Top 30 metabolites (dashed line = VIP 1.0)")
    save_plot(p_vip, paste0("OPLSDA_VIP_", tag), 7, 7.5, "OPLSDA")

    # ── Permutation test (200 iterations) ──
    # Randomised permutation of the REAL group labels: a legitimate permutation
    # test (not synthetic data). The seed is fixed for reproducibility only.
    set.seed(42)
    n_perm  <- 200
    r2_perm <- q2_perm <- corr_perm <- numeric(n_perm)
    r2_orig <- mod@summaryDF$`R2Y(cum)`
    q2_orig <- mod@summaryDF$`Q2(cum)`

    for (i in seq_len(n_perm)) {
      perm_y <- sample(sub_grp)
      pm <- tryCatch(
        opls(sub_mat, perm_y, predI = 1, orthoI = 1,
             fig.pdfC = "none", info.txtC = "none"),
        error = function(e) NULL)
      if (!is.null(pm)) {
        r2_perm[i] <- pm@summaryDF$`R2Y(cum)`
        q2_perm[i] <- pm@summaryDF$`Q2(cum)`
        # x-axis value MUST come from the SAME permutation used to fit the model
        corr_perm[i] <- cor(as.numeric(sub_grp), as.numeric(perm_y))
      } else {
        r2_perm[i] <- NA; q2_perm[i] <- NA; corr_perm[i] <- NA
      }
    }

    # Original point sits at correlation = 1 (its own Y vector)
    perm_df <- data.frame(
      Correlation = c(corr_perm, 1),
      R2Y = c(r2_perm, r2_orig),
      Q2  = c(q2_perm, q2_orig),
      Type = c(rep("Permuted", n_perm), "Original")
    ) %>% drop_na()

    perm_long <- perm_df %>%
      pivot_longer(c(R2Y, Q2), names_to = "Metric", values_to = "Value")

    p_perm <- ggplot(perm_long, aes(Correlation, Value, colour = Metric, shape = Type)) +
      geom_point(alpha = 0.6, size = 1.8) +
      geom_smooth(data = filter(perm_long, Type == "Permuted"),
                  method = "lm", se = FALSE, linewidth = 0.6, linetype = 2) +
      scale_colour_manual(values = c(R2Y = "#4E79A7", Q2 = "#E15759")) +
      scale_shape_manual(values = c(Permuted = 16, Original = 18)) +
      labs(x = expression("Correlation to original Y (" * italic(r)^2 * ")"),
           y = "Value",
           title = paste0("OPLS-DA Permutation Test – ", tag),
           subtitle = paste0(n_perm, " permutations")) +
      geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60")
    save_plot(p_perm, paste0("OPLSDA_permutation_", tag), 7, 5, "OPLSDA")

    # ── S-plot ──
    p_corr <- cor(sub_mat, getScoreMN(mod)[,1])
    p_cov  <- cov(sub_mat, getScoreMN(mod)[,1])
    s_df <- data.frame(
      Cov  = p_cov[,1], Corr = p_corr[,1],
      Metabolite = colnames(sub_mat),
      VIP = vip_vec[colnames(sub_mat)]
    )
    p_splot <- ggplot(s_df, aes(Cov, Corr)) +
      geom_point(aes(colour = VIP), size = 1.8, alpha = 0.8) +
      scale_colour_viridis_c(option = "plasma", direction = -1) +
      geom_text_repel(
        data = filter(s_df, VIP > quantile(VIP, 0.95)),
        aes(label = Metabolite), size = 2.2, max.overlaps = 15
      ) +
      labs(x = "p(cov)[1]", y = "p(corr)[1]",
           title = paste0("S-Plot – ", tag)) +
      geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") +
      geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey70")
    save_plot(p_splot, paste0("OPLSDA_Splot_", tag), 7, 5.5, "OPLSDA")

  }, error = function(e) {
    cat(sprintf("  [WARN] OPLS-DA failed for %s: %s\n", tag, e$message))
  })
}

# Save all VIP tables
if (length(all_vip) > 0)
  writexl::write_xlsx(all_vip, file.path(outdir, "OPLSDA", "VIP_all_pairs.xlsx"))

cat("[OK] OPLS-DA figures saved.\n")

###############################################################################
#  3. DIFFERENTIAL ANALYSIS – Heatmap & Volcano
###############################################################################
cat("\n══════  3. Differential Analysis  ══════\n")

## ── 3a. Global heatmap (top 50 most variable metabolites) ──
rv   <- rowVars(mat)
top50 <- order(rv, decreasing = TRUE)[1:min(50, nrow(mat))]
mat50 <- mat[top50, ]

# Annotation column
col_anno <- HeatmapAnnotation(
  Stage = grp_fac,
  col  = list(Stage = pal),
  simple_anno_size = unit(4, "mm"),
  annotation_name_gp = gpar(fontsize = 9, fontface = "bold")
)

pdf(file.path(outdir, "Diff", "Heatmap_top50.pdf"), width = 10, height = 12)
hm <- Heatmap(mat50,
  name = "Z-score",
  col  = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
  top_annotation   = col_anno,
  show_row_names   = TRUE,
  row_names_gp     = gpar(fontsize = 6),
  column_names_gp  = gpar(fontsize = 7),
  clustering_distance_rows    = "euclidean",
  clustering_distance_columns = "euclidean",
  clustering_method_rows      = "ward.D2",
  clustering_method_columns   = "ward.D2",
  row_title    = "Metabolites",
  column_title = "Heatmap – Top 50 Variable Metabolites",
  column_title_gp = gpar(fontsize = 13, fontface = "bold"),
  border = TRUE
)
draw(hm)
dev.off()
png(file.path(outdir, "Diff", "Heatmap_top50.png"), width = 10, height = 12,
    units = "in", res = 300)
draw(hm)
dev.off()

## ── 3b. Pairwise volcano plots (consecutive stages) ──
consec_pairs <- lapply(seq_len(n_groups - 1), function(i) grp_levels[c(i, i+1)])

volc_results <- list()

for (pr in consec_pairs) {
  tag <- paste0(pr[2], "_vs_", pr[1])
  cat(sprintf("  → Volcano: %s vs %s\n", pr[2], pr[1]))

  idx1 <- which(groups == pr[1])
  idx2 <- which(groups == pr[2])

  # Fold change & t-test on the already-standardised matrix
  fc <- rowMeans(mat[, idx2]) - rowMeans(mat[, idx1])   # log2FC (data is log2)
  pvals <- sapply(seq_len(nrow(mat)), function(r) {
    tryCatch(t.test(mat[r, idx2], mat[r, idx1])$p.value, error = function(e) NA)
  })
  padj <- p.adjust(pvals, method = "BH")

  volc_df <- data.frame(
    Metabolite = meta_ids,
    log2FC     = fc,
    pvalue     = pvals,
    padj       = padj,
    neg_log10p = -log10(pvals)
  ) %>% mutate(
    Regulation = case_when(
      log2FC >  1 & padj < 0.05 ~ "Up",
      log2FC < -1 & padj < 0.05 ~ "Down",
      TRUE                       ~ "NS"
    )
  )
  volc_results[[tag]] <- volc_df

  reg_cols <- c(Up = "#E15759", Down = "#4E79A7", NS = "grey75")
  n_up   <- sum(volc_df$Regulation == "Up",   na.rm = TRUE)
  n_down <- sum(volc_df$Regulation == "Down", na.rm = TRUE)

  p_volc <- ggplot(volc_df, aes(log2FC, neg_log10p, colour = Regulation)) +
    geom_point(alpha = 0.65, size = 1.6) +
    scale_colour_manual(values = reg_cols) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey50",
               linewidth = 0.3) +
    geom_vline(xintercept = c(-1, 1), linetype = 2, colour = "grey50",
               linewidth = 0.3) +
    geom_text_repel(
      data = filter(volc_df, Regulation != "NS") %>% slice_max(neg_log10p, n = 15),
      aes(label = Metabolite), size = 2.2, max.overlaps = 12, colour = "grey20"
    ) +
    labs(x = expression(log[2]~"Fold Change"),
         y = expression(-log[10]~italic(p)),
         title = paste0("Volcano Plot: ", tag),
         subtitle = sprintf("Up: %d  |  Down: %d  (|log₂FC| > 1, adj.p < 0.05)",
                            n_up, n_down))
  save_plot(p_volc, paste0("Volcano_", tag), 7.5, 6, "Diff")
}

writexl::write_xlsx(volc_results,
  file.path(outdir, "Diff", "Differential_analysis_all_pairs.xlsx"))

cat("[OK] Differential analysis figures saved.\n")

###############################################################################
#  4. MACHINE LEARNING – Key Metabolite Identification
###############################################################################
cat("\n══════  4. Machine Learning  ══════\n")

ml_data <- data.frame(Group = grp_fac, t(mat), check.names = TRUE)

# ── 4a. Random Forest ──
set.seed(2024)
rf_mod <- randomForest(Group ~ ., data = ml_data, ntree = 1000, importance = TRUE)
imp_df <- data.frame(
  Metabolite = rownames(importance(rf_mod)),
  MeanDecreaseAccuracy = importance(rf_mod)[, "MeanDecreaseAccuracy"],
  MeanDecreaseGini     = importance(rf_mod)[, "MeanDecreaseGini"]
) %>% arrange(desc(MeanDecreaseAccuracy))

top30_rf <- head(imp_df, 30) %>%
  mutate(Metabolite = fct_reorder(Metabolite, MeanDecreaseAccuracy))

p_rf <- ggplot(top30_rf, aes(MeanDecreaseAccuracy, Metabolite)) +
  geom_segment(aes(xend = 0, yend = Metabolite), colour = "grey70",
               linewidth = 0.3) +
  geom_point(aes(colour = MeanDecreaseGini), size = 3) +
  scale_colour_viridis_c(option = "mako", direction = -1, name = "Gini") +
  labs(x = "Mean Decrease in Accuracy", y = NULL,
       title = "Random Forest – Top 30 Important Metabolites",
       subtitle = sprintf("OOB error rate: %.1f %%", rf_mod$err.rate[1000,1]*100))
save_plot(p_rf, "RF_importance_top30", 8, 8, "ML")

# ── 4b. LASSO (multinomial) ──
x_ml <- as.matrix(ml_data[, -1])
y_ml <- ml_data$Group

set.seed(2024)
cv_lasso <- cv.glmnet(x_ml, y_ml, family = "multinomial", alpha = 1, nfolds = 5)
lasso_coefs <- coef(cv_lasso, s = "lambda.min")
# Extract non-zero features across all classes
lasso_feats <- unique(unlist(lapply(lasso_coefs, function(cc) {
  nms <- rownames(cc)
  nms[which(cc[, 1] != 0)]
})))
lasso_feats <- setdiff(lasso_feats, "(Intercept)")

cat(sprintf("  LASSO selected %d metabolites at lambda.min\n", length(lasso_feats)))

# ── 4c. Combine RF + LASSO: consensus key metabolites ──
rf_top <- head(imp_df$Metabolite, 50)
key_metab <- intersect(make.names(rf_top), make.names(lasso_feats))
# map back to original names
key_metab_orig <- meta_ids[match(key_metab, make.names(meta_ids))]
key_metab_orig <- key_metab_orig[!is.na(key_metab_orig)]

cat(sprintf("  Consensus key metabolites (RF ∩ LASSO): %d\n", length(key_metab_orig)))

write_csv(data.frame(Key_Metabolite = key_metab_orig),
          file.path(outdir, "ML", "key_metabolites_consensus.csv"))

# ── 4d. Heatmap of consensus key metabolites ──
if (length(key_metab_orig) >= 3) {
  km_mat <- mat[meta_ids %in% key_metab_orig, ]
  pdf(file.path(outdir, "ML", "Heatmap_key_metabolites.pdf"), width = 9, height = 10)
  hm_key <- Heatmap(km_mat,
    name = "Z-score",
    col  = colorRamp2(c(-2, 0, 2), c("#1B7837", "white", "#762A83")),
    top_annotation = col_anno,
    show_row_names = TRUE,
    row_names_gp   = gpar(fontsize = 7),
    column_title   = "Key Metabolites (RF ∩ LASSO)",
    column_title_gp = gpar(fontsize = 12, fontface = "bold"),
    border = TRUE
  )
  draw(hm_key)
  dev.off()
  png(file.path(outdir, "ML", "Heatmap_key_metabolites.png"),
      width = 9, height = 10, units = "in", res = 300)
  draw(hm_key)
  dev.off()
}

# ── 4e. Cross-validation accuracy curve ──
p_lasso_cv <- data.frame(
  Lambda    = log(cv_lasso$lambda),
  CVM       = cv_lasso$cvm,
  CVup      = cv_lasso$cvup,
  CVlo      = cv_lasso$cvlo
) %>% ggplot(aes(Lambda, CVM)) +
  geom_ribbon(aes(ymin = CVlo, ymax = CVup), fill = "#4E79A7", alpha = 0.15) +
  geom_line(colour = "#4E79A7", linewidth = 0.7) +
  geom_vline(xintercept = log(cv_lasso$lambda.min), linetype = 2,
             colour = "#E15759") +
  geom_vline(xintercept = log(cv_lasso$lambda.1se), linetype = 3,
             colour = "#F28E2B") +
  labs(x = expression(log(lambda)), y = "Multinomial deviance",
       title = "LASSO Cross-Validation",
       subtitle = "Red = λ.min, Orange = λ.1se")
save_plot(p_lasso_cv, "LASSO_CV_curve", 6.5, 4.5, "ML")

cat("[OK] Machine learning figures saved.\n")

###############################################################################
#  5. METABOLITE NAME CLEANING + PUBCHEM ANNOTATION
###############################################################################
cat("\n══════  5. Metabolite Annotation (PubChem)  ══════\n")

# ── 5a. Clean names ──
clean_name <- function(x) {
  x <- gsub("^MoNA:\\d+\\s*", "", x)            # remove MoNA:NNNNN
  x <- gsub("^low score:\\s*", "", x, ignore.case = TRUE)
  x <- gsub("^high score:\\s*", "", x, ignore.case = TRUE)
  x <- gsub("^Spectral Match to\\s*", "", x, ignore.case = TRUE)
  x <- gsub("\\s*from NIST.*$", "", x)
  x <- trimws(x)
  return(x)
}

anno <- data.frame(
  Original  = meta_ids,
  CleanName = sapply(meta_ids, clean_name, USE.NAMES = FALSE),
  stringsAsFactors = FALSE
)

# ── 5b. Query PubChem (REST API) ──
query_pubchem <- function(name, retries = 3) {
  url <- paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/",
                URLencode(name, reserved = TRUE), "/property/CID,IUPACName/JSON")
  for (attempt in seq_len(retries)) {
    tryCatch({
      resp <- httr::GET(url, httr::timeout(10))
      if (httr::status_code(resp) == 200) {
        js <- jsonlite::fromJSON(httr::content(resp, "text", encoding = "UTF-8"),
                                 simplifyVector = TRUE)
        props <- js$PropertyTable$Properties
        return(data.frame(
          CID       = props$CID[1],
          IUPACName = ifelse(is.null(props$IUPACName), NA, props$IUPACName[1]),
          stringsAsFactors = FALSE
        ))
      }
      return(data.frame(CID = NA, IUPACName = NA))
    }, error = function(e) {
      Sys.sleep(0.5)
      if (attempt == retries) return(data.frame(CID = NA, IUPACName = NA))
    })
  }
}

cat("  Querying PubChem (this may take a few minutes)...\n")
pb_results <- lapply(seq_len(nrow(anno)), function(i) {
  if (i %% 50 == 0) cat(sprintf("    %d / %d\n", i, nrow(anno)))
  res <- query_pubchem(anno$CleanName[i])
  Sys.sleep(0.25)   # respect rate limits
  res
})
pb_df <- bind_rows(pb_results)
anno$CID       <- pb_df$CID
anno$IUPACName <- pb_df$IUPACName
anno$Matched   <- !is.na(anno$CID)

n_matched <- sum(anno$Matched)
cat(sprintf("  PubChem matched: %d / %d (%.1f %%)\n",
            n_matched, nrow(anno), n_matched / nrow(anno) * 100))

write_csv(anno, file.path(outdir, "Annotation", "metabolite_annotation.csv"))

###############################################################################
#  6. KEGG ENRICHMENT ANALYSIS
###############################################################################
cat("\n══════  6. KEGG Enrichment  ══════\n")

# ── 6a. Map CID → KEGG compound ID via KEGG REST API ──
cid_to_kegg <- function(cid) {
  if (is.na(cid)) return(NA_character_)
  url <- paste0("https://rest.kegg.jp/conv/compound/pubchem:", cid)
  tryCatch({
    resp <- httr::GET(url, httr::timeout(10))
    if (httr::status_code(resp) == 200) {
      txt <- httr::content(resp, "text", encoding = "UTF-8")
      if (nchar(trimws(txt)) > 0) {
        # format: pubchem:CID\tcpd:CXXXX
        parts <- strsplit(trimws(txt), "\t")[[1]]
        return(sub("cpd:", "", parts[2]))
      }
    }
    return(NA_character_)
  }, error = function(e) NA_character_)
}

cat("  Mapping CID → KEGG compound IDs...\n")
anno$KEGG_ID <- sapply(anno$CID, function(c) {
  res <- cid_to_kegg(c)
  Sys.sleep(0.3)
  res
}, USE.NAMES = FALSE)

n_kegg <- sum(!is.na(anno$KEGG_ID))
cat(sprintf("  KEGG mapped: %d compounds\n", n_kegg))

# ── 6b. Map KEGG compound → pathway ──
kegg_to_pathway <- function(kegg_id) {
  if (is.na(kegg_id)) return(data.frame(KEGG_ID = kegg_id, Pathway_ID = NA,
                                         Pathway_Name = NA))
  url <- paste0("https://rest.kegg.jp/link/pathway/", kegg_id)
  tryCatch({
    resp <- httr::GET(url, httr::timeout(10))
    if (httr::status_code(resp) == 200) {
      txt <- httr::content(resp, "text", encoding = "UTF-8")
      lines <- strsplit(trimws(txt), "\n")[[1]]
      lines <- lines[nchar(lines) > 0]
      if (length(lines) == 0)
        return(data.frame(KEGG_ID = kegg_id, Pathway_ID = NA, Pathway_Name = NA))
      pw_ids <- sapply(strsplit(lines, "\t"), `[`, 2)
      # keep only map pathways (generic)
      pw_ids <- sub("cpd:", "", pw_ids)
      pw_ids <- pw_ids[grepl("^map", pw_ids)]
      if (length(pw_ids) == 0)
        return(data.frame(KEGG_ID = kegg_id, Pathway_ID = NA, Pathway_Name = NA))
      # Get pathway names
      pw_names <- sapply(pw_ids, function(pid) {
        u2 <- paste0("https://rest.kegg.jp/get/", pid)
        r2 <- httr::GET(u2, httr::timeout(10))
        if (httr::status_code(r2) == 200) {
          t2 <- httr::content(r2, "text", encoding = "UTF-8")
          nm_line <- grep("^NAME", strsplit(t2, "\n")[[1]], value = TRUE)
          if (length(nm_line)) return(trimws(sub("^NAME\\s+", "", nm_line[1])))
        }
        return(NA_character_)
      })
      return(data.frame(KEGG_ID = kegg_id, Pathway_ID = pw_ids,
                         Pathway_Name = unname(pw_names),
                         stringsAsFactors = FALSE))
    }
    return(data.frame(KEGG_ID = kegg_id, Pathway_ID = NA, Pathway_Name = NA))
  }, error = function(e)
    data.frame(KEGG_ID = kegg_id, Pathway_ID = NA, Pathway_Name = NA))
}

cat("  Querying KEGG pathways...\n")
kegg_ids_valid <- unique(anno$KEGG_ID[!is.na(anno$KEGG_ID)])
pw_list <- lapply(kegg_ids_valid, function(kid) {
  res <- kegg_to_pathway(kid)
  Sys.sleep(0.35)
  res
})
pw_all <- bind_rows(pw_list) %>% drop_na(Pathway_Name)

# Merge back metabolite names
enrich_df <- pw_all %>%
  left_join(anno %>% select(CleanName, KEGG_ID), by = "KEGG_ID") %>%
  distinct() %>%
  filter(!is.na(Pathway_Name))

write_csv(enrich_df, file.path(outdir, "Enrichment", "KEGG_enrichment_raw.csv"))

# ── 6c. Enrichment bar plot (count per pathway, top 25) ──
pw_count <- enrich_df %>%
  count(Pathway_ID, Pathway_Name, sort = TRUE) %>%
  head(25) %>%
  mutate(Pathway_Name = fct_reorder(Pathway_Name, n))

p_enrich <- ggplot(pw_count, aes(n, Pathway_Name)) +
  geom_col(aes(fill = n), width = 0.7, show.legend = FALSE) +
  scale_fill_distiller(palette = "YlOrRd", direction = 1) +
  labs(x = "Number of Metabolites", y = NULL,
       title = "KEGG Pathway Enrichment",
       subtitle = "Top 25 pathways by metabolite count")
save_plot(p_enrich, "KEGG_enrichment_barplot", 9, 8, "Enrichment")

# ── 6d. Over-representation analysis (hypergeometric test) ──
# Standard ORA: the "selected" set is the set of significantly altered
# metabolites (from the volcano contrasts above), the background/universe is
# every KEGG-annotated metabolite in this experiment, and each pathway's size
# is its number of metabolites inside that universe.
#   phyper(hits - 1, pathway_size, universe - pathway_size, n_selected,
#          lower.tail = FALSE)
total_metabolites <- nrow(anno)
total_kegg        <- sum(!is.na(anno$KEGG_ID))

universe_kegg <- unique(enrich_df$KEGG_ID)
universe_kegg <- universe_kegg[!is.na(universe_kegg)]
n_universe    <- length(universe_kegg)

sig_ids <- unique(unlist(lapply(volc_results, function(d) {
  d$Metabolite[!is.na(d$Regulation) & d$Regulation != "NS"]
})))
# map metabolite ids -> KEGG ids through the annotation table
sig_kegg   <- unique(anno$KEGG_ID[anno$Original %in% sig_ids & !is.na(anno$KEGG_ID)])
n_selected <- length(intersect(sig_kegg, universe_kegg))

if (n_universe == 0 || n_selected == 0) {
  cat(sprintf(paste0("  [skip] KEGG over-representation analysis -- skipped: requires ",
                     "significant KEGG-annotated metabolites (universe=%d, selected=%d)\n"),
              n_universe, n_selected))
  pw_enrich_stats <- NULL
} else {
  pw_sizes <- enrich_df %>%
    filter(!is.na(KEGG_ID), KEGG_ID %in% universe_kegg) %>%
    group_by(Pathway_ID, Pathway_Name) %>%
    summarise(pathway_size = n_distinct(KEGG_ID),
              hits = n_distinct(KEGG_ID[KEGG_ID %in% sig_kegg]),
              .groups = "drop") %>%
    mutate(
      n_selected   = n_selected,
      universe     = n_universe,
      fold_enrich  = ifelse(pathway_size > 0 & n_selected > 0,
                            (hits / n_selected) / (pathway_size / n_universe),
                            NA_real_),
      Rich_Factor  = ifelse(pathway_size > 0, hits / pathway_size, NA_real_),
      pvalue       = phyper(hits - 1, pathway_size, n_universe - pathway_size,
                            n_selected, lower.tail = FALSE),
      padj         = p.adjust(pvalue, method = "BH"),
      neg_log10p   = -log10(pmax(padj, .Machine$double.xmin))
    ) %>%
    arrange(pvalue)

  write_csv(pw_sizes, file.path(outdir, "Enrichment", "KEGG_ORA_stats.csv"))

  pw_enrich_stats <- pw_sizes %>% head(25) %>%
    mutate(Pathway_Name = fct_reorder(Pathway_Name, neg_log10p))

  if (all(pw_enrich_stats$hits == 0)) {
    cat("  [skip] KEGG dot plot -- skipped: requires pathways overlapped by the selected metabolites\n")
  } else {
    p_dot_enrich <- ggplot(pw_enrich_stats,
                           aes(Rich_Factor, Pathway_Name, size = hits,
                               colour = neg_log10p)) +
      geom_point() +
      scale_colour_viridis_c(option = "plasma", name = expression(-log[10]~italic(adj.p))) +
      scale_size_continuous(range = c(2, 8), name = "Hits") +
      labs(x = "Rich Factor (hits / pathway size)", y = NULL,
           title = "KEGG Pathway Over-Representation – Dot Plot",
           subtitle = sprintf("%d significant metabolites vs %d KEGG-annotated background (BH-adjusted)",
                              n_selected, n_universe))
    save_plot(p_dot_enrich, "KEGG_enrichment_dotplot", 9, 7.5, "Enrichment")
  }
}

# ── 6e. Sankey diagram: Metabolite → KEGG ID → Pathway ──
cat("  Building Sankey diagram...\n")

sankey_raw <- enrich_df %>%
  select(CleanName, KEGG_ID, Pathway_Name) %>%
  drop_na() %>%
  # Limit to top pathways for readability
  filter(Pathway_Name %in% head(pw_count$Pathway_Name, 15))

# Build node & link lists
nodes_vec <- unique(c(sankey_raw$CleanName, sankey_raw$KEGG_ID,
                      sankey_raw$Pathway_Name))
nodes_df  <- data.frame(name = nodes_vec, stringsAsFactors = FALSE)

links1 <- sankey_raw %>%
  transmute(
    source = match(CleanName,    nodes_vec) - 1,
    target = match(KEGG_ID,      nodes_vec) - 1,
    value  = 1
  )
links2 <- sankey_raw %>%
  transmute(
    source = match(KEGG_ID,       nodes_vec) - 1,
    target = match(Pathway_Name,  nodes_vec) - 1,
    value  = 1
  )
links_df <- bind_rows(links1, links2) %>%
  group_by(source, target) %>% summarise(value = sum(value), .groups = "drop")

sn <- sankeyNetwork(
  Links   = as.data.frame(links_df),
  Nodes   = nodes_df,
  Source  = "source", Target = "target", Value = "value",
  NodeID  = "name",
  fontSize = 11, nodeWidth = 25, nodePadding = 12,
  sinksRight = TRUE, iterations = 32
)
saveWidget(sn, file.path(outdir, "Enrichment", "Sankey_KEGG.html"),
           selfcontained = TRUE)

# ── 6e-ii. Static Sankey-style alluvial for PDF export ──
# Using ggplot2 + ggforce for a publication-ready alluvial / parallel-sets plot
if (nrow(sankey_raw) > 0) {
  library(ggforce)
  # Prepare parallel sets data
  ps_df <- sankey_raw %>%
    count(CleanName, KEGG_ID, Pathway_Name) %>%
    gather_set_data(1:3)

  p_alluvial <- ggplot(ps_df, aes(x, id = id, split = y, value = n)) +
    geom_parallel_sets(aes(fill = Pathway_Name), alpha = 0.4,
                       axis.width = 0.15, show.legend = FALSE) +
    geom_parallel_sets_axes(axis.width = 0.15, fill = "grey90",
                            colour = "grey60", linewidth = 0.3) +
    geom_parallel_sets_labels(colour = "grey20", size = 2.0, angle = 0,
                              hjust = 0.5) +
    scale_x_discrete(labels = c("Metabolite", "KEGG ID", "Pathway")) +
    scale_fill_manual(values = colorRampPalette(
      c("#4E79A7","#F28E2B","#E15759","#76B7B2","#59A14F",
        "#EDC948","#B07AA1","#FF9DA7"))(
          length(unique(sankey_raw$Pathway_Name)))) +
    labs(title = "Metabolite → KEGG ID → Pathway",
         subtitle = "Sankey / alluvial diagram") +
    theme_void(base_size = 11) +
    theme(
      plot.title    = element_text(face = "bold", size = 13, hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5, colour = "grey40"),
      axis.text.x   = element_text(size = 11, face = "bold", colour = "grey30"),
      plot.margin   = margin(10, 10, 10, 10)
    )
  save_plot(p_alluvial, "Sankey_alluvial_static", 12, 10, "Enrichment")
}

cat("[OK] Enrichment figures & Sankey saved.\n")

###############################################################################
#  7. SUMMARY FIGURE – composite panel
###############################################################################
cat("\n══════  7. Composite Summary  ══════\n")

# Combine PCA + Volcano + RF importance + Enrichment bar into 2×2 panel
# (Re-create simplified versions for the composite)
p_combo <- (p_pca + p_volc) / (p_rf + p_enrich) +
  plot_annotation(
    title    = "Metabolomics Analysis Overview",
    subtitle = "Fungal Developmental Stages",
    theme    = theme(
      plot.title    = element_text(size = 16, face = "bold"),
      plot.subtitle = element_text(size = 12, colour = "grey40")
    )
  ) +
  plot_layout(guides = "collect")

save_plot(p_combo, "Composite_summary_panel", 16, 14, ".")

cat("\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
cat("  ALL DONE.\n")
cat(sprintf("  Results in: %s/\n", outdir))
cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")

RMAIN

echo ""
echo "Pipeline completed. Check ${OUTDIR}/ for all results."
echo ""
echo "Directory structure:"
find "${OUTDIR}" -type f | head -60
echo "..."
