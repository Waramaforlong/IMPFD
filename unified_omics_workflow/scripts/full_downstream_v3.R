#!/usr/bin/env Rscript
################################################################################
# FUNGAL METABOLOMICS — COMPREHENSIVE DOWNSTREAM ANALYSIS
# Includes: PCA · OPLS-DA · Volcano · Heatmap · KEGG Enrichment · RF/SVM ML
# Coastal colour palette · Publication-quality figures
################################################################################
options(warn = 1)
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(ggrepel); library(tidyr)
  library(pheatmap); library(RColorBrewer); library(cowplot); library(scales)
  library(ropls); library(randomForest); library(caret); library(pROC)
})
# Optional packages (enrichment may not work without them)
has_enrichment <- requireNamespace("clusterProfiler", quietly=TRUE) &&
                  requireNamespace("KEGGREST", quietly=TRUE)
if (has_enrichment) {
  library(clusterProfiler); library(KEGGREST)
  cat("KEGG enrichment: AVAILABLE\n")
} else {
  cat("KEGG enrichment: NOT AVAILABLE (using metabolite class enrichment instead)\n")
}

# ── Coastal palette ───────────────────────────────────────────────────────────
coastal_pal <- c("#006D77","#83C5BE","#EDF6F9","#FFDDD2","#E29578",
                 "#264653","#2A9D8F","#E9C46A","#F4A261","#E76F51",
                 "#287271","#489FB5","#82C0CC","#BCD4E6","#A7C4C2","#D4A373")

theme_coastal <- function(base_size = 11) {
  theme_classic(base_size = base_size) + theme(
    text = element_text(colour = "#264653"),
    plot.title = element_text(size = rel(1.25), face = "bold", hjust = 0.5,
                               colour = "#006D77"),
    plot.subtitle = element_text(size = rel(0.85), hjust = 0.5,
                                  colour = "#287271"),
    axis.title = element_text(size = rel(1.0), face = "bold", colour = "#264653"),
    axis.text = element_text(size = rel(0.85), colour = "#287271"),
    axis.line = element_line(linewidth = 0.45, colour = "#83C5BE"),
    legend.title = element_text(size = rel(0.9), face = "bold", colour = "#264653"),
    legend.text = element_text(size = rel(0.8), colour = "#287271"),
    panel.grid.major = element_line(colour = "#EDF6F9", linewidth = 0.25),
    panel.grid.minor = element_blank()
  )
}

# ── Configuration ─────────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
pos_ft   <- if (length(args) >= 1) args[1] else "results_metabolome_v3/metab_results/pos/features/feature_table_raw.csv"
neg_ft   <- if (length(args) >= 2) args[2] else "results_metabolome_v3/metab_results/neg/features/feature_table_raw.csv"
pos_ann  <- if (length(args) >= 3) args[3] else "results_metabolome_v3/metab_results/pos/identification/metabolite_annotations.csv"
neg_ann  <- if (length(args) >= 4) args[4] else "results_metabolome_v3/metab_results/neg/identification/metabolite_annotations.csv"
out_dir  <- if (length(args) >= 5) args[5] else "results_metabolome_v3/final_results"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir, "figures"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir, "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir, "ml_results"), showWarnings = FALSE, recursive = TRUE)

fig_dir <- file.path(out_dir, "figures")
tbl_dir <- file.path(out_dir, "tables")
ml_dir  <- file.path(out_dir, "ml_results")

# ── Load data ─────────────────────────────────────────────────────────────────
cat("\n=== LOADING DATA ===\n")
load_ft <- function(fp, tag) {
  cat(sprintf("  %s: %s\n", tag, fp))
  ft <- read.csv(fp, stringsAsFactors = FALSE, check.names = FALSE)
  ft$feature_id <- paste0(tag, "_", ft$feature_id)
  ft$ion_mode <- tag
  return(ft)
}

pos <- load_ft(pos_ft, "POS")
neg <- load_ft(neg_ft, "NEG")

# Load annotations
pos_a <- read.csv(pos_ann, stringsAsFactors = FALSE)
neg_a <- read.csv(neg_ann, stringsAsFactors = FALSE)
pos_a$feature_id <- paste0("POS_", pos_a$feature_id)
neg_a$feature_id <- paste0("NEG_", neg_a$feature_id)

# Find common sample columns
pos_samps <- setdiff(colnames(pos), c("feature_id","mz","rt","ion_mode"))
neg_samps <- setdiff(colnames(neg), c("feature_id","mz","rt","ion_mode"))
common <- sort(intersect(pos_samps, neg_samps))
cat(sprintf("Common samples: %d\n", length(common)))

# Merge feature tables
pos_sub <- pos[, c("feature_id","mz","rt","ion_mode", common)]
neg_sub <- neg[, c("feature_id","mz","rt","ion_mode", common)]
merged <- rbind(pos_sub, neg_sub)

# Merge annotations
all_ann <- rbind(pos_a[, c("feature_id","matched_name","matched_formula",
                            "inchikey","metabolite_class","identification_level")],
                 neg_a[, c("feature_id","matched_name","matched_formula",
                            "inchikey","metabolite_class","identification_level")])

cat(sprintf("Merged: %d features × %d samples\n", nrow(merged), length(common)))

# ── Sample metadata ───────────────────────────────────────────────────────────
sample_ids <- common
groups <- gsub("-.*$", "", sample_ids)
meta <- data.frame(sample_id=sample_ids, group=groups, stringsAsFactors=FALSE)
uniq_groups <- sort(unique(groups))
ng <- length(uniq_groups)
cat(sprintf("Groups: %s\n", paste(uniq_groups, collapse=", ")))

# ── Normalization (log2-PQN) ──────────────────────────────────────────────────
cat("\n=== NORMALIZATION (log2-PQN) ===\n")
int_mat <- as.matrix(merged[, common])
rownames(int_mat) <- merged$feature_id
int_mat[!is.finite(int_mat)] <- 0

min_val <- min(int_mat[int_mat > 0], na.rm=TRUE) / 2
int_mat[int_mat == 0] <- min_val

ref <- apply(int_mat, 1, median, na.rm=TRUE); ref[ref == 0] <- 1
quot <- sweep(int_mat, 1, ref, "/")
pqn_f <- apply(quot, 2, median, na.rm=TRUE); pqn_f[pqn_f == 0] <- 1
log2_mat <- log2(sweep(int_mat, 2, pqn_f, "/") + 1)

# Filter constant features
row_vars <- apply(log2_mat, 1, var, na.rm=TRUE)
keep <- which(is.finite(row_vars) & row_vars > 0)
log2_f <- log2_mat[keep, ]
cat(sprintf("Non-constant features: %d / %d\n", nrow(log2_f), nrow(log2_mat)))

# ── 1. PCA ───────────────────────────────────────────────────────────────────
cat("\n=== 1. PCA ===\n")
pca <- prcomp(t(log2_f), center=TRUE, scale.=TRUE)
ve <- summary(pca)$importance[2,] * 100

pca_df <- data.frame(PC1=pca$x[,1], PC2=pca$x[,2],
                     PC3=if(ncol(pca$x)>=3) pca$x[,3] else 0,
                     sample_id=colnames(log2_f),
                     group=meta$group[match(colnames(log2_f), meta$sample_id)])

# PC1×PC2
p1 <- ggplot(pca_df, aes(PC1, PC2, fill=group)) +
  geom_hline(yintercept=0, linetype="dashed", colour="grey85", linewidth=0.3) +
  geom_vline(xintercept=0, linetype="dashed", colour="grey85", linewidth=0.3) +
  stat_ellipse(aes(colour=group), level=0.95, linewidth=0.6, linetype="longdash",
               show.legend=FALSE) +
  geom_point(size=5, shape=21, stroke=0.8, colour="white") +
  geom_text_repel(aes(label=sample_id), size=2.2, colour="grey40", max.overlaps=30,
                  segment.colour="grey80", segment.size=0.25) +
  scale_fill_manual(values=coastal_pal[1:ng]) +
  scale_colour_manual(values=coastal_pal[1:ng]) +
  labs(x=sprintf("PC1 (%.1f%%)", ve[1]), y=sprintf("PC2 (%.1f%%)", ve[2]),
       title="PCA Score Plot — Fungal Developmental Metabolome",
       subtitle="log2-PQN normalized · 95% confidence ellipse",
       fill="Stage") +
  theme_coastal()
ggsave(file.path(fig_dir,"01_PCA_scores.pdf"), p1, width=8, height=6.5, dpi=300)
ggsave(file.path(fig_dir,"01_PCA_scores.png"), p1, width=8, height=6.5, dpi=300)

# Scree
n_pc <- min(10, length(ve))
scree_df <- data.frame(PC=factor(1:n_pc,levels=1:n_pc), Var=ve[1:n_pc], Cum=cumsum(ve[1:n_pc]))
p_scree <- ggplot(scree_df, aes(PC, Var)) +
  geom_col(fill=coastal_pal[1], width=0.6, colour="white", linewidth=0.4) +
  geom_line(aes(x=as.numeric(PC), y=Cum), colour=coastal_pal[5], linewidth=1) +
  geom_point(aes(x=as.numeric(PC), y=Cum), colour=coastal_pal[5], size=3, shape=16) +
  geom_text(aes(x=as.numeric(PC), y=Cum, label=sprintf("%.0f%%",Cum)),
            vjust=-0.8, size=2.8, colour=coastal_pal[5]) +
  scale_y_continuous(name="Variance Explained (%)",
                     sec.axis=sec_axis(~., name="Cumulative (%)")) +
  labs(x="Principal Component", title="PCA Scree Plot") +
  theme_coastal() + theme(axis.title.y.right=element_text(colour=coastal_pal[5]))
ggsave(file.path(fig_dir,"02_PCA_scree.pdf"), p_scree, width=6.5, height=5, dpi=300)

write.csv(pca_df, file.path(tbl_dir,"PCA_scores.csv"), row.names=FALSE)
cat("PCA done\n")

# ── 2. OPLS-DA ───────────────────────────────────────────────────────────────
cat("\n=== 2. OPLS-DA (pairwise) ===\n")
comps <- combn(uniq_groups, 2, simplify=FALSE)
opl_summary <- data.frame()

for (comp in comps) {
  cn <- paste0(comp[1],"_vs_",comp[2])
  s1 <- meta$sample_id[meta$group==comp[1]]
  s2 <- meta$sample_id[meta$group==comp[2]]
  if (length(s1)<2 || length(s2)<2) next

  sids <- c(s1, s2)
  Y <- factor(c(rep(comp[1],length(s1)), rep(comp[2],length(s2))))
  mat <- t(log2_f[, sids, drop=FALSE]); mat[!is.finite(mat)] <- 0
  cv <- apply(mat, 2, var, na.rm=TRUE)
  mat <- mat[, which(is.finite(cv) & cv>0), drop=FALSE]
  if (ncol(mat)<3) next

  opl <- tryCatch({
    opls(mat, Y, predI=1, orthoI=1, scaleC="center", fig.pdfC="none", info.txtC="none")
  }, error=function(e){ cat(sprintf("  %s: FAILED - %s\n", cn, e$message)); return(NULL) })
  if (is.null(opl)) next

  t_ortho <- opl@scoreMN[,1]
  t_pred  <- opl@orthoScoreMN[,1]
  score_df <- data.frame(T_ortho=t_ortho, T_pred=t_pred, sample_id=sids, group=Y)

  p_opl <- ggplot(score_df, aes(T_pred, T_ortho, fill=group)) +
    geom_hline(yintercept=0, linetype="dashed", colour="grey85", linewidth=0.3) +
    geom_vline(xintercept=0, linetype="dashed", colour="grey85", linewidth=0.3) +
    stat_ellipse(aes(colour=group), level=0.95, linewidth=0.6, linetype="longdash",
                 show.legend=FALSE) +
    geom_point(size=4.5, shape=21, stroke=0.7, colour="white") +
    geom_text_repel(aes(label=sample_id), size=2.2, colour="grey40", max.overlaps=30) +
    scale_fill_manual(values=coastal_pal[c(1,5)]) +
    scale_colour_manual(values=coastal_pal[c(1,5)]) +
    labs(x=sprintf("T predictive (%.1f%%)", opl@modelDF$R2X[1]*100),
         y=sprintf("T orthogonal (%.1f%%)", opl@modelDF$R2X[2]*100),
         title=sprintf("OPLS-DA: %s vs %s", comp[1], comp[2]),
         subtitle=sprintf("R2Y=%.3f  Q2=%.3f", opl@modelDF$R2Y[1], opl@modelDF$Q2[1]),
         fill="Stage") + theme_coastal()
  ggsave(file.path(fig_dir, sprintf("OPLSDA_%s.pdf",cn)), p_opl, width=7, height=5.5, dpi=300)

  # VIP
  vip <- opl@vipVn
  vip_df <- data.frame(feature=names(vip), VIP=as.numeric(vip))[order(-as.numeric(vip)),]
  write.csv(head(vip_df,100), file.path(tbl_dir,sprintf("VIP_%s.csv",cn)), row.names=FALSE)

  opl_summary <- rbind(opl_summary, data.frame(
    Comparison=cn, R2X=opl@modelDF$R2X[1], R2Y=opl@modelDF$R2Y[1],
    Q2=opl@modelDF$Q2[1], stringsAsFactors=FALSE))
  cat(sprintf("  %s: R2X=%.3f R2Y=%.3f Q2=%.3f\n", cn,
              opl@modelDF$R2X[1], opl@modelDF$R2Y[1], opl@modelDF$Q2[1]))
}
write.csv(opl_summary, file.path(tbl_dir,"OPLSDA_summary.csv"), row.names=FALSE)
cat("OPLS-DA complete\n")

# ── 3. Differential Analysis ──────────────────────────────────────────────────
cat("\n=== 3. DIFFERENTIAL ANALYSIS ===\n")
ref_grp <- uniq_groups[1]   # A = earliest stage
trt_grp <- uniq_groups[length(uniq_groups)]  # E = latest stage

s_ref <- meta$sample_id[meta$group==ref_grp]
s_trt <- meta$sample_id[meta$group==trt_grp]

fc <- rowMeans(log2_f[, s_trt, drop=FALSE], na.rm=TRUE) -
      rowMeans(log2_f[, s_ref, drop=FALSE], na.rm=TRUE)
pvals <- apply(log2_f, 1, function(x) {
  a <- as.numeric(x[s_ref]); b <- as.numeric(x[s_trt])
  tryCatch(t.test(b, a, var.equal=FALSE)$p.value, error=function(e) NA)
})
padj <- p.adjust(pvals, method="BH")

diff_df <- data.frame(
  feature=rownames(log2_f), log2FC=fc, pvalue=pvals, padj=padj,
  neg_log10_p=-log10(pvals),
  significant=!is.na(padj) & padj<0.05 & abs(fc)>1.0,
  direction=ifelse(!is.na(padj)&padj<0.05&abs(fc)>1.0,
                   ifelse(fc>0, "Up", "Down"), "NS")
)

# Add annotations
diff_df <- merge(diff_df, all_ann, by.x="feature", by.y="feature_id", all.x=TRUE)

n_up <- sum(diff_df$direction=="Up")
n_dn <- sum(diff_df$direction=="Down")
cat(sprintf("Up in %s: %d, Down: %d, Total sig: %d\n", trt_grp, n_up, n_dn, n_up+n_dn))

# Volcano plot
p_volc <- ggplot(diff_df, aes(log2FC, neg_log10_p)) +
  geom_point(aes(colour=direction), size=1.8, alpha=0.7) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", colour="grey60", linewidth=0.4) +
  geom_vline(xintercept=c(-1,1), linetype="dashed", colour="grey60", linewidth=0.4) +
  geom_text_repel(data=subset(diff_df, significant & neg_log10_p>3),
                  aes(label=matched_name), size=2.0, max.overlaps=20, colour="grey30") +
  scale_colour_manual(values=c("Up"=coastal_pal[5], "Down"=coastal_pal[1], "NS"="grey75")) +
  labs(x="log2 Fold Change", y="-log10(p-value)",
       title=sprintf("Volcano Plot: %s vs %s", trt_grp, ref_grp),
       subtitle=sprintf("%d up · %d down  (|log2FC|>1, FDR<0.05)", n_up, n_dn)) +
  theme_coastal() + theme(legend.position="none")
ggsave(file.path(fig_dir,"03_volcano.pdf"), p_volc, width=8, height=7, dpi=300)
ggsave(file.path(fig_dir,"03_volcano.png"), p_volc, width=8, height=7, dpi=300)

write.csv(diff_df, file.path(tbl_dir,"differential_analysis_all.csv"), row.names=FALSE)
cat("Differential analysis done\n")

# ── 4. Heatmap ────────────────────────────────────────────────────────────────
cat("\n=== 4. HEATMAP ===\n")
top200 <- names(sort(row_vars[keep], decreasing=TRUE))[1:min(200, length(keep))]
hm_data <- log2_f[top200, ]
hm_z <- t(scale(t(hm_data)))
hm_z[hm_z > 3] <- 3; hm_z[hm_z < -3] <- -3

ann_col <- data.frame(Stage=meta$group[match(colnames(hm_z), meta$sample_id)],
                      row.names=colnames(hm_z))
ann_colors <- list(Stage=setNames(coastal_pal[1:ng], uniq_groups))

pdf(file.path(fig_dir,"04_heatmap_top200.pdf"), width=10, height=14)
pheatmap(hm_z, color=colorRampPalette(c(coastal_pal[1],"#EDF6F9",coastal_pal[5]))(100),
         annotation_col=ann_col, annotation_colors=ann_colors,
         show_rownames=FALSE, show_colnames=TRUE,
         clustering_method="ward.D2", clustering_distance_rows="correlation",
         clustering_distance_cols="euclidean",
         main="Top 200 Variable Metabolite Features (z-score)",
         fontsize=9, border_color=NA)
dev.off()
cat("Heatmap done\n")

# ── 5. ENRICHMENT ANALYSIS ────────────────────────────────────────────────────
cat("\n=== 5. PATHWAY ENRICHMENT ===\n")

# Get significant features with known metabolite names
sig_features <- subset(diff_df, significant & matched_name!="" & !is.na(matched_name))

# Extract compound names for enrichment
# Use InChIKey for KEGG mapping when available
inchikeys <- unique(na.omit(sig_features$inchikey[nchar(sig_features$inchikey)>5]))

# Try KEGG compound mapping via InChIKey
kegg_cpds <- character()
if (length(inchikeys) > 0) {
  # Map InChIKeys to KEGG compound IDs
  for (ik in head(inchikeys, 200)) {  # Limit API calls
    tryCatch({
      res <- keggFind("compound", ik)
      if (length(res) > 0) kegg_cpds <- c(kegg_cpds, names(res)[1])
    }, error=function(e) invisible())
  }
}
kegg_cpds <- unique(kegg_cpds)

if (has_enrichment && length(kegg_cpds) >= 3) {
  # KEGG pathway enrichment
  enrich_res <- tryCatch({
    enrichKEGG(kegg_cpds, organism="ko", pvalueCutoff=0.1, pAdjustMethod="BH")
  }, error=function(e){ cat(sprintf("KEGG enrichment failed: %s\n", e$message)); NULL })

  if (!is.null(enrich_res) && nrow(enrich_res) > 0) {
    er_df <- as.data.frame(enrich_res)
    write.csv(er_df, file.path(tbl_dir,"KEGG_enrichment.csv"), row.names=FALSE)

    # Enrichment dot plot
    er_plot <- head(er_df[order(er_df$pvalue), ], 20)
    p_enr <- ggplot(er_plot, aes(x=-log10(pvalue), y=reorder(Description, -log10(pvalue)))) +
      geom_point(aes(size=Count, colour=p.adjust), alpha=0.85) +
      scale_colour_gradient(low=coastal_pal[5], high=coastal_pal[1],
                            trans="reverse", name="FDR") +
      scale_size(range=c(2,8)) +
      labs(x="-log10(p-value)", y="", title="KEGG Pathway Enrichment",
           subtitle=sprintf("%d KEGG compounds mapped", length(kegg_cpds))) +
      theme_coastal() +
      theme(axis.text.y=element_text(size=8))
    ggsave(file.path(fig_dir,"05_KEGG_enrichment.pdf"), p_enr, width=10, height=7, dpi=300)

    cat(sprintf("KEGG enrichment: %d pathways enriched\n", nrow(er_df)))
  } else {
    cat("KEGG enrichment: no significant pathways found (try with more compounds)\n")
    # Fallback: class enrichment using metabolite classes
    class_df <- sig_features %>%
      filter(metabolite_class != "Unclassified") %>%
      separate_rows(metabolite_class, sep=";") %>%
      filter(metabolite_class != "Unclassified") %>%
      count(metabolite_class, sort=TRUE)

    if (nrow(class_df) > 0) {
      p_cls <- ggplot(head(class_df, 15), aes(x=n, y=reorder(metabolite_class, n))) +
        geom_col(fill=coastal_pal[1], width=0.7, alpha=0.85) +
        labs(x="Number of significant features", y="",
             title="Metabolite Class Distribution — Significant Features",
             subtitle=sprintf("%s vs %s", trt_grp, ref_grp)) +
        theme_coastal()
      ggsave(file.path(fig_dir,"05_metabolite_class_enrichment.pdf"), p_cls,
             width=8, height=5.5, dpi=300)
      write.csv(class_df, file.path(tbl_dir,"metabolite_class_distribution.csv"), row.names=FALSE)
    }
  }
} else {
  cat("Insufficient KEGG-mappable compounds (< 3). Using metabolite class enrichment instead.\n")
  # Class-level enrichment as fallback
  class_df <- sig_features %>%
    filter(metabolite_class != "Unclassified") %>%
    separate_rows(metabolite_class, sep=";") %>%
    filter(metabolite_class != "Unclassified") %>%
    count(metabolite_class, sort=TRUE)

  if (nrow(class_df) > 0) {
    p_cls <- ggplot(head(class_df, 15), aes(x=n, y=reorder(metabolite_class, n))) +
      geom_col(fill=coastal_pal[1], width=0.7, alpha=0.85) +
      labs(x="Number of significant features", y="",
           title="Metabolite Class Distribution — Significant Features",
           subtitle=sprintf("%s vs %s", trt_grp, ref_grp)) +
      theme_coastal()
    ggsave(file.path(fig_dir,"05_metabolite_class_enrichment.pdf"), p_cls, width=8, height=5.5, dpi=300)
    write.csv(class_df, file.path(tbl_dir,"metabolite_class_distribution.csv"), row.names=FALSE)
  }
}
cat("Enrichment analysis done\n")

# ── 6. MACHINE LEARNING ───────────────────────────────────────────────────────
cat("\n=== 6. MACHINE LEARNING ===\n")

# Prepare ML data: use all features, predict developmental stages
ml_data <- t(log2_f)
ml_df <- data.frame(ml_data, Stage=as.factor(meta$group[match(rownames(ml_data), meta$sample_id)]))
ml_df <- ml_df[, c("Stage", setdiff(colnames(ml_df), "Stage"))]

set.seed(42)
train_idx <- createDataPartition(ml_df$Stage, p=0.7, list=FALSE)
train_df <- ml_df[train_idx, ]
test_df  <- ml_df[-train_idx, ]

# ---- Random Forest ----
cat("  Training Random Forest...\n")
rf_model <- tryCatch({
  randomForest(Stage ~ ., data=train_df, ntree=500, importance=TRUE)
}, error=function(e){ cat(sprintf("  RF failed: %s\n", e$message)); NULL })

if (!is.null(rf_model)) {
  rf_pred <- predict(rf_model, test_df)
  rf_cm <- confusionMatrix(rf_pred, test_df$Stage)
  rf_acc <- rf_cm$overall["Accuracy"]

  cat(sprintf("  RF Accuracy: %.3f, Kappa: %.3f\n",
              rf_cm$overall["Accuracy"], rf_cm$overall["Kappa"]))

  # Feature importance
  imp <- importance(rf_model)
  imp_df <- data.frame(feature=rownames(imp),
                       MeanDecreaseAccuracy=imp[,"MeanDecreaseAccuracy"])[order(-imp[,"MeanDecreaseAccuracy"]),]
  imp_df <- merge(imp_df, all_ann, by.x="feature", by.y="feature_id", all.x=TRUE)

  # Top 30 features plot
  top30 <- head(imp_df, 30)
  p_imp <- ggplot(top30, aes(x=MeanDecreaseAccuracy,
                              y=reorder(ifelse(!is.na(matched_name)&matched_name!="",
                                               matched_name, feature),
                                        MeanDecreaseAccuracy))) +
    geom_col(fill=coastal_pal[1], width=0.7, alpha=0.85) +
    labs(x="Mean Decrease Accuracy", y="",
         title="Random Forest — Top 30 Discriminative Features",
         subtitle=sprintf("5-class Accuracy: %.1f%%", rf_acc*100)) +
    theme_coastal() + theme(axis.text.y=element_text(size=6))
  ggsave(file.path(fig_dir,"06_RF_importance.pdf"), p_imp, width=9, height=8, dpi=300)

  write.csv(imp_df, file.path(ml_dir,"RF_feature_importance.csv"), row.names=FALSE)
  write.csv(as.matrix(rf_cm$table), file.path(ml_dir,"RF_confusion_matrix.csv"))

  # ROC curves (one-vs-all)
  rf_probs <- predict(rf_model, test_df, type="prob")
  pdf(file.path(fig_dir,"06_RF_ROC_curves.pdf"), width=7, height=6)
  roc_cols <- coastal_pal[1:ng]
  for (i in seq_along(uniq_groups)) {
    g <- uniq_groups[i]
    actual <- as.numeric(test_df$Stage == g)
    roc_obj <- roc(actual, rf_probs[, g], levels=c(0,1), direction="<")
    if (i == 1) {
      plot(roc_obj, col=roc_cols[i], lwd=2, main="RF ROC Curves (One-vs-All)")
    } else {
      plot(roc_obj, col=roc_cols[i], lwd=2, add=TRUE)
    }
  }
  legend("bottomright", legend=uniq_groups, col=roc_cols, lwd=2, cex=0.8)
  dev.off()
}

# ---- SVM ----
cat("  Training SVM...\n")
svm_model <- tryCatch({
  train(Stage ~ ., data=train_df, method="svmRadial",
        trControl=trainControl(method="cv", number=5, classProbs=TRUE),
        preProcess=c("center","scale"))
}, error=function(e){ cat(sprintf("  SVM failed: %s\n", e$message)); NULL })

if (!is.null(svm_model)) {
  svm_pred <- predict(svm_model, test_df)
  svm_cm <- confusionMatrix(svm_pred, test_df$Stage)
  svm_acc <- svm_cm$overall["Accuracy"]
  cat(sprintf("  SVM Accuracy: %.3f, Kappa: %.3f\n",
              svm_cm$overall["Accuracy"], svm_cm$overall["Kappa"]))

  write.csv(as.matrix(svm_cm$table), file.path(ml_dir,"SVM_confusion_matrix.csv"))
}

# Summary table
ml_summary <- data.frame(
  Model = c("Random Forest", "SVM (RBF)"),
  Accuracy = c(if(!is.null(rf_model)) rf_acc else NA,
               if(!is.null(svm_model)) svm_acc else NA),
  stringsAsFactors = FALSE
)
write.csv(ml_summary, file.path(ml_dir,"ML_summary.csv"), row.names=FALSE)
cat("Machine learning complete\n")

# ── 7. SUMMARY ────────────────────────────────────────────────────────────────
cat("\n========================================\n")
cat("  ANALYSIS COMPLETE\n")
cat("========================================\n")
cat(sprintf("  Output: %s\n", out_dir))
cat(sprintf("  Figures: %d PDFs\n", length(list.files(fig_dir, pattern="\\.pdf$"))))
cat(sprintf("  Tables:  %d CSVs\n", length(list.files(tbl_dir, pattern="\\.csv$"))))
cat(sprintf("  ML:      %d files\n", length(list.files(ml_dir))))
cat("\n=== Generated files ===\n")
for (f in sort(c(list.files(fig_dir, full.names=TRUE),
                 list.files(tbl_dir, full.names=TRUE),
                 list.files(ml_dir, full.names=TRUE)))) {
  cat(sprintf("  %s\n", f))
}
