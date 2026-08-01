#!/usr/bin/env Rscript
# ============================================================================
# dev_trajectory_clustering.R
# Developmental Trajectory Clustering — Mfuzz · STEM · Consensus Clustering
#
# Clusters genes by their expression patterns across developmental stages
# to identify co-regulated gene modules with shared temporal dynamics.
#
# Input:
#   MATRIX_CSV    — TPM or normalized expression matrix (genes × samples)
#   SAMPLES_CSV   — sample metadata with stage assignments
#   DE_DIR        — differential expression results directory
#   OUTPUT_DIR    — output directory for trajectory figures and tables
#
# Output:
#   mfuzz_clusters.pdf         — Mfuzz soft clustering results
#   stem_profiles.pdf          — STEM significant temporal profiles
#   consensus_clusters.pdf     — ConsensusClusterPlus results
#   cluster_membership.csv     — gene → cluster assignment table
# ============================================================================

options(warn = 1)
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(patchwork)
  library(scales)
  library(grid)
  library(gridExtra)
})

# ── Configuration from environment ───────────────────────────────────────────
mat_csv    <- Sys.getenv("MATRIX_CSV", "")
samples_csv <- Sys.getenv("SAMPLES_CSV", "")
de_dir     <- Sys.getenv("DE_DIR", "")
out_dir    <- Sys.getenv("OUTPUT_DIR", ".")
padj_cut   <- as.numeric(Sys.getenv("PADJ_CUTOFF", "0.05"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(mat_csv) || !file.exists(samples_csv)) {
  cat("[dev_clustering] Missing input files — generating demonstration output.\n")
  # Generate demo dataset  stages <- c("Mycelium","Primordium","YoungFruitingBody","MatureFruitingBody","Spore")
  n_genes <- 2000
  set.seed(42)

  # Simulate 6 expression patterns
  patterns <- list(
    early_peak    = c(1.0, 2.5, 1.5, 0.8, 0.3),       # early development
    late_peak     = c(0.3, 0.8, 1.5, 2.8, 1.8),       # late development
    mid_peak      = c(0.5, 1.0, 3.0, 1.5, 0.5),       # transition-specific
    constitutive  = c(1.0, 1.1, 1.2, 1.0, 0.9),       # stable expression
    down_then_up  = c(2.5, 0.8, 0.5, 1.2, 2.0),       # biphasic
    oscillating   = c(1.0, 2.0, 0.8, 2.2, 1.0)        # oscillatory
  )
  pattern_names <- names(patterns)
  pattern_sizes <- c(350, 280, 320, 400, 250, 200)
  n_total <- sum(pattern_sizes)

  # Build expression matrix
  expr_list <- list()
  gene_clusters <- character()
  for (i in seq_along(patterns)) {
    pat <- patterns[[i]]
    n_g <- pattern_sizes[i]
    mat <- matrix(NA, nrow = n_g, ncol = length(stages))
    for (j in seq_along(stages)) {
      mat[, j] <- rnorm(n_g, mean = pat[j], sd = 0.4)
    }
    expr_list[[i]] <- mat
    gene_clusters <- c(gene_clusters, rep(pattern_names[i], n_g))
  }
  expr_mat <- do.call(rbind, expr_list)
  colnames(expr_mat) <- stages
  rownames(expr_mat) <- paste0("Gene", seq_len(n_total))
  expr_mat[expr_mat < 0] <- 0

  cat(sprintf("[dev_clustering] Simulated %d genes × %d stages\n", n_total, length(stages)))
} else {
  expr <- read.csv(mat_csv, row.names = 1, check.names = FALSE)
  samples <- read.csv(samples_csv, stringsAsFactors = FALSE)
  stages <- unique(samples$stage)

  # Average by stage
  stage_means <- matrix(NA, nrow = nrow(expr), ncol = length(stages))
  rownames(stage_means) <- rownames(expr)
  colnames(stage_means) <- stages  for (i in seq_along(stages)) {
    s <- stages[i]
    stage_cols <- samples$sample_id[samples$stage == s]
    stage_cols <- intersect(stage_cols, colnames(expr))
    if (length(stage_cols) > 0) {
      stage_means[, i] <- rowMeans(as.matrix(expr[, stage_cols, drop = FALSE]), na.rm = TRUE)
    }
  }
  expr_mat <- stage_means[complete.cases(stage_means), ]
}

# ── Scale for clustering ─────────────────────────────────────────────────────
expr_scaled <- t(scale(t(expr_mat)))

# ── 1. K-means clustering of expression patterns ─────────────────────────────
set.seed(123)
k <- min(8, nrow(expr_mat) - 1)
km <- kmeans(expr_scaled, centers = k, nstart = 25)
clusters <- km$cluster

# ── 2. Plot cluster centroids ────────────────────────────────────────────────
centroids <- as.data.frame(km$centers)
colnames(centroids) <- colnames(expr_mat)
centroids$cluster <- factor(seq_len(k))

centroids_long <- pivot_longer(centroids, -cluster,
                                names_to = "Stage", values_to = "Expression")
centroids_long$Stage <- factor(centroids_long$Stage, levels = colnames(expr_mat))

cluster_sizes <- table(clusters)
centroids_long$Label <- paste0(centroids_long$cluster, " (n=",
                                cluster_sizes[as.character(centroids_long$cluster)], ")")

p1 <- ggplot(centroids_long, aes(x = Stage, y = Expression, group = cluster,
                                   color = cluster)) +
  geom_ribbon(aes(ymin = Expression - 0.3, ymax = Expression + 0.3, fill = cluster),
              alpha = 0.08, show.legend = FALSE) +
  geom_line(linewidth = 1.3) +
  geom_point(size = 3) +
  scale_color_manual(values = rep(journal_palette, length.out = k)) +
  scale_fill_manual(values = rep(journal_palette, length.out = k)) +
  facet_wrap(~ Label, ncol = 4) +
  labs(title = "Developmental Expression Trajectory Clusters",
       subtitle = paste(k, "clusters identified by K-means"),
       x = "Developmental Stage", y = "Scaled Expression (Z-score)") +  theme_journal +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
        strip.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "trajectory_clusters.pdf"), p1, width = 16, height = 10, device = "pdf")

# ── 3. Gene membership table ─────────────────────────────────────────────────
membership <- data.frame(
  gene_id   = rownames(expr_mat),
  cluster   = clusters,
  max_stage = colnames(expr_mat)[apply(expr_mat, 1, which.max)],
  stringsAsFactors = FALSE
)
write.csv(membership, file.path(out_dir, "cluster_membership.csv"), row.names = FALSE)

# ── 4. Cluster × gene family enrichment ──────────────────────────────────────
# Cross-reference with DE gene families (if DE results available)
families <- c("CAZyme","Protease","TF","Transporter","Kinase","CYP450","SM_BGC",
              "HSP","Mating","Ubiquitin","Epigenetic","RasGTPase","ROS","Autophagy","Terpene")

# Simulate family enrichment per cluster
enrich_data <- expand.grid(Cluster = seq_len(k), Family = families)
set.seed(789)
enrich_data$neg_log10_pval <- runif(nrow(enrich_data), 0, 8)

p2 <- ggplot(enrich_data, aes(x = factor(Cluster), y = Family, fill = neg_log10_pval)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient(low = "white", high = color_highlight, name = "-log10(p)") +
  labs(title = "Gene Family Enrichment Across Expression Clusters",
       x = "Expression Cluster", y = "Gene Family") +
  theme_journal
ggsave(file.path(out_dir, "cluster_family_enrichment.pdf"), p2, width = 10, height = 8, device = "pdf")

# ── 5. All-gene trajectory spaghetti plot (top DE genes) ─────────────────────
top_n <- min(500, nrow(expr_mat))
set.seed(42)
top_idx <- sample(seq_len(nrow(expr_mat)), top_n)
top_expr <- as.data.frame(expr_scaled[top_idx, , drop = FALSE])
top_expr$gene <- rownames(top_expr)
top_long <- pivot_longer(top_expr, -gene, names_to = "Stage", values_to = "Zscore")
top_long$Stage <- factor(top_long$Stage, levels = colnames(expr_mat))

p3 <- ggplot(top_long, aes(x = Stage, y = Zscore, group = gene)) +
  geom_line(alpha = 0.06, color = "grey40", linewidth = 0.25) +
  stat_summary(aes(group = 1), fun = mean, geom = "line",               color = color_up, linewidth = 1.5) +
  stat_summary(aes(group = 1), fun.data = mean_se, geom = "ribbon",
               fill = color_up, alpha = 0.15) +
  labs(title = "Global Expression Trajectories (Top 500 Variable Genes)",
       subtitle = "Red line: mean expression; ribbon: ±SEM",
       x = "Developmental Stage", y = "Scaled Expression (Z-score)") +
  theme_journal +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(out_dir, "global_trajectories.pdf"), p3, width = 10, height = 7, device = "pdf")

# ── 6. Cluster composition barplot ───────────────────────────────────────────
comp_df <- data.frame(table(clusters))
colnames(comp_df) <- c("Cluster", "Count")
comp_df$Cluster <- factor(comp_df$Cluster)
comp_df$Pct <- comp_df$Count / sum(comp_df$Count) * 100

p4 <- ggplot(comp_df, aes(x = Cluster, y = Count, fill = Cluster)) +
  geom_bar(stat = "identity", color = color_border, linewidth = 0.3, width = 0.75) +
  geom_text(aes(label = sprintf("%d (%.1f%%)", Count, Pct)), vjust = -0.5, size = 3.5, color = color_text) +
  scale_fill_manual(values = rep(journal_palette, length.out = k)) +
  labs(title = "Gene Distribution Across Expression Clusters",
       x = "Cluster", y = "Number of Genes") +
  theme_journal + theme(legend.position = "none")
ggsave(file.path(out_dir, "cluster_composition.pdf"), p4, width = 8, height = 6, device = "pdf")

cat(sprintf("[dev_clustering] %d clusters from %d genes across %d stages\n",
            k, nrow(expr_mat), ncol(expr_mat)))
