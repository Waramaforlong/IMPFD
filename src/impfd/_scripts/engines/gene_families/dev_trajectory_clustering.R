#!/usr/bin/env Rscript
# ============================================================================
# dev_trajectory_clustering.R
# Developmental Trajectory Clustering — stage-resolved expression patterns
#
# Clusters genes by their expression patterns across developmental stages
# to identify co-regulated gene modules with shared temporal dynamics.
#
# Input (env vars):
#   MATRIX_CSV   — TPM or normalized expression matrix (genes × samples) [REQUIRED]
#   SAMPLES_CSV  — sample metadata with sample_id + stage columns        [REQUIRED]
#   DE_DIR       — differential expression results directory
#   ANNOT_DIR    — dir with family_members/<FAM>_members.csv (real family sets)
#   OUTPUT_DIR   — output directory for trajectory figures and tables
#
# Output:
#   trajectory_clusters.pdf    — K-means trajectory clusters
#   cluster_membership.csv     — gene → cluster assignment table
#   cluster_family_enrichment.pdf — real hypergeometric family enrichment
#                                   (skipped with a note when annotation is absent)
#   global_trajectories.pdf    — top-variance gene trajectories
#   cluster_composition.pdf    — genes per cluster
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
  library(patchwork)
  library(scales)
  library(grid)
  library(gridExtra)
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

# ── Configuration from environment ───────────────────────────────────────────
mat_csv     <- Sys.getenv("MATRIX_CSV", "")
samples_csv <- Sys.getenv("SAMPLES_CSV", "")
de_dir      <- Sys.getenv("DE_DIR", "")
annot_dir   <- Sys.getenv("ANNOT_DIR", "")
out_dir     <- Sys.getenv("OUTPUT_DIR", ".")
padj_cut    <- as.numeric(Sys.getenv("PADJ_CUTOFF", "0.05"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── Load real inputs (or gate to demo) ───────────────────────────────────────
synth_mode <- FALSE
missing_inputs <- c(
  if (!file.exists(mat_csv))     "expression matrix (MATRIX_CSV)",
  if (!file.exists(samples_csv)) "sample stage table (SAMPLES_CSV)"
)

if (length(missing_inputs) > 0L) {
  if (Sys.getenv("ALLOW_SYNTHETIC", "0") != "1") {
    stop(sprintf("缺少真实输入: %s (如需演示数据请设 ALLOW_SYNTHETIC=1)",
                 paste(missing_inputs, collapse = ", ")))
  }
  cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
  synth_mode <- TRUE

  # ── Synthetic demo branch (gated) ──────────────────────────────────────────
  stages <- c("Mycelium","Primordium","YoungFruitingBody","MatureFruitingBody","Spore")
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
    m <- matrix(NA, nrow = n_g, ncol = length(stages))
    for (j in seq_along(stages)) {
      m[, j] <- rnorm(n_g, mean = pat[j], sd = 0.4)
    }
    expr_list[[i]] <- m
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
  if (!("stage" %in% colnames(samples))) {
    stop("缺少真实输入: SAMPLES_CSV requires a 'stage' column (如需演示数据请设 ALLOW_SYNTHETIC=1)")
  }
  sid_col <- intersect(c("sample_id","sample","Sample","id"), colnames(samples))[1]
  if (is.na(sid_col)) {
    stop("缺少真实输入: SAMPLES_CSV requires a sample-id column (如需演示数据请设 ALLOW_SYNTHETIC=1)")
  }
  stages <- unique(as.character(samples$stage))

  # Average by stage
  stage_means <- matrix(NA, nrow = nrow(expr), ncol = length(stages))
  rownames(stage_means) <- rownames(expr)
  colnames(stage_means) <- stages
  for (i in seq_along(stages)) {
    s <- stages[i]
    stage_cols <- as.character(samples[[sid_col]][samples$stage == s])
    stage_cols <- intersect(stage_cols, colnames(expr))
    if (length(stage_cols) > 0L) {
      stage_means[, i] <- rowMeans(as.matrix(expr[, stage_cols, drop = FALSE]), na.rm = TRUE)
    }
  }
  # Drop stages with no matched samples (otherwise complete.cases removes every gene)
  empty_stages <- colnames(stage_means)[colSums(!is.na(stage_means)) == 0L]
  if (length(empty_stages) > 0L) {
    cat(sprintf("[dev_clustering] Dropping stages with no expression samples: %s\n",
                paste(empty_stages, collapse = ", ")))
    stage_means <- stage_means[, setdiff(colnames(stage_means), empty_stages), drop = FALSE]
  }
  expr_mat <- stage_means[complete.cases(stage_means), , drop = FALSE]
  if (nrow(expr_mat) < 2L) {
    stop("[dev_clustering] fewer than 2 genes have complete stage means — cannot cluster")
  }
}

# ── Scale for clustering ─────────────────────────────────────────────────────
expr_scaled <- t(scale(t(expr_mat)))

# ── 1. K-means clustering of expression patterns (deterministic) ─────────────
k <- min(8L, max(1L, nrow(expr_mat) - 1L))
km <- deterministic_kmeans(expr_scaled, k)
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
       x = "Developmental Stage", y = "Scaled Expression (Z-score)") +
  theme_journal() +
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

# ── 4. Cluster × gene family enrichment (REAL hypergeometric test) ───────────
find_member_dir <- function(annot, de, mat, out) {
  cand <- c(if (nzchar(annot)) annot,
            if (nzchar(de)) de,
            file.path(dirname(mat), "gene_families"),
            file.path(dirname(mat), "family_members"),
            file.path(out, "family_members"),
            file.path(out, "..", "family_members"))
  for (d in cand) {
    if (!nzchar(d) || !dir.exists(d)) next
    if (length(list.files(d, pattern = "_members\\.csv$")) > 0L) return(d)
    fm <- file.path(d, "family_members")
    if (dir.exists(fm) && length(list.files(fm, pattern = "_members\\.csv$")) > 0L) return(fm)
  }
  NULL
}
read_members <- function(mdir) {
  if (is.null(mdir)) return(NULL)
  out <- list()
  for (f in list.files(mdir, pattern = "_members\\.csv$", full.names = TRUE)) {
    fam <- sub("_members\\.csv$", "", basename(f))
    df <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
    if (is.null(df) || !("gene_id" %in% colnames(df))) next
    out[[fam]] <- as.character(df$gene_id)
  }
  if (length(out) == 0L) NULL else out
}

members <- read_members(find_member_dir(annot_dir, de_dir, mat_csv, out_dir))
enrich_data <- NULL
if (!is.null(members)) {
  universe <- rownames(expr_mat)
  fam_sets <- lapply(members, function(ids) intersect(ids, universe))
  fam_sets <- fam_sets[vapply(fam_sets, length, integer(1)) > 0L]
  if (length(fam_sets) > 0L) {
    cl_genes <- split(rownames(expr_mat), clusters)
    enrich_data <- expand.grid(Cluster = as.integer(names(cl_genes)),
                               Family  = names(fam_sets), stringsAsFactors = FALSE)
    cl_sizes  <- vapply(cl_genes, length, integer(1))
    fam_sizes <- vapply(fam_sets,  length, integer(1))
    enrich_data$n_cluster <- as.integer(cl_sizes[as.character(enrich_data$Cluster)])
    enrich_data$n_family  <- as.integer(fam_sizes[enrich_data$Family])
    enrich_data$n_overlap <- mapply(function(cl, f) length(intersect(cl_genes[[cl]], fam_sets[[f]])),
                                    as.character(enrich_data$Cluster), enrich_data$Family)
    enrich_data$pval <- phyper(enrich_data$n_overlap - 1, enrich_data$n_family,
                               length(universe) - enrich_data$n_family,
                               enrich_data$n_cluster, lower.tail = FALSE)
    enrich_data$padj <- p.adjust(enrich_data$pval, "BH")
    enrich_data$neg_log10_pval <- -log10(enrich_data$padj)
  }
}

if (is.null(enrich_data)) {
  cat("[dev_clustering] skipped: requires gene family annotation (family_members/*.csv; set ANNOT_DIR)\n")
  writeLines("skipped: requires gene family annotation (family_members/*.csv from gene_family_annotation.R; set ANNOT_DIR)",
             file.path(out_dir, "cluster_family_enrichment.SKIPPED.txt"))
} else {
  write.csv(enrich_data, file.path(out_dir, "cluster_family_enrichment.csv"), row.names = FALSE)
  p2 <- ggplot(enrich_data, aes(x = factor(Cluster), y = Family, fill = neg_log10_pval)) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_gradient(low = "white", high = color_highlight, name = "-log10(padj)") +
    labs(title = "Gene Family Enrichment Across Expression Clusters",
         subtitle = "Hypergeometric test vs. expression-matrix background; BH-adjusted",
         x = "Expression Cluster", y = "Gene Family") +
    theme_journal()
  ggsave(file.path(out_dir, "cluster_family_enrichment.pdf"), p2, width = 10, height = 8, device = "pdf")
}

# ── 5. All-gene trajectory spaghetti plot (top-variance genes) ───────────────
top_n <- min(500L, nrow(expr_mat))
gene_var <- apply(expr_scaled, 1, var, na.rm = TRUE)
top_idx <- order(-gene_var)[seq_len(top_n)]   # deterministic: top genes by variance
top_expr <- as.data.frame(expr_scaled[top_idx, , drop = FALSE])
top_expr$gene <- rownames(top_expr)
top_long <- pivot_longer(top_expr, -gene, names_to = "Stage", values_to = "Zscore")
top_long$Stage <- factor(top_long$Stage, levels = colnames(expr_mat))

p3 <- ggplot(top_long, aes(x = Stage, y = Zscore, group = gene)) +
  geom_line(alpha = 0.06, color = "grey40", linewidth = 0.25) +
  stat_summary(aes(group = 1), fun = mean, geom = "line",
               color = color_up, linewidth = 1.5) +
  stat_summary(aes(group = 1), fun.data = mean_se, geom = "ribbon",
               fill = color_up, alpha = 0.15) +
  labs(title = "Global Expression Trajectories (Top 500 Variable Genes)",
       subtitle = "Red line: mean expression; ribbon: ±SEM",
       x = "Developmental Stage", y = "Scaled Expression (Z-score)") +
  theme_journal() +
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
  theme_journal() + theme(legend.position = "none")
ggsave(file.path(out_dir, "cluster_composition.pdf"), p4, width = 8, height = 6, device = "pdf")

cat(sprintf("[dev_clustering] %d clusters from %d genes across %d stages%s\n",
            k, nrow(expr_mat), ncol(expr_mat),
            if (synth_mode) " (SYNTHETIC DEMO)" else ""))
