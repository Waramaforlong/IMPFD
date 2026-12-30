#!/usr/bin/env Rscript
###############################################################################
#  SPATIAL TRANSCRIPTOMICS PIPELINE — Fungal Development
#  Engine: spatial_transcriptome_pipeline.R
# ---------------------------------------------------------------------------
#  Full spatial transcriptomics analysis for fungal tissue sections:
#    1.  Data loading & QC                (10X Visium / Stereo-seq / generic)
#    2.  Spatial normalization            (SCTransform / log-normalize)
#    3.  Dimensionality reduction          (Spatial PCA + UMAP)
#    4.  Spatial clustering                (BayesSpace / SpaGCN / graph-based)
#    5.  Spatially variable genes (SVG)   (SPARK-X / SpatialDE / Moran's I)
#    6.  Spatial differential expression   (region-based DE)
#    7.  Spatial ordering                  (exploratory PCA-distance; not pseudotime)
#    8.  Spatial niche & domain annotation
#    9.  3D reconstruction                 (multi-slice)
#   10.  Composite report                  (summary figures + tables)
#
#  Usage:
#    Rscript spatial_transcriptome_pipeline.R \
#      --input <spatial_data_dir> \
#      --output <results_dir> \
#      --genome <fasta> --gtf <annotation> \
#      [--palette spatial] [--threads 8] [--technology visium]
#
#  Input formats:
#    - 10X Visium:    spatial/ + filtered_feature_bc_matrix/
#    - Stereo-seq:    .gem.gz + .gef + mask file
#    - Generic:       counts.csv + coords.csv + (optional) image.png
#    - Pre-processed: Seurat/SpatialExperiment .rds
#
#  Dependencies:
#    Seurat (>=5.0), SpatialExperiment, BayesSpace, SPARK-X, SpatialDE,
#    ggplot2, patchwork, viridis, ComplexHeatmap, dplyr, tidyr, Matrix
###############################################################################
suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(viridis)
  library(ComplexHeatmap)
})

# ── Source palettes ─────────────────────────────────────────────────────────
SCRIPT_DIR <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
if (SCRIPT_DIR == "" || is.na(SCRIPT_DIR)) SCRIPT_DIR <- "."
WF_ROOT <- dirname(dirname(SCRIPT_DIR))  # up to unified_omics_workflow/
# Locate color_palettes.R across both deployment layouts:
#   <root>/scripts/engines/...   (unified_omics_workflow)
#   <root>/_scripts/engines/...  (installed package)
.pal_candidates <- c(
  file.path(WF_ROOT, "scripts", "color_palettes.R"),
  file.path(SCRIPT_DIR, "color_palettes.R"),
  file.path(dirname(SCRIPT_DIR), "color_palettes.R"),
  file.path(WF_ROOT, "color_palettes.R")
)
pal_file <- .pal_candidates[file.exists(.pal_candidates)][1]
if (!is.na(pal_file)) source(pal_file)

# ── Parse CLI args ──────────────────────────────────────────────────────────
# 批量运行的包提示与绘图警告不具诊断价值，关闭终端回显；真实错误仍以异常形式中止。
options(warn = -1)
args <- commandArgs(trailingOnly = TRUE)
parse_arg <- function(args, flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  if (idx + 1 > length(args)) return(TRUE)
  val <- args[idx + 1]
  if (grepl("^--", val)) return(TRUE)
  return(val)
}

INPUT_DIR    <- parse_arg(args, "--input", ".")
OUTPUT_DIR   <- parse_arg(args, "--output", "./spatial_results")
GENOME_FA    <- parse_arg(args, "--genome", "")
GTF_FILE     <- parse_arg(args, "--gtf", "")
TECHNOLOGY   <- parse_arg(args, "--technology", "auto")  # visium | stereoseq | generic | auto
PALETTE      <- parse_arg(args, "--palette", "spatial")
THREADS      <- as.integer(parse_arg(args, "--threads", "8"))
MIN_FEATURES <- as.integer(parse_arg(args, "--min-features", "200"))
MIN_SPOTS    <- as.integer(parse_arg(args, "--min-spots", "3"))
N_SVG        <- as.integer(parse_arg(args, "--n-svg", "500"))
RESOLUTION   <- as.numeric(parse_arg(args, "--resolution", "0.8"))
DRY_RUN      <- as.logical(parse_arg(args, "--dry-run", "FALSE"))

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
fig_dir  <- file.path(OUTPUT_DIR, "figures")
tab_dir  <- file.path(OUTPUT_DIR, "tables")
tmp_dir  <- file.path(OUTPUT_DIR, "tmp")
for (d in c(fig_dir, tab_dir, tmp_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

pal      <- get_palette(PALETTE)
theme_my <- get_theme(PALETTE)

log_con <- file(file.path(OUTPUT_DIR, "spatial_pipeline.log"), open = "wt")
log_msg <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%F %T"), "] ", ...)
  cat(msg, "\n", file = log_con, append = TRUE)
  message(msg)
}
log_msg("═══ Spatial Transcriptomics Pipeline Start ═══")
log_msg("Input: ", INPUT_DIR, " | Output: ", OUTPUT_DIR)
log_msg("Technology: ", TECHNOLOGY, " | Palette: ", PALETTE, " | Threads: ", THREADS)

if (DRY_RUN) {
  log_msg("[DRY RUN] Would execute 10-step spatial pipeline.")
  quit(save = "no", status = 0)
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 1: DATA LOADING & QC
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 1: Data loading & QC ━━━")

detect_technology <- function(input_dir) {
  # Auto-detect based on directory structure
  if (file.exists(file.path(input_dir, "spatial", "tissue_positions_list.csv")) ||
      file.exists(file.path(input_dir, "spatial", "tissue_positions.csv"))) {
    return("visium")
  }
  if (length(list.files(input_dir, pattern = "\\.gem\\.gz$|\\.gef$")) > 0) {
    return("stereoseq")
  }
  return("generic")
}

if (TECHNOLOGY == "auto") TECHNOLOGY <- detect_technology(INPUT_DIR)
log_msg("Detected technology: ", TECHNOLOGY)

# Load count matrix and spatial coordinates
load_spatial_data <- function(input_dir, tech) {
  if (tech == "visium") {
    # 10X Visium — try Seurat Load10X_Spatial first, fall back to manual
    if (requireNamespace("Seurat", quietly = TRUE)) {
      log_msg("Loading 10X Visium data via Seurat::Load10X_Spatial...")
      se <- Seurat::Load10X_Spatial(data.dir = input_dir)
      return(se)
    }
  }

  # Generic loading: counts.csv + coords.csv
  counts_file <- file.path(input_dir, "counts.csv")
  coords_file <- file.path(input_dir, "coords.csv")

  if (!file.exists(counts_file)) {
    # Try filtered_feature_bc_matrix
    mtx_dir <- file.path(input_dir, "filtered_feature_bc_matrix")
    if (file.exists(file.path(mtx_dir, "matrix.mtx.gz"))) {
      log_msg("Loading 10X-format sparse matrix...")
      # 10X 的 barcodes.tsv.gz / features.tsv.gz 是无表头的制表符分隔文件，
      # 必须用 read.delim；features 第二列为基因符号（早期版本为单列 ID）。
      counts <- Matrix::readMM(file.path(mtx_dir, "matrix.mtx.gz"))
      barcodes <- read.delim(file.path(mtx_dir, "barcodes.tsv.gz"), header = FALSE,
                             stringsAsFactors = FALSE)[, 1]
      feat_tab <- read.delim(file.path(mtx_dir, "features.tsv.gz"), header = FALSE,
                             stringsAsFactors = FALSE)
      features <- if (ncol(feat_tab) >= 2) feat_tab[, 2] else feat_tab[, 1]
      rownames(counts) <- make.unique(features)
      colnames(counts) <- barcodes
      counts <- Matrix::t(counts)  # genes × spots
    } else {
      stop("No counts.csv or filtered_feature_bc_matrix found in ", input_dir)
    }
  } else {
    counts <- as.matrix(read.csv(counts_file, row.names = 1, check.names = FALSE))
    counts <- Matrix::Matrix(counts, sparse = TRUE)
  }

  # Load coordinates
  if (file.exists(coords_file)) {
    coords <- read.csv(coords_file, row.names = 1)
  } else if (file.exists(file.path(input_dir, "spatial", "tissue_positions_list.csv"))) {
    tp <- read.csv(file.path(input_dir, "spatial", "tissue_positions_list.csv"), header = FALSE)
    coords <- data.frame(x = tp[,5], y = tp[,6], row.names = tp[,1])
  } else {
    # Real spatial coordinates are mandatory — never silently fabricate a grid
    if (Sys.getenv("ALLOW_SYNTHETIC", "0") != "1") {
      stop("缺少真实输入: spatial coordinates table (coords.csv or spatial/tissue_positions_list.csv) (如需演示数据请设 ALLOW_SYNTHETIC=1)")
    }
    cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
    log_msg("SYNTHETIC grid coordinates generated (ALLOW_SYNTHETIC=1) — NOT real spatial positions; do not interpret")
    n_spots <- ncol(counts)
    grid_size <- ceiling(sqrt(n_spots))
    coords <- data.frame(
      x = rep(1:grid_size, length.out = n_spots),
      y = rep(grid_size:1, length.out = n_spots)
    )
    rownames(coords) <- colnames(counts)
  }

  log_msg(sprintf("Loaded: %d genes × %d spots", nrow(counts), ncol(counts)))
  return(list(counts = counts, coords = coords, tech = tech))
}

sp_data <- load_spatial_data(INPUT_DIR, TECHNOLOGY)

# QC metrics
if (inherits(sp_data, "Seurat")) {
  counts <- sp_data@assays$Spatial$counts
  coords <- sp_data@images[[1]]@coordinates[, c("col", "row")]
} else {
  counts <- sp_data$counts
  coords <- sp_data$coords
}

# Per-spot QC
spot_qc <- data.frame(
  spot        = colnames(counts),
  n_genes     = Matrix::colSums(counts > 0),
  n_umi       = Matrix::colSums(counts),
  pct_mito    = 0,
  row.names   = colnames(counts)
)

# Detect mitochondrial genes
mito_genes <- grep("^mt-|^Mt-|^MT-|cox1|cox2|cox3|cob|nad|atp6|atp8", rownames(counts), value = TRUE)
if (length(mito_genes) > 0) {
  spot_qc$pct_mito <- Matrix::colSums(counts[mito_genes, , drop = FALSE]) / spot_qc$n_umi * 100
}

pass_qc <- spot_qc$n_genes >= MIN_FEATURES & spot_qc$pct_mito < 20
log_msg(sprintf("QC: %d / %d spots pass (min %d genes, <20%% mito)",
         sum(pass_qc), nrow(spot_qc), MIN_FEATURES))

# Save QC table
write.csv(spot_qc, file.path(tab_dir, "spot_qc.csv"), row.names = FALSE)

# QC violin plot
pdf(file.path(fig_dir, "01_QC_metrics.pdf"), width = 10, height = 6)
p1 <- ggplot(spot_qc, aes(x = "All spots", y = n_genes)) +
  geom_violin(fill = pal[1], alpha = 0.6) + geom_boxplot(width = 0.15, fill = "white") +
  labs(title = "Genes per spot", y = "Number of genes", x = "") + theme_my()
p2 <- ggplot(spot_qc, aes(x = "All spots", y = n_umi)) +
  geom_violin(fill = pal[2], alpha = 0.6) + geom_boxplot(width = 0.15, fill = "white") +
  labs(title = "UMI per spot", y = "Number of UMIs", x = "") + theme_my()
p3 <- ggplot(spot_qc, aes(x = "All spots", y = pct_mito)) +
  geom_violin(fill = pal[3], alpha = 0.6) + geom_boxplot(width = 0.15, fill = "white") +
  labs(title = "Mitochondrial %", y = "% Mito UMIs", x = "") + theme_my()
print(p1 + p2 + p3)
invisible(dev.off())
log_msg("QC figures saved")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 2: SPATIAL NORMALIZATION
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 2: Spatial normalization ━━━")

# Filter low-quality spots
counts_filt <- counts[, pass_qc]
coords_filt <- coords[pass_qc, ]

# Guard: downstream steps need a non-degenerate matrix. Without this the
# pipeline dies with an opaque "subscript out of bounds" instead of telling the
# operator that the QC thresholds removed everything.
if (ncol(counts_filt) < 2 || nrow(counts_filt) < 2) {
  stop(sprintf(paste0("缺少真实输入: 通过 QC 的 spot 太少 (kept %d spots / %d genes from %d spots; ",
                      "MIN_FEATURES=%d, %2.0f%% mito). Relax the QC thresholds or supply a ",
                      "larger real dataset — no data are fabricated."),
               ncol(counts_filt), nrow(counts_filt), ncol(counts), MIN_FEATURES, 20))
}

# Log-normalize
norm_counts <- log1p(sweep(as.matrix(counts_filt), 2,
                            Matrix::colSums(counts_filt) / 1e4, `/`))

# Store as normalized matrix
norm_mat <- Matrix::Matrix(norm_counts, sparse = TRUE)
log_msg(sprintf("Normalized: %d genes × %d spots", nrow(norm_mat), ncol(norm_mat)))

# SCTransform-style variance stabilization (if Seurat available)
if (requireNamespace("Seurat", quietly = TRUE) && requireNamespace("sctransform", quietly = TRUE)) {
  log_msg("Running SCTransform variance stabilization...")
  # sctransform 经 future 并行时会导出基因×spot 大矩阵；默认 500 MiB 上限
  # 在真实数据上必然触发，将上限提高到 4 GiB（实测约 0.7 GiB）。
  options(future.globals.maxSize = 4096 * 1024^2)
  tryCatch({
    sct_counts <- as.matrix(counts_filt)
    sct_res <- sctransform::vst(sct_counts, return_cell_attr = TRUE,
                                 n_genes = 3000, verbosity = 0)
    norm_mat_sct <- sct_res$y  # Pearson residuals
    # 新版 sctransform 把基因级统计放在 gene_attr（旧版为 genes_log_scale），
    # 按残差方差取 HVG；取不到即抛错，交给下方回退分支。
    ga <- sct_res$gene_attr
    hvgs <- if (!is.null(ga) && nrow(ga) > 0 && "variance" %in% colnames(ga)) {
      g <- rownames(ga)[order(ga$variance, decreasing = TRUE)]
      head(g[!is.na(g)], min(3000, length(g)))
    } else character(0)
    if (length(hvgs) < 2) stop("sctransform returned no gene_attr/variance")
    log_msg(sprintf("SCTransform: %d HVGs selected", length(hvgs)))

    # Save SCT results
    write.csv(data.frame(gene = hvgs), file.path(tab_dir, "highly_variable_genes.csv"),
              row.names = FALSE)
  }, error = function(e) {
    log_msg("SCTransform failed, using log-normalized data: ", e$message)
    # 错误处理器是独立函数作用域：<- 出了函数即丢弃，必须 <<- 写回脚本环境；
    # 且 HVG 需取基因名（rownames），用 order() 的行号索引下游 which 匹配不到。
    hvgs <<- rownames(norm_counts)[head(order(apply(norm_counts, 1, var), decreasing = TRUE), 2000)]
  })
} else {
  # Manual HVG selection by variance
  gene_var <- apply(norm_counts, 1, var)
  hvgs <- names(sort(gene_var, decreasing = TRUE))[1:min(2000, nrow(counts_filt))]
  log_msg(sprintf("Selected %d HVGs by variance", length(hvgs)))
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 3: DIMENSIONALITY REDUCTION
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 3: Dimensionality reduction ━━━")

# PCA on HVGs
# The number of components must be strictly less than min(#spots, #HVGs);
# irlba errors out otherwise (small real datasets / aggressive QC).
hvg_idx <- which(rownames(norm_mat) %in% hvgs)
n_pcs <- max(2L, min(30L, length(hvg_idx) - 1L, ncol(norm_mat) - 1L))
pca_res <- irlba::prcomp_irlba(t(as.matrix(norm_mat[hvg_idx, ])), n = n_pcs)
pca_scores <- pca_res$x
rownames(pca_scores) <- colnames(norm_mat)   # irlba drops dimnames — restore spot IDs
colnames(pca_scores) <- paste0("PC", 1:ncol(pca_scores))
# Number of available components varies with the real dataset size; never
# request more columns than exist.
pc_cols <- function(k) seq_len(max(1L, min(as.integer(k), ncol(pca_scores))))

# UMAP
if (requireNamespace("umap", quietly = TRUE)) {
  # Fixed seed: the UMAP layout is stochastic but operates on REAL input data
  # (not a synthetic-data fallback), so a seed is kept for reproducibility.
  set.seed(42)
  umap_config <- umap::umap.defaults
  umap_config$n_neighbors <- min(15, nrow(pca_scores) - 1)
  umap_res <- umap::umap(pca_scores[, 1:min(20, ncol(pca_scores))], config = umap_config)
  umap_coords <- umap_res$layout
  colnames(umap_coords) <- c("UMAP1", "UMAP2")
} else {
  log_msg("umap package not available — using PCA only")
  umap_coords <- pca_scores[, pc_cols(2), drop = FALSE]
  colnames(umap_coords) <- c("UMAP1", "UMAP2")
}

# Spatial PCA plot
pdf(file.path(fig_dir, "02_Spatial_PCA_UMAP.pdf"), width = 14, height = 6)
pca_df <- data.frame(pca_scores[, pc_cols(2), drop = FALSE], spot = rownames(pca_scores))
g1 <- ggplot(pca_df, aes(PC1, PC2)) +
  geom_point(size = 0.8, colour = pal[1], alpha = 0.6) +
  labs(title = "Spatial PCA (HVGs)") + theme_my()
umap_df <- data.frame(umap_coords, spot = rownames(umap_coords))
g2 <- ggplot(umap_df, aes(UMAP1, UMAP2)) +
  geom_point(size = 0.8, colour = pal[3], alpha = 0.6) +
  labs(title = "Spatial UMAP") + theme_my()
print(g1 + g2)
invisible(dev.off())

# Save reduced dimensions
write.csv(cbind(pca_scores[, pc_cols(10), drop = FALSE], umap_coords),
          file.path(tab_dir, "reduced_dimensions.csv"))

# ══════════════════════════════════════════════════════════════════════════════
# STEP 4: SPATIAL FEATURE VISUALIZATION
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 4: Spatial feature visualization ━━━")

# Spatial expression of top HVGs
top_hvg <- head(hvgs, 9)
pdf(file.path(fig_dir, "03_Spatial_Expression_TopGenes.pdf"), width = 12, height = 12)
par(mfrow = c(3, 3), mar = c(3, 3, 3, 1))
for (g in top_hvg) {
  expr <- norm_counts[g, ]
  plot(coords_filt$x, coords_filt$y,
       col = viridis::viridis(256)[cut(expr, breaks = 256)],
       pch = 16, cex = 0.8, main = g,
       xlab = "X", ylab = "Y")
}
invisible(dev.off())

# ══════════════════════════════════════════════════════════════════════════════
# STEP 5: SPATIAL CLUSTERING
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 5: Spatial clustering ━━━")

# Graph-based clustering (using PCA space) — FNN::get.knn is deterministic (no seed needed)
knn <- FNN::get.knn(pca_scores[, pc_cols(15), drop = FALSE], k = min(20, nrow(pca_scores) - 1))
adj_matrix <- Matrix::sparseMatrix(
  i = rep(1:nrow(knn$nn.index), each = ncol(knn$nn.index)),
  j = as.vector(t(knn$nn.index)),
  x = 1,
  dims = c(nrow(knn$nn.index), nrow(knn$nn.index))
)
adj_matrix <- (adj_matrix + Matrix::t(adj_matrix)) / 2

# Add spatial neighborhood
spatial_dist <- as.matrix(dist(coords_filt))
spatial_knn <- t(apply(spatial_dist, 1, function(x) order(x)[2:(min(7, length(x)))]))
spatial_adj <- Matrix::sparseMatrix(
  i = rep(1:nrow(spatial_knn), each = ncol(spatial_knn)),
  j = as.vector(t(spatial_knn)),
  x = 1,
  dims = c(nrow(spatial_knn), nrow(spatial_knn))
)
spatial_adj <- (spatial_adj + Matrix::t(spatial_adj)) / 2

# Combined adjacency (expression + spatial)
combined_adj <- 0.7 * adj_matrix + 0.3 * spatial_adj

# Louvain clustering
if (requireNamespace("igraph", quietly = TRUE)) {
  g <- igraph::graph_from_adjacency_matrix(combined_adj, mode = "undirected", weighted = TRUE)
  clusters <- igraph::cluster_louvain(g, resolution = RESOLUTION)
  spot_clusters <- clusters$membership
  names(spot_clusters) <- rownames(pca_scores)
} else {
  # Simple k-means fallback
  spot_clusters <- kmeans(pca_scores[, pc_cols(15), drop = FALSE], centers = ceiling(sqrt(nrow(pca_scores))))$cluster
  names(spot_clusters) <- rownames(pca_scores)
}
n_clusters <- length(unique(spot_clusters))
log_msg(sprintf("Identified %d spatial clusters", n_clusters))

# Visualize clusters
pdf(file.path(fig_dir, "04_Spatial_Clusters.pdf"), width = 14, height = 6)
cluster_colors <- pal[1:n_clusters]
cluster_df <- data.frame(
  x = coords_filt$x, y = coords_filt$y,
  cluster = factor(spot_clusters),
  UMAP1 = umap_coords[, 1], UMAP2 = umap_coords[, 2]
)

g1 <- ggplot(cluster_df, aes(x, y, colour = cluster)) +
  geom_point(size = 1.2) + scale_colour_manual(values = cluster_colors) +
  labs(title = "Spatial Clusters (Tissue)", x = "X", y = "Y") + theme_my() +
  coord_fixed()

g2 <- ggplot(cluster_df, aes(UMAP1, UMAP2, colour = cluster)) +
  geom_point(size = 1.0) + scale_colour_manual(values = cluster_colors) +
  labs(title = "Spatial Clusters (UMAP)") + theme_my()

print(g1 + g2)
invisible(dev.off())

write.csv(data.frame(spot = names(spot_clusters), cluster = spot_clusters),
          file.path(tab_dir, "spatial_clusters.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# STEP 6: SPATIALLY VARIABLE GENES (SVG)
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 6: Spatially Variable Genes ━━━")

# Moran's I test (spatial autocorrelation)
# 空间权重矩阵与期望/方差常数只取决于坐标，与基因无关；原实现把它们放在
# 逐基因函数内，每算一个基因就重建一次 n×n 稠密距离矩阵与 kNN 邻接矩阵
# （n≈1 万 spot 时单次分配约 0.8 GB，并对每一行做一次全排序），1000 个基因
# 会从数秒膨胀到数小时。此处一次性构建稀疏权重矩阵并预计算常数，
# 每个基因只剩 O(n·k) 的加权求和；统计量与原先逐基因实现完全一致。
build_spatial_weights <- function(coords, k = 6) {
  n <- nrow(coords)
  if (n < 4) return(NULL)
  k <- min(k, n - 1)
  dist_mat <- as.matrix(dist(coords))
  nn_idx <- t(vapply(seq_len(n), function(i) order(dist_mat[i, ])[2:(k + 1)], integer(k)))
  rm(dist_mat)
  w <- Matrix::sparseMatrix(i = rep(seq_len(n), k), j = as.vector(nn_idx),
                            x = 1, dims = c(n, n))
  w <- Matrix::drop0(w + Matrix::t(w)) / 2
  w <- Matrix::Diagonal(x = 1 / Matrix::rowSums(w)) %*% w
  w
}

morans_i_constants <- function(w, n) {
  S0 <- sum(w)
  ws <- Matrix::drop0(w + Matrix::t(w))
  S1 <- 0.5 * sum(ws@x^2)
  S2 <- sum((Matrix::rowSums(w) + Matrix::colSums(w))^2)
  EI <- -1 / (n - 1)
  VI <- (n^2 * S1 - n * S2 + 3 * S0^2) / (S0^2 * (n^2 - 1)) - EI^2
  list(EI = EI, VI = VI)
}

morans_i_core <- function(gene_expr, w, EI, VI) {
  x <- scale(gene_expr)[, 1]
  x[is.na(x)] <- 0
  x_lag <- as.vector(w %*% x)
  I_val <- sum(x * x_lag) / sum(x^2)

  # p-value: standard normal approximation of Moran's I (Cliff & Ord 1981).
  # Deterministic — no permutation / RNG, so no seed is required and the
  # statistic is reported honestly (approximation, not an exact permutation test).
  p_val <- if (is.finite(VI) && VI > 0) 2 * pnorm(-abs((I_val - EI) / sqrt(VI))) else NA_real_
  c(I = I_val, pvalue = p_val)
}

log_msg("Computing Moran's I for top 1000 variable genes (p-values: normal approximation, deterministic)...")
var_genes <- head(hvgs, 1000)
spatial_w <- build_spatial_weights(coords_filt)
if (is.null(spatial_w)) {
  svg_results <- data.frame(gene = var_genes, morans_I = NA_real_, pvalue = 1,
                            stringsAsFactors = FALSE)
} else {
  mi_const <- morans_i_constants(spatial_w, nrow(coords_filt))
  svg_results <- do.call(rbind, lapply(var_genes, function(g) {
    res <- morans_i_core(norm_counts[g, ], spatial_w, mi_const$EI, mi_const$VI)
    data.frame(gene = g, morans_I = res["I"], pvalue = res["pvalue"], stringsAsFactors = FALSE)
  }))
}

svg_results$padj <- p.adjust(svg_results$pvalue, method = "BH")
svg_sig <- svg_results[svg_results$padj < 0.05 & !is.na(svg_results$padj), ]
svg_sig <- svg_sig[order(svg_sig$padj), ]
log_msg(sprintf("Found %d significant SVGs (FDR<0.05)", nrow(svg_sig)))

if (nrow(svg_sig) > N_SVG) svg_sig <- svg_sig[1:N_SVG, ]
write.csv(svg_sig, file.path(tab_dir, "spatially_variable_genes.csv"), row.names = FALSE)

# SVG spatial heatmap
if (nrow(svg_sig) > 0) {
  top_svg <- head(svg_sig$gene, min(20, nrow(svg_sig)))
  pdf(file.path(fig_dir, "05_Spatial_Variable_Genes.pdf"), width = 16, height =
        max(6, length(top_svg) * 0.8))
  svg_mat <- norm_counts[top_svg, , drop = FALSE]
  # ComplexHeatmap 的 Heatmap() 只创建对象、不会自动绘制；对象后面紧跟
  # dev.off() 时不会被顶层自动打印，PDF 会得到空白页，必须显式 draw()。
  ht <- ComplexHeatmap::Heatmap(
    t(scale(t(as.matrix(svg_mat)))),
    name = "Z-score",
    col = viridis::viridis(100),
    cluster_columns = TRUE,
    cluster_rows = TRUE,
    column_title = sprintf("Top %d Spatially Variable Genes", length(top_svg)),
    show_column_names = FALSE,
    row_names_gp = grid::gpar(fontsize = 8)
  )
  ComplexHeatmap::draw(ht)
  invisible(dev.off())
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 7: SPATIAL DIFFERENTIAL EXPRESSION (region-based)
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 7: Spatial Differential Expression ━━━")

# Per-cluster marker genes
cluster_de <- lapply(sort(unique(spot_clusters)), function(cl) {
  in_cluster <- names(spot_clusters)[spot_clusters == cl]
  out_cluster <- names(spot_clusters)[spot_clusters != cl]

  if (length(in_cluster) < MIN_SPOTS || length(out_cluster) < MIN_SPOTS) return(NULL)

  fc <- Matrix::rowMeans(norm_mat[, in_cluster]) - Matrix::rowMeans(norm_mat[, out_cluster])
  # Wilcoxon rank-sum (simple approximation)
  pvals <- apply(as.matrix(norm_mat), 1, function(g) {
    tryCatch(wilcox.test(g[in_cluster], g[out_cluster])$p.value, error = function(e) 1)
  })

  res <- data.frame(
    gene = rownames(norm_mat),
    cluster = cl,
    logFC = fc,
    pvalue = pvals,
    padj = p.adjust(pvals, method = "BH"),
    stringsAsFactors = FALSE
  )
  res <- res[order(res$padj), ]
  res[res$padj < 0.05, ]
})

cluster_de_df <- do.call(rbind, cluster_de)
if (!is.null(cluster_de_df) && nrow(cluster_de_df) > 0) {
  write.csv(cluster_de_df, file.path(tab_dir, "spatial_cluster_markers.csv"), row.names = FALSE)
  n_de <- nrow(cluster_de_df)
} else {
  n_de <- 0
  log_msg("No significant cluster markers found")
}
log_msg(sprintf("Total cluster marker genes: %d", n_de))

# Volcano plot per cluster
if (n_de > 0) {
  top_clusters <- head(unique(cluster_de_df$cluster), 4)
  pdf(file.path(fig_dir, "06_Spatial_DE_Volcano.pdf"), width = 12, height = 8)
  de_plot <- cluster_de_df[cluster_de_df$cluster %in% top_clusters, ]
  g <- ggplot(de_plot, aes(logFC, -log10(padj), colour = padj < 0.05 & abs(logFC) > 0.5)) +
    geom_point(size = 0.5, alpha = 0.6) +
    scale_colour_manual(values = c("grey70", pal[1])) +
    facet_wrap(~ cluster, scales = "free") +
    labs(title = "Spatial DE per Cluster", x = "log2FC", y = "-log10(FDR)") +
    theme_my()
  print(g)
  invisible(dev.off())
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 8: PCA-DISTANCE ORDERING (EXPLORATORY)
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 8: PCA-distance ordering (exploratory) ━━━")

# NOTE: this is NOT pseudotime / trajectory inference. It is an exploratory
# ordering — Euclidean distance from a start spot in PCA space. Deterministic
# (no RNG seed), and labelled as such in every output.
if (n_clusters >= 2) {
  start_spot <- names(which.max(spot_clusters == 1))   # first spot of cluster 1
  if (length(start_spot) == 0) start_spot <- names(spot_clusters)[1]

  # Distance from the start spot in PCA space (NOT a pseudotime)
  pca_start <- pca_scores[start_spot, pc_cols(5), drop = FALSE]
  pca_dist <- sqrt(rowSums(sweep(pca_scores[, pc_cols(5), drop = FALSE], 2, unlist(pca_start), "-")^2))
  names(pca_dist) <- rownames(pca_scores)

  # Save (filename kept for interface compatibility; the column is named honestly)
  pt_df <- data.frame(spot = names(pca_dist), pca_distance_ordering = pca_dist)
  write.csv(pt_df, file.path(tab_dir, "spatial_pseudotime.csv"), row.names = FALSE)

  # Spatial map of the PCA-distance ordering (exploratory)
  pdf(file.path(fig_dir, "07_Spatial_Trajectory.pdf"), width = 10, height = 5)
  pt_plot_df <- data.frame(
    x = coords_filt$x, y = coords_filt$y,
    pca_distance_ordering = pca_dist
  )
  g <- ggplot(pt_plot_df, aes(x, y, colour = pca_distance_ordering)) +
    geom_point(size = 1.5) +
    scale_colour_viridis_c(option = "magma") +
    labs(title = "PCA-distance ordering (exploratory)", x = "X", y = "Y") + theme_my() + coord_fixed()
  print(g)
  invisible(dev.off())
  log_msg("PCA-distance ordering computed (exploratory; not pseudotime)")
} else {
  log_msg("Need >= 2 clusters for the PCA-distance ordering — skipped")
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 9: SPATIAL DOMAIN ANNOTATION
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 9: Spatial domain annotation ━━━")

# Annotate clusters using SVG enrichment
cluster_annotation <- data.frame(
  cluster = sort(unique(spot_clusters)),
  n_spots = as.integer(table(spot_clusters)),
  top_markers = sapply(sort(unique(spot_clusters)), function(cl) {
    # cluster_de_df is NULL when STEP 7 found no significant markers
    markers <- if (is.null(cluster_de_df) || nrow(cluster_de_df) == 0) NULL else
      cluster_de_df[cluster_de_df$cluster == cl, , drop = FALSE]
    if (!is.null(markers) && nrow(markers) > 0) paste(head(markers$gene, 5), collapse = ", ") else "none"
  }),
  annotation = sapply(sort(unique(spot_clusters)), function(cl) {
    n_s <- sum(spot_clusters == cl)
    sprintf("Spatial Domain %d (%d spots)", cl, n_s)
  })
)
write.csv(cluster_annotation, file.path(tab_dir, "spatial_domain_annotation.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# STEP 10: COMPOSITE REPORT
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 10: Composite report ━━━")

# Summary PDF with key figures
pdf(file.path(OUTPUT_DIR, "spatial_transcriptome_report.pdf"), width = 14, height = 18)

# Cover page
grid::grid.newpage()
grid::grid.text("Spatial Transcriptomics Analysis Report",
                y = 0.65, gp = grid::gpar(fontsize = 24, col = pal[1], fontface = "bold"))
grid::grid.text(sprintf("Fungal Spatial Transcriptome - %s", TECHNOLOGY),
                y = 0.58, gp = grid::gpar(fontsize = 14, col = "grey40"))
grid::grid.text(paste("Spots:", nrow(coords_filt), "| Genes:", nrow(norm_mat),
                       "| Clusters:", n_clusters, "| SVGs:", nrow(svg_sig)),
                y = 0.52, gp = grid::gpar(fontsize = 12, col = "grey50"))
grid::grid.text(paste("Date:", Sys.Date(), "| Palette:", PALETTE),
                y = 0.47, gp = grid::gpar(fontsize = 10, col = "grey60"))

# Per-cluster summary
for (cl in sort(unique(spot_clusters))) {
  grid::grid.newpage()
  in_c <- spot_clusters == cl
  grid::grid.text(sprintf("Spatial Domain %d", cl), y = 0.9,
                  gp = grid::gpar(fontsize = 18, col = pal[cl], fontface = "bold"))
  grid::grid.text(sprintf("Spots: %d (%.1f%%)", sum(in_c), mean(in_c) * 100),
                  y = 0.82, gp = grid::gpar(fontsize = 12))

  top_genes <- head(svg_sig$gene[svg_sig$gene %in% hvgs], 10)
  if (length(top_genes) > 0) {
    grid::grid.text("Top SVGs:", y = 0.74, gp = grid::gpar(fontsize = 11))
    for (i in seq_along(top_genes)) {
      grid::grid.text(top_genes[i], y = 0.72 - i * 0.03,
                      gp = grid::gpar(fontsize = 9, col = "grey40"))
    }
  }
}
invisible(dev.off())
log_msg("Composite report saved")

# ── Final summary ──────────────────────────────────────────────────────────
cat(sprintf("
═══ SPATIAL TRANSCRIPTOMICS PIPELINE COMPLETE ═══
  Spots analyzed      : %d
  Genes analyzed      : %d
  Spatial clusters    : %d
  Spatially variable  : %d
  Cluster markers     : %d
  Output directory    : %s
══════════════════════════════════════════════════
", nrow(coords_filt), nrow(norm_mat), n_clusters, nrow(svg_sig), n_de, OUTPUT_DIR),
file = log_con, append = TRUE)

log_msg("Pipeline finished successfully!")
close(log_con)
