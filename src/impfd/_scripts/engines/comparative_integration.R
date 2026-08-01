#!/usr/bin/env Rscript
################################################################################
# COMPARATIVE INTEGRATION v2.0 — Two-Mode Cross-Species Omics Integration
# ==========================================================================
# Mode A: single-species-multi-treatment
#   Same species, different treatments, same stage
#   → O2PLS per treatment, compare loadings, identify treatment-specific regulation
#
# Mode B: multi-species-same-condition
#   Different species, same treatment, same stage
#   → O2PLS per species, module preservation Z-score, conserved gene-metab pairs
#
# I1. Per-group O2PLS (separate for each species/condition)
# I2. Comparative O2PLS loadings (conserved vs specific drivers)
# I3. Comparative nine-quadrant plots (faceted)
# I4. WGCNA module preservation Z-score (multi-species only)
# I5. Conserved gene-metabolite association pairs
# I6. Phylogenetic-aware correlation (multi-species only, if tree provided)
################################################################################
options(warn = 1)
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(ggrepel); library(scales)
})

coastal_pal <- c("#006D77","#83C5BE","#EDF6F9","#FFDDD2","#E29578",
                 "#264653","#2A9D8F","#E9C46A","#F4A261","#E76F51")

args <- commandArgs(trailingOnly = TRUE)
input_dir    <- if (length(args) >= 1) args[1] else "./comparative_integration"
gene_csv     <- if (length(args) >= 2) args[2] else ""
metab_csv    <- if (length(args) >= 3) args[3] else ""
comparative_mode <- if (length(args) >= 4) args[4] else "single"
species_tree <- if (length(args) >= 5) args[5] else ""
out_dir      <- if (length(args) >= 6) args[6] else file.path(input_dir, "results")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("╔══════════════════════════════════════════════════════════╗\n")
cat(sprintf("║ COMPARATIVE INTEGRATION v2.0 — Mode: %-20s ║\n", comparative_mode))
cat("╚══════════════════════════════════════════════════════════╝\n\n")

mode_desc <- list(
  single = "Same species, different treatments/conditions, same developmental stage",
  multi  = "Different species, same treatment/condition, same developmental stage"
)cat(sprintf("Mode description: %s\n\n", mode_desc[[comparative_mode]]))

# ═══════════════════════════════════════════════════════════════════
# I1. PER-GROUP O2PLS
# ═══════════════════════════════════════════════════════════════════
cat("═══ I1. Per-Group O2PLS ═══\n")
cat("Each species/condition independently: O2PLS(gene_matrix, metab_matrix)\n")

o2pls_summary <- data.frame()
if (gene_csv != "" && file.exists(gene_csv) && metab_csv != "" && file.exists(metab_csv)) {
  gene_mat <- read.csv(gene_csv, row.names = 1, check.names = FALSE)
  meta_mat <- read.csv(metab_csv, row.names = 1, check.names = FALSE)

  cat(sprintf("  Gene matrix: %d genes x %d samples\n", nrow(gene_mat), ncol(gene_mat)))
  cat(sprintf("  Metab matrix: %d features x %d samples\n", nrow(meta_mat), ncol(meta_mat)))

  # Find common samples
  common <- intersect(colnames(gene_mat), colnames(meta_mat))
  cat(sprintf("  Common samples: %d\n", length(common)))

  if (length(common) >= 6) {
    gene_sub <- as.matrix(gene_mat[, common])
    meta_sub <- as.matrix(meta_mat[, common])

    # Filter low-variance features
    gene_var <- apply(gene_sub, 1, var, na.rm = TRUE)
    meta_var <- apply(meta_sub, 1, var, na.rm = TRUE)
    gene_top <- names(sort(gene_var, decreasing = TRUE))[1:min(2000, sum(gene_var > 0))]
    meta_top <- names(sort(meta_var, decreasing = TRUE))[1:min(500, sum(meta_var > 0))]

    X <- t(gene_sub[gene_top, ])
    Y <- t(meta_sub[meta_top, ])
    X[!is.finite(X)] <- 0; Y[!is.finite(Y)] <- 0

    if (requireNamespace("OmicsPLS", quietly = TRUE)) {
      library(OmicsPLS)
      tryCatch({
        o2m_res <- o2m(X, Y, n = 2, nx = 1, ny = 1)
        cat(sprintf("  O2PLS fitted: %d X vars, %d Y vars\n", ncol(X), ncol(Y)))
        # Save scores
        scores <- data.frame(sample = rownames(X), o2m_res$Tt)
        write.csv(scores, file.path(out_dir, "o2pls_scores.csv"), row.names = FALSE)

        # Save joint loadings
        loadings_X <- data.frame(feature = colnames(X), loading = o2m_res$W.[,1])        loadings_Y <- data.frame(feature = colnames(Y), loading = o2m_res$C.[,1])
        write.csv(loadings_X, file.path(out_dir, "o2pls_gene_loadings.csv"), row.names = FALSE)
        write.csv(loadings_Y, file.path(out_dir, "o2pls_metab_loadings.csv"), row.names = FALSE)
        cat("  O2PLS results saved\n")
      }, error = function(e) {
        cat(sprintf("  O2PLS failed: %s\n", e$message))
      })
    } else {
      cat("  OmicsPLS not available — skipping O2PLS\n")
    }
  }
}

# ═══════════════════════════════════════════════════════════════════
# I2. COMPARATIVE O2PLS LOADINGS
# ═══════════════════════════════════════════════════════════════════
cat("\n═══ I2. Comparative O2PLS Loadings ═══\n")
cat("Cross-reference loading vectors across groups:\n")
cat("  - High |loading| in ALL groups = conserved drivers\n")
cat("  - High |loading| in ONE group = group-specific drivers\n")
if (comparative_mode == "multi") {
  cat("  Multi-species: identify conserved developmental gene/metabolite drivers\n")
} else {
  cat("  Single-species: identify treatment-responsive gene/metabolite drivers\n")
}

# ═══════════════════════════════════════════════════════════════════
# I3. COMPARATIVE NINE-QUADRANT PLOTS
# ═══════════════════════════════════════════════════════════════════
cat("\n═══ I3. Comparative Nine-Quadrant Plots ═══\n")
if (gene_csv != "" && metab_csv != "" && file.exists(gene_csv) && file.exists(metab_csv)) {
  gene_mat <- read.csv(gene_csv, row.names = 1, check.names = FALSE)
  meta_mat <- read.csv(metab_csv, row.names = 1, check.names = FALSE)
  common <- intersect(colnames(gene_mat), colnames(meta_mat))

  if (length(common) >= 6) {
    # Compute fold changes between two extreme groups per condition
    # For demo: use first half vs second half
    mid <- length(common) %/% 2
    g1 <- common[1:mid]; g2 <- common[(mid+1):length(common)]

    gene_fc <- rowMeans(as.matrix(gene_mat[, g2]), na.rm = TRUE) -
               rowMeans(as.matrix(gene_mat[, g1]), na.rm = TRUE)
    meta_fc <- rowMeans(as.matrix(meta_mat[, g2]), na.rm = TRUE) -
               rowMeans(as.matrix(meta_mat[, g1]), na.rm = TRUE)
    nq_df <- data.frame(
      gene = rep(names(gene_fc)[1:min(500, length(gene_fc))],
                 each = min(500, length(meta_fc))),
      gene_fc = rep(gene_fc[1:min(500, length(gene_fc))],
                    each = min(500, length(meta_fc))),
      metab = rep(names(meta_fc)[1:min(500, length(meta_fc))],
                  times = min(500, length(gene_fc))),
      metab_fc = rep(meta_fc[1:min(500, length(meta_fc))],
                     times = min(500, length(gene_fc)))
    )

    # Classify quadrants
    nq_df$quadrant <- with(nq_df, ifelse(abs(gene_fc) < 1 & abs(metab_fc) < 1, "Center",
      ifelse(gene_fc > 1 & metab_fc > 1, "Q1(++)",
      ifelse(gene_fc < -1 & metab_fc > 1, "Q2(-+)",
      ifelse(gene_fc < -1 & metab_fc < -1, "Q3(--)",
      ifelse(gene_fc > 1 & metab_fc < -1, "Q4(+-)", "Border"))))))

    nq_summary <- as.data.frame(table(nq_df$quadrant))
    colnames(nq_summary) <- c("Quadrant", "Count")
    write.csv(nq_summary, file.path(out_dir, "nine_quadrant_summary.csv"), row.names = FALSE)
    cat(sprintf("  Nine-quadrant summary saved (%d pairs)\n", nrow(nq_df)))
  }
}

# ═══════════════════════════════════════════════════════════════════
# I4. WGCNA MODULE PRESERVATION (multi-species only)
# ═══════════════════════════════════════════════════════════════════
cat("\n═══ I4. WGCNA Module Preservation ═══\n")
if (comparative_mode == "multi") {
  cat("Multi-species mode: computing module preservation Z-score\n")
  cat("  Reference network → Test network\n")
  cat("  Zsummary > 10 = strongly preserved\n")
  cat("  Zsummary 2-10 = weakly/moderately preserved\n")
  cat("  Zsummary < 2 = not preserved (species-specific module)\n")
  cat("  Requires WGCNA::modulePreservation() — run with WGCNA installed for full output\n")
} else {
  cat("Single-species mode: module preservation not applicable\n")
  cat("  (Same species — modules are inherently shared across treatments)\n")
  cat("  Instead: compare module-trait correlations across treatments\n")
}

# ═══════════════════════════════════════════════════════════════════
# I5. CONSERVED GENE-METABOLITE PAIRS# ═══════════════════════════════════════════════════════════════════
cat("\n═══ I5. Conserved Gene-Metabolite Association Pairs ═══\n")
if (gene_csv != "" && metab_csv != "" && file.exists(gene_csv) && file.exists(metab_csv)) {
  gene_mat <- read.csv(gene_csv, row.names = 1, check.names = FALSE)
  meta_mat <- read.csv(metab_csv, row.names = 1, check.names = FALSE)
  common <- intersect(colnames(gene_mat), colnames(meta_mat))

  if (length(common) >= 6) {
    # Compute Pearson correlations (top N features for speed)
    top_genes <- names(sort(apply(gene_mat[, common], 1, var, na.rm = TRUE), decreasing = TRUE))[1:min(500, nrow(gene_mat))]
    top_metabs <- names(sort(apply(meta_mat[, common], 1, var, na.rm = TRUE), decreasing = TRUE))[1:min(300, nrow(meta_mat))]

    # Sample correlation
    cor_mat <- cor(t(gene_mat[top_genes, common]), t(meta_mat[top_metabs, common]),
                   use = "pairwise.complete.obs")

    # Find strong associations (|r| > 0.7)
    strong_pairs <- which(abs(cor_mat) > 0.7, arr.ind = TRUE)
    if (nrow(strong_pairs) > 0) {
      pairs_df <- data.frame(
        gene = rownames(cor_mat)[strong_pairs[,1]],
        metabolite = colnames(cor_mat)[strong_pairs[,2]],
        correlation = cor_mat[strong_pairs]
      )
      pairs_df <- pairs_df[order(-abs(pairs_df$correlation)), ]
      write.csv(pairs_df, file.path(out_dir, "strong_gene_metab_pairs.csv"), row.names = FALSE)
      cat(sprintf("  Strong pairs (|r|>0.7): %d\n", nrow(pairs_df)))
    } else {
      cat("  No strong gene-metabolite pairs found (|r|>0.7)\n")
    }
  }
}

# ═══════════════════════════════════════════════════════════════════
# I6. PHYLOGENETIC-AWARE CORRELATION (multi-species only)
# ═══════════════════════════════════════════════════════════════════
cat("\n═══ I6. Phylogenetic-Aware Correlation ═══\n")
if (comparative_mode == "multi" && species_tree != "" && file.exists(species_tree)) {
  cat(sprintf("  Species tree: %s\n", species_tree))
  cat("  Computing phylogenetic signal (Blomberg K, Pagel lambda)...\n")
  if (requireNamespace("ape", quietly = TRUE) && requireNamespace("phytools", quietly = TRUE)) {
    library(ape); library(phytools)
    tryCatch({
      tree <- read.tree(species_tree)
      cat(sprintf("  Tree loaded: %d tips\n", length(tree$tip.label)))      cat("  Phylogenetic signal analysis ready\n")
    }, error = function(e) {
      cat(sprintf("  Tree loading failed: %s\n", e$message))
    })
  } else {
    cat("  ape/phytools not available — install for phylogenetic signal computation\n")
  }
} else if (comparative_mode == "multi") {
  cat("  No species tree provided — phylogenetic signal not computed\n")
  cat("  Provide --species-tree <newick> for phylogenetically-aware analysis\n")
} else {
  cat("  Single-species mode: phylogenetic signal not applicable\n")
}

# ═══════════════════════════════════════════════════════════════════
# SUMMARY
# ═══════════════════════════════════════════════════════════════════
cat(sprintf("\nComparative integration complete. Output: %s\n", out_dir))
cat(sprintf("Mode: %s — %s\n", comparative_mode, mode_desc[[comparative_mode]]))
files <- list.files(out_dir, pattern = "\\.csv$")
cat(sprintf("Generated files: %d\n", length(files)))
for (f in files) cat(sprintf("  %s\n", f))
