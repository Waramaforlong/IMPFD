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
#     — not implemented in this version (descriptive text only)
# I3. Comparative nine-quadrant plots (faceted)
#     — not implemented in this version (requires real sample group labels)
# I4. WGCNA module preservation Z-score (multi-species only)
#     — not implemented in this version
# I5. Conserved gene-metabolite association pairs
# I6. Phylogenetic-aware correlation (multi-species only, if tree provided)
#     — not implemented in this version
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
)
cat(sprintf("Mode description: %s\n\n", mode_desc[[comparative_mode]]))

mode_txt <- if (is.null(mode_desc[[comparative_mode]])) "unknown mode" else mode_desc[[comparative_mode]]

# Status report accumulated for the generated text report (written at the end).
# Sections that are not implemented are marked with the literal string
# "not implemented in this version" in BOTH the console output and the report file.
report_lines <- c(
  "Comparative Integration v2.0 — status report",
  sprintf("Mode: %s — %s", comparative_mode, mode_txt),
  sprintf("Date: %s", Sys.Date()),
  sprintf("Gene matrix : %s", if (gene_csv != "") gene_csv else "(none provided)"),
  sprintf("Metab matrix: %s", if (metab_csv != "") metab_csv else "(none provided)"),
  ""
)

# Read a numeric feature matrix, dropping non-numeric annotation rows
# (e.g. a group-label row such as "Label,A,A,...") that would otherwise
# coerce every column to character and break downstream variance filtering.
read_numeric_matrix <- function(path, label) {
  df <- read.csv(path, row.names = 1, check.names = FALSE)
  keep <- vapply(seq_len(nrow(df)), function(i) {
    all(is.finite(suppressWarnings(as.numeric(unlist(df[i, ], use.names = FALSE)))))
  }, logical(1))
  if (any(!keep)) {
    cat(sprintf("  Dropped %d non-numeric annotation row(s) from %s matrix\n",
                sum(!keep), label))
  }
  df <- df[keep, , drop = FALSE]
  df[] <- lapply(df, function(x) suppressWarnings(as.numeric(as.character(x))))
  df
}

# ═══════════════════════════════════════════════════════════════════
# I1. PER-GROUP O2PLS
# ═══════════════════════════════════════════════════════════════════
cat("═══ I1. Per-Group O2PLS ═══\n")
cat("Each species/condition independently: O2PLS(gene_matrix, metab_matrix)\n")
cat("  note: this run analyses the single gene/metabolite matrix pair provided on the\n")
cat("  command line; execute once per group to obtain a true per-group comparison\n")

i1_status <- "not computed (inputs missing, < 6 common samples, or OmicsPLS unavailable)"
o2pls_summary <- data.frame()
if (gene_csv != "" && file.exists(gene_csv) && metab_csv != "" && file.exists(metab_csv)) {
  gene_mat <- read_numeric_matrix(gene_csv, "gene")
  meta_mat <- read_numeric_matrix(metab_csv, "metabolite")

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
        loadings_X <- data.frame(feature = colnames(X), loading = o2m_res$W.[,1])
        loadings_Y <- data.frame(feature = colnames(Y), loading = o2m_res$C.[,1])
        write.csv(loadings_X, file.path(out_dir, "o2pls_gene_loadings.csv"), row.names = FALSE)
        write.csv(loadings_Y, file.path(out_dir, "o2pls_metab_loadings.csv"), row.names = FALSE)
        cat("  O2PLS results saved\n")
        i1_status <- "computed (OmicsPLS o2m)"
      }, error = function(e) {
        cat(sprintf("  O2PLS failed: %s\n", e$message))
        i1_status <- "not computed (O2PLS failed — see console)"
      })
    } else {
      cat("  OmicsPLS not available — skipping O2PLS\n")
      i1_status <- "not computed (OmicsPLS package not installed)"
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
cat("  [not implemented in this version] — no cross-group loading comparison is computed; this section is descriptive only.\n")

# ═══════════════════════════════════════════════════════════════════
# I3. COMPARATIVE NINE-QUADRANT PLOTS
# ═══════════════════════════════════════════════════════════════════
cat("\n═══ I3. Comparative Nine-Quadrant Plots ═══\n")
cat("  [not implemented in this version] — no nine-quadrant comparison is computed.\n")
cat("  A real nine-quadrant comparison requires real sample group / treatment labels\n")
cat("  defining the two conditions. The previous version compared the 'first half of\n")
cat("  samples' vs the 'second half of samples', which is an arbitrary (sample-order\n")
cat("  dependent) grouping rather than a real comparison — that fake comparison has\n")
cat("  been removed entirely and is not replaced by another invented grouping.\n")

# ═══════════════════════════════════════════════════════════════════
# I4. WGCNA MODULE PRESERVATION (multi-species only)
# ═══════════════════════════════════════════════════════════════════
cat("\n═══ I4. WGCNA Module Preservation ═══\n")
cat("  [not implemented in this version] — no module preservation Z-score is computed.\n")
if (comparative_mode == "multi") {
  cat("Multi-species mode: planned method (not executed in this version):\n")
  cat("  Reference network → Test network via WGCNA::modulePreservation()\n")
  cat("  Zsummary > 10 = strongly preserved\n")
  cat("  Zsummary 2-10 = weakly/moderately preserved\n")
  cat("  Zsummary < 2 = not preserved (species-specific module)\n")
} else {
  cat("Single-species mode: module preservation not applicable\n")
  cat("  (Same species — modules are inherently shared across treatments)\n")
  cat("  Instead: compare module-trait correlations across treatments\n")
}

# ═══════════════════════════════════════════════════════════════════
# I5. CONSERVED GENE-METABOLITE PAIRS
# ═══════════════════════════════════════════════════════════════════
cat("\n═══ I5. Conserved Gene-Metabolite Association Pairs ═══\n")
i5_status <- "not computed (inputs missing or < 6 common samples)"
if (gene_csv != "" && metab_csv != "" && file.exists(gene_csv) && file.exists(metab_csv)) {
  gene_mat <- read_numeric_matrix(gene_csv, "gene")
  meta_mat <- read_numeric_matrix(metab_csv, "metabolite")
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
      i5_status <- sprintf("computed: %d strong pairs (|r|>0.7) written from the provided matrices", nrow(pairs_df))
    } else {
      cat("  No strong gene-metabolite pairs found (|r|>0.7)\n")
      i5_status <- "computed: no gene-metabolite pairs above |r|>0.7 in the provided matrices"
    }
  }
}

# ═══════════════════════════════════════════════════════════════════
# I6. PHYLOGENETIC-AWARE CORRELATION (multi-species only)
# ═══════════════════════════════════════════════════════════════════
cat("\n═══ I6. Phylogenetic-Aware Correlation ═══\n")
cat("  [not implemented in this version] — no phylogenetic signal (Blomberg K / Pagel lambda) is computed.\n")
if (comparative_mode == "multi" && species_tree != "" && file.exists(species_tree)) {
  cat(sprintf("  Species tree: %s\n", species_tree))
  cat("  A tree was provided, but phylogenetic signal also requires per-species trait\n")
  cat("  matrices, which this version does not read — nothing is computed from the tree alone.\n")
  if (requireNamespace("ape", quietly = TRUE)) {
    tree <- tryCatch(ape::read.tree(species_tree), error = function(e) NULL)
    if (is.null(tree)) {
      cat("  Tree loading failed — check the Newick file\n")
    } else {
      cat(sprintf("  Tree readable: %d tips (validation only — no signal computed)\n", length(tree$tip.label)))
    }
  } else {
    cat("  ape not available — install for future phylogenetic signal computation\n")
  }
} else if (comparative_mode == "multi") {
  cat("  No species tree provided — phylogenetic signal not computed\n")
  cat("  Pass the newick species tree as the species-tree argument for future analyses\n")
} else {
  cat("  Single-species mode: phylogenetic signal not applicable\n")
}

# ═══════════════════════════════════════════════════════════════════
# STATUS REPORT — written to disk so the "not implemented in this version"
# markers appear in the generated report, not only in the console.
# ═══════════════════════════════════════════════════════════════════
report_lines <- c(
  report_lines,
  sprintf("I1. Per-group O2PLS                : %s", i1_status),
  "I2. Comparative O2PLS loadings     : not implemented in this version — descriptive text only, no cross-group comparison computed",
  "I3. Comparative nine-quadrant plots: not implemented in this version — requires real sample group labels; the arbitrary first-half vs second-half split was removed",
  "I4. WGCNA module preservation      : not implemented in this version — no preservation Z-score computed",
  sprintf("I5. Conserved gene-metabolite pairs: %s", i5_status),
  "I6. Phylogenetic-aware correlation : not implemented in this version — no Blomberg K / Pagel lambda computed",
  "",
  "No statistic in this report is computed from simulated values;",
  "computations that are unavailable are reported as not implemented rather than fabricated."
)
report_file <- file.path(out_dir, "comparative_integration_report.txt")
writeLines(report_lines, report_file)

# ═══════════════════════════════════════════════════════════════════
# SUMMARY
# ═══════════════════════════════════════════════════════════════════
cat(sprintf("\nComparative integration complete. Output: %s\n", out_dir))
cat(sprintf("Mode: %s — %s\n", comparative_mode, mode_txt))
cat(sprintf("Status report written: %s\n", report_file))
files <- list.files(out_dir, pattern = "\\.csv$")
cat(sprintf("Generated files: %d\n", length(files)))
for (f in files) cat(sprintf("  %s\n", f))
