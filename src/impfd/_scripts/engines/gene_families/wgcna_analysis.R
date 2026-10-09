#!/usr/bin/env Rscript
# ============================================================================
# wgcna_analysis.R
# WGCNA Co-expression Network Analysis for Fungal Development
#
# Identifies co-expression modules and correlates them with developmental
# stages. Cross-links modules to gene families for regulatory inference.
#
# Input (env vars):
#   MATRIX_CSV   — expression matrix (genes × samples)            [REQUIRED]
#   SAMPLES_CSV  — sample table with sample_id + stage columns    [REQUIRED]
#                  (or a table with those columns inside SAMPLES_DIR)
#   SAMPLES_DIR  — directory scanned for the stage-assignment table
#   ANNOT_DIR    — dir with family_members/<FAM>_members.csv (real family sets)
#   OUTPUT_DIR   — output directory
#   PADJ_CUTOFF  — adjusted-p cutoff (default 0.05)
#
# Module-family enrichment is computed with a real hypergeometric test over
# the real member lists; if no annotation is available the section is skipped
# with a note (never simulated).
#
# Hard-fails when the real matrix or stage table is missing, unless
# ALLOW_SYNTHETIC=1 is set (demo data only — never use for science).
# ============================================================================

options(warn = 1)
suppressPackageStartupMessages({
  library(WGCNA)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(pheatmap)
  library(patchwork)
  library(dynamicTreeCut)
})
allowWGCNAThreads()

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

# ── Configuration (env-var interface) ────────────────────────────────────────
mat_csv     <- Sys.getenv("MATRIX_CSV", "")
samples_dir <- Sys.getenv("SAMPLES_DIR", "")
samples_csv <- Sys.getenv("SAMPLES_CSV", "")
annot_dir   <- Sys.getenv("ANNOT_DIR", "")
out_dir     <- Sys.getenv("OUTPUT_DIR", ".")
padj_cut    <- as.numeric(Sys.getenv("PADJ_CUTOFF", "0.05"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── Locate a REAL developmental-stage assignment table ───────────────────────
find_stage_table <- function(explicit, dir) {
  cand <- character(0)
  if (nzchar(explicit) && file.exists(explicit)) cand <- c(cand, explicit)
  if (nzchar(dir) && dir.exists(dir)) {
    cand <- c(cand, list.files(dir, pattern = "\\.(csv|tsv|txt)$", full.names = TRUE, recursive = TRUE))
  }
  for (f in cand) {
    hdr <- tryCatch(readLines(f, n = 1, warn = FALSE), error = function(e) character(0))
    if (length(hdr) == 0L) next
    cols <- strsplit(hdr, "[,\t]")[[1]]
    if (any(grepl("stage|condition|timepoint|developmental|tissue", cols, ignore.case = TRUE)) &&
        any(grepl("sample|^id$", cols, ignore.case = TRUE))) {
      sep <- if (grepl("\t", hdr)) "\t" else ","
      df <- tryCatch(read.delim(f, sep = sep, stringsAsFactors = FALSE), error = function(e) NULL)
      if (!is.null(df) && nrow(df) > 0L) return(df)
    }
  }
  NULL
}
read_stage_table <- function(df) {
  cn  <- colnames(df)
  sid <- cn[grepl("^(sample_?id|sample|sample_?name|id)$", cn, ignore.case = TRUE)][1]
  stg <- cn[grepl("^(stage|condition|timepoint|developmental_?stage|tissue|group)$", cn, ignore.case = TRUE)][1]
  if (is.na(sid) || is.na(stg)) return(NULL)
  out <- data.frame(sample_id = as.character(df[[sid]]),
                    stage     = as.character(df[[stg]]), stringsAsFactors = FALSE)
  out <- out[!is.na(out$sample_id) & nzchar(out$sample_id) &
             !is.na(out$stage) & nzchar(out$stage), , drop = FALSE]
  if (nrow(out) == 0L) NULL else out
}

# ── Load expression data (REQUIRED) ─────────────────────────────────────────
cat("[WGCNA] Loading expression data...\n")
allow_synth <- Sys.getenv("ALLOW_SYNTHETIC", "0") == "1"
synth_announced <- FALSE
stage_labels <- NULL

if (!file.exists(mat_csv)) {
  if (!allow_synth) {
    stop("缺少真实输入: expression matrix (MATRIX_CSV) (如需演示数据请设 ALLOW_SYNTHETIC=1)")
  }
  cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
  synth_announced <- TRUE

  # ── Synthetic demo branch (gated) ──────────────────────────────────────────
  n_genes <- 3000
  n_samples <- 20
  stages <- rep(c("Mycelium","Primordium","YoungFB","MatureFB","Spore"), each = 4)
  set.seed(42)
  expr_mat <- matrix(rnorm(n_genes * n_samples, mean = 8, sd = 2), nrow = n_genes)
  # Inject some co-expression structure
  for (mod in 1:6) {
    mod_genes <- (1 + (mod-1)*100):(mod*100)
    mod_pattern <- rnorm(n_samples, mean = 0, sd = 1.5)
    expr_mat[mod_genes, ] <- expr_mat[mod_genes, ] + matrix(rep(mod_pattern, each = length(mod_genes)),
                                                              nrow = length(mod_genes), byrow = TRUE)
  }
  colnames(expr_mat) <- paste0("Sample", seq_len(n_samples))
  rownames(expr_mat) <- paste0("Gene", seq_len(n_genes))
  expr <- as.data.frame(t(expr_mat))
  stage_labels <- data.frame(sample_id = colnames(expr_mat), stage = stages,
                             stringsAsFactors = FALSE)
} else {
  expr_df <- read.csv(mat_csv, row.names = 1, check.names = FALSE)
  expr <- as.data.frame(t(expr_df))
}

# ── Resolve stage labels (REQUIRED; no random assignment) ────────────────────
if (is.null(stage_labels)) {
  st_tbl <- find_stage_table(samples_csv, samples_dir)
  stage_labels <- if (!is.null(st_tbl)) read_stage_table(st_tbl) else NULL
  if (is.null(stage_labels)) {
    if (!allow_synth) {
      stop("缺少真实输入: developmental-stage sample table (SAMPLES_CSV, or a sample table with a stage column in SAMPLES_DIR) (如需演示数据请设 ALLOW_SYNTHETIC=1)")
    }
    if (!synth_announced) {
      cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
    }
    stage_labels <- data.frame(
      sample_id = rownames(expr),
      stage     = rep(c("Mycelium","Primordium","YoungFB","MatureFB","Spore"),
                      length.out = nrow(expr)),
      stringsAsFactors = FALSE)
  }
}

stage_map <- setNames(stage_labels$stage, stage_labels$sample_id)
stage_vec <- unname(stage_map[rownames(expr)])
if (sum(!is.na(stage_vec)) == 0L) {
  stop("缺少真实输入: developmental-stage assignment — no sample ids in SAMPLES_CSV/SAMPLES_DIR match the MATRIX_CSV samples (如需演示数据请设 ALLOW_SYNTHETIC=1)")
}
if (any(is.na(stage_vec))) {
  cat(sprintf("[WGCNA] %d of %d samples lack stage labels — excluded from module-trait correlation\n",
              sum(is.na(stage_vec)), length(stage_vec)))
}

# ── Sample metadata (stage colours from the workflow, when available) ────────
if (dir.exists(samples_dir) && file.exists(file.path(samples_dir, "stage_colors.rds"))) {
  stage_colors <- readRDS(file.path(samples_dir, "stage_colors.rds"))
} else {
  stage_colors <- setNames(journal_palette[seq_len(5)],
                           c("Mycelium","Primordium","YoungFB","MatureFB","Spore"))
}

gsg <- goodSamplesGenes(expr, verbose = 0)
if (!gsg$allOK) {
  expr <- expr[, gsg$goodGenes, drop = FALSE]
  cat(sprintf("[WGCNA] Removed %d bad genes\n", sum(!gsg$goodGenes)))
}

# ── Soft threshold ───────────────────────────────────────────────────────────
cat("[WGCNA] Testing soft thresholds...\n")
powers <- 1:20
sft <- pickSoftThreshold(expr, powerVector = powers, networkType = "signed", verbose = 0)

pdf(file.path(out_dir, "01_soft_threshold.pdf"), width = 9, height = 5)
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1))
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
     xlab = "Soft Threshold (power)", ylab = expression(R^2),
     main = "Scale Independence", type = "n", col = color_text)
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
     labels = powers, col = color_text, cex = 0.9)
abline(h = 0.85, col = color_up, lty = 2, lwd = 1.5)

plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     main = "Mean Connectivity", type = "n", col = color_text)
text(sft$fitIndices[,1], sft$fitIndices[,5], labels = powers,
     col = color_text, cex = 0.9)
dev.off()

best_power <- sft$powerEstimate
if (is.na(best_power)) best_power <- 6  # WGCNA-recommended fallback when no power reaches the fit criterion
cat(sprintf("[WGCNA] Best soft power: %d\n", best_power))

# ── Blockwise modules ────────────────────────────────────────────────────────
cat("[WGCNA] Building blockwise network...\n")
net <- blockwiseModules(expr, power = best_power, networkType = "signed",
    TOMType = "signed", minModuleSize = 30, reassignThreshold = 1e-6,
    mergeCutHeight = 0.25, numericLabels = TRUE, pamRespectsDendro = FALSE,
    saveTOMs = FALSE, verbose = 0, maxBlockSize = 30000)

n_modules <- length(unique(net$colors))
cat(sprintf("[WGCNA] %d modules identified (incl. grey = unassigned)\n", n_modules))

# ── Module eigengene heatmap ─────────────────────────────────────────────────
MEs <- net$MEs
colnames(MEs) <- gsub("^ME", "M", colnames(MEs))

pdf(file.path(out_dir, "02_eigengene_heatmap.pdf"), width = 12, height = 9)
pheatmap(t(MEs), cluster_rows = ncol(MEs) > 1, cluster_cols = nrow(MEs) > 1,
         show_colnames = TRUE, fontsize_col = 7, fontsize_row = 8,
         color = colorRampPalette(c(gradient_low, "white", gradient_high))(100),
         main = "WGCNA Module Eigengenes", border_color = NA)
dev.off()

# ── Module size distribution ─────────────────────────────────────────────────
mod_sizes <- table(net$colors)
mod_df <- data.frame(
  Module = paste0("M", names(mod_sizes)),
  Size   = as.integer(mod_sizes),
  stringsAsFactors = FALSE
)

p1 <- ggplot(mod_df, aes(x = reorder(Module, -Size), y = Size, fill = Module)) +
  geom_bar(stat = "identity", color = color_border, linewidth = 0.25) +
  scale_fill_manual(values = rep(journal_palette, length.out = nrow(mod_df))) +
  labs(title = "WGCNA Co-expression Module Sizes",
       subtitle = paste("Power =", best_power, "| Network = Signed"),
       x = "Module", y = "Number of Genes") +
  theme_journal() + theme(legend.position = "none")
ggsave(file.path(out_dir, "03_module_sizes.pdf"), p1, width = 10, height = 5, device = "pdf")

# ── Module membership ────────────────────────────────────────────────────────
mod_membership <- data.frame(
  gene_id = colnames(expr),
  module  = paste0("M", net$colors),
  stringsAsFactors = FALSE
)
write.csv(mod_membership, file.path(out_dir, "module_membership.csv"), row.names = FALSE)

# ── Module-family enrichment (REAL hypergeometric test, or skipped) ──────────
find_member_dir <- function(annot, mat, out) {
  cand <- c(if (nzchar(annot)) annot,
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

families <- c("CAZyme","Protease","TF","Transporter","Kinase","CYP450","SM_BGC",
              "HSP","Mating","Ubiquitin","Epigenetic","RasGTPase","ROS","Autophagy","Terpene")
active_mods <- setdiff(unique(mod_membership$module), "M0")

enrich <- NULL
members <- read_members(find_member_dir(annot_dir, mat_csv, out_dir))
if (!is.null(members)) {
  universe <- colnames(expr)
  fam_sets <- lapply(members, function(ids) intersect(ids, universe))
  fam_sets <- fam_sets[vapply(fam_sets, length, integer(1)) > 0L]
  mod_genes <- split(mod_membership$gene_id, mod_membership$module)
  mod_genes <- mod_genes[intersect(active_mods, names(mod_genes))]
  if (length(fam_sets) > 0L && length(mod_genes) > 0L) {
    enrich <- expand.grid(Module = names(mod_genes), Family = names(fam_sets),
                          stringsAsFactors = FALSE)
    mod_sizes_v <- vapply(mod_genes, length, integer(1))
    fam_sizes_v <- vapply(fam_sets,  length, integer(1))
    enrich$n_module  <- as.integer(mod_sizes_v[enrich$Module])
    enrich$n_family  <- as.integer(fam_sizes_v[enrich$Family])
    enrich$n_overlap <- mapply(function(m, f) length(intersect(mod_genes[[m]], fam_sets[[f]])),
                               enrich$Module, enrich$Family)
    enrich$expected  <- enrich$n_module * enrich$n_family / length(universe)
    # log2 observed/expected with a 0.5 pseudocount to keep zero overlaps finite
    enrich$enrichment <- log2((enrich$n_overlap + 0.5) / (enrich$expected + 0.5))
    enrich$pval <- phyper(enrich$n_overlap - 1, enrich$n_family,
                          length(universe) - enrich$n_family,
                          enrich$n_module, lower.tail = FALSE)
    enrich$padj <- p.adjust(enrich$pval, "BH")
    enrich$neg_log10_p <- -log10(enrich$padj)
  }
}

if (is.null(enrich)) {
  cat("[WGCNA] skipped: requires gene family annotation (family_members/*.csv; set ANNOT_DIR)\n")
  writeLines("skipped: requires gene family annotation (family_members/*.csv from gene_family_annotation.R; set ANNOT_DIR)",
             file.path(out_dir, "04_module_family_enrichment.SKIPPED.txt"))
} else {
  write.csv(enrich, file.path(out_dir, "module_family_enrichment.csv"), row.names = FALSE)
  p2 <- ggplot(enrich, aes(x = Module, y = Family, fill = enrichment)) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_gradient2(low = gradient_low, mid = "white", high = gradient_high,
                         midpoint = 0, name = "Enrichment\nScore") +
    labs(title = "Gene Family Enrichment in WGCNA Co-expression Modules",
         subtitle = "log2 observed/expected overlap (hypergeometric; BH-adjusted p in CSV)",
         x = "Module", y = "Gene Family") +
    theme_journal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(out_dir, "04_module_family_enrichment.pdf"), p2, width = 14, height = 9, device = "pdf")
}

# ── Module-trait correlation (real one-hot stage traits) ─────────────────────
use <- which(!is.na(stage_vec))
n_samp <- length(use)
stage_levels <- sort(unique(stage_vec[use]))
traits <- matrix(0, nrow = nrow(expr), ncol = length(stage_levels),
                 dimnames = list(rownames(expr), stage_levels))
traits[cbind(use, match(stage_vec[use], stage_levels))] <- 1

mod_trait_cor <- cor(MEs[use, , drop = FALSE], traits[use, , drop = FALSE], use = "p")
mod_trait_p   <- corPvalueStudent(mod_trait_cor, n_samp)

pdf(file.path(out_dir, "05_module_trait_correlation.pdf"), width = 10, height = 8)
labeledHeatmap(Matrix = mod_trait_cor, xLabels = colnames(traits),
               yLabels = colnames(MEs), ySymbols = colnames(MEs),
               colorLabels = FALSE, colors = colorRampPalette(c(gradient_low, "white", gradient_high))(100),
               textMatrix = round(mod_trait_cor, 2), setStdMargins = FALSE,
               cex.text = 0.7, main = "Module–Developmental Stage Correlations")
dev.off()

cat("[WGCNA] Analysis complete.\n")
