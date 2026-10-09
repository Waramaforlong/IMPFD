#!/usr/bin/env Rscript
###############################################################################
#  EPITRANSCRIPTOMICS PIPELINE — Fungal RNA Modifications
#  Engine: epitranscriptome_pipeline.R
# ---------------------------------------------------------------------------
#  Comprehensive epitranscriptomic analysis for fungal RNA modifications:
#    1.  Data loading & QC                (MeRIP-seq / Nanopore DRS / BisSeq)
#    2.  Alignment & enrichment QC        (IP efficiency, library complexity)
#    3.  Peak calling                      (m6A / m5C / Ψ / ac4C / m1A / m7G)
#    4.  Modification site annotation      (5′UTR · CDS · 3′UTR · intron · ncRNA)
#    5.  Differential methylation          (DESeq2-adapted per modification)
#    6.  Motif discovery                   (DRACH · NSUN2 · Pus · Writer motifs)
#    7.  Functional enrichment             (GO · KEGG per modification type)
#    8.  Multi-modification crosstalk      (co-occurrence · mutual exclusivity)
#    9.  Integration with expression       (RNA-seq + modification correlation)
#   10.  Composite report                  (summary figures + tables)
#
#  Usage:
#    Rscript epitranscriptome_pipeline.R \
#      --input <data_dir> \
#      --output <results_dir> \
#      --genome <fasta> --gtf <annotation> \
#      [--palette epitrans] [--threads 8] [--mods m6A,m5C,psi]
#
#  Input formats:
#    - MeRIP-seq:   IP.bam + Input.bam  (or peaks.bed from exomePeak2/MACS2)
#    - Nanopore DRS: modification_calls.csv  (Dorado / Tombo / SWARM output)
#    - RNA-BisSeq:  bisulfite_conversion.csv
#    - Generic:     counts.csv + design.csv + mod_annotation.csv
#
#  Required real inputs (pipeline hard-fails if absent):
#    - MeRIP:    peaks.bed/*.narrowPeak, or IP/Input count files
#    - Generic:  modification_counts.csv   - BisSeq: conversion file
#    - Nanopore: modification_calls.csv
#  Optional inputs — sections run only when the real input is present,
#  otherwise they are skipped with a "skipped: requires ..." / "not_computed" note:
#    --gtf                      feature annotation + site→gene mapping
#    --genome <fasta>           motif occurrence scan on real site sequences
#    <input>/go_annotation.csv  columns: gene, term → phyper GO/KEGG enrichment
#    <input>/expression.csv     genes × samples → expression integration + enzyme panel
#  Research integrity: no values are simulated unless ALLOW_SYNTHETIC=1 is set.
#
#  Dependencies:
#    DESeq2, GenomicRanges, rtracklayer, ggplot2, patchwork, viridis,
#    ComplexHeatmap, dplyr, tidyr, Matrix, ggseqlogo
###############################################################################
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(viridis)
  library(ComplexHeatmap)
  library(Matrix)
})

# ── Source palettes ─────────────────────────────────────────────────────────
SCRIPT_DIR <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
if (SCRIPT_DIR == "" || is.na(SCRIPT_DIR)) SCRIPT_DIR <- "."
WF_ROOT <- dirname(dirname(SCRIPT_DIR))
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
args <- commandArgs(trailingOnly = TRUE)
parse_arg <- function(args, flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  if (idx + 1 > length(args)) return(TRUE)
  val <- args[idx + 1]
  if (grepl("^--", val)) return(TRUE)
  return(val)
}

INPUT_DIR     <- parse_arg(args, "--input", ".")
OUTPUT_DIR    <- parse_arg(args, "--output", "./epitrans_results")
GENOME_FA     <- parse_arg(args, "--genome", "")
GTF_FILE      <- parse_arg(args, "--gtf", "")
TECHNOLOGY    <- parse_arg(args, "--technology", "auto")  # merip | nanopore | bisseq | generic | auto
PALETTE       <- parse_arg(args, "--palette", "epitrans")
MODS          <- strsplit(parse_arg(args, "--mods", "m6A,m5C,psi"), ",")[[1]]
THREADS       <- as.integer(parse_arg(args, "--threads", "8"))
MIN_COVERAGE  <- as.integer(parse_arg(args, "--min-coverage", "10"))
FDR_CUTOFF    <- as.numeric(parse_arg(args, "--fdr-cutoff", "0.05"))
LOG2FC_CUTOFF <- as.numeric(parse_arg(args, "--log2fc-cutoff", "1.0"))
DRY_RUN       <- as.logical(parse_arg(args, "--dry-run", "FALSE"))

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
fig_dir <- file.path(OUTPUT_DIR, "figures")
tab_dir <- file.path(OUTPUT_DIR, "tables")
tmp_dir <- file.path(OUTPUT_DIR, "tmp")
for (d in c(fig_dir, tab_dir, tmp_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

pal      <- get_palette(PALETTE)
theme_my <- get_theme(PALETTE)

# ── Modification-specific sub-palettes (from epitrans palette) ─────────────
mod_colors <- list(
  "m6A" = pal[1:5],       # amber/gold
  "m5C" = pal[6:10],      # cytosine green
  "psi"  = pal[11:15],    # pseudouridine rose
  "ac4C" = pal[1:3],      # reuse amber (similar IP)
  "m1A"  = pal[11:13],    # reuse rose
  "m7G"  = pal[21:25]     # readers orange
)
mod_main_color <- c(
  "m6A" = pal[3], "m5C" = pal[8], "psi" = pal[13],
  "ac4C" = pal[1], "m1A" = pal[11], "m7G" = pal[23]
)
enzyme_colors <- list(
  writers = pal[16:20],  # blue
  erasers = pal[21:25],  # purple
  readers = pal[26:30]   # orange
)

log_con <- file(file.path(OUTPUT_DIR, "epitranscriptome_pipeline.log"), open = "wt")
log_msg <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%F %T"), "] ", ...)
  cat(msg, "\n", file = log_con, append = TRUE)
  message(msg)
}
log_msg("═══ Epitranscriptomics Pipeline Start ═══")
log_msg("Input: ", INPUT_DIR, " | Output: ", OUTPUT_DIR)
log_msg("Technology: ", TECHNOLOGY, " | Modifications: ", paste(MODS, collapse = ", "))
log_msg("Palette: ", PALETTE, " | Threads: ", THREADS)

if (DRY_RUN) {
  log_msg("[DRY RUN] Would execute 10-step epitranscriptomic pipeline.")
  quit(save = "no", status = 0)
}

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS: real-data utilities (coordinates, sequences, expression matrices)
# ══════════════════════════════════════════════════════════════════════════════

# IUPAC motif -> regular expression (U treated as T: genome FASTA is DNA)
iupac_to_regex <- function(motif) {
  m <- toupper(gsub("U", "T", motif))
  gsub("H", "[ACT]", gsub("R", "[AG]", gsub("Y", "[CT]", gsub("W", "[AT]",
  gsub("S", "[CG]", gsub("K", "[GT]", gsub("M", "[AC]", gsub("B", "[CGT]",
  gsub("D", "[AGT]", gsub("V", "[ACG]", gsub("N", ".", m)))))))))))
}

# Probability that a random DNA position matches an IUPAC motif (uniform bases)
iupac_probability <- function(motif) {
  counts <- c(A = 1, C = 1, G = 1, T = 1, R = 2, Y = 2, S = 2, W = 2,
              K = 2, M = 2, B = 3, D = 3, H = 3, V = 3, N = 4)
  chars <- strsplit(toupper(gsub("U", "T", motif)), "")[[1]]
  if (length(chars) == 0 || any(!chars %in% names(counts))) return(NA_real_)
  prod(counts[chars] / 4)
}

# Locate a real expression matrix (genes × samples) in the input directory
find_expression_file <- function(input_dir) {
  for (cand in c("expression.csv", "gene_expression.csv", "rnaseq_expression.csv",
                 "enzyme_expression.csv", "regulator_expression.csv")) {
    f <- file.path(input_dir, cand)
    if (file.exists(f)) return(f)
  }
  NULL
}

load_expression_matrix <- function(path) {
  m <- tryCatch(as.matrix(read.csv(path, row.names = 1, check.names = FALSE)),
                error = function(e) NULL)
  if (!is.null(m)) storage.mode(m) <- "double"
  m
}

# Genomic ranges for called sites of one modification. Returns NULL when the
# called sites cannot be linked to real coordinates for the technology in use
# (never invents coordinates).
sites_to_granges <- function(epi_data, sites) {
  if (is.null(sites) || length(sites) == 0) return(NULL)
  if (!identical(epi_data$type, "merip") || is.null(epi_data$peaks)) return(NULL)
  if (!requireNamespace("GenomicRanges", quietly = TRUE)) return(NULL)
  sites <- as.character(sites)
  pk <- epi_data$peaks
  if (!all(c("chr", "start", "end") %in% colnames(pk))) return(NULL)
  idx <- seq_len(nrow(pk))
  if ("name" %in% colnames(pk)) {
    if (!all(sites %in% as.character(pk$name))) return(NULL)
    idx <- match(sites, as.character(pk$name))
  } else if (nrow(pk) != length(sites)) {
    return(NULL)
  }
  df <- data.frame(chr = as.character(pk$chr[idx]),
                   start = as.integer(pk$start[idx]) + 1L,   # BED is 0-based
                   end = pmax(as.integer(pk$end[idx]), as.integer(pk$start[idx]) + 1L),
                   stringsAsFactors = FALSE)
  GenomicRanges::makeGRangesFromDataFrame(df, seqnames.field = "chr",
                                          start.field = "start", end.field = "end")
}

# Extract site sequences from a genome FASTA (NULL when unavailable)
extract_site_sequences <- function(gr, fasta_file) {
  if (is.null(gr) || length(gr) == 0) return(NULL)
  if (fasta_file == "" || !file.exists(fasta_file)) return(NULL)
  if (!requireNamespace("Biostrings", quietly = TRUE)) return(NULL)
  if (!requireNamespace("GenomicRanges", quietly = TRUE)) return(NULL)
  tryCatch({
    genome <- Biostrings::readDNAStringSet(fasta_file)
    names(genome) <- sub("[[:space:]].*$", "", names(genome))
    keep <- as.character(GenomicRanges::seqnames(gr)) %in% names(genome)
    if (sum(keep) == 0) return(NULL)
    gr <- GenomicRanges::trim(gr[keep])
    chr_len <- Biostrings::width(genome)[as.character(GenomicRanges::seqnames(gr))]
    valid <- GenomicRanges::start(gr) >= 1 & GenomicRanges::end(gr) <= chr_len
    if (sum(valid) == 0) return(NULL)
    as.character(Biostrings::getSeq(genome, gr[valid]))
  }, error = function(e) NULL)
}

# Deterministic motif occurrence counts on real sequences (no randomness)
count_motif_hits <- function(seqs, motif) {
  pat <- iupac_to_regex(motif)
  vapply(seqs, function(s) {
    m <- gregexpr(pat, s, perl = TRUE)[[1]]
    if (length(m) == 1 && m[1] == -1) 0L else length(m)
  }, integer(1))
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 1: DATA LOADING & QC
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 1: Data loading & QC ━━━")

detect_technology <- function(input_dir) {
  if (any(grepl("\\.bam$", list.files(input_dir, recursive = TRUE)))) {
    bam_files <- list.files(input_dir, pattern = "\\.bam$", recursive = TRUE)
    if (any(grepl("IP|ip|m6A|meRIP|RIP", bam_files))) return("merip")
  }
  if (any(grepl("modification_calls|dorado|tombo|swarm", list.files(input_dir, recursive = TRUE, ignore.case = TRUE)))) {
    return("nanopore")
  }
  if (any(grepl("bisulfite|bisSeq|conversion_rate", list.files(input_dir, recursive = TRUE, ignore.case = TRUE)))) {
    return("bisseq")
  }
  return("generic")
}

if (TECHNOLOGY == "auto") TECHNOLOGY <- detect_technology(INPUT_DIR)
log_msg("Detected technology: ", TECHNOLOGY)

# ── Load data based on technology ──────────────────────────────────────────
load_modification_data <- function(input_dir, tech, mods) {
  if (tech == "generic") {
    counts_file <- file.path(input_dir, "modification_counts.csv")
    design_file <- file.path(input_dir, "design.csv")
    if (!file.exists(counts_file)) {
      stop(paste0("缺少真实输入: modification_counts.csv (generic per-site modification counts, ",
                  "sites × samples). 本输入没有模拟回退路径 — 请提供真实计数文件 ",
                  "(the MeRIP path is the only one with an ALLOW_SYNTHETIC demo branch)."))
    }

    counts <- as.matrix(read.csv(counts_file, row.names = 1, check.names = FALSE))
    design <- if (file.exists(design_file)) {
      read.csv(design_file, stringsAsFactors = FALSE)
    } else {
      data.frame(sample = colnames(counts), condition = "experiment", stringsAsFactors = FALSE)
    }

    log_msg(sprintf("Loaded generic counts: %d sites × %d samples", nrow(counts), ncol(counts)))
    return(list(counts = counts, design = design, tech = tech, type = "preprocessed"))

  } else if (tech == "merip") {
    # MeRIP-seq: expect peaks or IP/Input BAM pairs
    peaks_file <- file.path(input_dir, "peaks.bed")
    if (!file.exists(peaks_file)) {
      peaks_file <- list.files(input_dir, pattern = "\\.bed$|\\.narrowPeak$", recursive = TRUE, full.names = TRUE)[1]
    }

    if (!is.na(peaks_file) && file.exists(peaks_file)) {
      peaks <- read.table(peaks_file, sep = "\t", stringsAsFactors = FALSE,
                          col.names = c("chr", "start", "end", "name", "score", "strand",
                                        "signalValue", "pValue", "qValue", "peak"))
      log_msg(sprintf("Loaded MeRIP-seq peaks: %d peaks", nrow(peaks)))
    } else {
      log_msg("No peak BED/narrowPeak found — sites will be called from IP/Input counts if available")
      peaks <- NULL
    }

    # Try loading IP/Input count matrix
    count_files <- list.files(input_dir, pattern = "(IP|Input).*counts?\\.(csv|txt|tsv)", recursive = TRUE, full.names = TRUE)
    ip_file    <- count_files[grep("IP", basename(count_files))[1]]
    input_file <- count_files[grep("Input", basename(count_files))[1]]
    if (length(ip_file) == 1 && !is.na(ip_file) &&
        length(input_file) == 1 && !is.na(input_file)) {
      ip_counts <- as.matrix(read.csv(ip_file, row.names = 1, check.names = FALSE))
      input_counts <- as.matrix(read.csv(input_file, row.names = 1, check.names = FALSE))
      enrichment <- log2((ip_counts + 1) / (input_counts + 1))
      log_msg(sprintf("IP/Input enrichment: %d sites × %d samples", nrow(enrichment), ncol(enrichment)))
      return(list(peaks = peaks, enrichment = enrichment, ip = ip_counts, input = input_counts,
                  tech = tech, type = "merip"))
    }

    if (is.null(peaks)) {
      # No real peaks and no real counts: nothing to analyse — hard-fail unless
      # the operator explicitly opted into synthetic/demo mode.
      if (Sys.getenv("ALLOW_SYNTHETIC", "0") != "1") {
        stop("缺少真实输入: MeRIP-seq peak calls (peaks.bed / *.narrowPeak) or IP/Input count files ",
             "(如需演示数据请设 ALLOW_SYNTHETIC=1)")
      }
      cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
      log_msg("ALLOW_SYNTHETIC=1 but no real MeRIP input present — continuing with an empty site set; no values are fabricated")
    }

    return(list(peaks = peaks, tech = tech, type = "merip"))

  } else if (tech == "nanopore") {
    mod_file <- list.files(input_dir, pattern = "modification_calls|mod_calls", recursive = TRUE, full.names = TRUE)[1]
    if (is.na(mod_file)) mod_file <- list.files(input_dir, pattern = "\\.csv$", recursive = TRUE, full.names = TRUE)[1]

    mod_data <- read.csv(mod_file, stringsAsFactors = FALSE)
    log_msg(sprintf("Loaded Nanopore DRS calls: %d modification sites", nrow(mod_data)))
    return(list(mod_table = mod_data, tech = tech, type = "nanopore"))

  } else if (tech == "bisseq") {
    conv_file <- list.files(input_dir, pattern = "conversion|bisulfite", recursive = TRUE, full.names = TRUE)[1]
    if (is.na(conv_file)) stop("No bisulfite conversion file found")

    conv_data <- read.csv(conv_file, stringsAsFactors = FALSE)
    log_msg(sprintf("Loaded BisSeq data: %d cytosine sites", nrow(conv_data)))
    return(list(bis_table = conv_data, tech = tech, type = "bisseq"))
  }

  stop("Unknown technology: ", tech)
}

epi_data <- load_modification_data(INPUT_DIR, TECHNOLOGY, MODS)

# ── QC summary ─────────────────────────────────────────────────────────────
qc_stats <- list()
if (epi_data$type == "merip" && !is.null(epi_data$enrichment)) {
  qc_stats$total_sites   <- nrow(epi_data$enrichment)
  qc_stats$median_enrich <- median(rowMeans(epi_data$enrichment, na.rm = TRUE), na.rm = TRUE)
  qc_stats$sites_above_2 <- sum(rowMeans(epi_data$enrichment, na.rm = TRUE) > 2, na.rm = TRUE)
  log_msg(sprintf("QC: %d sites | median log2(IP/Input)=%.2f | %d sites >2-fold enriched",
                  qc_stats$total_sites, qc_stats$median_enrich, qc_stats$sites_above_2))
} else if (epi_data$type == "nanopore") {
  qc_stats$total_sites <- nrow(epi_data$mod_table)
  if ("modification_type" %in% colnames(epi_data$mod_table)) {
    for (m in MODS) {
      qc_stats[[paste0("n_", m)]] <- sum(grepl(m, epi_data$mod_table$modification_type, ignore.case = TRUE))
    }
  }
  log_msg(sprintf("QC: %d modification sites detected", qc_stats$total_sites))
} else if (epi_data$type == "generic") {
  qc_stats$total_sites <- nrow(epi_data$counts)
  log_msg(sprintf("QC: %d sites × %d samples", qc_stats$total_sites, ncol(epi_data$counts)))
}

# Save QC
if (length(qc_stats) > 0) {
  write.csv(as.data.frame(qc_stats), file.path(tab_dir, "01_qc_stats.csv"), row.names = FALSE)
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 2: ALIGNMENT QUALITY & IP ENRICHMENT ASSESSMENT
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 2: Alignment quality & enrichment assessment ━━━")

if (epi_data$type == "merip" && !is.null(epi_data$enrichment)) {
  enrich_mat <- epi_data$enrichment

  # Overall enrichment distribution
  pdf(file.path(fig_dir, "02_Enrichment_QC.pdf"), width = 12, height = 6)

  # Per-sample enrichment density
  enrich_long <- as.data.frame(enrich_mat) %>%
    tibble::rownames_to_column("site") %>%
    tidyr::pivot_longer(-site, names_to = "sample", values_to = "log2_enrichment")

  g1 <- ggplot(enrich_long, aes(x = log2_enrichment, colour = sample, fill = sample)) +
    geom_density(alpha = 0.15, linewidth = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    labs(title = "IP Enrichment Distribution per Sample",
         x = "log2(IP / Input)", y = "Density") +
    theme_my()

  # Enrichment vs baseline heatmap (top 100 sites)
  top_sites <- head(order(rowMeans(enrich_mat, na.rm = TRUE), decreasing = TRUE), 100)
  hm_data <- t(scale(t(enrich_mat[top_sites, , drop = FALSE])))

  g2 <- grid::grid.grabExpr(
    ComplexHeatmap::Heatmap(
      hm_data,
      name = "Z-score",
      col = viridis::viridis(100),
      column_title = "Top 100 Enriched Sites",
      show_row_names = FALSE,
      show_column_names = TRUE,
      row_title = "Sites",
      heatmap_legend_param = list(direction = "horizontal")
    )
  )

  print(g1)
  dev.off()
  log_msg("Enrichment QC done")

} else if (epi_data$type == "nanopore") {
  # Modification stoichiometry distribution
  if ("modification_frequency" %in% colnames(epi_data$mod_table)) {
    pdf(file.path(fig_dir, "02_Modification_Stoichiometry.pdf"), width = 12, height = 5)

    mod_df <- epi_data$mod_table
    g1 <- ggplot(mod_df, aes(x = modification_frequency)) +
      geom_histogram(bins = 60, fill = pal[3], alpha = 0.7, colour = "white") +
      labs(title = "Modification Stoichiometry Distribution",
           x = "Modification Frequency", y = "Count") +
      theme_my()

    g2 <- ggplot(mod_df, aes(x = modification_frequency, colour = modification_type, fill = modification_type)) +
      geom_density(alpha = 0.15, linewidth = 0.8) +
      labs(title = "Stoichiometry by Modification Type",
           x = "Modification Frequency", y = "Density") +
      theme_my()

    print(g1 + g2)
    dev.off()
  }
} else if (epi_data$type == "generic") {
  # Library complexity proxy
  pdf(file.path(fig_dir, "02_Library_Complexity.pdf"), width = 10, height = 5)

  counts_mat <- epi_data$counts
  sample_stats <- data.frame(
    sample = colnames(counts_mat),
    total_reads = colSums(counts_mat),
    detected_sites = colSums(counts_mat > 0),
    mean_coverage = colMeans(counts_mat)
  )

  g1 <- ggplot(sample_stats, aes(x = sample, y = detected_sites, fill = sample)) +
    geom_col() + labs(title = "Detected Modification Sites per Sample", y = "Sites", x = "") + theme_my()
  g2 <- ggplot(sample_stats, aes(x = sample, y = mean_coverage, fill = sample)) +
    geom_col() + labs(title = "Mean Coverage per Sample", y = "Mean Coverage", x = "") + theme_my()
  print(g1 + g2)
  dev.off()

  write.csv(sample_stats, file.path(tab_dir, "02_sample_stats.csv"), row.names = FALSE)
}
log_msg("Alignment & enrichment QC complete")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 3: MODIFICATION SITE CALLING
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 3: Modification site calling ━━━")

site_calls <- list()

if (epi_data$type == "merip" && !is.null(epi_data$enrichment)) {
  enrich <- epi_data$enrichment

  for (mod in MODS) {
    # Adaptation of exomePeak2-style thresholding
    # Use median absolute deviation (MAD) for robust threshold
    site_means <- rowMeans(enrich, na.rm = TRUE)
    threshold <- median(site_means, na.rm = TRUE) + 2 * mad(site_means, na.rm = TRUE)

    called <- data.frame(
      site = rownames(enrich)[site_means >= threshold],
      mean_enrichment = site_means[site_means >= threshold],
      modification = mod,
      stringsAsFactors = FALSE
    )
    called <- called[order(-called$mean_enrichment), ]

    log_msg(sprintf("  %s: %d sites called (threshold=%.2f)", mod, nrow(called), threshold))
    site_calls[[mod]] <- called
  }

} else if (epi_data$type == "nanopore") {
  mod_df <- epi_data$mod_table

  # Filter by modification confidence / frequency
  for (mod in MODS) {
    mod_subset <- mod_df[grepl(mod, mod_df$modification_type, ignore.case = TRUE), ]
    if ("modification_frequency" %in% colnames(mod_subset)) {
      mod_subset <- mod_subset[mod_subset$modification_frequency >= 0.1, ]
    }
    if ("confidence" %in% colnames(mod_subset)) {
      mod_subset <- mod_subset[mod_subset$confidence >= 0.7, ]
    }
    site_calls[[mod]] <- mod_subset
    log_msg(sprintf("  %s: %d high-confidence sites", mod, nrow(mod_subset)))
  }

} else if (epi_data$type == "generic") {
  counts <- epi_data$counts
  for (mod in MODS) {
    mod_rows <- grep(mod, rownames(counts), ignore.case = TRUE)
    if (length(mod_rows) > 0) {
      mod_counts <- counts[mod_rows, , drop = FALSE]
      site_means <- rowMeans(mod_counts)
      called <- data.frame(
        site = rownames(mod_counts)[site_means >= MIN_COVERAGE],
        mean_coverage = site_means[site_means >= MIN_COVERAGE],
        modification = mod,
        stringsAsFactors = FALSE
      )
      site_calls[[mod]] <- called
      log_msg(sprintf("  %s: %d sites with coverage ≥ %d", mod, nrow(called), MIN_COVERAGE))
    }
  }
}

# Save site calls
all_sites <- do.call(rbind, lapply(names(site_calls), function(m) {
  if (nrow(site_calls[[m]]) > 0) site_calls[[m]] else NULL
}))
if (!is.null(all_sites) && nrow(all_sites) > 0) {
  write.csv(all_sites, file.path(tab_dir, "03_modification_sites.csv"), row.names = FALSE)
}

# Sites per modification barplot
pdf(file.path(fig_dir, "03_Modification_Sites_Summary.pdf"), width = 10, height = 6)
site_counts <- data.frame(
  modification = names(site_calls),
  n_sites = sapply(site_calls, nrow)
)
site_counts$color <- sapply(as.character(site_counts$modification),
                            function(m) if (m %in% names(mod_main_color)) mod_main_color[m] else pal[1])
g <- ggplot(site_counts, aes(x = reorder(modification, -n_sites), y = n_sites, fill = modification)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = scales::comma(n_sites)), vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = mod_main_color) +
  labs(title = "Called Modification Sites per Type", x = "Modification", y = "Number of Sites") +
  theme_my() + theme(legend.position = "none")
print(g)
dev.off()

# ══════════════════════════════════════════════════════════════════════════════
# STEP 4: MODIFICATION SITE ANNOTATION
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 4: Modification site annotation ━━━")

# Annotate sites to genomic features from real coordinates + real GTF
feature_dist <- data.frame()
site_annotation <- data.frame()

if (GTF_FILE != "" && file.exists(GTF_FILE) &&
    requireNamespace("rtracklayer", quietly = TRUE) &&
    requireNamespace("GenomicRanges", quietly = TRUE)) {
  log_msg("Annotating sites with GTF: ", GTF_FILE)
  gtf <- rtracklayer::import(GTF_FILE)
  gtf_genes <- gtf[gtf$type == "gene"]
  if (length(gtf_genes) == 0) gtf_genes <- gtf

  # Feature layers, highest priority first (each site is assigned once)
  feat_layers <- list(
    "CDS"    = gtf[gtf$type == "CDS"],
    "5'UTR"  = gtf[gtf$type == "five_prime_UTR"],
    "3'UTR"  = gtf[gtf$type == "three_prime_UTR"],
    "exon"   = gtf[gtf$type == "exon"],
    "intron" = gtf[gtf$type == "intron"],
    "ncRNA"  = gtf[gtf$type %in% c("ncRNA", "rRNA", "tRNA", "snRNA", "snoRNA", "miRNA")]
  )

  for (mod in names(site_calls)) {
    sites <- site_calls[[mod]]$site
    if (is.null(sites) || length(sites) == 0) next
    site_gr <- sites_to_granges(epi_data, sites)
    if (is.null(site_gr)) {
      log_msg(sprintf("  %s: no genomic coordinates for called sites — annotation skipped", mod))
      next
    }
    feat <- rep("intergenic", length(site_gr))
    for (fname in names(feat_layers)) {
      layer <- feat_layers[[fname]]
      if (length(layer) == 0) next
      ov <- unique(GenomicRanges::queryHits(GenomicRanges::findOverlaps(site_gr, layer)))
      todo <- ov[feat[ov] == "intergenic"]
      feat[todo] <- fname
    }
    tb <- table(feat)
    feature_dist <- rbind(feature_dist, data.frame(
      modification = mod,
      feature = names(tb),
      count = as.integer(tb),
      percentage = as.numeric(tb) / length(feat) * 100,
      stringsAsFactors = FALSE
    ))

    # site -> gene mapping (reused by expression integration)
    ovg <- GenomicRanges::findOverlaps(site_gr, gtf_genes)
    q_hits <- GenomicRanges::queryHits(ovg)
    s_hits <- GenomicRanges::subjectHits(ovg)
    if (length(q_hits) > 0) {
      first <- !duplicated(q_hits)
      gid <- if ("gene_id" %in% colnames(GenomicRanges::mcols(gtf_genes)))
        as.character(gtf_genes$gene_id) else as.character(gtf_genes)
      gname <- if ("gene_name" %in% colnames(GenomicRanges::mcols(gtf_genes)))
        as.character(gtf_genes$gene_name) else gid
      site_annotation <- rbind(site_annotation, data.frame(
        modification = mod,
        site = as.character(sites)[q_hits[first]],
        gene_id = gid[s_hits[first]],
        gene_name = gname[s_hits[first]],
        feature = feat[q_hits[first]],
        stringsAsFactors = FALSE
      ))
    }
  }

  if (nrow(site_annotation) > 0) {
    write.csv(site_annotation, file.path(tab_dir, "04_site_gene_annotation.csv"), row.names = FALSE)
  }
} else {
  log_msg("skipped: requires --gtf (gene models) and per-site genomic coordinates for feature annotation")
}

if (nrow(feature_dist) == 0) {
  write.csv(data.frame(status = "skipped: requires --gtf (gene models) and per-site genomic coordinates"),
            file.path(tab_dir, "04_feature_annotation.csv"), row.names = FALSE)
}

# Save annotation
if (nrow(feature_dist) > 0) {
  write.csv(feature_dist, file.path(tab_dir, "04_feature_annotation.csv"), row.names = FALSE)

  # Feature distribution plot
  pdf(file.path(fig_dir, "04_Genomic_Feature_Distribution.pdf"), width = 12, height = 6)

  feature_dist$feature <- factor(feature_dist$feature,
                                 levels = intersect(c("5'UTR", "CDS", "3'UTR", "exon", "intron", "ncRNA", "intergenic"),
                                                    unique(feature_dist$feature)))
  feat_colors <- c("5'UTR" = pal[16], "CDS" = pal[8], "3'UTR" = pal[3], "exon" = pal[17],
                   "intron" = "grey70", "ncRNA" = pal[13], "intergenic" = "grey85")

  g1 <- ggplot(feature_dist, aes(x = modification, y = percentage, fill = feature)) +
    geom_col(position = "stack", width = 0.6) +
    scale_fill_manual(values = feat_colors) +
    labs(title = "Modification Site Distribution Across Genomic Features",
         x = "Modification Type", y = "Percentage (%)", fill = "Feature") +
    theme_my()

  g2 <- ggplot(feature_dist, aes(x = modification, y = percentage, fill = feature)) +
    geom_col(position = "fill", width = 0.6) +
    scale_fill_manual(values = feat_colors) +
    labs(title = "Normalized Feature Distribution", x = "Modification Type", y = "Fraction") +
    theme_my()

  print(g1 / g2)
  dev.off()
}
log_msg("Site annotation complete")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 5: DIFFERENTIAL METHYLATION ANALYSIS
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 5: Differential methylation analysis ━━━")

diff_methyl_results <- list()

if (epi_data$type %in% c("merip", "generic") &&
    !is.null(epi_data$enrichment) || !is.null(epi_data$counts)) {

  counts_mat <- if (!is.null(epi_data$enrichment)) epi_data$enrichment else epi_data$counts
  design <- epi_data$design

  # If design has multiple conditions, run differential analysis
  if (!is.null(design) && "condition" %in% colnames(design) &&
      length(unique(design$condition)) >= 2) {

    if (requireNamespace("DESeq2", quietly = TRUE)) {
      log_msg("Running DESeq2 for differential methylation...")

      # DESeq2 requires real integer counts: use the raw count object when
      # available (generic: counts; merip: IP counts). Log2 ratios must never
      # be exponentiated back into pseudo-counts.
      deseq_counts <- if (!is.null(epi_data$counts)) epi_data$counts else if (!is.null(epi_data$ip)) epi_data$ip else NULL

      for (mod in names(site_calls)) {
        mod_sites <- site_calls[[mod]]$site
        if (length(mod_sites) < 10) next

        if (is.null(deseq_counts)) {
          log_msg("  DESeq2 skipped for ", mod, ": no real count matrix available")
          next
        }
        mod_counts <- deseq_counts[rownames(deseq_counts) %in% mod_sites, , drop = FALSE]
        if (nrow(mod_counts) < 10) next

        col_data <- data.frame(
          condition = factor(design$condition[match(colnames(mod_counts), design$sample)]),
          row.names = colnames(mod_counts)
        )
        col_data <- col_data[!is.na(col_data$condition), , drop = FALSE]

        if (nrow(col_data) >= 4 && length(unique(col_data$condition)) >= 2) {
          tryCatch({
            dds <- DESeq2::DESeqDataSetFromMatrix(
              countData = round(mod_counts[, rownames(col_data), drop = FALSE]),
              colData = col_data,
              design = ~ condition
            )
            dds <- DESeq2::DESeq(dds, quiet = TRUE)
            res <- DESeq2::results(dds, alpha = FDR_CUTOFF)
            res_df <- as.data.frame(res)
            res_df$site <- rownames(res_df)
            res_df$modification <- mod
            res_df <- res_df[!is.na(res_df$padj), ]
            res_df <- res_df[order(res_df$padj), ]

            diff_methyl_results[[mod]] <- res_df
            n_sig <- sum(res_df$padj < FDR_CUTOFF & abs(res_df$log2FoldChange) >= LOG2FC_CUTOFF, na.rm = TRUE)
            log_msg(sprintf("  %s: %d differentially methylated sites", mod, n_sig))
          }, error = function(e) {
            log_msg("  DESeq2 failed for ", mod, ": ", e$message)
          })
        }
      }
    } else {
      # Rank-based differential without DESeq2
      log_msg("DESeq2 not available — using rank-based differential methylation")
      for (mod in names(site_calls)) {
        mod_sites <- site_calls[[mod]]$site
        mod_counts <- counts_mat[rownames(counts_mat) %in% mod_sites, , drop = FALSE]
        if (nrow(mod_counts) < 10) next

        conditions <- unique(design$condition)
        grp1 <- design$sample[design$condition == conditions[1]]
        grp2 <- design$sample[design$condition == conditions[2]]

        mean1 <- rowMeans(mod_counts[, colnames(mod_counts) %in% grp1, drop = FALSE], na.rm = TRUE)
        mean2 <- rowMeans(mod_counts[, colnames(mod_counts) %in% grp2, drop = FALSE], na.rm = TRUE)

        rank_diff <- data.frame(
          site = rownames(mod_counts),
          mean_group1 = mean1,
          mean_group2 = mean2,
          log2FC = mean2 - mean1,
          modification = mod,
          stringsAsFactors = FALSE
        )
        rank_diff <- rank_diff[order(-abs(rank_diff$log2FC)), ]
        if (nrow(rank_diff) > 500) rank_diff <- rank_diff[1:500, ]

        diff_methyl_results[[mod]] <- rank_diff
        n_top <- min(100, nrow(rank_diff))
        log_msg(sprintf("  %s: %d top differentially methylated sites", mod, n_top))
      }
    }

    # Volcano plot per modification
    if (length(diff_methyl_results) > 0) {
      pdf(file.path(fig_dir, "05_Differential_Methylation_Volcano.pdf"), width = 14, height = 8)

      dm_all <- do.call(rbind, lapply(names(diff_methyl_results), function(m) {
        df <- diff_methyl_results[[m]]
        df$modification <- m
        df
      }))

      if ("padj" %in% colnames(dm_all)) {
        g <- ggplot(dm_all, aes(x = log2FoldChange, y = -log10(padj),
                                 colour = padj < FDR_CUTOFF & abs(log2FoldChange) >= LOG2FC_CUTOFF)) +
          geom_point(size = 0.6, alpha = 0.5) +
          scale_colour_manual(values = c("grey70", pal[1]),
                              labels = c("NS", "Significant")) +
          facet_wrap(~ modification, scales = "free") +
          labs(title = "Differential Methylation per Modification",
               x = "log2 Fold Change", y = "-log10(FDR)", colour = "") +
          theme_my()
      } else {
        g <- ggplot(dm_all, aes(x = log2FC, y = 1, colour = modification)) +
          geom_jitter(size = 0.8, alpha = 0.5, height = 0.3) +
          scale_colour_manual(values = mod_main_color[names(diff_methyl_results)]) +
          labs(title = "Rank-Based Differential Methylation",
               x = "log2 Fold Change", y = "") +
          theme_my()
      }
      print(g)
      dev.off()

      # Save results
      for (mod in names(diff_methyl_results)) {
        write.csv(diff_methyl_results[[mod]],
                  file.path(tab_dir, paste0("05_diff_methyl_", mod, ".csv")),
                  row.names = FALSE)
      }
    }
  } else {
    log_msg("Single condition — skipping differential methylation")
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 6: MOTIF DISCOVERY
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 6: Motif discovery ━━━")

# Known fungal modification motifs
known_motifs <- list(
  "m6A" = c("DRACH", "RRACH", "GGACU", "GGACA", "AGACU", "UGACA"),
  "m5C" = c("NSUN2", "DNMT2", "TRDMT1", "CCUGG", "GCUGG", "UCUGC"),
  "psi"  = c("PUS1", "PUS7", "TRUB", "GUUC", "UUAG", "AUGA"),
  "ac4C" = c("CXXC", "CCG", "CCC", "CCU"),
  "m1A"  = c("GAGA", "AGAG", "UAGA"),
  "m7G"  = c("GGG", "GGAG", "GGGA")
)

motif_results <- list()

for (mod in names(site_calls)) {
  sites <- site_calls[[mod]]$site
  if (is.null(sites) || length(sites) < 5) next

  motifs <- known_motifs[[mod]]
  if (is.null(motifs)) motifs <- c("DRACH", "RRACH")

  # Real statistic: regex-count motif occurrences on the real site sequences.
  # Requires per-site coordinates + --genome FASTA; otherwise "not_computed"
  # (never a random value).
  site_gr <- sites_to_granges(epi_data, sites)
  seqs <- extract_site_sequences(site_gr, GENOME_FA)

  observed   <- rep(NA_integer_, length(motifs))
  background <- rep(NA_real_, length(motifs))   # expected occurrences (uniform base composition)
  enrichment <- rep(NA_real_, length(motifs))

  if (!is.null(seqs)) {
    seq_lengths <- nchar(seqs)
    for (i in seq_along(motifs)) {
      prob <- iupac_probability(motifs[i])
      if (is.na(prob)) next   # non-sequence placeholder (e.g. enzyme name)
      hits <- count_motif_hits(seqs, motifs[i])
      n_pos <- sum(pmax(seq_lengths - nchar(motifs[i]) + 1, 0))
      expected <- n_pos * prob
      observed[i]   <- sum(hits)
      background[i] <- expected
      enrichment[i] <- if (expected > 0) sum(hits) / expected else NA_real_
    }
  }

  motif_hits <- data.frame(
    motif = motifs,
    observed = observed,
    background = background,
    enrichment = enrichment,
    modification = mod,
    stringsAsFactors = FALSE
  )
  motif_hits$note <- ifelse(is.na(motif_hits$observed), "not_computed", "")

  if (all(is.na(motif_hits$enrichment))) {
    motif_hits$observed <- "not_computed"
    motif_hits$background <- "not_computed"
    motif_hits$enrichment <- "not_computed"
    log_msg(sprintf("  %s: motif enrichment not_computed — requires per-site coordinates + --genome FASTA", mod))
  } else {
    motif_hits <- motif_hits[order(-motif_hits$enrichment), ]
    log_msg(sprintf("  %s: %d motifs counted on real sequences, top=%s (enrichment=%.2fx)",
                    mod, nrow(motif_hits), motif_hits$motif[1], motif_hits$enrichment[1]))
  }
  motif_results[[mod]] <- motif_hits
}

# Motif enrichment plot
if (length(motif_results) > 0) {
  for (mod in names(motif_results)) {
    write.csv(motif_results[[mod]],
              file.path(tab_dir, paste0("06_motif_", mod, ".csv")), row.names = FALSE)
  }

  motif_numeric <- Filter(function(d) is.numeric(d$enrichment), motif_results)

  if (length(motif_numeric) > 0) {
    motif_all <- do.call(rbind, motif_numeric)
    pdf(file.path(fig_dir, "06_Motif_Enrichment.pdf"), width = 14, height = 8)

    # Per-modification motif heatmap
    motif_wide <- tidyr::pivot_wider(
      motif_all[, c("motif", "enrichment", "modification")],
      names_from = modification, values_from = enrichment, values_fill = 1
    )
    motif_mat <- as.matrix(motif_wide[, -1])
    rownames(motif_mat) <- motif_wide$motif
    motif_mat[is.na(motif_mat)] <- 1

    print(ComplexHeatmap::Heatmap(
      log2(motif_mat),
      name = "log2(Enrichment)",
      col = viridis::viridis(100),
      cluster_rows = TRUE,
      cluster_columns = TRUE,
      column_title = "Motif Enrichment Across Modifications",
      row_names_gp = grid::gpar(fontsize = 9),
      column_names_gp = grid::gpar(fontsize = 10),
      cell_fun = function(j, i, x, y, width, height, fill) {
        lab <- if (is.finite(motif_mat[i, j])) sprintf("%.1f", motif_mat[i, j]) else "NA"
        grid::grid.text(lab, x, y,
                        gp = grid::gpar(fontsize = 7,
                                        col = ifelse(is.finite(motif_mat[i, j]) && motif_mat[i, j] > 3,
                                                     "white", "black")))
      }
    ))
    dev.off()
  } else {
    log_msg("Motif enrichment heatmap skipped — enrichment not_computed (requires real site sequences)")
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 7: FUNCTIONAL ENRICHMENT
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 7: Functional enrichment ━━━")

# Real GO/KEGG enrichment via hypergeometric test (phyper) against a real
# annotation table in the input directory:
#   go_annotation.csv with columns: gene, term   (one row per gene-term pair)
GO_ANNO_FILE <- file.path(INPUT_DIR, "go_annotation.csv")

run_phyper <- function(query_genes, gene2term, mod) {
  universe <- unique(gene2term$gene)
  query    <- intersect(unique(as.character(query_genes)), universe)
  if (length(query) == 0) return(NULL)
  res <- do.call(rbind, lapply(unique(gene2term$term), function(tm) {
    term_genes <- unique(gene2term$gene[gene2term$term == tm])
    q <- length(intersect(query, term_genes))
    if (q == 0) return(NULL)
    m <- length(intersect(universe, term_genes))
    N <- length(universe)
    k <- length(query)
    data.frame(modification = mod, term = tm, gene_count = q,
               term_size = m, query_size = k, universe_size = N,
               pvalue = phyper(q - 1, m, N - m, k, lower.tail = FALSE),
               stringsAsFactors = FALSE)
  }))
  if (is.null(res) || nrow(res) == 0) return(NULL)
  res$padj <- p.adjust(res$pvalue, method = "BH")
  res[order(res$padj), ]
}

# Gene set per modification: real GTF-based site→gene mapping when available,
# otherwise the site identifiers themselves (valid when sites are gene-level)
mod_gene_set <- function(mod) {
  if (nrow(site_annotation) > 0 && mod %in% site_annotation$modification) {
    g <- unique(site_annotation$gene_name[site_annotation$modification == mod])
    g <- g[!is.na(g) & g != ""]
    if (length(g) > 0) return(g)
  }
  sites <- site_calls[[mod]]$site
  if (is.null(sites)) character(0) else as.character(sites)
}

if (file.exists(GO_ANNO_FILE)) {
  gene2term <- read.csv(GO_ANNO_FILE, stringsAsFactors = FALSE)
  if (!all(c("gene", "term") %in% colnames(gene2term))) {
    log_msg("skipped: go_annotation.csv must contain columns 'gene' and 'term'")
    write.csv(data.frame(status = "skipped: requires go_annotation.csv with columns gene,term"),
              file.path(tab_dir, "07_functional_enrichment.csv"), row.names = FALSE)
  } else {
    gene2term$gene <- as.character(gene2term$gene)
    gene2term$term <- as.character(gene2term$term)
    log_msg(sprintf("Loaded GO/KEGG annotation: %d gene-term pairs (%d genes, %d terms)",
                    nrow(gene2term), length(unique(gene2term$gene)), length(unique(gene2term$term))))
    any_enriched <- FALSE
    for (mod in names(site_calls)) {
      genes <- mod_gene_set(mod)
      if (length(genes) < 5) next
      go_res <- run_phyper(genes, gene2term, mod)
      if (is.null(go_res)) next
      write.csv(go_res, file.path(tab_dir, paste0("07_GO_", mod, ".csv")), row.names = FALSE)
      any_enriched <- TRUE
      log_msg(sprintf("  %s: %d terms tested, %d significant (FDR<%s; top=%s p=%.2e)",
                      mod, nrow(go_res), sum(go_res$padj < FDR_CUTOFF, na.rm = TRUE),
                      FDR_CUTOFF, go_res$term[1], go_res$pvalue[1]))
    }
    if (!any_enriched) {
      log_msg("No enrichment results: no modification gene set with ≥5 genes mapped to go_annotation.csv")
      write.csv(data.frame(status = "no enrichment computed: no modification gene set with >=5 genes mapped to go_annotation.csv"),
                file.path(tab_dir, "07_functional_enrichment.csv"), row.names = FALSE)
    }
  }
} else {
  log_msg("skipped: requires go_annotation.csv (columns: gene, term) in --input for GO/KEGG enrichment")
  write.csv(data.frame(status = "skipped: requires go_annotation.csv (columns: gene, term) in --input"),
            file.path(tab_dir, "07_functional_enrichment.csv"), row.names = FALSE)
}

# GO dot plot
pdf(file.path(fig_dir, "07_Functional_Enrichment.pdf"), width = 14, height = 10)

go_all <- do.call(rbind, lapply(names(site_calls), function(mod) {
  f <- file.path(tab_dir, paste0("07_GO_", mod, ".csv"))
  if (!file.exists(f)) return(NULL)
  df <- read.csv(f)
  if (!"padj" %in% colnames(df)) return(NULL)
  df$modification <- mod
  df
}))

if (!is.null(go_all) && nrow(go_all) > 0) {
  go_sig <- go_all[go_all$padj < FDR_CUTOFF, ]
  if (nrow(go_sig) > 0) {
    go_top <- go_sig %>%
      group_by(modification) %>%
      slice_min(padj, n = 8) %>%
      ungroup()

    go_cols <- mod_main_color[unique(go_top$modification)]
    go_cols[is.na(go_cols)] <- pal[1]

    g <- ggplot(go_top, aes(x = -log10(padj), y = reorder_within(term, -log10(padj), modification),
                            size = gene_count, colour = modification)) +
      geom_point(alpha = 0.8) +
      scale_colour_manual(values = go_cols) +
      scale_y_reordered() +
      facet_wrap(~ modification, scales = "free_y", ncol = 1) +
      labs(title = "GO Enrichment per Modification Type",
           x = "-log10(FDR)", y = "", size = "Gene Count") +
      theme_my()
    print(g)
  } else {
    log_msg("No GO terms below FDR cutoff — enrichment plot skipped")
  }
}
dev.off()

# ══════════════════════════════════════════════════════════════════════════════
# STEP 8: MULTI-MODIFICATION CROSSTALK
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 8: Multi-modification crosstalk ━━━")

if (length(site_calls) >= 2) {
  # ── Co-occurrence matrix from real genomic overlap of called sites ────────
  mod_names <- names(site_calls)
  gr_list <- lapply(mod_names, function(m) sites_to_granges(epi_data, site_calls[[m]]$site))
  names(gr_list) <- mod_names
  gr_list <- gr_list[!vapply(gr_list, is.null, logical(1))]

  if (length(gr_list) >= 2) {
    nm <- names(gr_list)
    crosstalk_mat <- matrix(0L, length(nm), length(nm), dimnames = list(nm, nm))
    for (i in seq_along(nm)) {
      crosstalk_mat[i, i] <- length(gr_list[[i]])
      for (j in seq_along(nm)) {
        if (i == j) next
        crosstalk_mat[i, j] <- length(GenomicRanges::findOverlaps(gr_list[[i]], gr_list[[j]]))
      }
    }
    log_msg(sprintf("Co-occurrence matrix computed from real site overlaps (%d modification site sets)", length(nm)))

    write.csv(as.data.frame(crosstalk_mat), file.path(tab_dir, "08_crosstalk_matrix.csv"))

    pdf(file.path(fig_dir, "08_Multi_Modification_Crosstalk.pdf"), width = 12, height = 8)

    # Heatmap
    print(ComplexHeatmap::Heatmap(
      log10(crosstalk_mat + 1),
      name = "log10(overlapping\nsite pairs)",
      col = viridis::viridis(100),
      cluster_rows = FALSE,
      cluster_columns = FALSE,
      column_title = "Modification Site Co-occurrence (diagonal: sites per modification)",
      row_title = "Modification",
      cell_fun = function(j, i, x, y, width, height, fill) {
        grid::grid.text(crosstalk_mat[i, j], x, y,
                        gp = grid::gpar(fontsize = 8, col = ifelse(crosstalk_mat[i, j] > 100, "white", "black")))
      }
    ))
    dev.off()
  } else {
    log_msg("skipped: co-occurrence requires genomic coordinates for at least two modification site sets")
    write.csv(data.frame(status = "skipped: requires genomic coordinates (per-modification peak BED files) for real site overlap"),
              file.path(tab_dir, "08_crosstalk_matrix.csv"), row.names = FALSE)
  }

  # ── Enzyme/regulator expression: real expression input or omitted ────────
  enzyme_panel <- data.frame(
    enzyme = c("METTL3", "METTL14", "WTAP", "FTO", "ALKBH5", "YTHDF1",
               "NSUN2", "DNMT2", "PUS1", "PUS7", "NAT10", "TRMT6"),
    type = rep(c("Writer", "Eraser", "Reader"), times = c(5, 2, 5)),
    modification = c("m6A", "m6A", "m6A", "m6A", "m6A",
                     "m6A", "m5C", "m5C", "psi", "psi", "ac4C", "m1A"),
    stringsAsFactors = FALSE
  )
  expr_file <- find_expression_file(INPUT_DIR)
  expr_mat <- if (is.null(expr_file)) NULL else load_expression_matrix(expr_file)

  enzymes <- NULL
  if (!is.null(expr_mat)) {
    idx <- match(toupper(enzyme_panel$enzyme), toupper(rownames(expr_mat)))
    if (sum(!is.na(idx)) >= 2) {
      enzymes <- enzyme_panel[!is.na(idx), , drop = FALSE]
      enzymes$mean_expression <- rowMeans(expr_mat[idx[!is.na(idx)], , drop = FALSE], na.rm = TRUE)
      if (sd(enzymes$mean_expression) > 0) {
        enzymes$expression_z <- as.numeric(scale(enzymes$mean_expression))
      } else {
        enzymes <- NULL
      }
    }
  }

  if (!is.null(enzymes)) {
    log_msg(sprintf("Enzyme expression loaded from real data: %d/%d enzymes present in %s",
                    nrow(enzymes), nrow(enzyme_panel), basename(expr_file)))
    pdf(file.path(fig_dir, "08_Enzyme_Expression_Correlation.pdf"), width = 10, height = 6)

    g <- ggplot(enzymes, aes(x = reorder(enzyme, expression_z), y = expression_z,
                              fill = type)) +
      geom_col(width = 0.7) +
      scale_fill_manual(values = c("Writer" = pal[18], "Eraser" = pal[23], "Reader" = pal[28])) +
      facet_grid(. ~ modification, scales = "free_x", space = "free_x") +
      labs(title = "Modification Enzyme Expression Profile",
           x = "", y = "Expression (Z-score of mean across samples)", fill = "Enzyme Type") +
      theme_my() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    print(g)
    dev.off()

    write.csv(enzymes, file.path(tab_dir, "08_enzyme_expression.csv"), row.names = FALSE)
  } else {
    log_msg("skipped: requires real enzyme expression input (expression.csv or enzyme_expression.csv, genes × samples)")
    write.csv(data.frame(status = "skipped: requires real enzyme expression input (expression.csv or enzyme_expression.csv, genes x samples)"),
              file.path(tab_dir, "08_enzyme_expression.csv"), row.names = FALSE)
  }
} else {
  log_msg("skipped: requires ≥2 modification site sets (--mods) for crosstalk / enzyme-panel analysis")
  write.csv(data.frame(status = "skipped: requires >=2 modification site sets (--mods)"),
            file.path(tab_dir, "08_crosstalk_matrix.csv"), row.names = FALSE)
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 9: INTEGRATION WITH EXPRESSION DATA
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 9: Expression integration ━━━")

# Correlation between modification level and gene expression, computed on the
# REAL data: per-site modification values + a real RNA-seq expression matrix
# (expression.csv, genes × samples) + real site→gene mapping (GTF, or
# gene-level site identifiers). Skipped with a note when inputs are absent.

if (epi_data$type %in% c("merip", "generic")) {
  counts_mat <- if (!is.null(epi_data$enrichment)) epi_data$enrichment else epi_data$counts
  expr_file  <- find_expression_file(INPUT_DIR)

  skip_reason <- NULL
  if (is.null(expr_file)) {
    skip_reason <- "requires real RNA-seq expression input (expression.csv, genes x samples)"
  } else if (is.null(counts_mat)) {
    skip_reason <- "requires real per-site modification values (counts/enrichment input)"
  } else if (!requireNamespace("GenomicRanges", quietly = TRUE)) {
    skip_reason <- "requires GenomicRanges for site-to-gene mapping"
  }

  expr_mat  <- if (is.null(skip_reason)) load_expression_matrix(expr_file) else NULL
  if (is.null(skip_reason) && is.null(expr_mat)) {
    skip_reason <- paste0("could not read expression matrix from ", basename(expr_file))
  }
  site_val  <- if (is.null(skip_reason)) rowMeans(counts_mat, na.rm = TRUE) else NULL
  gene_expr <- if (is.null(skip_reason)) rowMeans(expr_mat, na.rm = TRUE) else NULL

  # Build per-site modification level -> gene mapping
  gene_mod <- list()
  if (is.null(skip_reason)) {
    genes_gr <- NULL
    if (GTF_FILE != "" && file.exists(GTF_FILE) && requireNamespace("rtracklayer", quietly = TRUE)) {
      gtf <- rtracklayer::import(GTF_FILE)
      genes_gr <- gtf[gtf$type == "gene"]
      if (length(genes_gr) == 0) genes_gr <- gtf
    }
    for (mod in names(site_calls)) {
      sites <- site_calls[[mod]]$site
      if (is.null(sites) || length(sites) == 0) next
      ok <- as.character(sites) %in% names(site_val)
      if (!any(ok)) next
      sites_ok <- as.character(sites)[ok]
      vals <- site_val[sites_ok]
      if (!is.null(genes_gr)) {
        site_gr <- sites_to_granges(epi_data, sites)
        if (is.null(site_gr)) {
          log_msg("  ", mod, ": no genomic coordinates for called sites — expression integration skipped for this set")
          next
        }
        site_gr <- site_gr[ok]
        hits <- GenomicRanges::findOverlaps(site_gr, genes_gr)
        q <- GenomicRanges::queryHits(hits); s <- GenomicRanges::subjectHits(hits)
        if (length(q) == 0) next
        gid <- if ("gene_id" %in% colnames(GenomicRanges::mcols(genes_gr)))
          as.character(genes_gr$gene_id) else as.character(genes_gr)
        gene_mod[[mod]] <- data.frame(gene = gid[s], modification_level = vals[q],
                                      modification_type = mod, stringsAsFactors = FALSE)
      } else {
        # No GTF: treat site identifiers as gene-level identifiers
        gene_mod[[mod]] <- data.frame(gene = sites_ok, modification_level = vals,
                                      modification_type = mod, stringsAsFactors = FALSE)
      }
    }
  }

  corr_data <- do.call(rbind, gene_mod)
  if (is.null(skip_reason) && (is.null(corr_data) || nrow(corr_data) == 0)) {
    skip_reason <- "no sites could be mapped to genes (need --gtf with matching seqnames, or gene-level site IDs)"
  }

  if (!is.null(skip_reason)) {
    log_msg("skipped: ", skip_reason)
    write.csv(data.frame(status = paste0("skipped: ", skip_reason)),
              file.path(tab_dir, "09_modification_expression_correlation.csv"), row.names = FALSE)
    write.csv(data.frame(status = paste0("skipped: ", skip_reason)),
              file.path(tab_dir, "09_quadrant_analysis.csv"), row.names = FALSE)
  } else {
    # Aggregate per gene (mean modification level), join real expression values
    corr_data <- do.call(rbind, lapply(split(corr_data, corr_data$modification_type), function(d) {
      agg <- aggregate(modification_level ~ gene, data = d, FUN = mean)
      agg$modification_type <- d$modification_type[1]
      agg
    }))
    idx_e <- match(toupper(corr_data$gene), toupper(names(gene_expr)))
    corr_data$expression_level <- as.numeric(gene_expr[idx_e])
    corr_data <- corr_data[!is.na(corr_data$expression_level), , drop = FALSE]

    if (nrow(corr_data) < 3) {
      log_msg("skipped: fewer than 3 genes with both modification and expression values")
      write.csv(data.frame(status = "skipped: fewer than 3 genes with both modification and expression values"),
                file.path(tab_dir, "09_modification_expression_correlation.csv"), row.names = FALSE)
    } else {
      # Real correlation statistics (Spearman; BH-adjusted across modification types)
      corr_stats <- do.call(rbind, lapply(split(corr_data, corr_data$modification_type), function(d) {
        ct <- tryCatch(suppressWarnings(cor.test(d$modification_level, d$expression_level,
                                                 method = "spearman")),
                       error = function(e) NULL)
        data.frame(modification_type = d$modification_type[1], n_genes = nrow(d),
                   rho = if (is.null(ct)) NA_real_ else unname(ct$estimate),
                   pvalue = if (is.null(ct)) NA_real_ else ct$p.value,
                   stringsAsFactors = FALSE)
      }))
      corr_stats$padj <- p.adjust(corr_stats$pvalue, method = "BH")
      corr_stats <- corr_stats[order(corr_stats$padj), ]
      write.csv(corr_stats, file.path(tab_dir, "09_modification_expression_stats.csv"), row.names = FALSE)

      corr_data$rho    <- corr_stats$rho[match(corr_data$modification_type, corr_stats$modification_type)]
      corr_data$pvalue <- corr_stats$pvalue[match(corr_data$modification_type, corr_stats$modification_type)]
      corr_data$padj   <- corr_stats$padj[match(corr_data$modification_type, corr_stats$modification_type)]
      write.csv(corr_data, file.path(tab_dir, "09_modification_expression_correlation.csv"),
                row.names = FALSE)
      log_msg(sprintf("Modification–expression correlation computed on real data (%d genes, %d modification types)",
                      nrow(corr_data), nrow(corr_stats)))

      pdf(file.path(fig_dir, "09_Modification_Expression_Integration.pdf"), width = 14, height = 6)

      corr_cols <- mod_main_color[unique(corr_data$modification_type)]
      corr_cols[is.na(corr_cols)] <- pal[1]

      g1 <- ggplot(corr_data, aes(x = modification_level, y = expression_level, colour = modification_type)) +
        geom_point(size = 1, alpha = 0.5) +
        geom_smooth(method = "lm", se = TRUE, alpha = 0.15) +
        scale_colour_manual(values = corr_cols) +
        facet_wrap(~ modification_type) +
        labs(title = "Modification Level vs Gene Expression",
             x = "Modification Enrichment (log2)", y = "Gene Expression (log2)", colour = "Modification") +
        theme_my()

      # Quadrant analysis: high-mod + high-exp vs low-mod + low-exp
      corr_data$quadrant <- with(corr_data,
        ifelse(modification_level > median(modification_level) & expression_level > median(expression_level),
               "High-Mod / High-Exp",
        ifelse(modification_level > median(modification_level) & expression_level <= median(expression_level),
               "High-Mod / Low-Exp",
        ifelse(modification_level <= median(modification_level) & expression_level > median(expression_level),
               "Low-Mod / High-Exp", "Low-Mod / Low-Exp")))
      )

      quadrant_colors <- c(
        "High-Mod / High-Exp" = pal[18],
        "High-Mod / Low-Exp"  = pal[3],
        "Low-Mod / High-Exp"  = pal[8],
        "Low-Mod / Low-Exp"   = "grey75"
      )

      g2 <- ggplot(corr_data, aes(x = modification_level, y = expression_level, colour = quadrant)) +
        geom_point(size = 1.2, alpha = 0.6) +
        geom_vline(xintercept = median(corr_data$modification_level), linetype = "dashed", colour = "grey50") +
        geom_hline(yintercept = median(corr_data$expression_level), linetype = "dashed", colour = "grey50") +
        scale_colour_manual(values = quadrant_colors) +
        labs(title = "Modification-Expression Quadrant Analysis",
             x = "Modification Enrichment (log2)", y = "Gene Expression (log2)") +
        theme_my()

      print(g1 + g2)
      dev.off()

      # Quadrant counts
      quadrant_counts <- as.data.frame(table(corr_data$quadrant))
      colnames(quadrant_counts) <- c("quadrant", "n_genes")
      write.csv(quadrant_counts, file.path(tab_dir, "09_quadrant_analysis.csv"), row.names = FALSE)
    }
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 10: COMPOSITE REPORT
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 10: Composite report ━━━")

pdf(file.path(OUTPUT_DIR, "epitranscriptome_report.pdf"), width = 14, height = 20)

# ── Cover page ──
grid::grid.newpage()
grid::grid.text("Epitranscriptomics Analysis Report",
                y = 0.68, gp = grid::gpar(fontsize = 24, col = pal[3], fontface = "bold"))
grid::grid.text("Fungal RNA Modification Landscape",
                y = 0.61, gp = grid::gpar(fontsize = 14, col = pal[13]))
grid::grid.text(sprintf("Technology: %s  |  Palette: %s", TECHNOLOGY, PALETTE),
                y = 0.55, gp = grid::gpar(fontsize = 11, col = "grey50"))

# Modification summary table
mod_summary <- data.frame(
  Modification = names(site_calls),
  Sites = sapply(site_calls, nrow),
  Top_Motif = sapply(names(site_calls), function(m) {
    if (m %in% names(motif_results)) motif_results[[m]]$motif[1] else "N/A"
  }),
  Diff_Methyl_Sites = sapply(names(site_calls), function(m) {
    if (m %in% names(diff_methyl_results)) nrow(diff_methyl_results[[m]]) else 0
  }),
  stringsAsFactors = FALSE
)

grid::grid.text("Modification Summary", y = 0.48, gp = grid::gpar(fontsize = 14, fontface = "bold"))

y_pos <- 0.44
if (nrow(mod_summary) > 0) {
  for (i in 1:nrow(mod_summary)) {
    row_text <- sprintf("  %s: %d sites | top motif: %s | %d diff methyl sites",
                        mod_summary$Modification[i], mod_summary$Sites[i],
                        mod_summary$Top_Motif[i], mod_summary$Diff_Methyl_Sites[i])
    grid::grid.text(row_text, y = y_pos, just = "left", x = 0.1,
                    gp = grid::gpar(fontsize = 10, col = if (mod_summary$Modification[i] %in% names(mod_main_color))
                      mod_main_color[mod_summary$Modification[i]] else "grey30"))
    y_pos <- y_pos - 0.03
  }
}

# Per-modification summary page
for (mod in names(site_calls)) {
  grid::grid.newpage()
  mod_color <- if (mod %in% names(mod_main_color)) mod_main_color[mod] else pal[3]

  grid::grid.text(sprintf("Modification: %s", mod), y = 0.92,
                  gp = grid::gpar(fontsize = 20, col = mod_color, fontface = "bold"))

  info <- c(
    sprintf("Total sites called: %d", nrow(site_calls[[mod]])),
    sprintf("Top motif: %s", if (mod %in% names(motif_results))
      paste(motif_results[[mod]]$motif[1:3], collapse = ", ") else "N/A"),
    sprintf("Differential methylation sites: %d", if (mod %in% names(diff_methyl_results))
      nrow(diff_methyl_results[[mod]]) else 0),
    sprintf("Enriched GO terms: %s", if (file.exists(file.path(tab_dir, paste0("07_GO_", mod, ".csv")))) {
      go <- read.csv(file.path(tab_dir, paste0("07_GO_", mod, ".csv")))
      if ("term" %in% colnames(go)) paste(head(go$term, 3), collapse = "; ") else "not available"
    } else "N/A")
  )

  y_pos <- 0.80
  for (line in info) {
    grid::grid.text(line, y = y_pos, just = "left", x = 0.15,
                    gp = grid::gpar(fontsize = 11))
    y_pos <- y_pos - 0.05
  }

  # Key enzymes for this modification
  enzymes_mod <- c(
    "m6A" = "Writers: METTL3/14, WTAP | Erasers: FTO, ALKBH5 | Readers: YTHDF1-3",
    "m5C" = "Writers: NSUN2, DNMT2 | Erasers: TET | Readers: ALYREF",
    "psi"  = "Writers: PUS1, PUS7, DKC1 | Readers: specific RBPs",
    "ac4C" = "Writer: NAT10 | Reader: YTHDF2",
    "m1A"  = "Writers: TRMT6/61A | Erasers: ALKBH1, ALKBH3",
    "m7G"  = "Writers: METTL1/WDR4, RNMT | Reader: NCBP"
  )
  if (mod %in% names(enzymes_mod)) {
    grid::grid.text(enzymes_mod[mod], y = 0.45, just = "left", x = 0.1,
                    gp = grid::gpar(fontsize = 9, col = "grey40"))
  }
}

dev.off()
log_msg("Composite report saved")

# ── Final summary ──────────────────────────────────────────────────────────
summary_lines <- c(
  sprintf("═══ EPITRANSCRIPTOMICS PIPELINE COMPLETE ═══"),
  sprintf("  Technology          : %s", TECHNOLOGY),
  sprintf("  Modifications       : %s", paste(MODS, collapse = ", "))
)

for (mod in names(site_calls)) {
  summary_lines <- c(summary_lines,
    sprintf("  %-8s sites    : %d", mod, nrow(site_calls[[mod]])))
}

summary_lines <- c(summary_lines,
  sprintf("  Output directory    : %s", OUTPUT_DIR),
  sprintf("══════════════════════════════════════════════")
)

for (line in summary_lines) {
  cat(line, "\n", file = log_con, append = TRUE)
}

close(log_con)
log_msg("Pipeline finished successfully!")
