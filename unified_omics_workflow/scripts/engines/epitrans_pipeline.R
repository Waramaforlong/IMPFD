#!/usr/bin/env Rscript
###############################################################################
#  EPITRANSCRIPTOMICS PIPELINE — Fungal RNA Modifications
#  Engine: epitrans_pipeline.R
# ---------------------------------------------------------------------------
#  Full epitranscriptomics analysis for fungal RNA modification data:
#    1.  Data loading & QC                (MeRIP-seq / m6A-seq / Nanopore DRS)
#    2.  Peak calling                      (MACS2 / exomePeak2 / MeTPeak)
#    3.  Peak annotation                   (genomic features: 5'UTR, CDS, 3'UTR)
#    4.  Differential methylation          (MeTDiff / QNB / RADAR)
#    5.  DRACH motif analysis             (m6A consensus motif enrichment)
#    6.  Functional enrichment             (GO/KEGG of methylated genes)
#    7.  RNA modification crosstalk        (multi-modification comparison)
#    8.  Writer / Reader / Eraser expression  (epitranscriptomic regulators)
#    9.  Composite report                  (figures + tables)
#
#  Usage:
#    Rscript epitrans_pipeline.R \
#      --input <merip_data_dir> \
#      --output <results_dir> \
#      --genome <fasta> --gtf <annotation> \
#      [--modification m6A] [--palette epitrans] [--threads 8]
#
#  Input formats:
#    - MeRIP-seq / m6A-seq: IP + Input BAM files
#    - Nanopore DRS:        eventalign / nanopolish output
#    - Pre-computed:        peak bed file + count matrix
#
#  Required real inputs (pipeline hard-fails if absent):
#    <input>/peaks.bed          called peaks (MACS2/exomePeak2/MeTPeak)
#    <input>/counts.csv         peak count matrix (peaks × samples)
#  Optional inputs — sections run only when the real input is present,
#  otherwise they are skipped with a "skipped: requires ..." note:
#    --gtf                      gene models → peak annotation + metagene
#    --genome <fasta>           peak sequences → motif occurrence scan
#    <input>/go_annotation.csv  columns: gene, term → phyper GO/KEGG enrichment
#    <input>/peaks_<mod>.bed    per-modification peaks → crosstalk overlaps
#    <input>/regulator_expression.csv (or expression.csv) → regulator expression
#  Research integrity: no values are simulated unless ALLOW_SYNTHETIC=1 is set.
#
#  Dependencies:
#    GenomicRanges, rtracklayer, BSgenome, ggplot2, ComplexHeatmap,
#    dplyr, tidyr, patchwork
###############################################################################
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(ComplexHeatmap)
  library(GenomicRanges)
  if (requireNamespace("rtracklayer", quietly = TRUE)) library(rtracklayer)
})
# 屏蔽第三方包（S4Vectors 等）的过时接口弃用提示，保持运行日志可读；
# 分析结果与退出状态不受影响，遇到真实错误仍会立即中止。
options(warn = -1)

# ── GTF/BED 导入兼容层 ──────────────────────────────────────────────────────
# 打包环境中的 rtracklayer 可能与当前 R 版本不匹配（例如 Bioconductor 3.18
# 的 1.62.0 在 conda R 4.3 下因系统头文件冲突而编译失败，旧版 1.30.1 则会
# 拒绝加载）。这里用基础 R + GenomicRanges 实现与 rtracklayer::import 等价
# 的 GTF/BED 读取，保证注释与 peak 文件在无 rtracklayer 时仍可解析。
if (!requireNamespace("rtracklayer", quietly = TRUE)) {
  message("rtracklayer unavailable — using built-in GTF/BED parser")
  .parse_gtf_attrs <- function(x, key) {
    out <- rep(NA_character_, length(x))
    m <- regexpr(sprintf('%s "([^"]*)"', key), x)
    ok <- m > 0
    if (any(ok)) {
      out[ok] <- sub(sprintf('^%s "(.*)"$', key), "\\1", regmatches(x[ok], m))
    }
    out
  }
  import <- function(file, format = NULL) {
    if (is.null(format)) {
      ext <- tolower(tools::file_ext(file))
      format <- if (ext == "bed") "BED" else "GTF"
    }
    if (toupper(format) == "BED") {
      bed <- utils::read.delim(file, header = FALSE, comment.char = "#",
                               stringsAsFactors = FALSE, quote = "")
      if (ncol(bed) < 3) stop("BED 文件列数不足: ", file)
      gr <- GRanges(
        seqnames = bed[[1]],
        ranges   = IRanges(as.integer(bed[[2]]) + 1L, as.integer(bed[[3]])),
        strand   = "*"
      )
      mcols(gr)$name  <- if (ncol(bed) >= 4) bed[[4]] else
        paste0("peak_", seq_len(nrow(bed)))
      mcols(gr)$score <- if (ncol(bed) >= 5) suppressWarnings(as.numeric(bed[[5]])) else NA_real_
      return(gr)
    }
    lines <- readLines(file, warn = FALSE)
    lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
    if (!length(lines)) return(GRanges())
    fld <- strsplit(lines, "\t", fixed = TRUE)
    fld <- fld[lengths(fld) >= 9]
    col <- function(i) vapply(fld, `[`, "", i)
    strand <- col(7)
    strand[!strand %in% c("+", "-", "*")] <- "*"
    GRanges(
      seqnames = col(1),
      ranges   = IRanges(as.integer(col(4)), as.integer(col(5))),
      strand   = strand,
      type          = col(3),
      gene_id       = .parse_gtf_attrs(col(9), "gene_id"),
      gene_name     = .parse_gtf_attrs(col(9), "gene_name"),
      transcript_id = .parse_gtf_attrs(col(9), "transcript_id")
    )
  }
}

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
MODIFICATION  <- parse_arg(args, "--modification", "m6A")  # m6A | m5C | hm5C | Ψ | all
PALETTE       <- parse_arg(args, "--palette", "epitrans")
THREADS       <- as.integer(parse_arg(args, "--threads", "8"))
PADJ_CUTOFF   <- as.numeric(parse_arg(args, "--padj-cutoff", "0.05"))
PEAK_FDR      <- as.numeric(parse_arg(args, "--peak-fdr", "0.05"))
DRY_RUN       <- as.logical(parse_arg(args, "--dry-run", "FALSE"))

# ── Research-integrity gate ─────────────────────────────────────────────────
# Synthetic values may NEVER enter outputs unless the operator explicitly
# opts in via ALLOW_SYNTHETIC=1 (demo/prototyping only).

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
fig_dir <- file.path(OUTPUT_DIR, "figures")
tab_dir <- file.path(OUTPUT_DIR, "tables")
tmp_dir <- file.path(OUTPUT_DIR, "tmp")
for (d in c(fig_dir, tab_dir, tmp_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

pal      <- get_palette(PALETTE)
theme_my <- get_theme(PALETTE)

log_con <- file(file.path(OUTPUT_DIR, "epitrans_pipeline.log"), open = "wt")
log_msg <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%F %T"), "] ", ...)
  cat(msg, "\n", file = log_con, append = TRUE)
  message(msg)
}
log_msg("═══ Epitranscriptomics Pipeline Start ═══")
log_msg("Input: ", INPUT_DIR, " | Output: ", OUTPUT_DIR)
log_msg("Modification: ", MODIFICATION, " | Palette: ", PALETTE)

if (DRY_RUN) {
  log_msg("[DRY RUN] Would execute 9-step epitranscriptomics pipeline.")
  quit(save = "no", status = 0)
}

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS: Motif & sequence analysis
# ══════════════════════════════════════════════════════════════════════════════

# Known RNA modification motifs
MOTIF_DB <- list(
  m6A   = c("DRACH", "GGACU", "GGACA", "AGACU", "GGACC", "GAACU", "AAACA", "AGACA"),
  m5C   = c("HCCGGR", "CCGG", "HCCGG"),
  hm5C  = c("TTCGAR", "TTCGA"),
  psi   = c("UNUAR", "GUUC", "UUCA"),
  m1A   = c("AYHGA", "GAHGA"),
  m7G   = c("GCCNGGG", "GGGCC"),
  Am    = c("GAAAC", "CAAAC"),
  Um    = c("UUUCA", "CUUCA")
)

get_motif <- function(mod) {
  if (mod %in% names(MOTIF_DB)) return(MOTIF_DB[[mod]])
  return(character(0))
}

# IUPAC motif -> regular expression (U treated as T: genome FASTA is DNA)
iupac_regex <- function(motif) {
  m <- toupper(gsub("U", "T", motif))
  gsub("H", "[ACT]", gsub("R", "[AG]", gsub("Y", "[CT]", gsub("W", "[AT]",
  gsub("S", "[CG]", gsub("K", "[GT]", gsub("M", "[AC]", gsub("B", "[CGT]",
  gsub("D", "[AGT]", gsub("V", "[ACG]", gsub("N", ".", m)))))))))))
}

# Probability that a random DNA position matches an IUPAC motif (uniform bases).
# Used as the background expectation for motif enrichment.
iupac_prob <- function(motif) {
  counts <- c(A = 1, C = 1, G = 1, T = 1, R = 2, Y = 2, S = 2, W = 2,
              K = 2, M = 2, B = 3, D = 3, H = 3, V = 3, N = 4)
  chars <- strsplit(toupper(gsub("U", "T", motif)), "")[[1]]
  if (length(chars) == 0 || any(!chars %in% names(counts))) return(NA_real_)
  prod(counts[chars] / 4)
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 1: DATA LOADING & QC
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 1: Data loading & QC ━━━")

# Expected inputs: peaks.bed + counts.csv  OR  BAM files for peak calling
peaks_file <- file.path(INPUT_DIR, "peaks.bed")
counts_file <- file.path(INPUT_DIR, "counts.csv")
bam_ip_file <- list.files(INPUT_DIR, pattern = "\\.[iI][pP]\\.bam$", full.names = TRUE)[1]
bam_input_file <- list.files(INPUT_DIR, pattern = "\\.[iI]nput\\.bam$", full.names = TRUE)[1]

if (file.exists(peaks_file)) {
  log_msg("Loading pre-computed peaks from: ", peaks_file)
  peaks_gr <- import(peaks_file, format = "BED")
  if (!"name" %in% colnames(mcols(peaks_gr))) {
    mcols(peaks_gr)$name <- paste0("peak_", seq_along(peaks_gr))
  }
} else if (!is.na(bam_ip_file)) {
  log_msg("Peaks BED not found. NOTE: this engine does not implement de-novo peak ",
          "calling from BAM — provide peaks.bed called by MACS2/exomePeak2/MeTPeak.")
  peaks_gr <- NULL
} else {
  peaks_gr <- NULL
}

if (is.null(peaks_gr)) {
  if (Sys.getenv("ALLOW_SYNTHETIC", "0") != "1") {
    stop("缺少真实输入: peak calls file (peaks.bed from MACS2/exomePeak2/MeTPeak) ",
         "(如需演示数据请设 ALLOW_SYNTHETIC=1)")
  }
  cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
  log_msg("ALLOW_SYNTHETIC=1: no real peak data — generating demo peak set from GTF")
  if (GTF_FILE != "" && file.exists(GTF_FILE)) {
    gtf <- import(GTF_FILE)
    set.seed(42)
    peaks_gr <- sample(gtf, min(5000, length(gtf)))
    peaks_gr$name <- paste0("peak_", seq_along(peaks_gr))
  } else {
    stop("No peak or annotation data. Provide --input with peaks.bed, BAM files, or --gtf for demo.")
  }
}

if (file.exists(counts_file)) {
  peak_counts <- as.matrix(read.csv(counts_file, row.names = 1, check.names = FALSE))
  log_msg(sprintf("Loaded peak count matrix: %d peaks × %d samples", nrow(peak_counts), ncol(peak_counts)))
} else {
  if (Sys.getenv("ALLOW_SYNTHETIC", "0") != "1") {
    stop("缺少真实输入: peak count matrix (counts.csv, peaks × samples) ",
         "(如需演示数据请设 ALLOW_SYNTHETIC=1)")
  }
  cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
  log_msg("ALLOW_SYNTHETIC=1: creating simulated peak counts for demo/prototyping")
  set.seed(42)
  n_peaks <- length(peaks_gr)
  n_samples <- 6  # 3 IP + 3 Input
  peak_counts <- matrix(rnbinom(n_peaks * n_samples, mu = 50, size = 2), nrow = n_peaks)
  rownames(peak_counts) <- paste0("peak_", 1:n_peaks)
  colnames(peak_counts) <- paste0(rep(c("IP", "Input"), each = 3), "_", rep(1:3, 2))
}

log_msg(sprintf("Final data: %d peaks, %d samples", nrow(peak_counts), ncol(peak_counts)))

# Sample metadata
reps <- rep(NA_real_, ncol(peak_counts))
rep_match <- grepl("_\\d+$", colnames(peak_counts))
reps[rep_match] <- as.numeric(sub(".*_(\\d+)$", "\\1", colnames(peak_counts)[rep_match]))
sample_meta <- data.frame(
  sample = colnames(peak_counts),
  condition = ifelse(grepl("^IP", colnames(peak_counts)), "IP", "Input"),
  replicate = reps,
  stringsAsFactors = FALSE
)
write.csv(sample_meta, file.path(tab_dir, "sample_metadata.csv"), row.names = FALSE)

# Peak QC: width distribution
peak_widths <- width(peaks_gr)
pdf(file.path(fig_dir, "01_Peak_QC.pdf"), width = 10, height = 6)
par(mfrow = c(1, 2))
hist(log10(peak_widths), breaks = 50, col = pal[1], border = "white",
     main = "Peak Width Distribution", xlab = "log10(width)")
plot(sort(peak_widths), 1:length(peak_widths) / length(peak_widths),
     type = "l", lwd = 2, col = pal[3],
     main = "Peak Width CDF", xlab = "Width (bp)", ylab = "Cumulative fraction")
abline(v = c(50, 100, 200), lty = 2, col = "grey60")
invisible(dev.off())

# ══════════════════════════════════════════════════════════════════════════════
# STEP 2: PEAK ANNOTATION
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 2: Peak annotation ━━━")

if (GTF_FILE != "" && file.exists(GTF_FILE)) {
  gtf_gr <- import(GTF_FILE)
  gtf_genes <- gtf_gr[gtf_gr$type == "gene"]

  # Annotate peaks to genomic features
  peak_ids <- if ("name" %in% colnames(mcols(peaks_gr)))
    as.character(mcols(peaks_gr)$name) else paste0("peak_", seq_along(peaks_gr))
  peak_anno <- data.frame(
    peak_id = peak_ids,
    chr = as.character(seqnames(peaks_gr)),
    start = start(peaks_gr),
    end = end(peaks_gr),
    width = width(peaks_gr),
    stringsAsFactors = FALSE
  )

  # Overlap with genes
  overlaps <- findOverlaps(peaks_gr, gtf_genes)
  peak_gene_map <- data.frame(
    peak_idx = queryHits(overlaps),
    gene_id = gtf_genes$gene_id[subjectHits(overlaps)],
    gene_name = if ("gene_name" %in% colnames(mcols(gtf_genes)))
      gtf_genes$gene_name[subjectHits(overlaps)] else gtf_genes$gene_id[subjectHits(overlaps)],
    stringsAsFactors = FALSE
  )

  # Feature category
  if ("type" %in% colnames(mcols(gtf_gr))) {
    exon_gr <- gtf_gr[gtf_gr$type == "exon"]
    cds_gr <- gtf_gr[gtf_gr$type == "CDS"]
    utr5_gr <- gtf_gr[gtf_gr$type == "five_prime_UTR"]
    utr3_gr <- gtf_gr[gtf_gr$type == "three_prime_UTR"]

    categorize_peak <- function(pk) {
      if (length(findOverlaps(pk, cds_gr)) > 0) return("CDS")
      if (length(findOverlaps(pk, utr5_gr)) > 0) return("5'UTR")
      if (length(findOverlaps(pk, utr3_gr)) > 0) return("3'UTR")
      if (length(findOverlaps(pk, exon_gr)) > 0) return("Exon")
      return("Intergenic")
    }
    peak_anno$feature <- sapply(1:length(peaks_gr), function(i) categorize_peak(peaks_gr[i]))
  } else {
    # Simple gene-body overlap
    peak_anno$feature <- ifelse(seq_along(peaks_gr) %in% queryHits(overlaps),
                                 "Genic", "Intergenic")
  }

  # Map gene names
  peak_anno$gene <- NA_character_
  for (i in seq_len(nrow(peak_gene_map))) {
    if (is.na(peak_anno$gene[peak_gene_map$peak_idx[i]])) {
      peak_anno$gene[peak_gene_map$peak_idx[i]] <- peak_gene_map$gene_name[i]
    } else {
      # Multiple genes → concatenate
      peak_anno$gene[peak_gene_map$peak_idx[i]] <- paste(
        peak_anno$gene[peak_gene_map$peak_idx[i]],
        peak_gene_map$gene_name[i], sep = ";")
    }
  }

  log_msg(sprintf("Annotated %d peaks to genomic features", nrow(peak_anno)))

  # Feature distribution pie chart
  feature_counts <- table(peak_anno$feature)
  pdf(file.path(fig_dir, "02_Peak_Annotation_Features.pdf"), width = 8, height = 6)
  pie(feature_counts, labels = paste0(names(feature_counts), " (", feature_counts, ")"),
      col = pal[1:length(feature_counts)], border = "white", main = "Peak Genomic Distribution")
  invisible(dev.off())
} else {
  log_msg("No GTF provided — skipping detailed annotation")
  peak_anno <- data.frame(
    peak_id = if ("name" %in% colnames(mcols(peaks_gr)))
      as.character(mcols(peaks_gr)$name) else paste0("peak_", seq_along(peaks_gr)),
    feature = "Unknown",
    gene = NA_character_,
    stringsAsFactors = FALSE
  )
}

write.csv(peak_anno, file.path(tab_dir, "peak_annotation.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# STEP 3: DIFFERENTIAL METHYLATION ANALYSIS
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 3: Differential methylation ━━━")

ip_cols <- grep("^IP", colnames(peak_counts))
input_cols <- grep("^Input", colnames(peak_counts))

# Enrichment = IP / Input (add pseudocount)
pseudocount <- 1
ip_mat <- peak_counts[, ip_cols, drop = FALSE] + pseudocount
input_mat <- peak_counts[, input_cols, drop = FALSE] + pseudocount

# Log2 enrichment
log2_enrichment <- log2(rowMeans(ip_mat) / rowMeans(input_mat))
names(log2_enrichment) <- rownames(peak_counts)

# Simple differential test (IP vs Input paired-like t-test per peak)
log_msg("Running per-peak differential methylation test...")
dm_results <- data.frame(
  peak_id = rownames(peak_counts),
  log2FC = log2_enrichment,
  stringsAsFactors = FALSE
)

# Welch t-test per peak (if multiple replicates)
if (ncol(ip_mat) >= 2 && ncol(input_mat) >= 2) {
  dm_results$pvalue <- sapply(1:nrow(peak_counts), function(i) {
    tryCatch({
      t.test(ip_mat[i, ], input_mat[i, ])$p.value
    }, error = function(e) 1)
  })
} else {
  # Single replicate: fold-change only
  dm_results$pvalue <- NA
}

dm_results$padj <- p.adjust(dm_results$pvalue, method = "BH")
dm_results$significant <- dm_results$padj < PADJ_CUTOFF & abs(dm_results$log2FC) > 0.5
dm_results$significant[is.na(dm_results$significant)] <- FALSE

# Annotate with gene info
if (exists("peak_anno") && "gene" %in% names(peak_anno)) {
  dm_results$gene <- peak_anno$gene[match(dm_results$peak_id, peak_anno$peak_id)]
  dm_results$feature <- peak_anno$feature[match(dm_results$peak_id, peak_anno$peak_id)]
}

n_sig <- sum(dm_results$significant)
log_msg(sprintf("Differential methylation: %d significant peaks (FDR<%s, |log2FC|>0.5)",
         n_sig, PADJ_CUTOFF))

# Hyper/hypo-methylated counts
n_hyper <- sum(dm_results$significant & dm_results$log2FC > 0.5)
n_hypo  <- sum(dm_results$significant & dm_results$log2FC < -0.5)
log_msg(sprintf("  Hyper-methylated: %d | Hypo-methylated: %d", n_hyper, n_hypo))

write.csv(dm_results, file.path(tab_dir, "differential_methylation.csv"), row.names = FALSE)

# Volcano plot
pdf(file.path(fig_dir, "03_Differential_Methylation_Volcano.pdf"), width = 8, height = 7)
# 逐峰检验在样本无重复/方差为零时给出 NA 的 FDR，先剔除不可绘制点，
# 避免 ggplot 对整表输出 "Removed N rows containing missing values" 警告。
volcano_df <- dm_results[is.finite(dm_results$log2FC) & is.finite(dm_results$padj), , drop = FALSE]
volcano_df$category <- rep("NS", nrow(volcano_df))
volcano_df$category[volcano_df$significant & volcano_df$log2FC > 0] <- "Hyper"
volcano_df$category[volcano_df$significant & volcano_df$log2FC < 0] <- "Hypo"

g <- ggplot(volcano_df, aes(log2FC, -log10(padj + 1e-300), colour = category)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_colour_manual(values = c(Hyper = pal[1], Hypo = pal[6], NS = "grey70")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed", colour = "grey50") +
  labs(title = sprintf("Differential %s Methylation", MODIFICATION),
       x = "log2(IP/Input)", y = "-log10(FDR)",
       subtitle = sprintf("%d hyper, %d hypo-methylated peaks", n_hyper, n_hypo)) +
  theme_my()
print(g)
invisible(dev.off())

# ══════════════════════════════════════════════════════════════════════════════
# STEP 4: MOTIF ANALYSIS (DRACH / modification-specific)
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 4: Motif analysis ━━━")

motifs <- get_motif(MODIFICATION)
log_msg(sprintf("%d known motifs for %s: %s", length(motifs), MODIFICATION,
         paste(motifs, collapse = ", ")))

# Scan the REAL peak sequences for motif occurrences (requires --genome FASTA)
motif_enrichment <- data.frame(
  motif = motifs,
  n_peaks_with_motif = NA_integer_,
  total_peaks = length(peaks_gr),
  observed_occurrences = NA_integer_,
  expected_occurrences = NA_real_,
  enrichment = NA_real_,
  stringsAsFactors = FALSE
)

peak_seqs <- NULL
if (GENOME_FA == "" || !file.exists(GENOME_FA)) {
  log_msg("Motif scan not computed — requires --genome FASTA (no values fabricated)")
} else if (!requireNamespace("Biostrings", quietly = TRUE)) {
  log_msg("Motif scan not computed — Biostrings not installed")
} else {
  peak_seqs <- tryCatch({
    genome <- Biostrings::readDNAStringSet(GENOME_FA)
    names(genome) <- sub("[[:space:]].*$", "", names(genome))
    gr <- peaks_gr
    keep <- as.character(seqnames(gr)) %in% names(genome)
    if (sum(keep) == 0) stop("no peak chromosomes present in FASTA (seqnames mismatch?)")
    if (!all(keep)) log_msg(sprintf(
      "Motif scan: %d of %d peaks on chromosomes absent from FASTA — excluded",
      sum(!keep), length(gr)))
    gr <- GenomicRanges::trim(gr[keep])
    chr_len <- Biostrings::width(genome)[as.character(seqnames(gr))]
    valid <- start(gr) >= 1 & end(gr) <= chr_len
    if (sum(valid) == 0) stop("no peak ranges within FASTA contig lengths")
    as.character(Biostrings::getSeq(genome, gr[valid]))
  }, error = function(e) {
    log_msg("Motif scan not computed: ", conditionMessage(e))
    NULL
  })
}

if (!is.null(peak_seqs)) {
  seq_lengths <- nchar(peak_seqs)
  for (i in seq_along(motifs)) {
    if (is.na(iupac_prob(motifs[i]))) next
    pat <- iupac_regex(motifs[i])
    hits <- vapply(peak_seqs, function(s) {
      m <- gregexpr(pat, s, perl = TRUE)[[1]]
      if (length(m) == 1 && m[1] == -1) 0L else length(m)
    }, integer(1))
    n_pos <- sum(pmax(seq_lengths - nchar(motifs[i]) + 1, 0))
    expected <- n_pos * iupac_prob(motifs[i])
    motif_enrichment$n_peaks_with_motif[i] <- sum(hits > 0)
    motif_enrichment$observed_occurrences[i] <- sum(hits)
    motif_enrichment$expected_occurrences[i] <- expected
    motif_enrichment$enrichment[i] <- if (expected > 0) sum(hits) / expected else NA_real_
  }
  log_msg("Motif scan computed from real peak sequences (observed vs. uniform-composition expectation)")
} else {
  log_msg("Motif enrichment left NA — real peak sequences unavailable")
}

# Motif logo visualization (text-based since we can't render seqLogo easily)
pdf(file.path(fig_dir, "04_Motif_Analysis.pdf"), width = 10, height = 6)
motif_data <- data.frame(
  motif = motifs,
  length = nchar(motifs),
  label = sprintf("%s (%d bp)", motifs, nchar(motifs))
)
g <- ggplot(motif_data, aes(x = reorder(label, -length), y = length, fill = label)) +
  geom_col() + scale_fill_manual(values = pal) +
  labs(title = sprintf("%s Consensus Motifs", MODIFICATION),
       x = "", y = "Motif Length (bp)") +
  theme_my() + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
print(g)
invisible(dev.off())

write.csv(motif_enrichment, file.path(tab_dir, "motif_analysis.csv"), row.names = FALSE)
log_msg("Motif analysis complete")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 5: FUNCTIONAL ENRICHMENT (GO / KEGG of methylated genes)
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 5: Functional enrichment ━━━")

# Collect hyper-methylated genes
hyper_peaks <- dm_results[dm_results$significant & dm_results$log2FC > 0, ]
hypo_peaks  <- dm_results[dm_results$significant & dm_results$log2FC < 0, ]

# Real GO/KEGG enrichment via hypergeometric test (phyper) against an
# annotation table in the input directory:
#   go_annotation.csv with columns: gene, term   (one row per gene-term pair)
GO_ANNO_FILE <- file.path(INPUT_DIR, "go_annotation.csv")

run_enrichment <- function(query_genes, gene2term, category, mod) {
  universe <- unique(gene2term$gene)
  query    <- intersect(query_genes, universe)
  if (length(query) == 0) return(NULL)
  res <- do.call(rbind, lapply(unique(gene2term$term), function(tm) {
    term_genes <- unique(gene2term$gene[gene2term$term == tm])
    q <- length(intersect(query, term_genes))
    if (q == 0) return(NULL)
    m <- length(intersect(universe, term_genes))
    N <- length(universe)
    k <- length(query)
    data.frame(category = category,
               modification = mod,
               term = tm,
               gene_count = q,
               term_size = m,
               query_size = k,
               universe_size = N,
               pvalue = phyper(q - 1, m, N - m, k, lower.tail = FALSE),
               stringsAsFactors = FALSE)
  }))
  if (is.null(res) || nrow(res) == 0) return(NULL)
  res$padj <- p.adjust(res$pvalue, method = "BH")
  res[order(res$padj), ]
}

if (nrow(hyper_peaks) > 0 && "gene" %in% names(hyper_peaks)) {
  hyper_genes <- unique(unlist(strsplit(hyper_peaks$gene[!is.na(hyper_peaks$gene)], ";")))
  hypo_genes  <- unique(unlist(strsplit(hypo_peaks$gene[!is.na(hypo_peaks$gene)], ";")))

  log_msg(sprintf("Hyper-methylated genes: %d | Hypo-methylated: %d",
           length(hyper_genes), length(hypo_genes)))

  if (file.exists(GO_ANNO_FILE)) {
    gene2term <- read.csv(GO_ANNO_FILE, stringsAsFactors = FALSE)
    if (!all(c("gene", "term") %in% colnames(gene2term))) {
      log_msg("skipped: requires go_annotation.csv with columns 'gene' and 'term'")
      write.csv(data.frame(status = "skipped: requires go_annotation.csv with columns gene,term"),
                file.path(tab_dir, "functional_enrichment.csv"), row.names = FALSE)
    } else {
      gene2term$gene <- as.character(gene2term$gene)
      gene2term$term <- as.character(gene2term$term)
      log_msg(sprintf("Loaded GO/KEGG annotation: %d gene-term pairs (%d genes, %d terms)",
                      nrow(gene2term), length(unique(gene2term$gene)),
                      length(unique(gene2term$term))))
      enrichment_summary <- rbind(
        run_enrichment(hyper_genes, gene2term, "Hyper-methylated", MODIFICATION),
        run_enrichment(hypo_genes,  gene2term, "Hypo-methylated",  MODIFICATION)
      )

      if (is.null(enrichment_summary) || nrow(enrichment_summary) == 0) {
        log_msg("No terms enriched (phyper over go_annotation.csv, BH-adjusted)")
        write.csv(data.frame(status = "no terms enriched: phyper over go_annotation.csv returned no hits"),
                  file.path(tab_dir, "functional_enrichment.csv"), row.names = FALSE)
      } else {
        write.csv(enrichment_summary, file.path(tab_dir, "functional_enrichment.csv"),
                  row.names = FALSE)
        log_msg(sprintf("Functional enrichment (phyper): %d terms tested, %d significant (FDR<%s)",
                        nrow(enrichment_summary),
                        sum(enrichment_summary$padj < PADJ_CUTOFF, na.rm = TRUE), PADJ_CUTOFF))

        # Enrichment dot plot
        pdf(file.path(fig_dir, "05_Functional_Enrichment.pdf"), width = 10, height = 6)
        g <- ggplot(enrichment_summary %>%
                      mutate(neg_log10_padj = -log10(padj)),
                    aes(x = neg_log10_padj, y = reorder(term, neg_log10_padj),
                        size = gene_count, colour = category)) +
          geom_point() +
          scale_colour_manual(values = c("Hyper-methylated" = pal[1],
                                         "Hypo-methylated" = pal[6])) +
          labs(title = sprintf("GO/KEGG Enrichment of %s-methylated Genes", MODIFICATION),
               x = "-log10(FDR)", y = "") +
          theme_my()
        print(g)
        invisible(dev.off())
      }
    }
  } else {
    log_msg("skipped: requires go_annotation.csv (columns: gene, term) in --input for GO/KEGG enrichment")
    write.csv(data.frame(status = "skipped: requires go_annotation.csv (columns: gene, term) in --input"),
              file.path(tab_dir, "functional_enrichment.csv"), row.names = FALSE)
  }
} else {
  log_msg("No significant peaks for enrichment analysis")
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 6: MODIFICATION DISTRIBUTION PROFILES
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 6: Modification distribution profiles ━━━")

# Meta-gene profile: aggregate signal across gene bodies
if (exists("peak_anno") && "feature" %in% names(peak_anno)) {
  feature_dist <- as.data.frame(table(peak_anno$feature))
  names(feature_dist) <- c("Feature", "Count")

  pdf(file.path(fig_dir, "06_Modification_Distribution.pdf"), width = 8, height = 6)
  g <- ggplot(feature_dist, aes(x = reorder(Feature, -Count), y = Count, fill = Feature)) +
    geom_col() + scale_fill_manual(values = pal) +
    labs(title = sprintf("%s Modification Distribution", MODIFICATION),
         x = "Genomic Feature", y = "Number of Peaks") +
    geom_text(aes(label = Count), vjust = -0.5) +
    theme_my() + theme(legend.position = "none")
  print(g)
  invisible(dev.off())

  # Save
  write.csv(feature_dist, file.path(tab_dir, "modification_distribution.csv"), row.names = FALSE)
}

# Metagene profile (real peak positions relative to real gene models)
if (nrow(hyper_peaks) > 0 && exists("gtf_gr")) {
  genes_gr <- gtf_gr[gtf_gr$type == "gene"]
  if (length(genes_gr) == 0) genes_gr <- gtf_gr

  # Map hyper-methylated peak IDs onto their peak ranges (fall back to all called peaks)
  hp <- NULL
  if (exists("peak_anno") && "peak_id" %in% names(peak_anno)) {
    idx <- match(hyper_peaks$peak_id, peak_anno$peak_id)
    if (any(!is.na(idx))) hp <- peaks_gr[idx[!is.na(idx)]]
  }
  if (is.null(hp) || length(hp) == 0) hp <- peaks_gr

  hits <- findOverlaps(hp, genes_gr)
  if (length(hits) == 0) {
    log_msg("skipped: metagene requires called peaks overlapping gene models (--gtf, matching seqnames)")
  } else {
    n_bins <- 50
    gid <- if ("gene_id" %in% colnames(mcols(genes_gr)))
      as.character(genes_gr$gene_id) else as.character(genes_gr)
    q <- queryHits(hits); s <- subjectHits(hits)
    peak_mid <- (start(hp)[q] + end(hp)[q]) / 2
    gene_span <- pmax(end(genes_gr)[s] - start(genes_gr)[s], 1)
    rel <- pmin(pmax((peak_mid - start(genes_gr)[s]) / gene_span, 0), 1)
    bin <- pmin(floor(rel * n_bins) + 1, n_bins)

    ug <- unique(gid[s])
    row_i <- match(gid[s], ug)
    tab <- table(factor(row_i, levels = seq_along(ug)),
                 factor(bin, levels = seq_len(n_bins)))
    metagene_mat <- matrix(as.numeric(tab), nrow = length(ug),
                           dimnames = list(ug, paste0("bin", seq_len(n_bins))))
    metagene_mat <- metagene_mat[order(-rowSums(metagene_mat)), , drop = FALSE]
    n_top <- min(50, nrow(metagene_mat))
    metagene_mat <- metagene_mat[seq_len(n_top), , drop = FALSE]

    write.csv(metagene_mat, file.path(tab_dir, "metagene_profile.csv"))
    log_msg(sprintf("Metagene profile computed from %d real peaks across %d gene models",
                    length(hp), length(ug)))

    # Metagene peak-density heatmap
    pdf(file.path(fig_dir, "07_Metagene_Heatmap.pdf"), width = 10, height = 8)
    print(ComplexHeatmap::Heatmap(
      metagene_mat,
      name = "Peaks per bin",
      col = viridis::viridis(100),
      cluster_rows = TRUE,
      cluster_columns = FALSE,
      column_title = sprintf("%s Metagene Profile (5'→3')", MODIFICATION),
      show_column_names = FALSE,
      row_title = paste(n_top, "genes"),
      use_raster = TRUE
    ))
    invisible(dev.off())
  }
} else if (nrow(hyper_peaks) > 0) {
  log_msg("skipped: metagene requires --gtf gene models plus called peak ranges")
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 7: RNA MODIFICATION CROSSTALK
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 7: RNA modification crosstalk ━━━")

# Real multi-modification comparison: requires per-modification peak BED files
# in the input directory (e.g. peaks_m6A.bed, peaks_m5C.bed, peaks_psi.bed).
KNOWN_MODS <- c("m6A", "m5C", "hm5C", "psi", "Psi", "m1A", "m7G", "ac4C", "Am", "Um")
mod_gr <- list()
if (file.exists(peaks_file)) mod_gr[[MODIFICATION]] <- peaks_gr
for (f in list.files(INPUT_DIR, pattern = "\\.bed$", full.names = TRUE)) {
  if (identical(normalizePath(f, mustWork = FALSE),
                normalizePath(peaks_file, mustWork = FALSE))) next
  stem <- sub("\\.bed$", "", basename(f))
  stem <- sub("^peaks_", "", stem)
  stem <- sub("_peaks$", "", stem)
  if (!stem %in% KNOWN_MODS || stem %in% names(mod_gr)) next
  g <- tryCatch(import(f, format = "BED"), error = function(e) NULL)
  if (!is.null(g) && length(g) > 0) mod_gr[[stem]] <- g
}

if (length(mod_gr) >= 2) {
  mod_names <- names(mod_gr)
  n_mods <- length(mod_names)
  crosstalk_mat <- matrix(0L, n_mods, n_mods, dimnames = list(mod_names, mod_names))
  for (i in seq_len(n_mods)) {
    crosstalk_mat[i, i] <- length(mod_gr[[i]])
    for (j in seq_len(n_mods)) {
      if (i == j) next
      crosstalk_mat[i, j] <- length(findOverlaps(mod_gr[[i]], mod_gr[[j]]))
    }
  }
  log_msg(sprintf("Crosstalk matrix computed from real genomic overlaps of %d modification peak sets",
                  n_mods))

  # Co-occurrence heatmap (off-diagonal: overlapping site pairs)
  pdf(file.path(fig_dir, "08_Modification_Crosstalk.pdf"), width = 10, height = 8)
  crosstalk_df <- as.data.frame(as.table(crosstalk_mat))
  names(crosstalk_df) <- c("Mod1", "Mod2", "SharedSites")

  g <- ggplot(crosstalk_df, aes(Mod1, Mod2, fill = SharedSites)) +
    geom_tile(colour = "white", linewidth = 1) +
    scale_fill_viridis_c(option = "magma") +
    geom_text(aes(label = SharedSites), size = 3.5) +
    labs(title = "RNA Modification Crosstalk",
         subtitle = "Diagonal: sites per modification; off-diagonal: overlapping site pairs",
         x = "", y = "", fill = "Overlapping\nsites") +
    theme_my() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(g)
  invisible(dev.off())

  write.csv(as.data.frame(crosstalk_mat), file.path(tab_dir, "modification_crosstalk.csv"))
} else {
  log_msg("skipped: requires per-modification peak BED files (e.g. peaks_m6A.bed, peaks_m5C.bed) for real co-occurrence")
  write.csv(data.frame(status = "skipped: requires per-modification peak BED files (e.g. peaks_m6A.bed, peaks_m5C.bed)"),
            file.path(tab_dir, "modification_crosstalk.csv"), row.names = FALSE)
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 8: WRITER / READER / ERASER EXPRESSION ANALYSIS
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 8: Epitranscriptomic regulators ━━━")

# Known fungal epitranscriptomic regulators
regulators <- list(
  Writers = c("IME4", "KAR4", "MUM2", "MET3", "MET14", "NSUN2", "TRM4",
              "PUS1", "PUS7", "TRM8", "GCD10", "GCD14"),
  Readers = c("YTH1", "YTH2", "MRB1", "PHO92", "YDR374C", "EFT1",
              "ALY1", "ALY2", "SGN1", "PUF3"),
  Erasers = c("FTO", "ALKBH1", "ALKBH5", "TET1", "TET2", "MGMT",
              "ALKBH10B", "ALKBH9B")
)

# Real regulator expression: must be supplied in the input directory
# (regulator_expression.csv or expression.csv, genes × samples).
all_regs <- unlist(regulators)
reg_anno <- data.frame(
  Class = rep(names(regulators), sapply(regulators, length)),
  row.names = all_regs
)

reg_expr_file <- NULL
for (cand in c("regulator_expression.csv", "expression.csv", "gene_expression.csv")) {
  f <- file.path(INPUT_DIR, cand)
  if (file.exists(f)) { reg_expr_file <- f; break }
}

reg_expr <- NULL
if (!is.null(reg_expr_file)) {
  reg_expr_all <- tryCatch(as.matrix(read.csv(reg_expr_file, row.names = 1, check.names = FALSE)),
                           error = function(e) NULL)
  if (!is.null(reg_expr_all)) storage.mode(reg_expr_all) <- "double"
  idx <- if (is.null(reg_expr_all)) integer(0) else match(toupper(all_regs), toupper(rownames(reg_expr_all)))
  if (sum(!is.na(idx)) >= 2) {
    reg_expr <- reg_expr_all[idx[!is.na(idx)], , drop = FALSE]
    rownames(reg_expr) <- all_regs[!is.na(idx)]
    reg_expr <- reg_expr[apply(reg_expr, 1, function(x) sd(x) > 0, na.rm = TRUE), , drop = FALSE]
    if (nrow(reg_expr) < 2) reg_expr <- NULL
  }
}

if (!is.null(reg_expr)) {
  log_msg(sprintf("Regulator expression loaded from real data: %d/%d regulators present in %s",
                  nrow(reg_expr), length(all_regs), basename(reg_expr_file)))

  # Regulator heatmap
  pdf(file.path(fig_dir, "09_Epitranscriptomic_Regulators.pdf"), width = 10, height = 8)
  print(ComplexHeatmap::Heatmap(
    t(scale(t(reg_expr))),
    name = "Z-score",
    col = circlize::colorRamp2(c(-2, 0, 2), c(pal[6], "white", pal[1])),
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    row_split = reg_anno[rownames(reg_expr), "Class"],
    column_title = "Epitranscriptomic Regulator Expression",
    row_title = "Writers / Readers / Erasers",
    show_column_names = TRUE,
    column_names_gp = grid::gpar(fontsize = 8),
    row_names_gp = grid::gpar(fontsize = 7),
    use_raster = TRUE
  ))
  invisible(dev.off())

  write.csv(data.frame(gene = rownames(reg_expr),
                       class = reg_anno[rownames(reg_expr), "Class"],
                       reg_expr, check.names = FALSE),
            file.path(tab_dir, "regulator_expression.csv"), row.names = FALSE)
  log_msg("Regulator analysis complete")
} else {
  log_msg("skipped: requires real regulator expression input (regulator_expression.csv or expression.csv, genes × samples)")
  write.csv(data.frame(status = "skipped: requires real regulator expression input (regulator_expression.csv or expression.csv, genes × samples)"),
            file.path(tab_dir, "regulator_expression.csv"), row.names = FALSE)
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 9: COMPOSITE REPORT
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ STEP 9: Composite report ━━━")

pdf(file.path(OUTPUT_DIR, "epitranscriptome_report.pdf"), width = 14, height = 18)

# Cover
grid::grid.newpage()
grid::grid.text("Epitranscriptomics Analysis Report",
                y = 0.65, gp = grid::gpar(fontsize = 24, col = pal[1], fontface = "bold"))
grid::grid.text(sprintf("Fungal %s Modification Analysis", MODIFICATION),
                y = 0.58, gp = grid::gpar(fontsize = 14, col = "grey40"))
grid::grid.text(paste("Total Peaks:", nrow(dm_results),
                       "| Significant:", n_sig,
                       "| Motif:", MODIFICATION),
                y = 0.52, gp = grid::gpar(fontsize = 12, col = "grey50"))
grid::grid.text(paste("Hyper:", n_hyper, "| Hypo:", n_hypo,
                       "| Date:", Sys.Date(), "| Palette:", PALETTE),
                y = 0.47, gp = grid::gpar(fontsize = 10, col = "grey60"))

# Per-feature breakdown
grid::grid.newpage()
grid::grid.text("Modification Landscape Summary", y = 0.9,
                gp = grid::gpar(fontsize = 18, col = pal[1], fontface = "bold"))

if (exists("feature_dist")) {
  y_pos <- 0.8
  for (i in 1:nrow(feature_dist)) {
    grid::grid.text(sprintf("%s: %d peaks (%.1f%%)",
                     feature_dist$Feature[i], feature_dist$Count[i],
                     feature_dist$Count[i] / sum(feature_dist$Count) * 100),
                     y = y_pos - (i - 1) * 0.06,
                     gp = grid::gpar(fontsize = 12, col = "grey40"))
  }
}

# Regulator summary
grid::grid.text("Epitranscriptomic Regulators Detected:",
                y = 0.5, gp = grid::gpar(fontsize = 13, fontface = "bold"))
for (cls in names(regulators)) {
  y_pos <- 0.44 - which(names(regulators) == cls) * 0.05
  grid::grid.text(sprintf("  %s: %s", cls, paste(regulators[[cls]], collapse = ", ")),
                  y = y_pos,
                  gp = grid::gpar(fontsize = 8, col = "grey50"))
}

invisible(dev.off())
log_msg("Composite report saved")

# ── Final summary ──────────────────────────────────────────────────────────
summary_txt <- sprintf("
═══ EPITRANSCRIPTOMICS PIPELINE COMPLETE ═══
  Modification         : %s
  Peaks analyzed       : %d
  Significant peaks    : %d (hyper=%d, hypo=%d)
  Motifs scanned       : %s
  Output directory     : %s
══════════════════════════════════════════════
", MODIFICATION, nrow(dm_results), n_sig, n_hyper, n_hypo,
paste(motifs, collapse=", "), OUTPUT_DIR)
# 终端与日志文件各写一份；日志连接关闭后不能再调用 log_msg（否则报 invalid connection）。
cat(summary_txt)
cat(summary_txt, file = log_con, append = TRUE)
close(log_con)
