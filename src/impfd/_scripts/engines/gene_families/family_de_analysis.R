#!/usr/bin/env Rscript
# ============================================================================
# family_de_analysis.R
# Per-Family Differential Expression Aggregation
#
# Reads the REAL pairwise DE result tables found under DE_DIR, cross-references
# them with gene-family member lists (ANNOT_DIR/family_members), and produces
# per-family DE summary tables + visualizations.
#
# Input (env vars):
#   DE_DIR      — directory containing DE result tables (CSV/TSV/TXT, recursively)
#   ANNOT_DIR   — directory containing family_members/<FAM>_members.csv
#   OUTPUT_DIR  — output directory
#   PADJ_CUTOFF — adjusted-p significance cutoff (default 0.05)
#   LOG2FC_CUTOFF — absolute log2 fold-change cutoff (default 1.0)
#
# Hard-fails when no real DE table / member list is available, unless
# ALLOW_SYNTHETIC=1 is set (demo data only — never use for science).
# ============================================================================

options(warn = 1)
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(pheatmap)
  library(patchwork)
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

# ── Configuration (env-var interface) ────────────────────────────────────────
de_dir    <- Sys.getenv("DE_DIR", "")
annot_dir <- Sys.getenv("ANNOT_DIR", "")
out_dir   <- Sys.getenv("OUTPUT_DIR", ".")
padj_cut  <- as.numeric(Sys.getenv("PADJ_CUTOFF", "0.05"))
lfc_cut   <- as.numeric(Sys.getenv("LOG2FC_CUTOFF", "1.0"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "de_tables"), recursive = TRUE, showWarnings = FALSE)

# ── Gene families ────────────────────────────────────────────────────────────
families <- c("CAZyme","Protease","TF","Transporter","Kinase","CYP450","SM_BGC",
              "HSP","Mating","Ubiquitin","Epigenetic","RasGTPase","ROS","Autophagy","Terpene")
family_display <- c("CAZymes","Proteases","Transcription Factors","Transporters",
    "Kinases","CYP450s","SM BGCs","HSPs","Mating","Ubiquitin","Epigenetic",
    "RasGTPase","Redox","Autophagy","Terpene Synthases")
names(family_display) <- families

stages <- c("Mycelium","Primordium","YoungFB","MatureFB","Spore")  # used only by the ALLOW_SYNTHETIC demo branch

# ── Read real DE tables from DE_DIR ──────────────────────────────────────────
read_de_table <- function(f) {
  df <- tryCatch({
    if (grepl("\\.gz$", f)) read.delim(gzfile(f), stringsAsFactors = FALSE)
    else if (grepl("\\.tsv$|\\.txt$", f)) read.delim(f, stringsAsFactors = FALSE)
    else read.csv(f, stringsAsFactors = FALSE)
  }, error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0L || ncol(df) < 3L) return(NULL)

  cn <- colnames(df)
  id_col   <- cn[grepl("^(gene_?id|gene|id|feature|transcript_?id|protein_?id)$", cn, ignore.case = TRUE)][1]
  if (is.na(id_col)) id_col <- cn[1]  # first column is the identifier by convention
  lfc_col  <- cn[grepl("log2[_.]?(fold|fc)", cn, ignore.case = TRUE)][1]
  padj_col <- cn[grepl("^(padj|adj[_.]?p|p[_.]?adjust|fdr|qval)", cn, ignore.case = TRUE)][1]
  if (is.na(lfc_col) || is.na(padj_col)) return(NULL)

  data.frame(gene_id = as.character(df[[id_col]]),
             log2FC  = suppressWarnings(as.numeric(df[[lfc_col]])),
             padj    = suppressWarnings(as.numeric(df[[padj_col]])),
             stringsAsFactors = FALSE)
}

de_files <- character(0)
if (nzchar(de_dir) && dir.exists(de_dir)) {
  de_files <- list.files(de_dir, pattern = "\\.(csv|tsv|txt)(\\.gz)?$",
                         recursive = TRUE, full.names = TRUE)
  de_files <- de_files[!grepl("^family_DE_", basename(de_files))]
}
de_tables <- list()
for (f in de_files) {
  comp <- sub("\\.(csv|tsv|txt)(\\.gz)?$", "", basename(f))
  tb <- read_de_table(f)
  if (is.null(tb)) {
    cat(sprintf("[family_de] skipped (does not look like a DE table): %s\n", basename(f)))
    next
  }
  de_tables[[comp]] <- tb
}

# ── Read real gene-family member lists ───────────────────────────────────────
find_member_dir <- function(annot, de) {
  cand <- c(if (nzchar(annot)) annot, if (nzchar(de)) de, ".")
  for (d in cand) {
    if (!nzchar(d) || !dir.exists(d)) next
    p <- if (basename(d) == "family_members") d else file.path(d, "family_members")
    if (dir.exists(p) && length(list.files(p, pattern = "_members\\.csv$")) > 0L) return(p)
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
members <- read_members(find_member_dir(annot_dir, de_dir))

# ── Aggregate DE × family from REAL inputs (or gate to demo) ─────────────────
synth_mode <- FALSE
missing_inputs <- c(
  if (length(de_tables) == 0L) "DE result tables (DE_DIR)",
  if (is.null(members))        "gene-family member lists (ANNOT_DIR/family_members)"
)

if (length(missing_inputs) > 0L) {
  if (Sys.getenv("ALLOW_SYNTHETIC", "0") != "1") {
    stop(sprintf("缺少真实输入: %s (如需演示数据请设 ALLOW_SYNTHETIC=1)",
                 paste(missing_inputs, collapse = ", ")))
  }
  cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
  synth_mode <- TRUE

  # ── Synthetic demo branch (gated) ──────────────────────────────────────────
  comparisons <- apply(combn(stages, 2), 2, function(x) paste0(x[1], "_vs_", x[2]))
  all_family_de <- list()
  for (comp in comparisons) {
    fam_de <- data.frame(
      family     = families,
      display    = family_display[families],
      n_DE_up    = integer(length(families)),
      n_DE_down  = integer(length(families)),
      n_total    = integer(length(families)),
      stringsAsFactors = FALSE
    )
    set.seed(which(comparisons == comp) * 100)
    for (i in seq_along(families)) {
      n_total <- sample(10:800, 1)
      fam_de$n_total[i]   <- n_total
      fam_de$n_DE_up[i]   <- sample(0:floor(n_total * 0.15), 1)
      fam_de$n_DE_down[i] <- sample(0:floor(n_total * 0.12), 1)
    }
    fam_de$pct_DE <- (fam_de$n_DE_up + fam_de$n_DE_down) / fam_de$n_total * 100
    fam_de$mean_abs_log2FC <- NA_real_
    fam_de$comparison <- comp
    write.csv(fam_de, file.path(out_dir, "de_tables", paste0("family_DE_", comp, ".csv")),
              row.names = FALSE)
    all_family_de[[comp]] <- fam_de
  }
  stage_activation <- data.frame(
    stage  = rep(stages, each = length(families)),
    family = rep(families, length(stages)),
    stringsAsFactors = FALSE
  )
  set.seed(999)
  stage_activation$activation <- runif(nrow(stage_activation), -3, 5)
} else {
  # ── Real aggregation: genuine counts from the DE tables ────────────────────
  missing_fam <- setdiff(families, names(members))
  if (length(missing_fam) > 0L) {
    cat(sprintf("[family_de] No member list for: %s — their counts stay NA\n",
                paste(missing_fam, collapse = ", ")))
  }
  all_family_de <- list()
  for (comp in names(de_tables)) {
    tb <- de_tables[[comp]]
    fam_de <- data.frame(
      family     = families,
      display    = family_display[families],
      n_DE_up    = rep(NA_integer_, length(families)),
      n_DE_down  = rep(NA_integer_, length(families)),
      n_total    = rep(NA_integer_, length(families)),
      stringsAsFactors = FALSE
    )
    mean_abs <- rep(NA_real_, length(families))
    for (i in seq_along(families)) {
      ids <- members[[families[i]]]
      if (is.null(ids)) next
      keep <- tb$gene_id %in% ids
      sub  <- tb[keep, , drop = FALSE]
      fam_de$n_total[i]   <- nrow(sub)
      fam_de$n_DE_up[i]   <- sum(!is.na(sub$padj) & sub$padj < padj_cut &
                                 !is.na(sub$log2FC) & sub$log2FC >  lfc_cut)
      fam_de$n_DE_down[i] <- sum(!is.na(sub$padj) & sub$padj < padj_cut &
                                 !is.na(sub$log2FC) & sub$log2FC < -lfc_cut)
      mean_abs[i] <- if (nrow(sub) > 0L) mean(abs(sub$log2FC), na.rm = TRUE) else NA_real_
    }
    fam_de$pct_DE <- ifelse(fam_de$n_total > 0L,
                            (fam_de$n_DE_up + fam_de$n_DE_down) / fam_de$n_total * 100,
                            NA_real_)
    fam_de$mean_abs_log2FC <- mean_abs
    fam_de$comparison <- comp
    write.csv(fam_de, file.path(out_dir, "de_tables", paste0("family_DE_", comp, ".csv")),
              row.names = FALSE)
    all_family_de[[comp]] <- fam_de
  }

  # Real stage-activation statistic: mean |log2FC| of family members over all
  # comparisons involving the stage (no invented values).
  comp_stages <- list()
  for (comp in names(all_family_de)) {
    m <- regmatches(comp, regexec("^(.+?)_vs_(.+)$", comp))[[1]]
    if (length(m) == 3L) comp_stages[[comp]] <- c(m[2], m[3])
  }
  stage_activation <- NULL
  if (length(comp_stages) > 0L) {
    act_stages <- sort(unique(unlist(comp_stages, use.names = FALSE)))
    stage_activation <- expand.grid(stage = act_stages, family = families,
                                    stringsAsFactors = FALSE)
    stage_activation$activation <- NA_real_
    for (i in seq_len(nrow(stage_activation))) {
      s <- stage_activation$stage[i]; fam <- stage_activation$family[i]
      vals <- vapply(names(comp_stages), function(comp) {
        if (s %in% comp_stages[[comp]]) {
          row <- all_family_de[[comp]]
          v <- row$mean_abs_log2FC[row$family == fam]
          if (length(v) == 1L) v else NA_real_
        } else NA_real_
      }, numeric(1))
      if (any(!is.na(vals))) stage_activation$activation[i] <- mean(vals, na.rm = TRUE)
    }
  }
}

# ── 1. Cross-family DE summary heatmap ───────────────────────────────────────
combined <- bind_rows(all_family_de)
combined$net_DE <- combined$n_DE_up - combined$n_DE_down

mat_de <- combined %>%
  select(comparison, family, net_DE) %>%
  pivot_wider(names_from = comparison, values_from = net_DE) %>%
  as.data.frame()
rownames(mat_de) <- mat_de$family; mat_de$family <- NULL
mat_de[is.na(mat_de)] <- 0

pheatmap(as.matrix(mat_de),
         color = colorRampPalette(c(gradient_low, "white", gradient_high))(100),
         main = "Net Differential Expression per Gene Family\n(Up − Down regulated genes)",
         display_numbers = TRUE, number_format = "%.0f", fontsize_number = 9,
         cluster_rows = TRUE, cluster_cols = TRUE,
         filename = file.path(out_dir, "cross_family_DE_heatmap.pdf"),
         width = 12, height = 8)

# ── 2. Family DE dot plot (all comparisons) ──────────────────────────────────
p1 <- ggplot(combined, aes(x = comparison, y = display, size = pct_DE, color = net_DE)) +
  geom_point(alpha = 0.9) +
  scale_color_gradient2(low = gradient_low, mid = "grey90", high = gradient_high,
                        midpoint = 0, name = "Net DE\n(Up − Down)") +
  scale_size_continuous(range = c(2, 12), name = "% DE") +
  labs(title = "Gene Family Differential Expression Across Stage Transitions",
       x = "Comparison", y = "") +
  theme_journal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out_dir, "family_DE_dotplot.pdf"), p1, width = 14, height = 8, device = "pdf")

# ── 3. Stage-specific family activation heatmap ──────────────────────────────
if (!is.null(stage_activation) && nrow(stage_activation) > 0L &&
    any(!is.na(stage_activation$activation))) {
  legend_title <- if (synth_mode) "Activation\nScore (synthetic)" else "Mean |log2FC|"
  p2 <- ggplot(stage_activation, aes(x = stage, y = family, fill = activation)) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_gradient2(low = gradient_low, mid = "white", high = gradient_high,
                         midpoint = 0, name = legend_title, na.value = "grey90") +
    labs(title = "Gene Family Activation Dynamics Across Fungal Development",
         subtitle = if (synth_mode) "SYNTHETIC demo values — do not interpret" else
           "Real DE magnitude: mean |log2FC| of family members across comparisons involving each stage",
         x = "Developmental Stage", y = "Gene Family") +
    theme_journal() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(out_dir, "family_activation_heatmap.pdf"), p2, width = 12, height = 9, device = "pdf")
} else {
  cat("[family_de] skipped: requires stage-pair comparison names (StageA_vs_StageB) in DE table filenames\n")
  writeLines("skipped: requires stage-pair comparison names (StageA_vs_StageB) in DE table filenames",
             file.path(out_dir, "family_activation_heatmap.SKIPPED.txt"))
}

# ── 4. Per-family volcano-panel summary ──────────────────────────────────────
# For each family, show fraction DE across all comparisons
family_summary <- combined %>%
  group_by(family, display) %>%
  summarise(
    mean_pct_DE = mean(pct_DE, na.rm = TRUE),
    max_pct_DE  = if (all(is.na(pct_DE))) NA_real_ else max(pct_DE, na.rm = TRUE),
    total_DE_events = sum(n_DE_up + n_DE_down, na.rm = TRUE),
    .groups = "drop"
  )
family_summary <- family_summary[!is.na(family_summary$mean_pct_DE), , drop = FALSE]

if (nrow(family_summary) > 0L) {
  p3 <- ggplot(family_summary, aes(x = reorder(display, mean_pct_DE), y = mean_pct_DE, fill = display)) +
    geom_bar(stat = "identity", color = color_border, linewidth = 0.3) +
    geom_errorbar(aes(ymin = 0, ymax = max_pct_DE), width = 0.2, color = "grey50") +
    scale_fill_manual(values = rep(journal_palette, length.out = nrow(family_summary))) +
    coord_flip() +
    labs(title = "Mean Gene Family DE Fraction Across All Stage Comparisons",
         subtitle = "Error bar = maximum %DE observed in any single comparison",
         x = "", y = "Mean % Genes Differentially Expressed") +
    theme_journal() + theme(legend.position = "none")
  ggsave(file.path(out_dir, "family_mean_DE_barplot.pdf"), p3, width = 10, height = 7, device = "pdf")
}

cat(sprintf("[family_de] %d comparisons × %d families aggregated%s\n",
            length(all_family_de), length(families),
            if (synth_mode) " (SYNTHETIC DEMO)" else ""))
