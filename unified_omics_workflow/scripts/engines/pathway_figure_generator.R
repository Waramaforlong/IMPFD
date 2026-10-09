#!/usr/bin/env Rscript
###############################################################################
#  通路发育解析 · 科研绘图 (Publication-Quality Figures)
#  使用: 学术配色 + ggplot2 + ComplexHeatmap
#  输出: 每条通路一张多面板组合图 (基因热图 + 代谢物热图 + 阶段活性)
###############################################################################
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(gridExtra)
  library(viridis)
})

# ── Source academic palettes ───────────────────────────────────────────────
SCRIPT_DIR <- dirname(normalizePath(sub("--file=", "",
  grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
if (SCRIPT_DIR == "" || is.na(SCRIPT_DIR)) SCRIPT_DIR <- "."
WF_ROOT <- dirname(dirname(SCRIPT_DIR))
# Locate color_palettes.R across both deployment layouts
#   <root>/scripts/engines/...   (unified_omics_workflow)
#   <root>/_scripts/engines/...  (installed package)
.pal_candidates <- c(
  file.path(WF_ROOT, "scripts", "color_palettes.R"),
  file.path(SCRIPT_DIR, "color_palettes.R"),
  file.path(dirname(SCRIPT_DIR), "color_palettes.R"),
  file.path(WF_ROOT, "color_palettes.R")
)
.pal_file <- .pal_candidates[file.exists(.pal_candidates)][1]
if (is.na(.pal_file)) stop("找不到 color_palettes.R (searched: ", paste(.pal_candidates, collapse = ", "), ")")
source(.pal_file)

# ── Parse args ─────────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
parse_arg <- function(args, flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  if (idx + 1 > length(args)) return(TRUE)
  val <- args[idx + 1]
  if (grepl("^--", val)) return(TRUE)
  return(val)
}

GENE_EXPR_CSV   <- parse_arg(args, "--gene-expr", "")
META_ABUND_CSV  <- parse_arg(args, "--meta-abund", "")
METADATA_CSV    <- parse_arg(args, "--metadata", "")
FAMILY_MAP_CSV  <- parse_arg(args, "--family-map", "")
FAMILY_EXPR_CSV <- parse_arg(args, "--family-expr", "")
OUTPUT_DIR      <- parse_arg(args, "--output", "./pathway_figures")
PALETTE         <- parse_arg(args, "--palette", "nature")
THREADS         <- as.integer(parse_arg(args, "--threads", "4"))

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
fig_dir  <- file.path(OUTPUT_DIR, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

pal      <- get_palette(PALETTE)
theme_my <- get_theme(PALETTE)

message("═══ Pathway Developmental Figure Generator ═══")
message("Palette: ", PALETTE)
message("Output:  ", OUTPUT_DIR)

# ── Load data ──────────────────────────────────────────────────────────────
if (GENE_EXPR_CSV == "" || META_ABUND_CSV == "" || METADATA_CSV == "") {
  stop("Need --gene-expr, --meta-abund, --metadata")
}

gene_expr <- as.data.frame(read.csv(GENE_EXPR_CSV, row.names = 1, check.names = FALSE))
meta_abund <- as.data.frame(read.csv(META_ABUND_CSV, row.names = 1, check.names = FALSE))
metadata <- read.csv(METADATA_CSV, stringsAsFactors = FALSE)

stages <- sort(unique(metadata$TimePoint))
stage_labels <- paste0("Stage_", LETTERS[1:length(stages)])
n_stages <- length(stages)

message("Loaded: ", nrow(gene_expr), " genes x ", ncol(gene_expr), " samples")
message("         ", nrow(meta_abund), " metabolites x ", ncol(meta_abund), " samples")
message("Stages:  ", paste(stage_labels, collapse = ", "))

# ═══════════════════════════════════════════════════════════════════════════
# PATHWAY DATABASE — step-by-step with genes & metabolites
# ═══════════════════════════════════════════════════════════════════════════

PATHWAYS <- list(
  "Terpenoid_Backbone" = list(
    name_cn = "萜类骨架合成 (Terpenoid Backbone Biosynthesis)",
    name_en = "Terpenoid Backbone Biosynthesis",
    role = "提供所有萜类产物的碳骨架前体",
    steps = list(
      list(step = "S1", cn = "乙酰CoA→甲羟戊酸", en = "Acetyl-CoA→MVA",
           enzymes = c("ACAT","HMGS","HMGR"),
           metabolites = c("acetyl-CoA","HMG-CoA","mevalonate"),
           met_keywords = c("CoA","mevalonate","HMG")),
      list(step = "S2", cn = "甲羟戊酸→IPP/DMAPP", en = "MVA→IPP",
           enzymes = c("MVK","PMK","MVD","IDI"),
           metabolites = c("mevalonate","IPP","DMAPP"),
           met_keywords = c("mevalonate","IPP","pyrophosphate")),
      list(step = "S3", cn = "IPP→GPP (C10)", en = "IPP→GPP",
           enzymes = c("GPPS","GPS"),
           metabolites = c("IPP","DMAPP","GPP"),
           met_keywords = c("geranyl","GPP","pyrophosphate")),
      list(step = "S4", cn = "GPP+IPP→FPP (C15)", en = "GPP→FPP",
           enzymes = c("FPPS","FPS"),
           metabolites = c("GPP","IPP","FPP"),
           met_keywords = c("farnesyl","FPP","pyrophosphate")),
      list(step = "S5", cn = "FPP+IPP→GGPP (C20)", en = "FPP→GGPP",
           enzymes = c("GGPPS","GGPS"),
           metabolites = c("FPP","IPP","GGPP"),
           met_keywords = c("geranylgeranyl","GGPP")),
      list(step = "S6", cn = "2×FPP→氧化鲨烯 (C30)", en = "FPP→Squalene",
           enzymes = c("SQS","ERG9"),
           metabolites = c("FPP","squalene","2,3-oxidosqualene"),
           met_keywords = c("squalene","oxidosqualene")),
      list(step = "S7", cn = "氧化鲨烯→三萜骨架", en = "OS→Triterpene",
           enzymes = c("OSC","LSS","LAS1","CAS1","bAS","LUP1"),
           metabolites = c("2,3-oxidosqualene","lanosterol","cycloartenol","amyrin"),
           met_keywords = c("lanosterol","cycloartenol","amyrin","lupeol"))
    )
  ),

  "MAPK_Signaling" = list(
    name_cn = "MAPK信号通路 (MAPK Signaling Pathway)",
    name_en = "MAPK Signaling Pathway",
    role = "发育信号转导核心—调控菌丝融合和有性生殖",
    steps = list(
      list(step = "S1", cn = "膜受体→Ras激活", en = "Receptor→Ras-GTP",
           enzymes = c("RAS1","RAS2","CDC25"),
           metabolites = c("GTP","Ras-GTP"),
           met_keywords = c("GTP","Ras","nucleotide")),
      list(step = "S2", cn = "Ras→MAPKKK磷酸化", en = "Ras→Ste11-P",
           enzymes = c("STE11","STE20","CDC42"),
           metabolites = c("ATP","Ste11-P"),
           met_keywords = c("ATP","phosphate")),
      list(step = "S3", cn = "MAPK级联磷酸化", en = "Ste7→Fus3/Kss1",
           enzymes = c("STE7","FUS3","KSS1","PBS2","HOG1"),
           metabolites = c("ATP","Fus3-P","Kss1-P"),
           met_keywords = c("ATP","phosphate")),
      list(step = "S4", cn = "MAPK→转录因子激活", en = "MAPK→TF",
           enzymes = c("STE12","TEC1","DIG1","DIG2"),
           metabolites = c("Ste12-P","DNA"),
           met_keywords = c("phosphate","DNA")),
      list(step = "S5", cn = "转录因子→靶基因表达", en = "TF→Targets",
           enzymes = c("FUS1","AGA1","FIG1","FAR1"),
           metabolites = c("mRNA","protein"),
           met_keywords = c("mRNA","protein"))
    )
  ),

  "Autophagy" = list(
    name_cn = "自噬调控 (Autophagy Regulation)",
    name_en = "Autophagy Regulation",
    role = "发育转型期细胞重塑—孢子形成前降解冗余细胞器",
    steps = list(
      list(step = "S1", cn = "TOR感知营养→ATG1激活", en = "TOR→ATG1",
           enzymes = c("TOR1","TOR2","ATG1","ATG13"),
           metabolites = c("ATP","amino acids","Atg1-P"),
           met_keywords = c("ATP","amino","phosphate")),
      list(step = "S2", cn = "ATG1→吞噬泡形成", en = "ATG1→Phagophore",
           enzymes = c("ATG17","ATG29","ATG31"),
           metabolites = c("PI3P","phagophore"),
           met_keywords = c("phosphatidylinositol","PI3P")),
      list(step = "S3", cn = "PI3K→自噬体延伸", en = "PI3K→Autophagosome",
           enzymes = c("VPS34","ATG14","ATG6","VPS15"),
           metabolites = c("PI3P","autophagosome"),
           met_keywords = c("phosphatidylinositol","PI3P")),
      list(step = "S4", cn = "ATG8脂化→自噬体闭合", en = "ATG8→Closure",
           enzymes = c("ATG8","ATG3","ATG4","ATG7","ATG12","ATG5"),
           metabolites = c("ATG8-PE","PE","ubiquitin-like"),
           met_keywords = c("ATG8","ubiquitin","PE")),
      list(step = "S5", cn = "自噬体-液泡融合→降解", en = "Fusion→Degradation",
           enzymes = c("VAM3","VAM7","YPT7","MON1"),
           metabolites = c("amino acids","lipids","nucleotides"),
           met_keywords = c("amino","nucleotide","lipid"))
    )
  )
)

# ═══════════════════════════════════════════════════════════════════════════
# FUNCTION: Match genes to pathway steps
# ═══════════════════════════════════════════════════════════════════════════
match_genes_to_step <- function(enzyme_names, gene_expr, family_map = NULL) {
  matched <- character(0)
  for (enz in enzyme_names) {
    enz_l <- tolower(enz)
    # Try exact match
    hits <- grep(enz_l, tolower(rownames(gene_expr)), value = TRUE)
    if (length(hits) == 0 && !is.null(family_map)) {
      # Try family match
      fam_hits <- grep(enz_l, tolower(names(family_map)), value = TRUE)
      for (fh in fam_hits) {
        genes_in_fam <- family_map[[fh]]
        hits <- c(hits, intersect(genes_in_fam, rownames(gene_expr)))
      }
    }
    matched <- c(matched, head(hits, 3))
  }
  unique(matched)
}

match_metabs_to_step <- function(met_keywords, meta_abund) {
  matched <- character(0)
  for (kw in met_keywords) {
    hits <- grep(tolower(kw), tolower(rownames(meta_abund)), value = TRUE)
    matched <- c(matched, head(hits, 2))
  }
  unique(matched)
}

# ═══════════════════════════════════════════════════════════════════════════
# MAIN FIGURE GENERATOR: One pathway per page
# ═══════════════════════════════════════════════════════════════════════════

for (pw_key in names(PATHWAYS)) {
  pw <- PATHWAYS[[pw_key]]
  n_steps <- length(pw$steps)

  message("\nGenerating figure: ", pw$name_cn)

  # ── Collect matched genes & metabolites per step ──
  step_data <- lapply(seq_along(pw$steps), function(i) {
    s <- pw$steps[[i]]
    genes <- match_genes_to_step(s$enzymes, gene_expr)
    mets <- match_metabs_to_step(s$met_keywords, meta_abund)
    list(step = s$step, cn = s$cn, genes = genes, mets = mets, enzymes = s$enzymes)
  })

  # ── Build figure layout using patchwork ──
  pdf(file.path(fig_dir, paste0("Pathway_", pw_key, ".pdf")),
      width = 20, height = max(10, n_steps * 3))

  # Create a list of grobs for each step
  step_grobs <- list()

  for (i in seq_along(step_data)) {
    sd <- step_data[[i]]

    # ═══ Panel A: Step label ═══
    g_label <- textGrob(
      paste0("Step ", i, "\n", sd$cn),
      gp = gpar(fontsize = 10, fontface = "bold", col = pal[i]),
      just = "center"
    )

    # ═══ Panel B: Gene expression heatmap ═══
    g_heat <- NULL
    if (length(sd$genes) > 0) {
      gene_sub <- gene_expr[sd$genes, , drop = FALSE]
      # Z-score per gene
      gene_z <- t(scale(t(as.matrix(gene_sub))))
      gene_z[is.na(gene_z)] <- 0

      col_fun <- colorRamp2(c(-2, 0, 2), c(pal[4], "white", pal[1]))

      ht_gene <- Heatmap(gene_z,
        name = "Z-score",
        col = col_fun,
        cluster_rows = TRUE,
        cluster_columns = FALSE,
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_names_gp = gpar(fontsize = 7),
        column_names_gp = gpar(fontsize = 6),
        column_title = paste0("Genes (", length(sd$genes), ")"),
        column_title_gp = gpar(fontsize = 8, fontface = "bold"),
        heatmap_legend_param = list(direction = "horizontal", title_position = "topcenter"),
        width = unit(3, "inch"),
        height = unit(max(1.5, length(sd$genes) * 0.25), "inch")
      )
      g_heat <- grid.grabExpr(draw(ht_gene, merge_legend = TRUE))
    } else {
      g_heat <- textGrob("No matched\ngenes", gp = gpar(fontsize = 9, col = "grey60"))
    }

    # ═══ Panel C: Metabolite abundance heatmap ═══
    g_metab <- NULL
    if (length(sd$mets) > 0) {
      met_sub <- meta_abund[sd$mets, , drop = FALSE]
      met_z <- t(scale(t(as.matrix(met_sub))))
      met_z[is.na(met_z)] <- 0

      col_fun_met <- colorRamp2(c(-2, 0, 2), c("#3C5488", "white", "#E64B35"))

      ht_met <- Heatmap(met_z,
        name = "Z-score",
        col = col_fun_met,
        cluster_rows = TRUE,
        cluster_columns = FALSE,
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_names_gp = gpar(fontsize = 7),
        column_names_gp = gpar(fontsize = 6),
        column_title = paste0("Metabolites (", length(sd$mets), ")"),
        column_title_gp = gpar(fontsize = 8, fontface = "bold"),
        heatmap_legend_param = list(direction = "horizontal", title_position = "topcenter"),
        width = unit(3, "inch"),
        height = unit(max(1.5, length(sd$mets) * 0.25), "inch")
      )
      g_metab <- grid.grabExpr(draw(ht_met, merge_legend = TRUE))
    } else {
      g_metab <- textGrob(
        paste("Metabolites:\n", paste(sd$enzymes[1:3], collapse = ", ")),
        gp = gpar(fontsize = 7, col = "#8B4513")
      )
    }

    # ═══ Panel D: Stage activity bar ═══
    # Compute mean expression per stage
    stage_means <- sapply(stages, function(st) {
      cols <- grep(paste0("^", LETTERS[st+1], "-"), colnames(gene_expr), value = TRUE)
      if (length(sd$genes) > 0) {
        mean(rowMeans(as.matrix(gene_expr[sd$genes, cols, drop = FALSE]), na.rm = TRUE))
      } else { 0 }
    })

    stage_df <- data.frame(
      Stage = stage_labels,
      Activity = stage_means,
      stringsAsFactors = FALSE
    )

    g_bar <- ggplot(stage_df, aes(x = Stage, y = Activity, fill = Stage)) +
      geom_col(width = 0.6, alpha = 0.85) +
      scale_fill_manual(values = pal[1:n_stages]) +
      labs(title = paste0("Step ", i, " Activity"),
           y = "Mean Expression") +
      theme_my() +
      theme(legend.position = "none",
            axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
            plot.title = element_text(size = 10, face = "bold", colour = pal[i]))

    # ── Arrange panels per step: [Label | Heatmap-Genes | Heatmap-Metabs | Bar] ──
    g_step <- arrangeGrob(
      g_label, g_heat, g_metab, ggplotGrob(g_bar),
      ncol = 4,
      widths = unit(c(0.12, 0.35, 0.35, 0.18), "npc")
    )

    step_grobs[[i]] <- g_step
  }

  # ── Compose all steps vertically ──
  # Add title
  title_grob <- textGrob(
    paste0(pw$name_cn, "\n", pw$role),
    gp = gpar(fontsize = 16, fontface = "bold", col = pal[1]),
    just = "center"
  )

  # Arrange all steps
  all_steps <- do.call(arrangeGrob, c(step_grobs, list(ncol = 1)))

  final_grob <- arrangeGrob(
    title_grob, all_steps,
    ncol = 1,
    heights = unit(c(0.06, 0.94), "npc")
  )

  grid.draw(final_grob)
  dev.off()

  message("  ✓ ", file.path(fig_dir, paste0("Pathway_", pw_key, ".pdf")))
}

# ═══════════════════════════════════════════════════════════════════════════
# SUMMARY FIGURE: Pathway cascade overview
# ═══════════════════════════════════════════════════════════════════════════

message("\nGenerating cascade overview...")

# Compute per-pathway activity time series
pw_activity <- do.call(rbind, lapply(names(PATHWAYS), function(pw_key) {
  pw <- PATHWAYS[[pw_key]]
  stage_vals <- sapply(stages, function(st) {
    cols <- grep(paste0("^", LETTERS[st+1], "-"), colnames(gene_expr), value = TRUE)
    all_genes <- unique(unlist(lapply(pw$steps, function(s) {
      match_genes_to_step(s$enzymes, gene_expr)
    })))
    if (length(all_genes) > 0) {
      mean(rowMeans(as.matrix(gene_expr[all_genes, cols, drop = FALSE]), na.rm = TRUE))
    } else { 0 }
  })
  data.frame(
    Pathway = pw$name_cn,
    Stage = stage_labels,
    Activity = stage_vals,
    stringsAsFactors = FALSE
  )
}))

# Normalize per pathway
pw_activity <- pw_activity %>%
  group_by(Pathway) %>%
  mutate(Activity_z = scale(Activity)) %>%
  ungroup()

p_cascade <- ggplot(pw_activity, aes(x = Stage, y = Activity_z,
                                       color = Pathway, group = Pathway)) +
  geom_line(linewidth = 1.5, alpha = 0.9) +
  geom_point(size = 3.5, alpha = 0.9) +
  scale_color_manual(values = pal[1:length(PATHWAYS)]) +
  labs(title = "Developmental Pathway Cascade Overview",
       subtitle = "Z-score normalized pathway activity across developmental stages",
       x = "Developmental Stage", y = "Pathway Activity (Z-score)",
       color = "Pathway") +
  theme_my() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 8),
        plot.title = element_text(size = 15, face = "bold", colour = pal[1]),
        plot.subtitle = element_text(size = 10, colour = "grey40"))

ggsave(file.path(fig_dir, "Pathway_Cascade_Overview.pdf"),
       p_cascade, width = 12, height = 7, device = "pdf")

message("  ✓ Cascade overview saved")

# ═══════════════════════════════════════════════════════════════════════════
# FINAL SUMMARY
# ═══════════════════════════════════════════════════════════════════════════
message("\n═══ Pathway Figure Generation Complete ═══")
message("Output directory: ", fig_dir)
message("Files generated:")
for (f in list.files(fig_dir, pattern = "\\.pdf$")) {
  message("  - ", f)
}
