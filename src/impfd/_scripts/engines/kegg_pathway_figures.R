#!/usr/bin/env Rscript
###############################################################################
#  KEGG Full-Step Pathway Figures — ggplot2 + ComplexHeatmap
#  Environment: conda analysis environment (R 4.3.3)
###############################################################################
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(tibble)
  library(patchwork); library(ComplexHeatmap); library(circlize)
  library(grid); library(gridExtra); library(viridis)
  library(RColorBrewer); library(scales)
})

# ── Nature-inspired academic palette ──
nature_pal <- c("#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F",
                "#8491B4","#91D1C2","#DC0000","#7E6148","#B09C85",
                "#D4AC0D","#5D6D7E","#2ECC71","#E67E22","#1ABC9C")

# ── Parse args ──
args <- commandArgs(trailingOnly = TRUE)
parse_arg <- function(args, flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  val <- args[idx + 1]
  if (grepl("^--", val)) return(TRUE)
  return(val)
}

GENE_CSV  <- parse_arg(args, "--gene-expr", "real_data/gene-matrix.csv")
META_CSV  <- parse_arg(args, "--meta-abund", "real_data/meta-matrix.csv")
METADATA  <- parse_arg(args, "--metadata", "real_data/metadata.csv")
EGGNOG    <- parse_arg(args, "--eggnog", "")
OUT_DIR   <- parse_arg(args, "--output", "./kegg_R_figures")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
fig_dir <- file.path(OUT_DIR, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cat("═══ KEGG Pathway Publication Figures (R/ggplot2) ═══\n")
cat("Gene expr:", GENE_CSV, "\n")
cat("Meta abund:", META_CSV, "\n")
cat("Output:", fig_dir, "\n")

# ── Load data ──
gene_expr <- read.csv(GENE_CSV, row.names = 1, check.names = FALSE)
meta_abund <- read.csv(META_CSV, row.names = 1, check.names = FALSE)
metadata <- read.csv(METADATA, stringsAsFactors = FALSE)
stages <- sort(unique(metadata$TimePoint))
stage_letters <- LETTERS[stages + 1]
stage_labels <- stage_letters

cat(sprintf("Loaded: %d genes × %d mets | Stages: %s\n",
    nrow(gene_expr), nrow(meta_abund), paste(stage_labels, collapse=" ")))

# ── Load eggNOG KO annotations ──
ko_to_gene <- list()
if (EGGNOG != "" && file.exists(EGGNOG)) {
  lines <- readLines(EGGNOG)
  for (line in lines) {
    if (grepl("^#", line)) next
    parts <- strsplit(line, "\t")[[1]]
    if (length(parts) < 2) next
    gid <- strsplit(parts[1], "\\.")[[1]][1]
    for (p in parts) {
      if (grepl("^ko:", p)) {
        ko <- sub("ko:", "", p)
        ko_to_gene[[ko]] <- c(ko_to_gene[[ko]], gid)
      }
    }
  }
}
cat(sprintf("KO→Gene mappings: %d KOs\n", length(ko_to_gene)))

# ═══════════════════════════════════════════════════════════════════════
# KEGG PATHWAY DEFINITIONS
# ═══════════════════════════════════════════════════════════════════════
KEGG_PATHWAYS <- list(
  "Glycolysis" = list(
    name = "Glycolysis / Gluconeogenesis",
    steps = list(
      list("Glucose→G6P",      c("K00844","K00845"), c("glucose","ATP"), c("G6P","ADP")),
      list("G6P→F6P",           c("K01810"), c("G6P"), c("F6P")),
      list("F6P→F1,6BP",       c("K00850"), c("F6P","ATP"), c("F1,6BP","ADP")),
      list("F1,6BP→G3P+DHAP",  c("K01623","K01624"), c("F1,6BP"), c("G3P","DHAP")),
      list("G3P→1,3BPG",      c("K00134"), c("G3P","NAD+"), c("1,3BPG","NADH")),
      list("1,3BPG→3PG",      c("K00927"), c("1,3BPG","ADP"), c("3PG","ATP")),
      list("3PG→PEP",          c("K01834","K01689"), c("3PG"), c("PEP","H2O")),
      list("PEP→Pyruvate",     c("K00873"), c("PEP","ADP"), c("pyruvate","ATP")),
      list("Pyruvate→AcetylCoA", c("K00161","K00162"), c("pyruvate","NAD+"), c("acetyl-CoA","NADH"))
    )
  ),
  "TCA" = list(
    name = "Citrate Cycle (TCA Cycle)",
    steps = list(
      list("AcCoA+OAA→Citrate", c("K01647"), c("acetyl-CoA","oxaloacetate"), c("citrate")),
      list("Citrate→Isocitrate", c("K01681"), c("citrate"), c("isocitrate")),
      list("Isocitrate→αKG",    c("K00031"), c("isocitrate","NAD+"), c("α-ketoglutarate","NADH")),
      list("αKG→SuccinylCoA",  c("K00164","K00658"), c("αKG","NAD+"), c("succinyl-CoA","NADH")),
      list("SuccCoA→Succinate", c("K01899","K01900"), c("succinyl-CoA"), c("succinate","GTP")),
      list("Succinate→Fumarate", c("K00234","K00235","K00236"), c("succinate"), c("fumarate")),
      list("Fumarate→Malate",   c("K01676"), c("fumarate","H2O"), c("malate")),
      list("Malate→OAA",       c("K00024"), c("malate","NAD+"), c("oxaloacetate","NADH"))
    )
  ),
  "Terpenoid" = list(
    name = "Terpenoid Backbone Biosynthesis",
    steps = list(
      list("AcCoA→MVA",          c("K00626","K00054","K00021","K05906"), c("acetyl-CoA"), c("mevalonate")),
      list("MVA→IPP/DMAPP",      c("K00869","K00938","K01597","K01823"), c("mevalonate","ATP"), c("IPP","DMAPP")),
      list("IPP→GPP (C10)",      c("K00787","K14066"), c("IPP","DMAPP"), c("GPP")),
      list("GPP→FPP (C15)",      c("K00787","K00804"), c("GPP","IPP"), c("FPP")),
      list("FPP→GGPP (C20)",     c("K00804"), c("FPP","IPP"), c("GGPP")),
      list("2×FPP→Squalene",     c("K00801"), c("FPP"), c("squalene","NADPH")),
      list("Squalene→2,3-OS",    c("K00511"), c("squalene","O2"), c("2,3-oxidosqualene")),
      list("OS→Triterpene",      c("K01852"), c("2,3-oxidosqualene"), c("lanosterol/cycloartenol"))
    )
  ),
  "Steroid" = list(
    name = "Steroid Biosynthesis (Ergosterol)",
    steps = list(
      list("AcCoA→Lanosterol",   c("K00604","K00801","K01852","K05906"), c("acetyl-CoA"), c("lanosterol")),
      list("Lanost→Zymosterol",  c("K05917","K09829","K09830","K09831","K09832"), c("lanosterol","NADPH","O2"), c("zymosterol")),
      list("Zymost→Ergosterol",  c("K09833","K09834","K00227","K07750","K09835","K09836"), c("zymosterol"), c("ergosterol"))
    )
  ),
  "MAPK" = list(
    name = "MAPK Signaling Pathway",
    steps = list(
      list("Receptor→Gα-GTP",   c("K04630","K07827","K07976"), c("signal","GTP"), c("Gα-GTP")),
      list("Gα→Ste20 (PAK)",    c("K04409","K12849"), c("Gα-GTP"), c("Ste20-P")),
      list("Ste20→Ste11 (MKKK)", c("K04415"), c("Ste20-P","ATP"), c("Ste11-P")),
      list("Ste11→Ste7 (MKK)",   c("K04412"), c("Ste11-P","ATP"), c("Ste7-P")),
      list("Ste7→Fus3/Kss1",     c("K04371","K04407"), c("Ste7-P","ATP"), c("Fus3-P")),
      list("MAPK→Ste12 (TF)",    c("K11217","K06200"), c("Fus3-P"), c("Ste12-P")),
      list("TF→Target genes",    c("K07913","K12732","K12733","K12734"), c("Ste12-P"), c("mating/pheromone genes"))
    )
  ),
  "CellCycle" = list(
    name = "Cell Cycle",
    steps = list(
      list("G1→S transition",    c("K04563","K06653","K06652"), c("G1 cyclin/CDK"), c("S-phase entry")),
      list("S: DNA replication",  c("K02327","K02328","K02683"), c("origin","ATP"), c("replicated DNA")),
      list("G2→M transition",    c("K05869","K05871","K02214"), c("G2 cyclin/CDK"), c("mitotic entry")),
      list("M: Chromosome seg",   c("K06638","K06639","K06643"), c("chromatids","ATP"), c("segregated")),
      list("Cytokinesis",         c("K06660","K06661","K06663"), c("actomyosin ring"), c("2 daughter cells"))
    )
  ),
  "Autophagy" = list(
    name = "Autophagy Regulation",
    steps = list(
      list("TOR→ATG1 activation", c("K07203","K08269","K08330"), c("nutrients,TOR"), c("ATG1 active")),
      list("ATG1→Phagophore",     c("K08332","K08333","K08334"), c("PI"), c("phagophore")),
      list("PI3K→Autophagosome", c("K00914","K08336","K08337"), c("PI3P"), c("autophagosome")),
      list("ATG8→Closure",        c("K08341","K08342","K08343","K08344"), c("ATG8","PE"), c("closed AP")),
      list("Fusion→Degradation",  c("K08346","K08347","K08058"), c("autophagosome","vacuole"), c("amino acids"))
    )
  )
)

# ═══════════════════════════════════════════════════════════════════════
# Helper: get genes & metabolites for a step
# ═══════════════════════════════════════════════════════════════════════
get_genes_for_step <- function(ko_list) {
  genes <- unique(unlist(lapply(ko_list, function(ko) ko_to_gene[[ko]])))
  intersect(genes, rownames(gene_expr))
}

get_mets_for_step <- function(keywords) {
  mets <- character(0)
  for (kw in keywords) {
    hits <- grep(tolower(kw), tolower(rownames(meta_abund)), value = TRUE)
    mets <- c(mets, head(hits, 1))
  }
  unique(mets)
}

# ═══════════════════════════════════════════════════════════════════════
# Generate one pathway figure
# ═══════════════════════════════════════════════════════════════════════
generate_pathway_figure <- function(pw_key, pw_data) {
  cat(sprintf("\n  %s: %s\n", pw_key, pw_data$name))

  # Collect valid steps
  valid_steps <- list()
  for (step in pw_data$steps) {
    step_name <- step[[1]]; ko_list <- step[[2]]
    substrates <- step[[3]]; products <- step[[4]]

    genes <- get_genes_for_step(ko_list)
    all_kw <- c(substrates, products)
    mets <- get_mets_for_step(all_kw)

    if (length(genes) > 0 || length(mets) > 0) {
      valid_steps[[length(valid_steps) + 1]] <- list(
        name = step_name, genes = genes, mets = mets,
        substrates = substrates, products = products, kos = ko_list
      )
    }
  }

  n <- length(valid_steps)
  if (n < 2) { cat(sprintf("    Only %d steps with data, skip\n", n)); return(invisible(NULL)) }
  cat(sprintf("    %d steps with mapped genes/metabolites\n", n))

  pdf(file.path(fig_dir, paste0("KEGG_", pw_key, ".pdf")),
      width = 22, height = max(8, n * 2.6))

  # Create step grobs
  step_grobs <- list()

  for (i in seq_len(n)) {
    s <- valid_steps[[i]]
    col <- nature_pal[(i - 1) %% length(nature_pal) + 1]

    # ── A: Step label ──
    grob_label <- textGrob(
      paste0("Step ", i, "\n", s$name),
      gp = gpar(fontsize = 9, fontface = "bold", col = col),
      just = "center"
    )

    # ── B: Reaction equation + KO ──
    eq_text <- paste0(
      paste(s$substrates[1:min(2, length(s$substrates))], collapse = " + "),
      "\n  ↓  \n",
      paste(s$products[1:min(2, length(s$products))], collapse = " + ")
    )
    grob_eq <- textGrob(eq_text,
      gp = gpar(fontsize = 6.5, col = "#333333", lineheight = 1.3),
      just = "center"
    )

    # ── C: Gene expression heatmap ──
    grob_gene <- NULL
    if (length(s$genes) > 0) {
      gd <- gene_expr[s$genes, , drop = FALSE]
      gz <- t(scale(t(as.matrix(gd))))
      gz[is.na(gz)] <- 0
      col_fun <- colorRamp2(c(-2, 0, 2), c("#3C5488", "#FFFFFF", "#E64B35"))

      ht <- Heatmap(gz,
        name = "Z", col = col_fun,
        cluster_rows = TRUE, cluster_columns = FALSE,
        show_row_names = TRUE, show_column_names = TRUE,
        row_names_gp = gpar(fontsize = 6),
        column_names_gp = gpar(fontsize = 6),
        row_title = paste0(length(s$genes), " genes"),
        row_title_gp = gpar(fontsize = 7, fontface = "bold"),
        heatmap_legend_param = list(direction = "horizontal",
          title_position = "topcenter", title_gp = gpar(fontsize = 7)),
        width = unit(2.8, "inch"),
        height = unit(max(1.2, nrow(gd) * 0.22), "inch"))
      grob_gene <- grid.grabExpr(draw(ht, merge_legend = TRUE))
    }
    if (is.null(grob_gene)) {
      grob_gene <- textGrob("No mapped genes",
        gp = gpar(fontsize = 8, col = "grey60"))
    }

    # ── D: Metabolite abundance heatmap ──
    grob_met <- NULL
    if (length(s$mets) > 0) {
      md <- meta_abund[s$mets, , drop = FALSE]
      mz <- t(scale(t(as.matrix(md))))
      mz[is.na(mz)] <- 0
      col_fun2 <- colorRamp2(c(-2, 0, 2), c("#00A087", "#FFFFFF", "#DC0000"))

      ht2 <- Heatmap(mz,
        name = "Z", col = col_fun2,
        cluster_rows = TRUE, cluster_columns = FALSE,
        show_row_names = TRUE, show_column_names = TRUE,
        row_names_gp = gpar(fontsize = 6),
        column_names_gp = gpar(fontsize = 6),
        row_title = paste0(length(s$mets), " metabolites"),
        row_title_gp = gpar(fontsize = 7, fontface = "bold"),
        heatmap_legend_param = list(direction = "horizontal",
          title_position = "topcenter", title_gp = gpar(fontsize = 7)),
        width = unit(2.8, "inch"),
        height = unit(max(1.2, nrow(md) * 0.22), "inch"))
      grob_met <- grid.grabExpr(draw(ht2, merge_legend = TRUE))
    }
    if (is.null(grob_met)) {
      grob_met <- textGrob("No mapped\nmetabolites",
        gp = gpar(fontsize = 8, col = "grey60"))
    }

    # ── E: Stage activity bar ──
    stage_means <- sapply(stage_letters, function(sl) {
      cols <- grep(paste0("^", sl, "-"), colnames(gene_expr), value = TRUE)
      if (length(s$genes) > 0) {
        mean(as.matrix(gene_expr[s$genes, cols, drop = FALSE]), na.rm = TRUE)
      } else 0
    })
    df_bar <- data.frame(Stage = factor(stage_labels, levels = stage_labels),
                         Activity = stage_means)
    p_bar <- ggplot(df_bar, aes(x = Stage, y = Activity, fill = Stage)) +
      geom_col(width = 0.65, alpha = 0.9) +
      scale_fill_manual(values = nature_pal[1:length(stage_labels)]) +
      labs(title = "Activity", y = "Mean expr.") +
      theme_minimal(base_size = 9) +
      theme(legend.position = "none",
            plot.title = element_text(size = 9, face = "bold", colour = col),
            axis.text.x = element_text(size = 7, angle = 30, hjust = 1),
            axis.text.y = element_text(size = 6),
            panel.grid.major = element_line(colour = "grey92"),
            panel.grid.minor = element_blank())
    grob_bar <- ggplotGrob(p_bar)

    # ── Compose step row ──
    g_step <- arrangeGrob(grob_label, grob_eq, grob_gene, grob_met, grob_bar,
                          ncol = 5,
                          widths = unit(c(0.10, 0.13, 0.32, 0.28, 0.17), "npc"))
    step_grobs[[i]] <- g_step
  }

  # ── Compose all steps ──
  title_grob <- textGrob(
    pw_data$name,
    gp = gpar(fontsize = 15, fontface = "bold", col = nature_pal[1])
  )

  all_steps <- do.call(arrangeGrob, c(step_grobs, list(ncol = 1)))
  final <- arrangeGrob(title_grob, all_steps, ncol = 1,
                       heights = unit(c(0.04, 0.96), "npc"))
  grid.draw(final)
  dev.off()
  invisible(TRUE)
}

# ═══════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════
cat("\n═══ Generating pathway figures (R/ggplot2) ═══\n")
n_done <- 0
for (pw_key in names(KEGG_PATHWAYS)) {
  ok <- generate_pathway_figure(pw_key, KEGG_PATHWAYS[[pw_key]])
  if (!is.null(ok)) n_done <- n_done + 1
}

# ── Cascade overview ──
cat("\nGenerating cascade overview...\n")
cascade_data <- do.call(rbind, lapply(names(KEGG_PATHWAYS), function(pw_key) {
  pw <- KEGG_PATHWAYS[[pw_key]]
  all_genes <- unique(unlist(lapply(pw$steps, function(s) get_genes_for_step(s[[2]]))))

  do.call(rbind, lapply(seq_along(stage_letters), function(i) {
    sl <- stage_letters[i]
    cols <- grep(paste0("^", sl, "-"), colnames(gene_expr), value = TRUE)
    act <- if (length(all_genes) > 0) {
      mean(as.matrix(gene_expr[all_genes, cols, drop = FALSE]), na.rm = TRUE)
    } else 0
    data.frame(Pathway = pw$name, Stage = stage_labels[i],
               Activity = act, stringsAsFactors = FALSE)
  }))
}))

# Normalize per pathway
cascade_data <- cascade_data %>%
  group_by(Pathway) %>%
  mutate(ActivityZ = scale(Activity)) %>%
  ungroup()

p_cascade <- ggplot(cascade_data, aes(x = Stage, y = ActivityZ,
                                       color = Pathway, group = Pathway)) +
  geom_line(linewidth = 1.4, alpha = 0.9) +
  geom_point(size = 3.5, alpha = 0.9) +
  scale_color_manual(values = nature_pal[1:length(KEGG_PATHWAYS)]) +
  labs(title = "KEGG Pathway Developmental Cascade",
       subtitle = "Z-score normalized pathway activity across developmental stages",
       x = "Developmental Stage", y = "Pathway Activity (Z-score)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 8),
        legend.title = element_blank(),
        plot.title = element_text(size = 16, face = "bold", colour = nature_pal[1]),
        plot.subtitle = element_text(size = 10, colour = "grey40"),
        panel.grid.major = element_line(colour = "grey92"),
        panel.grid.minor = element_blank())

ggsave(file.path(fig_dir, "KEGG_Cascade_Overview.pdf"), p_cascade,
       width = 12, height = 7, device = "pdf")

cat(sprintf("\n═══ Done: %d pathway figures + cascade ═══\n", n_done))
cat(sprintf("Output: %s\n", fig_dir))
for (f in list.files(fig_dir, pattern = "\\.pdf$")) {
  cat(sprintf("  - %s (%.0f KB)\n", f, file.info(file.path(fig_dir, f))$size/1024))
}
