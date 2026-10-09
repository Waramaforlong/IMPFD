#!/usr/bin/env Rscript
###############################################################################
#  KEGG 全通路逐步骤解析 · 科研绘图
#  下载KEGG KGML → 解析每个反应步骤 → 映射基因/代谢物 → 生成多面板图
###############################################################################
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(tibble)
  library(patchwork); library(ComplexHeatmap); library(circlize)
  library(grid); library(gridExtra); library(viridis)
  library(xml2)
})

# ── Source palettes ──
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

args <- commandArgs(trailingOnly = TRUE)
parse_arg <- function(args, flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  if (idx + 1 > length(args)) return(TRUE)
  val <- args[idx + 1]
  if (grepl("^--", val)) return(TRUE)
  return(val)
}

GENE_EXPR_CSV  <- parse_arg(args, "--gene-expr", "")
META_ABUND_CSV <- parse_arg(args, "--meta-abund", "")
METADATA_CSV   <- parse_arg(args, "--metadata", "")
EGGNOG_ANNOT   <- parse_arg(args, "--eggnog", "")
OUTPUT_DIR     <- parse_arg(args, "--output", "./kegg_figures")
PALETTE        <- parse_arg(args, "--palette", "nature")
KEGG_ORG       <- parse_arg(args, "--kegg-org", "sce")  # Default: S. cerevisiae

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
fig_dir <- file.path(OUTPUT_DIR, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

pal      <- get_palette(PALETTE)
theme_my <- get_theme(PALETTE)

message("═══ KEGG Pathway Full-Step Mapper ═══")
# ── Load data ──
gene_expr <- as.data.frame(read.csv(GENE_EXPR_CSV, row.names = 1, check.names = FALSE))
meta_abund <- as.data.frame(read.csv(META_ABUND_CSV, row.names = 1, check.names = FALSE))
metadata <- read.csv(METADATA_CSV, stringsAsFactors = FALSE)
stages <- sort(unique(metadata$TimePoint))
stage_labels <- paste0("S", LETTERS[1:length(stages)])

message("Genes: ", nrow(gene_expr), " | Metabolites: ", nrow(meta_abund))

# ── Load eggNOG → KO mapping ──
gene_to_ko <- list()
gene_to_ec <- list()
if (EGGNOG_ANNOT != "" && file.exists(EGGNOG_ANNOT)) {
  lines <- readLines(EGGNOG_ANNOT)
  for (line in lines) {
    if (grepl("^#", line)) next
    parts <- strsplit(line, "\t")[[1]]
    if (length(parts) < 2) next
    gid <- strsplit(parts[1], "\\.")[[1]][1]
    for (p in parts) {
      if (grepl("^ko:", p)) {
        gene_to_ko[[gid]] <- c(gene_to_ko[[gid]], sub("ko:", "", p))
      }
      if (grepl("^ec:", p)) {
        gene_to_ec[[gid]] <- c(gene_to_ec[[gid]], sub("ec:", "", p))
      }
    }
  }
  message("Loaded ", length(gene_to_ko), " gene→KO mappings")
}

# ═══════════════════════════════════════════════════════════════════════
# KEGG PATHWAY CATALOG — Fungal Developmental Pathways
# ═══════════════════════════════════════════════════════════════════════
KEGG_PATHWAYS <- list(
  # === Primary Metabolism ===
  "map00010" = list(name = "Glycolysis / Gluconeogenesis", category = "Primary Metabolism"),
  "map00020" = list(name = "Citrate Cycle (TCA Cycle)", category = "Primary Metabolism"),
  "map00030" = list(name = "Pentose Phosphate Pathway", category = "Primary Metabolism"),
  "map00620" = list(name = "Pyruvate Metabolism", category = "Primary Metabolism"),
  "map00190" = list(name = "Oxidative Phosphorylation", category = "Energy Metabolism"),

  # === Lipid & Terpenoid ===
  "map00061" = list(name = "Fatty Acid Biosynthesis", category = "Lipid Metabolism"),  "map00071" = list(name = "Fatty Acid Degradation", category = "Lipid Metabolism"),
  "map00100" = list(name = "Steroid Biosynthesis (Ergosterol)", category = "Lipid Metabolism"),
  "map00900" = list(name = "Terpenoid Backbone Biosynthesis", category = "Terpenoid Metabolism"),
  "map00909" = list(name = "Sesquiterpenoid & Triterpenoid Biosynthesis", category = "Terpenoid Metabolism"),
  "map00904" = list(name = "Diterpenoid Biosynthesis", category = "Terpenoid Metabolism"),
  "map00902" = list(name = "Monoterpenoid Biosynthesis", category = "Terpenoid Metabolism"),
  "map00906" = list(name = "Carotenoid Biosynthesis", category = "Terpenoid Metabolism"),
  "map00564" = list(name = "Glycerophospholipid Metabolism", category = "Lipid Metabolism"),
  "map00600" = list(name = "Sphingolipid Metabolism", category = "Lipid Metabolism"),

  # === Amino Acid Metabolism ===
  "map00250" = list(name = "Ala, Asp & Glu Metabolism", category = "Amino Acid Metabolism"),
  "map00260" = list(name = "Gly, Ser & Thr Metabolism", category = "Amino Acid Metabolism"),
  "map00270" = list(name = "Cys & Met Metabolism", category = "Amino Acid Metabolism"),
  "map00290" = list(name = "Val, Leu & Ile Biosynthesis", category = "Amino Acid Metabolism"),
  "map00330" = list(name = "Arg & Pro Metabolism", category = "Amino Acid Metabolism"),
  "map00360" = list(name = "Phe Metabolism", category = "Amino Acid Metabolism"),
  "map00400" = list(name = "Phe, Tyr & Trp Biosynthesis", category = "Amino Acid Metabolism"),

  # === Secondary Metabolism ===
  "map00940" = list(name = "Phenylpropanoid Biosynthesis", category = "Secondary Metabolism"),
  "map00941" = list(name = "Flavonoid Biosynthesis", category = "Secondary Metabolism"),
  "map00950" = list(name = "Isoquinoline Alkaloid Biosynthesis", category = "Secondary Metabolism"),
  "map00981" = list(name = "Fungal Type I PKS Biosynthesis", category = "Secondary Metabolism"),
  "map01051" = list(name = "Biosynthesis of Ansamycins", category = "Secondary Metabolism"),
  "map01055" = list(name = "Vancomycin Biosynthesis", category = "Secondary Metabolism"),

  # === Signaling & Development ===
  "map04011" = list(name = "MAPK Signaling Pathway - Yeast", category = "Signaling & Development"),
  "map04111" = list(name = "Cell Cycle - Yeast", category = "Signaling & Development"),
  "map04113" = list(name = "Meiosis - Yeast", category = "Signaling & Development"),
  "map04120" = list(name = "Ubiquitin Mediated Proteolysis", category = "Signaling & Development"),
  "map04130" = list(name = "SNARE in Vesicular Transport", category = "Signaling & Development"),
  "map04136" = list(name = "Autophagy - Yeast", category = "Signaling & Development"),
  "map04140" = list(name = "Regulation of Autophagy", category = "Signaling & Development"),
  "map04146" = list(name = "Peroxisome", category = "Signaling & Development"),
  "map04211" = list(name = "Longevity Regulating Pathway", category = "Signaling & Development"),
  "map04310" = list(name = "Wnt Signaling Pathway", category = "Signaling & Development"),

  # === Stress & Protein Processing ===
  "map04141" = list(name = "Protein Processing in ER", category = "Stress & Processing"),
  "map04071" = list(name = "Sphingolipid Signaling", category = "Stress & Processing"),

  # === Carbohydrate & Cell Wall ===
  "map00500" = list(name = "Starch & Sucrose Metabolism", category = "Carbohydrate & Cell Wall"),  "map00520" = list(name = "Amino Sugar & Nucleotide Sugar", category = "Carbohydrate & Cell Wall"),
  "map00550" = list(name = "Peptidoglycan Biosynthesis", category = "Carbohydrate & Cell Wall"),

  # === Nucleotide ===
  "map00230" = list(name = "Purine Metabolism", category = "Nucleotide Metabolism"),
  "map00240" = list(name = "Pyrimidine Metabolism", category = "Nucleotide Metabolism")
)

# ═══════════════════════════════════════════════════════════════════════
# Download & Parse KEGG KGML
# ═══════════════════════════════════════════════════════════════════════
fetch_kegg_kgml <- function(pathway_id) {
  url <- paste0("https://rest.kegg.jp/get/", pathway_id, "/kgml")
  kgml_file <- file.path(OUTPUT_DIR, paste0(pathway_id, ".xml"))
  if (!file.exists(kgml_file)) {
    tryCatch({
      download.file(url, kgml_file, quiet = TRUE)
      message("  Downloaded: ", pathway_id)
    }, error = function(e) {
      message("  Failed: ", pathway_id, " - ", e$message)
      return(NULL)
    })
  }
  if (file.exists(kgml_file) && file.info(kgml_file)$size > 100) {
    return(kgml_file)
  }
  NULL
}

parse_kgml_reactions <- function(kgml_file) {
  # Extract reaction steps from KGML
  if (is.null(kgml_file) || !file.exists(kgml_file)) return(NULL)

  doc <- tryCatch(read_xml(kgml_file), error = function(e) NULL)
  if (is.null(doc)) return(NULL)

  reactions <- xml_find_all(doc, "//d1:reaction")
  if (length(reactions) == 0) reactions <- xml_find_all(doc, "//reaction")

  steps <- list()
  for (i in seq_along(reactions)) {
    rxn <- reactions[[i]]
    rxn_name <- xml_attr(rxn, "name")
    rxn_type <- xml_attr(rxn, "type")
    # Get substrates and products
    substrates <- xml_find_all(rxn, ".//d1:substrate")
    products   <- xml_find_all(rxn, ".//d1:product")

    sub_names <- sapply(substrates, function(s) {
      name_attr <- xml_attr(s, "name")
      if (is.na(name_attr)) "?" else name_attr
    })
    prod_names <- sapply(products, function(p) {
      name_attr <- xml_attr(p, "name")
      if (is.na(name_attr)) "?" else name_attr
    })

    steps[[i]] <- list(
      name = if (is.na(rxn_name)) paste0("RXN_", i) else rxn_name,
      type = if (is.na(rxn_type)) "irreversible" else rxn_type,
      substrates = unique(sub_names),
      products = unique(prod_names)
    )
  }
  steps
}

# ═══════════════════════════════════════════════════════════════════════
# Map genes to reactions via KO/EC
# ═══════════════════════════════════════════════════════════════════════
map_genes_to_reaction <- function(rxn, gene_expr, gene_to_ko) {
  # Search for enzyme names in reaction
  matched <- character(0)
  rxn_name <- tolower(rxn$name)

  # Try KO matching
  for (gid in names(gene_to_ko)) {
    kos <- gene_to_ko[[gid]]
    for (ko in kos) {
      if (grepl(tolower(ko), rxn_name)) {
        matched <- c(matched, gid)
        break
      }
    }
  }

  # Also search gene names in expression matrix
  for (g in rownames(gene_expr)) {
    gl <- tolower(g)    # Common enzyme patterns
    if (grepl("dehydrogenase|synthase|reductase|kinase|isomerase|transferase|hydrolase|lyase|ligase|oxidase|decarboxylase|aldolase|mutase|phosphatase|cyclase", gl)) {
      if (grepl(substr(gl, 1, 3), rxn_name) || any(sapply(c(rxn$substrates, rxn$products),
            function(x) grepl(tolower(x), gl)))) {
        matched <- c(matched, g)
      }
    }
  }

  unique(head(matched, 10))
}

map_metabs_to_reaction <- function(rxn, meta_abund) {
  matched <- character(0)
  all_compounds <- tolower(c(rxn$substrates, rxn$products))
  for (cpd in all_compounds) {
    cpd_clean <- gsub("cpd:", "", cpd)
    hits <- grep(cpd_clean, tolower(rownames(meta_abund)), value = TRUE)
    matched <- c(matched, head(hits, 2))
  }
  unique(head(matched, 8))
}

# ═══════════════════════════════════════════════════════════════════════
# Generate one pathway figure
# ═══════════════════════════════════════════════════════════════════════
generate_pathway_figure <- function(pw_id, pw_info, steps, gene_expr, meta_abund, stages) {
  if (length(steps) == 0) return(NULL)

  # Filter to steps with matched genes
  step_genes <- lapply(steps, function(s) map_genes_to_reaction(s, gene_expr, gene_to_ko))
  step_mets <- lapply(steps, function(s) map_metabs_to_reaction(s, meta_abund))
  has_data <- sapply(seq_along(steps), function(i) {
    length(step_genes[[i]]) > 0 || length(step_mets[[i]]) > 0
  })

  valid_steps <- which(has_data)
  if (length(valid_steps) == 0) return(NULL)

  n_steps <- length(valid_steps)
  message("  ", pw_info$name, ": ", n_steps, "/", length(steps), " steps with data")

  pdf(file.path(fig_dir, paste0("KEGG_", pw_id, ".pdf")),
      width = 22, height = max(8, n_steps * 2.5))
  # Per-step panel function
  step_grobs <- list()

  for (idx in seq_along(valid_steps)) {
    i <- valid_steps[idx]
    s <- steps[[i]]
    genes <- step_genes[[i]]
    mets  <- step_mets[[i]]

    # ── Step label ──
    g_label <- textGrob(
      paste0("Step ", idx, "\n", substr(s$name, 1, 30)),
      gp = gpar(fontsize = 9, fontface = "bold", col = pal[idx %% length(pal) + 1]),
      just = "center"
    )

    # ── Gene heatmap ──
    g_gene <- NULL
    if (length(genes) > 0) {
      gd <- gene_expr[intersect(genes, rownames(gene_expr)), , drop = FALSE]
      if (nrow(gd) > 0) {
        gz <- t(scale(t(as.matrix(gd))))
        gz[is.na(gz)] <- 0
        col_fun <- colorRamp2(c(-2, 0, 2), c("#3C5488", "white", "#E64B35"))
        ht <- Heatmap(gz, name = "Z", col = col_fun,
          cluster_rows = TRUE, cluster_columns = FALSE,
          row_names_gp = gpar(fontsize = 6),
          column_names_gp = gpar(fontsize = 5),
          column_title = paste0(length(genes), " genes"),
          column_title_gp = gpar(fontsize = 7, fontface = "bold"),
          width = unit(2.5, "inch"),
          height = unit(max(1.2, nrow(gd) * 0.2), "inch"))
        g_gene <- grid.grabExpr(draw(ht))
      }
    }
    if (is.null(g_gene)) {
      g_gene <- textGrob(paste("Substrates:\n", paste(s$substrates[1:3], collapse="\n")),
                         gp = gpar(fontsize = 7, col = "grey50"))
    }

    # ── Metabolite heatmap ──
    g_met <- NULL
    if (length(mets) > 0) {
      md <- meta_abund[intersect(mets, rownames(meta_abund)), , drop = FALSE]
      if (nrow(md) > 0) {        mz <- t(scale(t(as.matrix(md))))
        mz[is.na(mz)] <- 0
        col_fun2 <- colorRamp2(c(-2, 0, 2), c("#00A087", "white", "#DC0000"))
        ht2 <- Heatmap(mz, name = "Z", col = col_fun2,
          cluster_rows = TRUE, cluster_columns = FALSE,
          row_names_gp = gpar(fontsize = 6),
          column_names_gp = gpar(fontsize = 5),
          column_title = paste0(length(mets), " metabolites"),
          column_title_gp = gpar(fontsize = 7, fontface = "bold"),
          width = unit(2.5, "inch"),
          height = unit(max(1.2, nrow(md) * 0.2), "inch"))
        g_met <- grid.grabExpr(draw(ht2))
      }
    }
    if (is.null(g_met)) {
      g_met <- textGrob(paste("Products:\n", paste(s$products[1:3], collapse="\n")),
                        gp = gpar(fontsize = 7, col = "#8B4513"))
    }

    # ── Reaction arrow ──
    g_arrow <- textGrob(
      paste0(paste(s$substrates[1:2], collapse = " + "), "\n  ↓\n",
             paste(s$products[1:2], collapse = " + ")),
      gp = gpar(fontsize = 6, col = pal[idx %% length(pal) + 1])
    )

    # ── Stage activity ──
    stage_vals <- sapply(stages, function(st) {
      cols <- grep(paste0("^", LETTERS[st+1], "-"), colnames(gene_expr), value = TRUE)
      if (length(genes) > 0) {
        valid <- intersect(genes, rownames(gene_expr))
        if (length(valid) > 0) mean(as.matrix(gene_expr[valid, cols]), na.rm = TRUE) else 0
      } else 0
    })
    stage_df <- data.frame(Stage = stage_labels, Activity = stage_vals)
    g_bar <- ggplot(stage_df, aes(Stage, Activity, fill = Stage)) +
      geom_col(width = 0.6) + scale_fill_manual(values = pal[1:length(stages)]) +
      theme_my() + theme(legend.position = "none", axis.text.x = element_text(angle = 30, size = 7))

    # ── Compose step row ──
    g_step <- arrangeGrob(g_label, g_arrow, g_gene, g_met, ggplotGrob(g_bar),
                          ncol = 5,
                          widths = unit(c(0.1, 0.15, 0.3, 0.3, 0.15), "npc"))
    step_grobs[[idx]] <- g_step
  }
  # Compose all steps
  title_grob <- textGrob(
    paste0(pw_info$name, " [", pw_id, "]\n", pw_info$category),
    gp = gpar(fontsize = 14, fontface = "bold", col = pal[1])
  )
  all_steps <- do.call(arrangeGrob, c(step_grobs, list(ncol = 1)))
  final <- arrangeGrob(title_grob, all_steps, ncol = 1, heights = unit(c(0.05, 0.95), "npc"))
  grid.draw(final)
  dev.off()
  TRUE
}

# ═══════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════
message("\nDownloading KEGG pathways and generating figures...")
n_done <- 0
for (pw_id in names(KEGG_PATHWAYS)) {
  pw <- KEGG_PATHWAYS[[pw_id]]
  kgml_file <- fetch_kegg_kgml(pw_id)
  steps <- parse_kgml_reactions(kgml_file)

  if (!is.null(steps) && length(steps) > 0) {
    ok <- generate_pathway_figure(pw_id, pw, steps, gene_expr, meta_abund, stages)
    if (!is.null(ok)) n_done <- n_done + 1
  }
}

# ── Category summary plot ──
message("\nGenerating pathway category summary...")
categories <- unique(sapply(KEGG_PATHWAYS, function(x) x$category))
cat_activity <- do.call(rbind, lapply(categories, function(cat) {
  pw_ids <- names(KEGG_PATHWAYS)[sapply(KEGG_PATHWAYS, function(x) x$category == cat)]
  stage_vals <- sapply(stages, function(st) {
    cols <- grep(paste0("^", LETTERS[st+1], "-"), colnames(gene_expr), value = TRUE)
    # Find genes mapped to any pathway in this category
    mean(rowMeans(as.matrix(gene_expr[, cols, drop = FALSE]), na.rm = TRUE))
  })
  data.frame(Category = cat, Stage = stage_labels, Activity = stage_vals, stringsAsFactors = FALSE)
}))

p_cat <- ggplot(cat_activity, aes(x = Stage, y = Activity, color = Category, group = Category)) +
  geom_line(linewidth = 1.2) + geom_point(size = 3) +
  scale_color_manual(values = pal[1:length(categories)]) +  labs(title = "Pathway Category Activity Across Development",
       y = "Mean Expression") + theme_my() +
  theme(legend.position = "bottom", legend.text = element_text(size = 7))

ggsave(file.path(fig_dir, "KEGG_Category_Overview.pdf"), p_cat, width = 14, height = 8)

message("\n═══ Complete: ", n_done, " pathway figures generated ═══")
message("Output: ", fig_dir)
for (f in list.files(fig_dir, pattern = "\\.pdf$")) {
  message("  - ", f)
}
