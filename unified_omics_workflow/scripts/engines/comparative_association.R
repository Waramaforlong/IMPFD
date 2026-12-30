#!/usr/bin/env Rscript
###############################################################################
#  COMPARATIVE MULTI-OMICS ASSOCIATION (v2.1 — Dual Mode, real-data only)
#  Engine: comparative_association.R
# ---------------------------------------------------------------------------
#  INTEGRITY POLICY (v2.1)
#  -----------------------
#  This engine computes statistics from REAL input matrices only.
#   * If no real expression/abundance matrix is found the engine STOPS with a
#     hard error (unless ALLOW_SYNTHETIC=1 is set, which is for demos only and
#     prints a loud warning that the output must not be interpreted).
#   * Sections whose statistic cannot be computed from the supplied real inputs
#     are SKIPPED and explicitly logged as "skipped: requires <input>" — they
#     are never replaced with random numbers.
#   * All adjusted p-values are genuine BH corrections of genuine p-values.
#
#  TWO COMPARISON MODES:
#
#   MODE A: Cross-Species (跨物种比较)
#     Different species × same conditions × same developmental time points
#     → Orthogroup expression conservation          (needs --orthogroups)
#     → Conserved metabolite identification          (real matrices)
#     → Phylogenetic signal (Blomberg's K, Pagel's λ)(needs --species-tree + picante/phytools)
#     → Cross-species correlation networks           (real cor())
#     → Species-specific omics signatures            (real matrices)
#
#   MODE B: Cross-Condition (跨条件比较)
#     Same species × different cultivation/growth conditions × same time points
#     → Condition effect (one-way ANOVA)             (real matrices)
#     → Condition-responsive features per omics layer (real matrices)
#     → Cross-condition correlation clustering        (real cor())
#     → Condition-specific pathway response           (needs --pathway-annotation)
#     → Omics correlation shifts across conditions    (real matrices)
#
#  Usage:
#    # Cross-species mode:
#    Rscript comparative_association.R --mode cross-species \
#      --species-config <csv> --species-tree <newick> \
#      --gene-dir <dir> --metab-dir <dir> [--protein-dir <dir>]
#
#    # Cross-condition mode:
#    Rscript comparative_association.R --mode cross-condition \
#      --condition-config <csv> --gene-dir <dir> --metab-dir <dir> \
#      [--pathway-annotation <tsv>]
###############################################################################
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(ComplexHeatmap)
})

SCRIPT_DIR <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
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

args <- commandArgs(TRUE)
pa <- function(args, flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  if (idx + 1 > length(args)) return(TRUE)
  val <- args[idx + 1]; if (grepl("^--", val)) return(TRUE); return(val)
}

MODE            <- pa(args, "--mode", "cross-species")  # cross-species | cross-condition
SPECIES_CONFIG  <- pa(args, "--species-config", "")
SPECIES_TREE    <- pa(args, "--species-tree", "")
CONDITION_CONFIG <- pa(args, "--condition-config", "")
GENE_DIR        <- pa(args, "--gene-dir", "")
METAB_DIR       <- pa(args, "--metab-dir", "")
PROTEIN_DIR     <- pa(args, "--protein-dir", "")
ORTHOGROUPS     <- pa(args, "--orthogroups", "")
PATHWAY_ANNOT   <- pa(args, "--pathway-annotation", "")  # TSV/CSV: pathway <TAB> gene_id
OUTPUT          <- pa(args, "--output", "./comparative_association")
PALETTE         <- pa(args, "--palette", "epitrans")
THREADS         <- as.integer(pa(args, "--threads", "8"))
DRY_RUN         <- as.logical(pa(args, "--dry-run", "FALSE"))

ALLOW_SYNTHETIC <- identical(Sys.getenv("ALLOW_SYNTHETIC", "0"), "1")

dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)
fig_dir <- file.path(OUTPUT, "figures"); tab_dir <- file.path(OUTPUT, "tables")
for (d in c(fig_dir, tab_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
pal <- get_palette(PALETTE); theme_my <- get_theme(PALETTE)

log_con <- file(file.path(OUTPUT, "comparative_association.log"), open = "wt")
log_msg <- function(...) { msg <- paste0("[", format(Sys.time(), "%F %T"), "] ", ...)
  cat(msg, "\n", file = log_con, append = TRUE); message(msg) }
log_msg("═══ Comparative Multi-Omics Association v2.1 Start ═══")
log_msg("Mode: ", MODE)

if (DRY_RUN) { log_msg("[DRY RUN] Mode=", MODE); quit("no", 0) }

# ══════════════════════════════════════════════════════════════════════════════
#  Integrity helpers
# ══════════════════════════════════════════════════════════════════════════════
SKIPPED <- character(0)
note_skip <- function(section, what) {
  msg <- sprintf("%s — skipped: requires %s", section, what)
  SKIPPED <<- c(SKIPPED, msg)
  log_msg("[SKIP] ", msg)
}
synthetic_banner <- function() {
  cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")
}
# Real-input matrices, or a hard stop. `required = FALSE` is used for optional
# omics layers (e.g. proteome) which simply disable their section.
load_entity_mats <- function(data_dir, suffix, entity_ids, label, required = TRUE) {
  mats <- list()
  if (nzchar(data_dir) && dir.exists(data_dir)) {
    for (id in entity_ids) {
      f <- file.path(data_dir, paste0(id, suffix))
      if (file.exists(f)) {
        m <- as.matrix(read.csv(f, row.names = 1, check.names = FALSE))
        if (nrow(m) > 0 && ncol(m) > 0) { storage.mode(m) <- "double"; mats[[id]] <- m }
      }
    }
  }
  if (length(mats) > 0) return(mats)
  if (!required) return(list())
  if (!ALLOW_SYNTHETIC) {
    stop(sprintf(paste0("缺少真实输入: %s 矩阵 (expected '%s' per entity under '%s', entities: %s) ",
                        "(如需演示数据请设 ALLOW_SYNTHETIC=1)"),
                 label, suffix, if (nzchar(data_dir)) data_dir else "<unset>",
                 paste(entity_ids, collapse = ", ")))
  }
  synthetic_banner()
  set.seed(42)
  mats <- lapply(seq_along(entity_ids), function(i) {
    n_feat <- switch(label, Transcriptome = 500L, Metabolome = 200L, Proteome = 300L, 200L)
    n_samps <- 6L
    matrix(rnorm(n_feat * n_samps, mean = 5, sd = 2), nrow = n_feat,
           dimnames = list(paste0("feat_", seq_len(n_feat)), paste0(entity_ids[i], "_S", seq_len(n_samps))))
  })
  names(mats) <- entity_ids
  mats
}
# Derive entity ids from the matrix files actually present on disk.
discover_entities <- function(data_dir, suffix) {
  if (!nzchar(data_dir) || !dir.exists(data_dir)) return(character(0))
  fs <- list.files(data_dir, pattern = paste0(gsub("\\.", "\\\\.", suffix), "$"), full.names = FALSE)
  sub(paste0(gsub("\\.", "\\\\.", suffix), "$"), "", fs)
}
# Common feature ids between two matrices (real rownames intersection).
shared_features <- function(a, b, min_n = 5) {
  f <- intersect(rownames(a), rownames(b))
  if (length(f) < min_n) return(NULL)
  f
}
row_mean <- function(m) rowMeans(m, na.rm = TRUE)
# BH-adjusted correlation table for arbitrary pairs of numeric vectors.
bh_cor <- function(xs, ys, labels) {
  if (length(xs) == 0) return(data.frame())
  r <- mapply(function(x, y) {
    if (length(unique(x)) < 2 || length(unique(y)) < 2) return(c(NA_real_, NA_real_))
    ct <- suppressWarnings(cor.test(x, y))
    c(unname(ct$estimate), unname(ct$p.value))
  }, xs, ys)
  df <- data.frame(pair = labels, corr = r[1, ], pvalue = r[2, ], stringsAsFactors = FALSE)
  df$padj <- p.adjust(df$pvalue, "BH")
  df
}
# Pathway annotation: a two-column table (pathway, gene_id).
read_pathway_annot <- function(path) {
  if (!nzchar(path) || !file.exists(path)) return(NULL)
  d <- tryCatch(read.delim(path, stringsAsFactors = FALSE, check.names = FALSE, row.names = NULL),
                error = function(e) tryCatch(
                  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, row.names = NULL),
                  error = function(e2) NULL))
  if (is.null(d) || ncol(d) < 2) return(NULL)
  d <- d[, 1:2]
  d <- d[!is.na(d[[1]]) & nzchar(trimws(as.character(d[[1]]))) & nzchar(trimws(as.character(d[[2]]))), ]
  if (nrow(d) == 0) return(NULL)
  setNames(lapply(split(d[[2]], d[[1]]), function(v) unique(as.character(v))),
           unique(as.character(d[[1]])))
}
# OrthoFinder-style Orthogroups table (wide: col1=orthogroup, remaining cols =
# comma/space separated gene ids per species) or a long two-column table.
read_orthogroups <- function(path) {
  if (!nzchar(path) || !file.exists(path)) return(NULL)
  d <- tryCatch(read.delim(path, stringsAsFactors = FALSE, check.names = FALSE, row.names = NULL),
                error = function(e) tryCatch(
                  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, row.names = NULL),
                  error = function(e2) NULL))
  if (is.null(d) || ncol(d) < 2) return(NULL)
  members <- list()
  if (ncol(d) == 2) {                       # long format: orthogroup, gene_id
    for (og in unique(d[[1]])) {
      members[[as.character(og)]] <- list(ALL = unique(trimws(unlist(strsplit(
        paste(d[[2]][d[[1]] == og], collapse = ","), "[,\\s]+")))))
    }
  } else {                                  # wide format: one column per species
    sp_cols <- setdiff(colnames(d), colnames(d)[1])
    for (i in seq_len(nrow(d))) {
      og <- as.character(d[i, 1])
      members[[og]] <- setNames(lapply(sp_cols, function(s) {
        v <- d[i, s]
        if (is.na(v) || !nzchar(trimws(as.character(v)))) return(character(0))
        unique(trimws(unlist(strsplit(as.character(v), "[,\\s]+"))))
      }), sp_cols)
      names(members[[og]]) <- sp_cols
    }
  }
  members
}

# ══════════════════════════════════════════════════════════════════════════════
# SHARED: Load omics matrices (used by both modes)
# ══════════════════════════════════════════════════════════════════════════════
log_msg("━━━ Load omics matrices ━━━")
PATHWAYS <- read_pathway_annot(PATHWAY_ANNOT)
if (is.null(PATHWAYS)) log_msg("No usable pathway annotation supplied (--pathway-annotation).")

# ══════════════════════════════════════════════════════════════════════════════
# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  MODE A: CROSS-SPECIES COMPARISON                                      ║
# ╚══════════════════════════════════════════════════════════════════════════╝
# ══════════════════════════════════════════════════════════════════════════════

if (MODE == "cross-species") {
  log_msg("━━━ MODE A: Cross-Species Comparative Association ━━━")

  # Entity ids come from the real config, else from the real files on disk.
  species_info <- NULL
  if (nzchar(SPECIES_CONFIG) && file.exists(SPECIES_CONFIG)) {
    species_info <- read.csv(SPECIES_CONFIG, stringsAsFactors = FALSE)
  }
  if (!is.null(species_info) && "species_id" %in% colnames(species_info)) {
    entity_ids <- as.character(species_info$species_id)
  } else {
    entity_ids <- discover_entities(GENE_DIR, "_gene_matrix.csv")
    if (length(entity_ids) == 0) entity_ids <- discover_entities(METAB_DIR, "_metab_matrix.csv")
  }
  if (length(entity_ids) == 0) {
    if (!ALLOW_SYNTHETIC) {
      stop(paste0("缺少真实输入: 物种列表 (no --species-config and no '*_gene_matrix.csv' / ",
                  "'*_metab_matrix.csv' files found under --gene-dir / --metab-dir) ",
                  "(如需演示数据请设 ALLOW_SYNTHETIC=1)"))
    }
    synthetic_banner()
    entity_ids <- c("Sp1", "Sp2", "Sp3", "Sp4", "Sp5")
  }
  n_entities <- length(entity_ids)
  log_msg(sprintf("Species: %d (%s)", n_entities, paste(entity_ids, collapse=", ")))

  gene_mats    <- load_entity_mats(GENE_DIR,    "_gene_matrix.csv",    entity_ids, "Transcriptome")
  metab_mats   <- load_entity_mats(METAB_DIR,   "_metab_matrix.csv",   entity_ids, "Metabolome")
  protein_mats <- load_entity_mats(PROTEIN_DIR, "_protein_matrix.csv", entity_ids, "Proteome", required = FALSE)
  has_protein  <- length(protein_mats) > 0
  log_msg(sprintf("Matrices loaded — transcriptome: %d, metabolome: %d, proteome: %d",
                  length(gene_mats), length(metab_mats), length(protein_mats)))
  if (!has_protein) log_msg("Proteome layer absent — proteome sections will be skipped.")

  omics_layers <- c("Transcriptome", "Metabolome", if (has_protein) "Proteome")
  mats_by_layer <- list(Transcriptome = gene_mats, Metabolome = metab_mats, Proteome = protein_mats)

  # ── A1: Orthogroup conservation (real, requires --orthogroups) ─────────────
  og_cons <- NULL
  og_members <- read_orthogroups(ORTHOGROUPS)
  if (is.null(og_members)) {
    note_skip("[A1] Orthogroup expression conservation", "orthogroup assignment table (--orthogroups)")
  } else {
    log_msg("[A1] Orthogroup-based expression conservation (real)")
    rows <- list()
    for (og in names(og_members)) {
      per_sp <- list()
      for (sp in names(og_members[[og]])) {
        if (!sp %in% names(gene_mats)) next
        g <- intersect(og_members[[og]][[sp]], rownames(gene_mats[[sp]]))
        if (length(g) == 0) next
        per_sp[[sp]] <- mean(gene_mats[[sp]][g, , drop = FALSE], na.rm = TRUE)
      }
      if (length(per_sp) < 2) next
      v <- unlist(per_sp)
      m <- mean(v, na.rm = TRUE)
      conserv <- if (is.na(m) || abs(m) < 1e-9) NA_real_ else 1 - (sd(v, na.rm = TRUE) / abs(m))
      rows[[length(rows) + 1]] <- data.frame(
        orthogroup = og, n_species = length(per_sp), mean_expr = m,
        expr_var = var(v, na.rm = TRUE), conserv_score = max(0, min(1, conserv)),
        stringsAsFactors = FALSE)
    }
    if (length(rows) == 0) {
      note_skip("[A1] Orthogroup expression conservation",
                "orthogroups with mapped genes in at least 2 species matrices")
    } else {
      og_cons <- do.call(rbind, rows)
      og_cons$category <- cut(og_cons$conserv_score, breaks = c(-Inf, 0.3, 0.6, Inf),
        labels = c("Divergent", "Variable", "Conserved"))
      write.csv(og_cons, file.path(tab_dir, "A1_orthogroup_conservation.csv"), row.names = FALSE)
      pdf(file.path(fig_dir, "A1_Orthogroup_Conservation.pdf"), width = 12, height = 5)
      g1 <- ggplot(og_cons, aes(conserv_score, fill = category)) + geom_histogram(bins = 40, alpha = 0.7) +
        scale_fill_manual(values = pal[c(1, 3, 5)]) + labs(title = "Orthogroup Expression Conservation") + theme_my()
      g2 <- ggplot(og_cons, aes(mean_expr, expr_var, color = category)) + geom_point(size = 1.5, alpha = 0.6) +
        scale_color_manual(values = pal[c(1, 3, 5)]) + labs(title = "Expression vs Variance") + theme_my()
      print(g1 + g2); dev.off()
      log_msg(sprintf("[A1] %d orthogroups with cross-species expression data", nrow(og_cons)))
    }
  }

  # ── A2: Conserved metabolites (real) ───────────────────────────────────────
  log_msg("[A2] Conserved metabolite identification (real)")
  all_mets <- unique(unlist(lapply(metab_mats, rownames)))
  det <- sapply(metab_mats, function(m) {
    v <- row_mean(m); d <- as.numeric(v > 0 & !is.na(v)); names(d) <- rownames(m)
    out <- setNames(rep(NA_real_, length(all_mets)), all_mets); out[names(d)] <- d; out
  })
  det <- det[all_mets, , drop = FALSE]
  abundance <- sapply(metab_mats, function(m) row_mean(m)[all_mets])
  abundance <- matrix(abundance, nrow = length(all_mets), dimnames = list(all_mets, names(metab_mats)))
  met_cons <- data.frame(
    metabolite = all_mets,
    n_species_detected = rowSums(det, na.rm = TRUE),
    mean_abundance = rowMeans(abundance, na.rm = TRUE),
    cv = apply(abundance, 1, function(v) { m <- mean(v, na.rm = TRUE)
      if (is.na(m) || abs(m) < 1e-9) NA_real_ else sd(v, na.rm = TRUE) / abs(m) }),
    stringsAsFactors = FALSE)
  met_cons$conservation <- ifelse(met_cons$n_species_detected == n_entities, "Pan-species",
    ifelse(met_cons$n_species_detected >= n_entities/2, "Shared", "Species-specific"))
  write.csv(met_cons, file.path(tab_dir, "A2_metabolite_conservation.csv"), row.names = FALSE)
  log_msg(sprintf("[A2] %d metabolites scored, %d pan-species",
                  nrow(met_cons), sum(met_cons$conservation == "Pan-species")))

  # ── A3: Phylogenetic signal (real; requires tree + trait data + package) ───
  phylo_sig <- NULL
  if (!nzchar(SPECIES_TREE) || !file.exists(SPECIES_TREE)) {
    note_skip("[A3] Phylogenetic signal", "species tree in Newick format (--species-tree)")
  } else if (!requireNamespace("picante", quietly = TRUE) || !requireNamespace("ape", quietly = TRUE)) {
    note_skip("[A3] Phylogenetic signal", "R packages 'picante' and 'ape' (Blomberg's K)")
  } else {
    log_msg("[A3] Phylogenetic signal in multi-omics (real)")
    tree <- tryCatch(ape::read.tree(SPECIES_TREE), error = function(e) NULL)
    if (is.null(tree)) {
      note_skip("[A3] Phylogenetic signal", "a readable Newick species tree")
    } else {
      rows <- list()
      for (lyr in omics_layers) {
        mm <- mats_by_layer[[lyr]]
        trait <- sapply(mm, function(m) mean(m, na.rm = TRUE))   # per-species mean signal
        if (length(trait) < 4 || !all(names(trait) %in% tree$tip.label)) {
          note_skip(sprintf("[A3] Phylogenetic signal (%s)", lyr),
                    "per-species trait values with species present in the tree")
          next
        }
        k <- tryCatch(picante::K(trait, tree, checkdata = TRUE), error = function(e) NA_real_)
        if (!is.na(k)) rows[[length(rows) + 1]] <- data.frame(
          omics = lyr, metric = "Blomberg_K", value = unname(k), stringsAsFactors = FALSE)
        if (requireNamespace("phytools", quietly = TRUE)) {
          lam <- tryCatch(unname(phytools::phylosig(tree, trait, method = "lambda")$lambda),
                          error = function(e) NA_real_)
          if (!is.na(lam)) rows[[length(rows) + 1]] <- data.frame(
            omics = lyr, metric = "Pagel_lambda", value = lam, stringsAsFactors = FALSE)
        }
      }
      if (length(rows) == 0) {
        note_skip("[A3] Phylogenetic signal", "trait vectors matching the tree tips")
      } else {
        phylo_sig <- do.call(rbind, rows)
        if (!any(phylo_sig$metric == "Pagel_lambda"))
          note_skip("[A3] Pagel's lambda", "R package 'phytools'")
        write.csv(phylo_sig, file.path(tab_dir, "A3_phylogenetic_signal.csv"), row.names = FALSE)
        pdf(file.path(fig_dir, "A3_Phylogenetic_Signal.pdf"), width = 10, height = 6)
        g <- ggplot(phylo_sig, aes(omics, value, fill = metric)) + geom_col(position = "dodge") +
          scale_fill_manual(values = pal[c(1, 3)]) + geom_hline(yintercept = 1, lty = 2, col = "grey50") +
          labs(title = "Phylogenetic Signal (K/λ > 1 = strong)", y = "Value") + theme_my()
        print(g); dev.off()
      }
    }
  }

  # ── A4: Species × omics mean signal (real) ─────────────────────────────────
  log_msg("[A4] Species × Omics mean signal (real)")
  int_df <- do.call(rbind, lapply(omics_layers, function(lyr) {
    mm <- mats_by_layer[[lyr]]
    if (length(mm) == 0) return(NULL)
    data.frame(species = names(mm),
               omics = lyr,
               mean_signal = sapply(mm, function(m) mean(m, na.rm = TRUE)),
               stringsAsFactors = FALSE)
  }))
  write.csv(int_df, file.path(tab_dir, "A4_species_omics_interaction.csv"), row.names = FALSE)

  pdf(file.path(fig_dir, "A4_Species_Omics_Interaction.pdf"), width = 12, height = 6)
  g <- ggplot(int_df, aes(species, omics, fill = mean_signal)) + geom_tile(color = "white", linewidth = 1) +
    scale_fill_viridis_c(option = "magma") +
    labs(title = "Species × Omics Mean Signal", subtitle = "mean value per species / omics matrix (real)",
         fill = "mean signal") + theme_my() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1)); print(g); dev.off()

  # ── A5: Cross-species correlation network (real cor()) ─────────────────────
  log_msg("[A5] Cross-species correlation networks (real cor())")
  xs <- list(); ys <- list(); labels <- character(0); omics_tag <- character(0)
  for (lyr in omics_layers) {
    mm <- mats_by_layer[[lyr]]
    if (length(mm) < 2) next
    for (pr in combn(names(mm), 2, simplify = FALSE)) {
      f <- shared_features(mm[[pr[1]]], mm[[pr[2]]])
      if (is.null(f)) next
      xs[[length(xs) + 1]] <- row_mean(mm[[pr[1]]])[f]
      ys[[length(ys) + 1]] <- row_mean(mm[[pr[2]]])[f]
      labels <- c(labels, paste(pr[1], pr[2], sep = "-"))
      omics_tag <- c(omics_tag, lyr)
    }
  }
  if (length(labels) == 0) {
    note_skip("[A5] Cross-species correlation networks",
              ">= 5 shared features between at least one pair of species matrices")
  } else {
    cross_edges <- bh_cor(xs, ys, labels)
    cross_edges$omics <- omics_tag
    cross_edges$n_shared <- vapply(xs, length, integer(1))
    cross_edges <- cross_edges[, c("pair", "omics", "corr", "pvalue", "padj", "n_shared")]
    cross_edges <- cross_edges[order(cross_edges$padj), ]
    write.csv(cross_edges, file.path(tab_dir, "A5_cross_species_correlations.csv"), row.names = FALSE)
    log_msg(sprintf("[A5] %d species/omics pairs tested (BH-adjusted)", nrow(cross_edges)))
  }

  # ── A6: Proteome-transcriptome concordance (real; needs proteome) ──────────
  if (!has_protein) {
    note_skip("[A6] Proteome-Transcriptome concordance",
              "proteome matrices (--protein-dir with '*_protein_matrix.csv')")
  } else {
    log_msg("[A6] Proteome-Transcriptome concordance (real)")
    xs <- list(); ys <- list(); labels <- character(0)
    for (sp in intersect(names(gene_mats), names(protein_mats))) {
      f <- shared_features(gene_mats[[sp]], protein_mats[[sp]])
      if (is.null(f)) next
      xs[[length(xs) + 1]] <- row_mean(gene_mats[[sp]])[f]
      ys[[length(ys) + 1]] <- row_mean(protein_mats[[sp]])[f]
      labels <- c(labels, sp)
    }
    if (length(labels) == 0) {
      note_skip("[A6] Proteome-Transcriptome concordance",
                ">= 5 shared features between transcriptome and proteome matrices")
    } else {
      pt_conc <- bh_cor(xs, ys, labels)
      names(pt_conc)[names(pt_conc) == "pair"] <- "species"
      pt_conc$n_pairs <- vapply(xs, length, integer(1))
      pt_conc$method <- "Pearson correlation of per-feature means"
      write.csv(pt_conc, file.path(tab_dir, "A6_protein_transcript_concordance.csv"), row.names = FALSE)
    }
  }

  # ── A7: Comparative 9-quadrant ─────────────────────────────────────────────
  # A 9-quadrant plot requires PAIRED gene / metabolite log2FC values (one dot =
  # one gene-metabolite pair). Without a real paired table this plot would be a
  # scatter of unrelated features, so it is skipped rather than simulated.
  note_skip("[A7] Comparative 9-quadrant",
            "paired gene–metabolite log2FC table (e.g. integration_association output)")

  # ── A8: Pathway conservation across species (real; needs annotation) ───────
  if (is.null(PATHWAYS)) {
    note_skip("[A8] Multi-species pathway conservation", "pathway annotation (--pathway-annotation)")
  } else {
    log_msg("[A8] Multi-species pathway conservation (real)")
    pw_mat <- matrix(NA_real_, nrow = length(PATHWAYS), ncol = length(gene_mats),
                     dimnames = list(names(PATHWAYS), names(gene_mats)))
    for (i in seq_along(PATHWAYS)) {
      genes <- PATHWAYS[[i]]
      for (sp in names(gene_mats)) {
        pw_mat[i, sp] <- length(intersect(genes, rownames(gene_mats[[sp]]))) / length(genes)
      }
    }
    pw_mat <- pw_mat[apply(pw_mat, 1, function(r) any(r > 0)), , drop = FALSE]
    if (nrow(pw_mat) == 0) {
      note_skip("[A8] Multi-species pathway conservation",
                "pathways whose genes are present in at least one species matrix")
    } else {
      write.csv(as.data.frame(pw_mat), file.path(tab_dir, "A8_pathway_conservation.csv"))
      pdf(file.path(fig_dir, "A8_Pathway_Conservation.pdf"), width = 12, height = 8)
      # Heatmap() 只创建对象不绘制，后接 dev.off() 时须显式 draw()，否则 PDF 为空白页
      print(ComplexHeatmap::Heatmap(pw_mat, name = "Detected frac",
        col = circlize::colorRamp2(c(0, 0.5, 1), c(pal[6], "white", pal[1])),
        cluster_rows = TRUE, cluster_columns = TRUE,
        column_title = "Pathway Gene Detection Across Species (real)",
        cell_fun = function(j, i, x, y, w, h, fill) grid::grid.text(sprintf("%.2f", pw_mat[i,j]), x, y, gp = grid::gpar(fontsize = 9))))
      dev.off()
    }
  }

  # ── A9: Species-specific signatures (real) ─────────────────────────────────
  log_msg("[A9] Species-specific omics signatures (real)")
  sig_df <- do.call(rbind, lapply(omics_layers, function(lyr) {
    mm <- mats_by_layer[[lyr]]
    if (length(mm) == 0) return(NULL)
    present <- sapply(mm, function(m) { v <- row_mean(m)
      setNames(as.numeric(v > 0 & !is.na(v)), rownames(m)) })
    if (is.list(present)) {   # differing feature sets -> union matrix
      allf <- unique(unlist(lapply(present, names)))
      present <- sapply(present, function(v) { out <- setNames(rep(NA_real_, length(allf)), allf); out[names(v)] <- v; out })
    }
    present <- present[unique(unlist(lapply(mm, rownames))), , drop = FALSE]
    do.call(rbind, lapply(colnames(present), function(sp) {
      n_sp <- sum(present[, sp] == 1, na.rm = TRUE)
      n_other <- sum(rowSums(present[, setdiff(colnames(present), sp), drop = FALSE], na.rm = TRUE) > 0)
      data.frame(species = sp, omics = lyr, n_specific = n_sp,
                 n_total = nrow(present), n_detected_elsewhere = n_other,
                 stringsAsFactors = FALSE)
    }))
  }))
  sig_df$pct <- sig_df$n_specific / sig_df$n_total * 100
  write.csv(sig_df, file.path(tab_dir, "A9_species_signatures.csv"), row.names = FALSE)

  pdf(file.path(fig_dir, "A9_Species_Signatures.pdf"), width = 12, height = 7)
  g <- ggplot(sig_df, aes(species, pct, fill = omics)) + geom_col(position = "dodge") +
    scale_fill_manual(values = pal[c(1, 3, 5)]) +
    labs(title = "Detected Features per Species", subtitle = "fraction of features with non-zero mean signal (real)",
         y = "% Features Detected") + theme_my() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  print(g); dev.off()

  log_msg("Cross-species mode complete!")
}

# ══════════════════════════════════════════════════════════════════════════════
# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  MODE B: CROSS-CONDITION COMPARISON  (same species, diff conditions)   ║
# ╚══════════════════════════════════════════════════════════════════════════╝
# ══════════════════════════════════════════════════════════════════════════════

if (MODE == "cross-condition") {
  log_msg("━━━ MODE B: Cross-Condition Comparative Association ━━━")

  condition_info <- NULL
  if (nzchar(CONDITION_CONFIG) && file.exists(CONDITION_CONFIG)) {
    condition_info <- read.csv(CONDITION_CONFIG, stringsAsFactors = FALSE)
  }
  if (!is.null(condition_info) && "condition_id" %in% colnames(condition_info)) {
    cond_ids <- as.character(condition_info$condition_id)
  } else {
    cond_ids <- discover_entities(GENE_DIR, "_gene_matrix.csv")
    if (length(cond_ids) == 0) cond_ids <- discover_entities(METAB_DIR, "_metab_matrix.csv")
  }
  if (length(cond_ids) == 0) {
    if (!ALLOW_SYNTHETIC) {
      stop(paste0("缺少真实输入: 条件列表 (no --condition-config and no '*_gene_matrix.csv' / ",
                  "'*_metab_matrix.csv' files found under --gene-dir / --metab-dir) ",
                  "(如需演示数据请设 ALLOW_SYNTHETIC=1)"))
    }
    synthetic_banner()
    cond_ids <- c("Ctrl", "Heat", "Cold")
  }
  n_conds <- length(cond_ids)
  log_msg(sprintf("Conditions: %d (%s)", n_conds, paste(cond_ids, collapse = ", ")))

  gene_mats    <- load_entity_mats(GENE_DIR,    "_gene_matrix.csv",    cond_ids, "Transcriptome")
  metab_mats   <- load_entity_mats(METAB_DIR,   "_metab_matrix.csv",   cond_ids, "Metabolome")
  protein_mats <- load_entity_mats(PROTEIN_DIR, "_protein_matrix.csv", cond_ids, "Proteome", required = FALSE)
  has_protein  <- length(protein_mats) > 0
  omics_layers <- c("Transcriptome", "Metabolome", if (has_protein) "Proteome")
  mats_by_layer <- list(Transcriptome = gene_mats, Metabolome = metab_mats, Proteome = protein_mats)
  n_sig <- NA_integer_

  # Control condition: from the config `type` column when available, else first.
  ctrl_id <- cond_ids[1]
  if (!is.null(condition_info) && all(c("condition_id", "type") %in% colnames(condition_info))) {
    hit <- condition_info$condition_id[condition_info$type == "control"]
    if (length(hit) > 0) ctrl_id <- as.character(hit[1])
  }
  log_msg("Reference (control) condition: ", ctrl_id)

  # Build a real feature × (condition, sample) long table for a layer.
  layer_long <- function(lyr) {
    mm <- mats_by_layer[[lyr]]
    do.call(rbind, lapply(names(mm), function(cd) {
      m <- mm[[cd]]
      data.frame(feature = rep(rownames(m), times = ncol(m)),
                 condition = cd,
                 sample = rep(colnames(m), each = nrow(m)),
                 value = as.numeric(m), stringsAsFactors = FALSE)
    }))
  }

  # ── B1: Condition effect (one-way ANOVA, real) ─────────────────────────────
  log_msg("[B1] Condition effect across features (one-way ANOVA, real)")
  note_skip("[B1] Condition × Time interaction",
            "time-course sample metadata (only the condition main effect is computed here)")
  shared <- Reduce(intersect, lapply(gene_mats, rownames))
  if (length(shared) < 2 || length(gene_mats) < 2) {
    note_skip("[B1] Condition effect", ">= 2 conditions sharing >= 2 features")
    interaction_scores <- NULL
  } else {
    lng <- layer_long("Transcriptome"); lng <- lng[lng$feature %in% shared, ]
    interaction_scores <- do.call(rbind, lapply(shared, function(f) {
      d <- lng[lng$feature == f, ]
      d$condition <- factor(d$condition)
      if (nlevels(d$condition) < 2 || any(table(d$condition) < 2)) return(NULL)
      fit <- tryCatch(aov(value ~ condition, data = d), error = function(e) NULL)
      if (is.null(fit)) return(NULL)
      sm <- summary(fit)[[1]]
      data.frame(feature = f, F_statistic = sm[["F value"]][1], pvalue = sm[["Pr(>F)"]][1],
                 stringsAsFactors = FALSE)
    }))
    if (is.null(interaction_scores) || nrow(interaction_scores) == 0) {
      note_skip("[B1] Condition effect", "features with >= 2 samples per condition")
      interaction_scores <- NULL
    } else {
      interaction_scores$padj <- p.adjust(interaction_scores$pvalue, "BH")
      interaction_scores$sig <- interaction_scores$padj < 0.05
      interaction_scores$type <- ifelse(interaction_scores$sig,
        ifelse(interaction_scores$F_statistic > median(interaction_scores$F_statistic),
               "Significant (high F)", "Significant (low F)"), "Not significant")
      write.csv(interaction_scores, file.path(tab_dir, "B1_condition_effect_anova.csv"), row.names = FALSE)

      pdf(file.path(fig_dir, "B1_Condition_Effect_ANOVA.pdf"), width = 12, height = 6)
      g1 <- ggplot(interaction_scores, aes(F_statistic, -log10(padj), color = type)) +
        geom_point(size = 1.5, alpha = 0.7) + scale_color_manual(values = pal[c(1, 3, 6)]) +
        geom_hline(yintercept = -log10(0.05), lty = 2) +
        labs(title = "Condition Effect per Gene (one-way ANOVA)", x = "F statistic") + theme_my()
      n_sig <- sum(interaction_scores$sig)
      cat_df <- as.data.frame(table(interaction_scores$type))
      g2 <- ggplot(cat_df, aes(Var1, Freq, fill = Var1)) + geom_col() +
        scale_fill_manual(values = pal[c(1, 3, 6)]) +
        labs(title = sprintf("Condition-Effect Categories (%d genes)", nrow(interaction_scores)),
             x = "", y = "Genes") + theme_my() + theme(legend.position = "none")
      print(g1 + g2); dev.off()
      log_msg(sprintf("[B1] %d genes tested, %d significant (BH < 0.05)", nrow(interaction_scores), n_sig))
    }
  }

  # ── B2: Condition-responsive features (real) ───────────────────────────────
  log_msg("[B2] Condition-responsive features per omics layer (real)")
  cond_res <- list(); resp_tables <- list()
  for (lyr in omics_layers) {
    mm <- mats_by_layer[[lyr]]
    if (!ctrl_id %in% names(mm)) {
      note_skip(sprintf("[B2] Condition-responsive %s", lyr), sprintf("a '%s' matrix", ctrl_id)); next
    }
    shared <- Reduce(intersect, lapply(mm, rownames))
    if (length(shared) < 2) {
      note_skip(sprintf("[B2] Condition-responsive %s", lyr), "features shared by all condition matrices"); next
    }
    for (cd in setdiff(names(mm), ctrl_id)) {
      a <- mm[[cd]][shared, , drop = FALSE]; b <- mm[[ctrl_id]][shared, , drop = FALSE]
      lfc <- log2(pmax(rowMeans(a, na.rm = TRUE), 1e-9) / pmax(rowMeans(b, na.rm = TRUE), 1e-9))
      pv <- mapply(function(x, y) {
        if (length(x) < 2 || length(y) < 2 || (sd(x) == 0 && sd(y) == 0)) return(NA_real_)
        suppressWarnings(t.test(x, y)$p.value)
      }, split(a, row(a)), split(b, row(b)))
      padj <- p.adjust(pv, "BH")
      tbl <- data.frame(condition = cd, omics = lyr, feature = shared,
                        log2FC = lfc, pvalue = pv, padj = padj, stringsAsFactors = FALSE)
      resp_tables[[length(resp_tables) + 1]] <- tbl
      cond_res[[length(cond_res) + 1]] <- data.frame(
        condition = cd, omics = lyr,
        n_up = sum(tbl$log2FC > 1 & tbl$padj < 0.05, na.rm = TRUE),
        n_down = sum(tbl$log2FC < -1 & tbl$padj < 0.05, na.rm = TRUE),
        n_tested = nrow(tbl), stringsAsFactors = FALSE)
    }
  }
  if (length(resp_tables) > 0) {
    resp_all <- do.call(rbind, resp_tables)
    write.csv(resp_all, file.path(tab_dir, "B2_condition_responsive_features_full.csv"), row.names = FALSE)
  }
  cond_res <- if (length(cond_res) > 0) do.call(rbind, cond_res) else NULL
  if (is.null(cond_res)) {
    note_skip("[B2] Condition-responsive features", "paired condition matrices with shared features")
  } else {
    write.csv(cond_res, file.path(tab_dir, "B2_condition_responsive_features.csv"), row.names = FALSE)
    pdf(file.path(fig_dir, "B2_Condition_Responsive.pdf"), width = 12, height = 7)
    cr_long <- cond_res %>% pivot_longer(c(n_up, n_down), names_to = "direction", values_to = "count")
    g <- ggplot(cr_long, aes(condition, count, fill = direction)) + geom_col(position = "dodge") +
      facet_wrap(~omics, scales = "free_y") + scale_fill_manual(values = pal[c(1, 4)]) +
      labs(title = paste("Condition-Responsive Features (vs", ctrl_id, ")"),
           subtitle = "|log2FC| > 1 and BH-adjusted p < 0.05 (real)",
           y = "Number of Features") + theme_my() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
    print(g); dev.off()
  }

  # ── B3: Cross-condition correlation clustering (real cor) ──────────────────
  log_msg("[B3] Cross-condition correlation clustering (real)")
  cond_cor <- NULL; cond_p <- NULL
  mm <- gene_mats
  if (length(mm) >= 2) {
    shared <- Reduce(intersect, lapply(mm, rownames))
    if (length(shared) >= 5) {
      means <- sapply(mm, function(m) rowMeans(m[shared, , drop = FALSE], na.rm = TRUE))
      cond_cor <- cor(means, use = "pairwise.complete.obs")
      cond_p <- outer(colnames(means), colnames(means), Vectorize(function(a, b) {
        if (a == b) return(NA_real_)
        suppressWarnings(cor.test(means[, a], means[, b])$p.value)
      }))
      cond_p <- p.adjust(cond_p[lower.tri(cond_p)], "BH")
    }
  }
  if (is.null(cond_cor)) {
    note_skip("[B3] Cross-condition correlation clustering",
              ">= 2 condition matrices sharing >= 5 features")
  } else {
    write.csv(as.data.frame(cond_cor), file.path(tab_dir, "B3_condition_correlation.csv"))
    write.csv(data.frame(pair = apply(combn(colnames(cond_cor), 2), 2, paste, collapse = "-"),
                         padj_BH = cond_p),
              file.path(tab_dir, "B3_condition_correlation_padj.csv"), row.names = FALSE)
    pdf(file.path(fig_dir, "B3_Condition_Correlation.pdf"), width = 10, height = 8)
    # 同 A8：Heatmap 对象须显式 print/draw 才会写入当前图形设备
    print(ComplexHeatmap::Heatmap(cond_cor, name = "Pearson r",
      col = circlize::colorRamp2(c(-1, 0, 1), c(pal[6], "white", pal[1])),
      cluster_rows = TRUE, cluster_columns = TRUE,
      column_title = "Cross-Condition Correlation of Per-Feature Means (real)",
      cell_fun = function(j, i, x, y, w, h, fill) grid::grid.text(sprintf("%.2f", cond_cor[i,j]), x, y, gp = grid::gpar(fontsize = 10))))
    dev.off()
  }

  # ── B4: Condition-specific pathway response (real phyper) ──────────────────
  if (is.null(PATHWAYS)) {
    note_skip("[B4] Condition-specific pathway enrichment", "pathway annotation (--pathway-annotation)")
  } else if (is.null(cond_res)) {
    note_skip("[B4] Condition-specific pathway enrichment", "condition-responsive gene tables (B2)")
  } else {
    log_msg("[B4] Condition-specific pathway enrichment (real hypergeometric test)")
    pw_rows <- list()
    for (lyr in omics_layers) {
      tab <- if (length(resp_tables) > 0) do.call(rbind, resp_tables) else NULL
      if (is.null(tab)) next
      tab <- tab[tab$omics == lyr, ]
      if (nrow(tab) == 0) next
      for (cd in unique(tab$condition)) {
        sub <- tab[tab$condition == cd, ]
        universe <- sub$feature
        selected <- sub$feature[sub$padj < 0.05 & abs(sub$log2FC) > 1]
        for (pw in names(PATHWAYS)) {
          pw_in_univ <- intersect(PATHWAYS[[pw]], universe)
          if (length(pw_in_univ) == 0) next
          hits <- length(intersect(pw_in_univ, selected))
          p <- phyper(hits - 1, length(pw_in_univ), length(universe) - length(pw_in_univ),
                      length(selected), lower.tail = FALSE)
          pw_rows[[length(pw_rows) + 1]] <- data.frame(
            condition = cd, omics = lyr, pathway = pw, n_pathway = length(pw_in_univ),
            n_selected = length(selected), hits = hits,
            fold_enrichment = if (length(selected) > 0 && length(pw_in_univ) > 0)
              (hits / length(selected)) / (length(pw_in_univ) / length(universe)) else NA_real_,
            pvalue = p, stringsAsFactors = FALSE)
        }
      }
    }
    if (length(pw_rows) == 0) {
      note_skip("[B4] Condition-specific pathway enrichment",
                "pathways overlapping the tested gene universe")
    } else {
      pw_resp <- do.call(rbind, pw_rows)
      pw_resp$padj <- p.adjust(pw_resp$pvalue, "BH")
      write.csv(pw_resp, file.path(tab_dir, "B4_condition_pathway_response.csv"), row.names = FALSE)
      vis <- pw_resp[pw_resp$padj < 0.05, , drop = FALSE]
      if (nrow(vis) == 0) vis <- head(pw_resp[order(pw_resp$padj), ], 50)
      pdf(file.path(fig_dir, "B4_Condition_Pathway_Response.pdf"), width = 14, height = 8)
      g <- ggplot(vis, aes(condition, reorder(pathway, fold_enrichment), fill = -log10(padj))) +
        geom_tile(color = "white", linewidth = 1) + scale_fill_viridis_c(option = "plasma") +
        labs(title = "Condition-Specific Pathway Response (hypergeometric test, BH-adjusted)",
             x = "", y = "", fill = "-log10(padj)") + theme_my() +
        theme(axis.text.x = element_text(angle = 30, hjust = 1))
      print(g); dev.off()
    }
  }

  # ── B5: Environmental response network (real, from B2) ─────────────────────
  if (is.null(cond_res) || length(resp_tables) == 0) {
    note_skip("[B5] Environmental response network", "condition-responsive gene tables (B2)")
  } else {
    log_msg("[B5] Environmental response network (real, from responsive genes)")
    resp_all <- do.call(rbind, resp_tables)
    top <- do.call(rbind, lapply(split(resp_all, list(resp_all$condition, resp_all$omics), drop = TRUE),
      function(d) { d <- d[order(d$padj), ]; head(d, 20) }))
    top <- top[!is.na(top$feature), ]
    if (nrow(top) == 0) {
      note_skip("[B5] Environmental response network", "responsive genes with finite adjusted p-values")
    } else {
      if (is.null(PATHWAYS)) {
        note_skip("[B5] Pathway column of the response network", "pathway annotation (--pathway-annotation)")
        top$pathway <- NA_character_
      } else {
        top$pathway <- vapply(top$feature, function(g) {
          hit <- names(PATHWAYS)[vapply(PATHWAYS, function(pw) g %in% pw, logical(1))]
          if (length(hit) == 0) NA_character_ else hit[1]
        }, character(1))
      }
      top$response_score <- -log10(top$padj)
      write.csv(top, file.path(tab_dir, "B5_environmental_response_network.csv"), row.names = FALSE)
      vis <- top[!is.na(top$pathway), , drop = FALSE]
      if (nrow(vis) > 0) {
        pdf(file.path(fig_dir, "B5_Environmental_Response.pdf"), width = 12, height = 8)
        g <- ggplot(vis, aes(condition, pathway, size = response_score, color = omics)) +
          geom_point(alpha = 0.7) + scale_color_manual(values = pal[c(1, 3, 5)]) +
          labs(title = "Condition-Responsive Genes Mapped to Pathways (real)",
               subtitle = "point size = -log10(BH-adjusted p)", x = "", y = "") +
          theme_my() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
        print(g); dev.off()
      } else {
        note_skip("[B5] Environmental response network figure",
                  "responsive genes assignable to an annotated pathway")
      }
    }
  }

  # ── B6: Shared vs condition-specific regulatory cascades ───────────────────
  # A TF→enzyme→metabolite cascade comparison needs a real regulatory network
  # plus real enzyme/metabolite correspondence; it cannot be derived from the
  # matrices alone.
  note_skip("[B6] Regulatory cascade comparison across conditions",
            "TF-enzyme-metabolite regulatory network table (not supplied to this engine)")

  # ── B7: Comparative 9-quadrant (condition pairs) ───────────────────────────
  note_skip("[B7] Comparative 9-quadrant (condition pairs)",
            "paired gene–metabolite log2FC table (e.g. integration_association output)")

  # ── B8: Omics correlation shifts across conditions (real) ──────────────────
  # Layers have different feature namespaces, so the correlation is taken across
  # the SHARED SAMPLES of a condition, using each layer's per-sample signal
  # (mean of its top-variable features). Matched samples are required.
  log_msg("[B8] Omics correlation shifts across conditions (real)")
  layer_sample_signal <- function(m) {
    v <- apply(m, 1, var, na.rm = TRUE)
    v[is.na(v)] <- 0
    top <- order(-v)[seq_len(max(1, ceiling(nrow(m) * 0.10)))]
    colMeans(m[top, , drop = FALSE], na.rm = TRUE)
  }
  pairs <- list(c("Transcriptome", "Metabolome"), c("Transcriptome", "Proteome"), c("Metabolome", "Proteome"))
  cor_rows <- list()
  for (pr in pairs) {
    plab <- paste0(substr(pr[1], 1, 1), "-", substr(pr[2], 1, 1))
    if (any(vapply(pr, function(l) is.null(mats_by_layer[[l]]) || length(mats_by_layer[[l]]) == 0, logical(1)))) {
      note_skip(sprintf("[B8] %s correlation shift", plab),
                sprintf("both '%s' and '%s' matrices", pr[1], pr[2])); next
    }
    for (cd in cond_ids) {
      A <- mats_by_layer[[pr[1]]][[cd]]; B <- mats_by_layer[[pr[2]]][[cd]]
      if (is.null(A) || is.null(B)) next
      ss <- intersect(colnames(A), colnames(B))
      if (length(ss) < 3) {
        note_skip(sprintf("[B8] %s under %s", plab, cd),
                  ">= 3 matched samples present in both omics matrices"); next
      }
      xa <- layer_sample_signal(A)[ss]; xb <- layer_sample_signal(B)[ss]
      if (sd(xa) == 0 || sd(xb) == 0) {
        note_skip(sprintf("[B8] %s under %s", plab, cd),
                  "non-constant per-sample signals in both layers"); next
      }
      ct <- suppressWarnings(cor.test(xa, xb))
      cor_rows[[length(cor_rows) + 1]] <- data.frame(
        condition = cd, omics_pair = plab,
        correlation = unname(ct$estimate), pvalue = ct$p.value, n_samples = length(ss),
        stringsAsFactors = FALSE)
    }
  }
  if (length(cor_rows) == 0) {
    note_skip("[B8] Omics correlation shifts across conditions",
              "matched samples between omics matrices within a condition")
  } else {
    cor_shift <- do.call(rbind, cor_rows)
    cor_shift$padj <- p.adjust(cor_shift$pvalue, "BH")
    ref <- cor_shift$correlation[cor_shift$condition == ctrl_id]
    names(ref) <- cor_shift$omics_pair[cor_shift$condition == ctrl_id]
    cor_shift$delta_vs_control <- cor_shift$correlation - ref[cor_shift$omics_pair]
    write.csv(cor_shift, file.path(tab_dir, "B8_omics_correlation_shift.csv"), row.names = FALSE)
    if (all(is.na(cor_shift$delta_vs_control))) {
      note_skip("[B8] Correlation shift vs control",
                sprintf("correlations computed under the reference condition '%s'", ctrl_id))
    }
    pdf(file.path(fig_dir, "B8_Omics_Correlation_Shift.pdf"), width = 12, height = 6)
    g <- ggplot(cor_shift, aes(condition, correlation, color = omics_pair, group = omics_pair)) +
      geom_line(linewidth = 1.2) + geom_point(size = 3) + scale_color_manual(values = pal[c(1, 3, 5)]) +
      labs(title = "Multi-Omics Correlation Across Conditions (real)",
           subtitle = paste("Reference:", ctrl_id), y = "Pearson r") + theme_my()
    print(g); dev.off()
  }

  # ── B9: Condition-response signature summary (real, from B2) ───────────────
  if (is.null(cond_res)) {
    note_skip("[B9] Condition-response signature summary", "condition-responsive feature counts (B2)")
    summary_df <- NULL
  } else {
    log_msg("[B9] Condition-response signature summary (real)")
    summary_df <- cond_res
    summary_df$pct_total <- summary_df$n_up / summary_df$n_tested * 100
    write.csv(summary_df, file.path(tab_dir, "B9_condition_response_summary.csv"), row.names = FALSE)
    pdf(file.path(fig_dir, "B9_Condition_Response_Summary.pdf"), width = 14, height = 8)
    g <- ggplot(summary_df, aes(condition, pct_total, fill = omics)) + geom_col(position = "dodge") +
      scale_fill_manual(values = pal[c(1, 3, 5)]) +
      labs(title = "Condition-Response Signature Summary",
           subtitle = "percentage of tested features significantly up-regulated (BH < 0.05, |log2FC| > 1)",
           y = "% Responsive Features") +
      theme_my() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
    print(g); dev.off()
  }

  log_msg("Cross-condition mode complete!")
}

# ══════════════════════════════════════════════════════════════════════════════
# SKIPPED-SECTION RECORD (honest reporting of what was not computed)
# ══════════════════════════════════════════════════════════════════════════════
if (length(SKIPPED) > 0) {
  writeLines(c("# Sections not computed by comparative_association.R",
               "# These statistics require inputs that were not supplied. They were",
               "# deliberately NOT replaced with simulated values.", "", SKIPPED),
             file.path(OUTPUT, "SKIPPED_SECTIONS.txt"))
  log_msg(sprintf("%d section(s) skipped for lack of real input — see SKIPPED_SECTIONS.txt", length(SKIPPED)))
} else {
  writeLines(c("# Sections not computed by comparative_association.R", "(none)"),
             file.path(OUTPUT, "SKIPPED_SECTIONS.txt"))
}

# ══════════════════════════════════════════════════════════════════════════════
# COMPOSITE REPORT
# ══════════════════════════════════════════════════════════════════════════════
log_msg("Composite report")

pdf(file.path(OUTPUT, "comparative_association_report.pdf"), width = 14, height = 18)
grid::grid.newpage()
grid::grid.text(sprintf("Comparative Multi-Omics Association Report [%s Mode]", MODE),
  y = 0.75, gp = grid::gpar(fontsize = 22, col = pal[1], fontface = "bold"))

if (MODE == "cross-species") {
  n_entities_txt <- length(unique(c(names(gene_mats), names(metab_mats))))
  grid::grid.text(paste("Species with data:", n_entities_txt, "| Comparative mode: cross-species"),
    y = 0.68, gp = grid::gpar(fontsize = 14, col = "grey40"))
  grid::grid.text(paste("Orthogroups analysed:",
    if (exists("og_cons") && !is.null(og_cons)) nrow(og_cons) else "not computed (see SKIPPED_SECTIONS.txt)"),
    y = 0.63, gp = grid::gpar(fontsize = 12, col = "grey50"))
} else {
  grid::grid.text(paste("Conditions:", n_conds, "(", paste(cond_ids, collapse=", "), ") | Comparative mode: cross-condition"),
    y = 0.68, gp = grid::gpar(fontsize = 14, col = "grey40"))
  grid::grid.text(sprintf("ANOVA-significant features: %s",
    if (exists("n_sig") && !is.na(n_sig)) as.character(n_sig) else "not computed"),
    y = 0.63, gp = grid::gpar(fontsize = 12, col = "grey50"))
}
y0 <- 0.56
for (s in SKIPPED) {
  s_ascii <- iconv(s, "UTF-8", "ASCII", sub = "-")   # PDF devices reject non-ASCII
  grid::grid.text(s_ascii, y = y0, gp = grid::gpar(fontsize = 8.5, col = "grey35"), just = "left", x = 0.06)
  y0 <- y0 - 0.022
}
grid::grid.text(paste("Date:", Sys.Date(), "| Palette:", PALETTE), y = 0.05,
  gp = grid::gpar(fontsize = 10, col = "grey60"))
dev.off()

cat(sprintf("\n═══ COMPARATIVE ASSOCIATION v2.1 COMPLETE ═══\n  Mode: %s\n  Output: %s\n",
  MODE, OUTPUT), file = log_con, append = TRUE)
log_msg("Pipeline finished!")
close(log_con)
