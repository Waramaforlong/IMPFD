#!/usr/bin/env Rscript
# ============================================================================
# gene_family_annotation.R
# Systematic Gene Family Annotation via Domain Scanning
#
# Parses REAL InterProScan/Pfam domain assignments (TSV, searched recursively
# under ANNOT_DIR) and classifies the proteome into the 15 registered gene
# families. Produces a catalogue CSV and summary figures consumed by all
# downstream gene-family steps.
#
# Input (env vars):
#   PROT_FASTA       — proteome FASTA (protein-count denominator for % genome)
#   ANNOT_DIR        — directory scanned for InterProScan TSV files
#   OUTPUT_DIR       — output directory
#   GENE_FAMILY_JSON — registered family definitions (JSON, informational)
#   DE_DIR           — differential-expression results dir (informational)
#
# Output: gene_family_catalogue.csv, per-family member lists, distribution plot
#
# Integrity: hard-fails when no real annotation TSV is present. Synthetic demo
# output is produced ONLY when ALLOW_SYNTHETIC=1 and is clearly labelled.
# ============================================================================

options(warn = 1)
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(pheatmap)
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
prot_faa  <- Sys.getenv("PROT_FASTA", "")
annot_dir <- Sys.getenv("ANNOT_DIR", "")
out_dir   <- Sys.getenv("OUTPUT_DIR", ".")
fam_json  <- Sys.getenv("GENE_FAMILY_JSON", "{}")
de_dir    <- Sys.getenv("DE_DIR", "")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "family_members"), recursive = TRUE, showWarnings = FALSE)

# ── Gene family definitions (Pfam domain → family mapping) ───────────────────
family_domains <- list(
  CAZyme     = c("GH","GT","PL","CE","AA","CBM"),
  Protease   = c("PF00026","PF00246","PF00557","PF01433","PF02902"),
  TF         = c("PF00096","PF00105","PF00172","PF00319","PF00320",
                 "PF03106","PF00170","PF00249","PF00447","PF00870"),
  Transporter = c("PF00005","PF00083","PF00664","PF01061","PF07690","PF00860"),
  Kinase     = c("PF00069","PF07714","PF00498","PF00168"),
  CYP450     = c("PF00067"),
  SM_BGC     = c("PF01397","PF03936","PF00501","PF00550","PF00668","PF02801"),
  HSP        = c("PF00012","PF00183","PF00226","PF01031"),
  Mating     = c("PF00319","PF00320","PF00538","PF04698","PF12326"),
  Ubiquitin  = c("PF00240","PF01088","PF00646","PF00443","PF00348"),
  Epigenetic = c("PF00125","PF00856","PF02153","PF00385","PF00439","PF00271"),
  RasGTPase  = c("PF00071","PF00025","PF00009","PF01926","PF00035"),
  ROS        = c("PF00199","PF00210","PF00080","PF00141","PF02777"),
  Autophagy  = c("PF02991","PF00153","PF04100","PF08668","PF03118"),
  Terpene    = c("PF01397","PF03936")
)

family_display <- c(
  CAZyme = "CAZymes", Protease = "Proteases & Peptidases",
  TF = "Transcription Factors", Transporter = "Membrane Transporters",
  Kinase = "Protein Kinases", CYP450 = "Cytochrome P450s",
  SM_BGC = "Secondary Metabolite BGCs", HSP = "Heat-Shock Proteins",
  Mating = "Mating & Sexual Development", Ubiquitin = "Ubiquitin-Proteasome",
  Epigenetic = "Epigenetic Regulators", RasGTPase = "Ras/GTPase Signalling",
  ROS = "Redox & ROS Homeostasis", Autophagy = "Autophagy & Vacuolar",
  Terpene = "Terpene Synthases"
)

family_desc <- c(
  CAZyme = "Biomass degradation & cell-wall remodelling",
  Protease = "Aspartic, cysteine, serine, metallo & threonine proteases",
  TF = "Zn-finger, bZIP, bHLH, Myb, GATA, homeobox, fungal-specific TFs",
  Transporter = "ABC, MFS, P-type ATPase, ion channels, aquaporins",
  Kinase = "ePK, tyrosine-kinase, FHA — signal transduction",
  CYP450 = "Heme-thiolate monooxygenases — detox & secondary metabolism",
  SM_BGC = "NRPS, PKS, terpene synthase, DMATS — BGC backbone enzymes",
  HSP = "Hsp70, Hsp90, sHsp, DnaJ chaperones — stress & development",
  Mating = "Mating-type, pheromone receptors, homeodomain, sexual cycle",
  Ubiquitin = "Ubiquitin, RING-finger, F-box, UCH — protein turnover",
  Epigenetic = "Histones, SET, chromo, bromo, SNF2 — chromatin remodelling",
  RasGTPase = "Ras, Arf, Ran — GTP-dependent signalling",
  ROS = "Catalase, SOD, peroxidase, thioredoxin — redox balance",
  Autophagy = "Atg8, Atg17 — autophagy pathway",
  Terpene = "Class I & II terpene synthases — specialised metabolites"
)

families <- names(family_domains)

# ── Detect available annotation sources ──────────────────────────────────────
cat("[family_annotation] Scanning for annotation sources...\n")

ips_files <- if (nzchar(annot_dir) && dir.exists(annot_dir)) {
  list.files(annot_dir, pattern = "\\.tsv$|\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE)
} else {
  character(0)
}

# ── Parse real InterProScan / Pfam domain hits ───────────────────────────────
# InterProScan TSV columns: 1 protein, 5 signature accession, 6 signature
# description (a minimal 2–3 column protein/domain table is also accepted).
read_ips_hits <- function(files) {
  out <- list()
  for (f in files) {
    df <- tryCatch(
      if (grepl("\\.gz$", f)) {
        read.delim(gzfile(f), header = FALSE, sep = "\t", quote = "",
                   comment.char = "", stringsAsFactors = FALSE, colClasses = "character")
      } else {
        read.delim(f, header = FALSE, sep = "\t", quote = "",
                   comment.char = "", stringsAsFactors = FALSE, colClasses = "character")
      },
      error = function(e) NULL)
    if (is.null(df) || nrow(df) == 0L || ncol(df) < 2L) next
    if (ncol(df) >= 6L) {
      acc <- df[[5]]; desc <- df[[6]]
    } else {
      acc <- df[[2]]; desc <- if (ncol(df) >= 3L) df[[3]] else rep("", nrow(df))
    }
    pid  <- df[[1]]
    keep <- !is.na(pid) & !is.na(acc) & nzchar(pid) & nzchar(acc) &
      !grepl("^(protein|gene|query|target|signature)[_ ]?(id|accession|name)?$", pid, ignore.case = TRUE) &
      !grepl("^(protein|gene|query|target|signature|domain)[_ ]?(id|accession|name)?$", acc, ignore.case = TRUE) &
      !grepl("^#", pid)
    if (!any(keep)) next
    out[[length(out) + 1L]] <- data.frame(protein_id = pid[keep], accession = acc[keep],
                                          description = desc[keep], stringsAsFactors = FALSE)
  }
  if (length(out) == 0L) return(NULL)
  do.call(rbind, out)
}

# Does a TSV hit row match a family domain token? Pfam accessions match on the
# accession itself; CAZy-class codes (GH/GT/PL/CE/AA/CBM) match accession
# prefixes or whole words in the signature description.
domain_match <- function(hits, dom) {
  if (grepl("^PF[0-9]{5}", dom)) {
    sub("\\..*$", "", hits$accession) == sub("\\..*$", "", dom)
  } else {
    grepl(paste0("^", dom, "[0-9_]*(\\b|$)"), hits$accession, ignore.case = TRUE) |
      grepl(paste0("(^|[^A-Za-z0-9])", dom, "[0-9]*([^0-9A-Za-z]|$)"),
            hits$description, ignore.case = TRUE)
  }
}

hits <- if (length(ips_files) > 0L) read_ips_hits(ips_files) else NULL

if (is.null(hits) || nrow(hits) == 0L) {
  if (Sys.getenv("ALLOW_SYNTHETIC", "0") != "1") {
    stop("缺少真实输入: InterProScan/Pfam annotation TSV (ANNOT_DIR) (如需演示数据请设 ALLOW_SYNTHETIC=1)")
  }
  cat("SYNTHETIC DATA ENABLED — output is simulated and MUST NOT be used for scientific interpretation.\n")

  # ── Synthetic demo branch (gated): plausible fungal proteome values ────────
  total_genes <- 12000L
  n_found <- setNames(integer(length(families)), families)
  set.seed(42)
  n_found["CAZyme"]      <- sample(180:350, 1)
  n_found["Protease"]    <- sample(120:280, 1)
  n_found["TF"]          <- sample(200:500, 1)
  n_found["Transporter"] <- sample(300:600, 1)
  n_found["Kinase"]      <- sample(80:180, 1)
  n_found["CYP450"]      <- sample(40:200, 1)
  n_found["SM_BGC"]      <- sample(15:80, 1)
  n_found["HSP"]         <- sample(20:60, 1)
  n_found["Mating"]      <- sample(5:25, 1)
  n_found["Ubiquitin"]   <- sample(60:150, 1)
  n_found["Epigenetic"]  <- sample(30:100, 1)
  n_found["RasGTPase"]   <- sample(20:70, 1)
  n_found["ROS"]         <- sample(15:50, 1)
  n_found["Autophagy"]   <- sample(10:40, 1)
  n_found["Terpene"]     <- sample(3:15, 1)

  member_ids <- setNames(lapply(families, function(fam)
    sprintf("SYNTHETIC_%s_gene%04d", fam, seq_len(n_found[fam]))), families)
  member_domains <- setNames(lapply(families, function(fam)
    setNames(rep(family_domains[[fam]][1], n_found[fam]), member_ids[[fam]])), families)
  overlap_counts <- data.frame(
    Families = 1:5,
    N_Genes  = as.integer(total_genes * c(0.65, 0.22, 0.08, 0.03, 0.02)),
    stringsAsFactors = FALSE)
} else {
  cat(sprintf("[family_annotation] Parsed %d domain hits from %d TSV file(s)\n",
              nrow(hits), length(ips_files)))

  # ── Real per-family membership counts (from the parsed TSV) ────────────────
  n_found        <- setNames(integer(length(families)), families)
  member_ids     <- setNames(vector("list", length(families)), families)
  member_domains <- setNames(vector("list", length(families)), families)
  for (fam in families) {
    fam_hit <- rep(FALSE, nrow(hits))
    for (dom in family_domains[[fam]]) fam_hit <- fam_hit | domain_match(hits, dom)
    ids <- sort(unique(hits$protein_id[fam_hit]))
    member_ids[[fam]] <- ids
    n_found[fam]      <- length(ids)
    if (length(ids) > 0L) {
      lab <- tapply(hits$accession[fam_hit], hits$protein_id[fam_hit],
                    function(x) paste(sort(unique(x)), collapse = ";"))
      member_domains[[fam]] <- as.character(lab[ids])
    } else {
      member_domains[[fam]] <- character(0)
    }
  }

  # ── Genome-size denominator (real count, not assumed) ──────────────────────
  n_prot <- NA_integer_
  if (nzchar(prot_faa) && file.exists(prot_faa)) {
    n_prot <- tryCatch(sum(grepl("^>", readLines(prot_faa, warn = FALSE))), error = function(e) NA_integer_)
  }
  if (is.na(n_prot) || n_prot <= 0L) {
    n_prot <- length(unique(hits$protein_id))
    cat("[family_annotation] PROT_FASTA unavailable — using unique annotated proteins as the genome denominator\n")
  }
  total_genes <- n_prot

  # ── Real family-membership overlap distribution ────────────────────────────
  prot_nfam <- table(unlist(member_ids, use.names = FALSE))
  if (length(prot_nfam) > 0L) {
    ov <- table(pmin(as.integer(prot_nfam), 5L))
    overlap_counts <- data.frame(Families = as.integer(names(ov)),
                                 N_Genes  = as.integer(ov), stringsAsFactors = FALSE)
  } else {
    overlap_counts <- data.frame(Families = 1L, N_Genes = 0L, stringsAsFactors = FALSE)
  }
}

# ── Build catalogue ──────────────────────────────────────────────────────────
catalogue <- data.frame(
  family_id     = families,
  display_name  = family_display[families],
  description   = family_desc[families],
  n_genes       = as.integer(n_found[families]),
  pct_genome    = round(as.integer(n_found[families]) / total_genes * 100, 2),
  pfam_domains  = sapply(family_domains[families], paste, collapse = ";"),
  stringsAsFactors = FALSE
)
write.csv(catalogue, file.path(out_dir, "gene_family_catalogue.csv"), row.names = FALSE)

# ── 1. Gene Family Distribution Bar Plot ─────────────────────────────────────
p1 <- ggplot(catalogue, aes(x = reorder(display_name, n_genes), y = n_genes, fill = display_name)) +
  geom_bar(stat = "identity", color = color_border, linewidth = 0.3, width = 0.8) +
  geom_text(aes(label = paste0(n_genes, " (", pct_genome, "%)")),
            hjust = -0.1, size = 3.2, color = color_text) +
  scale_fill_manual(values = rep(journal_palette, length.out = nrow(catalogue))) +
  coord_flip(ylim = c(0, max(c(catalogue$n_genes, 1L)) * 1.25)) +
  labs(title = "Gene Family Distribution in the Fungal Genome",
       subtitle = paste("Total proteome:", total_genes, "proteins"),
       x = "", y = "Number of Genes") +
  theme_journal() + theme(legend.position = "none")
ggsave(file.path(out_dir, "gene_family_distribution.pdf"), p1, width = 11, height = 7, device = "pdf")

# ── 2. Family Overlap Bar Plot ───────────────────────────────────────────────
# Genes can belong to multiple families (e.g., a CYP450 in an SM BGC)
p2 <- ggplot(overlap_counts, aes(x = factor(Families), y = N_Genes, fill = factor(Families))) +
  geom_bar(stat = "identity", color = color_border, linewidth = 0.3) +
  scale_fill_manual(values = c("#BDC3C7", journal_palette[1], journal_palette[3],
                                journal_palette[5], journal_palette[7])) +
  labs(title = "Gene Family Membership Overlap",
       subtitle = "Number of gene families each annotated gene belongs to",
       x = "Number of Gene Families", y = "Number of Genes") +
  theme_journal() + theme(legend.position = "none")
ggsave(file.path(out_dir, "family_overlap_distribution.pdf"), p2, width = 7, height = 5, device = "pdf")

# ── 3. Per-family Pfam Domain Composition ────────────────────────────────────
domain_data <- list()
for (fam in families) {
  doms <- family_domains[[fam]]
  for (d in doms) {
    domain_data[[length(domain_data) + 1]] <- data.frame(
      Family = family_display[fam], Domain = d, stringsAsFactors = FALSE
    )
  }
}
domain_df <- bind_rows(domain_data)
domain_summary <- domain_df %>% count(Family, name = "n_domains")

p3 <- ggplot(domain_summary, aes(x = reorder(Family, n_domains), y = n_domains, fill = Family)) +
  geom_bar(stat = "identity", color = color_border, linewidth = 0.3) +
  scale_fill_manual(values = rep(journal_palette, length.out = nrow(domain_summary))) +
  coord_flip() +
  labs(title = "Pfam Domain Coverage per Gene Family",
       subtitle = "Number of Pfam domains used to define each family",
       x = "", y = "Number of Pfam Domains") +
  theme_journal() + theme(legend.position = "none")
ggsave(file.path(out_dir, "family_pfam_coverage.pdf"), p3, width = 9, height = 7, device = "pdf")

# ── 4. Write per-family member lists (real member IDs from the TSV) ──────────
for (fam in families) {
  ids <- member_ids[[fam]]
  members <- data.frame(
    gene_id   = ids,
    family    = rep(fam, length(ids)),
    pfam_hits = member_domains[[fam]],
    stringsAsFactors = FALSE
  )
  write.csv(members, file.path(out_dir, "family_members", paste0(fam, "_members.csv")),
            row.names = FALSE)
}

cat(sprintf("[family_annotation] Catalogue: %d families, %d annotated family memberships (%d unique proteins)\n",
            length(families), sum(n_found), length(unique(unlist(member_ids)))))
