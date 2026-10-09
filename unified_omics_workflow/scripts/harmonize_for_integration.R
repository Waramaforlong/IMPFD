#!/usr/bin/env Rscript
# ============================================================================
# harmonize_for_integration.R
# Prepare gene and metabolite matrices for the two-omics integration engine.
#
# The integration engine (integration_association.R) intersects samples by
# *exact* column-name match and infers the group label by stripping digits
# from each sample name. Upstream modules, however, use different sample-naming
# conventions:
#     transcriptome output : A1, A2, A3          (no separator)
#     mzML metabolome       : A-1, A-2, ...        (dash, ion-mode stripped)
#     MS-DIAL / matrix      : A1..A5  or  A-1..A-5
# Left unharmonised, intersect() finds zero common samples and the whole
# integration silently collapses. This script canonicalises both sets of
# sample names (strip non-alphanumerics, upper-case) and emits matrices whose
# columns are guaranteed to line up.
#
# Usage:
#   Rscript harmonize_for_integration.R <gene_matrix.csv> <metab_matrix.csv> \
#           <out_dir> [ref_group] [treat_group]
#
# Writes <out_dir>/gene-matrix.csv and <out_dir>/meta-matrix.csv (Label row
# prepended) using the canonical, intersected sample set.
# ============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("Usage: Rscript harmonize_for_integration.R <gene_matrix.csv> <metab_matrix.csv> <out_dir> [ref] [treat]\n",
      file = stderr())
  quit(status = 2)
}
gene_csv  <- args[1]
metab_csv <- args[2]
out_dir   <- args[3]
ref_grp   <- if (length(args) >= 4) args[4] else NA_character_
treat_grp <- if (length(args) >= 5) args[5] else NA_character_

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

canon <- function(x) toupper(gsub("[^A-Za-z0-9]", "", as.character(x)))
grp_of <- function(x) sub("[0-9]+$", "", x)   # canonical name -> group letter(s)

read_clean <- function(path) {
  df <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                 fileEncoding = "UTF-8-BOM")
  ids <- as.character(df[[1]])
  mat <- df[, -1, drop = FALSE]
  # Drop any "Label" / single-character group row
  lab <- which(toupper(trimws(ids)) == "LABEL")
  if (length(lab) == 0) {
    is_lab <- vapply(seq_len(nrow(mat)), function(i) {
      v <- trimws(as.character(unlist(mat[i, ])))
      mean(nchar(v) == 1 & grepl("^[A-Za-z]$", v)) > 0.8
    }, logical(1))
    lab <- which(is_lab)
  }
  if (length(lab) > 0) { mat <- mat[-lab, , drop = FALSE]; ids <- ids[-lab] }
  mat <- as.data.frame(lapply(mat, function(x) suppressWarnings(as.numeric(as.character(x)))),
                       check.names = FALSE)
  rownames(mat) <- make.unique(ids)
  mat
}

gene <- read_clean(gene_csv)
metab <- read_clean(metab_csv)

# Canonicalise sample (column) names
gene_canon  <- canon(colnames(gene))
metab_canon <- canon(colnames(metab))
colnames(gene)  <- gene_canon
colnames(metab) <- metab_canon

# Collapse accidental duplicate canonical names (keep first)
gene  <- gene[,  !duplicated(colnames(gene)),  drop = FALSE]
metab <- metab[, !duplicated(colnames(metab)), drop = FALSE]

common <- intersect(colnames(gene), colnames(metab))
common <- common[order(grp_of(common), common)]

if (length(common) < 3) {
  cat(sprintf(paste0("ERROR: only %d sample(s) shared between transcriptome and metabolome ",
                     "after name canonicalisation.\n  gene samples : %s\n  metab samples: %s\n",
                     "  The integration step needs >=3 matched samples. Check that both omics ",
                     "use compatible <Group><Replicate> sample naming.\n"),
              length(common),
              paste(colnames(gene),  collapse = ", "),
              paste(colnames(metab), collapse = ", ")), file = stderr())
  quit(status = 3)
}

gene_out  <- gene[,  common, drop = FALSE]
metab_out <- metab[, common, drop = FALSE]
groups    <- grp_of(common)

cat(sprintf("[harmonize] %d common samples across %d groups (%s)\n",
            length(common), length(unique(groups)),
            paste(unique(groups), collapse = ", ")), file = stderr())
cat(sprintf("[harmonize] genes: %d | metabolites: %d\n",
            nrow(gene_out), nrow(metab_out)), file = stderr())

# Report ref/treat availability for the nine-quadrant step
if (!is.na(ref_grp) && !(ref_grp %in% groups))
  cat(sprintf("[harmonize] WARNING: reference group '%s' not among samples.\n", ref_grp),
      file = stderr())
if (!is.na(treat_grp) && !(treat_grp %in% groups))
  cat(sprintf("[harmonize] WARNING: treatment group '%s' not among samples.\n", treat_grp),
      file = stderr())

# ── Write gene-matrix.csv ──────────────────────────────────────────────────
gene_df <- cbind(gene_id = rownames(gene_out), gene_out)
write.csv(gene_df, file.path(out_dir, "gene-matrix.csv"),
          row.names = FALSE, quote = TRUE)

# ── Write meta-matrix.csv with a Label row (integration engine strips it) ──
label_row <- c("Label", groups)
meta_path <- file.path(out_dir, "meta-matrix.csv")
# Build full data frame including Label row, then write with proper quoting
label_df  <- as.data.frame(matrix(groups, nrow = 1),
                            stringsAsFactors = FALSE)
colnames(label_df) <- common
label_df  <- cbind(data.frame(meta = "Label", stringsAsFactors = FALSE),
                   label_df)
metab_df  <- cbind(data.frame(meta = rownames(metab_out), stringsAsFactors = FALSE),
                   as.data.frame(metab_out, stringsAsFactors = FALSE))
colnames(metab_df)[1] <- "meta"
combined  <- rbind(label_df, metab_df)
write.csv(combined, meta_path, row.names = FALSE)

cat(sprintf("[harmonize] wrote %s and %s\n",
            file.path(out_dir, "gene-matrix.csv"), meta_path), file = stderr())
