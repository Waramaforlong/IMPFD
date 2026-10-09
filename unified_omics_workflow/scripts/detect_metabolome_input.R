#!/usr/bin/env Rscript
# ============================================================================
# detect_metabolome_input.R
# Auto-detect metabolomics input type and normalise to the standard
# feature-matrix format expected by downstream R analysis.
#
# Input formats supported:
#   1. Pre-processed CSV matrix  (meta-matrix.csv style)
#        -- Column 1 : metabolite identifiers
#        -- Remaining columns : sample abundances
#        -- Optional first data row whose first cell == "Label" or whose values
#           are single characters (group labels) is stripped.
#
#   2. MS-DIAL identification/alignment export table
#        Recognised by the presence of ≥3 of these MS-DIAL header tokens:
#        "Alignment ID", "Average Rt(min)", "Average Mz",
#        "Metabolite name", "Adduct type", "Fill %", "MS/MS assigned",
#        "INCHIKEY", "InChIKey"
#
# Usage:
#   Rscript detect_metabolome_input.R  <input.csv>  <output_matrix.csv>
#                                      [sankey_inchikeys.txt]
#
# Outputs:
#   <output_matrix.csv>       – standard feature × sample matrix
#   [sankey_inchikeys.txt]    – one InChIKey per line (written only when the
#                               input is an MS-DIAL table with InChIKey column)
#   Prints "FORMAT:<type>" to stdout so the shell wrapper can branch.
# ============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  cat("Usage: Rscript detect_metabolome_input.R <input.csv> <output_matrix.csv> [sankey.txt]\n",
      file = stderr())
  quit(status = 2)
}
input_csv  <- args[1]
output_csv <- args[2]
sankey_out <- if (length(args) >= 3) args[3] else NULL

# ── read raw lines to detect format before full parse ──────────────────────
raw_lines <- readLines(input_csv, n = 5, warn = FALSE)
# strip UTF-8 BOM
raw_lines[1] <- sub("^\xef\xbb\xbf", "", raw_lines[1])
header_line  <- tolower(raw_lines[1])

MSDIAL_TOKENS <- c("alignment id", "average rt", "average mz",
                   "metabolite name", "adduct type", "fill %",
                   "ms/ms assigned", "inchikey")
n_matches <- sum(sapply(MSDIAL_TOKENS, function(tok) grepl(tok, header_line, fixed = TRUE)))
is_msdial <- n_matches >= 3

# ── helper: write standard matrix ──────────────────────────────────────────
write_matrix <- function(mat, feat_names) {
  out_df <- as.data.frame(mat, stringsAsFactors = FALSE)
  out_df <- cbind(feature_id = feat_names, out_df, stringsAsFactors = FALSE)
  write.csv(out_df, output_csv, row.names = FALSE, quote = TRUE)
}

if (is_msdial) {
  # ── MS-DIAL branch ─────────────────────────────────────────────────────────
  cat("FORMAT:MSDIAL\n")
  raw <- read.csv(input_csv, check.names = FALSE, stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM", comment.char = "")

  # Locate key columns (case-insensitive)
  ci <- function(df, pattern) {
    hits <- grep(pattern, colnames(df), ignore.case = TRUE)
    if (length(hits)) hits[1] else NA_integer_
  }
  name_col  <- ci(raw, "metabolite.name")
  id_col    <- ci(raw, "alignment.id")
  ik_col    <- ci(raw, "inchikey")

  # Sample columns: numeric columns that don't match known metadata tokens
  meta_tokens <- c("alignment", "average", "metabolite", "adduct", "fill",
                   "ms/ms", "inchikey", "smiles", "formula", "ontology",
                   "reference", "s/n", "annotation", "matched", "dot",
                   "reverse", "presence", "total", "unique", "comment",
                   "post", "fragmentation", "isotope")
  is_sample_col <- !sapply(tolower(colnames(raw)), function(cn)
    any(sapply(meta_tokens, function(tok) startsWith(cn, tok) || grepl(tok, cn))))
  sample_cols <- which(is_sample_col)

  # Require at least 2 sample columns
  if (length(sample_cols) < 2) {
    # Fallback: take all numeric columns
    sample_cols <- which(sapply(raw, function(x) {
      suppressWarnings(sum(!is.na(as.numeric(as.character(x)))) > nrow(raw) * 0.5)
    }))
  }

  # Build feature IDs
  if (!is.na(name_col)) {
    feat_ids <- as.character(raw[[name_col]])
  } else if (!is.na(id_col)) {
    feat_ids <- paste0("feature_", raw[[id_col]])
  } else {
    feat_ids <- paste0("feature_", seq_len(nrow(raw)))
  }
  # Replace empty / "Unknown" names
  feat_ids[is.na(feat_ids) | trimws(feat_ids) == "" |
             tolower(trimws(feat_ids)) == "unknown"] <- paste0("unknown_", seq_len(nrow(raw)))[
    is.na(feat_ids) | trimws(feat_ids) == "" |
      tolower(trimws(feat_ids)) == "unknown"]

  mat <- as.matrix(apply(raw[, sample_cols, drop = FALSE], 2,
                         function(x) suppressWarnings(as.numeric(as.character(x)))))
  mat[is.na(mat)] <- 0
  rownames(mat) <- feat_ids

  # Remove all-zero rows
  keep <- rowSums(mat) > 0
  mat       <- mat[keep, , drop = FALSE]
  feat_ids  <- feat_ids[keep]

  write_matrix(mat, feat_ids)

  # Write InChIKey list for KEGG/Sankey analysis
  if (!is.na(ik_col) && !is.null(sankey_out)) {
    iks <- as.character(raw[[ik_col]])[keep]
    iks <- iks[!is.na(iks) & nchar(trimws(iks)) >= 14 &
                 tolower(trimws(iks)) != "null" &
                 tolower(trimws(iks)) != "n/a"]
    # Attach metabolite name as second column where available
    names_for_ik <- feat_ids[keep][match(iks, as.character(raw[[ik_col]])[keep])]
    writeLines(paste0(iks, "\t", names_for_ik), sankey_out)
    cat("  [detect] InChIKey list written:", length(iks), "entries ->", sankey_out, "\n",
        file = stderr())
  }

} else {
  # ── Standard CSV matrix branch ─────────────────────────────────────────────
  cat("FORMAT:MATRIX\n")
  raw <- read.csv(input_csv, check.names = FALSE, stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")

  feat_ids <- as.character(raw[[1]])
  data_mat <- raw[, -1, drop = FALSE]

  # Drop "Label" row if present (first row with single-char values used as group labels)
  label_row <- which(toupper(trimws(feat_ids)) == "LABEL")
  if (length(label_row) == 0) {
    # Also detect a row where >80 % of values are single letters
    is_label <- sapply(seq_len(nrow(data_mat)), function(i) {
      vals <- as.character(unlist(data_mat[i, ]))
      mean(nchar(trimws(vals)) == 1 & grepl("^[A-Za-z]$", trimws(vals))) > 0.8
    })
    label_row <- which(is_label)
  }
  if (length(label_row) > 0) {
    data_mat <- data_mat[-label_row, , drop = FALSE]
    feat_ids <- feat_ids[-label_row]
  }

  mat <- as.matrix(apply(data_mat, 2,
                         function(x) suppressWarnings(as.numeric(as.character(x)))))
  mat[is.na(mat)] <- 0
  rownames(mat) <- feat_ids

  write_matrix(mat, feat_ids)
}

cat("  [detect] Output matrix written:", nrow(mat), "features x",
    ncol(mat), "samples ->", output_csv, "\n", file = stderr())
