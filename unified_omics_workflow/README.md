# Unified Fungal Multi-Omics Workflow

Automated single-entrypoint pipeline integrating:

- **Transcriptome** — full RNA-seq (FastQC → HISAT2 → featureCounts → DESeq2 → WGCNA → ML → Sankey)
- **Metabolome** — dual-mode LC-MS (mzML/wiff raw → feature detection → OPLS-DA → enrichment → ML)
  **or** MS-DIAL identification table / pre-made matrix (PCA → OPLS-DA → volcano → RF → KEGG/Sankey)
- **Integration** — O2PLS · Pearson correlation heatmap · nine-quadrant plot · WGCNA

---

## Quick start

```bash
# Integration only — two pre-made matrices
bash run_workflow.sh \
  --gene-matrix gene-matrix.csv \
  --metab-input meta-matrix.csv

# Full pipeline — raw RNA-seq + raw mzML + integration
bash run_workflow.sh \
  --rna-seq-dir ./rna-seq \
  --ref-dir ./genome \
  --raw-dir ./metabolomics_raw \
  --db-dir ./spectral_databases

# MS-DIAL export + existing gene matrix → integration
bash run_workflow.sh \
  --gene-matrix gene-matrix.csv \
  --metab-input msdial_AlignmentResult.csv

# Dry-run to check inputs/modules before executing
bash run_workflow.sh --gene-matrix gene.csv --metab-input meta.csv --dry-run
```

---

## Input formats

### Gene / transcriptome matrix

Standard feature × sample CSV. First column = gene identifier, remaining columns = samples. Column names must follow `<Group><Replicate>` (e.g. `A1`, `B3`, `E5`) — numbers-only suffix is the replicate.

```
gene_id,A1,A2,A3,B1,B2,B3,...gene_001,40.2,32.3,51.2,...
```

### Metabolome — two formats, auto-detected

**Format 1 — MS-DIAL identification / alignment export**  
Recognised by MS-DIAL header tokens (`Alignment ID`, `Average Mz`, `Metabolite name`, etc.).  
InChIKey column is automatically extracted into a Sankey/KEGG input file.

```
Alignment ID,Average Rt(min),Average Mz,Metabolite name,...,INCHIKEY,A1,A2,...
1,1.23,167.05,L-Phenylalanine,...,COLNVLDHVKWLRT-...,1234,987,...
```

**Format 2 — Pre-made feature × sample matrix**  
First column = metabolite identifier, optional `Label` row with group letters is stripped automatically.

```
meta,A1,A2,A3,B1,...
Label,A,A,A,B,...       ← optional, removed automatically
meta1,1.30,1.27,...
meta2,-0.87,-0.59,...
```

### Raw mzML / wiff / wiff2

Files in `--raw-dir` must be named `pos-<Group>-<Rep>.mzML` / `neg-<Group>-<Rep>.mzML`  
(e.g. `pos-A-1.mzML`, `neg-B-3.wiff2`). Positive and negative ion modes are processed independently then merged.

---

## Outputs

All outputs are written under `--output` (default: `results_<timestamp>/`).

```
results_YYYYMMDD_HHMMSS/
  transcriptome/               RNA-seq analysis outputs
    gene-matrix.csv            Normalised expression matrix (integration input)
    figures/                   Volcano plots, heatmaps, PCA, WGCNA, Sankey…
    DE_results/                DESeq2 tables
    machine_learning/
    wgcna/
    transcriptome.log
  metabolome/    stats_results/             PCA, OPLS-DA, volcano, heatmap, RF, KEGG, Sankey
      figures/
      tables/
    metabolome.log
  integration/
    harmonised/                Sample-aligned gene-matrix.csv + meta-matrix.csv
    association_results/
      01_O2PLS_score_plot.pdf
      02_O2PLS_loading_plot.pdf
      03_O2PLS_variance.pdf
      04_correlation_heatmap.pdf
      05_nine_quadrant_plot.pdf
      06_WGCNA_sample_dendrogram.pdf
      07_WGCNA_soft_threshold.pdf
      08_WGCNA_module_dendrogram.pdf
      09_WGCNA_module_metabolite_heatmap.pdf
      10_WGCNA_MM_vs_GS.pdf
      11_WGCNA_eigengene_barplot.pdf
      12_composite_figure.pdf
    integration.log
```

---

## All options

| Option | Description |
|---|---|
| `--modules <list>` | `transcriptome,metabolome,integration` or `auto` (default) |
| `--rna-seq-dir <dir>` | Paired-end FASTQ files |
| `--ref-dir <dir>` | Genome FASTA + annotation (GTF/GFF) |
| `--gene-matrix <csv>` | Pre-computed expression matrix; skips upstream RNA-seq |
| `--transcriptome-steps <s>` | Forwarded to engine, e.g. `--from de` |
| `--metab-input <csv>` | MS-DIAL table or pre-made metabolome matrix |
| `--raw-dir <dir>` | Raw mzML/wiff/wiff2 files |
| `--db-dir <dir>` | Spectral databases for mzML engine (.msp/.mgf) |
| `--sankey-file <txt>` | InChIKey list (auto-generated from MS-DIAL export) |
| `--metab-engine <name>` | `auto`\|`mzml`\|`matrix-standard`\|`matrix-extended` |
| `--nq-ref <group>` | Nine-quadrant reference group (default: first group) |
| `--nq-treat <group>` | Nine-quadrant treatment group (default: last group) |
| `--output <dir>` | Output root directory |
| `--threads <n>` | Parallel threads (default: 8) |
| `--palette <name>` | `nature`\|`science`\|`cell`\|`coastal` |
| `--config <file>` | Source extra `KEY=VALUE` overrides from a file |
| `--dry-run` | Print plan without executing |
---

## Prerequisites

| Tool | Purpose |
|---|---|
| **R ≥ 4.2** | All R-based analyses |
| **Python 3** | mzML feature detection, metadata generation |
| **Rscript packages** (auto-installed) | ggplot2, OmicsPLS, WGCNA, ComplexHeatmap, ropls, randomForest, … |
| FastQC, HISAT2, samtools, featureCounts | Transcriptome upstream (skipped with `--gene-matrix`) |
| pyOpenMS / pymzml | mzML feature extraction (skipped with `--metab-input`) |
| msconvert / Docker ProteoWizard | wiff → mzML conversion (optional) |

Install R packages (run once):

```r
install.packages(c("BiocManager","ggplot2","ggrepel","dplyr","tidyr",
  "pheatmap","RColorBrewer","patchwork","scales","randomForest","caret",
  "ggalluvial","jsonlite","httr","FactoMineR","viridis"))
BiocManager::install(c("OmicsPLS","WGCNA","ComplexHeatmap","ropls"))
```

---

## Configuration file

Edit `config/workflow.config` (KEY=VALUE) and pass it with `--config config/workflow.config`, or set keys directly in the environment.

---

## Bugs fixed vs original scripts

| Module | Original bug | Fix |
|---|---|---|
| Integration | `meta-matrix.csv` and `gene-matrix.csv` paths hard-coded | Now `INTEGRATION_GENE_CSV` / `INTEGRATION_META_CSV` env vars |
| Integration | `rownames(meta_raw)` re-read from disk after coercion, corrupting IDs when Label row was absent | Fixed to track IDs before any coercion |
| Integration | Nine-quadrant fold change hard-coded to group `A` vs `E`; NaN for any other group structure | Now auto-detects first/last group; overridable via `NQ_REF`/`NQ_TREAT` |
| Integration | `results/` output path hard-coded; script must be run from its own directory | All output paths use `RESULTS_DIR` variable |
| mzML engine | `count` counter inside `while read` subshell never propagated back | Informational only; documented |
| mzML engine | External table validation passes even on Python non-zero exit | Validation now gates on file existence after the call |
| All engines | Sample-name mismatch between transcriptome (`A1`) and metabolome (`A-1`) caused silent empty integration | `harmonize_for_integration.R` canonicalises names before intersect |
