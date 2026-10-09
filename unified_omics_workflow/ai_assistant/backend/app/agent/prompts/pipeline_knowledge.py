"""
Structured pipeline knowledge: parameter schemas, module combinations,
expected output structure and common error patterns.

This module is reference documentation maintained alongside the agent code.
It is NOT currently imported at runtime and no retrieval/RAG pipeline is
implemented — the agent's live instructions are in system_prompt.py.
"""

# ---------------------------------------------------------------------------
# Parameter schemas — what each tool's parameters field accepts
# ---------------------------------------------------------------------------

PIPELINE_PARAMETER_SCHEMA = {
    "type": "object",
    "properties": {
        "modules": {
            "type": "array",
            "items": {
                "type": "string",
                "enum": [
                    "transcriptome",
                    "metabolome",
                    "integration",
                    "comparative-trans",
                    "comparative-metab",
                    "comparative-integ",
                ],
            },
            "description": "Analysis modules to run",
        },
        "transcriptome_mode": {
            "type": "string",
            "enum": ["basic", "family-aware"],
            "description": "Transcriptome analysis depth. basic=21-step pipeline; family-aware=+12 gene families",
        },
        "gene_families": {
            "type": "string",
            "description": "Gene families to analyze (comma-separated), or 'all'. Options: CAZymes,TFs,transporters,kinases,CYP450,BGCs,HSPs,mating,ubiquitin,epigenetic,proteases,signal",
        },
        "rna_seq_dir": {
            "type": "string",
            "description": "Absolute path to directory containing paired-end FASTQ files",
        },
        "ref_dir": {
            "type": "string",
            "description": "Absolute path to reference genome directory (FASTA + GTF/GFF)",
        },
        "gene_matrix": {
            "type": "string",
            "description": "Absolute path to pre-computed gene expression matrix CSV (gene_id rows, sample columns). Skips RNA-seq upstream alignment.",
        },
        "raw_dir": {
            "type": "string",
            "description": "Absolute path to raw mzML/wiff/wiff2 files. File naming: pos-<Grp>-<Rep>.mzML or neg-<Grp>-<Rep>.mzML",
        },
        "metab_input": {
            "type": "string",
            "description": "Absolute path to MS-DIAL export CSV or pre-made metabolite x sample matrix CSV",
        },
        "db_dir": {
            "type": "string",
            "description": "Absolute path to spectral database directory (.msp / .mgf files)",
        },
        "sankey_file": {
            "type": "string",
            "description": "Absolute path to InChIKey list (one per line) for KEGG/Sankey analysis",
        },
        "metab_engine": {
            "type": "string",
            "enum": ["auto", "mzml", "matrix-standard", "matrix-extended"],
            "description": "Metabolome engine: auto detects from input format; mzml for raw LC-MS files; matrix-standard for MS-DIAL/pre-made; matrix-extended adds XGBoost/LASSO",
        },
        "nq_ref": {
            "type": "string",
            "description": "Nine-quadrant reference group identifier, e.g. 'A' (default: first alphabetical group)",
        },
        "nq_treat": {
            "type": "string",
            "description": "Nine-quadrant treatment/comparison group identifier, e.g. 'E' (default: last alphabetical group)",
        },
        "species_config": {
            "type": "string",
            "description": "Absolute path to multi-species config CSV with columns: species_id, genome, gtf, rna_dir, label",
        },
        "species_tree": {
            "type": "string",
            "description": "Absolute path to Newick-format species tree for phylo-aware analysis",
        },
        "feature_merge_mode": {
            "type": "string",
            "enum": ["union", "intersection", "ref-guided"],
            "description": "How to merge metabolome features across species",
        },
        "reference_species": {
            "type": "string",
            "description": "Reference species ID for ref-guided feature merging",
        },
        "batch_correction": {
            "type": "string",
            "enum": ["combat", "none"],
            "description": "Batch correction method for cross-species metabolome",
        },
        "output": {
            "type": "string",
            "description": "Output root directory (default: auto-generated timestamped dir)",
        },
        "threads": {
            "type": "string",
            "description": "Number of CPU threads (default: 8)",
        },
        "palette": {
            "type": "string",
            "enum": ["nature", "science", "cell", "coastal"],
            "description": "Color palette for figures (default: nature)",
        },
        "comparative_mode": {
            "type": "string",
            "enum": ["single", "multi", "both"],
            "description": "Comparative analysis mode: single=same-species multi-stage, multi=multi-species same-condition, both=full factorial",
        },
        "transcriptome_steps": {
            "type": "string",
            "description": "Specific transcriptome step to run or resume from, e.g. '--from de' or '--step wgcna'",
        },
        "spatial_input": {
            "type": "string",
            "description": "Absolute path to spatial transcriptomics data directory (10X Visium/Stereo-seq/generic). Expected: counts.csv + coords.csv (or Visium spatial/ layout).",
        },
        "spatial_technology": {
            "type": "string",
            "enum": ["auto", "visium", "stereoseq", "generic"],
            "description": "Spatial technology: auto detects from directory structure; visium for 10X Visium; stereoseq for Stereo-seq; generic for counts.csv+coords.csv.",
        },
        "spatial_resolution": {
            "type": "string",
            "description": "Clustering resolution for spatial domains (default: 0.8). Higher values = more clusters.",
        },
        "epitrans_input": {
            "type": "string",
            "description": "Absolute path to epitranscriptomics data directory. Expected: peaks.bed + counts.csv (or BAM files for peak calling).",
        },
        "epitrans_modification": {
            "type": "string",
            "enum": ["m6A", "m5C", "hm5C", "psi", "all"],
            "description": "RNA modification type to analyze: m6A (N6-methyladenosine), m5C (5-methylcytosine), hm5C (5-hydroxymethylcytosine), psi (pseudouridine), or all.",
        },
        "epitrans_peak_fdr": {
            "type": "string",
            "description": "FDR cutoff for peak calling (default: 0.05).",
        },
    },
}

# ---------------------------------------------------------------------------
# Module dependency graph (which modules typically combine)
# ---------------------------------------------------------------------------

MODULE_COMBOS = {
    "transcriptome_only": {
        "modules": ["transcriptome"],
        "typical_use": "Standard RNA-seq analysis for a single species",
        "required_inputs": ["rna_seq_dir", "ref_dir"],
        "alternative_inputs": ["gene_matrix"],
        "estimated_time": "2-8 hours (depending on genome size and read depth)",
    },
    "metabolome_only": {
        "modules": ["metabolome"],
        "typical_use": "LC-MS metabolomics analysis",
        "required_inputs": [["raw_dir", "db_dir"], ["metab_input"]],
        "estimated_time": "1-6 hours",
    },
    "transcriptome_metabolome_integration": {
        "modules": ["transcriptome", "metabolome", "integration"],
        "typical_use": "Full multi-omics analysis with integration",
        "required_inputs": ["rna_seq_dir", "ref_dir", "raw_dir", "db_dir"],
        "estimated_time": "4-16 hours",
    },
    "integration_only": {
        "modules": ["integration"],
        "typical_use": "Integrate pre-existing gene and metabolite matrices",
        "required_inputs": ["gene_matrix", "metab_input"],
        "estimated_time": "30-90 minutes",
    },
    "comparative_full": {
        "modules": ["comparative-trans", "comparative-metab", "comparative-integ"],
        "typical_use": "Multi-species comparative omics",
        "required_inputs": ["species_config"],
        "estimated_time": "6-24 hours",
    },
    "spatial_transcriptome": {
        "modules": ["spatial-trans"],
        "typical_use": "Spatial gene expression analysis of fungal tissue sections",
        "required_inputs": ["spatial_input"],
        "estimated_time": "1-4 hours",
    },
    "epitranscriptomics": {
        "modules": ["epitrans"],
        "typical_use": "Fungal RNA modification profiling (m6A, m5C, etc.)",
        "required_inputs": ["epitrans_input"],
        "estimated_time": "2-6 hours",
    },
}

# ---------------------------------------------------------------------------
# Output directory structure (what the pipeline produces)
#
# 说明: 以下为典型示例结构，仅用于参数构造参考；实际运行输出了哪些目录/文件
# 取决于所用模块与参数。判断结果是否存在必须以实际运行输出为准——应先通过
# query_results 列出文件清单，再用 get_file_content 读取真实内容，不得依据
# 本结构假设某文件已生成。
# NOTE: This is a typical example structure only. Actual outputs depend on the
# modules/parameters used; always treat the real files produced by a run as
# authoritative.
# ---------------------------------------------------------------------------

EXPECTED_OUTPUT_STRUCTURE = {
    "transcriptome": {
        "figures/": "PCA plots, heatmaps, volcano plots (PNG/PDF)",
        "DE_results/": "DESeq2 differential expression tables (CSV)",
        "machine_learning/": "RF/SVM feature importance plots",
        "wgcna/": "WGCNA module dendrograms, module-trait heatmaps",
        "enrichment/": "GO/KEGG enrichment tables and dot plots",
        "alternative_splicing/": "rMATS splicing event tables",
        "gene_families/": "Per-family DE, heatmaps, clustering (family-aware mode only)",
    },
    "metabolome": {
        "stats_results/figures/": "PCA, OPLS-DA score plots, volcano plots",
        "stats_results/tables/": "Differential metabolite tables",
        "machine_learning/": "RF/GBM/SVM/LASSO ROC curves and importance plots",
        "kegg_pathways/": "KEGG enrichment Sankey diagrams (HTML)",
        "identification/": "Metabolite identification results (mzML engine)",
    },
    "integration": {
        "harmonised/": "Sample-name harmonized matrices",
        "association_results/": "O2PLS plots, nine-quadrant plots, WGCNA module-metabolite heatmaps",
    },
    "spatial_transcriptome": {
        "figures/": "QC metrics, spatial PCA/UMAP, spatial clusters, SVG heatmaps, spatial trajectory",
        "tables/": "spot QC, cluster assignments, SVGs, spatial DE markers, domain annotations",
    },
    "epitranscriptomics": {
        "figures/": "Peak QC, volcano plot, motif analysis, enrichment dot plot, metagene heatmap, regulator heatmap",
        "tables/": "peak annotation, differential methylation, motif enrichment, functional enrichment, regulator expression",
    },
}

# ---------------------------------------------------------------------------
# Common error messages and their resolutions
# ---------------------------------------------------------------------------

COMMON_ERRORS = {
    "Missing prerequisites": {
        "pattern": "Missing prerequisites:",
        "cause": "R or Python3 not installed",
        "fix": "Install R (>=4.0) and Python (>=3.9)",
    },
    "genome index not found": {
        "pattern": "HISAT2 index",
        "cause": "Reference genome not indexed",
        "fix": "Ensure ref_dir contains HISAT2 index files (*.1.ht2)",
    },
    "No such file": {
        "pattern": "No such file or directory",
        "cause": "Input path does not exist or is not mounted in the container",
        "fix": "Check path spelling; ensure volume is mounted in Docker",
    },
    "sample name mismatch": {
        "pattern": "does not match",
        "cause": "Sample names differ between transcriptome and metabolome data",
        "fix": "The pipeline auto-harmonizes; check results/harmonised/ for mapping",
    },
}
