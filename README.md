# IMPFD v1.0 — Fungal Development Multi-Omics Integrated Analysis Platform

**真菌发育多组学整合分析平台**

Automated single-entrypoint pipeline integrating transcriptome, metabolome, and multi-omics analysis for fungal developmental research.

## Authors

- **Waramaforlong** <nolokuzy@nwafu.edu.cn> — Primary Author & Copyright Holder
- **jackeqee** <jackeqee@gmail.com> — Co-Author

## Project Structure

```
├── unified_omics_workflow/     # Main multi-omics analysis pipeline
│   ├── run_workflow.sh         # Single entrypoint orchestrator (1149 lines)
│   ├── README.md               # Detailed documentation
│   ├── config/                 # Configuration files
│   ├── scripts/                # Analysis scripts (R, Python, Bash)
│   │   └── engines/            # Domain-specific analysis engines
│   │       ├── transcriptome_pipeline.sh      # Full RNA-seq pipeline (5803 lines)
│   │       ├── metabolome_mzml_pipeline.sh    # mzML metabolome pipeline (3032 lines)
│   │       ├── gene_family_multiomics.py      # Gene family multi-omics (846 lines)
│   │       ├── epitranscriptome_pipeline.R     # Epitranscriptome analysis (1016 lines)
│   │       ├── gene_families/                 # Gene family analysis suite
│   │       ├── comparative_genomics/          # Comparative genomics tools
│   │       └── developmental_dl/              # Deep learning integration
│   └── ai_assistant/           # AI-powered web assistant
│       ├── backend/            # FastAPI + LangChain backend
│       ├── frontend/           # React + TypeScript frontend
│       └── nginx/              # Nginx reverse proxy
└── fungal_digital_cell/        # Fungal digital cell modeling
    └── huangjianshouqing/      # Gene-metabolite network analysis
```

## Core Modules

### Transcriptome
Full RNA-seq pipeline: FastQC → HISAT2 → featureCounts → DESeq2 → WGCNA → ML → Sankey

### Metabolome
Dual-mode LC-MS: mzML/wiff raw → feature detection → OPLS-DA → enrichment → ML

### Integration
O2PLS · Pearson correlation heatmap · Nine-quadrant plot · WGCNA

### AI Assistant
FastAPI + React + TypeScript + LangChain + Ollama — natural language pipeline control

### Extended Modules
- Spatial Transcriptomics (10X Visium / Stereo-seq)
- Epitranscriptomics (MeRIP-seq / m6A-seq)
- Comparative Genomics (orthology · phylogenetics · synteny)
- Proteomics (MaxQuant / DIA-NN / PTM analysis)
- 3D Multi-Omics Integration (time-series × three omics)

## Quick Start

```bash
# Integration only
bash run_workflow.sh --gene-matrix gene-matrix.csv --metab-input meta-matrix.csv

# Full pipeline
bash run_workflow.sh --rna-seq-dir ./rna-seq --ref-dir ./genome \
    --raw-dir ./metabolomics_raw --db-dir ./spectral_databases
```

## Tech Stack

Python · R · Bash · FastAPI · React · TypeScript · LangChain · Ollama

## Color Palettes

Nature | Science | Cell | Coastal (academic journal-quality visualizations)

## License

MIT License — Copyright (c) 2026 Waramaforlong
