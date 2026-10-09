"""
PipelineInterface — the bridge between the Python AI backend and the
existing Bash orchestrator (run_workflow.sh).

This module:
  1. Validates parameters against known pipeline requirements
  2. Translates Python parameter dicts → Bash CLI arguments
  3. Launches run_workflow.sh as a subprocess
  4. Streams stdout/stderr line by line for real-time progress

The existing workflow scripts are NEVER modified — we only call them.
"""

from __future__ import annotations

import os
import shlex
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import IO

# ---------------------------------------------------------------------------
# Parameter mapping: Python key → run_workflow.sh CLI flag
# ---------------------------------------------------------------------------
PARAM_TO_FLAG: dict[str, str] = {
    "modules":             "--modules",
    "transcriptome_mode":  "--transcriptome-mode",
    "comparative_mode":    "--comparative-mode",
    "gene_families":       "--gene-families",
    "rna_seq_dir":         "--rna-seq-dir",
    "ref_dir":             "--ref-dir",
    "gene_matrix":         "--gene-matrix",
    "transcriptome_steps": "--transcriptome-steps",
    "metab_input":         "--metab-input",
    "raw_dir":             "--raw-dir",
    "db_dir":              "--db-dir",
    "sankey_file":         "--sankey-file",
    "metab_engine":        "--metab-engine",
    "nq_ref":              "--nq-ref",
    "nq_treat":            "--nq-treat",
    "species_config":      "--species-config",
    "species_tree":        "--species-tree",
    "feature_merge_mode":  "--feature-merge-mode",
    "reference_species":   "--reference-species",
    "batch_correction":    "--batch-correction",
    "spatial_input":       "--spatial-input",
    "spatial_technology":  "--spatial-technology",
    "spatial_resolution":  "--spatial-resolution",
    "epitrans_input":      "--epitrans-input",
    "epitrans_modification": "--epitrans-modification",
    "epitrans_peak_fdr":   "--epitrans-peak-fdr",
    "proteome_input":      "--proteome-input",
    "proteome_design":     "--proteome-design",
    "proteome_species":    "--proteome-species",
    "proteome_ptm":        "--proteome-ptm",
    "integ3d_gene":        "--integ3d-gene",
    "integ3d_metab":       "--integ3d-metab",
    "integ3d_protein":     "--integ3d-protein",
    "integ3d_timepoints":  "--integ3d-timepoints",
    "integ3d_cor_thresh":  "--integ3d-cor-thresh",
    "compar_assoc_gene":    "--compar-assoc-gene",
    "compar_assoc_metab":   "--compar-assoc-metab",
    "compar_assoc_protein": "--compar-assoc-protein",
    "compar_assoc_ortho":   "--compar-assoc-ortho",
    "comparative_assoc_mode": "--compar-assoc-mode",
    "condition_config":    "--condition-config",
    "output":              "--output",
    "threads":             "--threads",
    "palette":             "--palette",
}

# Modules that need specific parameters
MODULE_REQUIREMENTS: dict[str, list[tuple[str, ...]]] = {
    "transcriptome": [
        ("rna_seq_dir", "gene_matrix"),  # at least one required
        ("ref_dir",),                     # required if using rna_seq_dir
    ],
    "metabolome": [
        ("raw_dir", "metab_input"),       # at least one required
    ],
    "integration": [
        ("gene_matrix",),                 # needs gene data
        ("metab_input",),                 # needs metabolite data
    ],
    "comparative-trans": [
        ("species_config",),
    ],
    "comparative-metab": [
        ("species_config",),
    ],
    "spatial-trans": [
        ("spatial_input",),
    ],
    "epitrans": [
        ("epitrans_input",),
    ],
    "proteome": [
        ("proteome_input",),
    ],
    "integration-3d": [
        ("integ3d_gene", "gene_matrix"),
        ("integ3d_metab", "metab_input"),
    ],
    "comparative-association": [
        ("compar_assoc_gene", "species_config"),
    ],
}


@dataclass
class PipelineJob:
    """Represents a configured pipeline job ready for execution."""

    cmd: list[str]
    output_dir: str
    log_path: str
    script_path: str


@dataclass
class ValidateResult:
    """Result of parameter validation."""

    valid: bool
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    suggested_modules: list[str] = field(default_factory=list)


class PipelineInterface:
    """Wraps run_workflow.sh with Python-friendly parameter handling."""

    def __init__(self, workflow_root: str | None = None):
        from app.config import settings

        self.workflow_root = Path(workflow_root or settings.workflow_root).resolve()
        self.workspace_dir = Path(settings.workspace_dir).resolve()
        self.entrypoint = self.workflow_root / "run_workflow.sh"

        if not self.entrypoint.is_file():
            raise FileNotFoundError(
                f"Workflow entrypoint not found: {self.entrypoint}. "
                f"Ensure WORKFLOW_ROOT={self.workflow_root} points to the "
                f"unified_omics_workflow directory."
            )

    # ── Validation ──────────────────────────────────────────────────────────

    def validate_parameters(
        self, modules: list[str], parameters: dict
    ) -> ValidateResult:
        """Check that the requested modules have their required inputs.

        Returns a ValidateResult with any missing-parameter errors.
        """
        errors: list[str] = []
        warnings: list[str] = []

        if not modules:
            errors.append("At least one module must be specified, e.g. 'transcriptome'")

        for module in modules:
            if module not in MODULE_REQUIREMENTS:
                warnings.append(f"Unknown module '{module}' — cannot validate prerequisites")
                continue

            for req_group in MODULE_REQUIREMENTS[module]:
                if not any(parameters.get(k) for k in req_group):
                    flags = " or ".join(f"--{k.replace('_', '-')}" for k in req_group)
                    errors.append(
                        f"Module '{module}' requires at least one of: {flags}"
                    )

        # Detect modules from available inputs
        suggested = self._suggest_modules(parameters)

        return ValidateResult(
            valid=len(errors) == 0,
            errors=errors,
            warnings=warnings,
            suggested_modules=suggested,
        )

    def _suggest_modules(self, parameters: dict) -> list[str]:
        """Auto-detect which modules are applicable based on provided inputs."""
        mods = []
        if parameters.get("rna_seq_dir") or parameters.get("gene_matrix"):
            mods.append("transcriptome")
        if parameters.get("raw_dir") or parameters.get("metab_input"):
            mods.append("metabolome")
        if parameters.get("species_config"):
            mods.append("comparative-trans")
            mods.append("comparative-metab")
        if len(mods) >= 2 or (
            parameters.get("gene_matrix") and parameters.get("metab_input")
        ):
            mods.append("integration")
        return mods

    # ── Command building ────────────────────────────────────────────────────

    def build_command(self, modules: list[str], parameters: dict) -> list[str]:
        """Translate Python parameters into a `bash run_workflow.sh ...` command."""
        cmd: list[str] = ["bash", str(self.entrypoint)]

        # Modules always come first
        if modules:
            cmd.extend(["--modules", ",".join(modules)])

        # Map every known parameter
        for py_key, cli_flag in PARAM_TO_FLAG.items():
            val = parameters.get(py_key)
            if val is None or val == "":
                continue
            if py_key == "modules":
                continue  # already handled above

            if isinstance(val, bool):
                if val:
                    cmd.append(cli_flag)
            elif isinstance(val, list):
                cmd.extend([cli_flag, ",".join(str(v) for v in val)])
            else:
                cmd.extend([cli_flag, str(val)])

        return cmd

    # ── Launch ──────────────────────────────────────────────────────────────

    def prepare_job(self, job_id: str, modules: list[str], parameters: dict) -> PipelineJob:
        """Prepare a job: validate, build command, create dirs.  Does NOT run it."""
        validation = self.validate_parameters(modules, parameters)
        if not validation.valid:
            raise ValueError("; ".join(validation.errors))

        # Ensure output dir
        output_dir = parameters.get("output") or str(
            self.workspace_dir / "results" / job_id
        )
        parameters.setdefault("output", output_dir)

        # Build command
        cmd = self.build_command(modules, parameters)

        # Prepare job directory
        job_dir = self.workspace_dir / "jobs" / job_id
        job_dir.mkdir(parents=True, exist_ok=True)

        # Write a run.sh for debugging / manual re-run
        script_path = job_dir / "run.sh"
        script_path.write_text(" ".join(shlex.quote(a) for a in cmd) + "\n")
        script_path.chmod(0o755)

        log_path = job_dir / "output.log"

        return PipelineJob(
            cmd=cmd,
            output_dir=output_dir,
            log_path=str(log_path),
            script_path=str(script_path),
        )

    def launch(self, job_id: str, modules: list[str], parameters: dict) -> subprocess.Popen:
        """Prepare and launch the workflow as a subprocess.

        Returns a Popen handle for line-by-line log streaming.
        """
        job = self.prepare_job(job_id, modules, parameters)

        log_fh: IO = open(job.log_path, "w", buffering=1)

        proc = subprocess.Popen(
            job.cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            bufsize=1,
            universal_newlines=True,
            cwd=str(self.workflow_root),
            env={**os.environ, "OUTPUT_ROOT": job.output_dir},
        )

        # Attach the log file handle for the caller to close
        proc._log_fh = log_fh  # type: ignore[attr-defined]

        return proc

    # ── Dry-run ─────────────────────────────────────────────────────────────

    def dry_run(self, modules: list[str], parameters: dict) -> tuple[str, ValidateResult]:
        """Return the command that WOULD be run, without executing."""
        validation = self.validate_parameters(modules, parameters)
        if not validation.valid:
            return "", validation
        cmd = self.build_command(modules, parameters)
        return " ".join(shlex.quote(a) for a in cmd), validation

    # ── Module info ─────────────────────────────────────────────────────────

    def list_available_modules(self) -> dict[str, dict]:
        """Return structured information about every available pipeline module."""
        return {
            "transcriptome": {
                "name": "Transcriptome (RNA-seq)",
                "description": "Full RNA-seq pipeline: FastQC → HISAT2 alignment → "
                "featureCounts quantification → DESeq2 differential expression → "
                "PCA, heatmaps, WGCNA co-expression, machine learning (RF/SVM), "
                "alternative splicing, GO/KEGG enrichment.",
                "key_parameters": [
                    "rna_seq_dir (pair-end FASTQ files)",
                    "ref_dir (genome FASTA + GTF/GFF)",
                    "gene_matrix (pre-computed expression matrix, skips alignment)",
                ],
                "modes": ["basic (21-step pipeline)", "family-aware (+12 gene families)"],
            },
            "metabolome": {
                "name": "Metabolome (LC-MS)",
                "description": "LC-MS metabolomics: raw mzML processing → feature "
                "detection → multi-DB identification (GNPS, MassBank, HMDB, "
                "LipidBlast) → 5 normalization methods → PCA, OPLS-DA → "
                "differential analysis → KEGG Sankey pathway enrichment → "
                "machine learning (RF, GBM, SVM, LASSO, XGBoost).",
                "key_parameters": [
                    "raw_dir (mzML/wiff/wiff2 files)",
                    "metab_input (MS-DIAL CSV export or pre-made matrix)",
                    "db_dir (spectral databases: .msp/.mgf)",
                ],
                "modes": ["mzml (raw files)", "matrix-standard (MS-DIAL export)", "matrix-extended (+XGBoost/LASSO)"],
            },
            "integration": {
                "name": "Two-Omics Integration",
                "description": "Transcriptome-metabolome integration: O2PLS joint "
                "analysis → Pearson correlation → nine-quadrant association → "
                "WGCNA module-metabolite associations.",
                "key_parameters": [
                    "gene_matrix (expression matrix)",
                    "metab_input (metabolite matrix)",
                    "nq_ref (nine-quadrant reference group)",
                    "nq_treat (nine-quadrant treatment group)",
                ],
                "modes": ["single-species multi-stage"],
            },
            "comparative-trans": {
                "name": "Comparative Transcriptomics",
                "description": "Multi-species comparative transcriptomics: orthology "
                "(OrthoFinder) → phylogenetics (MAFFT+IQ-TREE) → synteny "
                "(MCScanX) → genome structural variation → gene family expansion.",
                "key_parameters": [
                    "species_config (CSV: species_id, genome, gtf, rna_dir)",
                    "species_tree (Newick format)",
                ],
                "modes": ["single (same-species multi-stage)", "multi (cross-species)"],
            },
            "comparative-metab": {
                "name": "Comparative Metabolomics",
                "description": "Multi-species metabolome: cross-batch RT alignment → "
                "ComBat correction → feature merging (union/intersection/ref-guided) "
                "→ chemical class comparison → comparative PCA/OPLS-DA.",
                "key_parameters": [
                    "species_config",
                    "feature_merge_mode (union|intersection|ref-guided)",
                ],
                "modes": ["single", "multi"],
            },
            "comparative-integ": {
                "name": "Comparative Integration",
                "description": "Multi-species integration: per-group O2PLS → "
                "comparative loadings → faceted nine-quadrant → WGCNA module "
                "preservation Z-score → conserved gene-metabolite pairs.",
                "key_parameters": [
                    "species_config",
                    "species_tree (for phylo-aware analysis)",
                ],
                "modes": ["single", "multi"],
            },
            "spatial-trans": {
                "name": "Spatial Transcriptomics (空间转录组)",
                "description": "Spatial transcriptomics: data loading & QC → spatial "
                "normalization (SCTransform) → dimensionality reduction (Spatial PCA+UMAP) "
                "→ spatial clustering (Louvain/BayesSpace) → spatially variable genes "
                "(Moran's I/SPARK-X) → spatial DE → spatial trajectory → domain annotation "
                "→ 3D reconstruction. Supports 10X Visium, Stereo-seq, and generic formats.",
                "key_parameters": [
                    "spatial_input (spatial data directory)",
                    "spatial_technology (visium | stereoseq | generic)",
                    "spatial_resolution (clustering resolution, default: 0.8)",
                ],
                "modes": ["visium", "stereoseq", "generic"],
            },
            "epitrans": {
                "name": "Epitranscriptomics (表观转录组)",
                "description": "Fungal RNA modification analysis: data loading (MeRIP-seq/"
                "m6A-seq/Nanopore DRS) → peak calling → genomic feature annotation "
                "(5'UTR, CDS, 3'UTR) → differential methylation (MeTDiff-style) → "
                "DRACH motif analysis → GO/KEGG enrichment → modification crosstalk "
                "→ Writer/Reader/Eraser expression profiling.",
                "key_parameters": [
                    "epitrans_input (MeRIP-seq data directory)",
                    "epitrans_modification (m6A | m5C | hm5C | psi | all)",
                    "epitrans_peak_fdr (peak calling FDR, default: 0.05)",
                ],
                "modes": ["m6A", "m5C", "hm5C", "psi", "all"],
            },
            "proteome": {
                "name": "Proteomics (蛋白质组)",
                "description": "Full fungal proteomics: MaxQuant/FragPipe/DIA-NN input → "
                "filtering & QC → normalization (VSN/quantile) → differential expression "
                "(limma/empirical Bayes) → volcano/MA plots → PCA/clustering → "
                "GO/KEGG/InterPro enrichment → PPI network (STRING) → domain/motif "
                "enrichment → subcellular localization → PTM analysis → ML classification.",
                "key_parameters": [
                    "proteome_input (proteinGroups.txt or protein matrix CSV)",
                    "proteome_design (experimental design CSV: sample,group)",
                    "proteome_species (default: fungus)",
                    "proteome_ptm (phospho | acetyl | ubiquitin | none)",
                ],
                "modes": ["label-free (LFQ)", "TMT", "DIA"],
            },
            "integration-3d": {
                "name": "3D Multi-Omics Integration (三维交联)",
                "description": "Three-dimensional cross-linking of time-series multi-omics: "
                "X=Transcriptome × Y=Metabolome × Z=Proteome. Methods: multi-block PCA "
                "(MCIA/MOFA), three-way O2PLS, 3D correlation tensor, time-lagged "
                "cross-omics correlation, integrated pathway mapping, joint trajectory "
                "clustering, regulatory cascade (TF→enzyme→metabolite) network.",
                "key_parameters": [
                    "integ3d_gene (gene expression matrix CSV)",
                    "integ3d_metab (metabolite matrix CSV)",
                    "integ3d_protein (protein expression matrix CSV)",
                    "integ3d_timepoints (time points: A,B,C,D,E)",
                ],
                "modes": ["2-omics", "3-omics (transcriptome+metabolome+proteome)"],
            },
            "comparative-association": {
                "name": "Comparative Multi-Omics Association (比较组学关联)",
                "description": "Cross-species multi-omics association: orthogroup-based "
                "expression conservation → conserved metabolite identification → "
                "species×omics interaction analysis → phylogenetic signal (Blomberg's K, "
                "Pagel's λ) → cross-species correlation networks → comparative 9-quadrant "
                "analysis → proteome-transcriptome concordance → pathway conservation heatmap "
                "→ species-specific omics signatures.",
                "key_parameters": [
                    "compar_assoc_gene (per-species gene matrices dir)",
                    "compar_assoc_metab (per-species metab matrices dir)",
                    "compar_assoc_protein (per-species protein matrices dir)",
                    "compar_assoc_ortho (OrthoFinder orthogroups TSV)",
                ],
                "modes": ["cross-species", "cross-condition"],
            },
            "gene_families": {
                "name": "Gene Family Dissection",
                "description": "Systematic analysis of 12 gene families: CAZymes, TFs, "
                "transporters, kinases, CYP450, BGCs, HSPs, mating-type, "
                "ubiquitin, epigenetic, proteases, signal transduction. "
                "Includes per-family DE, heatmaps, Mfuzz/STEM clustering, "
                "WGCNA, and LuS-style subfamily classification.",
                "key_parameters": [
                    "gene_families (all or comma-separated list)",
                ],
                "modes": ["integrated into transcriptome family-aware mode"],
            },
        }
