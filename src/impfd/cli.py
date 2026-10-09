"""IMPFD command-line interface.

Usage:
    impfd run [OPTIONS]          Run the full multi-omics workflow
    impfd dc build-kg            Build knowledge graph
    impfd dc simulate            Run cell simulation
    impfd ai                     Launch AI assistant
    impfd info                   Show package info and paths
"""
import os
import subprocess
import sys

import click

from impfd import __version__


@click.group()
@click.version_option(version=__version__, prog_name="impfd")
def main():
    """IMPFD: Integrated Multi-omics Platform for Fungal Development.

    A comprehensive bioinformatics platform for automated multi-omics
    analysis of fungal developmental biology.
    """


@main.command()
@click.option("--modules", default="auto", help="Comma-separated module list or 'auto'")
@click.option("--rna-seq-dir", help="Directory of paired-end FASTQ files")
@click.option("--ref-dir", help="Reference genome directory")
@click.option("--gene-matrix", help="Pre-computed gene expression matrix CSV")
@click.option("--metab-input", help="MS-DIAL table or pre-made metabolome matrix CSV")
@click.option("--raw-dir", help="Directory of raw mzML/wiff/wiff2 files")
@click.option("--db-dir", help="Spectral databases directory for mzML engine")
@click.option("--output", help="Output root directory")
@click.option("--threads", default=8, help="Parallel threads (default: 8)")
@click.option("--palette", default="nature", help="Color palette: nature|science|cell|coastal")
@click.option("--dry-run", is_flag=True, help="Print plan without executing")
@click.option("--transcriptome-mode", default="basic", help="basic | family-aware")
@click.option("--comparative-mode", default="single", help="single | multi | both")
@click.option("--gene-families", default="all", help="Gene families to analyze")
@click.option("--metab-engine", default="auto", help="auto | mzml | matrix-standard | matrix-extended")
@click.option("--sankey-file", help="InChIKey list for KEGG/Sankey")
@click.option("--nq-ref", help="Nine-quadrant reference group")
@click.option("--nq-treat", help="Nine-quadrant treatment group")
@click.option("--spatial-input", help="Spatial data directory")
@click.option("--spatial-technology", default="auto", help="visium | stereoseq | generic | auto")
@click.option("--spatial-resolution", default=0.8, help="Clustering resolution")
@click.option("--epitrans-input", help="Epitranscriptomics data directory")
@click.option("--epitrans-modification", default="m6A", help="m6A | m5C | hm5C | psi | all")
@click.option("--proteome-input", help="Protein expression matrix")
@click.option("--proteome-design", help="Experimental design CSV for proteomics")
@click.option("--config", help="Config file (KEY=VALUE format)")
def run(**kwargs):
    """Run the unified multi-omics workflow.

    This wraps run_workflow.sh, the main orchestrator that chains
    transcriptome, metabolome, integration, and extended analysis modules.
    """
    from impfd._resource_locator import get_workflow_entrypoint
    from impfd.config import SCRIPTS_DIR

    wf_script = get_workflow_entrypoint()
    if not wf_script.exists():
        click.echo(f"ERROR: Workflow script not found: {wf_script}", err=True)
        sys.exit(1)

    cmd = ["bash", str(wf_script)]

    # Map click kwargs to CLI flags
    for key, value in kwargs.items():
        if value is None:
            continue
        if isinstance(value, bool):
            if value:
                cmd.append(f"--{key.replace('_', '-')}")
        else:
            cmd.extend([f"--{key.replace('_', '-')}", str(value)])

    env = os.environ.copy()
    env["IMPFD_SCRIPTS_DIR"] = str(SCRIPTS_DIR)

    click.echo(f"Running: {' '.join(cmd)}")
    try:
        subprocess.run(cmd, env=env, check=True)
    except subprocess.CalledProcessError as e:
        sys.exit(e.returncode)


# ── Digital Cell subcommands ──────────────────────────────────────────

@main.group()
def dc():
    """Fungal digital cell modeling and simulation."""


@dc.command("build-kg")
@click.option("--db-path", help="Knowledge graph database path")
def dc_build_kg(db_path):
    """Build fungal knowledge graph."""
    from impfd.digital_cell.config import DB_PATH as default_db
    target = db_path or str(default_db)
    click.echo(f"Building knowledge graph → {target}")
    from impfd.digital_cell import build_kg
    build_kg.main()


@dc.command("simulate")
@click.option("--output-dir", help="Simulation output directory")
def dc_simulate(output_dir):
    """Run fungal digital cell simulation."""
    click.echo("Running cell simulation...")
    from impfd.digital_cell import cell_simulator
    cell_simulator.main()


@dc.command("query")
@click.argument("question")
def dc_query(question):
    """Query the digital cell with natural language."""
    click.echo(f"Query: {question}")
    # Uses Ollama for natural language Q&A
    from impfd.digital_cell import ai_query
    ai_query.main()


# ── AI Assistant ──────────────────────────────────────────────────────

@main.command()
@click.option("--host", default="127.0.0.1", help="Bind host")
@click.option("--port", default=8000, help="Bind port")
def ai(host, port):
    """Launch the AI assistant web server."""
    click.echo(f"Starting AI assistant on http://{host}:{port}")
    try:
        import uvicorn
        uvicorn.run("app.main:app", host=host, port=port, reload=True)
    except ImportError:
        click.echo(
            "AI assistant dependencies not installed. "
            "Run: pip install impfd[ai]", err=True
        )
        sys.exit(1)


# ── Info ──────────────────────────────────────────────────────────────

@main.command()
def info():
    """Show package information and resource paths."""
    from impfd import __version__
    from impfd.config import SCRIPTS_DIR, DIGITAL_CELL_DIR
    from impfd._resource_locator import get_workflow_entrypoint

    click.echo(f"IMPFD v{__version__}")
    click.echo(f"  Scripts dir:     {SCRIPTS_DIR}")
    click.echo(f"  Workflow entry:  {get_workflow_entrypoint()}")
    click.echo(f"  Digital cell:    {DIGITAL_CELL_DIR}")


if __name__ == "__main__":
    main()
