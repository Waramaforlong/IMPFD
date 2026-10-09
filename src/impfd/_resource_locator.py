# -*- coding: utf-8 -*-
"""Resource locator for shipped R and Bash scripts."""
from pathlib import Path

from impfd.config import SCRIPTS_DIR


def get_script_path(relative_path):
    """Return absolute path to a shipped script resource.

    Args:
        relative_path: Path relative to the _scripts/ directory.
                       E.g., 'engines/run_workflow.sh'

    Returns:
        pathlib.Path: Absolute path to the script.
    """
    return Path(SCRIPTS_DIR) / relative_path


def get_r_script(name):
    """Return path (pathlib.Path) to an R script under _scripts/."""
    return get_script_path(name)


def get_workflow_entrypoint():
    """Return path (pathlib.Path) to the main workflow orchestrator."""
    return get_script_path(Path("engines") / "run_workflow.sh")


def get_engines_dir():
    """Return path (pathlib.Path) to the engines directory."""
    return get_script_path("engines")


def get_gene_families_dir():
    """Return path (pathlib.Path) to the gene_families scripts directory."""
    return get_script_path(Path("engines") / "gene_families")
