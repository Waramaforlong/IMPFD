# -*- coding: utf-8 -*-
"""Resource locator for shipped R and Bash scripts."""
import os
from impfd.config import SCRIPTS_DIR


def get_script_path(relative_path):
    """Return absolute path to a shipped script resource.

    Args:
        relative_path: Path relative to _scripts/ directory.
                       E.g., 'engines/run_workflow.sh'

    Returns:
        Absolute path to the script as a string.
    """
    return os.path.join(SCRIPTS_DIR, relative_path)


def get_r_script(name):
    """Return path to an R script under _scripts/."""
    return get_script_path(name)


def get_workflow_entrypoint():
    """Return path to the main workflow orchestrator (run_workflow.sh)."""
    return get_script_path(os.path.join("engines", "run_workflow.sh"))


def get_engines_dir():
    """Return path to the engines directory."""
    return get_script_path("engines")


def get_gene_families_dir():
    """Return path to gene_families scripts directory."""
    return get_script_path(os.path.join("engines", "gene_families"))
