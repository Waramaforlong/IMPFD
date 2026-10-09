# -*- coding: utf-8 -*-
"""Central configuration for IMPFD.

All settings can be overridden via environment variables.
"""
import os
from pathlib import Path


def _find_scripts_dir():
    """Resolve the scripts directory from env var or checkout/install location.

    Returns:
        pathlib.Path: Absolute path to the bundled _scripts directory, so that
        every path consumer (config, _resource_locator, CLI) shares one type.
    """
    env_dir = os.environ.get("IMPFD_SCRIPTS_DIR", "")
    if env_dir:
        return Path(env_dir)

    # Look relative to this file (source checkout or installed package)
    this_dir = Path(__file__).resolve().parent
    scripts_dir = this_dir / "_scripts"
    if scripts_dir.is_dir():
        return scripts_dir

    raise RuntimeError(
        "Cannot locate IMPFD scripts directory. "
        "Set IMPFD_SCRIPTS_DIR environment variable."
    )


SCRIPTS_DIR = _find_scripts_dir()

# Workflow defaults
OUTPUT_ROOT = os.environ.get("IMPFD_OUTPUT", "results")
THREADS = int(os.environ.get("IMPFD_THREADS", "8"))
COLOR_PALETTE = os.environ.get("IMPFD_PALETTE", "nature")

# Digital cell
DIGITAL_CELL_DIR = os.environ.get(
    "IMPFD_DC_DIR",
    os.path.join(os.path.expanduser("~"), ".impfd", "digital_cell")
)

# AI assistant
AI_HOST = os.environ.get("IMPFD_AI_HOST", "127.0.0.1")
AI_PORT = int(os.environ.get("IMPFD_AI_PORT", "8000"))
