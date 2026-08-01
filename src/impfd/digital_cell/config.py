# -*- coding: utf-8 -*-
"""Configuration for fungal digital cell modeling.

All hardcoded Linux paths replaced with configurable defaults.
Override via IMPFD_DC_DIR environment variable.
"""
import os


DC_DIR = os.environ.get(
    "IMPFD_DC_DIR",
    os.path.join(os.path.expanduser("~"), ".impfd", "digital_cell")
)

# Ensure directory exists
if not os.path.isdir(DC_DIR):
    os.makedirs(DC_DIR)

# Database paths
DB_PATH = os.path.join(DC_DIR, "basidiomycota_virtual_cell.db")
DEV_KG_PATH = os.path.join(DC_DIR, "fungal_dev_kg.db")

# Simulation output
SIM_DIR = os.path.join(DC_DIR, "simulation")
if not os.path.isdir(SIM_DIR):
    os.makedirs(SIM_DIR)

# Workspace for intermediate files
WORKSPACE_DIR = os.path.join(DC_DIR, "workspace")
if not os.path.isdir(WORKSPACE_DIR):
    os.makedirs(WORKSPACE_DIR)
