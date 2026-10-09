"""Package marker for the bundled engine scripts.

This directory ships R/Bash analysis scripts as package data (see
[tool.setuptools.package-data] in pyproject.toml). It contains no
importable Python modules; the empty __init__.py only makes the directory
part of the installable package so the scripts travel with the wheel.
"""
