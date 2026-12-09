"""Validate partial documentation build selections."""

import importlib
from pathlib import Path


def normalize_pattern(pattern: str | None, source_path: str | Path) -> str | None:
    """Validate a build selection and translate pandas names for autosummary."""
    if not pattern or pattern == "all":
        return None
    pattern = pattern.replace("\\", "/")
    if pattern in ("-api", "whatsnew"):
        return pattern
    if pattern.endswith((".rst", ".ipynb")):
        if not (Path(source_path) / pattern).is_file():
            raise FileNotFoundError(f"File {pattern} not found")
        return pattern
    if pattern.startswith("pandas."):
        obj = importlib.import_module("pandas")
        try:
            for name in pattern.split(".")[1:]:
                obj = getattr(obj, name)
        except AttributeError as err:
            raise ImportError(f"Could not import {pattern}") from err
        return pattern.removeprefix("pandas.")
    raise ValueError(f"Invalid documentation selection: {pattern}")
