"""Tests for the generated documentation index."""

from pathlib import Path

import jinja2


def test_single_notebook_is_in_index_toctree() -> None:
    template = (Path(__file__).parents[2] / "source" / "index.rst.template").read_text(
        encoding="utf-8"
    )
    index = jinja2.Template(template).render(
        single_doc="user_guide/style.ipynb", include_api=False, include_website=False
    )
    assert "    user_guide/style\n" in index
    assert ".. autosummary::" not in index
