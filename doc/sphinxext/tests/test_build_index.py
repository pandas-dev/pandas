"""Tests for single-page documentation builds."""

from pathlib import Path
import sys

import jinja2
import pytest

sys.path.insert(0, str(Path(__file__).parents[2]))
import make


def test_single_notebook_is_in_index_toctree() -> None:
    template = (Path(__file__).parents[2] / "source" / "index.rst.template").read_text(
        encoding="utf-8"
    )
    index = jinja2.Template(template).render(
        single_doc="user_guide/style.ipynb", include_api=False, include_website=False
    )
    assert "    user_guide/style\n" in index
    assert ".. autosummary::" not in index


@pytest.mark.parametrize("page", ["user_guide/style.ipynb", "user_guide/10min.rst"])
def test_single_page_is_the_one_opened_in_the_browser(
    monkeypatch: pytest.MonkeyPatch, page: str
) -> None:
    # DocBuilder sets this for Sphinx, so have monkeypatch restore it afterwards
    monkeypatch.setenv("SPHINX_PATTERN", "")

    builder = make.DocBuilder(single_doc=page)

    assert builder.single_doc_html == page.rsplit(".", 1)[0] + ".html"
