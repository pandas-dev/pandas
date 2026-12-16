"""
Link to pages as ``page`` and ``section/``, rather than ``.html`` files.

This relies on the web server: GitHub Pages, which hosts the website, serves
``page.html`` at ``/page``, and ``section/index.html`` at ``/section/``. The files
are named as usual, so their ``.html`` URLs keep working.
"""

from typing import Any
from urllib.parse import quote

from sphinx.application import Sphinx
from sphinx.config import Config


def set_link_suffix(app: Sphinx, config: Config) -> None:
    config.html_link_suffix = ""


def link_index_pages_as_folders(app: Sphinx) -> None:
    builder = app.builder
    if builder.name != "html":
        return
    get_target_uri = builder.get_target_uri

    def get_pretty_uri(docname: str, typ: str | None = None) -> str:
        if docname == "index" or docname.endswith("/index"):
            return quote(docname.removesuffix("index"))
        return get_target_uri(docname, typ)

    builder.get_target_uri = get_pretty_uri  # type: ignore[method-assign]


def setup(app: Sphinx) -> dict[str, Any]:
    app.connect("config-inited", set_link_suffix)
    app.connect("builder-inited", link_index_pages_as_folders)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
