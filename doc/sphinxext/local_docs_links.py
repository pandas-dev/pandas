"""
Sphinx extension to point links to the published docs at the pages being built.

Docstrings link to https://pandas.pydata.org/docs/ with full URLs, so they can be opened from ``help()`` and IDE tooltips. In the built documentation, those links are replaced with relative ones, so they stay within the version being read, including local builds.
"""

from __future__ import annotations

import functools
import os
import re
from typing import TYPE_CHECKING

from docutils import nodes
from sphinx.util import logging

if TYPE_CHECKING:
    from sphinx.application import Sphinx
    from sphinx.environment import BuildEnvironment

logger = logging.getLogger(__name__)

# ``dev/`` is matched too, since a build is its own development version. The query (e.g. ``?highlight=``) is dropped.
DOCS_URL = re.compile(
    r"https://pandas\.pydata\.org/docs/(?:dev/)?"
    r"(?P<page>[^?#]+)\.html(?:\?[^#]*)?(?:#(?P<anchor>.+))?"
)
SOURCE_SUFFIXES = (".rst", ".md", ".ipynb")


@functools.cache
def page_anchors(env: BuildEnvironment, page: str) -> set[str]:
    """The ids that can be linked to on a page."""
    elements = env.get_doctree(page).findall(nodes.Element)
    return {anchor for element in elements for anchor in element["ids"]}


def has_source(env: BuildEnvironment, page: str) -> bool:
    return any(
        os.path.exists(os.path.join(env.srcdir, page + suffix))
        for suffix in SOURCE_SUFFIXES
    )


def is_unchecked(env: BuildEnvironment, page: str) -> bool:
    """Whether a page absent from this build can't be told apart from a dead link."""
    # links to another release
    if page.startswith("version/"):
        return True
    # API pages are generated, so are only known when the API reference is built
    return page.startswith("reference/api/") and "reference/index" not in env.found_docs


def localize_docs_links(app: Sphinx, doctree: nodes.document, docname: str) -> None:
    """Make links to the published docs relative, warning about dead ones."""
    if app.builder.format != "html":
        return
    for node in doctree.findall(nodes.reference):
        match = DOCS_URL.fullmatch(node.get("refuri", ""))
        if match is None:
            continue
        page, anchor = match["page"], match["anchor"]
        if page not in app.env.found_docs:
            # partial builds exclude pages, which are left linking to the site
            if not (is_unchecked(app.env, page) or has_source(app.env, page)):
                logger.warning("no page %r in the docs", page, location=node)
            continue
        uri = app.builder.get_relative_uri(docname, page)
        if anchor:
            if anchor not in page_anchors(app.env, page):
                logger.warning("no anchor %r in %r", anchor, page, location=node)
            uri = f"{uri}#{anchor}"
        node["refuri"] = uri
        node["internal"] = True


def setup(app: Sphinx) -> dict[str, bool]:
    app.connect("doctree-resolved", localize_docs_links)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
