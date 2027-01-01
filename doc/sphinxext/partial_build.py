"""
Builds only some pages of the documentation, as the ``docs-single-page-html`` Pixi task does.

Run from ``doc/``, giving source files or names of pandas objects. It is also the Sphinx extension that makes such a build work on its own, whenever ``include_patterns`` is set.
"""

import glob
import logging
import os
import pathlib
import sys

from sphinx.application import Sphinx
from sphinx.cmd.build import main as sphinx_build
from sphinx.config import Config
from sphinx.errors import ConfigError

SOURCE_SUFFIXES = (".rst", ".ipynb", ".md")


def source_path(page: str) -> str:
    """The path, relative to the source directory, of a file path or pandas object name."""
    path = page.strip().replace("\\", "/").removeprefix("./")
    if path.startswith("pandas.") and not path.endswith(SOURCE_SUFFIXES):
        return f"reference/api/{path}.rst"
    return path.removeprefix("doc/source/")


def _is_not_empty_glob(record: logging.LogRecord) -> bool:
    return getattr(record, "subtype", "") != "empty_glob"


def configure_partial_build(app: Sphinx, config: Config) -> None:
    """Turns off what needs the pages left out of the build, or the network."""
    if config.include_patterns == ["**"]:
        return
    config.include_patterns = [source_path(page) for page in config.include_patterns]
    # the default root page isn't built, so use the first one requested
    config.root_doc = config.include_patterns[0].rsplit(".", 1)[0]
    # the files with autosummary tables, so that API pages are generated without building these
    config.autosummary_generate = sorted(
        glob.glob("reference/*.rst", root_dir=app.srcdir)
    )
    config.rediraffe_redirects = {}
    # the data for the website pages, which are Markdown, needs the network
    config.pandas_website_context = any(
        page.endswith(".md") for page in config.include_patterns
    )
    config.suppress_warnings = [*config.suppress_warnings, "ref", "toc"]
    # a toctree glob can match only pages left out, and Sphinx gives that warning no type for suppress_warnings
    logging.getLogger("sphinx.sphinx.directives.other").addFilter(_is_not_empty_glob)


def check_pages_exist(app: Sphinx) -> None:
    """Fails on a mistyped page, which Sphinx would otherwise skip without a warning."""
    if app.config.include_patterns == ["**"]:
        return
    source_dir = pathlib.Path(app.srcdir)
    missing = [
        page
        for page in app.config.include_patterns
        if not (source_dir / page).is_file()
    ]
    if missing:
        message = f"No such page in {source_dir}: {', '.join(missing)}"
        if any(page.startswith("reference/api/") for page in missing):
            message += ". Pandas objects need to be listed under doc/source/reference/"
        raise ConfigError(message)


def setup(app: Sphinx) -> dict[str, bool]:
    app.connect("config-inited", configure_partial_build)
    # after autosummary has generated the API pages
    app.connect("builder-inited", check_pages_exist, priority=900)
    return {"parallel_read_safe": True, "parallel_write_safe": True}


def from_folder(page: str, folder: pathlib.Path) -> str:
    """The page relative to the source directory, if it is a file path from the given folder."""
    path = (folder / page).resolve()
    source_dir = pathlib.Path("source").resolve()
    if path.is_file() and path.is_relative_to(source_dir):
        return path.relative_to(source_dir).as_posix()
    return page


def main(args: list[str]) -> int:
    """Runs sphinx-build on the named pages, returning its exit code."""
    options = [arg for arg in args if arg.startswith("-")]
    if "warnings-as-errors" in args:
        options.append("--fail-on-warning")
    keywords = {"warnings-as-errors", "no-warnings-as-errors"}
    pages = [arg for arg in args if arg not in keywords and not arg.startswith("-")]
    if not pages:
        raise SystemExit(
            "Name at least one page, such as pandas.DataFrame.mean or doc/source/development/internals.rst"
        )
    # separate from the full build, so that one isn't treated as out of date afterwards
    command = ["-M", "html", "source", "build/single", "--jobs=auto"]
    # Pixi runs the task from doc/, and sets INIT_CWD to where the user ran it
    folder = pathlib.Path(os.environ.get("INIT_CWD", "."))
    include = (
        f"include_patterns={','.join(from_folder(page, folder) for page in pages)}"
    )
    return sphinx_build([*command, "-D", include, *options])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
