"""Tests for builds of only some documentation pages."""

import io
import pathlib
import sys
from types import SimpleNamespace

import jinja2
import pytest
from sphinx.application import Sphinx
from sphinx.errors import ConfigError

sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import partial_build
from partial_build import (
    configure_partial_build,
    source_path,
)


def build_pages(
    tmp_path: pathlib.Path, pages: list[str], warnings: io.StringIO | None = None
) -> Sphinx:
    return Sphinx(
        tmp_path / "source",
        tmp_path / "source",
        tmp_path / "html",
        tmp_path / "doctrees",
        "html",
        confoverrides={"include_patterns": pages},
        status=None,
        warning=warnings or io.StringIO(),
        warningiserror=True,
    )


def test_partial_build_ignores_links_to_pages_left_out(tmp_path: pathlib.Path) -> None:
    source = tmp_path / "source"
    source.mkdir()
    (source / "conf.py").write_text(
        'extensions = ["sphinx.ext.autosummary", "partial_build"]\ndefault_role = "any"\n',
        encoding="utf-8",
    )
    (source / "index.rst").write_text(
        "Index\n=====\n\n.. toctree::\n\n   a\n   b\n", encoding="utf-8"
    )
    (source / "a.rst").write_text(
        "A\n=\n\n:ref:`b-label`, :doc:`b` and `b-label`\n", encoding="utf-8"
    )
    (source / "b.rst").write_text(".. _b-label:\n\nB\n=\n", encoding="utf-8")
    warnings = io.StringIO()

    app = Sphinx(
        source,
        source,
        tmp_path / "html",
        tmp_path / "doctrees",
        "html",
        confoverrides={"include_patterns": ["a.rst"]},
        status=None,
        warning=warnings,
        warningiserror=True,
    )
    app.build()

    assert warnings.getvalue() == ""
    assert app.statuscode == 0, app._warning.getvalue()
    assert (tmp_path / "html" / "a.html").is_file()
    assert not (tmp_path / "html" / "b.html").exists()


def test_full_build_keeps_its_configuration() -> None:
    config = SimpleNamespace(include_patterns=["**"], root_doc="index")

    configure_partial_build(SimpleNamespace(), config)

    assert vars(config) == {"include_patterns": ["**"], "root_doc": "index"}


@pytest.mark.parametrize(
    "page, expected",
    [
        ("development/internals.rst", "development/internals.rst"),
        (" development/internals.rst ", "development/internals.rst"),
        ("doc/source/development/internals.rst", "development/internals.rst"),
        ("doc\\source\\development\\internals.rst", "development/internals.rst"),
        ("./doc/source/user_guide/style.ipynb", "user_guide/style.ipynb"),
        ("pandas.DataFrame.mean", "reference/api/pandas.DataFrame.mean.rst"),
        (
            "pandas.DataFrame.to_markdown",
            "reference/api/pandas.DataFrame.to_markdown.rst",
        ),
    ],
)
def test_source_path(page: str, expected: str) -> None:
    assert source_path(page) == expected


def test_partial_build_names_the_pages_that_do_not_exist(
    tmp_path: pathlib.Path,
) -> None:
    source = tmp_path / "source"
    source.mkdir()
    (source / "conf.py").write_text(
        'extensions = ["partial_build"]\n', encoding="utf-8"
    )
    (source / "a.rst").write_text("A\n=\n", encoding="utf-8")

    with pytest.raises(ConfigError, match="typo.rst, other.rst"):
        build_pages(tmp_path, ["a.rst", "typo.rst", "other.rst"])


def test_partial_build_accepts_a_page_that_autosummary_generates(
    tmp_path: pathlib.Path,
) -> None:
    source = tmp_path / "source"
    (source / "reference").mkdir(parents=True)
    (source / "conf.py").write_text(
        'extensions = ["sphinx.ext.autosummary", "partial_build"]\n', encoding="utf-8"
    )
    (source / "reference" / "json.rst").write_text(
        "JSON\n====\n\n.. currentmodule:: json\n\n"
        ".. autosummary::\n   :toctree: api/\n\n   dumps\n",
        encoding="utf-8",
    )

    app = build_pages(tmp_path, ["reference/api/json.dumps.rst"])
    app.build()

    assert (tmp_path / "html" / "reference" / "api" / "json.dumps.html").is_file()


@pytest.mark.parametrize(
    "args, expected",
    [
        (["a.rst", "pandas.Series"], ["include_patterns=a.rst,pandas.Series"]),
        (
            ["a.rst", "warnings-as-errors"],
            ["include_patterns=a.rst", "--fail-on-warning"],
        ),
        (["no-warnings-as-errors", "a.rst"], ["include_patterns=a.rst"]),
        (["a.rst", "-v"], ["include_patterns=a.rst", "-v"]),
    ],
)
def test_main_builds_the_pages_it_is_given(
    monkeypatch: pytest.MonkeyPatch, args: list[str], expected: list[str]
) -> None:
    calls: list[list[str]] = []
    monkeypatch.setattr(partial_build, "sphinx_build", calls.append)

    partial_build.main(args)

    command = ["-M", "html", "source", "build/single", "--jobs=auto", "-D"]
    assert calls == [command + expected]


@pytest.mark.parametrize("args", [[], ["warnings-as-errors"]])
def test_main_needs_a_page(args: list[str]) -> None:
    with pytest.raises(SystemExit, match="Name at least one page"):
        partial_build.main(args)


@pytest.mark.parametrize(
    "folder, page, expected",
    [
        ("doc/source/development", "internals.rst", "development/internals.rst"),
        (
            "doc/source/user_guide",
            "../development/internals.rst",
            "development/internals.rst",
        ),
        ("doc", "source/development/internals.rst", "development/internals.rst"),
        # not a file from there, so it is left for the extension to interpret
        ("doc/source/development", "pandas.Series", "pandas.Series"),
        (".", "development/internals.rst", "development/internals.rst"),
    ],
)
def test_main_finds_pages_from_the_folder_pixi_was_run_in(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
    folder: str,
    page: str,
    expected: str,
) -> None:
    development = tmp_path / "doc" / "source" / "development"
    development.mkdir(parents=True)
    (development.parent / "user_guide").mkdir()
    (development / "internals.rst").touch()
    calls: list[list[str]] = []
    monkeypatch.setattr(partial_build, "sphinx_build", calls.append)
    monkeypatch.setenv("INIT_CWD", str(tmp_path / folder))
    monkeypatch.chdir(tmp_path / "doc")

    partial_build.main([page])

    assert calls[0][-1] == f"include_patterns={expected}"


@pytest.mark.parametrize(
    "pages, expected",
    [
        (["about/team.md"], True),
        (["development/internals.rst", "doc/source/about/sponsors.md"], True),
        (["development/internals.rst", "pandas.Series"], False),
    ],
)
def test_partial_build_fetches_website_data_only_for_website_pages(
    tmp_path: pathlib.Path, pages: list[str], expected: bool
) -> None:
    config = SimpleNamespace(include_patterns=pages, suppress_warnings=[])

    configure_partial_build(SimpleNamespace(srcdir=tmp_path), config)

    assert config.pandas_website_context is expected


def test_home_page_has_no_empty_directive_without_website_data() -> None:
    index = pathlib.Path(__file__).parents[2] / "source" / "index.rst"

    rendered = jinja2.Template(index.read_text(encoding="utf-8")).render()

    assert ".. raw::" not in rendered


def test_partial_build_says_where_pandas_objects_need_to_be_listed(
    tmp_path: pathlib.Path,
) -> None:
    source = tmp_path / "source"
    source.mkdir()
    (source / "conf.py").write_text(
        'extensions = ["partial_build"]\n', encoding="utf-8"
    )
    (source / "a.rst").write_text("A\n=\n", encoding="utf-8")

    with pytest.raises(ConfigError, match="listed under .*reference"):
        build_pages(tmp_path, ["a.rst", "pandas.DataFrame.__getitem__"])


def test_partial_build_ignores_globs_matching_no_pages(tmp_path: pathlib.Path) -> None:
    source = tmp_path / "source"
    source.mkdir()
    (source / "conf.py").write_text(
        'extensions = ["partial_build"]\n', encoding="utf-8"
    )
    (source / "a.rst").write_text(
        "A\n=\n\n.. toctree::\n    :glob:\n\n    pdeps/*\n", encoding="utf-8"
    )

    warnings = io.StringIO()
    build_pages(tmp_path, ["a.rst"], warnings).build()

    # other warnings come from building several apps in one process
    assert "toctree glob pattern" not in warnings.getvalue()
