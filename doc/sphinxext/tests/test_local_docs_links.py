import io
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
sphinx_application = pytest.importorskip("sphinx.application")
sphinx_docutils = pytest.importorskip("sphinx.util.docutils")


def build(tmp_path: pathlib.Path, link: str, exclude: str = "") -> tuple[str, str]:
    """Build a page containing ``link``, returning its HTML and the warnings."""
    source = tmp_path / "source"
    (source / "user_guide").mkdir(parents=True)
    (source / "reference").mkdir()
    (source / "index.rst").write_text(
        "Test\n====\n\n.. toctree::\n\n   user_guide/io\n   reference/index\n   reference/page\n",
        encoding="utf-8",
    )
    (source / "user_guide" / "io.rst").write_text(
        "IO\n==\n\n.. _io.remote:\n\nRemote files\n------------\n\nText.\n",
        encoding="utf-8",
    )
    (source / "reference" / "index.rst").write_text(
        "API reference\n=============\n", encoding="utf-8"
    )
    (source / "reference" / "page.rst").write_text(
        f"Page\n====\n\n`link <{link}>`__\n", encoding="utf-8"
    )

    warnings = io.StringIO()
    # undoes the global node registrations, so builds don't affect each other
    with sphinx_docutils.docutils_namespace():
        app = sphinx_application.Sphinx(
            srcdir=source,
            confdir=None,
            outdir=tmp_path / "out",
            doctreedir=tmp_path / "doctrees",
            buildername="html",
            confoverrides={
                "extensions": ["local_docs_links"],
                "exclude_patterns": [exclude],
            },
            status=None,
            warning=warnings,
        )
        app.build()
    html = (tmp_path / "out" / "reference" / "page.html").read_text(encoding="utf-8")
    return html, warnings.getvalue()


@pytest.mark.parametrize(
    "link, expected",
    [
        ("docs/user_guide/io.html", "../user_guide/io.html"),
        ("docs/dev/user_guide/io.html", "../user_guide/io.html"),
        (
            "docs/user_guide/io.html#remote-files",
            "../user_guide/io.html#remote-files",
        ),
        (
            "docs/user_guide/io.html?highlight=remote#io-remote",
            "../user_guide/io.html#io-remote",
        ),
    ],
)
def test_link_points_into_the_build(tmp_path, link, expected):
    html, warnings = build(tmp_path, f"https://pandas.pydata.org/{link}")

    assert f'href="{expected}"' in html
    assert warnings == ""


@pytest.mark.parametrize(
    "link, message",
    [
        ("docs/user_guide/io.html#gone", "no anchor 'gone' in 'user_guide/io'"),
        ("docs/user_guide/gone.html", "no page 'user_guide/gone'"),
        (
            "docs/reference/api/pandas.Seriess.html",
            "no page 'reference/api/pandas.Seriess'",
        ),
    ],
)
def test_dead_link_warns(tmp_path, link, message):
    _, warnings = build(tmp_path, f"https://pandas.pydata.org/{link}")

    assert message in warnings


@pytest.mark.parametrize(
    "link, exclude",
    [
        # partial builds (e.g. ``make.py --single``) exclude pages
        ("docs/user_guide/io.html", "user_guide/io.rst"),
        # API pages are generated, so they are unknown without the API reference
        ("docs/reference/api/pandas.Series.html", "reference/index.rst"),
        ("docs/version/2.3/user_guide/io.html", ""),
        ("community/ecosystem.html", ""),
    ],
)
def test_link_outside_the_build_is_kept(tmp_path, link, exclude):
    url = f"https://pandas.pydata.org/{link}"
    html, warnings = build(tmp_path, url, exclude)

    assert f'href="{url}"' in html
    assert "no " not in warnings
