import pathlib
import re

from sphinx.application import Sphinx

SPHINXEXT_PATH = pathlib.Path(__file__).parents[1]


def internal_links(html_path: pathlib.Path) -> set[str]:
    html = html_path.read_text(encoding="utf-8")
    return set(re.findall(r'class="reference internal" href="([^"#]*)"', html))


def test_links_have_no_extension_or_index(tmp_path: pathlib.Path, monkeypatch) -> None:
    pages = {
        "index": ["page", "section/index"],
        "page": [],
        "section/index": ["/index", "/page", "child"],
        "section/child": ["index"],
    }
    source = tmp_path / "source"
    for docname, targets in pages.items():
        path = source / f"{docname}.rst"
        path.parent.mkdir(parents=True, exist_ok=True)
        links = "".join(f"* :doc:`{target}`\n" for target in targets)
        path.write_text(f"Title\n=====\n\n{links}", encoding="utf-8")
    monkeypatch.syspath_prepend(str(SPHINXEXT_PATH))
    out = tmp_path / "out"

    Sphinx(
        source,
        None,
        out,
        tmp_path / "doctrees",
        "html",
        confoverrides={"extensions": ["pretty_urls"]},
        status=None,
    ).build()

    assert internal_links(out / "index.html") == {"page", "section/"}
    assert internal_links(out / "section" / "index.html") == {"../", "../page", "child"}
    assert internal_links(out / "section" / "child.html") == {"./"}
