import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import make


def test_build_site_root_creates_redirects(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    doc_path = tmp_path / "doc"
    doc_path.mkdir()
    source_path = doc_path / "source"
    root_path = doc_path / "root"
    build_path = doc_path / "build"
    (source_path / "about").mkdir(parents=True)
    (source_path / "_static" / "img").mkdir(parents=True)
    (source_path / "about" / "team.md").touch()
    root_path.mkdir()
    (root_path / "versions.json").write_text("{}", encoding="utf-8")
    (build_path / "html").mkdir(parents=True)
    for name in ("maintainers.json", "releases.json", "pdeps.json"):
        (build_path / "html" / name).touch()

    monkeypatch.setattr(make, "SOURCE_PATH", str(source_path))
    monkeypatch.setattr(make, "ROOT_PATH", str(root_path))
    monkeypatch.setattr(make, "BUILD_PATH", str(build_path))
    make.build_site_root()

    redirect = (build_path / "redirects" / "about" / "team.html").read_text(
        encoding="utf-8"
    )
    assert 'location.replace("/docs/about/team.html"' in redirect
    assert (build_path / "root" / "versions.json").exists()
    for name in ("maintainers.json", "releases.json", "pdeps.json"):
        assert (build_path / "root" / name).exists()


def test_postprocess_removes_stale_zip(tmp_path: pathlib.Path, monkeypatch) -> None:
    html_path = tmp_path / "html"
    html_path.mkdir()
    (html_path / "pandas.zip").touch()
    monkeypatch.setattr(make, "BUILD_PATH", str(tmp_path))

    make.postprocess_html()
    assert not (html_path / "pandas.zip").exists()
    assert not (tmp_path / "root").exists()
    assert not (tmp_path / "redirects").exists()
