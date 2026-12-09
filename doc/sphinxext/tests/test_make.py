import pathlib
import sys
from types import SimpleNamespace

sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
import make


def test_single_pandas_doc_import_restores_sys_path(monkeypatch, tmp_path) -> None:
    pandas_module = SimpleNamespace(DataFrame=SimpleNamespace(head=object()))
    monkeypatch.setattr(make.importlib, "import_module", lambda name: pandas_module)
    sys_path = sys.path.copy()

    builder = make.DocBuilder(
        single_doc="pandas.DataFrame.head",
        python_path=str(tmp_path),
    )

    assert builder.single_doc_html == "reference/api/pandas.DataFrame.head.html"
    assert sys.path == sys_path


def test_build_site_root_creates_redirects(tmp_path, monkeypatch) -> None:
    source_path = tmp_path / "source"
    root_path = tmp_path / "root"
    build_path = tmp_path / "build"
    (source_path / "about").mkdir(parents=True)
    (source_path / "static").mkdir()
    (source_path / "about" / "team.md").touch()
    root_path.mkdir()
    (root_path / "versions.json").write_text("{}", encoding="utf-8")
    (build_path / "html").mkdir(parents=True)
    for name in ("maintainers.json", "releases.json", "pdeps.json"):
        (build_path / "html" / name).touch()
    monkeypatch.setattr(make, "SOURCE_PATH", str(source_path))
    monkeypatch.setattr(make, "ROOT_PATH", str(root_path))
    monkeypatch.setattr(make, "BUILD_PATH", str(build_path))

    make.DocBuilder._build_site_root()

    redirect = (build_path / "redirects" / "about" / "team.html").read_text(
        encoding="utf-8"
    )
    assert 'location.replace("/docs/about/team.html"' in redirect
    assert (build_path / "root" / "versions.json").exists()
