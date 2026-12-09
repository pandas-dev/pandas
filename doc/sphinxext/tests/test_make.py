import os
import pathlib
import sys
from types import SimpleNamespace

sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
import make


def test_sphinx_build_sets_child_environment(monkeypatch, tmp_path) -> None:
    child_env = {}

    def fake_call(_cmd, env):
        child_env.update(env)
        return 0

    monkeypatch.setenv("PYTHONPATH", "parent-python-path")
    monkeypatch.setenv("MPLBACKEND", "parent-backend")
    monkeypatch.setattr(make.subprocess, "call", fake_call)
    builder = make.DocBuilder(python_path=str(tmp_path))

    assert builder._sphinx_build("html") == 0
    assert child_env["PYTHONPATH"] == str(tmp_path)
    assert child_env["MPLBACKEND"] == "module://matplotlib.backends.backend_agg"
    assert child_env["LC_ALL"] == "C"
    assert os.environ["PYTHONPATH"] == "parent-python-path"
    assert os.environ["MPLBACKEND"] == "parent-backend"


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


def test_run_os_passes_working_directory(monkeypatch, tmp_path) -> None:
    check_call = []
    monkeypatch.setattr(
        make.subprocess,
        "check_call",
        lambda *args, **kwargs: check_call.append((args, kwargs)),
    )

    make.DocBuilder._run_os("make", cwd=tmp_path)

    assert check_call == [
        (
            (("make",),),
            {
                "stdout": sys.stdout,
                "stderr": sys.stderr,
                "cwd": tmp_path,
            },
        )
    ]


def test_latex_stops_when_sphinx_fails(monkeypatch) -> None:
    monkeypatch.setattr(make.sys, "platform", "darwin")
    builder = make.DocBuilder()
    monkeypatch.setattr(builder, "_sphinx_build", lambda kind: 1)
    commands = []
    monkeypatch.setattr(
        builder,
        "_run_os",
        lambda *args, **kwargs: commands.append((args, kwargs)),
    )

    assert builder.latex() == 1
    assert builder.latex(force=True) == 1
    assert commands == []
