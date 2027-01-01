from datetime import date
from functools import partial
import json
import subprocess
import sys
from textwrap import dedent
from time import (
    perf_counter,
    sleep,
)

import pytest

from scripts.pr_benchmarks import (
    check,
    measure,
    pack,
    related,
    report,
)
from scripts.pr_benchmarks.changed_code import (
    changed_benchmarks,
    changed_code,
    changed_cython,
    changed_python,
)
from scripts.pr_benchmarks.related import (
    Watch,
    choose,
    choose_matching,
    failed_modules,
    in_children,
    run_all_values,
    run_benchmark,
)
from scripts.pr_benchmarks.report import (
    compare,
    write_comment,
)

# Python warns that a child of a process with threads could hang. related.py gives up
# on a child that does.
FORKS = pytest.mark.filterwarnings("ignore:.*use of fork:DeprecationWarning")


def test_changed_python_ignores_what_does_not_run():
    old = """
    def same(x):
        y = x
        return y

    def edited(x):
        return x
    """
    new = """
    def same(x: int) -> int:
        '''Docs.'''
        # Comment
        y: int = x
        return y

    def edited(x):
        return x + 1
    """
    assert changed_python(dedent(old), dedent(new)) == ({"edited"}, {})


def test_changed_python_follows_constants():
    old = "LIMIT = 1\ndef uses():\n    return LIMIT\ndef other():\n    return 2\n"
    assert changed_python(old, old.replace("= 1", "= 5")) == ({"uses"}, {})


@pytest.mark.parametrize(
    "old, new, changed, inherited",
    [
        # A constant that another class has too
        ("class B:\n    x = 1", "class B:\n    x = 9", {"A.f", "B.g"}, {}),
        # An import from somewhere else
        ("from a import x", "from b import x", {"A.f", "B.g"}, {}),
        # A method that now comes from the parent class
        (
            "class C(A):\n    def f(self): pass",
            "class C(A):\n    pass",
            set(),
            {"C": ["f"]},
        ),
        # Another parent class
        (
            "class C(A):\n    def h(self): pass",
            "class C(B):\n    def h(self): pass",
            {"C.h"},
            {"C": []},
        ),
        # A decorator of a class
        (
            "class C:\n    def h(self): pass",
            "@fast\nclass C:\n    def h(self): pass",
            {"C.h"},
            {},
        ),
        # A constant that is made from another one
        ("y = 1\nx = y * 2", "y = 5\nx = y * 2", {"A.f", "B.g"}, {}),
        # Only for type checkers
        (
            "if TYPE_CHECKING:\n    from a import x",
            "if TYPE_CHECKING:\n    from b import x",
            set(),
            {},
        ),
    ],
)
def test_changed_python_outside_functions(old, new, changed, inherited):
    rest = """
class A:
    x = 1
    def f(self): return self.x

class B:
    x = 2
    def g(self): return self.x
"""
    if old.startswith("class B"):
        # Replace the class in place
        old, new = (rest.replace("x = 1", f"x = {v[-1]}") for v in (old, new))
    else:
        old, new = f"{old}\n{rest}", f"{new}\n{rest}"
    assert changed_python(old, new) == (changed, inherited)


@pytest.mark.parametrize(
    "added, changed, inherited",
    [
        ("_fast = True", {"A.f"}, {}),
        ("take = other", set(), {"B": ["take"]}),
        ("__slots__ = ()", {"B.g"}, {}),
        ("__doc__ = 'x'", set(), {}),
    ],
)
def test_new_class_attribute(added, changed, inherited):
    old = """
class A:
    _fast = False
    def f(self): return self._fast
class B(A):
    def g(self): pass
"""
    assert changed_python(old, f"{old}    {added}\n") == (changed, inherited)


@pytest.mark.parametrize(
    "old, new, expected",
    [
        ("params = [1]", "params = [1, 2]", {"A.time_a", "B.time_b"}),
        ("params = [1]", "params = [1]\n    number = 1", {"A.time_a", "B.time_b"}),
        ("N = 1", "N = 2", {"C.time_c"}),
        ("time_d.unit = 1", "time_d.unit = 2", {"time_d"}),
    ],
)
def test_changed_benchmark_parameters(old, new, expected):
    text = """
N = 1
class A:
    params = [1]
    def time_a(self, n): pass
class B(A):
    def time_b(self, n): pass
class C:
    params = [N]
    def time_c(self, n): pass
def time_d(): pass
time_d.unit = 1
"""
    assert changed_benchmarks(text, text.replace(old, new)) == expected


@pytest.fixture
def commit(tmp_path):
    def git(*args):
        identity = ["-c", "user.name=a", "-c", "user.email=a@example.com"]
        command = ["git", "-C", str(tmp_path), *identity, *args]
        return subprocess.run(
            command, check=True, capture_output=True, text=True
        ).stdout.strip()

    def commit(files):
        for name, text in files.items():
            path = tmp_path / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(dedent(text))
        git("add", "--all")
        git("commit", "--quiet", "--message", "commit")
        return git("rev-parse", "HEAD")

    git("init", "--quiet")
    return commit


def test_changed_cython_reaches_what_python_calls(tmp_path, commit):
    helper = """
    cdef int inner(int x):
        '''
    A line of text at the margin.
        '''
        return x

    def outer(int x):
        return inner(x)

    def unrelated(int x):
        return x
    """
    user = """
    from pandas._libs.helper cimport inner

    def imports_it(x):
        return inner(x)
    """
    files = {"pandas/_libs/helper.pyx": helper, "pandas/_libs/user.pyx": user}
    base = commit(files)
    files["pandas/_libs/helper.pyx"] = helper.replace(
        "return x\n\n    def o", "return x + 1\n\n    def o"
    )
    head = commit(files)
    result = changed_code(str(tmp_path), base, head)
    assert result["cython"] == {
        "pandas._libs.helper": ["inner", "outer"],
        "pandas._libs.user": ["imports_it"],
    }


CYTHON = """
from a cimport one, two

cdef int LIMIT = 5

names = {
    "a": {"b": one},
    "c": 2,
}

cdef enum Kind:
    kind_a = 1

cdef class Table:
    __module__ = "a"
    __rand__ = one
    cdef:
        int size

    def get(self):
        return self.size

@cython.boundscheck(False)
cdef (int64_t, int) pair(int x):
    return one(x), LIMIT

def other(int x):
    return two(x)

cdef classify(int x):
    return x * 7

cpdef ndarray[int64_t, ndim=1] typed(int x):
    n = x + 1
    return n
"""

EVERYTHING = {"classify", "get", "pair", "other", "typed"}


@pytest.mark.parametrize(
    "old, new, expected",
    [
        ("@cython.boundscheck(False)\n", "", {"pair"}),
        ("return one(x), LIMIT", "return one(x), 3", {"pair"}),
        ("LIMIT = 5", "LIMIT = 50", {"LIMIT"}),
        ("int size", "long size", {"size"}),
        ("__rand__ = one", "__rand__ = two", {"__rand__"}),
        ("__rand__ = one", "__rand__ = one\n    __ror__ = one", {"__ror__"}),
        ('__module__ = "a"', '__module__ = "b"', set()),
        ('    "a": {"b": one},\n', "", {"names"}),
        ("    kind_a = 1", "    kind_a = 2", {"Kind", "kind_a"}),
        ("from a cimport one, two", "from a cimport one\nfrom b cimport two", {"two"}),
        ("n = x + 1", "n = x + 2", {"typed"}),
        ("x * 7", "x * 8", {"classify"}),
        ("def other(int x):\n    return two(x)\n", "", {"other"}),
        (
            "cdef class Table:",
            "cdef class Table(Base):",
            EVERYTHING,
        ),
        (
            "\nfrom a",
            "# cython: wraparound=False\nfrom a",
            EVERYTHING,
        ),
        ("cdef int LIMIT", "# A comment\ncdef int LIMIT", set()),
        ("cdef int LIMIT", "cdef int MORE = 1\ncdef int LIMIT", set()),
    ],
)
def test_changed_cython(old, new, expected):
    assert CYTHON.count(old) == 1
    assert changed_cython(CYTHON, CYTHON.replace(old, new)) == expected


def test_changed_decorator_in_a_template():
    text = """
@cython.boundscheck(False)
{{if fast}}
def take_{{name}}(x):
{{else}}
def take_{{name}}(x, y):
{{endif}}
    return x

def other_{{name}}(x):
    return x
"""
    changed = changed_cython(text, text.replace("@cython.boundscheck(False)\n", ""))
    assert changed == {"take_{{name}}", "other_{{name}}"}


def test_cython_helper_used_through_its_module(tmp_path, commit):
    files = {
        "pandas/_libs/util.pxd": "cdef inline bint is_nan(object x):\n    return 0\n",
        "pandas/_libs/a.pyx": """
        from pandas._libs cimport util
        def first(x):
            return util.is_nan(x)
        """,
        "pandas/_libs/b.pyx": """
        cimport pandas._libs.util as u
        def second(x):
            return u.is_nan(x)
        """,
        "pandas/_libs/c.pyx": """
        def third(is_nan):
            return is_nan(1)
        """,
    }
    base = commit(files)
    head = commit({"pandas/_libs/util.pxd": files["pandas/_libs/util.pxd"] + "    0\n"})
    cython = changed_code(str(tmp_path), base, head)["cython"]
    assert cython["pandas._libs.a"] == ["first"]
    assert cython["pandas._libs.b"] == ["second"]
    assert "pandas._libs.c" not in cython


def test_def_that_only_cython_calls(tmp_path, commit):
    source = """
    def _work(x):
        return x

    def roll_max(x):
        return _work(x)

    def calls_it(x):
        return roll_max(x)
    """
    files = {
        "pandas/_libs/a.pyx": source,
        "pandas/core/b.py": """
        def f(x):
            '''Like _work.'''
            return a.roll_max(x)  # _work
        """,
    }
    base = commit(files)
    changed = source.replace("return x\n", "return x + 1\n")
    head = commit({"pandas/_libs/a.pyx": changed})
    result = changed_code(str(tmp_path), base, head)
    assert result["cython"] == {"pandas._libs.a": ["_work", "roll_max"]}
    assert result["stopped"] == ["roll_max"]


@pytest.mark.parametrize(
    "imported",
    [
        "from pandas._libs.table cimport Table",
        "from pandas._libs import (\n    a,\n    table as _table,\n)",
    ],
)
def test_method_of_an_imported_class(tmp_path, commit, imported):
    table = """
    cdef class Table:
        cpdef get_item(self, x):
            return x
    """
    files = {
        "pandas/_libs/table.pyx": table,
        "pandas/_libs/index.pyx": f"{imported}\n\ndef get_loc(self, x):\n"
        "    return self.mapping.get_item(x)\n",
        "pandas/_libs/other.pyx": "def other(x):\n    return x.get_item(1)\n",
    }
    base = commit(files)
    head = commit({"pandas/_libs/table.pyx": table.replace("return x", "return 1")})
    assert changed_code(str(tmp_path), base, head)["cython"] == {
        "pandas._libs.index": ["get_loc"],
        "pandas._libs.table": ["get_item"],
    }


def test_templated_def_that_python_calls(tmp_path, commit):
    helper = "def take_{{name}}(x):\n    return x\n"
    files = {
        "pandas/_libs/helper.pxi.in": helper,
        "pandas/_libs/a.pyx": 'include "helper.pxi"\n\ndef median(x):\n'
        "    return take_int8(x)\n",
        "pandas/core/take.py": "def take(x):\n    return take_int8(x)\n",
    }
    base = commit(files)
    head = commit({"pandas/_libs/helper.pxi.in": helper.replace("return x", "pass")})
    result = changed_code(str(tmp_path), base, head)
    assert result["cython"] == {"pandas._libs.a": [r"take_\w*"]}
    assert result["stopped"] == [r"take_\w*"]


def test_operator_that_a_function_makes(tmp_path, commit):
    source = """
    def _make_operator(name):
        return name

    cdef class Delta:
        __add__ = _make_operator("+")
        other = 1
    """
    base = commit({"pandas/_libs/a.pyx": source})
    head = commit({"pandas/_libs/a.pyx": source.replace("return name", "return 1")})
    result = changed_code(str(tmp_path), base, head)
    assert result["cython"] == {"pandas._libs.a": ["__add__", "_make_operator"]}
    assert result["unseen"] == ["pandas._libs.a"]


@pytest.mark.parametrize("decorator", ["property", "cache_readonly"])
def test_changed_cython_property(tmp_path, commit, decorator):
    source = f"""
    cdef class Offset:
        @{decorator}
        def freqstr(self) -> str:
            return "a"
    """
    base = commit({"pandas/_libs/a.pyx": source})
    head = commit({"pandas/_libs/a.pyx": source.replace('"a"', '"b"')})
    assert changed_code(str(tmp_path), base, head)["unseen"] == ["pandas._libs.a"]


def test_changed_c_files(tmp_path, commit):
    include = "pandas/_libs/include/pandas"
    files = {
        "pandas/_libs/meson.build": """
        libs = {
            'json': {
                'sources': ['src/json.c', 'src/encode.c'],
            },
            'user': {'sources': ['user.pyx']},
        }
        """,
        "pandas/_libs/src/json.c": "int json;\n",
        "pandas/_libs/src/encode.c": "int encode;\n",
        f"{include}/inner.h": "int inner(int);\n",
        f"{include}/outer.h": '#include "pandas/inner.h"\n',
        "pandas/_libs/src/inner_sse2.c": '#include "pandas/inner.h"\n',
        "pandas/_libs/user.pyx": """
        cdef extern from "pandas/outer.h":
            int inner(int x) nogil

        def uses(x):
            return inner(x)

        def unrelated(x):
            return x
        """,
    }
    base = commit(files)
    middle = commit({"pandas/_libs/src/encode.c": "int faster;\n"})
    result = changed_code(str(tmp_path), base, middle)
    assert result["cython"] == {"pandas._libs.json": [".*"]}
    text = files["pandas/_libs/src/inner_sse2.c"] + "int x;\n"
    head = commit({"pandas/_libs/src/inner_sse2.c": text})
    result = changed_code(str(tmp_path), middle, head)
    assert result["cython"] == {"pandas._libs.user": ["inner", "uses"]}


def test_changed_binary_file(tmp_path, commit):
    base = commit({"pandas/a.py": "x = 1\n"})
    path = tmp_path / "pandas" / "tests" / "data.xlsx"
    path.parent.mkdir()
    path.write_bytes(b"\xa7\xff\x00")
    head = commit({"pandas/a.py": "def f(): pass\n"})
    assert changed_code(str(tmp_path), base, head)["python"] == {"pandas/a.py": ["f"]}


def test_changed_tests_and_docs_need_no_benchmarks(tmp_path, commit):
    base = commit({"pandas/a.py": "x = 1\n"})
    head = commit({"pandas/tests/test_a.py": "def test(): pass\n", "doc/a.rst": "a"})
    assert not any(changed_code(str(tmp_path), base, head).values())


@pytest.fixture
def watch():
    def watch(**changed):
        empty = {"python": {}, "benchmarks": {}, "cython": {}}
        empty |= {"inherited": {}, "unseen": []}
        return Watch(empty | changed, "/repo/asv_bench/benchmarks")

    return watch


def test_watch_marks_inherited_methods(watch, tmp_path, monkeypatch):
    path = tmp_path / "pandas" / "watched_example.py"
    path.parent.mkdir()
    path.write_text(
        "class A:\n"
        "    def take(self): pass\n"
        "    def other(self): pass\n"
        "class B(A): pass\n"
    )
    monkeypatch.syspath_prepend(str(path.parent))
    import watched_example

    inherited = {"watched_example.py": {"B": ["take"], "Gone": ["x"]}}
    watched = watch(inherited=inherited)
    assert watched.is_changed_python(watched_example.A.take.__code__)
    assert not watched.is_changed_python(watched_example.A.other.__code__)


def test_watch_looks_inside_partial_and_base_classes(watch):
    class Base:
        def __init__(self): ...

    class Child(Base): ...

    class Other: ...

    def function(): ...

    Base.__module__ = "pandas._libs.a"
    watched = watch(cython={"pandas._libs.a": ["__init__"], __name__: ["function"]})
    assert watched.is_changed_cython(partial(partial(function, 1), 2))
    assert watched.is_changed_cython(Child)
    assert not watched.is_changed_cython(Other)
    assert not watched.is_changed_cython(partial(len))


def test_watch_counts_time_after_a_generator_is_closed(watch):
    def changed():
        # any stops early, which closes the generator
        any(x for x in [1, 2])
        sleep(0.05)

    watched = watch()
    for code in (changed.__code__, *changed.__code__.co_consts):
        if hasattr(code, "co_name"):
            watched.known[code] = True
    with watched.on():
        began = perf_counter()
        changed()
        total = perf_counter() - began
    assert watched.depth == 0
    assert watched.inside > total / 2


def test_watch_counts_a_call_without_an_end(watch):
    watched = watch()
    watched.enter()
    watched.enter()
    sleep(0.01)
    watched.finish()
    assert watched.depth == 0
    assert watched.inside >= 0.01
    inside = watched.inside
    watched.finish()
    assert watched.inside == inside


def test_watch_looks_at_parameters(watch):
    class Offset: ...

    class Child(Offset): ...

    Offset.__module__ = "pandas._libs.a"
    watched = watch(unseen=["pandas._libs.a"])
    assert watched.uses_unseen((1, Child()))
    assert watched.uses_unseen(({"a": Child()},))
    assert watched.uses_unseen(([Child()],))
    assert not watched.uses_unseen((1, "a", [2], Offset))
    assert not watch().uses_unseen((Child(),))


def test_watch_knows_functions_with_a_public_module(watch):
    def function(): ...

    function.__module__ = "pandas.api.types"
    watched = watch(cython={__name__: ["function"]})
    assert watched.is_changed_cython(function)


@FORKS
@pytest.mark.parametrize("many", [200, 3])
def test_combinations_of_parameters(watch, monkeypatch, many):
    # Only a combination that is not on the diagonal gets to the changed code.
    monkeypatch.setattr(related, "MANY", many)

    def changed(): ...

    class Benchmark:
        name = "time_a"
        params = (["1", "2"], ["x", "y"])
        _setup_cache = None

        def set_param_idx(self, i):
            self.i = i

        def do_setup(self):
            return False

        def do_teardown(self): ...

        def _build_params(self):
            return ()

        def func(self):
            if self.i == 1:
                changed()

    watched = watch()
    watched.known[changed.__code__] = True
    total, found, lost = related.watch_all([Benchmark()], watched, 1)
    assert (total, lost) == (4, [])
    assert [name for name, _ in found] == (["time_a(1, y)"] if many == 200 else [])


def test_every_value_is_used_when_combinations_are_skipped():
    class Benchmark:
        params = (["a", "b"], ["x", "y", "z"])

    accepted = {0, 1, 5}  # (a, x), (a, y), (b, z)
    ran = []

    def run(i):
        ran.append(i)
        return i in accepted

    tried = run_all_values(Benchmark, run)
    assert accepted <= set(tried)
    assert len(ran) == len(set(ran))


@FORKS
@pytest.mark.parametrize("changed, found", [(True, [("a", 1.0)]), (False, [])])
def test_benchmark_that_fails_in_changed_code_is_kept(watch, changed, found):
    def fails():
        raise TypeError

    class Benchmark:
        name = "a"
        params = ()
        _setup_cache = None
        func = staticmethod(fails)

        def do_setup(self):
            return False

        def _build_params(self):
            return ()

    watched = watch()
    watched.known[fails.__code__] = changed
    # In a child process, because run_benchmark closes the output
    results = in_children(run_benchmark, [(Benchmark(), [0], watched)], jobs=1)
    assert results == [(found, [0])]


@FORKS
def test_pattern_leaves_out_skipped_parameters():
    class Benchmark:
        name = "time_a"
        params = (["1", "2", "3", "4", "5"],)
        _setup_cache = None

        def set_param_idx(self, i):
            self.i = i

        def do_setup(self):
            if self.i == 3:
                raise ValueError
            return self.i < 2

        def do_teardown(self): ...

    assert choose_matching([Benchmark()], "time_a", 2, 1) == (
        5,
        ["time_a(3)", "time_a(4)"],
    )
    assert choose_matching([Benchmark()], "nothing", 2, 1) == (0, [])
    # A full name, which does not match itself as a regular expression
    assert choose_matching([Benchmark()], "time_a(5)", 2, 1) == (1, ["time_a(5)"])


def test_failed_modules(tmp_path):
    root = tmp_path / "benchmarks"
    root.mkdir()
    (root / "broken.py").write_text("import nothing_like_this\n")
    assert failed_modules(str(root)) == ["benchmarks.broken"]


def test_benchmarks_that_the_old_version_cannot_import(tmp_path):
    bench = tmp_path / "asv_bench"
    (bench / "benchmarks").mkdir(parents=True)
    for name, text in (("good", "x = 1"), ("new", "import nothing_like_this")):
        (bench / "benchmarks" / f"{name}.py").write_text(text)
    copy = measure.copy_benchmarks(sys.executable, bench, "base")
    assert (copy / "benchmarks" / "good.py").exists()
    assert not (copy / "benchmarks" / "new.py").exists()
    assert (bench / "benchmarks" / "new.py").exists()


def test_asv_without_results(tmp_path, monkeypatch):
    monkeypatch.setattr(measure.subprocess, "run", lambda *args, **kwargs: None)
    assert measure.run_once(sys.executable, "a" * 40, tmp_path, ["a"], 1) == {}
    assert measure.units(tmp_path) == {}


def run_measure(tmp_path, monkeypatch, run_once):
    related = {"watched": 9, "related": 3, "lost": [], "changed": {}}
    related["chosen"] = ["c", "a", "b"]
    (tmp_path / "related.json").write_text(json.dumps(related))
    monkeypatch.setattr(measure, "GROUP", 2)
    monkeypatch.setattr(measure, "copy_benchmarks", lambda python, bench, side: bench)
    monkeypatch.setattr(measure, "run_once", run_once)
    args = ["--related", str(tmp_path / "related.json"), "--bench-dir", str(tmp_path)]
    args += ["--base", "base", "--head", "head", "--out", str(tmp_path / "out.json")]
    args += ["--base-python", "x", "--head-python", "x"]
    monkeypatch.setattr(sys, "argv", ["measure.py", *args])
    measure.main()
    return json.loads((tmp_path / "out.json").read_text())


def test_measure_is_not_misled_by_a_machine_that_gets_faster(tmp_path, monkeypatch):
    order = []

    def run_once(python, commit, bench_dir, names, seconds):
        order.append((commit, "".join(names)))
        return dict.fromkeys(names, 100 - len(order))

    result = run_measure(tmp_path, monkeypatch, run_once)
    assert order[:4] == [("base", "ab"), ("head", "ab"), ("base", "c"), ("head", "c")]
    assert order[4:6] == [("head", "ab"), ("base", "ab")]
    assert result["rounds"] == 4
    for timing in result["timings"]:
        assert len(timing["base"]) == 4
        assert sum(timing["base"]) == sum(timing["head"])


def test_measure_keeps_what_it_has_when_time_runs_out(tmp_path, monkeypatch):
    calls = []

    def run_once(python, commit, bench_dir, names, seconds):
        calls.append(names)
        if len(calls) == 15:
            raise subprocess.TimeoutExpired("asv", seconds)
        return dict.fromkeys(names, 1.0)

    result = run_measure(tmp_path, monkeypatch, run_once)
    assert (result["rounds"], result["out_of_time"]) == (3, True)
    runs = {
        row["name"]: (len(row["base"]), len(row["head"])) for row in result["timings"]
    }
    assert runs == {"a": (4, 4), "b": (4, 4), "c": (3, 3)}


def test_choose_takes_turns_between_benchmarks():
    found = [("a(1)", 0.9), ("a(2)", 0.8), ("b", 0.1), ("a(3)", 0.7)]
    assert choose(found, 3) == ["a(1)", "b", "a(2)"]


@pytest.mark.parametrize("results", [None, {"rounds": 4}])
def test_pack(tmp_path, monkeypatch, results):
    paths = [tmp_path / name for name in ("results.json", "log.txt", "upload.json")]
    if results:
        paths[0].write_text(json.dumps(results))
    paths[1].write_bytes(b"start \xff" + b"a" * 300_000 + b"end")
    options = zip(("--results", "--log", "--out"), map(str, paths), strict=True)
    monkeypatch.setattr(sys, "argv", ["pack.py", *(x for o in options for x in o)])
    pack.main()

    packed = json.loads(paths[2].read_text())
    log = packed.pop("log")
    assert packed == (results or {})
    assert log.startswith("start ") and log.endswith("aend")
    assert len(log) == 250_005


@pytest.mark.parametrize(
    "head, group",
    [
        ([1.5, 1.6, 1.7], "slower"),
        ([0.5, 0.6, 0.7], "faster"),
        ([1.08, 1.09, 1.12], "small"),
        ([0.90, 0.93, 0.94], "small"),
        # 8% apart, but the runs overlap
        ([1.0, 1.08, 1.09], "same"),
        ([1.04, 1.04, 1.04], "same"),
        # The middle value is far off, but the runs overlap
        ([1.0, 1.5, 1.6], "same"),
        ([], "failed"),
        ([float("nan"), "1", None, 10**400], "failed"),
        # Too few runs to tell a change from noise
        ([1.5, 1.6], "unsure"),
    ],
)
def test_compare(head, group):
    groups = compare([{"name": "a", "base": [0.99, 1.0, 1.01], "head": head}])
    assert [name for name, rows in vars(groups).items() if rows] == [group]


def test_comment_is_safe():
    name = "a`|\n@everyone <img src=x> [x](https://example.com)"
    timing = {"name": name, "unit": "seconds", "base": [1.0] * 3, "head": [2.0] * 3}
    results = {"timings": [timing], "rounds": 3, "machine": "`@someone"}
    comment = write_comment(results, "b" * 40, "h" * 40, "https://url", "")
    (row,) = (line for line in comment.splitlines() if "a?" in line)
    assert row.count("`") == 2
    assert row.count("|") == 5
    assert "@" not in comment


@pytest.mark.parametrize(
    "results", [{}, {"timings": 3}, {"timings": [3], "rounds": "x"}]
)
def test_comment_without_results(results):
    assert write_comment(results, "b" * 40, "h" * 40, "https://url", "")


def comment(*timings, **results):
    rows = [dict(zip(("name", "base", "head"), row, strict=True)) for row in timings]
    results = {"timings": rows, "rounds": 3, **results}
    return write_comment(results, "b" * 40, "h" * 40, "https://url", "")


def test_comment_when_nothing_was_compared():
    text = comment(("broken", [1.0] * 3, []))
    assert "No change" not in text
    assert "Nothing could be compared" in text
    assert "### Failed after the change\n\n- `broken`" in text


def test_comment_counts_only_what_was_compared():
    text = comment(("a", [1.0] * 3, [1.0] * 3), ("b", [1.0], [2.0]))
    assert "**No change** in 1 timings" in text
    assert "1 ran too few times" in text


def test_comment_with_small_changes():
    small = ("a", [1.0] * 3, [1.08] * 3)
    text = comment(small, ("b", [1.0] * 3, [1.0] * 3))
    assert "**No clear change**, but 1 possibly changed a little, in 2 timings" in text
    assert "### Possible small changes" in text
    assert "| 1.08 | `a` |" in text

    text = comment(small, ("b", [1.0] * 3, [2.0] * 3))
    assert "**1 slower, 0 faster, 1 possibly changed a little**, 0 same" in text


def test_comment_after_an_incomplete_search():
    text = comment(lost=["a.b`"])
    assert "incomplete" in text
    assert "`a.b?`" in text
    assert "incomplete" not in comment()


def test_comment_names_functions_that_were_not_followed():
    text = comment(changed={"stopped": ["is_monotonic@"]})
    assert "Found no benchmarks that run the code that changed" in text
    assert "Cython code also calls `is_monotonic" in text
    assert "@" not in text


@pytest.mark.parametrize(
    "share, unseen, note", [(0.014, [], True), (0.5, [], False), (0.014, ["a"], False)]
)
def test_comment_when_little_time_is_in_changed_code(share, unseen, note):
    row = ("a", [1.0] * 3, [1.0] * 3)
    text = comment(row, shares={"a": share, "b": "x"}, changed={"unseen": unseen})
    assert ("at most 1.4% of their time" in text) == note
    text = comment(("a", [1.0] * 3, [0.5] * 3), shares={"a": share}, changed={})
    assert "of their time" not in text


def test_comment_when_only_the_module_is_known():
    row = ("a", [1.0] * 3, [1.0] * 3)
    assert "timings that may run the changed" in comment(row, changed={"unseen": ["a"]})
    assert "timings that run the changed" in comment(row, changed={"unseen": []})


def test_comment_about_memory():
    row = {"name": "a", "unit": "bytes", "base": [2e8] * 3, "head": [3e8] * 3}
    results = {"timings": [row], "rounds": 3}
    text = write_comment(results, "b" * 40, "h" * 40, "https://url", "")
    assert "**1 with more memory, 0 with less**, 0 same" in text
    assert "### More memory" in text
    assert "lower" not in text


def test_comment_after_running_out_of_time():
    text = comment(("a", [1.0] * 2, [2.0] * 2), out_of_time=True, rounds=2)
    assert "ran out of time" in text
    text = comment(("a", [], []), out_of_time=True, rounds=0)
    assert "did not finish. It ran out of time" in text


@pytest.mark.parametrize(
    "value, unit, expected",
    [
        (0.99996, "seconds", "1000 ms"),
        (1010 * 2**20, "bytes", "1010 MiB"),
        (0.0123, "seconds", "12.3 ms"),
    ],
)
def test_show(value, unit, expected):
    assert report.show(value, unit) == expected


def test_report_command(tmp_path, monkeypatch, capsys):
    results = tmp_path / "results.json"
    results.write_text("[" * 200_000)
    args = ["report.py", str(results), "--base", "b", "--head", "h", "--url", "u"]
    monkeypatch.setattr(sys, "argv", [*args, "--pattern=-rolling|expanding$"])
    report.main()
    assert "did not finish" in capsys.readouterr().out


class FakeGitHub:
    """Answers like the API, and keeps what would have been changed."""

    def __init__(self, permission="write", runs=()):
        self.permission = permission
        self.runs = runs
        self.changes = []

    def __call__(self, path, method="GET", **fields):
        path = path.removeprefix("repos/o/r/")
        if method != "GET":
            self.changes.append((path, *fields.values()))
            return ""
        if path.startswith("collaborators/"):
            if self.permission is None:
                raise subprocess.CalledProcessError(1, "gh", stderr="gh: (HTTP 404)")
            return json.dumps({"permission": self.permission})
        if path.startswith("actions/"):
            return json.dumps({"workflow_runs": self.runs if "=queued" in path else []})
        if path == "pulls/7":
            return '{"head": {"sha": "abc"}, "base": {"ref": "3.0.x", "sha": "old"}}'
        assert path == "compare/3.0.x...abc?per_page=1"
        return '{"merge_base_commit": {"sha": "def"}}'


def request_benchmarks(monkeypatch, body, state="open", last_day=date.max, **kwargs):
    github = FakeGitHub(**kwargs)
    monkeypatch.setattr(check, "LAST_DAY", last_day)
    monkeypatch.setattr(check, "api", github)
    event = {
        # What GitHub says here about the author must not matter.
        "comment": {
            "id": 5,
            "body": body,
            "user": {"login": "someone"},
            "author_association": "MEMBER",
        },
        "issue": {"number": 7, "state": state},
    }
    return check.check("o/r", event, own_run=1), github.changes


@pytest.mark.parametrize("permission", ["admin", "write"])
def test_check_lets_maintainers_start(monkeypatch, permission):
    outputs, changes = request_benchmarks(
        monkeypatch, "/benchmark rolling.Methods\r\nThanks", permission=permission
    )
    assert outputs == {
        "allowed": "yes",
        "base": "def",
        "head": "abc",
        "pattern": "rolling.Methods",
    }
    assert changes == [("issues/comments/5/reactions", "eyes")]


@pytest.mark.parametrize("permission", ["read", "none", "triage", "", None])
@pytest.mark.parametrize("body", ["/benchmark", "/benchmark cancel", "/benchmark ("])
def test_check_ignores_everyone_else(monkeypatch, permission, body):
    runs = [{"id": 2, "display_title": "Benchmarks for #7"}]
    result = request_benchmarks(monkeypatch, body, permission=permission, runs=runs)
    assert result == ({}, [])


def test_check_stops_if_the_permission_is_unknown(monkeypatch):
    def fail(path, method="GET", **fields):
        raise subprocess.CalledProcessError(1, "gh", stderr="gh: (HTTP 502)")

    monkeypatch.setattr(check, "api", fail)
    with pytest.raises(subprocess.CalledProcessError):
        check.may_benchmark("o/r", "someone")


@pytest.mark.parametrize("body", ["", "/benchmarks", "Try\n/benchmark", "`/benchmark`"])
def test_check_needs_the_command_first(monkeypatch, body):
    assert request_benchmarks(monkeypatch, body) == ({}, [])


@pytest.mark.parametrize("pattern", ["(", "a;b", "$(id) `id`", "é", "a" * 301, "a\rb"])
def test_check_refuses_bad_patterns(monkeypatch, pattern):
    outputs, changes = request_benchmarks(monkeypatch, f"/benchmark {pattern}")
    assert outputs == {}
    assert len(changes) == 1
    assert "not a benchmark name" in changes[0][1]


def test_check_cancels_only_this_pull_request(monkeypatch):
    runs = [
        {"id": 1, "display_title": "Benchmarks for #7"},  # The run that cancels
        {"id": 2, "display_title": "Benchmarks for #7"},
        {"id": 3, "display_title": "Benchmarks for #71"},
    ]
    outputs, changes = request_benchmarks(
        monkeypatch, "/benchmark cancel", state="closed", runs=runs
    )
    assert outputs == {}
    assert changes == [
        ("actions/runs/2/cancel",),
        ("issues/7/comments", "Benchmark runs cancelled: 1."),
    ]


def test_check_refuses_after_the_last_day(monkeypatch):
    outputs, changes = request_benchmarks(
        monkeypatch, "/benchmark", last_day=date(2020, 1, 31)
    )
    assert outputs == {}
    assert len(changes) == 1
    assert "stopped after 2020-01-31" in changes[0][1]

    # Cancelling still works
    outputs, changes = request_benchmarks(
        monkeypatch, "/benchmark cancel", last_day=date(2020, 1, 31)
    )
    assert changes == [("issues/7/comments", "Benchmark runs cancelled: 0.")]


def test_check_refuses_closed_pull_requests(monkeypatch):
    outputs, changes = request_benchmarks(monkeypatch, "/benchmark", state="closed")
    assert outputs == {}
    assert changes == [
        ("issues/7/comments", "Benchmarks only run on open pull requests.")
    ]
