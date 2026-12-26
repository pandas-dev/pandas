"""
Choose the benchmarks that run the code a pull request changes.

Every benchmark is run once with each set of its parameters, while watching for the
changed functions. Only the few that have very many sets are sampled first. The ones
that spend the largest share of their time in those functions are kept, up to a
limit. Benchmarks run side by side in here, because only the share matters and not
the exact time.

This runs pull request code, so it belongs on the benchmark machine.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import contextlib
import functools
import gc
import importlib
import inspect
import itertools
import json
import multiprocessing
from operator import attrgetter
import os
from pathlib import Path
import re
import sys
import tempfile
from time import perf_counter
from typing import (
    TYPE_CHECKING,
    Protocol,
)

if TYPE_CHECKING:
    from collections.abc import (
        Callable,
        Iterable,
        Iterator,
        Sequence,
    )
    from multiprocessing.connection import Connection
    from types import CodeType

    from scripts.pr_benchmarks.changed_code import ChangedCode

TOOL = 3  # An id that sys.monitoring leaves free
CHUNK = 40  # Sets of parameters that one child process runs
MANY = 200  # Above this many sets of parameters, try some of them first
TIMEOUT = 300  # Seconds for one child process


class Benchmark(Protocol):
    """The parts of asv's benchmarks that are used here."""

    name: str
    params: list[list[str]]
    func: Callable[..., object]
    _setup_cache: object

    def set_param_idx(self, param_idx: int) -> None: ...
    def do_setup(self) -> bool: ...  # Whether it skips these parameters
    def do_teardown(self) -> None: ...
    def do_setup_cache(self) -> object: ...
    def set_cache(self, cache: object) -> None: ...
    def _build_params(self) -> Sequence[object]: ...


class Watch:
    """Measure the time spent in the changed functions."""

    def __init__(self, changed: ChangedCode, benchmark_dir: str) -> None:
        self.files = {
            **changed["python"],
            **{f"benchmarks/{k}": v for k, v in changed["benchmarks"].items()},
        }
        self.cython = {
            module: re.compile("|".join(names))
            for module, names in changed["cython"].items()
        }
        self.benchmark_dir = os.path.dirname(benchmark_dir) + os.sep
        self.unseen = set(changed["unseen"])
        self.known: dict[CodeType, bool] = {}
        self.types: dict[tuple[type, str], tuple[bool, bool]] = {}
        for path, classes in changed["inherited"].items():
            self._mark_inherited(path, classes)
        self.reset()

    def _mark_inherited(self, path: str, classes: dict[str, list[str]]) -> None:
        """Mark the methods that classes now get from another class."""
        try:
            name = path.removesuffix(".py").removesuffix("/__init__")
            module = importlib.import_module(name.replace("/", "."))
        except Exception:
            # The benchmarks cannot import it either, and that is reported.
            return
        for qualified, methods in classes.items():
            try:
                owner = attrgetter(qualified)(module)
            except AttributeError:
                continue
            for method in methods or dir(owner):
                found = inspect.getattr_static(owner, method, None)
                # Look inside properties, class methods and decorators.
                for field in (None, "fget", "fset", "func", "__func__", "__wrapped__"):
                    inner = getattr(found, field, None) if field else found
                    code = getattr(inner, "__code__", None)
                    if code is not None and "/pandas/" in code.co_filename:
                        self.known[code] = True

    def reset(self) -> None:
        self.depth = 0
        self.started = 0.0
        self.inside = 0.0
        self.calls = 0
        self.near = False

    def enter(self) -> None:
        self.calls += 1
        if self.depth == 0:
            self.started = perf_counter()
        self.depth += 1

    def leave(self) -> None:
        if self.depth:
            self.depth -= 1
            if self.depth == 0:
                self.inside += perf_counter() - self.started

    def finish(self) -> None:
        """
        Count the time of a call that did not report its end.

        Python does not report it for a Cython method that is called with ``*args``.
        """
        if self.depth:
            self.depth = 1
            self.leave()

    def is_changed_python(self, code: CodeType) -> bool:
        if (known := self.known.get(code)) is None:
            path = code.co_filename
            if path.startswith(self.benchmark_dir):
                path = path.removeprefix(self.benchmark_dir)
            else:
                path = "pandas/" + path.rpartition("/pandas/")[2]
            names = self.files.get(path, ())
            outer = code.co_qualname.split(".<locals>")[0]
            known = self.known[code] = outer in names
        return known

    def is_changed_cython(self, function: object) -> bool:
        while isinstance(function, functools.partial):
            function = function.func
        if isinstance(function, type):
            # Calling a class runs its constructor.
            return self.is_changed_member(function, "__init__")
        name = getattr(function, "__name__", None)
        module = getattr(function, "__module__", None)
        # Some functions in the public API say that they are from another module.
        scope = getattr(function, "__globals__", None)
        if isinstance(scope, dict):
            module = scope.get("__name__", module)
        if not isinstance(module, str):
            owner = getattr(function, "__objclass__", None)
            owner = owner or type(getattr(function, "__self__", None))
            return isinstance(name, str) and self.is_changed_member(owner, name)
        self.near |= module in self.unseen
        pattern = self.cython.get(module)
        if pattern is None or not isinstance(name, str):
            return False
        return pattern.fullmatch(name) is not None

    def is_changed_member(self, owner: type, name: str) -> bool:
        """Whether a class, or one that it inherits from, has a changed method."""
        if (known := self.types.get((owner, name))) is None:
            constructors = ("__cinit__", "__init__", "__new__")
            names = constructors if name == "__init__" else (name,)
            modules = {cls.__module__ for cls in type.mro(owner)}
            patterns = [self.cython[m] for m in modules if m in self.cython]
            known = self.types[owner, name] = (
                any(pattern.fullmatch(n) for pattern in patterns for n in names),
                not self.unseen.isdisjoint(modules),
            )
        self.near |= known[1]
        return known[0]

    def uses_unseen(self, values: Iterable[object]) -> bool:
        """Whether any of these objects has a changed operator or property."""
        if not self.unseen:
            return False
        inside: list[object] = []
        for value in values:
            if isinstance(value, dict):
                inside += value.values()
            elif isinstance(value, (list, tuple)):
                inside += value
        return any(
            cls.__module__ in self.unseen
            for kind in {type(value) for value in [*values, *inside]}
            for cls in type.mro(kind)
        )

    @contextlib.contextmanager
    def on(self) -> Iterator[None]:
        monitoring = sys.monitoring
        events = monitoring.events

        def start(code: CodeType, offset: int) -> object:
            if not self.is_changed_python(code):
                return monitoring.DISABLE
            self.enter()
            return None

        def stop(code: CodeType, offset: int, value: object) -> object:
            if not self.is_changed_python(code):
                return monitoring.DISABLE
            self.leave()
            return None

        def unwind(code: CodeType, offset: int, error: BaseException) -> None:
            if self.is_changed_python(code):
                self.leave()

        def throw(code: CodeType, offset: int, error: BaseException) -> None:
            # Closing a generator early resumes it with an error, and unwinds it.
            if self.is_changed_python(code):
                self.enter()

        def call(code: CodeType, offset: int, function: object, first: object) -> None:
            if self.is_changed_cython(function):
                self.enter()

        def returned(
            code: CodeType, offset: int, function: object, first: object
        ) -> None:
            if self.is_changed_cython(function):
                self.leave()

        callbacks: dict[int, Callable[..., object]] = {
            events.PY_START: start,
            events.PY_RESUME: start,
            events.PY_RETURN: stop,
            events.PY_YIELD: stop,
            events.PY_UNWIND: unwind,
            events.PY_THROW: throw,
        }
        if self.cython:
            callbacks |= {
                events.CALL: call,
                events.C_RETURN: returned,
                events.C_RAISE: returned,
            }
        monitoring.use_tool_id(TOOL, "pandas-benchmarks")
        for event, callback in callbacks.items():
            monitoring.register_callback(TOOL, event, callback)
        chosen = events.PY_START | events.PY_RESUME | events.PY_RETURN
        chosen |= events.PY_YIELD | events.PY_UNWIND | events.PY_THROW
        if self.cython:
            chosen |= events.CALL
        monitoring.set_events(TOOL, chosen)
        try:
            yield
        finally:
            monitoring.set_events(TOOL, 0)
            monitoring.free_tool_id(TOOL)


def find_benchmarks(root: str) -> list[Benchmark]:
    from asv_runner.discovery import disc_benchmarks

    return list(disc_benchmarks(root, ignore_import_errors=True))


def failed_modules(root: str) -> list[str]:
    """The benchmark files that could not be imported."""
    names = []
    for path in sorted(Path(root).rglob("*.py")):
        parts = path.relative_to(Path(root).parent).with_suffix("").parts
        names.append(".".join(parts).removesuffix(".__init__"))
    return [name for name in names if name not in sys.modules]


def full_names(benchmark: Benchmark) -> list[str]:
    """The name with each set of parameters, as asv matches it with --bench."""
    if not benchmark.params:
        return [benchmark.name]
    combinations = itertools.product(*benchmark.params)
    return [f"{benchmark.name}({', '.join(names)})" for names in combinations]


def spread(benchmark: Benchmark) -> list[int]:
    """
    A few sets of parameters that use every value of every parameter.

    Trying all sets of a benchmark that never runs the changed code is most of the
    work: one group-by benchmark has 1,632 of them, but no parameter over 34.
    """
    chosen = {0}
    lengths = [len(values) for values in benchmark.params]
    for turn in range(max(lengths, default=0)):
        index = 0
        for length in lengths:
            index = index * length + turn % length
        chosen.add(index)
    return sorted(chosen)


def run_all_values(benchmark: Benchmark, run: Callable[[int], bool]) -> list[int]:
    """
    Run until every value of every parameter was used, and return what was tried.

    A benchmark can skip some combinations, so a value may need several attempts.
    """
    sets = list(itertools.product(*(range(len(v)) for v in benchmark.params)))
    tried: set[int] = set()
    used: set[tuple[int, int]] = set()

    def attempt(i: int) -> None:
        tried.add(i)
        if run(i):
            used.update(enumerate(sets[i]))

    for i in spread(benchmark):
        attempt(i)
    for i, values in enumerate(sets):
        if i not in tried and not used.issuperset(enumerate(values)):
            attempt(i)
    return sorted(tried)


def prepare(benchmark: Benchmark, folder: str) -> None:
    """Get ready to run a benchmark in a child process."""
    # Some benchmarks write files with the same name.
    os.chdir(folder)
    # If memory runs out, lose this process and not the one that waits for it.
    with contextlib.suppress(OSError):
        Path("/proc/self/oom_score_adj").write_text("1000")
    sink = os.open(os.devnull, os.O_WRONLY)
    os.dup2(sink, 1)
    os.dup2(sink, 2)
    # Benchmarks collect garbage before every run. Leave out what was there before,
    # which is all the imported modules and most of the work.
    gc.freeze()
    if benchmark._setup_cache is not None:
        benchmark.set_cache(benchmark.do_setup_cache())


def find_skipped(benchmark: Benchmark, which: Sequence[int], folder: str) -> list[int]:
    """Find the parameters that a benchmark skips, in a child process."""
    prepare(benchmark, folder)
    skipped = []
    for i in which:
        if benchmark.params:
            benchmark.set_param_idx(i)
        # The timed runs show what is wrong with a benchmark that fails.
        with contextlib.suppress(Exception):
            if benchmark.do_setup():
                skipped.append(i)
            else:
                benchmark.do_teardown()
    return skipped


def run_benchmark(
    benchmark: Benchmark,
    which: Sequence[int] | None,
    watch: Watch,
    folder: str,
) -> tuple[list[tuple[str, float]], Sequence[int]]:
    """
    Run one benchmark with some of its parameters, in a child process.

    Without ``which``, it runs enough of them to use every value of every parameter.
    """
    prepare(benchmark, folder)
    found = []
    names = full_names(benchmark)

    def run(i: int) -> bool:
        """Whether the benchmark accepts these parameters."""
        name = names[i]
        if benchmark.params:
            benchmark.set_param_idx(i)
        near = False
        watch.reset()
        try:
            if benchmark.do_setup():  # It skips these parameters
                return False
            # The objects can also come from the parameters or from setup_cache.
            near = watch.near or watch.uses_unseen(benchmark._build_params())
            watch.reset()
            began = perf_counter()
            benchmark.func(*benchmark._build_params())
            total = perf_counter() - began
            watch.finish()
            inside, seen = watch.inside, watch.calls or near or watch.near
            benchmark.do_teardown()
        except Exception:
            # The change may have broken it. The timed runs find that out, so put it
            # first if it got as far as the changed code.
            if watch.calls or near or watch.near:
                found.append((name, 1.0))
            return True
        # A changed operator cannot be seen, so a benchmark that uses its module
        # counts as related, but comes after the ones that surely are.
        if seen:
            found.append((name, min(inside / total, 1.0)))
        return True

    # Once for all of them, because switching it on and off takes a while
    with watch.on():
        tried: Sequence[int]
        if which is None:
            tried = run_all_values(benchmark, run)
        else:
            tried = which
            for i in which:
                run(i)
    return found, tried


def send_result(
    function: Callable[..., object],
    args: tuple[object, ...],
    connection: Connection,
) -> None:
    connection.send(function(*args))
    connection.close()


def in_children[T](
    function: Callable[..., T], parts: Sequence[tuple[object, ...]], jobs: int
) -> list[T | None]:
    """Run each part in a child process. The result is None if it broke."""
    context = multiprocessing.get_context("fork")

    def one(part: tuple[object, ...]) -> T | None:
        receiver, sender = context.Pipe(duplex=False)
        with tempfile.TemporaryDirectory() as folder:
            process = context.Process(
                target=send_result,
                args=(function, (*part, folder), sender),
                daemon=True,
            )
            process.start()
            sender.close()
            try:
                return receiver.recv() if receiver.poll(TIMEOUT) else None
            except EOFError:
                return None
            finally:
                process.kill()
                process.join()

    with ThreadPoolExecutor(jobs) as pool:
        return list(pool.map(one, parts))


# What run_benchmark gets
type Part = tuple[Benchmark, Sequence[int] | None, Watch]


def watch_all(
    benchmarks: list[Benchmark], watch: Watch, jobs: int
) -> tuple[int, list[tuple[str, float]], list[str]]:
    """Run all parameters, but of the largest benchmarks only if some of them match."""

    def split(benchmark: Benchmark, which: Sequence[int]) -> list[Part]:
        starts = range(0, len(which), CHUNK)
        return [(benchmark, which[i : i + CHUNK], watch) for i in starts]

    first: list[Part] = []
    for benchmark in benchmarks:
        size = len(full_names(benchmark))
        if size > MANY:
            first.append((benchmark, None, watch))
        else:
            first += split(benchmark, range(size))
    results = in_children(run_benchmark, first, jobs)
    second: list[Part] = []
    for (benchmark, which, _), result in zip(first, results, strict=True):
        if which is None and result and result[0]:
            rest = set(range(len(full_names(benchmark)))) - set(result[1])
            second += split(benchmark, sorted(rest))
    results += in_children(run_benchmark, second, jobs)
    found = [item for result in results for item in (result[0] if result else ())]
    lost = {
        b.name
        for (b, *_), result in zip(first + second, results, strict=True)
        if result is None
    }
    return sum(len(full_names(b)) for b in benchmarks), found, sorted(lost)


def choose(found: list[tuple[str, float]], limit: int) -> list[str]:
    """
    Take the benchmarks with the largest share of their time in changed code.

    One set of parameters is taken from every benchmark before a second one is
    taken from any, so that a benchmark with many parameters cannot fill the run.
    """
    groups = defaultdict(list)
    for name, share in sorted(found, key=lambda item: (-item[1], item[0])):
        groups[name.split("(")[0]].append((name, share))
    order = sorted(
        (turn, -share, name)
        for group in groups.values()
        for turn, (name, share) in enumerate(group)
    )
    return [name for _, _, name in order[:limit]]


def choose_matching(
    benchmarks: list[Benchmark], pattern: str, limit: int, jobs: int
) -> tuple[int, list[str]]:
    """Count the timings that match, and take some that the benchmarks do not skip."""
    places = {
        name: (benchmark, i)
        for benchmark in benchmarks
        for i, name in enumerate(full_names(benchmark))
        if re.search(pattern, name) or pattern in name
    }
    names = choose([(name, 0.0) for name in places], len(places))
    chosen: list[str] = []
    for start in range(0, len(names), limit):
        some = names[start : start + limit]
        parts: dict[str, tuple[Benchmark, list[int]]] = {}
        for name in some:
            benchmark, i = places[name]
            parts.setdefault(benchmark.name, (benchmark, []))[1].append(i)
        results = in_children(find_skipped, list(parts.values()), jobs)
        skipped = {
            (name, i)
            for name, result in zip(parts, results, strict=True)
            for i in result or ()
        }
        chosen += [n for n in some if (places[n][0].name, places[n][1]) not in skipped]
        if len(chosen) >= limit:
            break
    return len(names), chosen[:limit]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", required=True, help="clone with the benchmarks")
    which = parser.add_mutually_exclusive_group(required=True)
    which.add_argument("--changed", help="the file that changed_code.py wrote")
    which.add_argument("--pattern", help="take the benchmarks that match this instead")
    parser.add_argument("--limit", type=int, default=200)
    parser.add_argument("--jobs", type=int, default=os.cpu_count())
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    root = str(Path(args.repo).resolve() / "asv_bench" / "benchmarks")
    sys.path.insert(0, os.path.dirname(root))
    report: dict[str, object] = {"watched": 0, "related": 0, "lost": [], "chosen": []}
    report["changed"] = {}
    changed: ChangedCode | None = None
    if args.changed:
        changed = json.loads(Path(args.changed).read_text())
    if args.pattern:
        benchmarks = find_benchmarks(root)
        related, chosen = choose_matching(
            benchmarks, args.pattern, args.limit, args.jobs
        )
        watched = sum(len(full_names(b)) for b in benchmarks)
        report.update(watched=watched, related=related, chosen=chosen)
        report.update(lost=failed_modules(root))
    elif changed and any(changed.values()):
        benchmarks = find_benchmarks(root)
        watch = Watch(changed, root)
        total, found, lost = watch_all(benchmarks, watch, args.jobs)
        lost += failed_modules(root)
        report.update(watched=total, related=len(found), lost=lost, changed=changed)
        report.update(chosen=choose(found, args.limit), shares=dict(found))
    Path(args.out).write_text(json.dumps(report, indent=1))
    print(f"{report['related']} of {report['watched']} timings are related")


if __name__ == "__main__":
    main()
