"""
Time the chosen benchmarks on both versions of pandas, taking turns.

A machine gets faster and slower over time, by several percent within minutes. So the
versions take turns after every few benchmarks, and each benchmark runs again later.
Otherwise such a change is mistaken for a difference between the versions.

This runs pull request code, so it belongs on the benchmark machine.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import itertools
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
from time import monotonic

# Each version goes first equally often.
ROUNDS = (("base", "head"), ("head", "base")) * 2
GROUP = 10  # Benchmarks to run before the other version takes its turn

# Print the benchmark files that this version of pandas cannot import.
FIND_BROKEN = """
import importlib, pathlib, sys
sys.path.insert(0, ".")
for path in sorted(pathlib.Path("benchmarks").rglob("*.py")):
    if path.name != "__init__.py":
        try:
            importlib.import_module(".".join(path.with_suffix("").parts))
        except Exception:
            print("BROKEN", path)
"""


def copy_benchmarks(python: str, bench_dir: Path, side: str) -> Path:
    """
    Copy the benchmarks, without the files that this version cannot import.

    The files come from the pull request, so they may import something that the old
    version does not have. One such file would stop asv from running any of them.
    """
    copy = bench_dir.with_name(f"{bench_dir.name}_{side}")
    shutil.rmtree(copy, ignore_errors=True)
    shutil.copytree(bench_dir, copy)
    output = subprocess.run(
        [python, "-P", "-c", FIND_BROKEN],
        cwd=copy,
        check=False,
        stdout=subprocess.PIPE,
        text=True,
    ).stdout
    for line in output.splitlines():
        if line.startswith("BROKEN "):
            print(f"{side}: {line}")
            (copy / line.removeprefix("BROKEN ")).unlink()
    return copy


def run_once(
    python: str, commit: str, bench_dir: Path, names: list[str], seconds: float
) -> dict[str, float]:
    """Run asv once and return the result of every benchmark that worked."""
    results = bench_dir / "results"
    shutil.rmtree(results, ignore_errors=True)
    asv = [python, "-m", "asv"]
    environment = {
        **os.environ,
        "PATH": f"{Path(python).parent}{os.pathsep}{os.environ['PATH']}",
        "PYTHONSAFEPATH": "1",
        # asv suggests this for steady timings. OMP_NUM_THREADS would also limit
        # PyArrow and numexpr, which users run with several threads.
        "OPENBLAS_NUM_THREADS": "1",
    }
    subprocess.run(
        [*asv, "machine", "--yes", "--machine=here"],
        check=True,
        cwd=bench_dir,
        env=environment,
    )
    command = [
        *asv,
        "run",
        "--machine=here",
        "--python=same",
        "--launch-method=forkserver",
        f"--set-commit-hash={commit}",
    ]
    command += [f"--bench=^{re.escape(name)}$" for name in names]
    # asv exits with an error when any benchmark fails, so the file decides.
    subprocess.run(
        command, timeout=seconds, check=False, cwd=bench_dir, env=environment
    )
    path = next((results / "here").glob(f"{commit[:8]}-*.json"), None)
    if path is None:
        print("asv wrote no results")
        return {}
    data = json.loads(path.read_text())
    values = {}
    for name, row in data["results"].items():
        row = dict(zip(data["result_columns"], row, strict=False))
        for params, value in zip(
            itertools.product(*row["params"]), row["result"] or [], strict=False
        ):
            full = f"{name}({', '.join(params)})" if params else name
            if isinstance(value, (int, float)) and math.isfinite(value):
                values[full] = value
    return values


def units(bench_dir: Path) -> dict[str, str]:
    path = bench_dir / "results" / "benchmarks.json"
    data = json.loads(path.read_text()) if path.exists() else {}
    return {k: v.get("unit", "") for k, v in data.items() if isinstance(v, dict)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--related", required=True)
    parser.add_argument("--bench-dir", required=True)
    parser.add_argument("--base", required=True)
    parser.add_argument("--head", required=True)
    parser.add_argument("--base-python", required=True)
    parser.add_argument("--head-python", required=True)
    parser.add_argument("--minutes", type=float, default=120)
    parser.add_argument("--machine", default="")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    related = json.loads(Path(args.related).read_text())
    names = related["chosen"]
    bench_dir = Path(args.bench_dir).resolve()
    # Not resolve(): that would follow the link out of the environment.
    pythons = {
        "base": os.path.abspath(args.base_python),
        "head": os.path.abspath(args.head_python),
    }
    dirs = {}
    if names:
        dirs = {s: copy_benchmarks(p, bench_dir, s) for s, p in pythons.items()}
    commits = {"base": args.base, "head": args.head}
    values: dict[str, dict[str, list[float]]] = {
        "base": defaultdict(list),
        "head": defaultdict(list),
    }
    unit: dict[str, str] = {}
    rounds = 0
    out_of_time = False
    deadline = monotonic() + args.minutes * 60
    # Neighbors by name often share the data that they prepare.
    ordered = sorted(names)
    groups = [ordered[i : i + GROUP] for i in range(0, len(ordered), GROUP)]
    try:
        for order in ROUNDS if names else ():
            for group in groups:
                found = {}
                for side in order:
                    left = max(deadline - monotonic(), 1)
                    found[side] = run_once(
                        pythons[side], commits[side], dirs[side], group, left
                    )
                    unit |= units(dirs[side])
                for side, results in found.items():
                    for name, value in results.items():
                        values[side][name].append(value)
            rounds += 1
    except subprocess.TimeoutExpired:
        print("Out of time")
        out_of_time = True

    result = {
        "base": args.base,
        "head": args.head,
        "machine": args.machine,
        "rounds": rounds,
        "out_of_time": out_of_time,
        "watched": related["watched"],
        "related": related["related"],
        "chosen": len(names),
        "lost": related["lost"],
        # Why these benchmarks were chosen
        "changed": related["changed"],
        "shares": related.get("shares", {}),
        "timings": [
            {
                "name": name,
                "unit": unit.get(name.split("(")[0], ""),
                "base": values["base"].get(name, []),
                "head": values["head"].get(name, []),
            }
            for name in names
        ],
    }
    Path(args.out).write_text(json.dumps(result))


if __name__ == "__main__":
    main()
