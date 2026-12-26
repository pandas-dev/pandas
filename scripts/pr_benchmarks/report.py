"""
Turn the results of a benchmark run into a pull request comment.

The results come from a machine that ran pull request code, so nothing in them
is trusted: names are cleaned, and anything that is not a number is dropped.
"""

from __future__ import annotations

import argparse
from dataclasses import (
    dataclass,
    field,
)
import json
from pathlib import Path
import re
from statistics import median
from typing import NamedTuple

MAX_BYTES = 20_000_000
MAX_ROWS = 30
MAX_NAMES = 10
FACTOR = 1.1
SMALL_FACTOR = 1.05
MIN_RUNS = 3  # With fewer, noise often looks like a change
SCALES = {
    "seconds": ((1, "s"), (1e-3, "ms"), (1e-6, "μs"), (1e-9, "ns")),
    "bytes": ((2**30, "GiB"), (2**20, "MiB"), (2**10, "KiB"), (1, "B")),
}


class Row(NamedTuple):
    ratio: float
    name: str
    before: float
    after: float
    unit: object


class Failure(NamedTuple):
    name: str
    worked_before: bool
    worked_after: bool


@dataclass
class Groups:
    slower: list[Row] = field(default_factory=list)
    faster: list[Row] = field(default_factory=list)
    small: list[Row] = field(default_factory=list)
    same: list[Row] = field(default_factory=list)
    failed: list[Failure] = field(default_factory=list)
    unsure: list[str] = field(default_factory=list)


def numbers(value: object) -> list[float]:
    if not isinstance(value, list):
        return []
    return [
        float(v)
        for v in value[:10]
        if isinstance(v, (int, float)) and not isinstance(v, bool) and 0 < v < 1e30
    ]


def count(value: object) -> int:
    return value if isinstance(value, int) and 0 <= value < 10**6 else 0


def clean(name: object) -> str:
    """Text that is safe inside a code span in a table."""
    text = re.sub(r"[^\w .,:;'\"()\[\]{}<>=+*/%-]", "?", str(name)[:300])
    return text if len(text) <= 140 else f"{text[:137]}..."


def show(value: float, unit: object) -> str:
    for size, label in SCALES.get(unit, ()) if isinstance(unit, str) else ():
        if value >= size:
            value /= size
            return f"{value:.0f} {label}" if value >= 999.5 else f"{value:.3g} {label}"
    return f"{value:.3g}"


def compare(timings: object) -> Groups:
    """
    Sort the timings into slower, faster, small, same, failed and unsure.

    A difference counts only if the middle values are 10% apart and every run of
    one version was slower than every run of the other. In a test of one build
    against itself, that removed all the false alarms. A difference of 5 to 10% that
    is as clear is small: it may be real, but noise can look like that too.
    """
    groups = Groups()
    for timing in timings if isinstance(timings, list) else ():
        if not isinstance(timing, dict):
            continue
        base, head = numbers(timing.get("base")), numbers(timing.get("head"))
        name = clean(timing.get("name"))
        if not base or not head:
            # A benchmark that is new or that the old version cannot run.
            groups.failed.append(Failure(name, bool(base), bool(head)))
            continue
        if min(len(base), len(head)) < MIN_RUNS:
            groups.unsure.append(name)
            continue
        ratio = median(head) / median(base)
        row = Row(ratio, name, median(base), median(head), timing.get("unit"))
        if ratio > FACTOR and min(head) > max(base):
            groups.slower.append(row)
        elif ratio < 1 / FACTOR and max(head) < min(base):
            groups.faster.append(row)
        elif (ratio > SMALL_FACTOR and min(head) > max(base)) or (
            ratio < 1 / SMALL_FACTOR and max(head) < min(base)
        ):
            groups.small.append(row)
        else:
            groups.same.append(row)
    groups.slower.sort(key=lambda row: -row.ratio)
    groups.faster.sort(key=lambda row: row.ratio)
    groups.small.sort(key=lambda row: -row.ratio)
    return groups


def table(title: str, rows: list[Row]) -> list[str]:
    if not rows:
        return []
    lines = [f"### {title}", "", "| Before | After | Ratio | Benchmark |"]
    lines.append("| ---: | ---: | ---: | --- |")
    for ratio, name, before, after, unit in rows[:MAX_ROWS]:
        lines.append(
            f"| {show(before, unit)} | {show(after, unit)} | {ratio:.2f} | `{name}` |"
        )
    if len(rows) > MAX_ROWS:
        lines.append(f"\n{len(rows) - MAX_ROWS} more are in the full results.")
    return [*lines, ""]


def split_memory(rows: list[Row]) -> tuple[list[Row], list[Row]]:
    """The rows about time, and those about memory."""
    memory = [row for row in rows if row.unit == "bytes"]
    return [row for row in rows if row.unit != "bytes"], memory


def write_comment(
    results: dict[str, object], base: str, head: str, url: str, pattern: str
) -> str:
    groups = compare(results.get("timings"))
    small = len(groups.small)
    differ = len(groups.slower) + len(groups.faster)
    compared = differ + small + len(groups.same)
    total = compared + len(groups.failed) + len(groups.unsure)
    link = f"[Full results and log]({url})"
    commits = f"`{head[:9]}` against `{base[:9]}`"
    rounds = count(results.get("rounds"))
    late = ""
    if results.get("out_of_time") is True:
        late = "It ran out of time. `/benchmark <pattern>` can run fewer benchmarks."
    if "timings" not in results or (total and not rounds):
        text = f"The benchmark run for {commits} did not finish. {late} {link}\n"
        return text.replace("  ", " ")
    related = count(results.get("related"))
    lost = results.get("lost")
    lost = [clean(name) for name in lost] if isinstance(lost, list) else []
    missing = []
    if lost:
        shown = ", ".join(f"`{name}`" for name in lost[:MAX_NAMES])
        more = f" and {len(lost) - MAX_NAMES} more" if len(lost) > MAX_NAMES else ""
        missing = [f"Could not be checked: {shown}{more}.", ""]
    changed = results.get("changed")
    stopped = changed.get("stopped") if isinstance(changed, dict) else None
    if isinstance(stopped, list) and stopped:
        shown = ", ".join(f"`{clean(name)}`" for name in stopped[:MAX_NAMES])
        more = ", ..." if len(stopped) > MAX_NAMES else ""
        missing += [
            f"Cython code also calls {shown}{more}. Benchmarks that only reach it that "
            "way are not included. To run them, name them: `/benchmark <pattern>`.",
            "",
        ]
    if not total:
        if lost:
            lines = [f"**Found no benchmarks to run**, but the search for {commits}"]
            lines += [f"was incomplete. {link}", "", *missing]
            return "\n".join(lines)
        if pattern:
            lines = [f"No benchmarks match `{pattern}` in {commits}. {link}"]
        else:
            lines = [
                "Found no benchmarks that run the code that changed in "
                f"{commits}. {link}",
                "",
                "Some changes cannot be traced. If you know benchmarks that this could "
                "affect, name them: `/benchmark <pattern>`.",
            ]
        lines += ["", *missing]
        return "\n".join(lines).rstrip() + "\n"

    slower, larger = split_memory(groups.slower)
    faster, smaller = split_memory(groups.faster)
    parts = []
    if slower or faster:
        parts.append(f"{len(slower)} slower, {len(faster)} faster")
    if larger or smaller:
        parts.append(f"{len(larger)} with more memory, {len(smaller)} with less")
    if not compared:
        summary = "**Nothing could be compared**"
    elif differ:
        if small:
            parts.append(f"{small} possibly changed a little")
        summary = f"**{', '.join(parts)}**, {len(groups.same)} same"
    elif small:
        summary = f"**No clear change**, but {small} possibly changed a little,"
    else:
        summary = "**No change**"
    chosen = f"{compared or total} timings"
    runs = "run the changed code"
    if isinstance(changed, dict) and changed.get("unseen"):
        # A changed operator or property: only its module is known to be used.
        runs = "may run the changed code"
    if related > total:
        chosen += f" out of {related} that "
        chosen += "match" if pattern else runs
    elif not pattern:
        chosen += f" that {runs}"
    lines = [f"{summary} in {chosen}: {commits}.", ""]
    lines += table("Slower", slower)
    lines += table("Faster", faster)
    lines += table("More memory", larger)
    lines += table("Less memory", smaller)
    if small:
        lines += table("Possible small changes", groups.small)
        lines += [
            "These differ by 5 to 10%. Noise can look like that too, so run them again "
            "before you rely on them.",
            "",
        ]
    if groups.failed or groups.unsure:
        only_head = sum(f.worked_after and not f.worked_before for f in groups.failed)
        only_base = sum(f.worked_before and not f.worked_after for f in groups.failed)
        neither = len(groups.failed) - only_head - only_base
        parts = [
            f"{n} {text}"
            for n, text in (
                (only_base, "worked only before the change"),
                (only_head, "worked only after the change"),
                (neither, "did not work in either version"),
                (len(groups.unsure), "ran too few times"),
            )
            if n
        ]
        lines += [f"Not compared: {', '.join(parts)}.", ""]
        broken = [
            f.name for f in groups.failed if f.worked_before and not f.worked_after
        ]
        if broken:
            lines += ["### Failed after the change", ""]
            lines += [f"- `{name}`" for name in broken[:MAX_ROWS]]
            if len(broken) > MAX_ROWS:
                lines.append(f"- {len(broken) - MAX_ROWS} more")
            lines.append("")
    shares = results.get("shares")
    if isinstance(shares, dict) and isinstance(changed, dict) and not differ + small:
        most = max((v for x in shares.values() for v in numbers([x])), default=0)
        # The share is not known if Python can run the changed code without a call.
        if 0 < most < FACTOR - 1 and not changed.get("unseen"):
            lines += [
                f"These spend at most {most:.1%} of their time in the changed code, so "
                "a change in its speed would not show.",
                "",
            ]
    lines += [late, ""] if late else []
    lines += missing
    machine = clean(results.get("machine") or "unknown machine")
    lines.append(
        f"<sub>Both versions took turns on one `{machine}`, {rounds} runs each. "
        f"Changes under 5%, or within the noise, count as the same. {link}</sub>"
    )
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results")
    parser.add_argument("--base", required=True)
    parser.add_argument("--head", required=True)
    parser.add_argument("--url", required=True)
    parser.add_argument("--pattern", default="")
    args = parser.parse_args()

    path = Path(args.results)
    results = {}
    if path.exists() and path.stat().st_size <= MAX_BYTES:
        try:
            results = json.loads(path.read_text())
        except (ValueError, RecursionError):
            pass
    if not isinstance(results, dict):
        results = {}
    print(write_comment(results, args.base, args.head, args.url, args.pattern))


if __name__ == "__main__":
    main()
