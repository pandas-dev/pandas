"""
Put the results and the log of the benchmark machine into one file.

The machine can upload only one file. The log is included even if the run failed and
there are no results, so that the reason can be found.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

LOG_START = 50_000
LOG_END = 200_000


def shorten(log: str) -> str:
    """Leave out the middle of a long log."""
    if len(log) <= LOG_START + LOG_END:
        return log
    return f"{log[:LOG_START]}\n...\n{log[-LOG_END:]}"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    results = json.loads(args.results.read_text()) if args.results.exists() else {}
    results["log"] = shorten(args.log.read_text(errors="replace"))
    args.out.write_text(json.dumps(results))


if __name__ == "__main__":
    main()
