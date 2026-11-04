"""
Start the whatsnew notes for a new patch release (e.g. 3.1.2). This automates:

- creates ``doc/source/whatsnew/vX.Y.Z.rst`` from a template,
- adds it to the toctree in ``doc/source/whatsnew/index.rst``,
- removes the ``|HEAD`` from the contributors directive of the previous
  patch release notes (vX.Y.(Z-1)).

Usage::

    python scripts/start_whatsnew_patch.py 3.1.2
"""

from __future__ import annotations

import argparse
import datetime
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
WHATSNEW_DIR = ROOT / "doc" / "source" / "whatsnew"

TEMPLATE = """\
.. _whatsnew_{ref}:

{title}
{underline}

These are the changes in pandas {version}. See :ref:`release` for a full changelog
including other versions of pandas.

{{{{ header }}}}

.. ---------------------------------------------------------------------------
.. _whatsnew_{ref}.regressions:

Fixed regressions
~~~~~~~~~~~~~~~~~


.. ---------------------------------------------------------------------------
.. _whatsnew_{ref}.bugs:

Bug fixes
~~~~~~~~~


.. ---------------------------------------------------------------------------
.. _whatsnew_{ref}.contributors:

Contributors
~~~~~~~~~~~~

.. contributors:: v{prev}..v{version}|HEAD
"""


def parse_version(version: str) -> tuple[int, int, int]:
    m = re.fullmatch(r"v?(\d+)\.(\d+)\.(\d+)", version)
    if m is None:
        raise SystemExit(f"Invalid version {version!r}, expected X.Y.Z")
    major, minor, patch = map(int, m.groups())
    if patch == 0:
        raise SystemExit(
            "This script only supports patch releases (X.Y.Z with Z >= 1)."
        )
    return major, minor, patch


def render_whatsnew(version: str, prev: str, date: str) -> str:
    title = f"What's new in {version} ({date})"
    return TEMPLATE.format(
        ref=version.replace(".", ""),
        title=title,
        underline="-" * len(title),
        version=version,
        prev=prev,
    )


def update_index(index_text: str, version: str, prev: str) -> str:
    """Insert ``v{version}`` directly above ``v{prev}`` in the toctree."""
    pattern = re.compile(rf"^(?P<indent>[ \t]+)v{re.escape(prev)}[ \t]*$", re.M)
    m = pattern.search(index_text)
    if m is None:
        raise SystemExit(f"Could not find 'v{prev}' in the whatsnew index.rst toctree")
    new_line = f"{m.group('indent')}v{version}\n"
    return index_text[: m.start()] + new_line + index_text[m.start() :]


def remove_head(prev_text: str, prev: str) -> str:
    """Remove ``|HEAD`` from the contributors directive of the previous notes."""
    pattern = re.compile(
        rf"^(\.\. contributors:: \S+\.\.v{re.escape(prev)})\|HEAD[ \t]*$", re.M
    )
    new_text, n = pattern.subn(r"\1", prev_text)
    if n == 0:
        print(
            f"Note: no '|HEAD' found in contributors directive of v{prev}.rst, "
            "leaving it unchanged."
        )
    return new_text


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("version", help="New patch version, e.g. 3.1.2")
    args = parser.parse_args(argv)

    major, minor, patch = parse_version(args.version)
    version = f"{major}.{minor}.{patch}"
    prev = f"{major}.{minor}.{patch - 1}"
    # expected release is roughly three weeks out
    release = datetime.date.today() + datetime.timedelta(weeks=3)
    date = release.strftime("%B XX, %Y")

    new_file = WHATSNEW_DIR / f"v{version}.rst"
    prev_file = WHATSNEW_DIR / f"v{prev}.rst"
    index_file = WHATSNEW_DIR / "index.rst"

    if new_file.exists():
        raise SystemExit(f"{new_file.relative_to(ROOT)} already exists")
    if not prev_file.exists():
        raise SystemExit(f"{prev_file.relative_to(ROOT)} does not exist")

    # compute all changes before writing anything
    index_text = update_index(index_file.read_text(encoding="utf-8"), version, prev)
    prev_text = remove_head(prev_file.read_text(encoding="utf-8"), prev)
    new_text = render_whatsnew(version, prev, date)

    new_file.write_text(new_text, encoding="utf-8")
    index_file.write_text(index_text, encoding="utf-8")
    prev_file.write_text(prev_text, encoding="utf-8")

    changed = [str(p.relative_to(ROOT)) for p in (new_file, index_file, prev_file)]
    for path in changed:
        print(f"Updated {path}")

    print("\nTo commit the changes, run:\n")
    print(f"    git switch -c doc-whatsnew-{version}")
    print(f"    git add {' '.join(changed)}")
    print(f'    git commit -m "DOC: start {version} whatsnew notes"')

    return 0


if __name__ == "__main__":
    sys.exit(main())
