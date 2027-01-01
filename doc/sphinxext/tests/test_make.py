import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
import make


def test_old_commands_are_rejected() -> None:
    with pytest.raises(SystemExit, match="pixi run docs-html"):
        make.main(["clean"])
