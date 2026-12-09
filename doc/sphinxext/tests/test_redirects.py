"""Tests for redirects between old and current API documentation."""

import csv
from pathlib import Path
import posixpath

import pytest

import pandas


def read_redirects() -> dict[str, str]:
    redirects_file = Path(__file__).parents[2] / "redirects.csv"
    with redirects_file.open(encoding="utf-8") as file:
        return {
            row[0]: posixpath.normpath(
                posixpath.join(posixpath.dirname(row[0]), row[1])
            )
            for row in csv.reader(file)
            if row and not row[0].strip().startswith("#")
        }


@pytest.mark.parametrize(
    ("old_name", "comparable_name"),
    [
        ("pandas.core.window.Rolling.mean", "pandas.core.window.Rolling.mean"),
        (
            "pandas.core.groupby.GroupBy.sum",
            "pandas.core.groupby.DataFrameGroupBy.sum",
        ),
        (
            "pandas.core.resample.Resampler.aggregate",
            "pandas.core.resample.Resampler.aggregate",
        ),
        ("pandas.tseries.resample.Resampler.agg", "pandas.core.resample.Resampler.agg"),
    ],
)
def test_legacy_api_redirects_preserve_object(
    old_name: str, comparable_name: str
) -> None:
    redirects = read_redirects()

    target = f"generated/{old_name}"
    visited = set()
    while target in redirects:
        assert target not in visited
        visited.add(target)
        target = redirects[target]
    assert target.startswith("reference/api/pandas.api.typing.")
    current_name = target.removeprefix("reference/api/")

    def resolve(name: str):
        obj = pandas
        for part in name.split(".")[1:]:
            obj = getattr(obj, part)
        return obj

    assert resolve(comparable_name) is resolve(current_name)


@pytest.mark.parametrize(
    ("source", "target"),
    [
        ("generated/pandas.tseries.resample.Resampler", "reference/resampling"),
        ("generated/pandas.tseries.resample.Resampler.ndim", "reference/resampling"),
        ("generated/pandas.tseries.resample.Resampler.ngroups", "reference/resampling"),
        ("computation", "user_guide/index"),
    ],
)
def test_legacy_redirects_use_existing_overviews(source: str, target: str) -> None:
    assert read_redirects()[source] == target
    assert (Path(__file__).parents[2] / "source" / f"{target}.rst").is_file()
