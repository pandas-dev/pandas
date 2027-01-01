from itertools import product
import re

import numpy as np
import pytest

from pandas._libs import hashtable

import pandas as pd
import pandas._testing as tm


@pytest.fixture
def idx_dup():
    # compare tests/indexes/multi/conftest.py
    major_axis = pd.Index(["foo", "bar", "baz", "qux"])
    minor_axis = pd.Index(["one", "two"])

    major_codes = np.array([0, 0, 1, 0, 1, 1])
    minor_codes = np.array([0, 1, 0, 1, 0, 1])
    index_names = ["first", "second"]
    mi = pd.MultiIndex(
        levels=[major_axis, minor_axis],
        codes=[major_codes, minor_codes],
        names=index_names,
        verify_integrity=False,
    )
    return mi


@pytest.mark.parametrize("names", [None, ["first", "second"]])
def test_unique(names):
    mi = pd.MultiIndex.from_arrays([[1, 2, 1, 2], [1, 1, 1, 2]], names=names)

    res = mi.unique()
    exp = pd.MultiIndex.from_arrays([[1, 2, 2], [1, 1, 2]], names=mi.names)
    tm.assert_index_equal(res, exp)

    mi = pd.MultiIndex.from_arrays([list("aaaa"), list("abab")], names=names)
    res = mi.unique()
    exp = pd.MultiIndex.from_arrays([list("aa"), list("ab")], names=mi.names)
    tm.assert_index_equal(res, exp)

    mi = pd.MultiIndex.from_arrays([list("aaaa"), list("aaaa")], names=names)
    res = mi.unique()
    exp = pd.MultiIndex.from_arrays([["a"], ["a"]], names=mi.names)
    tm.assert_index_equal(res, exp)

    # GH #20568 - empty MI
    mi = pd.MultiIndex.from_arrays([[], []], names=names)
    res = mi.unique()
    tm.assert_index_equal(mi, res)


def test_unique_datetimelike():
    idx1 = pd.DatetimeIndex(
        ["2015-01-01", "2015-01-01", "2015-01-01", "2015-01-01", "NaT", "NaT"]
    )
    idx2 = pd.DatetimeIndex(
        ["2015-01-01", "2015-01-01", "2015-01-02", "2015-01-02", "NaT", "2015-01-01"],
        tz="Asia/Tokyo",
    )
    result = pd.MultiIndex.from_arrays([idx1, idx2]).unique()

    eidx1 = pd.DatetimeIndex(["2015-01-01", "2015-01-01", "NaT", "NaT"])
    eidx2 = pd.DatetimeIndex(
        ["2015-01-01", "2015-01-02", "NaT", "2015-01-01"], tz="Asia/Tokyo"
    )
    exp = pd.MultiIndex.from_arrays([eidx1, eidx2])
    tm.assert_index_equal(result, exp)


@pytest.mark.parametrize("level", [0, "first", 1, "second"])
def test_unique_level(idx, level):
    # GH #17896 - with level= argument
    result = idx.unique(level=level)
    expected = idx.get_level_values(level).unique()
    tm.assert_index_equal(result, expected)

    # With already unique level
    mi = pd.MultiIndex.from_arrays(
        [[1, 3, 2, 4], [1, 3, 2, 5]], names=["first", "second"]
    )
    result = mi.unique(level=level)
    expected = mi.get_level_values(level)
    tm.assert_index_equal(result, expected)

    # With empty MI
    mi = pd.MultiIndex.from_arrays([[], []], names=["first", "second"])
    result = mi.unique(level=level)
    expected = mi.get_level_values(level)
    tm.assert_index_equal(result, expected)


def test_duplicate_multiindex_codes():
    # GH 17464
    # Make sure that a MultiIndex with duplicate levels throws a ValueError
    msg = r"Level values must be unique. Duplicate values on level 0: \[[A', ]+\]"
    with pytest.raises(ValueError, match=msg):
        mi = pd.MultiIndex([["A"] * 10, range(10)], [[0] * 10, range(10)])

    # And that using set_levels with duplicate levels fails
    mi = pd.MultiIndex.from_arrays([["A", "A", "B", "B", "B"], [1, 2, 1, 2, 3]])
    msg = r"Level values must be unique. Duplicate values on level 0: \[[AB', ]+\]"
    with pytest.raises(ValueError, match=msg):
        mi.set_levels([["A", "B", "A", "A", "B"], [2, 1, 3, -2, 5]])


@pytest.mark.parametrize("level", [1, [1], "y"])
def test_set_levels_duplicates_on_selected_level_raises(level):
    # GH#16214 - with level=, only the replaced level is checked for duplicates
    mi = pd.MultiIndex.from_tuples(
        [("a", "a1"), ("b", ""), ("c", "c1")], names=["x", "y"]
    )
    new_level = ["", "", "c1"]
    if isinstance(level, list):
        new_level = [new_level]
    msg = re.escape(
        "Level values must be unique. Duplicate values on level 1: ['', '']"
    )
    with pytest.raises(ValueError, match=msg):
        mi.set_levels(new_level, level=level)


def test_duplicate_level_message_reports_only_duplicates():
    # GH 19432 - the message names the colliding values instead of dumping the
    # whole level, and shows both members so 1 vs 1.0 reads as a collision
    levels = [pd.Index([1, 1.0], dtype=object), range(3)]
    msg = re.escape(
        "Level values must be unique. Duplicate values on level 0: [1, 1.0]"
    )
    with pytest.raises(ValueError, match=msg):
        pd.MultiIndex(levels=levels, codes=[[0, 1], [1, 1]])


def test_duplicate_level_message_truncates_long_levels():
    # GH 19432 - a large level must not produce a megabyte-long message
    level = list(range(200)) + [0] * 20
    with pytest.raises(ValueError, match="Level values must be unique") as err:
        pd.MultiIndex(levels=[level, range(3)], codes=[[0, 1], [1, 1]])
    msg = str(err.value)
    assert len(msg) < 200
    assert "... (21 total)" in msg


@pytest.mark.parametrize("names", [["a", "b", "a"], [1, 1, 2], [1, "a", 1]])
def test_duplicate_level_names(names):
    # GH18872, GH19029
    mi = pd.MultiIndex.from_product([[0, 1]] * 3, names=names)
    assert mi.names == names

    # With .rename()
    mi = pd.MultiIndex.from_product([[0, 1]] * 3)
    mi = mi.rename(names)
    assert mi.names == names

    # With .rename(., level=)
    mi.rename(names[1], level=1, inplace=True)
    mi = mi.rename([names[0], names[2]], level=[0, 2])
    assert mi.names == names


def test_duplicate_meta_data():
    # GH 10115
    mi = pd.MultiIndex(
        levels=[[0, 1], [0, 1, 2]], codes=[[0, 0, 0, 0, 1, 1, 1], [0, 1, 2, 0, 0, 1, 2]]
    )

    for idx in [
        mi,
        mi.set_names([None, None]),
        mi.set_names([None, "Num"]),
        mi.set_names(["Upper", "Num"]),
    ]:
        assert idx.has_duplicates
        assert idx.drop_duplicates().names == idx.names


@pytest.mark.parametrize("keep", ["invalid", 0, None, pd.NA])
def test_drop_duplicates_invalid_keep(keep):
    mi = pd.MultiIndex.from_product([["a", "b"], [1, 2]])
    msg = re.escape('keep must be either "first", "last" or False')

    with pytest.raises(ValueError, match=msg):
        mi.drop_duplicates(keep=keep)


@pytest.mark.parametrize("keep", ["invalid", 0, None, pd.NA])
def test_duplicated_invalid_keep(keep):
    mi = pd.MultiIndex.from_product([["a", "b"], [1, 2]])
    msg = re.escape('keep must be either "first", "last" or False')

    with pytest.raises(ValueError, match=msg):
        mi.duplicated(keep=keep)


def test_has_duplicates(idx, idx_dup):
    # see fixtures
    assert idx.is_unique is True
    assert idx.has_duplicates is False
    assert idx_dup.is_unique is False
    assert idx_dup.has_duplicates is True

    mi = pd.MultiIndex(
        levels=[[0, 1], [0, 1, 2]], codes=[[0, 0, 0, 0, 1, 1, 1], [0, 1, 2, 0, 0, 1, 2]]
    )
    assert mi.is_unique is False
    assert mi.has_duplicates is True

    # single instance of NaN
    mi_nan = pd.MultiIndex(
        levels=[["a", "b"], [0, 1]], codes=[[-1, 0, 0, 1, 1], [-1, 0, 1, 0, 1]]
    )
    assert mi_nan.is_unique is True
    assert mi_nan.has_duplicates is False

    # multiple instances of NaN
    mi_nan_dup = pd.MultiIndex(
        levels=[["a", "b"], [0, 1]], codes=[[-1, -1, 0, 0, 1, 1], [-1, -1, 0, 1, 0, 1]]
    )
    assert mi_nan_dup.is_unique is False
    assert mi_nan_dup.has_duplicates is True


def test_has_duplicates_from_tuples():
    # GH 9075
    t = [
        ("x", "out", "z", 5, "y", "in", "z", 169),
        ("x", "out", "z", 7, "y", "in", "z", 119),
        ("x", "out", "z", 9, "y", "in", "z", 135),
        ("x", "out", "z", 13, "y", "in", "z", 145),
        ("x", "out", "z", 14, "y", "in", "z", 158),
        ("x", "out", "z", 16, "y", "in", "z", 122),
        ("x", "out", "z", 17, "y", "in", "z", 160),
        ("x", "out", "z", 18, "y", "in", "z", 180),
        ("x", "out", "z", 20, "y", "in", "z", 143),
        ("x", "out", "z", 21, "y", "in", "z", 128),
        ("x", "out", "z", 22, "y", "in", "z", 129),
        ("x", "out", "z", 25, "y", "in", "z", 111),
        ("x", "out", "z", 28, "y", "in", "z", 114),
        ("x", "out", "z", 29, "y", "in", "z", 121),
        ("x", "out", "z", 31, "y", "in", "z", 126),
        ("x", "out", "z", 32, "y", "in", "z", 155),
        ("x", "out", "z", 33, "y", "in", "z", 123),
        ("x", "out", "z", 12, "y", "in", "z", 144),
    ]

    mi = pd.MultiIndex.from_tuples(t)
    assert not mi.has_duplicates


@pytest.mark.parametrize("nlevels", [4, 8])
@pytest.mark.parametrize("with_nulls", [True, False])
def test_has_duplicates_overflow(nlevels, with_nulls):
    # handle int64 overflow if possible
    # no overflow with 4
    # overflow possible with 8
    codes = np.tile(np.arange(500), 2)
    level = np.arange(500)

    if with_nulls:  # inject some null values
        codes[500] = -1  # common nan value
        codes = [codes.copy() for i in range(nlevels)]
        for i in range(nlevels):
            codes[i][500 + i - nlevels // 2] = -1

        codes += [np.array([-1, 1]).repeat(500)]
    else:
        codes = [codes] * nlevels + [np.arange(2).repeat(500)]

    levels = [level] * nlevels + [[0, 1]]

    # no dups
    mi = pd.MultiIndex(levels=levels, codes=codes)
    assert not mi.has_duplicates

    # with a dup
    if with_nulls:

        def f(a):
            return np.insert(a, 1000, a[0])

        codes = list(map(f, codes))
        mi = pd.MultiIndex(levels=levels, codes=codes)
    else:
        values = mi.values.tolist()
        mi = pd.MultiIndex.from_tuples([*values, values[0]])

    assert mi.has_duplicates


@pytest.mark.parametrize(
    "keep, expected",
    [
        ("first", [False, False, False, True, True, False]),
        ("last", [False, True, True, False, False, False]),
        (False, [False, True, True, True, True, False]),
    ],
)
def test_duplicated(idx_dup, keep, expected):
    result = idx_dup.duplicated(keep=keep)
    expected = np.array(expected)
    tm.assert_numpy_array_equal(result, expected)


def test_duplicated_matches_hashtable(keep):
    # GH 9125
    n, k = 6, 10
    levels = [np.arange(n), [str(i) for i in range(n)], 1000 + np.arange(n)]
    rng = np.random.default_rng(2)
    codes = [rng.choice(n, k * n) for _ in levels]
    mi = pd.MultiIndex(levels=levels, codes=codes)

    result = mi.duplicated(keep=keep)
    expected = hashtable.duplicated(mi.values, keep=keep)
    tm.assert_numpy_array_equal(result, expected)


@pytest.mark.parametrize("val", [101, 102])
def test_duplicated_with_nan(val):
    # GH5873
    mi = pd.MultiIndex.from_arrays([[101, val], [3.5, np.nan]])
    assert not mi.has_duplicates

    tm.assert_numpy_array_equal(mi.duplicated(), np.zeros(2, dtype="bool"))


@pytest.mark.parametrize("n", range(1, 6))
@pytest.mark.parametrize("m", range(1, 5))
def test_duplicated_with_nan_multi_shape(n, m):
    # GH5873
    # all possible unique combinations, including nan
    codes = product(range(-1, n), range(-1, m))
    mi = pd.MultiIndex(
        levels=[list("abcde")[:n], list("WXYZ")[:m]],
        codes=np.random.default_rng(2).permutation(list(codes)).T,
    )
    assert len(mi) == (n + 1) * (m + 1)
    assert not mi.has_duplicates

    tm.assert_numpy_array_equal(mi.duplicated(), np.zeros(len(mi), dtype="bool"))


def test_duplicated_numpy_false_keep():
    mi = pd.MultiIndex.from_tuples([("a", 1), ("a", 1)])

    expected_duplicated = mi.duplicated(keep=False)
    result_duplicated = mi.duplicated(keep=np.False_)
    tm.assert_numpy_array_equal(result_duplicated, expected_duplicated)

    expected = mi.drop_duplicates(keep=False)
    result = mi.drop_duplicates(keep=np.False_)
    tm.assert_index_equal(result, expected)


def test_duplicated_drop_duplicates():
    # GH#4060
    idx = pd.MultiIndex.from_arrays(([1, 2, 3, 1, 2, 3], [1, 1, 1, 1, 2, 2]))

    expected = np.array([False, False, False, True, False, False], dtype=bool)
    duplicated = idx.duplicated()
    tm.assert_numpy_array_equal(duplicated, expected)
    assert duplicated.dtype == bool
    expected = pd.MultiIndex.from_arrays(([1, 2, 3, 2, 3], [1, 1, 1, 2, 2]))
    tm.assert_index_equal(idx.drop_duplicates(), expected)

    expected = np.array([True, False, False, False, False, False])
    duplicated = idx.duplicated(keep="last")
    tm.assert_numpy_array_equal(duplicated, expected)
    assert duplicated.dtype == bool
    expected = pd.MultiIndex.from_arrays(([2, 3, 1, 2, 3], [1, 1, 1, 2, 2]))
    tm.assert_index_equal(idx.drop_duplicates(keep="last"), expected)

    expected = np.array([True, False, False, True, False, False])
    duplicated = idx.duplicated(keep=False)
    tm.assert_numpy_array_equal(duplicated, expected)
    assert duplicated.dtype == bool
    expected = pd.MultiIndex.from_arrays(([2, 3, 2, 3], [1, 1, 2, 2]))
    tm.assert_index_equal(idx.drop_duplicates(keep=False), expected)


def test_duplicated_series_complex_numbers(complex_dtype):
    # GH 17927
    expected = pd.Series(
        [False, False, False, True, False, False, False, True, False, True],
        dtype=bool,
    )
    result = pd.Series(
        [
            np.nan + np.nan * 1j,
            0,
            1j,
            1j,
            1,
            1 + 1j,
            1 + 2j,
            1 + 1j,
            np.nan,
            np.nan + np.nan * 1j,
        ],
        dtype=complex_dtype,
    ).duplicated()
    tm.assert_series_equal(result, expected)


def test_midx_unique_ea_dtype():
    # GH#48335
    vals_a = pd.Series([1, 2, pd.NA, pd.NA], dtype="Int64")
    vals_b = np.array([1, 2, 3, 3])
    midx = pd.MultiIndex.from_arrays([vals_a, vals_b], names=["a", "b"])
    result = midx.unique()

    exp_vals_a = pd.Series([1, 2, pd.NA], dtype="Int64")
    exp_vals_b = np.array([1, 2, 3])
    expected = pd.MultiIndex.from_arrays([exp_vals_a, exp_vals_b], names=["a", "b"])
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize(
    "keep, expected",
    [
        ("first", [False, False, True]),
        ("last", [False, True, False]),
        (False, [False, True, True]),
    ],
)
def test_duplicated_mixed_na_codes(keep, expected):
    # GH#60642 groupby(dropna=False) codes NA by its level position, not -1
    mi = pd.MultiIndex.from_arrays([[1.0, np.nan], ["a", "a"]], names=["x", "y"])
    df = pd.DataFrame({"v": [1, 2]}, index=mi).reset_index()
    gb_mi = df.groupby(["x", "y"], dropna=False).sum().index
    idx = gb_mi.append(mi[1:])
    # check that both NA codings are present
    assert idx.codes[0].tolist() == [0, 1, -1]

    expected = np.array(expected)
    tm.assert_numpy_array_equal(idx.duplicated(keep=keep), expected)

    result = idx.drop_duplicates(keep=keep)
    tm.assert_index_equal(result, idx[~expected])
    assert result.is_unique


def test_unique_mixed_na_codes():
    # GH#60642
    idx = pd.MultiIndex(
        levels=[[1.0, np.nan], ["a"]],
        codes=[[0, 1, -1], [0, 0, 0]],
        verify_integrity=False,
    )
    result = idx.unique()
    tm.assert_index_equal(result, idx[:2])
    assert result.is_unique
