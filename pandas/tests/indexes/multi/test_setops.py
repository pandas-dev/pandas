from datetime import date

import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm
from pandas.api.types import (
    is_float_dtype,
    is_unsigned_integer_dtype,
)


@pytest.mark.parametrize("case", [0.5, "xxx"])
@pytest.mark.parametrize(
    "method", ["intersection", "union", "difference", "symmetric_difference"]
)
def test_set_ops_error_cases(idx, case, sort, method):
    # non-iterable input
    msg = "Input must be Index or array-like"
    with pytest.raises(TypeError, match=msg):
        getattr(idx, method)(case, sort=sort)


@pytest.mark.parametrize(
    "other",
    [
        [("foo", "one", "zzz")],
        [("foo",)],
        [["foo", "one", "zzz"]],
        np.array([["foo", "one", "zzz"]], dtype=object),
        np.array([["foo"]], dtype=object),
    ],
)
@pytest.mark.parametrize(
    "method", ["intersection", "union", "difference", "symmetric_difference"]
)
def test_set_ops_wrong_length_rows(idx, other, method):
    # GH#39699 wrong-length rows raise rather than being treated as flat labels
    msg = "other must be a MultiIndex or a list of tuples"
    with pytest.raises(TypeError, match=msg):
        getattr(idx, method)(other)


@pytest.mark.parametrize(
    "other",
    [
        ["ac"],
        [b"ac"],
        [memoryview(b"ac")],
        pd.Series(["ac"]),
        {"ac"},
        [1, 2],
        np.array([1, 2]),
    ],
)
def test_intersection_difference_non_tuple_entries(other):
    # GH#39699 non-tuple entries are labels matching no row, as with an Index
    #  operand; a str entry was split into its elements instead
    idx = pd.MultiIndex.from_arrays([["a", "b"], ["c", "d"]], names=["l1", "l2"])

    result = idx.intersection(other)
    tm.assert_index_equal(result, idx[:0].rename([None, None]))

    result = idx.difference(other)
    tm.assert_index_equal(result, idx.rename([None, None]))


def test_set_ops_tuple_and_non_tuple_entries():
    # GH#39699
    idx = pd.MultiIndex.from_arrays([["a", "b"], ["c", "d"]], names=["l1", "l2"])
    other = [("a", "c"), "bd"]

    result = idx.intersection(other)
    tm.assert_index_equal(result, pd.MultiIndex.from_tuples([("a", "c")]))

    result = idx.difference(other)
    tm.assert_index_equal(result, pd.MultiIndex.from_tuples([("b", "d")]))

    result = idx.union(other, sort=False)
    expected = pd.Index([("a", "c"), ("b", "d"), "bd"], tupleize_cols=False)
    tm.assert_index_equal(result, expected)

    result = idx.symmetric_difference(other, sort=False)
    expected = pd.Index([("b", "d"), "bd"], tupleize_cols=False)
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize("other", [["ac"], pd.Index(["ac"])])
def test_symmetric_difference_str_entry(other):
    # GH#39699 used to raise ValueError setting two names on a flat result
    idx = pd.MultiIndex.from_arrays([["a", "b"], ["c", "d"]], names=["l1", "l2"])

    result = idx.symmetric_difference(other, sort=False)
    expected = pd.Index([("a", "c"), ("b", "d"), "ac"], tupleize_cols=False)
    tm.assert_index_equal(result, expected)

    result = idx.symmetric_difference(other, result_name="z", sort=False)
    tm.assert_index_equal(result, expected.rename("z"))


def test_intersection_one_level_str_entry():
    # GH#39699 a single-character label used to match a one-level row
    idx = pd.MultiIndex.from_arrays([["a", "bb"]], names=["l1"])

    result = idx.intersection(["a"])
    tm.assert_index_equal(result, idx[:0].rename([None]))


@pytest.mark.parametrize("method", ["union", "symmetric_difference"])
def test_union_symmetric_difference_non_object_labels(method):
    # GH#39699 matches an Index operand
    idx = pd.MultiIndex.from_arrays([["a", "b"], ["c", "d"]], names=["l1", "l2"])

    msg = "Can only union MultiIndex with MultiIndex or Index of tuples"
    with pytest.raises(NotImplementedError, match=msg):
        getattr(idx, method)([1, 2])


@pytest.mark.parametrize("entry", [np.nan, None])
def test_union_null_entry(entry):
    # GH#39699 from_tuples expands a null entry to an all-null row, so the
    #  str/bytes-like guard must leave it alone
    idx = pd.MultiIndex.from_arrays([["a", "b"], ["c", "d"]], names=["l1", "l2"])

    result = idx.union([("a", "c"), entry], sort=False)
    expected = pd.MultiIndex.from_tuples(
        [("a", "c"), ("b", "d"), (np.nan, np.nan)], names=["l1", "l2"]
    )
    tm.assert_index_equal(result, expected)


def test_intersection_structured_rows():
    # GH#39699 a structured-array row is a valid from_tuples entry, so the
    #  str/bytes-like guard must leave it alone
    idx = pd.MultiIndex.from_arrays([["a", "b"], ["c", "d"]], names=["l1", "l2"])
    rows = list(np.array([("a", "c")], dtype=[("l1", "O"), ("l2", "O")]))

    result = idx.intersection(rows)
    expected = pd.MultiIndex.from_tuples([("a", "c")], names=["l1", "l2"])
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize("klass", [pd.MultiIndex, np.array, pd.Series, list])
def test_intersection_base(idx, sort, klass):
    first = idx[2::-1]  # first 3 elements reversed
    second = idx[:5]

    if klass is not pd.MultiIndex:
        second = klass(second.values)

    intersect = first.intersection(second, sort=sort)
    if sort is None:
        expected = first.sort_values()
    else:
        expected = first
    tm.assert_index_equal(intersect, expected)

    # GH#39699 non-tuple entries match no row
    result = first.intersection([1, 2, 3], sort=sort)
    assert len(result) == 0


@pytest.mark.arm_slow
@pytest.mark.parametrize("klass", [pd.MultiIndex, np.array, pd.Series, list])
def test_union_base(idx, sort, klass):
    first = idx[::-1]
    second = idx[:5]

    if klass is not pd.MultiIndex:
        second = klass(second.values)

    union = first.union(second, sort=sort)
    if sort is None:
        expected = first.sort_values()
    else:
        expected = first
    tm.assert_index_equal(union, expected)

    msg = "Can only union MultiIndex with MultiIndex or Index of tuples"
    with pytest.raises(NotImplementedError, match=msg):
        first.union([1, 2, 3], sort=sort)


def test_difference_base(idx, sort):
    second = idx[4:]
    answer = idx[:4]
    result = idx.difference(second, sort=sort)

    if sort is None:
        answer = answer.sort_values()

    assert result.equals(answer)
    tm.assert_index_equal(result, answer)

    # GH 10149
    cases = [klass(second.values) for klass in [np.array, pd.Series, list]]
    for case in cases:
        result = idx.difference(case, sort=sort)
        tm.assert_index_equal(result, answer)

    # GH#39699 non-tuple entries match no row
    result = idx.difference([1, 2, 3], sort=sort)
    assert result.equals(idx)


def test_symmetric_difference(idx, sort):
    first = idx[1:]
    second = idx[:-1]
    answer = idx[[-1, 0]]
    result = first.symmetric_difference(second, sort=sort)

    if sort is None:
        answer = answer.sort_values()

    tm.assert_index_equal(result, answer)

    # GH 10149
    cases = [klass(second.values) for klass in [np.array, pd.Series, list]]
    for case in cases:
        result = first.symmetric_difference(case, sort=sort)
        tm.assert_index_equal(result, answer)

    msg = "Can only union MultiIndex with MultiIndex or Index of tuples"
    with pytest.raises(NotImplementedError, match=msg):
        first.symmetric_difference([1, 2, 3], sort=sort)


def test_multiindex_symmetric_difference():
    # GH 13490
    idx = pd.MultiIndex.from_product([["a", "b"], ["A", "B"]], names=["a", "b"])
    result = idx.symmetric_difference(idx)
    assert result.names == idx.names

    idx2 = idx.copy().rename(["A", "B"])
    result = idx.symmetric_difference(idx2)
    assert result.names == [None, None]


def test_empty(idx):
    # GH 15270
    assert not idx.empty
    assert idx[:0].empty


def test_difference(idx, sort):
    first = idx
    result = first.difference(idx[-3:], sort=sort)
    vals = idx[:-3].values

    if sort is None:
        vals = sorted(vals)

    expected = pd.MultiIndex.from_tuples(vals, sortorder=0, names=idx.names)

    assert isinstance(result, pd.MultiIndex)
    assert result.equals(expected)
    assert result.names == idx.names
    tm.assert_index_equal(result, expected)

    # empty difference: reflexive
    result = idx.difference(idx, sort=sort)
    expected = idx[:0]
    assert result.equals(expected)
    assert result.names == idx.names

    # empty difference: superset
    result = idx[-3:].difference(idx, sort=sort)
    expected = idx[:0]
    assert result.equals(expected)
    assert result.names == idx.names

    # empty difference: degenerate
    result = idx[:0].difference(idx, sort=sort)
    expected = idx[:0]
    assert result.equals(expected)
    assert result.names == idx.names

    # names not the same
    chunklet = idx[-3:]
    chunklet.names = ["foo", "baz"]
    result = first.difference(chunklet, sort=sort)
    assert result.names == (None, None)

    # empty, but non-equal
    result = idx.difference(idx.sortlevel(1)[0], sort=sort)
    assert len(result) == 0

    # raise Exception called with non-MultiIndex
    result = first.difference(first.values, sort=sort)
    assert result.equals(first[:0])

    # name from empty array
    result = first.difference([], sort=sort)
    assert first.equals(result)
    assert first.names == result.names

    # name from non-empty array
    result = first.difference([("foo", "one")], sort=sort)
    expected = pd.MultiIndex.from_tuples(
        [("bar", "one"), ("baz", "two"), ("foo", "two"), ("qux", "one"), ("qux", "two")]
    )
    expected.names = first.names
    assert first.names == result.names

    # GH#39699 non-tuple entries match no row
    result = first.difference([1, 2, 3, 4, 5], sort=sort)
    assert result.equals(first)


def test_difference_sort_special():
    # GH-24959
    idx = pd.MultiIndex.from_product([[1, 0], ["a", "b"]])
    # sort=None, the default
    result = idx.difference([])
    tm.assert_index_equal(result, idx)


def test_difference_sort_special_true():
    idx = pd.MultiIndex.from_product([[1, 0], ["a", "b"]])
    result = idx.difference([], sort=True)
    expected = pd.MultiIndex.from_product([[0, 1], ["a", "b"]])
    tm.assert_index_equal(result, expected)


def test_difference_sort_incomparable():
    # GH-24959
    idx = pd.MultiIndex.from_product([[1, pd.Timestamp("2000"), 2], ["a", "b"]])

    other = pd.MultiIndex.from_product([[3, pd.Timestamp("2000"), 4], ["c", "d"]])
    # sort=None, the default
    msg = "sort order is undefined for incomparable objects"
    with tm.assert_produces_warning(RuntimeWarning, match=msg):
        result = idx.difference(other)
    tm.assert_index_equal(result, idx)

    # sort=False
    result = idx.difference(other, sort=False)
    tm.assert_index_equal(result, idx)


def test_difference_sort_incomparable_true():
    idx = pd.MultiIndex.from_product([[1, pd.Timestamp("2000"), 2], ["a", "b"]])
    other = pd.MultiIndex.from_product([[3, pd.Timestamp("2000"), 4], ["c", "d"]])

    # TODO: this is raising in constructing a Categorical when calling
    #  algos.safe_sort. Should we catch and re-raise with a better message?
    msg = "'values' is not ordered, please explicitly specify the categories order "
    with pytest.raises(TypeError, match=msg):
        idx.difference(other, sort=True)


def test_union(idx, sort):
    piece1 = idx[:5][::-1]
    piece2 = idx[3:]

    the_union = piece1.union(piece2, sort=sort)

    if sort in (None, False):
        tm.assert_index_equal(the_union.sort_values(), idx.sort_values())
    else:
        tm.assert_index_equal(the_union, idx)

    # corner case, pass self or empty thing:
    the_union = idx.union(idx, sort=sort)
    tm.assert_index_equal(the_union, idx)

    the_union = idx.union(idx[:0], sort=sort)
    tm.assert_index_equal(the_union, idx)

    tuples = idx.values
    result = idx[:4].union(tuples[4:], sort=sort)
    if sort is None:
        tm.assert_index_equal(result.sort_values(), idx.sort_values())
    else:
        assert result.equals(idx)


def test_union_multiindex_other_nlevels(sort):
    # the tuples are unioned as a flat Index, rather than the deeper index
    #  being truncated by append
    mi2 = pd.MultiIndex.from_tuples([("a", 1), ("b", 2)])
    mi3 = pd.MultiIndex.from_tuples([("a", 1, "x")])
    result = mi2.union(mi3, sort=sort)
    labels = [("a", 1), ("b", 2), ("a", 1, "x")]
    if sort is not False:
        labels = sorted(labels)
    tm.assert_index_equal(result, pd.Index(labels, tupleize_cols=False))


@pytest.mark.parametrize("result_name", [None, ["p", "q"]])
def test_symmetric_difference_multiindex_other_nlevels(result_name):
    # ("a", 1) used to be dropped as a prefix of ("a", 1, "x")
    mi2 = pd.MultiIndex.from_tuples([("a", 1), ("b", 2)], names=["p", "q"])
    mi3 = pd.MultiIndex.from_tuples([("a", 1, "x"), ("c", 3, "y")])
    expected = pd.Index(
        [("a", 1), ("a", 1, "x"), ("b", 2), ("c", 3, "y")], tupleize_cols=False
    )
    result = mi2.symmetric_difference(mi3, result_name=result_name)
    tm.assert_index_equal(result, expected)
    tm.assert_index_equal(mi3.symmetric_difference(mi2), expected)


@pytest.mark.parametrize("swap", [False, True])
def test_intersection_difference_multiindex_other_nlevels(swap):
    # GH#50293 tuples of different lengths never match; a shallower self used
    #  to raise, a deeper one matched on a prefix
    mi2 = pd.MultiIndex.from_tuples([("a", 1), ("b", 2)])
    mi3 = pd.MultiIndex.from_tuples([("a", 1, "x"), ("c", 3, "y")])
    left, right = (mi3, mi2) if swap else (mi2, mi3)

    result = left.intersection(right)
    tm.assert_index_equal(result, pd.Index([], dtype=object))

    result = left.difference(right)
    tm.assert_index_equal(result, left.to_flat_index())


@pytest.mark.parametrize("swap", [False, True])
def test_intersection_difference_empty_multiindex_other_nlevels(swap):
    # GH#50293 a shallower self used to raise on the length of the names
    mi2 = pd.MultiIndex.from_tuples([("a", 1), ("b", 2)], names=["x", "y"])
    mi3 = pd.MultiIndex.from_tuples(
        [("a", 1, "x"), ("c", 3, "y")], names=["x", "w", "z"]
    )
    left, right = (mi3, mi2) if swap else (mi2, mi3)
    expected = left.rename(["x"] + [None] * (left.nlevels - 1))

    tm.assert_index_equal(left.intersection(right[:0]), expected[:0])
    tm.assert_index_equal(left[:0].intersection(right), expected[:0])
    tm.assert_index_equal(left.difference(right[:0]), expected)


@pytest.mark.parametrize("tz", [None, "UTC"])
def test_union_mixed_date_timestamp(tz):
    # GH#61807, GH#68577 the combined level keeps object dtype instead of raising
    ts = pd.Timestamp("2001-01-01", tz=tz)
    left = pd.MultiIndex.from_arrays(
        [pd.Index([date(2001, 1, 1)], dtype=object), pd.Index(["foo"], dtype=object)]
    )
    right = pd.MultiIndex.from_arrays([pd.Index([ts]), pd.Index(["bar"], dtype=object)])

    with tm.assert_produces_warning(
        Pandas4Warning,
        match="Inferring datetime64 from data containing datetime.date objects",
    ):
        result = left.union(right, sort=False)

    expected = pd.MultiIndex.from_arrays(
        [
            pd.Index([date(2001, 1, 1), ts], dtype=object),
            pd.Index(["foo", "bar"], dtype=object),
        ]
    )
    tm.assert_index_equal(result, expected)


def test_union_with_regular_index(idx, using_infer_string):
    other = pd.Index(["A", "B", "C"])

    result = other.union(idx)
    assert ("foo", "one") in result
    assert "B" in result

    if using_infer_string:
        with pytest.raises(NotImplementedError, match="Can only union"):
            idx.union(other)
    else:
        msg = "The values in the array are unorderable"
        with tm.assert_produces_warning(RuntimeWarning, match=msg):
            result2 = idx.union(other)
        # This is more consistent now, if sorting fails then we don't sort at all
        # in the MultiIndex case.
        assert not result.equals(result2)


def test_intersection(idx, sort):
    piece1 = idx[:5][::-1]
    piece2 = idx[3:]

    the_int = piece1.intersection(piece2, sort=sort)

    if sort in (None, True):
        tm.assert_index_equal(the_int, idx[3:5])
    else:
        tm.assert_index_equal(the_int.sort_values(), idx[3:5])

    # corner case, pass self
    the_int = idx.intersection(idx, sort=sort)
    tm.assert_index_equal(the_int, idx)

    # empty intersection: disjoint
    empty = idx[:2].intersection(idx[2:], sort=sort)
    expected = idx[:0]
    assert empty.equals(expected)

    tuples = idx.values
    result = idx.intersection(tuples)
    assert result.equals(idx)


@pytest.mark.parametrize(
    "method", ["intersection", "union", "difference", "symmetric_difference"]
)
def test_setop_with_categorical(idx, sort, method):
    other = idx.to_flat_index().astype("category")
    res_names = [None] * idx.nlevels

    result = getattr(idx, method)(other, sort=sort)
    expected = getattr(idx, method)(idx, sort=sort).rename(res_names)
    tm.assert_index_equal(result, expected)

    result = getattr(idx, method)(other[:5], sort=sort)
    expected = getattr(idx, method)(idx[:5], sort=sort).rename(res_names)
    tm.assert_index_equal(result, expected)


def test_intersection_non_object(idx, sort):
    other = pd.Index(range(3), name="foo")

    result = idx.intersection(other, sort=sort)
    expected = pd.MultiIndex(levels=idx.levels, codes=[[]] * idx.nlevels, names=None)
    tm.assert_index_equal(result, expected, exact=True)

    # if we pass a length-0 ndarray (i.e. no name, we retain our idx.name)
    result = idx.intersection(np.asarray(other)[:0], sort=sort)
    expected = pd.MultiIndex(
        levels=idx.levels, codes=[[]] * idx.nlevels, names=idx.names
    )
    tm.assert_index_equal(result, expected, exact=True)

    # GH#39699 a non-zero length non-index matches an Index operand
    result = idx.intersection(np.asarray(other), sort=sort)
    expected = pd.MultiIndex(levels=idx.levels, codes=[[]] * idx.nlevels, names=None)
    tm.assert_index_equal(result, expected, exact=True)


def test_intersect_equal_sort():
    # GH-24959
    idx = pd.MultiIndex.from_product([[1, 0], ["a", "b"]])
    tm.assert_index_equal(idx.intersection(idx, sort=False), idx)
    tm.assert_index_equal(idx.intersection(idx, sort=None), idx)


def test_intersect_equal_sort_true():
    idx = pd.MultiIndex.from_product([[1, 0], ["a", "b"]])
    expected = pd.MultiIndex.from_product([[0, 1], ["a", "b"]])
    result = idx.intersection(idx, sort=True)
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize("slice_", [slice(None), slice(0)])
def test_union_sort_other_empty(slice_):
    # https://github.com/pandas-dev/pandas/issues/24959
    idx = pd.MultiIndex.from_product([[1, 0], ["a", "b"]])

    # default, sort=None
    other = idx[slice_]
    tm.assert_index_equal(idx.union(other), idx)
    tm.assert_index_equal(other.union(idx), idx)

    # sort=False
    tm.assert_index_equal(idx.union(other, sort=False), idx)


def test_union_sort_other_empty_sort():
    idx = pd.MultiIndex.from_product([[1, 0], ["a", "b"]])
    other = idx[:0]
    result = idx.union(other, sort=True)
    expected = pd.MultiIndex.from_product([[0, 1], ["a", "b"]])
    tm.assert_index_equal(result, expected)


def test_union_sort_other_incomparable():
    # https://github.com/pandas-dev/pandas/issues/24959
    idx = pd.MultiIndex.from_product([[1, pd.Timestamp("2000")], ["a", "b"]])

    # default, sort=None
    with tm.assert_produces_warning(RuntimeWarning, match="are unorderable"):
        result = idx.union(idx[:1])
    tm.assert_index_equal(result, idx)

    # sort=False
    result = idx.union(idx[:1], sort=False)
    tm.assert_index_equal(result, idx)


def test_union_sort_other_incomparable_sort():
    idx = pd.MultiIndex.from_product([[1, pd.Timestamp("2000")], ["a", "b"]])
    msg = "'<' not supported between instances of 'Timestamp' and 'int'"
    with pytest.raises(TypeError, match=msg):
        idx.union(idx[:1], sort=True)


def test_union_non_object_dtype_raises():
    # GH#32646 raise NotImplementedError instead of less-informative error
    mi = pd.MultiIndex.from_product([["a", "b"], [1, 2]])

    idx = mi.levels[1]

    msg = "Can only union MultiIndex with MultiIndex or Index of tuples"
    with pytest.raises(NotImplementedError, match=msg):
        mi.union(idx)


def test_union_empty_self_different_names():
    # GH#38423
    mi = pd.MultiIndex.from_arrays([[]])
    mi2 = pd.MultiIndex.from_arrays([[1, 2], [3, 4]], names=["a", "b"])
    result = mi.union(mi2)
    expected = pd.MultiIndex.from_arrays([[1, 2], [3, 4]])
    tm.assert_index_equal(result, expected)


def test_union_multiindex_empty_rangeindex():
    # GH#41234
    mi = pd.MultiIndex.from_arrays([[1, 2], [3, 4]], names=["a", "b"])
    ri = pd.RangeIndex(0)

    result_left = mi.union(ri)
    tm.assert_index_equal(mi, result_left, check_names=False)

    result_right = ri.union(mi)
    tm.assert_index_equal(mi, result_right, check_names=False)


@pytest.mark.parametrize(
    "method", ["union", "intersection", "difference", "symmetric_difference"]
)
def test_setops_sort_validation(method):
    idx1 = pd.MultiIndex.from_product([["a", "b"], [1, 2]])
    idx2 = pd.MultiIndex.from_product([["b", "c"], [1, 2]])

    with pytest.raises(ValueError, match="The 'sort' keyword only takes"):
        getattr(idx1, method)(idx2, sort=2)

    # sort=True is supported as of GH#25151
    getattr(idx1, method)(idx2, sort=True)


@pytest.mark.parametrize("val", [pd.NA, 100])
def test_difference_keep_ea_dtypes(any_numeric_ea_dtype, val):
    # GH#48606
    midx = pd.MultiIndex.from_arrays(
        [pd.Series([1, 2], dtype=any_numeric_ea_dtype), [2, 1]], names=["a", None]
    )
    midx2 = pd.MultiIndex.from_arrays(
        [pd.Series([1, 2, val], dtype=any_numeric_ea_dtype), [1, 1, 3]]
    )
    result = midx.difference(midx2)
    expected = pd.MultiIndex.from_arrays(
        [pd.Series([1], dtype=any_numeric_ea_dtype), [2]]
    )
    tm.assert_index_equal(result, expected)

    result = midx.difference(midx.sort_values(ascending=False))
    expected = pd.MultiIndex.from_arrays(
        [pd.Series([], dtype=any_numeric_ea_dtype), pd.Series([], dtype=np.int64)],
        names=["a", None],
    )
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize("val", [pd.NA, 5])
def test_symmetric_difference_keeping_ea_dtype(any_numeric_ea_dtype, val):
    # GH#48607
    midx = pd.MultiIndex.from_arrays(
        [pd.Series([1, 2], dtype=any_numeric_ea_dtype), [2, 1]], names=["a", None]
    )
    midx2 = pd.MultiIndex.from_arrays(
        [pd.Series([1, 2, val], dtype=any_numeric_ea_dtype), [1, 1, 3]]
    )
    result = midx.symmetric_difference(midx2)
    expected = pd.MultiIndex.from_arrays(
        [pd.Series([1, 1, val], dtype=any_numeric_ea_dtype), [1, 2, 3]]
    )
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize(
    ("tuples", "exp_tuples"),
    [
        ([("val1", "test1")], [("val1", "test1")]),
        ([("val1", "test1"), ("val1", "test1")], [("val1", "test1")]),
        (
            [("val2", "test2"), ("val1", "test1")],
            [("val2", "test2"), ("val1", "test1")],
        ),
    ],
)
def test_intersect_with_duplicates(tuples, exp_tuples):
    # GH#36915
    left = pd.MultiIndex.from_tuples(tuples, names=["first", "second"])
    right = pd.MultiIndex.from_tuples(
        [("val1", "test1"), ("val1", "test1"), ("val2", "test2")],
        names=["first", "second"],
    )
    result = left.intersection(right)
    expected = pd.MultiIndex.from_tuples(exp_tuples, names=["first", "second"])
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize(
    "data, names, expected",
    [
        ((1,), None, [None, None]),
        ((1,), ["a"], [None, None]),
        ((1,), ["b"], [None, None]),
        ((1, 2), ["c", "d"], [None, None]),
        ((1, 2), ["b", "a"], [None, None]),
        ((1, 2, 3), ["a", "b", "c"], [None, None]),
        ((1, 2), ["a", "c"], ["a", None]),
        ((1, 2), ["c", "b"], [None, "b"]),
        ((1, 2), ["a", "b"], ["a", "b"]),
        ((1, 2), [None, "b"], [None, "b"]),
    ],
)
def test_maybe_match_names(data, names, expected):
    # GH#38323
    mi = pd.MultiIndex.from_tuples([], names=["a", "b"])
    mi2 = pd.MultiIndex.from_tuples([data], names=names)
    result = mi._maybe_match_names(mi2)
    assert result == expected


def test_intersection_equal_different_names():
    # GH#30302
    mi1 = pd.MultiIndex.from_arrays([[1, 2], [3, 4]], names=["c", "b"])
    mi2 = pd.MultiIndex.from_arrays([[1, 2], [3, 4]], names=["a", "b"])

    result = mi1.intersection(mi2)
    expected = pd.MultiIndex.from_arrays([[1, 2], [3, 4]], names=[None, "b"])
    tm.assert_index_equal(result, expected)


def test_intersection_different_names():
    # GH#38323
    mi = pd.MultiIndex.from_arrays([[1], [3]], names=["c", "b"])
    mi2 = pd.MultiIndex.from_arrays([[1], [3]])
    result = mi.intersection(mi2)
    tm.assert_index_equal(result, mi2)


def test_intersection_with_missing_values_on_both_sides(nulls_fixture):
    # GH#38623
    mi1 = pd.MultiIndex.from_arrays(
        [[3, nulls_fixture, 4, nulls_fixture], [1, 2, 4, 2]]
    )
    mi2 = pd.MultiIndex.from_arrays([[3, nulls_fixture, 3], [1, 2, 4]])
    result = mi1.intersection(mi2)
    expected = pd.MultiIndex.from_arrays([[3, nulls_fixture], [1, 2]])
    tm.assert_index_equal(result, expected)


def test_intersection_all_missing_level(nulls_fixture):
    # GH#26846
    mi = pd.MultiIndex.from_arrays([[nulls_fixture] * 3, ["a1", "a2", "a3"]])
    other = [(nulls_fixture, "a1"), (nulls_fixture, "a3")]
    result = mi.intersection(other)
    expected = pd.MultiIndex.from_arrays([[nulls_fixture] * 2, ["a1", "a3"]])
    tm.assert_index_equal(result, expected)


def test_union_with_missing_values_on_both_sides(nulls_fixture):
    # GH#38623
    mi1 = pd.MultiIndex.from_arrays([[1, nulls_fixture]])
    mi2 = pd.MultiIndex.from_arrays([[1, nulls_fixture, 3]])
    result = mi1.union(mi2)
    expected = pd.MultiIndex.from_arrays([[1, 3, nulls_fixture]])
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize("dtype", ["float64", "Float64"])
@pytest.mark.parametrize("sort", [None, False])
def test_union_nan_got_duplicated(dtype, sort):
    # GH#38977, GH#49010
    mi1 = pd.MultiIndex.from_arrays([pd.array([1.0, np.nan], dtype=dtype), [2, 3]])
    mi2 = pd.MultiIndex.from_arrays(
        [pd.array([1.0, np.nan, 3.0], dtype=dtype), [2, 3, 4]]
    )
    result = mi1.union(mi2, sort=sort)
    if sort is None:
        expected = pd.MultiIndex.from_arrays(
            [pd.array([1.0, 3.0, np.nan], dtype=dtype), [2, 4, 3]]
        )
    else:
        expected = mi2
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize("val", [4, 1])
def test_union_keep_ea_dtype(any_numeric_ea_dtype, val):
    # GH#48505

    arr1 = pd.Series([val, 2], dtype=any_numeric_ea_dtype)
    arr2 = pd.Series([2, 1], dtype=any_numeric_ea_dtype)
    midx = pd.MultiIndex.from_arrays([arr1, [1, 2]], names=["a", None])
    midx2 = pd.MultiIndex.from_arrays([arr2, [2, 1]])
    result = midx.union(midx2)
    if val == 4:
        expected = pd.MultiIndex.from_arrays(
            [pd.Series([1, 2, 4], dtype=any_numeric_ea_dtype), [1, 2, 1]]
        )
    else:
        expected = pd.MultiIndex.from_arrays(
            [pd.Series([1, 2], dtype=any_numeric_ea_dtype), [1, 2]]
        )
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize("dupe_val", [3, pd.NA])
def test_union_with_duplicates_keep_ea_dtype(dupe_val, any_numeric_ea_dtype):
    # GH48900
    mi1 = pd.MultiIndex.from_arrays(
        [
            pd.Series([1, dupe_val, 2], dtype=any_numeric_ea_dtype),
            pd.Series([1, dupe_val, 2], dtype=any_numeric_ea_dtype),
        ]
    )
    mi2 = pd.MultiIndex.from_arrays(
        [
            pd.Series([2, dupe_val, dupe_val], dtype=any_numeric_ea_dtype),
            pd.Series([2, dupe_val, dupe_val], dtype=any_numeric_ea_dtype),
        ]
    )
    result = mi1.union(mi2)
    expected = pd.MultiIndex.from_arrays(
        [
            pd.Series([1, 2, dupe_val, dupe_val], dtype=any_numeric_ea_dtype),
            pd.Series([1, 2, dupe_val, dupe_val], dtype=any_numeric_ea_dtype),
        ]
    )
    tm.assert_index_equal(result, expected)


def test_union_duplicates(index_sortable, request):
    # GH#38977
    index = index_sortable
    if index.empty or isinstance(index, (pd.IntervalIndex, pd.CategoricalIndex)):
        pytest.skip(f"No duplicates in an empty {type(index).__name__}")

    values = index.unique().tolist()
    mi1 = pd.MultiIndex.from_arrays([values, [1] * len(values)])
    mi2 = pd.MultiIndex.from_arrays([[values[0], *values], [1] * (len(values) + 1)])
    result = mi2.union(mi1)
    expected = mi2.sort_values()
    tm.assert_index_equal(result, expected)

    if (
        is_unsigned_integer_dtype(mi2.levels[0])
        and (mi2.get_level_values(0) < 2**63).all()
    ):
        # GH#47294 - union uses lib.fast_zip, converting data to Python integers
        # and loses type information. Result is then unsigned only when values are
        # sufficiently large to require unsigned dtype. This happens only if other
        # has dups or one of both have missing values
        expected = expected.set_levels(
            [expected.levels[0].astype(np.int64), expected.levels[1]]
        )
    elif is_float_dtype(mi2.levels[0]):
        # mi2 has duplicates witch is a different path than above, Fix that path
        # to use correct float dtype?
        expected = expected.set_levels(
            [expected.levels[0].astype(float), expected.levels[1]]
        )

    result = mi1.union(mi2)
    tm.assert_index_equal(result, expected)


def test_union_keep_dtype_precision(any_real_numeric_dtype):
    # GH#48498
    arr1 = pd.Series([4, 1, 1], dtype=any_real_numeric_dtype)
    arr2 = pd.Series([1, 4], dtype=any_real_numeric_dtype)
    midx = pd.MultiIndex.from_arrays([arr1, [2, 1, 1]], names=["a", None])
    midx2 = pd.MultiIndex.from_arrays([arr2, [1, 2]], names=["a", None])

    result = midx.union(midx2)
    expected = pd.MultiIndex.from_arrays(
        ([pd.Series([1, 1, 4], dtype=any_real_numeric_dtype), [1, 1, 2]]),
        names=["a", None],
    )
    tm.assert_index_equal(result, expected)


def test_union_keep_ea_dtype_with_na(any_numeric_ea_dtype):
    # GH#48498
    arr1 = pd.Series([4, pd.NA], dtype=any_numeric_ea_dtype)
    arr2 = pd.Series([1, pd.NA], dtype=any_numeric_ea_dtype)
    midx = pd.MultiIndex.from_arrays([arr1, [2, 1]], names=["a", None])
    midx2 = pd.MultiIndex.from_arrays([arr2, [1, 2]])
    result = midx.union(midx2)
    expected = pd.MultiIndex.from_arrays(
        [pd.Series([1, 4, pd.NA, pd.NA], dtype=any_numeric_ea_dtype), [1, 2, 1, 2]]
    )
    tm.assert_index_equal(result, expected)


def test_union_duplicates_different_names():
    # GH#62059
    mi1 = pd.MultiIndex.from_tuples([(1, "a"), (2, "b")], names=["x", "y"])
    mi2 = pd.MultiIndex.from_tuples([(2, "b"), (3, "c"), (2, "b")])

    result = mi1.union(mi2)
    expected = pd.MultiIndex.from_tuples(
        [(1, "a"), (2, "b"), (2, "b"), (3, "c")], names=[None, None]
    )
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize(
    "levels1, levels2, codes1, codes2, names",
    [
        (
            [["a", "b", "c"], [0, ""]],
            [["c", "d", "b"], [""]],
            [[0, 1, 2], [1, 1, 1]],
            [[0, 1, 2], [0, 0, 0]],
            ["name1", "name2"],
        ),
    ],
)
def test_intersection_lexsort_depth(levels1, levels2, codes1, codes2, names):
    # GH#25169
    mi1 = pd.MultiIndex(levels=levels1, codes=codes1, names=names)
    mi2 = pd.MultiIndex(levels=levels2, codes=codes2, names=names)
    mi_int = mi1.intersection(mi2)
    assert mi_int._lexsort_depth == 2


@pytest.mark.parametrize(
    "a",
    [pd.Categorical(["a", "b"], categories=["a", "b"]), ["a", "b"]],
)
@pytest.mark.parametrize("b_ordered", [True, False])
def test_intersection_with_non_lex_sorted_categories(a, b_ordered):
    # GH#49974
    other = ["1", "2"]
    b = pd.Categorical(["a", "b"], categories=["b", "a"], ordered=b_ordered)
    df1 = pd.DataFrame({"x": a, "y": other})
    df2 = pd.DataFrame({"x": b, "y": other})

    expected = pd.MultiIndex.from_arrays([a, other], names=["x", "y"])

    res1 = pd.MultiIndex.from_frame(df1).intersection(
        pd.MultiIndex.from_frame(df2.sort_values(["x", "y"]))
    )
    res2 = pd.MultiIndex.from_frame(df1).intersection(pd.MultiIndex.from_frame(df2))
    res3 = pd.MultiIndex.from_frame(df1.sort_values(["x", "y"])).intersection(
        pd.MultiIndex.from_frame(df2)
    )
    res4 = pd.MultiIndex.from_frame(df1.sort_values(["x", "y"])).intersection(
        pd.MultiIndex.from_frame(df2.sort_values(["x", "y"]))
    )

    tm.assert_index_equal(res1, expected)
    tm.assert_index_equal(res2, expected)
    tm.assert_index_equal(res3, expected)
    tm.assert_index_equal(res4, expected)


@pytest.mark.parametrize("val", [pd.NA, 100])
def test_intersection_keep_ea_dtypes(val, any_numeric_ea_dtype):
    # GH#48604
    midx = pd.MultiIndex.from_arrays(
        [pd.Series([1, 2], dtype=any_numeric_ea_dtype), [2, 1]], names=["a", None]
    )
    midx2 = pd.MultiIndex.from_arrays(
        [pd.Series([1, 2, val], dtype=any_numeric_ea_dtype), [1, 1, 3]]
    )
    result = midx.intersection(midx2)
    expected = pd.MultiIndex.from_arrays(
        [pd.Series([2], dtype=any_numeric_ea_dtype), [1]]
    )
    tm.assert_index_equal(result, expected)


def test_union_with_na_when_constructing_dataframe():
    # GH43222
    series1 = pd.Series(
        (1,),
        index=pd.MultiIndex.from_arrays(
            [pd.Series([None], dtype="str"), pd.Series([None], dtype="str")]
        ),
    )
    series2 = pd.Series(
        (10, 20), index=pd.MultiIndex.from_tuples(((None, None), ("a", "b")))
    )
    result = pd.DataFrame([series1, series2])
    expected = pd.DataFrame({(np.nan, np.nan): [1.0, 10.0], ("a", "b"): [np.nan, 20.0]})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "method", ["difference", "intersection", "symmetric_difference"]
)
def test_setops_pyarrow_timestamp_level(method):
    # GH#61382 setops must match a list of tuples against a pyarrow-backed
    #  timestamp level (the list becomes a numpy-backed level internally)
    pytest.importorskip("pyarrow")
    mi = pd.MultiIndex.from_arrays(
        [
            pd.Series([1, 2], dtype="int64[pyarrow]"),
            pd.Series(["1900-01-01", "1901-06-15"], dtype="timestamp[ns][pyarrow]"),
        ],
        names=["id", "date"],
    )

    result = getattr(mi, method)([mi[0]])
    # intersection keeps the matched row, (symmetric_)difference drops it
    expected = mi[:1] if method == "intersection" else mi[1:]
    tm.assert_index_equal(result, expected)


def test_multiindex_difference_preserves_categorical_levels():
    # GH#40080 set operations on a MultiIndex must preserve categorical level
    # dtypes instead of downcasting them to their underlying type
    cat = pd.CategoricalDtype(categories=[1, 2, 3, 4])
    df = pd.DataFrame(
        {"a": [1, 2, 3, 4, 3, 2, 1], "b": [4, 3, 2, 3, 1, 2, 3]}, dtype=cat
    )
    mi = df.set_index(["a", "b"]).index
    # difference, union and intersection are all named in the issue and were
    # all downcasting the categorical levels
    for method in ("difference", "union", "intersection"):
        result = getattr(mi, method)(mi[:3])
        assert isinstance(result.get_level_values(0).dtype, pd.CategoricalDtype)
        assert isinstance(result.get_level_values(1).dtype, pd.CategoricalDtype)
