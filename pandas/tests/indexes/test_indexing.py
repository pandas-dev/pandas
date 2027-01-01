"""
test_indexing tests the following Index methods:
    __getitem__
    get_loc
    get_value
    __contains__
    take
    where
    get_indexer
    get_indexer_for
    slice_locs
    asof_locs

The corresponding tests.indexes.[index_type].test_indexing files
contain tests for the corresponding methods specific to those Index subclasses.
"""

from enum import Enum

import numpy as np
import pytest

from pandas.compat import PY314
from pandas.errors import InvalidIndexError

from pandas.core.dtypes.common import (
    is_float_dtype,
    is_scalar,
)

import pandas as pd
import pandas._testing as tm


class E(Enum):
    X1 = "x1"


class TestTake:
    def test_take_invalid_kwargs(self, index):
        indices = [1, 2]

        msg = r"take\(\) got an unexpected keyword argument 'foo'"
        with pytest.raises(TypeError, match=msg):
            index.take(indices, foo=2)

        msg = "the 'out' parameter is not supported"
        with pytest.raises(ValueError, match=msg):
            index.take(indices, out=indices)

        msg = "the 'mode' parameter is not supported"
        with pytest.raises(ValueError, match=msg):
            index.take(indices, mode="clip")

    def test_take(self, index):
        indexer = [4, 3, 0, 2]
        if len(index) < 5:
            pytest.skip("Test doesn't make sense since not enough elements")

        result = index.take(indexer)
        expected = index[indexer]
        assert result.equals(expected)

        if not isinstance(index, (pd.DatetimeIndex, pd.PeriodIndex, pd.TimedeltaIndex)):
            # GH 10791
            msg = r"'(.*Index)' object has no attribute 'freq'"
            with pytest.raises(AttributeError, match=msg):
                index.freq

    def test_take_indexer_type(self):
        # GH#42875
        integer_index = pd.Index([0, 1, 2, 3])
        scalar_index = 1
        msg = "Expected indices to be array-like"
        with pytest.raises(TypeError, match=msg):
            integer_index.take(scalar_index)

    def test_take_minus1_without_fill(self, index):
        # -1 does not get treated as NA unless allow_fill=True is passed
        if len(index) == 0:
            # Test is not applicable
            pytest.skip("Test doesn't make sense for empty index")

        result = index.take([0, 0, -1])

        expected = index.take([0, 0, len(index) - 1])
        tm.assert_index_equal(result, expected)


@pytest.mark.parametrize(
    "index",
    [
        pd.Index([1, 2, 3]),
        pd.RangeIndex(3),
        pd.date_range("2020-01-01", periods=3),
        pd.Index([1, 2, 3], dtype="Int64"),
        pd.Index(["a", "b", "c"], dtype=object),
        pd.Index(["a", "b", "c"], dtype="str"),
        pd.MultiIndex.from_arrays([[1, 2, 3], [4, 5, 6]]),
    ],
    ids=lambda idx: f"{type(idx).__name__}-{idx.dtype}",
)
@pytest.mark.parametrize(
    "indices, allow_fill", [([5], False), ([-5], False), ([5], True)]
)
def test_take_out_of_bounds_matches_series(index, indices, allow_fill):
    # Index.take raises the same IndexError message as Series.take
    msg = "indices are out-of-bounds"
    with pytest.raises(IndexError, match=msg):
        pd.Series(range(3), index=index).take(indices)
    with pytest.raises(IndexError, match=msg):
        index.take(indices, allow_fill=allow_fill)


class TestContains:
    @pytest.mark.parametrize(
        "index,val",
        [
            ([0, 1, 2], 2),
            ([0, 1, "2"], "2"),
            ([0, 1, 2, np.inf, 4], 4),
            ([0, 1, 2, np.nan, 4], 4),
            ([0, 1, 2, np.inf], np.inf),
            ([0, 1, 2, np.nan], np.nan),
        ],
    )
    def test_index_contains(self, index, val):
        index = pd.Index(index)
        assert val in index

    @pytest.mark.parametrize(
        "index,val",
        [
            (pd.Index([0, 1, 2]), "2"),
            (pd.Index([0, 1, "2"]), 2),
            (pd.Index([0, 1, 2, np.inf]), 4),
            (pd.Index([0, 1, 2, np.nan]), 4),
            (pd.Index([0, 1, 2, np.inf]), np.nan),
            (pd.Index([0, 1, 2, np.nan]), np.inf),
            # Checking if np.inf in int64 Index should not cause an OverflowError
            # Related to GH 16957
            (pd.Index([0, 1, 2], dtype=np.int64), np.inf),
            (pd.Index([0, 1, 2], dtype=np.int64), np.nan),
            (pd.Index([0, 1, 2], dtype=np.uint64), np.inf),
            (pd.Index([0, 1, 2], dtype=np.uint64), np.nan),
        ],
    )
    def test_index_not_contains(self, index, val):
        assert val not in index

    @pytest.mark.parametrize("val", [0, "2"])
    def test_mixed_index_contains(self, val):
        # GH#19860
        index = pd.Index([0, 1, "2"])
        assert val in index

    @pytest.mark.parametrize("val", ["1", 2])
    def test_mixed_index_not_contains(self, index, val):
        # GH#19860
        index = pd.Index([0, 1, "2"])
        assert val not in index

    def test_contains_with_float_index(self, any_real_numpy_dtype):
        # GH#22085
        dtype = any_real_numpy_dtype
        data = [0, 1, 2, 3] if not is_float_dtype(dtype) else [0.1, 1.1, 2.2, 3.3]
        index = pd.Index(data, dtype=dtype)

        if not is_float_dtype(index.dtype):
            assert 1.1 not in index
            assert 1.0 in index
            assert 1 in index
        else:
            assert 1.1 in index
            assert 1.0 not in index
            assert 1 not in index

    def test_contains_requires_hashable_raises(self, index):
        if isinstance(index, pd.MultiIndex):
            return  # TODO: do we want this to raise?

        msg = "unhashable type: 'list'"
        with pytest.raises(TypeError, match=msg):
            [] in index

        if PY314:
            container_or_iterable = "a container or iterable"
        else:
            container_or_iterable = "iterable"

        msg = "|".join(
            [
                r"unhashable type: 'dict'",
                r"must be real number, not dict",
                r"an integer is required",
                r"\{\}",
                r"pandas\._libs\.interval\.IntervalTree' is not "
                f"{container_or_iterable}",
            ]
        )
        with pytest.raises(TypeError, match=msg):
            {} in index._engine


class TestGetLoc:
    def test_get_loc_non_hashable(self, index):
        with pytest.raises(InvalidIndexError, match="[0, 1]"):
            index.get_loc([0, 1])

    def test_get_loc_non_scalar_hashable(self, index):
        # GH52877
        assert not is_scalar(E.X1)

        exc = KeyError
        msg = "<E.X1: 'x1'>"
        if isinstance(
            index,
            (
                pd.DatetimeIndex,
                pd.TimedeltaIndex,
                pd.PeriodIndex,
                pd.IntervalIndex,
            ),
        ):
            # TODO: make these more consistent?
            exc = InvalidIndexError
            msg = "E.X1"
        with pytest.raises(exc, match=msg):
            index.get_loc(E.X1)

    def test_get_loc_generator(self, index):
        exc = KeyError
        if isinstance(
            index,
            (
                pd.DatetimeIndex,
                pd.TimedeltaIndex,
                pd.PeriodIndex,
                pd.IntervalIndex,
                pd.MultiIndex,
            ),
        ):
            # TODO: make these more consistent?
            exc = InvalidIndexError
        with pytest.raises(exc, match="generator object"):
            # MultiIndex specifically checks for generator; others for scalar
            index.get_loc(x for x in range(5))

    def test_get_loc_masked_duplicated_na(self):
        # GH#48411
        idx = pd.Index([1, 2, pd.NA, pd.NA], dtype="Int64")
        result = idx.get_loc(pd.NA)
        expected = np.array([False, False, True, True])
        tm.assert_numpy_array_equal(result, expected)


class TestGetIndexer:
    def test_get_indexer_base(self, index):
        if index._index_as_unique:
            expected = np.arange(index.size, dtype=np.intp)
            actual = index.get_indexer(index)
            tm.assert_numpy_array_equal(expected, actual)
        else:
            msg = "Reindexing only valid with uniquely valued Index objects"
            with pytest.raises(InvalidIndexError, match=msg):
                index.get_indexer(index)

        with pytest.raises(ValueError, match="Invalid fill method"):
            index.get_indexer(index, method="invalid")

    @pytest.mark.parametrize(
        "index",
        [
            pd.Index([1, 2, 3]),
            pd.MultiIndex.from_tuples([(1, 2), (3, 4)]),
            pd.date_range("2020-01-01", periods=2),
            pd.Index([], dtype="int64"),
        ],
    )
    def test_reindex_invalid_method_raises(self, index):
        # GH#72530
        msg = "Invalid fill method"
        with pytest.raises(ValueError, match=msg):
            index.reindex(index, method="bogus")

    @pytest.mark.parametrize(
        "method", [None, "pad", "ffill", "backfill", "bfill", "nearest"]
    )
    def test_reindex_valid_method_equal_target(self, method):
        index = pd.Index([1, 2, 3])
        result, indexer = index.reindex([1, 2, 3], method=method)
        tm.assert_index_equal(result, index)
        assert indexer is None

    def test_get_indexer_consistency(self, index):
        # See GH#16819

        if index._index_as_unique:
            indexer = index.get_indexer(index[0:2])
            assert isinstance(indexer, np.ndarray)
            assert indexer.dtype == np.intp
        else:
            msg = "Reindexing only valid with uniquely valued Index objects"
            with pytest.raises(InvalidIndexError, match=msg):
                index.get_indexer(index[0:2])

        indexer, _ = index.get_indexer_non_unique(index[0:2])
        assert isinstance(indexer, np.ndarray)
        assert indexer.dtype == np.intp

    def test_get_indexer_masked_duplicated_na(self):
        # GH#48411
        idx = pd.Index([1, 2, pd.NA, pd.NA], dtype="Int64")
        result = idx.get_indexer_for(pd.Index([1, pd.NA], dtype="Int64"))
        expected = np.array([0, 2, 3], dtype=result.dtype)
        tm.assert_numpy_array_equal(result, expected)

    def test_get_indexer_for_mixed_tuples(self):
        # GH#41882
        idx = pd.Index(["i", "i", "j"])
        other = pd.Index([("i", "i"), ("i", "j"), ("j", "i"), "j"])
        result = idx.get_indexer_for(other)
        expected = np.array([-1, -1, -1, 2], dtype=np.intp)
        tm.assert_numpy_array_equal(result, expected)


class TestPairwiseIndexer:
    def test_pairwise_indexer(self):
        # GH#67446
        idx = pd.Index(["a", "a", "b"])
        target = pd.Index(["a", "a", "b", "c"])
        result = idx._pairwise_indexer(target)
        expected = np.array([0, 1, 2, -1], dtype=np.intp)
        tm.assert_numpy_array_equal(result, expected)

    def test_pairwise_indexer_unsorted(self):
        # GH#67446
        idx = pd.Index(["b", "a", "a"])
        target = pd.Index(["a", "a", "b"])
        result = idx._pairwise_indexer(target)
        expected = np.array([1, 2, 0], dtype=np.intp)
        tm.assert_numpy_array_equal(result, expected)

    def test_pairwise_indexer_more_occurrences_in_target(self):
        # GH#67446
        idx = pd.Index(["a", "b"])
        target = pd.Index(["a", "a", "b", "b"])
        result = idx._pairwise_indexer(target)
        expected = np.array([0, -1, 1, -1], dtype=np.intp)
        tm.assert_numpy_array_equal(result, expected)

    def test_pairwise_indexer_unique_matches_get_indexer(self, index):
        # GH#67446
        if not index._index_as_unique or isinstance(index, pd.MultiIndex):
            pytest.skip("covered by duplicate-specific tests")
        result = index._pairwise_indexer(index)
        expected = index.get_indexer(index)
        tm.assert_numpy_array_equal(result, expected)

    def test_pairwise_indexer_overlapping_intervals(self):
        # GH#67446
        # get_indexer raises for overlapping intervals; exact matching is used
        idx = pd.IntervalIndex.from_tuples([(0, 2), (1, 3), (0, 2)])
        target = pd.IntervalIndex.from_tuples([(0, 2), (0, 2), (1, 3), (4, 5)])
        result = idx._pairwise_indexer(target)
        expected = np.array([0, 2, 1, -1], dtype=np.intp)
        tm.assert_numpy_array_equal(result, expected)

    def test_pairwise_indexer_empty(self):
        # GH#67446
        idx = pd.Index([], dtype=object)
        target = pd.Index(["a", "a"], dtype=object)
        result = idx._pairwise_indexer(target)
        expected = np.array([-1, -1], dtype=np.intp)
        tm.assert_numpy_array_equal(result, expected)


class TestConvertSliceIndexer:
    def test_convert_almost_null_slice(self, index):
        # slice with None at both ends, but not step

        key = slice(None, None, "foo")

        if isinstance(index, pd.IntervalIndex):
            msg = "label-based slicing with step!=1 is not supported for IntervalIndex"
            with pytest.raises(ValueError, match=msg):
                index._convert_slice_indexer(key, "loc")
        else:
            msg = "'>=' not supported between instances of 'str' and 'int'"
            with pytest.raises(TypeError, match=msg):
                index._convert_slice_indexer(key, "loc")


class TestPutmask:
    def test_putmask_with_wrong_mask(self, index):
        # GH#18368
        if not len(index):
            pytest.skip("Test doesn't make sense for empty index")

        fill = index[0]

        msg = "putmask: mask and data must be the same size"
        with pytest.raises(ValueError, match=msg):
            index.putmask(np.ones(len(index) + 1, np.bool_), fill)

        with pytest.raises(ValueError, match=msg):
            index.putmask(np.ones(len(index) - 1, np.bool_), fill)

        with pytest.raises(ValueError, match=msg):
            index.putmask("foo", fill)


@pytest.mark.parametrize(
    "dtype, expected",
    [
        ("int64", 2),
        ("float64", 2.0),
        ("Int64", 2),
        ("category", 2),
        ("datetime64[ns]", pd.Timestamp(2)),
    ],
)
def test_getitem_scalar_result_type(dtype, expected, using_python_scalars):
    # GH#64266
    idx = pd.Index([1, 2, 3], dtype=dtype)
    result = idx[1]
    assert result == expected
    if using_python_scalars or isinstance(expected, pd.Timestamp):
        assert type(result) is type(expected)
    else:
        assert isinstance(result, np.generic)


def test_getitem_object_dtype_preserves_numpy_scalars():
    # GH#64266
    value = np.int8(1)
    idx = pd.Index([value, np.int8(2)], dtype=object)
    with pd.option_context("future.python_scalars", True):
        result = idx[0]
    assert result is value


@pytest.mark.parametrize("idx", [[1, 2, 3], [0.1, 0.2, 0.3], ["a", "b", "c"]])
def test_getitem_deprecated_float(idx):
    # https://github.com/pandas-dev/pandas/issues/34191
    idx = pd.Index(idx)
    msg = "Indexing with a float is no longer supported"
    with pytest.raises(IndexError, match=msg):
        idx[1.0]


@pytest.mark.parametrize(
    "idx,target,expected",
    [
        ([np.nan, "var1", np.nan], [np.nan], np.array([0, 2], dtype=np.intp)),
        (
            [np.nan, "var1", np.nan],
            [np.nan, "var1"],
            np.array([0, 2, 1], dtype=np.intp),
        ),
        (
            np.array([np.nan, "var1", np.nan], dtype=object),
            [np.nan],
            np.array([0, 2], dtype=np.intp),
        ),
        (
            pd.DatetimeIndex(["2020-08-05", pd.NaT, pd.NaT]),
            [pd.NaT],
            np.array([1, 2], dtype=np.intp),
        ),
        (["a", "b", "a", np.nan], [np.nan], np.array([3], dtype=np.intp)),
        (
            np.array(["b", np.nan, float("NaN"), "b"], dtype=object),
            pd.Index([np.nan], dtype=object),
            np.array([1, 2], dtype=np.intp),
        ),
    ],
)
def test_get_indexer_non_unique_multiple_nans(idx, target, expected):
    # GH 35392
    axis = pd.Index(idx)
    actual = axis.get_indexer_for(target)
    tm.assert_numpy_array_equal(actual, expected)


def test_get_indexer_non_unique_nans_in_object_dtype_target(nulls_fixture):
    idx = pd.Index([1.0, 2.0])
    target = pd.Index([1, nulls_fixture], dtype="object")

    result_idx, result_missing = idx.get_indexer_non_unique(target)
    tm.assert_numpy_array_equal(result_idx, np.array([0, -1], dtype=np.intp))
    tm.assert_numpy_array_equal(result_missing, np.array([1], dtype=np.intp))


def test_get_indexer_non_unique_longdouble():
    # GH#66125 longdouble has no typed fastpath and must use the fallback
    # (on platforms where longdouble is a distinct 16-byte dtype, the index
    # is backed by ObjectEngine holding the raw longdouble ndarray)
    index = pd.Index(np.array([1.0, 2.0, 2.0], dtype=np.longdouble))
    target = pd.Index(np.array([2.0, 3.0], dtype=np.longdouble))

    result_idx, result_missing = index.get_indexer_non_unique(target)

    tm.assert_numpy_array_equal(result_idx, np.array([1, 2, -1], dtype=np.intp))
    tm.assert_numpy_array_equal(result_missing, np.array([1], dtype=np.intp))


@pytest.mark.parametrize(
    "dtype, target_values",
    [
        ("Int64", [1, 2]),
        ("Float64", [1.0, 2.0]),
        ("boolean", [True, False]),
        ("int64", [1, 2]),
        ("float64", [1.0, 2.0]),
        ("object", ["a", "b"]),
    ],
)
def test_get_indexer_non_unique_empty_index(dtype, target_values):
    # GH#64674 (masked) / GH#54746 (non-masked): an empty index reindexed
    # against a non-empty target raised ZeroDivisionError in the binary-search
    # heuristic.  An empty index matches nothing, so every target is missing.
    index = pd.Index([], dtype=dtype)
    target = pd.Index(target_values, dtype=dtype)

    result_idx, result_missing = index.get_indexer_non_unique(target)

    tm.assert_numpy_array_equal(result_idx, np.array([-1, -1], dtype=np.intp))
    tm.assert_numpy_array_equal(result_missing, np.array([0, 1], dtype=np.intp))
