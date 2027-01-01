from functools import partial
from itertools import pairwise
import re

import numpy as np
import pytest

import pandas.util._test_decorators as td

from pandas.core.dtypes.common import is_unsigned_integer_dtype
from pandas.core.dtypes.dtypes import IntervalDtype

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays import IntervalArray
import pandas.core.common as com


class ConstructorTests:
    """
    Common tests for all variations of IntervalIndex construction. Input data
    to be supplied in breaks format, then converted by the subclass method
    get_kwargs_from_breaks to the expected format.
    """

    @pytest.mark.parametrize(
        "breaks_and_expected_subtype",
        [
            ([3, 14, 15, 92, 653], np.int64),
            (np.arange(10, dtype="int64"), np.int64),
            (pd.Index(np.arange(-10, 11, dtype=np.int64)), np.int64),
            (pd.Index(np.arange(10, 31, dtype=np.uint64)), np.uint64),
            (pd.Index(np.arange(20, 30, 0.5), dtype=np.float64), np.float64),
            (pd.date_range("20180101", periods=10, unit="ns"), "M8[ns]"),
            (
                pd.date_range("20180101", periods=10, tz="America/New_York", unit="ns"),
                "datetime64[ns, America/New_York]",
            ),
            (pd.timedelta_range("1 day", periods=10), "m8[us]"),
        ],
    )
    @pytest.mark.parametrize("name", [None, "foo"])
    def test_constructor(self, constructor, breaks_and_expected_subtype, closed, name):
        breaks, expected_subtype = breaks_and_expected_subtype

        result_kwargs = self.get_kwargs_from_breaks(breaks, closed)

        result = constructor(closed=closed, name=name, **result_kwargs)

        assert result.closed == closed
        assert result.name == name
        assert result.dtype.subtype == expected_subtype
        tm.assert_index_equal(
            result.left, pd.Index(breaks[:-1], dtype=expected_subtype), check_freq=False
        )
        tm.assert_index_equal(
            result.right, pd.Index(breaks[1:], dtype=expected_subtype), check_freq=False
        )

    @pytest.mark.parametrize(
        "breaks, subtype",
        [
            (pd.Index([0, 1, 2, 3, 4], dtype=np.int64), "float64"),
            (pd.Index([0, 1, 2, 3, 4], dtype=np.int64), "datetime64[ns]"),
            (pd.Index([0, 1, 2, 3, 4], dtype=np.int64), "timedelta64[ns]"),
            (pd.Index([0, 1, 2, 3, 4], dtype=np.float64), "int64"),
            (pd.date_range("2017-01-01", periods=5, unit="ns"), "int64"),
            (pd.timedelta_range("1 day", periods=5), "int64"),
        ],
    )
    def test_constructor_dtype(self, constructor, breaks, subtype):
        # GH 19262: conversion via dtype parameter
        expected_kwargs = self.get_kwargs_from_breaks(breaks.astype(subtype))
        expected = constructor(**expected_kwargs)

        result_kwargs = self.get_kwargs_from_breaks(breaks)
        iv_dtype = IntervalDtype(subtype, "right")
        for dtype in (iv_dtype, str(iv_dtype)):
            result = constructor(dtype=dtype, **result_kwargs)
            tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize(
        "breaks",
        [
            pd.Index([0, 1, 2, 3, 4], dtype=np.int64),
            pd.Index([0, 1, 2, 3, 4], dtype=np.uint64),
            pd.Index([0, 1, 2, 3, 4], dtype=np.float64),
            pd.date_range("2017-01-01", periods=5, unit="ns"),
            pd.timedelta_range("1 day", periods=5),
        ],
    )
    def test_constructor_pass_closed(self, constructor, breaks):
        # not passing closed to IntervalDtype, but to IntervalArray constructor
        iv_dtype = IntervalDtype(breaks.dtype)

        result_kwargs = self.get_kwargs_from_breaks(breaks)

        for dtype in (iv_dtype, str(iv_dtype)):
            with tm.assert_produces_warning(None):
                result = constructor(dtype=dtype, closed="left", **result_kwargs)
            assert result.dtype.closed == "left"

    @pytest.mark.parametrize("breaks", [[np.nan] * 2, [np.nan] * 4, [np.nan] * 50])
    def test_constructor_nan(self, constructor, breaks, closed):
        # GH 18421
        result_kwargs = self.get_kwargs_from_breaks(breaks)
        result = constructor(closed=closed, **result_kwargs)

        expected_subtype = np.float64
        expected_values = np.array(breaks[:-1], dtype=object)

        assert result.closed == closed
        assert result.dtype.subtype == expected_subtype
        tm.assert_numpy_array_equal(np.array(result), expected_values)

    @pytest.mark.parametrize(
        "breaks",
        [
            [],
            np.array([], dtype="int64"),
            np.array([], dtype="uint64"),
            np.array([], dtype="float64"),
            np.array([], dtype="datetime64[ns]"),
            np.array([], dtype="timedelta64[ns]"),
        ],
    )
    def test_constructor_empty(self, constructor, breaks, closed):
        # GH 18421
        result_kwargs = self.get_kwargs_from_breaks(breaks)
        result = constructor(closed=closed, **result_kwargs)

        expected_values = np.array([], dtype=object)
        expected_subtype = getattr(breaks, "dtype", np.int64)

        assert result.empty
        assert result.closed == closed
        assert result.dtype.subtype == expected_subtype
        tm.assert_numpy_array_equal(np.array(result), expected_values)

    @pytest.mark.parametrize(
        "breaks",
        [
            tuple("0123456789"),
            list("abcdefghij"),
            np.array(list("abcdefghij"), dtype=object),
            np.array(list("abcdefghij"), dtype="<U1"),
        ],
    )
    def test_constructor_string(self, constructor, breaks):
        # GH 19016
        msg = (
            "category, object, and string subtypes are not supported for IntervalIndex"
        )
        with pytest.raises(TypeError, match=msg):
            constructor(**self.get_kwargs_from_breaks(breaks))

    @pytest.mark.parametrize("cat_constructor", [pd.Categorical, pd.CategoricalIndex])
    def test_constructor_categorical_valid(self, constructor, cat_constructor):
        # GH 21243/21253

        breaks = np.arange(10, dtype="int64")
        expected = pd.IntervalIndex.from_breaks(breaks)

        cat_breaks = cat_constructor(breaks)
        result_kwargs = self.get_kwargs_from_breaks(cat_breaks)
        result = constructor(**result_kwargs)
        tm.assert_index_equal(result, expected)

    def test_generic_errors(self, constructor):
        # filler input data to be used when supplying invalid kwargs
        filler = self.get_kwargs_from_breaks(range(10))

        # invalid closed
        msg = "closed must be one of 'right', 'left', 'both', 'neither'"
        with pytest.raises(ValueError, match=msg):
            constructor(closed="invalid", **filler)

        # unsupported dtype
        msg = "dtype must be an IntervalDtype, got int64"
        with pytest.raises(TypeError, match=msg):
            constructor(dtype="int64", **filler)

        # invalid dtype
        msg = "data type [\"']invalid[\"'] not understood"
        with pytest.raises(TypeError, match=msg):
            constructor(dtype="invalid", **filler)

        # no point in nesting periods in an IntervalIndex
        periods = pd.period_range("2000-01-01", periods=10)
        periods_kwargs = self.get_kwargs_from_breaks(periods)
        msg = "Period dtypes are not supported, use a PeriodIndex instead"
        with pytest.raises(ValueError, match=msg):
            constructor(**periods_kwargs)

        # decreasing values
        decreasing_kwargs = self.get_kwargs_from_breaks(range(10, -1, -1))
        msg = "left side of interval must be <= right side"
        with pytest.raises(ValueError, match=msg):
            constructor(**decreasing_kwargs)


class TestFromArrays(ConstructorTests):
    """Tests specific to IntervalIndex.from_arrays"""

    @pytest.fixture
    def constructor(self):
        """Fixture for IntervalIndex.from_arrays constructor"""
        return pd.IntervalIndex.from_arrays

    def get_kwargs_from_breaks(self, breaks, closed="right"):
        """
        converts intervals in breaks format to a dictionary of kwargs to
        specific to the format expected by IntervalIndex.from_arrays
        """
        return {"left": breaks[:-1], "right": breaks[1:]}

    def test_constructor_errors(self):
        # GH 19016: categorical data
        data = pd.Categorical(list("01234abcde"), ordered=True)
        msg = (
            "category, object, and string subtypes are not supported for IntervalIndex"
        )
        with pytest.raises(TypeError, match=msg):
            pd.IntervalIndex.from_arrays(data[:-1], data[1:])

        # unequal length
        left = [0, 1, 2]
        right = [2, 3]
        msg = "left and right must have the same length"
        with pytest.raises(ValueError, match=msg):
            pd.IntervalIndex.from_arrays(left, right)

    def test_constructor_error_preserves_dtype_name(self):
        msg = "data type 'IntervalArray' not understood"
        with pytest.raises(TypeError, match=re.escape(msg)):
            pd.IntervalIndex.from_arrays([0], [1], dtype="IntervalArray")

    @pytest.mark.parametrize(
        "left_subtype, right_subtype", [(np.int64, np.float64), (np.float64, np.int64)]
    )
    def test_mixed_float_int(self, left_subtype, right_subtype):
        """mixed int/float left/right results in float for both sides"""
        left = np.arange(9, dtype=left_subtype)
        right = np.arange(1, 10, dtype=right_subtype)
        result = pd.IntervalIndex.from_arrays(left, right)

        expected_left = pd.Index(left, dtype=np.float64)
        expected_right = pd.Index(right, dtype=np.float64)
        expected_subtype = np.float64

        tm.assert_index_equal(result.left, expected_left)
        tm.assert_index_equal(result.right, expected_right)
        assert result.dtype.subtype == expected_subtype

    @pytest.mark.parametrize("interval_cls", [IntervalArray, pd.IntervalIndex])
    def test_from_arrays_mismatched_datetimelike_resos(self, interval_cls):
        # GH#55714
        left = pd.date_range("2016-01-01", periods=3, unit="s")
        right = pd.date_range("2017-01-01", periods=3, unit="ms")
        result = interval_cls.from_arrays(left, right)
        expected = interval_cls.from_arrays(left.as_unit("ms"), right)
        tm.assert_equal(result, expected)

        # td64
        left2 = left - left[0]
        right2 = right - left[0]
        result2 = interval_cls.from_arrays(left2, right2)
        expected2 = interval_cls.from_arrays(left2.as_unit("ms"), right2)
        tm.assert_equal(result2, expected2)

        # dt64tz
        left3 = left.tz_localize("UTC")
        right3 = right.tz_localize("UTC")
        result3 = interval_cls.from_arrays(left3, right3)
        expected3 = interval_cls.from_arrays(left3.as_unit("ms"), right3)
        tm.assert_equal(result3, expected3)


class TestFromBreaks(ConstructorTests):
    """Tests specific to IntervalIndex.from_breaks"""

    @pytest.fixture
    def constructor(self):
        """Fixture for IntervalIndex.from_breaks constructor"""
        return pd.IntervalIndex.from_breaks

    def get_kwargs_from_breaks(self, breaks, closed="right"):
        """
        converts intervals in breaks format to a dictionary of kwargs to
        specific to the format expected by IntervalIndex.from_breaks
        """
        return {"breaks": breaks}

    def test_constructor_errors(self):
        # GH 19016: categorical data
        data = pd.Categorical(list("01234abcde"), ordered=True)
        msg = (
            "category, object, and string subtypes are not supported for IntervalIndex"
        )
        with pytest.raises(TypeError, match=msg):
            pd.IntervalIndex.from_breaks(data)

    def test_constructor_error_preserves_dtype_name(self):
        msg = "data type 'IntervalArray' not understood"
        with pytest.raises(TypeError, match=re.escape(msg)):
            pd.IntervalIndex.from_breaks([0, 1], dtype="IntervalArray")

    def test_length_one(self):
        """breaks of length one produce an empty IntervalIndex"""
        breaks = [0]
        result = pd.IntervalIndex.from_breaks(breaks)
        expected = pd.IntervalIndex.from_breaks([])
        tm.assert_index_equal(result, expected)

    def test_left_right_dont_share_data(self):
        # GH#36310
        breaks = np.arange(5)
        result = pd.IntervalIndex.from_breaks(breaks)._data
        assert result._left.base is None or result._left.base is not result._right.base


class TestFromTuples(ConstructorTests):
    """Tests specific to IntervalIndex.from_tuples"""

    @pytest.fixture
    def constructor(self):
        """Fixture for IntervalIndex.from_tuples constructor"""
        return pd.IntervalIndex.from_tuples

    def get_kwargs_from_breaks(self, breaks, closed="right"):
        """
        converts intervals in breaks format to a dictionary of kwargs to
        specific to the format expected by IntervalIndex.from_tuples
        """
        if is_unsigned_integer_dtype(breaks):
            pytest.skip(f"{breaks.dtype} not relevant IntervalIndex.from_tuples tests")

        if len(breaks) == 0:
            return {"data": breaks}

        tuples = list(pairwise(breaks))
        if isinstance(breaks, (list, tuple)):
            return {"data": tuples}
        elif isinstance(getattr(breaks, "dtype", None), pd.CategoricalDtype):
            return {"data": breaks._constructor(tuples)}
        return {"data": com.asarray_tuplesafe(tuples)}

    def test_constructor_errors(self):
        # non-tuple
        tuples = [(0, 1), 2, (3, 4)]
        msg = "IntervalIndex.from_tuples received an invalid item, 2"
        with pytest.raises(TypeError, match=msg.format(t=tuples)):
            pd.IntervalIndex.from_tuples(tuples)

        # too few/many items
        tuples = [(0, 1), (2,), (3, 4)]
        msg = "IntervalIndex.from_tuples requires tuples of length 2, got {t}"
        with pytest.raises(ValueError, match=msg.format(t=tuples)):
            pd.IntervalIndex.from_tuples(tuples)

        tuples = [(0, 1), (2, 3, 4), (5, 6)]
        with pytest.raises(ValueError, match=msg.format(t=tuples)):
            pd.IntervalIndex.from_tuples(tuples)

    def test_constructor_error_preserves_input_name(self):
        msg = "IntervalIndex.from_tuples requires tuples of length 2, got IntervalArray"
        with pytest.raises(ValueError, match=re.escape(msg)):
            pd.IntervalIndex.from_tuples(["IntervalArray"])

    def test_constructor_error_preserves_invalid_item(self):
        msg = "IntervalIndex.from_tuples received an invalid item, 1"
        with pytest.raises(TypeError, match=re.escape(msg)):
            pd.IntervalIndex.from_tuples([1])

    def test_constructor_error_preserves_dtype_name(self):
        msg = "data type 'IntervalArray' not understood"
        with pytest.raises(TypeError, match=re.escape(msg)):
            pd.IntervalIndex.from_tuples([(0, 1)], dtype="IntervalArray")

    def test_na_tuples(self):
        # tuple (NA, NA) evaluates the same as NA as an element
        na_tuple = [(0, 1), (np.nan, np.nan), (2, 3)]
        idx_na_tuple = pd.IntervalIndex.from_tuples(na_tuple)
        idx_na_element = pd.IntervalIndex.from_tuples([(0, 1), np.nan, (2, 3)])
        tm.assert_index_equal(idx_na_tuple, idx_na_element)


class TestClassConstructors(ConstructorTests):
    """Tests specific to the IntervalIndex/Index constructors"""

    @pytest.fixture
    def constructor(self):
        """Fixture for IntervalIndex class constructor"""
        return pd.IntervalIndex

    def get_kwargs_from_breaks(self, breaks, closed="right"):
        """
        converts intervals in breaks format to a dictionary of kwargs to
        specific to the format expected by the IntervalIndex/Index constructors
        """
        if is_unsigned_integer_dtype(breaks):
            pytest.skip(f"{breaks.dtype} not relevant for class constructor tests")

        if len(breaks) == 0:
            return {"data": breaks}

        ivs = [
            pd.Interval(left, right, closed) if pd.notna(left) else left
            for left, right in pairwise(breaks)
        ]

        if isinstance(breaks, list):
            return {"data": ivs}
        elif isinstance(getattr(breaks, "dtype", None), pd.CategoricalDtype):
            return {"data": breaks._constructor(ivs)}
        return {"data": np.array(ivs, dtype=object)}

    def test_generic_errors(self, constructor):
        """
        override the base class implementation since errors are handled
        differently; checks unnecessary since caught at the Interval level
        """

    def test_constructor_string(self):
        # GH23013
        # When forming the interval from breaks,
        # the interval of strings is already forbidden.
        pass

    @pytest.mark.parametrize(
        "klass",
        [pd.IntervalIndex, partial(pd.Index, dtype="interval")],
        ids=["IntervalIndex", "Index"],
    )
    def test_constructor_errors(self, klass):
        # mismatched closed within intervals with no constructor override
        ivs = [pd.Interval(0, 1, closed="right"), pd.Interval(2, 3, closed="left")]
        msg = "intervals must all be closed on the same side"
        with pytest.raises(ValueError, match=msg):
            klass(ivs)

        # scalar
        msg = (
            r"(IntervalIndex|Index)\(...\) must be called with a collection of "
            "some kind, 5 was passed"
        )
        with pytest.raises(TypeError, match=msg):
            klass(5)

        # not an interval; dtype depends on 32bit/windows builds
        msg = "type <class 'numpy.int(32|64)'> with value 0 is not an interval"
        with pytest.raises(TypeError, match=msg):
            klass([0, 1])

    def test_constructor_error_preserves_dtype_name(self):
        msg = "data type 'IntervalArray' not understood"
        with pytest.raises(TypeError, match=re.escape(msg)):
            pd.IntervalIndex([pd.Interval(0, 1)], dtype="IntervalArray")

    @pytest.mark.parametrize(
        "data, closed",
        [
            ([], "both"),
            ([np.nan, np.nan], "neither"),
            (
                [
                    pd.Interval(0, 3, closed="neither"),
                    pd.Interval(2, 5, closed="neither"),
                ],
                "left",
            ),
            (
                [pd.Interval(0, 3, closed="left"), pd.Interval(2, 5, closed="right")],
                "neither",
            ),
            (pd.IntervalIndex.from_breaks(range(5), closed="both"), "right"),
        ],
    )
    def test_override_inferred_closed(self, constructor, data, closed):
        # GH 19370
        if isinstance(data, pd.IntervalIndex):
            tuples = data.to_tuples()
        else:
            tuples = [(iv.left, iv.right) if pd.notna(iv) else iv for iv in data]
        expected = pd.IntervalIndex.from_tuples(tuples, closed=closed)
        result = constructor(data, closed=closed)
        tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize(
        "values_constructor", [list, np.array, pd.IntervalIndex, IntervalArray]
    )
    def test_index_object_dtype(self, values_constructor):
        # Index(intervals, dtype=object) is an Index (not an IntervalIndex)
        intervals = [pd.Interval(0, 1), pd.Interval(1, 2), pd.Interval(2, 3)]
        values = values_constructor(intervals)
        result = pd.Index(values, dtype=object)

        assert type(result) is pd.Index
        tm.assert_numpy_array_equal(result.values, np.array(values))

    def test_index_mixed_closed(self):
        # GH27172
        intervals = [
            pd.Interval(0, 1, closed="left"),
            pd.Interval(1, 2, closed="right"),
            pd.Interval(2, 3, closed="neither"),
            pd.Interval(3, 4, closed="both"),
        ]
        result = pd.Index(intervals)
        expected = pd.Index(intervals, dtype=object)
        tm.assert_index_equal(result, expected)


@pytest.mark.parametrize("timezone", ["UTC", "America/Los_Angeles", "GMT"])
def test_interval_index_subtype(timezone, inclusive_endpoints_fixture):
    # GH#46999
    dates = pd.date_range("2022", periods=3, tz=timezone, unit="ns")
    dtype = f"interval[datetime64[ns, {timezone}], {inclusive_endpoints_fixture}]"
    result = pd.IntervalIndex.from_arrays(
        ["2022-01-01", "2022-01-02"],
        ["2022-01-02", "2022-01-03"],
        closed=inclusive_endpoints_fixture,
        dtype=dtype,
    )
    expected = pd.IntervalIndex.from_arrays(
        dates[:-1], dates[1:], closed=inclusive_endpoints_fixture
    )
    tm.assert_index_equal(result, expected)


def test_dtype_closed_mismatch():
    # GH#38394 closed specified in both dtype and IntervalIndex constructor

    dtype = IntervalDtype(np.int64, "left")

    msg = "closed keyword does not match dtype.closed"
    with pytest.raises(ValueError, match=msg):
        pd.IntervalIndex([], dtype=dtype, closed="neither")

    with pytest.raises(ValueError, match=msg):
        IntervalArray([], dtype=dtype, closed="neither")


@pytest.mark.parametrize(
    "dtype",
    ["Float64", pytest.param("float64[pyarrow]", marks=td.skip_if_no("pyarrow"))],
)
def test_ea_dtype(dtype):
    # GH#56765
    bins = [(0.0, 0.4), (0.4, 0.6)]
    interval_dtype = IntervalDtype(subtype=dtype, closed="left")
    result = pd.IntervalIndex.from_tuples(bins, closed="left", dtype=interval_dtype)
    assert result.dtype == interval_dtype
    expected = pd.IntervalIndex.from_tuples(bins, closed="left").astype(interval_dtype)
    tm.assert_index_equal(result, expected)


def test_left_gt_right_message():
    # GH#66807 the message points at the offending intervals, with positions
    #  relative to the full arrays, not to the non-NA subset
    left = [np.nan, 5, 7, 1]
    right = [np.nan, 2, 3, 4]
    msg = re.escape(
        "left side of interval must be <= right side; offending intervals "
        "(position: interval): 1: (5.0, 2.0), 2: (7.0, 3.0)"
    )
    with pytest.raises(ValueError, match=msg):
        pd.IntervalIndex.from_arrays(left, right)


def test_left_gt_right_message_truncated():
    # GH#66807 at most 5 offenders are shown
    breaks = range(10, -1, -1)
    msg = re.escape(
        "left side of interval must be <= right side; offending intervals "
        "(position: interval): 0: (10, 9), 1: (9, 8), 2: (8, 7), 3: (7, 6), "
        "4: (6, 5), ... (5 more)"
    )
    with pytest.raises(ValueError, match=msg):
        pd.IntervalIndex.from_breaks(breaks)


@pytest.mark.parametrize("method", ["constructor", "astype"])
@pytest.mark.parametrize(
    "values, subtype",
    [
        (pd.RangeIndex(0), "int64"),
        (pd.Index([], dtype="Int64"), "int64"),
        (pd.Index([], dtype="Float64"), "float64"),
        (pd.Index([pd.NA, pd.NA], dtype="Int64"), "float64"),
    ],
)
def test_constructor_non_interval_empty_or_na(values, subtype, method):
    # GH#68343
    if method == "constructor":
        result = pd.IntervalIndex(values)
    else:
        result = values.astype("interval")
    expected = pd.IntervalIndex(
        [np.nan] * len(values), dtype=f"interval[{subtype}, right]"
    )
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize("method", ["constructor", "astype"])
@pytest.mark.parametrize(
    "values",
    [
        pd.RangeIndex(2, 4),
        pd.Index([2, 3], dtype="Int64"),
        pd.Index(["a"], dtype="string"),
    ],
)
def test_constructor_non_interval_raises(values, method):
    # GH#68343
    with pytest.raises(TypeError, match="is not an interval"):
        if method == "constructor":
            pd.IntervalIndex(values)
        else:
            values.astype("interval")
