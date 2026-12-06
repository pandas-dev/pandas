import operator

import numpy as np
import pytest

from pandas.core.dtypes.common import is_list_like

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays import (
    BooleanArray,
    IntervalArray,
)
from pandas.tests.arithmetic.common import get_upcast_box


@pytest.fixture(
    params=[
        (pd.Index([0, 2, 4, 4]), pd.Index([1, 3, 5, 8])),
        (pd.Index([0.0, 1.0, 2.0, np.nan]), pd.Index([1.0, 2.0, 3.0, np.nan])),
        (
            pd.timedelta_range("0 days", periods=3).insert(3, pd.NaT),
            pd.timedelta_range("1 day", periods=3).insert(3, pd.NaT),
        ),
        (
            pd.date_range("20170101", periods=3).insert(3, pd.NaT),
            pd.date_range("20170102", periods=3).insert(3, pd.NaT),
        ),
        (
            pd.date_range("20170101", periods=3, tz="America/New_York").insert(
                3, pd.NaT
            ),
            pd.date_range("20170102", periods=3, tz="America/New_York").insert(
                3, pd.NaT
            ),
        ),
    ],
    ids=lambda x: str(x[0].dtype),
)
def left_right_dtypes(request):
    """
    Fixture for building an IntervalArray from various dtypes
    """
    return request.param


@pytest.fixture
def interval_array(left_right_dtypes):
    """
    Fixture to generate an IntervalArray of various dtypes containing NA if possible
    """
    left, right = left_right_dtypes
    return IntervalArray.from_arrays(left, right)


def create_categorical_intervals(left, right, closed="right"):
    return pd.Categorical(pd.IntervalIndex.from_arrays(left, right, closed))


def create_series_intervals(left, right, closed="right"):
    return pd.Series(IntervalArray.from_arrays(left, right, closed))


def create_series_categorical_intervals(left, right, closed="right"):
    return pd.Series(pd.Categorical(pd.IntervalIndex.from_arrays(left, right, closed)))


class TestComparison:
    @pytest.fixture(params=[operator.eq, operator.ne])
    def op(self, request):
        return request.param

    @pytest.fixture(
        params=[
            IntervalArray.from_arrays,
            pd.IntervalIndex.from_arrays,
            create_categorical_intervals,
            create_series_intervals,
            create_series_categorical_intervals,
        ],
        ids=[
            "IntervalArray",
            "IntervalIndex",
            "Categorical[Interval]",
            "Series[Interval]",
            "Series[Categorical[Interval]]",
        ],
    )
    def interval_constructor(self, request):
        """
        Fixture for all pandas native interval constructors.
        To be used as the LHS of IntervalArray comparisons.
        """
        return request.param

    def elementwise_comparison(self, op, interval_array, other):
        """
        Helper that performs elementwise comparisons between `array` and `other`
        """
        other = other if is_list_like(other) else [other] * len(interval_array)
        expected = np.array(
            [op(x, y) for x, y in zip(interval_array, other, strict=True)]
        )
        if isinstance(other, pd.Series):
            return pd.Series(expected, index=other.index)
        return expected

    def test_compare_scalar_interval(self, op, interval_array, box_with_array):
        obj = tm.box_expected(interval_array, box_with_array)

        # matches first interval
        other = interval_array[0]
        xbox = get_upcast_box(obj, other, is_cmp=True)
        result = op(obj, other)
        expected = self.elementwise_comparison(op, interval_array, other)
        expected = tm.box_expected(expected, xbox)
        tm.assert_equal(result, expected)

        # matches on a single endpoint but not both
        other = pd.Interval(interval_array.left[0], interval_array.right[1])
        result = op(obj, other)
        expected = self.elementwise_comparison(op, interval_array, other)
        expected = tm.box_expected(expected, xbox)
        tm.assert_equal(result, expected)

    def test_compare_scalar_interval_mixed_closed(
        self, op, closed, other_closed, box_with_array
    ):
        interval_array = IntervalArray.from_arrays(range(2), range(1, 3), closed=closed)
        other = pd.Interval(0, 1, closed=other_closed)

        obj = tm.box_expected(interval_array, box_with_array)
        xbox = get_upcast_box(obj, other, is_cmp=True)

        result = op(obj, other)
        expected = self.elementwise_comparison(op, interval_array, other)
        expected = tm.box_expected(expected, xbox)
        tm.assert_equal(result, expected)

    def test_compare_scalar_na(self, op, interval_array, nulls_fixture, box_with_array):
        box = box_with_array
        obj = tm.box_expected(interval_array, box)
        result = op(obj, nulls_fixture)

        if nulls_fixture is pd.NA:
            # GH#31882
            exp = np.ones(interval_array.shape, dtype=bool)
            expected = BooleanArray(exp, exp)
        else:
            expected = self.elementwise_comparison(op, interval_array, nulls_fixture)

        if not (box is pd.Index and nulls_fixture is pd.NA):
            # don't cast expected from BooleanArray to ndarray[object]
            xbox = get_upcast_box(obj, nulls_fixture, True)
            expected = tm.box_expected(expected, xbox)

        tm.assert_equal(result, expected)

        rev = op(nulls_fixture, obj)
        tm.assert_equal(rev, expected)

    @pytest.mark.parametrize(
        "other",
        [
            0,
            1.0,
            True,
            "foo",
            pd.Timestamp("2017-01-01"),
            pd.Timestamp("2017-01-01", tz="America/New_York"),
            pd.Timedelta("0 days"),
            pd.Period("2017-01-01", "D"),
        ],
    )
    def test_compare_scalar_other(self, op, interval_array, other, box_with_array):
        obj = tm.box_expected(interval_array, box_with_array)
        xbox = get_upcast_box(obj, other, is_cmp=True)

        result = op(obj, other)
        expected = self.elementwise_comparison(op, interval_array, other)
        expected = tm.box_expected(expected, xbox)
        tm.assert_equal(result, expected)

    def test_compare_list_like_interval(self, op, interval_array, interval_constructor):
        # same endpoints
        other = interval_constructor(interval_array.left, interval_array.right)
        result = op(interval_array, other)
        expected = self.elementwise_comparison(op, interval_array, other)
        tm.assert_equal(result, expected)

        # different endpoints
        other = interval_constructor(
            interval_array.left[::-1], interval_array.right[::-1]
        )
        result = op(interval_array, other)
        expected = self.elementwise_comparison(op, interval_array, other)
        tm.assert_equal(result, expected)

        # all nan endpoints
        other = interval_constructor([np.nan] * 4, [np.nan] * 4)
        result = op(interval_array, other)
        expected = self.elementwise_comparison(op, interval_array, other)
        tm.assert_equal(result, expected)

    def test_compare_list_like_interval_mixed_closed(
        self, op, interval_constructor, closed, other_closed
    ):
        interval_array = IntervalArray.from_arrays(range(2), range(1, 3), closed=closed)
        other = interval_constructor(range(2), range(1, 3), closed=other_closed)

        result = op(interval_array, other)
        expected = self.elementwise_comparison(op, interval_array, other)
        tm.assert_equal(result, expected)

    @pytest.mark.parametrize(
        "other",
        [
            [
                pd.Interval(0, 1),
                pd.Interval(pd.Timedelta("1 day"), pd.Timedelta("2 days")),
                pd.Interval(4, 5, "both"),
                pd.Interval(10, 20, "neither"),
            ],
            [0, 1.5, pd.Timestamp("20170103"), np.nan],
            [
                pd.Timestamp("20170102", tz="America/New_York"),
                pd.Timedelta("2 days"),
                "baz",
                pd.NaT,
            ],
        ],
    )
    def test_compare_list_like_object(self, op, interval_array, other):
        result = op(interval_array, other)
        expected = self.elementwise_comparison(op, interval_array, other)
        tm.assert_numpy_array_equal(result, expected)

    def test_compare_list_like_nan(self, op, interval_array, nulls_fixture):
        other = [nulls_fixture] * 4
        result = op(interval_array, other)
        expected = self.elementwise_comparison(op, interval_array, other)

        tm.assert_equal(result, expected)

    @pytest.mark.parametrize(
        "other",
        [
            np.arange(4, dtype="int64"),
            np.arange(4, dtype="float64"),
            pd.date_range("2017-01-01", periods=4),
            pd.date_range("2017-01-01", periods=4, tz="America/New_York"),
            pd.timedelta_range("0 days", periods=4),
            pd.period_range("2017-01-01", periods=4, freq="D"),
            pd.Categorical(list("abab")),
            pd.Categorical(pd.date_range("2017-01-01", periods=4)),
            pd.array(list("abcd")),
            pd.array(["foo", 3.14, None, object()], dtype=object),
        ],
        ids=lambda x: str(x.dtype),
    )
    def test_compare_list_like_other(self, op, interval_array, other):
        result = op(interval_array, other)
        expected = self.elementwise_comparison(op, interval_array, other)
        tm.assert_numpy_array_equal(result, expected)

    @pytest.mark.parametrize("length", [1, 3, 5])
    @pytest.mark.parametrize("other_constructor", [IntervalArray, list])
    def test_compare_length_mismatch_errors(self, op, other_constructor, length):
        interval_array = IntervalArray.from_arrays(range(4), range(1, 5))
        other = other_constructor([pd.Interval(0, 1)] * length)
        with pytest.raises(ValueError, match="Lengths must match to compare"):
            op(interval_array, other)

    @pytest.mark.parametrize("box", [pd.IntervalIndex, pd.Series])
    def test_compare_list_like_boxed_lhs(self, op, box):
        # Ensure IntervalIndex/Series correctly delegate list-like
        # comparisons to IntervalArray
        breaks = range(4)
        obj = box(pd.IntervalIndex.from_breaks(breaks))
        xbox = pd.Series if box is pd.Series else np.array

        other = IntervalArray.from_breaks(breaks)
        result = op(obj, other)
        expected = xbox(self.elementwise_comparison(op, obj, other))
        tm.assert_equal(result, expected)

        other = [obj[0], breaks[0], "foo"]
        result = op(obj, other)
        expected = xbox(self.elementwise_comparison(op, obj, other))
        tm.assert_equal(result, expected)

    @pytest.mark.parametrize("scalars", ["a", False, 1, 1.0, None])
    def test_comparison_operations(self, op, scalars, box_with_array):
        # GH#28981
        ser = pd.Series([pd.Interval(0, 1), pd.Interval(1, 2)], dtype="interval")
        obj = tm.box_expected(ser, box_with_array)
        xbox = get_upcast_box(obj, scalars, is_cmp=True)

        result = op(obj, scalars)
        expected = np.array([op is operator.ne] * 2)
        expected = tm.box_expected(expected, xbox)
        tm.assert_equal(result, expected)
