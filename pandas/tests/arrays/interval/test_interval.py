import re

import numpy as np
import pytest

import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays import IntervalArray


@pytest.fixture(
    params=[
        (pd.Index([0, 2, 4]), pd.Index([1, 3, 5])),
        (pd.Index([0.0, 1.0, 2.0]), pd.Index([1.0, 2.0, 3.0])),
        (
            pd.timedelta_range("0 days", periods=3),
            pd.timedelta_range("1 day", periods=3),
        ),
        (pd.date_range("20170101", periods=3), pd.date_range("20170102", periods=3)),
        (
            pd.date_range("20170101", periods=3, tz="America/New_York"),
            pd.date_range("20170102", periods=3, tz="America/New_York"),
        ),
    ],
    ids=lambda x: str(x[0].dtype),
)
def left_right_dtypes(request):
    """
    Fixture for building an IntervalArray from various dtypes
    """
    return request.param


class TestAttributes:
    @pytest.mark.parametrize(
        "left, right",
        [
            (0, 1),
            (pd.Timedelta("0 days"), pd.Timedelta("1 day")),
            (pd.Timestamp("2018-01-01"), pd.Timestamp("2018-01-02")),
            (
                pd.Timestamp("2018-01-01", tz="America/New_York"),
                pd.Timestamp("2018-01-02", tz="America/New_York"),
            ),
        ],
    )
    @pytest.mark.parametrize("constructor", [IntervalArray, pd.IntervalIndex])
    def test_is_empty(self, constructor, left, right, closed):
        # GH27219
        tuples = [(left, left), (left, right), np.nan]
        expected = np.array([closed != "both", False, False])
        result = constructor.from_tuples(tuples, closed=closed).is_empty
        tm.assert_numpy_array_equal(result, expected)


class TestMethods:
    def test_set_closed(self, closed, other_closed):
        # GH 21670
        array = IntervalArray.from_breaks(range(10), closed=closed)
        result = array.set_closed(other_closed)
        expected = IntervalArray.from_breaks(range(10), closed=other_closed)
        tm.assert_extension_array_equal(result, expected)

    @pytest.mark.parametrize(
        "other",
        [
            pd.Interval(0, 1, closed="right"),
            IntervalArray.from_breaks([1, 2, 3, 4], closed="right"),
        ],
    )
    def test_where_raises(self, other):
        # GH#45768 The IntervalArray methods raises; the Series method coerces
        ser = pd.Series(IntervalArray.from_breaks([1, 2, 3, 4], closed="left"))
        mask = np.array([True, False, True])
        match = "'value.closed' is 'right', expected 'left'."
        with pytest.raises(ValueError, match=match):
            ser.array._where(mask, other)

        res = ser.where(mask, other=other)
        expected = ser.astype(object).where(mask, other)
        tm.assert_series_equal(res, expected)

    def test_shift(self):
        # https://github.com/pandas-dev/pandas/issues/31495, GH#22428, GH#31502
        a = IntervalArray.from_breaks([1, 2, 3])
        result = a.shift()
        # int -> float
        expected = IntervalArray.from_tuples([(np.nan, np.nan), (1.0, 2.0)])
        tm.assert_interval_array_equal(result, expected)

        msg = "Value should be an 'Interval' or missing value, got 'NaTType'"
        with pytest.raises(TypeError, match=msg):
            a.shift(1, fill_value=pd.NaT)

    def test_shift_datetime(self):
        # GH#31502, GH#31504
        a = IntervalArray.from_breaks(pd.date_range("2000", periods=4))
        result = a.shift(2)
        expected = a.take([-1, -1, 0], allow_fill=True)
        tm.assert_interval_array_equal(result, expected)
        # expected is shift's own implementation, so pin the NA positions too
        assert result.isna().tolist() == [True, True, False]

        result = a.shift(-1)
        expected = a.take([1, 2, -1], allow_fill=True)
        tm.assert_interval_array_equal(result, expected)
        assert result.isna().tolist() == [False, False, True]

        msg = "Value should be an 'Interval' or missing value, got 'timedelta64'"
        with pytest.raises(TypeError, match=msg):
            a.shift(1, fill_value=np.timedelta64("NaT", "ns"))

    @pytest.mark.parametrize(
        "breaks",
        [
            pd.date_range("2020", periods=3, tz="Europe/Brussels"),
            pd.timedelta_range("1 day", periods=3),
            np.array([1, 2, 3], dtype="float32"),
        ],
        ids=["dt64tz", "td64", "float32"],
    )
    def test_shift_retains_subtype(self, breaks):
        # GH#69922
        arr = IntervalArray.from_breaks(breaks)
        assert arr.dtype.subtype == breaks.dtype

        result = arr.shift(1)

        assert result.dtype == arr.dtype
        assert result.isna()[0]
        tm.assert_interval_array_equal(result[1:], arr[:-1])

        # an all-NA result has no surviving value to re-infer the subtype from
        assert arr.shift(len(arr)).dtype == arr.dtype

    def test_unique_with_negatives(self):
        # GH#61917
        idx_pos = pd.IntervalIndex.from_tuples(
            [(3, 4), (3, 4), (2, 3), (2, 3), (1, 2), (1, 2)]
        )
        result = idx_pos.unique()
        expected = pd.IntervalIndex.from_tuples([(3, 4), (2, 3), (1, 2)])
        tm.assert_index_equal(result, expected)

        idx_neg = pd.IntervalIndex.from_tuples(
            [(-4, -3), (-4, -3), (-3, -2), (-3, -2), (-2, -1), (-2, -1)]
        )
        result = idx_neg.unique()
        expected = pd.IntervalIndex.from_tuples([(-4, -3), (-3, -2), (-2, -1)])
        tm.assert_index_equal(result, expected)

        idx_mix = pd.IntervalIndex.from_tuples(
            [(1, 2), (0, 1), (-1, 0), (-2, -1), (-3, -2), (-3, -2)]
        )
        result = idx_mix.unique()
        expected = pd.IntervalIndex.from_tuples(
            [(1, 2), (0, 1), (-1, 0), (-2, -1), (-3, -2)]
        )
        tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize(
        "data",
        [
            [pd.Interval(-np.inf, 0), pd.Interval(-np.inf, 1)],
            [pd.Interval(0, np.inf), pd.Interval(1, np.inf)],
        ],
    )
    def test_unique_with_infinty(self, data):
        # https://github.com/pandas-dev/pandas/issues/63218
        s = pd.Series(data)
        tm.assert_interval_array_equal(s.unique(), s.array)
        assert s.nunique() == 2
        tm.assert_series_equal(s.drop_duplicates(), s)


class TestSetitem:
    def test_set_na(self, left_right_dtypes):
        left, right = left_right_dtypes
        result = IntervalArray.from_arrays(left, right, copy=True)

        if result.dtype.subtype.kind not in ["m", "M"]:
            msg = re.escape(
                f"Invalid value for dtype '{result.dtype}'. Value should be an "
                "'Interval' or missing value, got 'NaTType' instead."
            )
            with pytest.raises(TypeError, match=f"^{msg}$"):
                result[0] = pd.NaT
        if result.dtype.subtype.kind in ["i", "u"]:
            msg = "Cannot set float NaN to integer-backed IntervalArray"
            # GH#45484 TypeError, not ValueError, matches what we get with
            # non-NA un-holdable value.
            with pytest.raises(TypeError, match=msg):
                result[0] = np.nan
            return

        result[0] = np.nan

        expected_left = pd.Index([left._na_value, *list(left[1:])])
        expected_right = pd.Index([right._na_value, *list(right[1:])])
        expected = IntervalArray.from_arrays(expected_left, expected_right)

        tm.assert_extension_array_equal(result, expected)

    def test_set_nan_masked_subtype_distinguish_nan_and_na(self):
        # GH#71870 NaN marks a missing interval whatever the dtype of the endpoints
        with pd.option_context("future.distinguish_nan_and_na", True):
            arr = IntervalArray.from_arrays(
                pd.array([0.0, 1.0], dtype="Float64"),
                pd.array([1.0, 2.0], dtype="Float64"),
            )
            arr[0] = np.nan
            assert arr.isna().tolist() == [True, False]

    @pytest.mark.parametrize(
        "dtype",
        [
            "Float64",
            "Int64",
            pytest.param("float64[pyarrow]", marks=td.skip_if_no("pyarrow")),
            pytest.param("int64[pyarrow]", marks=td.skip_if_no("pyarrow")),
        ],
    )
    @pytest.mark.parametrize(
        "value, expected",
        [([np.nan], [True, False]), ([pd.Interval(0, 1), None], [False, True])],
    )
    def test_set_listlike_nan_masked_subtype_distinguish_nan_and_na(
        self, dtype, value, expected
    ):
        # follow-up to GH#71870: Float64 stored NaN endpoints, Int64 raised
        with pd.option_context("future.distinguish_nan_and_na", True):
            arr = IntervalArray.from_arrays(
                pd.array([0, 1], dtype=dtype), pd.array([1, 2], dtype=dtype)
            )
            arr[list(range(len(value)))] = value
            assert arr.isna().tolist() == expected

    def test_setitem_mismatched_closed(self):
        arr = IntervalArray.from_breaks(range(4))
        orig = arr.copy()
        other = arr.set_closed("both")

        msg = "'value.closed' is 'both', expected 'right'"
        with pytest.raises(ValueError, match=msg):
            arr[0] = other[0]
        with pytest.raises(ValueError, match=msg):
            arr[:1] = other[:1]
        with pytest.raises(ValueError, match=msg):
            arr[:0] = other[:0]
        with pytest.raises(ValueError, match=msg):
            arr[:] = other[::-1]
        with pytest.raises(ValueError, match=msg):
            arr[:] = list(other[::-1])
        with pytest.raises(ValueError, match=msg):
            arr[:] = other[::-1].astype(object)
        with pytest.raises(ValueError, match=msg):
            arr[:] = other[::-1].astype("category")

        # empty list should be no-op
        arr[:0] = []
        tm.assert_interval_array_equal(arr, orig)


class TestReductions:
    def test_min_max_invalid_axis(self, left_right_dtypes):
        left, right = left_right_dtypes
        arr = IntervalArray.from_arrays(left, right)

        msg = "`axis` must be less than the number of dimensions"
        for axis in [-2, 1]:
            with pytest.raises(ValueError, match=msg):
                arr.min(axis=axis)
            with pytest.raises(ValueError, match=msg):
                arr.max(axis=axis)

        msg = "'>=' not supported between"
        with pytest.raises(TypeError, match=msg):
            arr.min(axis="foo")
        with pytest.raises(TypeError, match=msg):
            arr.max(axis="foo")

    def test_min_max(self, left_right_dtypes, index_or_series_or_array):
        # GH#44746
        left, right = left_right_dtypes
        arr = IntervalArray.from_arrays(left, right)

        # The expected results below are only valid if monotonic
        assert left.is_monotonic_increasing
        assert pd.Index(arr).is_monotonic_increasing

        MIN = arr[0]
        MAX = arr[-1]

        indexer = np.arange(len(arr))
        np.random.default_rng(2).shuffle(indexer)
        arr = arr.take(indexer)

        arr_na = arr.insert(2, np.nan)

        arr = index_or_series_or_array(arr)
        arr_na = index_or_series_or_array(arr_na)

        for skipna in [True, False]:
            res = arr.min(skipna=skipna)
            assert res == MIN
            assert type(res) == type(MIN)

            res = arr.max(skipna=skipna)
            assert res == MAX
            assert type(res) == type(MAX)

        res = arr_na.min(skipna=False)
        assert np.isnan(res)
        res = arr_na.max(skipna=False)
        assert np.isnan(res)

        for kws in [{"skipna": True}, {}]:
            res = arr_na.min(**kws)
            assert res == MIN
            assert type(res) == type(MIN)
            res = arr_na.max(**kws)
            assert res == MAX
            assert type(res) == type(MAX)

    @pytest.mark.parametrize("method", ["min", "max"])
    @pytest.mark.parametrize("skipna", [True, False])
    def test_min_max_all_na(self, method, skipna):
        # GH#72547
        arr = pd.array([np.nan, np.nan], dtype="interval[float64, right]")
        result = getattr(arr, method)(skipna=skipna)
        assert np.isnan(result)


def test_fillna_non_scalar_raises():
    arr = IntervalArray.from_tuples([None, (0, 1)])
    msg = re.escape(
        "Invalid value for dtype 'interval[float64, right]'. Value should be an "
        "'Interval' or missing value (or array of those)."
    )
    with pytest.raises(TypeError, match=msg):
        arr.fillna([1, 1])


def test_setitem_incompatible_subtype_raises():
    # GH#60218
    arr = IntervalArray.from_breaks([0, 1, 2])
    msg = re.escape(
        "Invalid value '(0, 5.5]' for dtype 'interval[int64, right]'. Value should "
        "be an 'Interval' with a compatible subtype, got endpoint '5.5' instead."
    )
    with pytest.raises(TypeError, match=msg):
        arr[0] = pd.Interval(0, 5.5)

    msg = re.escape(f"got endpoint '{2**70}' instead.")
    with pytest.raises(TypeError, match=msg):
        arr[0] = pd.Interval(0, 2**70)

    msg = re.escape(
        "Invalid value for dtype 'interval[int64, right]'. Value should be intervals "
        "with a compatible subtype, got 'interval[float64, right]' instead."
    )
    with pytest.raises(TypeError, match=msg):
        arr[:1] = [pd.Interval(0.5, 1.5)]

    msg = "Cannot set float NaN to integer-backed IntervalArray"
    with pytest.raises(TypeError, match=msg):
        arr[:2] = [pd.Interval(0, 1), None]

    # the missing entry is not the only problem, so don't blame it
    msg = re.escape(
        "Invalid value for dtype 'interval[int64, right]'. Value should be intervals "
        "with a compatible subtype, got 'interval[datetime64[us], right]' instead."
    )
    with pytest.raises(TypeError, match=msg):
        arr[:2] = [pd.Interval(pd.Timestamp("2020"), pd.Timestamp("2021")), None]
    with pytest.raises(TypeError, match=re.escape("got 'interval[float64, right]'")):
        arr[:2] = [pd.Interval(0.5, 1.5), None]


@pytest.mark.parametrize(
    "breaks",
    [pd.date_range("2020", periods=3), pd.timedelta_range(0, periods=3)],
)
def test_setitem_incompatible_datetimelike_subtype_raises(breaks):
    # GH#60218
    arr = IntervalArray.from_breaks(breaks)
    msg = re.escape(
        f"Invalid value '(0, 1]' for dtype '{arr.dtype}'. Value should be an "
        "'Interval' with a compatible subtype, got endpoint '0' instead."
    )
    with pytest.raises(TypeError, match=f"^{msg}$"):
        arr[0] = pd.Interval(0, 1)


def test_setitem_tz_mismatch_keeps_message():
    arr = IntervalArray.from_breaks(pd.date_range("2020", periods=3))
    value = pd.Interval(pd.Timestamp("2020", tz="UTC"), pd.Timestamp("2021", tz="UTC"))
    with pytest.raises(TypeError, match="Cannot compare tz-naive and tz-aware"):
        arr[0] = value


def test_endpoint_dtype_mismatch_raises():
    # GH 66518
    msg = "category, object, and string subtypes are not supported for IntervalArray"
    with pytest.raises(TypeError, match=msg):
        IntervalArray([pd.Interval(0, 2**64)])


@pytest.mark.parametrize("dtype", [np.float32, np.int32, np.uint32])
@pytest.mark.parametrize("constructor", [IntervalArray, pd.IntervalIndex])
def test_sub64bit_dtype_preserved(constructor, dtype):
    # GH#45412
    left = np.array([0, 1, 2], dtype=dtype)
    right = np.array([1, 2, 3], dtype=dtype)
    result = constructor.from_arrays(left, right)
    assert result.dtype.subtype == dtype
    assert result.left.dtype == dtype
    assert result.right.dtype == dtype


def test_concat_empty_datetimetz_subtype():
    # GH#64297 an empty result has no value left to re-infer the subtype from
    arr = IntervalArray.from_breaks(pd.date_range("2020", periods=1, tz="UTC"))
    assert len(arr) == 0

    result = pd.concat([pd.Series(arr), pd.Series(arr)], ignore_index=True)

    tm.assert_series_equal(result, pd.Series(arr))


@pytest.mark.parametrize("subtype", ["Int64", "Float64"])
def test_concat_retains_masked_subtype(subtype):
    # GH#64297
    arr = IntervalArray.from_breaks(pd.array([1, 2, 3], dtype=subtype))
    assert arr.dtype.subtype == subtype

    result = pd.concat([pd.Series(arr), pd.Series(arr)], ignore_index=True)

    expected = pd.Series(
        IntervalArray.from_arrays(
            pd.array([1, 2, 1, 2], dtype=subtype),
            pd.array([2, 3, 2, 3], dtype=subtype),
        )
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "dtype, left, right, mid",
    [
        (np.int8, 100, 120, 110.0),
        (np.int8, -128, -100, -114.0),
        (np.int64, 2**63 - 2, 2**63 - 1, 2.0**63),
        (np.int64, 10, 2**63 - 1, 2.0**62),
        (np.uint64, 2**64 - 2, 2**64 - 1, 2.0**64),
        (np.float64, 1e308, 1.5e308, 1.25e308),
    ],
)
@pytest.mark.parametrize("constructor", [IntervalArray, pd.IntervalIndex])
def test_mid_no_overflow(constructor, dtype, left, right, mid):
    # GH#25499
    obj = constructor.from_arrays(
        np.array([left], dtype=dtype), np.array([right], dtype=dtype)
    )
    tm.assert_index_equal(obj.mid, pd.Index([mid]))


@pytest.mark.parametrize(
    "dtype, left, right, mid",
    [
        # 0.5 * left + 0.5 * right would round each endpoint before adding
        (np.int64, -(2**63), 2**63 - 1, -0.5),
        (np.int64, 1600032392344190824, 1630902435275821611, 1.6154674138100063e18),
        (np.uint64, 2**62 + 513, 2**63 + 1025, 2.0**62 + 2.0**61 + 1024),
        (
            np.float64,
            2.225073858507202e-308,
            2.225073858507202e-308,
            2.225073858507202e-308,
        ),
        # left + 0.5 * (right - left) would round differently, overflow, or give nan
        (np.float64, 0.1, 0.7, 0.39999999999999997),
        (np.float64, -1e308, 1e308, 0.0),
        (np.float64, np.inf, np.inf, np.inf),
    ],
)
@pytest.mark.parametrize("constructor", [IntervalArray, pd.IntervalIndex])
def test_mid_correctly_rounded(constructor, dtype, left, right, mid):
    # GH#25499
    obj = constructor.from_arrays(
        np.array([left], dtype=dtype), np.array([right], dtype=dtype)
    )
    tm.assert_index_equal(obj.mid, pd.Index([mid]))


@pytest.mark.parametrize("constructor", [IntervalArray, pd.IntervalIndex])
def test_mid_timedelta_odd_nanoseconds(constructor):
    # halving each endpoint before adding would truncate twice
    obj = constructor.from_arrays(
        pd.to_timedelta([1, 1], unit="ns"), pd.to_timedelta([1, 3], unit="ns")
    )
    tm.assert_index_equal(obj.mid, pd.to_timedelta([1, 2], unit="ns"))


@pytest.mark.parametrize(
    "dtype, left, right, mid, mid_dtype",
    [
        ("Int8", [100, None, 1], [120, None, 3], [110.0, None, 2.0], "Float64"),
        # sum fits, but each endpoint alone rounds in float64
        ("Int64", [-(2**63), None], [2**63 - 1, None], [-0.5, None], "Float64"),
        pytest.param(
            "float64[pyarrow]",
            [1e308, None],
            [1.5e308, None],
            [1.25e308, None],
            "float64[pyarrow]",
            marks=td.skip_if_no("pyarrow"),
        ),
        # opposite-sign endpoints whose sum fits
        pytest.param(
            "int64[pyarrow]",
            [-(2**60)],
            [2**60 + 10],
            [5.0],
            "float64[pyarrow]",
            marks=td.skip_if_no("pyarrow"),
        ),
    ],
)
def test_mid_no_overflow_ea(dtype, left, right, mid, mid_dtype):
    # GH#25499
    arr = IntervalArray.from_arrays(
        pd.array(left, dtype=dtype), pd.array(right, dtype=dtype)
    )
    tm.assert_index_equal(arr.mid, pd.Index(pd.array(mid, dtype=mid_dtype)))
