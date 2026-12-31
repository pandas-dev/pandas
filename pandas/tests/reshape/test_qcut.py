import os

import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm
from pandas.api.types import CategoricalDtype

from pandas.tseries.offsets import Day


def test_qcut():
    arr = np.random.default_rng(2).standard_normal(1000)

    # We store the bins as Index that have been
    # rounded to comparisons are a bit tricky.
    labels, _ = pd.qcut(arr, 4, retbins=True)
    ex_bins = np.quantile(arr, [0, 0.25, 0.5, 0.75, 1.0])

    result = labels.categories.left.values
    assert np.allclose(result, ex_bins[:-1], atol=1e-2)

    result = labels.categories.right.values
    assert np.allclose(result, ex_bins[1:], atol=1e-2)

    ex_levels = pd.cut(arr, ex_bins, include_lowest=True)
    tm.assert_categorical_equal(labels, ex_levels)


def test_qcut_bounds():
    arr = np.random.default_rng(2).standard_normal(1000)

    factor = pd.qcut(arr, 10, labels=False)
    assert len(np.unique(factor)) == 10


def test_qcut_specify_quantiles():
    arr = np.random.default_rng(2).standard_normal(100)
    factor = pd.qcut(arr, [0, 0.25, 0.5, 0.75, 1.0])

    expected = pd.qcut(arr, 4)
    tm.assert_categorical_equal(factor, expected)


@pytest.mark.parametrize("q", [0, -1, -3, True, False, 2.0, 0.5, "2", None])
def test_qcut_invalid_q(q):
    msg = "`q` should be a positive integer"
    with pytest.raises(ValueError, match=msg):
        pd.qcut([1, 2, 3, 4], q)


def test_qcut_all_bins_same():
    with pytest.raises(ValueError, match="edges.*unique"):
        pd.qcut([0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 3)


def test_qcut_include_lowest():
    values = np.arange(10)
    ii = pd.qcut(values, 4)

    ex_levels = pd.IntervalIndex(
        [
            pd.Interval(-0.001, 2.25),
            pd.Interval(2.25, 4.5),
            pd.Interval(4.5, 6.75),
            pd.Interval(6.75, 9),
        ]
    )
    tm.assert_index_equal(ii.categories, ex_levels)


def test_qcut_nas():
    arr = np.random.default_rng(2).standard_normal(100)
    arr[:20] = np.nan

    result = pd.qcut(arr, 4)
    assert pd.isna(result[:20]).all()


@pytest.mark.parametrize(
    "data,q,expected",
    [
        # only the upper edge is infinite
        (
            [1, 2, 3, 4, np.inf],
            2,
            [pd.Interval(0.999, 3.0), pd.Interval(3.0, np.inf)],
        ),
        # only the lower edge is infinite
        (
            [-np.inf, 1, 2, 3, 4],
            2,
            [pd.Interval(-np.inf, 2.0), pd.Interval(2.0, 4.0)],
        ),
        # both edges are infinite
        (
            [-np.inf, 1, 2, 3, 4, 5, np.inf],
            3,
            [
                pd.Interval(-np.inf, 2.0),
                pd.Interval(2.0, 4.0),
                pd.Interval(4.0, np.inf),
            ],
        ),
        # infinite values alongside missing ones
        (
            [1, 2, np.nan, 3, np.inf],
            2,
            [pd.Interval(0.999, 2.5), pd.Interval(2.5, np.inf)],
        ),
        # a single infinite value among finite ones
        (
            [*range(10), np.inf],
            2,
            [pd.Interval(-0.001, 5.0), pd.Interval(5.0, np.inf)],
        ),
    ],
)
def test_qcut_infinite_values(data, q, expected):
    # see gh-11113
    result = pd.qcut(data, q)
    tm.assert_index_equal(result.categories, pd.IntervalIndex(expected))


def test_qcut_only_infinite_values():
    # see gh-11113 an edge between -inf and inf resolves to inf, so the bins
    #  collapse the way they do for constant input
    with pytest.raises(ValueError, match="edges.*unique"):
        pd.qcut([-np.inf, np.inf], 2)

    result = pd.qcut([-np.inf, np.inf], 2, duplicates="drop")
    expected = pd.IntervalIndex([pd.Interval(-np.inf, np.inf)])
    tm.assert_index_equal(result.categories, expected)


@pytest.mark.parametrize("q", [[0, 0.8, 1], [0, 0.9, 1]])
def test_qcut_infinite_values_quantiles_in_the_tail(q):
    _, bins = pd.qcut([1, 2, 3, np.inf], q, retbins=True, duplicates="drop")
    tm.assert_numpy_array_equal(bins, np.array([1.0, np.inf]))

    with pytest.raises(ValueError, match="edges.*unique"):
        pd.qcut([1, 2, 3, np.inf], q)


def test_qcut_infinite_values_bins_are_monotonic():
    result, bins = pd.qcut(
        [0, 1, 2, 3, np.inf], 10, labels=False, retbins=True, duplicates="drop"
    )
    expected_bins = np.array([0.0, 0.4, 0.8, 1.2, 1.6, 2.0, 2.4, 2.8, np.inf])
    tm.assert_almost_equal(bins, expected_bins)
    assert (np.diff(bins) > 0).all()
    tm.assert_numpy_array_equal(result, np.array([0, 2, 4, 7, 7], dtype=result.dtype))


def test_qcut_index():
    result = pd.qcut([0, 2], 2)
    intervals = [pd.Interval(-0.001, 1), pd.Interval(1, 2)]

    expected = pd.Categorical(intervals, ordered=True)
    tm.assert_categorical_equal(result, expected)


def test_qcut_binning_issues(datapath):
    # see gh-1978, gh-1979
    cut_file = datapath(os.path.join("reshape", "data", "cut_data.csv"))
    arr = np.loadtxt(cut_file)
    result = pd.qcut(arr, 20)

    starts = result.categories.left
    ends = result.categories.right
    assert (starts < ends).all()
    assert (starts[1:] <= ends[:-1]).all()


def test_qcut_return_intervals():
    ser = pd.Series([0, 1, 2, 3, 4, 5, 6, 7, 8])
    res = pd.qcut(ser, [0, 0.333, 0.666, 1])

    exp_levels = np.array(
        [pd.Interval(-0.001, 2.664), pd.Interval(2.664, 5.328), pd.Interval(5.328, 8)]
    )
    exp = pd.Series(exp_levels.take([0, 0, 0, 1, 1, 1, 2, 2, 2])).astype(
        CategoricalDtype(ordered=True)
    )
    tm.assert_series_equal(res, exp)


@pytest.mark.parametrize("labels", ["foo", 1, True])
def test_qcut_incorrect_labels(labels):
    # GH 13318
    values = range(5)
    msg = "Bin labels must either be False, None or passed in as a list-like argument"
    with pytest.raises(ValueError, match=msg):
        pd.qcut(values, 4, labels=labels)


@pytest.mark.parametrize("labels", [["a", "b", "c"], list(range(3))])
def test_qcut_wrong_length_labels(labels):
    # GH 13318
    values = range(10)
    msg = "Bin labels must be one fewer than the number of bin edges"
    with pytest.raises(ValueError, match=msg):
        pd.qcut(values, 4, labels=labels)


@pytest.mark.parametrize(
    "labels, expected",
    [
        (["a", "b", "c"], ["a", "b", "c"]),
        (list(range(3)), [0, 1, 2]),
    ],
)
def test_qcut_list_like_labels(labels, expected):
    # GH 13318
    values = range(3)
    result = pd.qcut(values, 3, labels=labels)
    expected = pd.Categorical(expected, ordered=True)
    tm.assert_categorical_equal(result, expected)


@pytest.mark.parametrize(
    "kwargs,msg",
    [
        ({"duplicates": "drop"}, None),
        ({}, "Bin edges must be unique"),
        ({"duplicates": "raise"}, "Bin edges must be unique"),
        ({"duplicates": "foo"}, "invalid value for 'duplicates' parameter"),
    ],
)
def test_qcut_duplicates_bin(kwargs, msg):
    # see gh-7751
    values = [0, 0, 0, 0, 1, 2, 3]

    if msg is not None:
        with pytest.raises(ValueError, match=msg):
            pd.qcut(values, 3, **kwargs)
    else:
        result = pd.qcut(values, 3, **kwargs)
        expected = pd.IntervalIndex([pd.Interval(-0.001, 1), pd.Interval(1, 3)])
        tm.assert_index_equal(result.categories, expected)


@pytest.mark.parametrize(
    "data,start,end", [(9.0, 8.999, 9.0), (0.0, -0.001, 0.0), (-9.0, -9.001, -9.0)]
)
@pytest.mark.parametrize("length", [1, 2])
@pytest.mark.parametrize("labels", [None, False])
def test_single_quantile(data, start, end, length, labels):
    # see gh-15431
    ser = pd.Series([data] * length)
    result = pd.qcut(ser, 1, labels=labels)

    if labels is None:
        intervals = pd.IntervalIndex([pd.Interval(start, end)] * length, closed="right")
        expected = pd.Series(intervals).astype(CategoricalDtype(ordered=True))
    else:
        expected = pd.Series([0] * length, dtype=np.intp)

    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "ser",
    [
        pd.DatetimeIndex(["20180101", pd.NaT, "20180103"]),
        pd.TimedeltaIndex(["0 days", pd.NaT, "2 days"]),
    ],
    ids=lambda x: str(x.dtype),
)
def test_qcut_nat(ser, unit):
    # see gh-19768
    ser = pd.Series(ser)
    ser = ser.dt.as_unit(unit)
    td = pd.Timedelta(1, unit=unit).as_unit(unit)

    left = pd.Series([ser[0] - td, np.nan, ser[2] - Day()], dtype=ser.dtype)
    right = pd.Series([ser[2] - Day(), np.nan, ser[2]], dtype=ser.dtype)
    intervals = pd.IntervalIndex.from_arrays(left, right)
    expected = pd.Series(pd.Categorical(intervals, ordered=True))

    result = pd.qcut(ser, 2)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("bins", [3, np.linspace(0, 1, 4)])
def test_datetime_tz_qcut(bins):
    # see gh-19872
    tz = "America/New_York"
    ser = pd.Series(pd.date_range("20130101", periods=3, tz=tz, unit="ns"))

    result = pd.qcut(ser, bins)
    expected = pd.Series(
        pd.IntervalIndex(
            [
                pd.Interval(
                    pd.Timestamp("2012-12-31 23:59:59.999999999", tz=tz),
                    pd.Timestamp("2013-01-01 16:00:00", tz=tz),
                ),
                pd.Interval(
                    pd.Timestamp("2013-01-01 16:00:00", tz=tz),
                    pd.Timestamp("2013-01-02 08:00:00", tz=tz),
                ),
                pd.Interval(
                    pd.Timestamp("2013-01-02 08:00:00", tz=tz),
                    pd.Timestamp("2013-01-03 00:00:00", tz=tz),
                ),
            ]
        )
    ).astype(CategoricalDtype(ordered=True))
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "arg,expected_bins",
    [
        [
            pd.timedelta_range("1day", periods=3),
            pd.TimedeltaIndex(["1 days", "2 days", "3 days"]),
        ],
        [
            pd.date_range("20180101", periods=3),
            pd.DatetimeIndex(["2018-01-01", "2018-01-02", "2018-01-03"]),
        ],
    ],
)
def test_date_like_qcut_bins(arg, expected_bins, unit):
    # see gh-19891
    arg = arg.as_unit(unit)
    expected_bins = expected_bins.as_unit(unit)
    ser = pd.Series(arg)
    result, result_bins = pd.qcut(ser, 2, retbins=True)
    tm.assert_index_equal(result_bins, expected_bins)


@pytest.mark.parametrize("bins", [6, 7])
@pytest.mark.parametrize(
    "box, compare",
    [
        (pd.Series, tm.assert_series_equal),
        (np.array, tm.assert_categorical_equal),
        (list, tm.assert_equal),
    ],
)
def test_qcut_bool_coercion_to_int(bins, box, compare):
    # issue 20303
    data_expected = box([0, 1, 1, 0, 1] * 10)
    data_result = box([False, True, True, False, True] * 10)
    expected = pd.qcut(data_expected, bins, duplicates="drop")
    result = pd.qcut(data_result, bins, duplicates="drop")
    compare(result, expected)


@pytest.mark.parametrize("q", [2, 5, 10])
def test_qcut_nullable_integer(q, any_numeric_ea_dtype):
    arr = pd.array(np.arange(100), dtype=any_numeric_ea_dtype)
    arr[::2] = pd.NA

    result = pd.qcut(arr, q)
    expected = pd.qcut(arr.astype(float), q)

    tm.assert_categorical_equal(result, expected)


@pytest.mark.parametrize("scale", [1.0, 1 / 3, 17.0])
@pytest.mark.parametrize("q", [3, 7, 9])
@pytest.mark.parametrize("precision", [1, 3, 16])
def test_qcut_contains(scale, q, precision):
    # GH-59355
    arr = (scale * np.arange(q + 1)).round(precision)
    result = pd.qcut(arr, q, precision=precision)

    for value, bucket in zip(arr, result, strict=True):
        assert value in bucket


def test_qcut_positional_args_deprecated():
    # GH#72992
    msg = "all arguments of qcut except for the arguments 'x' and 'q'"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = pd.qcut([1, 2, 3, 4], 2, False)
    tm.assert_numpy_array_equal(result, np.array([0, 0, 1, 1]))


@pytest.mark.parametrize(
    "ser",
    [
        pd.Series(range(100), dtype="int64"),
        pd.Series(range(100), dtype="float64"),
        pd.Series(range(100), dtype="Int64"),
        pd.Series(pd.date_range("2000-01-01", periods=100, unit="ns")),
    ],
    ids=lambda x: str(x.dtype),
)
@pytest.mark.parametrize("q", [11, np.linspace(0, 1, 12)])
def test_qcut_edge_on_observation(ser, q):
    # GH#16585 99 * (3 / 11) rounds to just below 27
    result, bins = pd.qcut(ser, q, labels=False, retbins=True)

    expected = pd.Series([0] + [i for i in range(11) for _ in range(9)], dtype=np.intp)
    tm.assert_series_equal(result, expected)
    tm.assert_numpy_array_equal(
        np.asarray(bins), ser[::9].to_numpy(), check_dtype=False
    )


@pytest.mark.parametrize("quantile", [0.29, 0.57, 0.58])
def test_qcut_edge_on_observation_decimal_quantile(quantile):
    # GH#16585
    values = np.arange(101)
    edge = round(quantile * 100)

    result = pd.qcut(values, [0, quantile, 1], labels=False)

    expected = (values > edge).astype(np.intp)
    tm.assert_numpy_array_equal(result, expected)


@pytest.mark.parametrize(
    "length, q, num_bins",
    [
        (491, 98, 98),
        (652, 31, 31),
        (652, np.linspace(0, 100, 32) / 100, 31),
    ],
)
def test_qcut_edge_on_observation_accumulated_rounding(length, q, num_bins):
    # GH#16585 computing the quantiles adds rounding error of its own
    values = np.arange(length)

    result = pd.qcut(values, q, labels=False)

    # exact integer arithmetic; -(-a // b) is ceiling division
    expected = np.maximum(-(-values * num_bins // (length - 1)) - 1, 0)
    tm.assert_numpy_array_equal(result, expected, check_dtype=False)


def test_qcut_edge_on_observation_missing_values():
    # GH#16585 missing values do not count towards the quantile positions
    values = np.arange(100.0)

    result = pd.qcut(np.append(values, np.nan), 11, labels=False)

    expected = np.append(pd.qcut(values, 11, labels=False), np.nan)
    tm.assert_numpy_array_equal(result, expected)
    assert result[27] == 2


def test_qcut_edge_near_observation():
    # GH#16585 a quantile just below an observation is not rounded up to it
    values = np.arange(101)

    result = pd.qcut(values, [0, 0.29 - 1e-9, 1], labels=False)

    expected = (values >= 29).astype(np.intp)
    tm.assert_numpy_array_equal(result, expected)


def test_qcut_edge_on_observation_tied():
    # GH#16585 the 3/11 and 4/11 quantiles are both exactly 27
    values = np.arange(100)
    values[27:37] = 27

    with pytest.raises(ValueError, match="Bin edges must be unique"):
        pd.qcut(values, 11)
