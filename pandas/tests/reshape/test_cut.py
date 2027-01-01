import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm
from pandas.api.types import CategoricalDtype
import pandas.core.reshape.tile as tmod


def test_simple():
    data = np.ones(5, dtype="int64")
    result = pd.cut(data, 4, labels=False)

    expected = np.array([1, 1, 1, 1, 1])
    tm.assert_numpy_array_equal(result, expected, check_dtype=False)


@pytest.mark.parametrize("func", [list, np.array])
def test_bins(func):
    data = func([0.2, 1.4, 2.5, 6.2, 9.7, 2.1])
    result, bins = pd.cut(data, 3, retbins=True)

    intervals = pd.IntervalIndex.from_breaks(bins.round(3))
    intervals = intervals.take([0, 0, 0, 1, 2, 0])
    expected = pd.Categorical(intervals, ordered=True)

    tm.assert_categorical_equal(result, expected)
    tm.assert_almost_equal(bins, np.array([0.1905, 3.36666667, 6.53333333, 9.7]))


def test_right():
    data = np.array([0.2, 1.4, 2.5, 6.2, 9.7, 2.1, 2.575])
    result, bins = pd.cut(data, 4, right=True, retbins=True)

    intervals = pd.IntervalIndex.from_breaks(bins.round(3))
    expected = pd.Categorical(intervals, ordered=True)
    expected = expected.take([0, 0, 0, 2, 3, 0, 0])

    tm.assert_categorical_equal(result, expected)
    tm.assert_almost_equal(bins, np.array([0.1905, 2.575, 4.95, 7.325, 9.7]))


def test_no_right():
    data = np.array([0.2, 1.4, 2.5, 6.2, 9.7, 2.1, 2.575])
    result, bins = pd.cut(data, 4, right=False, retbins=True)

    intervals = pd.IntervalIndex.from_breaks(bins.round(3), closed="left")
    intervals = intervals.take([0, 0, 0, 2, 3, 0, 1])
    expected = pd.Categorical(intervals, ordered=True)

    tm.assert_categorical_equal(result, expected)
    tm.assert_almost_equal(bins, np.array([0.2, 2.575, 4.95, 7.325, 9.7095]))


def test_bins_from_interval_index():
    c = pd.cut(range(5), 3)
    expected = c
    result = pd.cut(range(5), bins=expected.categories)
    tm.assert_categorical_equal(result, expected)

    expected = pd.Categorical.from_codes(
        np.append(c.codes, np.int8(-1)), categories=c.categories, ordered=True
    )
    result = pd.cut(range(6), bins=expected.categories)
    tm.assert_categorical_equal(result, expected)


def test_bins_from_interval_index_doc_example():
    # Make sure we preserve the bins.
    ages = np.array([10, 15, 13, 12, 23, 25, 28, 59, 60])
    c = pd.cut(ages, bins=[0, 18, 35, 70])
    expected = pd.IntervalIndex.from_tuples([(0, 18), (18, 35), (35, 70)])
    tm.assert_index_equal(c.categories, expected)

    result = pd.cut([25, 20, 50], bins=c.categories)
    tm.assert_index_equal(result.categories, expected)
    tm.assert_numpy_array_equal(result.codes, np.array([1, 1, 2], dtype="int8"))


def test_bins_not_overlapping_from_interval_index():
    # see gh-23980
    msg = "Overlapping IntervalIndex is not accepted"
    ii = pd.IntervalIndex.from_tuples([(0, 10), (2, 12), (4, 14)])

    with pytest.raises(ValueError, match=msg):
        pd.cut([5, 6], bins=ii)


def test_bins_not_monotonic():
    msg = "bins must increase monotonically"
    data = [0.2, 1.4, 2.5, 6.2, 9.7, 2.1]

    with pytest.raises(ValueError, match=msg):
        pd.cut(data, [0.1, 1.5, 1, 10])


@pytest.mark.parametrize(
    "x, bins, expected",
    [
        (
            pd.date_range("2017-12-31", periods=3),
            [pd.Timestamp.min, pd.Timestamp("2018-01-01"), pd.Timestamp.max],
            pd.IntervalIndex.from_tuples(
                [
                    (pd.Timestamp.min, pd.Timestamp("2018-01-01")),
                    (pd.Timestamp("2018-01-01"), pd.Timestamp.max),
                ]
            ),
        ),
        (
            [-1, 0, 1],
            np.array(
                [np.iinfo(np.int64).min, 0, np.iinfo(np.int64).max], dtype="int64"
            ),
            pd.IntervalIndex.from_tuples(
                [(np.iinfo(np.int64).min, 0), (0, np.iinfo(np.int64).max)]
            ),
        ),
        (
            [
                np.timedelta64(-1, "ns"),
                np.timedelta64(0, "ns"),
                np.timedelta64(1, "ns"),
            ],
            np.array(
                [
                    np.timedelta64(-np.iinfo(np.int64).max, "ns"),
                    np.timedelta64(0, "ns"),
                    np.timedelta64(np.iinfo(np.int64).max, "ns"),
                ]
            ),
            pd.IntervalIndex.from_tuples(
                [
                    (
                        np.timedelta64(-np.iinfo(np.int64).max, "ns"),
                        np.timedelta64(0, "ns"),
                    ),
                    (
                        np.timedelta64(0, "ns"),
                        np.timedelta64(np.iinfo(np.int64).max, "ns"),
                    ),
                ]
            ),
        ),
    ],
)
def test_bins_monotonic_not_overflowing(x, bins, expected):
    # GH 26045
    result = pd.cut(x, bins)
    tm.assert_index_equal(result.categories, expected)


def test_wrong_num_labels():
    msg = "Bin labels must be one fewer than the number of bin edges"
    data = [0.2, 1.4, 2.5, 6.2, 9.7, 2.1]

    with pytest.raises(ValueError, match=msg):
        pd.cut(data, [0, 1, 10], labels=["foo", "bar", "baz"])


@pytest.mark.parametrize(
    "x,bins,msg",
    [
        ([], 2, "Cannot cut empty array"),
        ([1, 2, 3], 0.5, "`bins` should be a positive integer"),
    ],
)
def test_cut_corner(x, bins, msg):
    with pytest.raises(ValueError, match=msg):
        pd.cut(x, bins)


@pytest.mark.parametrize("arg", [2, np.eye(2), pd.DataFrame(np.eye(2))])
@pytest.mark.parametrize("cut_func", [pd.cut, pd.qcut])
def test_cut_not_1d_arg(arg, cut_func):
    msg = "Input array must be 1 dimensional"
    with pytest.raises(ValueError, match=msg):
        cut_func(arg, 2)


@pytest.mark.parametrize(
    "data",
    [
        [0, 1, 2, 3, 4, np.inf],
        [-np.inf, 0, 1, 2, 3, 4],
        [-np.inf, 0, 1, 2, 3, 4, np.inf],
    ],
)
def test_int_bins_with_inf(data):
    # GH 24314
    msg = "cannot specify integer `bins` when input data contains infinity"
    with pytest.raises(ValueError, match=msg):
        pd.cut(data, bins=3)


def test_cut_out_of_range_more():
    # see gh-1511
    name = "x"

    ser = pd.Series([0, -1, 0, 1, -3], name=name)
    ind = pd.cut(ser, [0, 1], labels=False)

    exp = pd.Series([np.nan, np.nan, np.nan, 0, np.nan], name=name)
    tm.assert_series_equal(ind, exp)


@pytest.mark.parametrize(
    "right,breaks,closed",
    [
        (True, [-1e-3, 0.25, 0.5, 0.75, 1], "right"),
        (False, [0, 0.25, 0.5, 0.75, 1 + 1e-3], "left"),
    ],
)
def test_labels(right, breaks, closed):
    arr = np.tile(np.arange(0, 1.01, 0.1), 4)

    result, bins = pd.cut(arr, 4, retbins=True, right=right)
    ex_levels = pd.IntervalIndex.from_breaks(breaks, closed=closed)
    tm.assert_index_equal(result.categories, ex_levels)


def test_cut_pass_series_name_to_factor():
    name = "foo"
    ser = pd.Series(np.random.default_rng(2).standard_normal(100), name=name)

    factor = pd.cut(ser, 4)
    assert factor.name == name


def test_label_precision():
    arr = np.arange(0, 0.73, 0.01)
    result = pd.cut(arr, 4, precision=2)

    ex_levels = pd.IntervalIndex.from_breaks([-0.00072, 0.18, 0.36, 0.54, 0.72])
    tm.assert_index_equal(result.categories, ex_levels)


@pytest.mark.parametrize(
    "bins, precision, left",
    [
        ([0.059, 0.5, 1.0], 3, 0.058),
        ([0, 5, 9], 12, -1e-12),
        ([2**60 + 300, 2**61], 0, 2**60 + 299),
    ],
)
def test_include_lowest_label_precision(bins, precision, left):
    # GH#33912
    result = pd.cut(bins, bins, precision=precision, include_lowest=True)
    expected = pd.IntervalIndex.from_breaks([left, *bins[1:]])
    tm.assert_index_equal(result.categories, expected)


def test_include_lowest_label_contains_minimum():
    # GH#33912 rounding the first edge must not undo its adjustment
    bins = [-4.27, 0.0, 5.0]
    result = pd.cut(bins, bins, precision=15, include_lowest=True)
    assert bins[0] in result[0]


def test_include_lowest_label_keeps_dtype():
    # GH#33912
    bins = pd.array([0.059, 0.5, 1.0], dtype="Float32")
    result = pd.cut([0.2], bins, include_lowest=True)
    expected = pd.cut([0.2], bins)
    assert result.categories.dtype == expected.categories.dtype


@pytest.mark.parametrize("labels", [None, False])
def test_na_handling(labels):
    arr = np.arange(0, 0.75, 0.01)
    arr[::3] = np.nan

    result = pd.cut(arr, 4, labels=labels)
    result = np.asarray(result)

    expected = np.where(pd.isna(arr), np.nan, result)
    tm.assert_almost_equal(result, expected)


@pytest.mark.parametrize("use_bottleneck", [True, False])
def test_cut_series_with_nan_integer_bins(use_bottleneck):
    # GH#55684 cut on a Series with NaN and an integer number of bins raised
    # "TypeError: putmask: first argument must be an array" when bottleneck
    # was not in use, because nanmin/nanmax was computed on the Series itself.
    with pd.option_context("use_bottleneck", use_bottleneck):
        data = [1.1, 2.2, 3.3, np.nan]
        result = pd.cut(pd.Series(data), 2)
        expected = pd.Series(pd.cut(data, 2))
        tm.assert_series_equal(result, expected)


def test_inf_handling():
    data = np.arange(6)
    data_ser = pd.Series(data, dtype="int64")

    bins = [-np.inf, 2, 4, np.inf]
    result = pd.cut(data, bins)
    result_ser = pd.cut(data_ser, bins)

    ex_uniques = pd.IntervalIndex.from_breaks(bins)
    tm.assert_index_equal(result.categories, ex_uniques)

    assert result[5] == pd.Interval(4, np.inf)
    assert result[0] == pd.Interval(-np.inf, 2)
    assert result_ser[5] == pd.Interval(4, np.inf)
    assert result_ser[0] == pd.Interval(-np.inf, 2)


def test_cut_out_of_bounds():
    arr = np.random.default_rng(2).standard_normal(100)
    result = pd.cut(arr, [-1, 0, 1])

    mask = pd.isna(result)
    ex_mask = (arr < -1) | (arr > 1)
    tm.assert_numpy_array_equal(mask, ex_mask)


@pytest.mark.parametrize(
    "get_labels,get_expected",
    [
        (
            lambda labels: labels,
            lambda labels: pd.Categorical(
                ["Medium"] + 4 * ["Small"] + ["Medium", "Large"],
                categories=labels,
                ordered=True,
            ),
        ),
        (
            lambda labels: pd.Categorical.from_codes([0, 1, 2], labels),
            lambda labels: pd.Categorical.from_codes([1] + 4 * [0] + [1, 2], labels),
        ),
    ],
)
def test_cut_pass_labels(get_labels, get_expected):
    bins = [0, 25, 50, 100]
    arr = [50, 5, 10, 15, 20, 30, 70]
    labels = ["Small", "Medium", "Large"]

    result = pd.cut(arr, bins, labels=get_labels(labels))
    tm.assert_categorical_equal(result, get_expected(labels))


def test_cut_pass_labels_compat():
    # see gh-16459
    arr = [50, 5, 10, 15, 20, 30, 70]
    labels = ["Good", "Medium", "Bad"]

    result = pd.cut(arr, 3, labels=labels)
    exp = pd.cut(arr, 3, labels=pd.Categorical(labels, categories=labels, ordered=True))
    tm.assert_categorical_equal(result, exp)


@pytest.mark.parametrize("x", [np.arange(11.0), np.arange(11.0) / 1e10])
def test_round_frac_just_works(x):
    # It works.
    pd.cut(x, 2)


@pytest.mark.parametrize(
    "val,precision,expected",
    [
        (-117.9998, 3, -118),
        (117.9998, 3, 118),
        (117.9998, 2, 118),
        (0.000123456, 2, 0.00012),
    ],
)
def test_round_frac(val, precision, expected):
    # see gh-1979
    result = tmod._round_frac(val, precision=precision)
    assert result == expected


def test_cut_return_intervals():
    ser = pd.Series([0, 1, 2, 3, 4, 5, 6, 7, 8])
    result = pd.cut(ser, 3)

    exp_bins = np.linspace(0, 8, num=4).round(3)
    exp_bins[0] -= 0.008

    expected = pd.Series(
        pd.IntervalIndex.from_breaks(exp_bins, closed="right").take(
            [0, 0, 0, 1, 1, 1, 2, 2, 2]
        )
    ).astype(CategoricalDtype(ordered=True))
    tm.assert_series_equal(result, expected)


def test_series_ret_bins():
    # see gh-8589
    ser = pd.Series(np.arange(4))
    result, bins = pd.cut(ser, 2, retbins=True)

    expected = pd.Series(
        pd.IntervalIndex.from_breaks([-0.003, 1.5, 3], closed="right").repeat(2)
    ).astype(CategoricalDtype(ordered=True))
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "kwargs,msg",
    [
        ({"duplicates": "drop"}, None),
        ({}, "Bin edges must be unique"),
        ({"duplicates": "raise"}, "Bin edges must be unique"),
        ({"duplicates": "foo"}, "invalid value for 'duplicates' parameter"),
    ],
)
def test_cut_duplicates_bin(kwargs, msg):
    # see gh-20947
    bins = [0, 2, 4, 6, 10, 10]
    values = pd.Series(np.array([1, 3, 5, 7, 9]), index=["a", "b", "c", "d", "e"])

    if msg is not None:
        with pytest.raises(ValueError, match=msg):
            pd.cut(values, bins, **kwargs)
    else:
        result = pd.cut(values, bins, **kwargs)
        expected = pd.cut(values, pd.unique(np.asarray(bins)))
        tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("data", [9.0, -9.0, 0.0])
@pytest.mark.parametrize("length", [1, 2])
def test_single_bin(data, length):
    # see gh-14652, gh-15428
    ser = pd.Series([data] * length)
    result = pd.cut(ser, 1, labels=False)

    expected = pd.Series([0] * length, dtype=np.intp)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "values,threshold",
    [
        ([0.1, 0.1, 0.1], 0.001),  # small positive values
        ([-0.1, -0.1, -0.1], 0.001),  # negative values
        ([0.01, 0.01, 0.01], 0.0001),  # very small values
    ],
)
def test_single_bin_edge_adjustment(values, threshold):
    # gh-58517 - edge adjustment mutation when all values are same
    result, bins = pd.cut(values, 3, retbins=True)

    bin_range = bins[-1] - bins[0]
    assert bin_range < threshold


@pytest.mark.parametrize(
    "array_1_writeable,array_2_writeable", [(True, True), (True, False), (False, False)]
)
def test_cut_read_only(array_1_writeable, array_2_writeable):
    # issue 18773
    array_1 = np.arange(0, 100, 10)
    array_1.flags.writeable = array_1_writeable

    array_2 = np.arange(0, 100, 10)
    array_2.flags.writeable = array_2_writeable

    hundred_elements = np.arange(100)
    tm.assert_categorical_equal(
        pd.cut(hundred_elements, array_1), pd.cut(hundred_elements, array_2)
    )


@pytest.mark.parametrize(
    "conv",
    [
        lambda v: pd.Timestamp(v),
        lambda v: pd.to_datetime(v),
        lambda v: np.datetime64(v),
        lambda v: pd.Timestamp(v).to_pydatetime(),
    ],
)
def test_datetime_bin(conv):
    data = [np.datetime64("2012-12-13"), np.datetime64("2012-12-15")]
    bin_data = ["2012-12-12", "2012-12-14", "2012-12-16"]

    expected = pd.Series(
        pd.IntervalIndex(
            [
                pd.Interval(pd.Timestamp(bin_data[0]), pd.Timestamp(bin_data[1])),
                pd.Interval(pd.Timestamp(bin_data[1]), pd.Timestamp(bin_data[2])),
            ]
        )
    )

    bins = [conv(v) for v in bin_data]
    result = pd.Series(pd.cut(data, bins=bins))

    if type(bins[0]) is np.datetime64:
        # The bins have microsecond dtype -> so does result
        expected = expected.astype("interval[datetime64[s]]")

    expected = expected.astype(CategoricalDtype(ordered=True))
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("box", [pd.Series, pd.Index, np.array, list])
def test_datetime_cut(unit, box):
    # see gh-14714
    #
    # Testing time data when it comes in various collection types.
    data = pd.to_datetime(["2013-01-01", "2013-01-02", "2013-01-03"]).astype(
        f"M8[{unit}]"
    )
    data = box(data)
    result, _ = pd.cut(data, 3, retbins=True)

    if unit == "s":
        # See https://github.com/pandas-dev/pandas/pull/56101#discussion_r1405325425
        # for why we round to 8 seconds instead of 7
        left = pd.DatetimeIndex(
            ["2012-12-31 23:57:08", "2013-01-01 16:00:00", "2013-01-02 08:00:00"],
            dtype=f"M8[{unit}]",
        )
    else:
        left = pd.DatetimeIndex(
            [
                "2012-12-31 23:57:07.200000",
                "2013-01-01 16:00:00",
                "2013-01-02 08:00:00",
            ],
            dtype=f"M8[{unit}]",
        )
    right = pd.DatetimeIndex(
        ["2013-01-01 16:00:00", "2013-01-02 08:00:00", "2013-01-03 00:00:00"],
        dtype=f"M8[{unit}]",
    )

    exp_intervals = pd.IntervalIndex.from_arrays(left, right)
    expected = pd.Series(exp_intervals).astype(CategoricalDtype(ordered=True))
    tm.assert_series_equal(pd.Series(result), expected)


@pytest.mark.parametrize("box", [list, np.array, pd.Index, pd.Series])
def test_datetime_tz_cut_mismatched_tzawareness(box):
    # GH#54964
    bins = box(
        [
            pd.Timestamp("2013-01-01 04:57:07.200000"),
            pd.Timestamp("2013-01-01 21:00:00"),
            pd.Timestamp("2013-01-02 13:00:00"),
            pd.Timestamp("2013-01-03 05:00:00"),
        ]
    )
    ser = pd.Series(pd.date_range("20130101", periods=3, tz="America/New_York"))

    msg = "Cannot use timezone-naive bins with timezone-aware values"
    with pytest.raises(ValueError, match=msg):
        pd.cut(ser, bins)


@pytest.mark.parametrize(
    "bins",
    [
        3,
        [
            pd.Timestamp("2013-01-01 04:57:07.200000", tz="UTC").tz_convert(
                "America/New_York"
            ),
            pd.Timestamp("2013-01-01 21:00:00", tz="UTC").tz_convert(
                "America/New_York"
            ),
            pd.Timestamp("2013-01-02 13:00:00", tz="UTC").tz_convert(
                "America/New_York"
            ),
            pd.Timestamp("2013-01-03 05:00:00", tz="UTC").tz_convert(
                "America/New_York"
            ),
        ],
    ],
)
@pytest.mark.parametrize("box", [list, np.array, pd.Index, pd.Series])
def test_datetime_tz_cut(bins, box):
    # see gh-19872
    tz = "America/New_York"
    ser = pd.Series(pd.date_range("20130101", periods=3, tz=tz, unit="ns"))

    if not isinstance(bins, int):
        bins = box(bins)

    result = pd.cut(ser, bins)
    ii = pd.IntervalIndex(
        [
            pd.Interval(
                pd.Timestamp("2012-12-31 23:57:07.200000", tz=tz),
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
    if isinstance(bins, int):
        # the dtype is inferred from ser, which has nanosecond unit
        ii = ii.astype("interval[datetime64[ns, America/New_York]]")
    expected = pd.Series(ii).astype(CategoricalDtype(ordered=True))
    tm.assert_series_equal(result, expected)


def test_datetime_nan_error():
    msg = "bins must be of datetime64 dtype"

    with pytest.raises(ValueError, match=msg):
        pd.cut(pd.date_range("20130101", periods=3), bins=[0, 2, 4])


def test_datetime_nan_mask():
    result = pd.cut(
        pd.date_range("20130102", periods=5), bins=pd.date_range("20130101", periods=2)
    )

    mask = result.categories.isna()
    tm.assert_numpy_array_equal(mask, np.array([False]))

    mask = result.isna()
    tm.assert_numpy_array_equal(mask, np.array([False, True, True, True, True]))


@pytest.mark.parametrize("tz", [None, "UTC", "America/Los_Angeles"])
def test_datetime_cut_roundtrip(tz, unit):
    # see gh-19891
    ser = pd.Series(pd.date_range("20180101", periods=3, tz=tz, unit=unit))
    result, result_bins = pd.cut(ser, 2, retbins=True)

    expected = pd.cut(ser, result_bins)
    tm.assert_series_equal(result, expected)

    if unit == "s":
        # TODO: constructing DatetimeIndex with dtype="M8[s]" without truncating
        #  the first entry here raises in array_to_datetime. Should truncate
        #  instead of raising?
        # See https://github.com/pandas-dev/pandas/pull/56101#discussion_r1405325425
        # for why we round to 8 seconds instead of 7
        expected_bins = pd.DatetimeIndex(
            ["2017-12-31 23:57:08", "2018-01-02 00:00:00", "2018-01-03 00:00:00"],
            dtype=f"M8[{unit}]",
        )
    else:
        expected_bins = pd.DatetimeIndex(
            [
                "2017-12-31 23:57:07.200000",
                "2018-01-02 00:00:00",
                "2018-01-03 00:00:00",
            ],
            dtype=f"M8[{unit}]",
        )
    expected_bins = expected_bins.tz_localize(tz)
    tm.assert_index_equal(result_bins, expected_bins)


def test_timedelta_cut_roundtrip():
    # see gh-19891
    ser = pd.Series(pd.timedelta_range("1day", periods=3))
    result, result_bins = pd.cut(ser, 2, retbins=True)

    expected = pd.cut(ser, result_bins)
    tm.assert_series_equal(result, expected)

    expected_bins = pd.TimedeltaIndex(
        ["0 days 23:57:07.200000", "2 days 00:00:00", "3 days 00:00:00"]
    )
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
def test_cut_bool_coercion_to_int(bins, box, compare):
    # issue 20303
    data_expected = box([0, 1, 1, 0, 1] * 10)
    data_result = box([False, True, True, False, True] * 10)
    expected = pd.cut(data_expected, bins, duplicates="drop")
    result = pd.cut(data_result, bins, duplicates="drop")
    compare(result, expected)


@pytest.mark.parametrize("labels", ["foo", 1, True])
def test_cut_incorrect_labels(labels):
    # GH 13318
    values = range(5)
    msg = "Bin labels must either be False, None or passed in as a list-like argument"
    with pytest.raises(ValueError, match=msg):
        pd.cut(values, 4, labels=labels)


@pytest.mark.parametrize("bins", [3, [0, 5, 15]])
@pytest.mark.parametrize("right", [True, False])
@pytest.mark.parametrize("include_lowest", [True, False])
def test_cut_nullable_integer(bins, right, include_lowest):
    a = np.random.default_rng(2).integers(0, 10, size=50).astype(float)
    a[::2] = np.nan
    b = a.astype(object)
    b[::2] = pd.NA
    result = pd.cut(
        pd.array(b, dtype="Int64"), bins, right=right, include_lowest=include_lowest
    )
    expected = pd.cut(a, bins, right=right, include_lowest=include_lowest)
    tm.assert_categorical_equal(result, expected)


@pytest.mark.parametrize(
    "data, bins, labels, expected_codes, expected_labels",
    [
        ([15, 17, 19], [14, 16, 18, 20], ["A", "B", "A"], [0, 1, 0], ["A", "B"]),
        ([1, 3, 5], [0, 2, 4, 6, 8], [2, 0, 1, 2], [2, 0, 1], [0, 1, 2]),
    ],
)
def test_cut_non_unique_labels(data, bins, labels, expected_codes, expected_labels):
    # GH 33141
    result = pd.cut(data, bins=bins, labels=labels, ordered=False)
    expected = pd.Categorical.from_codes(
        expected_codes, categories=expected_labels, ordered=False
    )
    tm.assert_categorical_equal(result, expected)


@pytest.mark.parametrize(
    "data, bins, labels, expected_codes, expected_labels",
    [
        ([15, 17, 19], [14, 16, 18, 20], ["C", "B", "A"], [0, 1, 2], ["C", "B", "A"]),
        ([1, 3, 5], [0, 2, 4, 6, 8], [3, 0, 1, 2], [0, 1, 2], [3, 0, 1, 2]),
    ],
)
def test_cut_unordered_labels(data, bins, labels, expected_codes, expected_labels):
    # GH 33141
    result = pd.cut(data, bins=bins, labels=labels, ordered=False)
    expected = pd.Categorical.from_codes(
        expected_codes, categories=expected_labels, ordered=False
    )
    tm.assert_categorical_equal(result, expected)


def test_cut_unordered_with_missing_labels_raises_error():
    # GH 33141
    msg = "'labels' must be provided if 'ordered = False'"
    with pytest.raises(ValueError, match=msg):
        pd.cut([0.5, 3], bins=[0, 1, 2], ordered=False)


def test_cut_unordered_with_series_labels():
    # https://github.com/pandas-dev/pandas/issues/36603
    ser = pd.Series([1, 2, 3, 4, 5])
    bins = pd.Series([0, 2, 4, 6])
    labels = pd.Series(["a", "b", "c"])
    result = pd.cut(ser, bins=bins, labels=labels, ordered=False)
    expected = pd.Series(["a", "a", "b", "b", "c"], dtype="category")
    tm.assert_series_equal(result, expected)


def test_cut_no_warnings():
    df = pd.DataFrame({"value": np.random.default_rng(2).integers(0, 100, 20)})
    labels = [f"{i} - {i + 9}" for i in range(0, 100, 10)]
    with tm.assert_produces_warning(False):
        df["group"] = pd.cut(df.value, range(0, 105, 10), right=False, labels=labels)


def test_cut_with_duplicated_index_lowest_included():
    # GH 42185
    expected = pd.Series(
        [pd.Interval(-0.001, 2, closed="right")] * 3
        + [pd.Interval(2, 4, closed="right"), pd.Interval(-0.001, 2, closed="right")],
        index=[0, 1, 2, 3, 0],
        dtype="category",
    ).cat.as_ordered()

    ser = pd.Series([0, 1, 2, 3, 0], index=[0, 1, 2, 3, 0])
    result = pd.cut(ser, bins=[0, 2, 4], include_lowest=True)
    tm.assert_series_equal(result, expected)


def test_cut_with_nonexact_categorical_indices():
    # GH 42424

    ser = pd.Series(range(100))
    ser1 = pd.cut(ser, 10).value_counts().head(5)
    ser2 = pd.cut(ser, 10).value_counts().tail(5)
    result = pd.DataFrame({"1": ser1, "2": ser2})

    index = pd.CategoricalIndex(
        [
            pd.Interval(-0.099, 9.9, closed="right"),
            pd.Interval(9.9, 19.8, closed="right"),
            pd.Interval(19.8, 29.7, closed="right"),
            pd.Interval(29.7, 39.6, closed="right"),
            pd.Interval(39.6, 49.5, closed="right"),
            pd.Interval(49.5, 59.4, closed="right"),
            pd.Interval(59.4, 69.3, closed="right"),
            pd.Interval(69.3, 79.2, closed="right"),
            pd.Interval(79.2, 89.1, closed="right"),
            pd.Interval(89.1, 99, closed="right"),
        ],
        ordered=True,
    )

    expected = pd.DataFrame(
        {"1": [10] * 5 + [np.nan] * 5, "2": [np.nan] * 5 + [10] * 5}, index=index
    )

    tm.assert_frame_equal(expected, result)


def test_cut_with_timestamp_tuple_labels():
    # GH 40661
    labels = [(pd.Timestamp(10),), (pd.Timestamp(20),), (pd.Timestamp(30),)]
    result = pd.cut([2, 4, 6], bins=[1, 3, 5, 7], labels=labels)

    expected = pd.Categorical.from_codes([0, 1, 2], labels, ordered=True)
    tm.assert_categorical_equal(result, expected)


def test_cut_bins_datetime_intervalindex():
    # https://github.com/pandas-dev/pandas/issues/46218
    bins = pd.interval_range(
        pd.Timestamp("2022-02-25"), pd.Timestamp("2022-02-27"), freq="1D"
    )
    # passing Series instead of list is important to trigger bug
    result = pd.cut(pd.Series([pd.Timestamp("2022-02-26")]), bins=bins)
    expected = pd.Categorical.from_codes([0], bins, ordered=True)
    tm.assert_categorical_equal(result.array, expected)


def test_cut_with_nullable_int64():
    # GH 30787
    series = pd.Series([0, 1, 2, 3, 4, pd.NA, 6, 7], dtype="Int64")
    bins = [0, 2, 4, 6, 8]
    intervals = pd.IntervalIndex.from_breaks(bins)

    expected = pd.Series(
        pd.Categorical.from_codes([-1, 0, 0, 1, 1, -1, 2, 3], intervals, ordered=True)
    )

    result = pd.cut(series, bins=bins)

    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "dtype", ["Int64", "UInt64", "int64[pyarrow]", "uint64[pyarrow]"]
)
@pytest.mark.parametrize("bins_kind", ["list", "numpy_intervals", "ea_intervals"])
def test_cut_nullable_integer_large_values(dtype, bins_kind):
    # GH#31389 values above 2**53 are not exact in float64
    if "pyarrow" in dtype:
        pytest.importorskip("pyarrow")
    val = 2**60
    ser = pd.Series([val + 1, val + 5, None], dtype=dtype)
    bins = [0, val + 5, val + 6]
    if bins_kind == "numpy_intervals":
        breaks = np.array(bins, dtype=ser.dtype.numpy_dtype)
        bins = pd.IntervalIndex.from_breaks(breaks, closed="left")
    elif bins_kind == "ea_intervals":
        bins = pd.IntervalIndex.from_breaks(pd.array(bins, dtype=dtype), closed="left")
    result = pd.cut(ser, bins, right=False).cat.codes
    expected = pd.Series([0, 1, -1], dtype=np.int8)
    tm.assert_series_equal(result, expected)


def test_cut_nullable_integer_large_values_include_lowest():
    # GH#31389
    val = 2**60
    ser = pd.Series([val - 1, val + 1, None], dtype="Int64")
    result = pd.cut(ser, [val, val + 2], include_lowest=True, labels=False)
    expected = pd.Series([np.nan, 0, np.nan])
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("dtype", ["UInt64", "uint64[pyarrow]"])
def test_cut_nullable_integer_mixed_signedness(dtype):
    # GH#31389 values that don't fit the bins' dtype must not wrap around
    if "pyarrow" in dtype:
        pytest.importorskip("pyarrow")
    ser = pd.Series([5, 2**64 - 1], dtype=dtype)
    result = pd.cut(ser, [-2, 0, 10], labels=False)
    expected = pd.Series([1, np.nan])
    tm.assert_series_equal(result, expected)


def test_cut_nullable_integer_masked_interval_bins():
    # GH#31389
    val = 2**60
    ser = pd.Series([val + 1, val + 5, None], dtype="Int64")
    breaks = pd.array([0, val + 5, val + 6], dtype="UInt64")
    bins = pd.IntervalIndex.from_breaks(breaks, closed="left")
    result = pd.cut(ser, bins).cat.codes
    expected = pd.Series([0, 1, -1], dtype=np.int8)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("closed", ["left", "right", "both", "neither"])
def test_cut_intervalindex_closed(closed):
    # GH#47614 - pd.cut with IntervalIndex bins and all closed values
    # Use non-contiguous intervals to avoid overlap with closed="both"
    bins = pd.IntervalIndex.from_tuples([(0, 1), (2, 3), (4, 5)], closed=closed)
    data = [-0.5, 0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5]
    result = pd.cut(data, bins=bins)

    # Verify against get_indexer
    expected_codes = bins.get_indexer(data)
    tm.assert_numpy_array_equal(result.codes, expected_codes.astype(result.codes.dtype))


def test_cut_intervalindex_with_gaps():
    # GH#47614 - pd.cut with non-contiguous IntervalIndex bins
    bins = pd.IntervalIndex.from_tuples([(0, 1), (2, 3), (4, 5)])
    data = [0.5, 1.5, 2.5, 3.5, 4.5, np.nan]
    result = pd.cut(data, bins=bins)

    expected_codes = np.array([0, -1, 1, -1, 2, -1], dtype=result.codes.dtype)
    tm.assert_numpy_array_equal(result.codes, expected_codes)


@pytest.mark.parametrize("bins_unit", ["s", "ms", "us", "ns"])
@pytest.mark.parametrize("data_unit", ["s", "ms", "us", "ns"])
def test_cut_timedelta_intervalindex_mismatched_unit(data_unit, bins_unit):
    # GH#56764 when the resolution of the data differed from that of the
    # IntervalIndex bins, every value landed in the first bin
    breaks = pd.timedelta_range("0 days", periods=4, freq="7D").as_unit(bins_unit)
    bins = pd.IntervalIndex.from_breaks(breaks, closed="left")
    ser = pd.Series(
        pd.timedelta_range("0 days", periods=3, freq="10D").as_unit(data_unit)
    )

    result = pd.cut(ser, bins=bins)

    expected = pd.Series(pd.Categorical.from_codes([0, 1, 2], bins, ordered=True))
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("bins_unit", ["s", "ms", "us", "ns"])
@pytest.mark.parametrize("data_unit", ["s", "ms", "us", "ns"])
def test_cut_datetime_intervalindex_mismatched_unit(data_unit, bins_unit):
    # GH#56764
    breaks = pd.date_range("2013-01-01", periods=4, freq="7D").as_unit(bins_unit)
    bins = pd.IntervalIndex.from_breaks(breaks, closed="left")
    ser = pd.Series(
        pd.date_range("2013-01-01", periods=3, freq="10D").as_unit(data_unit)
    )

    result = pd.cut(ser, bins=bins)

    expected = pd.Series(pd.Categorical.from_codes([0, 1, 2], bins, ordered=True))
    tm.assert_series_equal(result, expected)


def test_cut_datetime_array_no_attributeerror():
    # GH 55431
    ser = pd.Series(
        pd.to_datetime(["2023-10-06 12:00:00+0000", "2023-10-07 12:00:00+0000"])
    )

    result = pd.cut(ser.array, bins=2)

    categories = result.categories
    expected = pd.Categorical.from_codes([0, 1], categories=categories, ordered=True)

    tm.assert_categorical_equal(
        result, expected, check_dtype=True, check_category_order=True
    )


def test_cut_int64_intervalindex_more_bins_than_leaf_size():
    # GH#44075 building the IntervalTree engine for >100 integer bins used to
    #  raise on 32-bit platforms (int64 indices could not be safely cast to
    #  intp inside PyArray_Take).
    bins = pd.IntervalIndex.from_breaks(
        range(0, 102, 1), closed="left", dtype="interval[int64]"
    )
    data = [1.2, np.nan, 10.2]
    result = pd.cut(data, bins)

    expected_codes = np.array([1, -1, 10], dtype=result.codes.dtype)
    tm.assert_numpy_array_equal(result.codes, expected_codes)


def test_cut_datetime_series_with_intervalindex_bins():
    # GH#48083 cut on a datetime Series with IntervalIndex bins must assign the
    # matching intervals instead of returning all-NaN
    ser = pd.Series(
        pd.to_datetime(["2000-01-01", "2000-01-02", "2000-01-02", "2000-01-03"])
    )
    bins = pd.interval_range(ser[0], ser[3])
    result = pd.cut(ser, bins)
    # 2000-01-01 is the left edge of the first right-closed interval, so it is
    # unassigned (-1); the rest fall in their intervals
    expected_codes = np.array([-1, 0, 0, 1], dtype=result.cat.codes.dtype)
    tm.assert_numpy_array_equal(result.cat.codes.to_numpy(), expected_codes)

    # same IntervalIndex bins with an ndarray input (also all-NaN pre-fix)
    result_arr = pd.cut(ser.to_numpy(), bins)
    tm.assert_numpy_array_equal(result_arr.codes, expected_codes)

    # DatetimeIndex bins with a list input -- pre-fix this raised TypeError
    # ("'<' not supported between int and Timestamp"), a different failure mode
    result_list = pd.cut(list(ser), pd.date_range(ser[0], ser[3]))
    tm.assert_numpy_array_equal(result_list.codes, expected_codes)


@pytest.mark.parametrize(
    "right, expected_codes", [(True, [0, 0, 1]), (False, [0, 1, 1])]
)
@pytest.mark.parametrize(
    "values",
    [
        np.array([1e14, 1e14 + 1, 1e14 + 2]),
        np.array([-1e14 - 2, -1e14 - 1, -1e14]),
        np.array([1.7e18, 1.7e18 + 1024, 1.7e18 + 2048]),
        np.array([1_700_000_000_000_000_000 + 1024 * i for i in range(3)]),
    ],
)
def test_cut_int_bins_tiny_range_relative_to_magnitude(values, right, expected_codes):
    # GH#72449 0.1% of the range was smaller than the float spacing, so the
    #  min (right=True) or max (right=False) sat on an open edge and became NaN
    result = pd.cut(values, 2, right=right)
    tm.assert_numpy_array_equal(
        result.codes, np.array(expected_codes, dtype=result.codes.dtype)
    )


@pytest.mark.parametrize("box", [pd.date_range, pd.timedelta_range])
@pytest.mark.parametrize("unit", ["s", "ms", "us", "ns"])
@pytest.mark.parametrize(
    "right, expected_codes",
    [
        (True, [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4]),
        (False, [0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4]),
    ],
)
def test_cut_int_bins_datetimelike_range_below_1000_units(
    box, unit, right, expected_codes
):
    # GH#72449 0.1% of a range below 1000 units truncated to zero, so the
    #  min (right=True) or max (right=False) sat on an open edge and became NaN
    start = "2026-01-01" if box is pd.date_range else "0s"
    ser = pd.Series(box(start, periods=11, freq=pd.Timedelta(50, unit=unit), unit=unit))
    result = pd.cut(ser, 5, right=right)
    tm.assert_numpy_array_equal(
        result.cat.codes.to_numpy(), np.array(expected_codes, dtype=np.int8)
    )


@pytest.mark.parametrize("right", [True, False])
@pytest.mark.parametrize("tz", [None, "US/Eastern"])
def test_cut_int_bins_datetime_max_in_last_bin(right, tz):
    # GH#73211 the last bin edge was rounded below the max, which became NaN
    ser = pd.Series(
        pd.DatetimeIndex(
            [
                "2018-03-01 09:15:00.123457",
                "2020-07-04 18:00:00.500000",
                "2023-11-20 07:45:12.654322",
            ],
            tz=tz,
        ).as_unit("ns")
    )
    expected = pd.Series([0, 1, 2], dtype=np.intp)
    result = pd.cut(ser, 3, labels=False, right=right)
    tm.assert_series_equal(result, expected)

    result = pd.cut(ser - ser[0], 3, labels=False, right=right)
    tm.assert_series_equal(result, expected)
