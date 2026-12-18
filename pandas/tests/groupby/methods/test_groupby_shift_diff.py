import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm


def test_group_shift_with_null_key():
    # This test is designed to replicate the segfault in issue #13813.
    n_rows = 1200

    # Generate a moderately large dataframe with occasional missing
    # values in column `B`, and then group by [`A`, `B`]. This should
    # force `-1` in `labels` array of `g._grouper.group_info` exactly
    # at those places, where the group-by key is partially missing.
    df = pd.DataFrame(
        [(i % 12, i % 3 if i % 3 else np.nan, i) for i in range(n_rows)],
        dtype=float,
        columns=["A", "B", "Z"],
        index=None,
    )
    g = df.groupby(["A", "B"])

    expected = pd.DataFrame(
        [(i + 12 if i % 3 and i < n_rows - 12 else np.nan) for i in range(n_rows)],
        dtype=float,
        columns=["Z"],
        index=None,
    )
    result = g.shift(-1)

    tm.assert_frame_equal(result, expected)


def test_group_shift_with_fill_value():
    # GH #24128
    n_rows = 24
    df = pd.DataFrame(
        [(i % 12, i % 3, i) for i in range(n_rows)],
        dtype=float,
        columns=["A", "B", "Z"],
        index=None,
    )
    g = df.groupby(["A", "B"])

    expected = pd.DataFrame(
        [(i + 12 if i < n_rows - 12 else 0) for i in range(n_rows)],
        dtype=float,
        columns=["Z"],
        index=None,
    )
    result = g.shift(-1, fill_value=0)

    tm.assert_frame_equal(result, expected)


def test_group_shift_lose_timezone():
    # GH 30134
    now_dt = pd.Timestamp("2011-01-01", tz="UTC").as_unit("ns")
    df = pd.DataFrame({"a": [1, 1], "date": now_dt})
    result = df.groupby("a").shift(0).iloc[0]
    expected = pd.Series({"date": now_dt}, name=result.name)
    tm.assert_series_equal(result, expected)


def test_group_diff_real_series(any_real_numpy_dtype):
    df = pd.DataFrame(
        {"a": [1, 2, 3, 3, 2], "b": [1, 2, 3, 4, 5]},
        dtype=any_real_numpy_dtype,
    )
    result = df.groupby("a")["b"].diff()
    exp_dtype = "float"
    if any_real_numpy_dtype in ["int8", "int16", "float32"]:
        exp_dtype = "float32"
    expected = pd.Series([np.nan, np.nan, np.nan, 1.0, 3.0], dtype=exp_dtype, name="b")
    tm.assert_series_equal(result, expected)


def test_group_diff_real_frame(any_real_numpy_dtype):
    df = pd.DataFrame(
        {
            "a": [1, 2, 3, 3, 2],
            "b": [1, 2, 3, 4, 5],
            "c": [1, 2, 3, 4, 6],
        },
        dtype=any_real_numpy_dtype,
    )
    result = df.groupby("a").diff()
    exp_dtype = "float"
    if any_real_numpy_dtype in ["int8", "int16", "float32"]:
        exp_dtype = "float32"
    expected = pd.DataFrame(
        {
            "b": [np.nan, np.nan, np.nan, 1.0, 3.0],
            "c": [np.nan, np.nan, np.nan, 1.0, 4.0],
        },
        dtype=exp_dtype,
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "dtype, base", [("int64", 2**60), ("int64", -(2**60)), ("uint64", 2**63)]
)
@pytest.mark.parametrize(
    "periods, expected, expected_c",
    [
        (
            1,
            [np.nan, np.nan, 100.0, -3.0, -97.0],
            [np.nan, np.nan, 3.0, 5.0, 7.0],
        ),
        (
            -1,
            [-100.0, 3.0, 97.0, np.nan, np.nan],
            [-3.0, -5.0, -7.0, np.nan, np.nan],
        ),
    ],
)
def test_group_diff_large_integers(dtype, base, periods, expected, expected_c):
    # GH#73125 64-bit integers beyond 2**53 must not be rounded before subtracting
    values = np.array([base + x for x in [0, 10, 100, 7, 3]], dtype=dtype)
    df = pd.DataFrame({"a": [1, 2, 1, 2, 1], "c": [1, 2, 4, 7, 11], "b": values})
    gb = df.groupby("a")
    expected = pd.Series(expected, name="b")
    tm.assert_series_equal(gb["b"].diff(periods), expected, check_exact=True)
    expected_frame = pd.DataFrame({"c": expected_c, "b": expected})
    tm.assert_frame_equal(gb.diff(periods), expected_frame, check_exact=True)


def test_group_diff_int64_extremes():
    # GH#73125 the difference does not fit in int64 and must not wrap around
    info = np.iinfo(np.int64)
    ser = pd.Series([info.min, info.max, info.min])
    result = ser.groupby([0, 0, 0]).diff()
    expected = pd.Series([np.nan, 2.0**64, -(2.0**64)])
    tm.assert_series_equal(result, expected, check_exact=True)


@pytest.mark.parametrize(
    "data",
    [
        [
            pd.Timestamp("2013-01-01"),
            pd.Timestamp("2013-01-02"),
            pd.Timestamp("2013-01-03"),
        ],
        [pd.Timedelta("5 days"), pd.Timedelta("6 days"), pd.Timedelta("7 days")],
    ],
)
def test_group_diff_datetimelike(data, unit):
    df = pd.DataFrame({"a": [1, 2, 2], "b": data})
    df["b"] = df["b"].dt.as_unit(unit)
    result = df.groupby("a")["b"].diff()
    expected = pd.Series([pd.NaT, pd.NaT, pd.Timedelta("1 days")], name="b").dt.as_unit(
        unit
    )
    tm.assert_series_equal(result, expected)


def test_group_diff_bool():
    df = pd.DataFrame({"a": [1, 2, 3, 3, 2], "b": [True, True, False, False, True]})
    result = df.groupby("a")["b"].diff()
    expected = pd.Series([np.nan, np.nan, np.nan, False, False], name="b")
    tm.assert_series_equal(result, expected)


def test_group_diff_object_raises(object_dtype):
    df = pd.DataFrame(
        {"a": ["foo", "bar", "bar"], "b": ["baz", "foo", "foo"]}, dtype=object_dtype
    )
    with pytest.raises(TypeError, match=r"unsupported operand type\(s\) for -"):
        df.groupby("a")["b"].diff()


def test_empty_shift_with_fill():
    # GH 41264, single-index check
    df = pd.DataFrame(columns=["a", "b", "c"])
    shifted = df.groupby(["a"]).shift(1)
    shifted_with_fill = df.groupby(["a"]).shift(1, fill_value=0)
    tm.assert_frame_equal(shifted, shifted_with_fill)
    tm.assert_index_equal(shifted.index, shifted_with_fill.index)


def test_multindex_empty_shift_with_fill():
    # GH 41264, multi-index check
    df = pd.DataFrame(columns=["a", "b", "c"])
    shifted = df.groupby(["a", "b"]).shift(1)
    shifted_with_fill = df.groupby(["a", "b"]).shift(1, fill_value=0)
    tm.assert_frame_equal(shifted, shifted_with_fill)
    tm.assert_index_equal(shifted.index, shifted_with_fill.index)


def test_shift_periods_freq():
    # GH 54093
    data = {"a": [1, 2, 3, 4, 5, 6], "b": [0, 0, 0, 1, 1, 1]}
    df = pd.DataFrame(data, index=pd.date_range(start="20100101", periods=6))
    result = df.groupby(df.index).shift(periods=-2, freq="D")
    expected = pd.DataFrame(data, index=pd.date_range(start="2009-12-30", periods=6))
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("periods", [1, [1, 2]])
def test_shift_freq_excludes_grouping_column(periods):
    # GH#46944
    df = pd.DataFrame(
        {"a": [1, 1, 2, 2], "b": [1.0, 2.0, 4.0, 8.0]},
        index=pd.date_range("2020-01-01", periods=4),
    )
    result = df.groupby("a").shift(periods, freq="D")
    expected = df[["b"]].shift(periods, freq="D")
    tm.assert_frame_equal(result, expected)


def test_shift_freq_no_group_keys_in_index(frame_or_series):
    # GH#23918
    obj = frame_or_series(range(4), index=pd.date_range("2018-01-01", periods=4))
    result = obj.groupby([1, 1, 2, 2]).shift(freq="D")
    expected = obj.shift(freq="D")
    tm.assert_equal(result, expected)


def test_shift_disallow_freq_and_fill_value():
    # GH 53832
    data = {"a": [1, 2, 3, 4, 5, 6], "b": [0, 0, 0, 1, 1, 1]}
    df = pd.DataFrame(data, index=pd.date_range(start="20100101", periods=6))
    msg = "Passing a 'freq' together with a 'fill_value'"
    with pytest.raises(ValueError, match=msg):
        df.groupby(df.index).shift(periods=-2, freq="D", fill_value="1")


def test_shift_disallow_suffix_if_periods_is_int():
    # GH#44424
    data = {"a": [1, 2, 3, 4, 5, 6], "b": [0, 0, 0, 1, 1, 1]}
    df = pd.DataFrame(data)
    msg = "Cannot specify `suffix` if `periods` is an int."
    with pytest.raises(ValueError, match=msg):
        df.groupby("b").shift(1, suffix="fails")


def test_group_shift_with_multiple_periods():
    # GH#44424
    df = pd.DataFrame({"a": [1, 2, 3, 3, 2], "b": [True, True, False, False, True]})

    shifted_df = df.groupby("b")[["a"]].shift([0, 1])
    expected_df = pd.DataFrame(
        {"a_0": [1, 2, 3, 3, 2], "a_1": [np.nan, 1.0, np.nan, 3.0, 2.0]}
    )
    tm.assert_frame_equal(shifted_df, expected_df)

    # series
    shifted_series = df.groupby("b")["a"].shift([0, 1])
    tm.assert_frame_equal(shifted_series, expected_df)


def test_group_shift_with_multiple_periods_and_freq():
    # GH#44424
    df = pd.DataFrame(
        {"a": [1, 2, 3, 4, 5], "b": [True, True, False, False, True]},
        index=pd.date_range("1/1/2000", periods=5, freq="h"),
    )
    shifted_df = df.groupby("b")[["a"]].shift(
        [0, 1],
        freq="h",
    )
    expected_df = pd.DataFrame(
        {
            "a_0": [1.0, 2.0, 3.0, 4.0, 5.0, np.nan],
            "a_1": [
                np.nan,
                1.0,
                2.0,
                3.0,
                4.0,
                5.0,
            ],
        },
        index=pd.date_range("1/1/2000", periods=6, freq="h"),
    )
    tm.assert_frame_equal(shifted_df, expected_df)


def test_group_shift_with_multiple_periods_and_fill_value():
    # GH#44424
    df = pd.DataFrame(
        {"a": [1, 2, 3, 4, 5], "b": [True, True, False, False, True]},
    )
    shifted_df = df.groupby("b")[["a"]].shift([0, 1], fill_value=-1)
    expected_df = pd.DataFrame(
        {"a_0": [1, 2, 3, 4, 5], "a_1": [-1, 1, -1, 3, 2]},
    )
    tm.assert_frame_equal(shifted_df, expected_df)


def test_group_shift_with_multiple_periods_and_both_fill_and_freq_deprecated():
    # GH#44424
    df = pd.DataFrame(
        {"a": [1, 2, 3, 4, 5], "b": [True, True, False, False, True]},
        index=pd.date_range("1/1/2000", periods=5, freq="h"),
    )
    msg = "Passing a 'freq' together with a 'fill_value'"
    with pytest.raises(ValueError, match=msg):
        df.groupby("b")[["a"]].shift([1, 2], fill_value=1, freq="h")


def test_groupby_shift_multiple_periods_unsorted_index():
    # https://github.com/pandas-dev/pandas/pull/62843
    idx = pd.date_range("1/1/2000", periods=4, freq="h")
    df = pd.DataFrame(
        {"a": [1, 2, 3], "b": [True, True, False]},
        index=[idx[2], idx[0], idx[1]],
    )
    result = df.groupby("b")[["a"]].shift([0, 1], freq="h")
    expected = pd.DataFrame(
        {
            "a_0": [1.0, 2.0, 3.0, np.nan],
            "a_1": [3.0, np.nan, 2.0, 1.0],
        },
        index=[idx[2], idx[0], idx[1], idx[3]],
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "periods, expected_values",
    [
        (-1, [4.0, np.nan, 8.0, np.nan]),
        (0, [1.0, np.nan, 4.0, 8.0]),
        (1, [np.nan, np.nan, 1.0, 4.0]),
    ],
)
def test_shift_na_key(periods, expected_values):
    # GH#70996
    df = pd.DataFrame({"key": [1, np.nan, 1, 1], "val": [1.0, 2.0, 4.0, 8.0]})
    result = df.groupby("key").shift(periods=periods)
    expected = pd.DataFrame({"val": expected_values})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "periods, expected_values",
    [
        (-1, [-3.0, np.nan, -4.0, np.nan]),
        (0, [0.0, np.nan, 0.0, 0.0]),
        (1, [np.nan, np.nan, 3.0, 4.0]),
    ],
)
def test_diff_na_key(periods, expected_values):
    # GH#70996
    df = pd.DataFrame({"key": [1, np.nan, 1, 1], "val": [1.0, 2.0, 4.0, 8.0]})
    result = df.groupby("key").diff(periods=periods)
    expected = pd.DataFrame({"val": expected_values})
    tm.assert_frame_equal(result, expected)


def test_shift_na_key_periods_zero_fill_value():
    # GH#70996
    df = pd.DataFrame({"key": [1, np.nan, 1], "val": [1.0, 2.0, 4.0]})
    result = df.groupby("key").shift(periods=0, fill_value=-1.0)
    expected = pd.DataFrame({"val": [1.0, -1.0, 4.0]})
    tm.assert_frame_equal(result, expected)
