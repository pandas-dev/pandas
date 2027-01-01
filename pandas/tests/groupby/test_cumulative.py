from decimal import Decimal

import numpy as np
import pytest

from pandas.errors import (
    Pandas4Warning,
    UnsupportedFunctionCall,
)
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm


@pytest.fixture(
    params=[np.int32, np.int64, np.float32, np.float64, "Int64", "Float64"],
    ids=["np.int32", "np.int64", "np.float32", "np.float64", "Int64", "Float64"],
)
def dtypes_for_minmax(request):
    """
    Fixture of dtypes with min and max values used for testing
    cummin and cummax
    """
    dtype = request.param

    np_type = dtype
    if dtype == "Int64":
        np_type = np.int64
    elif dtype == "Float64":
        np_type = np.float64

    min_val = (
        np.iinfo(np_type).min
        if np.dtype(np_type).kind == "i"
        else np.finfo(np_type).min
    )
    max_val = (
        np.iinfo(np_type).max
        if np.dtype(np_type).kind == "i"
        else np.finfo(np_type).max
    )

    return (dtype, min_val, max_val)


def test_groupby_cumprod():
    # GH 4095
    df = pd.DataFrame({"key": ["b"] * 10, "value": 2})

    actual = df.groupby("key")["value"].cumprod()
    expected = df.groupby("key", group_keys=False)["value"].apply(lambda x: x.cumprod())
    expected.name = "value"
    tm.assert_series_equal(actual, expected)

    df = pd.DataFrame({"key": ["b"] * 100, "value": 2})
    df["value"] = df["value"].astype(float)
    actual = df.groupby("key")["value"].cumprod()
    expected = df.groupby("key", group_keys=False)["value"].apply(lambda x: x.cumprod())
    expected.name = "value"
    tm.assert_series_equal(actual, expected)


def test_groupby_cumprod_overflow():
    # GH#37493 if we overflow we return garbage consistent with numpy
    df = pd.DataFrame({"key": ["b"] * 4, "value": 100_000})
    actual = df.groupby("key")["value"].cumprod()
    expected = pd.Series(
        [100_000, 10_000_000_000, 1_000_000_000_000_000, 7766279631452241920],
        name="value",
    )
    tm.assert_series_equal(actual, expected)

    numpy_result = df.groupby("key", group_keys=False)["value"].apply(
        lambda x: x.cumprod()
    )
    numpy_result.name = "value"
    tm.assert_series_equal(actual, numpy_result)


@pytest.mark.parametrize(
    "dtype",
    [
        "float64",
        "float32",
        "Float64",
        pytest.param("double[pyarrow]", marks=td.skip_if_no("pyarrow")),
    ],
)
def test_groupby_cumsum_infinity(dtype):
    # GH#73117 a group's cumulative sum stays infinite after reaching infinity
    big = float(np.finfo(np.float32 if dtype == "float32" else np.float64).max)
    values = [np.inf, -np.inf, big, 1.0, 2.0, big, 3.0, 4.0, 5.0, -np.inf, np.inf, 6.0]
    keys = [0, 1, 2, 0, 1, 2, 0, 1, 2, 3, 3, 3]
    ser = pd.Series(values, dtype=dtype)
    result = ser.groupby(keys).cumsum()
    inf, nan = np.inf, np.nan
    expected = pd.Series(
        [inf, -inf, big, inf, -inf, inf, inf, -inf, inf, -inf, nan, nan],
        dtype=dtype,
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "skipna, expected",
    [(True, [np.inf, np.nan, np.inf]), (False, [np.inf, np.nan, np.nan])],
)
def test_groupby_cumsum_infinity_skipna(skipna, expected):
    # GH#73117 with skipna=True, a missing value doesn't reset an infinite sum
    ser = pd.Series([np.inf, np.nan, 1.0])
    result = ser.groupby([0, 0, 0]).cumsum(skipna=skipna)
    tm.assert_series_equal(result, pd.Series(expected))
    tm.assert_series_equal(result, ser.cumsum(skipna=skipna))


def test_groupby_cumprod_nan_influences_other_columns():
    # GH#48064
    df = pd.DataFrame(
        {
            "a": 1,
            "b": [1, np.nan, 2],
            "c": [1, 2, 3.0],
        }
    )
    result = df.groupby("a").cumprod(numeric_only=True, skipna=False)
    expected = pd.DataFrame({"b": [1, np.nan, np.nan], "c": [1, 2, 6.0]})
    tm.assert_frame_equal(result, expected)


def test_cummin(dtypes_for_minmax):
    dtype = dtypes_for_minmax[0]

    # GH 15048
    base_df = pd.DataFrame(
        {"A": [1, 1, 1, 1, 2, 2, 2, 2], "B": [3, 4, 3, 2, 2, 3, 2, 1]}
    )
    expected_mins = [3, 3, 3, 2, 2, 2, 2, 1]

    df = base_df.astype(dtype)
    expected = pd.DataFrame({"B": expected_mins}).astype(dtype)
    result = df.groupby("A").cummin()
    tm.assert_frame_equal(result, expected)
    result = df.groupby("A", group_keys=False).B.apply(lambda x: x.cummin()).to_frame()
    tm.assert_frame_equal(result, expected)


def test_cummin_min_value_for_dtype(dtypes_for_minmax):
    dtype = dtypes_for_minmax[0]
    min_val = dtypes_for_minmax[1]

    # GH 15048
    base_df = pd.DataFrame(
        {"A": [1, 1, 1, 1, 2, 2, 2, 2], "B": [3, 4, 3, 2, 2, 3, 2, 1]}
    )
    expected_mins = [3, 3, 3, 2, 2, 2, 2, 1]
    expected = pd.DataFrame({"B": expected_mins}).astype(dtype)
    df = base_df.astype(dtype)
    df.loc[[2, 6], "B"] = min_val
    df.loc[[1, 5], "B"] = min_val + 1
    expected.loc[[2, 3, 6, 7], "B"] = min_val
    expected.loc[[1, 5], "B"] = min_val + 1  # should not be rounded to min_val
    result = df.groupby("A").cummin()
    tm.assert_frame_equal(result, expected, check_exact=True)
    expected = (
        df.groupby("A", group_keys=False).B.apply(lambda x: x.cummin()).to_frame()
    )
    tm.assert_frame_equal(result, expected, check_exact=True)


def test_cummin_nan_in_some_values(dtypes_for_minmax):
    # Explicit cast to float to avoid implicit cast when setting nan
    base_df = pd.DataFrame(
        {"A": [1, 1, 1, 1, 2, 2, 2, 2], "B": [3, 4, 3, 2, 2, 3, 2, 1]}
    )
    base_df = base_df.astype({"B": "float"})
    base_df.loc[[0, 2, 4, 6], "B"] = np.nan
    expected = pd.DataFrame({"B": [np.nan, 4, np.nan, 2, np.nan, 3, np.nan, 1]})
    result = base_df.groupby("A").cummin()
    tm.assert_frame_equal(result, expected)
    expected = (
        base_df.groupby("A", group_keys=False).B.apply(lambda x: x.cummin()).to_frame()
    )
    tm.assert_frame_equal(result, expected)


def test_cummin_datetime():
    # GH 15561
    df = pd.DataFrame({"a": [1], "b": pd.to_datetime(["2001"])})
    expected = pd.Series(pd.to_datetime("2001"), index=[0], name="b")

    result = df.groupby("a")["b"].cummin()
    tm.assert_series_equal(expected, result)


def test_cummin_getattr_series():
    # GH 15635
    df = pd.DataFrame({"a": [1, 2, 1], "b": [1, 2, 2]})
    result = df.groupby("a").b.cummin()
    expected = pd.Series([1, 2, 1], name="b")
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("method", ["cummin", "cummax"])
@pytest.mark.parametrize("dtype", ["UInt64", "Int64", "Float64", "float", "boolean"])
def test_cummin_max_all_nan_column(method, dtype):
    item = np.nan if dtype == "float" else pd.NA
    base_df = pd.DataFrame({"A": [1, 1, 1, 1, 2, 2, 2, 2], "B": [item] * 8})
    base_df["B"] = base_df["B"].astype(dtype)
    grouped = base_df.groupby("A")

    expected = pd.DataFrame({"B": [item] * 8}, dtype=dtype)
    result = getattr(grouped, method)()
    tm.assert_frame_equal(expected, result)

    result = getattr(grouped["B"], method)().to_frame()
    tm.assert_frame_equal(expected, result)


@pytest.mark.parametrize("method", ["cummin", "cummax"])
def test_cummin_max_nan_with_mask_propagates(method, using_nan_is_na):
    # GH#59106 an unmasked NaN propagates instead of leaking the inf/-inf seed
    values = np.array([np.nan, 1.0, 2.0, 3.0])
    ser = pd.Series(pd.arrays.FloatingArray(values, np.zeros(4, dtype=bool)))
    result = getattr(ser.groupby([1, 1, 1, 2]), method)()
    item = pd.NA if using_nan_is_na else np.nan
    expected = pd.Series([item, item, item, 3.0], dtype="Float64")
    tm.assert_series_equal(result, expected)


def test_cummax(dtypes_for_minmax):
    dtype = dtypes_for_minmax[0]

    # GH 15048
    base_df = pd.DataFrame(
        {"A": [1, 1, 1, 1, 2, 2, 2, 2], "B": [3, 4, 3, 2, 2, 3, 2, 1]}
    )
    expected_maxs = [3, 4, 4, 4, 2, 3, 3, 3]

    df = base_df.astype(dtype)

    expected = pd.DataFrame({"B": expected_maxs}).astype(dtype)
    result = df.groupby("A").cummax()
    tm.assert_frame_equal(result, expected)
    result = df.groupby("A", group_keys=False).B.apply(lambda x: x.cummax()).to_frame()
    tm.assert_frame_equal(result, expected)


def test_cummax_min_value_for_dtype(dtypes_for_minmax):
    dtype = dtypes_for_minmax[0]
    max_val = dtypes_for_minmax[2]

    # GH 15048
    base_df = pd.DataFrame(
        {"A": [1, 1, 1, 1, 2, 2, 2, 2], "B": [3, 4, 3, 2, 2, 3, 2, 1]}
    )
    expected_maxs = [3, 4, 4, 4, 2, 3, 3, 3]

    df = base_df.astype(dtype)
    df.loc[[2, 6], "B"] = max_val
    expected = pd.DataFrame({"B": expected_maxs}).astype(dtype)
    expected.loc[[2, 3, 6, 7], "B"] = max_val
    result = df.groupby("A").cummax()
    tm.assert_frame_equal(result, expected)
    expected = (
        df.groupby("A", group_keys=False).B.apply(lambda x: x.cummax()).to_frame()
    )
    tm.assert_frame_equal(result, expected)


def test_cummax_nan_in_some_values(dtypes_for_minmax):
    # Test nan in some values
    # Explicit cast to float to avoid implicit cast when setting nan
    base_df = pd.DataFrame(
        {"A": [1, 1, 1, 1, 2, 2, 2, 2], "B": [3, 4, 3, 2, 2, 3, 2, 1]}
    )
    base_df = base_df.astype({"B": "float"})
    base_df.loc[[0, 2, 4, 6], "B"] = np.nan
    expected = pd.DataFrame({"B": [np.nan, 4, np.nan, 4, np.nan, 3, np.nan, 3]})
    result = base_df.groupby("A").cummax()
    tm.assert_frame_equal(result, expected)
    expected = (
        base_df.groupby("A", group_keys=False).B.apply(lambda x: x.cummax()).to_frame()
    )
    tm.assert_frame_equal(result, expected)


def test_cummax_datetime():
    # GH 15561
    df = pd.DataFrame({"a": [1], "b": pd.to_datetime(["2001"])})
    expected = pd.Series(pd.to_datetime("2001"), index=[0], name="b")

    result = df.groupby("a")["b"].cummax()
    tm.assert_series_equal(expected, result)


def test_cummax_getattr_series():
    # GH 15635
    df = pd.DataFrame({"a": [1, 2, 1], "b": [2, 1, 1]})
    result = df.groupby("a").b.cummax()
    expected = pd.Series([2, 1, 2], name="b")
    tm.assert_series_equal(result, expected)


def test_cummax_i8_at_implementation_bound():
    # the minimum value used to be treated as NPY_NAT+1 instead of NPY_NAT
    #  for int64 dtype GH#46382
    ser = pd.Series([pd.NaT._value + n for n in range(5)])
    df = pd.DataFrame({"A": 1, "B": ser, "C": ser._values.view("M8[ns]")})
    gb = df.groupby("A")

    res = gb.cummax()
    exp = df[["B", "C"]]
    tm.assert_frame_equal(res, exp)


@pytest.mark.parametrize("method", ["cummin", "cummax"])
@pytest.mark.parametrize("dtype", ["float", "Int64", "Float64"])
@pytest.mark.parametrize(
    "groups,expected_data",
    [
        ([1, 1, 1], [1, None, None]),
        ([1, 2, 3], [1, None, 2]),
        ([1, 3, 3], [1, None, None]),
    ],
)
def test_cummin_max_skipna(method, dtype, groups, expected_data):
    # GH-34047
    df = pd.DataFrame({"a": pd.Series([1, None, 2], dtype=dtype)})
    orig = df.copy()
    gb = df.groupby(groups)["a"]

    result = getattr(gb, method)(skipna=False)
    expected = pd.Series(expected_data, dtype=dtype, name="a")

    # check we didn't accidentally alter df
    tm.assert_frame_equal(df, orig)

    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("method", ["cummin", "cummax"])
def test_cummin_max_skipna_multiple_cols(method):
    # Ensure missing value in "a" doesn't cause "b" to be nan-filled
    df = pd.DataFrame({"a": [np.nan, 2.0, 2.0], "b": [2.0, 2.0, 2.0]})
    gb = df.groupby([1, 1, 1])[["a", "b"]]

    result = getattr(gb, method)(skipna=False)
    expected = pd.DataFrame({"a": [np.nan, np.nan, np.nan], "b": [2.0, 2.0, 2.0]})

    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("func", ["cumprod", "cumsum"])
def test_numpy_compat(func):
    # see gh-12811
    df = pd.DataFrame({"A": [1, 2, 1], "B": [1, 2, 3]})
    g = df.groupby("A")

    msg = "numpy operations are not valid with groupby"

    with tm.assert_produces_warning(Pandas4Warning, match="will be keyword-only"):
        with pytest.raises(UnsupportedFunctionCall, match=msg):
            getattr(g, func)(1, 2, 3)
    with pytest.raises(UnsupportedFunctionCall, match=msg):
        getattr(g, func)(foo=1)


@pytest.mark.parametrize("func", ["cummin", "cummax"])
def test_kwargs_deprecated(func):
    # GH#50407
    df = pd.DataFrame({"A": [1, 2, 1], "B": [1, 2, 3]})
    gb = df.groupby("A")

    msg = "Passing additional arguments to GroupBy"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        getattr(gb, func)(foo=1)


@pytest.mark.parametrize(
    "klass,msg",
    [
        ("SeriesGroupBy", "Passing additional arguments to SeriesGroupBy.take"),
        ("DataFrameGroupBy", "Passing additional arguments to DataFrameGroupBy.take"),
    ],
)
def test_take_kwargs_deprecated(klass, msg):
    # GH#50407
    df = pd.DataFrame({"a": [1, 1, 2], "b": [1, 2, 3]})
    if klass == "SeriesGroupBy":
        gb = df.groupby("a")["b"]
    else:
        gb = df.groupby("a")

    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        with pytest.raises(TypeError, match="got an unexpected keyword argument"):
            gb.take([0], foo=1)


@td.skip_if_32bit
@pytest.mark.parametrize("method", ["cummin", "cummax"])
@pytest.mark.parametrize(
    "dtype,val", [("UInt64", np.iinfo("uint64").max), ("Int64", 2**53 + 1)]
)
def test_nullable_int_not_cast_as_float(method, dtype, val):
    data = [val, pd.NA]
    df = pd.DataFrame({"grp": [1, 1], "b": data}, dtype=dtype)
    grouped = df.groupby("grp")

    result = grouped.transform(method)
    expected = pd.DataFrame({"b": data}, dtype=dtype)

    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "method,expected_values",
    [
        ("cumprod", [2, pd.NA, 8]),
        ("cummin", [2, pd.NA, 2]),
        ("cummax", [2, pd.NA, 4]),
    ],
)
def test_nullable_int_dtype_preserved_with_na_group_key(method, expected_values):
    # GH#65550
    df = pd.DataFrame(
        {"key": ["a", None, "a"], "val": pd.Series([2, 3, 4], dtype="Int64")}
    )
    gb = df.groupby("key")["val"]

    result = getattr(gb, method)()
    expected = pd.Series(expected_values, dtype="Int64", name="val")
    tm.assert_series_equal(result, expected)


def test_cumprod_nullable_int_no_precision_loss_with_na_group_key():
    # GH#65550
    df = pd.DataFrame(
        {
            "key": ["a", pd.NA],
            "val": pd.array([9007199254740993, 0], dtype="Int64"),
        }
    )
    gb = df.groupby("key")["val"]

    result = gb.cumprod()
    expected = pd.Series([9007199254740993, pd.NA], dtype="Int64", name="val")
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "method,expected_values",
    [
        ("cumsum", [1, None, None, 4]),
        ("cummin", [1, None, None, 1]),
        ("cummax", [1, None, None, 3]),
    ],
)
def test_timedelta_with_na_group_key(method, expected_values, unit):
    # GH#69923
    ser = pd.Series(pd.to_timedelta([1, None, 2, 3], unit="h").as_unit(unit))
    df = pd.DataFrame({"key": [0, 0, np.nan, 0], "val": ser})
    gb = df.groupby("key")["val"]

    result = getattr(gb, method)()
    expected = pd.Series(
        pd.to_timedelta(expected_values, unit="h").as_unit(unit), name="val"
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "method,expected_values",
    [
        ("cummin", ["2024-01-02", None, None, "2024-01-02"]),
        ("cummax", ["2024-01-02", None, None, "2024-01-03"]),
    ],
)
@pytest.mark.parametrize("tz", [None, "UTC"])
def test_datetime_cummin_max_with_na_group_key(method, expected_values, tz, unit):
    # GH#69923
    dti = pd.DatetimeIndex(["2024-01-02", None, "2024-01-01", "2024-01-03"], tz=tz)
    df = pd.DataFrame({"key": [0, 0, np.nan, 0], "val": dti.as_unit(unit)})
    gb = df.groupby("key")["val"]

    result = getattr(gb, method)()
    expected = pd.Series(
        pd.DatetimeIndex(expected_values, tz=tz).as_unit(unit), name="val"
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "method,expected_values",
    [
        ("cummin", ["2024-01-02", None, None, "2024-01-02"]),
        ("cummax", ["2024-01-02", None, None, "2024-01-03"]),
    ],
)
def test_period_cummin_max_with_na_group_key(method, expected_values):
    # GH#69923
    pi = pd.PeriodIndex(["2024-01-02", None, "2024-01-01", "2024-01-03"], freq="D")
    df = pd.DataFrame({"key": [0, 0, np.nan, 0], "val": pi})
    gb = df.groupby("key")["val"]

    result = getattr(gb, method)()
    expected = pd.Series(pd.PeriodIndex(expected_values, freq="D"), name="val")
    tm.assert_series_equal(result, expected)


def test_datetime_cummax_no_precision_loss_with_na_group_key():
    # GH#69923
    dti = pd.DatetimeIndex(
        ["2024-01-01 00:00:00.000000001", "2024-01-01 00:00:00.000000002"]
    )
    df = pd.DataFrame({"key": [0, np.nan], "val": dti})
    gb = df.groupby("key")["val"]

    result = gb.cummax()
    expected = pd.Series([dti[0], pd.NaT], name="val")
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "method, expected_values",
    [
        ("cumsum", ["b", "ba", "c", np.nan, "ce"]),
        ("cummin", ["b", "a", "c", np.nan, "c"]),
        ("cummax", ["b", "b", "c", np.nan, "e"]),
    ],
)
def test_cumulative_strings(any_string_dtype, method, expected_values):
    # GH#49758
    ser = pd.Series(["b", "a", "c", "d", "e"], dtype=any_string_dtype)
    result = getattr(ser.groupby([0, 0, 1, np.nan, 1]), method)()
    expected = pd.Series(expected_values, dtype=any_string_dtype)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "method, skipna, expected_values",
    [
        ("cumsum", True, ["b", None, "ba"]),
        ("cumsum", False, ["b", None, None]),
        ("cummin", True, ["b", None, "a"]),
        ("cummin", False, ["b", None, None]),
        ("cummax", True, ["b", None, "b"]),
        ("cummax", False, ["b", None, None]),
    ],
)
def test_cumulative_strings_skipna(
    string_dtype_no_object, method, skipna, expected_values
):
    # GH#49758
    df = pd.DataFrame({"a": pd.Series(["b", None, "a"], dtype=string_dtype_no_object)})
    result = getattr(df.groupby([0, 0, 0]), method)(skipna=skipna)
    expected = pd.DataFrame(
        {"a": pd.Series(expected_values, dtype=string_dtype_no_object)}
    )
    tm.assert_frame_equal(result, expected)
    result = getattr(df["a"].groupby([0, 0, 0]), method)(skipna=skipna)
    tm.assert_series_equal(result, expected["a"])


@pytest.mark.parametrize("method", ["cumsum", "cummin", "cummax"])
def test_cumulative_strings_all_na_keys(any_string_dtype, method):
    # GH#49758 no group is observed, so every row is NA
    ser = pd.Series(["b", "a"], dtype=any_string_dtype)
    result = getattr(ser.groupby([np.nan, np.nan]), method)()
    expected = pd.Series([np.nan, np.nan], dtype=any_string_dtype)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "method, expected_values",
    [
        ("cumsum", [2, 3, 6, 4]),
        ("cumprod", [2, 3, 8, 3]),
        ("cummin", [2, 3, 2, 1]),
        ("cummax", [2, 3, 4, 3]),
    ],
)
def test_cumulative_object_frame(method, expected_values):
    # GH#49758 the two object columns share a block
    values = [Decimal(x) for x in [2, 3, 4, 1]]
    df = pd.DataFrame({"key": [0, 1, 0, 1], "a": values, "b": values})
    result = getattr(df.groupby("key"), method)()
    expected_col = [Decimal(x) for x in expected_values]
    expected = pd.DataFrame({"a": expected_col, "b": expected_col})
    tm.assert_frame_equal(result, expected)


def test_cython_api2(as_index):
    # this takes the fast apply path

    # cumsum (GH5614)
    # GH 5755 - cumsum is a transformer and should ignore as_index
    df = pd.DataFrame(
        [[1, 2, np.nan], [1, np.nan, 9], [3, 4, 9]], columns=["A", "B", "C"]
    )
    expected = pd.DataFrame([[2, np.nan], [np.nan, 9], [4, 9]], columns=["B", "C"])
    result = df.groupby("A", as_index=as_index).cumsum()
    tm.assert_frame_equal(result, expected)
