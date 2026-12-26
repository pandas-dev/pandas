from datetime import (
    UTC,
    datetime,
    timedelta,
)
import decimal
import re

import numpy as np
from numpy import iinfo
import pytest

import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm


@pytest.fixture(params=[None, "raise", "coerce"])
def errors(request):
    return request.param


@pytest.fixture(params=[True, False])
def signed(request):
    return request.param


@pytest.fixture(params=[lambda x: x, str], ids=["identity", "str"])
def transform(request):
    return request.param


@pytest.fixture(params=[47393996303418497800, 100000000000000000000])
def large_val(request):
    return request.param


@pytest.fixture(params=[True, False])
def multiple_elts(request):
    return request.param


def _to_numpy_array(x):
    import warnings

    from pandas.errors import Pandas4Warning

    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*values.*", category=Pandas4Warning)
        return np.array(pd.Index(x).values)


@pytest.fixture(
    params=[
        (lambda x: pd.Index(x, name="idx"), tm.assert_index_equal),
        (lambda x: pd.Series(x, name="ser"), tm.assert_series_equal),
        (_to_numpy_array, tm.assert_numpy_array_equal),
    ]
)
def transform_assert_equal(request):
    return request.param


@pytest.mark.parametrize(
    "input_kwargs,result_kwargs",
    [
        ({}, {"dtype": np.int64}),
        ({"errors": "coerce", "downcast": "integer"}, {"dtype": np.int8}),
    ],
)
def test_empty(input_kwargs, result_kwargs):
    # see gh-16302
    ser = pd.Series([], dtype=object)
    result = pd.to_numeric(ser, **input_kwargs)

    expected = pd.Series([], **result_kwargs)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "infer_string", [False, pytest.param(True, marks=td.skip_if_no("pyarrow"))]
)
@pytest.mark.parametrize("last_val", ["7", 7])
@pytest.mark.filterwarnings(
    "ignore:The 'future.infer_string' option:pandas.errors.Pandas4Warning"
)
def test_series(last_val, infer_string):
    with pd.option_context("future.infer_string", infer_string):
        ser = pd.Series(["1", "-3.14", last_val])
        result = pd.to_numeric(ser)

    expected = pd.Series([1, -3.14, 7])
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "data",
    [
        [1, 3, 4, 5],
        [1.0, 3.0, 4.0, 5.0],
        # Bool is regarded as numeric.
        [True, False, True, True],
    ],
)
def test_series_numeric(data):
    ser = pd.Series(data, index=list("ABCD"), name="EFG")

    result = pd.to_numeric(ser)
    tm.assert_series_equal(result, ser)


@pytest.mark.parametrize(
    "data,msg",
    [
        ([1, -3.14, "apple"], "Unable to parse string 'apple' at position 2"),
        (
            ["orange", 1, -3.14, "apple"],
            "Unable to parse string 'orange' at position 0",
        ),
    ],
)
def test_error(data, msg):
    ser = pd.Series(data)

    with pytest.raises(ValueError, match=msg):
        pd.to_numeric(ser, errors="raise")


@pytest.mark.parametrize(
    "value,expected",
    [
        # repr()-ing the value itself would carry the numpy wrapper type into
        # the message, e.g. np.str_('apple')
        (np.str_("apple"), "'apple'"),
        (np.bytes_(b"apple"), "b'apple'"),
        # decoding the bytes to name them would raise on this one
        (b"\xff\xfe", r"b'\xff\xfe'"),
    ],
)
def test_error_names_the_value_exactly(value, expected):
    # GH#66524 - the message names the underlying value, so it is neither
    # widened to the type of the object holding it nor narrowed by a decode.
    ser = pd.Series([value], dtype=object)

    msg = re.escape(f"Unable to parse string {expected} at position 0")
    with pytest.raises(ValueError, match=msg):
        pd.to_numeric(ser)


def test_coerce_unhashable_nested_tuple():
    # GH#69916 - an empty na_values set must not trigger a hash lookup.
    ser = pd.Series([1, (1, [2])], dtype=object)

    result = pd.to_numeric(ser, errors="coerce")

    expected = pd.Series([1.0, np.nan])
    tm.assert_series_equal(result, expected)


def test_zero_dim_ndarray_elements(errors):
    # GH#47408 - a 0-dimensional array converts as the scalar it holds instead
    # of tripping the len() check meant for empty containers.
    kwargs = {"errors": errors} if errors is not None else {}
    ser = pd.Series([3, np.array(2.1), np.array(4)], dtype=object)

    result = pd.to_numeric(ser, **kwargs)

    expected = pd.Series([3.0, 2.1, 4.0])
    tm.assert_series_equal(result, expected)


def test_zero_dim_ndarray_with_unparsable_string():
    # GH#47408
    ser = pd.Series([3, np.array(2.1), "a"], dtype=object)

    result = pd.to_numeric(ser, errors="coerce")
    expected = pd.Series([3.0, 2.1, np.nan])
    tm.assert_series_equal(result, expected)

    msg = "Unable to parse string 'a' at position 2"
    with pytest.raises(ValueError, match=msg):
        pd.to_numeric(ser, errors="raise")


def test_ignore_error():
    ser = pd.Series([1, -3.14, "apple"])
    result = pd.to_numeric(ser, errors="coerce")

    expected = pd.Series([1, -3.14, np.nan])
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "errors,exp",
    [
        ("raise", "Unable to parse string 'apple' at position 2"),
        # Coerces to float.
        ("coerce", [1.0, 0.0, np.nan]),
    ],
)
def test_bool_handling(errors, exp):
    ser = pd.Series([True, False, "apple"])

    if isinstance(exp, str):
        with pytest.raises(ValueError, match=exp):
            pd.to_numeric(ser, errors=errors)
    else:
        result = pd.to_numeric(ser, errors=errors)
        expected = pd.Series(exp)

        tm.assert_series_equal(result, expected)


def test_list():
    ser = ["1", "-3.14", "7"]
    res = pd.to_numeric(ser)

    expected = np.array([1, -3.14, 7])
    tm.assert_numpy_array_equal(res, expected)


@pytest.mark.parametrize(
    "data,arr_kwargs",
    [
        ([1, 3, 4, 5], {"dtype": np.int64}),
        ([1.0, 3.0, 4.0, 5.0], {}),
        # Boolean is regarded as numeric.
        ([True, False, True, True], {}),
    ],
)
def test_list_numeric(data, arr_kwargs):
    result = pd.to_numeric(data)
    expected = np.array(data, **arr_kwargs)
    tm.assert_numpy_array_equal(result, expected)


@pytest.mark.parametrize("kwargs", [{"dtype": "O"}, {}])
def test_numeric(kwargs):
    data = [1, -3.14, 7]

    ser = pd.Series(data, **kwargs)
    result = pd.to_numeric(ser)

    expected = pd.Series(data)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "columns",
    [
        # One column.
        "a",
        # Multiple columns.
        ["a", "b"],
    ],
)
def test_numeric_df_columns(columns):
    # see gh-14827
    df = pd.DataFrame(
        {
            "a": [1.2, decimal.Decimal("3.14"), decimal.Decimal("infinity"), "0.1"],
            "b": [1.0, 2.0, 3.0, 4.0],
        }
    )

    expected = pd.DataFrame({"a": [1.2, 3.14, np.inf, 0.1], "b": [1.0, 2.0, 3.0, 4.0]})
    df[columns] = df[columns].apply(pd.to_numeric)

    tm.assert_frame_equal(df, expected)


@pytest.mark.parametrize(
    "data,exp_data",
    [
        (
            [[decimal.Decimal("3.14"), 1.0], decimal.Decimal("1.6"), 0.1],
            [[3.14, 1.0], 1.6, 0.1],
        ),
        ([np.array([decimal.Decimal("3.14"), 1.0]), 0.1], [[3.14, 1.0], 0.1]),
    ],
)
def test_numeric_embedded_arr_likes(data, exp_data):
    # Test to_numeric with embedded lists and arrays
    df = pd.DataFrame({"a": data})
    df["a"] = df["a"].apply(pd.to_numeric)

    expected = pd.DataFrame({"a": exp_data})
    tm.assert_frame_equal(df, expected)


def test_all_nan():
    ser = pd.Series(["a", "b", "c"])
    result = pd.to_numeric(ser, errors="coerce")

    expected = pd.Series([np.nan, np.nan, np.nan])
    tm.assert_series_equal(result, expected)


def test_type_check(errors):
    # see gh-11776
    df = pd.DataFrame({"a": [1, -3.14, 7], "b": ["4", "5", "6"]})
    kwargs = {"errors": errors} if errors is not None else {}
    with pytest.raises(TypeError, match="1-d array"):
        pd.to_numeric(df, **kwargs)


@pytest.mark.parametrize("val", [1, 1.1, 20001])
def test_scalar(val, signed, transform):
    val = -val if signed else val
    assert pd.to_numeric(transform(val)) == float(val)


def test_really_large_scalar(large_val, signed, transform, errors):
    # see gh-24910
    kwargs = {"errors": errors} if errors is not None else {}
    val = -large_val if signed else large_val

    val = transform(val)

    expected = float(val) if errors == "coerce" else int(val)
    tm.assert_almost_equal(pd.to_numeric(val, **kwargs), expected)


def test_really_large_in_arr(large_val, signed, transform, multiple_elts, errors):
    # see gh-24910
    kwargs = {"errors": errors} if errors is not None else {}
    val = -large_val if signed else large_val
    val = transform(val)

    extra_elt = "string"
    arr = [val] + multiple_elts * [extra_elt]

    coercing = errors == "coerce"

    if errors in (None, "raise") and multiple_elts:
        msg = "Unable to parse string 'string' at position 1"

        with pytest.raises(ValueError, match=msg):
            pd.to_numeric(arr, **kwargs)
    else:
        result = pd.to_numeric(arr, **kwargs)

        exp_val = float(val) if (coercing) else int(val)
        expected = [exp_val]

        if multiple_elts:
            if coercing:
                expected.append(np.nan)
                exp_dtype = float
            else:
                expected.append(extra_elt)
                exp_dtype = object
        else:
            exp_dtype = float if isinstance(exp_val, float) else object

        tm.assert_almost_equal(result, np.array(expected, dtype=exp_dtype))


def test_really_large_in_arr_consistent(large_val, signed, multiple_elts, errors):
    # see gh-24910
    #
    # Even if we discover that we have to hold float, does not mean
    # we should be lenient on subsequent elements that fail to be integer.
    kwargs = {"errors": errors} if errors is not None else {}
    arr = [str(-large_val if signed else large_val)]

    if multiple_elts:
        arr.insert(0, large_val)

    result = pd.to_numeric(arr, **kwargs)
    expected = [float(i) if errors == "coerce" else int(i) for i in arr]
    exp_dtype = float if errors == "coerce" else object

    tm.assert_almost_equal(result, np.array(expected, dtype=exp_dtype))


@pytest.mark.parametrize(
    "errors,checker",
    [
        ("raise", "Unable to parse string 'fail' at position 0"),
        ("coerce", lambda x: np.isnan(x)),
    ],
)
def test_scalar_fail(errors, checker):
    scalar = "fail"

    if isinstance(checker, str):
        with pytest.raises(ValueError, match=checker):
            pd.to_numeric(scalar, errors=errors)
    else:
        assert checker(pd.to_numeric(scalar, errors=errors))


@pytest.mark.parametrize("data", [[1, 2, 3], [1.0, np.nan, 3, np.nan]])
def test_numeric_dtypes(data, transform_assert_equal):
    transform, assert_equal = transform_assert_equal
    data = transform(data)

    result = pd.to_numeric(data)
    assert_equal(result, data)


@pytest.mark.parametrize(
    "data,exp",
    [
        (["1", "2", "3"], np.array([1, 2, 3], dtype="int64")),
        (["1.5", "2.7", "3.4"], np.array([1.5, 2.7, 3.4])),
    ],
)
def test_str(data, exp, transform_assert_equal):
    transform, assert_equal = transform_assert_equal
    result = pd.to_numeric(transform(data))

    expected = transform(exp)
    assert_equal(result, expected)


def test_datetime_like(tz_naive_fixture, transform_assert_equal):
    transform, assert_equal = transform_assert_equal
    idx = pd.date_range("20130101", periods=3, tz=tz_naive_fixture)

    result = pd.to_numeric(transform(idx))
    expected = transform(idx.asi8)
    assert_equal(result, expected)


def test_timedelta(transform_assert_equal):
    transform, assert_equal = transform_assert_equal
    idx = pd.timedelta_range("1 days", periods=3, freq="D")

    result = pd.to_numeric(transform(idx))
    expected = transform(idx.asi8)
    assert_equal(result, expected)


def test_timedelta_pyarrow():
    # GH#69448
    pa = pytest.importorskip("pyarrow")
    ser = pd.Series([pd.Timedelta(1), None], dtype=pd.ArrowDtype(pa.duration("ns")))

    result = pd.to_numeric(ser)
    expected = pd.Series([1, None], dtype="int64[pyarrow]")
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "scalar",
    [
        pd.Timedelta(1, "D"),
        pd.Timestamp("2017-01-01T12"),
        pd.Timestamp("2017-01-01T12", tz="America/Los_Angeles"),
        datetime(2017, 1, 1, 12),
        datetime(2017, 1, 1, 12, tzinfo=UTC),
        np.datetime64("2017-01-01"),
        np.datetime64("2017-01-01T12", "ns"),
        timedelta(days=1),
        np.timedelta64(5, "ms"),
    ],
)
@pytest.mark.parametrize(
    "kwargs",
    [
        {},
        {"errors": "coerce"},
        {"downcast": "integer"},
        pytest.param({"dtype_backend": "pyarrow"}, marks=td.skip_if_no("pyarrow")),
    ],
)
def test_timedelta_timestamp_scalar(scalar, kwargs):
    # GH#59944, GH#43280
    result = pd.to_numeric(scalar, **kwargs)
    expected = pd.to_numeric(pd.Series(scalar), **kwargs)[0]
    assert type(result) is type(expected)  # np.timedelta64(5, "ms") == 5 is True
    assert result == expected


@pytest.mark.parametrize(
    "scalar",
    [
        pd.NaT,
        np.datetime64("NaT", "ns"),
        np.timedelta64("NaT", "ns"),
        timedelta.max,
        np.datetime64(10**12, "Y"),
        np.timedelta64(5, "Y"),
    ],
)
def test_unconvertible_datetimelike_scalar(scalar):
    # GH#43280 NaT, out of bounds and unsupported units respect errors=
    with pytest.raises(TypeError, match="Invalid object type"):
        pd.to_numeric(scalar)
    assert np.isnan(pd.to_numeric(scalar, errors="coerce"))


def test_period(request, transform_assert_equal):
    transform, assert_equal = transform_assert_equal

    idx = pd.period_range("2011-01", periods=3, freq="M", name="")
    inp = transform(idx)

    if isinstance(inp, np.ndarray):
        request.applymarker(
            pytest.mark.xfail(reason="Missing PeriodDtype support in to_numeric")
        )
    result = pd.to_numeric(inp)
    expected = transform(idx.asi8)
    assert_equal(result, expected)


@pytest.mark.parametrize(
    "errors,expected",
    [
        ("raise", "Invalid object type at position 0"),
        ("coerce", pd.Series([np.nan, 1.0, np.nan])),
    ],
)
def test_non_hashable(errors, expected):
    # see gh-13324
    ser = pd.Series([[10.0, 2], 1.0, "apple"])

    if isinstance(expected, str):
        with pytest.raises(TypeError, match=expected):
            pd.to_numeric(ser, errors=errors)
    else:
        result = pd.to_numeric(ser, errors=errors)
        tm.assert_series_equal(result, expected)


def test_downcast_invalid_cast():
    # see gh-13352
    data = ["1", 2, 3]
    invalid_downcast = "unsigned-integer"
    msg = "invalid downcasting method provided"

    with pytest.raises(ValueError, match=msg):
        pd.to_numeric(data, downcast=invalid_downcast)


def test_errors_invalid_value():
    # see gh-26466
    data = ["1", 2, 3]
    invalid_error_value = "invalid"
    msg = "invalid error value specified"

    with pytest.raises(ValueError, match=msg):
        pd.to_numeric(data, errors=invalid_error_value)


@pytest.mark.parametrize(
    "data",
    [
        ["1", 2, 3],
        [1, 2, 3],
        np.array(["1970-01-02", "1970-01-03", "1970-01-04"], dtype="datetime64[D]"),
    ],
)
@pytest.mark.parametrize(
    "kwargs,exp_dtype",
    [
        # Basic function tests.
        ({}, np.int64),
        ({"downcast": None}, np.int64),
        # Support below np.float32 is rare and far between.
        ({"downcast": "float"}, np.dtype(np.float32).char),
        # Basic dtype support.
        ({"downcast": "unsigned"}, np.dtype(np.typecodes["UnsignedInteger"][0])),
    ],
)
def test_downcast_basic(data, kwargs, exp_dtype):
    # see gh-13352
    result = pd.to_numeric(data, **kwargs)
    expected = np.array([1, 2, 3], dtype=exp_dtype)
    tm.assert_numpy_array_equal(result, expected)


@pytest.mark.parametrize("signed_downcast", ["integer", "signed"])
@pytest.mark.parametrize(
    "data",
    [
        ["1", 2, 3],
        [1, 2, 3],
        np.array(["1970-01-02", "1970-01-03", "1970-01-04"], dtype="datetime64[D]"),
    ],
)
def test_signed_downcast(data, signed_downcast):
    # see gh-13352
    smallest_int_dtype = np.dtype(np.typecodes["Integer"][0])
    expected = np.array([1, 2, 3], dtype=smallest_int_dtype)

    res = pd.to_numeric(data, downcast=signed_downcast)
    tm.assert_numpy_array_equal(res, expected)


def test_ignore_downcast_neg_to_unsigned():
    # Cannot cast to an unsigned integer
    # because we have a negative number.
    data = ["-1", 2, 3]
    expected = np.array([-1, 2, 3], dtype=np.int64)

    res = pd.to_numeric(data, downcast="unsigned")
    tm.assert_numpy_array_equal(res, expected)


# Warning in 32 bit platforms
@pytest.mark.parametrize("downcast", ["integer", "signed", "unsigned"])
@pytest.mark.parametrize(
    "data,expected",
    [
        (["1.1", 2, 3], np.array([1.1, 2, 3], dtype=np.float64)),
        (
            [10000.0, 20000, 3000, 40000.36, 50000, 50000.00],
            np.array(
                [10000.0, 20000, 3000, 40000.36, 50000, 50000.00], dtype=np.float64
            ),
        ),
    ],
)
def test_ignore_downcast_cannot_convert_float(data, expected, downcast):
    # Cannot cast to an integer (signed or unsigned)
    # because we have a float number.
    res = pd.to_numeric(data, downcast=downcast)
    tm.assert_numpy_array_equal(res, expected)


@pytest.mark.parametrize(
    "downcast,expected_dtype",
    [("integer", np.int16), ("signed", np.int16), ("unsigned", np.uint16)],
)
def test_downcast_not8bit(downcast, expected_dtype):
    # the smallest integer dtype need not be np.(u)int8
    data = ["256", 257, 258]

    expected = np.array([256, 257, 258], dtype=expected_dtype)
    res = pd.to_numeric(data, downcast=downcast)
    tm.assert_numpy_array_equal(res, expected)


@pytest.mark.parametrize(
    "dtype,downcast,min_max",
    [
        ("int8", "integer", [iinfo(np.int8).min, iinfo(np.int8).max]),
        ("int16", "integer", [iinfo(np.int16).min, iinfo(np.int16).max]),
        ("int32", "integer", [iinfo(np.int32).min, iinfo(np.int32).max]),
        ("int64", "integer", [iinfo(np.int64).min, iinfo(np.int64).max]),
        ("uint8", "unsigned", [iinfo(np.uint8).min, iinfo(np.uint8).max]),
        ("uint16", "unsigned", [iinfo(np.uint16).min, iinfo(np.uint16).max]),
        ("uint32", "unsigned", [iinfo(np.uint32).min, iinfo(np.uint32).max]),
        ("uint64", "unsigned", [iinfo(np.uint64).min, iinfo(np.uint64).max]),
        ("int16", "integer", [iinfo(np.int8).min, iinfo(np.int8).max + 1]),
        ("int32", "integer", [iinfo(np.int16).min, iinfo(np.int16).max + 1]),
        ("int64", "integer", [iinfo(np.int32).min, iinfo(np.int32).max + 1]),
        ("int16", "integer", [iinfo(np.int8).min - 1, iinfo(np.int16).max]),
        ("int32", "integer", [iinfo(np.int16).min - 1, iinfo(np.int32).max]),
        ("int64", "integer", [iinfo(np.int32).min - 1, iinfo(np.int64).max]),
        ("uint16", "unsigned", [iinfo(np.uint8).min, iinfo(np.uint8).max + 1]),
        ("uint32", "unsigned", [iinfo(np.uint16).min, iinfo(np.uint16).max + 1]),
        ("uint64", "unsigned", [iinfo(np.uint32).min, iinfo(np.uint32).max + 1]),
    ],
)
def test_downcast_limits(dtype, downcast, min_max):
    # see gh-14404: test the limits of each downcast.
    series = pd.to_numeric(pd.Series(min_max), downcast=downcast)
    assert series.dtype == dtype


def test_downcast_float64_to_float32():
    # GH-43693: Check float64 preservation when >= 16,777,217
    series = pd.Series([16777217.0, np.finfo(np.float64).max, np.nan], dtype=np.float64)
    result = pd.to_numeric(series, downcast="float")

    assert series.dtype == result.dtype


def test_downcast_uint64():
    # see gh-14422:
    # BUG: to_numeric doesn't work uint64 numbers
    ser = pd.Series([0, 9223372036854775808])
    result = pd.to_numeric(ser, downcast="unsigned")
    expected = pd.Series([0, 9223372036854775808], dtype=np.uint64)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "data,exp_data",
    [
        (
            [200, 300, "", "NaN", 30000000000000000000],
            [200, 300, np.nan, np.nan, 30000000000000000000],
        ),
        (
            ["12345678901234567890", "1234567890", "ITEM"],
            [12345678901234567890, 1234567890, np.nan],
        ),
    ],
)
def test_coerce_uint64_conflict(data, exp_data):
    # see gh-17007 and gh-17125
    #
    # Still returns float despite the uint64-nan conflict,
    # which would normally force the casting to object.
    result = pd.to_numeric(pd.Series(data), errors="coerce")
    expected = pd.Series(exp_data, dtype=float)
    tm.assert_series_equal(result, expected)


def test_non_coerce_uint64_conflict():
    # see gh-17007 and gh-17125
    #
    # For completeness.
    ser = pd.Series(["12345678901234567890", "1234567890", "ITEM"])

    with pytest.raises(ValueError, match="Unable to parse string"):
        pd.to_numeric(ser, errors="raise")


@pytest.mark.parametrize("dc1", ["integer", "float", "unsigned"])
@pytest.mark.parametrize("dc2", ["integer", "float", "unsigned"])
def test_downcast_empty(dc1, dc2):
    # GH32493

    tm.assert_numpy_array_equal(
        pd.to_numeric([], downcast=dc1),
        pd.to_numeric([], downcast=dc2),
        check_dtype=False,
    )


def test_failure_to_convert_uint64_string_to_NaN():
    # GH 32394
    result = pd.to_numeric("uint64", errors="coerce")
    assert np.isnan(result)

    ser = pd.Series([32, 64, np.nan])
    result = pd.to_numeric(pd.Series(["32", "64", "uint64"]), errors="coerce")
    tm.assert_series_equal(result, ser)


@pytest.mark.parametrize(
    "strrep",
    [
        "243.164",
        "245.968",
        "249.585",
        "259.745",
        "265.742",
        "272.567",
        "279.196",
        "280.366",
        "275.034",
        "271.351",
        "272.889",
        "270.627",
        "280.828",
        "290.383",
        "308.153",
        "319.945",
        "336.0",
        "344.09",
        "351.385",
        "356.178",
        "359.82",
        "361.03",
        "367.701",
        "380.812",
        "387.98",
        "391.749",
        "391.171",
        "385.97",
        "385.345",
        "386.121",
        "390.996",
        "399.734",
        "413.073",
        "421.532",
        "430.221",
        "437.092",
        "439.746",
        "446.01",
        "451.191",
        "460.463",
        "469.779",
        "472.025",
        "479.49",
        "474.864",
        "467.54",
        "471.978",
    ],
)
def test_precision_float_conversion(strrep):
    # GH 31364
    result = pd.to_numeric(strrep)

    assert result == float(strrep)


@pytest.mark.parametrize(
    "values, expected",
    [
        (["1", "2", None], pd.Series([1, 2, pd.NA], dtype="Int64")),
        (["1", "2", "3"], pd.Series([1, 2, 3], dtype="Int64")),
        (["1", "2", 3], pd.Series([1, 2, 3], dtype="Int64")),
        (["1", "2", 3.5], pd.Series([1, 2, 3.5], dtype="Float64")),
        (["1", None, 3.5], pd.Series([1, pd.NA, 3.5], dtype="Float64")),
        (["1", "2", "3.5"], pd.Series([1, 2, 3.5], dtype="Float64")),
    ],
)
def test_to_numeric_from_nullable_string(values, nullable_string_dtype, expected):
    # https://github.com/pandas-dev/pandas/issues/37262
    s = pd.Series(values, dtype=nullable_string_dtype)
    result = pd.to_numeric(s)
    tm.assert_series_equal(result, expected)


def test_to_numeric_from_nullable_string_coerce(nullable_string_dtype):
    # GH#52146
    values = ["a", "1"]
    ser = pd.Series(values, dtype=nullable_string_dtype)
    result = pd.to_numeric(ser, errors="coerce")
    expected = pd.Series([pd.NA, 1], dtype="Int64")
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "data, input_dtype, downcast, expected_dtype",
    (
        ([1, 1], "Int64", "integer", "Int8"),
        ([1.0, pd.NA], "Float64", "integer", "Int8"),
        ([1.0, 1.1], "Float64", "integer", "Float64"),
        ([1, pd.NA], "Int64", "integer", "Int8"),
        ([450, 300], "Int64", "integer", "Int16"),
        ([1, 1], "Float64", "integer", "Int8"),
        ([np.iinfo(np.int64).max - 1, 1], "Int64", "integer", "Int64"),
        ([1, 1], "Int64", "signed", "Int8"),
        ([1.0, 1.0], "Float32", "signed", "Int8"),
        ([1.0, 1.1], "Float64", "signed", "Float64"),
        ([1, pd.NA], "Int64", "signed", "Int8"),
        ([450, -300], "Int64", "signed", "Int16"),
        ([np.iinfo(np.uint64).max - 1, 1], "UInt64", "signed", "UInt64"),
        ([1, 1], "Int64", "unsigned", "UInt8"),
        ([1.0, 1.0], "Float32", "unsigned", "UInt8"),
        ([1.0, 1.1], "Float64", "unsigned", "Float64"),
        ([1, pd.NA], "Int64", "unsigned", "UInt8"),
        ([450, -300], "Int64", "unsigned", "Int64"),
        ([-1, -1], "Int32", "unsigned", "Int32"),
        ([1, 1], "Float64", "float", "Float32"),
        ([1, 1.1], "Float64", "float", "Float32"),
        ([1, 1], "Float32", "float", "Float32"),
        ([1, 1.1], "Float32", "float", "Float32"),
    ),
)
def test_downcast_nullable_numeric(data, input_dtype, downcast, expected_dtype):
    arr = pd.array(data, dtype=input_dtype)
    result = pd.to_numeric(arr, downcast=downcast)
    expected = pd.array(data, dtype=expected_dtype)
    tm.assert_extension_array_equal(result, expected)


def test_downcast_nullable_mask_is_copied():
    # GH38974

    arr = pd.array([1, 2, pd.NA], dtype="Int64")

    result = pd.to_numeric(arr, downcast="integer")
    expected = pd.array([1, 2, pd.NA], dtype="Int8")
    tm.assert_extension_array_equal(result, expected)

    arr[1] = pd.NA  # should not modify result
    tm.assert_extension_array_equal(result, expected)


def test_to_numeric_scientific_notation():
    # GH 15898
    result = pd.to_numeric("1.7e+308")
    expected = np.float64(1.7e308)
    assert result == expected


@pytest.mark.parametrize("val", [9876543210.0, 2.0**128])
def test_to_numeric_large_float_not_downcast_to_float_32(val):
    # GH 19729
    expected = pd.Series([val])
    result = pd.to_numeric(expected, downcast="float")
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "val, dtype", [(1, "Int64"), (1.5, "Float64"), (True, "boolean")]
)
def test_to_numeric_dtype_backend(val, dtype):
    # GH#50505
    ser = pd.Series([val], dtype=object)
    result = pd.to_numeric(ser, dtype_backend="numpy_nullable")
    expected = pd.Series([val], dtype=dtype)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "val, dtype",
    [
        (1, "Int64"),
        (1.5, "Float64"),
        (True, "boolean"),
        (1, "int64[pyarrow]"),
        (1.5, "float64[pyarrow]"),
        (True, "bool[pyarrow]"),
    ],
)
def test_to_numeric_dtype_backend_na(val, dtype):
    # GH#50505
    if "pyarrow" in dtype:
        pytest.importorskip("pyarrow")
        dtype_backend = "pyarrow"
    else:
        dtype_backend = "numpy_nullable"
    ser = pd.Series([val, None], dtype=object)
    result = pd.to_numeric(ser, dtype_backend=dtype_backend)
    expected = pd.Series([val, pd.NA], dtype=dtype)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "val, dtype, downcast",
    [
        (1, "Int8", "integer"),
        (1.5, "Float32", "float"),
        (1, "Int8", "signed"),
        (1, "int8[pyarrow]", "integer"),
        (1.5, "float[pyarrow]", "float"),
        (1, "int8[pyarrow]", "signed"),
    ],
)
def test_to_numeric_dtype_backend_downcasting(val, dtype, downcast):
    # GH#50505
    if "pyarrow" in dtype:
        pytest.importorskip("pyarrow")
        dtype_backend = "pyarrow"
    else:
        dtype_backend = "numpy_nullable"
    ser = pd.Series([val, None], dtype=object)
    result = pd.to_numeric(ser, dtype_backend=dtype_backend, downcast=downcast)
    expected = pd.Series([val, pd.NA], dtype=dtype)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "smaller, dtype_backend",
    [["UInt8", "numpy_nullable"], ["uint8[pyarrow]", "pyarrow"]],
)
def test_to_numeric_dtype_backend_downcasting_uint(smaller, dtype_backend):
    # GH#50505
    if dtype_backend == "pyarrow":
        pytest.importorskip("pyarrow")
    ser = pd.Series([1, pd.NA], dtype="UInt64")
    result = pd.to_numeric(ser, dtype_backend=dtype_backend, downcast="unsigned")
    expected = pd.Series([1, pd.NA], dtype=smaller)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "dtype",
    [
        "Int64",
        "UInt64",
        "Float64",
        "boolean",
        "int64[pyarrow]",
        "uint64[pyarrow]",
        "float64[pyarrow]",
        "bool[pyarrow]",
    ],
)
def test_to_numeric_dtype_backend_already_nullable(dtype):
    # GH#50505
    if "pyarrow" in dtype:
        pytest.importorskip("pyarrow")
    ser = pd.Series([1, pd.NA], dtype=dtype)
    result = pd.to_numeric(ser, dtype_backend="numpy_nullable")
    expected = pd.Series([1, pd.NA], dtype=dtype)
    tm.assert_series_equal(result, expected)


def test_to_numeric_dtype_backend_error(dtype_backend):
    # GH#50505
    ser = pd.Series(["a", "b", ""])
    expected = ser.copy()
    with pytest.raises(ValueError, match="Unable to parse string"):
        pd.to_numeric(ser, dtype_backend=dtype_backend)

    result = pd.to_numeric(ser, dtype_backend=dtype_backend, errors="coerce")
    if dtype_backend == "pyarrow":
        dtype = "double[pyarrow]"
    else:
        dtype = "Float64"
    expected = pd.Series([pd.NA, pd.NA, pd.NA], dtype=dtype)
    tm.assert_series_equal(result, expected)


def test_invalid_dtype_backend():
    ser = pd.Series([1, 2, 3])
    msg = (
        "dtype_backend numpy is invalid, only 'numpy_nullable' and "
        "'pyarrow' are allowed."
    )
    with pytest.raises(ValueError, match=msg):
        pd.to_numeric(ser, dtype_backend="numpy")


@pytest.mark.parametrize(
    "data, expected, kwargs, dtype",
    [
        (list("12x"), [1, 2, None], {"dtype_backend": "pyarrow"}, "int64"),
        (["1", "x"], [1, None], {}, "int64"),
        (["1", "NaN"], [1, None], {}, "int64"),
        (["1", None, "x"], [1, None, None], {}, "int64"),
        (["1", None, "x"], [1, None, None], {"dtype_backend": "pyarrow"}, "int64"),
        (["1.5", None, "x"], [1.5, None, None], {}, "float64"),
    ],
)
def test_coerce_pyarrow_string(data, expected, kwargs, dtype):
    # GH#52588, GH#67949: unparsable strings (including the "NaN" literal)
    #  must become a real pd.NA that isna() sees, and a parse failure after
    #  an existing missing value must not duplicate the last parsed value
    pa = pytest.importorskip("pyarrow")
    ser = pd.Series(data, dtype=pd.ArrowDtype(pa.string()))
    result = pd.to_numeric(ser, errors="coerce", **kwargs)
    expected = pd.Series(expected, dtype=pd.ArrowDtype(getattr(pa, dtype)()))
    tm.assert_series_equal(result, expected)


def test_large_exponent_coerce():
    # GH#63650 - exponent overflow in precise_xstrtod should not segfault
    ser = pd.Series(["1E3000000000"])
    result = pd.to_numeric(ser, errors="coerce")
    expected = pd.Series([np.inf])
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "value",
    [
        "1.5\x00xyz",
        "1e3\x00xyz",
        "inf\x00xyz",
        # the long spelling takes a different arm of the infinity check
        "infinity\x00xyz",
        # bytes take a different branch for deriving the length than str
        b"1.5\x00xyz",
        b"infinity\x00x",
    ],
)
def test_embedded_nul_is_not_a_float(value):
    # GH#66524 - the float parser stopped at an embedded NUL and reported the
    # string fully consumed, so the trailing bytes were silently discarded.
    # The message must name the whole value, not just the part before the NUL.
    ser = pd.Series([value])
    msg = re.escape(f"Unable to parse string {value!r} at position 0")
    with pytest.raises(ValueError, match=msg):
        pd.to_numeric(ser)

    result = pd.to_numeric(ser, errors="coerce")
    tm.assert_series_equal(result, pd.Series([np.nan]))


@pytest.mark.parametrize(
    "data, expected",
    [
        ([1.0, "nan", None], [1.0, np.nan, pd.NA]),
        ([1.0, "nan"], [1.0, np.nan]),
        (["nan", 1.0], [np.nan, 1.0]),
        (["nan", "nan"], [np.nan, np.nan]),
        ([1.0, None], [1.0, pd.NA]),
        (["1.0", np.nan], [1.0, np.nan]),
        ([1.0, np.nan], [1.0, np.nan]),
        ([np.nan, 1.0], [np.nan, 1.0]),
        ([1, np.nan, None], [1.0, np.nan, pd.NA]),
    ],
)
def test_string_distinguish_nan_and_specific_na_True(data, expected):
    # GH#65237 - preserve nan values and keep them distingusihable between nan and na
    ser = pd.Series(data, dtype=object)
    with pd.option_context("future.distinguish_nan_and_na", True):
        res = pd.to_numeric(ser, dtype_backend="numpy_nullable")
        expected = pd.Series(expected, dtype="Float64")
        tm.assert_series_equal(res, expected)
        expected_mask = [v is None or v is pd.NA for v in data]
        assert res.array._mask.tolist() == expected_mask


@pytest.mark.parametrize(
    "data",
    [
        [1.0, "nan", None],
        [1.0, "nan"],
        ["nan", 1.0],
        ["nan", "nan"],
        [1.0, None],
        ["1.0", np.nan],
        [1.0, np.nan],
        [np.nan, 1.0],
    ],
)
def test_to_numeric_nan_vs_na(using_nan_is_na, data):
    # GH#65237
    ser = pd.Series(data, dtype=object)
    res = pd.to_numeric(ser, dtype_backend="numpy_nullable")

    def is_nan_like(v):
        return (isinstance(v, float) and v != v) or v == "nan"

    def is_na(v):
        return v is None or v is pd.NA

    expected_vals = []
    expected_mask = []
    for v in data:
        if is_na(v) or (using_nan_is_na and is_nan_like(v)):
            expected_vals.append(pd.NA)
            expected_mask.append(True)
        elif is_nan_like(v):
            expected_vals.append(np.nan)
            expected_mask.append(False)
        else:
            expected_vals.append(float(v))
            expected_mask.append(False)

    expected = pd.Series(expected_vals, dtype="Float64")
    tm.assert_series_equal(res, expected)
    assert res.array._mask.tolist() == expected_mask


@pytest.mark.parametrize(
    "data, expected",
    [
        (["1.5", 2j], [1.5 + 0j, 2j]),
        ([True, 2j], [1 + 0j, 2j]),
    ],
)
def test_complex_keeps_preceding_values(data, expected):
    # GH#35051 entries seen before the first complex were left uninitialized
    result = pd.to_numeric(pd.Series(data, dtype=object))
    tm.assert_series_equal(result, pd.Series(expected, dtype=np.complex128))


@pytest.mark.parametrize(
    "value",
    [
        "+0.0000000000000000000000005",
        "+0.0001234567890123456789",
    ],
)
def test_leading_plus_fractional_leading_zeros(value):
    # GH#68311, GH#44145 a leading "+" must parse like the unsigned value
    result = pd.to_numeric(pd.Series([value]))
    # check_exact: the default atol=1e-8 compares the pre-fix 0.0 equal to the
    # 5e-25 it should be, so without this the test passes either way
    tm.assert_series_equal(result, pd.Series([float(value)]), check_exact=True)


@pytest.mark.parametrize("sign", ["", "+", "-"])
@pytest.mark.parametrize(
    "value",
    [
        "0.01234567890123456789",
        "0.00498124967521367",
        "1.4833969477515917953304135",
        "2.5000806360837783533",
        "2.4703282292062328e-324",
    ],
)
def test_long_mantissa_correctly_rounded(value, sign):
    # GH#44145 a leading "+" bypassed the correctly rounded parser
    result = pd.to_numeric(pd.Series([sign + value]))
    tm.assert_series_equal(result, pd.Series([float(sign + value)]), check_exact=True)


@pytest.mark.parametrize("distinguish_nan_and_na", [False, True])
def test_to_numeric_nan_mask_sync(dtype_backend, distinguish_nan_and_na):
    # GH 63732
    with pd.option_context("future.distinguish_nan_and_na", distinguish_nan_and_na):
        ser = pd.Series([1.0, np.nan], dtype=np.float64)
        result = pd.to_numeric(ser, dtype_backend=dtype_backend)

        expected_dtype = (
            "Float64" if dtype_backend == "numpy_nullable" else "double[pyarrow]"
        )
        na_val = np.nan if distinguish_nan_and_na else pd.NA
        expected = pd.Series([1.0, na_val], dtype=expected_dtype)
        tm.assert_series_equal(result, expected)


def test_to_numeric_masked_float_nan_sync(dtype_backend):
    # GH 63732
    data = np.array([np.nan, 2.0, np.nan, 4.0, np.nan], dtype=np.float64)
    mask = np.array([True, False, False, False, False], dtype=np.bool_)
    ser = pd.Series(pd.arrays.FloatingArray(data, mask))
    result = pd.to_numeric(ser, dtype_backend=dtype_backend)

    expected_dtype = (
        "Float64" if dtype_backend == "numpy_nullable" else "double[pyarrow]"
    )
    expected = pd.Series([pd.NA, 2.0, pd.NA, 4.0, pd.NA], dtype=expected_dtype)
    tm.assert_series_equal(result, expected)


def test_to_numeric_downcast_with_nan(dtype_backend):
    # GH 63732
    ser = pd.Series([1.0, np.nan])
    result = pd.to_numeric(ser, dtype_backend=dtype_backend, downcast="integer")
    expected_dtype = "Int8" if dtype_backend == "numpy_nullable" else "int8[pyarrow]"
    expected = pd.Series([1, pd.NA], dtype=expected_dtype)
    tm.assert_series_equal(result, expected)
