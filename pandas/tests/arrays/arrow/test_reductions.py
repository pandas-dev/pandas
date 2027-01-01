from __future__ import annotations

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm

pa = pytest.importorskip("pyarrow")


@pytest.mark.parametrize("typ", ["int64", "uint64", "float64"])
def test_median_not_approximate(typ):
    # GH 52679
    result = pd.Series([1, 2], dtype=f"{typ}[pyarrow]").median()
    assert result == 1.5


@pytest.mark.parametrize(
    "op", ["mean", "sum", "std", "var", "median", "sem", "skew", "kurt"]
)
def test_numeric_only_includes_bool(op):
    # GH#71106 bool[pyarrow] is kept by numeric_only and matches numpy/masked
    if op in ("skew", "kurt") and pa_version_under20p0:
        pytest.skip("pyarrow.compute.skew/kurtosis added in pyarrow 20.0.0")
    values = [True, False, True, False, True]

    def reduce(dtype):
        df = pd.DataFrame({"flag": pd.array(values, dtype=dtype), "val": range(5)})
        return getattr(df, op)(numeric_only=True)

    result = reduce("bool[pyarrow]")
    assert "flag" in result.index
    expected = reduce(bool)["flag"]
    assert result["flag"] == pytest.approx(expected)
    assert reduce("boolean")["flag"] == pytest.approx(expected)


def test_bool_sum_prod_int64():
    # GH#71106
    df = pd.DataFrame(
        {"flag": pd.array([True, False, True], dtype="bool[pyarrow]"), "val": [1, 2, 3]}
    )
    result = df.sum(numeric_only=True)
    expected = pd.Series([2, 6], index=["flag", "val"], dtype="int64[pyarrow]")
    tm.assert_series_equal(result, expected)

    ser = df["flag"]
    assert ser.sum() == 2
    assert ser.prod() == 0
    assert ser.to_frame().sum().dtype == "int64[pyarrow]"


def test_bool_quantile_raises():
    # GH#71106
    df = pd.DataFrame(
        {"flag": pd.array([True, False, None], dtype="bool[pyarrow]"), "val": [1, 2, 3]}
    )
    msg = "does not support operation 'quantile'"
    with pytest.raises(TypeError, match=msg):
        df.quantile(0.5, numeric_only=True)
    with pytest.raises(TypeError, match=msg):
        df["flag"].quantile(0.5)


def test_bool_describe_still_dropped():
    # GH#71106 describe still excludes bool
    df = pd.DataFrame(
        {"flag": pd.array([True, False, True], dtype="bool[pyarrow]"), "val": [1, 2, 3]}
    )
    assert "flag" not in df.describe().columns


@pytest.mark.parametrize("skipna", [True, False])
def test_boolean_reduce_series_all_null(all_boolean_reductions, skipna):
    # GH51624
    ser = pd.Series([None], dtype="float64[pyarrow]")
    result = getattr(ser, all_boolean_reductions)(skipna=skipna)
    if skipna:
        expected = all_boolean_reductions == "all"
    else:
        expected = pd.NA
    assert result is expected


@pytest.mark.parametrize("axis", [None, 0])
def test_numpy_any_all(axis):
    # GH#72444 numpy passes axis/out/keepdims, which must not reach pyarrow
    arr = pd.array([True, False], dtype="bool[pyarrow]")
    assert np.any(arr, axis=axis) is True
    assert np.all(arr, axis=axis) is False

    msg = "the 'keepdims' parameter is not supported"
    with pytest.raises(ValueError, match=msg):
        np.all(arr, keepdims=True)


@pytest.mark.parametrize("method", ["skew", "kurt"])
@pytest.mark.parametrize(
    "dtype", ["float64[pyarrow]", pd.ArrowDtype(pa.decimal128(7, 3))]
)
def test_skew_kurt_constant(method, dtype):
    # GH#71829 pyarrow's kernels gave garbage instead of NA
    ser = pd.Series([0.1] * 7).astype(dtype)
    assert getattr(ser, method)() is pd.NA


@pytest.mark.parametrize("method", ["skew", "kurt"])
def test_skew_kurt_non_finite(method):
    # GH#71829 NA, matching the masked arrays
    ser = pd.Series([1.0, np.inf, 3.0, 7.0, 2.0], dtype="float64[pyarrow]")
    assert getattr(ser, method)() is pd.NA


@pytest.mark.parametrize("method", ["skew", "kurt"])
@pytest.mark.parametrize(
    "values, dtype",
    [
        ([0.1] * 6 + [np.nextafter(0.1, 1)], "float64"),
        # beyond the range a safe cast to float64 accepts
        ([2**53 + k for k in (0, 1, 3, 7, 20)], "int64"),
        ([2**63 + 2048 * k for k in (0, 1, 3, 7, 20)], "uint64"),
    ],
)
def test_skew_kurt_matches_numpy(method, values, dtype):
    # GH#71829
    result = getattr(pd.Series(values, dtype=f"{dtype}[pyarrow]"), method)()
    expected = getattr(pd.Series(values, dtype=dtype), method)()
    tm.assert_almost_equal(result, expected)


@pytest.mark.parametrize(
    "method",
    ["sum", "prod", "mean", "median", "std", "var", "sem", "skew", "min", "max"],
)
@pytest.mark.parametrize("axis", [0, None, -1])
def test_reduction_axis_valid(method, axis):
    # axis equivalent to 0 (the only axis of a 1-D array) or None is accepted
    arr = pd.array([1, 2, 3], dtype="int64[pyarrow]")
    result = getattr(arr, method)(axis=axis)
    expected = getattr(arr, method)()
    assert result == expected or (pd.isna(result) and pd.isna(expected))


@pytest.mark.parametrize(
    "method",
    ["sum", "prod", "mean", "median", "std", "var", "sem", "skew", "min", "max"],
)
@pytest.mark.parametrize("axis", [1, 2])
def test_reduction_axis_out_of_bounds(method, axis):
    # axis beyond the array's dimensions is rejected rather than silently ignored
    arr = pd.array([1, 2, 3], dtype="int64[pyarrow]")
    msg = "`axis` must be less than the number of dimensions"
    with pytest.raises(ValueError, match=msg):
        getattr(arr, method)(axis=axis)


@pytest.mark.parametrize(
    "func",
    [np.min, np.max, np.sum, np.prod, np.mean, np.std, np.var],
)
def test_numpy_reduction(func):
    # GH#72932 numpy passes out=None, which was forwarded to pyarrow
    arr = pd.array([3, 1, 2], dtype="int64[pyarrow]")
    result = func(arr)
    expected = func(pd.array([3, 1, 2], dtype="Int64"))
    tm.assert_almost_equal(result, expected)


@pytest.mark.parametrize("func", [np.min, np.max])
def test_numpy_min_max_timestamp(func):
    # GH#72932
    dti = pd.to_datetime(["2021", "2019", "2020"])
    arr = pd.array(dti).astype("timestamp[ns][pyarrow]")
    assert func(arr) == func(dti)


@pytest.mark.parametrize(
    "method",
    [
        "sum",
        "prod",
        "mean",
        "median",
        "std",
        "var",
        "sem",
        "skew",
        "kurt",
        "min",
        "max",
    ],
)
def test_reduction_numpy_compat_kwargs(method):
    # GH#72932 default numpy-compat kwargs are accepted, others still raise
    arr = pd.array([1, 0, 3, 5], dtype="int64[pyarrow]")
    result = getattr(arr, method)(out=None, keepdims=False)
    expected = getattr(arr, method)()
    assert result == expected

    msg = "the 'out' parameter is not supported"
    with pytest.raises(ValueError, match=msg):
        getattr(arr, method)(out=np.empty(1))


@pytest.mark.parametrize(
    "interpolation", ["linear", "lower", "higher", "nearest", "midpoint"]
)
@pytest.mark.parametrize("quantile", [0.5, [0.5, 0.5]])
def test_quantile(data, interpolation, quantile, request):
    pa_dtype = data.dtype.pyarrow_dtype

    data = data.take([0, 0, 0])
    ser = pd.Series(data)

    if pa.types.is_boolean(pa_dtype):
        msg = "does not support operation 'quantile'"
        with pytest.raises(TypeError, match=msg):
            ser.quantile(q=quantile, interpolation=interpolation)
        return

    if pa.types.is_string(pa_dtype) or pa.types.is_binary(pa_dtype):
        # For string and bytes, we don't *expect* to have quantile work
        # Note this matches the non-pyarrow behavior
        msg = r"Function 'quantile' has no kernel matching input types \(.*\)"
        with pytest.raises(pa.ArrowNotImplementedError, match=msg):
            ser.quantile(q=quantile, interpolation=interpolation)
        return

    if (
        pa.types.is_integer(pa_dtype)
        or pa.types.is_floating(pa_dtype)
        or pa.types.is_decimal(pa_dtype)
    ):
        pass
    elif pa.types.is_temporal(data._pa_array.type):
        pass
    else:
        request.applymarker(
            pytest.mark.xfail(
                raises=pa.ArrowNotImplementedError,
                reason=f"quantile not supported by pyarrow for {pa_dtype}",
            )
        )
    data = data.take([0, 0, 0])
    ser = pd.Series(data)
    result = ser.quantile(q=quantile, interpolation=interpolation)

    if pa.types.is_timestamp(pa_dtype) and interpolation not in ["lower", "higher"]:
        # rounding error will make the check below fail
        #  (e.g. '2020-01-01 01:01:01.000001' vs '2020-01-01 01:01:01.000001024'),
        #  so we'll check for now that we match the numpy analogue
        if pa_dtype.tz:
            pd_dtype = f"M8[{pa_dtype.unit}, {pa_dtype.tz}]"
        else:
            pd_dtype = f"M8[{pa_dtype.unit}]"
        ser_np = ser.astype(pd_dtype)

        expected = ser_np.quantile(q=quantile, interpolation=interpolation)
        if quantile == 0.5:
            if pa_dtype.unit == "us":
                expected = expected.to_pydatetime(warn=False)
            assert result == expected
        else:
            if pa_dtype.unit == "us":
                expected = expected.dt.floor("us")
            tm.assert_series_equal(result, expected.astype(data.dtype))
        return

    if quantile == 0.5:
        assert result == data[0]
    else:
        # Just check the values
        expected = pd.Series(data.take([0, 0]), index=[0.5, 0.5])
        if (
            pa.types.is_integer(pa_dtype)
            or pa.types.is_floating(pa_dtype)
            or pa.types.is_decimal(pa_dtype)
        ):
            expected = expected.astype("float64[pyarrow]")
            result = result.astype("float64[pyarrow]")
        tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "take_idx, exp_idx",
    [[[0, 0, 2, 2, 4, 4], [4, 0]], [[0, 0, 0, 2, 4, 4], [0]]],
    ids=["multi_mode", "single_mode"],
)
def test_mode_dropna_true(data_for_grouping, take_idx, exp_idx):
    data = data_for_grouping.take(take_idx)
    ser = pd.Series(data)
    result = ser.mode(dropna=True)
    expected = pd.Series(data_for_grouping.take(exp_idx))
    tm.assert_series_equal(result, expected)


def test_mode_dropna_false_mode_na(data):
    # GH 50982
    more_nans = pd.Series([None, None, data[0]], dtype=data.dtype)
    result = more_nans.mode(dropna=False)
    expected = pd.Series([None], dtype=data.dtype)
    tm.assert_series_equal(result, expected)

    expected = pd.Series([data[0], None], dtype=data.dtype)
    result = expected.mode(dropna=False)
    tm.assert_series_equal(result, expected)
