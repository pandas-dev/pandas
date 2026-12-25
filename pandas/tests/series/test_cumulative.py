"""
Tests for Series cumulative operations.

See also
--------
tests.frame.test_cumulative
"""

from decimal import Decimal
from fractions import Fraction
import re

import numpy as np
import pytest

from pandas.errors.messages import REDUCTION_MESSAGE

import pandas as pd
import pandas._testing as tm

methods = {
    "cumsum": np.cumsum,
    "cumprod": np.cumprod,
    "cummin": np.minimum.accumulate,
    "cummax": np.maximum.accumulate,
}


class TestSeriesCumulativeOps:
    @pytest.mark.parametrize("func", [np.cumsum, np.cumprod])
    def test_datetime_series(self, datetime_series, func):
        tm.assert_numpy_array_equal(
            func(datetime_series).values,
            func(np.array(datetime_series)),
            check_dtype=True,
        )

        # with missing values
        ts = datetime_series.copy()
        ts[::2] = np.nan

        result = func(ts)[1::2]
        expected = func(np.array(ts.dropna()))

        tm.assert_numpy_array_equal(result.values, expected, check_dtype=False)

    @pytest.mark.parametrize("method", ["cummin", "cummax"])
    def test_cummin_cummax(self, datetime_series, method):
        ufunc = methods[method]

        result = getattr(datetime_series, method)().values
        expected = ufunc(np.array(datetime_series))

        tm.assert_numpy_array_equal(result, expected)
        ts = datetime_series.copy()
        ts[::2] = np.nan
        result = getattr(ts, method)()[1::2]
        expected = ufunc(ts.dropna())

        result.index = result.index._with_freq(None)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "ts",
        [
            pd.Timedelta(0),
            pd.Timestamp("1999-12-31"),
            pd.Timestamp("1999-12-31").tz_localize("America/Los_Angeles"),
        ],
    )
    @pytest.mark.parametrize(
        "method, skipna, exp_tdi",
        [
            ["cummax", True, ["NaT", "2 days", "NaT", "2 days", "NaT", "3 days"]],
            ["cummin", True, ["NaT", "2 days", "NaT", "1 days", "NaT", "1 days"]],
            [
                "cummax",
                False,
                ["NaT", "NaT", "NaT", "NaT", "NaT", "NaT"],
            ],
            [
                "cummin",
                False,
                ["NaT", "NaT", "NaT", "NaT", "NaT", "NaT"],
            ],
        ],
    )
    def test_cummin_cummax_datetimelike(self, ts, method, skipna, exp_tdi):
        # with ts==pd.Timedelta(0), we are testing td64; with naive Timestamp
        #  we are testing datetime64[ns]; with Timestamp[America/Los_Angeles]
        #  we are testing dt64tz
        tdi = pd.to_timedelta(["NaT", "2 days", "NaT", "1 days", "NaT", "3 days"])
        ser = pd.Series(tdi + ts)

        exp_tdi = pd.to_timedelta(exp_tdi)
        expected = pd.Series(exp_tdi + ts)
        result = getattr(ser, method)(skipna=skipna)
        tm.assert_series_equal(expected, result)

    def test_cumsum_datetimelike(self):
        # GH#57956
        df = pd.DataFrame(
            [
                [pd.Timedelta(0), pd.Timedelta(days=1)],
                [pd.Timedelta(days=2), pd.NaT],
                [pd.Timedelta(hours=-6), pd.Timedelta(hours=12)],
            ]
        )
        result = df.cumsum()
        expected = pd.DataFrame(
            [
                [pd.Timedelta(0), pd.Timedelta(days=1)],
                [pd.Timedelta(days=2), pd.NaT],
                [pd.Timedelta(days=1, hours=18), pd.Timedelta(days=1, hours=12)],
            ]
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "func, exp",
        [
            ("cummin", "2012-1-1"),
            ("cummax", "2012-1-2"),
        ],
    )
    def test_cummin_cummax_period(self, func, exp):
        # GH#28385
        ser = pd.Series(
            [pd.Period("2012-1-1", freq="D"), pd.NaT, pd.Period("2012-1-2", freq="D")]
        )
        result = getattr(ser, func)(skipna=False)
        expected = pd.Series([pd.Period("2012-1-1", freq="D"), pd.NaT, pd.NaT])
        tm.assert_series_equal(result, expected)

        result = getattr(ser, func)(skipna=True)
        exp = pd.Period(exp, freq="D")
        expected = pd.Series([pd.Period("2012-1-1", freq="D"), pd.NaT, exp])
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "arg",
        [
            [False, False, False, True, True, False, False],
            [False, False, False, False, False, False, False],
        ],
    )
    @pytest.mark.parametrize(
        "func", [lambda x: x, lambda x: ~x], ids=["identity", "inverse"]
    )
    @pytest.mark.parametrize("method", methods.keys())
    def test_cummethods_bool(self, arg, func, method):
        # GH#6270
        # checking Series method vs the ufunc applied to the values

        ser = func(pd.Series(arg))
        ufunc = methods[method]

        exp_vals = ufunc(ser.values)
        expected = pd.Series(exp_vals)

        result = getattr(ser, method)()

        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "method, expected",
        [
            ["cumsum", pd.Series([0, 1, np.nan, 1], dtype=object)],
            ["cumprod", pd.Series([False, 0, np.nan, 0])],
            ["cummin", pd.Series([False, False, np.nan, False])],
            ["cummax", pd.Series([False, True, np.nan, True])],
        ],
    )
    def test_cummethods_bool_in_object_dtype(self, method, expected):
        ser = pd.Series([False, True, np.nan, False])
        result = getattr(ser, method)()
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "method, data, expected",
        [
            ["cumsum", ["a", None, "b"], ["a", np.nan, "ab"]],
            # used to give the float 5/6
            [
                "cumsum",
                [Fraction(1, 2), None, Fraction(1, 3)],
                [Fraction(1, 2), np.nan, Fraction(5, 6)],
            ],
            [
                "cumprod",
                [Decimal(2), None, Decimal(3)],
                [Decimal(2), np.nan, Decimal(6)],
            ],
            ["cummin", ["b", None, "a"], ["b", np.nan, "a"]],
            ["cummax", ["a", None, "b"], ["a", np.nan, "b"]],
        ],
    )
    def test_cummethods_object_with_na(self, method, data, expected):
        # GH#59764: the NA was filled with a float (0.0, 1.0, -inf or inf)
        ser = pd.Series(data, dtype=object)
        result = getattr(ser, method)()
        tm.assert_series_equal(result, pd.Series(expected, dtype=object))

    @pytest.mark.parametrize(
        "method, order",
        [
            ["cummax", "abc"],
            ["cummin", "cba"],
        ],
    )
    def test_cummax_cummin_on_ordered_categorical(self, method, order):
        # GH#52335
        cat = pd.CategoricalDtype(list(order), ordered=True)
        ser = pd.Series(
            list("ababcab"),
            dtype=cat,
        )
        result = getattr(ser, method)()
        expected = pd.Series(
            list("abbbccc"),
            dtype=cat,
        )
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "skip, exp",
        [
            [True, ["a", np.nan, "b", "b", "c"]],
            [False, ["a", np.nan, np.nan, np.nan, np.nan]],
        ],
    )
    @pytest.mark.parametrize(
        "method, order",
        [
            ["cummax", "abc"],
            ["cummin", "cba"],
        ],
    )
    def test_cummax_cummin_ordered_categorical_nan(self, skip, exp, method, order):
        # GH#52335
        cat = pd.CategoricalDtype(list(order), ordered=True)
        ser = pd.Series(
            ["a", np.nan, "b", "a", "c"],
            dtype=cat,
        )
        result = getattr(ser, method)(skipna=skip)
        expected = pd.Series(
            exp,
            dtype=cat,
        )
        tm.assert_series_equal(
            result,
            expected,
        )

    def test_cumprod_timedelta(self):
        # GH#48111
        ser = pd.Series([pd.Timedelta(days=1), pd.Timedelta(days=3)])
        msg = re.escape(REDUCTION_MESSAGE.format(dtype=ser.dtype, name="cumprod"))
        with pytest.raises(TypeError, match=msg):
            ser.cumprod()

    @pytest.mark.parametrize(
        "data, op, skipna, expected_data",
        [
            ([], "cumsum", True, []),
            ([], "cumsum", False, []),
            (["x", "z", "y"], "cumsum", True, ["x", "xz", "xzy"]),
            (["x", "z", "y"], "cumsum", False, ["x", "xz", "xzy"]),
            (["x", pd.NA, "y"], "cumsum", True, ["x", pd.NA, "xy"]),
            (["x", pd.NA, "y"], "cumsum", False, ["x", pd.NA, pd.NA]),
            ([pd.NA, "x", "y"], "cumsum", True, [pd.NA, "x", "xy"]),
            ([pd.NA, "x", "y"], "cumsum", False, [pd.NA, pd.NA, pd.NA]),
            ([pd.NA, pd.NA, pd.NA], "cumsum", True, [pd.NA, pd.NA, pd.NA]),
            ([pd.NA, pd.NA, pd.NA], "cumsum", False, [pd.NA, pd.NA, pd.NA]),
            ([], "cummin", True, []),
            ([], "cummin", False, []),
            (["y", "z", "x"], "cummin", True, ["y", "y", "x"]),
            (["y", "z", "x"], "cummin", False, ["y", "y", "x"]),
            (["y", pd.NA, "x"], "cummin", True, ["y", pd.NA, "x"]),
            (["y", pd.NA, "x"], "cummin", False, ["y", pd.NA, pd.NA]),
            ([pd.NA, "y", "x"], "cummin", True, [pd.NA, "y", "x"]),
            ([pd.NA, "y", "x"], "cummin", False, [pd.NA, pd.NA, pd.NA]),
            ([pd.NA, pd.NA, pd.NA], "cummin", True, [pd.NA, pd.NA, pd.NA]),
            ([pd.NA, pd.NA, pd.NA], "cummin", False, [pd.NA, pd.NA, pd.NA]),
            ([], "cummax", True, []),
            ([], "cummax", False, []),
            (["x", "z", "y"], "cummax", True, ["x", "z", "z"]),
            (["x", "z", "y"], "cummax", False, ["x", "z", "z"]),
            (["x", pd.NA, "y"], "cummax", True, ["x", pd.NA, "y"]),
            (["x", pd.NA, "y"], "cummax", False, ["x", pd.NA, pd.NA]),
            ([pd.NA, "x", "y"], "cummax", True, [pd.NA, "x", "y"]),
            ([pd.NA, "x", "y"], "cummax", False, [pd.NA, pd.NA, pd.NA]),
            ([pd.NA, pd.NA, pd.NA], "cummax", True, [pd.NA, pd.NA, pd.NA]),
            ([pd.NA, pd.NA, pd.NA], "cummax", False, [pd.NA, pd.NA, pd.NA]),
        ],
    )
    def test_cum_methods_ea_strings(
        self, string_dtype_no_object, data, op, skipna, expected_data
    ):
        # https://github.com/pandas-dev/pandas/pull/60633 - pyarrow
        # https://github.com/pandas-dev/pandas/pull/60938 - Python
        ser = pd.Series(data, dtype=string_dtype_no_object)
        method = getattr(ser, op)
        expected = pd.Series(expected_data, dtype=string_dtype_no_object)
        result = method(skipna=skipna)
        tm.assert_series_equal(result, expected)

    def test_cumprod_pyarrow_strings(self, pyarrow_string_dtype, skipna):
        # https://github.com/pandas-dev/pandas/pull/60633
        ser = pd.Series(list("xyz"), dtype=pyarrow_string_dtype)
        msg = re.escape(REDUCTION_MESSAGE.format(dtype=ser.dtype, name="cumprod"))
        with pytest.raises(TypeError, match=msg):
            ser.cumprod(skipna=skipna)

    @pytest.mark.parametrize("dtype", ["float64[pyarrow]", "float32[pyarrow]"])
    @pytest.mark.parametrize(
        "values, expected",
        [
            ([-4.0, -3.0, -2.0], [-4.0, -3.0, -2.0]),
            ([float("-inf"), -1.0], [float("-inf"), -1.0]),
            ([-4.0, -3.0, 5.0, -2.0], [-4.0, -3.0, 5.0, 5.0]),
        ],
    )
    def test_cummax_pyarrow_float_uses_negative_infinity_start(
        self, dtype, values, expected
    ):
        # GH#66257
        pytest.importorskip("pyarrow")
        ser = pd.Series(values, dtype=dtype)

        result = ser.cummax()
        expected = pd.Series(expected, dtype=dtype)
        tm.assert_series_equal(result, expected)

    def test_cummin_pyarrow_float_uses_infinity_start(self):
        # GH#66257
        pytest.importorskip("pyarrow")
        ser = pd.Series([float("inf"), float("inf"), 1.0], dtype="float64[pyarrow]")

        result = ser.cummin()
        expected = pd.Series(
            [float("inf"), float("inf"), 1.0], dtype="float64[pyarrow]"
        )
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("skipna", [True, False])
    def test_cummax_pyarrow_float_with_nulls(self, skipna):
        # GH#66257
        pytest.importorskip("pyarrow")
        ser = pd.Series([-4.0, None, -2.0], dtype="float64[pyarrow]")

        result = ser.cummax(skipna=skipna)
        if skipna:
            expected = pd.Series([-4.0, None, -2.0], dtype="float64[pyarrow]")
        else:
            expected = pd.Series([-4.0, None, None], dtype="float64[pyarrow]")
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "method, exp_dtype",
        [
            ("cumsum", "int64[pyarrow]"),
            ("cumprod", "int64[pyarrow]"),
            ("cummin", "bool[pyarrow]"),
            ("cummax", "bool[pyarrow]"),
        ],
    )
    @pytest.mark.parametrize("skipna", [True, False])
    def test_cummethods_pyarrow_bool(self, method, exp_dtype, skipna):
        # GH#71106
        pytest.importorskip("pyarrow")
        values = [True, False, None, True]
        ser = pd.Series(values, dtype="bool[pyarrow]")

        result = getattr(ser, method)(skipna=skipna)
        masked = getattr(pd.Series(values, dtype="boolean"), method)(skipna=skipna)
        expected = masked.astype(exp_dtype)
        tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "data, dtype, op",
    [
        (["a", "b"], "category", "cumsum"),
        (["a", "b"], "string[python]", "cumprod"),
        ([0, 1], "timestamp[ns][pyarrow]", "cumsum"),
    ],
)
def test_cum_method_unsupported_dtype_raises(data, dtype, op):
    # GH#59580
    if "pyarrow" in dtype:
        pytest.importorskip("pyarrow")
    ser = pd.Series(data).astype(dtype)
    msg = re.escape(REDUCTION_MESSAGE.format(dtype=ser.dtype, name=op))
    with pytest.raises(TypeError, match=msg):
        getattr(ser, op)()


def test_td64_cumsum_overflow():
    # GH#66551: a running total leaving int64 bounds used to wrap silently
    ser = pd.Series([pd.Timedelta.max] * 2)
    msg = "overflow in timedelta operation"
    with pytest.raises(pd.errors.OutOfBoundsTimedelta, match=msg):
        ser.cumsum()

    # the wrap does not have to be in the final entry
    ser = pd.Series([pd.Timedelta(2**62, "ns")] * 3)
    with pytest.raises(pd.errors.OutOfBoundsTimedelta, match=msg):
        ser.cumsum()


def test_td64_cumsum_on_nat_sentinel():
    # GH#66551: a running total of exactly int64.min is representable but
    #  indistinguishable from NaT once stored
    ser = pd.Series([pd.Timedelta(-(2**62), "ns")] * 2)
    with pytest.raises(pd.errors.OutOfBoundsTimedelta, match="overflow"):
        ser.cumsum()


@pytest.mark.parametrize("skipna", [True, False])
def test_td64_cumsum_all_nat(skipna):
    # GH#66551: the NaT sentinels must not be mistaken for an overflow
    ser = pd.Series(np.array(["NaT"] * 3, dtype="m8[ns]"))
    result = ser.cumsum(skipna=skipna)
    tm.assert_series_equal(result, ser)


def test_td64_cumsum_nat_positions_exempt():
    # GH#66551: with skipna=False everything after the NaT is NaT anyway, so
    #  the entries it masks must not raise
    ser = pd.Series([pd.Timedelta.max, pd.NaT, pd.Timedelta.max])
    result = ser.cumsum(skipna=False)
    expected = pd.Series([pd.Timedelta.max, pd.NaT, pd.NaT])
    tm.assert_series_equal(result, expected)
