import numpy as np
import pytest

import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm


class TestDataFrameDiff:
    def test_diff_requires_integer(self):
        df = pd.DataFrame(np.random.default_rng(2).standard_normal((2, 2)))
        with pytest.raises(ValueError, match="periods must be an integer"):
            df.diff(1.5)

    # GH#44572 np.int64 is accepted
    @pytest.mark.parametrize("num", [1, np.int64(1)])
    def test_diff(self, datetime_frame, num):
        df = datetime_frame
        the_diff = df.diff(num)

        expected = df["A"] - df["A"].shift(num)
        tm.assert_series_equal(the_diff["A"], expected)

    def test_diff_int_dtype(self):
        # int dtype
        a = 10_000_000_000_000_000
        b = a + 1
        ser = pd.Series([a, b])

        rs = pd.DataFrame({"s": ser}).diff()
        assert rs.s[1] == 1

    def test_diff_mixed_numeric(self, datetime_frame):
        # mixed numeric
        tf = datetime_frame.astype("float32")
        the_diff = tf.diff(1)
        tm.assert_series_equal(the_diff["A"], tf["A"] - tf["A"].shift(1))

    def test_diff_axis1_nonconsolidated(self):
        # GH#10907
        df = pd.DataFrame({"y": pd.Series([2]), "z": pd.Series([3])})
        df.insert(0, "x", 1)
        result = df.diff(axis=1)
        expected = pd.DataFrame({"x": np.nan, "y": pd.Series(1), "z": pd.Series(1)})
        tm.assert_frame_equal(result, expected)

    def test_diff_timedelta64_with_nat(self):
        # GH#32441
        arr = np.arange(6).reshape(3, 2).astype("timedelta64[ns]")
        arr[:, 0] = np.timedelta64("NaT", "ns")

        df = pd.DataFrame(arr)
        result = df.diff(1, axis=0)

        expected = pd.DataFrame(
            {0: df[0], 1: [pd.NaT, pd.Timedelta(2), pd.Timedelta(2)]}
        )
        tm.assert_equal(result, expected)

        result = df.diff(0)
        expected = df - df
        assert expected[0].isna().all()
        tm.assert_equal(result, expected)

        result = df.diff(-1, axis=1)
        expected = df * np.nan
        tm.assert_equal(result, expected)

    @pytest.mark.parametrize("tz", [None, "UTC"])
    def test_diff_datetime_axis0_with_nat(self, tz, unit):
        # GH#32441
        dti = pd.DatetimeIndex(["NaT", "2019-01-01", "2019-01-02"], tz=tz).as_unit(unit)
        ser = pd.Series(dti)

        df = ser.to_frame()

        result = df.diff()
        ex_index = pd.TimedeltaIndex([pd.NaT, pd.NaT, pd.Timedelta(days=1)]).as_unit(
            unit
        )
        expected = pd.Series(ex_index).to_frame()
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("tz", [None, "UTC"])
    def test_diff_datetime_with_nat_zero_periods(self, tz):
        # diff on NaT values should give NaT, not timedelta64(0)
        dti = pd.date_range("2016-01-01", periods=4, tz=tz)
        ser = pd.Series(dti)
        df = ser.to_frame().copy()

        df[1] = ser.copy()

        df.iloc[:, 0] = pd.NaT

        expected = df - df
        assert expected[0].isna().all()

        result = df.diff(0, axis=0)
        tm.assert_frame_equal(result, expected)

        result = df.diff(0, axis=1)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("tz", [None, "UTC"])
    def test_diff_datetime_axis0(self, tz):
        # GH#18578
        df = pd.DataFrame(
            {
                0: pd.date_range("2010", freq="D", periods=2, tz=tz),
                1: pd.date_range("2010", freq="D", periods=2, tz=tz),
            }
        )

        result = df.diff(axis=0)
        expected = pd.DataFrame(
            {
                0: pd.TimedeltaIndex(["NaT", "1 days"]),
                1: pd.TimedeltaIndex(["NaT", "1 days"]),
            }
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("tz", [None, "UTC"])
    def test_diff_datetime_axis1(self, tz):
        # GH#18578
        df = pd.DataFrame(
            {
                0: pd.date_range("2010", freq="D", periods=2, tz=tz),
                1: pd.date_range("2010", freq="D", periods=2, tz=tz),
            }
        )

        result = df.diff(axis=1)
        expected = pd.DataFrame(
            {
                0: pd.TimedeltaIndex(["NaT", "NaT"], dtype="m8[us]"),
                1: pd.TimedeltaIndex(["0 days", "0 days"]),
            }
        )
        tm.assert_frame_equal(result, expected)

    def test_diff_timedelta(self, unit):
        # GH#4533
        df = pd.DataFrame(
            {
                "time": [pd.Timestamp("20130101 9:01"), pd.Timestamp("20130101 9:02")],
                "value": [1.0, 2.0],
            }
        )
        df["time"] = df["time"].dt.as_unit(unit)

        res = df.diff()
        exp = pd.DataFrame(
            [[pd.NaT, np.nan], [pd.Timedelta("00:01:00"), 1]], columns=["time", "value"]
        )
        exp["time"] = exp["time"].dt.as_unit(unit)
        tm.assert_frame_equal(res, exp)

    def test_diff_mixed_dtype(self):
        df = pd.DataFrame(np.random.default_rng(2).standard_normal((5, 3)))
        df["A"] = np.array([1, 2, 3, 4, 5], dtype=object)

        result = df.diff()
        assert result[0].dtype == np.float64

    def test_diff_neg_n(self, datetime_frame):
        rs = datetime_frame.diff(-1)
        xp = datetime_frame - datetime_frame.shift(-1)
        tm.assert_frame_equal(rs, xp)

    def test_diff_float_n(self, datetime_frame):
        rs = datetime_frame.diff(1.0)
        xp = datetime_frame.diff(1)
        tm.assert_frame_equal(rs, xp)

    def test_diff_axis(self):
        # GH#9727
        df = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]])
        tm.assert_frame_equal(
            df.diff(axis=1), pd.DataFrame([[np.nan, 1.0], [np.nan, 1.0]])
        )
        tm.assert_frame_equal(
            df.diff(axis=0), pd.DataFrame([[np.nan, np.nan], [2.0, 2.0]])
        )

    def test_diff_period(self):
        # GH#32995 Don't pass an incorrect axis
        pi = pd.date_range("2016-01-01", periods=3).to_period("D")
        df = pd.DataFrame({"A": pi})

        result = df.diff(1, axis=1)

        expected = (df - pd.NaT).astype(object)
        tm.assert_frame_equal(result, expected)

    def test_diff_axis1_mixed_dtypes(self):
        # GH#32995 operate column-wise when we have mixed dtypes and axis=1
        df = pd.DataFrame({"A": range(3), "B": 2 * np.arange(3, dtype=np.float64)})

        expected = pd.DataFrame({"A": [np.nan, np.nan, np.nan], "B": df["B"] / 2})

        result = df.diff(axis=1)
        tm.assert_frame_equal(result, expected)

        # GH#21437 mixed-float-dtypes
        df = pd.DataFrame(
            {"a": np.arange(3, dtype="float32"), "b": np.arange(3, dtype="float64")}
        )
        result = df.diff(axis=1)
        expected = pd.DataFrame({"a": df["a"] * np.nan, "b": df["b"] * 0})
        tm.assert_frame_equal(result, expected)

    def test_diff_axis1_mixed_dtypes_large_periods(self):
        # GH#32995 operate column-wise when we have mixed dtypes and axis=1
        df = pd.DataFrame({"A": range(3), "B": 2 * np.arange(3, dtype=np.float64)})

        expected = df * np.nan

        result = df.diff(axis=1, periods=3)
        tm.assert_frame_equal(result, expected)

    def test_diff_axis1_mixed_dtypes_negative_periods(self):
        # GH#32995 operate column-wise when we have mixed dtypes and axis=1
        df = pd.DataFrame({"A": range(3), "B": 2 * np.arange(3, dtype=np.float64)})

        expected = pd.DataFrame({"A": -1.0 * df["A"], "B": df["B"] * np.nan})

        result = df.diff(axis=1, periods=-1)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "periods, expected",
        [
            (1, {"a": [np.nan, np.nan], "b": [True, False], "c": [True, True]}),
            (2, {"a": [np.nan, np.nan], "b": [np.nan, np.nan], "c": [False, True]}),
            (-1, {"a": [True, False], "b": [True, True], "c": [np.nan, np.nan]}),
            (3, {"a": [np.nan, np.nan], "b": [np.nan, np.nan], "c": [np.nan, np.nan]}),
        ],
    )
    def test_diff_axis1_bool(self, periods, expected):
        # GH#52579 bool uses xor; columns without a counterpart are object NaN,
        #  as in mixed frames
        df = pd.DataFrame({"a": [True, False], "b": [False, False], "c": [True, True]})
        result = df.diff(periods=periods, axis=1)
        expected = pd.DataFrame(expected)
        expected = expected.astype(
            {k: object for k in expected if expected[k].isna().all()}
        )
        tm.assert_frame_equal(result, expected)

    def test_diff_axis1_bool_column_labels(self):
        # GH#52579 unsorted and duplicate column labels keep their order
        df = pd.DataFrame([[True, False, True]], columns=["z", "a", "a"])
        result = df.diff(axis=1)
        expected = pd.DataFrame(
            {0: pd.Series([np.nan], dtype=object), 1: [True], 2: [True]}
        )
        expected.columns = ["z", "a", "a"]
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "periods, expected",
        [
            (
                1,
                {
                    "a": [None, None, None],
                    "b": [True, False, None],
                    "c": [True, None, False],
                },
            ),
            (
                -1,
                {
                    "a": [True, False, None],
                    "b": [True, None, False],
                    "c": [None, None, None],
                },
            ),
            (
                3,
                {
                    "a": [None, None, None],
                    "b": [None, None, None],
                    "c": [None, None, None],
                },
            ),
        ],
    )
    @pytest.mark.parametrize(
        "dtype",
        ["boolean", pytest.param("bool[pyarrow]", marks=td.skip_if_no("pyarrow"))],
    )
    def test_diff_axis1_nullable_boolean(self, periods, expected, dtype):
        # GH#72326 nullable boolean uses xor with NA propagation, like axis=0
        df = pd.DataFrame(
            {
                "a": [True, False, None],
                "b": [False, False, True],
                "c": [True, None, True],
            },
            dtype=dtype,
        )
        result = df.diff(periods=periods, axis=1)
        tm.assert_frame_equal(result, pd.DataFrame(expected, dtype=dtype))

    @pytest.mark.parametrize(
        "periods, expected",
        [
            (
                1,
                {
                    "a": pd.Series([np.nan, np.nan], dtype=object),
                    "b": pd.array([False, None], dtype="boolean"),
                },
            ),
            (
                -1,
                {
                    "a": pd.array([False, None], dtype="boolean"),
                    "b": pd.array([None, None], dtype="boolean"),
                },
            ),
        ],
    )
    def test_diff_axis1_bool_and_nullable_boolean(self, periods, expected):
        # GH#72326 numpy bool next to nullable boolean gives nullable boolean
        df = pd.DataFrame(
            {"a": [True, False], "b": pd.array([True, None], dtype="boolean")}
        )
        result = df.diff(periods=periods, axis=1)
        tm.assert_frame_equal(result, pd.DataFrame(expected))

    def test_diff_axis1_mixed_bool(self):
        # GH#72326 adjacent bool columns use xor, other pairs subtract as before
        df = pd.DataFrame(
            {
                "a": [True, False],
                "b": [1, 2],
                "c": [False, True],
                "d": [True, True],
                "e": [0.5, 1.5],
            }
        )
        result = df.diff(axis=1)
        expected = pd.DataFrame(
            {
                "a": pd.Series([np.nan, np.nan], dtype=object),
                "b": [0, 2],
                "c": [-1, -1],
                "d": [True, False],
                "e": [-0.5, 0.5],
            }
        )
        tm.assert_frame_equal(result, expected)

        result = df.diff(periods=-2, axis=1)
        expected = pd.DataFrame(
            {
                "a": [True, True],
                "b": [0, 1],
                "c": [-0.5, -0.5],
                "d": [np.nan, np.nan],
                "e": [np.nan, np.nan],
            }
        )
        tm.assert_frame_equal(result, expected)

    def test_diff_sparse(self):
        # GH#28813 .diff() should work for sparse dataframes as well
        sparse_df = pd.DataFrame([[0, 1], [1, 0]], dtype="Sparse[int]")

        result = sparse_df.diff()
        expected = pd.DataFrame(
            [[np.nan, np.nan], [1.0, -1.0]], dtype=pd.SparseDtype("float", 0.0)
        )

        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "axis,expected",
        [
            (
                0,
                pd.DataFrame(
                    {
                        "a": [pd.NA, 0, 1, 0, pd.NA, pd.NA, pd.NA, 0],
                        "b": [pd.NA, 1, pd.NA, pd.NA, -2, 1, pd.NA, pd.NA],
                        "c": np.repeat(pd.NA, 8),  # type: ignore[call-overload]
                        "d": [pd.NA, 3, 5, 7, 9, 11, 13, 15],
                    },
                    dtype="Int64",
                ),
            ),
            (
                1,
                pd.DataFrame(
                    {
                        "a": np.repeat(pd.NA, 8),  # type: ignore[call-overload]
                        "b": [0, 1, pd.NA, 1, pd.NA, pd.NA, pd.NA, 0],
                        "c": np.repeat(pd.NA, 8),  # type: ignore[call-overload]
                        "d": np.repeat(pd.NA, 8),  # type: ignore[call-overload]
                    },
                    dtype="Int64",
                ),
            ),
        ],
    )
    def test_diff_integer_na(self, axis, expected):
        # GH#24171 IntegerNA Support for DataFrame.diff()
        df = pd.DataFrame(
            {
                "a": np.repeat([0, 1, pd.NA, 2], 2),
                "b": np.tile([0, 1, pd.NA, 2], 2),
                "c": np.repeat(pd.NA, 8),
                "d": np.arange(1, 9) ** 2,
            },
            dtype="Int64",
        )

        # Test case for default behaviour of diff
        result = df.diff(axis=axis)
        tm.assert_frame_equal(result, expected)

    def test_diff_readonly(self):
        # https://github.com/pandas-dev/pandas/issues/35559
        arr = np.random.default_rng(2).standard_normal((5, 2))
        arr.flags.writeable = False
        df = pd.DataFrame(arr)
        result = df.diff()
        expected = pd.DataFrame(np.array(df)).diff()
        tm.assert_frame_equal(result, expected)

    def test_diff_all_int_dtype(self, any_int_numpy_dtype):
        # GH 14773
        df = pd.DataFrame(range(5))
        df = df.astype(any_int_numpy_dtype)
        result = df.diff()
        expected_dtype = (
            "float32" if any_int_numpy_dtype in ("int8", "int16") else "float64"
        )
        expected = pd.DataFrame([np.nan, 1.0, 1.0, 1.0, 1.0], dtype=expected_dtype)
        tm.assert_frame_equal(result, expected)
