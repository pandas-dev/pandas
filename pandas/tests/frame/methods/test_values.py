import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm


class TestDataFrameValues:
    def test_values(self, float_frame):
        with pytest.raises(ValueError, match="read-only"):
            float_frame.values[:, 0] = 5.0
        assert (float_frame.values[:, 0] != 5).all()

    def test_more_values(self, float_string_frame):
        values = float_string_frame.values
        assert values.shape[1] == len(float_string_frame.columns)

    def test_values_mixed_dtypes(self, float_frame, float_string_frame):
        frame = float_frame
        arr = frame.values

        frame_cols = frame.columns
        for i, row in enumerate(arr):
            for j, value in enumerate(row):
                col = frame_cols[j]
                if np.isnan(value):
                    assert np.isnan(frame[col].iloc[i])
                else:
                    assert value == frame[col].iloc[i]

        # mixed type
        arr = float_string_frame[["foo", "A"]].values
        assert arr[0, 0] == "bar"

        df = pd.DataFrame({"complex": [1j, 2j, 3j], "real": [1, 2, 3]})
        arr = df.values
        assert arr[0, 0] == 1j

    def test_values_duplicates(self):
        df = pd.DataFrame(
            [[1, 2, "a", "b"], [1, 2, "a", "b"]], columns=["one", "one", "two", "two"]
        )

        result = df.values
        expected = np.array([[1, 2, "a", "b"], [1, 2, "a", "b"]], dtype=object)

        tm.assert_numpy_array_equal(result, expected)

    def test_values_with_duplicate_columns(self):
        df = pd.DataFrame([[1, 2.5], [3, 4.5]], index=[1, 2], columns=["x", "x"])
        result = df.values
        expected = np.array([[1, 2.5], [3, 4.5]])
        assert (result == expected).all().all()

    @pytest.mark.parametrize("constructor", [pd.date_range, pd.period_range])
    def test_values_casts_datetimelike_to_object(self, constructor):
        series = pd.Series(constructor("2000-01-01", periods=10, freq="D"))

        expected = series.astype("object")

        df = pd.DataFrame(
            {"a": series, "b": np.random.default_rng(2).standard_normal(len(series))}
        )

        result = df.values.squeeze()
        assert (result[:, 0] == expected.values).all()

        df = pd.DataFrame({"a": series, "b": ["foo"] * len(series)})

        result = df.values.squeeze()
        assert (result[:, 0] == expected.values).all()

    def test_frame_values_with_tz(self):
        tz = "America/Chicago"
        df = pd.DataFrame({"A": pd.date_range("2000", periods=4, tz=tz)})
        result = df.values
        expected = np.array(
            [
                [pd.Timestamp("2000-01-01", tz=tz)],
                [pd.Timestamp("2000-01-02", tz=tz)],
                [pd.Timestamp("2000-01-03", tz=tz)],
                [pd.Timestamp("2000-01-04", tz=tz)],
            ]
        )
        tm.assert_numpy_array_equal(result, expected)

        # two columns, homogeneous

        df["B"] = df["A"]
        result = df.values
        expected = np.concatenate([expected, expected], axis=1)
        tm.assert_numpy_array_equal(result, expected)

        # three columns, heterogeneous
        est = "America/New_York"
        df["C"] = df["A"].dt.tz_convert(est)

        new = np.array(
            [
                [pd.Timestamp("2000-01-01T01:00:00", tz=est)],
                [pd.Timestamp("2000-01-02T01:00:00", tz=est)],
                [pd.Timestamp("2000-01-03T01:00:00", tz=est)],
                [pd.Timestamp("2000-01-04T01:00:00", tz=est)],
            ]
        )
        expected = np.concatenate([expected, new], axis=1)
        result = df.values
        tm.assert_numpy_array_equal(result, expected)

    def test_interleave_with_tzaware(self, timezone_frame):
        # interleave with object
        result = timezone_frame.assign(D="foo").values
        expected = np.array(
            [
                [
                    pd.Timestamp("2013-01-01 00:00:00"),
                    pd.Timestamp("2013-01-02 00:00:00"),
                    pd.Timestamp("2013-01-03 00:00:00"),
                ],
                [
                    pd.Timestamp("2013-01-01 00:00:00-0500", tz="America/New_York"),
                    pd.NaT,
                    pd.Timestamp("2013-01-03 00:00:00-0500", tz="America/New_York"),
                ],
                [
                    pd.Timestamp("2013-01-01 00:00:00+0100", tz="CET"),
                    pd.NaT,
                    pd.Timestamp("2013-01-03 00:00:00+0100", tz="CET"),
                ],
                ["foo", "foo", "foo"],
            ],
            dtype=object,
        ).T
        tm.assert_numpy_array_equal(result, expected)

        # interleave with only datetime64[ns]
        result = timezone_frame.values
        expected = np.array(
            [
                [
                    pd.Timestamp("2013-01-01 00:00:00"),
                    pd.Timestamp("2013-01-02 00:00:00"),
                    pd.Timestamp("2013-01-03 00:00:00"),
                ],
                [
                    pd.Timestamp("2013-01-01 00:00:00-0500", tz="America/New_York"),
                    pd.NaT,
                    pd.Timestamp("2013-01-03 00:00:00-0500", tz="America/New_York"),
                ],
                [
                    pd.Timestamp("2013-01-01 00:00:00+0100", tz="CET"),
                    pd.NaT,
                    pd.Timestamp("2013-01-03 00:00:00+0100", tz="CET"),
                ],
            ],
            dtype=object,
        ).T
        tm.assert_numpy_array_equal(result, expected)

    def test_values_interleave_non_unique_cols(self):
        df = pd.DataFrame(
            [[pd.Timestamp("20130101"), 3.5], [pd.Timestamp("20130102"), 4.5]],
            columns=["x", "x"],
            index=[1, 2],
        )

        df_unique = df.copy()
        df_unique.columns = ["x", "y"]
        assert df_unique.values.shape == df.values.shape
        tm.assert_numpy_array_equal(df_unique.values[0], df.values[0])
        tm.assert_numpy_array_equal(df_unique.values[1], df.values[1])

    def test_values_numeric_cols(self, float_frame):
        float_frame["foo"] = "bar"

        values = float_frame[["A", "B", "C", "D"]].values
        assert values.dtype == np.float64

    def test_values_lcd(self, mixed_float_frame, mixed_int_frame):
        # mixed lcd
        values = mixed_float_frame[["A", "B", "C", "D"]].values
        assert values.dtype == np.float64

        values = mixed_float_frame[["A", "B", "C"]].values
        assert values.dtype == np.float32

        values = mixed_float_frame[["C"]].values
        assert values.dtype == np.float16

        # GH#10364
        # B uint64 forces float because there are other signed int types
        values = mixed_int_frame[["A", "B", "C", "D"]].values
        assert values.dtype == np.float64

        values = mixed_int_frame[["A", "D"]].values
        assert values.dtype == np.int64

        # B uint64 forces float because there are other signed int types
        values = mixed_int_frame[["A", "B", "C"]].values
        assert values.dtype == np.float64

        # as B and C are both unsigned, no forcing to float is needed
        values = mixed_int_frame[["B", "C"]].values
        assert values.dtype == np.uint64

        values = mixed_int_frame[["A", "C"]].values
        assert values.dtype == np.int32

        values = mixed_int_frame[["C", "D"]].values
        assert values.dtype == np.int64

        values = mixed_int_frame[["A"]].values
        assert values.dtype == np.int32

        values = mixed_int_frame[["C"]].values
        assert values.dtype == np.uint8

    @pytest.mark.parametrize(
        "cats, other, expected_dtype",
        [([1, 2], [3, 4], np.float64), ([True, False], [True, False], object)],
    )
    def test_values_categorical_with_nan(self, cats, other, expected_dtype):
        # GH#38240 NaN in a categorical column was cast to the other column's
        # int/bool dtype
        df = pd.DataFrame({"a": pd.Categorical(cats, categories=cats), "b": other})
        # the interleaved dtype is cached before the in-place setitem
        assert df.values.dtype == df["b"].dtype
        df.iloc[1, 0] = np.nan

        expected = np.array(
            [[cats[0], other[0]], [np.nan, other[1]]], dtype=expected_dtype
        )
        tm.assert_numpy_array_equal(df.values, expected)
        tm.assert_numpy_array_equal(df.to_numpy(), expected)
        tm.assert_numpy_array_equal(df.T.values, expected.T)
        tm.assert_numpy_array_equal(df.to_numpy(na_value=np.nan), expected)

        expected[1, 0] = -1
        tm.assert_numpy_array_equal(df.to_numpy(na_value=-1), expected)


class TestPrivateValues:
    def test_private_values_dt64tz(self):
        dta = pd.date_range("2000", periods=4, tz="America/Chicago")._data.reshape(
            -1, 1
        )

        df = pd.DataFrame(dta, columns=["A"])
        tm.assert_equal(df._values, dta)

        assert not np.shares_memory(df._values._ndarray, dta._ndarray)

        # TimedeltaArray
        tda = dta - dta
        df2 = df - df
        tm.assert_equal(df2._values, tda)

    def test_private_values_dt64tz_multicol(self):
        dta = pd.date_range("2000", periods=8, tz="America/Chicago")._data.reshape(
            -1, 2
        )

        df = pd.DataFrame(dta, columns=["A", "B"])
        tm.assert_equal(df._values, dta)

        assert not np.shares_memory(df._values._ndarray, dta._ndarray)

        # TimedeltaArray
        tda = dta - dta
        df2 = df - df
        tm.assert_equal(df2._values, tda)

    def test_private_values_dt64_multiblock(self):
        dta = pd.date_range("2000", periods=8)._data

        df = pd.DataFrame({"A": dta[:4]}, copy=False)
        df["B"] = dta[4:]

        assert len(df._mgr.blocks) == 2

        result = df._values
        expected = dta.reshape(2, 4).T
        tm.assert_equal(result, expected)
