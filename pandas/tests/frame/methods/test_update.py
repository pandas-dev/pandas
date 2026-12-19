import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm


class TestDataFrameUpdate:
    def test_update_nan(self):
        # #15593 #15617
        # test 1
        df1 = pd.DataFrame({"A": [1.0, 2, 3], "B": pd.date_range("2000", periods=3)})
        df2 = pd.DataFrame({"A": [None, 2, 3]})
        expected = df1.copy()
        df1.update(df2, overwrite=False, inplace=True)

        tm.assert_frame_equal(df1, expected)

        # test 2
        df1 = pd.DataFrame({"A": [1.0, None, 3], "B": pd.date_range("2000", periods=3)})
        df2 = pd.DataFrame({"A": [None, 2, 3]})
        expected = pd.DataFrame(
            {"A": [1.0, 2, 3], "B": pd.date_range("2000", periods=3)}
        )
        df1.update(df2, overwrite=False, inplace=True)

        tm.assert_frame_equal(df1, expected)

    def test_update(self):
        df = pd.DataFrame(
            [[1.5, np.nan, 3.0], [1.5, np.nan, 3.0], [1.5, np.nan, 3], [1.5, np.nan, 3]]
        )

        other = pd.DataFrame([[3.6, 2.0, np.nan], [np.nan, np.nan, 7]], index=[1, 3])

        df.update(other, inplace=True)

        expected = pd.DataFrame(
            [[1.5, np.nan, 3], [3.6, 2, 3], [1.5, np.nan, 3], [1.5, np.nan, 7.0]]
        )
        tm.assert_frame_equal(df, expected)

    def test_update_dtypes(self):
        # gh 3016
        df = pd.DataFrame(
            [[1.0, 2.0, False, True], [4.0, 5.0, True, False]],
            columns=["A", "B", "bool1", "bool2"],
        )

        other = pd.DataFrame([[45, 45]], index=[0], columns=["A", "B"])
        df.update(other, inplace=True)

        expected = pd.DataFrame(
            [[45.0, 45.0, False, True], [4.0, 5.0, True, False]],
            columns=["A", "B", "bool1", "bool2"],
        )
        tm.assert_frame_equal(df, expected)

    def test_update_nooverwrite(self):
        df = pd.DataFrame(
            [[1.5, np.nan, 3.0], [1.5, np.nan, 3.0], [1.5, np.nan, 3], [1.5, np.nan, 3]]
        )

        other = pd.DataFrame([[3.6, 2.0, np.nan], [np.nan, np.nan, 7]], index=[1, 3])

        df.update(other, overwrite=False, inplace=True)

        expected = pd.DataFrame(
            [[1.5, np.nan, 3], [1.5, 2, 3], [1.5, np.nan, 3], [1.5, np.nan, 3.0]]
        )
        tm.assert_frame_equal(df, expected)

    def test_update_filtered(self):
        df = pd.DataFrame(
            [[1.5, np.nan, 3.0], [1.5, np.nan, 3.0], [1.5, np.nan, 3], [1.5, np.nan, 3]]
        )

        other = pd.DataFrame([[3.6, 2.0, np.nan], [np.nan, np.nan, 7]], index=[1, 3])

        df.update(other, filter_func=lambda x: x > 2, inplace=True)

        expected = pd.DataFrame(
            [[1.5, np.nan, 3], [1.5, np.nan, 3], [1.5, np.nan, 3], [1.5, np.nan, 7.0]]
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "bad_kwarg, exception, msg",
        [
            # errors must be 'ignore' or 'raise'
            ({"errors": "something"}, ValueError, "The parameter errors must.*"),
            ({"join": "inner"}, NotImplementedError, "Only left join is supported"),
        ],
    )
    def test_update_raise_bad_parameter(self, bad_kwarg, exception, msg):
        df = pd.DataFrame([[1.5, 1, 3.0]])
        with pytest.raises(exception, match=msg):
            df.update(df, **bad_kwarg, inplace=True)

    def test_update_join_deprecated(self):
        # GH#21855
        df = pd.DataFrame({"A": [1.0, np.nan]})
        other = pd.DataFrame({"A": [np.nan, 2.0]})
        msg = "The 'join' keyword in DataFrame.update is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            df.update(other, join="left")
        tm.assert_frame_equal(df, pd.DataFrame({"A": [1.0, 2.0]}))

    def test_update_raise_on_overlap(self):
        df = pd.DataFrame(
            [[1.5, 1, 3.0], [1.5, np.nan, 3.0], [1.5, np.nan, 3], [1.5, np.nan, 3]]
        )

        other = pd.DataFrame([[2.0, np.nan], [np.nan, 7]], index=[1, 3], columns=[1, 2])
        with pytest.raises(ValueError, match="Data overlaps"):
            df.update(other, errors="raise", inplace=True)

    def test_update_from_non_df(self):
        d = {"a": pd.Series([1, 2, 3, 4]), "b": pd.Series([5, 6, 7, 8])}
        df = pd.DataFrame(d)

        d["a"] = pd.Series([5, 6, 7, 8])
        df.update(d, inplace=True)

        expected = pd.DataFrame(d)

        tm.assert_frame_equal(df, expected)

        d = {"a": [1, 2, 3, 4], "b": [5, 6, 7, 8]}
        df = pd.DataFrame(d)

        d["a"] = [5, 6, 7, 8]
        df.update(d, inplace=True)

        expected = pd.DataFrame(d)

        tm.assert_frame_equal(df, expected)

    def test_update_datetime_tz(self):
        # GH 25807
        result = pd.DataFrame([pd.Timestamp("2019", tz="UTC")])
        with tm.assert_produces_warning(None):
            result.update(result, inplace=True)
        expected = pd.DataFrame([pd.Timestamp("2019", tz="UTC")])
        tm.assert_frame_equal(result, expected)

    def test_update_datetime_tz_in_place(self):
        # https://github.com/pandas-dev/pandas/issues/56227
        result = pd.DataFrame([pd.Timestamp("2019", tz="UTC")])
        orig = result.copy()
        view = result[:]
        result.update(result + pd.Timedelta(days=1), inplace=True)
        expected = pd.DataFrame([pd.Timestamp("2019-01-02", tz="UTC")])
        tm.assert_frame_equal(result, expected)
        tm.assert_frame_equal(view, orig)

    def test_update_with_different_dtype(self):
        # GH#3217
        df = pd.DataFrame({"a": [1, 3], "b": [np.nan, 2]})
        df["c"] = np.nan
        with pytest.raises(TypeError, match="Invalid value"):
            df.update({"c": pd.Series(["foo"], index=[0])}, inplace=True)

    @pytest.mark.parametrize("dtype", ["str", object])
    def test_update_modify_view(self, dtype):
        # GH#47188
        df = pd.DataFrame({"A": ["1", np.nan], "B": ["100", np.nan]}, dtype=dtype)
        df2 = pd.DataFrame({"A": ["a", "x"], "B": ["100", "200"]}, dtype=dtype)
        df2_orig = df2.copy()
        result_view = df2[:]
        df2.update(df, inplace=True)
        expected = pd.DataFrame({"A": ["1", "x"], "B": ["100", "200"]}, dtype=dtype)
        tm.assert_frame_equal(df2, expected)
        tm.assert_frame_equal(result_view, df2_orig)

    def test_update_dt_column_with_NaT_create_column(self):
        # GH#16713
        df = pd.DataFrame({"A": [1, None], "B": [pd.NaT, pd.to_datetime("2016-01-01")]})
        df2 = pd.DataFrame({"A": [2, 3]})
        df.update(df2, overwrite=False, inplace=True)
        expected = pd.DataFrame(
            {"A": [1.0, 3.0], "B": [pd.NaT, pd.to_datetime("2016-01-01")]}
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "value_df, value_other, dtype",
        [
            (True, False, bool),
            (1, 2, int),
            (1.0, 2.0, float),
            (1.0 + 1j, 2.0 + 2j, complex),
            (np.uint64(1), np.uint(2), np.dtype("ubyte")),
            (np.uint64(1), np.uint(2), np.dtype("intc")),
            ("a", "b", pd.StringDtype()),
            (
                pd.to_timedelta("1 ms"),
                pd.to_timedelta("2 ms"),
                np.dtype("timedelta64[ns]"),
            ),
            (
                np.datetime64("2000-01-01T00:00:00"),
                np.datetime64("2000-01-02T00:00:00"),
                np.dtype("datetime64[ns]"),
            ),
            (1, 2, pd.Int64Dtype()),
        ],
    )
    def test_update_preserve_dtype(self, value_df, value_other, dtype):
        # GH#55509
        df = pd.DataFrame({"a": [value_df] * 2}, index=[1, 2], dtype=dtype)
        other = pd.DataFrame({"a": [value_other]}, index=[1], dtype=dtype)
        expected = pd.DataFrame(
            {"a": [value_other, value_df]}, index=[1, 2], dtype=dtype
        )
        df.update(other, inplace=True)
        tm.assert_frame_equal(df, expected)

    def test_update_raises_on_duplicate_argument_index(self):
        # GH#55509
        df = pd.DataFrame({"a": [1, 1]}, index=[1, 2])
        other = pd.DataFrame({"a": [2, 3]}, index=[1, 1])
        with pytest.raises(ValueError, match="duplicate index"):
            df.update(other, inplace=True)

    def test_update_without_intersection(self):
        # GH#63452
        orig = pd.DataFrame({"a": [1]}, index=[1])
        df = orig.copy()
        other = pd.DataFrame({"a": [2]}, index=[2])
        df.update(other, inplace=True)
        tm.assert_frame_equal(df, orig)

    def test_update_on_duplicate_frame_unique_argument_index(self):
        # GH#55509
        df = pd.DataFrame({"a": [1, 1, 1]}, index=[1, 1, 2], dtype=np.dtype("intc"))
        other = pd.DataFrame({"a": [2, 3]}, index=[1, 2], dtype=np.dtype("intc"))
        expected = pd.DataFrame(
            {"a": [2, 2, 3]}, index=[1, 1, 2], dtype=np.dtype("intc")
        )
        df.update(other, inplace=True)
        tm.assert_frame_equal(df, expected)

    def test_update_preserve_mixed_dtypes(self):
        # GH#44104
        dtype1 = pd.Int64Dtype()
        dtype2 = pd.StringDtype()
        df = pd.DataFrame({"a": [1, 2, 3], "b": ["x", "y", "z"]})
        df = df.astype({"a": dtype1, "b": dtype2})

        other = pd.DataFrame({"a": [4, 5], "b": ["a", "b"]})
        other = other.astype({"a": dtype1, "b": dtype2})

        expected = pd.DataFrame({"a": [4, 5, 3], "b": ["a", "b", "z"]})
        expected = expected.astype({"a": dtype1, "b": dtype2})

        df.update(other, inplace=True)
        tm.assert_frame_equal(df, expected)

    def test_update_datetime_column_after_setting_none(self):
        # GH#29462

        df = pd.DataFrame({"date": [pd.Timestamp("2026-02-05")]})

        other = df.copy()
        other["date"] = None

        other.update(df, inplace=True)
        expected = pd.DataFrame({"date": [pd.Timestamp("2026-02-05")]}, dtype=object)

        tm.assert_frame_equal(other, expected)

    def test_update_inplace_default_deprecated(self):
        # GH#21858
        df = pd.DataFrame({"a": [1.0, 2.0]})
        msg = "DataFrame.update modifying the DataFrame in place by default"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = df.update(pd.DataFrame({"a": [3.0]}))
        assert result is None
        tm.assert_frame_equal(df, pd.DataFrame({"a": [3.0, 2.0]}))

    def test_update_not_inplace(self):
        # GH#21858
        df = pd.DataFrame({"a": [1.0, 2.0, 3.0], "b": [4.0, 5.0, 6.0]})
        df_orig = df.copy()

        result = df.update(pd.DataFrame({"b": [100.0]}, index=[1]), inplace=False)
        expected = pd.DataFrame({"a": [1.0, 2.0, 3.0], "b": [4.0, 100.0, 6.0]})
        tm.assert_frame_equal(result, expected)
        tm.assert_frame_equal(df, df_orig)

        # no overlapping index labels
        result = df.update(pd.DataFrame({"b": [100.0]}, index=[5]), inplace=False)
        tm.assert_frame_equal(result, df_orig)
        assert result is not df
