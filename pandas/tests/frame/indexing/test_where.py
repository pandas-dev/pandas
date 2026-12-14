from datetime import datetime

import numpy as np
import pytest

from pandas.errors import Pandas4Warning
import pandas.util._test_decorators as td

from pandas.core.dtypes.common import is_scalar

import pandas as pd
import pandas._testing as tm


@pytest.fixture(params=["default", "float_string", "mixed_float", "mixed_int"])
def where_frame(request, float_string_frame, mixed_float_frame, mixed_int_frame):
    if request.param == "default":
        return pd.DataFrame(
            np.random.default_rng(2).standard_normal((5, 3)), columns=["A", "B", "C"]
        )
    if request.param == "float_string":
        return float_string_frame
    if request.param == "mixed_float":
        return mixed_float_frame
    if request.param == "mixed_int":
        return mixed_int_frame


def _safe_add(df):
    # only add to the numeric items
    def is_ok(s):
        return (
            issubclass(s.dtype.type, (np.integer, np.floating)) and s.dtype != "uint8"
        )

    return pd.DataFrame(dict((c, s + 1) if is_ok(s) else (c, s) for c, s in df.items()))


class TestDataFrameIndexingWhere:
    def test_where_get(self, where_frame, float_string_frame):
        def _check_get(df, cond, check_dtypes=True):
            other1 = _safe_add(df)
            rs = df.where(cond, other1)
            rs2 = df.where(cond.values, other1)
            for k, v in rs.items():
                exp = pd.Series(
                    np.where(cond[k], df[k], other1[k]), index=v.index, name=k
                )
                tm.assert_series_equal(v, exp)
            tm.assert_frame_equal(rs, rs2)

            # dtypes
            if check_dtypes:
                assert (rs.dtypes == df.dtypes).all()

        # check getting
        df = where_frame
        if df is float_string_frame:
            msg = "|".join(
                [
                    "'>' not supported between instances of 'str' and 'int'",
                    "Invalid comparison",
                ]
            )
            with pytest.raises(TypeError, match=msg):
                df > 0
            return
        cond = df > 0
        _check_get(df, cond)

    def test_where_upcasting(self):
        # upcasting case (GH # 2794)
        df = pd.DataFrame(
            {
                c: pd.Series([1] * 3, dtype=c)
                for c in ["float32", "float64", "int32", "int64"]
            }
        )
        df.iloc[1, :] = 0
        result = df.dtypes
        expected = pd.Series(
            [
                np.dtype("float32"),
                np.dtype("float64"),
                np.dtype("int32"),
                np.dtype("int64"),
            ],
            index=["float32", "float64", "int32", "int64"],
        )

        # when we don't preserve boolean casts
        #
        # expected = Series({ 'float32' : 1, 'float64' : 3 })

        tm.assert_series_equal(result, expected)

    def test_where_alignment(self, where_frame, float_string_frame):
        # aligning
        def _check_align(df, cond, other, check_dtypes=True):
            rs = df.where(cond, other)
            for i, k in enumerate(rs.columns):
                result = rs[k]
                d = df[k].values
                c = cond[k].reindex(df[k].index).fillna(False).values

                if is_scalar(other):
                    o = other
                elif isinstance(other, np.ndarray):
                    o = pd.Series(other[:, i], index=result.index).values
                else:
                    o = other[k].values

                new_values = d if c.all() else np.where(c, d, o)
                expected = pd.Series(new_values, index=result.index, name=k)

                # since we can't always have the correct numpy dtype
                # as numpy doesn't know how to downcast, don't check
                tm.assert_series_equal(result, expected, check_dtype=False)

            # dtypes
            # can't check dtype when other is an ndarray

            if check_dtypes and not isinstance(other, np.ndarray):
                assert (rs.dtypes == df.dtypes).all()

        df = where_frame
        if df is float_string_frame:
            msg = "|".join(
                [
                    "'>' not supported between instances of 'str' and 'int'",
                    "Invalid comparison",
                ]
            )
            with pytest.raises(TypeError, match=msg):
                df > 0
            return

        # other is a frame
        cond = (df > 0)[1:]
        _check_align(df, cond, _safe_add(df))

        # check other is ndarray
        cond = df > 0
        _check_align(df, cond, (_safe_add(df).values))

        # integers are upcast, so don't check the dtypes
        cond = df > 0
        check_dtypes = all(not issubclass(s.type, np.integer) for s in df.dtypes)
        _check_align(df, cond, np.nan, check_dtypes=check_dtypes)

    def test_where_invalid(self):
        # invalid conditions
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((5, 3)), columns=["A", "B", "C"]
        )
        cond = df > 0

        err1 = (df + 1).values[0:2, :]
        msg = "other must be the same shape as self when an ndarray"
        with pytest.raises(ValueError, match=msg):
            df.where(cond, err1)

        err2 = cond.iloc[:2, :].values
        other1 = _safe_add(df)
        msg = "Array conditional must be same shape as self"
        with pytest.raises(ValueError, match=msg):
            df.where(err2, other1)

        with pytest.raises(ValueError, match=msg):
            df.mask(True)
        with pytest.raises(ValueError, match=msg):
            df.mask(0)

    def test_where_set(self, where_frame, float_string_frame, mixed_int_frame):
        # where inplace

        def _check_set(df, cond, check_dtypes=True):
            dfi = df.copy()
            econd = cond.reindex_like(df).fillna(False).infer_objects()
            expected = dfi.mask(~econd)

            result = dfi.where(cond, np.nan, inplace=True)
            assert result is dfi
            tm.assert_frame_equal(dfi, expected)

            # dtypes (and confirm upcasts)x
            if check_dtypes:
                for k, v in df.dtypes.items():
                    if issubclass(v.type, np.integer) and not cond[k].all():
                        v = np.dtype("float64")
                    assert dfi[k].dtype == v

        df = where_frame
        if df is float_string_frame:
            msg = "|".join(
                [
                    "'>' not supported between instances of 'str' and 'int'",
                    "Invalid comparison",
                ]
            )
            with pytest.raises(TypeError, match=msg):
                df > 0
            return
        if df is mixed_int_frame:
            df = df.astype("float64")

        cond = df > 0
        _check_set(df, cond)

        cond = df >= 0
        _check_set(df, cond)

        # aligning
        cond = (df >= 0)[1:]
        _check_set(df, cond)

    def test_where_series_slicing(self):
        # GH 10218
        # test DataFrame.where with Series slicing
        df = pd.DataFrame({"a": range(3), "b": range(4, 7)})
        result = df.where(df["a"] == 1)
        expected = df[df["a"] == 1].reindex(df.index)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("klass", [list, tuple, np.array])
    def test_where_array_like(self, klass):
        # see gh-15414
        df = pd.DataFrame({"a": [1, 2, 3]})
        cond = [[False], [True], [True]]
        expected = pd.DataFrame({"a": [np.nan, 2, 3]})

        result = df.where(klass(cond))
        tm.assert_frame_equal(result, expected)

        df["b"] = 2
        expected["b"] = [2, np.nan, 2]
        cond = [[False, True], [True, False], [True, True]]

        result = df.where(klass(cond))
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "cond",
        [
            [[1], [0], [1]],
            pd.Series([[2], [5], [7]]),
            pd.DataFrame({"a": [2, 5, 7]}),
            [["True"], ["False"], ["True"]],
            [[pd.Timestamp("2017-01-01")], [pd.NaT], [pd.Timestamp("2017-01-02")]],
        ],
    )
    def test_where_invalid_input_single(self, cond):
        # see gh-15414: only boolean arrays accepted
        df = pd.DataFrame({"a": [1, 2, 3]})
        msg = "Boolean array expected for the condition"

        with pytest.raises(TypeError, match=msg):
            df.where(cond)

    @pytest.mark.parametrize(
        "cond",
        [
            [[0, 1], [1, 0], [1, 1]],
            pd.Series([[0, 2], [5, 0], [4, 7]]),
            [["False", "True"], ["True", "False"], ["True", "True"]],
            pd.DataFrame({"a": [2, 5, 7], "b": [4, 8, 9]}),
            [
                [pd.NaT, pd.Timestamp("2017-01-01")],
                [pd.Timestamp("2017-01-02"), pd.NaT],
                [pd.Timestamp("2017-01-03"), pd.Timestamp("2017-01-03")],
            ],
        ],
    )
    def test_where_invalid_input_multiple(self, cond):
        # see gh-15414: only boolean arrays accepted
        df = pd.DataFrame({"a": [1, 2, 3], "b": [2, 2, 2]})
        msg = "Boolean array expected for the condition"

        with pytest.raises(TypeError, match=msg):
            df.where(cond)

    def test_where_dataframe_col_match(self):
        df = pd.DataFrame([[1, 2, 3], [4, 5, 6]])
        cond = pd.DataFrame([[True, False, True], [False, False, True]])

        result = df.where(cond)
        expected = pd.DataFrame([[1.0, np.nan, 3], [np.nan, np.nan, 6]])
        tm.assert_frame_equal(result, expected)

        # this *does* align, though has no matching columns
        cond.columns = ["a", "b", "c"]
        result = df.where(cond)
        expected = pd.DataFrame(np.nan, index=df.index, columns=df.columns)
        tm.assert_frame_equal(result, expected)

    def test_where_ndframe_align(self):
        msg = "Array conditional must be same shape as self"
        df = pd.DataFrame([[1, 2, 3], [4, 5, 6]])

        cond = [True]
        with pytest.raises(ValueError, match=msg):
            df.where(cond)

        expected = pd.DataFrame([[1, 2, 3], [np.nan, np.nan, np.nan]])

        out = df.where(pd.Series(cond))
        tm.assert_frame_equal(out, expected)

        cond = np.array([False, True, False, True])
        with pytest.raises(ValueError, match=msg):
            df.where(cond)

        expected = pd.DataFrame([[np.nan, np.nan, np.nan], [4, 5, 6]])

        out = df.where(pd.Series(cond))
        tm.assert_frame_equal(out, expected)

    def test_where_bug(self):
        # see gh-2793
        df_orig = pd.DataFrame(
            {"a": [1.0, 2.0, 3.0, 4.0], "b": [4.0, 3.0, 2.0, 1.0]}, dtype="float64"
        )
        expected = pd.DataFrame(
            {"a": [np.nan, np.nan, 3.0, 4.0], "b": [4.0, 3.0, np.nan, np.nan]},
            dtype="float64",
        )

        df = df_orig.copy()
        result = df.where(df > 2, np.nan)
        tm.assert_frame_equal(result, expected)
        tm.assert_frame_equal(df, df_orig)

        df = df_orig.copy()
        result = df.where(df > 2, np.nan, inplace=True)
        assert result is df
        tm.assert_frame_equal(df, expected)

    def test_where_bug_mixed(self, any_signed_int_numpy_dtype):
        # see gh-2793
        df_orig = pd.DataFrame(
            {
                "a": np.array([1, 2, 3, 4], dtype=any_signed_int_numpy_dtype),
                "b": np.array([4.0, 3.0, 2.0, 1.0], dtype="float64"),
            }
        )

        expected = pd.DataFrame(
            {"a": [-1, -1, 3, 4], "b": [4.0, 3.0, -1, -1]},
        ).astype({"a": any_signed_int_numpy_dtype, "b": "float64"})

        df = df_orig.copy()
        result = df.where(df > 2, -1)
        tm.assert_frame_equal(result, expected)
        tm.assert_frame_equal(df, df_orig)

        df = df_orig.copy()
        result = df.where(df > 2, -1, inplace=True)
        assert result is df
        tm.assert_frame_equal(df, expected)

    def test_where_bug_transposition(self):
        # see gh-7506
        a = pd.DataFrame({0: [1, 2], 1: [3, 4], 2: [5, 6]})
        b = pd.DataFrame({0: [np.nan, 8], 1: [9, np.nan], 2: [np.nan, np.nan]})
        do_not_replace = b.isna() | (a > b)

        expected = a.copy()
        expected[~do_not_replace] = b
        expected[[0, 1]] = expected[[0, 1]].astype("float64")

        result = a.where(do_not_replace, b)
        tm.assert_frame_equal(result, expected)

        a = pd.DataFrame({0: [4, 6], 1: [1, 0]})
        b = pd.DataFrame({0: [np.nan, 3], 1: [3, np.nan]})
        do_not_replace = b.isna() | (a > b)

        expected = a.copy()
        expected[~do_not_replace] = b
        expected[1] = expected[1].astype("float64")

        result = a.where(do_not_replace, b)
        tm.assert_frame_equal(result, expected)

    def test_where_datetime(self):
        # GH 3311
        df = pd.DataFrame(
            {
                "A": pd.date_range("20130102", periods=5),
                "B": pd.date_range("20130104", periods=5),
                "C": np.random.default_rng(2).standard_normal(5),
            }
        )

        stamp = datetime(2013, 1, 3)
        msg = "'>' not supported between instances of 'float' and 'datetime.datetime'"
        with pytest.raises(TypeError, match=msg):
            df > stamp

        result = df[df.iloc[:, :-1] > stamp]

        expected = df.copy()
        expected.loc[[0, 1], "A"] = np.nan

        expected.loc[:, "C"] = np.nan
        tm.assert_frame_equal(result, expected)

    def test_where_none(self):
        # GH 4667
        # setting with None changes dtype
        df = pd.DataFrame({"series": pd.Series(range(10))}).astype(float)
        df[df > 7] = None
        expected = pd.DataFrame(
            {"series": pd.Series([0, 1, 2, 3, 4, 5, 6, 7, np.nan, np.nan])}
        )
        tm.assert_frame_equal(df, expected)

        # GH 7656
        df = pd.DataFrame(
            [
                {"A": 1, "B": np.nan, "C": "Test"},
                {"A": np.nan, "B": "Test", "C": np.nan},
            ]
        )

        orig = df.copy()

        mask = ~pd.isna(df)
        df.where(mask, None, inplace=True)
        expected = pd.DataFrame(
            {
                "A": [1.0, np.nan],
                "B": [None, "Test"],
                "C": ["Test", None],
            }
        )
        tm.assert_frame_equal(df, expected)

        df = orig.copy()
        df[~mask] = None
        tm.assert_frame_equal(df, expected)

    def test_where_empty_df_and_empty_cond_having_non_bool_dtypes(self):
        # see gh-21947
        df = pd.DataFrame(columns=["a"])
        cond = df
        assert (cond.dtypes == object).all()

        result = df.where(cond)
        tm.assert_frame_equal(result, df)

    def test_where_align(self):
        def create():
            df = pd.DataFrame(np.random.default_rng(2).standard_normal((10, 3)))
            df.iloc[3:5, 0] = np.nan
            df.iloc[4:6, 1] = np.nan
            df.iloc[5:8, 2] = np.nan
            return df

        # series
        df = create()
        expected = df.fillna(df.mean())
        result = df.where(pd.notna(df), df.mean(), axis="columns")
        tm.assert_frame_equal(result, expected)

        result = df.where(pd.notna(df), df.mean(), inplace=True, axis="columns")
        assert result is df
        tm.assert_frame_equal(df, expected)

        df = create().fillna(0)
        expected = df.apply(lambda x, y: x.where(x > 0, y), y=df[0])
        result = df.where(df > 0, df[0], axis="index")
        tm.assert_frame_equal(result, expected)
        result = df.where(df > 0, df[0], axis="rows")
        tm.assert_frame_equal(result, expected)

        # frame
        df = create()
        expected = df.fillna(1)
        result = df.where(
            pd.notna(df), pd.DataFrame(1, index=df.index, columns=df.columns)
        )
        tm.assert_frame_equal(result, expected)

    def test_where_complex(self):
        # GH 6345
        expected = pd.DataFrame([[1 + 1j, 2], [np.nan, 4 + 1j]], columns=["a", "b"])
        df = pd.DataFrame([[1 + 1j, 2], [5 + 1j, 4 + 1j]], columns=["a", "b"])
        df[df.abs() >= 5] = np.nan
        tm.assert_frame_equal(df, expected)

    def test_where_axis(self):
        # GH 9736
        df_orig = pd.DataFrame(np.random.default_rng(2).standard_normal((2, 2)))
        mask = pd.DataFrame([[False, False], [False, False]])
        ser = pd.Series([0, 1])

        df = df_orig.copy()
        expected = pd.DataFrame([[0, 0], [1, 1]], dtype="float64")
        result = df.where(mask, ser, axis="index")
        tm.assert_frame_equal(result, expected)

        df = df_orig.copy()
        result = df.where(mask, ser, axis="index", inplace=True)
        assert result is df
        tm.assert_frame_equal(result, expected)

        df = df_orig.copy()
        expected = pd.DataFrame([[0, 1], [0, 1]], dtype="float64")
        result = df.where(mask, ser, axis="columns")
        tm.assert_frame_equal(result, expected)

        df = df_orig.copy()
        result = df.copy()
        result = df.where(mask, ser, axis="columns", inplace=True)
        assert result is df
        tm.assert_frame_equal(df, expected)

    def test_where_axis_with_upcast(self):
        # Upcast needed
        df = pd.DataFrame([[1, 2], [3, 4]], dtype="int64")
        mask = pd.DataFrame([[False, False], [False, False]])
        ser = pd.Series([0, np.nan])

        expected = pd.DataFrame([[0, 0], [np.nan, np.nan]], dtype="float64")
        result = df.where(mask, ser, axis="index")
        tm.assert_frame_equal(result, expected)

        result = df.copy()
        with pytest.raises(TypeError, match="Invalid value"):
            result.where(mask, ser, axis="index", inplace=True)

        expected = pd.DataFrame([[0, np.nan], [0, np.nan]])
        result = df.where(mask, ser, axis="columns")
        tm.assert_frame_equal(result, expected)

        with pytest.raises(TypeError, match="Invalid value"):
            df.where(mask, ser, axis="columns", inplace=True)

    def test_where_axis_multiple_dtypes(self):
        # Multiple dtypes (=> multiple Blocks)
        df_orig = pd.concat(
            [
                pd.DataFrame(np.random.default_rng(2).standard_normal((10, 2))),
                pd.DataFrame(
                    np.random.default_rng(2).integers(0, 10, size=(10, 2)),
                    dtype="int64",
                ),
            ],
            ignore_index=True,
            axis=1,
        )
        mask = pd.DataFrame(False, columns=df_orig.columns, index=df_orig.index)
        s1 = pd.Series(1, index=df_orig.columns)
        s2 = pd.Series(2, index=df_orig.index)

        df = df_orig.copy()
        result = df.where(mask, s1, axis="columns")
        expected = pd.DataFrame(1.0, columns=df_orig.columns, index=df_orig.index)
        expected[2] = expected[2].astype("int64")
        expected[3] = expected[3].astype("int64")
        tm.assert_frame_equal(result, expected)

        df = df_orig.copy()
        result = df.where(mask, s1, axis="columns", inplace=True)
        assert result is df
        tm.assert_frame_equal(df, expected)

        df = df_orig.copy()
        result = df.where(mask, s2, axis="index")
        expected = pd.DataFrame(2.0, columns=df_orig.columns, index=df_orig.index)
        expected[2] = expected[2].astype("int64")
        expected[3] = expected[3].astype("int64")
        tm.assert_frame_equal(result, expected)

        df = df_orig.copy()
        result = df.where(mask, s2, axis="index", inplace=True)
        assert result is df
        tm.assert_frame_equal(df, expected)

        # DataFrame vs DataFrame
        d1 = df_orig.copy().drop(1, axis=0)
        # Explicit cast to avoid implicit cast when setting value to np.nan
        expected = df_orig.copy().astype("float")
        expected.loc[1, :] = np.nan

        df = df_orig.copy()
        result = df.where(mask, d1)
        tm.assert_frame_equal(result, expected)
        result = df.where(mask, d1, axis="index")
        tm.assert_frame_equal(result, expected)
        df = df_orig.copy()
        with pytest.raises(TypeError, match="Invalid value"):
            df.where(mask, d1, inplace=True)
        with pytest.raises(TypeError, match="Invalid value"):
            df.where(mask, d1, inplace=True, axis="index")

        d2 = df_orig.copy().drop(1, axis=1)
        expected = df_orig.copy()
        expected.loc[:, 1] = np.nan

        df = df_orig.copy()
        result = df.where(mask, d2)
        tm.assert_frame_equal(result, expected)
        result = df.where(mask, d2, axis="columns")
        tm.assert_frame_equal(result, expected)
        df = df_orig.copy()
        result = df.where(mask, d2, inplace=True)
        assert result is df
        tm.assert_frame_equal(df, expected)
        df = df_orig.copy()
        result = df.where(mask, d2, inplace=True, axis="columns")
        assert result is df
        tm.assert_frame_equal(df, expected)

    def test_where_callable(self):
        # GH 12533
        df = pd.DataFrame([[1, 2, 3], [4, 5, 6], [7, 8, 9]])
        result = df.where(lambda x: x > 4, lambda x: x + 1)
        exp = pd.DataFrame([[2, 3, 4], [5, 5, 6], [7, 8, 9]])
        tm.assert_frame_equal(result, exp)
        tm.assert_frame_equal(result, df.where(df > 4, df + 1))

        # return ndarray and scalar
        result = df.where(lambda x: (x % 2 == 0).values, lambda x: 99)
        exp = pd.DataFrame([[99, 2, 99], [4, 99, 6], [99, 8, 99]])
        tm.assert_frame_equal(result, exp)
        tm.assert_frame_equal(result, df.where(df % 2 == 0, 99))

        # chain
        result = (df + 2).where(lambda x: x > 8, lambda x: x + 10)
        exp = pd.DataFrame([[13, 14, 15], [16, 17, 18], [9, 10, 11]])
        tm.assert_frame_equal(result, exp)
        tm.assert_frame_equal(result, (df + 2).where((df + 2) > 8, (df + 2) + 10))

    def test_where_tz_values(self, tz_naive_fixture, frame_or_series):
        obj1 = pd.DataFrame(
            pd.DatetimeIndex(["20150101", "20150102", "20150103"], tz=tz_naive_fixture),
            columns=["date"],
        )
        obj2 = pd.DataFrame(
            pd.DatetimeIndex(["20150103", "20150104", "20150105"], tz=tz_naive_fixture),
            columns=["date"],
        )
        mask = pd.DataFrame([True, True, False], columns=["date"])
        exp = pd.DataFrame(
            pd.DatetimeIndex(["20150101", "20150102", "20150105"], tz=tz_naive_fixture),
            columns=["date"],
        )
        if frame_or_series is pd.Series:
            obj1 = obj1["date"]
            obj2 = obj2["date"]
            mask = mask["date"]
            exp = exp["date"]

        result = obj1.where(mask, obj2)
        tm.assert_equal(exp, result)

    def test_df_where_change_dtype(self):
        # GH#16979
        df = pd.DataFrame(np.arange(2 * 3).reshape(2, 3), columns=list("ABC"))
        mask = np.array([[True, False, False], [False, False, True]])

        result = df.where(mask)
        expected = pd.DataFrame(
            [[0, np.nan, np.nan], [np.nan, np.nan, 5]], columns=list("ABC")
        )

        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("kwargs", [{}, {"other": None}])
    def test_df_where_with_category(self, kwargs):
        # GH#16979
        data = np.arange(2 * 3, dtype=np.int64).reshape(2, 3)
        df = pd.DataFrame(data, columns=list("ABC"))
        mask = np.array([[True, False, False], [False, False, True]])

        # change type to category
        df.A = df.A.astype("category")
        df.B = df.B.astype("category")
        df.C = df.C.astype("category")

        result = df.where(mask, **kwargs)
        A = pd.Categorical([0, np.nan], categories=[0, 3])
        B = pd.Categorical([np.nan, np.nan], categories=[1, 4])
        C = pd.Categorical([np.nan, 5], categories=[2, 5])
        expected = pd.DataFrame({"A": A, "B": B, "C": C})

        tm.assert_frame_equal(result, expected)

        # Check Series.where while we're here
        result = df.A.where(mask[:, 0], **kwargs)
        expected = pd.Series(A, name="A")

        tm.assert_series_equal(result, expected)

    def test_where_categorical_filtering(self):
        # GH#22609 Verify filtering operations on DataFrames with categorical Series
        df = pd.DataFrame(data=[[0, 0], [1, 1]], columns=["a", "b"])
        df["b"] = df["b"].astype("category")

        result = df.where(df["a"] > 0)
        # Explicitly cast to 'float' to avoid implicit cast when setting np.nan
        expected = df.copy().astype({"a": "float"})
        expected.loc[0, :] = np.nan

        tm.assert_equal(result, expected)

    def test_where_ea_other(self):
        # GH#38729/GH#38742, GH#62038
        df = pd.DataFrame({"A": [1, 2, 3], "B": [4, 5, 6]})
        arr = pd.array([7, pd.NA, 9])
        ser = pd.Series(arr)
        mask = np.ones(df.shape, dtype=bool)
        mask[1, :] = False

        with tm.assert_produces_warning(Pandas4Warning, match="incompatible with"):
            result1 = df.where(mask, ser, axis=0)
        expected1 = pd.DataFrame(
            {"A": [1, pd.NA, 3], "B": [4, pd.NA, 6]}, dtype="Int64"
        )
        tm.assert_frame_equal(result1, expected1)

        ser2 = pd.Series(arr[:2], index=["A", "B"])
        expected2 = pd.DataFrame({"A": [1, 7, 3], "B": [4, pd.NA, 6]})
        expected2["B"] = expected2["B"].astype("Int64")
        with tm.assert_produces_warning(Pandas4Warning, match="incompatible with"):
            result2 = df.where(mask, ser2, axis=1)
        tm.assert_frame_equal(result2, expected2)

        result3 = df.copy()
        with tm.assert_produces_warning(Pandas4Warning, match="incompatible with"):
            result3.mask(mask, ser, axis=0, inplace=True)
        expected3 = pd.DataFrame(
            {
                "A": pd.array([7, 2, 9], dtype="Int64"),
                "B": pd.array([7, 5, 9], dtype="Int64"),
            }
        )
        tm.assert_frame_equal(result3, expected3)
        result4 = df.copy()
        with tm.assert_produces_warning(Pandas4Warning, match="incompatible with"):
            result4.mask(mask, ser2, axis=1, inplace=True)
        expected4 = pd.DataFrame(
            {"A": [7, 2, 7], "B": pd.array([pd.NA, 5, pd.NA], dtype="Int64")}
        )
        tm.assert_frame_equal(result4, expected4)

    def test_where_interval_noop(self):
        # GH#44181
        df = pd.DataFrame([pd.Interval(0, 0)])
        res = df.where(df.notna())
        tm.assert_frame_equal(res, df)

        ser = df[0]
        res = ser.where(ser.notna())
        tm.assert_series_equal(res, ser)

    def test_where_interval_fullop_downcast(self, frame_or_series):
        # GH#45768
        obj = frame_or_series([pd.Interval(0, 0)] * 2)
        other = frame_or_series([1.0, 2.0], dtype=object)
        with tm.assert_produces_warning(Pandas4Warning, match="incompatible with"):
            res = obj.where(~obj.notna(), other)
        tm.assert_equal(res, other)

        with pytest.raises(TypeError, match="Invalid value"):
            obj.mask(obj.notna(), other, inplace=True)

    @pytest.mark.parametrize(
        "dtype",
        [
            "timedelta64[ns]",
            "datetime64[ns]",
            "datetime64[ns, Asia/Tokyo]",
        ],
    )
    def test_where_datetimelike_noop(self, dtype):
        # GH#45135, analogue to GH#44181 for Period don't raise on no-op
        # For td64/dt64/dt64tz we already don't raise, but also are
        #  checking that we don't unnecessarily upcast to object.
        ser = pd.Series(np.arange(3) * 10**9, dtype=np.int64).astype(dtype)
        df = ser.to_frame()
        mask = np.array([False, False, False])

        res = ser.where(~mask, "foo")
        tm.assert_series_equal(res, ser)

        mask2 = mask.reshape(-1, 1)
        res2 = df.where(~mask2, "foo")
        tm.assert_frame_equal(res2, df)

        res3 = ser.mask(mask, "foo")
        tm.assert_series_equal(res3, ser)

        res4 = df.mask(mask2, "foo")
        tm.assert_frame_equal(res4, df)

        # unlike where, Block.putmask does not downcast
        with pytest.raises(TypeError, match="Invalid value"):
            df.mask(~mask2, 4, inplace=True)


def test_where_int_downcasting_deprecated():
    # GH#44597
    arr = np.arange(6).astype(np.int16).reshape(3, 2)
    df = pd.DataFrame(arr)

    mask = np.zeros(arr.shape, dtype=bool)
    mask[:, 0] = True

    with tm.assert_produces_warning(Pandas4Warning, match="incompatible with"):
        res = df.where(mask, 2**17)

    expected = pd.DataFrame({0: arr[:, 0], 1: np.array([2**17] * 3, dtype=np.int32)})
    tm.assert_frame_equal(res, expected)


def test_where_copies_with_noop(frame_or_series):
    # GH-39595
    result = frame_or_series([1, 2, 3, 4])
    expected = result.copy()
    col = result[0] if frame_or_series is pd.DataFrame else result

    where_res = result.where(col < 5)
    where_res *= 2

    tm.assert_equal(result, expected)

    where_res = result.where(col > 5, [1, 2, 3, 4])
    where_res *= 2

    tm.assert_equal(result, expected)


def test_where_string_dtype(frame_or_series):
    # GH40824
    obj = frame_or_series(
        ["a", "b", "c", "d"], index=["id1", "id2", "id3", "id4"], dtype=pd.StringDtype()
    )
    filtered_obj = frame_or_series(
        ["b", "c"], index=["id2", "id3"], dtype=pd.StringDtype()
    )
    filter_ser = pd.Series([False, True, True, False])

    result = obj.where(filter_ser, filtered_obj)
    expected = frame_or_series(
        [pd.NA, "b", "c", pd.NA],
        index=["id1", "id2", "id3", "id4"],
        dtype=pd.StringDtype(),
    )
    tm.assert_equal(result, expected)

    result = obj.mask(~filter_ser, filtered_obj)
    tm.assert_equal(result, expected)

    obj.mask(~filter_ser, filtered_obj, inplace=True)
    tm.assert_equal(result, expected)


def test_where_tuple_other_numeric_ea(any_numeric_ea_and_arrow_dtype):
    # GH#63842 for numeric dtypes a tuple is lined up against the mask, as for
    #  numpy dtypes
    dtype = any_numeric_ea_and_arrow_dtype
    ser = pd.Series(pd.array([1, 2, 3, 4], dtype=dtype))
    cond = pd.Series([True, False, True, False])
    expected = pd.Series(pd.array([1, 8, 3, 6], dtype=dtype))

    result = ser.where(cond, (9, 8, 7, 6))
    tm.assert_series_equal(result, expected)

    ser.mask(~cond, (9, 8, 7, 6), inplace=True)
    tm.assert_series_equal(ser, expected)


@pytest.mark.parametrize(
    "dtype",
    ["bool", "boolean", pytest.param("bool[pyarrow]", marks=td.skip_if_no("pyarrow"))],
)
def test_where_tuple_other_bool(dtype):
    # GH#63842
    ser = pd.Series([True, True, True, True], dtype=dtype)
    cond = pd.Series([True, False, True, False])
    expected = pd.Series([True, False, True, False], dtype=dtype)

    result = ser.where(cond, (False, False, False, False))
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("other", [("x", "y", "z"), {"zz": 1}])
def test_where_listlike_scalar_other(any_string_dtype, other):
    # GH#37681, GH#63842 a tuple is a valid scalar and a dict is keyed, not
    #  positional, so -- as for object dtype -- either is filled in whole
    ser = pd.Series(["a", "b", "c"], dtype=any_string_dtype)
    warn = None if any_string_dtype == object else Pandas4Warning
    with tm.assert_produces_warning(warn, match="incompatible with"):
        result = ser.where(pd.Series([True, False, True]), other)
    expected = pd.Series(["a", other, "c"], dtype=object)
    tm.assert_series_equal(result, expected)


def test_where_set_other_numeric_ea_raises(any_numeric_ea_and_arrow_dtype):
    # GH#63842 a set has no element order, so it is not lined up against the
    #  mask in hash order
    ser = pd.Series(pd.array([1, 2, 3], dtype=any_numeric_ea_and_arrow_dtype))
    with pytest.raises(TypeError):
        ser.where(pd.Series([True, False, True]), {7, 8, 9})


def test_index_where_listlike_other_keeps_ea_dtype(any_numeric_ea_and_arrow_dtype):
    # GH#63842 Index.where and Index.putmask reach the same code path
    dtype = any_numeric_ea_and_arrow_dtype
    idx = pd.Index(pd.array([1, 2, 3, 4], dtype=dtype))
    cond = np.array([True, False, True, False])

    result = idx.where(cond, [9, 8, 7, 6])
    tm.assert_index_equal(result, pd.Index(pd.array([1, 8, 3, 6], dtype=dtype)))

    result = idx.putmask(~cond, [9, 8, 7, 6])
    tm.assert_index_equal(result, pd.Index(pd.array([1, 8, 3, 6], dtype=dtype)))


@pytest.mark.parametrize(
    "dtype", ["datetime64[ns]", "datetime64[ns, UTC]", "period[D]", "timedelta64[ns]"]
)
@pytest.mark.parametrize("ncols", [1, 2, 4])
def test_where_listlike_other_datetimelike(dtype, ncols):
    # GH#70533 a list other was not lined up with the rows; ncols=4 is square
    if dtype == "timedelta64[ns]":
        values = pd.array(pd.timedelta_range("1 day", periods=4), dtype=dtype)
    else:
        values = pd.array(pd.date_range("2016-01-01", periods=4), dtype=dtype)
    other = list(values[[3, 2, 1, 0]])
    df = pd.DataFrame(dict.fromkeys(range(ncols), values))
    cond = pd.DataFrame(
        {col: [(row + col) % 2 == 0 for row in range(4)] for col in range(ncols)}
    )
    expected = pd.DataFrame(
        {
            col: [values[row] if cond[col][row] else other[row] for row in range(4)]
            for col in range(ncols)
        }
    ).astype(dtype)

    result = df.where(cond, other)
    tm.assert_frame_equal(result, expected)

    df[~cond] = other
    tm.assert_frame_equal(df, expected)


@pytest.mark.parametrize("dtype", ["datetime64[ns]", "timedelta64[ns]"])
def test_where_listlike_other_datetimelike_one_per_column(dtype):
    # GH#70533 a list with one value per column broadcasts like it does for int64
    if dtype == "timedelta64[ns]":
        values = pd.array(pd.timedelta_range("1 day", periods=3), dtype=dtype)
    else:
        values = pd.array(pd.date_range("2016-01-01", periods=3), dtype=dtype)
    df = pd.DataFrame({"a": values, "b": values})
    cond = pd.DataFrame({"a": [True, False, False], "b": [True, False, False]})

    result = df.where(cond, [values[1], values[2]])
    expected = pd.DataFrame({"a": values[[0, 1, 1]], "b": values[[0, 2, 2]]})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "values, other",
    [
        (pd.date_range("2016-01-01", periods=3), ["2020-01-01", "2020-01-02"]),
        (pd.period_range("2016-01-01", periods=3, freq="D"), ["2020-01-01"] * 2),
        (pd.timedelta_range("1 day", periods=3), ["2D", "3D"]),
    ],
)
@pytest.mark.parametrize("inplace", [True, False])
def test_mask_listlike_other_datetimelike_strings(values, other, inplace):
    # GH#70533 strings in a list other are parsed to the column's dtype
    df = pd.DataFrame({"a": values})
    cond = pd.DataFrame({"a": [False, True, True]})
    expected = pd.DataFrame(
        {"a": values[:1].append(pd.Index(other, dtype=values.dtype))}
    )
    other = ["NaT", *other]

    result = df.mask(cond, other, inplace=inplace)
    if inplace:
        result = df
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "values, other",
    [
        (pd.date_range("2016-01-01", periods=3), "2020-01-01"),
        (pd.period_range("2016-01-01", periods=3, freq="D"), "2020-01-01"),
        (pd.timedelta_range("1 day", periods=3), "2D"),
    ],
)
def test_where_2d_ndarray_other_datetimelike_strings(values, other):
    # GH#70533 strings in a 2D ndarray other are parsed rather than upcasting
    df = pd.DataFrame({"a": values, "b": values})
    cond = pd.DataFrame({"a": [True, False, False], "b": [True, False, True]})
    expected = df.where(cond, pd.Index([other], dtype=values.dtype)[0])

    result = df.where(cond, np.array([[other] * 2] * 3, dtype=object))
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "values",
    [
        pd.date_range("2016-01-01", periods=4),
        pd.period_range("2016-01-01", periods=4),
        pd.Categorical(list("abab")),
    ],
)
def test_putmask_one_value_per_selected_position(values):
    # GH#63842 a list with one value per True entry is left to _putmask
    new = list(values[[3, 2]])
    cond = [True, True, False, False]
    expected = pd.Series(values[[3, 2, 2, 3]])

    ser = pd.Series(values)
    ser.mask(pd.Series(cond), new, inplace=True)
    tm.assert_series_equal(ser, expected)

    df = pd.DataFrame({"a": values})
    df[pd.DataFrame({"a": cond})] = new
    tm.assert_frame_equal(df, expected.to_frame("a"))


def test_where_listlike_other_not_coerced_to_dtype(any_string_dtype):
    # GH#63842 the list is not run through _from_sequence, which would turn 9
    #  into "9" rather than upcasting
    ser = pd.Series(pd.array(["a", "b", "c", "d"], dtype=any_string_dtype))
    with tm.assert_produces_warning(Pandas4Warning, match="incompatible with"):
        result = ser.where(pd.Series([True, False, True, False]), [9, 8, 7, 6])
    tm.assert_series_equal(result, pd.Series(["a", 8, "c", 6], dtype=object))


def test_where_listlike_other_unknown_category_raises():
    # GH#63842 _from_sequence would turn the unknown category into NaN
    cat = pd.Series(pd.Categorical(["a", "b", "a", "b"]))
    with pytest.raises(TypeError, match="Cannot setitem on a Categorical"):
        cat.where(pd.Series([True, False, True, False]), ["z", "z", "z", "z"])


def test_where_bool_comparison():
    # GH 10336
    df_mask = pd.DataFrame(
        {"AAA": [True] * 4, "BBB": [False] * 4, "CCC": [True, False, True, False]}
    )
    with tm.assert_produces_warning(Pandas4Warning, match="incompatible with"):
        result = df_mask.where(df_mask == False)  # noqa: E712
    expected = pd.DataFrame(
        {
            "AAA": np.array([np.nan] * 4, dtype=object),
            "BBB": [False] * 4,
            "CCC": [np.nan, False, np.nan, False],
        }
    )
    tm.assert_frame_equal(result, expected)


def test_where_none_nan_coerce():
    # GH 15613
    expected = pd.DataFrame(
        {
            "A": [pd.Timestamp("20130101"), pd.NaT, pd.Timestamp("20130103")],
            "B": [1, 2, np.nan],
        }
    )
    result = expected.where(expected.notnull(), None)
    tm.assert_frame_equal(result, expected)


def test_where_duplicate_axes_mixed_dtypes():
    # GH 25399, verify manually masking is not affected anymore by dtype of column for
    # duplicate axes.
    result = pd.DataFrame(data=[[0, np.nan]], columns=pd.Index(["A", "A"]))
    index, columns = result.axes
    mask = pd.DataFrame(data=[[True, True]], columns=columns, index=index)
    a = result.astype(object).where(mask)
    b = result.astype("f8").where(mask)
    c = result.T.where(mask.T).T
    d = result.where(mask)  # used to fail with "cannot reindex from a duplicate axis"
    tm.assert_frame_equal(a.astype("f8"), b.astype("f8"))
    tm.assert_frame_equal(b.astype("f8"), c.astype("f8"))
    tm.assert_frame_equal(c.astype("f8"), d.astype("f8"))


def test_where_columns_casting():
    # GH 42295

    df = pd.DataFrame({"a": [1.0, 2.0], "b": [3, np.nan]})
    expected = df.copy()
    result = df.where(pd.notnull(df), None)
    # make sure dtypes don't change
    tm.assert_frame_equal(expected, result)


@pytest.mark.parametrize("as_cat", [True, False])
def test_where_period_invalid_na(frame_or_series, as_cat, request):
    # GH#44697
    idx = pd.period_range("2016-01-01", periods=3, freq="D")
    if as_cat:
        idx = idx.astype("category")
    obj = frame_or_series(idx)

    # NA value that we should *not* cast to Period dtype
    tdnat = pd.NaT.to_numpy("m8[ns]")

    mask = np.array([True, True, False], ndmin=obj.ndim).T

    if as_cat:
        msg = (
            r"Cannot setitem on a Categorical with a new category \(NaT\), "
            "set the categories first"
        )
    else:
        msg = "Value should be a 'Period'"

    if as_cat:
        with pytest.raises(TypeError, match=msg):
            obj.where(mask, tdnat)

        with pytest.raises(TypeError, match=msg):
            obj.mask(mask, tdnat)

        with pytest.raises(TypeError, match=msg):
            obj.mask(mask, tdnat, inplace=True)

    else:
        # With PeriodDtype, ser[i] = tdnat coerces instead of raising,
        #  so for consistency, ser[mask] = tdnat must as well
        expected = obj.astype(object).where(mask, tdnat)
        with tm.assert_produces_warning(Pandas4Warning, match="incompatible with"):
            result = obj.where(mask, tdnat)
        tm.assert_equal(result, expected)

        expected = obj.astype(object).mask(mask, tdnat)
        with tm.assert_produces_warning(Pandas4Warning, match="incompatible with"):
            result = obj.mask(mask, tdnat)
        tm.assert_equal(result, expected)

        with pytest.raises(TypeError, match="Invalid value"):
            obj.mask(mask, tdnat, inplace=True)


def test_where_nullable_invalid_na(frame_or_series, any_numeric_ea_dtype):
    # GH#44697
    arr = pd.array([1, 2, 3], dtype=any_numeric_ea_dtype)
    obj = frame_or_series(arr)

    mask = np.array([True, True, False], ndmin=obj.ndim).T

    msg = r"Invalid value '.*' for dtype '(U?Int|Float)\d{1,2}'"

    for null in [*tm.NP_NAT_OBJECTS, pd.NaT]:
        # NaT is an NA value that we should *not* cast to pd.NA dtype
        with pytest.raises(TypeError, match=msg):
            obj.where(mask, null)

        with pytest.raises(TypeError, match=msg):
            obj.mask(mask, null)


@pytest.mark.parametrize(
    "data",
    [
        [1, 2, None],
        [1.5, None, 3.0],
        [None, None, None],
        ["a", None, "c"],
        [],
        [{"a": 1}, None, {"b": 2}],
        [[1, 2], None, [3]],
    ],
)
def test_where_inplace_casting(data):
    # GH 22051
    df = pd.DataFrame({"a": data})
    mask = pd.notnull(df)
    df_copy = df.where(mask, None).copy()
    df.where(mask, None, inplace=True)
    tm.assert_equal(df, df_copy)


def test_where_downcast_to_td64():
    ser = pd.Series([1, 2, 3])

    mask = np.array([False, False, False])

    td = pd.Timedelta(days=1)
    expected = pd.Series([td, td, td], dtype="m8[ns]")

    with tm.assert_produces_warning(Pandas4Warning, match="incompatible with"):
        res2 = ser.where(mask, td)
    expected2 = expected.astype(object)
    tm.assert_series_equal(res2, expected2)


def _check_where_equivalences(df, mask, other, expected):
    # similar to tests.series.indexing.test_setitem.SetitemCastingEquivalences
    #  but with DataFrame in mind and less fleshed-out
    warn = None if mask.all() else Pandas4Warning
    msg = "incompatible with dtype"
    with tm.assert_produces_warning(warn, match=msg):
        res = df.where(mask, other)
    tm.assert_frame_equal(res, expected)

    with tm.assert_produces_warning(warn, match=msg):
        res = df.mask(~mask, other)
    tm.assert_frame_equal(res, expected)

    # Note: frame.mask(~mask, other, inplace=True) takes some more work bc
    #  Block.putmask does *not* downcast.  The change to 'expected' here
    #  is specific to the cases in test_where_dt64_2d.
    df = df.copy()
    df.mask(~mask, other, inplace=True)
    if not mask.all():
        # with mask.all(), Block.putmask is a no-op, so does not downcast
        expected = expected.copy()
        expected["A"] = expected["A"].astype(object)
    tm.assert_frame_equal(df, expected)


def test_where_dt64_2d():
    dti = pd.date_range("2016-01-01", periods=6)
    dta = dti._data.reshape(3, 2)
    other = dta - dta[0, 0]

    df = pd.DataFrame(dta, columns=["A", "B"])

    mask = np.asarray(df.isna()).copy()
    mask[:, 1] = True

    # setting part of one column, none of the other
    mask[1, 0] = True
    expected = pd.DataFrame(
        {
            "A": np.array([other[0, 0], dta[1, 0], other[2, 0]], dtype=object),
            "B": dta[:, 1],
        }
    )
    with pytest.raises(TypeError, match="Invalid value"):
        _check_where_equivalences(df, mask, other, expected)

    # setting nothing in either column
    mask[:] = True
    expected = df
    _check_where_equivalences(df, mask, other, expected)


def test_where_producing_ea_cond_for_np_dtype():
    # GH#44014
    df = pd.DataFrame({"a": pd.Series([1, pd.NA, 2], dtype="Int64"), "b": [1, 2, 3]})
    result = df.where(lambda x: x.apply(lambda y: y > 1, axis=1))
    expected = pd.DataFrame(
        {"a": pd.Series([pd.NA, pd.NA, 2], dtype="Int64"), "b": [np.nan, 2, 3]}
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "replacement", [0.001, True, "snake", None, datetime(2022, 5, 4)]
)
def test_where_int_overflow(replacement):
    # GH 31687
    df = pd.DataFrame([[1.0, 2e25, "nine"], [np.nan, 0.1, None]])
    warn = None if replacement is None else Pandas4Warning
    with tm.assert_produces_warning(warn, match="incompatible with"):
        result = df.where(pd.notnull(df), replacement)
    expected = pd.DataFrame([[1.0, 2e25, "nine"], [replacement, 0.1, replacement]])

    tm.assert_frame_equal(result, expected)


def test_where_inplace_no_other():
    # GH#51685
    df = pd.DataFrame({"a": [1.0, 2.0], "b": ["x", "y"]})
    cond = pd.DataFrame({"a": [True, False], "b": [False, True]})
    result = df.where(cond, inplace=True)
    assert result is df
    expected = pd.DataFrame({"a": [1, np.nan], "b": [np.nan, "y"]})
    tm.assert_frame_equal(df, expected)


def test_where_other_nullable_dtype():
    # GH#49052 DataFrame.where should return nullable dtype when
    # other is a Series with nullable dtype, matching Series.where behavior
    df = pd.DataFrame([1, 2, 3], dtype="int64")
    other = pd.Series([pd.NA, pd.NA, pd.NA], dtype="Int64")
    with tm.assert_produces_warning(Pandas4Warning, match="incompatible with"):
        result = df.where(df > 1, other, axis=0)
    expected = pd.DataFrame({0: pd.Series([pd.NA, 2, 3], dtype="Int64")})
    tm.assert_frame_equal(result, expected)


def test_where_inplace_string_array_consistency():
    # GH#46512
    df = pd.DataFrame({"A": ["1", "", "3"]}, dtype="string")
    df_inplace = df.copy()

    result = df.where(df != "", np.nan)
    df_inplace.where(df_inplace != "", np.nan, inplace=True)

    tm.assert_frame_equal(result, df_inplace)


def test_where_series_cond_with_axis1():
    # GH#58190
    df = pd.DataFrame(
        [[0.0, 0.5, 0.0], [0.1, 0.0, 0.2], [0.2, 0.0, 0.0]],
    )
    cond = pd.Series([True, True, False])
    result = df.where(cond, axis=1)
    expected = pd.DataFrame(
        [[0.0, 0.5, np.nan], [0.1, 0.0, np.nan], [0.2, 0.0, np.nan]],
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("method", ["where", "mask"])
@pytest.mark.parametrize("dtype", ["M8[ns]", "m8[ns]", "M8[ns, UTC]"])
def test_where_mask_inplace_2d_ea_other(method, dtype):
    # GH#64620 inplace where/mask on a multi-column 2D extension block must
    #  transpose `new` to storage layout (like setitem), otherwise masked cells
    #  get filled from the wrong column. The bug needs a single block spanning
    #  >1 column. Building from a 2D ExtensionArray covers tz-aware datetime
    #  (which never consolidates) alongside tz-naive datetime64 / timedelta64.
    base = "m8[ns]" if dtype == "m8[ns]" else "M8[ns]"

    def to_frame(start):
        arr = pd.array(np.arange(start, start + 6).astype(base), dtype=dtype)
        return pd.DataFrame(arr.reshape(3, 2))

    df = to_frame(0)
    other = to_frame(100)
    cond = pd.DataFrame([[True, False], [False, True], [True, False]])

    # the values must share a single multi-column 2D block to hit the bug
    assert len(df._mgr.blocks) == 1
    assert df._mgr.blocks[0].values.ndim == 2
    assert df._mgr.blocks[0].values.shape[0] == 2

    expected = getattr(df, method)(cond, other)

    result = df.copy()
    getattr(result, method)(cond, other, inplace=True)

    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "cond_dtype",
    ["boolean", pytest.param("bool[pyarrow]", marks=td.skip_if_no("pyarrow"))],
)
@pytest.mark.parametrize("inplace", [True, False])
@pytest.mark.parametrize("method", ["where", "mask"])
def test_where_mask_nullable_bool_cond_na_frame(method, inplace, cond_dtype):
    # GH#35429 mixing nullable and numpy bool columns in cond
    df = pd.DataFrame({"a": [1, 2, 3], "b": [4, 5, 6]})
    cond = pd.DataFrame(
        {
            "a": pd.array([True, False, pd.NA], dtype=cond_dtype),
            "b": [True, False, False],
        }
    )
    if method == "where":
        expected = pd.DataFrame({"a": [1, -9, -9], "b": [4, -9, -9]})
    else:
        expected = pd.DataFrame({"a": [-9, 2, 3], "b": [-9, 5, 6]})

    result = getattr(df, method)(cond, -9, inplace=inplace)
    if inplace:
        result = df
    tm.assert_frame_equal(result, expected)


def _where_test_array(values, dtype):
    if dtype == "string[pyarrow]":
        values = [None if v is None else str(v) for v in values]
    elif dtype == "boolean":
        values = [None if v is None else v > 5 for v in values]
    elif dtype == "category":
        dtype = pd.CategoricalDtype([1, 2, 3, 10, 30])
    elif dtype == "interval":
        values = [None if v is None else pd.Interval(v, v + 1) for v in values]
        dtype = None
    return pd.array(values, dtype=dtype)


@pytest.mark.parametrize("inplace", [False, True])
@pytest.mark.parametrize("method", ["where", "mask"])
@pytest.mark.parametrize(
    "dtype",
    [
        pytest.param("string[pyarrow]", marks=td.skip_if_no("pyarrow")),
        pytest.param("int64[pyarrow]", marks=td.skip_if_no("pyarrow")),
        "Int64",
        "boolean",
        "category",
        "interval",
    ],
)
def test_where_mask_frame_other_same_ea_dtype_matches_series(method, inplace, dtype):
    # result matches Series.where/mask column by column
    df = pd.DataFrame(
        {
            "a": _where_test_array([1, 2, None, 3], dtype),
            "b": np.arange(4),
            "c": _where_test_array([3, None, 2, 1], dtype),
        }
    )
    other = pd.DataFrame(
        {
            "a": _where_test_array([10, None, 30, 10], dtype),
            "b": np.arange(4) * 10,
            "c": _where_test_array([None, 30, 10, 30], dtype),
        }
    )
    cond = pd.DataFrame(
        {
            "a": pd.array([True, False, True, None], dtype="boolean"),
            "b": [True, False, True, False],
            "c": [False, True, False, True],
        }
    )

    expected = pd.DataFrame(
        {col: getattr(df[col], method)(cond[col], other[col]) for col in df.columns}
    )
    result = df.copy()
    res = getattr(result, method)(cond, other, inplace=inplace)
    if not inplace:
        result = res
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "other_categories", [["z", "y", "x"], ["x", "y"]], ids=["reordered", "subset"]
)
@pytest.mark.parametrize("op", ["where", "mask", "where_inplace", "setitem"])
def test_where_mask_frame_other_categorical_other_categories(op, other_categories):
    # other's values are all categories of self
    dtype = pd.CategoricalDtype(["x", "y", "z"])
    df = pd.DataFrame({"a": pd.Categorical(["x", "y", "x"], dtype=dtype)})
    other = pd.DataFrame(
        {"a": pd.Categorical(["y", "x", "y"], categories=other_categories)}
    )
    cond = pd.DataFrame({"a": [True, False, True]})

    if op == "where":
        result = df.where(cond, other)
    elif op == "mask":
        result = df.mask(~cond, other)
    elif op == "where_inplace":
        result = df.copy()
        result.where(cond, other, inplace=True)
    else:
        result = df.copy()
        result[~cond] = other

    expected = pd.DataFrame({"a": pd.Categorical(["x", "x", "x"], dtype=dtype)})
    tm.assert_frame_equal(result, expected)


def test_fillna_frame_other_categorical_other_categories():
    dtype = pd.CategoricalDtype(["x", "y", "z"])
    df = pd.DataFrame({"a": pd.Categorical(["x", None, "x"], dtype=dtype)})
    other = pd.DataFrame({"a": pd.Categorical(["y", "x", "y"], categories=["x", "y"])})

    result = df.fillna(other)

    expected = pd.DataFrame({"a": pd.Categorical(["x", "x", "x"], dtype=dtype)})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("cond_dtype", ["bool", "boolean"])
@pytest.mark.parametrize("inplace", [True, False])
@pytest.mark.parametrize(
    "method, expected", [("where", [0, 99, 99, 99]), ("mask", [99, 1, 99, 99])]
)
def test_where_mask_misaligned_cond_independent_of_inplace(
    frame_or_series, method, expected, inplace, cond_dtype
):
    # GH#57083 labels missing from cond get other, regardless of inplace
    obj = frame_or_series(range(4))
    expected = frame_or_series(expected)
    cond = frame_or_series([True, False], dtype=cond_dtype)

    result = getattr(obj, method)(cond, 99, inplace=inplace)
    if inplace:
        result = obj
    tm.assert_equal(result, expected)


@pytest.mark.parametrize("inplace", [True, False])
def test_where_object_cond_with_na_independent_of_inplace(inplace):
    # GH#57083 NA in an object-dtype cond is treated as False
    df = pd.DataFrame({"a": [1, -2, 3], "b": [-4, 5, -6]})
    cond = pd.DataFrame(
        {"a": [True, None, False], "b": [True, True, None]}, dtype=object
    )
    expected = pd.DataFrame({"a": [1, 99, 99], "b": [-4, 5, 99]})

    result = df.where(cond, 99, inplace=inplace)
    if inplace:
        result = df
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("method", ["where", "mask"])
def test_where_mask_upcast_deprecated(method):
    # GH#72504
    df = pd.DataFrame({"a": [1, 2, 3], "b": [1.0, 2.0, 3.0], "c": [4, 5, 6]})
    cond = np.array([[False, False, True], [True, True, True], [True, True, True]])
    if method == "mask":
        cond = ~cond

    # only the column that is upcast is named in the message
    msg = "incompatible with dtype 'int64'.* to dtype 'float64'"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = getattr(df, method)(cond, 1.5)
    expected = pd.DataFrame({"a": [1.5, 2, 3], "b": [1.5, 2.0, 3.0], "c": [4, 5, 6]})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "other", [np.nan, pd.DataFrame({"a": [np.nan, 5.0], "b": [6.0, 7.0]})]
)
def test_where_nan_into_integer_no_warning(other):
    # GH#72504 integer dtypes are still cast to float to hold NaN
    df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
    cond = np.array([[False, True], [True, True]])
    with tm.assert_produces_warning(None):
        result = df.where(cond, other)
    expected = pd.DataFrame({"a": [np.nan, 2.0], "b": [3, 4]})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "func, expected",
    [
        (
            lambda df: df[pd.DataFrame({"a": [True, False]})],
            pd.DataFrame({"a": [True, np.nan]}, dtype=object),
        ),
        (
            lambda df: df.compare(pd.DataFrame({"a": [True, True]}), keep_shape=True),
            pd.DataFrame(
                [[np.nan, np.nan], [False, True]],
                columns=pd.MultiIndex.from_tuples([("a", "self"), ("a", "other")]),
                dtype=object,
            ),
        ),
        (
            lambda df: df.groupby([0, 1]).filter(lambda x: x["a"].all(), dropna=False),
            pd.DataFrame({"a": [True, np.nan]}, dtype=object),
        ),
        (
            lambda df: df.astype("int64").clip(lower=0.5),
            pd.DataFrame({"a": [1.0, 0.5]}),
        ),
        (
            lambda df: df.astype("int64").clip(lower=pd.Series([0.5, 0.5]), axis=0),
            pd.DataFrame({"a": [1.0, 0.5]}),
        ),
    ],
    ids=["getitem", "compare", "groupby_filter", "clip_scalar", "clip_series"],
)
def test_where_internal_callers_no_upcast_warning(func, expected):
    # GH#72504 only calling where/mask directly is deprecated
    df = pd.DataFrame({"a": [True, False]})
    with tm.assert_produces_warning(None):
        result = func(df)
    tm.assert_frame_equal(result, expected)
