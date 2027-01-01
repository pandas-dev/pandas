import numpy as np
import pytest

from pandas.errors.messages import REDUCTION_MESSAGE
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm


class TestDataFrameCov:
    def test_cov(self, float_frame):
        # min_periods no NAs (corner case)
        expected = float_frame.cov()
        result = float_frame.cov(min_periods=len(float_frame))

        tm.assert_frame_equal(expected, result)

        result = float_frame.cov(min_periods=len(float_frame) + 1)
        assert pd.isna(result.values).all()

        # with NAs
        frame = float_frame.copy()
        frame.iloc[:5, frame.columns.get_loc("A")] = np.nan
        frame.iloc[5:10, frame.columns.get_loc("B")] = np.nan
        result = frame.cov(min_periods=len(frame) - 8)
        expected = frame.cov()
        expected.loc["A", "B"] = np.nan
        expected.loc["B", "A"] = np.nan
        tm.assert_frame_equal(result, expected)

        # regular
        result = frame.cov()
        expected = frame["A"].cov(frame["C"])
        tm.assert_almost_equal(result["A"]["C"], expected)

        # Single column frame
        df = pd.DataFrame(np.linspace(0.0, 1.0, 10))
        result = df.cov()
        expected = pd.DataFrame(
            np.cov(df.values.T).reshape((1, 1)), index=df.columns, columns=df.columns
        )
        tm.assert_frame_equal(result, expected)
        df.loc[0] = np.nan
        result = df.cov()
        expected = pd.DataFrame(
            np.cov(df.values[1:].T).reshape((1, 1)),
            index=df.columns,
            columns=df.columns,
        )
        tm.assert_frame_equal(result, expected)

    def test_cov_non_numeric(self, float_string_frame):
        with pytest.raises(ValueError, match="could not convert string to float"):
            float_string_frame.cov()
        result = float_string_frame.cov(numeric_only=True)
        expected = float_string_frame.loc[:, ["A", "B", "C", "D"]].cov()
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("test_ddof", [None, 0, 1, 2, 3])
    def test_cov_ddof(self, test_ddof):
        # GH#34611
        np_array1 = np.random.default_rng(2).random(10)
        np_array2 = np.random.default_rng(2).random(10)
        df = pd.DataFrame({0: np_array1, 1: np_array2})
        result = df.cov(ddof=test_ddof)
        expected_np = np.cov(np_array1, np_array2, ddof=test_ddof)
        expected = pd.DataFrame(expected_np)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "other_column", [pd.array([1, 2, 3]), np.array([1.0, 2.0, 3.0])]
    )
    def test_cov_nullable_integer(self, other_column):
        # https://github.com/pandas-dev/pandas/issues/33803
        data = pd.DataFrame({"a": pd.array([1, 2, None]), "b": other_column})
        result = data.cov()
        arr = np.array([[0.5, 0.5], [0.5, 1.0]])
        expected = pd.DataFrame(arr, columns=["a", "b"], index=["a", "b"])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("numeric_only", [True, False])
    def test_cov_numeric_only(self, numeric_only):
        # when dtypes of pandas series are different
        # then ndarray will have dtype=object,
        # so it need to be properly handled
        df = pd.DataFrame({"a": [1, 0], "c": ["x", "y"]})
        expected = pd.DataFrame(0.5, index=["a"], columns=["a"])
        if numeric_only:
            result = df.cov(numeric_only=numeric_only)
            tm.assert_frame_equal(result, expected)
        else:
            with pytest.raises(ValueError, match="could not convert string to float"):
                df.cov(numeric_only=numeric_only)


class TestDataFrameCorr:
    # DataFrame.corr(), as opposed to DataFrame.corrwith

    @pytest.mark.parametrize("method", ["pearson", "kendall", "spearman"])
    def test_corr_scipy_method(self, float_frame, method):
        pytest.importorskip("scipy")
        float_frame.loc[float_frame.index[:5], "A"] = np.nan
        float_frame.loc[float_frame.index[5:10], "B"] = np.nan
        float_frame.loc[float_frame.index[:10], "A"] = float_frame["A"][10:20].copy()

        correls = float_frame.corr(method=method)
        expected = float_frame["A"].corr(float_frame["C"], method=method)
        tm.assert_almost_equal(correls["A"]["C"], expected)

    # ---------------------------------------------------------------------

    def test_corr_non_numeric(self, float_string_frame):
        with pytest.raises(ValueError, match="could not convert string to float"):
            float_string_frame.corr()
        result = float_string_frame.corr(numeric_only=True)
        expected = float_string_frame.loc[:, ["A", "B", "C", "D"]].corr()
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("meth", ["pearson", "kendall", "spearman"])
    def test_corr_nooverlap(self, meth):
        # nothing in common
        pytest.importorskip("scipy")
        df = pd.DataFrame(
            {
                "A": [1, 1.5, 1, np.nan, np.nan, np.nan],
                "B": [np.nan, np.nan, np.nan, 1, 1.5, 1],
                "C": [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan],
            }
        )
        rs = df.corr(meth)
        assert pd.isna(rs.loc["A", "B"])
        assert pd.isna(rs.loc["B", "A"])
        assert rs.loc["A", "A"] == 1
        assert rs.loc["B", "B"] == 1
        assert pd.isna(rs.loc["C", "C"])

    @pytest.mark.parametrize("meth", ["pearson", "spearman"])
    def test_corr_constant(self, meth):
        # constant --> all NA
        df = pd.DataFrame(
            {
                "A": [1, 1, 1, np.nan, np.nan, np.nan],
                "B": [np.nan, np.nan, np.nan, 1, 1, 1],
            }
        )
        rs = df.corr(meth)
        assert pd.isna(rs.values).all()

    @pytest.mark.parametrize("meth", ["pearson", "kendall", "spearman"])
    def test_corr_int_and_boolean(self, meth):
        # when dtypes of pandas series are different
        # then ndarray will have dtype=object,
        # so it need to be properly handled
        pytest.importorskip("scipy")
        df = pd.DataFrame({"a": [True, False], "b": [1, 0]})

        expected = pd.DataFrame(np.ones((2, 2)), index=["a", "b"], columns=["a", "b"])
        result = df.corr(meth)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("method", ["cov", "corr"])
    def test_corr_cov_independent_index_column(self, method):
        # GH#14617
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal(4 * 10).reshape(10, 4),
            columns=list("abcd"),
        )
        result = getattr(df, method)()
        assert result.index is not result.columns
        assert result.index.equals(result.columns)

    def test_corr_invalid_method(self):
        # GH#22298
        df = pd.DataFrame(np.random.default_rng(2).normal(size=(10, 2)))
        msg = "method must be either 'pearson', 'spearman', 'kendall', or a callable, "
        with pytest.raises(ValueError, match=msg):
            df.corr(method="____")

    @pytest.mark.parametrize(
        "box", [pd.Series, pd.DataFrame, np.array, list, pd.Index, pd.array]
    )
    def test_corr_other_object_raises(self, box):
        # GH#11260
        df = pd.DataFrame(np.random.default_rng(2).normal(size=(10, 2)))
        other = box(np.random.default_rng(3).normal(size=10))
        msg = "method must be a string or a callable.*use DataFrame.corrwith"
        with pytest.raises(TypeError, match=msg):
            df.corr(other)

    def test_corr_callable_list_like_method(self):
        # GH#11260 a callable that is also list-like is still a valid method
        class CallableList(list):
            def __call__(self, a, b):
                return 0.5

        df = pd.DataFrame(np.random.default_rng(2).normal(size=(10, 2)))
        result = df.corr(CallableList())
        expected = pd.DataFrame([[1.0, 0.5], [0.5, 1.0]])
        tm.assert_frame_equal(result, expected)

    def test_corr_int(self):
        # dtypes other than float64 GH#1761
        df = pd.DataFrame({"a": [1, 2, 3, 4], "b": [1, 2, 3, 4]})

        df.cov()
        df.corr()

    @pytest.mark.parametrize(
        "nullable_column", [pd.array([1, 2, 3]), pd.array([1, 2, None])]
    )
    @pytest.mark.parametrize(
        "other_column",
        [pd.array([1, 2, 3]), np.array([1.0, 2.0, 3.0]), np.array([1.0, 2.0, np.nan])],
    )
    @pytest.mark.parametrize("method", ["pearson", "spearman", "kendall"])
    def test_corr_nullable_integer(self, nullable_column, other_column, method):
        # https://github.com/pandas-dev/pandas/issues/33803
        pytest.importorskip("scipy")
        data = pd.DataFrame({"a": nullable_column, "b": other_column})
        result = data.corr(method=method)
        expected = pd.DataFrame(np.ones((2, 2)), columns=["a", "b"], index=["a", "b"])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("length", [2, 20, 200, 2000])
    def test_corr_for_constant_columns(self, length):
        # GH: 37448
        df = pd.DataFrame(length * [[0.4, 0.1]], columns=["A", "B"])
        result = df.corr()
        expected = pd.DataFrame(
            {"A": [np.nan, np.nan], "B": [np.nan, np.nan]}, index=["A", "B"]
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("with_missing_column", [False, True])
    def test_calc_corr_small_numbers(self, with_missing_column):
        # GH: 37452
        df = pd.DataFrame(
            {"A": [1.0e-20, 2.0e-20, 3.0e-20], "B": [1.0e-20, 2.0e-20, 3.0e-20]}
        )
        if with_missing_column:
            # a NaN anywhere selects the pairwise kernel
            result = df.assign(C=np.nan).corr().loc[["A", "B"], ["A", "B"]]
        else:
            result = df.corr()
        expected = pd.DataFrame({"A": [1.0, 1.0], "B": [1.0, 1.0]}, index=["A", "B"])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "transform",
        [
            lambda values: values * 1e100,
            lambda values: values * 1e-100,
            lambda values: values * 1e160,
            lambda values: values * 1e-160,
            lambda values: values + 2.0**50,
            lambda values: 1 + values * np.spacing(1.0),
        ],
    )
    def test_corr_no_missing_values_shifted_or_scaled(self, transform):
        # GH#40956 correlation is invariant under these, up to rounding of the inputs
        left = np.array([1.0, 2.0, 3.0, 4.0, 6.0])
        right = np.array([2.0, 1.0, 4.0, 3.0, 7.0])
        df = pd.DataFrame({"left": transform(left), "right": transform(right)})
        with tm.assert_produces_warning(None):
            result = df.corr()

        val = 0.8806955667454326
        expected = pd.DataFrame(
            [[1.0, val], [val, 1.0]], index=["left", "right"], columns=["left", "right"]
        )
        tm.assert_frame_equal(result, expected, check_exact=False, rtol=1e-13)

    @pytest.mark.parametrize("scale", [1e200, 1e-200])
    def test_corr_no_missing_values_one_column_scaled(self, scale):
        # GH#40956
        left = np.array([1.0, 2.0, 3.0, 4.0, 6.0]) * scale
        right = np.array([2.0, 1.0, 4.0, 3.0, 7.0])
        result = pd.DataFrame({"left": left, "right": right}).corr()
        assert result.loc["left", "right"] == pytest.approx(0.8806955667454326)
        assert result.loc["left", "left"] == 1.0

    def test_corr_no_missing_values_sum_overflow(self):
        # GH#40956
        df = pd.DataFrame({"a": [1e308, 1e308, 1e308, 1.0], "b": [1.0, 2.0, 3.0, 5.0]})
        with tm.assert_produces_warning(None):
            result = df.corr()
        assert result.loc["a"].isna().all()
        assert result.loc["b", "b"] == 1.0

    def test_corr_no_missing_values_constant_column(self):
        # GH#40956 copy=False keeps C-order, where a long column's mean rounds worse
        rng = np.random.default_rng(2)
        size = 100_003
        arr = np.column_stack([np.full(size, 1 / 3), rng.random(size)])
        result = pd.DataFrame(arr, copy=False).corr().to_numpy()
        nan = np.nan
        tm.assert_numpy_array_equal(result, np.array([[nan, nan], [nan, 1.0]]))

    def test_corr_no_missing_values_within_bounds(self):
        # GH#40956 perfectly (anti-)correlated columns can round to just past +/-1
        rng = np.random.default_rng(2)
        factors = rng.uniform(-1, 1, 300)
        df = pd.DataFrame(np.outer(rng.random(10), factors))
        result = df.corr().to_numpy()
        expected = np.sign(np.outer(factors, factors))
        tm.assert_almost_equal(result, expected)
        assert np.abs(result).max() == 1.0
        tm.assert_numpy_array_equal(result, result.T)

    @pytest.mark.parametrize("method", ["pearson", "spearman"])
    def test_corr_no_missing_values_matches_missing_values_path(self, method):
        # GH#40956 a column with NaNs routes the same data through the pairwise kernel
        rng = np.random.default_rng(2)
        df = pd.DataFrame(rng.integers(0, 5, (20, 4)), columns=list("abcd"))
        cols = df.columns
        for min_periods in [1, len(df)]:
            result = df.corr(method=method, min_periods=min_periods)
            with_nans = df.assign(e=np.nan).corr(method=method, min_periods=min_periods)
            expected = with_nans.loc[cols, cols]
            tm.assert_frame_equal(result, expected, check_exact=False, rtol=1e-13)

    @pytest.mark.parametrize("method", ["pearson", "spearman"])
    def test_corr_inf_treated_as_missing(self, method):
        # GH#40956 DataFrame.cov does this only when a NaN is also present
        df = pd.DataFrame({"a": [1.0, 2, np.inf, 4, 6], "b": [2.0, 1, 7, 3, 4]})
        result = df.corr(method=method)
        expected = df.where(np.isfinite(df)).corr(method=method)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("nrows", [0, 1])
    @pytest.mark.parametrize("method", ["pearson", "spearman"])
    def test_corr_too_few_rows(self, method, nrows):
        # GH#40956
        df = pd.DataFrame(np.ones((nrows, 2)))
        result = df.corr(method=method, min_periods=0).to_numpy()
        tm.assert_numpy_array_equal(result, np.full((2, 2), np.nan))

    @pytest.mark.parametrize("method", ["pearson", "spearman", "kendall"])
    def test_corr_min_periods_greater_than_length(self, method):
        pytest.importorskip("scipy")
        df = pd.DataFrame({"A": [1, 2], "B": [1, 2]})
        result = df.corr(method=method, min_periods=3)
        expected = pd.DataFrame(
            {"A": [np.nan, np.nan], "B": [np.nan, np.nan]}, index=["A", "B"]
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("meth", ["pearson", "kendall", "spearman"])
    @pytest.mark.parametrize("numeric_only", [True, False])
    def test_corr_numeric_only(self, meth, numeric_only):
        # when dtypes of pandas series are different
        # then ndarray will have dtype=object,
        # so it need to be properly handled
        pytest.importorskip("scipy")
        df = pd.DataFrame({"a": [1, 0], "b": [1, 0], "c": ["x", "y"]})
        expected = pd.DataFrame(np.ones((2, 2)), index=["a", "b"], columns=["a", "b"])
        if numeric_only:
            result = df.corr(meth, numeric_only=numeric_only)
            tm.assert_frame_equal(result, expected)
        else:
            with pytest.raises(ValueError, match="could not convert string to float"):
                df.corr(meth, numeric_only=numeric_only)

    @pytest.mark.parametrize("method", ["kendall", "spearman"])
    @pytest.mark.parametrize("size", [20, 65, 129])
    def test_rank_corr_with_duplicates(self, method, size):
        # GH#43401
        st = pytest.importorskip("scipy.stats")
        rng = np.random.default_rng(2)

        data = {
            "A": rng.integers(0, 5, size),
            "B": rng.integers(0, 5, size),
        }
        df = pd.DataFrame(data)
        result = df.corr(method=method)

        comparison_method = st.kendalltau if method == "kendall" else st.spearmanr
        expected_val = comparison_method(df["A"], df["B"])[0]

        expected = pd.DataFrame(
            {"A": [1.0, expected_val], "B": [expected_val, 1.0]},
            index=["A", "B"],
            columns=["A", "B"],
        )

        tm.assert_frame_equal(result, expected)


class TestDataFrameCorrWith:
    @pytest.mark.parametrize(
        "dtype",
        [
            "float64",
            "Float64",
            pytest.param("float64[pyarrow]", marks=td.skip_if_no("pyarrow")),
        ],
    )
    def test_corrwith(self, datetime_frame, dtype):
        datetime_frame = datetime_frame.astype(dtype)

        a = datetime_frame
        noise = pd.Series(
            np.random.default_rng(2).standard_normal(len(a)), index=a.index
        )

        b = datetime_frame.add(noise, axis=0)

        # make sure order does not matter
        b = b.reindex(columns=b.columns[::-1], index=b.index[::-1][len(a) // 2 :])
        del b["B"]

        colcorr = a.corrwith(b, axis=0)
        tm.assert_almost_equal(colcorr["A"], a["A"].corr(b["A"]))

        rowcorr = a.corrwith(b, axis=1)
        tm.assert_series_equal(rowcorr, a.T.corrwith(b.T, axis=0))

        dropped = a.corrwith(b, axis=0, drop=True)
        tm.assert_almost_equal(dropped["A"], a["A"].corr(b["A"]))
        assert "B" not in dropped

        dropped = a.corrwith(b, axis=1, drop=True)
        assert a.index[-1] not in dropped.index

    def test_corrwith_non_timeseries_data(self):
        index = ["a", "b", "c", "d", "e"]
        columns = ["one", "two", "three", "four"]
        df1 = pd.DataFrame(
            np.random.default_rng(2).standard_normal((5, 4)),
            index=index,
            columns=columns,
        )
        df2 = pd.DataFrame(
            np.random.default_rng(2).standard_normal((4, 4)),
            index=index[:4],
            columns=columns,
        )
        correls = df1.corrwith(df2, axis=1)
        for row in index[:4]:
            tm.assert_almost_equal(correls[row], df1.loc[row].corr(df2.loc[row]))

    def test_corrwith_with_objects(self, using_infer_string):
        df1 = pd.DataFrame(
            np.random.default_rng(2).standard_normal((10, 4)),
            columns=pd.Index(list("ABCD"), dtype=object),
            index=pd.date_range("2000-01-01", periods=10, freq="B"),
        )
        df2 = df1.copy()
        cols = ["A", "B", "C", "D"]

        df1["obj"] = "foo"
        df2["obj"] = "bar"

        if using_infer_string:
            msg = REDUCTION_MESSAGE.format(dtype="str", name="mean")
            with pytest.raises(TypeError, match=msg):
                df1.corrwith(df2)
        else:
            with pytest.raises(TypeError, match="Could not convert"):
                df1.corrwith(df2)
        result = df1.corrwith(df2, numeric_only=True)
        expected = df1.loc[:, cols].corrwith(df2.loc[:, cols])
        tm.assert_series_equal(result, expected)

        with pytest.raises(TypeError, match="Could not convert 'foo' to numeric"):
            df1.corrwith(df2, axis=1)
        result = df1.corrwith(df2, axis=1, numeric_only=True)
        expected = df1.loc[:, cols].corrwith(df2.loc[:, cols], axis=1)
        tm.assert_series_equal(result, expected)

    def test_corrwith_series(self, datetime_frame):
        result = datetime_frame.corrwith(datetime_frame["A"])
        expected = datetime_frame.apply(datetime_frame["A"].corr)

        tm.assert_series_equal(result, expected)

    def test_corrwith_matches_corrcoef(self):
        df1 = pd.DataFrame(np.arange(100), columns=["a"])
        df2 = pd.DataFrame(np.arange(100) ** 2, columns=["a"])
        c1 = df1.corrwith(df2)["a"]
        c2 = np.corrcoef(df1["a"], df2["a"])[0][1]

        tm.assert_almost_equal(c1, c2)
        assert c1 < 1

    @pytest.mark.parametrize("numeric_only", [True, False])
    def test_corrwith_mixed_dtypes(self, numeric_only):
        # GH#18570
        df = pd.DataFrame(
            {"a": [1, 4, 3, 2], "b": [4, 6, 7, 3], "c": ["a", "b", "c", "d"]}
        )
        s = pd.Series([0, 6, 7, 3])
        if numeric_only:
            result = df.corrwith(s, numeric_only=numeric_only)
            corrs = [df["a"].corr(s), df["b"].corr(s)]
            expected = pd.Series(data=corrs, index=["a", "b"])
            tm.assert_series_equal(result, expected)
        else:
            with pytest.raises(
                ValueError,
                match="could not convert string to float",
            ):
                df.corrwith(s, numeric_only=numeric_only)

    def test_corrwith_index_intersection(self):
        df1 = pd.DataFrame(
            np.random.default_rng(2).random(size=(10, 2)), columns=["a", "b"]
        )
        df2 = pd.DataFrame(
            np.random.default_rng(2).random(size=(10, 3)), columns=["a", "b", "c"]
        )

        result = df1.corrwith(df2, drop=True).index.sort_values()
        expected = df1.columns.intersection(df2.columns).sort_values()
        tm.assert_index_equal(result, expected)

    def test_corrwith_index_union(self):
        df1 = pd.DataFrame(
            np.random.default_rng(2).random(size=(10, 2)), columns=["a", "b"]
        )
        df2 = pd.DataFrame(
            np.random.default_rng(2).random(size=(10, 3)), columns=["a", "b", "c"]
        )

        result = df1.corrwith(df2, drop=False).index.sort_values()
        expected = df1.columns.union(df2.columns).sort_values()
        tm.assert_index_equal(result, expected)

    def test_corrwith_dup_cols(self):
        # GH#21925
        df1 = pd.DataFrame(np.vstack([np.arange(10)] * 3).T)
        df2 = df1.copy()
        df2 = pd.concat((df2, df2[0]), axis=1)

        result = df1.corrwith(df2)
        expected = pd.Series(np.ones(4), index=[0, 0, 1, 2])
        tm.assert_series_equal(result, expected)

    def test_corr_numerical_instabilities(self):
        # GH#45640
        df = pd.DataFrame([[0.2, 0.4], [0.4, 0.2]])
        result = df.corr()
        expected = pd.DataFrame({0: [1.0, -1.0], 1: [-1.0, 1.0]})
        tm.assert_frame_equal(result - 1, expected - 1, atol=1e-17)

    def test_corrwith_spearman(self):
        # GH#21925
        pytest.importorskip("scipy")
        df = pd.DataFrame(np.random.default_rng(2).random(size=(100, 3)))
        result = df.corrwith(df**2, method="spearman")
        expected = pd.Series(np.ones(len(result)))
        tm.assert_series_equal(result, expected)

    def test_corrwith_kendall(self):
        # GH#21925
        pytest.importorskip("scipy")
        df = pd.DataFrame(np.random.default_rng(2).random(size=(100, 3)))
        result = df.corrwith(df**2, method="kendall")
        expected = pd.Series(np.ones(len(result)))
        tm.assert_series_equal(result, expected)

    def test_corrwith_spearman_with_tied_data(self):
        # GH#48826
        pytest.importorskip("scipy")
        df1 = pd.DataFrame(
            {
                "A": [1, np.nan, 7, 8],
                "B": [False, True, True, False],
                "C": [10, 4, 9, 3],
            }
        )
        df2 = df1[["B", "C"]]
        result = (df1 + 1).corrwith(df2.B, method="spearman")
        expected = pd.Series([0.0, 1.0, 0.0], index=["A", "B", "C"])
        tm.assert_series_equal(result, expected)

        df_bool = pd.DataFrame(
            {"A": [True, True, False, False], "B": [True, False, False, True]}
        )
        ser_bool = pd.Series([True, True, False, True])
        result = df_bool.corrwith(ser_bool)
        expected = pd.Series([0.57735, 0.57735], index=["A", "B"])
        tm.assert_series_equal(result, expected)

    def test_corrwith_min_periods_method(self):
        # GH#9490
        pytest.importorskip("scipy")
        df1 = pd.DataFrame(
            {
                "A": [1, np.nan, 7, 8],
                "B": [False, True, True, False],
                "C": [10, 4, 9, 3],
            }
        )
        df2 = df1[["B", "C"]]
        result = (df1 + 1).corrwith(df2.B, method="spearman", min_periods=2)
        expected = pd.Series([0.0, 1.0, 0.0], index=["A", "B", "C"])
        tm.assert_series_equal(result, expected)

    def test_corrwith_min_periods_boolean(self):
        # GH#9490
        df_bool = pd.DataFrame(
            {"A": [True, True, False, False], "B": [True, False, False, True]}
        )
        ser_bool = pd.Series([True, True, False, True])
        result = df_bool.corrwith(ser_bool, min_periods=3)
        expected = pd.Series([0.57735, 0.57735], index=["A", "B"])
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("dtype", ["Int64", "int64[pyarrow]"])
    def test_corrwith_series_ea_frame_is_float64(self, dtype):
        # GH#61812 apply retains the frame's extension dtype for a pointwise
        #  result, but a correlation coefficient is float64; this would
        #  otherwise be Float64 / double[pyarrow]
        if "pyarrow" in dtype:
            pytest.importorskip("pyarrow")
        df = pd.DataFrame({"A": [1, 1, 1], "B": [1, 2, 3]}, dtype=dtype)
        result = df.corrwith(pd.Series([1.0, 2.0, 3.0]))
        expected = pd.Series([np.nan, 1.0], index=["A", "B"])
        tm.assert_series_equal(result, expected)

    def test_corr_within_bounds(self):
        df1 = pd.DataFrame({"x": [0, 1], "y": [1.35951, 1.3595100000000007]})
        result1 = df1.corr().max().max()
        expected1 = 1.0
        tm.assert_equal(result1, expected1)

        rng = np.random.default_rng(seed=42)
        df2 = pd.DataFrame(rng.random((100, 4)))
        corr_matrix = df2.corr()
        assert corr_matrix.min().min() >= -1.0
        assert corr_matrix.max().max() <= 1.0

    def test_cov_with_missing_values(self):
        df = pd.DataFrame({"A": [1, 2, None, 4], "B": [2, 4, None, 9]})
        expected = pd.DataFrame(
            {"A": [2.333333, 5.500000], "B": [5.5, 13.0]}, index=["A", "B"]
        )
        result1 = df.cov()
        result2 = df.dropna().cov()
        tm.assert_frame_equal(result1, expected)
        tm.assert_frame_equal(result2, expected)
