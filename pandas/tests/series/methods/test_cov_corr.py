import math

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm


class TestSeriesCov:
    def test_cov(self, datetime_series):
        # full overlap
        tm.assert_almost_equal(
            datetime_series.cov(datetime_series), datetime_series.std() ** 2
        )

        # partial overlap
        tm.assert_almost_equal(
            datetime_series[:15].cov(datetime_series[5:]),
            datetime_series[5:15].std() ** 2,
        )

        # No overlap
        assert np.isnan(datetime_series[::2].cov(datetime_series[1::2]))

        # all NA
        cp = datetime_series[:10].copy()
        cp[:] = np.nan
        assert pd.isna(cp.cov(cp))

        # min_periods
        assert pd.isna(datetime_series[:15].cov(datetime_series[5:], min_periods=12))

        ts1 = datetime_series[:15].reindex(datetime_series.index)
        ts2 = datetime_series[5:].reindex(datetime_series.index)
        assert pd.isna(ts1.cov(ts2, min_periods=12))

    @pytest.mark.parametrize("test_ddof", [None, 0, 1, 2, 3])
    @pytest.mark.parametrize("dtype", ["float64", "Float64"])
    def test_cov_ddof(self, test_ddof, dtype):
        # GH#34611
        np_array1 = np.random.default_rng(2).random(10)
        np_array2 = np.random.default_rng(2).random(10)

        s1 = pd.Series(np_array1, dtype=dtype)
        s2 = pd.Series(np_array2, dtype=dtype)

        result = s1.cov(s2, ddof=test_ddof)
        expected = np.cov(np_array1, np_array2, ddof=test_ddof)[0][1]
        assert math.isclose(expected, result)


class TestSeriesCorr:
    @pytest.mark.parametrize("method", ["kendall", "spearman"])
    def test_corr_ordered_categorical(self, method):
        # GH#60306
        pytest.importorskip("scipy")
        cat = pd.Categorical([3, None, 1, 2], categories=[3, 2, 1], ordered=True)
        left = pd.Series(cat)
        right = pd.Series([2, 3, 4, 1], index=[3, 2, 1, 0])
        assert left.corr(right, method=method) == pytest.approx(1.0)
        assert right.corr(left, method=method) == pytest.approx(1.0)
        assert np.isnan(left.corr(right, method=method, min_periods=4))

    def test_corr(self, datetime_series, any_float_dtype):
        stats = pytest.importorskip("scipy.stats")

        datetime_series = datetime_series.astype(any_float_dtype)

        # full overlap
        tm.assert_almost_equal(datetime_series.corr(datetime_series), 1)

        # partial overlap
        tm.assert_almost_equal(datetime_series[:15].corr(datetime_series[5:]), 1)

        assert pd.isna(datetime_series[:15].corr(datetime_series[5:], min_periods=12))

        ts1 = datetime_series[:15].reindex(datetime_series.index)
        ts2 = datetime_series[5:].reindex(datetime_series.index)
        assert pd.isna(ts1.corr(ts2, min_periods=12))

        # No overlap
        assert np.isnan(datetime_series[::2].corr(datetime_series[1::2]))

        # all NA
        cp = datetime_series[:10].copy()
        cp[:] = np.nan
        assert pd.isna(cp.corr(cp))

        A = pd.Series(
            np.arange(10, dtype=np.float64),
            index=pd.date_range("2020-01-01", periods=10),
            name="ts",
        )
        result = A.corr(A)
        expected, _ = stats.pearsonr(A, A)
        tm.assert_almost_equal(result, expected)

    def test_corr_nearly_constant(self):
        # GH#59652 the two values of "b" differ by 1 ulp, so the exact
        # correlation of two observations is -1
        a = pd.Series([30.0, np.nan, np.nan, 30.100000381469727])
        b = pd.Series([116.80000305175781, np.nan, np.nan, 116.8000030517578])
        tm.assert_almost_equal(a.corr(b), -1.0)
        result = pd.DataFrame({"a": a, "b": b}).corr().loc["a", "b"]
        tm.assert_almost_equal(result, -1.0)

    def test_corr_constant_inexact_mean(self):
        # GH#59652 mean([0.1] * 3) != 0.1, which previously gave 0.0
        a = pd.Series([0.1] * 3)
        b = pd.Series([0.0, 1.0, 2.0])
        assert np.isnan(a.corr(b))
        assert np.isnan(b.corr(a))

    @pytest.mark.parametrize("scale", [1e-200, 1e-80, 1e-49, 1e49, 1e80, 1e200])
    def test_corr_scale_invariant(self, scale):
        # GH#59652 large or small magnitudes must not overflow or underflow
        a = pd.Series([1.0, 2.0, 3.0, 4.0])
        b = pd.Series([1.0, 3.0, 2.0, 5.0])
        expected = a.corr(b)
        tm.assert_almost_equal((a * scale).corr(b * scale), expected)
        tm.assert_almost_equal((a * scale).corr(b), expected)

    def test_corr_self_exact(self):
        # GH#59652
        ser = pd.Series([0.0, 0.1, 0.2])
        assert ser.corr(ser) == 1.0
        assert ser.corr(-ser) == -1.0

    def test_corr_rank(self):
        stats = pytest.importorskip("scipy.stats")

        # kendall and spearman
        B = pd.Series(
            np.arange(10, dtype=np.float64),
            index=pd.date_range("2020-01-01", periods=10),
            name="ts",
        )
        A = pd.Series(
            np.concatenate([np.arange(5, dtype=np.float64)] * 2),
            index=pd.date_range("2020-01-01", periods=10),
            name="ts",
        )
        result = A.corr(B, method="kendall")
        expected = stats.kendalltau(A, B)[0]
        tm.assert_almost_equal(result, expected)

        result = A.corr(B, method="spearman")
        expected = stats.spearmanr(A, B)[0]
        tm.assert_almost_equal(result, expected)

        # results from R
        A = pd.Series(
            [
                -0.89926396,
                0.94209606,
                -1.03289164,
                -0.95445587,
                0.76910310,
                -0.06430576,
                -2.09704447,
                0.40660407,
                -0.89926396,
                0.94209606,
            ]
        )
        B = pd.Series(
            [
                -1.01270225,
                -0.62210117,
                -1.56895827,
                0.59592943,
                -0.01680292,
                1.17258718,
                -1.06009347,
                -0.10222060,
                -0.89076239,
                0.89372375,
            ]
        )
        kexp = 0.4319297
        sexp = 0.5853767
        tm.assert_almost_equal(A.corr(B, method="kendall"), kexp)
        tm.assert_almost_equal(A.corr(B, method="spearman"), sexp)

    def test_corr_invalid_method(self):
        # GH PR #22298
        s1 = pd.Series(np.random.default_rng(2).standard_normal(10))
        s2 = pd.Series(np.random.default_rng(2).standard_normal(10))
        msg = "method must be either 'pearson', 'spearman', 'kendall', or a callable, "
        with pytest.raises(ValueError, match=msg):
            s1.corr(s2, method="____")

    def test_corr_callable_method(self, datetime_series):
        # simple correlation example
        # returns 1 if exact equality, 0 otherwise
        my_corr = lambda a, b: 1.0 if (a == b).all() else 0.0

        # simple example
        s1 = pd.Series([1, 2, 3, 4, 5])
        s2 = pd.Series([5, 4, 3, 2, 1])
        expected = 0
        tm.assert_almost_equal(s1.corr(s2, method=my_corr), expected)

        # full overlap
        tm.assert_almost_equal(
            datetime_series.corr(datetime_series, method=my_corr), 1.0
        )

        # partial overlap
        tm.assert_almost_equal(
            datetime_series[:15].corr(datetime_series[5:], method=my_corr), 1.0
        )

        # No overlap
        assert np.isnan(
            datetime_series[::2].corr(datetime_series[1::2], method=my_corr)
        )

        # dataframe example
        df = pd.DataFrame([s1, s2])
        expected = pd.DataFrame([{0: 1.0, 1: 0}, {0: 0, 1: 1.0}])
        tm.assert_almost_equal(df.transpose().corr(method=my_corr), expected)
