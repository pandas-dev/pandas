import numpy as np
import pytest

from pandas.compat import is_platform_arm

import pandas as pd
import pandas._testing as tm
from pandas.util.version import Version

pytestmark = [pytest.mark.single_cpu]

numba = pytest.importorskip("numba")
pytestmark.append(
    pytest.mark.skipif(
        Version(numba.__version__) == Version("0.61") and is_platform_arm(),
        reason=f"Segfaults on ARM platforms with numba {numba.__version__}",
    )
)


@pytest.mark.filterwarnings("ignore")
# Filter warnings when parallel=True and the function can't be parallelized by Numba
class TestEngine:
    def test_cython_vs_numba_frame(
        self, sort, nogil, parallel, numba_supported_reductions
    ):
        func, kwargs = numba_supported_reductions
        df = pd.DataFrame({"a": [3, 2, 3, 2], "b": range(4), "c": range(1, 5)})
        engine_kwargs = {"nogil": nogil, "parallel": parallel}
        gb = df.groupby("a", sort=sort)
        result = getattr(gb, func)(
            engine="numba", engine_kwargs=engine_kwargs, **kwargs
        )
        expected = getattr(gb, func)(**kwargs)
        tm.assert_frame_equal(result, expected)

    def test_cython_vs_numba_getitem(
        self, sort, nogil, parallel, numba_supported_reductions
    ):
        func, kwargs = numba_supported_reductions
        df = pd.DataFrame({"a": [3, 2, 3, 2], "b": range(4), "c": range(1, 5)})
        engine_kwargs = {"nogil": nogil, "parallel": parallel}
        gb = df.groupby("a", sort=sort)["c"]
        result = getattr(gb, func)(
            engine="numba", engine_kwargs=engine_kwargs, **kwargs
        )
        expected = getattr(gb, func)(**kwargs)
        tm.assert_series_equal(result, expected)

    def test_cython_vs_numba_series(
        self, sort, nogil, parallel, numba_supported_reductions
    ):
        func, kwargs = numba_supported_reductions
        ser = pd.Series(range(3), index=[1, 2, 1], name="foo")
        engine_kwargs = {"nogil": nogil, "parallel": parallel}
        gb = ser.groupby(level=0, sort=sort)
        result = getattr(gb, func)(
            engine="numba", engine_kwargs=engine_kwargs, **kwargs
        )
        expected = getattr(gb, func)(**kwargs)
        tm.assert_series_equal(result, expected)

    def test_as_index_false_unsupported(self, numba_supported_reductions):
        func, kwargs = numba_supported_reductions
        df = pd.DataFrame({"a": [3, 2, 3, 2], "b": range(4), "c": range(1, 5)})
        gb = df.groupby("a", as_index=False)
        with pytest.raises(NotImplementedError, match="as_index=False"):
            getattr(gb, func)(engine="numba", **kwargs)

    def test_no_engine_doesnt_raise(self):
        # GH55520
        df = pd.DataFrame({"a": [3, 2, 3, 2], "b": range(4), "c": range(1, 5)})
        gb = df.groupby("a")
        # Make sure behavior of functions w/out engine argument don't raise
        # when the global use_numba option is set
        with pd.option_context("compute.use_numba", True):
            res = gb.agg({"b": "first"})
        expected = gb.agg({"b": "first"})
        tm.assert_frame_equal(res, expected)

    @pytest.mark.parametrize("skipna", [True, False])
    def test_mean_all_na_group(self, skipna):
        # GH#73332
        df = pd.DataFrame({"c0": [0.0, 1.0, np.nan]})
        gb = df.groupby("c0", dropna=False)["c0"]
        result = gb.mean(engine="numba", skipna=skipna)
        expected = gb.mean(engine="cython", skipna=skipna)
        tm.assert_series_equal(result, expected)

        df_int_key = pd.DataFrame({"k": [0, 1, 2, 2], "v": [0.0, 1.0, np.nan, np.nan]})
        gb_frame = df_int_key.groupby("k")
        tm.assert_frame_equal(
            gb_frame.mean(engine="numba", skipna=skipna),
            gb_frame.mean(engine="cython", skipna=skipna),
        )
        tm.assert_series_equal(
            gb_frame["v"].mean(engine="numba", skipna=skipna),
            gb_frame["v"].mean(engine="cython", skipna=skipna),
        )

    def test_mean_empty_group_observed_false(self):
        # GH#73332
        df = pd.DataFrame(
            {
                "k": pd.Categorical(["a", "a"], categories=["a", "b"]),
                "v": [1.0, 2.0],
            }
        )
        gb = df.groupby("k", observed=False)
        tm.assert_frame_equal(gb.mean(engine="numba"), gb.mean(engine="cython"))


@pytest.mark.parametrize("method", ["max", "min", "sum", "mean", "var", "std"])
@pytest.mark.parametrize(
    "values",
    [
        pd.Series([True, False]),
        pd.Series(["a", "b"], dtype="str"),
        pd.Series(pd.date_range("2026-01-01", periods=2, unit="us")),
        pd.Series([], dtype=object),
    ],
)
def test_reduction_unsupported_dtype_raises(values, method):
    # GH#73333
    gb = values.groupby(values.index)
    with pytest.raises(NotImplementedError, match="does not support dtype"):
        getattr(gb, method)(engine="numba")
