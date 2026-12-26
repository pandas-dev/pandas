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


@pytest.mark.parametrize("op", ["min", "max"])
def test_min_max_unobserved_categories_numba(op):
    size = pd.Categorical(["S", "S", "L"], categories=["S", "M", "L"])
    s = pd.Series([10, 20, 30])
    grouped = s.groupby(size, observed=False)

    result = getattr(grouped, op)(engine="numba")
    expected = getattr(grouped, op)()
    tm.assert_series_equal(result, expected)

    df = pd.DataFrame(
        {
            "size": size,
            "a": [10, 20, 30],
            "b": [np.nan, np.nan, np.nan],
        }
    )
    grouped = df.groupby("size", observed=False)

    result = getattr(grouped, op)(engine="numba")
    expected = getattr(grouped, op)()
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("op", ["min", "max"])
def test_min_max_skipna_false_numba(op):
    s = pd.Series([10.0, np.nan, 30.0])
    grouped = s.groupby(pd.Series(["x", "x", "y"]))

    result = getattr(grouped, op)(skipna=False, engine="numba")
    expected = getattr(grouped, op)(skipna=False)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("op", ["min", "max"])
@pytest.mark.parametrize("min_count", [1, 2, 5])
def test_min_max_min_count_numba(op, min_count):
    size = pd.Categorical(["S", "S", "L"], categories=["S", "M", "L"])
    grouped = pd.Series([10, 20, 30]).groupby(size, observed=False)

    result = getattr(grouped, op)(min_count=min_count, engine="numba")
    expected = getattr(grouped, op)(min_count=min_count)
    tm.assert_series_equal(result, expected)
