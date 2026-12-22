import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm

dtlike_dtypes = [
    np.dtype("timedelta64[ns]"),
    np.dtype("datetime64[ns]"),
    pd.DatetimeTZDtype("ns", tz="Asia/Tokyo"),
    pd.PeriodDtype("ns"),
]


@pytest.mark.parametrize("ldtype", dtlike_dtypes)
@pytest.mark.parametrize("rdtype", dtlike_dtypes)
def test_get_indexer_non_unique_wrong_dtype(ldtype, rdtype):
    vals = np.tile(3600 * 10**9 * np.arange(3, dtype=np.int64), 2)

    def construct(dtype):
        if dtype is dtlike_dtypes[-1]:
            # PeriodArray will try to cast ints to strings
            return pd.DatetimeIndex(vals).astype(dtype)
        return pd.Index(vals, dtype=dtype)

    left = construct(ldtype)
    right = construct(rdtype)

    result = left.get_indexer_non_unique(right)

    if ldtype is rdtype:
        ex1 = np.array([0, 3, 1, 4, 2, 5] * 2, dtype=np.intp)
        ex2 = np.array([], dtype=np.intp)
        tm.assert_numpy_array_equal(result[0], ex1)
        tm.assert_numpy_array_equal(result[1], ex2)

    else:
        no_matches = np.array([-1] * 6, dtype=np.intp)
        missing = np.arange(6, dtype=np.intp)
        tm.assert_numpy_array_equal(result[0], no_matches)
        tm.assert_numpy_array_equal(result[1], missing)


@pytest.mark.parametrize("make_index", [pd.date_range, pd.period_range])
@pytest.mark.parametrize("ascending", [True, False])
def test_get_loc_partial_string_python_scalars(
    make_index, ascending, using_python_scalars
):
    # GH#64266
    idx = make_index("2020-01-01", periods=48, freq="h")
    if not ascending:
        idx = idx[::-1]
    result = idx.get_loc("2020-01-01")
    assert result == (slice(0, 24) if ascending else slice(24, 48))
    expected_type = int if using_python_scalars else np.intp
    assert type(result.start) is expected_type
    assert type(result.stop) is expected_type
