import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm


@pytest.mark.parametrize("bias", [True, False])
def test_groupby_skew_equivalence(bias):
    # Test that the groupby skew method (which uses libgroupby.group_skew)
    #  matches the results of operating group-by-group (which uses nanops.nanskew)
    nrows = 1000
    ngroups = 3
    ncols = 2
    nan_frac = 0.05

    arr = np.random.default_rng(2).standard_normal((nrows, ncols))
    arr[np.random.default_rng(2).random(nrows) < nan_frac] = np.nan

    df = pd.DataFrame(arr)
    grps = np.random.default_rng(2).integers(0, ngroups, size=nrows)
    gb = df.groupby(grps)

    result = gb.skew(bias=bias)

    grpwise = [grp.skew(bias=bias).to_frame(i).T for i, grp in gb]
    expected = pd.concat(grpwise, axis=0)
    expected.index = expected.index.astype(result.index.dtype)  # 32bit builds
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("klass", ["SeriesGroupBy", "DataFrameGroupBy"])
def test_skew_kwargs_deprecated(klass):
    # GH#50407
    df = pd.DataFrame({"a": [1, 1, 2], "b": [1.0, 2.0, 3.0]})
    if klass == "SeriesGroupBy":
        gb = df.groupby("a")["b"]
        msg = "Passing additional arguments to SeriesGroupBy.skew"
    else:
        gb = df.groupby("a")
        msg = "Passing additional arguments to DataFrameGroupBy.skew"

    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        with pytest.raises(TypeError, match="got an unexpected keyword argument"):
            gb.skew(foo=1)


@pytest.mark.parametrize("bias", [True, False])
def test_groupby_skew_bias_mixed_group_sizes(bias):
    # GH#54556: each group is reduced independently. With bias=False a
    # group with fewer than 3 observations is NaN; with bias=True the nobs-based
    # NaN gate in calc_skew drops to 2 observations, so a small non-degenerate group
    # computes a real value while a zero-variance group is still NaN.
    sp_stats = pytest.importorskip("scipy.stats")

    df = pd.DataFrame(
        {
            "g": ["small"] * 2 + ["const"] * 2 + ["big"] * 5,
            "v": [1.0, 2.0, 4.0, 4.0, 1.0, 2.0, 2.0, 3.0, 10.0],
        }
    )
    result = df.groupby("g")["v"].skew(bias=bias)

    small = sp_stats.skew([1.0, 2.0], bias=True) if bias else np.nan
    expected = pd.Series(
        [sp_stats.skew([1.0, 2.0, 2.0, 3.0, 10.0], bias=bias), np.nan, small],
        index=pd.Index(["big", "const", "small"], name="g"),
        name="v",
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("dtype", ["Float64", "Int64"])
@pytest.mark.parametrize("group", ["allna", "one", "const"])
@pytest.mark.parametrize("bias", [True, False])
def test_groupby_skew_bias_degenerate_group(bias, group, dtype, using_nan_is_na):
    values = {
        "allna": [pd.NA] * 4,
        "one": [5, pd.NA, pd.NA, pd.NA],
        "const": [4, 4, 4, 4],
    }[group]
    df = pd.DataFrame({"g": [group] * 4, "v": pd.array(values, dtype=dtype)})

    result = df.groupby("g")["v"].skew(bias=bias)

    too_few = group in ("allna", "one")
    expected = pd.Series(
        pd.arrays.FloatingArray(
            np.array([np.nan]),
            np.array([too_few or using_nan_is_na], dtype="bool"),
        ),
        index=pd.Index([group], name="g"),
        name="v",
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("bias", [True, False])
def test_groupby_skew_bias_unmasked_nan_stays_nan(bias, using_nan_is_na):
    # GH#54556: a NaN the mask marks as not-NA is a value, not missingness,
    #  so it propagates unmasked instead of becoming NA.
    values = np.array([1.0, 2.0, 3.0, 4.0, np.nan], dtype="float64")
    mask = np.zeros(5, dtype="bool")
    ser = pd.Series(pd.arrays.FloatingArray(values, mask))
    df = pd.DataFrame({"g": [1] * 5, "v": ser})

    result = df.groupby("g")["v"].skew(bias=bias)

    expected = pd.Series(
        pd.arrays.FloatingArray(
            np.array([np.nan]), np.array([using_nan_is_na], dtype="bool")
        ),
        index=pd.Index([1], name="g"),
        name="v",
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("bias", [None, "yes", 1])
@pytest.mark.parametrize("frame", [False, True])
def test_groupby_skew_bias_not_bool_raises(bias, frame):
    # GH#54556
    obj = pd.Series([1.0, 2.0, 4.0, 10.0], index=[0, 0, 0, 0])
    if frame:
        obj = obj.to_frame()
    msg = 'For argument "bias" expected type bool'
    with pytest.raises(ValueError, match=msg):
        obj.groupby(level=0).skew(bias=bias)


@pytest.mark.parametrize("dtype", ["Float64", "Int64"])
@pytest.mark.parametrize("bias", [True, False])
def test_groupby_skew_bias_masked_near_threshold(bias, dtype):
    # GH#54556: for nullable dtypes a group below the nobs threshold is NA,
    #  and bias=True lowers that threshold from 3 to 2
    sp_stats = pytest.importorskip("scipy.stats")
    df = pd.DataFrame(
        {
            "g": ["two"] * 3 + ["three"] * 3,
            "v": pd.array([1, 2, pd.NA, 1, 2, 4], dtype=dtype),
        }
    )

    result = df.groupby("g")["v"].skew(bias=bias)

    two = sp_stats.skew([1, 2], bias=True) if bias else pd.NA
    expected = pd.Series(
        pd.array([sp_stats.skew([1, 2, 4], bias=bias), two], dtype="Float64"),
        index=pd.Index(["three", "two"], name="g"),
        name="v",
    )
    tm.assert_series_equal(result, expected)
