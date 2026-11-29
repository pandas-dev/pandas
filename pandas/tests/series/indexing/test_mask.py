import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm


def test_mask():
    # compare with tested results in test_where
    s = pd.Series(np.random.default_rng(2).standard_normal(5))
    cond = s > 0

    rs = s.where(~cond, np.nan)
    tm.assert_series_equal(rs, s.mask(cond))

    rs = s.where(~cond)
    rs2 = s.mask(cond)
    tm.assert_series_equal(rs, rs2)

    rs = s.where(~cond, -s)
    rs2 = s.mask(cond, -s)
    tm.assert_series_equal(rs, rs2)

    cond = pd.Series([True, False, False, True, False], index=s.index)
    s2 = -(s.abs())
    rs = s2.where(~cond[:3])
    rs2 = s2.mask(cond[:3])
    tm.assert_series_equal(rs, rs2)

    rs = s2.where(~cond[:3], -s2)
    rs2 = s2.mask(cond[:3], -s2)
    tm.assert_series_equal(rs, rs2)

    msg = "Array conditional must be same shape as self"
    with pytest.raises(ValueError, match=msg):
        s.mask(1)
    with pytest.raises(ValueError, match=msg):
        s.mask(cond[:3].values, -s)


def test_mask_casts():
    # dtype changes
    ser = pd.Series([1, 2, 3, 4])
    result = ser.mask(ser > 2, np.nan)
    expected = pd.Series([1, 2, np.nan, np.nan])
    tm.assert_series_equal(result, expected)


def test_mask_casts2():
    # see gh-21891
    ser = pd.Series([1, 2])
    res = ser.mask([True, False])

    exp = pd.Series([np.nan, 2])
    tm.assert_series_equal(res, exp)


def test_mask_inplace():
    s = pd.Series(np.random.default_rng(2).standard_normal(5))
    cond = s > 0

    rs = s.copy()
    rs.mask(cond, inplace=True)
    tm.assert_series_equal(rs.dropna(), s[~cond])
    tm.assert_series_equal(rs, s.mask(cond))

    rs = s.copy()
    rs.mask(cond, -s, inplace=True)
    tm.assert_series_equal(rs, s.mask(cond, -s))


def test_mask_integer_self_cat_other():
    # GH#72013
    s = pd.Series([1, 0])
    c = pd.Categorical([np.nan, 1])
    cond = s == 0
    result = s.mask(cond, c)

    expected = pd.Series([1, 1], dtype="float64")

    tm.assert_series_equal(result, expected)
