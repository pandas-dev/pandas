import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm


@pytest.mark.parametrize("tz", [None, "Asia/Shanghai", "Europe/Berlin"])
@pytest.mark.parametrize("name", [None, "my_dti"])
def test_dti_snap(name, tz, unit):
    dti = pd.DatetimeIndex(
        [
            "1/1/2002",
            "1/2/2002",
            "1/3/2002",
            "1/4/2002",
            "1/5/2002",
            "1/6/2002",
            "1/7/2002",
        ],
        name=name,
        tz=tz,
        freq="D",
    )
    dti = dti.as_unit(unit)

    depr_msg = "DatetimeIndex.snap is deprecated"
    with tm.assert_produces_warning(Pandas4Warning, match=depr_msg):
        result = dti.snap(freq="W-MON")
    msg = "'w-mon' is deprecated and will be removed in a future version."
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        expected = pd.date_range(
            "12/31/2001", "1/7/2002", name=name, tz=tz, freq="w-mon"
        )
    expected = expected.repeat([3, 4])
    expected = expected.as_unit(unit)
    tm.assert_index_equal(result, expected)
    assert result.tz == expected.tz
    assert result.freq is None
    assert expected.freq is None

    with tm.assert_produces_warning(Pandas4Warning, match=depr_msg):
        result = dti.snap(freq="B")

    msg = "'b' is deprecated and will be removed in a future version."
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        expected = pd.date_range("1/1/2002", "1/7/2002", name=name, tz=tz, freq="b")
    expected = expected.repeat([1, 1, 1, 2, 2])
    expected = expected.as_unit(unit)
    tm.assert_index_equal(result, expected)
    assert result.tz == expected.tz
    assert result.freq is None
    assert expected.freq is None


@pytest.mark.parametrize("freq", ["h", "D"])
def test_dti_snap_fixed_freq_unchanged(freq):
    # GH#27098 the deprecation message tells users snap is a no-op here
    dti = pd.DatetimeIndex(["2023-01-01 00:30", "2023-01-01 01:30"])
    with tm.assert_produces_warning(Pandas4Warning, match="snap is deprecated"):
        result = dti.snap(freq)
    tm.assert_index_equal(result, dti)


def test_dti_snap_default_freq():
    # GH#72507
    dti = pd.DatetimeIndex(["2020-01-01 10:20:30.5"])
    with tm.assert_produces_warning(
        Pandas4Warning, match="DatetimeIndex.snap is deprecated"
    ):
        result = dti.snap()
    tm.assert_index_equal(result, dti)
