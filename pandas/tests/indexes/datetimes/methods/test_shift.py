from datetime import datetime
import zoneinfo

import pytest

from pandas.errors import (
    NullFrequencyError,
    Pandas4Warning,
)

import pandas as pd
import pandas._testing as tm


class TestDatetimeIndexShift:
    # -------------------------------------------------------------
    # DatetimeIndex.shift is used in integer addition

    def test_dti_shift_tzaware(self, tz_naive_fixture, unit):
        # GH#9903
        tz = tz_naive_fixture
        idx = pd.DatetimeIndex([], name="xxx", tz=tz).as_unit(unit)
        tm.assert_index_equal(idx.shift(0, freq="h"), idx)
        tm.assert_index_equal(idx.shift(3, freq="h"), idx)

        idx = pd.DatetimeIndex(
            ["2011-01-01 10:00", "2011-01-01 11:00", "2011-01-01 12:00"],
            name="xxx",
            tz=tz,
            freq="h",
        ).as_unit(unit)
        tm.assert_index_equal(idx.shift(0, freq="h"), idx)
        exp = pd.DatetimeIndex(
            ["2011-01-01 13:00", "2011-01-01 14:00", "2011-01-01 15:00"],
            name="xxx",
            tz=tz,
            freq="h",
        ).as_unit(unit)
        tm.assert_index_equal(idx.shift(3, freq="h"), exp)
        exp = pd.DatetimeIndex(
            ["2011-01-01 07:00", "2011-01-01 08:00", "2011-01-01 09:00"],
            name="xxx",
            tz=tz,
            freq="h",
        ).as_unit(unit)
        tm.assert_index_equal(idx.shift(-3, freq="h"), exp)

    def test_dti_shift_freqs(self, unit):
        # test shift for DatetimeIndex and non DatetimeIndex
        # GH#8083
        drange = pd.date_range("20130101", periods=5, unit=unit)
        result = drange.shift(1)
        expected = pd.DatetimeIndex(
            ["2013-01-02", "2013-01-03", "2013-01-04", "2013-01-05", "2013-01-06"],
            dtype=f"M8[{unit}]",
            freq="D",
        )
        tm.assert_index_equal(result, expected)

        result = drange.shift(-1)
        expected = pd.DatetimeIndex(
            ["2012-12-31", "2013-01-01", "2013-01-02", "2013-01-03", "2013-01-04"],
            dtype=f"M8[{unit}]",
            freq="D",
        )
        tm.assert_index_equal(result, expected)

        result = drange.shift(3, freq="2D")
        expected = pd.DatetimeIndex(
            ["2013-01-07", "2013-01-08", "2013-01-09", "2013-01-10", "2013-01-11"],
            dtype=f"M8[{unit}]",
            freq="D",
        )
        tm.assert_index_equal(result, expected)

    def test_dti_shift_int(self, unit):
        rng = pd.date_range("1/1/2000", periods=20, unit=unit)

        result = rng + 5 * rng.freq
        expected = rng.shift(5)
        tm.assert_index_equal(result, expected)

        result = rng - 5 * rng.freq
        expected = rng.shift(-5)
        tm.assert_index_equal(result, expected)

    def test_dti_shift_no_freq(self, unit):
        # GH#19147
        dti = pd.DatetimeIndex(["2011-01-01 10:00", "2011-01-01"], freq=None).as_unit(
            unit
        )
        with pytest.raises(NullFrequencyError, match="Cannot shift with no freq"):
            dti.shift(2)

    @pytest.mark.parametrize("tzstr", ["America/New_York", "dateutil/America/New_York"])
    def test_dti_shift_localized(self, tzstr, unit):
        dr = pd.date_range("2011/1/1", "2012/1/1", freq="W-FRI", unit=unit)
        dr_tz = dr.tz_localize(tzstr)

        result = dr_tz.shift(1, "10min")
        assert result.tz == dr_tz.tz

    def test_dti_shift_across_dst(self, unit):
        # GH 8616
        idx = pd.date_range(
            "2013-11-03", tz="America/Chicago", periods=7, freq="h", unit=unit
        )
        ser = pd.Series(index=idx[:-1], dtype=object)
        result = ser.shift(freq="h")
        expected = pd.Series(index=idx[1:], dtype=object)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "shift, result_time",
        [
            [0, "2014-11-14 00:00:00"],
            [-1, "2014-11-13 23:00:00"],
            [1, "2014-11-14 01:00:00"],
        ],
    )
    def test_dti_shift_near_midnight(self, shift, result_time, unit):
        # GH 8616
        tz = zoneinfo.ZoneInfo("America/New_York")
        dt_est = datetime(2014, 11, 14, 0, tzinfo=tz)
        idx = pd.DatetimeIndex([dt_est]).as_unit(unit)
        ser = pd.Series(data=[1], index=idx)
        result = ser.shift(shift, freq="h")
        exp_index = pd.DatetimeIndex([result_time], tz=tz).as_unit(unit)
        expected = pd.Series(1, index=exp_index)
        tm.assert_series_equal(result, expected)

    def test_shift_periods(self, unit):
        # GH#22458 : argument 'n' was deprecated in favor of 'periods'
        idx = pd.date_range(
            start=datetime(2009, 1, 1), end=datetime(2010, 1, 1), periods=3, unit=unit
        )
        tm.assert_index_equal(idx.shift(periods=0), idx)
        tm.assert_index_equal(idx.shift(0), idx)

    @pytest.mark.parametrize("freq", ["B", "C"])
    def test_shift_bday(self, freq, unit):
        rng = pd.date_range(
            datetime(2009, 1, 1), datetime(2010, 1, 1), freq=freq, unit=unit
        )
        shifted = rng.shift(5)
        assert shifted[0] == rng[5]
        assert shifted.freq == rng.freq

        shifted = rng.shift(-5)
        assert shifted[5] == rng[0]
        assert shifted.freq == rng.freq

        shifted = rng.shift(0)
        assert shifted[0] == rng[0]
        assert shifted.freq == rng.freq

    def test_shift_bmonth(self, performance_warning, unit):
        rng = pd.date_range(
            datetime(2009, 1, 1),
            datetime(2010, 1, 1),
            freq=pd.offsets.BMonthEnd(),
            unit=unit,
        )
        shifted = rng.shift(1, freq=pd.offsets.BDay())
        assert shifted[0] == rng[0] + pd.offsets.BDay()

        rng = pd.date_range(
            datetime(2009, 1, 1),
            datetime(2010, 1, 1),
            freq=pd.offsets.BMonthEnd(),
            unit=unit,
        )
        msg = "Non-vectorized DateOffset being applied to Series or DatetimeIndex"
        with tm.assert_produces_warning(performance_warning, match=msg):
            shifted = rng.shift(1, freq=pd.offsets.CDay())
            assert shifted[0] == rng[0] + pd.offsets.CDay()

    def test_shift_empty(self, unit):
        # GH#14811
        dti = pd.date_range(start="2016-10-21", end="2016-10-21", freq="BME", unit=unit)
        result = dti.shift(1)
        tm.assert_index_equal(result, dti)

    def test_shift_non_integer_periods_deprecated(self, unit):
        # GH#73008
        dti = pd.date_range("2020-01-01", periods=3, freq="h", unit=unit)
        expected = pd.date_range("2020-01-01 01:30", periods=3, freq="h", unit=unit)
        msg = "Passing a non-integer 'periods' to shift is deprecated"
        # exactly one warning: not also the Tick * float deprecation
        with tm.assert_produces_warning(Pandas4Warning, match=msg) as record:
            result = dti.shift(1.5)
        assert len(record) == 1
        tm.assert_index_equal(result, expected)

        with tm.assert_produces_warning(Pandas4Warning, match=msg) as record:
            result = dti.shift(1.5, freq="min")
        assert len(record) == 1
        tm.assert_index_equal(result, dti + pd.offsets.Second(90))

        ser = pd.Series(range(3), index=dti)
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = ser.shift(1.5, freq="h")
        tm.assert_index_equal(result.index, expected)

        ser = pd.Series(dti)
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = ser.dt.shift(1.5)
        tm.assert_series_equal(result, pd.Series(expected))

        # integer-valued float is not deprecated
        tm.assert_index_equal(dti.shift(2.0), dti.shift(2))

    def test_shift_non_integer_periods_raising_no_warning(self):
        # GH#73008 calls that already raise don't also warn
        dti = pd.date_range("2020-01-01", periods=3, freq="D")
        with tm.assert_produces_warning(None):
            with pytest.raises(TypeError, match="unsupported operand"):
                dti.shift(1.5)
            with pytest.raises(TypeError, match="unsupported operand"):
                dti.shift(1.5, freq="D")
            with pytest.raises(NullFrequencyError, match="Cannot shift with no freq"):
                pd.DatetimeIndex(dti[[0, 2]]).shift(1.5)

        # empty index doesn't raise today, so it warns
        msg = "Passing a non-integer 'periods' to shift is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = dti[:0].shift(1.5)
        tm.assert_index_equal(result, dti[:0])
