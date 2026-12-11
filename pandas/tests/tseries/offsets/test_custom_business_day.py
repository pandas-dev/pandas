"""
Tests for offsets.CustomBusinessDay / CDay
"""

from datetime import (
    datetime,
    timedelta,
)

from dateutil.tz import tzlocal
import numpy as np
import pytest

from pandas._libs.tslibs.offsets import CDay
from pandas.compat import is_platform_windows
from pandas.errors import OutOfBoundsDatetime

import pandas as pd
import pandas._testing as tm
from pandas.tests.tseries.offsets.common import assert_offset_equal

from pandas.tseries.holiday import USFederalHolidayCalendar


@pytest.fixture
def offset():
    return CDay()


@pytest.fixture
def offset2():
    return CDay(2)


class TestCustomBusinessDay:
    def test_repr(self, offset, offset2):
        assert repr(offset) == "<CustomBusinessDay>"
        assert repr(offset2) == "<2 * CustomBusinessDays>"

        expected = "<BusinessDay: offset=datetime.timedelta(days=1)>"
        assert repr(offset + timedelta(1)) == expected

    def test_holidays(self):
        # Define a TradingDay offset
        holidays = ["2012-05-01", datetime(2013, 5, 1), np.datetime64("2014-05-01")]
        tday = CDay(holidays=holidays)
        for year in range(2012, 2015):
            dt = datetime(year, 4, 30)
            xp = datetime(year, 5, 2)
            rs = dt + tday
            assert rs == xp

    def test_weekmask(self):
        weekmask_saudi = "Sat Sun Mon Tue Wed"  # Thu-Fri Weekend
        weekmask_uae = "1111001"  # Fri-Sat Weekend
        weekmask_egypt = [1, 1, 1, 1, 0, 0, 1]  # Fri-Sat Weekend
        bday_saudi = CDay(weekmask=weekmask_saudi)
        bday_uae = CDay(weekmask=weekmask_uae)
        bday_egypt = CDay(weekmask=weekmask_egypt)
        dt = datetime(2013, 5, 1)
        xp_saudi = datetime(2013, 5, 4)
        xp_uae = datetime(2013, 5, 2)
        xp_egypt = datetime(2013, 5, 2)
        assert xp_saudi == dt + bday_saudi
        assert xp_uae == dt + bday_uae
        assert xp_egypt == dt + bday_egypt
        xp2 = datetime(2013, 5, 5)
        assert xp2 == dt + 2 * bday_saudi
        assert xp2 == dt + 2 * bday_uae
        assert xp2 == dt + 2 * bday_egypt

    def test_weekmask_and_holidays(self):
        weekmask_egypt = "Sun Mon Tue Wed Thu"  # Fri-Sat Weekend
        holidays = ["2012-05-01", datetime(2013, 5, 1), np.datetime64("2014-05-01")]
        bday_egypt = CDay(holidays=holidays, weekmask=weekmask_egypt)
        dt = datetime(2013, 4, 30)
        xp_egypt = datetime(2013, 5, 5)
        assert xp_egypt == dt + 2 * bday_egypt

    def test_calendar(self):
        calendar = USFederalHolidayCalendar()
        dt = datetime(2014, 1, 17)
        assert_offset_equal(CDay(calendar=calendar), dt, datetime(2014, 1, 21))

    def test_roundtrip_pickle(self, offset, offset2, temp_file):
        def _check_roundtrip(obj):
            unpickled = tm.round_trip_pickle(obj, temp_file)
            assert unpickled == obj

        _check_roundtrip(offset)
        _check_roundtrip(offset2)
        _check_roundtrip(offset * 2)

    def test_pickle_compat_0_14_1(self, datapath):
        hdays = [datetime(2013, 1, 1) for ele in range(4)]
        pth = datapath("tseries", "offsets", "data", "cday-0.14.1.pickle")
        cday0_14_1 = pd.read_pickle(pth)
        cday = CDay(holidays=hdays)
        assert cday == cday0_14_1

    def test_cbd_raises_if_calendar_not_busdaycalendar(self):
        # GH#60647
        msg = "Custom subclasses only accept np.busdaycalendar."
        with pytest.raises(TypeError, match=msg):
            CDay(calendar=object())

    @pytest.mark.parametrize("n", [-3, 0, 1, 5])
    @pytest.mark.parametrize("weekmask", ["Mon Tue Wed Thu Fri", "Sun Mon Tue Wed Thu"])
    @pytest.mark.parametrize("cbd_offset", [timedelta(0), timedelta(hours=-30)])
    def test_add_datetimeindex_matches_scalar(
        self, n, weekmask, cbd_offset, unit, tz_naive_fixture
    ):
        # the vectorized path agrees with adding to each element
        if isinstance(tz_naive_fixture, tzlocal) and is_platform_windows():
            pytest.skip(
                "GH#37659 OSError raised within tzlocal bc Windows "
                "chokes in times before 1970-01-01"
            )
        holidays = ["2020-01-01", "2020-07-03", "1965-12-24"]
        cbd = CDay(n, weekmask=weekmask, holidays=holidays, offset=cbd_offset)
        dti = pd.DatetimeIndex(
            [
                "2020-01-01 13:45",
                "2020-01-04 23:59:59",
                "2020-01-05",
                "2020-07-03 06:00",
                "1965-12-24 12:00",
                "1969-12-31 23:00",
                None,
            ],
            tz=tz_naive_fixture,
        ).as_unit(unit)

        with tm.assert_produces_warning(None):
            result = dti + cbd
        expected = pd.DatetimeIndex([x + cbd for x in dti]).as_unit(result.unit)
        tm.assert_index_equal(result, expected)

    def test_add_datetimeindex_sub_microsecond_offset(self, performance_warning):
        # _add_datetime drops the sub-microsecond part of `offset`, so the
        #  array path stays elementwise to agree with it
        cbd = CDay(2, offset=pd.Timedelta(5, unit="ns"))
        dti = pd.DatetimeIndex(["2020-01-02 10:00"]).as_unit("ns")
        msg = "Non-vectorized DateOffset being applied to Series or DatetimeIndex"
        with tm.assert_produces_warning(performance_warning, match=msg):
            result = dti + cbd
        assert result[0] == dti[0] + cbd

    @pytest.mark.parametrize(
        "value, cbd",
        [
            # the shifted date at midnight is below the lower bound, the
            #  result is not
            ("1677-09-22 12:00", CDay(-1)),
            ("1677-09-22 12:00", CDay(-1, offset=timedelta(days=4))),
            # the shifted date is above the upper bound, offset brings it back
            ("2262-04-11 12:00", CDay(1, offset=timedelta(days=-4))),
        ],
    )
    def test_add_datetimeindex_near_bounds(self, value, cbd):
        # GH#66549 an out-of-bounds intermediate must not reject a
        #  representable result
        dti = pd.DatetimeIndex([value, None]).as_unit("ns")
        result = dti + cbd
        expected = pd.DatetimeIndex([dti[0] + cbd, None]).as_unit("ns")
        tm.assert_index_equal(result, expected)

    def test_add_datetimeindex_normalize_ambiguous(self):
        # the array path normalizes before localizing, so a shifted wall time
        #  that is ambiguous does not raise, unlike the scalar path
        dti = pd.DatetimeIndex(["2022-04-01 23:30"], tz="America/Santiago")
        cbd = CDay(1, weekmask="Mon Tue Wed Thu Fri Sat Sun", normalize=True)
        result = dti + cbd
        expected = pd.DatetimeIndex(["2022-04-02"], tz="America/Santiago")
        tm.assert_index_equal(result, expected)

    def test_add_datetimeindex_out_of_bounds(self):
        dti = pd.DatetimeIndex(["2262-04-10"]).as_unit("ns")
        with pytest.raises(
            OutOfBoundsDatetime, match="Out of bounds nanosecond timestamp"
        ):
            dti + CDay(3)
