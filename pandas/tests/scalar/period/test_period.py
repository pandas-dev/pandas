from datetime import (
    UTC,
    date,
    datetime,
    timedelta,
)
import locale
import re

import numpy as np
import pytest

from pandas._libs.tslibs import (
    iNaT,
)
from pandas._libs.tslibs.ccalendar import (
    DAYS,
    MONTHS,
)
from pandas._libs.tslibs.parsing import DateParseError
from pandas._libs.tslibs.period import INVALID_FREQ_ERR_MSG
from pandas.compat import PY314
from pandas.errors import (
    OutOfBoundsDatetime,
    Pandas4Warning,
)

import pandas as pd
import pandas._testing as tm

bday_msg = "Period with BDay freq is deprecated"


class TestPeriodDisallowedFreqs:
    @pytest.mark.parametrize(
        "freq, freq_msg",
        [
            (pd.offsets.BYearBegin(), "BYearBegin"),
            (pd.offsets.YearBegin(2), "YearBegin"),
            (pd.offsets.QuarterBegin(startingMonth=12), "QuarterBegin"),
            (pd.offsets.BusinessMonthEnd(2), "BusinessMonthEnd"),
        ],
    )
    def test_offsets_not_supported(self, freq, freq_msg):
        # GH#55785
        msg = re.escape(f"{freq} is not supported as period frequency")
        with pytest.raises(ValueError, match=msg):
            pd.Period(year=2014, freq=freq)

    def test_custom_business_day_freq_raises(self):
        # GH#52534
        msg = "C is not supported as period frequency"
        with pytest.raises(ValueError, match=msg):
            pd.Period("2023-04-10", freq="C")
        msg = (
            f"{pd.offsets.CustomBusinessDay().base} is not supported as "
            "period frequency"
        )
        with pytest.raises(ValueError, match=msg):
            pd.Period("2023-04-10", freq=pd.offsets.CustomBusinessDay())

    def test_invalid_frequency_error_message(self):
        msg = "WOM-1MON is not supported as period frequency"
        with pytest.raises(ValueError, match=msg):
            pd.Period("2012-01-02", freq="WOM-1MON")

    def test_invalid_frequency_period_error_message(self):
        msg = "Invalid frequency: ME"
        with pytest.raises(ValueError, match=msg):
            pd.Period("2012-01-02", freq="ME")


class TestPeriodConstruction:
    def test_from_td64nat_raises(self):
        # GH#44507
        td = pd.NaT.to_numpy("m8[ns]")

        msg = "Value must be Period, string, integer, or datetime"
        with pytest.raises(ValueError, match=msg):
            pd.Period(td)

        with pytest.raises(ValueError, match=msg):
            pd.Period(td, freq="D")

    def test_construction(self):
        i1 = pd.Period("1/1/2005", freq="M")
        i2 = pd.Period("Jan 2005")

        assert i1 == i2

        i1 = pd.Period("2005", freq="Y")
        i2 = pd.Period("2005")

        assert i1 == i2

        i4 = pd.Period("2005", freq="M")
        assert i1 != i4

        i1 = pd.Period.now(freq="Q")  # noqa: TID251
        i2 = pd.Period(datetime.now(), freq="Q")  # noqa: TID251

        assert i1 == i2

        # Pass in freq as a keyword argument sometimes as a test for
        # https://github.com/pandas-dev/pandas/issues/53369
        i1 = pd.Period.now(freq="D")  # noqa: TID251
        i2 = pd.Period(datetime.now(), freq="D")  # noqa: TID251
        i3 = pd.Period.now(pd.offsets.Day())  # noqa: TID251

        assert i1 == i2
        assert i1 == i3

        i1 = pd.Period("1982", freq="min")
        msg = "'MIN' is deprecated and will be removed in a future version."
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            i2 = pd.Period("1982", freq="MIN")
        assert i1 == i2

        i1 = pd.Period(year=2005, month=3, day=1, freq="D")
        i2 = pd.Period("3/1/2005", freq="D")
        assert i1 == i2

        msg = "'d' is deprecated and will be removed in a future version."
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            i3 = pd.Period(year=2005, month=3, day=1, freq="d")
        assert i1 == i3

        i1 = pd.Period("2007-01-01 09:00:00.001")
        expected = pd.Period(datetime(2007, 1, 1, 9, 0, 0, 1000), freq="ms")
        assert i1 == expected

        expected = pd.Period("2007-01-01 09:00:00.001", freq="ms")
        assert i1 == expected

        i1 = pd.Period("2007-01-01 09:00:00.00101")
        expected = pd.Period(datetime(2007, 1, 1, 9, 0, 0, 1010), freq="us")
        assert i1 == expected

        expected = pd.Period("2007-01-01 09:00:00.00101", freq="us")
        assert i1 == expected

        msg = "Must supply freq for ordinal value"
        with pytest.raises(ValueError, match=msg):
            pd.Period(ordinal=200701)

        msg = "Invalid frequency: X"
        with pytest.raises(ValueError, match=msg):
            pd.Period("2007-1-1", freq="X")

    def test_tuple_freq_disallowed(self):
        # GH#34703 tuple freq disallowed
        with pytest.raises(TypeError, match="pass as a string instead"):
            pd.Period("1982", freq=("Min", 1))

        with pytest.raises(TypeError, match="pass as a string instead"):
            pd.Period("2006-12-31", ("w", 1))

    def test_construction_from_timestamp_nanos(self):
        # GH#46811 don't drop nanos from Timestamp
        ts = pd.Timestamp("2022-04-20 09:23:24.123456789")
        per = pd.Period(ts, freq="ns")

        # should losslessly round-trip, not lose the 789
        rt = per.to_timestamp()
        assert rt == ts

        # same thing but from a datetime64 object
        dt64 = ts.asm8
        per2 = pd.Period(dt64, freq="ns")
        rt2 = per2.to_timestamp()
        assert rt2.asm8 == dt64

    @pytest.mark.parametrize(
        "freq",
        ["Y", "Q-DEC", "M", "W-SUN", "D", "h", "min", "s", "ms", "us", "ns"],
    )
    @pytest.mark.parametrize(
        "year", [2**31 - 1, -(2**31), 300000, -300000, 9999, 2263, 1677]
    )
    def test_construction_extreme_years_never_silent(self, freq, year):
        # GH#64158 an ordinal that overflows int64 used to come back as 0,
        #  i.e. a 1970 period, instead of raising
        try:
            per = pd.Period(year=year, month=1, day=1, freq=freq)
        except (OutOfBoundsDatetime, OverflowError):
            return
        assert per.year == year

    @pytest.mark.parametrize("value", ["2300-01-01", "1600-01-01"])
    def test_construction_out_of_bounds_ordinal(self, value):
        # GH#64158 the ordinal overflows int64 at nanosecond freq; the C
        #  conversion detected it but the error was swallowed, so we got a
        #  1970 epoch Period instead
        msg = f"Out of bounds nanosecond timestamp: {value}"
        with pytest.raises(OutOfBoundsDatetime, match=msg):
            pd.Period(value, freq="ns")

    def test_construction_out_of_bounds_ordinal_from_fields(self):
        # GH#64158 same, for the year/month/day keywords
        msg = "Out of bounds microsecond timestamp: 300000-01-01"
        with pytest.raises(OutOfBoundsDatetime, match=msg):
            pd.Period(year=300000, month=1, day=1, freq="us")

    @pytest.mark.parametrize("freq", ["ms", "us", "ns"])
    def test_construction_from_min_timestamp(self, freq):
        # GH-63278
        ts = pd.Timestamp(np.datetime64(pd.Timestamp.min.value, freq))
        per = pd.Period(ts, freq=freq)

        # pandas.errors.OutOfBoundsDatetime: Out of bounds nanosecond timestamp:
        # -290308-12-21 19:59:05
        # rt = per.to_timestamp()

        assert per.year == ts.year
        assert per.month == ts.month
        assert per.day == ts.day
        assert per.hour == ts.hour
        assert per.minute == ts.minute
        assert per.second == ts.second

    def test_construction_bday(self):
        # Biz day construction, roll forward if non-weekday
        with tm.assert_produces_warning(
            Pandas4Warning, match="'b' is deprecated", raise_on_extra_warnings=False
        ):
            i1 = pd.Period("3/10/12", freq="B")
            i2 = pd.Period("3/10/12", freq="D")
            assert i1 == i2.asfreq("B")
            i2 = pd.Period("3/11/12", freq="D")
            assert i1 == i2.asfreq("B")
            i2 = pd.Period("3/12/12", freq="D")
            assert i1 == i2.asfreq("B")

            i3 = pd.Period("3/10/12", freq="b")
            assert i1 == i3

            i1 = pd.Period(year=2012, month=3, day=10, freq="B")
            i2 = pd.Period("3/12/12", freq="B")
            assert i1 == i2

    def test_construction_quarter(self):
        i1 = pd.Period(year=2005, quarter=1, freq="Q")
        i2 = pd.Period("1/1/2005", freq="Q")
        assert i1 == i2

        i1 = pd.Period(year=2005, quarter=3, freq="Q")
        i2 = pd.Period("9/1/2005", freq="Q")
        assert i1 == i2

        i1 = pd.Period("2005Q1")
        i2 = pd.Period(year=2005, quarter=1, freq="Q")
        i3 = pd.Period("2005q1")
        assert i1 == i2
        assert i1 == i3

        i1 = pd.Period("05Q1")
        assert i1 == i2
        lower = pd.Period("05q1")
        assert i1 == lower

        i1 = pd.Period("1Q2005")
        assert i1 == i2
        lower = pd.Period("1q2005")
        assert i1 == lower

        i1 = pd.Period("1Q05")
        assert i1 == i2
        lower = pd.Period("1q05")
        assert i1 == lower

        i1 = pd.Period("4Q1984")
        assert i1.year == 1984
        lower = pd.Period("4q1984")
        assert i1 == lower

    def test_construction_month(self):
        expected = pd.Period("2007-01", freq="M")
        i1 = pd.Period("200701", freq="M")
        assert i1 == expected

        i1 = pd.Period("200701", freq="M")
        assert i1 == expected

        msg = "Passing an integer to Period is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            i1 = pd.Period(200701, freq="M")
        assert i1 == expected

        i1 = pd.Period(ordinal=200701, freq="M")
        assert i1.year == 18695

        i1 = pd.Period(datetime(2007, 1, 1), freq="M")
        i2 = pd.Period("200701", freq="M")
        assert i1 == i2

        i1 = pd.Period(date(2007, 1, 1), freq="M")
        i2 = pd.Period(datetime(2007, 1, 1), freq="M")
        i3 = pd.Period(np.datetime64("2007-01-01"), freq="M")
        i4 = pd.Period("2007-01-01 00:00:00", freq="M")
        i5 = pd.Period("2007-01-01 00:00:00.000", freq="M")
        assert i1 == i2
        assert i1 == i3
        assert i1 == i4
        assert i1 == i5

    def test_period_constructor_offsets(self):
        assert pd.Period("1/1/2005", freq=pd.offsets.MonthEnd()) == pd.Period(
            "1/1/2005", freq="M"
        )
        assert pd.Period("2005", freq=pd.offsets.YearEnd()) == pd.Period(
            "2005", freq="Y"
        )
        assert pd.Period("2005", freq=pd.offsets.MonthEnd()) == pd.Period(
            "2005", freq="M"
        )
        with tm.assert_produces_warning(FutureWarning, match=bday_msg):
            assert pd.Period("3/10/12", freq=pd.offsets.BusinessDay()) == pd.Period(
                "3/10/12", freq="B"
            )
        assert pd.Period("3/10/12", freq=pd.offsets.Day()) == pd.Period(
            "3/10/12", freq="D"
        )

        assert pd.Period(
            year=2005, quarter=1, freq=pd.offsets.QuarterEnd(startingMonth=12)
        ) == pd.Period(year=2005, quarter=1, freq="Q")
        assert pd.Period(
            year=2005, quarter=2, freq=pd.offsets.QuarterEnd(startingMonth=12)
        ) == pd.Period(year=2005, quarter=2, freq="Q")

        assert pd.Period(year=2005, month=3, day=1, freq=pd.offsets.Day()) == pd.Period(
            year=2005, month=3, day=1, freq="D"
        )
        with tm.assert_produces_warning(FutureWarning, match=bday_msg):
            assert pd.Period(
                year=2012, month=3, day=10, freq=pd.offsets.BDay()
            ) == pd.Period(year=2012, month=3, day=10, freq="B")

        expected = pd.Period("2005-03-01", freq="3D")
        assert pd.Period(year=2005, month=3, day=1, freq=pd.offsets.Day(3)) == expected
        assert pd.Period(year=2005, month=3, day=1, freq="3D") == expected

        with tm.assert_produces_warning(FutureWarning, match=bday_msg):
            assert pd.Period(
                year=2012, month=3, day=10, freq=pd.offsets.BDay(3)
            ) == pd.Period(year=2012, month=3, day=10, freq="3B")

        msg = "Passing an integer to Period is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            assert pd.Period(200701, freq=pd.offsets.MonthEnd()) == pd.Period(
                200701, freq="M"
            )

        i1 = pd.Period(ordinal=200701, freq=pd.offsets.MonthEnd())
        i2 = pd.Period(ordinal=200701, freq="M")
        assert i1 == i2
        assert i1.year == 18695
        assert i2.year == 18695

        i1 = pd.Period(datetime(2007, 1, 1), freq="M")
        i2 = pd.Period("200701", freq="M")
        assert i1 == i2

        i1 = pd.Period(date(2007, 1, 1), freq="M")
        i2 = pd.Period(datetime(2007, 1, 1), freq="M")
        i3 = pd.Period(np.datetime64("2007-01-01"), freq="M")
        i4 = pd.Period("2007-01-01 00:00:00", freq="M")
        i5 = pd.Period("2007-01-01 00:00:00.000", freq="M")
        assert i1 == i2
        assert i1 == i3
        assert i1 == i4
        assert i1 == i5

        i1 = pd.Period("2007-01-01 09:00:00.001")
        expected = pd.Period(datetime(2007, 1, 1, 9, 0, 0, 1000), freq="ms")
        assert i1 == expected

        expected = pd.Period("2007-01-01 09:00:00.001", freq="ms")
        assert i1 == expected

        i1 = pd.Period("2007-01-01 09:00:00.00101")
        expected = pd.Period(datetime(2007, 1, 1, 9, 0, 0, 1010), freq="us")
        assert i1 == expected

        expected = pd.Period("2007-01-01 09:00:00.00101", freq="us")
        assert i1 == expected

    def test_invalid_arguments(self):
        msg = "Must supply freq for datetime value"
        with pytest.raises(ValueError, match=msg):
            pd.Period(datetime(2011, 1, 1))
        with pytest.raises(ValueError, match=msg):
            pd.Period(date(2011, 1, 1))

        msg = "Value must be Period, string, integer, or datetime"
        with pytest.raises(ValueError, match=msg):
            pd.Period(1.6, freq="D")
        msg = "Ordinal must be an integer"
        with pytest.raises(ValueError, match=msg):
            pd.Period(ordinal=1.6, freq="D")
        msg = "Only value or ordinal but not both should be given but not both"
        with pytest.raises(ValueError, match=msg):
            pd.Period(ordinal=2, value=1, freq="D")

        msg = "If value is None, freq cannot be None"
        with pytest.raises(ValueError, match=msg):
            pd.Period(month=1)

        msg = '^Given date string "-2000" not likely a datetime$'
        with pytest.raises(ValueError, match=msg):
            pd.Period("-2000", "Y")
        if PY314:
            msg = "day 0 must be in range 1..31 for month 1 in year 1: 0"
        else:
            msg = "day is out of range for month"
        with pytest.raises(DateParseError, match=msg):
            pd.Period("0", "Y")
        msg = "Unknown datetime string format, unable to parse"
        with pytest.raises(DateParseError, match=msg):
            pd.Period("1/1/-2000", "Y")

    def test_constructor_corner(self):
        expected = pd.Period("2007-01", freq="2M")
        assert pd.Period(year=2007, month=1, freq="2M") == expected

        assert pd.Period(None) is pd.NaT

        p = pd.Period("2007-01-01", freq="D")

        result = pd.Period(p, freq="Y")
        exp = pd.Period("2007", freq="Y")
        assert result == exp

    def test_constructor_infer_freq(self):
        p = pd.Period("2007-01-01")
        assert p.freq == "D"

        p = pd.Period("2007-01-01 07")
        assert p.freq == "h"

        p = pd.Period("2007-01-01 07:10")
        assert p.freq == "min"

        p = pd.Period("2007-01-01 07:10:15")
        assert p.freq == "s"

        p = pd.Period("2007-01-01 07:10:15.123")
        assert p.freq == "ms"

        # We see that there are 6 digits after the decimal, so get microsecond
        #  even though they are all zeros.
        p = pd.Period("2007-01-01 07:10:15.123000")
        assert p.freq == "us"

        p = pd.Period("2007-01-01 07:10:15.123400")
        assert p.freq == "us"

    def test_multiples(self):
        result1 = pd.Period("1989", freq="2Y")
        result2 = pd.Period("1989", freq="Y")
        assert result1.ordinal == result2.ordinal
        assert result1.freqstr == "2Y-DEC"
        assert result2.freqstr == "Y-DEC"
        assert result1.freq == pd.offsets.YearEnd(2)
        assert result2.freq == pd.offsets.YearEnd()

        assert (result1 + 1).ordinal == result1.ordinal + 2
        assert (1 + result1).ordinal == result1.ordinal + 2
        assert (result1 - 1).ordinal == result2.ordinal - 2
        assert (-1 + result1).ordinal == result2.ordinal - 2

    @pytest.mark.parametrize("month", MONTHS)
    def test_period_cons_quarterly(self, month):
        # bugs in scikits.timeseries
        freq = f"Q-{month}"
        exp = pd.Period("1989Q3", freq=freq)
        assert "1989Q3" in str(exp)
        stamp = exp.to_timestamp("D", how="end")
        p = pd.Period(stamp, freq=freq)
        assert p == exp

        stamp = exp.to_timestamp("3D", how="end")
        p = pd.Period(stamp, freq=freq)
        assert p == exp

    @pytest.mark.parametrize("month", MONTHS)
    def test_period_cons_annual(self, month):
        # bugs in scikits.timeseries
        freq = f"Y-{month}"
        exp = pd.Period("1989", freq=freq)
        stamp = exp.to_timestamp("D", how="end") + timedelta(days=30)
        p = pd.Period(stamp, freq=freq)

        assert p == exp + 1
        assert isinstance(p, pd.Period)

    @pytest.mark.parametrize("day", DAYS)
    @pytest.mark.parametrize("num", range(10, 17))
    def test_period_cons_weekly(self, num, day):
        daystr = f"2011-02-{num}"
        freq = f"W-{day}"

        result = pd.Period(daystr, freq=freq)
        expected = pd.Period(daystr, freq="D").asfreq(freq)
        assert result == expected
        assert isinstance(result, pd.Period)

    def test_parse_week_str_roundstrip(self):
        # GH#50803
        per = pd.Period("2017-01-23/2017-01-29")
        assert per.freq.freqstr == "W-SUN"

        per = pd.Period("2017-01-24/2017-01-30")
        assert per.freq.freqstr == "W-MON"

        msg = "Could not parse as weekly-freq Period"
        with pytest.raises(ValueError, match=msg):
            # not 6 days apart
            pd.Period("2016-01-23/2017-01-29")

    @pytest.mark.parametrize("freq", ["W-SUN", "W-WED"])
    def test_parse_week_str_second_year_like_time(self, freq):
        # GH#48000 "2012" in the second date was read as the time 20:12
        per = pd.Period("2012-01-01", freq=freq)
        assert pd.Period(str(per)) == per
        assert pd.Period(str(per), freq="D") == per.asfreq("D", how="end")

    @pytest.mark.parametrize("freq", [None, "W", "D"])
    def test_parse_week_str_day_not_read_as_offset(self, freq):
        # the "-09" end day was read as a UTC offset
        result = pd.Period("2000-01-03/2000-01-09", freq=freq)
        expected = pd.Period("2000-01-09", freq=freq or "W-SUN")
        assert result == expected

    @pytest.mark.parametrize(
        "value", ["2000-01-03/2000-01-10", "2011-12-26/2012-01-01 12:00"]
    )
    def test_parse_week_str_invalid(self, value):
        # GH#48000 not 6 days apart, or trailing text after the second date
        with pytest.raises(ValueError, match="Could not parse as weekly-freq Period"):
            pd.Period(value)

    @pytest.mark.parametrize(
        "value",
        [
            "2022-01-01 06:00+02:00",
            pd.Timestamp("2022-01-01 06:00", tz="America/Los_Angeles"),
            datetime(2022, 1, 1, 6, tzinfo=UTC),
        ],
    )
    def test_construct_from_tzaware_warns(self, value):
        # GH#47005
        with tm.assert_produces_warning(UserWarning, match="drop timezone"):
            result = pd.Period(value, freq="h")
        assert result == pd.Period("2022-01-01 06:00", freq="h")

    def test_period_from_ordinal(self):
        p = pd.Period("2011-01", freq="M")
        res = pd.Period._from_ordinal(p.ordinal, dtype=p._dtype)
        assert p == res
        assert isinstance(res, pd.Period)

    @pytest.mark.parametrize("freq", ["Y", "M", "D", "h"])
    def test_construct_from_nat_string_and_freq(self, freq):
        per = pd.Period("NaT", freq=freq)
        assert per is pd.NaT

        per = pd.Period("NaT", freq="2" + freq)
        assert per is pd.NaT

        per = pd.Period("NaT", freq="3" + freq)
        assert per is pd.NaT

    def test_period_cons_nat(self):
        p = pd.Period("nat", freq="W-SUN")
        assert p is pd.NaT

        p = pd.Period(iNaT, freq="D")
        assert p is pd.NaT

        p = pd.Period(iNaT, freq="3D")
        assert p is pd.NaT

        p = pd.Period(iNaT, freq="1D1h")
        assert p is pd.NaT

        p = pd.Period("NaT")
        assert p is pd.NaT

        p = pd.Period(iNaT)
        assert p is pd.NaT

    def test_period_cons_mult(self):
        p1 = pd.Period("2011-01", freq="3M")
        p2 = pd.Period("2011-01", freq="M")
        assert p1.ordinal == p2.ordinal

        assert p1.freq == pd.offsets.MonthEnd(3)
        assert p1.freqstr == "3M"

        assert p2.freq == pd.offsets.MonthEnd()
        assert p2.freqstr == "M"

        result = p1 + 1
        assert result.ordinal == (p2 + 3).ordinal

        assert result.freq == p1.freq
        assert result.freqstr == "3M"

        result = p1 - 1
        assert result.ordinal == (p2 - 3).ordinal
        assert result.freq == p1.freq
        assert result.freqstr == "3M"

        msg = "Frequency must be positive, because it represents span: -3M"
        with pytest.raises(ValueError, match=msg):
            pd.Period("2011-01", freq="-3M")

        msg = "Frequency must be positive, because it represents span: 0M"
        with pytest.raises(ValueError, match=msg):
            pd.Period("2011-01", freq="0M")

    def test_period_cons_combined(self):
        p = [
            (
                pd.Period("2011-01", freq="1D1h"),
                pd.Period("2011-01", freq="1h1D"),
                pd.Period("2011-01", freq="h"),
            ),
            (
                pd.Period(ordinal=1, freq="1D1h"),
                pd.Period(ordinal=1, freq="1h1D"),
                pd.Period(ordinal=1, freq="h"),
            ),
        ]

        for p1, p2, p3 in p:
            assert p1.ordinal == p3.ordinal
            assert p2.ordinal == p3.ordinal

            assert p1.freq == pd.offsets.Hour(25)
            assert p1.freqstr == "25h"

            assert p2.freq == pd.offsets.Hour(25)
            assert p2.freqstr == "25h"

            assert p3.freq == pd.offsets.Hour()
            assert p3.freqstr == "h"

            result = p1 + 1
            assert result.ordinal == (p3 + 25).ordinal
            assert result.freq == p1.freq
            assert result.freqstr == "25h"

            result = p2 + 1
            assert result.ordinal == (p3 + 25).ordinal
            assert result.freq == p2.freq
            assert result.freqstr == "25h"

            result = p1 - 1
            assert result.ordinal == (p3 - 25).ordinal
            assert result.freq == p1.freq
            assert result.freqstr == "25h"

            result = p2 - 1
            assert result.ordinal == (p3 - 25).ordinal
            assert result.freq == p2.freq
            assert result.freqstr == "25h"

        msg = "Frequency must be positive, because it represents span: -25h"
        with pytest.raises(ValueError, match=msg):
            pd.Period("2011-01", freq="-1D1h")
        with pytest.raises(ValueError, match=msg):
            pd.Period("2011-01", freq="-1h1D")
        with pytest.raises(ValueError, match=msg):
            pd.Period(ordinal=1, freq="-1D1h")
        with pytest.raises(ValueError, match=msg):
            pd.Period(ordinal=1, freq="-1h1D")

        msg = "Frequency must be positive, because it represents span: 0D"
        with pytest.raises(ValueError, match=msg):
            pd.Period("2011-01", freq="0D0h")
        with pytest.raises(ValueError, match=msg):
            pd.Period(ordinal=1, freq="0D0h")

        # You can only combine together day and intraday offsets
        msg = "Invalid frequency: 1W1D"
        with pytest.raises(ValueError, match=msg):
            pd.Period("2011-01", freq="1W1D")
        msg = "Invalid frequency: 1D1W"
        with pytest.raises(ValueError, match=msg):
            pd.Period("2011-01", freq="1D1W")

    @pytest.mark.parametrize("day", ["1970/01/01 ", "2020-12-31 ", "1981/09/13 "])
    @pytest.mark.parametrize("hour", ["00:00:00", "00:00:01", "23:59:59", "12:00:59"])
    @pytest.mark.parametrize(
        "sec_float, expected",
        [
            (".000000001", 1),
            (".000000999", 999),
            (".123456789", 789),
            (".999999999", 999),
            (".999999000", 0),
            # Test femtoseconds, attoseconds, picoseconds are dropped like Timestamp
            (".999999001123", 1),
            (".999999001123456", 1),
            (".999999001123456789", 1),
        ],
    )
    def test_period_constructor_nanosecond(self, day, hour, sec_float, expected):
        # GH 34621

        assert pd.Period(day + hour + sec_float).start_time.nanosecond == expected

    @pytest.mark.parametrize("hour", range(24))
    def test_period_large_ordinal(self, hour):
        # Issue #36430
        # Integer overflow for Period over the maximum timestamp
        p = pd.Period(ordinal=2562048 + hour, freq="1h")
        assert p.hour == hour

    @pytest.mark.filterwarnings(
        "ignore:Period with BDay freq is deprecated:FutureWarning"
    )
    @pytest.mark.parametrize(
        "freq,freq_depr",
        [("2W", "2w"), ("2W-FRI", "2w-fri"), ("2D", "2d"), ("2B", "2b")],
    )
    def test_period_deprecated_lowercase_freq(self, freq, freq_depr):
        # GH#58998
        msg = (
            f"'{freq_depr[1:]}' is deprecated and will be removed in a future version."
        )

        with tm.assert_produces_warning(
            Pandas4Warning, match=msg, raise_on_extra_warnings=False
        ):
            result = pd.Period("2016-03-01 09:00", freq=freq_depr)

        expected = pd.Period("2016-03-01 09:00", freq=freq)
        assert result == expected


class TestPeriodMethods:
    def test_round_trip(self, temp_file):
        p = pd.Period("2000Q1")
        new_p = tm.round_trip_pickle(p, temp_file)
        assert new_p == p

    def test_hash(self):
        assert hash(pd.Period("2011-01", freq="M")) == hash(
            pd.Period("2011-01", freq="M")
        )

        assert hash(pd.Period("2011-01-01", freq="D")) != hash(
            pd.Period("2011-01", freq="M")
        )

        assert hash(pd.Period("2011-01", freq="3M")) != hash(
            pd.Period("2011-01", freq="2M")
        )

        assert hash(pd.Period("2011-01", freq="M")) != hash(
            pd.Period("2011-02", freq="M")
        )

    # --------------------------------------------------------------
    # to_timestamp

    def test_to_timestamp_mult(self):
        p = pd.Period("2011-01", freq="M")
        assert p.to_timestamp(how="S") == pd.Timestamp("2011-01-01")
        expected = pd.Timestamp("2011-02-01") - pd.Timedelta(1, unit="us")
        assert p.to_timestamp(how="E") == expected

        p = pd.Period("2011-01", freq="3M")
        assert p.to_timestamp(how="S") == pd.Timestamp("2011-01-01")
        expected = pd.Timestamp("2011-04-01") - pd.Timedelta(1, unit="us")
        assert p.to_timestamp(how="E") == expected

    @pytest.mark.filterwarnings(
        "ignore:Period with BDay freq is deprecated:FutureWarning"
    )
    def test_to_timestamp(self):
        p = pd.Period("1982", freq="Y")
        start_ts = p.to_timestamp(how="S")
        aliases = ["s", "StarT", "START"]
        for a in aliases:
            assert start_ts == p.to_timestamp("D", how=a)
            # freq with mult should not affect to the result
            assert start_ts == p.to_timestamp("3D", how=a)

        end_ts = p.to_timestamp(how="E")
        aliases = ["e", "end", "EnD"]
        for a in aliases:
            assert end_ts == p.to_timestamp("D", how=a)
            assert end_ts == p.to_timestamp("3D", how=a)

        from_lst = ["Y", "Q", "M", "W", "B", "D", "h", "Min", "s"]

        def _ex(p):
            if p.freq == "B":
                return (
                    p.start_time + pd.Timedelta(days=1) - pd.Timedelta(microseconds=1)
                )
            return pd.Timestamp((p + p.freq).start_time._value - 1, unit="us")

        for fcode in from_lst:
            p = pd.Period("1982", freq=fcode)
            result = p.to_timestamp().to_period(fcode)
            assert result == p

            assert p.start_time == p.to_timestamp(how="S")

            assert p.end_time == _ex(p)

        # Frequency other than daily

        p = pd.Period("1985", freq="Y")

        result = p.to_timestamp("h", how="end")
        expected = pd.Timestamp(1986, 1, 1) - pd.Timedelta(1, unit="us")
        assert result == expected
        result = p.to_timestamp("3h", how="end")
        assert result == expected

        result = p.to_timestamp("min", how="end")
        expected = pd.Timestamp(1986, 1, 1) - pd.Timedelta(1, unit="us")
        assert result == expected
        result = p.to_timestamp("2min", how="end")
        assert result == expected

        result = p.to_timestamp(how="end")
        expected = pd.Timestamp(1986, 1, 1) - pd.Timedelta(1, unit="us")
        assert result == expected

        expected = datetime(1985, 1, 1)
        result = p.to_timestamp("h", how="start")
        assert result == expected
        result = p.to_timestamp("min", how="start")
        assert result == expected
        result = p.to_timestamp("s", how="start")
        assert result == expected
        result = p.to_timestamp("3h", how="start")
        assert result == expected
        result = p.to_timestamp("5s", how="start")
        assert result == expected

    def test_to_timestamp_business_end(self):
        with tm.assert_produces_warning(FutureWarning, match=bday_msg):
            per = pd.Period("1990-01-05", "B")  # Friday
            result = per.to_timestamp("B", how="E")

        expected = pd.Timestamp("1990-01-06") - pd.Timedelta(1, unit="us")
        assert result == expected

    @pytest.mark.parametrize(
        "ts, expected",
        [
            ("1970-01-01 00:00:00", 0),
            ("1970-01-01 00:00:00.000001", 1),
            ("1970-01-01 00:00:00.00001", 10),
            ("1970-01-01 00:00:00.499", 499000),
            ("1999-12-31 23:59:59.999", 999000),
            ("1999-12-31 23:59:59.999999", 999999),
            ("2050-12-31 23:59:59.5", 500000),
            ("2050-12-31 23:59:59.500001", 500001),
            ("2050-12-31 23:59:59.123456", 123456),
        ],
    )
    @pytest.mark.parametrize("freq", [None, "us", "ns"])
    def test_to_timestamp_microsecond(self, ts, expected, freq):
        # GH 24444
        result = pd.Period(ts).to_timestamp(freq=freq).microsecond
        assert result == expected

    @pytest.mark.parametrize("freq", ["ns", "1ns", pd.offsets.Nano()])
    def test_to_timestamp_nanosecond_target(self, freq):
        # GH#63760 the result unit is derived from the normalized target base,
        #  so a freq that normalizes to nanoseconds (e.g. "1ns") must give a
        #  correct nanosecond-unit Timestamp rather than misinterpreting the
        #  nanosecond ordinal as microseconds
        per = pd.Period("2020-01-01", freq="D")
        result = per.to_timestamp(freq)
        assert result.unit == "ns"
        assert result == pd.Timestamp("2020-01-01")

    @pytest.mark.parametrize(
        "freq, unit", [(None, "ns"), ("D", "us"), ("s", "us"), ("us", "us")]
    )
    def test_to_timestamp_from_nanosecond_period(self, freq, unit):
        # GH#63760 a nanosecond Period converted with a coarser (non-ns) target
        #  must yield a microsecond Timestamp, not reinterpret the microsecond
        #  value as nanoseconds
        per = pd.Period("2020-01-01", freq="ns")
        result = per.to_timestamp(freq)
        assert result.unit == unit
        assert result == pd.Timestamp("2020-01-01")

    @pytest.mark.parametrize("freq", ["ns", "1ns", pd.offsets.Nano()])
    def test_to_timestamp_end_nanosecond_target(self, freq):
        # GH#63760 how="end" keeps nanosecond precision for a target freq
        #  that normalizes to nanoseconds
        per = pd.Period("2020-01-01", freq="D")
        result = per.to_timestamp(freq, how="E")
        assert result.unit == "ns"
        assert result == pd.Timestamp("2020-01-01 23:59:59.999999999")

    def test_to_timestamp_end_from_nanosecond_period(self):
        # GH#63760 a nanosecond Period keeps its nanosecond end bound with a
        #  coarser target freq
        per = pd.Period("2020-01-01", freq="ns")
        result = per.to_timestamp("D", how="E")
        assert result.unit == "ns"
        assert result == pd.Timestamp("2020-01-01")

    def test_to_timestamp_end_bday_nanosecond_target(self):
        # GH#63760 the B roll-forward path keeps nanosecond precision too
        with tm.assert_produces_warning(FutureWarning, match=bday_msg):
            per = pd.Period("2020-01-02", freq="B")
            result = per.to_timestamp("ns", how="E")
        assert result.unit == "ns"
        assert result == pd.Timestamp("2020-01-02 23:59:59.999999999")

    # --------------------------------------------------------------
    # Rendering: __repr__, strftime, etc

    @pytest.mark.parametrize(
        "str_ts,freq,str_res,str_freq",
        (
            ("Jan-2000", None, "2000-01", "M"),
            ("2000-12-15", None, "2000-12-15", "D"),
            (
                "2000-12-15 13:45:26.123456789",
                "ns",
                "2000-12-15 13:45:26.123456789",
                "ns",
            ),
            ("2000-12-15 13:45:26.123456789", "us", "2000-12-15 13:45:26.123456", "us"),
            ("2000-12-15 13:45:26.123456", None, "2000-12-15 13:45:26.123456", "us"),
            ("2000-12-15 13:45:26.123456789", "ms", "2000-12-15 13:45:26.123", "ms"),
            ("2000-12-15 13:45:26.123", None, "2000-12-15 13:45:26.123", "ms"),
            ("2000-12-15 13:45:26", "s", "2000-12-15 13:45:26", "s"),
            ("2000-12-15 13:45:26", "min", "2000-12-15 13:45", "min"),
            ("2000-12-15 13:45:26", "h", "2000-12-15 13:00", "h"),
            ("2000-12-15", "Y", "2000", "Y-DEC"),
            ("2000-12-15", "Q", "2000Q4", "Q-DEC"),
            ("2000-12-15", "M", "2000-12", "M"),
            ("2000-12-15", "W", "2000-12-11/2000-12-17", "W-SUN"),
            ("2000-12-15", "D", "2000-12-15", "D"),
            ("2000-12-15", "B", "2000-12-15", "B"),
        ),
    )
    @pytest.mark.filterwarnings(
        "ignore:Period with BDay freq is deprecated:FutureWarning"
    )
    def test_repr(self, str_ts, freq, str_res, str_freq):
        p = pd.Period(str_ts, freq=freq)
        assert str(p) == str_res
        assert repr(p) == f"Period('{str_res}', '{str_freq}')"

    def test_repr_nat(self):
        p = pd.Period("nat", freq="M")
        assert repr(pd.NaT) in repr(p)

    def test_format(self):
        # GH#48536
        period = pd.Period("2000-1-1 12:34:12", freq="s")
        assert f"{period:%Y-%m-%d %H:%M:%S}" == "2000-01-01 12:34:12"
        assert f"{period}" == str(period)
        assert format(period, "%Y-%m") == "2000-01"

    def test_strftime(self):
        # GH#3363
        p = pd.Period("2000-1-1 12:34:12", freq="s")
        res = p.strftime("%Y-%m-%d %H:%M:%S")
        assert res == "2000-01-01 12:34:12"
        assert isinstance(res, str)

    def test_strftime_nanosecond_capital_N(self):
        # GH#65432 %N is the new directive for nanoseconds
        per = pd.Period("2000-1-1 12:34:12.123456789", freq="ns")
        res = per.strftime("%Y-%m-%d %H:%M:%S.%N")
        assert res == "2000-01-01 12:34:12.123456789"

    def test_strftime_nanosecond_lowercase_n_deprecated(self):
        # GH#65432 %n conflicts with POSIX newline meaning, deprecated in
        # favor of %N
        per = pd.Period("2000-1-1 12:34:12.123456789", freq="ns")
        msg = "The %n directive in Period.strftime is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            res = per.strftime("%Y-%m-%d %H:%M:%S.%n")
        assert res == "2000-01-01 12:34:12.123456789"

    def test_strftime_default_format_no_warning(self):
        # GH#65432 the default format (fmt=None) for ns frequency must
        # not raise the %n deprecation warning
        per = pd.Period("2000-1-1 12:34:12.123456789", freq="ns")
        with tm.assert_produces_warning(None):
            res = str(per)
        assert res == "2000-01-01 12:34:12.123456789"

    @pytest.mark.parametrize("fmt", ["%Y-Q%Q", "%Q", "%E", "%Y%"])
    def test_strftime_invalid_format(self, fmt):
        # GH#53562 - unknown directives previously crashed on Windows via
        # MSVCRT's invalid-parameter handler; now raise ValueError.
        per = pd.Period("2023-Q2")
        with pytest.raises(ValueError, match="Invalid format string"):
            per.strftime(fmt)

    @pytest.mark.parametrize(
        "locale_str",
        [
            # installed as ISO8859-1 and gb2312 by the locale CI jobs
            "it_IT",
            "zh_CN",
            "sk_SK.ISO8859-2",
        ],
    )
    def test_strftime_non_utf8_locale(self, locale_str):
        # GH#46319, GH#46468, GH#47009 strftime output and format are
        # encoded in the current locale, not utf-8
        if not tm.can_set_locale(locale_str, locale.LC_ALL):
            pytest.skip(f"Locale '{locale_str}' cannot be set on host.")

        fmt = "%b %p é"
        with tm.set_locale(locale_str, locale.LC_ALL):
            expected = datetime(2022, 5, 11, 13).strftime(fmt)
            per = pd.Period("2022-05-11 13:00", freq="h")
            assert per.strftime(fmt) == expected

            pi = pd.period_range("2022-05-11 13:00", periods=2, freq="h")
            tm.assert_index_equal(pi.strftime(fmt), pd.Index([expected, expected]))


class TestPeriodProperties:
    """Test properties such as year, month, weekday, etc...."""

    @pytest.mark.parametrize(
        "old_attr, new_attr",
        [
            ("dayofweek", "day_of_week"),
            ("dayofyear", "day_of_year"),
            ("daysinmonth", "days_in_month"),
        ],
    )
    def test_deprecated_day_attrs(self, old_attr, new_attr):
        # GH#46768
        per = pd.Period("2020-03-14")
        msg = f"Period.{old_attr} is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            old_val = getattr(per, old_attr)
        assert old_val == getattr(per, new_attr)

    @pytest.mark.parametrize("freq", ["Y", "M", "D", "h"])
    def test_is_leap_year(self, freq):
        # GH 13727
        p = pd.Period("2000-01-01 00:00:00", freq=freq)
        assert p.is_leap_year
        assert isinstance(p.is_leap_year, bool)

        p = pd.Period("1999-01-01 00:00:00", freq=freq)
        assert not p.is_leap_year

        p = pd.Period("2004-01-01 00:00:00", freq=freq)
        assert p.is_leap_year

        p = pd.Period("2100-01-01 00:00:00", freq=freq)
        assert not p.is_leap_year

    def test_quarterly_negative_ordinals(self):
        p = pd.Period(ordinal=-1, freq="Q-DEC")
        assert p.year == 1969
        assert p.quarter == 4
        assert isinstance(p, pd.Period)

        p = pd.Period(ordinal=-2, freq="Q-DEC")
        assert p.year == 1969
        assert p.quarter == 3
        assert isinstance(p, pd.Period)

        p = pd.Period(ordinal=-2, freq="M")
        assert p.year == 1969
        assert p.month == 11
        assert isinstance(p, pd.Period)

    def test_freq_str(self):
        i1 = pd.Period("1982", freq="Min")
        assert i1.freq == pd.offsets.Minute()
        assert i1.freqstr == "min"

    @pytest.mark.filterwarnings(
        "ignore:Period with BDay freq is deprecated:FutureWarning"
    )
    def test_period_deprecated_freq(self):
        cases = {
            "M": ["MTH", "MONTH", "MONTHLY", "Mth", "month", "monthly"],
            "B": ["BUS", "BUSINESS", "BUSINESSLY", "WEEKDAY", "bus"],
            "D": ["DAY", "DLY", "DAILY", "Day", "Dly", "Daily"],
            "h": ["HR", "HOUR", "HRLY", "HOURLY", "hr", "Hour", "HRly"],
            "min": ["minute", "MINUTE", "MINUTELY", "minutely"],
            "s": ["sec", "SEC", "SECOND", "SECONDLY", "second"],
            "ms": ["MILLISECOND", "MILLISECONDLY", "millisecond"],
            "us": ["MICROSECOND", "MICROSECONDLY", "microsecond"],
            "ns": ["NANOSECOND", "NANOSECONDLY", "nanosecond"],
        }

        msg = INVALID_FREQ_ERR_MSG
        for exp, freqs in cases.items():
            for freq in freqs:
                with pytest.raises(ValueError, match=msg):
                    pd.Period("2016-03-01 09:00", freq=freq)
                with pytest.raises(ValueError, match=msg):
                    pd.Period(ordinal=1, freq=freq)

            # check supported freq-aliases still works
            p1 = pd.Period("2016-03-01 09:00", freq=exp)
            p2 = pd.Period(ordinal=1, freq=exp)
            assert isinstance(p1, pd.Period)
            assert isinstance(p2, pd.Period)

    @staticmethod
    def _period_constructor(bound, offset):
        return pd.Period(
            year=bound.year,
            month=bound.month,
            day=bound.day,
            hour=bound.hour,
            minute=bound.minute,
            second=bound.second + offset,
            freq="us",
        )

    @pytest.mark.parametrize(
        "bound, offset", [(pd.Timestamp.min, -1), (pd.Timestamp.max, 1)]
    )
    @pytest.mark.parametrize("period_property", ["start_time", "end_time"])
    def test_outer_bounds_start_and_end_time(self, bound, offset, period_property):
        # GH #13346
        period = TestPeriodProperties._period_constructor(bound, offset)
        # post-GH#63760 this no longer raises OutOfBoundsDatetime
        getattr(period, period_property)

        dtype = pd.PeriodDtype("ms")
        per = pd.Period._from_ordinal(bound.value, dtype=dtype)

        if period_property == "end_time" and offset == 1:
            err = OverflowError
            msg = "value too large"
        else:
            err = OutOfBoundsDatetime
            msg = "Out of bounds microsecond"
        # But if we do the same thing with a much-more-remote date, we still
        #  raise OutOfBoundsDatetime (as opposed to silently giving a wrong result)
        with pytest.raises(err, match=msg):
            getattr(per, period_property)

    @pytest.mark.parametrize(
        "bound, offset", [(pd.Timestamp.min, -1), (pd.Timestamp.max, 1)]
    )
    @pytest.mark.parametrize("period_property", ["start_time", "end_time"])
    def test_inner_bounds_start_and_end_time(self, bound, offset, period_property):
        # GH #13346
        period = TestPeriodProperties._period_constructor(bound, -offset)
        expected = period.to_timestamp().round(freq="s")
        assert getattr(period, period_property).round(freq="s") == expected
        expected = (bound - offset * pd.Timedelta(1, unit="s")).floor("s")
        assert getattr(period, period_property).floor("s") == expected

    def test_start_time(self):
        freq_lst = ["Y", "Q", "M", "D", "h", "min", "s"]
        xp = datetime(2012, 1, 1)
        for f in freq_lst:
            p = pd.Period("2012", freq=f)
            assert p.start_time == xp
        with tm.assert_produces_warning(FutureWarning, match=bday_msg):
            assert pd.Period("2012", freq="B").start_time == datetime(2012, 1, 2)
        assert pd.Period("2012", freq="W").start_time == datetime(2011, 12, 26)

    def test_end_time(self):
        p = pd.Period("2012", freq="Y")

        exp = pd.Timestamp(2012, 12, 31, 23, 59, 59, 999999)
        assert p.end_time == exp

        p = pd.Period("2012", freq="Q")
        exp = pd.Timestamp(2012, 3, 31, 23, 59, 59, 999999)
        assert p.end_time == exp

        p = pd.Period("2012", freq="M")
        exp = pd.Timestamp(2012, 1, 31, 23, 59, 59, 999999)
        assert p.end_time == exp

        p = pd.Period("2012", freq="D")
        exp = pd.Timestamp(2012, 1, 1, 23, 59, 59, 999999)
        assert p.end_time == exp

        p = pd.Period("2012", freq="h")
        exp = pd.Timestamp(2012, 1, 1, 0, 59, 59, 999999)
        assert p.end_time == exp

        with tm.assert_produces_warning(FutureWarning, match=bday_msg):
            p = pd.Period("2012", freq="B")
            exp = pd.Timestamp(2012, 1, 2, 23, 59, 59, 999999)
            assert p.end_time == exp

        p = pd.Period("2012", freq="W")
        exp = pd.Timestamp(2012, 1, 1, 23, 59, 59, 999999)
        assert p.end_time == exp

        # Test for GH 11738
        p = pd.Period("2012", freq="15D")
        exp = pd.Timestamp(2012, 1, 15, 23, 59, 59, 999999)
        assert p.end_time == exp

        p = pd.Period("2012", freq="1D1h")
        exp = pd.Timestamp(2012, 1, 2, 0, 59, 59, 999999)
        assert p.end_time == exp

        p = pd.Period("2012", freq="1h1D")
        exp = pd.Timestamp(2012, 1, 2, 0, 59, 59, 999999)
        assert p.end_time == exp

    def test_end_time_business_friday(self):
        # GH#34449
        with tm.assert_produces_warning(FutureWarning, match=bday_msg):
            per = pd.Period("1990-01-05", "B")
            result = per.end_time

        expected = pd.Timestamp("1990-01-06") - pd.Timedelta(1, unit="us")
        assert result == expected

    def test_anchor_week_end_time(self):
        p = pd.Period("2013-1-1", "W-SAT")
        exp = pd.Timestamp(2013, 1, 5, 23, 59, 59, 999999)
        assert p.end_time == exp

    def test_properties_annually(self):
        # Test properties on Periods with annually frequency.
        a_date = pd.Period(freq="Y", year=2007)
        assert a_date.year == 2007

    def test_properties_quarterly(self):
        # Test properties on Periods with daily frequency.
        qedec_date = pd.Period(freq="Q-DEC", year=2007, quarter=1)
        qejan_date = pd.Period(freq="Q-JAN", year=2007, quarter=1)
        qejun_date = pd.Period(freq="Q-JUN", year=2007, quarter=1)
        for x in range(3):
            for qd in (qedec_date, qejan_date, qejun_date):
                assert (qd + x).qyear == 2007
                assert (qd + x).quarter == x + 1

    def test_properties_monthly(self):
        # Test properties on Periods with daily frequency.
        m_date = pd.Period(freq="M", year=2007, month=1)
        for x in range(11):
            m_ival_x = m_date + x
            assert m_ival_x.year == 2007
            if 1 <= x + 1 <= 3:
                assert m_ival_x.quarter == 1
            elif 4 <= x + 1 <= 6:
                assert m_ival_x.quarter == 2
            elif 7 <= x + 1 <= 9:
                assert m_ival_x.quarter == 3
            elif 10 <= x + 1 <= 12:
                assert m_ival_x.quarter == 4
            assert m_ival_x.month == x + 1

    def test_properties_weekly(self):
        # Test properties on Periods with daily frequency.
        w_date = pd.Period(freq="W", year=2007, month=1, day=7)
        assert w_date.year == 2007
        assert w_date.quarter == 1
        assert w_date.month == 1
        assert w_date.week == 1
        assert (w_date - 1).week == 52
        assert w_date.days_in_month == 31
        assert pd.Period(freq="W", year=2012, month=2, day=1).days_in_month == 29

    def test_properties_weekly_legacy(self):
        # Test properties on Periods with daily frequency.
        w_date = pd.Period(freq="W", year=2007, month=1, day=7)
        assert w_date.year == 2007
        assert w_date.quarter == 1
        assert w_date.month == 1
        assert w_date.week == 1
        assert (w_date - 1).week == 52
        assert w_date.days_in_month == 31

        exp = pd.Period(freq="W", year=2012, month=2, day=1)
        assert exp.days_in_month == 29

        msg = INVALID_FREQ_ERR_MSG
        with pytest.raises(ValueError, match=msg):
            pd.Period(freq="WK", year=2007, month=1, day=7)

    def test_properties_daily(self):
        # Test properties on Periods with daily frequency.
        with tm.assert_produces_warning(FutureWarning, match=bday_msg):
            b_date = pd.Period(freq="B", year=2007, month=1, day=1)
        assert b_date.year == 2007
        assert b_date.quarter == 1
        assert b_date.month == 1
        assert b_date.day == 1
        assert b_date.day_of_week == 0
        assert b_date.day_of_year == 1
        assert b_date.days_in_month == 31
        with tm.assert_produces_warning(FutureWarning, match=bday_msg):
            assert pd.Period(freq="B", year=2012, month=2, day=1).days_in_month == 29

        d_date = pd.Period(freq="D", year=2007, month=1, day=1)

        assert d_date.year == 2007
        assert d_date.quarter == 1
        assert d_date.month == 1
        assert d_date.day == 1
        assert d_date.day_of_week == 0
        assert d_date.day_of_year == 1
        assert d_date.days_in_month == 31
        assert pd.Period(freq="D", year=2012, month=2, day=1).days_in_month == 29

    def test_properties_hourly(self):
        # Test properties on Periods with hourly frequency.
        h_date1 = pd.Period(freq="h", year=2007, month=1, day=1, hour=0)
        h_date2 = pd.Period(freq="2h", year=2007, month=1, day=1, hour=0)

        for h_date in [h_date1, h_date2]:
            assert h_date.year == 2007
            assert h_date.quarter == 1
            assert h_date.month == 1
            assert h_date.day == 1
            assert h_date.day_of_week == 0
            assert h_date.day_of_year == 1
            assert h_date.hour == 0
            assert h_date.days_in_month == 31
            assert (
                pd.Period(freq="h", year=2012, month=2, day=1, hour=0).days_in_month
                == 29
            )

    def test_properties_minutely(self):
        # Test properties on Periods with minutely frequency.
        t_date = pd.Period(freq="Min", year=2007, month=1, day=1, hour=0, minute=0)
        assert t_date.quarter == 1
        assert t_date.month == 1
        assert t_date.day == 1
        assert t_date.day_of_week == 0
        assert t_date.day_of_year == 1
        assert t_date.hour == 0
        assert t_date.minute == 0
        assert t_date.days_in_month == 31
        assert (
            pd.Period(
                freq="D", year=2012, month=2, day=1, hour=0, minute=0
            ).days_in_month
            == 29
        )

    def test_properties_secondly(self):
        # Test properties on Periods with secondly frequency.
        s_date = pd.Period(
            freq="Min", year=2007, month=1, day=1, hour=0, minute=0, second=0
        )
        assert s_date.year == 2007
        assert s_date.quarter == 1
        assert s_date.month == 1
        assert s_date.day == 1
        assert s_date.day_of_week == 0
        assert s_date.day_of_year == 1
        assert s_date.hour == 0
        assert s_date.minute == 0
        assert s_date.second == 0
        assert s_date.days_in_month == 31
        assert (
            pd.Period(
                freq="Min", year=2012, month=2, day=1, hour=0, minute=0, second=0
            ).days_in_month
            == 29
        )


class TestPeriodComparisons:
    def test_sort_periods(self):
        jan = pd.Period("2000-01", "M")
        feb = pd.Period("2000-02", "M")
        mar = pd.Period("2000-03", "M")
        periods = [mar, jan, feb]
        correctPeriods = [jan, feb, mar]
        assert sorted(periods) == correctPeriods


def test_period_immutable():
    # see gh-17116
    msg = "not writable"

    per = pd.Period("2014Q1")
    with pytest.raises(AttributeError, match=msg):
        per.ordinal = 14

    freq = per.freq
    with pytest.raises(AttributeError, match=msg):
        per.freq = 2 * freq


def test_small_year_parsing():
    per1 = pd.Period("0001-01-07", "D")
    assert per1.year == 1
    assert per1.day == 7


@pytest.mark.parametrize(
    "freq, expected",
    [
        ("Y", "0020"),
        ("Q", "0020Q1"),
        ("M", "0020-01"),
        ("W", "0019-12-30/0020-01-05"),
        ("D", "0020-01-01"),
        ("h", "0020-01-01 00:00"),
        ("s", "0020-01-01 00:00:00"),
        ("us", "0020-01-01 00:00:00.000000"),
    ],
)
def test_default_format_year_lt_1000(freq, expected):
    # GH#58179
    per = pd.Period("0020-01-01", freq=freq)
    assert str(per) == expected
    assert per.strftime(None) == expected


def test_strftime_fiscal_year_lt_1000():
    # GH#58179
    per = pd.Period("0020Q1", freq="Q")
    assert per.strftime("%F-Q%q") == "0020-Q1"


@pytest.mark.parametrize(
    "freq, fmt, expected",
    [
        ("D", "%d/%m/%Y", "18/08/0064"),
        ("D", "%Y%%Y", "0064%Y"),
        ("D", "%%q", "%q"),
        # %Y is the calendar year, %F the fiscal year
        ("Q-JUN", "%Y %F", "0064 0065"),
    ],
)
def test_strftime_year_lt_1000(freq, fmt, expected):
    # GH#48746
    per = pd.Period("0064-08-18", freq=freq)
    assert per.strftime(fmt) == expected


def test_strftime_escaped_n_no_warning():
    # GH#48746 a literal "%%n" is not the deprecated %n directive
    per = pd.Period("2020-01-01", freq="D")
    with tm.assert_produces_warning(None):
        assert per.strftime("%%n") == "%n"
        result = pd.PeriodIndex([per]).strftime("%Y%%n")
    tm.assert_index_equal(result, pd.Index(["2020%n"]))


def test_strftime_all_nat_skips_format_validation():
    # GH#48746 the format is only validated once a non-NaT element is formatted
    result = pd.PeriodIndex([pd.NaT], freq="D").strftime("%Q")
    assert len(result) == 1
    assert result.isna().all()
    with pytest.raises(ValueError, match="Invalid format string"):
        pd.PeriodIndex(["2020-01-01"], freq="D").strftime("%Q")


def test_strftime_fmt_keyword_deprecated():
    # GH#72542
    per = pd.Period("2020-01-01", freq="D")
    msg = "The 'fmt' keyword in Period.strftime is deprecated"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        assert per.strftime(fmt="%Y") == "2020"
    assert per.strftime(format="%Y") == "2020"
    assert per.strftime(format=None) == "2020-01-01"

    with pytest.raises(TypeError, match="Cannot pass both 'format' and 'fmt'"):
        per.strftime("%Y", fmt="%Y")
    with pytest.raises(TypeError, match="missing required argument: 'format'"):
        per.strftime()


def test_negone_ordinals():
    freqs = ["Y", "M", "Q", "D", "h", "min", "s"]

    period = pd.Period(ordinal=-1, freq="D")
    for freq in freqs:
        repr(period.asfreq(freq))

    for freq in freqs:
        period = pd.Period(ordinal=-1, freq=freq)
        repr(period)
        assert period.year == 1969

    with tm.assert_produces_warning(FutureWarning, match=bday_msg):
        period = pd.Period(ordinal=-1, freq="B")
    repr(period)
    period = pd.Period(ordinal=-1, freq="W")
    repr(period)


def test_period_np_str():
    # GH#48974 np.str_ should not break Period construction
    result = pd.Period(np.str_("2023-01"), freq="M")
    expected = pd.Period("2023-01", freq="M")
    assert result == expected


@pytest.mark.parametrize("value", [2000, np.int64(2000), np.uint16(2000)])
def test_period_int_deprecated(value):
    # GH#64227 an integer is currently read as a calendar year; in a future
    #  version it will be read as an ordinal, matching PeriodArray
    msg = "Passing an integer to Period is deprecated"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = pd.Period(value, freq="D")
    assert result == pd.Period("2000", freq="D")

    # the two unambiguous spellings are unaffected
    with tm.assert_produces_warning(None):
        assert pd.Period("2000", freq="D") == result
        assert pd.Period(ordinal=2000, freq="D").ordinal == 2000


def test_period_int_nat_sentinel_not_deprecated():
    # GH#64227 iNaT means NaT under both the old and new interpretations
    with tm.assert_produces_warning(None):
        assert pd.Period(iNaT, freq="D") is pd.NaT

    result = pd.Period(np.str_("2023"), freq="Y")
    expected = pd.Period("2023", freq="Y")
    assert result == expected


def test_period_quarterly_string_no_deprecation_warning():
    # GH#50907 Period is the recommended replacement for quarterly-string
    # parsing in Timestamp, so it must not emit the deprecation warning
    with tm.assert_produces_warning(None):
        per = pd.Period("2014Q2")
    assert per == pd.Period(year=2014, quarter=2, freq="Q-DEC")

    with tm.assert_produces_warning(None):
        per = pd.Period("2014Q2", freq="Q-FEB")
    assert per == pd.Period(year=2014, quarter=2, freq="Q-FEB")
