"""
Tests for Timestamp parsing, aimed at pandas/_libs/tslibs/parsing.pyx
"""

from datetime import (
    UTC,
    datetime,
)
import locale
import re

from dateutil.parser import parse as du_parse
from dateutil.tz import tzoffset
import numpy as np
import pytest

from pandas._libs.tslibs import (
    parsing,
    strptime,
)
from pandas._libs.tslibs.parsing import parse_datetime_string_with_reso
from pandas.compat import (
    ISMUSL,
    WASM,
    is_platform_windows,
)
from pandas.errors import (
    OutOfBoundsDatetime,
    Pandas4Warning,
)

# Usually we wouldn't want this import in this test file (which is targeted at
#  tslibs.parsing), but it is convenient to test the Timestamp constructor at
#  the same time as the other parsing functions.
import pandas as pd
import pandas._testing as tm


@pytest.mark.skipif(WASM, reason="tzset is not available on WASM")
@pytest.mark.skipif(
    is_platform_windows() or ISMUSL,
    reason="TZ setting incorrect on Windows and MUSL Linux",
)
def test_parsing_tzlocal_deprecated():
    # GH#50791
    msg = "|".join(
        [
            r"Parsing 'EST' as tzlocal \(dependent on system timezone\) "
            r"is no longer supported\. "
            "Pass the 'tz' keyword or call tz_localize after construction instead",
            ".*included an unrecognized timezone",
        ]
    )
    dtstr = "Jan 15 2004 03:00 EST"

    with tm.set_timezone("America/New_York"):
        with pytest.raises(ValueError, match=msg):
            parse_datetime_string_with_reso(dtstr)

        with pytest.raises(ValueError, match=msg):
            parsing.py_parse_datetime_string(dtstr)

        with pytest.raises(ValueError, match=msg):
            pd.Timestamp(dtstr)


@pytest.mark.skipif(
    is_platform_windows() or WASM,
    reason="requires a working tzset to set the system timezone",
)
@pytest.mark.parametrize("tzname", ["UTC", "GMT", "Z", "z"])
@pytest.mark.parametrize(
    "system_tz", ["America/New_York", "Europe/London", "Africa/Abidjan"]
)
def test_parsing_utc_tzname_not_tzlocal(tzname, system_tz):
    # GH#66827 these all denote a zero offset regardless of the system
    #  timezone, so they must parse the same way even when they happen to
    #  match time.tzname (e.g. "GMT" under Europe/London or Africa/Abidjan)
    dtstr = f"Jan 15 2004 03:00 {tzname}"
    expected = pd.Timestamp("2004-01-15 03:00", tz="UTC")

    with tm.set_timezone(system_tz):
        result = pd.Timestamp(dtstr)
        assert result == expected
        # stdlib utc, not dateutil's tzutc(), matching the ISO-8601 and
        #  strptime paths
        assert result.tzinfo is UTC

        assert parsing.py_parse_datetime_string(dtstr) == expected

        parsed, _ = parse_datetime_string_with_reso(dtstr)
        assert parsed == expected
        assert parsed.tzinfo is UTC


def test_parse_datetime_string_with_reso():
    # GH#50907
    with tm.assert_produces_warning(
        Pandas4Warning, match="quarterly string is deprecated"
    ):
        (parsed, reso) = parse_datetime_string_with_reso("4Q1984")
    with tm.assert_produces_warning(
        Pandas4Warning, match="quarterly string is deprecated"
    ):
        (parsed_lower, reso_lower) = parse_datetime_string_with_reso("4q1984")

    assert reso == reso_lower
    assert parsed == parsed_lower


def test_parse_datetime_string_with_reso_nanosecond_reso():
    # GH#46811
    parsed, reso = parse_datetime_string_with_reso("2022-04-20 09:19:19.123456789")
    assert reso == "nanosecond"


@pytest.mark.parametrize(
    "date_str, expected, expected_reso",
    [
        ("Jan 5, 2020", datetime(2020, 1, 5), "day"),
        ("5th January 2020", datetime(2020, 1, 5), "day"),
        ("Thu Sep 25 10:36:28 2003", datetime(2003, 9, 25, 10, 36, 28), "second"),
        ("5 January 2020 10:00 PM", datetime(2020, 1, 5, 22), "minute"),
        ("Jan 5 2020 12:30 am", datetime(2020, 1, 5, 0, 30), "minute"),
        (
            "Jan 5 2020 10:00:00.123",
            datetime(2020, 1, 5, 10, 0, 0, 123000),
            "millisecond",
        ),
        (
            "Wed, 01 Jan 2020 10:00:00 +0000",
            datetime(2020, 1, 1, 10, tzinfo=UTC),
            "second",
        ),
        (
            "Jan 5 2020 10:00 +05:30",
            datetime(2020, 1, 5, 10, tzinfo=tzoffset(None, 19800)),
            "minute",
        ),
        ("01-Jan-2012", datetime(2012, 1, 1), "day"),
        ("1/13/2000 09:30", datetime(2000, 1, 13, 9, 30), "minute"),
        ("1.13.2000 9:30 PM", datetime(2000, 1, 13, 21, 30), "minute"),
        ("2005/11/09 10:15:32", datetime(2005, 11, 9, 10, 15, 32), "second"),
        ("20010101 12", datetime(2001, 1, 1, 12), "hour"),
        ("201710290300", datetime(2017, 10, 29, 3), "minute"),
        ("1 2005", datetime(2005, 1, 1), "month"),
    ],
)
def test_parse_datetime_string_with_reso_without_dateutil(
    date_str, expected, expected_reso
):
    # GH#65381
    parsed, reso = parse_datetime_string_with_reso(date_str)
    assert parsed == expected
    assert parsed.tzinfo == expected.tzinfo
    assert reso == expected_reso


@pytest.mark.parametrize(
    "date_str",
    [
        "Jan 5, 2020",
        "Sat, Jan 4 2020",
        "Thu Sep 25 10:36:28 2003",
        "5 January 2020 10:00 PM",
        "Jan 5 2020 10:00:00.5 UTC",
        "Jan 5 2020 10:00 -0800",
        "05-Jan-2012 10:00 UTC",
        "1/2/2000 09:30",
        "13/1/2000 9:30:15 PM",
        "2005/11/13 10:15",
        "20010101 1234",
        "20171029030015",
        "2005 11",
        # left to dateutil
        "Jan 5 0001",
        "Jan 1th 2020",
        "Jan 3,2020 11:48 PM",
        "Sep 1 08:34:19 1970 10:00",
        "2005/11/09 10:15",
        "20010102",
    ],
)
@pytest.mark.parametrize("dayfirst", [False, True])
@pytest.mark.filterwarnings("ignore::pandas.errors.Pandas4Warning")
def test_strings_match_dateutil(date_str, dayfirst):
    # GH#65381 formats parsed without dateutil must give dateutil's result
    result = parsing.py_parse_datetime_string(date_str, dayfirst=dayfirst)
    expected = du_parse(date_str, default=datetime(1, 1, 1), dayfirst=dayfirst)
    assert result == expected
    assert result.utcoffset() == expected.utcoffset()


def test_parse_without_dateutil_nanoseconds():
    # GH#65381
    result = pd.Timestamp("Jan 5 2020 10:00:00.000000789")
    assert result == pd.Timestamp("2020-01-05 10:00:00.000000789")
    assert result.unit == "ns"


def test_parse_without_dateutil_invalid_day():
    # GH#65381
    msg = (
        "day (is out of range for month|30 must be in range 1..29 for month 2 "
        "in year 2020): Feb 30 2020"
    )
    with pytest.raises(parsing.DateParseError, match=msg):
        parse_datetime_string_with_reso("Feb 30 2020")


@pytest.mark.parametrize(
    "date_str, dayfirst, expected, msg",
    [
        ("Jan 5", False, datetime(1, 1, 5), "relies on dateutil"),
        ("2005-11-09 08H", False, datetime(2005, 11, 9, 8), "relies on dateutil"),
        ("T 1.75 1/3", False, datetime(2003, 1, 1), "relies on dateutil"),
        # 2020-01-01 is a Wednesday
        ("Tue, 01 Jan 2020", False, datetime(2020, 1, 1), "relies on dateutil"),
        ("13/1/2000", False, datetime(2000, 1, 13), "as day-first when dayfirst=False"),
        (
            "13/1/2000 09:30",
            False,
            datetime(2000, 1, 13, 9, 30),
            "as day-first when dayfirst=False",
        ),
        ("1/13/2000", True, datetime(2000, 1, 13), "as month-first when dayfirst=True"),
        ("2000-01-05", True, datetime(2000, 5, 1), "as year-day-month"),
        ("20000105", True, datetime(2000, 5, 1), "as year-day-month"),
    ],
)
def test_parse_deprecated(date_str, dayfirst, expected, msg):
    # GH#65381
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = parsing.py_parse_datetime_string(date_str, dayfirst=dayfirst)
    assert result == expected

    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result, _ = parse_datetime_string_with_reso(date_str, dayfirst=dayfirst)
    assert result == expected


def test_parse_deprecated_time_only():
    # GH#65381
    with tm.assert_produces_warning(Pandas4Warning, match="relies on dateutil"):
        result = pd.Timestamp("10:00")
    assert (result.hour, result.minute) == (10, 0)


@pytest.mark.parametrize(
    "date_str, expected",
    [
        # formats still under discussion in GH#65381
        ("1/2/03", datetime(2003, 1, 2)),
        ("13/1/03", datetime(2003, 1, 13)),
        ("Jan 5 20 10:00", datetime(2020, 1, 5, 10)),
        ("5th of January 2020", datetime(2020, 1, 5)),
        ("Jan 5, 2020 10:00 p.m.", datetime(2020, 1, 5, 22)),
        ("Jan 3,2020", datetime(2020, 1, 3)),
    ],
)
def test_parse_undecided_formats_do_not_warn(date_str, expected):
    # GH#65381
    with tm.assert_produces_warning(None):
        result = parsing.py_parse_datetime_string(date_str)
    assert result == expected


@pytest.mark.parametrize(
    "date_string, nanosecond",
    [
        ("january 1, 2016 02:03:04.12345689", 890),
        ("Jan 1 2016 02:03:04.123456789", 789),
        ("Jan 1 2016 02:03:04,123456789", 789),
        ("Jan 1 2016 02:03:04.1234567891", 789),
        ("Jan 1 2016 02:03:04.123456000", 0),
        ("Jan 1 2016 020304.123456789", 789),
        ("january 1, 2016 2h03m04.12345678", 780),
        ("Jan 1 2016 2h 3.7654321m 4.123456789s", 789),
    ],
)
@pytest.mark.filterwarnings("ignore::pandas.errors.Pandas4Warning")
def test_non_iso_string_keeps_nanoseconds(date_string, nanosecond):
    # GH#64252
    expected = pd.Timestamp("2016-01-01 02:03:04.123456").as_unit("ns")
    expected += pd.Timedelta(nanosecond)

    result = pd.Timestamp(date_string)
    assert result == expected
    assert result.unit == "ns"

    result = pd.to_datetime([date_string])
    tm.assert_index_equal(result, pd.DatetimeIndex([expected]))

    parsed, reso = parse_datetime_string_with_reso(date_string)
    assert parsed == expected
    assert reso == "nanosecond"

    assert pd.Period(date_string) == pd.Period(expected, freq="ns")


@pytest.mark.parametrize("second, micros", [("4", 0), ("4.5", 500000)])
@pytest.mark.parametrize("fraction", ["1234567", "0000001", "5000001"])
@pytest.mark.parametrize("label", ["m", "M", " minutes"])
@pytest.mark.filterwarnings("ignore::pandas.errors.Pandas4Warning")
def test_non_iso_string_fractional_minute(second, micros, fraction, label):
    # GH#64252 digits of the minute are not nanoseconds
    result = pd.Timestamp(f"Jan 1 2016 2h 3.{fraction}{label} {second}s")
    assert result == datetime(2016, 1, 1, 2, 3, 4, micros)
    assert result.unit == "us"


@pytest.mark.filterwarnings("ignore::pandas.errors.Pandas4Warning")
def test_non_iso_string_fractional_hour():
    # GH#64252 digits of the hour are not nanoseconds
    result = pd.Timestamp("Jan 1 2016 2.0000001h 4s")
    assert result == datetime(2016, 1, 1, 2, 0, 4)
    assert result.unit == "us"


@pytest.mark.filterwarnings("ignore::pandas.errors.Pandas4Warning")
def test_non_iso_string_nanoseconds_before_month_name():
    # GH#64252 the "M" of the month is not a minute label
    result = pd.Timestamp("02:03:04.123456789 March 1 2016")
    assert result == pd.Timestamp("2016-03-01 02:03:04.123456789")


def test_non_iso_string_nanoseconds_to_microsecond_dtype():
    # GH#64252 same as with an ISO 8601 string
    ser = pd.Series(["Jan 1 2016 02:03:04.123456789"])
    with pytest.raises(ValueError, match="Cannot losslessly convert units"):
        ser.astype("M8[us]")


@pytest.mark.parametrize("offset", ["", "+00:00"])
def test_non_iso_string_nanosecond_lower_bound(offset):
    # GH#64252 the bound rounded down to microseconds is out of bounds
    date_string = f"Sep 21 1677 00:12:43.145224193{offset}"
    expected = pd.Timestamp.min.tz_localize(UTC if offset else None)

    assert pd.Timestamp(date_string) == expected
    parsed, reso = parse_datetime_string_with_reso(date_string)
    assert parsed == expected
    assert reso == "nanosecond"


def test_non_iso_string_nanoseconds_out_of_bounds():
    # GH#64252 same as with an ISO 8601 string
    date_string = "Jan 1 3000 10:00:00.123456789"
    msg = "Out of bounds nanosecond timestamp"
    with pytest.raises(OutOfBoundsDatetime, match=msg):
        pd.Timestamp(date_string)
    with pytest.raises(OutOfBoundsDatetime, match=msg):
        parse_datetime_string_with_reso(date_string)


@pytest.mark.parametrize(
    "fraction, micros", [("123456789", 123456), ("123000000", 123000)]
)
@pytest.mark.filterwarnings("ignore::pandas.errors.Pandas4Warning")
def test_string_without_year_nanoseconds(fraction, micros):
    # GH#64252 the default year is out of bounds for nanoseconds
    expected = datetime(1, 1, 1, 10, 0, 0, micros)
    parsed, reso = parse_datetime_string_with_reso(f"10:00:00.{fraction}")
    assert parsed == expected
    assert reso == "microsecond"

    result = pd.Timestamp(f"Jan 1 10:00:00.{fraction}")
    assert result == expected
    assert result.unit == "us"

    # Timestamp uses the current date for a string with only a time
    result = pd.Timestamp(f"10:00:00.{fraction}")
    assert result.nanosecond == int(fraction[6:])
    assert result.unit == "ns"


def test_non_iso_string_decimal_comma_microsecond_reso():
    # GH#64252
    parsed, reso = parse_datetime_string_with_reso("Jan 1 2016 02:03:04,123456")
    assert parsed == datetime(2016, 1, 1, 2, 3, 4, 123456)
    assert reso == "microsecond"


def test_parse_datetime_string_with_reso_invalid_type():
    # Raise on invalid input, don't just return it
    msg = "Argument 'date_string' has incorrect type (expected str, got tuple)"
    with pytest.raises(TypeError, match=re.escape(msg)):
        parse_datetime_string_with_reso((4, 5))


@pytest.mark.parametrize(
    "dashed,normal", [("1988-Q2", "1988Q2"), ("2Q-1988", "2Q1988")]
)
def test_parse_time_quarter_with_dash(dashed, normal):
    # see gh-9688
    # GH#50907
    with tm.assert_produces_warning(
        Pandas4Warning, match="quarterly string is deprecated"
    ):
        (parsed_dash, reso_dash) = parse_datetime_string_with_reso(dashed)
    with tm.assert_produces_warning(
        Pandas4Warning, match="quarterly string is deprecated"
    ):
        (parsed, reso) = parse_datetime_string_with_reso(normal)

    assert parsed_dash == parsed
    assert reso_dash == reso


@pytest.mark.parametrize("dashed", ["-2Q1992", "2-Q1992", "4-4Q1992"])
def test_parse_time_quarter_with_dash_error(dashed):
    msg = f"Unknown datetime string format, unable to parse: {dashed}"

    with pytest.raises(parsing.DateParseError, match=msg):
        parse_datetime_string_with_reso(dashed)


@pytest.mark.parametrize(
    "date_string,expected",
    [
        ("123.1234", False),
        ("-50000", False),
        ("999", False),
        ("m", False),
        ("T", False),
        ("Mon Sep 16, 2013", True),
        ("2012-01-01", True),
        ("01/01/2012", True),
        ("01012012", True),
        ("0101", True),
        ("1-1", True),
    ],
)
def test_does_not_convert_mixed_integer(date_string, expected):
    assert parsing._does_string_look_like_datetime(date_string) is expected


@pytest.mark.parametrize(
    "date_str,kwargs,msg",
    [
        (
            "2013Q5",
            {},
            (
                "Incorrect quarterly string is given, "
                "quarter must be between 1 and 4: 2013Q5"
            ),
        ),
        # see gh-5418
        (
            "2013Q1",
            {"freq": "INVLD-L-DEC-SAT"},
            ("Unable to retrieve month information from given freq: INVLD-L-DEC-SAT"),
        ),
    ],
)
def test_parsers_quarterly_with_freq_error(date_str, kwargs, msg):
    with pytest.raises(parsing.DateParseError, match=msg):
        parsing.parse_datetime_string_with_reso(date_str, **kwargs)


@pytest.mark.parametrize(
    "date_str,freq,expected",
    [
        ("2013Q2", None, datetime(2013, 4, 1)),
        ("2013Q2", "Y-APR", datetime(2012, 8, 1)),
        ("2013-Q2", "Y-DEC", datetime(2013, 4, 1)),
    ],
)
def test_parsers_quarterly_with_freq(date_str, freq, expected):
    # GH#50907
    with tm.assert_produces_warning(
        Pandas4Warning, match="quarterly string is deprecated"
    ):
        result, _ = parsing.parse_datetime_string_with_reso(date_str, freq=freq)
    assert result == expected


def test_parsers_quarterly_warn_quarter_false():
    # GH#50907 Period opts out of the deprecation, since it is the replacement
    with tm.assert_produces_warning(None):
        result, reso = parsing.parse_datetime_string_with_reso(
            "2013Q2", warn_quarter=False
        )
    assert reso == "quarter"
    assert result == datetime(2013, 4, 1)


@pytest.mark.parametrize(
    "freq,period_freq",
    [
        (None, None),
        ("D", None),
        ("QS-FEB", "Q-FEB"),
        ("QS-OCT", "Q-OCT"),
        ("Y-APR", "Q-APR"),
    ],
)
def test_parsers_quarterly_deprecation_suggests_matching_period(freq, period_freq):
    # GH#50907 the replacement named in the message has to resolve to the value
    # being deprecated; for an anchored freq that is not the calendar quarter
    with tm.assert_produces_warning(
        Pandas4Warning, match="quarterly string is deprecated"
    ) as record:
        parsed, _ = parsing.parse_datetime_string_with_reso("2013Q2", freq=freq)

    if period_freq is None:
        suggested = "pd.Period('2013Q2')"
        expected = pd.Period("2013Q2")
    else:
        suggested = f"pd.Period('2013Q2', freq='{period_freq}')"
        expected = pd.Period("2013Q2", freq=period_freq)

    assert f"Use {suggested}.to_timestamp()" in str(record[0].message)
    assert expected.to_timestamp() == pd.Timestamp(parsed)


@pytest.mark.parametrize(
    "date_str", ["2Q 2005", "2Q-200Y", "2Q-200", "22Q2005", "2Q200.", "6Q-20"]
)
def test_parsers_quarter_invalid(date_str):
    if date_str == "6Q-20":
        msg = (
            "Incorrect quarterly string is given, quarter "
            f"must be between 1 and 4: {date_str}"
        )
    else:
        msg = f"Unknown datetime string format, unable to parse: {date_str}"

    with pytest.raises(ValueError, match=msg):
        parsing.parse_datetime_string_with_reso(date_str)


@pytest.mark.parametrize(
    "date_str",
    [
        "2013,11,04",
        "2013,11, 04",
        "2013, 11,04",
        "2013,11",
        "Nov 14,2013",
        "20131104,5",
        "12,30",
        # the "." is its own token here, so the comma is still folded in
        "Nov .14,2013",
        ".11,04",
        # a preceding label across a space counts only if the number ends the string
        "2013-11-04 10h 12,5 AM",
    ],
)
def test_parsers_decimal_comma_in_date(date_str):
    # GH#17265 a comma between digits is read as a decimal point, so the
    #  fraction used to be dropped silently, e.g. "2013,11,04" -> 2013-04-01
    msg = re.escape(f'Unable to parse "{date_str}"')
    with pytest.raises(ValueError, match=msg):
        parsing.py_parse_datetime_string(date_str)


@pytest.mark.parametrize(
    "date_str,expected",
    [
        # the comma stays punctuation: too few digits before it, or a space after
        ("Nov 4,2013", datetime(2013, 11, 4)),
        ("2013, 11, 04", datetime(2013, 11, 4)),
        ("14 Nov,2013", datetime(2013, 11, 14)),
        # ISO 8601 decimal comma, extended and basic format
        ("2013-11-04 01:02:03,456", datetime(2013, 11, 4, 1, 2, 3, 456000)),
        ("20131104T010203,456", datetime(2013, 11, 4, 1, 2, 3, 456000)),
        ("2013-11-04 01:02,5", datetime(2013, 11, 4, 1, 2, 30)),
        # the digits continue a "Sep.12" token, so the comma ends it
        ("Sep.12,2013", datetime(2013, 9, 12)),
        # a unit label spends the fraction on the unit below it, whether the
        #  label follows the number or precedes it
        ("2013-11-04 12,5h", datetime(2013, 11, 4, 12, 30)),
        ("2013-11-04 10h36,5s", datetime(2013, 11, 4, 10, 0, 36, 500000)),
        ("2013-11-04 10h36,5", datetime(2013, 11, 4, 10, 36, 30)),
        ("2013-11-04 10h\t36,5", datetime(2013, 11, 4, 10, 36, 30)),
        # the trailing "." splits the token, leaving the comma as punctuation
        ("Nov 14,2013.", datetime(2013, 11, 14)),
    ],
)
@pytest.mark.filterwarnings("ignore:Parsing:pandas.errors.Pandas4Warning")
def test_parsers_comma_not_decimal_in_date(date_str, expected):
    # GH#17265
    assert parsing.py_parse_datetime_string(date_str) == expected


@pytest.mark.parametrize(
    "date_str,expected",
    [("201101", datetime(2011, 1, 1, 0, 0)), ("200005", datetime(2000, 5, 1, 0, 0))],
)
def test_parsers_month_freq(date_str, expected):
    result, _ = parsing.parse_datetime_string_with_reso(date_str, freq="ME")
    assert result == expected


@pytest.mark.parametrize(
    "string,fmt",
    [
        ("20111230", "%Y%m%d"),
        ("201112300000", "%Y%m%d%H%M"),
        ("20111230000000", "%Y%m%d%H%M%S"),
        ("20111230T00", "%Y%m%dT%H"),
        ("20111230T0000", "%Y%m%dT%H%M"),
        ("20111230T000000", "%Y%m%dT%H%M%S"),
        ("2011-12-30", "%Y-%m-%d"),
        ("2011", "%Y"),
        ("2011-01", "%Y-%m"),
        ("30-12-2011", "%d-%m-%Y"),
        ("2011-12-30 00:00:00", "%Y-%m-%d %H:%M:%S"),
        ("2011-12-30T00:00:00", "%Y-%m-%dT%H:%M:%S"),
        ("2011-12-30T00:00:00UTC", "%Y-%m-%dT%H:%M:%S%Z"),
        ("2011-12-30T00:00:00GMT", "%Y-%m-%dT%H:%M:%S%Z"),
        ("2011-12-30T00:00:00Z", "%Y-%m-%dT%H:%M:%S%z"),
        ("2011-12-30T00:00:00+9", "%Y-%m-%dT%H:%M:%S%z"),
        ("2011-12-30T00:00:00+09", "%Y-%m-%dT%H:%M:%S%z"),
        ("2011-12-30T00:00:00+090", None),
        ("2011-12-30T00:00:00+0900", "%Y-%m-%dT%H:%M:%S%z"),
        ("2011-12-30T00:00:00-0900", "%Y-%m-%dT%H:%M:%S%z"),
        ("2011-12-30T00:00:00+09:00", "%Y-%m-%dT%H:%M:%S%z"),
        ("2011-12-30T00:00:00+09:000", None),
        ("2011-12-30T00:00:00+9:0", "%Y-%m-%dT%H:%M:%S%z"),
        ("2011-12-30T00:00:00+09:", None),
        ("2011-12-30T00:00:00.000000UTC", "%Y-%m-%dT%H:%M:%S.%f%Z"),
        ("2011-12-30T00:00:00.000000GMT", "%Y-%m-%dT%H:%M:%S.%f%Z"),
        ("2011-12-30T00:00:00.000000Z", "%Y-%m-%dT%H:%M:%S.%f%z"),
        ("2011-12-30T00:00:00.000000+9", "%Y-%m-%dT%H:%M:%S.%f%z"),
        ("2011-12-30T00:00:00.000000+09", "%Y-%m-%dT%H:%M:%S.%f%z"),
        ("2011-12-30T00:00:00.000000+090", None),
        ("2011-12-30T00:00:00.000000+0900", "%Y-%m-%dT%H:%M:%S.%f%z"),
        ("2011-12-30T00:00:00.000000-0900", "%Y-%m-%dT%H:%M:%S.%f%z"),
        ("2011-12-30T00:00:00.000000+09:00", "%Y-%m-%dT%H:%M:%S.%f%z"),
        ("2011-12-30T00:00:00.000000+09:000", None),
        ("2011-12-30T00:00:00.000000+9:0", "%Y-%m-%dT%H:%M:%S.%f%z"),
        ("2011-12-30T00:00:00.000000+09:", None),
        ("2011-12-30 00:00:00.000000", "%Y-%m-%d %H:%M:%S.%f"),
        ("Tue 24 Aug 2021 01:30:48", "%a %d %b %Y %H:%M:%S"),
        ("Tuesday 24 Aug 2021 01:30:48", "%A %d %b %Y %H:%M:%S"),
        ("Tue 24 Aug 2021 01:30:48 AM", "%a %d %b %Y %I:%M:%S %p"),
        ("Tuesday 24 Aug 2021 01:30:48 AM", "%A %d %b %Y %I:%M:%S %p"),
        ("27.03.2003 14:55:00.000", "%d.%m.%Y %H:%M:%S.%f"),  # GH50317
        ("2023-11-09T20:23:46Z", "%Y-%m-%dT%H:%M:%S%z"),  # GH57452
    ],
)
def test_guess_datetime_format_with_parseable_formats(string, fmt):
    with tm.set_locale("C", locale.LC_TIME):
        msg = r"when dayfirst=False \(the default\) was specified"
        with tm.maybe_produces_warning(
            UserWarning, fmt is not None and re.search(r"%d.*%m", fmt), match=msg
        ):
            result = parsing.guess_datetime_format(string)
        assert result == fmt


@pytest.mark.parametrize("tzname", ["UTC", "GMT"])
@pytest.mark.parametrize(
    "template, fmt",
    [
        # RFC 1123 / HTTP date, zone in the last token
        ("Wed, 15 Jan 2020 08:30:00 {tz}", "%a, %d %b %Y %H:%M:%S %Z"),
        # unix `date` / java Date.toString(), zone before the year
        ("Wed Jan 15 08:30:00 {tz} 2020", "%a %b %d %H:%M:%S %Z %Y"),
    ],
)
def test_guess_datetime_format_utc_alias(tzname, template, fmt):
    with tm.set_locale("C", locale.LC_TIME):
        # GH#68193 the "GMT" spelling used to survive as a literal, so to_datetime
        #  silently returned a naive result where Timestamp was tz-aware
        dtstr = template.format(tz=tzname)
        assert parsing.guess_datetime_format(dtstr) == fmt

        # GH#65381 only dateutil parses a zone before the year
        warning = Pandas4Warning if template.endswith("2020") else None
        msg = "relies on dateutil"
        expected = pd.Timestamp("2020-01-15 08:30", tz="UTC")
        with tm.assert_produces_warning(warning, match=msg):
            assert pd.Timestamp(dtstr) == expected
        # the scalar arg shape infers a format too, unlike the Timestamp constructor
        with tm.assert_produces_warning(warning, match=msg):
            assert pd.to_datetime(dtstr) == expected

        with tm.assert_produces_warning(warning, match=msg):
            result = pd.to_datetime([dtstr])
        assert result[0] == expected
        assert result.tz is UTC


@pytest.mark.parametrize("dayfirst,expected", [(True, "%d/%m/%Y"), (False, "%m/%d/%Y")])
def test_guess_datetime_format_with_dayfirst(dayfirst, expected):
    ambiguous_string = "01/01/2011"
    result = parsing.guess_datetime_format(ambiguous_string, dayfirst=dayfirst)
    assert result == expected


@pytest.mark.parametrize(
    "string,fmt",
    [
        ("30/Dec/2011", "%d/%b/%Y"),
        ("30/December/2011", "%d/%B/%Y"),
        ("30/Dec/2011 00:00:00", "%d/%b/%Y %H:%M:%S"),
    ],
)
def test_guess_datetime_format_with_locale_specific_formats(string, fmt):
    with tm.set_locale("C", locale.LC_TIME):
        result = parsing.guess_datetime_format(string)
        assert result == fmt


@pytest.mark.parametrize(
    "invalid_dt",
    [
        "01/2013",
        "12:00:00",
        "1/1/1/1",
        "this_is_not_a_datetime",
        "51a",
        "13/2019",
        "202001",  # YYYYMM isn't ISO8601
        "2020/01",  # YYYY/MM isn't ISO8601 either
        "87156549591102612381000001219H5",
    ],
)
def test_guess_datetime_format_invalid_inputs(invalid_dt):
    # A datetime string must include a year, month and a day for it to be
    # guessable, in addition to being a string that looks like a datetime.
    assert parsing.guess_datetime_format(invalid_dt) is None


@pytest.mark.parametrize("invalid_type_dt", [9, datetime(2011, 1, 1)])
def test_guess_datetime_format_wrong_type_inputs(invalid_type_dt):
    # A datetime string must include a year, month and a day for it to be
    # guessable, in addition to being a string that looks like a datetime.
    with pytest.raises(
        TypeError,
        match=r"^Argument 'dt_str' has incorrect type \(expected str, got .*\)$",
    ):
        parsing.guess_datetime_format(invalid_type_dt)


@pytest.mark.parametrize(
    "string,fmt,dayfirst,warning",
    [
        ("2011-1-1", "%Y-%m-%d", False, None),
        ("2011-1-1", "%Y-%d-%m", True, None),
        ("1/1/2011", "%m/%d/%Y", False, None),
        ("1/1/2011", "%d/%m/%Y", True, None),
        ("30-1-2011", "%d-%m-%Y", False, UserWarning),
        ("30-1-2011", "%d-%m-%Y", True, None),
        ("2011-1-1 0:0:0", "%Y-%m-%d %H:%M:%S", False, None),
        ("2011-1-1 0:0:0", "%Y-%d-%m %H:%M:%S", True, None),
        ("2011-1-3T00:00:0", "%Y-%m-%dT%H:%M:%S", False, None),
        ("2011-1-3T00:00:0", "%Y-%d-%mT%H:%M:%S", True, None),
        ("2011-1-1 00:00:00", "%Y-%m-%d %H:%M:%S", False, None),
        ("2011-1-1 00:00:00", "%Y-%d-%m %H:%M:%S", True, None),
    ],
)
def test_guess_datetime_format_no_padding(string, fmt, dayfirst, warning):
    # see gh-11142
    msg = (
        rf"Parsing dates in {fmt} format when dayfirst=False \(the default\) "
        "was specified. "
        "Pass `dayfirst=True` or specify a format to silence this warning."
    )
    with tm.assert_produces_warning(warning, match=msg):
        result = parsing.guess_datetime_format(string, dayfirst=dayfirst)
    assert result == fmt


def test_try_parse_dates():
    arr = np.array(["5/1/2000", "6/1/2000", "7/1/2000"], dtype=object)
    result = parsing.try_parse_dates(arr, parser=lambda x: du_parse(x, dayfirst=True))

    expected = np.array([du_parse(d, dayfirst=True) for d in arr])
    tm.assert_numpy_array_equal(result, expected)


def test_parse_datetime_string_with_reso_check_instance_type_raise_exception():
    # issue 20684
    msg = "Argument 'date_string' has incorrect type (expected str, got tuple)"
    with pytest.raises(TypeError, match=re.escape(msg)):
        parse_datetime_string_with_reso((1, 2, 3))

    result = parse_datetime_string_with_reso("2019")
    expected = (datetime(2019, 1, 1), "year")
    assert result == expected


@pytest.mark.parametrize(
    "fmt,expected",
    [
        ("%Y %m %d %H:%M:%S", True),
        ("%Y/%m/%d %H:%M:%S", True),
        (r"%Y\%m\%d %H:%M:%S", True),
        ("%Y-%m-%d %H:%M:%S", True),
        ("%Y.%m.%d %H:%M:%S", True),
        ("%Y%m%d %H:%M:%S", True),
        ("%Y-%m-%dT%H:%M:%S", True),
        ("%Y-%m-%dT%H:%M:%S%z", True),
        ("%Y-%m-%dT%H:%M:%S%Z", False),
        ("%Y-%m-%dT%H:%M:%S.%f", True),
        ("%Y-%m-%dT%H:%M:%S.%f%z", True),
        ("%Y-%m-%dT%H:%M:%S.%f%Z", False),
        ("%Y%m%d", True),
        ("%Y%m", False),
        ("%Y", True),
        ("%Y-%m-%d", True),
        ("%Y-%m", True),
    ],
)
def test_is_iso_format(fmt, expected):
    # see gh-41047
    result = strptime.format_is_iso(fmt)
    assert result == expected


@pytest.mark.parametrize(
    "input",
    [
        "2018-01-01T00:00:00.123456789",
        "2018-01-01T00:00:00.123456",
        "2018-01-01T00:00:00.123",
    ],
)
def test_guess_datetime_format_f(input):
    # https://github.com/pandas-dev/pandas/issues/49043
    result = parsing.guess_datetime_format(input)
    expected = "%Y-%m-%dT%H:%M:%S.%f"
    assert result == expected


def _helper_delimited_date(call, date_string, **kwargs):
    msg, result = None, None
    try:
        result = call(date_string, **kwargs)
    except ValueError as err:
        msg = str(err)
    return msg, result


@pytest.mark.parametrize("input", ["21-01-01", "01-01-21"])
@pytest.mark.parametrize("dayfirst", [True, False])
def test_parse_datetime_string_with_reso_dayfirst(dayfirst, input):
    with pd.option_context("display.date_dayfirst", dayfirst):
        except_out_dateutil, result = _helper_delimited_date(
            parsing.parse_datetime_string_with_reso, input
        )

        except_in_dateutil, expected = _helper_delimited_date(
            du_parse,
            input,
            default=datetime(1, 1, 1),
            dayfirst=dayfirst,
            yearfirst=False,
        )
        assert except_out_dateutil == except_in_dateutil
        assert result[0] == expected


@pytest.mark.parametrize("input", ["21-01-01", "01-01-21"])
@pytest.mark.parametrize("yearfirst", [True, False])
def test_parse_datetime_string_with_reso_yearfirst(yearfirst, input):
    with pd.option_context("display.date_yearfirst", yearfirst):
        except_out_dateutil, result = _helper_delimited_date(
            parsing.parse_datetime_string_with_reso, input
        )
        except_in_dateutil, expected = _helper_delimited_date(
            du_parse,
            input,
            default=datetime(1, 1, 1),
            dayfirst=False,
            yearfirst=yearfirst,
        )
        assert except_out_dateutil == except_in_dateutil
        assert result[0] == expected
