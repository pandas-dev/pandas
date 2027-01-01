"""
Parsing functions for datetime and datetime-like strings.
"""
import re
import time
import warnings

from pandas.util._exceptions import find_stack_level

from cpython.datetime cimport (
    datetime,
    datetime_new,
    import_datetime,
    timedelta,
    tzinfo,
)

from datetime import timezone

cimport cython
from cpython.unicode cimport PyUnicode_AsUTF8AndSize
from cython cimport Py_ssize_t
from libc.string cimport strchr

import_datetime()

import numpy as np

cimport numpy as cnp
from numpy cimport int64_t

cnp.import_array()

# dateutil compat

from decimal import InvalidOperation

from dateutil.parser import DEFAULTPARSER
from dateutil.tz import tzoffset

from pandas._config import get_option

from pandas._libs.portable cimport getdigit_ascii
from pandas._libs.tslibs.ccalendar cimport (
    MONTH_TO_CAL_NUM,
    dayofweek,
    get_days_in_month,
)
from pandas._libs.tslibs.dtypes cimport (
    attrname_to_npy_unit,
    npy_unit_to_attrname,
)
from pandas._libs.tslibs.nattype cimport (
    c_NaT as NaT,
    c_nat_strings as nat_strings,
)

from pandas._libs.tslibs.np_datetime import OutOfBoundsDatetime

from pandas._libs.tslibs.np_datetime cimport (
    NPY_DATETIMEUNIT,
    import_pandas_datetime,
    npy_datetimestruct,
    string_to_dts,
)

import_pandas_datetime()

from pandas._libs.tslibs.strptime import array_strptime


cdef extern from "pandas/parser/tokenizer.h":
    double precise_xstrtod(const char *p, char **q, char decimal, char sci,
                           char tsep, int skip_trailing, int *error,
                           int *maybe_int)


# ----------------------------------------------------------------------
# Constants


class DateParseError(ValueError):
    pass


_DEFAULT_DATETIME = datetime(1, 1, 1).replace(hour=0, minute=0,
                                              second=0, microsecond=0)

cdef:
    set _not_datelike_strings = {"a", "A", "m", "M", "p", "P", "t", "T"}

    # _timestamp_units -> units that we round to nanos
    set _timestamp_units = {
        NPY_DATETIMEUNIT.NPY_FR_ns,
        NPY_DATETIMEUNIT.NPY_FR_ps,
        NPY_DATETIMEUNIT.NPY_FR_fs,
        NPY_DATETIMEUNIT.NPY_FR_as,
    }

# ----------------------------------------------------------------------
cdef:
    const char* delimiters = " /-."
    int MAX_DAYS_IN_MONTH = 31, MAX_MONTH = 12


cdef bint _is_delimiter(const char ch):
    return strchr(delimiters, ch) != NULL


cdef int _parse_1digit(const char* s):
    cdef int result = 0
    result += getdigit_ascii(s[0], -10) * 1
    return result


cdef int _parse_2digit(const char* s):
    cdef int result = 0
    result += getdigit_ascii(s[0], -10) * 10
    result += getdigit_ascii(s[1], -100) * 1
    return result


cdef int _parse_4digit(const char* s):
    cdef int result = 0
    result += getdigit_ascii(s[0], -10) * 1000
    result += getdigit_ascii(s[1], -100) * 100
    result += getdigit_ascii(s[2], -1000) * 10
    result += getdigit_ascii(s[3], -10000) * 1
    return result


cdef datetime _parse_delimited_date(
    str date_string,
    bint dayfirst,
    NPY_DATETIMEUNIT* out_bestunit,
    DeprecatedParse* out_deprecated,
):
    """
    Parse special cases of dates: MM/DD/YYYY, DD/MM/YYYY, MM/YYYY.

    At the beginning function tries to parse date in MM/DD/YYYY format, but
    if month > 12 - in DD/MM/YYYY (`dayfirst == False`).
    With `dayfirst == True` function makes an attempt to parse date in
    DD/MM/YYYY, if an attempt is wrong - in DD/MM/YYYY

    For MM/DD/YYYY, DD/MM/YYYY: delimiter can be a space or one of /-.
    For MM/YYYY: delimiter can be a space or one of /-
    If `date_string` can't be converted to date, then function returns
    None, None

    Parameters
    ----------
    date_string : str
    dayfirst : bool
    out_bestunit : NPY_DATETIMEUNIT*
        For specifying identified resolution.
    out_deprecated : DeprecatedParse*
        Set to CONTRADICTS_DAYFIRST if the day/month order goes against dayfirst.

    Returns:
    --------
    datetime or None
    """
    cdef:
        const char* buf
        Py_ssize_t length
        int day = 1, month = 1, year
        bint can_swap = 0, read_dayfirst

    buf = PyUnicode_AsUTF8AndSize(date_string, &length)
    if length == 10 and _is_delimiter(buf[2]) and _is_delimiter(buf[5]):
        # parsing MM?DD?YYYY and DD?MM?YYYY dates
        month = _parse_2digit(buf)
        day = _parse_2digit(buf + 3)
        year = _parse_4digit(buf + 6)
        out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_D
        can_swap = 1
    elif length == 9 and _is_delimiter(buf[1]) and _is_delimiter(buf[4]):
        # parsing M?DD?YYYY and D?MM?YYYY dates
        month = _parse_1digit(buf)
        day = _parse_2digit(buf + 2)
        year = _parse_4digit(buf + 5)
        out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_D
        can_swap = 1
    elif length == 9 and _is_delimiter(buf[2]) and _is_delimiter(buf[4]):
        # parsing MM?D?YYYY and DD?M?YYYY dates
        month = _parse_2digit(buf)
        day = _parse_1digit(buf + 3)
        year = _parse_4digit(buf + 5)
        out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_D
        can_swap = 1
    elif length == 8 and _is_delimiter(buf[1]) and _is_delimiter(buf[3]):
        # parsing M?D?YYYY and D?M?YYYY dates
        month = _parse_1digit(buf)
        day = _parse_1digit(buf + 2)
        year = _parse_4digit(buf + 4)
        out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_D
        can_swap = 1
    elif length == 7 and _is_delimiter(buf[2]):
        # parsing MM?YYYY dates
        if buf[2] == b".":
            # we cannot reliably tell whether e.g. 10.2010 is a float
            # or a date, thus we refuse to parse it here
            return None
        month = _parse_2digit(buf)
        year = _parse_4digit(buf + 3)
        out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_M
    else:
        return None

    if month < 0 or day < 0 or year < 1000:
        # some part is not an integer, so
        # date_string can't be converted to date, above format
        return None

    if 1 <= month <= MAX_DAYS_IN_MONTH and 1 <= day <= MAX_DAYS_IN_MONTH \
            and (month <= MAX_MONTH or day <= MAX_MONTH):
        if can_swap:
            read_dayfirst = month > MAX_MONTH or (day <= MAX_MONTH and dayfirst)
            if read_dayfirst != dayfirst:
                out_deprecated[0] = CONTRADICTS_DAYFIRST
            if read_dayfirst:
                day, month = month, day
        # In Python <= 3.6.0 there is no range checking for invalid dates
        # in C api, thus we call faster C version for 3.6.1 or newer
        return datetime_new(year, month, day, 0, 0, 0, 0, None)

    raise DateParseError(f"Invalid date specified ({month}/{day})")


cdef bint _does_string_look_like_time(str parse_string):
    """
    Checks whether given string is a time: it has to start either from
    H:MM or from HH:MM, and hour and minute values must be valid.

    Parameters
    ----------
    parse_string : str

    Returns:
    --------
    bool
        Whether given string is potentially a time.
    """
    cdef:
        const char* buf
        Py_ssize_t length
        int hour = -1, minute = -1

    buf = PyUnicode_AsUTF8AndSize(parse_string, &length)
    if length >= 4:
        if buf[1] == b":":
            # h:MM format
            hour = getdigit_ascii(buf[0], -1)
            minute = _parse_2digit(buf + 2)
        elif buf[2] == b":":
            # HH:MM format
            hour = _parse_2digit(buf)
            minute = _parse_2digit(buf + 3)

    return 0 <= hour <= 23 and 0 <= minute <= 59


# ----------------------------------------------------------------------
# Common formats parsed without dateutil

cdef dict _month_numbers = {
    name.lower(): num
    for num, names in enumerate(DEFAULTPARSER.info.MONTHS, start=1)
    for name in names
}
# longest first, to avoid backtracking from "Jan" to "January"
cdef str _month_names = "|".join(sorted(_month_numbers, key=len, reverse=True))
cdef str _weekday_names = "|".join(sorted(
    {name.lower() for names in DEFAULTPARSER.info.WEEKDAYS for name in names},
    key=len,
    reverse=True,
))
cdef dict _weekday_numbers = {
    name.lower(): num
    for num, names in enumerate(DEFAULTPARSER.info.WEEKDAYS)
    for name in names
}
cdef str _weekday = rf"(?:(?P<weekday>{_weekday_names})(?:\ *,\ *|\ +))?"
cdef str _time = (
    r"(?P<hour>\d{1,2}):(?P<minute>\d{2})"
    r"(?::(?P<second>\d{2})(?:[.,](?P<fraction>\d+))?)?"
)
cdef object _flags = re.VERBOSE | re.IGNORECASE | re.ASCII

cdef enum DateKind:
    MONTH_NAME   # groups: month_name, day, [suffix], year
    NUMERIC      # groups: first, second, year; day/month order as in dateutil
    YEAR_FIRST   # groups: year, month, day
    COMPACT      # YYYYMMDD[HHMM[SS]] or YYYYMMDD HH[MM[SS]]
    YEAR_MONTH   # groups: year, month or month2, year2
    CTIME        # groups: month_name, day, year and the time


cdef list _day_month_patterns(str year):
    return [
        (MONTH_NAME, re.compile(
            rf"""\ *{_weekday}
            (?P<month_name>{_month_names})\ +(?P<day>\d{{1,2}})(?P<suffix>[a-z]{{2}})?
            ,?\ +(?P<year>{year})  # dateutil reads "13,2020" as a decimal
            """,
            _flags,
        )),
        (MONTH_NAME, re.compile(
            rf"""\ *{_weekday}
            (?P<day>\d{{1,2}})(?P<suffix>[a-z]{{2}})?\ +(?P<month_name>{_month_names})
            ,?\ +(?P<year>{year})
            """,
            _flags,
        )),
        (MONTH_NAME, re.compile(
            rf"""\ *(?P<day>\d{{1,2}})(?P<sep>[-/.])(?P<month_name>{_month_names})
            (?P=sep)(?P<year>{year})
            """,
            _flags,
        )),
        (NUMERIC, re.compile(
            rf"""\ *(?P<first>\d{{1,2}})(?P<sep>[-/.])(?P<second>\d{{1,2}})
            (?P=sep)(?P<year>{year})
            """,
            _flags,
        )),
    ]


# Each is tried in turn at the start of the string; all but COMPACT, YEAR_MONTH
# and CTIME may be followed by _time_tail_pattern.
cdef list _date_patterns = _day_month_patterns(r"\d{4}") + [
    (YEAR_FIRST, re.compile(
        r"\ *(?P<year>\d{4})(?P<sep>[-/.])(?P<month>\d{1,2})"
        r"(?P=sep)(?P<day>\d{1,2})",
        _flags,
    )),
    (COMPACT, re.compile(
        r"""\ *(?P<year>\d{4})(?P<month>\d{2})(?P<day>\d{2})
        (?:(?P<joined_time>\d{4}(?:\d{2})?)|\ +(?P<spaced_time>\d{2}(?:\d{2}){0,2}))?
        \ *\Z
        """,
        _flags,
    )),
    (YEAR_MONTH, re.compile(
        r"""\ *(?:(?P<year>\d{4})[\ /](?P<month>\d{1,2})
        |(?P<month2>\d{1,2})[-\ /](?P<year2>\d{4}))\ *\Z
        """,
        _flags,
    )),
    (CTIME, re.compile(
        rf"""\ *{_weekday}
        (?P<month_name>{_month_names})\ +(?P<day>\d{{1,2}})
        \ +{_time}\ +(?P<year>\d{{4}})\ *\Z
        """,
        _flags,
    )),
]
cdef object _time_tail_pattern = re.compile(
    rf"""
    (?:
        (?:\ +|(?-i:T)){_time}
        (?:\ *(?P<ampm>am|pm)\b)?
        (?:
            \ *(?P<sign>[+-])(?P<offset_hour>\d{{2}}):?(?P<offset_minute>\d{{2}})
          | \ +(?-i:(?P<utc>UTC|GMT|Z|z))
        )?
    )?
    \ *\Z
    """,
    _flags,
)


cdef str _ordinal_suffix(int day):
    if 10 <= day <= 20 or day % 10 == 0 or day % 10 > 3:
        return "th"
    return ("st", "nd", "rd")[day % 10 - 1]


cdef datetime _parse_without_dateutil(
    str date_string,
    bint dayfirst,
    NPY_DATETIMEUNIT* out_bestunit,
    int64_t* nanos,
    DeprecatedParse* out_deprecated,
):
    """
    Parse common non-ISO formats without going through dateutil.

    Handles month names ("Tue, Jan 5, 2020", "05-Jan-2020 10:00 PM"), numeric
    dates with a 4-digit year ("1/5/2020 09:30", "2020/01/05 10:00:00 +0000"),
    compact digits ("20200105 1230", "202001051230"), "2020 1" and ctime
    ("Thu Sep 25 10:36:28 2003"), giving the same result as dateutil_parse.

    Returns None for anything else, and the caller falls back to dateutil_parse,
    so this must only accept strings that dateutil parses the same way. A
    weekday that contradicts the date is declined too, so it reaches the
    deprecation warning.
    """
    cdef:
        DateKind kind
        DeprecatedParse deprecated = NO_DEPRECATION
        int year, month, day, first, second_field
        int hour = 0, minute = 0, second = 0, microsecond = 0, offset_seconds
        bint has_seconds = False
        str suffix, weekday, digits, fraction, ampm, reso
        object match = None, time_match = None, tz = None

    for kind, pattern in _date_patterns:
        match = pattern.match(date_string)
        if match is None:
            continue
        if kind == COMPACT or kind == YEAR_MONTH or kind == CTIME:
            break
        time_match = _time_tail_pattern.match(date_string, match.end())
        if time_match is not None:
            break
    else:
        return None

    if kind == MONTH_NAME or kind == CTIME:
        month = _month_numbers[match["month_name"].lower()]
        day = int(match["day"])
        year = int(match["year"])
        suffix = match.groupdict().get("suffix")
        if suffix is not None and suffix.lower() != _ordinal_suffix(day):
            return None
    elif kind == NUMERIC:
        first, second_field = int(match["first"]), int(match["second"])
        year = int(match["year"])
        if first > 31:
            return None
        if first > 12 or (dayfirst and second_field <= 12):
            day, month = first, second_field
            if not dayfirst:
                deprecated = CONTRADICTS_DAYFIRST
        else:
            month, day = first, second_field
            if dayfirst:
                deprecated = CONTRADICTS_DAYFIRST
    elif kind == YEAR_MONTH:
        year = int(match["year"] or match["year2"])
        month = int(match["month"] or match["month2"])
        day = 1
    else:
        # YEAR_FIRST or COMPACT
        year = int(match["year"])
        month = int(match["month"])
        day = int(match["day"])
        if dayfirst and day <= 12:
            # dateutil reads these as year-day-month
            return None

    if year < 100:
        # dateutil applies its two-digit-year rules to e.g. "0001"
        return None
    if not 1 <= month <= 12 or not 1 <= day <= get_days_in_month(year, month):
        return None
    weekday = match.groupdict().get("weekday")
    if weekday is not None and (
        _weekday_numbers[weekday.lower()] != dayofweek(year, month, day)
    ):
        return None

    if kind == YEAR_MONTH:
        out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_M
        return datetime_new(year, month, day, 0, 0, 0, 0, None)

    if kind == COMPACT:
        digits = match["joined_time"] or match["spaced_time"]
        if digits is None:
            out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_D
            return datetime_new(year, month, day, 0, 0, 0, 0, None)
        hour = int(digits[:2])
        if len(digits) >= 4:
            minute = int(digits[2:4])
        if len(digits) == 6:
            second = int(digits[4:])
        if hour > 23 or minute > 59 or second > 59:
            return None
        out_bestunit[0] = (
            NPY_DATETIMEUNIT.NPY_FR_h if len(digits) == 2
            else NPY_DATETIMEUNIT.NPY_FR_m if len(digits) == 4
            else NPY_DATETIMEUNIT.NPY_FR_s
        )
        return datetime_new(year, month, day, hour, minute, second, 0, None)

    if kind != CTIME:
        match = time_match
    if match["hour"] is None:
        out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_D
        out_deprecated[0] = deprecated
        return datetime_new(year, month, day, 0, 0, 0, 0, None)

    hour = int(match["hour"])
    minute = int(match["minute"])
    if match["second"] is not None:
        has_seconds = True
        second = int(match["second"])
    fraction = match["fraction"]
    if fraction is not None:
        # like dateutil, keep the first 6 digits as microseconds
        microsecond = int(fraction[:6].ljust(6, "0"))
    if hour > 23 or minute > 59 or second > 59:
        return None

    if kind != CTIME:
        ampm = match["ampm"]
        if ampm is not None:
            if not 1 <= hour <= 12:
                return None
            ampm = ampm.lower()
            if ampm == "pm" and hour < 12:
                hour += 12
            elif ampm == "am" and hour == 12:
                hour = 0

        if match["sign"] is not None:
            if int(match["offset_hour"]) > 23 or int(match["offset_minute"]) > 59:
                return None
            offset_seconds = (
                int(match["offset_hour"]) * 3600 + int(match["offset_minute"]) * 60
            )
            if match["sign"] == "-":
                offset_seconds = -offset_seconds
            if offset_seconds == 0:
                tz = timezone.utc
            else:
                tz = tzoffset(None, offset_seconds)
        elif match["utc"] is not None:
            tz = timezone.utc

    if not has_seconds:
        out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_m
    else:
        reso = _find_subsecond_reso(date_string, microsecond, nanos=nanos)
        out_bestunit[0] = attrname_to_npy_unit[reso]
    out_deprecated[0] = deprecated
    return datetime_new(year, month, day, hour, minute, second, microsecond, tz)


# ----------------------------------------------------------------------
# Deprecated parsing, GH#65381

# Formats still under discussion in GH#65381; until it is settled they keep
#  parsing through dateutil without a warning.
cdef list _two_digit_year_patterns = _day_month_patterns(r"\d{2}")
cdef object _comma_before_year = re.compile(r"(?<=[0-9a-z]),(?=\d{4}\b)", re.I)
cdef object _of_word = re.compile(r"\ +of\ +", re.IGNORECASE)
cdef object _dotted_ampm = re.compile(r"\b([ap])\.m\.", re.IGNORECASE)

cdef object _year_first_date = re.compile(r"\ *\d{4}([-/.]?)(\d{1,2})\1(\d{1,2})")


cdef DeprecatedParse _classify_fallback(
    str date_string, bint dayfirst, datetime parsed
):
    """
    Which deprecation applies to `date_string`, which only dateutil parsed.
    """
    cdef:
        NPY_DATETIMEUNIT out_bestunit
        DeprecatedParse deprecated = NO_DEPRECATION
        str respelled
        object match

    if dayfirst:
        match = _year_first_date.match(date_string)
        if (
            match is not None
            and int(match[2]) != int(match[3])
            and parsed.month == int(match[3])
            and parsed.day == int(match[2])
        ):
            return YEAR_DAY_MONTH

    for _, pattern in _two_digit_year_patterns:
        match = pattern.match(date_string)
        if match is not None and _time_tail_pattern.match(date_string, match.end()):
            return NO_DEPRECATION

    respelled = _comma_before_year.sub(", ", date_string)
    respelled = _of_word.sub(" ", respelled)
    respelled = _dotted_ampm.sub(r"\1m", respelled)
    if respelled != date_string and _parse_without_dateutil(
        respelled, dayfirst, &out_bestunit, NULL, &deprecated
    ) is not None:
        return deprecated

    return DATEUTIL_ONLY


cdef void warn_parse_deprecated(
    str date_string, DeprecatedParse kind, bint dayfirst, bint* warned
):
    """
    Warn that `date_string` was parsed in a deprecated way.

    `warned` lets array callers warn once per call; NULL means warn.
    """
    cdef str msg

    if kind == NO_DEPRECATION or (warned != NULL and warned[0]):
        return

    from pandas.errors import Pandas4Warning

    if kind == CONTRADICTS_DAYFIRST:
        msg = (
            f"Parsing '{date_string}' as "
            f"{'month-first' if dayfirst else 'day-first'} when "
            f"dayfirst={bool(dayfirst)} is deprecated and will raise in a future "
            f"version. Pass dayfirst={not dayfirst} or an explicit `format` to "
            "`to_datetime` instead."
        )
    elif kind == YEAR_DAY_MONTH:
        msg = (
            f"Parsing '{date_string}' as year-day-month because dayfirst=True is "
            "deprecated. In a future version, a string starting with a 4-digit "
            "year will be read as year-month-day regardless of `dayfirst`. Pass "
            "an explicit `format` to `to_datetime` to keep the current behavior."
        )
    else:
        msg = (
            f"Parsing '{date_string}' relies on dateutil, which is deprecated and "
            "will raise in a future version. Use an ISO 8601 string, or pass an "
            "explicit `format` to `to_datetime`, instead."
        )
    warnings.warn(msg, Pandas4Warning, stacklevel=find_stack_level())
    if warned != NULL:
        warned[0] = 1


def py_parse_datetime_string(
    str date_string, bint dayfirst=False, bint yearfirst=False
):
    # Python-accessible version for testing (we can't just make
    #  parse_datetime_string cpdef bc it has a pointer argument)
    cdef:
        NPY_DATETIMEUNIT out_bestunit
        int64_t nanos
        DeprecatedParse deprecated = NO_DEPRECATION
        datetime dt

    dt = parse_datetime_string(
        date_string, dayfirst, yearfirst, &out_bestunit, &nanos,
        out_is_quarter=NULL, out_deprecated=&deprecated,
    )
    warn_parse_deprecated(date_string, deprecated, dayfirst, NULL)
    return dt


cdef datetime parse_datetime_string(
    # NB: This will break with np.str_ (GH#32264) even though
    #  isinstance(npstrobj, str) evaluates to True, so caller must ensure
    #  the argument is *exactly* 'str'
    str date_string,
    bint dayfirst,
    bint yearfirst,
    NPY_DATETIMEUNIT* out_bestunit,
    int64_t* nanos,
    bint* out_is_quarter=NULL,
    DeprecatedParse* out_deprecated=NULL,
):
    """
    Parse datetime string, only returns datetime.
    Also cares special handling matching time patterns.

    out_deprecated is set when the string is parsed in a deprecated way, for
    the caller to warn about.

    Returns
    -------
    datetime

    Notes
    -----
    Does not handle "today" or "now", which caller is responsible for handling.
    """

    cdef:
        datetime dt
        bint is_quarter = 0
        DeprecatedParse deprecated = NO_DEPRECATION

    if not _does_string_look_like_datetime(date_string):
        raise ValueError(f'Given date string "{date_string}" not likely a datetime')

    if _does_string_look_like_time(date_string):
        # time without date e.g. "01:01:01.111"
        # use current datetime as default, not pass _DEFAULT_DATETIME
        default = datetime.now().replace(hour=0, minute=0, second=0, microsecond=0)
        dt = dateutil_parse(date_string, default=default,
                            dayfirst=dayfirst, yearfirst=yearfirst,
                            ignoretz=False, out_bestunit=out_bestunit, nanos=nanos)
        if out_deprecated != NULL:
            out_deprecated[0] = DATEUTIL_ONLY
        return dt

    dt = _parse_delimited_date(date_string, dayfirst, out_bestunit, &deprecated)
    if dt is None:
        dt = _parse_without_dateutil(
            date_string, dayfirst, out_bestunit, nanos, &deprecated
        )
    if dt is not None:
        if out_deprecated != NULL:
            out_deprecated[0] = deprecated
        return dt

    try:
        dt = _parse_dateabbr_string(
            date_string, _DEFAULT_DATETIME, None, out_bestunit, &is_quarter
        )
        if out_is_quarter != NULL:
            out_is_quarter[0] = is_quarter
        return dt
    except DateParseError:
        raise
    except ValueError:
        pass

    if date_string.lstrip().startswith("-"):
        # GH#55954 a leading "-" indicates a BC year and is only handled by
        # the iso8601 fast path. Falling through to dateutil would silently
        # strip the sign and produce a positive year.
        raise DateParseError(
            f"Unknown datetime string format, unable to parse: {date_string}"
        )

    dt = dateutil_parse(date_string, default=_DEFAULT_DATETIME,
                        dayfirst=dayfirst, yearfirst=yearfirst,
                        ignoretz=False, out_bestunit=out_bestunit, nanos=nanos)
    if out_deprecated != NULL:
        out_deprecated[0] = _classify_fallback(date_string, dayfirst, dt)
    return dt


cdef datetime _add_nanoseconds(datetime parsed, int64_t nanos):
    # datetime cannot hold nanoseconds; match the iso8601 path in
    #  parse_datetime_string_with_reso
    from pandas import Timestamp
    return Timestamp(parsed, nanosecond=nanos).as_unit("ns")


def parse_datetime_string_with_reso(
    str date_string, str freq=None, dayfirst=None, yearfirst=None,
    bint warn_quarter=True,
):
    # NB: This will break with np.str_ (GH#45580) even though
    #  isinstance(npstrobj, str) evaluates to True, so caller must ensure
    #  the argument is *exactly* 'str'
    """
    Try hard to parse datetime string, leveraging dateutil plus some extra
    goodies like quarter recognition.

    Parameters
    ----------
    date_string : str
    freq : str or None, default None
        Helps with interpreting time string if supplied
        Corresponds to `offset.rule_code`
    dayfirst : bool, default None
        If None uses default from print_config
    yearfirst : bool, default None
        If None uses default from print_config
    warn_quarter : bool, default True
        Whether to warn when parsing a quarterly string.

    Returns
    -------
    datetime
    str
        Describing resolution of parsed string.

    Raises
    ------
    ValueError : preliminary check suggests string is not datetime
    DateParseError : error within dateutil
    """

    if dayfirst is None:
        dayfirst = get_option("display.date_dayfirst")
    if yearfirst is None:
        yearfirst = get_option("display.date_yearfirst")

    cdef:
        datetime parsed
        str reso
        bint string_to_dts_failed
        npy_datetimestruct dts
        NPY_DATETIMEUNIT out_bestunit
        int out_local = 0
        int out_tzoffset
        int64_t nanos = 0
        tzinfo tz
        bint is_quarter = 0
        DeprecatedParse deprecated = NO_DEPRECATION

    if not _does_string_look_like_datetime(date_string):
        raise ValueError(f'Given date string "{date_string}" not likely a datetime')

    # Try iso8601 first
    if not dayfirst:  # GH 58859
        string_to_dts_failed = string_to_dts(
            date_string, &dts, &out_bestunit, &out_local,
            &out_tzoffset, False
        )
        if not string_to_dts_failed:
            # Match Timestamp and drop picoseconds, femtoseconds, attoseconds
            # The new resolution will just be nano
            # GH#50417
            if out_bestunit in _timestamp_units:
                out_bestunit = NPY_DATETIMEUNIT.NPY_FR_ns

            if out_bestunit == NPY_DATETIMEUNIT.NPY_FR_ns:
                # TODO: avoid circular import
                from pandas import Timestamp
                parsed = Timestamp(date_string)
            else:
                if out_local:
                    tz = timezone(timedelta(minutes=out_tzoffset))
                else:
                    tz = None
                parsed = datetime_new(
                    dts.year, dts.month, dts.day, dts.hour, dts.min, dts.sec, dts.us, tz
                )

            reso = npy_unit_to_attrname[out_bestunit]
            return parsed, reso

    parsed = _parse_delimited_date(date_string, dayfirst, &out_bestunit, &deprecated)
    if parsed is None:
        parsed = _parse_without_dateutil(
            date_string, dayfirst, &out_bestunit, &nanos, &deprecated
        )
    if parsed is not None:
        warn_parse_deprecated(date_string, deprecated, dayfirst, NULL)
        if out_bestunit == NPY_DATETIMEUNIT.NPY_FR_ns:
            parsed = _add_nanoseconds(parsed, nanos)
        reso = npy_unit_to_attrname[out_bestunit]
        return parsed, reso

    try:
        parsed = _parse_dateabbr_string(
            date_string, _DEFAULT_DATETIME, freq, &out_bestunit, &is_quarter
        )
    except DateParseError:
        raise
    except ValueError:
        pass
    else:
        if is_quarter:
            reso = "quarter"
            if warn_quarter:
                # GH#50907
                warn_quarter_deprecated(date_string, freq)
        else:
            reso = npy_unit_to_attrname[out_bestunit]
        return parsed, reso

    if date_string.lstrip().startswith("-"):
        # GH#55954 a leading "-" indicates a BC year and is only handled by
        # the iso8601 fast path. Falling through to dateutil would silently
        # strip the sign and produce a positive year.
        raise DateParseError(
            f"Unknown datetime string format, unable to parse: {date_string}"
        )

    parsed = dateutil_parse(date_string, _DEFAULT_DATETIME,
                            dayfirst=dayfirst, yearfirst=yearfirst,
                            ignoretz=False, out_bestunit=&out_bestunit, nanos=&nanos)
    deprecated = _classify_fallback(date_string, dayfirst, parsed)
    warn_parse_deprecated(date_string, deprecated, dayfirst, NULL)
    if out_bestunit == NPY_DATETIMEUNIT.NPY_FR_ns:
        parsed = _add_nanoseconds(parsed, nanos)
    reso = npy_unit_to_attrname[out_bestunit]
    return parsed, reso


cpdef bint _does_string_look_like_datetime(str py_string):
    """
    Checks whether given string is a datetime: it has to start with '0' or
    be greater than 1000.

    Parameters
    ----------
    py_string: str

    Returns
    -------
    bool
        Whether given string is potentially a datetime.
    """
    cdef:
        const char *buf
        char *endptr = NULL
        Py_ssize_t length = -1
        double converted_date
        char first
        int error = 0

    buf = PyUnicode_AsUTF8AndSize(py_string, &length)
    if length >= 1:
        first = buf[0]
        if first == b"0":
            # Strings starting with 0 are more consistent with a
            # date-like string than a number
            return True
        elif py_string in _not_datelike_strings:
            return False
        else:
            # precise_xstrtod with such parameters copies behavior of
            # python `float` cast; for example, " 35.e-1 " is valid string
            # for this cast so, for correctly calling it necessary to pass
            # these params: b'.' - a dot is used as separator, b'e' - an
            # exponential form of a float number can be used, b'\0' - not
            # to use a thousand separator, 1 - skip extra spaces before and
            # after,
            converted_date = precise_xstrtod(buf, &endptr,
                                             b".", b"e", b"\0", 1,
                                             &error, NULL)
            # if there were no errors and the whole line was parsed, then ...
            if error == 0 and endptr == buf + length:
                return converted_date >= 1000

    return True


cdef datetime _parse_dateabbr_string(str date_string, datetime default,
                                     str freq, NPY_DATETIMEUNIT* out_bestunit,
                                     bint* is_quarter):
    # special handling for possibilities eg, 2Q2005, 2Q05, 2005Q1, 05Q1
    cdef:
        datetime ret
        # year initialized to prevent compiler warnings
        int year = -1, quarter = -1, month
        Py_ssize_t date_len
        const char* buf

    if date_string in nat_strings:
        # default to nanos, could also reasonably do NPY_FR_GENERIC
        out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_ns
        return NaT

    date_string = date_string.upper()
    date_len = len(date_string)

    if date_len == 4:
        # parse year only like 2000
        try:
            ret = default.replace(year=int(date_string))
            out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_Y
            return ret
        except ValueError:
            pass

    if 4 <= date_len <= 7:
        buf = PyUnicode_AsUTF8AndSize(date_string, &date_len)
        try:
            i = date_string.index("Q", 1, 6)
            if i == 1:
                quarter = _parse_1digit(buf)  # i.e. int(date_string[0])
                if date_len == 4 or (date_len == 5
                                     and date_string[i + 1] == "-"):
                    # r'(\d)Q-?(\d\d)')
                    year = 2000 + int(date_string[-2:])
                elif date_len == 6 or (date_len == 7
                                       and date_string[i + 1] == "-"):
                    # r'(\d)Q-?(\d\d\d\d)')
                    year = int(date_string[-4:])
                else:
                    raise ValueError
            elif i == 2 or i == 3:
                # r'(\d\d)-?Q(\d)'
                if date_len == 4 or (date_len == 5
                                     and date_string[i - 1] == "-"):
                    # i.e. quarter = int(date_string[-1])
                    quarter = _parse_1digit(buf + date_len - 1)
                    year = 2000 + int(date_string[:2])
                else:
                    raise ValueError
            elif i == 4 or i == 5:
                if date_len == 6 or (date_len == 7
                                     and date_string[i - 1] == "-"):
                    # r'(\d\d\d\d)-?Q(\d)'
                    # i.e. quarter = int(date_string[-1])
                    quarter = _parse_1digit(buf + date_len - 1)
                    year = int(date_string[:4])
                else:
                    raise ValueError

            if not (1 <= quarter <= 4):
                raise DateParseError(f"Incorrect quarterly string is given, "
                                     f"quarter must be "
                                     f"between 1 and 4: {date_string}")

            try:
                # GH#1228
                year, month = quarter_to_myear(year, quarter, freq)
            except KeyError:
                raise DateParseError("Unable to retrieve month "
                                     "information from given "
                                     f"freq: {freq}")

            ret = default.replace(year=year, month=month)
            # Monthly is as close as we can get to a non-existent NPY_FR_Q
            out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_M
            is_quarter[0] = 1
            return ret

        except DateParseError:
            raise
        except ValueError:
            # e.g. if "Q" is not in date_string and .index raised
            pass

    if date_len == 6 and freq == "ME":
        year = int(date_string[:4])
        month = int(date_string[4:6])
        try:
            ret = default.replace(year=year, month=month)
            out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_M
            return ret
        except ValueError as err:
            # We can infer that none of the patterns below will match
            raise ValueError(f"Unable to parse {date_string}") from err

    for pat in ["%Y-%m", "%b %Y", "%b-%Y"]:
        try:
            ret = datetime.strptime(date_string, pat)
            out_bestunit[0] = NPY_DATETIMEUNIT.NPY_FR_M
            return ret
        except ValueError:
            pass

    raise ValueError(f"Unable to parse {date_string}")


cpdef quarter_to_myear(int year, int quarter, str freq):
    """
    A quarterly frequency defines a "year" which may not coincide with
    the calendar-year.  Find the calendar-year and calendar-month associated
    with the given year and quarter under the `freq`-derived calendar.

    Parameters
    ----------
    year : int
    quarter : int
    freq : str or None

    Returns
    -------
    year : int
    month : int

    See Also
    --------
    Period.qyear
    """
    if quarter <= 0 or quarter > 4:
        raise ValueError("Quarter must be 1 <= q <= 4")

    if freq is not None:
        mnum = MONTH_TO_CAL_NUM[get_rule_month(freq)]
        month = (mnum + (quarter - 1) * 3) % 12 + 1
        if month > mnum:
            year -= 1
    else:
        month = (quarter - 1) * 3 + 1

    return year, month


cdef void warn_quarter_deprecated(str date_string, str freq):
    """
    Warn that parsing `date_string` as a quarterly string is deprecated.

    `freq` picks the quarter anchor (see quarter_to_myear), so an anchor other
    than December has to be spelled out in the suggested replacement, which
    would otherwise resolve to a different timestamp.
    """
    cdef:
        str rule_month, period_call

    from pandas.errors import Pandas4Warning

    rule_month = get_rule_month(freq) if freq is not None else "DEC"
    if rule_month == "DEC":
        period_call = f"pd.Period('{date_string}')"
    else:
        period_call = f"pd.Period('{date_string}', freq='Q-{rule_month}')"

    warnings.warn(
        f"Parsing '{date_string}' as a quarterly string is deprecated "
        f"and will be removed in a future version. Use "
        f"{period_call}.to_timestamp(), or a PeriodIndex for indexing, "
        f"instead.",
        Pandas4Warning,
        stacklevel=find_stack_level(),
    )


# Unit words that make dateutil spend a number's fraction on the next unit
#  down, following it ("12,5h") or preceding it ("12h30,5").
_HMS_WORDS = frozenset(word for group in DEFAULTPARSER.info.HMS for word in group)


cdef bint _hms_label_at(str timestr, Py_ssize_t pos, int step):
    """
    Is the word next to timestr[pos], stepping outward by step, an _HMS_WORDS
    one? A single whitespace character is skipped (GH#17265).
    """
    cdef:
        Py_ssize_t end, length = len(timestr)

    if 0 <= pos < length and timestr[pos].isspace():
        pos += step
    end = pos
    while 0 <= end < length and timestr[end].isalpha():
        end += step
    if end == pos:
        return False
    if step > 0:
        return timestr[pos:end].lower() in _HMS_WORDS
    return timestr[end + 1:pos + 1].lower() in _HMS_WORDS


cdef bint _has_decimal_comma_in_date(str timestr):
    """
    Check timestr for a comma that dateutil folds into a number and whose
    fraction it then drops, e.g. "2013,11,04" -> 2013-04-01 and
    "Nov 14,2013" -> year 1 (GH#17265).
    """
    cdef:
        Py_ssize_t i, start, end, length = len(timestr)

    if timestr.find(",") < 0:
        return False

    for i in range(2, length - 1):
        if timestr[i] != "," or not timestr[i + 1].isdigit():
            continue
        # the digits the comma would join, timestr[start:i] and timestr[i+1:end]
        start = i
        while start > 0 and timestr[start - 1].isdigit():
            start -= 1
        end = i + 1
        while end < length and timestr[end].isdigit():
            end += 1

        # does dateutil fold the comma in at all?
        if i - start < 2:
            # it needs two digits ahead of the comma, so e.g. "Nov 4,2013"
            #  keeps the comma as punctuation
            continue
        if (
            start >= 2
            and timestr[start - 1] == "."
            and (timestr[start - 2].isdigit() or timestr[start - 2].isalpha())
        ):
            # the digits continue a "Sep.12" style token, which the comma ends
            #  rather than joins
            continue
        if end < length and timestr[end] == ".":
            # the comma is not folded in either way: a trailing "." splits the
            #  token ("Nov 14,2013."), digits after it make dateutil reject
            continue

        # it does; is the fraction spent or dropped?
        if i - start == 6 or (start > 0 and timestr[start - 1] == ":"):
            # spent on a time field, "01:02:03,456", "01:02,5" or "HHMMSS,fff"
            continue
        if _hms_label_at(timestr, end, 1) or (
            # dateutil looks back across whitespace only from the final token
            not (end < length and start > 0 and timestr[start - 1].isspace())
            and _hms_label_at(timestr, start - 1, -1)
        ):
            # spent on the unit below the label, e.g. "12,5h" -> 12:30
            continue
        return True
    return False


cdef datetime dateutil_parse(
    str timestr,
    datetime default,
    bint ignoretz,
    bint dayfirst,
    bint yearfirst,
    NPY_DATETIMEUNIT* out_bestunit,
    int64_t* nanos,
):
    """ lifted from dateutil to get resolution"""

    cdef:
        str attr
        datetime ret
        object res
        str reso = None
        dict repl = {}

    if _has_decimal_comma_in_date(timestr):
        raise DateParseError(
            f'Unable to parse "{timestr}": a comma between digits is read as a '
            "decimal separator, discarding the digits after it. Add a space "
            "after each comma."
        )

    try:
        res, _ = DEFAULTPARSER._parse(timestr, dayfirst=dayfirst, yearfirst=yearfirst)
    except InvalidOperation:
        # GH#51157 dateutil can raise decimal.InvalidOperation
        res = None

    if res is None:
        raise DateParseError(
            f"Unknown datetime string format, unable to parse: {timestr}"
        )

    for attr in ["year", "month", "day", "hour",
                 "minute", "second", "microsecond"]:
        value = getattr(res, attr)
        if value is not None:
            repl[attr] = value
            reso = attr

    if reso is None:
        raise DateParseError(f"Unable to parse datetime string: {timestr}")

    if reso == "microsecond":
        if "year" not in repl and default.year == 1:
            # _DEFAULT_DATETIME is out of bounds for nanoseconds
            nanos = NULL
        reso = _find_subsecond_reso(timestr, repl["microsecond"], nanos=nanos)

    try:
        ret = default.replace(**repl)
    except ValueError as err:
        # e.g. "day is out of range for month"
        # we re-raise to match dateutil's exception message
        raise DateParseError(str(err) + ": " + timestr) from err
    except OverflowError as err:
        # with e.g. "08335394550" dateutil raises when trying to pass
        #  year=8335394550 to datetime.replace
        raise OutOfBoundsDatetime(
            f'Parsing "{timestr}" to datetime overflows'
        ) from err

    if res.weekday is not None and not res.day:
        # GH#52659
        raise ValueError(
            "Parsing datetimes with weekday but no day information is "
            "not supported"
        )
    if not ignoretz:
        if res.tzoffset == 0:
            # GH#66827 dateutil resolves "UTC", "GMT", "Z" and "z" to a zero
            #  offset regardless of the system timezone, so these are not
            #  system-dependent even when they match time.tzname.
            ret = ret.replace(tzinfo=timezone.utc)
        elif res.tzoffset:
            ret = ret.replace(tzinfo=tzoffset(res.tzname, res.tzoffset))

            # dateutil can return a datetime with a tzoffset outside of (-24h, 24h)
            #  bounds, which is invalid (can be constructed, but raises if we call
            #  str(ret)).  Check that and raise here if necessary.
            try:
                ret.utcoffset()
            except ValueError as err:
                # offset must be a timedelta strictly between -timedelta(hours=24)
                #  and timedelta(hours=24)
                raise ValueError(
                    f'Parsed string "{timestr}" gives an invalid tzoffset, '
                    "which must be between -timedelta(hours=24) and timedelta(hours=24)"
                )
        elif res.tzname and res.tzname in time.tzname:
            # GH#50791
            raise ValueError(
                f"Parsing '{res.tzname}' as tzlocal (dependent on system timezone) "
                "is no longer supported. Pass the 'tz' "
                "keyword or call tz_localize after construction instead",
            )
        elif res.tzname is not None:
            # e.g. "1994 Jan 15 05:16 FOO" where FOO is not recognized
            # GH#18702, # GH 50235 enforced in 3.0
            raise ValueError(
                f'Parsed string "{timestr}" included an unrecognized timezone '
                f'"{res.tzname}".'
            )

    out_bestunit[0] = attrname_to_npy_unit[reso]
    return ret


cdef object _reso_pattern = re.compile(r"\d:\d{2}:\d{2}\.(?P<frac>\d+)")

# more than 6 fractional digits, not of an hour or minute; any past the 9th are dropped
cdef object _nanos_pattern = re.compile(
    r"\d[.,](?P<micros>\d{6})(?P<nanos>\d{1,3})"
    r"(?!\d*\s*(?:h|hours?|m|minutes?)(?![a-z]))",
    re.IGNORECASE,
)


cdef str _find_subsecond_reso(str timestr, int microsecond, int64_t* nanos):
    """
    Get the resolution of a string that dateutil parsed as having a
    microsecond, setting nanos to the digits that dateutil dropped. If nanos
    is NULL, "microsecond" is the finest resolution returned.
    """
    if nanos is not NULL:
        # GH#64252
        for match in _nanos_pattern.finditer(timestr):
            if int(match["micros"]) == microsecond:
                nanos[0] = int(match["nanos"].ljust(3, "0"))
                return "nanosecond"

    if microsecond % 1000 != 0:
        return "microsecond"

    # GH#55737
    # Check for trailing zeros in an H:M:S.f pattern
    match = _reso_pattern.search(timestr)
    if match is None:
        return "second"
    if len(match["frac"]) <= 3:
        return "millisecond"
    return "microsecond"


# ----------------------------------------------------------------------
# Parsing for type-inference


@cython.wraparound(False)
@cython.boundscheck(False)
def try_parse_dates(object[:] values, parser) -> np.ndarray:
    cdef:
        Py_ssize_t i, n
        object[::1] result

    n = len(values)
    result = np.empty(n, dtype="O")

    for i in range(n):
        if values[i] == "":
            result[i] = np.nan
        else:
            result[i] = parser(values[i])

    return result.base  # .base to access underlying ndarray


# ----------------------------------------------------------------------
# Miscellaneous


# Class copied verbatim from https://github.com/dateutil/dateutil/pull/732
#
# We use this class to parse and tokenize date strings. However, as it is
# a private class in the dateutil library, relying on backwards compatibility
# is not practical. In fact, using this class issues warnings (xref gh-21322).
# Thus, we port the class over so that both issues are resolved.
#
# Licence at LICENSES/DATEUTIL_LICENSE
class _timelex:
    def __init__(self, instream):
        if getattr(instream, "decode", None) is not None:
            instream = instream.decode()

        if isinstance(instream, str):
            self.stream = instream
        elif getattr(instream, "read", None) is None:
            raise TypeError(
                "Parser must be a string or character stream, not "
                f"{type(instream).__name__}")
        else:
            self.stream = instream.read()

    def get_tokens(self):
        """
        This function breaks the time string into lexical units (tokens), which
        can be parsed by the parser. Lexical units are demarcated by changes in
        the character set, so any continuous string of letters is considered
        one unit, any continuous string of numbers is considered one unit.
        The main complication arises from the fact that dots ('.') can be used
        both as separators (e.g. "Sep.20.2009") or decimal points (e.g.
        "4:30:21.447"). As such, it is necessary to read the full context of
        any dot-separated strings before breaking it into tokens; as such, this
        function maintains a "token stack", for when the ambiguous context
        demands that multiple tokens be parsed at once.
        """
        cdef:
            Py_ssize_t n

        stream = self.stream.replace("\x00", "")

        # TODO: Change \s --> \s+ (this doesn't match existing behavior)
        # TODO: change the punctuation block to punc+ (does not match existing)
        # TODO: can we merge the two digit patterns?
        tokens = re.findall(r"\s|"
                            r"(?<![\.\d])\d+\.\d+(?![\.\d])"
                            r"|\d+"
                            r"|[a-zA-Z]+"
                            r"|[\./:]+"
                            r"|[^\da-zA-Z\./:\s]+", stream)

        # Re-combine token tuples of the form ["59", ",", "456"] because
        # in this context the "," is treated as a decimal
        # (e.g. in python's default logging format)
        for n, token in enumerate(tokens[:-2]):
            # Kludge to match ,-decimal behavior; it'd be better to do this
            # later in the process and have a simpler tokenization
            if (token is not None and token.isdigit() and
                    tokens[n + 1] == "," and tokens[n + 2].isdigit()):
                # Have to check None b/c it might be replaced during the loop
                # TODO: I _really_ don't faking the value here
                tokens[n] = token + "." + tokens[n + 2]
                tokens[n + 1] = None
                tokens[n + 2] = None

        tokens = [x for x in tokens if x is not None]
        return tokens

    @classmethod
    def split(cls, s):
        return cls(s).get_tokens()


_DATEUTIL_LEXER_SPLIT = _timelex.split


def guess_datetime_format(dt_str: str, bint dayfirst=False) -> str | None:
    """
    Guess the datetime format of a given datetime string.

    This function attempts to deduce the format of a given datetime string. It is
    useful for situations where the datetime format is unknown and needs to be
    determined for proper parsing. The function is not guaranteed to return a format.

    Parameters
    ----------
    dt_str : str
        Datetime string to guess the format of.
    dayfirst : bool, default False
        If True parses dates with the day first, eg 20/01/2005

        .. warning::
            dayfirst=True is not strict, but will prefer to parse
            with day first (this is a known bug).

    Returns
    -------
    str or None : ret
        datetime format string (for `strftime` or `strptime`),
        or None if it can't be guessed.

    See Also
    --------
    to_datetime : Convert argument to datetime.
    Timestamp : Pandas replacement for python datetime.datetime object.
    DatetimeIndex : Immutable ndarray-like of datetime64 data.

    Examples
    --------
    >>> from pandas.tseries.api import guess_datetime_format
    >>> guess_datetime_format('09/13/2023')
    '%m/%d/%Y'

    >>> guess_datetime_format('2023|September|13')
    """
    return _guess_datetime_format(dt_str, dayfirst, warn_dayfirst=True)


def guess_datetime_format_for_parsing(str dt_str, bint dayfirst=False):
    """
    guess_datetime_format for to_datetime's format inference.

    Warns if parsing `dt_str` is deprecated, so that an array parsed with the
    guessed format warns exactly when parsing its first element alone would.
    """
    cdef:
        str guessed = _guess_datetime_format(dt_str, dayfirst, warn_dayfirst=False)
        DeprecatedParse deprecated

    if guessed is None:
        # the elements are parsed one at a time, which warns
        return None
    deprecated = _deprecated_parse_kind(dt_str, dayfirst)
    if deprecated == NO_DEPRECATION:
        _maybe_warn_about_dayfirst(guessed, dayfirst)
    else:
        # covers the dayfirst warning
        warn_parse_deprecated(dt_str, deprecated, dayfirst, NULL)
    return guessed


cdef DeprecatedParse _deprecated_parse_kind(str date_string, bint dayfirst):
    """
    Whether parsing `date_string` as a scalar would warn, see
    convert_str_to_tsobject.
    """
    cdef:
        npy_datetimestruct dts
        NPY_DATETIMEUNIT out_bestunit
        int out_local = 0, out_tzoffset = 0
        int64_t nanos = 0
        DeprecatedParse deprecated = NO_DEPRECATION

    if not dayfirst and not string_to_dts(
        date_string, &dts, &out_bestunit, &out_local, &out_tzoffset, False
    ):
        return NO_DEPRECATION
    try:
        parse_datetime_string(
            date_string, dayfirst, False, &out_bestunit, &nanos,
            out_is_quarter=NULL, out_deprecated=&deprecated,
        )
    except (ValueError, OverflowError):
        return NO_DEPRECATION
    return deprecated


cdef str _guess_datetime_format(str dt_str, bint dayfirst, bint warn_dayfirst):
    cdef:
        NPY_DATETIMEUNIT out_bestunit
    day_attribute_and_format = (("day",), "%d", 2)

    # attr name, format, padding (if any)
    datetime_attrs_to_format = [
        (("year", "month", "day", "hour", "minute", "second"), "%Y%m%d%H%M%S", 0),
        (("year", "month", "day", "hour", "minute"), "%Y%m%d%H%M", 0),
        (("year", "month", "day", "hour"), "%Y%m%d%H", 0),
        (("year", "month", "day"), "%Y%m%d", 0),
        (("hour", "minute", "second"), "%H%M%S", 0),
        (("year",), "%Y", 0),
        (("hour", "minute"), "%H%M", 0),
        (("month",), "%B", 0),
        (("month",), "%b", 0),
        (("month",), "%m", 2),
        day_attribute_and_format,
        (("hour",), "%H", 2),
        (("minute",), "%M", 2),
        (("second",), "%S", 2),
        (("second", "microsecond"), "%S.%f", 0),
        (("tzinfo",), "%z", 0),
        (("tzinfo",), "%Z", 0),
        (("day_of_week",), "%a", 0),
        (("day_of_week",), "%A", 0),
        (("meridiem",), "%p", 0),
    ]

    if dayfirst:
        datetime_attrs_to_format.remove(day_attribute_and_format)
        datetime_attrs_to_format.insert(0, day_attribute_and_format)

    # Use this instead of the dateutil default of
    # `datetime.now().replace(hour=0, minute=0, second=0, microsecond=0)`
    # as that causes issues on the 29th of February.
    default = datetime(1970, 1, 1)
    try:
        parsed_datetime = dateutil_parse(
            dt_str,
            default=default,
            dayfirst=dayfirst,
            yearfirst=False,
            ignoretz=False,
            out_bestunit=&out_bestunit,
            nanos=NULL,
        )
    except (ValueError, OverflowError, InvalidOperation):
        # In case the datetime can't be parsed, its format cannot be guessed
        return None

    if parsed_datetime is None:
        return None

    # _DATEUTIL_LEXER_SPLIT from dateutil will never raise here
    tokens = _DATEUTIL_LEXER_SPLIT(dt_str)

    # Normalize offset part of tokens.
    # There are multiple formats for the timezone offset.
    # To pass the comparison condition between the output of `strftime` and
    # joined tokens, which is carried out at the final step of the function,
    # the offset part of the tokens must match the '%z' format like '+0900'
    # instead of ‘+09:00’.
    if parsed_datetime.tzinfo is not None:
        offset_index = None
        if len(tokens) > 0 and tokens[-1] == "Z":
            # the last 'Z' means zero offset
            offset_index = -1
        elif len(tokens) > 1 and tokens[-2] in ("+", "-"):
            # ex. [..., '+', '0900']
            offset_index = -2
        elif len(tokens) > 3 and tokens[-4] in ("+", "-"):
            # ex. [..., '+', '09', ':', '00']
            offset_index = -4

        if offset_index is not None:
            # If the input string has a timezone offset like '+0900',
            # the offset is separated into two tokens, ex. ['+', '0900’].
            # This separation will prevent subsequent processing
            # from correctly parsing the time zone format.
            # So in addition to the format normalization, we rejoin them here.
            try:
                tokens[offset_index] = parsed_datetime.strftime("%z")
            except ValueError:
                # Invalid offset might not have raised in du_parse
                # https://github.com/dateutil/dateutil/issues/188
                return None
            tokens = tokens[:offset_index + 1 or None]

        elif "GMT" in tokens:
            # GH#68193 "GMT" resolves to a zero offset, whose strftime("%Z") is
            #  "UTC", so it would not otherwise match %Z; "UTC" matches as-is
            #  and "Z" is handled above.
            tokens[tokens.index("GMT")] = parsed_datetime.strftime("%Z")

    format_guess = [None] * len(tokens)
    found_attrs = set()

    for attrs, attr_format, padding in datetime_attrs_to_format:
        # If a given attribute has been placed in the format string, skip
        # over other formats for that same underlying attribute (IE, month
        # can be represented in multiple different ways)
        if set(attrs) & found_attrs:
            continue

        if parsed_datetime.tzinfo is None and attr_format in ("%Z", "%z"):
            continue

        parsed_formatted = parsed_datetime.strftime(attr_format)
        for i, token_format in enumerate(format_guess):
            token_filled = _fill_token(tokens[i], padding)
            if token_format is None and token_filled == parsed_formatted:
                format_guess[i] = attr_format
                tokens[i] = token_filled
                found_attrs.update(attrs)
                break

    # Only consider it a valid guess if we have a year, month and day.
    # We make exceptions for %Y and %Y-%m (only with the `-` separator)
    # as they conform with ISO8601.
    if (
        len({"year", "month", "day"} & found_attrs) != 3
        and format_guess != ["%Y"]
        and not (
            format_guess == ["%Y", None, "%m"] and tokens[1] == "-"
        )
    ):
        return None

    output_format = []
    for i, guess in enumerate(format_guess):
        if guess is not None:
            # Either fill in the format placeholder (like %Y)
            output_format.append(guess)
        else:
            # Or just the token separate (IE, the dashes in "01-01-2013")
            try:
                # If the token is numeric, then we likely didn't parse it
                # properly, so our guess is wrong
                float(tokens[i])
                return None
            except ValueError:
                pass

            output_format.append(tokens[i])

    # if am/pm token present, replace 24-hour %H, with 12-hour %I
    if "%p" in output_format and "%H" in output_format:
        i = output_format.index("%H")
        output_format[i] = "%I"

    guessed_format = "".join(output_format)

    try:
        array_strptime(np.asarray([dt_str], dtype=object), guessed_format)
    except ValueError:
        # Doesn't parse, so this can't be the correct format.
        return None
    # rebuild string, capturing any inferred padding
    dt_str = "".join(tokens)
    if parsed_datetime.strftime(guessed_format) == dt_str:
        if warn_dayfirst:
            _maybe_warn_about_dayfirst(guessed_format, dayfirst)
        return guessed_format
    else:
        return None


cdef str _fill_token(token: str, padding: int):
    cdef str token_filled
    if re.search(r"\d+\.\d+", token) is None:
        # For example: 98
        token_filled = token.zfill(padding)
    else:
        # For example: 00.123
        seconds, nanoseconds = token.split(".")
        seconds = f"{int(seconds):02d}"
        # right-pad so we get nanoseconds, then only take
        # first 6 digits (microseconds) as stdlib datetime
        # doesn't support nanoseconds
        nanoseconds = nanoseconds.ljust(9, "0")[:6]
        token_filled = f"{seconds}.{nanoseconds}"
    return token_filled


cdef void _maybe_warn_about_dayfirst(format: str, bint dayfirst) noexcept:
    """Warn if guessed datetime format doesn't respect dayfirst argument."""
    cdef:
        int day_index = format.find("%d")
        int month_index = format.find("%m")

    if (day_index != -1) and (month_index != -1):
        if (day_index > month_index) and dayfirst:
            warnings.warn(
                f"Parsing dates in {format} format when dayfirst=True was specified. "
                "Pass `dayfirst=False` or specify a format to silence this warning.",
                UserWarning,
                stacklevel=find_stack_level(),
            )
        if (day_index < month_index) and not dayfirst:
            warnings.warn(
                f"Parsing dates in {format} format when dayfirst=False (the default) "
                "was specified. "
                "Pass `dayfirst=True` or specify a format to silence this warning.",
                UserWarning,
                stacklevel=find_stack_level(),
            )


cpdef str get_rule_month(str source):
    """
    Return starting month of given freq, default is December.

    Parameters
    ----------
    source : str
        Derived from `freq.rule_code` or `freq.freqstr`.

    Returns
    -------
    rule_month: str

    Examples
    --------
    >>> get_rule_month('D')
    'DEC'

    >>> get_rule_month('A-JAN')
    'JAN'
    """
    source = source.upper()
    if "-" not in source:
        return "DEC"
    else:
        return source.split("-")[1]
