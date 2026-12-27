from datetime import (
    datetime,
    timedelta,
)

import numpy as np
import pytest

from pandas._libs.tslibs.ccalendar import (
    DAYS,
    MONTHS,
)
from pandas._libs.tslibs.offsets import _get_offset
from pandas._libs.tslibs.period import INVALID_FREQ_ERR_MSG
from pandas.compat import is_platform_windows
from pandas.errors import Pandas4Warning
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays import (
    DatetimeArray,
    TimedeltaArray,
)
from pandas.core.tools.datetimes import to_datetime

from pandas.tseries import (
    frequencies,
    offsets,
)

pytestmark = pytest.mark.filterwarnings(
    "ignore:A future version of pandas will return a BaseOffset"
    ":pandas.errors.Pandas4Warning"
)


@pytest.fixture(
    params=[
        (timedelta(1), "D"),
        (timedelta(hours=1), "h"),
        (timedelta(minutes=1), "min"),
        (timedelta(seconds=1), "s"),
        (np.timedelta64(1, "ns"), "ns"),
        (timedelta(microseconds=1), "us"),
        (timedelta(microseconds=1000), "ms"),
    ]
)
def base_delta_code_pair(request):
    return request.param


freqs = (
    [f"QE-{month}" for month in MONTHS]
    + [f"{annual}-{month}" for annual in ["YE", "BYE"] for month in MONTHS]
    + ["ME", "BME", "BMS"]
    + [f"WOM-{count}{day}" for count in range(1, 5) for day in DAYS]
    + [f"W-{day}" for day in DAYS]
)


@pytest.mark.parametrize("freq", freqs)
@pytest.mark.parametrize("periods", [5, 7])
def test_infer_freq_range(periods, freq):
    freq = freq.upper()

    gen = pd.date_range("1/1/2000", periods=periods, freq=freq)
    index = pd.DatetimeIndex(gen.values)

    if not freq.startswith("QE-"):
        assert frequencies.infer_freq(index) == gen.freqstr
    else:
        inf_freq = frequencies.infer_freq(index)
        is_dec_range = inf_freq == "QE-DEC" and gen.freqstr in (
            "QE",
            "QE-DEC",
            "QE-SEP",
            "QE-JUN",
            "QE-MAR",
        )
        is_nov_range = inf_freq == "QE-NOV" and gen.freqstr in (
            "QE-NOV",
            "QE-AUG",
            "QE-MAY",
            "QE-FEB",
        )
        is_oct_range = inf_freq == "QE-OCT" and gen.freqstr in (
            "QE-OCT",
            "QE-JUL",
            "QE-APR",
            "QE-JAN",
        )
        assert is_dec_range or is_nov_range or is_oct_range


@pytest.mark.parametrize("offset_prefix", ["QS", "BQS"])
@pytest.mark.parametrize("month", MONTHS)
def test_infer_freq_quarter_start(offset_prefix, month):
    # GH#36939 the start anchor is only known up to mod 3; the inferred
    #  freq uses the first-calendar-quarter representative (JAN/FEB/MAR)
    gen = pd.date_range("1/1/2000", periods=5, freq=f"{offset_prefix}-{month}")
    index = pd.DatetimeIndex(gen.values)
    expected_month = MONTHS[(gen[0].month - 1) % 3]
    inferred = frequencies.infer_freq(index)
    if offset_prefix == "QS":
        assert inferred == f"QS-{expected_month}"
    else:
        # a BQS range whose stamps all fall on the 1st infers as QS
        assert inferred in (f"BQS-{expected_month}", f"QS-{expected_month}")


def test_infer_freq_multi_quarter_start():
    # GH#63791 the anchor is the first-calendar-quarter month whether the
    #  series starts in January or July
    bdates = pd.date_range("2015-12-31", periods=6, freq="6BME") + offsets.BDay(1)
    assert frequencies.infer_freq(bdates) == "2BQS-JAN"

    for start in ["2016-01-01", "2016-07-01"]:
        dates = pd.DatetimeIndex(pd.date_range(start, periods=6, freq="6MS").values)
        assert frequencies.infer_freq(dates) == "2QS-JAN"


@pytest.mark.parametrize("freq", ["SME", "SMS"])
@pytest.mark.parametrize("start", ["2020-01-01", "2020-01-15", "2020-01-31"])
def test_infer_freq_semi_monthly(freq, start):
    # GH#45819 a semi-monthly index has two distinct deltas, so it never
    #  reached the monthly or daily rules and inference returned None
    index = pd.DatetimeIndex(pd.date_range(start, periods=10, freq=freq).values)

    assert frequencies.infer_freq(index) == freq


def test_infer_freq_semi_monthly_leap_february():
    # GH#45819 the SME anchor is the last day of the month, which varies
    index = pd.DatetimeIndex(pd.date_range("2024-01-15", periods=8, freq="SME").values)

    assert index[3] == pd.Timestamp("2024-02-29")
    assert frequencies.infer_freq(index) == "SME"


def test_infer_freq_semi_monthly_evenly_spaced_keeps_weekly():
    # GH#45819 across a 28-day February the SMS anchors are all 14 days
    #  apart, so the index is also 2W-MON; the fixed-delta rule takes
    #  precedence, as before semi-monthly inference existed
    index = pd.DatetimeIndex(["2021-02-01", "2021-02-15", "2021-03-01", "2021-03-15"])

    assert frequencies.infer_freq(index) == "2W-MON"


@pytest.mark.parametrize(
    "dates",
    [
        # both anchors present but the months do not advance
        ["2020-01-01", "2020-01-15", "2020-02-01", "2020-02-15", "2020-02-01"],
        # anchors do not alternate
        ["2020-01-01", "2020-01-01", "2020-01-15", "2020-02-01"],
        # day 15 present, but the other anchor is not the month end
        ["2020-01-15", "2020-01-20", "2020-02-15", "2020-02-20"],
    ],
)
def test_infer_freq_semi_monthly_negative(dates):
    # GH#45819 these must not be mistaken for a semi-monthly frequency
    index = pd.DatetimeIndex(dates)

    assert frequencies.infer_freq(index) is None


def test_infer_freq_semi_monthly_multiple_not_inferred():
    # GH#45819 a multiple such as 2SME advances two months at a time, which
    #  is not claimed as SME
    index = pd.DatetimeIndex(pd.date_range("2020-01-15", periods=8, freq="2SME").values)

    assert frequencies.infer_freq(index) is None


def test_raise_if_period_index():
    index = pd.period_range(start="1/1/1990", periods=20, freq="M")
    msg = "Check the `freq` attribute instead of using infer_freq"

    with pytest.raises(TypeError, match=msg):
        frequencies.infer_freq(index)


def test_raise_if_too_few():
    index = pd.DatetimeIndex(["12/31/1998", "1/3/1999"])
    msg = "Need at least 3 dates to infer frequency"

    with pytest.raises(ValueError, match=msg):
        frequencies.infer_freq(index)


def test_business_daily():
    index = pd.DatetimeIndex(["01/01/1999", "1/4/1999", "1/5/1999"])
    assert frequencies.infer_freq(index) == "B"


def test_business_daily_look_alike():
    # see gh-16624
    #
    # Do not infer "B when "weekend" (2-day gap) in wrong place.
    index = pd.DatetimeIndex(["12/31/1998", "1/3/1999", "1/4/1999"])
    assert frequencies.infer_freq(index) is None


def test_day_corner():
    index = pd.DatetimeIndex(["1/1/2000", "1/2/2000", "1/3/2000"])
    assert frequencies.infer_freq(index) == "D"


def test_non_datetime_index():
    dates = to_datetime(["1/1/2000", "1/2/2000", "1/3/2000"])
    assert frequencies.infer_freq(dates) == "D"


def test_fifth_week_of_month_infer():
    # see gh-9425
    #
    # Fifth Mondays 16 months apart, with unequal day gaps.
    index = pd.DatetimeIndex(["2022-01-31", "2023-05-29", "2024-09-30"])
    assert frequencies.infer_freq(index) is None


def test_week_of_month_fake():
    # All of these dates are on same day
    # of week and are 4 or 5 weeks apart.
    index = pd.DatetimeIndex(["2013-08-27", "2013-10-01", "2013-10-29", "2013-11-26"])
    assert frequencies.infer_freq(index) != "WOM-4TUE"


@pytest.mark.parametrize(
    "dates",
    [
        # Fourth and fifth Fridays
        ["2024-01-26", "2024-02-23", "2024-03-29"],
        # Third Fridays with March missing
        ["2024-01-19", "2024-02-16", "2024-04-19"],
        # Only the shorter gap is a whole number of days
        ["2024-03-15 10:00", "2024-06-21 09:00", "2024-09-20 09:00"],
        # The first gap rounds to 189 days in floating point
        [
            "2024-03-15 00:00:00.000000000",
            "2024-09-20 00:00:00.000000001",
            "2025-03-21 00:00:00.000000001",
        ],
    ],
)
def test_infer_freq_week_of_month_irregular(dates):
    # GH#73177
    assert frequencies.infer_freq(pd.DatetimeIndex(dates)) is None


@pytest.mark.parametrize("freq", ["2WOM-1MON", "-1WOM-3FRI", "-3WOM-3FRI"])
def test_infer_freq_week_of_month_multiple(freq):
    # GH#73177
    index = pd.date_range("2024-12-20", periods=5, freq=freq)
    assert frequencies.infer_freq(pd.DatetimeIndex(index.values)) == freq


@pytest.mark.parametrize("tz", [None, "America/New_York"])
def test_infer_freq_week_of_month_shift(tz):
    # GH#73177 A monthly frequency expanded four dates to ten
    dates = ["2024-03-15", "2024-06-21", "2024-09-20", "2024-12-20"]
    index = pd.DatetimeIndex(dates, freq="infer", tz=tz)
    expected = pd.date_range("2024-06-21", periods=4, freq="3WOM-3FRI", tz=tz)
    tm.assert_index_equal(index.shift(1), expected, check_freq=True)


def test_fifth_week_of_month():
    # see gh-9425
    #
    # Only supports freq up to WOM-4.
    msg = "Invalid frequency: WOM-5MON"

    with pytest.raises(ValueError, match=msg):
        pd.date_range("2014-01-01", freq="WOM-5MON")


def test_monthly_ambiguous():
    rng = pd.DatetimeIndex(["1/31/2000", "2/29/2000", "3/31/2000"])
    assert rng.inferred_freq == "ME"


def test_annual_ambiguous():
    rng = pd.DatetimeIndex(["1/31/2000", "1/31/2001", "1/31/2002"])
    assert rng.inferred_freq == "YE-JAN"


@pytest.mark.parametrize("count", range(1, 5))
def test_infer_freq_delta(base_delta_code_pair, count):
    b = pd.Timestamp(datetime(2011, 1, 1))
    base_delta, code = base_delta_code_pair

    inc = base_delta * count
    index = pd.DatetimeIndex([b + inc * j for j in range(3)])

    exp_freq = f"{count:d}{code}" if count > 1 else code
    assert frequencies.infer_freq(index) == exp_freq


@pytest.mark.parametrize(
    "constructor",
    [
        lambda now, delta: pd.DatetimeIndex(
            [now + delta * 7] + [now + delta * j for j in range(3)]
        ),
        lambda now, delta: pd.DatetimeIndex(
            [now + delta * j for j in range(3)] + [now + delta * 7]
        ),
    ],
)
def test_infer_freq_custom(base_delta_code_pair, constructor):
    b = pd.Timestamp(datetime(2011, 1, 1))
    base_delta, _ = base_delta_code_pair

    index = constructor(b, base_delta)
    assert frequencies.infer_freq(index) is None


@pytest.mark.parametrize(
    "expected,dates",
    list(
        {
            "YS-JAN": ["2009-01-01", "2010-01-01", "2011-01-01", "2012-01-01"],
            "QE-OCT": ["2009-01-31", "2009-04-30", "2009-07-31", "2009-10-31"],
            "ME": ["2010-11-30", "2010-12-31", "2011-01-31", "2011-02-28"],
            "W-SAT": ["2010-12-25", "2011-01-01", "2011-01-08", "2011-01-15"],
            "D": ["2011-01-01", "2011-01-02", "2011-01-03", "2011-01-04"],
            "h": [
                "2011-12-31 22:00",
                "2011-12-31 23:00",
                "2012-01-01 00:00",
                "2012-01-01 01:00",
            ],
        }.items()
    ),
)
def test_infer_freq_tz(tz_naive_fixture, expected, dates, unit):
    # see gh-7310, GH#55609
    tz = tz_naive_fixture
    idx = pd.DatetimeIndex(dates, tz=tz).as_unit(unit)
    assert idx.inferred_freq == expected


def test_infer_freq_tz_series(tz_naive_fixture):
    # infer_freq should work with both tz-naive and tz-aware series. See gh-52456
    tz = tz_naive_fixture
    idx = pd.date_range("2021-01-01", "2021-01-04", tz=tz)
    series = idx.to_series().reset_index(drop=True)
    inferred_freq = frequencies.infer_freq(series)
    assert inferred_freq == "D"


@pytest.mark.parametrize(
    "date_pair",
    [
        ["2013-11-02", "2013-11-5"],  # Fall DST
        ["2014-03-08", "2014-03-11"],  # Spring DST
        ["2014-01-01", "2014-01-03"],  # Regular Time
    ],
)
@pytest.mark.parametrize(
    "freq",
    ["h", "3h", "10min", "3601s", "3600001ms", "3600000001us", "3600000000001ns"],
)
def test_infer_freq_tz_transition(tz_naive_fixture, date_pair, freq):
    # see gh-8772
    tz = tz_naive_fixture
    idx = pd.date_range(date_pair[0], date_pair[1], freq=freq, tz=tz)
    assert idx.inferred_freq == freq


def test_infer_freq_tz_transition_custom():
    index = pd.date_range("2013-11-03", periods=5, freq="3h").tz_localize(
        "America/Chicago"
    )
    assert index.inferred_freq is None


@pytest.mark.parametrize(
    "data,expected",
    [
        # Hourly freq in a day must result in "h"
        (
            [
                "2014-07-01 09:00",
                "2014-07-01 10:00",
                "2014-07-01 11:00",
                "2014-07-01 12:00",
                "2014-07-01 13:00",
                "2014-07-01 14:00",
            ],
            "h",
        ),
        (
            [
                "2014-07-01 09:00",
                "2014-07-01 10:00",
                "2014-07-01 11:00",
                "2014-07-01 12:00",
                "2014-07-01 13:00",
                "2014-07-01 14:00",
                "2014-07-01 15:00",
                "2014-07-01 16:00",
                "2014-07-02 09:00",
                "2014-07-02 10:00",
                "2014-07-02 11:00",
            ],
            "bh",
        ),
        (
            [
                "2014-07-04 09:00",
                "2014-07-04 10:00",
                "2014-07-04 11:00",
                "2014-07-04 12:00",
                "2014-07-04 13:00",
                "2014-07-04 14:00",
                "2014-07-04 15:00",
                "2014-07-04 16:00",
                "2014-07-07 09:00",
                "2014-07-07 10:00",
                "2014-07-07 11:00",
            ],
            "bh",
        ),
        (
            [
                "2014-07-04 09:00",
                "2014-07-04 10:00",
                "2014-07-04 11:00",
                "2014-07-04 12:00",
                "2014-07-04 13:00",
                "2014-07-04 14:00",
                "2014-07-04 15:00",
                "2014-07-04 16:00",
                "2014-07-07 09:00",
                "2014-07-07 10:00",
                "2014-07-07 11:00",
                "2014-07-07 12:00",
                "2014-07-07 13:00",
                "2014-07-07 14:00",
                "2014-07-07 15:00",
                "2014-07-07 16:00",
                "2014-07-08 09:00",
                "2014-07-08 10:00",
                "2014-07-08 11:00",
                "2014-07-08 12:00",
                "2014-07-08 13:00",
                "2014-07-08 14:00",
                "2014-07-08 15:00",
                "2014-07-08 16:00",
            ],
            "bh",
        ),
    ],
)
def test_infer_freq_business_hour(data, expected):
    # see gh-7905
    idx = pd.DatetimeIndex(data)
    assert idx.inferred_freq == expected


@pytest.mark.parametrize(
    "klass, data",
    [
        # fractional overnight gap: 17.5h, not the 17h of a "bh" day boundary
        (
            pd.DatetimeIndex,
            [
                "2026-01-01 09:00",
                "2026-01-01 10:00",
                "2026-01-01 11:00",
                "2026-01-02 04:30",
                "2026-01-02 05:30",
                "2026-01-02 06:30",
            ],
        ),
        # fractional base step: 1.5h floors to the same 1 as an hourly step
        (
            pd.DatetimeIndex,
            [
                "2026-01-01 09:00",
                "2026-01-01 10:30",
                "2026-01-01 12:00",
                "2026-01-02 05:30",
                "2026-01-02 07:00",
                "2026-01-02 08:30",
            ],
        ),
        # fractional weekend gap: 65.5h, not the 65h of a "bh" weekend
        (
            pd.DatetimeIndex,
            [
                "2026-01-02 09:00",
                "2026-01-02 10:00",
                "2026-01-02 11:00",
                "2026-01-05 04:30",
                "2026-01-05 05:30",
                "2026-01-05 06:30",
            ],
        ),
        # fractional weekend gap: 3.5d, not the 3d of a "B" weekend
        (
            pd.DatetimeIndex,
            [
                "2026-01-01 09:00",
                "2026-01-02 09:00",
                "2026-01-05 21:00",
                "2026-01-06 21:00",
                "2026-01-07 21:00",
                "2026-01-08 21:00",
                "2026-01-09 21:00",
            ],
        ),
        # _TimedeltaFrequencyInferer inherits the same "bh" check
        (
            pd.TimedeltaIndex,
            ["1h", "2h", "3h", "20h30min", "21h30min", "22h30min"],
        ),
    ],
)
def test_infer_freq_fractional_gap(klass, data):
    # GH#68153 a gap that is not a whole number of hours/days must not be
    #  floored into matching the "bh"/"B" delta patterns
    idx = klass(data)
    assert idx.inferred_freq is None


def test_not_monotonic():
    rng = pd.DatetimeIndex(["1/31/2000", "1/31/2001", "1/31/2002"])
    rng = rng[::-1]

    assert rng.inferred_freq == "-1YE-JAN"


def test_non_datetime_index2():
    rng = pd.DatetimeIndex(["1/31/2000", "1/31/2001", "1/31/2002"])
    vals = rng.to_pydatetime()

    result = frequencies.infer_freq(vals)
    assert result == rng.inferred_freq


@pytest.mark.parametrize(
    "idx",
    [
        pd.Index(np.arange(5), dtype=np.int64),
        pd.Index(np.arange(5), dtype=np.float64),
        pd.period_range("2020-01-01", periods=5),
        pd.RangeIndex(5),
    ],
)
def test_invalid_index_types(idx):
    # see gh-48439
    msg = "|".join(
        [
            "cannot infer freq from a non-convertible",
            "Check the `freq` attribute instead of using infer_freq",
        ]
    )

    with pytest.raises(TypeError, match=msg):
        frequencies.infer_freq(idx)


@pytest.mark.skipif(is_platform_windows(), reason="see gh-10822: Windows issue")
def test_invalid_index_types_unicode():
    # see gh-10822
    #
    # Odd error message on conversions to datetime for unicode.
    msg = "Unknown datetime string format"

    with pytest.raises(ValueError, match=msg):
        frequencies.infer_freq(pd.Index(["ZqgszYBfuL"]))


def test_string_datetime_like_compat():
    # see gh-6463
    data = ["2004-01", "2004-02", "2004-03", "2004-04"]

    expected = frequencies.infer_freq(data)
    result = frequencies.infer_freq(pd.Index(data))

    assert result == expected


def test_series():
    # see gh-6407
    s = pd.Series(pd.date_range("20130101", "20130110"))
    inferred = frequencies.infer_freq(s)
    assert inferred == "D"


@pytest.mark.parametrize("end", [10, 10.0])
def test_series_invalid_type(end):
    # see gh-6407
    msg = "cannot infer freq from a non-convertible dtype on a Series"
    s = pd.Series(np.arange(end))

    with pytest.raises(TypeError, match=msg):
        frequencies.infer_freq(s)


def test_series_inconvertible_string(using_infer_string):
    # see gh-6407
    if using_infer_string:
        msg = "cannot infer freq from"

        with pytest.raises(TypeError, match=msg):
            frequencies.infer_freq(pd.Series(["foo", "bar"]))
    else:
        msg = "Unknown datetime string format"

        with pytest.raises(ValueError, match=msg):
            frequencies.infer_freq(pd.Series(["foo", "bar"]))


@pytest.mark.parametrize("freq", [None, "ms"])
def test_series_period_index(freq):
    # see gh-6407
    #
    # Cannot infer on PeriodIndex
    msg = "cannot infer freq from a non-convertible dtype on a Series"
    s = pd.Series(pd.period_range("2013", periods=10, freq=freq))

    with pytest.raises(TypeError, match=msg):
        frequencies.infer_freq(s)


@pytest.mark.parametrize("freq", ["ME", "ms", "s"])
def test_series_datetime_index(freq):
    s = pd.Series(pd.date_range("20130101", periods=10, freq=freq))
    inferred = frequencies.infer_freq(s)
    assert inferred == freq


@pytest.mark.parametrize(
    "offset_func",
    [
        _get_offset,
        lambda freq: pd.date_range("2011-01-01", periods=5, freq=freq),
    ],
)
@pytest.mark.parametrize(
    "freq",
    [
        "WEEKDAY",
        "EOM",
        "W@MON",
        "W@TUE",
        "W@WED",
        "W@THU",
        "W@FRI",
        "W@SAT",
        "W@SUN",
        "QE@JAN",
        "QE@FEB",
        "QE@MAR",
        "YE@JAN",
        "YE@FEB",
        "YE@MAR",
        "YE@APR",
        "YE@MAY",
        "YE@JUN",
        "YE@JUL",
        "YE@AUG",
        "YE@SEP",
        "YE@OCT",
        "YE@NOV",
        "YE@DEC",
        "WOM@1MON",
        "WOM@2MON",
        "WOM@3MON",
        "WOM@4MON",
        "WOM@1TUE",
        "WOM@2TUE",
        "WOM@3TUE",
        "WOM@4TUE",
        "WOM@1WED",
        "WOM@2WED",
        "WOM@3WED",
        "WOM@4WED",
        "WOM@1THU",
        "WOM@2THU",
        "WOM@3THU",
        "WOM@4THU",
        "WOM@1FRI",
        "WOM@2FRI",
        "WOM@3FRI",
        "WOM@4FRI",
    ],
)
def test_legacy_offset_warnings(offset_func, freq):
    with pytest.raises(ValueError, match=INVALID_FREQ_ERR_MSG):
        offset_func(freq)


def test_ms_vs_capital_ms():
    left = _get_offset("ms")
    right = _get_offset("MS")

    assert left == offsets.Milli()
    assert right == offsets.MonthBegin()


def test_infer_freq_non_nano():
    arr = np.arange(10).astype(np.int64).view("M8[s]")
    dta = DatetimeArray._simple_new(arr, dtype=arr.dtype)
    res = frequencies.infer_freq(dta)
    assert res == "s"

    arr2 = arr.view("m8[ms]")
    tda = TimedeltaArray._simple_new(arr2, dtype=arr2.dtype)
    res2 = frequencies.infer_freq(tda)
    assert res2 == "ms"


def test_infer_freq_non_nano_tzaware(tz_aware_fixture):
    tz = tz_aware_fixture

    dti = pd.date_range("2016-01-01", periods=365, freq="B", tz=tz)
    dta = dti._data.as_unit("s")

    res = frequencies.infer_freq(dta)
    assert res == "B"


def test_infer_freq_large_dates():
    # https://github.com/pandas-dev/pandas/pull/65845
    # large dates which would be out of bounds for micro (year > 294_241)
    # (this needs to use a freq that checks the month such as QE to cover the code path)
    dti = pd.date_range(
        pd.Timestamp(np.datetime64(10**13, "s")).normalize(), periods=10, freq="QE"
    )._with_freq(None)

    res = frequencies.infer_freq(dti)
    assert res == "QE-DEC"


@td.skip_if_no("pyarrow")
def test_infer_freq_pyarrow():
    # GH#58403
    data = ["2022-01-01T10:00:00", "2022-01-01T10:00:30", "2022-01-01T10:01:00"]
    pd_series = pd.Series(data).astype("timestamp[s][pyarrow]")
    pd_index = pd.Index(data).astype("timestamp[s][pyarrow]")

    assert frequencies.infer_freq(pd_index.values) == "30s"
    assert frequencies.infer_freq(pd_series.values) == "30s"
    assert frequencies.infer_freq(pd_index) == "30s"
    assert frequencies.infer_freq(pd_series) == "30s"


def test_infer_freq_no_stateful_behavior():
    # GH#55794 infer_freq should not have stateful behavior
    # calling infer_freq on a full index with duplicates should not
    # affect the result of calling it on a slice without duplicates
    times = to_datetime(["2019-01-01", "2019-01-02", "2019-01-03", "2019-01-03"])

    # Before calling infer_freq on full index
    assert frequencies.infer_freq(times[:3]) == "D"

    # Call on full index (which has duplicates, so returns None)
    assert frequencies.infer_freq(times) is None

    # After calling on full index, slice should still return "D"
    assert frequencies.infer_freq(times[:3]) == "D"


class TestInferFreqDeprecation:
    # GH#55504
    def test_infer_freq_warns(self):
        idx = pd.DatetimeIndex(["2018-01-01", "2018-01-02", "2018-01-03"])
        msg = "A future version of pandas will return a BaseOffset"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = frequencies.infer_freq(idx)
        assert result == "D"

    def test_infer_freq_no_warning_on_none(self):
        # No warning when result is None
        idx = pd.DatetimeIndex(["2018-01-01", "2018-01-02", "2018-01-04"])
        with tm.assert_produces_warning(None):
            result = frequencies.infer_freq(idx)
        assert result is None

    def test_inferred_freq_warns(self):
        idx = pd.DatetimeIndex(["2018-01-01", "2018-01-02", "2018-01-03"])
        msg = "A future version of pandas will return a BaseOffset"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = idx.inferred_freq
        assert result == "D"

    def test_inferred_freq_no_warning_on_none(self):
        # No warning when result is None
        idx = pd.DatetimeIndex(["2018-01-01", "2018-01-02", "2018-01-04"])
        with tm.assert_produces_warning(None):
            result = idx.inferred_freq
        assert result is None

    def test_infer_freq_future_option_true(self):
        idx = pd.DatetimeIndex(["2018-01-01", "2018-01-02", "2018-01-03"])
        with pd.option_context("future.infer_freq_returns_offset", True):
            with tm.assert_produces_warning(None):
                result = frequencies.infer_freq(idx)
            assert not isinstance(result, str)
            assert result == offsets.Day()

    def test_inferred_freq_future_option_true(self):
        idx = pd.DatetimeIndex(["2018-01-01", "2018-01-02", "2018-01-03"])
        with pd.option_context("future.infer_freq_returns_offset", True):
            with tm.assert_produces_warning(None):
                result = idx.inferred_freq
            assert not isinstance(result, str)
            assert result == offsets.Day()

    def test_infer_freq_future_option_false(self):
        # False silences the warning and keeps old behavior
        idx = pd.DatetimeIndex(["2018-01-01", "2018-01-02", "2018-01-03"])
        with pd.option_context("future.infer_freq_returns_offset", False):
            with tm.assert_produces_warning(None):
                result = frequencies.infer_freq(idx)
            assert result == "D"

    def test_inferred_freq_future_option_false(self):
        idx = pd.DatetimeIndex(["2018-01-01", "2018-01-02", "2018-01-03"])
        with pd.option_context("future.infer_freq_returns_offset", False):
            with tm.assert_produces_warning(None):
                result = idx.inferred_freq
            assert result == "D"
