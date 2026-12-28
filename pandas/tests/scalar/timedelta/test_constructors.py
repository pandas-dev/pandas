from datetime import timedelta
from itertools import product
import re

import numpy as np
import pytest

from pandas._libs.tslibs import OutOfBoundsTimedelta
from pandas._libs.tslibs.dtypes import NpyDatetimeUnit
from pandas.compat.numpy import (
    is_numpy_dev,
    np_version_gt2_5,
)
from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm


class TestTimedeltaConstructorKeywordBased:
    # Tests for constructing a Timedelta from keywords like the pytimedelta
    # base class
    def test_nanosecond_keyword(self):
        # GH#63216
        td = pd.Timedelta(nanoseconds=1000)
        assert td.unit == "ns"

    def test_noninteger_microseconds(self):
        # GH#63216
        td = pd.Timedelta(microseconds=1.5)
        assert td.unit == "ns"
        assert td == pd.Timedelta(nanoseconds=1500)


class TestTimedeltaConstructorUnitKeyword:
    def test_result_unit(self):
        # Numeric inputs default to microseconds.
        for unit in ["W", "D", "h", "m", "s", "ms", "us"]:
            td = pd.Timedelta(1, unit=unit)
            assert td.unit == "us"

            td = pd.to_timedelta(1, unit=unit)
            assert td.unit == "us"

        # except for nanoseconds
        td = pd.Timedelta(1, unit="ns")
        assert td.unit == "ns"

        td = pd.to_timedelta(1, unit="ns")
        assert td.unit == "ns"

    @pytest.mark.parametrize("unit", ["Y", "y", "M"])
    def test_unit_m_y_raises(self, unit):
        msg = "Units 'M', 'Y', and 'y' are no longer supported"

        with pytest.raises(ValueError, match=msg):
            pd.Timedelta(10, unit)

        with pytest.raises(ValueError, match=msg):
            pd.to_timedelta(10, unit)

        with pytest.raises(ValueError, match=msg):
            pd.to_timedelta([1, 2], unit)

    @pytest.mark.parametrize(
        "unit,unit_depr",
        [
            ("W", "w"),
            ("D", "d"),
            ("min", "MIN"),
            ("s", "S"),
            ("h", "H"),
            ("ms", "MS"),
            ("us", "US"),
        ],
    )
    def test_unit_deprecated(self, unit, unit_depr):
        # GH#52536
        msg = f"'{unit_depr}' is deprecated and will be removed in a future version."

        expected = pd.Timedelta(1, unit=unit)
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = pd.Timedelta(1, unit=unit_depr)
        tm.assert_equal(result, expected)

    @pytest.mark.parametrize(
        "unit, np_unit",
        [("W", "W")]
        + [(value, "D") for value in ["D", "days", "day", "Days", "Day"]]
        + [
            (value, "m")
            for value in [
                "m",
                "minute",
                "min",
                "minutes",
                "Minute",
                "Min",
                "Minutes",
            ]
        ]
        + [
            (value, "s")
            for value in [
                "s",
                "seconds",
                "sec",
                "second",
                "Seconds",
                "Sec",
                "Second",
            ]
        ]
        + [
            (value, "ms")
            for value in [
                "ms",
                "milliseconds",
                "millisecond",
                "milli",
                "millis",
                "Milliseconds",
                "Millisecond",
                "Milli",
                "Millis",
            ]
        ]
        + [
            (value, "us")
            for value in [
                "us",
                "µs",  # U+00B5 MICRO SIGN
                "μs",  # U+03BC GREEK SMALL LETTER MU
                "microseconds",
                "microsecond",
                "micro",
                "micros",
                "Microseconds",
                "Microsecond",
                "Micro",
                "Micros",
            ]
        ]
        + [
            (value, "ns")
            for value in [
                "ns",
                "nanoseconds",
                "nanosecond",
                "nano",
                "nanos",
                "Nanoseconds",
                "Nanosecond",
                "Nano",
                "Nanos",
            ]
        ],
    )
    @pytest.mark.parametrize("wrapper", [np.array, list, pd.Index])
    def test_unit_parser(self, unit, np_unit, wrapper):
        # validate all units, GH 6855, GH 21762, GH 58472
        # array-likes
        exp_unit = "us" if np_unit != "ns" else "ns"
        expected = pd.TimedeltaIndex(
            [np.timedelta64(i, np_unit) for i in np.arange(5).tolist()],
            dtype=f"m8[{exp_unit}]",
        )

        result = pd.to_timedelta(wrapper(range(5)), unit=unit)
        tm.assert_index_equal(result, expected)

        str_repr = [f"{x}{unit}" for x in np.arange(5)]
        result = pd.to_timedelta(wrapper(str_repr))
        tm.assert_index_equal(result, expected.as_unit(exp_unit))
        result = pd.to_timedelta(wrapper(str_repr))
        tm.assert_index_equal(result, expected.as_unit(exp_unit))

        # scalar
        expected = pd.Timedelta(np.timedelta64(2, np_unit)).as_unit(exp_unit)
        result = pd.to_timedelta(2, unit=unit)
        assert result == expected
        result = pd.Timedelta(2, unit=unit)
        assert result == expected

        result = pd.to_timedelta(f"2{unit}")
        assert result == expected
        result = pd.Timedelta(f"2{unit}")
        assert result == expected

    @pytest.mark.parametrize("unit", ["T", "t", "L", "l", "U", "u", "N", "n"])
    def test_unit_T_L_N_U_raises(self, unit):
        msg = f"invalid unit abbreviation: {unit}"
        with pytest.raises(ValueError, match=msg):
            pd.Timedelta(1, unit=unit)

        with pytest.raises(ValueError, match=msg):
            pd.to_timedelta(10, unit)

        with pytest.raises(ValueError, match=msg):
            pd.to_timedelta([1, 2], unit)

    def test_unit_round_float(self):
        # Round numeric inputs follow the integer path.
        td = pd.Timedelta(45.0, unit="s")
        assert td.unit == "us"
        assert td == pd.Timedelta(45, unit="s")

        td = pd.to_timedelta(45.0, unit="s")
        assert td.unit == "us"
        assert td == pd.Timedelta(45, unit="s")

    def test_unit_non_round_float(self):
        # With non-round floats, we have to give nanosecond
        td = pd.Timedelta(45.5, unit="s")
        assert td.unit == "ns"
        assert td == pd.Timedelta(45_500, unit="ms")

        td = pd.to_timedelta(45.5, unit="s")
        assert td.unit == "ns"
        assert td == pd.Timedelta(45_500, unit="ms")

    @pytest.mark.parametrize("val", [np.inf, -np.inf])
    def test_float_inf_raises(self, val):
        # GH#66247 non-finite floats used to raise a bare OverflowError from
        #  int(item); they should raise OutOfBoundsTimedelta (a ValueError)
        #  so that errors="coerce" can catch them.
        msg = "without overflow"
        with pytest.raises(OutOfBoundsTimedelta, match=msg):
            pd.Timedelta(val)

        with pytest.raises(OutOfBoundsTimedelta, match=msg):
            pd.to_timedelta(val)

        assert pd.to_timedelta(val, errors="coerce") is pd.NaT

    def test_round_float_overflow_unit(self):
        # GH#66247 a round float whose value overflows int64 at the requested
        #  unit should raise OutOfBoundsTimedelta, not a bare OverflowError
        #  (the round float is routed through the integer path).
        msg = "without overflow"
        with pytest.raises(OutOfBoundsTimedelta, match=msg):
            pd.Timedelta(1e19, unit="s")

        # matching integer behavior
        with pytest.raises(OutOfBoundsTimedelta, match=msg):
            pd.Timedelta(10**19, unit="s")

    @pytest.mark.parametrize("typ", [int, np.int64, float])
    def test_min_int64_to_nat(self, typ):
        val = typ(-(2**63))
        assert pd.Timedelta(val) is pd.NaT
        assert pd.Timedelta(val, unit="s") is pd.NaT


def test_construct_from_kwargs_overflow():
    # GH#55503
    # Truly out of bounds even at second resolution
    with pytest.raises(OutOfBoundsTimedelta):
        pd.Timedelta(days=10**15)


@pytest.mark.parametrize(
    "kwarg",
    [
        "weeks",
        "days",
        "hours",
        "minutes",
        "seconds",
        "milliseconds",
        "microseconds",
        "nanoseconds",
    ],
)
@pytest.mark.parametrize("val", [np.inf, -np.inf])
def test_construct_from_kwargs_inf(kwarg, val):
    # GH#66823 int() of a non-finite float raised a bare OverflowError, unlike
    #  the positional path, which gives OutOfBoundsTimedelta
    with pytest.raises(OutOfBoundsTimedelta, match="Cannot construct Timedelta"):
        pd.Timedelta(**{kwarg: val})


def test_construct_from_kwargs_non_nano():
    # GH#46587 - kwargs that overflow nanosecond resolution should
    # fall back to coarser resolutions instead of raising
    td = pd.Timedelta(days=365 * 1000)
    assert td.unit == "s"
    assert td.days == 365_000

    td = pd.Timedelta(days=10**6)
    assert td.unit == "s"
    assert td.days == 10**6

    td = pd.Timedelta(minutes=10**9)
    assert td.unit == "s"
    assert td.days == 694444
    assert td.components.hours == 10
    assert td.components.minutes == 40

    # microseconds kwarg -> us resolution
    td = pd.Timedelta(days=365 * 1000, microseconds=1)
    assert td.unit == "us"

    # milliseconds kwarg -> ms resolution
    td = pd.Timedelta(days=365 * 1000, milliseconds=1)
    assert td.unit == "ms"

    # nanoseconds kwarg -> ns when it fits
    td = pd.Timedelta(seconds=1, nanoseconds=1)
    assert td.unit == "ns"


def test_construct_with_weeks_unit_overflow():
    # GH#47268 don't silently wrap around
    msg = "from W to 'us' without overflow"
    with pytest.raises(OutOfBoundsTimedelta, match=msg):
        pd.Timedelta(1000000000000000000, unit="W")

    with pytest.raises(OutOfBoundsTimedelta, match=msg):
        pd.Timedelta(1000000000000000000.0, unit="W")


def test_construct_from_td64_with_unit():
    # ignore the unit, as it may cause silently overflows leading to incorrect
    #  results, and in non-overflow cases is irrelevant GH#46827
    obj = np.timedelta64(123456789000000000, "h")

    msg = "The 'unit' keyword is only used when the Timedelta input is"

    with pytest.raises(OutOfBoundsTimedelta, match="123456789000000000 hours"):
        with tm.assert_produces_warning(UserWarning, match=msg):
            pd.Timedelta(obj, unit="ps")

    with pytest.raises(OutOfBoundsTimedelta, match="123456789000000000 hours"):
        with tm.assert_produces_warning(UserWarning, match=msg):
            pd.Timedelta(obj, unit="ns")

    with pytest.raises(OutOfBoundsTimedelta, match="123456789000000000 hours"):
        pd.Timedelta(obj)


def test_from_td64_retain_resolution():
    # case where we retain millisecond resolution
    obj = np.timedelta64(12345, "ms")

    td = pd.Timedelta(obj)
    assert td._value == obj.view("i8")
    assert td._creso == NpyDatetimeUnit.NPY_FR_ms.value

    # Case where we cast to nearest-supported reso
    obj2 = np.timedelta64(1234, "D")
    td2 = pd.Timedelta(obj2)
    assert td2._creso == NpyDatetimeUnit.NPY_FR_s.value
    assert td2 == obj2
    assert td2.days == 1234

    # Case that _would_ overflow if we didn't support non-nano
    obj3 = np.timedelta64(1000000000000000000, "us")
    td3 = pd.Timedelta(obj3)
    assert td3.total_seconds() == 1000000000000
    assert td3._creso == NpyDatetimeUnit.NPY_FR_us.value


def test_disallow_td64_with_multiplier_unit():
    # GH#25611 matches the Timestamp(np.datetime64) behavior; reading "500m"
    #  as "m" silently divided the value by 500
    td64 = np.timedelta64(1, "500m")
    msg = "np.timedelta64 objects with units containing a multiplier"
    with pytest.raises(ValueError, match=msg):
        pd.Timedelta(td64)


def test_from_pytimedelta_us_reso():
    # pytimedelta has microsecond resolution, so Timedelta(pytd) inherits that
    td = timedelta(days=4, minutes=3)
    result = pd.Timedelta(td)
    assert result.to_pytimedelta() == td
    assert result._creso == NpyDatetimeUnit.NPY_FR_us.value


def test_from_tick_reso():
    tick = pd.offsets.Nano()
    assert pd.Timedelta(tick)._creso == NpyDatetimeUnit.NPY_FR_ns.value

    tick = pd.offsets.Micro()
    assert pd.Timedelta(tick)._creso == NpyDatetimeUnit.NPY_FR_us.value

    tick = pd.offsets.Milli()
    assert pd.Timedelta(tick)._creso == NpyDatetimeUnit.NPY_FR_ms.value

    tick = pd.offsets.Second()
    assert pd.Timedelta(tick)._creso == NpyDatetimeUnit.NPY_FR_s.value

    # everything above Second gets cast to the closest supported reso: second
    tick = pd.offsets.Minute()
    assert pd.Timedelta(tick)._creso == NpyDatetimeUnit.NPY_FR_s.value

    tick = pd.offsets.Hour()
    assert pd.Timedelta(tick)._creso == NpyDatetimeUnit.NPY_FR_s.value

    tick = pd.offsets.Day()
    td = pd.Timedelta(tick)

    assert td == pd.Timedelta(days=1)
    assert td.unit == "s"


def test_construction():
    expected = np.timedelta64(10, "D").astype("m8[us]").view("i8")
    assert pd.Timedelta(10, unit="D")._value == expected
    assert pd.Timedelta(10.0, unit="D")._value == expected
    assert pd.Timedelta("10 days")._value == expected
    assert pd.Timedelta(days=10)._value == expected
    assert pd.Timedelta(days=10.0)._value == expected

    expected += np.timedelta64(10, "s").astype("m8[us]").view("i8")
    assert pd.Timedelta("10 days 00:00:10")._value == expected
    assert pd.Timedelta(days=10, seconds=10)._value == expected
    assert pd.Timedelta(days=10, milliseconds=10 * 1000)._value == expected
    assert pd.Timedelta(days=10, microseconds=10 * 1000 * 1000)._value == expected

    # rounding cases
    assert pd.Timedelta(82739999850000)._value == 82739999850000
    assert "0 days 22:58:59.999850" in str(pd.Timedelta(82739999850000))
    assert pd.Timedelta(123072001000000)._value == 123072001000000
    assert "1 days 10:11:12.001" in str(pd.Timedelta(123072001000000))

    # string conversion with/without leading zero
    # GH#9570
    assert pd.Timedelta("0:00:00") == timedelta(hours=0)
    assert pd.Timedelta("00:00:00") == timedelta(hours=0)
    assert pd.Timedelta("-1:00:00") == -timedelta(hours=1)
    assert pd.Timedelta("-01:00:00") == -timedelta(hours=1)

    # more strings & abbrevs
    # GH#8190
    assert pd.Timedelta("1 h") == timedelta(hours=1)
    assert pd.Timedelta("1 hour") == timedelta(hours=1)
    assert pd.Timedelta("1 hr") == timedelta(hours=1)
    assert pd.Timedelta("1 hours") == timedelta(hours=1)
    assert pd.Timedelta("-1 hours") == -timedelta(hours=1)
    assert pd.Timedelta("1 m") == timedelta(minutes=1)
    assert pd.Timedelta("1.5 m") == timedelta(seconds=90)
    assert pd.Timedelta("1 minute") == timedelta(minutes=1)
    assert pd.Timedelta("1 minutes") == timedelta(minutes=1)
    assert pd.Timedelta("1 s") == timedelta(seconds=1)
    assert pd.Timedelta("1 second") == timedelta(seconds=1)
    assert pd.Timedelta("1 seconds") == timedelta(seconds=1)
    assert pd.Timedelta("1 ms") == timedelta(milliseconds=1)
    assert pd.Timedelta("1 milli") == timedelta(milliseconds=1)
    assert pd.Timedelta("1 millisecond") == timedelta(milliseconds=1)
    assert pd.Timedelta("1 us") == timedelta(microseconds=1)
    assert pd.Timedelta("1 µs") == timedelta(microseconds=1)
    assert pd.Timedelta("1 micros") == timedelta(microseconds=1)
    assert pd.Timedelta("1 microsecond") == timedelta(microseconds=1)
    assert pd.Timedelta("1.5 microsecond") == pd.Timedelta("00:00:00.000001500")
    assert pd.Timedelta("1 ns") == pd.Timedelta("00:00:00.000000001")
    assert pd.Timedelta("1 nano") == pd.Timedelta("00:00:00.000000001")
    assert pd.Timedelta("1 nanosecond") == pd.Timedelta("00:00:00.000000001")

    # combos
    assert pd.Timedelta("10 days 1 hour") == timedelta(days=10, hours=1)
    assert pd.Timedelta("10 days 1 h") == timedelta(days=10, hours=1)
    assert pd.Timedelta("10 days 1 h 1m 1s") == timedelta(
        days=10, hours=1, minutes=1, seconds=1
    )
    assert pd.Timedelta("-10 days 1 h 1m 1s") == -timedelta(
        days=10, hours=1, minutes=1, seconds=1
    )
    assert pd.Timedelta("-10 days 1 h 1m 1s") == -timedelta(
        days=10, hours=1, minutes=1, seconds=1
    )
    assert pd.Timedelta("-10 days 1 h 1m 1s 3us") == -timedelta(
        days=10, hours=1, minutes=1, seconds=1, microseconds=3
    )
    assert pd.Timedelta("-10 days 1 h 1.5m 1s 3us") == -timedelta(
        days=10, hours=1, minutes=1, seconds=31, microseconds=3
    )

    # Currently invalid as it has a - on the hh:mm:dd part
    # (only allowed on the days)
    msg = "only leading negative signs are allowed"
    with pytest.raises(ValueError, match=msg):
        pd.Timedelta("-10 days -1 h 1.5m 1s 3us")

    # only leading neg signs are allowed
    with pytest.raises(ValueError, match=msg):
        pd.Timedelta("10 days -1 h 1.5m 1s 3us")

    # no units specified
    msg = "no units specified"
    with pytest.raises(ValueError, match=msg):
        pd.Timedelta("3.1415")

    # invalid construction
    msg = "cannot construct a Timedelta"
    with pytest.raises(ValueError, match=msg):
        pd.Timedelta()

    msg = "unit abbreviation w/o a number"
    with pytest.raises(ValueError, match=msg):
        pd.Timedelta("foo")

    msg = (
        "cannot construct a Timedelta from the passed arguments, allowed keywords are "
    )
    with pytest.raises(ValueError, match=msg):
        pd.Timedelta(day=10)

    # floats
    expected = np.timedelta64(10, "s").astype("m8[ns]").view("i8") + np.timedelta64(
        500, "ms"
    ).astype("m8[ns]").view("i8")
    assert pd.Timedelta(10.5, unit="s")._value == expected

    # offset
    assert pd.to_timedelta(pd.offsets.Hour(2)) == pd.Timedelta(hours=2)
    assert pd.Timedelta(pd.offsets.Hour(2)) == pd.Timedelta(hours=2)
    assert pd.Timedelta(pd.offsets.Second(2)) == pd.Timedelta(seconds=2)

    # GH#11995: unicode
    expected = pd.Timedelta("1h")
    result = pd.Timedelta("1h")
    assert result == expected
    assert pd.to_timedelta(pd.offsets.Hour(2)) == pd.Timedelta("0 days, 02:00:00")

    msg = "unit abbreviation w/o a number"
    with pytest.raises(ValueError, match=msg):
        pd.Timedelta("foo bar")


@pytest.mark.parametrize(
    "item",
    list(
        {
            "days": "D",
            "seconds": "s",
            "microseconds": "us",
            "milliseconds": "ms",
            "minutes": "m",
            "hours": "h",
            "weeks": "W",
        }.items()
    ),
)
@pytest.mark.parametrize(
    "npdtype", [np.int64, np.int32, np.int16, np.float64, np.float32, np.float16]
)
def test_td_construction_with_np_dtypes(npdtype, item):
    # GH#8757: test construction with np dtypes
    pykwarg, npkwarg = item
    expected = np.timedelta64(1, npkwarg).astype("m8[us]").view("i8")
    assert pd.Timedelta(**{pykwarg: npdtype(1)})._value == expected


@pytest.mark.parametrize(
    "val",
    [
        "1s",
        "-1s",
        "1us",
        "-1us",
        "1 day",
        "-1 day",
        "-23:59:59.999999",
        "-1 days +23:59:59.999999",
        "-1ns",
        "1ns",
        "-23:59:59.999999999",
    ],
)
def test_td_from_repr_roundtrip(val):
    # round-trip both for string and value
    td = pd.Timedelta(val)
    assert pd.Timedelta(td.value) == td

    assert pd.Timedelta(str(td)) == td
    assert pd.Timedelta(td._repr_base(format="all")) == td
    assert pd.Timedelta(td._repr_base()) == td


def test_overflow_on_construction():
    # GH#3374
    value = pd.Timedelta("1day").as_unit("ns")._value * 20169940
    msg = "Cannot cast 1742682816000000000000 from ns to 'ns' without overflow"
    with pytest.raises(OutOfBoundsTimedelta, match=msg):
        pd.Timedelta(value)

    # xref GH#17637
    # used to overflows before we changed output unit to "us"
    td = pd.Timedelta(7 * 19999, unit="D")
    assert td.unit == "us"

    # used to overflow before non-ns support
    td = pd.Timedelta(timedelta(days=13 * 19999))
    assert td._creso == NpyDatetimeUnit.NPY_FR_us.value
    assert td.days == 13 * 19999


@pytest.mark.parametrize(
    "val, unit",
    [
        (15251, "W"),  # 1
        (106752, "D"),  # change from previous:
        (2562048, "h"),  # 0 hours
        (153722868, "m"),  # 13 minutes
        (9223372037, "s"),  # 44 seconds
    ],
)
def test_construction_out_of_bounds_td64ns(val, unit):
    # TODO: parametrize over units just above/below the implementation bounds
    #  once GH#38964 is resolved

    # Timedelta.max is just under 106752 days
    td64 = np.timedelta64(val, unit)
    if is_numpy_dev or np_version_gt2_5:
        # numpy now raises instead of silently overflowing
        with pytest.raises(OverflowError, match="Overflow"):
            td64.astype("m8[ns]")
    else:
        assert td64.astype("m8[ns]").view("i8") < 0  # i.e. naive astype will be wrong

    td = pd.Timedelta(td64)
    if unit != "M":
        # with unit="M" the conversion to "s" is poorly defined
        #  (and numpy issues DeprecationWarning)
        assert td.asm8 == td64
    assert td.asm8.dtype == "m8[s]"
    msg = r"Cannot cast 1067\d\d days .* to unit='ns' without overflow"
    with pytest.raises(OutOfBoundsTimedelta, match=msg):
        td.as_unit("ns")

    # But just back in bounds and we are OK
    one = np.timedelta64(1, unit)
    assert pd.Timedelta(td64 - one) == td64 - one

    td64 = np.timedelta64(-val, unit)
    if is_numpy_dev or np_version_gt2_5:
        with pytest.raises(OverflowError, match="Overflow"):
            td64.astype("m8[ns]")
    else:
        assert td64.astype("m8[ns]").view("i8") > 0  # i.e. naive astype will be wrong

    td2 = pd.Timedelta(td64)
    msg = r"Cannot cast -1067\d\d days .* to unit='ns' without overflow"
    with pytest.raises(OutOfBoundsTimedelta, match=msg):
        td2.as_unit("ns")

    # But just back in bounds and we are OK
    assert pd.Timedelta(td64 + one) == td64 + one


@pytest.mark.parametrize(
    "val, unit",
    [
        (15251 * 10**9, "W"),
        (106752 * 10**9, "D"),
        (2562048 * 10**9, "h"),
        (153722868 * 10**9, "m"),
    ],
)
def test_construction_out_of_bounds_td64s(val, unit):
    td64 = np.timedelta64(val, unit)
    with pytest.raises(OutOfBoundsTimedelta, match=str(td64)):
        pd.Timedelta(td64)

    # But just back in bounds and we are OK
    offset = np.timedelta64(10**9, unit)
    assert pd.Timedelta(td64 - offset) == td64 - offset


@pytest.mark.parametrize(
    "fmt,exp",
    [
        (
            "P6DT0H50M3.010010012S",
            pd.Timedelta(
                days=6,
                minutes=50,
                seconds=3,
                milliseconds=10,
                microseconds=10,
                nanoseconds=12,
            ),
        ),
        (
            "P-6DT0H50M3.010010012S",
            pd.Timedelta(
                days=-6,
                minutes=50,
                seconds=3,
                milliseconds=10,
                microseconds=10,
                nanoseconds=12,
            ),
        ),
        ("P4DT12H30M5S", pd.Timedelta(days=4, hours=12, minutes=30, seconds=5)),
        ("P0DT0H0M0.000000123S", pd.Timedelta(nanoseconds=123)),
        ("P0DT0H0M0.00001S", pd.Timedelta(microseconds=10)),
        ("P0DT0H0M0.001S", pd.Timedelta(milliseconds=1)),
        ("P0DT0H1M0S", pd.Timedelta(minutes=1)),
        ("P1DT25H61M61S", pd.Timedelta(days=1, hours=25, minutes=61, seconds=61)),
        ("PT1S", pd.Timedelta(seconds=1)),
        ("PT0S", pd.Timedelta(seconds=0)),
        ("P1WT0S", pd.Timedelta(days=7, seconds=0)),
        ("P1D", pd.Timedelta(days=1)),
        ("P1DT1H", pd.Timedelta(days=1, hours=1)),
        ("P1W", pd.Timedelta(days=7)),
        ("PT300S", pd.Timedelta(seconds=300)),
        ("P1DT0H0M00000000000S", pd.Timedelta(days=1)),
        ("PT-6H3M", pd.Timedelta(hours=-6, minutes=3)),
        ("-PT6H3M", pd.Timedelta(hours=-6, minutes=-3)),
        ("-PT-6H+3M", pd.Timedelta(hours=6, minutes=-3)),
        # GH#48122, GH#51882 more than two digits, fractions on any unit, comma
        ("PT100H", pd.Timedelta(hours=100)),
        ("PT001H", pd.Timedelta(hours=1)),
        ("PT100M", pd.Timedelta(minutes=100)),
        ("P0DT999H999M999S", pd.Timedelta(hours=999, minutes=999, seconds=999)),
        ("PT3.5H", pd.Timedelta(hours=3.5)),
        ("PT3,5H", pd.Timedelta(hours=3.5)),
        ("PT1.5M", pd.Timedelta(seconds=90)),
        ("PT1,5S", pd.Timedelta(seconds=1.5)),
        ("P1.5D", pd.Timedelta(days=1, hours=12)),
        ("P0.5W", pd.Timedelta(days=3, hours=12)),
        ("PT-0.25H", pd.Timedelta(minutes=-15)),
        ("-PT0.1H", pd.Timedelta(minutes=-6)),
        ("PT-0.1234S", pd.Timedelta(seconds=-0.1234)),
        # 0.72ns rounds to 1ns
        ("PT0.0000000000002H", pd.Timedelta(nanoseconds=1)),
        ("-PT0.0000000000002H", pd.Timedelta(nanoseconds=-1)),
        # more than nanosecond precision rounds, as for "1.0000000005s"
        ("PT1.0000000005S", pd.Timedelta(seconds=1, nanoseconds=1)),
        ("P1DT0H0M0.0000000000000S", pd.Timedelta(days=1)),
    ],
)
def test_iso_constructor(fmt, exp):
    assert pd.Timedelta(fmt) == exp


@pytest.mark.parametrize(
    "fmt",
    [
        "PPPPPPPPPPPP",
        "PDTHMS",
        "P1DT0H0M0.S",
        "P",
        "-P",
        "P1Y",
        "P1DT-1H",  # "-" only on the first component
        # GH#51882 these used to parse, some to a wrong value
        "P1M",  # months, not minutes
        "P1",
        "PT1S1S",
        "PT1H1H",
        "PT1M1H",
        "PT1.5H30M",  # only the last component may have a fraction
        "P1.5DT1H",
        "PT.1S",
        "P1H",
        "P1S",
        "PT1D",
        "P1DT",
        "PTTT1H",
        "P1TD",
        "P1PD",
        "-P-P1D",
    ],
)
def test_iso_constructor_raises(fmt):
    msg = f"Invalid ISO 8601 Duration format - {fmt}"
    with pytest.raises(ValueError, match=msg):
        pd.Timedelta(fmt)


@pytest.mark.parametrize(
    "constructed_td, conversion",
    [
        (pd.Timedelta(nanoseconds=100), "100ns"),
        (
            pd.Timedelta(
                days=1,
                hours=1,
                minutes=1,
                weeks=1,
                seconds=1,
                milliseconds=1,
                microseconds=1,
                nanoseconds=1,
            ),
            694861001001001,
        ),
        (pd.Timedelta(microseconds=1) + pd.Timedelta(nanoseconds=1), "1us1ns"),
        (pd.Timedelta(microseconds=1) - pd.Timedelta(nanoseconds=1), "999ns"),
        (pd.Timedelta(microseconds=1) + 5 * pd.Timedelta(nanoseconds=-2), "990ns"),
    ],
)
def test_td_constructor_on_nanoseconds(constructed_td, conversion):
    # GH#9273
    assert constructed_td == pd.Timedelta(conversion)


def test_td_constructor_value_error():
    msg = "Invalid type <class 'str'>. Must be int or float."
    with pytest.raises(TypeError, match=msg):
        pd.Timedelta(nanoseconds="abc")


def test_timedelta_constructor_identity():
    # Test for #30543
    expected = pd.Timedelta(np.timedelta64(1, "s"))
    result = pd.Timedelta(expected)
    assert result is expected


def test_timedelta_pass_td_and_kwargs_raises():
    # don't silently ignore the kwargs GH#48898
    td = pd.Timedelta(days=1)
    msg = (
        "Cannot pass both a Timedelta input and timedelta keyword arguments, "
        r"got \['days'\]"
    )
    with pytest.raises(ValueError, match=msg):
        pd.Timedelta(td, days=2)


@pytest.mark.filterwarnings(
    "ignore:The 'unit' keyword is only used when the Timedelta input:UserWarning"
)
@pytest.mark.parametrize(
    "constructor, value, unit",
    [
        (pd.Timedelta, "10s", "ms"),
        (pd.to_timedelta, "10s", "ms"),
        (pd.to_timedelta, ["1", 2, 3], "s"),
    ],
)
def test_string_with_unit(constructor, value, unit):
    with pytest.raises(ValueError, match="unit must not be specified"):
        constructor(value, unit=unit)


@pytest.mark.parametrize(
    "value",
    [
        "".join(elements)
        for repetition in (1, 2)
        for elements in product("+-, ", repeat=repetition)
    ],
)
def test_string_without_numbers(value):
    # GH39710 Timedelta input string with only symbols and no digits raises an error
    msg = (
        "symbols w/o a number"
        if value != "--"
        else "only leading negative signs are allowed"
    )
    with pytest.raises(ValueError, match=msg):
        pd.Timedelta(value)


def test_timedelta_new_npnat():
    # GH#48898
    nat = np.timedelta64("NaT", "h")
    assert pd.Timedelta(nat) is pd.NaT


def test_subclass_respected():
    # GH#49579
    class MyCustomTimedelta(pd.Timedelta):
        pass

    td = MyCustomTimedelta("1 minute")
    assert isinstance(td, MyCustomTimedelta)


def test_non_nano_value():
    # https://github.com/pandas-dev/pandas/issues/49076
    result = pd.Timedelta(10, unit="D").as_unit("s").value
    # `.value` shows nanoseconds, even though unit is 's'
    assert result == 864000000000000

    # out-of-nanoseconds-bounds `.value` raises informative message
    msg = (
        r"Cannot convert Timedelta to nanoseconds without overflow. "
        r"Use `.asm8.view\('i8'\)` to cast represent Timedelta in its "
        r"own unit \(here, s\).$"
    )
    td = pd.Timedelta(1_000, "D").as_unit("s") * 1_000
    with pytest.raises(OverflowError, match=msg):
        td.value
    # check that the suggested workaround actually works
    result = td.asm8.view("i8")
    assert result == 86400000000


def test_parsed_unit():
    td = pd.Timedelta("1 Day")
    assert td.unit == "us"

    td = pd.Timedelta("1 Day 2 hours 3 minutes 4 ns")
    assert td.unit == "ns"

    td = pd.Timedelta("1 Day 2:03:04.012345")
    assert td.unit == "us"

    td = pd.Timedelta("1 Day 2:03:04.012345000")
    assert td.unit == "ns"

    # 7 digits after the decimal
    td = pd.Timedelta("1 Day 2:03:04.0123450")
    assert td.unit == "ns"


def test_timedelta_resolution_consistent_arg_styles():
    # GH#33992 - Timedelta resolution should be the same regardless
    # of whether the value is passed positionally or as a keyword
    td_positional = pd.Timedelta(1 / 128, "seconds")
    td_keyword = pd.Timedelta(seconds=1 / 128)
    assert td_positional == td_keyword
    assert td_positional.unit == td_keyword.unit


@pytest.mark.parametrize(
    "value, leftover",
    [
        ("3:25:00 AM", "AM"),
        ("3:25:00 pm", "pm"),
        ("1 days 12:30:00 PM", "PM"),
        ("3:25:00.5 AM", "AM"),
        ("3:25:00 foo", "foo"),
        ("3:25:00xyz", "xyz"),
        ("3:25:00 A", "A"),
    ],
)
def test_construction_trailing_characters_raises(value, leftover):
    # GH#18793 trailing characters after hh:mm:ss used to be silently dropped,
    #  so that "3:25:00 PM" parsed the same as "3:25:00"
    msg = f"unexpected characters, {leftover}, after hh:mm:ss format, received: {value}"
    with pytest.raises(ValueError, match=re.escape(msg)):
        pd.Timedelta(value)

    with pytest.raises(ValueError, match=re.escape(msg)):
        pd.to_timedelta([value])

    result = pd.to_timedelta([value], errors="coerce")
    tm.assert_index_equal(result, pd.TimedeltaIndex([pd.NaT]))


@pytest.mark.parametrize(
    "value",
    [
        "00:00:01,5",
        "0 days 00:00:01,500",
        "-1 days 01:02:03,456789123",
        # more than 6 decimals infers "ns" even without sub-microsecond content
        "00:00:01,123456000",
    ],
)
def test_construction_comma_decimal_seconds(value):
    # GH#71877 a comma between digits in the seconds field is a decimal point
    expected = pd.Timedelta(value.replace(",", "."))
    result = pd.Timedelta(value)
    assert result == expected
    assert result.unit == expected.unit

    result = pd.to_timedelta([value])
    tm.assert_index_equal(result, pd.TimedeltaIndex([expected]))


@pytest.mark.parametrize("value", ["1,5 days", "1,234 days", "1,5s", "1,5", "1:02,5"])
def test_construction_comma_between_digits_raises(value):
    # GH#71877 outside the seconds field, decimal vs thousands comma is ambiguous
    msg = re.escape(
        "a comma between digits is only allowed as the decimal point of "
        f"hh:mm:ss, received: {value}"
    )
    with pytest.raises(ValueError, match=msg):
        pd.Timedelta(value)

    with pytest.raises(ValueError, match=msg):
        pd.to_timedelta([value])


@pytest.mark.parametrize(
    "value, expected",
    [
        ("1 day, 0:00:05", pd.Timedelta(days=1, seconds=5)),
        ("1 day,0:00:05", pd.Timedelta(days=1, seconds=5)),
        ("1D,2h", pd.Timedelta(days=1, hours=2)),
        (str(timedelta(days=-1, seconds=5)), pd.Timedelta(days=-1, seconds=5)),
    ],
)
def test_construction_comma_separator(value, expected):
    # GH#71877 other commas are still skipped, so str(timedelta) round-trips
    assert pd.Timedelta(value) == expected


@pytest.mark.parametrize(
    "value, msg",
    [
        # a single term is out of range, so cast_from_unit raises before
        #  the total is checked
        ("1000000 days", "cannot convert input 1000000.0 with the unit 'D'"),
        ("99999999999999999999ns", "cannot convert input 1e+20 with the unit 'ns'"),
        # the total is out of range
        ("P106752D", "Out of bounds nanosecond timedelta: 'P106752D'"),
        ("-P200000D", "Out of bounds nanosecond timedelta: '-P200000D'"),
        (
            "99999999999999999999:00:00",
            "Out of bounds nanosecond timedelta: '99999999999999999999:00:00'",
        ),
        (
            "106751 days 106751 days",
            "Out of bounds nanosecond timedelta: '106751 days 106751 days'",
        ),
        (
            "2562047:47:16.854775808",
            "Out of bounds nanosecond timedelta: '2562047:47:16.854775808'",
        ),
        # the total is exactly NPY_NAT, one below the representable range
        (
            "-2562047:47:16.854775808",
            "Out of bounds nanosecond timedelta: '-2562047:47:16.854775808'",
        ),
        (
            "-P106751DT23H47M16.854775808S",
            "Out of bounds nanosecond timedelta: '-P106751DT23H47M16.854775808S'",
        ),
    ],
)
def test_construction_string_out_of_bounds(value, msg):
    # GH#68560 these used to raise OutOfBoundsDatetime or a bare OverflowError,
    #  or silently wrap the int64 nanosecond total and return a wrong value
    with pytest.raises(OutOfBoundsTimedelta, match=re.escape(msg)):
        pd.Timedelta(value)

    with pytest.raises(OutOfBoundsTimedelta, match=re.escape(msg)):
        pd.to_timedelta([value])

    assert pd.to_timedelta(value, errors="coerce") is pd.NaT

    result = pd.to_timedelta([value], errors="coerce")
    tm.assert_index_equal(result, pd.TimedeltaIndex([pd.NaT]))


@pytest.mark.parametrize(
    "value, expected",
    [
        ("2562047:47:16.854775807", pd.Timedelta(2**63 - 1, "ns")),
        ("-2562047:47:16.854775807", pd.Timedelta(-(2**63) + 1, "ns")),
        ("106751 days 23:47:16.854775807", pd.Timedelta(2**63 - 1, "ns")),
        ("P106751DT23H47M16.854775807S", pd.Timedelta(2**63 - 1, "ns")),
        # GH#51882 Timedelta.min, as isoformat writes it
        ("P-106752DT0H12M43.145224193S", pd.Timedelta(-(2**63) + 1, "ns")),
        # GH#68560 the leading "-" applies to every term until the first ":",
        #  so the running total can leave the range and be brought back
        (
            "-106751 days 106751 days 2562001:00:00",
            pd.Timedelta(-9223369200000000000, "ns"),
        ),
    ],
)
def test_construction_string_at_bounds(value, expected):
    # GH#68560 the total's range check must not reject a representable value
    assert pd.Timedelta(value) == expected
