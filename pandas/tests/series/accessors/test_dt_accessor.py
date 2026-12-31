import calendar
from datetime import (
    date,
    datetime,
    time,
    timedelta,
    timezone,
)
import locale

from dateutil.tz import (
    tzlocal,
    tzstr,
)
import numpy as np
import pytest

from pandas._libs.tslibs.timezones import maybe_get_tz
from pandas.errors import (
    NullFrequencyError,
    Pandas4Warning,
)

from pandas.core.dtypes.common import (
    is_integer_dtype,
    is_list_like,
)

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays import (
    DatetimeArray,
    PeriodArray,
    TimedeltaArray,
)

# GH#46768 - deprecated aliases that should be skipped in property access tests
_deprecated_dt_attrs = {"dayofweek", "dayofyear", "daysinmonth", "weekday"}

ok_for_period = PeriodArray._datetimelike_ops + list(_deprecated_dt_attrs)
ok_for_period_methods = ["strftime", "to_timestamp", "asfreq", "shift"]
# ``freq`` is exposed on the dt accessor (DatetimeProperties) but lives there
# directly rather than on the underlying array, so add it explicitly.
ok_for_dt = [*DatetimeArray._datetimelike_ops, "freq", *list(_deprecated_dt_attrs)]
ok_for_dt_methods = [
    "to_period",
    "to_pydatetime",
    "tz_localize",
    "tz_convert",
    "normalize",
    "strftime",
    "round",
    "floor",
    "ceil",
    "day_name",
    "month_name",
    "isocalendar",
    "as_unit",
    "shift",
]
ok_for_td = [*TimedeltaArray._datetimelike_ops, "freq"]
ok_for_td_methods = [
    "components",
    "to_pytimedelta",
    "total_seconds",
    "round",
    "floor",
    "ceil",
    "as_unit",
    "shift",
]


def get_dir(ser):
    # check limited display api
    results = [r for r in ser.dt.__dir__() if not r.startswith("_")]
    return sorted(set(results))


class TestSeriesDatetimeValues:
    def _compare(self, ser, name):
        # GH 7207, 11128
        # test .dt namespace accessor

        def get_expected(ser, prop):
            result = getattr(pd.Index(ser._values), prop)
            if isinstance(result, np.ndarray):
                if is_integer_dtype(result):
                    result = result.astype("int64")
            elif not is_list_like(result) or isinstance(result, pd.DataFrame):
                return result
            return pd.Series(result, index=ser.index, name=ser.name)

        left = getattr(ser.dt, name)
        right = get_expected(ser, name)
        if not (is_list_like(left) and is_list_like(right)):
            assert left == right
        elif isinstance(left, pd.DataFrame):
            tm.assert_frame_equal(left, right)
        else:
            tm.assert_series_equal(left, right)

    @pytest.mark.parametrize("freq", ["D", "s", "ms"])
    def test_dt_namespace_accessor_datetime64(self, freq):
        # GH#7207, GH#11128
        # test .dt namespace accessor

        # datetimeindex
        dti = pd.date_range("20130101", periods=5, freq=freq)
        ser = pd.Series(dti, name="xxx")

        for prop in ok_for_dt:
            # we test freq below; GH#46768 skip deprecated aliases
            if prop == "freq" or prop in _deprecated_dt_attrs:
                continue
            self._compare(ser, prop)

        for prop in ok_for_dt_methods:
            getattr(ser.dt, prop)

        result = ser.dt.to_pydatetime()
        assert isinstance(result, pd.Series)
        assert result.dtype == object

        result = ser.dt.tz_localize("America/New_York")
        exp_values = pd.DatetimeIndex(ser.values).tz_localize("America/New_York")
        expected = pd.Series(exp_values, index=ser.index, name="xxx")
        tm.assert_series_equal(result, expected)

        tz_result = result.dt.tz
        assert str(tz_result) == "America/New_York"
        msg = "A future version of pandas will return a BaseOffset"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            freq_result = ser.dt.freq
        assert freq_result == pd.DatetimeIndex(ser.values, freq="infer").freq

        # let's localize, then convert
        result = ser.dt.tz_localize("UTC").dt.tz_convert("America/New_York")
        exp_values = (
            pd.DatetimeIndex(ser.values)
            .tz_localize("UTC")
            .tz_convert("America/New_York")
        )
        expected = pd.Series(exp_values, index=ser.index, name="xxx")
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("dtype", [None, "pyarrow"])
    @pytest.mark.parametrize("tz", [None, "America/New_York"])
    def test_to_pydatetime_preserves_index_and_name(self, dtype, tz):
        if dtype == "pyarrow":
            pytest.importorskip("pyarrow")
            dtype = (
                f"timestamp[ns, {tz}][pyarrow]"
                if tz is not None
                else "timestamp[ns][pyarrow]"
            )
        ser = pd.Series(
            pd.date_range("2013-01-01", periods=2, tz=tz),
            index=pd.Index([10, 11]),
            name="dates",
            dtype=dtype,
        )
        result = ser.dt.to_pydatetime()
        expected = pd.Series(
            [value.to_pydatetime() for value in ser],
            index=ser.index,
            name=ser.name,
            dtype=object,
        )
        tm.assert_series_equal(result, expected)

    def test_dt_namespace_accessor_datetime64tz(self):
        # GH#7207, GH#11128
        # test .dt namespace accessor

        # datetimeindex with tz
        dti = pd.date_range("20130101", periods=5, tz="America/New_York")
        ser = pd.Series(dti, name="xxx")
        for prop in ok_for_dt:
            # we test freq below; GH#46768 skip deprecated aliases
            if prop == "freq" or prop in _deprecated_dt_attrs:
                continue
            self._compare(ser, prop)

        for prop in ok_for_dt_methods:
            getattr(ser.dt, prop)

        result = ser.dt.to_pydatetime()
        assert isinstance(result, pd.Series)
        assert result.dtype == object

        result = ser.dt.tz_convert("CET")
        expected = pd.Series(ser._values.tz_convert("CET"), index=ser.index, name="xxx")
        tm.assert_series_equal(result, expected)

        tz_result = result.dt.tz
        assert str(tz_result) == "CET"
        msg = "A future version of pandas will return a BaseOffset"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            freq_result = ser.dt.freq

        assert freq_result == pd.DatetimeIndex(ser.array._ndarray, freq="infer").freq

    def test_dt_namespace_accessor_timedelta(self):
        # GH#7207, GH#11128
        # test .dt namespace accessor

        # timedelta index
        cases = [
            pd.Series(
                pd.timedelta_range("1 day", periods=5), index=list("abcde"), name="xxx"
            ),
            pd.Series(
                pd.timedelta_range("1 day 01:23:45", periods=5, freq="s"), name="xxx"
            ),
            pd.Series(
                pd.timedelta_range("2 days 01:23:45.012345", periods=5, freq="ms"),
                name="xxx",
            ),
        ]
        for ser in cases:
            for prop in ok_for_td:
                # we test freq below
                if prop != "freq":
                    self._compare(ser, prop)

            for prop in ok_for_td_methods:
                getattr(ser.dt, prop)

            result = ser.dt.components
            assert isinstance(result, pd.DataFrame)
            tm.assert_index_equal(result.index, ser.index)

            msg = "The behavior of TimedeltaProperties.to_pytimedelta is deprecated"
            with tm.assert_produces_warning(Pandas4Warning, match=msg):
                result = ser.dt.to_pytimedelta()
            assert isinstance(result, np.ndarray)
            assert result.dtype == object

            result = ser.dt.total_seconds()
            assert isinstance(result, pd.Series)
            assert result.dtype == "float64"

            msg = "A future version of pandas will return a BaseOffset"
            with tm.assert_produces_warning(Pandas4Warning, match=msg):
                freq_result = ser.dt.freq
            assert freq_result == pd.TimedeltaIndex(ser.values, freq="infer").freq

    def test_dt_namespace_accessor_period(self):
        # GH#7207, GH#11128
        # test .dt namespace accessor

        # periodindex
        pi = pd.period_range("20130101", periods=5, freq="D")
        ser = pd.Series(pi, name="xxx")

        for prop in ok_for_period:
            # we test freq below; GH#46768 skip deprecated aliases
            if prop == "freq" or prop in _deprecated_dt_attrs:
                continue
            self._compare(ser, prop)

        for prop in ok_for_period_methods:
            getattr(ser.dt, prop)

        freq_result = ser.dt.freq
        assert freq_result == pd.PeriodIndex(ser.to_numpy()).freq

    def test_dt_namespace_accessor_index_and_values(self):
        # both
        index = pd.date_range("20130101", periods=3, freq="D")
        dti = pd.date_range("20140204", periods=3, freq="s")
        ser = pd.Series(dti, index=index, name="xxx")
        exp = pd.Series(
            np.array([2014, 2014, 2014], dtype="int32"), index=index, name="xxx"
        )
        tm.assert_series_equal(ser.dt.year, exp)

        exp = pd.Series(np.array([2, 2, 2], dtype="int32"), index=index, name="xxx")
        tm.assert_series_equal(ser.dt.month, exp)

        exp = pd.Series(np.array([0, 1, 2], dtype="int32"), index=index, name="xxx")
        tm.assert_series_equal(ser.dt.second, exp)

        exp = pd.Series([ser.iloc[0]] * 3, index=index, name="xxx")
        tm.assert_series_equal(ser.dt.normalize(), exp)

    def test_dt_accessor_limited_display_api(self):
        # tznaive
        ser = pd.Series(pd.date_range("20130101", periods=5, freq="D"), name="xxx")
        results = get_dir(ser)
        tm.assert_almost_equal(results, sorted(set(ok_for_dt + ok_for_dt_methods)))

        # tzaware
        ser = pd.Series(
            pd.date_range("2015-01-01", "2016-01-01", freq="min"), name="xxx"
        )
        ser = ser.dt.tz_localize("UTC").dt.tz_convert("America/Chicago")
        results = get_dir(ser)
        tm.assert_almost_equal(results, sorted(set(ok_for_dt + ok_for_dt_methods)))

        # Period
        idx = pd.period_range("20130101", periods=5, freq="D", name="xxx")
        ser = pd.Series(idx)
        results = get_dir(ser)
        tm.assert_almost_equal(
            results, sorted(set(ok_for_period + ok_for_period_methods))
        )

    def test_dt_accessor_ambiguous_freq_conversions(self):
        # GH#11295
        # ambiguous time error on the conversions
        ser = pd.Series(
            pd.date_range("2015-01-01", "2016-01-01", freq="min"), name="xxx"
        )
        ser = ser.dt.tz_localize("UTC").dt.tz_convert("America/Chicago")

        exp_values = pd.date_range(
            "2015-01-01", "2016-01-01", freq="min", tz="UTC"
        ).tz_convert("America/Chicago")
        # freq not preserved by tz_localize above
        exp_values = exp_values._with_freq(None)
        expected = pd.Series(exp_values, name="xxx")
        tm.assert_series_equal(ser, expected)

    def test_dt_accessor_not_writeable(self):
        # no setting allowed
        ser = pd.Series(pd.date_range("20130101", periods=5, freq="D"), name="xxx")
        with pytest.raises(ValueError, match="modifications"):
            ser.dt.hour = 5

        # trying to set a copy
        with tm.raises_chained_assignment_error():
            ser.dt.hour[0] = 5

    @pytest.mark.parametrize(
        "method, dates",
        [
            ["round", ["2012-01-02", "2012-01-02", "2012-01-01"]],
            ["floor", ["2012-01-01", "2012-01-01", "2012-01-01"]],
            ["ceil", ["2012-01-02", "2012-01-02", "2012-01-02"]],
        ],
    )
    def test_dt_round(self, method, dates):
        # round
        ser = pd.Series(
            pd.to_datetime(
                ["2012-01-01 13:00:00", "2012-01-01 12:01:00", "2012-01-01 08:00:00"]
            ),
            name="xxx",
        )
        result = getattr(ser.dt, method)("D")
        expected = pd.Series(pd.to_datetime(dates), name="xxx")
        tm.assert_series_equal(result, expected)

    def test_dt_round_tz(self):
        ser = pd.Series(
            pd.to_datetime(
                ["2012-01-01 13:00:00", "2012-01-01 12:01:00", "2012-01-01 08:00:00"]
            ),
            name="xxx",
        )
        result = (
            ser.dt.tz_localize("UTC").dt.tz_convert("America/New_York").dt.round("D")
        )

        exp_values = pd.to_datetime(
            ["2012-01-01", "2012-01-01", "2012-01-01"]
        ).tz_localize("America/New_York")
        expected = pd.Series(exp_values, name="xxx")
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("method", ["ceil", "round", "floor"])
    def test_dt_round_tz_ambiguous(self, method):
        # GH 18946 round near "fall back" DST
        df1 = pd.DataFrame(
            [
                pd.to_datetime("2017-10-29 02:00:00+02:00", utc=True),
                pd.to_datetime("2017-10-29 02:00:00+01:00", utc=True),
                pd.to_datetime("2017-10-29 03:00:00+01:00", utc=True),
            ],
            columns=["date"],
        )
        df1["date"] = df1["date"].dt.tz_convert("Europe/Madrid")
        # infer
        result = getattr(df1.date.dt, method)("h", ambiguous="infer")
        expected = df1["date"]
        tm.assert_series_equal(result, expected)

        # bool-array
        result = getattr(df1.date.dt, method)("h", ambiguous=[True, False, False])
        tm.assert_series_equal(result, expected)

        # NaT
        result = getattr(df1.date.dt, method)("h", ambiguous="NaT")
        expected = df1["date"].copy()
        expected.iloc[0:2] = pd.NaT
        tm.assert_series_equal(result, expected)

        # raise
        with tm.external_error_raised(ValueError):
            getattr(df1.date.dt, method)("h", ambiguous="raise")

    @pytest.mark.parametrize(
        "method, ts_str, freq",
        [
            ["ceil", "2018-03-11 01:59:00-0600", "5min"],
            ["round", "2018-03-11 01:59:00-0600", "5min"],
            ["floor", "2018-03-11 03:01:00-0500", "2h"],
        ],
    )
    def test_dt_round_tz_nonexistent(self, method, ts_str, freq):
        # GH 23324 round near "spring forward" DST
        ser = pd.Series([pd.Timestamp(ts_str, tz="America/Chicago").as_unit("s")])
        result = getattr(ser.dt, method)(freq, nonexistent="shift_forward")
        expected = pd.Series(
            [pd.Timestamp("2018-03-11 03:00:00", tz="America/Chicago").as_unit("s")]
        )
        tm.assert_series_equal(result, expected)

        result = getattr(ser.dt, method)(freq, nonexistent="NaT")
        expected = pd.Series([pd.NaT]).dt.tz_localize(result.dt.tz)
        tm.assert_series_equal(result, expected)

        with pytest.raises(ValueError, match="2018-03-11 02:00:00"):
            getattr(ser.dt, method)(freq, nonexistent="raise")

    @pytest.mark.parametrize("freq", ["ns", "us", "1000us"])
    def test_dt_round_nonnano_higher_resolution_no_op(self, freq):
        # GH 52761
        ser = pd.Series(
            ["2020-05-31 08:00:00", "2000-12-31 04:00:05", "1800-03-14 07:30:20"],
            dtype="datetime64[ms]",
        )
        expected = ser.copy()
        result = ser.dt.round(freq)
        tm.assert_series_equal(result, expected)

        assert not np.shares_memory(ser.array._ndarray, result.array._ndarray)

    def test_dt_namespace_accessor_categorical(self):
        # GH 19468
        dti = pd.DatetimeIndex(["20171111", "20181212"]).repeat(2)
        ser = pd.Series(pd.Categorical(dti), name="foo")
        result = ser.dt.year
        expected = pd.Series([2017, 2017, 2018, 2018], dtype="int32", name="foo")
        tm.assert_series_equal(result, expected)

    def test_dt_tz_localize_categorical(self, tz_aware_fixture):
        # GH 27952
        tz = tz_aware_fixture
        datetimes = pd.Series(
            ["2019-01-01", "2019-01-01", "2019-01-02"], dtype="datetime64[ns]"
        )
        categorical = datetimes.astype("category")
        result = categorical.dt.tz_localize(tz)
        expected = datetimes.dt.tz_localize(tz)
        tm.assert_series_equal(result, expected)

    def test_dt_tz_convert_categorical(self, tz_aware_fixture):
        # GH 27952
        tz = tz_aware_fixture
        datetimes = pd.Series(
            ["2019-01-01", "2019-01-01", "2019-01-02"], dtype="datetime64[ns, MET]"
        )
        categorical = datetimes.astype("category")
        result = categorical.dt.tz_convert(tz)
        expected = datetimes.dt.tz_convert(tz)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("accessor", ["year", "month", "day"])
    def test_dt_other_accessors_categorical(self, accessor):
        # GH 27952
        datetimes = pd.Series(
            ["2018-01-01", "2018-01-01", "2019-01-02"], dtype="datetime64[ns]"
        )
        categorical = datetimes.astype("category")
        result = getattr(categorical.dt, accessor)
        expected = getattr(datetimes.dt, accessor)
        tm.assert_series_equal(result, expected)

    def test_dt_accessor_no_new_attributes(self):
        # https://github.com/pandas-dev/pandas/issues/10673
        ser = pd.Series(pd.date_range("20130101", periods=5, freq="D"))
        with pytest.raises(AttributeError, match="You cannot add any new attribute"):
            ser.dt.xlabel = "a"

    @pytest.mark.parametrize(
        "time_locale",
        [None, *tm.get_locales()],
    )
    def test_dt_accessor_datetime_name_accessors(self, time_locale):
        # Test Monday -> Sunday and January -> December, in that sequence
        if time_locale is None:
            # If the time_locale is None, day-name and month_name should
            # return the english attributes
            expected_days = [
                "Monday",
                "Tuesday",
                "Wednesday",
                "Thursday",
                "Friday",
                "Saturday",
                "Sunday",
            ]
            expected_months = [
                "January",
                "February",
                "March",
                "April",
                "May",
                "June",
                "July",
                "August",
                "September",
                "October",
                "November",
                "December",
            ]
        else:
            with tm.set_locale(time_locale, locale.LC_TIME):
                expected_days = calendar.day_name[:]
                expected_months = calendar.month_name[1:]

        ser = pd.Series(
            pd.date_range(freq="D", start=datetime(1998, 1, 1), periods=365)
        )
        english_days = [
            "Monday",
            "Tuesday",
            "Wednesday",
            "Thursday",
            "Friday",
            "Saturday",
            "Sunday",
        ]
        for day, name, eng_name in zip(
            range(4, 11), expected_days, english_days, strict=True
        ):
            name = name.capitalize()
            assert ser.dt.day_name(locale=time_locale)[day] == name
            assert ser.dt.day_name(locale=None)[day] == eng_name
        ser = pd.concat([ser, pd.Series([pd.NaT])])
        assert np.isnan(ser.dt.day_name(locale=time_locale).iloc[-1])

        ser = pd.Series(pd.date_range(freq="ME", start="2012", end="2013"))
        result = ser.dt.month_name(locale=time_locale)
        expected = pd.Series([month.capitalize() for month in expected_months])
        tm.assert_series_equal(result, expected)

        for s_date, expected in zip(ser, expected_months, strict=True):
            result = s_date.month_name(locale=time_locale)
            assert result == expected.capitalize()

        ser = pd.concat([ser, pd.Series([pd.NaT])])
        assert np.isnan(ser.dt.month_name(locale=time_locale).iloc[-1])

    def test_strftime(self):
        # GH 10086
        ser = pd.Series(pd.date_range("20130101", periods=5))
        result = ser.dt.strftime("%Y/%m/%d")
        expected = pd.Series(
            ["2013/01/01", "2013/01/02", "2013/01/03", "2013/01/04", "2013/01/05"]
        )
        tm.assert_series_equal(result, expected)

        ser = pd.Series(pd.date_range("2015-02-03 11:22:33.4567", periods=5))
        result = ser.dt.strftime("%Y/%m/%d %H-%M-%S")
        expected = pd.Series(
            [
                "2015/02/03 11-22-33",
                "2015/02/04 11-22-33",
                "2015/02/05 11-22-33",
                "2015/02/06 11-22-33",
                "2015/02/07 11-22-33",
            ]
        )
        tm.assert_series_equal(result, expected)

        ser = pd.Series(pd.period_range("20130101", periods=5))
        result = ser.dt.strftime("%Y/%m/%d")
        expected = pd.Series(
            ["2013/01/01", "2013/01/02", "2013/01/03", "2013/01/04", "2013/01/05"]
        )
        tm.assert_series_equal(result, expected)

        ser = pd.Series(
            pd.period_range("2015-02-03 11:22:33.4567", periods=5, freq="s")
        )
        result = ser.dt.strftime("%Y/%m/%d %H-%M-%S")
        expected = pd.Series(
            [
                "2015/02/03 11-22-33",
                "2015/02/03 11-22-34",
                "2015/02/03 11-22-35",
                "2015/02/03 11-22-36",
                "2015/02/03 11-22-37",
            ]
        )
        tm.assert_series_equal(result, expected)

    def test_strftime_dt64_days(self):
        ser = pd.Series(pd.date_range("20130101", periods=5))
        ser.iloc[0] = pd.NaT
        result = ser.dt.strftime("%Y/%m/%d")
        expected = pd.Series(
            [np.nan, "2013/01/02", "2013/01/03", "2013/01/04", "2013/01/05"]
        )
        tm.assert_series_equal(result, expected)

        datetime_index = pd.date_range("20150301", periods=5)
        result = datetime_index.strftime("%Y/%m/%d")

        expected = pd.Index(
            ["2015/03/01", "2015/03/02", "2015/03/03", "2015/03/04", "2015/03/05"],
        )
        # dtype may be S10 or U10 depending on python version
        tm.assert_index_equal(result, expected)

    def test_strftime_period_days(self, using_infer_string):
        period_index = pd.period_range("20150301", periods=5)
        result = period_index.strftime("%Y/%m/%d")
        expected = pd.Index(
            ["2015/03/01", "2015/03/02", "2015/03/03", "2015/03/04", "2015/03/05"],
            dtype="=U10",
        )
        if using_infer_string:
            expected = expected.astype(pd.StringDtype(na_value=np.nan))
        tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize("tz", [None, "America/New_York"])
    @pytest.mark.parametrize(
        "fmt, expected",
        [
            ("{%Y}", "{2024}"),
            ("100%% %Y", "100% 2024"),
            ("%Y%", "2024%"),
            ("%d日%H時", "01日05時"),
            ("%S.%f", "00.123456"),
            ("100%%", "100%"),
            ("abc", "abc"),
        ],
    )
    def test_strftime_literals(self, tz, fmt, expected):
        # Literal text around directives should be preserved
        ser = pd.Series(
            pd.date_range("2024-01-01 05:00:00.123456", periods=3, freq="min", tz=tz)
        )
        result = ser.dt.strftime(fmt)
        tm.assert_series_equal(result, pd.Series([expected] * 3))

    def test_strftime_dt64_year_lt_1000(self):
        # GH#58179, GH#64609 the directive-map fast path must zero-pad %Y to
        #  a minimum of 4 digits for years < 1000, matching datetime.strftime
        ser = pd.Series(
            np.array(
                ["0005-06-15", "0099-01-01", "0999-12-31", "2024-03-02"],
                dtype="M8[s]",
            )
        )
        result = ser.dt.strftime("%Y")
        expected = pd.Series(["0005", "0099", "0999", "2024"])
        tm.assert_series_equal(result, expected)

        # composite format still routes through the directive-map fast path
        result = ser.dt.strftime("%Y/%m/%d")
        expected = pd.Series(["0005/06/15", "0099/01/01", "0999/12/31", "2024/03/02"])
        tm.assert_series_equal(result, expected)

    def test_strftime_dt64_default_formats_year_lt_1000(self):
        # GH#58179 the default-format fast paths zero-pad the year
        ser = pd.Series(np.array(["-0020-01-01", "0020-01-01", "2024-03-02"], "M8[s]"))
        result = ser.dt.strftime(None)
        expected = pd.Series(["-020-01-01", "0020-01-01", "2024-03-02"])
        tm.assert_series_equal(result, expected)

        result = ser.dt.strftime("%Y-%m-%d %H:%M:%S")
        expected = pd.Series(
            ["-020-01-01 00:00:00", "0020-01-01 00:00:00", "2024-03-02 00:00:00"]
        )
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "unit, fraction, timespec",
        [
            ("s", "", "seconds"),
            ("ms", ".001", "milliseconds"),
            ("us", ".000001", "microseconds"),
            ("ns", ".000000001", "nanoseconds"),
        ],
    )
    def test_strftime_default_format_tz(
        self, unit, fraction, timespec, tz_aware_fixture
    ):
        # GH#44764 matches Timestamp.isoformat, across DST and LMT offset changes
        # tzlocal raises on 1850 on Windows and with a 32-bit time_t
        early = "1970-01-02" if isinstance(tz_aware_fixture, tzlocal) else "1850-01-01"
        values = np.array(
            [
                f"{early} 00:00:00{fraction}",
                "2021-11-07 05:30:00",
                "2021-11-07 06:30:00",
                "2021-11-07 09:30:00",
            ],
            dtype=f"M8[{unit}]",
        )
        dti = pd.DatetimeIndex(values, tz="UTC").tz_convert(tz_aware_fixture)
        ser = pd.Series(dti)

        result = ser.dt.strftime(None)
        expected = pd.Series([ts.isoformat(sep=" ", timespec=timespec) for ts in dti])
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "offset, expected",
        [
            (timedelta(hours=1, seconds=7), "2021-01-01 01:00:07+01:00:07"),
            (-timedelta(seconds=7), "2020-12-31 23:59:53-00:00:07"),
            (-timedelta(hours=3, minutes=30), "2020-12-31 20:30:00-03:30"),
            (timedelta(0), "2021-01-01 00:00:00+00:00"),
            # sub-second part is dropped from both the wall time and the offset
            (timedelta(seconds=1, microseconds=500), "2021-01-01 00:00:01+00:00:01"),
        ],
    )
    def test_strftime_default_format_tz_utc_offset(self, offset, expected):
        # GH#44764
        dti = pd.DatetimeIndex(["2021-01-01", "NaT"], tz="UTC").tz_convert(
            timezone(offset)
        )
        result = pd.Series(dti).dt.strftime(None)
        tm.assert_series_equal(result, pd.Series([expected, np.nan]))

    def test_strftime_default_format_tz_outside_pydatetime_bounds(self):
        # GH#44764 used to raise NotImplementedError from Timestamp.isoformat
        values = np.array(["12000-07-01"], dtype="M8[s]")
        dti = pd.DatetimeIndex(values, tz="UTC").tz_convert("Asia/Kolkata")
        result = pd.Series(dti).dt.strftime(None)
        tm.assert_series_equal(result, pd.Series(["12000-07-01 05:30:00+05:30"]))

    @pytest.mark.parametrize("fmt", [None, "%Y"])
    def test_strftime_tz_empty(self, fmt):
        # GH#44764 empty data must not need the UTC offsets of a tz
        dti = pd.DatetimeIndex([], tz="UTC").tz_convert(tzstr("EST5EDT"))
        assert len(dti.strftime(fmt)) == 0

    def test_strftime_dt64_microsecond_resolution(self):
        ser = pd.Series(
            [datetime(2013, 1, 1, 2, 32, 59), datetime(2013, 1, 2, 14, 32, 1)]
        )
        result = ser.dt.strftime("%Y-%m-%d %H:%M:%S")
        expected = pd.Series(["2013-01-01 02:32:59", "2013-01-02 14:32:01"])
        tm.assert_series_equal(result, expected)

    def test_strftime_nanosecond_directive(self):
        # GH#29461 - %N directive for nanoseconds, vectorized fast paths
        ser = pd.Series(
            [
                pd.Timestamp("2019-05-18 15:17:08.132263123"),
                pd.Timestamp("2019-05-18 15:17:08.000000123"),
            ]
        )

        # fast path: format matches the hardcoded "%Y-%m-%d %H:%M:%S.%N" branch
        result = ser.dt.strftime("%Y-%m-%d %H:%M:%S.%N")
        expected = pd.Series(
            ["2019-05-18 15:17:08.132263123", "2019-05-18 15:17:08.000000123"]
        )
        tm.assert_series_equal(result, expected)

        # %N in a non-hardcoded format goes through the directive-map path
        result = ser.dt.strftime("%Y-%m-%dT%H:%M:%S.%N")
        expected = pd.Series(
            ["2019-05-18T15:17:08.132263123", "2019-05-18T15:17:08.000000123"]
        )
        tm.assert_series_equal(result, expected)

        # DatetimeIndex.strftime should produce the same result
        dti = pd.DatetimeIndex(
            [
                pd.Timestamp("2019-05-18 15:17:08.132263123"),
                pd.Timestamp("2019-05-18 15:17:08.000000123"),
            ]
        )
        result = dti.strftime("%Y-%m-%dT%H:%M:%S.%N")
        expected = pd.Index(
            ["2019-05-18T15:17:08.132263123", "2019-05-18T15:17:08.000000123"]
        )
        tm.assert_index_equal(result, expected)

    def test_strftime_nanosecond_directive_tz(self):
        # GH#29461 - %N directive must work for tz-aware data via the
        # directive-map path (Localizer is wired up only for that path)
        dti = pd.DatetimeIndex(
            [
                pd.Timestamp("2019-05-18 15:17:08.132263123", tz="America/New_York"),
                pd.Timestamp("2019-05-18 15:17:08.000000123", tz="America/New_York"),
            ]
        )
        result = dti.strftime("%Y-%m-%dT%H:%M:%S.%N")
        expected = pd.Index(
            ["2019-05-18T15:17:08.132263123", "2019-05-18T15:17:08.000000123"]
        )
        tm.assert_index_equal(result, expected)

    def test_strftime_nanosecond_directive_nat(self):
        # GH#29461 - NaT should produce NaN through ser.dt.strftime
        ser = pd.Series([pd.Timestamp("2019-05-18 15:17:08.132263123"), pd.NaT])
        result = ser.dt.strftime("%Y-%m-%d %H:%M:%S.%N")
        expected = pd.Series(["2019-05-18 15:17:08.132263123", np.nan])
        tm.assert_series_equal(result, expected)

    def test_strftime_period_hours(self):
        ser = pd.Series(pd.period_range("20130101", periods=4, freq="h"))
        result = ser.dt.strftime("%Y/%m/%d %H:%M:%S")
        expected = pd.Series(
            [
                "2013/01/01 00:00:00",
                "2013/01/01 01:00:00",
                "2013/01/01 02:00:00",
                "2013/01/01 03:00:00",
            ]
        )
        tm.assert_series_equal(result, expected)

    def test_strftime_period_minutes(self):
        ser = pd.Series(pd.period_range("20130101", periods=4, freq="ms"))
        result = ser.dt.strftime("%Y/%m/%d %H:%M:%S.%l")
        expected = pd.Series(
            [
                "2013/01/01 00:00:00.000",
                "2013/01/01 00:00:00.001",
                "2013/01/01 00:00:00.002",
                "2013/01/01 00:00:00.003",
            ]
        )
        tm.assert_series_equal(result, expected)

    def test_strftime_period_nanoseconds_capital_N(self):
        # GH#65432 %N is the new directive for nanoseconds
        ser = pd.Series(
            pd.period_range("2013-01-01 00:00:00.000000001", periods=3, freq="ns")
        )
        result = ser.dt.strftime("%Y/%m/%d %H:%M:%S.%N")
        expected = pd.Series(
            [
                "2013/01/01 00:00:00.000000001",
                "2013/01/01 00:00:00.000000002",
                "2013/01/01 00:00:00.000000003",
            ]
        )
        tm.assert_series_equal(result, expected)

    def test_strftime_period_nanoseconds_lowercase_n_deprecated(self):
        # GH#65432 %n collides with the POSIX newline directive; warn once
        # per call regardless of array length, and still produce nanoseconds
        ser = pd.Series(
            pd.period_range("2013-01-01 00:00:00.000000001", periods=3, freq="ns")
        )
        msg = "The %n directive in Period.strftime is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = ser.dt.strftime("%Y/%m/%d %H:%M:%S.%n")
        expected = pd.Series(
            [
                "2013/01/01 00:00:00.000000001",
                "2013/01/01 00:00:00.000000002",
                "2013/01/01 00:00:00.000000003",
            ]
        )
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "data",
        [
            pd.DatetimeIndex(["2019-01-01", pd.NaT]),
            pd.PeriodIndex(["2019-01-01", pd.NaT], dtype="period[D]"),
        ],
    )
    def test_strftime_nat(self, data):
        # GH 29578
        ser = pd.Series(data)
        result = ser.dt.strftime("%Y-%m-%d")
        expected = pd.Series(["2019-01-01", np.nan])
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "data",
        [pd.DatetimeIndex([pd.NaT]), pd.PeriodIndex([pd.NaT], dtype="period[D]")],
    )
    def test_strftime_all_nat(self, data):
        # https://github.com/pandas-dev/pandas/issues/45858
        ser = pd.Series(data)
        with tm.assert_produces_warning(None):
            result = ser.dt.strftime("%Y-%m-%d")
        expected = pd.Series([np.nan], dtype="str")
        tm.assert_series_equal(result, expected)

    def test_valid_dt_with_missing_values(self):
        # GH 8689
        ser = pd.Series(pd.date_range("20130101", periods=5, freq="D"))
        ser.iloc[2] = pd.NaT

        for attr in ["microsecond", "nanosecond", "second", "minute", "hour", "day"]:
            expected = getattr(ser.dt, attr).copy()
            expected.iloc[2] = np.nan
            result = getattr(ser.dt, attr)
            tm.assert_series_equal(result, expected)

        result = ser.dt.date
        expected = pd.Series(
            [
                date(2013, 1, 1),
                date(2013, 1, 2),
                pd.NaT,
                date(2013, 1, 4),
                date(2013, 1, 5),
            ],
            dtype="object",
        )
        tm.assert_series_equal(result, expected)

        result = ser.dt.time
        expected = pd.Series(
            [time(0), time(0), pd.NaT, time(0), time(0)], dtype="object"
        )
        tm.assert_series_equal(result, expected)

    def test_dt_accessor_api(self):
        # GH 9322
        from pandas.core.indexes.accessors import (
            CombinedDatetimelikeProperties,
            DatetimeProperties,
        )

        assert pd.Series.dt is CombinedDatetimelikeProperties

        ser = pd.Series(pd.date_range("2000-01-01", periods=3))
        assert isinstance(ser.dt, DatetimeProperties)

    @pytest.mark.parametrize(
        "data",
        [
            np.arange(5),
            list("abcde"),
            np.random.default_rng(2).standard_normal(5),
        ],
    )
    def test_dt_accessor_invalid(self, data):
        # GH#9322 check that series with incorrect dtypes don't have attr
        ser = pd.Series(data)
        with pytest.raises(AttributeError, match="only use .dt accessor"):
            ser.dt
        assert not hasattr(ser, "dt")

    def test_dt_accessor_updates_on_inplace(self):
        ser = pd.Series(pd.date_range("2018-01-01", periods=10))
        ser[2] = None
        result = ser.fillna(pd.Timestamp("2018-01-01"), inplace=True)
        assert result is ser
        result = ser.dt.date
        assert result[0] == result[2]

    def test_date_tz(self):
        # GH11757
        rng = pd.DatetimeIndex(
            ["2014-04-04 23:56", "2014-07-18 21:24", "2015-11-22 22:14"],
            tz="America/New_York",
        )
        ser = pd.Series(rng)
        expected = pd.Series([date(2014, 4, 4), date(2014, 7, 18), date(2015, 11, 22)])
        tm.assert_series_equal(ser.dt.date, expected)
        tm.assert_series_equal(ser.apply(lambda x: x.date()), expected)

    def test_dt_timetz_accessor(self, tz_naive_fixture):
        # GH21358
        tz = maybe_get_tz(tz_naive_fixture)

        dtindex = pd.DatetimeIndex(
            ["2014-04-04 23:56", "2014-07-18 21:24", "2015-11-22 22:14"], tz=tz
        )
        ser = pd.Series(dtindex)
        expected = pd.Series(
            [time(23, 56, tzinfo=tz), time(21, 24, tzinfo=tz), time(22, 14, tzinfo=tz)]
        )
        result = ser.dt.timetz
        tm.assert_series_equal(result, expected)

    def test_dt_fold_accessor(self):
        # GH#47130
        dti = pd.date_range(
            "2020-11-01 05:00", periods=3, freq="h", tz="UTC"
        ).tz_convert("America/New_York")
        ser = pd.Series(dti.insert(3, pd.NaT), index=list("abcd"), name="x")
        result = ser.dt.fold
        expected = pd.Series([False, True, False, False], index=list("abcd"), name="x")
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "input_series, expected_output",
        [
            [["2020-01-01"], [[2020, 1, 3]]],
            [[pd.NaT], [[None, None, None]]],
            [["2019-12-31", "2019-12-29"], [[2020, 1, 2], [2019, 52, 7]]],
            [["2010-01-01", pd.NaT], [[2009, 53, 5], [None, None, None]]],
            # see GH#36032
            [["2016-01-08", "2016-01-04"], [[2016, 1, 5], [2016, 1, 1]]],
            [["2016-01-07", "2016-01-01"], [[2016, 1, 4], [2015, 53, 5]]],
        ],
    )
    def test_isocalendar(self, input_series, expected_output):
        result = pd.to_datetime(pd.Series(input_series)).dt.isocalendar()
        expected_frame = pd.DataFrame(
            expected_output, columns=["year", "week", "day"]
        ).astype({"year": "Int32", "week": "UInt32", "day": "UInt32"})
        tm.assert_frame_equal(result, expected_frame)

    def test_hour_index(self):
        dt_series = pd.Series(
            pd.date_range(start="2021-01-01", periods=5, freq="h"),
            index=[2, 6, 7, 8, 11],
            dtype="category",
        )
        result = dt_series.dt.hour
        expected = pd.Series(
            [0, 1, 2, 3, 4],
            dtype="int32",
            index=[2, 6, 7, 8, 11],
        )
        tm.assert_series_equal(result, expected)


class TestSeriesPeriodValuesDtAccessor:
    @pytest.mark.parametrize(
        "input_vals",
        [
            [pd.Period("2016-01", freq="M"), pd.Period("2016-02", freq="M")],
            [pd.Period("2016-01-01", freq="D"), pd.Period("2016-01-02", freq="D")],
            [
                pd.Period("2016-01-01 00:00:00", freq="h"),
                pd.Period("2016-01-01 01:00:00", freq="h"),
            ],
            [
                pd.Period("2016-01-01 00:00:00", freq="M"),
                pd.Period("2016-01-01 00:01:00", freq="M"),
            ],
            [
                pd.Period("2016-01-01 00:00:00", freq="s"),
                pd.Period("2016-01-01 00:00:01", freq="s"),
            ],
        ],
    )
    def test_end_time_timevalues(self, input_vals):
        # GH#17157
        # Check that the time part of the Period is adjusted by end_time
        # when using the dt accessor on a Series
        dtype = pd.PeriodDtype(input_vals[0].freq)
        input_vals = PeriodArray._from_sequence(np.asarray(input_vals), dtype=dtype)

        ser = pd.Series(input_vals)
        result = ser.dt.end_time
        expected = ser.apply(lambda x: x.end_time)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("input_vals", [("2001"), ("NaT")])
    def test_to_period(self, input_vals):
        # GH#21205
        expected = pd.Series([input_vals], dtype="Period[D]")
        result = pd.Series([input_vals], dtype="datetime64[ns]").dt.to_period("D")
        tm.assert_series_equal(result, expected)


def test_normalize_pre_epoch_dates():
    # GH: 36294
    ser = pd.to_datetime(pd.Series(["1969-01-01 09:00:00", "2016-01-01 09:00:00"]))
    result = ser.dt.normalize()
    expected = pd.to_datetime(pd.Series(["1969-01-01", "2016-01-01"]))
    tm.assert_series_equal(result, expected)


def test_day_attribute_non_nano_beyond_int32():
    # GH 52386
    data = np.array(
        [
            136457654736252,
            134736784364431,
            245345345545332,
            223432411,
            2343241,
            3634548734,
            23234,
        ],
        dtype="timedelta64[s]",
    )
    ser = pd.Series(data)
    result = ser.dt.days
    expected = pd.Series([1579371003, 1559453522, 2839645203, 2586, 27, 42066, 0])
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "ser",
    [
        pd.Series(pd.date_range("2020-01-01", periods=3)),
        pd.Series(pd.timedelta_range("1 day", periods=3)),
    ],
    ids=["datetime64", "timedelta64"],
)
def test_dt_freq_deprecated(ser):
    # GH#55504
    msg = "A future version of pandas will return a BaseOffset"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = ser.dt.freq
    assert result == "D"

    with pd.option_context("future.infer_freq_returns_offset", True):
        with tm.assert_produces_warning(None):
            result = ser.dt.freq
    assert result == pd.offsets.Day()

    with pd.option_context("future.infer_freq_returns_offset", False):
        with tm.assert_produces_warning(None):
            result = ser.dt.freq
    assert result == "D"


def test_dt_freq_no_warning_when_unable_to_infer():
    # GH#55504 - no behavior change when the result is None, so no warning
    ser = pd.Series(pd.to_datetime(["2020-01-01", "2020-03-07", "2020-08-15"]))
    with tm.assert_produces_warning(None):
        assert ser.dt.freq is None


@pytest.mark.parametrize(
    "ser",
    [
        pd.Series(pd.date_range("2020-01-01", periods=3)),
        pd.Series(pd.period_range("2020-01-01", periods=3, freq="D")),
    ],
    ids=["datetime64", "period"],
)
def test_deprecated_aliases(ser):
    msg = "Series.dt.{} is deprecated"
    with tm.assert_produces_warning(Pandas4Warning, match=msg.format("weekday")):
        result = ser.dt.weekday
    tm.assert_series_equal(result, ser.dt.day_of_week)

    with tm.assert_produces_warning(Pandas4Warning, match=msg.format("dayofweek")):
        result = ser.dt.dayofweek
    tm.assert_series_equal(result, ser.dt.day_of_week)

    with tm.assert_produces_warning(Pandas4Warning, match=msg.format("dayofyear")):
        result = ser.dt.dayofyear
    tm.assert_series_equal(result, ser.dt.day_of_year)

    with tm.assert_produces_warning(Pandas4Warning, match=msg.format("daysinmonth")):
        result = ser.dt.daysinmonth
    tm.assert_series_equal(result, ser.dt.days_in_month)


@pytest.mark.parametrize(
    "values",
    [
        pd.date_range("2020-01-01", periods=3, freq="D"),
        pd.date_range("2020-03-07", periods=3, freq="D", tz="America/New_York"),
        pd.date_range("2020-01-31", periods=3, freq="ME"),
        pd.timedelta_range("1 day", periods=3, freq="h"),
        pd.period_range("2020-01", periods=3, freq="M"),
    ],
    ids=["datetime64", "datetime64tz", "month_end", "timedelta64", "period"],
)
@pytest.mark.parametrize("periods", [2, -1, 0])
def test_dt_shift(values, periods):
    # GH#31705 without freq, shift by the inferred frequency like Index.shift
    ser = pd.Series(values, index=list("abc"), name="xxx")
    expected = pd.Series(values.shift(periods), index=ser.index, name="xxx")

    result = ser.dt.shift(periods)
    tm.assert_series_equal(result, expected)

    result = ser.astype("category").dt.shift(periods)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "ser",
    [
        pd.Series(pd.to_datetime(["2020-01-01", "2020-01-03", pd.NaT])),
        pd.Series(pd.to_timedelta(["1 day", "3 days", pd.NaT])),
    ],
    ids=["datetime64", "timedelta64"],
)
def test_dt_shift_freq(ser):
    # GH#31705 an explicit freq does not require regular values
    result = ser.dt.shift(-2, freq="h")
    expected = ser - pd.Timedelta(hours=2)
    tm.assert_series_equal(result, expected)

    with pytest.raises(NullFrequencyError, match="Cannot shift with no freq"):
        ser.dt.shift(1)
    tm.assert_series_equal(ser.dt.shift(0), ser)


def test_dt_shift_period_freq_raises():
    ser = pd.Series(pd.period_range("2020-01", periods=3, freq="M"))
    with pytest.raises(TypeError, match="not supported for Series.dt.shift"):
        ser.dt.shift(1, freq="M")


@pytest.mark.parametrize(
    "values",
    [
        pd.date_range("2020-01-01", periods=2, tz="America/New_York"),
        pd.period_range("2020-01-01", periods=2, freq="D"),
    ],
)
@pytest.mark.parametrize("box", [pd.Index, pd.array, pd.Series])
def test_strftime_date_format_keyword_deprecated(values, box):
    # GH#72542
    obj = box(values)
    if box is pd.Series:
        obj = obj.dt
    expected = obj.strftime("%Y-%m-%d")
    msg = "The 'date_format' keyword in strftime is deprecated"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = obj.strftime(date_format="%Y-%m-%d")
    tm.assert_equal(result, expected)
    tm.assert_equal(obj.strftime(format="%Y-%m-%d"), expected)

    with pytest.raises(TypeError, match="Cannot pass both 'format' and"):
        obj.strftime("%Y", date_format="%Y")
    with pytest.raises(TypeError, match="missing required argument: 'format'"):
        obj.strftime()
