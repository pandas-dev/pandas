from datetime import datetime

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm


class TestToTimestamp:
    def test_to_timestamp_non_contiguous(self):
        # GH#44100
        dti = pd.date_range("2021-10-18", periods=9, freq="D", unit="ns")
        pi = dti.to_period()

        result = pi[::2].to_timestamp()
        expected = dti[::2].as_unit("us")
        tm.assert_index_equal(result, expected)

        result = pi._data[::2].to_timestamp()
        expected = dti._data[::2].as_unit("us")
        tm.assert_datetime_array_equal(result, expected)

        result = pi[::-1].to_timestamp()
        expected = dti[::-1].as_unit("us")
        tm.assert_index_equal(result, expected)

        result = pi._data[::-1].to_timestamp()
        expected = dti._data[::-1].as_unit("us")
        tm.assert_datetime_array_equal(result, expected)

        result = pi[::2][::-1].to_timestamp()
        expected = dti[::2][::-1].as_unit("us")
        tm.assert_index_equal(result, expected)

        result = pi._data[::2][::-1].to_timestamp()
        expected = dti._data[::2][::-1].as_unit("us")
        tm.assert_datetime_array_equal(result, expected)

    def test_to_timestamp_freq(self):
        idx = pd.period_range("2017", periods=12, freq="Y-DEC")
        result = idx.to_timestamp()
        expected = pd.date_range("2017", periods=12, freq="YS-JAN")
        tm.assert_index_equal(result, expected)

    def test_to_timestamp_pi_nat(self):
        # GH#7228
        index = pd.PeriodIndex(["NaT", "2011-01", "2011-02"], freq="M", name="idx")

        result = index.to_timestamp("D")
        expected = pd.DatetimeIndex(
            [pd.NaT, datetime(2011, 1, 1), datetime(2011, 2, 1)],
            dtype="M8[us]",
            name="idx",
        )
        tm.assert_index_equal(result, expected)
        assert result.name == "idx"

        result2 = result.to_period(freq="M")
        tm.assert_index_equal(result2, index)
        assert result2.name == "idx"

        result3 = result.to_period(freq="3M")
        exp = pd.PeriodIndex(["NaT", "2011-01", "2011-02"], freq="3M", name="idx")
        tm.assert_index_equal(result3, exp)
        assert result3.freqstr == "3M"

        msg = "Frequency must be positive, because it represents span: -2Y"
        with pytest.raises(ValueError, match=msg):
            result.to_period(freq="-2Y")

    def test_to_timestamp_preserve_name(self):
        index = pd.period_range(freq="Y", start="1/1/2001", end="12/1/2009", name="foo")
        assert index.name == "foo"

        conv = index.to_timestamp("D")
        assert conv.name == "foo"

    def test_to_timestamp_quarterly_bug(self):
        years = np.arange(1960, 2000).repeat(4)
        quarters = np.tile(list(range(1, 5)), 40)

        pindex = pd.PeriodIndex.from_fields(year=years, quarter=quarters)

        stamps = pindex.to_timestamp("D", "end")
        expected = pd.DatetimeIndex([x.to_timestamp("D", "end") for x in pindex])
        tm.assert_index_equal(stamps, expected)
        assert stamps.freq == expected.freq

    def test_to_timestamp_pi_mult(self):
        idx = pd.PeriodIndex(["2011-01", "NaT", "2011-02"], freq="2M", name="idx")

        result = idx.to_timestamp()
        expected = pd.DatetimeIndex(
            ["2011-01-01", "NaT", "2011-02-01"], dtype="M8[us]", name="idx"
        )
        tm.assert_index_equal(result, expected)

        result = idx.to_timestamp(how="E")
        expected = pd.DatetimeIndex(
            ["2011-02-28", "NaT", "2011-03-31"], dtype="M8[us]", name="idx"
        )
        expected = expected + pd.Timedelta(1, "D") - pd.Timedelta(1, "us")
        tm.assert_index_equal(result, expected)

    def test_to_timestamp_pi_combined(self):
        idx = pd.period_range(start="2011", periods=2, freq="1D1h", name="idx")

        result = idx.to_timestamp()
        expected = pd.DatetimeIndex(
            ["2011-01-01 00:00", "2011-01-02 01:00"],
            dtype="M8[us]",
            name="idx",
            freq="25h",
        )
        tm.assert_index_equal(result, expected)

        result = idx.to_timestamp(how="E")
        expected = pd.DatetimeIndex(
            ["2011-01-02 00:59:59", "2011-01-03 01:59:59"], name="idx", dtype="M8[us]"
        )
        expected = expected + pd.Timedelta(1, "s") - pd.Timedelta(1, "us")
        tm.assert_index_equal(result, expected)

        result = idx.to_timestamp(how="E", freq="h")
        expected = pd.DatetimeIndex(
            ["2011-01-02 00:00", "2011-01-03 01:00"], dtype="M8[us]", name="idx"
        )
        expected = expected + pd.Timedelta(1, "h") - pd.Timedelta(1, "us")
        tm.assert_index_equal(result, expected)

    def test_to_timestamp_1703(self):
        index = pd.period_range("1/1/2012", periods=4, freq="D")

        result = index.to_timestamp()
        assert result[0] == pd.Timestamp("1/1/2012")


def test_ms_to_timestamp_error_message():
    # https://github.com/pandas-dev/pandas/issues/58974#issuecomment-2164265446
    ix = pd.period_range("2000", periods=3, freq="M")
    with pytest.raises(ValueError, match="for Period, please use 'M' instead of 'MS'"):
        ix.to_timestamp("MS")


@pytest.mark.parametrize("freq", ["ns", "1ns"])
def test_to_timestamp_nanosecond_target(freq):
    # GH#63760 a target freq that normalizes to nanoseconds must give a
    #  nanosecond-unit result rather than misinterpreting the ordinal
    pi = pd.period_range("2020-01-01", periods=3, freq="D")
    result = pi.to_timestamp(freq)
    expected = pd.date_range("2020-01-01", periods=3, freq="D", unit="ns")
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize("freq", ["D", "s", "us"])
def test_to_timestamp_from_nanosecond_period(freq):
    # GH#63760 converting a nanosecond PeriodIndex with a coarser target must
    #  yield a microsecond DatetimeIndex, not reinterpret the value as ns
    pi = pd.period_range("2020-01-01", periods=3, freq="ns")
    result = pi.to_timestamp(freq)
    expected = pd.DatetimeIndex(["2020-01-01"] * 3, dtype="M8[us]")
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize("freq", ["ns", "1ns"])
def test_to_timestamp_end_nanosecond_target(freq):
    # GH#63760 how="end" keeps nanosecond precision for a target freq that
    #  normalizes to nanoseconds
    pi = pd.period_range("2020-01-01", periods=2, freq="D")
    result = pi.to_timestamp(freq, how="E")
    expected = pd.DatetimeIndex(
        ["2020-01-01 23:59:59.999999999", "2020-01-02 23:59:59.999999999"],
        dtype="M8[ns]",
    )
    tm.assert_index_equal(result, expected)


def test_to_timestamp_end_from_nanosecond_period():
    # GH#63760 nanosecond periods keep their nanosecond end bounds with a
    #  coarser target freq
    pi = pd.period_range("2020-01-01", periods=2, freq="ns")
    result = pi.to_timestamp("D", how="E")
    expected = pd.DatetimeIndex(
        ["2020-01-01 00:00:00", "2020-01-01 00:00:00.000000001"], dtype="M8[ns]"
    )
    tm.assert_index_equal(result, expected)


def test_to_timestamp_end_bday_nanosecond_target():
    # GH#63760 the B roll-forward path keeps nanosecond precision too
    msg = "Period with BDay freq is deprecated"
    with tm.assert_produces_warning(FutureWarning, match=msg):
        pi = pd.period_range("2020-01-02", periods=2, freq="B")
        result = pi.to_timestamp("ns", how="E")
    expected = pd.DatetimeIndex(
        ["2020-01-02 23:59:59.999999999", "2020-01-03 23:59:59.999999999"],
        dtype="M8[ns]",
    )
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize(
    "freq, target",
    [
        (freq, target)
        for freq in ["M", "2M", "Q-NOV", "Y", "W-WED", "D", "3D", "h"]
        for target in [None, "D", "s"]
        # consecutive hours repeat days
        if not (freq == "h" and target == "D")
    ],
)
@pytest.mark.parametrize("periods", [1, 2])
@pytest.mark.parametrize("start", ["2012-01-01", "1960-05-04"])
def test_to_timestamp_short_index_freq(freq, target, periods, start):
    # GH#56213 inferred freq should not depend on the length of the index
    pi = pd.period_range(start, periods=5, freq=freq)
    expected = pi.to_timestamp(target)[:periods]
    result = pi[:periods].to_timestamp(target)
    tm.assert_index_equal(result, expected)
    assert result.freq is not None
    assert result.freq == expected.freq


@pytest.mark.parametrize("freq", ["M", "2M", "Q-NOV", "Y"])
@pytest.mark.parametrize("target", [None, "D", "s"])
@pytest.mark.parametrize("gap", [1, 2, 3, 5, 12])
@pytest.mark.parametrize("start", ["2012-01-01", "1960-05-04"])
def test_to_timestamp_two_periods_with_gap(freq, target, gap, start):
    # GH#56213 monthly or coarser periods need not be consecutive
    first = pd.Period(start, freq=freq).ordinal
    pi = pd.PeriodIndex.from_ordinals(first + gap * np.arange(5), freq=freq)
    expected = pi.to_timestamp(target)[:2]
    result = pi[:2].to_timestamp(target)
    tm.assert_index_equal(result, expected)
    assert result.freq is not None
    assert result.freq == expected.freq


def test_to_timestamp_short_index_near_bound():
    # GH#56213 extending away from the epoch would leave the ns bounds
    pi = pd.PeriodIndex(["1678", "1679"], freq="Y")
    assert pi.to_timestamp("ns").freq == pd.offsets.YearBegin()


@pytest.mark.filterwarnings(r"ignore:PeriodDtype\[B\] is deprecated:FutureWarning")
@pytest.mark.filterwarnings("ignore:Period with BDay freq is deprecated:FutureWarning")
def test_to_timestamp_short_index_bday():
    # GH#56213
    pi = pd.period_range("2012-01-02", periods=1, freq="B")
    assert pi.to_timestamp().freq == pd.offsets.BDay()


@pytest.mark.filterwarnings(r"ignore:PeriodDtype\[B\] is deprecated:FutureWarning")
@pytest.mark.filterwarnings("ignore:Period with BDay freq is deprecated:FutureWarning")
@pytest.mark.parametrize(
    "values, freq, target",
    [
        # ambiguous between "31D" and "MS"
        (["2012-01-01", "2012-02-01"], "D", None),
        # ambiguous between "3D" and "B"
        (["2012-01-06", "2012-01-09"], "D", None),
        # ambiguous between "4W-MON" and "WOM-1MON"
        (["2012-01-02", "2012-01-30"], "W", None),
        # repeated and decreasing
        (["2012-01", "2012-01"], "M", None),
        (["2012-03", "2012-01"], "M", None),
        # anchored target, see comment in PeriodArray._to_timestamp_freq
        (["2000-02-29", "2000-03-01"], "D", "B"),
        (["2012", "2013"], "Y", "W"),
        (["2012-09-03"], "B", "M"),
        ([pd.NaT], "B", None),
        # extending would go out of bounds
        (["1970"], "200000Y", None),
    ],
)
def test_to_timestamp_short_index_no_freq(values, freq, target):
    # GH#56213
    pi = pd.PeriodIndex(values, freq=freq)
    assert pi.to_timestamp(target).freq is None
