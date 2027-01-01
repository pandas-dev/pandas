import numpy as np
import pytest

from pandas.compat import PY315

import pandas as pd
import pandas._testing as tm


class TestPeriodIndex:
    def test_getitem_periodindex_duplicates_string_slice(self):
        # monotonic
        idx = pd.PeriodIndex(["2000", "2007", "2007", "2009", "2009"], freq="Y-JUN")
        ts = pd.Series(np.random.default_rng(2).standard_normal(len(idx)), index=idx)
        original = ts.copy()

        result = ts["2007"]
        expected = ts[1:3]
        tm.assert_series_equal(result, expected)
        result[:] = 1
        tm.assert_series_equal(ts, original)

        # not monotonic
        idx = pd.PeriodIndex(["2000", "2007", "2007", "2009", "2007"], freq="Y-JUN")
        ts = pd.Series(np.random.default_rng(2).standard_normal(len(idx)), index=idx)

        result = ts["2007"]
        expected = ts[idx == "2007"]
        tm.assert_series_equal(result, expected)

    def test_getitem_periodindex_quarter_string(self):
        pi = pd.PeriodIndex(["2Q05", "3Q05", "4Q05", "1Q06", "2Q06"], freq="Q")
        ser = pd.Series(np.random.default_rng(2).random(len(pi)), index=pi).cumsum()
        # Todo: fix these accessors!
        assert ser["05Q4"] == ser.iloc[2]

    @pytest.mark.parametrize(
        "freq, label",
        [
            ("Q-DEC", "2001Q1"),
            ("Q-JAN", "2001Q1"),
            ("Q-FEB", "2001Q1"),
            ("Q-MAR", "2001Q1"),
            ("Q-APR", "2001Q1"),
            ("Q-NOV", "2001Q1"),
            ("Y-DEC", "2002"),
            ("Y-JUN", "2002"),
            ("Y-MAR", "2002"),
        ],
    )
    def test_string_slice_matches_freq_resolves_single_anchored_period(
        self, freq, label
    ):
        # GH#66571
        periods = 12 if freq.startswith("Q") else 8
        start = "2000Q1" if freq.startswith("Q") else "2000"
        pi = pd.period_range(start, periods=periods, freq=freq)
        ser = pd.Series(range(periods), index=pi)
        result = ser.loc[label:label]
        expected = ser.iloc[[pi.get_loc(label)]]
        tm.assert_series_equal(result, expected)
        assert len(result) == 1

    @pytest.mark.parametrize(
        "freq, start, stop, expected",
        [
            (
                "W",
                "2001-01-06",
                "2001-01-20",
                [
                    "2001-01-01/2001-01-07",
                    "2001-01-08/2001-01-14",
                    "2001-01-15/2001-01-21",
                ],
            ),
            (
                "D",
                "2001-01-06",
                "2001-01-08",
                ["2001-01-06", "2001-01-07", "2001-01-08"],
            ),
        ],
    )
    def test_string_slice_lower_resolution_label_unchanged(
        self, freq, start, stop, expected
    ):
        # GH#66571
        pi = pd.period_range("2001-01-01", periods=20, freq=freq)
        ser = pd.Series(range(len(pi)), index=pi)
        result = ser.loc[start:stop]
        assert list(result.index.astype(str)) == expected

    def test_string_slice_freq_without_resolution(self):
        # GH#66571
        pi = pd.period_range("2001-01-01", periods=60, freq="W")
        ser = pd.Series(range(len(pi)), index=pi)
        result = ser.loc["2001":"2001"]
        assert len(result) == 53
        assert str(result.index[0]) == "2001-01-01/2001-01-07"
        assert str(result.index[-1]) == "2001-12-31/2002-01-06"

    def test_pindex_slice_index(self):
        pi = pd.period_range(start="1/1/10", end="12/31/12", freq="M")
        s = pd.Series(np.random.default_rng(2).random(len(pi)), index=pi)
        res = s["2010"]
        exp = s[0:12]
        tm.assert_series_equal(res, exp)
        res = s["2011"]
        exp = s[12:24]
        tm.assert_series_equal(res, exp)

    @pytest.mark.parametrize("make_range", [pd.date_range, pd.period_range])
    def test_range_slice_day(self, make_range):
        # GH#6716
        idx = make_range(start="2013/01/01", freq="D", periods=400)

        if PY315:
            msg = "slice indices must be integers or have an __index__ method"
        else:
            msg = "slice indices must be integers or None or have an __index__ method"
        # slices against index should raise IndexError
        values = [
            "2014",
            "2013/02",
            "2013/01/02",
            "2013/02/01 9H",
            "2013/02/01 09:00",
        ]
        for v in values:
            with pytest.raises(TypeError, match=msg):
                idx[v:]

        s = pd.Series(np.random.default_rng(2).random(len(idx)), index=idx)

        tm.assert_series_equal(s["2013/01/02":], s[1:])
        tm.assert_series_equal(s["2013/01/02":"2013/01/05"], s[1:5])
        tm.assert_series_equal(s["2013/02":], s[31:])
        tm.assert_series_equal(s["2014":], s[365:])

        invalid = ["2013/02/01 9H", "2013/02/01 09:00"]
        for v in invalid:
            with pytest.raises(TypeError, match=msg):
                idx[v:]

    @pytest.mark.parametrize("make_range", [pd.date_range, pd.period_range])
    def test_range_slice_seconds(self, make_range):
        # GH#6716
        idx = make_range(start="2013/01/01 09:00:00", freq="s", periods=4000)
        if PY315:
            msg = "slice indices must be integers or have an __index__ method"
        else:
            msg = "slice indices must be integers or None or have an __index__ method"

        # slices against index should raise IndexError
        values = [
            "2014",
            "2013/02",
            "2013/01/02",
            "2013/02/01 9H",
            "2013/02/01 09:00",
        ]
        for v in values:
            with pytest.raises(TypeError, match=msg):
                idx[v:]

        s = pd.Series(np.random.default_rng(2).random(len(idx)), index=idx)

        tm.assert_series_equal(s["2013/01/01 09:05":"2013/01/01 09:10"], s[300:660])
        tm.assert_series_equal(s["2013/01/01 10:00":"2013/01/01 10:05"], s[3600:3960])
        tm.assert_series_equal(s["2013/01/01 10H":], s[3600:])
        tm.assert_series_equal(s[:"2013/01/01 09:30"], s[:1860])
        for d in ["2013/01/01", "2013/01", "2013"]:
            tm.assert_series_equal(s[d:], s)

    @pytest.mark.parametrize("make_range", [pd.date_range, pd.period_range])
    def test_range_slice_outofbounds(self, make_range):
        # GH#5407
        idx = make_range(start="2013/10/01", freq="D", periods=10)

        df = pd.DataFrame({"units": [100 + i for i in range(10)]}, index=idx)
        empty = pd.DataFrame(index=idx[:0], columns=["units"])
        empty["units"] = empty["units"].astype("int64")

        tm.assert_frame_equal(df["2013/09/01":"2013/09/30"], empty)
        tm.assert_frame_equal(df["2013/09/30":"2013/10/02"], df.iloc[:2])
        tm.assert_frame_equal(df["2013/10/01":"2013/10/02"], df.iloc[:2])
        tm.assert_frame_equal(df["2013/10/02":"2013/09/30"], empty)
        tm.assert_frame_equal(df["2013/10/15":"2013/10/17"], empty)
        tm.assert_frame_equal(df["2013-06":"2013-09"], empty)
        tm.assert_frame_equal(df["2013-11":"2013-12"], empty)

    @pytest.mark.parametrize("make_range", [pd.date_range, pd.period_range])
    def test_maybe_cast_slice_bound(self, make_range, frame_or_series):
        idx = make_range(start="2013/10/01", freq="D", periods=10)

        obj = pd.DataFrame({"units": [100 + i for i in range(10)]}, index=idx)
        obj = tm.get_obj(obj, frame_or_series)

        msg = (
            f"cannot do slice indexing on {type(idx).__name__} with "
            r"these indexers \[foo\] of type str"
        )

        # Check the lower-level calls are raising where expected.
        with pytest.raises(TypeError, match=msg):
            idx._maybe_cast_slice_bound("foo", "left")
        with pytest.raises(TypeError, match=msg):
            idx.get_slice_bound("foo", "left")

        with pytest.raises(TypeError, match=msg):
            obj["2013/09/30":"foo"]
        with pytest.raises(TypeError, match=msg):
            obj["foo":"2013/09/30"]
        with pytest.raises(TypeError, match=msg):
            obj.loc["2013/09/30":"foo"]
        with pytest.raises(TypeError, match=msg):
            obj.loc["foo":"2013/09/30"]

    def test_partial_slice_doesnt_require_monotonicity(self):
        # See also: DatetimeIndex test ofm the same name
        dti = pd.date_range("2014-01-01", periods=30, freq="30D")
        pi = dti.to_period("D")

        ser_montonic = pd.Series(np.arange(30), index=pi)

        shuffler = list(range(0, 30, 2)) + list(range(1, 31, 2))
        ser = ser_montonic.iloc[shuffler]
        nidx = ser.index

        # Manually identified locations of year==2014
        indexer_2014 = np.array(
            [0, 1, 2, 3, 4, 5, 6, 15, 16, 17, 18, 19, 20], dtype=np.intp
        )
        assert (nidx[indexer_2014].year == 2014).all()
        assert not (nidx[~indexer_2014].year == 2014).any()

        result = nidx.get_loc("2014")
        tm.assert_numpy_array_equal(result, indexer_2014)

        expected = ser.iloc[indexer_2014]
        result = ser.loc["2014"]
        tm.assert_series_equal(result, expected)

        result = ser["2014"]
        tm.assert_series_equal(result, expected)

        # Manually identified locations where ser.index is within Mat 2015
        indexer_may2015 = np.array([23], dtype=np.intp)
        assert nidx[23].year == 2015 and nidx[23].month == 5

        result = nidx.get_loc("May 2015")
        tm.assert_numpy_array_equal(result, indexer_may2015)

        expected = ser.iloc[indexer_may2015]
        result = ser.loc["May 2015"]
        tm.assert_series_equal(result, expected)

        result = ser["May 2015"]
        tm.assert_series_equal(result, expected)


def test_periodindex_quarterly_string_no_deprecation_warning():
    # GH#50907 PeriodIndex is the recommended replacement for quarterly-string
    # parsing, so its indexing paths -- which parse the label as a Period -- may
    # not emit the deprecation warning. Methods that route the string through
    # Timestamp/to_datetime instead (truncate, asof) still warn, since there the
    # parsed datetime is the value actually used.
    with tm.assert_produces_warning(None):
        pidx = pd.PeriodIndex(["2000Q1", "2000Q2", "2000Q3", "2000Q4"], freq="Q")

    ser = pd.Series(np.arange(len(pidx)), index=pidx)
    with tm.assert_produces_warning(None):
        result = ser["2000Q1"]
    assert result == 0

    with tm.assert_produces_warning(None):
        result = ser.loc["2000Q1":"2000Q3"]
    tm.assert_series_equal(result, ser.iloc[:3])

    with tm.assert_produces_warning(None):
        pidx.slice_locs("2000Q1", "2000Q3")

    # GH#45580 an np.str_ bound must take the same no-warn path
    with tm.assert_produces_warning(None):
        pidx.slice_locs(np.str_("2000Q1"), np.str_("2000Q3"))


@pytest.mark.parametrize("key_type", [pd.Timestamp, str])
@pytest.mark.parametrize(
    "freq, start, key",
    [
        ("5min", "2017-01-01", "2017-01-01 00:07"),
        ("2D", "2017-01-01", "2017-01-04"),
        ("3M", "2017-01", "2017-05"),
        ("5min", "1960-01-01", "1960-01-01 00:07"),
    ],
)
def test_multiplied_freq_label_inside_period(
    freq, start, key, key_type, frame_or_series, indexer_sl
):
    # GH#15920
    pi = pd.period_range(start, periods=3, freq=freq)
    obj = frame_or_series(range(3), index=pi)
    key = key_type(key)

    assert key in pi
    assert pi.get_loc(key) == 1
    tm.assert_equal(indexer_sl(obj)[key:], obj.iloc[1:])
    tm.assert_equal(indexer_sl(obj)[:key], obj.iloc[:2])
    tm.assert_equal(indexer_sl(obj)[key:key], obj.iloc[1:2])

    expected = obj.copy()
    expected.iloc[1] = 99
    obj.loc[key] = 99
    tm.assert_equal(obj, expected)


def test_multiplied_freq_label_inside_period_order_and_missing():
    # GH#15920
    pi = pd.period_range("2017-01-01", periods=3, freq="5min")
    key = pd.Timestamp("2017-01-01 00:07:30")

    ser = pd.Series(range(3), index=pi[::-1])
    tm.assert_series_equal(ser.loc[key:], ser.iloc[1:])
    tm.assert_series_equal(ser.loc[:key], ser.iloc[:2])
    tm.assert_series_equal(ser.loc[: str(key)], ser.iloc[:2])

    assert pi.take([1, 2, 0]).get_loc(key) == 0
    assert pi.insert(0, pd.NaT).get_loc(key) == 2
    assert pi.repeat(2).get_loc(key) == slice(2, 4)
    result = pi.take([1, 0, 1, 2]).get_loc(key)
    tm.assert_numpy_array_equal(result, np.array([True, False, True, False]))

    with pytest.raises(TypeError, match="cannot do slice indexing"):
        ser.loc[pd.NaT :]

    # in the gap between two periods
    ser = pd.Series(range(2), index=pi[::2])
    with pytest.raises(KeyError, match="2017-01-01 00:07:30"):
        ser.loc[key]
    tm.assert_series_equal(ser.loc[key:], ser.iloc[1:])
    for index in [pi[::2], pi[::-2]]:
        # the first moment after a period ends
        assert pd.Timestamp("2017-01-01 00:05") not in index

    # a Period key must still match exactly
    with pytest.raises(KeyError, match="2017-01-01 00:07"):
        pi.get_loc(pd.Period("2017-01-01 00:07", freq="5min"))


def test_multiplied_freq_label_overlapping_periods():
    # GH#15920 an exact match wins, otherwise the label is ambiguous
    pi = pd.PeriodIndex(["2017-01-01 00:00", "2017-01-01 00:01"], freq="5min")
    assert pi.get_loc(pd.Timestamp("2017-01-01 00:01")) == 1
    assert pi.get_loc(pd.Timestamp("2017-01-01 00:05")) == 1
    with pytest.raises(KeyError, match="2017-01-01 00:03"):
        pi.get_loc(pd.Timestamp("2017-01-01 00:03"))

    # no period starts on the 31st, and more than one contains its start
    pi = pd.PeriodIndex(["2016-12-30 06:00", "2016-12-30 15:00"], freq="36h")
    for index in [pi, pi[::-1]]:
        with pytest.raises(KeyError, match="2016-12-31"):
            index.get_loc("2016-12-31")


@pytest.mark.parametrize(
    "freq, start, label",
    [("2Y-JUN", "2000", "2001"), ("2Q-FEB", "2000Q1", "2000Q2")],
)
def test_multiplied_anchored_freq_string_inside_period(freq, start, label):
    # GH#15920
    ser = pd.Series(range(3), index=pd.period_range(start, periods=3, freq=freq))
    assert ser.loc[label] == 0
    tm.assert_series_equal(ser.loc[label:label], ser.iloc[:1])


@pytest.mark.parametrize("order", [[0, 1, 2, 3], [3, 2, 1, 0], [1, 3, 0, 2]])
def test_multiplied_freq_coarse_string_includes_straddling_period(order):
    # GH#15920 the periods start at 18:00, 01:00, 08:00 and 15:00
    pi = pd.period_range("2016-12-31 18:00", periods=4, freq="7h").take(order)
    ser = pd.Series(order, index=pi)
    tm.assert_series_equal(ser.loc["2017-01-01"], ser)
    tm.assert_series_equal(ser.loc["2016"], ser[ser == 0])

    if pi.is_monotonic_increasing:
        tm.assert_series_equal(ser.loc["2017-01-01":"2017-01-01"], ser)


def test_multiplied_freq_label_inside_period_multiindex_level():
    # GH#15920
    pi = pd.period_range("2017-01-01", periods=3, freq="5min")
    key = pd.Timestamp("2017-01-01 00:07")
    ser = pd.Series(range(6), index=pd.MultiIndex.from_product([pi, ["a", "b"]]))
    assert ser.loc[(key, "b")] == 3
    tm.assert_series_equal(ser.loc[key:], ser.iloc[2:])
