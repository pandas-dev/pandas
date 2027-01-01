"""test partial slicing on Series/Frame"""

from datetime import datetime

import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm


class TestSlicing:
    def test_string_index_series_name_converted(self):
        # GH#1644
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((10, 4)),
            index=pd.date_range("1/1/2000", periods=10),
        )

        result = df.loc["1/3/2000"]
        assert result.name == df.index[2]

        result = df.T["1/3/2000"]
        assert result.name == df.index[2]

    def test_stringified_slice_with_tz(self):
        # GH#2658
        start = "2013-01-07"
        idx = pd.date_range(start=start, freq="1D", periods=10, tz="America/New_York")
        df = pd.DataFrame(np.arange(10), index=idx)
        df["2013-01-14 23:44:34.437768-05:00":]  # no exception here

    def test_return_type_doesnt_depend_on_monotonicity(self):
        # GH#24892 we get Series back regardless of whether our DTI is monotonic
        dti = pd.date_range(start="2015-5-13 23:59:00", freq="min", periods=3)
        ser = pd.Series(range(3), index=dti)

        # non-monotonic index
        ser2 = pd.Series(range(3), index=[dti[1], dti[0], dti[2]])

        # key with resolution strictly lower than "min"
        key = "2015-5-14 00"

        # monotonic increasing index
        result = ser.loc[key]
        expected = ser.iloc[1:]
        tm.assert_series_equal(result, expected)

        # monotonic decreasing index
        result = ser.iloc[::-1].loc[key]
        expected = ser.iloc[::-1][:-1]
        tm.assert_series_equal(result, expected)

        # non-monotonic index
        result2 = ser2.loc[key]
        expected2 = ser2.iloc[::2]
        tm.assert_series_equal(result2, expected2)

    @pytest.mark.parametrize(
        "start, freq, key",
        [
            ("2005-01-01", "B", "2005-05"),
            ("2005-01-01", "h", "2005-01-10"),
            ("2005-01-01 20:00:00", "min", "2005-01-01 22"),
            ("2005-01-01 23:59:00", "s", "2005-01-01 23:59"),
        ],
    )
    def test_partial_date_slice_decreasing_returns_slice(self, start, freq, key):
        # monotonic decreasing should use searchsorted fast path
        #  and return a slice, not an ndarray
        dti = pd.date_range(start=start, periods=500, freq=freq)
        ser = pd.Series(np.arange(len(dti)), index=dti)

        expected = ser.loc[key].iloc[::-1]

        ser_desc = ser.iloc[::-1]
        result = ser_desc.loc[key]
        tm.assert_series_equal(result, expected)

        # check that the fast path actually returns a slice
        parsed, reso = ser_desc.index._parse_with_reso(key)
        indexer = ser_desc.index._partial_date_slice(reso, parsed)
        assert isinstance(indexer, slice)

    def test_partial_date_slice_decreasing_out_of_range(self):
        dti = pd.date_range(start="2005-01-01", periods=500, freq="D")
        ser_desc = pd.Series(np.arange(len(dti)), index=dti[::-1])

        with pytest.raises(KeyError, match=r"^'2004-01-01'$"):
            ser_desc["2004-01-01"]

        with pytest.raises(KeyError, match=r"^'2007-01-01'$"):
            ser_desc["2007-01-01"]

    def test_return_type_doesnt_depend_on_monotonicity_higher_reso(self):
        # GH#24892 we get Series back regardless of whether our DTI is monotonic
        dti = pd.date_range(start="2015-5-13 23:59:00", freq="min", periods=3)
        ser = pd.Series(range(3), index=dti)

        # non-monotonic index
        ser2 = pd.Series(range(3), index=[dti[1], dti[0], dti[2]])

        # key with resolution strictly *higher) than "min"
        key = "2015-5-14 00:00:00"

        # monotonic increasing index
        result = ser.loc[key]
        assert result == 1

        # monotonic decreasing index
        result = ser.iloc[::-1].loc[key]
        assert result == 1

        # non-monotonic index
        result2 = ser2.loc[key]
        assert result2 == 0

    def test_monotone_DTI_indexing_bug(self):
        # GH 19362
        # Testing accessing the first element in a monotonic descending
        # partial string indexing.

        df = pd.DataFrame(list(range(5)))
        date_list = [
            "2018-01-02",
            "2017-02-10",
            "2016-03-10",
            "2015-03-15",
            "2014-03-16",
        ]
        date_index = pd.DatetimeIndex(date_list)
        df["date"] = date_index
        expected = pd.DataFrame({0: list(range(5)), "date": date_index})
        tm.assert_frame_equal(df, expected)

        # We get a slice because df.index's resolution is hourly and we
        #  are slicing with a daily-resolution string.  If both were daily,
        #  we would get a single item back
        dti = pd.date_range("20170101 01:00:00", periods=3)
        df = pd.DataFrame({"A": [1, 2, 3]}, index=dti[::-1])

        expected = pd.DataFrame({"A": 1}, index=dti[-1:][::-1])
        result = df.loc["2017-01-03"]
        tm.assert_frame_equal(result, expected)

        result2 = df.iloc[::-1].loc["2017-01-03"]
        expected2 = expected.iloc[::-1]
        tm.assert_frame_equal(result2, expected2)

    def test_slice_year(self):
        dti = pd.date_range(freq="B", start=datetime(2005, 1, 1), periods=500)

        s = pd.Series(np.arange(len(dti)), index=dti)
        result = s["2005"]
        expected = s[s.index.year == 2005]
        tm.assert_series_equal(result, expected)

        df = pd.DataFrame(np.random.default_rng(2).random((len(dti), 5)), index=dti)
        result = df.loc["2005"]
        expected = df[df.index.year == 2005]
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "partial_dtime",
        [
            "2019",
            "2019Q4",
            "Dec 2019",
            "2019-12-31",
            "2019-12-31 23",
            "2019-12-31 23:59",
        ],
    )
    def test_slice_end_of_period_resolution(self, partial_dtime):
        # GH#31064
        dti = pd.date_range("2019-12-31 23:59:55.999999999", periods=10, freq="s")

        ser = pd.Series(range(10), index=dti)
        # GH#50907
        warn = Pandas4Warning if "Q" in partial_dtime else None
        msg = "quarterly string is deprecated" if warn else ""
        with tm.assert_produces_warning(warn, match=msg):
            result = ser[partial_dtime]
        expected = ser.iloc[:5]
        tm.assert_series_equal(result, expected)

    def test_slice_quarter(self):
        # GH#50907
        dti = pd.date_range(freq="D", start=datetime(2000, 6, 1), periods=500)

        s = pd.Series(np.arange(len(dti)), index=dti)
        with tm.assert_produces_warning(
            Pandas4Warning, match="quarterly string is deprecated"
        ):
            assert len(s["2001Q1"]) == 90

        df = pd.DataFrame(np.random.default_rng(2).random((len(dti), 5)), index=dti)
        with tm.assert_produces_warning(
            Pandas4Warning, match="quarterly string is deprecated"
        ):
            assert len(df.loc["1Q01"]) == 90

    def test_slice_month(self):
        dti = pd.date_range(freq="D", start=datetime(2005, 1, 1), periods=500)
        s = pd.Series(np.arange(len(dti)), index=dti)
        assert len(s["2005-11"]) == 30

        df = pd.DataFrame(np.random.default_rng(2).random((len(dti), 5)), index=dti)
        assert len(df.loc["2005-11"]) == 30

        tm.assert_series_equal(s["2005-11"], s["11-2005"])

    def test_partial_slice(self):
        rng = pd.date_range(freq="D", start=datetime(2005, 1, 1), periods=500)
        s = pd.Series(np.arange(len(rng)), index=rng)

        result = s["2005-05":"2006-02"]
        expected = s["20050501":"20060228"]
        tm.assert_series_equal(result, expected)

        result = s["2005-05":]
        expected = s["20050501":]
        tm.assert_series_equal(result, expected)

        result = s[:"2006-02"]
        expected = s[:"20060228"]
        tm.assert_series_equal(result, expected)

        result = s["2005-1-1"]
        assert result == s.iloc[0]

        with pytest.raises(KeyError, match=r"^'2004-12-31'$"):
            s["2004-12-31"]

    def test_partial_slice_daily(self):
        rng = pd.date_range(freq="h", start=datetime(2005, 1, 31), periods=500)
        s = pd.Series(np.arange(len(rng)), index=rng)

        result = s["2005-1-31"]
        tm.assert_series_equal(result, s.iloc[:24])

        with pytest.raises(KeyError, match=r"^'2004-12-31 00'$"):
            s["2004-12-31 00"]

    def test_partial_slice_hourly(self):
        rng = pd.date_range(
            freq="min", start=datetime(2005, 1, 1, 20, 0, 0), periods=500
        )
        s = pd.Series(np.arange(len(rng)), index=rng)

        result = s["2005-1-1"]
        tm.assert_series_equal(result, s.iloc[: 60 * 4])

        result = s["2005-1-1 20"]
        tm.assert_series_equal(result, s.iloc[:60])

        assert s["2005-1-1 20:00"] == s.iloc[0]
        with pytest.raises(KeyError, match=r"^'2004-12-31 00:15'$"):
            s["2004-12-31 00:15"]

    def test_partial_slice_minutely(self):
        rng = pd.date_range(
            freq="s", start=datetime(2005, 1, 1, 23, 59, 0), periods=500
        )
        s = pd.Series(np.arange(len(rng)), index=rng)

        result = s["2005-1-1 23:59"]
        tm.assert_series_equal(result, s.iloc[:60])

        result = s["2005-1-1"]
        tm.assert_series_equal(result, s.iloc[:60])

        assert s[pd.Timestamp("2005-1-1 23:59:00")] == s.iloc[0]
        with pytest.raises(KeyError, match=r"^'2004-12-31 00:00:00'$"):
            s["2004-12-31 00:00:00"]

    def test_partial_slice_second_precision(self):
        rng = pd.date_range(
            start=datetime(2005, 1, 1, 0, 0, 59, microsecond=999990),
            periods=20,
            freq="us",
        )
        s = pd.Series(np.arange(20), rng)

        tm.assert_series_equal(s["2005-1-1 00:00"], s.iloc[:10])
        tm.assert_series_equal(s["2005-1-1 00:00:59"], s.iloc[:10])

        tm.assert_series_equal(s["2005-1-1 00:01"], s.iloc[10:])
        tm.assert_series_equal(s["2005-1-1 00:01:00"], s.iloc[10:])

        assert s[pd.Timestamp("2005-1-1 00:00:59.999990")] == s.iloc[0]
        with pytest.raises(KeyError, match="2005-1-1 00:00:00"):
            s["2005-1-1 00:00:00"]

    def test_partial_slicing_dataframe(self, using_python_scalars):
        # GH14856
        # Test various combinations of string slicing resolution vs.
        # index resolution
        # - If string resolution is less precise than index resolution,
        # string is considered a slice
        # - If string resolution is equal to or more precise than index
        # resolution, string is considered an exact match
        formats = [
            "%Y",
            "%Y-%m",
            "%Y-%m-%d",
            "%Y-%m-%d %H",
            "%Y-%m-%d %H:%M",
            "%Y-%m-%d %H:%M:%S",
        ]
        resolutions = ["year", "month", "day", "hour", "minute", "second"]
        expected_type = int if using_python_scalars else np.int64
        for rnum, resolution in enumerate(resolutions[2:], 2):
            # we check only 'day', 'hour', 'minute' and 'second'
            unit = pd.Timedelta("1 " + resolution)
            middate = datetime(2012, 1, 1, 0, 0, 0)
            index = pd.DatetimeIndex([middate - unit, middate, middate + unit])
            values = [1, 2, 3]
            df = pd.DataFrame({"a": values}, index, dtype=np.int64)
            assert df.index.resolution == resolution

            # Timestamp with the same resolution as index
            # Should be exact match for Series (return scalar)
            # and raise KeyError for Frame
            for timestamp, expected in zip(index, values, strict=True):
                ts_string = timestamp.strftime(formats[rnum])
                # make ts_string as precise as index
                result = df["a"][ts_string]
                assert type(result) is expected_type
                assert result == expected
                msg = rf"^'{ts_string}'$"
                with pytest.raises(KeyError, match=msg):
                    df[ts_string]

            # Timestamp with resolution less precise than index
            for fmt in formats[:rnum]:
                for element, theslice in [[0, slice(None, 1)], [1, slice(1, None)]]:
                    ts_string = index[element].strftime(fmt)

                    # Series should return slice
                    result = df["a"][ts_string]
                    expected = df["a"][theslice]
                    tm.assert_series_equal(result, expected)

                    # pre-2.0 df[ts_string] was overloaded to interpret this
                    #  as slicing along index
                    with pytest.raises(KeyError, match=ts_string):
                        df[ts_string]

            # Timestamp with resolution more precise than index
            # Compatible with existing key
            # Should return scalar for Series
            # and raise KeyError for Frame
            for fmt in formats[rnum + 1 :]:
                ts_string = index[1].strftime(fmt)
                result = df["a"][ts_string]
                assert type(result) is expected_type
                assert result == 2
                msg = rf"^'{ts_string}'$"
                with pytest.raises(KeyError, match=msg):
                    df[ts_string]

            # Not compatible with existing key
            # Should raise KeyError
            for fmt, res in list(zip(formats, resolutions, strict=True))[rnum + 1 :]:
                ts = index[1] + pd.Timedelta("1 " + res)
                ts_string = ts.strftime(fmt)
                msg = rf"^'{ts_string}'$"
                with pytest.raises(KeyError, match=msg):
                    df["a"][ts_string]
                with pytest.raises(KeyError, match=msg):
                    df[ts_string]

    def test_partial_slicing_with_multiindex(self):
        # GH 4758
        # partial string indexing with a multi-index buggy
        df = pd.DataFrame(
            {
                "ACCOUNT": ["ACCT1", "ACCT1", "ACCT1", "ACCT2"],
                "TICKER": ["ABC", "MNP", "XYZ", "XYZ"],
                "val": [1, 2, 3, 4],
            },
            index=pd.date_range("2013-06-19 09:30:00", periods=4, freq="5min"),
        )
        df_multi = df.set_index(["ACCOUNT", "TICKER"], append=True)

        expected = pd.DataFrame(
            [[1]], index=pd.Index(["ABC"], name="TICKER"), columns=["val"]
        )
        result = df_multi.loc[("2013-06-19 09:30:00", "ACCT1")]
        tm.assert_frame_equal(result, expected)

        expected = df_multi.loc[
            (pd.Timestamp("2013-06-19 09:30:00", tz=None), "ACCT1", "ABC")
        ]
        result = df_multi.loc[("2013-06-19 09:30:00", "ACCT1", "ABC")]
        tm.assert_series_equal(result, expected)

        # partial string indexing on first level, scalar indexing on the other two
        result = df_multi.loc[("2013-06-19", "ACCT1", "ABC")]
        expected = df_multi.iloc[:1].droplevel([1, 2])
        tm.assert_frame_equal(result, expected)

    def test_partial_slicing_with_multiindex_series(self):
        # GH 4294
        # partial slice on a series mi
        ser = pd.Series(
            range(250),
            index=pd.MultiIndex.from_product(
                [pd.date_range("2000-1-1", periods=50), range(5)]
            ),
        )

        s2 = ser[:-1].copy()
        expected = s2["2000-1-4"]
        result = s2[pd.Timestamp("2000-1-4")]
        tm.assert_series_equal(result, expected)

        result = ser[pd.Timestamp("2000-1-4")]
        expected = ser["2000-1-4"]
        tm.assert_series_equal(result, expected)

        df2 = pd.DataFrame(ser)
        expected = df2.xs("2000-1-4")
        result = df2.loc[pd.Timestamp("2000-1-4")]
        tm.assert_frame_equal(result, expected)

    def test_xs_matches_loc_after_sort_multiindex(self):
        # GH 19451
        # after sort_index, .xs should
        # return the same result as .loc
        df = pd.DataFrame(
            [
                ["2017-01-01", "000001", "a", 4, 5],
                ["2017-01-02", "000001", "b", 4, 5],
                ["2017-01-01", "000002", "b", 4, 5],
                ["2017-01-02", "000002", "b", 4, 5],
                ["2017-02-02", "000001", "b", 4, 5],
                ["2017-02-03", "000002", "b", 4, 5],
            ],
            columns=["date", "code", "c", "d", "e"],
        )
        df = (
            df.assign(date=pd.to_datetime(df.date))
            .set_index(["date", "code"])
            .sort_index()
        )
        expected = df.loc["2017-01", slice(None)]
        result = df.xs("2017-01", level=0)
        tm.assert_frame_equal(result, expected)

    def test_partial_slice_requires_monotonicity(self):
        # Disallowed since 2.0 (GH 37819)
        ser = pd.Series(np.arange(10), pd.date_range("2014-01-01", periods=10))

        nonmonotonic = ser.iloc[[3, 5, 4]]
        timestamp = pd.Timestamp("2014-01-10")
        with pytest.raises(
            KeyError, match="Value based partial slicing on non-monotonic"
        ):
            nonmonotonic["2014-01-10":]

        # GH#13090 - improved error message for non-monotonic DatetimeIndex
        msg = "non-monotonic index with a missing label"
        with pytest.raises(KeyError, match=msg):
            nonmonotonic[timestamp:]

        with pytest.raises(
            KeyError, match="Value based partial slicing on non-monotonic"
        ):
            nonmonotonic.loc["2014-01-10":]

        with pytest.raises(KeyError, match=msg):
            nonmonotonic.loc[timestamp:]

    def test_loc_datetime_length_one(self):
        # GH16071
        df = pd.DataFrame(
            columns=["1"],
            index=pd.date_range("2016-10-01T00:00:00", "2016-10-01T23:59:59"),
        )
        result = df.loc[datetime(2016, 10, 1) :]
        tm.assert_frame_equal(result, df)

        result = df.loc["2016-10-01T00:00:00":]
        tm.assert_frame_equal(result, df)

    @pytest.mark.parametrize(
        "start",
        [
            "2018-12-02 21:50:00+00:00",
            pd.Timestamp("2018-12-02 21:50:00+00:00"),
            pd.Timestamp("2018-12-02 21:50:00+00:00").to_pydatetime(),
        ],
    )
    @pytest.mark.parametrize(
        "end",
        [
            "2018-12-02 21:52:00+00:00",
            pd.Timestamp("2018-12-02 21:52:00+00:00"),
            pd.Timestamp("2018-12-02 21:52:00+00:00").to_pydatetime(),
        ],
    )
    def test_getitem_with_datestring_with_UTC_offset(self, start, end):
        # GH 24076
        idx = pd.date_range(
            start="2018-12-02 14:50:00-07:00",
            end="2018-12-02 14:50:00-07:00",
            freq="1min",
        )
        df = pd.DataFrame(1, index=idx, columns=["A"])
        result = df[start:end]
        expected = df.iloc[0:3, :]
        tm.assert_frame_equal(result, expected)

        # GH 16785
        start = str(start)
        end = str(end)
        with pytest.raises(ValueError, match="Both dates must"):
            df[start : end[:-6]]

        # GH#29856 differing offsets are fine
        result = df[start:"2018-12-02 22:52:00+01:00"]
        tm.assert_frame_equal(result, expected)

        df = df.tz_localize(None)
        with pytest.raises(ValueError, match="The index must be timezone"):
            df[start:end]

    def test_slice_reduce_to_series(self):
        # GH 27516
        df = pd.DataFrame(
            {"A": range(24)}, index=pd.date_range("2000", periods=24, freq="ME")
        )
        expected = pd.Series(
            range(12), index=pd.date_range("2000", periods=12, freq="ME"), name="A"
        )
        result = df.loc["2000", "A"]
        tm.assert_series_equal(result, expected)


def test_string_slice_vs_datetime_slice_consistency():
    # GH#13929 - slicing with string endpoints at sub-second frequency
    # should produce the same result as slicing with datetime endpoints
    index = pd.date_range("2013-01-01 00:00:00", periods=80, freq="50ms")
    data = pd.DataFrame({"val": range(len(index))}, index=index)

    str_slice = data.loc["2013-01-01 00:00:01.000":"2013-01-01 00:00:02.000"]
    dt_slice = data.loc["2013-01-01 00:00:01.000" : datetime(2013, 1, 1, 0, 0, 2)]

    tm.assert_frame_equal(str_slice, dt_slice)


def test_datetimeindex_quarterly_slice_still_warns():
    # GH#50907 slice_locs suppresses the warning for its own internal parse of
    # the bounds; the user-facing warning from get_slice_bound must survive
    dti = pd.date_range("2001-01-01", periods=500, freq="D")
    ser = pd.Series(np.arange(len(dti)), index=dti)

    # one warning per bound; without the suppression the internal parse of each
    # bound would double that
    with tm.assert_produces_warning(
        Pandas4Warning, match="quarterly string is deprecated"
    ) as record:
        result = ser.loc["2001Q1":"2001Q3"]
    assert len(result) == 273
    assert len(record) == 2

    with tm.assert_produces_warning(
        Pandas4Warning, match="quarterly string is deprecated"
    ) as record:
        assert dti.slice_locs("2001Q1", "2001Q3") == (0, 273)
    assert len(record) == 2


@pytest.mark.parametrize(
    "offset, reverse",
    [(pd.DateOffset(days=1, hours=-2), False), (pd.DateOffset(days=1, hours=2), True)],
)
def test_partial_slice_quarter_generic_dateoffset_freq(offset, reverse):
    # GH#48210 a generic DateOffset has no rule_code, and its repr was being
    #  passed down to the parser as if it were one; any "-" in that repr then
    #  got read as a quarter anchor
    dti = pd.date_range("2022-01-01", periods=60, freq=offset)
    if reverse:
        dti = dti[::-1]
    assert "-" in dti.freqstr
    ser = pd.Series(np.arange(len(dti)), index=dti)

    with tm.assert_produces_warning(
        Pandas4Warning, match="quarterly string is deprecated"
    ):
        result = ser["2022Q1"]
    tm.assert_series_equal(result, ser)


@pytest.mark.parametrize("order", ["increasing", "decreasing", "unordered"])
def test_partial_slice_no_matches_raises(order):
    # GH#57596 a partial string matching none of our entries is an absent
    #  label, not a zero-length match
    dti = pd.to_datetime(
        ["2024-02-24 10:00:30", "2024-02-24 10:10:30", "2024-02-24 10:20:30"]
    )
    if order == "decreasing":
        dti = dti[::-1]
    elif order == "unordered":
        dti = dti[[1, 0, 2]]
    ser = pd.Series(np.arange(3), index=dti)

    assert "2024-02-24 10:08" not in dti
    with pytest.raises(KeyError, match="2024-02-24 10:08"):
        dti.get_loc("2024-02-24 10:08")
    with pytest.raises(KeyError, match="2024-02-24 10:08"):
        ser["2024-02-24 10:08"]
    with pytest.raises(KeyError, match="2024-02-24 10:08"):
        ser.at["2024-02-24 10:08"]
    with pytest.raises(KeyError, match="2024-02-24 10:08"):
        ser.to_frame().loc["2024-02-24 10:08"]

    # out of range entirely, which only the unordered arm used to get wrong
    with pytest.raises(KeyError, match="2030"):
        ser["2030"]

    # a window that does hold entries still selects them
    expected = ser[dti == "2024-02-24 10:10:30"]
    tm.assert_series_equal(ser["2024-02-24 10:10"], expected)


@pytest.mark.parametrize(
    "start, stop, expected_slice",
    [
        # start bound matches nothing
        ("2024-02-24 10:08", None, slice(1, 3)),
        # stop bound matches nothing
        (None, "2024-02-24 10:08", slice(0, 1)),
        # both bounds match nothing, and no entry falls between them
        ("2024-02-24 10:05", "2024-02-24 10:08", slice(0, 0)),
        # both bounds match nothing, but an entry falls between them
        ("2024-02-24 10:08", "2024-02-24 10:12", slice(1, 2)),
    ],
)
def test_partial_slice_multiindex_level_bound_no_matches(start, stop, expected_slice):
    # GH#57596 a slice bound matching no entry of the level used to select past
    #  it, unlike the same slice on the level itself
    lev = pd.to_datetime(
        ["2024-02-24 10:00:30", "2024-02-24 10:10:30", "2024-02-24 10:20:30"]
    )
    ser = pd.Series(range(6), index=pd.MultiIndex.from_product([lev, ["a", "b"]]))

    result = ser.loc[start:stop]

    expected = pd.Series(
        range(2 * expected_slice.start, 2 * expected_slice.stop),
        index=pd.MultiIndex.from_product([lev[expected_slice], ["a", "b"]]),
        dtype=ser.dtype,
    )
    tm.assert_series_equal(result, expected)


def test_partial_slice_empty_index_raises():
    # GH#57596 an empty index matches nothing either, as a plain empty Index does
    dti = pd.DatetimeIndex([])

    assert "2024" not in dti
    with pytest.raises(KeyError, match="2024"):
        dti.get_loc("2024")


@pytest.mark.parametrize("box", [pd.Timestamp, lambda ts: ts.to_pydatetime(), str])
def test_slice_bounds_with_different_timezones(tz_aware_fixture, box):
    # GH#29856 aware bounds need not share a tz; each is an exact instant
    idx = pd.date_range("2019-01-01", periods=48, freq="h", tz="Europe/Brussels")
    ser = pd.Series(np.arange(48), index=idx)
    start = pd.Timestamp("2019-01-01 05:00", tz="Europe/Brussels")
    end = box(pd.Timestamp("2019-01-02 03:00", tz="UTC").tz_convert(tz_aware_fixture))

    expected = ser.iloc[5:29]
    tm.assert_series_equal(ser.loc[start:end], expected)
    tm.assert_series_equal(ser.loc[str(start) : end], expected)
    tm.assert_series_equal(ser.iloc[::-1].loc[end:start], expected.iloc[::-1])


def test_partial_slice_non_iso_string_nanoseconds():
    # GH#64252
    dti = pd.date_range(
        "2016-01-01 10:00:00.123456788", periods=3, freq="ns", unit="ns"
    )
    ser = pd.Series(range(3), index=dti)
    key = "Jan 1 2016 10:00:00.123456789"

    assert ser.loc[key] == 1
    tm.assert_series_equal(ser.loc[key:], ser.iloc[1:])
    tm.assert_series_equal(ser.loc[:key], ser.iloc[:2])
