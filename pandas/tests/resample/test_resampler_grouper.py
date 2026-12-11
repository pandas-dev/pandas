import inspect
from textwrap import dedent

import numpy as np
import pytest

from pandas.compat import is_platform_windows
from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm
from pandas.core.indexes.datetimes import date_range


@pytest.fixture
def test_frame():
    return pd.DataFrame(
        {"A": [1] * 20 + [2] * 12 + [3] * 8, "B": np.arange(40)},
        index=date_range("1/1/2000", freq="s", periods=40, unit="ns"),
    )


def test_tab_complete_ipython6_warning(ip):
    from IPython.core.completer import provisionalcompleter

    code = dedent(
        """\
    import numpy as np
    from pandas import Series, date_range
    data = np.arange(10, dtype=np.float64)
    index = date_range("2020-01-01", periods=len(data))
    s = Series(data, index=index)
    rs = s.resample("D")
    """
    )
    ip.run_cell(code)

    # GH 31324 newer jedi version raises Deprecation warning;
    #  appears resolved 2021-02-02
    with tm.assert_produces_warning(None, raise_on_extra_warnings=False):
        with provisionalcompleter("ignore"):
            list(ip.Completer.completions("rs.", 1))


def test_deferred_with_groupby():
    # GH 12486
    # support deferred resample ops with groupby
    data = [
        ["2010-01-01", "A", 2],
        ["2010-01-02", "A", 3],
        ["2010-01-05", "A", 8],
        ["2010-01-10", "A", 7],
        ["2010-01-13", "A", 3],
        ["2010-01-01", "B", 5],
        ["2010-01-03", "B", 2],
        ["2010-01-04", "B", 1],
        ["2010-01-11", "B", 7],
        ["2010-01-14", "B", 3],
    ]

    df = pd.DataFrame(data, columns=["date", "id", "score"])
    df.date = pd.to_datetime(df.date)

    def f_0(x):
        return x.set_index("date").resample("D").asfreq()

    expected = df.groupby("id").apply(f_0)
    result = df.set_index("date").groupby("id").resample("D").asfreq()
    tm.assert_frame_equal(result, expected)

    df = pd.DataFrame(
        {
            "date": date_range(start="2016-01-01", periods=4, freq="W"),
            "group": [1, 1, 2, 2],
            "val": [5, 6, 7, 8],
        }
    ).set_index("date")

    def f_1(x):
        return x.resample("1D").ffill()

    expected = df.groupby("group").apply(f_1)
    result = df.groupby("group").resample("1D").ffill()
    tm.assert_frame_equal(result, expected)


def test_getitem(test_frame):
    g = test_frame.groupby("A")

    expected = g.B.apply(lambda x: x.resample("2s").mean())

    result = g.resample("2s").B.mean()
    tm.assert_series_equal(result, expected)

    result = g.B.resample("2s").mean()
    tm.assert_series_equal(result, expected)

    result = g.resample("2s").mean().B
    tm.assert_series_equal(result, expected)


def test_getitem_multiple():
    # GH 13174
    # multiple calls after selection causing an issue with aliasing
    data = [{"id": 1, "buyer": "A"}, {"id": 2, "buyer": "B"}]
    df = pd.DataFrame(data, index=date_range("2016-01-01", periods=2))
    r = df.groupby("id").resample("1D")
    result = r["buyer"].count()

    exp_mi = pd.MultiIndex.from_arrays([[1, 2], df.index], names=("id", None))
    expected = pd.Series(
        [1, 1],
        index=exp_mi,
        name="buyer",
    )
    tm.assert_series_equal(result, expected)

    result = r["buyer"].count()
    tm.assert_series_equal(result, expected)


def test_groupby_resample_on_api_with_getitem():
    # GH 17813
    df = pd.DataFrame(
        {"id": list("aabbb"), "date": date_range("1-1-2016", periods=5), "data": 1}
    )
    exp = df.set_index("date").groupby("id").resample("2D")["data"].sum()
    result = df.groupby("id").resample("2D", on="date")["data"].sum()
    tm.assert_series_equal(result, exp)


def test_groupby_resample_on_non_monotonic_across_groups():
    # GH#27343 group "b" has dates earlier than group "a"
    df = pd.DataFrame(
        {
            "ref": list("aaabb"),
            "time": pd.to_datetime(
                ["2014-12-31", "2015-12-31", "2016-12-31", "2012-12-31", "2014-12-31"]
            ),
            "value": 1,
        }
    )
    result = df.groupby("ref").resample("YE", on="time")["value"].sum()
    exp_mi = pd.MultiIndex.from_arrays(
        [
            list("aaabbb"),
            pd.to_datetime(
                [
                    "2014-12-31",
                    "2015-12-31",
                    "2016-12-31",
                    "2012-12-31",
                    "2013-12-31",
                    "2014-12-31",
                ]
            ),
        ],
        names=["ref", "time"],
    )
    expected = pd.Series([1, 1, 1, 1, 0, 1], index=exp_mi, name="value")
    tm.assert_series_equal(result, expected)


def test_groupby_resample_on_unsorted_index():
    # GH#59350 the row index must not affect resampling on a column
    df = pd.DataFrame(
        {
            "datetime": pd.to_datetime(["2024-07-30T00:00Z", "2024-07-30T00:01Z"]),
            "group": ["A", "A"],
            "value": [100, 200],
        },
        index=[1, 0],
    )
    result = df.groupby("group").resample("1min", on="datetime").agg({"value": "sum"})
    exp_mi = pd.MultiIndex.from_arrays(
        [["A", "A"], date_range("2024-07-30T00:00Z", periods=2, freq="min")],
        names=["group", "datetime"],
    )
    expected = pd.DataFrame({"value": [100, 200]}, index=exp_mi)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "index",
    [
        pd.Index([5, 3, 0, 1, 4, 2]),
        pd.Index([10, 20, 30, 40, 50, 60]),
        pd.Index([0, 0, 1, 1, 2, 2]),
        pd.Index(list("fedcba")),
        pd.MultiIndex.from_arrays([list("aabbcc"), [1, 0, 1, 0, 1, 0]]),
    ],
    ids=["shuffled", "non-range", "duplicates", "strings", "multiindex"],
)
@pytest.mark.parametrize(
    "method",
    [
        lambda rs: rs["value"].sum(),
        lambda rs: rs[["value"]].sum(),
        lambda rs: rs.agg({"value": "sum"}),
        lambda rs: rs["value"].agg(["sum", "max"]),
    ],
    ids=["select-column", "select-list", "dict-agg", "list-agg"],
)
@pytest.mark.parametrize("sort", [True, False])
def test_groupby_resample_on_index_labels_ignored(index, method, sort):
    # GH#59350 results must not depend on the row labels, including labels that
    # are not valid positions or are duplicated
    df = pd.DataFrame(
        {
            "group": list("BABABA"),
            "time": pd.to_datetime(
                [
                    "2024-01-01 00:02",
                    "2024-01-01 00:00",
                    "2024-01-01 00:01",
                    "2024-01-01 00:03",
                    "2024-01-01 00:00",
                    "2024-01-01 00:02",
                ]
            ),
            "value": [1, 2, 4, 8, 16, 32],
        },
        index=index,
    )
    gb = df.groupby("group", sort=sort)
    result = method(gb.resample("1min", on="time"))

    expected = method(
        df.reset_index(drop=True)
        .groupby("group", sort=sort)
        .resample("1min", on="time")
    )
    tm.assert_equal(result, expected)

    # B: 00:00 -> 16, 00:01 -> 4, 00:02 -> 1; A: 00:00 -> 2, 00:02 -> 32, 00:03 -> 8
    sums = method(df.groupby("group").resample("1min", on="time"))
    if isinstance(sums, pd.DataFrame):
        sums = sums.iloc[:, 0]
    assert sums.tolist() == [2, 0, 32, 8, 16, 4, 1]


def test_groupby_resample_on_multikey_dropna_false():
    # GH#59350 pairing the time values with each group by position keeps NaN
    # group keys working
    df = pd.DataFrame(
        {
            "k1": ["x", "x", np.nan, "x", np.nan],
            "k2": [1, 2, 1, 1, 1],
            "time": pd.to_datetime(
                [
                    "2024-01-01 00:01",
                    "2024-01-01 00:00",
                    "2024-01-01 00:00",
                    "2024-01-01 00:00",
                    "2024-01-01 00:01",
                ]
            ),
            "value": [1, 2, 4, 8, 16],
        },
        index=[40, 30, 20, 10, 0],
    )
    result = (
        df.groupby(["k1", "k2"], dropna=False)
        .resample("1min", on="time")["value"]
        .sum()
    )
    expected = (
        df.reset_index(drop=True)
        .groupby(["k1", "k2"], dropna=False)
        .resample("1min", on="time")["value"]
        .sum()
    )
    tm.assert_series_equal(result, expected)

    # x/1: 00:00 -> 8, 00:01 -> 1; x/2: 00:00 -> 2; NaN/1: 00:00 -> 4, 00:01 -> 16
    assert result.tolist() == [8, 1, 2, 4, 16]
    k1 = result.index.get_level_values("k1")
    assert k1.isna().tolist() == [False, False, False, True, True]


def test_groupby_with_origin():
    # GH 31809

    freq = "1399min"  # prime number that is smaller than 24h
    start, end = "1/1/2000 00:00:00", "1/31/2000 00:00"
    middle = "1/15/2000 00:00:00"

    rng = date_range(start, end, freq="1231min")  # prime number
    ts = pd.Series(np.random.default_rng(2).standard_normal(len(rng)), index=rng)
    ts2 = ts[middle:end]

    # proves that grouper without a fixed origin does not work
    # when dealing with unusual frequencies
    simple_grouper = pd.Grouper(freq=freq)
    count_ts = ts.groupby(simple_grouper).agg("count")
    count_ts = count_ts[middle:end]
    count_ts2 = ts2.groupby(simple_grouper).agg("count")
    with pytest.raises(AssertionError, match="Index are different"):
        tm.assert_index_equal(count_ts.index, count_ts2.index)

    # test origin on 1970-01-01 00:00:00
    origin = pd.Timestamp(0)
    adjusted_grouper = pd.Grouper(freq=freq, origin=origin)
    adjusted_count_ts = ts.groupby(adjusted_grouper).agg("count")
    adjusted_count_ts = adjusted_count_ts[middle:end]
    adjusted_count_ts2 = ts2.groupby(adjusted_grouper).agg("count")
    tm.assert_series_equal(adjusted_count_ts, adjusted_count_ts2)

    # test origin on 2049-10-18 20:00:00
    origin_future = pd.Timestamp(0) + pd.Timedelta("1399min") * 30_000
    adjusted_grouper2 = pd.Grouper(freq=freq, origin=origin_future)
    adjusted2_count_ts = ts.groupby(adjusted_grouper2).agg("count")
    adjusted2_count_ts = adjusted2_count_ts[middle:end]
    adjusted2_count_ts2 = ts2.groupby(adjusted_grouper2).agg("count")
    tm.assert_series_equal(adjusted2_count_ts, adjusted2_count_ts2)

    # both grouper use an adjusted timestamp that is a multiple of 1399 min
    # they should be equals even if the adjusted_timestamp is in the future
    tm.assert_series_equal(adjusted_count_ts, adjusted2_count_ts2)


def test_nearest():
    # GH 17496
    # Resample nearest
    index = date_range("1/1/2000", periods=3, freq="min", unit="ns")
    result = pd.Series(range(3), index=index).resample("20s").nearest()

    expected = pd.Series(
        [0, 0, 1, 1, 1, 2, 2],
        index=pd.DatetimeIndex(
            [
                "2000-01-01 00:00:00",
                "2000-01-01 00:00:20",
                "2000-01-01 00:00:40",
                "2000-01-01 00:01:00",
                "2000-01-01 00:01:20",
                "2000-01-01 00:01:40",
                "2000-01-01 00:02:00",
            ],
            dtype="datetime64[ns]",
            freq="20s",
        ),
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "f",
    [
        "first",
        "last",
        "median",
        "sem",
        "sum",
        "mean",
        "min",
        "max",
        "size",
        "count",
        "nearest",
        "bfill",
        "ffill",
        "asfreq",
        "ohlc",
    ],
)
def test_methods(f, test_frame):
    g = test_frame.groupby("A")
    r = g.resample("2s")

    result = getattr(r, f)()
    expected = g.apply(lambda x: getattr(x.resample("2s"), f)())
    tm.assert_equal(result, expected)


def test_methods_nunique(test_frame):
    # series only
    g = test_frame.groupby("A")
    r = g.resample("2s")
    result = r.B.nunique()
    expected = g.B.apply(lambda x: x.resample("2s").nunique())
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("f", ["std", "var"])
def test_methods_std_var(f, test_frame):
    g = test_frame.groupby("A")
    r = g.resample("2s")
    result = getattr(r, f)(ddof=1)
    expected = g.apply(lambda x: getattr(x.resample("2s"), f)(ddof=1))
    tm.assert_frame_equal(result, expected)


def test_apply(test_frame):
    g = test_frame.groupby("A")
    r = g.resample("2s")

    # reduction
    expected = g.resample("2s").sum()

    def f_0(x):
        return x.resample("2s").sum()

    msg = "Converting a Series or array of length 1 into a scalar"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = r.apply(f_0)
    tm.assert_frame_equal(result, expected)

    def f_1(x):
        return x.resample("2s").apply(lambda y: y.sum())

    result = g.apply(f_1)
    tm.assert_frame_equal(result, expected)


def test_apply_with_mutated_index():
    # GH 15169
    index = date_range("1-1-2015", "12-31-15", freq="D")
    df = pd.DataFrame(
        data={"col1": np.random.default_rng(2).random(len(index))}, index=index
    )

    def f(x):
        s = pd.Series([1, 2], index=["a", "b"])
        return s

    expected = df.groupby(pd.Grouper(freq="ME")).apply(f)

    result = df.resample("ME").apply(f)
    tm.assert_frame_equal(result, expected)

    # A case for series
    expected = df["col1"].groupby(pd.Grouper(freq="ME"), group_keys=False).apply(f)
    result = df["col1"].resample("ME").apply(f)
    tm.assert_series_equal(result, expected)


def test_apply_columns_multilevel():
    # GH 16231
    cols = pd.MultiIndex.from_tuples([("A", "a", "", "one"), ("B", "b", "i", "two")])
    ind = date_range(start="2017-01-01", freq="15Min", periods=8)
    df = pd.DataFrame(
        np.array([0] * 16, dtype=np.int64).reshape(8, 2), index=ind, columns=cols
    )
    agg_dict = {col: (np.sum if col[3] == "one" else np.mean) for col in df.columns}
    result = df.resample("h").apply(lambda x: agg_dict[x.name](x))
    expected = pd.DataFrame(
        2 * [[0, 0.0]],
        index=date_range(start="2017-01-01", freq="1h", periods=2),
        columns=pd.MultiIndex.from_tuples(
            [("A", "a", "", "one"), ("B", "b", "i", "two")]
        ),
    )
    tm.assert_frame_equal(result, expected)


def test_apply_non_naive_index():
    def weighted_quantile(series, weights, q):
        series = series.sort_values()
        cumsum = weights.reindex(series.index).fillna(0).cumsum()
        cutoff = cumsum.iloc[-1] * q
        return series[cumsum >= cutoff].iloc[0]

    times = date_range("2017-6-23 18:00", periods=8, freq="15min", tz="UTC")
    data = pd.Series([1.0, 1, 1, 1, 1, 2, 2, 0], index=times)
    weights = pd.Series([160.0, 91, 65, 43, 24, 10, 1, 0], index=times)

    result = data.resample("D").apply(weighted_quantile, weights=weights, q=0.5)
    ind = date_range(
        "2017-06-23 00:00:00+00:00", "2017-06-23 00:00:00+00:00", freq="D", tz="UTC"
    )
    expected = pd.Series([1.0], index=ind)
    tm.assert_series_equal(result, expected)


def test_resample_groupby_with_label(unit):
    # GH 13235
    index = date_range("2000-01-01", freq="2D", periods=5, unit=unit)
    df = pd.DataFrame(
        index=index, data={"col0": [0, 0, 1, 1, 2], "col1": [1, 1, 1, 1, 1]}
    )
    result = df.groupby("col0").resample("1W", label="left").sum()

    mi = [
        np.array([0, 0, 1, 2], dtype=np.int64),
        np.array(
            ["1999-12-26", "2000-01-02", "2000-01-02", "2000-01-02"],
            dtype=f"M8[{unit}]",
        ),
    ]
    mindex = pd.MultiIndex.from_arrays(mi, names=["col0", None])
    expected = pd.DataFrame(data={"col1": [1, 1, 2, 1]}, index=mindex)

    tm.assert_frame_equal(result, expected)


def test_consistency_with_window(test_frame):
    # consistent return values with window
    df = test_frame
    expected = pd.Index([1, 2, 3], name="A")
    result = df.groupby("A").resample("2s").mean()
    assert result.index.nlevels == 2
    tm.assert_index_equal(result.index.levels[0], expected)

    result = df.groupby("A").rolling(20).mean()
    assert result.index.nlevels == 2
    tm.assert_index_equal(result.index.levels[0], expected)


def test_median_duplicate_columns():
    # GH 14233

    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((20, 3)),
        columns=list("aaa"),
        index=date_range("2012-01-01", periods=20, freq="s"),
    )
    result = df.resample("5s").median()
    df.columns = ["a", "b", "c"]
    expected = df.resample("5s").median()
    expected.columns = result.columns
    tm.assert_frame_equal(result, expected)


def test_apply_to_one_column_of_df():
    # GH: 36951
    df = pd.DataFrame(
        {"col": range(10), "col1": range(10, 20)},
        index=date_range("2012-01-01", periods=10, freq="20min"),
    )

    # access "col" via getattr -> make sure we handle AttributeError
    result = df.resample("h").apply(lambda group: group.col.sum())
    expected = pd.Series(
        [3, 12, 21, 9], index=date_range("2012-01-01", periods=4, freq="h")
    )
    tm.assert_series_equal(result, expected)

    # access "col" via _getitem__ -> make sure we handle KeyErrpr
    result = df.resample("h").apply(lambda group: group["col"].sum())
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "func",
    [lambda x: x["col"] < "a", lambda x: x.col < "a"],
    ids=["getitem", "getattr"],
)
def test_apply_error_not_chained(func):
    # GH#50980 an error raised by the apply retry should not be chained onto the
    #  KeyError/AttributeError that triggered the retry
    df = pd.DataFrame(
        {"col": range(3)}, index=date_range("2012-01-01", periods=3, freq="h")
    )
    with pytest.raises(TypeError, match="Invalid comparison") as err:
        df.resample("h").apply(func)
    assert err.value.__context__ is None


def test_apply_error_not_chained_non_reducing():
    # GH#50980 same as above, for the retry after a non-reducing function raises
    #  "Must produce aggregated value"
    def func(x):
        if x.iloc[0] >= 3:
            return x < "a"
        return x.cumsum()

    ser = pd.Series([1, 2, 3, 4], index=date_range("2012-01-01", periods=4, freq="h"))
    with pytest.raises(TypeError, match="Invalid comparison") as err:
        ser.resample("2h").apply(func)
    assert err.value.__context__ is None


def test_resample_groupby_agg():
    # GH: 33548
    df = pd.DataFrame(
        {
            "cat": [
                "cat_1",
                "cat_1",
                "cat_2",
                "cat_1",
                "cat_2",
                "cat_1",
                "cat_2",
                "cat_1",
            ],
            "num": [5, 20, 22, 3, 4, 30, 10, 50],
            "date": [
                "2019-2-1",
                "2018-02-03",
                "2020-3-11",
                "2019-2-2",
                "2019-2-2",
                "2018-12-4",
                "2020-3-11",
                "2020-12-12",
            ],
        }
    )
    df["date"] = pd.to_datetime(df["date"])

    resampled = df.groupby("cat").resample("YE", on="date")
    expected = resampled[["num"]].sum()
    result = resampled.agg({"num": "sum"})

    tm.assert_frame_equal(result, expected)


def test_resample_groupby_agg_listlike():
    # GH 42905
    ts = pd.Timestamp("2021-02-28 00:00:00")
    df = pd.DataFrame(
        {"class": ["beta"], "value": [69]}, index=pd.Index([ts], name="date")
    )
    resampled = df.groupby("class").resample("ME")["value"]
    result = resampled.agg(["sum", "size"])
    expected = pd.DataFrame(
        [[69, 1]],
        index=pd.MultiIndex.from_arrays(
            [
                pd.Index(["beta"], name="class"),
                pd.DatetimeIndex([ts], freq="ME", name="date"),
            ]
        ),
        columns=["sum", "size"],
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("on", [None, "date"])
def test_resample_groupby_agg_listlike_excludes_keys(on):
    # GH#32162
    df = pd.DataFrame(
        {"a": [0, 1, 2, 3, 0, 1, 2], "cat": pd.Categorical(list("abccbaa"))},
        index=date_range("2020-01-01", freq="7h", periods=7, name="date"),
    )
    if on is not None:
        df = df.reset_index()
    resampled = df.groupby("cat", observed=True).resample("20h", on=on)
    result = resampled.agg(["sum", "mean"])
    expected = pd.concat(
        {"sum": resampled.sum(), "mean": resampled.mean()}, axis=1
    ).swaplevel(axis=1)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("keys", [["a"], ["a", "b"]])
def test_empty(keys):
    # GH 26411
    df = pd.DataFrame([], columns=["a", "b"], index=pd.TimedeltaIndex([]))
    result = df.groupby(keys).resample(rule=pd.to_timedelta("00:00:01")).mean()
    expected_columns = ["b"] if keys == ["a"] else []
    expected = (
        pd.DataFrame(columns=["a", "b"])
        .set_index(keys, drop=False)
        .set_index(pd.TimedeltaIndex([], freq="s"), append=True)[expected_columns]
    )
    if len(keys) == 1:
        expected.index.name = keys[0]

    tm.assert_frame_equal(result, expected)


def test_groupby_resample_ohlc_empty_excludes_keys():
    # GH#32162
    df = pd.DataFrame(
        {"a": [1, 2], "k": ["x", "y"]}, index=date_range("2020", periods=2)
    )
    result = df.iloc[:0].groupby("k").resample("D").ohlc()
    expected = df.groupby("k").resample("D").ohlc()
    tm.assert_index_equal(result.columns, expected.columns)


@pytest.mark.parametrize("consolidate", [True, False])
def test_resample_groupby_agg_object_dtype_all_nan(consolidate):
    # https://github.com/pandas-dev/pandas/issues/39329

    dates = date_range("2020-01-01", periods=15, freq="D", unit="ns")
    df1 = pd.DataFrame(
        {"key": "A", "date": dates, "col1": range(15), "col_object": "val"}
    )
    df2 = pd.DataFrame({"key": "B", "date": dates, "col1": range(15)})
    df = pd.concat([df1, df2], ignore_index=True)
    if consolidate:
        df = df._consolidate()

    result = df.groupby(["key"]).resample("W", on="date").min()
    idx = pd.MultiIndex.from_arrays(
        [
            ["A"] * 3 + ["B"] * 3,
            pd.to_datetime(["2020-01-05", "2020-01-12", "2020-01-19"] * 2).as_unit(
                "ns"
            ),
        ],
        names=["key", "date"],
    )
    expected = pd.DataFrame(
        {
            "col1": [0, 5, 12] * 2,
            "col_object": ["val"] * 3 + [np.nan] * 3,
        },
        index=idx,
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("min_count", [0, 1])
def test_groupby_resample_empty_sum_string(
    string_dtype_no_object, test_frame, min_count
):
    # https://github.com/pandas-dev/pandas/issues/60229
    dtype = string_dtype_no_object
    test_frame = test_frame.assign(B=pd.array([pd.NA] * len(test_frame), dtype=dtype))
    gbrs = test_frame.groupby("A").resample("40s")
    result = gbrs.sum(min_count=min_count)

    index = pd.MultiIndex(
        levels=[[1, 2, 3], [pd.to_datetime("2000-01-01", unit="ns").as_unit("ns")]],
        codes=[[0, 1, 2], [0, 0, 0]],
        names=["A", None],
    )
    value = "" if min_count == 0 else pd.NA
    expected = pd.DataFrame({"B": value}, index=index, dtype=dtype)
    tm.assert_frame_equal(result, expected)


def test_groupby_resample_with_list_of_keys():
    # GH 47362
    df = pd.DataFrame(
        data={
            "date": date_range(start="2016-01-01", periods=8),
            "group": [0, 0, 0, 0, 1, 1, 1, 1],
            "val": [1, 7, 5, 2, 3, 10, 5, 1],
        }
    )
    result = df.groupby("group").resample("2D", on="date")[["val"]].mean()

    mi_exp = pd.MultiIndex.from_arrays(
        [
            [0, 0, 1, 1],
            pd.DatetimeIndex(df["date"]._values[::2], freq="2D"),
        ],
        names=["group", "date"],
    )
    expected = pd.DataFrame(
        data={
            "val": [4.0, 3.5, 6.5, 3.0],
        },
        index=mi_exp,
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("keys", [["a"], ["a", "b"]])
def test_resample_no_index(keys):
    # GH 47705
    df = pd.DataFrame([], columns=["a", "b", "date"])
    df["date"] = pd.to_datetime(df["date"])
    df = df.set_index("date")
    result = df.groupby(keys).resample(rule=pd.to_timedelta("00:00:01")).mean()
    expected_columns = ["b"] if keys == ["a"] else []
    expected = pd.DataFrame(columns=["a", "b", "date"]).set_index(keys, drop=False)
    expected["date"] = pd.to_datetime(expected["date"])
    expected = expected.set_index("date", append=True, drop=True)[expected_columns]
    # set freq on the DatetimeIndex level to match resample output
    date_level = len(keys)  # "date" is appended after the key levels
    expected.index = expected.index.set_levels(
        pd.DatetimeIndex([], dtype="datetime64[s]", freq="s"),
        level=date_level,
    )
    if len(keys) == 1:
        expected.index.name = keys[0]

    tm.assert_frame_equal(result, expected)


def test_resample_no_columns():
    # GH#52484
    df = pd.DataFrame(
        index=pd.Index(
            pd.to_datetime(
                ["2018-01-01 00:00:00", "2018-01-01 12:00:00", "2018-01-02 00:00:00"]
            ),
            name="date",
        )
    )
    result = df.groupby([0, 0, 1]).resample(rule=pd.to_timedelta("06:00:00")).mean()
    index = pd.to_datetime(
        [
            "2018-01-01 00:00:00",
            "2018-01-01 06:00:00",
            "2018-01-01 12:00:00",
            "2018-01-02 00:00:00",
        ]
    )
    expected = pd.DataFrame(
        index=pd.MultiIndex(
            levels=[np.array([0, 1], dtype=np.intp), index],
            codes=[[0, 0, 0, 1], [0, 1, 2, 3]],
            names=[None, "date"],
        )
    )

    # GH#52710 - Index comes out as 32-bit on 64-bit Windows
    tm.assert_frame_equal(result, expected, check_index_type=not is_platform_windows())


def test_groupby_resample_size_all_index_same():
    # GH 46826
    df = pd.DataFrame(
        {"A": [1] * 3 + [2] * 3 + [1] * 3 + [2] * 3, "B": np.arange(12)},
        index=date_range("31/12/2000 18:00", freq="h", periods=12, unit="ns"),
    )
    result = df.groupby("A").resample("D").size()

    mi_exp = pd.MultiIndex.from_arrays(
        [
            [1, 1, 2, 2],
            pd.DatetimeIndex(["2000-12-31", "2001-01-01"] * 2, dtype="M8[ns]"),
        ],
        names=["A", None],
    )
    expected = pd.Series(
        3,
        index=mi_exp,
    )
    tm.assert_series_equal(result, expected)


def test_groupby_resample_on_index_with_list_of_keys():
    # GH 50840
    df = pd.DataFrame(
        data={
            "group": [0, 0, 0, 0, 1, 1, 1, 1],
            "val": [3, 1, 4, 1, 5, 9, 2, 6],
        },
        index=date_range(start="2016-01-01", periods=8, name="date"),
    )
    result = df.groupby("group").resample("2D")[["val"]].mean()

    mi_exp = pd.MultiIndex.from_arrays(
        [[0, 0, 1, 1], df.index[::2]], names=["group", "date"]
    )
    expected = pd.DataFrame(
        data={
            "val": [2.0, 2.5, 7.0, 4.0],
        },
        index=mi_exp,
    )
    tm.assert_frame_equal(result, expected)


def test_groupby_resample_on_index_with_list_of_keys_multi_columns():
    # GH 50876
    df = pd.DataFrame(
        data={
            "group": [0, 0, 0, 0, 1, 1, 1, 1],
            "first_val": [3, 1, 4, 1, 5, 9, 2, 6],
            "second_val": [2, 7, 1, 8, 2, 8, 1, 8],
            "third_val": [1, 4, 1, 4, 2, 1, 3, 5],
        },
        index=date_range(start="2016-01-01", periods=8, name="date"),
    )
    result = df.groupby("group").resample("2D")[["first_val", "second_val"]].mean()

    mi_exp = pd.MultiIndex.from_arrays(
        [[0, 0, 1, 1], df.index[::2]], names=["group", "date"]
    )
    expected = pd.DataFrame(
        data={
            "first_val": [2.0, 2.5, 7.0, 4.0],
            "second_val": [4.5, 4.5, 5.0, 4.5],
        },
        index=mi_exp,
    )
    tm.assert_frame_equal(result, expected)


def test_groupby_resample_on_index_with_list_of_keys_missing_column():
    # GH 50876
    df = pd.DataFrame(
        data={
            "group": [0, 0, 0, 0, 1, 1, 1, 1],
            "val": [3, 1, 4, 1, 5, 9, 2, 6],
        },
        index=pd.Series(
            date_range(start="2016-01-01", periods=8),
            name="date",
        ),
    )
    gb = df.groupby("group")
    rs = gb.resample("2D")
    with pytest.raises(KeyError, match="Columns not found"):
        rs[["val_not_in_dataframe"]]


def test_groupby_resample_agg_dict_as_index_false():
    # GH#52397 dict-style agg used to raise on as_index=False; should now
    # match the shape of calling the reduction directly on the resampler
    df = pd.DataFrame(
        {"a": np.repeat([0, 1, 2, 3, 4], 10), "b": range(50, 100)},
        index=date_range("2023-01-01", freq="1min", periods=50),
    )
    gb = df.groupby("a", as_index=False).resample("2min")
    result = gb.agg({"b": "min"})
    expected = gb.min()
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("level", ["t", 1])
def test_groupby_resample_level(level):
    # GH#54961
    mi = pd.MultiIndex.from_arrays(
        [[0, 0, 1, 1], pd.to_datetime(["2000-01-01 00:00", "2000-01-01 00:02"] * 2)],
        names=["g", "t"],
    )
    df = pd.DataFrame({"v": [1.0, 2.0, 3.0, 4.0]}, index=mi)
    result = df.groupby("g").resample("2min", level=level).sum()
    expected = df.reset_index("t").groupby("g").resample("2min", on="t").sum()
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"how": "max"},
        {"fill_method": "ffill"},
        {"limit": 1},
        {"sort": True},
        {"dropna": False},
    ],
)
def test_groupby_resample_extra_kwargs_deprecated(kwargs):
    # GH#54961
    df = pd.DataFrame(
        {"g": [0, 0, 1, 1], "v": [1.0, 2.0, 3.0, 4.0]},
        index=date_range("2000-01-01", periods=4, freq="2min"),
    )
    gb = df.groupby("g")
    msg = "Passing additional keyword arguments .* to DataFrameGroupBy.resample"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = gb.resample("1min", **kwargs).ffill()
    expected = gb.resample("1min").ffill()
    tm.assert_frame_equal(result, expected)


def test_groupby_resample_invalid_kwarg_raises_without_warning():
    # GH#54961
    df = pd.DataFrame(
        {"g": [0, 1], "v": [1.0, 2.0]},
        index=date_range("2000-01-01", periods=2, freq="min"),
    )
    with tm.assert_produces_warning(None):
        with pytest.raises(TypeError, match="unexpected keyword argument 'bogus'"):
            df.groupby("g").resample("1min", bogus=1)


def test_groupby_resample_signature_matches_resample():
    # GH#54961
    groupby_params = inspect.signature(pd.core.groupby.GroupBy.resample).parameters
    assert set(inspect.signature(pd.DataFrame.resample).parameters) <= set(
        groupby_params
    )
