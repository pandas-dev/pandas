import operator

import numpy as np
import pytest

from pandas._libs.tslibs import Timestamp

import pandas as pd
import pandas._testing as tm

from pandas.io.pytables import Term

pytestmark = [pytest.mark.single_cpu]


def test_select_columns_in_where(temp_hdfstore):
    # GH 6169
    # recreate multi-indexes when columns is passed
    # in the `where` argument
    index = pd.MultiIndex(
        levels=[["foo", "bar", "baz", "qux"], ["one", "two", "three"]],
        codes=[[0, 0, 0, 1, 1, 2, 2, 3, 3, 3], [0, 1, 2, 0, 1, 1, 2, 0, 1, 2]],
        names=["foo_name", "bar_name"],
    )

    # With a DataFrame
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 3)),
        index=index,
        columns=["A", "B", "C"],
    )

    temp_hdfstore.put("df", df, format="table", track_times=False)
    expected = df[["A"]]

    tm.assert_frame_equal(temp_hdfstore.select("df", columns=["A"]), expected)

    tm.assert_frame_equal(temp_hdfstore.select("df", where="columns=['A']"), expected)

    # With a Series
    s = pd.Series(np.random.default_rng(2).standard_normal(10), index=index, name="A")
    temp_hdfstore.put("s", s, format="table", track_times=False)
    tm.assert_series_equal(temp_hdfstore.select("s", where="columns=['A']"), s)


@pytest.mark.parametrize("iter_kwargs", [{"chunksize": 3}, {"iterator": True}])
@pytest.mark.parametrize(
    "where",
    ["columns=['A']", "columns!=['A']", "A>0 & columns=['A', 'B']"],
)
def test_select_iterator_columns_in_where_raises(temp_hdfstore, where, iter_kwargs):
    # GH#12953 a column selection in the `where` argument is a projection, not a
    # row filter, so it cannot be applied per-chunk; raise a clear error
    # pointing to the `columns` argument instead of a cryptic KeyError.
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )
    temp_hdfstore.append("df", df, data_columns=True)

    msg = "is a column projection, not a row filter"
    with pytest.raises(NotImplementedError, match=msg):
        temp_hdfstore.select("df", where=where, **iter_kwargs)

    # a plain row filter must keep working
    result = pd.concat(list(temp_hdfstore.select("df", where="A>0", **iter_kwargs)))
    tm.assert_frame_equal(result, temp_hdfstore.select("df", where="A>0"))


def test_select_as_coordinates_columns_in_where_raises(temp_hdfstore):
    # GH#12953 a column selection in the `where` argument is a projection, not a
    # row filter, so it cannot be expressed as row coordinates. Every
    # coordinate-based read -- select_as_coordinates and select_as_multiple --
    # raises the same clear error as the iterator path, rather than the cryptic
    # KeyError that read_coordinates used to produce.
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )
    temp_hdfstore.append("df1", df, data_columns=True)
    temp_hdfstore.append("df2", df.rename(columns="{}_2".format), data_columns=True)

    msg = "is a column projection, not a row filter"
    with pytest.raises(NotImplementedError, match=msg):
        temp_hdfstore.select_as_coordinates("df1", where="columns=['A']")

    with pytest.raises(NotImplementedError, match=msg):
        temp_hdfstore.select_as_multiple(
            ["df1", "df2"], where="columns=['A']", selector="df1"
        )

    # a plain row filter must keep returning coordinates
    coords = temp_hdfstore.select_as_coordinates("df1", where="A>0")
    assert len(coords) == (df["A"] > 0).sum()


@pytest.mark.parametrize("iter_kwargs", [{"chunksize": 50}, {"iterator": True}])
def test_select_iterator_condition_and_big_selector(temp_hdfstore, iter_kwargs):
    # GH#12953 a `where` that combines a numexpr row condition with a big-list
    # (>31 selectors) data-column filter is realized as a numexpr condition plus
    # a post-read filter. The chunked/iterator path reads by row coordinates, so
    # the filter must be applied when computing those coordinates -- otherwise it
    # is silently dropped and extra rows leak through.
    df = pd.DataFrame(
        {
            "ts": pd.bdate_range("2012-01-01", periods=300, unit="ns"),
            "users": ["a"] * 50
            + ["b"] * 50
            + ["c"] * 100
            + [f"a{i:03d}" for i in range(100)],
        }
    )
    temp_hdfstore.append("df", df, data_columns=["ts", "users"])

    selector = ["a", "b", "c"] + [f"a{i:03d}" for i in range(60)]
    where = "ts>=Timestamp('2012-02-01') and users=selector"

    expected = df[(df["ts"] >= Timestamp("2012-02-01")) & df["users"].isin(selector)]
    result = pd.concat(list(temp_hdfstore.select("df", where=where, **iter_kwargs)))
    tm.assert_frame_equal(result, expected)
    tm.assert_frame_equal(result, temp_hdfstore.select("df", where=where))


@pytest.mark.parametrize("op", ["==", "!="])
def test_select_big_selector_datetimetz_column(temp_hdfstore, op):
    # GH#12953 a big-list (>31 selectors) ==/!= filter on a datetimetz data
    # column is realized as a post-read filter (process_axes). The filter was
    # applied to the column's tz-naive .values, which never matched the
    # tz-aware selector, so a plain read silently returned the wrong rows
    # (nothing for ==, everything for !=) while the coordinate/iterator path
    # returned the right rows.
    ts = pd.date_range(
        "2020-01-01", periods=300, freq="h", tz="America/New_York", unit="ns"
    )
    df = pd.DataFrame({"ts": ts, "other": np.arange(300)})
    temp_hdfstore.append("df", df, data_columns=["ts", "other"])

    selector = list(ts[:60])
    where = f"ts {op} selector"

    isin = df["ts"].isin(selector)
    expected = df[isin if op == "==" else ~isin]

    result = temp_hdfstore.select("df", where=where)
    tm.assert_frame_equal(result, expected)

    # a plain read must match the iterator/coordinate path
    iter_result = pd.concat(list(temp_hdfstore.select("df", where=where, chunksize=50)))
    tm.assert_frame_equal(result, iter_result)


@pytest.mark.parametrize("column", ["num", "text", "ts"])
def test_select_ne_list_of_values(temp_hdfstore, column):
    # GH#68030 "col != [a, b]" OR-joined the per-value comparisons, and
    # "(col != a) | (col != b)" is true for every row, so the query silently
    # degraded to no filter at all. A single-element list was fine.
    df = pd.DataFrame(
        {
            "num": np.arange(40),
            "text": [f"s{i:02d}" for i in range(40)],
            "ts": pd.date_range("2020-01-01", periods=40, unit="ns"),
        }
    )
    temp_hdfstore.append("df", df, data_columns=True)

    selector = list(df[column][10:13])
    where = f"{column} != selector"
    expected = df[~df[column].isin(selector)]

    tm.assert_frame_equal(temp_hdfstore.select("df", where=where), expected)

    # the coordinate path must agree with a plain read
    coords = temp_hdfstore.select_as_coordinates("df", where=where)
    tm.assert_frame_equal(temp_hdfstore.select("df", where=coords), expected)


def test_select_ne_list_matches_post_read_filter(temp_hdfstore):
    # GH#68030 a >31-value "!=" list is realized as a post-read filter instead
    # of a numexpr condition; padding the list with values that are not in the
    # column must not change which rows come back
    df = pd.DataFrame({"num": np.arange(40)})
    temp_hdfstore.append("df", df, data_columns=True)

    small = [10, 11, 12]
    big = small + list(range(100, 135))
    expected = df[~df["num"].isin(small)]

    tm.assert_frame_equal(temp_hdfstore.select("df", where=f"num != {small}"), expected)
    tm.assert_frame_equal(temp_hdfstore.select("df", where=f"num != {big}"), expected)


@pytest.mark.parametrize(
    "where",
    [
        "a > 7 | b in {big}",
        "b in {big} | a > 7",
        "a > 7 | index in {big}",
        "(a > 7 | a < 1) | b in {big}",
        "(a > 7 & b < 9) | b in {big}",
        "b in {big} | b == 3",
        "a > 7 | b != {big}",
    ],
)
def test_select_or_with_large_list_raises(temp_hdfstore, where):
    # GH#71277 an "in" with more than 31 values is applied as a post-read filter
    # and the filter is ANDed with the numexpr condition, so an OR mixing the two
    # silently returned the rows matching both branches instead of either
    df = pd.DataFrame({"a": np.arange(10), "b": np.arange(10)})
    temp_hdfstore.append("df", df, format="table", data_columns=True)

    big = [*range(100, 140), 2]
    assert len(big) > 31
    msg = "the terms of an OR"
    with pytest.raises(NotImplementedError, match=msg):
        temp_hdfstore.select("df", where.format(big=big))
    with pytest.raises(NotImplementedError, match=msg):
        temp_hdfstore.select_as_coordinates("df", where.format(big=big))


@pytest.mark.parametrize(
    "where, mask",
    [
        # few enough values for a numexpr condition: the OR is evaluated in the table
        ("a > 7 | b in {small}", lambda df, v: (df.a > 7) | df.b.isin(v)),
        ("b in {small} | a > 7", lambda df, v: df.b.isin(v) | (df.a > 7)),
        ("a > 7 | index in {small}", lambda df, v: (df.a > 7) | df.index.isin(v)),
        # a large list that is ANDed with the rest is still a valid post-read filter
        (
            "(a > 7 | a < 1) & b in {big}",
            lambda df, v: ((df.a > 7) | (df.a < 1)) & df.b.isin(v),
        ),
        ("a > 7 & b in {big}", lambda df, v: (df.a > 7) & df.b.isin(v)),
    ],
)
def test_select_or_and_with_list_matches_in_memory(temp_hdfstore, where, mask):
    # GH#71277 the valid combinations around the OR with a large list still work
    df = pd.DataFrame({"a": np.arange(10), "b": np.arange(10)})
    temp_hdfstore.append("df", df, format="table", data_columns=True)

    big = [*range(100, 140), 2, 9]
    small = big[-21:]
    values = small if "{small}" in where else big
    where = where.format(small=small, big=big)

    result = temp_hdfstore.select("df", where)
    tm.assert_frame_equal(result, df[mask(df, values)])


_COMPARE = {
    "<": operator.lt,
    "<=": operator.le,
    ">": operator.gt,
    ">=": operator.ge,
    "==": operator.eq,
    "!=": operator.ne,
}


def test_select_not_in(temp_hdfstore):
    # "not in" is "!=" for every value: it used to fail to parse
    df = pd.DataFrame({"a": np.arange(10)})
    temp_hdfstore.append("df", df, data_columns=True)
    result = temp_hdfstore.select("df", where="a not in [1, 5, 9]")
    tm.assert_frame_equal(result, df[~df["a"].isin([1, 5, 9])])
    result = temp_hdfstore.select("df", where="a not in 3")
    tm.assert_frame_equal(result, df[df["a"] != 3])


def test_select_negated_constant_expression(temp_hdfstore):
    df = pd.DataFrame({"a": np.arange(-5, 5)})
    temp_hdfstore.append("df", df, data_columns=True)
    result = temp_hdfstore.select("df", where="a > -(1 + 1)")
    tm.assert_frame_equal(result, df[df["a"] > -2])

    # only arithmetic of constants can be folded
    with pytest.raises(NotImplementedError, match="unary minus"):
        temp_hdfstore.select("df", where="a > -(a + 1)")


@pytest.mark.parametrize("op", ["<", "<=", ">", ">="])
def test_select_string_column_inequality_skips_missing(temp_hdfstore, op):
    # GH#71277: Fixed-width string columns store missing values as a byte sentinel
    # (default b"nan"). Inequality comparisons must exclude the sentinel row.
    df = pd.DataFrame({"s": ["a", None, "j", "z", None, "b"], "x": range(6)})
    temp_hdfstore.append("df", df, data_columns=True)
    result = temp_hdfstore.select("df", where=f"s {op} 'j'")
    mask = _COMPARE[op](df["s"], "j") & df["s"].notna()
    expected = df[mask]
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("op", ["<", "<=", ">", ">="])
def test_select_ordered_categorical_comparison_skips_missing(temp_hdfstore, op):
    # a missing value is stored as the code -1, which sorts below every category
    cat = pd.Categorical(
        ["a", None, "b", "c", None, "a"], categories=list("abc"), ordered=True
    )
    df = pd.DataFrame({"cat": cat, "x": range(6)})
    temp_hdfstore.append("df", df, data_columns=True)
    result = temp_hdfstore.select("df", where=f"cat {op} 'b'")
    expected = df[_COMPARE[op](df["cat"], "b")]
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("op", ["<", "<=", ">", ">=", "==", "!="])
def test_select_period_column_comparison(temp_hdfstore, op):
    # a Period column is stored as int64 ordinals, with NaT as the smallest
    periods = pd.array(
        ["2020-01-01", None, "2020-01-03", "2020-01-04", None, "2020-01-06"],
        dtype="period[D]",
    )
    df = pd.DataFrame({"per": periods, "x": range(6)})
    temp_hdfstore.append("df", df, data_columns=True)
    result = temp_hdfstore.select("df", where=f"per {op} '2020-01-04'")
    mask = _COMPARE[op](df["per"], pd.Period("2020-01-04", "D"))
    tm.assert_frame_equal(result, df[mask])


def test_select_period_column_compared_to_scalar_int_raises(temp_hdfstore):
    periods = pd.array(
        ["2020-01-01", None, "2020-01-03", "2020-01-04", None, "2020-01-06"],
        dtype="period[D]",
    )
    df = pd.DataFrame({"per": periods, "x": range(6)})
    temp_hdfstore.append("df", df, data_columns=True)
    with pytest.raises(TypeError, match="Cannot compare Period column"):
        temp_hdfstore.select("df", where="per > 18266")


def test_select_pytablesexpr_in_where_list(temp_hdfstore):
    from pandas.core.computation.pytables import PyTablesExpr

    dti = pd.to_datetime(["2020-01-01", "2020-01-03", None] * 2)
    df = pd.DataFrame({"col": dti, "a": range(6)})
    temp_hdfstore.append("df", df, data_columns=True)
    queryables = temp_hdfstore.get_storer("df").queryables()
    expr = PyTablesExpr("col < '2020-01-02'", queryables=queryables)
    result = temp_hdfstore.select("df", where=[expr, "a == 3 | a == 1"])
    tm.assert_frame_equal(result, df.iloc[[3]])


@pytest.mark.parametrize(
    "make",
    [
        lambda x: np.array(x, dtype=np.int64),
        lambda x: pd.Index(x, dtype=np.int64),
        lambda x: pd.Series(x, dtype=np.int64),
    ],
    ids=["ndarray", "Index", "Series"],
)
@pytest.mark.parametrize("coords", [[], [1, 2, 5], [5, 1, 2], [0, 9]])
def test_coordinates_select_and_remove(temp_hdfstore, make, coords):
    df = pd.DataFrame({"a": range(10)})
    where = make(coords)
    temp_hdfstore.put("df", df, format="table", track_times=False)
    result = temp_hdfstore.select("df", where=where)
    tm.assert_index_equal(
        result.index.sort_values(), pd.Index(sorted(coords), dtype=result.index.dtype)
    )
    got = temp_hdfstore.select_as_coordinates("df", where=where)
    assert sorted(got.tolist()) == sorted(coords)

    # remove deletes exactly those rows, however they are ordered
    assert temp_hdfstore.remove("df", where=where) == len(coords)
    remaining = temp_hdfstore.select("df")
    tm.assert_frame_equal(remaining, df.drop(index=coords))


def test_direct_delete_empty_coordinates(temp_hdfstore):
    df = pd.DataFrame({"a": range(10)})
    temp_hdfstore.put("df", df, format="table", track_times=False)
    storer = temp_hdfstore.get_storer("df")
    assert storer.delete(where=pd.Index([], dtype=np.int64)) == 0
    assert storer.delete(where=pd.Series([], dtype=np.int64)) == 0
    assert storer.delete(where=np.array([], dtype=np.int64)) == 0
    tm.assert_frame_equal(temp_hdfstore.select("df"), df)


@pytest.mark.parametrize("start, stop", [(None, None), (4, 17), (0, 5), (10, None)])
def test_select_chunksize_with_where_and_start_stop(temp_hdfstore, start, stop):
    df = pd.DataFrame({"a": range(20), "b": np.arange(20) % 3})
    temp_hdfstore.append("df", df, data_columns=True)
    where = "b != 1"
    chunks = temp_hdfstore.select(
        "df", where=where, chunksize=3, start=start, stop=stop
    )
    result = pd.concat(list(chunks))
    expected = df.iloc[start:stop]
    tm.assert_frame_equal(result, expected[expected["b"] != 1])


def test_select_boolean_mask_with_start_stop(temp_hdfstore):
    df = pd.DataFrame({"a": range(20)})
    temp_hdfstore.put("df", df, format="table", track_times=False)

    mask = np.zeros(20, dtype=bool)
    mask[2] = True
    mask[7] = True
    mask[15] = True

    # 1. Full-table mask with window [5, 10): only row 7 selected
    result = temp_hdfstore.select("df", where=mask, start=5, stop=10)
    tm.assert_frame_equal(result, df.iloc[[7]])

    # 2. Window-sized mask for [5, 10): length 5, index 2 corresponds to row 7
    window_mask = np.zeros(5, dtype=bool)
    window_mask[2] = True
    result_window = temp_hdfstore.select("df", where=window_mask, start=5, stop=10)
    tm.assert_frame_equal(result_window, df.iloc[[7]])

    # 3. Mismatched length mask raises ValueError
    invalid_mask = np.zeros(8, dtype=bool)
    with pytest.raises(ValueError, match="Boolean mask length"):
        temp_hdfstore.select("df", where=invalid_mask, start=5, stop=10)


def test_select_with_dups(temp_hdfstore):
    # single dtypes
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)), columns=["A", "A", "B", "B"]
    )
    df.index = pd.date_range("20130101 9:30", periods=10, freq="min", unit="ns")

    temp_hdfstore.append("df", df)

    result = temp_hdfstore.select("df")
    expected = df
    tm.assert_frame_equal(result, expected)

    result = temp_hdfstore.select("df", columns=df.columns)
    expected = df
    tm.assert_frame_equal(result, expected)

    result = temp_hdfstore.select("df", columns=["A"])
    expected = df.loc[:, ["A"]]
    tm.assert_frame_equal(result, expected)


def test_select_with_dups_across_dtypes(temp_hdfstore):
    df = pd.concat(
        [
            pd.DataFrame(
                np.random.default_rng(2).standard_normal((10, 4)),
                columns=["A", "A", "B", "B"],
            ),
            pd.DataFrame(
                np.random.default_rng(2).integers(0, 10, size=20).reshape(10, 2),
                columns=["A", "C"],
            ),
        ],
        axis=1,
    )
    df.index = pd.date_range("20130101 9:30", periods=10, freq="min", unit="ns")

    temp_hdfstore.append("df", df)

    result = temp_hdfstore.select("df")
    expected = df
    tm.assert_frame_equal(result, expected)

    result = temp_hdfstore.select("df", columns=df.columns)
    expected = df
    tm.assert_frame_equal(result, expected)

    expected = df.loc[:, ["A"]]
    result = temp_hdfstore.select("df", columns=["A"])
    tm.assert_frame_equal(result, expected)

    expected = df.loc[:, ["B", "A"]]
    result = temp_hdfstore.select("df", columns=["B", "A"])
    tm.assert_frame_equal(result, expected)


def test_select_with_dups_across_index_and_columns(temp_hdfstore):
    df = pd.concat(
        [
            pd.DataFrame(
                np.random.default_rng(2).standard_normal((10, 4)),
                columns=["A", "A", "B", "B"],
            ),
            pd.DataFrame(
                np.random.default_rng(2).integers(0, 10, size=20).reshape(10, 2),
                columns=["A", "C"],
            ),
        ],
        axis=1,
    )
    df.index = pd.date_range("20130101 9:30", periods=10, freq="min", unit="ns")
    temp_hdfstore.append("df", df)
    temp_hdfstore.append("df", df)

    expected = df.loc[:, ["B", "A"]]
    expected = pd.concat([expected, expected])
    result = temp_hdfstore.select("df", columns=["B", "A"])
    tm.assert_frame_equal(result, expected)


def test_select(temp_hdfstore):
    # select with columns=
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )
    temp_hdfstore.append("df", df)
    result = temp_hdfstore.select("df", columns=["A", "B"])
    expected = df.reindex(columns=["A", "B"])
    tm.assert_frame_equal(expected, result)

    # equivalently
    result = temp_hdfstore.select("df", ["columns=['A', 'B']"])
    expected = df.reindex(columns=["A", "B"])
    tm.assert_frame_equal(expected, result)

    # with a data column
    temp_hdfstore.remove("df")
    temp_hdfstore.append("df", df, data_columns=["A"])
    result = temp_hdfstore.select("df", ["A > 0"], columns=["A", "B"])
    expected = df[df.A > 0].reindex(columns=["A", "B"])
    tm.assert_frame_equal(expected, result)

    # all a data columns
    temp_hdfstore.remove("df")
    temp_hdfstore.append("df", df, data_columns=True)
    result = temp_hdfstore.select("df", ["A > 0"], columns=["A", "B"])
    expected = df[df.A > 0].reindex(columns=["A", "B"])
    tm.assert_frame_equal(expected, result)

    # with a data column, but different columns
    temp_hdfstore.remove("df")
    temp_hdfstore.append("df", df, data_columns=["A"])
    result = temp_hdfstore.select("df", ["A > 0"], columns=["C", "D"])
    expected = df[df.A > 0].reindex(columns=["C", "D"])
    tm.assert_frame_equal(expected, result)


def test_select_dtypes_timestamp(temp_hdfstore):
    # with a Timestamp data column (GH #2637)
    df = pd.DataFrame(
        {
            "ts": pd.bdate_range("2012-01-01", periods=300, unit="ns"),
            "A": np.random.default_rng(2).standard_normal(300),
        }
    )
    temp_hdfstore.append("df", df, data_columns=["ts", "A"])

    result = temp_hdfstore.select("df", "ts>=Timestamp('2012-02-01')")
    expected = df[df.ts >= Timestamp("2012-02-01")]
    tm.assert_frame_equal(expected, result)


def test_select_dtypes_bools(temp_hdfstore):
    # bool columns (GH #2849)
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((5, 2)), columns=["A", "B"]
    )
    df["object"] = "foo"
    df.loc[4:5, "object"] = "bar"
    df["boolv"] = df["A"] > 0
    temp_hdfstore.append("df", df, data_columns=True)

    expected = df[df.boolv == True].reindex(columns=["A", "boolv"])  # noqa: E712
    for v in [True, "true", 1]:
        result = temp_hdfstore.select("df", f"boolv == {v}", columns=["A", "boolv"])
        tm.assert_frame_equal(expected, result)

    expected = df[df.boolv == False].reindex(columns=["A", "boolv"])  # noqa: E712
    for v in [False, "false", 0]:
        result = temp_hdfstore.select("df", f"boolv == {v}", columns=["A", "boolv"])
        tm.assert_frame_equal(expected, result)


def test_select_dtypes_integer_index(temp_hdfstore):
    df = pd.DataFrame(
        {
            "A": np.random.default_rng(2).random(20),
            "B": np.random.default_rng(2).random(20),
        }
    )
    temp_hdfstore.append("df_int", df)
    result = temp_hdfstore.select("df_int", "index<10 and columns=['A']")
    expected = df.reindex(index=list(df.index)[0:10], columns=["A"])
    tm.assert_frame_equal(expected, result)


def test_select_dtypes_float_index(temp_hdfstore):
    df = pd.DataFrame(
        {
            "A": np.random.default_rng(2).random(20),
            "B": np.random.default_rng(2).random(20),
            "index": np.arange(20, dtype="f8"),
        }
    )
    temp_hdfstore.append("df_float", df)
    result = temp_hdfstore.select("df_float", "index<10.0 and columns=['A']")
    expected = df.reindex(index=list(df.index)[0:10], columns=["A"])
    tm.assert_frame_equal(expected, result)


def test_select_dtypes_floats_without_nan(temp_hdfstore):
    df = pd.DataFrame({"cols": range(11), "values": range(11)}, dtype="float64")
    df["cols"] = (df["cols"] + 10).apply(str)

    temp_hdfstore.append("df1", df, data_columns=True)
    result = temp_hdfstore.select("df1", where="values>2.0")
    expected = df[df["values"] > 2.0]
    tm.assert_frame_equal(expected, result)


def test_select_dtypes_floats_with_nan(temp_hdfstore):
    df = pd.DataFrame({"cols": range(11), "values": range(11)}, dtype="float64")
    df["cols"] = (df["cols"] + 10).apply(str)
    df.iloc[0] = np.nan
    expected = df[df["values"] > 2.0]

    temp_hdfstore.append("df2", df, data_columns=True, index=False)
    result = temp_hdfstore.select("df2", where="values>2.0")
    tm.assert_frame_equal(expected, result)


def test_select_dtypes_floats_with_nan_not_first_position(temp_hdfstore):
    df = pd.DataFrame({"cols": range(11), "values": range(11)}, dtype="float64")
    df["cols"] = (df["cols"] + 10).apply(str)

    df.iloc[1] = np.nan
    expected = df[df["values"] > 2.0]

    temp_hdfstore.append("df4", df, data_columns=True)
    result = temp_hdfstore.select("df4", where="values>2.0")
    tm.assert_frame_equal(expected, result)


def test_select_dtypes_comparison_with_numpy_scalar(temp_hdfstore):
    # GH 11283
    df = pd.DataFrame(
        1.1 * np.arange(120).reshape((30, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.Index([f"i-{i}" for i in range(30)]),
    )

    expected = df[df["A"] > 0]

    temp_hdfstore.append("df", df, data_columns=True)
    np_zero = np.float64(0)  # noqa: F841
    result = temp_hdfstore.select("df", where=["A>np_zero"])
    tm.assert_frame_equal(expected, result)


@pytest.mark.parametrize(
    "where",
    [
        "(A % 3) == 0",
        "A % 3 == 0",
        "(A * 2) > 10",
        "(A + B) < 25",
        "A + 1",
    ],
)
def test_select_arithmetic_where_not_supported(temp_hdfstore, where):
    # GH#41100 arithmetic operators inside a where clause are not supported;
    # raise an informative error instead of an opaque PyTables one
    df = pd.DataFrame({"A": np.arange(0, 10), "B": np.arange(10, 20)})
    temp_hdfstore.append("df", df, data_columns=["A", "B"])

    msg = "arithmetic operations are not supported"
    with pytest.raises(NotImplementedError, match=msg):
        temp_hdfstore.select("df", where=[where])


def test_select_with_many_inputs(temp_hdfstore):
    df = pd.DataFrame(
        {
            "ts": pd.bdate_range("2012-01-01", periods=300, unit="ns"),
            "A": np.random.default_rng(2).standard_normal(300),
            "B": range(300),
            "users": ["a"] * 50
            + ["b"] * 50
            + ["c"] * 100
            + [f"a{i:03d}" for i in range(100)],
        }
    )
    temp_hdfstore.append("df", df, data_columns=["ts", "A", "B", "users"])

    # regular select
    result = temp_hdfstore.select("df", "ts>=Timestamp('2012-02-01')")
    expected = df[df.ts >= Timestamp("2012-02-01")]
    tm.assert_frame_equal(expected, result)

    # small selector
    result = temp_hdfstore.select(
        "df", "ts>=Timestamp('2012-02-01') & users=['a','b','c']"
    )
    expected = df[(df.ts >= Timestamp("2012-02-01")) & df.users.isin(["a", "b", "c"])]
    tm.assert_frame_equal(expected, result)

    # big selector along the columns
    selector = ["a", "b", "c"] + [f"a{i:03d}" for i in range(60)]
    result = temp_hdfstore.select(
        "df", "ts>=Timestamp('2012-02-01') and users=selector"
    )
    expected = df[(df.ts >= Timestamp("2012-02-01")) & df.users.isin(selector)]
    tm.assert_frame_equal(expected, result)

    selector = range(100, 200)
    result = temp_hdfstore.select("df", "B=selector")
    expected = df[df.B.isin(selector)]
    tm.assert_frame_equal(expected, result)
    assert len(result) == 100

    # big selector along the index
    selector = pd.Index(df.ts[0:100].values)
    result = temp_hdfstore.select("df", "ts=selector")
    expected = df[df.ts.isin(selector.values)]
    tm.assert_frame_equal(expected, result)
    assert len(result) == 100


def test_select_iterator(temp_hdfstore):
    # single table
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )
    temp_hdfstore.append("df", df)

    expected = temp_hdfstore.select("df")

    results = list(temp_hdfstore.select("df", iterator=True))
    result = pd.concat(results)
    tm.assert_frame_equal(expected, result)

    results = list(temp_hdfstore.select("df", chunksize=2))
    assert len(results) == 5
    result = pd.concat(results)
    tm.assert_frame_equal(expected, result)

    results = list(temp_hdfstore.select("df", chunksize=2))
    result = pd.concat(results)
    tm.assert_frame_equal(result, expected)


def test_select_iterator_no_where_skips_coordinates(temp_hdfstore):
    # GH#15937 chunked iteration without a `where` filter should not
    # materialize an np.arange(0, nrows) coordinate array, which can
    # exhaust memory on very large tables.
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )
    temp_hdfstore.append("df", df)

    it = temp_hdfstore.select("df", chunksize=2)
    it.get_result()
    assert it.coordinates is None

    where = "index >= '2000-01-01'"
    it_where = temp_hdfstore.select("df", where=where, chunksize=2)
    it_where.get_result()
    assert it_where.coordinates is not None


def test_select_iterator2(temp_h5_path):
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )
    df.to_hdf(temp_h5_path, key="df_non_table")

    msg = "can only use an iterator or chunksize on a table"
    with pytest.raises(TypeError, match=msg):
        pd.read_hdf(temp_h5_path, "df_non_table", chunksize=2)

    with pytest.raises(TypeError, match=msg):
        pd.read_hdf(temp_h5_path, "df_non_table", iterator=True)


def test_select_iterator3(temp_h5_path):
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )
    df.to_hdf(temp_h5_path, key="df", format="table")

    results = list(pd.read_hdf(temp_h5_path, "df", chunksize=2))
    result = pd.concat(results)

    assert len(results) == 5
    tm.assert_frame_equal(result, df)
    tm.assert_frame_equal(result, pd.read_hdf(temp_h5_path, "df"))


def test_select_iterator_multiple(temp_hdfstore):
    df1 = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )
    temp_hdfstore.append("df1", df1, data_columns=True)
    df2 = df1.copy().rename(columns="{}_2".format)
    df2["foo"] = "bar"
    temp_hdfstore.append("df2", df2)

    # full selection
    expected = temp_hdfstore.select_as_multiple(["df1", "df2"], selector="df1")
    results = list(
        temp_hdfstore.select_as_multiple(["df1", "df2"], selector="df1", chunksize=2)
    )
    result = pd.concat(results)
    tm.assert_frame_equal(expected, result)


def test_select_iterator_complete_8014(temp_hdfstore):
    # GH 8014
    # using iterator and where clause
    # no iterator
    expected = pd.DataFrame(
        np.random.default_rng(2).standard_normal((100064, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=100064, freq="s", unit="ns"),
    )
    temp_hdfstore.append("df", expected)

    beg_dt = expected.index[0]
    end_dt = expected.index[-1]

    # select w/o iteration and no where clause works
    result = temp_hdfstore.select("df")
    tm.assert_frame_equal(expected, result)

    # select w/o iterator and where clause, single term, begin
    # of range, works
    where = f"index >= '{beg_dt}'"
    result = temp_hdfstore.select("df", where=where)
    tm.assert_frame_equal(expected, result)

    # select w/o iterator and where clause, single term, end
    # of range, works
    where = f"index <= '{end_dt}'"
    result = temp_hdfstore.select("df", where=where)
    tm.assert_frame_equal(expected, result)

    # select w/o iterator and where clause, inclusive range,
    # works
    where = f"index >= '{beg_dt}' & index <= '{end_dt}'"
    result = temp_hdfstore.select("df", where=where)
    tm.assert_frame_equal(expected, result)


def test_select_iterator_complete_8014_full_range(temp_hdfstore):
    # GH 8014
    chunksize = 1e4
    expected = pd.DataFrame(
        np.random.default_rng(2).standard_normal((100064, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=100064, freq="s", unit="ns"),
    )
    temp_hdfstore.append("df", expected)

    beg_dt = expected.index[0]
    end_dt = expected.index[-1]

    # select w/iterator and no where clause works
    results = list(temp_hdfstore.select("df", chunksize=chunksize))
    result = pd.concat(results)
    tm.assert_frame_equal(expected, result)

    # select w/iterator and where clause, single term, begin of range
    where = f"index >= '{beg_dt}'"
    results = list(temp_hdfstore.select("df", where=where, chunksize=chunksize))
    result = pd.concat(results)
    tm.assert_frame_equal(expected, result)

    # select w/iterator and where clause, single term, end of range
    where = f"index <= '{end_dt}'"
    results = list(temp_hdfstore.select("df", where=where, chunksize=chunksize))
    result = pd.concat(results)
    tm.assert_frame_equal(expected, result)

    # select w/iterator and where clause, inclusive range
    where = f"index >= '{beg_dt}' & index <= '{end_dt}'"
    results = list(temp_hdfstore.select("df", where=where, chunksize=chunksize))
    result = pd.concat(results)
    tm.assert_frame_equal(expected, result)


def test_select_iterator_non_complete_8014(temp_hdfstore):
    # GH 8014
    # using iterator and where clause
    chunksize = 1e4

    # with iterator, non complete range
    expected = pd.DataFrame(
        np.random.default_rng(2).standard_normal((100064, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=100064, freq="s", unit="ns"),
    )
    temp_hdfstore.append("df", expected)

    beg_dt = expected.index[1]
    end_dt = expected.index[-2]

    # select w/iterator and where clause, single term, begin of range
    where = f"index >= '{beg_dt}'"
    results = list(temp_hdfstore.select("df", where=where, chunksize=chunksize))
    result = pd.concat(results)
    rexpected = expected[expected.index >= beg_dt]
    tm.assert_frame_equal(rexpected, result)

    # select w/iterator and where clause, single term, end of range
    where = f"index <= '{end_dt}'"
    results = list(temp_hdfstore.select("df", where=where, chunksize=chunksize))
    result = pd.concat(results)
    rexpected = expected[expected.index <= end_dt]
    tm.assert_frame_equal(rexpected, result)

    # select w/iterator and where clause, inclusive range
    where = f"index >= '{beg_dt}' & index <= '{end_dt}'"
    results = list(temp_hdfstore.select("df", where=where, chunksize=chunksize))
    result = pd.concat(results)
    rexpected = expected[(expected.index >= beg_dt) & (expected.index <= end_dt)]
    tm.assert_frame_equal(rexpected, result)


def test_select_iterator_non_complete_8014_empty_where(temp_hdfstore):
    chunksize = 1e4
    expected = pd.DataFrame(
        np.random.default_rng(2).standard_normal((100064, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=100064, freq="s", unit="ns"),
    )
    temp_hdfstore.append("df", expected)

    end_dt = expected.index[-1]

    # select w/iterator and where clause, single term, begin of range
    where = f"index > '{end_dt}'"
    results = list(temp_hdfstore.select("df", where=where, chunksize=chunksize))
    assert 0 == len(results)


def test_select_iterator_many_empty_frames(temp_hdfstore):
    # GH 8014
    # using iterator and where clause can return many empty
    # frames.
    chunksize = 10_000

    # with iterator, range limited to the first chunk
    expected = pd.DataFrame(
        np.random.default_rng(2).standard_normal((100064, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=100064, freq="s", unit="ns"),
    )
    temp_hdfstore.append("df", expected)

    beg_dt = expected.index[0]
    end_dt = expected.index[chunksize - 1]

    # select w/iterator and where clause, single term, begin of range
    where = f"index >= '{beg_dt}'"
    results = list(temp_hdfstore.select("df", where=where, chunksize=chunksize))
    result = pd.concat(results)
    rexpected = expected[expected.index >= beg_dt]
    tm.assert_frame_equal(rexpected, result)

    # select w/iterator and where clause, single term, end of range
    where = f"index <= '{end_dt}'"
    results = list(temp_hdfstore.select("df", where=where, chunksize=chunksize))

    assert len(results) == 1
    result = pd.concat(results)
    rexpected = expected[expected.index <= end_dt]
    tm.assert_frame_equal(rexpected, result)

    # select w/iterator and where clause, inclusive range
    where = f"index >= '{beg_dt}' & index <= '{end_dt}'"
    results = list(temp_hdfstore.select("df", where=where, chunksize=chunksize))

    # should be 1, is 10
    assert len(results) == 1
    result = pd.concat(results)
    rexpected = expected[(expected.index >= beg_dt) & (expected.index <= end_dt)]
    tm.assert_frame_equal(rexpected, result)

    # select w/iterator and where clause which selects
    # *nothing*.
    #
    # To be consistent with Python idiom I suggest this should
    # return [] e.g. `for e in []: print True` never prints
    # True.

    where = f"index <= '{beg_dt}' & index >= '{end_dt}'"
    results = list(temp_hdfstore.select("df", where=where, chunksize=chunksize))

    # should be []
    assert len(results) == 0


def test_frame_select(temp_hdfstore):
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )

    temp_hdfstore.put("frame", df, format="table", track_times=False)
    date = df.index[len(df) // 2]

    crit1 = Term("index>=date")
    assert crit1.env.scope["date"] == date

    crit2 = "columns=['A', 'D']"
    crit3 = "columns=A"

    result = temp_hdfstore.select("frame", [crit1, crit2])
    expected = df.loc[date:, ["A", "D"]]
    tm.assert_frame_equal(result, expected)

    result = temp_hdfstore.select("frame", [crit3])
    expected = df.loc[:, ["A"]]
    tm.assert_frame_equal(result, expected)

    # invalid terms
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )
    temp_hdfstore.append("df_time", df)
    msg = "day (is out of range for month|0 must be in range)"
    with pytest.raises(ValueError, match=msg):
        temp_hdfstore.select("df_time", "index>0")

    # can't select if not written as table
    # temp_hdfstore['frame'] = df
    # with pytest.raises(ValueError):
    #     temp_hdfstore.select('frame', [crit1, crit2])


def test_frame_select_complex(temp_hdfstore):
    # select via complex criteria

    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )
    df["string"] = "foo"
    df.loc[df.index[0:4], "string"] = "bar"

    temp_hdfstore.put(
        "df", df, format="table", data_columns=["string"], track_times=False
    )

    # empty
    result = temp_hdfstore.select("df", 'index>df.index[3] & string="bar"')
    expected = df.loc[(df.index > df.index[3]) & (df.string == "bar")]
    tm.assert_frame_equal(result, expected)

    result = temp_hdfstore.select("df", 'index>df.index[3] & string="foo"')
    expected = df.loc[(df.index > df.index[3]) & (df.string == "foo")]
    tm.assert_frame_equal(result, expected)

    # or
    result = temp_hdfstore.select("df", 'index>df.index[3] | string="bar"')
    expected = df.loc[(df.index > df.index[3]) | (df.string == "bar")]
    tm.assert_frame_equal(result, expected)

    # OR-ing an AND-ed condition over indexed columns warns about GH#50598,
    # even though this particular query does return the right rows
    with tm.assert_produces_warning(UserWarning, match="GH#50598"):
        result = temp_hdfstore.select(
            "df", '(index>df.index[3] & index<=df.index[6]) | string="bar"'
        )
    expected = df.loc[
        ((df.index > df.index[3]) & (df.index <= df.index[6])) | (df.string == "bar")
    ]
    tm.assert_frame_equal(result, expected)

    # invert
    result = temp_hdfstore.select("df", 'string!="bar"')
    expected = df.loc[df.string != "bar"]
    tm.assert_frame_equal(result, expected)

    # invert not implemented in numexpr :(
    msg = "cannot use an invert condition when passing to numexpr"
    with pytest.raises(NotImplementedError, match=msg):
        temp_hdfstore.select("df", '~(string="bar")')

    # invert ok for filters
    result = temp_hdfstore.select("df", "~(columns=['A','B'])")
    expected = df.loc[:, df.columns.difference(["A", "B"])]
    tm.assert_frame_equal(result, expected)

    # in
    result = temp_hdfstore.select("df", "index>df.index[3] & columns in ['A','B']")
    expected = df.loc[df.index > df.index[3]].reindex(columns=["A", "B"])
    tm.assert_frame_equal(result, expected)


def test_frame_select_complex2(tmp_path):
    pp = tmp_path / "params.hdf"
    hh = tmp_path / "hist.hdf"

    # use non-trivial selection criteria
    params = pd.DataFrame({"A": [1, 1, 2, 2, 3]})
    params.to_hdf(pp, key="df", mode="w", format="table", data_columns=["A"])

    selection = pd.read_hdf(pp, "df", where="A=[2,3]")
    hist = pd.DataFrame(
        np.random.default_rng(2).standard_normal((25, 1)),
        columns=["data"],
        index=pd.MultiIndex.from_tuples(
            [(i, j) for i in range(5) for j in range(5)], names=["l1", "l2"]
        ),
    )

    hist.to_hdf(hh, key="df", mode="w", format="table")

    expected = pd.read_hdf(hh, "df", where="l1=[2, 3, 4]")

    # scope with list like
    l0 = selection.index.tolist()  # noqa: F841
    with pd.HDFStore(hh) as store:
        result = store.select("df", where="l1=l0")
        tm.assert_frame_equal(result, expected)

    result = pd.read_hdf(hh, "df", where="l1=l0")
    tm.assert_frame_equal(result, expected)

    # index
    index = selection.index  # noqa: F841
    result = pd.read_hdf(hh, "df", where="l1=index")
    tm.assert_frame_equal(result, expected)

    result = pd.read_hdf(hh, "df", where="l1=selection.index")
    tm.assert_frame_equal(result, expected)

    result = pd.read_hdf(hh, "df", where="l1=selection.index.tolist()")
    tm.assert_frame_equal(result, expected)

    result = pd.read_hdf(hh, "df", where="l1=list(selection.index)")
    tm.assert_frame_equal(result, expected)

    # scope with index
    with pd.HDFStore(hh) as store:
        result = store.select("df", where="l1=index")
        tm.assert_frame_equal(result, expected)

        result = store.select("df", where="l1=selection.index")
        tm.assert_frame_equal(result, expected)

        result = store.select("df", where="l1=selection.index.tolist()")
        tm.assert_frame_equal(result, expected)

        result = store.select("df", where="l1=list(selection.index)")
        tm.assert_frame_equal(result, expected)


def test_invalid_filtering(temp_hdfstore):
    # can't use more than one filter (atm)

    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )

    temp_hdfstore.put("df", df, format="table", track_times=False)

    msg = "unable to collapse Joint Filters"
    # not implemented
    with pytest.raises(NotImplementedError, match=msg):
        temp_hdfstore.select("df", "columns=['A'] | columns=['B']")

    # in theory we could deal with this
    with pytest.raises(NotImplementedError, match=msg):
        temp_hdfstore.select("df", "columns=['A','B'] & columns=['C']")


def test_string_select(temp_hdfstore):
    # GH 2973
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )

    # test string ==/!=
    df["x"] = "none"
    df.loc[df.index[2:7], "x"] = ""

    temp_hdfstore.append("df", df, data_columns=["x"])

    result = temp_hdfstore.select("df", "x=none")
    expected = df[df.x == "none"]
    tm.assert_frame_equal(result, expected)

    result = temp_hdfstore.select("df", "x!=none")
    expected = df[df.x != "none"]
    tm.assert_frame_equal(result, expected)

    df2 = df.copy()
    df2.loc[df2.x == "", "x"] = np.nan

    temp_hdfstore.append("df2", df2, data_columns=["x"])
    result = temp_hdfstore.select("df2", "x!=none")
    expected = df2[pd.isna(df2.x)]
    tm.assert_frame_equal(result, expected)

    # int ==/!=
    df["int"] = 1
    df.loc[df.index[2:7], "int"] = 2

    temp_hdfstore.append("df3", df, data_columns=["int"])

    result = temp_hdfstore.select("df3", "int=2")
    expected = df[df.int == 2]
    tm.assert_frame_equal(result, expected)

    result = temp_hdfstore.select("df3", "int!=2")
    expected = df[df.int != 2]
    tm.assert_frame_equal(result, expected)


def test_select_as_multiple(temp_hdfstore):
    df1 = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B", unit="ns"),
    )
    df2 = df1.copy().rename(columns="{}_2".format)
    df2["foo"] = "bar"

    msg = "keys must be a list/tuple"
    # no tables stored
    with pytest.raises(TypeError, match=msg):
        temp_hdfstore.select_as_multiple(None, where=["A>0", "B>0"], selector="df1")

    temp_hdfstore.append("df1", df1, data_columns=["A", "B"])
    temp_hdfstore.append("df2", df2)

    # exceptions
    with pytest.raises(TypeError, match=msg):
        temp_hdfstore.select_as_multiple(None, where=["A>0", "B>0"], selector="df1")

    with pytest.raises(TypeError, match=msg):
        temp_hdfstore.select_as_multiple([None], where=["A>0", "B>0"], selector="df1")

    msg = "'No object named df3 in the file'"
    with pytest.raises(KeyError, match=msg):
        temp_hdfstore.select_as_multiple(
            ["df1", "df3"], where=["A>0", "B>0"], selector="df1"
        )

    with pytest.raises(KeyError, match=msg):
        temp_hdfstore.select_as_multiple(["df3"], where=["A>0", "B>0"], selector="df1")

    with pytest.raises(KeyError, match="'No object named df4 in the file'"):
        temp_hdfstore.select_as_multiple(
            ["df1", "df2"], where=["A>0", "B>0"], selector="df4"
        )

    # default select
    result = temp_hdfstore.select("df1", ["A>0", "B>0"])
    expected = temp_hdfstore.select_as_multiple(
        ["df1"], where=["A>0", "B>0"], selector="df1"
    )
    tm.assert_frame_equal(result, expected)
    expected = temp_hdfstore.select_as_multiple(
        "df1", where=["A>0", "B>0"], selector="df1"
    )
    tm.assert_frame_equal(result, expected)

    # multiple
    result = temp_hdfstore.select_as_multiple(
        ["df1", "df2"], where=["A>0", "B>0"], selector="df1"
    )
    expected = pd.concat([df1, df2], axis=1)
    expected = expected[(expected.A > 0) & (expected.B > 0)]
    tm.assert_frame_equal(result, expected)

    # multiple (diff selector)
    result = temp_hdfstore.select_as_multiple(
        ["df1", "df2"], where="index>df2.index[4]", selector="df2"
    )
    expected = pd.concat([df1, df2], axis=1)
    expected = expected[5:]
    tm.assert_frame_equal(result, expected)

    # test exception for diff rows
    df3 = df1.copy().head(2)
    temp_hdfstore.append("df3", df3)
    msg = "all tables must have exactly the same nrows!"
    with pytest.raises(ValueError, match=msg):
        temp_hdfstore.select_as_multiple(
            ["df1", "df3"], where=["A>0", "B>0"], selector="df1"
        )


def test_nan_selection_bug_4858(temp_hdfstore):
    df = pd.DataFrame({"cols": range(6), "values": range(6)}, dtype="float64")
    df["cols"] = (df["cols"] + 10).apply(str)
    df.iloc[0] = np.nan

    expected = pd.DataFrame(
        {"cols": ["13.0", "14.0", "15.0"], "values": [3.0, 4.0, 5.0]},
        index=[3, 4, 5],
    )

    # write w/o the index on that particular column
    temp_hdfstore.append("df", df, data_columns=True, index=["cols"])
    result = temp_hdfstore.select("df", where="values>2.0")
    tm.assert_frame_equal(result, expected)


def test_query_with_nested_special_character(temp_hdfstore):
    df = pd.DataFrame(
        {
            "a": ["a", "a", "c", "b", "test & test", "c", "b", "e"],
            "b": [1, 2, 3, 4, 5, 6, 7, 8],
        }
    )
    expected = df[df.a == "test & test"]
    temp_hdfstore.append("test", df, format="table", data_columns=True)
    result = temp_hdfstore.select("test", 'a = "test & test"')
    tm.assert_frame_equal(expected, result)


def test_query_long_float_literal(temp_hdfstore):
    # GH 14241
    df = pd.DataFrame({"A": [1000000000.0009, 1000000000.0011, 1000000000.0015]})

    temp_hdfstore.append("test", df, format="table", data_columns=True)

    cutoff = 1000000000.0006
    result = temp_hdfstore.select("test", f"A < {cutoff:.4f}")
    assert result.empty

    cutoff = 1000000000.0010
    result = temp_hdfstore.select("test", f"A > {cutoff:.4f}")
    expected = df.loc[[1, 2], :]
    tm.assert_frame_equal(expected, result)

    exact = 1000000000.0011
    result = temp_hdfstore.select("test", f"A == {exact:.4f}")
    expected = df.loc[[1], :]
    tm.assert_frame_equal(expected, result)


def test_query_compare_column_type(temp_hdfstore):
    # GH 15492
    df = pd.DataFrame(
        {
            "date": ["2014-01-01", "2014-01-02"],
            "real_date": pd.date_range("2014-01-01", periods=2, unit="ns"),
            "float": [1.1, 1.2],
            "int": [1, 2],
        },
        columns=["date", "real_date", "float", "int"],
    )

    temp_hdfstore.append("test", df, format="table", data_columns=True)

    ts = Timestamp("2014-01-01")  # noqa: F841
    result = temp_hdfstore.select("test", where="real_date > ts")
    expected = df.loc[[1], :]
    tm.assert_frame_equal(expected, result)

    for op in ["<", ">", "=="]:
        # non strings to string column always fail
        for v in [2.1, True, Timestamp("2014-01-01"), pd.Timedelta(1, "s")]:
            query = f"date {op} v"
            msg = f"Cannot compare {v} of type {type(v)} to string column"
            with pytest.raises(TypeError, match=msg):
                temp_hdfstore.select("test", where=query)

        # strings to other columns must be convertible to type
        v = "a"
        for col in ["int", "float", "real_date"]:
            query = f"{col} {op} v"
            if col == "real_date":
                msg = 'Given date string "a" not likely a datetime'
            else:
                msg = "could not convert string to"
            with pytest.raises(ValueError, match=msg):
                temp_hdfstore.select("test", where=query)

        for v, col in zip(
            ["1", "1.1", "2014-01-01"], ["int", "float", "real_date"], strict=True
        ):
            query = f"{col} {op} v"
            result = temp_hdfstore.select("test", where=query)

            if op == "==":
                expected = df.loc[[0], :]
            elif op == ">":
                expected = df.loc[[1], :]
            else:
                expected = df.loc[[], :]
            tm.assert_frame_equal(expected, result)


@pytest.mark.parametrize("where", ["", (), (None,), [], [None]])
def test_select_empty_where(temp_hdfstore, where):
    # GH26610

    df = pd.DataFrame([1, 2, 3])
    temp_hdfstore.put("df", df, "t", track_times=False)
    result = pd.read_hdf(temp_hdfstore, "df", where=where)
    tm.assert_frame_equal(result, df)


@pytest.mark.parametrize("value", [1.5, 2.5, -1.5, -0.5])
@pytest.mark.parametrize("op", ["==", "!=", "<", "<=", ">", ">="])
@pytest.mark.parametrize("indexed", [True, False])
def test_select_integer_column_non_integer_value(temp_hdfstore, op, value, indexed):
    # GH#68032 a value that is not a whole number equals no row of an integer
    # column, so the query must not compare against a rounded value
    df = pd.DataFrame({"i": [-3, -2, -1, 0, 1, 2, 3]})
    temp_hdfstore.append("t", df, data_columns=True, index=indexed)

    result = temp_hdfstore.select("t", where=f"i {op} {value}")
    expected = df.query(f"i {op} {value}")
    tm.assert_frame_equal(result, expected)


def test_select_integer_column_non_integer_value_in_list(temp_hdfstore):
    # GH#68032 only the whole-number members of the list can match
    df = pd.DataFrame({"i": [1, 2, 3]})
    temp_hdfstore.append("t", df, data_columns=True, index=False)

    result = temp_hdfstore.select("t", where="i == [1.5, 2]")
    tm.assert_frame_equal(result, df.loc[[1]])


def test_select_integer_column_non_integer_string_value(temp_hdfstore):
    # GH#68032 the value can also reach convert_value as a string literal
    df = pd.DataFrame({"i": [1, 2, 3]})
    temp_hdfstore.append("t", df, data_columns=True, index=False)

    result = temp_hdfstore.select("t", where="i > '1.5'")
    tm.assert_frame_equal(result, df.loc[[1, 2]])


@pytest.mark.parametrize("op", ["==", "!=", "<", ">"])
@pytest.mark.parametrize(
    "values",
    [
        [1, 2, 3],
        [1.5, 2.5, 3.5],
        ["a", "b", "c"],
        [True, False, True],
        pd.to_datetime(["2020-01-01", None, "2020-01-03"]),
        pd.to_timedelta([1, None, 3], unit="D"),
        pd.Categorical(["a", None, "c"]),
    ],
)
def test_select_none_value_raises(temp_hdfstore, values, op):
    # GH#64348 None equals no stored value, so the query must raise instead of
    #  comparing against a coerced stand-in
    df = pd.DataFrame({"a": values})
    temp_hdfstore.append("t", df, data_columns=True)

    with pytest.raises(TypeError, match=r"Cannot compare \[a\] to None"):
        temp_hdfstore.select("t", where=f"a {op} None")


@pytest.mark.parametrize("op", ["==", "!="])
def test_select_none_value_raises_on_filter_path(temp_hdfstore, op):
    # GH#64348 a column selection is filtered after the read rather than
    #  converted, so it needs the same guard
    df = pd.DataFrame({"a": [1, 2, 3], "b": [4.0, 5.0, 6.0]})
    temp_hdfstore.append("t", df, data_columns=True)

    with pytest.raises(TypeError, match=r"Cannot compare \[columns\] to None"):
        temp_hdfstore.select("t", where=f"columns {op} None")


def test_remove_none_value_raises(temp_hdfstore):
    # GH#68642 remove deleted rows instead of raising
    df = pd.DataFrame({"a": [True, False, True], "b": [1, 2, 3]})
    temp_hdfstore.append("t", df, data_columns=True)

    with pytest.raises(TypeError, match=r"Cannot compare \[a\] to None"):
        temp_hdfstore.remove("t", where="a == None")
    tm.assert_frame_equal(temp_hdfstore.select("t"), df)


def test_select_large_integer(temp_hdfstore):
    df = pd.DataFrame(
        zip(
            ["a", "b", "c", "d"],
            [-9223372036854775801, -9223372036854775802, -9223372036854775803, 123],
            strict=True,
        ),
        columns=["x", "y"],
    )
    temp_hdfstore.append("data", df, data_columns=True, index=False)
    result = (
        temp_hdfstore.select("data", where="y==-9223372036854775801").get("y").get(0)
    )
    expected = df["y"][0]

    assert expected == result


@pytest.mark.parametrize(
    "op, func",
    [("<", operator.lt), ("<=", operator.le), (">", operator.gt), (">=", operator.ge)],
)
@pytest.mark.parametrize(
    "values, rhs",
    [
        (pd.to_datetime(["2020-01-01", "2020-01-03", pd.NaT]), "2020-01-02"),
        (
            pd.to_datetime(["2020-01-01", "2020-01-03", pd.NaT]).as_unit("s"),
            "2020-01-02",
        ),
        (
            pd.to_datetime(["2020-01-01", "2020-01-03", pd.NaT]).tz_localize("UTC"),
            "2020-01-02 00:00:00+00:00",
        ),
        (pd.to_timedelta(["1s", "3s", pd.NaT]), "2s"),
    ],
)
def test_select_ordering_comparison_skips_nat(temp_hdfstore, values, rhs, op, func):
    # datetime64/timedelta64 columns are stored as int64 with NaT as iNaT, which
    # sorts below every real value, so "<"/"<=" used to match the NaT rows
    df = pd.DataFrame({"col": values, "pos": range(3)})
    temp_hdfstore.append("df", df, data_columns=True, index=False)

    result = temp_hdfstore.select("df", where=f"col {op} '{rhs}'")
    expected = df[func(df["col"], rhs)]
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("op", ["<", "<="])
def test_select_ordering_comparison_skips_nat_on_index(temp_hdfstore, op):
    idx = pd.DatetimeIndex(["2020-01-01", "2020-01-03", pd.NaT])
    df = pd.DataFrame({"pos": range(3)}, index=idx)
    temp_hdfstore.append("df", df, index=False)

    result = temp_hdfstore.select("df", where=f"index {op} '2020-01-02'")
    expected = df.iloc[:1]
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("unit", ["us", "ns", "ms", "s"])
def test_select_where_datetime_index_with_non_ns_resolution(temp_hdfstore, unit):
    # GH#64310
    idx = pd.date_range("2020-01-01", periods=10, freq="h", unit=unit)
    df = pd.DataFrame({"value": range(10)}, index=idx)

    temp_hdfstore.append("df", df)

    result = temp_hdfstore.select(
        "df", where="index >= '2020-01-02' & index <= '2020-01-03'"
    )
    expected = df[(df.index >= "2020-01-02") & (df.index <= "2020-01-03")]
    tm.assert_frame_equal(result, expected)


def _indexed_frame(pad):
    # the GH#50598 bug hits tables that span more than one chunk (row group) and
    # tables that fit in a single one, so both regimes are exercised. PyTables
    # picks chunkshape from the row width, so a wide "pad" column is what forces
    # several chunks at this row count; without it 200 rows fit in one. Padding
    # is cheap -- the same string object is reused for every row.
    num_rows = 200
    data = {"a": np.arange(num_rows) % 5, "b": np.arange(num_rows) % 7}
    if pad:
        data["pad"] = ["x" * 20000] * num_rows
    return pd.DataFrame(data)


@pytest.mark.parametrize("pad", [True, False], ids=["multi_chunk", "single_chunk"])
def test_select_nested_or_query_warns(temp_hdfstore, pad):
    # GH#50598 nested queries that OR together AND-ed conditions over indexed
    # columns can return incorrect results due to an upstream PyTables bug,
    # so warn the user.
    df = _indexed_frame(pad)
    temp_hdfstore.put(
        "df", df, format="table", data_columns=["a", "b"], track_times=False
    )
    # the padding is only worth carrying if it really does span several chunks
    table = temp_hdfstore.get_storer("df").table
    assert bool(table.chunkshape[0] < table.nrows) is pad

    # both the symmetric and asymmetric shapes can hit the bug, so both warn
    for where in [
        "(a >= 0 & b <= 3) | (a <= 4 & b >= 2)",  # (A & B) | (C & D)
        "(a >= 0 & b <= 3) | b >= 2",  # (A & B) | C
    ]:
        with tm.assert_produces_warning(UserWarning, match="GH#50598"):
            temp_hdfstore.select("df", where=where)

    # query shapes not affected by the bug must NOT warn
    for where in [
        "a <= 4 & b >= 2",  # single AND, no OR
        "b <= 3 | b >= 5",  # single-column OR
        "a <= 4 | b >= 2",  # OR of two single-column conditions
    ]:
        with tm.assert_produces_warning(None):
            temp_hdfstore.select("df", where=where)


def test_select_nested_or_query_wrong_rows_single_chunk(temp_hdfstore):
    # GH#50598 the bug is not gated on the table spanning more than one chunk:
    # a table small enough to fit in a single chunk silently drops matching
    # rows too, so it must warn as well.
    df = pd.DataFrame({"a": np.arange(10), "b": np.arange(10)})
    temp_hdfstore.put(
        "df", df, format="table", data_columns=["a", "b"], track_times=False
    )
    table = temp_hdfstore.get_storer("df").table
    assert table.chunkshape[0] >= table.nrows

    # one AND branch matching nothing is what makes the upstream bug bite; with
    # both branches matching rows the same table answers correctly
    where = "(a > 100 & b > 100) | (a < 5 & b < 5)"
    with tm.assert_produces_warning(UserWarning, match="GH#50598"):
        result = temp_hdfstore.select("df", where=where)

    # TODO(GH#50598): the correct answer is df.iloc[:5]; PyTables returns
    # nothing. This pins the premise of the warning, so it is deliberately
    # asserted rather than left implicit -- if a future PyTables starts
    # answering correctly, this is the test that should say so.
    assert len(result) == 0, (
        "PyTables now answers this query correctly -- GH#50598 looks fixed "
        "upstream, so this test and the warning it covers should be revisited"
    )


def test_select_nested_or_query_no_warn_without_index(temp_hdfstore):
    # GH#50598 the bug requires column indexes; writing with index=False is the
    # recommended workaround and must not trigger the warning
    df = _indexed_frame(pad=False)
    temp_hdfstore.put(
        "df",
        df,
        format="table",
        data_columns=["a", "b"],
        index=False,
        track_times=False,
    )
    with tm.assert_produces_warning(None):
        temp_hdfstore.select("df", where="(a >= 0 & b <= 3) | (a <= 4 & b >= 2)")


@pytest.mark.parametrize(
    "where, indexed, warns",
    [
        # flat: "c" is a bare OR operand, "a"/"b" are the AND-ed ones
        ("(a > 100 & b > 100) | c < 5", ["c"], False),
        ("(a > 100 & b > 100) | c < 5", ["a"], True),
        # the AND-ed operands sit one OR deeper on the left, and the right-hand
        # AND contributes "e" -- both must still be found through the nesting.
        # Indexing "b" and "c" together is the one combination here that really
        # does trip the upstream bug (it returns nothing), so this where is what
        # makes the no-warn rows below a claim about safety rather than about a
        # fixture that happens to be immune.
        ("((a > 100 & b > 100) | c < 5) | (e > 100 & b > 100)", ["b", "c"], True),
        ("((a > 100 & b > 100) | c < 5) | (e > 100 & b > 100)", ["c"], False),
        ("((a > 100 & b > 100) | c < 5) | (e > 100 & b > 100)", ["a"], True),
        ("((a > 100 & b > 100) | c < 5) | (e > 100 & b > 100)", ["e"], True),
        # "c" and "e" appear only as bare operands of the nested OR
        ("(a > 100 & b > 100) | (c < 5 | e > 100)", ["c"], False),
        ("(a > 100 & b > 100) | (c < 5 | e > 100)", ["e"], False),
        ("(a > 100 & b > 100) | (c < 5 | e > 100)", ["b"], True),
    ],
)
def test_select_nested_or_query_warns_only_for_and_operand_columns(
    temp_hdfstore, where, indexed, warns
):
    # GH#50598 the AND-ed operands can sit at any depth, so the walk has to find
    # them through nesting -- and must still ignore purely OR-ed columns
    num_rows = 12
    df = pd.DataFrame(
        {
            "a": np.arange(num_rows),
            "b": np.arange(num_rows),
            "c": np.arange(num_rows),
            "e": np.arange(num_rows),
        }
    )
    temp_hdfstore.put(
        "df",
        df,
        format="table",
        data_columns=["a", "b", "c", "e"],
        index=False,
        track_times=False,
    )
    temp_hdfstore.create_table_index("df", columns=indexed)

    if warns:
        with tm.assert_produces_warning(UserWarning, match="GH#50598"):
            temp_hdfstore.select("df", where=where)
    else:
        # staying silent is only correct if the query really is unaffected, so
        # the rows are checked too -- otherwise this would pass just as happily
        # on a detector that had stopped warning altogether
        with tm.assert_produces_warning(None):
            result = temp_hdfstore.select("df", where=where)
        tm.assert_frame_equal(result, df.iloc[:5])


def test_remove_nested_or_query_warns(temp_hdfstore):
    # GH#50598 the warning must also reach HDFStore.remove, which runs the same
    # index-accelerated query -- here it matches nothing and so silently fails
    # to delete the five rows the caller asked for, rather than deleting others
    df = pd.DataFrame({"a": np.arange(10), "b": np.arange(10)})
    temp_hdfstore.put(
        "df", df, format="table", data_columns=["a", "b"], track_times=False
    )
    with tm.assert_produces_warning(UserWarning, match="GH#50598"):
        removed = temp_hdfstore.remove(
            "df", where="(a > 100 & b > 100) | (a < 5 & b < 5)"
        )

    # TODO(GH#50598): five rows should have gone; see the note in
    # test_select_nested_or_query_wrong_rows_single_chunk
    assert removed == 0
    assert temp_hdfstore.get_storer("df").nrows == len(df)


@pytest.mark.parametrize(
    "start, stop",
    [(-20, None), (-5, None), (None, -20), (None, 50), (-20, 50), (50, None)],
)
def test_select_as_coordinates_out_of_range_window(temp_hdfstore, start, stop):
    # GH#68033 an out-of-range or negative start/stop was not resolved against
    # the length of the table, so the coordinates named rows that do not exist
    # -- negative ones silently wrapped around to the front of the table when
    # they were passed back in.
    df = pd.DataFrame({"A": np.arange(10)})
    temp_hdfstore.append("df", df, data_columns=True)

    coords = temp_hdfstore.select_as_coordinates("df", start=start, stop=stop)
    assert coords.tolist() == np.arange(len(df))[start:stop].tolist()


def test_select_as_coordinates_negative_start_round_trip(temp_hdfstore):
    # GH#68033 coordinates that name no row wrapped silently when they were fed
    # back to select, so the caller got rows the window never covered
    df = pd.DataFrame({"A": np.arange(10)})
    temp_hdfstore.append("df", df, data_columns=True)

    coords = temp_hdfstore.select_as_coordinates("df", start=-20)
    result = temp_hdfstore.select("df", where=np.asarray(coords))
    tm.assert_frame_equal(result, df)


def test_select_as_coordinates_negative_start_with_condition(temp_hdfstore):
    # GH#68033 the same window applies to a condition query
    df = pd.DataFrame({"A": np.arange(10)})
    temp_hdfstore.append("df", df, data_columns=True)

    coords = temp_hdfstore.select_as_coordinates("df", where="A>=5", start=-20)
    tm.assert_index_equal(coords, pd.Index([5, 6, 7, 8, 9]))


@pytest.mark.parametrize("start", [-20, -5])
def test_select_boolean_mask_negative_start(temp_hdfstore, start):
    # GH#68033 the mask is aligned to the rows in the [start, stop) window, so
    # a negative start has to be resolved before the window is built -- it used
    # to build an oversized window and raise IndexError on the mask.
    df = pd.DataFrame({"A": np.arange(10)})
    temp_hdfstore.append("df", df, data_columns=True)

    expected = temp_hdfstore.select("df", start=start)
    mask = np.zeros(len(expected), dtype=bool)
    mask[[0, -1]] = True

    result = temp_hdfstore.select("df", where=mask, start=start)
    tm.assert_frame_equal(result, expected.iloc[[0, -1]])


@pytest.mark.parametrize("iter_kwargs", [{"chunksize": 2}, {"iterator": True}])
def test_select_iterator_negative_start(temp_hdfstore, iter_kwargs):
    # GH#68033 a negative start was carried into the per-chunk row slicing, so
    # the iterator walked off the front of the table and yielded rows twice
    df = pd.DataFrame({"A": np.arange(10)})
    temp_hdfstore.append("df", df, data_columns=True)

    result = pd.concat(list(temp_hdfstore.select("df", start=-5, **iter_kwargs)))
    tm.assert_frame_equal(result, df.iloc[-5:])

    result = pd.concat(
        list(temp_hdfstore.select("df", where="A>=0", start=-5, **iter_kwargs))
    )
    tm.assert_frame_equal(result, df.iloc[-5:])


@pytest.mark.parametrize("iter_kwargs", [{"chunksize": 2}, {"iterator": True}])
@pytest.mark.parametrize(
    "where, start, stop, expected",
    [
        ("A>3", 10, 15, [10, 11, 12, 13, 14]),
        ("A>12", 10, 15, [13, 14]),
        ("A>3", 2, 6, [4, 5]),
        ("A>3", -5, None, [15, 16, 17, 18, 19]),
        ("A>3", None, 6, [4, 5]),
    ],
)
def test_select_iterator_where_with_start_stop(
    temp_hdfstore, iter_kwargs, where, start, stop, expected
):
    # GH#71278 start/stop are row numbers in the table, but the iterator applied
    # them as positions in the list of rows matching where
    df = pd.DataFrame({"A": np.arange(20)})
    temp_hdfstore.append("df", df, data_columns=True)

    kwargs = {"where": where, "start": start, "stop": stop}
    result = pd.concat(list(temp_hdfstore.select("df", **kwargs, **iter_kwargs)))
    tm.assert_frame_equal(result, temp_hdfstore.select("df", **kwargs))
    assert result["A"].tolist() == expected


def test_select_as_multiple_iterator_where_with_start_stop(temp_hdfstore):
    # GH#71278
    df1 = pd.DataFrame({"A": np.arange(20)})
    df2 = pd.DataFrame({"B": np.arange(20)})
    temp_hdfstore.append("df1", df1, data_columns=True)
    temp_hdfstore.append("df2", df2)

    kwargs = {"where": "A>3", "selector": "df1", "start": 10, "stop": 15}
    chunks = temp_hdfstore.select_as_multiple(["df1", "df2"], chunksize=2, **kwargs)
    result = pd.concat(list(chunks))
    expected = temp_hdfstore.select_as_multiple(["df1", "df2"], **kwargs)
    tm.assert_frame_equal(result, expected)
    assert result["A"].tolist() == [10, 11, 12, 13, 14]


@pytest.mark.parametrize(
    "read",
    [
        lambda store, where: store.select("df", where=where),
        lambda store, where: list(store.select("df", where=where, chunksize=5)),
        lambda store, where: store.select_as_coordinates("df", where=where),
    ],
    ids=["select", "iterator", "select_as_coordinates"],
)
def test_select_nested_or_query_warns_once(temp_hdfstore, read):
    # GH#50598 one read builds several Selection objects for the same "where",
    # so the warning has to come from the query rather than from every parse
    df = pd.DataFrame({"a": np.arange(10), "b": np.arange(10)})
    temp_hdfstore.put(
        "df", df, format="table", data_columns=["a", "b"], track_times=False
    )
    with tm.assert_produces_warning(UserWarning, match="GH#50598") as record:
        read(temp_hdfstore, "(a > 100 & b > 100) | (a < 5 & b < 5)")

    assert sum("GH#50598" in str(warning.message) for warning in record) == 1
