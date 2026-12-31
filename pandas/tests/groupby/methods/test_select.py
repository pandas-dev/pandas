import pytest

import pandas as pd
import pandas._testing as tm


@pytest.fixture
def df():
    return pd.DataFrame(
        {
            "key": ["b", "a", "b"],
            "x": [1, 2, 3],
            "y": [4.0, 5.0, 6.0],
            "z": [7, 8, 9],
        }
    )


@pytest.mark.parametrize(
    "args, columns",
    [
        (("x",), ["x"]),
        (("y", "x"), ["y", "x"]),
        ((["y", "x"],), ["y", "x"]),
        (("key", "x"), ["key", "x"]),
        (("x", "x"), ["x", "x"]),
        ((), []),
    ],
)
def test_select(df, as_index, args, columns):
    # GH#40322
    result = df.groupby("key", as_index=as_index).select(*args).max()
    expected = df.groupby("key", as_index=as_index)[columns].max()
    tm.assert_frame_equal(result, expected)


def test_select_multiindex_columns():
    # GH#40322
    df = pd.DataFrame(
        [[1, 2, 3], [4, 5, 6], [7, 8, 9]],
        columns=pd.MultiIndex.from_tuples([("one", "a"), ("one", "b"), ("two", "a")]),
    )
    result = df.groupby([0, 1, 0]).select("one", ("two", "a")).sum()
    expected = df.groupby([0, 1, 0]).sum()
    tm.assert_frame_equal(result, expected)


def test_select_after_selection(df):
    # GH#40322
    gb = df.groupby("key")
    expected = gb[["x"]].sum()

    result = gb[["x", "y"]].select("x").sum()
    tm.assert_frame_equal(result, expected)

    result = gb.select("x", "y").select("x").sum()
    tm.assert_frame_equal(result, expected)

    with pytest.raises(KeyError, match="not in index"):
        gb.select("x", "y").select("x", "z")


def test_select_expression_raises(df):
    # GH#40322
    gb = df.groupby("key")
    msg = "only supports column labels, got the expression"
    with pytest.raises(NotImplementedError, match=msg):
        gb.select(pd.col("x"))
    with pytest.raises(NotImplementedError, match=msg):
        gb.select(["x", pd.col("x") + 1])


def test_select_grouper_reorders_rows():
    # GH#40322 grouping by a Grouper with sort=True sorts the rows
    df = pd.DataFrame(
        {"date": pd.to_datetime(["2020-01-02", "2020-01-01"]), "x": [1, 2]}
    )
    result = df.groupby(pd.Grouper(key="date", freq="D")).select("x").sum()
    expected = pd.DataFrame(
        {"x": [2, 1]},
        index=pd.date_range("2020-01-01", periods=2, name="date", unit="us"),
    )
    tm.assert_frame_equal(result, expected)
