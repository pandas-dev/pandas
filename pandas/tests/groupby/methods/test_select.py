import pytest

import pandas as pd
import pandas._testing as tm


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
def test_select(as_index, args, columns):
    # GH#40322
    df = pd.DataFrame({"key": ["b", "a", "b"], "x": [1, 2, 3], "y": [4, 5, 6]})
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


def test_select_after_selection():
    # GH#40322
    df = pd.DataFrame(
        {"key": ["b", "a", "b"], "x": [1, 2, 3], "y": [4, 5, 6], "z": [7, 8, 9]}
    )
    gb = df.groupby("key")
    expected = gb[["x"]].sum()

    result = gb[["x", "y"]].select("x").sum()
    tm.assert_frame_equal(result, expected)

    result = gb.select("x", "y").select("x").sum()
    tm.assert_frame_equal(result, expected)

    with pytest.raises(KeyError, match="not in index"):
        gb.select("x", "y").select("x", "z")


def test_select_expression_raises():
    # GH#40322
    gb = pd.DataFrame({"key": ["a"], "x": [1]}).groupby("key")
    msg = "only supports column labels, got the expression"
    with pytest.raises(NotImplementedError, match=msg):
        gb.select(pd.col("x"))
    with pytest.raises(NotImplementedError, match=msg):
        gb.select(["x", pd.col("x") + 1])
