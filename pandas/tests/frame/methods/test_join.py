from datetime import datetime
import re
import zoneinfo

import numpy as np
import pytest

from pandas.errors import MergeError

import pandas as pd
import pandas._testing as tm
from pandas.core.reshape.concat import concat


@pytest.fixture
def left_no_dup():
    return pd.DataFrame(
        {"a": ["a", "b", "c", "d"], "b": ["cat", "dog", "weasel", "horse"]},
        index=range(4),
    )


@pytest.fixture
def right_no_dup():
    return pd.DataFrame(
        {
            "a": ["a", "b", "c", "d", "e"],
            "c": ["meow", "bark", "um... weasel noise?", "nay", "chirp"],
        },
        index=range(5),
    ).set_index("a")


@pytest.fixture
def left_w_dups(left_no_dup):
    return concat(
        [left_no_dup, pd.DataFrame({"a": ["a"], "b": ["cow"]}, index=[3])], sort=True
    )


@pytest.fixture
def right_w_dups(right_no_dup):
    return concat(
        [right_no_dup, pd.DataFrame({"a": ["e"], "c": ["moo"]}, index=[3])]
    ).set_index("a")


@pytest.mark.parametrize(
    "how, sort, expected",
    [
        ("inner", False, pd.DataFrame({"a": [20, 10], "b": [200, 100]}, index=[2, 1])),
        ("inner", True, pd.DataFrame({"a": [10, 20], "b": [100, 200]}, index=[1, 2])),
        (
            "left",
            False,
            pd.DataFrame({"a": [20, 10, 0], "b": [200, 100, np.nan]}, index=[2, 1, 0]),
        ),
        (
            "left",
            True,
            pd.DataFrame({"a": [0, 10, 20], "b": [np.nan, 100, 200]}, index=[0, 1, 2]),
        ),
        (
            "right",
            False,
            pd.DataFrame(
                {"a": [np.nan, 10, 20], "b": [300, 100, 200]}, index=[3, 1, 2]
            ),
        ),
        (
            "right",
            True,
            pd.DataFrame(
                {"a": [10, 20, np.nan], "b": [100, 200, 300]}, index=[1, 2, 3]
            ),
        ),
        (
            "outer",
            False,
            pd.DataFrame(
                {"a": [0, 10, 20, np.nan], "b": [np.nan, 100, 200, 300]},
                index=[0, 1, 2, 3],
            ),
        ),
        (
            "outer",
            True,
            pd.DataFrame(
                {"a": [0, 10, 20, np.nan], "b": [np.nan, 100, 200, 300]},
                index=[0, 1, 2, 3],
            ),
        ),
    ],
)
def test_join(how, sort, expected):
    left = pd.DataFrame({"a": [20, 10, 0]}, index=[2, 1, 0])
    right = pd.DataFrame({"b": [300, 100, 200]}, index=[3, 1, 2])
    result = left.join(right, how=how, sort=sort, validate="1:1")
    tm.assert_frame_equal(result, expected)


def test_suffix_on_list_join():
    first = pd.DataFrame({"key": [1, 2, 3, 4, 5]})
    second = pd.DataFrame({"key": [1, 8, 3, 2, 5], "v1": [1, 2, 3, 4, 5]})
    third = pd.DataFrame({"keys": [5, 2, 3, 4, 1], "v2": [1, 2, 3, 4, 5]})

    # check proper errors are raised
    msg = "Suffixes not supported when joining multiple DataFrames"
    with pytest.raises(ValueError, match=msg):
        first.join([second], suffixes=("y", ""))
    with pytest.raises(ValueError, match=msg):
        first.join([second, third], suffixes=("", "x"))
    with pytest.raises(ValueError, match=msg):
        first.join([second, third], suffixes=("y", "x"))
    with pytest.raises(ValueError, match="Indexes have overlapping values"):
        first.join([second, third])

    # no errors should be raised
    arr_joined = first.join([third])
    norm_joined = first.join(third)
    tm.assert_frame_equal(arr_joined, norm_joined)


def test_join_lsuffix_rsuffix_deprecated():
    # GH#46046, GH#22231
    df1 = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
    df2 = pd.DataFrame({"b": [5, 6], "c": [7, 8]})

    msg = "The 'lsuffix' and 'rsuffix' keywords in DataFrame.join are deprecated"
    with tm.assert_produces_warning(pd.errors.Pandas4Warning, match=msg):
        result = df1.join(df2, lsuffix="_left", rsuffix="_right")
    expected = df1.join(df2, suffixes=("_left", "_right"))
    tm.assert_frame_equal(result, expected)

    # only lsuffix
    with tm.assert_produces_warning(pd.errors.Pandas4Warning, match=msg):
        result = df1.join(df2, lsuffix="_left")
    expected = df1.join(df2, suffixes=("_left", ""))
    tm.assert_frame_equal(result, expected)

    # Cannot specify both
    with pytest.raises(ValueError, match="Cannot specify both"):
        df1.join(df2, lsuffix="_left", suffixes=("_left", "_right"))


@pytest.mark.parametrize(
    "columns, suffixes, expected_columns",
    [
        (["a", "b"], ("_x", "_x"), ["a_x", "b_x", "a_x", "b_x"]),
        (["a", "a_x"], ("", "_x"), ["a", "a_x", "a_x", "a_x_x"]),
    ],
)
def test_join_suffixes_cause_duplicate_columns_deprecated(
    columns, suffixes, expected_columns
):
    # GH#13659
    df1 = pd.DataFrame([[1, 2]], columns=columns)
    df2 = pd.DataFrame([[3, 4]], columns=columns)

    msg = "Passing 'suffixes' which cause duplicate columns"
    with tm.assert_produces_warning(pd.errors.Pandas4Warning, match=msg):
        result = df1.join(df2, suffixes=suffixes)
    expected = pd.DataFrame([[1, 2, 3, 4]], columns=expected_columns)
    tm.assert_frame_equal(result, expected)


def test_join_invalid_validate(left_no_dup, right_no_dup):
    # GH 46622
    # Check invalid arguments
    msg = (
        '"invalid" is not a valid argument. '
        "Valid arguments are:\n"
        '- "1:1"\n'
        '- "1:m"\n'
        '- "m:1"\n'
        '- "m:m"\n'
        '- "one_to_one"\n'
        '- "one_to_many"\n'
        '- "many_to_one"\n'
        '- "many_to_many"'
    )
    with pytest.raises(ValueError, match=msg):
        left_no_dup.merge(right_no_dup, on="a", validate="invalid")


@pytest.mark.parametrize("dtype", ["object", "string[pyarrow]"])
def test_join_on_single_col_dup_on_right(left_no_dup, right_w_dups, dtype):
    # GH 46622
    # Dups on right allowed by one_to_many constraint
    if dtype == "string[pyarrow]":
        pytest.importorskip("pyarrow")
    left_no_dup = left_no_dup.astype(dtype)
    right_w_dups.index = right_w_dups.index.astype(dtype)
    left_no_dup.join(
        right_w_dups,
        on="a",
        validate="one_to_many",
    )

    # Dups on right not allowed by one_to_one constraint
    msg = "Merge keys are not unique in right dataset; not a one-to-one merge"
    with pytest.raises(MergeError, match=msg):
        left_no_dup.join(
            right_w_dups,
            on="a",
            validate="one_to_one",
        )


def test_join_on_single_col_dup_on_left(left_w_dups, right_no_dup):
    # GH 46622
    # Dups on left allowed by many_to_one constraint
    left_w_dups.join(
        right_no_dup,
        on="a",
        validate="many_to_one",
    )

    # Dups on left not allowed by one_to_one constraint
    msg = "Merge keys are not unique in left dataset; not a one-to-one merge"
    with pytest.raises(MergeError, match=msg):
        left_w_dups.join(
            right_no_dup,
            on="a",
            validate="one_to_one",
        )


def test_join_on_single_col_dup_on_both(left_w_dups, right_w_dups):
    # GH 46622
    # Dups on both allowed by many_to_many constraint
    left_w_dups.join(right_w_dups, on="a", validate="many_to_many")

    # Dups on both not allowed by many_to_one constraint
    msg = "Merge keys are not unique in right dataset; not a many-to-one merge"
    with pytest.raises(MergeError, match=msg):
        left_w_dups.join(
            right_w_dups,
            on="a",
            validate="many_to_one",
        )

    # Dups on both not allowed by one_to_many constraint
    msg = "Merge keys are not unique in left dataset; not a one-to-many merge"
    with pytest.raises(MergeError, match=msg):
        left_w_dups.join(
            right_w_dups,
            on="a",
            validate="one_to_many",
        )


def test_join_on_multi_col_check_dup():
    # GH 46622
    # Two column join, dups in both, but jointly no dups
    left = pd.DataFrame(
        {
            "a": ["a", "a", "b", "b"],
            "b": [0, 1, 0, 1],
            "c": ["cat", "dog", "weasel", "horse"],
        },
        index=range(4),
    ).set_index(["a", "b"])

    right = pd.DataFrame(
        {
            "a": ["a", "a", "b"],
            "b": [0, 1, 0],
            "d": ["meow", "bark", "um... weasel noise?"],
        },
        index=range(3),
    ).set_index(["a", "b"])

    expected_multi = pd.DataFrame(
        {
            "a": ["a", "a", "b"],
            "b": [0, 1, 0],
            "c": ["cat", "dog", "weasel"],
            "d": ["meow", "bark", "um... weasel noise?"],
        },
        index=range(3),
    ).set_index(["a", "b"])

    # Jointly no dups allowed by one_to_one constraint
    result = left.join(right, how="inner", validate="1:1")
    tm.assert_frame_equal(result, expected_multi)


def test_join_index(float_frame):
    # left / right

    f = float_frame.loc[float_frame.index[:10], ["A", "B"]]
    f2 = float_frame.loc[float_frame.index[5:], ["C", "D"]].iloc[::-1]

    joined = f.join(f2)
    tm.assert_index_equal(f.index, joined.index)
    expected_columns = pd.Index(["A", "B", "C", "D"])
    tm.assert_index_equal(joined.columns, expected_columns)

    joined = f.join(f2, how="left")
    tm.assert_index_equal(joined.index, f.index)
    tm.assert_index_equal(joined.columns, expected_columns)

    joined = f.join(f2, how="right")
    tm.assert_index_equal(joined.index, f2.index)
    tm.assert_index_equal(joined.columns, expected_columns)

    # inner

    joined = f.join(f2, how="inner")
    tm.assert_index_equal(joined.index, f.index[5:10])
    tm.assert_index_equal(joined.columns, expected_columns)

    # outer

    joined = f.join(f2, how="outer")
    tm.assert_index_equal(joined.index, float_frame.index.sort_values())
    tm.assert_index_equal(joined.columns, expected_columns)

    # left anti
    joined = f.join(f2, how="left_anti")
    tm.assert_index_equal(joined.index, float_frame.index[:5])
    tm.assert_index_equal(joined.columns, expected_columns)

    # right anti
    joined = f.join(f2, how="right_anti")
    tm.assert_index_equal(joined.index, float_frame.index[10:][::-1])
    tm.assert_index_equal(joined.columns, expected_columns)

    join_msg = (
        "'foo' is not a valid Merge type: left, right, inner, outer, "
        "left_anti, right_anti, cross, asof"
    )
    with pytest.raises(ValueError, match=re.escape(join_msg)):
        f.join(f2, how="foo")

    # corner case - overlapping columns
    msg = "columns overlap but no suffix"
    for how in ("outer", "left", "inner"):
        with pytest.raises(ValueError, match=msg):
            float_frame.join(float_frame, how=how)


def test_join_index_more(float_frame):
    af = float_frame.loc[:, ["A", "B"]]
    bf = float_frame.loc[::2, ["C", "D"]]

    expected = af.copy()
    expected["C"] = float_frame["C"][::2]
    expected["D"] = float_frame["D"][::2]

    result = af.join(bf)
    tm.assert_frame_equal(result, expected)

    result = af.join(bf, how="right")
    tm.assert_frame_equal(result, expected[::2])

    result = bf.join(af, how="right")
    tm.assert_frame_equal(result, expected.loc[:, result.columns])


def test_join_index_series(float_frame):
    df = float_frame.copy()
    ser = df.pop(float_frame.columns[-1])
    joined = df.join(ser)

    tm.assert_frame_equal(joined, float_frame)

    ser.name = None
    with pytest.raises(ValueError, match="must have a name"):
        df.join(ser)


def test_join_overlap(float_frame):
    df1 = float_frame.loc[:, ["A", "B", "C"]]
    df2 = float_frame.loc[:, ["B", "C", "D"]]

    joined = df1.join(df2, suffixes=("_df1", "_df2"))
    df1_suf = df1.loc[:, ["B", "C"]].add_suffix("_df1")
    df2_suf = df2.loc[:, ["B", "C"]].add_suffix("_df2")

    no_overlap = float_frame.loc[:, ["A", "D"]]
    expected = df1_suf.join(df2_suf).join(no_overlap)

    # column order not necessarily sorted
    tm.assert_frame_equal(joined, expected.loc[:, joined.columns])


def test_join_period_index():
    frame_with_period_index = pd.DataFrame(
        data=np.arange(20).reshape(4, 5),
        columns=list("abcde"),
        index=pd.period_range(start="2000", freq="Y", periods=4),
    )
    other = frame_with_period_index.rename(columns=lambda key: f"{key}{key}")

    joined_values = np.concatenate([frame_with_period_index.values] * 2, axis=1)

    joined_cols = frame_with_period_index.columns.append(other.columns)

    joined = frame_with_period_index.join(other)
    expected = pd.DataFrame(
        data=joined_values, columns=joined_cols, index=frame_with_period_index.index
    )

    tm.assert_frame_equal(joined, expected)


def test_join_left_sequence_non_unique_index():
    # https://github.com/pandas-dev/pandas/issues/19607
    df1 = pd.DataFrame({"a": [0, 10, 20]}, index=[1, 2, 3])
    df2 = pd.DataFrame({"b": [100, 200, 300]}, index=[4, 3, 2])
    df3 = pd.DataFrame({"c": [400, 500, 600]}, index=[2, 2, 4])

    joined = df1.join([df2, df3], how="left")

    expected = pd.DataFrame(
        {
            "a": [0, 10, 10, 20],
            "b": [np.nan, 300, 300, 200],
            "c": [np.nan, 400, 500, np.nan],
        },
        index=[1, 2, 2, 3],
    )

    tm.assert_frame_equal(joined, expected)


def test_join_list_series(float_frame):
    # GH#46850
    # Join a DataFrame with a list containing both a Series and a DataFrame
    left = float_frame.A.to_frame()
    right = [float_frame.B, float_frame[["C", "D"]]]
    result = left.join(right)
    tm.assert_frame_equal(result, float_frame)


@pytest.mark.parametrize("as_list", [True, False])
@pytest.mark.parametrize("categorical_left", [True, False])
def test_join_interval_index_with_categorical_of_intervals(as_list, categorical_left):
    # GH#25019
    ii = pd.interval_range(0, 1, 2)
    df_ii = pd.DataFrame({"a": [1, 2]}, index=ii)
    df_cat = pd.DataFrame({"b": [3, 4]}, index=pd.CategoricalIndex(ii))
    left, right = (df_cat, df_ii) if categorical_left else (df_ii, df_cat)

    result = left.join([right] if as_list else right)
    expected = pd.DataFrame({"a": [1, 2], "b": [3, 4]}, index=left.index)
    tm.assert_frame_equal(result, expected[[*left.columns, *right.columns]])


@pytest.mark.parametrize("how", ["left", "right"])
@pytest.mark.parametrize("sort", [True, False])
def test_join_list_keeps_dtypes(how, sort):
    # GH#28269 keys absent from the result should not upcast the kept columns
    kept = pd.DataFrame({"a": [1, 2], "b": [True, False]}, index=[2, 0])
    middle = pd.Series([3, 4], index=[0, 5], name="c")
    other = pd.DataFrame({"d": [5, 6, 7]}, index=[0, 1, 2])
    expected = pd.DataFrame(
        {"a": [1, 2], "b": [True, False], "c": [np.nan, 3.0], "d": [7, 5]},
        index=[2, 0],
    )
    if how == "left":
        result = kept.join([middle, other], how=how, sort=sort)
    else:
        result = other.join([middle, kept], how=how, sort=sort)
        expected = expected[["d", "c", "a", "b"]]
    if sort:
        expected = expected.sort_index()
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "left_index, right_index",
    [
        (["2020-01-01", "2020-01-02"], pd.date_range("2020-01-01", periods=3)),
        ([1, 0], [True, False]),
    ],
)
def test_join_list_label_matching(left_index, right_index):
    # GH#28269 labels match as in a single join
    left = pd.DataFrame({"a": [0, 1]}, index=left_index)
    right = pd.DataFrame({"b": range(10, 10 + len(right_index))}, index=right_index)
    result = left.join([right])
    expected = left.join(right)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("how", ["left", "right"])
def test_join_list_tz_mismatch_raises(how):
    # GH#28269 still raises, as in a single join
    left = pd.DataFrame({"a": [1, 2]}, index=pd.date_range("2020", periods=2))
    right = pd.DataFrame(
        {"b": [1, 2]}, index=pd.date_range("2020", periods=2, tz="UTC")
    )
    msg = "Cannot join tz-naive with tz-aware DatetimeIndex"
    with pytest.raises(TypeError, match=msg):
        left.join([right], how=how)


@pytest.mark.parametrize("how", ["left", "right"])
def test_join_list_shared_index_raises(how):
    # GH#28269 others sharing one index object still raise, as with concat
    dti = pd.date_range("2020", periods=3)
    left = pd.DataFrame(
        {"a": [1, 2]}, index=pd.MultiIndex.from_tuples([(0, 1), (2, 3)])
    )
    others = [
        pd.DataFrame({"b": [1, 2, 3]}, index=dti),
        pd.Series(4, index=dti, name="c"),
    ]
    msg = "Can only union MultiIndex with MultiIndex or Index of tuples"
    with pytest.raises(NotImplementedError, match=msg):
        left.join(others, how=how)


class TestDataFrameJoin:
    def test_join(self, multiindex_dataframe_random_data):
        frame = multiindex_dataframe_random_data

        a = frame.loc[frame.index[:5], ["A"]]
        b = frame.loc[frame.index[2:], ["B", "C"]]

        joined = a.join(b, how="outer").reindex(frame.index)
        expected = frame.copy().values.copy()
        expected[np.isnan(joined.values)] = np.nan
        expected = pd.DataFrame(expected, index=frame.index, columns=frame.columns)

        assert not np.isnan(joined.values).all()

        tm.assert_frame_equal(joined, expected)

    def test_join_segfault(self):
        # GH#1532
        df1 = pd.DataFrame({"a": [1, 1], "b": [1, 2], "x": [1, 2]})
        df2 = pd.DataFrame({"a": [2, 2], "b": [1, 2], "y": [1, 2]})
        df1 = df1.set_index(["a", "b"])
        df2 = df2.set_index(["a", "b"])
        # it works!
        for how in ["left", "right", "outer"]:
            df1.join(df2, how=how)

    def test_join_str_datetime(self):
        str_dates = ["20120209", "20120222"]
        dt_dates = [datetime(2012, 2, 9), datetime(2012, 2, 22)]

        A = pd.DataFrame(str_dates, index=range(2), columns=["aa"])
        C = pd.DataFrame([[1, 2], [3, 4]], index=str_dates, columns=dt_dates)

        tst = A.join(C, on="aa")

        assert len(tst.columns) == 3

    def test_join_multiindex_leftright(self):
        # GH 10741
        df1 = pd.DataFrame(
            [
                ["a", "x", 0.471780],
                ["a", "y", 0.774908],
                ["a", "z", 0.563634],
                ["b", "x", -0.353756],
                ["b", "y", 0.368062],
                ["b", "z", -1.721840],
                ["c", "x", 1],
                ["c", "y", 2],
                ["c", "z", 3],
            ],
            columns=["first", "second", "value1"],
        ).set_index(["first", "second"])

        df2 = pd.DataFrame(
            [["a", 10], ["b", 20]], columns=["first", "value2"]
        ).set_index(["first"])

        exp = pd.DataFrame(
            [
                [0.471780, 10],
                [0.774908, 10],
                [0.563634, 10],
                [-0.353756, 20],
                [0.368062, 20],
                [-1.721840, 20],
                [1.000000, np.nan],
                [2.000000, np.nan],
                [3.000000, np.nan],
            ],
            index=df1.index,
            columns=["value1", "value2"],
        )

        # these must be the same results (but columns are flipped)
        tm.assert_frame_equal(df1.join(df2, how="left"), exp)
        tm.assert_frame_equal(df2.join(df1, how="right"), exp[["value2", "value1"]])

        exp_idx = pd.MultiIndex.from_product(
            [["a", "b"], ["x", "y", "z"]], names=["first", "second"]
        )
        exp = pd.DataFrame(
            [
                [0.471780, 10],
                [0.774908, 10],
                [0.563634, 10],
                [-0.353756, 20],
                [0.368062, 20],
                [-1.721840, 20],
            ],
            index=exp_idx,
            columns=["value1", "value2"],
        )

        tm.assert_frame_equal(df1.join(df2, how="right"), exp)
        tm.assert_frame_equal(df2.join(df1, how="left"), exp[["value2", "value1"]])

    @pytest.mark.parametrize("how", ["left", "right", "inner", "outer"])
    @pytest.mark.parametrize("names", [["key", "num"], ["num", "key"]])
    def test_join_multiindex_unmatched_flat_key(self, how, names):
        # GH#20042, GH#34292 rows of the flat frame were dropped for every how
        multi = pd.DataFrame(
            {"key": ["a", "b", "b"], "num": [1, 2, 3], "x": [10, 20, 30]}
        ).set_index(names)
        flat = pd.DataFrame(
            {"y": [4, 5, 6]}, index=pd.Index(["d", "b", "c"], name="key")
        )
        both = [("b", 2, 20, 5), ("b", 3, 30, 5)]
        only_multi = [("a", 1, 10, np.nan)]
        only_flat = [("d", np.nan, np.nan, 4), ("c", np.nan, np.nan, 6)]
        rows = {
            "left": only_multi + both,
            "right": both + only_flat,
            "inner": both,
            "outer": only_multi + both + only_flat[::-1],
        }[how]
        expected = pd.DataFrame(rows, columns=["key", "num", "x", "y"])
        expected = expected.set_index(names)

        result = multi.join(flat, how=how)
        tm.assert_frame_equal(result, expected, check_index_type=False)
        # the level keeps its dtype even though it has missing values
        assert result.index.levels[names.index("num")].dtype == np.int64

        flipped = {"left": "right", "right": "left"}.get(how, how)
        result = flat.join(multi, how=flipped)
        tm.assert_frame_equal(result, expected[["y", "x"]], check_index_type=False)

    def test_merge_multiindex_antijoin_unmatched_flat_key(self):
        # GH#20042
        multi = pd.DataFrame(
            {"x": [1]}, index=pd.MultiIndex.from_tuples([("a", 1)], names=["key", "n"])
        )
        flat = pd.DataFrame({"y": [2, 3]}, index=pd.Index(["a", "b"], name="key"))
        result = flat.merge(multi, left_index=True, right_index=True, how="left_anti")
        expected = pd.DataFrame(
            {"y": [3], "x": [np.nan]},
            index=pd.MultiIndex.from_arrays([["b"], [np.nan]], names=["key", "n"]),
        )
        tm.assert_frame_equal(result, expected, check_index_type=False)

    def test_join_multiindex_missing_in_joined_level_raises(self):
        # GH#60908 raise rather than attach values to the wrong key
        multi = pd.DataFrame(
            {"x": [10, 20, 30]},
            index=pd.MultiIndex.from_arrays(
                [[1, 2, 3], ["a", None, "b"]], names=["n", "key"]
            ),
        )
        flat = pd.DataFrame({"y": [1, 2]}, index=pd.Index(["b", "c"], name="key"))
        with pytest.raises(ValueError, match="missing values in the joined level"):
            multi.join(flat, how="outer")

    @pytest.mark.parametrize("how, sort", [("outer", False), ("right", True)])
    def test_join_multiindex_unmatched_flat_key_sorted(self, how, sort):
        # GH#20042 unmatched keys are sorted in, so the result can be sliced
        multi = pd.DataFrame(
            {"x": [10, 20]},
            index=pd.MultiIndex.from_tuples([("b", 1), ("d", 2)], names=["key", "n"]),
        )
        flat = pd.DataFrame(
            {"y": [4, 5, 6, 7]}, index=pd.Index(["e", "d", "b", "a"], name="key")
        )
        result = multi.join(flat, how=how, sort=sort)
        expected = pd.DataFrame(
            {"x": [np.nan, 10, 20, np.nan], "y": [7, 6, 5, 4]},
            index=pd.MultiIndex.from_arrays(
                [["a", "b", "d", "e"], [np.nan, 1, 2, np.nan]], names=["key", "n"]
            ),
        )
        tm.assert_frame_equal(result, expected, check_index_type=False)
        tm.assert_frame_equal(
            result.loc["b":"d"], expected.iloc[1:3], check_index_type=False
        )

    def test_join_multiindex_unmatched_overlapping_intervals(self):
        # GH#20042
        intervals = pd.IntervalIndex.from_tuples([(0, 2), (1, 3), (5, 6)], name="key")
        multi = pd.DataFrame(
            {"x": [1, 2]},
            index=pd.MultiIndex.from_arrays([intervals[:2], [1, 2]]),
        ).rename_axis(["key", "n"])
        flat = pd.DataFrame({"y": [1, 2, 3]}, index=intervals)
        result = flat.join(multi, how="left")
        expected = pd.DataFrame(
            {"y": [1, 2, 3], "x": [1, 2, np.nan]},
            index=pd.MultiIndex.from_arrays(
                [intervals, [1, 2, np.nan]], names=["key", "n"]
            ),
        )
        tm.assert_frame_equal(result, expected, check_index_type=False)

    def test_join_multiindex_no_matching_flat_key(self):
        # GH#34292
        multi = pd.DataFrame(
            {"x": [1]}, index=pd.MultiIndex.from_tuples([("a", 1)], names=["key", "n"])
        )
        flat = pd.DataFrame({"y": [2, 3]}, index=pd.Index(["b", None], name="key"))
        expected = pd.DataFrame(
            {"y": [2, 3], "x": [np.nan, np.nan]},
            index=pd.MultiIndex.from_arrays(
                [["b", None], [np.nan, np.nan]], names=["key", "n"]
            ),
        )
        for right in [multi, multi.iloc[:0]]:
            result = flat.join(right, how="left")
            tm.assert_frame_equal(
                result, expected, check_index_type=False, check_dtype=False
            )

    def test_join_multiindex_dates(self):
        # GH 33692
        date = pd.Timestamp(2000, 1, 1).date()

        df1_index = pd.MultiIndex.from_tuples([(0, date)], names=["index_0", "date"])
        df1 = pd.DataFrame({"col1": [0]}, index=df1_index)
        df2_index = pd.MultiIndex.from_tuples([(0, date)], names=["index_0", "date"])
        df2 = pd.DataFrame({"col2": [0]}, index=df2_index)
        df3_index = pd.MultiIndex.from_tuples([(0, date)], names=["index_0", "date"])
        df3 = pd.DataFrame({"col3": [0]}, index=df3_index)

        result = df1.join([df2, df3])

        expected_index = pd.MultiIndex.from_tuples(
            [(0, date)], names=["index_0", "date"]
        )
        expected = pd.DataFrame(
            {"col1": [0], "col2": [0], "col3": [0]}, index=expected_index
        )

        tm.assert_equal(result, expected)

    def test_merge_join_different_levels_raises(self):
        # GH#9455
        # GH 40993: For raising, enforced in 2.0

        # first dataframe
        df1 = pd.DataFrame(columns=["a", "b"], data=[[1, 11], [0, 22]])

        # second dataframe
        columns = pd.MultiIndex.from_tuples([("a", ""), ("c", "c1")])
        df2 = pd.DataFrame(columns=columns, data=[[1, 33], [0, 44]])

        # merge
        with pytest.raises(
            MergeError, match="Not allowed to merge between different levels"
        ):
            pd.merge(df1, df2, on="a")

        # join, see discussion in GH#12219
        with pytest.raises(
            MergeError, match="Not allowed to merge between different levels"
        ):
            df1.join(df2, on="a")

    def test_frame_join_tzaware(self):
        tz = zoneinfo.ZoneInfo("America/Chicago")
        test1 = pd.DataFrame(
            np.zeros((6, 3)),
            index=pd.date_range("2012-11-15 00:00:00", periods=6, freq="100ms", tz=tz),
        )
        test2 = pd.DataFrame(
            np.zeros((3, 3)),
            index=pd.date_range("2012-11-15 00:00:00", periods=3, freq="250ms", tz=tz),
            columns=range(3, 6),
        )

        result = test1.join(test2, how="outer")
        expected = test1.index.union(test2.index)

        tm.assert_index_equal(result.index, expected)
        assert result.index.tz.key == "America/Chicago"

    def test_frame_join_categorical_index(self):
        # GH 61675
        cat_data = pd.Categorical(
            [3, 4],
            categories=pd.Series([2, 3, 4, 5], dtype="Int64"),
            ordered=True,
        )
        values1 = "a b".split()
        values2 = "foo bar".split()
        df1 = pd.DataFrame({"hr": cat_data, "values1": values1}).set_index("hr")
        df2 = pd.DataFrame({"hr": cat_data, "values2": values2}).set_index("hr")
        df1.columns = pd.CategoricalIndex([4], dtype=cat_data.dtype, name="other_hr")
        df2.columns = pd.CategoricalIndex([3], dtype=cat_data.dtype, name="other_hr")

        df_joined = df1.join(df2)
        expected = pd.DataFrame(
            {"hr": cat_data, "values1": values1, "values2": values2}
        ).set_index("hr")
        expected.columns = pd.CategoricalIndex(
            [4, 3], dtype=cat_data.dtype, name="other_hr"
        )

        tm.assert_frame_equal(df_joined, expected)
