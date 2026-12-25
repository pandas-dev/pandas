import re

import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm


@pytest.fixture
def left():
    return pd.DataFrame({"key": ["a", "c", "e"], "lvalue": [1, 2.0, 3]})


@pytest.fixture
def right():
    return pd.DataFrame({"key": ["b", "c", "d", "f"], "rvalue": [1, 2, 3.0, 4]})


class TestMergeOrdered:
    def test_basic(self, left, right):
        result = pd.merge_ordered(left, right, on="key")
        expected = pd.DataFrame(
            {
                "key": ["a", "b", "c", "d", "e", "f"],
                "lvalue": [1, np.nan, 2, np.nan, 3, np.nan],
                "rvalue": [np.nan, 1, 2, 3, np.nan, 4],
            }
        )

        tm.assert_frame_equal(result, expected)

    def test_ffill(self, left, right):
        result = pd.merge_ordered(left, right, on="key", fill_method="ffill")
        expected = pd.DataFrame(
            {
                "key": ["a", "b", "c", "d", "e", "f"],
                "lvalue": [1.0, 1, 2, 2, 3, 3.0],
                "rvalue": [np.nan, 1, 2, 3, 3, 4],
            }
        )
        tm.assert_frame_equal(result, expected)

    def test_multigroup(self, left, right):
        left = pd.concat([left, left], ignore_index=True)

        left["group"] = ["a"] * 3 + ["b"] * 3

        result = pd.merge_ordered(
            left, right, on="key", left_by="group", fill_method="ffill"
        )
        expected = pd.DataFrame(
            {
                "key": ["a", "b", "c", "d", "e", "f"] * 2,
                "lvalue": [1.0, 1, 2, 2, 3, 3.0] * 2,
                "rvalue": [np.nan, 1, 2, 3, 3, 4] * 2,
            }
        )
        expected["group"] = ["a"] * 6 + ["b"] * 6

        tm.assert_frame_equal(result, expected.loc[:, result.columns])

        result2 = pd.merge_ordered(
            right, left, on="key", right_by="group", fill_method="ffill"
        )
        tm.assert_frame_equal(result, result2.loc[:, result.columns])

        result = pd.merge_ordered(left, right, on="key", left_by="group")
        assert result["group"].notna().all()

    @pytest.mark.parametrize("missing", [None, np.nan, pd.NA])
    @pytest.mark.parametrize("by_side", ["left", "right"])
    @pytest.mark.parametrize("how", ["left", "right", "outer", "inner"])
    def test_groupby_missing_key(self, missing, by_side, how):
        grouped = pd.DataFrame(
            {"group": ["a", missing], "key": [1, 2], "lvalue": [10, 20]}
        )
        other = pd.DataFrame({"key": [1, 2, 3], "rvalue": [100, 200, 300]})

        if by_side == "left":
            result = pd.merge_ordered(
                grouped, other, on="key", left_by="group", how=how
            )
            expanded = how in ("right", "outer")
            cols = ["group", "key", "lvalue", "rvalue"]
        else:
            result = pd.merge_ordered(
                other, grouped, on="key", right_by="group", how=how
            )
            expanded = how in ("left", "outer")
            cols = ["key", "rvalue", "group", "lvalue"]

        expected = pd.DataFrame(
            {
                "group": ["a"] * 3 + [np.nan] * 3 if expanded else ["a", np.nan],
                "key": [1, 2, 3] * 2 if expanded else [1, 2],
                "lvalue": (
                    [10, np.nan, np.nan, np.nan, 20, np.nan] if expanded else [10, 20]
                ),
                "rvalue": [100, 200, 300] * 2 if expanded else [100, 200],
            },
            columns=cols,
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("missing", [None, np.nan, pd.NA])
    @pytest.mark.parametrize("by_side", ["left", "right"])
    @pytest.mark.parametrize("how", ["left", "right", "outer", "inner"])
    def test_groupby_missing_key_on_both_sides(self, missing, by_side, how):
        left = pd.DataFrame(
            {"group": ["a", missing], "key": [1, 2], "lvalue": [10, 20]}
        )
        right = pd.DataFrame(
            {"group": ["a", missing], "key": [1, 2], "rvalue": [100, 200]}
        )

        grouped_missing = left["group"].iloc[1]
        if by_side == "left":
            result = pd.merge_ordered(left, right, on="key", left_by="group", how=how)
            cols = ["group_x", "key", "lvalue", "group_y", "rvalue", "group"]
        else:
            result = pd.merge_ordered(right, left, on="key", right_by="group", how=how)
            cols = ["group_x", "key", "rvalue", "group_y", "lvalue", "group"]

        expected = pd.DataFrame(
            {
                "group_x": ["a", grouped_missing],
                "key": [1, 2],
                "lvalue": [10, 20],
                "group_y": ["a", grouped_missing],
                "rvalue": [100, 200],
                "group": ["a", np.nan],
            },
            columns=cols,
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("missing", [None, np.nan, pd.NA])
    @pytest.mark.parametrize("by_side", ["left", "right"])
    def test_groupby_all_missing_keys(self, missing, by_side):
        grouped = pd.DataFrame({"group": [missing, missing], "key": [1, 2]})
        other = pd.DataFrame({"key": [1, 2], "value": [10, 20]})

        if by_side == "left":
            result = pd.merge_ordered(
                grouped, other, on="key", left_by="group", how="left"
            )
            cols = ["group", "key", "value"]
        else:
            result = pd.merge_ordered(
                other, grouped, on="key", right_by="group", how="right"
            )
            cols = ["key", "value", "group"]

        expected = pd.DataFrame(
            {
                "group": pd.Series([np.nan, np.nan], dtype=grouped["group"].dtype),
                "key": [1, 2],
                "value": [10, 20],
            },
            columns=cols,
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("by_side", ["left", "right"])
    def test_groupby_missing_key_unmatched_and_reordered(self, by_side):
        grouped = pd.DataFrame(
            {"group": ["a", None], "key": [1, 2], "lvalue": [10, 20]}
        )
        other = pd.DataFrame(
            {
                "group": ["b", "a", "a"],
                "key": [2, 2, 1],
                "rvalue": [200, 300, 100],
            }
        )

        if by_side == "left":
            result = pd.merge_ordered(
                grouped, other, on="key", left_by="group", how="outer"
            )
            expected = pd.DataFrame(
                {
                    "group_x": ["a", np.nan, np.nan],
                    "key": [1, 2, 2],
                    "lvalue": [10.0, np.nan, 20.0],
                    "group_y": ["a", "a", np.nan],
                    "rvalue": [100.0, 300.0, np.nan],
                    "group": ["a", "a", grouped["group"].iloc[1]],
                }
            )
        else:
            result = pd.merge_ordered(
                other, grouped, on="key", right_by="group", how="outer"
            )
            expected = pd.DataFrame(
                {
                    "group_x": ["a", "a", np.nan],
                    "key": [1, 2, 2],
                    "rvalue": [100.0, 300.0, np.nan],
                    "group_y": ["a", np.nan, np.nan],
                    "lvalue": [10.0, np.nan, 20.0],
                    "group": ["a", "a", grouped["group"].iloc[1]],
                }
            )
        tm.assert_frame_equal(result, expected)

    def test_groupby_missing_key_ffill(self):
        left = pd.DataFrame(
            {"group": ["a", "a", None, None], "key": [1, 3, 1, 3], "lv": [10, 30, 2, 4]}
        )
        right = pd.DataFrame({"key": [1, 2, 3], "rv": [100, 200, 300]})
        result = pd.merge_ordered(
            left, right, on="key", left_by="group", fill_method="ffill"
        )
        expected = pd.DataFrame(
            {
                "group": ["a", "a", "a", np.nan, np.nan, np.nan],
                "key": [1, 2, 3, 1, 2, 3],
                "lv": [10, 10, 30, 2, 2, 4],
                "rv": [100, 200, 300, 100, 200, 300],
            }
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "group_series",
        [
            pd.Series([1, pd.NA], dtype="Int64"),
            pd.Series(["a", pd.NA], dtype="string"),
            pd.Series(pd.to_datetime(["2020-01-01", None])),
        ],
    )
    def test_groupby_missing_key_extension_and_datetime_dtypes(self, group_series):
        left = pd.DataFrame({"group": group_series, "key": [1, 2], "lv": [10, 20]})
        right = pd.DataFrame(
            {
                "group": group_series.iloc[::-1].reset_index(drop=True),
                "key": [2, 1],
                "rv": [200, 100],
            }
        )
        result = pd.merge_ordered(left, right, on="key", left_by="group", how="outer")
        expected = pd.DataFrame(
            {
                "group_x": left["group"],
                "key": [1, 2],
                "lv": [10, 20],
                "group_y": left["group"],
                "rv": [100, 200],
                "group": left["group"],
            }
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("by_side", ["left", "right"])
    def test_groupby_missing_key_in_multiple_columns(self, by_side):
        grouped = pd.DataFrame(
            {
                "group": ["a", None, None],
                "subgroup": ["x", "x", None],
                "key": [1, 2, 3],
            }
        )
        other = pd.DataFrame(
            {
                "group": [None, "a", None],
                "subgroup": [None, "x", "x"],
                "key": [3, 1, 2],
                "value": [30, 10, 20],
            }
        )

        if by_side == "left":
            result = pd.merge_ordered(
                grouped, other, on="key", left_by=["group", "subgroup"], how="left"
            )
            cols = [
                "group_x",
                "subgroup_x",
                "key",
                "group_y",
                "subgroup_y",
                "value",
                "group",
                "subgroup",
            ]
        else:
            result = pd.merge_ordered(
                other, grouped, on="key", right_by=["group", "subgroup"], how="right"
            )
            cols = [
                "group_x",
                "subgroup_x",
                "key",
                "value",
                "group_y",
                "subgroup_y",
                "group",
                "subgroup",
            ]

        expected = pd.DataFrame(
            {
                "group_x": ["a", None, None],
                "subgroup_x": ["x", "x", None],
                "key": [1, 2, 3],
                "group_y": ["a", None, None],
                "subgroup_y": ["x", "x", None],
                "value": [10, 20, 30],
                "group": ["a", np.nan, np.nan],
                "subgroup": ["x", "x", np.nan],
            },
            columns=cols,
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "left_dtype, right_dtype", [("category", "object"), ("object", "category")]
    )
    def test_groupby_missing_key_with_categorical(self, left_dtype, right_dtype):
        left = pd.DataFrame(
            {
                "group": pd.Series(["a", None], dtype=left_dtype),
                "key": [1, 2],
                "lvalue": [10, 20],
            }
        )
        right = pd.DataFrame(
            {
                "group": pd.Series(["a", None], dtype=right_dtype),
                "key": [1, 2],
                "rvalue": [100, 200],
            }
        )

        result = pd.merge_ordered(left, right, on="key", left_by="group", how="inner")
        expected = pd.DataFrame(
            {
                "group_x": left["group"],
                "key": [1, 2],
                "lvalue": [10, 20],
                "group_y": right["group"],
                "rvalue": [100, 200],
                "group": pd.Series(["a", np.nan], dtype=left_dtype),
            }
        )
        tm.assert_frame_equal(result, expected)

    def test_groupby_missing_key_ordered_categorical_diff_categories(self):
        left = pd.DataFrame(
            {
                "group": pd.Series(
                    pd.Categorical(["a", None], categories=["a", "b"], ordered=True)
                ),
                "key": [1, 2],
                "lvalue": [10, 20],
            }
        )
        right = pd.DataFrame(
            {
                "group": pd.Series(
                    pd.Categorical(["c", None], categories=["c", "d"], ordered=True)
                ),
                "key": [1, 2],
                "rvalue": [100, 200],
            }
        )
        result = pd.merge_ordered(left, right, on="key", left_by="group", how="outer")
        expected = pd.DataFrame(
            {
                "group": left["group"],
                "key": [1, 2],
                "lvalue": [10, 20],
                "rvalue": [np.nan, 200.0],
            }
        )
        tm.assert_frame_equal(result, expected)

    def test_merge_type(self, left, right):
        class NotADataFrame(pd.DataFrame):
            @property
            def _constructor(self):
                return NotADataFrame

        nad = NotADataFrame(left)
        result = nad.merge(right, on="key")

        assert isinstance(result, NotADataFrame)

    @pytest.mark.parametrize(
        "df_seq, pattern",
        [
            ((), "No objects to concatenate"),
            ([], "No objects to concatenate"),
            ({}, "No objects to concatenate"),
            ([None], "objects.*None"),
            ([None, None], "objects.*None"),
        ],
    )
    def test_empty_sequence_concat(self, df_seq, pattern):
        # GH 9157
        with pytest.raises(ValueError, match=pattern):
            pd.concat(df_seq)

    @pytest.mark.parametrize(
        "arg", [[pd.DataFrame()], [None, pd.DataFrame()], [pd.DataFrame(), None]]
    )
    def test_empty_sequence_concat_ok(self, arg):
        warn = Pandas4Warning if any(x is None for x in arg) else None
        msg = "Passing None in the objects to concat is deprecated"
        with tm.assert_produces_warning(warn, match=msg):
            pd.concat(arg)

    def test_doc_example(self):
        left = pd.DataFrame(
            {
                "group": list("aaabbb"),
                "key": ["a", "c", "e", "a", "c", "e"],
                "lvalue": [1, 2, 3] * 2,
            }
        )

        right = pd.DataFrame({"key": ["b", "c", "d"], "rvalue": [1, 2, 3]})

        result = pd.merge_ordered(left, right, fill_method="ffill", left_by="group")

        expected = pd.DataFrame(
            {
                "group": list("aaaaabbbbb"),
                "key": ["a", "b", "c", "d", "e"] * 2,
                "lvalue": [1, 1, 2, 2, 3] * 2,
                "rvalue": [np.nan, 1, 2, 3, 3] * 2,
            }
        )

        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "left, right, on, left_by, right_by, expected",
        [
            (
                {"G": ["g", "g"], "H": ["h", "h"], "T": [1, 3]},
                {"T": [2], "E": [1]},
                ["T"],
                ["G", "H"],
                None,
                {
                    "G": ["g"] * 3,
                    "H": ["h"] * 3,
                    "T": [1, 2, 3],
                    "E": [np.nan, 1.0, np.nan],
                },
            ),
            (
                {"G": ["g", "g"], "H": ["h", "h"], "T": [1, 3]},
                {"T": [2], "E": [1]},
                "T",
                ["G", "H"],
                None,
                {
                    "G": ["g"] * 3,
                    "H": ["h"] * 3,
                    "T": [1, 2, 3],
                    "E": [np.nan, 1.0, np.nan],
                },
            ),
            (
                {"T": [2], "E": [1]},
                {"G": ["g", "g"], "H": ["h", "h"], "T": [1, 3]},
                ["T"],
                None,
                ["G", "H"],
                {
                    "T": [1, 2, 3],
                    "E": [np.nan, 1.0, np.nan],
                    "G": ["g"] * 3,
                    "H": ["h"] * 3,
                },
            ),
        ],
    )
    def test_list_type_by(self, left, right, on, left_by, right_by, expected):
        # GH 35269
        left = pd.DataFrame(left)
        right = pd.DataFrame(right)
        result = pd.merge_ordered(
            left=left,
            right=right,
            on=on,
            left_by=left_by,
            right_by=right_by,
        )
        expected = pd.DataFrame(expected)

        tm.assert_frame_equal(result, expected)

    def test_left_by_length_equals_to_right_shape0(self):
        # GH 38166
        left = pd.DataFrame([["g", "h", 1], ["g", "h", 3]], columns=list("GHE"))
        right = pd.DataFrame([[2, 1]], columns=list("ET"))
        result = pd.merge_ordered(left, right, on="E", left_by=["G", "H"])
        expected = pd.DataFrame(
            {"G": ["g"] * 3, "H": ["h"] * 3, "E": [1, 2, 3], "T": [np.nan, 1.0, np.nan]}
        )

        tm.assert_frame_equal(result, expected)

    def test_elements_not_in_by_but_in_df(self):
        # GH 38167
        left = pd.DataFrame([["g", "h", 1], ["g", "h", 3]], columns=list("GHE"))
        right = pd.DataFrame([[2, 1]], columns=list("ET"))
        msg = r"\{'h'\} not found in left columns"
        with pytest.raises(KeyError, match=msg):
            pd.merge_ordered(left, right, on="E", left_by=["G", "h"])

    @pytest.mark.parametrize("invalid_method", ["linear", "carrot"])
    def test_ffill_validate_fill_method(self, left, right, invalid_method):
        # GH 55884
        with pytest.raises(
            ValueError, match=re.escape("fill_method must be 'ffill' or None")
        ):
            pd.merge_ordered(left, right, on="key", fill_method=invalid_method)

    def test_ffill_left_merge(self):
        # GH 57010
        df1 = pd.DataFrame(
            {
                "key": ["a", "c", "e", "a", "c", "e"],
                "lvalue": [1, 2, 3, 1, 2, 3],
                "group": ["a", "a", "a", "b", "b", "b"],
            }
        )
        df2 = pd.DataFrame({"key": ["b", "c", "d"], "rvalue": [1, 2, 3]})
        result = pd.merge_ordered(
            df1, df2, fill_method="ffill", left_by="group", how="left"
        )
        expected = pd.DataFrame(
            {
                "key": ["a", "c", "e", "a", "c", "e"],
                "lvalue": [1, 2, 3, 1, 2, 3],
                "group": ["a", "a", "a", "b", "b", "b"],
                "rvalue": [np.nan, 2.0, 2.0, np.nan, 2.0, 2.0],
            }
        )
        tm.assert_frame_equal(result, expected)
