import operator
import re

import numpy as np
import pytest

import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm


class TestDataFrameLogicalOperators:
    # &, |, ^

    @pytest.mark.parametrize(
        "left, right, op, expected",
        [
            (
                [True, False, np.nan],
                [True, False, True],
                operator.and_,
                [True, False, False],
            ),
            (
                [True, False, True],
                [True, False, np.nan],
                operator.and_,
                [True, False, False],
            ),
            (
                [True, False, np.nan],
                [True, False, True],
                operator.or_,
                [True, False, True],
            ),
            (
                [True, False, True],
                [True, False, np.nan],
                operator.or_,
                [True, False, True],
            ),
            (
                [True, False, np.nan],
                [True, False, True],
                operator.xor,
                [False, False, True],
            ),
            (
                [True, False, True],
                [True, False, np.nan],
                operator.xor,
                [False, False, True],
            ),
        ],
    )
    def test_logical_operators_nans(self, left, right, op, expected, frame_or_series):
        # GH#13896
        result = op(frame_or_series(left), frame_or_series(right))
        expected = frame_or_series(expected)

        tm.assert_equal(result, expected)

    def test_logical_ops_empty_frame(self):
        # GH#5808
        # empty frames, non-mixed dtype
        df = pd.DataFrame(index=[1])

        result = df & df
        tm.assert_frame_equal(result, df)

        result = df | df
        tm.assert_frame_equal(result, df)

        df2 = pd.DataFrame(index=[1, 2])
        result = df & df2
        tm.assert_frame_equal(result, df2)

        dfa = pd.DataFrame(index=[1], columns=["A"])

        result = dfa & dfa
        expected = pd.DataFrame(False, index=[1], columns=["A"])
        tm.assert_frame_equal(result, expected)

    def test_logical_ops_bool_frame(self):
        # GH#5808
        df1a_bool = pd.DataFrame(True, index=[1], columns=["A"])

        result = df1a_bool & df1a_bool
        tm.assert_frame_equal(result, df1a_bool)

        result = df1a_bool | df1a_bool
        tm.assert_frame_equal(result, df1a_bool)

    def test_logical_ops_int_frame(self):
        # GH#5808
        df1a_int = pd.DataFrame(1, index=[1], columns=["A"])
        df1a_bool = pd.DataFrame(True, index=[1], columns=["A"])

        result = df1a_int | df1a_bool
        tm.assert_frame_equal(result, df1a_bool)

        # Check that this matches Series behavior
        res_ser = df1a_int["A"] | df1a_bool["A"]
        tm.assert_series_equal(res_ser, df1a_bool["A"])

    def test_logical_ops_invalid(self, using_infer_string):
        # GH#5808

        df1 = pd.DataFrame(1.0, index=[1], columns=["A"])
        df2 = pd.DataFrame(True, index=[1], columns=["A"])
        msg = re.escape("unsupported operand type(s) for |: 'float' and 'bool'")
        with pytest.raises(TypeError, match=msg):
            df1 | df2

        df1 = pd.DataFrame("foo", index=[1], columns=["A"])
        df2 = pd.DataFrame(True, index=[1], columns=["A"])
        if using_infer_string and df1["A"].dtype.storage == "pyarrow":
            msg = "operation 'or_' not supported for dtype 'str'"
        else:
            msg = re.escape("unsupported operand type(s) for |: 'str' and 'bool'")
        with pytest.raises(TypeError, match=msg):
            df1 | df2

    def test_logical_operators(self):
        def _check_bin_op(op):
            result = op(df1, df2)
            expected = pd.DataFrame(
                op(df1.values, df2.values), index=df1.index, columns=df1.columns
            )
            assert result.values.dtype == np.bool_
            tm.assert_frame_equal(result, expected)

        def _check_unary_op(op):
            result = op(df1)
            expected = pd.DataFrame(
                op(df1.values), index=df1.index, columns=df1.columns
            )
            assert result.values.dtype == np.bool_
            tm.assert_frame_equal(result, expected)

        df1 = {
            "a": {"a": True, "b": False, "c": False, "d": True, "e": True},
            "b": {"a": False, "b": True, "c": False, "d": False, "e": False},
            "c": {"a": False, "b": False, "c": True, "d": False, "e": False},
            "d": {"a": True, "b": False, "c": False, "d": True, "e": True},
            "e": {"a": True, "b": False, "c": False, "d": True, "e": True},
        }

        df2 = {
            "a": {"a": True, "b": False, "c": True, "d": False, "e": False},
            "b": {"a": False, "b": True, "c": False, "d": False, "e": False},
            "c": {"a": True, "b": False, "c": True, "d": False, "e": False},
            "d": {"a": False, "b": False, "c": False, "d": True, "e": False},
            "e": {"a": False, "b": False, "c": False, "d": False, "e": True},
        }

        df1 = pd.DataFrame(df1)
        df2 = pd.DataFrame(df2)

        _check_bin_op(operator.and_)
        _check_bin_op(operator.or_)
        _check_bin_op(operator.xor)

        _check_unary_op(operator.inv)  # TODO: belongs elsewhere

    def test_logical_with_nas(self):
        d = pd.DataFrame({"a": [np.nan, False], "b": [True, True]})

        # GH4947
        # bool comparisons should return bool
        result = d["a"] | d["b"]
        expected = pd.Series([True, True])
        tm.assert_series_equal(result, expected)

        # GH4604, automatic casting here
        result = d["a"].fillna(False) | d["b"]
        expected = pd.Series([True, True])
        tm.assert_series_equal(result, expected)
        result = d["a"].fillna(False) | d["b"]
        expected = pd.Series([True, True])
        tm.assert_series_equal(result, expected)

    def test_logical_ops_object_na_left_2d(self):
        # GH#51267
        df = pd.DataFrame({"a": [True, np.nan], "b": [None, False]}, dtype=object)
        result = df | np.array([[False, False], [True, False]])
        expected = pd.DataFrame({"a": [True, True], "b": [False, False]})
        tm.assert_frame_equal(result, expected)

    def test_logical_ops_categorical_columns(self):
        # GH#38367
        intervals = [pd.Interval(1, 2), pd.Interval(3, 4)]
        data = pd.DataFrame(
            [[1, np.nan], [2, np.nan]],
            columns=pd.CategoricalIndex(
                intervals, categories=[*intervals, pd.Interval(5, 6)]
            ),
        )
        mask = pd.DataFrame(
            [[False, False], [False, False]], columns=data.columns, dtype=bool
        )
        result = mask | pd.isnull(data)
        expected = pd.DataFrame(
            [[False, True], [False, True]],
            columns=pd.CategoricalIndex(
                intervals, categories=[*intervals, pd.Interval(5, 6)]
            ),
        )
        tm.assert_frame_equal(result, expected)

    def test_int_dtype_different_index_not_bool(self):
        # GH 52500
        df1 = pd.DataFrame([1, 2, 3], index=[10, 11, 23], columns=["a"])
        df2 = pd.DataFrame([10, 20, 30], index=[11, 10, 23], columns=["a"])
        result = np.bitwise_xor(df1, df2)
        expected = pd.DataFrame([21, 8, 29], index=[10, 11, 23], columns=["a"])
        tm.assert_frame_equal(result, expected)

        result = df1 ^ df2
        tm.assert_frame_equal(result, expected)

    def test_different_dtypes_different_index_raises(self):
        # GH 52538
        df1 = pd.DataFrame([1, 2], index=["a", "b"])
        df2 = pd.DataFrame([3, 4], index=["b", "c"])
        with pytest.raises(TypeError, match="unsupported operand type"):
            df1 & df2


@pytest.mark.parametrize("op", [operator.and_, operator.or_, operator.xor])
@pytest.mark.parametrize("dtype", ["datetime64[ns]", "timedelta64[ns]"])
def test_logical_op_datetimelike_raises(op, dtype):
    # GH#68452 the frame path goes through _dispatch_frame_op, not the Series one
    left = pd.DataFrame({"a": [True, False, True]})
    right = pd.DataFrame({"a": np.array(["NaT", 1, 2], dtype=dtype)})

    msg = f"operation 'r?{op.__name__}' not supported for dtype"
    with pytest.raises(TypeError, match=msg):
        op(left, right)
    with pytest.raises(TypeError, match=msg):
        op(right, left)


@pytest.mark.parametrize(
    "dtype", ["boolean", pytest.param("bool[pyarrow]", marks=td.skip_if_no("pyarrow"))]
)
def test_logical_or_kleene_disjoint_columns(dtype):
    # GH#71478
    left = pd.DataFrame({"a": [True, pd.NA]}, dtype=dtype)
    right = pd.DataFrame({"b": [pd.NA, True]}, dtype=dtype)
    result = left | right
    expected = pd.DataFrame({"a": [True, pd.NA], "b": [pd.NA, True]}, dtype=dtype)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "dtype", ["boolean", pytest.param("bool[pyarrow]", marks=td.skip_if_no("pyarrow"))]
)
@pytest.mark.parametrize(
    "op, expected_a, expected_c",
    [
        (operator.or_, [True, True], [True, pd.NA]),
        (operator.and_, [False, pd.NA], [pd.NA, False]),
        (operator.xor, [True, pd.NA], [pd.NA, pd.NA]),
    ],
)
def test_logical_ops_kleene_partial_overlap(op, expected_a, expected_c, dtype):
    # GH#71478
    left = pd.DataFrame({"a": [True, pd.NA]}, dtype=dtype)
    right = pd.DataFrame({"a": [False, True], "c": [True, False]}, dtype=dtype)
    result = op(left, right)
    expected = pd.DataFrame({"a": expected_a, "c": expected_c}, dtype=dtype)
    tm.assert_frame_equal(result, expected)


def test_logical_or_kleene_disjoint_rows_and_columns():
    # GH#71478
    left = pd.DataFrame({"a": [True, pd.NA]}, dtype="boolean")
    right = pd.DataFrame({"b": [pd.NA, True]}, index=[1, 2], dtype="boolean")
    result = left | right
    expected = pd.DataFrame(
        {"a": [True, pd.NA, pd.NA], "b": [pd.NA, pd.NA, True]},
        index=[0, 1, 2],
        dtype="boolean",
    )
    tm.assert_frame_equal(result, expected)


def test_logical_or_kleene_partial_overlap_duplicate_index():
    # GH#71478
    left = pd.DataFrame(
        {"a": [True, pd.NA], "b": [True, False]}, index=[0, 0], dtype="boolean"
    )
    right = pd.DataFrame({"a": [False, True]}, index=[0, 1], dtype="boolean")
    result = left | right
    expected = pd.DataFrame(
        {"a": [True, pd.NA, True], "b": [True, pd.NA, pd.NA]},
        index=[0, 0, 1],
        dtype="boolean",
    )
    tm.assert_frame_equal(result, expected)


def test_logical_or_kleene_partial_overlap_same_duplicate_index():
    # GH#71478 equal non-unique indexes are kept as they are, not joined
    left = pd.DataFrame(
        {"a": [True, pd.NA], "b": [True, False]}, index=[0, 0], dtype="boolean"
    )
    right = pd.DataFrame({"a": [False, True]}, index=[0, 0], dtype="boolean")
    result = left | right
    expected = pd.DataFrame(
        {"a": [True, True], "b": [True, pd.NA]}, index=[0, 0], dtype="boolean"
    )
    tm.assert_frame_equal(result, expected)


def test_logical_or_kleene_leaves_other_unmatched_columns():
    # GH#71478 only unmatched nullable boolean columns follow Kleene logic; an
    # unmatched numpy column is not changed by them and stays missing
    left = pd.DataFrame(
        {"x": [True, True], "a": pd.array([True, False], dtype="boolean")}
    )
    right = pd.DataFrame({"x": [True, False], "y": [True, False]})
    result = left | right
    tm.assert_series_equal(
        result["a"], pd.Series([True, pd.NA], dtype="boolean", name="a")
    )
    assert result["y"].isna().all()


@pytest.mark.parametrize(
    "values",
    [
        pd.Categorical([True, False]),
        pd.arrays.SparseArray([True, False]),
    ],
    ids=["categorical", "sparse"],
)
def test_logical_or_unmatched_non_kleene_bool_column(values):
    # GH#71478 boolean-like extension columns without Kleene logic do not go
    # through the Kleene path: no error, and the unmatched column stays missing
    left = pd.DataFrame({"x": [True, True], "a": values})
    right = pd.DataFrame({"x": [True, False]})
    result = left | right
    assert result["a"].isna().all()
