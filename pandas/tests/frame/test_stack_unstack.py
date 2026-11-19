from datetime import datetime
import itertools

import numpy as np
import pytest

from pandas._libs import lib
from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm
from pandas.core.reshape import reshape as reshape_lib


@pytest.fixture(params=[True, False])
def future_stack(request):
    return request.param


@pytest.fixture
def mock_unstacker(monkeypatch):
    """Stop _Unstacker as soon as __init__ has emitted the size warning."""

    class MockUnstacker(reshape_lib._Unstacker):
        def __init__(self, *args, **kwargs) -> None:
            super().__init__(*args, **kwargs)
            raise Exception("Don't compute final result.")

        def _make_selectors(self) -> None:
            pass

    monkeypatch.setattr(reshape_lib, "_Unstacker", MockUnstacker)


class TestDataFrameReshape:
    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_unstack(self, float_frame, future_stack):
        df = float_frame.copy()
        df[:] = np.arange(np.prod(df.shape)).reshape(df.shape)

        stacked = df.stack(future_stack=future_stack)
        stacked_df = pd.DataFrame({"foo": stacked, "bar": stacked})

        unstacked = stacked.unstack()
        unstacked_df = stacked_df.unstack()

        tm.assert_frame_equal(unstacked, df)
        tm.assert_frame_equal(unstacked_df["bar"], df)

        unstacked_cols = stacked.unstack(0)
        unstacked_cols_df = stacked_df.unstack(0)
        tm.assert_frame_equal(unstacked_cols.T, df)
        tm.assert_frame_equal(unstacked_cols_df["bar"].T, df)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_mixed_level(self, future_stack):
        # GH 18310
        levels = [range(3), [3, "a", "b"], [1, 2]]

        # flat columns:
        df = pd.DataFrame(1, index=levels[0], columns=levels[1])
        result = df.stack(future_stack=future_stack)
        expected = pd.Series(1, index=pd.MultiIndex.from_product(levels[:2]))
        tm.assert_series_equal(result, expected)

        # MultiIndex columns:
        df = pd.DataFrame(
            1, index=levels[0], columns=pd.MultiIndex.from_product(levels[1:])
        )
        result = df.stack(1, future_stack=future_stack)
        expected = pd.DataFrame(
            1,
            index=pd.MultiIndex.from_product([levels[0], levels[2]]),
            columns=levels[1],
        )
        tm.assert_frame_equal(result, expected)

        # as above, but used labels in level are actually of homogeneous type
        result = df[["a", "b"]].stack(1, future_stack=future_stack)
        expected = expected[["a", "b"]]
        tm.assert_frame_equal(result, expected)

    def test_unstack_not_consolidated(self):
        # Gh#34708
        df = pd.DataFrame({"x": [1, 2, np.nan], "y": [3.0, 4, np.nan]})
        df2 = df[["x"]]
        df2["y"] = df["y"]
        assert len(df2._mgr.blocks) == 2

        res = df2.unstack()
        expected = df.unstack()
        tm.assert_series_equal(res, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_unstack_fill(self, future_stack):
        # GH #9746: fill_value keyword argument for Series
        # and DataFrame unstack

        # From a series
        data = pd.Series([1, 2, 4, 5], dtype=np.int16)
        data.index = pd.MultiIndex.from_tuples(
            [("x", "a"), ("x", "b"), ("y", "b"), ("z", "a")]
        )

        result = data.unstack(fill_value=-1)
        expected = pd.DataFrame(
            {"a": [1, -1, 5], "b": [2, 4, -1]}, index=["x", "y", "z"], dtype=np.int16
        )
        tm.assert_frame_equal(result, expected)

        msg = (
            "Using a fill_value that cannot be held in the existing dtype is deprecated"
        )
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            # From a series with incorrect data type for fill_value
            result = data.unstack(fill_value=0.5)
        expected = pd.DataFrame(
            {"a": [1, 0.5, 5], "b": [2, 4, 0.5]}, index=["x", "y", "z"], dtype=float
        )
        tm.assert_frame_equal(result, expected)

        # GH #13971: fill_value when unstacking multiple levels:
        df = pd.DataFrame(
            {"x": ["a", "a", "b"], "y": ["j", "k", "j"], "z": [0, 1, 2], "w": [0, 1, 2]}
        ).set_index(["x", "y", "z"])
        unstacked = df.unstack(["x", "y"], fill_value=0)
        key = ("w", "b", "j")
        expected = unstacked[key]
        result = pd.Series([0, 0, 2], index=unstacked.index, name=key)
        tm.assert_series_equal(result, expected)

        stacked = unstacked.stack(["x", "y"], future_stack=future_stack)
        stacked.index = stacked.index.reorder_levels(df.index.names)
        # Workaround for GH #17886 (unnecessarily casts to float):
        stacked = stacked.astype(np.int64)
        result = stacked.loc[df.index]
        tm.assert_frame_equal(result, df)

        # From a series
        s = df["w"]
        result = s.unstack(["x", "y"], fill_value=0)
        expected = unstacked["w"]
        tm.assert_frame_equal(result, expected)

    def test_unstack_fill_frame(self):
        # From a dataframe
        rows = [[1, 2], [3, 4], [5, 6], [7, 8]]
        df = pd.DataFrame(rows, columns=list("AB"), dtype=np.int32)
        df.index = pd.MultiIndex.from_tuples(
            [("x", "a"), ("x", "b"), ("y", "b"), ("z", "a")]
        )

        result = df.unstack(fill_value=-1)

        rows = [[1, 3, 2, 4], [-1, 5, -1, 6], [7, -1, 8, -1]]
        expected = pd.DataFrame(rows, index=list("xyz"), dtype=np.int32)
        expected.columns = pd.MultiIndex.from_tuples(
            [("A", "a"), ("A", "b"), ("B", "a"), ("B", "b")]
        )
        tm.assert_frame_equal(result, expected)

        # From a mixed type dataframe
        df["A"] = df["A"].astype(np.int16)
        df["B"] = df["B"].astype(np.float64)

        result = df.unstack(fill_value=-1)
        expected["A"] = expected["A"].astype(np.int16)
        expected["B"] = expected["B"].astype(np.float64)
        tm.assert_frame_equal(result, expected)

        msg = (
            "Using a fill_value that cannot be held in the existing dtype is deprecated"
        )
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            # From a dataframe with incorrect data type for fill_value
            result = df.unstack(fill_value=0.5)

        rows = [[1, 3, 2, 4], [0.5, 5, 0.5, 6], [7, 0.5, 8, 0.5]]
        expected = pd.DataFrame(rows, index=list("xyz"), dtype=float)
        expected.columns = pd.MultiIndex.from_tuples(
            [("A", "a"), ("A", "b"), ("B", "a"), ("B", "b")]
        )
        tm.assert_frame_equal(result, expected)

    def test_unstack_fill_frame_datetime(self):
        # Test unstacking with date times
        dv = pd.date_range("2012-01-01", periods=4).values
        data = pd.Series(dv)
        data.index = pd.MultiIndex.from_tuples(
            [("x", "a"), ("x", "b"), ("y", "b"), ("z", "a")]
        )

        result = data.unstack()
        expected = pd.DataFrame(
            {"a": [dv[0], pd.NaT, dv[3]], "b": [dv[1], dv[2], pd.NaT]},
            index=["x", "y", "z"],
        )
        tm.assert_frame_equal(result, expected)

        result = data.unstack(fill_value=dv[0])
        expected = pd.DataFrame(
            {"a": [dv[0], dv[0], dv[3]], "b": [dv[1], dv[2], dv[0]]},
            index=["x", "y", "z"],
        )
        tm.assert_frame_equal(result, expected)

    def test_unstack_fill_frame_timedelta(self):
        # Test unstacking with time deltas
        td = [pd.Timedelta(days=i) for i in range(4)]
        data = pd.Series(td)
        data.index = pd.MultiIndex.from_tuples(
            [("x", "a"), ("x", "b"), ("y", "b"), ("z", "a")]
        )

        result = data.unstack()
        expected = pd.DataFrame(
            {"a": [td[0], pd.NaT, td[3]], "b": [td[1], td[2], pd.NaT]},
            index=["x", "y", "z"],
        )
        tm.assert_frame_equal(result, expected)

        result = data.unstack(fill_value=td[1])
        expected = pd.DataFrame(
            {"a": [td[0], td[1], td[3]], "b": [td[1], td[2], td[1]]},
            index=["x", "y", "z"],
        )
        tm.assert_frame_equal(result, expected)

    def test_unstack_fill_frame_period(self):
        # Test unstacking with period
        periods = [
            pd.Period("2012-01"),
            pd.Period("2012-02"),
            pd.Period("2012-03"),
            pd.Period("2012-04"),
        ]
        data = pd.Series(periods)
        data.index = pd.MultiIndex.from_tuples(
            [("x", "a"), ("x", "b"), ("y", "b"), ("z", "a")]
        )

        result = data.unstack()
        expected = pd.DataFrame(
            {"a": [periods[0], None, periods[3]], "b": [periods[1], periods[2], None]},
            index=["x", "y", "z"],
        )
        tm.assert_frame_equal(result, expected)

        result = data.unstack(fill_value=periods[1])
        expected = pd.DataFrame(
            {
                "a": [periods[0], periods[1], periods[3]],
                "b": [periods[1], periods[2], periods[1]],
            },
            index=["x", "y", "z"],
        )
        tm.assert_frame_equal(result, expected)

    def test_unstack_fill_frame_categorical(self):
        # Test unstacking with categorical
        data = pd.Series(["a", "b", "c", "a"], dtype="category")
        data.index = pd.MultiIndex.from_tuples(
            [("x", "a"), ("x", "b"), ("y", "b"), ("z", "a")]
        )

        # By default missing values will be NaN
        result = data.unstack()
        expected = pd.DataFrame(
            {
                "a": pd.Categorical(["a", None, "a"], categories=list("abc")),
                "b": pd.Categorical(["b", "c", None], categories=list("abc")),
            },
            index=list("xyz"),
        )
        tm.assert_frame_equal(result, expected)

        # Fill with non-category results in a ValueError
        msg = r"Cannot setitem on a Categorical with a new category \(d\)"
        with pytest.raises(TypeError, match=msg):
            data.unstack(fill_value="d")

        # Fill with category value replaces missing values as expected
        result = data.unstack(fill_value="c")
        expected = pd.DataFrame(
            {
                "a": pd.Categorical(list("aca"), categories=list("abc")),
                "b": pd.Categorical(list("bcc"), categories=list("abc")),
            },
            index=list("xyz"),
        )
        tm.assert_frame_equal(result, expected)

    def test_unstack_tuplename_in_multiindex(self):
        # GH 19966
        idx = pd.MultiIndex.from_product(
            [["c", "a", "b"], [1, 2, 3]], names=[("A", "a"), ("B", "b")]
        )
        df = pd.DataFrame({"d": [1] * 9, "e": [2] * 9}, index=idx)
        result = df.unstack(("A", "a"))

        expected = pd.DataFrame(
            [[1, 1, 1, 2, 2, 2], [1, 1, 1, 2, 2, 2], [1, 1, 1, 2, 2, 2]],
            columns=pd.MultiIndex.from_tuples(
                [
                    ("d", "a"),
                    ("d", "b"),
                    ("d", "c"),
                    ("e", "a"),
                    ("e", "b"),
                    ("e", "c"),
                ],
                names=[None, ("A", "a")],
            ),
            index=pd.Index([1, 2, 3], name=("B", "b")),
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "unstack_idx, expected_values, expected_index, expected_columns",
        [
            (
                ("A", "a"),
                [[1, 1, 2, 2], [1, 1, 2, 2], [1, 1, 2, 2], [1, 1, 2, 2]],
                pd.MultiIndex.from_tuples(
                    [(1, 3), (1, 4), (2, 3), (2, 4)], names=["B", "C"]
                ),
                pd.MultiIndex.from_tuples(
                    [("d", "a"), ("d", "b"), ("e", "a"), ("e", "b")],
                    names=[None, ("A", "a")],
                ),
            ),
            (
                (("A", "a"), "B"),
                [[1, 1, 1, 1, 2, 2, 2, 2], [1, 1, 1, 1, 2, 2, 2, 2]],
                pd.Index([3, 4], name="C"),
                pd.MultiIndex.from_tuples(
                    [
                        ("d", "a", 1),
                        ("d", "a", 2),
                        ("d", "b", 1),
                        ("d", "b", 2),
                        ("e", "a", 1),
                        ("e", "a", 2),
                        ("e", "b", 1),
                        ("e", "b", 2),
                    ],
                    names=[None, ("A", "a"), "B"],
                ),
            ),
        ],
    )
    def test_unstack_mixed_type_name_in_multiindex(
        self, unstack_idx, expected_values, expected_index, expected_columns
    ):
        # GH 19966
        idx = pd.MultiIndex.from_product(
            [["a", "b"], [1, 2], [3, 4]], names=[("A", "a"), "B", "C"]
        )
        df = pd.DataFrame({"d": [1] * 8, "e": [2] * 8}, index=idx)
        result = df.unstack(unstack_idx)

        expected = pd.DataFrame(
            expected_values, columns=expected_columns, index=expected_index
        )
        tm.assert_frame_equal(result, expected)

    def test_unstack_preserve_dtypes(self):
        # Checks fix for #11847
        df = pd.DataFrame(
            {
                "state": ["IL", "MI", "NC"],
                "index": ["a", "b", "c"],
                "some_categories": pd.Series(["a", "b", "c"]).astype("category"),
                "A": np.random.default_rng(2).random(3),
                "B": 1,
                "C": "foo",
                "D": pd.Timestamp("20010102"),
                "E": pd.Series([1.0, 50.0, 100.0]).astype("float32"),
                "F": pd.Series([3.0, 4.0, 5.0]).astype("float64"),
                "G": False,
                "H": pd.Series([1, 200, 923442]).astype("int8"),
            }
        )

        def unstack_and_compare(df, column_name):
            unstacked1 = df.unstack([column_name])
            unstacked2 = df.unstack(column_name)
            tm.assert_frame_equal(unstacked1, unstacked2)

        df1 = df.set_index(["state", "index"])
        unstack_and_compare(df1, "index")

        df1 = df.set_index(["state", "some_categories"])
        unstack_and_compare(df1, "some_categories")

        df1 = df.set_index(["F", "C"])
        unstack_and_compare(df1, "F")

        df1 = df.set_index(["G", "B", "state"])
        unstack_and_compare(df1, "B")

        df1 = df.set_index(["E", "A"])
        unstack_and_compare(df1, "E")

        df1 = df.set_index(["state", "index"])
        s = df1["A"]
        unstack_and_compare(s, "index")

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_ints(self, future_stack):
        columns = pd.MultiIndex.from_tuples(list(itertools.product(range(3), repeat=3)))
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((30, 27)), columns=columns
        )

        tm.assert_frame_equal(
            df.stack(level=[1, 2], future_stack=future_stack),
            df.stack(level=1, future_stack=future_stack).stack(
                level=1, future_stack=future_stack
            ),
        )
        tm.assert_frame_equal(
            df.stack(level=[-2, -1], future_stack=future_stack),
            df.stack(level=1, future_stack=future_stack).stack(
                level=1, future_stack=future_stack
            ),
        )

        df_named = df.copy()
        return_value = df_named.columns.set_names(range(3), inplace=True)
        assert return_value is None

        tm.assert_frame_equal(
            df_named.stack(level=[1, 2], future_stack=future_stack),
            df_named.stack(level=1, future_stack=future_stack).stack(
                level=1, future_stack=future_stack
            ),
        )

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_mixed_levels(self, future_stack):
        columns = pd.MultiIndex.from_tuples(
            [
                ("A", "cat", "long"),
                ("B", "cat", "long"),
                ("A", "dog", "short"),
                ("B", "dog", "short"),
            ],
            names=["exp", "animal", "hair_length"],
        )
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((4, 4)), columns=columns
        )

        animal_hair_stacked = df.stack(
            level=["animal", "hair_length"], future_stack=future_stack
        )
        exp_hair_stacked = df.stack(
            level=["exp", "hair_length"], future_stack=future_stack
        )

        # GH #8584: Need to check that stacking works when a number
        # is passed that is both a level name and in the range of
        # the level numbers
        df2 = df.copy()
        df2.columns.names = ["exp", "animal", 1]
        tm.assert_frame_equal(
            df2.stack(level=["animal", 1], future_stack=future_stack),
            animal_hair_stacked,
            check_names=False,
        )
        tm.assert_frame_equal(
            df2.stack(level=["exp", 1], future_stack=future_stack),
            exp_hair_stacked,
            check_names=False,
        )

        # When mixed types are passed and the ints are not level
        # names, raise
        msg = (
            "level should contain all level names or all level numbers, not "
            "a mixture of the two"
        )
        with pytest.raises(ValueError, match=msg):
            df2.stack(level=["animal", 0], future_stack=future_stack)

        # GH #8584: Having 0 in the level names could raise a
        # strange error about lexsort depth
        df3 = df.copy()
        df3.columns.names = ["exp", "animal", 0]
        tm.assert_frame_equal(
            df3.stack(level=["animal", 0], future_stack=future_stack),
            animal_hair_stacked,
            check_names=False,
        )

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_int_level_names(self, future_stack):
        columns = pd.MultiIndex.from_tuples(
            [
                ("A", "cat", "long"),
                ("B", "cat", "long"),
                ("A", "dog", "short"),
                ("B", "dog", "short"),
            ],
            names=["exp", "animal", "hair_length"],
        )
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((4, 4)), columns=columns
        )

        exp_animal_stacked = df.stack(
            level=["exp", "animal"], future_stack=future_stack
        )
        animal_hair_stacked = df.stack(
            level=["animal", "hair_length"], future_stack=future_stack
        )
        exp_hair_stacked = df.stack(
            level=["exp", "hair_length"], future_stack=future_stack
        )

        df2 = df.copy()
        df2.columns.names = [0, 1, 2]
        tm.assert_frame_equal(
            df2.stack(level=[1, 2], future_stack=future_stack),
            animal_hair_stacked,
            check_names=False,
        )
        tm.assert_frame_equal(
            df2.stack(level=[0, 1], future_stack=future_stack),
            exp_animal_stacked,
            check_names=False,
        )
        tm.assert_frame_equal(
            df2.stack(level=[0, 2], future_stack=future_stack),
            exp_hair_stacked,
            check_names=False,
        )

        # Out-of-order int column names
        df3 = df.copy()
        df3.columns.names = [2, 0, 1]
        tm.assert_frame_equal(
            df3.stack(level=[0, 1], future_stack=future_stack),
            animal_hair_stacked,
            check_names=False,
        )
        tm.assert_frame_equal(
            df3.stack(level=[2, 0], future_stack=future_stack),
            exp_animal_stacked,
            check_names=False,
        )
        tm.assert_frame_equal(
            df3.stack(level=[2, 1], future_stack=future_stack),
            exp_hair_stacked,
            check_names=False,
        )

    def test_unstack_bool(self):
        df = pd.DataFrame(
            [False, False],
            index=pd.MultiIndex.from_arrays([["a", "b"], ["c", "l"]]),
            columns=["col"],
        )
        rs = df.unstack()
        xp = pd.DataFrame(
            np.array([[False, np.nan], [np.nan, False]], dtype=object),
            index=["a", "b"],
            columns=pd.MultiIndex.from_arrays([["col", "col"], ["c", "l"]]),
        )
        tm.assert_frame_equal(rs, xp)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_unstack_level_binding(self, future_stack):
        # GH9856
        mi = pd.MultiIndex(
            levels=[["foo", "bar"], ["one", "two"], ["a", "b"]],
            codes=[[0, 0, 1, 1], [0, 1, 0, 1], [1, 0, 1, 0]],
            names=["first", "second", "third"],
        )
        s = pd.Series(0, index=mi)
        result = s.unstack([1, 2]).stack(0, future_stack=future_stack)

        expected_mi = pd.MultiIndex(
            levels=[["foo", "bar"], ["one", "two"]],
            codes=[[0, 0, 1, 1], [0, 1, 0, 1]],
            names=["first", "second"],
        )

        expected = pd.DataFrame(
            np.array(
                [[0, np.nan], [np.nan, 0], [0, np.nan], [np.nan, 0]], dtype=np.float64
            ),
            index=expected_mi,
            columns=pd.Index(["b", "a"], name="third"),
        )

        tm.assert_frame_equal(result, expected)

    def test_unstack_to_series(self, float_frame):
        # check reversibility
        data = float_frame.unstack()

        assert isinstance(data, pd.Series)
        undo = data.unstack().T
        tm.assert_frame_equal(undo, float_frame)

        # check NA handling
        data = pd.DataFrame({"x": [1, 2, np.nan], "y": [3.0, 4, np.nan]})
        data.index = pd.Index(["a", "b", "c"])
        result = data.unstack()

        midx = pd.MultiIndex(
            levels=[["x", "y"], ["a", "b", "c"]],
            codes=[[0, 0, 0, 1, 1, 1], [0, 1, 2, 0, 1, 2]],
        )
        expected = pd.Series([1, 2, np.nan, 3, 4, np.nan], index=midx)

        tm.assert_series_equal(result, expected)

        # check composability of unstack
        old_data = data.copy()
        for _ in range(4):
            data = data.unstack()
        tm.assert_frame_equal(old_data, data)

    def test_unstack_dtypes(self, using_infer_string):
        # GH 2929
        rows = [[1, 1, 3, 4], [1, 2, 3, 4], [2, 1, 3, 4], [2, 2, 3, 4]]

        df = pd.DataFrame(rows, columns=list("ABCD"))
        result = df.dtypes
        expected = pd.Series([np.dtype("int64")] * 4, index=list("ABCD"))
        tm.assert_series_equal(result, expected)

        # single dtype
        df2 = df.set_index(["A", "B"])
        df3 = df2.unstack("B")
        result = df3.dtypes
        expected = pd.Series(
            [np.dtype("int64")] * 4,
            index=pd.MultiIndex.from_arrays(
                [["C", "C", "D", "D"], [1, 2, 1, 2]], names=(None, "B")
            ),
        )
        tm.assert_series_equal(result, expected)

        # mixed
        df2 = df.set_index(["A", "B"])
        df2["C"] = 3.0
        df3 = df2.unstack("B")
        result = df3.dtypes
        expected = pd.Series(
            [np.dtype("float64")] * 2 + [np.dtype("int64")] * 2,
            index=pd.MultiIndex.from_arrays(
                [["C", "C", "D", "D"], [1, 2, 1, 2]], names=(None, "B")
            ),
        )
        tm.assert_series_equal(result, expected)
        df2["D"] = "foo"
        df3 = df2.unstack("B")
        result = df3.dtypes
        dtype = (
            pd.StringDtype(na_value=np.nan)
            if using_infer_string
            else np.dtype("object")
        )
        expected = pd.Series(
            [np.dtype("float64")] * 2 + [dtype] * 2,
            index=pd.MultiIndex.from_arrays(
                [["C", "C", "D", "D"], [1, 2, 1, 2]], names=(None, "B")
            ),
        )
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "c, d",
        (
            (np.zeros(5), np.zeros(5)),
            (np.arange(5, dtype="f8"), np.arange(5, 10, dtype="f8")),
        ),
    )
    def test_unstack_dtypes_mixed_date(self, c, d):
        # GH7405
        df = pd.DataFrame(
            {
                "A": ["a"] * 5,
                "C": c,
                "D": d,
                "B": pd.date_range("2012-01-01", periods=5),
            }
        )

        right = df.iloc[:3].copy(deep=True)

        df = df.set_index(["A", "B"])
        df["D"] = df["D"].astype("int64")

        left = df.iloc[:3].unstack(0)
        right = right.set_index(["A", "B"]).unstack(0)
        right[("D", "a")] = right[("D", "a")].astype("int64")

        assert left.shape == (3, 2)
        tm.assert_frame_equal(left, right)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_unstack_non_unique_index_names(self, future_stack):
        idx = pd.MultiIndex.from_tuples([("a", "b"), ("c", "d")], names=["c1", "c1"])
        df = pd.DataFrame([1, 2], index=idx)
        msg = "The name c1 occurs multiple times, use a level number"
        with pytest.raises(ValueError, match=msg):
            df.unstack("c1")

        with pytest.raises(ValueError, match=msg):
            df.T.stack("c1", future_stack=future_stack)

    @pytest.mark.parametrize("level", [[0, 0], ["a", "a"], ["a", 0], [0, 1, 0]])
    def test_unstack_duplicate_levels(self, level):
        # GH#73115
        mi = pd.MultiIndex.from_tuples([("x", 2), ("x", 1)], names=["a", "b"])
        df = pd.DataFrame({"v": [1, 2]}, index=mi)
        with pytest.raises(ValueError, match="same level more than once"):
            df.unstack(level)

    def test_unstack_unused_levels(self):
        # GH 17845: unused codes in index make unstack() cast int to float
        idx = pd.MultiIndex.from_product([["a"], ["A", "B", "C", "D"]])[:-1]
        df = pd.DataFrame([[1, 0]] * 3, index=idx)

        result = df.unstack()
        exp_col = pd.MultiIndex.from_product([range(2), ["A", "B", "C"]])
        expected = pd.DataFrame([[1, 1, 1, 0, 0, 0]], index=["a"], columns=exp_col)
        tm.assert_frame_equal(result, expected)
        assert (result.columns.levels[1] == idx.levels[1]).all()

        # Unused items on both levels
        levels = [range(3), range(4)]
        codes = [[0, 0, 1, 1], [0, 2, 0, 2]]
        idx = pd.MultiIndex(levels, codes)
        block = np.arange(4).reshape(2, 2)
        df = pd.DataFrame(np.concatenate([block, block + 4]), index=idx)
        result = df.unstack()
        expected = pd.DataFrame(
            np.concatenate([block * 2, block * 2 + 1], axis=1), columns=idx
        )
        tm.assert_frame_equal(result, expected)
        assert (result.columns.levels[1] == idx.levels[1]).all()

    @pytest.mark.parametrize(
        "level, idces, col_level, idx_level",
        (
            (0, [7, 10, 12, 15, 2, 5, 14, 17], [np.nan, "a", 2], [np.nan, 1, 5]),
            (1, [7, 10, 2, 5, 12, 15, 14, 17], [np.nan, 1, 5], [np.nan, "a", 2]),
        ),
    )
    def test_unstack_unused_levels_mixed_with_nan(
        self, level, idces, col_level, idx_level
    ):
        # With mixed dtype and NaN
        levels = [["a", 2, "c"], [1, 3, 5, 7]]
        codes = [[0, -1, 1, 1], [0, 2, -1, 2]]
        idx = pd.MultiIndex(levels, codes)
        data = np.arange(8)
        df = pd.DataFrame(data.reshape(4, 2), index=idx)

        result = df.unstack(level=level)
        exp_data = np.zeros(18) * np.nan
        exp_data[idces] = data
        cols = pd.MultiIndex.from_product([range(2), col_level])
        expected = pd.DataFrame(exp_data.reshape(3, 6), index=idx_level, columns=cols)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("cols", [["A", "C"], slice(None)])
    def test_unstack_unused_level(self, cols):
        # GH 18562 : unused codes on the unstacked level
        df = pd.DataFrame(
            [[2010, "a", "I"], [2011, "b", "II"]], columns=["A", "B", "C"]
        )

        ind = df.set_index(["A", "B", "C"], drop=False)
        selection = ind.loc[(slice(None), slice(None), "I"), cols]
        result = selection.unstack()

        expected = ind.iloc[[0]][cols]
        expected.columns = pd.MultiIndex.from_product(
            [expected.columns, ["I"]], names=[None, "C"]
        )
        expected.index = expected.index.droplevel("C")
        tm.assert_frame_equal(result, expected)

    def test_unstack_long_index(self):
        # PH 32624: Error when using a lot of indices to unstack.
        # The error occurred only, if a lot of indices are used.
        df = pd.DataFrame(
            [[1]],
            columns=pd.MultiIndex.from_tuples([[0]], names=["c1"]),
            index=pd.MultiIndex.from_tuples(
                [[0, 0, 1, 0, 0, 0, 1]],
                names=["i1", "i2", "i3", "i4", "i5", "i6", "i7"],
            ),
        )
        result = df.unstack(["i2", "i3", "i4", "i5", "i6", "i7"])
        expected = pd.DataFrame(
            [[1]],
            columns=pd.MultiIndex.from_tuples(
                [[0, 0, 1, 0, 0, 0, 1]],
                names=["c1", "i2", "i3", "i4", "i5", "i6", "i7"],
            ),
            index=pd.Index([0], name="i1"),
        )
        tm.assert_frame_equal(result, expected)

    def test_unstack_multi_level_cols(self):
        # PH 24729: Unstack a df with multi level columns
        df = pd.DataFrame(
            [[0.0, 0.0], [0.0, 0.0]],
            columns=pd.MultiIndex.from_tuples(
                [["B", "C"], ["B", "D"]], names=["c1", "c2"]
            ),
            index=pd.MultiIndex.from_tuples(
                [[10, 20, 30], [10, 20, 40]], names=["i1", "i2", "i3"]
            ),
        )
        assert df.unstack(["i2", "i1"]).columns.names[-2:] == ["i2", "i1"]

    def test_unstack_multi_level_rows_and_cols(self):
        # PH 28306: Unstack df with multi level cols and rows
        df = pd.DataFrame(
            [[1, 2], [3, 4], [-1, -2], [-3, -4]],
            columns=pd.MultiIndex.from_tuples([["a", "b", "c"], ["d", "e", "f"]]),
            index=pd.MultiIndex.from_tuples(
                [
                    ["m1", "P3", 222],
                    ["m1", "A5", 111],
                    ["m2", "P3", 222],
                    ["m2", "A5", 111],
                ],
                names=["i1", "i2", "i3"],
            ),
        )
        result = df.unstack(["i3", "i2"])
        expected = pd.DataFrame(
            [[3, 1, 4, 2], [-3, -1, -4, -2]],
            index=pd.Index(["m1", "m2"], name="i1"),
            columns=pd.MultiIndex.from_tuples(
                [
                    ("a", "b", "c", 111, "A5"),
                    ("a", "b", "c", 222, "P3"),
                    ("d", "e", "f", 111, "A5"),
                    ("d", "e", "f", 222, "P3"),
                ],
                names=[None, None, None, "i3", "i2"],
            ),
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("idx", [("jim", "joe"), ("joe", "jim")])
    @pytest.mark.parametrize("lev", list(range(2)))
    def test_unstack_nan_index1(self, idx, lev):
        # GH7466
        def cast(val):
            val_str = "" if val != val else val
            return f"{val_str:1}"

        df = pd.DataFrame(
            {
                "jim": ["a", "b", np.nan, "d"],
                "joe": ["w", "x", "y", "z"],
                "jolie": ["a.w", "b.x", " .y", "d.z"],
            }
        )

        left = df.set_index(["jim", "joe"]).unstack()["jolie"]
        right = df.set_index(["joe", "jim"]).unstack()["jolie"].T
        tm.assert_frame_equal(left, right)

        mi = df.set_index(list(idx))
        udf = mi.unstack(level=lev)
        assert udf.notna().values.sum() == len(df)
        mk_list = lambda a: list(a) if isinstance(a, tuple) else [a]
        rows, cols = udf["jolie"].notna().values.nonzero()
        for i, j in zip(rows, cols, strict=True):
            left = sorted(udf["jolie"].iloc[i, j].split("."))
            right = mk_list(udf["jolie"].index[i]) + mk_list(udf["jolie"].columns[j])
            right = sorted(map(cast, right))
            assert left == right

    @pytest.mark.parametrize("idx", list(itertools.permutations(["1st", "2nd", "3rd"])))
    @pytest.mark.parametrize("lev", list(range(3)))
    @pytest.mark.parametrize("col", ["4th", "5th"])
    def test_unstack_nan_index_repeats(self, idx, lev, col):
        def cast(val):
            val_str = "" if val != val else val
            return f"{val_str:1}"

        df = pd.DataFrame(
            {
                "1st": ["d"] * 3
                + [np.nan] * 5
                + ["a"] * 2
                + ["c"] * 3
                + ["e"] * 2
                + ["b"] * 5,
                "2nd": ["y"] * 2
                + ["w"] * 3
                + [np.nan] * 3
                + ["z"] * 4
                + [np.nan] * 3
                + ["x"] * 3
                + [np.nan] * 2,
                "3rd": [
                    67,
                    39,
                    53,
                    72,
                    57,
                    80,
                    31,
                    18,
                    11,
                    30,
                    59,
                    50,
                    62,
                    59,
                    76,
                    52,
                    14,
                    53,
                    60,
                    51,
                ],
            }
        )

        df["4th"], df["5th"] = (
            df.apply(lambda r: ".".join(map(cast, r)), axis=1),
            df.apply(lambda r: ".".join(map(cast, r.iloc[::-1])), axis=1),
        )

        mi = df.set_index(list(idx))
        udf = mi.unstack(level=lev)
        assert udf.notna().values.sum() == 2 * len(df)
        mk_list = lambda a: list(a) if isinstance(a, tuple) else [a]
        rows, cols = udf[col].notna().values.nonzero()
        for i, j in zip(rows, cols, strict=True):
            left = sorted(udf[col].iloc[i, j].split("."))
            right = mk_list(udf[col].index[i]) + mk_list(udf[col].columns[j])
            right = sorted(map(cast, right))
            assert left == right

    def test_unstack_nan_index2(self):
        # GH7403
        df = pd.DataFrame({"A": list("aaaabbbb"), "B": range(8), "C": range(8)})
        # Explicit cast to avoid implicit cast when setting to np.nan
        df = df.astype({"B": "float"})
        df.iloc[3, 1] = np.nan
        left = df.set_index(["A", "B"]).unstack(0)

        vals = [
            [3, 0, 1, 2, np.nan, np.nan, np.nan, np.nan],
            [np.nan, np.nan, np.nan, np.nan, 4, 5, 6, 7],
        ]
        vals = list(map(list, zip(*vals, strict=True)))
        idx = pd.Index([np.nan, 0, 1, 2, 4, 5, 6, 7], name="B")
        cols = pd.MultiIndex(
            levels=[["C"], ["a", "b"]], codes=[[0, 0], [0, 1]], names=[None, "A"]
        )

        right = pd.DataFrame(vals, columns=cols, index=idx)
        tm.assert_frame_equal(left, right)

        df = pd.DataFrame(
            {"A": list("aaaabbbb"), "B": list(range(4)) * 2, "C": range(8)}
        )
        # Explicit cast to avoid implicit cast when setting to np.nan
        df = df.astype({"B": "float"})
        df.iloc[2, 1] = np.nan
        left = df.set_index(["A", "B"]).unstack(0)

        vals = [[2, np.nan], [0, 4], [1, 5], [np.nan, 6], [3, 7]]
        cols = pd.MultiIndex(
            levels=[["C"], ["a", "b"]], codes=[[0, 0], [0, 1]], names=[None, "A"]
        )
        idx = pd.Index([np.nan, 0, 1, 2, 3], name="B")
        right = pd.DataFrame(vals, columns=cols, index=idx)
        tm.assert_frame_equal(left, right)

        df = pd.DataFrame(
            {"A": list("aaaabbbb"), "B": list(range(4)) * 2, "C": range(8)}
        )
        # Explicit cast to avoid implicit cast when setting to np.nan
        df = df.astype({"B": "float"})
        df.iloc[3, 1] = np.nan
        left = df.set_index(["A", "B"]).unstack(0)

        vals = [[3, np.nan], [0, 4], [1, 5], [2, 6], [np.nan, 7]]
        cols = pd.MultiIndex(
            levels=[["C"], ["a", "b"]], codes=[[0, 0], [0, 1]], names=[None, "A"]
        )
        idx = pd.Index([np.nan, 0, 1, 2, 3], name="B")
        right = pd.DataFrame(vals, columns=cols, index=idx)
        tm.assert_frame_equal(left, right)

    def test_unstack_nan_index3(self):
        # GH7401
        df = pd.DataFrame(
            {
                "A": list("aaaaabbbbb"),
                "B": (pd.date_range("2012-01-01", periods=5).tolist() * 2),
                "C": np.arange(10),
            }
        )

        df.iloc[3, 1] = np.nan
        left = df.set_index(["A", "B"]).unstack()

        vals = np.array([[3, 0, 1, 2, np.nan, 4], [np.nan, 5, 6, 7, 8, 9]])
        idx = pd.Index(["a", "b"], name="A")
        cols = pd.MultiIndex(
            levels=[["C"], pd.date_range("2012-01-01", periods=5)],
            codes=[[0, 0, 0, 0, 0, 0], [-1, 0, 1, 2, 3, 4]],
            names=[None, "B"],
        )

        right = pd.DataFrame(vals, columns=cols, index=idx)
        tm.assert_frame_equal(left, right)

    def test_unstack_nan_index4(self):
        # GH4862
        vals = [
            ["Hg", np.nan, np.nan, 680585148],
            ["U", 0.0, np.nan, 680585148],
            ["Pb", 7.07e-06, np.nan, 680585148],
            ["Sn", 2.3614e-05, 0.0133, 680607017],
            ["Ag", 0.0, 0.0133, 680607017],
            ["Hg", -0.00015, 0.0133, 680607017],
        ]
        df = pd.DataFrame(
            vals,
            columns=["agent", "change", "dosage", "s_id"],
            index=[17263, 17264, 17265, 17266, 17267, 17268],
        )

        left = df.copy().set_index(["s_id", "dosage", "agent"]).unstack()

        vals = [
            [np.nan, np.nan, 7.07e-06, np.nan, 0.0],
            [0.0, -0.00015, np.nan, 2.3614e-05, np.nan],
        ]

        idx = pd.MultiIndex(
            levels=[[680585148, 680607017], [0.0133]],
            codes=[[0, 1], [-1, 0]],
            names=["s_id", "dosage"],
        )

        cols = pd.MultiIndex(
            levels=[["change"], ["Ag", "Hg", "Pb", "Sn", "U"]],
            codes=[[0, 0, 0, 0, 0], [0, 1, 2, 3, 4]],
            names=[None, "agent"],
        )

        right = pd.DataFrame(vals, columns=cols, index=idx)
        tm.assert_frame_equal(left, right)

        left = df.loc[17264:].copy().set_index(["s_id", "dosage", "agent"])
        tm.assert_frame_equal(left.unstack(), right)

    def test_unstack_nan_index5(self):
        # GH9497 - multiple unstack with nulls
        df = pd.DataFrame(
            {
                "1st": [1, 2, 1, 2, 1, 2],
                "2nd": pd.date_range("2014-02-01", periods=6, freq="D"),
                "jim": 100 + np.arange(6),
                "joe": (np.random.default_rng(2).standard_normal(6) * 10).round(2),
            }
        )

        df["3rd"] = df["2nd"] - pd.Timestamp("2014-02-02")
        df.loc[1, "2nd"] = df.loc[3, "2nd"] = np.nan
        df.loc[1, "3rd"] = df.loc[4, "3rd"] = np.nan

        left = df.set_index(["1st", "2nd", "3rd"]).unstack(["2nd", "3rd"])
        assert left.notna().values.sum() == 2 * len(df)

        for col in ["jim", "joe"]:
            for idx in range(len(df)):
                row = df.iloc[idx]
                key = row["1st"], (col, row["2nd"], row["3rd"])
                assert row[col] == left.loc[key]

    def test_stack_datetime_column_multiIndex(self, future_stack):
        # GH 8039
        t = datetime(2014, 1, 1)
        df = pd.DataFrame(
            [1, 2, 3, 4], columns=pd.MultiIndex.from_tuples([(t, "A", "B")])
        )
        warn = None if future_stack else Pandas4Warning
        msg = "The previous implementation of stack is deprecated"
        with tm.assert_produces_warning(warn, match=msg):
            result = df.stack(future_stack=future_stack)

        eidx = pd.MultiIndex.from_product([range(4), ("B",)])
        ecols = pd.MultiIndex.from_tuples([(t, "A")])
        expected = pd.DataFrame([1, 2, 3, 4], index=eidx, columns=ecols)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    @pytest.mark.parametrize(
        "multiindex_columns",
        [
            [0, 1, 2, 3, 4],
            [0, 1, 2, 3],
            [0, 1, 2, 4],
            [0, 1, 2],
            [1, 2, 3],
            [2, 3, 4],
            [0, 1],
            [0, 2],
            [0, 3],
            [0],
            [2],
            [4],
            [4, 3, 2, 1, 0],
            [3, 2, 1, 0],
            [4, 2, 1, 0],
            [2, 1, 0],
            [3, 2, 1],
            [4, 3, 2],
            [1, 0],
            [2, 0],
            [3, 0],
        ],
    )
    @pytest.mark.parametrize("level", (-1, 0, 1, [0, 1], [1, 0]))
    def test_stack_partial_multiIndex(self, multiindex_columns, level, future_stack):
        # GH 8844
        dropna = False if not future_stack else lib.no_default
        full_multiindex = pd.MultiIndex.from_tuples(
            [("B", "x"), ("B", "z"), ("A", "y"), ("C", "x"), ("C", "u")],
            names=["Upper", "Lower"],
        )
        multiindex = full_multiindex[multiindex_columns]
        df = pd.DataFrame(
            np.arange(3 * len(multiindex)).reshape(3, len(multiindex)),
            columns=multiindex,
        )
        result = df.stack(level=level, dropna=dropna, future_stack=future_stack)

        if isinstance(level, int) and not future_stack:
            # Stacking a single level should not make any all-NaN rows,
            # so df.stack(level=level, dropna=False) should be the same
            # as df.stack(level=level, dropna=True).
            expected = df.stack(level=level, dropna=True, future_stack=future_stack)
            if isinstance(expected, pd.Series):
                tm.assert_series_equal(result, expected)
            else:
                tm.assert_frame_equal(result, expected)

        df.columns = pd.MultiIndex.from_tuples(
            df.columns.to_numpy(), names=df.columns.names
        )
        expected = df.stack(level=level, dropna=dropna, future_stack=future_stack)
        if isinstance(expected, pd.Series):
            tm.assert_series_equal(result, expected)
        else:
            tm.assert_frame_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_full_multiIndex(self, future_stack):
        # GH 8844
        full_multiindex = pd.MultiIndex.from_tuples(
            [("B", "x"), ("B", "z"), ("A", "y"), ("C", "x"), ("C", "u")],
            names=["Upper", "Lower"],
        )
        df = pd.DataFrame(
            np.arange(6).reshape(2, 3), columns=full_multiindex[[0, 1, 3]]
        )
        dropna = False if not future_stack else lib.no_default
        result = df.stack(dropna=dropna, future_stack=future_stack)
        expected = pd.DataFrame(
            [[0, 2], [1, np.nan], [3, 5], [4, np.nan]],
            index=pd.MultiIndex(
                levels=[range(2), ["u", "x", "y", "z"]],
                codes=[[0, 0, 1, 1], [1, 3, 1, 3]],
                names=[None, "Lower"],
            ),
            columns=pd.Index(["B", "C"], name="Upper"),
        )
        expected["B"] = expected["B"].astype(df.dtypes.iloc[0])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    @pytest.mark.parametrize("ordered", [False, True])
    def test_stack_preserve_categorical_dtype(self, ordered, future_stack):
        # GH13854
        cidx = pd.CategoricalIndex(list("yxz"), categories=list("xyz"), ordered=ordered)
        df = pd.DataFrame([[10, 11, 12]], columns=cidx)
        result = df.stack(future_stack=future_stack)

        # `MultiIndex.from_product` preserves categorical dtype -
        # it's tested elsewhere.
        midx = pd.MultiIndex.from_product([df.index, cidx])
        expected = pd.Series([10, 11, 12], index=midx)

        tm.assert_series_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    @pytest.mark.parametrize("ordered", [False, True])
    @pytest.mark.parametrize(
        "labels,data",
        [
            (list("xyz"), [10, 11, 12, 13, 14, 15]),
            (list("zyx"), [14, 15, 12, 13, 10, 11]),
        ],
    )
    def test_stack_multi_preserve_categorical_dtype(
        self, ordered, labels, data, future_stack
    ):
        # GH-36991
        cidx = pd.CategoricalIndex(labels, categories=sorted(labels), ordered=ordered)
        cidx2 = pd.CategoricalIndex(["u", "v"], ordered=ordered)
        midx = pd.MultiIndex.from_product([cidx, cidx2])
        df = pd.DataFrame([sorted(data)], columns=midx)
        result = df.stack([0, 1], future_stack=future_stack)

        labels = labels if future_stack else sorted(labels)
        s_cidx = pd.CategoricalIndex(labels, ordered=ordered)
        expected_data = sorted(data) if future_stack else data
        expected = pd.Series(
            expected_data, index=pd.MultiIndex.from_product([range(1), s_cidx, cidx2])
        )

        tm.assert_series_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_preserve_categorical_dtype_values(self, future_stack):
        # GH-23077
        cat = pd.Categorical(["a", "a", "b", "c"])
        df = pd.DataFrame({"A": cat, "B": cat})
        result = df.stack(future_stack=future_stack)
        index = pd.MultiIndex.from_product([range(4), ["A", "B"]])
        expected = pd.Series(
            pd.Categorical(["a", "a", "a", "a", "b", "b", "c", "c"]), index=index
        )
        tm.assert_series_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    @pytest.mark.parametrize(
        "index",
        [
            [0, 0, 1, 1],
            [0, 0, 2, 3],
            [0, 1, 2, 3],
        ],
    )
    def test_stack_multi_columns_non_unique_index(self, index, future_stack):
        # GH-28301
        columns = pd.MultiIndex.from_product([[1, 2], ["a", "b"]])
        df = pd.DataFrame(index=index, columns=columns).fillna(1)
        stacked = df.stack(future_stack=future_stack)
        new_index = pd.MultiIndex.from_tuples(stacked.index.to_numpy())
        expected = pd.DataFrame(
            stacked.to_numpy(), index=new_index, columns=stacked.columns
        )
        tm.assert_frame_equal(stacked, expected)
        stacked_codes = np.asarray(stacked.index.codes)
        expected_codes = np.asarray(new_index.codes)
        tm.assert_numpy_array_equal(stacked_codes, expected_codes)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    @pytest.mark.parametrize(
        "vals1, vals2, dtype1, dtype2, expected_dtype",
        [
            ([1, 2], [3.0, 4.0], "Int64", "Float64", "Float64"),
            ([1, 2], ["foo", "bar"], "Int64", "string", "object"),
        ],
    )
    def test_stack_multi_columns_mixed_extension_types(
        self, vals1, vals2, dtype1, dtype2, expected_dtype, future_stack
    ):
        # GH45740
        df = pd.DataFrame(
            {
                ("A", 1): pd.Series(vals1, dtype=dtype1),
                ("A", 2): pd.Series(vals2, dtype=dtype2),
            }
        )
        result = df.stack(future_stack=future_stack)
        expected = (
            df.astype(object).stack(future_stack=future_stack).astype(expected_dtype)
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("level", [0, 1])
    def test_unstack_mixed_extension_types(self, level):
        index = pd.MultiIndex.from_tuples(
            [("A", 0), ("A", 1), ("B", 1)], names=["a", "b"]
        )
        df = pd.DataFrame(
            {
                "A": pd.array([0, 1, None], dtype="Int64"),
                "B": pd.Categorical(["a", "a", "b"]),
            },
            index=index,
        )

        result = df.unstack(level=level)
        expected = df.astype(object).unstack(level=level)
        if level == 0:
            expected[("A", "B")] = expected[("A", "B")].fillna(pd.NA)
        else:
            expected[("A", 0)] = expected[("A", 0)].fillna(pd.NA)

        expected_dtypes = pd.Series(
            [df.A.dtype] * 2 + [df.B.dtype] * 2, index=result.columns
        )
        tm.assert_series_equal(result.dtypes, expected_dtypes)
        tm.assert_frame_equal(result.astype(object), expected)

    @pytest.mark.parametrize("level", [0, "baz"])
    def test_unstack_swaplevel_sortlevel(self, level):
        # GH 20994
        mi = pd.MultiIndex.from_product([range(1), ["d", "c"]], names=["bar", "baz"])
        df = pd.DataFrame([[0, 2], [1, 3]], index=mi, columns=["B", "A"])
        df.columns.name = "foo"

        expected = pd.DataFrame(
            [[3, 1, 2, 0]],
            columns=pd.MultiIndex.from_tuples(
                [("c", "A"), ("c", "B"), ("d", "A"), ("d", "B")], names=["baz", "foo"]
            ),
        )
        expected.index.name = "bar"

        result = df.unstack().swaplevel(axis=1).sort_index(axis=1, level=level)
        tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype", ["float64", "Float64"])
def test_unstack_sort_false(frame_or_series, dtype):
    # GH 15105
    index = pd.MultiIndex.from_tuples(
        [("two", "z", "b"), ("two", "y", "a"), ("one", "z", "b"), ("one", "y", "a")]
    )
    obj = frame_or_series(np.arange(1.0, 5.0), index=index, dtype=dtype)

    result = obj.unstack(level=0, sort=False)

    if frame_or_series is pd.DataFrame:
        expected_columns = pd.MultiIndex.from_tuples([(0, "two"), (0, "one")])
    else:
        expected_columns = ["two", "one"]
    expected = pd.DataFrame(
        [[1.0, 3.0], [2.0, 4.0]],
        index=pd.MultiIndex.from_tuples([("z", "b"), ("y", "a")]),
        columns=expected_columns,
        dtype=dtype,
    )
    tm.assert_frame_equal(result, expected)

    result = obj.unstack(level=-1, sort=False)

    if frame_or_series is pd.DataFrame:
        expected_columns = pd.MultiIndex(
            levels=[range(1), ["b", "a"]], codes=[[0, 0], [0, 1]]
        )
    else:
        expected_columns = ["b", "a"]

    item = pd.NA if dtype == "Float64" else np.nan
    expected = pd.DataFrame(
        [[1.0, item], [item, 2.0], [3.0, item], [item, 4.0]],
        columns=expected_columns,
        index=pd.MultiIndex.from_tuples(
            [("two", "z"), ("two", "y"), ("one", "z"), ("one", "y")]
        ),
        dtype=dtype,
    )
    tm.assert_frame_equal(result, expected)

    result = obj.unstack(level=[1, 2], sort=False)

    if frame_or_series is pd.DataFrame:
        expected_columns = pd.MultiIndex(
            levels=[range(1), ["z", "y"], ["b", "a"]], codes=[[0, 0], [0, 1], [0, 1]]
        )
    else:
        expected_columns = pd.MultiIndex.from_tuples([("z", "b"), ("y", "a")])
    expected = pd.DataFrame(
        [[1.0, 2.0], [3.0, 4.0]],
        index=["two", "one"],
        columns=expected_columns,
        dtype=dtype,
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "levels2, expected_columns",
    [
        (
            [None, 1, 2, 3],
            [("value", np.nan), ("value", 1), ("value", 2), ("value", 3)],
        ),
        (
            [1, None, 2, 3],
            [("value", 1), ("value", np.nan), ("value", 2), ("value", 3)],
        ),
        (
            [1, 2, None, 3],
            [("value", 1), ("value", 2), ("value", np.nan), ("value", 3)],
        ),
        (
            [1, 2, 3, None],
            [("value", 1), ("value", 2), ("value", 3), ("value", np.nan)],
        ),
    ],
    ids=["nan=first", "nan=second", "nan=third", "nan=last"],
)
def test_unstack_sort_false_nan(levels2, expected_columns):
    # GH#61221
    levels1 = ["b", "a"]
    index = pd.MultiIndex.from_product([levels1, levels2], names=["level1", "level2"])
    df = pd.DataFrame({"value": [0, 1, 2, 3, 4, 5, 6, 7]}, index=index)
    result = df.unstack(level="level2", sort=False)
    expected_data = [[0, 4], [1, 5], [2, 6], [3, 7]]
    expected = pd.DataFrame(
        dict(zip(expected_columns, expected_data, strict=True)),
        index=pd.Index(["b", "a"], name="level1"),
        columns=pd.MultiIndex.from_tuples(expected_columns, names=[None, "level2"]),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "levels2",
    [
        [np.nan, 8.0, 7.0],
        [8.0, np.nan, 7.0],
        [8.0, 7.0, np.nan],
    ],
    ids=["nan=first", "nan=second", "nan=last"],
)
def test_unstack_sort_false_nan_series(levels2):
    # GH#66672
    index = pd.MultiIndex.from_product([["r"], levels2], names=["x", "z"])
    ser = pd.Series([1.0, 2.0, 3.0], index=index)

    result = ser.unstack(level="z", sort=False)

    expected = pd.DataFrame(
        [[1.0, 2.0, 3.0]],
        index=pd.Index(["r"], name="x"),
        columns=pd.Index(levels2, name="z"),
    )
    tm.assert_frame_equal(result, expected)


def test_unstack_sort_false_unsorted_with_gaps():
    # Unsorted MI with missing combinations, unstacking non-last level
    # with sort=False.
    index = pd.MultiIndex.from_tuples([("b", 1), ("a", 2), ("b", 2)], names=["x", "y"])
    ser = pd.Series([10, 20, 30], index=index)
    result = ser.unstack(level=0, sort=False)
    expected = pd.DataFrame(
        {"b": [10.0, 30.0], "a": [np.nan, 20.0]},
        index=pd.Index([1, 2], name="y"),
        columns=pd.Index(["b", "a"], name="x"),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("frame", [False, True])
@pytest.mark.parametrize("dtype", ["int64", "Int64", "int64[pyarrow]"])
def test_unstack_sort_false_multiple_remaining_levels(frame, dtype):
    # GH#62816 With two or more levels left over, the result rows
    #  follow first appearance, but the values were laid out in lexicographic
    #  order of the remaining codes, so they landed under the wrong labels.
    #  The extension dtypes go through BlockManager.unstack instead of
    #  _Unstacker.get_result, which consumes the same machinery differently.
    if dtype == "int64[pyarrow]":
        pytest.importorskip("pyarrow")
    index = pd.MultiIndex.from_tuples(
        [(2, "a", 9), (1, "c", 9), (2, "c", 9)], names=["x", "y", "z"]
    )
    obj = pd.Series([10, 20, 30], index=index, dtype=dtype)
    expected_index = pd.MultiIndex.from_tuples(
        [(2, "a"), (1, "c"), (2, "c")], names=["x", "y"]
    )
    if frame:
        obj = obj.to_frame("val")
        expected_columns = pd.MultiIndex.from_tuples([("val", 9)], names=[None, "z"])
    else:
        expected_columns = pd.Index([9], name="z")

    result = obj.unstack(level=2, sort=False)

    expected = pd.DataFrame(
        [[10], [20], [30]],
        index=expected_index,
        columns=expected_columns,
        dtype=dtype,
    )
    tm.assert_frame_equal(result, expected)


def test_unstack_sort_false_multiple_remaining_levels_with_gaps():
    # GH#62816 As above, but with missing combinations so the values go through
    #  the masked fill path rather than the plain reshape.
    index = pd.MultiIndex.from_tuples(
        [(2, "a", 9), (1, "c", 8), (2, "c", 9), (1, "c", 9)], names=["x", "y", "z"]
    )
    ser = pd.Series([10.0, 20.0, 30.0, 40.0], index=index)

    result = ser.unstack(level=2, sort=False)

    expected = pd.DataFrame(
        [[10.0, np.nan], [40.0, 20.0], [30.0, np.nan]],
        index=pd.MultiIndex.from_tuples(
            [(2, "a"), (1, "c"), (2, "c")], names=["x", "y"]
        ),
        columns=pd.Index([9, 8], name="z"),
    )
    tm.assert_frame_equal(result, expected)


def test_unstack_sort_false_nan_in_unstacked_level_one_remaining_level():
    # GH#62816 A single remaining level is enough to misplace values once the
    #  unstacked level holds NaN: the sort indexer sized that level from its
    #  length while renumbering its codes, so the NaN column collided with the
    #  next row. Distinct mechanism from the >=2-remaining-levels case.
    index = pd.MultiIndex.from_tuples(
        [("r0", np.nan), ("r1", np.nan), ("r0", "u0")], names=["r", "u"]
    )
    ser = pd.Series([1.0, 2.0, 3.0], index=index)

    result = ser.unstack(sort=False)

    expected = pd.DataFrame(
        [[1.0, 3.0], [2.0, np.nan]],
        index=pd.Index(["r0", "r1"], name="r"),
        columns=pd.Index([np.nan, "u0"], name="u"),
    )
    tm.assert_frame_equal(result, expected)


def test_unstack_sort_false_does_not_collapse_rows():
    # GH#62816 Distinct index combinations were merged into a single result
    #  row, silently dropping data rather than only mislabelling it.
    index = pd.MultiIndex.from_tuples([(np.nan, np.nan, np.nan), ("a0", "b0", np.nan)])
    ser = pd.Series([1.0, 2.0], index=index)

    result = ser.unstack(0, sort=False)

    expected = pd.DataFrame(
        [[1.0, np.nan], [np.nan, 2.0]],
        index=pd.MultiIndex.from_tuples([(np.nan, np.nan), ("b0", np.nan)]),
        columns=pd.Index([np.nan, "a0"]),
    )
    tm.assert_frame_equal(result, expected)


def test_unstack_multiple_sort_false_multiple_remaining_levels():
    # GH#62816 _unstack_multiple routes through the same _Unstacker, so
    #  unstacking several levels at once and leaving two or more behind hit
    #  the same misplacement.
    index = pd.MultiIndex.from_tuples(
        [(2, "a", 9, "p"), (1, "c", 9, "p"), (2, "c", 9, "p")],
        names=["x", "y", "z", "w"],
    )
    ser = pd.Series([10.0, 20.0, 30.0], index=index)

    result = ser.unstack(["z", "w"], sort=False)

    expected = pd.DataFrame(
        [[10.0], [20.0], [30.0]],
        index=pd.MultiIndex.from_tuples(
            [(2, "a"), (1, "c"), (2, "c")], names=["x", "y"]
        ),
        columns=pd.MultiIndex.from_tuples([(9, "p")], names=["z", "w"]),
    )
    tm.assert_frame_equal(result, expected)


def test_unstack_monotonic_values_unsorted_codes():
    # GH#65107 An MI whose tuple *values* are monotonic but whose codes are
    #  unsorted (here level 0 has unsorted levels ['b', 'a']) must still be
    #  reordered before reshaping.  Previously the identity-indexer fast path
    #  keyed off index.is_monotonic_increasing, which reflects values not
    #  codes, so it skipped the take and placed values under the wrong labels.
    index = pd.MultiIndex(
        levels=[["b", "a"], [1, 2]], codes=[[1, 1, 0, 0], [0, 1, 0, 1]]
    )
    # tuples are ("a", 1), ("a", 2), ("b", 1), ("b", 2)
    ser = pd.Series([10, 20, 30, 40], index=index)
    result = ser.unstack()
    expected = pd.DataFrame(
        {1: [30, 10], 2: [40, 20]},
        index=pd.Index(["b", "a"]),
        columns=pd.Index([1, 2]),
    )
    tm.assert_frame_equal(result, expected)
    # ("a", 1) -> 10 must land under row "a", not row "b"
    assert result.loc["a", 1] == 10


@pytest.mark.parametrize("sort", [True, False])
@pytest.mark.parametrize("dtype", ["int64", "Int64", "mixed"])
@pytest.mark.parametrize(
    "level, level_codes",
    [(["x", np.nan], [0, -1]), ([np.nan, "x"], [1, -1])],
    ids=["unused-last", "unused-first"],
)
def test_unstack_level_with_unused_entry(sort, dtype, level, level_codes):
    # GH#68588 remove_unused_levels returns the index unpruned when a level holds
    #  NaN as a value (GH#37510), so the unstacked level can keep a value no row
    #  uses. That entry used to get a column of its own, duplicating the NaN
    #  column under sort=True and leaving the blocks out of step with the columns
    #  under sort=False.
    index = pd.MultiIndex(
        levels=[["a", "b"], level], codes=[[0, 1], level_codes], names=["i", "j"]
    )
    if dtype == "mixed":
        # two numpy blocks: the one shape that used to corrupt silently rather
        #  than raise, so the to_numpy check below has something to catch
        df = pd.DataFrame({"A": [1, 2], "B": [3.0, 4.0]}, index=index)
    else:
        df = pd.DataFrame({"A": [1, 2], "B": [3, 4]}, index=index, dtype=dtype)

    result = df.unstack("j", sort=sort)

    if sort:
        # the unused entry stays in the level, but no code points at it
        col_level, x_pos = level, level.index("x")
        codes = [-1, x_pos, -1, x_pos]
        values = [[np.nan, 1.0, np.nan, 3.0], [2.0, np.nan, 4.0, np.nan]]
    else:
        # values are in order of first appearance, with the unused entry last
        col_level = ["x", np.nan]
        codes = [0, -1, 0, -1]
        values = [[1.0, np.nan, 3.0, np.nan], [np.nan, 2.0, np.nan, 4.0]]
    expected = pd.DataFrame(
        values,
        index=pd.Index(["a", "b"], name="i"),
        columns=pd.MultiIndex(
            levels=[["A", "B"], col_level],
            codes=[[0, 0, 1, 1], codes],
            names=[None, "j"],
        ),
    )
    if dtype == "Int64":
        # an EA column keeps its dtype, and unstacks through ExtensionBlock
        expected = expected.astype(dtype)
    tm.assert_frame_equal(result, expected)
    # assert_frame_equal reads the columns one at a time, so it does not notice
    #  blocks that are wider than the placement they were given
    tm.assert_numpy_array_equal(result.to_numpy(), expected.to_numpy())


@pytest.mark.parametrize("sort", [True, False])
def test_unstack_unused_entry_from_nan_in_other_level(sort):
    # GH#68588 The NaN that stops remove_unused_levels can sit in a different
    #  level, leaving the unstacked level holding an ordinary unused value.
    index = pd.MultiIndex(
        levels=[["x", np.nan], ["a", "b", "c"]],
        codes=[[0, -1, 0], [0, 1, 1]],
        names=["i", "j"],
    )
    ser = pd.Series([1.0, 2.0, 3.0], index=index)

    result = ser.unstack("j", sort=sort)

    order = [np.nan, "x"] if sort else ["x", np.nan]
    expected = pd.DataFrame(
        [[np.nan, 2.0], [1.0, 3.0]] if sort else [[1.0, 3.0], [np.nan, 2.0]],
        index=pd.Index(order, name="i"),
        columns=pd.Index(["a", "b"], name="j"),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype", ["float64", "Int64"])
@pytest.mark.parametrize(
    "level_codes, labels, values",
    [
        ([2, 0, 2, 0], ["z", "x"], [[1, 2], [3, 4]]),
        ([2, -1, 2, 0], ["z", np.nan, "x"], [[1, 2, None], [3, None, 4]]),
    ],
)
def test_unstack_sort_false_unused_level_value(dtype, level_codes, labels, values):
    # GH#66673 a level value that no row uses shifted the column labels of a
    #  DataFrame (or EA-backed Series) unstacked with sort=False
    index = pd.MultiIndex(
        levels=[["a", "b"], ["x", "y", "z"]],
        codes=[[0, 0, 1, 1], level_codes],
        names=["r", "c"],
    )
    df = pd.DataFrame({"v": [1, 2, 3, 4]}, index=index, dtype=dtype)

    result = df.unstack(sort=False)

    expected = pd.DataFrame(
        values,
        index=pd.Index(["a", "b"], name="r"),
        columns=pd.MultiIndex.from_product([["v"], labels], names=[None, "c"]),
        dtype=dtype,
    )
    tm.assert_frame_equal(result, expected)

    result = df["v"].unstack(sort=False)
    tm.assert_frame_equal(result, expected["v"])


@pytest.mark.parametrize("dtype", ["complex64", "complex128"])
@pytest.mark.parametrize(
    "fill_value, expected_fill", [(None, complex("nan")), (1j, 1j)]
)
def test_unstack_complex_missing_cells(dtype, fill_value, expected_fill):
    # GH#25221
    index = pd.MultiIndex.from_tuples([("a", "x"), ("a", "y"), ("b", "x")])
    ser = pd.Series([1 + 2j, 3 + 4j, 5 + 6j], index=index, dtype=dtype)
    expected = pd.DataFrame(
        {"x": [1 + 2j, 5 + 6j], "y": [3 + 4j, expected_fill]},
        index=["a", "b"],
        dtype=dtype,
    )

    result = ser.unstack(fill_value=fill_value)
    tm.assert_frame_equal(result, expected)

    # with a second dtype, each block is unstacked separately
    other = pd.Series([1.5, 2.5, 3.5], index=index, dtype=object)
    df = pd.DataFrame({"val": ser, "other": other})
    result = df.unstack(fill_value=fill_value)["val"]
    tm.assert_frame_equal(result, expected)


def test_unstack_complex_empty():
    # GH#25221
    index = pd.MultiIndex.from_arrays([[], []])
    result = pd.Series([], index=index, dtype="complex128").unstack()
    assert result.shape == (0, 0)


def test_unstack_real_with_complex_fill_value():
    # GH#25221
    index = pd.MultiIndex.from_tuples([("a", "x"), ("a", "y"), ("b", "x")])
    ser = pd.Series([1.0, 2.0, 3.0], index=index)
    with tm.assert_produces_warning(Pandas4Warning, match="Using a fill_value"):
        result = ser.unstack(fill_value=1j)
    expected = pd.DataFrame(
        {"x": [1 + 0j, 3 + 0j], "y": [2 + 0j, 1j]}, index=["a", "b"], dtype="complex128"
    )
    tm.assert_frame_equal(result, expected)


def test_unstack_fill_frame_object():
    # GH12815 Test unstacking with object.
    data = pd.Series(["a", "b", "c", "a"], dtype="object")
    data.index = pd.MultiIndex.from_tuples(
        [("x", "a"), ("x", "b"), ("y", "b"), ("z", "a")]
    )

    # By default missing values will be NaN
    result = data.unstack()
    expected = pd.DataFrame(
        {"a": ["a", np.nan, "a"], "b": ["b", "c", np.nan]},
        index=list("xyz"),
        dtype=object,
    )
    tm.assert_frame_equal(result, expected)

    # Fill with any value replaces missing values as expected
    result = data.unstack(fill_value="d")
    expected = pd.DataFrame(
        {"a": ["a", "d", "a"], "b": ["b", "c", "d"]}, index=list("xyz"), dtype=object
    )
    tm.assert_frame_equal(result, expected)


def test_unstack_timezone_aware_values():
    # GH 18338
    df = pd.DataFrame(
        {
            "timestamp": [pd.Timestamp("2017-08-27 01:00:00.709949+0000", tz="UTC")],
            "a": ["a"],
            "b": ["b"],
            "c": ["c"],
        },
        columns=["timestamp", "a", "b", "c"],
    )
    result = df.set_index(["a", "b"]).unstack()
    expected = pd.DataFrame(
        [[pd.Timestamp("2017-08-27 01:00:00.709949+0000", tz="UTC"), "c"]],
        index=pd.Index(["a"], name="a"),
        columns=pd.MultiIndex(
            levels=[["timestamp", "c"], ["b"]],
            codes=[[0, 1], [0, 0]],
            names=[None, "b"],
        ),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.filterwarnings("ignore:The previous implementation of stack is deprecated")
def test_stack_timezone_aware_values(future_stack):
    # GH 19420
    ts = pd.date_range(
        freq="D", start="20180101", end="20180103", tz="America/New_York"
    )
    df = pd.DataFrame({"A": ts}, index=["a", "b", "c"])
    result = df.stack(future_stack=future_stack)
    expected = pd.Series(
        ts,
        index=pd.MultiIndex(
            levels=[["a", "b", "c"], ["A"]], codes=[[0, 1, 2], [0, 0, 0]]
        ),
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.filterwarnings("ignore:The previous implementation of stack is deprecated")
@pytest.mark.parametrize("dropna", [True, False, lib.no_default])
def test_stack_empty_frame(dropna, future_stack):
    # GH 36113
    levels = [pd.RangeIndex(0), pd.RangeIndex(0)]
    expected = pd.Series(
        dtype=np.float64, index=pd.MultiIndex(levels=levels, codes=[[], []])
    )
    if future_stack and dropna is not lib.no_default:
        with pytest.raises(ValueError, match="dropna must be unspecified"):
            pd.DataFrame(dtype=np.float64).stack(
                dropna=dropna, future_stack=future_stack
            )
    else:
        result = pd.DataFrame(dtype=np.float64).stack(
            dropna=dropna, future_stack=future_stack
        )
        tm.assert_series_equal(result, expected)


@pytest.mark.filterwarnings("ignore:The previous implementation of stack is deprecated")
@pytest.mark.parametrize("dropna", [True, False, lib.no_default])
def test_stack_empty_level(dropna, future_stack, int_frame):
    # GH 60740
    if future_stack and dropna is not lib.no_default:
        with pytest.raises(ValueError, match="dropna must be unspecified"):
            pd.DataFrame(dtype=np.int64).stack(dropna=dropna, future_stack=future_stack)
    else:
        expected = int_frame
        result = int_frame.copy().stack(
            level=[], dropna=dropna, future_stack=future_stack
        )
        tm.assert_frame_equal(result, expected)

        expected = pd.DataFrame()
        result = pd.DataFrame().stack(
            level=[], dropna=dropna, future_stack=future_stack
        )
        tm.assert_frame_equal(result, expected)


@pytest.mark.filterwarnings("ignore:The previous implementation of stack is deprecated")
@pytest.mark.parametrize("dropna", [True, False, lib.no_default])
@pytest.mark.parametrize("fill_value", [None, 0])
def test_stack_unstack_empty_frame(dropna, fill_value, future_stack):
    # GH 36113
    if future_stack and dropna is not lib.no_default:
        with pytest.raises(ValueError, match="dropna must be unspecified"):
            pd.DataFrame(dtype=np.int64).stack(
                dropna=dropna, future_stack=future_stack
            ).unstack(fill_value=fill_value)
    else:
        result = (
            pd.DataFrame(dtype=np.int64)
            .stack(dropna=dropna, future_stack=future_stack)
            .unstack(fill_value=fill_value)
        )
        expected = pd.DataFrame(dtype=np.int64)
        tm.assert_frame_equal(result, expected)


def test_unstack_single_index_series():
    # GH 36113
    msg = r"index must be a MultiIndex to unstack.*"
    with pytest.raises(ValueError, match=msg):
        pd.Series(dtype=np.int64).unstack()


@pytest.mark.parametrize("level", [1, 5, -2, [5]])
def test_unstack_flat_index_invalid_integer_level_raises(level):
    # GH#73217
    df = pd.DataFrame({"v": [1, 2]})
    with pytest.raises(IndexError, match="Too many levels: Index has only 1 level"):
        df.unstack(level)


@pytest.mark.parametrize("level", [0, -1, 5])
def test_unstack_flat_index_valid_integer_level(level):
    # GH#73217 - 5 is the name of the level, not its position
    df = pd.DataFrame({"v": [1, 2]}, index=pd.Index([0, 1], name=5))
    result = df.unstack(level)
    expected = pd.Series(
        [1, 2], index=pd.MultiIndex.from_product([["v"], [0, 1]], names=[None, 5])
    )
    tm.assert_series_equal(result, expected)


def test_unstacking_multi_index_df():
    # see gh-30740
    df = pd.DataFrame(
        {
            "name": ["Alice", "Bob"],
            "score": [9.5, 8],
            "employed": [False, True],
            "kids": [0, 0],
            "gender": ["female", "male"],
        }
    )
    df = df.set_index(["name", "employed", "kids", "gender"])
    df = df.unstack(["gender"], fill_value=0)
    expected = df.unstack("employed", fill_value=0).unstack("kids", fill_value=0)
    result = df.unstack(["employed", "kids"], fill_value=0)
    expected = pd.DataFrame(
        [[9.5, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 8.0]],
        index=pd.Index(["Alice", "Bob"], name="name"),
        columns=pd.MultiIndex.from_tuples(
            [
                ("score", "female", False, 0),
                ("score", "female", True, 0),
                ("score", "male", False, 0),
                ("score", "male", True, 0),
            ],
            names=[None, "gender", "employed", "kids"],
        ),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.filterwarnings("ignore:The previous implementation of stack is deprecated")
def test_stack_positional_level_duplicate_column_names(future_stack):
    # https://github.com/pandas-dev/pandas/issues/36353
    columns = pd.MultiIndex.from_product([("x", "y"), ("y", "z")], names=["a", "a"])
    df = pd.DataFrame([[1, 1, 1, 1]], columns=columns)
    result = df.stack(0, future_stack=future_stack)

    new_columns = pd.Index(["y", "z"], name="a")
    new_index = pd.MultiIndex(
        levels=[range(1), ["x", "y"]], codes=[[0, 0], [0, 1]], names=[None, "a"]
    )
    expected = pd.DataFrame([[1, 1], [1, 1]], index=new_index, columns=new_columns)

    tm.assert_frame_equal(result, expected)


def test_unstack_non_slice_like_blocks():
    # Case where the mgr_locs of a DataFrame's underlying blocks are not slice-like

    mi = pd.MultiIndex.from_product([range(5), ["A", "B", "C"]])
    df = pd.DataFrame(
        {
            0: np.random.default_rng(2).standard_normal(15),
            1: np.random.default_rng(2).standard_normal(15).astype(np.int64),
            2: np.random.default_rng(2).standard_normal(15),
            3: np.random.default_rng(2).standard_normal(15),
        },
        index=mi,
    )
    assert any(not x.mgr_locs.is_slice_like for x in df._mgr.blocks)

    res = df.unstack()

    expected = pd.concat([df[n].unstack() for n in range(4)], keys=range(4), axis=1)
    tm.assert_frame_equal(res, expected)


@pytest.mark.filterwarnings("ignore:The previous implementation of stack is deprecated")
def test_stack_sort_false(future_stack):
    # GH 15105
    data = [[1, 2, 3.0, 4.0], [2, 3, 4.0, 5.0], [3, 4, np.nan, np.nan]]
    df = pd.DataFrame(
        data,
        columns=pd.MultiIndex(
            levels=[["B", "A"], ["x", "y"]], codes=[[0, 0, 1, 1], [0, 1, 0, 1]]
        ),
    )
    kwargs = {} if future_stack else {"sort": False}
    result = df.stack(level=0, future_stack=future_stack, **kwargs)
    if future_stack:
        expected = pd.DataFrame(
            {
                "x": [1.0, 3.0, 2.0, 4.0, 3.0, np.nan],
                "y": [2.0, 4.0, 3.0, 5.0, 4.0, np.nan],
            },
            index=pd.MultiIndex.from_arrays(
                [[0, 0, 1, 1, 2, 2], ["B", "A", "B", "A", "B", "A"]]
            ),
        )
    else:
        expected = pd.DataFrame(
            {"x": [1.0, 3.0, 2.0, 4.0, 3.0], "y": [2.0, 4.0, 3.0, 5.0, 4.0]},
            index=pd.MultiIndex.from_arrays(
                [[0, 0, 1, 1, 2], ["B", "A", "B", "A", "B"]]
            ),
        )
    tm.assert_frame_equal(result, expected)

    # Codes sorted in this call
    df = pd.DataFrame(
        data,
        columns=pd.MultiIndex.from_arrays([["B", "B", "A", "A"], ["x", "y", "x", "y"]]),
    )
    kwargs = {} if future_stack else {"sort": False}
    result = df.stack(level=0, future_stack=future_stack, **kwargs)
    tm.assert_frame_equal(result, expected)


@pytest.mark.filterwarnings("ignore:The previous implementation of stack is deprecated")
def test_stack_sort_false_multi_level(future_stack):
    # GH 15105
    idx = pd.MultiIndex.from_tuples([("weight", "kg"), ("height", "m")])
    df = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=["cat", "dog"], columns=idx)
    kwargs = {} if future_stack else {"sort": False}
    result = df.stack([0, 1], future_stack=future_stack, **kwargs)
    expected_index = pd.MultiIndex.from_tuples(
        [
            ("cat", "weight", "kg"),
            ("cat", "height", "m"),
            ("dog", "weight", "kg"),
            ("dog", "height", "m"),
        ]
    )
    expected = pd.Series([1.0, 2.0, 3.0, 4.0], index=expected_index)
    tm.assert_series_equal(result, expected)


class TestStackUnstackMultiLevel:
    def test_unstack(self, multiindex_year_month_day_dataframe_random_data):
        # just check that it works for now
        ymd = multiindex_year_month_day_dataframe_random_data

        unstacked = ymd.unstack()
        unstacked.unstack()

        # test that ints work
        ymd.astype(int).unstack()

        # test that int32 work
        ymd.astype(np.int32).unstack()

    @pytest.mark.parametrize(
        "result_rows,result_columns,index_product,expected_row",
        [
            (
                [[1, 1, None, None, 30.0, None], [2, 2, None, None, 30.0, None]],
                ["ix1", "ix2", "col1", "col2", "col3", "col4"],
                2,
                [None, None, 30.0, None],
            ),
            (
                [[1, 1, None, None, 30.0], [2, 2, None, None, 30.0]],
                ["ix1", "ix2", "col1", "col2", "col3"],
                2,
                [None, None, 30.0],
            ),
            (
                [[1, 1, None, None, 30.0], [2, None, None, None, 30.0]],
                ["ix1", "ix2", "col1", "col2", "col3"],
                None,
                [None, None, 30.0],
            ),
        ],
    )
    def test_unstack_partial(
        self, result_rows, result_columns, index_product, expected_row
    ):
        # check for regressions on this issue:
        # https://github.com/pandas-dev/pandas/issues/19351
        # make sure DataFrame.unstack() works when its run on a subset of the DataFrame
        # and the Index levels contain values that are not present in the subset
        result = pd.DataFrame(result_rows, columns=result_columns).set_index(
            ["ix1", "ix2"]
        )
        result = result.iloc[1:2].unstack("ix2")
        expected = pd.DataFrame(
            [expected_row],
            columns=pd.MultiIndex.from_product(
                [result_columns[2:], [index_product]], names=[None, "ix2"]
            ),
            index=pd.Index([2], name="ix1"),
        )
        tm.assert_frame_equal(result, expected)

    def test_unstack_multiple_no_empty_columns(self):
        index = pd.MultiIndex.from_tuples(
            [(0, "foo", 0), (0, "bar", 0), (1, "baz", 1), (1, "qux", 1)]
        )

        s = pd.Series(np.random.default_rng(2).standard_normal(4), index=index)

        unstacked = s.unstack([1, 2])
        expected = unstacked.dropna(axis=1, how="all")
        tm.assert_frame_equal(unstacked, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack(self, multiindex_year_month_day_dataframe_random_data, future_stack):
        ymd = multiindex_year_month_day_dataframe_random_data

        # regular roundtrip
        unstacked = ymd.unstack()
        restacked = unstacked.stack(future_stack=future_stack)
        if future_stack:
            # NA values in unstacked persist to restacked in version 3
            restacked = restacked.dropna(how="all")
        tm.assert_frame_equal(restacked, ymd)

        unlexsorted = ymd.sort_index(level=2)

        unstacked = unlexsorted.unstack(2)
        restacked = unstacked.stack(future_stack=future_stack)
        if future_stack:
            # NA values in unstacked persist to restacked in version 3
            restacked = restacked.dropna(how="all")
        tm.assert_frame_equal(restacked.sort_index(level=0), ymd)

        unlexsorted = unlexsorted[::-1]
        unstacked = unlexsorted.unstack(1)
        restacked = unstacked.stack(future_stack=future_stack).swaplevel(1, 2)
        if future_stack:
            # NA values in unstacked persist to restacked in version 3
            restacked = restacked.dropna(how="all")
        tm.assert_frame_equal(restacked.sort_index(level=0), ymd)

        unlexsorted = unlexsorted.swaplevel(0, 1)
        unstacked = unlexsorted.unstack(0).swaplevel(0, 1, axis=1)
        restacked = unstacked.stack(0, future_stack=future_stack).swaplevel(1, 2)
        if future_stack:
            # NA values in unstacked persist to restacked in version 3
            restacked = restacked.dropna(how="all")
        tm.assert_frame_equal(restacked.sort_index(level=0), ymd)

        # columns unsorted
        unstacked = ymd.unstack()
        restacked = unstacked.stack(future_stack=future_stack)
        if future_stack:
            # NA values in unstacked persist to restacked in version 3
            restacked = restacked.dropna(how="all")
        tm.assert_frame_equal(restacked, ymd)

        # more than 2 levels in the columns
        unstacked = ymd.unstack(1).unstack(1)

        result = unstacked.stack(1, future_stack=future_stack)
        expected = ymd.unstack()
        tm.assert_frame_equal(result, expected)

        result = unstacked.stack(2, future_stack=future_stack)
        expected = ymd.unstack(1)
        tm.assert_frame_equal(result, expected)

        result = unstacked.stack(0, future_stack=future_stack)
        expected = ymd.stack(future_stack=future_stack).unstack(1).unstack(1)
        tm.assert_frame_equal(result, expected)

        # not all levels present in each echelon
        unstacked = ymd.unstack(2).loc[:, ::3]
        stacked = unstacked.stack(future_stack=future_stack).stack(
            future_stack=future_stack
        )
        ymd_stacked = ymd.stack(future_stack=future_stack)
        if future_stack:
            # NA values in unstacked persist to restacked in version 3
            stacked = stacked.dropna(how="all")
            ymd_stacked = ymd_stacked.dropna(how="all")
        tm.assert_series_equal(stacked, ymd_stacked.reindex(stacked.index))

        # stack with negative number
        result = ymd.unstack(0).stack(-2, future_stack=future_stack)
        expected = ymd.unstack(0).stack(0, future_stack=future_stack)
        tm.assert_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    @pytest.mark.parametrize(
        "idx, exp_idx",
        [
            [
                list("abab"),
                pd.MultiIndex(
                    levels=[["a", "b"], ["1st", "2nd"]],
                    codes=[np.tile(np.arange(2).repeat(3), 2), np.tile([0, 1, 0], 4)],
                ),
            ],
            [
                pd.MultiIndex.from_tuples((("a", 2), ("b", 1), ("a", 1), ("b", 2))),
                pd.MultiIndex(
                    levels=[["a", "b"], [1, 2], ["1st", "2nd"]],
                    codes=[
                        np.tile(np.arange(2).repeat(3), 2),
                        np.repeat([1, 0, 1], [3, 6, 3]),
                        np.tile([0, 1, 0], 4),
                    ],
                ),
            ],
        ],
    )
    def test_stack_duplicate_index(self, idx, exp_idx, future_stack):
        # GH10417
        df = pd.DataFrame(
            np.arange(12).reshape(4, 3),
            index=idx,
            columns=["1st", "2nd", "1st"],
        )
        if future_stack:
            msg = "Columns with duplicate values are not supported in stack"
            with pytest.raises(ValueError, match=msg):
                df.stack(future_stack=future_stack)
        else:
            result = df.stack(future_stack=future_stack)
            expected = pd.Series(np.arange(12), index=exp_idx)
            tm.assert_series_equal(result, expected)
            assert result.index.is_unique is False
            li, ri = result.index, expected.index
            tm.assert_index_equal(li, ri)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_unstack_odd_failure(self, future_stack):
        mi = pd.MultiIndex.from_arrays(
            [
                ["Fri"] * 4 + ["Sat"] * 2 + ["Sun"] * 2 + ["Thu"] * 3,
                ["Dinner"] * 2 + ["Lunch"] * 2 + ["Dinner"] * 5 + ["Lunch"] * 2,
                ["No", "Yes"] * 4 + ["No", "No", "Yes"],
            ],
            names=["day", "time", "smoker"],
        )
        df = pd.DataFrame(
            {
                "sum": np.arange(11, dtype="float64"),
                "len": np.arange(11, dtype="float64"),
            },
            index=mi,
        )
        # it works, #2100
        result = df.unstack(2)

        recons = result.stack(future_stack=future_stack)
        if future_stack:
            # NA values in unstacked persist to restacked in version 3
            recons = recons.dropna(how="all")
        tm.assert_frame_equal(recons, df)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_mixed_dtype(self, multiindex_dataframe_random_data, future_stack):
        frame = multiindex_dataframe_random_data

        df = frame.T
        df["foo", "four"] = "foo"
        df = df.sort_index(level=1, axis=1)

        stacked = df.stack(future_stack=future_stack)
        result = df["foo"].stack(future_stack=future_stack).sort_index()
        tm.assert_series_equal(stacked["foo"], result, check_names=False)
        assert result.name is None
        assert stacked["bar"].dtype == np.float64

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_unstack_bug(self, future_stack):
        df = pd.DataFrame(
            {
                "state": ["naive", "naive", "naive", "active", "active", "active"],
                "exp": ["a", "b", "b", "b", "a", "a"],
                "barcode": [1, 2, 3, 4, 1, 3],
                "v": ["hi", "hi", "bye", "bye", "bye", "peace"],
                "extra": np.arange(6.0),
            }
        )

        result = df.groupby(["state", "exp", "barcode", "v"]).apply(len)
        unstacked = result.unstack()
        restacked = unstacked.stack(future_stack=future_stack)
        tm.assert_series_equal(restacked, result.reindex(restacked.index).astype(float))

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_unstack_preserve_names(
        self, multiindex_dataframe_random_data, future_stack
    ):
        frame = multiindex_dataframe_random_data

        unstacked = frame.unstack()
        assert unstacked.index.name == "first"
        assert unstacked.columns.names == ["exp", "second"]

        restacked = unstacked.stack(future_stack=future_stack)
        assert restacked.index.names == frame.index.names

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    @pytest.mark.parametrize("method", ["stack", "unstack"])
    def test_stack_unstack_wrong_level_name(
        self, method, multiindex_dataframe_random_data, future_stack
    ):
        # GH 18303 - wrong level name should raise
        frame = multiindex_dataframe_random_data

        # A DataFrame with flat axes:
        df = frame.loc["foo"]

        kwargs = {"future_stack": future_stack} if method == "stack" else {}
        with pytest.raises(KeyError, match="does not match index name"):
            getattr(df, method)("mistake", **kwargs)

        if method == "unstack":
            # Same on a Series:
            s = df.iloc[:, 0]
            with pytest.raises(KeyError, match="does not match index name"):
                getattr(s, method)("mistake", **kwargs)

    def test_unstack_level_name(self, multiindex_dataframe_random_data):
        frame = multiindex_dataframe_random_data

        result = frame.unstack("second")
        expected = frame.unstack(level=1)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_level_name(self, multiindex_dataframe_random_data, future_stack):
        frame = multiindex_dataframe_random_data

        unstacked = frame.unstack("second")
        result = unstacked.stack("exp", future_stack=future_stack)
        expected = frame.unstack().stack(0, future_stack=future_stack)
        tm.assert_frame_equal(result, expected)

        result = frame.stack("exp", future_stack=future_stack)
        expected = frame.stack(future_stack=future_stack)
        tm.assert_series_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_unstack_multiple(
        self, multiindex_year_month_day_dataframe_random_data, future_stack
    ):
        ymd = multiindex_year_month_day_dataframe_random_data

        unstacked = ymd.unstack(["year", "month"])
        expected = ymd.unstack("year").unstack("month")
        tm.assert_frame_equal(unstacked, expected)
        assert unstacked.columns.names == expected.columns.names

        # series
        s = ymd["A"]
        s_unstacked = s.unstack(["year", "month"])
        tm.assert_frame_equal(s_unstacked, expected["A"])

        restacked = unstacked.stack(["year", "month"], future_stack=future_stack)
        if future_stack:
            # NA values in unstacked persist to restacked in version 3
            restacked = restacked.dropna(how="all")
        restacked = restacked.swaplevel(0, 1).swaplevel(1, 2)
        restacked = restacked.sort_index(level=0)

        tm.assert_frame_equal(restacked, ymd)
        assert restacked.index.names == ymd.index.names

        # GH #451
        unstacked = ymd.unstack([1, 2])
        expected = ymd.unstack(1).unstack(1).dropna(axis=1, how="all")
        tm.assert_frame_equal(unstacked, expected)

        unstacked = ymd.unstack([2, 1])
        expected = ymd.unstack(2).unstack(1).dropna(axis=1, how="all")
        tm.assert_frame_equal(unstacked, expected.loc[:, unstacked.columns])

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_names_and_numbers(
        self, multiindex_year_month_day_dataframe_random_data, future_stack
    ):
        ymd = multiindex_year_month_day_dataframe_random_data

        unstacked = ymd.unstack(["year", "month"])

        # Can't use mixture of names and numbers to stack
        with pytest.raises(ValueError, match="level should contain"):
            unstacked.stack([0, "month"], future_stack=future_stack)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_multiple_out_of_bounds(
        self, multiindex_year_month_day_dataframe_random_data, future_stack
    ):
        # nlevels == 3
        ymd = multiindex_year_month_day_dataframe_random_data

        unstacked = ymd.unstack(["year", "month"])

        with pytest.raises(IndexError, match="Too many levels"):
            unstacked.stack([2, 3], future_stack=future_stack)
        with pytest.raises(IndexError, match="not a valid level number"):
            unstacked.stack([-4, -3], future_stack=future_stack)

    @pytest.mark.parametrize("level", [[0, 0], ["l0", "l0"], [2, -1], [1, -2]])
    def test_stack_duplicate_levels(self, level):
        # GH#66588
        columns = pd.MultiIndex.from_product(
            [["A", "B"], ["c", "d"], ["e", "f"]], names=["l0", "l1", "l2"]
        )
        df = pd.DataFrame(np.arange(8).reshape(1, 8), columns=columns)

        with pytest.raises(ValueError, match="level should not contain duplicate"):
            df.stack(level)

    def test_unstack_period_series(self):
        # GH4342
        idx1 = pd.PeriodIndex(
            ["2013-01", "2013-01", "2013-02", "2013-02", "2013-03", "2013-03"],
            freq="M",
            name="period",
        )
        idx2 = pd.Index(["A", "B"] * 3, name="str")
        value = [1, 2, 3, 4, 5, 6]

        idx = pd.MultiIndex.from_arrays([idx1, idx2])
        s = pd.Series(value, index=idx)

        result1 = s.unstack()
        result2 = s.unstack(level=1)
        result3 = s.unstack(level=0)

        e_idx = pd.PeriodIndex(
            ["2013-01", "2013-02", "2013-03"], freq="M", name="period"
        )
        expected = pd.DataFrame(
            {"A": [1, 3, 5], "B": [2, 4, 6]}, index=e_idx, columns=["A", "B"]
        )
        expected.columns.name = "str"

        tm.assert_frame_equal(result1, expected)
        tm.assert_frame_equal(result2, expected)
        tm.assert_frame_equal(result3, expected.T)

        idx1 = pd.PeriodIndex(
            ["2013-01", "2013-01", "2013-02", "2013-02", "2013-03", "2013-03"],
            freq="M",
            name="period1",
        )

        idx2 = pd.PeriodIndex(
            ["2013-12", "2013-11", "2013-10", "2013-09", "2013-08", "2013-07"],
            freq="M",
            name="period2",
        )
        idx = pd.MultiIndex.from_arrays([idx1, idx2])
        s = pd.Series(value, index=idx)

        result1 = s.unstack()
        result2 = s.unstack(level=1)
        result3 = s.unstack(level=0)

        e_idx = pd.PeriodIndex(
            ["2013-01", "2013-02", "2013-03"], freq="M", name="period1"
        )
        e_cols = pd.PeriodIndex(
            ["2013-07", "2013-08", "2013-09", "2013-10", "2013-11", "2013-12"],
            freq="M",
            name="period2",
        )
        expected = pd.DataFrame(
            [
                [np.nan, np.nan, np.nan, np.nan, 2, 1],
                [np.nan, np.nan, 4, 3, np.nan, np.nan],
                [6, 5, np.nan, np.nan, np.nan, np.nan],
            ],
            index=e_idx,
            columns=e_cols,
        )

        tm.assert_frame_equal(result1, expected)
        tm.assert_frame_equal(result2, expected)
        tm.assert_frame_equal(result3, expected.T)

    def test_unstack_period_frame(self):
        # GH4342
        idx1 = pd.PeriodIndex(
            ["2014-01", "2014-02", "2014-02", "2014-02", "2014-01", "2014-01"],
            freq="M",
            name="period1",
        )
        idx2 = pd.PeriodIndex(
            ["2013-12", "2013-12", "2014-02", "2013-10", "2013-10", "2014-02"],
            freq="M",
            name="period2",
        )
        value = {"A": [1, 2, 3, 4, 5, 6], "B": [6, 5, 4, 3, 2, 1]}
        idx = pd.MultiIndex.from_arrays([idx1, idx2])
        df = pd.DataFrame(value, index=idx)

        result1 = df.unstack()
        result2 = df.unstack(level=1)
        result3 = df.unstack(level=0)

        e_1 = pd.PeriodIndex(["2014-01", "2014-02"], freq="M", name="period1")
        e_2 = pd.PeriodIndex(
            ["2013-10", "2013-12", "2014-02", "2013-10", "2013-12", "2014-02"],
            freq="M",
            name="period2",
        )
        e_cols = pd.MultiIndex.from_arrays(["A A A B B B".split(), e_2])
        expected = pd.DataFrame(
            [[5, 1, 6, 2, 6, 1], [4, 2, 3, 3, 5, 4]], index=e_1, columns=e_cols
        )

        tm.assert_frame_equal(result1, expected)
        tm.assert_frame_equal(result2, expected)

        e_1 = pd.PeriodIndex(
            ["2014-01", "2014-02", "2014-01", "2014-02"], freq="M", name="period1"
        )
        e_2 = pd.PeriodIndex(
            ["2013-10", "2013-12", "2014-02"], freq="M", name="period2"
        )
        e_cols = pd.MultiIndex.from_arrays(["A A B B".split(), e_1])
        expected = pd.DataFrame(
            [[5, 4, 2, 3], [1, 2, 6, 5], [6, 3, 1, 4]], index=e_2, columns=e_cols
        )

        tm.assert_frame_equal(result3, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_multiple_bug(self, future_stack):
        # bug when some uniques are not present in the data GH#3170
        id_col = ([1] * 3) + ([2] * 3)
        name = (["a"] * 3) + (["b"] * 3)
        date = pd.to_datetime(["2013-01-03", "2013-01-04", "2013-01-05"] * 2)
        var1 = np.random.default_rng(2).integers(0, 100, 6)
        df = pd.DataFrame({"ID": id_col, "NAME": name, "DATE": date, "VAR1": var1})

        multi = df.set_index(["DATE", "ID"])
        multi.columns.name = "Params"
        unst = multi.unstack("ID")
        down = unst.resample("W-THU").mean(numeric_only=True)
        rs = down.stack("ID", future_stack=future_stack)
        xp = (
            unst.loc[:, ["VAR1"]]
            .resample("W-THU")
            .mean()
            .stack("ID", future_stack=future_stack)
        )
        xp.columns.name = "Params"
        tm.assert_frame_equal(rs, xp)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_dropna(self, future_stack):
        # GH#3997
        df = pd.DataFrame({"A": ["a1", "a2"], "B": ["b1", "b2"], "C": [1, 1]})
        df = df.set_index(["A", "B"])

        dropna = False if not future_stack else lib.no_default
        stacked = df.unstack().stack(dropna=dropna, future_stack=future_stack)
        assert len(stacked) > len(stacked.dropna())

        if future_stack:
            with pytest.raises(ValueError, match="dropna must be unspecified"):
                df.unstack().stack(dropna=True, future_stack=future_stack)
        else:
            stacked = df.unstack().stack(dropna=True, future_stack=future_stack)
            tm.assert_frame_equal(stacked, stacked.dropna())

    def test_unstack_multiple_hierarchical(self, future_stack):
        df = pd.DataFrame(
            index=pd.MultiIndex.from_arrays(
                [
                    [0, 0, 0, 0, 1, 1, 1, 1],
                    [0, 0, 1, 1, 0, 0, 1, 1],
                    [0, 1, 0, 1, 0, 1, 0, 1],
                ]
            ),
            columns=pd.MultiIndex.from_arrays([[0, 0, 1, 1], [0, 1, 0, 1]]),
        )

        df.index.names = ["a", "b", "c"]
        df.columns.names = ["d", "e"]

        # it works!
        df.unstack(["b", "c"])

    def test_unstack_sparse_keyspace(self):
        # memory problems with naive impl GH#2278
        # Generate Long File & Test Pivot
        NUM_ROWS = 1000

        df = pd.DataFrame(
            {
                "A": np.random.default_rng(2).integers(100, size=NUM_ROWS),
                "B": np.random.default_rng(3).integers(300, size=NUM_ROWS),
                "C": np.random.default_rng(4).integers(-7, 7, size=NUM_ROWS),
                "D": np.random.default_rng(5).integers(-19, 19, size=NUM_ROWS),
                "E": np.random.default_rng(6).integers(3000, size=NUM_ROWS),
                "F": np.random.default_rng(7).standard_normal(NUM_ROWS),
            }
        )

        idf = df.set_index(["A", "B", "C", "D", "E"])

        # it works! is sufficient
        idf.unstack("E")

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_unstack_unobserved_keys(self, future_stack):
        # related to GH#2278 refactoring
        levels = [[0, 1], [0, 1, 2, 3]]
        codes = [[0, 0, 1, 1], [0, 2, 0, 2]]

        index = pd.MultiIndex(levels, codes)

        df = pd.DataFrame(np.random.default_rng(2).standard_normal((4, 2)), index=index)

        result = df.unstack()
        assert len(result.columns) == 4

        recons = result.stack(future_stack=future_stack)
        tm.assert_frame_equal(recons, df)

    def test_unstack_number_of_levels_larger_than_int32_warns(
        self, performance_warning, mock_unstacker
    ):
        # GH#20601
        # GH#26314: Change ValueError to PerformanceWarning
        df = pd.DataFrame(
            np.zeros((2**16, 1)),
            index=pd.MultiIndex.from_arrays([np.arange(2**16), np.arange(2**16)]),
        )
        msg = f"may generate {2**32} cells"
        with tm.assert_produces_warning(performance_warning, match=msg):
            with pytest.raises(Exception, match="Don't compute final result."):
                df.unstack()

    def test_unstack_number_of_levels_larger_than_int32_warns_multi_level(
        self, performance_warning, mock_unstacker
    ):
        # GH#10582 the rows are the observed combinations of the remaining
        #  levels, not the size of the largest of them
        # 16 two-valued levels, so 2**16 combinations, times 2**16 columns
        codes = np.arange(2**16)
        bits = (codes[:, None] >> np.arange(16)) & 1
        index = pd.MultiIndex.from_arrays([*bits.T, codes])
        df = pd.DataFrame(np.zeros((2**16, 1)), index=index)
        msg = f"may generate {2**32} cells"
        with tm.assert_produces_warning(performance_warning, match=msg):
            with pytest.raises(Exception, match="Don't compute final result."):
                df.unstack()

    def test_unstack_number_of_levels_larger_than_int32_warns_nan_column(
        self, performance_warning, mock_unstacker
    ):
        # GH#10582 the NaN in the unstacked level gets a column of its own,
        #  which is what tips this just over the threshold
        rows = np.arange(2**16 - 1)
        columns = (rows % 2**15).astype(float)
        columns[0] = np.nan
        index = pd.MultiIndex.from_arrays([rows, columns])
        df = pd.DataFrame(np.zeros((2**16 - 1, 1)), index=index)
        msg = f"may generate {(2**16 - 1) * (2**15 + 1)} cells"
        with tm.assert_produces_warning(performance_warning, match=msg):
            with pytest.raises(Exception, match="Don't compute final result."):
                df.unstack()

    def test_unstack_number_of_levels_larger_than_int32_warns_nan_row(
        self, performance_warning, mock_unstacker
    ):
        # GH#10582 the NaN in a level that is kept gets a row of its own,
        #  which is what tips this just over the threshold
        columns = np.arange(2**16 - 1)
        rows = (columns % 2**15).astype(float)
        rows[0] = np.nan
        index = pd.MultiIndex.from_arrays([rows, columns])
        df = pd.DataFrame(np.zeros((2**16 - 1, 1)), index=index)
        msg = f"may generate {(2**15 + 1) * (2**16 - 1)} cells"
        with tm.assert_produces_warning(performance_warning, match=msg):
            with pytest.raises(Exception, match="Don't compute final result."):
                df.unstack()

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    @pytest.mark.parametrize(
        "levels",
        list(
            itertools.chain.from_iterable(
                itertools.product(itertools.permutations([0, 1, 2], width), repeat=2)
                for width in [2, 3]
            )
        ),
    )
    @pytest.mark.parametrize("stack_lev", range(2))
    def test_stack_order_with_unsorted_levels(
        self, levels, stack_lev, sort, future_stack
    ):
        # GH#16323
        # deep check for 1-row case
        columns = pd.MultiIndex(levels=levels, codes=[[0, 0, 1, 1], [0, 1, 0, 1]])
        df = pd.DataFrame(columns=columns, data=[range(4)])
        kwargs = {} if future_stack else {"sort": sort}
        df_stacked = df.stack(stack_lev, future_stack=future_stack, **kwargs)
        for row in df.index:
            for col in df.columns:
                expected = df.loc[row, col]
                result_row = row, col[stack_lev]
                result_col = col[1 - stack_lev]
                result = df_stacked.loc[result_row, result_col]
                assert result == expected

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_order_with_unsorted_levels_multi_row(self, future_stack):
        # GH#16323

        # check multi-row case
        mi = pd.MultiIndex(
            levels=[["A", "C", "B"], ["B", "A", "C"]],
            codes=[np.repeat(range(3), 3), np.tile(range(3), 3)],
        )
        df = pd.DataFrame(
            columns=mi, index=range(5), data=np.arange(5 * len(mi)).reshape(5, -1)
        )
        assert all(
            df.loc[row, col]
            == df.stack(0, future_stack=future_stack).loc[(row, col[0]), col[1]]
            for row in df.index
            for col in df.columns
        )

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_order_with_unsorted_levels_multi_row_2(self, future_stack):
        # GH#53636
        levels = ((0, 1), (1, 0))
        stack_lev = 1
        columns = pd.MultiIndex(levels=levels, codes=[[0, 0, 1, 1], [0, 1, 0, 1]])
        df = pd.DataFrame(columns=columns, data=[range(4)], index=[1, 0, 2, 3])
        kwargs = {} if future_stack else {"sort": True}
        result = df.stack(stack_lev, future_stack=future_stack, **kwargs)
        expected_index = pd.MultiIndex(
            levels=[[0, 1, 2, 3], [0, 1]],
            codes=[[1, 1, 0, 0, 2, 2, 3, 3], [1, 0, 1, 0, 1, 0, 1, 0]],
        )
        expected = pd.DataFrame(
            {
                0: [0, 1, 0, 1, 0, 1, 0, 1],
                1: [2, 3, 2, 3, 2, 3, 2, 3],
            },
            index=expected_index,
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_unstack_unordered_multiindex(self, future_stack):
        # GH# 18265
        values = np.arange(5)
        data = np.vstack(
            [
                [f"b{x}" for x in values],  # b0, b1, ..
                [f"a{x}" for x in values],  # a0, a1, ..
            ]
        )
        df = pd.DataFrame(data.T, columns=["b", "a"])
        df.columns.name = "first"
        second_level_dict = {"x": df}
        multi_level_df = pd.concat(second_level_dict, axis=1)
        multi_level_df.columns.names = ["second", "first"]
        df = multi_level_df.reindex(sorted(multi_level_df.columns), axis=1)
        result = df.stack(["first", "second"], future_stack=future_stack).unstack(
            ["first", "second"]
        )
        expected = pd.DataFrame(
            [["a0", "b0"], ["a1", "b1"], ["a2", "b2"], ["a3", "b3"], ["a4", "b4"]],
            index=range(5),
            columns=pd.MultiIndex.from_tuples(
                [("a", "x"), ("b", "x")], names=["first", "second"]
            ),
        )
        if future_stack:
            # stack keeps the "first" level as ["b", "a"], and unstack sorts by
            #  the codes of the level
            expected = expected.iloc[:, ::-1]
        tm.assert_frame_equal(result, expected)

    def test_unstack_preserve_types(
        self, multiindex_year_month_day_dataframe_random_data, using_infer_string
    ):
        # GH#403
        ymd = multiindex_year_month_day_dataframe_random_data
        ymd["E"] = "foo"
        ymd["F"] = 2

        unstacked = ymd.unstack("month")
        assert unstacked["A", 1].dtype == np.float64
        assert (
            unstacked["E", 1].dtype == np.object_
            if not using_infer_string
            else "string"
        )
        assert unstacked["F", 1].dtype == np.float64

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_unstack_group_index_overflow(self, future_stack):
        codes = np.tile(np.arange(500), 2)
        level = np.arange(500)

        index = pd.MultiIndex(
            levels=[level] * 8 + [[0, 1]],
            codes=[codes] * 8 + [np.arange(2).repeat(500)],
        )

        s = pd.Series(np.arange(1000), index=index)
        result = s.unstack()
        assert result.shape == (500, 2)

        # test roundtrip
        stacked = result.stack(future_stack=future_stack)
        tm.assert_series_equal(s, stacked.reindex(s.index))

        # put it at beginning
        index = pd.MultiIndex(
            levels=[[0, 1]] + [level] * 8,
            codes=[np.arange(2).repeat(500)] + [codes] * 8,
        )

        s = pd.Series(np.arange(1000), index=index)
        result = s.unstack(0)
        assert result.shape == (500, 2)

        # put it in middle
        index = pd.MultiIndex(
            levels=[level] * 4 + [[0, 1]] + [level] * 4,
            codes=([codes] * 4 + [np.arange(2).repeat(500)] + [codes] * 4),
        )

        s = pd.Series(np.arange(1000), index=index)
        result = s.unstack(4)
        assert result.shape == (500, 2)

    def test_unstack_with_missing_int_cast_to_float(self):
        # https://github.com/pandas-dev/pandas/issues/37115
        df = pd.DataFrame(
            {
                "a": ["A", "A", "B"],
                "b": ["ca", "cb", "cb"],
                "v": [10] * 3,
            }
        ).set_index(["a", "b"])

        # add another int column to get 2 blocks
        df["is_"] = 1
        assert len(df._mgr.blocks) == 2

        result = df.unstack("b")
        result[("is_", "ca")] = result[("is_", "ca")].fillna(0)

        expected = pd.DataFrame(
            [[10.0, 10.0, 1.0, 1.0], [np.nan, 10.0, 0.0, 1.0]],
            index=pd.Index(["A", "B"], name="a"),
            columns=pd.MultiIndex.from_tuples(
                [("v", "ca"), ("v", "cb"), ("is_", "ca"), ("is_", "cb")],
                names=[None, "b"],
            ),
        )
        tm.assert_frame_equal(result, expected)

    def test_unstack_with_level_has_nan(self):
        # GH 37510
        df1 = pd.DataFrame(
            {
                "L1": [1, 2, 3, 4],
                "L2": [3, 4, 1, 2],
                "L3": [1, 1, 1, 1],
                "x": [1, 2, 3, 4],
            }
        )
        df1 = df1.set_index(["L1", "L2", "L3"])
        new_levels = ["n1", "n2", "n3", None]
        df1.index = df1.index.set_levels(levels=new_levels, level="L1")
        df1.index = df1.index.set_levels(levels=new_levels, level="L2")

        result = df1.unstack("L3")[("x", 1)].sort_index().index
        expected = pd.MultiIndex(
            levels=[["n1", "n2", "n3", None], ["n1", "n2", "n3", None]],
            codes=[[0, 1, 2, 3], [2, 3, 0, 1]],
            names=["L1", "L2"],
        )

        tm.assert_index_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_nan_in_multiindex_columns(self, future_stack):
        # GH#39481
        df = pd.DataFrame(
            np.zeros([1, 5]),
            columns=pd.MultiIndex.from_tuples(
                [
                    (0, None, None),
                    (0, 2, 0),
                    (0, 2, 1),
                    (0, 3, 0),
                    (0, 3, 1),
                ],
            ),
        )
        result = df.stack(2, future_stack=future_stack)
        if future_stack:
            index = pd.MultiIndex(
                levels=[[0], [0.0, 1.0]], codes=[[0, 0, 0], [-1, 0, 1]]
            )
            columns = pd.MultiIndex(levels=[[0], [2, 3]], codes=[[0, 0, 0], [-1, 0, 1]])
        else:
            index = pd.Index([(0, None), (0, 0), (0, 1)])
            columns = pd.Index([(0, None), (0, 2), (0, 3)])
        expected = pd.DataFrame(
            [[0.0, np.nan, np.nan], [np.nan, 0.0, 0.0], [np.nan, 0.0, 0.0]],
            index=index,
            columns=columns,
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_multi_level_stack_categorical(self, future_stack):
        # GH 15239
        midx = pd.MultiIndex.from_arrays(
            [
                ["A"] * 2 + ["B"] * 2,
                pd.Categorical(list("abab")),
                pd.Categorical(list("ccdd")),
            ]
        )
        df = pd.DataFrame(np.arange(8).reshape(2, 4), columns=midx)
        result = df.stack([1, 2], future_stack=future_stack)
        if future_stack:
            expected = pd.DataFrame(
                [
                    [0, np.nan],
                    [1, np.nan],
                    [np.nan, 2],
                    [np.nan, 3],
                    [4, np.nan],
                    [5, np.nan],
                    [np.nan, 6],
                    [np.nan, 7],
                ],
                columns=["A", "B"],
                index=pd.MultiIndex.from_arrays(
                    [
                        [0] * 4 + [1] * 4,
                        pd.Categorical(list("abababab")),
                        pd.Categorical(list("ccddccdd")),
                    ]
                ),
            )
        else:
            expected = pd.DataFrame(
                [
                    [0, np.nan],
                    [np.nan, 2],
                    [1, np.nan],
                    [np.nan, 3],
                    [4, np.nan],
                    [np.nan, 6],
                    [5, np.nan],
                    [np.nan, 7],
                ],
                columns=["A", "B"],
                index=pd.MultiIndex.from_arrays(
                    [
                        [0] * 4 + [1] * 4,
                        pd.Categorical(list("aabbaabb")),
                        pd.Categorical(list("cdcdcdcd")),
                    ]
                ),
            )
        tm.assert_frame_equal(result, expected, check_index_type=False)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_nan_level(self, future_stack):
        # GH 9406
        df_nan = pd.DataFrame(
            np.arange(4).reshape(2, 2),
            columns=pd.MultiIndex.from_tuples(
                [("A", np.nan), ("B", "b")], names=["Upper", "Lower"]
            ),
            index=pd.Index([0, 1], name="Num"),
            dtype=np.float64,
        )
        result = df_nan.stack(future_stack=future_stack)
        index = pd.MultiIndex.from_tuples(
            [(0, np.nan), (0, "b"), (1, np.nan), (1, "b")], names=["Num", "Lower"]
        )
        expected = pd.DataFrame(
            [[0.0, np.nan], [np.nan, 1], [2.0, np.nan], [np.nan, 3.0]],
            columns=pd.Index(["A", "B"], name="Upper"),
            index=index,
        )
        tm.assert_frame_equal(result, expected)

    def test_unstack_categorical_columns(self):
        # GH 14018
        idx = pd.MultiIndex.from_product([["A"], [0, 1]])
        df = pd.DataFrame({"cat": pd.Categorical(["a", "b"])}, index=idx)
        result = df.unstack()
        expected = pd.DataFrame(
            {
                0: pd.Categorical(["a"], categories=["a", "b"]),
                1: pd.Categorical(["b"], categories=["a", "b"]),
            },
            index=["A"],
        )
        expected.columns = pd.MultiIndex.from_tuples([("cat", 0), ("cat", 1)])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_unsorted(self, future_stack):
        # GH 16925
        PAE = ["ITA", "FRA"]
        VAR = ["A1", "A2"]
        TYP = ["CRT", "DBT", "NET"]
        MI = pd.MultiIndex.from_product([PAE, VAR, TYP], names=["PAE", "VAR", "TYP"])

        V = list(range(len(MI)))
        DF = pd.DataFrame(data=V, index=MI, columns=["VALUE"])

        DF = DF.unstack(["VAR", "TYP"])
        DF.columns = DF.columns.droplevel(0)
        DF.loc[:, ("A0", "NET")] = 9999

        result = DF.stack(["VAR", "TYP"], future_stack=future_stack).sort_index()
        expected = (
            DF.sort_index(axis=1)
            .stack(["VAR", "TYP"], future_stack=future_stack)
            .sort_index()
        )
        tm.assert_series_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:The previous implementation of stack is deprecated"
    )
    def test_stack_nullable_dtype(self, future_stack):
        # GH#43561
        columns = pd.MultiIndex.from_product(
            [["54511", "54515"], ["r", "t_mean"]], names=["station", "element"]
        )
        index = pd.Index([1, 2, 3], name="time")

        arr = np.array([[50, 226, 10, 215], [10, 215, 9, 220], [305, 232, 111, 220]])
        df = pd.DataFrame(arr, columns=columns, index=index, dtype=pd.Int64Dtype())

        result = df.stack("station", future_stack=future_stack)

        expected = (
            df.astype(np.int64)
            .stack("station", future_stack=future_stack)
            .astype(pd.Int64Dtype())
        )
        tm.assert_frame_equal(result, expected)

        # non-homogeneous case
        df[df.columns[0]] = df[df.columns[0]].astype(pd.Float64Dtype())
        result = df.stack("station", future_stack=future_stack)

        expected = pd.DataFrame(
            {
                "r": pd.array(
                    [50.0, 10.0, 10.0, 9.0, 305.0, 111.0], dtype=pd.Float64Dtype()
                ),
                "t_mean": pd.array(
                    [226, 215, 215, 220, 232, 220], dtype=pd.Int64Dtype()
                ),
            },
            index=pd.MultiIndex.from_product([index, columns.levels[0]]),
        )
        expected.columns.name = "element"
        tm.assert_frame_equal(result, expected)

    def test_unstack_mixed_level_names(self):
        # GH#48763
        arrays = [["a", "a"], [1, 2], ["red", "blue"]]
        idx = pd.MultiIndex.from_arrays(arrays, names=("x", 0, "y"))
        df = pd.DataFrame({"m": [1, 2]}, index=idx)
        result = df.unstack("x")
        expected = pd.DataFrame(
            [[1], [2]],
            columns=pd.MultiIndex.from_tuples([("m", "a")], names=[None, "x"]),
            index=pd.MultiIndex.from_tuples([(1, "red"), (2, "blue")], names=[0, "y"]),
        )
        tm.assert_frame_equal(result, expected)


@pytest.mark.filterwarnings("ignore:The previous implementation of stack is deprecated")
def test_stack_tuple_columns(future_stack):
    # GH#54948 - test stack when the input has a non-MultiIndex with tuples
    df = pd.DataFrame(
        [[1, 2, 3], [4, 5, 6], [7, 8, 9]],
        columns=pd.Index([("a", 1), ("a", 2), ("b", 1)], tupleize_cols=False),
    )
    result = df.stack(future_stack=future_stack)
    expected = pd.Series(
        [1, 2, 3, 4, 5, 6, 7, 8, 9],
        index=pd.MultiIndex(
            levels=[range(3), [("a", 1), ("a", 2), ("b", 1)]],
            codes=[[0, 0, 0, 1, 1, 1, 2, 2, 2], [0, 1, 2, 0, 1, 2, 0, 1, 2]],
        ),
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "dtype, na_value",
    [
        ("float64", np.nan),
        ("Float64", np.nan),
        ("Float64", pd.NA),
        ("Int64", pd.NA),
    ],
)
@pytest.mark.parametrize("test_multiindex", [True, False])
def test_stack_preserves_na(dtype, na_value, test_multiindex):
    # GH#56573
    if test_multiindex:
        index = pd.MultiIndex.from_arrays(2 * [pd.Index([na_value], dtype=dtype)])
    else:
        index = pd.Index([na_value], dtype=dtype)
    df = pd.DataFrame({"a": [1]}, index=index)
    result = df.stack()

    if test_multiindex:
        expected_index = pd.MultiIndex.from_arrays(
            [
                pd.Index([na_value], dtype=dtype),
                pd.Index([na_value], dtype=dtype),
                pd.Index(["a"]),
            ]
        )
    else:
        expected_index = pd.MultiIndex.from_arrays(
            [
                pd.Index([na_value], dtype=dtype),
                pd.Index(["a"]),
            ]
        )
    expected = pd.Series(1, index=expected_index)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("na_in", ["index", "columns"])
@pytest.mark.parametrize(
    "labels",
    [pd.Index([1.0, np.nan, 2.0]), pd.Index(["x", None, "y"], dtype=object)],
)
def test_stack_na_label_lookup(na_in, labels):
    # GH#40366 NA labels must be coded -1 so lookups find them
    if na_in == "index":
        df = pd.DataFrame({"a": [1, 2, 3]}, index=labels)
        result = df.stack()
        keys = [(label, "a") for label in labels]
    else:
        columns = pd.MultiIndex.from_arrays([["a"] * 3, labels])
        df = pd.DataFrame([[1, 2, 3]], columns=columns)
        result = df.stack(level=1)["a"]
        keys = [(0, label) for label in labels]
    assert [result.loc[key] for key in keys] == [1, 2, 3]
    assert result.index.isin(keys[1:2]).sum() == 1

    # like any MultiIndex, unstack puts the -1 coded label first
    unstacked = result.unstack(level=0 if na_in == "index" else 1)
    tm.assert_index_equal(unstacked.columns, labels.take([1, 0, 2]))


def test_stack_mixed_extension_dtypes():
    # GH#72640 the result has the common dtype of the columns, not object
    df = pd.DataFrame(
        {
            "a": pd.array([1, 2], dtype="Int64"),
            "b": pd.array([1.5, None], dtype="Float64"),
        }
    )
    result = df.stack()
    expected = pd.Series(
        pd.array([1.0, 1.5, 2.0, None], dtype="Float64"),
        index=pd.MultiIndex.from_product([[0, 1], ["a", "b"]]),
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "dtype", ["int64", "Int64", "category", "datetime64[ns, UTC]", "str"]
)
def test_stack_empty_frame_keeps_dtype(dtype):
    # GH#72640 no rows, so nothing is missing and the dtype stays
    columns = pd.MultiIndex.from_tuples([("A", "x"), ("B", "x"), ("B", "y")])
    df = pd.DataFrame({col: pd.Series([], dtype=dtype) for col in columns})
    result = df.stack(0)
    expected = pd.DataFrame(
        {"x": pd.Series([], dtype=dtype), "y": pd.Series([], dtype=dtype)},
        index=pd.MultiIndex(
            levels=[pd.RangeIndex(0), pd.Index(["A", "B"])], codes=[[], []]
        ),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("other", [1, 1.5])
def test_stack_bool_with_numeric(other):
    # GH#72640 bool values are not converted to numbers
    columns = pd.MultiIndex.from_tuples([("A", "x"), ("B", "x")])
    df = pd.DataFrame([[other, True]], columns=columns)
    result = df.stack(0)
    expected = pd.DataFrame(
        {"x": np.array([other, True], dtype=object)},
        index=pd.MultiIndex.from_tuples([(0, "A"), (0, "B")]),
    )
    tm.assert_frame_equal(result, expected)


def test_unstack_sort_unused_level_values():
    # GH#61245 sort=True orders rows and columns by level order even when the
    #  levels have values that no row uses
    mi = pd.MultiIndex(
        levels=[[1, 3, 5, 7], [1, 3, 5, 7]], codes=[[2, 2, 0], [2, 0, 2]]
    )
    ser = pd.Series([10, 20, 30], index=mi)
    result = ser.unstack()
    expected = pd.DataFrame(
        [[np.nan, 30.0], [20.0, 10.0]],
        index=pd.Index([1, 5]),
        columns=pd.Index([1, 5]),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype", ["Int64", "category"])
def test_stack_extension_big_ints_with_na(dtype):
    # GH#22791 values that collide as float64 keep their identity
    arr = pd.array([2**60 + 1, 2**60, None], dtype=dtype)
    df = pd.DataFrame({"a": arr, "b": arr})
    result = df.stack()
    expected = pd.Series(
        arr.take([0, 0, 1, 1, 2, 2]),
        index=pd.MultiIndex.from_product([range(3), ["a", "b"]]),
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.filterwarnings("ignore:The previous implementation of stack is deprecated")
def test_stack_differing_extension_dtypes(future_stack):
    # GH#22791 values that collide as float64 keep their identity
    df = pd.DataFrame(
        {
            "a": pd.array([2**60 + 1, None], dtype="Int64"),
            "b": pd.array([1, 2], dtype="Int32"),
        }
    )
    kwargs = {} if future_stack else {"dropna": False}
    result = df.stack(future_stack=future_stack, **kwargs)
    expected = pd.Series(
        [2**60 + 1, 1, pd.NA, 2],
        index=pd.MultiIndex.from_product([range(2), ["a", "b"]]),
        dtype="Int64" if future_stack else object,
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("dtype", ["Int64", "int64[pyarrow]"])
@pytest.mark.parametrize("ncols", [1, 2])
def test_stack_nullable_int_lossless(dtype, ncols):
    # GH#72178 large ints next to NA must not round-trip through float64
    if "pyarrow" in dtype:
        pytest.importorskip("pyarrow")
    df = pd.DataFrame(
        {
            "a": pd.array([2**53 + 1, None], dtype=dtype),
            "b": pd.array([1, 2], dtype=dtype),
        }
    ).iloc[:, :ncols]
    result = df.stack()
    values = [2**53 + 1, None] if ncols == 1 else [2**53 + 1, 1, None, 2]
    expected = pd.Series(
        pd.array(values, dtype=dtype),
        index=pd.MultiIndex.from_product([[0, 1], df.columns]),
    )
    tm.assert_series_equal(result, expected)


def test_unstack_datetime_fill_value_cannot_be_held():
    # GH#72941
    mi = pd.MultiIndex.from_tuples([("x", "a"), ("x", "b"), ("y", "a")])
    ser = pd.Series(pd.date_range("2020-01-01", periods=3), index=mi)
    with pytest.raises(TypeError, match="Invalid value '0' for dtype 'datetime64"):
        ser.unstack(fill_value=0)


@pytest.mark.parametrize("fill_unit", ["s", "us", "ns"])
@pytest.mark.parametrize("unit", ["s", "us", "ns"])
@pytest.mark.parametrize(
    "values, fill_value",
    [
        (pd.date_range("2020-01-01", periods=3), pd.Timestamp("2020-01-05")),
        (
            pd.date_range("2020-01-01", periods=3, tz="UTC"),
            pd.Timestamp("2020-01-05", tz="UTC"),
        ),
        (pd.timedelta_range("1 day", periods=3), pd.Timedelta("5 days")),
    ],
)
def test_unstack_datetimelike_fill_value_different_unit(
    values, fill_value, unit, fill_unit
):
    # GH#72941
    mi = pd.MultiIndex.from_tuples([("x", "a"), ("x", "b"), ("y", "a")])
    values = values.as_unit(unit)
    fill_value = fill_value.as_unit(fill_unit)
    ser = pd.Series(values, index=mi)
    result = ser.unstack(fill_value=fill_value)
    expected = pd.DataFrame(
        {"a": values[[0, 2]], "b": [values[1], fill_value.as_unit(unit)]},
        index=["x", "y"],
    )
    tm.assert_frame_equal(result, expected)

    result = ser.to_frame("v").unstack(fill_value=fill_value)
    expected.columns = pd.MultiIndex.from_product([["v"], ["a", "b"]])
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "values, fill_value",
    [
        (
            pd.date_range("2020-01-01", periods=3, unit="s"),
            pd.Timestamp("2020-01-05 00:00:00.5"),
        ),
        (
            pd.timedelta_range("1 day", periods=3, unit="s"),
            pd.Timedelta("5 days 00:00:00.5"),
        ),
    ],
)
def test_unstack_datetimelike_fill_value_lossy_unit_raises(values, fill_value):
    # GH#72941
    mi = pd.MultiIndex.from_tuples([("x", "a"), ("x", "b"), ("y", "a")])
    ser = pd.Series(values, index=mi)
    with pytest.raises(ValueError, match="Cannot losslessly convert units"):
        ser.unstack(fill_value=fill_value)


def test_unstack_unused_fill_value_keeps_dtype():
    # GH#72941 no cell is missing, so fill_value does not affect the dtype
    mi = pd.MultiIndex.from_tuples([("x", "b"), ("x", "a")])
    dti = pd.date_range("2020-01-01", periods=2)
    df = pd.DataFrame({"v": dti}, index=mi)
    result = df.unstack(fill_value=0)
    expected = pd.DataFrame(
        [[dti[1], dti[0]]],
        index=["x"],
        columns=pd.MultiIndex.from_tuples([("v", "a"), ("v", "b")]),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("level", [["i", "j", "k"], ["k", "j", "i"], ["j", "k", "i"]])
@pytest.mark.parametrize("columns", [["v"], [("v", "w")]])
def test_unstack_all_levels_order(level, columns):
    # GH#73115
    index = pd.MultiIndex.from_tuples(
        [("x", 2, "b"), ("x", 1, "a"), ("y", 2, "b")], names=["i", "j", "k"]
    )
    df = pd.DataFrame([[1], [2], [3]], index=index, columns=pd.Index(columns))

    result = df.unstack(level)

    prefix = columns[0] if isinstance(columns[0], tuple) else (columns[0],)
    labels = index.reorder_levels(level)
    expected = pd.Series(
        [1, 2, 3],
        index=pd.MultiIndex.from_tuples(
            [prefix + label for label in labels], names=[None] * len(prefix) + level
        ),
    )
    tm.assert_series_equal(result, expected)


def test_unstack_sort_false_slice_columns():
    # GH#73115 the unstacked level is in order of first appearance, so that the
    # columns are lexsorted and can be sliced
    index = pd.MultiIndex.from_product([["x", "y"], ["c", "a", "b"]])
    df = pd.DataFrame({"v": range(6)}, index=index)
    result = df.unstack(sort=False).loc[:, ("v", slice("c", "a"))]
    expected = pd.DataFrame(
        [[0, 1], [3, 4]],
        index=["x", "y"],
        columns=pd.MultiIndex.from_tuples([("v", "c"), ("v", "a")]),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("columns", [["v"], [("v", "w")]])
def test_unstack_multiple_levels_column_order(sort, columns):
    # GH#9514, GH#73115
    index = pd.MultiIndex.from_tuples(
        [("x", 2, "b"), ("x", 1, "a"), ("y", 2, "b")], names=["i", "j", "k"]
    )
    df = pd.DataFrame([[1], [2], [3]], index=index, columns=pd.Index(columns))

    result = df.unstack(["j", "k"], sort=sort)

    prefix = columns[0] if isinstance(columns[0], tuple) else (columns[0],)
    names = [None] * len(prefix) + ["j", "k"]
    # only the combinations of j and k that are in the index get a column
    if sort:
        labels = [(1, "a"), (2, "b")]
        values = [[2.0, 1.0], [np.nan, 3.0]]
    else:
        labels = [(2, "b"), (1, "a")]
        values = [[1.0, 2.0], [3.0, np.nan]]
    expected = pd.DataFrame(
        values,
        index=pd.Index(["x", "y"], name="i"),
        columns=pd.MultiIndex.from_tuples(
            [prefix + label for label in labels], names=names
        ),
    )
    tm.assert_frame_equal(result, expected)


def test_unstack_overlapping_intervals_unused(sort):
    # GH#73115
    intervals = pd.IntervalIndex.from_tuples([(0, 2), (1, 3), (2, 4)])
    index = pd.MultiIndex(levels=[["a"], intervals], codes=[[0, 0], [0, 2]])
    df = pd.DataFrame({"v": [1, 2]}, index=index)
    result = df.unstack(sort=sort)
    expected = pd.DataFrame(
        [[1, 2]],
        index=["a"],
        columns=pd.MultiIndex.from_arrays([["v", "v"], intervals[[0, 2]]]),
    )
    tm.assert_frame_equal(result, expected)


def test_unstack_list_of_levels_numpy_integer_names():
    # GH#73115
    mi = pd.MultiIndex.from_tuples(
        [("x", 2, "b"), ("x", 1, "a"), ("y", 2, "b")], names=np.arange(3)
    )
    result = pd.Series([1, 2, 3], index=mi).unstack([1, 2])
    expected = pd.DataFrame(
        [[2.0, 1.0], [np.nan, 3.0]],
        index=pd.Index(["x", "y"], name=0),
        columns=pd.MultiIndex.from_tuples([(1, "a"), (2, "b")], names=[1, 2]),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype", ["int64", "datetime64[ns]"])
def test_unstack_empty_then_stack(dtype):
    # GH#73115 the result of unstack has no columns, so it must not keep the dtype
    index = pd.MultiIndex.from_arrays([[], []], names=["i", "j"])
    ser = pd.Series([], index=index, dtype=dtype)
    result = ser.unstack().stack()
    expected = pd.Series([], index=index, dtype="float64")
    tm.assert_series_equal(result, expected)
