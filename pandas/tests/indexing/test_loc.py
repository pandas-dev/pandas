"""test label based indexing with loc"""

from collections import namedtuple
import contextlib
from datetime import (
    date,
    datetime,
    time,
    timedelta,
)
from decimal import Decimal
import re

from dateutil.tz import gettz
import numpy as np
import pytest

from pandas._libs import index as libindex
from pandas.errors import (
    IndexingError,
    Pandas4Warning,
)
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm
from pandas.api.types import is_scalar
from pandas.core.indexing import _one_ellipsis_message
from pandas.tests.indexing.common import check_indexing_smoketest_or_raises


@pytest.mark.parametrize(
    "series, new_series, expected_ser",
    [
        [[np.nan, np.nan, "b"], ["a", np.nan, np.nan], [False, True, True]],
        [[np.nan, "b"], ["a", np.nan], [False, True]],
    ],
)
def test_not_change_nan_loc(series, new_series, expected_ser):
    # GH 28403
    df = pd.DataFrame({"A": series})
    df.loc[:, "A"] = new_series
    expected = pd.DataFrame({"A": expected_ser})
    tm.assert_frame_equal(df.isna(), expected)
    tm.assert_frame_equal(df.notna(), ~expected)


@pytest.mark.parametrize("key", [[1, 2], slice(1, 3)])
def test_loc_dtype(key):
    # GH 60600, # GH 63071
    df = pd.DataFrame([["a", 1.0, 2.0], ["b", 3.0, 4.0]])
    result = df.loc[0, key]
    expected = pd.Series([1.0, 2.0], index=[1, 2], dtype=float, name=0)
    tm.assert_series_equal(result, expected)


class TestLoc:
    def test_loc_dateoffset_columns(self):
        # GH#20948 - .loc with DateOffset columns
        offsets = pd.Series(data=[-15, -10, -5, 0, 5, 10, 15], dtype=float).map(
            pd.DateOffset
        )
        df = pd.DataFrame(index=[0, 1], columns=pd.Index(offsets))

        # read access
        result = df.loc[0, offsets[0]]
        assert result is np.nan

        # write access
        df.loc[0, offsets[0]] = 1
        assert df.loc[0, offsets[0]] == 1

    def test_none_values_on_string_columns(self, using_infer_string):
        # Issue #32218
        df = pd.DataFrame(["1", "2", None], columns=["a"], dtype=object)
        assert df.loc[2, "a"] is None

        df = pd.DataFrame(["1", "2", None], columns=["a"], dtype="str")
        if using_infer_string:
            assert np.isnan(df.loc[2, "a"])
        else:
            assert df.loc[2, "a"] is None

    def test_loc_getitem_int(self, frame_or_series):
        # int label
        obj = frame_or_series(range(3), index=pd.Index(list("abc"), dtype=object))
        check_indexing_smoketest_or_raises(obj, "loc", 2, fails=KeyError)

    def test_loc_getitem_label(self, frame_or_series):
        # label
        obj = frame_or_series()
        check_indexing_smoketest_or_raises(obj, "loc", "c", fails=KeyError)

    @pytest.mark.parametrize("key", ["f", 20])
    @pytest.mark.parametrize(
        "index",
        [
            pd.Index(list("abcd"), dtype=object),
            pd.Index([2, 4, "null", 8], dtype=object),
            pd.date_range("20130101", periods=4),
            pd.Index(range(0, 8, 2), dtype=np.float64),
            pd.Index([]),
        ],
    )
    def test_loc_getitem_label_out_of_range(self, key, index, frame_or_series):
        obj = frame_or_series(range(len(index)), index=index)
        # out of range label
        check_indexing_smoketest_or_raises(obj, "loc", key, fails=KeyError)

    @pytest.mark.parametrize("key", [[0, 1, 2], [1, 3.0, "A"]])
    @pytest.mark.parametrize("dtype", [np.int64, np.uint64, np.float64])
    def test_loc_getitem_label_list(self, key, dtype, frame_or_series):
        obj = frame_or_series(range(3), index=pd.Index([0, 1, 2], dtype=dtype))
        # list of labels
        check_indexing_smoketest_or_raises(obj, "loc", key, fails=KeyError)

    @pytest.mark.parametrize(
        "index",
        [
            None,
            pd.Index([0, 1, 2], dtype=np.int64),
            pd.Index([0, 1, 2], dtype=np.uint64),
            pd.Index([0, 1, 2], dtype=np.float64),
            pd.MultiIndex.from_arrays([range(3), range(3)]),
        ],
    )
    @pytest.mark.parametrize(
        "key", [[0, 1, 2], [0, 2, 10], [3, 6, 7], [(1, 3), (1, 4), (2, 5)]]
    )
    def test_loc_getitem_label_list_with_missing(self, key, index, frame_or_series):
        if index is None:
            obj = frame_or_series()
        else:
            obj = frame_or_series(range(len(index)), index=index)
        check_indexing_smoketest_or_raises(obj, "loc", key, fails=KeyError)

    @pytest.mark.parametrize("dtype", [np.int64, np.uint64])
    def test_loc_getitem_label_list_fails(self, dtype, frame_or_series):
        # fails
        obj = frame_or_series(range(3), pd.Index([0, 1, 2], dtype=dtype))
        check_indexing_smoketest_or_raises(
            obj, "loc", [20, 30, 40], axes=1, fails=KeyError
        )

    def test_loc_getitem_bool(self, frame_or_series):
        obj = frame_or_series()
        # boolean indexers
        b = [True, False, True, False]

        check_indexing_smoketest_or_raises(obj, "loc", b, fails=IndexError)

    @pytest.mark.parametrize(
        "slc, indexes, axes, fails",
        [
            [
                slice(1, 3),
                [
                    pd.Index(list("abcd"), dtype=object),
                    pd.Index([2, 4, "null", 8], dtype=object),
                    None,
                    pd.date_range("20130101", periods=4),
                    pd.Index(range(0, 12, 3), dtype=np.float64),
                ],
                None,
                TypeError,
            ],
            [
                slice("20130102", "20130104"),
                [pd.date_range("20130101", periods=4)],
                1,
                TypeError,
            ],
            [slice(2, 8), [pd.Index([2, 4, "null", 8], dtype=object)], 0, TypeError],
            [slice(2, 8), [pd.Index([2, 4, "null", 8], dtype=object)], 1, KeyError],
            [slice(2, 4, 2), [pd.Index([2, 4, "null", 8], dtype=object)], 0, TypeError],
        ],
    )
    def test_loc_getitem_label_slice(self, slc, indexes, axes, fails, frame_or_series):
        # label slices (with ints)

        # real label slices

        # GH 14316
        for index in indexes:
            if index is None:
                obj = frame_or_series()
            else:
                obj = frame_or_series(range(len(index)), index=index)
            check_indexing_smoketest_or_raises(
                obj,
                "loc",
                slc,
                axes=axes,
                fails=fails,
            )

    def test_setitem_from_duplicate_axis(self):
        # GH#34034
        df = pd.DataFrame(
            [[20, "a"], [200, "a"], [200, "a"]],
            columns=["col1", "col2"],
            index=[10, 1, 1],
        )
        df.loc[1, "col1"] = np.arange(2)
        expected = pd.DataFrame(
            [[20, "a"], [0, "a"], [1, "a"]], columns=["col1", "col2"], index=[10, 1, 1]
        )
        tm.assert_frame_equal(df, expected)

    def test_column_types_consistent(self):
        # GH 26779
        df = pd.DataFrame(
            data={
                "channel": [1, 2, 3],
                "A": ["String 1", np.nan, "String 2"],
                "B": [
                    pd.Timestamp("2019-06-11 11:00:00"),
                    pd.NaT,
                    pd.Timestamp("2019-06-11 12:00:00"),
                ],
            }
        )
        df2 = pd.DataFrame(
            data={"A": ["String 3"], "B": [pd.Timestamp("2019-06-11 12:00:00")]}
        )
        # Change Columns A and B to df2.values wherever Column A is NaN
        df.loc[df["A"].isna(), ["A", "B"]] = df2.values
        expected = pd.DataFrame(
            data={
                "channel": [1, 2, 3],
                "A": ["String 1", "String 3", "String 2"],
                "B": [
                    pd.Timestamp("2019-06-11 11:00:00"),
                    pd.Timestamp("2019-06-11 12:00:00"),
                    pd.Timestamp("2019-06-11 12:00:00"),
                ],
            }
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "obj, key, exp",
        [
            (
                pd.DataFrame([[1]], columns=pd.Index([False])),
                pd.IndexSlice[:, False],
                pd.Series([1], name=False),
            ),
            (pd.Series([1], index=pd.Index([False])), False, 1),
            (
                pd.DataFrame([[1]], index=pd.Index([False])),
                False,
                pd.Series([1], name=False),
            ),
        ],
    )
    def test_loc_getitem_single_boolean_arg(self, obj, key, exp):
        # GH 44322
        res = obj.loc[key]
        if isinstance(exp, (pd.DataFrame, pd.Series)):
            tm.assert_equal(res, exp)
        else:
            assert res == exp

    @pytest.mark.parametrize(
        "data",
        [
            [datetime(2025, 10, 30)],
            [pd.Timestamp(2025, 10, 30)] * 2,
            [pd.Timedelta(1)],
            [pd.Timedelta(1), pd.Timedelta(2)],
        ],
    )
    def test_loc_empty_slice_assignment_with_datetime(self, data):
        # issue #50942
        # empty slice assignment with datetime or timedelta should not raise exceptions
        mask = [False] * len(data)

        df = pd.DataFrame(data=data, columns=["A"])
        expected = df.copy()
        df.loc[mask] = df
        tm.assert_frame_equal(df, expected)


class TestLocBaseIndependent:
    # Tests for loc that do not depend on subclassing Base
    def test_loc_npstr(self):
        # GH#45580
        df = pd.DataFrame(index=pd.date_range("2021", "2022"))
        result = df.loc[np.array(["2021/6/1"])[0] :]
        expected = df.iloc[151:]
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "msg, key",
        [
            (
                r"Period\('2019', 'Y-DEC'\), 'foo', 'bar'",
                (pd.Period("2019"), "foo", "bar"),
            ),
            (
                r"Period\('2019', 'Y-DEC'\), 'y1', 'bar'",
                (pd.Period("2019"), "y1", "bar"),
            ),
            (
                r"Period\('2019', 'Y-DEC'\), 'foo', 'z1'",
                (pd.Period("2019"), "foo", "z1"),
            ),
            (
                r"Period\('2018', 'Y-DEC'\), Period\('2016', 'Y-DEC'\), 'bar'",
                (pd.Period("2018"), pd.Period("2016"), "bar"),
            ),
            (
                r"Period\('2018', 'Y-DEC'\), 'foo', 'y1'",
                (pd.Period("2018"), "foo", "y1"),
            ),
            (
                r"Period\('2017', 'Y-DEC'\), 'foo', Period\('2015', 'Y-DEC'\)",
                (pd.Period("2017"), "foo", pd.Period("2015")),
            ),
            (
                r"Period\('2017', 'Y-DEC'\), 'z1', 'bar'",
                (pd.Period("2017"), "z1", "bar"),
            ),
        ],
    )
    def test_contains_raise_error_if_period_index_is_in_multi_index(self, msg, key):
        # GH#20684
        """
        parse_datetime_string_with_reso return parameter if type not matched.
        PeriodIndex.get_loc takes returned value from parse_datetime_string_with_reso
        as a tuple.
        If first argument is Period and a tuple has 3 items,
        process go on not raise exception
        """
        df = pd.DataFrame(
            {
                "A": [pd.Period("2019"), "x1", "x2"],
                "B": [pd.Period("2018"), pd.Period("2016"), "y1"],
                "C": [pd.Period("2017"), "z1", pd.Period("2015")],
                "V1": [1, 2, 3],
                "V2": [10, 20, 30],
            }
        ).set_index(["A", "B", "C"])
        with pytest.raises(KeyError, match=msg):
            df.loc[key]

    def test_loc_getitem_missing_unicode_key(self):
        df = pd.DataFrame({"a": [1]})
        with pytest.raises(KeyError, match="\u05d0"):
            df.loc[:, "\u05d0"]  # should not raise UnicodeEncodeError

    def test_loc_getitem_dups(self):
        # GH 5678
        # repeated getitems on a dup index returning an ndarray
        df = pd.DataFrame(
            np.random.default_rng(2).random((20, 5)),
            index=["ABCDE"[x % 5] for x in range(20)],
        )
        expected = df.loc["A", 0]
        result = df.loc[:, 0].loc["A"]
        tm.assert_series_equal(result, expected)

    def test_loc_getitem_dups2(self):
        # GH4726
        # dup indexing with iloc/loc
        df = pd.DataFrame(
            [[1, 2, "foo", "bar", pd.Timestamp("20130101")]],
            columns=["a", "a", "a", "a", "a"],
            index=[1],
        )
        expected = pd.Series(
            [1, 2, "foo", "bar", pd.Timestamp("20130101")],
            index=["a", "a", "a", "a", "a"],
            name=1,
        )

        result = df.iloc[0]
        tm.assert_series_equal(result, expected)

        result = df.loc[1]
        tm.assert_series_equal(result, expected)

    def test_loc_setitem_nonunique_string_index(self):
        # GH#22500 - .loc setitem with non-unique string index should behave
        # consistently with non-unique numeric index
        idx = pd.Index(["a", "b", "a"], name="idx")
        df = pd.DataFrame({"val": 1.0}, index=idx)
        df_10 = pd.DataFrame({"val": 10.0}, index=idx)
        expected = pd.DataFrame({"val": [10.0, 1.0, 10.0]}, index=idx)

        # scalar string key
        result = df.copy()
        result.loc["a", "val"] = df_10.loc["a", "val"]
        tm.assert_frame_equal(result, expected)

        # single-element tuple
        result = df.copy()
        result.loc[("a",), "val"] = df_10.loc[("a",), "val"]
        tm.assert_frame_equal(result, expected)

        # boolean mask cross-assignment
        result = df.copy()
        mask = result.index == "a"
        result.loc[mask, "val"] = df_10.loc[mask, "val"]
        tm.assert_frame_equal(result, expected)

    def test_loc_setitem_dups(self):
        # GH 6541
        df_orig = pd.DataFrame(
            {
                "me": list("rttti"),
                "foo": list("aaade"),
                "bar": np.arange(5, dtype="float64") * 1.34 + 2,
                "bar2": np.arange(5, dtype="float64") * -0.34 + 2,
            }
        ).set_index("me")

        indexer = (
            "r",
            ["bar", "bar2"],
        )
        df = df_orig.copy()
        df.loc[indexer] *= 2.0
        tm.assert_series_equal(df.loc[indexer], 2.0 * df_orig.loc[indexer])

        indexer = (
            "r",
            "bar",
        )
        df = df_orig.copy()
        df.loc[indexer] *= 2.0
        assert df.loc[indexer] == 2.0 * df_orig.loc[indexer]

        indexer = (
            "t",
            ["bar", "bar2"],
        )
        df = df_orig.copy()
        df.loc[indexer] *= 2.0
        tm.assert_frame_equal(df.loc[indexer], 2.0 * df_orig.loc[indexer])

    def test_loc_setitem_slice(self):
        # GH10503

        # assigning the same type should not change the type
        df1 = pd.DataFrame(
            {"a": [0, 1, 1], "b": pd.Series([100, 200, 300], dtype="uint32")}
        )
        ix = df1["a"] == 1
        newb1 = df1.loc[ix, "b"] + 1
        df1.loc[ix, "b"] = newb1
        expected = pd.DataFrame(
            {"a": [0, 1, 1], "b": pd.Series([100, 201, 301], dtype="uint32")}
        )
        tm.assert_frame_equal(df1, expected)

        # assigning a new type should get the inferred type
        df2 = pd.DataFrame({"a": [0, 1, 1], "b": [100, 200, 300]}, dtype="uint64")
        ix = df1["a"] == 1
        newb2 = df2.loc[ix, "b"]
        with pytest.raises(TypeError, match="Invalid value"):
            df1.loc[ix, "b"] = newb2

    def test_loc_setitem_dtype(self):
        # GH31340
        df = pd.DataFrame({"id": ["A"], "a": [1.2], "b": [0.0], "c": [-2.5]})
        cols = ["a", "b", "c"]
        df.loc[:, cols] = df.loc[:, cols].astype("float32")

        # pre-2.0 this setting would swap in new arrays, in 2.0 it is correctly
        #  in-place, consistent with non-split-path
        expected = pd.DataFrame(
            {
                "id": ["A"],
                "a": np.array([1.2], dtype="float64"),
                "b": np.array([0.0], dtype="float64"),
                "c": np.array([-2.5], dtype="float64"),
            }
        )  # id is inferred as object

        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_partial_series_preserves_other_columns_dtype(self):
        # GH#66105
        df = pd.DataFrame({"A": [1, 2, 3, 4], "B": [5, 6, 7, 8], "C": [9, 10, 11, 12]})
        df.loc[df["A"] > 1, "B"] = pd.Series([99], index=[2])

        expected = pd.DataFrame(
            {
                "A": [1, 2, 3, 4],
                "B": [5.0, np.nan, 99.0, np.nan],
                "C": [9, 10, 11, 12],
            }
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_partial_series_preserves_large_int_values(self):
        # GH#66105
        df = pd.DataFrame({"A": [2**53 + 1, 2**53 + 3, 2**53 + 5], "B": [1, 2, 3]})
        df.loc[df.index > 0, "B"] = pd.Series([99], index=[1])

        expected = pd.DataFrame(
            {
                "A": [2**53 + 1, 2**53 + 3, 2**53 + 5],
                "B": [1.0, 99.0, np.nan],
            }
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_partial_series_multiple_columns(self):
        # GH#66105
        df = pd.DataFrame({"A": [1, 2, 3, 4], "B": [5, 6, 7, 8], "C": [9, 10, 11, 12]})
        df.loc[df["A"] > 1, ["B", "C"]] = pd.Series([99], index=[2])

        expected = pd.DataFrame(
            {
                "A": [1, 2, 3, 4],
                "B": [5.0, np.nan, 99.0, np.nan],
                "C": [9.0, np.nan, 99.0, np.nan],
            }
        )
        tm.assert_frame_equal(df, expected)

    def test_getitem_label_list_with_missing(self):
        s = pd.Series(range(3), index=["a", "b", "c"])

        # consistency
        with pytest.raises(KeyError, match="not in index"):
            s[["a", "d"]]

        s = pd.Series(range(3))
        with pytest.raises(KeyError, match="not in index"):
            s[[0, 3]]

    @pytest.mark.parametrize("index", [[True, False], [True, False, True, False]])
    def test_loc_getitem_bool_diff_len(self, index):
        # GH26658
        s = pd.Series([1, 2, 3])
        msg = f"Boolean index has wrong length: {len(index)} instead of {len(s)}"
        with pytest.raises(IndexError, match=msg):
            s.loc[index]

    def test_loc_getitem_int_slice(self):
        # TODO: test something here?
        pass

    def test_loc_to_fail(self):
        # GH3449
        df = pd.DataFrame(
            np.random.default_rng(2).random((3, 3)),
            index=["a", "b", "c"],
            columns=["e", "f", "g"],
        )

        msg = (
            rf"\"None of \[Index\(\[1, 2\], dtype='{np.dtype(int)}'\)\] are "
            r"in the \[columns\]\""
        )
        with pytest.raises(KeyError, match=msg):
            df.loc[[1, 2], [1, 2]]

    def test_loc_to_fail2(self):
        # GH  7496
        # loc should not fallback

        s = pd.Series(dtype=object)
        s.loc[1] = 1
        s.loc["a"] = 2

        with pytest.raises(KeyError, match=r"^-1$"):
            s.loc[-1]

        msg = (
            rf"\"None of \[Index\(\[-1, -2\], dtype='{np.dtype(int)}'\)\] are "
            r"in the \[index\]\""
        )
        with pytest.raises(KeyError, match=msg):
            s.loc[[-1, -2]]

        msg = r"\"None of \[Index\(\['4'\], dtype='object'\)\] are in the \[index\]\""
        with pytest.raises(KeyError, match=msg):
            s.loc[pd.Index(["4"], dtype=object)]

        s.loc[-1] = 3
        with pytest.raises(KeyError, match="not in index"):
            s.loc[[-1, -2]]

        s["a"] = 2
        msg = (
            rf"\"None of \[Index\(\[-2\], dtype='{np.dtype(int)}'\)\] are "
            r"in the \[index\]\""
        )
        with pytest.raises(KeyError, match=msg):
            s.loc[[-2]]

        del s["a"]

        with pytest.raises(KeyError, match=msg):
            s.loc[[-2]] = 0

    def test_loc_to_fail3(self):
        # inconsistency between .loc[values] and .loc[values,:]
        # GH 7999
        df = pd.DataFrame([["a"], ["b"]], index=[1, 2], columns=["value"])

        msg = (
            rf"\"None of \[Index\(\[3\], dtype='{np.dtype(int)}'\)\] are "
            r"in the \[index\]\""
        )
        with pytest.raises(KeyError, match=msg):
            df.loc[[3], :]

        with pytest.raises(KeyError, match=msg):
            df.loc[[3]]

    def test_loc_getitem_list_with_fail(self):
        # 15747
        # should KeyError if *any* missing labels

        s = pd.Series([1, 2, 3])

        s.loc[[2]]

        msg = f"None of [Index([3], dtype='{np.dtype(int)}')] are in the [index]"
        with pytest.raises(KeyError, match=re.escape(msg)):
            s.loc[[3]]

        # a non-match and a match
        with pytest.raises(KeyError, match="not in index"):
            s.loc[[2, 3]]

    def test_loc_index(self):
        # gh-17131
        # a boolean index should index like a boolean numpy array

        df = pd.DataFrame(
            np.random.default_rng(2).random(size=(5, 10)),
            index=["alpha_0", "alpha_1", "alpha_2", "beta_0", "beta_1"],
        )

        mask = df.index.map(lambda x: "alpha" in x)
        expected = df.loc[np.array(mask)]

        result = df.loc[mask]
        tm.assert_frame_equal(result, expected)

        result = df.loc[mask.values]
        tm.assert_frame_equal(result, expected)

        result = df.loc[pd.array(mask, dtype="boolean")]
        tm.assert_frame_equal(result, expected)

    def test_loc_general(self):
        df = pd.DataFrame(
            np.random.default_rng(2).random((4, 4)),
            columns=["A", "B", "C", "D"],
            index=["A", "B", "C", "D"],
        )

        # want this to work
        result = df.loc[:, "A":"B"].iloc[0:2, :]
        assert (result.columns == ["A", "B"]).all()
        assert (result.index == ["A", "B"]).all()

        # mixed type
        result = pd.DataFrame({"a": [pd.Timestamp("20130101")], "b": [1]}).iloc[0]
        expected = pd.Series([pd.Timestamp("20130101"), 1], index=["a", "b"], name=0)
        tm.assert_series_equal(result, expected)
        assert result.dtype == object

    @pytest.fixture
    def frame_for_consistency(self):
        return pd.DataFrame(
            {
                "date": pd.date_range("2000-01-01", "2000-01-5"),
                "val": pd.Series(range(5), dtype=np.int64),
            }
        )

    @pytest.mark.parametrize(
        "val",
        [0, np.array(0, dtype=np.int64), np.array([0, 0, 0, 0, 0], dtype=np.int64)],
    )
    def test_loc_setitem_consistency(self, frame_for_consistency, val):
        # GH 6149
        # coerce similarly for setitem and loc when rows have a null-slice
        df = frame_for_consistency.copy()
        with pytest.raises(TypeError, match="Invalid value"):
            df.loc[:, "date"] = val

    def test_loc_setitem_consistency_dt64_to_str(self, frame_for_consistency):
        # GH 6149
        # coerce similarly for setitem and loc when rows have a null-slice

        df = frame_for_consistency.copy()
        with pytest.raises(TypeError, match="Invalid value"):
            df.loc[:, "date"] = "foo"

    def test_loc_setitem_consistency_dt64_to_float(self, frame_for_consistency):
        # GH 6149
        # coerce similarly for setitem and loc when rows have a null-slice
        df = frame_for_consistency.copy()
        with pytest.raises(TypeError, match="Invalid value"):
            df.loc[:, "date"] = 1.0

    def test_loc_setitem_consistency_single_row(self):
        # GH 15494
        # setting on frame with single row
        df = pd.DataFrame({"date": pd.Series([pd.Timestamp("20180101")])})
        with pytest.raises(TypeError, match="Invalid value"):
            df.loc[:, "date"] = "string"

    def test_loc_setitem_consistency_empty(self):
        # empty (essentially noops)
        # before the enforcement of #45333 in 2.0, the loc.setitem here would
        #  change the dtype of df.x to int64
        expected = pd.DataFrame(columns=["x", "y"])
        df = pd.DataFrame(columns=["x", "y"])
        with tm.assert_produces_warning(None):
            df.loc[:, "x"] = 1
        tm.assert_frame_equal(df, expected)

        # setting with setitem swaps in a new array, so changes the dtype
        df = pd.DataFrame(columns=["x", "y"])
        df["x"] = 1
        expected["x"] = expected["x"].astype(np.int64)
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_consistency_slice_column_len(self, using_infer_string):
        # .loc[:,column] setting with slice == len of the column
        # GH10408
        levels = [
            ["Region_1"] * 4,
            ["Site_1", "Site_1", "Site_2", "Site_2"],
            [3987227376, 3980680971, 3977723249, 3977723089],
        ]
        mi = pd.MultiIndex.from_arrays(levels, names=["Region", "Site", "RespondentID"])

        clevels = [
            ["Respondent", "Respondent", "Respondent", "OtherCat", "OtherCat"],
            ["Something", "StartDate", "EndDate", "Yes/No", "SomethingElse"],
        ]
        cols = pd.MultiIndex.from_arrays(clevels, names=["Level_0", "Level_1"])

        values = [
            ["A", "5/25/2015 10:59", "5/25/2015 11:22", "Yes", np.nan],
            ["A", "5/21/2015 9:40", "5/21/2015 9:52", "Yes", "Yes"],
            ["A", "5/20/2015 8:27", "5/20/2015 8:41", "Yes", np.nan],
            ["A", "5/20/2015 8:33", "5/20/2015 9:09", "Yes", "No"],
        ]
        df = pd.DataFrame(values, index=mi, columns=cols)

        ctx = contextlib.nullcontext()
        if using_infer_string:
            ctx = pytest.raises(TypeError, match="Invalid value")

        with ctx:
            df.loc[:, ("Respondent", "StartDate")] = pd.to_datetime(
                df.loc[:, ("Respondent", "StartDate")]
            )
        with ctx:
            df.loc[:, ("Respondent", "EndDate")] = pd.to_datetime(
                df.loc[:, ("Respondent", "EndDate")]
            )

        if using_infer_string:
            # infer-objects won't infer stuff anymore
            return

        df = df.infer_objects()

        # Adding a new key
        df.loc[:, ("Respondent", "Duration")] = (
            df.loc[:, ("Respondent", "EndDate")]
            - df.loc[:, ("Respondent", "StartDate")]
        )

        # timedelta64[m] -> float, so this cannot be done inplace, so
        #  no warning
        with pytest.raises(TypeError, match="Invalid value"):
            df.loc[:, ("Respondent", "Duration")] = df.loc[
                :, ("Respondent", "Duration")
            ] / pd.Timedelta(60_000_000_000)

    @pytest.mark.parametrize("unit", ["Y", "M", "D", "h", "m", "s", "ms", "us"])
    def test_loc_assign_non_ns_datetime(self, unit):
        # GH 27395, non-ns dtype assignment via .loc should work
        # and return the same result when using simple assignment
        df = pd.DataFrame(
            {
                "timestamp": [
                    np.datetime64("2017-02-11 12:41:29"),
                    np.datetime64("1991-11-07 04:22:37"),
                ]
            }
        )

        df.loc[:, unit] = df.loc[:, "timestamp"].values.astype(f"datetime64[{unit}]")
        df["expected"] = df.loc[:, "timestamp"].values.astype(f"datetime64[{unit}]")
        expected = pd.Series(df.loc[:, "expected"], name=unit)
        tm.assert_series_equal(df.loc[:, unit], expected)

    def test_loc_modify_datetime(self):
        # see gh-28837
        df = pd.DataFrame.from_dict(
            {"date": [1485264372711, 1485265925110, 1540215845888, 1540282121025]}
        )

        df["date_dt"] = pd.to_datetime(df["date"], unit="ms", cache=True).dt.as_unit(
            "us"
        )

        df.loc[:, "date_dt_cp"] = df.loc[:, "date_dt"]
        df.loc[[2, 3], "date_dt_cp"] = df.loc[[2, 3], "date_dt"]

        expected = pd.DataFrame(
            [
                [1485264372711, "2017-01-24 13:26:12.711", "2017-01-24 13:26:12.711"],
                [1485265925110, "2017-01-24 13:52:05.110", "2017-01-24 13:52:05.110"],
                [1540215845888, "2018-10-22 13:44:05.888", "2018-10-22 13:44:05.888"],
                [1540282121025, "2018-10-23 08:08:41.025", "2018-10-23 08:08:41.025"],
            ],
            columns=["date", "date_dt", "date_dt_cp"],
        )

        columns = ["date_dt", "date_dt_cp"]
        expected[columns] = expected[columns].apply(pd.to_datetime)

        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("has_ref", [True, False])
    def test_loc_setitem_frame_with_reindex(self, has_ref):
        # GH#6254 setting issue
        df = pd.DataFrame(index=[3, 5, 4], columns=["A"], dtype=float)
        if has_ref:
            view = df[:]  # noqa: F841
        df.loc[[4, 3, 5], "A"] = np.array([1, 2, 3], dtype="int64")

        # setting integer values into a float dataframe with loc is inplace,
        #  so we retain float dtype
        ser = pd.Series([2, 3, 1], index=[3, 5, 4], dtype=float)
        expected = pd.DataFrame({"A": ser})
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_frame_with_reindex_mixed(self):
        # GH#40480
        df = pd.DataFrame(index=[3, 5, 4], columns=["A", "B"], dtype=float)
        df["B"] = "string"
        df.loc[[4, 3, 5], "A"] = np.array([1, 2, 3], dtype="int64")
        ser = pd.Series([2, 3, 1], index=[3, 5, 4], dtype="int64")
        # pre-2.0 this setting swapped in a new array, now it is inplace
        #  consistent with non-split-path
        expected = pd.DataFrame({"A": ser.astype(float)})
        expected["B"] = "string"
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_frame_with_inverted_slice(self):
        # GH#40480
        df = pd.DataFrame(index=[1, 2, 3], columns=["A", "B"], dtype=float)
        df["B"] = "string"
        df.loc[slice(3, 0, -1), "A"] = np.array([1, 2, 3], dtype="int64")
        # pre-2.0 this setting swapped in a new array, now it is inplace
        #  consistent with non-split-path
        expected = pd.DataFrame({"A": [3.0, 2.0, 1.0], "B": "string"}, index=[1, 2, 3])
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("has_ref", [True, False])
    def test_loc_setitem_empty_frame(self, has_ref):
        # GH#6252 setting with an empty frame
        keys1 = ["@" + str(i) for i in range(5)]
        val1 = np.arange(5, dtype="int64")

        keys2 = ["@" + str(i) for i in range(4)]
        val2 = np.arange(4, dtype="int64")

        index = list(set(keys1).union(keys2))
        df = pd.DataFrame(index=index)
        df["A"] = np.nan
        if has_ref:
            view = df[:]  # noqa: F841
        df.loc[keys1, "A"] = val1

        df["B"] = np.nan
        df.loc[keys2, "B"] = val2

        # Because df["A"] was initialized as float64, setting values into it
        #  is inplace, so that dtype is retained
        sera = pd.Series(val1, index=keys1, dtype=np.float64)
        serb = pd.Series(val2, index=keys2)
        expected = pd.DataFrame(
            {"A": sera, "B": serb}, columns=pd.Index(["A", "B"])
        ).reindex(index=index)
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("has_ref", [True, False])
    def test_loc_setitem_frame(self, has_ref):
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((4, 4)),
            index=list("abcd"),
            columns=list("ABCD"),
        )
        if has_ref:
            view = df[:]  # noqa: F841

        result = df.iloc[0, 0]

        df.loc["a", "A"] = 1
        result = df.loc["a", "A"]
        assert result == 1

        result = df.iloc[0, 0]
        assert result == 1

        df.loc[:, "B":"D"] = 0
        expected = df.loc[:, "B":"D"]
        result = df.iloc[:, 1:]
        tm.assert_frame_equal(result, expected)

    def test_loc_setitem_frame_nan_int_coercion_invalid(self):
        # GH 8669
        # invalid coercion of nan -> int
        df = pd.DataFrame({"A": [1, 2, 3], "B": np.nan})
        df.loc[df.B > df.A, "B"] = df.A
        expected = pd.DataFrame({"A": [1, 2, 3], "B": np.nan})
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_frame_mixed_labels(self):
        # GH 6546
        # setting with mixed labels
        df = pd.DataFrame({1: [1, 2], 2: [3, 4], "a": ["a", "b"]})

        result = df.loc[0, [1, 2]]
        expected = pd.Series(
            [1, 3], index=pd.Index([1, 2], dtype=object), dtype="int64", name=0
        )
        tm.assert_series_equal(result, expected)

        expected = pd.DataFrame({1: [5, 2], 2: [6, 4], "a": ["a", "b"]})
        df.loc[0, [1, 2]] = [5, 6]
        tm.assert_frame_equal(df, expected)

    def test_loc_getitem_single_row_mixed_dtype_subset(self):
        # GH#37346 selecting a single row with a list of same-dtype columns
        #  from a mixed-dtype frame preserves the column dtype rather than
        #  upcasting to the frame's interleaved dtype
        df = pd.DataFrame({"a": [1], "b": [0.1]})

        result = df.loc[0, ["a"]]
        expected = pd.Series([1], index=pd.Index(["a"]), dtype="int64", name=0)
        tm.assert_series_equal(result, expected)
        assert result.values.dtype == np.int64

    def test_loc_setitem_frame_multiples(self):
        # multiple setting
        df = pd.DataFrame(
            {"A": ["foo", "bar", "baz"], "B": pd.Series(range(3), dtype=np.int64)}
        )
        rhs = df.loc[1:2]
        rhs.index = df.index[0:2]
        df.loc[0:1] = rhs
        expected = pd.DataFrame(
            {"A": ["bar", "baz", "baz"], "B": pd.Series([1, 2, 2], dtype=np.int64)}
        )
        tm.assert_frame_equal(df, expected)

        # multiple setting with frame on rhs (with M8)
        df = pd.DataFrame(
            {
                "date": pd.date_range("2000-01-01", "2000-01-5", unit="ns"),
                "val": pd.Series(range(5), dtype=np.int64),
            }
        )
        expected = pd.DataFrame(
            {
                "date": [
                    pd.Timestamp("20000101"),
                    pd.Timestamp("20000102"),
                    pd.Timestamp("20000101"),
                    pd.Timestamp("20000102"),
                    pd.Timestamp("20000103"),
                ],
                "val": pd.Series([0, 1, 0, 1, 2], dtype=np.int64),
            }
        )
        expected["date"] = expected["date"].astype("M8[ns]")
        rhs = df.loc[0:2]
        rhs.index = df.index[2:5]
        df.loc[2:4] = rhs
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "indexer", [["A"], slice(None, "A", None), np.array(["A"])]
    )
    @pytest.mark.parametrize("value", [["Z"], np.array(["Z"])])
    def test_loc_setitem_with_scalar_index(self, indexer, value):
        # GH #19474
        # assigning like "df.loc[0, ['A']] = ['Z']" should be evaluated
        # elementwisely, not using "setter('A', ['Z'])".

        # Set object dtype to avoid upcast when setting 'Z'
        df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"]).astype({"A": object})
        df.loc[0, indexer] = value
        result = df.loc[0, "A"]

        assert is_scalar(result) and result == "Z"

    @pytest.mark.parametrize(
        "index,box,expected",
        [
            (
                ([0, 2], ["A", "B", "C", "D"]),
                7,
                pd.DataFrame(
                    [[7, 7, 7, 7], [3, 4, np.nan, np.nan], [7, 7, 7, 7]],
                    columns=["A", "B", "C", "D"],
                ),
            ),
            (
                (1, ["C", "D"]),
                [7, 8],
                pd.DataFrame(
                    [[1, 2, np.nan, np.nan], [3, 4, 7, 8], [5, 6, np.nan, np.nan]],
                    columns=["A", "B", "C", "D"],
                ),
            ),
            (
                (1, ["A", "B", "C"]),
                np.array([7, 8, 9], dtype=np.int64),
                pd.DataFrame(
                    [[1, 2, np.nan], [7, 8, 9], [5, 6, np.nan]], columns=["A", "B", "C"]
                ),
            ),
            (
                (slice(1, 3, None), ["B", "C", "D"]),
                [[7, 8, 9], [10, 11, 12]],
                pd.DataFrame(
                    [[1, 2, np.nan, np.nan], [3, 7, 8, 9], [5, 10, 11, 12]],
                    columns=["A", "B", "C", "D"],
                ),
            ),
            (
                (slice(1, 3, None), ["C", "A", "D"]),
                np.array([[7, 8, 9], [10, 11, 12]], dtype=np.int64),
                pd.DataFrame(
                    [[1, 2, np.nan, np.nan], [8, 4, 7, 9], [11, 6, 10, 12]],
                    columns=["A", "B", "C", "D"],
                ),
            ),
            (
                (slice(None, None, None), ["A", "C"]),
                pd.DataFrame([[7, 8], [9, 10], [11, 12]], columns=["A", "C"]),
                pd.DataFrame(
                    [[7, 2, 8], [9, 4, 10], [11, 6, 12]], columns=["A", "B", "C"]
                ),
            ),
        ],
    )
    def test_loc_setitem_missing_columns(self, index, box, expected):
        # GH 29334
        df = pd.DataFrame([[1, 2], [3, 4], [5, 6]], columns=["A", "B"])

        df.loc[index] = box
        tm.assert_frame_equal(df, expected)

    def test_loc_coercion(self):
        # GH#12411
        df = pd.DataFrame(
            {"date": [pd.Timestamp("20130101").tz_localize("UTC"), pd.NaT]}
        )
        expected = df.dtypes

        result = df.iloc[[0]]
        tm.assert_series_equal(result.dtypes, expected)

        result = df.iloc[[1]]
        tm.assert_series_equal(result.dtypes, expected)

    def test_loc_coercion2(self):
        # GH#12045
        df = pd.DataFrame({"date": [datetime(2012, 1, 1), datetime(1012, 1, 2)]})
        expected = df.dtypes

        result = df.iloc[[0]]
        tm.assert_series_equal(result.dtypes, expected)

        result = df.iloc[[1]]
        tm.assert_series_equal(result.dtypes, expected)

    def test_loc_coercion3(self):
        # GH#11594
        df = pd.DataFrame({"text": ["some words"] + [None] * 9})
        expected = df.dtypes

        result = df.iloc[0:2]
        tm.assert_series_equal(result.dtypes, expected)

        result = df.iloc[3:]
        tm.assert_series_equal(result.dtypes, expected)

    def test_setitem_new_key_tz(self, indexer_sl):
        # GH#12862 should not raise on assigning the second value
        vals = [
            pd.to_datetime(42).tz_localize("UTC"),
            pd.to_datetime(666).tz_localize("UTC"),
        ]
        expected = pd.Series(vals, index=pd.Index(["foo", "bar"]))

        ser = pd.Series(dtype=object)
        indexer_sl(ser)["foo"] = vals[0]
        indexer_sl(ser)["bar"] = vals[1]

        tm.assert_series_equal(ser, expected)

    def test_loc_non_unique(self):
        # GH3659
        # non-unique indexer with loc slice
        # https://groups.google.com/forum/?fromgroups#!topic/pydata/zTm2No0crYs

        # these are going to raise because we are non monotonic
        df = pd.DataFrame(
            {"A": [1, 2, 3, 4, 5, 6], "B": [3, 4, 5, 6, 7, 8]}, index=[0, 1, 0, 1, 2, 3]
        )
        msg = "'Cannot get left slice bound for non-unique label: 1'"
        with pytest.raises(KeyError, match=msg):
            df.loc[1:]
        msg = "'Cannot get left slice bound for non-unique label: 0'"
        with pytest.raises(KeyError, match=msg):
            df.loc[0:]
        msg = "'Cannot get left slice bound for non-unique label: 1'"
        with pytest.raises(KeyError, match=msg):
            df.loc[1:2]

        # monotonic are ok
        df = pd.DataFrame(
            {"A": [1, 2, 3, 4, 5, 6], "B": [3, 4, 5, 6, 7, 8]}, index=[0, 1, 0, 1, 2, 3]
        ).sort_index(axis=0)
        result = df.loc[1:]
        expected = pd.DataFrame(
            {"A": [2, 4, 5, 6], "B": [4, 6, 7, 8]}, index=[1, 1, 2, 3]
        )
        tm.assert_frame_equal(result, expected)

        result = df.loc[0:]
        tm.assert_frame_equal(result, df)

        result = df.loc[1:2]
        expected = pd.DataFrame({"A": [2, 4, 5], "B": [4, 6, 7]}, index=[1, 1, 2])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.arm_slow
    @pytest.mark.slow
    @pytest.mark.parametrize("length, l2", [[900, 100], [900000, 100000]])
    def test_loc_non_unique_memory_error(self, length, l2):
        # GH 4280
        # non_unique index with a large selection triggers a memory error

        columns = list("ABCDEFG")

        df = pd.concat(
            [
                pd.DataFrame(
                    np.random.default_rng(2).standard_normal((length, len(columns))),
                    index=np.arange(length),
                    columns=columns,
                ),
                pd.DataFrame(
                    np.ones((l2, len(columns))), index=[0] * l2, columns=columns
                ),
            ]
        )

        assert df.index.is_unique is False

        mask = np.arange(l2)
        result = df.loc[mask]
        expected = pd.concat(
            [
                df.take([0]),
                pd.DataFrame(
                    np.ones((len(mask), len(columns))),
                    index=[0] * len(mask),
                    columns=columns,
                ),
                df.take(mask[1:]),
            ]
        )
        tm.assert_frame_equal(result, expected)

    def test_loc_name(self):
        # GH 3880
        df = pd.DataFrame([[1, 1], [1, 1]])
        df.index.name = "index_name"
        result = df.iloc[[0, 1]].index.name
        assert result == "index_name"

        result = df.loc[[0, 1]].index.name
        assert result == "index_name"

    def test_loc_empty_list_indexer_is_ok(self):
        df = pd.DataFrame(
            np.ones((5, 2)),
            index=pd.Index([f"i-{i}" for i in range(5)], name="a"),
            columns=pd.Index([f"i-{i}" for i in range(2)], name="a"),
        )
        # vertical empty
        tm.assert_frame_equal(
            df.loc[:, []], df.iloc[:, :0], check_index_type=True, check_column_type=True
        )
        # horizontal empty
        tm.assert_frame_equal(
            df.loc[[], :], df.iloc[:0, :], check_index_type=True, check_column_type=True
        )
        # horizontal empty
        tm.assert_frame_equal(
            df.loc[[]], df.iloc[:0, :], check_index_type=True, check_column_type=True
        )

    def test_identity_slice_returns_new_object(self):
        # GH13873

        original_df = pd.DataFrame({"a": [1, 2, 3]})
        sliced_df = original_df.loc[:]
        assert sliced_df is not original_df
        assert original_df[:] is not original_df
        assert original_df.loc[:, :] is not original_df

        # should be a shallow copy
        assert np.shares_memory(original_df["a"]._values, sliced_df["a"]._values)

        # Setting using .loc[:, "a"] sets inplace so alters both sliced and orig
        # depending on CoW
        original_df.loc[:, "a"] = [4, 4, 4]
        assert (sliced_df["a"] == [1, 2, 3]).all()

        # These should not return copies
        df = pd.DataFrame(np.random.default_rng(2).standard_normal((10, 4)))
        assert df[0] is not df.loc[:, 0]

        # Same tests for Series
        original_series = pd.Series([1, 2, 3, 4, 5, 6])
        sliced_series = original_series.loc[:]
        assert sliced_series is not original_series
        assert original_series[:] is not original_series

        original_series[:3] = [7, 8, 9]
        assert all(sliced_series[:3] == [1, 2, 3])

    def test_loc_copy_vs_view(self, request):
        # GH 15631
        x = pd.DataFrame(zip(range(3), range(3), strict=True), columns=["a", "b"])

        y = x.copy()
        q = y.loc[:, "a"]
        q += 2

        tm.assert_frame_equal(x, y)

        z = x.copy()
        q = z.loc[x.index, "a"]
        q += 2

        tm.assert_frame_equal(x, z)

    def test_loc_uint64(self):
        # GH20722
        # Test whether loc accept uint64 max value as index.
        umax = np.iinfo("uint64").max
        ser = pd.Series([1, 2], index=[umax - 1, umax])

        result = ser.loc[umax - 1]
        expected = ser.iloc[0]
        assert result == expected

        result = ser.loc[[umax - 1]]
        expected = ser.iloc[[0]]
        tm.assert_series_equal(result, expected)

        result = ser.loc[[umax - 1, umax]]
        tm.assert_series_equal(result, ser)

    def test_loc_uint64_disallow_negative(self):
        # GH#41775
        umax = np.iinfo("uint64").max
        ser = pd.Series([1, 2], index=[umax - 1, umax])

        with pytest.raises(KeyError, match="-1"):
            # don't wrap around
            ser.loc[-1]

        with pytest.raises(KeyError, match="-1"):
            # don't wrap around
            ser.loc[[-1]]

    def test_loc_setitem_empty_append_expands_rows(self):
        # GH6173, various appends to an empty dataframe

        data = [1, 2, 3]
        expected = pd.DataFrame(
            {"x": data, "y": np.array([np.nan] * len(data), dtype=object)}
        )

        # appends to fit length of data
        df = pd.DataFrame(columns=["x", "y"])
        df.loc[:, "x"] = data
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_empty_append_expands_rows_mixed_dtype(self):
        # GH#37932 same as test_loc_setitem_empty_append_expands_rows
        #  but with mixed dtype so we go through take_split_path
        data = [1, 2, 3]
        expected = pd.DataFrame(
            {"x": data, "y": np.array([np.nan] * len(data), dtype=object)}
        )

        df = pd.DataFrame(columns=["x", "y"])
        df["x"] = df["x"].astype(np.int64)
        df.loc[:, "x"] = data
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("dtype", [object, "int64", "Int64"])
    @pytest.mark.parametrize("method, key", [("loc", "x"), ("iloc", 0)])
    @pytest.mark.parametrize("box", [list, tuple, np.array, pd.Series])
    def test_setitem_empty_append_expands_rows_length_one(
        self, dtype, method, key, box
    ):
        # GH#56203 a length-1 value enlarges like a longer one would, instead of
        #  being broadcast into zero rows
        df = pd.DataFrame({"x": [], "y": []}, dtype=dtype)
        getattr(df, method)[:, key] = box([7])

        if dtype == "Int64":
            x_dtype = dtype
        elif box is np.array:
            # platform default int, int32 on 32-bit
            x_dtype = np.array([7]).dtype
        else:
            x_dtype = "int64"
        expected = pd.DataFrame(
            {
                "x": pd.Series([7], dtype=x_dtype),
                "y": pd.Series([], dtype=dtype).reindex([0]),
            }
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_empty_frame_scalar_changes_dtype(self):
        # an incompatible scalar on an empty frame swaps the column dtype like
        #  __setitem__ instead of raising, since there is no data to upcast
        df = pd.DataFrame({"x": [], "y": []}, dtype="int64")
        df.loc[:, "x"] = "abc"

        expected = pd.DataFrame({"x": [], "y": []}, dtype="int64")
        expected["x"] = "abc"
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_empty_append_single_value(self):
        # only appends one value
        expected = pd.DataFrame({"x": [1.0], "y": [np.nan]})
        df = pd.DataFrame(columns=["x", "y"], dtype=float)
        df.loc[0, "x"] = expected.loc[0, "x"]
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_empty_append_raises(self):
        # GH6173, various appends to an empty dataframe

        data = [1, 2]
        df = pd.DataFrame(columns=["x", "y"])
        df.index = df.index.astype(np.int64)
        msg = r"None of .*Index.* are in the \[index\]"
        with pytest.raises(KeyError, match=msg):
            df.loc[[0, 1], "x"] = data

        msg = "setting an array element with a sequence."
        with pytest.raises(ValueError, match=msg):
            df.loc[0:2, "x"] = data

    def test_indexing_zerodim_np_array(self):
        # GH24924
        df = pd.DataFrame([[1, 2], [3, 4]])
        result = df.loc[np.array(0)]
        s = pd.Series([1, 2], name=0)
        tm.assert_series_equal(result, s)

    def test_series_indexing_zerodim_np_array(self):
        # GH24924
        s = pd.Series([1, 2])
        result = s.loc[np.array(0)]
        assert result == 1

    @pytest.mark.parametrize(
        "key, scalar_key, columns",
        [
            (np.array(1), 1, ["a", "b"]),
            ((np.array(1), "a"), (1, "a"), ["a", "b"]),
            ((np.array(1), np.array(10)), (1, 10), [10, 20]),
            (lambda d: np.array(1), 1, ["a", "b"]),
            ((lambda d: np.array(1), "a"), (1, "a"), ["a", "b"]),
        ],
    )
    def test_setitem_zerodim_np_array(self, key, scalar_key, columns):
        # GH#70256
        df = pd.DataFrame(
            [[1, 4], [2, 5], [3, 6]],
            columns=columns,
            dtype="Int64",
        )
        expected = df.copy()

        expected.loc[scalar_key] = 9
        df.loc[key] = 9

        tm.assert_frame_equal(df, expected)

    def test_setitem_zerodim_np_array_mixed_dtype(self):
        # GH#70256
        df = pd.DataFrame(
            {
                "a": [1, 2, 3],
                "b": ["x", "y", "z"],
            }
        )
        expected = df.copy()

        expected.loc[1] = [9, "changed"]
        df.loc[np.array(1)] = [9, "changed"]

        tm.assert_frame_equal(df, expected)

    def test_loc_reverse_assignment(self):
        # GH26939
        data = [1, 2, 3, 4, 5, 6] + [None] * 4
        expected = pd.Series(data, index=range(2010, 2020))

        result = pd.Series(index=range(2010, 2020), dtype=np.float64)
        result.loc[2015:2010:-1] = [6, 5, 4, 3, 2, 1]

        tm.assert_series_equal(result, expected)

    def test_loc_setitem_str_to_small_float_conversion_type(self, using_infer_string):
        # GH#20388

        col_data = [str(np.random.default_rng(2).random() * 1e-12) for _ in range(5)]
        result = pd.DataFrame(col_data, columns=["A"])
        expected = pd.DataFrame(col_data, columns=["A"])
        tm.assert_frame_equal(result, expected)

        # assigning with loc/iloc attempts to set the values inplace, which
        #  in this case is successful
        if using_infer_string:
            with pytest.raises(TypeError, match="Invalid value"):
                result.loc[result.index, "A"] = [float(x) for x in col_data]
        else:
            result.loc[result.index, "A"] = [float(x) for x in col_data]
            expected = pd.DataFrame(col_data, columns=["A"], dtype=float).astype(object)
            tm.assert_frame_equal(result, expected)

        # assigning the entire column using __setitem__ swaps in the new array
        # GH#38896
        result["A"] = [float(x) for x in col_data]
        expected = pd.DataFrame(col_data, columns=["A"], dtype=float)
        tm.assert_frame_equal(result, expected)

    def test_loc_getitem_time_object(self, frame_or_series):
        rng = pd.date_range("1/1/2000", "1/5/2000", freq="5min")
        mask = (rng.hour == 9) & (rng.minute == 30)

        obj = pd.DataFrame(
            np.random.default_rng(2).standard_normal((len(rng), 3)), index=rng
        )
        obj = tm.get_obj(obj, frame_or_series)

        result = obj.loc[time(9, 30)]
        exp = obj.loc[mask]
        tm.assert_equal(result, exp)

        chunk = obj.loc["1/4/2000":]
        result = chunk.loc[time(9, 30)]
        expected = result[-1:]

        # Without resetting the freqs, these are 5 min and 1440 min, respectively
        result.index = result.index._with_freq(None)
        expected.index = expected.index._with_freq(None)
        tm.assert_equal(result, expected)

    @pytest.mark.parametrize("spmatrix_t", ["coo_matrix", "csc_matrix", "csr_matrix"])
    @pytest.mark.parametrize("dtype", [np.complex128, np.float64, np.int64, bool])
    def test_loc_getitem_range_from_spmatrix(self, spmatrix_t, dtype):
        sp_sparse = pytest.importorskip("scipy.sparse")

        spmatrix_t = getattr(sp_sparse, spmatrix_t)

        # The bug is triggered by a sparse matrix with purely sparse columns.  So the
        # recipe below generates a rectangular matrix of dimension (5, 7) where all the
        # diagonal cells are ones, meaning the last two columns are purely sparse.
        rows, cols = 5, 7
        spmatrix = spmatrix_t(np.eye(rows, cols, dtype=dtype), dtype=dtype)
        df = pd.DataFrame.sparse.from_spmatrix(spmatrix)

        # regression test for GH#34526
        itr_idx = range(2, rows)
        result = df.loc[itr_idx].values
        expected = spmatrix.toarray()[itr_idx]
        tm.assert_numpy_array_equal(result, expected)

        # regression test for GH#34540
        result = df.loc[itr_idx].dtypes.values
        expected = np.full(cols, pd.SparseDtype(dtype, np.array(0, dtype=dtype).item()))
        tm.assert_numpy_array_equal(result, expected)

    def test_loc_getitem_listlike_all_retains_sparse(self):
        df = pd.DataFrame({"A": pd.array([0, 0], dtype=pd.SparseDtype("int64"))})
        result = df.loc[[0, 1]]
        tm.assert_frame_equal(result, df)

    def test_loc_getitem_sparse_frame(self):
        # GH34687
        sp_sparse = pytest.importorskip("scipy.sparse")

        df = pd.DataFrame.sparse.from_spmatrix(sp_sparse.eye(5))
        result = df.loc[range(2)]
        expected = pd.DataFrame(
            [[1.0, 0.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0, 0.0]],
            dtype=pd.SparseDtype("float64", 0.0),
        )
        tm.assert_frame_equal(result, expected)

        result = df.loc[range(2)].loc[range(1)]
        expected = pd.DataFrame(
            [[1.0, 0.0, 0.0, 0.0, 0.0]], dtype=pd.SparseDtype("float64", 0.0)
        )
        tm.assert_frame_equal(result, expected)

    def test_loc_getitem_sparse_series(self):
        # GH34687
        s = pd.Series([1.0, 0.0, 0.0, 0.0, 0.0], dtype=pd.SparseDtype("float64", 0.0))

        result = s.loc[range(2)]
        expected = pd.Series([1.0, 0.0], dtype=pd.SparseDtype("float64", 0.0))
        tm.assert_series_equal(result, expected)

        result = s.loc[range(3)].loc[range(2)]
        expected = pd.Series([1.0, 0.0], dtype=pd.SparseDtype("float64", 0.0))
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("indexer", ["loc", "iloc"])
    def test_getitem_single_row_sparse_df(self, indexer):
        # GH#46406
        df = pd.DataFrame(
            [[1.0, 0.0, 1.5], [0.0, 2.0, 0.0]], dtype=pd.SparseDtype(float)
        )
        result = getattr(df, indexer)[0]
        expected = pd.Series([1.0, 0.0, 1.5], dtype=pd.SparseDtype(float), name=0)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("key_type", [iter, np.array, pd.Series, pd.Index])
    def test_loc_getitem_iterable(self, float_frame, key_type):
        idx = key_type(["A", "B", "C"])
        result = float_frame.loc[:, idx]
        expected = float_frame.loc[:, ["A", "B", "C"]]
        tm.assert_frame_equal(result, expected)

    def test_loc_getitem_timedelta_0seconds(self):
        # GH#10583
        df = pd.DataFrame(np.random.default_rng(2).normal(size=(10, 4)))
        df.index = pd.timedelta_range(start="0s", periods=10, freq="s")
        expected = df.loc[pd.Timedelta("0s") :, :]
        result = df.loc["0s":, :]
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("val,expected", [(2**63 - 1, 1), (2**63, 2)])
    def test_loc_getitem_uint64_scalar(self, val, expected):
        # see GH#19399
        df = pd.DataFrame([1, 2], index=[2**63 - 1, 2**63])
        result = df.loc[val]
        expected = pd.Series([expected])
        expected.name = val
        tm.assert_series_equal(result, expected)

    def test_loc_setitem_int_label_with_float_index(self, float_numpy_dtype):
        # note labels are floats
        dtype = float_numpy_dtype
        ser = pd.Series(["a", "b", "c"], index=pd.Index([0, 0.5, 1], dtype=dtype))
        expected = ser.copy()

        ser.loc[1] = "zoo"
        expected.iloc[2] = "zoo"

        tm.assert_series_equal(ser, expected)

    @pytest.mark.parametrize(
        "indexer, expected",
        [
            # The test name is a misnomer in the 0 case as df.index[indexer]
            #  is a scalar.
            (0, [20, 1, 2, 3, 4, 5, 6, 7, 8, 9]),
            (slice(4, 8), [0, 1, 2, 3, 20, 20, 20, 20, 8, 9]),
            ([3, 5], [0, 1, 2, 20, 4, 20, 6, 7, 8, 9]),
        ],
    )
    def test_loc_setitem_listlike_with_timedelta64index(self, indexer, expected):
        # GH#16637
        tdi = pd.to_timedelta(range(10), unit="s")
        df = pd.DataFrame({"x": range(10)}, dtype="int64", index=tdi)

        df.loc[df.index[indexer], "x"] = 20

        expected = pd.DataFrame(
            expected,
            index=tdi,
            columns=["x"],
            dtype="int64",
        )

        tm.assert_frame_equal(expected, df)

    def test_loc_setitem_categorical_values_partial_column_slice(self):
        # Assigning a Category to parts of an int/... column uses the values of
        # the Categorical
        df = pd.DataFrame({"a": [1, 1, 1, 1, 1], "b": list("aaaaa")})
        with pytest.raises(TypeError, match="Invalid value"):
            df.loc[1:2, "a"] = pd.Categorical(["b", "b"], categories=["a", "b"])
            df.loc[2:3, "b"] = pd.Categorical(["b", "b"], categories=["a", "b"])

    def test_loc_setitem_single_row_categorical(self, using_infer_string):
        # GH#25495
        df = pd.DataFrame({"Alpha": ["a"], "Numeric": [0]})
        categories = pd.Categorical(df["Alpha"], categories=["a", "b", "c"])

        # pre-2.0 this swapped in a new array, in 2.0 it operates inplace,
        #  consistent with non-split-path
        df.loc[:, "Alpha"] = categories

        result = df["Alpha"]
        expected = pd.Series(categories, index=df.index, name="Alpha").astype(
            object if not using_infer_string else "str"
        )
        tm.assert_series_equal(result, expected)

        # double-check that the non-loc setting retains categoricalness
        df["Alpha"] = categories
        tm.assert_series_equal(df["Alpha"], pd.Series(categories, name="Alpha"))

    def test_loc_setitem_datetime_coercion(self):
        # GH#1048
        df = pd.DataFrame({"c": [pd.Timestamp("2010-10-01")] * 3})
        df.loc[0:1, "c"] = np.datetime64("2008-08-08")
        assert pd.Timestamp("2008-08-08") == df.loc[0, "c"]
        assert pd.Timestamp("2008-08-08") == df.loc[1, "c"]
        with pytest.raises(TypeError, match="Invalid value"):
            df.loc[2, "c"] = date(2005, 5, 5)

    @pytest.mark.parametrize("idxer", ["var", ["var"]])
    def test_loc_setitem_datetimeindex_tz(self, idxer, tz_naive_fixture):
        # GH#11365
        tz = tz_naive_fixture
        idx = pd.date_range(start="2015-07-12", periods=3, freq="h", tz=tz)
        expected = pd.DataFrame(1.2, index=idx, columns=["var"])
        # if result started off with object dtype, then the .loc.__setitem__
        #  below would retain object dtype
        result = pd.DataFrame(index=idx, columns=["var"], dtype=np.float64)
        # See https://github.com/pandas-dev/pandas/issues/56223
        result.loc[:, idxer] = expected
        tm.assert_frame_equal(result, expected)

    def test_loc_setitem_time_key(self):
        index = pd.date_range("2012-01-01", "2012-01-05", freq="30min")
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((len(index), 5)), index=index
        )
        akey = time(12, 0, 0)
        bkey = slice(time(13, 0, 0), time(14, 0, 0))
        ainds = [24, 72, 120, 168]
        binds = [26, 27, 28, 74, 75, 76, 122, 123, 124, 170, 171, 172]

        result = df.copy()
        result.loc[akey] = 0
        result = result.loc[akey]
        expected = df.loc[akey].copy()
        expected.loc[:] = 0
        tm.assert_frame_equal(result, expected)

        result = df.copy()
        result.loc[akey] = 0
        result.loc[akey] = df.iloc[ainds]
        tm.assert_frame_equal(result, df)

        result = df.copy()
        result.loc[bkey] = 0
        result = result.loc[bkey]
        expected = df.loc[bkey].copy()
        expected.loc[:] = 0
        tm.assert_frame_equal(result, expected)

        result = df.copy()
        result.loc[bkey] = 0
        result.loc[bkey] = df.iloc[binds]
        tm.assert_frame_equal(result, df)

    @pytest.mark.parametrize("key", ["A", ["A"], ("A", slice(None))])
    def test_loc_setitem_unsorted_multiindex_columns(self, key):
        # GH#38601
        mi = pd.MultiIndex.from_tuples([("A", 4), ("B", "3"), ("A", "2")])
        df = pd.DataFrame([[1, 2, 3], [4, 5, 6]], columns=mi)
        obj = df.copy()
        obj.loc[:, key] = np.zeros((2, 2), dtype="int64")
        expected = pd.DataFrame([[0, 2, 0], [0, 5, 0]], columns=mi)
        tm.assert_frame_equal(obj, expected)

        df = df.sort_index(axis=1)
        df.loc[:, key] = np.zeros((2, 2), dtype="int64")
        expected = expected.sort_index(axis=1)
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_uint_drop(self, any_int_numpy_dtype):
        # see GH#18311
        # assigning series.loc[0] = 4 changed series.dtype to int
        series = pd.Series([1, 2, 3], dtype=any_int_numpy_dtype)
        series.loc[0] = 4
        expected = pd.Series([4, 2, 3], dtype=any_int_numpy_dtype)
        tm.assert_series_equal(series, expected)

    def test_loc_setitem_td64_non_nano(self):
        # GH#14155
        ser = pd.Series(10 * [np.timedelta64(10, "m")])
        ser.loc[[1, 2, 3]] = np.timedelta64(20, "m")
        expected = pd.Series(10 * [np.timedelta64(10, "m")])
        expected.loc[[1, 2, 3]] = pd.Timedelta(np.timedelta64(20, "m"))
        tm.assert_series_equal(ser, expected)

    def test_loc_setitem_2d_to_1d_raises(self):
        data = np.random.default_rng(2).standard_normal((2, 2))
        # float64 dtype to avoid upcast when trying to set float data
        ser = pd.Series(range(2), dtype="float64")

        msg = "setting an array element with a sequence."
        with pytest.raises(ValueError, match=msg):
            ser.loc[range(2)] = data

        with pytest.raises(ValueError, match=msg):
            ser.loc[:] = data

    def test_loc_getitem_interval_index(self):
        # GH#19977
        index = pd.interval_range(start=0, periods=3)
        df = pd.DataFrame(
            [[1, 2, 3], [4, 5, 6], [7, 8, 9]], index=index, columns=["A", "B", "C"]
        )

        expected = 1
        result = df.loc[0.5, "A"]
        tm.assert_almost_equal(result, expected)

    def test_loc_getitem_interval_index2(self):
        # GH#19977
        index = pd.interval_range(start=0, periods=3, closed="both")
        df = pd.DataFrame(
            [[1, 2, 3], [4, 5, 6], [7, 8, 9]], index=index, columns=["A", "B", "C"]
        )

        index_exp = pd.interval_range(start=0, periods=2, freq=1, closed="both")
        expected = pd.Series([1, 4], index=index_exp, name="A")
        result = df.loc[1, "A"]
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("tpl", [(1,), (1, 2)])
    def test_loc_getitem_index_single_double_tuples(self, tpl):
        # GH#20991
        idx = pd.Index(
            [(1,), (1, 2)],
            name="A",
            tupleize_cols=False,
        )
        df = pd.DataFrame(index=idx)

        result = df.loc[[tpl]]
        idx = pd.Index([tpl], name="A", tupleize_cols=False)
        expected = pd.DataFrame(index=idx)
        tm.assert_frame_equal(result, expected)

    def test_loc_getitem_index_namedtuple(self):
        IndexType = namedtuple("IndexType", ["a", "b"])
        idx1 = IndexType("foo", "bar")
        idx2 = IndexType("baz", "bof")
        index = pd.Index([idx1, idx2], name="composite_index", tupleize_cols=False)
        df = pd.DataFrame([(1, 2), (3, 4)], index=index, columns=["A", "B"])

        result = df.loc[IndexType("foo", "bar")]["A"]
        assert result == 1

    def test_loc_getitem_tuple_label_flat_index(self):
        # GH#21574 a tuple label of a non-MultiIndex is one label, not a list
        idx = pd.Index([("a", "1"), ("a", "2"), ("b", "1")], tupleize_cols=False)
        df = pd.DataFrame({"x": [1, 2, 3], "y": [4, 5, 6]}, index=idx)
        key = ("a", "2")

        assert df.loc[key, "x"] == 2
        tm.assert_series_equal(df.loc[key, :], df.iloc[1])
        tm.assert_series_equal(df.loc[key, ["x"]], df.iloc[1, [0]])
        assert df["x"].loc[key] == 2
        assert df["x"].loc[key,] == 2
        assert df.T.loc["x", key] == 2
        tm.assert_series_equal(df.T.loc[:, key], df.T.iloc[:, 1])

        both = pd.DataFrame([[1, 2], [3, 4]], index=idx[:2], columns=idx[1:])
        assert both.loc[key, ("b", "1")] == 4

        dups = df.iloc[[0, 1, 1]]
        tm.assert_series_equal(dups.loc[key, "x"], dups["x"].iloc[1:])
        tm.assert_series_equal(dups["x"].loc[key], dups["x"].iloc[1:])

        # longer than ndim, so not a (row, column) pair
        idx3 = pd.Index([(1, 2, 3), (4, 5, 6)], tupleize_cols=False)
        df3 = pd.DataFrame({"x": [1, 2], "y": [3, 4]}, index=idx3)
        tm.assert_series_equal(df3.loc[(1, 2, 3)], df3.iloc[0])
        both3 = pd.DataFrame([[1, 2], [3, 4]], index=idx3, columns=idx3)
        tm.assert_series_equal(both3.loc(axis=1)[(1, 2, 3)], both3.iloc[:, 0])

    def test_loc_getitem_tuple_label_flat_index_elements_also_labels(self):
        # GH#21574 the tuple label wins, as with Series.__getitem__
        ser = pd.Series(
            [10, 20, 30], index=pd.Index([(1, 2), 1, 2], tupleize_cols=False)
        )
        assert ser.loc[(1, 2)] == ser[(1, 2)] == 10
        assert ser.to_frame("a").loc[(1, 2), "a"] == 10

        # same on columns
        df = ser.to_frame().T
        tm.assert_series_equal(df.loc[:, (1, 2)], df[(1, 2)])
        df.loc[:, (1, 2)] = 0
        expected = pd.DataFrame([[0, 20, 30]], columns=ser.index)
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_tuple_label_flat_index(self):
        # GH#21574
        idx = pd.Index([("a", "1"), ("a", "2"), ("b", "1")], tupleize_cols=False)
        df = pd.DataFrame({"x": [1, 2, 3], "y": [4, 5, 6]}, index=idx)
        key = ("a", "2")

        df.loc[key, "x"] = 10
        df.loc[key, ["y"]] = 20
        expected = pd.DataFrame({"x": [1, 10, 3], "y": [4, 20, 6]}, index=idx)
        tm.assert_frame_equal(df, expected)

        ser = df["x"].copy()
        ser.loc[key] = 30
        tm.assert_series_equal(ser, pd.Series([1, 30, 3], index=idx, name="x"))

        # on columns
        df_t = expected.T
        df_t.loc["x", key] = 40
        df_t.loc[:, ("b", "1")] = 50
        expected_t = pd.DataFrame(
            [[1, 40, 50], [4, 20, 50]], index=["x", "y"], columns=idx
        )
        tm.assert_frame_equal(df_t, expected_t)

        both = pd.DataFrame([[1, 2], [3, 4]], index=idx[:2], columns=idx[1:])
        both.loc[key, ("b", "1")] = 0
        expected_both = pd.DataFrame([[1, 2], [3, 0]], index=idx[:2], columns=idx[1:])
        tm.assert_frame_equal(both, expected_both)

    def test_loc_setitem_tuple_label_flat_index_duplicates(self):
        # GH#21574 non-contiguous duplicates give get_loc a boolean mask
        idx = pd.Index([("a", "1"), ("b", "1"), ("a", "1")], tupleize_cols=False)
        key = ("a", "1")
        df = pd.DataFrame({"x": [1, 2, 3]}, index=idx)
        ser = df["x"].copy()

        df.loc[key, "x"] = [7, 8]
        df.loc[key, "x"] += 1
        tm.assert_frame_equal(df, pd.DataFrame({"x": [8, 2, 9]}, index=idx))

        ser.loc[key] = [7, 8]
        ser.loc[key] += 1
        tm.assert_series_equal(ser, pd.Series([8, 2, 9], index=idx, name="x"))

    def test_loc_setitem_single_column_mixed(self, using_infer_string):
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((5, 3)),
            index=["a", "b", "c", "d", "e"],
            columns=["foo", "bar", "baz"],
        )
        df["str"] = "qux"
        df.loc[df.index[::2], "str"] = np.nan
        expected = pd.Series(
            [np.nan, "qux", np.nan, "qux", np.nan],
            dtype=object if not using_infer_string else "str",
        ).values
        tm.assert_almost_equal(df["str"].values, expected)

    def test_loc_setitem_cast2(self):
        # GH#7704
        # dtype conversion on setting
        df = pd.DataFrame(
            np.random.default_rng(2).random((30, 3)), columns=tuple("ABC")
        )
        df["event"] = np.nan
        with pytest.raises(TypeError, match="Invalid value"):
            df.loc[10, "event"] = "foo"

    def test_loc_setitem_cast3(self):
        # Test that data type is preserved . GH#5782
        df = pd.DataFrame({"one": np.arange(6, dtype=np.int8)})
        df.loc[1, "one"] = 6
        assert df.dtypes.one == np.dtype(np.int8)
        df.one = np.int8(7)
        assert df.dtypes.one == np.dtype(np.int8)

    def test_loc_setitem_range_key(self, frame_or_series):
        # GH#45479 don't treat range key as positional
        obj = frame_or_series(range(5), index=[3, 4, 1, 0, 2])

        values = [9, 10, 11]
        if obj.ndim == 2:
            values = [[9], [10], [11]]

        obj.loc[range(3)] = values

        expected = frame_or_series([0, 1, 10, 9, 11], index=obj.index)
        tm.assert_equal(obj, expected)

    def test_loc_setitem_numpy_frame_categorical_value(self):
        # GH#52927
        df = pd.DataFrame({"a": [1, 1, 1, 1, 1], "b": ["a", "a", "a", "a", "a"]})
        df.loc[1:2, "a"] = pd.Categorical([2, 2], categories=[1, 2])

        expected = pd.DataFrame({"a": [1, 2, 2, 1, 1], "b": ["a", "a", "a", "a", "a"]})
        tm.assert_frame_equal(df, expected)

    def test_loc_with_nat_in_tzaware_index(self):
        # GH#54409
        timestamp = pd.to_datetime("2023-01-01", utc=True)
        df = pd.DataFrame(
            {
                "index": pd.Series([pd.NaT, timestamp]),
                "value": pd.Series([0, 1]),
            }
        ).set_index("index")

        # Works fine when mixing NaT and valid values
        result = df.loc[
            pd.Series([pd.NaT, timestamp, timestamp], dtype=df.index.dtype),
            "value",
        ]
        expected = [0, 1, 1]
        assert result.tolist() == expected

        # Regression check: all-NaT lookup should return [0], not raise
        result = df.loc[
            pd.Series([pd.NaT], dtype=df.index.dtype),
            "value",
        ]
        assert result.tolist() == [0]


class TestLocWithEllipsis:
    @pytest.fixture
    def indexer(self, indexer_li):
        # Test iloc while we're here
        return indexer_li

    @pytest.fixture
    def obj(self, series_with_simple_index, frame_or_series):
        obj = series_with_simple_index
        if frame_or_series is not pd.Series:
            obj = obj.to_frame()
        return obj

    def test_loc_iloc_getitem_ellipsis(self, obj, indexer):
        result = indexer(obj)[...]
        tm.assert_equal(result, obj)

    def test_loc_iloc_getitem_leading_ellipses(self, series_with_simple_index, indexer):
        obj = series_with_simple_index
        key = 0 if (indexer is tm.iloc or len(obj) == 0) else obj.index[0]

        if indexer is tm.loc and obj.index.inferred_type == "boolean":
            # passing [False] will get interpreted as a boolean mask
            # TODO: should it?  unambiguous when lengths dont match?
            return
        if indexer is tm.loc and isinstance(obj.index, pd.MultiIndex):
            msg = "MultiIndex does not support indexing with Ellipsis"
            with pytest.raises(NotImplementedError, match=msg):
                result = indexer(obj)[..., [key]]

        elif len(obj) != 0:
            result = indexer(obj)[..., [key]]
            expected = indexer(obj)[[key]]
            tm.assert_series_equal(result, expected)

        key2 = 0 if indexer is tm.iloc else obj.name
        df = obj.to_frame()
        result = indexer(df)[..., [key2]]
        expected = indexer(df)[:, [key2]]
        tm.assert_frame_equal(result, expected)

    def test_loc_iloc_getitem_ellipses_only_one_ellipsis(self, obj, indexer):
        # GH37750
        key = 0 if (indexer is tm.iloc or len(obj) == 0) else obj.index[0]

        with pytest.raises(IndexingError, match=_one_ellipsis_message):
            indexer(obj)[..., ...]

        with pytest.raises(IndexingError, match=_one_ellipsis_message):
            indexer(obj)[..., [key], ...]

        with pytest.raises(IndexingError, match=_one_ellipsis_message):
            indexer(obj)[..., ..., key]

        # one_ellipsis_message takes precedence over "Too many indexers"
        #  only when the first key is Ellipsis
        with pytest.raises(IndexingError, match="Too many indexers"):
            indexer(obj)[key, ..., ...]


class TestLocWithMultiIndex:
    @pytest.mark.parametrize(
        "keys, expected",
        [
            (["b", "a"], [["b", "b", "a", "a"], [1, 2, 1, 2]]),
            (["a", "b"], [["a", "a", "b", "b"], [1, 2, 1, 2]]),
            ((["a", "b"], [1, 2]), [["a", "a", "b", "b"], [1, 2, 1, 2]]),
            ((["a", "b"], [2, 1]), [["a", "a", "b", "b"], [2, 1, 2, 1]]),
            ((["b", "a"], [2, 1]), [["b", "b", "a", "a"], [2, 1, 2, 1]]),
            ((["b", "a"], [1, 2]), [["b", "b", "a", "a"], [1, 2, 1, 2]]),
            ((["c", "a"], [2, 1]), [["c", "a", "a"], [1, 2, 1]]),
        ],
    )
    @pytest.mark.parametrize("dim", ["index", "columns"])
    def test_loc_getitem_multilevel_index_order(self, dim, keys, expected):
        # GH#22797
        # Try to respect order of keys given for MultiIndex.loc
        kwargs = {
            dim: pd.MultiIndex.from_arrays([["c", "a", "a", "b", "b"], [1, 1, 2, 1, 2]])
        }
        df = pd.DataFrame(np.arange(25).reshape(5, 5), **kwargs)
        exp_index = pd.MultiIndex.from_arrays(expected)
        if dim == "index":
            res = df.loc[keys, :]
            tm.assert_index_equal(res.index, exp_index)
        elif dim == "columns":
            res = df.loc[:, keys]
            tm.assert_index_equal(res.columns, exp_index)

    def test_loc_preserve_names(self, multiindex_year_month_day_dataframe_random_data):
        ymd = multiindex_year_month_day_dataframe_random_data

        result = ymd.loc[2000]
        result2 = ymd["A"].loc[2000]
        assert result.index.names == ymd.index.names[1:]
        assert result2.index.names == ymd.index.names[1:]

        result = ymd.loc[2000, 2]
        result2 = ymd["A"].loc[2000, 2]
        assert result.index.name == ymd.index.names[2]
        assert result2.index.name == ymd.index.names[2]

    def test_loc_getitem_multiindex_nonunique_len_zero(self):
        # GH#13691
        mi = pd.MultiIndex.from_product([[0], [1, 1]])
        ser = pd.Series(0, index=mi)

        res = ser.loc[[]]

        expected = ser[:0]
        tm.assert_series_equal(res, expected)

        res2 = ser.loc[ser.iloc[0:0]]
        tm.assert_series_equal(res2, expected)

    def test_loc_getitem_access_none_value_in_multiindex(self):
        # GH#34318: test that you can access a None value using .loc
        #  through a Multiindex

        ser = pd.Series([None], pd.MultiIndex.from_arrays([["Level1"], ["Level2"]]))
        result = ser.loc[("Level1", "Level2")]
        assert result is None

        midx = pd.MultiIndex.from_product([["Level1"], ["Level2_a", "Level2_b"]])
        ser = pd.Series([None] * len(midx), dtype=object, index=midx)
        result = ser.loc[("Level1", "Level2_a")]
        assert result is None

        ser = pd.Series([1] * len(midx), dtype=object, index=midx)
        result = ser.loc[("Level1", "Level2_a")]
        assert result == 1

    def test_loc_setitem_multiindex_slice(self):
        # GH 34870

        index = pd.MultiIndex.from_tuples(
            zip(
                ["bar", "bar", "baz", "baz", "foo", "foo", "qux", "qux"],
                ["one", "two", "one", "two", "one", "two", "one", "two"],
                strict=True,
            ),
            names=["first", "second"],
        )

        result = pd.Series([1, 1, 1, 1, 1, 1, 1, 1], index=index)
        result.loc[("baz", "one") : ("foo", "two")] = 100

        expected = pd.Series([1, 1, 100, 100, 100, 100, 1, 1], index=index)

        tm.assert_series_equal(result, expected)

    def test_loc_setitem_multiindex_boolean_mask(self):
        # GH#22500 - boolean mask assignment with MultiIndex
        midx = pd.MultiIndex.from_tuples(
            [(1, "a"), (1, "b"), (2, "a"), (2, "b")], names=["num", "let"]
        )
        df = pd.DataFrame({"val": 1.0}, index=midx)
        df_10 = pd.DataFrame({"val": 10.0}, index=midx)
        expected = pd.DataFrame({"val": [10.0, 1.0, 1.0, 1.0]}, index=midx)

        result = df.copy()
        mask = result.index == (1, "a")
        result.loc[mask, "val"] = df_10.loc[mask, "val"]
        tm.assert_frame_equal(result, expected)

    def test_loc_getitem_slice_datetime_objs_with_datetimeindex(self):
        times = pd.date_range("2000-01-01", freq="10min", periods=10)
        ser = pd.Series(range(10), times)
        result = ser.loc[datetime(1900, 1, 1) : datetime(2100, 1, 1)]
        tm.assert_series_equal(result, ser)

    def test_loc_getitem_datetime_string_with_datetimeindex(self):
        # GH 16710
        df = pd.DataFrame(
            {"a": range(10), "b": range(10)},
            index=pd.date_range("2010-01-01", "2010-01-10", unit="ns"),
        )
        result = df.loc[["2010-01-01", "2010-01-05"], ["a", "b"]]
        expected = pd.DataFrame(
            {"a": [0, 4], "b": [0, 4]},
            index=pd.DatetimeIndex(["2010-01-01", "2010-01-05"]).as_unit("ns"),
        )
        tm.assert_frame_equal(result, expected)

    def test_loc_getitem_sorted_index_level_with_duplicates(self):
        # GH#4516 sorting a MultiIndex with duplicates and multiple dtypes
        mi = pd.MultiIndex.from_tuples(
            [
                ("foo", "bar"),
                ("foo", "bar"),
                ("bah", "bam"),
                ("bah", "bam"),
                ("foo", "bar"),
                ("bah", "bam"),
            ],
            names=["A", "B"],
        )
        df = pd.DataFrame(
            [
                [1.0, 1],
                [2.0, 2],
                [3.0, 3],
                [4.0, 4],
                [5.0, 5],
                [6.0, 6],
            ],
            index=mi,
            columns=["C", "D"],
        )
        df = df.sort_index(level=0)

        expected = pd.DataFrame(
            [[1.0, 1], [2.0, 2], [5.0, 5]], columns=["C", "D"], index=mi.take([0, 1, 4])
        )

        result = df.loc[("foo", "bar")]
        tm.assert_frame_equal(result, expected)

    def test_additional_element_to_categorical_series_loc(self):
        # GH#47677
        result = pd.Series(["a", "b", "c"], dtype="category")
        # 0 is not among the categories, so the dtype changes (GH#62369)
        with tm.assert_produces_warning(Pandas4Warning, match="incompatible dtype"):
            result.loc[3] = 0
        expected = pd.Series(["a", "b", "c", 0], dtype="object")
        tm.assert_series_equal(result, expected)

    def test_additional_categorical_element_loc(self):
        # GH#47677
        result = pd.Series(["a", "b", "c"], dtype="category")
        result.loc[3] = "a"
        expected = pd.Series(["a", "b", "c", "a"], dtype="category")
        tm.assert_series_equal(result, expected)

    def test_loc_set_nan_in_categorical_series(
        self, any_numeric_ea_dtype, using_nan_is_na
    ):
        # GH#47677
        srs = pd.Series(
            [1, 2, 3],
            dtype=pd.CategoricalDtype(pd.Index([1, 2, 3], dtype=any_numeric_ea_dtype)),
        )
        # enlarge
        srs.loc[3] = np.nan
        expected = pd.Series(
            [1, 2, 3, np.nan],
            dtype=pd.CategoricalDtype(pd.Index([1, 2, 3], dtype=any_numeric_ea_dtype)),
        )
        tm.assert_series_equal(srs, expected)
        # set into
        srs.loc[1] = np.nan
        expected = pd.Series(
            [1, np.nan, 3, np.nan],
            dtype=pd.CategoricalDtype(pd.Index([1, 2, 3], dtype=any_numeric_ea_dtype)),
        )
        tm.assert_series_equal(srs, expected)

    @pytest.mark.parametrize("na", (np.nan, pd.NA, None, pd.NaT))
    def test_loc_consistency_series_enlarge_set_into(self, na):
        # GH#47677
        srs_enlarge = pd.Series(["a", "b", "c"], dtype="category")
        srs_enlarge.loc[3] = na

        srs_setinto = pd.Series(["a", "b", "c", "a"], dtype="category")
        srs_setinto.loc[3] = na

        tm.assert_series_equal(srs_enlarge, srs_setinto)
        expected = pd.Series(["a", "b", "c", na], dtype="category")
        tm.assert_series_equal(srs_enlarge, expected)

    def test_loc_getitem_preserves_index_level_category_dtype(self):
        # GH#15166
        df = pd.DataFrame(
            data=np.arange(2, 22, 2),
            index=pd.MultiIndex(
                levels=[pd.CategoricalIndex(["a", "b"]), range(10)],
                codes=[[0] * 5 + [1] * 5, range(10)],
                names=["Index1", "Index2"],
            ),
        )

        expected = pd.CategoricalIndex(
            ["a", "b"],
            categories=["a", "b"],
            ordered=False,
            name="Index1",
            dtype="category",
        )

        result = df.index.levels[0]
        tm.assert_index_equal(result, expected)

        result = df.loc[["a"]].index.levels[0]
        tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize("lt_value", [30, 10])
    def test_loc_multiindex_levels_contain_values_not_in_index_anymore(self, lt_value):
        # GH#41170
        df = pd.DataFrame(
            {"a": [12, 23, 34, 45]},
            index=pd.MultiIndex.from_arrays([list("aabb"), [0, 1, 2, 3]]),
        )
        with pytest.raises(KeyError, match=r"\['b'\] not in index"):
            df.loc[df["a"] < lt_value, :].loc[["b"], :]

    def test_loc_multiindex_null_slice_na_level(self):
        # GH#42055
        lev1 = np.array([np.nan, np.nan])
        lev2 = ["bar", "baz"]
        mi = pd.MultiIndex.from_arrays([lev1, lev2])
        ser = pd.Series([0, 1], index=mi)
        result = ser.loc[:, "bar"]

        # TODO: should we have name="bar"?
        expected = pd.Series([0], index=[np.nan])
        tm.assert_series_equal(result, expected)

    def test_loc_drops_level(self):
        # Based on test_series_varied_multiindex_alignment, where
        #  this used to fail to drop the first level
        mi = pd.MultiIndex.from_product(
            [list("ab"), list("xy"), [1, 2]], names=["ab", "xy", "num"]
        )
        ser = pd.Series(range(8), index=mi)

        loc_result = ser.loc["a", :, :]
        expected = ser.index.droplevel(0)[:4]
        tm.assert_index_equal(loc_result.index, expected)


class TestLocSetitemWithExpansion:
    @td.skip_if_no("pyarrow")
    def test_loc_setitem_with_expansion_preserves_ea_dtype(self):
        # GH#41626 retain index.dtype in setitem-with-expansion
        idx = pd.Index([pd.Timestamp(0).date()], dtype="date32[pyarrow]")
        df = pd.DataFrame({"A": range(1)}, index=idx)
        item = pd.Timestamp("1970-01-02").date()

        df.loc[item] = 1

        exp_index = pd.Index([idx[0], item], dtype=idx.dtype)
        tm.assert_index_equal(df.index, exp_index)

        ser = df["A"].iloc[:-1]
        ser.loc[item] = 1
        tm.assert_index_equal(ser.index, exp_index)

    def test_loc_setitem_with_expansion_zero_dim_iterable_key(self, frame_or_series):
        # GH#71835 a missing label that defines __iter__ but has ndim == 0
        #  (e.g. a scalar pint Quantity) is a scalar, not a list-like
        class Quantity:
            # mimics pint's Quantity: __iter__ delegates to the magnitude,
            #  so it raises TypeError when the magnitude is a scalar
            ndim = 0

            def __init__(self, magnitude):
                self.magnitude = magnitude

            def __iter__(self):
                return iter(self.magnitude)

            def __eq__(self, other):
                return isinstance(other, Quantity) and self.magnitude == other.magnitude

            def __hash__(self):
                return hash(self.magnitude)

            def __repr__(self):
                return f"Quantity({self.magnitude})"

        idx = pd.Index([Quantity(1.0), Quantity(2.0)], dtype=object)
        obj = frame_or_series([0, 1], index=idx)
        key = Quantity(3.0)

        with pytest.raises(KeyError, match=re.escape("Quantity(3.0)")):
            obj.loc[key]

        obj.loc[key] = 2

        expected = frame_or_series([0, 1, 2], index=pd.Index([*idx, key], dtype=object))
        tm.assert_equal(obj, expected)

    @pytest.mark.parametrize("dtype", ["Int64", "int64[pyarrow]"])
    def test_loc_setitem_with_expansion_fractional_not_truncated(self, dtype):
        # Assigning a fractional float to an integer EA column should
        # promote to float, not silently truncate.
        if dtype == "int64[pyarrow]":
            pytest.importorskip("pyarrow")
        df = pd.DataFrame({"A": pd.array([1, 2, 3], dtype=dtype)})
        # the promotion warns since 2.5 cannot be held by the integer
        #  dtype (GH#62369)
        with tm.assert_produces_warning(Pandas4Warning, match="incompatible dtype"):
            df.loc[len(df)] = [2.5]
        assert df["A"].dtype.kind == "f"
        assert df.loc[len(df) - 1, "A"] == 2.5

    def test_loc_setitem_with_expansion_large_dataframe(self, monkeypatch):
        # GH#10692
        size_cutoff = 50
        with monkeypatch.context() as m:
            m.setattr(libindex, "_SIZE_CUTOFF", size_cutoff)
            # RangeIndex lookups bypass the engine
            index = pd.Index(np.arange(size_cutoff))
            result = pd.DataFrame({"x": range(size_cutoff)}, index=index, dtype="int64")
            result.loc[size_cutoff] = size_cutoff
        expected = pd.DataFrame({"x": range(size_cutoff + 1)}, dtype="int64")
        tm.assert_frame_equal(result, expected)

    def test_loc_setitem_empty_series(self):
        # GH#5226

        # partially set with an empty object series
        ser = pd.Series(dtype=object)
        ser.loc[1] = 1
        tm.assert_series_equal(ser, pd.Series([1], index=range(1, 2)))
        ser.loc[3] = 3
        tm.assert_series_equal(ser, pd.Series([1, 3], index=[1, 3]))

    def test_loc_setitem_empty_series_float(self):
        # GH#5226

        # partially set with an empty object series
        ser = pd.Series(dtype=object)
        ser.loc[1] = 1.0
        tm.assert_series_equal(ser, pd.Series([1.0], index=range(1, 2)))
        ser.loc[3] = 3.0
        tm.assert_series_equal(ser, pd.Series([1.0, 3.0], index=[1, 3]))

    def test_loc_setitem_empty_series_str_idx(self):
        # GH#5226

        # partially set with an empty object series
        ser = pd.Series(dtype=object)
        ser.loc["foo"] = 1
        tm.assert_series_equal(ser, pd.Series([1], index=pd.Index(["foo"])))
        ser.loc["bar"] = 3
        tm.assert_series_equal(ser, pd.Series([1, 3], index=pd.Index(["foo", "bar"])))
        ser.loc[3] = 4
        tm.assert_series_equal(
            ser, pd.Series([1, 3, 4], index=pd.Index(["foo", "bar", 3]))
        )

    def test_loc_setitem_incremental_with_dst(self):
        # GH#20724
        base = datetime(2015, 11, 1, tzinfo=gettz("America/Los_Angeles"))
        idxs = [base + timedelta(seconds=i * 900) for i in range(16)]
        result = pd.Series([0], index=[idxs[0]])
        for ts in idxs:
            result.loc[ts] = 1
        expected = pd.Series(1, index=idxs)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "conv",
        [
            lambda x: x,
            lambda x: x.to_datetime64(),
            lambda x: x.to_pydatetime(),
            lambda x: np.datetime64(x),
        ],
        ids=["self", "to_datetime64", "to_pydatetime", "np.datetime64"],
    )
    def test_loc_setitem_datetime_keys_cast(self, conv, using_infer_string):
        # GH#9516, GH#51363 changed in 3.0 to not cast on Index.insert
        dt1 = pd.Timestamp("20130101 09:00:00")
        dt2 = pd.Timestamp("20130101 10:00:00")
        df = pd.DataFrame()
        df.loc[conv(dt1), "one"] = 100
        df.loc[conv(dt2), "one"] = 200

        expected = pd.DataFrame(
            {"one": [100.0, 200.0]},
            index=pd.Index(
                [conv(dt1), conv(dt2)], dtype=None if using_infer_string else object
            ),
            columns=pd.Index(["one"]),
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_categorical_column_retains_dtype(self, ordered):
        # GH16360
        result = pd.DataFrame({"A": [1]})
        result.loc[:, "B"] = pd.Categorical(["b"], ordered=ordered)
        expected = pd.DataFrame({"A": [1], "B": pd.Categorical(["b"], ordered=ordered)})
        tm.assert_frame_equal(result, expected)

    def test_loc_setitem_with_expansion_and_existing_dst(self):
        # GH#18308
        start = pd.Timestamp("2017-10-29 00:00:00+0200", tz="Europe/Madrid")
        end = pd.Timestamp("2017-10-29 03:00:00+0100", tz="Europe/Madrid")
        ts = pd.Timestamp("2016-10-10 03:00:00", tz="Europe/Madrid")
        idx = pd.date_range(start, end, inclusive="left", freq="h")
        assert ts not in idx  # i.e. result.loc setitem is with-expansion

        result = pd.DataFrame(index=idx, columns=["value"])
        result.loc[ts, "value"] = 12
        expected = pd.DataFrame(
            [np.nan] * len(idx) + [12],
            index=idx.append(pd.DatetimeIndex([ts])),
            columns=["value"],
            dtype=object,
        )
        tm.assert_frame_equal(result, expected)

    def test_setitem_with_expansion(self):
        # indexing - setting an element
        df = pd.DataFrame(
            data=pd.to_datetime(["2015-03-30 20:12:32", "2015-03-12 00:11:11"]),
            columns=["time"],
        )
        df["new_col"] = ["new", "old"]
        df.time = df.set_index("time").index.tz_localize("UTC")
        v = (
            df[df.new_col == "new"]
            .set_index("time")
            .index.tz_convert("America/Los_Angeles")
        )

        # pre-2.0  trying to set a single element on a part of a different
        #  timezone converted to object; in 2.0 it retains dtype
        df2 = df.copy()
        df2.loc[df2.new_col == "new", "time"] = v

        expected = pd.Series([v[0].tz_convert("UTC"), df.loc[1, "time"]], name="time")
        tm.assert_series_equal(df2.time, expected)

        v = df.loc[df.new_col == "new", "time"] + pd.Timedelta("1s").as_unit("s")
        df.loc[df.new_col == "new", "time"] = v
        tm.assert_series_equal(df.loc[df.new_col == "new", "time"], v)

    def test_loc_setitem_with_expansion_inf_upcast_empty(self):
        # Test with np.inf in columns
        df = pd.DataFrame()
        df.loc[0, 0] = 1
        df.loc[1, 1] = 2
        df.loc[0, np.inf] = 3

        result = df.columns
        expected = pd.Index([0, 1, np.inf], dtype=np.float64)
        tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize("has_ref", [True, False])
    def test_loc_setitem_with_expansion_nonunique_index(self, index, has_ref):
        # GH#40096
        if not len(index):
            pytest.skip("Not relevant for empty Index")

        index = index.repeat(2)  # ensure non-unique
        N = len(index)
        arr = np.arange(N).astype(np.int64)

        orig = pd.DataFrame(arr, index=index)

        # key that will requiring object-dtype casting in the index
        key = "kapow"
        assert key not in index  # otherwise test is invalid
        # TODO: using a tuple key breaks here in many cases

        exp_index = index.insert(len(index), key)
        if isinstance(index, pd.MultiIndex):
            assert exp_index[-1][0] == key
        else:
            assert exp_index[-1] == key
        exp_data = np.arange(N + 1).astype(np.int64)
        expected = pd.DataFrame(exp_data, index=exp_index)

        is_mi = isinstance(index, pd.MultiIndex)
        warn = Pandas4Warning if is_mi else None
        mi_msg = "Setting a new row on a DataFrame with a MultiIndex"
        ser_mi_msg = "Setting a new value on a Series with a MultiIndex"

        # Add new row, but no new columns
        df = orig.copy()
        if has_ref:
            view = df[:]
        with tm.assert_produces_warning(warn, match=mi_msg):
            df.loc[key, 0] = N
        tm.assert_frame_equal(df, expected)

        # add new row on a Series
        ser = orig.copy()[0]
        if has_ref:
            view = ser[:]
        with tm.assert_produces_warning(warn, match=ser_mi_msg):
            ser.loc[key] = N
        # the series machinery lets us preserve int dtype instead of float
        expected = expected[0].astype(np.int64)
        tm.assert_series_equal(ser, expected)

        # add new row and new column
        df = orig.copy()
        if has_ref:
            view = df[:]  # noqa: F841
        with tm.assert_produces_warning(warn, match=mi_msg):
            df.loc[key, 1] = N
        expected = pd.DataFrame(
            {0: [*list(arr), np.nan], 1: [np.nan] * N + [float(N)]},
            index=exp_index,
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_with_expansion_preserves_nullable_int(
        self, any_numeric_ea_dtype
    ):
        # GH#42099
        ser = pd.Series([0, 1, 2, 3], dtype=any_numeric_ea_dtype)
        df = pd.DataFrame({"data": ser})

        result = pd.DataFrame(index=df.index)
        result.loc[df.index, "data"] = ser

        tm.assert_frame_equal(result, df, check_column_type=False)

        result = pd.DataFrame(index=df.index)
        result.loc[df.index, "data"] = ser._values
        tm.assert_frame_equal(result, df, check_column_type=False)

    def test_loc_setitem_with_expansion_str_list_partial(self):
        # GH#42099 — partial assignment of a list of strings used to fill
        #  unselected rows with the literal string "n" (truncated "nan").
        df = pd.DataFrame(index=range(4))
        df.loc[[0, 1, 2], "data"] = ["a", "b", "c"]
        expected = pd.DataFrame({"data": ["a", "b", "c", np.nan]}, index=range(4))
        tm.assert_frame_equal(df, expected, check_column_type=False)

    def test_loc_setitem_with_expansion_bool_list_partial(self):
        # GH#42099 — partial assignment of a list of bools used to raise
        #  TypeError because the column was initialized as float64.
        df = pd.DataFrame(index=range(4))
        df.loc[[0, 1, 2], "data"] = [True, False, True]
        expected = pd.DataFrame(
            {"data": [True, False, True, np.nan]}, index=range(4), dtype=object
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_with_expansion_dict_partial(self):
        # GH#65418 — partial assignment of a dict used to write the dict keys
        #  positionally instead of aligning its values by key.
        df = pd.DataFrame({"a": [10, 20, 30, 40]})
        df.loc[[0, 1, 2], "data"] = {0: "x", 1: "y", 2: "z"}
        expected = pd.DataFrame(
            {"a": [10, 20, 30, 40], "data": ["x", "y", "z", np.nan]}
        )
        tm.assert_frame_equal(df, expected, check_column_type=False)

        # a dict aligns by key, so it matches the equivalent Series and the
        #  non-expansion (existing-column / null-slice) paths
        alt = pd.DataFrame({"a": [10, 20, 30, 40]})
        alt.loc[[0, 1, 2], "data"] = pd.Series({0: "x", 1: "y", 2: "z"})
        tm.assert_frame_equal(df, alt, check_column_type=False)

    @pytest.mark.parametrize("value", [["a"], ("a",), ["a", "b"], [None], [[1, 2]]])
    def test_loc_setitem_with_expansion_list_like_single_cell(self, value):
        # GH#30649 numeric counterpart: test_scalar_setitem_with_nested_value_length1
        df = pd.DataFrame({"a": [0, 0]})
        df.loc[0, "b"] = value
        expected = pd.DataFrame(
            {"a": [0, 0], "b": pd.Series([value, np.nan], dtype=object)}
        )
        tm.assert_frame_equal(df, expected)

        msg = "Setting a value on a DataFrame via .at with a key that does not exist"
        alt = pd.DataFrame({"a": [0, 0]})
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            alt.at[0, "b"] = value
        tm.assert_frame_equal(alt, expected)

    @pytest.mark.parametrize(
        "value",
        [
            np.array([1], dtype=object),
            np.array([[1, 2], None], dtype=object)[:1],
            np.array(["a"]),
            np.array([b"a"]),
            np.array([True]),
        ],
    )
    def test_loc_setitem_with_expansion_length1_ndarray_single_cell(self, value):
        # GH#53565 matches setting into an existing object column
        df = pd.DataFrame({"a": [0, 0]})
        df.loc[0, "b"] = value
        assert df["b"].dtype == object
        tm.assert_numpy_array_equal(df.loc[0, "b"], value)

        # a list-like row key sets the element
        df = pd.DataFrame({"a": [0, 0]})
        df.loc[[0], "b"] = value
        expected = pd.Series([value[0], np.nan], name="b", dtype=object)
        tm.assert_series_equal(df["b"].astype(object), expected)

    @pytest.mark.parametrize(
        "scalar",
        [pd.Timestamp("2020", tz="UTC"), pd.Period("2020"), pd.Interval(0, 1)],
    )
    def test_loc_setitem_with_expansion_length1_ea_single_cell(self, scalar):
        # GH#30649 unpacked like the numeric case, rather than stored as a list
        df = pd.DataFrame({"a": [0, 0]})
        df.loc[0, "b"] = [scalar]
        expected = pd.DataFrame({"a": [0, 0], "b": [scalar, None]})
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_datetimeindex_str_column_name(self):
        # GH#47006 - string column name that could be parsed as a datetime
        # should not be interpreted as a row indexer
        index = pd.DatetimeIndex(["2035-01-01 01:00:00", "2036-01-01 00:00:00"])
        df = pd.DataFrame(index=index)
        df.loc[:, "110735"] = 0
        expected = pd.DataFrame({"110735": [0, 0]}, index=index)
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_datetimeindex_str_column_name_in_index(self):
        # GH#15815 - string column name that parses to a date which *is*
        # present in the DatetimeIndex must still be a new column, not a row key
        index = pd.date_range("2016-11-01", "2016-12-01", freq="h")
        df = pd.DataFrame(index=index, columns=pd.Index([], name="Id"))
        df.loc[:, "111916"] = pd.Series(2.0, index=index)
        expected = pd.DataFrame(
            2.0, index=index, columns=pd.Index(["111916"], name="Id")
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_ea_not_full_column(self):
        # GH#39163
        df = pd.DataFrame({"A": range(5)})

        val = pd.date_range("2016-01-01", periods=3, tz="America/Los_Angeles")

        df.loc[[0, 1, 2], "B"] = val

        bex = val.append(pd.DatetimeIndex([pd.NaT, pd.NaT], dtype=val.dtype))
        expected = pd.DataFrame({"A": range(5), "B": bex})
        assert expected.dtypes["B"] == val.dtype
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_expansion_both(self):
        # GH#47503
        ct_arr = np.array([[70, 150], [66, 81]])
        df = pd.DataFrame(
            data=ct_arr,
            columns=["Outstanding", "Not Outstanding"],
            index=["Bank", "Credit Union"],
        )
        ctot = df.copy()

        df.loc["Total", :] = ctot.sum(axis=0)
        df.loc[:, "Total"] = ctot.sum(axis=1)

        expected = pd.DataFrame(
            {
                "Outstanding": np.array([70, 66, 136]),
                "Not Outstanding": np.array([150, 81, 231]),
                "Total": [220, 147, np.nan],
            },
            index=["Bank", "Credit Union", "Total"],
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_with_expansion_dtype_retention(self):
        # GH#6485
        df = pd.DataFrame({"a": range(10)}, dtype="i4")
        df.loc[10] = 10

        expected = pd.DataFrame({"a": range(11)}, dtype="i4")
        tm.assert_frame_equal(df, expected)

        ser = df["a"].iloc[:-1]
        ser.loc[10] = 10
        tm.assert_series_equal(ser, expected["a"])

    def test_loc_setitem_with_expansion_dtype_retention_empty(self):
        # GH#6485
        df = pd.DataFrame({"a": pd.Series([], dtype="i8")})
        df.loc[0, "a"] = 3

        expected = pd.DataFrame({"a": [3]}, dtype="i8")
        tm.assert_frame_equal(df, expected)

        ser = df["a"].iloc[:-1]
        ser.loc[0] = 3
        tm.assert_series_equal(ser, expected["a"])

    def test_loc_setitem_with_expansion_multi_column(self):
        # GH#15231
        df = pd.DataFrame([[1, 2], [3, 4]], columns=["a", "b"])
        df.loc[2] = pd.Series({"a": 7})

        expected = pd.DataFrame({"a": [1, 3, 7], "b": [2, 4, np.nan]})
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_with_expansion_categorical(self):
        # GH#25383
        df = pd.DataFrame(
            {
                "reg": [0, 1, 2],
                "cat": pd.Categorical(["a", "b", "b"], categories=["a", "b", "c", "d"]),
            }
        )
        df.loc[3] = (3, "c")

        expected = pd.DataFrame(
            {
                "reg": [0, 1, 2, 3],
                "cat": pd.Categorical(
                    ["a", "b", "b", "c"], categories=["a", "b", "c", "d"]
                ),
            }
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.xfail(
        reason="Pending decision on whether to special-case empty cases."
    )
    def test_loc_setitem_with_expansion_empty_stays_object(self):
        # GH#31805
        df = pd.DataFrame(columns=["A", "B", "C"])
        df.loc[0] = [2015, 1, 7.0]

        expected = pd.DataFrame({"A": [2015], "B": [1], "C": [7.0]}, dtype=object)
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_with_expansion_retains_ea_dtype(self):
        # GH#32346
        ser = pd.Series([1, 2, 3], dtype="Int64")
        ser.loc[3] = 4
        expected = pd.Series([1, 2, 3, 4], dtype="Int64")
        tm.assert_series_equal(ser, expected)

    @td.skip_if_no("pyarrow")
    def test_setitem_with_expansion_pyarrow_scalar_retains_dtype(self):
        # GH#52235
        ts1 = pd.Timestamp("2025-09-15")
        ts2 = pd.Timestamp("2025-09-16")
        ser = pd.Series([ts1], dtype="date32[pyarrow]")

        import pyarrow as pa

        item = pa.scalar(ts2, type="date32")

        ser[1] = item

        expected = pd.Series([ts1, ts2], dtype="date32[pyarrow]")
        tm.assert_series_equal(ser, expected)

    @pytest.mark.parametrize("unit", ["s", "ms", "us"])
    @pytest.mark.parametrize(
        "values, item",
        [
            (
                pd.to_datetime(["2020-01-01", "2020-01-02"]),
                pd.Timestamp("2020-01-03"),
            ),
            (pd.to_timedelta([1, 2], unit="D"), pd.Timedelta(days=3)),
        ],
    )
    def test_loc_setitem_with_expansion_datetimelike_retains_dtype(
        self, values, item, unit
    ):
        # GH#62523 naive datetime64/timedelta64 setitem-with-expansion used to
        #  raise AttributeError instead of retaining dtype
        # GH#66402 a coarser-than-us unit used to be widened to us, since the
        #  scalar is constructed at us and inference re-derives the unit from it
        values = values.as_unit(unit)
        ser = pd.Series(values)
        ser.loc[2] = item
        expected = pd.Series([*values, item], dtype=values.dtype)
        tm.assert_series_equal(ser, expected)

        # a missing (NaT) value should behave the same way
        ser2 = pd.Series(values)
        ser2.loc[2] = pd.NaT
        expected2 = pd.Series([*values, pd.NaT], dtype=values.dtype)
        tm.assert_series_equal(ser2, expected2)

    @td.skip_if_no("pyarrow")
    def test_loc_setitem_with_expansion_pyarrow_finer_resolution(self):
        # GH#62523 expanding with a finer-resolution value that cannot be cast
        #  down to the original coarser unit should keep the finer unit rather
        #  than raising ArrowInvalid.  The unit change warns since the second
        #  resolution cannot hold the value (GH#62369).
        ser = pd.Series(
            pd.to_datetime(["2020-01-01", "2020-01-02"]), dtype="timestamp[s][pyarrow]"
        )
        with tm.assert_produces_warning(Pandas4Warning, match="incompatible dtype"):
            ser.loc[2] = pd.Timestamp("2020-01-03 00:00:00.123456")
        expected = pd.Series(
            [
                pd.Timestamp("2020-01-01"),
                pd.Timestamp("2020-01-02"),
                pd.Timestamp("2020-01-03 00:00:00.123456"),
            ],
            dtype="timestamp[us][pyarrow]",
        )
        tm.assert_series_equal(ser, expected)

    @pytest.mark.parametrize(
        "dtype, item",
        [
            # used to raise: pyarrow lets an OverflowError out of the cast.
            #  Spelled out rather than "str" so the case survives with
            #  future.infer_string disabled
            (pd.StringDtype(na_value=np.nan), 2**70),
            # used to raise: BaseMaskedArray._from_sequence rejects NaT
            ("Int64", pd.NaT),
            # used to land on an arrow period/interval type, which concat
            #  then coerced back into the int64 column
            ("int64[pyarrow]", pd.Period("2021-01-01", freq="D")),
            ("int64[pyarrow]", pd.Interval(5, 6)),
            # used to raise in _post_expansion_casting, GH#70233
            ("int64[pyarrow]", 2**70),
        ],
    )
    def test_loc_setitem_with_expansion_lossy_pre_cast(self, dtype, item):
        # GH#65431 the pre-cast is only an optimization; when it raises or
        #  lands on another dtype, the column widens to object
        if "pyarrow" in str(dtype):
            pytest.importorskip("pyarrow")
        df = pd.DataFrame({"a": pd.Series([1, 2], dtype=dtype)})
        original = list(df["a"])

        with tm.assert_produces_warning(Pandas4Warning, match="incompatible dtype"):
            df.loc[2] = [item]

        expected = pd.DataFrame({"a": pd.Series([*original, item], dtype=object)})
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "dtype, item",
        [
            (pd.StringDtype(na_value=np.nan), 2**70),
            ("Int64", pd.NaT),
            ("boolean", pd.NaT),
            ("int64[pyarrow]", 2**70),
        ],
    )
    def test_loc_setitem_with_expansion_series_cannot_hold(self, dtype, item):
        # GH#70233 a value the dtype cannot hold used to raise instead of
        #  widening to object
        if "pyarrow" in str(dtype):
            pytest.importorskip("pyarrow")
        ser = pd.Series([1, 0], dtype=dtype)
        original = list(ser)

        with tm.assert_produces_warning(Pandas4Warning, match="incompatible dtype"):
            ser.loc[2] = item

        expected = pd.Series([*original, item], dtype=object)
        tm.assert_series_equal(ser, expected)

    def test_loc_setitem_with_expansion_all_na_str_large_int(self):
        # GH#70233 the value must not be rounded through float64
        pytest.importorskip("pyarrow")
        dtype = pd.StringDtype("pyarrow", na_value=np.nan)
        ser = pd.Series([np.nan, np.nan], dtype=dtype)

        with tm.assert_produces_warning(Pandas4Warning, match="incompatible dtype"):
            ser.loc[2] = 2**64 - 1

        expected = pd.Series([np.nan, np.nan, 2**64 - 1], dtype=object)
        tm.assert_series_equal(ser, expected)

    def test_loc_setitem_with_expansion_sparse_na(self):
        # GH#65431 pre-casting NaN gives Sparse[float64, nan], not the column's
        #  Sparse[int64, 0]; adopting it used to turn the appended NaN into 0
        df = pd.DataFrame({"a": pd.arrays.SparseArray([0, 1, 2], fill_value=0)})

        with tm.assert_produces_warning(Pandas4Warning, match="incompatible dtype"):
            df.loc[3] = [np.nan]

        expected = pd.DataFrame({"a": pd.arrays.SparseArray([0.0, 1.0, 2.0, np.nan])})
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_with_expansion_multiindex_retains_dtypes(self):
        # GH#17026
        mi = pd.MultiIndex.from_tuples([("a", "c"), ("b", "c"), ("c", "d")])
        expected = pd.DataFrame([[1, 2], [3, 4], [5, 6]], index=mi)

        df = expected.iloc[:-1]
        df.loc[("c", "d"), :] = [5, 6]

        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_with_expansion_new_row_and_new_columns(self):
        # GH#58316
        df = pd.DataFrame({"A": [1, 2, 3], "B": [4, 5, 6]})
        df.loc["x", ["C", "D"]] = 91
        expected = pd.DataFrame(
            {
                "A": [1.0, 2.0, 3.0, np.nan],
                "B": [4.0, 5.0, 6.0, np.nan],
                "C": [np.nan, np.nan, np.nan, 91.0],
                "D": [np.nan, np.nan, np.nan, 91.0],
            },
            index=pd.Index([0, 1, 2, "x"]),
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_with_expansion_duplicate_columns(self):
        # GH#58317
        df = pd.DataFrame(
            [[1, 2, 3, 4], [4, 5, 6, 7], [7, 8, 9, 10]],
            columns=["D", "B", "C", "A"],
        )
        item = pd.DataFrame(
            [[1, 2, 3, 4], [4, 5, 6, 7], [7, 8, 9, 10]],
            columns=["A", "B", "C", "X"],
            index=[3, 2, 1],
        )
        df.loc[[True, False, True], ["B", "E", "B"]] = item
        expected = pd.DataFrame(
            [
                [1, np.nan, np.nan, 3, 4, np.nan],
                [4, 5.0, 5.0, 6, 7, np.nan],
                [7, 5.0, 5.0, 9, 10, np.nan],
            ],
            columns=["D", "B", "B", "C", "A", "E"],
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "frame, key, value, err, msg",
        [
            (
                pd.DataFrame({"a": [1, 2], "b": [3, 4]}),
                (5, "a"),
                [1, 2, 3],
                ValueError,
                "setting an array element with a sequence",
            ),
            (
                pd.DataFrame({"a": [1, 2], "b": ["x", "y"]}),
                (5, "a"),
                [1, 2, 3],
                ValueError,
                "Must have equal len keys and value",
            ),
            (
                pd.DataFrame({"a": [1, 2], "b": [3, 4]}),
                (5, ["a", "b"]),
                np.ones((3, 3)),
                ValueError,
                "setting an array element with a sequence",
            ),
            (
                pd.DataFrame({"a": pd.Categorical(["x", "y"]), "b": [1, 2]}),
                (5, "a"),
                "z",
                TypeError,
                "Cannot setitem on a Categorical with a new category",
            ),
            (
                pd.DataFrame(
                    {"a": [1, 2]}, index=pd.MultiIndex.from_tuples([(1, 1), (1, 2)])
                ),
                ((2, 2), "a"),
                [1, 2, 3],
                ValueError,
                "Must have equal len keys and value",
            ),
            (
                pd.DataFrame(),
                (4, 3),
                [1, 2, 3],
                IndexError,
                "only integers, slices",
            ),
        ],
    )
    def test_loc_setitem_with_expansion_failure_leaves_frame_unchanged(
        self, frame, key, value, err, msg
    ):
        # GH#15490
        df = frame.copy()
        with pytest.raises(err, match=msg):
            df.loc[key] = value
        tm.assert_frame_equal(df, frame)

    def test_at_setitem_with_expansion_failure_leaves_frame_unchanged(self):
        # GH#15490
        df = pd.DataFrame()
        with tm.assert_produces_warning(Pandas4Warning, match="via .at"):
            with pytest.raises(IndexError, match="only integers, slices"):
                df.at[0, "c"] = [1, 2, 4]
        tm.assert_frame_equal(df, pd.DataFrame())

    @pytest.mark.filterwarnings("error::pandas.errors.Pandas4Warning")
    @pytest.mark.parametrize(
        "obj", [pd.DataFrame({"a": [1.5, 2.5], "b": [1.5, 2.5]}), pd.Series([1.5, 2.5])]
    )
    def test_loc_setitem_with_expansion_warning_as_error_unchanged(self, obj):
        # GH#15490 the incompatible-dtype warning is raised after the row is added
        result = obj.copy()
        with pytest.raises(Pandas4Warning, match="incompatible dtype"):
            result.loc[5] = "zz"
        tm.assert_equal(result, obj)


class TestLocCallable:
    def test_frame_loc_getitem_callable(self):
        # GH#11485
        df = pd.DataFrame({"A": [1, 2, 3, 4], "B": list("aabb"), "C": [1, 2, 3, 4]})
        # iloc cannot use boolean Series (see GH3635)

        # return bool indexer
        res = df.loc[lambda x: x.A > 2]
        tm.assert_frame_equal(res, df.loc[df.A > 2])

        res = df.loc[lambda x: x.B == "b", :]
        tm.assert_frame_equal(res, df.loc[df.B == "b", :])

        res = df.loc[lambda x: x.A > 2, lambda x: x.columns == "B"]
        tm.assert_frame_equal(res, df.loc[df.A > 2, [False, True, False]])

        res = df.loc[lambda x: x.A > 2, lambda x: "B"]
        tm.assert_series_equal(res, df.loc[df.A > 2, "B"])

        res = df.loc[lambda x: x.A > 2, lambda x: ["A", "B"]]
        tm.assert_frame_equal(res, df.loc[df.A > 2, ["A", "B"]])

        res = df.loc[lambda x: x.A == 2, lambda x: ["A", "B"]]
        tm.assert_frame_equal(res, df.loc[df.A == 2, ["A", "B"]])

        # scalar
        res = df.loc[lambda x: 1, lambda x: "A"]
        assert res == df.loc[1, "A"]

    def test_frame_loc_getitem_callable_mixture(self):
        # GH#11485
        df = pd.DataFrame({"A": [1, 2, 3, 4], "B": list("aabb"), "C": [1, 2, 3, 4]})

        res = df.loc[lambda x: x.A > 2, ["A", "B"]]
        tm.assert_frame_equal(res, df.loc[df.A > 2, ["A", "B"]])

        res = df.loc[[2, 3], lambda x: ["A", "B"]]
        tm.assert_frame_equal(res, df.loc[[2, 3], ["A", "B"]])

        res = df.loc[3, lambda x: ["A", "B"]]
        tm.assert_series_equal(res, df.loc[3, ["A", "B"]])

    def test_frame_loc_getitem_callable_labels(self):
        # GH#11485
        df = pd.DataFrame({"X": [1, 2, 3, 4], "Y": list("aabb")}, index=list("ABCD"))

        # return label
        res = df.loc[lambda x: ["A", "C"]]
        tm.assert_frame_equal(res, df.loc[["A", "C"]])

        res = df.loc[lambda x: ["A", "C"], :]
        tm.assert_frame_equal(res, df.loc[["A", "C"], :])

        res = df.loc[lambda x: ["A", "C"], lambda x: "X"]
        tm.assert_series_equal(res, df.loc[["A", "C"], "X"])

        res = df.loc[lambda x: ["A", "C"], lambda x: ["X"]]
        tm.assert_frame_equal(res, df.loc[["A", "C"], ["X"]])

        # mixture
        res = df.loc[["A", "C"], lambda x: "X"]
        tm.assert_series_equal(res, df.loc[["A", "C"], "X"])

        res = df.loc[["A", "C"], lambda x: ["X"]]
        tm.assert_frame_equal(res, df.loc[["A", "C"], ["X"]])

        res = df.loc[lambda x: ["A", "C"], "X"]
        tm.assert_series_equal(res, df.loc[["A", "C"], "X"])

        res = df.loc[lambda x: ["A", "C"], ["X"]]
        tm.assert_frame_equal(res, df.loc[["A", "C"], ["X"]])

    def test_frame_loc_setitem_callable(self):
        # GH#11485
        df = pd.DataFrame(
            {"X": [1, 2, 3, 4], "Y": pd.Series(list("aabb"), dtype=object)},
            index=list("ABCD"),
        )

        # return label
        res = df.copy()
        res.loc[lambda x: ["A", "C"]] = -20
        exp = df.copy()
        exp.loc[["A", "C"]] = -20
        tm.assert_frame_equal(res, exp)

        res = df.copy()
        res.loc[lambda x: ["A", "C"], :] = 20
        exp = df.copy()
        exp.loc[["A", "C"], :] = 20
        tm.assert_frame_equal(res, exp)

        res = df.copy()
        res.loc[lambda x: ["A", "C"], lambda x: "X"] = -1
        exp = df.copy()
        exp.loc[["A", "C"], "X"] = -1
        tm.assert_frame_equal(res, exp)

        res = df.copy()
        res.loc[lambda x: ["A", "C"], lambda x: ["X"]] = [5, 10]
        exp = df.copy()
        exp.loc[["A", "C"], ["X"]] = [5, 10]
        tm.assert_frame_equal(res, exp)

        # mixture
        res = df.copy()
        res.loc[["A", "C"], lambda x: "X"] = np.array([-1, -2])
        exp = df.copy()
        exp.loc[["A", "C"], "X"] = np.array([-1, -2])
        tm.assert_frame_equal(res, exp)

        res = df.copy()
        res.loc[["A", "C"], lambda x: ["X"]] = 10
        exp = df.copy()
        exp.loc[["A", "C"], ["X"]] = 10
        tm.assert_frame_equal(res, exp)

        res = df.copy()
        res.loc[lambda x: ["A", "C"], "X"] = -2
        exp = df.copy()
        exp.loc[["A", "C"], "X"] = -2
        tm.assert_frame_equal(res, exp)

        res = df.copy()
        res.loc[lambda x: ["A", "C"], ["X"]] = -4
        exp = df.copy()
        exp.loc[["A", "C"], ["X"]] = -4
        tm.assert_frame_equal(res, exp)


class TestPartialStringSlicing:
    def test_loc_getitem_partial_string_slicing_datetimeindex(self):
        # GH#35509
        df = pd.DataFrame(
            {"col1": ["a", "b", "c"], "col2": [1, 2, 3]},
            index=pd.to_datetime(["2020-08-01", "2020-07-02", "2020-08-05"]),
        )
        expected = pd.DataFrame(
            {"col1": ["a", "c"], "col2": [1, 3]},
            index=pd.to_datetime(["2020-08-01", "2020-08-05"]),
        )
        result = df.loc["2020-08"]
        tm.assert_frame_equal(result, expected)

    def test_loc_getitem_partial_string_slicing_with_periodindex(self):
        pi = pd.period_range(start="2017-01-01", end="2018-01-01", freq="M")
        ser = pi.to_series()
        result = ser.loc[:"2017-12"]
        expected = ser.iloc[:-1]

        tm.assert_series_equal(result, expected)

    def test_loc_getitem_partial_string_slicing_with_timedeltaindex(self):
        ix = pd.timedelta_range(start="1 day", end="2 days", freq="1h")
        ser = ix.to_series()
        result = ser.loc[:"1 days"]
        expected = ser.iloc[:-1]

        tm.assert_series_equal(result, expected)

    def test_loc_getitem_str_timedeltaindex(self):
        # GH#16896
        df = pd.DataFrame({"x": range(3)}, index=pd.to_timedelta(range(3), unit="days"))
        expected = df.iloc[0]
        sliced = df.loc["0 days"]
        tm.assert_series_equal(sliced, expected)

    @pytest.mark.parametrize("indexer_end", [None, "2020-01-02 23:59:59.999999999"])
    def test_loc_getitem_partial_slice_non_monotonicity(
        self, tz_aware_fixture, indexer_end, frame_or_series
    ):
        # GH#33146
        obj = frame_or_series(
            [1] * 5,
            index=pd.DatetimeIndex(
                [
                    pd.Timestamp("2019-12-30"),
                    pd.Timestamp("2020-01-01"),
                    pd.Timestamp("2019-12-25"),
                    pd.Timestamp("2020-01-02 23:59:59.999999999"),
                    pd.Timestamp("2019-12-19"),
                ],
                tz=tz_aware_fixture,
            ),
        )
        expected = frame_or_series(
            [1] * 2,
            index=pd.DatetimeIndex(
                [
                    pd.Timestamp("2020-01-01"),
                    pd.Timestamp("2020-01-02 23:59:59.999999999"),
                ],
                tz=tz_aware_fixture,
            ),
        )
        indexer = slice("2020-01-01", indexer_end)

        result = obj[indexer]
        tm.assert_equal(result, expected)

        result = obj.loc[indexer]
        tm.assert_equal(result, expected)


class TestLabelSlicing:
    def test_loc_getitem_slicing_datetimes_frame(self):
        # GH#7523

        # unique
        df_unique = pd.DataFrame(
            np.arange(4.0, dtype="float64"),
            index=[datetime(2001, 1, i, 10, 00) for i in [1, 2, 3, 4]],
        )

        # duplicates
        df_dups = pd.DataFrame(
            np.arange(5.0, dtype="float64"),
            index=[datetime(2001, 1, i, 10, 00) for i in [1, 2, 2, 3, 4]],
        )

        for df in [df_unique, df_dups]:
            result = df.loc[datetime(2001, 1, 1, 10) :]
            tm.assert_frame_equal(result, df)
            result = df.loc[: datetime(2001, 1, 4, 10)]
            tm.assert_frame_equal(result, df)
            result = df.loc[datetime(2001, 1, 1, 10) : datetime(2001, 1, 4, 10)]
            tm.assert_frame_equal(result, df)

            result = df.loc[datetime(2001, 1, 1, 11) :]
            expected = df.iloc[1:]
            tm.assert_frame_equal(result, expected)
            result = df.loc["20010101 11":]
            tm.assert_frame_equal(result, expected)

    def test_loc_getitem_label_slice_across_dst(self):
        # GH#21846
        idx = pd.date_range(
            "2017-10-29 01:30:00", tz="Europe/Berlin", periods=5, freq="30 min"
        )
        series2 = pd.Series([0, 1, 2, 3, 4], index=idx)

        t_1 = pd.Timestamp("2017-10-29 02:30:00+02:00", tz="Europe/Berlin")
        t_2 = pd.Timestamp("2017-10-29 02:00:00+01:00", tz="Europe/Berlin")
        result = series2.loc[t_1:t_2]
        expected = pd.Series([2, 3], index=idx[2:4])
        tm.assert_series_equal(result, expected)

        result = series2[t_1]
        expected = 2
        assert result == expected

    @pytest.mark.parametrize(
        "index",
        [
            pd.period_range(start="2017-01-01", end="2018-01-01", freq="M"),
            pd.timedelta_range(start="1 day", end="2 days", freq="1h"),
        ],
    )
    def test_loc_getitem_label_slice_period_timedelta(self, index):
        ser = index.to_series()
        result = ser.loc[: index[-2]]
        expected = ser.iloc[:-1]

        tm.assert_series_equal(result, expected)

    def test_loc_getitem_slice_floats_inexact(self):
        index = [52195.504153, 52196.303147, 52198.369883]
        df = pd.DataFrame(np.random.default_rng(2).random((3, 2)), index=index)

        s1 = df.loc[52195.1:52196.5]
        assert len(s1) == 2

        s1 = df.loc[52195.1:52196.6]
        assert len(s1) == 2

        s1 = df.loc[52195.1:52198.9]
        assert len(s1) == 3

    def test_loc_getitem_float_slice_floatindex(self, float_numpy_dtype):
        dtype = float_numpy_dtype
        ser = pd.Series(
            np.random.default_rng(2).random(10), index=np.arange(10, 20, dtype=dtype)
        )

        assert len(ser.loc[12.0:]) == 8
        assert len(ser.loc[12.5:]) == 7

        idx = np.arange(10, 20, dtype=dtype)
        idx[2] = 12.2
        ser.index = idx
        assert len(ser.loc[12.0:]) == 8
        assert len(ser.loc[12.5:]) == 7

    @pytest.mark.parametrize(
        "start,stop, expected_slice",
        [
            [np.timedelta64(0, "ns"), None, slice(0, 11)],
            [np.timedelta64(1, "D"), np.timedelta64(6, "D"), slice(1, 7)],
            [None, np.timedelta64(4, "D"), slice(0, 5)],
        ],
    )
    def test_loc_getitem_slice_label_td64obj(self, start, stop, expected_slice):
        # GH#20393
        ser = pd.Series(range(11), pd.timedelta_range("0 days", "10 days"))
        result = ser.loc[slice(start, stop)]
        expected = ser.iloc[expected_slice]
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("start", ["2018", "2020"])
    def test_loc_getitem_slice_unordered_dt_index(self, frame_or_series, start):
        obj = frame_or_series(
            [1, 2, 3],
            index=[pd.Timestamp("2016"), pd.Timestamp("2019"), pd.Timestamp("2017")],
        )
        with pytest.raises(
            KeyError, match="Value based partial slicing on non-monotonic"
        ):
            obj.loc[start:"2022"]

    @pytest.mark.parametrize("value", [1, 1.5])
    def test_loc_getitem_slice_labels_int_in_object_index(self, frame_or_series, value):
        # GH: 26491
        obj = frame_or_series(range(4), index=[value, "first", 2, "third"])
        result = obj.loc[value:"third"]
        expected = frame_or_series(range(4), index=[value, "first", 2, "third"])
        tm.assert_equal(result, expected)

    def test_loc_getitem_slice_columns_mixed_dtype(self):
        # GH: 20975
        df = pd.DataFrame({"test": 1, 1: 2, 2: 3}, index=[0])
        expected = pd.DataFrame(
            data=[[2, 3]], index=[0], columns=pd.Index([1, 2], dtype=object)
        )
        tm.assert_frame_equal(df.loc[:, 1:], expected)


class TestLocBooleanLabelsAndSlices:
    @pytest.mark.parametrize("bool_value", [True, False])
    def test_loc_bool_incompatible_index_raises(
        self, index, frame_or_series, bool_value
    ):
        # GH20432
        message = f"{bool_value}: boolean label can not be used without a boolean index"
        if index.inferred_type != "boolean":
            obj = frame_or_series(index=index, dtype="object")
            with pytest.raises(KeyError, match=message):
                obj.loc[bool_value]

    @pytest.mark.parametrize("bool_value", [True, False])
    def test_loc_bool_should_not_raise(self, frame_or_series, bool_value):
        obj = frame_or_series(
            index=pd.Index([True, False], dtype="boolean"), dtype="object"
        )
        obj.loc[bool_value]

    @pytest.mark.parametrize(
        "index",
        [
            pd.Index([False, 42, "x"], dtype=object),
            pd.Index([False, False, "x"], dtype=object),
            pd.MultiIndex.from_tuples([(False, "a"), (42, "b"), ("x", "c")]),
        ],
    )
    def test_loc_bool_label_in_object_index(self, index):
        # GH#50165
        df = pd.DataFrame({"A": range(len(index))}, index=index)
        result = df.loc[False]
        expected = df.xs(False)
        tm.assert_equal(result, expected)
        tm.assert_equal(df["A"].loc[False], expected["A"])

    @pytest.mark.parametrize(
        "index",
        [
            pd.Index([0, 1, "x"], dtype=object),
            pd.Index([False, 0, "x"], dtype=object),
            pd.MultiIndex.from_tuples([(0, "a"), (1, "b"), ("x", "c")]),
        ],
    )
    @pytest.mark.parametrize("bool_value", [True, False])
    def test_loc_bool_label_does_not_match_int(
        self, index, frame_or_series, bool_value
    ):
        # GH#50165 object-dtype lookups would otherwise match False to 0
        obj = frame_or_series(range(3), index=index)
        msg = f"{bool_value}: boolean label can not be used without a boolean index"
        with pytest.raises(KeyError, match=msg):
            obj.loc[bool_value]

    def test_loc_bool_slice_raises(self, index, frame_or_series):
        # GH20432
        message = (
            r"slice\(True, False, None\): boolean values can not be used in a slice"
        )
        obj = frame_or_series(index=index, dtype="object")
        with pytest.raises(TypeError, match=message):
            obj.loc[True:False]


class TestLocBooleanMask:
    def test_loc_setitem_bool_mask_timedeltaindex(self):
        # GH#14946
        df = pd.DataFrame({"x": range(10)})
        df.index = pd.to_timedelta(range(10), unit="s")
        conditions = [df["x"] > 3, df["x"] == 3, df["x"] < 3]
        expected_data = [
            [0, 1, 2, 3, 10, 10, 10, 10, 10, 10],
            [0, 1, 2, 10, 4, 5, 6, 7, 8, 9],
            [10, 10, 10, 3, 4, 5, 6, 7, 8, 9],
        ]
        for cond, data in zip(conditions, expected_data, strict=True):
            result = df.copy()
            result.loc[cond, "x"] = 10

            expected = pd.DataFrame(
                data,
                index=pd.to_timedelta(range(10), unit="s"),
                columns=["x"],
                dtype="int64",
            )
            tm.assert_frame_equal(expected, result)

    @pytest.mark.parametrize("tz", [None, "UTC"])
    def test_loc_setitem_mask_with_datetimeindex_tz(self, tz):
        # GH#16889
        # support .loc with alignment and tz-aware DatetimeIndex
        mask = np.array([True, False, True, False])

        idx = pd.date_range("20010101", periods=4, tz=tz)
        df = pd.DataFrame({"a": np.arange(4)}, index=idx).astype("float64")

        result = df.copy()
        result.loc[mask, :] = df.loc[mask, :]
        tm.assert_frame_equal(result, df)

        result = df.copy()
        result.loc[mask] = df.loc[mask]
        tm.assert_frame_equal(result, df)

    def test_loc_setitem_mask_and_label_with_datetimeindex(self):
        # GH#9478
        # a datetimeindex alignment issue with partial setting
        df = pd.DataFrame(
            np.arange(6.0).reshape(3, 2),
            columns=list("AB"),
            index=pd.date_range("1/1/2000", periods=3, freq="1h"),
        )
        expected = df.copy()
        expected["C"] = [expected.index[0], pd.NaT, pd.NaT]

        mask = df.A < 1
        df.loc[mask, "C"] = df.loc[mask].index
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_mask_td64_series_value(self):
        # GH#23462 key list of bools, value is a Series
        td1 = pd.Timedelta(0)
        td2 = pd.Timedelta(28767471428571405)
        df = pd.DataFrame({"col": pd.Series([td1, td2])})
        df_copy = df.copy()
        ser = pd.Series([td1])

        expected = df["col"].iloc[1]._value
        df.loc[[True, False]] = ser
        result = df["col"].iloc[1]._value

        assert expected == result
        tm.assert_frame_equal(df, df_copy)

    def test_loc_setitem_boolean_and_column(self, float_frame):
        expected = float_frame.copy()
        mask = float_frame["A"] > 0

        float_frame.loc[mask, "B"] = 0

        values = expected.values.copy()
        values[mask.values, 1] = 0
        expected = pd.DataFrame(values, index=expected.index, columns=expected.columns)
        tm.assert_frame_equal(float_frame, expected)

    def test_loc_setitem_ndframe_values_alignment(self):
        # GH#45501
        df = pd.DataFrame({"a": [1, 2, 3], "b": [4, 5, 6]})
        df.loc[[False, False, True], ["a"]] = pd.DataFrame(
            {"a": [10, 20, 30]}, index=[2, 1, 0]
        )

        expected = pd.DataFrame({"a": [1, 2, 10], "b": [4, 5, 6]})
        tm.assert_frame_equal(df, expected)

        # same thing with Series RHS
        df = pd.DataFrame({"a": [1, 2, 3], "b": [4, 5, 6]})
        df.loc[[False, False, True], ["a"]] = pd.Series([10, 11, 12], index=[2, 1, 0])
        tm.assert_frame_equal(df, expected)

        # same thing but setting "a" instead of ["a"]
        df = pd.DataFrame({"a": [1, 2, 3], "b": [4, 5, 6]})
        df.loc[[False, False, True], "a"] = pd.Series([10, 11, 12], index=[2, 1, 0])
        tm.assert_frame_equal(df, expected)

        df = pd.DataFrame({"a": [1, 2, 3], "b": [4, 5, 6]})
        df_orig = df.copy()
        ser = df["a"]
        ser.loc[[False, False, True]] = pd.Series([10, 11, 12], index=[2, 1, 0])
        tm.assert_frame_equal(df, df_orig)

    def test_loc_indexer_empty_broadcast(self):
        # GH#51450
        df = pd.DataFrame({"a": [], "b": []}, dtype=object)
        expected = df.copy()
        df.loc[np.array([], dtype=np.bool_), ["a"]] = df["a"].copy()
        tm.assert_frame_equal(df, expected)

    def test_loc_indexer_all_false_broadcast(self):
        # GH#51450
        df = pd.DataFrame({"a": ["x"], "b": ["y"]}, dtype=object)
        expected = df.copy()
        df.loc[np.array([False], dtype=np.bool_), ["a"]] = df["b"].copy()
        tm.assert_frame_equal(df, expected)

    def test_loc_indexer_length_one(self):
        # GH#51435
        df = pd.DataFrame({"a": ["x"], "b": ["y"]}, dtype=object)
        expected = pd.DataFrame({"a": ["y"], "b": ["y"]}, dtype=object)
        df.loc[np.array([True], dtype=np.bool_), ["a"]] = df["b"].copy()
        tm.assert_frame_equal(df, expected)


class TestLocListlike:
    @pytest.mark.parametrize("box", [lambda x: x, np.asarray, list])
    def test_loc_getitem_list_of_labels_categoricalindex_with_na(self, box):
        # passing a list can include valid categories _or_ NA values
        ci = pd.CategoricalIndex(["A", "B", np.nan])
        ser = pd.Series(range(3), index=ci)

        result = ser.loc[box(ci)]
        tm.assert_series_equal(result, ser)

        result = ser[box(ci)]
        tm.assert_series_equal(result, ser)

        result = ser.to_frame().loc[box(ci)]
        tm.assert_frame_equal(result, ser.to_frame())

        ser2 = ser[:-1]
        ci2 = ci[1:]
        # but if there are no NAs present, this should raise KeyError
        msg = "not in index"
        with pytest.raises(KeyError, match=msg):
            ser2.loc[box(ci2)]

        with pytest.raises(KeyError, match=msg):
            ser2[box(ci2)]

        with pytest.raises(KeyError, match=msg):
            ser2.to_frame().loc[box(ci2)]

    def test_loc_getitem_series_label_list_missing_values(self):
        # gh-11428
        key = np.array(
            ["2001-01-04", "2001-01-02", "2001-01-04", "2001-01-14"], dtype="datetime64"
        )
        ser = pd.Series([2, 5, 8, 11], pd.date_range("2001-01-01", freq="D", periods=4))
        with pytest.raises(KeyError, match="not in index"):
            ser.loc[key]

    def test_loc_getitem_series_label_list_missing_integer_values(self):
        # GH: 25927
        ser = pd.Series(
            index=np.array([9730701000001104, 10049011000001109]),
            data=np.array([999000011000001104, 999000011000001104]),
        )
        with pytest.raises(KeyError, match="not in index"):
            ser.loc[np.array([9730701000001104, 10047311000001102])]

    @pytest.mark.parametrize("to_period", [True, False])
    def test_loc_getitem_listlike_of_datetimelike_keys(self, to_period):
        # GH#11497

        idx = pd.date_range("2011-01-01", "2011-01-02", freq="D", name="idx")
        if to_period:
            idx = idx.to_period("D")
        ser = pd.Series([0.1, 0.2], index=idx, name="s")

        keys = [pd.Timestamp("2011-01-01"), pd.Timestamp("2011-01-02")]
        if to_period:
            keys = [x.to_period("D") for x in keys]
        result = ser.loc[keys]
        exp = pd.Series([0.1, 0.2], index=idx, name="s")
        if not to_period:
            exp.index = exp.index._with_freq(None)
        tm.assert_series_equal(result, exp, check_index_type=True)

        keys = [
            pd.Timestamp("2011-01-02"),
            pd.Timestamp("2011-01-02"),
            pd.Timestamp("2011-01-01"),
        ]
        if to_period:
            keys = [x.to_period("D") for x in keys]
        exp = pd.Series(
            [0.2, 0.2, 0.1], index=pd.Index(keys, name="idx", dtype=idx.dtype), name="s"
        )
        result = ser.loc[keys]
        tm.assert_series_equal(result, exp, check_index_type=True)

        keys = [
            pd.Timestamp("2011-01-03"),
            pd.Timestamp("2011-01-02"),
            pd.Timestamp("2011-01-03"),
        ]
        if to_period:
            keys = [x.to_period("D") for x in keys]

        with pytest.raises(KeyError, match="not in index"):
            ser.loc[keys]

    def test_loc_named_index(self):
        # GH#17110 - loc should preserve the original index name,
        # not adopt the key's index name
        df = pd.DataFrame(
            [[1, 2], [4, 5], [7, 8]],
            index=["cobra", "viper", "sidewinder"],
            columns=["max_speed", "shield"],
        )
        expected = df.iloc[:2]
        result = df.loc[pd.Index(["cobra", "viper"], name="foo")]
        tm.assert_frame_equal(result, expected)
        assert result.index.name is None

    def test_loc_setitem_single_column_listlike_value(self):
        # GH#44103
        df = pd.DataFrame({"a": [None, "two"]}, index=[0, 1], dtype="string")
        df.loc[0, ["a"]] = ["one"]
        expected = pd.DataFrame({"a": ["one", "two"]}, index=[0, 1], dtype="string")
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_single_column_ea_value(self):
        # GH#44103
        df = pd.DataFrame({"a": [None, "two"]}, index=[0, 1], dtype="string")
        df.loc[0, ["a"]] = pd.array(["one"], dtype="string")
        expected = pd.DataFrame({"a": ["one", "two"]}, index=[0, 1], dtype="string")
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_multi_column_listlike_value(self):
        # GH#44103 - multi-column assignment with a list-like value on a
        # single-block DataFrame (EA dtype)
        df = pd.DataFrame(
            {"a": [None, "two"], "b": ["1", "2"]}, index=[0, 1], dtype="string"
        )
        df.loc[0, ["a", "b"]] = ["new_a", "new_b"]
        expected = pd.DataFrame(
            {"a": ["new_a", "two"], "b": ["new_b", "2"]},
            index=[0, 1],
            dtype="string",
        )
        tm.assert_frame_equal(df, expected)


@pytest.mark.parametrize(
    "indexer_name, col_key",
    [
        ("loc", ["a", "b"]),
        ("iloc", [0, 1]),
        ("loc", [True, True]),
        ("loc", slice("a", "b")),
        ("iloc", slice(0, 2)),
    ],
)
@pytest.mark.parametrize(
    "value",
    [
        [[1, 2], [3, 4]],
        [(1, 2), (3, 4)],
        [[1, 2], [3, 4, 5]],
        ([1, 2], [3, 4]),
        ([1, 2], [3, 4, 5]),
    ],
)
def test_setitem_int_row_listlike_cols_nested_value(indexer_name, col_key, value):
    # GH#65241 the GH#44103 fix forced the split path for a scalar row plus
    #  list-like columns on any single-block frame; on non-extension blocks
    #  that transposed nested values and raised on ragged ones
    df = pd.DataFrame({"a": [1, "x"], "b": [2, "y"]}, dtype=object)
    assert df._mgr.is_single_block and not df._mgr.blocks[0].is_extension

    getattr(df, indexer_name)[0, col_key] = value

    expected = pd.DataFrame({"a": [value[0], "x"], "b": [value[1], "y"]}, dtype=object)
    tm.assert_frame_equal(df, expected)


@pytest.mark.parametrize("indexer_name, col_key", [("loc", ["a"]), ("iloc", [0])])
def test_setitem_int_row_single_col_nested_value(indexer_name, col_key):
    # GH#65241 the split path raised ValueError for a length-1 list of lists
    df = pd.DataFrame({"a": [1, "x"], "b": [2, "y"]}, dtype=object)

    getattr(df, indexer_name)[0, col_key] = [[1, 2]]

    expected = pd.DataFrame({"a": [[1, 2], "x"], "b": [2, "y"]}, dtype=object)
    tm.assert_frame_equal(df, expected)


def test_loc_setitem_int_row_length_mismatch_message():
    # GH#65241 a numpy-dtype single-block frame takes the non-split path, where
    #  numpy raises; frames that take the split path get pandas' message
    df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
    assert df._mgr.is_single_block
    with pytest.raises(ValueError, match="setting an array element with a sequence"):
        df.loc[0, ["a", "b"]] = [7, 8, 9]

    df2 = pd.DataFrame({"a": [1, 2], "b": [3, 4], "c": ["u", "v"]})
    assert not df2._mgr.is_single_block
    msg = "Must have equal len keys and value when setting with an iterable"
    with pytest.raises(ValueError, match=msg):
        df2.loc[0, ["a", "b"]] = [7, 8, 9]


def test_loc_setitem_empty_frame_empty_column_key_length_mismatch():
    # GH#58517 an empty multi-block frame takes the split path; an empty column
    #  key with a non-empty value must raise the length-mismatch ValueError
    #  instead of falling into the setitem-with-expansion branch
    df = pd.DataFrame(
        {"a": pd.Series([], dtype="int64"), "b": pd.Series([], dtype="float64")}
    )
    assert not df._mgr.is_single_block
    msg = "Must have equal len keys and value when setting with an iterable"
    with pytest.raises(ValueError, match=msg):
        df.loc[:, []] = [1, 2, 3]


@pytest.mark.parametrize(
    "columns, column_key, expected_columns",
    [
        ([2011, 2012, 2013], [2011, 2012], [0, 1]),
        ([2011, 2012, "All"], [2011, 2012], [0, 1]),
        ([2011, 2012, "All"], [2011, "All"], [0, 2]),
    ],
)
def test_loc_getitem_label_list_integer_labels(columns, column_key, expected_columns):
    # gh-14836
    df = pd.DataFrame(
        np.random.default_rng(2).random((3, 3)), columns=columns, index=list("ABC")
    )
    expected = df.iloc[:, expected_columns]
    result = df.loc[["A", "B", "C"], column_key]

    tm.assert_frame_equal(result, expected, check_column_type=True)


def test_loc_setitem_float_intindex():
    # GH 8720
    rand_data = np.random.default_rng(2).standard_normal((8, 4))
    result = pd.DataFrame(rand_data)
    result.loc[:, 0.5] = np.nan
    expected_data = np.hstack((rand_data, np.array([np.nan] * 8).reshape(8, 1)))
    expected = pd.DataFrame(expected_data, columns=[0.0, 1.0, 2.0, 3.0, 0.5])
    tm.assert_frame_equal(result, expected)

    result = pd.DataFrame(rand_data)
    result.loc[:, 0.5] = np.nan
    tm.assert_frame_equal(result, expected)


def test_loc_axis_1_slice():
    # GH 10586
    cols = [(yr, m) for yr in [2014, 2015] for m in [7, 8, 9, 10]]
    df = pd.DataFrame(
        np.ones((10, 8)),
        index=tuple("ABCDEFGHIJ"),
        columns=pd.MultiIndex.from_tuples(cols),
    )
    result = df.loc(axis=1)[(2014, 9) : (2015, 8)]
    expected = pd.DataFrame(
        np.ones((10, 4)),
        index=tuple("ABCDEFGHIJ"),
        columns=pd.MultiIndex.from_tuples(
            [(2014, 9), (2014, 10), (2015, 7), (2015, 8)]
        ),
    )
    tm.assert_frame_equal(result, expected)


def test_loc_set_dataframe_multiindex():
    # GH 14592
    expected = pd.DataFrame(
        "a", index=range(2), columns=pd.MultiIndex.from_product([range(2), range(2)])
    )
    result = expected.copy()
    result.loc[0, [(0, 1)]] = result.loc[0, [(0, 1)]]
    tm.assert_frame_equal(result, expected)


def test_loc_mixed_int_float():
    # GH#19456
    ser = pd.Series(range(2), pd.Index([1, 2.0], dtype=object))

    result = ser.loc[1]
    assert result == 0


def test_loc_with_positional_slice_raises():
    # GH#31840
    ser = pd.Series(range(4), index=["A", "B", "C", "D"])

    msg = r"cannot do slice indexing on Index with these indexers \[3\] of type int"
    with pytest.raises(TypeError, match=msg):
        ser.loc[:3] = 2


def test_loc_slice_disallows_positional():
    # GH#16121, GH#24612, GH#31810
    dti = pd.date_range("2016-01-01", periods=3)
    df = pd.DataFrame(np.random.default_rng(2).random((3, 2)), index=dti)

    ser = df[0]

    msg = (
        "cannot do slice indexing on DatetimeIndex with these "
        r"indexers \[1\] of type int"
    )

    for obj in [df, ser]:
        with pytest.raises(TypeError, match=msg):
            obj.loc[1:3]

        with pytest.raises(TypeError, match=msg):
            obj.loc[1:3] = 1

    with pytest.raises(TypeError, match=msg):
        df.loc[1:3, 1]

    with pytest.raises(TypeError, match=msg):
        df.loc[1:3, 1] = 2


def test_loc_setitem_int_slice_decimal_index(frame_or_series):
    # GH#70219 integer slice bounds are labels for a Decimal index, as in getitem
    pa = pytest.importorskip("pyarrow")
    values = [Decimal(1), Decimal(3), Decimal(5)]
    index = pd.Index(pd.array(values, dtype=pd.ArrowDtype(pa.decimal128(5, 2))))
    obj = frame_or_series(range(3), index=index)

    expected = frame_or_series([99, 99, 2], index=index)
    tm.assert_equal(obj.loc[0:4], obj.iloc[:2])
    obj.loc[0:4] = 99
    tm.assert_equal(obj, expected)


def test_loc_setitem_int_slice_decimal_multiindex_level(frame_or_series):
    # GH#70219
    level = pd.Index([Decimal(1), Decimal(3), Decimal(5)], dtype=object)
    index = pd.MultiIndex.from_arrays([level, ["a", "b", "c"]])
    obj = frame_or_series(range(3), index=index)

    expected = frame_or_series([99, 99, 2], index=index)
    tm.assert_equal(obj.loc[0:4], obj.iloc[:2])
    obj.loc[0:4] = 99
    tm.assert_equal(obj, expected)


@pytest.mark.parametrize("values", [[Decimal(1), Decimal(3), Decimal(5)], [1, 2.5, 5]])
def test_loc_slice_object_numeric_index_missing_bound(values, frame_or_series):
    # GH#70295 bounds missing from a monotonic index slice by sort order
    index = pd.Index(values, dtype=object)
    obj = frame_or_series(range(3), index=index)

    tm.assert_equal(obj.loc[0:4], obj.iloc[:2])
    tm.assert_equal(obj.loc[2:9], obj.iloc[1:])


@pytest.mark.parametrize("values", [["b", "a", "c"], ["b", np.nan, "a"]])
@pytest.mark.parametrize("dtype", [object, "str"])
def test_loc_slice_unsorted_string_index_numeric_bound(values, dtype, frame_or_series):
    # GH#70295 sorting cannot help, so raise TypeError rather than KeyError
    obj = frame_or_series(range(3), index=pd.Index(values, dtype=dtype))
    msg = r"cannot do slice indexing on Index with these indexers \[1\] of type int"
    with pytest.raises(TypeError, match=msg):
        obj.loc[1:2]


def test_loc_datetimelike_mismatched_dtypes():
    # GH#32650 dont mix and match datetime/timedelta/period dtypes

    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((5, 3)),
        columns=["a", "b", "c"],
        index=pd.date_range("2012", freq="h", periods=5),
    )
    # create dataframe with non-unique DatetimeIndex
    df = df.iloc[[0, 2, 2, 3]].copy()

    dti = df.index
    tdi = pd.TimedeltaIndex(dti.asi8)  # matching i8 values

    msg = r"None of \[TimedeltaIndex.* are in the \[index\]"
    with pytest.raises(KeyError, match=msg):
        df.loc[tdi]

    with pytest.raises(KeyError, match=msg):
        df["a"].loc[tdi]


def test_loc_with_period_index_indexer():
    # GH#4125
    idx = pd.period_range("2002-01", "2003-12", freq="M")
    df = pd.DataFrame(np.random.default_rng(2).standard_normal((24, 10)), index=idx)
    tm.assert_frame_equal(df, df.loc[idx])
    tm.assert_frame_equal(df, df.loc[list(idx)])
    tm.assert_frame_equal(df, df.loc[list(idx)])
    tm.assert_frame_equal(df.iloc[0:5], df.loc[idx[0:5]])
    tm.assert_frame_equal(df, df.loc[list(idx)])


def test_loc_setitem_multiindex_timestamp():
    # GH#13831
    vals = np.random.default_rng(2).standard_normal((8, 6))
    idx = pd.date_range("1/1/2000", periods=8)
    cols = ["A", "B", "C", "D", "E", "F"]
    exp = pd.DataFrame(vals, index=idx, columns=cols)
    exp.loc[exp.index[1], ("A", "B")] = np.nan
    vals[1][0:2] = np.nan
    res = pd.DataFrame(vals, index=idx, columns=cols)
    tm.assert_frame_equal(res, exp)


def test_loc_getitem_multiindex_tuple_level():
    # GH#27591
    lev1 = ["a", "b", "c"]
    lev2 = [(0, 1), (1, 0)]
    lev3 = [0, 1]
    cols = pd.MultiIndex.from_product([lev1, lev2, lev3], names=["x", "y", "z"])
    df = pd.DataFrame(6, index=range(5), columns=cols)

    # the lev2[0] here should be treated as a single label, not as a sequence
    #  of labels
    result = df.loc[:, (lev1[0], lev2[0], lev3[0])]

    # GH#18631 all three levels are scalar-indexed so all are dropped;
    # the tuple (0, 1) is a scalar label in level y, not a sequence of labels.
    # df.loc[:, full_key] should match df[full_key]
    expected_loc = df[(lev1[0], lev2[0], lev3[0])]
    tm.assert_series_equal(result, expected_loc)

    expected_xs = df.iloc[:, :1]
    alt = df.xs((lev1[0], lev2[0], lev3[0]), level=[0, 1, 2], axis=1)
    tm.assert_frame_equal(alt, expected_xs)

    # same thing on a Series
    ser = df.iloc[0]
    expected2 = ser.iloc[:1]

    alt2 = ser.xs((lev1[0], lev2[0], lev3[0]), level=[0, 1, 2], axis=0)
    tm.assert_series_equal(alt2, expected2)

    result2 = ser.loc[lev1[0], lev2[0], lev3[0]]
    assert result2 == 6


def test_loc_getitem_nullable_index_with_duplicates():
    # GH#34497
    df = pd.DataFrame(
        data=np.array([[1, 2, 3, 4], [5, 6, 7, 8], [1, 2, pd.NA, pd.NA]]).T,
        columns=["a", "b", "c"],
        dtype="Int64",
    )
    df2 = df.set_index("c")
    assert df2.index.dtype == "Int64"

    res = df2.loc[1]
    expected = pd.Series([1, 5], index=df2.columns, dtype="Int64", name=1)
    tm.assert_series_equal(res, expected)

    # pd.NA and duplicates in an object-dtype Index
    df2.index = df2.index.astype(object)
    res = df2.loc[1]
    tm.assert_series_equal(res, expected)


@pytest.mark.parametrize("value", [300, np.uint16(300), np.int16(300)])
def test_loc_setitem_uint8_upcast(value):
    # GH#26049

    df = pd.DataFrame([1, 2, 3, 4], columns=["col1"], dtype="uint8")
    with pytest.raises(TypeError, match="Invalid value"):
        df.loc[2, "col1"] = value  # value that can't be held in uint8


@pytest.mark.parametrize(
    "fill_val,exp_dtype",
    [
        (pd.Timestamp("2022-01-06"), "datetime64[ns]"),
        (
            pd.Timestamp("2022-01-07", tz="America/New_York"),
            "datetime64[ns, America/New_York]",
        ),
    ],
)
def test_loc_setitem_using_datetimelike_str_as_index(fill_val, exp_dtype):
    data = ["2022-01-02", "2022-01-03", "2022-01-04", fill_val.date()]
    index = pd.DatetimeIndex(data, tz=fill_val.tz, dtype=exp_dtype)
    df = pd.DataFrame([10, 11, 12, 14], columns=["a"], index=index)
    # adding new row using an unexisting datetime-like str index
    df.loc["2022-01-08", "a"] = 13

    data.append("2022-01-08")
    expected_index = pd.DatetimeIndex(data, dtype=exp_dtype)
    tm.assert_index_equal(df.index, expected_index, exact=True)


def test_loc_set_int_dtype():
    # GH#23326
    df = pd.DataFrame([list("abc")])
    df.loc[:, "col1"] = 5

    expected = pd.DataFrame({0: ["a"], 1: ["b"], 2: ["c"], "col1": [5]})
    tm.assert_frame_equal(df, expected)


@pytest.mark.filterwarnings(r"ignore:Period with BDay freq is deprecated:FutureWarning")
@pytest.mark.filterwarnings(r"ignore:PeriodDtype\[B\] is deprecated:FutureWarning")
def test_loc_periodindex_3_levels():
    # GH#24091
    p_index = pd.PeriodIndex(
        ["20181101 1100", "20181101 1200", "20181102 1300", "20181102 1400"],
        name="datetime",
        freq="B",
    )
    mi_series = pd.DataFrame(
        [["A", "B", 1.0], ["A", "C", 2.0], ["Z", "Q", 3.0], ["W", "F", 4.0]],
        index=p_index,
        columns=["ONE", "TWO", "VALUES"],
    )
    mi_series = mi_series.set_index(["ONE", "TWO"], append=True)["VALUES"]
    assert mi_series.loc[(p_index[0], "A", "B")] == 1.0


def test_loc_setitem_pyarrow_strings():
    # GH#52319
    pytest.importorskip("pyarrow")
    df = pd.DataFrame(
        {
            "strings": pd.Series(["A", "B", "C"], dtype="string[pyarrow]"),
            "ids": pd.Series([True, True, False]),
        }
    )
    new_value = pd.Series(["X", "Y"])
    df.loc[df.ids, "strings"] = new_value

    expected_df = pd.DataFrame(
        {
            "strings": pd.Series(["X", "Y", "C"], dtype="string[pyarrow]"),
            "ids": pd.Series([True, True, False]),
        }
    )

    tm.assert_frame_equal(df, expected_df)


class TestLocSeries:
    @pytest.mark.parametrize("val,expected", [(2**63 - 1, 3), (2**63, 4)])
    def test_loc_uint64(self, val, expected):
        # see GH#19399
        ser = pd.Series({2**63 - 1: 3, 2**63: 4})
        assert ser.loc[val] == expected

    def test_loc_getitem(self, string_series, datetime_series):
        inds = string_series.index[[3, 4, 7]]
        tm.assert_series_equal(string_series.loc[inds], string_series.reindex(inds))
        tm.assert_series_equal(string_series.iloc[5::2], string_series[5::2])

        # slice with indices
        d1, d2 = datetime_series.index[[5, 15]]
        result = datetime_series.loc[d1:d2]
        expected = datetime_series.truncate(d1, d2)
        tm.assert_series_equal(result, expected)

        # boolean
        mask = string_series > string_series.median()
        tm.assert_series_equal(string_series.loc[mask], string_series[mask])

        # ask for index value
        assert datetime_series.loc[d1] == datetime_series[d1]
        assert datetime_series.loc[d2] == datetime_series[d2]

    def test_loc_getitem_not_monotonic(self, datetime_series):
        d1, d2 = datetime_series.index[[5, 15]]

        ts2 = datetime_series[::2].iloc[[1, 2, 0]]

        msg = r"Timestamp\('2000-01-10 00:00:00'\)"
        with pytest.raises(KeyError, match=msg):
            ts2.loc[d1:d2]
        with pytest.raises(KeyError, match=msg):
            ts2.loc[d1:d2] = 0

    def test_loc_getitem_setitem_integer_slice_keyerrors(self):
        ser = pd.Series(
            np.random.default_rng(2).standard_normal(10), index=list(range(0, 20, 2))
        )

        # this is OK
        cp = ser.copy()
        cp.iloc[4:10] = 0
        assert (cp.iloc[4:10] == 0).all()

        # so is this
        cp = ser.copy()
        cp.iloc[3:11] = 0
        assert (cp.iloc[3:11] == 0).values.all()

        result = ser.iloc[2:6]
        result2 = ser.loc[3:11]
        expected = ser.reindex([4, 6, 8, 10])

        tm.assert_series_equal(result, expected)
        tm.assert_series_equal(result2, expected)

        # non-monotonic, raise KeyError
        s2 = ser.iloc[list(range(5)) + list(range(9, 4, -1))]
        msg = "non-monotonic index with a missing label 3"
        with pytest.raises(KeyError, match=msg):
            s2.loc[3:11]
        with pytest.raises(KeyError, match=msg):
            s2.loc[3:11] = 0

    def test_loc_getitem_iterator(self, string_series):
        idx = iter(string_series.index[:10])
        result = string_series.loc[idx]
        tm.assert_series_equal(result, string_series[:10])

    def test_loc_setitem_boolean(self, string_series):
        mask = string_series > string_series.median()

        result = string_series.copy()
        result.loc[mask] = 0
        expected = string_series
        expected[mask] = 0
        tm.assert_series_equal(result, expected)

    def test_loc_setitem_corner(self, string_series):
        inds = list(string_series.index[[5, 8, 12]])
        string_series.loc[inds] = 5
        msg = r"\['foo'\] not in index"
        with pytest.raises(KeyError, match=msg):
            string_series.loc[[*inds, "foo"]] = 5

    def test_basic_setitem_with_labels(self, datetime_series):
        indices = datetime_series.index[[5, 10, 15]]

        cp = datetime_series.copy()
        exp = datetime_series.copy()
        cp[indices] = 0
        exp.loc[indices] = 0
        tm.assert_series_equal(cp, exp)

        cp = datetime_series.copy()
        exp = datetime_series.copy()
        cp[indices[0] : indices[2]] = 0
        exp.loc[indices[0] : indices[2]] = 0
        tm.assert_series_equal(cp, exp)

    def test_loc_setitem_listlike_of_ints(self):
        # integer indexes, be careful
        ser = pd.Series(
            np.random.default_rng(2).standard_normal(10), index=list(range(0, 20, 2))
        )
        inds = [0, 4, 6]
        arr_inds = np.array([0, 4, 6])

        cp = ser.copy()
        exp = ser.copy()
        ser[inds] = 0
        ser.loc[inds] = 0
        tm.assert_series_equal(cp, exp)

        cp = ser.copy()
        exp = ser.copy()
        ser[arr_inds] = 0
        ser.loc[arr_inds] = 0
        tm.assert_series_equal(cp, exp)

        inds_notfound = [0, 4, 5, 6]
        arr_inds_notfound = np.array([0, 4, 5, 6])
        msg = r"\[5\] not in index"
        with pytest.raises(KeyError, match=msg):
            ser[inds_notfound] = 0
        with pytest.raises(Exception, match=msg):
            ser[arr_inds_notfound] = 0

    def test_loc_setitem_dt64tz_values(self):
        # GH#12089
        ser = pd.Series(
            pd.date_range("2011-01-01", periods=3, tz="America/New_York"),
            index=["a", "b", "c"],
        )
        s2 = ser.copy()
        expected = pd.Timestamp("2011-01-03", tz="America/New_York")
        s2.loc["a"] = expected
        result = s2.loc["a"]
        assert result == expected

        s2 = ser.copy()
        s2.iloc[0] = expected
        result = s2.iloc[0]
        assert result == expected

        s2 = ser.copy()
        s2["a"] = expected
        result = s2["a"]
        assert result == expected

    @pytest.mark.parametrize("array_fn", [np.array, pd.array, list, tuple])
    @pytest.mark.parametrize("size", [0, 4, 5, 6])
    def test_loc_iloc_setitem_with_listlike(self, size, array_fn):
        # GH37748
        # testing insertion, in a Series of size N (here 5), of a listlike object
        # of size  0, N-1, N, N+1

        arr = array_fn([0] * size)
        expected = pd.Series([arr, 0, 0, 0, 0], index=list("abcde"), dtype=object)

        ser = pd.Series(0, index=list("abcde"), dtype=object)
        ser.loc["a"] = arr
        tm.assert_series_equal(ser, expected)

        ser = pd.Series(0, index=list("abcde"), dtype=object)
        ser.iloc[0] = arr
        tm.assert_series_equal(ser, expected)

    @pytest.mark.parametrize("indexer", [pd.IndexSlice["A", :], ("A", slice(None))])
    def test_loc_series_getitem_too_many_dimensions(self, indexer):
        # GH#35349
        ser = pd.Series(
            index=pd.MultiIndex.from_tuples([("A", "0"), ("A", "1"), ("B", "0")]),
            data=[21, 22, 23],
        )
        msg = "Too many indexers"
        with pytest.raises(IndexingError, match=msg):
            ser.loc[indexer, :]

        with pytest.raises(IndexingError, match=msg):
            ser.loc[indexer, :] = 1

    def test_loc_setitem(self, string_series):
        inds = string_series.index[[3, 4, 7]]

        result = string_series.copy()
        result.loc[inds] = 5

        expected = string_series.copy()
        expected.iloc[[3, 4, 7]] = 5
        tm.assert_series_equal(result, expected)

        result.iloc[5:10] = 10
        expected[5:10] = 10
        tm.assert_series_equal(result, expected)

        # set slice with indices
        d1, d2 = string_series.index[[5, 15]]
        result.loc[d1:d2] = 6
        expected[5:16] = 6  # because it's inclusive
        tm.assert_series_equal(result, expected)

        # set index value
        string_series.loc[d1] = 4
        string_series.loc[d2] = 6
        assert string_series[d1] == 4
        assert string_series[d2] == 6

    @pytest.mark.parametrize("dtype", ["object", "string"])
    def test_loc_assign_dict_to_row(self, dtype):
        # GH41044
        df = pd.DataFrame({"A": ["abc", "def"], "B": ["ghi", "jkl"]}, dtype=dtype)
        df.loc[0, :] = {"A": "newA", "B": "newB"}

        expected = pd.DataFrame(
            {"A": ["newA", "def"], "B": ["newB", "jkl"]}, dtype=dtype
        )

        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_dict_timedelta_multiple_set(self):
        # GH 16309
        result = pd.DataFrame(columns=["time", "value"])
        result.loc[1] = {"time": pd.Timedelta(6, unit="s"), "value": "foo"}
        result.loc[1] = {"time": pd.Timedelta(6, unit="s"), "value": "foo"}
        expected = pd.DataFrame(
            [[pd.Timedelta(6, unit="s"), "foo"]], columns=["time", "value"], index=[1]
        )
        tm.assert_frame_equal(result, expected)

    def test_loc_set_multiple_items_in_multiple_new_columns(self):
        # GH 25594
        df = pd.DataFrame(index=[1, 2], columns=["a"])
        df.loc[1, ["b", "c"]] = [6, 7]

        expected = pd.DataFrame(
            {
                "a": pd.Series([np.nan, np.nan], dtype="object"),
                "b": [6, np.nan],
                "c": [7, np.nan],
            },
            index=[1, 2],
        )

        tm.assert_frame_equal(df, expected)

    def test_getitem_loc_str_periodindex(self):
        # GH#33964
        msg = "Period with BDay freq is deprecated"
        with tm.assert_produces_warning(FutureWarning, match=msg):
            index = pd.period_range(start="2000", periods=20, freq="B")
            series = pd.Series(range(20), index=index)
            assert series.loc["2000-01-14"] == 9

    def test_loc_nonunique_masked_index(self):
        # GH 57027
        ids = list(range(11))
        index = pd.Index(ids * 1000, dtype="Int64")
        df = pd.DataFrame({"val": np.arange(len(index), dtype=np.intp)}, index=index)
        result = df.loc[ids]
        expected = pd.DataFrame(
            {"val": index.argsort(kind="stable").astype(np.intp)},
            index=pd.Index(np.array(ids).repeat(1000), dtype="Int64"),
        )
        tm.assert_frame_equal(result, expected)

    def test_loc_index_alignment_for_series(self):
        # GH #56024
        df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
        other = pd.Series([200, 999], index=[1, 0])
        df.loc[:, "a"] = other
        expected = pd.DataFrame({"a": [999, 200], "b": [3, 4]})
        tm.assert_frame_equal(expected, df)

    @pytest.mark.parametrize("dtype", ["str", object])
    def test_loc_reindexing_of_empty_index(self, dtype):
        # GH 57735
        df = pd.DataFrame(index=[1, 1, 2, 2], data=["1", "1", "2", "2"], dtype=dtype)
        df.loc[pd.Series([False] * 4, index=df.index, name=0), 0] = df[0]
        expected = pd.DataFrame(
            index=[1, 1, 2, 2], data=["1", "1", "2", "2"], dtype=dtype
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "df, row_index, col_index, expected_df",
        [
            [
                pd.DataFrame([[1, 2, 3], [4, 5, 6]], columns=list("ABC")),
                slice(0, 3),
                ["A", "B", "C"],
                pd.DataFrame([[10, 10, 10], [20, 20, 20]], columns=list("ABC")),
            ],
            [
                pd.DataFrame([[1, 2, 3], [4, 5, 6]], columns=list("ABC")),
                slice(None),
                ["A", "B", "C"],
                pd.DataFrame([[10, 10, 10], [20, 20, 20]], columns=list("ABC")),
            ],
            [
                pd.DataFrame([[1, 2, 3], [4, 5, 6], [7, 8, 9]], columns=list("ABC")),
                [True, True, True],
                ["A", "B", "C"],
                pd.DataFrame(
                    [[10, 10, 10], [20, 20, 20], [30, 30, 30]], columns=list("ABC")
                ),
            ],
            [
                pd.DataFrame([[1, 2, 3], [4, 5, 6], [7, 8, 9]], columns=list("ABC")),
                slice(0, 4),
                ["A", "B", "C"],
                pd.DataFrame(
                    [[10, 10, 10], [20, 20, 20], [30, 30, 30]], columns=list("ABC")
                ),
            ],
            [
                pd.DataFrame([[1, 2, 3], [4, 5, 6], [7, 8, 9]], columns=list("ABC")),
                slice(None),
                slice("A", "C"),
                pd.DataFrame(
                    [[10, 10, 10], [20, 20, 20], [30, 30, 30]], columns=list("ABC")
                ),
            ],
            [
                pd.DataFrame([[1, 2, 3], [4, 5, 6], [7, 8, 9]], columns=list("ABC")),
                slice(None),
                pd.Series(
                    {
                        "A": True,
                        "C": False,
                        "B": True,
                    }
                ),
                pd.DataFrame(
                    [[10, 10, 3], [20, 20, 6], [30, 30, 9]], columns=list("ABC")
                ),
            ],
        ],
    )
    def test_loc_set_series_to_multiple_columns(
        self, df, row_index, col_index, expected_df
    ):
        # GH 59933
        df.loc[row_index, col_index] = pd.Series([10, 20, 30])
        tm.assert_frame_equal(df, expected_df)

    def test_loc_setitem_matching_index(self):
        # GH 25548
        s = pd.Series(0.0, index=list("abcd"))
        s1 = pd.Series(1.0, index=list("ab"))
        s2 = pd.Series(2.0, index=list("xy"))

        # Test matching indices
        s.loc[["a", "b"]] = s1

        result = s[["a", "b"]]
        expected = s1
        tm.assert_series_equal(result, expected)

        # Test unmatched indices
        s.loc[["a", "b"]] = s2

        result = s[["a", "b"]]
        expected = pd.Series([np.nan, np.nan], index=["a", "b"])
        tm.assert_series_equal(result, expected)


def test_loc_setitem_extension_array_into_object_series():
    # GH#42437 - assigning an ExtensionArray with array-like elements
    # to an object-dtype Series via .loc should not raise
    pa = pytest.importorskip("pyarrow")

    arr = pd.array([[1, 2], [3, 4], [5, 6]], dtype=pd.ArrowDtype(pa.list_(pa.int64())))
    ser = pd.Series([None, None, None], dtype=object)
    ser.loc[:] = arr
    expected = pd.Series(list(arr), dtype=object)
    tm.assert_series_equal(ser, expected)


class TestLocSetitemDataFrameAlignment:
    def test_loc_setitem_scalar_column_dataframe_alignment(self):
        # GH#58482
        df = pd.DataFrame(
            [[1.0, 2.0], [3.0, 4.0]], index=["x", "y"], columns=["A", "B"]
        )
        item = pd.DataFrame([100], columns=["A"], index=["v"])

        # Setting a single block dataframe's column with a dataframe should align
        df.loc[:, "A"] = item

        expected = pd.DataFrame(
            [[np.nan, 2.0], [np.nan, 4.0]], index=["x", "y"], columns=["A", "B"]
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_scalar_column_dataframe_alignment_partial_match(self):
        # GH#58482
        df = pd.DataFrame(
            [[1.0, 2.0], [3.0, 4.0]], index=["x", "y"], columns=["A", "B"]
        )
        item = pd.DataFrame([100, 101], columns=["A"], index=["v", "x"])

        df.loc[:, "A"] = item

        expected = pd.DataFrame(
            [[101.0, 2.0], [np.nan, 4.0]], index=["x", "y"], columns=["A", "B"]
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_scalar_column_dataframe_non_unique_columns(self):
        # GH#58482
        df = pd.DataFrame(
            [[1.0, 2.0], [3.0, 4.0]], index=["x", "y"], columns=["A", "B"]
        )
        item = pd.DataFrame(
            [[10.0, 20.0], [30.0, 40.0]], index=["x", "y"], columns=["A", "A"]
        )
        msg = "Setting with non-unique columns is not allowed."
        with pytest.raises(ValueError, match=msg):
            df.loc[:, "A"] = item

    @pytest.mark.parametrize(
        "target",
        [
            pd.DataFrame(
                [[1.0, 2.0], [3.0, 4.0]], index=["x", "y"], columns=["A", "B"]
            ),
            pd.DataFrame({"A": [1.0, 3.0], "B": ["p", "q"]}, index=["x", "y"]),
        ],
        ids=["single-block", "multi-block"],
    )
    def test_loc_setitem_scalar_column_dataframe_unrelated_duplicate_columns(
        self, target
    ):
        # GH#58482 / PR#65852 review: non-unique columns in value should be rejected
        # uniformly on both single-block and multi-block DataFrames
        item = pd.DataFrame(
            [[10.0, 20.0, 30.0], [40.0, 50.0, 60.0]],
            index=["x", "y"],
            columns=["A", "B", "B"],
        )
        msg = "Setting with non-unique columns is not allowed."
        with pytest.raises(ValueError, match=msg):
            target.loc[:, "A"] = item

    def test_loc_setitem_scalar_column_dataframe_row_slice(self):
        # GH#58482
        df = pd.DataFrame(
            [[1.0, 2.0], [3.0, 4.0]], index=["x", "y"], columns=["A", "B"]
        )
        other = pd.DataFrame([[100.0]], columns=["A"], index=["x"])
        df.loc[["x"], "A"] = other
        expected = pd.DataFrame(
            [[100.0, 2.0], [3.0, 4.0]], index=["x", "y"], columns=["A", "B"]
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("key", ["var", ["var"]])
    @pytest.mark.parametrize("dtype", ["float64", object])
    @pytest.mark.parametrize("multi_block", [True, False])
    def test_loc_setitem_column_dataframe_aligns_column_labels(
        self, key, dtype, multi_block
    ):
        # GH#47582 a scalar column key aligns the value's columns like a list key
        df = pd.DataFrame({"var": pd.Series([1.0, 2.0], dtype=dtype)}, index=[1, 2])
        if multi_block:
            df["other"] = ["x", "y"]
        expected = df.copy()
        expected["var"] = pd.Series([np.nan, np.nan], index=[1, 2], dtype=dtype)

        df.loc[:, key] = pd.DataFrame({"a": [10.0, 11.0]}, index=[2, 3])
        tm.assert_frame_equal(df, expected)


def test_loc_setitem_expansion_incompatible_dtype_warns():
    # GH#62369 silent dtype change during setitem-with-expansion
    df = pd.DataFrame({"a": [1, 2], "b": [3.0, 4.0]})
    with tm.assert_produces_warning(Pandas4Warning, match="incompatible dtype"):
        df.loc[2] = ["x", "y"]
    assert df["a"].dtype == object
    assert df["b"].dtype == object


def test_loc_setitem_expansion_empty_frame_warns(using_infer_string):
    # GH#62369 an explicitly-typed empty column is a meaningful dtype, so a
    #  zero-row frame warns on an incompatible expansion just like a Series
    df = pd.DataFrame({"a": pd.Series([], dtype=np.float64)})
    with tm.assert_produces_warning(Pandas4Warning, match="incompatible dtype"):
        df.loc[0] = "x"
    expected_dtype = "str" if using_infer_string else object
    assert df["a"].dtype == expected_dtype


def test_loc_setitem_expansion_ea_column_warns():
    # GH#62369 EA-dtyped columns participate in the expansion deprecation
    df = pd.DataFrame({"a": pd.Series([1, 2], dtype="Int64"), "b": [1.5, 2.5]})
    with tm.assert_produces_warning(Pandas4Warning, match="incompatible dtype"):
        df.loc[2] = ["x", "y"]
    assert df["a"].dtype == object
    assert df["b"].dtype == object


def test_loc_setitem_expansion_placeholder_column_no_warning():
    # GH#62369 a column materialized during indexer preprocessing carries a
    #  np.void NA-proxy placeholder dtype, which is not meaningful to retain,
    #  so creating it via expansion does not warn
    df = pd.DataFrame()
    with tm.assert_produces_warning(None):
        df.loc[0, "a"] = 5
    assert df["a"].dtype == np.float64


def test_loc_getitem_list_integer_columns_preserves_order():
    # GH#15824 selecting integer-labeled columns with a list must keep the
    # requested order even when an extra (non-integer) column is present, so
    # that the integer labels are not treated positionally
    df = pd.DataFrame([[3, 4], [2, 3]], index=["a", "c"], columns=[1, 0])
    df["odds"] = df[1] / df[0]
    result = df.loc[["a", "c"], [1, 0]]
    expected = pd.DataFrame(
        [[3, 4], [2, 3]], index=["a", "c"], columns=pd.Index([1, 0], dtype=object)
    )
    tm.assert_frame_equal(result, expected)

    # the maintainer's canonical MRE uses an integer row index too (integer
    # labels on both axes -- the case most prone to positional confusion)
    df_int = pd.DataFrame(
        np.arange(9).reshape(3, 3), columns=pd.Index([1, 0, "str"], dtype=object)
    )
    tm.assert_index_equal(
        df_int.loc[[0, 1], [1, 0]].columns, pd.Index([1, 0], dtype=object)
    )


@pytest.mark.parametrize("indexer", ["loc", "at"])
@pytest.mark.parametrize("cast_bar", [False, True])
def test_setitem_list_into_cell_independent_of_other_column_dtype(indexer, cast_bar):
    # GH#25806 assigning a list into a single cell stores the list itself, and
    # the result must not depend on an unrelated column's dtype
    df = pd.DataFrame([{"foo": None, "bar": None}], index=["a"])
    if cast_bar:
        df["bar"] = df["bar"].astype(float)
    getattr(df, indexer)["a", "foo"] = ["123"]
    assert df.loc["a", "foo"] == ["123"]


def test_at_setitem_list_into_cell_categorical_index():
    # GH#25806 scenario 4: with .at the bug only surfaced once the index was
    # categorical (with an object index .at already worked)
    df = pd.DataFrame([{"foo": None, "bar": None}], index=["a"])
    df["bar"] = df["bar"].astype(float)
    df.index = df.index.astype("category")
    df.at["a", "foo"] = ["123"]
    assert df.loc["a", "foo"] == ["123"]


def test_loc_setitem_multi_element_list_into_cell():
    # GH#25806 a multi-element list into a single cell used to raise
    # ValueError ("Must have equal len keys and value"); it must store the list
    df = pd.DataFrame([{"foo": None, "bar": None}], index=["a"])
    df.loc["a", "foo"] = ["123", "456"]
    assert df.loc["a", "foo"] == ["123", "456"]


@td.skip_if_no("pyarrow")
def test_loc_setitem_row_expansion_int_ea_float_value():
    # GH#65094 row expansion casts each column back to its original dtype; an
    #  integral float above 2**53 used to raise ArrowInvalid for ArrowDtype and
    #  saturate to the dtype's max for masked dtypes
    df = pd.DataFrame(
        {
            "arrow": pd.array([1, 2], dtype="int64[pyarrow]"),
            "masked": pd.array([1, 2], dtype="Int64"),
            "numpy": [1, 2],
        }
    )

    with tm.assert_produces_warning(Pandas4Warning, match="incompatible dtype"):
        df.loc[2] = [1.7e18, 2.0**63, 3.0]

    expected = pd.DataFrame(
        {
            "arrow": pd.array([1, 2, 1700000000000000000], dtype="int64[pyarrow]"),
            "masked": pd.array([1.0, 2.0, 2.0**63], dtype="Float64"),
            "numpy": [1, 2, 3],
        }
    )
    tm.assert_frame_equal(df, expected)


@pytest.mark.parametrize(
    "row_key", [[0, 1, 2], slice(0, 2), np.array([True, True, True, False])]
)
@pytest.mark.parametrize("col_key", [["b"], slice("b", "b")])
def test_loc_setitem_single_column_key_1d_value(row_key, col_key):
    # GH#68021 a column key selecting exactly one column makes the selection
    #  (N, 1), which a length-N 1-D value could not be broadcast into on a
    #  single-block frame.  .loc reaches the same code path as .iloc only after
    #  label->position conversion and _maybe_mask_setitem_value.
    df = pd.DataFrame(np.zeros((4, 3)), columns=list("abc"))

    df.loc[row_key, col_key] = [1.0, 2.0, 3.0]

    expected = pd.DataFrame(np.zeros((4, 3)), columns=list("abc"))
    expected["b"] = [1.0, 2.0, 3.0, 0.0]
    tm.assert_frame_equal(df, expected)


def test_loc_setitem_single_column_key_1d_value_non_unique_index():
    # GH#68021 a duplicated label expands the row selection, so two labels can
    #  select three rows and consume a length-3 value
    df = pd.DataFrame(np.zeros((4, 3)), columns=list("abc"), index=["w", "x", "x", "z"])

    df.loc[["w", "x"], ["b"]] = [1.0, 2.0, 3.0]

    expected = pd.DataFrame(
        np.zeros((4, 3)), columns=list("abc"), index=["w", "x", "x", "z"]
    )
    expected["b"] = [1.0, 2.0, 3.0, 0.0]
    tm.assert_frame_equal(df, expected)


@pytest.mark.parametrize(
    "dtype",
    [
        "Int64",
        # string dtypes
        ("python", np.nan),
        pytest.param(("pyarrow", np.nan), marks=td.skip_if_no("pyarrow")),
    ],
)
@pytest.mark.parametrize(
    "box",
    [list, np.array, lambda x: pd.Series(x, index=["a"]), pd.Index, pd.array],
    ids=["list", "ndarray", "Series", "Index", "pd.array"],
)
def test_loc_setitem_single_column_frame_ea_dtype(dtype, box):
    # https://github.com/pandas-dev/pandas/issues/66527
    # column boolean mask that sets into the single column of a 1-column df
    if isinstance(dtype, tuple):
        dtype = pd.StringDtype(*dtype)
    df = pd.DataFrame({"a": pd.array([1, 2, 3], dtype=dtype)})

    # setting with a 2d dataframe
    df.loc[:, box([True])] = df * 2

    expected = pd.DataFrame({"a": pd.array([1, 2, 3], dtype=dtype) * 2})
    tm.assert_frame_equal(df, expected)

    df.loc[[0, 1], box([True])] = df.loc[[0, 1], :] * 2

    arr = pd.array([1, 2, 3], dtype=dtype) * 2
    arr[[0, 1]] = arr[[0, 1]] * 2
    expected = pd.DataFrame({"a": arr})
    tm.assert_frame_equal(df, expected)

    # setting with a scalar
    df = pd.DataFrame({"a": pd.array([1, 2, 3], dtype=dtype)})
    scalar = df.iloc[1, 0]

    df.loc[:, box([True])] = scalar

    expected = pd.DataFrame({"a": pd.array([scalar] * 3, dtype=dtype)})
    tm.assert_frame_equal(df, expected)

    df.loc[[0, 1], box([True])] = scalar * 2

    expected = pd.DataFrame(
        {"a": pd.array([scalar * 2, scalar * 2, scalar], dtype=dtype)}
    )
    tm.assert_frame_equal(df, expected)


@pytest.mark.parametrize(
    "dtype",
    ["float64", "Float64"],
)
@pytest.mark.parametrize(
    "box",
    [list, np.array, lambda x: pd.Series(x, index=["a"]), pd.Index, pd.array],
    ids=["list", "ndarray", "Series", "Index", "pd.array"],
)
def test_loc_setitem_empty_boolean_column_mask(dtype, box):
    # https://github.com/pandas-dev/pandas/issues/66255
    df = pd.DataFrame({"a": [1, 2, 3, np.nan]}, dtype=dtype)
    df_orig = df.copy()

    # setting scalar
    df.loc[:, box([False])] = 100

    tm.assert_frame_equal(df, df_orig)


@pytest.mark.parametrize("dtype", ["float64", "Float64"])
@pytest.mark.parametrize(
    "box",
    # Series boolean key needs to be aligned with the indexed axis
    [list, np.array, lambda x: pd.Series(x, index=["a"]), pd.Index, pd.array],
    ids=["list", "ndarray", "Series", "Index", "pd.array"],
)
def test_loc_setitem_empty_boolean_column_mask_frame_value(dtype, box):
    # https://github.com/pandas-dev/pandas/issues/66255
    df = pd.DataFrame({"a": [1, 2, 3, np.nan]}, dtype=dtype)
    df_orig = df.copy()

    # setting frame
    df.loc[:, box([False])] = df * 2

    tm.assert_frame_equal(df, df_orig)


@pytest.mark.parametrize(
    "dtype",
    [
        "Int64",
        "Float64",
        ("python", np.nan),
        pytest.param(("pyarrow", np.nan), marks=td.skip_if_no("pyarrow")),
    ],
)
@pytest.mark.parametrize(
    "col_key",
    [[False], np.array([False]), pd.Index([False]), pd.array([False]), []],
    ids=["list", "ndarray", "Index", "pd.array", "empty-list"],
)
@pytest.mark.parametrize(
    "row_key",
    [[0, 1], np.array([True, True, False]), slice(None)],
    ids=["list", "mask", "null-slice"],
)
def test_setitem_empty_column_indexer_single_column_ea(
    indexer_li, dtype, col_key, row_key
):
    # GH#70232 column key selecting no columns in a 1-column EA frame
    if isinstance(dtype, tuple):
        dtype = pd.StringDtype(*dtype)
    df = pd.DataFrame({"a": pd.array([1, 2, 3], dtype=dtype)})
    df_orig = df.copy()

    indexer_li(df)[row_key, col_key] = df.iloc[2, 0]
    tm.assert_frame_equal(df, df_orig)


@pytest.mark.parametrize(
    "dtype", ["Int64", "Float64", pd.StringDtype("python", np.nan)]
)
@pytest.mark.parametrize("col_key", [[False], []], ids=["mask", "empty-list"])
@pytest.mark.parametrize(
    "row_key",
    [[0, 1], np.array([True, True, False]), slice(None)],
    ids=["list", "mask", "null-slice"],
)
def test_loc_setitem_empty_column_indexer_single_column_ea_frame_value(
    dtype, col_key, row_key
):
    # GH#70232 frame value aligned to the empty column selection
    df = pd.DataFrame({"a": pd.array([1, 2, 3], dtype=dtype)})
    df_orig = df.copy()
    value = pd.DataFrame({"a": pd.array([3, 2, 1], dtype=dtype)})

    df.loc[row_key, col_key] = value
    tm.assert_frame_equal(df, df_orig)


@pytest.mark.parametrize("single_block", [True, False])
@pytest.mark.parametrize(
    "key, value",
    [
        ("A", pd.Categorical(["x", "y"])),
        ("A", pd.to_datetime(["2012-01-01", "2012-01-02"])),
        ("A", np.array([1, 2])),
        (["A", "B"], np.ones((2, 2), dtype="int64")),
        (["A", "B"], lambda df: df[["A", "B"]].astype("int64")),
    ],
)
def test_loc_setitem_full_object_column_typed_value_warns(single_block, key, value):
    # GH#52593
    df = pd.DataFrame({"A": ["1", "2"], "B": ["3", "4"]}, dtype=object)
    if not single_block:
        df["C"] = [5, 6]
    if callable(value):
        value = value(df)
    msg = "Setting non-object values into entire object-dtype column"
    with tm.assert_produces_warning(UserWarning, match=msg):
        df.loc[:, key] = value
    assert df["A"].dtype == object


@pytest.mark.parametrize("single_block", [True, False])
@pytest.mark.parametrize(
    "rows, key, value",
    [
        (slice(None), "A", ["x", "y"]),
        (slice(None), "A", np.array(["x", 1], dtype=object)),
        (slice(None), "A", 5),
        (slice(None), ["A", "B"], lambda df: df[["B", "A"]]),
        (0, ["A", "B"], np.array([7, 8])),
        (slice(None), ["A", "C"], lambda df: df[["A", "C"]]),
    ],
)
def test_loc_setitem_full_object_column_no_warning(single_block, rows, key, value):
    # GH#52593 only typed values set into whole object-dtype columns warn
    df = pd.DataFrame({"A": ["1", "2"], "B": ["3", "4"]}, dtype=object)
    df["C"] = pd.Series([5, 6], dtype=object if single_block else "int64")
    if callable(value):
        value = value(df)
    with tm.assert_produces_warning(None):
        df.loc[rows, key] = value


@pytest.mark.parametrize("single_block", [True, False])
def test_setitem_rows_only_object_columns_no_warning(single_block, indexer_sli):
    # GH#52593 a row-only key is a deliberate in-place set, so it does not warn
    df = pd.DataFrame({"A": ["1", "2"], "B": ["3", "4"]}, dtype=object)
    if not single_block:
        df["B"] = df["B"].astype("int64")
    with tm.assert_produces_warning(None):
        indexer_sli(df)[:] = np.array([[1, 2], [3, 4]])
    assert df["A"].dtype == object


@pytest.mark.parametrize("single_block", [True, False])
def test_iloc_setitem_object_column_slice_to_len_warns(single_block):
    # GH#52593 slice(None, nrows) spans all rows like slice(None)
    df = pd.DataFrame({"A": ["1", "2"], "B": ["3", "4"]}, dtype=object)
    if not single_block:
        df["B"] = df["B"].astype("int64")
    msg = "Setting non-object values into entire object-dtype column"
    with tm.assert_produces_warning(UserWarning, match=msg):
        df.iloc[:2, 0] = np.array([1, 2])
