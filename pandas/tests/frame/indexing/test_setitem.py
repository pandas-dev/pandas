from datetime import (
    UTC,
    datetime,
)
import re

import numpy as np
import pytest

from pandas.errors import Pandas4Warning

from pandas.core.dtypes.common import is_object_dtype
from pandas.core.dtypes.dtypes import (
    CategoricalDtype,
    DatetimeTZDtype,
    IntervalDtype,
    PeriodDtype,
)

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays import SparseArray

from pandas.tseries.offsets import BDay


class TestDataFrameSetItem:
    def test_setitem_str_subclass(self):
        # GH#37366
        class mystring(str):
            __slots__ = ()

        data = ["2020-10-22 01:21:00+00:00"]
        index = pd.DatetimeIndex(data)
        df = pd.DataFrame({"a": [1]}, index=index)
        df["b"] = 2
        df[mystring("c")] = 3
        expected = pd.DataFrame({"a": [1], "b": [2], mystring("c"): [3]}, index=index)
        tm.assert_equal(df, expected)

    @pytest.mark.parametrize(
        "dtype", ["int32", "int64", "uint32", "uint64", "float32", "float64"]
    )
    def test_setitem_dtype(self, dtype, float_frame):
        # Use integers since casting negative floats to uints is undefined
        arr = np.random.default_rng(2).integers(1, 10, len(float_frame))

        float_frame[dtype] = np.array(arr, dtype=dtype)
        assert float_frame[dtype].dtype.name == dtype

    def test_setitem_list_not_dataframe(self, float_frame):
        data = np.random.default_rng(2).standard_normal((len(float_frame), 2))
        float_frame[["A", "B"]] = data
        tm.assert_almost_equal(float_frame[["A", "B"]].values, data)

    def test_setitem_error_msmgs(self):
        # GH 7432
        df = pd.DataFrame(
            {"bar": [1, 2, 3], "baz": ["d", "e", "f"]},
            index=pd.Index(["a", "b", "c"], name="foo"),
        )
        ser = pd.Series(
            ["g", "h", "i", "j"],
            index=pd.Index(["a", "b", "c", "a"], name="foo"),
            name="fiz",
        )
        msg = "cannot reindex on an axis with duplicate labels"
        with pytest.raises(ValueError, match=msg):
            df["newcol"] = ser

        # GH 4107, more descriptive error message
        df = pd.DataFrame(
            np.random.default_rng(2).integers(0, 2, (4, 4)),
            columns=["a", "b", "c", "d"],
        )

        msg = "Cannot set a DataFrame with multiple columns to the single column gr"
        with pytest.raises(ValueError, match=msg):
            df["gr"] = df.groupby(["b", "c"]).count()

        # GH 55956, specific message for zero columns
        msg = "Cannot set a DataFrame without columns to the column gr"
        with pytest.raises(ValueError, match=msg):
            df["gr"] = pd.DataFrame()

    def test_setitem_benchmark(self):
        # from the vb_suite/frame_methods/frame_insert_columns
        N = 10
        K = 5
        df = pd.DataFrame(index=range(N))
        new_col = np.random.default_rng(2).standard_normal(N)
        for i in range(K):
            df[i] = new_col
        expected = pd.DataFrame(np.repeat(new_col, K).reshape(N, K), index=range(N))
        tm.assert_frame_equal(df, expected)

    def test_setitem_different_dtype(self):
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((5, 3)),
            index=np.arange(5),
            columns=["c", "b", "a"],
        )
        df.insert(0, "foo", df["a"])
        df.insert(2, "bar", df["c"])

        # diff dtype

        # new item
        df["x"] = df["a"].astype("float32")
        result = df.dtypes
        expected = pd.Series(
            [np.dtype("float64")] * 5 + [np.dtype("float32")],
            index=["foo", "c", "bar", "b", "a", "x"],
        )
        tm.assert_series_equal(result, expected)

        # replacing current (in different block)
        df["a"] = df["a"].astype("float32")
        result = df.dtypes
        expected = pd.Series(
            [np.dtype("float64")] * 4 + [np.dtype("float32")] * 2,
            index=["foo", "c", "bar", "b", "a", "x"],
        )
        tm.assert_series_equal(result, expected)

        df["y"] = df["a"].astype("int32")
        result = df.dtypes
        expected = pd.Series(
            [np.dtype("float64")] * 4 + [np.dtype("float32")] * 2 + [np.dtype("int32")],
            index=["foo", "c", "bar", "b", "a", "x", "y"],
        )
        tm.assert_series_equal(result, expected)

    def test_setitem_overwrite_index(self):
        # GH 13522 - assign the index as a column and then overwrite the values
        # -> should not affect the index
        df = pd.DataFrame(index=["A", "B", "C"])
        df["X"] = df.index
        df["X"] = ["x", "y", "z"]
        exp = pd.DataFrame(
            data={"X": ["x", "y", "z"]}, index=["A", "B", "C"], columns=["X"]
        )
        tm.assert_frame_equal(df, exp)

    def test_setitem_empty_columns(self):
        # Starting from an empty DataFrame and setting a column should result
        # in a default string dtype for the columns' Index
        # https://github.com/pandas-dev/pandas/issues/60338

        df = pd.DataFrame()
        df["foo"] = [1, 2, 3]
        expected = pd.DataFrame({"foo": [1, 2, 3]})
        tm.assert_frame_equal(df, expected)

        df = pd.DataFrame(columns=pd.Index([]))
        df["foo"] = [1, 2, 3]
        expected = pd.DataFrame({"foo": [1, 2, 3]})
        tm.assert_frame_equal(df, expected)

    def test_setitem_dt64_index_empty_columns(self):
        rng = pd.date_range(
            "1/1/2000 00:00:00", "1/1/2000 1:59:50", freq="10s", unit="ns"
        )
        df = pd.DataFrame(index=np.arange(len(rng)))

        df["A"] = rng
        assert df["A"].dtype == np.dtype("M8[ns]")

    def test_setitem_timestamp_empty_columns(self):
        # GH#19843
        df = pd.DataFrame(index=range(3))
        df["now"] = pd.Timestamp("20130101", tz="UTC")

        expected = pd.DataFrame(
            [[pd.Timestamp("20130101", tz="UTC")]] * 3, index=range(3), columns=["now"]
        )
        tm.assert_frame_equal(df, expected)

    def test_setitem_wrong_length_categorical_dtype_raises(self):
        # GH#29523
        cat = pd.Categorical.from_codes([0, 1, 1, 0, 1, 2], ["a", "b", "c"])
        df = pd.DataFrame(range(10), columns=["bar"])

        msg = (
            rf"Length of values \({len(cat)}\) "
            rf"does not match length of index \({len(df)}\)"
        )
        with pytest.raises(ValueError, match=msg):
            df["foo"] = cat

    def test_setitem_with_sparse_value(self):
        # GH#8131
        df = pd.DataFrame({"c_1": ["a", "b", "c"], "n_1": [1.0, 2.0, 3.0]})
        sp_array = SparseArray([0, 0, 1])
        df["new_column"] = sp_array

        expected = pd.Series(sp_array, name="new_column")
        tm.assert_series_equal(df["new_column"], expected)

    def test_setitem_with_unaligned_sparse_value(self):
        df = pd.DataFrame({"c_1": ["a", "b", "c"], "n_1": [1.0, 2.0, 3.0]})
        sp_series = pd.Series(SparseArray([0, 0, 1]), index=[2, 1, 0])

        df["new_column"] = sp_series
        expected = pd.Series(SparseArray([1, 0, 0]), name="new_column")
        tm.assert_series_equal(df["new_column"], expected)

    def test_setitem_period_preserves_dtype(self):
        # GH: 26861
        data = [pd.Period("2003-12", "D")]
        result = pd.DataFrame([])
        result["a"] = data

        expected = pd.DataFrame({"a": data}, columns=["a"])

        tm.assert_frame_equal(result, expected)

    def test_setitem_dict_preserves_dtypes(self):
        # https://github.com/pandas-dev/pandas/issues/34573
        expected = pd.DataFrame(
            {
                "a": pd.Series([0, 1, 2], dtype="int64"),
                "b": pd.Series([1, 2, 3], dtype=float),
                "c": pd.Series([1, 2, 3], dtype=float),
                "d": pd.Series([1, 2, 3], dtype="uint32"),
            }
        )
        df = pd.DataFrame(
            {
                "a": pd.Series([], dtype="int64"),
                "b": pd.Series([], dtype=float),
                "c": pd.Series([], dtype=float),
                "d": pd.Series([], dtype="uint32"),
            }
        )
        for idx, b in enumerate([1, 2, 3]):
            df.loc[df.shape[0]] = {
                "a": int(idx),
                "b": float(b),
                "c": float(b),
                "d": np.uint32(b),
            }
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "obj,dtype",
        [
            (pd.Period("2020-01"), PeriodDtype("M")),
            (pd.Interval(left=0, right=5), IntervalDtype("int64", "right")),
            (
                pd.Timestamp("2011-01-01", tz="America/New_York").as_unit("s"),
                DatetimeTZDtype(unit="s", tz="America/New_York"),
            ),
        ],
    )
    def test_setitem_extension_types(self, obj, dtype):
        # GH: 34832
        expected = pd.DataFrame(
            {"idx": [1, 2, 3], "obj": pd.Series([obj] * 3, dtype=dtype)}
        )

        df = pd.DataFrame({"idx": [1, 2, 3]})
        df["obj"] = obj

        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "ea_name",
        [
            "category",
            "interval",
            "boolean",
            "Int8",
            "Int16",
            "Int32",
            "Int64",
            "UInt8",
            "UInt16",
            "UInt32",
            "UInt64",
            "Float32",
            "Float64",
            "datetime64[ns, UTC]",
            "period[D]",
        ],
    )
    def test_setitem_with_ea_name(self, ea_name):
        # GH 38386
        result = pd.DataFrame([0])
        result[ea_name] = [1]
        expected = pd.DataFrame({0: [0], ea_name: [1]})
        tm.assert_frame_equal(result, expected)

    def test_setitem_structured_ndarray_deprecated(self):
        # GH#49388
        arr = np.array([(1.0, 2), (3.0, 4)], dtype=[("x", "f8"), ("y", "i8")])
        df = pd.DataFrame({"a": [1, 2]})
        msg = r"compound \(structured\) dtype is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            df["b"] = arr

    def test_setitem_dt64_ndarray_with_NaT_and_diff_time_units(self):
        # GH#7492
        data_ns = np.array([1, "nat"], dtype="datetime64[ns]")
        result = pd.Series(data_ns).to_frame()
        result["new"] = data_ns
        expected = pd.DataFrame(
            {0: [1, None], "new": [1, None]}, dtype="datetime64[ns]"
        )
        tm.assert_frame_equal(result, expected)

        # OutOfBoundsDatetime error shouldn't occur; as of 2.0 we preserve "M8[s]"
        data_s = np.array([1, "nat"], dtype="datetime64[s]")
        result["new"] = data_s
        tm.assert_series_equal(result[0], expected[0])
        tm.assert_numpy_array_equal(result["new"].to_numpy(), data_s)

    @pytest.mark.parametrize("unit", ["h", "m", "s", "ms", "D", "M", "Y"])
    def test_frame_setitem_datetime64_col_other_units(self, unit):
        # Check that non-nano dt64 values get cast to dt64 on setitem
        #  into a not-yet-existing column
        n = 100

        dtype = np.dtype(f"M8[{unit}]")
        vals = np.arange(n, dtype=np.int64).view(dtype)
        if unit in ["s", "ms"]:
            # supported unit
            ex_vals = vals
        else:
            # we get the nearest supported units, i.e. "s"
            ex_vals = vals.astype("datetime64[s]")

        df = pd.DataFrame({"ints": np.arange(n)}, index=np.arange(n))
        df[unit] = vals

        assert df[unit].dtype == ex_vals.dtype
        assert (df[unit].values == ex_vals).all()

    @pytest.mark.parametrize("unit", ["h", "m", "s", "ms", "D", "M", "Y"])
    def test_frame_setitem_existing_datetime64_col_other_units(self, unit):
        # Check that non-nano dt64 values get cast to dt64 on setitem
        #  into an already-existing dt64 column
        n = 100

        dtype = np.dtype(f"M8[{unit}]")
        vals = np.arange(n, dtype=np.int64).view(dtype)
        ex_vals = vals.astype("datetime64[ns]")

        df = pd.DataFrame({"ints": np.arange(n)}, index=np.arange(n))
        df["dates"] = np.arange(n, dtype=np.int64).view("M8[ns]")

        # We overwrite existing dt64 column with new, non-nano dt64 vals
        df["dates"] = vals
        assert (df["dates"].values == ex_vals).all()

    def test_setitem_dt64tz(self, timezone_frame):
        df = timezone_frame
        idx = df["B"].rename("foo")

        # setitem
        df["C"] = idx
        tm.assert_series_equal(df["C"], pd.Series(idx, name="C"))

        df["D"] = "foo"
        df["D"] = idx
        tm.assert_series_equal(df["D"], pd.Series(idx, name="D"))
        del df["D"]

        # assert that A & C are not sharing the same base (e.g. they
        # are copies)
        # Note: This does not hold with Copy on Write (because of lazy copying)
        v1 = df._mgr.blocks[1].values
        v2 = df._mgr.blocks[2].values
        tm.assert_extension_array_equal(v1, v2)
        v1base = v1._ndarray.base
        v2base = v2._ndarray.base
        assert id(v1base) == id(v2base)

        # with nan
        df2 = df.copy()
        df2.iloc[1, 1] = pd.NaT
        df2.iloc[1, 2] = pd.NaT
        result = df2["B"]
        tm.assert_series_equal(
            pd.notna(result), pd.Series([True, False, True], name="B")
        )
        tm.assert_series_equal(df2.dtypes, df.dtypes)

    def test_setitem_periodindex(self):
        rng = pd.period_range("1/1/2000", periods=5, name="index")
        df = pd.DataFrame(np.random.default_rng(2).standard_normal((5, 3)), index=rng)

        df["Index"] = rng
        rs = pd.Index(df["Index"])
        tm.assert_index_equal(rs, rng, check_names=False)
        assert rs.name == "Index"
        assert rng.name == "index"

        rs = df.reset_index().set_index("index")
        assert isinstance(rs.index, pd.PeriodIndex)
        tm.assert_index_equal(rs.index, rng)

    def test_setitem_complete_column_with_array(self):
        # GH#37954
        df = pd.DataFrame({"a": ["one", "two", "three"], "b": [1, 2, 3]})
        arr = np.array([[1, 1], [3, 1], [5, 1]])
        df[["c", "d"]] = arr
        expected = pd.DataFrame(
            {
                "a": ["one", "two", "three"],
                "b": [1, 2, 3],
                "c": [1, 3, 5],
                "d": [1, 1, 1],
            }
        )
        expected["c"] = expected["c"].astype(arr.dtype)
        expected["d"] = expected["d"].astype(arr.dtype)
        assert expected["c"].dtype == arr.dtype
        assert expected["d"].dtype == arr.dtype
        tm.assert_frame_equal(df, expected)

    def test_setitem_period_d_dtype(self):
        # GH 39763
        rng = pd.period_range("2016-01-01", periods=9, freq="D", name="A")
        result = pd.DataFrame(rng)
        expected = pd.DataFrame(
            {"A": ["NaT", "NaT", "NaT", "NaT", "NaT", "NaT", "NaT", "NaT", "NaT"]},
            dtype="period[D]",
        )
        result.iloc[:] = rng._na_value
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("dtype", ["f8", "i8", "u8"])
    def test_setitem_bool_with_numeric_index(self, dtype):
        # GH#36319
        cols = pd.Index([1, 2, 3], dtype=dtype)
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((3, 3)), columns=cols
        )

        df[False] = ["a", "b", "c"]

        expected_cols = pd.Index([1, 2, 3, False], dtype=object)
        if dtype == "f8":
            expected_cols = pd.Index([1.0, 2.0, 3.0, False], dtype=object)

        tm.assert_index_equal(df.columns, expected_cols)

    @pytest.mark.parametrize("indexer", ["B", ["B"]])
    def test_setitem_frame_length_0_str_key(self, indexer):
        # GH#38831
        df = pd.DataFrame(columns=["A", "B"])
        other = pd.DataFrame({"B": [1, 2]})
        df[indexer] = other
        expected = pd.DataFrame({"A": [np.nan] * 2, "B": [1, 2]})
        expected["A"] = expected["A"].astype("object")
        tm.assert_frame_equal(df, expected)

    def test_setitem_frame_duplicate_columns(self):
        # GH#15695
        cols = ["A", "B", "C"] * 2
        df = pd.DataFrame(index=range(3), columns=cols)
        df.loc[0, "A"] = (0, 3)
        df.loc[:, "B"] = (1, 4)
        df["C"] = (2, 5)
        expected = pd.DataFrame(
            [
                [0, 1, 2, 3, 4, 5],
                [np.nan, 1, 2, np.nan, 4, 5],
                [np.nan, 1, 2, np.nan, 4, 5],
            ],
            dtype="object",
        )

        # set these with unique columns to be extra-unambiguous
        expected[2] = expected[2].astype(np.int64)
        expected[5] = expected[5].astype(np.int64)
        expected.columns = cols

        tm.assert_frame_equal(df, expected)

    def test_setitem_frame_duplicate_columns_size_mismatch(self):
        # GH#39510
        cols = ["A", "B", "C"] * 2
        df = pd.DataFrame(index=range(3), columns=cols)
        with pytest.raises(ValueError, match="Columns must be same length as key"):
            df[["A"]] = (0, 3, 5)

        df2 = df.iloc[:, :3]  # unique columns
        with pytest.raises(ValueError, match="Columns must be same length as key"):
            df2[["A"]] = (0, 3, 5)

    @pytest.mark.parametrize("cols", [["a", "b", "c"], ["a", "a", "a"]])
    def test_setitem_df_wrong_column_number(self, cols):
        # GH#38604
        df = pd.DataFrame([[1, 2, 3]], columns=cols)
        rhs = pd.DataFrame([[10, 11]], columns=["d", "e"])
        msg = "Columns must be same length as key"
        with pytest.raises(ValueError, match=msg):
            df["a"] = rhs

    def test_setitem_listlike_indexer_duplicate_columns(self):
        # GH#38604
        df = pd.DataFrame([[1, 2, 3]], columns=["a", "b", "b"])
        rhs = pd.DataFrame([[10, 11, 12]], columns=["a", "b", "b"])
        df[["a", "b"]] = rhs
        expected = pd.DataFrame([[10, 11, 12]], columns=["a", "b", "b"])
        tm.assert_frame_equal(df, expected)

        df[["c", "b"]] = rhs
        expected = pd.DataFrame([[10, 11, 12, 10]], columns=["a", "b", "b", "c"])
        tm.assert_frame_equal(df, expected)

    def test_setitem_listlike_indexer_duplicate_columns_not_equal_length(self):
        # GH#39403
        df = pd.DataFrame([[1, 2, 3]], columns=["a", "b", "b"])
        rhs = pd.DataFrame([[10, 11]], columns=["a", "b"])
        msg = "Columns must be same length as key"
        with pytest.raises(ValueError, match=msg):
            df[["a", "b"]] = rhs

    def test_setitem_intervals(self):
        df = pd.DataFrame({"A": range(10)})
        ser = pd.cut(df["A"], 5)
        assert isinstance(ser.cat.categories, pd.IntervalIndex)

        # B & D end up as Categoricals
        # the remainder are converted to in-line objects
        # containing an IntervalIndex.values
        df["B"] = ser
        df["C"] = np.array(ser)
        df["D"] = ser.values
        df["E"] = np.array(ser.values)
        df["F"] = ser.astype(object)

        assert isinstance(df["B"].dtype, CategoricalDtype)
        assert isinstance(df["B"].cat.categories.dtype, IntervalDtype)
        assert isinstance(df["D"].dtype, CategoricalDtype)
        assert isinstance(df["D"].cat.categories.dtype, IntervalDtype)

        # These go through the Series constructor and so get inferred back
        #  to IntervalDtype
        assert isinstance(df["C"].dtype, IntervalDtype)
        assert isinstance(df["E"].dtype, IntervalDtype)

        # But the Series constructor doesn't do inference on Series objects,
        #  so setting df["F"] doesn't get cast back to IntervalDtype
        assert is_object_dtype(df["F"])

        # they compare equal as Index
        # when converted to numpy objects
        c = lambda x: pd.Index(np.array(x))
        tm.assert_index_equal(c(df.B), c(df.B))
        tm.assert_index_equal(c(df.B), c(df.C), check_names=False)
        tm.assert_index_equal(c(df.B), c(df.D), check_names=False)
        tm.assert_index_equal(c(df.C), c(df.D), check_names=False)

        # B & D are the same Series
        tm.assert_series_equal(df["B"], df["B"])
        tm.assert_series_equal(df["B"], df["D"], check_names=False)

        # C & E are the same Series
        tm.assert_series_equal(df["C"], df["C"])
        tm.assert_series_equal(df["C"], df["E"], check_names=False)

    def test_setitem_categorical(self):
        # GH#35369
        df = pd.DataFrame({"h": pd.Series(list("mn")).astype("category")})
        df.h = df.h.cat.reorder_categories(["n", "m"])
        expected = pd.DataFrame(
            {"h": pd.Categorical(["m", "n"]).reorder_categories(["n", "m"])}
        )
        tm.assert_frame_equal(df, expected)

    def test_setitem_with_empty_listlike(self):
        # GH#17101
        index = pd.Index([], name="idx")
        result = pd.DataFrame(columns=["A"], index=index)
        result["A"] = []
        expected = pd.DataFrame(columns=["A"], index=index)
        tm.assert_index_equal(result.index, expected.index)

    @pytest.mark.parametrize(
        "cols, values, expected",
        [
            (["C", "D", "D", "a"], [1, 2, 3, 4], 4),  # with duplicates
            (["D", "C", "D", "a"], [1, 2, 3, 4], 4),  # mixed order
            (["C", "B", "B", "a"], [1, 2, 3, 4], 4),  # other duplicate cols
            (["C", "B", "a"], [1, 2, 3], 3),  # no duplicates
            (["B", "C", "a"], [3, 2, 1], 1),  # alphabetical order
            (["C", "a", "B"], [3, 2, 1], 2),  # in the middle
        ],
    )
    def test_setitem_same_column(self, cols, values, expected):
        # GH#23239
        df = pd.DataFrame([values], columns=cols)
        df["a"] = df["a"]
        result = df["a"].values[0]
        assert result == expected

    def test_setitem_multi_index(self):
        # GH#7655, test that assigning to a sub-frame of a frame
        # with multi-index columns aligns both rows and columns
        it = ["jim", "joe", "jolie"], ["first", "last"], ["left", "center", "right"]

        cols = pd.MultiIndex.from_product(it)
        index = pd.date_range("20141006", periods=20)
        vals = np.random.default_rng(2).integers(1, 1000, (len(index), len(cols)))
        df = pd.DataFrame(vals, columns=cols, index=index)

        i, j = df.index.values.copy(), it[-1][:]

        np.random.default_rng(2).shuffle(i)
        df["jim"] = df["jolie"].loc[i, ::-1]
        tm.assert_frame_equal(df["jim"], df["jolie"])

        np.random.default_rng(2).shuffle(j)
        df[("joe", "first")] = df[("jolie", "last")].loc[i, j]
        tm.assert_frame_equal(df[("joe", "first")], df[("jolie", "last")])

        np.random.default_rng(2).shuffle(j)
        df[("joe", "last")] = df[("jolie", "first")].loc[i, j]
        tm.assert_frame_equal(df[("joe", "last")], df[("jolie", "first")])

    @pytest.mark.parametrize(
        "columns,box,expected",
        [
            (
                ["A", "B", "C", "D"],
                7,
                pd.DataFrame(
                    [[7, 7, 7, 7], [7, 7, 7, 7], [7, 7, 7, 7]],
                    columns=["A", "B", "C", "D"],
                ),
            ),
            (
                ["C", "D"],
                [7, 8],
                pd.DataFrame(
                    [[1, 2, 7, 8], [3, 4, 7, 8], [5, 6, 7, 8]],
                    columns=["A", "B", "C", "D"],
                ),
            ),
            (
                ["A", "B", "C"],
                np.array([7, 8, 9], dtype=np.int64),
                pd.DataFrame(
                    [[7, 8, 9], [7, 8, 9], [7, 8, 9]], columns=["A", "B", "C"]
                ),
            ),
            (
                ["B", "C", "D"],
                [[7, 8, 9], [10, 11, 12], [13, 14, 15]],
                pd.DataFrame(
                    [[1, 7, 8, 9], [3, 10, 11, 12], [5, 13, 14, 15]],
                    columns=["A", "B", "C", "D"],
                ),
            ),
            (
                ["C", "A", "D"],
                np.array([[7, 8, 9], [10, 11, 12], [13, 14, 15]], dtype=np.int64),
                pd.DataFrame(
                    [[8, 2, 7, 9], [11, 4, 10, 12], [14, 6, 13, 15]],
                    columns=["A", "B", "C", "D"],
                ),
            ),
            (
                ["A", "C"],
                pd.DataFrame([[7, 8], [9, 10], [11, 12]], columns=["A", "C"]),
                pd.DataFrame(
                    [[7, 2, 8], [9, 4, 10], [11, 6, 12]], columns=["A", "B", "C"]
                ),
            ),
        ],
    )
    def test_setitem_list_missing_columns(self, columns, box, expected):
        # GH#29334
        df = pd.DataFrame([[1, 2], [3, 4], [5, 6]], columns=["A", "B"])
        df[columns] = box
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "key", [{"x": "a", "y": "b"}.values(), {"a": 0, "b": 0}.keys()]
    )
    def test_setitem_dict_view(self, key):
        # GH#40846
        df = pd.DataFrame({"a": [1, 2], "b": [3, 4], "c": [5, 6]})
        df[key] = pd.DataFrame({"a": [7, 8], "b": [9, 10]})
        expected = pd.DataFrame({"a": [7, 8], "b": [9, 10], "c": [5, 6]})
        tm.assert_frame_equal(df, expected)

    def test_setitem_dict_view_bool_labels(self):
        # GH#40846 the labels are columns, not a row mask
        df = pd.DataFrame({True: [1, 2], False: [3, 4]})
        df[{True: "x", False: "y"}.keys()] = 0
        expected = pd.DataFrame({True: [0, 0], False: [0, 0]})
        tm.assert_frame_equal(df, expected)

    def test_setitem_list_of_tuples(self, float_frame):
        tuples = list(zip(float_frame["A"], float_frame["B"], strict=True))
        float_frame["tuples"] = tuples

        result = float_frame["tuples"]
        expected = pd.Series(tuples, index=float_frame.index, name="tuples")
        tm.assert_series_equal(result, expected)

    def test_setitem_iloc_generator(self):
        # GH#39614
        df = pd.DataFrame({"a": [1, 2, 3], "b": [4, 5, 6]})
        indexer = (x for x in [1, 2])
        df.iloc[indexer] = 1
        expected = pd.DataFrame({"a": [1, 1, 1], "b": [4, 1, 1]})
        tm.assert_frame_equal(df, expected)

    def test_setitem_iloc_two_dimensional_generator(self):
        df = pd.DataFrame({"a": [1, 2, 3], "b": [4, 5, 6]})
        indexer = (x for x in [1, 2])
        df.iloc[indexer, 1] = 1
        expected = pd.DataFrame({"a": [1, 2, 3], "b": [4, 1, 1]})
        tm.assert_frame_equal(df, expected)

    def test_setitem_dtypes_bytes_type_to_object(self):
        # GH 20734
        index = pd.Series(name="id", dtype="S24")
        df = pd.DataFrame(index=index, columns=pd.Index([], dtype="str"))
        df["a"] = pd.Series(name="a", index=index, dtype=np.uint32)
        df["b"] = pd.Series(name="b", index=index, dtype="S64")
        df["c"] = pd.Series(name="c", index=index, dtype="S64")
        df["d"] = pd.Series(name="d", index=index, dtype=np.uint8)
        result = df.dtypes
        expected = pd.Series([np.uint32, object, object, np.uint8], index=list("abcd"))
        tm.assert_series_equal(result, expected)

    def test_boolean_mask_nullable_int64(self):
        # GH 28928
        result = pd.DataFrame({"a": [3, 4], "b": [5, 6]}).astype(
            {"a": "int64", "b": "Int64"}
        )
        mask = pd.Series(False, index=result.index)
        result.loc[mask, "a"] = result["a"]
        result.loc[mask, "b"] = result["b"]
        expected = pd.DataFrame({"a": [3, 4], "b": [5, 6]}).astype(
            {"a": "int64", "b": "Int64"}
        )
        tm.assert_frame_equal(result, expected)

    def test_setitem_ea_dtype_rhs_series(self):
        # GH#47425
        df = pd.DataFrame({"a": [1, 2]})
        df["a"] = pd.Series([1, 2], dtype="Int64")
        expected = pd.DataFrame({"a": [1, 2]}, dtype="Int64")
        tm.assert_frame_equal(df, expected)

    def test_setitem_npmatrix_2d(self):
        # GH#42376
        # for use-case df["x"] = sparse.random((10, 10)).mean(axis=1)
        expected = pd.DataFrame(
            {"np-array": np.ones(10), "np-matrix": np.ones(10)}, index=np.arange(10)
        )

        a = np.ones((10, 1))
        df = pd.DataFrame(index=np.arange(10), columns=pd.Index([], dtype="str"))
        df["np-array"] = a

        # Instantiation of `np.matrix` gives PendingDeprecationWarning
        with tm.assert_produces_warning(
            PendingDeprecationWarning,
            match="matrix subclass is not the recommended way to represent matrices",
        ):
            df["np-matrix"] = np.matrix(a)

        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("cols", [3, 1])
    def test_setitem_2d_existing_column_raises(self, cols):
        # GH#46544 setting an existing column with a multi-column 2D array used
        #  to silently keep only the first column; it should raise like the
        #  new-column and .loc cases do. cols=1 exercises the single-column
        #  Block fastpath, cols=3 the consolidated-block path.
        df = pd.DataFrame(np.zeros((4, cols)))
        msg = r"Expected a 1D array, got an array with shape \(4, 2\)"
        with pytest.raises(ValueError, match=msg):
            df[0] = np.arange(8).reshape(4, 2)

    @pytest.mark.parametrize("shape", [(4, 2, 3), (4, 1, 1)])
    def test_setitem_3d_ndarray_raises(self, shape):
        # GH#53366 setting a new or existing column (or calling insert) with
        #  a >=3D ndarray should raise ValueError rather than storing a 3D block
        #  or raising AssertionError.
        arr = np.zeros(shape)
        msg = rf"Expected a 1D array, got an array with shape {re.escape(str(shape))}"

        df_new = pd.DataFrame(np.zeros((4, 1)))
        with pytest.raises(ValueError, match=msg):
            df_new["A"] = arr

        df_existing = pd.DataFrame(np.zeros((4, 1)), columns=["A"])
        with pytest.raises(ValueError, match=msg):
            df_existing["A"] = arr

        df_insert = pd.DataFrame(np.zeros((4, 1)))
        with pytest.raises(ValueError, match=msg):
            df_insert.insert(0, "A", arr)

    def test_setitem_2d_single_column_ok(self):
        # GH#46544 an (N, 1) array is still a single column and is allowed
        df = pd.DataFrame(np.zeros((4, 2)))
        df[0] = np.arange(4).reshape(4, 1)
        expected = pd.DataFrame({0: np.arange(4), 1: np.zeros(4)})
        tm.assert_frame_equal(df, expected)

    def test_setitem_2d_duplicate_columns_ok(self):
        # GH#46544 when the key maps to multiple columns, a matching 2D value
        #  fills them and must keep working
        df = pd.DataFrame(np.zeros((4, 3)), columns=[0, 0, 1])
        df[0] = np.arange(8).reshape(4, 2)
        expected = pd.concat(
            [
                pd.DataFrame(np.arange(8).reshape(4, 2), columns=[0, 0]),
                pd.DataFrame(np.zeros((4, 1)), columns=[1]),
            ],
            axis=1,
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("vals", [{}, {"d": "a"}])
    def test_setitem_aligning_dict_with_index(self, vals):
        # GH#47216
        df = pd.DataFrame({"a": [1, 2], "b": [3, 4], **vals})
        df.loc[:, "a"] = {1: 100, 0: 200}
        df.loc[:, "c"] = {0: 5, 1: 6}
        df.loc[:, "e"] = {1: 5}
        expected = pd.DataFrame(
            {"a": [200, 100], "b": [3, 4], **vals, "c": [5, 6], "e": [np.nan, 5]}
        )
        tm.assert_frame_equal(df, expected)

    def test_setitem_rhs_dataframe(self):
        # GH#47578
        df = pd.DataFrame({"a": [1, 2]})
        df["a"] = pd.DataFrame({"a": [10, 11]}, index=[1, 2])
        expected = pd.DataFrame({"a": [np.nan, 10]})
        tm.assert_frame_equal(df, expected)

        df = pd.DataFrame({"a": [1, 2]})
        df.isetitem(0, pd.DataFrame({"a": [10, 11]}, index=[1, 2]))
        tm.assert_frame_equal(df, expected)

    def test_setitem_frame_overwrite_with_ea_dtype(self, any_numeric_ea_dtype):
        # GH#46896
        df = pd.DataFrame(columns=["a", "b"], data=[[1, 2], [3, 4]])
        df["a"] = pd.DataFrame({"a": [10, 11]}, dtype=any_numeric_ea_dtype)
        expected = pd.DataFrame(
            {
                "a": pd.Series([10, 11], dtype=any_numeric_ea_dtype),
                "b": [2, 4],
            }
        )
        tm.assert_frame_equal(df, expected)

    def test_setitem_string_option_object_index(self):
        # GH#55638
        df = pd.DataFrame({"a": [1, 2]})
        df["b"] = pd.Index(["a", "b"], dtype=object)
        expected = pd.DataFrame({"a": [1, 2], "b": pd.Series(["a", "b"], dtype=object)})
        tm.assert_frame_equal(df, expected)

    def test_setitem_frame_midx_columns(self):
        # GH#49121
        df = pd.DataFrame({("a", "b"): [10]})
        expected = df.copy()
        col_name = ("a", "b")
        df[col_name] = df[[col_name]]
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_ea_dtype(self):
        # GH#55604
        df = pd.DataFrame({"a": np.array([10], dtype="i8")})
        df.loc[:, "a"] = pd.Series([11], dtype="Int64")
        expected = pd.DataFrame({"a": np.array([11], dtype="i8")})
        tm.assert_frame_equal(df, expected)

        df = pd.DataFrame({"a": np.array([10], dtype="i8")})
        df.iloc[:, 0] = pd.Series([11], dtype="Int64")
        tm.assert_frame_equal(df, expected)

    def test_setitem_index_object_dtype_not_inferring(self):
        # GH#56102
        idx = pd.Index([pd.Timestamp("2019-12-31")], dtype=object)
        df = pd.DataFrame({"a": [1]})
        df.loc[:, "b"] = idx
        df["c"] = idx

        expected = pd.DataFrame(
            {
                "a": [1],
                "b": idx,
                "c": idx,
            }
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_frame_value_masked_int_keeps_precision(self):
        # GH#72193 integers above 2**53 in a frame value were rounded through float
        big = 2**53 + 1
        df = pd.DataFrame({"x": [0, 0, 0, 0], "y": [0, 0, 0, 0]}, dtype="Int64")
        value = pd.DataFrame(
            {"x": [big, 2**53, 2**60, None], "y": [big, 2**53, 2**60, None]},
            index=[1, 0, 3, 2],
            dtype="Int64",
        )
        df.loc[[1, 0, 3, 2]] = value
        expected = pd.DataFrame(
            {"x": [2**53, big, None, 2**60], "y": [2**53, big, None, 2**60]},
            dtype="Int64",
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_setitem_frame_value_masked_int_out_of_bounds_raises(self):
        # GH#72193 converting through float clipped 2**63 to 2**63 - 1
        df = pd.DataFrame({"x": [0, 0], "y": [0, 0]}, dtype="Int64")
        value = pd.DataFrame({"x": [2**63, None], "y": [2**63, None]}, dtype="UInt64")
        with pytest.raises(TypeError, match="Invalid value"):
            df.loc[:] = value


class TestSetitemTZAwareValues:
    @pytest.fixture
    def idx(self):
        naive = pd.DatetimeIndex(["2013-1-1 13:00", "2013-1-2 14:00"], name="B")
        idx = naive.tz_localize("America/Los_Angeles")
        return idx

    @pytest.fixture
    def expected(self, idx):
        expected = pd.Series(np.array(idx.tolist(), dtype="object"), name="B")
        assert expected.dtype == idx.dtype
        return expected

    def test_setitem_dt64series(self, idx, expected):
        # convert to utc
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((2, 1)), columns=["A"]
        )
        df["B"] = idx
        df["B"] = idx.to_series(index=[0, 1]).dt.tz_convert(None)

        result = df["B"]
        comp = pd.Series(idx.tz_convert("UTC").tz_localize(None), name="B")
        tm.assert_series_equal(result, comp)

    def test_setitem_datetimeindex(self, idx, expected):
        # setting a DataFrame column with a tzaware DTI retains the dtype
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((2, 1)), columns=["A"]
        )

        # assign to frame
        df["B"] = idx
        result = df["B"]
        tm.assert_series_equal(result, expected)

    def test_setitem_object_array_of_tzaware_datetimes(self, idx, expected):
        # setting a DataFrame column with a tzaware DTI retains the dtype
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((2, 1)), columns=["A"]
        )

        # object array of datetimes with a tz
        df["B"] = idx.to_pydatetime()
        result = df["B"]
        expected = expected.dt.as_unit("us")
        tm.assert_series_equal(result, expected)


class TestDataFrameSetItemWithExpansion:
    def test_setitem_listlike_views(self):
        # GH#38148
        df = pd.DataFrame({"a": [1, 2, 3], "b": [4, 4, 6]})

        # get one column as a view of df
        ser = df["a"]

        # add columns with list-like indexer
        df[["c", "d"]] = np.array([[0.1, 0.2], [0.3, 0.4], [0.4, 0.5]])

        # edit in place the first column to check view semantics
        df.iloc[0, 0] = 100

        expected = pd.Series([1, 2, 3], name="a")
        tm.assert_series_equal(ser, expected)

    def test_setitem_string_column_numpy_dtype_raising(self):
        # GH#39010
        df = pd.DataFrame([[1, 2], [3, 4]])
        df["0 - Name"] = [5, 6]
        expected = pd.DataFrame([[1, 2, 5], [3, 4, 6]], columns=[0, 1, "0 - Name"])
        tm.assert_frame_equal(df, expected)

    def test_setitem_empty_df_duplicate_columns(self):
        # GH#38521
        df = pd.DataFrame(columns=["a", "b", "b"], dtype="float64")
        df.loc[:, "a"] = list(range(2))
        expected = pd.DataFrame(
            [[0, np.nan, np.nan], [1, np.nan, np.nan]], columns=["a", "b", "b"]
        )
        tm.assert_frame_equal(df, expected)

    def test_setitem_with_expansion_categorical_dtype(self):
        # assignment
        df = pd.DataFrame(
            {
                "value": np.array(
                    np.random.default_rng(2).integers(0, 10000, 100), dtype="int32"
                )
            }
        )
        labels = pd.Categorical([f"{i} - {i + 499}" for i in range(0, 10000, 500)])

        df = df.sort_values(by=["value"], ascending=True)
        ser = pd.cut(df.value, range(0, 10500, 500), right=False, labels=labels)
        cat = ser.values

        # setting with a Categorical
        df["D"] = cat
        result = df.dtypes
        expected = pd.Series(
            [np.dtype("int32"), CategoricalDtype(categories=labels, ordered=False)],
            index=["value", "D"],
        )
        tm.assert_series_equal(result, expected)

        # setting with a Series
        df["E"] = ser
        result = df.dtypes
        expected = pd.Series(
            [
                np.dtype("int32"),
                CategoricalDtype(categories=labels, ordered=False),
                CategoricalDtype(categories=labels, ordered=False),
            ],
            index=["value", "D", "E"],
        )
        tm.assert_series_equal(result, expected)

        result1 = df["D"]
        result2 = df["E"]
        tm.assert_categorical_equal(result1._mgr.array, cat)

        # sorting
        ser.name = "E"
        tm.assert_series_equal(result2.sort_index(), ser.sort_index())

    def test_setitem_scalars_no_index(self):
        # GH#16823 / GH#17894
        df = pd.DataFrame()
        df["foo"] = 1
        expected = pd.DataFrame(columns=["foo"]).astype(np.int64)
        tm.assert_frame_equal(df, expected)

    def test_setitem_newcol_tuple_key(self, float_frame):
        assert (
            "A",
            "B",
        ) not in float_frame.columns
        float_frame["A", "B"] = float_frame["A"]
        assert ("A", "B") in float_frame.columns

        result = float_frame["A", "B"]
        expected = float_frame["A"]
        tm.assert_series_equal(result, expected, check_names=False)

    def test_frame_setitem_newcol_timestamp(self):
        # GH#2155
        columns = pd.date_range(start="1/1/2012", end="2/1/2012", freq=BDay())
        data = pd.DataFrame(columns=columns, index=range(10))
        t = datetime(2012, 11, 1)
        ts = pd.Timestamp(t)
        data[ts] = np.nan  # works, mostly a smoke-test
        assert np.isnan(data[ts]).all()

    def test_frame_setitem_rangeindex_into_new_col(self):
        # GH#47128
        df = pd.DataFrame({"a": ["a", "b"]})
        df["b"] = df.index
        df.loc[[False, True], "b"] = 100
        result = df.loc[[1], :]
        expected = pd.DataFrame({"a": ["b"], "b": [100]}, index=[1])
        tm.assert_frame_equal(result, expected)

    def test_setitem_frame_keep_ea_dtype(self, any_numeric_ea_dtype):
        # GH#46896
        df = pd.DataFrame(columns=["a", "b"], data=[[1, 2], [3, 4]])
        df["c"] = pd.DataFrame({"a": [10, 11]}, dtype=any_numeric_ea_dtype)
        expected = pd.DataFrame(
            {
                "a": [1, 3],
                "b": [2, 4],
                "c": pd.Series([10, 11], dtype=any_numeric_ea_dtype),
            }
        )
        tm.assert_frame_equal(df, expected)

    def test_loc_expansion_with_timedelta_type(self):
        result = pd.DataFrame(columns=list("abc"))
        result.loc[0] = {
            "a": pd.to_timedelta(5, unit="s"),
            "b": pd.to_timedelta(72, unit="s"),
            "c": "23",
        }
        expected = pd.DataFrame(
            [[pd.Timedelta("0 days 00:00:05"), pd.Timedelta("0 days 00:01:12"), "23"]],
            index=pd.Index([0]),
            columns=(["a", "b", "c"]),
        )
        tm.assert_frame_equal(result, expected)

    def test_setitem_tuple_key_in_empty_frame(self):
        # GH#54385
        df = pd.DataFrame()
        df[(0, 0)] = [1, 2, 3]

        cols = pd.Index([(0, 0)], tupleize_cols=False)
        expected = pd.DataFrame({(0, 0): [1, 2, 3]}, columns=cols)
        tm.assert_frame_equal(df, expected)


class TestDataFrameSetItemSlicing:
    def test_setitem_slice_position(self):
        # GH#31469
        df = pd.DataFrame(np.zeros((100, 1)))
        df[-4:] = 1
        arr = np.zeros((100, 1))
        arr[-4:] = 1
        expected = pd.DataFrame(arr)
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("box", [pd.Series, np.array, list, pd.array])
    @pytest.mark.parametrize("n", [1, 2, 3])
    def test_setitem_slice_indexer_broadcasting_rhs(self, n, box, indexer_si):
        # GH#40440
        df = pd.DataFrame([[1, 3, 5]] + [[2, 4, 6]] * n, columns=["a", "b", "c"])
        indexer_si(df)[1:] = box([10, 11, 12])
        expected = pd.DataFrame(
            [[1, 3, 5]] + [[10, 11, 12]] * n, columns=["a", "b", "c"]
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("box", [pd.Series, np.array, list, pd.array])
    @pytest.mark.parametrize("n", [1, 2, 3])
    def test_setitem_list_indexer_broadcasting_rhs(self, n, box):
        # GH#40440
        df = pd.DataFrame([[1, 3, 5]] + [[2, 4, 6]] * n, columns=["a", "b", "c"])
        df.iloc[list(range(1, n + 1))] = box([10, 11, 12])
        expected = pd.DataFrame(
            [[1, 3, 5]] + [[10, 11, 12]] * n, columns=["a", "b", "c"]
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("box", [pd.Series, np.array, list, pd.array])
    @pytest.mark.parametrize("n", [1, 2, 3])
    def test_setitem_slice_broadcasting_rhs_mixed_dtypes(self, n, box, indexer_si):
        # GH#40440
        df = pd.DataFrame(
            [[1, 3, 5], ["x", "y", "z"]] + [[2, 4, 6]] * n, columns=["a", "b", "c"]
        )
        indexer_si(df)[1:] = box([10, 11, 12])
        expected = pd.DataFrame(
            [[1, 3, 5]] + [[10, 11, 12]] * (n + 1),
            columns=["a", "b", "c"],
            dtype="object",
        )
        tm.assert_frame_equal(df, expected)


class TestDataFrameSetItemCallable:
    def test_setitem_callable(self):
        # GH#12533
        df = pd.DataFrame({"A": [1, 2, 3, 4], "B": [5, 6, 7, 8]})
        df[lambda x: "A"] = [11, 12, 13, 14]

        exp = pd.DataFrame({"A": [11, 12, 13, 14], "B": [5, 6, 7, 8]})
        tm.assert_frame_equal(df, exp)

    def test_setitem_other_callable(self):
        # GH#13299
        def inc(x):
            return x + 1

        # Set dtype object straight away to avoid upcast when setting inc below
        df = pd.DataFrame([[-1, 1], [1, -1]], dtype=object)
        df[df > 0] = inc

        expected = pd.DataFrame([[-1, inc], [inc, -1]])
        tm.assert_frame_equal(df, expected)


class TestDataFrameSetItemBooleanMask:
    @pytest.mark.parametrize(
        "mask_type",
        [lambda df: df > np.abs(df) / 2, lambda df: (df > np.abs(df) / 2).values],
        ids=["dataframe", "array"],
    )
    def test_setitem_boolean_mask(self, mask_type, float_frame):
        # Test for issue #18582
        df = float_frame.copy()
        mask = mask_type(df)

        # index with boolean mask
        result = df.copy()
        result[mask] = np.nan

        expected = df.values.copy()
        expected[np.array(mask)] = np.nan
        expected = pd.DataFrame(expected, index=df.index, columns=df.columns)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("indexer", ["loc", "iloc"])
    def test_setitem_mask_frame_value_masked_int_with_na(
        self, any_int_ea_dtype, indexer
    ):
        # GH#72193 a frame value with NA in a masked integer column raised KeyError
        #  when setting several columns
        dtype = any_int_ea_dtype
        df = pd.DataFrame({"x": [1, 2, 3, 4], "y": [1, 2, 3, 4]}, dtype=dtype)
        value = pd.DataFrame({"x": [5, 6, 7, None], "y": [5, 6, 7, None]}, dtype=dtype)
        mask = np.array([False, True, False, True])
        getattr(df, indexer)[mask] = getattr(value, indexer)[mask]
        expected = pd.DataFrame(
            {"x": [1, 6, 3, None], "y": [1, 6, 3, None]}, dtype=dtype
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.xfail(reason="Currently empty indexers are treated as all False")
    @pytest.mark.parametrize("box", [list, np.array, pd.Series])
    def test_setitem_loc_empty_indexer_raises_with_non_empty_value(self, box):
        # GH#37672
        df = pd.DataFrame({"a": ["a"], "b": [1], "c": [1]})
        if box == pd.Series:
            indexer = box([], dtype="object")
        else:
            indexer = box([])
        msg = "Must have equal len keys and value when setting with an iterable"
        with pytest.raises(ValueError, match=msg):
            df.loc[indexer, ["b"]] = [1]

    @pytest.mark.parametrize("box", [list, np.array, pd.Series])
    def test_setitem_loc_only_false_indexer_dtype_changed(self, box):
        # GH#37550
        # Dtype is only changed when value to set is a Series and indexer is
        # empty/bool all False
        df = pd.DataFrame({"a": ["a"], "b": [1], "c": [1]})
        indexer = box([False])
        df.loc[indexer, ["b"]] = 10 - df["c"]
        expected = pd.DataFrame({"a": ["a"], "b": [1], "c": [1]})
        tm.assert_frame_equal(df, expected)

        df.loc[indexer, ["b"]] = 9
        tm.assert_frame_equal(df, expected)

    def test_setitem_boolean_mask_aligning(self, indexer_sl):
        # GH#39931
        df = pd.DataFrame({"a": [1, 4, 2, 3], "b": [5, 6, 7, 8]})
        expected = df.copy()
        mask = df["a"] >= 3
        indexer_sl(df)[mask] = indexer_sl(df)[mask].sort_values("a")
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("columns", [["a"], ["a", "b"]])
    def test_setitem_empty_object_frame_key(self, columns):
        # GH#57083 an empty key of any dtype sets nothing
        df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
        expected = df.copy()
        df[pd.DataFrame(columns=columns)] = 0
        tm.assert_frame_equal(df, expected)

    def test_setitem_mask_categorical(self):
        # assign multiple rows (mixed values) (-> array) -> exp_multi_row
        # changed multiple rows
        cats2 = pd.Categorical(
            ["a", "a", "b", "b", "a", "a", "a"], categories=["a", "b"]
        )
        idx2 = pd.Index(["h", "i", "j", "k", "l", "m", "n"])
        values2 = [1, 1, 2, 2, 1, 1, 1]
        exp_multi_row = pd.DataFrame({"cats": cats2, "values": values2}, index=idx2)

        catsf = pd.Categorical(
            ["a", "a", "c", "c", "a", "a", "a"], categories=["a", "b", "c"]
        )
        idxf = pd.Index(["h", "i", "j", "k", "l", "m", "n"])
        valuesf = [1, 1, 3, 3, 1, 1, 1]
        df = pd.DataFrame({"cats": catsf, "values": valuesf}, index=idxf)

        exp_fancy = exp_multi_row.copy()
        exp_fancy["cats"] = exp_fancy["cats"].cat.set_categories(["a", "b", "c"])

        mask = df["cats"] == "c"
        df[mask] = ["b", 2]
        # category c is kept in .categories
        tm.assert_frame_equal(df, exp_fancy)

    def test_setitem_mask_assign_NaT_with_datetime(self):
        # GH 46294
        # after boolean masking assignment, NaT should align column-wise
        df = pd.DataFrame(
            [pd.to_datetime(["2000", "2001"]), pd.to_datetime(["2000", "2002"])],
            index=pd.to_datetime(["2000", "2000"]),
        )
        mask = df > df.index.to_numpy().reshape(-1, 1)
        df[mask] = pd.NaT
        expected = pd.DataFrame(
            [
                pd.to_datetime(["2000", pd.NaT]),
                pd.to_datetime(["2000", pd.NaT]),
            ],
            index=pd.to_datetime(["2000", "2000"]),
            dtype="datetime64[us]",
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("dtype", ["float", "int64"])
    @pytest.mark.parametrize("kwargs", [{}, {"index": [1]}, {"columns": ["A"]}])
    def test_setitem_empty_frame_with_boolean(self, dtype, kwargs):
        # see GH#10126
        kwargs["dtype"] = dtype
        df = pd.DataFrame(**kwargs)

        df2 = df.copy()
        df[df > df2] = 47
        tm.assert_frame_equal(df, df2)

    def test_setitem_boolean_indexing(self):
        idx = list(range(3))
        cols = ["A", "B", "C"]
        df1 = pd.DataFrame(
            index=idx,
            columns=cols,
            data=np.array(
                [[0.0, 0.5, 1.0], [1.5, 2.0, 2.5], [3.0, 3.5, 4.0]], dtype=float
            ),
        )
        df2 = pd.DataFrame(index=idx, columns=cols, data=np.ones((len(idx), len(cols))))

        expected = pd.DataFrame(
            index=idx,
            columns=cols,
            data=np.array([[0.0, 0.5, 1.0], [1.5, 2.0, -1], [-1, -1, -1]], dtype=float),
        )

        df1[df1 > 2.0 * df2] = -1
        tm.assert_frame_equal(df1, expected)
        with pytest.raises(ValueError, match="Item wrong length"):
            df1[df1.index[:-1] > 2] = -1

    def test_loc_setitem_all_false_boolean_two_blocks(self):
        # GH#40885
        df = pd.DataFrame({"a": [1, 2], "b": [3, 4], "c": "a"})
        expected = df.copy()
        indexer = pd.Series([False, False], name="c")
        df.loc[indexer, ["b"]] = pd.DataFrame({"b": [5, 6]}, index=[0, 1])
        tm.assert_frame_equal(df, expected)

    def test_setitem_ea_boolean_mask(self):
        # GH#47125
        df = pd.DataFrame([[-1, 2], [3, -4]])
        expected = pd.DataFrame([[0, 2], [3, 0]])
        boolean_indexer = pd.DataFrame(
            {
                0: pd.Series([True, False], dtype="boolean"),
                1: pd.Series([pd.NA, True], dtype="boolean"),
            }
        )
        df[boolean_indexer] = 0
        tm.assert_frame_equal(df, expected)


class TestDataFrameSetitemCopyViewSemantics:
    def test_setitem_always_copy(self, float_frame):
        assert "E" not in float_frame.columns
        s = float_frame["A"].copy()
        float_frame["E"] = s

        float_frame.iloc[5:10, float_frame.columns.get_loc("E")] = np.nan
        assert pd.notna(s[5:10]).all()

    @pytest.mark.parametrize("consolidate", [True, False])
    def test_setitem_partial_column_inplace(self, consolidate):
        # This setting should be in-place, regardless of whether frame is
        #  single-block or multi-block
        # GH#304 this used to be incorrectly not-inplace, in which case
        #  we needed to ensure _item_cache was cleared.

        df = pd.DataFrame(
            {"x": [1.1, 2.1, 3.1, 4.1], "y": [5.1, 6.1, 7.1, 8.1]}, index=[0, 1, 2, 3]
        )
        df.insert(2, "z", np.nan)
        if consolidate:
            df._consolidate_inplace()
            assert len(df._mgr.blocks) == 1
        else:
            assert len(df._mgr.blocks) == 2

        df.loc[2:, "z"] = 42

        expected = pd.Series([np.nan, np.nan, 42, 42], index=df.index, name="z")
        tm.assert_series_equal(df["z"], expected)

    def test_setitem_duplicate_columns_not_inplace(self):
        # GH#39510
        cols = ["A", "B"] * 2
        df = pd.DataFrame(0.0, index=[0], columns=cols)
        df_copy = df.copy()
        df_view = df[:]
        df["B"] = (2, 5)

        expected = pd.DataFrame([[0.0, 2, 0.0, 5]], columns=cols)
        tm.assert_frame_equal(df_view, df_copy)
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "value", [1, np.array([[1], [1]], dtype="int64"), [[1], [1]]]
    )
    def test_setitem_same_dtype_not_inplace(self, value):
        # GH#39510
        cols = ["A", "B"]
        df = pd.DataFrame(0, index=[0, 1], columns=cols)
        df_copy = df.copy()
        df_view = df[:]
        df[["B"]] = value

        expected = pd.DataFrame([[0, 1], [0, 1]], columns=cols)
        tm.assert_frame_equal(df, expected)
        tm.assert_frame_equal(df_view, df_copy)

    @pytest.mark.parametrize("value", [1.0, np.array([[1.0], [1.0]]), [[1.0], [1.0]]])
    def test_setitem_listlike_key_scalar_value_not_inplace(self, value):
        # GH#39510
        cols = ["A", "B"]
        df = pd.DataFrame(0, index=[0, 1], columns=cols)
        df_copy = df.copy()
        df_view = df[:]
        df[["B"]] = value

        expected = pd.DataFrame([[0, 1.0], [0, 1.0]], columns=cols)
        tm.assert_frame_equal(df_view, df_copy)
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "indexer",
        [
            "a",
            ["a"],
            [True, False],
        ],
    )
    @pytest.mark.parametrize(
        "value, set_value",
        [
            (1, 5),
            (1.0, 5.0),
            (pd.Timestamp("2020-12-31"), pd.Timestamp("2021-12-31")),
            ("a", "b"),
        ],
    )
    def test_setitem_not_operating_inplace(self, value, set_value, indexer):
        # GH#43406
        df = pd.DataFrame({"a": value}, index=[0, 1])
        expected = df.copy()
        view = df[:]
        df[indexer] = set_value
        tm.assert_frame_equal(view, expected)

    def test_setitem_column_update_inplace(self):
        # https://github.com/pandas-dev/pandas/issues/47172

        labels = [f"c{i}" for i in range(10)]
        df = pd.DataFrame({col: np.zeros(len(labels)) for col in labels}, index=labels)
        values = df._mgr.blocks[0].values

        with tm.raises_chained_assignment_error():
            for label in df.columns:
                df[label][label] = 1
        # original dataframe not updated
        assert np.all(values[np.arange(10), np.arange(10)] == 0)

    def test_setitem_column_frame_as_category(self):
        # GH31581
        df = pd.DataFrame([1, 2, 3])
        df["col1"] = pd.DataFrame([1, 2, 3], dtype="category")
        df["col2"] = pd.Series([1, 2, 3], dtype="category")

        expected_types = pd.Series(
            ["int64", "category", "category"], index=[0, "col1", "col2"], dtype=object
        )
        tm.assert_series_equal(df.dtypes, expected_types)

    @pytest.mark.parametrize("dtype", ["int64", "Int64"])
    def test_setitem_iloc_with_numpy_array(self, dtype):
        # GH-33828
        df = pd.DataFrame({"a": np.ones(3)}, dtype=dtype)
        df.iloc[np.array([0]), np.array([0])] = np.array([[2]])

        expected = pd.DataFrame({"a": [2, 1, 1]}, dtype=dtype)
        tm.assert_frame_equal(df, expected)

    def test_setitem_frame_dup_cols_dtype(self):
        # GH#53143
        df = pd.DataFrame([[1, 2, 3, 4], [4, 5, 6, 7]], columns=["a", "b", "a", "c"])
        rhs = pd.DataFrame([[0, 1.5], [2, 2.5]], columns=["a", "a"])
        df["a"] = rhs
        expected = pd.DataFrame(
            [[0, 2, 1.5, 4], [2, 5, 2.5, 7]], columns=["a", "b", "a", "c"]
        )
        tm.assert_frame_equal(df, expected)

        df = pd.DataFrame([[1, 2, 3], [4, 5, 6]], columns=["a", "a", "b"])
        rhs = pd.DataFrame([[0, 1.5], [2, 2.5]], columns=["a", "a"])
        df["a"] = rhs
        expected = pd.DataFrame([[0, 1.5, 3], [2, 2.5, 6]], columns=["a", "a", "b"])
        tm.assert_frame_equal(df, expected)

    def test_frame_setitem_empty_dataframe(self):
        # GH#28871
        dti = pd.DatetimeIndex(["2000-01-01"], dtype="M8[ns]", name="date")
        df = pd.DataFrame({"date": dti}).set_index("date")
        df = df[0:0].copy()

        df["3010"] = None
        df["2010"] = None

        expected = pd.DataFrame(
            [],
            columns=["3010", "2010"],
            index=dti[:0],
        )
        tm.assert_frame_equal(df, expected)

    def test_iloc_setitem_view_2dblock(self):
        # https://github.com/pandas-dev/pandas/issues/60309
        df_parent = pd.DataFrame(
            {
                "A": [1, 4, 1, 5],
                "B": [2, 5, 2, 6],
                "C": [3, 6, 1, 7],
                "D": [8, 9, 10, 11],
            }
        )
        df_orig = df_parent.copy()
        df = df_parent[["B", "C"]]

        # Perform the iloc operation
        df.iloc[[1, 3], :] = [[2, 2], [2, 2]]

        # Check that original DataFrame is unchanged
        tm.assert_frame_equal(df_parent, df_orig)

        # Check that df is modified correctly
        expected = pd.DataFrame({"B": [2, 2, 2, 2], "C": [3, 2, 1, 2]}, index=df.index)
        tm.assert_frame_equal(df, expected)

        # with setting to subset of columns
        df = df_parent[["B", "C", "D"]]
        df.iloc[[1, 3], 0:3:2] = [[2, 2], [2, 2]]
        tm.assert_frame_equal(df_parent, df_orig)
        expected = pd.DataFrame(
            {"B": [2, 2, 2, 2], "C": [3, 6, 1, 7], "D": [8, 2, 10, 2]}, index=df.index
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "indexer, value",
        [
            (([0, 2], slice(None)), [[2, 2, 2, 2], [2, 2, 2, 2]]),
            ((slice(None), slice(None)), 2),
            ((0, [1, 3]), [2, 2]),
            (([0], 1), [2]),
            (([0], np.int64(1)), [2]),
            ((slice(None), np.int64(1)), [2, 2, 2]),
            ((slice(None, 2), np.int64(1)), [2, 2]),
            (
                (np.array([False, True, False]), np.array([False, True, False, True])),
                [2, 2],
            ),
        ],
    )
    def test_setitem_2dblock_with_ref(self, indexer, value):
        # https://github.com/pandas-dev/pandas/issues/60309
        arr = np.arange(12).reshape(3, 4)

        df_parent = pd.DataFrame(arr.copy(), columns=list("ABCD"))
        # the test is specifically for the case where the df is backed by a single
        # block (taking the non-split path)
        assert df_parent._mgr.is_single_block
        df_orig = df_parent.copy()
        df = df_parent[:]

        df.iloc[indexer] = value

        # Check that original DataFrame is unchanged
        tm.assert_frame_equal(df_parent, df_orig)

        # Check that df is modified correctly
        arr[indexer] = value
        expected = pd.DataFrame(arr, columns=list("ABCD"))
        tm.assert_frame_equal(df, expected)


def test_full_setter_loc_incompatible_dtype():
    # https://github.com/pandas-dev/pandas/issues/55791
    df = pd.DataFrame({"a": [1, 2]})
    with pytest.raises(TypeError, match="Invalid value"):
        df.loc[:, "a"] = True

    with pytest.raises(TypeError, match="Invalid value"):
        df.loc[:, "a"] = {0: 3.5, 1: 4.5}

    df.loc[:, "a"] = {0: 3, 1: 4}
    expected = pd.DataFrame({"a": [3, 4]})
    tm.assert_frame_equal(df, expected)


def test_setitem_partial_row_multiple_columns():
    # https://github.com/pandas-dev/pandas/issues/56503
    df = pd.DataFrame({"A": [1, 2, 3], "B": [4.0, 5, 6]})
    # should not warn
    df.loc[df.index <= 1, ["F", "G"]] = (1, "abc")
    expected = pd.DataFrame(
        {
            "A": [1, 2, 3],
            "B": [4.0, 5, 6],
            "F": [1.0, 1, float("nan")],
            "G": ["abc", "abc", float("nan")],
        }
    )
    tm.assert_frame_equal(df, expected)


def test_loc_setitem_tz_aware_column_expansion():
    # GH#55423
    # Enlarging a DataFrame with a tz-aware datetime via loc
    # should preserve datetime64[us, tz] dtype, not fall back to object
    df = pd.DataFrame([{"id": 1}, {"id": 2}, {"id": 3}])
    _time = datetime.fromtimestamp(1695887042, UTC)
    df.loc[df.id >= 2, "time"] = _time
    assert df["time"].dtype == DatetimeTZDtype(tz="UTC", unit="us")


def test_setitem_boolean_mask_length_mismatch_message_gh45593():
    # GH#45593
    df = pd.DataFrame({"a": [1], "b": [1]})
    # split the columns into separate blocks so the value mismatch surfaces
    df[["a", "b"]] = [[2, 2]]
    select_df = pd.DataFrame({"a": [True], "b": [False]})
    msg = (
        r"Cannot set with a boolean DataFrame mask: the number of values \(2\) "
        r"does not match the number of True entries in the mask \(1\)\."
    )
    with pytest.raises(ValueError, match=msg):
        df[select_df] = [3, 3]


@pytest.mark.parametrize(
    "value, ncols",
    [
        (np.arange(3).reshape(3, 1), 1),
        (np.arange(9).reshape(3, 3), 3),
    ],
)
@pytest.mark.parametrize(
    "columns",
    [
        ["a", "a", "b"],
        ["a", "b", "a"],  # get_loc gives a boolean mask rather than a slice
        pd.MultiIndex.from_tuples([("a", 1), ("a", 2), ("b", 1)]),
    ],
)
def test_setitem_key_matching_several_columns_mismatched_value(value, ncols, columns):
    # GH#68445 the broadcast in _set_item_mgr skips these, so they used to leave a
    #  block narrower than its placement, or drop columns of value, rather than raise
    df = pd.DataFrame(np.arange(9).reshape(3, 3), columns=columns)
    expected = df.copy()
    msg = f"Got 2 positions but value has {ncols} columns"
    with pytest.raises(ValueError, match=msg):
        df["a"] = value
    tm.assert_frame_equal(df, expected)


@pytest.mark.parametrize(
    "columns",
    [["a", "a", "b"], ["a", "b", "a"]],
)
def test_setitem_key_matching_several_columns_matching_width(columns):
    # GH#68445 positive control for the check above; the boolean-mask loc is the
    #  one where the value's columns could be placed out of order
    df = pd.DataFrame(np.zeros((3, 3), dtype=int), columns=columns)
    value = np.arange(6).reshape(3, 2)

    df["a"] = value

    expected_arr = np.zeros((3, 3), dtype=int)
    positions = [i for i, col in enumerate(columns) if col == "a"]
    expected_arr[:, positions] = value
    expected = pd.DataFrame(expected_arr, columns=columns)
    tm.assert_frame_equal(df, expected)


@pytest.mark.parametrize(
    "value",
    [
        pd.Series(pd.date_range("2030", periods=3, tz="UTC")),
        pd.Series(pd.period_range("2030", periods=3, freq="D")),
    ],
)
@pytest.mark.parametrize(
    "columns",
    [
        ["a", "a", "b"],
        ["a", "b", "a"],  # get_loc gives a boolean mask rather than a slice
        pd.MultiIndex.from_tuples([("a", 1), ("a", 2), ("b", 1)]),
    ],
)
def test_setitem_key_matching_several_columns_2d_capable_ea(value, columns):
    # GH#71078 these two dtypes fell between _set_item's broadcast and the
    #  manager's 1-D EA path, so they used to corrupt the frame; they now
    #  broadcast like every other dtype
    df = pd.DataFrame(np.arange(9).reshape(3, 3), columns=columns)
    before = df.copy()
    source = value.copy()

    df["a"] = source

    source.iloc[0] = source.iloc[2]  # the broadcast copies; this must not reach df
    positions = np.arange(len(df.columns))[df.columns.get_loc("a")]
    for pos in range(len(df.columns)):
        if pos in positions:
            assert df.dtypes.iloc[pos] == value.dtype
            tm.assert_series_equal(df.iloc[:, pos], value, check_names=False)
        else:
            tm.assert_series_equal(df.iloc[:, pos], before.iloc[:, pos])


@pytest.mark.parametrize(
    "value",
    [
        pd.Timestamp("2030", tz="UTC"),
        pd.Period("2030", freq="D"),
    ],
)
@pytest.mark.parametrize(
    "columns",
    [
        ["a", "a", "b"],
        ["a", "b", "a"],  # get_loc gives a boolean mask rather than a slice
        pd.MultiIndex.from_tuples([("a", 1), ("a", 2), ("b", 1)]),
    ],
)
def test_setitem_key_matching_several_columns_2d_capable_ea_scalar(value, columns):
    # GH#71078 a scalar hits the same broadcast path as a Series of the same
    #  dtype, via _sanitize_column turning it into a 1-D array first
    df = pd.DataFrame(np.arange(9).reshape(3, 3), columns=columns)
    before = df.copy()
    expected_col = pd.Series([value] * len(df))

    df["a"] = value

    positions = np.arange(len(df.columns))[df.columns.get_loc("a")]
    for pos in range(len(df.columns)):
        if pos in positions:
            tm.assert_series_equal(df.iloc[:, pos], expected_col, check_names=False)
        else:
            tm.assert_series_equal(df.iloc[:, pos], before.iloc[:, pos])


@pytest.mark.parametrize(
    "columns, key",
    [
        (["a", "a", "b"], "a"),
        (["a", "b", "a"], "a"),
        (pd.MultiIndex.from_tuples([("a", 1), ("a", 2), ("b", 1)]), "a"),
        (pd.DatetimeIndex(["2020-01-01", "2020-01-02", "2021-01-01"]), "2020"),
        (pd.IntervalIndex.from_tuples([(0, 2), (1, 3), (5, 6)]), 1.5),
    ],
)
def test_setitem_key_matching_several_columns_1d_only_ea(columns, key):
    # GH#71098 the matched columns used to share one array
    df = pd.DataFrame(np.arange(9).reshape(3, 3), columns=columns)
    value = pd.array([10, 20, 30], dtype="Int64")

    df[key] = value

    positions = np.arange(len(df.columns))[df.columns.get_loc(key)]
    expected = pd.Series(value)
    for pos in positions:
        tm.assert_series_equal(df.iloc[:, pos], expected, check_names=False)
    df.iloc[0, positions[0]] = 99
    tm.assert_series_equal(df.iloc[:, positions[1]], expected, check_names=False)


@pytest.mark.parametrize("value", [5, np.array([10, 20, 30], dtype=np.int64)])
@pytest.mark.parametrize(
    "columns, key",
    [
        (pd.DatetimeIndex(["2020-01-01", "2020-01-02", "2021-01-01"]), "2020"),
        (pd.PeriodIndex(["2020-01-01", "2020-01-02", "2021-01-01"], freq="D"), "2020"),
        (pd.IntervalIndex.from_tuples([(0, 2), (1, 3), (5, 6)]), 1.5),
    ],
)
def test_setitem_key_matching_several_unique_columns(columns, key, value):
    # GH#71098 a key matching several unique columns used to corrupt the frame
    df = pd.DataFrame(np.arange(9, dtype=np.int64).reshape(3, 3), columns=columns)

    df[key] = value

    expected = np.arange(9, dtype=np.int64).reshape(3, 3)
    expected[:, :2] = np.asarray(value).reshape(-1, 1)
    tm.assert_frame_equal(df, pd.DataFrame(expected, columns=columns))
