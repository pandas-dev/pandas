from datetime import datetime
import re

import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm


class TestRename:
    def test_rename(self, datetime_series):
        ts = datetime_series
        renamer = lambda x: x.strftime("%Y%m%d")
        renamed = ts.rename(renamer)
        assert renamed.index[0] == renamer(ts.index[0])

        # dict
        rename_dict = dict(zip(ts.index, renamed.index, strict=True))
        renamed2 = ts.rename(rename_dict)
        tm.assert_series_equal(renamed, renamed2)

    def test_rename_partial_dict(self):
        # partial dict
        ser = pd.Series(np.arange(4), index=["a", "b", "c", "d"], dtype="int64")
        renamed = ser.rename({"b": "foo", "d": "bar"})
        tm.assert_index_equal(renamed.index, pd.Index(["a", "foo", "c", "bar"]))

    def test_rename_retain_index_name(self):
        # index with name
        renamer = pd.Series(
            np.arange(4),
            index=pd.Index(["a", "b", "c", "d"], name="name"),
            dtype="int64",
        )
        renamed = renamer.rename({})
        assert renamed.index.name == renamer.index.name

    def test_rename_by_series(self):
        ser = pd.Series(range(5), name="foo")
        renamer = pd.Series({1: 10, 2: 20})
        result = ser.rename(renamer)
        expected = pd.Series(range(5), index=[0, 10, 20, 3, 4], name="foo")
        tm.assert_series_equal(result, expected)

    def test_rename_set_name(self, using_infer_string):
        ser = pd.Series(range(4), index=list("abcd"))
        for name in ["foo", 123, 123.0, datetime(2001, 11, 11), ("foo",)]:
            result = ser.rename(name)
            assert result.name == name
            if using_infer_string:
                tm.assert_extension_array_equal(result.index.values, ser.index.values)
            else:
                tm.assert_numpy_array_equal(result.index.values, ser.index.values)
            assert ser.name is None

    @pytest.mark.filterwarnings("ignore:The inplace keyword in Series.rename")
    def test_rename_set_name_inplace(self, using_infer_string):
        ser = pd.Series(range(3), index=list("abc"))
        for name in ["foo", 123, 123.0, datetime(2001, 11, 11), ("foo",)]:
            ser.rename(name, inplace=True)
            assert ser.name == name
            exp = np.array(["a", "b", "c"], dtype=np.object_)
            if using_infer_string:
                exp = pd.array(exp, dtype="str")
                tm.assert_extension_array_equal(ser.index.values, exp)
            else:
                tm.assert_numpy_array_equal(ser.index.values, exp)

    def test_rename_axis_supported(self):
        # Supporting axis for compatibility, detailed in GH-18589
        ser = pd.Series(range(5))
        ser.rename({}, axis=0)
        ser.rename({}, axis="index")

        with pytest.raises(ValueError, match="No axis named 5"):
            ser.rename({}, axis=5)

    @pytest.mark.filterwarnings("ignore:The inplace keyword in Series.rename")
    def test_rename_inplace(self, datetime_series):
        renamer = lambda x: x.strftime("%Y%m%d")
        expected = renamer(datetime_series.index[0])

        datetime_series.rename(renamer, inplace=True)
        assert datetime_series.index[0] == expected

    def test_rename_with_custom_indexer(self):
        # GH 27814
        class MyIndexer:
            pass

        ix = MyIndexer()
        ser = pd.Series([1, 2, 3]).rename(ix)
        assert ser.name is ix

    @pytest.mark.filterwarnings("ignore:The inplace keyword in Series.rename")
    def test_rename_with_custom_indexer_inplace(self):
        # GH 27814
        class MyIndexer:
            pass

        ix = MyIndexer()
        ser = pd.Series([1, 2, 3])
        ser.rename(ix, inplace=True)
        assert ser.name is ix

    def test_rename_callable(self):
        # GH 17407
        ser = pd.Series(range(1, 6), index=pd.Index(range(2, 7), name="IntIndex"))
        result = ser.rename(str)
        expected = ser.rename(lambda i: str(i))
        tm.assert_series_equal(result, expected)

        assert result.name == expected.name

    def test_rename_none(self):
        # GH 40977
        ser = pd.Series([1, 2], name="foo")
        result = ser.rename(None)
        expected = pd.Series([1, 2])
        tm.assert_series_equal(result, expected)

    def test_rename_series_with_multiindex(self):
        # issue #43659
        arrays = [
            ["bar", "baz", "baz", "foo", "qux"],
            ["one", "one", "two", "two", "one"],
        ]

        index = pd.MultiIndex.from_arrays(arrays, names=["first", "second"])
        ser = pd.Series(np.ones(5), index=index)
        result = ser.rename(index={"one": "yes"}, level="second", errors="raise")

        arrays_expected = [
            ["bar", "baz", "baz", "foo", "qux"],
            ["yes", "yes", "two", "two", "yes"],
        ]

        index_expected = pd.MultiIndex.from_arrays(
            arrays_expected, names=["first", "second"]
        )
        series_expected = pd.Series(np.ones(5), index=index_expected)

        tm.assert_series_equal(result, series_expected)

    def test_rename_series_with_multiindex_keeps_ea_dtypes(self):
        # GH21055
        arrays = [
            pd.Index([1, 2, 3], dtype="Int64").astype("category"),
            pd.Index([1, 2, 3], dtype="Int64"),
        ]
        mi = pd.MultiIndex.from_arrays(arrays, names=["A", "B"])
        ser = pd.Series(1, index=mi)
        result = ser.rename({1: 4}, level=1)

        arrays_expected = [
            pd.Index([1, 2, 3], dtype="Int64").astype("category"),
            pd.Index([4, 2, 3], dtype="Int64"),
        ]
        mi_expected = pd.MultiIndex.from_arrays(arrays_expected, names=["A", "B"])
        expected = pd.Series(1, index=mi_expected)

        tm.assert_series_equal(result, expected)

    def test_rename_preserves_nullable_index_dtype(self):
        # GH#65315
        ser = pd.Series(
            [1, 2, 3],
            index=pd.Index(pd.array([1, 2, 3], dtype="Int64"), name="id"),
        )
        result = ser.rename({1: 9})
        expected = pd.Index(pd.array([9, 2, 3], dtype="Int64"), name="id")
        tm.assert_index_equal(result.index, expected)

    def test_rename_error_arg(self):
        # GH 46889
        ser = pd.Series(["foo", "bar"])
        match = re.escape("[2] not found in axis")
        with pytest.raises(KeyError, match=match):
            ser.rename({2: 9}, errors="raise")

    @pytest.mark.parametrize("index", [{"missing": "b"}, "new_name"])
    @pytest.mark.parametrize("errors", ["bogus", pd.NA])
    def test_rename_invalid_errors(self, index, errors):
        # GH#72530
        ser = pd.Series([1], index=["a"])
        msg = "The parameter errors must be either 'ignore' or 'raise'"
        with pytest.raises(ValueError, match=msg):
            ser.rename(index, errors=errors)

    def test_rename_copy_false(self):
        # GH 46889
        ser = pd.Series(["foo", "bar"])
        ser_orig = ser.copy()
        shallow_copy = ser.rename({1: 9})
        ser[0] = "foobar"
        assert ser_orig[0] == shallow_copy[0]
        assert ser_orig[1] == shallow_copy[9]


def test_rename_inplace_depr():
    msg = "The inplace keyword in Series.rename is deprecated"

    ser = pd.Series([1, 2, 3], index=["a", "b", "c"])
    ser_orig = ser.copy()
    expected = pd.Series([1, 2, 3], index=["x", "b", "c"])

    # does not use keyword, no warning
    with tm.assert_produces_warning(False):
        result = ser.rename({"a": "x"})
    tm.assert_series_equal(result, expected)
    tm.assert_series_equal(ser, ser_orig)

    # uses keyword, set to false, warning
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = ser.rename({"a": "x"}, inplace=False)
    tm.assert_series_equal(result, expected)
    tm.assert_series_equal(ser, ser_orig)

    # uses keyword, set to true, warning
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        ser.rename({"a": "x"}, inplace=True)
    tm.assert_series_equal(ser, expected)
