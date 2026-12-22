import csv
from datetime import (
    UTC,
    datetime,
)
import io
import os
import re
import sys
from zipfile import ZipFile

import numpy as np
import pytest

from pandas.compat import is_platform_windows
from pandas.errors import Pandas4Warning
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays import FloatingArray
from pandas.core.indexes.base import get_values_for_csv

skip_if_bare_cr_unquoted = pytest.mark.skipif(
    sys.version_info < (3, 12, 3),
    reason="csv.writer quotes a bare '\\r' only from CPython 3.12.3, "
    "see python/cpython#67044",
)


class TestToCSV:
    def test_to_csv_with_single_column(self, temp_file):
        # see gh-18676, https://bugs.python.org/issue32255
        #
        # Python's CSV library adds an extraneous '""'
        # before the newline when the NaN-value is in
        # the first row. Otherwise, only the newline
        # character is added. This behavior is inconsistent
        # and was patched in https://bugs.python.org/pull_request4672.
        df1 = pd.DataFrame([None, 1])
        expected1 = """\
""
1.0
"""
        df1.to_csv(temp_file, header=None, index=None)
        with open(temp_file, encoding="utf-8") as f:
            assert f.read() == expected1

        df2 = pd.DataFrame([1, None])
        expected2 = """\
1.0
""
"""
        df2.to_csv(temp_file, header=None, index=None)
        with open(temp_file, encoding="utf-8") as f:
            assert f.read() == expected2

    def test_to_csv_default_encoding(self, temp_file):
        # GH17097
        df = pd.DataFrame({"col": ["AAAAA", "ÄÄÄÄÄ", "ßßßßß", "聞聞聞聞聞"]})

        # the default to_csv encoding is uft-8.
        df.to_csv(temp_file)
        tm.assert_frame_equal(pd.read_csv(temp_file, index_col=0), df)

    @pytest.mark.parametrize("encoding", ["utf-16", "utf-16-le", "utf-16-be"])
    def test_to_csv_utf16_encoding(self, encoding, temp_file):
        # GH#10755
        df = pd.DataFrame({"col": ["abc", "déf", "日本語"]})
        df.to_csv(temp_file, encoding=encoding)
        result = pd.read_csv(temp_file, index_col=0, encoding=encoding)
        tm.assert_frame_equal(result, df)

    def test_to_csv_quotechar(self, temp_file):
        df = pd.DataFrame({"col": [1, 2]})
        expected = """\
"","col"
"0","1"
"1","2"
"""

        df.to_csv(temp_file, quoting=1)  # 1=QUOTE_ALL
        with open(temp_file, encoding="utf-8") as f:
            assert f.read() == expected

        expected = """\
$$,$col$
$0$,$1$
$1$,$2$
"""

        df.to_csv(temp_file, quoting=1, quotechar="$")
        with open(temp_file, encoding="utf-8") as f:
            assert f.read() == expected

        with pytest.raises(TypeError, match="quotechar"):
            df.to_csv(temp_file, quoting=1, quotechar=None)

    def test_to_csv_doublequote(self, temp_file):
        df = pd.DataFrame({"col": ['a"a', '"bb"']})
        expected = '''\
"","col"
"0","a""a"
"1","""bb"""
'''

        df.to_csv(temp_file, quoting=1, doublequote=True)  # QUOTE_ALL
        with open(temp_file, encoding="utf-8") as f:
            assert f.read() == expected

        with pytest.raises(csv.Error, match="escapechar"):
            df.to_csv(temp_file, doublequote=False)  # no escapechar set

    def test_to_csv_escapechar(self, temp_file):
        df = pd.DataFrame({"col": ['a"a', '"bb"']})
        expected = """\
"","col"
"0","a\\"a"
"1","\\"bb\\""
"""

        df.to_csv(temp_file, quoting=1, doublequote=False, escapechar="\\")
        with open(temp_file, encoding="utf-8") as f:
            assert f.read() == expected

        df = pd.DataFrame({"col": ["a,a", ",bb,"]})
        expected = """\
,col
0,a\\,a
1,\\,bb\\,
"""

        df.to_csv(temp_file, quoting=3, escapechar="\\")  # QUOTE_NONE
        with open(temp_file, encoding="utf-8") as f:
            assert f.read() == expected

    def test_csv_to_string(self):
        df = pd.DataFrame({"col": [1, 2]})
        expected_rows = [",col", "0,1", "1,2"]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv() == expected

    def test_to_csv_decimal(self):
        # see gh-781
        df = pd.DataFrame({"col1": [1], "col2": ["a"], "col3": [10.1]})

        expected_rows = [",col1,col2,col3", "0,1,a,10.1"]
        expected_default = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv() == expected_default

        expected_rows = [";col1;col2;col3", "0;1;a;10,1"]
        expected_european_excel = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv(decimal=",", sep=";") == expected_european_excel

        expected_rows = [",col1,col2,col3", "0,1,a,10.10"]
        expected_float_format_default = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv(float_format="%.2f") == expected_float_format_default

        expected_rows = [";col1;col2;col3", "0;1;a;10,10"]
        expected_float_format = tm.convert_rows_list_to_csv_str(expected_rows)
        assert (
            df.to_csv(decimal=",", sep=";", float_format="%.2f")
            == expected_float_format
        )

        # see gh-11553: testing if decimal is taken into account for '0.0'
        df = pd.DataFrame({"a": [0, 1.1], "b": [2.2, 3.3], "c": 1})

        expected_rows = ["a,b,c", "0^0,2^2,1", "1^1,3^3,1"]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv(index=False, decimal="^") == expected

        # same but for an index
        assert df.set_index("a").to_csv(decimal="^") == expected

        # same for a multi-index
        assert df.set_index(["a", "b"]).to_csv(decimal="^") == expected

    def test_to_csv_float_format(self):
        # testing if float_format is taken into account for the index
        # GH 11553
        df = pd.DataFrame({"a": [0, 1], "b": [2.2, 3.3], "c": 1})

        expected_rows = ["a,b,c", "0,2.20,1", "1,3.30,1"]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.set_index("a").to_csv(float_format="%.2f") == expected

        # same for a multi-index
        assert df.set_index(["a", "b"]).to_csv(float_format="%.2f") == expected

    def test_to_csv_na_rep(self):
        # see gh-11553
        #
        # Testing if NaN values are correctly represented in the index.
        df = pd.DataFrame({"a": [0, np.nan], "b": [0, 1], "c": [2, 3]})
        expected_rows = ["a,b,c", "0.0,0,2", "_,1,3"]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)

        assert df.set_index("a").to_csv(na_rep="_") == expected
        assert df.set_index(["a", "b"]).to_csv(na_rep="_") == expected

        # now with an index containing only NaNs
        df = pd.DataFrame({"a": np.nan, "b": [0, 1], "c": [2, 3]})
        expected_rows = ["a,b,c", "_,0,2", "_,1,3"]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)

        assert df.set_index("a").to_csv(na_rep="_") == expected
        assert df.set_index(["a", "b"]).to_csv(na_rep="_") == expected

        # check if na_rep parameter does not break anything when no NaN
        df = pd.DataFrame({"a": 0, "b": [0, 1], "c": [2, 3]})
        expected_rows = ["a,b,c", "0,0,2", "0,1,3"]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)

        assert df.set_index("a").to_csv(na_rep="_") == expected
        assert df.set_index(["a", "b"]).to_csv(na_rep="_") == expected

        csv = pd.Series(["a", pd.NA, "c"]).to_csv(na_rep="ZZZZZ")
        expected = tm.convert_rows_list_to_csv_str([",0", "0,a", "1,ZZZZZ", "2,c"])
        assert expected == csv

    def test_to_csv_na_rep_nullable_string(self, nullable_string_dtype):
        # GH 29975
        # Make sure full na_rep shows up when a dtype is provided
        expected = tm.convert_rows_list_to_csv_str([",0", "0,a", "1,ZZZZZ", "2,c"])
        csv = pd.Series(["a", pd.NA, "c"], dtype=nullable_string_dtype).to_csv(
            na_rep="ZZZZZ"
        )
        assert expected == csv

    def test_to_csv_date_format(self):
        # GH 10209
        df_sec = pd.DataFrame({"A": pd.date_range("20130101", periods=5, freq="s")})
        df_day = pd.DataFrame({"A": pd.date_range("20130101", periods=5, freq="D")})

        expected_rows = [
            ",A",
            "0,2013-01-01 00:00:00",
            "1,2013-01-01 00:00:01",
            "2,2013-01-01 00:00:02",
            "3,2013-01-01 00:00:03",
            "4,2013-01-01 00:00:04",
        ]
        expected_default_sec = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df_sec.to_csv() == expected_default_sec

        expected_rows = [
            ",A",
            "0,2013-01-01 00:00:00",
            "1,2013-01-02 00:00:00",
            "2,2013-01-03 00:00:00",
            "3,2013-01-04 00:00:00",
            "4,2013-01-05 00:00:00",
        ]
        expected_ymdhms_day = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df_day.to_csv(date_format="%Y-%m-%d %H:%M:%S") == expected_ymdhms_day

        expected_rows = [
            ",A",
            "0,2013-01-01",
            "1,2013-01-01",
            "2,2013-01-01",
            "3,2013-01-01",
            "4,2013-01-01",
        ]
        expected_ymd_sec = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df_sec.to_csv(date_format="%Y-%m-%d") == expected_ymd_sec

        expected_rows = [
            ",A",
            "0,2013-01-01",
            "1,2013-01-02",
            "2,2013-01-03",
            "3,2013-01-04",
            "4,2013-01-05",
        ]
        expected_default_day = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df_day.to_csv() == expected_default_day
        assert df_day.to_csv(date_format="%Y-%m-%d") == expected_default_day

        # see gh-7791
        #
        # Testing if date_format parameter is taken into account
        # for multi-indexed DataFrames.
        df_sec["B"] = 0
        df_sec["C"] = 1

        expected_rows = ["A,B,C", "2013-01-01,0,1.0"]
        expected_ymd_sec = tm.convert_rows_list_to_csv_str(expected_rows)

        df_sec_grouped = df_sec.groupby([pd.Grouper(key="A", freq="1h"), "B"])
        assert df_sec_grouped.mean().to_csv(date_format="%Y-%m-%d") == expected_ymd_sec

    def test_to_csv_date_format_np_str(self):
        # GH#72491
        df = pd.DataFrame(
            {
                "A": pd.date_range("20130101", periods=2, freq="D"),
                "B": pd.period_range("20130101", periods=2, freq="D"),
            }
        )
        result = df.to_csv(date_format=np.str_("%Y/%m/%d"))
        assert result == df.to_csv(date_format="%Y/%m/%d")

    def test_to_csv_different_datetime_formats(self):
        # GH#21734
        df = pd.DataFrame(
            {
                "date": pd.to_datetime("1970-01-01"),
                "datetime": pd.date_range("1970-01-01", periods=2, freq="h"),
            }
        )
        expected_rows = [
            "date,datetime",
            "1970-01-01,1970-01-01 00:00:00",
            "1970-01-01,1970-01-01 01:00:00",
        ]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv(index=False) == expected

    def test_to_csv_formatted_datetime_index_with_nat_and_timezone(self):
        index = pd.to_datetime(
            ["2023-11-05T05:30:00Z", "2023-11-05T06:30:00Z", None], utc=True
        ).tz_convert("America/New_York")
        df = pd.DataFrame({"a": [1, 2, 3]}, index=index)
        expected_rows = [
            ",a",
            "2023-11-05 01:30:00,1",
            "2023-11-05 01:30:00,2",
            ",3",
        ]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv(date_format="%Y-%m-%d %H:%M:%S") == expected

    def test_to_csv_formatted_datetime_index_seconds_unit(self):
        index = pd.date_range("2023-01-02", periods=2, freq="D").as_unit("s")
        df = pd.DataFrame({"a": [1, 2]}, index=index)
        expected_rows = [",a", "02/01/2023,1", "03/01/2023,2"]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv(date_format="%d/%m/%Y") == expected

    def test_to_csv_formatted_datetime_index_early_year(self):
        dates = np.array(["0001-02-03T04:05:06", "NaT"], dtype="datetime64[s]")
        index = pd.DatetimeIndex(dates)
        df = pd.DataFrame({"a": [1, 2]}, index=index)
        expected_rows = [",a", f"{index[0].strftime('%Y%m%d')},1", ",2"]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv(date_format="%Y%m%d") == expected

    def test_to_csv_period_columns(self):
        # GH#55426 - exercise the column path for PeriodArray
        df = pd.DataFrame(
            {
                "a": pd.period_range("2020-01-01", periods=2, freq="D"),
                "b": pd.period_range("2020-03-01", periods=2, freq="D"),
            }
        )
        expected_rows = [
            "a,b",
            "2020-01-01,2020-03-01",
            "2020-01-02,2020-03-02",
        ]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv(index=False) == expected

    def test_to_csv_period_columns_date_format(self):
        # GH#51621 - date_format is honored for a PeriodArray column, not just
        # a PeriodIndex
        df = pd.DataFrame({"a": pd.period_range("2000-01-01", periods=2, freq="h")})
        expected_rows = [
            ",a",
            "0,2000-01-01___00:00:00",
            "1,2000-01-01___01:00:00",
        ]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv(date_format="%Y-%m-%d___%H:%M:%S") == expected

    def test_to_csv_date_format_object_dtype(self):
        # GH#27306 date_format applies to datetimes in object-dtype column
        # labels, index, and values
        ts = pd.Timestamp("2019-07-09")
        per = pd.Period("2019-07", freq="M")
        index = pd.Index([ts, "a", pd.NaT], dtype=object)
        df = pd.DataFrame(
            {ts: [1, 2, 3], "b": pd.array([per, ts, pd.NaT], dtype=object)},
            index=index,
        )
        expected_rows = [
            ",2019-07-09,b",
            "2019-07-09,1,2019-07-31",
            "a,2,2019-07-09",
            "NA,3,NA",
        ]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv(date_format="%Y-%m-%d", na_rep="NA") == expected

    def test_to_csv_interval_columns(self):
        # GH#55426 - exercise the column path for IntervalArray
        df = pd.DataFrame(
            {
                "a": pd.arrays.IntervalArray.from_breaks([0, 1, 2]),
                "b": pd.arrays.IntervalArray.from_breaks([3, 4, 5]),
            }
        )
        expected_rows = [
            "a,b",
            '"(0, 1]","(3, 4]"',
            '"(1, 2]","(4, 5]"',
        ]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert df.to_csv(index=False) == expected

    def test_to_csv_date_format_in_categorical(self):
        # GH#40754
        ser = pd.Series(pd.to_datetime(["2021-03-27", pd.NaT], format="%Y-%m-%d"))
        ser = ser.astype("category")
        expected = tm.convert_rows_list_to_csv_str(["0", "2021-03-27", '""'])
        assert ser.to_csv(index=False) == expected

        ser = pd.Series(
            pd.date_range(
                start="2021-03-27", freq="D", periods=1, tz="Europe/Berlin"
            ).append(pd.DatetimeIndex([pd.NaT]))
        )
        ser = ser.astype("category")
        assert ser.to_csv(index=False, date_format="%Y-%m-%d") == expected

    def test_to_csv_float_ea_float_format(self):
        # GH#45991
        df = pd.DataFrame({"a": [1.1, 2.02, pd.NA, 6.000006], "b": "c"})
        df["a"] = df["a"].astype("Float64")
        result = df.to_csv(index=False, float_format="%.5f")
        expected = tm.convert_rows_list_to_csv_str(
            ["a,b", "1.10000,c", "2.02000,c", ",c", "6.00001,c"]
        )
        assert result == expected

    def test_to_csv_float_ea_no_float_format(self):
        # GH#45991
        df = pd.DataFrame({"a": [1.1, 2.02, pd.NA, 6.000006], "b": "c"})
        df["a"] = df["a"].astype("Float64")
        result = df.to_csv(index=False)
        expected = tm.convert_rows_list_to_csv_str(
            ["a,b", "1.1,c", "2.02,c", ",c", "6.000006,c"]
        )
        assert result == expected

    def test_to_csv_float_ea_nan_distinguish(self, using_nan_is_na):
        # GH#61617, GH#65227 - to_csv should not crash when FloatingArray
        # contains unmasked NaN (with distinguish_nan_and_na=True)
        df = pd.DataFrame(
            {"a": pd.array([np.nan, pd.NA, 3.0], dtype="Float64"), "b": "c"}
        )
        result = df.to_csv(index=False)
        if using_nan_is_na:
            expected = tm.convert_rows_list_to_csv_str(["a,b", ",c", ",c", "3.0,c"])
        else:
            expected = tm.convert_rows_list_to_csv_str(["a,b", "nan,c", ",c", "3.0,c"])
        assert result == expected

    def test_to_csv_float_ea_nan_distinguish_series(self, using_nan_is_na):
        # GH#65227 - Series.to_csv with FloatingArray containing both NaN and NA
        ser = pd.Series((1, pd.NA, 0), index=["a", "b", "c"], dtype="Float64", name="x")
        ser = ser / ser
        result = ser.to_csv()
        if using_nan_is_na:
            expected = tm.convert_rows_list_to_csv_str([",x", "a,1.0", "b,", "c,"])
        else:
            expected = tm.convert_rows_list_to_csv_str([",x", "a,1.0", "b,", "c,nan"])
        assert result == expected

    def test_to_csv_2d_float_ea(self):
        # GH#64634 - get_values_for_csv on a 2D float ExtensionArray should not fail.
        data = np.array([1.0, np.nan, 3.0, 4.0])
        mask = np.array([False, True, False, False])
        arr2d = FloatingArray(data, mask).reshape(2, 2)

        result = get_values_for_csv(
            arr2d,
            date_format=None,
            na_rep="NA",
            float_format=None,
            decimal=".",
        )
        expected = np.array([["1.0", "NA"], ["3.0", "4.0"]], dtype=object)
        tm.assert_numpy_array_equal(result, expected)

    @pytest.mark.parametrize(
        "dtype",
        [
            "float16",
            "float32",
            "Float32",
            pytest.param("float32[pyarrow]", marks=td.skip_if_no("pyarrow")),
        ],
    )
    @pytest.mark.parametrize(
        "quoting, expected_rows",
        [
            (csv.QUOTE_NONNUMERIC, ['"a","b"', "8.57,0.5", '"",1.5']),
            (csv.QUOTE_ALL, ['"a","b"', '"8.57","0.5"', '"","1.5"']),
        ],
    )
    def test_to_csv_quoting_low_precision_float(self, dtype, quoting, expected_rows):
        # GH#60699 quoting should not write the float64 repr of the values
        df = pd.DataFrame({"a": [8.57, None], "b": [0.5, 1.5]}, dtype=dtype)
        result = df.to_csv(index=False, quoting=quoting)
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert result == expected

    def test_to_csv_multi_index(self):
        # see gh-6618
        df = pd.DataFrame([1], columns=pd.MultiIndex.from_arrays([[1], [2]]))

        exp_rows = [",1", ",2", "0,1"]
        exp = tm.convert_rows_list_to_csv_str(exp_rows)
        assert df.to_csv() == exp

        exp_rows = ["1", "2", "1"]
        exp = tm.convert_rows_list_to_csv_str(exp_rows)
        assert df.to_csv(index=False) == exp

        df = pd.DataFrame(
            [1],
            columns=pd.MultiIndex.from_arrays([[1], [2]]),
            index=pd.MultiIndex.from_arrays([[1], [2]]),
        )

        exp_rows = [",,1", ",,2", "1,2,1"]
        exp = tm.convert_rows_list_to_csv_str(exp_rows)
        assert df.to_csv() == exp

        exp_rows = ["1", "2", "1"]
        exp = tm.convert_rows_list_to_csv_str(exp_rows)
        assert df.to_csv(index=False) == exp

        df = pd.DataFrame([1], columns=pd.MultiIndex.from_arrays([["foo"], ["bar"]]))

        exp_rows = [",foo", ",bar", "0,1"]
        exp = tm.convert_rows_list_to_csv_str(exp_rows)
        assert df.to_csv() == exp

        exp_rows = ["foo", "bar", "1"]
        exp = tm.convert_rows_list_to_csv_str(exp_rows)
        assert df.to_csv(index=False) == exp

    @pytest.mark.parametrize(
        "ind,expected",
        [
            (
                pd.MultiIndex(levels=[[1.0]], codes=[[0]], names=["x"]),
                "x,data\n1.0,1\n",
            ),
            (
                pd.MultiIndex(
                    levels=[[1.0], [2.0]], codes=[[0], [0]], names=["x", "y"]
                ),
                "x,y,data\n1.0,2.0,1\n",
            ),
        ],
    )
    def test_to_csv_single_level_multi_index(self, ind, expected, frame_or_series):
        # see gh-19589
        obj = frame_or_series(pd.Series([1], ind, name="data"))

        result = obj.to_csv(lineterminator="\n", header=True)
        assert result == expected

    def test_to_csv_string_array_ascii(self, temp_file):
        # GH 10813
        str_array = [{"names": ["foo", "bar"]}, {"names": ["baz", "qux"]}]
        df = pd.DataFrame(str_array)
        expected_ascii = """\
,names
0,"['foo', 'bar']"
1,"['baz', 'qux']"
"""
        df.to_csv(temp_file, encoding="ascii")
        with open(temp_file, encoding="utf-8") as f:
            assert f.read() == expected_ascii

    def test_to_csv_string_array_utf8(self, temp_file):
        # GH 10813
        str_array = [{"names": ["foo", "bar"]}, {"names": ["baz", "qux"]}]
        df = pd.DataFrame(str_array)
        expected_utf8 = """\
,names
0,"['foo', 'bar']"
1,"['baz', 'qux']"
"""
        df.to_csv(temp_file, encoding="utf-8")
        with open(temp_file, encoding="utf-8") as f:
            assert f.read() == expected_utf8

    def test_to_csv_roundtrip_with_newline_in_field(self, temp_file):
        # GH#22497 - embedded newlines in field values should survive roundtrip
        df = pd.DataFrame({"A": ["test", "te\nst"]})  # codespell:ignore te
        df.to_csv(temp_file, index=False)
        result = pd.read_csv(temp_file)
        tm.assert_frame_equal(result, df)

    @skip_if_bare_cr_unquoted
    def test_to_csv_roundtrip_with_carriage_return_in_field(self, temp_file):
        # GH#27737 a lone trailing "\r" must not be read back as a line terminator
        df = pd.DataFrame({"a": ["a1\r", "a2"], "b": ["b1", "b2"]})
        df.to_csv(temp_file, index=False)
        result = pd.read_csv(temp_file)
        tm.assert_frame_equal(result, df)

    def test_to_csv_string_with_lf(self, temp_file):
        # GH 20353
        data = {"int": [1, 2, 3], "str_lf": ["abc", "d\nef", "g\nh\n\ni"]}
        df = pd.DataFrame(data)

        # case 1: The default line terminator(=os.linesep)(PR 21406)
        os_linesep = os.linesep.encode("utf-8")
        expected_noarg = (
            b"int,str_lf"
            + os_linesep
            + b"1,abc"
            + os_linesep
            + b'2,"d\nef"'
            + os_linesep
            + b'3,"g\nh\n\ni"'
            + os_linesep
        )
        df.to_csv(temp_file, index=False)
        with open(temp_file, "rb") as f:
            assert f.read() == expected_noarg

        # case 2: LF as line terminator
        expected_lf = b'int,str_lf\n1,abc\n2,"d\nef"\n3,"g\nh\n\ni"\n'
        df.to_csv(temp_file, lineterminator="\n", index=False)
        with open(temp_file, "rb") as f:
            assert f.read() == expected_lf

        # case 3: CRLF as line terminator
        # 'lineterminator' should not change inner element
        expected_crlf = b'int,str_lf\r\n1,abc\r\n2,"d\nef"\r\n3,"g\nh\n\ni"\r\n'
        df.to_csv(temp_file, lineterminator="\r\n", index=False)
        with open(temp_file, "rb") as f:
            assert f.read() == expected_crlf

    @skip_if_bare_cr_unquoted
    def test_to_csv_string_with_cr(self, temp_file):
        # GH#10018 - a bare "\r" must be quoted even though it is not the
        #  lineterminator, or read_csv splits the field across rows
        data = {"int": [1, 2, 3], "str_cr": ["abc", "d\ref", "g\rh\r\ri"]}
        df = pd.DataFrame(data)

        df.to_csv(temp_file, lineterminator="\n", index=False)
        with open(temp_file, "rb") as f:
            assert f.read() == b'int,str_cr\n1,abc\n2,"d\ref"\n3,"g\rh\r\ri"\n'

        df.to_csv(temp_file, index=False)
        tm.assert_frame_equal(pd.read_csv(temp_file), df)

    def test_to_csv_string_with_crlf(self, temp_file):
        # GH 20353
        data = {"int": [1, 2, 3], "str_crlf": ["abc", "d\r\nef", "g\r\nh\r\n\r\ni"]}
        df = pd.DataFrame(data)
        # case 1: The default line terminator(=os.linesep)(PR 21406)
        os_linesep = os.linesep.encode("utf-8")
        expected_noarg = (
            b"int,str_crlf"
            + os_linesep
            + b"1,abc"
            + os_linesep
            + b'2,"d\r\nef"'
            + os_linesep
            + b'3,"g\r\nh\r\n\r\ni"'
            + os_linesep
        )
        df.to_csv(temp_file, index=False)
        with open(temp_file, "rb") as f:
            assert f.read() == expected_noarg

        # case 2: LF as line terminator
        expected_lf = b'int,str_crlf\n1,abc\n2,"d\r\nef"\n3,"g\r\nh\r\n\r\ni"\n'
        df.to_csv(temp_file, lineterminator="\n", index=False)
        with open(temp_file, "rb") as f:
            assert f.read() == expected_lf

        # case 3: CRLF as line terminator
        # 'lineterminator' should not change inner element
        expected_crlf = (
            b'int,str_crlf\r\n1,abc\r\n2,"d\r\nef"\r\n3,"g\r\nh\r\n\r\ni"\r\n'
        )
        df.to_csv(temp_file, lineterminator="\r\n", index=False)
        with open(temp_file, "rb") as f:
            assert f.read() == expected_crlf

    def test_to_csv_stdout_file(self, capsys):
        # GH 21561
        df = pd.DataFrame(
            [["foo", "bar"], ["baz", "qux"]], columns=["name_1", "name_2"]
        )
        expected_rows = [",name_1,name_2", "0,foo,bar", "1,baz,qux"]
        expected_ascii = tm.convert_rows_list_to_csv_str(expected_rows)

        df.to_csv(sys.stdout, encoding="ascii")
        captured = capsys.readouterr()

        assert captured.out == expected_ascii
        assert not sys.stdout.closed

    @pytest.mark.xfail(
        is_platform_windows(),
        reason=(
            "Especially in Windows, file stream should not be passed"
            "to csv writer without newline='' option."
            "(https://docs.python.org/3/library/csv.html#csv.writer)"
        ),
    )
    def test_to_csv_write_to_open_file(self, temp_file):
        # GH 21696
        df = pd.DataFrame({"a": ["x", "y", "z"]})
        expected = """\
manual header
x
y
z
"""
        with open(temp_file, "w", encoding="utf-8") as f:
            f.write("manual header\n")
            df.to_csv(f, header=None, index=None)
        with open(temp_file, encoding="utf-8") as f:
            assert f.read() == expected

    def test_to_csv_write_to_open_file_with_newline_py3(self, temp_file):
        # see gh-21696
        # see gh-20353
        df = pd.DataFrame({"a": ["x", "y", "z"]})
        expected_rows = ["x", "y", "z"]
        expected = "manual header\n" + tm.convert_rows_list_to_csv_str(expected_rows)

        with open(temp_file, "w", newline="", encoding="utf-8") as f:
            f.write("manual header\n")
            df.to_csv(f, header=None, index=None)

        with open(temp_file, "rb") as f:
            assert f.read() == bytes(expected, "utf-8")

    @pytest.mark.parametrize("to_infer", [True, False])
    @pytest.mark.parametrize("read_infer", [True, False])
    def test_to_csv_compression(
        self,
        compression_only,
        read_infer,
        to_infer,
        compression_to_extension,
        temp_file,
    ):
        # see gh-15008
        compression = compression_only

        df = pd.DataFrame({"A": [1]})

        to_compression = "infer" if to_infer else compression
        read_compression = "infer" if read_infer else compression

        path_ext = str(temp_file) + "." + compression_to_extension[compression]
        df.to_csv(path_ext, compression=to_compression)
        result = pd.read_csv(path_ext, index_col=0, compression=read_compression)
        tm.assert_frame_equal(result, df)

    def test_to_csv_compression_dict(self, compression_only, temp_file):
        # GH 26023
        method = compression_only
        df = pd.DataFrame({"ABC": [1]})
        extension = {
            "gzip": "gz",
            "zstd": "zst",
        }.get(method, method)

        path = str(temp_file) + "." + extension
        df.to_csv(path, compression={"method": method})
        read_df = pd.read_csv(path, index_col=0)
        tm.assert_frame_equal(read_df, df)

    def test_to_csv_compression_dict_no_method_raises(self, temp_file):
        # GH 26023
        df = pd.DataFrame({"ABC": [1]})
        compression = {"some_option": True}
        msg = "must have key 'method'"

        with pytest.raises(ValueError, match=msg):
            df.to_csv(temp_file, compression=compression)

    @pytest.mark.parametrize("compression", ["zip", "infer"])
    @pytest.mark.parametrize("archive_name", ["test_to_csv.csv", "test_to_csv.zip"])
    def test_to_csv_zip_arguments(self, compression, archive_name, temp_file):
        # GH 26023
        df = pd.DataFrame({"ABC": [1]})

        path = str(temp_file) + ".zip"
        df.to_csv(
            path, compression={"method": compression, "archive_name": archive_name}
        )
        with ZipFile(path) as zp:
            assert len(zp.filelist) == 1
            archived_file = zp.filelist[0].filename
            assert archived_file == archive_name

    @pytest.mark.parametrize(
        "filename,expected_arcname",
        [
            ("archive.csv", "archive.csv"),
            ("archive.tsv", "archive.tsv"),
            ("archive.csv.zip", "archive.csv"),
            ("archive.tsv.zip", "archive.tsv"),
            ("archive.zip", "archive"),
        ],
    )
    def test_to_csv_zip_infer_name(self, tmp_path, filename, expected_arcname):
        # GH 39465
        df = pd.DataFrame({"ABC": [1]})
        path = tmp_path / filename
        df.to_csv(path, compression="zip")
        with ZipFile(path) as zp:
            assert len(zp.filelist) == 1
            archived_file = zp.filelist[0].filename
            assert archived_file == expected_arcname

    @pytest.mark.parametrize("df_new_type", ["Int64"])
    def test_to_csv_na_rep_long_string(self, df_new_type):
        # see gh-25099
        df = pd.DataFrame({"c": [pd.NA] * 3})
        df = df.astype(df_new_type)
        expected_rows = ["c", "mynull", "mynull", "mynull"]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)

        result = df.to_csv(index=False, na_rep="mynull", encoding="ascii")

        assert expected == result

    def test_to_csv_timedelta_precision(self):
        # GH 6783
        s = pd.Series([1, 1]).astype("timedelta64[ns]")
        buf = io.StringIO()
        s.to_csv(buf)
        result = buf.getvalue()
        expected_rows = [
            ",0",
            "0,0 days 00:00:00.000000001",
            "1,0 days 00:00:00.000000001",
        ]
        expected = tm.convert_rows_list_to_csv_str(expected_rows)
        assert result == expected

    def test_na_rep_truncated(self):
        # https://github.com/pandas-dev/pandas/issues/31447
        result = pd.Series(range(8, 12)).to_csv(na_rep="-")
        expected = tm.convert_rows_list_to_csv_str([",0", "0,8", "1,9", "2,10", "3,11"])
        assert result == expected

        result = pd.Series([True, False]).to_csv(na_rep="nan")
        expected = tm.convert_rows_list_to_csv_str([",0", "0,True", "1,False"])
        assert result == expected

        result = pd.Series([1.1, 2.2]).to_csv(na_rep=".")
        expected = tm.convert_rows_list_to_csv_str([",0", "0,1.1", "1,2.2"])
        assert result == expected

    @pytest.mark.parametrize("errors", ["surrogatepass", "ignore", "replace"])
    def test_to_csv_errors(self, errors, temp_file):
        # GH 22610
        data = ["\ud800foo"]
        ser = pd.Series(data, index=pd.Index(data, dtype=object), dtype=object)

        ser.to_csv(temp_file, encoding_errors=errors)
        # No use in reading back the data as it is not the same anymore
        # due to the error handling

    @pytest.mark.parametrize("box", [pd.Series, pd.DataFrame])
    def test_to_csv_errors_deprecated(self, box):
        # GH#72545
        obj = box(["é"])
        msg = f"The 'errors' keyword in {box.__name__}.to_csv is deprecated"
        buf = io.BytesIO()
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            obj.to_csv(buf, encoding="ascii", errors="replace", lineterminator="\n")
        assert buf.getvalue() == b",0\n0,?\n"

        buf2 = io.BytesIO()
        obj.to_csv(
            buf2, encoding="ascii", encoding_errors="replace", lineterminator="\n"
        )
        assert buf2.getvalue() == buf.getvalue()

        with pytest.raises(TypeError, match="Cannot pass both"):
            obj.to_csv(buf, errors="replace", encoding_errors="replace")

    @pytest.mark.parametrize("mode", ["wb", "w"])
    def test_to_csv_binary_handle(self, mode, temp_file):
        """
        Binary file objects should work (if 'mode' contains a 'b') or even without
        it in most cases.

        GH 35058 and GH 19827
        """
        df = pd.DataFrame(
            1.1 * np.arange(120).reshape((30, 4)),
            columns=pd.Index(list("ABCD")),
            index=pd.Index([f"i-{i}" for i in range(30)]),
        )

        with open(temp_file, mode="w+b") as handle:
            df.to_csv(handle, mode=mode)
        tm.assert_frame_equal(df, pd.read_csv(temp_file, index_col=0))

    @pytest.mark.parametrize("mode", ["b", "wb", "ab", "xb", "w+b"])
    @pytest.mark.parametrize("compression", ["infer", "gzip"])
    @pytest.mark.parametrize("box", [pd.DataFrame, pd.Series])
    def test_to_csv_binary_mode_no_path_raises(self, mode, compression, box):
        # GH#44409
        obj = box([1, 2])
        msg = f"mode='{re.escape(mode)}' is not supported when path_or_buf is None"
        with pytest.raises(ValueError, match=msg):
            obj.to_csv(mode=mode, compression=compression)

    @pytest.mark.parametrize("mode", ["wb", "w"])
    def test_to_csv_encoding_binary_handle(self, mode, temp_file):
        """
        Binary file objects should honor a specified encoding.

        GH 23854 and GH 13068 with binary handles
        """
        # example from GH 23854
        content = "a, b, 🐟".encode("utf-8-sig")
        buffer = io.BytesIO(content)
        df = pd.read_csv(buffer, encoding="utf-8-sig")

        buffer = io.BytesIO()
        df.to_csv(buffer, mode=mode, encoding="utf-8-sig", index=False)
        buffer.seek(0)  # tests whether file handle wasn't closed
        assert buffer.getvalue().startswith(content)

        # example from GH 13068
        with open(temp_file, "w+b") as handle:
            pd.DataFrame().to_csv(handle, mode=mode, encoding="utf-8-sig")

            handle.seek(0)
            assert handle.read().startswith(b'\xef\xbb\xbf""')


def test_to_csv_iterative_compression_name(compression, temp_file):
    # GH 38714
    df = pd.DataFrame(
        1.1 * np.arange(120).reshape((30, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.Index([f"i-{i}" for i in range(30)]),
    )
    df.to_csv(temp_file, compression=compression, chunksize=1)
    tm.assert_frame_equal(
        pd.read_csv(temp_file, compression=compression, index_col=0), df
    )


def test_to_csv_iterative_compression_buffer(compression):
    # GH 38714
    df = pd.DataFrame(
        1.1 * np.arange(120).reshape((30, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.Index([f"i-{i}" for i in range(30)]),
    )
    with io.BytesIO() as buffer:
        df.to_csv(buffer, compression=compression, chunksize=1)
        buffer.seek(0)
        tm.assert_frame_equal(
            pd.read_csv(buffer, compression=compression, index_col=0), df
        )
        assert not buffer.closed


def test_new_style_float_format_basic():
    df = pd.DataFrame({"A": [1234.56789, 9876.54321]})
    result = df.to_csv(float_format="{:.2f}", lineterminator="\n")
    expected = ",A\n0,1234.57\n1,9876.54\n"
    assert result == expected


def test_new_style_float_format_thousands():
    df = pd.DataFrame({"A": [1234.56789, 9876.54321]})
    result = df.to_csv(float_format="{:,.2f}", lineterminator="\n")
    expected = ',A\n0,"1,234.57"\n1,"9,876.54"\n'
    assert result == expected


def test_new_style_scientific_format():
    df = pd.DataFrame({"A": [0.000123, 0.000456]})
    result = df.to_csv(float_format="{:.2e}", lineterminator="\n")
    expected = ",A\n0,1.23e-04\n1,4.56e-04\n"
    assert result == expected


def test_new_style_with_nan():
    df = pd.DataFrame({"A": [1.23, np.nan, 4.56]})
    result = df.to_csv(float_format="{:.2f}", na_rep="NA", lineterminator="\n")
    expected = ",A\n0,1.23\n1,NA\n2,4.56\n"
    assert result == expected


def test_new_style_with_mixed_types():
    df = pd.DataFrame({"A": [1.23, 4.56], "B": ["x", "y"]})
    result = df.to_csv(float_format="{:.2f}", lineterminator="\n")
    expected = ",A,B\n0,1.23,x\n1,4.56,y\n"
    assert result == expected


def test_new_style_with_mixed_types_in_column():
    df = pd.DataFrame({"A": [1.23, "text", 4.56]})
    result = df.to_csv(float_format="{:.2f}", lineterminator="\n")
    expected = ",A\n0,1.23\n1,text\n2,4.56\n"
    assert result == expected


def test_invalid_new_style_format_missing_brace():
    df = pd.DataFrame({"A": [1.23]})
    with pytest.raises(ValueError, match="Invalid new-style format string '{:.2f"):
        df.to_csv(float_format="{:.2f")


def test_invalid_new_style_format_specifier():
    df = pd.DataFrame({"A": [1.23]})
    with pytest.raises(ValueError, match="Invalid new-style format string '{:.2z}'"):
        df.to_csv(float_format="{:.2z}")


def test_old_style_format_compatibility():
    df = pd.DataFrame({"A": [1234.56789, 9876.54321]})
    result = df.to_csv(float_format="%.2f", lineterminator="\n")
    expected = ",A\n0,1234.57\n1,9876.54\n"
    assert result == expected


def test_callable_float_format_compatibility():
    df = pd.DataFrame({"A": [1234.56789, 9876.54321]})
    result = df.to_csv(float_format=lambda x: f"{x:,.2f}", lineterminator="\n")
    expected = ',A\n0,"1,234.57"\n1,"9,876.54"\n'
    assert result == expected


def test_no_float_format():
    df = pd.DataFrame({"A": [1.23, 4.56]})
    result = df.to_csv(float_format=None, lineterminator="\n")
    expected = ",A\n0,1.23\n1,4.56\n"
    assert result == expected


def test_large_numbers():
    df = pd.DataFrame({"A": [1e308, 2e308]})
    result = df.to_csv(float_format="{:.2e}", lineterminator="\n")
    expected = ",A\n0,1.00e+308\n1,inf\n"
    assert result == expected


def test_zero_and_negative():
    df = pd.DataFrame({"A": [0.0, -1.23456]})
    result = df.to_csv(float_format="{:+.2f}", lineterminator="\n")
    expected = ",A\n0,+0.00\n1,-1.23\n"
    assert result == expected


def test_unicode_format():
    df = pd.DataFrame({"A": [1.23, 4.56]})
    result = df.to_csv(float_format="{:.2f}€", encoding="utf-8", lineterminator="\n")
    expected = ",A\n0,1.23€\n1,4.56€\n"
    assert result == expected


def test_empty_dataframe():
    df = pd.DataFrame({"A": []})
    result = df.to_csv(float_format="{:.2f}", lineterminator="\n")
    expected = ",A\n"
    assert result == expected


def test_multi_column_float():
    df = pd.DataFrame({"A": [1.23, 4.56], "B": [7.89, 0.12]})
    result = df.to_csv(float_format="{:.2f}", lineterminator="\n")
    expected = ",A,B\n0,1.23,7.89\n1,4.56,0.12\n"
    assert result == expected


def test_invalid_float_format_type():
    df = pd.DataFrame({"A": [1.23]})
    with pytest.raises(ValueError, match="float_format must be a string or callable"):
        df.to_csv(float_format=123)


def test_new_style_with_inf():
    df = pd.DataFrame({"A": [1.23, np.inf, -np.inf]})
    result = df.to_csv(float_format="{:.2f}", na_rep="NA", lineterminator="\n")
    expected = ",A\n0,1.23\n1,inf\n2,-inf\n"
    assert result == expected


def test_new_style_with_precision_edge():
    df = pd.DataFrame({"A": [1.23456789]})
    result = df.to_csv(float_format="{:.10f}", lineterminator="\n")
    expected = ",A\n0,1.2345678900\n"
    assert result == expected


def test_new_style_with_template():
    df = pd.DataFrame({"A": [1234.56789]})
    result = df.to_csv(float_format="Value: {:,.2f}", lineterminator="\n")
    expected = ',A\n0,"Value: 1,234.57"\n'
    assert result == expected


def test_to_csv_null_byte_no_escapechar():
    # GH#47871 a null byte does not require escapechar to be set
    # (was a CPython _csv regression on 3.10, fixed in 3.11)
    df = pd.DataFrame({"A": ["\x00"]})
    result = df.to_csv(index=False, lineterminator="\n")
    assert result == "A\n\x00\n"


def test_to_csv_escapechar_roundtrip_trailing_backslash():
    # GH#33735 a value ending in the escapechar must remain readable: to_csv
    # has to escape the escapechar itself so read_csv can parse it back
    df = pd.DataFrame({0: ['"key":"value"'], 1: ["mno,"], 2: ["abc\\"], 3: ["ijk"]})
    csv = df.to_csv(header=False, index=False, escapechar="\\")
    result = pd.read_csv(io.StringIO(csv), header=None, escapechar="\\")
    assert result.iloc[0].tolist() == df.iloc[0].tolist()


def test_to_csv_categorical_tz_timestamp_with_na_rep():
    # GH#55945 to_csv with na_rep on a categorical tz-aware timestamp column
    # must not raise
    ser = pd.Series(pd.to_datetime(["2023-11-10 12:00:00+00:00"] * 3)).astype(
        "category"
    )
    df = pd.DataFrame({"ct": ser})
    result = df.to_csv(na_rep=r"\N")
    assert "2023-11-10 12:00:00+00:00" in result

    # with an actual NaT the na_rep placeholder must be emitted (the crash
    # fired even with no missing values, so also exercise the substitution path)
    ser_na = pd.Series(pd.to_datetime(["2023-11-10 12:00:00+00:00", None])).astype(
        "category"
    )
    result_na = pd.DataFrame({"ct": ser_na}).to_csv(na_rep=r"\N")
    assert r"\N" in result_na


def test_to_csv_datetime_tz_consistent_format():
    # GH#62111
    df = pd.DataFrame(
        {
            "timestamp": [
                datetime(2025, 8, 14, 12, 34, 56, 0, tzinfo=UTC),
                datetime(2025, 8, 14, 12, 34, 56, 1, tzinfo=UTC),
            ]
        }
    )
    result = df.to_csv(index=False)
    expected_rows = [
        "timestamp",
        "2025-08-14 12:34:56.000000+00:00",
        "2025-08-14 12:34:56.000001+00:00",
    ]
    expected = tm.convert_rows_list_to_csv_str(expected_rows)
    assert result == expected

    df = pd.DataFrame(
        {
            "timestamp": [
                datetime(2025, 8, 14, 12, 34, 56, 0, tzinfo=UTC),
                datetime(2025, 8, 14, 12, 34, 57, 0, tzinfo=UTC),
            ]
        }
    )
    result = df.to_csv(index=False)
    expected_rows = [
        "timestamp",
        "2025-08-14 12:34:56+00:00",
        "2025-08-14 12:34:57+00:00",
    ]
    expected = tm.convert_rows_list_to_csv_str(expected_rows)
    assert result == expected


@pytest.mark.parametrize(
    "first_row, index, kwargs, expected_rows",
    [
        (
            [np.nan, np.nan],
            ["r0", "r1"],
            {},
            [",a,b", ",x,y", ",,", "r0,,", "r1,1.0,2.0"],
        ),
        (
            [np.nan, np.nan],
            pd.MultiIndex.from_tuples([("r", 0), ("r", 1)]),
            {},
            [",,a,b", ",,x,y", ",,,", "r,0,,", "r,1,1.0,2.0"],
        ),
        # missing index value: two of three fields blank
        (
            [np.nan, 0.5],
            [np.nan, 1.0],
            {},
            [",a,b", ",x,y", ",,", ",,0.5", "1.0,1.0,2.0"],
        ),
        (
            [np.nan, np.nan],
            ["r0", "r1"],
            {"index_label": False},
            [",a,b", ",x,y", ",,", "r0,,", "r1,1.0,2.0"],
        ),
    ],
)
@pytest.mark.parametrize("engine", ["c", "python"])
def test_to_csv_mi_columns_blank_first_row_roundtrip(
    first_row, index, kwargs, expected_rows, engine
):
    # GH#21995 the first row was read back as index names and dropped
    columns = pd.MultiIndex.from_tuples([("a", "x"), ("b", "y")])
    df = pd.DataFrame([first_row, [1.0, 2.0]], index=index, columns=columns)

    result = df.to_csv(**kwargs)
    assert result == tm.convert_rows_list_to_csv_str(expected_rows)

    index_col = list(range(df.index.nlevels))
    roundtrip = pd.read_csv(
        io.StringIO(result), header=[0, 1], index_col=index_col, engine=engine
    )
    tm.assert_frame_equal(roundtrip, df, check_index_type=False)


def test_to_csv_mi_columns_empty_frame():
    # GH#21995 no first row to check for the index line
    df = pd.DataFrame(columns=pd.MultiIndex.from_tuples([("a", "x"), ("b", "y")]))
    assert df.to_csv() == tm.convert_rows_list_to_csv_str([",a,b", ",x,y"])


@pytest.mark.parametrize("box", [list, np.array, pd.Index, pd.Series])
def test_to_csv_columns_listlike(box):
    # GH#72199
    df = pd.DataFrame([[1, 2, 3]], columns=[0.5, 1.5, np.nan])
    result = df.to_csv(columns=box([0.5, np.nan]))
    assert result == tm.convert_rows_list_to_csv_str([",0.5,", "0,1,3"])


def test_to_csv_columns_datetimeindex_date_format():
    # GH#72199 formatted labels are partial-date keys that matched the wrong column
    dti = pd.date_range("2020", periods=3)
    df = pd.DataFrame([[1, 2, 3]], columns=dti)
    result = df.to_csv(columns=dti[:2], date_format="%Y-%m")
    assert result == tm.convert_rows_list_to_csv_str([",2020-01,2020-01", "0,1,2"])


_ISO = {"format": "ISO8601"}


def _dti(values, unit="ns"):
    return pd.to_datetime(values, **_ISO).as_unit(unit)


_DATES_AND_TIME = ["2016-01-01", "2016-01-02", "2016-01-02 00:01"]


@pytest.mark.parametrize("chunksize", [1, 2])
@pytest.mark.parametrize(
    "values, expected",
    [
        pytest.param(  # issue example: dates-only chunks
            _dti(_DATES_AND_TIME),
            ["2016-01-01 00:00:00", "2016-01-02 00:00:00", "2016-01-02 00:01:00"],
            id="dt64-dates-only-chunk",
        ),
        pytest.param(
            _dti(_DATES_AND_TIME, "s"),
            ["2016-01-01 00:00:00", "2016-01-02 00:00:00", "2016-01-02 00:01:00"],
            id="dt64-s-dates-only-chunk",
        ),
        pytest.param(  # a chunk holding only NaT
            _dti([None, "2016-01-01", "2016-01-01 00:00:00.5"], "ms"),
            ["", "2016-01-01 00:00:00.000", "2016-01-01 00:00:00.500"],
            id="dt64-nat-chunk",
        ),
        pytest.param(_dti([None, None, None]), ["", "", ""], id="dt64-all-nat"),
        pytest.param(
            _dti([None, None, None]).tz_localize("UTC"),
            ["", "", ""],
            id="dt64tz-all-nat",
        ),
        pytest.param(
            _dti(
                ["2016-01-01", "2016-01-01 00:00:01", "2016-01-01 00:00:01.000002"],
                "us",
            ),
            [
                "2016-01-01 00:00:00.000000",
                "2016-01-01 00:00:01.000000",
                "2016-01-01 00:00:01.000002",
            ],
            id="dt64-us",
        ),
        pytest.param(
            _dti(
                ["2016-01-01", "2016-01-01 00:00:01", "2016-01-01 00:00:01.000000003"]
            ),
            [
                "2016-01-01 00:00:00.000000000",
                "2016-01-01 00:00:01.000000000",
                "2016-01-01 00:00:01.000000003",
            ],
            id="dt64-ns",
        ),
        pytest.param(  # fallback: no explicit format for milliseconds
            _dti(
                ["2016-01-01", "2016-01-01 00:00:01", "2016-01-01 00:00:01.004"], "ms"
            ),
            [
                "2016-01-01 00:00:00.000",
                "2016-01-01 00:00:01.000",
                "2016-01-01 00:00:01.004",
            ],
            id="dt64-ms",
        ),
        pytest.param(  # fallback: tz-aware with sub-second values
            _dti(
                ["2016-01-01", "2016-01-01 00:00:01", "2016-01-01 00:00:01.004"], "ms"
            ).tz_localize("UTC"),
            [
                "2016-01-01 00:00:00.000+00:00",
                "2016-01-01 00:00:01.000+00:00",
                "2016-01-01 00:00:01.004+00:00",
            ],
            id="dt64tz-ms",
        ),
        pytest.param(  # tz-aware whole seconds: already consistent, must stay so
            _dti(_DATES_AND_TIME).tz_localize("UTC"),
            [
                "2016-01-01 00:00:00+00:00",
                "2016-01-02 00:00:00+00:00",
                "2016-01-02 00:01:00+00:00",
            ],
            id="dt64tz-seconds",
        ),
        pytest.param(  # across a DST transition, offsets -05:00 then -04:00
            _dti(
                ["2016-03-12", "2016-03-13 01:59:59", "2016-03-13 03:00:00.5"], "ms"
            ).tz_localize("America/New_York"),
            [
                "2016-03-12 00:00:00.000-05:00",
                "2016-03-13 01:59:59.000-05:00",
                "2016-03-13 03:00:00.500-04:00",
            ],
            id="dt64tz-dst-ms",
        ),
        pytest.param(
            pd.to_timedelta(["1D", "2D", "2D 00:00:01"]),
            ["1 days 00:00:00", "2 days 00:00:00", "2 days 00:00:01"],
            id="td64-days-long",
        ),
        pytest.param(
            pd.to_timedelta(["1s", "2s", "2.5s"]),
            [
                "0 days 00:00:01.000000",
                "0 days 00:00:02.000000",
                "0 days 00:00:02.500000",
            ],
            id="td64-long-us",
        ),
        pytest.param(
            pd.to_timedelta([None, None, None]), ["", "", ""], id="td64-all-nat"
        ),
    ],
)
def test_to_csv_chunksize_datetimelike_column(values, expected, chunksize):
    # GH#55481 the format is chosen from the whole column, not per chunk
    df = pd.DataFrame({"A": values})
    expected_csv = tm.convert_rows_list_to_csv_str(
        [",A"] + [f"{i},{v}" for i, v in enumerate(expected)]
    )
    assert df.to_csv(chunksize=chunksize) == expected_csv
    assert df.to_csv() == expected_csv


@pytest.mark.parametrize(
    "index, expected",
    [
        pytest.param(
            pd.DatetimeIndex(_dti(_DATES_AND_TIME)),
            ["2016-01-01 00:00:00", "2016-01-02 00:00:00", "2016-01-02 00:01:00"],
            id="DatetimeIndex",
        ),
        pytest.param(
            pd.TimedeltaIndex(pd.to_timedelta(["1D", "2D", "2D 00:00:01"])),
            ["1 days 00:00:00", "2 days 00:00:00", "2 days 00:00:01"],
            id="TimedeltaIndex",
        ),
        pytest.param(
            pd.CategoricalIndex(_dti(_DATES_AND_TIME)),
            ["2016-01-01 00:00:00", "2016-01-02 00:00:00", "2016-01-02 00:01:00"],
            id="CategoricalIndex-dt64",
        ),
    ],
)
def test_to_csv_chunksize_datetimelike_index(index, expected):
    # GH#55481
    df = pd.DataFrame({"x": [1, 2, 3]}, index=index)
    expected_csv = tm.convert_rows_list_to_csv_str(
        [",x"] + [f"{v},{i}" for i, v in enumerate(expected, start=1)]
    )
    assert df.to_csv(chunksize=1) == expected_csv
    assert df.to_csv() == expected_csv


@pytest.mark.parametrize(
    "values, expected",
    [
        pytest.param(
            pd.Categorical(_dti(_DATES_AND_TIME)),
            ["2016-01-01 00:00:00", "2016-01-02 00:00:00", "2016-01-02 00:01:00"],
            id="dt64",
        ),
        pytest.param(
            pd.Categorical(pd.to_timedelta(["1D", "2D", "2D 00:00:01"])),
            ["1 days 00:00:00", "2 days 00:00:00", "2 days 00:00:01"],
            id="td64",
        ),
    ],
)
def test_to_csv_chunksize_categorical_datetimelike(values, expected):
    # GH#55481
    df = pd.DataFrame({"A": values})
    expected_csv = tm.convert_rows_list_to_csv_str(
        [",A"] + [f"{i},{v}" for i, v in enumerate(expected)]
    )
    assert df.to_csv(chunksize=1) == expected_csv
    assert df.to_csv() == expected_csv


def test_to_csv_chunksize_timedelta_ignores_date_format():
    # GH#55481 date_format does not apply to timedelta64, so the format must
    #  still come from the whole column
    df = pd.DataFrame(
        {"A": pd.to_timedelta(["1D", "2D", "2D 00:00:01"])},
        index=pd.to_timedelta(["1D", "2D", "2D 00:00:01"]),
    )
    expected = tm.convert_rows_list_to_csv_str(
        [
            ",A",
            "1 days 00:00:00,1 days 00:00:00",
            "2 days 00:00:00,2 days 00:00:00",
            "2 days 00:00:01,2 days 00:00:01",
        ]
    )
    assert df.to_csv(chunksize=1, date_format="%Y") == expected
    assert df.to_csv(date_format="%Y") == expected


def test_to_csv_chunksize_datetime_date_format_unchanged():
    # GH#55481 an explicit date_format is applied as before
    df = pd.DataFrame({"A": _dti(_DATES_AND_TIME)})
    expected = tm.convert_rows_list_to_csv_str(
        [",A", "0,2016-01-01 00", "1,2016-01-02 00", "2,2016-01-02 00"]
    )
    assert df.to_csv(chunksize=1, date_format="%Y-%m-%d %H") == expected
    assert df.to_csv(date_format="%Y-%m-%d %H") == expected


def test_to_csv_chunksize_nat_na_rep():
    # GH#55481
    df = pd.DataFrame({"A": _dti(["2016-01-01", None, "2016-01-02 00:01"])})
    expected = tm.convert_rows_list_to_csv_str(
        [",A", "0,2016-01-01 00:00:00", "1,NA", "2,2016-01-02 00:01:00"]
    )
    assert df.to_csv(chunksize=1, na_rep="NA") == expected
    assert df.to_csv(na_rep="NA") == expected


@pytest.mark.parametrize("label", [np.nan, "a"])
def test_to_csv_chunksize_datetime_column_labels(label):
    # GH#55481 columns are matched by position: NaN and duplicate labels
    dates = pd.date_range("2016-01-01", periods=3)
    df = pd.DataFrame(
        [[d, t] for d, t in zip(dates, _dti(_DATES_AND_TIME), strict=True)],
        columns=[label, label],
    )
    header = "," if label != label else "a"
    expected = tm.convert_rows_list_to_csv_str(
        [
            f",{header},{header}" if header == "a" else ",,",
            "0,2016-01-01,2016-01-01 00:00:00",
            "1,2016-01-02,2016-01-02 00:00:00",
            "2,2016-01-03,2016-01-02 00:01:00",
        ]
    )
    assert df.to_csv(chunksize=1) == expected
    assert df.to_csv() == expected


def test_to_csv_chunksize_mixed_dtypes_number_format():
    # GH#55481 other columns are still formatted with float_format/decimal
    df = pd.DataFrame(
        {
            "f": [1.5, 2.25, 3.0],
            "A": _dti(_DATES_AND_TIME),
            "T": pd.to_timedelta(["1D", "2D", "2D 00:00:01"]),
        }
    )
    expected = tm.convert_rows_list_to_csv_str(
        [
            ",f,A,T",
            '0,"1,50",2016-01-01 00:00:00,1 days 00:00:00',
            '1,"2,25",2016-01-02 00:00:00,2 days 00:00:00',
            '2,"3,00",2016-01-02 00:01:00,2 days 00:00:01',
        ]
    )
    assert df.to_csv(chunksize=1, decimal=",", float_format="%.2f") == expected
    assert df.to_csv(decimal=",", float_format="%.2f") == expected


def test_to_csv_default_chunksize_datetime(monkeypatch):
    # GH#55481 large frames are chunked even without chunksize
    monkeypatch.setattr("pandas.io.formats.csvs._DEFAULT_CHUNKSIZE_CELLS", 1)
    df = pd.DataFrame({"A": _dti(_DATES_AND_TIME)})
    expected = tm.convert_rows_list_to_csv_str(
        [
            ",A",
            "0,2016-01-01 00:00:00",
            "1,2016-01-02 00:00:00",
            "2,2016-01-02 00:01:00",
        ]
    )
    assert df.to_csv() == expected


def test_series_to_csv_chunksize_datetime():
    # GH#55481
    ser = pd.Series(_dti(_DATES_AND_TIME), name="A")
    expected = tm.convert_rows_list_to_csv_str(
        [
            ",A",
            "0,2016-01-01 00:00:00",
            "1,2016-01-02 00:00:00",
            "2,2016-01-02 00:01:00",
        ]
    )
    assert ser.to_csv(chunksize=1) == expected
    assert ser.to_csv() == expected
