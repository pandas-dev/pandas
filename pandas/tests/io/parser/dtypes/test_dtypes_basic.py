"""
Tests dtype specification during parsing
for all of the parsers defined in parsers.py
"""

from collections import defaultdict
from decimal import Decimal
from io import StringIO

import numpy as np
import pytest

from pandas._libs import lib
from pandas.compat.pyarrow import pa_version_under25p0
from pandas.errors import (
    Pandas4Warning,
    ParserWarning,
)

import pandas as pd
import pandas._testing as tm
from pandas.api.types import pandas_dtype
from pandas.core.arrays import IntegerArray

from pandas.io.parsers.base_parser import wrap_object_columns

xfail_pyarrow = pytest.mark.usefixtures("pyarrow_xfail")


@pytest.mark.parametrize("dtype", [str, object])
@pytest.mark.parametrize("check_orig", [True, False])
def test_dtype_all_columns(
    all_parsers, dtype, check_orig, using_infer_string, temp_file, request
):
    # see gh-3795, gh-6607
    parser = all_parsers

    if (
        parser.engine == "pyarrow"
        and dtype is object
        and not check_orig
        and pa_version_under25p0
    ):
        # GH#58260 without pyarrow>=25.0 (ConvertOptions.default_column_type)
        # the pyarrow engine cannot disable type inference, so a scalar
        # object dtype yields the inferred (e.g. float) values rather than the
        # raw strings the other engines preserve
        request.applymarker(
            pytest.mark.xfail(reason="Cannot disable type-inference for pyarrow engine")
        )

    df = pd.DataFrame(
        np.random.default_rng(2).random((5, 2)).round(4),
        columns=list("AB"),
        index=["1A", "1B", "1C", "1D", "1E"],
    )

    df.to_csv(temp_file)

    result = parser.read_csv(temp_file, dtype=dtype, index_col=0)

    if check_orig:
        expected = df.copy()
        result = result.astype(float)
    elif using_infer_string and dtype is str:
        expected = df.astype(str)
    else:
        expected = df.astype(str).astype(object)

    tm.assert_frame_equal(result, expected)


@pytest.mark.usefixtures("pyarrow_xfail")
def test_dtype_per_column(all_parsers):
    parser = all_parsers
    data = """\
one,two
1,2.5
2,3.5
3,4.5
4,5.5"""
    expected = pd.DataFrame(
        [[1, "2.5"], [2, "3.5"], [3, "4.5"], [4, "5.5"]], columns=["one", "two"]
    )
    expected["one"] = expected["one"].astype(np.float64)

    result = parser.read_csv(StringIO(data), dtype={"one": np.float64, 1: str})
    tm.assert_frame_equal(result, expected)


def test_invalid_dtype_per_column(all_parsers):
    parser = all_parsers
    data = """\
one,two
1,2.5
2,3.5
3,4.5
4,5.5"""

    with pytest.raises(TypeError, match="data type [\"']foo[\"'] not understood"):
        parser.read_csv(StringIO(data), dtype={"one": "foo", 1: "int"})


def test_raise_on_passed_int_dtype_with_nas(all_parsers):
    # see gh-2631
    parser = all_parsers
    data = """YEAR, DOY, a
2001,106380451,10
2001,,11
2001,106380451,67"""

    if parser.engine == "c":
        msg = "Integer column has NA values"
    elif parser.engine == "pyarrow":
        msg = "The 'skipinitialspace' option is not supported with the 'pyarrow' engine"
    else:
        msg = "Unable to convert column DOY"

    with pytest.raises(ValueError, match=msg):
        parser.read_csv(StringIO(data), dtype={"DOY": np.int64}, skipinitialspace=True)


def test_dtype_with_converters(all_parsers):
    parser = all_parsers
    data = """a,b
1.1,2.2
1.2,2.3"""

    if parser.engine == "pyarrow":
        msg = "The 'converters' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(
                StringIO(data), dtype={"a": "i8"}, converters={"a": lambda x: str(x)}
            )
        return

    # Dtype spec ignored if converted specified.
    result = parser.read_csv_check_warnings(
        ParserWarning,
        "Both a converter and dtype were specified for column a "
        "- only the converter will be used.",
        StringIO(data),
        dtype={"a": "i8"},
        converters={"a": lambda x: str(x)},
    )
    expected = pd.DataFrame({"a": ["1.1", "1.2"], "b": [2.2, 2.3]})
    tm.assert_frame_equal(result, expected)


def test_numeric_dtype(all_parsers, any_real_numpy_dtype):
    data = "0\n1"
    parser = all_parsers
    expected = pd.DataFrame([0, 1], dtype=any_real_numpy_dtype)

    result = parser.read_csv(StringIO(data), header=None, dtype=any_real_numpy_dtype)
    tm.assert_frame_equal(expected, result, check_column_type=False)


@pytest.mark.parametrize("dtype", ["complex64", "complex128"])
@pytest.mark.parametrize(
    "data",
    ["a\n(1+2j)\n(2+3j)\n(3+4j)\n", "a\n1+2j\n2+3j\n3+4j\n"],
    ids=["parenthesized", "bare"],
)
def test_complex_dtype(all_parsers, data, dtype):
    # GH#9379 round-trip support for complex columns in read_csv
    parser = all_parsers
    expected = pd.DataFrame({"a": [1 + 2j, 2 + 3j, 3 + 4j]}, dtype=dtype)

    result = parser.read_csv(StringIO(data), dtype={"a": dtype})
    tm.assert_frame_equal(result, expected)


def test_complex_dtype_roundtrip(all_parsers, temp_file):
    # GH#9379 read_csv reads back what to_csv writes for complex columns
    parser = all_parsers
    expected = pd.DataFrame({"a": [1 + 2j, 2 + 3j, 3 + 4j]}, dtype="complex128")
    expected.to_csv(temp_file, index=False)

    result = parser.read_csv(temp_file, dtype={"a": "complex128"})
    tm.assert_frame_equal(result, expected)


def test_complex_dtype_with_na(all_parsers):
    # GH#9379 empty cells in complex columns become nan+0j
    parser = all_parsers
    data = "a,b\n(1+2j),1\n,2\n(3+4j),3\n"
    expected = pd.DataFrame(
        {
            "a": np.array([1 + 2j, complex(np.nan, 0), 3 + 4j], dtype="complex128"),
            "b": [1, 2, 3],
        }
    )

    result = parser.read_csv(StringIO(data), dtype={"a": "complex128"})
    tm.assert_frame_equal(result, expected)


@pytest.mark.usefixtures("pyarrow_xfail")
def test_boolean_dtype(all_parsers):
    parser = all_parsers
    data = "\n".join(
        [
            "a",
            "True",
            "TRUE",
            "true",
            "1",
            "1.0",
            "False",
            "FALSE",
            "false",
            "0",
            "0.0",
            "NaN",
            "nan",
            "NA",
            "null",
            "NULL",
        ]
    )

    result = parser.read_csv(StringIO(data), dtype="boolean")
    expected = pd.DataFrame(
        {
            "a": pd.array(
                [
                    True,
                    True,
                    True,
                    True,
                    True,
                    False,
                    False,
                    False,
                    False,
                    False,
                    None,
                    None,
                    None,
                    None,
                    None,
                ],
                dtype="boolean",
            )
        }
    )

    tm.assert_frame_equal(result, expected)


def test_delimiter_with_usecols_and_parse_dates(all_parsers, request):
    # GH#35873
    if all_parsers.engine == "pyarrow":
        reason = "usecols labels together with names raise ArrowKeyError"
        request.applymarker(pytest.mark.xfail(reason=reason))
    result = all_parsers.read_csv(
        StringIO('"dump","-9,1","-9,1",20101010'),
        engine="python",
        names=["col", "col1", "col2", "col3"],
        usecols=["col1", "col2", "col3"],
        parse_dates=["col3"],
        decimal=",",
    )
    expected = pd.DataFrame(
        {"col1": [-9.1], "col2": [-9.1], "col3": [pd.Timestamp("2010-10-10")]}
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("thousands", ["_", None])
def test_decimal_and_exponential(
    request, python_parser_only, numeric_decimal, thousands
):
    # GH#31920
    decimal_number_check(request, python_parser_only, numeric_decimal, thousands, None)


@pytest.mark.parametrize("thousands", ["_", None])
@pytest.mark.parametrize("float_precision", [None, "legacy", "high", "round_trip"])
def test_1000_sep_decimal_float_precision(
    request, c_parser_only, numeric_decimal, float_precision, thousands
):
    # test decimal and thousand sep handling in across 'float_precision'
    # parsers
    decimal_number_check(
        request, c_parser_only, numeric_decimal, thousands, float_precision
    )
    text, value = numeric_decimal
    text = " " + text + " "
    if isinstance(value, str):  # the negative cases (parse as text)
        value = " " + value + " "
    decimal_number_check(
        request, c_parser_only, (text, value), thousands, float_precision
    )


def decimal_number_check(request, parser, numeric_decimal, thousands, float_precision):
    # GH#31920
    value = numeric_decimal[0]
    if thousands is None and value in ("1_,", "1_234,56", "1_234,56e0"):
        request.applymarker(
            pytest.mark.xfail(reason=f"thousands={thousands} and sep is in {value}")
        )
    warn = Pandas4Warning if float_precision is not None else None
    with tm.assert_produces_warning(
        warn, match="float_precision", check_stacklevel=False
    ):
        df = parser.read_csv(
            StringIO(value),
            float_precision=float_precision,
            sep="|",
            thousands=thousands,
            decimal=",",
            header=None,
        )
    val = df.iloc[0, 0]
    assert val == numeric_decimal[1]


@pytest.mark.parametrize("float_precision", [None, "legacy", "high", "round_trip"])
def test_skip_whitespace(c_parser_only, float_precision):
    DATA = """id\tnum\t
1\t1.2 \t
1\t 2.1\t
2\t 1\t
2\t 1.2 \t
"""
    warn = Pandas4Warning if float_precision is not None else None
    with tm.assert_produces_warning(
        warn, match="float_precision", check_stacklevel=False
    ):
        df = c_parser_only.read_csv(
            StringIO(DATA),
            float_precision=float_precision,
            sep="\t",
            header=0,
            dtype={1: np.float64},
        )
    tm.assert_series_equal(df.iloc[:, 1], pd.Series([1.2, 2.1, 1.0, 1.2], name="num"))


@pytest.mark.usefixtures("pyarrow_xfail")
def test_true_values_cast_to_bool(all_parsers):
    # GH#34655
    text = """a,b
yes,xxx
no,yyy
1,zzz
0,aaa
    """
    parser = all_parsers
    result = parser.read_csv(
        StringIO(text),
        true_values=["yes"],
        false_values=["no"],
        dtype={"a": "boolean"},
    )
    expected = pd.DataFrame(
        {"a": [True, False, True, False], "b": ["xxx", "yyy", "zzz", "aaa"]}
    )
    expected["a"] = expected["a"].astype("boolean")
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtypes, exp_value", [({}, "1"), ({"a.1": "int64"}, 1)])
def test_dtype_mangle_dup_cols(all_parsers, dtypes, exp_value):
    # GH#35211
    parser = all_parsers
    data = """a,a\n1,1"""
    dtype_dict = {"a": str, **dtypes}
    # GH#42462
    dtype_dict_copy = dtype_dict.copy()
    result = parser.read_csv(StringIO(data), dtype=dtype_dict)
    expected = pd.DataFrame({"a": ["1"], "a.1": [exp_value]})
    assert dtype_dict == dtype_dict_copy, "dtype dict changed"
    tm.assert_frame_equal(result, expected)


def test_dtype_mangle_dup_cols_single_dtype(all_parsers):
    # GH#42022
    parser = all_parsers
    data = """a,a\n1,1"""
    result = parser.read_csv(StringIO(data), dtype=str)
    expected = pd.DataFrame({"a": ["1"], "a.1": ["1"]})
    tm.assert_frame_equal(result, expected)


def test_dtype_multi_index(all_parsers):
    # GH 42446
    parser = all_parsers
    data = "A,B,B\nX,Y,Z\n1,2,3"

    if parser.engine == "pyarrow":
        with pytest.raises(ValueError, match="does not support a list of integers"):
            parser.read_csv(
                StringIO(data),
                header=list(range(2)),
                dtype={
                    ("A", "X"): np.int32,
                    ("B", "Y"): np.int32,
                    ("B", "Z"): np.float32,
                },
            )
        return

    result = parser.read_csv(
        StringIO(data),
        header=list(range(2)),
        dtype={
            ("A", "X"): np.int32,
            ("B", "Y"): np.int32,
            ("B", "Z"): np.float32,
        },
    )

    expected = pd.DataFrame(
        {
            ("A", "X"): np.int32([1]),
            ("B", "Y"): np.int32([2]),
            ("B", "Z"): np.float32([3]),
        }
    )

    tm.assert_frame_equal(result, expected)


def test_nullable_int_dtype(all_parsers, any_int_ea_dtype):
    # GH 25472
    parser = all_parsers
    dtype = any_int_ea_dtype

    data = """a,b,c
,3,5
1,,6
2,4,"""
    expected = pd.DataFrame(
        {
            "a": pd.array([pd.NA, 1, 2], dtype=dtype),
            "b": pd.array([3, pd.NA, 4], dtype=dtype),
            "c": pd.array([5, 6, pd.NA], dtype=dtype),
        }
    )
    actual = parser.read_csv(StringIO(data), dtype=dtype)
    tm.assert_frame_equal(actual, expected)


@xfail_pyarrow  # pyarrow engine reads uint64-max via float64 and cannot cast it
def test_nullable_int_dtype_boundary_values(all_parsers):
    # A nullable-integer dtype whose boundary value coincides with the C
    # parser's internal NA sentinel (int64 min / uint64 max) must be kept,
    # not silently turned into NA.
    parser = all_parsers
    data = "a,b\n-9223372036854775808,18446744073709551615\n0,0\n"
    result = parser.read_csv(StringIO(data), dtype={"a": "Int64", "b": "UInt64"})
    expected = pd.DataFrame(
        {
            "a": pd.array([-9223372036854775808, 0], dtype="Int64"),
            "b": pd.array([18446744073709551615, 0], dtype="UInt64"),
        }
    )
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # pyarrow engine handles explicit ArrowDtype differently
def test_explicit_arrow_numeric_dtype(all_parsers):
    # Explicitly requesting a pyarrow-backed numeric dtype parses identically to
    # dtype_backend="pyarrow" (e.g. it does not adopt pyarrow's more lenient
    # string casting).
    pytest.importorskip("pyarrow")
    parser = all_parsers
    data = "a,b\n1,2.5\n,\n-3,4\n"
    result = parser.read_csv(
        StringIO(data), dtype={"a": "int64[pyarrow]", "b": "double[pyarrow]"}
    )
    expected = pd.DataFrame(
        {
            "a": pd.array([1, pd.NA, -3], dtype="int64[pyarrow]"),
            "b": pd.array([2.5, pd.NA, 4.0], dtype="double[pyarrow]"),
        }
    )
    tm.assert_frame_equal(result, expected)

    # hex is rejected, matching dtype="int64" (not silently parsed as 31)
    with pytest.raises(ValueError, match="Unable to parse string"):
        parser.read_csv(StringIO("a\n0x1F\n"), dtype={"a": "int64[pyarrow]"})


def test_explicit_arrow_int_dtype_precision_with_na(all_parsers):
    # GH#56135 a missing value must not cost the column its precision
    pytest.importorskip("pyarrow")
    parser = all_parsers
    data = "a\n1582218195625938945\n\n-1582218195625938945\n"
    result = parser.read_csv(
        StringIO(data), dtype={"a": "int64[pyarrow]"}, skip_blank_lines=False
    )
    expected = pd.DataFrame(
        {
            "a": pd.array(
                [1582218195625938945, pd.NA, -1582218195625938945],
                dtype="int64[pyarrow]",
            )
        }
    )
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # pyarrow engine reads the column as float64 first, losing digits
def test_explicit_arrow_decimal_dtype(all_parsers):
    # GH#69838
    pa = pytest.importorskip("pyarrow")
    parser = all_parsers
    dtype = pd.ArrowDtype(pa.decimal128(30, 20))
    data = "a\n1.23456789012345678901\n\n -2.5 \n"
    result = parser.read_csv(StringIO(data), dtype={"a": dtype}, skip_blank_lines=False)
    expected = pd.DataFrame(
        {
            "a": pd.array(
                [Decimal("1.23456789012345678901"), None, Decimal("-2.5")], dtype=dtype
            )
        }
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype", ["float", "double[pyarrow]"])
def test_empty_field_invalid_for_float_dtype(all_parsers, dtype):
    # GH#66834 empty field with keep_default_na=False is not a valid float,
    # for both numpy and pyarrow-backed float dtypes.
    if dtype == "double[pyarrow]":
        pytest.importorskip("pyarrow")

    parser = all_parsers
    data = "id,A\n1,1.5\n2,\n3,2.0\n"

    if parser.engine == "python" and dtype == "float":
        msg = "Unable to convert column A to type float64"
    elif parser.engine == "pyarrow" and dtype == "double[pyarrow]":
        msg = r"Failed to parse string: '' as a scalar of type double"
    elif dtype == "double[pyarrow]":
        msg = r"could not convert string to double"
    else:
        msg = r"could not convert string to float"

    with pytest.raises(ValueError, match=msg):
        parser.read_csv(StringIO(data), dtype={"A": dtype}, keep_default_na=False)


def test_explicit_arrow_temporal_dtype(all_parsers):
    # Non-numeric pyarrow-backed dtypes round-trip through read_csv.
    pytest.importorskip("pyarrow")
    parser = all_parsers
    data = "a,b\n2020-01-01,1\n,2\n2021-06-15,3\n"
    result = parser.read_csv(StringIO(data), dtype={"a": "timestamp[ns][pyarrow]"})
    expected = pd.DataFrame(
        {
            "a": pd.array(
                ["2020-01-01", None, "2021-06-15"], dtype="timestamp[ns][pyarrow]"
            ),
            "b": [1, 2, 3],
        }
    )
    tm.assert_frame_equal(result, expected)


def test_datetimetz_dtype(all_parsers):
    # GH#24542 offsets span a DST change, which parse_dates leaves as strings
    parser = all_parsers
    dtype = pd.DatetimeTZDtype("ns", "America/New_York")
    data = "a,b\n2018-01-01 00:00:00-05:00,1\n,2\n2018-07-01 00:00:00-04:00,3\n"
    result = parser.read_csv(StringIO(data), dtype={"a": dtype})
    expected = pd.DataFrame(
        {
            "a": pd.array(
                ["2018-01-01 00:00:00-05:00", None, "2018-07-01 00:00:00-04:00"],
                dtype=dtype,
            ),
            "b": [1, 2, 3],
        }
    )
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # reads "20180101" as int64, then as epoch nanoseconds
@pytest.mark.parametrize("dtype_name", ["datetimetz", "arrow_timestamp"])
def test_datetime_dtype_index_col(all_parsers, dtype_name):
    # GH#24542
    parser = all_parsers
    if dtype_name == "arrow_timestamp":
        pa = pytest.importorskip("pyarrow")
        dtype = pd.ArrowDtype(pa.timestamp("ns", tz="UTC"))
    else:
        dtype = pd.DatetimeTZDtype("ns", "America/New_York")
    data = "a,b\n20180101,1\n,2\n"
    result = parser.read_csv(StringIO(data), dtype={"a": dtype}, index_col="a")
    expected = pd.DataFrame(
        {"b": [1, 2]},
        index=pd.Index(["2018-01-01", None], dtype=dtype, name="a"),
    )
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # true_values/false_values not supported by the pyarrow engine
def test_nullable_boolean_dtype_with_true_false_values(all_parsers):
    # User-supplied true_values/false_values augment the default token set.
    parser = all_parsers
    data = "a,b\nyes,1\nno,2\nTrue,3\n"
    result = parser.read_csv(
        StringIO(data),
        dtype={"a": "boolean"},
        true_values=["yes"],
        false_values=["no"],
    )
    expected = pd.DataFrame(
        {"a": pd.array([True, False, True], dtype="boolean"), "b": [1, 2, 3]}
    )
    tm.assert_frame_equal(result, expected)


def test_arrow_boolean_dtype_with_true_false_values(all_parsers, request):
    # GH#47534
    pa = pytest.importorskip("pyarrow")
    parser = all_parsers
    if parser.engine == "pyarrow":
        request.applymarker(
            pytest.mark.xfail(
                reason="pyarrow true_values/false_values replace the default spellings",
                raises=pa.ArrowInvalid,
            )
        )
    dtype = pd.ArrowDtype(pa.bool_())
    # "tRuE" is a pyarrow spelling that BooleanDtype does not accept, and the
    #  user's "0" takes precedence over pyarrow's, also in a column ("c") that
    #  pyarrow could parse on its own
    data = "a,b,c\nyes,1,false\nno,2,0\ntRuE,3,false\n,4,false\n0,5,0\n"
    result = parser.read_csv(
        StringIO(data),
        dtype={"a": dtype, "c": dtype},
        true_values=["yes", "0"],
        false_values=["no"],
    )
    expected = pd.DataFrame(
        {
            "a": pd.array([True, False, True, None, True], dtype=dtype),
            "b": [1, 2, 3, 4, 5],
            "c": pd.array([False, True, False, False, True], dtype=dtype),
        }
    )
    tm.assert_frame_equal(result, expected)


def test_arrow_boolean_dtype_true_false_values_precedence(all_parsers, request):
    # GH#47534 same precedence as BooleanDtype: a user true spelling first, then
    #  the default true spellings, then a user false spelling
    pa = pytest.importorskip("pyarrow")
    parser = all_parsers
    if parser.engine == "pyarrow":
        request.applymarker(
            pytest.mark.xfail(
                reason="pyarrow true_values/false_values replace the default spellings",
                raises=pa.ArrowInvalid,
            )
        )
    dtype = pd.ArrowDtype(pa.bool_())
    data = "a\ntrue\nx\nfalse\n1\n"
    result = parser.read_csv(
        StringIO(data),
        dtype={"a": dtype},
        true_values=["x"],
        false_values=["true", "x", "1"],
    )
    expected = pd.DataFrame({"a": pd.array([True, True, False, True], dtype=dtype)})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("default", ["float", "float64"])
def test_dtypes_defaultdict(all_parsers, default):
    # GH#41574
    data = """a,b
1,2
"""
    dtype = defaultdict(lambda: default, a="int64")
    parser = all_parsers
    result = parser.read_csv(StringIO(data), dtype=dtype)
    expected = pd.DataFrame({"a": [1], "b": 2.0})
    tm.assert_frame_equal(result, expected)


def test_dtypes_defaultdict_names_with_integer_header(all_parsers):
    # GH#65862 the default must be materialized over the user's names,
    #  not pyarrow's autogenerated column names
    data = """a,b
1,2
"""
    dtype = defaultdict(lambda: "float64", x="int64")
    parser = all_parsers
    result = parser.read_csv(StringIO(data), header=0, names=["x", "y"], dtype=dtype)
    expected = pd.DataFrame({"x": [1], "y": 2.0})
    tm.assert_frame_equal(result, expected)


def test_dtypes_defaultdict_no_header(all_parsers):
    # GH#71880 integer keys after a defaulted column still apply when header=None
    dtype = defaultdict(lambda: "int64", {1: "float64", 2: "float64"})
    parser = all_parsers
    result = parser.read_csv(StringIO("1,2,3\n"), header=None, dtype=dtype)
    expected = pd.DataFrame({0: [1], 1: [2.0], 2: [3.0]})
    tm.assert_frame_equal(result, expected)


def test_dtypes_defaultdict_mangle_dup_cols(all_parsers):
    # GH#41574
    data = """a,b,a,b,b.1
1,2,3,4,5
"""
    dtype = defaultdict(lambda: "float64", a="int64")
    dtype["b.1"] = "int64"
    parser = all_parsers
    result = parser.read_csv(StringIO(data), dtype=dtype)
    expected = pd.DataFrame(
        {"a": [1], "b": [2.0], "a.1": [3], "b.2": [4.0], "b.1": [5]}
    )
    tm.assert_frame_equal(result, expected)


def test_dtypes_defaultdict_invalid(all_parsers):
    # GH#41574
    data = """a,b
1,2
"""
    dtype = defaultdict(lambda: "invalid_dtype", a="int64")
    parser = all_parsers
    with pytest.raises(TypeError, match="not understood"):
        parser.read_csv(StringIO(data), dtype=dtype)


def test_dtype_backend(all_parsers):
    # GH#36712

    parser = all_parsers

    data = """a,b,c,d,e,f,g,h,i,j
1,2.5,True,a,,,,,12-31-2019,
3,4.5,False,b,6,7.5,True,a,12-31-2019,
"""
    result = parser.read_csv(
        StringIO(data), dtype_backend="numpy_nullable", parse_dates=["i"]
    )
    expected = pd.DataFrame(
        {
            "a": pd.Series([1, 3], dtype="Int64"),
            "b": pd.Series([2.5, 4.5], dtype="Float64"),
            "c": pd.Series([True, False], dtype="boolean"),
            "d": pd.Series(["a", "b"], dtype="string"),
            "e": pd.Series([pd.NA, 6], dtype="Int64"),
            "f": pd.Series([pd.NA, 7.5], dtype="Float64"),
            "g": pd.Series([pd.NA, True], dtype="boolean"),
            "h": pd.Series([pd.NA, "a"], dtype="string"),
            "i": pd.Series([pd.Timestamp("2019-12-31")] * 2),
            "j": pd.Series([pd.NA, pd.NA], dtype="Int64"),
        }
    )
    tm.assert_frame_equal(result, expected)


def test_dtype_backend_and_dtype(all_parsers):
    # GH#36712

    parser = all_parsers

    data = """a,b
1,2.5
,
"""
    result = parser.read_csv(
        StringIO(data), dtype_backend="numpy_nullable", dtype="float64"
    )
    expected = pd.DataFrame({"a": [1.0, np.nan], "b": [2.5, np.nan]})
    tm.assert_frame_equal(result, expected)


def test_dtype_backend_string(all_parsers, string_storage):
    # GH#36712
    with pd.option_context("mode.string_storage", string_storage):
        parser = all_parsers

        data = """a,b
a,x
b,
"""
        result = parser.read_csv(StringIO(data), dtype_backend="numpy_nullable")

        expected = pd.DataFrame(
            {
                "a": pd.array(["a", "b"], dtype=pd.StringDtype(string_storage)),
                "b": pd.array(["x", pd.NA], dtype=pd.StringDtype(string_storage)),
            },
        )
    tm.assert_frame_equal(result, expected)


def test_dtype_backend_ea_dtype_specified(all_parsers):
    # GH#491496
    data = """a,b
1,2
"""
    parser = all_parsers
    result = parser.read_csv(
        StringIO(data), dtype="Int64", dtype_backend="numpy_nullable"
    )
    expected = pd.DataFrame({"a": [1], "b": 2}, dtype="Int64")
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype", ["string", "string[pyarrow]"])
def test_dtype_string_int_column_with_na(all_parsers, dtype):
    # GH#57100 the pyarrow engine inferred int64, widened it to float64 to hold
    # the missing value and then cast to string, yielding "44794724.0"
    if dtype == "string[pyarrow]":
        pytest.importorskip("pyarrow")
    parser = all_parsers
    data = "var1,var2\n44794724,x\n,y\n"

    result = parser.read_csv(StringIO(data), dtype=dtype)

    expected = pd.DataFrame(
        {"var1": ["44794724", None], "var2": ["x", "y"]}, dtype=dtype
    )
    tm.assert_frame_equal(result, expected)


def test_dtype_backend_pyarrow(all_parsers, request):
    # GH#36712
    pa = pytest.importorskip("pyarrow")
    parser = all_parsers

    data = """a,b,c,d,e,f,g,h,i,j
1,2.5,True,a,,,,,12-31-2019,
3,4.5,False,b,6,7.5,True,a,12-31-2019,
"""
    result = parser.read_csv(StringIO(data), dtype_backend="pyarrow", parse_dates=["i"])
    expected = pd.DataFrame(
        {
            "a": pd.Series([1, 3], dtype="int64[pyarrow]"),
            "b": pd.Series([2.5, 4.5], dtype="float64[pyarrow]"),
            "c": pd.Series([True, False], dtype="bool[pyarrow]"),
            "d": pd.Series(["a", "b"], dtype=pd.ArrowDtype(pa.string())),
            "e": pd.Series([pd.NA, 6], dtype="int64[pyarrow]"),
            "f": pd.Series([pd.NA, 7.5], dtype="float64[pyarrow]"),
            "g": pd.Series([pd.NA, True], dtype="bool[pyarrow]"),
            "h": pd.Series(
                [pd.NA, "a"],
                dtype=pd.ArrowDtype(pa.string()),
            ),
            "i": pd.Series([pd.Timestamp("2019-12-31")] * 2),
            "j": pd.Series([pd.NA, pd.NA], dtype="null[pyarrow]"),
        }
    )
    tm.assert_frame_equal(result, expected)


def test_ea_int_avoid_overflow(all_parsers):
    # GH#32134
    parser = all_parsers
    data = """a,b
1,1
,1
1582218195625938945,1
"""
    result = parser.read_csv(StringIO(data), dtype={"a": "Int64"})
    expected = pd.DataFrame(
        {
            "a": IntegerArray(
                np.array([1, 1, 1582218195625938945]), np.array([False, True, False])
            ),
            "b": 1,
        }
    )
    tm.assert_frame_equal(result, expected)


def test_string_inference(all_parsers, using_infer_string):
    # GH#54430
    dtype = pd.StringDtype(na_value=np.nan) if using_infer_string else object

    data = """a,b
x,1
y,2
,3"""
    parser = all_parsers
    result = parser.read_csv(StringIO(data))

    expected = pd.DataFrame(
        {
            "a": pd.Series(
                ["x", "y", None if parser.engine == "pyarrow" else np.nan], dtype=dtype
            ),
            "b": [1, 2, 3],
        },
        columns=pd.Index(["a", "b"], dtype=dtype),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype", ["O", object, "object", np.object_, str, np.str_])
def test_string_inference_object_dtype(all_parsers, dtype, using_infer_string):
    # GH#56047
    data = """a,b
x,a
y,a
z,a"""
    parser = all_parsers
    result = parser.read_csv(StringIO(data), dtype=dtype)

    expected_dtype = (
        pd.StringDtype(na_value=np.nan)
        if dtype is str and using_infer_string
        else object
    )
    expected = pd.DataFrame(
        {
            "a": pd.Series(["x", "y", "z"], dtype=expected_dtype),
            "b": pd.Series(["a", "a", "a"], dtype=expected_dtype),
        },
        columns=pd.Index(["a", "b"]),
    )
    tm.assert_frame_equal(result, expected)

    result = parser.read_csv(StringIO(data), dtype={"a": dtype})

    expected = pd.DataFrame(
        {
            "a": pd.Series(["x", "y", "z"], dtype=expected_dtype),
            "b": pd.Series(["a", "a", "a"]),
        },
        columns=pd.Index(["a", "b"]),
    )
    tm.assert_frame_equal(result, expected)


def test_accurate_parsing_of_large_integers(all_parsers):
    # GH#52505
    data = """SYMBOL,MOMENT,ID,ID_DEAL
AAPL,20230301181139587,1925036343869802844,
AAPL,20230301181139587,2023552585717889863,2023552585717263358
NVDA,20230301181139587,2023552585717889863,2023552585717263359
AMC,20230301181139587,2023552585717889863,2023552585717263360
AMZN,20230301181139587,2023552585717889759,2023552585717263360
MSFT,20230301181139587,2023552585717889863,2023552585717263361
NVDA,20230301181139587,2023552585717889827,2023552585717263361"""
    orders = all_parsers.read_csv(StringIO(data), dtype={"ID_DEAL": pd.Int64Dtype()})
    assert len(orders.loc[orders["ID_DEAL"] == 2023552585717263358, "ID_DEAL"]) == 1
    assert len(orders.loc[orders["ID_DEAL"] == 2023552585717263359, "ID_DEAL"]) == 1
    assert len(orders.loc[orders["ID_DEAL"] == 2023552585717263360, "ID_DEAL"]) == 2
    assert len(orders.loc[orders["ID_DEAL"] == 2023552585717263361, "ID_DEAL"]) == 2


def test_dtypes_with_usecols(all_parsers):
    # GH#54868, GH#57666

    parser = all_parsers
    data = """a,b,c
1,2,3
4,5,6"""

    result = parser.read_csv(StringIO(data), usecols=["a", "c"], dtype={"a": object})
    expected = pd.DataFrame({"a": pd.Series(["1", "4"], dtype=object), "c": [3, 6]})
    tm.assert_frame_equal(result, expected)


def test_index_col_with_dtype_no_rangeindex(all_parsers):
    data = StringIO("345.5,519.5,0\n519.5,726.5,1")
    result = all_parsers.read_csv(
        data,
        header=None,
        names=["start", "stop", "bin_id"],
        dtype={"start": np.float32, "stop": np.float32, "bin_id": np.uint32},
        index_col="bin_id",
    ).index
    expected = pd.Index([0, 1], dtype=np.uint32, name="bin_id")
    tm.assert_index_equal(result, expected)


@pytest.mark.parametrize("dtype", [str, "str", "string"])
def test_leading_zeros_preserved_with_scalar_string_dtype(all_parsers, dtype, request):
    # GH#57666 values that look numeric but carry leading zeros must be
    # read verbatim when a scalar string dtype is requested
    parser = all_parsers
    if parser.engine == "pyarrow" and pa_version_under25p0:
        mark = pytest.mark.xfail(
            reason="the pyarrow engine needs pyarrow>=25.0 "
            "(ConvertOptions.default_column_type) to apply a scalar dtype "
            "while parsing; older versions infer integers and lose the zeros"
        )
        request.applymarker(mark)
    data = """col1,col2,col3,col4
AB,000388907,abc,0150
CD,101044572,def,0150
EF,000023607,ghi,0205
GH,100102040,jkl,0205"""
    result = parser.read_csv(StringIO(data), dtype=dtype)
    expected = pd.DataFrame(
        {
            "col1": ["AB", "CD", "EF", "GH"],
            "col2": ["000388907", "101044572", "000023607", "100102040"],
            "col3": ["abc", "def", "ghi", "jkl"],
            "col4": ["0150", "0150", "0205", "0205"],
        },
        dtype=dtype,
    )
    tm.assert_frame_equal(result, expected)


def test_leading_zeros_preserved_with_dtype_str_no_header(all_parsers, request):
    # GH#57666 a scalar dtype applies with autogenerated column names too
    parser = all_parsers
    if parser.engine == "pyarrow" and pa_version_under25p0:
        request.applymarker(
            pytest.mark.xfail(reason="pyarrow<25.0 lacks default_column_type")
        )
    data = "01,0150\n002,0205"
    result = parser.read_csv(StringIO(data), header=None, dtype=str)
    expected = pd.DataFrame([["01", "0150"], ["002", "0205"]], dtype=str)
    tm.assert_frame_equal(result, expected)


def test_leading_zeros_with_missing_values_dtype_str(
    all_parsers, using_infer_string, request
):
    # GH#57666 empty fields stay missing while other values keep their text
    parser = all_parsers
    if parser.engine == "pyarrow" and pa_version_under25p0:
        request.applymarker(
            pytest.mark.xfail(reason="pyarrow<25.0 lacks default_column_type")
        )
    elif parser.engine == "pyarrow" and not using_infer_string:
        request.applymarker(
            pytest.mark.xfail(reason="missing values become the string 'nan'")
        )
    data = "a,b\n01,\n,002"
    result = parser.read_csv(StringIO(data), dtype=str)
    expected = pd.DataFrame({"a": ["01", np.nan], "b": [np.nan, "002"]}, dtype=str)
    tm.assert_frame_equal(result, expected)


def test_leading_zeros_preserved_with_dtype_defaultdict(all_parsers, request):
    # GH#57666, GH#41574 the default of a defaultdict applies to columns
    # not explicitly listed, like a scalar dtype
    parser = all_parsers
    if parser.engine == "pyarrow" and pa_version_under25p0:
        request.applymarker(
            pytest.mark.xfail(reason="pyarrow<25.0 lacks default_column_type")
        )
    dtype = defaultdict(lambda: str, col3="int64")
    data = """col1,col2,col3
AB,000388907,199
CD,101044572,200"""
    result = parser.read_csv(StringIO(data), dtype=dtype)
    expected = pd.DataFrame(
        {
            "col1": pd.Series(["AB", "CD"], dtype=str),
            "col2": pd.Series(["000388907", "101044572"], dtype=str),
            "col3": pd.Series([199, 200], dtype="int64"),
        }
    )
    tm.assert_frame_equal(result, expected)


def test_object_dtype_dict_preserves_raw_strings(all_parsers):
    # GH#57666, GH#9435 dtype=object holds the raw strings on every engine
    parser = all_parsers
    data = "a,b\n01,2\n002,3"
    result = parser.read_csv(StringIO(data), dtype={"a": object})
    expected = pd.DataFrame({"a": pd.Series(["01", "002"], dtype=object), "b": [2, 3]})
    tm.assert_frame_equal(result, expected)


def test_dtype_dict_non_string_key_pyarrow(pyarrow_parser_only):
    # GH#57666 pyarrow's ConvertOptions requires string column names, so
    # non-string dtype keys must not raise; they are applied afterwards
    # (here dropped, since positional keys are not supported by this engine)
    parser = pyarrow_parser_only
    data = "a,b\n01,2\n002,3"
    result = parser.read_csv(StringIO(data), dtype={"a": str, 1: str})
    expected = pd.DataFrame({"a": pd.Series(["01", "002"], dtype=str), "b": [2, 3]})
    tm.assert_frame_equal(result, expected)


def test_leading_zeros_preserved_with_dtype_dict(all_parsers):
    # GH#57666 per-column string dtypes must preserve leading zeros while
    # other columns keep their requested dtypes
    parser = all_parsers
    data = """col1,col2,col3,col4
AB,000388907,199,0150
CD,101044572,200,0150
EF,000023607,201,0205
GH,100102040,202,0205"""
    result = parser.read_csv(
        StringIO(data), dtype={"col2": str, "col3": "int64", "col4": str}
    )
    expected = pd.DataFrame(
        {
            "col1": pd.Series(["AB", "CD", "EF", "GH"], dtype=str),
            "col2": pd.Series(
                ["000388907", "101044572", "000023607", "100102040"], dtype=str
            ),
            "col3": pd.Series([199, 200, 201, 202], dtype="int64"),
            "col4": pd.Series(["0150", "0150", "0205", "0205"], dtype=str),
        }
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype_backend", [lib.no_default, "numpy_nullable", "pyarrow"])
@pytest.mark.parametrize(
    "dtype, err, msg",
    [
        ("UInt8", TypeError, "cannot safely cast non-equivalent int64 to uint8"),
        ("Int8", TypeError, "cannot safely cast non-equivalent int64 to int8"),
        ("uint8", ValueError, "cannot safely convert passed user dtype of uint8"),
        ("int8", ValueError, "cannot safely convert passed user dtype of int8"),
    ],
)
def test_out_of_range_integer_dtype_raises(all_parsers, dtype, err, msg, dtype_backend):
    # GH#55232 out-of-range values must raise instead of silently wrapping
    #  around, matching the Series/array constructors.  dtype_backend is
    #  parametrized because it decides which cast the python engine takes.
    if dtype_backend == "pyarrow":
        pytest.importorskip("pyarrow")
    parser = all_parsers
    if parser.engine == "pyarrow":
        # this engine raises ValueError for the nullable dtypes too
        err = ValueError
        msg = "cannot safely (cast non-equivalent|convert passed user dtype)"
    data = "x\n-1\n257\n"
    with pytest.raises(err, match=msg):
        parser.read_csv(StringIO(data), dtype={"x": dtype}, dtype_backend=dtype_backend)


def _integer_limits(dtype):
    dtype = pandas_dtype(dtype)
    info = np.iinfo(getattr(dtype, "numpy_dtype", dtype))
    return dtype, info


# the pyarrow engine reads values outside the int64 range as float64, and
#  casting that to a nullable dtype warns before the cast is rejected
@pytest.mark.filterwarnings("ignore:invalid value encountered in cast:RuntimeWarning")
@pytest.mark.parametrize("bound", ["min", "max"])
def test_integer_dtype_limit_round_trips(all_parsers, any_int_dtype, bound, request):
    # GH#47167
    parser = all_parsers
    dtype, info = _integer_limits(any_int_dtype)
    value = info.min if bound == "min" else info.max
    if parser.engine == "pyarrow" and info.dtype == np.uint64 and bound == "max":
        request.applymarker(
            pytest.mark.xfail(
                reason="pyarrow engine reads uint64-max via float64", raises=ValueError
            )
        )

    result = parser.read_csv(StringIO(f"x\n{value}\n"), dtype={"x": any_int_dtype})
    expected = pd.DataFrame({"x": pd.Series([value], dtype=dtype)})
    tm.assert_frame_equal(result, expected)


@pytest.mark.filterwarnings("ignore:invalid value encountered in cast:RuntimeWarning")
@pytest.mark.parametrize("bound", ["min", "max"])
def test_integer_dtype_past_limit_raises(all_parsers, any_int_dtype, bound, request):
    # GH#47167 a value just outside the dtype's range must raise instead of
    #  silently wrapping around
    parser = all_parsers
    _, info = _integer_limits(any_int_dtype)
    value = info.min - 1 if bound == "min" else info.max + 1
    if parser.engine == "pyarrow" and info.dtype == np.int64 and bound == "min":
        request.applymarker(
            pytest.mark.xfail(
                reason="pyarrow engine rounds int64-min minus one to int64-min"
            )
        )

    msg = "|".join(
        ["cannot safely", "Overflow", "too large to convert", "too big to convert"]
    )
    with pytest.raises((ValueError, TypeError, OverflowError), match=msg):
        parser.read_csv(StringIO(f"x\n{value}\n"), dtype={"x": any_int_dtype})


@pytest.mark.parametrize(
    "data, dtype",
    [
        # only fits uint64, so the c engine falls back to _try_uint64
        ("x\n18446744073709551615\n1\n", "uint8"),
        # the requested dtype is the int64 that overflowed into the fallback
        ("x\n18446744073709551615\n1\n", "int64"),
        # one past the int64 max; the pyarrow engine reads it as a float
        #  whose cast to int64 can saturate rather than wrap
        ("x\n9223372036854775808\n", "int64"),
        # parses as float rather than int, which both engines must check too
        ("x\n300.0\n1.0\n", "uint8"),
        ("x\n257.0\n1.0\n", "int8"),
    ],
)
def test_unsafe_integer_dtype_raises_for_non_int64_source(all_parsers, data, dtype):
    # GH#55232 the check has to cover every dtype the parser itself can
    #  produce, not only the int64 the common case parses to
    parser = all_parsers
    with pytest.raises(ValueError, match="cannot safely convert passed user dtype"):
        parser.read_csv(StringIO(data), dtype={"x": dtype})


def test_wrap_object_columns_only_wraps_object():
    # wrapping every column would be correct but slow on wide frames
    ints = np.array([1, 2])
    strings = np.array(["x", "y"], dtype=object)
    dtype = {"a": "int64", "b": object}
    result = wrap_object_columns({"a": ints, "b": strings}, dtype, pd.RangeIndex(2))
    assert result["a"] is ints
    tm.assert_series_equal(result["b"], pd.Series(strings, dtype=object))


@pytest.mark.parametrize("dtype_backend", [lib.no_default, "numpy_nullable", "pyarrow"])
@pytest.mark.parametrize("index_col", [None, 0])
def test_out_of_range_int32_dtype_raises(all_parsers, index_col, dtype_backend):
    # GH#38013 with a non-default dtype_backend, the pyarrow engine casts
    #  index columns separately
    if dtype_backend == "pyarrow":
        pytest.importorskip("pyarrow")
    parser = all_parsers
    data = "x,y\n10000000000,0\n"
    with pytest.raises(ValueError, match="cannot safely convert passed user dtype"):
        parser.read_csv(
            StringIO(data),
            dtype={"x": "int32"},
            index_col=index_col,
            dtype_backend=dtype_backend,
        )


@pytest.mark.parametrize(
    "data, dtype, dtype_backend, expected",
    [
        ("x\n1e16\n", "int64[pyarrow]", lib.no_default, 10**16),
        ("x\n1e16\n", "Int64", "pyarrow", 10**16),
        ("x\n9223372036854775808\n", "uint64[pyarrow]", lib.no_default, 2**63),
    ],
)
def test_in_range_integer_above_float_precision(
    all_parsers, data, dtype, dtype_backend, expected
):
    # GH#38013 in-range values above 2**53 must not be rejected
    pytest.importorskip("pyarrow")
    parser = all_parsers
    result = parser.read_csv(
        StringIO(data), dtype={"x": dtype}, dtype_backend=dtype_backend
    )
    assert result["x"].tolist() == [expected]


def test_sparse_integer_dtype(pyarrow_parser_only):
    # GH#38013 the overflow check covers sparse dtypes by their subtype
    parser = pyarrow_parser_only
    result = parser.read_csv(
        StringIO("x\n1\n300\n"), dtype={"x": pd.SparseDtype("int64")}
    )
    expected = pd.DataFrame({"x": pd.arrays.SparseArray([1, 300], dtype="int64")})
    tm.assert_frame_equal(result, expected)
    with pytest.raises(ValueError, match="cannot safely convert passed user dtype"):
        parser.read_csv(StringIO("x\n1\n300\n"), dtype={"x": pd.SparseDtype("int8")})


def test_integer_dtype_truncates_float(pyarrow_parser_only):
    # GH#38013 dropping the fractional part is not a wrap, as with the python
    #  engine
    parser = pyarrow_parser_only
    result = parser.read_csv(StringIO("x\n1.5\n127.9\n-128.9\n"), dtype={"x": "int8"})
    assert result["x"].tolist() == [1, 127, -128]


def test_uint64_max_read_as_float_raises(pyarrow_parser_only):
    # GH#38013 a pyarrow inference limitation, not desired behavior: pyarrow
    #  reads this value as the float 2**64, which is out of range for uint64
    parser = pyarrow_parser_only
    with pytest.raises(ValueError, match="cannot safely convert passed user dtype"):
        parser.read_csv(StringIO("x\n18446744073709551615\n"), dtype={"x": "uint64"})
