"""
Tests that NA values are properly handled during
parsing for all of the parsers defined in parsers.py
"""

from io import StringIO

import numpy as np
import pytest

from pandas._libs.parsers import STR_NA_VALUES

import pandas as pd
import pandas._testing as tm

xfail_pyarrow = pytest.mark.usefixtures("pyarrow_xfail")
skip_pyarrow = pytest.mark.usefixtures("pyarrow_skip")


def test_string_nas(all_parsers):
    parser = all_parsers
    data = """A,B,C
a,b,c
d,,f
,g,h
"""
    result = parser.read_csv(StringIO(data))
    expected = pd.DataFrame(
        [["a", "b", "c"], ["d", np.nan, "f"], [np.nan, "g", "h"]],
        columns=["A", "B", "C"],
    )
    if parser.engine == "pyarrow":
        expected.loc[2, "A"] = None
        expected.loc[1, "B"] = None
    tm.assert_frame_equal(result, expected)


def test_detect_string_na(all_parsers):
    parser = all_parsers
    data = """A,B
foo,bar
NA,baz
NaN,nan
"""
    expected = pd.DataFrame(
        [["foo", "bar"], [np.nan, "baz"], [np.nan, np.nan]], columns=["A", "B"]
    )
    if parser.engine == "pyarrow":
        expected.loc[[1, 2], "A"] = None
        expected.loc[2, "B"] = None
    result = parser.read_csv(StringIO(data))
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "na_values",
    [
        ["-999.0", "-999"],
        [-999, -999.0],
        [-999.0, -999],
        ["-999.0"],
        ["-999"],
        [-999.0],
        [-999],
    ],
)
@pytest.mark.parametrize(
    "data",
    [
        """A,B
-999,1.2
2,-999
3,4.5
""",
        """A,B
-999,1.200
2,-999.000
3,4.500
""",
    ],
)
def test_non_string_na_values(all_parsers, data, na_values, request):
    # see gh-3611: with an odd float format, we can't match
    # the string "999.0" exactly but still need float matching
    parser = all_parsers
    expected = pd.DataFrame(
        [[np.nan, 1.2], [2.0, np.nan], [3.0, 4.5]], columns=["A", "B"]
    )

    if parser.engine == "pyarrow" and not all(isinstance(x, str) for x in na_values):
        msg = "The 'pyarrow' engine requires all na_values to be strings"
        with pytest.raises(TypeError, match=msg):
            parser.read_csv(StringIO(data), na_values=na_values)
        return
    elif parser.engine == "pyarrow" and "-999.000" in data:
        # bc the pyarrow engine does not include the float-ified version
        #  of "-999" -> -999, it does not match the entry with the trailing
        #  zeros, so "-999.000" is not treated as null.
        mark = pytest.mark.xfail(
            reason="pyarrow engined does not recognize equivalent floats"
        )
        request.applymarker(mark)

    result = parser.read_csv(StringIO(data), na_values=na_values)
    tm.assert_frame_equal(result, expected)


def test_default_na_values(all_parsers):
    _NA_VALUES = {
        "-1.#IND",
        "1.#QNAN",
        "1.#IND",
        "-1.#QNAN",
        "#N/A",
        "N/A",
        "n/a",
        "NA",
        "<NA>",
        "#NA",
        "NULL",
        "null",
        "NaN",
        "nan",
        "-NaN",
        "-nan",
        "#N/A N/A",
        "",
        "None",
    }
    assert _NA_VALUES == STR_NA_VALUES

    parser = all_parsers
    nv = len(_NA_VALUES)

    def f(i, v):
        if i == 0:
            buf = ""
        elif i > 0:
            buf = "".join([","] * i)

        buf = f"{buf}{v}"

        if i < nv - 1:
            joined = "".join([","] * (nv - i - 1))
            buf = f"{buf}{joined}"

        return buf

    data = StringIO("\n".join([f(i, v) for i, v in enumerate(_NA_VALUES)]))
    expected = pd.DataFrame(np.nan, columns=range(nv), index=range(nv))

    result = parser.read_csv(data, header=None)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("na_values", ["baz", ["baz"]])
def test_custom_na_values(all_parsers, na_values):
    parser = all_parsers
    data = """A,B,C
ignore,this,row
1,NA,3
-1.#IND,5,baz
7,8,NaN
"""
    expected = pd.DataFrame(
        [[1.0, np.nan, 3], [np.nan, 5, np.nan], [7, 8, np.nan]], columns=["A", "B", "C"]
    )
    if parser.engine == "pyarrow":
        msg = "skiprows argument must be an integer when using engine='pyarrow'"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), na_values=na_values, skiprows=[1])
        return

    result = parser.read_csv(StringIO(data), na_values=na_values, skiprows=[1])
    tm.assert_frame_equal(result, expected)


def test_bool_na_values(all_parsers):
    data = """A,B,C
True,False,True
NA,True,False
False,NA,True"""
    parser = all_parsers
    result = parser.read_csv(StringIO(data))
    expected = pd.DataFrame(
        {
            "A": np.array([True, np.nan, False], dtype=object),
            "B": np.array([False, True, np.nan], dtype=object),
            "C": [True, False, True],
        }
    )
    if parser.engine == "pyarrow":
        expected.loc[1, "A"] = None
        expected.loc[2, "B"] = None
    tm.assert_frame_equal(result, expected)


def test_na_value_dict(all_parsers):
    data = """A,B,C
foo,bar,NA
bar,foo,foo
foo,bar,NA
bar,foo,foo"""
    parser = all_parsers

    if parser.engine == "pyarrow":
        msg = "pyarrow engine doesn't support passing a dict for na_values"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), na_values={"A": ["foo"], "B": ["bar"]})
        return

    df = parser.read_csv(StringIO(data), na_values={"A": ["foo"], "B": ["bar"]})
    expected = pd.DataFrame(
        {
            "A": [np.nan, "bar", np.nan, "bar"],
            "B": [np.nan, "foo", np.nan, "foo"],
            "C": [np.nan, "foo", np.nan, "foo"],
        }
    )
    tm.assert_frame_equal(df, expected)


@pytest.mark.parametrize(
    "index_col,expected",
    [
        (
            [0],
            pd.DataFrame(
                {"b": [np.nan], "c": [1], "d": [5]}, index=pd.Index([0], name="a")
            ),
        ),
        (
            [0, 2],
            pd.DataFrame(
                {"b": [np.nan], "d": [5]},
                index=pd.MultiIndex.from_tuples([(0, 1)], names=["a", "c"]),
            ),
        ),
        (
            ["a", "c"],
            pd.DataFrame(
                {"b": [np.nan], "d": [5]},
                index=pd.MultiIndex.from_tuples([(0, 1)], names=["a", "c"]),
            ),
        ),
    ],
)
def test_na_value_dict_multi_index(all_parsers, index_col, expected):
    data = """\
a,b,c,d
0,NA,1,5
"""
    parser = all_parsers
    result = parser.read_csv(StringIO(data), na_values=set(), index_col=index_col)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "kwargs,expected",
    [
        (
            {},
            {
                "A": ["a", "b", np.nan, "d", "e", np.nan, "g"],
                "B": [1, 2, 3, 4, 5, 6, 7],
                "C": ["one", "two", "three", np.nan, "five", np.nan, "seven"],
            },
        ),
        (
            {"na_values": {"A": [], "C": []}, "keep_default_na": False},
            {
                "A": ["a", "b", "", "d", "e", "nan", "g"],
                "B": [1, 2, 3, 4, 5, 6, 7],
                "C": ["one", "two", "three", "nan", "five", "", "seven"],
            },
        ),
        (
            {"na_values": ["a"], "keep_default_na": False},
            {
                "A": [np.nan, "b", "", "d", "e", "nan", "g"],
                "B": [1, 2, 3, 4, 5, 6, 7],
                "C": ["one", "two", "three", "nan", "five", "", "seven"],
            },
        ),
        (
            {"na_values": {"A": [], "C": []}},
            {
                "A": ["a", "b", np.nan, "d", "e", np.nan, "g"],
                "B": [1, 2, 3, 4, 5, 6, 7],
                "C": ["one", "two", "three", np.nan, "five", np.nan, "seven"],
            },
        ),
    ],
)
def test_na_values_keep_default(
    all_parsers, kwargs, expected, request, using_infer_string
):
    data = """\
A,B,C
a,1,one
b,2,two
,3,three
d,4,nan
e,5,five
nan,6,
g,7,seven
"""
    parser = all_parsers
    if parser.engine == "pyarrow":
        if "na_values" in kwargs and isinstance(kwargs["na_values"], dict):
            msg = "The pyarrow engine doesn't support passing a dict for na_values"
            with pytest.raises(ValueError, match=msg):
                parser.read_csv(StringIO(data), **kwargs)
            return
        if not using_infer_string or "na_values" in kwargs:
            mark = pytest.mark.xfail()
            request.applymarker(mark)

    result = parser.read_csv(StringIO(data), **kwargs)
    expected = pd.DataFrame(expected)
    tm.assert_frame_equal(result, expected)


def test_no_na_values_no_keep_default(all_parsers):
    # see gh-4318: passing na_values=None and
    # keep_default_na=False yields 'None" as a na_value
    data = """\
A,B,C
a,1,None
b,2,two
,3,None
d,4,nan
e,5,five
nan,6,
g,7,seven
"""
    parser = all_parsers
    result = parser.read_csv(StringIO(data), keep_default_na=False)

    expected = pd.DataFrame(
        {
            "A": ["a", "b", "", "d", "e", "nan", "g"],
            "B": [1, 2, 3, 4, 5, 6, 7],
            "C": ["None", "two", "None", "nan", "five", "", "seven"],
        }
    )
    tm.assert_frame_equal(result, expected)


def test_no_keep_default_na_dict_na_values(all_parsers):
    # see gh-19227
    data = "a,b\n,2"
    parser = all_parsers

    if parser.engine == "pyarrow":
        msg = "The pyarrow engine doesn't support passing a dict for na_values"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(
                StringIO(data), na_values={"b": ["2"]}, keep_default_na=False
            )
        return

    result = parser.read_csv(
        StringIO(data), na_values={"b": ["2"]}, keep_default_na=False
    )
    expected = pd.DataFrame({"a": [""], "b": [np.nan]})
    tm.assert_frame_equal(result, expected)


def test_no_keep_default_na_dict_na_scalar_values(all_parsers):
    # see gh-19227
    #
    # Scalar values shouldn't cause the parsing to crash or fail.
    data = "a,b\n1,2"
    parser = all_parsers

    if parser.engine == "pyarrow":
        msg = "The pyarrow engine doesn't support passing a dict for na_values"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), na_values={"b": 2}, keep_default_na=False)
        return

    df = parser.read_csv(StringIO(data), na_values={"b": 2}, keep_default_na=False)
    expected = pd.DataFrame({"a": [1], "b": [np.nan]})
    tm.assert_frame_equal(df, expected)


@pytest.mark.parametrize("col_zero_na_values", [113125, "113125"])
def test_no_keep_default_na_dict_na_values_diff_reprs(all_parsers, col_zero_na_values):
    # see gh-19227
    data = """\
113125,"blah","/blaha",kjsdkj,412.166,225.874,214.008
729639,"qwer","",asdfkj,466.681,,252.373
"""
    parser = all_parsers
    expected = pd.DataFrame(
        {
            0: [np.nan, 729639.0],
            1: [np.nan, "qwer"],
            2: ["/blaha", np.nan],
            3: ["kjsdkj", "asdfkj"],
            4: [412.166, 466.681],
            5: ["225.874", ""],
            6: [np.nan, 252.373],
        }
    )

    if parser.engine == "pyarrow":
        msg = "The pyarrow engine doesn't support passing a dict for na_values"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(
                StringIO(data),
                header=None,
                keep_default_na=False,
                na_values={2: "", 6: "214.008", 1: "blah", 0: col_zero_na_values},
            )
        return

    result = parser.read_csv(
        StringIO(data),
        header=None,
        keep_default_na=False,
        na_values={2: "", 6: "214.008", 1: "blah", 0: col_zero_na_values},
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "na_filter,row_data",
    [
        (True, [[1, "A"], [np.nan, np.nan], [3, "C"]]),
        (False, [["1", "A"], ["nan", "B"], ["3", "C"]]),
    ],
)
def test_na_values_na_filter_override(
    request, all_parsers, na_filter, row_data, using_infer_string
):
    parser = all_parsers
    data = """\
A,B
1,A
nan,B
3,C
"""
    if parser.engine == "pyarrow":
        if na_filter is False:
            msg = "The 'na_filter' option is not supported with the 'pyarrow' engine"
            with pytest.raises(ValueError, match=msg):
                parser.read_csv(StringIO(data), na_values=["B"], na_filter=na_filter)
            return
        if not using_infer_string:
            # mismatched dtypes, FutureWarning
            mark = pytest.mark.xfail(reason="pyarrow doesn't support this.")
            request.applymarker(mark)

    result = parser.read_csv(StringIO(data), na_values=["B"], na_filter=na_filter)

    expected = pd.DataFrame(row_data, columns=["A", "B"])
    tm.assert_frame_equal(result, expected)


@skip_pyarrow  # CSV parse error: Expected 8 columns, got 5:
def test_na_trailing_columns(all_parsers):
    parser = all_parsers
    data = """Date,Currency,Symbol,Type,Units,UnitPrice,Cost,Tax
2012-03-14,USD,AAPL,BUY,1000
2012-05-12,USD,SBUX,SELL,500"""

    # Trailing columns should be all NaN.
    result = parser.read_csv(StringIO(data))
    expected = pd.DataFrame(
        [
            ["2012-03-14", "USD", "AAPL", "BUY", 1000, np.nan, np.nan, np.nan],
            ["2012-05-12", "USD", "SBUX", "SELL", 500, np.nan, np.nan, np.nan],
        ],
        columns=[
            "Date",
            "Currency",
            "Symbol",
            "Type",
            "Units",
            "UnitPrice",
            "Cost",
            "Tax",
        ],
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "na_values,row_data",
    [
        (1, [[np.nan, 2.0], [2.0, np.nan]]),
        ({"a": 2, "b": 1}, [[1.0, 2.0], [np.nan, np.nan]]),
    ],
)
def test_na_values_scalar(all_parsers, na_values, row_data):
    # see gh-12224
    parser = all_parsers
    names = ["a", "b"]
    data = "1,2\n2,1"

    if parser.engine == "pyarrow" and isinstance(na_values, dict):
        msg = "The pyarrow engine doesn't support passing a dict for na_values"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), names=names, na_values=na_values)
        return
    elif parser.engine == "pyarrow":
        msg = "The 'pyarrow' engine requires all na_values to be strings"
        with pytest.raises(TypeError, match=msg):
            parser.read_csv(StringIO(data), names=names, na_values=na_values)
        return

    result = parser.read_csv(StringIO(data), names=names, na_values=na_values)
    expected = pd.DataFrame(row_data, columns=names)
    tm.assert_frame_equal(result, expected)


def test_na_values_dict_aliasing(all_parsers):
    parser = all_parsers
    na_values = {"a": 2, "b": 1}
    na_values_copy = na_values.copy()

    names = ["a", "b"]
    data = "1,2\n2,1"

    expected = pd.DataFrame([[1.0, 2.0], [np.nan, np.nan]], columns=names)

    if parser.engine == "pyarrow":
        msg = "The pyarrow engine doesn't support passing a dict for na_values"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), names=names, na_values=na_values)
        return

    result = parser.read_csv(StringIO(data), names=names, na_values=na_values)

    tm.assert_frame_equal(result, expected)
    tm.assert_dict_equal(na_values, na_values_copy)


def test_na_values_dict_null_column_name(all_parsers):
    # see gh-57547
    parser = all_parsers
    data = ",x,y\n\nMA,1,2\nNA,2,1\nOA,,3"
    names = [None, "x", "y"]
    na_values = dict.fromkeys(names, STR_NA_VALUES)
    dtype = {None: "object", "x": "float64", "y": "float64"}

    if parser.engine == "pyarrow":
        msg = "The pyarrow engine doesn't support passing a dict for na_values"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(
                StringIO(data),
                index_col=0,
                header=0,
                dtype=dtype,
                names=names,
                na_values=na_values,
                keep_default_na=False,
            )
        return

    expected = pd.DataFrame(
        {"x": [1.0, 2.0, np.nan], "y": [2.0, 1.0, 3.0]},
        index=pd.Index(["MA", "NA", "OA"], dtype=object),
    )

    result = parser.read_csv(
        StringIO(data),
        index_col=0,
        header=0,
        dtype=dtype,
        names=names,
        na_values=na_values,
        keep_default_na=False,
    )

    tm.assert_frame_equal(result, expected)


def test_na_values_dict_col_index(all_parsers):
    # see gh-14203
    data = "a\nfoo\n1"
    parser = all_parsers
    na_values = {0: "foo"}

    if parser.engine == "pyarrow":
        msg = "The pyarrow engine doesn't support passing a dict for na_values"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), na_values=na_values)
        return

    result = parser.read_csv(StringIO(data), na_values=na_values)
    expected = pd.DataFrame({"a": [np.nan, 1]})
    tm.assert_frame_equal(result, expected)


@skip_pyarrow  # doesn't support passing a dict for na_values
@pytest.mark.parametrize(
    "header, kwargs, index, values",
    [
        # inferred index
        ("a,b", {}, [1.0, np.nan], [1.0, np.nan]),
        ("a,b", {"keep_default_na": False}, ["1", "NA"], [1.0, np.nan]),
        ("a,b", {"na_filter": False}, ["1", "NA"], ["1", "-"]),
        # unnamed index
        (",a,b", {"index_col": 0}, [1.0, np.nan], [1.0, np.nan]),
        # named index; the converter makes the C engine hit the bug too
        (
            "i,a,b",
            {"index_col": 0, "na_filter": False, "converters": {"i": str}},
            pd.Index(["1", "NA"], name="i"),
            ["1", "-"],
        ),
    ],
)
def test_na_values_dict_index_not_in_dict(all_parsers, header, kwargs, index, values):
    # GH#73365
    parser = all_parsers
    data = f"{header}\n1,1,2\nNA,-,4\n"
    result = parser.read_csv(StringIO(data), na_values={"a": ["-"]}, **kwargs)
    expected = pd.DataFrame({"a": values, "b": [2, 4]}, index=index)
    tm.assert_frame_equal(result, expected)


@skip_pyarrow  # doesn't support passing a dict for na_values
def test_na_values_dict_inferred_multi_index(all_parsers):
    # GH#73365
    parser = all_parsers
    data = "a,b\nx,p,1,2\nNA,q,-,4\n"
    result = parser.read_csv(StringIO(data), na_values={"a": ["-"]})
    expected = pd.DataFrame(
        {"a": [1.0, np.nan], "b": [2, 4]},
        index=pd.MultiIndex.from_arrays([["x", np.nan], ["p", "q"]]),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "data,kwargs,expected",
    [
        (
            str(2**63) + "\n" + str(2**63 + 1),
            {"na_values": [2**63]},
            [str(2**63), str(2**63 + 1)],
        ),
        (str(2**63) + ",1" + "\n,2", {}, [[str(2**63), 1], ["", 2]]),
        (str(2**63) + "\n1", {"na_values": [2**63]}, [np.nan, 1]),
    ],
)
def test_na_values_uint64(all_parsers, data, kwargs, expected, request):
    # see gh-14983
    parser = all_parsers

    if parser.engine == "pyarrow" and "na_values" in kwargs:
        msg = "The 'pyarrow' engine requires all na_values to be strings"
        with pytest.raises(TypeError, match=msg):
            parser.read_csv(StringIO(data), header=None, **kwargs)
        return
    elif parser.engine == "pyarrow":
        mark = pytest.mark.xfail(reason="Returns float64 instead of object")
        request.applymarker(mark)

    result = parser.read_csv(StringIO(data), header=None, **kwargs)
    expected = pd.DataFrame(expected)
    tm.assert_frame_equal(result, expected)


def test_empty_na_values_no_default_with_index(all_parsers):
    # see gh-15835
    data = "a,1\nb,2"
    parser = all_parsers
    expected = pd.DataFrame({"1": [2]}, index=pd.Index(["b"], name="a"))

    result = parser.read_csv(StringIO(data), index_col=0, keep_default_na=False)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "na_filter,index_data", [(False, ["", "5"]), (True, [np.nan, 5.0])]
)
def test_no_na_filter_on_index(all_parsers, na_filter, index_data):
    # see gh-5239
    #
    # Don't parse NA-values in index unless na_filter=True
    parser = all_parsers
    data = "a,b,c\n1,,3\n4,5,6"

    if parser.engine == "pyarrow" and na_filter is False:
        msg = "The 'na_filter' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), index_col=[1], na_filter=na_filter)
        return

    expected = pd.DataFrame(
        {"a": [1, 4], "c": [3, 6]}, index=pd.Index(index_data, name="b")
    )
    result = parser.read_csv(StringIO(data), index_col=[1], na_filter=na_filter)
    tm.assert_frame_equal(result, expected)


def test_inf_na_values_with_int_index(all_parsers):
    # see gh-17128
    parser = all_parsers
    data = "idx,col1,col2\n1,3,4\n2,inf,-inf"

    # Don't fail with OverflowError with inf's and integer index column.
    out = parser.read_csv(StringIO(data), index_col=[0], na_values=["inf", "-inf"])
    expected = pd.DataFrame(
        {"col1": [3, np.nan], "col2": [4, np.nan]}, index=pd.Index([1, 2], name="idx")
    )
    tm.assert_frame_equal(out, expected)


@pytest.mark.parametrize("na_filter", [True, False])
def test_na_values_with_dtype_str_and_na_filter(
    all_parsers, na_filter, using_infer_string, request
):
    # see gh-20377
    parser = all_parsers
    data = "a,b,c\n1,,3\n4,5,6"

    if parser.engine == "pyarrow":
        if na_filter is False:
            msg = "The 'na_filter' option is not supported with the 'pyarrow' engine"
            with pytest.raises(ValueError, match=msg):
                parser.read_csv(StringIO(data), na_filter=na_filter, dtype=str)
            return
        if not using_infer_string:
            mark = pytest.mark.xfail(reason="mismatched shape")
            request.applymarker(mark)

    # na_filter=True --> missing value becomes NaN.
    # na_filter=False --> missing value remains empty string.
    empty = np.nan if na_filter else ""
    expected = pd.DataFrame({"a": ["1", "4"], "b": [empty, "5"], "c": ["3", "6"]})

    result = parser.read_csv(StringIO(data), na_filter=na_filter, dtype=str)
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # mismatched exception message
@pytest.mark.parametrize(
    "data, na_values",
    [
        ("false,1\n,1\ntrue", None),
        ("false,1\nnull,1\ntrue", None),
        ("false,1\nnan,1\ntrue", None),
        ("false,1\nfoo,1\ntrue", "foo"),
        ("false,1\nfoo,1\ntrue", ["foo"]),
        ("false,1\nfoo,1\ntrue", {"a": "foo"}),
    ],
)
def test_cast_NA_to_bool_raises_error(all_parsers, data, na_values):
    parser = all_parsers
    msg = "|".join(
        [
            "Bool column has NA values in column [0a]",
            "cannot safely convert passed user dtype of "
            "bool for object dtyped data in column 0",
        ]
    )

    with pytest.raises(ValueError, match=msg):
        parser.read_csv(
            StringIO(data),
            header=None,
            names=["a", "b"],
            dtype={"a": "bool"},
            na_values=na_values,
        )


# TODO: this test isn't about the na_values keyword, it is about the empty entries
#  being returned with NaN entries, whereas the pyarrow engine returns "nan"
@xfail_pyarrow  # mismatched shapes
def test_str_nan_dropped(all_parsers):
    # see gh-21131
    parser = all_parsers

    data = """File: small.csv,,
10010010233,0123,654
foo,,bar
01001000155,4530,898"""

    result = parser.read_csv(
        StringIO(data),
        header=None,
        names=["col1", "col2", "col3"],
        dtype={"col1": str, "col2": str, "col3": str},
    ).dropna()

    expected = pd.DataFrame(
        {
            "col1": ["10010010233", "01001000155"],
            "col2": ["0123", "4530"],
            "col3": ["654", "898"],
        },
        index=[1, 3],
    )

    tm.assert_frame_equal(result, expected)


def test_nan_multi_index(all_parsers):
    # GH 42446
    parser = all_parsers
    data = "A,B,B\nX,Y,Z\n1,2,inf"

    if parser.engine == "pyarrow":
        msg = "The pyarrow engine doesn't support passing a dict for na_values"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(
                StringIO(data), header=list(range(2)), na_values={("B", "Z"): "inf"}
            )
        return

    result = parser.read_csv(
        StringIO(data), header=list(range(2)), na_values={("B", "Z"): "inf"}
    )

    expected = pd.DataFrame(
        {
            ("A", "X"): [1],
            ("B", "Y"): [2],
            ("B", "Z"): [np.nan],
        }
    )

    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # Failed: DID NOT RAISE <class 'ValueError'>; it casts the NaN to False
def test_bool_and_nan_to_bool(all_parsers):
    # GH#42808
    parser = all_parsers
    data = """0
NaN
True
False
"""
    with pytest.raises(ValueError, match="NA values"):
        parser.read_csv(StringIO(data), dtype="bool")


def test_bool_and_nan_to_int(all_parsers):
    # GH#42808
    parser = all_parsers
    data = """0
NaN
True
False
"""
    msg = (
        "cannot safely convert passed user dtype of int(64|32) for "
        "<class 'numpy.bool_?'> dtyped data in column 0 due to NA values"
    )
    if parser.engine == "python":
        msg = "Unable to convert column 0 to type int(64|32)"
    elif parser.engine == "pyarrow":
        msg = (
            r"int\(\) argument must be a string, a bytes-like object or a "
            "real number, not 'NoneType"
        )
    with pytest.raises(ValueError, match=msg):
        parser.read_csv(StringIO(data), dtype="int")


def test_bool_and_nan_to_float(all_parsers):
    # GH#42808
    parser = all_parsers
    data = """0
NaN
True
False
"""
    result = parser.read_csv(StringIO(data), dtype="float")
    expected = pd.DataFrame.from_dict({"0": [np.nan, 1.0, 0.0]})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "na_values",
    [[-99.0, -99], [-99, -99.0]],
)
def test_na_values_dict_without_dtype(all_parsers, na_values):
    parser = all_parsers
    data = """A
-99
-99
-99.0
-99.0"""

    if parser.engine == "pyarrow":
        msg = "The 'pyarrow' engine requires all na_values to be strings"
        with pytest.raises(TypeError, match=msg):
            parser.read_csv(StringIO(data), na_values=na_values)
        return

    result = parser.read_csv(StringIO(data), na_values=na_values)
    expected = pd.DataFrame({"A": [np.nan, np.nan, np.nan, np.nan]})
    tm.assert_frame_equal(result, expected)


def test_int64_min_with_na_upcasts(all_parsers):
    # GH#66855 a column mixing int64 min with a genuine NA upcasts to float,
    # and only the NA row becomes NaN
    parser = all_parsers
    result = parser.read_csv(
        StringIO("A\n-9223372036854775808\n\n1\n"), skip_blank_lines=False
    )
    expected = pd.DataFrame({"A": [float(-(2**63)), np.nan, 1.0]})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("na_filter", [True, False])
def test_int64_min_not_read_as_na_nullable(all_parsers, na_filter):
    # GH#66855
    parser = all_parsers
    if parser.engine == "pyarrow" and not na_filter:
        pytest.skip("pyarrow engine does not support na_filter=False")
    result = parser.read_csv(
        StringIO("A\n-9223372036854775808\n1\n"),
        na_filter=na_filter,
        dtype_backend="numpy_nullable",
    )
    expected = pd.DataFrame({"A": [-9223372036854775808, 1]}, dtype="Int64")
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # the pyarrow engine reads uint64 max as a float
def test_uint64_max_not_read_as_na_nullable(all_parsers):
    # GH#66855 the uint64 NA sentinel is uint64 max
    parser = all_parsers
    result = parser.read_csv(
        StringIO("A\n18446744073709551615\n1\n"), dtype_backend="numpy_nullable"
    )
    expected = pd.DataFrame({"A": [18446744073709551615, 1]}, dtype="UInt64")
    tm.assert_frame_equal(result, expected)


def test_int64_min_with_na_explicit_nullable_dtype(all_parsers):
    # GH#66855 an explicitly requested nullable dtype parses through
    # _parse_numeric_natural, which used to rescan the tokens to rebuild the NA
    # mask; the mask now comes from the parse itself
    parser = all_parsers
    result = parser.read_csv(
        StringIO("A\n-9223372036854775808\nNA\n1\n"), dtype="Int64"
    )
    expected = pd.DataFrame({"A": [-9223372036854775808, None, 1]}, dtype="Int64")
    tm.assert_frame_equal(result, expected)


@skip_pyarrow  # object-dtype NA reads back as None, not NaN
@pytest.mark.parametrize(
    "na_values, data, expected_values",
    [
        # share the first byte and length with a default NA spelling but not
        # the second byte: "-nan" vs "-1.5", "1.#IND" vs "1.2345"
        (None, "-1.5\n-nan\n1.2345\n1.#IND\n", [-1.5, np.nan, 1.2345, np.nan]),
        # share the first two bytes and the length with an NA spelling
        (["-1.#IND"], "-1.2345\n-1.#IND\n", [-1.2345, np.nan]),
        # single-byte NA spelling
        (["x"], "x\nxx\n1\n", [np.nan, "xx", "1"]),
        # spellings at and beyond the 63-byte length bucket
        (
            ["a" * 63, "b" * 70],
            "\n".join(["a" * 63, "a" * 64, "b" * 70, "b" * 63, "c" * 70]) + "\n",
            [np.nan, "a" * 64, np.nan, "b" * 63, "c" * 70],
        ),
    ],
)
def test_na_values_prefilter_edge_cases(all_parsers, na_values, data, expected_values):
    # the C engine screens tokens against na_values by first byte and length,
    # then compares the packed first 8 bytes; each case shares part of that
    # signature with a spelling without being one
    parser = all_parsers
    result = parser.read_csv(StringIO("col\n" + data), na_values=na_values)
    expected = pd.DataFrame({"col": expected_values})
    tm.assert_frame_equal(result, expected)
