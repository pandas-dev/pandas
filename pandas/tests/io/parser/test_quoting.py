"""
Tests that quoting specifications are properly handled
during parsing for all of the parsers defined in parsers.py
"""

from collections import defaultdict
import csv
from io import StringIO

import numpy as np
import pytest

from pandas.compat import PY314
from pandas.errors import ParserError

import pandas as pd
import pandas._testing as tm

xfail_pyarrow = pytest.mark.usefixtures("pyarrow_xfail")

if PY314:
    # TODO: write a regex that works with all new possitibilities here
    MSG1 = ""
    MSG2 = r"[\s\S]*"
else:
    MSG1 = "a(n)? 1-character string"
    MSG2 = "string( or None)?"


@pytest.mark.parametrize(
    "kwargs,msg",
    [
        ({"quotechar": "foo"}, f'"quotechar" must be {MSG1}'),
        (
            {"quotechar": None, "quoting": csv.QUOTE_MINIMAL},
            "quotechar must be set if quoting enabled",
        ),
        ({"quotechar": 2}, f'"quotechar" must be {MSG2}, not int'),
    ],
)
def test_bad_quote_char(all_parsers, kwargs, msg):
    data = "1,2,3"
    parser = all_parsers

    with pytest.raises(TypeError, match=msg):
        parser.read_csv(StringIO(data), **kwargs)


@pytest.mark.parametrize(
    "quoting,msg",
    [
        ("foo", '"quoting" must be an integer|Argument'),
        (10, 'bad "quoting" value'),  # quoting must be in the range [0, 3]
    ],
)
def test_bad_quoting(all_parsers, quoting, msg):
    data = "1,2,3"
    parser = all_parsers

    if parser.engine == "pyarrow":
        # pyarrow rejects ``quoting`` outright before any value validation.
        msg = "The 'quoting' option is not supported with the 'pyarrow' engine"
        err = ValueError
    else:
        err = TypeError
    with pytest.raises(err, match=msg):
        parser.read_csv(StringIO(data), quoting=quoting)


def test_quote_char_basic(all_parsers):
    parser = all_parsers
    data = 'a,b,c\n1,2,"cat"'
    expected = pd.DataFrame([[1, 2, "cat"]], columns=["a", "b", "c"])

    result = parser.read_csv(StringIO(data), quotechar='"')
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("quote_char", ["~", "*", "%", "$", "@", "P"])
def test_quote_char_various(all_parsers, quote_char):
    parser = all_parsers
    expected = pd.DataFrame([[1, 2, "cat"]], columns=["a", "b", "c"])

    data = 'a,b,c\n1,2,"cat"'
    new_data = data.replace('"', quote_char)

    result = parser.read_csv(StringIO(new_data), quotechar=quote_char)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("quoting", [csv.QUOTE_MINIMAL, csv.QUOTE_NONE])
@pytest.mark.parametrize("quote_char", ["", None])
def test_null_quote_char(all_parsers, quoting, quote_char):
    kwargs = {"quotechar": quote_char, "quoting": quoting}
    data = "a,b,c\n1,2,3"
    parser = all_parsers

    if parser.engine == "pyarrow" and quoting != csv.QUOTE_MINIMAL:
        # any non-default value of ``quoting`` is rejected outright
        msg = "The 'quoting' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), **kwargs)
        return

    if quoting != csv.QUOTE_NONE:
        # Sanity checking.
        if not PY314:
            msg = "1-character string"
        else:
            msg = "unicode character or None"
        msg = (
            f'"quotechar" must be a {msg}'
            if all_parsers.engine == "python" and quote_char == ""
            else "quotechar must be set if quoting enabled"
        )

        with pytest.raises(TypeError, match=msg):
            parser.read_csv(StringIO(data), **kwargs)
    elif all_parsers.engine != "python":
        # Python doesn't support null/blank quote chars in their csv parsers
        expected = pd.DataFrame([[1, 2, 3]], columns=["a", "b", "c"])
        result = parser.read_csv(StringIO(data), **kwargs)
        tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "kwargs,exp_data",
    [
        ({}, [[1, 2, "foo"]]),  # Test default.
        # QUOTE_MINIMAL only applies to CSV writing, so no effect on reading.
        ({"quotechar": '"', "quoting": csv.QUOTE_MINIMAL}, [[1, 2, "foo"]]),
        # QUOTE_MINIMAL only applies to CSV writing, so no effect on reading.
        ({"quotechar": '"', "quoting": csv.QUOTE_ALL}, [[1, 2, "foo"]]),
        # QUOTE_NONE tells the reader to do no special handling
        # of quote characters and leave them alone.
        ({"quotechar": '"', "quoting": csv.QUOTE_NONE}, [[1, 2, '"foo"']]),
        # QUOTE_NONNUMERIC tells the reader to cast
        # all non-quoted fields to float
        ({"quotechar": '"', "quoting": csv.QUOTE_NONNUMERIC}, [[1.0, 2.0, "foo"]]),
    ],
)
def test_quoting_various(all_parsers, kwargs, exp_data):
    data = '1,2,"foo"'
    parser = all_parsers
    columns = ["a", "b", "c"]

    if parser.engine == "pyarrow":
        if kwargs.get("quoting", csv.QUOTE_MINIMAL) != csv.QUOTE_MINIMAL:
            # any non-default value of ``quoting`` is rejected outright
            msg = "The 'quoting' option is not supported with the 'pyarrow' engine"
            with pytest.raises(ValueError, match=msg):
                parser.read_csv(StringIO(data), names=columns, **kwargs)
            return

    result = parser.read_csv(StringIO(data), names=columns, **kwargs)
    expected = pd.DataFrame(exp_data, columns=columns)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "doublequote,exp_data", [(True, [[3, '4 " 5']]), (False, [[3, '4 " 5"']])]
)
def test_double_quote(all_parsers, doublequote, exp_data, request):
    parser = all_parsers
    data = 'a,b\n3,"4 "" 5"'

    if parser.engine == "pyarrow" and not doublequote:
        mark = pytest.mark.xfail(reason="Mismatched result")
        request.applymarker(mark)

    result = parser.read_csv(StringIO(data), quotechar='"', doublequote=doublequote)
    expected = pd.DataFrame(exp_data, columns=["a", "b"])
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("quotechar", ['"', "\u0001"])
def test_quotechar_unicode(all_parsers, quotechar):
    # see gh-14477
    data = "a\n1"
    parser = all_parsers
    expected = pd.DataFrame({"a": [1]})

    result = parser.read_csv(StringIO(data), quotechar=quotechar)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("balanced", [True, False])
def test_unbalanced_quoting(all_parsers, balanced, request):
    # see gh-22789.
    parser = all_parsers
    data = 'a,b,c\n1,2,"3'

    if parser.engine == "pyarrow" and not balanced:
        mark = pytest.mark.xfail(reason="Mismatched result")
        request.applymarker(mark)

    if balanced:
        # Re-balance the quoting and read in without errors.
        expected = pd.DataFrame([[1, 2, 3]], columns=["a", "b", "c"])
        result = parser.read_csv(StringIO(data + '"'))
        tm.assert_frame_equal(result, expected)
    else:
        msg = (
            "EOF inside string starting at row 1"
            if parser.engine == "c"
            else "unexpected end of data"
        )

        with pytest.raises(ParserError, match=msg):
            parser.read_csv(StringIO(data))


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
def test_quote_nonnumeric_keeps_quoted_as_text(all_parsers):
    # GH#35713 only unquoted values are converted
    parser = all_parsers
    data = '"a","b","c"\n"007","True",1\n"1.50","False",2'
    result = parser.read_csv(StringIO(data), quoting=csv.QUOTE_NONNUMERIC)
    expected = pd.DataFrame(
        {"a": ["007", "1.50"], "b": ["True", "False"], "c": [1.0, 2.0]}
    )
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
def test_quote_nonnumeric_roundtrip_missing(all_parsers):
    # GH#35713 to_csv writes a missing number as "", which does not make the
    #  column text
    parser = all_parsers
    df = pd.DataFrame({"a": ["01", np.nan], "b": [1.5, np.nan], "c": [1.0, 2.0]})
    data = df.to_csv(index=False, quoting=csv.QUOTE_NONNUMERIC, lineterminator="\n")
    assert data == '"a","b","c"\n"01",1.5,1.0\n"","",2.0\n'
    result = parser.read_csv(StringIO(data), quoting=csv.QUOTE_NONNUMERIC)
    tm.assert_frame_equal(result, df)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
def test_quote_nonnumeric_roundtrip_missing_multiindex(all_parsers):
    # GH#35713
    parser = all_parsers
    index = pd.MultiIndex.from_arrays(
        [[1.5, np.nan, 2.0], ["01", "02", np.nan]], names=["i", "j"]
    )
    df = pd.DataFrame({"a": [1.0, 2.0, 3.0]}, index=index)
    data = df.to_csv(quoting=csv.QUOTE_NONNUMERIC)
    result = parser.read_csv(
        StringIO(data), quoting=csv.QUOTE_NONNUMERIC, index_col=["i", "j"]
    )
    tm.assert_frame_equal(result, df)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
@pytest.mark.parametrize("dtype", ["int64", "float64", "Int64", {"a": "int64"}])
def test_quote_nonnumeric_explicit_dtype(all_parsers, dtype):
    # GH#35713 an explicit dtype still converts quoted values
    parser = all_parsers
    data = '"a"\n"1,000"\n"2"'
    result = parser.read_csv(
        StringIO(data), quoting=csv.QUOTE_NONNUMERIC, dtype=dtype, thousands=","
    )
    expected = pd.DataFrame({"a": [1000, 2]}).astype(dtype)
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
@pytest.mark.parametrize(
    "kwargs", [{}, {"dtype": {"b": "float64"}}, {"converters": {"b": float}}]
)
@pytest.mark.parametrize("index_col", [None, "a"])
def test_quote_nonnumeric_thousands(all_parsers, kwargs, index_col):
    # GH#35713 options for another column do not change the text
    parser = all_parsers
    data = '"a","b"\n"1,000",1\n"2",2'
    result = parser.read_csv(
        StringIO(data),
        quoting=csv.QUOTE_NONNUMERIC,
        thousands=",",
        index_col=index_col,
        **kwargs,
    )
    expected = pd.DataFrame({"a": ["1,000", "2"], "b": [1.0, 2.0]})
    if index_col is not None:
        expected = expected.set_index(index_col)
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
@pytest.mark.parametrize(
    "prefix, dtype",
    [
        # the unnamed first column is an implicit index
        ('"x",', {"a": "float64"}),
        ("", defaultdict(lambda: "float64", b="float64")),
    ],
)
def test_quote_nonnumeric_thousands_dict_dtype(all_parsers, prefix, dtype):
    # GH#35713
    parser = all_parsers
    data = f'"a","b"\n{prefix}"2,000",3\n'
    result = parser.read_csv(
        StringIO(data), quoting=csv.QUOTE_NONNUMERIC, thousands=",", dtype=dtype
    )
    expected = pd.DataFrame(
        {"a": [2000.0], "b": [3.0]}, index=["x"] if prefix else None
    )
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
@pytest.mark.parametrize("dtype", [None, "category"])
def test_quote_nonnumeric_partly_quoted(all_parsers, dtype):
    # GH#35713 csv.reader returns the unquoted value as a float, which stays one
    #  except in a categorical
    parser = all_parsers
    data = '"a"\n"01"\n2.0'
    result = parser.read_csv(StringIO(data), quoting=csv.QUOTE_NONNUMERIC, dtype=dtype)
    unquoted = 2.0 if parser.engine == "python" and dtype is None else "2.0"
    expected = pd.DataFrame({"a": ["01", unquoted]}, dtype=dtype)
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
@pytest.mark.parametrize("dtype", [None, "category"])
def test_quote_nonnumeric_true_values(all_parsers, dtype):
    # GH#35713 true_values and false_values ask for a conversion
    parser = all_parsers
    data = '"a"\n"yes"\n"no"'
    result = parser.read_csv(
        StringIO(data),
        quoting=csv.QUOTE_NONNUMERIC,
        dtype=dtype,
        true_values=["yes"],
        false_values=["no"],
    )
    expected = pd.DataFrame({"a": [True, False]}, dtype=dtype)
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
def test_quote_nonnumeric_parse_dates_index(all_parsers):
    # GH#35713 parse_dates=True leaves an index of unquoted numbers numeric
    parser = all_parsers
    data = '"i","a"\n1,1\n3,2'
    result = parser.read_csv_check_warnings(
        UserWarning,
        "Could not infer format",
        StringIO(data),
        quoting=csv.QUOTE_NONNUMERIC,
        index_col=0,
        parse_dates=True,
    )
    expected = pd.DataFrame({"a": [1.0, 2.0]}, index=pd.Index([1.0, 3.0], name="i"))
    tm.assert_frame_equal(result, expected, check_index_type=False)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
@pytest.mark.parametrize("header", ['"i","a"', '"a"'])
def test_quote_nonnumeric_index(all_parsers, header):
    # GH#35713 the second header leaves the first column as an implicit index
    parser = all_parsers
    data = f'{header}\n"01",1\n"02",2'
    index_col = 0 if "i" in header else None
    result = parser.read_csv(
        StringIO(data), quoting=csv.QUOTE_NONNUMERIC, index_col=index_col
    )
    expected = pd.DataFrame(
        {"a": [1.0, 2.0]},
        index=pd.Index(["01", "02"], name="i" if "i" in header else None),
    )
    tm.assert_frame_equal(result, expected)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
@pytest.mark.parametrize("dtype", ["float64", {"i": "float64"}])
def test_quote_nonnumeric_index_dtype(all_parsers, dtype):
    # GH#35713
    parser = all_parsers
    data = '"i","a"\n"01",1.5\n"02",2.5'
    result = parser.read_csv(
        StringIO(data), quoting=csv.QUOTE_NONNUMERIC, index_col=0, dtype=dtype
    )
    expected = pd.Index([1.0, 2.0], name="i")
    # a scalar float dtype reaches the index only with the C engine
    exact = "equiv" if dtype != "float64" else False
    tm.assert_index_equal(result.index, expected, exact=exact)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
@pytest.mark.parametrize("dtype", [str, object])
@pytest.mark.parametrize("index_col", ["i", ["i", "j"]])
def test_quote_nonnumeric_index_text_dtype(all_parsers, dtype, index_col):
    # GH#35713 asking for text does not convert a quoted index either
    parser = all_parsers
    data = '"x","i","j","a"\n0,"01","03","b"\n0,"02","04","c"'
    result = parser.read_csv(
        StringIO(data),
        quoting=csv.QUOTE_NONNUMERIC,
        usecols=["i", "j", "a"],
        index_col=index_col,
        dtype=dtype,
    )
    expected = pd.DataFrame({"i": ["01", "02"], "j": ["03", "04"]})
    expected = expected.set_index(index_col).index
    tm.assert_index_equal(result.index, expected)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
def test_quote_nonnumeric_index_category_dtype(all_parsers):
    # GH#35713
    parser = all_parsers
    data = '"i","a"\n"007",1\n"010",2'
    result = parser.read_csv(
        StringIO(data),
        quoting=csv.QUOTE_NONNUMERIC,
        index_col="i",
        dtype={"i": "category"},
    )
    expected = pd.CategoricalIndex(["007", "010"], name="i")
    tm.assert_index_equal(result.index, expected)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
def test_quote_nonnumeric_unquoted_index_object_dtype(all_parsers):
    # GH#35713 the C engine returns str for every value with dtype=object, which
    #  does not mean that they were quoted
    parser = all_parsers
    data = '"i","a"\n1,10\n3,20'
    result = parser.read_csv(
        StringIO(data), quoting=csv.QUOTE_NONNUMERIC, index_col=0, dtype=object
    )
    expected = pd.Index([1.0, 3.0], name="i")
    tm.assert_index_equal(result.index, expected, exact=False)


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
@pytest.mark.parametrize("dtype", [bool, {"a": bool}])
def test_quote_nonnumeric_decimal_bool_dtype(all_parsers, dtype):
    # GH#35713
    parser = all_parsers
    result = parser.read_csv(
        StringIO('"a"\n"0,0"\n"1,0"'),
        quoting=csv.QUOTE_NONNUMERIC,
        sep=";",
        decimal=",",
        dtype=dtype,
    )
    tm.assert_frame_equal(result, pd.DataFrame({"a": [False, True]}))


@xfail_pyarrow  # ValueError: The 'quoting' option is not supported
def test_quote_nonnumeric_dtype_backend(all_parsers, dtype_backend):
    # GH#35713
    parser = all_parsers
    data = '"a","b"\n"01",1.5\n"",""'
    result = parser.read_csv(
        StringIO(data), quoting=csv.QUOTE_NONNUMERIC, dtype_backend=dtype_backend
    )
    if dtype_backend == "pyarrow":
        pa = pytest.importorskip("pyarrow")
        str_dtype = pd.ArrowDtype(pa.string())
        float_dtype = pd.ArrowDtype(pa.float64())
    else:
        str_dtype = pd.StringDtype()
        float_dtype = pd.Float64Dtype()
    expected = pd.DataFrame(
        {
            "a": pd.array(["01", None], dtype=str_dtype),
            "b": pd.array([1.5, None], dtype=float_dtype),
        }
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype, expected", [(None, "1000"), (str, "1,000")])
@pytest.mark.filterwarnings("ignore:Both a converter:pandas.errors.ParserWarning")
def test_quote_nonnumeric_thousands_converter(python_parser_only, dtype, expected):
    # GH#35713 a converter gets the same text as with the other quoting modes
    parser = python_parser_only
    for quoting in [csv.QUOTE_MINIMAL, csv.QUOTE_NONNUMERIC]:
        result = parser.read_csv(
            StringIO('"a"\n"1,000"'),
            quoting=quoting,
            thousands=",",
            dtype=dtype,
            converters={"a": lambda x: f"<{x}>"},
        )
        tm.assert_frame_equal(result, pd.DataFrame({"a": [f"<{expected}>"]}))


def test_quote_nonnumeric_unquoted_empty(python_parser_only):
    # GH#35713 csv.reader returns "" for an unquoted empty field too, so it does
    #  not make the other values text
    parser = python_parser_only
    result = parser.read_csv(
        StringIO('"a","b"\n1,2\n,3'), quoting=csv.QUOTE_NONNUMERIC, na_filter=False
    )
    expected = pd.DataFrame({"a": [1.0, ""], "b": [2.0, 3.0]})
    tm.assert_frame_equal(result, expected)


def test_quote_nonnumeric_regex_separator(python_parser_only):
    # GH#35713 a regex separator does not go through csv.reader, so quoting
    #  does not apply and unquoted values are still inferred
    parser = python_parser_only
    result = parser.read_csv(
        StringIO("a;b\n1;2"), quoting=csv.QUOTE_NONNUMERIC, sep="[;]"
    )
    tm.assert_frame_equal(result, pd.DataFrame({"a": [1], "b": [2]}))
