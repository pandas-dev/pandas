"""
Tests that work on both the Python and C engines but do not have a
specific classification into the other test modules.
"""

from io import StringIO

import pytest

import pandas as pd
import pandas._testing as tm


@pytest.mark.parametrize(
    "data,thousands,decimal",
    [
        (
            """A|B|C
1|2,334.01|5
10|13|10.
""",
            ",",
            ".",
        ),
        (
            """A|B|C
1|2.334,01|5
10|13|10,
""",
            ".",
            ",",
        ),
    ],
)
def test_1000_sep_with_decimal(all_parsers, data, thousands, decimal):
    parser = all_parsers
    expected = pd.DataFrame({"A": [1, 10], "B": [2334.01, 13], "C": [5, 10.0]})

    if parser.engine == "pyarrow":
        msg = "The 'thousands' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(
                StringIO(data), sep="|", thousands=thousands, decimal=decimal
            )
        return

    result = parser.read_csv(
        StringIO(data), sep="|", thousands=thousands, decimal=decimal
    )
    tm.assert_frame_equal(result, expected)


def test_euro_decimal_format(all_parsers):
    parser = all_parsers
    data = """Id;Number1;Number2;Text1;Text2;Number3
1;1521,1541;187101,9543;ABC;poi;4,738797819
2;121,12;14897,76;DEF;uyt;0,377320872
3;878,158;108013,434;GHI;rez;2,735694704"""

    result = parser.read_csv(StringIO(data), sep=";", decimal=",")
    expected = pd.DataFrame(
        [
            [1, 1521.1541, 187101.9543, "ABC", "poi", 4.738797819],
            [2, 121.12, 14897.76, "DEF", "uyt", 0.377320872],
            [3, 878.158, 108013.434, "GHI", "rez", 2.735694704],
        ],
        columns=["Id", "Number1", "Number2", "Text1", "Text2", "Number3"],
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype", ["Float64", "Float32", "float64[pyarrow]"])
def test_decimal_with_extension_float_dtype(all_parsers, dtype):
    # GH#52086
    if dtype == "float64[pyarrow]":
        pytest.importorskip("pyarrow")
    parser = all_parsers
    data = 'a\n"1,5"\nNA\n2,25\n'

    result = parser.read_csv(StringIO(data), sep=";", decimal=",", dtype={"a": dtype})
    expected = pd.DataFrame({"a": pd.array([1.5, None, 2.25], dtype=dtype)})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype", ["Int64", "Float64", "int64[pyarrow]"])
def test_thousands_with_extension_dtype(all_parsers, dtype):
    # GH#52086 "1.000" was read as 1
    if dtype == "int64[pyarrow]":
        pytest.importorskip("pyarrow")
    parser = all_parsers
    data = "a\n1.000\nNA\n2.500\n"

    if parser.engine == "pyarrow":
        msg = "The 'thousands' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), thousands=".", dtype={"a": dtype})
        return

    result = parser.read_csv(StringIO(data), thousands=".", dtype={"a": dtype})
    expected = pd.DataFrame({"a": pd.array([1000, None, 2500], dtype=dtype)})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "data,thousands,decimal,expected",
    [
        (
            "a;b\n1,5e+3;2,5E-1\n2,5E+2;1,5e2\n",
            None,
            ",",
            [[1500.0, 0.25], [250.0, 150.0]],
        ),
        (
            "a;b\n1,500e+3;2\n2,000.5E+1;3\n",
            ",",
            ".",
            [[1500000.0, 2], [20005.0, 3]],
        ),
    ],
)
def test_decimal_thousands_explicit_positive_exponent(
    all_parsers, data, thousands, decimal, expected
):
    # GH#72900
    parser = all_parsers
    kwargs = {"sep": ";", "thousands": thousands, "decimal": decimal}

    if parser.engine == "pyarrow" and thousands is not None:
        msg = "The 'thousands' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), **kwargs)
        return

    result = parser.read_csv(StringIO(data), **kwargs)
    tm.assert_frame_equal(result, pd.DataFrame(expected, columns=["a", "b"]))
