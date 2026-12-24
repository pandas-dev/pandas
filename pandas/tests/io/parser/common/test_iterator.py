"""
Tests that work on both the Python and C engines but do not have a
specific classification into the other test modules.
"""

from io import StringIO

import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm

DEPR_MSG = "The 'iterator' argument is deprecated"


def test_iterator(all_parsers):
    # see gh-6607
    data = """index,A,B,C,D
foo,2,3,4,5
bar,7,8,9,10
baz,12,13,14,15
qux,12,13,14,15
foo2,12,13,14,15
bar2,12,13,14,15
"""
    parser = all_parsers
    kwargs = {"index_col": 0}

    expected = parser.read_csv(StringIO(data), **kwargs)

    if parser.engine == "pyarrow":
        msg = "The 'iterator' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv_check_warnings(
                Pandas4Warning, DEPR_MSG, StringIO(data), iterator=True, **kwargs
            )
        return

    reader = parser.read_csv_check_warnings(
        Pandas4Warning, DEPR_MSG, StringIO(data), iterator=True, **kwargs
    )
    with reader:
        first_chunk = reader.read(3)
        tm.assert_frame_equal(first_chunk, expected[:3])

        last_chunk = reader.read(5)
    tm.assert_frame_equal(last_chunk, expected[3:])


def test_iterator2(all_parsers):
    parser = all_parsers
    data = """A,B,C
foo,1,2,3
bar,4,5,6
baz,7,8,9
"""

    if parser.engine == "pyarrow":
        msg = "The 'iterator' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv_check_warnings(
                Pandas4Warning, DEPR_MSG, StringIO(data), iterator=True
            )
        return

    reader = parser.read_csv_check_warnings(
        Pandas4Warning, DEPR_MSG, StringIO(data), iterator=True
    )
    with reader:
        result = list(reader)

    expected = pd.DataFrame(
        [[1, 2, 3], [4, 5, 6], [7, 8, 9]],
        index=["foo", "bar", "baz"],
        columns=["A", "B", "C"],
    )
    tm.assert_frame_equal(result[0], expected)


def test_iterator_stop_on_chunksize(all_parsers):
    # gh-3967: stopping iteration when chunksize is specified
    parser = all_parsers
    data = """A,B,C
foo,1,2,3
bar,4,5,6
baz,7,8,9
"""
    if parser.engine == "pyarrow":
        msg = "The 'chunksize' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), chunksize=1)
        return

    with parser.read_csv(StringIO(data), chunksize=1) as reader:
        result = list(reader)

    assert len(result) == 3
    expected = pd.DataFrame(
        [[1, 2, 3], [4, 5, 6], [7, 8, 9]],
        index=["foo", "bar", "baz"],
        columns=["A", "B", "C"],
    )
    tm.assert_frame_equal(pd.concat(result), expected)


def test_nrows_iterator_without_chunksize(all_parsers):
    # GH 59079
    parser = all_parsers
    data = """A,B,C
foo,1,2,3
bar,4,5,6
baz,7,8,9
"""
    if parser.engine == "pyarrow":
        msg = "The 'iterator' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv_check_warnings(
                Pandas4Warning, DEPR_MSG, StringIO(data), iterator=True, nrows=2
            )
        return

    reader = parser.read_csv_check_warnings(
        Pandas4Warning, DEPR_MSG, StringIO(data), iterator=True, nrows=2
    )
    with reader:
        result = reader.get_chunk()

    expected = pd.DataFrame(
        [[1, 2, 3], [4, 5, 6]],
        index=["foo", "bar"],
        columns=["A", "B", "C"],
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("kwargs", [{"iterator": True}, {"chunksize": 1}])
def test_iterator_skipfooter_errors(all_parsers, kwargs):
    msg = "'skipfooter' not supported for iteration"
    parser = all_parsers
    data = "a\n1\n2"

    if parser.engine == "pyarrow":
        msg = (
            "The '(chunksize|iterator)' option is not supported with the "
            "'pyarrow' engine"
        )

    warn = Pandas4Warning if "iterator" in kwargs else None
    with pytest.raises(ValueError, match=msg):
        parser.read_csv_check_warnings(
            warn, DEPR_MSG, StringIO(data), skipfooter=1, **kwargs
        )


def test_iteration_open_handle(temp_file, all_parsers):
    parser = all_parsers
    kwargs = {"header": None}

    with open(temp_file, "w", encoding="utf-8") as f:
        f.write("AAA\nBBB\nCCC\nDDD\nEEE\nFFF\nGGG")

    with open(temp_file, encoding="utf-8") as f:
        for line in f:
            if "CCC" in line:
                break

        result = parser.read_csv(f, **kwargs)
        expected = pd.DataFrame({0: ["DDD", "EEE", "FFF", "GGG"]})
        tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("iterator", [True, False])
@pytest.mark.parametrize("reader", [pd.read_csv, pd.read_table, pd.read_fwf])
def test_iterator_deprecated(reader, iterator):
    # GH#72481
    data = "a\n1\n2\n"
    expected = reader(StringIO(data))
    with tm.assert_produces_warning(Pandas4Warning, match=DEPR_MSG):
        result = reader(StringIO(data), iterator=iterator)
    if iterator:
        with result:
            result = result.read()
    tm.assert_frame_equal(result, expected)
