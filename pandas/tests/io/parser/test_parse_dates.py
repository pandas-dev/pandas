"""
Tests date parsing functionality for all of the
parsers defined in parsers.py
"""

from collections import defaultdict
from datetime import (
    datetime,
    timedelta,
    timezone,
)
from io import (
    BytesIO,
    StringIO,
)

import numpy as np
import pytest

from pandas._config import using_string_dtype

from pandas._libs import lib
from pandas.compat.pyarrow import pa_version_under25p0
from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm
from pandas.core.indexes.datetimes import date_range
from pandas.core.tools.datetimes import start_caching_at

from pandas.io.parsers import read_csv

xfail_pyarrow = pytest.mark.usefixtures("pyarrow_xfail")
skip_pyarrow = pytest.mark.usefixtures("pyarrow_skip")


def test_date_col_as_index_col(all_parsers):
    data = """\
KORD,19990127 19:00:00, 18:56:00, 0.8100, 2.8100, 7.2000, 0.0000, 280.0000
KORD,19990127 20:00:00, 19:56:00, 0.0100, 2.2100, 7.2000, 0.0000, 260.0000
KORD,19990127 21:00:00, 20:56:00, -0.5900, 2.2100, 5.7000, 0.0000, 280.0000
KORD,19990127 21:00:00, 21:18:00, -0.9900, 2.0100, 3.6000, 0.0000, 270.0000
KORD,19990127 22:00:00, 21:56:00, -0.5900, 1.7100, 5.1000, 0.0000, 290.0000
"""
    parser = all_parsers
    kwds = {
        "header": None,
        "parse_dates": [1],
        "index_col": 1,
        "names": ["X0", "X1", "X2", "X3", "X4", "X5", "X6", "X7"],
    }
    result = parser.read_csv(StringIO(data), **kwds)

    index = pd.Index(
        [
            datetime(1999, 1, 27, 19, 0),
            datetime(1999, 1, 27, 20, 0),
            datetime(1999, 1, 27, 21, 0),
            datetime(1999, 1, 27, 21, 0),
            datetime(1999, 1, 27, 22, 0),
        ],
        dtype="M8[us]",
        name="X1",
    )
    expected = pd.DataFrame(
        [
            ["KORD", " 18:56:00", 0.81, 2.81, 7.2, 0.0, 280.0],
            ["KORD", " 19:56:00", 0.01, 2.21, 7.2, 0.0, 260.0],
            ["KORD", " 20:56:00", -0.59, 2.21, 5.7, 0.0, 280.0],
            ["KORD", " 21:18:00", -0.99, 2.01, 3.6, 0.0, 270.0],
            ["KORD", " 21:56:00", -0.59, 1.71, 5.1, 0.0, 290.0],
        ],
        columns=["X0", "X2", "X3", "X4", "X5", "X6", "X7"],
        index=index,
    )
    if parser.engine == "pyarrow":
        # https://github.com/pandas-dev/pandas/issues/44231
        # pyarrow 6.0 starts to infer time type
        expected["X2"] = pd.to_datetime("1970-01-01" + expected["X2"]).dt.time

    tm.assert_frame_equal(result, expected)


def test_nat_parse(all_parsers, temp_file):
    # see gh-3062
    parser = all_parsers
    df = pd.DataFrame(
        {
            "A": np.arange(10, dtype="float64"),
            "B": pd.Timestamp("20010101"),
        }
    )
    df.iloc[3:6, :] = np.nan

    path = temp_file
    df.to_csv(path)

    result = parser.read_csv(path, index_col=0, parse_dates=["B"])
    tm.assert_frame_equal(result, df)


@skip_pyarrow
def test_parse_dates_implicit_first_col(all_parsers):
    data = """A,B,C
20090101,a,1,2
20090102,b,3,4
20090103,c,4,5
"""
    parser = all_parsers
    result = parser.read_csv(StringIO(data), parse_dates=True)

    expected = parser.read_csv(StringIO(data), index_col=0, parse_dates=True)
    tm.assert_frame_equal(result, expected)


def test_parse_dates_string(all_parsers):
    data = """date,A,B,C
20090101,a,1,2
20090102,b,3,4
20090103,c,4,5
"""
    parser = all_parsers
    result = parser.read_csv(StringIO(data), index_col="date", parse_dates=["date"])
    # freq doesn't round-trip
    index = date_range("1/1/2009", periods=3, name="date", unit="us")._with_freq(None)

    expected = pd.DataFrame(
        {"A": ["a", "b", "c"], "B": [1, 3, 4], "C": [2, 4, 5]}, index=index
    )
    tm.assert_frame_equal(result, expected)


def test_parse_dates_decimal_comma(all_parsers):
    # GH#17265 "2013,11,04" used to parse as 2013-04-01; it is now rejected, which
    #  for read_csv means the column is left alone rather than raising
    parser = all_parsers
    data = """date,A
"2013,11,04",1
"2013,11,05",2
"""
    with tm.assert_produces_warning(
        UserWarning, match="Could not infer format", check_stacklevel=False
    ):
        result = parser.read_csv(StringIO(data), parse_dates=["date"])
    tm.assert_frame_equal(result, parser.read_csv(StringIO(data)))

    result = parser.read_csv(
        StringIO(data), parse_dates=["date"], date_format="%Y,%m,%d"
    )
    assert result["date"].tolist() == [datetime(2013, 11, 4), datetime(2013, 11, 5)]


@pytest.mark.parametrize("parse_dates", [[0, 2], ["a", "c"]])
def test_parse_dates_column_list(all_parsers, parse_dates):
    data = "a,b,c\n01/01/2010,1,15/02/2010"
    parser = all_parsers

    if parser.engine == "pyarrow":
        msg = "The 'dayfirst' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(
                StringIO(data), index_col=[0, 1], parse_dates=parse_dates, dayfirst=True
            )
        return

    expected = pd.DataFrame(
        {"a": [datetime(2010, 1, 1)], "b": [1], "c": [datetime(2010, 2, 15)]}
    )
    expected["a"] = expected["a"].astype("M8[us]")
    expected["c"] = expected["c"].astype("M8[us]")
    expected = expected.set_index(["a", "b"])

    result = parser.read_csv(
        StringIO(data), index_col=[0, 1], parse_dates=parse_dates, dayfirst=True
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("index_col", [[0, 1], [1, 0]])
def test_multi_index_parse_dates(all_parsers, index_col):
    data = """index1,index2,A,B,C
20090101,one,a,1,2
20090101,two,b,3,4
20090101,three,c,4,5
20090102,one,a,1,2
20090102,two,b,3,4
20090102,three,c,4,5
20090103,one,a,1,2
20090103,two,b,3,4
20090103,three,c,4,5
"""
    parser = all_parsers
    dti = date_range("2009-01-01", periods=3, freq="D", unit="us")
    index = pd.MultiIndex.from_product(
        [
            dti,
            ("one", "two", "three"),
        ],
        names=["index1", "index2"],
    )

    # Out of order.
    if index_col == [1, 0]:
        index = index.swaplevel(0, 1)

    expected = pd.DataFrame(
        [
            ["a", 1, 2],
            ["b", 3, 4],
            ["c", 4, 5],
            ["a", 1, 2],
            ["b", 3, 4],
            ["c", 4, 5],
            ["a", 1, 2],
            ["b", 3, 4],
            ["c", 4, 5],
        ],
        columns=["A", "B", "C"],
        index=index,
    )
    result = parser.read_csv_check_warnings(
        UserWarning,
        "Could not infer format",
        StringIO(data),
        index_col=index_col,
        parse_dates=True,
    )
    tm.assert_frame_equal(result, expected)


def test_parse_tz_aware(all_parsers):
    # See gh-1693
    parser = all_parsers
    data = "Date,x\n2012-06-13T01:39:00Z,0.5"

    result = parser.read_csv(StringIO(data), index_col=0, parse_dates=True)
    expected = pd.DataFrame(
        {"x": [0.5]},
        index=pd.Index([pd.Timestamp("2012-06-13 01:39:00+00:00")], name="Date"),
    )
    if parser.engine == "pyarrow":
        expected.index = expected.index.as_unit("s")
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("kwargs", [{}, {"index_col": "C"}])
def test_read_with_parse_dates_scalar_non_bool(all_parsers, kwargs):
    # see gh-5636
    parser = all_parsers
    msg = "Only booleans and lists are accepted for the 'parse_dates' parameter"
    data = """A,B,C
    1,2,2003-11-1"""

    with pytest.raises(TypeError, match=msg):
        parser.read_csv(StringIO(data), parse_dates="C", **kwargs)


@pytest.mark.parametrize("parse_dates", [(1,), np.array([4, 5]), {1, 3}])
def test_read_with_parse_dates_invalid_type(all_parsers, parse_dates):
    parser = all_parsers
    msg = "Only booleans and lists are accepted for the 'parse_dates' parameter"
    data = """A,B,C
    1,2,2003-11-1"""

    with pytest.raises(TypeError, match=msg):
        parser.read_csv(StringIO(data), parse_dates=parse_dates)


@pytest.mark.parametrize("value", ["nan", ""])
def test_bad_date_parse(all_parsers, cache, value):
    # if we have an invalid date make sure that we handle this with
    # and w/o the cache properly
    parser = all_parsers
    s = StringIO((f"{value},\n") * (start_caching_at + 1))

    parser.read_csv_check_warnings(
        Pandas4Warning,
        "The 'cache_dates' argument is deprecated",
        s,
        header=None,
        names=["foo", "bar"],
        parse_dates=["foo"],
        cache_dates=cache,
    )


def test_bad_date_parse_with_warning(all_parsers, cache):
    # if we have an invalid date make sure that we handle this with
    # and w/o the cache properly.
    parser = all_parsers
    s = StringIO(("0,\n") * (start_caching_at + 1))

    depr_msg = "The 'cache_dates' argument is deprecated"
    if parser.engine == "pyarrow" or cache:
        # pyarrow: reads "0" as int64, so pandas doesn't try to guess the format
        # (TODO: parse dates directly in pyarrow, see GH#48017).
        # cache_dates=True: the UserWarning is not raised because there is only
        # a single unique date, so there's no risk of inconsistent parsing.
        warn, match = Pandas4Warning, depr_msg
    else:
        warn = (Pandas4Warning, UserWarning)
        match = (depr_msg, "Could not infer format")
    parser.read_csv_check_warnings(
        warn,
        match,
        s,
        header=None,
        names=["foo", "bar"],
        parse_dates=["foo"],
        cache_dates=cache,
        raise_on_extra_warnings=False,
    )


@pytest.mark.parametrize("reader", [read_csv, pd.read_table, pd.read_fwf])
def test_cache_dates_deprecated(reader, cache):
    # GH#68705
    msg = "The 'cache_dates' argument is deprecated"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = reader(
            StringIO("a\n2020-01-01\n"), parse_dates=["a"], cache_dates=cache
        )
    expected = pd.DataFrame({"a": pd.to_datetime(["2020-01-01"])})
    tm.assert_frame_equal(result, expected)


def test_parse_dates_empty_string(all_parsers):
    # see gh-2263
    parser = all_parsers
    data = "Date,test\n2012-01-01,1\n,2"

    if parser.engine == "pyarrow":
        msg = "The 'na_filter' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), parse_dates=["Date"], na_filter=False)
        return

    result = parser.read_csv(StringIO(data), parse_dates=["Date"], na_filter=False)

    expected = pd.DataFrame(
        [[datetime(2012, 1, 1), 1], [pd.NaT, 2]], columns=["Date", "test"]
    )
    tm.assert_frame_equal(result, expected)


def test_parse_dates_missing_value(all_parsers):
    # GH#47950 a missing value in a parse_dates column should become NaT,
    # not be left as the string "None" (which the pyarrow engine used to do)
    parser = all_parsers
    data = "idx,date\n2,2000-01-01\n,\n"
    result = parser.read_csv(StringIO(data), parse_dates=["date"])

    expected = pd.DataFrame(
        {
            "idx": [2.0, np.nan],
            "date": [pd.Timestamp("2000-01-01"), pd.NaT],
        }
    )
    expected["date"] = expected["date"].astype("M8[us]")
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "data,kwargs,expected",
    [
        (
            "a\n04.15.2016",
            {"parse_dates": ["a"]},
            pd.DataFrame([datetime(2016, 4, 15)], columns=["a"], dtype="M8[us]"),
        ),
        (
            "a\n04.15.2016",
            {"parse_dates": True, "index_col": 0},
            pd.DataFrame(
                index=pd.DatetimeIndex(["2016-04-15"], dtype="M8[us]", name="a"),
                columns=[],
            ),
        ),
        (
            "a,b\n04.15.2016,09.16.2013",
            {"parse_dates": ["a", "b"]},
            pd.DataFrame(
                [[datetime(2016, 4, 15), datetime(2013, 9, 16)]],
                dtype="M8[us]",
                columns=["a", "b"],
            ),
        ),
        (
            "a,b\n04.15.2016,09.16.2013",
            {"parse_dates": True, "index_col": [0, 1]},
            pd.DataFrame(
                index=pd.MultiIndex.from_tuples(
                    [
                        (
                            pd.Timestamp(2016, 4, 15),
                            pd.Timestamp(2013, 9, 16),
                        )
                    ],
                    names=["a", "b"],
                ),
                columns=[],
            ),
        ),
    ],
)
def test_parse_dates_no_convert_thousands(all_parsers, data, kwargs, expected):
    # see gh-14066
    parser = all_parsers

    if parser.engine == "pyarrow":
        msg = "The 'thousands' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(StringIO(data), thousands=".", **kwargs)
        return

    result = parser.read_csv(StringIO(data), thousands=".", **kwargs)
    tm.assert_frame_equal(result, expected)


def test_parse_date_column_with_empty_string(all_parsers):
    # see gh-6428
    parser = all_parsers
    data = "case,opdate\n7,10/18/2006\n7,10/18/2008\n621, "
    result = parser.read_csv(StringIO(data), parse_dates=["opdate"])

    expected_data = [[7, "10/18/2006"], [7, "10/18/2008"], [621, " "]]
    expected = pd.DataFrame(expected_data, columns=["case", "opdate"])
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "data,expected",
    [
        (
            "a\n135217135789158401\n1352171357E+5",
            [135217135789158401, 135217135700000],
        ),
        (
            "a\n99999999999\n123456789012345\n1234E+0",
            [99999999999, 123456789012345, 1234],
        ),
    ],
)
@pytest.mark.parametrize("parse_dates", [True, False])
def test_parse_date_float(all_parsers, data, expected, parse_dates):
    # see gh-2697
    #
    # Date parsing should fail, so we leave the data untouched
    # (i.e. float precision should remain unchanged).
    parser = all_parsers

    result = parser.read_csv(StringIO(data), parse_dates=parse_dates)
    expected = pd.DataFrame({"a": expected}, dtype="float64")
    tm.assert_frame_equal(result, expected)


def test_parse_timezone(all_parsers):
    # see gh-22256
    parser = all_parsers
    data = """dt,val
              2018-01-04 09:01:00+09:00,23350
              2018-01-04 09:02:00+09:00,23400
              2018-01-04 09:03:00+09:00,23400
              2018-01-04 09:04:00+09:00,23400
              2018-01-04 09:05:00+09:00,23400"""
    result = parser.read_csv(StringIO(data), parse_dates=["dt"])

    dti = date_range(
        start="2018-01-04 09:01:00",
        end="2018-01-04 09:05:00",
        freq="1min",
        tz=timezone(timedelta(minutes=540)),
        unit="us",
    )._with_freq(None)
    expected_data = {"dt": dti, "val": [23350, 23400, 23400, 23400, 23400]}

    expected = pd.DataFrame(expected_data)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "date_string",
    ["32/32/2019", "02/30/2019", "13/13/2019", "13/2019", "a3/11/2018", "10/11/2o17"],
)
def test_invalid_parse_delimited_date(all_parsers, date_string):
    parser = all_parsers
    expected = pd.DataFrame({0: [date_string]}, dtype="str")
    result = parser.read_csv(
        StringIO(date_string),
        header=None,
        parse_dates=[0],
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "date_string,dayfirst,expected",
    [
        # %d/%m/%Y; month > 12 thus replacement
        ("13/02/2019", True, datetime(2019, 2, 13)),
        # %m/%d/%Y; day > 12 thus there will be no replacement
        ("02/13/2019", False, datetime(2019, 2, 13)),
        # %d/%m/%Y; dayfirst==True thus replacement
        ("04/02/2019", True, datetime(2019, 2, 4)),
    ],
)
def test_parse_delimited_date_swap_no_warning(
    all_parsers, date_string, dayfirst, expected, request
):
    parser = all_parsers
    expected = pd.DataFrame({0: [expected]}, dtype="datetime64[us]")
    if parser.engine == "pyarrow" and dayfirst:
        msg = "The 'dayfirst' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(
                StringIO(date_string), header=None, dayfirst=dayfirst, parse_dates=[0]
            )
        return

    result = parser.read_csv(
        StringIO(date_string), header=None, dayfirst=dayfirst, parse_dates=[0]
    )
    tm.assert_frame_equal(result, expected)


# ArrowInvalid: CSV parse error: Empty CSV file or block: cannot infer number of columns
@skip_pyarrow
@pytest.mark.parametrize(
    "date_string,dayfirst,expected",
    [
        # %d/%m/%Y; month > 12
        ("13/02/2019", False, datetime(2019, 2, 13)),
        # %m/%d/%Y; day > 12
        ("02/13/2019", True, datetime(2019, 2, 13)),
    ],
)
def test_parse_delimited_date_swap_with_warning(
    all_parsers, date_string, dayfirst, expected
):
    parser = all_parsers
    expected = pd.DataFrame({0: [expected]}, dtype="datetime64[us]")
    warning_msg = (
        "Parsing dates in .* format when dayfirst=.* was specified. "
        "Pass `dayfirst=.*` or specify a format to silence this warning."
    )
    result = parser.read_csv_check_warnings(
        UserWarning,
        warning_msg,
        StringIO(date_string),
        header=None,
        dayfirst=dayfirst,
        parse_dates=[0],
    )
    tm.assert_frame_equal(result, expected)


def test_parse_multiple_delimited_dates_with_swap_warnings():
    # GH46210
    with pytest.raises(
        ValueError,
        match=(
            r'^time data "31/05/2000" doesn\'t match format "%m/%d/%Y". '
            r"You might want to try:"
        ),
    ):
        pd.to_datetime(["01/01/2000", "31/05/2000", "31/05/2001", "01/02/2000"])


# ArrowKeyError: Column 'fdate1' in include_columns does not exist in CSV file
@skip_pyarrow
@pytest.mark.parametrize(
    "names, usecols, parse_dates, missing_cols",
    [
        (None, ["val"], ["date", "time"], "date, time"),
        (None, ["val"], [0, "time"], "time"),
        (["date1", "time1", "temperature"], None, ["date", "time"], "date, time"),
        (
            ["date1", "time1", "temperature"],
            ["date1", "temperature"],
            ["date1", "time"],
            "time",
        ),
    ],
)
def test_missing_parse_dates_column_raises(
    all_parsers, names, usecols, parse_dates, missing_cols
):
    # gh-31251 column names provided in parse_dates could be missing.
    parser = all_parsers
    content = StringIO("date,time,val\n2020-01-31,04:20:32,32\n")
    msg = f"Missing column provided to 'parse_dates': '{missing_cols}'"

    with pytest.raises(ValueError, match=msg):
        parser.read_csv(
            content, sep=",", names=names, usecols=usecols, parse_dates=parse_dates
        )


@xfail_pyarrow  # names shorter than columns produces wrong shape (not parse_dates)
def test_date_parser_and_names(all_parsers):
    # GH#33699
    parser = all_parsers
    data = StringIO("""x,y\n1,2""")
    warn = UserWarning
    if parser.engine == "pyarrow":
        # Pandas4Warning for passing a Manager object
        warn = (UserWarning, Pandas4Warning)
    result = parser.read_csv_check_warnings(
        warn,
        "Could not infer format",
        data,
        parse_dates=["B"],
        names=["B"],
    )
    expected = pd.DataFrame({"B": ["y", "2"]}, index=["x", "1"])
    tm.assert_frame_equal(result, expected)


def test_date_parser_multiindex_columns(all_parsers):
    parser = all_parsers
    data = """a,b
1,2
2019-12-31,6"""
    if parser.engine == "pyarrow":
        with pytest.raises(ValueError, match="does not support a list of integers"):
            parser.read_csv(StringIO(data), parse_dates=[("a", "1")], header=[0, 1])
        return

    result = parser.read_csv(StringIO(data), parse_dates=[("a", "1")], header=[0, 1])
    expected = pd.DataFrame({("a", "1"): pd.Timestamp("2019-12-31"), ("b", "2"): [6]})
    tm.assert_frame_equal(result, expected)


def test_date_parser_usecols_thousands(all_parsers):
    # GH#39365
    data = """A,B,C
    1,3,20-09-01-01
    2,4,20-09-01-01
    """

    parser = all_parsers

    if parser.engine == "pyarrow":
        # DeprecationWarning for passing a Manager object
        msg = "The 'thousands' option is not supported with the 'pyarrow' engine"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(
                StringIO(data),
                parse_dates=[1],
                usecols=[1, 2],
                thousands="-",
            )
        return

    result = parser.read_csv_check_warnings(
        UserWarning,
        "Could not infer format",
        StringIO(data),
        parse_dates=[1],
        usecols=[1, 2],
        thousands="-",
    )
    expected = pd.DataFrame(
        {"B": [3, 4], "C": [pd.Timestamp("20-09-2001 01:00:00")] * 2}
    )
    tm.assert_frame_equal(result, expected)


def test_dayfirst_warnings():
    # GH 12585

    # CASE 1: valid input
    input = "date\n31/12/2014\n10/03/2011"
    expected = pd.DatetimeIndex(
        ["2014-12-31", "2011-03-10"], dtype="datetime64[us]", freq=None, name="date"
    )
    warning_msg = (
        "Parsing dates in .* format when dayfirst=.* was specified. "
        "Pass `dayfirst=.*` or specify a format to silence this warning."
    )

    # A. dayfirst arg correct, no warning
    res1 = read_csv(
        StringIO(input), parse_dates=["date"], dayfirst=True, index_col="date"
    ).index
    tm.assert_index_equal(expected, res1)

    # B. dayfirst arg incorrect, warning
    with tm.assert_produces_warning(UserWarning, match=warning_msg):
        res2 = read_csv(
            StringIO(input), parse_dates=["date"], dayfirst=False, index_col="date"
        ).index
    tm.assert_index_equal(expected, res2)

    # CASE 2: invalid input
    # cannot consistently process with single format
    # return to user unaltered

    # first in DD/MM/YYYY, second in MM/DD/YYYY
    input = "date\n31/12/2014\n03/30/2011"
    expected = pd.Index(["31/12/2014", "03/30/2011"], dtype="str", name="date")

    # A. use dayfirst=True
    res5 = read_csv(
        StringIO(input), parse_dates=["date"], dayfirst=True, index_col="date"
    ).index
    tm.assert_index_equal(expected, res5)

    # B. use dayfirst=False
    with tm.assert_produces_warning(UserWarning, match=warning_msg):
        res6 = read_csv(
            StringIO(input), parse_dates=["date"], dayfirst=False, index_col="date"
        ).index
    tm.assert_index_equal(expected, res6)


@pytest.mark.parametrize(
    "date_string, dayfirst",
    [
        pytest.param(
            "31/1/2014",
            False,
            id="second date is single-digit",
        ),
        pytest.param(
            "1/31/2014",
            True,
            id="first date is single-digit",
        ),
    ],
)
def test_dayfirst_warnings_no_leading_zero(date_string, dayfirst):
    # GH47880
    initial_value = f"date\n{date_string}"
    expected = pd.DatetimeIndex(
        ["2014-01-31"], dtype="datetime64[us]", freq=None, name="date"
    )
    warning_msg = (
        "Parsing dates in .* format when dayfirst=.* was specified. "
        "Pass `dayfirst=.*` or specify a format to silence this warning."
    )
    with tm.assert_produces_warning(UserWarning, match=warning_msg):
        res = read_csv(
            StringIO(initial_value),
            parse_dates=["date"],
            index_col="date",
            dayfirst=dayfirst,
        ).index
    tm.assert_index_equal(expected, res)


@skip_pyarrow  # CSV parse error: Expected 3 columns, got 4
def test_infer_first_column_as_index(all_parsers):
    # GH#11019
    parser = all_parsers
    data = "a,b,c\n1970-01-01,2,3,4"
    result = parser.read_csv(
        StringIO(data),
        parse_dates=["a"],
    )
    expected = pd.DataFrame({"a": "2", "b": 3, "c": 4}, index=["1970-01-01"])
    tm.assert_frame_equal(result, expected)


def test_replace_nans_before_parsing_dates(all_parsers):
    # GH#26203
    parser = all_parsers
    data = """Test
2012-10-01
0
2015-05-15
#
2017-09-09
"""
    if parser.engine == "pyarrow":
        msg = "The pyarrow engine doesn't support passing a dict for na_values"
        with pytest.raises(ValueError, match=msg):
            parser.read_csv(
                StringIO(data),
                na_values={"Test": ["#", "0"]},
                parse_dates=["Test"],
                date_format="%Y-%m-%d",
            )
        return

    result = parser.read_csv(
        StringIO(data),
        na_values={"Test": ["#", "0"]},
        parse_dates=["Test"],
        date_format="%Y-%m-%d",
    )
    expected = pd.DataFrame(
        {
            "Test": [
                pd.Timestamp("2012-10-01"),
                pd.NaT,
                pd.Timestamp("2015-05-15"),
                pd.NaT,
                pd.Timestamp("2017-09-09"),
            ]
        },
        dtype="M8[us]",
    )
    tm.assert_frame_equal(result, expected)


def test_parse_dates_and_string_dtype(all_parsers):
    # GH#34066
    parser = all_parsers
    data = """a,b
1,2019-12-31
"""
    result = parser.read_csv(StringIO(data), dtype="string", parse_dates=["b"])
    expected = pd.DataFrame({"a": ["1"], "b": [pd.Timestamp("2019-12-31")]})
    expected["a"] = expected["a"].astype("string")
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "value, expected_dtype",
    [
        ("2019-12-31", "M8[us]"),
        ("2019-12-31T00:00:00+02:00", "datetime64[us, UTC+02:00]"),
    ],
)
@pytest.mark.parametrize("dtype", [str, object, "string", "category"])
@pytest.mark.parametrize("parse_dates", [["b"], [1]])
def test_parse_dates_with_dtype_for_same_column(
    request, all_parsers, dtype, parse_dates, value, expected_dtype
):
    # GH#57512
    parser = all_parsers
    if parser.engine == "pyarrow" and dtype == "category" and "+" in value:
        # pyarrow parses these timestamps itself and converts them to UTC
        request.applymarker(pytest.mark.xfail(reason="offset becomes UTC"))
    data = f"a,b\nx,{value}\ny,\n"
    result = parser.read_csv(
        StringIO(data), dtype={"b": dtype}, parse_dates=parse_dates
    )
    expected = pd.DataFrame(
        {"a": ["x", "y"], "b": pd.DatetimeIndex([value, None], dtype=expected_dtype)}
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype", [str, object, "string"])
@pytest.mark.parametrize("parse_dates", [["b"], [1]])
def test_parse_dates_with_scalar_string_dtype(request, all_parsers, dtype, parse_dates):
    # GH#57512
    parser = all_parsers
    if (
        parser.engine == "pyarrow"
        and dtype is str
        and pa_version_under25p0
        and not using_string_dtype()
    ):
        # the missing value becomes the string "None" before dates are parsed
        request.applymarker(pytest.mark.xfail(reason="dtype applied first"))
    data = "a,b\nx,2019-12-31\ny,\n"
    result = parser.read_csv(StringIO(data), dtype=dtype, parse_dates=parse_dates)
    expected = pd.Series(
        pd.DatetimeIndex(["2019-12-31", None], dtype="M8[us]"), name="b"
    )
    tm.assert_series_equal(result["b"], expected)


@pytest.mark.parametrize(
    "value, expected_dtype",
    [
        ("2019-12-31", "M8[us]"),
        ("2019-12-31T00:00:00+02:00", "datetime64[us, UTC+02:00]"),
    ],
)
@pytest.mark.parametrize("dtype", [str, object, "string", "category", "int64"])
@pytest.mark.parametrize("index_col", ["b", 1])
def test_parse_dates_index_col_with_dtype(
    request, all_parsers, dtype, index_col, value, expected_dtype
):
    # GH#57512
    parser = all_parsers
    if parser.engine == "pyarrow" and dtype == "category" and "+" in value:
        # pyarrow parses these timestamps itself and converts them to UTC
        request.applymarker(pytest.mark.xfail(reason="offset becomes UTC"))
    if parser.engine == "pyarrow" and dtype == "int64":
        # pyarrow applies a numeric dtype before parsing dates
        request.applymarker(pytest.mark.xfail(reason="dtype applied first"))
    data = f"a,b\nx,{value}\ny,\n"
    result = parser.read_csv(
        StringIO(data), dtype={"b": dtype}, parse_dates=["b"], index_col=index_col
    )
    expected = pd.DataFrame(
        {"a": ["x", "y"]},
        index=pd.DatetimeIndex([value, None], dtype=expected_dtype, name="b"),
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype", [str, object, "string", "category"])
def test_parse_dates_multiindex_col_with_dtype(all_parsers, dtype):
    # GH#57512
    parser = all_parsers
    data = "a,b,c\nx,2019-12-31,1\ny,,2\n"
    result = parser.read_csv(
        StringIO(data), dtype={"b": dtype}, parse_dates=["b"], index_col=[0, 1]
    )
    expected = pd.DatetimeIndex(["2019-12-31", None], dtype="M8[us]", name="b")
    tm.assert_index_equal(result.index.get_level_values(1), expected)


@pytest.mark.parametrize("values", [[1, 2], [1.5, 2.5], [True, False]])
@pytest.mark.parametrize("index_col", [0, "idx"])
def test_parse_dates_true_non_date_index(all_parsers, values, index_col):
    # GH#71873 an index column that fails to parse as dates keeps its dtype
    parser = all_parsers
    data = f"idx,a\n{values[0]},0\n{values[1]},1"
    result = parser.read_csv_check_warnings(
        UserWarning,
        "Could not infer format",
        StringIO(data),
        index_col=index_col,
        parse_dates=True,
    )
    expected = pd.DataFrame({"a": [0, 1]}, index=pd.Index(values, name="idx"))
    tm.assert_frame_equal(result, expected)


def test_parse_dates_true_multiindex_non_date_level(all_parsers):
    # GH#71873
    parser = all_parsers
    data = "d,id,v\n2020-01-01,1,10\n2020-01-02,2,20"
    result = parser.read_csv_check_warnings(
        UserWarning,
        "Could not infer format",
        StringIO(data),
        index_col=[0, 1],
        parse_dates=True,
    )
    expected = pd.MultiIndex.from_arrays(
        [pd.DatetimeIndex(["2020-01-01", "2020-01-02"], dtype="M8[us]"), [1, 2]],
        names=["d", "id"],
    )
    tm.assert_index_equal(result.index, expected)


@pytest.mark.parametrize(
    "values, date_format",
    [(["2020-01-01", "2020-01-02"], "%d/%m/%Y"), (["10:00:00", "11:30:00"], "%Y")],
)
@pytest.mark.parametrize("parse_dates", [True, ["idx"]])
@pytest.mark.parametrize("dtype", [None, "category"])
def test_parse_dates_index_format_mismatch(
    all_parsers, values, date_format, parse_dates, dtype
):
    # GH#71873 date/time values that fail to parse stay as text
    parser = all_parsers
    data = f"idx,a\n{values[0]},0\n{values[1]},1"
    result = parser.read_csv(
        StringIO(data),
        index_col="idx",
        parse_dates=parse_dates,
        date_format=date_format,
        dtype=None if dtype is None else {"idx": dtype},
    )
    expected = pd.DataFrame(
        {"a": [0, 1]}, index=pd.Index(values, name="idx", dtype=dtype)
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("parse_dates", [True, ["idx"]])
def test_parse_dates_bool_index_with_na(pyarrow_parser_only, parse_dates):
    # GH#71873
    parser = pyarrow_parser_only
    data = "idx,a\ntrue,0\n,1"
    result = parser.read_csv(StringIO(data), index_col="idx", parse_dates=parse_dates)
    expected = parser.read_csv(StringIO(data), index_col="idx")
    tm.assert_frame_equal(result, expected)


def test_parse_dot_separated_dates(all_parsers):
    # https://github.com/pandas-dev/pandas/issues/2586
    parser = all_parsers
    data = """a,b
27.03.2003 14:55:00.000,1
03.08.2003 15:20:00.000,2"""
    expected_index = pd.DatetimeIndex(
        ["2003-03-27 14:55:00", "2003-08-03 15:20:00"],
        dtype="datetime64[us]",
        name="a",
    )
    msg = r"when dayfirst=False \(the default\) was specified"
    result = parser.read_csv_check_warnings(
        UserWarning,
        msg,
        StringIO(data),
        parse_dates=True,
        index_col=0,
        raise_on_extra_warnings=False,
    )
    expected = pd.DataFrame({"b": [1, 2]}, index=expected_index)
    tm.assert_frame_equal(result, expected)


def test_parse_dates_dict_format(all_parsers):
    # GH#51240
    parser = all_parsers
    data = """a,b
2019-12-31,31-12-2019
2020-12-31,31-12-2020"""

    result = parser.read_csv(
        StringIO(data),
        date_format={"a": "%Y-%m-%d", "b": "%d-%m-%Y"},
        parse_dates=["a", "b"],
    )
    expected = pd.DataFrame(
        {
            "a": [pd.Timestamp("2019-12-31"), pd.Timestamp("2020-12-31")],
            "b": [pd.Timestamp("2019-12-31"), pd.Timestamp("2020-12-31")],
        },
        dtype="M8[us]",
    )
    tm.assert_frame_equal(result, expected)


def test_parse_dates_dict_format_index(all_parsers):
    # GH#51240
    parser = all_parsers
    data = """a,b
2019-12-31,31-12-2019
2020-12-31,31-12-2020"""

    result = parser.read_csv(
        StringIO(data), date_format={"a": "%Y-%m-%d"}, parse_dates=True, index_col=0
    )
    expected = pd.DataFrame(
        {
            "b": ["31-12-2019", "31-12-2020"],
        },
        index=pd.Index(
            [pd.Timestamp("2019-12-31"), pd.Timestamp("2020-12-31")], name="a"
        ),
    )
    tm.assert_frame_equal(result, expected)


def test_parse_dates_date_format_np_str(all_parsers):
    # GH#72491 the column used to be left unparsed
    parser = all_parsers
    data = "a\n2020/01/02\n"
    result = parser.read_csv(
        StringIO(data), parse_dates=["a"], date_format=np.str_("%Y/%m/%d")
    )
    expected = parser.read_csv(
        StringIO(data), parse_dates=["a"], date_format="%Y/%m/%d"
    )
    tm.assert_frame_equal(result, expected)


def test_parse_dates_arrow_engine(all_parsers):
    # GH#53295
    parser = all_parsers
    data = """a,b
2000-01-01 00:00:00,1
2000-01-01 00:00:01,1"""

    result = parser.read_csv(StringIO(data), parse_dates=["a"])
    expected = pd.DataFrame(
        {
            "a": [
                pd.Timestamp("2000-01-01 00:00:00"),
                pd.Timestamp("2000-01-01 00:00:01"),
            ],
            "b": 1,
        }
    )
    if parser.engine == "pyarrow":
        expected["a"] = expected["a"].astype("M8[s]")
    tm.assert_frame_equal(result, expected)


def test_parse_dates_gmt_timezone(all_parsers):
    # GH#68193 the "GMT" spelling used to survive inference as a literal, so the
    #  column came back naive where the "UTC" spelling was tz-aware
    parser = all_parsers
    data = "a\n2020-01-15 08:30:00 GMT\n2020-01-15 09:30:00 GMT"

    result = parser.read_csv(StringIO(data), parse_dates=["a"])
    expected = pd.DataFrame(
        {"a": pd.to_datetime(["2020-01-15 08:30", "2020-01-15 09:30"], utc=True)}
    )
    tm.assert_frame_equal(result, expected)


# pyarrow normalizes mixed offsets to UTC; reading as strings to preserve them
# would change the resolution of cleanly-parsed datetimes (see
# test_parse_dates_arrow_engine), so this divergence is left for a follow-up.
@xfail_pyarrow  # returns datetime64[s, UTC] instead of the original strings
def test_from_csv_with_mixed_offsets(all_parsers):
    parser = all_parsers
    data = "a\n2020-01-01T00:00:00+01:00\n2020-01-01T00:00:00+00:00"
    result = parser.read_csv(StringIO(data), parse_dates=["a"])["a"]
    expected = pd.Series(
        [
            "2020-01-01T00:00:00+01:00",
            "2020-01-01T00:00:00+00:00",
        ],
        name="a",
        index=[0, 1],
    )
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "data",
    [
        "a\n2020-01-01\n2020-01-02\n",
        "a\n2020-01-01 00:00:00\n2020-01-02 01:02:03\n",
        "a\n2020-01-01 00:00:00.123\n2020-01-02 04:05:06.789\n",
        "a\n2020-01-01 00:00:00.123456789\n2020-01-02 00:00:00.000000001\n",
        "a\n2020-01-01T00:00:00Z\n2020-01-02T03:00:00Z\n",
        "a\n2020-01-01T00:00:00+05:00\n2020-01-02T03:00:00+05:00\n",
        "a\nNaT\n2020-01-02\n",
        "a,b\n,1\n2020-01-02,2\n",
        "a,b\n,1\n,2\n",
        # mixed ISO layouts: to_datetime infers one format from the first
        # value and rejects the rest, leaving strings
        "a\n2020-01-01\n2020-01-02 10:00\n",
        "a\n2020-01-01 00:00:00.123456789\n2020-01-02\n",
        "a\n2020-01-01T00:00:00Z\n2020-01-02T00:00:00+00:00\n",
        # non-ISO goes through the object path
        "a\n01/02/2020\n01/03/2020\n",
    ],
)
@pytest.mark.parametrize("low_memory", [False, True])
@pytest.mark.parametrize("dtype_backend", [lib.no_default, "numpy_nullable", "pyarrow"])
def test_parse_dates_c_fastpath_matches_python_engine(data, low_memory, dtype_backend):
    # GH#65353 the C parser parses ISO8601 parse_dates columns directly to
    # datetime64; results must match the slow path
    if dtype_backend == "pyarrow":
        pytest.importorskip("pyarrow")
    result = read_csv(
        StringIO(data),
        parse_dates=["a"],
        engine="c",
        low_memory=low_memory,
        dtype_backend=dtype_backend,
    )
    expected = read_csv(
        StringIO(data), parse_dates=["a"], engine="python", dtype_backend=dtype_backend
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "data",
    [
        "a\n2020-01-01\n2020-01-02 10:00\n",
        # second value bumps the inferred resolution mid-column
        "a\n2020-01-02\n2020-01-01 00:00:00.123456789\n",
        # an aware value followed by a naive one stays unparsed
        "a\n2024-04-22 17:15+05:30\n2024-02-19 12:19\n",
        "a\n2024-04-22T17Z\n2024-02-19T12\n",
        "a\n2024-04-22 05:46:33+05:30\n2024-02-19 21:32:05.000000\n",
    ],
)
@pytest.mark.parametrize("low_memory", [False, True])
def test_parse_dates_c_fastpath_iso8601_format_matches_python_engine(data, low_memory):
    # GH#65353 with date_format="ISO8601", mixed ISO layouts parse per-row
    kwargs = {"parse_dates": ["a"], "date_format": "ISO8601"}
    result = read_csv(StringIO(data), engine="c", low_memory=low_memory, **kwargs)
    expected = read_csv(StringIO(data), engine="python", **kwargs)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("low_memory", [False, True])
def test_parse_dates_c_fastpath_embedded_nul(low_memory):
    # GH#65353 an embedded NUL after a valid ISO prefix must not be silently
    # truncated to a parsed datetime; the column stays strings like the
    # object path (which warns: the NUL word defeats format inference)
    data = b"a,b\n2020-01-01\x00X,1\n2020-01-02,2\n"
    with tm.assert_produces_warning(UserWarning, match="Could not infer format"):
        result = read_csv(
            BytesIO(data), parse_dates=["a"], engine="c", low_memory=low_memory
        )
    with tm.assert_produces_warning(UserWarning, match="Could not infer format"):
        expected = read_csv(BytesIO(data), parse_dates=["a"], engine="python")
    tm.assert_frame_equal(result, expected)
    assert result["a"].tolist() == ["2020-01-01\x00X", "2020-01-02"]


@pytest.mark.parametrize("low_memory", [False, True])
def test_parse_dates_c_fastpath_usecols_integer_colspec(low_memory):
    # GH#65353 integer parse_dates colspecs are positions within usecols,
    # not the full table
    data = "a,b,c,d\n1,2020-01-01,x,2020-02-01\n2,2020-01-02,y,2020-02-02\n"
    kwargs = {"usecols": [1, 3], "parse_dates": [1]}
    result = read_csv(StringIO(data), engine="c", low_memory=low_memory, **kwargs)
    expected = read_csv(StringIO(data), engine="python", **kwargs)
    tm.assert_frame_equal(result, expected)
    assert result["d"].dtype.kind == "M"


@pytest.mark.parametrize("low_memory", [False, True])
def test_parse_dates_c_fastpath_out_of_bounds_offset(low_memory):
    # GH#65353 shifting this value to UTC overflows datetime64[ns]; the fastpath
    # must not silently wrap it to a bogus in-bounds datetime. Like any
    # unparsable parse_dates value it falls back to the raw strings, matching
    # the python engine.
    data = "a\n2262-04-11T20:00:00.000000000-11:00\n"
    result = read_csv(StringIO(data), parse_dates=["a"], low_memory=low_memory)["a"]
    expected = read_csv(StringIO(data), parse_dates=["a"], engine="python")["a"]
    tm.assert_series_equal(result, expected)
    assert result.iloc[0] == "2262-04-11T20:00:00.000000000-11:00"


@pytest.mark.parametrize("low_memory", [False, True])
def test_parse_dates_c_fastpath_nat_sentinel(low_memory):
    # GH#66510 this renders onto iNaT, which the fastpath cannot tell apart from
    # a missing value. It falls back to the raw strings like any other date the
    # fastpath cannot represent, rather than emitting a bogus NaT.
    data = "a\n1677-09-21 00:12:43.145224192\n"
    result = read_csv(StringIO(data), parse_dates=["a"], low_memory=low_memory)["a"]
    expected = read_csv(StringIO(data), parse_dates=["a"], engine="python")["a"]
    tm.assert_series_equal(result, expected)
    assert result.iloc[0] == "1677-09-21 00:12:43.145224192"


@pytest.mark.parametrize("low_memory", [False, True])
def test_parse_dates_c_fastpath_nat_sentinel_shifts_into_range(low_memory):
    # GH#66510 the wall time renders onto iNaT but the westward shift moves it
    # back in bounds, so the column still parses
    data = "a\n1677-09-21 00:12:43.145224192-01:00\n"
    result = read_csv(StringIO(data), parse_dates=["a"], low_memory=low_memory)["a"]
    expected = read_csv(StringIO(data), parse_dates=["a"], engine="python")["a"]
    tm.assert_series_equal(result, expected)
    assert result.array.asi8[0] == -(2**63) + 3600 * 10**9


@pytest.mark.parametrize("low_memory", [False, True])
def test_parse_dates_c_fastpath_nat_sentinel_neighbour(low_memory):
    # GH#66510 one nanosecond later is representable and must still parse
    data = "a\n1677-09-21 00:12:43.145224193\n"
    result = read_csv(StringIO(data), parse_dates=["a"], low_memory=low_memory)["a"]
    assert result.iloc[0] == pd.Timestamp("1677-09-21 00:12:43.145224193")


def _multichunk_csv(date_strings):
    # wide enough that 20k rows span several low_memory chunks
    num_extra_cols = 63
    tail = ",".join(["1"] * num_extra_cols)
    header = ",".join(["a"] + [f"c{i}" for i in range(num_extra_cols)])
    lines = [header] + [f"{val},{tail}" for val in date_strings]
    return "\n".join(lines) + "\n"


def test_parse_dates_low_memory_iso_then_non_iso_chunks():
    # GH#65353 with low_memory, a non-ISO value in a later chunk must not
    # leave earlier chunks datetime-parsed (and later re-stringified)
    date_strings = [f"2020-01-{(i % 28) + 1:02d}" for i in range(19_999)]
    date_strings.append("not-a-date")
    data = _multichunk_csv(date_strings)

    with tm.assert_produces_warning(None):
        result = read_csv(StringIO(data), parse_dates=["a"], low_memory=True)["a"]
    assert result.tolist() == date_strings


def test_parse_dates_low_memory_iso_then_mismatched_layout_chunks():
    # GH#65353 a later chunk whose layout deviates from the inferred format
    # must also restore the whole column to the raw strings
    date_strings = [f"2020-01-{(i % 28) + 1:02d}" for i in range(19_999)]
    date_strings.append("2020-01-02 10:00")
    data = _multichunk_csv(date_strings)

    with tm.assert_produces_warning(None):
        result = read_csv(StringIO(data), parse_dates=["a"], low_memory=True)["a"]
    assert result.tolist() == date_strings


@pytest.mark.parametrize("position", ["first", "last"])
def test_parse_dates_low_memory_embedded_nul_chunks(position):
    # GH#65353 an embedded-NUL value in any chunk keeps the whole column on
    # the string path with the NUL preserved, whether the fastpath bails
    # before converting anything ("first") or rebuilds earlier chunks from
    # receipts ("last")
    date_strings = [f"2020-01-{(i % 28) + 1:02d}" for i in range(19_999)]
    # unique date prefix: avoids the NUL-terminated intern-table collision
    # in _string_box_utf8, which is not under test here
    nul_value = "2021-06-15\x00X"
    if position == "first":
        date_strings.insert(0, nul_value)
    else:
        date_strings.append(nul_value)
    data = _multichunk_csv(date_strings)

    # leading NUL word defeats to_datetime's format inference, which warns
    warn = UserWarning if position == "first" else None
    with tm.assert_produces_warning(warn, match="Could not infer format"):
        result = read_csv(StringIO(data), parse_dates=["a"], low_memory=True)["a"]
    assert result.tolist() == date_strings


def test_parse_dates_low_memory_multichunk_datetimes():
    # GH#65353 an all-ISO column spanning several low_memory chunks parses
    # identically to a non-chunked read
    date_strings = [f"2020-01-{(i % 28) + 1:02d}" for i in range(20_000)]
    data = _multichunk_csv(date_strings)

    result = read_csv(StringIO(data), parse_dates=["a"], low_memory=True)["a"]
    expected = read_csv(StringIO(data), parse_dates=["a"], low_memory=False)["a"]
    tm.assert_series_equal(result, expected)
    assert result.dtype == "M8[us]"


def test_parse_dates_low_memory_iso8601_reso_bump_across_chunks():
    # GH#65353 with date_format="ISO8601", a higher-resolution value in a
    # later chunk upcasts the whole column losslessly
    date_strings = [f"2020-01-{(i % 28) + 1:02d}" for i in range(19_999)]
    date_strings.append("2020-01-02 00:00:00.123456789")
    data = _multichunk_csv(date_strings)

    class UnseekableStringIO(StringIO):
        # a seekable source re-reads the column rather than concatenating its
        # chunks, see GH#68706
        def seekable(self) -> bool:
            return False

    kwargs = {"parse_dates": ["a"], "date_format": "ISO8601"}
    result = read_csv(UnseekableStringIO(data), low_memory=True, **kwargs)["a"]
    expected = read_csv(StringIO(data), low_memory=False, **kwargs)["a"]
    tm.assert_series_equal(result, expected)
    assert result.dtype == "M8[ns]"


@pytest.mark.parametrize(
    "values, kwargs",
    [
        (["2023-12-31 12:34:56", "2000-01-01 01:23:45"], {}),
        (["2023-12-31 12:34:56", ""], {}),
        (["2023-12-31 12:34:56Z", "2000-01-01 01:23:45Z"], {}),
        (["12/31/2023", "01/02/2000"], {}),
        (["31|12|2023", "02|01|2000"], {"date_format": "%d|%m|%Y"}),
        # the date parsing wins over a non-datetime dtype, see GH#57512
        (["12/31/2023", "01/02/2000"], {"dtype": {"a": "str"}}),
    ],
)
@pytest.mark.parametrize("column", ["a", 0])
def test_parse_dates_dtype_backend_pyarrow(all_parsers, values, kwargs, column):
    # GH#55422
    pytest.importorskip("pyarrow")
    parser = all_parsers
    data = "a,b\n" + "".join(f"{value},1\n" for value in values)
    result = parser.read_csv(
        StringIO(data), parse_dates=[column], dtype_backend="pyarrow", **kwargs
    )
    expected = parser.read_csv(StringIO(data), parse_dates=[column], **kwargs)
    assert expected["a"].dtype.kind == "M"
    expected = expected.convert_dtypes(dtype_backend="pyarrow")
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "dtype",
    [
        {"b": "datetime64[ns, UTC]"},
        {1: "datetime64[ns, UTC]"},
        defaultdict(
            lambda: "datetime64[ns, UTC]", {"c": "timestamp[us, UTC][pyarrow]"}
        ),
    ],
)
@pytest.mark.parametrize("usecols", [None, [1, 2]])
def test_parse_dates_dtype_backend_pyarrow_explicit_dtype(
    c_parser_only, dtype, usecols
):
    # GH#55422 an explicit datetime dtype takes precedence over dtype_backend
    pytest.importorskip("pyarrow")
    data = "a,b,c\n2020-01-03 00:00Z,2020-01-01 00:00Z,2020-01-02 00:00Z\n"
    result = c_parser_only.read_csv(
        StringIO(data),
        parse_dates=["b", "c"],
        dtype=dtype,
        dtype_backend="pyarrow",
        usecols=usecols,
    )
    assert result["b"].dtype == "datetime64[ns, UTC]"
    assert result["c"].dtype == "timestamp[us, tz=UTC][pyarrow]"
    assert result["b"].tolist() == [pd.Timestamp("2020-01-01", tz="UTC")]
    assert result["c"].tolist() == [pd.Timestamp("2020-01-02", tz="UTC")]


@pytest.mark.parametrize("unit", ["us", "ns"])
@pytest.mark.parametrize("value", ["2020-01-01 00:00Z", "01/01/2020 00:00Z"])
def test_parse_dates_dtype_backend_pyarrow_datetime64_dtype(all_parsers, unit, value):
    # GH#55422 the python engine does not apply the unit, but none returns pyarrow
    pytest.importorskip("pyarrow")
    result = all_parsers.read_csv(
        StringIO(f"a,b\n{value},1\n"),
        parse_dates=["a"],
        dtype={"a": f"datetime64[{unit}, UTC]"},
        dtype_backend="pyarrow",
    )
    assert isinstance(result["a"].dtype, pd.DatetimeTZDtype)
    assert result["a"].tolist() == [pd.Timestamp("2020-01-01", tz="UTC")]


@pytest.mark.parametrize(
    "dtype",
    [
        {"a": "timestamp[ms][pyarrow]"},
        {0: "timestamp[ms][pyarrow]"},
        "timestamp[ms][pyarrow]",
    ],
)
def test_parse_dates_dtype_backend_pyarrow_arrow_dtype(all_parsers, dtype):
    # GH#55422 not every engine applies the unit, but none returns datetime64
    pytest.importorskip("pyarrow")
    result = all_parsers.read_csv(
        StringIO("a\n12/31/2023\n01/02/2000\n"),
        parse_dates=["a"],
        dtype=dtype,
        dtype_backend="pyarrow",
    )
    expected = pd.DataFrame(
        {"a": pd.to_datetime(["2023-12-31", "2000-01-02"])},
        dtype=result["a"].dtype,
    )
    assert isinstance(result["a"].dtype, pd.ArrowDtype)
    tm.assert_frame_equal(result, expected)


def test_parse_dates_dtype_backend_pyarrow_duplicate_names(c_parser_only):
    # GH#55422 the dtype given for "a" also applies to the renamed "a.1"
    pytest.importorskip("pyarrow")
    result = c_parser_only.read_csv(
        StringIO("a,a\n2020-01-01 00:00Z,2020-01-02 00:00Z\n"),
        parse_dates=["a", "a.1"],
        dtype={"a": "datetime64[ns, UTC]"},
        dtype_backend="pyarrow",
    )
    expected = pd.DataFrame(
        {
            "a": pd.to_datetime(["2020-01-01"], utc=True),
            "a.1": pd.to_datetime(["2020-01-02"], utc=True),
        },
        dtype="datetime64[ns, UTC]",
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("index_col", ["a", 0])
@pytest.mark.parametrize("parse_dates", [["a"], True])
@pytest.mark.parametrize(
    "offset, dtype",
    [
        ("", "timestamp[us][pyarrow]"),
        (" 00:00+05:00", "timestamp[us, tz=+05:00][pyarrow]"),
    ],
)
def test_parse_dates_index_dtype_backend_pyarrow(
    all_parsers, index_col, parse_dates, offset, dtype
):
    # GH#55422
    pytest.importorskip("pyarrow")
    result = all_parsers.read_csv(
        StringIO(f"a,b\n12/31/2023{offset},1\n01/02/2000{offset},2\n"),
        index_col=index_col,
        parse_dates=parse_dates,
        dtype_backend="pyarrow",
    )
    expected = pd.Index(
        pd.to_datetime([f"2023-12-31{offset}", f"2000-01-02{offset}"]),
        dtype=dtype,
        name="a",
    )
    tm.assert_index_equal(result.index, expected)


@skip_pyarrow  # rows longer than the header are not supported
def test_parse_dates_implicit_index_dtype_backend_pyarrow(all_parsers):
    # GH#55422
    pytest.importorskip("pyarrow")
    result = all_parsers.read_csv(
        StringIO("b\n2023-12-31,1\n2000-01-02,2\n"),
        parse_dates=True,
        dtype_backend="pyarrow",
    )
    expected = pd.Index(
        pd.to_datetime(["2023-12-31", "2000-01-02"]), dtype="timestamp[us][pyarrow]"
    )
    tm.assert_index_equal(result.index, expected)


@pytest.mark.parametrize("dtype", ["datetime64[ns, UTC]", {0: "datetime64[ns, UTC]"}])
def test_parse_dates_implicit_index_explicit_dtype(c_parser_only, dtype):
    # GH#55422 an explicit datetime dtype takes precedence over dtype_backend
    pytest.importorskip("pyarrow")
    result = c_parser_only.read_csv(
        StringIO("b\n2020-01-01 10:00Z,2020-01-01 10:00Z\n"),
        parse_dates=True,
        dtype=dtype,
        dtype_backend="pyarrow",
    )
    expected = pd.DatetimeIndex(["2020-01-01 10:00"], dtype="datetime64[ns, UTC]")
    tm.assert_index_equal(result.index, expected)


def test_parse_dates_dtype_position_out_of_range(c_parser_only):
    # GH#55422 looking up the dtype of a parse_dates column ignores other keys
    pytest.importorskip("pyarrow")
    result = c_parser_only.read_csv(
        StringIO("a,b\n2020-01-01,1\n"),
        parse_dates=["a"],
        dtype={7: "str"},
        dtype_backend="pyarrow",
    )
    expected = pd.Series(
        [pd.Timestamp("2020-01-01")], dtype="timestamp[us][pyarrow]", name="a"
    )
    tm.assert_series_equal(result["a"], expected)
