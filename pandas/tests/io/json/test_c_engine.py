"""
Tests for ``engine="c"`` of ``to_json`` and ``read_json``.

The tests comparing the ``"c"`` engine with the ``"ujson"`` engine go away with the
latter. Where the engines differ on purpose, the expected result is written out.
"""

import datetime
import decimal
from io import StringIO
import itertools
import json
import re

import numpy as np
import pytest

import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm


def _object_series(values):
    arr = np.empty(len(values), dtype=object)
    arr[:] = values
    return pd.Series(arr)


def _result(func):
    try:
        return func()
    except Exception as err:
        return type(err)


# ----------------------------------------------------------------------
# Writer


@pytest.fixture
def frames():
    floats = np.array([0.1, 1 / 3, 1e16, 1e-7, -0.0, np.nan, np.inf, 5e-324])
    halves = np.array([0.1, 1 / 3, 65504, 1e-7, -0.0, np.nan, np.inf, 6e-8])
    return {
        "numeric": pd.DataFrame(
            {
                "i8": np.array([0, -1, 2**63 - 1, -(2**63), 5, 6, 7, 8]),
                "u8": np.array([0, 1, 2**64 - 1, 3, 4, 5, 6, 7], dtype=np.uint64),
                "f8": floats,
                "f4": floats.astype(np.float32),
                "f2": halves.astype(np.float16),
                "b": [True, False] * 4,
            }
        ),
        "masked": pd.DataFrame(
            {
                "I": pd.array([1, None, 3], dtype="Int64"),
                "F": pd.array([0.1, None, 1e16], dtype="Float32"),
                "B": pd.array([True, None, False], dtype="boolean"),
            }
        ),
        "dates": pd.DataFrame(
            {
                "dt": pd.to_datetime(
                    ["2020-01-02 03:04:05.123456789", None, "1969-07-20 20:17:40.5"]
                ),
                "dt_s": pd.to_datetime(["1600", "2020", "2262"]).as_unit("s"),
                "tz": pd.date_range("2020-03-08", periods=3, freq="17h", tz="UTC"),
                "td": pd.to_timedelta(["1 days 00:00:01.5", None, "-1ns"]),
            },
            index=pd.date_range("2021", periods=3, freq="h"),
        ),
        "strings": pd.DataFrame(
            {
                "s": ['a"b\\c\n/\x01', "é日本😀", None],
                "str": pd.array(["x", None, "ü"], dtype="str"),
                "string": pd.array(["x", None, "ü"], dtype="string"),
                "cat": pd.Categorical(["a", None, "a"]),
                "cat_int": pd.Categorical([1, 2, 1]),
            },
            index=["x", "y", "z"],
        ),
        "objects": pd.DataFrame(
            {
                "o": [{"a": [1, None]}, (1, "x"), decimal.Decimal("1.50")],
                "o2": [b"bytes", {1, 2}, 1 + 2j],
                "o3": [1.5, datetime.date(2020, 1, 2), None],
            }
        ),
        "labels": pd.DataFrame(
            [[1, 2, 3]], columns=pd.Index([True, ("a", 1), 1.5], dtype=object)
        ),
        "empty": pd.DataFrame({"a": pd.Series([], dtype="int64")}),
    }


@pytest.mark.parametrize("name", ["numeric", "masked", "dates", "strings"])
@pytest.mark.parametrize(
    "orient", ["split", "records", "index", "columns", "values", "table"]
)
@pytest.mark.parametrize("date_format", ["epoch", "iso"])
@pytest.mark.parametrize("force_ascii", [True, False])
@pytest.mark.filterwarnings("ignore:'epoch' date format is deprecated")
@pytest.mark.filterwarnings("ignore:The default formatting:FutureWarning")
def test_to_json_matches_ujson(frames, name, orient, date_format, force_ascii):
    if orient == "table" and date_format == "epoch":
        pytest.skip("orient='table' requires date_format='iso'")
    df = frames[name]
    if name == "dates" and orient == "table":
        # timedelta columns are formatted differently, tested below
        df = df.drop(columns="td")
    kwargs = {"orient": orient, "date_format": date_format, "force_ascii": force_ascii}
    expected = df.to_json(double_precision=None, **kwargs)
    result = df.to_json(engine="c", **kwargs)
    assert result == expected


@pytest.mark.parametrize("name", ["objects", "labels", "empty"])
@pytest.mark.parametrize("orient", ["split", "records", "index", "columns", "values"])
@pytest.mark.parametrize("indent", [0, 2])
def test_to_json_matches_ujson_other_frames(frames, name, orient, indent):
    df = frames[name]
    expected = _result(
        lambda: df.to_json(orient=orient, indent=indent, double_precision=None)
    )
    result = _result(lambda: df.to_json(orient=orient, indent=indent, engine="c"))
    assert result == expected


@pytest.mark.parametrize("name", ["numeric", "dates", "strings"])
@pytest.mark.parametrize("orient", ["split", "records", "index", "columns", "values"])
@pytest.mark.filterwarnings("ignore:The default formatting:FutureWarning")
def test_series_to_json_matches_ujson(frames, name, orient):
    for _, ser in frames[name].items():
        for index in [True, False] if orient == "split" else [None]:
            if index is False and not isinstance(ser.dtype, np.dtype):
                # differs, tested below
                continue
            kwargs = {"orient": orient, "index": index, "date_format": "iso"}
            expected = ser.to_json(double_precision=None, **kwargs)
            assert ser.to_json(engine="c", **kwargs) == expected


@pytest.mark.parametrize(
    "obj",
    [
        decimal.Decimal("1E+5"),
        decimal.Decimal("NaN"),
        b"ab",
        frozenset([1]),
        complex("nan"),
        datetime.time(3, 4, 5, 6),
        datetime.datetime(2020, 1, 2, 3, tzinfo=datetime.UTC),
        datetime.timedelta(days=-1, microseconds=1),
        np.datetime64("2020-01-02"),
        np.float32(0.1),
        np.uint64(2**64 - 1),
        np.array([[1, 2], [3, 4]]),
        np.array(["2020", "NaT"], dtype="M8[D]"),
        np.array(5),
        pd.Series([1, None], index=["a", "b"], name="n"),
        pd.DataFrame({"a": [1]}),
        pd.Index([1, 2]),
    ],
    ids=lambda obj: type(obj).__name__,
)
@pytest.mark.parametrize("orient", ["split", "records", "index"])
@pytest.mark.parametrize("as_label", [False, True])
def test_to_json_objects_match_ujson(obj, orient, as_label):
    if as_label and isinstance(obj, (np.ndarray, pd.Series, pd.DataFrame, pd.Index)):
        pytest.skip("not hashable")
    if as_label and pd.isna(obj):
        pytest.skip("missing labels differ, tested below")
    if as_label:
        ser = pd.Series([1], index=pd.Index(_object_series([obj]), dtype=object))
    else:
        ser = _object_series([obj, [obj, {"k": obj}]])
    for date_format in ["iso", "epoch"]:
        kwargs = {"orient": orient, "date_format": date_format}
        expected = _result(lambda: ser.to_json(double_precision=None, **kwargs))
        result = _result(lambda: ser.to_json(engine="c", **kwargs))
        assert result == expected


def test_to_json_default_handler():
    class Unknown:
        x = 1

    class WithToDict:
        def __init__(self, result):
            self.result = result

        def toDict(self):
            return self.result

    ser = _object_series([Unknown(), WithToDict({"a": 1}), 1 + 2j])
    result = ser.to_json(orient="records", default_handler=lambda obj: "x", engine="c")
    assert result == '["x",{"a":1},"x"]'

    # the "ujson" engine writes the attributes of an object, or null
    with pytest.raises(TypeError, match="Unknown is not JSON serializable"):
        ser.to_json(engine="c")
    with pytest.raises(TypeError, match="must return a dict, got int"):
        _object_series([WithToDict(1)]).to_json(engine="c")


@pytest.mark.parametrize(
    "name",
    [
        "numeric",
        "masked",
        "dates",
        "strings",
        "objects",
        "labels",
        "empty",
    ],
)
def test_to_json_lines_matches_ujson(frames, name):
    kwargs = {"orient": "records", "lines": True, "date_format": "iso"}
    df = frames[name]
    expected = _result(lambda: df.to_json(double_precision=None, **kwargs))
    result = _result(lambda: df.to_json(engine="c", **kwargs))
    assert result == expected


@pytest.mark.parametrize(
    "dtype, values",
    [
        ("int8[pyarrow]", [1, None, -128]),
        ("int64[pyarrow]", [2**63 - 1, None, -(2**63)]),
        ("uint64[pyarrow]", [2**64 - 1, None, 0]),
        ("timestamp[ns][pyarrow]", ["2020-01-02 03:04:05.123456789", None, "1969"]),
        ("timestamp[s, tz=US/Eastern][pyarrow]", ["2020-01-02 03:04", None, "1969"]),
    ],
)
@pytest.mark.parametrize("orient", ["split", "records", "index", "columns", "values"])
@pytest.mark.parametrize("date_format", ["epoch", "iso"])
@pytest.mark.filterwarnings("ignore:'epoch' date format is deprecated")
def test_to_json_pyarrow_matches_ujson(dtype, values, orient, date_format):
    pytest.importorskip("pyarrow")
    if dtype.startswith("timestamp"):
        values = pd.to_datetime(values, format="ISO8601")
        if "tz" in dtype:
            values = values.tz_localize("US/Eastern")
    arr = pd.array(values, dtype=dtype)
    # missing labels differ, tested below
    labels = pd.Index(arr[[0, 2]])
    kwargs = {"orient": orient, "date_format": date_format}
    for df in [pd.DataFrame({"a": arr}), pd.DataFrame({"a": [1, 2]}, index=labels)]:
        expected = df.to_json(double_precision=None, **kwargs)
        assert df.to_json(engine="c", **kwargs) == expected


def test_to_json_lines_and_buffers(tmp_path):
    df = pd.DataFrame({"a": [1, 2], "b": ["x", None]})
    expected = df.to_json(orient="records", lines=True)
    assert df.to_json(orient="records", lines=True, engine="c") == expected

    path = tmp_path / "out.json.gz"
    df.to_json(path, orient="records", lines=True, engine="c")
    df.to_json(path, orient="records", lines=True, mode="a", engine="c")
    result = pd.read_json(path, lines=True)
    tm.assert_frame_equal(result, pd.concat([df, df], ignore_index=True))


def test_to_json_indent():
    df = pd.DataFrame({"a": [[], {}], "b": [1.5, None]})
    result = df.to_json(orient="records", indent=2, engine="c")
    assert result == df.to_json(orient="records", indent=2, double_precision=None)
    assert result == (
        "[\n"
        "  {\n"
        '    "a":[\n'
        "\n"
        "    ],\n"
        '    "b":1.5\n'
        "  },\n"
        "  {\n"
        '    "a":{\n'
        "\n"
        "    },\n"
        '    "b":null\n'
        "  }\n"
        "]"
    )


def test_to_json_raises_like_ujson():
    df = pd.DataFrame({"a": [1]}, index=[0])
    with pytest.raises(ValueError, match="columns must be unique"):
        pd.DataFrame([[1, 2]], columns=["a", "a"]).to_json(engine="c")
    with tm.assert_produces_warning(pd.errors.Pandas4Warning, match="'epoch'"):
        with pytest.raises(ValueError, match="date_format='iso'"):
            df.to_json(orient="table", date_format="epoch", engine="c")
    with pytest.raises(UnicodeEncodeError, match="surrogates not allowed"):
        _object_series(["\ud800"]).to_json(engine="c")
    with tm.assert_produces_warning(pd.errors.Pandas4Warning, match="'epoch'"):
        with pytest.raises(pd.errors.OutOfBoundsDatetime, match="requested date_unit"):
            _object_series([datetime.date(1600, 1, 1)]).to_json(
                date_format="epoch", date_unit="ns", engine="c"
            )
    with pytest.raises(ValueError, match="Unable to serialize object to JSON"):
        nested = []
        for _ in range(2000):
            nested = [nested]
        _object_series([nested]).to_json(engine="c")
    with pytest.raises(ValueError, match="engine must be 'ujson' or 'c'"):
        df.to_json(engine="orjson")


def test_to_json_integer_double_precision_raises():
    # deprecated for the "ujson" engine
    df = pd.DataFrame({"a": [0.1]})
    with pytest.raises(ValueError, match="An integer 'double_precision'"):
        df.to_json(double_precision=3, engine="c")
    assert df.to_json(engine="c") == df.to_json(double_precision=None, engine="c")


def test_to_json_period_raises_type_error():
    # the "ujson" engine raises ValueError
    ser = pd.Series(pd.period_range("2020", periods=2, freq="M"))
    with pytest.raises(TypeError, match="Period is not JSON serializable"):
        ser.to_json(engine="c")


@pytest.mark.parametrize(
    "orient, expected",
    [
        ("records", "[{},{}]"),
        ("index", '{"0":{},"1":{}}'),
        ("values", "[[],[]]"),
        ("split", '{"columns":[],"index":[0,1],"data":[[],[]]}'),
        ("columns", "{}"),
    ],
)
def test_to_json_rows_without_columns(orient, expected):
    # the "ujson" engine writes no rows
    assert pd.DataFrame(index=[0, 1]).to_json(orient=orient, engine="c") == expected


@pytest.mark.parametrize("dtype", ["int64", "Int64", "int64[pyarrow]"])
def test_to_json_categorical_integers_with_missing(dtype):
    # the "ujson" engine writes floats
    if "pyarrow" in dtype:
        pytest.importorskip("pyarrow")
    categories = pd.Index([2**53 + 1, 2], dtype=dtype)
    ser = pd.Series(pd.Categorical([2**53 + 1, None, 2], categories=categories))
    result = ser.to_json(orient="records", engine="c")
    assert result == "[9007199254740993,null,2]"


def test_to_json_categorical_all_missing():
    ser = pd.Series(pd.Categorical([None, None]))
    assert ser.to_json(orient="records", engine="c") == "[null,null]"


@pytest.mark.parametrize(
    "obj, iso, epoch",
    [
        (np.timedelta64(5, "D"), '"P5DT0H0M0S"', "432000000"),
        (np.timedelta64(5, "ms"), '"P0DT0H0M0.005S"', "5"),
        (np.datetime64("2020", "Y"), '"2020-01-01T00:00:00.000"', "1577836800000"),
    ],
)
def test_to_json_numpy_datetime_scalar_units(obj, iso, epoch):
    # the "ujson" engine ignores the unit of timedelta64
    ser = pd.Series([obj, np.array([obj])], dtype=object)
    for date_format, value in [("iso", iso), ("epoch", epoch)]:
        warn = pd.errors.Pandas4Warning if date_format == "epoch" else None
        with tm.assert_produces_warning(warn, match="'epoch'"):
            result = ser.to_json(orient="records", date_format=date_format, engine="c")
        assert result == f"[{value},[{value}]]"

    ser = pd.Series([1], index=pd.Index([obj], dtype=object))
    result = ser.to_json(date_format="iso", engine="c")
    assert result == f"{{{iso}:1}}"


@pytest.mark.filterwarnings("ignore:The 'generic' unit:DeprecationWarning")
def test_to_json_numpy_timedelta_without_unit():
    # nanoseconds, like Timedelta. The "ujson" engine writes the number.
    arr = np.array([5, "NaT"], dtype="m8")
    ser = _object_series([arr[0], arr[1], arr])
    result = ser.to_json(orient="records", date_format="iso", engine="c")
    assert result == ('["P0DT0H0M0.000000005S",null,["P0DT0H0M0.000000005S",null]]')


@pytest.mark.parametrize(
    "obj, msg",
    [
        (np.datetime64(5, "10s"), "units containing a multiplier"),
        (np.timedelta64(5, "10s"), "units containing a multiplier"),
        (np.timedelta64(5, "M"), "Unit M is not supported"),
    ],
)
def test_to_json_numpy_datetime_unsupported_unit_raises(obj, msg):
    # like Timestamp and Timedelta. The "ujson" engine writes the number.
    for ser in [
        pd.Series([obj], dtype=object),
        pd.Series([np.array([obj]), 1], dtype=object),
        pd.Series([1], index=pd.Index([obj], dtype=object)),
    ]:
        with pytest.raises(ValueError, match=msg):
            ser.to_json(date_format="iso", engine="c", default_handler=str)


@pytest.mark.parametrize(
    "obj, expected",
    [
        (np.float16(0.5), "0.5"),
        (np.longdouble(0.1), "0.1"),
        (np.complex64(1), '{"imag":0.0,"real":1.0}'),
        (pd.Interval(0, 1), '{"left":0,"right":1,"closed":"right"}'),
    ],
    ids=lambda obj: type(obj).__name__,
)
def test_to_json_scalars_differ_from_ujson(obj, expected):
    # the "ujson" engine raises for the NumPy scalars, and writes ten attributes
    # of an Interval
    result = _object_series([obj]).to_json(orient="records", engine="c")
    assert result == f"[{expected}]"


@pytest.mark.parametrize(
    "index, key",
    [
        (pd.Index([np.nan]), "nan"),
        (pd.Index([None], dtype="str"), "nan"),
        (pd.Index([np.nan], dtype=object), "nan"),
        (pd.CategoricalIndex([None]), "nan"),
        (pd.CategoricalIndex(["a", None])[1:], "nan"),
        (pd.Index([None], dtype=object), "None"),
        (pd.Index([pd.NA], dtype=object), "<NA>"),
        (pd.Index([None], dtype="Int64"), "<NA>"),
        (pd.Index([None], dtype="string"), "<NA>"),
        # the "ujson" engine writes "nan"
        (pd.Index([None], dtype="Float64"), "<NA>"),
        # the "ujson" engine writes "null"
        (pd.Index([pd.NaT], dtype=object), "NaT"),
        (pd.DatetimeIndex([None]), "NaT"),
        (pd.TimedeltaIndex([None]), "NaT"),
        (pd.PeriodIndex([None], freq="D"), "NaT"),
        (pd.CategoricalIndex(pd.DatetimeIndex(["2020", None]))[1:], "NaT"),
    ],
    ids=lambda val: str(val.dtype) if isinstance(val, pd.Index) else val,
)
@pytest.mark.parametrize("date_format", ["iso", "epoch"])
@pytest.mark.filterwarnings("ignore:'epoch' date format is deprecated")
def test_to_json_missing_label(index, key, date_format):
    ser = pd.Series([1], index=index)
    assert ser.to_json(engine="c", date_format=date_format) == f'{{"{key}":1}}'


@pytest.mark.parametrize(
    "dtype", ["int64[pyarrow]", "double[pyarrow]", "timestamp[ns][pyarrow]"]
)
def test_to_json_missing_label_pyarrow(dtype):
    pytest.importorskip("pyarrow")
    ser = pd.Series([1], index=pd.Index(pd.array([None], dtype=dtype)))
    assert ser.to_json(engine="c", date_format="iso") == '{"<NA>":1}'


def test_missing_datetime_label_roundtrip():
    # with the "ujson" engine the labels are read back as strings
    ser = pd.Series([1, 2], index=pd.DatetimeIndex(["2020-01-01", None]))
    text = ser.to_json(engine="c", date_format="iso")
    result = pd.read_json(StringIO(text), typ="series", engine="c")
    tm.assert_series_equal(result, ser)


@pytest.mark.parametrize("dtype", ["Float64", "double[pyarrow]"])
def test_to_json_nan_label_distinct_from_na(dtype):
    if "pyarrow" in dtype:
        pytest.importorskip("pyarrow")
    with pd.option_context("future.distinguish_nan_and_na", True):
        index = pd.Index(pd.array([1.5, np.nan, pd.NA], dtype=dtype))
        ser = pd.Series([1, 2, 3], index=index)
        assert ser.to_json(engine="c") == '{"1.5":1,"nan":2,"<NA>":3}'


@pytest.mark.parametrize(
    "labels, key",
    [
        ([1, "1"], '"1"'),
        ([None, "None"], '"None"'),
        ([np.nan, "nan"], '"nan"'),
        (
            [pd.Timestamp("2020-01-01"), pd.Timestamp("2020-01-01 00:00:00.000001")],
            '"2020-01-01T00:00:00.000"',
        ),
    ],
)
def test_to_json_labels_with_same_key_raises(labels, key):
    # the "ujson" engine writes duplicate keys
    index = pd.Index(labels, dtype=object)
    msg = f"Cannot write more than one label as the JSON key {key}"
    kwargs = {"date_format": "iso", "engine": "c"}
    ser = pd.Series([1, 2], index=index)
    with pytest.raises(ValueError, match=msg):
        ser.to_json(**kwargs)
    df = pd.DataFrame([[1, 2]], columns=index)
    with pytest.raises(ValueError, match=msg):
        df.to_json(orient="records", **kwargs)
    # labels are not keys
    assert ser.to_json(orient="records", **kwargs) == "[1,2]"
    assert df.to_json(orient="values", **kwargs) == "[[1,2]]"


@pytest.mark.parametrize("engine", ["ujson", "c"])
@pytest.mark.parametrize(
    "keys, expected",
    [
        (["1.5", "<NA>"], pd.Index([1.5, pd.NA], dtype=object)),
        (["1.5", "nan", "<NA>"], pd.Index([1.5, np.nan, pd.NA], dtype=object)),
        (["1.5", "nan"], pd.Index([1.5, np.nan])),
        # the integers would be equal as float64
        (
            [str(2**53), str(2**53 + 1), "<NA>"],
            pd.Index([2**53, 2**53 + 1, pd.NA], dtype=object),
        ),
        # not dates
        (["2020", "<NA>"], pd.Index([2020, pd.NA], dtype=object)),
        (["2020-01-01", "<NA>"], pd.DatetimeIndex(["2020-01-01", None])),
        (["x", "<NA>"], pd.Index(["x", "<NA>"])),
        (["<NA>"], pd.Index(["<NA>"])),
    ],
)
def test_read_json_na_label(engine, keys, expected):
    data = ",".join(f'"{key}":{i}' for i, key in enumerate(keys))
    values = list(range(len(keys)))

    result = pd.read_json(StringIO(f"{{{data}}}"), typ="series", engine=engine)
    tm.assert_series_equal(result, pd.Series(values, index=expected))

    result = pd.read_json(StringIO(f"[{{{data}}}]"), orient="records", engine=engine)
    tm.assert_frame_equal(result, pd.DataFrame([values], columns=expected))


@pytest.mark.parametrize("engine", ["ujson", "c"])
def test_read_json_na_string_label_split(engine):
    # labels are values in this orient, where a missing one is null
    df = pd.DataFrame({"a": [1, 2]}, index=["2020-01-01", "<NA>"])
    text = df.to_json(orient="split")
    result = pd.read_json(StringIO(text), orient="split", engine=engine)
    tm.assert_frame_equal(result, df)


@pytest.mark.parametrize("engine", ["ujson", "c"])
@pytest.mark.parametrize("writer_engine", ["ujson", "c"])
def test_table_missing_column_label_roundtrip(engine, writer_engine):
    df = pd.DataFrame({None: [1, 2], "b": [3, 4]})
    text = df.to_json(orient="table", engine=writer_engine)
    result = pd.read_json(StringIO(text), orient="table", engine=engine)
    tm.assert_frame_equal(result, df)


def test_to_json_float32_labels():
    # the "ujson" engine writes "0.10000000149011612"
    ser = pd.Series([1], index=pd.Index([0.1], dtype="float32"))
    assert ser.to_json(engine="c") == '{"0.1":1}'


def test_to_json_lines_with_indent_raises():
    # the "ujson" engine writes text that is not in the JSON Lines format
    df = pd.DataFrame({"a": [1]})
    with pytest.raises(ValueError, match="'indent' is not supported"):
        df.to_json(orient="records", lines=True, indent=2, engine="c")


def test_to_json_epoch_index_out_of_bounds():
    # the "ujson" engine raises although the index is not written
    df = pd.DataFrame({"a": [1]}, index=pd.DatetimeIndex(["3000-01-01"]).as_unit("s"))
    kwargs = {"date_format": "epoch", "date_unit": "ns", "engine": "c"}
    with tm.assert_produces_warning(pd.errors.Pandas4Warning, match="'epoch'"):
        assert df.to_json(orient="records", **kwargs) == '[{"a":1}]'
    with tm.assert_produces_warning(pd.errors.Pandas4Warning, match="'epoch'"):
        with pytest.raises(pd.errors.OutOfBoundsDatetime, match="requested date_unit"):
            df.to_json(orient="index", **kwargs)
    ser = pd.Series(pd.to_timedelta([200_000], unit="D").as_unit("s"))
    with tm.assert_produces_warning(pd.errors.Pandas4Warning, match="'epoch'"):
        with pytest.raises(pd.errors.OutOfBoundsTimedelta, match="requested date_unit"):
            ser.to_json(**kwargs)


def test_to_json_table_timedelta():
    # the "ujson" engine writes "P0DT0H0M1.5S" and "NaT"
    df = pd.DataFrame({"t": pd.to_timedelta(["1.5s", None])})
    result = df.to_json(orient="table", index=False, engine="c")
    assert result.endswith('"data":[{"t":"P0DT0H0M1.500S"},{"t":null}]}')


def test_series_to_json_split_without_index():
    # the "ujson" engine raises for extension arrays and drops the "Z"
    ser = pd.Series(pd.date_range("2020", periods=1, tz="UTC"), name="n")
    result = ser.to_json(orient="split", index=False, date_format="iso", engine="c")
    assert result == '{"name":"n","data":["2020-01-01T00:00:00.000Z"]}'
    ser = pd.Series([1, None], dtype="Int64")
    assert ser.to_json(orient="split", index=False, engine="c") == (
        '{"name":null,"data":[1,null]}'
    )


def test_to_json_timedelta_objects():
    # the "ujson" engine writes null for values outside the nanosecond range
    # and goes through a float, which is not exact
    ser = _object_series(
        [
            datetime.timedelta(days=200_000),
            datetime.timedelta(days=100_000, microseconds=1),
        ]
    )
    assert ser.to_json(orient="records", date_format="iso", engine="c") == (
        '["P200000DT0H0M0S","P100000DT0H0M0.000001S"]'
    )


@pytest.mark.filterwarnings("ignore:'epoch' date format is deprecated")
def test_to_json_negative_epoch_rounds_down():
    # the "ujson" engine rounds timedelta objects towards zero
    ser = _object_series([datetime.timedelta(seconds=-1.5)])
    result = ser.to_json(
        orient="records", date_format="epoch", date_unit="s", engine="c"
    )
    assert result == "[-2]"


def test_to_json_date_label_outside_nanosecond_range():
    # the "ujson" engine raises OverflowError
    ser = pd.Series([1], index=pd.Index([datetime.date(1600, 1, 1)], dtype=object))
    result = ser.to_json(date_format="iso", engine="c")
    assert result == '{"1600-01-01T00:00:00.000":1}'


@pytest.mark.filterwarnings("ignore:'epoch' date format is deprecated")
def test_to_json_numpy_datetime_scalars():
    # the "ujson" engine writes NaT as -9223372036854775808 and raises
    # AttributeError for np.datetime64 in epoch format
    ser = _object_series([np.timedelta64("NaT", "ns"), np.datetime64("2020-01-02")])
    result = ser.to_json(orient="records", date_format="epoch", engine="c")
    assert result == "[null,1577923200000]"


def test_to_json_invalid_utf8_bytes():
    # the "ujson" engine reads past the end of the bytes object, GH#73129
    with pytest.raises(UnicodeDecodeError, match="unexpected end of data"):
        _object_series([b"a\xc3"]).to_json(engine="c")


# ----------------------------------------------------------------------
# Reader


READER_TEXTS = {
    "records": '[{"a":1,"b":"x","c":1.5,"d":true},{"a":2,"b":null,"c":null,"d":false}]',
    "missing_keys": '[{"a":1,"b":"x"},{"b":"y","c":1.5},{}]',
    "duplicate_keys": '[{"a":1,"a":2},{"a":3,"a":4}]',
    "rows_as_arrays": '[[1,2],[3,"x"]]',
    "columns": '{"a":{"0":1,"1":2},"b":{"1":3,"2":4}}',
    "columns_arrays": '{"a":[1,2],"b":[3.5,"x"]}',
    "index": '{"x":{"a":1,"b":"p"},"y":{"a":2}}',
    "split": '{"columns":["a","b"],"index":["x","y"],"data":[[1,"p"],[2,"q"]]}',
    "split_rows_of_objects": '{"columns":["b","a"],"data":[{"a":1},{"c":2,"b":3}]}',
    "split_ragged": '{"columns":["a","b"],"index":[0,1],"data":[[1,2],[3]]}',
    "split_unknown_key": '{"columns":["a"],"data":[[1]],"other":1}',
    "columns_different_labels": '{"a":{"z":1,"y":2,"x":3},"b":{"z":4,"x":5}}',
    "columns_reordered_labels": '{"a":{"x":1,"y":2},"b":{"y":3,"x":4}}',
    "columns_duplicate_labels": '{"a":{"x":1,"x":2},"b":{"x":3,"x":4}}',
    "columns_scalar": '{"page":1,"results":[{"a":1},{"a":2}]}',
    "columns_object_and_array": '{"a":{"x":1},"b":[1]}',
    "columns_array_and_object": '{"a":[1],"b":{"x":1}}',
    "columns_arrays_ragged": '{"a":[1,2],"b":[1]}',
    "duplicate_columns": '{"a":[1,2],"b":[3,4],"a":[5,6]}',
    "index_duplicate_labels": '{"x":{"a":1},"x":{"a":2}}',
    "index_scalar_and_array": '{"r":1,"s":[2]}',
    "rows_of_values": '[1,[2],{"b":3},null]',
    "rows_ragged": "[[1,2],[3]]",
    "rows_without_columns": "[{},{}]",
    "split_duplicate_columns": '{"columns":["a","a"],"data":[[1,2]]}',
    "split_missing_index": '{"columns":["a"],"index":[0,1],"data":[[1]]}',
    "split_without_columns": '{"data":[[1]]}',
    "split_without_rows": '{"columns":["a","b"],"index":[],"data":[]}',
    "split_series": '{"name":"n","index":["x","x"],"data":[1,2]}',
    "scalar": "1",
    "series": '{"a":1,"b":2.5}',
    "empty_array": "[]",
    "empty_object": "{}",
    "inf": '[{"a":1.5,"b":Infinity},{"a":1,"b":-Infinity}]',
    "big_ints": (
        '[{"a":123456789012345678901,"b":-9223372036854775809,'
        '"c":18446744073709551615},{"a":1,"b":null,"c":1}]'
    ),
    "floats": '[{"a":0.3,"b":1.1e-7},{"a":123456789.123456789,"b":5e10}]',
    "dates": '[{"date":"2020-01-01","x_at":1577836800000},{"date":null,"x_at":null}]',
    "nested": '[{"a":{"x":[1,2]},"b":[1]},{"a":{"y":null},"b":[]}]',
    "leading_null": '[{"a":null,"b":null},{"a":1.5,"b":2},{"a":2,"b":3}]',
    "escaped_keys": '[{"a\\"b":1,"\\u00e9":2},{"a\\u0022b":3,"é":4}]',
    "reordered_keys": '[{"a":1,"b":"x"},{"b":"y","a":2}]',
    "missing_and_null": '[{"a":null,"b":true},{"c":[1]},{"b":false,"c":null}]',
    "invalid": '[{"a":1}',
}


@pytest.mark.parametrize("name", list(READER_TEXTS))
@pytest.mark.parametrize(
    "orient", [None, "records", "columns", "index", "values", "split"]
)
@pytest.mark.parametrize(
    "kwargs",
    [
        {},
        {"dtype": False},
        {"convert_axes": False},
        {"dtype_backend": "numpy_nullable"},
        {"typ": "series"},
    ],
    ids=str,
)
def test_read_json_matches_ujson(name, orient, kwargs):
    text = READER_TEXTS[name]
    expected = _result(lambda: pd.read_json(StringIO(text), orient=orient, **kwargs))
    result = _result(
        lambda: pd.read_json(StringIO(text), orient=orient, engine="c", **kwargs)
    )
    if isinstance(expected, type):
        # an exception, or the warning about rows of different lengths
        assert result is expected
    else:
        if "dtype_backend" in kwargs:
            # differs, tested below
            result.index = expected.index
        tm.assert_equal(result, expected, check_exact=True)


@pytest.mark.parametrize("engine", ["ujson", "c"])
@pytest.mark.parametrize("freq", ["D", "Y", "h"])
def test_table_period_round_trip(engine, freq):
    # GH#31917
    periods = pd.period_range("2011-01-03", freq=freq, periods=2)
    expected = pd.DataFrame(
        {"a": periods.insert(1, pd.NaT), "b": [1, 2, 3]},
        index=pd.MultiIndex.from_product([["x"], periods.append(periods[-1:] + 1)]),
    )
    expected.index.names = ["i", "j"]
    text = expected.to_json(orient="table", date_format="iso", engine=engine)
    result = pd.read_json(StringIO(text), orient="table", engine=engine)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "labels",
    [
        # as many labels as levels
        [("a", 1), ("b", 2)],
        [("a", 1), ("a", 1), ("b", 2)],
        [("a",), ("b",)],
        [("a", 1.5), ("b", np.nan)],
    ],
)
@pytest.mark.parametrize("value", [1, [1]], ids=["regular", "irregular"])
def test_split_multiindex_round_trip(labels, value):
    # GH#26692 the "ujson" engine raises
    ser = _object_series([value] + [2] * (len(labels) - 1))
    if value == 1:
        ser = ser.astype("int64")
    ser.index = pd.MultiIndex.from_tuples(labels)
    kwargs = {"orient": "split", "engine": "c"}
    result = pd.read_json(StringIO(ser.to_json(**kwargs)), typ="series", **kwargs)
    tm.assert_series_equal(result, ser)
    df = ser.to_frame("a")
    result = pd.read_json(StringIO(df.to_json(**kwargs)), **kwargs)
    tm.assert_frame_equal(result, df)


def _read_rows(rows, how):
    # the "ujson" engine decides from the first row how to read the others
    text = json.dumps(rows)
    kwargs = {"orient": how}
    if how == "lines":
        text = "\n".join(json.dumps(row) for row in rows)
        kwargs = {"lines": True}
    elif how == "index":
        text = json.dumps(dict(enumerate(rows)))
    elif how == "split":
        text = f'{{"columns":["a","b"],"data":{text}}}'
    elif how == "table":
        fields = '[{"name":"a","type":"number"},{"name":"b","type":"string"}]'
        text = f'{{"schema":{{"fields":{fields}}},"data":{text}}}'
    return pd.read_json(StringIO(text), engine="c", **kwargs)


@pytest.mark.parametrize(
    "how", [None, "records", "values", "index", "split", "table", "lines"]
)
@pytest.mark.parametrize("order", list(itertools.permutations(range(3))))
@pytest.mark.parametrize(
    "rows",
    [[{"a": 1.5, "b": "x"}, None, {"a": 2.5}], [[1.5, "x"], None, [2.5, None]]],
    ids=["dicts", "lists"],
)
def test_read_json_null_row(rows, order, how):
    # GH#14358
    result = _read_rows([rows[i] for i in order], how)
    expected = pd.DataFrame({"a": [1.5, np.nan, 2.5], "b": ["x", np.nan, np.nan]})
    expected = expected.iloc[list(order)].reset_index(drop=True)
    if isinstance(rows[0], list) and how not in ("split", "table"):
        expected.columns = range(2)
    if how == "index":
        expected.index = pd.Index([0, 1, 2])
    # the columns are in the order in which they appear in the JSON
    tm.assert_frame_equal(result[expected.columns], expected)


@pytest.mark.parametrize(
    "text, expected",
    [
        # not a regular table, read as Python objects
        ('[null,{"a":1,"a":2}]', pd.DataFrame({"a": [np.nan, 2]})),
        ("[{},null]", pd.DataFrame(index=range(2))),
        ("[null,[]]", pd.DataFrame(index=range(2))),
        ("[null,null]", pd.DataFrame([np.nan, np.nan])),
    ],
)
def test_read_json_null_row_irregular(text, expected):
    # GH#14358
    result = pd.read_json(StringIO(text), engine="c")
    tm.assert_frame_equal(result, expected, check_column_type=False)


@pytest.mark.parametrize("row", ['{"a":1,"a":2}', "[2]"])
def test_read_json_null_row_index_labels(row):
    # GH#14358 duplicate keys are not a regular table
    label = "a" if "a" in row else 0
    expected = pd.DataFrame({label: [2, np.nan]}, index=["x", "y"])
    for text in (f'{{"x":{row},"y":null}}', f'{{"y":null,"x":{row}}}'):
        result = pd.read_json(StringIO(text), orient="index", engine="c")
        tm.assert_frame_equal(result, expected.loc[list(json.loads(text))])


def test_read_json_null_row_ragged():
    # GH#14358 only the short row is deprecated
    with tm.assert_produces_warning(pd.errors.Pandas4Warning, match="mismatched"):
        result = pd.read_json(StringIO("[[1,2],null,[3]]"), engine="c")
    expected = pd.DataFrame([[1, 2], [np.nan, np.nan], [3, np.nan]])
    tm.assert_frame_equal(result, expected)


def test_read_json_null_row_dtype_backend():
    # GH#14358 the integer is not exact as float64
    text = f'[null,{{"a":{2**53 + 1}}}]'
    result = pd.read_json(StringIO(text), engine="c", dtype_backend="numpy_nullable")
    expected = pd.DataFrame({"a": pd.array([None, 2**53 + 1], dtype="Int64")})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("how", [None, "records", "values", "lines"])
@pytest.mark.parametrize(
    "rows",
    [
        [{"a": 1}, 5],
        [{"a": 1}, "xy"],
        [{"a": 1}, [1, 2]],
        [[1, 2], 5],
        [[1, 2], "xy"],
        [[1, 2], None, True],
        [{"a": 1}, None, 5],
    ],
    ids=str,
)
def test_read_json_mixed_rows(rows, how):
    # GH#14358
    for order in itertools.permutations(rows):
        result = _read_rows(order, how)
        expected = pd.Series(order, dtype=object).to_frame()
        tm.assert_frame_equal(result, expected)


def test_read_json_mixed_rows_split():
    # GH#14358
    for data in ("[[1,2],5]", "[5,[1,2]]"):
        text = f'{{"columns":["a"],"data":{data}}}'
        result = pd.read_json(StringIO(text), orient="split", engine="c")
        expected = pd.DataFrame({"a": pd.Series(json.loads(data), dtype=object)})
        tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("dtype_backend", ["numpy_nullable", "pyarrow"])
@pytest.mark.parametrize(
    "keys, labels",
    [
        (["1", "2"], pd.array([1, 2], dtype="Int64")),
        # not exact as float64
        ([str(2**53 + 1), "<NA>"], pd.array([2**53 + 1, None], dtype="Int64")),
        ([str(2**64 - 1), "<NA>"], pd.array([2**64 - 1, None], dtype="UInt64")),
        (["1.5", "<NA>"], pd.array([1.5, None], dtype="Float64")),
        (["1.0", "2.0"], pd.array([1, 2], dtype="Float64")),
        (["1.0", "<NA>"], pd.array([1, None], dtype="Float64")),
        (["x", "y"], pd.array(["x", "y"], dtype="string")),
        (["2020-01-01", "NaT"], pd.to_datetime(["2020-01-01", None])),
    ],
)
def test_read_json_dtype_backend_index(dtype_backend, keys, labels):
    # the "ujson" engine does not apply dtype_backend to the index
    if dtype_backend == "pyarrow":
        pytest.importorskip("pyarrow")
    if dtype_backend == "pyarrow":
        if labels.dtype == "Float64":
            # convert_dtypes gives integers for whole numbers
            labels = labels.astype("double[pyarrow]")
        else:
            labels = pd.Series(labels).convert_dtypes(dtype_backend="pyarrow")
    expected = pd.DataFrame({"a": [0, 1]}).convert_dtypes(dtype_backend=dtype_backend)
    expected.index = pd.Index(labels)

    text = f'{{"{keys[0]}":0,"{keys[1]}":1}}'
    kwargs = {"dtype_backend": dtype_backend, "engine": "c"}
    result = pd.read_json(StringIO(f'{{"a":{text}}}'), **kwargs)
    tm.assert_frame_equal(result, expected)
    result = pd.read_json(StringIO(text), typ="series", **kwargs)
    tm.assert_series_equal(result, expected["a"].rename(None))


@pytest.mark.parametrize("distinguish", [True, False])
@pytest.mark.parametrize(
    "dtype_backend, dtype",
    [("numpy_nullable", "Float64"), ("pyarrow", "double[pyarrow]")],
)
@pytest.mark.parametrize("labels", [[1.5, np.nan], [1.5, pd.NA], [1.5, np.nan, pd.NA]])
def test_read_json_dtype_backend_index_nan_and_na(
    distinguish, dtype_backend, dtype, labels
):
    # the labels are what the constructor gives for the option
    if dtype_backend == "pyarrow":
        pytest.importorskip("pyarrow")
    keys = ",".join(f'"{label}":{i}' for i, label in enumerate(labels))
    with pd.option_context("future.distinguish_nan_and_na", distinguish):
        expected = pd.Index(pd.array(labels, dtype=dtype))
        result = pd.read_json(
            StringIO(f"{{{keys}}}"),
            typ="series",
            dtype_backend=dtype_backend,
            engine="c",
        ).index
        # assert_index_equal does not support NaN in a pyarrow index
        tm.assert_extension_array_equal(result.array, expected.array)
        assert [str(label) for label in result] == [str(label) for label in expected]
        if expected.is_unique:
            ser = pd.Series(range(len(labels)), index=expected)
            assert ser.to_json(engine="c") == (
                f"{{{keys}}}" if distinguish else f"{{{keys}}}".replace("nan", "<NA>")
            )

        # a missing label is null
        result = pd.read_json(
            StringIO('{"columns":["a"],"index":[1.5,null],"data":[[1],[2]]}'),
            orient="split",
            dtype_backend=dtype_backend,
            engine="c",
        ).index
        assert result[1] is pd.NA


@pytest.mark.parametrize(
    "text, kwargs, expected",
    [
        ('[{"a":1}]', {}, pd.RangeIndex(1)),
        ('{"a":{"1":1}}', {"convert_axes": False}, pd.Index(["1"])),
    ],
)
def test_read_json_dtype_backend_index_orients(text, kwargs, expected):
    result = pd.read_json(
        StringIO(text), dtype_backend="numpy_nullable", engine="c", **kwargs
    )
    tm.assert_index_equal(result.index, expected, exact=True)
    # like the other readers
    tm.assert_index_equal(result.columns, pd.Index(["a"]))


@pytest.mark.parametrize(
    "labels, dtype",
    [
        ("[1,null]", "Int64"),
        # not exact as float64, and negative since large labels are read as dates
        (f"[{-(2**53) - 1},null]", "Int64"),
        ("[1.0,null]", "Float64"),
        ("[1.0,2.0]", "Float64"),
        (f"[{2**64 - 1},null]", "UInt64"),
    ],
)
@pytest.mark.parametrize("data", ["[[1],[2]]", "[[18446744073709551615],[null]]"])
def test_read_json_dtype_backend_index_split(labels, dtype, data):
    kwargs = {"orient": "split", "dtype_backend": "numpy_nullable", "engine": "c"}
    expected = pd.Index(pd.array(json.loads(labels), dtype=dtype))
    text = f'{{"columns":["a"],"index":{labels},"data":{data}}}'
    result = pd.read_json(StringIO(text), **kwargs)
    tm.assert_index_equal(result.index, expected)
    text = f'{{"index":{labels},"data":[1,2]}}'
    result = pd.read_json(StringIO(text), typ="series", **kwargs)
    tm.assert_index_equal(result.index, expected)


@pytest.mark.parametrize("dtype_backend", ["numpy_nullable", "pyarrow"])
@pytest.mark.parametrize(
    "orient, text",
    [
        ("records", '[{"a":BIG},{"a":null}]'),
        ("columns", '{"a":{"0":BIG,"1":null}}'),
        ("split", '{"columns":["a"],"data":[[BIG],[null]]}'),
        ("columns", '{"a":[BIG,null]}'),
        ("index", '{"0":{"a":BIG},"1":{"a":null}}'),
        ("index", '{"0":[BIG],"1":[null]}'),
        ("values", "[[BIG],[null]]"),
    ],
)
@pytest.mark.parametrize(
    "value, dtype", [(2**53 + 1, "Int64"), (2**64 - 1, "UInt64"), (1, "Int64")]
)
def test_read_json_dtype_backend_integers_with_missing(
    dtype_backend, orient, text, value, dtype
):
    # the "ujson" engine reads them as floats, which are not exact
    if dtype_backend == "pyarrow":
        pytest.importorskip("pyarrow")
    expected = pd.Series([value, None], dtype=dtype)
    expected = expected.convert_dtypes(dtype_backend=dtype_backend)
    result = pd.read_json(
        StringIO(text.replace("BIG", str(value))),
        orient=orient,
        dtype_backend=dtype_backend,
        engine="c",
    )
    # the dtype of the index is tested above
    expected.index = result.index
    tm.assert_series_equal(result.iloc[:, 0], expected, check_names=False)


def test_read_json_dtype_backend_integers_with_nan():
    # NaN is a missing value, the integer is not converted to float64
    result = pd.read_json(
        StringIO(f'[{{"a":{2**53 + 1}}},{{"a":NaN}}]'),
        dtype_backend="numpy_nullable",
        engine="c",
    )
    expected = pd.DataFrame({"a": pd.array([2**53 + 1, None], dtype="Int64")})
    tm.assert_frame_equal(result, expected)


# large positive values are read as dates
@pytest.mark.parametrize("value, dtype", [(-(2**53) - 1, "Int64"), (1, "Int64")])
@pytest.mark.parametrize(
    "orient, text",
    [
        ("index", '{"0":BIG,"1":null}'),
        ("values", "[BIG,null]"),
        ("split", '{"data":[BIG,null]}'),
    ],
)
def test_read_json_series_dtype_backend_integers_with_missing(
    orient, text, value, dtype
):
    result = pd.read_json(
        StringIO(text.replace("BIG", str(value))),
        orient=orient,
        typ="series",
        dtype_backend="numpy_nullable",
        engine="c",
    )
    expected = pd.Series([value, None], dtype=dtype)
    expected.index = result.index
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("value, dtype", [(2**53 + 1, "Int64"), (2**64 - 1, "UInt64")])
def test_read_json_table_large_integers_with_missing(value, dtype):
    # exact without dtype_backend, since the schema has the dtype
    df = pd.DataFrame({"a": pd.array([value, None], dtype=dtype)})
    text = df.to_json(orient="table", engine="c")
    result = pd.read_json(StringIO(text), orient="table", engine="c")
    tm.assert_frame_equal(result, df)


@pytest.mark.parametrize("dtype_backend", [None, "numpy_nullable"])
def test_read_json_table_matches_ujson(dtype_backend):
    df = pd.DataFrame(
        {"i": [1, 2], "s": ["é", None], "c": pd.Categorical(["u", "v"])},
        index=pd.Index(["r1", "r2"], name="idx"),
    )
    text = df.to_json(orient="table")
    kwargs = {"orient": "table"}
    if dtype_backend is not None:
        kwargs["dtype_backend"] = dtype_backend
    result = pd.read_json(StringIO(text), engine="c", **kwargs)
    tm.assert_frame_equal(result, pd.read_json(StringIO(text), **kwargs))


@pytest.mark.parametrize(
    "text, expected",
    [
        ('[{"a":NaN},{"a":1}]', [np.nan, 1.0]),
        # the "ujson" engine reads NaN as None
        ('[{"a":NaN},{"a":[1]}]', [np.nan, [1]]),
        ('[{"a":Infinity},{"a":-Infinity}]', [np.inf, -np.inf]),
        ('[{"a":1e400}]', [np.inf]),
        ('[{"a":123456789012345678901}]', [123456789012345678901]),
    ],
)
def test_read_json_special_numbers(text, expected):
    result = pd.read_json(StringIO(text), dtype=False, engine="c")
    tm.assert_frame_equal(result, pd.DataFrame({"a": expected}))


@pytest.mark.parametrize(
    "text",
    [
        "[1,]",
        "[1 2]",
        "[1] x",
        "",
        "[nan]",
        "[-NaN]",
        # accepted by the "ujson" engine
        "[007]",
        "[01.5]",
        "[1.]",
        "[1e]",
        "[-]",
        '{"a":1,}',
        '["x\ty"]',
        f"[{2**64}_0]",
        f"[{10**30}_0]",
        f"[{10**30}x]",
        f"[0{10**30}]",
    ],
)
@pytest.mark.parametrize("nested", [False, True])
def test_read_json_invalid_raises(text, nested):
    if nested:
        text = f'[{{"a":{text}}}]'
    with pytest.raises(ValueError, match="Invalid JSON"):
        pd.read_json(StringIO(text), engine="c")


def test_read_json_lone_surrogate():
    # the "ujson" engine drops a lone high surrogate
    text = '[{"a":["\\ud800x"]},{"a":1}]'
    result = pd.read_json(StringIO(text), engine="c")
    tm.assert_frame_equal(result, pd.DataFrame({"a": [["\ud800x"], 1]}))


def test_read_json_precise_float_raises():
    with pytest.raises(ValueError, match="precise_float=False is not supported"):
        pd.read_json(StringIO("[1.5]"), precise_float=False, engine="c")


@pytest.mark.parametrize("engine", ["ujson", "c"])
def test_read_json_depth_limit(engine):
    with pytest.raises(ValueError, match="depth limit"):
        pd.read_json(StringIO("[" * 1100 + "]" * 1100), engine=engine)


@pytest.mark.parametrize("prefix", ["", '[{"a":'])
def test_read_json_depth_limit_invalid(prefix):
    # json.loads, which has the position of an error, can overflow the stack
    text = prefix + "[" * 1100 + '"'
    with pytest.raises(ValueError, match="depth limit"):
        pd.read_json(StringIO(text), engine="c")


def test_read_json_invalid_with_brackets_in_string():
    # brackets in a string are not nested
    text = '["\\"' + "[" * 1100 + '" 1]'
    with pytest.raises(ValueError, match="Expecting ',' delimiter"):
        pd.read_json(StringIO(text), engine="c")


def test_read_json_lines_chunks_and_files(tmp_path):
    df = pd.DataFrame({"a": [1, 2, 3], "b": ["x", None, "z"]})
    text = df.to_json(orient="records", lines=True)
    tm.assert_frame_equal(pd.read_json(StringIO(text), lines=True, engine="c"), df)
    tm.assert_frame_equal(
        pd.read_json(StringIO(text), lines=True, nrows=2, engine="c"), df.iloc[:2]
    )
    with pd.read_json(StringIO(text), lines=True, chunksize=2, engine="c") as reader:
        tm.assert_frame_equal(pd.concat(reader), df)

    path = tmp_path / "frame.json.gz"
    df.to_json(path, orient="split")
    tm.assert_frame_equal(pd.read_json(path, orient="split", engine="c"), df)


@pytest.mark.parametrize("batch_size", [1, 30])
@pytest.mark.parametrize(
    "lines",
    [
        ['{"a":1,"b":"x"}', '{"a":2.5,"b":null}', "", '{"b":"é","a":null}'],
        # a new key, a missing key, and a value of another type in a later batch
        ['{"a":1}', '{"a":2,"a_much_longer_key":[1]}', '{"a_much_longer_key":3}'],
        ['{"é":1}', '{"\\u00e9":2}'],
        ["[1,2]", '[3,"x"]'],
        ["1", "2", "null"],
        # not a regular table
        ['{"a":1}', "null", '{"a":2}'],
        ['{"a":1}', '{"a":2,"a":3}'],
        ["1", "[2]"],
        # invalid
        ['{"a":1}', '{"a":}'],
        [""],
    ],
)
@pytest.mark.parametrize(
    "kwargs", [{}, {"typ": "series"}, {"nrows": 2}, {"dtype_backend": "numpy_nullable"}]
)
def test_read_json_lines_batches(monkeypatch, batch_size, lines, kwargs):
    # the lines are parsed in batches, since simdjson is limited to 4 GB
    text = "\n".join(lines)
    kwargs = {"lines": True, "engine": "c", **kwargs}
    expected = _result(lambda: pd.read_json(StringIO(text), **kwargs))
    monkeypatch.setattr("pandas.io.json._reader.LINES_BATCH_SIZE", batch_size)
    result = _result(lambda: pd.read_json(StringIO(text), **kwargs))
    if isinstance(expected, type):
        assert result is expected
    else:
        tm.assert_equal(result, expected, check_exact=True)


@td.skip_if_installed("pyarrow")
def test_read_json_strings_without_pyarrow():
    result = pd.read_json(StringIO('[{"a":"x"},{"a":null}]'), engine="c")
    expected = pd.read_json(StringIO('[{"a":"x"},{"a":null}]'))
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "text, msg",
    [
        ('{"key":b}', "Expecting value: line 1 column 8 (char 7)"),
        ('[{"é":"日本","a":tru}]', "Expecting value: line 1 column 16 (char 15)"),
        ('[{"a":1 "b":2}]', "Expecting ',' delimiter: line 1 column 9 (char 8)"),
        ('[{"a":1}', "Expecting ',' delimiter: line 1 column 9 (char 8)"),
        ('[{"a":1}] x', "Extra data: line 1 column 11 (char 10)"),
        ('["\\q"]', "Invalid \\escape: line 1 column 3 (char 2)"),
        ('["x', "Unterminated string starting at: line 1 column 2 (char 1)"),
        ("", "Expecting value: line 1 column 1 (char 0)"),
        ('[{"\\q":1}]', "Invalid \\escape: line 1 column 4 (char 3)"),
    ],
)
def test_read_json_parse_error_message(text, msg):
    with pytest.raises(ValueError, match=re.escape(f"Invalid JSON: {msg}")):
        pd.read_json(StringIO(text), engine="c")


def test_to_json_zero_dimensional_array_raises():
    ser = pd.Series([np.array(5)], dtype=object)
    with pytest.raises(TypeError, match="0-dimensional array is not JSON serializable"):
        ser.to_json(engine="c")
