import datetime
from datetime import timedelta
import errno
from io import (
    BytesIO,
    StringIO,
)
import json
import os
from pathlib import Path
import re
import sys
import uuid

import numpy as np
import pytest

from pandas._config import using_string_dtype

from pandas.compat import (
    IS64,
    WASM,
    is_platform_windows,
)
from pandas.errors import Pandas4Warning
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm

from pandas.io.json import ujson_dumps


@pytest.mark.parametrize(
    "literal, lines",
    [
        (
            """{"a": 1, "b": 2}
        {"a": 3, "b": 4}
        {"a": 5, "b": 6}
        {"a": 7, "b": 8}""",
            False,
        ),
        ('{"a": 1, "b": 2}\n{"b":2, "a" :1}\n', True),
        ('{"a\\\\":"foo\\\\","b":"bar"}\n{"a\\\\":"foo\\"","b":"bar"}\n', False),
        ('{"a": 1, "b": 2}\n{"b":2, "a" :1}\n', False),
    ],
)
def test_literal_json_raises(literal, lines):
    # PR 53409
    with pytest.raises(OSError, match=r"\[Errno \d+\]") as excinfo:
        pd.read_json(literal, lines=lines)

    # Windows rejects the literal as a filename with EINVAL rather than ENOENT.
    # Compare the errno symbolically; WASM numbers them differently.
    assert excinfo.value.errno in (errno.ENOENT, errno.EINVAL)


def assert_json_roundtrip_equal(result, expected, orient):
    if orient in ("records", "values"):
        expected = expected.reset_index(drop=True)
    if orient == "values":
        expected.columns = range(len(expected.columns))
    tm.assert_frame_equal(result, expected)


class TestPandasContainer:
    @pytest.fixture
    def datetime_series(self):
        # Same as usual datetime_series, but with index freq set to None,
        #  since that doesn't round-trip, see GH#33711
        ser = pd.Series(
            1.1 * np.arange(10, dtype=np.float64),
            index=pd.date_range("2020-01-01", periods=10),
            name="ts",
        )
        ser.index = ser.index._with_freq(None)
        return ser

    @pytest.fixture
    def datetime_frame(self):
        # Same as usual datetime_frame, but with index freq set to None,
        #  since that doesn't round-trip, see GH#33711
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((30, 4)),
            columns=pd.Index(list("ABCD")),
            index=pd.date_range("2000-01-01", periods=30, freq="B"),
        )
        df.index = df.index._with_freq(None)
        return df

    def test_frame_double_encoded_labels(self, orient):
        df = pd.DataFrame(
            [["a", "b"], ["c", "d"]],
            index=['index " 1', "index / 2"],
            columns=["a \\ b", "y / z"],
        )

        data = StringIO(df.to_json(orient=orient))
        result = pd.read_json(data, orient=orient)
        expected = df.copy()
        assert_json_roundtrip_equal(result, expected, orient)

    @pytest.mark.parametrize("orient", ["split", "records", "values"])
    def test_frame_non_unique_index(self, orient):
        df = pd.DataFrame([["a", "b"], ["c", "d"]], index=[1, 1], columns=["x", "y"])
        data = StringIO(df.to_json(orient=orient))
        result = pd.read_json(data, orient=orient)
        expected = df.copy()

        assert_json_roundtrip_equal(result, expected, orient)

    @pytest.mark.parametrize("orient", ["index", "columns"])
    def test_frame_non_unique_index_raises(self, orient):
        df = pd.DataFrame([["a", "b"], ["c", "d"]], index=[1, 1], columns=["x", "y"])
        msg = f"DataFrame index must be unique for orient='{orient}'"
        with pytest.raises(ValueError, match=msg):
            df.to_json(orient=orient)

    @pytest.mark.parametrize("orient", ["split", "values"])
    @pytest.mark.parametrize(
        "data",
        [
            [["a", "b"], ["c", "d"]],
            [[1.5, 2.5], [3.5, 4.5]],
            [[1, 2.5], [3, 4.5]],
            [[pd.Timestamp("20130101"), 3.5], [pd.Timestamp("20130102"), 4.5]],
        ],
    )
    def test_frame_non_unique_columns(self, orient, data):
        df = pd.DataFrame(data, index=[1, 2], columns=["x", "x"])

        expected_warning = None
        msg = "The default formatting of datetime/timedelta values will change"
        if df.iloc[:, 0].dtype == "datetime64[us]":
            expected_warning = Pandas4Warning

        with tm.assert_produces_warning(expected_warning, match=msg):
            json = StringIO(df.to_json(orient=orient))
        depr_msg = "The 'convert_dates' keyword in read_json is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=depr_msg):
            result = pd.read_json(json, orient=orient, convert_dates=["x"])
        if orient == "values":
            expected = pd.DataFrame(data)
            if expected.iloc[:, 0].dtype == "datetime64[us]":
                # orient == "values" by default will write Timestamp objects out
                # in milliseconds;
                # TODO: a to_epoch method would also solve; see GH 14772
                dta = expected.iloc[:, 0]._values
                expected.isetitem(0, dta.as_unit("ms").astype(np.int64))
        elif orient == "split":
            expected = df
            expected.columns = ["x", "x.1"]

        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("orient", ["index", "columns", "records"])
    def test_frame_non_unique_columns_raises(self, orient):
        df = pd.DataFrame([["a", "b"], ["c", "d"]], index=[1, 2], columns=["x", "x"])

        msg = f"DataFrame columns must be unique for orient='{orient}'"
        with pytest.raises(ValueError, match=msg):
            df.to_json(orient=orient)

    def test_frame_default_orient(self, float_frame):
        assert float_frame.to_json() == float_frame.to_json(orient="columns")

    @pytest.mark.parametrize("dtype", [False, float])
    @pytest.mark.parametrize("convert_axes", [True, False])
    def test_roundtrip_simple(self, orient, convert_axes, dtype, float_frame):
        data = StringIO(float_frame.to_json(orient=orient))
        result = pd.read_json(
            data, orient=orient, convert_axes=convert_axes, dtype=dtype
        )

        expected = float_frame

        assert_json_roundtrip_equal(result, expected, orient)

    @pytest.mark.parametrize("dtype", [False, np.int64])
    @pytest.mark.parametrize("convert_axes", [True, False])
    def test_roundtrip_intframe(self, orient, convert_axes, dtype, int_frame):
        data = StringIO(int_frame.to_json(orient=orient))
        result = pd.read_json(
            data, orient=orient, convert_axes=convert_axes, dtype=dtype
        )
        expected = int_frame
        assert_json_roundtrip_equal(result, expected, orient)

    @pytest.mark.parametrize("dtype", [None, np.float64, int, "U3"])
    @pytest.mark.parametrize("convert_axes", [True, False])
    def test_roundtrip_str_axes(self, orient, convert_axes, dtype):
        df = pd.DataFrame(
            np.zeros((200, 4)),
            columns=[str(i) for i in range(4)],
            index=[str(i) for i in range(200)],
            dtype=dtype,
        )

        data = StringIO(df.to_json(orient=orient))
        result = pd.read_json(
            data, orient=orient, convert_axes=convert_axes, dtype=dtype
        )

        expected = df.copy()
        if not dtype:
            expected = expected.astype(np.int64)

        # index columns, and records orients cannot fully preserve the string
        # dtype for axes as the index and column labels are used as keys in
        # JSON objects. JSON keys are by definition strings, so there's no way
        # to disambiguate whether those keys actually were strings or numeric
        # beforehand and numeric wins out.
        if convert_axes and (orient in ("index", "columns")):
            expected.columns = expected.columns.astype(np.int64)
            expected.index = expected.index.astype(np.int64)
        elif orient == "records" and convert_axes:
            expected.columns = expected.columns.astype(np.int64)
        elif convert_axes and orient == "split":
            expected.columns = expected.columns.astype(np.int64)

        assert_json_roundtrip_equal(result, expected, orient)

    @pytest.mark.parametrize("convert_axes", [True, False])
    def test_roundtrip_categorical(
        self, request, orient, convert_axes, using_infer_string
    ):
        # TODO: create a better frame to test with and improve coverage
        if orient in ("index", "columns"):
            request.applymarker(
                pytest.mark.xfail(
                    reason=f"Can't have duplicate index values for orient '{orient}')"
                )
            )

        data = {
            c: np.random.default_rng(i).standard_normal(30)
            for i, c in enumerate(list("ABCD"))
        }
        cat = ["bah"] * 5 + ["bar"] * 5 + ["baz"] * 5 + ["foo"] * 15
        data["E"] = list(reversed(cat))
        data["sort"] = np.arange(30, dtype="int64")
        categorical_frame = pd.DataFrame(data, index=pd.CategoricalIndex(cat, name="E"))
        data = StringIO(categorical_frame.to_json(orient=orient))
        result = pd.read_json(data, orient=orient, convert_axes=convert_axes)

        expected = categorical_frame.copy()
        expected.index = expected.index.astype(
            str if not using_infer_string else "str"
        )  # Categorical not preserved
        expected.index.name = None  # index names aren't preserved in JSON
        assert_json_roundtrip_equal(result, expected, orient)

    @pytest.mark.parametrize("convert_axes", [True, False])
    def test_roundtrip_empty(self, orient, convert_axes):
        empty_frame = pd.DataFrame()
        data = StringIO(empty_frame.to_json(orient=orient))
        result = pd.read_json(data, orient=orient, convert_axes=convert_axes)
        if orient == "split":
            idx = pd.Index([], dtype=(float if convert_axes else object))
            expected = pd.DataFrame(index=idx, columns=idx)
        elif orient in ["index", "columns"]:
            expected = pd.DataFrame()
        else:
            expected = empty_frame.copy()

        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "dtype_backend", [None, pytest.param("pyarrow", marks=td.skip_if_no("pyarrow"))]
    )
    @pytest.mark.parametrize("convert_axes", [True, False])
    def test_roundtrip_timestamp_index(
        self, orient, convert_axes, dtype_backend, datetime_frame
    ):
        expected = datetime_frame.copy()
        if dtype_backend is not None:
            datetime_frame.index = pd.Series(datetime_frame.index).convert_dtypes(
                dtype_backend=dtype_backend
            )
        msg = "The default formatting of datetime/timedelta values will change"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            data = StringIO(datetime_frame.to_json(orient=orient))
        result = pd.read_json(data, orient=orient, convert_axes=convert_axes)

        if not convert_axes:  # one off for ts handling
            # DTI gets converted to epoch values
            idx = expected.index.view(np.int64) // 1000
            if orient != "split":  # TODO: handle consistently across orients
                idx = idx.astype(str)

            expected.index = idx

        assert_json_roundtrip_equal(result, expected, orient)

    @pytest.mark.parametrize("convert_axes", [True, False])
    def test_roundtrip_mixed(self, orient, convert_axes):
        index = pd.Index(["a", "b", "c", "d", "e"])
        values = {
            "A": [0.0, 1.0, 2.0, 3.0, 4.0],
            "B": [0.0, 1.0, 0.0, 1.0, 0.0],
            "C": ["foo1", "foo2", "foo3", "foo4", "foo5"],
            "D": [True, False, True, False, True],
        }

        df = pd.DataFrame(data=values, index=index)

        data = StringIO(df.to_json(orient=orient))
        result = pd.read_json(data, orient=orient, convert_axes=convert_axes)

        expected = df.copy()
        expected = expected.assign(**expected.select_dtypes("number").astype(np.int64))

        assert_json_roundtrip_equal(result, expected, orient)

    @pytest.mark.xfail(
        reason="#50456 Column multiindex is stored and loaded differently",
        raises=AssertionError,
    )
    @pytest.mark.parametrize(
        "columns",
        [
            [["2022", "2022"], ["JAN", "FEB"]],
            [["2022", "2023"], ["JAN", "JAN"]],
            [["2022", "2022"], ["JAN", "JAN"]],
        ],
    )
    def test_roundtrip_multiindex(self, columns):
        df = pd.DataFrame(
            [[1, 2], [3, 4]],
            columns=pd.MultiIndex.from_arrays(columns),
        )
        data = StringIO(df.to_json(orient="split"))
        result = pd.read_json(data, orient="split")
        tm.assert_frame_equal(result, df)

    @pytest.mark.parametrize(
        "data,msg,orient",
        [
            ('{"key":b:a:d}', "Expected object or value", "columns"),
            # too few indices
            (
                '{"columns":["A","B"],'
                '"index":["2","3"],'
                '"data":[[1.0,"1"],[2.0,"2"],[null,"3"]]}',
                "|".join(
                    [
                        r"Length of values \(3\) does not match length of index \(2\)",
                    ]
                ),
                "split",
            ),
            # too many columns
            (
                '{"columns":["A","B","C"],'
                '"index":["1","2","3"],'
                '"data":[[1.0,"1"],[2.0,"2"],[null,"3"]]}',
                "3 columns passed, passed data had 2 columns",
                "split",
            ),
            # bad key
            (
                '{"badkey":["A","B"],'
                '"index":["2","3"],'
                '"data":[[1.0,"1"],[2.0,"2"],[null,"3"]]}',
                r"unexpected key\(s\): badkey",
                "split",
            ),
        ],
    )
    def test_frame_from_json_bad_data_raises(self, data, msg, orient):
        with pytest.raises(ValueError, match=msg):
            pd.read_json(StringIO(data), orient=orient)

    def test_frame_from_json_orient_index_scalar_then_list_like_deprecated(self):
        # GH#31041
        msg = "list-like value after a scalar value is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = pd.read_json(StringIO('{"a": 1, "b": [1, 2]}'), orient="index")
        expected = pd.DataFrame({0: [1, [1, 2]]}, index=["a", "b"])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("dtype", [True, False])
    @pytest.mark.parametrize("convert_axes", [True, False])
    def test_frame_from_json_missing_data(self, orient, convert_axes, dtype):
        num_df = pd.DataFrame([[1, 2, np.nan], [4, 5, 6]])

        result = pd.read_json(
            StringIO(num_df.to_json(orient=orient)),
            orient=orient,
            convert_axes=convert_axes,
            dtype=dtype,
        )
        assert np.isnan(result.iloc[0, 2])

        obj_df = pd.DataFrame([["1", "2", np.nan], ["4", "5", "6"]])
        result = pd.read_json(
            StringIO(obj_df.to_json(orient=orient)),
            orient=orient,
            convert_axes=convert_axes,
            dtype=dtype,
        )
        assert np.isnan(result.iloc[0, 2])

    @pytest.mark.parametrize("dtype", [True, False])
    def test_frame_read_json_dtype_missing_value(self, dtype):
        # GH28501 Parse missing values using read_json with dtype=False
        # to NaN instead of None
        result = pd.read_json(StringIO("[null]"), dtype=dtype)
        expected = pd.DataFrame([np.nan], dtype=object if not dtype else None)

        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("inf", [np.inf, -np.inf])
    @pytest.mark.parametrize("dtype", [True, False])
    def test_frame_infinity(self, inf, dtype):
        # infinities get mapped to nulls which get mapped to NaNs during
        # deserialisation
        df = pd.DataFrame([[1, 2, np.nan], [4, 5, 6]])
        df.loc[0, 2] = inf

        data = StringIO(df.to_json())
        result = pd.read_json(data, dtype=dtype)
        assert np.isnan(result.iloc[0, 2])

    @pytest.mark.skipif(not IS64, reason="not compliant on 32-bit, xref #15865")
    @pytest.mark.parametrize(
        "value,precision,expected_val",
        [
            (0.95, 1, 1.0),
            (1.95, 1, 2.0),
            (-1.95, 1, -2.0),
            (0.995, 2, 1.0),
            (0.9995, 3, 1.0),
            (0.99999999999999944, 15, 1.0),
        ],
    )
    def test_frame_to_json_float_precision(self, value, precision, expected_val):
        df = pd.DataFrame([{"a_float": value}])
        encoded = df.to_json(double_precision=precision)
        assert encoded == f'{{"a_float":{{"0":{expected_val}}}}}'

    @pytest.mark.parametrize("precise_float", [True, False])
    @pytest.mark.parametrize("orient", ["table", "split", "columns"])
    def test_frame_float_max_roundtrip(self, orient, precise_float):
        # GH#21454
        df = pd.DataFrame({"A": [np.finfo(np.float64).max, -1.7976931348e308]})
        result = pd.read_json(
            StringIO(df.to_json(orient=orient)),
            orient=orient,
            precise_float=precise_float,
        )
        # the fewest digits from double_precision=10 up that stay finite
        expected = pd.DataFrame({"A": [1.79769313486e308, -1.7976931348e308]})
        tm.assert_frame_equal(result, expected, check_exact=precise_float)

    def test_to_json_double_precision_none(self):
        # GH#62464
        df = pd.DataFrame({"a": [1 / 3, 0.1 + 0.2, 1e-7, 1e16]})
        result = df.to_json(double_precision=None)
        expected = (
            '{"a":{"0":0.3333333333333333,"1":0.30000000000000004,"2":1e-7,"3":1e+16}}'
        )
        assert result == expected

        result = df["a"].to_json(double_precision=None)
        expected = '{"0":0.3333333333333333,"1":0.30000000000000004,"2":1e-7,"3":1e+16}'
        assert result == expected

    @pytest.mark.parametrize(
        "dtype",
        [
            "float32",
            "Float32",
            pytest.param("float32[pyarrow]", marks=td.skip_if_no("pyarrow")),
        ],
    )
    def test_to_json_double_precision_none_float32(self, dtype):
        # GH#62464
        ser = pd.Series(
            [0.1, 1 / 3, 123456789, 1.5e-6, 1.5e12, 1.5e13, None], dtype=dtype
        )
        result = ser.to_json(double_precision=None)
        expected = (
            '{"0":0.1,"1":0.33333334,"2":123456790.0,"3":0.0000015,'
            '"4":1500000000000.0,"5":1.5e+13,"6":null}'
        )
        assert result == expected

    def test_to_json_double_precision_none_float16(self):
        # GH#62464
        ser = pd.Series([0.1, 1 / 3], dtype="float16")
        result = ser.to_json(double_precision=None)
        expected = '{"0":0.099975586,"1":0.33325195}'
        assert result == expected

    @pytest.mark.parametrize(
        "orient", ["split", "records", "index", "columns", "values", "table"]
    )
    def test_to_json_double_precision_none_roundtrip(self, orient):
        # GH#62072, GH#59313, GH#23328
        df = pd.DataFrame(
            {"a": [0.2617993877991494, 0.11111111111111112, 1.2345678901234567e-16]}
        )
        data = StringIO(df.to_json(orient=orient, double_precision=None))
        result = pd.read_json(data, orient=orient)
        expected = df.rename(columns={"a": 0}) if orient == "values" else df
        tm.assert_frame_equal(result, expected, check_exact=True)

    def test_frame_to_json_except(self):
        df = pd.DataFrame([1, 2, 3])
        msg = "Invalid value 'garbage' for option 'orient'"
        with pytest.raises(ValueError, match=msg):
            df.to_json(orient="garbage")

    def test_frame_empty(self):
        df = pd.DataFrame(columns=["jim", "joe"])
        assert not df._is_mixed_type

        data = StringIO(df.to_json())
        result = pd.read_json(data, dtype=dict(df.dtypes))
        tm.assert_frame_equal(result, df, check_index_type=False)

    def test_frame_empty_to_json(self):
        # GH 7445
        df = pd.DataFrame({"test": []}, index=[])
        result = df.to_json(orient="columns")
        expected = '{"test":{}}'
        assert result == expected

    def test_frame_empty_mixedtype(self):
        # mixed type
        df = pd.DataFrame(columns=["jim", "joe"])
        df["joe"] = df["joe"].astype("i8")
        assert df._is_mixed_type
        data = df.to_json()
        tm.assert_frame_equal(
            pd.read_json(StringIO(data), dtype=dict(df.dtypes)),
            df,
            check_index_type=False,
        )

    def test_frame_mixedtype_orient(self):  # GH10289
        vals = [
            [10, 1, "foo", 0.1, 0.01],
            [20, 2, "bar", 0.2, 0.02],
            [30, 3, "baz", 0.3, 0.03],
            [40, 4, "qux", 0.4, 0.04],
        ]

        df = pd.DataFrame(
            vals, index=list("abcd"), columns=["1st", "2nd", "3rd", "4th", "5th"]
        )

        assert df._is_mixed_type
        right = df.copy()

        for orient in ["split", "index", "columns"]:
            inp = StringIO(df.to_json(orient=orient))
            left = pd.read_json(inp, orient=orient, convert_axes=False)
            tm.assert_frame_equal(left, right)

        right.index = pd.RangeIndex(len(df))
        inp = StringIO(df.to_json(orient="records"))
        left = pd.read_json(inp, orient="records", convert_axes=False)
        tm.assert_frame_equal(left, right)

        right.columns = pd.RangeIndex(df.shape[1])
        inp = StringIO(df.to_json(orient="values"))
        left = pd.read_json(inp, orient="values", convert_axes=False)
        tm.assert_frame_equal(left, right)

    def test_v12_compat(self, datapath):
        dti = pd.date_range("2000-01-03", "2000-01-07", unit="ns")._with_freq(None)
        df = pd.DataFrame(
            [
                [1.56808523, 0.65727391, 1.81021139, -0.17251653],
                [-0.2550111, -0.08072427, -0.03202878, -0.17581665],
                [1.51493992, 0.11805825, 1.629455, -1.31506612],
                [-0.02765498, 0.44679743, 0.33192641, -0.27885413],
                [0.05951614, -2.69652057, 1.28163262, 0.34703478],
            ],
            columns=["A", "B", "C", "D"],
            index=dti,
        )
        df["date"] = pd.Timestamp("19920106 18:21:32.12").as_unit("ns")
        df.iloc[3, df.columns.get_loc("date")] = pd.Timestamp("20130101")
        df["modified"] = df["date"]
        df.iloc[1, df.columns.get_loc("modified")] = pd.NaT

        dirpath = datapath("io", "json", "data")
        v12_json = os.path.join(dirpath, "tsframe_v012.json")
        result = pd.read_json(v12_json)
        expected = df.copy()
        tm.assert_frame_equal(result, expected)

        v12_iso_json = os.path.join(dirpath, "tsframe_iso_v012.json")
        result_iso = pd.read_json(v12_iso_json)
        expected_iso = df.drop(["modified"], axis=1)
        expected_iso["date"] = expected_iso["date"].dt.as_unit("us")
        expected_iso.index = expected_iso.index.as_unit("us")
        tm.assert_frame_equal(result_iso, expected_iso, check_column_type=False)

    def test_blocks_compat_GH9037(self, using_infer_string):
        df_mixed = pd.DataFrame(
            {
                "float_1": [
                    -0.92077639,
                    0.77434435,
                    1.25234727,
                    0.61485564,
                    -0.60316077,
                    0.24653374,
                    0.28668979,
                    -2.51969012,
                    0.95748401,
                    -1.02970536,
                ],
                "int_1": [
                    19680418,
                    75337055,
                    99973684,
                    65103179,
                    79373900,
                    40314334,
                    21290235,
                    4991321,
                    41903419,
                    16008365,
                ],
                "str_1": [
                    "78c608f1",
                    "64a99743",
                    "13d2ff52",
                    "ca7f4af2",
                    "97236474",
                    "bde7e214",
                    "1a6bde47",
                    "b1190be5",
                    "7a669144",
                    "8d64d068",
                ],
                "float_2": [
                    -0.0428278,
                    -1.80872357,
                    3.36042349,
                    -0.7573685,
                    -0.48217572,
                    0.86229683,
                    1.08935819,
                    0.93898739,
                    -0.03030452,
                    1.43366348,
                ],
                "str_2": [
                    "14f04af9",
                    "d085da90",
                    "4bcfac83",
                    "81504caf",
                    "2ffef4a9",
                    "08e2f5c4",
                    "07e1af03",
                    "addbd4a7",
                    "1f6a09ba",
                    "4bfc4d87",
                ],
                "int_2": [
                    86967717,
                    98098830,
                    51927505,
                    20372254,
                    12601730,
                    20884027,
                    34193846,
                    10561746,
                    24867120,
                    76131025,
                ],
            },
        )

        # JSON deserialisation always creates unicode strings
        df_mixed.columns = df_mixed.columns.astype(
            np.str_ if not using_infer_string else "str"
        )
        data = StringIO(df_mixed.to_json(orient="split"))
        df_roundtrip = pd.read_json(data, orient="split")
        tm.assert_frame_equal(
            df_mixed,
            df_roundtrip,
            check_column_type=True,
        )

    def test_frame_nonprintable_bytes(self):
        # GH14256: failing column caused segfaults, if it is not the last one

        class BinaryThing:
            def __init__(self, hexed) -> None:
                self.hexed = hexed
                self.binary = bytes.fromhex(hexed)

            def __str__(self) -> str:
                return self.hexed

        hexed = "574b4454ba8c5eb4f98a8f45"
        binthing = BinaryThing(hexed)

        # verify the proper conversion of printable content
        df_printable = pd.DataFrame({"A": [binthing.hexed]})
        assert df_printable.to_json() == f'{{"A":{{"0":"{hexed}"}}}}'

        # check if non-printable content throws appropriate Exception
        df_nonprintable = pd.DataFrame({"A": [binthing]})
        msg = "Unsupported UTF-8 sequence length when encoding string"
        with pytest.raises(OverflowError, match=msg):
            df_nonprintable.to_json()

        # the same with multiple columns threw segfaults
        df_mixed = pd.DataFrame({"A": [binthing], "B": [1]}, columns=["A", "B"])
        with pytest.raises(OverflowError, match=msg):
            df_mixed.to_json()

        # default_handler should resolve exceptions for non-string types
        result = df_nonprintable.to_json(default_handler=str)
        expected = f'{{"A":{{"0":"{hexed}"}}}}'
        assert result == expected
        assert (
            df_mixed.to_json(default_handler=str)
            == f'{{"A":{{"0":"{hexed}"}},"B":{{"0":1}}}}'
        )

    def test_label_overflow(self):
        # GH14256: buffer length not checked when writing label
        result = pd.DataFrame({"bar" * 100000: [1], "foo": [1337]}).to_json()
        expected = f'{{"{"bar" * 100000}":{{"0":1}},"foo":{{"0":1337}}}}'
        assert result == expected

    def test_series_non_unique_index(self):
        s = pd.Series(["a", "b"], index=[1, 1])

        msg = "Series index must be unique for orient='index'"
        with pytest.raises(ValueError, match=msg):
            s.to_json(orient="index")

        tm.assert_series_equal(
            s,
            pd.read_json(
                StringIO(s.to_json(orient="split")), orient="split", typ="series"
            ),
        )
        unserialized = pd.read_json(
            StringIO(s.to_json(orient="records")), orient="records", typ="series"
        )
        tm.assert_equal(s.values, unserialized.values)

    def test_series_default_orient(self, string_series):
        assert string_series.to_json() == string_series.to_json(orient="index")

    def test_series_roundtrip_simple(self, orient, string_series, using_infer_string):
        data = StringIO(string_series.to_json(orient=orient))
        result = pd.read_json(data, typ="series", orient=orient)

        expected = string_series
        if using_infer_string and orient in ("split", "index", "columns"):
            # These schemas don't contain dtypes, so we infer string
            expected.index = expected.index.astype("str")
        if orient in ("values", "records"):
            expected = expected.reset_index(drop=True)
        if orient != "split":
            expected.name = None

        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("dtype", [False, None])
    def test_series_roundtrip_object(self, orient, dtype, object_series):
        data = StringIO(object_series.to_json(orient=orient))
        result = pd.read_json(data, typ="series", orient=orient, dtype=dtype)

        expected = object_series
        if orient in ("values", "records"):
            expected = expected.reset_index(drop=True)
        if orient != "split":
            expected.name = None

        if using_string_dtype():
            expected = expected.astype("str")

        tm.assert_series_equal(result, expected)

    def test_series_roundtrip_empty(self, orient):
        empty_series = pd.Series([], index=[], dtype=np.float64)
        data = StringIO(empty_series.to_json(orient=orient))
        result = pd.read_json(data, typ="series", orient=orient)

        expected = empty_series.reset_index(drop=True)
        if orient in ("split"):
            expected.index = expected.index.astype(np.float64)

        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "dtype_backend", [None, pytest.param("pyarrow", marks=td.skip_if_no("pyarrow"))]
    )
    def test_series_roundtrip_timeseries(self, dtype_backend, orient, datetime_series):
        expected = datetime_series.copy()
        if dtype_backend is not None:
            datetime_series.index = pd.Series(datetime_series.index).convert_dtypes(
                dtype_backend=dtype_backend
            )

        msg = "The default formatting of datetime/timedelta values will change"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            data = StringIO(datetime_series.to_json(orient=orient))
        result = pd.read_json(data, typ="series", orient=orient)

        if orient in ("values", "records"):
            expected = expected.reset_index(drop=True)
        if orient != "split":
            expected.name = None

        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("dtype", [np.float64, int])
    def test_series_roundtrip_numeric(self, orient, dtype):
        s = pd.Series(range(6), index=["a", "b", "c", "d", "e", "f"])
        data = StringIO(s.to_json(orient=orient))
        result = pd.read_json(data, typ="series", orient=orient)

        expected = s.copy()
        if orient in ("values", "records"):
            expected = expected.reset_index(drop=True)

        tm.assert_series_equal(result, expected)

    def test_series_to_json_except(self):
        s = pd.Series([1, 2, 3])
        msg = "Invalid value 'garbage' for option 'orient'"
        with pytest.raises(ValueError, match=msg):
            s.to_json(orient="garbage")

    def test_series_from_json_precise_float(self):
        s = pd.Series([4.56, 4.56, 4.56])
        result = pd.read_json(StringIO(s.to_json()), typ="series", precise_float=True)
        tm.assert_series_equal(result, s, check_index_type=False)

    def test_series_with_dtype(self):
        # GH 21986
        s = pd.Series([4.56, 4.56, 4.56])
        result = pd.read_json(StringIO(s.to_json()), typ="series", dtype=np.int64)
        expected = pd.Series([4] * 3)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "dtype_backend", [None, pytest.param("pyarrow", marks=td.skip_if_no("pyarrow"))]
    )
    @pytest.mark.parametrize(
        "dtype,expected",
        [
            (True, pd.Series(["2000-01-01"], dtype="datetime64[us]")),
            (False, pd.Series([946684800000])),
        ],
    )
    def test_series_with_dtype_datetime(self, dtype, expected, dtype_backend):
        s = pd.Series(["2000-01-01"], dtype="datetime64[ns]")
        if dtype_backend is not None:
            s = s.convert_dtypes(dtype_backend=dtype_backend)
        msg = "The default formatting of datetime/timedelta values will change"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            data = StringIO(s.to_json())
        result = pd.read_json(data, typ="series", dtype=dtype)
        tm.assert_series_equal(result, expected)

    def test_series_all_null_not_datetime(self):
        # GH#35464
        result = pd.read_json(StringIO('{"a": null}'), typ="series")
        expected = pd.Series([np.nan], index=["a"])
        tm.assert_series_equal(result, expected)

    @td.skip_if_no("pyarrow")
    def test_series_all_null_not_datetime_pyarrow(self):
        # GH#35464
        result = pd.read_json(
            StringIO('{"a": null}'), typ="series", dtype_backend="pyarrow"
        )
        expected = pd.Series([None], index=["a"], dtype="null[pyarrow]")
        tm.assert_series_equal(result, expected)

    def test_series_all_nan_roundtrip(self, orient):
        # GH#35464
        ser = pd.Series([np.nan, np.nan], name="a")
        data = StringIO(ser.to_json(orient=orient))
        result = pd.read_json(data, typ="series", orient=orient)
        expected = ser
        if orient in ("values", "records"):
            expected = expected.reset_index(drop=True)
        if orient != "split":
            expected = expected.rename(None)
        tm.assert_series_equal(result, expected)

    def test_frame_from_json_precise_float(self):
        df = pd.DataFrame([[4.56, 4.56, 4.56], [4.56, 4.56, 4.56]])
        result = pd.read_json(StringIO(df.to_json()), precise_float=True)
        tm.assert_frame_equal(result, df)

    @pytest.mark.parametrize("typ", ["frame", "series"])
    def test_read_json_floats_closest_value(self, typ):
        # GH#62464
        strs = [
            "4.56",
            "0.1",
            "1.7976931348623157e308",
            "2.2250738585072011e-308",
            "1e-320",
            "1e400",
            "-1e-400",
            "3.14159265358979323846264338327950288",
        ]
        data = "[" + ",".join(strs) + "]"
        result = pd.read_json(StringIO(data), typ=typ)
        expected = pd.Series([float(x) for x in strs])
        if typ == "frame":
            expected = expected.to_frame(0)
        tm.assert_equal(result, expected, check_exact=True)

    def test_typ(self):
        s = pd.Series(range(6), index=["a", "b", "c", "d", "e", "f"], dtype="int64")
        result = pd.read_json(StringIO(s.to_json()), typ="series")
        tm.assert_series_equal(result, s)

    def test_reconstruction_index(self):
        df = pd.DataFrame([[1, 2, 3], [4, 5, 6]])
        result = pd.read_json(StringIO(df.to_json()))
        tm.assert_frame_equal(result, df)

        df = pd.DataFrame({"a": [1, 2, 3], "b": [4, 5, 6]}, index=["A", "B", "C"])
        result = pd.read_json(StringIO(df.to_json()))
        tm.assert_frame_equal(result, df)

    def test_path(self, float_frame, int_frame, datetime_frame, temp_file):
        msg = "The default formatting of datetime/timedelta values will change"
        for df in [float_frame, int_frame, datetime_frame]:
            warn = Pandas4Warning if df is datetime_frame else None
            with tm.assert_produces_warning(warn, match=msg):
                df.to_json(temp_file)
            pd.read_json(temp_file)

    def test_axis_dates(self, datetime_series, datetime_frame):
        msg = "The default formatting of datetime/timedelta values will change"
        # frame
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            json = StringIO(datetime_frame.to_json())
        result = pd.read_json(json)
        expected = datetime_frame.copy()
        tm.assert_frame_equal(result, expected)

        # series
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            json = StringIO(datetime_series.to_json())
        result = pd.read_json(json, typ="series")
        expected = datetime_series.copy()
        tm.assert_series_equal(result, expected, check_names=False)
        assert result.name is None

    def test_convert_dates(self, datetime_series, datetime_frame):
        # frame
        df = datetime_frame
        df["date"] = pd.Timestamp("20130101")

        msg = "The default formatting of datetime/timedelta values will change"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            json = StringIO(df.to_json())
        result = pd.read_json(json)
        expected = df.copy()
        tm.assert_frame_equal(result, expected)

        df["foo"] = 1.0
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            json = StringIO(df.to_json(date_unit="ns"))

        depr_msg = "The 'convert_dates' keyword in read_json is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=depr_msg):
            result = pd.read_json(json, convert_dates=False)
        expected = df.copy()
        expected["date"] = expected["date"].dt.as_unit("ns").astype("int64")
        expected["foo"] = expected["foo"].astype("int64")
        expected.index = expected.index.as_unit("ns")
        tm.assert_frame_equal(result, expected)

        # series
        ts = pd.Series(pd.Timestamp("20130101"), index=datetime_series.index)
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            json = StringIO(ts.to_json())
        result = pd.read_json(json, typ="series")
        expected = ts.copy()
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("date_format", ["epoch", "iso"])
    @pytest.mark.parametrize("as_object", [True, False])
    @pytest.mark.parametrize(
        "date_typ", [datetime.date, datetime.datetime, pd.Timestamp]
    )
    def test_date_index_and_values(self, date_format, as_object, date_typ):
        data = [date_typ(year=2020, month=1, day=1), pd.NaT]
        if as_object:
            data.append("a")

        ser = pd.Series(data, index=data)

        expected_warning = None
        if date_format == "epoch":
            expected = '{"1577836800000":1577836800000,"null":null}'
            expected_warning = Pandas4Warning
        else:
            expected = (
                '{"2020-01-01T00:00:00.000":"2020-01-01T00:00:00.000","null":null}'
            )

        msg = (
            "'epoch' date format is deprecated and will be removed in a future "
            "version, please use 'iso' date format instead."
        )
        with tm.assert_produces_warning(expected_warning, match=msg):
            result = ser.to_json(date_format=date_format)

        if as_object:
            expected = expected.replace("}", ',"a":"a"}')

        assert result == expected

    @pytest.mark.parametrize(
        "infer_word",
        [
            "trade_time",
            "date",
            "datetime",
            "sold_at",
            "modified",
            "timestamp",
            "timestamps",
        ],
    )
    def test_convert_dates_infer(self, infer_word):
        # GH10747

        data = [{"id": 1, infer_word: 1036713600000}, {"id": 2}]
        expected = pd.DataFrame(
            [[1, pd.Timestamp("2002-11-08")], [2, pd.NaT]], columns=["id", infer_word]
        )

        result = pd.read_json(StringIO(ujson_dumps(data)))[["id", infer_word]]
        tm.assert_frame_equal(result, expected)

    def test_convert_dates_infer_unparseable_kept_as_str(self):
        # GH#59227 a column whose name matches the date-inference heuristic
        #  (ends in "_time") but whose values are not parseable dates must be
        #  left untouched rather than raising
        data = [{"id": 1, "event_time": "Thursday, 10:00 p.m."}]
        result = pd.read_json(StringIO(ujson_dumps(data)))
        assert (result["event_time"] == "Thursday, 10:00 p.m.").all()

    @pytest.mark.parametrize(
        "date,date_unit",
        [
            ("2013-01-01T20:43:42.123", None),
            ("2013-01-01T20:43:42.000", None),
            ("2013-01-01T20:43:42", "s"),
            ("2013-01-01T20:43:42.123", "ms"),
            ("2013-01-01T20:43:42.123456", "us"),
            ("2013-01-01T20:43:42.123456789", "ns"),
        ],
    )
    def test_date_format_frame(self, date, date_unit, datetime_frame):
        df = datetime_frame

        df["date"] = pd.Timestamp(date)
        df.iloc[1, df.columns.get_loc("date")] = pd.NaT
        df.iloc[5, df.columns.get_loc("date")] = pd.NaT
        if date_unit:
            json = df.to_json(date_format="iso", date_unit=date_unit)
        else:
            json = df.to_json(date_format="iso")
        assert f'"{date}"' in json

        result = pd.read_json(StringIO(json))
        expected = df.copy()
        if date_unit == "ns":
            expected.index = expected.index.as_unit("ns")
        tm.assert_frame_equal(result, expected)

    def test_date_format_frame_raises(self, datetime_frame):
        df = datetime_frame
        msg = "Invalid value 'foo' for option 'date_unit'"
        with pytest.raises(ValueError, match=msg):
            df.to_json(date_format="iso", date_unit="foo")

    @pytest.mark.parametrize("date_format", ["%Y", pd.NA])
    def test_invalid_date_format(self, frame_or_series, date_format):
        # GH 72530
        obj = frame_or_series([pd.Timestamp("2020-01-01")])
        msg = f"date_format must be None, 'epoch', or 'iso', got {date_format!r}"
        with pytest.raises(ValueError, match=msg):
            obj.to_json(date_format=date_format)

    @pytest.mark.parametrize(
        "date,date_unit",
        [
            ("2013-01-01T20:43:42.123", None),
            ("2013-01-01T20:43:42.000", None),
            ("2013-01-01T20:43:42", "s"),
            ("2013-01-01T20:43:42.123", "ms"),
            ("2013-01-01T20:43:42.123456", "us"),
            ("2013-01-01T20:43:42.123456789", "ns"),
        ],
    )
    def test_date_format_series(self, date, date_unit, datetime_series):
        ts = pd.Series(pd.Timestamp(date), index=datetime_series.index)
        ts.iloc[1] = pd.NaT
        ts.iloc[5] = pd.NaT
        if date_unit:
            json = ts.to_json(date_format="iso", date_unit=date_unit)
        else:
            json = ts.to_json(date_format="iso")
        assert f'"{date}"' in json

        result = pd.read_json(StringIO(json), typ="series")
        expected = ts.copy()
        if date_unit == "ns":
            expected.index = expected.index.as_unit("ns")
        tm.assert_series_equal(result, expected)

    def test_date_format_series_raises(self, datetime_series):
        ts = pd.Series(
            pd.Timestamp("20130101 20:43:42.123"), index=datetime_series.index
        )
        msg = "Invalid value 'foo' for option 'date_unit'"
        with pytest.raises(ValueError, match=msg):
            ts.to_json(date_format="iso", date_unit="foo")

    def test_date_unit(self, unit, datetime_frame):
        df = datetime_frame
        df["date"] = pd.Timestamp("20130101 20:43:42")
        dl = df.columns.get_loc("date")
        df.iloc[1, dl] = pd.Timestamp("19710101 20:43:42")
        df.iloc[2, dl] = pd.Timestamp("21460101 20:43:42")
        df.iloc[4, dl] = pd.NaT

        msg = (
            "'epoch' date format is deprecated and will be removed in a future "
            "version, please use 'iso' date format instead."
        )
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            json = df.to_json(date_format="epoch", date_unit=unit)

        # force date unit
        result = pd.read_json(StringIO(json), date_unit=unit)
        expected = df.copy()
        out_unit = unit if unit == "ns" else "us"
        expected["date"] = expected["date"].dt.as_unit(out_unit)
        expected.index = expected.index.as_unit(out_unit)
        tm.assert_frame_equal(result, expected)

        # detect date unit
        result = pd.read_json(StringIO(json), date_unit=None)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "df, warn",
        [
            (pd.DataFrame({"A": ["a", "b", "c"], "B": np.arange(3)}), None),
            (pd.DataFrame({"A": [True, False, False]}), None),
            (
                pd.DataFrame(
                    {"A": ["a", "b", "c"], "B": pd.to_timedelta(np.arange(3), unit="D")}
                ),
                Pandas4Warning,
            ),
            (
                pd.DataFrame(
                    {"A": pd.to_datetime(["2020-01-01", "2020-02-01", "2020-03-01"])}
                ),
                Pandas4Warning,
            ),
            # the index and the columns are written as epoch integers too, so a
            # datetime-like index or set of column labels must warn as well
            # (GH#65868)
            (
                pd.DataFrame(
                    {"A": [1, 2, 3]},
                    index=pd.to_datetime(["2020-01-01", "2020-02-01", "2020-03-01"]),
                ),
                Pandas4Warning,
            ),
            (
                pd.DataFrame(
                    {"A": [1, 2, 3]}, index=pd.to_timedelta(np.arange(3), unit="D")
                ),
                Pandas4Warning,
            ),
            (
                pd.DataFrame(
                    [[1, 2]], columns=pd.to_datetime(["2020-01-01", "2020-02-01"])
                ),
                Pandas4Warning,
            ),
            (
                pd.Series(
                    [1, 2, 3],
                    index=pd.to_datetime(["2020-01-01", "2020-02-01", "2020-03-01"]),
                ),
                Pandas4Warning,
            ),
        ],
    )
    def test_default_epoch_date_format_deprecated(self, df, warn):
        # GH 57063, GH 65868
        msg = "The default formatting of datetime/timedelta values will change"
        with tm.assert_produces_warning(warn, match=msg):
            df.to_json()

    @pytest.mark.parametrize(
        "dtype_backend", [None, pytest.param("pyarrow", marks=td.skip_if_no("pyarrow"))]
    )
    @pytest.mark.parametrize("unit", ["s", "ms", "us"])
    def test_iso_non_nano_datetimes(self, dtype_backend, unit):
        # Test that numpy datetimes
        # in an Index or a column with non-nano resolution can be serialized
        # correctly
        # GH53686
        index = pd.DatetimeIndex(
            [np.datetime64("2023-01-01T11:22:33.123456", unit)],
            dtype=f"datetime64[{unit}]",
        )
        df = pd.DataFrame(
            {
                "date": pd.Series(
                    [np.datetime64("2022-01-01T11:22:33.123456", unit)],
                    dtype=f"datetime64[{unit}]",
                    index=index,
                ),
                "date_obj": pd.Series(
                    [np.datetime64("2023-01-01T11:22:33.123456", unit)],
                    dtype=object,
                    index=index,
                ),
            },
        )
        expected = df.copy()
        expected.index = expected.index.as_unit("us")
        expected["date"] = expected["date"].dt.as_unit("us")
        expected["date_obj"] = expected["date_obj"].astype("datetime64[us]")

        if dtype_backend is not None:
            df = df.convert_dtypes(dtype_backend=dtype_backend)

        json = df.to_json(date_format="iso", date_unit=unit)
        depr_msg = "The 'convert_dates' keyword in read_json is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=depr_msg):
            result = pd.read_json(StringIO(json), convert_dates=["date", "date_obj"])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("unit", ["s", "ms", "us", "ns"])
    def test_epoch_non_nano_datetimes(self, unit):
        # GH#57738 a non-nano datetime column or index serialized with the
        # (deprecated) "epoch" date format must use the underlying integer
        # values in ``unit``, not values rescaled as if they were nanoseconds
        index = pd.DatetimeIndex(
            ["2023-09-29 02:55:54", "2023-09-29 02:56:03"],
            dtype=f"datetime64[{unit}]",
        )
        df = pd.DataFrame({"date": pd.Series(index, index=index)})

        msg = "'epoch' date format is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = df.to_json(date_format="epoch", date_unit=unit)

        # both the column values and the index labels are the underlying i8
        # values expressed in ``unit`` (the two timestamps stay distinct)
        i8 = list(index.asi8)
        parsed = json.loads(result)["date"]
        assert [int(key) for key in parsed] == i8
        assert list(parsed.values()) == i8

        # and the frame round-trips (GH#55827), except for exact unit
        depr_msg = "The 'convert_dates' keyword in read_json is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=depr_msg):
            roundtripped = pd.read_json(StringIO(result), convert_dates=["date"])
        out_unit = unit if unit == "ns" else "us"
        expected = df.astype(f"datetime64[{out_unit}]")
        expected.index = expected.index.as_unit(out_unit)
        tm.assert_frame_equal(roundtripped, expected)

    @pytest.mark.parametrize("date_unit", ["s", "ms", "us", "ns"])
    @pytest.mark.parametrize("wrapper", ["category", "sparse"])
    @pytest.mark.parametrize("frame", [True, False])
    @pytest.mark.parametrize(
        "values",
        [
            # the pre-epoch entries must round the same way the dense path
            # rounds, i.e. down rather than toward zero
            pd.DatetimeIndex(["1969-12-31 23:59:59.500000", "2023-09-29 02:56:03"]),
            pd.TimedeltaIndex(["-1 days +23:59:59.500000", "2 days"]),
        ],
    )
    def test_epoch_datetimelike_behind_other_dtype(
        self, values, frame, wrapper, date_unit
    ):
        # GH#66709 datetime-likes behind a dtype that is not itself datetime64
        # must still be scaled to date_unit; Sparse used to raise instead
        dense = pd.Series(values)
        dtype = "category" if wrapper == "category" else pd.SparseDtype(values.dtype)
        wrapped = dense.astype(dtype)
        if frame:
            # DataFrame columns reach the encoder through a different path
            # than Series values
            dense = dense.to_frame("a")
            wrapped = wrapped.to_frame("a")

        msg = "'epoch' date format is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            expected = dense.to_json(date_format="epoch", date_unit=date_unit)
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = wrapped.to_json(date_format="epoch", date_unit=date_unit)
        assert result == expected

    @pytest.mark.parametrize("date_unit", ["s", "ms", "us", "ns"])
    @pytest.mark.parametrize("axis", ["index", "columns"])
    def test_epoch_categorical_datetime_labels(self, axis, date_unit):
        # GH#66709 labels holding datetimes behind a non-datetime64 dtype are
        # scaled to date_unit like a DatetimeIndex would be; scaling two labels
        # into the same second used to be possible, giving duplicate JSON keys
        index = pd.DatetimeIndex(
            ["1969-12-31 23:59:59.500000", "1970-01-01 00:00:00.500000"]
        )

        def to_json(labels):
            if axis == "index":
                obj = pd.Series([1, 2], index=labels)
            else:
                obj = pd.DataFrame([[1, 2]], columns=labels)
            return obj.to_json(date_format="epoch", date_unit=date_unit)

        msg = "'epoch' date format is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            expected = to_json(index)
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = to_json(pd.CategoricalIndex(index))
        assert result == expected

    @pytest.mark.parametrize("wrapper", ["category", "sparse"])
    def test_epoch_out_of_bounds_for_date_unit(self, wrapper):
        # GH#66709 scaling to a finer date_unit than the values can hold raises
        # instead of silently wrapping around
        values = pd.DatetimeIndex(["9999-01-01"])
        dtype = "category" if wrapper == "category" else pd.SparseDtype(values.dtype)

        msg = "Datetime value is out of bounds for the requested date_unit"
        with pytest.raises(OverflowError, match=msg):
            with tm.assert_produces_warning(
                Pandas4Warning, match="'epoch' date format is deprecated"
            ):
                pd.Series(values).astype(dtype).to_json(
                    date_format="epoch", date_unit="ns"
                )

    @pytest.mark.parametrize("orient", ["index", "columns", "split"])
    @pytest.mark.parametrize("axis", ["index", "columns"])
    def test_epoch_out_of_bounds_for_date_unit_labels(self, axis, orient):
        # GH#66709 the same overflow reached through the label path must
        # surface, not be masked while retrieving the remaining axes
        labels = pd.CategoricalIndex(pd.DatetimeIndex(["9999-01-01"]))
        df = pd.DataFrame([[1]], **{axis: labels})

        msg = "Datetime value is out of bounds for the requested date_unit"
        with pytest.raises(OverflowError, match=msg):
            with tm.assert_produces_warning(
                Pandas4Warning, match="'epoch' date format is deprecated"
            ):
                df.to_json(orient=orient, date_format="epoch", date_unit="ns")

    @td.skip_if_no("pyarrow")
    @pytest.mark.parametrize("date_unit", ["s", "ms", "us"])
    @pytest.mark.parametrize("dtype", ["date32[pyarrow]", "date64[pyarrow]"])
    @pytest.mark.parametrize("frame", [True, False])
    def test_epoch_pyarrow_date(self, frame, dtype, date_unit):
        # GH#72399 pyarrow dates have no as_unit and used to raise
        # NotImplementedError; they are written like the same datetime64 values
        dates = [
            datetime.date(1969, 12, 31),
            datetime.date(2024, 1, 1),
            None,
            datetime.date(9999, 12, 31),
        ]
        dense = pd.Series(pd.array(dates, dtype="datetime64[s]"))
        ser = pd.Series(dates, dtype=dtype)
        if frame:
            dense = dense.to_frame("a")
            ser = ser.to_frame("a")

        msg = "'epoch' date format is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            expected = dense.to_json(date_format="epoch", date_unit=date_unit)
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = ser.to_json(date_format="epoch", date_unit=date_unit)
        assert result == expected

    @td.skip_if_no("pyarrow")
    @pytest.mark.parametrize("dtype", ["date32[pyarrow]", "date64[pyarrow]"])
    @pytest.mark.parametrize("axis", ["index", "columns"])
    def test_epoch_pyarrow_date_labels(self, axis, dtype):
        # GH#72399
        dates = [datetime.date(1969, 12, 31), datetime.date(2024, 1, 1)]
        dense = pd.Index(pd.array(dates, dtype="datetime64[s]"))
        labels = pd.Index(dates, dtype=dtype)

        def to_json(labels):
            if axis == "index":
                obj = pd.Series([1, 2], index=labels)
            else:
                obj = pd.DataFrame([[1, 2]], columns=labels)
            return obj.to_json(date_format="epoch", date_unit="s")

        msg = "'epoch' date format is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            expected = to_json(dense)
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = to_json(labels)
        assert result == expected

    def test_weird_nested_json(self):
        # this used to core dump the parser
        s = r"""{
        "status": "success",
        "data": {
        "posts": [
            {
            "id": 1,
            "title": "A blog post",
            "body": "Some useful content"
            },
            {
            "id": 2,
            "title": "Another blog post",
            "body": "More content"
            }
           ]
          }
        }"""
        pd.read_json(StringIO(s))

    def test_doc_example(self):
        dfj2 = pd.DataFrame(
            np.random.default_rng(2).standard_normal((5, 2)), columns=list("AB")
        )
        dfj2["date"] = pd.Timestamp("20130101")
        dfj2["ints"] = range(5)
        dfj2["bools"] = True
        dfj2.index = pd.date_range("20130101", periods=5)

        msg = "The default formatting of datetime/timedelta values will change"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            json = StringIO(dfj2.to_json())
        result = pd.read_json(json, dtype={"ints": np.int64, "bools": np.bool_})
        tm.assert_frame_equal(result, result)

    def test_round_trip_exception(self, datapath):
        # GH 3867
        path = datapath("io", "json", "data", "teams.csv")
        df = pd.read_csv(path)
        s = df.to_json()

        result = pd.read_json(StringIO(s))
        res = result.reindex(index=df.index, columns=df.columns)
        res = res.fillna(np.nan)
        tm.assert_frame_equal(res, df)

    @pytest.mark.network
    @pytest.mark.single_cpu
    def test_url_not_found(self, httpserver):
        # GH#29125 a failed fetch must not be reported as a missing file
        httpserver.serve_content("not found", code=404)

        with tm.raises_http_error(match="HTTP Error 404"):
            pd.read_json(httpserver.url)

    @pytest.mark.network
    @pytest.mark.single_cpu
    def test_url(self, httpserver):
        data = '{"created_at": ["2023-06-23T18:21:36Z"], "closed_at": ["2023-06-23T18:21:36"], "updated_at": ["2023-06-23T18:21:36Z"]}\n'  # noqa: E501
        httpserver.serve_content(content=data)
        depr_msg = "The 'convert_dates' keyword in read_json is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=depr_msg):
            result = pd.read_json(httpserver.url, convert_dates=True)
        for field, dtype in [
            ["created_at", pd.DatetimeTZDtype("us", tz="UTC")],
            ["closed_at", "datetime64[us]"],
            ["updated_at", pd.DatetimeTZDtype("us", tz="UTC")],
        ]:
            assert result[field].dtype == dtype

    def test_timedelta(self, unit):
        ser = pd.Series([timedelta(23), timedelta(seconds=5)], dtype=f"m8[{unit}]")
        assert ser.dtype == f"timedelta64[{unit}]"

        msg = "The default formatting of datetime/timedelta values will change"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = pd.read_json(StringIO(ser.to_json()), typ="series")
        expected = ser.dt.as_unit("ms").astype("int64")
        tm.assert_series_equal(result, expected)

        ser = pd.Series(
            [timedelta(23), timedelta(seconds=5)],
            index=pd.Index([0, 1]),
            dtype=f"m8[{unit}]",
        )
        assert ser.dtype == f"timedelta64[{unit}]"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = pd.read_json(StringIO(ser.to_json()), typ="series")
        tm.assert_series_equal(result, expected)

        frame = pd.DataFrame([timedelta(23), timedelta(seconds=5)], dtype=f"m8[{unit}]")
        assert frame[0].dtype == f"timedelta64[{unit}]"

        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            json = frame.to_json()
        result = pd.read_json(StringIO(json))
        expected = frame.copy()
        expected[0] = expected[0].dt.as_unit("ms").astype("int64")
        tm.assert_frame_equal(result, expected)

    def test_timedelta2(self):
        frame = pd.DataFrame(
            {
                "a": [timedelta(days=23), timedelta(seconds=5)],
                "b": [1, 2],
                "c": pd.date_range(start="20130101", periods=2),
            }
        )
        msg = "The default formatting of datetime/timedelta values will change"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            data = StringIO(frame.to_json(date_unit="ns"))
        result = pd.read_json(data)
        expected = frame.copy()
        expected["a"] = expected["a"].dt.as_unit("ns").astype("int64")
        expected["c"] = expected["c"].dt.as_unit("ns").astype("int64")
        tm.assert_frame_equal(result, expected)

    def test_mixed_timedelta_datetime(self):
        td = timedelta(23)
        ts = pd.Timestamp("20130101")
        frame = pd.DataFrame({"a": [td, ts]}, dtype=object)

        expected = pd.DataFrame(
            {"a": [pd.Timedelta(td).as_unit("ns")._value, ts.as_unit("ns")._value]}
        )
        data = StringIO(frame.to_json(date_unit="ns"))
        result = pd.read_json(data, dtype={"a": "int64"})
        tm.assert_frame_equal(result, expected, check_index_type=False)

    @pytest.mark.parametrize("as_object", [True, False])
    @pytest.mark.parametrize("date_format", ["iso", "epoch"])
    @pytest.mark.parametrize("timedelta_typ", [pd.Timedelta, timedelta])
    def test_timedelta_to_json(self, as_object, date_format, timedelta_typ):
        # GH28156: to_json not correctly formatting Timedelta
        data = [timedelta_typ(days=1), timedelta_typ(days=2), pd.NaT]
        if as_object:
            data.append("a")

        ser = pd.Series(data, index=data)
        if not as_object:
            ser = ser.astype("m8[ns]")
            ser.index = ser.index.astype("m8[ns]")
        expected_warning = None
        if date_format == "iso":
            expected = (
                '{"P1DT0H0M0S":"P1DT0H0M0S","P2DT0H0M0S":"P2DT0H0M0S","null":null}'
            )
        else:
            expected_warning = Pandas4Warning
            expected = '{"86400000":86400000,"172800000":172800000,"null":null}'

        if as_object:
            expected = expected.replace("}", ',"a":"a"}')

        msg = (
            "'epoch' date format is deprecated and will be removed in a future "
            "version, please use 'iso' date format instead."
        )
        with tm.assert_produces_warning(expected_warning, match=msg):
            result = ser.to_json(date_format=date_format)
        assert result == expected

    @pytest.mark.parametrize("as_object", [True, False])
    def test_timedelta_to_json_fractional_precision(self, as_object):
        data = [pd.Timedelta(milliseconds=42)]
        ser = pd.Series(data, index=data)
        # the index is timedelta-like, so the default epoch warning fires even
        # when the values are object-dtype (GH#65868)
        warn = Pandas4Warning
        if as_object:
            ser = ser.astype(object)
            ser.index = ser.index.astype(object)
            warn = None

        msg = "The default formatting of datetime/timedelta values will change"
        with tm.assert_produces_warning(warn, match=msg):
            result = ser.to_json()
        expected = '{"42":42}'
        assert result == expected

    @pytest.mark.parametrize("base_typ", [datetime.date, datetime.timedelta])
    def test_to_json_datetimelike_subclass_missing_creso(self, base_typ):
        # GH#65904 a datetime.date/timedelta subclass carrying a "_value"
        # attribute but no "_creso" reached get_long_attr and segfaulted; it
        # should raise cleanly instead
        class Fake(base_typ):
            _value = 5

        obj = Fake(2020, 1, 1) if base_typ is datetime.date else Fake(5)
        # dtype=object keeps the subclass instance for the timedelta case, which
        # would otherwise be inferred to timedelta64
        index = pd.Index([obj], dtype=object)
        ser = pd.Series([1], index=index)
        with pytest.raises(AttributeError, match="_creso"):
            ser.to_json(date_format="iso")

    def test_to_json_iso_datetime_conversion_failure_raises(self):
        # GH#69461 PyDateTimeToIso returned NULL without setting errorMsg,
        # which segfaulted instead of propagating the Python exception
        class BadTZ(datetime.tzinfo):
            def utcoffset(self, dt):
                raise RuntimeError("boom")

        ser = pd.Series([datetime.datetime(2020, 1, 1, tzinfo=BadTZ())], dtype=object)
        with pytest.raises(RuntimeError, match="boom"):
            ser.to_json(date_format="iso")

    def test_default_handler(self):
        value = object()
        frame = pd.DataFrame({"a": [7, value]})
        expected = pd.DataFrame({"a": [7, str(value)]})
        result = pd.read_json(StringIO(frame.to_json(default_handler=str)))
        tm.assert_frame_equal(expected, result, check_index_type=False)

    def test_default_handler_indirect(self):
        def default(obj):
            if isinstance(obj, complex):
                return [("mathjs", "Complex"), ("re", obj.real), ("im", obj.imag)]
            return str(obj)

        df_list = [
            9,
            pd.DataFrame(
                {"a": [1, "STR", complex(4, -5)], "b": [float("nan"), None, "N/A"]},
                columns=["a", "b"],
            ),
        ]
        expected = (
            '[9,[[1,null],["STR",null],[[["mathjs","Complex"],'
            '["re",4.0],["im",-5.0]],"N\\/A"]]]'
        )
        assert (
            ujson_dumps(df_list, default_handler=default, orient="values") == expected
        )

    def test_default_handler_numpy_unsupported_dtype(self):
        # GH12554 to_json raises 'Unhandled numpy dtype 15'
        df = pd.DataFrame(
            {"a": [1, 2.3, complex(4, -5)], "b": [float("nan"), None, complex(1.2, 0)]},
            columns=["a", "b"],
        )
        expected = (
            '[["(1+0j)","(nan+0j)"],["(2.3+0j)","(nan+0j)"],["(4-5j)","(1.2+0j)"]]'
        )
        assert df.to_json(default_handler=str, orient="values") == expected

    def test_default_handler_raises(self):
        msg = "raisin"

        def my_handler_raises(obj):
            raise TypeError(msg)

        with pytest.raises(TypeError, match=msg):
            pd.DataFrame({"a": [1, 2, object()]}).to_json(
                default_handler=my_handler_raises
            )
        with pytest.raises(TypeError, match=msg):
            pd.DataFrame({"a": [1, 2, complex(4, -5)]}).to_json(
                default_handler=my_handler_raises
            )

    def test_categorical(self):
        # GH4377 df.to_json segfaults with non-ndarray blocks
        df = pd.DataFrame({"A": ["a", "b", "c", "a", "b", "b", "a"]})
        df["B"] = df["A"]
        expected = df.to_json()

        df["B"] = df["A"].astype("category")
        assert expected == df.to_json()

        s = df["A"]
        sc = df["B"]
        assert s.to_json() == sc.to_json()

    def test_datetime_tz(self, unit):
        # GH4377 df.to_json segfaults with non-ndarray blocks
        tz_range = pd.date_range("20130101", periods=3, tz="America/New_York").as_unit(
            unit
        )
        tz_naive = tz_range.tz_convert("utc").tz_localize(None)

        df = pd.DataFrame(
            {"A": tz_range, "B": pd.date_range("20130101", periods=3).as_unit(unit)}
        )

        df_naive = df.copy()
        df_naive["A"] = tz_naive
        msg = "The default formatting of datetime/timedelta values will change"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            expected = df_naive.to_json()
            assert expected == df.to_json()

        stz = pd.Series(tz_range)
        s_naive = pd.Series(tz_naive)
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            assert stz.to_json() == s_naive.to_json()

    def test_sparse(self):
        # GH4377 df.to_json segfaults with non-ndarray blocks
        df = pd.DataFrame(np.random.default_rng(2).standard_normal((10, 4)))
        df.loc[:8] = np.nan

        sdf = df.astype("Sparse")
        expected = df.to_json()
        assert expected == sdf.to_json()

        s = pd.Series(np.random.default_rng(2).standard_normal(10))
        s.loc[:8] = np.nan
        ss = s.astype("Sparse")

        expected = s.to_json()
        assert expected == ss.to_json()

    @pytest.mark.parametrize(
        "ts",
        [
            pd.Timestamp("2013-01-10 05:00:00Z"),
            pd.Timestamp("2013-01-10 00:00:00", tz="America/New_York"),
            pd.Timestamp("2013-01-10 00:00:00-0500"),
        ],
    )
    def test_tz_is_utc(self, ts):
        exp = '"2013-01-10T05:00:00.000Z"'

        assert ujson_dumps(ts, iso_dates=True) == exp
        dt = ts.to_pydatetime()
        assert ujson_dumps(dt, iso_dates=True) == exp

    def test_tz_is_naive(self):
        ts = pd.Timestamp("2013-01-10 05:00:00")
        exp = '"2013-01-10T05:00:00.000"'

        assert ujson_dumps(ts, iso_dates=True) == exp
        dt = ts.to_pydatetime()
        assert ujson_dumps(dt, iso_dates=True) == exp

    @pytest.mark.parametrize(
        "tz_range",
        [
            pd.date_range("2013-01-01 05:00:00Z", periods=2, unit="ns"),
            pd.date_range(
                "2013-01-01 00:00:00", periods=2, tz="America/New_York", unit="ns"
            ),
            pd.date_range("2013-01-01 00:00:00-0500", periods=2, unit="ns"),
        ],
    )
    def test_tz_range_is_utc(self, tz_range):
        exp = '["2013-01-01T05:00:00.000Z","2013-01-02T05:00:00.000Z"]'
        serexp = '{"0":"2013-01-01T05:00:00.000Z","1":"2013-01-02T05:00:00.000Z"}'
        dfexp = '{"DT":{"0":"2013-01-01T05:00:00.000Z","1":"2013-01-02T05:00:00.000Z"}}'
        splitexp = (
            '{"name":null,'
            '"data":["2013-01-01T05:00:00.000Z","2013-01-02T05:00:00.000Z"]}'
        )

        assert ujson_dumps(tz_range, iso_dates=True) == exp
        dti = pd.DatetimeIndex(tz_range)
        # Ensure datetimes in object array are serialized correctly
        # in addition to the normal DTI case
        assert ujson_dumps(dti, iso_dates=True) == exp
        assert ujson_dumps(dti, orient="split", iso_dates=True) == splitexp
        assert ujson_dumps(dti.astype(object), iso_dates=True) == exp
        # Series[dt64tz] must preserve the tz like the DTI case
        assert ujson_dumps(pd.Series(dti), iso_dates=True) == serexp
        df = pd.DataFrame({"DT": dti})
        result = ujson_dumps(df, iso_dates=True)
        assert result == dfexp
        assert ujson_dumps(df.astype({"DT": object}), iso_dates=True) == dfexp

    def test_tz_range_is_naive(self):
        dti = pd.date_range("2013-01-01 05:00:00", periods=2, unit="ns")

        exp = '["2013-01-01T05:00:00.000","2013-01-02T05:00:00.000"]'
        serexp = '{"0":"2013-01-01T05:00:00.000","1":"2013-01-02T05:00:00.000"}'
        dfexp = '{"DT":{"0":"2013-01-01T05:00:00.000","1":"2013-01-02T05:00:00.000"}}'
        splitexp = (
            '{"name":null,"data":["2013-01-01T05:00:00.000","2013-01-02T05:00:00.000"]}'
        )

        # Ensure datetimes in object array are serialized correctly
        # in addition to the normal DTI case
        assert ujson_dumps(dti, iso_dates=True) == exp
        assert ujson_dumps(dti, orient="split", iso_dates=True) == splitexp
        assert ujson_dumps(dti.astype(object), iso_dates=True) == exp
        assert ujson_dumps(pd.Series(dti), iso_dates=True) == serexp
        df = pd.DataFrame({"DT": dti})
        result = ujson_dumps(df, iso_dates=True)
        assert result == dfexp
        assert ujson_dumps(df.astype({"DT": object}), iso_dates=True) == dfexp

    @pytest.mark.parametrize(
        "orient", ["split", "records", "index", "columns", "values"]
    )
    def test_tz_aware_to_json_matches_object(self, orient):
        # tz-aware datetime values and labels serialize identically to the
        # equivalent object-dtype Timestamps for every orient, keeping the
        # trailing "Z" -- the "split" data path in particular regressed when
        # values were taken straight from the datetime64 ndarray
        dti = pd.date_range("2013-01-01 05:00:00", periods=2, tz="America/New_York")
        ser = pd.Series(dti, index=dti)
        expected = pd.Series(dti.astype(object), index=dti.astype(object))
        assert ser.to_json(orient=orient, date_format="iso") == expected.to_json(
            orient=orient, date_format="iso"
        )
        df = pd.DataFrame({"A": dti}, index=dti)
        df_expected = pd.DataFrame({"A": dti.astype(object)}, index=dti.astype(object))
        assert df.to_json(orient=orient, date_format="iso") == df_expected.to_json(
            orient=orient, date_format="iso"
        )

    @pytest.mark.parametrize("tz", ["Asia/Tokyo", "America/Los_Angeles"])
    def test_tz_aware_sub_minute_offset(self, tz):
        # local mean time offsets carry seconds (Asia/Tokyo is +09:18:59 before
        # 1888, America/Los_Angeles is -07:52:58 before 1883); those seconds used to be
        # truncated away, shifting the serialized UTC instant by up to 59s
        dti = pd.DatetimeIndex(["1800-01-01"], tz="UTC").tz_convert(tz)
        assert dti[0].utcoffset().total_seconds() % 60 != 0

        for frame in [
            pd.DataFrame({"a": dti}),
            pd.DataFrame({"a": dti.astype(object)}),
        ]:
            result = frame.to_json(date_format="iso", date_unit="s")
            assert result == '{"a":{"0":"1800-01-01T00:00:00Z"}}'

        # the same conversion runs for index labels
        result = pd.DataFrame({"a": [1]}, index=dti.astype(object)).to_json(
            date_format="iso", date_unit="s"
        )
        assert result == '{"a":{"1800-01-01T00:00:00Z":1}}'

    def test_tz_aware_index_naive_datetime64_data(self):
        # GH#66007 a dt64tz index must not leak a stale UTC flag onto naive
        # np.datetime64 scalars serialized from object-dtype data
        idx = pd.DatetimeIndex(["2020-01-01", "2020-01-02"], tz="UTC")
        ser = pd.Series(
            np.array(
                [np.datetime64("2021-06-01"), np.datetime64("2021-06-02")],
                dtype=object,
            ),
            index=idx,
        )
        result = ser.to_json(orient="split", date_format="iso")
        expected = (
            '{"name":null,'
            '"index":["2020-01-01T00:00:00.000Z","2020-01-02T00:00:00.000Z"],'
            '"data":["2021-06-01T00:00:00.000","2021-06-02T00:00:00.000"]}'
        )
        assert result == expected

    @pytest.mark.parametrize("tz", [None, "UTC", "America/New_York"])
    def test_timestamp_nanoseconds_preserved(self, tz):
        # GH#53473 Timestamps serialized as objects (including tz-aware
        # DataFrame columns) used to drop their sub-microsecond part
        dti = pd.DatetimeIndex(["2023-01-01 00:00:00.333333333"]).tz_localize(tz)
        suffix = "" if tz is None else "Z"
        utc_hour = "05" if tz == "America/New_York" else "00"
        iso = f"2023-01-01T{utc_hour}:00:00.333333333{suffix}"
        epoch = dti.as_unit("ns").asi8[0]

        for df in [pd.DataFrame({"a": dti}), pd.DataFrame({"a": dti.astype(object)})]:
            result = df.to_json(date_format="iso", date_unit="ns")
            assert result == f'{{"a":{{"0":"{iso}"}}}}'
            with tm.assert_produces_warning(Pandas4Warning, match="'epoch' date"):
                result = df.to_json(date_format="epoch", date_unit="ns")
            assert result == f'{{"a":{{"0":{epoch}}}}}'

        df = pd.DataFrame({"a": [1]}, index=dti.astype(object))
        result = df.to_json(date_format="iso", date_unit="ns")
        assert result == f'{{"a":{{"{iso}":1}}}}'

    @pytest.mark.parametrize(
        "value, units",
        [
            (pd.Timestamp("1960-06-15 12:34:56.123456789", tz="UTC"), "s ms us ns"),
            (datetime.datetime(1960, 6, 15, 12, 34, 56, 123456), "s ms us ns"),
            # outside the nanosecond bounds
            (datetime.datetime(3000, 1, 1), "s ms us"),
        ],
    )
    def test_datetime_object_epoch_matches_datetime64(self, value, units):
        # GH#53473 object datetimes round like datetime64 values (toward
        # negative infinity) and are not scaled through nanoseconds
        ser = pd.Series([value])
        obj_ser = pd.Series([value], dtype=object)
        msg = "'epoch' date"
        for unit in units.split():
            with tm.assert_produces_warning(Pandas4Warning, match=msg):
                expected = ser.to_json(date_format="epoch", date_unit=unit)
            with tm.assert_produces_warning(Pandas4Warning, match=msg):
                result = obj_ser.to_json(date_format="epoch", date_unit=unit)
            assert result == expected

    def test_read_inline_jsonl(self):
        # GH9180

        result = pd.read_json(
            StringIO('{"a": 1, "b": 2}\n{"b":2, "a" :1}\n'), lines=True
        )
        expected = pd.DataFrame([[1, 2], [1, 2]], columns=["a", "b"])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.single_cpu
    @pytest.mark.network
    def test_read_s3_jsonl(self, s3_bucket_public_with_data, s3so):
        # GH17200
        result = pd.read_json(
            f"s3n://{s3_bucket_public_with_data.name}/items.jsonl",
            lines=True,
            storage_options=s3so,
        )
        expected = pd.DataFrame([[1, 2], [1, 2]], columns=["a", "b"])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.single_cpu
    @pytest.mark.network
    def test_read_s3_jsonl_chunksize(self, s3_bucket_public_with_data, s3so):
        # GH47659 - reading a binary (e.g. S3) stream in chunks used to raise
        # "TypeError: initial_value must be str or None, not bytes"
        with pd.read_json(
            f"s3n://{s3_bucket_public_with_data.name}/items.jsonl",
            lines=True,
            chunksize=1,
            storage_options=s3so,
        ) as reader:
            result = pd.concat(reader)
        expected = pd.DataFrame([[1, 2], [1, 2]], columns=["a", "b"])
        tm.assert_frame_equal(result, expected)

    def test_read_local_jsonl(self, temp_file):
        # GH17200
        with open(temp_file, "w", encoding="utf-8") as infile:
            infile.write('{"a": 1, "b": 2}\n{"b":2, "a" :1}\n')
        result = pd.read_json(temp_file, lines=True)
        expected = pd.DataFrame([[1, 2], [1, 2]], columns=["a", "b"])
        tm.assert_frame_equal(result, expected)

    def test_read_jsonl_unicode_chars(self):
        # GH15132: non-ascii unicode characters
        # \u201d == RIGHT DOUBLE QUOTATION MARK

        # simulate file handle
        json = '{"a": "foo”", "b": "bar"}\n{"a": "foo", "b": "bar"}\n'
        json = StringIO(json)
        result = pd.read_json(json, lines=True)
        expected = pd.DataFrame(
            [["foo\u201d", "bar"], ["foo", "bar"]], columns=["a", "b"]
        )
        tm.assert_frame_equal(result, expected)

        # simulate string
        json = StringIO('{"a": "foo”", "b": "bar"}\n{"a": "foo", "b": "bar"}\n')
        result = pd.read_json(json, lines=True)
        expected = pd.DataFrame(
            [["foo\u201d", "bar"], ["foo", "bar"]], columns=["a", "b"]
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("bigNum", [sys.maxsize + 1, -(sys.maxsize + 2)])
    def test_to_json_large_numbers(self, bigNum):
        # GH34473
        series = pd.Series(bigNum, dtype=object, index=["articleId"])
        json = series.to_json()
        expected = '{"articleId":' + str(bigNum) + "}"
        assert json == expected

        df = pd.DataFrame(bigNum, dtype=object, index=["articleId"], columns=[0])
        json = df.to_json()
        expected = '{"0":{"articleId":' + str(bigNum) + "}}"
        assert json == expected

    def test_read_json_int_beyond_float_range(self):
        # GH#20599
        big_num = 10**400
        json = '{"0":{"articleId":' + str(big_num) + "}}"
        result = pd.read_json(StringIO(json))
        expected = pd.DataFrame(big_num, dtype=object, index=["articleId"], columns=[0])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("bigNum", [-(2**63) - 1, 2**64, 5 * 2**63])
    def test_read_json_large_numbers(self, bigNum):
        # GH#20599, GH#26068
        json = '{"0":{"articleId":' + str(bigNum) + "}}"
        result = pd.read_json(StringIO(json), dtype=False)
        expected = pd.DataFrame(bigNum, dtype=object, index=["articleId"], columns=[0])
        tm.assert_frame_equal(result, expected)

        result = pd.read_json(StringIO(json))
        expected = pd.DataFrame(float(bigNum), index=["articleId"], columns=[0])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("value", [str(2**64), f'"{2**64}"'])
    def test_read_json_large_numbers_explicit_dtype_raises(self, value):
        # GH#20599 an explicit dtype that cannot hold the value is not ignored
        json = '{"a":{"0":' + value + ',"1":1}}'
        msg = "|".join(
            [
                "Python int too large to convert to C long",
                # windows, 32bit linux builds
                "int too big to convert",
            ]
        )
        with pytest.raises(OverflowError, match=msg):
            pd.read_json(StringIO(json), dtype={"a": "int64"})

    def test_read_json_large_numbers2(self):
        # GH18842
        json = '{"articleId": "1404366058080022500245"}'
        json = StringIO(json)
        result = pd.read_json(json, typ="series")
        expected = pd.Series(1.404366e21, index=["articleId"])
        tm.assert_series_equal(result, expected)

        json = '{"0": {"articleId": "1404366058080022500245"}}'
        json = StringIO(json)
        result = pd.read_json(json)
        expected = pd.DataFrame(1.404366e21, index=["articleId"], columns=[0])
        tm.assert_frame_equal(result, expected)

    def test_to_jsonl(self):
        # GH9180
        df = pd.DataFrame([[1, 2], [1, 2]], columns=["a", "b"])
        result = df.to_json(orient="records", lines=True)
        expected = '{"a":1,"b":2}\n{"a":1,"b":2}\n'
        assert result == expected

        df = pd.DataFrame([["foo}", "bar"], ['foo"', "bar"]], columns=["a", "b"])
        result = df.to_json(orient="records", lines=True)
        expected = '{"a":"foo}","b":"bar"}\n{"a":"foo\\"","b":"bar"}\n'
        assert result == expected
        tm.assert_frame_equal(pd.read_json(StringIO(result), lines=True), df)

        # GH15096: escaped characters in columns and data
        df = pd.DataFrame([["foo\\", "bar"], ['foo"', "bar"]], columns=["a\\", "b"])
        result = df.to_json(orient="records", lines=True)
        expected = '{"a\\\\":"foo\\\\","b":"bar"}\n{"a\\\\":"foo\\"","b":"bar"}\n'
        assert result == expected

        tm.assert_frame_equal(pd.read_json(StringIO(result), lines=True), df)

    # TODO: there is a near-identical test for pytables; can we share?
    @pytest.mark.xfail(reason="GH#13774 encoding kwarg not supported", raises=TypeError)
    @pytest.mark.parametrize(
        "val",
        [
            [b"E\xc9, 17", b"", b"a", b"b", b"c"],
            [b"E\xc9, 17", b"a", b"b", b"c"],
            [b"EE, 17", b"", b"a", b"b", b"c"],
            [b"E\xc9, 17", b"\xf8\xfc", b"a", b"b", b"c"],
            [b"", b"a", b"b", b"c"],
            [b"\xf8\xfc", b"a", b"b", b"c"],
            [b"A\xf8\xfc", b"", b"a", b"b", b"c"],
            [np.nan, b"", b"b", b"c"],
            [b"A\xf8\xfc", np.nan, b"", b"b", b"c"],
        ],
    )
    @pytest.mark.parametrize("dtype", ["category", object])
    def test_latin_encoding(self, dtype, val, temp_file):
        # GH 13774
        ser = pd.Series(
            [x.decode("latin-1") if isinstance(x, bytes) else x for x in val],
            dtype=dtype,
        )
        encoding = "latin-1"
        ser.to_json(temp_file, encoding=encoding)
        retr = pd.read_json(StringIO(temp_file), encoding=encoding)
        tm.assert_series_equal(ser, retr, check_categorical=False)

    def test_data_frame_size_after_to_json(self):
        # GH15344
        df = pd.DataFrame({"a": [str(1)]})

        size_before = df.memory_usage(index=True, deep=True).sum()
        df.to_json()
        size_after = df.memory_usage(index=True, deep=True).sum()

        assert size_before == size_after

    @pytest.mark.parametrize(
        "index", [None, [1, 2], [1.0, 2.0], ["a", "b"], ["1", "2"], ["1.", "2."]]
    )
    @pytest.mark.parametrize("columns", [["a", "b"], ["1", "2"], ["1.", "2."]])
    def test_from_json_to_json_table_index_and_columns(self, index, columns):
        # GH25433 GH25435
        expected = pd.DataFrame([[1, 2], [3, 4]], index=index, columns=columns)
        dfjson = expected.to_json(orient="table")

        result = pd.read_json(StringIO(dfjson), orient="table")
        tm.assert_frame_equal(result, expected)

    def test_from_json_to_json_table_dtypes(self):
        # GH21345
        expected = pd.DataFrame({"a": [1, 2], "b": [3.0, 4.0], "c": ["5", "6"]})
        dfjson = expected.to_json(orient="table")
        result = pd.read_json(StringIO(dfjson), orient="table")
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("orient", ["split", "records", "index", "columns"])
    def test_to_json_from_json_columns_dtypes(self, orient, using_infer_string):
        # GH21892 GH33205
        expected = pd.DataFrame.from_dict(
            {
                "Integer": pd.Series([1, 2, 3], dtype="int64"),
                "Float": pd.Series([None, 2.0, 3.0], dtype="float64"),
                "Object": pd.Series([None, "", "c"], dtype="object"),
                "Bool": pd.Series([True, False, True], dtype="bool"),
                "Category": pd.Series(["a", "b", None], dtype="category"),
                "Datetime": pd.Series(
                    ["2020-01-01", None, "2020-01-03"], dtype="datetime64[us]"
                ),
            }
        )
        msg = "The default formatting of datetime/timedelta values will change"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            dfjson = expected.to_json(orient=orient)

        if using_infer_string:
            # When this is read back in it is inferred to "str" dtype which
            #  uses NaN instead of None.
            expected.loc[0, "Object"] = np.nan

        result = pd.read_json(
            StringIO(dfjson),
            orient=orient,
            dtype={
                "Integer": "int64",
                "Float": "float64",
                "Object": "object",
                "Bool": "bool",
                "Category": "category",
                "Datetime": "datetime64[ns]",
            },
        )
        tm.assert_frame_equal(result, expected)

    def test_to_json_with_index_as_a_column_name(self):
        df = pd.DataFrame(data={"index": [1, 2], "a": [2, 3]})
        with pytest.raises(
            ValueError, match="Overlapping names between the index and columns"
        ):
            df.to_json(orient="table")

    @pytest.mark.parametrize("dtype", [True, {"b": int, "c": int}])
    def test_read_json_table_dtype_raises(self, dtype):
        # GH21345
        df = pd.DataFrame({"a": [1, 2], "b": [3.0, 4.0], "c": ["5", "6"]})
        dfjson = df.to_json(orient="table")
        msg = "cannot pass both dtype and orient='table'"
        with pytest.raises(ValueError, match=msg):
            pd.read_json(dfjson, orient="table", dtype=dtype)

    @pytest.mark.parametrize("orient", ["index", "columns", "records", "values"])
    def test_read_json_table_empty_axes_dtype(self, orient):
        # GH28558

        expected = pd.DataFrame()
        result = pd.read_json(StringIO("{}"), orient=orient, convert_axes=True)
        tm.assert_index_equal(result.index, expected.index)
        tm.assert_index_equal(result.columns, expected.columns)

    def test_read_json_table_convert_axes_raises(self):
        # GH25433 GH25435
        df = pd.DataFrame([[1, 2], [3, 4]], index=[1.0, 2.0], columns=["1.", "2."])
        dfjson = df.to_json(orient="table")
        msg = "cannot pass both convert_axes and orient='table'"
        with pytest.raises(ValueError, match=msg):
            pd.read_json(dfjson, orient="table", convert_axes=True)

    @pytest.mark.parametrize(
        "data, expected",
        [
            (
                pd.DataFrame([[1, 2], [4, 5]], columns=["a", "b"]),
                {"columns": ["a", "b"], "data": [[1, 2], [4, 5]]},
            ),
            (
                pd.DataFrame([[1, 2], [4, 5]], columns=["a", "b"]).rename_axis("foo"),
                {"columns": ["a", "b"], "data": [[1, 2], [4, 5]]},
            ),
            (
                pd.DataFrame(
                    [[1, 2], [4, 5]],
                    columns=["a", "b"],
                    index=pd.MultiIndex.from_arrays([["a", "b"], ["c", "d"]]),
                ),
                {"columns": ["a", "b"], "data": [[1, 2], [4, 5]]},
            ),
            (pd.Series([1, 2, 3], name="A"), {"name": "A", "data": [1, 2, 3]}),
            (
                pd.Series([1, 2, 3], name="A").rename_axis("foo"),
                {"name": "A", "data": [1, 2, 3]},
            ),
            (
                pd.Series(
                    [1, 2],
                    name="A",
                    index=pd.MultiIndex.from_arrays([["a", "b"], ["c", "d"]]),
                ),
                {"name": "A", "data": [1, 2]},
            ),
        ],
    )
    def test_index_false_to_json_split(self, data, expected):
        # GH 17394
        # Testing index=False in to_json with orient='split'

        result = data.to_json(orient="split", index=False)
        result = json.loads(result)

        assert result == expected

    @pytest.mark.parametrize(
        "data",
        [
            (pd.DataFrame([[1, 2], [4, 5]], columns=["a", "b"])),
            (pd.DataFrame([[1, 2], [4, 5]], columns=["a", "b"]).rename_axis("foo")),
            (
                pd.DataFrame(
                    [[1, 2], [4, 5]],
                    columns=["a", "b"],
                    index=pd.MultiIndex.from_arrays([["a", "b"], ["c", "d"]]),
                )
            ),
            (pd.Series([1, 2, 3], name="A")),
            (pd.Series([1, 2, 3], name="A").rename_axis("foo")),
            (
                pd.Series(
                    [1, 2],
                    name="A",
                    index=pd.MultiIndex.from_arrays([["a", "b"], ["c", "d"]]),
                )
            ),
        ],
    )
    def test_index_false_to_json_table(self, data):
        # GH 17394
        # Testing index=False in to_json with orient='table'

        result = data.to_json(orient="table", index=False)
        result = json.loads(result)

        expected = {
            "schema": pd.io.json.build_table_schema(data, index=False),
            "data": pd.DataFrame(data).to_dict(orient="records"),
        }

        assert result == expected

    @pytest.mark.parametrize("orient", ["index", "columns"])
    def test_index_false_error_to_json(self, orient):
        # GH 17394, 25513
        # Testing error message from to_json with index=False

        df = pd.DataFrame([[1, 2], [4, 5]], columns=["a", "b"])

        msg = (
            "'index=False' is only valid when 'orient' is 'split', "
            "'table', 'records', or 'values'"
        )
        with pytest.raises(ValueError, match=msg):
            df.to_json(orient=orient, index=False)

    @pytest.mark.parametrize("orient", ["records", "values"])
    def test_index_true_error_to_json(self, orient):
        # GH 25513
        # Testing error message from to_json with index=True

        df = pd.DataFrame([[1, 2], [4, 5]], columns=["a", "b"])

        msg = (
            "'index=True' is only valid when 'orient' is 'split', "
            "'table', 'index', or 'columns'"
        )
        with pytest.raises(ValueError, match=msg):
            df.to_json(orient=orient, index=True)

    @pytest.mark.parametrize("orient", ["split", "table"])
    @pytest.mark.parametrize("index", [True, False])
    def test_index_false_from_json_to_json(self, orient, index):
        # GH25170
        # Test index=False in from_json to_json
        expected = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
        dfjson = expected.to_json(orient=orient, index=index)
        result = pd.read_json(StringIO(dfjson), orient=orient)
        tm.assert_frame_equal(result, expected)

    def test_read_timezone_information(self):
        # GH 25546
        result = pd.read_json(
            StringIO('{"2019-01-01T11:00:00.000Z":88}'), typ="series", orient="index"
        )
        exp_dti = pd.DatetimeIndex(["2019-01-01 11:00:00"], dtype="M8[us, UTC]")
        expected = pd.Series([88], index=exp_dti)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "url",
        [
            "s3://example-fsspec/",
            "gcs://another-fsspec/file.json",
            "filecache::s3://yet-another-fsspec/file.json",
            "https://example-site.com/data",
            "some-protocol://data.txt",
        ],
    )
    def test_read_json_with_url_value(self, url):
        # GH 36271
        result = pd.read_json(StringIO(f'{{"url":{{"0":"{url}"}}}}'))
        expected = pd.DataFrame({"url": [url]})
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "compression",
        ["", ".gz", ".bz2", ".tar"],
    )
    def test_read_json_with_very_long_file_path(self, compression):
        # GH 46718
        long_json_path = f"{'a' * 1000}.json{compression}"
        # the strerror text is locale-dependent, so only the path is matched
        with pytest.raises(OSError, match=re.escape(long_json_path)) as excinfo:
            pd.read_json(long_json_path)

        # GH#29125 the path is too long, not missing (Windows and WASM do not
        # report ENAMETOOLONG)
        if not (is_platform_windows() or WASM):
            assert excinfo.value.errno == errno.ENAMETOOLONG

    @pytest.mark.parametrize(
        "date_format,key", [("epoch", 86400000), ("iso", "1970-01-02T00:00:00.000")]
    )
    def test_datetime_as_label(self, date_format, key, unit):
        df = pd.DataFrame(
            [[1]], columns=[(pd.Timestamp(0) + pd.Timedelta("1D")).as_unit(unit)]
        )
        expected = f'{{"{key}":{{"0":1}}}}'

        expected_warning = None
        if date_format == "epoch":
            expected_warning = Pandas4Warning

        msg = (
            "'epoch' date format is deprecated and will be removed in a future "
            "version, please use 'iso' date format instead."
        )
        with tm.assert_produces_warning(expected_warning, match=msg):
            result = df.to_json(date_format=date_format)

        assert result == expected

    @pytest.mark.parametrize(
        "date_format,key", [("epoch", 86400000), ("iso", "P1DT0H0M0S")]
    )
    def test_timedelta_as_label(self, date_format, key, unit):
        df = pd.DataFrame([[1]], columns=[pd.Timedelta("1D").as_unit(unit)])
        expected = f'{{"{key}":{{"0":1}}}}'

        expected_warning = None
        if date_format == "epoch":
            expected_warning = Pandas4Warning

        msg = (
            "'epoch' date format is deprecated and will be removed in a future "
            "version, please use 'iso' date format instead."
        )
        with tm.assert_produces_warning(expected_warning, match=msg):
            result = df.to_json(date_format=date_format)

        assert result == expected

    @pytest.mark.parametrize(
        "orient,expected",
        [
            ("index", "{\"('a', 'b')\":{\"('c', 'd')\":1}}"),
            ("columns", "{\"('c', 'd')\":{\"('a', 'b')\":1}}"),
            # TODO: the below have separate encoding procedures
            pytest.param(
                "split",
                "",
                marks=pytest.mark.xfail(
                    reason="Produces JSON but not in a consistent manner"
                ),
            ),
            pytest.param(
                "table",
                "",
                marks=pytest.mark.xfail(
                    reason="Produces JSON but not in a consistent manner"
                ),
            ),
        ],
    )
    def test_tuple_labels(self, orient, expected):
        # GH 20500
        df = pd.DataFrame(
            [[1]],
            index=pd.Index([("a", "b")], tupleize_cols=False),
            columns=pd.Index([("c", "d")], tupleize_cols=False),
        )
        result = df.to_json(orient=orient)
        assert result == expected

    @pytest.mark.parametrize("indent", [1, 2, 4])
    def test_to_json_indent(self, indent):
        # GH 12004
        df = pd.DataFrame([["foo", "bar"], ["baz", "qux"]], columns=["a", "b"])

        result = df.to_json(indent=indent)
        spaces = " " * indent
        expected = f"""{{
{spaces}"a":{{
{spaces}{spaces}"0":"foo",
{spaces}{spaces}"1":"baz"
{spaces}}},
{spaces}"b":{{
{spaces}{spaces}"0":"bar",
{spaces}{spaces}"1":"qux"
{spaces}}}
}}"""

        assert result == expected

    @pytest.mark.skipif(
        using_string_dtype(),
        reason="Adjust expected when infer_string is default, no bug here, "
        "just a complicated parametrization",
    )
    @pytest.mark.parametrize(
        "orient,expected",
        [
            (
                "split",
                """{
    "columns":[
        "a",
        "b"
    ],
    "index":[
        0,
        1
    ],
    "data":[
        [
            "foo",
            "bar"
        ],
        [
            "baz",
            "qux"
        ]
    ]
}""",
            ),
            (
                "records",
                """[
    {
        "a":"foo",
        "b":"bar"
    },
    {
        "a":"baz",
        "b":"qux"
    }
]""",
            ),
            (
                "index",
                """{
    "0":{
        "a":"foo",
        "b":"bar"
    },
    "1":{
        "a":"baz",
        "b":"qux"
    }
}""",
            ),
            (
                "columns",
                """{
    "a":{
        "0":"foo",
        "1":"baz"
    },
    "b":{
        "0":"bar",
        "1":"qux"
    }
}""",
            ),
            (
                "values",
                """[
    [
        "foo",
        "bar"
    ],
    [
        "baz",
        "qux"
    ]
]""",
            ),
            (
                "table",
                """{
    "schema":{
        "fields":[
            {
                "name":"index",
                "type":"integer"
            },
            {
                "name":"a",
                "type":"string"
            },
            {
                "name":"b",
                "type":"string"
            }
        ],
        "primaryKey":[
            "index"
        ],
        "pandas_version":"1.4.0"
    },
    "data":[
        {
            "index":0,
            "a":"foo",
            "b":"bar"
        },
        {
            "index":1,
            "a":"baz",
            "b":"qux"
        }
    ]
}""",
            ),
        ],
    )
    def test_json_indent_all_orients(self, orient, expected):
        # GH 12004
        df = pd.DataFrame([["foo", "bar"], ["baz", "qux"]], columns=["a", "b"])
        result = df.to_json(orient=orient, indent=4)
        assert result == expected

    def test_json_negative_indent_raises(self):
        with pytest.raises(ValueError, match="must be a nonnegative integer"):
            pd.DataFrame().to_json(indent=-1)

    def test_emca_262_nan_inf_support(self):
        # GH 12213
        data = StringIO(
            '["a", NaN, "NaN", Infinity, "Infinity", -Infinity, "-Infinity"]'
        )
        result = pd.read_json(data)
        expected = pd.DataFrame(
            ["a", None, "NaN", np.inf, "Infinity", -np.inf, "-Infinity"]
        )
        tm.assert_frame_equal(result, expected)

    def test_frame_int_overflow(self):
        # GH 30320
        encoded_json = json.dumps([{"col": "31900441201190696999"}, {"col": "Text"}])
        expected = pd.DataFrame({"col": ["31900441201190696999", "Text"]})
        result = pd.read_json(StringIO(encoded_json))
        tm.assert_frame_equal(result, expected)

    def test_json_multiindex(self):
        dataframe = pd.DataFrame({"x": [1, 2, 3], "y": ["a", "b", "c"]})
        expected = (
            '{"(0, \'x\')":1,"(0, \'y\')":"a","(1, \'x\')":2,'
            '"(1, \'y\')":"b","(2, \'x\')":3,"(2, \'y\')":"c"}'
        )
        series = dataframe.stack()
        result = series.to_json(orient="index")
        assert result == expected

    @pytest.mark.single_cpu
    @pytest.mark.network
    def test_to_s3(self, s3_bucket_public, s3so):
        # GH 28375
        mock_bucket_name = s3_bucket_public.name
        target_file = f"{uuid.uuid4()}.json"
        df = pd.DataFrame({"x": [1, 2, 3], "y": [2, 4, 6]})
        uri = f"s3://{mock_bucket_name}/{target_file}"
        df.to_json(uri, storage_options=s3so)
        result = pd.read_json(uri, storage_options=s3so)
        tm.assert_frame_equal(result, df)

    def test_json_pandas_nulls(self, nulls_fixture):
        # GH 31615
        expected_warning = None
        msg = "The default formatting of datetime/timedelta values will change"
        if nulls_fixture is pd.NaT:
            expected_warning = Pandas4Warning

        with tm.assert_produces_warning(expected_warning, match=msg):
            result = pd.DataFrame([[nulls_fixture]]).to_json()
        assert result == '{"0":{"0":null}}'

    def test_readjson_bool_series(self):
        # GH31464
        result = pd.read_json(StringIO("[true, true, false]"), typ="series")
        expected = pd.Series([True, True, False])
        tm.assert_series_equal(result, expected)

    def test_to_json_multiindex_escape(self):
        # GH 15273
        df = pd.DataFrame(
            True,
            index=pd.date_range("2017-01-20", "2017-01-23"),
            columns=["foo", "bar"],
        ).stack()
        result = df.to_json()
        expected = (
            "{\"(Timestamp('2017-01-20 00:00:00'), 'foo')\":true,"
            "\"(Timestamp('2017-01-20 00:00:00'), 'bar')\":true,"
            "\"(Timestamp('2017-01-21 00:00:00'), 'foo')\":true,"
            "\"(Timestamp('2017-01-21 00:00:00'), 'bar')\":true,"
            "\"(Timestamp('2017-01-22 00:00:00'), 'foo')\":true,"
            "\"(Timestamp('2017-01-22 00:00:00'), 'bar')\":true,"
            "\"(Timestamp('2017-01-23 00:00:00'), 'foo')\":true,"
            "\"(Timestamp('2017-01-23 00:00:00'), 'bar')\":true}"
        )
        assert result == expected

    def test_to_json_series_of_objects(self):
        class _TestObject:
            def __init__(self, a, b, _c, d) -> None:
                self.a = a
                self.b = b
                self._c = _c
                self.d = d

            def e(self):
                return 5

        # JSON keys should be all non-callable non-underscore attributes, see GH-42768
        series = pd.Series([_TestObject(a=1, b=2, _c=3, d=4)])
        assert json.loads(series.to_json()) == {"0": {"a": 1, "b": 2, "d": 4}}

    @pytest.mark.parametrize(
        "data,expected",
        [
            (
                pd.Series({0: -6 + 8j, 1: 0 + 1j, 2: 9 - 5j}),
                '{"0":{"imag":8.0,"real":-6.0},'
                '"1":{"imag":1.0,"real":0.0},'
                '"2":{"imag":-5.0,"real":9.0}}',
            ),
            (
                pd.Series({0: -9.39 + 0.66j, 1: 3.95 + 9.32j, 2: 4.03 - 0.17j}),
                '{"0":{"imag":0.66,"real":-9.39},'
                '"1":{"imag":9.32,"real":3.95},'
                '"2":{"imag":-0.17,"real":4.03}}',
            ),
            (
                pd.DataFrame([[-2 + 3j, -1 - 0j], [4 - 3j, -0 - 10j]]),
                '{"0":{"0":{"imag":3.0,"real":-2.0},'
                '"1":{"imag":-3.0,"real":4.0}},'
                '"1":{"0":{"imag":0.0,"real":-1.0},'
                '"1":{"imag":-10.0,"real":0.0}}}',
            ),
            (
                pd.DataFrame(
                    [[-0.28 + 0.34j, -1.08 - 0.39j], [0.41 - 0.34j, -0.78 - 1.35j]]
                ),
                '{"0":{"0":{"imag":0.34,"real":-0.28},'
                '"1":{"imag":-0.34,"real":0.41}},'
                '"1":{"0":{"imag":-0.39,"real":-1.08},'
                '"1":{"imag":-1.35,"real":-0.78}}}',
            ),
        ],
    )
    def test_complex_data_tojson(self, data, expected):
        # GH41174
        result = data.to_json()
        assert result == expected

    def test_json_uint64(self):
        # GH21073
        expected = (
            '{"columns":["col1"],"index":[0,1],'
            '"data":[[13342205958987758245],[12388075603347835679]]}'
        )
        df = pd.DataFrame(data={"col1": [13342205958987758245, 12388075603347835679]})
        result = df.to_json(orient="split")
        assert result == expected

    def test_read_json_dtype_backend(
        self, string_storage, dtype_backend, orient, using_infer_string
    ):
        # GH#50750
        df = pd.DataFrame(
            {
                "a": pd.Series([1, pd.NA, 3], dtype="Int64"),
                "b": pd.Series([1, 2, 3], dtype="Int64"),
                "c": pd.Series([1.5, pd.NA, 2.5], dtype="Float64"),
                "d": pd.Series([1.5, 2.0, 2.5], dtype="Float64"),
                "e": [True, False, None],
                "f": [True, False, True],
                "g": ["a", "b", "c"],
                "h": ["a", "b", None],
            }
        )

        out = df.to_json(orient=orient)
        with pd.option_context("mode.string_storage", string_storage):
            result = pd.read_json(
                StringIO(out), dtype_backend=dtype_backend, orient=orient
            )

        if dtype_backend == "pyarrow":
            pa = pytest.importorskip("pyarrow")
            string_dtype = pd.ArrowDtype(pa.string())
        else:
            string_dtype = pd.StringDtype(string_storage)

        expected = pd.DataFrame(
            {
                "a": pd.Series([1, pd.NA, 3], dtype="Int64"),
                "b": pd.Series([1, 2, 3], dtype="Int64"),
                "c": pd.Series([1.5, pd.NA, 2.5], dtype="Float64"),
                "d": pd.Series([1.5, 2.0, 2.5], dtype="Float64"),
                "e": pd.Series([True, False, pd.NA], dtype="boolean"),
                "f": pd.Series([True, False, True], dtype="boolean"),
                "g": pd.Series(["a", "b", "c"], dtype=string_dtype),
                "h": pd.Series(["a", "b", None], dtype=string_dtype),
            }
        )

        if dtype_backend == "pyarrow":
            pa = pytest.importorskip("pyarrow")
            from pandas.arrays import ArrowExtensionArray

            expected = pd.DataFrame(
                {
                    col: ArrowExtensionArray(pa.array(expected[col], from_pandas=True))
                    for col in expected.columns
                }
            )

        if orient == "values":
            expected.columns = list(range(8))

        # the storage of the str columns' Index is also affected by the
        # string_storage setting -> ignore that for checking the result
        tm.assert_frame_equal(result, expected, check_column_type=False)

    def test_read_json_dtype_false_float_backend(self, dtype_backend, orient):
        # GH#58866
        df = pd.DataFrame({"integer": [1, 2], "floating": [1.0, 2.0]})
        result = pd.read_json(
            StringIO(df.to_json(orient=orient)),
            orient=orient,
            dtype=False,
            dtype_backend=dtype_backend,
        )
        int_dtype, float_dtype = (
            ("int64[pyarrow]", "double[pyarrow]")
            if dtype_backend == "pyarrow"
            else ("Int64", "Float64")
        )
        expected = df.astype({"integer": int_dtype, "floating": float_dtype})
        if orient == "values":
            expected.columns = range(2)
        tm.assert_frame_equal(result, expected)

    def test_read_json_dtype_false_float_backend_lines(self, dtype_backend):
        # GH#58866
        data = '{"a": 1.0}\n{"a": 2.0}\n'
        result = pd.read_json(
            StringIO(data),
            lines=True,
            dtype=False,
            dtype_backend=dtype_backend,
        )
        dtype = "double[pyarrow]" if dtype_backend == "pyarrow" else "Float64"
        expected = pd.DataFrame({"a": pd.Series([1.0, 2.0], dtype=dtype)})
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("value", [2**30, 2**53])
    def test_read_json_dtype_false_float_backend_nullable_int(
        self, dtype_backend, orient, value
    ):
        # GH#58866: an integer column promoted to float by missing values
        # must retain the existing nullable-integer inference.
        df = pd.DataFrame(
            {
                "integer": pd.Series([value, 1, None], dtype="Int64"),
                "floating": [1.0, 2.0, 3.0],
            }
        )
        result = pd.read_json(
            StringIO(df.to_json(orient=orient)),
            orient=orient,
            dtype=False,
            dtype_backend=dtype_backend,
        )
        int_dtype, float_dtype = (
            ("int64[pyarrow]", "double[pyarrow]")
            if dtype_backend == "pyarrow"
            else ("Int64", "Float64")
        )
        # convert_dtypes only converts floats to integers when they fit int.
        fits_int = value <= np.iinfo(int).max
        expected = df.astype(
            {"integer": int_dtype if fits_int else float_dtype, "floating": float_dtype}
        )
        if orient == "values":
            expected.columns = range(2)
        tm.assert_frame_equal(result, expected)
        if fits_int:
            assert result.iloc[:, 0].sum() == value + 1

    @pytest.mark.parametrize("value", [2**30, 2**53])
    def test_read_json_dtype_false_float_backend_nullable_int_series(
        self, dtype_backend, value
    ):
        # GH#58866
        result = pd.read_json(
            StringIO(f"[{value},1,null]"),
            typ="series",
            dtype=False,
            dtype_backend=dtype_backend,
        )
        int_dtype, float_dtype = (
            ("int64[pyarrow]", "double[pyarrow]")
            if dtype_backend == "pyarrow"
            else ("Int64", "Float64")
        )
        fits_int = value <= np.iinfo(int).max
        expected = pd.Series(
            [value, 1, None], dtype=int_dtype if fits_int else float_dtype
        )
        tm.assert_series_equal(result, expected)
        if fits_int:
            assert result.sum() == value + 1

    @pytest.mark.parametrize("large_int", [2**53 + 1, -(2**53 + 1)])
    @pytest.mark.parametrize("first_value", ["1", "1.0"])
    @pytest.mark.parametrize("read_method", ["read", "concat"])
    def test_read_json_dtype_false_float_backend_large_int(
        self, dtype_backend, large_int, first_value, read_method
    ):
        # GH#58866: a later integer-valued chunk must not lose precision
        data = (
            f'{{"a": {first_value}, "b": 1.0}}\n'
            '{"a": null, "b": 2.0}\n'
            f'{{"a": {large_int}, "b": 3.0}}\n'
        )
        with pd.read_json(
            StringIO(data),
            lines=True,
            chunksize=2,
            dtype=False,
            dtype_backend=dtype_backend,
        ) as reader:
            result = reader.read() if read_method == "read" else pd.concat(reader)
        int_dtype = "int64[pyarrow]" if dtype_backend == "pyarrow" else "Int64"
        expected = pd.DataFrame(
            {
                "a": pd.Series([1, None, large_int], dtype=int_dtype),
                "b": pd.Series([1, 2, 3], dtype=int_dtype),
            }
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("chunksize", [None, 1])
    def test_read_json_dtype_false_float_backend_duplicate_labels(
        self, dtype_backend, chunksize
    ):
        # GH#58866: axis conversion may create duplicate column labels.
        result = pd.read_json(
            StringIO('{"1":1.5,"01":2.5}\n{"1":3.5,"01":4.5}\n'),
            lines=True,
            chunksize=chunksize,
            dtype=False,
            dtype_backend=dtype_backend,
        )
        if chunksize is not None:
            with result as reader:
                result = reader.read()
        dtype = "double[pyarrow]" if dtype_backend == "pyarrow" else "Float64"
        expected = pd.DataFrame([[1.5, 2.5], [3.5, 4.5]], columns=[1, 1], dtype=dtype)
        tm.assert_frame_equal(result, expected)

    def test_read_json_dtype_false_float_backend_large_int_series(self, dtype_backend):
        # GH#58866
        with pd.read_json(
            StringIO("1.0\nnull\n9007199254740993\n"),
            lines=True,
            chunksize=2,
            typ="series",
            dtype=False,
            dtype_backend=dtype_backend,
        ) as reader:
            result = reader.read()
        dtype = "int64[pyarrow]" if dtype_backend == "pyarrow" else "Int64"
        expected = pd.Series([1, None, 9007199254740993], dtype=dtype)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("orient", ["split", "records", "index"])
    def test_read_json_dtype_false_float_backend_series(self, dtype_backend, orient):
        # GH#58866
        ser = pd.Series([1.0, 2.0])
        result = pd.read_json(
            StringIO(ser.to_json(orient=orient)),
            typ="series",
            orient=orient,
            dtype=False,
            dtype_backend=dtype_backend,
        )
        dtype = "double[pyarrow]" if dtype_backend == "pyarrow" else "Float64"
        tm.assert_series_equal(result, ser.astype(dtype))

    @td.skip_if_no("pyarrow")
    def test_read_json_pyarrow_with_dtype(self):
        dtype = {"a": "int32[pyarrow]", "b": "int64[pyarrow]"}
        json = b'{"a": 1, "b": 2}\n'

        df = pd.read_json(
            BytesIO(json),
            dtype=dtype,
            lines=True,
            engine="pyarrow",
            dtype_backend="pyarrow",
        )

        result = df.dtypes
        expected = pd.Series(
            data=[
                pd.ArrowDtype.construct_from_string("int32[pyarrow]"),
                pd.ArrowDtype.construct_from_string("int64[pyarrow]"),
            ],
            index=["a", "b"],
        )
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("orient", ["split", "records", "index"])
    def test_read_json_nullable_series(self, string_storage, dtype_backend, orient):
        # GH#50750
        pa = pytest.importorskip("pyarrow")
        ser = pd.Series([1, pd.NA, 3], dtype="Int64")

        out = ser.to_json(orient=orient)
        with pd.option_context("mode.string_storage", string_storage):
            result = pd.read_json(
                StringIO(out), dtype_backend=dtype_backend, orient=orient, typ="series"
            )

        expected = pd.Series([1, pd.NA, 3], dtype="Int64")

        if dtype_backend == "pyarrow":
            from pandas.arrays import ArrowExtensionArray

            expected = pd.Series(
                ArrowExtensionArray(pa.array(expected, from_pandas=True))
            )

        tm.assert_series_equal(result, expected)

    def test_invalid_dtype_backend(self):
        msg = (
            "dtype_backend numpy is invalid, only 'numpy_nullable' and "
            "'pyarrow' are allowed."
        )
        with pytest.raises(ValueError, match=msg):
            pd.read_json("test", dtype_backend="numpy")


@pytest.mark.parametrize(
    "typ, engine", [("frame", "ujson"), ("series", "ujson"), ("frame", "pyarrow")]
)
def test_read_json_invalid_orient(typ, engine):
    # GH 72530
    msg = (
        "orient must be one of (None, 'split', 'records', 'index', 'columns', "
        "'values', 'table'), got 'indx'"
    )
    with pytest.raises(ValueError, match=re.escape(msg)):
        pd.read_json(
            BytesIO(b'{"row": {"col": 1}}'),
            orient="indx",
            typ=typ,
            engine=engine,
            lines=engine == "pyarrow",
        )


def test_invalid_engine():
    # GH 48893
    ser = pd.Series(range(1))
    out = ser.to_json()
    with pytest.raises(ValueError, match="The engine type foo"):
        pd.read_json(out, engine="foo")


def test_pyarrow_engine_lines_false():
    # GH 48893
    ser = pd.Series(range(1))
    out = ser.to_json()
    with pytest.raises(ValueError, match="currently pyarrow engine only supports"):
        pd.read_json(out, engine="pyarrow", lines=False)


def test_json_roundtrip_string_inference(orient):
    df = pd.DataFrame(
        [["a", "b"], ["c", "d"]], index=["row 1", "row 2"], columns=["col 1", "col 2"]
    )
    expected = df.copy()
    out = df.to_json()
    result = pd.read_json(StringIO(out))
    tm.assert_frame_equal(result, expected)


@td.skip_if_no("pyarrow")
def test_to_json_ea_null():
    # GH#57224
    df = pd.DataFrame(
        {
            "a": pd.Series([1, pd.NA], dtype="int64[pyarrow]"),
            "b": pd.Series([2, pd.NA], dtype="Int64"),
        }
    )
    result = df.to_json(orient="records", lines=True)
    expected = """{"a":1,"b":2}
{"a":null,"b":null}
"""
    assert result == expected


def test_read_json_lines_rangeindex():
    # GH 57429
    data = """
{"a": 1, "b": 2}
{"a": 3, "b": 4}
"""
    result = pd.read_json(StringIO(data), lines=True).index
    expected = pd.RangeIndex(2)
    tm.assert_index_equal(result, expected, exact=True)


def test_large_number():
    # GH#20608
    depr_msg = "The 'convert_dates' keyword in read_json is deprecated"
    with tm.assert_produces_warning(Pandas4Warning, match=depr_msg):
        result = pd.read_json(
            StringIO('["9999999999999999"]'),
            orient="values",
            typ="series",
            convert_dates=False,
        )
    expected = pd.Series([9999999999999999])
    tm.assert_series_equal(result, expected)


def test_large_number_string_column():
    # GH#44684 inferring a string column of big ints must not lose precision
    # by routing through float64
    data = (
        '[{"NO": "202101010000000003", "NAME": "A"}, '
        '{"NO": "202101010000000013", "NAME": "B"}, '
        '{"NO": "202101010000000023", "NAME": "C"}]'
    )
    result = pd.read_json(StringIO(data))
    expected = pd.DataFrame(
        {
            "NO": [202101010000000003, 202101010000000013, 202101010000000023],
            "NAME": ["A", "B", "C"],
        }
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("scalar_type", [np.uint64, np.ulonglong])
@pytest.mark.parametrize("value", [2**63, 2**64 - 1])
def test_to_json_object_dtype_unsigned_scalar(scalar_type, value):
    # GH#66142 unsigned numpy scalars above int64 max wrapped to negative
    obj = scalar_type(value)
    assert pd.Series([obj], dtype=object).to_json() == f'{{"0":{value}}}'
    assert (
        pd.DataFrame({"a": [obj]}, dtype=object).to_json() == f'{{"a":{{"0":{value}}}}}'
    )


def test_to_json_unsupported_object_gh36211():
    # GH#36211
    df = pd.DataFrame({"a": [Path("m1")]})
    msg = "Unable to serialize object to JSON: encountered an unsupported object type"
    with pytest.raises(ValueError, match=msg):
        df.to_json()


class _RaisingTZ(datetime.tzinfo):
    def utcoffset(self, dt):
        raise RuntimeError("boom")


class _DatetimeSubclass(datetime.datetime):
    pass


@pytest.mark.parametrize("dt_cls", [datetime.datetime, _DatetimeSubclass])
@pytest.mark.parametrize(
    "box",
    [
        lambda val: pd.Series([{"a": val}], dtype=object),
        lambda val: pd.DataFrame({"a": pd.Series([val], dtype=object)}),
        lambda val: pd.Series([1], index=pd.Index([val], dtype=object)),
        lambda val: pd.DataFrame([[1]], columns=pd.Index([val], dtype=object)),
    ],
)
def test_to_json_iso_utcoffset_raises(dt_cls, box):
    # GH#69461 an error raised by utcoffset should propagate
    obj = box(dt_cls(2020, 1, 1, tzinfo=_RaisingTZ()))
    with pytest.raises(RuntimeError, match="boom"):
        obj.to_json(date_format="iso")


class _RaisingArray:
    ndim = 1

    def __array__(self, dtype=None, copy=None):
        raise RuntimeError("boom")


def _raise_boom(self):
    raise RuntimeError("boom")


@pytest.mark.parametrize("orient", ["split", "records", "index", "columns", "values"])
@pytest.mark.parametrize("values_for_json", [_raise_boom, lambda self: _RaisingArray()])
def test_to_json_column_values_raise(monkeypatch, orient, values_for_json):
    # GH#49756 an error while collecting the column arrays segfaulted
    df = pd.DataFrame({"a": [1, 2], "b": pd.array([1, 2], dtype="Int64"), "c": [3, 4]})
    monkeypatch.setattr(pd.arrays.IntegerArray, "_values_for_json", values_for_json)
    with pytest.raises(RuntimeError, match="boom"):
        df.to_json(orient=orient)


@pytest.mark.parametrize("attr", ["year", "hour"])
def test_to_json_datetime_subclass_non_int_field(attr):
    # GH#49756 a non-integer field was silently written as -1
    cls = type("BadField", (datetime.datetime,), {attr: property(lambda self: "x")})
    ser = pd.Series([cls(2020, 1, 1)], dtype=object)
    msg = "'str' object cannot be interpreted as an integer"
    with pytest.raises(TypeError, match=msg):
        ser.to_json(date_format="iso")


@pytest.mark.parametrize("other", ['"notadate"', "true"])
def test_read_json_quarterly_string_discarded_parse_no_warning(other):
    # GH#50907 _try_convert_to_date parses the column several ways and keeps at
    # most one result; an attempt the caller never receives must not warn. The
    # two values reach the string and the object branch respectively, and which
    # one a str hits depends on the future.infer_string setting.
    with tm.assert_produces_warning(None):
        result = pd.read_json(StringIO(f'{{"date":{{"0":"2014Q2","1":{other}}}}}'))
    assert result["date"].dtype.kind != "M"


def test_read_json_quarterly_string_out_of_ns_bounds_warns():
    # GH#50907 the as_unit("ns") bounds check fails for every unit, but the
    # to_datetime result is still what the caller gets, so it must warn
    with tm.assert_produces_warning(
        Pandas4Warning, match="quarterly string is deprecated"
    ) as record:
        result = pd.read_json(StringIO('{"date":{"0":"9999Q4","1":1}}'))
    assert len(record) == 1
    assert result["date"][0] == pd.Timestamp("9999-10-01")


def test_read_json_quarterly_string_kept_parse_warns_once():
    # GH#50907
    with tm.assert_produces_warning(
        Pandas4Warning, match="quarterly string is deprecated"
    ) as record:
        result = pd.read_json(StringIO('{"date":{"0":"2014Q2","1":"2014Q3"}}'))
    assert len(record) == 1
    assert result["date"].dtype.kind == "M"
    assert result["date"][0] == pd.Timestamp("2014-04-01")


@pytest.mark.parametrize(
    "labels",
    [
        ["Jan", "Feb", "Mar"],
        ["March", "April"],
        ["1st", "2nd", "3rd"],
        ["T1", "T2", "T3"],
    ],
)
def test_read_json_non_date_strings_kept_as_str(labels):
    # GH#63473 dateutil fills the fields missing from these strings from
    #  datetime(1, 1, 1); such a parse must not be accepted for the
    #  speculative date conversion of an axis or of a date-like column name
    df = pd.DataFrame({"sales": range(len(labels))}, index=labels)
    result = pd.read_json(StringIO(df.to_json()))
    tm.assert_index_equal(result.index, pd.Index(labels))

    df = pd.DataFrame({"date": labels})
    result = pd.read_json(StringIO(df.to_json()))
    tm.assert_frame_equal(result, df)


@pytest.mark.parametrize("other", [1, 5, 1500000000])
def test_read_json_mixed_non_date_string_and_int_kept(other):
    # GH#63473 a mixed string/int column is object dtype in both string modes,
    #  so it reaches the numeric branch's out-of-nanosecond-bounds fallback;
    #  that fallback must reject the default-filled parse too
    result = pd.read_json(StringIO(f'{{"date":{{"0":"Jan","1":{other}}}}}'))
    expected = pd.DataFrame({"date": ["Jan", other]}, dtype=object)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "dates",
    [
        ["1500-01-01", "2500-01-01"],
        # year-1 dates the default-filled gate would otherwise swallow; the
        #  strict ISO8601 parse proves they came from the strings themselves
        ["0001-01-01", "0001-06-05"],
        ["0001-01-01", "2020-01-01"],
    ],
)
def test_read_json_out_of_ns_bounds_date_strings_converted(dates):
    # GH#63473 rejecting the year-1 parses above must not also reject genuine
    #  dates outside the nanosecond bounds
    df = pd.DataFrame({"date": dates})
    result = pd.read_json(StringIO(df.to_json()))
    expected = pd.DataFrame({"date": np.array(dates, dtype="M8[us]")})
    tm.assert_frame_equal(result, expected)


@pytest.mark.filterwarnings(
    "ignore:The 'future.infer_string' option:pandas.errors.Pandas4Warning"
)
@pytest.mark.parametrize("infer_string", [True, False])
def test_read_json_mixed_format_date_strings(infer_string):
    # GH#63472 object-dtype strings must take the string branch, not the
    #  'unit' path of to_datetime, which no longer parses mixed formats
    dates = ["2025-01-01T00:00:00.000000", "2025-01-01T01:00:00"]
    with pd.option_context("future.infer_string", infer_string):
        result = pd.read_json(StringIO(pd.DataFrame({"date": dates}).to_json()))
        expected = pd.DataFrame({"date": pd.to_datetime(dates, format="ISO8601")})
    tm.assert_frame_equal(result, expected)


def test_read_json_container_key_raises():
    msg = "Key name of object must be 'string' when decoding 'object'"
    with pytest.raises(ValueError, match=re.escape(msg)):
        pd.read_json(StringIO('{["k"]:"' + "A" * 100 + '"}'))
