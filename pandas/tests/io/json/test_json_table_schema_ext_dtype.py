"""Tests for ExtensionDtype Table Schema integration."""

from collections import OrderedDict
import datetime as dt
import decimal
from io import StringIO
import json

import pytest

import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays.integer import Int64Dtype
from pandas.core.arrays.string_ import StringDtype
from pandas.core.series import Series
from pandas.tests.extension.date import (
    DateArray,
    DateDtype,
)
from pandas.tests.extension.decimal.array import (
    DecimalArray,
    DecimalDtype,
)

from pandas.io.json._table_schema import (
    as_json_table_type,
    build_table_schema,
)


class TestBuildSchema:
    def test_build_table_schema(self):
        df = pd.DataFrame(
            {
                "A": DateArray([dt.date(2021, 10, 10)]),
                "B": DecimalArray([decimal.Decimal(10)]),
                "C": pd.array(["pandas"], dtype="string"),
                "D": pd.array([10], dtype="Int64"),
            }
        )
        result = build_table_schema(df, version=False)
        expected = {
            "fields": [
                {"name": "index", "type": "integer"},
                {"name": "A", "type": "any", "extDtype": "DateDtype"},
                {"name": "B", "type": "number", "extDtype": "decimal"},
                {"name": "C", "type": "string", "extDtype": "string"},
                {"name": "D", "type": "integer", "extDtype": "Int64"},
            ],
            "primaryKey": ["index"],
        }
        assert result == expected
        result = build_table_schema(df)
        assert "pandas_version" in result


class TestTableSchemaType:
    @pytest.mark.parametrize("box", [lambda x: x, Series])
    def test_as_json_table_type_ext_date_array_dtype(self, box):
        date_data = box(DateArray([dt.date(2021, 10, 10)]))
        assert as_json_table_type(date_data.dtype) == "any"

    def test_as_json_table_type_ext_date_dtype(self):
        assert as_json_table_type(DateDtype()) == "any"

    @pytest.mark.parametrize("box", [lambda x: x, Series])
    def test_as_json_table_type_ext_decimal_array_dtype(self, box):
        decimal_data = box(DecimalArray([decimal.Decimal(10)]))
        assert as_json_table_type(decimal_data.dtype) == "number"

    def test_as_json_table_type_ext_decimal_dtype(self):
        assert as_json_table_type(DecimalDtype()) == "number"

    @pytest.mark.parametrize("box", [lambda x: x, Series])
    def test_as_json_table_type_ext_string_array_dtype(self, box):
        string_data = box(pd.array(["pandas"], dtype="string"))
        assert as_json_table_type(string_data.dtype) == "string"

    def test_as_json_table_type_ext_string_dtype(self):
        assert as_json_table_type(StringDtype()) == "string"

    @pytest.mark.parametrize("box", [lambda x: x, Series])
    def test_as_json_table_type_ext_integer_array_dtype(self, box):
        integer_data = box(pd.array([10], dtype="Int64"))
        assert as_json_table_type(integer_data.dtype) == "integer"

    def test_as_json_table_type_ext_integer_dtype(self):
        assert as_json_table_type(Int64Dtype()) == "integer"


class TestTableOrient:
    @pytest.fixture
    def da(self):
        """Fixture for creating a DateArray."""
        return DateArray([dt.date(2021, 10, 10)])

    @pytest.fixture
    def dc(self):
        """Fixture for creating a DecimalArray."""
        return DecimalArray([decimal.Decimal(10)])

    @pytest.fixture
    def sa(self):
        """Fixture for creating a StringDtype array."""
        return pd.array(["pandas"], dtype="string")

    @pytest.fixture
    def ia(self):
        """Fixture for creating an Int64Dtype array."""
        return pd.array([10], dtype="Int64")

    def test_build_date_series(self, da):
        s = Series(da, name="a")
        s.index.name = "id"
        result = s.to_json(orient="table", date_format="iso")
        result = json.loads(result, object_pairs_hook=OrderedDict)

        assert "pandas_version" in result["schema"]
        result["schema"].pop("pandas_version")

        fields = [
            {"name": "id", "type": "integer"},
            {"name": "a", "type": "any", "extDtype": "DateDtype"},
        ]

        schema = {"fields": fields, "primaryKey": ["id"]}

        expected = OrderedDict(
            [
                ("schema", schema),
                ("data", [OrderedDict([("id", 0), ("a", "2021-10-10T00:00:00.000")])]),
            ]
        )

        assert result == expected

    def test_build_decimal_series(self, dc):
        s = Series(dc, name="a")
        s.index.name = "id"
        result = s.to_json(orient="table", date_format="iso")
        result = json.loads(result, object_pairs_hook=OrderedDict)

        assert "pandas_version" in result["schema"]
        result["schema"].pop("pandas_version")

        fields = [
            {"name": "id", "type": "integer"},
            {"name": "a", "type": "number", "extDtype": "decimal"},
        ]

        schema = {"fields": fields, "primaryKey": ["id"]}

        expected = OrderedDict(
            [
                ("schema", schema),
                ("data", [OrderedDict([("id", 0), ("a", "10")])]),
            ]
        )

        assert result == expected

    def test_build_string_series(self, sa):
        s = Series(sa, name="a")
        s.index.name = "id"
        result = s.to_json(orient="table", date_format="iso")
        result = json.loads(result, object_pairs_hook=OrderedDict)

        assert "pandas_version" in result["schema"]
        result["schema"].pop("pandas_version")

        fields = [
            {"name": "id", "type": "integer"},
            {"name": "a", "type": "string", "extDtype": "string"},
        ]

        schema = {"fields": fields, "primaryKey": ["id"]}

        expected = OrderedDict(
            [
                ("schema", schema),
                ("data", [OrderedDict([("id", 0), ("a", "pandas")])]),
            ]
        )

        assert result == expected

    def test_build_int64_series(self, ia):
        s = Series(ia, name="a")
        s.index.name = "id"
        result = s.to_json(orient="table", date_format="iso")
        result = json.loads(result, object_pairs_hook=OrderedDict)

        assert "pandas_version" in result["schema"]
        result["schema"].pop("pandas_version")

        fields = [
            {"name": "id", "type": "integer"},
            {"name": "a", "type": "integer", "extDtype": "Int64"},
        ]

        schema = {"fields": fields, "primaryKey": ["id"]}

        expected = OrderedDict(
            [
                ("schema", schema),
                ("data", [OrderedDict([("id", 0), ("a", 10)])]),
            ]
        )

        assert result == expected

    def test_to_json(self, da, dc, sa, ia):
        df = pd.DataFrame(
            {
                "A": da,
                "B": dc,
                "C": sa,
                "D": ia,
            }
        )
        df.index.name = "idx"
        result = df.to_json(orient="table", date_format="iso")
        result = json.loads(result, object_pairs_hook=OrderedDict)

        assert "pandas_version" in result["schema"]
        result["schema"].pop("pandas_version")

        fields = [
            OrderedDict({"name": "idx", "type": "integer"}),
            OrderedDict({"name": "A", "type": "any", "extDtype": "DateDtype"}),
            OrderedDict({"name": "B", "type": "number", "extDtype": "decimal"}),
            OrderedDict({"name": "C", "type": "string", "extDtype": "string"}),
            OrderedDict({"name": "D", "type": "integer", "extDtype": "Int64"}),
        ]

        schema = OrderedDict({"fields": fields, "primaryKey": ["idx"]})
        data = [
            OrderedDict(
                [
                    ("idx", 0),
                    ("A", "2021-10-10T00:00:00.000"),
                    ("B", "10"),
                    ("C", "pandas"),
                    ("D", 10),
                ]
            )
        ]
        expected = OrderedDict([("schema", schema), ("data", data)])

        assert result == expected

    def test_json_ext_dtype_reading_roundtrip(self):
        # GH#40255
        df = pd.DataFrame(
            {
                "a": Series([2, pd.NA], dtype="Int64"),
                "b": Series([1.5, pd.NA], dtype="Float64"),
                "c": Series([True, pd.NA], dtype="boolean"),
            },
            index=pd.Index([1, pd.NA], dtype="Int64"),
        )
        expected = df.copy()
        data_json = df.to_json(orient="table", indent=4)
        result = pd.read_json(StringIO(data_json), orient="table")
        tm.assert_frame_equal(result, expected)

    def test_json_ext_dtype_reading(self):
        # GH#40255
        data_json = """{
            "schema":{
                "fields":[
                    {
                        "name":"a",
                        "type":"integer",
                        "extDtype":"Int64"
                    }
                ],
            },
            "data":[
                {
                    "a":2
                },
                {
                    "a":null
                }
            ]
        }"""
        result = pd.read_json(StringIO(data_json), orient="table")
        expected = pd.DataFrame({"a": Series([2, pd.NA], dtype="Int64")})
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "dtype, values",
        [
            ("Int64", [2**53 + 1, None, 2**63 - 1]),
            ("UInt64", [2**63 + 1, None, 2**64 - 1]),
            pytest.param(
                "int64[pyarrow]",
                [2**53 + 1, None, 2**63 - 1],
                marks=td.skip_if_no("pyarrow"),
            ),
            pytest.param(
                "uint64[pyarrow]",
                [2**63 + 1, None, 2**64 - 1],
                marks=td.skip_if_no("pyarrow"),
            ),
        ],
    )
    def test_json_ext_dtype_large_integers_roundtrip(self, dtype, values):
        df = pd.DataFrame({"id": Series(values, dtype=object).astype(dtype)})
        data_json = df.to_json(orient="table")
        result = pd.read_json(StringIO(data_json), orient="table")
        tm.assert_frame_equal(result, df)

    def test_json_ext_dtype_large_integers_positional_and_missing_key(self):
        schema = {"fields": [{"name": "id", "type": "integer", "extDtype": "Int64"}]}
        expected = pd.DataFrame(
            {"id": Series([2**53 + 1, pd.NA, 2**53 + 3], dtype="Int64")}
        )

        positional = {"schema": schema, "data": [[2**53 + 1], [None], [2**53 + 3]]}
        result = pd.read_json(StringIO(json.dumps(positional)), orient="table")
        tm.assert_frame_equal(result, expected)

        missing_key = {
            "schema": schema,
            "data": [{"id": 2**53 + 1}, {}, {"id": 2**53 + 3}],
        }
        result = pd.read_json(StringIO(json.dumps(missing_key)), orient="table")
        tm.assert_frame_equal(result, expected)

        scalar_1d = {"schema": schema, "data": [2**53 + 1, None, 2**53 + 3]}
        result = pd.read_json(StringIO(json.dumps(scalar_1d)), orient="table")
        tm.assert_frame_equal(result, expected)

    def test_json_sparse_int_ext_dtype_float_values(self):
        data_json = (
            '{"schema":{"fields":[{"name":"a","type":"integer",'
            '"extDtype":"Sparse[int64, 0]"}]},"data":[{"a":0.0},{"a":1.0}]}'
        )
        result = pd.read_json(StringIO(data_json), orient="table")
        expected = pd.DataFrame({"a": pd.arrays.SparseArray([0, 1], dtype="int64")})
        tm.assert_frame_equal(result, expected)
        assert result["a"].array.npoints == 1
