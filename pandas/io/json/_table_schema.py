"""
Table Schema builders

https://specs.frictionlessdata.io/table-schema/
"""

from __future__ import annotations

from datetime import timezone
from typing import (
    TYPE_CHECKING,
    Any,
    cast,
)
import warnings

import numpy as np

from pandas._config import option_context

from pandas._libs import lib
from pandas._libs._ujson import ujson_loads
from pandas._libs.tslibs import timezones
from pandas.util._exceptions import find_stack_level

from pandas.core.dtypes.base import _registry as registry
from pandas.core.dtypes.common import (
    is_bool_dtype,
    is_complex_dtype,
    is_integer_dtype,
    is_numeric_dtype,
    is_string_dtype,
    pandas_dtype,
)
from pandas.core.dtypes.dtypes import (
    CategoricalDtype,
    DatetimeTZDtype,
    ExtensionDtype,
    PeriodDtype,
    SparseDtype,
)

from pandas import (
    DataFrame,
    Index,
)
import pandas.core.common as com

from pandas.tseries.frequencies import to_offset

if TYPE_CHECKING:
    from pandas._typing import (
        DtypeObj,
        JSONSerializable,
    )

    from pandas import Series
    from pandas.core.indexes.multi import MultiIndex


TABLE_SCHEMA_VERSION = "1.4.0"


def as_json_table_type(x: DtypeObj) -> str:
    """
    Convert a NumPy / pandas type to its corresponding json_table.

    Parameters
    ----------
    x : np.dtype or ExtensionDtype

    Returns
    -------
    str
        the Table Schema data types

    Notes
    -----
    This table shows the relationship between NumPy / pandas dtypes,
    and Table Schema dtypes.

    ==============  =================
    Pandas type     Table Schema type
    ==============  =================
    int64           integer
    float64         number
    complex128      object
    bool            boolean
    datetime64[ns]  datetime
    timedelta64[ns] duration
    object          str
    categorical     any
    =============== =================
    """
    if is_integer_dtype(x):
        return "integer"
    elif is_bool_dtype(x):
        return "boolean"
    elif is_complex_dtype(x):
        # written as {"imag": ..., "real": ...}, which is not a JSON number
        return "object"
    elif is_numeric_dtype(x):
        return "number"
    elif lib.is_np_dtype(x, "M") or isinstance(x, (DatetimeTZDtype, PeriodDtype)):
        return "datetime"
    elif lib.is_np_dtype(x, "m"):
        return "duration"
    elif is_string_dtype(x):
        return "string"
    else:
        return "any"


def set_default_names(data):
    """Sets index names to 'index' for regular, or 'level_x' for Multi"""
    if com.all_not_none(*data.index.names):
        nms = data.index.names
        if len(nms) == 1 and data.index.name == "index":
            warnings.warn(
                "Index name of 'index' is not round-trippable.",
                stacklevel=find_stack_level(),
            )
        elif len(nms) > 1 and any(
            isinstance(x, str) and x.startswith("level_") for x in nms
        ):
            warnings.warn(
                "Index names beginning with 'level_' are not round-trippable.",
                stacklevel=find_stack_level(),
            )
        return data

    data = data.copy(deep=False)
    if data.index.nlevels > 1:
        data.index.names = com.fill_missing_names(data.index.names)
    else:
        data.index.name = data.index.name or "index"
    return data


def convert_pandas_type_to_json_field(arr) -> dict[str, JSONSerializable]:
    dtype = arr.dtype
    name: JSONSerializable
    if arr.name is None:
        name = "values"
    else:
        name = arr.name
    field: dict[str, JSONSerializable] = {
        "name": name,
        "type": as_json_table_type(dtype),
    }

    if isinstance(dtype, CategoricalDtype):
        cats = dtype.categories
        ordered = dtype.ordered

        field["constraints"] = {"enum": list(cats)}
        field["ordered"] = ordered
    elif isinstance(dtype, PeriodDtype):
        field["freq"] = dtype.freq.freqstr
    elif isinstance(dtype, DatetimeTZDtype):
        if timezones.is_utc(dtype.tz):
            field["tz"] = "UTC"
        else:
            zone = timezones.get_timezone(dtype.tz)
            if isinstance(zone, str):
                field["tz"] = zone
            elif isinstance(zone, timezone):
                # fixed-offset stdlib timezone, e.g. timezone(timedelta(hours=1));
                # str gives a round-trippable "UTC+HH:MM" (GH#39537)
                field["tz"] = str(zone)
    elif isinstance(dtype, ExtensionDtype) or is_complex_dtype(dtype):
        field["extDtype"] = dtype.name
    return field


def convert_json_field_to_pandas_type(field) -> str | CategoricalDtype:
    """
    Converts a JSON field descriptor into its corresponding NumPy / pandas type

    Parameters
    ----------
    field
        A JSON field descriptor

    Returns
    -------
    dtype

    Raises
    ------
    ValueError
        If the type of the provided field is unknown or currently unsupported

    Examples
    --------
    >>> convert_json_field_to_pandas_type({"name": "an_int", "type": "integer"})
    'int64'

    >>> convert_json_field_to_pandas_type(
    ...     {
    ...         "name": "a_categorical",
    ...         "type": "any",
    ...         "constraints": {"enum": ["a", "b", "c"]},
    ...         "ordered": True,
    ...     }
    ... )
    CategoricalDtype(categories=['a', 'b', 'c'], ordered=True, categories_dtype=str)

    >>> convert_json_field_to_pandas_type({"name": "a_datetime", "type": "datetime"})
    'datetime64[ns]'

    >>> convert_json_field_to_pandas_type(
    ...     {"name": "a_datetime_with_tz", "type": "datetime", "tz": "America/Chicago"}
    ... )
    'datetime64[ns, America/Chicago]'
    """
    typ = field["type"]
    if typ == "string":
        return field.get("extDtype", None)
    elif typ == "integer":
        return field.get("extDtype", "int64")
    elif typ == "number":
        return field.get("extDtype", "float64")
    elif typ == "boolean":
        return field.get("extDtype", "bool")
    elif typ == "object":
        return field.get("extDtype", "object")
    elif typ == "duration":
        return "timedelta64"
    elif typ == "datetime":
        if field.get("tz"):
            return f"datetime64[ns, {field['tz']}]"
        elif field.get("freq"):
            # GH#9586 rename frequency M to ME for offsets
            offset = to_offset(field["freq"])
            freq = PeriodDtype(offset)._freqstr
            # GH#47747 using datetime over period to minimize the change surface
            return f"period[{freq}]"
        else:
            return "datetime64[ns]"
    elif typ == "any":
        if "constraints" in field and "ordered" in field:
            return CategoricalDtype(
                categories=field["constraints"]["enum"], ordered=field["ordered"]
            )
        elif "extDtype" in field:
            return registry.find(field["extDtype"])
        else:
            return "object"

    raise ValueError(f"Unsupported or invalid field type: {typ}")


def build_table_schema(
    data: DataFrame | Series,
    index: bool = True,
    primary_key: bool | None = None,
    version: bool = True,
) -> dict[str, JSONSerializable]:
    """
    Create a Table schema from ``data``.

    This method is a utility to generate a JSON-serializable schema
    representation of a pandas Series or DataFrame, compatible with the
    Table Schema specification. It enables structured data to be shared
    and validated in various applications, ensuring consistency and
    interoperability.

    Parameters
    ----------
    data : Series or DataFrame
        The input data for which the table schema is to be created.
    index : bool, default True
        Whether to include ``data.index`` in the schema.
    primary_key : bool or None, default True
        Column names to designate as the primary key.
        The default `None` will set `'primaryKey'` to the index
        level or levels if the index is unique.
    version : bool, default True
        Whether to include a field `pandas_version` with the version
        of pandas that last revised the table schema. This version
        can be different from the installed pandas version.

    Returns
    -------
    dict
        A dictionary representing the Table schema.

    See Also
    --------
    DataFrame.to_json : Convert the object to a JSON string.
    read_json : Convert a JSON string to pandas object.

    Notes
    -----
    See `Table Schema
    <https://pandas.pydata.org/docs/user_guide/io.html#table-schema>`__ for
    conversion types.
    Timedeltas as converted to ISO8601 duration format with
    9 decimal places after the seconds field for nanosecond precision.

    Categoricals are converted to the `any` dtype, and use the `enum` field
    constraint to list the allowed values. The `ordered` attribute is included
    in an `ordered` field.

    Examples
    --------
    >>> from pandas.io.json._table_schema import build_table_schema
    >>> df = pd.DataFrame(
    ...     {'A': [1, 2, 3],
    ...      'B': ['a', 'b', 'c'],
    ...      'C': pd.date_range('2016-01-01', freq='D', periods=3),
    ...      }, index=pd.Index(range(3), name='idx'))
    >>> build_table_schema(df)
    {'fields': \
[{'name': 'idx', 'type': 'integer'}, \
{'name': 'A', 'type': 'integer'}, \
{'name': 'B', 'type': 'string', 'extDtype': 'str'}, \
{'name': 'C', 'type': 'datetime'}], \
'primaryKey': ['idx'], \
'pandas_version': '1.4.0'}
    """
    if index is True:
        data = set_default_names(data)

    schema: dict[str, Any] = {}
    fields = []

    if index:
        if data.index.nlevels > 1:
            data.index = cast("MultiIndex", data.index)
            for level, name in zip(data.index.levels, data.index.names, strict=True):
                new_field = convert_pandas_type_to_json_field(level)
                new_field["name"] = name
                fields.append(new_field)
        else:
            fields.append(convert_pandas_type_to_json_field(data.index))

    if data.ndim > 1:
        for column, s in data.items():
            fields.append(convert_pandas_type_to_json_field(s))
    else:
        fields.append(convert_pandas_type_to_json_field(data))

    schema["fields"] = fields
    if index and data.index.is_unique and primary_key is None:
        if data.index.nlevels == 1:
            schema["primaryKey"] = [data.index.name]
        else:
            schema["primaryKey"] = data.index.names
    elif primary_key is not None:
        schema["primaryKey"] = primary_key

    if version:
        schema["pandas_version"] = TABLE_SCHEMA_VERSION
    return schema


def parse_table_schema(json, precise_float: bool) -> DataFrame:
    """
    Builds a DataFrame from a given schema

    Parameters
    ----------
    json :
        A JSON table schema
    precise_float : bool
        Flag controlling precision when decoding string to double values, as
        dictated by ``read_json``

    Returns
    -------
    df : DataFrame

    Raises
    ------
    NotImplementedError
        If the JSON table schema contains either timezone or timedelta data
    ValueError
        If distinct field names share a key in the data, or a float field
        name has no matching key in the data.

    Notes
    -----
        Because :func:`DataFrame.to_json` uses the string 'index' to denote a
        name-less :class:`Index`, this function sets the name of the returned
        :class:`DataFrame` to ``None`` when said string is encountered with a
        normal :class:`Index`. For a :class:`MultiIndex`, the same limitation
        applies to any strings beginning with 'level_'. Therefore, an
        :class:`Index` name of 'index'  and :class:`MultiIndex` names starting
        with 'level_' are not supported.

    See Also
    --------
    build_table_schema : Inverse function.
    pandas.read_json
    """
    table = ujson_loads(json, precise_float=precise_float)
    schema = table["schema"]
    names = [field["name"] for field in schema["fields"]]
    keys = [str(name) for name in names]
    data = table["data"]
    dict_records = bool(data) and isinstance(data[0], dict)
    if dict_records:
        # "data" keys a label by its string form (GH#19129), so distinct
        #  labels sharing one (5 and "5") cannot be told apart
        seen: dict[str, Any] = {}
        for name, key in zip(names, keys, strict=True):
            other = seen.setdefault(key, name)
            if type(other) is not type(name) or other != name:
                raise ValueError(
                    f"Cannot read field names {other!r} and {name!r}: both are "
                    f'keyed as "{key}" in "data"'
                )
    # address the frame by position until the labels are restored at the end
    df = DataFrame(data, columns=keys)
    df.columns = range(len(names))

    if dict_records:
        # a float name can miss its "data" key if precise_float=False perturbed it
        #  (0.3 -> 0.30000000000000004) or to_json rounded it to double_precision;
        #  raise rather than return NaN
        unmatched = [
            key
            for pos, (name, key) in enumerate(zip(names, keys, strict=True))
            if isinstance(name, float) and df[pos].isna().all()
        ]
        if unmatched:
            present = set().union(*data)
            missing = [key for key in unmatched if key not in present]
            if missing:
                hint = (
                    "they may have been rounded by to_json's double_precision"
                    if precise_float
                    else "try precise_float=True"
                )
                raise ValueError(
                    f'Float field names {missing} have no matching key in "data"; '
                    f"{hint}"
                )

    dtypes = {
        pos: convert_json_field_to_pandas_type(field)
        for pos, field in enumerate(schema["fields"])
    }

    # No ISO constructor for Timedelta as of yet, so need to raise
    if "timedelta64" in dtypes.values():
        raise NotImplementedError(
            'table="orient" can not yet read ISO-formatted Timedelta data'
        )

    for pos, field in enumerate(schema["fields"]):
        if field["type"] == "object" and is_complex_dtype(dtypes[pos]):
            # astype cannot parse {"imag": ..., "real": ...}; NaN is written as null
            values = np.empty(len(df), dtype=np.complex128)
            values.real = [val["real"] for val in df[pos]]
            values.imag = [val["imag"] for val in df[pos]]
            df[pos] = values

    # values of a tz-naive field may still carry an offset, e.g. the "Z" that
    # pandas<1.5 appended, so parse as UTC and then drop the tz; GH#52595
    naive = {name for name, dtype in dtypes.items() if dtype == "datetime64[ns]"}
    dtypes.update(dict.fromkeys(naive, "datetime64[ns, UTC]"))

    if data:
        for pos, field in enumerate(schema["fields"]):
            if (
                "extDtype" in field
                and df[pos].dtype.kind == "f"
                and is_integer_dtype(dtypes[pos])
                and isinstance(dtype := pandas_dtype(dtypes[pos]), ExtensionDtype)
                and not isinstance(dtype, SparseDtype)
            ):
                # DataFrame inference may promote decoded integers with nulls
                # to float64 before the schema's dtype comes into effect.
                if dict_records:
                    raw = [record.get(keys[pos]) for record in data]
                elif isinstance(data[0], list):
                    raw = [
                        record[pos] if pos < len(record) else None for record in data
                    ]
                else:
                    raw = data
                df.isetitem(pos, np.array(raw, dtype=object))

    with option_context("future.distinguish_nan_and_na", False):
        df = df.astype(dtypes)

    for pos in naive:
        df.isetitem(pos, df[pos].dt.tz_convert(None))

    if "primaryKey" in schema:
        primary_key = schema["primaryKey"]
        if not isinstance(primary_key, list):
            # the spec allows a single field name as well as a list of them
            primary_key = [primary_key]
        positions = [names.index(key) for key in primary_key]
        df = df.set_index(positions)
        df.index.names = [names[pos] for pos in positions]
        if len(df.index.names) == 1:
            if df.index.name == "index":
                df.index.name = None
        else:
            df.index.names = [
                None if isinstance(x, str) and x.startswith("level_") else x
                for x in df.index.names
            ]

    if df.columns.empty:
        # an empty list would make the columns object dtype
        df.columns = Index(names)[:0]
    else:
        df.columns = [names[pos] for pos in df.columns]
    return df
