"""
Write a DataFrame or a Series as JSON using pandas' own Cython writer.
"""

from __future__ import annotations

from collections import Counter
from functools import partial
from typing import (
    TYPE_CHECKING,
    Any,
)

import numpy as np

from pandas._libs import json_writer

from pandas.core.dtypes.dtypes import CategoricalDtype
from pandas.core.dtypes.generic import (
    ABCDataFrame,
    ABCIndex,
    ABCSeries,
)
from pandas.core.dtypes.missing import na_value_for_dtype

from pandas.core.arrays import (
    ArrowExtensionArray,
    BaseMaskedArray,
    Categorical,
    DatetimeArray,
    TimedeltaArray,
)

if TYPE_CHECKING:
    from collections.abc import Callable

    from pandas._typing import (
        ArrayLike,
        JSONSerializable,
    )

    from pandas import (
        DataFrame,
        Index,
        Series,
    )


def _arrow_column(values: ArrowExtensionArray) -> json_writer.Column | None:
    """
    Convert an Arrow array without making a Python object per value.

    Returns None for types that are not handled.
    """
    import pyarrow as pa
    import pyarrow.compute as pc

    chunked = values._pa_array
    pa_type = chunked.type
    if (
        pa.types.is_string(pa_type)
        or pa.types.is_large_string(pa_type)
        or pa.types.is_string_view(pa_type)
    ):
        arr = chunked.cast(pa.large_string()).combine_chunks()
        _, offsets, data = arr.buffers()
        mask = None
        if arr.null_count:
            mask = arr.is_null().to_numpy(zero_copy_only=False)
        return json_writer.Column(
            np.frombuffer(data or b"", dtype=np.uint8),
            mask,
            offsets=np.frombuffer(
                offsets, dtype=np.int64, count=len(arr) + 1, offset=8 * arr.offset
            ),
        )
    if (
        pa.types.is_integer(pa_type)
        or pa.types.is_float32(pa_type)
        or pa.types.is_float64(pa_type)
    ):
        return make_column(values._to_masked())
    if pa.types.is_timestamp(pa_type):
        return make_column(values._to_datetimearray())
    if pa.types.is_date(pa_type):
        # date64 values can have a time of day, which is not part of the date
        days = pc.floor_temporal(chunked, unit="day")
        return json_writer.Column(days.cast(pa.timestamp("s")).to_numpy())
    return None


def make_column(values: ArrayLike) -> json_writer.Column:
    """
    Wrap an array for the Cython writer.
    """
    if isinstance(values, np.ndarray):
        return json_writer.Column(values)
    if isinstance(values, BaseMaskedArray):
        return json_writer.Column(values._data, values._mask)
    if isinstance(values, DatetimeArray):
        return json_writer.Column(values._ndarray, utc=values.tz is not None)
    if isinstance(values, TimedeltaArray):
        return json_writer.Column(values._ndarray)
    if isinstance(values, ArrowExtensionArray):
        col = _arrow_column(values)
        if col is not None:
            return col
    if isinstance(values, Categorical) and len(values.categories):
        # taking missing values as well would convert integers to floats
        codes = values.codes
        col = make_column(values.categories._values.take(codes.clip(0)))
        if values._hasna:
            col.set_mask(codes == -1)
        return col
    return json_writer.Column(values._values_for_json())


def _label_keys(writer: json_writer.JSONWriter, index: Index) -> list[bytes]:
    """
    The labels of ``index`` as JSON object keys.
    """
    dtype = index.dtype
    if isinstance(dtype, CategoricalDtype):
        dtype = dtype.categories.dtype
    missing = str(na_value_for_dtype(dtype, compat=False))
    keys = writer.keys(make_column(index._values), missing)
    if len(set(keys)) != len(keys):
        # e.g. 1 and "1", or datetimes that differ by less than date_unit
        key = next(key for key, count in Counter(keys).items() if count > 1)
        raise ValueError(
            f"Cannot write more than one label as the JSON key {key[:-1].decode()}"
        )
    return keys


def _write_frame(
    writer: json_writer.JSONWriter,
    df: DataFrame,
    orient: str,
    index: bool = True,
    schema: dict[str, JSONSerializable] | None = None,
    lines: bool = False,
) -> None:
    columns = [make_column(arr) for arr in df._iter_column_arrays()]
    keys = labels = None
    if orient not in ("split", "values"):
        keys = _label_keys(writer, df.columns)
    if orient in ("index", "columns"):
        labels = _label_keys(writer, df.index)

    if orient == "columns":
        assert keys is not None
        writer.raw(b"{")
        for i, (key, col) in enumerate(zip(keys, columns, strict=True)):
            writer.raw(b"," + key if i else key)
            writer.column(col, labels)
        writer.raw(b"}")
        return

    opening, closing = b"[", b"]"
    if orient == "split":
        writer.raw(b'{"columns":')
        writer.column(make_column(df.columns._values))
        if index:
            writer.raw(b',"index":')
            writer.column(make_column(df.index._values))
        opening, closing = b',"data":[', b"]}"
    elif schema is not None:
        writer.raw(b'{"schema":')
        writer.value(schema)
        opening, closing = b',"data":[', b"]}"
    elif orient == "index":
        opening, closing = b"{", b"}"
    elif lines:
        opening, closing = b"", b"\n"
    writer.raw(opening)
    writer.rows(columns, len(df), keys, labels, lines)
    writer.raw(closing)


def _write_series(
    writer: json_writer.JSONWriter,
    ser: Series,
    orient: str,
    index: bool = True,
    lines: bool = False,
) -> None:
    values = make_column(ser._values)
    if orient == "split":
        writer.raw(b'{"name":')
        writer.value(ser.name)
        if index:
            writer.raw(b',"index":')
            writer.column(make_column(ser.index._values))
        writer.raw(b',"data":')
        writer.column(values)
        writer.raw(b"}")
    elif orient in ("index", "columns"):
        writer.column(values, _label_keys(writer, ser.index))
    else:
        writer.column(values, lines=lines)


def _write_nested(
    writer: json_writer.JSONWriter,
    obj: DataFrame | Series | Index | np.ndarray,
    orient: str,
) -> None:
    """
    Write a pandas object or an array stored inside an object column.
    """
    if isinstance(obj, ABCDataFrame):
        _write_frame(writer, obj, orient)
    elif isinstance(obj, ABCSeries):
        _write_series(writer, obj, orient)
    elif isinstance(obj, ABCIndex):
        writer.column(make_column(obj._values))
    elif obj.ndim == 1 and obj.dtype.kind not in "mM":
        writer.column(make_column(obj))
    elif obj.ndim:
        # rows, or datetimes and timedeltas of any unit
        writer.value(list(obj))
    else:
        raise TypeError("0-dimensional array is not JSON serializable")


def dumps(
    obj: DataFrame | Series,
    orient: str,
    *,
    index: bool,
    schema: dict[str, JSONSerializable] | None,
    lines: bool,
    iso_dates: bool,
    date_unit: str,
    force_ascii: bool,
    default_handler: Callable[[Any], JSONSerializable] | None,
    indent: int,
) -> str:
    """
    Serialize a DataFrame or a Series with the Cython writer.

    With ``schema``, the Table Schema of a DataFrame, the result is a JSON object of
    the schema and the rows. ``lines`` is only used for ``orient="records"``, and
    excludes ``indent``.
    """
    if orient not in ("split", "records", "index", "columns", "values"):
        raise ValueError(f"Invalid value '{orient}' for option 'orient'")
    writer = json_writer.JSONWriter(
        force_ascii=force_ascii,
        iso_dates=iso_dates,
        date_unit=date_unit,
        default_handler=default_handler,
        nested=partial(_write_nested, orient="values" if orient == "split" else orient),
        indent=indent,
    )
    if isinstance(obj, ABCSeries):
        _write_series(writer, obj, orient, index, lines)
    else:
        _write_frame(writer, obj, orient, index, schema, lines)
    return writer.getvalue()
