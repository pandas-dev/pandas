"""
Write a DataFrame as JSON using pandas' own Cython writer.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pandas._libs import json_writer

from pandas.core.arrays import (
    ArrowExtensionArray,
    BaseMaskedArray,
    Categorical,
    DatetimeArray,
    TimedeltaArray,
)

if TYPE_CHECKING:
    from collections.abc import Callable

    from pandas._typing import ArrayLike

    from pandas import (
        DataFrame,
        Index,
    )


def _numpy_column(values: np.ndarray, mask: np.ndarray | None) -> json_writer.Column:
    kind = values.dtype.kind
    if kind == "i":
        return json_writer.Column(
            json_writer.KIND_INT64,
            np.ascontiguousarray(values, dtype=np.int64),
            mask,
        )
    if kind == "u":
        return json_writer.Column(
            json_writer.KIND_UINT64,
            np.ascontiguousarray(values, dtype=np.uint64),
            mask,
        )
    if kind == "f":
        if values.dtype == np.float32:
            return json_writer.Column(
                json_writer.KIND_FLOAT32, np.ascontiguousarray(values), mask
            )
        return json_writer.Column(
            json_writer.KIND_FLOAT64,
            np.ascontiguousarray(values, dtype=np.float64),
            mask,
        )
    if kind == "b":
        return json_writer.Column(
            json_writer.KIND_BOOL,
            np.ascontiguousarray(values).view(np.uint8),
            mask,
        )
    if kind == "M":
        unit = np.datetime_data(values.dtype)[0]
        return json_writer.Column(
            json_writer.KIND_DATETIME,
            np.ascontiguousarray(values).view(np.int64),
            mask,
            unit,
        )
    if kind == "m":
        unit = np.datetime_data(values.dtype)[0]
        return json_writer.Column(
            json_writer.KIND_TIMEDELTA,
            np.ascontiguousarray(values).view(np.int64),
            mask,
            unit,
        )
    return json_writer.Column(
        json_writer.KIND_OBJECT,
        np.ascontiguousarray(values, dtype=object),
        mask,
    )


def _arrow_string_column(chunked) -> json_writer.Column | None:
    """Read the UTF-8 buffers of an Arrow string array without making str objects."""
    import pyarrow as pa

    if pa.types.is_string_view(chunked.type):
        chunked = chunked.cast(pa.large_string())
    if pa.types.is_string(chunked.type):
        offset_dtype = np.int32
    elif pa.types.is_large_string(chunked.type):
        offset_dtype = np.int64
    else:
        return None
    arr = chunked.combine_chunks()
    _, offsets_buf, data_buf = arr.buffers()
    if offsets_buf is None:
        offsets = np.zeros(len(arr) + 1, dtype=np.int64)
    else:
        offsets = np.frombuffer(offsets_buf, dtype=offset_dtype)
        offsets = np.ascontiguousarray(
            offsets[arr.offset : arr.offset + len(arr) + 1], dtype=np.int64
        )
    if data_buf is None:
        data = np.empty(0, dtype=np.uint8)
    else:
        data = np.frombuffer(data_buf, dtype=np.uint8)
    mask = None
    if arr.null_count:
        mask = arr.is_null().to_numpy(zero_copy_only=False)
    return json_writer.Column(json_writer.KIND_UTF8, data, mask, offsets=offsets)


def make_column(values: ArrayLike) -> json_writer.Column:
    """Wrap an array for the Cython writer."""
    if isinstance(values, np.ndarray):
        return _numpy_column(values, None)
    if isinstance(values, BaseMaskedArray):
        return _numpy_column(values._data, values._mask)
    if isinstance(values, DatetimeArray):
        return json_writer.Column(
            json_writer.KIND_DATETIME,
            np.ascontiguousarray(values.asi8),
            None,
            values.unit,
            values.tz is not None,
        )
    if isinstance(values, TimedeltaArray):
        return json_writer.Column(
            json_writer.KIND_TIMEDELTA,
            np.ascontiguousarray(values.asi8),
            None,
            values.unit,
        )
    if isinstance(values, ArrowExtensionArray):
        col = _arrow_string_column(values._pa_array)
        if col is not None:
            return col
    if isinstance(values, Categorical):
        return make_column(
            values.categories.take(values.codes, allow_fill=True)._values
        )
    arr = values.to_numpy(dtype=object, na_value=None)
    return _numpy_column(arr, None)


def _index_column(index: Index) -> json_writer.Column:
    return make_column(index._values)


def frame_to_json(
    df: DataFrame,
    orient: str = "columns",
    *,
    date_format: str = "iso",
    date_unit: str = "ms",
    force_ascii: bool = True,
    default_handler: Callable | None = None,
) -> str:
    """Serialize ``df`` with the Cython writer."""
    writer = json_writer.JSONWriter(
        force_ascii=force_ascii,
        iso_dates=date_format == "iso",
        date_unit=date_unit,
        default_handler=default_handler,
    )
    columns = [make_column(arr) for arr in df._iter_column_arrays()]
    if orient == "values":
        return writer.values(columns, len(df))
    if orient == "split":
        return writer.split(_index_column(df.columns), _index_column(df.index), columns)
    keys = writer.keys(_index_column(df.columns))
    if orient == "records":
        return writer.records(columns, keys)
    labels = writer.keys(_index_column(df.index))
    if orient == "index":
        return writer.records(columns, keys, labels)
    if orient == "columns":
        return writer.columns(columns, keys, labels)
    raise ValueError(f"Invalid value '{orient}' for option 'orient'")
