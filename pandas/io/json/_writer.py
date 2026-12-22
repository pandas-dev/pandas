"""
Write a DataFrame as JSON using pandas' own Cython writer.
"""

from __future__ import annotations

from functools import partial
from typing import TYPE_CHECKING

import numpy as np

from pandas._libs import json_writer
from pandas._libs.tslibs import (
    astype_overflowsafe,
    get_supported_dtype,
    is_supported_dtype,
)

from pandas.core.dtypes.dtypes import (
    ArrowDtype,
    BaseMaskedDtype,
    ExtensionDtype,
)
from pandas.core.dtypes.generic import (
    ABCDataFrame,
    ABCIndex,
    ABCSeries,
)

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
        if values.dtype in (np.float16, np.float32):
            return json_writer.Column(
                json_writer.KIND_FLOAT32,
                np.ascontiguousarray(values, dtype=np.float32),
                mask,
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
        if not is_supported_dtype(values.dtype):
            # only for an array inside an object column
            unit = np.datetime_data(values.dtype)[0]
            values = values.view(f"M8[{unit}]")
            values = astype_overflowsafe(
                values, get_supported_dtype(values.dtype), round_ok=True
            )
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


def _arrow_date_column(chunked) -> json_writer.Column | None:
    """Convert an Arrow date array to datetimes without making date objects."""
    import pyarrow as pa

    if not pa.types.is_date(chunked.type):
        return None
    values = chunked.cast(pa.timestamp("ms")).to_numpy()
    # date64 values can have a time of day, which is not part of the date.
    # NumPy rounds down to the day, pyarrow rounds towards 1970-01-01.
    return _numpy_column(values.astype("M8[D]").astype("M8[s]"), None)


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
        if col is None:
            col = _arrow_date_column(values._pa_array)
        if col is not None:
            return col
    if isinstance(values, Categorical):
        if (
            isinstance(values.categories.dtype, (ArrowDtype, BaseMaskedDtype))
            and values._hasna
        ):
            # integers are written as floats
            return make_column(np.asarray(values))
        return make_column(
            values.categories.take(values.codes, allow_fill=True)._values
        )
    return make_column(values._values_for_json())


def _index_column(index: Index) -> json_writer.Column:
    return make_column(index._values)


def _label_keys(writer: json_writer.JSONWriter, index: Index) -> list[bytes]:
    """The labels of ``index`` as JSON object keys."""
    keys = writer.keys(_index_column(index))
    if isinstance(index.dtype, ExtensionDtype):
        # the column holds every missing value as null, but the key for one
        # depends on the dtype: "nan", "<NA>" or "null"
        positions = np.flatnonzero(index.isna())
        if len(positions):
            missing = index.array._values_for_json()[positions[:1]]
            na_key = writer.keys(make_column(missing))[0]
            for i in positions:
                keys[i] = na_key
    return keys


def _make_writer(
    orient: str,
    *,
    date_format: str,
    date_unit: str,
    force_ascii: bool,
    default_handler: Callable | None,
    indent: int = 0,
) -> json_writer.JSONWriter:
    nested = partial(
        _nested_to_json,
        orient={"table": "records", "split": "values"}.get(orient, orient),
        date_format=date_format,
        date_unit=date_unit,
        force_ascii=force_ascii,
        default_handler=default_handler,
    )
    return json_writer.JSONWriter(
        force_ascii=force_ascii,
        iso_dates=date_format == "iso",
        date_unit=date_unit,
        default_handler=default_handler,
        nested=nested,
        indent=indent,
    )


def _nested_to_json(
    obj: DataFrame | Series | Index | np.ndarray, orient: str, **options
) -> str:
    """
    Serialize a pandas object or an array stored inside an object column.

    ``orient`` is the one of the outer object, except that it is ``"values"``
    inside ``"split"`` and ``"records"`` inside ``"table"``.
    """
    if isinstance(obj, ABCDataFrame):
        return frame_to_json(obj, orient, **options)
    if isinstance(obj, ABCSeries):
        return series_to_json(obj, orient, **options)
    writer = _make_writer(orient, **options)
    if isinstance(obj, ABCIndex):
        return writer.array(_index_column(obj))
    if obj.ndim == 0:
        raise TypeError("0-dimensional array is not JSON serializable")
    if obj.ndim == 1:
        return writer.array(make_column(obj))
    rows = [_nested_to_json(row, orient, **options) for row in obj]
    return f"[{','.join(rows)}]"


def frame_to_json(
    df: DataFrame,
    orient: str = "columns",
    *,
    date_format: str = "iso",
    date_unit: str = "ms",
    force_ascii: bool = True,
    default_handler: Callable | None = None,
    index: bool = True,
    indent: int = 0,
    schema: dict[str, JSONSerializable] | None = None,
) -> str:
    """
    Serialize ``df`` with the Cython writer.

    ``schema`` is the Table Schema of ``df``, required for ``orient="table"``.
    """
    writer = _make_writer(
        orient,
        date_format=date_format,
        date_unit=date_unit,
        force_ascii=force_ascii,
        default_handler=default_handler,
        indent=indent,
    )
    columns = [make_column(arr) for arr in df._iter_column_arrays()]
    if orient == "values":
        return writer.values(columns, len(df))
    if orient == "split":
        return writer.split(
            _index_column(df.columns),
            _index_column(df.index) if index else None,
            columns,
        )
    keys = _label_keys(writer, df.columns)
    if orient == "table":
        return writer.table(schema, columns, keys)
    if orient == "records":
        return writer.records(columns, keys)
    labels = _label_keys(writer, df.index)
    if orient == "index":
        return writer.records(columns, keys, labels)
    if orient == "columns":
        return writer.columns(columns, keys, labels)
    raise ValueError(f"Invalid value '{orient}' for option 'orient'")


def series_to_json(
    ser: Series,
    orient: str = "index",
    *,
    date_format: str = "iso",
    date_unit: str = "ms",
    force_ascii: bool = True,
    default_handler: Callable | None = None,
    index: bool = True,
    indent: int = 0,
) -> str:
    """Serialize ``ser`` with the Cython writer."""
    writer = _make_writer(
        orient,
        date_format=date_format,
        date_unit=date_unit,
        force_ascii=force_ascii,
        default_handler=default_handler,
        indent=indent,
    )
    values = make_column(ser._values)
    if orient in ("records", "values"):
        return writer.array(values)
    if orient == "split":
        return writer.series_split(
            ser.name, _index_column(ser.index) if index else None, values
        )
    if orient in ("index", "columns"):
        return writer.mapping(_label_keys(writer, ser.index), values)
    raise ValueError(f"Invalid value '{orient}' for option 'orient'")
