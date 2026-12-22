"""
Build a DataFrame from JSON text with yyjson and pandas' Cython column builder.
"""

from __future__ import annotations

import re

import numpy as np

from pandas._config import using_string_dtype

from pandas._libs import (
    json_reader,
    lib,
)
from pandas.compat._optional import import_optional_dependency

from pandas import (
    DataFrame,
    Index,
    RangeIndex,
)
from pandas.core.arrays.string_ import StringDtype

from pandas.io.common import dedup_names
from pandas.io.parsers.base_parser import is_potential_multi_index

Unsupported = json_reader.Unsupported


def _arrow_strings() -> bool:
    return (
        using_string_dtype()
        and import_optional_dependency("pyarrow", errors="ignore") is not None
    )


def _to_array(col: np.ndarray | tuple):
    """Wrap the Arrow string buffers from the Cython builder as a str array."""
    if not isinstance(col, tuple):
        if col.dtype == object:
            # str dtype without pyarrow
            return lib.maybe_convert_objects(
                col, convert_numeric=False, convert_non_numeric=True
            )
        return col
    import pyarrow as pa

    data, offsets, validity, null_count = col
    n = len(offsets) - 1
    arr = pa.LargeStringArray.from_buffers(
        n,
        pa.py_buffer(offsets),
        pa.py_buffer(data),
        pa.py_buffer(validity) if null_count else None,
        null_count,
    )
    dtype = StringDtype(storage="pyarrow", na_value=np.nan)
    return dtype.construct_array_type()(pa.chunked_array([arr]), dtype=dtype)


def parse_frame(json: str, orient: str | None) -> DataFrame:
    """
    The DataFrame ``FrameParser._parse`` builds from ``json``, before any dtype
    or date conversion. Raises ``Unsupported`` for input it does not handle, which
    has to be read with ``json_reader.loads``.
    """
    arrow = _arrow_strings()
    if orient not in ("split", "index", "table"):
        # the other orients are told apart by the JSON, not by ``orient``
        is_array = re.match(r"\s*\[", json) is not None
        orient = "records" if is_array else "columns"
    if orient == "records":
        keys, columns = json_reader.parse_records(json, arrow)
        arrays = [_to_array(c) for c in columns]
        index = RangeIndex(len(arrays[0]))
        return DataFrame._from_arrays(
            arrays, Index(keys), index, verify_integrity=False
        )
    if orient == "split":
        names, index_col, columns = json_reader.parse_split(json, arrow)
        names = [tuple(c) if isinstance(c, list) else c for c in names]
        names = Index(
            dedup_names(names, is_potential_multi_index(names, None)),
            tupleize_cols=False,
        )
        arrays = [_to_array(c) for c in columns]
        if index_col is not None:
            index = Index(index_col)
        else:
            index = RangeIndex(len(arrays[0]) if arrays else 0)
        return DataFrame._from_arrays(arrays, names, index, verify_integrity=False)
    if orient == "columns":
        keys, labels, columns = json_reader.parse_columns(json, arrow)
        return DataFrame._from_arrays(
            [_to_array(c) for c in columns],
            Index(keys),
            Index(labels),
            verify_integrity=False,
        )
    raise Unsupported
