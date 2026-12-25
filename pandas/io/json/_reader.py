"""
Build a DataFrame from JSON text with simdjson and pandas' Cython column builder.
"""

from __future__ import annotations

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
from pandas.core.arrays.string_arrow import ArrowStringArray

from pandas.io.common import dedup_names
from pandas.io.parsers.base_parser import is_potential_multi_index

Unsupported = json_reader.Unsupported


def _arrow_strings() -> bool:
    return (
        using_string_dtype()
        and import_optional_dependency("pyarrow", errors="ignore") is not None
    )


def _to_array(col: np.ndarray | tuple[np.ndarray, np.ndarray, np.ndarray | None, int]):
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
        None if validity is None else pa.py_buffer(validity),
        null_count,
    )
    dtype = StringDtype(storage="pyarrow", na_value=np.nan)
    return ArrowStringArray(pa.chunked_array([arr]), dtype=dtype)


def parse_frame(doc: json_reader.Document, orient: str | None) -> DataFrame:
    """
    The DataFrame ``FrameParser._parse`` builds from ``doc``, before any dtype
    or date conversion. Raises ``Unsupported`` for a document it does not handle,
    which has to be read with ``doc.to_python``.
    """
    arrow = _arrow_strings()
    if orient not in ("split", "index", "table"):
        # the other orients are told apart by the JSON, not by ``orient``
        orient = "records" if doc.is_array else "columns"
    if orient == "records":
        keys, columns = json_reader.parse_records(doc, arrow)
        arrays = [_to_array(c) for c in columns]
        return DataFrame._from_arrays(
            arrays, Index(keys), RangeIndex(len(arrays[0])), verify_integrity=False
        )
    if orient == "split":
        names, index_col, columns = json_reader.parse_split(doc, arrow)
        names = [tuple(c) if isinstance(c, list) else c for c in names]
        column_index = Index(
            dedup_names(names, is_potential_multi_index(names, None)),
            tupleize_cols=False,
        )
        arrays = [_to_array(c) for c in columns]
        index: Index
        if index_col is not None:
            index = Index(index_col)
        else:
            index = RangeIndex(len(arrays[0]) if arrays else 0)
        return DataFrame._from_arrays(
            arrays, column_index, index, verify_integrity=False
        )
    if orient == "columns":
        keys, labels, columns = json_reader.parse_columns(doc, arrow)
        return DataFrame._from_arrays(
            [_to_array(c) for c in columns],
            Index(keys),
            Index(labels),
            verify_integrity=False,
        )
    raise Unsupported
