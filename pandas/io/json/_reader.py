"""
Build a DataFrame or a Series from JSON text with simdjson.

The functions named ``read_*`` return None if the text is not valid JSON, or is not a
regular table, such as one where columns have different labels. ``json_reader.loads``
reads such text.
"""

from __future__ import annotations

from typing import (
    TYPE_CHECKING,
    Any,
)

from pandas._config import using_string_dtype

from pandas._libs import json_reader
from pandas.compat._optional import import_optional_dependency

from pandas import (
    DataFrame,
    Index,
    RangeIndex,
    Series,
)
from pandas.core.indexes.api import ensure_index

from pandas.io.common import (
    dedup_names,
    is_potential_multi_index,
)

if TYPE_CHECKING:
    from pandas._typing import ArrayLike


def _arrow_strings() -> bool:
    return (
        using_string_dtype()
        and import_optional_dependency("pyarrow", errors="ignore") is not None
    )


def _to_index(labels: ArrayLike | None, nrows: int) -> Index:
    if labels is None:
        return RangeIndex(nrows)
    # like the index argument of DataFrame for labels that are lists
    return ensure_index(labels.tolist() if labels.dtype == object else labels)


def split_columns(names: list[Any]) -> Index:
    """
    The column labels for the value of "columns" with ``orient="split"``.
    """
    names = [tuple(name) if isinstance(name, list) else name for name in names]
    # TODO(GH#18484): drop tupleize_cols=False when the deprecation is
    #  enforced, which also fixes GH#50456
    return Index(
        dedup_names(names, is_potential_multi_index(names, None)),
        tupleize_cols=False,
    )


def read_frame(text: str, orient: str, masked_ints: bool = False) -> DataFrame | None:
    """
    The DataFrame in ``text``, before any dtype or date conversion.

    With ``masked_ints``, integers with missing values are ``Int64`` or ``UInt64``
    instead of ``float64``.
    """
    result = json_reader.read_table(text, orient, _arrow_strings(), masked_ints)
    if result is None:
        return None
    header, names, labels, arrays, nrows = result
    index = _to_index(labels, nrows)
    if orient == "split":
        if not isinstance(header, list) or len(header) != len(arrays):
            return None
        return DataFrame._from_arrays(arrays, split_columns(header), index)
    columns = RangeIndex(len(arrays)) if names is None else Index(names)
    if not (columns.is_unique and index.is_unique):
        # duplicate keys
        return None
    return DataFrame._from_arrays(arrays, columns, index)


def read_series(text: str, orient: str, masked_ints: bool = False) -> Series | None:
    """
    ``read_frame`` for a Series.
    """
    result = json_reader.read_table(
        text, orient, _arrow_strings(), masked_ints, is_series=True
    )
    if result is None:
        return None
    name, _, labels, (values,), nrows = result
    index = _to_index(labels, nrows)
    if orient != "split" and not index.is_unique:
        # duplicate keys
        return None
    return Series(values, index=index, name=name, copy=False)


def read_table(text: str) -> tuple[dict[str, Any], DataFrame] | None:
    """
    The "schema" and "data" of a JSON Table Schema document.
    """
    result = json_reader.read_table(text, "table", _arrow_strings(), masked_ints=True)
    if result is None:
        return None
    schema, names, _, arrays, nrows = result
    columns = RangeIndex(len(arrays)) if names is None else Index(names)
    if schema is None or not columns.is_unique:
        return None
    return schema, DataFrame._from_arrays(arrays, columns, RangeIndex(nrows))
