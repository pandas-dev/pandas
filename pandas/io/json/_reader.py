"""
Build a DataFrame or a Series from JSON text with simdjson.

The functions named ``read_*`` return None if the text is not valid JSON, or is not a
regular table, such as one where columns have different labels. ``json_reader.loads``
reads such text.
"""

from __future__ import annotations

from bisect import bisect_right
from itertools import accumulate
from typing import (
    TYPE_CHECKING,
    Any,
)

import numpy as np

from pandas._config import using_string_dtype

from pandas._libs import json_reader
from pandas.compat._optional import import_optional_dependency

from pandas import (
    DataFrame,
    Index,
    MultiIndex,
    RangeIndex,
    Series,
)
from pandas.core.indexes.api import ensure_index

from pandas.io.common import (
    dedup_names,
    is_potential_multi_index,
)

if TYPE_CHECKING:
    from collections.abc import (
        Iterable,
        Iterator,
    )

    from pandas._typing import ArrayLike

# The number of characters of JSON Lines to parse at once. simdjson can parse at most
# 4 GB, and a character has at most 4 bytes.
LINES_BATCH_SIZE = 2**24


class LineBatches:
    """
    Iterable of the lines of a JSON Lines file, combined into JSON arrays.

    Each array has about ``LINES_BATCH_SIZE`` characters, more if a single line is
    longer.
    """

    def __init__(self, lines: Iterable[str]) -> None:
        self.lines = [line for line in (line.strip() for line in lines) if line]

    def __iter__(self) -> Iterator[str]:
        if not self.lines:
            yield "[]"
        ends = list(accumulate(map(len, self.lines)))
        start = 0
        while start < len(ends):
            limit = LINES_BATCH_SIZE + (ends[start - 1] if start else 0)
            stop = max(bisect_right(ends, limit, lo=start), start + 1)
            yield f"[{','.join(self.lines[start:stop])}]"
            start = stop

    def loads(self) -> list[Any]:
        """
        The values of all lines as Python objects.
        """
        return [value for text in self for value in json_reader.loads(text)]


def _arrow_strings() -> bool:
    return (
        using_string_dtype()
        and import_optional_dependency("pyarrow", errors="ignore") is not None
    )


def split_index(labels: list[Any]) -> list[Any] | MultiIndex:
    """
    The row labels for the value of "index" with ``orient="split"``.
    """
    if labels and all(isinstance(label, list) and label for label in labels):
        # GH#26692 Index would read each list as a level instead of a label
        return MultiIndex.from_tuples([tuple(label) for label in labels])
    return labels


def _to_index(labels: ArrayLike | None, nrows: int) -> Index:
    if labels is None:
        return RangeIndex(nrows)
    if labels.dtype == object:
        return ensure_index(split_index(labels.tolist()))
    return ensure_index(labels)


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


def fill_null_rows(rows: list[Any]) -> list[Any]:
    """
    Replace None by a row of missing values if the others are all dicts or all lists.
    """
    kinds = set(map(type, rows))
    if kinds == {dict, type(None)}:
        return [{} if row is None else row for row in rows]
    if kinds == {list, type(None)}:
        width = max(len(row) for row in rows if row is not None)
        return [[np.nan] * width if row is None else row for row in rows]
    return rows


def normalize_rows(rows: list[Any]) -> list[Any]:
    """
    Convert parsed rows to ones that ``DataFrame`` reads the same way in any order.

    If the rows are all dicts or all lists, None is a row of missing values. If there
    is any other mix with a dict or a list, each row is the value of a single column.
    """
    rows = fill_null_rows(rows)
    kinds = set(map(type, rows))
    if len(kinds) < 2 or kinds.isdisjoint({dict, list}):
        return rows
    return [[row] for row in rows]


def read_frame(
    texts: Iterable[str], orient: str, masked_ints: bool = False
) -> DataFrame | None:
    """
    The DataFrame in ``texts``, before any dtype or date conversion.

    If there is more than one text, each is an array with some of the rows.

    With ``masked_ints``, integers with missing values are ``Int64`` or ``UInt64``
    instead of ``float64``.
    """
    result = json_reader.read_table(texts, orient, _arrow_strings(), masked_ints)
    if result is None:
        return None
    header, names, labels, arrays, nrows = result
    index = _to_index(labels, nrows)
    if orient == "split":
        if (
            not isinstance(header, list)
            or len(header) != len(arrays)
            # the rows are objects, whose keys can differ from "columns"
            or names is not None
        ):
            return None
        return DataFrame._from_arrays(arrays, split_columns(header), index)
    columns = RangeIndex(len(arrays)) if names is None else Index(names)
    if not (columns.is_unique and index.is_unique):
        # duplicate keys
        return None
    return DataFrame._from_arrays(arrays, columns, index)


def read_series(
    texts: Iterable[str], orient: str, masked_ints: bool = False
) -> Series | None:
    """
    ``read_frame`` for a Series.
    """
    result = json_reader.read_table(
        texts, orient, _arrow_strings(), masked_ints, is_series=True
    )
    if result is None:
        return None
    name, _, labels, (values,), nrows = result
    index = _to_index(labels, nrows)
    if orient != "split" and not index.is_unique:
        # duplicate keys
        return None
    return Series(values, index=index, name=name, copy=False)


def read_table(texts: Iterable[str]) -> tuple[dict[str, Any], DataFrame] | None:
    """
    The "schema" and "data" of a JSON Table Schema document.
    """
    result = json_reader.read_table(texts, "table", _arrow_strings(), masked_ints=True)
    if result is None:
        return None
    schema, names, _, arrays, nrows = result
    columns = RangeIndex(len(arrays)) if names is None else Index(names)
    if schema is None or not columns.is_unique:
        return None
    return schema, DataFrame._from_arrays(arrays, columns, RangeIndex(nrows))
