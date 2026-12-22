from collections.abc import Callable
from typing import Any

import numpy as np

class Column:
    def __init__(
        self,
        values: np.ndarray,
        mask: np.ndarray | None = ...,
        utc: bool = ...,
        offsets: np.ndarray | None = ...,
    ) -> None: ...

class JSONWriter:
    def __init__(
        self,
        force_ascii: bool = ...,
        escape_slash: bool = ...,
        iso_dates: bool = ...,
        date_unit: str = ...,
        default_handler: Callable[[Any], Any] | None = ...,
        nested: Callable[[Any], str] | None = ...,
        indent: int = ...,
    ) -> None: ...
    def keys(self, col: Column) -> list[bytes]: ...
    def records(
        self,
        columns: list[Column],
        keys: list[bytes],
        labels: list[bytes] | None = ...,
        lines: bool = ...,
    ) -> str: ...
    def table(
        self,
        schema: dict[str, Any] | None,
        columns: list[Column],
        keys: list[bytes],
    ) -> str: ...
    def columns(
        self, columns: list[Column], keys: list[bytes], labels: list[bytes]
    ) -> str: ...
    def values(self, columns: list[Column], nrows: int) -> str: ...
    def split(
        self, names: Column, index: Column | None, columns: list[Column]
    ) -> str: ...
    def array(self, col: Column) -> str: ...
    def mapping(self, labels: list[bytes], col: Column) -> str: ...
    def series_split(
        self, name: object, index: Column | None, values: Column
    ) -> str: ...
