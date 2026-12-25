from collections.abc import Callable
from typing import Any

import numpy as np

def to_supported_unit(values: np.ndarray) -> np.ndarray: ...

class Column:
    def __init__(
        self,
        values: np.ndarray,
        mask: np.ndarray | None = ...,
        utc: bool = ...,
        offsets: np.ndarray | None = ...,
    ) -> None: ...
    def set_mask(self, mask: np.ndarray) -> None: ...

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
    def keys(self, col: Column, nan_is_missing: bool = ...) -> list[bytes]: ...
    def records(
        self,
        columns: list[Column],
        keys: list[bytes],
        nrows: int,
        labels: list[bytes] | None = ...,
        lines: bool = ...,
    ) -> str: ...
    def table(
        self,
        schema: dict[str, Any] | None,
        columns: list[Column],
        keys: list[bytes],
        nrows: int,
    ) -> str: ...
    def columns(
        self, columns: list[Column], keys: list[bytes], labels: list[bytes]
    ) -> str: ...
    def values(self, columns: list[Column], nrows: int) -> str: ...
    def split(
        self,
        names: Column,
        index: Column | None,
        columns: list[Column],
        nrows: int,
    ) -> str: ...
    def array(self, col: Column) -> str: ...
    def mapping(self, labels: list[bytes], col: Column) -> str: ...
    def series_split(
        self, name: object, index: Column | None, values: Column
    ) -> str: ...
