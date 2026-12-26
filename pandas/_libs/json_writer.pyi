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
    def set_mask(self, mask: np.ndarray) -> None: ...

class JSONWriter:
    def __init__(
        self,
        force_ascii: bool = ...,
        iso_dates: bool = ...,
        date_unit: str = ...,
        default_handler: Callable[[Any], Any] | None = ...,
        nested: Callable[[JSONWriter, Any], None] | None = ...,
        indent: int = ...,
    ) -> None: ...
    def keys(self, col: Column, missing: str = ...) -> list[bytes]: ...
    def raw(self, text: bytes) -> None: ...
    def value(self, obj: object) -> None: ...
    def column(
        self, col: Column, labels: list[bytes] | None = ..., lines: bool = ...
    ) -> None: ...
    def rows(
        self,
        columns: list[Column],
        nrows: int,
        keys: list[bytes] | None = ...,
        labels: list[bytes] | None = ...,
        lines: bool = ...,
    ) -> None: ...
    def getvalue(self) -> str: ...
