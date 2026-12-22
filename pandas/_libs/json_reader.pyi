from typing import (
    Any,
    TypeAlias,
)

import numpy as np

# An array, or for strings the buffers of an Arrow large_string array:
# data, offsets, validity and the number of missing values
_Column: TypeAlias = np.ndarray | tuple[np.ndarray, np.ndarray, np.ndarray, int]

class Unsupported(Exception): ...

class Document:
    def __init__(self, text: str, precise_float: bool = ...) -> None: ...
    @property
    def is_array(self) -> bool: ...
    def to_python(self) -> Any: ...

def loads(text: str, precise_float: bool = ...) -> Any: ...
def parse_records(
    doc: Document, arrow_strings: bool
) -> tuple[list[str], list[_Column]]: ...
def parse_split(
    doc: Document, arrow_strings: bool
) -> tuple[list[Any], np.ndarray | None, list[_Column]]: ...
def parse_columns(
    doc: Document, arrow_strings: bool
) -> tuple[list[str], list[str], list[_Column]]: ...
