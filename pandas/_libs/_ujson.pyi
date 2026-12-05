from collections.abc import Callable
from typing import (
    Any,
    Literal,
    overload,
)

@overload
def ujson_dumps(
    obj: Any,
    ensure_ascii: bool = ...,
    double_precision: int | None = ...,
    encode_html_chars: bool = ...,
    orient: str = ...,
    date_unit: str = ...,
    iso_dates: bool = ...,
    default_handler: (
        Callable[[Any], str | float | bool | list[Any] | dict[Any, Any] | None] | None
    ) = ...,
    indent: int = ...,
    report_float_written: Literal[False] = ...,
) -> str: ...
@overload
def ujson_dumps(
    obj: Any,
    ensure_ascii: bool = ...,
    double_precision: int | None = ...,
    encode_html_chars: bool = ...,
    orient: str = ...,
    date_unit: str = ...,
    iso_dates: bool = ...,
    default_handler: (
        Callable[[Any], str | float | bool | list[Any] | dict[Any, Any] | None] | None
    ) = ...,
    indent: int = ...,
    *,
    report_float_written: Literal[True],
) -> tuple[str, bool]: ...
def ujson_loads(
    s: str,
    precise_float: bool = ...,
    numpy: bool = ...,
    dtype: None = ...,
    labelled: bool = ...,
) -> Any: ...
