from collections.abc import Iterable
from typing import Any

from pandas._typing import ArrayLike

def read_table(
    texts: Iterable[str],
    orient: str,
    arrow_strings: bool,
    masked_ints: bool,
    is_series: bool = ...,
) -> tuple[Any, list[str] | None, ArrayLike | None, list[ArrayLike], int] | None: ...
def loads(text: str) -> Any: ...
