"""
Templates for invalid operations.
"""

from __future__ import annotations

import datetime
import operator
from typing import (
    TYPE_CHECKING,
    Any,
    NoReturn,
)

import numpy as np

from pandas._libs import lib
from pandas._libs.missing import NAType
from pandas._libs.tslibs import (
    BaseOffset,
    Period,
)

from pandas.core.dtypes.dtypes import (
    ArrowDtype,
    CategoricalDtype,
    PeriodDtype,
)
from pandas.core.dtypes.generic import (
    ABCDataFrame,
    ABCExtensionArray,
    ABCIndex,
    ABCNumpyExtensionArray,
    ABCSeries,
)

if TYPE_CHECKING:
    from collections.abc import Callable

    from pandas._typing import (
        ArrayLike,
        Scalar,
        npt,
    )


_LOGICAL_UFUNCS = frozenset(
    {np.logical_and, np.logical_or, np.logical_xor, np.logical_not}
)

# Timestamp and NaT subclass datetime.date, Timedelta subclasses datetime.timedelta
_DATETIMELIKE_SCALARS = (
    datetime.date,
    datetime.time,
    datetime.timedelta,
    np.datetime64,
    np.timedelta64,
    Period,
    BaseOffset,
)

# a ufunc against one of these stays inside pandas: every _HANDLED_TYPES contains
#  np.ndarray, NA matches no ABC (see test_logical_ufunc_na_scalar_datetimelike),
#  and a pandas operand that one array does defer to re-enters this guard
_NON_DEFERRING = (
    np.ndarray,
    ABCDataFrame,
    ABCExtensionArray,
    # NumpyExtensionArray's _typ is not one of ABCExtensionArray's
    ABCNumpyExtensionArray,
    ABCIndex,
    ABCSeries,
    NAType,
)


def _defers_to(obj: object) -> bool:
    """
    Whether a ufunc operand is one pandas hands the operation off to.
    """
    array_ufunc = getattr(type(obj), "__array_ufunc__", None)
    return (
        array_ufunc is not None
        and array_ufunc is not np.ndarray.__array_ufunc__
        # issubclass, not isinstance: the ABCs read `_typ` off whatever they are
        #  handed, and a symbolic operand answers that with an expression that
        #  then has no truth value, see test_logical_ufunc_symbolic_operand
        and not issubclass(type(obj), _NON_DEFERRING)
    )


def invalid_comparison(
    left: ArrayLike,
    right: ArrayLike | list[Any] | range | Scalar | NAType,
    op: Callable[[Any, Any], bool],
) -> npt.NDArray[np.bool_]:
    """
    If a comparison has mismatched types and is not necessarily meaningful,
    follow python3 conventions by:

        - returning all-False for equality
        - returning all-True for inequality
        - raising TypeError otherwise

    Parameters
    ----------
    left : array-like
    right : scalar, array-like
    op : operator.{eq, ne, lt, le, gt}

    Raises
    ------
    TypeError : on inequality comparisons
    """
    if op is operator.eq:
        res_values = np.zeros(left.shape, dtype=bool)
    elif op is operator.ne:
        res_values = np.ones(left.shape, dtype=bool)
    else:
        typ = type(right).__name__
        raise TypeError(f"Invalid comparison between dtype={left.dtype} and {typ}")
    return res_values


def _is_datetimelike_array(obj: object) -> bool:
    if lib.is_scalar(obj):
        return False
    dtype = getattr(obj, "dtype", None)
    if dtype is None:
        return False
    return _is_datetimelike_dtype(dtype)


def _is_datetimelike_dtype(dtype: object) -> bool:
    kind = getattr(dtype, "kind", None)
    if not isinstance(kind, str) or kind in "biufc":
        # no numeric or bool dtype is datetimelike, and logical_op is hot.  A
        #  third-party dtype may have no kind at all, or one that is not a string,
        #  and must fall through rather than crash, see test_logical_op_third_party
        return False
    if isinstance(dtype, CategoricalDtype) and dtype.categories is not None:  # ty: ignore[redundant-condition-strict]
        # a Categorical hides its categories behind kind "O"
        return _is_datetimelike_dtype(dtype.categories.dtype)
    if isinstance(dtype, ArrowDtype):
        import pyarrow as pa

        pa_type = dtype.pyarrow_dtype
        if pa.types.is_dictionary(pa_type) or pa.types.is_run_end_encoded(pa_type):
            # the arrow spellings of the CategoricalDtype unwrap above
            pa_type = pa_type.value_type
        # kind is "O" for those two, for time32/time64 and for month_day_nano_interval
        return pa.types.is_temporal(pa_type)  # ty: ignore[unsound-return]
    # kind covers numpy M8/m8 and DatetimeTZDtype; PeriodDtype has kind "O" and needs
    #  naming.  Plain object dtype is excluded on purpose, see
    #  test_logical_op_object_dtype_still_truthy
    return kind in "mM" or isinstance(dtype, PeriodDtype)


def _operand_repr(obj: object) -> str:
    dtype = getattr(obj, "dtype", None)
    if dtype is None:
        return f"object of type {type(obj).__name__}"
    return f"dtype '{dtype}'"


def disallow_datetimelike_logical_op(
    left: ArrayLike, right: Any, op: Callable[[Any, Any], Any]
) -> None:
    """
    Raise TypeError if either operand of a logical op is a datetimelike array.

    Parameters
    ----------
    left : array-like
    right : array-like or scalar
    op : operator.{and_, or_, xor}
        Or one of the reversed variants from roperator.

    Raises
    ------
    TypeError : if either operand is a datetimelike array, including a categorical
        of one
    """
    # GH#68452 these have no truth value; casting them to bool would make every
    #  entry, NaT included, True
    if _is_datetimelike_array(left) or _is_datetimelike_array(right):
        raise TypeError(
            f"operation '{op.__name__}' not supported for "  # ty: ignore[missing-attribute]
            f"{_operand_repr(left)} with {_operand_repr(right)}"
        )


def disallow_datetimelike_logical_ufunc(
    ufunc: np.ufunc, inputs: tuple[Any, ...]
) -> None:
    """
    Raise TypeError if a logical ufunc is applied to datetimelike data.

    These are not in ``UFUNC_ALIASES`` -- they differ from ``&``/``|``/``^`` on
    integer data -- so they never reach :func:`disallow_datetimelike_logical_op`
    and need their own guard.  GH#68524

    Parameters
    ----------
    ufunc : numpy.ufunc
    inputs : tuple
        The ufunc's operands, which may include DataFrames.

    Raises
    ------
    TypeError : if any operand is datetimelike
    """
    if ufunc not in _LOGICAL_UFUNCS:
        return

    if any(_defers_to(obj) for obj in inputs):
        # pandas defers the whole op, so raising for any operand takes it away,
        #  see test_logical_ufunc_third_party_datetimelike
        return

    for obj in inputs:
        if isinstance(obj, ABCDataFrame):
            # a DataFrame has no dtype of its own, and with two inputs
            #  array_ufunc np.asarray()s it before any column-level guard runs.
            #  Scanned per block rather than per column: this runs on every
            #  logical ufunc call
            dtype = next(
                (
                    blk.dtype
                    for blk in obj._mgr.blocks
                    if _is_datetimelike_dtype(blk.dtype)
                ),
                None,
            )
            if dtype is None:
                continue
            descr = f"with dtype {dtype}"
        elif _is_datetimelike_array(obj):
            descr = f"with dtype {obj.dtype}"
        elif isinstance(obj, _DATETIMELIKE_SCALARS):
            # GH#68452 left scalar operands to the paths that already rejected
            #  them for &/|/^; no such path exists on the ufunc side
            descr = f"of type {type(obj).__name__}"
        else:
            continue
        raise TypeError(f"Object {descr} cannot perform the numpy op {ufunc.__name__}")


def make_invalid_op(name: str) -> Callable[..., NoReturn]:
    """
    Return a binary method that always raises a TypeError.

    Parameters
    ----------
    name : str

    Returns
    -------
    invalid_op : function
    """

    def invalid_op(self: object, other: object = None) -> NoReturn:
        typ = type(self).__name__
        raise TypeError(f"cannot perform {name} with this index type: {typ}")

    invalid_op.__name__ = name
    return invalid_op
