"""
Functions for implementing 'astype' methods according to pandas conventions,
particularly ones that differ from numpy.
"""

from __future__ import annotations

import inspect
from typing import (
    TYPE_CHECKING,
    overload,
)
import warnings

import numpy as np

from pandas._libs import lib
from pandas._libs.tslibs import (
    OutOfBoundsDatetime,
    OutOfBoundsTimedelta,
    iNaT,
)
from pandas.errors import (
    IntCastingNaNError,
    Pandas4Warning,
)
from pandas.util._exceptions import find_stack_level

from pandas.core.dtypes.common import (
    is_object_dtype,
    is_string_dtype,
    pandas_dtype,
)
from pandas.core.dtypes.dtypes import (
    CategoricalDtype,
    DatetimeTZDtype,
    ExtensionDtype,
    IntervalDtype,
    NumpyEADtype,
    PeriodDtype,
)

if TYPE_CHECKING:
    from pandas._typing import (
        ArrayLike,
        Dtype,
        DtypeObj,
        IgnoreRaise,
    )

    from pandas.core.arrays import ExtensionArray


@overload
def _astype_nansafe(
    arr: np.ndarray, dtype: np.dtype, copy: bool = ..., skipna: bool = ...
) -> np.ndarray: ...


@overload
def _astype_nansafe(
    arr: np.ndarray, dtype: ExtensionDtype, copy: bool = ..., skipna: bool = ...
) -> ExtensionArray: ...


def _astype_nansafe(
    arr: np.ndarray, dtype: DtypeObj, copy: bool = True, skipna: bool = False
) -> ArrayLike:
    """
    Cast the elements of an array to a given dtype a nan-safe manner.

    Parameters
    ----------
    arr : ndarray
    dtype : np.dtype or ExtensionDtype
    copy : bool, default True
        If False, a view will be attempted but may fail, if
        e.g. the item sizes don't align.
    skipna: bool, default False
        Whether or not we should skip NaN when casting as a string-type.

    Raises
    ------
    ValueError
        The dtype was a datetime64/timedelta64 dtype, but it had no unit.
    OutOfBoundsDatetime or OutOfBoundsTimedelta
        The dtype was a datetime64/timedelta64 dtype and the float data fell
        outside the int64 domain.
    """

    # dispatch on extension dtype if needed
    if isinstance(dtype, ExtensionDtype):
        return dtype.construct_array_type()._from_sequence(arr, dtype=dtype, copy=copy)

    elif not isinstance(dtype, np.dtype):  # pragma: no cover
        raise ValueError("dtype must be np.dtype or ExtensionDtype")

    if arr.dtype.kind in "mM":
        from pandas.core.construction import ensure_wrapped_if_datetimelike

        wrapped = ensure_wrapped_if_datetimelike(arr)  # type: ignore[no-untyped-call]
        res = wrapped.astype(dtype, copy=copy)
        return np.asarray(res)

    if issubclass(dtype.type, str):
        shape = arr.shape
        if arr.ndim > 1:
            arr = arr.ravel()
        return lib.ensure_string_array(
            arr, skipna=skipna, convert_na_value=False
        ).reshape(shape)

    elif np.issubdtype(arr.dtype, np.floating) and dtype.kind in "iu":
        return astype_float_to_int_nansafe(arr, dtype, copy)

    elif arr.dtype == object:
        # let the datetimelike constructors do the element-wise conversion,
        #  so a numeric object array is read in the dtype's unit

        if lib.is_np_dtype(dtype, "M"):
            from pandas.core.arrays import DatetimeArray

            dta = DatetimeArray._from_sequence(arr, dtype=dtype)
            return dta._ndarray

        elif lib.is_np_dtype(dtype, "m"):
            from pandas.core.arrays import TimedeltaArray

            if arr.ndim == 2 and len(arr) > 1:
                # whether the unit applies depends on the values, so a neighbouring
                #  column in the same block must not change the answer
                return np.stack(
                    [
                        TimedeltaArray._from_sequence(col, dtype=dtype)._ndarray
                        for col in arr
                    ]
                )

            tda = TimedeltaArray._from_sequence(arr, dtype=dtype)
            return tda._ndarray

    if dtype.name in ("datetime64", "timedelta64"):
        msg = (
            f"The '{dtype.name}' dtype has no unit. Please pass in "
            f"'{dtype.name}[ns]' instead."
        )
        raise ValueError(msg)

    if np.issubdtype(arr.dtype, np.floating) and dtype.kind in "mM":
        raise_if_float_outside_int64(arr, dtype)

    if copy or object in (arr.dtype, dtype):
        # Explicit copy, or required since NumPy can't view from / to object.
        return arr.astype(dtype, copy=True)

    return arr.astype(dtype, copy=copy)


def astype_float_to_int_nansafe(
    values: np.ndarray, dtype: np.dtype, copy: bool
) -> np.ndarray:
    """
    astype with a check preventing converting NaN to a meaningless integer value.
    """
    if not np.isfinite(values).all():
        raise IntCastingNaNError(
            "Cannot convert non-finite values (NA or inf) to integer. "
            "Replace or remove non-finite values or cast to an integer type "
            "that supports these values (e.g. 'Int64')"
        )
    if dtype.kind == "u":
        # GH#45151
        if not (values >= 0).all():
            raise ValueError(f"Cannot losslessly cast from {values.dtype} to {dtype}")
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=RuntimeWarning)
        return values.astype(dtype, copy=copy)


def float_outside_int64(values: np.ndarray) -> np.ndarray:
    """
    Mask of floats that a narrowing to int64 would alias to NaT or saturate.
    """
    # NaN compares False both ways. float(iNaT) is admitted and round-trips
    #  to NaT, matching cast_from_unit_vectorized.
    return (values >= np.float64(2**63)) | (values < np.float64(iNaT))


def raise_if_float_outside_int64(
    values: np.ndarray, dtype: np.dtype, mask: np.ndarray | None = None
) -> None:
    """
    Reject floats that a cast to the given datetime64/timedelta64 dtype would
    alias to NaT or saturate to an in-bounds-looking value.

    Entries where ``mask`` is True are ignored.
    """
    unit, step = np.datetime_data(dtype)
    if step != 1 or unit == "generic":
        # unitless and multiplier dtypes are rejected regardless of the values
        #  (multiplier: GH#25611), so the saturated value never surfaces
        return
    oob = float_outside_int64(values)
    if mask is not None:
        oob &= ~mask
    if oob.any():
        bad = values[oob][0]
        err = OutOfBoundsDatetime if dtype.kind == "M" else OutOfBoundsTimedelta
        raise err(f"cannot convert input {bad} with the unit '{unit}'")


def astype_array(values: ArrayLike, dtype: DtypeObj, copy: bool = False) -> ArrayLike:
    """
    Cast array (ndarray or ExtensionArray) to the new dtype.

    Parameters
    ----------
    values : ndarray or ExtensionArray
    dtype : dtype object
    copy : bool, default False
        copy if indicated

    Returns
    -------
    ndarray or ExtensionArray
    """
    if values.dtype == dtype:
        if copy:
            return values.copy()
        return values

    if not isinstance(values, np.ndarray):
        # i.e. ExtensionArray
        values = values.astype(dtype, copy=copy)

    else:
        values = _astype_nansafe(values, dtype, copy=copy)

    # in pandas we don't store numpy str dtypes, so convert to object
    if isinstance(dtype, np.dtype) and issubclass(values.dtype.type, str):
        values = np.array(values, dtype=object)

    return values


def astype_array_safe(
    values: ArrayLike, dtype: Dtype, copy: bool = False, errors: IgnoreRaise = "raise"
) -> ArrayLike:
    """
    Cast array (ndarray or ExtensionArray) to the new dtype.

    This basically is the implementation for DataFrame/Series.astype and
    includes all custom logic for pandas (NaN-safety, converting str to object,
    not allowing )

    Parameters
    ----------
    values : ndarray or ExtensionArray
    dtype : str, dtype convertible
    copy : bool, default False
        copy if indicated
    errors : str, {'raise', 'ignore'}, default 'raise'
        - ``raise`` : allow exceptions to be raised
        - ``ignore`` : suppress exceptions. On error return original object

    Returns
    -------
    ndarray or ExtensionArray
    """
    errors_legal_values = ("raise", "ignore")

    if errors not in errors_legal_values:
        invalid_arg = (
            "Expected value of kwarg 'errors' to be one of "
            f"{list(errors_legal_values)}. Supplied value is '{errors}'"
        )
        raise ValueError(invalid_arg)

    if inspect.isclass(dtype) and issubclass(dtype, ExtensionDtype):
        msg = (
            f"Expected an instance of {dtype.__name__}, "
            "but got the class instead. Try instantiating 'dtype'."
        )
        raise TypeError(msg)

    dtype = pandas_dtype(dtype)
    if isinstance(dtype, NumpyEADtype):
        # Ensure we don't end up with a NumpyExtensionArray
        dtype = dtype.numpy_dtype

    if isinstance(dtype, np.dtype) and dtype.kind == "V" and values.dtype != dtype:
        # GH#49388 the Series and DataFrame constructors already reject this dtype
        warnings.warn(
            "astype to a compound (structured or void) dtype is deprecated and "
            "will raise in a future version.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )

    try:
        new_values = astype_array(values, dtype, copy=copy)
    except (ValueError, TypeError):
        # e.g. _astype_nansafe can fail on object-dtype of strings
        #  trying to convert to float
        if errors == "ignore":
            new_values = values
        else:
            raise

    return new_values


def astype_is_view(dtype: DtypeObj, new_dtype: DtypeObj) -> bool:
    """Checks if astype avoided copying the data.

    Parameters
    ----------
    dtype : Original dtype
    new_dtype : target dtype

    Returns
    -------
    True if new data is a view or not guaranteed to be a copy, False otherwise
    """
    if dtype.kind in "iufb" and dtype.kind == new_dtype.kind:
        # fastpath for numeric dtypes
        if hasattr(dtype, "itemsize") and hasattr(new_dtype, "itemsize"):
            return dtype.itemsize == new_dtype.itemsize

    if isinstance(dtype, np.dtype) and not isinstance(new_dtype, np.dtype):
        new_dtype, dtype = dtype, new_dtype

    if dtype == new_dtype:
        return True

    elif isinstance(dtype, np.dtype) and isinstance(new_dtype, np.dtype):
        # GH#63936: pandas realizes a numpy str ("<U") target as an object
        #  array via ensure_string_array, which views an object source.
        if is_object_dtype(dtype) and is_string_dtype(new_dtype):
            return True
        # Only equal numpy dtypes avoid a copy
        return False

    elif is_string_dtype(dtype) and is_string_dtype(new_dtype):
        from pandas.core.arrays.string_ import StringDtype

        if (
            isinstance(dtype, StringDtype)
            and dtype.storage == "pyarrow"
            and new_dtype == "object"
        ):
            # for conversion of pyarrow array to numpy object array -> always a copy
            return False
        # Potentially! a view when converting from object to string
        return True

    elif is_object_dtype(dtype) and new_dtype.kind == "O":
        # When the underlying array has dtype object, we don't have to make a copy
        return True

    elif dtype.kind in "mM" and new_dtype.kind in "mM":
        dtype = getattr(dtype, "numpy_dtype", dtype)
        new_dtype = getattr(new_dtype, "numpy_dtype", new_dtype)
        return getattr(dtype, "unit", None) == getattr(new_dtype, "unit", None)  # ty: ignore[unsound-return]

    elif new_dtype == object and isinstance(
        dtype, (DatetimeTZDtype, PeriodDtype, IntervalDtype)
    ):
        return False

    elif isinstance(dtype, CategoricalDtype) and not isinstance(
        new_dtype, CategoricalDtype
    ):
        return False

    numpy_dtype = getattr(dtype, "numpy_dtype", None)
    new_numpy_dtype = getattr(new_dtype, "numpy_dtype", None)

    if numpy_dtype is None and isinstance(dtype, np.dtype):
        numpy_dtype = dtype

    if new_numpy_dtype is None and isinstance(new_dtype, np.dtype):
        new_numpy_dtype = new_dtype

    if numpy_dtype is not None and new_numpy_dtype is not None:
        # if both have NumPy dtype or one of them is a numpy dtype
        # they are only a view when the numpy dtypes are equal, e.g.
        # int64 -> Int64 or int64[pyarrow]
        # int64 -> Int32 copies
        return numpy_dtype == new_numpy_dtype  # ty: ignore[unsound-return]

    # Assume this is a view since we don't know for sure if a copy was made
    return True


def block_cast_dtype(dtype: object) -> np.dtype | None:
    """
    Resolve a target dtype for casting several columns at once, if possible.

    Casting a 2D array to a numeric or bool numpy dtype gives the same result as
    casting each of its columns separately. Other targets, such as string,
    datetime or extension dtypes, can give a result that depends on each column's
    values, so they do not qualify.

    Parameters
    ----------
    dtype : object
        A target dtype as given by the user, e.g. ``"float32"``, ``np.int64`` or
        ``pd.CategoricalDtype()``.

    Returns
    -------
    np.dtype or None
        The resolved numpy dtype if it qualifies, otherwise None.
    """
    if isinstance(dtype, type) and issubclass(dtype, ExtensionDtype):
        # Can't resolve to a numpy dtype; avoid pandas_dtype warning below.
        return None
    try:
        resolved = pandas_dtype(dtype)
    except Exception:
        # Anything pandas_dtype can't resolve is not a numpy dtype.
        return None
    if not isinstance(resolved, np.dtype) or resolved.kind not in "biufc":
        return None
    return resolved
