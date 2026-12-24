from __future__ import annotations

from datetime import (
    date,
    datetime,
    time,
)
from decimal import Decimal
import functools
from numbers import Rational
import operator
import re
import textwrap
from typing import (
    TYPE_CHECKING,
    Any,
    Literal,
    Self,
    cast,
    overload,
)
import warnings

import numpy as np

from pandas._config import is_nan_na

from pandas._libs import lib
from pandas._libs.missing import is_pdna_or_none
from pandas._libs.tslibs import (
    BaseOffset,
    Timedelta,
    Timestamp,
    timezones,
)
from pandas.compat import (
    HAS_PYARROW,
    PYARROW_MIN_VERSION,
    pa_version_under18p0,
    pa_version_under21p0,
    pa_version_under25p0,
)
from pandas.compat.numpy import function as nv
from pandas.errors import (
    OutOfBoundsDatetime,
    OutOfBoundsTimedelta,
    Pandas4Warning,
)
from pandas.errors.messages import (
    INVALID_SETITEM_VALUE,
    REDUCTION_MESSAGE,
)
from pandas.util._decorators import (
    cache_readonly,
    set_module,
)
from pandas.util._exceptions import find_stack_level
from pandas.util._validators import validate_min_count

from pandas.core.dtypes.cast import (
    can_hold_element,
    construct_1d_object_array_from_listlike,
    infer_dtype_from_scalar,
)
from pandas.core.dtypes.common import (
    is_array_like_deprecate_non_pandas,
    is_arrow_temporal_dtype,
    is_bool_dtype,
    is_float_dtype,
    is_integer,
    is_list_like,
    is_numeric_dtype,
    is_scalar,
    is_string_dtype,
    needs_i8_conversion,
    pandas_dtype,
)
from pandas.core.dtypes.dtypes import (
    ArrowDtype,
    BaseMaskedDtype,
    CategoricalDtype,
    DatetimeTZDtype,
)
from pandas.core.dtypes.generic import (
    ABCDataFrame,
    ABCIndex,
    ABCSeries,
)
from pandas.core.dtypes.missing import isna

from pandas.core import (
    algorithms as algos,
    arraylike,
    missing,
    nanops,
    ops,
    roperator,
)
from pandas.core.array_algos.quantile import quantile_with_mask
from pandas.core.arraylike import OpsMixin
from pandas.core.arrays._arrow_string_mixins import ArrowStringArrayMixin
from pandas.core.arrays._utils import (
    to_numpy_dtype_inference,
    warn_unitless_to_numpy_dtype,
)
from pandas.core.arrays.arrow.util import _arrow_dtype_mapping
from pandas.core.arrays.base import (
    ExtensionArray,
    ExtensionArrayNaResult,
)
from pandas.core.arrays.masked import BaseMaskedArray
from pandas.core.arrays.string_ import StringDtype
import pandas.core.common as com
from pandas.core.construction import extract_array
from pandas.core.indexers import (
    check_array_indexer,
    getitem_returns_view,
    unpack_tuple_and_ellipses,
    validate_indices,
)
from pandas.core.nanops import check_below_min_count
from pandas.core.sorting import get_group_index_sorter

from pandas.tseries.frequencies import to_offset

if HAS_PYARROW:
    import pyarrow as pa
    import pyarrow.compute as pc

    from pandas.compat.pyarrow import _safe_fill_null

    ARROW_CMP_FUNCS = {
        "eq": pc.equal,  # ty: ignore[missing-attribute]
        "ne": pc.not_equal,  # ty: ignore[missing-attribute]
        "lt": pc.less,  # ty: ignore[missing-attribute]
        "gt": pc.greater,  # ty: ignore[missing-attribute]
        "le": pc.less_equal,  # ty: ignore[missing-attribute]
        "ge": pc.greater_equal,  # ty: ignore[missing-attribute]
    }

    ARROW_LOGICAL_FUNCS = {
        "and_": pc.and_kleene,  # ty: ignore[missing-attribute]
        "rand_": lambda x, y: pc.and_kleene(y, x),  # ty: ignore[missing-attribute]
        "or_": pc.or_kleene,  # ty: ignore[missing-attribute]
        "ror_": lambda x, y: pc.or_kleene(y, x),  # ty: ignore[missing-attribute]
        "xor": pc.xor,  # ty: ignore[missing-attribute]
        "rxor": lambda x, y: pc.xor(y, x),  # ty: ignore[missing-attribute]
    }

    ARROW_BIT_WISE_FUNCS = {
        "and_": pc.bit_wise_and,  # ty: ignore[missing-attribute]
        "rand_": lambda x, y: pc.bit_wise_and(y, x),  # ty: ignore[missing-attribute]
        "or_": pc.bit_wise_or,  # ty: ignore[missing-attribute]
        "ror_": lambda x, y: pc.bit_wise_or(y, x),  # ty: ignore[missing-attribute]
        "xor": pc.bit_wise_xor,  # ty: ignore[missing-attribute]
        "rxor": lambda x, y: pc.bit_wise_xor(y, x),  # ty: ignore[missing-attribute]
    }

    def cast_for_truediv(
        arrow_array: pa.ChunkedArray, pa_object: pa.Array | pa.Scalar
    ) -> tuple[pa.ChunkedArray, pa.Array | pa.Scalar]:
        # Ensure int / int -> float mirroring Python/Numpy behavior
        # as pc.divide_checked(int, int) -> int
        if pa.types.is_integer(arrow_array.type) and pa.types.is_integer(
            pa_object.type
        ):
            # GH: 56645.
            # https://github.com/apache/arrow/issues/35563
            return pc.cast(arrow_array, pa.float64(), safe=False), pc.cast(
                pa_object, pa.float64(), safe=False
            )

        return arrow_array, pa_object

    def floordiv_compat(
        left: pa.ChunkedArray | pa.Array | pa.Scalar,
        right: pa.ChunkedArray | pa.Array | pa.Scalar,
    ) -> pa.ChunkedArray:
        # TODO: Replace with pyarrow floordiv kernel.
        # https://github.com/apache/arrow/issues/39386
        if pa.types.is_integer(left.type) and pa.types.is_integer(right.type):
            divided = pc.divide_checked(left, right)  # ty: ignore[missing-attribute]
            if pa.types.is_signed_integer(divided.type):
                # GH 56676
                has_remainder = pc.not_equal(pc.multiply(divided, right), left)  # ty: ignore[missing-attribute]
                has_one_negative_operand = pc.less(  # ty: ignore[missing-attribute]
                    pc.bit_wise_xor(left, right),  # ty: ignore[missing-attribute]
                    pa.scalar(0, type=divided.type),
                )
                result = pc.if_else(  # ty: ignore[missing-attribute]
                    pc.and_(  # ty: ignore[missing-attribute]
                        has_remainder,
                        has_one_negative_operand,
                    ),
                    # GH: 55561
                    pc.subtract(divided, pa.scalar(1, type=divided.type)),  # ty: ignore[missing-attribute]
                    divided,
                )
            else:
                result = divided
            result = result.cast(left.type)
        else:
            divided = pc.divide(left, right)  # ty: ignore[missing-attribute]
            result = pc.floor(divided)  # ty: ignore[missing-attribute]
        return result

    # Conversion factors for duration units to various time components.
    # Maps component -> {unit: divisor} to extract that component from the unit.
    # Units coarser than a component are absent (e.g. "s" is missing from
    # "millisecond"), in which case that component is always 0.
    _DURATION_DIVISORS: dict[str, dict[str, int]] = {
        "day": {
            "s": 86400,
            "ms": 86_400_000,
            "us": 86_400_000_000,
            "ns": 86_400_000_000_000,
        },
        "hour": {
            "s": 3600,
            "ms": 3_600_000,
            "us": 3_600_000_000,
            "ns": 3_600_000_000_000,
        },
        "minute": {"s": 60, "ms": 60_000, "us": 60_000_000, "ns": 60_000_000_000},
        "second": {"s": 1, "ms": 1_000, "us": 1_000_000, "ns": 1_000_000_000},
        "millisecond": {"ms": 1, "us": 1_000, "ns": 1_000_000},
        "microsecond": {"us": 1, "ns": 1_000},
        "nanosecond": {"ns": 1},
    }

    def floor_div_int64(
        arr: pa.Array | pa.ChunkedArray, divisor: int
    ) -> pa.Array | pa.ChunkedArray:
        """
        Floor division for an int64 (chunked) array, handling negatives correctly.

        PyArrow's ``pc.divide`` truncates toward zero, but we need floor division
        (toward negative infinity) to match pandas behavior for negative durations.
        Uses a fast path for all-non-negative arrays (the common case).
        """
        min_scalar = pc.min(arr)  # ty: ignore[missing-attribute]
        if not min_scalar.is_valid or min_scalar.as_py() >= 0:
            # Fast path: truncation equals floor when all values are non-negative
            return pc.divide(arr, divisor)  # ty: ignore[missing-attribute]
        # Truncated division (toward zero) and remainder with the dividend's sign
        trunc_div = pc.divide(arr, divisor)  # ty: ignore[missing-attribute]
        remainder = pc.subtract(arr, pc.multiply(trunc_div, divisor))  # ty: ignore[missing-attribute]
        # floor(a/b) = trunc(a/b) - 1 when a < 0 and remainder != 0
        needs_adjustment = pc.and_(pc.less(arr, 0), pc.not_equal(remainder, 0))  # ty: ignore[missing-attribute]
        return pc.subtract(trunc_div, pc.if_else(needs_adjustment, 1, 0))  # ty: ignore[missing-attribute]

    def mod_int(
        arr: pa.Array | pa.ChunkedArray, modulo: int
    ) -> pa.Array | pa.ChunkedArray:
        """
        Compute ``arr % modulo`` for a non-negative int (chunked) array.

        PyArrow lacks a modulo kernel, so emulate it with divide/multiply/subtract.
        TODO: revisit once Arrow has a modulo kernel.
        """
        quotient = pc.divide(arr, modulo)  # ty: ignore[missing-attribute]
        return pc.subtract(arr, pc.multiply(quotient, modulo))  # ty: ignore[missing-attribute]

    ARROW_ARITHMETIC_FUNCS = {
        "add": pc.add_checked,  # ty: ignore[missing-attribute]
        "radd": lambda x, y: pc.add_checked(y, x),  # ty: ignore[missing-attribute]
        "sub": pc.subtract_checked,  # ty: ignore[missing-attribute]
        "rsub": lambda x, y: pc.subtract_checked(y, x),  # ty: ignore[missing-attribute]
        "mul": pc.multiply_checked,  # ty: ignore[missing-attribute]
        "rmul": lambda x, y: pc.multiply_checked(y, x),  # ty: ignore[missing-attribute]
        "truediv": lambda x, y: pc.divide(*cast_for_truediv(x, y)),  # ty: ignore[missing-attribute]
        "rtruediv": lambda x, y: pc.divide(*cast_for_truediv(y, x)),  # ty: ignore[missing-attribute]
        "floordiv": lambda x, y: floordiv_compat(x, y),
        "rfloordiv": lambda x, y: floordiv_compat(y, x),
        "mod": NotImplemented,
        "rmod": NotImplemented,
        "divmod": NotImplemented,
        "rdivmod": NotImplemented,
        "pow": pc.power_checked,  # ty: ignore[missing-attribute]
        "rpow": lambda x, y: pc.power_checked(y, x),  # ty: ignore[missing-attribute]
    }

if TYPE_CHECKING:
    from collections.abc import (
        Callable,
        Hashable,
        Sequence,
    )

    from pandas._libs.missing import NAType
    from pandas._typing import (
        ArrayLike,
        AxisInt,
        Dtype,
        DtypeObj,
        FillnaOptions,
        InterpolateOptions,
        Iterator,
        NpDtype,
        NumpySorter,
        NumpyValueArrayLike,
        PositionalIndexer,
        RankMethod,
        RankNaOption,
        Scalar,
        SortKind,
        TakeIndexer,
        TimeAmbiguous,
        TimeNonexistent,
        npt,
    )

    from pandas.core.dtypes.dtypes import ExtensionDtype

    from pandas import Series
    from pandas.core.arrays.datetimes import DatetimeArray
    from pandas.core.arrays.timedeltas import TimedeltaArray


def to_pyarrow_type(
    dtype: ArrowDtype | pa.DataType | Dtype | None,
) -> pa.DataType | None:
    """
    Convert dtype to a pyarrow type instance.
    """
    if isinstance(dtype, ArrowDtype):
        return dtype.pyarrow_dtype
    elif isinstance(dtype, pa.DataType):
        return dtype
    elif isinstance(dtype, DatetimeTZDtype):
        return pa.timestamp(dtype.unit, dtype.tz)
    elif dtype:
        try:
            # Accepts python types too
            # Doesn't handle all numpy types
            return pa.from_numpy_dtype(dtype)
        except pa.ArrowNotImplementedError:
            pass
    return None


# pyarrow reads these as a sequence of characters or byte values when boxing
#  into a nested type, e.g. b"z" -> [122] for list<int64>
_STR_LIKE = (str, bytes)


def _is_nested_storage(pa_type: pa.DataType) -> bool:
    """
    Whether this is a list, struct, map or union type, or an extension type
    stored as one.
    """
    if isinstance(pa_type, pa.BaseExtensionType):
        pa_type = pa_type.storage_type
    return pa.types.is_nested(pa_type)  # ty: ignore[unsound-return]


def _is_varbinary_type(pa_type: pa.DataType) -> bool:
    """
    Whether this is one of string, large_string, binary and large_binary.

    pc.if_else misreads a non-zero offset for exactly these four, silently
    truncating values (GH#64320, https://github.com/apache/arrow/issues/49410).
    Other offset-carrying layouts such as list and map are unaffected.
    """
    return (
        pa.types.is_string(pa_type)
        or pa.types.is_large_string(pa_type)
        or pa.types.is_binary(pa_type)
        or pa.types.is_large_binary(pa_type)  # ty: ignore[unsound-return]
    )


def _is_temporal_pa_type(pa_type: pa.DataType) -> bool | None:
    """
    Whether `pa_type` is temporal, or None if it does not settle that.
    """
    if pa.types.is_dictionary(pa_type):
        return _is_temporal_pa_type(pa_type.value_type)
    if pa.types.is_temporal(pa_type):
        return True
    if (
        pa.types.is_integer(pa_type)
        or pa.types.is_floating(pa_type)
        or pa.types.is_boolean(pa_type)
        or pa.types.is_decimal(pa_type)
    ):
        return False
    # a string can parse to a timestamp, and nothing else here rules either way
    return None


def _is_temporal_dtype(dtype: DtypeObj) -> bool | None:
    """
    Whether `dtype` is temporal, or None if it does not settle that.
    """
    if isinstance(dtype, ArrowDtype):
        return _is_temporal_pa_type(dtype.pyarrow_dtype)
    if isinstance(dtype, CategoricalDtype):
        return _is_temporal_dtype(dtype.categories.dtype)
    if dtype.kind in "mM" or needs_i8_conversion(dtype):
        # kind catches wrappers such as SparseDtype("M8[ns]"); needs_i8_conversion
        #  catches PeriodDtype, whose kind is "O"
        return True
    if dtype.kind in "iufbc":
        return False
    # Anything unrecognized has to land here: a wrong False would reject a
    #  valid assignment, see test_setitem_temporal_still_accepted
    return None


def _is_all_na(value) -> bool:
    """
    Whether every entry of `value` is NA.
    """
    if isinstance(value, (pa.Array, pa.ChunkedArray)):
        # pyarrow keeps NaN distinct from null, so a float NaN built as an arrow
        #  value is a value here, unlike the numpy spelling below
        return value.null_count == len(value)  # ty: ignore[unsound-return]
    return bool(np.asarray(isna(value)).all())


def _is_temporal_value(value) -> bool | None:
    """
    Whether `value` is temporal, or None if its type does not settle that.

    pyarrow converts a temporal value into an integer array without complaint
    (`pa.array(dta, type=pa.int64())` succeeds), so a setitem has to reject the
    reinterpretation before handing the value to `_box_pa` (GH#68419).
    """
    if is_scalar(value) and isna(value):
        # NA of any flavor is settable into any dtype; a NaT scalar carries
        #  an M8/m8 dtype, so this has to come before the dtype lookup
        return None
    if type(value) in (int, float, bool):
        # the common scalar setitem: skips infer_dtype_from_scalar (~10%), and
        #  settles an int too wide for any integer dtype, which it maps to object
        return False

    value = extract_array(value, extract_numpy=True)
    if isinstance(value, pa.Scalar):
        # a typed null scalar is just "assign NA"; isna() does not recognize
        #  pa.Scalar, so the guard above does not catch it
        return None if not value.is_valid else _is_temporal_pa_type(value.type)
    if isinstance(value, (pa.Array, pa.ChunkedArray)):
        return _is_temporal_pa_type(value.type)

    dtype = getattr(value, "dtype", None)
    if dtype is None:
        if is_list_like(value):
            return None
        if isinstance(value, (date, time)):
            # infer_dtype_from_scalar maps both to object, which would leave the
            #  scalar disagreeing with the date32/time64 array forms
            return True
        if isinstance(value, Decimal):
            # object again, this time disagreeing with the decimal128 array form
            return False
        dtype = infer_dtype_from_scalar(value)[0]
    return _is_temporal_dtype(dtype)


def _boxing_may_borrow_memory(pa_type: pa.DataType) -> bool:
    """
    Whether ``pa.array`` on this type can return a view on caller-owned memory.

    Zero-copy over numpy/masked arrays for fixed-width layouts; character
    layouts always repack, so copying those would cost a full copy of the
    character data for no safety gain. Nested types may have a zero-copy child.
    """
    return not (
        _is_varbinary_type(pa_type)
        or pa.types.is_string_view(pa_type)
        or pa.types.is_binary_view(pa_type)
    )


def _copy_pyarrow_buffers(
    pa_array: pa.Array | pa.ChunkedArray,
) -> pa.Array | pa.ChunkedArray:
    """
    Return an equal array that owns its buffers (GH#67990).

    ``pa.concat_arrays`` reuses the ``dictionary`` child rather than copying it,
    so dictionary types are rebuilt from copies of both halves. It likewise
    reuses the data buffers of view types, so those round-trip through a cast
    first, and nested types holding either are copied again with ``copy_to``
    (both pyarrow >= 18 only).
    """
    if isinstance(pa_array, pa.ChunkedArray):
        return pa.chunked_array(
            [_copy_pyarrow_buffers(chunk) for chunk in pa_array.chunks],
            type=pa_array.type,
        )
    if isinstance(pa_array, pa.ExtensionArray):
        return pa.ExtensionArray.from_storage(
            pa_array.type,
            _copy_pyarrow_buffers(pa_array.storage),
        )
    if pa.types.is_dictionary(pa_array.type):
        return pa.DictionaryArray.from_arrays(
            _copy_pyarrow_buffers(pa_array.indices),
            _copy_pyarrow_buffers(pa_array.dictionary),
            ordered=pa_array.type.ordered,
        )
    if not pa_version_under18p0:
        if pa.types.is_string_view(pa_array.type):
            pa_array = pa_array.cast(pa.large_string()).cast(pa_array.type)
        elif pa.types.is_binary_view(pa_array.type):
            pa_array = pa_array.cast(pa.large_binary()).cast(pa_array.type)
        elif _has_dictionary_or_view_child(pa_array.type):
            return pa.concat_arrays([pa_array]).copy_to(pa.default_cpu_memory_manager())
    return pa.concat_arrays([pa_array])


def _has_dictionary_or_view_child(pa_type: pa.DataType) -> bool:
    """
    Whether any child type (or its extension storage), at any depth, is a dictionary
    or view type.
    """
    for i in range(pa_type.num_fields):
        child = pa_type.field(i).type
        if isinstance(child, pa.BaseExtensionType):
            child = child.storage_type
        if (
            pa.types.is_dictionary(child)
            or pa.types.is_string_view(child)
            or pa.types.is_binary_view(child)
            or _has_dictionary_or_view_child(child)
        ):
            return True
    return False


def _unwrap_storage_type(pa_type: pa.DataType) -> pa.DataType:
    """
    The storage type of an extension type, and the value type of a run-end-encoded
    type; any other type unchanged.
    """
    if isinstance(pa_type, pa.BaseExtensionType):
        pa_type = pa_type.storage_type
    if pa.types.is_run_end_encoded(pa_type):
        pa_type = pa_type.value_type
    return pa_type


@set_module("pandas.arrays")
class ArrowExtensionArray(
    OpsMixin,
    ExtensionArrayNaResult,
    ArrowStringArrayMixin,
):
    """
    Pandas ExtensionArray backed by a PyArrow ChunkedArray.

    .. warning::

       ArrowExtensionArray is considered experimental. The implementation and
       parts of the API may change without warning.

    Parameters
    ----------
    values : pyarrow.Array or pyarrow.ChunkedArray
        The input data to initialize the ArrowExtensionArray.

    Attributes
    ----------
    None

    Methods
    -------
    None

    Returns
    -------
    ArrowExtensionArray

    See Also
    --------
    array : Create a Pandas array with a specified dtype.
    DataFrame.to_feather : Write a DataFrame to the binary Feather format.
    read_feather : Load a feather-format object from the file path.

    Notes
    -----
    Most methods are implemented using `pyarrow compute functions. <https://arrow.apache.org/docs/python/api/compute.html>`__
    Some methods may either raise an exception or raise a ``PerformanceWarning`` if an
    associated compute function is not available based on the installed version of PyArrow.

    Please install the latest version of PyArrow to enable the best functionality and avoid
    potential bugs in prior versions of PyArrow.

    Examples
    --------
    Create an ArrowExtensionArray with :func:`pandas.array`:

    >>> pd.array([1, 1, None], dtype="int64[pyarrow]")
    <ArrowExtensionArray>
    [1, 1, <NA>]
    Length: 3, dtype: int64[pyarrow]
    """  # noqa: E501 (http link too long)

    _pa_array: pa.ChunkedArray
    _dtype: ArrowDtype
    # results from calls to methods decorated with cache_readonly get added here
    _cache: dict[str, pa.ChunkedArray]

    def __init__(self, values: pa.Array | pa.ChunkedArray) -> None:
        if not HAS_PYARROW:
            msg = (
                f"pyarrow>={PYARROW_MIN_VERSION} is required for PyArrow "
                "backed ArrowExtensionArray."
            )
            raise ImportError(msg)
        if isinstance(values, pa.Array):
            self._pa_array = pa.chunked_array([values])
        elif isinstance(values, pa.ChunkedArray):
            self._pa_array = values
        else:
            raise ValueError(
                f"Unsupported type '{type(values)}' for ArrowExtensionArray"
            )
        self._dtype = ArrowDtype(self._pa_array.type)
        self._cache = {}

    @classmethod
    def _from_sequence(
        cls, scalars, *, dtype: Dtype | None = None, copy: bool = False
    ) -> Self:
        """
        Construct a new ExtensionArray from a sequence of scalars.
        """
        pa_type = to_pyarrow_type(dtype)
        pa_array = cls._box_pa_array(scalars, pa_type=pa_type, copy=copy)
        arr = cls(pa_array)
        return arr

    @classmethod
    def _from_sequence_of_strings(
        cls, strings, *, dtype: ExtensionDtype, copy: bool = False
    ) -> Self:
        """
        Construct a new ExtensionArray from a sequence of strings.
        """
        if isinstance(strings, cls):
            strings = strings._pa_array

        is_pa_array = isinstance(strings, (pa.Array, pa.ChunkedArray))

        pa_type = to_pyarrow_type(dtype)
        if (
            pa_type is None
            or pa.types.is_binary(pa_type)
            or pa.types.is_string(pa_type)
            or pa.types.is_large_string(pa_type)
        ):
            # pa_type is None: Let pa.array infer
            # pa_type is string/binary: scalars already correct type
            scalars = strings
        elif pa.types.is_timestamp(pa_type):
            from pandas.core.tools.datetimes import to_datetime

            scalars = to_datetime(strings, errors="raise")
        elif pa.types.is_date(pa_type):
            from pandas.core.tools.datetimes import to_datetime

            scalars = to_datetime(strings, errors="raise").date
            scalars = pa.array(scalars, type=pa_type, mask=isna(strings))
        elif pa.types.is_duration(pa_type):
            from pandas.core.tools.timedeltas import to_timedelta

            scalars = to_timedelta(strings, errors="raise")

            if pa_type.unit != "ns":
                # GH51175: test_from_sequence_of_strings_pa_array
                # attempt to parse as int64 reflecting pyarrow's
                # duration to string casting behavior
                mask = isna(scalars)
                if not is_pa_array:
                    strings = pa.array(strings, type=pa.string(), mask=mask)
                if _is_varbinary_type(strings.type):
                    # GH#64320: replace_with_mask rather than if_else, which
                    # truncates values read through a non-zero offset. Only for
                    # the affected types; replace_with_mask has no kernel for
                    # several of the others and falls back to a lossy numpy path
                    strings = cls._replace_with_mask(
                        strings, mask, pa.scalar(None, type=strings.type)
                    )
                else:
                    strings = pc.if_else(mask, None, strings)  # ty: ignore[missing-attribute]
                try:
                    scalars = strings.cast(pa.int64())
                except pa.ArrowInvalid:
                    pass
        elif pa.types.is_time(pa_type):
            from pandas.core.tools.times import to_time

            # "coerce" to allow "null times" (None) to not raise
            scalars = to_time(strings, errors="coerce")
        elif pa.types.is_boolean(pa_type):
            # pyarrow string->bool casting is case-insensitive:
            #   "true" or "1" -> True
            #   "false" or "0" -> False
            # Note: BooleanArray was previously used to parse these strings
            #   and allows "1.0" and "0.0". Pyarrow casting does not support
            #   this, but we allow it here.
            if is_pa_array:
                scalars = strings
            else:
                scalars = pa.array(strings, type=pa.string(), mask=isna(strings))
            scalars = pc.if_else(pc.equal(scalars, "1.0"), "1", scalars)  # ty: ignore[missing-attribute]
            scalars = pc.if_else(pc.equal(scalars, "0.0"), "0", scalars)  # ty: ignore[missing-attribute]
            scalars = scalars.cast(pa.bool_())
        elif pa.types.is_decimal(pa_type):
            # cast the strings directly: going through float64 via to_numeric
            #  loses precision
            if not is_pa_array:
                # pa.array refuses a mask with objects implementing __arrow_array__
                strings = np.asarray(strings, dtype=object)
                strings = pa.array(strings, type=pa.string(), mask=isna(strings))
            elif not (
                pa.types.is_string(strings.type)
                or pa.types.is_large_string(strings.type)
            ):
                # utf8_trim_whitespace has no kernel for e.g. string_view or binary
                strings = strings.cast(pa.string())
            # to_numeric strips whitespace but pyarrow's cast does not
            scalars = pc.utf8_trim_whitespace(strings).cast(pa_type)  # ty: ignore[missing-attribute]
        elif pa.types.is_integer(pa_type) or pa.types.is_floating(pa_type):
            from pandas.core.tools.numeric import to_numeric

            if is_pa_array:
                # to_numeric only to reject spellings pyarrow's cast accepts
                #  but we do not, e.g. "0x1F"
                to_numeric(strings, errors="raise")
                scalars = strings.cast(pa_type)
            else:
                if pa.types.is_integer(pa_type):
                    # GH#56135: the default backend widens to float64 as soon
                    #  as an NA is present, rounding integers above 2**53
                    scalars = extract_array(
                        to_numeric(
                            strings, errors="raise", dtype_backend="numpy_nullable"
                        ),
                        extract_numpy=True,
                    )
                    if not isinstance(scalars, BaseMaskedArray):
                        # the nullable backend returns object outside int64,
                        #  and outside uint64 it also drops the NAs
                        scalars = to_numeric(strings, errors="raise")
                else:
                    scalars = to_numeric(strings, errors="raise")

                mask = isna(strings)
                # GH#66834: to_numeric coerces "" to NaN instead of raising
                if (isna(scalars) & ~mask).any():
                    raise ValueError(f"could not convert string to {pa_type}: ''")
                if isinstance(scalars, BaseMaskedArray):
                    # the check above leaves scalars._mask a subset of mask
                    scalars = scalars._data
                scalars = pa.array(scalars, mask=mask, type=pa_type)

        else:
            raise NotImplementedError(
                f"Converting strings to {pa_type} is not implemented."
            )
        return cls._from_sequence(scalars, dtype=pa_type, copy=copy)

    def _from_pyarrow_array(self, pa_array):
        """
        Construct from a pyarrow Array/ChunkedArray result of an operation.

        Avoids full __init__ overhead by reusing the dtype when the pyarrow
        type is unchanged.
        """
        assert isinstance(pa_array, (pa.Array, pa.ChunkedArray))
        obj = type(self).__new__(type(self))
        if isinstance(pa_array, pa.Array):
            pa_array = pa.chunked_array([pa_array])
        obj._pa_array = pa_array
        pa_type = pa_array.type
        obj._dtype = (
            self._dtype if pa_type == self._dtype.pyarrow_dtype else ArrowDtype(pa_type)
        )
        obj._cache = {}
        return obj

    def _cast_pointwise_result(self, values) -> ArrayLike:
        if len(values) == 0:
            # Retain our dtype
            return self[:0].copy()  # ty: ignore[missing-union-attribute]

        try:
            if self.dtype.kind in "iufc" and not is_nan_na():
                values = np.asarray(values, dtype=object)
                mask = is_pdna_or_none(values)
                arr = pa.array(values, mask=mask)
            elif hasattr(values, "__arrow_array__"):
                arr = values.__arrow_array__()
            elif hasattr(values, "_ndarray"):
                # DatetimeArray, TimedeltaArray: pass underlying ndarray
                # to avoid pyarrow calling Series.values (which is deprecated
                # for tz-aware datetimes)
                arr = pa.array(values._ndarray, from_pandas=True)
                if hasattr(values.dtype, "tz") and values.dtype.tz is not None:
                    arr = arr.cast(
                        pa.timestamp(values.dtype.unit, tz=str(values.dtype.tz))
                    )
            else:
                arr = pa.array(values, from_pandas=True)
        except (ValueError, TypeError, OverflowError):
            # e.g. test_by_column_values_with_same_starting_value with nested
            #  values, one entry of which is an ArrowStringArray
            #  or test_agg_lambda_complex128_dtype_conversion for complex values
            #  or OverflowError for e.g. 2**70, GH#70233
            values = np.asarray(values, dtype=object)
            return lib.maybe_convert_objects(values, convert_non_numeric=True)

        if pa.types.is_null(arr.type):
            if lib.infer_dtype(values) == "decimal":
                # GH#62522; the specific decimal precision here is arbitrary
                arr = arr.cast(pa.decimal128(1))
        if pa.types.is_duration(arr.type):
            # workaround for https://github.com/apache/arrow/issues/40620
            result = ArrowExtensionArray._from_sequence(values)
            if pa.types.is_duration(self._pa_array.type):
                result = result.astype(self.dtype)  # type: ignore[assignment]
            elif pa.types.is_timestamp(self._pa_array.type):
                # Try to retain original unit
                new_dtype = ArrowDtype(pa.duration(self._pa_array.type.unit))
                try:
                    result = result.astype(new_dtype)  # type: ignore[assignment]
                except ValueError:
                    pass
            elif pa.types.is_date64(self._pa_array.type):
                # Try to match unit we get on non-pointwise op
                dtype = ArrowDtype(pa.duration("ms"))
                result = result.astype(dtype)  # type: ignore[assignment]
            elif pa.types.is_date(self._pa_array.type):
                # Try to match unit we get on non-pointwise op
                dtype = ArrowDtype(pa.duration("s"))
                result = result.astype(dtype)  # type: ignore[assignment]
            return result

        elif pa.types.is_timestamp(arr.type) and pa.types.is_timestamp(
            self._pa_array.type
        ):
            if arr.type.tz == self._pa_array.type.tz:
                try:
                    arr = arr.cast(self._pa_array.type)
                except pa.lib.ArrowInvalid:
                    # GH#62523 a finer-resolution result can't be cast down to
                    #  the original coarser unit without losing data; keep the
                    #  inferred unit rather than raising
                    pass

        elif pa.types.is_date(arr.type) and pa.types.is_date(self._pa_array.type):
            arr = arr.cast(self._pa_array.type)
        elif pa.types.is_time(arr.type) and pa.types.is_time(self._pa_array.type):
            try:
                arr = arr.cast(self._pa_array.type)
            except pa.lib.ArrowInvalid:
                # GH#62523 as above for the timestamp branch
                pass
        elif pa.types.is_decimal(arr.type) and pa.types.is_decimal(self._pa_array.type):
            try:
                arr = arr.cast(self._pa_array.type)
            except pa.lib.ArrowInvalid:
                # GH#62523 rescaling to the original decimal type would lose
                #  data; keep the inferred precision/scale rather than raising
                pass
        elif pa.types.is_integer(arr.type) and pa.types.is_integer(self._pa_array.type):
            try:
                arr = arr.cast(self._pa_array.type)
            except pa.lib.ArrowInvalid:
                # e.g. test_combine_add if we can't cast
                pass
        elif pa.types.is_floating(arr.type) and pa.types.is_floating(
            self._pa_array.type
        ):
            try:
                arr = arr.cast(self._pa_array.type)
            except pa.lib.ArrowInvalid:
                # e.g. test_combine_add if we can't cast
                pass

        return self._from_pyarrow_array(arr)

    @classmethod
    def _box_pa(
        cls, value, pa_type: pa.DataType | None = None
    ) -> pa.Array | pa.ChunkedArray | pa.Scalar:
        """
        Box value into a pyarrow Array, ChunkedArray or Scalar.

        Parameters
        ----------
        value : any
        pa_type : pa.DataType | None

        Returns
        -------
        pa.Array or pa.ChunkedArray or pa.Scalar
        """
        if isinstance(value, pa.Scalar) or not is_list_like(value):
            return cls._box_pa_scalar(value, pa_type)
        return cls._box_pa_array(value, pa_type)

    @classmethod
    def _box_pa_scalar(cls, value, pa_type: pa.DataType | None = None) -> pa.Scalar:
        """
        Box value into a pyarrow Scalar.

        Parameters
        ----------
        value : any
        pa_type : pa.DataType | None

        Returns
        -------
        pa.Scalar
        """
        if isinstance(value, pa.Scalar):
            pa_scalar = value
        elif isna(value) and not (lib.is_float(value) and not is_nan_na()):
            pa_scalar = pa.scalar(None, type=pa_type)
        else:
            if (
                pa_type is not None
                and isinstance(value, _STR_LIKE)
                and _is_nested_storage(pa_type)
            ):
                # ArrowTypeError so the callers that normalize it report this
                #  like any other rejected value
                raise pa.ArrowTypeError(
                    f"Cannot store a {type(value).__name__} in {pa_type}"
                )
            if (
                pa_type is not None
                and pa.types.is_timestamp(pa_type)
                and isinstance(value, datetime)
                and (value.tzinfo is None) != (pa_type.tz is None)
            ):
                # a Timestamp and a plain datetime both store their UTC epoch
                #  under pa_type, so a mismatch names a different instant
                #  (GH#69029). ArrowTypeError so the callers that normalize it
                #  report this like any other rejected value
                raise pa.ArrowTypeError(
                    "Cannot mix tz-aware and tz-naive datetime-like values"
                )

            # Workaround https://github.com/apache/arrow/issues/37291. Only a
            #  duration or timestamp target reconciles units here; anything else
            #  is pa.scalar's to accept or reject (GH#68419)
            if isinstance(value, Timedelta) and (
                pa_type is None or pa.types.is_duration(pa_type)
            ):
                if pa_type is None:
                    pa_type = pa.duration(value.unit)
                elif value.unit != pa_type.unit:
                    value = value.as_unit(pa_type.unit)
                value = value._value
            elif isinstance(value, Timestamp) and (
                pa_type is None or pa.types.is_timestamp(pa_type)
            ):
                if pa_type is None:
                    pa_type = pa.timestamp(value.unit, tz=value.tz)
                elif value.unit != pa_type.unit:
                    value = value.as_unit(pa_type.unit)
                value = value._value

            pa_scalar = pa.scalar(value, type=pa_type)

        if pa_type is not None and pa_scalar.type != pa_type:
            if (
                pa_scalar.is_valid
                and pa.types.is_timestamp(pa_scalar.type)
                and pa.types.is_timestamp(pa_type)
                and (pa_scalar.type.tz is None) != (pa_type.tz is None)
            ):
                # the cast keeps the UTC epoch, so it would name a different
                #  instant; a pa.Scalar value reaches the boundary only here
                #  (GH#69029)
                raise pa.ArrowTypeError(
                    "Cannot mix tz-aware and tz-naive datetime-like values"
                )
            pa_scalar = pa_scalar.cast(pa_type)

        return pa_scalar

    @classmethod
    def _box_pa_array(
        cls, value, pa_type: pa.DataType | None = None, copy: bool = False
    ) -> pa.Array | pa.ChunkedArray:
        """
        Box value into a pyarrow Array or ChunkedArray.

        Parameters
        ----------
        value : Sequence
        pa_type : pa.DataType | None

        Returns
        -------
        pa.Array or pa.ChunkedArray
        """
        value = extract_array(value, extract_numpy=True)
        if isinstance(value, cls):
            pa_array = value._pa_array
        elif isinstance(value, (pa.Array, pa.ChunkedArray)):
            pa_array = value
        elif isinstance(value, BaseMaskedArray):
            # GH 52625
            if copy:
                value = value.copy()
            pa_array = value.__arrow_array__()

        elif hasattr(value, "__arrow_array__"):
            # e.g. StringArray
            if copy:
                value = value.copy()
            pa_array = value.__arrow_array__()

        else:
            if (
                isinstance(value, np.ndarray)
                and pa_type is not None
                and (
                    pa.types.is_large_binary(pa_type)
                    or pa.types.is_large_string(pa_type)
                )
            ):
                # See https://github.com/apache/arrow/issues/35289
                value = np.asarray(value, dtype=object)
            elif copy and is_array_like_deprecate_non_pandas(value):
                # pa array should not get updated when numpy array is updated
                value = value.copy()

            if (
                pa_type is not None
                and pa.types.is_duration(pa_type)
                and (not isinstance(value, np.ndarray) or value.dtype.kind not in "mi")
            ):
                # Workaround https://github.com/apache/arrow/issues/37291
                from pandas.core.tools.timedeltas import to_timedelta

                value = to_timedelta(value, unit=pa_type.unit).as_unit(pa_type.unit)
                value = value.to_numpy()

            if pa_type is not None and pa.types.is_timestamp(pa_type):
                # Use DatetimeArray to exclude Decimal(NaN) (GH#61774) and
                #  ensure constructor treats tznaive the same as non-pyarrow
                #  dtypes (GH#61775)
                from pandas.core.arrays.datetimes import (
                    DatetimeArray,
                    tz_to_dtype,
                )

                pass_dtype = tz_to_dtype(tz=pa_type.tz, unit=pa_type.unit)
                value = extract_array(value, extract_numpy=True)
                if isinstance(value, DatetimeArray):
                    dta = value
                else:
                    dta = DatetimeArray._from_sequence(
                        value, copy=copy, dtype=pass_dtype
                    )
                dta_mask = dta.isna()
                if dta_mask.any():
                    # GH#61776 avoid __sub__ overflow. Work on a copy because
                    # dta can share memory with the caller's data
                    value_i8 = cast("npt.NDArray[np.int64]", dta.view("i8")).copy()
                    value_i8[dta_mask] = 0
                    dta = DatetimeArray._from_sequence(value_i8, dtype=dta.dtype)
                pa_array = pa.array(dta._ndarray, type=pa_type, mask=dta_mask)
                return pa_array

            mask = None
            if is_nan_na():
                try:
                    arr_value = np.asarray(value)
                    if (
                        arr_value.dtype.kind in "US"
                        and not isinstance(value, np.ndarray)
                        and (arr_value == arr_value.dtype.type("nan")).any()
                    ):
                        # numpy casts NaN to "nan" in e.g. ["a", np.nan] (GH#64578)
                        arr_value = np.asarray(value, dtype=object)
                    if arr_value.ndim > 1:
                        # e.g. test_fixed_size_list we have list data.  ndim > 1
                        #  means there were no scalar (NA) entries.
                        mask = np.zeros(len(value), dtype=np.bool_)
                    else:
                        mask = isna(arr_value)
                except ValueError:
                    # Ragged data that numpy raises on
                    arr_value = construct_1d_object_array_from_listlike(value)
                    mask = isna(arr_value)
            elif (
                getattr(value, "dtype", None) is None or value.dtype.kind not in "iumMf"
            ):
                arr_value = np.asarray(value, dtype=object)
                # similar to isna(value) but exclude NaN, NaT, nat-like, nan-like
                mask = is_pdna_or_none(arr_value)

            if (
                isinstance(value, np.ndarray)
                and value.dtype.kind in "US"
                and pa_type is not None
                and pa.types.is_primitive(_unwrap_storage_type(pa_type))
            ):
                # pyarrow can segfault converting a numpy str array with a mask
                #  to a primitive type, also as extension storage or run-end
                #  encoded values (GH#71827); infer string/binary, then cast below
                pa_array = pa.array(value, mask=mask)
            else:
                try:
                    pa_array = pa.array(value, type=pa_type, mask=mask)
                except (pa.ArrowInvalid, pa.ArrowTypeError):
                    # GH50430: let pyarrow infer type, then cast
                    pa_array = pa.array(value, mask=mask)

            if pa_type is None and pa.types.is_duration(pa_array.type):
                # Workaround https://github.com/apache/arrow/issues/37291
                from pandas.core.tools.timedeltas import to_timedelta

                value = to_timedelta(value)
                value = value.to_numpy()
                pa_array = pa.array(value, type=pa_type)

            if pa.types.is_duration(pa_array.type) and pa_array.null_count > 0:
                # GH52843: upstream bug for duration types when originally
                # constructed with data containing numpy NaT.
                # https://github.com/apache/arrow/issues/35088
                arr = cls(pa_array)
                arr = arr.fillna(arr.dtype.na_value)
                pa_array = arr._pa_array

        if pa_type is not None and pa_array.type != pa_type:
            if pa.types.is_dictionary(pa_type):
                pa_array = pa_array.dictionary_encode()
                if pa_array.type != pa_type:
                    pa_array = pa_array.cast(pa_type)
            else:
                try:
                    pa_array = pa_array.cast(pa_type)
                except (pa.ArrowNotImplementedError, pa.ArrowTypeError):
                    if pa.types.is_string(pa_array.type) or pa.types.is_large_string(
                        pa_array.type
                    ):
                        # TODO: Move logic in _from_sequence_of_strings into
                        # _box_pa_array
                        dtype = ArrowDtype(pa_type)
                        return cls._from_sequence_of_strings(
                            value, dtype=dtype
                        )._pa_array
                    else:
                        raise

        return pa_array

    def __getitem__(self, item: PositionalIndexer):
        """Select a subset of self.

        Parameters
        ----------
        item : int, slice, or ndarray
            * int: The position in 'self' to get.
            * slice: A slice object, where 'start', 'stop', and 'step' are
              integers or None
            * ndarray: A 1-d boolean NumPy ndarray the same length as 'self'

        Returns
        -------
        item : scalar or ExtensionArray

        Notes
        -----
        For scalar ``item``, return a scalar value suitable for the array's
        type. This should be an instance of ``self.dtype.type``.
        For slice ``key``, return an instance of ``ExtensionArray``, even
        if the slice is length 0 or 1.
        For a boolean mask, return an instance of ``ExtensionArray``, filtered
        to the values where ``item`` is True.
        """
        if isinstance(item, slice):
            # Fast path for slices: avoid check_array_indexer (no-op for
            # slices) and getitem_returns_view (always True for slices).
            # Arrow bug https://github.com/apache/arrow/issues/38768
            if item.start == item.stop:
                pass
            elif (
                item.stop is not None
                and item.stop < -len(self)
                and item.step is not None
                and item.step < 0
            ):
                item = slice(item.start, None, item.step)
            result = self._from_pyarrow_array(self._pa_array[item])
            result._readonly = self._readonly
            return result

        item = check_array_indexer(self, item)

        if isinstance(item, np.ndarray):
            if not len(item):
                # Removable once we migrate StringDtype[pyarrow] to ArrowDtype[string]
                if (
                    isinstance(self._dtype, StringDtype)
                    and self._dtype.storage == "pyarrow"
                ):
                    # TODO(infer_string) should this be large_string?
                    pa_dtype = pa.string()
                else:
                    pa_dtype = self._dtype.pyarrow_dtype
                result = pa.chunked_array([], type=pa_dtype)
                return self._from_pyarrow_array(result)

            elif item.dtype.kind in "iu":
                return self.take(item)
            elif item.dtype.kind == "b":
                return self._from_pyarrow_array(self._pa_array.filter(item))
            else:
                raise IndexError(
                    "Only integers, slices and integer or "
                    "boolean arrays are valid indices."
                )
        elif isinstance(item, tuple):
            item = unpack_tuple_and_ellipses(item)

        if item is Ellipsis:
            # TODO: should be handled by pyarrow?
            item = slice(None)

        if is_scalar(item) and not is_integer(item):
            # e.g. "foo" or 2.5
            # exception message copied from numpy
            raise IndexError(
                r"only integers, slices (`:`), ellipsis (`...`), numpy.newaxis "
                r"(`None`) and integer or boolean arrays are valid indices"
            )
        # We are not an array indexer, so maybe e.g. a slice or integer
        # indexer. We dispatch to pyarrow.
        value = self._pa_array[item]
        if isinstance(value, pa.ChunkedArray):
            result = self._from_pyarrow_array(value)
            if getitem_returns_view(self, item):
                result._readonly = self._readonly
            return result
        else:
            pa_type = self._pa_array.type
            scalar = value.as_py()
            if scalar is None:
                return self._dtype.na_value
            elif pa.types.is_timestamp(pa_type) and pa_type.unit != "ns":
                # GH 53326
                return Timestamp(scalar).as_unit(pa_type.unit)
            elif pa.types.is_duration(pa_type) and pa_type.unit != "ns":
                # GH 53326
                return Timedelta(scalar).as_unit(pa_type.unit)
            else:
                return scalar

    def __iter__(self) -> Iterator[Any]:
        """
        Iterate over elements of the array.
        """
        na_value = self._dtype.na_value
        # GH 53326
        pa_type = self._pa_array.type
        box_timestamp = pa.types.is_timestamp(pa_type) and pa_type.unit != "ns"
        box_timedelta = pa.types.is_duration(pa_type) and pa_type.unit != "ns"
        for value in self._pa_array:
            val = value.as_py()
            if val is None:
                yield na_value
            elif box_timestamp:
                yield Timestamp(val).as_unit(pa_type.unit)
            elif box_timedelta:
                yield Timedelta(val).as_unit(pa_type.unit)
            else:
                yield val

    def __arrow_array__(self, type=None):
        """Convert myself to a pyarrow ChunkedArray."""
        return self._pa_array

    def __array_ufunc__(self, ufunc: np.ufunc, method: str, *inputs, **kwargs):
        result = arraylike.dispatch_where_only_ufunc(
            self, ufunc, method, *inputs, **kwargs
        )
        if result is not NotImplemented:
            return result

        if (
            not is_nan_na()
            and type(self) is ArrowExtensionArray
            and (
                pa.types.is_floating(self._pa_array.type)
                or pa.types.is_integer(self._pa_array.type)
            )
        ):
            # this branch returns without reaching ExtensionArray.__array_ufunc__
            ops.disallow_datetimelike_logical_ufunc(ufunc, inputs)

            # GH#62506 - when distinguish_nan_and_na is True,
            # default_array_ufunc converts to numpy via np.asarray which
            # produces object dtype that most ufuncs can't handle.
            # Replicate ExtensionArray.__array_ufunc__ but convert with
            # na_value=np.nan (float, not object) in the default fallback,
            # then re-mask NA positions in the result.
            if any(
                isinstance(other, (ABCSeries, ABCIndex, ABCDataFrame))
                for other in inputs
            ):
                return NotImplemented

            result = arraylike.maybe_dispatch_ufunc_to_dunder_op(
                self, ufunc, method, *inputs, **kwargs
            )
            if result is not NotImplemented:
                return result

            if "out" in kwargs:
                return arraylike.dispatch_ufunc_with_out(
                    self, ufunc, method, *inputs, **kwargs
                )

            if method == "reduce":
                result = arraylike.dispatch_reduction_ufunc(
                    self, ufunc, method, *inputs, **kwargs
                )
                if result is not NotImplemented:
                    return result

            # Default: convert to numpy with NaN for NA instead of
            # object dtype, run the ufunc, then re-mask.
            mask = self.isna()
            new_inputs = [
                self.to_numpy(na_value=np.nan) if x is self else x for x in inputs
            ]
            result = getattr(ufunc, method)(*new_inputs, **kwargs)

            remask = functools.partial(pa.array, mask=mask, from_pandas=False)
            if isinstance(result, tuple):
                return tuple(type(self)(remask(res)) for res in result)
            return type(self)(remask(result))

        # Need to wrap np.array results GH#62800
        result = super().__array_ufunc__(ufunc, method, *inputs, **kwargs)
        if type(self) is ArrowExtensionArray:
            # Exclude ArrowStringArray
            return type(self)._from_sequence(result)
        return result

    def __array__(
        self, dtype: NpDtype | None = None, copy: bool | None = None
    ) -> np.ndarray:
        """Correctly construct numpy arrays when passed to `np.asarray()`."""
        if copy is False:
            # TODO: By using `zero_copy_only` it may be possible to implement this
            raise ValueError(
                "Unable to avoid copy while creating an array as requested."
            )
        elif copy is None:
            # `to_numpy(copy=False)` has the meaning of NumPy `copy=None`.
            copy = False

        return self.to_numpy(dtype=dtype, copy=copy)

    def __invert__(self) -> Self:
        # This is a bit wise op for integer types
        if pa.types.is_integer(self._pa_array.type):
            return self._from_pyarrow_array(pc.bit_wise_not(self._pa_array))  # ty: ignore[unsound-return, missing-attribute]
        elif pa.types.is_string(self._pa_array.type) or pa.types.is_large_string(
            self._pa_array.type
        ):
            # Raise TypeError instead of pa.ArrowNotImplementedError
            raise TypeError("__invert__ is not supported for string dtypes")
        else:
            return self._from_pyarrow_array(pc.invert(self._pa_array))  # ty: ignore[unsound-return, missing-attribute]

    def __neg__(self) -> Self:
        try:
            return self._from_pyarrow_array(pc.negate_checked(self._pa_array))  # ty: ignore[unsound-return, missing-attribute]
        except pa.ArrowNotImplementedError as err:
            raise TypeError(
                f"unary '-' not supported for dtype '{self.dtype}'"
            ) from err

    def __pos__(self) -> Self:
        return self._from_pyarrow_array(self._pa_array)  # ty: ignore[unsound-return]

    def __abs__(self) -> Self:
        return self._from_pyarrow_array(pc.abs_checked(self._pa_array))  # ty: ignore[unsound-return, missing-attribute]

    # GH 42600: __getstate__/__setstate__ not necessary once
    # https://issues.apache.org/jira/browse/ARROW-10739 is addressed
    def __getstate__(self):
        state = self.__dict__.copy()
        state["_pa_array"] = self._pa_array.combine_chunks()
        # cached properties can be recomputed; don't bloat the pickle
        state["_cache"] = {}
        return state

    def __setstate__(self, state) -> None:
        if "_data" in state:
            data = state.pop("_data")
        else:
            data = state["_pa_array"]
        state["_pa_array"] = pa.chunked_array(data)
        # pickles created before _cache existed
        state.setdefault("_cache", {})
        self.__dict__.update(state)

    def _cmp_method(self, other, op) -> ArrowExtensionArray:
        pc_func = ARROW_CMP_FUNCS[op.__name__]
        ltype = self._pa_array.type

        if isinstance(other, range):
            # GH#63429 our callers defer this to the EA for EA-backed values
            ops.maybe_warn_listlike(other)

        if isinstance(other, (ExtensionArray, np.ndarray, list, range)):
            ops.raise_if_2d(other)
            if is_list_like(other) and len(self) != len(other):
                # is_list_like excludes 0-dim ndarrays, which are scalars here
                raise ValueError("Lengths must match to compare")
            try:
                boxed = self._box_pa(other)
            except (pa.lib.ArrowInvalid, pa.lib.ArrowTypeError):
                # e.g. GH#60228 [1, "b"] we have to operate pointwise
                # error: Argument 1 to "construct_1d_object_array_from_listlike"
                # has incompatible type "ExtensionArray | ndarray[Any, Any] |
                # list[Any] | range"; expected "Collection[Any]"
                other_arr = construct_1d_object_array_from_listlike(
                    other  # type: ignore[arg-type]
                )
                if pa.types.is_nested(ltype):
                    # GH#62682 numpy broadcasts e.g. [1] == np.int64(1) to an array
                    result = ops.invalid_comparison(self, other, op)
                else:
                    result = ops.comp_method_OBJECT_ARRAY(
                        op, self.to_numpy(dtype=object), other_arr
                    )
                mask = isna(self) | isna(other_arr)
                result = pa.array(result, type=pa.bool_(), mask=mask)
            else:
                rtype = boxed.type
                if (pa.types.is_timestamp(ltype) and pa.types.is_date(rtype)) or (
                    pa.types.is_timestamp(rtype) and pa.types.is_date(ltype)
                ):
                    # GH#62157 match non-pyarrow behavior
                    result = ops.invalid_comparison(self, other, op)
                    result = pa.array(result, type=pa.bool_())
                else:
                    try:
                        result = pc_func(self._pa_array, boxed)
                    except pa.ArrowNotImplementedError:
                        result = ops.invalid_comparison(self, other, op)
                        result = pa.array(result, type=pa.bool_())

        elif is_scalar(other):
            if (isinstance(other, datetime) and pa.types.is_date(ltype)) or (
                type(other) is date and pa.types.is_timestamp(ltype)
            ):
                # GH#62157 match non-pyarrow behavior
                result = ops.invalid_comparison(self, other, op)
                result = pa.array(result, type=pa.bool_())
            else:
                try:
                    result = pc_func(self._pa_array, self._box_pa(other))
                except (
                    pa.lib.ArrowNotImplementedError,
                    pa.lib.ArrowInvalid,
                    pa.lib.ArrowTypeError,
                ):
                    mask = isna(self) | isna(other)
                    valid = ~mask
                    result = np.zeros(len(self), dtype="bool")
                    np_array = np.array(self)
                    try:
                        result[valid] = op(np_array[valid], other)
                    except TypeError:
                        result = ops.invalid_comparison(self, other, op)
                    result = pa.array(result, type=pa.bool_())
                    result = pc.if_else(valid, result, None)  # ty: ignore[missing-attribute]
        else:
            raise NotImplementedError(
                f"{op.__name__} not implemented for {type(other)}"
            )
        return ArrowExtensionArray(result)

    def _op_method_error_message(self, other, op) -> str:
        if hasattr(other, "dtype"):
            other_type = f"dtype '{other.dtype}'"
        else:
            other_type = f"object of type {type(other)}"
        return (
            f"operation '{op.__name__}' not supported for "
            f"dtype '{self.dtype}' with {other_type}"
        )

    def _evaluate_op_method(
        self, other, op, arrow_funcs, *, wrap_box_errors: bool = True
    ) -> Self:
        if (
            is_list_like(other)
            and not isinstance(other, (np.ndarray, ExtensionArray, list))
            and not ops.has_castable_attr(other)
        ):
            warnings.warn(
                f"Operation with {type(other).__name__} is deprecated. "
                "In a future version these will be treated as scalar-like. "
                "To retain the old behavior, explicitly wrap in a Series "
                "instead.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
            )

        pa_type = self._pa_array.type
        other_original = other
        ops.raise_if_2d(other)
        try:
            other = self._box_pa(other)
        except (pa.ArrowInvalid, pa.ArrowTypeError) as err:
            # GH#62682 pyarrow could not convert `other`
            if not wrap_box_errors:
                # _arith_method retries the operation in object dtype
                raise
            raise TypeError(self._op_method_error_message(other_original, op)) from err

        if (
            pa.types.is_string(pa_type)
            or pa.types.is_large_string(pa_type)
            or pa.types.is_binary(pa_type)
        ):
            if op in [operator.add, roperator.radd]:
                # binary_join_element_wise does not support mixed types, but we
                # want to allow addition between string and large_string types
                self_array = self._pa_array
                if pa.types.is_string(pa_type) and pa.types.is_large_string(other.type):
                    self_array = self._pa_array.cast(pa.large_string())
                elif pa.types.is_large_string(pa_type) and pa.types.is_string(
                    other.type
                ):
                    other = other.cast(pa.large_string())

                sep = pa.scalar("", type=self_array.type)
                if isinstance(other, pa.Scalar):
                    if pc.is_null(other).as_py():  # ty: ignore[missing-attribute]
                        other = other.cast(self_array.type)
                elif len(other) == 0 and pa.types.is_null(other.type):
                    # GH#40624 a length-zero object-dtype other boxes to the
                    #  pyarrow null type, which has no join kernel
                    other = other.cast(self_array.type)
                try:
                    if op is operator.add:
                        result = pc.binary_join_element_wise(self_array, other, sep)  # ty: ignore[missing-attribute]
                    elif op is roperator.radd:
                        result = pc.binary_join_element_wise(other, self_array, sep)  # ty: ignore[missing-attribute]
                except pa.ArrowNotImplementedError as err:
                    raise TypeError(
                        self._op_method_error_message(other_original, op)
                    ) from err
                return self._from_pyarrow_array(result)  # ty: ignore[possibly-unresolved-reference, unsound-return]
            elif op in [operator.mul, roperator.rmul]:
                binary = self._pa_array
                integral = other
                if not pa.types.is_integer(integral.type):
                    raise TypeError("Can only string multiply by an integer.")
                pa_integral = pc.if_else(pc.less(integral, 0), 0, integral)  # ty: ignore[missing-attribute]
                result = pc.binary_repeat(binary, pa_integral)  # ty: ignore[missing-attribute]
                return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]
        elif (
            pa.types.is_string(other.type)
            or pa.types.is_binary(other.type)
            or pa.types.is_large_string(other.type)
        ) and op in [operator.mul, roperator.rmul]:
            binary = other
            integral = self._pa_array
            if not pa.types.is_integer(integral.type):
                raise TypeError("Can only string multiply by an integer.")
            pa_integral = pc.if_else(pc.less(integral, 0), 0, integral)  # ty: ignore[missing-attribute]
            result = pc.binary_repeat(binary, pa_integral)  # ty: ignore[missing-attribute]
            return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

        self_array = self._pa_array
        if arrow_funcs is ARROW_ARITHMETIC_FUNCS:
            # GH#63064 match numpy/BooleanArray semantics for bools
            if pa.types.is_boolean(pa_type) and (
                pa.types.is_boolean(other.type) or pa.types.is_null(other.type)
            ):
                op_name = op.__name__
                if op_name in {"add", "radd"}:
                    result = pc.or_(self_array, other.cast(pa_type))  # ty: ignore[missing-attribute]
                    return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]
                elif op_name in {"mul", "rmul"}:
                    result = pc.and_(self_array, other.cast(pa_type))  # ty: ignore[missing-attribute]
                    return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]
                elif op_name in {
                    "truediv",
                    "rtruediv",
                    "floordiv",
                    "rfloordiv",
                    "pow",
                    "rpow",
                }:
                    op_name = op_name.lstrip("r")
                    raise NotImplementedError(
                        f"operator '{op_name}' not implemented for bool dtypes"
                    )
            try:
                if pa.types.is_boolean(pa_type) and (
                    pa.types.is_integer(other.type) or pa.types.is_floating(other.type)
                ):
                    self_array = self_array.cast(other.type)
                elif (
                    pa.types.is_integer(pa_type) or pa.types.is_floating(pa_type)
                ) and pa.types.is_boolean(other.type):
                    other = other.cast(pa_type)
            except pa.ArrowNotImplementedError as err:
                # e.g. no bool -> float16 cast
                raise TypeError(
                    self._op_method_error_message(other_original, op)
                ) from err

        if (
            isinstance(other, pa.Scalar)
            and pc.is_null(other).as_py()  # ty: ignore[missing-attribute]
            and op.__name__ in ARROW_LOGICAL_FUNCS
        ):
            # pyarrow kleene ops require null to be typed
            other = other.cast(pa_type)

        pc_func = arrow_funcs[op.__name__]
        if pc_func is NotImplemented:
            if pa.types.is_string(pa_type) or pa.types.is_large_string(pa_type):
                raise TypeError(self._op_method_error_message(other_original, op))
            raise NotImplementedError(f"{op.__name__} not implemented.")

        try:
            result = pc_func(self_array, other)
        except pa.ArrowNotImplementedError as err:
            raise TypeError(self._op_method_error_message(other_original, op)) from err
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def _logical_method(self, other, op) -> Self:
        # checked here too because the GH#60234 arm below returns without
        #  reaching _evaluate_op_method
        ops.raise_if_2d(other)

        # For integer types `^`, `|`, `&` are bitwise operators and return
        # integer types. Otherwise these are boolean ops.
        if pa.types.is_integer(self._pa_array.type):
            return self._evaluate_op_method(other, op, ARROW_BIT_WISE_FUNCS)
        elif (
            (
                pa.types.is_string(self._pa_array.type)
                or pa.types.is_large_string(self._pa_array.type)
            )
            and op in (roperator.ror_, roperator.rand_, roperator.rxor)
            and isinstance(other, np.ndarray)
            and other.dtype == bool
        ):
            # GH#60234 backward compatibility for the move to StringDtype in 3.0
            op_name = op.__name__[1:].strip("_")
            warnings.warn(
                f"'{op_name}' operations between boolean dtype and {self.dtype} are "
                "deprecated and will raise in a future version. Explicitly "
                "cast the strings to a boolean dtype before operating instead.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
            )
            return op(other, self.astype(bool))  # ty: ignore[unsound-return]
        else:
            return self._evaluate_op_method(other, op, ARROW_LOGICAL_FUNCS)

    def _str_arith_method_object_fallback(
        self, other, op
    ) -> Self | npt.NDArray[np.object_]:
        mask = isna(self) | isna(other)
        valid = ~mask

        if is_list_like(other):
            if len(other) != len(self):
                raise ValueError(
                    f"Lengths of operands do not match: {len(self)} != {len(other)}"
                )
            if not is_array_like_deprecate_non_pandas(other):
                other = np.asarray(other)
            other = other[valid]

        result = np.empty(len(self), dtype=object)
        result[mask] = self.dtype.na_value
        result[valid] = op(np.asarray(self, dtype=object)[valid], other)

        if not lib.is_string_array(result, skipna=True):
            return result
        return type(self)._from_sequence(result, dtype=self.dtype)

    def _arith_method(self, other, op) -> Self | npt.NDArray[np.object_]:
        if isinstance(other, BaseOffset) and pa.types.is_date(self._pa_array.type):
            # Cast date32/date64 → timestamp, apply offset via DatetimeArray, cast back
            ts_array = type(self)(self._pa_array.cast(pa.timestamp("us")))
            dt_array = ts_array._to_datetimearray()

            shifted = op(dt_array, other)
            check = shifted[~shifted.isna()] if shifted._hasna else shifted
            if not check.is_normalized:
                raise TypeError(
                    f"DateOffset {other} is intra-day and cannot be "
                    f"applied to date32/date64 arrays"
                )
            result_pa = pa.array(shifted._ndarray, from_pandas=True).cast(
                self._pa_array.type
            )
            return self._from_pyarrow_array(result_pa)

        result: Self | npt.NDArray[np.object_]
        if pa.types.is_string(self._pa_array.type) or pa.types.is_large_string(
            self._pa_array.type
        ):
            try:
                result = self._evaluate_op_method(
                    other, op, ARROW_ARITHMETIC_FUNCS, wrap_box_errors=False
                )
            except (pa.ArrowInvalid, pa.ArrowTypeError):
                result = self._str_arith_method_object_fallback(other, op)
        else:
            result = self._evaluate_op_method(other, op, ARROW_ARITHMETIC_FUNCS)
        if isinstance(result, np.ndarray):
            return result
        if is_nan_na() and result.dtype.kind == "f":
            parr = result._pa_array
            mask = pc.is_nan(parr).fill_null(False).to_numpy()  # ty: ignore[missing-attribute]
            arr = pc.replace_with_mask(parr, mask, pa.scalar(None, type=parr.type))  # ty: ignore[missing-attribute]
            result = type(self)(arr)
        return result

    def equals(self, other) -> bool:
        if not isinstance(other, ArrowExtensionArray):
            return False
        # I'm told that pyarrow makes __eq__ behave like pandas' equals;
        #  TODO: is this documented somewhere?
        return self._pa_array == other._pa_array  # ty: ignore[unsound-return]

    @property
    def dtype(self) -> ArrowDtype:
        """
        An instance of 'ExtensionDtype'.
        """
        return self._dtype

    @property
    def nbytes(self) -> int:
        """
        The number of bytes needed to store this object in memory.
        """
        return self._pa_array.nbytes  # ty: ignore[unsound-return]

    def __len__(self) -> int:
        """
        Length of this array.

        Returns
        -------
        length : int
        """
        return len(self._pa_array)

    def __contains__(self, key) -> bool:  # ty: ignore[lost-keyword-for-regular-parameter]
        # https://github.com/pandas-dev/pandas/pull/51307#issuecomment-1426372604
        if isna(key) and key is not self.dtype.na_value:
            if lib.is_float(key) and is_nan_na():
                return self.dtype.na_value in self
            elif self.dtype.kind == "f" and lib.is_float(key):
                # Check specifically for NaN
                return pc.any(pc.is_nan(self._pa_array)).as_py()  # ty: ignore[missing-attribute, unsound-return]

            # e.g. date or timestamp types we do not allow None here to match pd.NA
            return False
            # TODO: maybe complex? object?

        return bool(super().__contains__(key))

    @property
    def _hasna(self) -> bool:
        return self._pa_array.null_count > 0  # ty: ignore[unsound-return]

    def isna(self) -> npt.NDArray[np.bool_]:
        """
        Boolean NumPy array indicating if each value is missing.

        This should return a 1-D array the same length as 'self'.
        """
        # GH51630: fast paths
        null_count = self._pa_array.null_count
        if null_count == 0:
            return np.zeros(len(self), dtype=np.bool_)
        elif null_count == len(self):
            return np.ones(len(self), dtype=np.bool_)

        return self._pa_array.is_null().to_numpy()

    @overload
    def any(
        self, *, skipna: Literal[True] = ..., axis: AxisInt | None = ..., **kwargs
    ) -> bool: ...

    @overload
    def any(
        self, *, skipna: bool, axis: AxisInt | None = ..., **kwargs
    ) -> bool | NAType: ...

    def any(
        self, *, skipna: bool = True, axis: AxisInt | None = 0, **kwargs
    ) -> bool | NAType:
        """
        Return whether any element is truthy.

        Returns False unless there is at least one element that is truthy.
        By default, NAs are skipped. If ``skipna=False`` is specified and
        missing values are present, similar :ref:`Kleene logic <boolean.kleene>`
        is used as for logical operations.

        Parameters
        ----------
        skipna : bool, default True
            Exclude NA values. If the entire array is NA and `skipna` is
            True, then the result will be False, as for an empty array.
            If `skipna` is False, the result will still be True if there is
            at least one element that is truthy, otherwise NA will be returned
            if there are NA's present.
        axis : {0, None}, default 0
            Accepted for compatibility with NumPy; only NumPy's default values
            are allowed.
        **kwargs
            Additional keywords accepted for compatibility with NumPy, such as
            ``dtype``, ``out`` and ``keepdims``; only NumPy's default values
            are allowed.

        Returns
        -------
        bool or :attr:`pandas.NA`
            Whether any element is truthy. If ``skipna=False`` and missing values
            make the result ambiguous, :attr:`pandas.NA` is returned.

        See Also
        --------
        ArrowExtensionArray.all : Return whether all elements are truthy.

        Examples
        --------
        The result indicates whether any element is truthy (and by default
        skips NAs):

        >>> pd.array([True, False, True], dtype="boolean[pyarrow]").any()
        True
        >>> pd.array([True, False, pd.NA], dtype="boolean[pyarrow]").any()
        True
        >>> pd.array([False, False, pd.NA], dtype="boolean[pyarrow]").any()
        False
        >>> pd.array([], dtype="boolean[pyarrow]").any()
        False
        >>> pd.array([pd.NA], dtype="boolean[pyarrow]").any()
        False
        >>> pd.array([pd.NA], dtype="float64[pyarrow]").any()
        False

        With ``skipna=False``, the result can be NA if this is logically
        required (whether ``pd.NA`` is True or False influences the result):

        >>> pd.array([True, False, pd.NA], dtype="boolean[pyarrow]").any(skipna=False)
        True
        >>> pd.array([1, 0, pd.NA], dtype="boolean[pyarrow]").any(skipna=False)
        True
        >>> pd.array([False, False, pd.NA], dtype="boolean[pyarrow]").any(skipna=False)
        <NA>
        >>> pd.array([0, 0, pd.NA], dtype="boolean[pyarrow]").any(skipna=False)
        <NA>
        """
        nv.validate_any((), kwargs)
        return self._reduce("any", skipna=skipna, axis=axis)  # ty: ignore[unsound-return]

    @overload
    def all(
        self, *, skipna: Literal[True] = ..., axis: AxisInt | None = ..., **kwargs
    ) -> bool: ...

    @overload
    def all(
        self, *, skipna: bool, axis: AxisInt | None = ..., **kwargs
    ) -> bool | NAType: ...

    def all(
        self, *, skipna: bool = True, axis: AxisInt | None = 0, **kwargs
    ) -> bool | NAType:
        """
        Return whether all elements are truthy.

        Returns True unless there is at least one element that is falsey.
        By default, NAs are skipped. If ``skipna=False`` is specified and
        missing values are present, similar :ref:`Kleene logic <boolean.kleene>`
        is used as for logical operations.

        Parameters
        ----------
        skipna : bool, default True
            Exclude NA values. If the entire array is NA and `skipna` is
            True, then the result will be True, as for an empty array.
            If `skipna` is False, the result will still be False if there is
            at least one element that is falsey, otherwise NA will be returned
            if there are NA's present.
        axis : {0, None}, default 0
            Accepted for compatibility with NumPy; only NumPy's default values
            are allowed.
        **kwargs
            Additional keywords accepted for compatibility with NumPy, such as
            ``dtype``, ``out`` and ``keepdims``; only NumPy's default values
            are allowed.

        Returns
        -------
        bool or :attr:`pandas.NA`
            Whether all elements are truthy. If ``skipna=False`` and missing values
            make the result ambiguous, :attr:`pandas.NA` is returned.

        See Also
        --------
        ArrowExtensionArray.any : Return whether any element is truthy.

        Examples
        --------
        The result indicates whether all elements are truthy (and by default
        skips NAs):

        >>> pd.array([True, True, pd.NA], dtype="boolean[pyarrow]").all()
        True
        >>> pd.array([1, 1, pd.NA], dtype="boolean[pyarrow]").all()
        True
        >>> pd.array([True, False, pd.NA], dtype="boolean[pyarrow]").all()
        False
        >>> pd.array([], dtype="boolean[pyarrow]").all()
        True
        >>> pd.array([pd.NA], dtype="boolean[pyarrow]").all()
        True
        >>> pd.array([pd.NA], dtype="float64[pyarrow]").all()
        True

        With ``skipna=False``, the result can be NA if this is logically
        required (whether ``pd.NA`` is True or False influences the result):

        >>> pd.array([True, True, pd.NA], dtype="boolean[pyarrow]").all(skipna=False)
        <NA>
        >>> pd.array([1, 1, pd.NA], dtype="boolean[pyarrow]").all(skipna=False)
        <NA>
        >>> pd.array([True, False, pd.NA], dtype="boolean[pyarrow]").all(skipna=False)
        False
        >>> pd.array([1, 0, pd.NA], dtype="boolean[pyarrow]").all(skipna=False)
        False
        """
        nv.validate_all((), kwargs)
        return self._reduce("all", skipna=skipna, axis=axis)  # ty: ignore[unsound-return]

    def argsort(
        self,
        *,
        ascending: bool = True,
        kind: SortKind = "quicksort",
        na_position: str = "last",
        **kwargs,
    ) -> np.ndarray:
        order = "ascending" if ascending else "descending"
        null_placement = {"last": "at_end", "first": "at_start"}.get(na_position, None)
        if null_placement is None:
            raise ValueError(f"invalid na_position: {na_position}")

        result = pc.array_sort_indices(  # ty: ignore[missing-attribute]
            self._pa_array, order=order, null_placement=null_placement
        )
        np_result = result.to_numpy()
        return np_result.astype(np.intp, copy=False)

    def sort(
        self,
        *,
        ascending: bool = True,
        kind: SortKind = "quicksort",
        na_position: str = "last",
    ) -> None:
        # This override replaces self._pa_array directly, bypassing __setitem__,
        # so enforce the read-only guard here to stay consistent with it and
        # with the base ExtensionArray.sort.
        if self._readonly:
            raise ValueError("Cannot modify read-only array")
        sort_indices = self.argsort(
            ascending=ascending, kind=kind, na_position=na_position
        )
        sorted_array = self.take(sort_indices)
        self._pa_array = sorted_array._pa_array
        # Invalidate any cache_readonly properties that depend on _pa_array
        self._cache.clear()

    def _argmin_max(self, skipna: bool, method: str) -> int:
        if self._pa_array.length() in (0, self._pa_array.null_count) or (
            self._hasna and not skipna
        ):
            # For empty or all null, pyarrow returns -1 but pandas expects TypeError
            # For skipna=False and data w/ null, pandas expects NotImplementedError
            # let ExtensionArray.arg{max|min} raise
            return getattr(super(), f"arg{method}")(skipna=skipna)  # ty: ignore[unsound-return]

        data = self._pa_array
        if pa.types.is_duration(data.type):
            data = data.cast(pa.int64())

        value = getattr(pc, method)(data, skip_nulls=skipna)
        return pc.index(data, value).as_py()  # ty: ignore[unsound-return]

    def argmin(self, skipna: bool = True) -> int:
        return self._argmin_max(skipna, "min")

    def argmax(self, skipna: bool = True) -> int:
        return self._argmin_max(skipna, "max")

    def copy(self) -> Self:
        """
        Return a copy of the array.

        Returns
        -------
        type(self)
        """
        return self._from_pyarrow_array(_copy_pyarrow_buffers(self._pa_array))  # ty: ignore[unsound-return]

    def _where(self, mask: npt.NDArray[np.bool_], value) -> Self:
        # __setitem__ replaces _pa_array rather than writing into its buffers,
        #  so the base class's copy is unnecessary
        result = self._from_pyarrow_array(self._pa_array)
        if is_list_like(value):
            value = value[~mask]
        result[~mask] = value
        return result  # ty: ignore[unsound-return]

    @overload
    def view(self, dtype: None = ...) -> Self: ...

    @overload
    def view(self, dtype: Dtype | None = ...) -> ArrayLike: ...

    def view(self, dtype: Dtype | None = None) -> ArrayLike:
        # Override since the ExtensionArray.view create a new pa_array.
        if dtype is not None:
            return super().view(dtype)
        result = type(self).__new__(type(self))
        result._pa_array = self._pa_array
        result._dtype = self._dtype
        result._readonly = self._readonly
        result._cache = {}
        return result

    def count(self) -> int:
        return len(self) - self._pa_array.null_count  # ty: ignore[unsound-return]

    def dropna(self) -> Self:
        """
        Return ArrowExtensionArray without NA values.

        Returns
        -------
        ArrowExtensionArray
        """
        return self._from_pyarrow_array(pc.drop_null(self._pa_array))  # ty: ignore[unsound-return, missing-attribute]

    def _pad_or_backfill(
        self,
        *,
        method: FillnaOptions,
        limit: int | None = None,
        limit_area: Literal["inside", "outside"] | None = None,
        copy: bool = True,
    ) -> Self:
        if not self._hasna:
            if not copy:
                return self
            return self._from_pyarrow_array(self._pa_array)  # ty: ignore[unsound-return]

        if limit is None and limit_area is None:
            method = missing.clean_fill_method(method)
            try:
                if method == "pad":
                    return self._from_pyarrow_array(
                        pc.fill_null_forward(self._pa_array)  # ty: ignore[missing-attribute]
                    )  # ty: ignore[unsound-return]
                elif method == "backfill":  # ty: ignore[redundant-condition-strict]
                    return self._from_pyarrow_array(
                        pc.fill_null_backward(self._pa_array)  # ty: ignore[missing-attribute]
                    )  # ty: ignore[unsound-return]
            except pa.ArrowNotImplementedError:
                # ArrowNotImplementedError: Function 'coalesce' has no kernel
                #   matching input types (duration[ns], duration[ns])
                # TODO: remove try/except wrapper if/when pyarrow implements
                #   a kernel for duration types.
                pass

        return super()._pad_or_backfill(
            method=method, limit=limit, limit_area=limit_area, copy=copy
        )

    def fillna(
        self,
        value: object | ArrayLike,
        limit: int | None = None,
        copy: bool = True,
    ) -> Self:
        """
        Fill NA/NaN values using the specified method.

        Parameters
        ----------
        value : scalar, array-like
            If a scalar value is passed it is used to fill all missing values.
            Alternatively, an array-like "value" can be given. It's expected
            that the array-like have the same length as 'self'.
        limit : int, default None
            The maximum number of entries where NA values will be filled.
        copy : bool, default True
            Whether to make a copy of the data before filling. This parameter
            is inherited from pandas.ExtensionArray and should be left at its
            default value (Arrow arrays cannot be altered in place).

        Returns
        -------
        ArrowExtensionArray
            With NA/NaN filled.

        See Also
        --------
        api.extensions.ExtensionArray.dropna : Return ExtensionArray without
            NA values.
        api.extensions.ExtensionArray.isna : A 1-D array indicating if
            each value is missing.

        Examples
        --------
        >>> arr = pd.array(
        ...     [np.nan, np.nan, 2, 3, np.nan, np.nan], dtype="int64[pyarrow]"
        ... )
        >>> arr.fillna(0)
        <ArrowExtensionArray>
        [0, 0, 2, 3, 0, 0]
        Length: 6, dtype: int64[pyarrow]
        """
        if not self._hasna:
            return self.copy()

        if isinstance(value, dict):
            raise TypeError(
                "ExtensionArray.fillna does not support filling with a dict. "
                "Use Series.fillna instead."
            )

        if limit is not None:
            return super().fillna(value=value, limit=limit, copy=copy)

        if isinstance(value, (np.ndarray, ExtensionArray)):
            # Similar to check_value_size, but we do not mask here since we may
            #  end up passing it to the super() method.
            if len(value) != len(self):
                raise ValueError(
                    f"Length of 'value' does not match. Got ({len(value)}) "
                    f" expected {len(self)}"
                )

        fill_value = self._validate_setitem_value(value)

        try:
            return self._from_pyarrow_array(
                _safe_fill_null(self._pa_array, fill_value=fill_value)
            )  # ty: ignore[unsound-return]
        except pa.ArrowNotImplementedError:
            # ArrowNotImplementedError: Function 'coalesce' has no kernel
            #   matching input types (duration[ns], duration[ns])
            # TODO: remove try/except wrapper if/when pyarrow implements
            #   a kernel for duration types.
            pass

        return super().fillna(value=value, limit=limit, copy=copy)

    def insert(self, loc: int, item) -> Self:
        if isinstance(item, _STR_LIKE) and _is_nested_storage(self._pa_array.type):
            # _from_sequence would store it as a sequence of characters or
            #  byte values; raise like setitem so Index.insert upcasts
            self._validate_setitem_value(item)
        if (
            lib.is_float(item)
            and np.isnan(item)
            and not is_nan_na()
            and not _is_temporal_pa_type(self._pa_array.type)  # ty: ignore[truthiness-test-of-none-union]
        ):
            # _from_sequence would store e.g. "nan" or True; raise like setitem
            #  so Index.insert upcasts. timestamp/duration store NA, like NaT.
            self._validate_setitem_value(item)
        return super().insert(loc, item)

    def isin(self, values: ArrayLike) -> npt.NDArray[np.bool_]:
        # short-circuit to return all False array.
        if not len(values):
            return np.zeros(len(self), dtype=bool)

        try:
            value_set = self._box_pa(values)
            result = pc.is_in(self._pa_array, value_set=value_set)  # ty: ignore[missing-attribute]
        except (pa.ArrowInvalid, pa.ArrowTypeError, OverflowError):
            # pyarrow cannot box e.g. [1, 2**63], ["a", 1] or [2**53 + 1, 1.5];
            # compare the non-null entries as a numpy array instead
            values = np.asarray(values, dtype=object)
            mask = self.isna()
            values_mask = isna(values)
            res = np.empty(len(self), dtype=bool)
            # match pc.is_in: missing values in values (NaN included) match only nulls
            res[~mask] = algos.isin(self[~mask].to_numpy(), values[~values_mask])  # ty: ignore[missing-union-attribute]
            res[mask] = values_mask.any()
            return res
        # pyarrow 2.0.0 returned nulls, so we explicitly specify dtype to convert nulls
        # to False
        return np.array(result, dtype=np.bool_)

    def _hash_pandas_object(
        self, *, encoding: str, hash_key: str, categorize: bool
    ) -> npt.NDArray[np.uint64]:
        """
        Hook for hash_pandas_object.

        For string/binary types with categorize=True, uses pyarrow's
        dictionary_encode to avoid the overhead of converting to numpy
        and then factorizing.
        """
        from pandas.core.util.hashing import hash_array

        pa_type = self._pa_array.type

        if categorize and (
            pa.types.is_string(pa_type)
            or pa.types.is_large_string(pa_type)
            or pa.types.is_binary(pa_type)
            or pa.types.is_large_binary(pa_type)
        ):
            # Use pyarrow's dictionary_encode instead of numpy factorize.
            # dictionary_encode on a ChunkedArray unifies dictionaries
            # across chunks, so we can work with the result directly.
            encoded = pc.dictionary_encode(self._pa_array)  # ty: ignore[missing-attribute]
            if encoded.num_chunks <= 1:
                if encoded.num_chunks == 0:
                    return np.array([], dtype=np.uint64)
                encoded_arr = encoded.chunk(0)
            else:
                # Concatenate indices from chunks; dictionaries are unified.
                indices_chunks = [chunk.indices for chunk in encoded.iterchunks()]
                combined_indices = pa.concat_arrays(indices_chunks)
                encoded_arr = pa.DictionaryArray.from_arrays(
                    combined_indices, encoded.chunk(0).dictionary
                )
            dictionary = encoded_arr.dictionary.to_numpy(zero_copy_only=False)

            # Hash the unique values
            hashed = hash_array(dictionary, encoding, hash_key, categorize=False)

            # Map indices to hashes, handling nulls
            indices = encoded_arr.indices
            null_mask = indices.is_null().to_numpy(zero_copy_only=False)
            codes = indices.fill_null(0).to_numpy()

            if len(hashed):
                result = hashed.take(codes)
            else:
                result = np.zeros(len(codes), dtype=np.uint64)

            if null_mask.any():
                result[null_mask] = lib.u8max

            return result

        return hash_array(
            self.to_numpy(),
            encoding,
            hash_key,
            categorize,
        )

    def _values_for_factorize(self) -> tuple[np.ndarray, Any]:
        """
        Return an array and missing value suitable for factorization.

        Returns
        -------
        values : ndarray
        na_value : pd.NA
        """
        values = self._pa_array.to_numpy()
        return values, self.dtype.na_value

    def _factorize_dictionary(
        self, use_na_sentinel: bool
    ) -> tuple[np.ndarray, ExtensionArray]:
        """
        Factorize a dictionary-typed array.

        A stored dictionary can hold unreferenced, duplicate or null entries
        (GH#71828), so factorize the dictionaries' values, map the indices
        through those codes, then renumber by first appearance.
        """
        data = self._pa_array
        value_type = data.type.value_type
        if sum(len(chunk.dictionary) for chunk in data.chunks) > len(data):
            # e.g. one chunk per parquet row group, each storing every category:
            # decoding hashes fewer values than factorizing the dictionaries
            return type(self)(data.cast(value_type)).factorize(use_na_sentinel)
        dictionaries = pa.chunked_array(
            [chunk.dictionary for chunk in data.chunks],
            type=value_type,
        )
        dict_codes, dict_uniques = type(self)(dictionaries).factorize()
        # -1 (a null dictionary entry) passes through take unchanged
        dict_codes_pa = pa.array(dict_codes, type=pa.int64())
        mapped = []
        offset = 0
        for chunk in data.chunks:
            size = len(chunk.dictionary)
            mapped.append(dict_codes_pa.slice(offset, size).take(chunk.indices))
            offset += size
        codes = (
            _safe_fill_null(pa.chunked_array(mapped, type=pa.int64()), -1)
            .to_numpy()
            .astype(np.intp, copy=False)
        )

        num_dict = len(dict_uniques)
        if not use_na_sentinel:
            # nulls take the code num_dict, so they are numbered like any value
            codes = np.where(codes == -1, num_dict, codes)
        # position of each code's first appearance; the extra last slot absorbs -1
        first = np.full(num_dict + 2, len(codes), dtype=np.intp)
        np.minimum.at(first, codes, np.arange(len(codes), dtype=np.intp))
        is_first = np.zeros(len(codes) + 1, dtype=bool)
        is_first[first[:-1]] = True
        # the referenced codes, in order of first appearance
        order = codes[is_first[:-1]]
        lookup = np.full(num_dict + 2, -1, dtype=np.intp)
        lookup[order] = np.arange(len(order), dtype=np.intp)

        # code num_dict, if referenced, is the null
        positions = pa.array(order, mask=order == num_dict)
        dict_values = cast("ArrowExtensionArray", dict_uniques)._pa_array
        uniques = dict_values.combine_chunks().take(positions)
        return lookup[codes], self._from_pyarrow_array(uniques)

    def factorize(
        self,
        use_na_sentinel: bool = True,
    ) -> tuple[np.ndarray, ExtensionArray]:
        """
        Encode the arrow array as an enumerated type.

        Parameters
        ----------
        use_na_sentinel : bool, default True
            If True, the sentinel -1 will be used for NaN values. If False,
            NaN values will be encoded as non-negative integers and will not drop the
            NaN from the uniques of the values.

        Returns
        -------
        codes : ndarray
            An integer NumPy array that's an indexer into the original
            ArrowArray.
        uniques : ArrowArray
            An ArrowArray containing the unique values of `self`.

            .. note::

               uniques will *not* contain an entry for the NA value of
               the ArrowArray if there are any missing values present
               in `self`.

        See Also
        --------
        factorize : Top-level factorize method that dispatches here.

        Notes
        -----
        :meth:`pandas.factorize` offers a `sort` keyword as well.

        Examples
        --------
        >>> arr = pd.array(
        ...     ["Ant", "Badger", "Cobra", "Cobra", "Deer", "Ant"], dtype=str
        ... )
        >>> arr_codes, arr_uniques = arr.factorize()
        >>> arr_codes
        array([0, 1, 2, 2, 3, 0])
        >>> arr_uniques
        <ArrowStringArray>
        ['Ant', 'Badger', 'Cobra', 'Deer']
        Length: 4, dtype: str
        """
        null_encoding = "mask" if use_na_sentinel else "encode"

        data = self._pa_array

        if pa.types.is_null(data.type):
            if use_na_sentinel or len(self) == 0:
                indices = np.full(len(self), -1, dtype=np.intp)
                uniques = self._from_pyarrow_array(pa.chunked_array([], type=pa.null()))
            else:
                indices = np.zeros(len(self), dtype=np.intp)
                uniques = self._from_pyarrow_array(pa.array([None], type=pa.null()))
            return indices, uniques

        if pa.types.is_dictionary(data.type):
            try:
                return self._factorize_dictionary(use_na_sentinel)
            except pa.ArrowNotImplementedError:
                # no hash or take kernel for the value type (e.g. list,
                # string_view): keep the stored dictionary, unless it holds
                # a null or use_na_sentinel is False (GH#66490)
                if not use_na_sentinel or any(
                    chunk.dictionary.null_count for chunk in data.chunks
                ):
                    raise
                encoded = data
        else:
            encoded = data.dictionary_encode(null_encoding=null_encoding)
        if encoded.length() == 0:
            indices = np.array([], dtype=np.intp)
            uniques = self._from_pyarrow_array(
                pa.chunked_array([], type=encoded.type.value_type)
            )
        else:
            # GH 54844
            combined = encoded.combine_chunks()
            pa_indices = combined.indices
            if pa_indices.null_count > 0:
                pa_indices = _safe_fill_null(pa_indices, -1)
            indices = pa_indices.to_numpy(zero_copy_only=False, writable=True).astype(
                np.intp, copy=False
            )
            uniques = self._from_pyarrow_array(combined.dictionary)

        return indices, uniques

    def reshape(self, *args, **kwargs):
        raise NotImplementedError(
            f"{type(self)} does not support reshape "
            f"as backed by a 1D pyarrow.ChunkedArray."
        )

    def round(self, decimals: int = 0, *args, **kwargs) -> Self:
        """
        Round each value in the array a to the given number of decimals.

        Parameters
        ----------
        decimals : int, default 0
            Number of decimal places to round to. If decimals is negative,
            it specifies the number of positions to the left of the decimal point.
        *args, **kwargs
            Additional arguments and keywords have no effect.

        Returns
        -------
        ArrowExtensionArray
            Rounded values of the ArrowExtensionArray.

        See Also
        --------
        DataFrame.round : Round values of a DataFrame.
        Series.round : Round values of a Series.
        """
        if not self.dtype._is_numeric or self.dtype._is_boolean:
            # pc.round raises ArrowNotImplementedError on boolean and
            # non-numeric types; defer to the base for the (copy / TypeError)
            # contract.
            return super().round(decimals, *args, **kwargs)
        result = pc.round(self._pa_array, ndigits=decimals)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def searchsorted(
        self,
        value: NumpyValueArrayLike | ExtensionArray,
        side: Literal["left", "right"] = "left",
        sorter: NumpySorter | None = None,
    ) -> npt.NDArray[np.intp] | np.intp:
        """
        Find indices where elements should be inserted to maintain order.

        Find the indices into a sorted array `self` (a) such that, if the
        corresponding elements in `value` were inserted before the indices,
        the order of `self` would be preserved.

        Assuming that `self` is sorted:

        ======  ================================
        `side`  returned index `i` satisfies
        ======  ================================
        left    ``self[i-1] < value <= self[i]``
        right   ``self[i-1] <= value < self[i]``
        ======  ================================

        Parameters
        ----------
        value : array-like, list or scalar
            Value(s) to insert into `self`.
        side : {'left', 'right'}, optional
            If 'left', the index of the first suitable location found is given.
            If 'right', return the last such index.  If there is no suitable
            index, return either 0 or N (where N is the length of `self`).
        sorter : 1-D array-like, optional
            Optional array of integer indices that sort array a into ascending
            order. They are typically the result of argsort.

        Returns
        -------
        array of ints or int
            If value is array-like, array of insertion points.
            If value is scalar, a single integer.

        See Also
        --------
        numpy.searchsorted : Similar method from NumPy.

        Examples
        --------
        >>> arr = pd.array([1, 2, 3, 5], dtype="int64[pyarrow]")
        >>> arr.searchsorted([4])
        array([3])
        """
        if self._hasna:
            raise ValueError(
                "searchsorted requires array to be sorted, which is impossible "
                "with NAs present."
            )
        if isinstance(value, ExtensionArray):
            value = value.astype(object)
        # Base class searchsorted would cast to object, which is *much* slower.
        dtype = None
        if (
            is_arrow_temporal_dtype(self.dtype)
            and self.dtype.pyarrow_dtype.unit == "ns"
        ):
            # np.array[datetime/timedelta].searchsorted(datetime/timedelta)
            # erroneously fails when numpy type resolution is nanoseconds
            dtype = object
        return self.to_numpy(dtype=dtype).searchsorted(value, side=side, sorter=sorter)

    def take(
        self,
        indices: TakeIndexer,
        allow_fill: bool = False,
        fill_value: Any = None,
    ) -> ArrowExtensionArray:
        """
        Take elements from an array.

        Parameters
        ----------
        indices : sequence of int or one-dimensional np.ndarray of int
            Indices to be taken.
        allow_fill : bool, default False
            How to handle negative values in `indices`.

            * False: negative values in `indices` indicate positional indices
              from the right (the default). This is similar to
              :func:`numpy.take`.

            * True: negative values in `indices` indicate
              missing values. These values are set to `fill_value`. Any other
              other negative values raise a ``ValueError``.

        fill_value : any, optional
            Fill value to use for NA-indices when `allow_fill` is True.
            This may be ``None``, in which case the default NA value for
            the type, ``self.dtype.na_value``, is used.

            For many ExtensionArrays, there will be two representations of
            `fill_value`: a user-facing "boxed" scalar, and a low-level
            physical NA value. `fill_value` should be the user-facing version,
            and the implementation should handle translating that to the
            physical version for processing the take if necessary.

        Returns
        -------
        ExtensionArray

        Raises
        ------
        IndexError
            When the indices are out of bounds for the array.
        ValueError
            When `indices` contains negative values other than ``-1``
            and `allow_fill` is True.

        See Also
        --------
        numpy.take
        api.extensions.take

        Notes
        -----
        ExtensionArray.take is called by ``Series.__getitem__``, ``.loc``,
        ``iloc``, when `indices` is a sequence of values. Additionally,
        it's called by :meth:`Series.reindex`, or any other method
        that causes realignment, with a `fill_value`.
        """
        indices_array = np.asanyarray(indices)

        if len(self._pa_array) == 0 and (indices_array >= 0).any():
            raise IndexError("cannot do a non-empty take")
        if indices_array.size > 0 and indices_array.max() >= len(self._pa_array):
            raise IndexError("out of bounds value in 'indices'.")

        if allow_fill:
            fill_mask = indices_array < 0
            if fill_mask.any():
                validate_indices(indices_array, len(self._pa_array))
                # TODO(ARROW-9433): Treat negative indices as NULL
                indices_array = pa.array(indices_array, mask=fill_mask)
                result = self._pa_array.take(indices_array)
                if isna(fill_value):
                    return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]
                # TODO: ArrowNotImplementedError: Function fill_null has no
                # kernel matching input types (array[string], scalar[string])
                result = self._from_pyarrow_array(result)
                result[fill_mask] = fill_value
                return result  # ty: ignore[unsound-return]
                # return type(self)(pc.fill_null(result, pa.scalar(fill_value)))
            else:
                # Nothing to fill
                return self._from_pyarrow_array(self._pa_array.take(indices))  # ty: ignore[unsound-return]
        else:  # allow_fill=False
            # TODO(ARROW-9432): Treat negative indices as indices from the right.
            if (indices_array < 0).any():
                # Don't modify in-place
                indices_array = np.copy(indices_array)
                indices_array[indices_array < 0] += len(self._pa_array)
            return self._from_pyarrow_array(self._pa_array.take(indices_array))  # ty: ignore[unsound-return]

    def _maybe_convert_datelike_array(self):
        """Maybe convert to a datelike array."""
        pa_type = self._pa_array.type
        if pa.types.is_timestamp(pa_type):
            return self._to_datetimearray()
        elif pa.types.is_duration(pa_type):
            return self._to_timedeltaarray()
        return self

    def _to_datetimearray(self) -> DatetimeArray:
        """Convert a pyarrow timestamp typed array to a DatetimeArray."""
        from pandas.core.arrays.datetimes import (
            DatetimeArray,
            tz_to_dtype,
        )

        pa_type = self._pa_array.type
        assert pa.types.is_timestamp(pa_type)
        np_dtype = np.dtype(f"M8[{pa_type.unit}]")
        dtype = tz_to_dtype(pa_type.tz, pa_type.unit)
        np_array = self._pa_array.to_numpy()
        np_array = np_array.astype(np_dtype, copy=False)
        return DatetimeArray._simple_new(np_array, dtype=dtype)

    def _to_timedeltaarray(self) -> TimedeltaArray:
        """Convert a pyarrow duration typed array to a TimedeltaArray."""
        from pandas.core.arrays.timedeltas import TimedeltaArray

        pa_type = self._pa_array.type
        assert pa.types.is_duration(pa_type)
        np_dtype = np.dtype(f"m8[{pa_type.unit}]")
        np_array = self._pa_array.to_numpy()
        np_array = np_array.astype(np_dtype, copy=False)
        return TimedeltaArray._simple_new(np_array, dtype=np_dtype)

    def _values_for_json(self) -> np.ndarray:
        if self.dtype.kind == "f":
            # Keep the float dtype so float32 is written as float32; NA and NaN
            # are both written as null
            return self.to_numpy(dtype=self.dtype.numpy_dtype, na_value=np.nan)
        if is_numeric_dtype(self.dtype):
            return np.asarray(self, dtype=object)
        return super()._values_for_json()

    def to_numpy(
        self,
        dtype: npt.DTypeLike | None = None,
        copy: bool = False,
        na_value: object = lib.no_default,
    ) -> np.ndarray:
        """
        Convert to a NumPy ndarray.

        This is similar to :meth:`numpy.asarray`, but may provide additional control
        over how the conversion is done.

        Parameters
        ----------
        dtype : str or numpy.dtype, optional
            The dtype to pass to :meth:`numpy.asarray`.
        copy : bool, default False
            Whether to ensure that the returned value is not a view on
            another array. ``copy=False`` avoids a copy when possible but
            does not guarantee a view.
        na_value : Any, optional
            The value to use for missing values. The default value depends
            on `dtype` and the type of the array.

        Returns
        -------
        numpy.ndarray
        """
        original_na_value = na_value
        if not is_arrow_temporal_dtype(self.dtype):
            # temporal data warns in DatetimeArray/TimedeltaArray.to_numpy below
            warn_unitless_to_numpy_dtype(dtype)
        dtype, na_value = to_numpy_dtype_inference(self, dtype, na_value, self._hasna)
        pa_type = self._pa_array.type
        if not self._hasna or isna(na_value) or pa.types.is_null(pa_type):
            data = self
        else:
            data = self.fillna(na_value)
            copy = False

        if is_arrow_temporal_dtype(self.dtype):
            # GH 55997
            if dtype != object and na_value is self.dtype.na_value:
                na_value = lib.no_default
            result = data._maybe_convert_datelike_array().to_numpy(
                dtype=dtype, na_value=na_value
            )
        elif pa.types.is_time(pa_type) or pa.types.is_date(pa_type):
            # convert to list of python datetime.time objects before
            # wrapping in ndarray
            result = np.array(list(data), dtype=dtype)
            if data._hasna:
                result[data.isna()] = na_value
        elif pa.types.is_null(pa_type):
            if dtype is not None and isna(na_value):
                na_value = None
            result = np.full(len(data), fill_value=na_value, dtype=dtype)
        elif not data._hasna or (
            pa.types.is_floating(pa_type)
            and (
                na_value is np.nan
                or (
                    original_na_value is lib.no_default
                    and is_float_dtype(dtype)
                    and is_nan_na()
                )
            )
        ):
            result = data._pa_array.to_numpy()
            if dtype is not None:
                result = result.astype(dtype, copy=False)
            if copy:
                result = result.copy()
        else:
            if dtype is None:
                empty = pa.array([], type=pa_type).to_numpy(zero_copy_only=False)
                if can_hold_element(empty, na_value):
                    dtype = empty.dtype
                else:
                    dtype = np.object_
            result = np.empty(len(data), dtype=dtype)
            mask = data.isna()
            result[mask] = na_value
            result[~mask] = data[~mask]._pa_array.to_numpy()  # ty: ignore[missing-union-attribute]
        return result

    def duplicated(
        self, keep: Literal["first", "last", False] = "first"
    ) -> npt.NDArray[np.bool_]:
        """
        Return boolean ndarray denoting duplicate values.

        Parameters
        ----------
        keep : {'first', 'last', False}, default 'first'
            - ``first`` : Mark duplicates as ``True`` except for the first occurrence.
            - ``last`` : Mark duplicates as ``True`` except for the last occurrence.
            - False : Mark all duplicates as ``True``.

        Returns
        -------
        ndarray[bool]
            With true in indices where elements are duplicated and false otherwise.

        See Also
        --------
        DataFrame.duplicated : Return boolean Series denoting
            duplicate rows.
        Series.duplicated : Indicate duplicate Series values.
        api.extensions.ExtensionArray.unique : Compute the ExtensionArray
            of unique values.

        Examples
        --------
        >>> pd.array([1, 1, 2, 3, 3], dtype="int64[pyarrow]").duplicated()
        array([False,  True, False, False,  True])
        """
        pa_type = self._pa_array.type
        if pa.types.is_floating(pa_type) or pa.types.is_integer(pa_type):
            values = self.to_numpy(na_value=0)
        elif pa.types.is_boolean(pa_type):
            values = self.to_numpy(na_value=False)
        elif pa.types.is_temporal(pa_type):
            if pa_type.bit_width == 32:
                pa_type = pa.int32()
            else:
                pa_type = pa.int64()
            arr = self.astype(ArrowDtype(pa_type))
            values = arr.to_numpy(na_value=0)
        else:
            # factorize the values to avoid the performance penalty of
            # converting to object dtype
            values = self.factorize()[0]

        mask = self.isna() if self._hasna else None
        return algos.duplicated(values, keep=keep, mask=mask)

    def unique(self) -> Self:
        """
        Compute the ArrowExtensionArray of unique values.

        Returns
        -------
        ArrowExtensionArray
        """
        pa_result = pc.unique(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(pa_result)  # ty: ignore[unsound-return]

    def _unique_by_run_ends(self) -> Self | None:
        """
        Compute the unique values by collapsing runs of equal adjacent values.

        Faster than :meth:`unique` (no hash table), but only correct when
        equal values are adjacent, e.g. for sorted input.

        Returns None, so callers fall back to :meth:`unique`, if Arrow lacks a
        kernel for the type, the values are too large, or the runs are not
        strictly increasing (unsorted input, NA, or mixed -0.0 and 0.0).

        Returns
        -------
        ArrowExtensionArray or None
        """

        def strictly_increasing(arr: pa.Array) -> bool:
            return pc.all(pc.less(arr[:-1], arr[1:])).as_py() is True  # ty: ignore[missing-attribute]

        pa_array = self._pa_array
        try:
            values = (
                pa_array.chunk(0)
                if pa_array.num_chunks == 1
                else pa_array.combine_chunks()
            )
            # pc.all skips nulls, which could hide duplicates around them
            has_null = values.null_count > 0
            # strictly increasing values are already unique
            if has_null or not strictly_increasing(values):
                values = pc.run_end_encode(values).values  # ty: ignore[missing-attribute]
                if len(values) > 1 and (has_null or not strictly_increasing(values)):
                    return None
        except (pa.ArrowNotImplementedError, pa.ArrowInvalid):
            # no kernel for this type, or offset / run end overflow
            return None
        return self._from_pyarrow_array(values)  # ty: ignore[unsound-return]

    def value_counts(self, dropna: bool = True) -> Series:
        """
        Return a Series containing counts of each unique value.

        Parameters
        ----------
        dropna : bool, default True
            Don't include counts of missing values.

        Returns
        -------
        counts : Series

        See Also
        --------
        Series.value_counts
        """
        from pandas import (
            Index,
            Series,
        )

        data = self._pa_array
        vc = data.value_counts()

        values = vc.field(0)
        counts = vc.field(1)
        if dropna and data.null_count > 0:
            mask = values.is_valid()
            values = values.filter(mask)
            counts = counts.filter(mask)

        counts = ArrowExtensionArray(counts)

        index = Index(self._from_pyarrow_array(values), copy=False)

        return Series(counts, index=index, name="count", copy=False)

    @classmethod
    def _concat_same_type(cls, to_concat, axis: AxisInt = 0) -> Self:
        """
        Concatenate multiple ArrowExtensionArrays.

        Parameters
        ----------
        to_concat : sequence of ArrowExtensionArrays
        axis : int, default 0
            Must be 0 or -1; ArrowExtensionArray is 1D-only.

        Returns
        -------
        ArrowExtensionArray
        """
        if axis not in (0, -1):
            raise ValueError(f"axis {axis} is out of bounds for array of dimension 1")
        chunks = [array for ea in to_concat for array in ea._pa_array.iterchunks()]
        if to_concat[0].dtype == "string":
            # StringDtype has no attribute pyarrow_dtype
            pa_dtype = pa.large_string()
        else:
            pa_dtype = to_concat[0].dtype.pyarrow_dtype
        arr = pa.chunked_array(chunks, type=pa_dtype)
        return to_concat[0]._from_pyarrow_array(arr)  # ty: ignore[unsound-return]

    def _accumulate(
        self, name: str, *, skipna: bool = True, **kwargs
    ) -> ArrowExtensionArray | ExtensionArray:
        """
        Return an ExtensionArray performing an accumulation operation.

        The underlying data type might change.

        Parameters
        ----------
        name : str
            Name of the function, supported values are:
            - cummin
            - cummax
            - cumsum
            - cumprod
        skipna : bool, default True
            If True, skip NA values.
        **kwargs
            Additional keyword arguments passed to the accumulation function.
            Currently, there is no supported kwarg.

        Returns
        -------
        array

        Raises
        ------
        NotImplementedError : subclass does not define accumulations
        """
        if is_string_dtype(self):
            return self._str_accumulate(name=name, skipna=skipna, **kwargs)

        pyarrow_name = {
            "cummax": "cumulative_max",
            "cummin": "cumulative_min",
            "cumprod": "cumulative_prod_checked",
            "cumsum": "cumulative_sum_checked",
        }.get(name, name)
        pyarrow_meth = getattr(pc, pyarrow_name, None)
        if pyarrow_meth is None:
            return super()._accumulate(name, skipna=skipna, **kwargs)

        data_to_accum = self._pa_array

        pa_dtype = data_to_accum.type

        convert_to_int = (
            pa.types.is_temporal(pa_dtype) and name in ["cummax", "cummin"]
        ) or (pa.types.is_duration(pa_dtype) and name == "cumsum")

        if convert_to_int:
            if pa_dtype.bit_width == 32:
                data_to_accum = data_to_accum.cast(pa.int32())
            else:
                data_to_accum = data_to_accum.cast(pa.int64())

        if name in ("cummax", "cummin") and pa.types.is_floating(data_to_accum.type):
            kwargs["start"] = float("-inf") if name == "cummax" else float("inf")

        try:
            result = pyarrow_meth(data_to_accum, skip_nulls=skipna, **kwargs)
        except pa.ArrowNotImplementedError as err:
            msg = REDUCTION_MESSAGE.format(dtype=self.dtype, name=name)
            raise TypeError(msg) from err

        if convert_to_int:
            result = result.cast(pa_dtype)

        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def _str_accumulate(
        self, name: str, *, skipna: bool = True, **kwargs
    ) -> ArrowExtensionArray | ExtensionArray:
        """
        Accumulate implementation for strings, see `_accumulate` docstring for details.

        pyarrow.compute does not implement these methods for strings.
        """
        if name == "cumprod":
            msg = REDUCTION_MESSAGE.format(dtype=self.dtype, name=name)
            raise TypeError(msg)

        # We may need to strip out trailing NA values
        tail: pa.array | None = None
        na_mask: pa.array | None = None
        pa_array = self._pa_array
        np_func = {
            "cumsum": np.cumsum,
            "cummin": np.minimum.accumulate,
            "cummax": np.maximum.accumulate,
        }[name]

        if self._hasna:
            na_mask = pc.is_null(pa_array)  # ty: ignore[missing-attribute]
            if pc.all(na_mask) == pa.scalar(True):  # ty: ignore[missing-attribute]
                return self._from_pyarrow_array(pa_array)  # ty: ignore[unsound-return]
            if skipna:
                if name == "cumsum":
                    pa_array = _safe_fill_null(pa_array, "")
                else:
                    # We can retain the running min/max by forward/backward filling.
                    pa_array = pc.fill_null_forward(pa_array)  # ty: ignore[missing-attribute]
                    pa_array = pc.fill_null_backward(pa_array)  # ty: ignore[missing-attribute]
            else:
                # When not skipping NA values, the result should be null from
                # the first NA value onward.
                idx = pc.index(na_mask, True).as_py()
                tail = pa.nulls(len(pa_array) - idx, type=pa_array.type)
                pa_array = pa_array[:idx]

        # error: Cannot call function of unknown type
        pa_result = pa.array(np_func(pa_array), type=pa_array.type)  # type: ignore[operator]

        if tail is not None:
            pa_result = pa.concat_arrays([pa_result, tail])
        elif na_mask is not None:
            pa_result = pc.if_else(na_mask, None, pa_result)  # ty: ignore[missing-attribute]

        result = self._from_pyarrow_array(pa_result)
        return result  # ty: ignore[unsound-return]

    def _reduce_pyarrow(self, name: str, *, skipna: bool = True, **kwargs) -> pa.Scalar:
        """
        Return a pyarrow scalar result of performing the reduction operation.

        Parameters
        ----------
        name : str
            Name of the function, supported values are:
            { any, all, min, max, sum, mean, median, prod,
            std, var, sem, kurt, skew }.
        skipna : bool, default True
            If True, skip NaN values.
        **kwargs
            Additional keyword arguments passed to the reduction function.
            Currently, `ddof` is the only supported kwarg.

        Returns
        -------
        pyarrow scalar

        Raises
        ------
        TypeError : subclass does not define reductions
        """
        pa_type = self._pa_array.type

        data_to_reduce = self._pa_array

        if name == "count":
            return self.count()

        elif name in ["skew", "kurt"] and (
            pa.types.is_integer(pa_type)
            or pa.types.is_floating(pa_type)
            or pa.types.is_decimal(pa_type)
        ):
            # pyarrow's kernels lose precision, giving garbage instead of NaN
            #  for constant input, so use the same path as the masked arrays
            values = data_to_reduce.cast(pa.float64(), safe=False).to_numpy()
            op = getattr(nanops, f"nan{name}")
            result = op(values, skipna=skipna, mask=self.isna())
            return pa.scalar(result, type=pa.float64(), from_pandas=True)

        elif name in ["any", "all"] and (
            pa.types.is_integer(pa_type)
            or pa.types.is_floating(pa_type)
            or pa.types.is_duration(pa_type)
            or pa.types.is_decimal(pa_type)
        ):
            # pyarrow only supports any/all for boolean dtype, we allow
            #  for other dtypes, matching our non-pyarrow behavior

            if pa.types.is_duration(pa_type):
                data_to_cmp = self._pa_array.cast(pa.int64())
            else:
                data_to_cmp = self._pa_array

            not_eq = pc.not_equal(data_to_cmp, 0)  # ty: ignore[missing-attribute]
            data_to_reduce = not_eq

        elif name in ["min", "max", "sum"] and pa.types.is_duration(pa_type):
            data_to_reduce = self._pa_array.cast(pa.int64())

        elif name in ["median", "mean", "std", "sem"] and pa.types.is_temporal(pa_type):
            nbits = pa_type.bit_width
            if name in ["std", "sem"] and pa.types.is_date32(pa_type):
                # compute in seconds, the unit of the result
                seconds = self._pa_array.cast(pa.timestamp("s"))
                data_to_reduce = seconds.cast(pa.int64())
            elif nbits == 32:
                data_to_reduce = self._pa_array.cast(pa.int32())
            else:
                data_to_reduce = self._pa_array.cast(pa.int64())

        if name == "sem":

            def pyarrow_meth(data, skip_nulls, **kwargs):
                numerator = pc.stddev(data, skip_nulls=skip_nulls, **kwargs)  # ty: ignore[missing-attribute]
                denominator = pc.sqrt_checked(pc.count(self._pa_array))  # ty: ignore[missing-attribute]
                return pc.divide_checked(numerator, denominator)  # ty: ignore[missing-attribute]

        elif name == "sum" and (
            pa.types.is_string(pa_type) or pa.types.is_large_string(pa_type)
        ):

            def pyarrow_meth(data, skip_nulls, min_count=0):  # type: ignore[misc]
                mask = pc.is_null(data) if data.null_count > 0 else None  # ty: ignore[missing-attribute]
                if skip_nulls:
                    if min_count > 0 and check_below_min_count(
                        (len(data),),
                        None if mask is None else mask.to_numpy(),
                        min_count,
                    ):
                        return pa.scalar(None, type=data.type)
                    if data.null_count > 0:
                        # binary_join returns null if there is any null ->
                        # have to filter out any nulls
                        data = data.filter(pc.invert(mask))  # ty: ignore[missing-attribute]
                elif mask is not None or check_below_min_count(
                    (len(data),), None, min_count
                ):
                    return pa.scalar(None, type=data.type)

                if pa.types.is_large_string(data.type):
                    # binary_join only supports string, not large_string
                    data = data.cast(pa.string())
                data_list = pa.ListArray.from_arrays(
                    [0, len(data)], data.combine_chunks()
                )[0]
                return pc.binary_join(data_list, "")  # ty: ignore[missing-attribute]
        elif name in ["argmin", "argmax"]:
            return super()._reduce(name, skipna=skipna, **kwargs)

        else:
            pyarrow_name = {
                "median": "quantile",
                "prod": "product",
                "std": "stddev",
                "var": "variance",
                "kurt": "kurtosis",
            }.get(name, name)
            # error: Incompatible types in assignment
            # (expression has type "Optional[Any]", variable has type
            # "Callable[[Any, Any, KwArg(Any)], Any]")
            pyarrow_meth = getattr(pc, pyarrow_name, None)  # type: ignore[assignment]
            if pyarrow_meth is None:
                raise TypeError(REDUCTION_MESSAGE.format(dtype=self.dtype, name=name))

        # GH51624: pyarrow defaults to min_count=1, pandas behavior is min_count=0
        if name in ["any", "all", "sum", "prod"] and "min_count" not in kwargs:
            kwargs["min_count"] = 0
        elif name == "median":
            # GH 52679: Use quantile instead of approximate_median
            kwargs["q"] = 0.5
        elif name in ["std", "var", "sem"] and "ddof" not in kwargs:
            # pyarrow defaults to ddof=0, pandas behavior is ddof=1
            kwargs["ddof"] = 1

        try:
            result = pyarrow_meth(data_to_reduce, skip_nulls=skipna, **kwargs)
        except (AttributeError, NotImplementedError, TypeError) as err:
            msg = (
                REDUCTION_MESSAGE.format(dtype=self.dtype, name=name)
                + f" with pyarrow version {pa.__version__}. '{name}' may be "
                "supported by upgrading pyarrow."
            )
            raise TypeError(msg) from err
        if name == "median":
            # GH 52679: Use quantile instead of approximate_median; returns array
            result = result[0]

        if name in ["min", "max", "sum"] and pa.types.is_duration(pa_type):
            result = result.cast(pa_type)
        if name in ["median", "mean"] and pa.types.is_temporal(pa_type):
            nbits = pa_type.bit_width
            if nbits == 32:
                result = result.cast(pa.int32(), safe=False)
            else:
                result = result.cast(pa.int64(), safe=False)
            result = result.cast(pa_type)
        if name in ["std", "sem"] and pa.types.is_temporal(pa_type):
            result = result.cast(pa.int64(), safe=False)
            if pa.types.is_duration(pa_type):
                result = result.cast(pa_type)
            elif pa.types.is_time(pa_type):
                result = result.cast(pa.duration(pa_type.unit))
            elif pa.types.is_date32(pa_type):
                # computed in seconds, the closest available unit
                result = result.cast(pa.duration("s"))
            elif pa.types.is_date64(pa_type):
                # the result is in milliseconds, the storage unit
                result = result.cast(pa.duration("ms"))
            else:
                # i.e. timestamp
                result = result.cast(pa.duration(pa_type.unit))

        return result

    def _reduce(
        self,
        name: str,
        *,
        skipna: bool = True,
        keepdims: bool = False,
        axis: AxisInt | None = 0,
        **kwargs,
    ):
        """
        Return a scalar result of performing the reduction operation.

        Parameters
        ----------
        name : str
            Name of the function, supported values are:
            { any, all, min, max, sum, mean, median, prod,
            std, var, sem, kurt, skew }.
        skipna : bool, default True
            If True, skip NaN values.
        axis : int or None, default 0
            The axis to reduce over; for a 1-D array this must be 0 or None.
        **kwargs
            Additional keyword arguments passed to the reduction function.
            Currently, `ddof` is the only supported kwarg.

        Returns
        -------
        scalar

        Raises
        ------
        TypeError : subclass does not define reductions
        """
        nv.validate_minmax_axis(axis, self.ndim)
        result = self._reduce_calc(name, skipna=skipna, keepdims=keepdims, **kwargs)
        if isinstance(result, pa.Array):
            return self._from_pyarrow_array(result)
        else:
            return result

    def _reduce_calc(
        self, name: str, *, skipna: bool = True, keepdims: bool = False, **kwargs
    ):
        pa_result = self._reduce_pyarrow(name, skipna=skipna, **kwargs)

        if keepdims:
            if isinstance(pa_result, pa.Scalar):
                result = pa.array([pa_result.as_py()], type=pa_result.type)
            else:
                result = pa.array(
                    [pa_result],
                    type=to_pyarrow_type(infer_dtype_from_scalar(pa_result)[0]),
                )
            return result

        if pc.is_null(pa_result).as_py():  # ty: ignore[missing-attribute]
            return self.dtype.na_value
        elif isinstance(pa_result, pa.Scalar):
            result = pa_result.as_py()
            pa_type = pa_result.type
            if pa.types.is_duration(pa_type) and pa_type.unit != "ns":
                return Timedelta(result).as_unit(pa_type.unit)
            elif pa.types.is_timestamp(pa_type) and pa_type.unit != "ns":
                return Timestamp(result).as_unit(pa_type.unit)
            return result
        else:
            return pa_result

    def sum(
        self,
        *,
        skipna: bool = True,
        min_count: int = 0,
        axis: AxisInt | None = 0,
        **kwargs,
    ):
        nv.validate_sum((), kwargs)
        min_count = validate_min_count(min_count)
        return self._reduce("sum", skipna=skipna, min_count=min_count, axis=axis)

    def min(
        self,
        *,
        skipna: bool = True,
        axis: AxisInt | None = 0,
        **kwargs,
    ):
        nv.validate_min((), kwargs)
        return self._reduce("min", skipna=skipna, axis=axis)

    def max(
        self,
        *,
        skipna: bool = True,
        axis: AxisInt | None = 0,
        **kwargs,
    ):
        nv.validate_max((), kwargs)
        return self._reduce("max", skipna=skipna, axis=axis)

    def mean(
        self,
        *,
        skipna: bool = True,
        axis: AxisInt | None = 0,
        **kwargs,
    ):
        nv.validate_mean((), kwargs)
        return self._reduce("mean", skipna=skipna, axis=axis)

    def sem(
        self,
        *,
        skipna: bool = True,
        axis: AxisInt | None = 0,
        ddof: int = 1,
        **kwargs,
    ):
        nv.validate_stat_ddof_func((), kwargs, fname="sem")
        return self._reduce("sem", skipna=skipna, ddof=ddof, axis=axis)

    def skew(
        self,
        *,
        skipna: bool = True,
        axis: AxisInt | None = 0,
        **kwargs,
    ):
        nv.validate_stat_ddof_func((), kwargs, fname="skew")
        return self._reduce("skew", skipna=skipna, axis=axis)

    def kurt(
        self,
        *,
        skipna: bool = True,
        axis: AxisInt | None = 0,
        **kwargs,
    ):
        nv.validate_stat_ddof_func((), kwargs, fname="kurt")
        return self._reduce("kurt", skipna=skipna, axis=axis)

    def median(
        self,
        *,
        skipna: bool = True,
        axis: AxisInt | None = 0,
        **kwargs,
    ):
        nv.validate_median((), kwargs)
        return self._reduce("median", skipna=skipna, axis=axis)

    def var(
        self,
        *,
        skipna: bool = True,
        axis: AxisInt | None = 0,
        ddof: int = 1,
        **kwargs,
    ):
        nv.validate_stat_ddof_func((), kwargs, fname="var")
        return self._reduce("var", skipna=skipna, ddof=ddof, axis=axis)

    def std(
        self,
        *,
        skipna: bool = True,
        axis: AxisInt | None = 0,
        ddof: int = 1,
        **kwargs,
    ):
        nv.validate_stat_ddof_func((), kwargs, fname="std")
        return self._reduce("std", skipna=skipna, ddof=ddof, axis=axis)

    def prod(
        self,
        *,
        skipna: bool = True,
        min_count: int = 0,
        axis: AxisInt | None = 0,
        **kwargs,
    ):
        nv.validate_prod((), kwargs)
        min_count = validate_min_count(min_count)
        return self._reduce("prod", skipna=skipna, min_count=min_count, axis=axis)

    def _explode(self):
        """
        See Series.explode.__doc__.
        """
        # child class explode method supports only list types; return
        # default implementation for non list types.
        if not hasattr(self.dtype, "pyarrow_dtype") or (
            not pa.types.is_list(self.dtype.pyarrow_dtype)
            and not pa.types.is_large_list(self.dtype.pyarrow_dtype)
        ):
            return super()._explode()
        values = self
        counts = pa.compute.list_value_length(values._pa_array)  # ty: ignore[missing-attribute]
        counts = counts.fill_null(1).to_numpy()
        fill_value = pa.scalar([None], type=self._pa_array.type)
        mask = counts == 0
        if mask.any():
            # pc.if_else here is similar to `values[mask] = fill_value`
            #  but this avoids an object-dtype round-trip.
            pa_values = pc.if_else(~mask, values._pa_array, fill_value)  # ty: ignore[missing-attribute]
            values = self._from_pyarrow_array(pa_values)
            counts = counts.copy()
            counts[mask] = 1
        values = values.fillna(fill_value)
        values = self._from_pyarrow_array(pa.compute.list_flatten(values._pa_array))  # ty: ignore[missing-attribute]
        return values, counts

    def __setitem__(self, key, value) -> None:
        """Set one or more values inplace.

        Parameters
        ----------
        key : int, ndarray, or slice
            When called from, e.g. ``Series.__setitem__``, ``key`` will be
            one of

            * scalar int
            * ndarray of integers.
            * boolean ndarray
            * slice object

        value : ExtensionDtype.type, Sequence[ExtensionDtype.type], or object
            value or values to be set of ``key``.

        Returns
        -------
        None
        """
        if self._readonly:
            raise ValueError("Cannot modify read-only array")

        # GH50085: unwrap 1D indexers
        if isinstance(key, tuple) and len(key) == 1:
            key = key[0]

        key = check_array_indexer(self, key)
        value = self._validate_setitem_value(value)

        if com.is_null_slice(key):
            # fast path (GH50248)
            if (
                isinstance(value, (pa.Array, pa.ChunkedArray))
                and value.type == self._pa_array.type
                and len(value) == len(self)
            ):
                # GH#67990 this adopts ``value`` as our backing array, so copy
                #  first if the caller may still own and mutate its buffers.
                if _boxing_may_borrow_memory(value.type):
                    value = _copy_pyarrow_buffers(value)
                data = value
            else:
                data = self._if_else(True, value, self._pa_array)

        elif is_integer(key):
            # fast path
            key = cast("int", key)
            n = len(self)
            if key < 0:
                key += n
            if not 0 <= key < n:
                raise IndexError(
                    f"index {key} is out of bounds for axis 0 with size {n}"
                )
            if isinstance(value, pa.Scalar):
                value = value.as_py()
            elif is_list_like(value):
                raise ValueError("Length of indexer and values mismatch")
            chunks = [
                *self._pa_array[:key].chunks,
                pa.array([value], type=self._pa_array.type, from_pandas=is_nan_na()),
                *self._pa_array[key + 1 :].chunks,
            ]
            data = pa.chunked_array(chunks).combine_chunks()

        elif is_bool_dtype(key):
            key = np.asarray(key, dtype=np.bool_)
            data = self._replace_with_mask(self._pa_array, key, value)

        elif is_scalar(value) or isinstance(value, pa.Scalar):
            mask = np.zeros(len(self), dtype=np.bool_)
            mask[key] = True
            data = self._if_else(mask, value, self._pa_array)

        else:
            indices = np.arange(len(self))[key]
            if len(indices) != len(value):
                raise ValueError("Length of indexer and values mismatch")
            if len(indices) == 0:
                return
            # GH#58530 dedup repeated keys; keep the last value like numpy, GH#53996
            _, rev_pos = np.unique(indices[::-1], return_index=True)
            last_pos = len(indices) - 1 - rev_pos
            indices = indices[last_pos]
            value = value.take(last_pos)
            mask = np.zeros(len(self), dtype=np.bool_)
            mask[indices] = True
            data = self._replace_with_mask(self._pa_array, mask, value)

        if isinstance(data, pa.Array):
            data = pa.chunked_array([data])
        self._pa_array = data
        # Invalidate any cache_readonly properties that depend on _pa_array
        self._cache.clear()

    def _rank_calc(
        self,
        *,
        axis: AxisInt = 0,
        method: RankMethod = "average",
        na_option: RankNaOption = "keep",
        ascending: bool = True,
        pct: bool = False,
    ):
        if axis == 0:
            try:
                return self._rank_pyarrow(
                    method=method, na_option=na_option, ascending=ascending, pct=pct
                )
            except pa.ArrowNotImplementedError:
                # pyarrow cannot rank some types, e.g. lists; rank the Python
                #  objects instead, which for lists compare lexicographically
                values = construct_1d_object_array_from_listlike(
                    self._pa_array.to_pylist()
                )
                ranked = algos.rank(
                    values,
                    method=method,
                    na_option=na_option,
                    ascending=ascending,
                    pct=pct,
                    mask=self.isna() if self._hasna else None,
                )
        else:
            ranked = super()._rank(
                axis=axis,
                method=method,
                na_option=na_option,
                ascending=ascending,
                pct=pct,
            )
        # keep dtypes consistent with _rank_pyarrow
        if method == "average" or pct:
            pa_type = pa.float64()
        else:
            pa_type = pa.uint64()
        return pa.array(ranked, type=pa_type, from_pandas=is_nan_na())

    def _rank_pyarrow(
        self,
        *,
        method: RankMethod,
        na_option: RankNaOption,
        ascending: bool,
        pct: bool,
    ):
        data = self._pa_array.combine_chunks()
        order = "ascending" if ascending else "descending"
        null_placement = "at_start" if na_option == "top" else "at_end"
        tiebreaker = "min" if method == "average" else method

        rank_kwargs: dict[str, Any]
        if pa_version_under25p0:
            rank_kwargs = {"sort_keys": order, "null_placement": null_placement}
        else:
            # pyarrow 25 deprecated the null_placement keyword in favor of
            # specifying it per sort key
            rank_kwargs = {"sort_keys": [("", order, null_placement)]}

        result = pc.rank(data, tiebreaker=tiebreaker, **rank_kwargs)  # ty: ignore[missing-attribute]

        if na_option == "keep":
            mask = pc.is_null(self._pa_array)  # ty: ignore[missing-attribute]
            null = pa.scalar(None, type=result.type)
            result = pc.if_else(mask, null, result)  # ty: ignore[missing-attribute]

        if method == "average":
            result_max = pc.rank(data, tiebreaker="max", **rank_kwargs)  # ty: ignore[missing-attribute]
            result_max = result_max.cast(pa.float64())
            result_min = result.cast(pa.float64())
            result = pc.divide(pc.add(result_min, result_max), 2)  # ty: ignore[missing-attribute]

        if pct:
            if not pa.types.is_floating(result.type):
                result = result.cast(pa.float64())
            if method == "dense":
                divisor = pc.max(result)  # ty: ignore[missing-attribute]
            else:
                divisor = pc.count(result)  # ty: ignore[missing-attribute]
            result = pc.divide(result, divisor)  # ty: ignore[missing-attribute]

        return result

    @property
    def _is_monotonic_increasing(self) -> bool:
        pa_array = self._pa_array
        if pa_array.null_count > 0:
            return False
        if len(pa_array) <= 1:
            return True
        try:
            return pc.all(pc.greater_equal(pa_array[1:], pa_array[:-1])).as_py()  # ty: ignore[missing-attribute, unsound-return]
        except pa.ArrowNotImplementedError:
            # If the type doesn't support comparison, e.g. list types
            return False

    @property
    def _is_monotonic_decreasing(self) -> bool:
        pa_array = self._pa_array
        if pa_array.null_count > 0:
            return False
        if len(pa_array) <= 1:
            return True
        try:
            return pc.all(pc.less_equal(pa_array[1:], pa_array[:-1])).as_py()  # ty: ignore[missing-attribute, unsound-return]
        except pa.ArrowNotImplementedError:
            # If the type doesn't support comparison, e.g. list types
            return False

    def _rank(
        self,
        *,
        axis: AxisInt = 0,
        method: RankMethod = "average",
        na_option: RankNaOption = "keep",
        ascending: bool = True,
        pct: bool = False,
    ) -> Self:
        """
        See Series.rank.__doc__.
        """
        return self._convert_rank_result(
            self._rank_calc(
                axis=axis,
                method=method,
                na_option=na_option,
                ascending=ascending,
                pct=pct,
            )
        )  # ty: ignore[unsound-return]

    def _quantile(self, qs: npt.NDArray[np.float64], interpolation: str) -> Self:
        """
        Compute the quantiles of self for each quantile in `qs`.

        Parameters
        ----------
        qs : np.ndarray[float64]
        interpolation: str

        Returns
        -------
        same type as self
        """
        pa_dtype = self._pa_array.type

        data = self._pa_array
        mask = self.isna()
        if (
            pa.types.is_temporal(pa_dtype)
            and pa_dtype.bit_width == 64
            and interpolation in ["linear", "midpoint"]
            and not mask.all()
        ):
            # GH#49110 pc.quantile goes through float64, which loses precision;
            #  reuse the exact numpy datetime path on the int64 values
            values = pc.fill_null(data.cast(pa.int64()), 0).to_numpy()
            res = quantile_with_mask(
                values.view("M8[ns]"),
                mask,
                np.datetime64("NaT", "ns"),
                qs,
                interpolation,
            )
            return self._from_pyarrow_array(pa.array(res.view("i8")).cast(pa_dtype))  # ty: ignore[unsound-return]

        if pa.types.is_temporal(pa_dtype):
            # https://github.com/apache/arrow/issues/33769 in these cases
            #  we can cast to ints and back
            nbits = pa_dtype.bit_width
            if nbits == 32:
                data = data.cast(pa.int32())
            else:
                data = data.cast(pa.int64())

        result = pc.quantile(data, q=qs, interpolation=interpolation)  # ty: ignore[missing-attribute]

        if pa.types.is_temporal(pa_dtype):
            if pa.types.is_floating(result.type):
                result = pc.floor(result)  # ty: ignore[missing-attribute]
            nbits = pa_dtype.bit_width
            if nbits == 32:
                result = result.cast(pa.int32())
            else:
                result = result.cast(pa.int64())
            result = result.cast(pa_dtype)

        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def _mode(self, dropna: bool = True) -> Self:
        """
        Returns the mode(s) of the ExtensionArray.

        Always returns `ExtensionArray` even if only one value.

        Parameters
        ----------
        dropna : bool, default True
            Don't consider counts of NA values.

        Returns
        -------
        same type as self
            Sorted, if possible.
        """
        pa_type = self._pa_array.type
        if pa.types.is_temporal(pa_type):
            nbits = pa_type.bit_width
            if nbits == 32:
                data = self._pa_array.cast(pa.int32())
            elif nbits == 64:
                data = self._pa_array.cast(pa.int64())
            else:
                raise NotImplementedError(pa_type)
        else:
            data = self._pa_array

        if dropna:
            data = data.drop_null()

        res = pc.value_counts(data)  # ty: ignore[missing-attribute]
        most_common = res.field("values").filter(
            pc.equal(res.field("counts"), pc.max(res.field("counts")))  # ty: ignore[missing-attribute]
        )

        if pa.types.is_temporal(pa_type):
            most_common = most_common.cast(pa_type)

        most_common = most_common.take(pc.array_sort_indices(most_common))  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(most_common)  # ty: ignore[unsound-return]

    def _validate_setitem_value(self, value):
        """Maybe convert value to be pyarrow compatible."""
        pa_type = self._pa_array.type
        if pa.types.is_integer(pa_type):
            # GH#68638 pyarrow truncates the fractional part instead of refusing
            #  the value; the masked dtypes raise. Its safe cast catches a numpy
            #  array but not a list, so list-likes are checked here too
            value = lib.item_from_zerodim(value)
            bad = _first_truncated_to_integer(value)
            if bad is not None:
                raise TypeError(
                    INVALID_SETITEM_VALUE.format(value=bad, dtype=self.dtype)
                )
        self_temporal = _is_temporal_pa_type(pa_type)
        if self_temporal is not None:
            value_temporal = _is_temporal_value(value)
            if value_temporal is not None and value_temporal != self_temporal:
                # an all-NA value carries nothing to reinterpret; only the
                #  temporal direction is rejected, matching int64/Int64, see
                #  test_setitem_all_na_temporal_array_still_raises
                if value_temporal or not _is_all_na(value):
                    msg = INVALID_SETITEM_VALUE.format(value=value, dtype=self.dtype)
                    raise TypeError(msg)
                if is_list_like(value) and getattr(value, "ndim", 1) == 1:
                    # _box_pa would still cast, and e.g. double -> timestamp has
                    #  no cast kernel. len() is the element count only for a 1-D
                    #  value, so anything else stays with _box_pa
                    return pa.nulls(len(value), type=pa_type)  # ty: ignore[invalid-argument-type]
        try:
            value = self._box_pa(value, pa_type)
        except pa.ArrowTypeError as err:
            msg = INVALID_SETITEM_VALUE.format(value=value, dtype=self.dtype)
            raise TypeError(msg) from err
        return value

    def interpolate(
        self,
        *,
        method: InterpolateOptions,
        axis: int,
        index,
        limit,
        limit_direction,
        limit_area,
        copy: bool,
        **kwargs,
    ) -> Self:
        """
        See NDFrame.interpolate.__doc__.
        """
        # NB: we return type(self) even if copy=False
        if not self.dtype._is_numeric:
            raise TypeError(f"Cannot interpolate with {self.dtype} dtype")

        # GH#65345: a pyarrow-native fast path for
        # method="linear"/limit_direction="forward" was removed here because
        # it only handled isolated NAs (leaving consecutive and trailing NAs
        # unfilled), truncated interpolated values for integer dtypes, and
        # did not upcast to float64 like the general path below.

        mask = self.isna()
        if self.dtype.kind == "f":
            data = self._pa_array.to_numpy()
        elif self.dtype.kind in "iu":
            data = self.to_numpy(dtype="f8", na_value=0.0)
        else:
            raise NotImplementedError(
                f"interpolate is not implemented for dtype={self.dtype}"
            )

        missing.interpolate_2d_inplace(
            data,
            method=method,
            axis=0,
            index=index,
            limit=limit,
            limit_direction=limit_direction,
            limit_area=limit_area,
            mask=mask,
            **kwargs,
        )
        return self._from_pyarrow_array(self._box_pa_array(pa.array(data, mask=mask)))  # ty: ignore[unsound-return]

    @classmethod
    def _if_else(
        cls,
        cond: npt.NDArray[np.bool_] | bool,
        left: ArrayLike | Scalar,
        right: ArrayLike | Scalar,
    ) -> pa.Array:
        """
        Choose values based on a condition.

        Analogous to pyarrow.compute.if_else, with logic
        to fallback to numpy for unsupported types.

        Parameters
        ----------
        cond : npt.NDArray[np.bool_] or bool
        left : ArrayLike | Scalar
        right : ArrayLike | Scalar

        Returns
        -------
        pa.Array
        """

        # TODO: Remove this part when pa.if_else is fixed (GH#64320)
        def _maybe_combine(arr):
            if not isinstance(arr, pa.ChunkedArray) or not _is_varbinary_type(arr.type):
                return arr
            if not any(chunk.offset != 0 for chunk in arr.chunks):
                return arr
            try:
                return arr.combine_chunks()
            except (pa.ArrowInvalid, pa.ArrowCapacityError, MemoryError):
                return None

        left_c, right_c = _maybe_combine(left), _maybe_combine(right)
        if left_c is not None and right_c is not None:
            try:
                return pc.if_else(cond, left_c, right_c)  # ty: ignore[missing-attribute]
            except pa.ArrowNotImplementedError:
                pass
        if left_c is not None:
            left = left_c
        if right_c is not None:
            right = right_c

        def _to_numpy_and_type(value) -> tuple[np.ndarray, pa.DataType | None]:
            if isinstance(value, (pa.Array, pa.ChunkedArray)):
                pa_type = value.type
            elif isinstance(value, pa.Scalar):
                pa_type = value.type
                value = value.as_py()
            else:
                pa_type = None
            return np.array(value, dtype=object), pa_type

        left, left_type = _to_numpy_and_type(left)
        right, right_type = _to_numpy_and_type(right)
        pa_type = left_type or right_type
        result = np.where(cond, left, right)
        return pa.array(result, type=pa_type, from_pandas=is_nan_na())

    @classmethod
    def _replace_with_mask(
        cls,
        values: pa.Array | pa.ChunkedArray,
        mask: npt.NDArray[np.bool_] | bool,
        replacements: ArrayLike | Scalar,
    ) -> pa.Array | pa.ChunkedArray:
        """
        Replace items selected with a mask.

        Analogous to pyarrow.compute.replace_with_mask, with logic
        to fallback to numpy for unsupported types.

        Parameters
        ----------
        values : pa.Array or pa.ChunkedArray
        mask : npt.NDArray[np.bool_] or bool
        replacements : ArrayLike or Scalar
            Replacement value(s)

        Returns
        -------
        pa.Array or pa.ChunkedArray
        """
        if isinstance(replacements, pa.ChunkedArray):
            # replacements must be array or scalar, not ChunkedArray
            replacements = replacements.combine_chunks()
        if isinstance(values, pa.ChunkedArray) and pa.types.is_boolean(values.type):
            # GH#52059 replace_with_mask segfaults for chunked array
            # https://github.com/apache/arrow/issues/34634
            values = values.combine_chunks()
        if pa.types.is_dictionary(values.type):
            # pc.replace_with_mask has no dictionary kernel, and the NumPy
            #  fallback below decodes a missing index (-1) to the last
            #  dictionary value: replace on the decoded values instead, which
            #  goes through the workarounds below for the value type
            value_type = values.type.value_type
            if isinstance(replacements, (pa.Array, pa.Scalar)):
                replacements = replacements.cast(value_type)
            result = cls._replace_with_mask(values.cast(value_type), mask, replacements)
            # encode each chunk on its own: one dictionary for all chunks
            #  may not fit the index type
            if isinstance(result, pa.ChunkedArray):
                return pa.chunked_array(
                    [pc.dictionary_encode(c).cast(values.type) for c in result.chunks],  # ty: ignore[missing-attribute]
                    type=values.type,
                )
            return pc.dictionary_encode(result).cast(values.type)  # ty: ignore[missing-attribute]
        if pa_version_under25p0 and pa.types.is_null(values.type):
            # GH#66703 pc.replace_with_mask aborts the process for null dtype
            # (apache/arrow#47447, fixed in pyarrow 25.0.0). The null type
            # has no non-null values to replace; return it unchanged.
            return values
        try:
            return pc.replace_with_mask(values, mask, replacements)  # ty: ignore[missing-attribute]
        except pa.ArrowNotImplementedError:
            pass
        if isinstance(replacements, pa.Array):
            replacements = np.array(replacements, dtype=object)
        elif isinstance(replacements, pa.Scalar):
            replacements = replacements.as_py()

        result = np.array(values, dtype=object)
        result[mask] = replacements
        return pa.array(result, type=values.type, from_pandas=is_nan_na())

    # ------------------------------------------------------------------
    # GroupBy Methods

    def _to_masked(self):
        pa_dtype = self._pa_array.type

        if pa.types.is_floating(pa_dtype) or pa.types.is_integer(pa_dtype):
            na_value = 1
        elif pa.types.is_boolean(pa_dtype):
            na_value = True
        else:
            raise NotImplementedError

        dtype = _arrow_dtype_mapping()[pa_dtype]
        assert isinstance(dtype, BaseMaskedDtype)
        mask = self.isna()
        arr = self.to_numpy(dtype=dtype.numpy_dtype, na_value=na_value)
        return dtype.construct_array_type()(arr, mask)

    # pandas groupby 'how' -> PyArrow aggregation function name
    _PYARROW_AGG_FUNCS: dict[str, str] = {
        "sum": "sum",
        "prod": "product",
        "min": "min",
        "max": "max",
        "mean": "mean",
        "std": "stddev",
        "var": "variance",
        "sem": "stddev",  # sem = stddev / sqrt(count)
    }

    # Identity elements for operations (used to fill missing groups)
    _PYARROW_AGG_DEFAULTS: dict[str, int] = {
        "sum": 0,
        "prod": 1,
    }

    def _groupby_op_pyarrow(
        self,
        *,
        how: str,
        min_count: int,
        ngroups: int,
        ids: npt.NDArray[np.intp],
        **kwargs,
    ) -> Self | None:
        """
        Perform groupby aggregation using PyArrow's native Table.group_by.

        Returns None if not supported, caller should fall back to Cython path.
        """
        pa_agg_func = self._PYARROW_AGG_FUNCS.get(how)
        if pa_agg_func is None:
            return None

        # See _groupby_op for the types routed here.
        pa_type = self._pa_array.type
        is_str = pa.types.is_string(pa_type) or pa.types.is_large_string(pa_type)
        if is_str and how == "sum":
            return self._groupby_string_sum(
                min_count=min_count,
                ngroups=ngroups,
                ids=ids,
                skipna=kwargs.get("skipna", True),
            )
        # PyArrow doesn't support prod/mean/std/var/sem on strings.
        if is_str and how in ["prod", "mean", "std", "var", "sem"]:
            return None

        # Filter out NA group (ids == -1)
        mask = ids >= 0
        if not mask.all():
            ids = ids[mask]
            values = pc.filter(self._pa_array, mask)  # ty: ignore[missing-attribute]
        else:
            values = self._pa_array

        # Build table and run aggregation (cast ids to int64 for portability)
        group_id_arr = pa.array(ids, type=pa.int64())
        table = pa.table({"value": values, "group_id": group_id_arr})

        # When skipna=False, propagate nulls: any group containing a null
        # should aggregate to null. PyArrow skips nulls by default.
        skipna = kwargs.get("skipna", True)
        agg_option: pc.VarianceOptions | pc.ScalarAggregateOptions
        if how in ["std", "var", "sem"]:
            ddof = kwargs.get("ddof", 1)
            agg_option = pc.VarianceOptions(ddof=ddof, skip_nulls=skipna)
        else:
            agg_option = pc.ScalarAggregateOptions(skip_nulls=skipna)
        aggs: list[tuple[str, str] | tuple[str, str, pc.FunctionOptions]] = [
            ("value", pa_agg_func, agg_option)
        ]
        # Counts non-null values only; needed to scale sem and to apply min_count.
        needs_count = how == "sem" or min_count > 0
        if needs_count:
            aggs.append(("value", "count"))

        result_table = table.group_by("group_id").aggregate(aggs)
        result_group_ids = result_table.column("group_id")
        result_values = result_table.column(f"value_{pa_agg_func}")

        if how == "sem":
            result_values = pc.divide(  # ty: ignore[missing-attribute]
                result_values,
                pc.sqrt(result_table.column("value_count")),  # ty: ignore[missing-attribute]
            )
        elif how in ["sum", "prod"] and pa.types.is_decimal(result_values.type):
            # A sum or a product needs more digits than the input holds, but
            # hash_product keeps the input precision, and so does hash_sum
            # before PyArrow 21, which leaves a value too large for its own
            # declared type. Widen to the maximum precision, which is what
            # PyArrow 21 does for hash_sum and what Series.sum and Series.prod
            # return.
            if how == "prod" or pa_version_under21p0:
                agg_type = result_values.type
                if pa.types.is_decimal256(agg_type):
                    wider_type = pa.decimal256(76, agg_type.scale)
                else:
                    wider_type = pa.decimal128(38, agg_type.scale)
                try:
                    result_values = result_values.cast(wider_type)
                except pa.ArrowInvalid:
                    # The result needs more digits than the maximum precision,
                    # so no Arrow type can hold it. Fall back.
                    return None

        output_type = result_values.type
        default_value = pa.scalar(self._PYARROW_AGG_DEFAULTS.get(how), type=output_type)

        # Replace nulls from all-null groups with identity element.
        # Skipped when skipna=False, where a null must propagate as null.
        if (
            skipna
            and result_values.null_count > 0
            and how in ["sum", "prod"]
            and min_count == 0
        ):
            result_values = pc.if_else(  # ty: ignore[missing-attribute]
                pc.is_null(result_values),  # ty: ignore[missing-attribute]
                default_value,
                result_values,
            )

        # Null out groups below min_count
        if min_count > 0:
            below_min_count = pc.less(  # ty: ignore[missing-attribute]
                result_table.column("value_count"), pa.scalar(min_count)
            )
            # _if_else works around pc.if_else on chunked strings (GH#64320)
            result_values = self._if_else(
                below_min_count.to_numpy(),
                pa.scalar(None, type=result_values.type),
                result_values,
            )

        # Place the results in group-id order: the inverse permutation takes
        # the row holding group i, and is null where group i had no rows.
        group_ids_np = result_group_ids.to_numpy(zero_copy_only=False)
        inverse = np.full(ngroups, -1, dtype=np.int64)
        inverse[group_ids_np] = np.arange(len(group_ids_np))
        indices = pa.array(inverse, mask=inverse < 0)

        if how in ["sum", "prod"] and pa.types.is_decimal(output_type):
            try:
                # take would carry an out-of-precision decimal through silently
                result_values.validate(full=True)
            except pa.ArrowInvalid:
                # needs more digits than the maximum precision, so let the
                # caller fall back to a type that can hold it
                return None

        pa_result = pc.take(result_values, indices)
        if default_value.as_py() is not None and min_count == 0:
            if result_values.null_count == 0:
                # every null is a group with no rows
                pa_result = _safe_fill_null(pa_result, default_value)
            else:
                # keep the skipna=False nulls, fill only the empty groups
                pa_result = pc.if_else(pc.is_null(indices), default_value, pa_result)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(pa_result)  # ty: ignore[unsound-return]

    def _groupby_string_sum(
        self,
        *,
        min_count: int,
        ngroups: int,
        ids: npt.NDArray[np.intp],
        skipna: bool,
    ) -> Self | None:
        """
        Concatenate the strings of each group, in row order.

        Linear in the size of each group, unlike repeated concatenation. Returns
        None if the result may not fit in a single string (not large_string) array.
        """
        pa_type = self._pa_array.type
        if pa.types.is_string(pa_type) and self._pa_array.nbytes >= 2**31:
            return None

        keep = ids >= 0
        if skipna:
            keep &= ~self.isna()
        kept_ids = ids[keep]
        indices = np.flatnonzero(keep)[get_group_index_sorter(kept_ids, ngroups)]
        values = pc.take(self._pa_array, indices).combine_chunks()

        counts = np.bincount(kept_ids, minlength=ngroups)
        offsets = np.concatenate([[0], counts.cumsum()], dtype=np.int64)
        lists = pa.LargeListArray.from_arrays(offsets, values)
        # binary_join gives null for a group containing a null, "" for an empty one;
        # the separator's type must match the values'
        result = pc.binary_join(lists, pa.scalar("", type=pa_type))  # ty: ignore[missing-attribute]

        if min_count > 0:
            result = pc.if_else(  # ty: ignore[missing-attribute]
                counts < min_count, pa.scalar(None, type=pa_type), result
            )
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def _to_groupby_compatible(self) -> ExtensionArray:
        """Convert to a type compatible with groupby cython ops."""
        pa_type = self._pa_array.type
        if pa.types.is_timestamp(pa_type):
            return self._to_datetimearray()
        elif pa.types.is_duration(pa_type):
            return self._to_timedeltaarray()
        else:
            return self._to_masked()  # ty: ignore[unsound-return]

    def _groupby_result_to_arrow(self, result: ArrayLike) -> ArrayLike:
        """Convert a groupby result from a delegated type back to Arrow."""
        if isinstance(result, np.ndarray):
            return result
        elif isinstance(result, BaseMaskedArray):
            if result.ndim == 2:
                # e.g. ohlc returns one column per statistic; Arrow arrays
                # are 1D, so return the masked result and let the caller
                # restore the Arrow dtype (GH#71940)
                return result
            pa_result = result.__arrow_array__()
            return self._from_pyarrow_array(pa_result)
        else:
            # DatetimeArray, TimedeltaArray
            pa_result = pa.array(result)
            return self._from_pyarrow_array(pa_result)

    def _groupby_op(
        self,
        *,
        how: str,
        has_dropped_na: bool,
        min_count: int,
        ngroups: int,
        ids: npt.NDArray[np.intp],
        **kwargs,
    ):
        if isinstance(self.dtype, StringDtype):
            if how in [
                "prod",
                "mean",
                "median",
                "cumprod",
                "std",
                "sem",
                "var",
                "skew",
            ]:
                raise TypeError(REDUCTION_MESSAGE.format(dtype=self.dtype, name=how))
            # Fall through to Arrow-native path below

        pa_type = self._pa_array.type

        # Try PyArrow-native path for decimal and string types where it's faster.
        # For integer/float/boolean, the fallback path via _to_masked() is faster.
        # Date, time, binary and null types have no Cython path for min/max.
        if (
            pa.types.is_decimal(pa_type)
            or pa.types.is_string(pa_type)
            or pa.types.is_large_string(pa_type)
            or (
                how in ["min", "max"]
                and (
                    pa.types.is_date(pa_type)
                    or pa.types.is_time(pa_type)
                    or _is_varbinary_type(pa_type)
                    or pa.types.is_fixed_size_binary(pa_type)
                    or pa.types.is_null(pa_type)
                )
            )
        ):
            native_result = self._groupby_op_pyarrow(
                how=how,
                min_count=min_count,
                ngroups=ngroups,
                ids=ids,
                **kwargs,
            )
            if native_result is not None:
                return native_result
            # For string types, fall back to parent implementation (Python path)
            # since _to_masked() doesn't support strings
            if pa.types.is_string(pa_type) or pa.types.is_large_string(pa_type):
                return super()._groupby_op(
                    how=how,
                    has_dropped_na=has_dropped_na,
                    min_count=min_count,
                    ngroups=ngroups,
                    ids=ids,
                    **kwargs,
                )

        if how in ["first", "last"]:
            return self._groupby_first_last(
                how=how,
                min_count=min_count,
                ngroups=ngroups,
                ids=ids,
                skipna=kwargs.get("skipna", True),
            )

        # Fall back to converting to a groupby-compatible delegate
        # (masked/datetime/timedelta array) and running the Cython path.
        values = self._to_groupby_compatible()
        result = values._groupby_op(
            how=how,
            has_dropped_na=has_dropped_na,
            min_count=min_count,
            ngroups=ngroups,
            ids=ids,
            **kwargs,
        )
        return self._groupby_result_to_arrow(result)

    def _groupby_quantile(
        self,
        *,
        qs: npt.NDArray[np.float64],
        interpolation: Literal["linear", "lower", "higher", "nearest", "midpoint"],
        sort_idx: npt.NDArray[np.intp] | None,
        ngroups: int,
        starts: npt.NDArray[np.int64],
        ends: npt.NDArray[np.int64],
    ) -> ArrayLike:
        pa_type = self._pa_array.type
        if (
            pa.types.is_date(pa_type)
            or pa.types.is_time(pa_type)
            or pa.types.is_decimal(pa_type)
        ):
            # Series.quantile supports these, so they are not a TypeError
            raise NotImplementedError(
                f"quantile is not yet implemented for dtype '{self.dtype}'"
            )
        try:
            values = self._to_groupby_compatible()
        except NotImplementedError as err:
            raise TypeError(
                REDUCTION_MESSAGE.format(dtype=self.dtype, name="quantile")
            ) from err
        result = values._groupby_quantile(
            qs=qs,
            interpolation=interpolation,
            sort_idx=sort_idx,
            ngroups=ngroups,
            starts=starts,
            ends=ends,
        )
        return self._groupby_result_to_arrow(result)

    def _apply_elementwise(self, func: Callable[..., Any]) -> list[list[Any]]:
        """Apply a callable to each element while maintaining the chunking structure."""
        return [
            [
                None if val is None else func(val)
                for val in chunk.to_numpy(zero_copy_only=False)
            ]
            for chunk in self._pa_array.iterchunks()
        ]

    def _convert_bool_result(self, result, na=lib.no_default, method_name=None):
        if na is not lib.no_default and not isna(na):
            result = result.fill_null(na)
        return self._from_pyarrow_array(result)

    def _convert_int_result(self, result):
        return self._from_pyarrow_array(result)

    def _convert_rank_result(self, result):
        return self._from_pyarrow_array(result)

    @staticmethod
    def _compile_re_fallback(
        pat: str | re.Pattern[str], case: bool = True, flags: int = 0
    ) -> re.Pattern[str]:
        # GH#66348 pyarrow's regex kernels honor no flags beyond the IGNORECASE
        #  that `case` stands in for, so anything left over is evaluated with `re`
        if not case:
            flags |= re.IGNORECASE
        # as in ObjectStringArrayMixin, an already-compiled `pat` combined with
        #  `flags` raises out of re.compile
        return re.compile(pat, flags=flags)

    def _apply_re_fallback(self, func: Callable[..., Any], pa_type: pa.DataType):
        return pa.chunked_array(self._apply_elementwise(func), type=pa_type)

    def _str_contains(
        self,
        pat: str | re.Pattern[str],
        case: bool = True,
        flags: int = 0,
        na: Scalar | lib.NoDefault = lib.no_default,
        regex: bool = True,
    ):
        if regex:
            pat, case, flags = self._unwrap_re_pattern(pat, case, flags)

        if flags:
            if regex:
                compiled = self._compile_re_fallback(pat, case, flags)
                func = lambda val: compiled.search(val) is not None
            elif case:
                func = lambda val: pat in val
            else:
                upper_pat = pat.upper()  # type: ignore[union-attr]  # ty: ignore[missing-union-attribute]
                func = lambda val: upper_pat in val.upper()
            result = self._apply_re_fallback(func, pa.bool_())
            return self._convert_bool_result(result, na=na, method_name="contains")

        return ArrowStringArrayMixin._str_contains(self, pat, case, flags, na, regex)

    def _str_match(
        self,
        pat: str | re.Pattern[str],
        case: bool = True,
        na: Scalar | lib.NoDefault = lib.no_default,
    ):
        pat, case, flags = self._unwrap_re_pattern(pat, case)

        if flags:
            compiled = self._compile_re_fallback(pat, case, flags)
            func = lambda val: compiled.match(val) is not None
            result = self._apply_re_fallback(func, pa.bool_())
            return self._convert_bool_result(result, na=na, method_name="match")

        return ArrowStringArrayMixin._str_match(self, pat, case, na)

    def _str_fullmatch(
        self,
        pat: str | re.Pattern[str],
        case: bool = True,
        flags: int = 0,
        na: Scalar | lib.NoDefault = lib.no_default,
    ):
        pat, case, flags = self._unwrap_re_pattern(pat, case, flags)

        if flags:
            # anchoring the pattern and deferring to _str_match would not do:
            #  under re.MULTILINE the added "^"/"$" match at line boundaries
            compiled = self._compile_re_fallback(pat, case, flags)
            func = lambda val: compiled.fullmatch(val) is not None
            result = self._apply_re_fallback(func, pa.bool_())
            return self._convert_bool_result(result, na=na, method_name="fullmatch")

        return ArrowStringArrayMixin._str_fullmatch(self, pat, case, flags, na)

    def _str_count(self, pat: str | re.Pattern[str], flags: int = 0) -> Self:
        pat, case, flags = self._unwrap_re_pattern(pat, True, flags)

        if flags:
            compiled = self._compile_re_fallback(pat, case, flags)
            func = lambda val: len(compiled.findall(val))
            # match the width pyarrow's kernel reports for this storage type
            pa_type = (
                pa.int64()
                if pa.types.is_large_string(self._pa_array.type)
                or pa.types.is_large_binary(self._pa_array.type)
                else pa.int32()
            )
            return self._convert_int_result(self._apply_re_fallback(func, pa_type))  # ty: ignore[unsound-return]

        result = pc.count_substring_regex(self._pa_array, pat, ignore_case=not case)  # ty: ignore[missing-attribute]
        return self._convert_int_result(result)  # ty: ignore[unsound-return]

    def _str_replace(
        self,
        pat: str | re.Pattern[str],
        repl: str | Callable[..., Any],
        n: int = -1,
        case: bool = True,
        flags: int = 0,
        regex: bool = True,
    ) -> Self:
        if (
            isinstance(pat, re.Pattern)
            or callable(repl)
            or not case
            or flags
            or (isinstance(repl, str) and r"\g<" in repl)  # ty: ignore[redundant-condition-strict]
        ):
            # None of these are expressible with pc.replace_substring_regex; mirror
            #  ObjectStringArrayMixin._str_replace instead, which leaves the flags
            #  of an already-compiled `pat` alone. GH#66348
            if not isinstance(pat, re.Pattern):
                if not regex:
                    pat = re.escape(pat)
                pat = self._compile_re_fallback(pat, case, flags)
            count = n if n >= 0 else 0
            func = lambda val: pat.sub(repl=repl, string=val, count=count)
            return self._from_pyarrow_array(
                self._apply_re_fallback(func, self._pa_array.type)
            )  # ty: ignore[unsound-return]

        return ArrowStringArrayMixin._str_replace(
            self, pat, repl, n, case, flags, regex
        )

    def _str_repeat(self, repeats: int | Sequence[int]) -> Self:
        if not isinstance(repeats, int):
            raise NotImplementedError(
                f"repeat is not implemented when repeats is {type(repeats).__name__}"
            )
        return self._from_pyarrow_array(pc.binary_repeat(self._pa_array, repeats))  # ty: ignore[unsound-return, missing-attribute]

    def _str_join(self, sep: str) -> Self:
        pa_type = self._pa_array.type
        if pa.types.is_string(pa_type) or pa.types.is_large_string(pa_type):
            result = self._apply_elementwise(list)
            # pc.binary_join has no kernel for large_string values, so join as
            #  string and restore the input's own type afterwards
            listed = pa.chunked_array(result, type=pa.list_(pa.string()))
            return self._from_pyarrow_array(pc.binary_join(listed, sep).cast(pa_type))  # ty: ignore[unsound-return, missing-attribute]
        return self._from_pyarrow_array(pc.binary_join(self._pa_array, sep))  # ty: ignore[unsound-return, missing-attribute]

    def _str_partition(self, sep: str, expand: bool):
        if expand:
            # rows of three strings, so a list array rather than Self
            return ArrowExtensionArray(
                ArrowStringArrayMixin._str_partition_expand(self, sep)
            )
        predicate = lambda val: val.partition(sep)
        result = self._apply_elementwise(predicate)
        return self._from_pyarrow_array(
            pa.chunked_array(result, type=pa.list_(self._pa_array.type))
        )

    def _str_rpartition(self, sep: str, expand: bool) -> Self:
        predicate = lambda val: val.rpartition(sep)
        result = self._apply_elementwise(predicate)
        return self._from_pyarrow_array(
            pa.chunked_array(result, type=pa.list_(self._pa_array.type))
        )  # ty: ignore[unsound-return]

    def _str_casefold(self) -> Self:
        predicate = lambda val: val.casefold()
        result = self._apply_elementwise(predicate)
        return self._from_pyarrow_array(
            pa.chunked_array(result, type=self._pa_array.type)
        )  # ty: ignore[unsound-return]

    def _str_encode(self, encoding: str, errors: str = "strict") -> Self:
        predicate = lambda val: val.encode(encoding, errors)
        result = self._apply_elementwise(predicate)
        if pa.types.is_large_string(self._pa_array.type):
            pa_type = pa.large_binary()
        else:
            pa_type = pa.binary()
        return self._from_pyarrow_array(pa.chunked_array(result, type=pa_type))  # ty: ignore[unsound-return]

    def _str_extract(
        self, pat: str | re.Pattern[str], flags: int = 0, expand: bool = True
    ):
        compiled = self._compile_re_fallback(pat, flags=flags)

        from pandas.core.strings.accessor import get_group_names

        labels: list[Hashable] = list(get_group_names(compiled))

        if (
            flags
            or isinstance(pat, re.Pattern)
            # GH#67024 pc.extract_regex addresses the struct it returns by field name,
            #  so a pattern with any unnamed group is evaluated with `re` instead
            or len(compiled.groupindex) != compiled.groups
        ):
            # pc.extract_regex has no `ignore_case`, so unlike elsewhere not even
            #  IGNORECASE can be honored by the kernel
            matches = self._apply_elementwise(compiled.search)

            def extract_group(num: int):
                chunks = [
                    [None if match is None else match.group(num) for match in chunk]
                    for chunk in matches
                ]
                return self._from_pyarrow_array(
                    pa.chunked_array(chunks, type=self._pa_array.type)
                )

            if not expand:
                return extract_group(1)
            return {label: extract_group(1 + i) for i, label in enumerate(labels)}

        result = pc.extract_regex(self._pa_array, pat)  # ty: ignore[missing-attribute]
        if expand:
            return {
                label: self._from_pyarrow_array(pc.struct_field(result, [i]))  # ty: ignore[missing-attribute]
                for i, label in enumerate(labels)
            }
        else:
            return type(self)(pc.struct_field(result, [0]))  # ty: ignore[missing-attribute]

    def _str_findall(self, pat: str, flags: int = 0) -> Self:
        regex = re.compile(pat, flags=flags)
        predicate = lambda val: regex.findall(val)
        result = self._apply_elementwise(predicate)
        return self._from_pyarrow_array(
            pa.chunked_array(result, type=pa.list_(self._pa_array.type))
        )  # ty: ignore[unsound-return]

    def _str_get_dummies(self, sep: str = "|", dtype: NpDtype | None = None):
        if dtype is None:
            dtype = np.bool_
        split = pc.split_pattern(self._pa_array, sep)  # ty: ignore[missing-attribute]
        flattened_values = pc.list_flatten(split)  # ty: ignore[missing-attribute]
        uniques = flattened_values.unique()
        uniques_sorted = uniques.take(pa.compute.array_sort_indices(uniques))  # ty: ignore[missing-attribute]
        lengths = pc.list_value_length(split).fill_null(0).to_numpy()  # ty: ignore[missing-attribute]
        n_rows = len(self)
        n_cols = len(uniques)
        indices = pc.index_in(flattened_values, uniques_sorted).to_numpy()  # ty: ignore[missing-attribute]
        indices = indices + np.arange(n_rows).repeat(lengths) * n_cols
        _dtype = pandas_dtype(dtype)
        dummies_dtype: NpDtype
        if isinstance(_dtype, np.dtype):
            dummies_dtype = _dtype
        else:
            dummies_dtype = np.bool_
        dummies = np.zeros(n_rows * n_cols, dtype=dummies_dtype)
        dummies[indices] = True
        dummies = dummies.reshape((n_rows, n_cols))
        result = self._from_pyarrow_array(pa.array(list(dummies)))
        return result, uniques_sorted.to_pylist()

    def _str_index(self, sub: str, start: int = 0, end: int | None = None) -> Self:
        predicate = lambda val: val.index(sub, start, end)
        result = self._apply_elementwise(predicate)
        return self._from_pyarrow_array(pa.chunked_array(result, type=pa.int64()))  # ty: ignore[unsound-return]

    def _str_rindex(self, sub: str, start: int = 0, end: int | None = None) -> Self:
        predicate = lambda val: val.rindex(sub, start, end)
        result = self._apply_elementwise(predicate)
        return self._from_pyarrow_array(pa.chunked_array(result, type=pa.int64()))  # ty: ignore[unsound-return]

    def _str_rfind(self, sub: str, start: int = 0, end=None) -> Self:
        predicate = lambda val: val.rfind(sub, start, end)
        result = self._apply_elementwise(predicate)
        return self._from_pyarrow_array(pa.chunked_array(result, type=pa.int64()))  # ty: ignore[unsound-return]

    def _str_split(
        self,
        pat: str | None = None,
        n: int | None = -1,
        expand: bool = False,
        regex: bool | None = None,
    ) -> Self:
        if n in {-1, 0}:
            n = None
        if pat is None:
            split_func = pc.utf8_split_whitespace  # ty: ignore[missing-attribute]
        elif regex is True:
            split_func = functools.partial(pc.split_pattern_regex, pattern=pat)  # ty: ignore[missing-attribute]
        elif regex is False:
            split_func = functools.partial(pc.split_pattern, pattern=pat)  # ty: ignore[missing-attribute]
        # GH#58321: regex is None — infer: single-char literal, multi-char regex
        elif len(pat) == 1:
            split_func = functools.partial(pc.split_pattern, pattern=pat)  # ty: ignore[missing-attribute]
        else:
            split_func = functools.partial(pc.split_pattern_regex, pattern=pat)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(split_func(self._pa_array, max_splits=n))  # ty: ignore[unsound-return]

    def _str_rsplit(self, pat: str | None = None, n: int | None = -1) -> Self:
        if pat is not None and not isinstance(pat, str):
            msg = f"expected a string object, not {type(pat).__name__}"
            raise TypeError(msg)
        if n in {-1, 0}:
            n = None
        if pat is None:
            return self._from_pyarrow_array(
                pc.utf8_split_whitespace(self._pa_array, max_splits=n, reverse=True)  # ty: ignore[missing-attribute]
            )  # ty: ignore[unsound-return]
        return self._from_pyarrow_array(
            pc.split_pattern(self._pa_array, pat, max_splits=n, reverse=True)  # ty: ignore[missing-attribute]
        )  # ty: ignore[unsound-return]

    def _str_translate(self, table: dict[int, str]) -> Self:
        predicate = lambda val: val.translate(table)
        result = self._apply_elementwise(predicate)
        return self._from_pyarrow_array(
            pa.chunked_array(result, type=self._pa_array.type)
        )  # ty: ignore[unsound-return]

    def _str_wrap(self, width: int, **kwargs) -> Self:
        kwargs["width"] = width
        tw = textwrap.TextWrapper(**kwargs)
        predicate = lambda val: "\n".join(tw.wrap(val))
        result = self._apply_elementwise(predicate)
        return self._from_pyarrow_array(
            pa.chunked_array(result, type=self._pa_array.type)
        )  # ty: ignore[unsound-return]

    def _dt_zero_or_null_int32(self) -> Self:
        """
        Return an int32 result that is 0 where the input is valid and null
        where the input is null.

        Used for duration components that are always 0 because the array's
        resolution is coarser than the component (e.g. nanoseconds of a
        second-resolution duration).
        """
        return self._from_pyarrow_array(
            pc.if_else(  # ty: ignore[missing-attribute]
                pc.is_null(self._pa_array),  # ty: ignore[missing-attribute]
                pa.scalar(None, type=pa.int32()),
                pa.scalar(0, type=pa.int32()),
            )
        )  # ty: ignore[unsound-return]

    @property
    def _duration_unit(self) -> str:
        """
        Return the time unit for a duration-typed array.

        Raises ``AttributeError`` for non-duration dtypes so the duration
        component accessors (``_dt_days``, ``_dt_seconds``, etc.) are rejected
        for e.g. ``timestamp[pyarrow]`` instead of silently treating the
        underlying int64 as a duration. The ``dt`` dispatcher turns this into
        the usual "dt.<name> is not supported for <dtype>" error.
        """
        pa_type = self._pa_array.type
        if not pa.types.is_duration(pa_type):
            raise AttributeError(f"'{self.dtype}' does not have duration components")
        return pa_type.unit  # ty: ignore[unsound-return]

    @cache_readonly
    def _dt_day_remainder(self) -> pa.ChunkedArray:
        """
        Return the remainder after removing full days, always non-negative.

        For negative durations like -22h 57m 57s (= -1 day + 1h 2m 3s),
        this returns the positive offset from the day boundary.

        This is cached because it's used by all sub-day component accessors.
        """
        unit = self._duration_unit
        divisor = _DURATION_DIVISORS["day"][unit]
        arr = self._pa_array.cast(pa.int64())
        days = floor_div_int64(arr, divisor)
        # remainder = arr - days * divisor (always non-negative)
        return pc.subtract(arr, pc.multiply(days, divisor))  # ty: ignore[missing-attribute]

    def _dt_subday_component(self, component: str, modulo: int) -> Self:
        """
        Extract a sub-day component (hours, minutes, etc.) from the day remainder.

        The remainder is always non-negative, so we can use integer division.
        """
        unit = self._duration_unit
        divisors = _DURATION_DIVISORS[component]
        # For units coarser than this component, the result is always 0
        if unit not in divisors:
            return self._dt_zero_or_null_int32()
        # Integer division is fine here since remainder is non-negative
        result = pc.divide(self._dt_day_remainder, divisors[unit])  # ty: ignore[missing-attribute]
        result = mod_int(result, modulo)
        return self._from_pyarrow_array(result.cast(pa.int32()))  # ty: ignore[unsound-return]

    @property
    def _dt_days(self) -> Self:
        unit = self._duration_unit
        arr = self._pa_array.cast(pa.int64())
        result = floor_div_int64(arr, _DURATION_DIVISORS["day"][unit])
        return self._from_pyarrow_array(result.cast(pa.int32()))  # ty: ignore[unsound-return]

    @property
    def _dt_hours(self) -> Self:
        return self._dt_subday_component("hour", modulo=24)

    @property
    def _dt_minutes(self) -> Self:
        return self._dt_subday_component("minute", modulo=60)

    @property
    def _dt_seconds(self) -> Self:
        # Total seconds in sub-day portion (0-86399), per Python timedelta semantics.
        # Every duration unit (s/ms/us/ns) is at least as fine as seconds, so the
        # remainder always has enough resolution and no zero-result shortcut is
        # needed here.
        unit = self._duration_unit
        # Convert remainder to seconds (no modulo - we want total sub-day seconds)
        result = pc.divide(self._dt_day_remainder, _DURATION_DIVISORS["second"][unit])  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result.cast(pa.int32()))  # ty: ignore[unsound-return]

    @property
    def _dt_milliseconds(self) -> Self:
        return self._dt_subday_component("millisecond", modulo=1000)

    @property
    def _dt_microseconds(self) -> Self:
        # Total microseconds in sub-second portion (0-999999), per Python timedelta
        # semantics. For units coarser than microseconds (e.g. "ms") the sub-second
        # portion must be scaled *up* to microseconds rather than returning 0.
        unit = self._duration_unit
        divisors = _DURATION_DIVISORS
        # Sub-second portion, expressed in the storage unit (always non-negative)
        sub_second = mod_int(self._dt_day_remainder, divisors["second"][unit])
        units_per_second = divisors["second"][unit]
        micros_per_second = divisors["second"]["us"]
        if units_per_second >= micros_per_second:
            # Unit at least as fine as microseconds: divide down (e.g. ns -> us)
            result = pc.divide(sub_second, units_per_second // micros_per_second)  # ty: ignore[missing-attribute]
        else:
            # Unit coarser than microseconds: scale up (e.g. ms -> us)
            result = pc.multiply(sub_second, micros_per_second // units_per_second)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result.cast(pa.int32()))  # ty: ignore[unsound-return]

    @property
    def _dt_nanoseconds(self) -> Self:
        # Nanoseconds only (0-999), per Python timedelta semantics
        return self._dt_subday_component("nanosecond", modulo=1000)

    @property
    def _dt_components(self) -> dict[str, ArrowExtensionArray]:
        """
        Return all duration components.

        The day remainder is computed once (and cached on ``_dt_day_remainder``),
        so every sub-day component below reuses it. Note that the per-field
        semantics differ from the like-named accessors: ``seconds`` here is the
        0-59 seconds field (not the 0-86399 total) and ``microseconds`` is the
        0-999 field (not the 0-999999 total).
        """
        return {
            "days": self._dt_days,
            "hours": self._dt_hours,
            "minutes": self._dt_minutes,
            "seconds": self._dt_subday_component("second", modulo=60),
            "milliseconds": self._dt_milliseconds,
            "microseconds": self._dt_subday_component("microsecond", modulo=1000),
            "nanoseconds": self._dt_nanoseconds,
        }

    def _dt_to_pytimedelta(self) -> np.ndarray:
        data = self._pa_array.to_pylist()
        if self._dtype.pyarrow_dtype.unit == "ns":
            data = [None if ts is None else ts.to_pytimedelta() for ts in data]
        return np.array(data, dtype=object)

    def _dt_total_seconds(self) -> Self:
        unit = self._pa_array.type.unit
        unit_per_second = {"s": 1.0, "ms": 1e3, "us": 1e6, "ns": 1e9}
        result = pc.divide(pc.cast(self._pa_array, pa.int64()), unit_per_second[unit])  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def _dt_as_unit(self, unit: str) -> Self:
        pa_type = self._pa_array.type
        if pa.types.is_timestamp(pa_type):
            target_type = pa.timestamp(unit, tz=pa_type.tz)
        elif pa.types.is_duration(pa_type):
            target_type = pa.duration(unit)
        else:
            raise NotImplementedError(f"as_unit not implemented for {pa_type}")

        nanos_per_unit = {"s": 1_000_000_000, "ms": 1_000_000, "us": 1_000, "ns": 1}
        from_nanos = nanos_per_unit[pa_type.unit]
        to_nanos = nanos_per_unit[unit]
        if to_nanos <= from_nanos:
            # Same or finer resolution: exact upscale. Use safe=True so that
            # out-of-bounds values raise instead of silently wrapping, matching
            # numpy/pandas as_unit.
            try:
                result = pc.cast(self._pa_array, target_type)
            except pa.ArrowInvalid as err:
                err_type = (
                    OutOfBoundsDatetime
                    if pa.types.is_timestamp(pa_type)
                    else OutOfBoundsTimedelta
                )
                raise err_type(
                    f"Cannot convert {pa_type} to {target_type} without overflow"
                ) from err
        else:
            # Coarser resolution: floor toward -inf like numpy/pandas. pc.cast
            # truncates toward zero, which is wrong for negative timedeltas and
            # pre-epoch timestamps (GH#63573).
            ratio = pa.scalar(to_nanos // from_nanos, type=pa.int64())
            i8 = pc.cast(self._pa_array, pa.int64())
            quotient = pc.divide(i8, ratio)  # ty: ignore[missing-attribute]
            remainder = pc.subtract(i8, pc.multiply(quotient, ratio))  # ty: ignore[missing-attribute]
            floored = pc.if_else(  # ty: ignore[missing-attribute]
                pc.less(remainder, 0),  # ty: ignore[missing-attribute]
                pc.subtract(quotient, 1),  # ty: ignore[missing-attribute]
                quotient,
            )
            result = pc.cast(floored, target_type)
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_year(self) -> Self:
        result = pc.year(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_day(self) -> Self:
        result = pc.day(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_day_of_week(self) -> Self:
        result = pc.day_of_week(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_dayofweek(self) -> Self:
        warnings.warn(
            "ArrowDtype dayofweek accessor is deprecated and will be removed "
            "in a future version. Use day_of_week instead.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )
        return self._dt_day_of_week

    @property
    def _dt_weekday(self) -> Self:
        # GH#12816
        warnings.warn(
            "Series.dt.weekday is deprecated and will be removed "
            "in a future version. Use Series.dt.day_of_week instead.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )
        return self._dt_day_of_week

    @property
    def _dt_day_of_year(self) -> Self:
        result = pc.day_of_year(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_dayofyear(self) -> Self:
        warnings.warn(
            "ArrowDtype dayofyear accessor is deprecated and will be removed "
            "in a future version. Use day_of_year instead.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )
        return self._dt_day_of_year

    @property
    def _dt_hour(self) -> Self:
        result = pc.hour(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def _dt_isocalendar(self) -> Self:
        result = pc.iso_calendar(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_is_leap_year(self) -> Self:
        result = pc.is_leap_year(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_is_month_start(self) -> Self:
        result = pc.equal(pc.day(self._pa_array), 1)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_is_month_end(self) -> Self:
        result = pc.equal(  # ty: ignore[missing-attribute]
            pc.days_between(  # ty: ignore[missing-attribute]
                pc.floor_temporal(self._pa_array, unit="day"),  # ty: ignore[missing-attribute]
                pc.ceil_temporal(self._pa_array, unit="month"),  # ty: ignore[missing-attribute]
            ),
            1,
        )
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_is_year_start(self) -> Self:
        result = pc.and_(  # ty: ignore[missing-attribute]
            pc.equal(pc.month(self._pa_array), 1),  # ty: ignore[missing-attribute]
            pc.equal(pc.day(self._pa_array), 1),  # ty: ignore[missing-attribute]
        )
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_is_year_end(self) -> Self:
        result = pc.and_(  # ty: ignore[missing-attribute]
            pc.equal(pc.month(self._pa_array), 12),  # ty: ignore[missing-attribute]
            pc.equal(pc.day(self._pa_array), 31),  # ty: ignore[missing-attribute]
        )
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_is_quarter_start(self) -> Self:
        result = pc.equal(  # ty: ignore[missing-attribute]
            pc.floor_temporal(self._pa_array, unit="quarter"),  # ty: ignore[missing-attribute]
            pc.floor_temporal(self._pa_array, unit="day"),  # ty: ignore[missing-attribute]
        )
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_is_quarter_end(self) -> Self:
        result = pc.equal(  # ty: ignore[missing-attribute]
            pc.days_between(  # ty: ignore[missing-attribute]
                pc.floor_temporal(self._pa_array, unit="day"),  # ty: ignore[missing-attribute]
                pc.ceil_temporal(self._pa_array, unit="quarter"),  # ty: ignore[missing-attribute]
            ),
            1,
        )
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_days_in_month(self) -> Self:
        result = pc.days_between(  # ty: ignore[missing-attribute]
            pc.floor_temporal(self._pa_array, unit="month"),  # ty: ignore[missing-attribute]
            pc.ceil_temporal(self._pa_array, unit="month"),  # ty: ignore[missing-attribute]
        )
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_daysinmonth(self) -> Self:
        warnings.warn(
            "ArrowDtype daysinmonth accessor is deprecated and will be removed "
            "in a future version. Use days_in_month instead.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )
        return self._dt_days_in_month

    @property
    def _dt_microsecond(self) -> Self:
        # GH 59154
        us = pc.microsecond(self._pa_array)  # ty: ignore[missing-attribute]
        ms_to_us = pc.multiply(pc.millisecond(self._pa_array), 1000)  # ty: ignore[missing-attribute]
        result = pc.add(us, ms_to_us)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_minute(self) -> Self:
        result = pc.minute(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_month(self) -> Self:
        result = pc.month(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_nanosecond(self) -> Self:
        result = pc.nanosecond(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_quarter(self) -> Self:
        result = pc.quarter(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_second(self) -> Self:
        result = pc.second(self._pa_array)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_date(self) -> Self:
        result = self._pa_array.cast(pa.date32())
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_time(self) -> Self:
        unit = (
            self.dtype.pyarrow_dtype.unit
            if self.dtype.pyarrow_dtype.unit in {"us", "ns"}
            else "ns"
        )
        result = self._pa_array.cast(pa.time64(unit))
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    @property
    def _dt_tz(self):
        return timezones.maybe_get_tz(self.dtype.pyarrow_dtype.tz)

    @property
    def _dt_unit(self):
        return self.dtype.pyarrow_dtype.unit

    def _dt_normalize(self) -> Self:
        result = pc.floor_temporal(self._pa_array, 1, "day")  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def _dt_strftime(self, format: str) -> Self:
        arr = self
        if pa.types.is_date(self._pa_array.type):
            arr = type(self)(self._pa_array.cast(pa.timestamp("s")))
        if not pa.types.is_timestamp(arr._pa_array.type):
            # e.g. duration; let pyarrow raise
            result = pc.strftime(self._pa_array, format=format)  # ty: ignore[missing-attribute]
        elif "%f" in format or "%N" in format:
            # not supported by pyarrow; use the DatetimeArray implementation
            values = np.asarray(arr._to_datetimearray().strftime(format), dtype=object)
            result = pa.array(values, type=pa.string(), from_pandas=True)
        else:
            # pyarrow's %S includes fractional seconds for sub-second units,
            #  GH#55001
            result = pc.strftime(arr._dt_as_unit("s")._pa_array, format=format)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def _round_temporally(
        self,
        method: Literal["ceil", "floor", "round"],
        freq,
        ambiguous: TimeAmbiguous = "raise",
        nonexistent: TimeNonexistent = "raise",
    ) -> Self:
        if ambiguous != "raise":
            raise NotImplementedError("ambiguous is not supported.")
        if nonexistent != "raise":
            raise NotImplementedError("nonexistent is not supported.")
        offset = to_offset(freq)
        if offset is None:
            raise ValueError(f"Must specify a valid frequency: {freq}")
        pa_supported_unit = {
            "Y": "year",
            "YS": "year",
            "Q": "quarter",
            "QS": "quarter",
            "M": "month",
            "MS": "month",
            "W": "week",
            "D": "day",
            "h": "hour",
            "min": "minute",
            "s": "second",
            "ms": "millisecond",
            "us": "microsecond",
            "ns": "nanosecond",
        }
        unit = pa_supported_unit.get(offset._prefix, None)
        if unit is None:
            raise ValueError(f"{freq=} is not supported")
        multiple = offset.n
        rounding_method = getattr(pc, f"{method}_temporal")
        result = rounding_method(self._pa_array, multiple=multiple, unit=unit)
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def _dt_ceil(
        self,
        freq,
        ambiguous: TimeAmbiguous = "raise",
        nonexistent: TimeNonexistent = "raise",
    ) -> Self:
        return self._round_temporally("ceil", freq, ambiguous, nonexistent)

    def _dt_floor(
        self,
        freq,
        ambiguous: TimeAmbiguous = "raise",
        nonexistent: TimeNonexistent = "raise",
    ) -> Self:
        return self._round_temporally("floor", freq, ambiguous, nonexistent)

    def _dt_round(
        self,
        freq,
        ambiguous: TimeAmbiguous = "raise",
        nonexistent: TimeNonexistent = "raise",
    ) -> Self:
        return self._round_temporally("round", freq, ambiguous, nonexistent)

    def _dt_day_name(self, locale: str | None = None) -> Self:
        if locale is None:
            locale = "C"
        result = pc.strftime(self._pa_array, format="%A", locale=locale)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def _dt_month_name(self, locale: str | None = None) -> Self:
        if locale is None:
            locale = "C"
        result = pc.strftime(self._pa_array, format="%B", locale=locale)  # ty: ignore[missing-attribute]
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def _dt_to_pydatetime(self) -> Series:
        from pandas import Series

        if pa.types.is_date(self.dtype.pyarrow_dtype):
            raise ValueError(
                f"to_pydatetime cannot be called with {self.dtype.pyarrow_dtype} type. "
                "Convert to pyarrow timestamp type."
            )
        data = self._pa_array.to_pylist()
        if self._dtype.pyarrow_dtype.unit == "ns":
            data = [None if ts is None else ts.to_pydatetime(warn=False) for ts in data]
        return Series(data, dtype=object)

    def _dt_tz_localize(
        self,
        tz,
        ambiguous: TimeAmbiguous = "raise",
        nonexistent: TimeNonexistent = "raise",
    ) -> Self:
        if ambiguous != "raise":
            raise NotImplementedError(f"{ambiguous=} is not supported")
        nonexistent_pa = {
            "raise": "raise",
            "shift_backward": "earliest",
            "shift_forward": "latest",
        }.get(
            nonexistent,  # type: ignore[arg-type]
            None,
        )
        if nonexistent_pa is None:
            raise NotImplementedError(f"{nonexistent=} is not supported")
        if tz is None:
            result = pc.local_timestamp(self._pa_array)  # ty: ignore[missing-attribute]
        else:
            result = pc.assume_timezone(  # ty: ignore[missing-attribute]
                self._pa_array, str(tz), ambiguous=ambiguous, nonexistent=nonexistent_pa
            )
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]

    def _dt_tz_convert(self, tz) -> Self:
        if self.dtype.pyarrow_dtype.tz is None:
            raise TypeError(
                "Cannot convert tz-naive timestamps, use tz_localize to localize"
            )
        current_unit = self.dtype.pyarrow_dtype.unit
        result = self._pa_array.cast(pa.timestamp(current_unit, tz))
        return self._from_pyarrow_array(result)  # ty: ignore[unsound-return]


def _truncates_to_integer(value) -> bool:
    """
    Whether an integer-typed pyarrow column would silently drop part of ``value``.

    A missing value is not lossy; a non-finite one has no integral form at all.
    See GH#68638.
    """
    if lib.is_float(value):
        return not isna(value) and not value.is_integer()
    if lib.is_integer(value):
        return False
    if isinstance(value, Decimal):
        if isna(value):
            return False
        return not value.is_finite() or value != value.to_integral_value()  # ty: ignore[unsound-return]
    if isinstance(value, Rational):
        # Fraction; the integers short-circuit above rather than pay this ABC lookup
        return value.denominator != 1  # ty: ignore[unsound-return]
    return False


def _may_truncate_to_integer(values) -> bool:
    """
    Whether ``values`` could hold anything an integer-typed pyarrow column would
    truncate. Cheaper than inspecting the entries. See GH#71076.
    """
    return lib.infer_dtype(values, skipna=True) not in (
        "integer",
        "boolean",
        "string",
        "empty",
    )


def _first_truncated_to_integer(value):
    """
    The first entry of ``value`` an integer-typed pyarrow column would truncate,
    or None if there is none. See GH#71076.
    """
    if not is_list_like(value) or isinstance(value, (pa.Array, pa.ChunkedArray)):
        # a pyarrow container is cast, not converted, so pyarrow rejects a lossy
        #  value itself; see test_setitem_lossy_float_pyarrow_container_raises
        return value if _truncates_to_integer(value) else None

    dtype = getattr(value, "dtype", None)
    if getattr(dtype, "kind", None) in ("i", "u", "b"):
        # skip materializing a container whose own dtype has nothing to drop
        return None
    if isinstance(value, (list, tuple)) and not _may_truncate_to_integer(value):
        # same, for a container that has no dtype to ask
        return None

    if isinstance(value, np.ndarray):
        arr = value
    else:
        try:
            arr = np.asarray(value)
        except ValueError:
            # ragged, handled the way _box_pa_array handles it
            arr = construct_1d_object_array_from_listlike(value)
    if arr.dtype.kind == "f":
        lossy = ~isna(arr) & ((arr != np.trunc(arr)) | np.isinf(arr))
        return arr[lossy].flat[0] if lossy.any() else None
    if arr.dtype.kind != "O":
        # pyarrow refuses every other numpy dtype that could have one
        return None
    flat = arr.ravel()
    if not _may_truncate_to_integer(flat):
        return None
    for item in flat:
        item = lib.item_from_zerodim(item)
        if _truncates_to_integer(item):
            return item
    return None


def transpose_homogeneous_pyarrow(
    arrays: Sequence[ArrowExtensionArray],
) -> list[ArrowExtensionArray]:
    """Transpose arrow extension arrays in a list, but faster.

    Input should be a list of arrays of equal length and all have the same
    dtype. The caller is responsible for ensuring validity of input data.
    """
    arrays = list(arrays)
    nrows, ncols = len(arrays[0]), len(arrays)
    indices = np.arange(nrows * ncols).reshape(ncols, nrows).T.reshape(-1)
    arr = pa.chunked_array([chunk for arr in arrays for chunk in arr._pa_array.chunks])
    arr = arr.take(indices)
    return [ArrowExtensionArray(arr.slice(i * ncols, ncols)) for i in range(nrows)]
