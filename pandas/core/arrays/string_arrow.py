from __future__ import annotations

import operator
import re
from typing import (
    TYPE_CHECKING,
    Any,
    Self,
)

import numpy as np

from pandas._libs import (
    lib,
    missing as libmissing,
)
from pandas._libs.tslibs import periods_per_day
from pandas._libs.tslibs.dtypes import abbrev_to_npy_unit
from pandas.compat import (
    HAS_PYARROW,
    PYARROW_MIN_VERSION,
)
from pandas.compat.numpy import function as nv
from pandas.errors.messages import (
    INVALID_SETITEM_LISTLIKE,
    INVALID_SETITEM_VALUE,
    REDUCTION_MESSAGE,
)
from pandas.util._decorators import set_module
from pandas.util._validators import validate_na_arg

from pandas.core.dtypes.cast import construct_1d_object_array_from_listlike
from pandas.core.dtypes.common import (
    is_array_like_deprecate_non_pandas,
    is_scalar,
    pandas_dtype,
)
from pandas.core.dtypes.missing import isna

from pandas.core.arrays._arrow_string_mixins import ArrowStringArrayMixin
from pandas.core.arrays.arrow import ArrowExtensionArray
from pandas.core.arrays.boolean import BooleanDtype
from pandas.core.arrays.floating import Float64Dtype
from pandas.core.arrays.integer import Int64Dtype
from pandas.core.arrays.numeric import NumericDtype
from pandas.core.arrays.string_ import (
    BaseStringArray,
    StringDtype,
)
from pandas.core.strings.object_array import ObjectStringArrayMixin

if HAS_PYARROW:
    import pyarrow as pa
    import pyarrow.compute as pc

    from pandas.core.arrays.arrow.array import floor_div_int64


if TYPE_CHECKING:
    from collections.abc import (
        Callable,
        Sequence,
    )

    from pandas._typing import (
        ArrayLike,
        AxisInt,
        Dtype,
        NpDtype,
        Scalar,
        npt,
    )

    from pandas.core.dtypes.dtypes import ExtensionDtype

    from pandas import Series


def _check_pyarrow_available() -> None:
    if not HAS_PYARROW:
        msg = (
            f"pyarrow>={PYARROW_MIN_VERSION} is required for PyArrow "
            "backed ArrowExtensionArray."
        )
        raise ImportError(msg)


def _strip_zero_fraction(result: pa.ChunkedArray, *, nanos: bool) -> pa.ChunkedArray:
    """
    Shorten fractional seconds of 9 digits (``nanos``) or 6 as ``str(Timestamp)``
    and ``str(Timedelta)`` do: 9 digits, 6, or none.
    """
    for zeros in ["000", ".000000"] if nanos else [".000000"]:
        result = pc.if_else(
            pc.ends_with(result, zeros),
            pc.utf8_slice_codeunits(result, 0, -len(zeros)),
            result,
        )
    return result


def _timestamp_to_string(pa_array: pa.ChunkedArray) -> pa.ChunkedArray | None:
    """
    Format time zone-naive or UTC timestamps as ``str(Timestamp)`` does, or
    return None for other data.
    """
    pa_type = pa_array.type
    if pa_type.tz not in (None, "UTC"):
        # Arrow's time zone database can disagree with pandas', e.g. it has no
        #  DST rules after 2037
        return None
    pa_array = pa_array.cast(pa.timestamp(pa_type.unit))
    if pa_type.unit != "ns":
        min_max = pc.min_max(pa_array)
        if min_max["min"].is_valid and not (
            pc.year(min_max["min"]).as_py() >= 1
            and pc.year(min_max["max"]).as_py() <= 9999
        ):
            # Arrow writes other years differently
            return None
        pa_array = pa_array.cast(pa.timestamp("us"))
    result = _strip_zero_fraction(
        pc.cast(pa_array, pa.large_string()), nanos=pa_type.unit == "ns"
    )
    if pa_type.tz is not None:
        result = pc.binary_join_element_wise(
            result,
            pa.scalar("+00:00", pa.large_string()),
            pa.scalar("", pa.large_string()),
        )
    return result


def _duration_to_string(pa_array: pa.ChunkedArray) -> pa.ChunkedArray:
    """
    Format durations as ``str(Timedelta)`` does.
    """
    values = pa_array.cast(pa.int64())
    per_day = periods_per_day(abbrev_to_npy_unit(pa_array.type.unit))
    days = floor_div_int64(values, per_day)
    # the rest of the day, formatted by Arrow as a time of day
    time_of_day = pc.multiply(
        pc.subtract(values, pc.multiply(days, per_day)), periods_per_day() // per_day
    )
    time_of_day = pc.cast(time_of_day.cast(pa.time64("ns")), pa.large_string())
    return pc.binary_join_element_wise(
        pc.cast(days, pa.large_string()),
        pc.if_else(
            pc.less(days, 0),
            pa.scalar(" days +", pa.large_string()),
            pa.scalar(" days ", pa.large_string()),
        ),
        _strip_zero_fraction(time_of_day, nanos=True),
        pa.scalar("", pa.large_string()),
    )


# Matches a `\Z` that is an end-of-string assertion rather than an escaped
# backslash followed by a literal "Z"; the captured group keeps any preceding
# pairs of escaped backslashes intact.
_unescaped_end_anchor = re.compile(r"(?<!\\)((?:\\\\)*)\\Z")


# TODO: Inherit directly from BaseStringArrayMethods. Currently we inherit from
# ObjectStringArrayMixin because we want to have the object-dtype based methods as
# fallback for the ones that pyarrow doesn't yet support


@set_module("pandas.arrays")
class ArrowStringArray(ObjectStringArrayMixin, ArrowExtensionArray, BaseStringArray):
    """
    Extension array for string data in a ``pyarrow.ChunkedArray``.

    This is the ``storage="pyarrow"`` implementation of :class:`StringDtype`.

    Parameters
    ----------
    values : pyarrow.Array or pyarrow.ChunkedArray
        The array of data.
    dtype : StringDtype
        The dtype for the array.

    Attributes
    ----------
    None

    Methods
    -------
    None

    See Also
    --------
    :func:`array`
        The recommended function for creating an ArrowStringArray.
    Series.str
        The string methods are available on Series backed by
        an ArrowStringArray.

    Notes
    -----
    ArrowStringArray returns a BooleanArray for comparison methods.

    Examples
    --------
    >>> pd.array(["This is", "some text", None, "data."], dtype="string[pyarrow]")
    <ArrowStringArray>
    ['This is', 'some text', <NA>, 'data.']
    Length: 4, dtype: string
    """

    # error: Incompatible types in assignment (expression has type "StringDtype",
    # base class "ArrowExtensionArray" defined the type as "ArrowDtype")
    _dtype: StringDtype  # type: ignore[assignment]

    def __init__(self, values, *, dtype: StringDtype | None = None) -> None:
        _check_pyarrow_available()
        if isinstance(values, (pa.Array, pa.ChunkedArray)) and (
            pa.types.is_string(values.type)
            or pa.types.is_string_view(values.type)
            or (
                pa.types.is_dictionary(values.type)
                and (
                    pa.types.is_string(values.type.value_type)
                    or pa.types.is_large_string(values.type.value_type)
                    or pa.types.is_string_view(values.type.value_type)
                )
            )
        ):
            values = pc.cast(values, pa.large_string())

        super().__init__(values)

        if dtype is None:
            dtype = StringDtype(storage="pyarrow", na_value=libmissing.NA)
        self._dtype = dtype

        if not pa.types.is_large_string(self._pa_array.type):
            raise ValueError(
                "ArrowStringArray requires a PyArrow (chunked) array of "
                "large_string type"
            )

    def _from_pyarrow_array(self, pa_array):
        """
        Construct from a pyarrow Array/ChunkedArray result of an operation.

        Avoids full __init__ overhead (type checking, pc.cast, ArrowDtype
        construction, etc.).
        """
        assert isinstance(pa_array, (pa.Array, pa.ChunkedArray))
        if not pa.types.is_large_string(pa_array.type):
            pa_array = pa_array.cast(pa.large_string())
        obj = type(self).__new__(type(self))
        if isinstance(pa_array, pa.Array):
            pa_array = pa.chunked_array([pa_array])
        obj._pa_array = pa_array
        obj._dtype = self._dtype
        obj._cache = {}
        return obj

    def _cast_pointwise_result(self, values) -> ArrayLike:
        if len(values) == 0:
            return self[:0].copy()

        try:
            arr = pa.array(values, from_pandas=True)
        except (ValueError, TypeError, OverflowError):
            # OverflowError for e.g. 2**70; safe=True so
            #  [nan, 2**64 - 1] stays object instead of rounding, GH#70233
            values = construct_1d_object_array_from_listlike(values)
            return lib.maybe_convert_objects(
                values, convert_non_numeric=True, safe=True
            )
        if pa.types.is_string(arr.type) or pa.types.is_large_string(arr.type):
            return self._from_pyarrow_array(arr)
        if self.dtype.na_value is np.nan:
            # ArrowEA has different semantics, so we return numpy-based
            #  result instead
            values = construct_1d_object_array_from_listlike(values)
            return lib.maybe_convert_objects(values, convert_non_numeric=True)
        return ArrowExtensionArray(arr)

    @classmethod
    def _box_pa_scalar(cls, value, pa_type: pa.DataType | None = None) -> pa.Scalar:
        pa_scalar = super()._box_pa_scalar(value, pa_type)
        if pa.types.is_string(pa_scalar.type) and pa_type is None:
            pa_scalar = pc.cast(pa_scalar, pa.large_string())
        return pa_scalar

    @classmethod
    def _box_pa_array(
        cls, value, pa_type: pa.DataType | None = None, copy: bool = False
    ) -> pa.Array | pa.ChunkedArray:
        pa_array = super()._box_pa_array(value, pa_type)
        if pa.types.is_string(pa_array.type) and pa_type is None:
            pa_array = pc.cast(pa_array, pa.large_string())
        return pa_array

    def __len__(self) -> int:
        """
        Length of this array.

        Returns
        -------
        length : int
        """
        return len(self._pa_array)

    @classmethod
    def _from_sequence(
        cls, scalars, *, dtype: Dtype | None = None, copy: bool = False
    ) -> Self:
        from pandas.core.arrays.masked import BaseMaskedArray

        _check_pyarrow_available()

        if dtype and not (isinstance(dtype, str) and dtype == "string"):
            dtype = pandas_dtype(dtype)
            assert isinstance(dtype, StringDtype) and dtype.storage == "pyarrow"

        if isinstance(scalars, BaseMaskedArray):
            # avoid costly conversion to object dtype in ensure_string_array and
            # numerical issues with Float32Dtype
            na_values = scalars._mask
            result = scalars._data
            if result.dtype.kind in "iub":
                # GH#56505 Use PyArrow's native cast for integer and boolean
                # types, avoiding the element-wise ensure_string_array loop.
                pa_arr = pa.array(result, mask=na_values)
                pa_arr = pc.cast(pa_arr, pa.large_string())
                if result.dtype.kind == "b":
                    pa_arr = pc.utf8_capitalize(pa_arr)
            else:
                result = lib.ensure_string_array(
                    result, copy=copy, convert_na_value=False, skipna=False
                )
                pa_arr = pa.array(result, mask=na_values, type=pa.large_string())
        elif isinstance(scalars, ArrowExtensionArray):
            pa_type = scalars._pa_array.type
            # Use PyArrow's native cast for integer, string, and boolean types.
            # Float has different representation in PyArrow: 1.0 -> "1" instead
            # of "1.0", and uses different scientific notation (1e+10 vs 1e10).
            # Boolean needs capitalize (true -> True, false -> False).
            if (
                pa.types.is_integer(pa_type)
                or pa.types.is_large_string(pa_type)
                or pa.types.is_string(pa_type)
                or pa.types.is_boolean(pa_type)
            ):
                pa_arr = pc.cast(scalars._pa_array, pa.large_string())
                if pa.types.is_boolean(pa_type):
                    pa_arr = pc.utf8_capitalize(pa_arr)
            else:
                pa_arr = None
                if pa.types.is_timestamp(pa_type):
                    pa_arr = _timestamp_to_string(scalars._pa_array)
                elif pa.types.is_duration(pa_type):
                    pa_arr = _duration_to_string(scalars._pa_array)
                if pa_arr is None:
                    # Fall back for types where PyArrow's string representation
                    # differs from Python's str()
                    result = lib.ensure_string_array(scalars, copy=copy)
                    pa_arr = pa.array(result, type=pa.large_string(), from_pandas=True)
        elif isinstance(scalars, (pa.Array, pa.ChunkedArray)):
            pa_arr = pc.cast(scalars, pa.large_string())
        elif isinstance(scalars, np.ndarray) and scalars.dtype.kind in "iub":
            # GH#56505 Use PyArrow's native cast for numpy integer and boolean
            # arrays, avoiding the element-wise ensure_string_array loop.
            pa_arr = pa.array(scalars, from_pandas=True)
            pa_arr = pc.cast(pa_arr, pa.large_string())
            if scalars.dtype.kind == "b":
                pa_arr = pc.utf8_capitalize(pa_arr)
        else:
            # convert non-na-likes to str
            result = lib.ensure_string_array(scalars, copy=copy)
            pa_arr = pa.array(result, type=pa.large_string(), from_pandas=True)
        # error: Argument "dtype" to "ArrowStringArray" has incompatible type
        return cls(pa_arr, dtype=dtype)  # type: ignore[arg-type]

    @classmethod
    def _from_sequence_of_strings(
        cls, strings, *, dtype: ExtensionDtype, copy: bool = False
    ) -> Self:
        return cls._from_sequence(strings, dtype=dtype, copy=copy)

    @property
    def dtype(self) -> StringDtype:  # type: ignore[override]
        """
        An instance of 'string[pyarrow]'.
        """
        return self._dtype

    def insert(self, loc: int, item) -> ArrowStringArray:
        if self.dtype.na_value is np.nan and item is np.nan:
            item = libmissing.NA
        if not isinstance(item, str) and item is not libmissing.NA:
            msg = INVALID_SETITEM_VALUE.format(value=item, dtype=self.dtype)
            raise TypeError(
                f"{msg}. Value should be a string or missing value, "
                f"got '{type(item).__name__}' instead."
            )
        return super().insert(loc, item)

    def _convert_bool_result(self, values, na=lib.no_default, method_name=None):
        validate_na_arg(na, name="na")
        if self.dtype.na_value is np.nan:
            if na is lib.no_default or isna(na):
                # NaN propagates as False
                values = values.fill_null(False)
            else:
                values = values.fill_null(na)
            return values.to_numpy()
        elif na is not lib.no_default and not isna(na):  # pyright: ignore [reportGeneralTypeIssues]
            values = values.fill_null(na)
        return BooleanDtype().__from_arrow__(values)

    def _validate_setitem_value(self, value):
        """Maybe convert value to be pyarrow compatible."""
        if isinstance(value, pa.Scalar):
            # GH#71075 super() casts rather than checks, and pyarrow casts a
            #  number or a bool to its string form
            if not (
                pa.types.is_string(value.type)
                or pa.types.is_large_string(value.type)
                or pa.types.is_string_view(value.type)
                or pa.types.is_null(value.type)
                or not value.is_valid
            ):
                msg = INVALID_SETITEM_VALUE.format(value=value, dtype=self.dtype)
                raise TypeError(
                    f"{msg}. Value should be a string or missing value, "
                    f"got '{type(value).__name__}' instead."
                )
        elif is_scalar(value):
            if isna(value):
                value = None
            elif not isinstance(value, str):
                msg = INVALID_SETITEM_VALUE.format(value=value, dtype=self.dtype)
                raise TypeError(
                    f"{msg}. Value should be a string or missing value, "
                    f"got '{type(value).__name__}' instead."
                )
        elif isinstance(value, type(self)):
            pass
        else:
            if not is_array_like_deprecate_non_pandas(value):
                value = np.asarray(value, dtype=object)
            else:
                value = np.asarray(value)
            msg = INVALID_SETITEM_LISTLIKE.format(dtype=self.dtype)
            msg = (
                f"{msg}. Value should be a string or missing value (or array of those)."
            )
            if len(value) and value.ndim != 1:
                raise TypeError(msg)
            if len(value) and not lib.is_string_array(value, skipna=True):
                # is_string_array does not skip every missing value (e.g. NaT,
                # or NaN in a float array), so replace those by None
                value = np.array(value, dtype=object)
                value[isna(value)] = None
                if not lib.is_string_array(value, skipna=True):
                    raise TypeError(msg)
        return super()._validate_setitem_value(value)

    def isin(self, values: ArrayLike) -> npt.NDArray[np.bool_]:
        value_set = [
            pa_scalar.as_py()
            for pa_scalar in [pa.scalar(value, from_pandas=True) for value in values]
            if pa_scalar.type in (pa.string(), pa.null(), pa.large_string())
        ]

        # short-circuit to return all False array.
        if not value_set:
            return np.zeros(len(self), dtype=bool)

        result = pc.is_in(
            self._pa_array, value_set=pa.array(value_set, type=self._pa_array.type)
        )
        # pyarrow 2.0.0 returned nulls, so we explicitly specify dtype to convert nulls
        # to False
        return np.array(result, dtype=np.bool_)

    def astype(self, dtype, copy: bool = True):
        dtype = pandas_dtype(dtype)

        if dtype == self.dtype:
            if copy:
                return self.copy()
            return self
        elif isinstance(dtype, NumericDtype):
            data = self._pa_array.cast(pa.from_numpy_dtype(dtype.numpy_dtype))
            return dtype.__from_arrow__(data)
        elif isinstance(dtype, np.dtype) and np.issubdtype(dtype, np.floating):
            return self.to_numpy(dtype=dtype, na_value=np.nan)

        return super().astype(dtype, copy=copy)

    # ------------------------------------------------------------------------
    # String methods interface

    _str_isalnum = ArrowStringArrayMixin._str_isalnum
    _str_isalpha = ArrowStringArrayMixin._str_isalpha
    _str_isascii = ArrowStringArrayMixin._str_isascii
    _str_isdecimal = ArrowStringArrayMixin._str_isdecimal
    _str_isdigit = ArrowStringArrayMixin._str_isdigit
    _str_islower = ArrowStringArrayMixin._str_islower
    _str_isnumeric = ArrowStringArrayMixin._str_isnumeric
    _str_isspace = ArrowStringArrayMixin._str_isspace
    _str_istitle = ArrowStringArrayMixin._str_istitle
    _str_isupper = ArrowStringArrayMixin._str_isupper

    _str_map = BaseStringArray._str_map
    _str_startswith = ArrowStringArrayMixin._str_startswith
    _str_endswith = ArrowStringArrayMixin._str_endswith
    _str_pad = ArrowStringArrayMixin._str_pad
    _str_lower = ArrowStringArrayMixin._str_lower
    _str_upper = ArrowStringArrayMixin._str_upper
    _str_strip = ArrowStringArrayMixin._str_strip
    _str_lstrip = ArrowStringArrayMixin._str_lstrip
    _str_rstrip = ArrowStringArrayMixin._str_rstrip
    _str_removesuffix = ArrowStringArrayMixin._str_removesuffix
    _str_removeprefix = ArrowStringArrayMixin._str_removeprefix
    _str_find = ArrowStringArrayMixin._str_find
    _str_get = ArrowStringArrayMixin._str_get
    _str_getitem = ArrowStringArrayMixin._str_getitem
    _str_capitalize = ArrowStringArrayMixin._str_capitalize
    _str_title = ArrowStringArrayMixin._str_title
    _str_swapcase = ArrowStringArrayMixin._str_swapcase
    _str_slice_replace = ArrowStringArrayMixin._str_slice_replace
    _str_len = ArrowStringArrayMixin._str_len
    _str_slice = ArrowStringArrayMixin._str_slice
    _str_zfill = ArrowStringArrayMixin._str_zfill
    _str_normalize = ArrowStringArrayMixin._str_normalize

    @classmethod
    def _preprocess_re_pattern(
        cls, pat: str | re.Pattern[str], case: bool, flags: int = 0
    ) -> tuple[str, bool, int]:
        pattern, case, flags = cls._unwrap_re_pattern(pat, case, flags)

        # RE2 spells the end-of-string anchor `\z`; Python's `\Z` is the same
        # assertion and may appear anywhere in the pattern, not just at the end.
        pattern = _unescaped_end_anchor.sub(r"\1\\z", pattern)

        return pattern, case, flags

    def _str_contains(
        self,
        pat,
        case: bool = True,
        flags: int = 0,
        na=lib.no_default,
        regex: bool = True,
    ):
        if (
            flags
            or self._is_re_pattern_with_flags(pat)
            or (regex and self._needs_python_regex(pat))
            # a compiled pattern is not a valid literal; defer to the object path
            or (not regex and isinstance(pat, re.Pattern))
        ):
            return super()._str_contains(pat, case, flags, na, regex)

        # with regex=False `pat` is matched literally, so must not be rewritten
        if regex:
            pat, case, flags = self._preprocess_re_pattern(pat, case, flags)
        return ArrowStringArrayMixin._str_contains(self, pat, case, flags, na, regex)

    def _str_match(
        self,
        pat: str | re.Pattern[str],
        case: bool = True,
        na: Scalar | lib.NoDefault = lib.no_default,
    ):
        if self._is_re_pattern_with_flags(pat) or self._needs_python_regex(pat):
            return super()._str_match(pat, case, na)

        pat, case, _ = self._preprocess_re_pattern(pat, case)
        return ArrowStringArrayMixin._str_match(self, pat, case, na)

    def _str_fullmatch(
        self,
        pat: str | re.Pattern[str],
        case: bool = True,
        flags: int = 0,
        na: Scalar | lib.NoDefault = lib.no_default,
    ):
        if (
            flags
            or self._is_re_pattern_with_flags(pat)
            or self._needs_python_regex(pat)
        ):
            return super()._str_fullmatch(pat, case, flags, na)

        pat, case, flags = self._preprocess_re_pattern(pat, case, flags)
        return ArrowStringArrayMixin._str_fullmatch(self, pat, case, flags, na)

    def _str_replace(
        self,
        pat: str | re.Pattern[str],
        repl: str | Callable[..., Any],
        n: int = -1,
        case: bool = True,
        flags: int = 0,
        regex: bool = True,
    ):
        if (
            isinstance(pat, re.Pattern)
            or callable(repl)
            or not case
            or flags
            or (  # substitution contains a named group pattern
                # https://docs.python.org/3/library/re.html
                isinstance(repl, str) and r"\g<" in repl
            )
            or (regex and self._needs_python_regex(pat))
        ):
            return super()._str_replace(pat, repl, n, case, flags, regex)

        if regex:
            pat, case, flags = self._preprocess_re_pattern(pat, case, flags)

        return ArrowStringArrayMixin._str_replace(
            self, pat, repl, n, case, flags, regex
        )

    def _str_repeat(self, repeats: int | Sequence[int]):
        if not isinstance(repeats, int):
            return super()._str_repeat(repeats)
        else:
            return ArrowExtensionArray._str_repeat(self, repeats=repeats)

    def _str_count(self, pat: str | re.Pattern[str], flags: int = 0):
        if (
            flags
            or self._is_re_pattern_with_flags(pat)
            or self._needs_python_regex(pat)
        ):
            return super()._str_count(pat, flags)

        pat, case, _ = self._preprocess_re_pattern(pat, True, 0)
        result = pc.count_substring_regex(self._pa_array, pat, ignore_case=not case)
        return self._convert_int_result(result)

    def _str_partition(self, sep: str, expand: bool):
        if expand:
            # rows of three strings, so a list array rather than Self
            return ArrowExtensionArray(
                ArrowStringArrayMixin._str_partition_expand(self, sep)
            )
        # expand=False wants tuples, which the object path produces directly
        return ObjectStringArrayMixin._str_partition(self, sep, expand)

    def _str_get_dummies(self, sep: str = "|", dtype: NpDtype | None = None):
        if dtype is None:
            dtype = np.int64
        dummies_pa, labels = ArrowExtensionArray(self._pa_array)._str_get_dummies(
            sep, dtype
        )
        if len(labels) == 0:
            return np.empty(shape=(0, 0), dtype=dtype), labels
        dummies = np.vstack(dummies_pa.to_numpy())
        _dtype = pandas_dtype(dtype)
        dummies_dtype: NpDtype
        if isinstance(_dtype, np.dtype):
            dummies_dtype = _dtype
        else:
            dummies_dtype = np.bool_
        return dummies.astype(dummies_dtype, copy=False), labels

    def _convert_int_result(self, result):
        if self.dtype.na_value is np.nan:
            result = result.cast(pa.int64())
            if isinstance(result, pa.Array):
                result = result.to_numpy(zero_copy_only=False)
            else:
                result = result.to_numpy()
            return result

        return Int64Dtype().__from_arrow__(result)

    def _convert_rank_result(self, result):
        if self.dtype.na_value is np.nan:
            if isinstance(result, pa.Array):
                result = result.to_numpy(zero_copy_only=False)
            else:
                result = result.to_numpy()
            return result.astype("float64", copy=False)

        return Float64Dtype().__from_arrow__(result)

    def _reduce(
        self,
        name: str,
        *,
        skipna: bool = True,
        keepdims: bool = False,
        axis: AxisInt | None = 0,
        **kwargs,
    ):
        nv.validate_minmax_axis(axis, self.ndim)
        if self.dtype.na_value is np.nan and name in ["any", "all"]:
            if not skipna:
                nas = pc.is_null(self._pa_array)
                arr = pc.or_kleene(nas, pc.not_equal(self._pa_array, ""))
            else:
                arr = pc.not_equal(self._pa_array, "")
            result = ArrowExtensionArray(arr)._reduce(
                name, skipna=skipna, keepdims=keepdims, **kwargs
            )
            if keepdims:
                # ArrowExtensionArray will return a length-1 bool[pyarrow] array
                return result.astype(np.bool_)
            return result

        if name in ("count", "min", "max", "sum", "argmin", "argmax"):
            result = self._reduce_calc(name, skipna=skipna, keepdims=keepdims, **kwargs)
        else:
            raise TypeError(REDUCTION_MESSAGE.format(dtype=self.dtype, name=name))

        if name in ("argmin", "argmax") and isinstance(result, pa.Array):
            return self._convert_int_result(result)
        elif isinstance(result, pa.Array):
            return type(self)(result, dtype=self.dtype)
        else:
            return result

    def value_counts(self, dropna: bool = True) -> Series:
        result = super().value_counts(dropna=dropna)
        if self.dtype.na_value is np.nan:
            res_values = result._values.to_numpy()
            return result._constructor(
                res_values, index=result.index, name=result.name, copy=False
            )
        return result

    def _cmp_method(self, other, op):
        if (
            isinstance(other, (BaseStringArray, ArrowExtensionArray))
            and self.dtype.na_value is not libmissing.NA
            and other.dtype.na_value is libmissing.NA
        ):
            # NA has priority of NaN semantics
            return NotImplemented

        result = super()._cmp_method(other, op)
        if self.dtype.na_value is np.nan:
            if op == operator.ne:
                return result.to_numpy(np.bool_, na_value=True)
            else:
                return result.to_numpy(np.bool_, na_value=False)
        return result

    def __pos__(self) -> Self:
        raise TypeError(f"bad operand type for unary +: '{self.dtype}'")
