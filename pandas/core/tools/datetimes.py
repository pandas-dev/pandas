from __future__ import annotations

from collections import abc
from datetime import date
from functools import partial
from itertools import islice
from typing import (
    TYPE_CHECKING,
    Any,
    TypeAlias,
    TypedDict,
    Union,
    cast,
    overload,
)
import warnings

import numpy as np

from pandas._libs import (
    lib,
    tslib,
)
from pandas._libs.tslibs import (
    NaT,
    OutOfBoundsDatetime,
    OutOfBoundsTimedelta,
    Timedelta,
    Timestamp,
    astype_overflowsafe,
    iNaT,
    is_supported_dtype,
    periods_per_second,
    timezones as libtimezones,
)
from pandas._libs.tslibs.conversion import (
    cast_from_unit_vectorized,
    datetime_from_fields,
)
from pandas._libs.tslibs.dtypes import get_default_reso
from pandas._libs.tslibs.parsing import (
    DateParseError,
    guess_datetime_format,
)
from pandas._libs.tslibs.strptime import (
    array_strptime,
    format_is_iso,
)
from pandas._typing import (
    AnyArrayLike,
    ArrayLike,
    DateTimeErrorChoices,
)
from pandas.util._decorators import set_module
from pandas.util._exceptions import find_stack_level

from pandas.core.dtypes.astype import float_outside_int64
from pandas.core.dtypes.common import (
    ensure_object,
    is_all_strings,
    is_bool_dtype,
    is_float,
    is_float_dtype,
    is_integer,
    is_integer_dtype,
    is_list_like,
    is_numeric_dtype,
)
from pandas.core.dtypes.dtypes import (
    ArrowDtype,
    DatetimeTZDtype,
)
from pandas.core.dtypes.generic import (
    ABCDataFrame,
    ABCSeries,
)

from pandas.arrays import (
    DatetimeArray,
    IntegerArray,
    NumpyExtensionArray,
)
from pandas.core.algorithms import unique
from pandas.core.arrays.base import ExtensionArray
from pandas.core.arrays.datetimes import (
    maybe_convert_dtype,
    objects_to_datetime64,
    tz_to_dtype,
)
from pandas.core.construction import extract_array
from pandas.core.indexes.base import Index
from pandas.core.indexes.datetimes import DatetimeIndex
from pandas.core.tools.timedeltas import to_timedelta

if TYPE_CHECKING:
    from collections.abc import (
        Callable,
        Hashable,
    )

    from pandas._libs.tslibs.nattype import NaTType
    from pandas._libs.tslibs.timedeltas import UnitChoices
    from pandas._typing import TimeUnit

    from pandas import (
        DataFrame,
        Series,
    )
    from pandas.core.arrays import (
        ArrowExtensionArray,
        TimedeltaArray,
    )

# ---------------------------------------------------------------------
# types used in annotations

ArrayConvertible: TypeAlias = list[Any] | tuple[Any, ...] | AnyArrayLike
Scalar: TypeAlias = float | str
DatetimeScalar: TypeAlias = Scalar | date | np.datetime64

DatetimeScalarOrArrayConvertible: TypeAlias = DatetimeScalar | ArrayConvertible
DatetimeDictArg: TypeAlias = list[Scalar] | tuple[Scalar, ...] | AnyArrayLike


class YearMonthDayDict(TypedDict, total=True):
    year: DatetimeDictArg
    month: DatetimeDictArg
    day: DatetimeDictArg


class FulldatetimeDict(YearMonthDayDict, total=False):
    hour: DatetimeDictArg
    hours: DatetimeDictArg
    minute: DatetimeDictArg
    minutes: DatetimeDictArg
    second: DatetimeDictArg
    seconds: DatetimeDictArg
    ms: DatetimeDictArg
    us: DatetimeDictArg
    ns: DatetimeDictArg


DictConvertible = Union[FulldatetimeDict, "DataFrame"]
start_caching_at = 50


# ---------------------------------------------------------------------


def _guess_datetime_format_for_array(arr, dayfirst: bool | None = False) -> str | None:
    # Try to guess the format based on the first non-NaN element, return None if can't
    if (first_non_null := tslib.first_non_null(arr)) != -1:
        if type(first_non_nan_element := arr[first_non_null]) is str:
            # GH#32264 np.str_ object
            guessed_format = guess_datetime_format(
                first_non_nan_element, dayfirst=dayfirst
            )
            if guessed_format is not None:
                return guessed_format
            # If there are multiple non-null elements, warn about
            # how parsing might not be consistent
            if tslib.first_non_null(arr[first_non_null + 1 :]) != -1:
                warnings.warn(
                    "Could not infer format, so each element will be parsed "
                    "individually, falling back to `dateutil`. To ensure parsing is "
                    "consistent and as-expected, please specify a format.",
                    UserWarning,
                    stacklevel=find_stack_level(),
                )
    return None


def should_cache(
    arg: ArrayConvertible,
    unique_share: float = 0.7,
    check_count: int | None = None,
    format: str | None = None,
    unit: str | None = None,
) -> bool:
    """
    Decides whether to do caching.

    If the percent of unique elements among `check_count` elements less
    than `unique_share * 100` then we can do caching.

    Parameters
    ----------
    arg: listlike, tuple, 1-d array, Series
    unique_share: float, default=0.7, optional
        0 < unique_share < 1
    check_count: int, optional
        0 <= check_count <= len(arg)
    format : str or None, default None
        Strftime format to parse time.
    unit : str or None, default None
        The unit of the arg (e.g. 's', 'ms').

    Returns
    -------
    do_caching: bool

    Notes
    -----
    By default for a sequence of less than 50 items in size, we don't do
    caching; for the number of elements less than 5000, we take ten percent of
    all elements to check for a uniqueness share; if the sequence size is more
    than 5000, then we check only the first 500 elements.
    All constants were chosen empirically by.
    """
    # GH#65380 O(1) bail for input shapes where caching cannot help: a
    # numeric+unit cast, an already-datetime dtype, or an ISO 8601 format
    # (parsed by the C parser rather than strptime) is a vectorized
    # conversion, so deduplicating the input only adds overhead.
    # NB: a non-ISO ``format`` is intentionally *not* a bail condition --
    # strptime parsing of highly-duplicated strings is exactly where caching
    # pays off (GH#65380 originally bailed on any format and regressed those).
    if unit is not None:
        return False
    if format is not None and format_is_iso(format):
        return False
    arg_dtype = getattr(arg, "dtype", None)
    if (
        lib.is_np_dtype(arg_dtype, "M")
        or isinstance(arg_dtype, DatetimeTZDtype)
        or (isinstance(arg_dtype, ArrowDtype) and arg_dtype.type is Timestamp)
    ):
        return False

    do_caching = True

    # default realization
    if check_count is None:
        # in this case, the gain from caching is negligible
        if len(arg) <= start_caching_at:
            return False

        if len(arg) <= 5000:
            check_count = len(arg) // 10
        else:
            check_count = 500
    else:
        assert 0 <= check_count <= len(arg), (
            "check_count must be in next bounds: [0; len(arg)]"
        )
        if check_count == 0:
            return False

    assert 0 < unique_share < 1, "unique_share must be in next bounds: (0; 1)"

    try:
        # We can't cache if the items are not hashable.
        unique_elements = set(islice(arg, check_count))
    except TypeError:
        return False
    if len(unique_elements) > check_count * unique_share:
        do_caching = False
    return do_caching


def _maybe_cache(
    arg: ArrayConvertible,
    format: str | None,
    cache: bool,
    convert_listlike: Callable[..., Any],
    unit: str | None = None,
) -> Series:
    """
    Create a cache of unique dates from an array of dates

    Parameters
    ----------
    arg : listlike, tuple, 1-d array, Series
    format : string
        Strftime format to parse time
    cache : bool
        True attempts to create a cache of converted values
    convert_listlike : function
        Conversion function to apply on dates
    unit : str, optional
        The unit of the arg.

    Returns
    -------
    cache_array : Series
        Cache of converted, unique dates. Can be empty
    """
    from pandas import Series

    cache_array = Series(dtype=object)

    if cache:
        # Perform a quicker unique check
        if not should_cache(arg, format=format, unit=unit):
            return cache_array

        if not isinstance(arg, (np.ndarray, ExtensionArray, Index, ABCSeries)):
            arg = np.array(arg)

        unique_dates = unique(arg)
        if len(unique_dates) < len(arg):
            cache_dates = convert_listlike(unique_dates, format)
            # GH#45319
            try:
                cache_array = Series(cache_dates, index=unique_dates, copy=False)
            except OutOfBoundsDatetime:
                return cache_array
            # GH#39882 and GH#35888 in case of None and NaT we get duplicates
            if not cache_array.index.is_unique:
                cache_array = cache_array[~cache_array.index.duplicated()]
    return cache_array  # ty: ignore[invalid-explicit-return]


def _box_as_indexlike(
    dt_array: ArrayLike, utc: bool = False, name: Hashable | None = None
) -> Index:
    """
    Properly boxes the ndarray of datetimes to DatetimeIndex
    if it is possible or to generic Index instead

    Parameters
    ----------
    dt_array: 1-d array
        Array of datetimes to be wrapped in an Index.
    utc : bool
        Whether to convert/localize timestamps to UTC.
    name : string, default None
        Name for a resulting index

    Returns
    -------
    result : datetime of converted dates
        - DatetimeIndex if convertible to sole datetime64 type
        - general Index otherwise
    """

    if lib.is_np_dtype(dt_array.dtype, "M"):
        tz = "utc" if utc else None
        return DatetimeIndex(dt_array, tz=tz, name=name)
    return Index(dt_array, name=name, dtype=dt_array.dtype)


def _convert_and_box_cache(
    arg: DatetimeScalarOrArrayConvertible,
    cache_array: Series,
    name: Hashable | None = None,
) -> Index:
    """
    Convert array of dates with a cache and wrap the result in an Index.

    Parameters
    ----------
    arg : integer, float, string, datetime, list, tuple, 1-d array, Series
    cache_array : Series
        Cache of converted, unique dates
    name : string, default None
        Name for a DatetimeIndex

    Returns
    -------
    result : Index-like of converted dates
    """
    from pandas import Series

    # map can give back the input's own container, e.g. a Categorical, or object
    # dtype, so cast to what the uncached conversion produced (GH#28629)
    result = Series(arg, dtype=cache_array.index.dtype).map(cache_array)
    result = result.astype(cache_array.dtype)
    return _box_as_indexlike(result._values, utc=False, name=name)


def _convert_listlike_datetimes(
    arg,
    format: str | None,
    name: Hashable | None = None,
    utc: bool = False,
    unit: str | None = None,
    errors: DateTimeErrorChoices = "raise",
    dayfirst: bool | None = None,
    yearfirst: bool | None = None,
    exact: bool = True,
):
    """
    Helper function for to_datetime. Performs the conversions of 1D listlike
    of dates

    Parameters
    ----------
    arg : list, tuple, ndarray, Series, Index
        date to be parsed
    name : object
        None or string for the Index name
    utc : bool
        Whether to convert/localize timestamps to UTC.
    unit : str
        None or string of the frequency of the passed data
    errors : str
        error handing behaviors from to_datetime, 'raise', 'coerce'
    dayfirst : bool
        dayfirst parsing behavior from to_datetime
    yearfirst : bool
        yearfirst parsing behavior from to_datetime
    exact : bool, default True
        exact format matching behavior from to_datetime

    Returns
    -------
    Index-like of parsed dates
    """
    if isinstance(arg, (list, tuple)):
        arg = np.array(arg, dtype="O")
    elif isinstance(arg, NumpyExtensionArray):
        arg = np.array(arg)

    arg_dtype = getattr(arg, "dtype", None)
    # these are shortcutable
    tz = "utc" if utc else None
    if isinstance(arg_dtype, DatetimeTZDtype):
        if not isinstance(arg, (DatetimeArray, DatetimeIndex)):
            return DatetimeIndex(arg, tz=tz, name=name)
        if utc:
            arg = arg.tz_convert(None).tz_localize("utc")
        return arg

    elif isinstance(arg_dtype, ArrowDtype) and arg_dtype.type is Timestamp:
        # TODO: Combine with above if DTI/DTA supports Arrow timestamps
        if utc:
            # pyarrow uses UTC, not lowercase utc
            if isinstance(arg, Index):
                arg_array = cast("ArrowExtensionArray", arg.array)
                if arg_dtype.pyarrow_dtype.tz is not None:
                    arg_array = arg_array._dt_tz_convert("UTC")
                else:
                    arg_array = arg_array._dt_tz_localize("UTC")
                arg = Index(arg_array, copy=False)
            # ArrowExtensionArray
            elif arg_dtype.pyarrow_dtype.tz is not None:
                arg = arg._dt_tz_convert("UTC")  # ty: ignore[missing-union-attribute]
            else:
                arg = arg._dt_tz_localize("UTC")  # ty: ignore[missing-union-attribute]
        return arg

    elif lib.is_np_dtype(arg_dtype, "M"):
        if not is_supported_dtype(arg_dtype):
            # We go to closest supported reso, i.e. "s"
            arg = astype_overflowsafe(
                np.asarray(arg),
                np.dtype("M8[s]"),
                is_coerce=errors == "coerce",
            )

        if not isinstance(arg, (DatetimeArray, DatetimeIndex)):
            return DatetimeIndex(arg, tz=tz, name=name)
        elif utc:
            # DatetimeArray, DatetimeIndex
            return arg.tz_localize("utc")

        return arg

    elif unit is not None:
        if format is not None:
            raise ValueError("cannot specify both format and unit")
        if not _is_string_input(arg):
            return _to_datetime_with_unit(
                arg, unit, name, utc, errors, dayfirst=dayfirst, yearfirst=yearfirst
            )
        # strings ignore the unit, but an invalid one still raises
        get_default_reso(unit)
    elif getattr(arg, "ndim", 1) > 1:
        raise TypeError(
            "arg must be a string, datetime, list, tuple, 1-d array, or Series"
        )

    # warn if passing timedelta64, raise for PeriodDtype
    # NB: this must come after unit transformation
    try:
        arg, _ = maybe_convert_dtype(arg, copy=False, tz=libtimezones.maybe_get_tz(tz))
    except TypeError:
        if errors == "coerce":
            npvalues = np.full(len(arg), np.datetime64("NaT", "ns"))
            return DatetimeIndex(npvalues, name=name)
        raise
    except OutOfBoundsDatetime:
        if errors == "raise":
            raise
        # GH#68926 coerce just the out-of-range entries; NaN maps to NaT
        oob = float_outside_int64(np.asarray(arg))
        if not oob.any():
            # defensive
            raise
        arg = np.where(oob, np.nan, arg)
        arg, _ = maybe_convert_dtype(arg, copy=False, tz=libtimezones.maybe_get_tz(tz))

    arg = ensure_object(arg)

    if format is None:
        format = _guess_datetime_format_for_array(arg, dayfirst=dayfirst)

    # `format` could be inferred, or user didn't ask for mixed-format parsing.
    if format is not None and format != "mixed":
        return _array_strptime_with_fallback(arg, name, utc, format, exact, errors)

    result, tz_parsed = objects_to_datetime64(
        arg,
        dayfirst=dayfirst,
        yearfirst=yearfirst,
        utc=utc,
        errors=errors,
    )

    if tz_parsed is not None:
        # We can take a shortcut since the datetime64 numpy array
        # is in UTC
        out_unit = np.datetime_data(result.dtype)[0]
        out_unit = cast("TimeUnit", out_unit)
        dtype = tz_to_dtype(tz_parsed, out_unit)
        dt64_values = result.view(f"M8[{dtype.unit}]")
        dta = DatetimeArray._simple_new(dt64_values, dtype=dtype)
        return DatetimeIndex._simple_new(dta, name=name)

    return _box_as_indexlike(result, utc=utc, name=name)


def _is_string_input(arg) -> bool:
    """
    Whether every entry of 1D ``arg`` is a string or None/NaN/NA.

    ``unit`` applies only to numerics, so such input is parsed exactly as it
    would be without ``unit``, including format inference (GH#63472).
    """
    if not hasattr(arg, "dtype"):
        # e.g. range or deque
        arg = np.asarray(arg, dtype=object)
    if arg.ndim != 1:
        return False
    dtype = arg.dtype
    if isinstance(dtype, np.dtype):
        if dtype.kind in "UT":
            return True
        # unlike is_all_strings, allow missing values
        return dtype == object and lib.is_string_array(np.asarray(arg), skipna=True)  # ty: ignore[unsound-return]
    return is_all_strings(arg)


def _array_strptime_with_fallback(
    arg,
    name,
    utc: bool,
    fmt: str,
    exact: bool,
    errors: str,
) -> Index:
    """
    Call array_strptime, with fallback behavior depending on 'errors'.
    """
    result, tz_out = array_strptime(arg, fmt, exact=exact, errors=errors, utc=utc)
    if tz_out is not None:
        unit = np.datetime_data(result.dtype)[0]
        unit = cast("TimeUnit", unit)
        dtype = DatetimeTZDtype(tz=tz_out, unit=unit)
        dta = DatetimeArray._simple_new(result, dtype=dtype)
        if utc:
            dta = dta.tz_convert("UTC")
        return Index(dta, name=name, copy=False)
    elif result.dtype != object and utc:
        unit = np.datetime_data(result.dtype)[0]
        unit = cast("TimeUnit", unit)
        res = Index(result, dtype=f"M8[{unit}, UTC]", name=name, copy=False)
        return res
    return Index(result, dtype=result.dtype, name=name, copy=False)


def _to_datetime_with_unit(
    arg,
    unit,
    name,
    utc: bool,
    errors: str,
    dayfirst,
    yearfirst,
) -> Index:
    """
    to_datetime specalized to the case where a 'unit' is passed.
    """
    arg = extract_array(arg, extract_numpy=True)

    # convert to an ndarray because tslib.array_to_datetime expects an ndarray argument
    if isinstance(arg, IntegerArray):
        mask = arg._mask if arg._hasna else None
        arg = arg._data
        if mask is not None:
            # set to 0 to avoid OOB on masked values (setting iNaT only works for int64)
            # will get converted to NaT later
            arg = arg.copy()
            arg[mask] = 0
    else:
        mask = None
        arg = np.asarray(arg)

    if arg.dtype.kind in "iu":
        # Note we can't do "f" here because that could induce unwanted
        #  rounding GH#14156, GH#20445

        # GH#60677 unsigned integers > int64 max overflow silently
        # when cast to datetime64 (which is backed by int64)
        if arg.dtype == np.dtype("uint64"):
            mask_oob = arg > np.iinfo(np.int64).max
            if mask_oob.any():
                if errors == "raise":
                    raise OutOfBoundsDatetime(
                        f"cannot convert input with unit '{unit}'"
                    )

                arg = arg.astype(object)
                if mask is not None:
                    arg[mask] = None
                return _to_datetime_with_unit(
                    arg, unit, name, utc, errors, dayfirst, yearfirst
                )
        arr = arg.astype(f"datetime64[{unit}]", copy=False)
        if unit not in ["us", "ns"]:
            out_unit = get_default_reso(unit)
            try:
                arr = astype_overflowsafe(arr, np.dtype(f"M8[{out_unit}]"), copy=False)
            except OutOfBoundsDatetime:
                if errors == "raise":
                    raise
                arg = arg.astype(object)
                if mask is not None:
                    arg[mask] = None
                return _to_datetime_with_unit(
                    arg, unit, name, utc, errors, dayfirst, yearfirst
                )
        if mask is not None:
            arr[mask] = iNaT
        tz_parsed = None

    elif arg.dtype.kind == "f":
        mask = np.isnan(arg)
        with np.errstate(invalid="ignore"):
            int_values = arg.astype(np.int64)
        # On ARM, float-to-int64 overflow saturates to INT64_MAX
        # instead of wrapping, which makes the arg == int_values
        # check pass incorrectly for OOB values like float(2**63).
        # Exclude values outside the int64 domain from the check.
        i64 = np.iinfo(np.int64)
        in_int64_range = (arg >= np.float64(i64.min)) & (arg < np.float64(i64.max))
        if (mask | (in_int64_range & (arg == int_values))).all():
            # With all-round-or-NaN entries, we give the requested unit
            #  back like with integers
            result = _to_datetime_with_unit(
                int_values,
                unit=unit,
                name=name,
                utc=utc,
                errors=errors,
                dayfirst=dayfirst,
                yearfirst=yearfirst,
            )
            result._data[mask] = NaT
            return result

        arg = arg.astype("float64", copy=False)
        with np.errstate(over="raise"):
            try:
                arr = cast_from_unit_vectorized(arg, unit=unit)
            except OutOfBoundsDatetime as err:
                if errors != "raise":
                    return _to_datetime_with_unit(
                        arg.astype(object),
                        unit,
                        name,
                        utc,
                        errors,
                        dayfirst,
                        yearfirst,
                    )
                raise OutOfBoundsDatetime(
                    f"cannot convert input with unit '{unit}'"
                ) from err

        arr = arr.view("M8[ns]")
        tz_parsed = None
    else:
        arg = arg.astype(object, copy=False)
        arr, tz_parsed = tslib.array_to_datetime(
            arg,
            utc=utc,
            errors=errors,
            dayfirst=dayfirst,
            yearfirst=yearfirst,
            unit_for_numerics=unit,
        )

    result = DatetimeIndex(arr, name=name)
    if not isinstance(result, DatetimeIndex):
        return result

    # GH#23758: We may still need to localize the result with tz
    # GH#25546: Apply tz_parsed first (from arg), then tz (from caller)
    # result will be naive but in UTC
    result = result.tz_localize("UTC").tz_convert(tz_parsed)

    if utc:
        if result.tz is None:
            result = result.tz_localize("utc")
        else:
            result = result.tz_convert("utc")
    return result


def _adjust_to_origin(arg, origin, unit, errors: DateTimeErrorChoices = "raise"):
    """
    Helper function for to_datetime.
    Adjust input argument to the specified origin

    Parameters
    ----------
    arg : list, tuple, ndarray, Series, Index
        date to be adjusted
    origin : 'julian' or Timestamp
        origin offset for the arg
    unit : str
        passed unit from to_datetime, must be 'D'
    errors : {'raise', 'coerce'}, default 'raise'
        under ``"coerce"``, values for which ``origin + value`` overflows
        datetime64 become ``NaT`` instead of raising.

    Returns
    -------
    DatetimeArray, ndarray, or scalar of adjusted date(s)
    """
    if origin == "julian":
        original = arg
        j0 = Timestamp(0).to_julian_date()
        if unit != "D":
            raise ValueError("unit must be 'D' for origin='julian'")
        try:
            arg = arg - j0
        except TypeError as err:
            raise ValueError(
                "incompatible 'arg' type for given 'origin'='julian'"
            ) from err

        # preemptively check this for a nice range
        j_max = Timestamp.max.to_julian_date() - j0
        j_min = Timestamp.min.to_julian_date() - j0
        if np.any(arg > j_max) or np.any(arg < j_min):
            raise OutOfBoundsDatetime(
                f"{original} is Out of Bounds for origin='julian'"
            )
    else:
        # arg must be numeric
        if not (
            (is_integer(arg) or is_float(arg)) or is_numeric_dtype(np.asarray(arg))
        ):
            raise ValueError(
                f"'{arg}' is not compatible with origin='{origin}'; "
                "it must be numeric with a unit specified"
            )

        # we are going to offset back to unix / epoch time
        try:
            if lib.is_integer(origin) or lib.is_float(origin):
                offset = Timestamp(origin, unit=unit)
            else:
                offset = Timestamp(origin)
        except OutOfBoundsDatetime as err:
            raise OutOfBoundsDatetime(f"origin {origin} is Out of Bounds") from err
        except ValueError as err:
            raise ValueError(
                f"origin {origin} cannot be converted to a Timestamp"
            ) from err

        if offset.tz is not None:
            raise ValueError(f"origin offset {offset} must be tz-naive")
        tda = extract_array(to_timedelta(arg, unit=unit, errors=errors))
        try:
            arg = offset + tda
        except (OutOfBoundsDatetime, OutOfBoundsTimedelta, OverflowError) as err:
            # GH#63419 the timedeltas fit their own resolution, but
            # offset + tda overflows datetime64
            if errors == "raise":
                if isinstance(err, OutOfBoundsDatetime):
                    raise
                raise OutOfBoundsDatetime(
                    f"cannot add values to origin {origin} without overflow"
                ) from err
            if isinstance(tda, Timedelta):
                arg = NaT
            else:
                # adding to NaT cannot overflow
                assert isinstance(offset, Timestamp)
                arg = _coerce_origin_overflow(offset, tda)
    return arg


def _coerce_origin_overflow(offset: Timestamp, tda: TimedeltaArray) -> DatetimeArray:
    """
    Redo ``offset + tda`` with entries that cannot be represented in the
    resolution the addition would produce coerced to NaT.
    """
    res_unit = tda.unit if tda._creso >= offset._creso else offset.unit
    pps_res = periods_per_second(max(tda._creso, offset._creso))
    # exact conversion factors as Python ints to avoid intermediate overflow
    td_factor = pps_res // periods_per_second(tda._creso)
    off_factor = pps_res // periods_per_second(offset._creso)
    offset_i8 = int(offset._value) * off_factor

    i8max = np.iinfo(np.int64).max
    if not -i8max <= offset_i8 <= i8max:
        # the origin itself is not representable in the result resolution,
        # so no entry can be computed
        nat_vals = np.full(len(tda), iNaT).view(f"M8[{res_unit}]")
        return DatetimeArray._simple_new(nat_vals, dtype=nat_vals.dtype)

    # valid iff the sum stays within [-i8max, i8max] (-2**63 is the NaT
    # sentinel) and the timedelta itself is castable to the result unit
    hi = min((i8max - offset_i8) // td_factor, i8max // td_factor)
    lo = max(-((i8max + offset_i8) // td_factor), -(i8max // td_factor))

    i8vals = tda.asi8
    mask = (i8vals < lo) | (i8vals > hi)
    new_vals = np.where(mask, iNaT, i8vals).view(tda.dtype)
    tda = type(tda)._simple_new(new_vals, dtype=tda.dtype)
    return offset + tda  # ty: ignore[unsound-return]


@overload
def to_datetime(
    arg: DatetimeScalar,
    errors: DateTimeErrorChoices = ...,
    dayfirst: bool = ...,
    yearfirst: bool = ...,
    utc: bool = ...,
    format: str | None = ...,
    exact: bool = ...,
    unit: str | None = ...,
    origin=...,
    cache: bool = ...,
) -> Timestamp: ...


@overload
def to_datetime(
    arg: Series | DictConvertible,
    errors: DateTimeErrorChoices = ...,
    dayfirst: bool = ...,
    yearfirst: bool = ...,
    utc: bool = ...,
    format: str | None = ...,
    exact: bool = ...,
    unit: str | None = ...,
    origin=...,
    cache: bool = ...,
) -> Series: ...


@overload
def to_datetime(
    arg: list[Any] | tuple[Any, ...] | Index | ArrayLike,
    errors: DateTimeErrorChoices = ...,
    dayfirst: bool = ...,
    yearfirst: bool = ...,
    utc: bool = ...,
    format: str | None = ...,
    exact: bool = ...,
    unit: str | None = ...,
    origin=...,
    cache: bool = ...,
) -> DatetimeIndex: ...


@set_module("pandas")
def to_datetime(
    arg: DatetimeScalarOrArrayConvertible | DictConvertible,
    errors: DateTimeErrorChoices = "raise",
    dayfirst: bool = False,
    yearfirst: bool = False,
    utc: bool = False,
    format: str | None = None,
    exact: bool | lib.NoDefault = lib.no_default,
    unit: str | None = None,
    origin: str = "unix",
    cache: bool = True,
) -> DatetimeIndex | Series | DatetimeScalar | NaTType:
    """
    Convert argument to datetime.

    This function converts a scalar, array-like, :class:`Series` or
    :class:`DataFrame`/dict-like to a pandas datetime object.

    Parameters
    ----------
    arg : int, float, str, datetime, list, tuple, 1-d array, Series, DataFrame/dict-like
        The object to convert to a datetime. If a :class:`DataFrame` is provided, the
        method expects minimally the following columns: :const:`"year"`,
        :const:`"month"`, :const:`"day"`. The column "year"
        must be specified in 4-digit format.
    errors : {'raise', 'coerce'}, default 'raise'
        - If :const:`'raise'`, then invalid parsing will raise an exception.
        - If :const:`'coerce'`, then invalid parsing will be set as :const:`NaT`.
    dayfirst : bool, default False
        Specify a date parse order if `arg` is str or is list-like.
        If :const:`True`, parses dates with the day first, e.g. :const:`"10/11/12"`
        is parsed as :const:`2012-11-10`.

        .. warning::

            ``dayfirst=True`` is not strict, but will prefer to parse
            with day first.

    yearfirst : bool, default False
        Specify a date parse order if `arg` is str or is list-like.

        - If :const:`True` parses dates with the year first, e.g.
          :const:`"10/11/12"` is parsed as :const:`2010-11-12`.
        - If both `dayfirst` and `yearfirst` are :const:`True`, `yearfirst` is
          preceded (same as ``dateutil``).

        .. warning::

            ``yearfirst=True`` is not strict, but will prefer to parse
            with year first.

    utc : bool, default False
        Control timezone-related parsing, localization and conversion.

        - If :const:`True`, the function *always* returns a timezone-aware
          UTC-localized :class:`Timestamp`, :class:`Series` or
          :class:`DatetimeIndex`. To do this, timezone-naive inputs are
          *localized* as UTC, while timezone-aware inputs are *converted* to UTC.

        - If :const:`False` (default), inputs will not be coerced to UTC.
          Timezone-naive inputs will remain naive, while timezone-aware ones
          will keep their time offsets. Limitations exist for mixed
          offsets (typically, daylight savings), see :ref:`Examples
          <to_datetime_tz_examples>` section for details.

        See also: pandas general documentation about `timezone conversion and
        localization
        <https://pandas.pydata.org/docs/user_guide/timeseries.html
        #time-zone-handling>`_.

    format : str, default None
        The strftime to parse time, e.g. :const:`"%d/%m/%Y"`. See
        `strftime documentation
        <https://docs.python.org/3/library/datetime.html
        #strftime-and-strptime-behavior>`_ for more information on choices, though
        note that :const:`"%f"` will parse all the way up to nanoseconds.
        You can also pass:

        - "ISO8601", to parse any `ISO8601 <https://en.wikipedia.org/wiki/ISO_8601>`_
          time string (not necessarily in exactly the same format);
        - "mixed", to infer the format for each element individually. This is risky,
          and you should probably use it along with `dayfirst`.

        If ``format`` is not given and the first non-null element is a string,
        pandas tries to infer the format from that element and, if it can, uses it
        to parse all elements. With ``errors="coerce"``, elements that do not
        match the inferred format become :const:`NaT`; otherwise, a ``ValueError``
        is raised. A common case is ISO8601 strings with and without fractional
        seconds, since :meth:`datetime.datetime.isoformat` omits the fractional
        part when the microsecond is 0; pass ``format="ISO8601"`` for such input.
        If the format cannot be inferred, each element is parsed individually
        (with a ``UserWarning`` if there is more than one non-null element). See
        :ref:`Examples <to_datetime_format_inference_examples>`.

        .. deprecated:: 3.1.0

            Passing integer or float values together with ``format`` is
            deprecated; cast them to strings first. In a future version numeric
            values will be interpreted as epochs via ``unit`` instead, and
            ``format`` will only apply to string input.

        .. note::

            If a :class:`DataFrame` is passed, then `format` has no effect.

        .. note::

            When using ``format``, any datetime components not present in the
            format string default to ``1900-01-01 00:00:00``, consistent with
            Python's :meth:`datetime.datetime.strptime` behavior. For example,
            ``to_datetime(["1", "2"], format="%d")`` returns dates in January 1900.
            The ``origin`` parameter does not affect string parsing via ``format``;
            it only applies to numeric input interpreted through ``unit``.

    exact : bool, default True
        Control how `format` is used:

        - If :const:`True`, require an exact `format` match.
        - If :const:`False`, allow the `format` to match anywhere in the target
          string.

        Cannot be used alongside ``format='ISO8601'`` or ``format='mixed'``.
    unit : str, default 'ns'
        The unit of the numeric arg (Y, M, W, D, h, m, s, ms, us, ns, ps,
        fs, as). Specifies the unit of the input values when `arg` is numeric
        (int or float), interpreted relative to ``origin``.
        For example, with ``unit='ms'`` and ``origin='unix'``, the input values
        are treated as millisecond offsets from the Unix epoch (1970-01-01).

        This does not truncate or round datetime-like inputs to the given unit.
        To change the resolution of the result, use :meth:`Series.dt.as_unit`.
        To truncate datetime values, use :meth:`Series.dt.floor` or
        :meth:`Series.dt.normalize`.

        Only applicable to numeric input; has no effect on datetime-like input
        or when ``format`` is specified.
    origin : scalar, default 'unix'
        Define the reference date. The numeric values would be parsed as number
        of units (defined by ``unit``) since this reference date.

        - If :const:`'unix'` (or POSIX) time; origin is set to 1970-01-01.
        - If :const:`'julian'`, unit must be :const:`'D'`, and origin is set to
          beginning of Julian Calendar. Julian day number :const:`0` is assigned
          to the day starting at noon on January 1, 4713 BC.
        - If Timestamp convertible (Timestamp, dt.datetime, np.datetime64 or date
          string), origin is set to Timestamp identified by origin.
        - If a float or integer, origin is the difference
          (in units determined by the ``unit`` argument) relative to 1970-01-01.

        .. note::

            This parameter only affects numeric input used with ``unit``.
            It does not affect string parsing via ``format``. See the ``format``
            parameter for how defaults are handled during string parsing.
    cache : bool, default True
        If :const:`True`, use a cache of unique, converted dates to apply the
        datetime conversion. May produce significant speed-up when parsing
        duplicate date strings, especially ones with timezone offsets. The cache
        is only used when there are at least 50 values. The presence of
        out-of-bounds values will render the cache unusable and may slow down
        parsing.

    Returns
    -------
    datetime
        If parsing succeeded.
        Return type depends on input (types in parenthesis correspond to
        fallback in case of unsuccessful timezone or out-of-range timestamp
        parsing):

        - scalar: :class:`Timestamp` (or :class:`datetime.datetime`)
        - array-like: :class:`DatetimeIndex` (or :class:`Series` with
          :class:`object` dtype containing :class:`datetime.datetime`)
        - Series: :class:`Series` of :class:`datetime64` dtype (or
          :class:`Series` of :class:`object` dtype containing
          :class:`datetime.datetime`)
        - DataFrame: :class:`Series` of :class:`datetime64` dtype (or
          :class:`Series` of :class:`object` dtype containing
          :class:`datetime.datetime`)

    Raises
    ------
    ParserError
        When parsing a date from string fails.
    ValueError
        When another datetime conversion error happens. For example when one
        of 'year', 'month', day' columns is missing in a :class:`DataFrame`, or
        when a Timezone-aware :class:`datetime.datetime` is found in an array-like
        of mixed time offsets, and ``utc=False``, or when parsing datetimes
        with mixed time zones unless ``utc=True``. If parsing datetimes with mixed
        time zones, please specify ``utc=True``.

    See Also
    --------
    DataFrame.astype : Cast argument to a specified dtype.
    to_timedelta : Convert argument to timedelta.
    convert_dtypes : Convert dtypes.

    Notes
    -----

    Many input types are supported, and lead to different output types:

    - **scalars** can be int, float, str, datetime object (from stdlib :mod:`datetime`
      module or :mod:`numpy`). They are converted to :class:`Timestamp` when
      possible, otherwise they are converted to :class:`datetime.datetime`.
      None/NaN/null scalars are converted to :const:`NaT`.

    - **array-like** can contain int, float, str, datetime objects. They are
      converted to :class:`DatetimeIndex` when possible, otherwise they are
      converted to :class:`Index` with :class:`object` dtype, containing
      :class:`datetime.datetime`. None/NaN/null entries are converted to
      :const:`NaT` in both cases.

    - **Series** are converted to :class:`Series` with :class:`datetime64`
      dtype when possible, otherwise they are converted to :class:`Series` with
      :class:`object` dtype, containing :class:`datetime.datetime`. None/NaN/null
      entries are converted to :const:`NaT` in both cases.

    - **DataFrame/dict-like** are converted to :class:`Series` with
      :class:`datetime64` dtype. For each row a datetime is created from assembling
      the various dataframe columns. Column keys can be common abbreviations
      like ['year', 'month', 'day', 'minute', 'second', 'ms', 'us', 'ns']) or
      plurals of the same.

    The following causes are responsible for :class:`datetime.datetime` objects
    being returned (possibly inside an :class:`Index` or a :class:`Series` with
    :class:`object` dtype) instead of a proper pandas designated type
    (:class:`Timestamp`, :class:`DatetimeIndex` or :class:`Series`
    with :class:`datetime64` dtype):

    - when any input element is before :const:`Timestamp.min` or after
      :const:`Timestamp.max`, see `timestamp limitations
      <https://pandas.pydata.org/docs/user_guide/timeseries.html
      #timeseries-timestamp-limits>`_.

    - when ``utc=False`` (default) and the input is an array-like or
      :class:`Series` containing mixed naive/aware datetime, or aware with mixed
      time offsets. Note that this happens in the (quite frequent) situation when
      the timezone has a daylight savings policy. In that case you may wish to
      use ``utc=True``.

    Examples
    --------

    **Handling various input formats**

    Assembling a datetime from multiple columns of a :class:`DataFrame`. The keys
    can be common abbreviations like ['year', 'month', 'day', 'minute', 'second',
    'ms', 'us', 'ns']) or plurals of the same

    >>> df = pd.DataFrame({"year": [2015, 2016], "month": [2, 3], "day": [4, 5]})
    >>> pd.to_datetime(df)
    0   2015-02-04
    1   2016-03-05
    dtype: datetime64[us]

    Using a unix epoch time

    >>> pd.to_datetime(1490195805, unit="s")
    Timestamp('2017-03-22 15:16:45')
    >>> pd.to_datetime(1490195805433502912, unit="ns")
    Timestamp('2017-03-22 15:16:45.433502912')

    .. warning:: For float arg, precision rounding might happen. To prevent
        unexpected behavior use a fixed-width exact type.

    Using a non-unix epoch origin

    >>> pd.to_datetime([1, 2, 3], unit="D", origin=pd.Timestamp("1960-01-01"))
    DatetimeIndex(['1960-01-02', '1960-01-03', '1960-01-04'],
                  dtype='datetime64[us]', freq=None)

    .. _to_datetime_format_inference_examples:

    **Inferring the format**

    Elements in a different format from the first one raise a ``ValueError``:

    >>> pd.to_datetime(
    ...     ["2018-10-26 12:00:00.500", "2018-10-26 12:00:01"]
    ... )  # doctest: +SKIP
    ValueError: time data "2018-10-26 12:00:01" doesn't match format
    "%Y-%m-%d %H:%M:%S.%f". You might want to try: ...

    Use ``format="ISO8601"`` instead:

    >>> pd.to_datetime(
    ...     ["2018-10-26 12:00:00.500", "2018-10-26 12:00:01"], format="ISO8601"
    ... )
    DatetimeIndex(['2018-10-26 12:00:00.500000', '2018-10-26 12:00:01'],
                  dtype='datetime64[us]', freq=None)

    **Differences with strptime behavior**

    :const:`"%f"` will parse all the way up to nanoseconds.

    >>> pd.to_datetime("2018-10-26 12:00:00.0000000011", format="%Y-%m-%d %H:%M:%S.%f")
    Timestamp('2018-10-26 12:00:00.000000001')

    **Non-convertible date/times**

    Passing ``errors='coerce'`` will force an out-of-bounds date to :const:`NaT`,
    in addition to forcing non-dates (or non-parseable dates) to :const:`NaT`.

    >>> pd.to_datetime("invalid for Ymd", format="%Y%m%d", errors="coerce")
    NaT

    .. _to_datetime_tz_examples:

    **Timezones and time offsets**

    The default behaviour (``utc=False``) is as follows:

    - Timezone-naive inputs are converted to timezone-naive :class:`DatetimeIndex`:

    >>> pd.to_datetime(["2018-10-26 12:00:00", "2018-10-26 13:00:15"])
    DatetimeIndex(['2018-10-26 12:00:00', '2018-10-26 13:00:15'],
                  dtype='datetime64[us]', freq=None)

    - Timezone-aware inputs *with constant time offset* are converted to
      timezone-aware :class:`DatetimeIndex`:

    >>> pd.to_datetime(["2018-10-26 12:00 -0500", "2018-10-26 13:00 -0500"])
    DatetimeIndex(['2018-10-26 12:00:00-05:00', '2018-10-26 13:00:00-05:00'],
                  dtype='datetime64[us, UTC-05:00]', freq=None)

    - However, timezone-aware inputs *with mixed time offsets* (for example
      issued from a timezone with daylight savings, such as Europe/Paris)
      are **not successfully converted** to a :class:`DatetimeIndex`.
      Parsing datetimes with mixed time zones will raise a ValueError unless
      ``utc=True``:

    >>> pd.to_datetime(
    ...     ["2020-10-25 02:00 +0200", "2020-10-25 04:00 +0100"]
    ... )  # doctest: +SKIP
    ValueError: Mixed timezones detected. Pass utc=True in to_datetime
    or tz='UTC' in DatetimeIndex to convert to a common timezone.

    - To create a :class:`Series` with mixed offsets and ``object`` dtype, please use
      :meth:`Series.apply` and :func:`datetime.datetime.strptime`:

    >>> import datetime as dt
    >>> ser = pd.Series(["2020-10-25 02:00 +0200", "2020-10-25 04:00 +0100"])
    >>> ser.apply(lambda x: dt.datetime.strptime(x, "%Y-%m-%d %H:%M %z"))
    0    2020-10-25 02:00:00+02:00
    1    2020-10-25 04:00:00+01:00
    dtype: object

    - A mix of timezone-aware and timezone-naive inputs will also raise a ValueError
      unless ``utc=True``:

    >>> from datetime import datetime
    >>> pd.to_datetime(
    ...     ["2020-01-01 01:00:00-01:00", datetime(2020, 1, 1, 3, 0)]
    ... )  # doctest: +SKIP
    ValueError: Mixed timezones detected. Pass utc=True in to_datetime
    or tz='UTC' in DatetimeIndex to convert to a common timezone.

    |

    Setting ``utc=True`` solves most of the above issues:

    - Timezone-naive inputs are *localized* as UTC

    >>> pd.to_datetime(["2018-10-26 12:00", "2018-10-26 13:00"], utc=True)
    DatetimeIndex(['2018-10-26 12:00:00+00:00', '2018-10-26 13:00:00+00:00'],
                  dtype='datetime64[us, UTC]', freq=None)

    - Timezone-aware inputs are *converted* to UTC (the output represents the
      exact same datetime, but viewed from the UTC time offset `+00:00`).

    >>> pd.to_datetime(["2018-10-26 12:00 -0530", "2018-10-26 12:00 -0500"], utc=True)
    DatetimeIndex(['2018-10-26 17:30:00+00:00', '2018-10-26 17:00:00+00:00'],
                  dtype='datetime64[us, UTC]', freq=None)

    - Inputs can contain both string or datetime, the above
      rules still apply

    >>> pd.to_datetime(["2018-10-26 12:00", datetime(2020, 1, 1, 18)], utc=True)
    DatetimeIndex(['2018-10-26 12:00:00+00:00', '2020-01-01 18:00:00+00:00'],
                  dtype='datetime64[us, UTC]', freq=None)
    """
    if errors not in ("raise", "coerce"):
        raise ValueError("errors must be one of 'raise', or 'coerce'.")
    if isinstance(format, np.str_):
        # GH#72491 the Cython parsers require an exact str, not np.str_
        format = str(format)
    if exact is not lib.no_default and format in {"mixed", "ISO8601"}:
        raise ValueError("Cannot use 'exact' when 'format' is 'mixed' or 'ISO8601'")
    if arg is None:
        return NaT

    if origin != "unix":
        # Capture name/index before _adjust_to_origin replaces arg with a
        # DatetimeArray (or Timestamp scalar) for non-julian origins.
        arg_name = getattr(arg, "name", None)
        arg_index = arg.index if isinstance(arg, ABCSeries) else None
        is_series = isinstance(arg, ABCSeries)
        arg = _adjust_to_origin(arg, origin, unit, errors=errors)  # ty: ignore[invalid-assignment]
        if origin != "julian":
            # GH#63419 _adjust_to_origin already produced the final datetime
            # result; localize and re-wrap into the input's container type.
            if utc:
                arg = arg.tz_localize("utc")  # type: ignore[union-attr]  # ty: ignore[missing-union-attribute]
            if is_series:
                from pandas import Series

                return Series(arg, index=arg_index, name=arg_name)
            if is_list_like(arg):
                return DatetimeIndex(arg, name=arg_name)
            else:
                return arg  # type: ignore[return-value]  # ty: ignore[invalid-explicit-return]

    convert_listlike = partial(
        _convert_listlike_datetimes,
        utc=utc,
        unit=unit,
        dayfirst=dayfirst,
        yearfirst=yearfirst,
        errors=errors,
        exact=exact,  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]
    )
    result: Timestamp | NaTType | Series | Index

    if isinstance(arg, Timestamp):
        result = arg
        if utc:
            if arg.tz is not None:
                result = arg.tz_convert("utc")
            else:
                result = arg.tz_localize("utc")
    elif isinstance(arg, ABCSeries):
        cache_array = _maybe_cache(arg, format, cache, convert_listlike, unit)
        if not cache_array.empty:
            # see _convert_and_box_cache re: astype
            result = arg.map(cache_array).astype(cache_array.dtype)
        else:
            values = convert_listlike(arg._values, format)
            result = arg._constructor(values, index=arg.index, name=arg.name)
    elif isinstance(arg, (ABCDataFrame, abc.MutableMapping)):
        result = _assemble_from_unit_mappings(arg, errors, utc)
    elif isinstance(arg, Index):
        cache_array = _maybe_cache(arg, format, cache, convert_listlike, unit)
        if not cache_array.empty:
            result = _convert_and_box_cache(arg, cache_array, name=arg.name)
        else:
            result = convert_listlike(arg, format, name=arg.name)  # ty: ignore[invalid-assignment]
    elif is_list_like(arg):
        try:
            # error: Argument 1 to "_maybe_cache" has incompatible type
            # "Union[float, str, datetime, List[Any], Tuple[Any, ...], ExtensionArray,
            # ndarray[Any, Any], Series]"; expected "Union[List[Any], Tuple[Any, ...],
            # Union[Union[ExtensionArray, ndarray[Any, Any]], Index, Series], Series]"
            argc = cast(
                "list[Any] | tuple[Any, ...] | ExtensionArray | np.ndarray | Series "
                "| Index",  # ty: ignore[implicit-string-concatenation-in-annotation]
                arg,
            )
            cache_array = _maybe_cache(argc, format, cache, convert_listlike, unit)
        except OutOfBoundsDatetime:
            # caching attempts to create a DatetimeIndex, which may raise
            # an OOB. If that's the desired behavior, then just reraise...
            if errors == "raise":
                raise
            # ... otherwise, continue without the cache.
            from pandas import Series

            cache_array = Series([], dtype=object)  # just an empty array
        if not cache_array.empty:
            result = _convert_and_box_cache(argc, cache_array)  # ty: ignore[possibly-unresolved-reference]
        else:
            result = convert_listlike(argc, format)  # ty: ignore[invalid-assignment, possibly-unresolved-reference]
    else:
        result = convert_listlike(np.array([arg]), format)[0]  # ty: ignore[unsound-assignment]
        if isinstance(arg, bool) and isinstance(result, np.bool_):
            result = bool(result)  # TODO: avoid this kludge.  # ty: ignore[invalid-assignment]

    #  error: Incompatible return value type (got "Union[Timestamp, NaTType,
    # Series, Index]", expected "Union[DatetimeIndex, Series, float, str,
    # NaTType, None]")
    return result  # type: ignore[return-value]  # ty: ignore[invalid-explicit-return]


# mappings for assembling units
_unit_map = {
    "year": "year",
    "years": "year",
    "month": "month",
    "months": "month",
    "day": "day",
    "days": "day",
    "hour": "h",
    "hours": "h",
    "minute": "m",
    "minutes": "m",
    "second": "s",
    "seconds": "s",
    "ms": "ms",
    "millisecond": "ms",
    "milliseconds": "ms",
    "us": "us",
    "microsecond": "us",
    "microseconds": "us",
    "ns": "ns",
    "nanosecond": "ns",
    "nanoseconds": "ns",
}


def stringify_numeric_column(values: Series) -> Series:
    """
    Cast a numeric column to object-dtype strings so that to_datetime with a
    ``format`` doesn't have to infer how to interpret numeric input. GH#55663

    Floats that can't be represented as int64 (e.g. +/-inf) get their plain
    ``str`` form, which fails to parse downstream: raise for errors="raise",
    NaT for errors="coerce".
    """
    notna_mask = values.notna().to_numpy()
    int_mask = notna_mask
    if is_float_dtype(values.dtype):
        iinfo = np.iinfo(np.int64)
        # float64(iinfo.max) rounds up to 2**63, just out of range, so
        # exclude the right endpoint
        in_range = values.between(iinfo.min, iinfo.max, inclusive="left")
        int_mask = notna_mask & in_range.to_numpy(dtype=bool, na_value=False)

    result = np.full(len(values), np.nan, dtype=object)
    oob_mask = notna_mask & ~int_mask
    if oob_mask.any():
        result[oob_mask] = np.asarray(values[oob_mask].astype(str), dtype=object)
    if int_mask.any():
        result[int_mask] = np.asarray(
            values[int_mask].astype("int64").astype(str), dtype=object
        )
    return values._constructor(
        result, index=values.index, name=values.name, dtype=object
    )


def _assemble_from_unit_mappings(
    arg, errors: DateTimeErrorChoices, utc: bool
) -> Series:
    """
    assemble the unit specified fields from the arg (DataFrame)
    Return a Series for actual parsing

    Parameters
    ----------
    arg : DataFrame
    errors : {'raise', 'coerce'}, default 'raise'

        - If :const:`'raise'`, then invalid parsing will raise an exception
        - If :const:`'coerce'`, then invalid parsing will be set as :const:`NaT`
    utc : bool
        Whether to convert/localize timestamps to UTC.

    Returns
    -------
    Series
    """
    from pandas import (
        DataFrame,
        Series,
        to_numeric,
        to_timedelta,
    )

    arg = DataFrame(arg)
    if not arg.columns.is_unique:
        raise ValueError("cannot assemble with duplicate keys")

    # replace passed unit with _unit_map
    def f(value):
        if value in _unit_map:
            return _unit_map[value]

        # m is case significant
        if value.lower() in _unit_map:
            return _unit_map[value.lower()]

        return value

    unit = {k: f(k) for k in arg.keys()}
    unit_rev = {v: k for k, v in unit.items()}

    # we require at least Ymd
    required = ["year", "month", "day"]
    req = set(required) - set(unit_rev.keys())
    if len(req):
        _required = ",".join(sorted(req))
        raise ValueError(
            "to assemble mappings requires at least that "
            f"[year, month, day] be specified: [{_required}] is missing"
        )

    # keys we don't recognize
    excess = set(unit_rev.keys()) - set(_unit_map.values())
    if len(excess):
        _excess = ",".join(sorted(excess))
        raise ValueError(
            f"extra keys have been passed to the datetime assemblage: [{_excess}]"
        )

    def coerce(values):
        # we allow coercion to if errors allows
        values = to_numeric(values, errors=errors)

        # prevent precision issues in case of float32 # GH#60506
        if is_float_dtype(values.dtype):  # ty: ignore[missing-union-attribute]
            values = values.astype("float64")  # ty: ignore[missing-union-attribute]

        # prevent overflow in case of int8 or int16
        if is_integer_dtype(values.dtype):  # ty: ignore[missing-union-attribute]
            values = values.astype("int64")  # ty: ignore[missing-union-attribute]
        return values

    # Convert field values to int64 arrays, tracking rows where a
    #  year/month/day column has NaN (e.g. from errors="coerce" parsing)
    nan_mask = np.zeros(len(arg), dtype=bool)

    field_spec = [
        ("year", 2000),
        ("month", 1),
        ("day", 1),
        ("h", 0),
        ("m", 0),
        ("s", 0),
    ]
    i32info = np.iinfo(np.int32)
    field_arrs = []
    # hour/minute/second columns that cannot go through datetime_from_fields
    #  (fractional e.g. hour=1.5, NaN, bool, or out-of-int32 values); added
    #  via to_timedelta below, keeping the column-wise semantics of the
    #  non-vectorized implementation
    td_units: list[tuple[UnitChoices, AnyArrayLike]] = []
    for field, default in field_spec:
        col_name = unit_rev.get(field)
        if col_name is None:
            field_arrs.append(np.zeros(len(arg), dtype=np.int64))
            continue
        vals = coerce(arg[col_name])
        arr = np.asarray(vals)

        if field in ("h", "m", "s"):
            # the npy_datetimestruct time fields are int32
            if is_integer_dtype(arr.dtype):
                fits_struct = len(arr) == 0 or (
                    arr.min() >= i32info.min and arr.max() <= i32info.max
                )
            elif is_float_dtype(arr.dtype):
                fits_struct = bool(
                    (
                        (arr == np.floor(arr))
                        & (arr >= i32info.min)
                        & (arr <= i32info.max)
                    ).all()
                )
            else:
                fits_struct = False
            if fits_struct:
                field_arrs.append(arr.astype(np.int64, copy=False))
            else:
                td_units.append((cast("UnitChoices", field), vals))  # ty: ignore[invalid-argument-type]
                field_arrs.append(np.zeros(len(arg), dtype=np.int64))
            continue

        # year/month/day
        if is_bool_dtype(vals.dtype):  # ty: ignore[missing-union-attribute]
            if errors == "raise":
                raise ValueError(
                    f"cannot assemble the datetimes: column {col_name!r} has dtype bool"
                )
            nan_mask[:] = True
            field_arrs.append(np.full(len(arg), default, dtype=np.int64))
            continue
        if not is_float_dtype(arr.dtype):
            field_arrs.append(arr.astype(np.int64, copy=False))
            continue
        isnan = np.isnan(arr)
        fractional = (~isnan) & (arr != np.floor(arr))
        if fractional.any() and errors == "raise":
            raise ValueError(
                f"cannot assemble the datetimes: column {col_name!r} "
                f"contains fractional values"
            )
        # +/-inf and values beyond int64 range cannot be cast meaningfully
        out_of_range = (arr >= 2**63) | (arr < -(2**63))
        if out_of_range.any() and errors == "raise":
            raise ValueError(
                f"cannot assemble the datetimes: column {col_name!r} "
                f"contains out-of-bounds values"
            )
        bad = isnan | fractional | out_of_range
        if bad.any():
            nan_mask[bad] = True
            arr = np.where(bad, default, arr)
        field_arrs.append(arr.astype(np.int64))

    # Construct datetime64[us] directly from fields, avoiding the
    # object-dtype round-trip through format="%Y%m%d" string parsing.
    # Rows with NaN in a year/month/day column get valid placeholders in
    # every field and NaT at the end; the Cython function writes iNaT for
    # invalid or out-of-bounds dates.
    if nan_mask.any():
        for idx, (_, default) in enumerate(field_spec):
            field_arrs[idx] = np.where(nan_mask, default, field_arrs[idx])

    year_arr, month_arr, day_arr, hour_arr, minute_arr, second_arr = field_arrs

    usecs, first_invalid = datetime_from_fields(
        year_arr,
        month_arr,
        day_arr,
        hour_arr,
        minute_arr,
        second_arr,
    )
    if first_invalid >= 0 and errors == "raise":
        bad_val = (
            f"{year_arr[first_invalid]}-{month_arr[first_invalid]:02d}"
            f"-{day_arr[first_invalid]:02d}"
        )
        if (
            hour_arr[first_invalid]
            or minute_arr[first_invalid]
            or second_arr[first_invalid]
        ):
            bad_val += (
                f" {hour_arr[first_invalid]:02d}:{minute_arr[first_invalid]:02d}"
                f":{second_arr[first_invalid]:02d}"
            )
        raise ValueError(
            f'cannot assemble the datetimes: invalid or out-of-bounds date "{bad_val}"'
        )
    # errors="coerce": invalid entries already have iNaT from Cython
    if nan_mask.any():
        usecs[nan_mask] = iNaT

    dt64_values = usecs.view("M8[us]")

    if utc:
        dta = DatetimeArray._simple_new(
            dt64_values, dtype=DatetimeTZDtype(tz="UTC", unit="us")
        )
        values = Series(dta, index=arg.index, copy=False)
    else:
        values = Series(dt64_values, index=arg.index, copy=False)

    # Add hour/minute/second columns that couldn't go through the
    #  vectorized path
    for u, vals in td_units:
        try:
            values += to_timedelta(vals, unit=u, errors=errors)
        except (TypeError, ValueError) as err:
            raise ValueError(
                f"cannot assemble the datetimes [{unit_rev[u]}]: {err}"
            ) from err

    # Add sub-second components as timedeltas
    units: list[UnitChoices] = ["ms", "us", "ns"]
    for u in units:
        value = unit_rev.get(u)
        if value is not None and value in arg:
            try:
                values += to_timedelta(coerce(arg[value]), unit=u, errors=errors)  # ty: ignore[no-matching-overload]
            except (TypeError, ValueError) as err:
                raise ValueError(
                    f"cannot assemble the datetimes [{value}]: {err}"
                ) from err
    return values


__all__ = [
    "DateParseError",
    "should_cache",
    "to_datetime",
]
