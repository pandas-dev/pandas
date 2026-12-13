cimport cython

from datetime import timezone

from cpython.datetime cimport (
    PyDate_Check,
    PyDateTime_Check,
    datetime,
    import_datetime,
    timedelta,
    tzinfo,
)
from cpython.object cimport PyObject

# import datetime C API
import_datetime()


cimport numpy as cnp
from numpy cimport (
    int32_t,
    int64_t,
    ndarray,
    uint8_t,
)

import numpy as np

cnp.import_array()

from pandas._libs.tslibs.dtypes cimport (
    abbrev_to_npy_unit,
    get_default_reso,
    get_supported_reso,
    npy_unit_to_abbrev,
    periods_per_day,
    periods_per_second,
)
from pandas._libs.tslibs.np_datetime cimport (
    NPY_DATETIMEUNIT,
    NPY_FR_ns,
    get_datetime64_unit,
    get_datetime64_unit_count,
    import_pandas_datetime,
    npy_datetimestruct,
    npy_datetimestruct_to_datetime,
    pandas_datetime_to_datetimestruct,
    pydate_to_dt64,
    string_to_dts,
)

import_pandas_datetime()


from pandas._libs.tslibs.strptime cimport (
    DatetimeParseState,
    parse_today_now,
)
from pandas._libs.util cimport (
    INT64_MAX,
    INT64_MIN,
    is_float_object,
    is_integer_object,
)

from pandas._libs.tslibs.np_datetime import OutOfBoundsDatetime
from pandas._libs.tslibs.tzconversion import tz_localize_to_utc

from pandas._libs.tslibs.conversion cimport (
    _TSObject,
    cast_from_unit,
    convert_datetime_to_tsobject,
    convert_str_to_tsobject,
    convert_to_tsobject,
    get_datetime64_nanos,
    parse_pydatetime,
)
from pandas._libs.tslibs.dtypes cimport (
    get_supported_reso,
    npy_unit_to_abbrev,
)
from pandas._libs.tslibs.nattype cimport (
    NPY_NAT,
    c_nat_strings as nat_strings,
)
from pandas._libs.tslibs.timestamps cimport _Timestamp

from pandas._libs.tslibs import (
    Resolution,
    get_resolution,
)
from pandas._libs.tslibs.timestamps import Timestamp

# Note: this is the only non-tslibs intra-pandas dependency here

from pandas._libs.missing cimport checknull_with_nat_and_na
from pandas._libs.tslibs.tzconversion cimport (
    Localizer,
    tz_localize_to_utc_single,
)


def _test_parse_iso8601(ts: str):
    """
    TESTING ONLY: Parse string into Timestamp using iso8601 parser. Used
    only for testing, actual construction uses `convert_str_to_tsobject`
    """
    cdef:
        _TSObject obj
        int out_local = 0, out_tzoffset = 0
        NPY_DATETIMEUNIT out_bestunit

    obj = _TSObject()

    string_to_dts(ts, &obj.dts, &out_bestunit, &out_local, &out_tzoffset, True)
    try:
        obj.value = npy_datetimestruct_to_datetime(NPY_FR_ns, &obj.dts)
    except OverflowError as err:
        raise OutOfBoundsDatetime(f"Out of bounds nanosecond timestamp: {ts}") from err
    if out_local == 1:
        obj.tzinfo = timezone(timedelta(minutes=out_tzoffset))
        obj.value = tz_localize_to_utc_single(obj.value, obj.tzinfo)
        return Timestamp(obj.value, tz=obj.tzinfo)
    else:
        return Timestamp(obj.value)


_STRFTIME_FIELDS = {
    "%Y": 0,
    "%m": 1,
    "%d": 2,
    "%H": 3,
    "%M": 4,
    "%S": 5,
    "%f": 6,
    "%N": 7,
}


def _convert_strftime_format(str fmt):
    """
    Split a strftime format string into literal text and npy_datetimestruct
    field codes (see _STRFTIME_FIELDS).

    Returns None if the format contains unsupported directives, in which case
    the caller should fall back to the per-element Timestamp.strftime() path.
    Otherwise returns ``(literals, fields)`` with
    ``len(literals) == len(fields) + 1``; literal ``i`` precedes field ``i``.
    """
    literals: list[str] = []
    fields: list[int] = []
    current: list[str] = []
    cdef Py_ssize_t i = 0
    cdef Py_ssize_t n = len(fmt)

    while i < n:
        if fmt[i] == "%" and i + 1 < n:
            directive = fmt[i:i + 2]
            i += 2
            if directive == "%%":
                current.append("%")
                continue
            code = _STRFTIME_FIELDS.get(directive)
            if code is None:
                return None
            literals.append("".join(current))
            current = []
            fields.append(code)
        else:
            current.append(fmt[i])
            i += 1

    literals.append("".join(current))
    return literals, np.array(fields, dtype=np.int32)


cdef str _format_utc_offset(int64_t delta, NPY_DATETIMEUNIT reso):
    # Same spelling as datetime.isoformat; Localizer offsets are whole seconds
    cdef:
        int64_t seconds = abs(delta) // periods_per_second(reso)
        str sign = "-" if delta < 0 else "+"
        str res = f"{sign}{seconds // 3600:02d}:{seconds // 60 % 60:02d}"

    if seconds % 60:
        res += f":{seconds % 60:02d}"
    return res


@cython.wraparound(False)
@cython.boundscheck(False)
def format_array_from_datetime(
    ndarray values,
    tzinfo tz=None,
    str format=None,
    na_rep: str | float = "NaT",
    NPY_DATETIMEUNIT reso=NPY_FR_ns,
) -> np.ndarray:
    """
    return an np object array of the string formatted values

    Parameters
    ----------
    values : ndarray[int64_t], arbitrary ndim
    tz : tzinfo or None, default None
    format : str or None, default None
          a strftime capable string
    na_rep : optional, default is None
          a nat format
    reso : NPY_DATETIMEUNIT, default NPY_FR_ns

    Returns
    -------
    np.ndarray[object]
    """
    cdef:
        int64_t val, local_val, ns, N = values.size
        int64_t last_delta = NPY_NAT
        bint show_ms = False, show_us = False, show_ns = False
        bint basic_format = False, basic_format_day = False
        _Timestamp ts
        object res
        npy_datetimestruct dts
        Py_ssize_t pos, j, nfields = 0
        int code
        str utc_offset = None
        list literals = None, parts
        const int32_t[::1] fields

        # Note that `result` (and thus `result_flat`) is C-order and
        #  `it` iterates C-order as well, so the iteration matches
        #  See discussion at
        #  github.com/pandas-dev/pandas/pull/46886#discussion_r860261305
        ndarray result = cnp.PyArray_EMPTY(values.ndim, values.shape, cnp.NPY_OBJECT, 0)
        object[::1] res_flat = result.ravel()     # should NOT be a copy
        cnp.flatiter it = cnp.PyArray_IterNew(values)

    # Try to split the format string into literals and npy_datetimestruct
    # fields that are formatted directly, avoiding per-element Timestamp
    # creation. For tz-aware data, the UTC value is first converted to
    # local time via a Localizer (this works because _convert_strftime_format
    # returns None for formats containing %z/%Z).
    tokens = None
    localizer = None

    if format is None:
        # if we don't have a format, then choose one based on precision
        # (GH#62111: tz-aware data does the same)
        basic_format = True
        reso_obj = get_resolution(values, tz=tz, reso=reso)
        show_ns = reso_obj == Resolution.RESO_NS
        show_us = reso_obj == Resolution.RESO_US
        show_ms = reso_obj == Resolution.RESO_MS

    elif tz is None:
        if format == "%Y-%m-%d %H:%M:%S":
            # Same format as default, but with hardcoded precision (s)
            basic_format = True
            show_ns = show_us = show_ms = False

        elif format == "%Y-%m-%d %H:%M:%S.%f":
            # Same format as default, but with hardcoded precision (us)
            basic_format = show_us = True
            show_ns = show_ms = False

        elif format == "%Y-%m-%d %H:%M:%S.%N":
            # Same format as default, but with hardcoded precision (ns)
            basic_format = show_ns = True
            show_us = show_ms = False

        elif format == "%Y-%m-%d":
            # Default format for dates
            basic_format_day = True

    if format is not None and not basic_format and not basic_format_day:
        tokens = _convert_strftime_format(format)
        if tokens is not None:
            literals, fields = tokens
            nfields = len(fields)

    if N and tz is not None and (basic_format or tokens is not None):
        localizer = Localizer.__new__(Localizer, tz, reso)

    assert not (basic_format_day and basic_format)

    for i in range(N):
        # Analogous to: utc_val = values[i]
        val = (<int64_t*>cnp.PyArray_ITER_DATA(it))[0]

        if val == NPY_NAT:
            res = na_rep
        elif basic_format_day:

            pandas_datetime_to_datetimestruct(val, reso, &dts)
            res = f"{dts.year:04d}-{dts.month:02d}-{dts.day:02d}"

        elif basic_format:

            if localizer is not None:
                local_val = (<Localizer>localizer).utc_val_to_local_val(val, &pos)
                if local_val - val != last_delta:
                    last_delta = local_val - val
                    utc_offset = _format_utc_offset(last_delta, reso)
                val = local_val
            pandas_datetime_to_datetimestruct(val, reso, &dts)
            res = (f"{dts.year:04d}-{dts.month:02d}-{dts.day:02d} "
                   f"{dts.hour:02d}:{dts.min:02d}:{dts.sec:02d}")

            if show_ns:
                ns = dts.ps // 1000
                res += f".{ns + dts.us * 1000:09d}"
            elif show_us:
                res += f".{dts.us:06d}"
            elif show_ms:
                res += f".{dts.us // 1000:03d}"

            if localizer is not None:
                res += utc_offset

        elif tokens is not None:

            if localizer is not None:
                val = (<Localizer>localizer).utc_val_to_local_val(
                    val, &pos
                )
            pandas_datetime_to_datetimestruct(val, reso, &dts)
            parts = []
            for j in range(nfields):
                parts.append(literals[j])
                code = fields[j]
                if code == 0:
                    # zero-pad like datetime.strftime, see GH#58179
                    parts.append(f"{dts.year:04d}")
                elif code == 1:
                    parts.append(f"{dts.month:02d}")
                elif code == 2:
                    parts.append(f"{dts.day:02d}")
                elif code == 3:
                    parts.append(f"{dts.hour:02d}")
                elif code == 4:
                    parts.append(f"{dts.min:02d}")
                elif code == 5:
                    parts.append(f"{dts.sec:02d}")
                elif code == 6:
                    parts.append(f"{dts.us:06d}")
                else:
                    parts.append(f"{dts.us * 1000 + dts.ps // 1000:09d}")
            parts.append(literals[nfields])
            res = "".join(parts)

        else:

            ts = Timestamp._from_value_and_reso(val, reso=reso, tz=tz)
            # Note: dispatches to pydatetime
            res = ts.strftime(format)

        # Note: we can index result directly instead of using PyArray_MultiIter_DATA
        #  like we do for the other functions because result is known C-contiguous
        #  and is the first argument to PyArray_MultiIterNew2.  The usual pattern
        #  does not seem to work with object dtype.
        #  See discussion at
        #  github.com/pandas-dev/pandas/pull/46886#discussion_r860261305
        res_flat[i] = res

        cnp.PyArray_ITER_NEXT(it)

    return result


@cython.wraparound(False)
@cython.boundscheck(False)
def first_non_null(values: ndarray) -> int:
    """Find position of first non-null value, return -1 if there isn't one."""
    cdef:
        Py_ssize_t n = len(values)
        Py_ssize_t i
    for i in range(n):
        val = values[i]
        if checknull_with_nat_and_na(val):
            continue
        if (
            isinstance(val, str)
            and
            (len(val) == 0 or val in nat_strings or val in ("now", "today"))
        ):
            continue
        return i
    else:
        return -1


@cython.wraparound(False)
@cython.boundscheck(False)
cpdef array_to_datetime(
    ndarray values,  # object dtype, arbitrary ndim
    str errors="raise",
    bint dayfirst=False,
    bint yearfirst=False,
    bint utc=False,
    NPY_DATETIMEUNIT creso=NPY_DATETIMEUNIT.NPY_FR_GENERIC,
    str unit_for_numerics=None,
    # GH#50907 warn once per call, not once per element; carried into the
    #  mixed-resolution re-parse below so it doesn't warn a second time
    bint warned_quarter=False,
):
    """
    Converts a 1D array of date-like values to a numpy array of datetime64 data.

    Also returns a fixed-offset tzinfo object if an array of strings with the same
    timezone offset is passed and utc=True is not passed. Otherwise, None
    is returned

    Handles datetime.date, datetime.datetime, np.datetime64 objects, numeric,
    strings

    Parameters
    ----------
    values : ndarray of object
        date-like objects to convert
    errors : str, default 'raise'
        error behavior when parsing
    dayfirst : bool, default False
        dayfirst parsing behavior when encountering datetime strings
    yearfirst : bool, default False
        yearfirst parsing behavior when encountering datetime strings
    utc : bool, default False
        indicator whether the dates should be UTC
    creso : NPY_DATETIMEUNIT, default NPY_FR_GENERIC
        If NPY_FR_GENERIC, conduct inference.
    unit_for_numerics : str, default "ns"
    warned_quarter : bool, default False
        Whether the quarterly-string deprecation has already been emitted, so
        that it is warned once per call instead of once per element.

    Returns
    -------
    np.ndarray
        datetime64[creso_unit] dtype
    tzinfo or None
    """
    cdef:
        Py_ssize_t i, n = values.size
        object val
        ndarray[int64_t] iresult
        npy_datetimestruct dts
        bint utc_convert = bool(utc)
        bint is_raise = errors == "raise"
        bint is_coerce = errors == "coerce"
        _TSObject tsobj
        tzinfo tz, tz_out = None
        cnp.flatiter it = cnp.PyArray_IterNew(values)
        NPY_DATETIMEUNIT item_reso, int_reso
        bint infer_reso = creso == NPY_DATETIMEUNIT.NPY_FR_GENERIC
        DatetimeParseState state = DatetimeParseState(creso)
        str abbrev

    # specify error conditions
    assert is_raise or is_coerce

    if infer_reso:
        abbrev = "ns"
    else:
        abbrev = npy_unit_to_abbrev(creso)

    if unit_for_numerics is None:
        # if no unit specified specifically for numeric input, then either
        # use the specified output unit or if inferring, default to ns
        unit_for_numerics = abbrev
        if infer_reso:
            int_reso = NPY_FR_ns
        else:
            int_reso = creso
    else:
        int_reso = abbrev_to_npy_unit(get_default_reso(unit_for_numerics))

    result = np.empty((<object>values).shape, dtype=f"M8[{abbrev}]")
    iresult = result.view("i8").ravel()

    for i in range(n):
        # Analogous to `val = values[i]`
        val = cnp.PyArray_GETITEM(values, cnp.PyArray_ITER_DATA(it))
        cnp.PyArray_ITER_NEXT(it)

        try:
            if checknull_with_nat_and_na(val):
                iresult[i] = NPY_NAT

            elif PyDateTime_Check(val):
                if isinstance(val, _Timestamp):
                    item_reso = val._creso
                else:
                    item_reso = NPY_DATETIMEUNIT.NPY_FR_us
                state.update_creso(item_reso)
                if infer_reso:
                    creso = state.creso
                tz_out = state.process_datetime(val, tz_out, utc_convert)
                iresult[i] = parse_pydatetime(val, &dts, creso=creso)

            elif PyDate_Check(val):
                item_reso = NPY_DATETIMEUNIT.NPY_FR_s
                state.update_creso(item_reso)
                if infer_reso:
                    creso = state.creso
                iresult[i] = pydate_to_dt64(val, &dts, reso=creso)
                state.found_other = True

            elif cnp.is_datetime64_object(val):
                if get_datetime64_unit_count(val) != 1:
                    raise ValueError(
                        # GH#25611
                        "np.datetime64 objects with units containing a "
                        "multiplier are not supported"
                    )
                item_reso = get_supported_reso(get_datetime64_unit(val))
                state.update_creso(item_reso)
                if infer_reso:
                    creso = state.creso
                iresult[i] = get_datetime64_nanos(val, creso)
                state.found_other = True

            elif is_integer_object(val):
                if val == NPY_NAT:
                    iresult[i] = NPY_NAT
                else:
                    item_reso = int_reso
                    state.update_creso(item_reso)
                    if infer_reso:
                        creso = state.creso

                    iresult[i] = cast_from_unit(val, unit_for_numerics, out_reso=creso)

                    state.found_other = True

            elif is_float_object(val):
                # these must be ns unit by-definition

                # GH#56996 widen first: comparing e.g. a np.float16 against
                #  NPY_NAT casts the sentinel down to float16 and warns about
                #  the overflow.
                val = float(val)
                if val != val or val == NPY_NAT:
                    iresult[i] = NPY_NAT
                elif val.is_integer():
                    # If we have a round float, treat it like an integer
                    item_reso = int_reso
                    state.update_creso(item_reso)
                    if infer_reso:
                        creso = state.creso

                    # Not <int64_t>: casting here would overflow outside
                    #  cast_from_unit's guard, leaking OverflowError
                    iresult[i] = cast_from_unit(
                        val, unit_for_numerics, out_reso=creso
                    )

                    state.found_other = True
                else:
                    item_reso = NPY_FR_ns
                    state.update_creso(item_reso)
                    if infer_reso:
                        creso = state.creso

                    # we now need to parse this as if unit=abbrev
                    iresult[i] = cast_from_unit(val, unit_for_numerics, out_reso=creso)

                    state.found_other = True

            elif isinstance(val, str):
                # string
                if type(val) is not str:
                    # GH#32264 np.str_ object
                    val = str(val)

                if parse_today_now(val, &iresult[i], utc, creso, infer_reso=infer_reso):
                    # We can't _quite_ dispatch this to convert_str_to_tsobject
                    #  bc there isn't a nice way to pass "utc"
                    item_reso = NPY_DATETIMEUNIT.NPY_FR_us
                    state.update_creso(item_reso)
                    if infer_reso:
                        creso = state.creso
                    continue

                tsobj = convert_str_to_tsobject(
                    val, None, dayfirst=dayfirst, yearfirst=yearfirst,
                    warned_quarter=&warned_quarter,
                )

                if tsobj.value == NPY_NAT:
                    # e.g. "NaT" string or empty string, we do not consider
                    #  this as either tzaware or tznaive. See
                    #  test_to_datetime_with_empty_str_utc_false_format_mixed
                    # We also do not update resolution inference based on this,
                    #  see test_infer_with_nat_int_float_str
                    iresult[i] = tsobj.value
                    continue

                item_reso = tsobj.creso
                state.update_creso(item_reso)
                if infer_reso:
                    creso = state.creso

                tsobj.ensure_reso(creso, val)
                iresult[i] = tsobj.value

                tz = tsobj.tzinfo
                if tz is not None:
                    # dateutil timezone objects cannot be hashed, so
                    # store the UTC offsets in seconds instead
                    nsecs = tz.utcoffset(None).total_seconds()
                    state.out_tzoffset_vals.add(nsecs)
                    state.found_aware_str = True
                else:
                    # Add a marker for naive string, to track if we are
                    # parsing mixed naive and aware strings
                    state.out_tzoffset_vals.add("naive")
                    state.found_naive_str = True

            else:
                raise TypeError(f"{type(val)} is not convertible to datetime")

        except (TypeError, OverflowError, ValueError) as ex:
            ex.args = (f"{ex}",)
            if is_coerce:
                iresult[i] = NPY_NAT
                continue
            else:
                # is_raise
                raise

    tz_out = state.check_for_mixed_inputs(tz_out, utc)

    if infer_reso:
        if state.creso_ever_changed:
            # We encountered mismatched resolutions, need to re-parse with
            #  the correct one.
            return array_to_datetime(
                values,
                errors=errors,
                yearfirst=yearfirst,
                dayfirst=dayfirst,
                utc=utc,
                creso=state.creso,
                unit_for_numerics=unit_for_numerics,
                warned_quarter=warned_quarter,
            )
        elif state.creso == NPY_DATETIMEUNIT.NPY_FR_GENERIC:
            # i.e. we never encountered anything non-NaT, default to "s". This
            # ensures that insert and concat-like operations with NaT
            # do not upcast units
            result = iresult.view("M8[s]").reshape(result.shape)
        else:
            # Otherwise we can use the single reso that we encountered and avoid
            #  a second pass.
            abbrev = npy_unit_to_abbrev(state.creso)
            result = iresult.view(f"M8[{abbrev}]").reshape(result.shape)
    return result, tz_out


@cython.wraparound(False)
@cython.boundscheck(False)
def array_to_datetime_with_tz(
    ndarray values, tzinfo tz, bint dayfirst, bint yearfirst, NPY_DATETIMEUNIT creso,
    # GH#50907 see the matching parameter on array_to_datetime
    bint warned_quarter=False,
):
    """
    Vectorized analogue to pd.Timestamp(value, tz=tz)

    values has object-dtype, unrestricted ndim.

    Major differences between this and array_to_datetime with utc=True
        - np.datetime64 objects are treated as _wall_ times.
        - tznaive datetimes are treated as _wall_ times.
    """
    cdef:
        ndarray result = cnp.PyArray_EMPTY(values.ndim, values.shape, cnp.NPY_INT64, 0)
        cnp.broadcast mi = cnp.PyArray_MultiIterNew2(result, values)
        Py_ssize_t i, n = values.size
        object item
        int64_t ival, margin
        _TSObject tsobj
        bint infer_reso = creso == NPY_DATETIMEUNIT.NPY_FR_GENERIC
        DatetimeParseState state = DatetimeParseState(creso)
        str abbrev
        datetime dt
        bint is_wall
        Py_ssize_t wall_count = 0
        ndarray wall_mask = np.zeros(n, dtype=np.uint8)
        uint8_t[::1] wall_mask_view = wall_mask

    if infer_reso:
        # We treat ints/floats as nanoseconds
        abbrev = "ns"
    else:
        abbrev = npy_unit_to_abbrev(creso)

    for i in range(n):
        # Analogous to `item = values[i]`
        item = <object>(<PyObject**>cnp.PyArray_MultiIter_DATA(mi, 1))[0]

        is_wall = False
        if checknull_with_nat_and_na(item):
            # this catches pd.NA which would raise in the Timestamp constructor
            ival = NPY_NAT

        else:
            if (
                cnp.is_datetime64_object(item)
                or (isinstance(item, str) and item != "now" and item != "today")
            ):
                # Parse without tz; wall values get localized in one
                #  vectorized call below. Other cases go per-element:
                #  - "now"/"today" need tz at parse time
                #  - ints/floats are UTC epochs, never localized
                #  - datetime/date resolve ambiguous/nonexistent wall
                #    times via `fold` instead of raising
                tsobj = convert_to_tsobject(
                    item,
                    tz=None,
                    unit=abbrev,
                    dayfirst=dayfirst,
                    yearfirst=yearfirst,
                    nanos=0,
                    warned_quarter=&warned_quarter,
                )
                # aware strings come back with tzinfo set and value in UTC
                is_wall = tsobj.tzinfo is None
                if is_wall and tsobj.parsed_by_dateutil:
                    # dateutil-parsed strings resolve ambiguous/nonexistent
                    #  wall times via `fold` like datetime objects, so
                    #  rebuild the datetime and localize it per-element
                    dt = datetime(
                        tsobj.dts.year, tsobj.dts.month, tsobj.dts.day,
                        tsobj.dts.hour, tsobj.dts.min, tsobj.dts.sec,
                        tsobj.dts.us, None, fold=tsobj.fold,
                    )
                    tsobj = convert_datetime_to_tsobject(
                        dt, tz, nanos=tsobj.dts.ps // 1000, reso=tsobj.creso
                    )
                    is_wall = False
            elif (
                isinstance(item, _Timestamp)
                and item.tzinfo is not None
                and not (1 < (<_Timestamp>item)._year < 9999)
            ):
                # GH#71371: the result timezone changes only the display of
                # an already-aware Timestamp, not its stored UTC instant.
                # Include boundary years: changing the timezone can move
                # a timestamp in year 1 or 9999 outside datetime's range.
                if tz is not None:
                    # Keep the target wall time overflow check without
                    # reading the converted Timestamp's datetime fields.
                    item.astimezone(tz)
                tsobj = _TSObject()
                tsobj.value = (<_Timestamp>item)._value
                tsobj.creso = (<_Timestamp>item)._creso
            else:
                tsobj = convert_to_tsobject(
                    item,
                    tz=tz,
                    unit=abbrev,
                    dayfirst=dayfirst,
                    yearfirst=yearfirst,
                    nanos=0,
                    warned_quarter=&warned_quarter,
                    out_unit=abbrev,
                )
            if tsobj.value != NPY_NAT:
                state.update_creso(tsobj.creso)
                if infer_reso:
                    creso = state.creso
                tsobj.ensure_reso(creso, item, round_ok=True)
            ival = tsobj.value

            if is_wall and ival != NPY_NAT:
                margin = 2 * periods_per_day(creso)
                if ival > INT64_MAX - margin or ival < INT64_MIN + margin:
                    # localizing could overflow int64; take the per-element
                    #  path, which checks for overflows
                    tsobj = convert_to_tsobject(
                        item,
                        tz=tz,
                        unit=abbrev,
                        dayfirst=dayfirst,
                        yearfirst=yearfirst,
                        nanos=0,
                        warned_quarter=&warned_quarter,
                    )
                    tsobj.ensure_reso(creso, item, round_ok=True)
                    ival = tsobj.value
                else:
                    wall_mask_view[i] = 1
                    wall_count += 1

        # Analogous to: result[i] = ival
        (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 0))[0] = ival

        cnp.PyArray_MultiIter_NEXT(mi)

    if infer_reso and state.creso_ever_changed:
        # We encountered mismatched resolutions, need to re-parse with
        #  the correct one.
        return array_to_datetime_with_tz(
            values, tz=tz, dayfirst=dayfirst, yearfirst=yearfirst, creso=creso,
            warned_quarter=warned_quarter,
        )

    if wall_count > 0:
        # Localize all wall values in one vectorized call
        result_flat = result.ravel()
        mask = wall_mask.view(np.bool_)
        utc_vals = tz_localize_to_utc(
            result_flat[mask], tz, ambiguous="raise", nonexistent=None, creso=creso
        )
        result_flat[mask] = utc_vals

    if infer_reso:
        if creso == NPY_DATETIMEUNIT.NPY_FR_GENERIC:
            # i.e. we never encountered anything non-NaT, default to "s". This
            # ensures that insert and concat-like operations with NaT
            # do not upcast units
            result = result.view("M8[s]")
        else:
            # Otherwise we can use the single reso that we encountered and avoid
            #  a second pass.
            abbrev = npy_unit_to_abbrev(creso)
            result = result.view(f"M8[{abbrev}]")
    else:
        abbrev = npy_unit_to_abbrev(creso)
        result = result.view(f"M8[{abbrev}]")
    return result
