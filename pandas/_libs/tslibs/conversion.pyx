cimport cython

import numpy as np

cimport numpy as cnp
from libc.math cimport (
    isinf,
    log10,
)
from libc.stdint cimport (
    INT32_MAX,
    INT32_MIN,
)
from libc.string cimport memset
from numpy cimport (
    int32_t,
    int64_t,
)

cnp.import_array()

# stdlib datetime imports

from datetime import timezone

from cpython.datetime cimport (
    PyDate_Check,
    PyDateTime_Check,
    datetime,
    import_datetime,
    time,
    timedelta,
    tzinfo,
)

import_datetime()

from pandas._libs.missing cimport checknull_with_nat_and_na
from pandas._libs.portable cimport checked_sub
from pandas._libs.tslibs.ccalendar cimport get_days_in_month
from pandas._libs.tslibs.dtypes cimport (
    abbrev_to_npy_unit,
    get_default_reso,
    get_supported_reso,
    npy_unit_to_attrname,
    periods_per_second,
)
from pandas._libs.tslibs.np_datetime cimport (
    NPY_DATETIMEUNIT,
    NPY_FR_ns,
    NPY_FR_us,
    astype_overflowsafe,
    check_dts_bounds,
    check_nat_sentinel,
    convert_reso,
    dts_to_iso_string,
    dts_to_iso_string_ns,
    get_conversion_factor,
    get_datetime64_unit,
    get_datetime64_unit_count,
    get_implementation_bounds,
    import_pandas_datetime,
    npy_datetime,
    npy_datetimestruct,
    npy_datetimestruct_to_datetime,
    pandas_datetime_to_datetimestruct,
    pydatetime_to_dt64,
    pydatetime_to_dtstruct,
    string_to_dts,
)

import_pandas_datetime()


from pandas._libs.tslibs.np_datetime import OutOfBoundsDatetime

from pandas._libs.tslibs.nattype cimport (
    NPY_NAT,
    c_nat_strings as nat_strings,
)
from pandas._libs.tslibs.parsing cimport (
    parse_datetime_string,
    warn_quarter_deprecated,
)
from pandas._libs.tslibs.timestamps cimport _Timestamp
from pandas._libs.tslibs.timezones cimport (
    get_utcoffset,
    is_fixed_offset,
    is_utc,
    treat_tz_as_dateutil,
    treat_tz_as_pytz,
    treat_tz_as_zoneinfo,
    utc_stdlib,
)
from pandas._libs.tslibs.tzconversion cimport (
    Localizer,
    tz_localize_to_utc_single,
)
from pandas._libs.tslibs.util cimport (
    is_float_object,
    is_integer_object,
)

# ----------------------------------------------------------------------
# Constants

DT64NS_DTYPE = np.dtype("M8[ns]")
TD64NS_DTYPE = np.dtype("m8[ns]")


# ----------------------------------------------------------------------
# Unit Conversion Helpers

cdef _raise_if_outside_int64(ndarray values, ndarray nan_mask, str unit):
    """
    Reject values already outside the int64 domain, before an integer cast can
    alias them to NPY_NAT. float(iNaT) is preserved as NaT.
    """
    nat_as_float = np.float64(NPY_NAT)
    oob = (~nan_mask) & (values != nat_as_float) & (
        (values >= np.float64(2**63)) | (values < nat_as_float)
    )
    if oob.any():
        bad_idx = int(np.where(oob)[0][0])
        raise OutOfBoundsDatetime(
            f"cannot convert input {values[bad_idx]} with the unit '{unit}'"
        )


def cast_from_unit_vectorized(
    ndarray values,
    str unit,
    str out_unit="ns",
):
    """
    Vectorized analogue to cast_from_unit.
    """
    cdef:
        int64_t m
        int p
        NPY_DATETIMEUNIT in_reso, out_reso

    assert values.dtype.kind == "f"

    nan_mask = np.isnan(values)

    # Tuple, not "YM": substring containment also matches "" and "YM" (GH#68640)
    if unit in ("Y", "M"):
        # Neither inf nor NaN is "ambiguous": inf is rejected by the bounds
        #  check below, NaN becomes NaT. inf % 1 warns but is masked by
        #  ~isfinite, so silence it (GH#68640).
        with np.errstate(invalid="ignore"):
            round_or_nonfinite = ((values % 1) == 0) | ~np.isfinite(values)
        if not round_or_nonfinite.all():
            # GH#47267 it is clear that 2 "M" corresponds to 1970-02-01,
            #  but not clear what 2.5 "M" corresponds to, so we will
            #  disallow that case.
            raise ValueError(
                f"Conversion of non-round float with unit={unit} "
                "is ambiguous"
            )
        _raise_if_outside_int64(values, nan_mask, unit)

        # GH#47266 go through np.datetime64 to avoid weird results e.g. with "Y"
        #  and 150 we'd get 2120-01-01 09:00:00
        values = values.astype(f"M8[{unit}]")
        dtype = np.dtype(f"M8[{out_unit}]")
        return astype_overflowsafe(values, dtype=dtype, copy=False).view("i8")

    in_reso = abbrev_to_npy_unit(unit)
    out_reso = abbrev_to_npy_unit(out_unit)
    m, p = precision_from_unit(in_reso, out_reso)

    _raise_if_outside_int64(values, nan_mask, unit)

    nat_as_float = np.float64(NPY_NAT)

    # Replace NaN with 0.0 for safe int casting; NaN positions set to NPY_NAT below
    safe = np.where(nan_mask, 0.0, values)

    # Split into integer and fractional parts separately to avoid precision loss
    # from a direct float * m multiplication (GH#56037)
    base = safe.astype("i8")
    frac = safe - base.astype("f8")

    # float(iNaT) == float(INT64_MIN) == -2**63, which should round-trip to NaT.
    nat_mask = nan_mask | (safe == nat_as_float)
    base[nat_mask] = 0

    if p:
        frac = np.round(frac, p)

    out = base * np.int64(m) + (frac * m).astype("i8")

    # Overflow check. On overflow base * m + int64(frac * m) wraps modulo 2**64.
    # A float bound check on the analytic result (result_f >= 2**63) is unreliable
    # near the boundary because result_f is itself rounded, landing on the wrong
    # side within half an ULP. Detect the wrap directly instead: the exact integer
    # result tracks its float64 estimate to within a few ULP when it fits, but a
    # wrap shifts it by ~2**64. (GH#57366)
    if m != 1:
        result_f = base.astype("f8") * m + frac * m
        # Detecting the wrap costs an extra pass over the data, so gate it behind
        # a cheap bound. result_f tracks the true result to ~2**-50 relative, well
        # inside this margin, so a wrap can never land outside it.
        near_bound = np.float64(2**63) * (1 - 2**-30)
        if ((result_f >= near_bound) | (result_f <= -near_bound)).any():
            oob = np.abs(result_f - out.astype("f8")) >= np.float64(2**63)
            non_nat = ~nat_mask
            if (oob & non_nat).any():
                bad_idx = int(np.where(oob & non_nat)[0][0])
                raise OutOfBoundsDatetime(
                    f"cannot convert input {values[bad_idx]} with the unit '{unit}'"
                )

    out[nat_mask] = NPY_NAT
    return out


@cython.overflowcheck(True)
cdef int64_t cast_from_unit(
    object ts,
    str unit,
    NPY_DATETIMEUNIT out_reso=NPY_FR_ns
) except? -1:
    """
    Return a casting of the unit represented to nanoseconds
    round the fractional part of a float to our precision, p.

    Parameters
    ----------
    ts : int, float, or None
    unit : str

    Returns
    -------
    int64_t
    """
    cdef:
        int64_t m
        int p
        NPY_DATETIMEUNIT in_reso

    # GH#56996 the base/frac arithmetic below stays in `ts`'s own dtype, so a
    #  numpy scalar narrower than int64/float64 does it at that width: under
    #  NEP 50 `frac * m` then overflows (int8) or rounds (float32/float16).
    #  Widen to Python int/float up front so the math matches the builtin case.
    if is_float_object(ts):
        ts = float(ts)
    elif is_integer_object(ts):
        ts = int(ts)

    if unit in ["Y", "M"]:
        if is_float_object(ts) and isinf(ts):
            # Not ambiguous, just unrepresentable; every other unit already
            #  reports it this way.
            raise OutOfBoundsDatetime(
                f"cannot convert input {ts} with the unit '{unit}'"
            )
        if is_float_object(ts) and not ts.is_integer():
            # GH#47267 it is clear that 2 "M" corresponds to 1970-02-01,
            #  but not clear what 2.5 "M" corresponds to, so we will
            #  disallow that case.
            raise ValueError(
                f"Conversion of non-round float with unit={unit} "
                "is ambiguous"
            )
        # GH#47266 go through np.datetime64 to avoid weird results e.g. with "Y"
        #  and 150 we'd get 2120-01-01 09:00:00
        orig = ts
        if is_float_object(ts):
            ts = int(ts)
        try:
            dt64obj = np.datetime64(ts, unit)
        except OverflowError as err:
            raise OutOfBoundsDatetime(
                f"cannot convert input {orig} with the unit '{unit}'"
            ) from err
        return get_datetime64_nanos(dt64obj, out_reso)

    in_reso = abbrev_to_npy_unit(unit)

    try:
        base = <int64_t>ts
    except OverflowError as err:
        raise OutOfBoundsDatetime(
            f"cannot convert input {ts} with the unit '{unit}'"
        ) from err

    if out_reso < in_reso and in_reso != NPY_DATETIMEUNIT.NPY_FR_GENERIC:
        # We will end up rounding (always *down*), so don't need the fractional
        #  part of `ts`.
        m, _ = precision_from_unit(out_reso, in_reso)
        return base // m

    m, p = precision_from_unit(in_reso, out_reso)

    # cast the unit, multiply base/frac separately
    # to avoid precision issues from float -> int
    frac = ts - base
    if p:
        frac = round(frac, p)

    try:
        return base * m + <int64_t>(frac * m)
    except OverflowError as err:
        raise OutOfBoundsDatetime(
            f"cannot convert input {ts} with the unit '{unit}'"
        ) from err


cdef (int64_t, int) precision_from_unit(
    NPY_DATETIMEUNIT in_reso,
    NPY_DATETIMEUNIT out_reso=NPY_DATETIMEUNIT.NPY_FR_ns,
):
    """
    Return a casting of the unit represented to nanoseconds + the precision
    to round the fractional part.

    Notes
    -----
    The caller is responsible for ensuring that the default value of "ns"
    takes the place of None.
    """
    cdef:
        int64_t m
        int64_t multiplier
        int p

    if in_reso == NPY_DATETIMEUNIT.NPY_FR_GENERIC:
        in_reso = NPY_DATETIMEUNIT.NPY_FR_ns
    if in_reso == NPY_DATETIMEUNIT.NPY_FR_Y:
        # each 400 years we have 97 leap years, for an average of 97/400=.2425
        #  extra days each year. We get 31556952 by writing
        #  3600*24*365.2425=31556952
        multiplier = periods_per_second(out_reso)
        m = multiplier * 31556952
    elif in_reso == NPY_DATETIMEUNIT.NPY_FR_M:
        # 2629746 comes from dividing the "Y" case by 12.
        multiplier = periods_per_second(out_reso)
        m = multiplier * 2629746
    else:
        # Careful: if get_conversion_factor raises, the exception does
        #  not propagate, instead we get a warning about an ignored exception.
        #  https://github.com/pandas-dev/pandas/pull/51483#discussion_r1115198951
        m = get_conversion_factor(in_reso, out_reso)

    p = <int>log10(m)  # number of digits in 'm' minus 1
    return m, p


cdef int64_t get_datetime64_nanos(object val, NPY_DATETIMEUNIT reso) except? -1:
    """
    Extract the value and unit from an np.datetime64 object, then convert the
    value to nanoseconds if necessary.
    """
    cdef:
        npy_datetimestruct dts
        NPY_DATETIMEUNIT unit
        npy_datetime ival

    ival = cnp.get_datetime64_value(val)
    if ival == NPY_NAT:
        return NPY_NAT

    unit = get_datetime64_unit(val)

    if unit != reso:
        pandas_datetime_to_datetimestruct(ival, unit, &dts)
        try:
            ival = npy_datetimestruct_to_datetime(reso, &dts)
        except OverflowError as err:
            attrname = npy_unit_to_attrname[reso]
            raise OutOfBoundsDatetime(
                f"Out of bounds {attrname} timestamp: {val}"
            ) from err

    return ival


@cython.wraparound(False)
@cython.boundscheck(False)
def datetime_from_fields(
    const int64_t[:] years,
    const int64_t[:] months,
    const int64_t[:] days,
    const int64_t[:] hours,
    const int64_t[:] minutes,
    const int64_t[:] seconds,
):
    """
    Construct datetime64[us] values from arrays of date/time fields.

    Entries with an invalid month/day, an hour/minute/second outside int32
    range, or an out-of-bounds datetime get NPY_NAT.

    Parameters
    ----------
    years, months, days, hours, minutes, seconds : int64 arrays

    Returns
    -------
    (ndarray[int64], int)
        The datetime64[us] values (as int64), and the index of the first
        invalid entry (-1 if all entries are valid).
    """
    cdef:
        Py_ssize_t i, n = len(years)
        int64_t[::1] result = np.empty(n, dtype="i8")
        npy_datetimestruct dts
        int64_t month, day, hour, minute, second
        Py_ssize_t first_invalid = -1

    memset(&dts, 0, sizeof(npy_datetimestruct))

    for i in range(n):
        month = months[i]
        day = days[i]
        hour = hours[i]
        minute = minutes[i]
        second = seconds[i]
        # The cast to C int can wrap for |year| > 2**31, but any such year
        #  raises OverflowError below regardless of the leap-year check.
        # hour/min/sec land in int32 npy_datetimestruct fields, so values
        #  outside int32 range would silently wrap; treat them as invalid.
        if (
            month < 1
            or month > 12
            or day < 1
            or day > get_days_in_month(<int>years[i], month)
            or not (INT32_MIN <= hour <= INT32_MAX)
            or not (INT32_MIN <= minute <= INT32_MAX)
            or not (INT32_MIN <= second <= INT32_MAX)
        ):
            result[i] = NPY_NAT
            if first_invalid == -1:
                first_invalid = i
            continue

        dts.year = years[i]
        dts.month = month
        dts.day = day
        dts.hour = hour
        dts.min = minute
        dts.sec = second
        try:
            result[i] = npy_datetimestruct_to_datetime(NPY_FR_us, &dts)
        except OverflowError:
            result[i] = NPY_NAT
            if first_invalid == -1:
                first_invalid = i

    return result.base, first_invalid


# ----------------------------------------------------------------------
# _TSObject Conversion

# lightweight C object to hold datetime & int64 pair
cdef class _TSObject:
    # cdef:
    #    npy_datetimestruct dts      # npy_datetimestruct
    #    int64_t value               # numpy dt64
    #    tzinfo tzinfo
    #    bint fold
    #    NPY_DATETIMEUNIT creso

    def __cinit__(self):
        # GH 25057. As per PEP 495, set fold to 0 by default
        self.fold = 0
        self.creso = NPY_FR_ns  # default value

    cdef int64_t ensure_reso(
        self, NPY_DATETIMEUNIT creso, val=None, bint round_ok=False
    ) except? -1:
        if self.creso != creso:
            try:
                self.value = convert_reso(
                    self.value, self.creso, creso, round_ok=round_ok
                )
            except OverflowError as err:
                if val is not None:
                    attrname = npy_unit_to_attrname[creso]
                    raise OutOfBoundsDatetime(
                        f"Out of bounds {attrname} timestamp: {val}"
                    ) from err
                raise OutOfBoundsDatetime from err

            self.creso = creso
        return self.value


cdef _TSObject convert_to_tsobject(object ts, tzinfo tz, str unit,
                                   bint dayfirst, bint yearfirst, int32_t nanos=0,
                                   bint* warned_quarter=NULL, str out_unit=None):
    """
    Extract datetime and int64 from any of:
        - np.int64 (with unit providing a possible modifier)
        - np.datetime64
        - a float (with unit providing a possible modifier)
        - python int or long object (with unit providing a possible modifier)
        - iso8601 string object
        - python datetime object
        - another timestamp object

    Raises
    ------
    OutOfBoundsDatetime : ts cannot be converted within implementation bounds
    """
    cdef:
        _TSObject obj
        NPY_DATETIMEUNIT reso
        int64_t num

    obj = _TSObject()

    if isinstance(ts, str):
        if type(ts) is not str:
            # GH#48974 np.str_ object
            ts = str(ts)
        return convert_str_to_tsobject(
            ts, tz, dayfirst, yearfirst, warned_quarter=warned_quarter
        )

    if checknull_with_nat_and_na(ts):
        obj.value = NPY_NAT
    elif cnp.is_datetime64_object(ts):
        num = get_datetime64_unit_count(ts)
        if num != 1:
            raise ValueError(
                # GH#25611
                "np.datetime64 objects with units containing a multiplier are "
                "not supported"
            )
        reso = get_supported_reso(get_datetime64_unit(ts))
        obj.creso = reso
        obj.value = get_datetime64_nanos(ts, reso)
        if obj.value != NPY_NAT:
            pandas_datetime_to_datetimestruct(obj.value, reso, &obj.dts)
            if tz is not None:
                # GH#24559, GH#42288 We treat np.datetime64 objects as *wall* times
                obj.value = tz_localize_to_utc_single(
                    obj.value, tz, ambiguous="raise", nonexistent=None, creso=reso
                )
                # GH#66510 the shift to UTC must not land on the NaT sentinel
                check_nat_sentinel(obj.value, &obj.dts, reso)
    elif is_integer_object(ts) or (is_float_object(ts) and ts.is_integer()):
        try:
            ts = <int64_t>ts
        except OverflowError:
            # GH#26651 re-raise as OutOfBoundsDatetime
            raise OutOfBoundsDatetime(f"Out of bounds timestamp {ts}")
        if ts == NPY_NAT:
            obj.value = NPY_NAT
        else:
            if unit is None:
                unit = "ns"
            if out_unit is None:
                out_unit = get_default_reso(unit)
            reso = abbrev_to_npy_unit(out_unit)
            ts = cast_from_unit(ts, unit, reso)
            obj.value = ts
            obj.creso = reso
            pandas_datetime_to_datetimestruct(ts, reso, &obj.dts)
    elif is_float_object(ts):
        # GH#56996 widen first: comparing e.g. a np.float16 against NPY_NAT
        #  casts the sentinel down to float16 and warns about the overflow.
        ts = float(ts)
        if ts != ts or ts == NPY_NAT:
            obj.value = NPY_NAT
        else:
            ts = cast_from_unit(ts, unit)
            obj.value = ts
            pandas_datetime_to_datetimestruct(ts, NPY_FR_ns, &obj.dts)
    elif PyDateTime_Check(ts):
        if nanos == 0:
            if isinstance(ts, _Timestamp):
                reso = (<_Timestamp>ts)._creso
            else:
                # TODO: what if user explicitly passes nanos=0?
                reso = NPY_FR_us
        else:
            reso = NPY_FR_ns
        return convert_datetime_to_tsobject(ts, tz, nanos, reso=reso)
    elif PyDate_Check(ts):
        # Keep the converter same as PyDateTime's
        # For date object we give the lowest supported resolution, i.e. "s"
        ts = datetime.combine(ts, time())
        return convert_datetime_to_tsobject(
            ts, tz, nanos=0, reso=NPY_DATETIMEUNIT.NPY_FR_s
        )
    else:
        from .period import Period
        if isinstance(ts, Period):
            raise ValueError("Cannot convert Period to Timestamp "
                             "unambiguously. Use to_timestamp")
        raise TypeError(f"Cannot convert input [{ts}] of type {type(ts)} to "
                        f"Timestamp")

    maybe_localize_tso(obj, tz, obj.creso)
    return obj


cdef maybe_localize_tso(_TSObject obj, tzinfo tz, NPY_DATETIMEUNIT reso):
    if tz is not None:
        _localize_tso(obj, tz, reso)

    if obj.value != NPY_NAT:
        # check_overflows needs to run after _localize_tso
        check_dts_bounds(&obj.dts, reso)
        check_overflows(obj, reso)


cdef _TSObject convert_datetime_to_tsobject(
    datetime ts,
    tzinfo tz,
    int32_t nanos=0,
    NPY_DATETIMEUNIT reso=NPY_FR_ns,
):
    """
    Convert a datetime (or Timestamp) input `ts`, along with optional timezone
    object `tz` to a _TSObject.

    The optional argument `nanos` allows for cases where datetime input
    needs to be supplemented with higher-precision information.

    Parameters
    ----------
    ts : datetime or Timestamp
        Value to be converted to _TSObject
    tz : tzinfo or None
        timezone for the timezone-aware output
    nanos : int32_t, default is 0
        nanoseconds supplement the precision of the datetime input ts
    reso : NPY_DATETIMEUNIT, default NPY_FR_ns

    Returns
    -------
    obj : _TSObject
    """
    cdef:
        _TSObject obj = _TSObject()
        int64_t pps, offset_val

    obj.creso = reso
    obj.fold = ts.fold
    if tz is not None:

        if ts.tzinfo is not None:
            # Convert the current timezone to the passed timezone
            ts = ts.astimezone(tz)
            pydatetime_to_dtstruct(ts, &obj.dts)
            obj.tzinfo = ts.tzinfo
        elif not is_utc(tz):
            ts = _localize_pydatetime(ts, tz, nanos)
            pydatetime_to_dtstruct(ts, &obj.dts)
            obj.tzinfo = ts.tzinfo
        else:
            # UTC
            pydatetime_to_dtstruct(ts, &obj.dts)
            obj.tzinfo = tz
    else:
        pydatetime_to_dtstruct(ts, &obj.dts)
        obj.tzinfo = ts.tzinfo

    if isinstance(ts, _Timestamp):
        obj.dts.ps = ts.nanosecond * 1000

    if nanos:
        obj.dts.ps = nanos * 1000

    try:
        obj.value = npy_datetimestruct_to_datetime(reso, &obj.dts)
    except OverflowError as err:
        attrname = npy_unit_to_attrname[reso]
        raise OutOfBoundsDatetime(f"Out of bounds {attrname} timestamp") from err

    if obj.tzinfo is not None and not is_utc(obj.tzinfo):
        offset = get_utcoffset(obj.tzinfo, ts)
        pps = periods_per_second(reso)
        # utcoffset is bounded by +/-24h, so this cannot itself overflow
        offset_val = int(offset.total_seconds() * pps)
        # GH#66510 the shift to UTC must not wrap int64 silently
        if checked_sub(obj.value, offset_val, &obj.value):
            attrname = npy_unit_to_attrname[reso]
            raise OutOfBoundsDatetime(
                f"Out of bounds {attrname} timestamp: {dts_to_iso_string_ns(&obj.dts)}"
            )

    # GH#66510. NB: after the shift rather than before, since a wall time that
    #  renders onto the sentinel can still shift to a representable UTC value.
    check_nat_sentinel(obj.value, &obj.dts, reso)
    check_overflows(obj, reso)
    return obj


cdef _adjust_tsobject_tz_using_offset(_TSObject obj, tzinfo tz):
    """
    Convert a datetimestruct `obj.dts`, with an attached tzinfo to a new
    user-provided tz.

    Parameters
    ----------
    obj : _TSObject
    tz : tzinfo
        timezone for the timezone-aware output.
    """
    cdef:
        datetime dt
        Py_ssize_t pos
        int64_t ps = obj.dts.ps
        Localizer info = Localizer(tz, obj.creso)

    # Infer fold from offset-adjusted obj.value
    # see PEP 495 https://www.python.org/dev/peps/pep-0495/#the-fold-attribute
    if info.use_utc:
        pass
    elif info.use_tzinfo_api:
        info.utc_val_to_local_val(obj.value, &pos, &obj.fold)
    elif info.use_dst and not info.use_pytz:
        # i.e. zoneinfo, dateutil
        info.utc_val_to_local_val(obj.value, &pos, &obj.fold)

    # Keep the converter same as PyDateTime's
    dt = datetime(obj.dts.year, obj.dts.month, obj.dts.day,
                  obj.dts.hour, obj.dts.min, obj.dts.sec,
                  obj.dts.us, obj.tzinfo, fold=obj.fold)

    # The rest here is similar to the 2-tz path in convert_datetime_to_tsobject
    #  but avoids re-calculating obj.value
    dt = dt.astimezone(tz)
    pydatetime_to_dtstruct(dt, &obj.dts)
    obj.tzinfo = dt.tzinfo
    obj.dts.ps = ps
    check_dts_bounds(&obj.dts, obj.creso)
    check_overflows(obj, obj.creso)


cdef _TSObject convert_str_to_tsobject(str ts, tzinfo tz,
                                       bint dayfirst=False,
                                       bint yearfirst=False,
                                       bint* warned_quarter=NULL):
    """
    Convert a string input `ts`, along with optional timezone object`tz`
    to a _TSObject.

    The optional arguments `dayfirst` and `yearfirst` are passed to the
    dateutil parser.

    Parameters
    ----------
    ts : str
        Value to be converted to _TSObject
    tz : tzinfo or None
        timezone for the timezone-aware output
    dayfirst : bool, default False
        When parsing an ambiguous date string, interpret e.g. "3/4/1975" as
        April 3, as opposed to the standard US interpretation March 4.
    yearfirst : bool, default False
        When parsing an ambiguous date string, interpret e.g. "01/05/09"
        as "May 9, 2001", as opposed to the default "Jan 5, 2009"
    warned_quarter : bint*, default NULL
        Tracks whether the quarterly-string deprecation has already been
        emitted, so that array callers warn once per call instead of once
        per element. NULL means "warn unconditionally".

    Returns
    -------
    obj : _TSObject
    """
    cdef:
        npy_datetimestruct dts
        int out_local = 0, out_tzoffset = 0, string_to_dts_failed
        datetime dt
        int64_t ival, nanos = 0
        NPY_DATETIMEUNIT out_bestunit, reso
        _TSObject obj
        bint is_quarter = 0

    if len(ts) == 0 or ts in nat_strings:
        obj = _TSObject()
        obj.value = NPY_NAT
        obj.tzinfo = tz
        return obj
    elif ts == "now":
        # Issue 9000, we short-circuit rather than going
        # into np_datetime_strings which returns utc
        dt = datetime.now(tz)
        return convert_datetime_to_tsobject(dt, tz, nanos=0, reso=NPY_FR_us)
    elif ts == "today":
        # Issue 9000, we short-circuit rather than going
        # into np_datetime_strings which returns a normalized datetime
        dt = datetime.now(tz)
        # equiv: datetime.today().replace(tzinfo=tz)
        return convert_datetime_to_tsobject(dt, tz, nanos=0, reso=NPY_FR_us)
    else:
        if not dayfirst:  # GH 58859
            string_to_dts_failed = string_to_dts(
                ts, &dts, &out_bestunit, &out_local,
                &out_tzoffset, False
            )
            if not string_to_dts_failed:
                reso = get_supported_reso(out_bestunit)
                if reso < NPY_FR_us:
                    reso = NPY_FR_us
                check_dts_bounds(&dts, reso)
                obj = _TSObject()
                obj.dts = dts
                obj.creso = reso
                ival = npy_datetimestruct_to_datetime(reso, &dts)

                if out_local == 1:
                    obj.tzinfo = timezone(timedelta(minutes=out_tzoffset))
                    # equiv: tz_localize_to_utc_single(
                    #  ival, obj.tzinfo, creso=reso)
                    # GH#65353 the shift to UTC must not wrap int64 silently
                    if checked_sub(
                        ival, out_tzoffset * 60 * periods_per_second(reso), &obj.value
                    ):
                        attrname = npy_unit_to_attrname[reso]
                        raise OutOfBoundsDatetime(
                            f"Out of bounds {attrname} timestamp: {ts}"
                        )
                    # GH#66510 nor may it land on the NaT sentinel
                    check_nat_sentinel(obj.value, &dts, reso)
                    if tz is None:
                        check_overflows(obj, reso)
                        return obj
                    _adjust_tsobject_tz_using_offset(obj, tz)
                    return  obj
                else:
                    if tz is not None:
                        # shift for _localize_tso
                        ival = tz_localize_to_utc_single(
                            ival, tz, ambiguous="raise", nonexistent=None, creso=reso
                        )
                        # GH#66510 the shift must not land on the NaT sentinel
                        check_nat_sentinel(ival, &dts, reso)
                    obj.value = ival
                    maybe_localize_tso(obj, tz, obj.creso)
                    return obj

        dt = parse_datetime_string(
            ts,
            dayfirst=dayfirst,
            yearfirst=yearfirst,
            out_bestunit=&out_bestunit,
            nanos=&nanos,
            out_is_quarter=&is_quarter,
        )
        if is_quarter and (warned_quarter == NULL or not warned_quarter[0]):
            # GH#50907; this path has no freq, so the quarter is calendar-anchored
            warn_quarter_deprecated(ts, None)
            if warned_quarter != NULL:
                warned_quarter[0] = 1
        reso = get_supported_reso(out_bestunit)
        if reso < NPY_FR_us:
            reso = NPY_FR_us
        obj = convert_datetime_to_tsobject(dt, tz, nanos=nanos, reso=reso)
        obj.parsed_by_dateutil = True
        return obj


cdef check_overflows(_TSObject obj, NPY_DATETIMEUNIT reso=NPY_FR_ns):
    """
    Check that we haven't silently overflowed in timezone conversion

    Parameters
    ----------
    obj : _TSObject
    reso : NPY_DATETIMEUNIT, default NPY_FR_ns

    Returns
    -------
    None

    Raises
    ------
    OutOfBoundsDatetime
    """
    # GH#12677
    cdef:
        npy_datetimestruct lb, ub

    get_implementation_bounds(reso, &lb, &ub)

    if obj.dts.year == lb.year:
        if not (obj.value < 0):
            from pandas._libs.tslibs.timestamps import Timestamp
            fmt = dts_to_iso_string(&obj.dts)
            min_ts = (<_Timestamp>Timestamp(0))._as_creso(reso).min
            raise OutOfBoundsDatetime(
                f"Converting {fmt} underflows past {min_ts}"
            )
    elif obj.dts.year == ub.year:
        if not (obj.value > 0):
            from pandas._libs.tslibs.timestamps import Timestamp
            fmt = dts_to_iso_string(&obj.dts)
            max_ts = (<_Timestamp>Timestamp(0))._as_creso(reso).max
            raise OutOfBoundsDatetime(
                f"Converting {fmt} overflows past {max_ts}"
            )

# ----------------------------------------------------------------------
# Localization

cdef int _localize_tso(_TSObject obj, tzinfo tz, NPY_DATETIMEUNIT reso) except -1:
    """
    Given the UTC nanosecond timestamp in obj.value, find the wall-clock
    representation of that timestamp in the given timezone.

    Parameters
    ----------
    obj : _TSObject
    tz : tzinfo
    reso : NPY_DATETIMEUNIT

    Returns
    -------
    None

    Notes
    -----
    Sets obj.tzinfo inplace, alters obj.dts inplace.
    """
    cdef:
        int64_t local_val
        Py_ssize_t outpos = -1
        Localizer info = Localizer(tz, reso)

    assert obj.tzinfo is None

    if info.use_utc:
        pass
    elif obj.value == NPY_NAT:
        pass
    else:
        local_val = info.utc_val_to_local_val(obj.value, &outpos, &obj.fold)

        if info.use_pytz:
            # infer we went through a pytz path, will have outpos!=-1
            tz = tz._tzinfos[tz._transition_info[outpos]]

        pandas_datetime_to_datetimestruct(local_val, reso, &obj.dts)

    obj.tzinfo = tz

    return 1


cdef inline bint _same_wall_time(datetime a, datetime b) noexcept:
    return (
        a.year == b.year
        and a.month == b.month
        and a.day == b.day
        and a.hour == b.hour
        and a.minute == b.minute
        and a.second == b.second
        and a.microsecond == b.microsecond
    )


cdef datetime _localize_pydatetime(datetime dt, tzinfo tz, int32_t nanos=0):
    """
    Take a datetime/Timestamp in UTC and localizes to timezone tz.

    NB: Unlike the public version, this treats datetime and Timestamp objects
        identically, i.e. discards nanos from Timestamps.
        It also assumes that the `tz` input is not None.
    """
    cdef:
        datetime result, probe, roundtrip
        str stamp

    if treat_tz_as_pytz(tz):
        import pytz

        # datetime.replace with pytz may be incorrect result
        # TODO: try to respect `fold` attribute
        try:
            return tz.localize(dt, is_dst=None)
        except (pytz.AmbiguousTimeError, pytz.NonExistentTimeError) as err:
            # As of pandas 3.0, we raise ValueErrors instead of pytz exceptions
            raise ValueError(str(err)) from err
    else:
        result = dt.replace(tzinfo=tz)
        if not is_utc(tz) and (
            treat_tz_as_zoneinfo(tz)
            or (treat_tz_as_dateutil(tz) and not is_fixed_offset(tz))
        ):
            if type(dt) is datetime:
                probe = result
            else:
                probe = datetime(
                    dt.year, dt.month, dt.day,
                    dt.hour, dt.minute, dt.second, dt.microsecond,
                    tz, fold=dt.fold,
                )
            try:
                roundtrip = probe.astimezone(utc_stdlib).astimezone(tz)
            except OverflowError:
                pass
            else:
                if not _same_wall_time(roundtrip, dt):
                    # Check the other fold too: e.g. dateutil 2.9 negative DST
                    # (Europe/Dublin) can fail the round-trip on fold=0 only.
                    try:
                        roundtrip = probe.replace(fold=1 - dt.fold).astimezone(
                            utc_stdlib
                        ).astimezone(tz)
                    except OverflowError:
                        pass
                    if not _same_wall_time(roundtrip, dt):
                        if nanos:
                            stamp = (
                                f"{dt.year:04d}-{dt.month:02d}-{dt.day:02d} "
                                f"{dt.hour:02d}:{dt.minute:02d}:{dt.second:02d}."
                                f"{dt.microsecond:06d}{nanos:03d}"
                            )
                        else:
                            stamp = str(dt)
                        raise ValueError(
                            f"{stamp} is a nonexistent time due to daylight savings "
                            "time. Try using the 'nonexistent' argument."
                        )
        return result


cpdef inline datetime localize_pydatetime(datetime dt, tzinfo tz):
    """
    Take a datetime/Timestamp in UTC and localizes to timezone tz.

    Parameters
    ----------
    dt : datetime or Timestamp
    tz : tzinfo or None

    Returns
    -------
    localized : datetime or Timestamp
    """
    if tz is None:
        return dt
    elif isinstance(dt, _Timestamp):
        return dt.tz_localize(tz)
    return _localize_pydatetime(dt, tz)


cdef int64_t parse_pydatetime(
    datetime val,
    npy_datetimestruct *dts,
    NPY_DATETIMEUNIT creso,
) except? -1:
    """
    Convert pydatetime to datetime64.

    Parameters
    ----------
    val : datetime
        Element being processed.
    dts : *npy_datetimestruct
        Needed to use in pydatetime_to_dt64, which writes to it.
    creso : NPY_DATETIMEUNIT
        Resolution to store the result.

    Raises
    ------
    OutOfBoundsDatetime
    """
    cdef:
        _TSObject _ts
        int64_t result

    if val.tzinfo is not None:
        _ts = convert_datetime_to_tsobject(val, None, nanos=0, reso=creso)
        result = _ts.value
    else:
        if isinstance(val, _Timestamp):
            result = (<_Timestamp>val)._as_creso(creso, round_ok=True)._value
        else:
            result = pydatetime_to_dt64(val, dts, reso=creso)
    return result
