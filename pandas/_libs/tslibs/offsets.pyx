import re
import time
import warnings

cimport cython
from cpython.datetime cimport (
    PyDate_Check,
    PyDateTime_Check,
    PyDelta_Check,
    date,
    datetime,
    import_datetime,
    time as dt_time,
    timedelta,
)
from libc.stdint cimport (
    INT64_MAX,
    INT64_MIN,
)

import warnings

import_datetime()

import numpy as np

cimport numpy as cnp
from numpy cimport (
    int64_t,
    ndarray,
)

cnp.import_array()

# TODO: formalize having _libs.properties "above" tslibs in the dependency structure

from typing import ClassVar

from dateutil.easter import EASTER_WESTERN

from pandas._libs.properties import cache_readonly

from pandas._libs.portable cimport (
    checked_add,
    checked_mul,
)
from pandas._libs.tslibs cimport util
from pandas._libs.tslibs.util cimport (
    is_float_object,
    is_integer_object,
)

from pandas._libs.tslibs.ccalendar import (
    MONTH_ALIASES,
    int_to_weekday,
    weekday_to_int,
)
from pandas.util._decorators import set_module
from pandas.util._exceptions import find_stack_level

from pandas._libs.tslibs.ccalendar cimport (
    MONTH_TO_CAL_NUM,
    dayofweek,
    get_days_in_month,
    get_firstbday,
    get_lastbday,
)
from pandas._libs.tslibs.conversion cimport localize_pydatetime
from pandas._libs.tslibs.dtypes cimport (
    PeriodDtypeBase,
    PeriodDtypeCode,
    c_OFFSET_RENAMED_FREQSTR,
    c_OFFSET_TO_PERIOD_FREQSTR,
    c_PERIOD_AND_OFFSET_DEPR_FREQSTR,
    c_PERIOD_TO_OFFSET_FREQSTR,
    npy_unit_to_abbrev,
    npy_unit_to_attrname,
    periods_per_day,
)
from pandas._libs.tslibs.nattype cimport (
    NPY_NAT,
    c_NaT as NaT,
)
from pandas._libs.tslibs.np_datetime cimport (
    NPY_DATETIMEUNIT,
    add_overflowsafe,
    astype_overflowsafe,
    dts_to_iso_string,
    get_unit_from_dtype,
    import_pandas_datetime,
    npy_datetimestruct,
    npy_datetimestruct_to_datetime,
    pandas_datetime_to_datetimestruct,
    pydate_to_dtstruct,
)

import_pandas_datetime()

from pandas._libs.tslibs.np_datetime import (
    OutOfBoundsDatetime,
    OutOfBoundsTimedelta,
)

from .dtypes cimport PeriodDtypeCode
from .timedeltas cimport (
    _Timedelta,
    delta_to_nanoseconds,
    is_any_td_scalar,
)

from .timedeltas import Timedelta

from .timestamps cimport _Timestamp

from .timestamps import Timestamp

# ---------------------------------------------------------------------
# day_opt enum: avoids repeated string comparisons in nogil loops

cdef enum _DayOpt:
    DAY_OPT_START = 0
    DAY_OPT_END = 1
    DAY_OPT_BUSINESS_START = 2
    DAY_OPT_BUSINESS_END = 3


cdef _DayOpt _str_to_day_opt(str day_opt) except? DAY_OPT_START:
    if day_opt == "start":
        return DAY_OPT_START
    elif day_opt == "end":
        return DAY_OPT_END
    elif day_opt == "business_start":
        return DAY_OPT_BUSINESS_START
    elif day_opt == "business_end":
        return DAY_OPT_BUSINESS_END
    else:
        raise ValueError(
            "day must be 'start', 'end', 'business_start', or "
            f"'business_end', got {day_opt}"
        )


cdef _raise_out_of_bounds(npy_datetimestruct *dts, NPY_DATETIMEUNIT reso, err):
    """
    Re-raise the bare OverflowError that npy_datetimestruct_to_datetime raises
    for an unrepresentable shift result as the OutOfBoundsDatetime the scalar
    paths raise.
    """
    fmt = dts_to_iso_string(dts)
    attrname = npy_unit_to_attrname[reso]
    raise OutOfBoundsDatetime(
        f"Out of bounds {attrname} timestamp: {fmt}"
    ) from err


# ---------------------------------------------------------------------
# Misc Helpers

cdef bint is_offset_object(object obj):
    return isinstance(obj, BaseOffset)


cdef bint is_tick_object(object obj):
    return isinstance(obj, Tick)


cdef bint is_day_object(object obj):
    return isinstance(obj, Day)


cdef bint _is_normalized(datetime dt):
    if dt.hour != 0 or dt.minute != 0 or dt.second != 0 or dt.microsecond != 0:
        # Regardless of whether dt is datetime vs Timestamp
        return False
    if isinstance(dt, _Timestamp):
        return dt.nanosecond == 0
    return True


def apply_wraps(func):
    # Note: normally we would use `@functools.wraps(func)`, but this does
    # not play nicely with cython class methods

    def wrapper(self, other):
        if not isinstance(other, _Timestamp):
            # rollback and rollforward are public and take any datetime-like;
            #  NaT also arrives here from __add__ via np.datetime64("NaT")
            other = Timestamp(other)
            if other is NaT:
                return NaT

        tz = other.tzinfo
        nano = other.nanosecond

        if self._adjust_dst:
            other = other.tz_localize(None)

        result = func(self, other)

        result = Timestamp(result)
        result2 = result.as_unit(other.unit)
        if result == result2:
            # i.e. the conversion is non-lossy, not the case for e.g.
            #  test_milliseconds_combination
            result = result2

        if self._adjust_dst:
            result = result.tz_localize(tz)

        if self._normalize:
            result = result.normalize()

        # If the offset object does not have a nanoseconds component,
        # the result's nanosecond component may be lost.
        if (
            not self._normalize
            and nano != 0
            and not self._keeps_nanosecond
            and not hasattr(self, "nanoseconds")
        ):
            if result.nanosecond != nano:
                if result.tz is not None:
                    # convert to UTC
                    res = result.tz_localize(None)
                else:
                    res = result
                value = res.as_unit("ns")._value
                result = Timestamp(value + nano)

        if tz is not None and result.tzinfo is None:
            result = result.tz_localize(tz)

        return result

    # do @functools.wraps(func) manually since it doesn't work on cdef funcs
    wrapper.__name__ = func.__name__
    wrapper.__doc__ = func.__doc__
    return wrapper


cdef _wrap_timedelta_result(result):
    """
    Tick operations dispatch to their Timedelta counterparts.  Wrap the result
    of these operations in a Tick if possible.

    Parameters
    ----------
    result : object

    Returns
    -------
    object
    """
    if PyDelta_Check(result):
        # convert Timedelta back to a Tick
        return delta_to_tick(result)

    return result

# ---------------------------------------------------------------------
# Business Helpers


cdef _get_calendar(weekmask, holidays, calendar):
    """
    Generate busdaycalendar
    """
    if isinstance(calendar, np.busdaycalendar):
        if not holidays:
            holidays = tuple(calendar.holidays)
        elif not isinstance(holidays, tuple):
            holidays = tuple(holidays)
        else:
            # trust that calendar.holidays and holidays are
            # consistent
            pass
        return calendar, holidays

    elif calendar is not None:
        from pandas.tseries.holiday import AbstractHolidayCalendar
        if not isinstance(calendar, AbstractHolidayCalendar):
            raise TypeError("Custom subclasses only accept np.busdaycalendar.")

    if holidays is None:
        holidays = []
    try:
        holidays = holidays + calendar.holidays().tolist()
    except AttributeError:
        pass
    holidays = tuple(sorted(_to_dt64D(dt) for dt in holidays))

    kwargs = {"weekmask": weekmask}
    if holidays:
        kwargs["holidays"] = holidays

    busdaycalendar = np.busdaycalendar(**kwargs)
    return busdaycalendar, holidays


cdef _to_dt64D(dt):
    # Currently
    # > np.datetime64(dt.datetime(2013,5,1),dtype='datetime64[D]')
    # numpy.datetime64('2013-05-01T02:00:00.000000+0200')
    # Thus astype is needed to cast datetime to datetime64[D]
    if getattr(dt, "tzinfo", None) is not None:
        # Get the nanosecond timestamp,
        #  equiv `Timestamp(dt).value` or `dt.timestamp() * 10**9`
        # The `naive` must be the `dt` naive wall time
        #  instead of the naive absolute time (GH#49441)
        naive = dt.replace(tzinfo=None)
        dt = np.datetime64(naive, "D")
    else:
        dt = np.datetime64(dt)
    if dt.dtype.name != "datetime64[D]":
        dt = dt.astype("datetime64[D]")
    return dt


# ---------------------------------------------------------------------
# Validation


cdef _validate_business_time(t_input):
    if isinstance(t_input, str):
        try:
            t = time.strptime(t_input, "%H:%M")
            return dt_time(hour=t.tm_hour, minute=t.tm_min)
        except ValueError:
            raise ValueError("time data must match '%H:%M' format")
    elif isinstance(t_input, dt_time):
        if t_input.second != 0 or t_input.microsecond != 0:
            raise ValueError(
                "time data must be specified only with hour and minute")
        return t_input
    else:
        raise ValueError("time data must be string or datetime.time")


# ---------------------------------------------------------------------
# Constructor Helpers

_relativedelta_kwds = {"years", "months", "weeks", "days", "year", "month",
                       "day", "weekday", "hour", "minute", "second",
                       "microsecond", "millisecond", "nanosecond",
                       "nanoseconds", "hours", "minutes", "seconds",
                       "milliseconds", "microseconds"}


cdef _determine_offset(kwds):
    if not kwds:
        # GH 45643, 45890: (historically) defaults to 1 day
        # GH 61862: changed from timedelta to relativedelta for DST consistency
        from dateutil.relativedelta import relativedelta

        return relativedelta(days=1), True

    if "millisecond" in kwds:
        raise NotImplementedError(
            "Using DateOffset to replace `millisecond` component in "
            "datetime object is not supported. Use "
            "`microsecond=timestamp.microsecond % 1000 + ms * 1000` "
            "instead."
        )

    nanos = {"nanosecond", "nanoseconds"}

    # nanos are handled by apply_wraps
    if all(k in nanos for k in kwds):
        return timedelta(days=0), False

    kwds_no_nanos = {k: v for k, v in kwds.items() if k not in nanos}

    kwds_use_relativedelta = {
        "year", "month", "day", "hour", "minute",
        "second", "microsecond", "weekday", "years", "months", "weeks", "days",
        "hours", "minutes", "seconds", "microseconds"
    }

    # "weeks" and "days" are left out despite being valid args for timedelta,
    # because (historically) timedelta is used only for sub-daily.
    kwds_use_timedelta = {
        "seconds", "microseconds", "milliseconds", "minutes", "hours",
    }

    if all(k in kwds_use_timedelta for k in kwds_no_nanos):
        # Sub-daily offset - use timedelta (tz-aware)
        # This also handles "milliseconds" (plur): see GH 49897
        return timedelta(**kwds_no_nanos), False

    # convert milliseconds to microseconds, so relativedelta can parse it
    if "milliseconds" in kwds_no_nanos:
        micro = kwds_no_nanos.pop("milliseconds") * 1000
        kwds_no_nanos["microseconds"] = kwds_no_nanos.get("microseconds", 0) + micro

    if all(k in kwds_use_relativedelta for k in kwds_no_nanos):
        from dateutil.relativedelta import relativedelta

        return relativedelta(**kwds_no_nanos), True

    raise ValueError(
        f"Invalid argument/s or bad combination of arguments: {list(kwds.keys())}"
    )

# ---------------------------------------------------------------------
# Mixins & Singletons


# ---------------------------------------------------------------------
# Base Classes

cdef class BaseOffset:
    """
    Base class for all pandas date offsets.

    Every offset in ``pandas.tseries.offsets`` is a subclass of ``BaseOffset``,
    so ``isinstance(obj, BaseOffset)`` is the way to check whether an object is
    a pandas offset. ``BaseOffset`` is not meant to be instantiated directly;
    to write your own offset, subclass it as described in the Notes.

    Attributes
    ----------
    n : int, default 1
        Number of multiples of the frequency.
    normalize : bool, default False
        Whether the frequency can align with midnight.

    See Also
    --------
    tseries.offsets.DateOffset : Offset backed by a ``dateutil.relativedelta``.
    tseries.frequencies.to_offset : Convert a string or timedelta to an offset.

    Notes
    -----
    A subclass defines:

    * ``_add_datetime(self, other)``, which receives a :class:`Timestamp` and
      returns the :class:`Timestamp` ``self.n`` steps away. As in the built-in
      offsets, for ``n < 0`` rolling back onto the offset counts as the first
      step, and ``n == 0`` rolls forward. This implements ``+`` and ``-`` and
      is used by :func:`date_range`.
    * ``is_on_offset(self, dt)``, which ``rollback``, ``rollforward`` and
      :func:`date_range` use to tell whether ``dt`` already falls on the offset.
    * ``_prefix``, the name shown in the offset's ``freqstr``. It is not
      registered as a frequency string, so pass the offset object itself as
      ``freq``.

    ``+`` and ``-`` honor ``normalize=True`` only if ``_add_datetime`` checks
    ``self.normalize``. Adding a custom offset to a :class:`Series` or
    :class:`DatetimeIndex` applies it one element at a time and emits a
    :class:`~pandas.errors.PerformanceWarning`.

    Examples
    --------
    >>> pd.offsets.Hour(5).n
    5
    >>> pd.offsets.Hour(5).normalize
    False

    >>> isinstance(pd.offsets.BDay(), pd.offsets.BaseOffset)
    True

    An offset stepping through dekads, the periods starting on the 1st, 11th
    and 21st of each month (it ignores ``normalize``):

    >>> class Dekad(pd.offsets.BaseOffset):
    ...     _prefix = "DEKAD"
    ...     def _add_datetime(self, other):
    ...         slot = min((other.day - 1) // 10, 2)
    ...         n = self.n
    ...         if n <= 0 and other.day != 1 + 10 * slot:
    ...             n += 1
    ...         months, slot = divmod(slot + n, 3)
    ...         result = other.replace(day=1) + pd.DateOffset(months=months)
    ...         return result.replace(day=1 + 10 * slot)
    ...     def is_on_offset(self, dt):
    ...         return dt.day in (1, 11, 21)

    >>> ts = pd.Timestamp("2024-01-25")
    >>> ts + Dekad()
    Timestamp('2024-02-01 00:00:00')
    >>> ts - Dekad()
    Timestamp('2024-01-21 00:00:00')
    >>> Dekad().rollback(ts)
    Timestamp('2024-01-21 00:00:00')
    >>> pd.date_range("2024-01-05", periods=4, freq=Dekad())
    DatetimeIndex(['2024-01-11', '2024-01-21', '2024-02-01', '2024-02-11'],
                  dtype='datetime64[us]', freq='DEKAD')
    """
    # ensure that reversed-ops with numpy scalars return NotImplemented
    __array_priority__ = 1000

    _day_opt = None
    _attributes = tuple(["n", "normalize"])
    _use_relativedelta = False
    _adjust_dst = True
    # whether _add_datetime keeps the nanoseconds of its input, so that
    #  apply_wraps need not add them back
    _keeps_nanosecond = False

    # cdef readonly:
    #    int64_t n
    #    bint normalize
    #    dict _cache

    def __init__(self, n=1, normalize=False):
        n = self._validate_n(n)
        self._n = n
        self._normalize = normalize
        self._cache = {}

    @property
    def n(self):
        """
        Return the count of the number of periods.

        This represents how many multiples of the offset frequency should
        be applied. For example, ``Hour(5)`` has ``n=5``.

        See Also
        --------
        DateOffset.normalize : Return boolean whether the frequency can align
            with midnight.

        Examples
        --------
        >>> pd.offsets.Hour(5).n
        5

        >>> pd.offsets.Day(3).n
        3
        """
        return self._n

    @property
    def normalize(self) -> bool:
        """
        Return boolean whether the frequency can align with midnight.

        This is True for offsets that round the result of a DateOffset
        addition down to the previous midnight.

        See Also
        --------
        tseries.offsets.DateOffset : The standard kind of date increment.

        Examples
        --------
        >>> pd.offsets.Hour(5).normalize
        False

        >>> pd.offsets.Day(5).normalize
        False
        """
        return self._normalize

    def __eq__(self, other) -> bool:
        if isinstance(other, str):
            try:
                # GH#23524 if to_offset fails, we are dealing with an
                #  incomparable type so == is False and != is True
                other = to_offset(other)
            except ValueError:
                # e.g. "infer"
                return False
        try:
            return self._params == other._params
        except AttributeError:
            # other is not a DateOffset object
            return False

    def __ne__(self, other):
        return not self == other

    def __hash__(self) -> int:
        return hash(self._params)

    @cache_readonly
    def _params(self):
        """
        Returns a tuple containing all of the attributes needed to evaluate
        equality between two DateOffset objects.
        """
        d = getattr(self, "__dict__", {})
        all_paras = d.copy()
        all_paras["n"] = self._n
        all_paras["normalize"] = self.normalize
        for attr in self._attributes:
            if hasattr(self, attr) and attr not in d:
                # cython attributes are not in __dict__
                all_paras[attr] = getattr(self, attr)

        if "holidays" in all_paras and not all_paras["holidays"]:
            all_paras.pop("holidays")
        exclude = {"kwds", "name", "calendar"}
        attrs = {(k, v) for k, v in all_paras.items()
                 if (k not in exclude) and (k[0] != "_")}
        params = tuple([str(type(self))] + sorted(attrs))
        return params

    @property
    def kwds(self) -> dict:
        """
        Return a dict of extra parameters for the offset.

        These parameters exclude ``n`` and ``normalize``, which are common
        to all offsets. The returned dictionary can be passed to the offset
        constructor to recreate the offset with the same settings.

        See Also
        --------
        tseries.offsets.DateOffset : The base class for all pandas date offsets.
        tseries.offsets.WeekOfMonth : Represents the week of the month.
        tseries.offsets.LastWeekOfMonth : Represents the last week of the month.

        Examples
        --------
        >>> pd.DateOffset(5).kwds
        {}

        >>> pd.offsets.FY5253Quarter().kwds
        {'weekday': 0,
         'startingMonth': 1,
         'qtr_with_extra_week': 1,
         'variation': 'nearest'}
        """
        # for backwards-compatibility
        kwds = {}
        for name in self._attributes:
            if name not in ("n", "normalize"):
                val = getattr(self, name, None)
                if val is not None:
                    kwds[name] = val
        return kwds

    @property
    def base(self):
        """
        Returns a copy of the calling offset object with n=1 and all other
        attributes equal.
        """
        return type(self)(n=1, normalize=self._normalize, **self.kwds)

    def __add__(self, other):
        if util.is_array(other) and other.dtype == object:
            return np.array([self + x for x in other])
        return self._add_dispatch(other)

    def _add_dispatch(self, other):
        """
        Route ``self + other`` to the handler for ``other``'s type, returning
        NotImplemented for anything we do not handle so that python can try
        the reflected operation.
        """
        if other is NaT:
            return NaT
        elif isinstance(other, _Timestamp):
            return self._add_datetime(other)
        elif cnp.is_datetime64_object(other) or PyDate_Check(other):
            # PyDate_Check includes date, datetime
            return self._add_datetime(Timestamp(other))
        elif is_any_td_scalar(other) or isinstance(other, BaseOffset):
            return self._add_timedelta(other)
        else:
            # e.g. Period, str, int, ndarray[datetime64], DatetimeIndex
            return NotImplemented

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        if PyDateTime_Check(other):
            raise TypeError("Cannot subtract datetime from offset.")
        elif type(other) is type(self):
            return type(self)(self._n - other.n, normalize=self._normalize,
                              **self.kwds)
        else:
            # e.g. PeriodIndex
            return NotImplemented

    def __rsub__(self, other):
        return (-self).__add__(other)

    def __mul__(self, other):
        if util.is_array(other):
            return np.array([self * x for x in other])
        elif is_integer_object(other):
            return type(self)(n=other * self._n, normalize=self._normalize,
                              **self.kwds)
        elif isinstance(other, BaseOffset):
            # Otherwise raises RecurrsionError due to __rmul__
            raise TypeError(
                f"Cannot multiply {type(self).__name__} with "
                f"{type(other).__name__}."
            )
        return NotImplemented

    def __rmul__(self, other):
        return self.__mul__(other)

    def __neg__(self):
        # Note: we are deferring directly to __mul__ instead of __rmul__, as
        # that allows us to use methods that can go in a `cdef class`
        return self * -1

    def copy(self):
        # Note: we are deferring directly to __mul__ instead of __rmul__, as
        # that allows us to use methods that can go in a `cdef class`
        """
        Return a copy of the frequency.

        This method creates a new instance of the same frequency offset
        with identical parameters. The returned copy is independent of
        the original, allowing modifications without affecting the source object.

        See Also
        --------
        tseries.offsets.Week.copy : Return a copy of Week offset.
        tseries.offsets.DateOffset.copy : Return a copy of date offset.
        tseries.offsets.MonthEnd.copy : Return a copy of MonthEnd offset.
        tseries.offsets.YearBegin.copy : Return a copy of YearBegin offset.

        Examples
        --------
        >>> freq = pd.DateOffset(1)
        >>> freq_copy = freq.copy()
        >>> freq is freq_copy
        False
        """
        return self * 1

    # ------------------------------------------------------------------
    # Name and Rendering Methods

    def __repr__(self) -> str:
        # _output_name used by B(Year|Quarter)(End|Begin) to
        #  expand "B" -> "Business"
        class_name = getattr(self, "_output_name", type(self).__name__)

        if abs(self._n) != 1:
            plural = "s"
        else:
            plural = ""

        n_str = ""
        if self._n != 1:
            n_str = f"{self._n} * "

        out = f"<{n_str}{class_name}{plural}{self._repr_attrs()}>"
        return out

    def _repr_attrs(self) -> str:
        exclude = {"n", "inc", "normalize"}
        attrs = []
        for attr in sorted(self._attributes):
            # _attributes instead of __dict__ because cython attrs are not in __dict__
            if attr.startswith("_") or attr == "kwds" or not hasattr(self, attr):
                # DateOffset may not have some of these attributes
                continue
            elif attr not in exclude:
                value = getattr(self, attr)
                attrs.append(f"{attr}={value}")

        out = ""
        if attrs:
            out += ": " + ", ".join(attrs)
        return out

    @property
    def name(self) -> str:
        """
        Return a string representing the base frequency.

        .. deprecated:: 3.1.0
            The ``.name`` property is deprecated. Use ``.rule_code`` instead.

        This is typically a short string alias (e.g., 'h' for hourly, 'D' for daily)
        used to identify the offset type, regardless of the `n` multiplier.

        See Also
        --------
        tseries.offsets.Week : Represents a weekly offset.
        DateOffset : Base class for all other offset classes.
        tseries.offsets.Day : Represents a single day offset.
        tseries.offsets.MonthEnd : Represents a monthly offset that
            snaps to the end of the month.

        Examples
        --------
        >>> pd.offsets.Hour().name
        'h'

        >>> pd.offsets.Hour(5).name
        'h'
        """
        from pandas.errors import Pandas4Warning

        warnings.warn(
            "The 'name' property is deprecated and will be removed in a future "
            "version. Use 'rule_code' instead.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )
        return self.rule_code

    @property
    def _prefix(self) -> str:
        raise NotImplementedError("Prefix not defined")

    @property
    def rule_code(self) -> str:
        """
        Return a string representing the base frequency.

        This property provides a short string code that identifies the
        type of frequency offset, such as 'h' for hourly, 'D' for daily,
        or 'W' for weekly. This code is used internally for frequency
        string representations and parsing.

        See Also
        --------
        tseries.offsets.Hour.rule_code :
            Returns a string representing the base frequency of 'h'.
        tseries.offsets.Day.rule_code :
            Returns a string representing the base frequency of 'D'.

        Examples
        --------
        >>> pd.offsets.Hour().rule_code
        'h'

        >>> pd.offsets.Week(5).rule_code
        'W'
        """
        return self._prefix

    @cache_readonly
    def freqstr(self) -> str:
        """
        Return a string representing the frequency.

        The string representation typically consists of the offset multiplier
        and a frequency alias (e.g., ``'D'`` for daily, ``'h'`` for hourly).

        See Also
        --------
        tseries.offsets.BusinessDay.freqstr :
            Return a string representing an offset frequency in Business Days.
        tseries.offsets.BusinessHour.freqstr :
            Return a string representing an offset frequency in Business Hours.
        tseries.offsets.Week.freqstr :
            Return a string representing an offset frequency in Weeks.
        tseries.offsets.Hour.freqstr :
            Return a string representing an offset frequency in Hours.

        Examples
        --------
        >>> pd.DateOffset(5).freqstr
        '<5 * DateOffsets>'

        >>> pd.offsets.BusinessHour(2).freqstr
        '2bh'

        >>> pd.offsets.Nano().freqstr
        'ns'

        >>> pd.offsets.Nano(-3).freqstr
        '-3ns'
        """
        try:
            code = self.rule_code
        except NotImplementedError:
            return str(repr(self))

        if self._n != 1:
            fstr = f"{self._n}{code}"
        else:
            fstr = code

        try:
            if self._offset:
                fstr += self._offset_str()
        except AttributeError:
            # TODO: standardize `_offset` vs `offset` naming convention
            pass

        return fstr

    def _offset_str(self) -> str:
        return ""

    @cache_readonly
    def _period_unit(self) -> str:
        """
        For offsets that are associated with a Period, give that period's freqstr.
        Otherwise our own freqstr.

        This is used when checking whether we can add this offset to a given
        Period.
        """
        if hasattr(self, "_period_dtype_code"):
            return PeriodDtypeBase(self._period_dtype_code, self.n)._freqstr
        return self.freqstr

    # ------------------------------------------------------------------

    def _add_datetime(self, other: datetime) -> datetime:
        raise NotImplementedError("implemented by subclasses")

    def _add_timedelta(self, other: timedelta | np.timedelta64 | BaseOffset):
        # Only Tick, Day, Week and BusinessDay override this; adding two
        #  offsets is deliberately unsupported (GH#10902), so the default is
        #  to decline and let python raise the usual TypeError.
        return NotImplemented

    def _add_datetime_ndarray(self, dtarr: np.ndarray) -> np.ndarray:
        # NB: does not handle respecting `self.normalize`; the caller
        #  (DatetimeArray) handles that in post-processing.
        raise NotImplementedError(
            f"DateOffset subclass {type(self).__name__} "
            "does not have a vectorized implementation"
        )

    @property
    def _supports_daily_offset_mask(self) -> bool:
        """
        Whether this offset supports the fast "daily range + filter" path
        for date_range generation (GH#16463).

        Subclasses that implement ``_get_daily_offset_mask`` should override
        this to return True when the optimization is applicable.
        """
        return False

    def rollback(self, dt) -> datetime:
        """
        Roll provided date backward to next offset only if not on offset.

        If the provided date is already on an offset, it is returned unchanged.
        Otherwise, the date is rolled backward to the previous offset boundary.

        Parameters
        ----------
        dt : datetime or Timestamp
            Timestamp to rollback.

        Returns
        -------
        Timestamp
            Rolled timestamp if not on offset, otherwise unchanged timestamp.

        See Also
        --------
        rollforward : Roll provided date forward to next offset only if not on offset.
        is_on_offset : Return boolean whether a timestamp intersects with this
            frequency.

        Examples
        --------
        >>> ts = pd.Timestamp("2025-01-15 09:00:00")
        >>> offset = pd.tseries.offsets.MonthEnd()

        Timestamp is not on the offset (not a month end), so it rolls backward:

        >>> offset.rollback(ts)
        Timestamp('2024-12-31 09:00:00')

        If the timestamp is already on the offset, it remains unchanged:

        >>> ts_on_offset = pd.Timestamp("2025-01-31")
        >>> offset.rollback(ts_on_offset)
        Timestamp('2025-01-31 00:00:00')
        """
        dt = Timestamp(dt)
        if self._normalize and (dt - dt.normalize())._value != 0:
            # GH#32616
            dt = dt.normalize()
        if not self.is_on_offset(dt):
            dt = dt - type(self)(1, normalize=self._normalize, **self.kwds)
        return dt

    def rollforward(self, dt) -> datetime:
        """
        Roll provided date forward to next offset only if not on offset.

        If the provided date is already on an offset, it is returned unchanged.
        Otherwise, the date is rolled forward to the next offset boundary.

        Parameters
        ----------
        dt : datetime or Timestamp
            Timestamp to roll forward.

        Returns
        -------
        Timestamp
            Rolled timestamp if not on offset, otherwise unchanged timestamp.

        See Also
        --------
        rollback : Roll provided date backward to previous offset only if not
            on offset.
        is_on_offset : Return boolean whether a timestamp intersects with this
            frequency.

        Examples
        --------
        >>> ts = pd.Timestamp("2025-01-15 09:00:00")
        >>> offset = pd.tseries.offsets.MonthEnd()

        Timestamp is not on the offset (not a month end), so it rolls forward:

        >>> offset.rollforward(ts)
        Timestamp('2025-01-31 09:00:00')

        If the timestamp is already on the offset, it remains unchanged:

        >>> ts_on_offset = pd.Timestamp("2025-01-31")
        >>> offset.rollforward(ts_on_offset)
        Timestamp('2025-01-31 00:00:00')
        """
        dt = Timestamp(dt)
        if not self.is_on_offset(dt):
            dt = dt + type(self)(1, normalize=self._normalize, **self.kwds)
        return dt

    def _get_offset_day(self, other: datetime) -> int:
        # subclass must implement `_day_opt`; calling from the base class
        # will implicitly assume day_opt = "business_end", see get_day_of_month.
        cdef:
            npy_datetimestruct dts
        _dt_to_dtstruct(other, &dts)
        return get_day_of_month(&dts, _str_to_day_opt(self._day_opt))

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method determines if a given timestamp aligns with the start
        of a custom business month, as defined by this offset. It accounts
        for custom rules, such as skipping weekends or other non-business days,
        and checks whether the provided datetime falls on a valid business day
        that marks the beginning of the custom business month.

        Parameters
        ----------
        dt : datetime.datetime
            Timestamp to check intersections with frequency.

        See Also
        --------
        tseries.offsets.CustomBusinessMonthBegin : Represents the start of a custom
            business month.
        tseries.offsets.CustomBusinessMonthEnd : Represents the end of a custom
            business month.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq = pd.offsets.Day(1)
        >>> freq.is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 8, 6)
        >>> ts.day_name()
        'Saturday'
        >>> freq = pd.offsets.BusinessDay(1)
        >>> freq.is_on_offset(ts)
        False
        """
        if self._normalize and not _is_normalized(dt):
            return False

        # Default (slow) method for determining if some date is a member of the
        # date range generated by this offset. Subclasses may have this
        # re-implemented in a nicer way.
        a = dt
        b = (dt + self) - self
        return a == b

    # ------------------------------------------------------------------

    # Staticmethod so we can call from Tick.__init__, will be unnecessary
    #  once BaseOffset is a cdef class and is inherited by Tick
    @staticmethod
    def _validate_n(n) -> int:
        """
        Require that `n` be an integer.

        Parameters
        ----------
        n : int

        Returns
        -------
        nint : int

        Raises
        ------
        TypeError if `int(n)` raises
        ValueError if n != int(n)
        """
        if cnp.is_timedelta64_object(n):
            raise TypeError(f"`n` argument must be an integer, got {type(n)}")
        try:
            nint = int(n)
        except (ValueError, TypeError):
            raise TypeError(f"`n` argument must be an integer, got {type(n)}")
        if n != nint:
            raise ValueError(f"`n` argument must be an integer, got {n}")
        return nint

    def __setstate__(self, state):
        """
        Reconstruct an instance from a pickled state
        """
        self._n = state.pop("n")
        self._normalize = state.pop("normalize")
        self._cache = state.pop("_cache", {})
        # At this point we expect state to be empty

    def __getstate__(self):
        """
        Return a picklable state
        """
        state = {}
        state["n"] = self._n
        state["normalize"] = self.normalize

        # we don't want to actually pickle the calendar object
        # as its an np.busyday; we recreate on deserialization
        state.pop("calendar", None)
        if "kwds" in state:
            state["kwds"].pop("calendar", None)

        return state

    @property
    def nanos(self):
        """
        Return an integer of the total number of nanoseconds.

        This property computes the offset duration in nanoseconds. For fixed
        frequency offsets (like Hour, Minute, Second), this returns the exact
        number of nanoseconds. For non-fixed frequencies that depend on
        calendar context (like Week without a specified weekday), this raises
        an error.

        Raises
        ------
        ValueError
            If the frequency is non-fixed.

        See Also
        --------
        tseries.offsets.Hour.nanos :
            Returns an integer of the total number of nanoseconds.
        tseries.offsets.Day.nanos :
            Returns an integer of the total number of nanoseconds.

        Examples
        --------
        >>> pd.offsets.Week(n=1).nanos  # doctest: +SKIP
        ValueError: Week: weekday=None is a non-fixed frequency
        """
        raise ValueError(f"{self} is a non-fixed frequency")

    # ------------------------------------------------------------------

    def is_month_start(self, _Timestamp ts not None):
        """
        Return boolean whether a timestamp occurs on the month start.

        This method determines if a given timestamp falls on the first day
        of a month, considering the frequency of the offset.

        Parameters
        ----------
        ts : Timestamp
            The timestamp to check.

        See Also
        --------
        is_month_end : Return boolean whether a timestamp occurs on the month end.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq = pd.offsets.Hour(5)
        >>> freq.is_month_start(ts)
        True
        """
        return ts._get_start_end_field("is_month_start", self)

    def is_month_end(self, _Timestamp ts not None):
        """
        Return boolean whether a timestamp occurs on the month end.

        This method checks if the given timestamp falls on the last day of
        a month, taking into account the frequency's normalization settings.

        Parameters
        ----------
        ts : Timestamp
            The timestamp to check.

        See Also
        --------
        is_month_start : Return boolean whether a timestamp occurs on the month start.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq = pd.offsets.Hour(5)
        >>> freq.is_month_end(ts)
        False
        """
        return ts._get_start_end_field("is_month_end", self)

    def is_quarter_start(self, _Timestamp ts not None):
        """
        Return boolean whether a timestamp occurs on the quarter start.

        This method checks if the given timestamp falls on the first day of
        a calendar quarter (January 1, April 1, July 1, or October 1).

        Parameters
        ----------
        ts : Timestamp
            The timestamp to check.

        See Also
        --------
        is_quarter_end : Return boolean whether a timestamp occurs on the quarter end.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq = pd.offsets.Hour(5)
        >>> freq.is_quarter_start(ts)
        True
        """
        return ts._get_start_end_field("is_quarter_start", self)

    def is_quarter_end(self, _Timestamp ts not None):
        """
        Return boolean whether a timestamp occurs on the quarter end.

        This method checks if the given timestamp falls on the last day of
        a calendar quarter (March 31, June 30, September 30, or December 31).

        Parameters
        ----------
        ts : Timestamp
            The timestamp to check.

        See Also
        --------
        is_quarter_start : Return boolean whether a timestamp
            occurs on the quarter start.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq = pd.offsets.Hour(5)
        >>> freq.is_quarter_end(ts)
        False
        """
        return ts._get_start_end_field("is_quarter_end", self)

    def is_year_start(self, _Timestamp ts not None):
        """
        Return boolean whether a timestamp occurs on the year start.

        This method checks if the given timestamp falls on January 1st,
        which marks the beginning of a calendar year.

        Parameters
        ----------
        ts : Timestamp
            The timestamp to check.

        See Also
        --------
        is_year_end : Return boolean whether a timestamp occurs on the year end.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq = pd.offsets.Hour(5)
        >>> freq.is_year_start(ts)
        True
        """
        return ts._get_start_end_field("is_year_start", self)

    def is_year_end(self, _Timestamp ts not None):
        """
        Return boolean whether a timestamp occurs on the year end.

        This method checks if the given timestamp falls on December 31st,
        which marks the end of a calendar year.

        Parameters
        ----------
        ts : Timestamp
            The timestamp to check.

        See Also
        --------
        is_year_start : Return boolean whether a timestamp occurs on the year start.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq = pd.offsets.Hour(5)
        >>> freq.is_year_end(ts)
        False
        """
        return ts._get_start_end_field("is_year_end", self)


cdef class SingleConstructorOffset(BaseOffset):
    @classmethod
    def _from_name(cls, suffix=None):
        # default _from_name calls cls with no args
        if suffix:
            raise ValueError(f"Bad freq suffix {suffix}")
        return cls()

    def __reduce__(self):
        # This __reduce__ implementation is for all BaseOffset subclasses
        #  except for RelativeDeltaOffset
        # np.busdaycalendar objects do not pickle nicely, but we can reconstruct
        #  from attributes that do get pickled.
        tup = tuple(
            getattr(self, attr) if attr != "calendar" else None
            for attr in self._attributes
        )
        return type(self), tup


# ---------------------------------------------------------------------
# Tick Offsets

cdef class Tick(SingleConstructorOffset):
    """
    Base class for fixed frequency offsets (Milli, Micro, Second, Minute, Hour).

    This class should not be instantiated directly. Use one of the specific
    Tick subclasses for a concrete offset.

    Parameters
    ----------
    n : int, default 1
        The number of units (hours, minutes, etc.) the offset represents.

    See Also
    --------
    Hour : Offset ``n`` hours.
    Minute : Offset ``n`` minutes.
    Second : Offset ``n`` seconds.
    Milli : Offset ``n`` milliseconds.
    Micro : Offset ``n`` microseconds.
    Nano : Offset ``n`` nanoseconds.

    Examples
    --------
    >>> from pandas.tseries.offsets import Hour, Minute
    >>> ts = pd.Timestamp(2022, 12, 9, 15)
    >>> ts
    Timestamp('2022-12-09 15:00:00')

    >>> ts + Hour(1)
    Timestamp('2022-12-09 16:00:00')

    >>> ts + Minute(30)
    Timestamp('2022-12-09 15:30:00')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    _adjust_dst = False
    _prefix = "undefined"
    _attributes = tuple(["n", "normalize"])

    def __init__(self, n=1, normalize=False):
        n = self._validate_n(n)
        self._n = n
        self._normalize = False
        self._cache = {}
        if normalize:
            # GH#21427
            raise ValueError(
                "Tick offset with `normalize=True` is not allowed."
            )

    # Note: Without making this cpdef, we get AttributeError when calling
    #  from __mul__
    cpdef Tick _next_higher_resolution(Tick self):
        if type(self) is Hour:
            return Minute(self._n * 60)
        if type(self) is Minute:
            return Second(self._n * 60)
        if type(self) is Second:
            return Milli(self._n * 1000)
        if type(self) is Milli:
            return Micro(self._n * 1000)
        if type(self) is Micro:
            return Nano(self._n * 1000)
        raise ValueError("Could not convert to integer offset at any resolution")

    # --------------------------------------------------------------------

    def _repr_attrs(self) -> str:
        # Since cdef classes have no __dict__, we need to override
        return ""

    @cache_readonly
    def _as_pd_timedelta(self):
        return Timedelta(self)

    @property
    def nanos(self) -> int64_t:
        """
        Returns an integer of the total number of nanoseconds.

        This property converts the offset duration to nanoseconds for
        precise time calculations.

        See Also
        --------
        tseries.offsets.Hour.nanos :
            Returns an integer of the total number of nanoseconds.
        tseries.offsets.Day.nanos :
            Returns an integer of the total number of nanoseconds.

        Examples
        --------
        >>> pd.offsets.Hour(5).nanos
        18000000000000
        """
        return self._n * self._nanos_inc

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        For fixed-frequency Tick offsets (Hour, Minute, Second, Milli, Micro, Nano),
        this method always returns True because any timestamp can be represented
        at these granular time resolutions.

        Parameters
        ----------
        dt : datetime.datetime
            Timestamp to check intersections with frequency.

        Returns
        -------
        bool
            Always True for Tick offsets.

        See Also
        --------
        DateOffset.is_on_offset : General offset frequency checking.

        Examples
        --------
        >>> from pandas.tseries.offsets import Milli
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq = Milli()
        >>> freq.is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 8, 6, 12, 30, 45, 123456)
        >>> freq.is_on_offset(ts)
        True
        """
        return True

    # This is identical to BaseOffset.__hash__, but has to be redefined here
    # for Python 3, because we've redefined __eq__.
    def __hash__(self) -> int:
        return hash(self._params)

    # --------------------------------------------------------------------
    # Comparison and Arithmetic Methods

    def __eq__(self, other):
        if isinstance(other, str):
            try:
                # GH#23524 if to_offset fails, we are dealing with an
                #  incomparable type so == is False and != is True
                other = to_offset(other)
            except ValueError:
                # e.g. "infer"
                return False
        return self._as_pd_timedelta == other

    def __ne__(self, other):
        if isinstance(other, str):
            return not (self == other)
        # __eq__ can return an array or NA, which `not` rejects
        return self._as_pd_timedelta != other

    def __le__(self, other):
        return self._as_pd_timedelta.__le__(other)

    def __lt__(self, other):
        return self._as_pd_timedelta.__lt__(other)

    def __ge__(self, other):
        return self._as_pd_timedelta.__ge__(other)

    def __gt__(self, other):
        return self._as_pd_timedelta.__gt__(other)

    def __mul__(self, other):
        if is_float_object(other):
            n = other * self._n
            # If the new `n` is an integer, we can represent it using the
            #  same Tick subclass as self, otherwise we need to move up
            #  to a higher-resolution subclass
            if np.isclose(n % 1, 0):
                return type(self)(int(n))
            new_self = self._next_higher_resolution()
            return new_self * other
        return BaseOffset.__mul__(self, other)

    def __rmul__(self, other):
        return self.__mul__(other)

    def __truediv__(self, other):
        if not isinstance(self, Tick):
            # cython semantics mean the args are sometimes swapped
            result = other._as_pd_timedelta.__rtruediv__(self)
        else:
            if util.is_array(other) and other.ndim > 0 and other.dtype.kind in "iuf":
                from pandas.errors import Pandas4Warning

                warnings.warn(
                    f"Dividing {type(self).__name__} by a numeric array "
                    "returns timedelta64 values. In a future version this will "
                    "return an object-dtype array of offsets, matching "
                    "division of an object-dtype Series of offsets. To keep "
                    "the current behavior, divide pd.Timedelta(offset) instead.",
                    Pandas4Warning,
                    stacklevel=find_stack_level(),
                )
            result = self._as_pd_timedelta.__truediv__(other)
        return _wrap_timedelta_result(result)

    def __rtruediv__(self, other):
        result = self._as_pd_timedelta.__rtruediv__(other)
        return _wrap_timedelta_result(result)

    def __add__(self, other):
        if isinstance(other, Tick):
            if type(self) is type(other):
                return type(self)(self._n + other.n)
            else:
                return delta_to_tick(self._as_pd_timedelta + other._as_pd_timedelta)
        try:
            # NB: not BaseOffset.__add__, which would also handle object-dtype
            #  arrays; Tick has always left those to numpy.
            return self._add_dispatch(other)
        except OverflowError as err:
            raise OverflowError(
                f"the add operation between {self} and {other} will overflow"
            ) from err

    def __radd__(self, other):
        return self.__add__(other)

    def _add_datetime(self, other: datetime) -> datetime:
        # GH#15126 Timestamp handles tz and nanoseconds itself, so unlike
        #  other offsets we do not need apply_wraps here.
        return other + self._as_pd_timedelta

    def _add_timedelta(self, other: timedelta | np.timedelta64 | BaseOffset):
        if not is_any_td_scalar(other):
            # e.g. MonthEnd, Day: let the other operand's __radd__ try
            return NotImplemented
        return other + self._as_pd_timedelta

    # --------------------------------------------------------------------
    # Pickle Methods

    def __setstate__(self, state):
        self._n = state["n"]
        self._normalize = False


cdef class Day(SingleConstructorOffset):
    """
    Offset ``n`` days.

    Represents a calendar-day offset for use in arithmetic with
    :class:`~datetime.datetime`, :class:`~pandas.Timestamp`, or other
    datetime-like objects. Addition and subtraction shift the value by
    exactly ``n`` calendar days, with time-of-day preserved.

    Parameters
    ----------
    n : int, default 1
        The number of days represented.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    You can use the parameter ``n`` to represent a shift of n days.

    >>> from pandas.tseries.offsets import Day
    >>> ts = pd.Timestamp(2022, 12, 9, 15)
    >>> ts
    Timestamp('2022-12-09 15:00:00')

    >>> ts + Day()
    Timestamp('2022-12-10 15:00:00')
    >>> ts - Day(4)
    Timestamp('2022-12-05 15:00:00')

    >>> ts + Day(-4)
    Timestamp('2022-12-05 15:00:00')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    _adjust_dst = True
    _attributes = tuple(["n", "normalize"])
    _nanos_inc = 24 * 3600 * 1_000_000_000
    _prefix = "D"
    _period_dtype_code = PeriodDtypeCode.D
    _creso = NPY_DATETIMEUNIT.NPY_FR_D

    def __init__(self, n=1, normalize=False):
        BaseOffset.__init__(self, n)
        if normalize:
            # GH#21427
            raise ValueError(
                "Day offset with `normalize=True` is not allowed."
            )

    def is_on_offset(self, dt) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        For Day offset, this method always returns True, since every timestamp
        can be considered as intersecting with a day-based frequency.

        Parameters
        ----------
        dt : datetime
            Timestamp to check.

        Returns
        -------
        bool
            Always True for Day offset.

        See Also
        --------
        DateOffset.is_on_offset : Check if timestamp intersects with frequency.
        BusinessDay.is_on_offset : Check if timestamp is on business day.

        Examples
        --------
        >>> from pandas.tseries.offsets import Day
        >>> ts = pd.Timestamp(2022, 8, 5, 15, 30)
        >>> day = Day()
        >>> day.is_on_offset(ts)
        True
        """
        return True

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        return other + np.timedelta64(self._n, "D")

    def _add_timedelta(self, other: timedelta | np.timedelta64 | BaseOffset):
        if isinstance(other, Day):
            return Day(self._n + other.n)
        # NB: for an offset this hands off to other.__add__, which may in turn
        #  decline; Day has always deferred rather than declining up front.
        return other + np.timedelta64(self._n, "D")

    def _add_datetime_ndarray(self, dtarr):
        cdef:
            NPY_DATETIMEUNIT reso = get_unit_from_dtype(dtarr.dtype)
            int64_t shift

        if (
            checked_mul(self._n, periods_per_day(reso), &shift)
            or shift == NPY_NAT
        ):
            raise OverflowError("Overflow in int64 addition")
        return add_overflowsafe(dtarr.view("i8"), np.array(shift, dtype="i8"))

    @cache_readonly
    def freqstr(self) -> str:
        """
        Return a string representing the frequency.

        The frequency string is composed of a multiplier (if greater than 1)
        followed by the offset alias 'D' for days.

        See Also
        --------
        tseries.offsets.Hour.freqstr :
            Return a string representing an offset frequency in hours.
        tseries.offsets.Minute.freqstr :
            Return a string representing an offset frequency in minutes.
        tseries.offsets.Second.freqstr :
            Return a string representing an offset frequency in seconds.

        Examples
        --------
        >>> pd.offsets.Day(5).freqstr
        '5D'

        >>> pd.offsets.Day(1).freqstr
        'D'
        """
        if self._n != 1:
            return str(self._n) + "D"
        return "D"

    # Having this here isn't strictly-correct post-GH#61985
    #  but this gets called in timedelta.get_unit_for_round in cases where
    #  Day unambiguously means 24h.
    @property
    def nanos(self) -> int64_t:
        """
        Returns an integer of the total number of nanoseconds.

        This property converts the Day offset duration to nanoseconds,
        for precise calculation.

        See Also
        --------
        tseries.offsets.Hour.nanos :
            Returns an integer of the total number of nanoseconds.
        tseries.offsets.Day.nanos :
            Returns an integer of the total number of nanoseconds.

        Examples
        --------
        >>> pd.offsets.Hour(5).nanos
        18000000000000
        """
        return self._n * self._nanos_inc


cdef class Hour(Tick):
    """
    Offset ``n`` hours.

    Represents a fixed duration of ``n`` hours (3,600 seconds each) for
    use in arithmetic with datetime-like objects. Unlike calendar-based
    offsets, the result is deterministic and does not depend on
    timezone or daylight saving.

    Parameters
    ----------
    n : int, default 1
        The number of hours represented.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    You can use the parameter ``n`` to represent a shift of n hours.

    >>> from pandas.tseries.offsets import Hour
    >>> ts = pd.Timestamp(2022, 12, 9, 15)
    >>> ts
    Timestamp('2022-12-09 15:00:00')

    >>> ts + Hour()
    Timestamp('2022-12-09 16:00:00')
    >>> ts - Hour(4)
    Timestamp('2022-12-09 11:00:00')

    >>> ts + Hour(-4)
    Timestamp('2022-12-09 11:00:00')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    _nanos_inc = 3600 * 1_000_000_000
    _prefix = "h"
    _period_dtype_code = PeriodDtypeCode.H
    _creso = NPY_DATETIMEUNIT.NPY_FR_h


cdef class Minute(Tick):
    """
    Offset ``n`` minutes.

    Represents a fixed duration of ``n`` minutes (60 seconds each) for
    use in arithmetic with datetime-like objects. Useful for
    time-series alignment at sub-hour resolution.

    Parameters
    ----------
    n : int, default 1
        The number of minutes represented.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    You can use the parameter ``n`` to represent a shift of n minutes.

    >>> from pandas.tseries.offsets import Minute
    >>> ts = pd.Timestamp(2022, 12, 9, 15)
    >>> ts
    Timestamp('2022-12-09 15:00:00')

    >>> ts + Minute(n=10)
    Timestamp('2022-12-09 15:10:00')
    >>> ts - Minute(n=10)
    Timestamp('2022-12-09 14:50:00')

    >>> ts + Minute(n=-10)
    Timestamp('2022-12-09 14:50:00')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    _nanos_inc = 60 * 1_000_000_000
    _prefix = "min"
    _period_dtype_code = PeriodDtypeCode.T
    _creso = NPY_DATETIMEUNIT.NPY_FR_m


cdef class Second(Tick):
    """
    Offset ``n`` seconds.

    Represents a fixed duration of ``n`` seconds for use in arithmetic
    with datetime-like objects. The smallest tick offset that does not
    involve fractional seconds.

    Parameters
    ----------
    n : int, default 1
        The number of seconds represented.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    You can use the parameter ``n`` to represent a shift of n seconds.

    >>> from pandas.tseries.offsets import Second
    >>> ts = pd.Timestamp(2022, 12, 9, 15)
    >>> ts
    Timestamp('2022-12-09 15:00:00')

    >>> ts + Second(n=10)
    Timestamp('2022-12-09 15:00:10')
    >>> ts - Second(n=10)
    Timestamp('2022-12-09 14:59:50')

    >>> ts + Second(n=-10)
    Timestamp('2022-12-09 14:59:50')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    _nanos_inc = 1_000_000_000
    _prefix = "s"
    _period_dtype_code = PeriodDtypeCode.S
    _creso = NPY_DATETIMEUNIT.NPY_FR_s


cdef class Milli(Tick):
    """
    Offset ``n`` milliseconds.

    Represents a fixed duration of ``n`` milliseconds (1/1000 of a
    second) for use in arithmetic with datetime-like objects. Supports
    sub-second precision in time-series operations.

    Parameters
    ----------
    n : int, default 1
        The number of milliseconds represented.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    You can use the parameter ``n`` to represent a shift of n milliseconds.

    >>> from pandas.tseries.offsets import Milli
    >>> ts = pd.Timestamp(2022, 12, 9, 15)
    >>> ts
    Timestamp('2022-12-09 15:00:00')

    >>> ts + Milli(n=10)
    Timestamp('2022-12-09 15:00:00.010000')

    >>> ts - Milli(n=10)
    Timestamp('2022-12-09 14:59:59.990000')

    >>> ts + Milli(n=-10)
    Timestamp('2022-12-09 14:59:59.990000')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    _nanos_inc = 1_000_000
    _prefix = "ms"
    _period_dtype_code = PeriodDtypeCode.L
    _creso = NPY_DATETIMEUNIT.NPY_FR_ms


cdef class Micro(Tick):
    """
    Offset ``n`` microseconds.

    Represents a fixed duration of ``n`` microseconds (1/1,000,000 of a
    second) for use in arithmetic with datetime-like objects. Enables
    microsecond-level precision in time-series operations.

    Parameters
    ----------
    n : int, default 1
        The number of microseconds represented.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    You can use the parameter ``n`` to represent a shift of n microseconds.

    >>> from pandas.tseries.offsets import Micro
    >>> ts = pd.Timestamp(2022, 12, 9, 15)
    >>> ts
    Timestamp('2022-12-09 15:00:00')

    >>> ts + Micro(n=1000)
    Timestamp('2022-12-09 15:00:00.001000')

    >>> ts - Micro(n=1000)
    Timestamp('2022-12-09 14:59:59.999000')

    >>> ts + Micro(n=-1000)
    Timestamp('2022-12-09 14:59:59.999000')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    _nanos_inc = 1000
    _prefix = "us"
    _period_dtype_code = PeriodDtypeCode.U
    _creso = NPY_DATETIMEUNIT.NPY_FR_us


cdef class Nano(Tick):
    """
    Offset ``n`` nanoseconds.

    Represents a fixed duration of ``n`` nanoseconds (1/1,000,000,000 of
    a second) for use in arithmetic with datetime-like objects. The
    finest resolution tick offset, suitable for high-precision timestamps.

    Parameters
    ----------
    n : int, default 1
        The number of nanoseconds represented.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    You can use the parameter ``n`` to represent a shift of n nanoseconds.

    >>> from pandas.tseries.offsets import Nano
    >>> ts = pd.Timestamp(2022, 12, 9, 15)
    >>> ts
    Timestamp('2022-12-09 15:00:00')

    >>> ts + Nano(n=1000)
    Timestamp('2022-12-09 15:00:00.000001')

    >>> ts - Nano(n=1000)
    Timestamp('2022-12-09 14:59:59.999999')

    >>> ts + Nano(n=-1000)
    Timestamp('2022-12-09 14:59:59.999999')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    _nanos_inc = 1
    _prefix = "ns"
    _period_dtype_code = PeriodDtypeCode.N
    _creso = NPY_DATETIMEUNIT.NPY_FR_ns


def delta_to_tick(delta: timedelta) -> Tick:
    if delta.microseconds == 0 and getattr(delta, "nanoseconds", 0) == 0:
        # nanoseconds only for pd.Timedelta
        seconds = delta.days * 86400 + delta.seconds
        if seconds % 3600 == 0:
            return Hour(seconds / 3600)
        elif seconds % 60 == 0:
            return Minute(seconds / 60)
        else:
            return Second(seconds)
    else:
        nanos = delta_to_nanoseconds(delta)
        if nanos % 1_000_000 == 0:
            return Milli(nanos // 1_000_000)
        elif nanos % 1000 == 0:
            return Micro(nanos // 1000)
        else:  # pragma: no cover
            return Nano(nanos)


# --------------------------------------------------------------------


cdef tuple _match_reso(ndarray dt64arr, _Timedelta delta):
    """
    Cast a datetime64 ndarray and a Timedelta to the finer of their two units.

    Matching numpy, we cast to the higher resolution. Unlike numpy, we raise
    instead of silently overflowing during that cast.
    """
    cdef:
        NPY_DATETIMEUNIT reso = get_unit_from_dtype(dt64arr.dtype)

    if reso < delta._creso:
        dt64arr = astype_overflowsafe(
            dt64arr, np.dtype(f"M8[{npy_unit_to_abbrev(delta._creso)}]")
        )
    elif reso > delta._creso:
        delta = delta._as_creso(reso)

    return dt64arr, delta


cdef ndarray _add_timedelta_overflowsafe(ndarray dt64arr, _Timedelta delta):
    """
    Add a Timedelta to a datetime64 ndarray, raising instead of wrapping.

    Matching numpy, the operands are cast to the finer of the two units. Unlike
    numpy, both that cast and the addition itself raise, and a sum landing on
    the NaT sentinel is rejected rather than passed off as missing (GH#66552).
    """
    dt64arr, delta = _match_reso(dt64arr, delta)

    i8result = add_overflowsafe(
        dt64arr.view("i8"), np.array(delta._value, dtype="i8")
    )
    return i8result.view(dt64arr.dtype)


# relativedelta keywords the vectorized _apply_array path supports
_relativedelta_fast = frozenset({
    "years",
    "months",
    "weeks",
    "days",
    "hours",
    "minutes",
    "seconds",
    "microseconds",
    "milliseconds",
})


cdef class RelativeDeltaOffset(BaseOffset):
    """
    DateOffset subclass backed by a dateutil relativedelta object.
    """
    _attributes = tuple(["n", "normalize"] + list(_relativedelta_kwds))
    _adjust_dst = False

    def __init__(self, n=1, normalize=False, **kwds):
        BaseOffset.__init__(self, n, normalize)
        off, use_rd = _determine_offset(kwds)
        object.__setattr__(self, "_offset", off)
        object.__setattr__(self, "_use_relativedelta", use_rd)
        for key in kwds:
            val = kwds[key]
            object.__setattr__(self, key, val)

    def __getstate__(self):
        """
        Return a picklable state
        """
        # RelativeDeltaOffset (technically DateOffset) is the only non-cdef
        #  class, so the only one with __dict__
        state = self.__dict__.copy()
        state["n"] = self._n
        state["normalize"] = self.normalize
        return state

    def __setstate__(self, state):
        """
        Reconstruct an instance from a pickled state
        """

        if "offset" in state:
            # Older (<0.22.0) versions have offset attribute instead of _offset
            if "_offset" in state:  # pragma: no cover
                raise AssertionError("Unexpected key `_offset`")
            state["_offset"] = state.pop("offset")
            state["kwds"]["offset"] = state["_offset"]

        self._n = state.pop("n")
        self._normalize = state.pop("normalize")
        self._cache = state.pop("_cache", {})

        self.__dict__.update(state)

    def __reduce__(self):
        # GH#45790: BaseOffset.__reduce__ can't be used here because
        #  RelativeDeltaOffset has kwargs not captured by _attributes.
        #  We need our own __reduce__ (rather than relying on __getstate__/
        #  __setstate__) so that pickle protocol 0 also works — pytables
        #  hardcodes protocol 0 when storing object attrs, which routes
        #  through copyreg._reduce_ex and breaks for RelativeDeltaOffset.
        return type(self), (), self.__getstate__()

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        other_nanos = 0
        if self._use_relativedelta:
            if isinstance(other, _Timestamp):
                other_nanos = other.nanosecond
                other = other.to_pydatetime(warn=False)

        # GH#61870 Do not shortcut the empty-kwds case: a bare DateOffset(n)
        #  carries its n-days default in self._offset, and adding that outside
        #  the tz round-trip below left pytz results on the stale UTC offset.
        tzinfo = getattr(other, "tzinfo", None)
        if tzinfo is not None and self._use_relativedelta:
            # perform calculation in UTC
            other = other.replace(tzinfo=None)

        other = other + (self._offset * self._n)

        if hasattr(self, "nanoseconds"):
            other = self._n * Timedelta(nanoseconds=self.nanoseconds) + other
        if other_nanos != 0:
            other = Timedelta(nanoseconds=other_nanos) + other

        if tzinfo is not None and self._use_relativedelta:
            # bring tz back from UTC calculation
            other = localize_pydatetime(other, tzinfo)

        result = Timestamp(other)
        # GH#64806 The computation above uses Python timedelta /
        # relativedelta, which floor sub-second components to microseconds
        # and lose the offset's declared resolution (e.g. milliseconds).
        # Coerce to that resolution when lossless so the scalar result
        # matches the vectorized DatetimeIndex/Series path; apply_wraps
        # then narrows back to ``other``'s unit where that is also lossless.
        # There is nothing to do when the offset has no Timedelta
        # representation (unit None, e.g. ``weekday``), or when its unit is
        # "s": Timestamp(other) is never coarser than "us", so apply_wraps
        # would undo that coercion anyway.
        offset_unit = self._pd_timedelta_unit
        if offset_unit is None or offset_unit == "s":
            return result
        result2 = result.as_unit(offset_unit)
        if result == result2:
            result = result2
        return result

    @property
    def _pd_timedelta_unit(self) -> str | None:
        """
        The unit _pd_timedelta has, None if it would raise NotImplementedError.

        Determined from the keyword names alone, so it is cheap even when
        the _pd_timedelta cache is cold.
        """
        kwds = self.kwds
        if self._use_relativedelta:
            if not set(kwds).issubset(_relativedelta_fast):
                return None
        elif not hasattr(self, "_offset"):
            return None

        if getattr(self, "nanoseconds", 0) != 0:
            return "ns"
        elif "microseconds" in kwds:
            return "us"
        elif "milliseconds" in kwds:
            return "ms"
        return "s"

    @cache_readonly
    def _pd_timedelta(self) -> Timedelta:
        # components of _offset that can be cast to pd.Timedelta

        kwds = self.kwds
        # relativedelta/_offset path only valid for base DateOffset
        if self._use_relativedelta and set(kwds).issubset(_relativedelta_fast):
            td_args = {
                "days",
                "hours",
                "minutes",
                "seconds",
                "microseconds",
                "milliseconds"
            }
            td_kwds = {
                key: val
                for key, val in kwds.items()
                if key in td_args
            }
            if "weeks" in kwds:
                days = td_kwds.get("days", 0)
                td_kwds["days"] = days + 7 * kwds["weeks"]

            if td_kwds:
                delta = Timedelta(**td_kwds).as_unit(self._pd_timedelta_unit)
            elif not kwds:
                # GH#61870: bare DateOffset(n) with no keywords defaults to
                # n days (matching the scalar path); without this branch it
                # would incorrectly become a no-op on the vectorized path.
                delta = Timedelta(days=1).as_unit("s")
            else:
                delta = Timedelta(0).as_unit("s")

            return delta * self._n

        elif not self._use_relativedelta and hasattr(self, "_offset"):
            # timedelta
            num_nano = getattr(self, "nanoseconds", 0)
            if num_nano != 0:
                rem_nano = Timedelta(nanoseconds=num_nano)
                delta = Timedelta((self._offset + rem_nano) * self._n)
            else:
                delta = Timedelta(self._offset * self._n)
                delta = delta.as_unit(self._pd_timedelta_unit)
            return delta

        else:
            # relativedelta with other keywords
            kwd = set(kwds) - _relativedelta_fast
            raise NotImplementedError(
                "DateOffset with relativedelta "
                f"keyword(s) {kwd} not able to be "
                "applied vectorized"
            )

    def _add_datetime_ndarray(self, dtarr: np.ndarray) -> np.ndarray:
        reso = get_unit_from_dtype(dtarr.dtype)
        dt64other = np.asarray(dtarr)

        delta = self._pd_timedelta  # may raise NotImplementedError

        kwds = self.kwds
        months = (kwds.get("years", 0) * 12 + kwds.get("months", 0)) * self._n
        if months and delta._value:
            # GH#66549 apply both components in one pass, so that an
            #  out-of-range month-shifted intermediate does not reject a
            #  representable result the scalar path accepts
            dt64other, delta = _match_reso(dt64other, delta)
            shifted = _shift_months_and_add(
                dt64other.view("i8"),
                months,
                delta._value,
                get_unit_from_dtype(dt64other.dtype),
            )
            return shifted.view(dt64other.dtype)
        if months:
            shifted = shift_months(dt64other.view("i8"), months, reso=reso)
            dt64other = shifted.view(dtarr.dtype)
        return _add_timedelta_overflowsafe(dt64other, delta)

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        For DateOffset, the check is straightforward: it returns True for any
        timestamp, unless normalize is True, in which case it verifies that
        the timestamp is at midnight (normalized to the start of the day).

        Parameters
        ----------
        dt : datetime
            Timestamp to check.

        Returns
        -------
        bool
            True if the timestamp intersects with this frequency.

        See Also
        --------
        DateOffset.rollforward : Roll provided date forward to next offset.
        DateOffset.rollback : Roll provided date backward to previous offset.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq = pd.DateOffset(months=2)
        >>> freq.is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 1, 1, 12, 0, 0)
        >>> freq = pd.DateOffset(months=2, normalize=True)
        >>> freq.is_on_offset(ts)
        False
        """
        if self._normalize and not _is_normalized(dt):
            return False
        return True


class OffsetMeta(type):
    """
    Metaclass that allows us to pretend that all BaseOffset subclasses
    inherit from DateOffset (which is needed for backward-compatibility).
    """

    @classmethod
    def __instancecheck__(cls, obj) -> bool:
        result = isinstance(obj, BaseOffset)
        if result and not isinstance(obj, RelativeDeltaOffset):
            from pandas.errors import Pandas4Warning

            warnings.warn(
                "isinstance(obj, DateOffset) is deprecated for offsets that are "
                "not DateOffset instances and will return False in a future "
                "version. Use isinstance(obj, pd.offsets.BaseOffset) instead.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
            )
        return result

    @classmethod
    def __subclasscheck__(cls, obj) -> bool:
        result = issubclass(obj, BaseOffset)
        if result and not issubclass(obj, RelativeDeltaOffset):
            from pandas.errors import Pandas4Warning

            warnings.warn(
                "issubclass(cls, DateOffset) is deprecated for offset classes "
                "that are not DateOffset subclasses and will return False in a "
                "future version. Use issubclass(cls, pd.offsets.BaseOffset) "
                "instead.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
            )
        return result


# TODO: figure out a way to use a metaclass with a cdef class
@set_module("pandas")
class DateOffset(RelativeDeltaOffset, metaclass=OffsetMeta):
    """
    Standard kind of date increment used for a date range.

    Works exactly like the keyword argument form of relativedelta.
    Note that the positional argument form of relativedelta is not
    supported. Use of the keyword n is discouraged-- you would be better
    off specifying n in the keywords you use, but regardless it is
    there for you. n is needed for DateOffset subclasses.

    DateOffset works as follows.  Each offset specify a set of dates
    that conform to the DateOffset.  For example, Bday defines this
    set to be the set of dates that are weekdays (M-F).  To test if a
    date is in the set of a DateOffset dateOffset we can use the
    is_on_offset method: dateOffset.is_on_offset(date).

    If a date is not on a valid date, the rollback and rollforward
    methods can be used to roll the date to the nearest valid date
    before/after the date.

    DateOffsets can be created to move dates forward a given number of
    valid dates.  For example, Bday(2) can be added to a date to move
    it two business days forward.  If the date does not start on a
    valid date, it is first rolled forward to the next valid date, and
    that roll counts as the first of the n increments.  For example,
    2014-08-31 is a Sunday, so ``Timestamp("2014-08-31") + BDay(1)``
    only rolls forward to Monday 2014-09-01, and adding ``BDay(2)``
    gives Tuesday 2014-09-02.  Equivalently, the date is first rolled
    back to the previous valid date, then moved n valid dates forward.
    Thus pseudo code is::

        def __add__(date):
          date = rollback(date) # does nothing if date is valid
          return date + <n number of periods>

    When a date offset is created for a negative number of periods,
    the roll is symmetric: rolling back to the previous valid date
    counts as the first decrement; equivalently, the date is first
    rolled forward, then moved ``abs(n)`` valid dates backward.  The
    pseudo code is::

        def __add__(date):
          date = rollforward(date) # does nothing if date is valid
          return date + <n number of periods>

    Zero presents a problem.  Should it roll forward or back?  We
    arbitrarily have it rollforward:

    date + BDay(0) == BDay.rollforward(date)

    Since 0 is a bit weird, we suggest avoiding its use.  Because the
    roll counts as an increment, ``date + BDay(0)`` and
    ``date + BDay(1)`` give the same result when date is not a
    business day.

    Besides, adding a DateOffsets specified by the singular form of the date
    component can be used to replace certain component of the timestamp.

    Parameters
    ----------
    n : int, default 1
        The number of time periods the offset represents.
        If specified without a temporal pattern, defaults to n days.
    normalize : bool, default False
        Whether to round the result of a DateOffset addition down to the
        previous midnight.
    weekday : int {0, 1, ..., 6}, default 0

        A specific integer for the day of the week.

        - 0 is Monday
        - 1 is Tuesday
        - 2 is Wednesday
        - 3 is Thursday
        - 4 is Friday
        - 5 is Saturday
        - 6 is Sunday

        Instead Weekday type from dateutil.relativedelta can be used.

        - MO is Monday
        - TU is Tuesday
        - WE is Wednesday
        - TH is Thursday
        - FR is Friday
        - SA is Saturday
        - SU is Sunday.

    **kwds
        Temporal parameter that add to or replace the offset value.

        Parameters that **add** to the offset (like Timedelta):

        - years
        - months
        - weeks
        - days
        - hours
        - minutes
        - seconds
        - milliseconds
        - microseconds
        - nanoseconds

        Parameters that **replace** the offset value:

        - year
        - month
        - day
        - weekday
        - hour
        - minute
        - second
        - microsecond
        - nanosecond.

    See Also
    --------
    BaseOffset : Base class of all offset types.
    dateutil.relativedelta.relativedelta : The relativedelta type is designed
        to be applied to an existing datetime and can replace specific components of
        that datetime, or represents an interval of time.

    Notes
    -----
    When added to a :class:`DatetimeIndex` or datetime :class:`Series`, a
    ``DateOffset`` is applied to each entry independently. Calendar components
    such as ``months`` and ``years`` do not represent a fixed duration, so
    evenly spaced input dates are not guaranteed to remain evenly spaced: dates
    that would fall on a nonexistent day are clamped to the end of the month.
    For example, adding ``DateOffset(months=1)`` to both ``2018-01-30`` and
    ``2018-01-31`` yields ``2018-02-28`` in each case.

    Examples
    --------
    >>> from pandas.tseries.offsets import DateOffset
    >>> ts = pd.Timestamp('2017-01-01 09:10:11')
    >>> ts + DateOffset(months=3)
    Timestamp('2017-04-01 09:10:11')

    >>> ts = pd.Timestamp('2017-01-01 09:10:11')
    >>> ts + DateOffset(months=2)
    Timestamp('2017-03-01 09:10:11')
    >>> ts + DateOffset(day=31)
    Timestamp('2017-01-31 09:10:11')

    >>> ts + pd.DateOffset(hour=8)
    Timestamp('2017-01-01 08:10:11')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    def __setattr__(self, name, value):
        raise AttributeError("DateOffset objects are immutable.")

# --------------------------------------------------------------------


cdef class BusinessMixin(SingleConstructorOffset):
    """
    Mixin to business types to provide related functions.
    """

    cdef readonly:
        timedelta _offset
        # Only Custom subclasses use weekmask, holiday, calendar
        object _weekmask, _holidays, _calendar

    def __init__(self, n=1, normalize=False, offset=timedelta(0)):
        BaseOffset.__init__(self, n, normalize)
        self._offset = offset

    cpdef _init_custom(self, weekmask, holidays, calendar):
        """
        Additional __init__ for Custom subclasses.
        """
        calendar, holidays = _get_calendar(
            weekmask=weekmask, holidays=holidays, calendar=calendar
        )
        # Custom offset instances are identified by the
        # following two attributes. See DateOffset._params()
        # holidays, weekmask
        self._weekmask = weekmask
        self._holidays = holidays
        self._calendar = calendar

    @property
    def offset(self):
        """
        Return the time offset applied to the business day.

        This property returns the timedelta offset that is added to the
        business day calculation result. It allows for shifting the result
        by a fixed time amount.

        Returns
        -------
        timedelta
            The time offset applied to the business day.

        See Also
        --------
        BusinessDay : Represents a single business day offset.
        CustomBusinessDay : Custom business day offset with configurable weekmask.

        Examples
        --------
        >>> bd = pd.offsets.BusinessDay()
        >>> bd.offset
        datetime.timedelta(0)

        >>> import datetime as dt
        >>> bd = pd.offsets.BusinessDay(offset=dt.timedelta(hours=2))
        >>> bd.offset
        datetime.timedelta(seconds=7200)
        """
        # Alias for backward compat
        return self._offset

    @property
    def holidays(self):
        """
        Return the holidays used for custom business day calculations.

        This property returns a tuple or list of holidays used when calculating
        business days for custom business day offsets. For non-custom business
        offsets (e.g., standard BusinessDay, BusinessHour), this will be None.

        Returns
        -------
        tuple, list, or None
            Holidays used in business day calculations, or None if no custom
            holidays are specified.

        See Also
        --------
        BusinessDay.holidays : Holidays for standard business day offset.
        BusinessHour.holidays : Holidays for standard business hour offset.
        CustomBusinessDay.holidays : Holidays for custom business day offset.
        CustomBusinessHour.holidays : Holidays for custom business hour offset.
        CustomBusinessMonthEnd.holidays : Holidays for custom business month end offset.
        CustomBusinessMonthBegin.holidays : Holidays for custom business month begin
            offset.
        CustomBusinessDay.weekmask : Weekmask for custom business day offset.
        CustomBusinessDay.calendar : Calendar for custom business day offset.

        Examples
        --------
        For standard business offsets, holidays is None:

        >>> bd = pd.offsets.BusinessDay()
        >>> bd.holidays is None
        True

        >>> bh = pd.offsets.BusinessHour()
        >>> bh.holidays is None
        True

        For custom business day with explicit holidays:

        >>> holidays = [pd.Timestamp("2023-12-25"), pd.Timestamp("2024-01-01")]
        >>> cbd = pd.offsets.CustomBusinessDay(holidays=holidays)
        >>> cbd.holidays  # doctest: +SKIP
        (Timestamp('2023-12-25 00:00:00'), Timestamp('2024-01-01 00:00:00'))

        For custom business hour with explicit holidays:

        >>> cbh = pd.offsets.CustomBusinessHour(holidays=holidays)
        >>> cbh.holidays  # doctest: +SKIP
        (Timestamp('2023-12-25 00:00:00'), Timestamp('2024-01-01 00:00:00'))

        For custom business month end with explicit holidays:

        >>> cbme = pd.offsets.CustomBusinessMonthEnd(holidays=holidays)
        >>> cbme.holidays  # doctest: +SKIP
        (Timestamp('2023-12-25 00:00:00'), Timestamp('2024-01-01 00:00:00'))

        For custom business month begin with explicit holidays:

        >>> cbmb = pd.offsets.CustomBusinessMonthBegin(holidays=holidays)
        >>> cbmb.holidays  # doctest: +SKIP
        (Timestamp('2023-12-25 00:00:00'), Timestamp('2024-01-01 00:00:00'))

        For custom business offsets with a calendar:

        >>> from pandas.tseries.holiday import USFederalHolidayCalendar
        >>> cal = USFederalHolidayCalendar()
        >>> cbd_cal = pd.offsets.CustomBusinessDay(calendar=cal)
        >>> isinstance(cbd_cal.holidays, tuple)
        True

        >>> cbh_cal = pd.offsets.CustomBusinessHour(calendar=cal)
        >>> isinstance(cbh_cal.holidays, tuple)
        True
        """
        return self._holidays

    @property
    def calendar(self):
        """
        Return the calendar used for business day calculations.

        This property returns the numpy busdaycalendar object used for
        determining valid business days. For standard business day offsets
        (e.g., BusinessDay, BusinessHour), this returns None. For custom
        business day offsets, this returns the calendar that was either
        passed directly or constructed from weekmask and holidays.

        Returns
        -------
        np.busdaycalendar or None
            The business day calendar used for calculations, or None if
            using default business day rules.

        See Also
        --------
        BusinessDay.holidays : Holidays for standard business day offset.
        CustomBusinessDay.holidays : Holidays for custom business day offset.
        CustomBusinessDay.weekmask : Weekmask for custom business day offset.

        Examples
        --------
        For standard business offsets, calendar is None:

        >>> bd = pd.offsets.BusinessDay()
        >>> bd.calendar is None
        True

        >>> bh = pd.offsets.BusinessHour()
        >>> bh.calendar is None
        True

        For custom business day with explicit holidays:

        >>> holidays = [pd.Timestamp("2023-12-25"), pd.Timestamp("2024-01-01")]
        >>> cbd = pd.offsets.CustomBusinessDay(holidays=holidays)
        >>> isinstance(cbd.calendar, np.busdaycalendar)
        True
        """
        return self._calendar

    @property
    def weekmask(self):
        """
        Return the weekmask used for custom business day calculations.

        This property returns the weekmask string that defines which days of the
        week are considered business days. For non-custom business offsets (e.g.,
        standard BusinessDay, BusinessHour), this will be None. For custom business
        day offsets, this returns the weekmask that was specified or the default
        'Mon Tue Wed Thu Fri'.

        Returns
        -------
        str or None
            String representing valid business days (e.g., 'Mon Tue Wed Thu Fri'),
            or None if using default business day rules.

        See Also
        --------
        BusinessDay.holidays : Holidays for standard business day offset.
        CustomBusinessDay.holidays : Holidays for custom business day offset.
        CustomBusinessDay.calendar : Calendar for custom business day offset.

        Examples
        --------
        For standard business offsets, weekmask is None:

        >>> bd = pd.offsets.BusinessDay()
        >>> bd.weekmask is None
        True

        >>> bh = pd.offsets.BusinessHour()
        >>> bh.weekmask is None
        True

        For custom business day with default weekmask:

        >>> cbd = pd.offsets.CustomBusinessDay()
        >>> cbd.weekmask
        'Mon Tue Wed Thu Fri'

        For custom business day with custom weekmask:

        >>> cbd = pd.offsets.CustomBusinessDay(weekmask="Mon Wed Fri")
        >>> cbd.weekmask
        'Mon Wed Fri'
        """
        return self._weekmask

    def _repr_attrs(self) -> str:
        if self._offset:
            attrs = [f"offset={repr(self._offset)}"]
        else:
            attrs = []
        out = ""
        if attrs:
            out += ": " + ", ".join(attrs)
        return out

    cpdef __setstate__(self, state):
        # We need to use a cdef/cpdef method to set the readonly _offset attribute
        if "_offset" in state:
            self._offset = state.pop("_offset")
        elif "offset" in state:
            # Older (<0.22.0) versions have offset attribute instead of _offset
            self._offset = state.pop("offset")

        if self._prefix.startswith(("C", "c")):
            # i.e. this is a Custom class
            weekmask = state.pop("weekmask")
            holidays = state.pop("holidays")
            calendar, holidays = _get_calendar(weekmask=weekmask,
                                               holidays=holidays,
                                               calendar=None)
            self._weekmask = weekmask
            self._calendar = calendar
            self._holidays = holidays

        BaseOffset.__setstate__(self, state)


cdef class BusinessDay(BusinessMixin):
    """
    DateOffset subclass representing possibly n business days.

    BusinessDay, also known as BDay, is a date offset representing a single
    business day or a number of business days. Business days exclude weekends
    (Saturday and Sunday) by default.

    Parameters
    ----------
    n : int, default 1
        The number of days represented.
    normalize : bool, default False
        Normalize start/end dates to midnight.
    offset : timedelta, default timedelta(0)
        Additional time offset applied after the business day calculation.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    You can use the parameter ``n`` to represent a shift of n business days.

    >>> ts = pd.Timestamp(2022, 12, 9, 15)
    >>> ts.strftime('%a %d %b %Y %H:%M')
    'Fri 09 Dec 2022 15:00'
    >>> (ts + pd.offsets.BusinessDay(n=5)).strftime('%a %d %b %Y %H:%M')
    'Fri 16 Dec 2022 15:00'

    Passing the parameter ``normalize`` equal to True, you shift the start
    of the next business day to midnight.

    >>> ts = pd.Timestamp(2022, 12, 9, 15)
    >>> ts + pd.offsets.BusinessDay(normalize=True)
    Timestamp('2022-12-12 00:00:00')

    Attributes
    ----------
    offset
    holidays
    calendar
    weekmask

    Methods
    -------
    None
    """
    _period_dtype_code = PeriodDtypeCode.B
    _keeps_nanosecond = True
    _prefix = "B"
    _attributes = tuple(["n", "normalize", "offset"])

    cpdef __setstate__(self, state):
        self._n = state.pop("n")
        self._normalize = state.pop("normalize")
        if "_offset" in state:
            self._offset = state.pop("_offset")
        elif "offset" in state:
            self._offset = state.pop("offset")
        self._cache = state.pop("_cache", {})

    def _offset_str(self) -> str:
        def get_str(td):
            off_str = ""
            if td.days > 0:
                off_str += str(td.days) + "D"
            if td.seconds > 0:
                s = td.seconds
                hrs = int(s / 3600)
                if hrs != 0:
                    off_str += str(hrs) + "h"
                    s -= hrs * 3600
                mts = int(s / 60)
                if mts != 0:
                    off_str += str(mts) + "Min"
                    s -= mts * 60
                if s != 0:
                    off_str += str(s) + "s"
            if td.microseconds > 0:
                off_str += str(td.microseconds) + "us"
            return off_str

        if PyDelta_Check(self._offset):
            zero = timedelta(0, 0, 0)
            if self._offset >= zero:
                off_str = "+" + get_str(self._offset)
            else:
                off_str = "-" + get_str(-self._offset)
            return off_str
        else:
            return "+" + repr(self._offset)

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        n = self._n
        wday = other.weekday()

        # avoid slowness below by operating on weeks first
        weeks = n // 5
        days = self._adjust_ndays(wday, weeks)

        result = other + timedelta(days=7 * weeks + days)
        if self._offset:
            result = result + self._offset
        return result

    def _add_timedelta(self, other: timedelta | np.timedelta64 | BaseOffset):
        if not is_any_td_scalar(other):
            return NotImplemented
        td = Timedelta(self._offset) + other
        return BusinessDay(
            self._n, offset=td.to_pytimedelta(), normalize=self._normalize
        )

    @cython.wraparound(False)
    @cython.boundscheck(False)
    cdef ndarray _shift_bdays(
        self,
        ndarray i8other,
        NPY_DATETIMEUNIT reso=NPY_DATETIMEUNIT.NPY_FR_ns,
    ):
        """
        Implementation of BusinessDay.apply_offset.

        Parameters
        ----------
        i8other : const int64_t[:]
        reso : NPY_DATETIMEUNIT, default NPY_FR_ns

        Returns
        -------
        ndarray[int64_t]
        """
        cdef:
            int64_t periods = self._n
            Py_ssize_t _, count = i8other.size
            ndarray result = cnp.PyArray_EMPTY(
                i8other.ndim, i8other.shape, cnp.NPY_INT64, 0
            )
            int64_t val, res_val, shift
            int wday
            int64_t days, weeks
            npy_datetimestruct dts
            int64_t DAY_PERIODS = periods_per_day(reso)
            cnp.broadcast mi = cnp.PyArray_MultiIterNew2(result, i8other)
            bint overflowed = False

        weeks = periods // 5

        with nogil:
            for _ in range(count):
                # Analogous to: val = i8other[i]
                val = (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 1))[0]

                if val == NPY_NAT:
                    res_val = NPY_NAT
                else:
                    pandas_datetime_to_datetimestruct(val, reso, &dts)
                    wday = dayofweek(dts.year, dts.month, dts.day)

                    days = self._adjust_ndays(wday, weeks)
                    # GH#66552 a result that wraps, or that lands exactly on
                    #  NPY_NAT and so is indistinguishable from a missing value
                    #  downstream, has to raise rather than be stored.
                    if (
                        checked_mul(weeks, 7, &shift)
                        or checked_add(shift, days, &shift)
                        or checked_mul(shift, DAY_PERIODS, &shift)
                        or checked_add(val, shift, &res_val)
                        or res_val == NPY_NAT
                    ):
                        overflowed = True
                        break

                # Analogous to: out[i] = res_val
                (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 0))[0] = res_val

                cnp.PyArray_MultiIter_NEXT(mi)

        if overflowed:
            raise OverflowError("Overflow in int64 addition")

        return result

    cdef int64_t _adjust_ndays(self, int wday, int64_t weeks) noexcept nogil:
        cdef:
            int64_t n = self._n
            int64_t days

        if n <= 0 and wday > 4:
            # roll forward
            n += 1

        n -= 5 * weeks

        # n is always >= 0 at this point
        if n == 0 and wday > 4:
            # roll back
            days = 4 - wday
        elif wday > 4:
            # roll forward
            days = (7 - wday) + (n - 1)
        elif wday + n <= 4:
            # shift by n days without leaving the current week
            days = n
        else:
            # shift by n days plus 2 to get past the weekend
            days = n + 2
        return days

    def _add_datetime_ndarray(self, dtarr: np.ndarray) -> np.ndarray:
        i8other = dtarr.view("i8")
        reso = get_unit_from_dtype(dtarr.dtype)
        res = self._shift_bdays(i8other, reso=reso)
        if self._offset:
            res = res.view(dtarr.dtype) + Timedelta(self._offset)
        return res

    @property
    def _supports_daily_offset_mask(self) -> bool:
        return not self._offset

    def _get_daily_offset_mask(self, dt64values: np.ndarray) -> np.ndarray:
        # datetime64[D] epoch (1970-01-01) is Thursday; (day_number + 3) % 7
        # gives 0=Mon, 1=Tue, ..., 4=Fri, 5=Sat, 6=Sun
        day_i8 = dt64values.astype("datetime64[D]").view("int64")
        return (day_i8 + 3) % 7 < 5

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method determines if a given timestamp falls on a business day
        (Monday through Friday). If ``normalize`` is True, it also checks that
        the time component is midnight.

        Parameters
        ----------
        dt : datetime
            Timestamp to check intersection with frequency.

        Returns
        -------
        bool
            True if the timestamp is on a business day, False otherwise.

        See Also
        --------
        tseries.offsets.BusinessDay : Represents business day offset.
        tseries.offsets.CustomBusinessDay : Represents custom business day offset.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 8, 5)
        >>> ts.day_name()
        'Friday'
        >>> pd.offsets.BusinessDay().is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 8, 6)
        >>> ts.day_name()
        'Saturday'
        >>> pd.offsets.BusinessDay().is_on_offset(ts)
        False

        With ``normalize=True``, the timestamp must also be at midnight:

        >>> ts = pd.Timestamp(2022, 8, 5, 12, 0)
        >>> pd.offsets.BusinessDay(normalize=True).is_on_offset(ts)
        False
        >>> ts = pd.Timestamp(2022, 8, 5, 0, 0)
        >>> pd.offsets.BusinessDay(normalize=True).is_on_offset(ts)
        True
        """
        if self._normalize and not _is_normalized(dt):
            return False
        return dt.weekday() < 5


cdef class BusinessHour(BusinessMixin):
    """
    DateOffset subclass representing possibly n business hours.

    BusinessHour is a date offset that advances time by a number of business
    hours. By default, business hours are from 9:00 AM to 5:00 PM on weekdays.
    The ``start`` and ``end`` parameters can be used to customize the business
    hours window, and multiple intervals can be specified by passing lists.

    Parameters
    ----------
    n : int, default 1
        The number of hours represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    start : str, time, or list of str/time, default "09:00"
        Start time of your custom business hour in 24h format.
    end : str, time, or list of str/time, default: "17:00"
        End time of your custom business hour in 24h format.
    offset : timedelta, default timedelta(0)
        Time offset to apply.

    See Also
    --------
    :class:`~pandas.tseries.offsets.CustomBusinessHour` :
        DateOffset subclass with custom weekmask and holidays.
    :class:`~pandas.tseries.offsets.BusinessDay` :
        DateOffset subclass representing possibly n business days.

    Examples
    --------
    You can use the parameter ``n`` to represent a shift of n hours.

    >>> ts = pd.Timestamp(2022, 12, 9, 8)
    >>> ts + pd.offsets.BusinessHour(n=5)
    Timestamp('2022-12-09 14:00:00')

    You can also change the start and the end of business hours.

    >>> ts = pd.Timestamp(2022, 8, 5, 16)
    >>> ts + pd.offsets.BusinessHour(start="11:00")
    Timestamp('2022-08-08 11:00:00')

    >>> from datetime import time as dt_time
    >>> ts = pd.Timestamp(2022, 8, 5, 22)
    >>> ts + pd.offsets.BusinessHour(end=dt_time(19, 0))
    Timestamp('2022-08-08 10:00:00')

    Each hour is 60 minutes of business time; any part of an hour that does
    not fit before closing continues from the next opening.

    >>> ts = pd.Timestamp(2022, 8, 5, 15, 30)
    >>> ts + pd.offsets.BusinessHour(start="09:30", end="16:00")
    Timestamp('2022-08-08 10:00:00')

    Passing the parameter ``normalize`` equal to True, you shift the start
    of the next business hour to midnight.

    >>> ts = pd.Timestamp(2022, 12, 9, 8)
    >>> ts + pd.offsets.BusinessHour(normalize=True)
    Timestamp('2022-12-09 00:00:00')

    You can divide your business day hours into several parts.

    >>> import datetime as dt
    >>> freq = pd.offsets.BusinessHour(start=["06:00", "10:00", "15:00"],
    ...                                end=["08:00", "12:00", "17:00"])
    >>> pd.date_range(dt.datetime(2022, 12, 9), dt.datetime(2022, 12, 13), freq=freq)
    DatetimeIndex(['2022-12-09 06:00:00', '2022-12-09 07:00:00',
                   '2022-12-09 10:00:00', '2022-12-09 11:00:00',
                   '2022-12-09 15:00:00', '2022-12-09 16:00:00',
                   '2022-12-12 06:00:00', '2022-12-12 07:00:00',
                   '2022-12-12 10:00:00', '2022-12-12 11:00:00',
                   '2022-12-12 15:00:00', '2022-12-12 16:00:00'],
                   dtype='datetime64[us]', freq='bh')


    Attributes
    ----------
    offset
    holidays
    calendar
    weekmask
    start
    end

    Methods
    -------
    None
    """

    _prefix = "bh"
    _anchor = 0
    _attributes = tuple(["n", "normalize", "start", "end", "offset"])
    _adjust_dst = False

    cdef readonly:
        tuple _start, _end

    @property
    def start(self):
        """
        Return the start time(s) of the business hour.

        This property returns a tuple of `datetime.time` objects representing
        the start times of business hours.

        See Also
        --------
        BusinessHour.end : Return the end time(s) of the business hour.
        CustomBusinessHour.end : Return the end time(s) of the custom business hour.

        Examples
        --------
        >>> pd.offsets.BusinessHour().start
        (datetime.time(9, 0),)
        """
        return self._start

    @property
    def end(self):
        """
        Return the end time(s) of the business hour.

        This property returns a tuple of `datetime.time` objects representing
        the end times of business hours.

        See Also
        --------
        BusinessHour.start : Return the start time(s) of the business hour.
        CustomBusinessHour.start : Return the start time(s) of the custom business hour.

        Examples
        --------
        >>> pd.offsets.BusinessHour().end
        (datetime.time(17, 0),)
        """
        return self._end

    def __init__(
            self, n=1, normalize=False, start="09:00", end="17:00", offset=timedelta(0)
    ):
        BusinessMixin.__init__(self, n, normalize, offset)

        # must be validated here to equality check
        if np.ndim(start) == 0:
            # i.e. not is_list_like
            start = [start]
        if not len(start):
            raise ValueError("Must include at least 1 start time")

        if np.ndim(end) == 0:
            # i.e. not is_list_like
            end = [end]
        if not len(end):
            raise ValueError("Must include at least 1 end time")

        start = np.array([_validate_business_time(x) for x in start])
        end = np.array([_validate_business_time(x) for x in end])

        # Validation of input
        if len(start) != len(end):
            raise ValueError("number of starting time and ending time must be the same")
        num_openings = len(start)

        # sort starting and ending time by starting time
        index = np.argsort(start)

        # convert to tuple so that start and end are hashable
        start = tuple(start[index])
        end = tuple(end[index])

        total_secs = 0
        for i in range(num_openings):
            total_secs += self._get_business_hours_by_sec(start[i], end[i])
            total_secs += self._get_business_hours_by_sec(
                end[i], start[(i + 1) % num_openings]
            )
        if total_secs != 24 * 60 * 60:
            raise ValueError(
                "invalid starting and ending time(s): "
                "opening hours should not touch or overlap with "
                "one another"
            )

        self._start = start
        self._end = end

    cpdef __setstate__(self, state):
        start = state.pop("start")
        start = (start,) if np.ndim(start) == 0 else tuple(start)
        end = state.pop("end")
        end = (end,) if np.ndim(end) == 0 else tuple(end)
        self._start = start
        self._end = end

        state.pop("kwds", {})
        state.pop("next_bday", None)
        BusinessMixin.__setstate__(self, state)

    def _repr_attrs(self) -> str:
        out = super()._repr_attrs()
        # Use python string formatting to be faster than strftime
        hours = ",".join(
            f"{st.hour:02d}:{st.minute:02d}-{en.hour:02d}:{en.minute:02d}"
            for st, en in zip(self._start, self._end, strict=True)
        )
        attrs = [f"{self._prefix}={hours}"]
        out += ": " + ", ".join(attrs)
        return out

    def _get_business_hours_by_sec(self, start, end):
        """
        Return business hours in a day by seconds.
        """
        # create dummy datetime to calculate business hours in a day
        dtstart = datetime(2014, 4, 1, start.hour, start.minute)
        day = 1 if start < end else 2
        until = datetime(2014, 4, day, end.hour, end.minute)
        return int((until - dtstart).total_seconds())

    def _get_closing_time(self, dt: datetime) -> datetime:
        """
        Get the closing time of a business hour interval by its opening time.

        Parameters
        ----------
        dt : datetime
            Opening time of a business hour interval.

        Returns
        -------
        result : datetime
            Corresponding closing time.
        """
        for i, st in enumerate(self._start):
            if st.hour == dt.hour and st.minute == dt.minute:
                return dt + timedelta(
                    seconds=self._get_business_hours_by_sec(st, self._end[i])
                )
        assert False

    @cache_readonly
    def _next_bday(self):
        """
        Used for moving to next business day.

        Returns a ``BusinessDay`` or ``CustomBusinessDay`` offset of +1 or -1
        depending on the sign of ``n``. This is used internally to advance or
        retreat to the next or previous business day when computing business
        hour offsets.

        Returns
        -------
        BusinessDay or CustomBusinessDay
            A single-day business day offset in the appropriate direction.

        """
        if self._n >= 0:
            nb_offset = 1
        else:
            nb_offset = -1
        if self._prefix.startswith(("c")):
            # CustomBusinessHour
            return CustomBusinessDay(
                n=nb_offset,
                weekmask=self._weekmask,
                holidays=self._holidays,
                calendar=self._calendar,
            )
        else:
            return BusinessDay(n=nb_offset)

    def _next_opening_time(self, other, sign=1):
        """
        If self._n and sign have the same sign, return the earliest opening time
        later than or equal to current time.
        Otherwise the latest opening time earlier than or equal to current
        time.

        Opening time always locates on BusinessDay.
        However, closing time may not if business hour extends over midnight.

        Parameters
        ----------
        other : datetime
            Current time.
        sign : int, default 1.
            Either 1 or -1. Going forward in time if it has the same sign as
            self._n. Going backward in time otherwise.

        Returns
        -------
        result : datetime
            Next opening time.
        """
        earliest_start = self._start[0]
        latest_start = self._start[-1]

        if self._n == 0:
            is_same_sign = sign > 0
        else:
            is_same_sign = self._n * sign >= 0

        if not self._next_bday.is_on_offset(other):
            # today is not business day
            other = other + sign * self._next_bday
            if is_same_sign:
                hour, minute = earliest_start.hour, earliest_start.minute
            else:
                hour, minute = latest_start.hour, latest_start.minute
        else:
            if is_same_sign:
                if latest_start < other.time():
                    # current time is after latest starting time in today
                    other = other + sign * self._next_bday
                    hour, minute = earliest_start.hour, earliest_start.minute
                else:
                    # find earliest starting time no earlier than current time
                    for st in self._start:
                        if other.time() <= st:
                            hour, minute = st.hour, st.minute
                            break
            else:
                if other.time() < earliest_start:
                    # current time is before earliest starting time in today
                    other = other + sign * self._next_bday
                    hour, minute = latest_start.hour, latest_start.minute
                else:
                    # find latest starting time no later than current time
                    for st in reversed(self._start):
                        if other.time() >= st:
                            hour, minute = st.hour, st.minute
                            break

        return datetime(other.year, other.month, other.day, hour, minute)

    def _prev_opening_time(self, other: datetime) -> datetime:
        """
        If n is positive, return the latest opening time earlier than or equal
        to current time.
        Otherwise the earliest opening time later than or equal to current
        time.

        Parameters
        ----------
        other : datetime
            Current time.

        Returns
        -------
        result : datetime
            Previous opening time.
        """
        return self._next_opening_time(other, sign=-1)

    @apply_wraps
    def rollback(self, dt: datetime) -> datetime:
        """
        Roll provided date backward to next offset only if not on offset.
        """
        if not self.is_on_offset(dt):
            if self._n >= 0:
                dt = self._prev_opening_time(dt)
            else:
                dt = self._next_opening_time(dt)
            return self._get_closing_time(dt)
        return dt

    @apply_wraps
    def rollforward(self, dt: datetime) -> datetime:
        """
        Roll provided date forward to next offset only if not on offset.
        """
        if not self.is_on_offset(dt):
            if self._n >= 0:
                return self._next_opening_time(dt)
            else:
                return self._prev_opening_time(dt)
        return dt

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        # reset timezone and nanosecond
        # other may be a Timestamp, thus not use replace
        other = datetime(
            other.year,
            other.month,
            other.day,
            other.hour,
            other.minute,
            other.second,
            other.microsecond,
        )
        n = self._n

        # adjust other to reduce number of cases to handle
        if n >= 0:
            if other.time() in self._end or not self._is_on_offset(other):
                other = self._next_opening_time(other)
        else:
            if other.time() in self._start:
                # adjustment to move to previous business day
                other = other - timedelta(seconds=1)
            if not self._is_on_offset(other):
                other = self._next_opening_time(other)
                other = self._get_closing_time(other)

        # get total business hours by sec in one business day
        businesshours = sum(
            self._get_business_hours_by_sec(st, en)
            for st, en in zip(self._start, self._end, strict=True)
        )

        bd, r = divmod(abs(n * 60), businesshours // 60)
        if n < 0:
            bd, r = -bd, -r

        # adjust by business days first
        if bd != 0:
            if self._prefix.startswith("c"):
                # GH#30593 this is a Custom offset
                skip_bd = CustomBusinessDay(
                    n=bd,
                    weekmask=self._weekmask,
                    holidays=self._holidays,
                    calendar=self._calendar,
                )
            else:
                skip_bd = BusinessDay(n=bd)
            # midnight business hour may not on BusinessDay
            if not self._next_bday.is_on_offset(other):
                prev_open = self._prev_opening_time(other)
                remain = other - prev_open
                other = prev_open + skip_bd + remain
            else:
                other = other + skip_bd

        # remaining business hours to adjust
        bhour_remain = timedelta(minutes=r)

        if n >= 0:
            while bhour_remain != timedelta(0):
                # business hour left in this business time interval
                bhour = (
                    self._get_closing_time(self._prev_opening_time(other)) - other
                )
                if bhour_remain < bhour:
                    # finish adjusting if possible
                    other += bhour_remain
                    bhour_remain = timedelta(0)
                else:
                    # go to next business time interval
                    bhour_remain -= bhour
                    other = self._next_opening_time(other + bhour)
        else:
            while bhour_remain != timedelta(0):
                # business hour left in this business time interval
                bhour = self._next_opening_time(other) - other
                if bhour_remain >= bhour:
                    # finish adjusting if possible
                    other += bhour_remain
                    bhour_remain = timedelta(0)
                else:
                    # go to next business time interval
                    bhour_remain -= bhour
                    other = self._get_closing_time(
                        self._next_opening_time(
                            other + bhour - timedelta(seconds=1)
                        )
                    )

        return other

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method determines if a given timestamp falls within business hours.
        Business hours are defined by the ``start`` and ``end`` parameters
        (default 09:00 to 17:00). The timestamp must also fall on a business day
        (Monday through Friday). If ``normalize`` is True, it also checks that
        the time component is midnight.

        Parameters
        ----------
        dt : datetime
            Timestamp to check intersection with frequency.

        Returns
        -------
        bool
            True if the timestamp is within business hours, False otherwise.

        See Also
        --------
        tseries.offsets.BusinessHour : Represents business hour offset.
        tseries.offsets.BusinessDay.is_on_offset : Check if a timestamp is on
            a business day.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 8, 5, 10)
        >>> ts.day_name()
        'Friday'
        >>> pd.offsets.BusinessHour().is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 8, 5, 20)
        >>> pd.offsets.BusinessHour().is_on_offset(ts)
        False

        >>> ts = pd.Timestamp(2022, 8, 6, 10)
        >>> ts.day_name()
        'Saturday'
        >>> pd.offsets.BusinessHour().is_on_offset(ts)
        False
        """
        if self._normalize and not _is_normalized(dt):
            return False

        if dt.tzinfo is not None:
            dt = datetime(
                dt.year, dt.month, dt.day, dt.hour, dt.minute, dt.second, dt.microsecond
            )
        # Valid bh can be on the different BusinessDay during midnight
        # Distinguish by the time spent from previous opening time
        return self._is_on_offset(dt)

    def _is_on_offset(self, dt: datetime) -> bool:
        """
        Slight speedups using calculated values.
        """
        # if self._normalize and not _is_normalized(dt):
        #     return False
        # Valid bh can be on the different BusinessDay during midnight
        # Distinguish by the time spent from previous opening time
        if self._n >= 0:
            op = self._prev_opening_time(dt)
        else:
            op = self._next_opening_time(dt)
        span = (dt - op).total_seconds()
        businesshours = 0
        for i, st in enumerate(self._start):
            if op.hour == st.hour and op.minute == st.minute:
                businesshours = self._get_business_hours_by_sec(st, self._end[i])
        if span <= businesshours:
            return True
        else:
            return False


cdef class WeekOfMonthMixin(SingleConstructorOffset):
    """
    Mixin for methods common to WeekOfMonth and LastWeekOfMonth.
    """

    cdef readonly:
        int _weekday, _week

    def __init__(self, n=1, normalize=False, weekday=0):
        BaseOffset.__init__(self, n, normalize)
        self._weekday = weekday

        if weekday < 0 or weekday > 6:
            raise ValueError(f"Day must be 0<=day<=6, got {weekday}")

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        compare_day = self._get_offset_day(other)

        months = self._n
        months = roll_convention(other.day, months, compare_day)

        shifted = shift_month(other, months, "start")
        to_day = self._get_offset_day(shifted)
        return _shift_day(shifted, to_day - shifted.day)

    @cython.wraparound(False)
    @cython.boundscheck(False)
    def _add_datetime_ndarray(self, dtarr: np.ndarray) -> np.ndarray:
        cdef:
            ndarray i8other = dtarr.view("i8")
            Py_ssize_t _, count = dtarr.size
            int64_t val, res_val
            ndarray out = cnp.PyArray_EMPTY(
                i8other.ndim, i8other.shape, cnp.NPY_INT64, 0
            )
            npy_datetimestruct dts
            int64_t months, n = self._n
            int week = self._week, weekday = self._weekday
            NPY_DATETIMEUNIT reso = get_unit_from_dtype(dtarr.dtype)
            cnp.broadcast mi = cnp.PyArray_MultiIterNew2(out, i8other)
            bint lands_on_nat = False

        try:
            with nogil:
                for _ in range(count):
                    # Analogous to: val = i8other[i]
                    val = (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 1))[0]

                    if val == NPY_NAT:
                        res_val = NPY_NAT
                    else:
                        # See also: WeekOfMonthMixin._add_datetime
                        pandas_datetime_to_datetimestruct(val, reso, &dts)
                        months = roll_convention(
                            dts.day,
                            n,
                            _week_of_month_day(dts.year, dts.month, week, weekday),
                        )
                        dts.year = year_add_months(dts, months)
                        dts.month = month_add_months(dts, months)
                        dts.day = _week_of_month_day(
                            dts.year, dts.month, week, weekday
                        )
                        res_val = npy_datetimestruct_to_datetime(reso, &dts)
                        if res_val == NPY_NAT:
                            # GH#66552 indistinguishable from a missing value
                            lands_on_nat = True
                            break

                    # Analogous to: out[i] = res_val
                    (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 0))[0] = res_val

                    cnp.PyArray_MultiIter_NEXT(mi)
        except OverflowError as err:
            # GH#66549 dts holds the unrepresentable result
            _raise_out_of_bounds(&dts, reso, err)
        if lands_on_nat:
            _raise_out_of_bounds(&dts, reso, None)

        return out

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method checks if the given timestamp falls on the expected day
        of the month for this offset. For WeekOfMonth, this is the specified
        weekday of the specified week of the month. For LastWeekOfMonth, this
        is the specified weekday of the last week of the month.

        Parameters
        ----------
        dt : datetime
            Timestamp to check intersection with frequency.

        Returns
        -------
        bool
            True if the timestamp is on the offset, False otherwise.

        See Also
        --------
        tseries.offsets.WeekOfMonth : Describes monthly dates in a specific week.
        tseries.offsets.LastWeekOfMonth : Describes monthly dates in the last week.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 3)
        >>> ts.day_name()
        'Monday'
        >>> pd.offsets.WeekOfMonth(week=0, weekday=0).is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 1, 10)
        >>> ts.day_name()
        'Monday'
        >>> pd.offsets.WeekOfMonth(week=0, weekday=0).is_on_offset(ts)
        False

        >>> pd.offsets.WeekOfMonth(week=1, weekday=0).is_on_offset(ts)
        True
        """
        if self._normalize and not _is_normalized(dt):
            return False
        return dt.day == self._get_offset_day(dt)

    @property
    def week(self) -> int:
        """
        Return the week of the month on which this offset applies.

        Returns an integer representing the week of the month (0-3) that this
        offset targets. The week is zero-indexed, where 0 corresponds to the
        first week of the month.

        Returns
        -------
        int
            An integer representing the week of the month (0-3).

        See Also
        --------
        tseries.offsets.WeekOfMonth : Describes monthly dates in a specific week.
        tseries.offsets.LastWeekOfMonth : Describes monthly dates in last week.

        Examples
        --------
        >>> pd.offsets.WeekOfMonth(week=0, weekday=0).week
        0

        >>> pd.offsets.WeekOfMonth(week=2, weekday=3).week
        2

        >>> pd.offsets.LastWeekOfMonth(weekday=0).week
        -1
        """
        return self._week

    @property
    def weekday(self) -> int:
        """
        Return the day of the week on which this offset applies.

        The weekday is represented as an integer where 0 is Monday and 6 is
        Sunday. This is the specific day of the week targeted within the
        specified week of the month.

        Returns
        -------
        int
            An integer from 0 (Monday) to 6 (Sunday) representing the day
            of the week.

        See Also
        --------
        tseries.offsets.WeekOfMonth : Describes monthly dates in a specific week.
        tseries.offsets.LastWeekOfMonth : Describes monthly dates in last week.
        tseries.offsets.Week.weekday : Return the day of the week for Week offset.

        Examples
        --------
        >>> pd.offsets.WeekOfMonth(week=0, weekday=0).weekday
        0

        >>> pd.offsets.WeekOfMonth(week=2, weekday=3).weekday
        3

        >>> pd.offsets.LastWeekOfMonth(weekday=5).weekday
        5
        """
        return self._weekday

    @property
    def rule_code(self) -> str:
        """
        Return a string representing the base frequency.

        This code is used internally to identify the frequency type and
        includes the week number and weekday information.

        See Also
        --------
        tseries.offsets.Hour.rule_code :
            Returns a string representing the base frequency of 'h'.
        tseries.offsets.Day.rule_code :
            Returns a string representing the base frequency of 'D'.

        Examples
        --------
        >>> pd.offsets.Week(5).rule_code
        'W'

        >>> pd.offsets.WeekOfMonth(n=1, week=0, weekday=0).rule_code
        'WOM-1MON'
        """
        weekday = int_to_weekday.get(self._weekday, "")
        if self._week == -1:
            # LastWeekOfMonth
            return f"{self._prefix}-{weekday}"
        return f"{self._prefix}-{self._week + 1}{weekday}"


# ----------------------------------------------------------------------
# Year-Based Offset Classes

cdef class YearOffset(SingleConstructorOffset):
    """
    DateOffset that just needs a month.
    """
    _attributes = tuple(["n", "normalize", "month"])

    _default_month: ClassVar[int]

    cdef readonly:
        int _month

    def __init__(self, n=1, normalize=False, month=None):
        BaseOffset.__init__(self, n, normalize)

        month = month if month is not None else self._default_month
        self._month = month

        if month < 1 or month > 12:
            raise ValueError("Month must go from 1 to 12")

    cpdef __setstate__(self, state):
        self._month = state.pop("month")
        self._n = state.pop("n")
        self._normalize = state.pop("normalize")
        self._cache = {}

    @property
    def month(self) -> int:
        """
        Return the month of the year on which this offset applies.

        Returns an integer representing the month (1-12) that this offset
        targets. For year-based offsets, this determines which month is used
        for calculations.

        See Also
        --------
        tseries.offsets.YearEnd : Offset to end of year.
        tseries.offsets.YearBegin : Offset to start of year.
        tseries.offsets.BYearEnd : Offset to last business day of year.
        tseries.offsets.BYearBegin : Offset to first business day of year.

        Examples
        --------
        >>> pd.offsets.BYearBegin().month
        1

        >>> pd.offsets.BYearBegin(month=6).month
        6
        """
        return self._month

    @classmethod
    def _from_name(cls, suffix=None):
        kwargs = {}
        if suffix:
            kwargs["month"] = MONTH_TO_CAL_NUM[suffix]
        return cls(**kwargs)

    @property
    def rule_code(self) -> str:
        """
        Return a string representing the base frequency.

        This code is used internally to identify the frequency type and
        includes the anchor month information.

        See Also
        --------
        tseries.offsets.Hour.rule_code :
            Returns a string representing the base frequency of 'h'.
        tseries.offsets.Day.rule_code :
            Returns a string representing the base frequency of 'D'.

        Examples
        --------
        >>> pd.tseries.offsets.YearBegin(n=1, month=2).rule_code
        'YS-FEB'

        >>> pd.tseries.offsets.YearEnd(n=1, month=6).rule_code
        'YE-JUN'
        """
        month = MONTH_ALIASES[self._month]
        return f"{self._prefix}-{month}"

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method checks if a given datetime falls on a valid year
        boundary as defined by this offset.

        Parameters
        ----------
        dt : datetime
            Timestamp to check intersections with frequency.

        Returns
        -------
        bool
            True if the timestamp is on the offset, False otherwise.

        See Also
        --------
        YearEnd.is_on_offset : Check if a timestamp is at the end of a year.
        YearBegin.is_on_offset : Check if a timestamp is at the start of a year.
        BYearEnd.is_on_offset : Check if a timestamp is at the end of a
            business year.
        BYearBegin.is_on_offset : Check if a timestamp is at the start of a
            business year.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq = pd.offsets.YearBegin()
        >>> freq.is_on_offset(ts)
        True

        >>> freq = pd.offsets.BYearBegin()
        >>> freq.is_on_offset(ts)
        False

        >>> ts = pd.Timestamp(2022, 1, 3)
        >>> freq.is_on_offset(ts)
        True
        """
        if self._normalize and not _is_normalized(dt):
            return False
        return dt.month == self._month and dt.day == self._get_offset_day(dt)

    def _get_offset_day(self, other: datetime) -> int:
        # override BaseOffset method to use self._month instead of other.month
        cdef:
            npy_datetimestruct dts
        _dt_to_dtstruct(other, &dts)
        dts.month = self._month
        return get_day_of_month(&dts, _str_to_day_opt(self._day_opt))

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        years = roll_qtrday(other, self._n, self._month, self._day_opt, modby=12)
        months = years * 12 + (self._month - other.month)
        return shift_month(other, months, self._day_opt)

    def _add_datetime_ndarray(self, dtarr: np.ndarray) -> np.ndarray:
        reso = get_unit_from_dtype(dtarr.dtype)
        shifted = shift_quarters(
            dtarr.view("i8"), self._n, self._month, self._day_opt, modby=12, reso=reso
        )
        return shifted


cdef class BYearEnd(YearOffset):
    """
    DateOffset increments between the last business day of the year.

    This offset moves dates to the last business day of the specified month
    (default December), skipping weekends.

    Parameters
    ----------
    n : int, default 1
        The number of years represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    month : int, default 12
        A specific integer for the month of the year.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> from pandas.tseries.offsets import BYearEnd
    >>> ts = pd.Timestamp('2020-05-24 05:01:15')
    >>> ts - BYearEnd()
    Timestamp('2019-12-31 05:01:15')
    >>> ts + BYearEnd()
    Timestamp('2020-12-31 05:01:15')
    >>> ts + BYearEnd(3)
    Timestamp('2022-12-30 05:01:15')
    >>> ts + BYearEnd(-3)
    Timestamp('2017-12-29 05:01:15')
    >>> ts + BYearEnd(month=11)
    Timestamp('2020-11-30 05:01:15')

    Attributes
    ----------
    month

    Methods
    -------
    None
    """

    _outputName = "BusinessYearEnd"
    _default_month = 12
    _prefix = "BYE"
    _day_opt = "business_end"


cdef class BYearBegin(YearOffset):
    """
    DateOffset increments between the first business day of the year.

    This offset moves dates to the first business day of the specified month
    (default January), skipping weekends.

    Parameters
    ----------
    n : int, default 1
        The number of years represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    month : int, default 1
        A specific integer for the month of the year.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> from pandas.tseries.offsets import BYearBegin
    >>> ts = pd.Timestamp('2020-05-24 05:01:15')
    >>> ts + BYearBegin()
    Timestamp('2021-01-01 05:01:15')
    >>> ts - BYearBegin()
    Timestamp('2020-01-01 05:01:15')
    >>> ts + BYearBegin(-1)
    Timestamp('2020-01-01 05:01:15')
    >>> ts + BYearBegin(2)
    Timestamp('2022-01-03 05:01:15')
    >>> ts + BYearBegin(month=11)
    Timestamp('2020-11-02 05:01:15')

    Attributes
    ----------
    month

    Methods
    -------
    None
    """

    _outputName = "BusinessYearBegin"
    _default_month = 1
    _prefix = "BYS"
    _day_opt = "business_start"


cdef class YearEnd(YearOffset):
    """
    DateOffset increments between calendar year end dates.

    YearEnd goes to the next date which is the end of the year.

    Parameters
    ----------
    n : int, default 1
        The number of years represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    month : int, default 12
        A specific integer for the month of the year.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.YearEnd()
    Timestamp('2022-12-31 00:00:00')

    >>> ts = pd.Timestamp(2022, 12, 31)
    >>> ts + pd.offsets.YearEnd()
    Timestamp('2023-12-31 00:00:00')

    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.YearEnd(month=2)
    Timestamp('2022-02-28 00:00:00')

    If you want to get the end of the current year:

    >>> ts = pd.Timestamp(2022, 12, 31)
    >>> pd.offsets.YearEnd().rollforward(ts)
    Timestamp('2022-12-31 00:00:00')

    Attributes
    ----------
    month

    Methods
    -------
    None
    """

    _default_month = 12
    _prefix = "YE"
    _day_opt = "end"

    cdef readonly:
        int _period_dtype_code

    def __init__(self, n=1, normalize=False, month=None):
        # Because YearEnd can be the freq for a Period, define its
        #  _period_dtype_code at construction for performance
        YearOffset.__init__(self, n, normalize, month)
        self._period_dtype_code = PeriodDtypeCode.A + self._month % 12


cdef class YearBegin(YearOffset):
    """
    DateOffset increments between calendar year begin dates.

    YearBegin goes to the next date which is the start of the year.

    Parameters
    ----------
    n : int, default 1
        The number of years represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    month : int, default 1
        A specific integer for the month of the year.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 12, 1)
    >>> ts + pd.offsets.YearBegin()
    Timestamp('2023-01-01 00:00:00')

    >>> ts = pd.Timestamp(2023, 1, 1)
    >>> ts + pd.offsets.YearBegin()
    Timestamp('2024-01-01 00:00:00')

    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.YearBegin(month=2)
    Timestamp('2022-02-01 00:00:00')

    If you want to get the start of the current year:

    >>> ts = pd.Timestamp(2023, 1, 1)
    >>> pd.offsets.YearBegin().rollback(ts)
    Timestamp('2023-01-01 00:00:00')

    Attributes
    ----------
    month

    Methods
    -------
    None
    """

    _default_month = 1
    _prefix = "YS"
    _day_opt = "start"


# ----------------------------------------------------------------------
# Quarter-Based Offset Classes

cdef class QuarterOffset(SingleConstructorOffset):
    _attributes = tuple(["n", "normalize", "startingMonth"])
    # TODO: Consider combining QuarterOffset and YearOffset __init__ at some
    #       point.  Also apply_index, is_on_offset, rule_code if
    #       startingMonth vs month attr names are resolved

    _default_starting_month: ClassVar[int]
    _from_name_starting_month: ClassVar[int]

    cdef readonly:
        int _startingMonth

    def __init__(self, n=1, normalize=False, startingMonth=None):
        BaseOffset.__init__(self, n, normalize)

        if startingMonth is None:
            startingMonth = self._default_starting_month
        self._startingMonth = startingMonth

    cpdef __setstate__(self, state):
        self._startingMonth = state.pop("startingMonth")
        self._n = state.pop("n")
        self._normalize = state.pop("normalize")

    @property
    def startingMonth(self) -> int:
        """
        Return the month of the year that anchors the quarters.

        For the ``*Begin`` offsets this is a month in which a quarter starts, so
        ``startingMonth=1`` anchors on January 1, April 1, July 1 and October 1.
        For the ``*End`` offsets it is a month in which a quarter *ends*, so
        ``startingMonth=1`` anchors on January 31, April 30, July 31 and
        October 31.

        See Also
        --------
        QuarterOffset.rule_code : Return the rule code for the quarter offset.
        HalfYearOffset.startingMonth : Similar property for half-year-based offsets.

        Examples
        --------
        A ``*Begin`` offset starts its quarters in ``startingMonth``:

        >>> pd.offsets.QuarterBegin(startingMonth=2).startingMonth
        2

        >>> pd.Timestamp("2022-01-15") + pd.offsets.QuarterBegin(startingMonth=2)
        Timestamp('2022-02-01 00:00:00')

        An ``*End`` offset ends its quarters in ``startingMonth``:

        >>> pd.offsets.QuarterEnd(startingMonth=2).startingMonth
        2

        >>> pd.Timestamp("2022-01-15") + pd.offsets.QuarterEnd(startingMonth=2)
        Timestamp('2022-02-28 00:00:00')
        """
        return self._startingMonth

    @classmethod
    def _from_name(cls, suffix=None):
        kwargs = {}
        if suffix:
            kwargs["startingMonth"] = MONTH_TO_CAL_NUM[suffix]
        else:
            if cls._from_name_starting_month is not None:
                kwargs["startingMonth"] = cls._from_name_starting_month
        return cls(**kwargs)

    @property
    def rule_code(self) -> str:
        """
        Return a string representing the frequency with month suffix.

        This property generates a rule code string that combines the offset's
        prefix with the abbreviated month name of the starting month.

        Returns
        -------
        str
            Rule code string with format 'PREFIX-MONTH', where PREFIX is the
            offset's frequency abbreviation and MONTH is the three-letter
            abbreviation of the starting month.

        See Also
        --------
        BQuarterBegin.rule_code : Rule code for business quarter begin offset.
        BQuarterEnd.rule_code : Rule code for business quarter end offset.
        QuarterBegin.rule_code : Rule code for quarter begin offset.
        QuarterEnd.rule_code : Rule code for quarter end offset.
        FY5253Quarter.get_rule_code_suffix : Suffix component of rule code for
            FY5253Quarter.
        FY5253.get_rule_code_suffix : Suffix component of rule code for FY5253.

        Examples
        --------
        Business quarter begin with different starting months:

        >>> bqb = pd.offsets.BQuarterBegin(startingMonth=1)
        >>> bqb.rule_code
        'BQS-JAN'

        >>> bqb = pd.offsets.BQuarterBegin(startingMonth=2)
        >>> bqb.rule_code
        'BQS-FEB'

        >>> bqb = pd.offsets.BQuarterBegin(startingMonth=3)
        >>> bqb.rule_code
        'BQS-MAR'

        Business quarter end with different starting months:

        >>> bqe = pd.offsets.BQuarterEnd(startingMonth=1)
        >>> bqe.rule_code
        'BQE-JAN'

        >>> bqe = pd.offsets.BQuarterEnd(startingMonth=12)
        >>> bqe.rule_code
        'BQE-DEC'

        Quarter begin with different starting months:

        >>> qb = pd.offsets.QuarterBegin(startingMonth=1)
        >>> qb.rule_code
        'QS-JAN'

        >>> qb = pd.offsets.QuarterBegin(startingMonth=3)
        >>> qb.rule_code
        'QS-MAR'

        Quarter end with different starting months:

        >>> qe = pd.offsets.QuarterEnd(startingMonth=1)
        >>> qe.rule_code
        'QE-JAN'

        >>> qe = pd.offsets.QuarterEnd(startingMonth=3)
        >>> qe.rule_code
        'QE-MAR'
        """
        month = MONTH_ALIASES[self._startingMonth]
        return f"{self._prefix}-{month}"

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method checks if the given datetime falls on a quarter boundary
        as defined by the offset's ``startingMonth`` and day option.

        Parameters
        ----------
        dt : datetime
            Timestamp to check intersections with frequency.

        Returns
        -------
        bool
            True if the timestamp is on the offset, False otherwise.

        See Also
        --------
        QuarterOffset : Parent class with quarterly offset logic.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq = pd.offsets.BQuarterBegin()
        >>> freq.is_on_offset(ts)
        False
        >>> ts = pd.Timestamp(2022, 3, 1)
        >>> freq.is_on_offset(ts)
        True
        """
        if self._normalize and not _is_normalized(dt):
            return False
        mod_month = (dt.month - self._startingMonth) % 3
        return mod_month == 0 and dt.day == self._get_offset_day(dt)

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        # months_since: find the calendar quarter containing other.month,
        # e.g. if other.month == 8, the calendar quarter is [Jul, Aug, Sep].
        # Then find the month in that quarter containing an is_on_offset date for
        # self.  `months_since` is the number of months to shift other.month
        # to get to this on-offset month.
        months_since = other.month % 3 - self._startingMonth % 3
        qtrs = roll_qtrday(
            other, self._n, self._startingMonth, day_opt=self._day_opt, modby=3
        )
        months = qtrs * 3 - months_since
        return shift_month(other, months, self._day_opt)

    def _add_datetime_ndarray(self, dtarr: np.ndarray) -> np.ndarray:
        reso = get_unit_from_dtype(dtarr.dtype)
        shifted = shift_quarters(
            dtarr.view("i8"),
            self._n,
            self._startingMonth,
            self._day_opt,
            modby=3,
            reso=reso,
        )
        return shifted


cdef class BQuarterEnd(QuarterOffset):
    """
    DateOffset increments between the last business day of each Quarter.

    startingMonth = 1 corresponds to dates like 1/31/2007, 4/30/2007, ...
    startingMonth = 2 corresponds to dates like 2/28/2007, 5/31/2007, ...
    startingMonth = 3 corresponds to dates like 3/30/2007, 6/29/2007, ...

    Parameters
    ----------
    n : int, default 1
        The number of quarters represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    startingMonth : int, default 3
        The month of the year in which quarters end.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> from pandas.tseries.offsets import BQuarterEnd
    >>> ts = pd.Timestamp('2020-05-24 05:01:15')
    >>> ts + BQuarterEnd()
    Timestamp('2020-06-30 05:01:15')
    >>> ts + BQuarterEnd(2)
    Timestamp('2020-09-30 05:01:15')
    >>> ts + BQuarterEnd(1, startingMonth=2)
    Timestamp('2020-05-29 05:01:15')
    >>> ts + BQuarterEnd(startingMonth=2)
    Timestamp('2020-05-29 05:01:15')

    Attributes
    ----------
    startingMonth

    Methods
    -------
    None
    """
    _output_name = "BusinessQuarterEnd"
    _default_starting_month = 3
    _from_name_starting_month = 12
    _prefix = "BQE"
    _day_opt = "business_end"


cdef class BQuarterBegin(QuarterOffset):
    """
    DateOffset increments between the first business day of each Quarter.

    startingMonth = 1 corresponds to dates like 1/01/2007, 4/01/2007, ...
    startingMonth = 2 corresponds to dates like 2/01/2007, 5/01/2007, ...
    startingMonth = 3 corresponds to dates like 3/01/2007, 6/01/2007, ...

    Parameters
    ----------
    n : int, default 1
        The number of quarters represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    startingMonth : int, default 3
        The month of the year in which quarters start.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> from pandas.tseries.offsets import BQuarterBegin
    >>> ts = pd.Timestamp('2020-05-24 05:01:15')
    >>> ts + BQuarterBegin()
    Timestamp('2020-06-01 05:01:15')
    >>> ts + BQuarterBegin(2)
    Timestamp('2020-09-01 05:01:15')
    >>> ts + BQuarterBegin(startingMonth=2)
    Timestamp('2020-08-03 05:01:15')
    >>> ts + BQuarterBegin(-1)
    Timestamp('2020-03-02 05:01:15')

    Attributes
    ----------
    startingMonth

    Methods
    -------
    None
    """
    _output_name = "BusinessQuarterBegin"
    _default_starting_month = 3
    _from_name_starting_month = 1
    _prefix = "BQS"
    _day_opt = "business_start"


cdef class QuarterEnd(QuarterOffset):
    """
    DateOffset increments between Quarter end dates.

    startingMonth = 1 corresponds to dates like 1/31/2007, 4/30/2007, ...
    startingMonth = 2 corresponds to dates like 2/28/2007, 5/31/2007, ...
    startingMonth = 3 corresponds to dates like 3/31/2007, 6/30/2007, ...

    Parameters
    ----------
    n : int, default 1
        The number of quarters represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    startingMonth : int, default 3
        The month of the year in which quarters end.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.QuarterEnd()
    Timestamp('2022-03-31 00:00:00')

    Attributes
    ----------
    startingMonth

    Methods
    -------
    None
    """
    _default_starting_month = 3
    _prefix = "QE"
    _day_opt = "end"

    cdef readonly:
        int _period_dtype_code

    def __init__(self, n=1, normalize=False, startingMonth=None):
        # Because QuarterEnd can be the freq for a Period, define its
        #  _period_dtype_code at construction for performance
        QuarterOffset.__init__(self, n, normalize, startingMonth)
        self._period_dtype_code = PeriodDtypeCode.Q_DEC + self._startingMonth % 12


cdef class QuarterBegin(QuarterOffset):
    """
    DateOffset increments between Quarter start dates.

    startingMonth = 1 corresponds to dates like 1/01/2007, 4/01/2007, ...
    startingMonth = 2 corresponds to dates like 2/01/2007, 5/01/2007, ...
    startingMonth = 3 corresponds to dates like 3/01/2007, 6/01/2007, ...

    Parameters
    ----------
    n : int, default 1
        The number of quarters represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    startingMonth : int, default 3
        The month of the year in which quarters start.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.QuarterBegin()
    Timestamp('2022-03-01 00:00:00')

    Attributes
    ----------
    startingMonth

    Methods
    -------
    None
    """
    _default_starting_month = 3
    _from_name_starting_month = 1
    _prefix = "QS"
    _day_opt = "start"


# ----------------------------------------------------------------------
# HalfYear-Based Offset Classes

cdef class HalfYearOffset(SingleConstructorOffset):
    _attributes = tuple(["n", "normalize", "startingMonth"])
    # TODO: Consider combining HalfYearOffset, QuarterOffset and YearOffset

    _default_starting_month: ClassVar[int]
    _from_name_starting_month: ClassVar[int]

    cdef readonly:
        int _startingMonth

    def __init__(self, n=1, normalize=False, startingMonth=None):
        BaseOffset.__init__(self, n, normalize)

        if startingMonth is None:
            startingMonth = self._default_starting_month
        self._startingMonth = startingMonth

    cpdef __setstate__(self, state):
        self._startingMonth = state.pop("startingMonth")
        self._n = state.pop("n")
        self._normalize = state.pop("normalize")

    @property
    def startingMonth(self) -> int:
        """
        Return the month of the year that anchors the half-years.

        For the ``*Begin`` offsets this is a month in which a half-year starts, so
        ``startingMonth=1`` anchors on January 1 and July 1. For the ``*End``
        offsets it is a month in which a half-year *ends*, so ``startingMonth=1``
        anchors on January 31 and July 31.

        See Also
        --------
        HalfYearOffset.rule_code : Return the rule code for the half-year offset.
        QuarterOffset.startingMonth : Similar property for quarter-based offsets.

        Examples
        --------
        A ``*Begin`` offset starts its half-years in ``startingMonth``:

        >>> pd.offsets.HalfYearBegin(startingMonth=2).startingMonth
        2

        >>> pd.Timestamp("2022-01-15") + pd.offsets.HalfYearBegin(startingMonth=2)
        Timestamp('2022-02-01 00:00:00')

        An ``*End`` offset ends its half-years in ``startingMonth``:

        >>> pd.offsets.HalfYearEnd(startingMonth=2).startingMonth
        2

        >>> pd.Timestamp("2022-01-15") + pd.offsets.HalfYearEnd(startingMonth=2)
        Timestamp('2022-02-28 00:00:00')
        """
        return self._startingMonth

    @classmethod
    def _from_name(cls, suffix=None):
        kwargs = {}
        if suffix:
            kwargs["startingMonth"] = MONTH_TO_CAL_NUM[suffix]
        else:
            if cls._from_name_starting_month is not None:
                kwargs["startingMonth"] = cls._from_name_starting_month
        return cls(**kwargs)

    @property
    def rule_code(self) -> str:
        """
        Return a string representing the frequency with month suffix.

        This property generates a rule code string that combines the offset's
        prefix with the abbreviated month name of the starting month.

        See Also
        --------
        FY5253Quarter.get_rule_code_suffix : Return the suffix component of the rule
            code for FY5253Quarter.
        FY5253.get_rule_code_suffix : Return the suffix component of the rule code for
            FY5253.

        Examples
        --------
        >>> offset = pd.offsets.BHalfYearEnd(startingMonth=6)
        >>> offset.rule_code
        'BHYE-JUN'
        """
        month = MONTH_ALIASES[self._startingMonth]
        return f"{self._prefix}-{month}"

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method checks if a given datetime falls on a valid half-year
        boundary as defined by this offset.

        Parameters
        ----------
        dt : datetime
            Timestamp to check intersections with frequency.

        Returns
        -------
        bool
            True if the timestamp is on the offset, False otherwise.

        See Also
        --------
        HalfYearEnd.is_on_offset : Check if a timestamp is at the end of a
            half-year.
        HalfYearBegin.is_on_offset : Check if a timestamp is at the start of a
            half-year.
        BHalfYearEnd.is_on_offset : Check if a timestamp is at the end of a
            business half-year.
        BHalfYearBegin.is_on_offset : Check if a timestamp is at the start of a
            business half-year.

        Examples
        --------
        >>> freq = pd.offsets.BHalfYearBegin()
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq.is_on_offset(ts)
        False

        >>> ts = pd.Timestamp(2022, 1, 3)
        >>> freq.is_on_offset(ts)
        True
        """
        if self._normalize and not _is_normalized(dt):
            return False
        mod_month = (dt.month - self._startingMonth) % 6
        return mod_month == 0 and dt.day == self._get_offset_day(dt)

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        # months_since: find the calendar half containing other.month,
        # e.g. if other.month == 8, the calendar half is [Jul, Aug, Sep, ..., Dec].
        # Then find the month in that half containing an is_on_offset date for
        # self.  `months_since` is the number of months to shift other.month
        # to get to this on-offset month.
        months_since = other.month % 6 - self._startingMonth % 6
        hlvs = roll_qtrday(
            other, self._n, self._startingMonth, day_opt=self._day_opt, modby=6
        )
        months = hlvs * 6 - months_since
        return shift_month(other, months, self._day_opt)

    def _add_datetime_ndarray(self, dtarr: np.ndarray) -> np.ndarray:
        reso = get_unit_from_dtype(dtarr.dtype)
        shifted = shift_quarters(
            dtarr.view("i8"),
            self._n,
            self._startingMonth,
            self._day_opt,
            modby=6,
            reso=reso,
        )
        return shifted


cdef class BHalfYearEnd(HalfYearOffset):
    """
    DateOffset increments between the last business day of each half-year.

    startingMonth = 1 corresponds to dates like 1/31/2007, 7/31/2007, ...
    startingMonth = 2 corresponds to dates like 2/28/2007, 8/31/2007, ...
    startingMonth = 6 corresponds to dates like 6/30/2007, 12/31/2007, ...

    Parameters
    ----------
    n : int, default 1
        The number of half-years represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    startingMonth : int, default 6
        The month of the year in which half-years end.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> from pandas.tseries.offsets import BHalfYearEnd
    >>> ts = pd.Timestamp('2020-05-24 05:01:15')
    >>> ts + BHalfYearEnd()
    Timestamp('2020-06-30 05:01:15')
    >>> ts + BHalfYearEnd(2)
    Timestamp('2020-12-31 05:01:15')
    >>> ts + BHalfYearEnd(1, startingMonth=2)
    Timestamp('2020-08-31 05:01:15')
    >>> ts + BHalfYearEnd(startingMonth=2)
    Timestamp('2020-08-31 05:01:15')

    Attributes
    ----------
    startingMonth

    Methods
    -------
    None
    """
    _output_name = "BusinessHalfYearEnd"
    _default_starting_month = 6
    _from_name_starting_month = 12
    _prefix = "BHYE"
    _day_opt = "business_end"


cdef class BHalfYearBegin(HalfYearOffset):
    """
    DateOffset increments between the first business day of each half-year.

    startingMonth = 1 corresponds to dates like 1/01/2007, 7/01/2007, ...
    startingMonth = 2 corresponds to dates like 2/01/2007, 8/01/2007, ...
    startingMonth = 3 corresponds to dates like 3/01/2007, 9/01/2007, ...

    Parameters
    ----------
    n : int, default 1
        The number of half-years represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    startingMonth : int, default 1
        The month of the year in which half-years start.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> from pandas.tseries.offsets import BHalfYearBegin
    >>> ts = pd.Timestamp('2020-05-24 05:01:15')
    >>> ts + BHalfYearBegin()
    Timestamp('2020-07-01 05:01:15')
    >>> ts + BHalfYearBegin(2)
    Timestamp('2021-01-01 05:01:15')
    >>> ts + BHalfYearBegin(startingMonth=2)
    Timestamp('2020-08-03 05:01:15')
    >>> ts + BHalfYearBegin(-1)
    Timestamp('2020-01-01 05:01:15')

    Attributes
    ----------
    startingMonth

    Methods
    -------
    None
    """
    _output_name = "BusinessHalfYearBegin"
    _default_starting_month = 1
    _from_name_starting_month = 1
    _prefix = "BHYS"
    _day_opt = "business_start"


cdef class HalfYearEnd(HalfYearOffset):
    """
    DateOffset increments between half-year end dates.

    startingMonth = 1 corresponds to dates like 1/31/2007, 7/31/2007, ...
    startingMonth = 2 corresponds to dates like 2/28/2007, 8/31/2007, ...
    startingMonth = 6 corresponds to dates like 6/30/2007, 12/31/2007, ...

    Parameters
    ----------
    n : int, default 1
        The number of half-years represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    startingMonth : int, default 6
        The month of the year in which half-years end.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.HalfYearEnd()
    Timestamp('2022-06-30 00:00:00')

    Attributes
    ----------
    startingMonth

    Methods
    -------
    None
    """
    _default_starting_month = 6
    _from_name_starting_month = 12
    _prefix = "HYE"
    _day_opt = "end"


cdef class HalfYearBegin(HalfYearOffset):
    """
    DateOffset increments between half-year start dates.

    startingMonth = 1 corresponds to dates like 1/01/2007, 7/01/2007, ...
    startingMonth = 2 corresponds to dates like 2/01/2007, 8/01/2007, ...
    startingMonth = 3 corresponds to dates like 3/01/2007, 9/01/2007, ...

    Parameters
    ----------
    n : int, default 1
        The number of half-years represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    startingMonth : int, default 1
        The month of the year in which half-years start.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 2, 1)
    >>> ts + pd.offsets.HalfYearBegin()
    Timestamp('2022-07-01 00:00:00')

    Attributes
    ----------
    startingMonth

    Methods
    -------
    None
    """
    _default_starting_month = 1
    _from_name_starting_month = 1
    _prefix = "HYS"
    _day_opt = "start"


# ----------------------------------------------------------------------
# Month-Based Offset Classes

cdef class MonthOffset(SingleConstructorOffset):
    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method determines if a given timestamp aligns with the specific
        day of the month defined by this offset. For month-based offsets,
        it checks whether the timestamp's day matches the expected day
        according to the offset's configuration (e.g., start of month,
        end of month, or first/last business day).

        Parameters
        ----------
        dt : datetime
            Timestamp to check intersection with frequency.

        Returns
        -------
        bool
            True if the timestamp is on the offset, False otherwise.

        See Also
        --------
        tseries.offsets.MonthBegin : DateOffset of one month at beginning.
        tseries.offsets.MonthEnd : DateOffset of one month end.
        tseries.offsets.BusinessMonthBegin : DateOffset of one month at the first
            business day.
        tseries.offsets.BusinessMonthEnd : DateOffset of one month at the last
            business day.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> pd.offsets.MonthBegin().is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 1, 15)
        >>> pd.offsets.MonthBegin().is_on_offset(ts)
        False

        >>> ts = pd.Timestamp(2022, 1, 31)
        >>> pd.offsets.MonthEnd().is_on_offset(ts)
        True
        """
        if self._normalize and not _is_normalized(dt):
            return False
        return dt.day == self._get_offset_day(dt)

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        compare_day = self._get_offset_day(other)
        n = roll_convention(other.day, self._n, compare_day)
        return shift_month(other, n, self._day_opt)

    def _add_datetime_ndarray(self, dtarr: np.ndarray) -> np.ndarray:
        reso = get_unit_from_dtype(dtarr.dtype)
        shifted = shift_months(dtarr.view("i8"), self._n, self._day_opt, reso=reso)
        return shifted

    cpdef __setstate__(self, state):
        state.pop("_use_relativedelta", False)
        state.pop("offset", None)
        state.pop("_offset", None)
        state.pop("kwds", {})

        BaseOffset.__setstate__(self, state)


cdef class MonthEnd(MonthOffset):
    """
    DateOffset of one month end.

    MonthEnd goes to the next date which is an end of the month.

    Parameters
    ----------
    n : int, default 1
        The number of months represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 1, 30)
    >>> ts + pd.offsets.MonthEnd()
    Timestamp('2022-01-31 00:00:00')

    >>> ts = pd.Timestamp(2022, 1, 31)
    >>> ts + pd.offsets.MonthEnd()
    Timestamp('2022-02-28 00:00:00')

    If you want to get the end of the current month:

    >>> ts = pd.Timestamp(2022, 1, 31)
    >>> pd.offsets.MonthEnd().rollforward(ts)
    Timestamp('2022-01-31 00:00:00')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    _period_dtype_code = PeriodDtypeCode.M
    _prefix = "ME"
    _day_opt = "end"


cdef class MonthBegin(MonthOffset):
    """
    DateOffset of one month at beginning.

    MonthBegin goes to the next date which is a start of the month.

    Parameters
    ----------
    n : int, default 1
        The number of months represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 11, 30)
    >>> ts + pd.offsets.MonthBegin()
    Timestamp('2022-12-01 00:00:00')

    >>> ts = pd.Timestamp(2022, 12, 1)
    >>> ts + pd.offsets.MonthBegin()
    Timestamp('2023-01-01 00:00:00')

    If you want to get the start of the current month:

    >>> ts = pd.Timestamp(2022, 12, 1)
    >>> pd.offsets.MonthBegin().rollback(ts)
    Timestamp('2022-12-01 00:00:00')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    _prefix = "MS"
    _day_opt = "start"


cdef class BusinessMonthEnd(MonthOffset):
    """
    DateOffset increments between the last business day of the month.

    BusinessMonthEnd goes to the next date which is the last business day of the month.

    Parameters
    ----------
    n : int, default 1
        The number of months represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 11, 29)
    >>> ts + pd.offsets.BMonthEnd()
    Timestamp('2022-11-30 00:00:00')

    >>> ts = pd.Timestamp(2022, 11, 30)
    >>> ts + pd.offsets.BMonthEnd()
    Timestamp('2022-12-30 00:00:00')

    If you want to get the end of the current business month:

    >>> ts = pd.Timestamp(2022, 11, 30)
    >>> pd.offsets.BMonthEnd().rollforward(ts)
    Timestamp('2022-11-30 00:00:00')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    _prefix = "BME"
    _day_opt = "business_end"


cdef class BusinessMonthBegin(MonthOffset):
    """
    DateOffset of one month at the first business day.

    BusinessMonthBegin goes to the next date which is the first business day
    of the month.

    Parameters
    ----------
    n : int, default 1
        The number of months represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 11, 30)
    >>> ts + pd.offsets.BMonthBegin()
    Timestamp('2022-12-01 00:00:00')

    >>> ts = pd.Timestamp(2022, 12, 1)
    >>> ts + pd.offsets.BMonthBegin()
    Timestamp('2023-01-02 00:00:00')

    If you want to get the start of the current business month:

    >>> ts = pd.Timestamp(2022, 12, 1)
    >>> pd.offsets.BMonthBegin().rollback(ts)
    Timestamp('2022-12-01 00:00:00')

    Attributes
    ----------
    None

    Methods
    -------
    None
    """
    _prefix = "BMS"
    _day_opt = "business_start"


# ---------------------------------------------------------------------
# Semi-Month Based Offsets

cdef class SemiMonthOffset(SingleConstructorOffset):
    _default_day_of_month = 15
    _min_day_of_month = 2
    _attributes = tuple(["n", "normalize", "day_of_month"])

    cdef readonly:
        int _day_of_month

    @property
    def day_of_month(self):
        """
        Return the day of the month for the semi-monthly offset.

        This specifies the day of the month on which the offset falls,
        in addition to the start (1st) or end (last day) of the month.

        See Also
        --------
        SemiMonthBegin : Offset at the start of the month and mid-month.
        SemiMonthEnd : Offset at mid-month and end of month.

        Examples
        --------
        >>> pd.offsets.SemiMonthBegin().day_of_month
        15

        >>> pd.offsets.SemiMonthBegin(day_of_month=20).day_of_month
        20
        """
        return self._day_of_month

    def __init__(self, n=1, normalize=False, day_of_month=None):
        BaseOffset.__init__(self, n, normalize)

        if day_of_month is None:
            day_of_month = self._default_day_of_month

        self._day_of_month = int(day_of_month)
        if not self._min_day_of_month <= self._day_of_month <= 27:
            raise ValueError(
                "day_of_month must be "
                f"{self._min_day_of_month}<=day_of_month<=27, "
                f"got {self._day_of_month}"
            )

    cpdef __setstate__(self, state):
        self._n = state.pop("n")
        self._normalize = state.pop("normalize")
        self._day_of_month = state.pop("day_of_month")

    @classmethod
    def _from_name(cls, suffix=None):
        return cls(day_of_month=suffix)

    @property
    def rule_code(self) -> str:
        """
        Return a string representing the base frequency.

        This returns the frequency code with the day of month suffix,
        such as "SMS-15" for SemiMonthBegin or "SME-15" for SemiMonthEnd.

        See Also
        --------
        tseries.offsets.SemiMonthBegin : Two DateOffset's per month repeating on
            the first day of the month & day_of_month.
        tseries.offsets.SemiMonthEnd : Two DateOffset's per month repeating on
            the last day of the month & day_of_month.

        Examples
        --------
        >>> pd.offsets.SemiMonthBegin().rule_code
        'SMS-15'

        >>> pd.offsets.SemiMonthEnd().rule_code
        'SME-15'

        >>> pd.offsets.SemiMonthBegin(day_of_month=10).rule_code
        'SMS-10'
        """
        suffix = f"-{self._day_of_month}"
        return self._prefix + suffix

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        is_start = isinstance(self, SemiMonthBegin)

        # shift `other` to self._day_of_month, incrementing `n` if necessary
        n = roll_convention(other.day, self._n, self._day_of_month)

        days_in_month = get_days_in_month(other.year, other.month)
        # For SemiMonthBegin on other.day == 1 and
        # SemiMonthEnd on other.day == days_in_month,
        # shifting `other` to `self._day_of_month` _always_ requires
        # incrementing/decrementing `n`, regardless of whether it is
        # initially positive.
        if is_start and (self._n <= 0 and other.day == 1):
            n -= 1
        elif (not is_start) and (self._n > 0 and other.day == days_in_month):
            n += 1

        if is_start:
            months = n // 2 + n % 2
            to_day = 1 if n % 2 else self._day_of_month
        else:
            months = n // 2
            to_day = 31 if n % 2 else self._day_of_month

        return shift_month(other, months, to_day)

    @cython.wraparound(False)
    @cython.boundscheck(False)
    def _add_datetime_ndarray(self, dtarr: np.ndarray) -> np.ndarray:
        cdef:
            ndarray i8other = dtarr.view("i8")
            Py_ssize_t _, count = dtarr.size
            int64_t val, res_val
            ndarray out = cnp.PyArray_EMPTY(
                i8other.ndim, i8other.shape, cnp.NPY_INT64, 0
            )
            npy_datetimestruct dts
            int64_t months, nadj, n = self._n
            int to_day
            int days_in_month, day, anchor_dom = self._day_of_month
            bint is_start = isinstance(self, SemiMonthBegin)
            NPY_DATETIMEUNIT reso = get_unit_from_dtype(dtarr.dtype)
            cnp.broadcast mi = cnp.PyArray_MultiIterNew2(out, i8other)

        try:
            with nogil:
                for _ in range(count):
                    # Analogous to: val = i8other[i]
                    val = (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 1))[0]

                    if val == NPY_NAT:
                        res_val = NPY_NAT

                    else:
                        pandas_datetime_to_datetimestruct(val, reso, &dts)
                        day = dts.day

                        # Adjust so that we are always looking at
                        #  self._day_of_month, incrementing/decrementing n if
                        #  necessary.
                        nadj = roll_convention(day, n, anchor_dom)

                        days_in_month = get_days_in_month(dts.year, dts.month)
                        # For SemiMonthBegin on other.day == 1 and
                        #  SemiMonthEnd on other.day == days_in_month,
                        #  shifting `other` to `self._day_of_month` _always_
                        #  requires incrementing/decrementing `n`, regardless of
                        #  whether it is initially positive.
                        if is_start and (n <= 0 and day == 1):
                            nadj -= 1
                        elif (not is_start) and (n > 0 and day == days_in_month):
                            nadj += 1

                        if is_start:
                            # See also: SemiMonthBegin._add_datetime
                            months = nadj // 2 + nadj % 2
                            to_day = 1 if nadj % 2 else anchor_dom

                        else:
                            # See also: SemiMonthEnd._add_datetime
                            months = nadj // 2
                            to_day = 31 if nadj % 2 else anchor_dom

                        dts.year = year_add_months(dts, months)
                        dts.month = month_add_months(dts, months)
                        days_in_month = get_days_in_month(dts.year, dts.month)
                        dts.day = min(to_day, days_in_month)

                        res_val = npy_datetimestruct_to_datetime(reso, &dts)

                    # Analogous to: out[i] = res_val
                    (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 0))[0] = res_val

                    cnp.PyArray_MultiIter_NEXT(mi)
        except OverflowError as err:
            # GH#66549 dts holds the unrepresentable result
            _raise_out_of_bounds(&dts, reso, err)

        return out


cdef class SemiMonthEnd(SemiMonthOffset):
    """
    Two DateOffset's per month repeating on the last day of the month & day_of_month.

    This offset allows for flexibility in generating date ranges or adjusting dates
    to the end of a month or a specific day in the month, such as the 15th or the last
    day of the month. It is useful for financial or scheduling applications where
    events occur bi-monthly.

    Parameters
    ----------
    n : int, default 1
        The number of months represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    day_of_month : int, default 15
        A specific integer for the day of the month. Must be between 1 and 27.

    See Also
    --------
    tseries.offsets.SemiMonthBegin : Offset for semi-monthly frequencies, starting at
        the beginning of the month.
    tseries.offsets.MonthEnd : Offset to the last calendar day of the month.
    tseries.offsets.MonthBegin : Offset to the first calendar day of the month.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 1, 14)
    >>> ts + pd.offsets.SemiMonthEnd()
    Timestamp('2022-01-15 00:00:00')

    >>> ts = pd.Timestamp(2022, 1, 15)
    >>> ts + pd.offsets.SemiMonthEnd()
    Timestamp('2022-01-31 00:00:00')

    >>> ts = pd.Timestamp(2022, 1, 31)
    >>> ts + pd.offsets.SemiMonthEnd()
    Timestamp('2022-02-15 00:00:00')

    If you want to get the result for the current month:

    >>> ts = pd.Timestamp(2022, 1, 15)
    >>> pd.offsets.SemiMonthEnd().rollforward(ts)
    Timestamp('2022-01-15 00:00:00')

    Attributes
    ----------
    day_of_month

    Methods
    -------
    None
    """
    _prefix = "SME"
    _min_day_of_month = 1

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method determines if a given timestamp falls on either the
        ``day_of_month`` (default 15) or the last day of the month, which
        are the two dates per month that this offset represents.

        Parameters
        ----------
        dt : datetime
            Timestamp to check intersection with frequency.

        Returns
        -------
        bool
            True if the timestamp is on the offset, False otherwise.

        See Also
        --------
        tseries.offsets.SemiMonthBegin.is_on_offset : Check if a timestamp falls
            on a SemiMonthBegin offset.
        tseries.offsets.MonthEnd.is_on_offset : Check if a timestamp falls
            on a MonthEnd offset.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 15)
        >>> pd.offsets.SemiMonthEnd().is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 1, 31)
        >>> pd.offsets.SemiMonthEnd().is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 1, 14)
        >>> pd.offsets.SemiMonthEnd().is_on_offset(ts)
        False
        """
        if self._normalize and not _is_normalized(dt):
            return False
        days_in_month = get_days_in_month(dt.year, dt.month)
        return dt.day in (self._day_of_month, days_in_month)


cdef class SemiMonthBegin(SemiMonthOffset):
    """
    Two DateOffset's per month repeating on the first day of the month & day_of_month.

    This offset moves dates to the first day of the month and an additional specified
    day (typically the 15th by default), useful in scenarios where bi-monthly processing
    occurs on set days.

    Parameters
    ----------
    n : int, default 1
        The number of months represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    day_of_month : int, default 15
        A specific integer for the day of the month. Must be between 2 and 27.

    See Also
    --------
    tseries.offsets.SemiMonthEnd : Two DateOffset's per month repeating on the last day
        of the month & day_of_month.
    tseries.offsets.MonthEnd : Offset to the last calendar day of the month.
    tseries.offsets.MonthBegin : Offset to the first calendar day of the month.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.SemiMonthBegin()
    Timestamp('2022-01-15 00:00:00')

    Attributes
    ----------
    day_of_month

    Methods
    -------
    None
    """

    _prefix = "SMS"

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method checks if the given timestamp falls on the first day of
        the month or on the specified ``day_of_month``. It is used to determine
        if a date aligns with the semi-monthly frequency starting at the
        beginning of the month.

        Parameters
        ----------
        dt : datetime
            Timestamp to check intersections with frequency.

        Returns
        -------
        bool
            True if the date is on the first day of the month or the
            ``day_of_month``, False otherwise.

        See Also
        --------
        SemiMonthEnd.is_on_offset : Check if a date falls on a SemiMonthEnd offset.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 1)
        >>> freq = pd.offsets.SemiMonthBegin()
        >>> freq.is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 1, 15)
        >>> freq.is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 1, 16)
        >>> freq.is_on_offset(ts)
        False
        """
        if self._normalize and not _is_normalized(dt):
            return False
        return dt.day in (1, self._day_of_month)


# ---------------------------------------------------------------------
# Week-Based Offset Classes


cdef class Week(SingleConstructorOffset):
    """
    Weekly offset.

    This offset represents a duration of one or more weeks. It can optionally
    be anchored to a specific day of the week, which represents the last day
    of the weekly period. For example, ``W-MON`` produces weekly periods that
    end on Monday (and start on Tuesday).

    Parameters
    ----------
    n : int, default 1
        The number of weeks represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    weekday : int or None, default None
        Always generate specific day of week.
        0 for Monday and 6 for Sunday.

    See Also
    --------
    pd.tseries.offsets.WeekOfMonth :
     Describes monthly dates like, the Tuesday of the
     2nd week of each month.

    Examples
    --------

    >>> date_object = pd.Timestamp("2023-01-13")
    >>> date_object
    Timestamp('2023-01-13 00:00:00')

    >>> date_plus_one_week = date_object + pd.tseries.offsets.Week(n=1)
    >>> date_plus_one_week
    Timestamp('2023-01-20 00:00:00')

    >>> date_next_monday = date_object + pd.tseries.offsets.Week(weekday=0)
    >>> date_next_monday
    Timestamp('2023-01-16 00:00:00')

    >>> date_next_sunday = date_object + pd.tseries.offsets.Week(weekday=6)
    >>> date_next_sunday
    Timestamp('2023-01-15 00:00:00')

    Attributes
    ----------
    weekday

    Methods
    -------
    None
    """

    _inc = timedelta(weeks=1)
    _prefix = "W"
    _attributes = tuple(["n", "normalize", "weekday"])

    cdef readonly:
        object _weekday  # int or None
        int _period_dtype_code

    @property
    def weekday(self):
        """
        Return the day of the week on which the offset is applied.

        This is the weekday on which the weekly offset is anchored.
        The value is an integer representing the day of the week,
        where Monday is 0 and Sunday is 6, or None if no specific
        weekday is set.

        See Also
        --------
        Week : The weekly offset class.
        tseries.offsets.WeekOfMonth : Describes monthly dates like the Tuesday
            of the 2nd week of each month.

        Examples
        --------
        >>> pd.offsets.Week(weekday=0).weekday
        0

        >>> pd.offsets.Week(weekday=6).weekday
        6

        >>> pd.offsets.Week().weekday is None
        True
        """
        return self._weekday

    def __init__(self, n=1, normalize=False, weekday=None):
        BaseOffset.__init__(self, n, normalize)
        self._weekday = weekday

        if self._weekday is not None:
            if self._weekday < 0 or self._weekday > 6:
                raise ValueError(f"Day must be 0<=day<=6, got {self._weekday}")

            self._period_dtype_code = PeriodDtypeCode.W_SUN + (weekday + 1) % 7

    cpdef __setstate__(self, state):
        self._n = state.pop("n")
        self._normalize = state.pop("normalize")
        self._weekday = state.pop("weekday")
        self._cache = state.pop("_cache", {})

    def _add_timedelta(self, other: timedelta | np.timedelta64 | BaseOffset):
        if self._weekday is None:
            return other + self._n * self._inc
        raise TypeError(
            f"Cannot add {type(other).__name__} to {type(self).__name__}"
        )

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        if self._weekday is None:
            return other + self._n * self._inc

        k = self._n
        otherDay = other.weekday()
        if otherDay != self._weekday:
            other = other + timedelta((self._weekday - otherDay) % 7)
            if k > 0:
                k -= 1

        return other + timedelta(weeks=k)

    def _add_datetime_ndarray(self, dtarr: np.ndarray) -> np.ndarray:
        cdef:
            NPY_DATETIMEUNIT reso = get_unit_from_dtype(dtarr.dtype)
            int64_t shift

        if self._weekday is None:
            if (
                checked_mul(self._n, 7, &shift)
                or checked_mul(shift, periods_per_day(reso), &shift)
                or shift == NPY_NAT
            ):
                raise OverflowError("Overflow in int64 addition")
            return add_overflowsafe(
                dtarr.view("i8"), np.array(shift, dtype="i8")
            )
        else:
            i8other = dtarr.view("i8")
            return self._end_apply_index(i8other, reso=reso)

    @cython.wraparound(False)
    @cython.boundscheck(False)
    cdef ndarray _end_apply_index(self, ndarray i8other, NPY_DATETIMEUNIT reso):
        """
        Add self to the given DatetimeIndex, specialized for case where
        self.weekday is non-null.

        Parameters
        ----------
        i8other : const int64_t[:]
        reso : NPY_DATETIMEUNIT

        Returns
        -------
        ndarray[int64_t]
        """
        cdef:
            Py_ssize_t _, count = i8other.size
            int64_t val, res_val
            ndarray out = cnp.PyArray_EMPTY(
                i8other.ndim, i8other.shape, cnp.NPY_INT64, 0
            )
            npy_datetimestruct dts
            int wday
            int64_t days, weeks, shift, n = self._n
            int anchor_weekday = self.weekday
            int64_t DAY_PERIODS = periods_per_day(reso)
            cnp.broadcast mi = cnp.PyArray_MultiIterNew2(out, i8other)
            bint overflowed = False

        with nogil:
            for _ in range(count):
                # Analogous to: val = i8other[i]
                val = (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 1))[0]

                if val == NPY_NAT:
                    res_val = NPY_NAT
                else:
                    pandas_datetime_to_datetimestruct(val, reso, &dts)
                    wday = dayofweek(dts.year, dts.month, dts.day)

                    days = 0
                    weeks = n
                    if wday != anchor_weekday:
                        days = (anchor_weekday - wday) % 7
                        if weeks > 0:
                            weeks -= 1

                    # GH#66552 a result that wraps, or that lands exactly on
                    #  NPY_NAT and so is indistinguishable from a missing
                    #  value downstream, has to raise rather than be stored.
                    if (
                        checked_mul(weeks, 7, &shift)
                        or checked_add(shift, days, &shift)
                        or checked_mul(shift, DAY_PERIODS, &shift)
                        or checked_add(val, shift, &res_val)
                        or res_val == NPY_NAT
                    ):
                        overflowed = True
                        break

                # Analogous to: out[i] = res_val
                (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 0))[0] = res_val

                cnp.PyArray_MultiIter_NEXT(mi)

        if overflowed:
            raise OverflowError("Overflow in int64 addition")

        return out

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method determines if a given timestamp falls on a valid week offset.
        If a specific weekday is set (via the ``weekday`` parameter), it checks
        whether the timestamp falls on that day. If no weekday is specified,
        all timestamps are considered on the offset. If ``normalize`` is True,
        it also checks that the time component is midnight.

        Parameters
        ----------
        dt : datetime
            Timestamp to check.

        Returns
        -------
        bool
            True if the timestamp is on the offset, False otherwise.

        See Also
        --------
        BusinessDay.is_on_offset : Check if timestamp is on a business day.
        DateOffset.is_on_offset : Check if timestamp intersects with frequency.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 1, 3)  # Monday
        >>> ts.day_name()
        'Monday'
        >>> pd.offsets.Week().is_on_offset(ts)
        True

        >>> pd.offsets.Week(weekday=0).is_on_offset(ts)  # weekday=0 is Monday
        True

        >>> pd.offsets.Week(weekday=6).is_on_offset(ts)  # weekday=6 is Sunday
        False
        """
        if self._normalize and not _is_normalized(dt):
            return False
        elif self._weekday is None:
            return True
        return dt.weekday() == self._weekday

    @property
    def rule_code(self) -> str:
        """
        Return a string representing the base frequency.

        This code is used internally to identify the frequency type and
        includes any anchoring information (e.g., day of week for Week offsets).

        See Also
        --------
        tseries.offsets.Hour.name :
            Returns a string representing the base frequency of 'h'.
        tseries.offsets.Day.name :
            Returns a string representing the base frequency of 'D'.

        Examples
        --------
        >>> pd.offsets.Hour().rule_code
        'h'

        >>> pd.offsets.Week(5).rule_code
        'W'
        """
        suffix = ""
        if self._weekday is not None:
            weekday = int_to_weekday[self._weekday]
            suffix = f"-{weekday}"
        return self._prefix + suffix

    @classmethod
    def _from_name(cls, suffix=None):
        if not suffix:
            weekday = None
        else:
            weekday = weekday_to_int[suffix]
        return cls(weekday=weekday)


cdef class WeekOfMonth(WeekOfMonthMixin):
    """
    Describes monthly dates like "the Tuesday of the 2nd week of each month".

    This offset allows for generating or adjusting dates by specifying
    a particular week and weekday within a month. The week is zero-indexed,
    where 0 corresponds to the first week of the month, and weekday follows
    a Monday=0 convention.

    Parameters
    ----------
    n : int, default 1
        The number of months represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    week : int {0, 1, 2, 3, ...}, default 0
        A specific integer for the week of the month.
        e.g. 0 is 1st week of month, 1 is the 2nd week, etc.
    weekday : int {0, 1, ..., 6}, default 0
        A specific integer for the day of the week.

        - 0 is Monday
        - 1 is Tuesday
        - 2 is Wednesday
        - 3 is Thursday
        - 4 is Friday
        - 5 is Saturday
        - 6 is Sunday.

    See Also
    --------
    offsets.Week : Describes weekly frequency adjustments.
    offsets.MonthEnd : Describes month-end frequency adjustments.
    date_range : Generates a range of dates based on a specific frequency.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.WeekOfMonth()
    Timestamp('2022-01-03 00:00:00')

    Attributes
    ----------
    week
    weekday

    Methods
    -------
    None
    """

    _prefix = "WOM"
    _attributes = tuple(["n", "normalize", "week", "weekday"])

    def __init__(self, n=1, normalize=False, week=0, weekday=0):
        WeekOfMonthMixin.__init__(self, n, normalize, weekday)
        self._week = week

        if self._week < 0 or self._week > 3:
            raise ValueError(f"Week must be 0<=week<=3, got {self._week}")

    cpdef __setstate__(self, state):
        self._n = state.pop("n")
        self._normalize = state.pop("normalize")
        self._weekday = state.pop("weekday")
        self._week = state.pop("week")

    def _get_offset_day(self, other: datetime) -> int:
        """
        Find the day in the same month as other that has the same
        weekday as self.weekday and is the self._week'th such day in the month.

        Parameters
        ----------
        other : datetime

        Returns
        -------
        day : int
        """
        mstart = datetime(other.year, other.month, 1)
        wday = mstart.weekday()
        shift_days = (self._weekday - wday) % 7
        return 1 + shift_days + self._week * 7

    @classmethod
    def _from_name(cls, suffix=None):
        if not suffix:
            raise ValueError(f"Prefix {repr(cls._prefix)} requires a suffix.")
        # only one digit weeks (1 --> week 0, 2 --> week 1, etc.)
        week = int(suffix[0]) - 1
        weekday = weekday_to_int[suffix[1:]]
        return cls(week=week, weekday=weekday)


cdef class LastWeekOfMonth(WeekOfMonthMixin):
    """
    Describes monthly dates in last week of month.

    For example "the last Tuesday of each month".

    Parameters
    ----------
    n : int, default 1
        The number of months represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    weekday : int {0, 1, ..., 6}, default 0
        A specific integer for the day of the week.

        - 0 is Monday
        - 1 is Tuesday
        - 2 is Wednesday
        - 3 is Thursday
        - 4 is Friday
        - 5 is Saturday
        - 6 is Sunday.

    See Also
    --------
    tseries.offsets.WeekOfMonth :
        Date offset for a specific weekday in a month.
    tseries.offsets.MonthEnd :
        Date offset for the end of the month.
    tseries.offsets.BMonthEnd :
        Date offset for the last business day of the month.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.LastWeekOfMonth()
    Timestamp('2022-01-31 00:00:00')

    Attributes
    ----------
    week
    weekday

    Methods
    -------
    None
    """

    _prefix = "LWOM"
    _attributes = tuple(["n", "normalize", "weekday"])

    def __init__(self, n=1, normalize=False, weekday=0):
        WeekOfMonthMixin.__init__(self, n, normalize, weekday)
        self._week = -1

        if self._n == 0:
            raise ValueError("N cannot be 0")

    cpdef __setstate__(self, state):
        self._n = state.pop("n")
        self._normalize = state.pop("normalize")
        self._weekday = state.pop("weekday")
        self._week = -1

    def _get_offset_day(self, other: datetime) -> int:
        """
        Find the day in the same month as other that has the same
        weekday as self.weekday and is the last such day in the month.

        Parameters
        ----------
        other: datetime

        Returns
        -------
        day: int
        """
        dim = get_days_in_month(other.year, other.month)
        mend = datetime(other.year, other.month, dim)
        wday = mend.weekday()
        shift_days = (wday - self._weekday) % 7
        return dim - shift_days

    @classmethod
    def _from_name(cls, suffix=None):
        if not suffix:
            raise ValueError(f"Prefix {repr(cls._prefix)} requires a suffix.")
        weekday = weekday_to_int[suffix]
        return cls(weekday=weekday)


# ---------------------------------------------------------------------
# Special Offset Classes

cdef class FY5253Mixin(SingleConstructorOffset):
    cdef readonly:
        int _startingMonth
        int _weekday
        str _variation

    @property
    def startingMonth(self):
        """
        Return the starting month of the fiscal year.

        The starting month is the month in which the fiscal year begins.
        The value is an integer from 1 (January) to 12 (December).

        Returns
        -------
        int
            The starting month of the fiscal year (1-12).

        See Also
        --------
        FY5253.weekday : Return the weekday used by the fiscal year.
        FY5253.variation : Return the variation of the fiscal year.

        Examples
        --------
        >>> offset = pd.offsets.FY5253(weekday=4, startingMonth=12, variation="nearest")
        >>> offset.startingMonth
        12
        """
        return self._startingMonth

    @property
    def weekday(self):
        """
        Return the weekday used by the fiscal year.

        This is the day of the week on which the fiscal year ends.
        The value is an integer from 0 (Monday) to 6 (Sunday).

        See Also
        --------
        FY5253.startingMonth : Return the starting month of the fiscal year.
        FY5253.variation : Return the variation of the fiscal year.

        Examples
        --------
        >>> offset = pd.offsets.FY5253(weekday=4, startingMonth=12, variation="nearest")
        >>> offset.weekday
        4
        """
        return self._weekday

    @property
    def variation(self):
        """
        Return the variation of the fiscal year.

        The variation determines how the fiscal year end is calculated.
        It can be either "nearest" or "last".

        Returns
        -------
        str
            Either "nearest" or "last".

        See Also
        --------
        FY5253.weekday : Return the weekday used by the fiscal year.
        FY5253.startingMonth : Return the starting month of the fiscal year.

        Examples
        --------
        >>> offset = pd.offsets.FY5253(weekday=4, startingMonth=12, variation="nearest")
        >>> offset.variation
        'nearest'
        """
        return self._variation

    def __init__(
        self, n=1, normalize=False, weekday=0, startingMonth=1, variation="nearest"
    ):
        BaseOffset.__init__(self, n, normalize)
        self._startingMonth = startingMonth
        self._weekday = weekday
        self._variation = variation

        if self._n == 0:
            raise ValueError("N cannot be 0")

        if self._variation not in ["nearest", "last"]:
            raise ValueError(f"{self._variation} is not a valid variation")

    cpdef __setstate__(self, state):
        self._n = state.pop("n")
        self._normalize = state.pop("normalize")
        self._startingMonth = state.pop("startingMonth")
        self._weekday = state.pop("weekday")
        self._variation = state.pop("variation")

    # --------------------------------------------------------------------
    # Name-related methods

    @property
    def rule_code(self) -> str:
        """
        Return a string representing the frequency with fiscal year suffix.

        This property generates a rule code string that combines the offset's
        prefix with the fiscal year suffix containing the variation, starting
        month, and weekday information.

        Returns
        -------
        str
            Rule code string with format 'PREFIX-SUFFIX', where PREFIX is the
            offset's frequency abbreviation and SUFFIX contains the variation
            (N for nearest or L for last), the three-letter month abbreviation,
            and the three-letter weekday abbreviation.

        See Also
        --------
        FY5253.get_rule_code_suffix : Return the suffix component of the rule code.
        FY5253Quarter.rule_code : Return the complete rule code string for
            FY5253Quarter.

        Examples
        --------
        >>> offset = pd.offsets.FY5253(weekday=4, startingMonth=12, variation="nearest")
        >>> offset.rule_code
        'RE-N-DEC-FRI'

        >>> offset = pd.offsets.FY5253(weekday=0, startingMonth=1, variation="last")
        >>> offset.rule_code
        'RE-L-JAN-MON'
        """
        prefix = self._prefix
        suffix = self.get_rule_code_suffix()
        return f"{prefix}-{suffix}"

    def _get_suffix_prefix(self) -> str:
        if self._variation == "nearest":
            return "N"
        else:
            return "L"

    def get_rule_code_suffix(self) -> str:
        """
        Return the suffix component of the rule code.

        The suffix combines the variation prefix, starting month abbreviation,
        and weekday abbreviation into a string format.

        Returns
        -------
        str
            Suffix string in the format "{variation}-{month}-{weekday}".
            The variation is "N" for nearest or "L" for last.

        See Also
        --------
        FY5253.rule_code : Return the complete rule code string.
        FY5253Quarter.rule_code : Return the complete rule code string for
            FY5253Quarter.

        Examples
        --------
        >>> offset = pd.offsets.FY5253(weekday=4, startingMonth=12, variation="nearest")
        >>> offset.get_rule_code_suffix()
        'N-DEC-FRI'

        >>> offset = pd.offsets.FY5253(weekday=0, startingMonth=1, variation="last")
        >>> offset.get_rule_code_suffix()
        'L-JAN-MON'
        """
        prefix = self._get_suffix_prefix()
        month = MONTH_ALIASES[self._startingMonth]
        weekday = int_to_weekday[self._weekday]
        return f"{prefix}-{month}-{weekday}"


cdef class FY5253(FY5253Mixin):
    """
    Describes 52-53 week fiscal year. This is also known as a 4-4-5 calendar.

    It is used by companies that desire that their
    fiscal year always end on the same day of the week.

    It is a method of managing accounting periods.
    It is a common calendar structure for some industries,
    such as retail, manufacturing and parking industry.

    For more information see:
    https://en.wikipedia.org/wiki/4-4-5_calendar

    The year may either:

    - end on the last X day of the Y month.
    - end on the last X day closest to the last day of the Y month.

    X is a specific day of the week.
    Y is a certain month of the year

    Parameters
    ----------
    n : int
        The number of fiscal years represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    weekday : int {0, 1, ..., 6}, default 0
        A specific integer for the day of the week.

        - 0 is Monday
        - 1 is Tuesday
        - 2 is Wednesday
        - 3 is Thursday
        - 4 is Friday
        - 5 is Saturday
        - 6 is Sunday.

    startingMonth : int {1, 2, ... 12}, default 1
        The month in which the fiscal year ends.

    variation : str, default "nearest"
        Method of employing 4-4-5 calendar.

        There are two options:

        - "nearest" means year end is **weekday** closest to last day of month in year.
        - "last" means year end is final **weekday** of the final month in fiscal year.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    In the example below the default parameters give the next 52-53 week fiscal year.

    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.FY5253()
    Timestamp('2022-01-31 00:00:00')

    By the parameter ``startingMonth`` we can specify
    the month in which fiscal years end.

    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.FY5253(startingMonth=3)
    Timestamp('2022-03-28 00:00:00')

    52-53 week fiscal year can be specified by
    ``weekday`` and ``variation`` parameters.

    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.FY5253(weekday=5, startingMonth=12, variation="last")
    Timestamp('2022-12-31 00:00:00')

    Attributes
    ----------
    weekday
    startingMonth
    variation

    Methods
    -------
    get_rule_code_suffix
    get_year_end
    """

    _prefix = "RE"
    _attributes = tuple(["n", "normalize", "weekday", "startingMonth", "variation"])

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method checks if a given datetime falls on a fiscal year end date
        as defined by the 52-53 week fiscal year calendar.

        Parameters
        ----------
        dt : datetime
            Timestamp to check.

        Returns
        -------
        bool
            True if the timestamp is on the fiscal year end, False otherwise.

        See Also
        --------
        FY5253Quarter.is_on_offset : Check if timestamp is on fiscal quarter end.
        DateOffset.is_on_offset : Check if timestamp intersects with frequency.

        Examples
        --------
        >>> offset = pd.offsets.FY5253(weekday=4, startingMonth=12, variation="last")
        >>> ts = pd.Timestamp(2022, 12, 30)
        >>> offset.is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 12, 31)
        >>> offset.is_on_offset(ts)
        False
        """
        if self._normalize and not _is_normalized(dt):
            return False
        dt = datetime(dt.year, dt.month, dt.day)
        year_end = self.get_year_end(dt)

        if self._variation == "nearest":
            # We have to check the year end of "this" cal year AND the previous
            return year_end == dt or self.get_year_end(shift_month(dt, -1, None)) == dt
        else:
            return year_end == dt

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        norm = Timestamp(other).normalize()

        n = self._n
        prev_year = self.get_year_end(datetime(other.year - 1, self._startingMonth, 1))
        cur_year = self.get_year_end(datetime(other.year, self._startingMonth, 1))
        next_year = self.get_year_end(datetime(other.year + 1, self._startingMonth, 1))

        prev_year = localize_pydatetime(prev_year, other.tzinfo)
        cur_year = localize_pydatetime(cur_year, other.tzinfo)
        next_year = localize_pydatetime(next_year, other.tzinfo)

        # Note: next_year.year == other.year + 1, so we will always
        # have other < next_year
        if norm == prev_year:
            n -= 1
        elif norm == cur_year:
            pass
        elif n > 0:
            if norm < prev_year:
                n -= 2
            elif prev_year < norm < cur_year:
                n -= 1
            elif cur_year < norm < next_year:
                pass
        else:
            if cur_year < norm < next_year:
                n += 1
            elif prev_year < norm < cur_year:
                pass
            elif (
                norm.year == prev_year.year
                and norm < prev_year
                and prev_year - norm <= timedelta(6)
            ):
                # GH#14774, error when next_year.year == cur_year.year
                # e.g. prev_year == datetime(2004, 1, 3),
                # other == datetime(2004, 1, 1)
                n -= 1
            else:
                assert False

        shifted = datetime(other.year + n, self._startingMonth, 1)
        result = self.get_year_end(shifted)
        result = datetime(
            result.year,
            result.month,
            result.day,
            other.hour,
            other.minute,
            other.second,
            other.microsecond,
        )
        return result

    def get_year_end(self, dt: datetime) -> datetime:
        """
        Get the fiscal year end date for the given datetime.

        This method calculates the fiscal year end date based on the offset's
        weekday, starting month, and variation parameters. The fiscal year end
        is determined as either the last occurrence of the specified weekday in
        the starting month, or the occurrence of the specified weekday nearest
        to the last day of the starting month.

        Parameters
        ----------
        dt : datetime
            A timezone-naive datetime for which to determine the fiscal year end.
            The year component of this datetime is used to determine which fiscal
            year end to calculate.

        Returns
        -------
        datetime
            The fiscal year end datetime for the year specified in the input.

        See Also
        --------
        FY5253 : Describes 52-53 week fiscal year.
        FY5253.is_on_offset : Check if a date is on the offset.

        Examples
        --------
        >>> from datetime import datetime
        >>> offset = pd.offsets.FY5253(weekday=4, startingMonth=12, variation="last")
        >>> offset.get_year_end(datetime(2022, 6, 15))
        datetime.datetime(2022, 12, 30, 0, 0)

        >>> offset = pd.offsets.FY5253(weekday=0, startingMonth=1, variation="nearest")
        >>> offset.get_year_end(datetime(2022, 6, 15))
        datetime.datetime(2022, 1, 31, 0, 0)
        """
        assert dt.tzinfo is None

        dim = get_days_in_month(dt.year, self._startingMonth)
        target_date = datetime(dt.year, self._startingMonth, dim)
        wkday_diff = self._weekday - target_date.weekday()
        if wkday_diff == 0:
            # year_end is the same for "last" and "nearest" cases
            return target_date

        if self._variation == "last":
            days_forward = (wkday_diff % 7) - 7

            # days_forward is always negative, so we always end up
            # in the same year as dt
            return target_date + timedelta(days=days_forward)
        else:
            # variation == "nearest":
            days_forward = wkday_diff % 7
            if days_forward <= 3:
                # The upcoming self.weekday is closer than the previous one
                return target_date + timedelta(days_forward)
            else:
                # The previous self.weekday is closer than the upcoming one
                return target_date + timedelta(days_forward - 7)

    @classmethod
    def _parse_suffix(cls, varion_code, startingMonth_code, weekday_code):
        if varion_code == "N":
            variation = "nearest"
        elif varion_code == "L":
            variation = "last"
        else:
            raise ValueError(f"Unable to parse varion_code: {varion_code}")

        startingMonth = MONTH_TO_CAL_NUM[startingMonth_code]
        weekday = weekday_to_int[weekday_code]

        return {
            "weekday": weekday,
            "startingMonth": startingMonth,
            "variation": variation,
        }

    @classmethod
    def _from_name(cls, *args):
        return cls(**cls._parse_suffix(*args))


cdef class FY5253Quarter(FY5253Mixin):
    """
    DateOffset increments between business quarter dates for 52-53 week fiscal year.

    Also known as a 4-4-5 calendar.

    It is used by companies that desire that their
    fiscal year always end on the same day of the week.

    It is a method of managing accounting periods.
    It is a common calendar structure for some industries,
    such as retail, manufacturing and parking industry.

    For more information see:
    https://en.wikipedia.org/wiki/4-4-5_calendar

    The year may either:

    - end on the last X day of the Y month.
    - end on the last X day closest to the last day of the Y month.

    X is a specific day of the week.
    Y is a certain month of the year

    startingMonth = 1 corresponds to dates like 1/31/2007, 4/30/2007, ...
    startingMonth = 2 corresponds to dates like 2/28/2007, 5/31/2007, ...
    startingMonth = 3 corresponds to dates like 3/30/2007, 6/29/2007, ...

    Parameters
    ----------
    n : int
        The number of business quarters represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    weekday : int {0, 1, ..., 6}, default 0
        A specific integer for the day of the week.

        - 0 is Monday
        - 1 is Tuesday
        - 2 is Wednesday
        - 3 is Thursday
        - 4 is Friday
        - 5 is Saturday
        - 6 is Sunday.

    startingMonth : int {1, 2, ..., 12}, default 1
        The month in which fiscal years end.

    qtr_with_extra_week : int {1, 2, 3, 4}, default 1
        The quarter number that has the leap or 14 week when needed.

    variation : str, default "nearest"
        Method of employing 4-4-5 calendar.

        There are two options:

        - "nearest" means year end is **weekday** closest to last day of month in year.
        - "last" means year end is final **weekday** of the final month in fiscal year.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    In the example below the default parameters give
    the next business quarter for 52-53 week fiscal year.

    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.FY5253Quarter()
    Timestamp('2022-01-31 00:00:00')

    By the parameter ``startingMonth`` we can specify
    the month in which fiscal years end.

    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.FY5253Quarter(startingMonth=3)
    Timestamp('2022-03-28 00:00:00')

    Business quarters for 52-53 week fiscal year can be specified by
    ``weekday`` and ``variation`` parameters.

    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.FY5253Quarter(weekday=5, startingMonth=12, variation="last")
    Timestamp('2022-04-02 00:00:00')

    Attributes
    ----------
    weekday
    startingMonth
    qtr_with_extra_week
    variation

    Methods
    -------
    get_rule_code_suffix
    get_weeks
    year_has_extra_week
    """

    _prefix = "REQ"
    _attributes = tuple(
        [
            "n",
            "normalize",
            "weekday",
            "startingMonth",
            "qtr_with_extra_week",
            "variation",
        ]
    )

    cdef readonly:
        int _qtr_with_extra_week

    def __init__(
        self,
        n=1,
        normalize=False,
        weekday=0,
        startingMonth=1,
        qtr_with_extra_week=1,
        variation="nearest",
    ):
        FY5253Mixin.__init__(
            self, n, normalize, weekday, startingMonth, variation
        )
        self._qtr_with_extra_week = qtr_with_extra_week

    cpdef __setstate__(self, state):
        FY5253Mixin.__setstate__(self, state)
        self._qtr_with_extra_week = state.pop("qtr_with_extra_week")

    @property
    def qtr_with_extra_week(self) -> int:
        """
        Return the quarter number that has the leap or 14 week when needed.

        In a 52-53 week fiscal year, when a year has 53 weeks, one quarter
        will have 14 weeks instead of the standard 13 weeks. This property
        indicates which quarter (1, 2, 3, or 4) receives the extra week.

        Returns
        -------
        int
            The quarter number (1, 2, 3, or 4) that contains the extra week
            in 53-week years.

        See Also
        --------
        FY5253Quarter.get_weeks : Get the number of weeks in each quarter.
        FY5253Quarter.year_has_extra_week : Check if a given year has 53 weeks.

        Examples
        --------
        >>> offset = pd.offsets.FY5253Quarter(
        ...     weekday=5, startingMonth=12, qtr_with_extra_week=4
        ... )
        >>> offset.qtr_with_extra_week
        4
        """
        return self._qtr_with_extra_week

    @cache_readonly
    def _offset(self):
        return FY5253(
            startingMonth=self._startingMonth,
            weekday=self._weekday,
            variation=self._variation,
        )

    def _rollback_to_year(self, other: datetime):
        """
        Roll `other` back to the most recent date that was on a fiscal year
        end.

        Return the date of that year-end, the number of full quarters
        elapsed between that year-end and other, and the remaining Timedelta
        since the most recent quarter-end.

        Parameters
        ----------
        other : datetime or Timestamp

        Returns
        -------
        tuple of
        prev_year_end : Timestamp giving most recent fiscal year end
        num_qtrs : int
        tdelta : Timedelta
        """
        num_qtrs = 0

        norm = Timestamp(other).tz_localize(None)
        start = self._offset.rollback(norm)
        # Note: start <= norm and self._offset.is_on_offset(start)

        if start < norm:
            # roll adjustment
            qtr_lens = self.get_weeks(norm)

            # check that qtr_lens is consistent with self._offset addition
            end = _shift_day(start, days=7 * sum(qtr_lens))
            assert self._offset.is_on_offset(end), (start, end, qtr_lens)

            tdelta = norm - start
            for qlen in qtr_lens:
                if qlen * 7 <= tdelta.days:
                    num_qtrs += 1
                    tdelta -= (
                        <_Timedelta>Timedelta(days=qlen * 7)
                    )._as_creso(norm._creso)
                else:
                    break
        else:
            tdelta = Timedelta(0)

        # Note: we always have tdelta._value>= 0
        return start, num_qtrs, tdelta

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        # Note: self._n == 0 is not allowed.

        n = self._n

        prev_year_end, num_qtrs, tdelta = self._rollback_to_year(other)
        res = prev_year_end
        n += num_qtrs
        if self._n <= 0 and tdelta._value > 0:
            n += 1

        # Possible speedup by handling years first.
        years = n // 4
        if years:
            res += self._offset * years
            n -= years * 4

        # Add an extra day to make *sure* we are getting the quarter lengths
        # for the upcoming year, not the previous year
        qtr_lens = self.get_weeks(res + Timedelta(days=1))

        # Note: we always have 0 <= n < 4
        weeks = sum(qtr_lens[:n])
        if weeks:
            res = _shift_day(res, days=weeks * 7)

        return res

    def get_weeks(self, dt: datetime):
        """
        Get the number of weeks in each quarter for the fiscal year containing dt.

        In a 52-53 week fiscal year, most years have 52 weeks (13 weeks per quarter).
        In years with 53 weeks, one quarter will have 14 weeks as determined by the
        `qtr_with_extra_week` attribute.

        Parameters
        ----------
        dt : datetime
            The date within the fiscal year to determine quarter week counts.

        Returns
        -------
        list of int
            A list of 4 integers representing the number of weeks in each quarter
            (Q1, Q2, Q3, Q4). Values are typically [13, 13, 13, 13] for 52-week
            years, with one value being 14 in 53-week years.

        See Also
        --------
        FY5253Quarter.qtr_with_extra_week : The quarter that receives the extra week.
        FY5253Quarter.year_has_extra_week : Check if a given year has 53 weeks.

        Examples
        --------
        >>> offset = pd.offsets.FY5253Quarter(
        ...     weekday=5, startingMonth=12, qtr_with_extra_week=4
        ... )
        >>> dt = pd.Timestamp("2024-01-15")
        >>> offset.get_weeks(dt)
        [13, 13, 13, 13]
        """
        ret = [13] * 4

        year_has_extra_week = self.year_has_extra_week(dt)

        if year_has_extra_week:
            ret[self._qtr_with_extra_week - 1] = 14

        return ret

    def year_has_extra_week(self, dt: datetime) -> bool:
        """
        Return whether the fiscal year containing the given date has 53 weeks.

        In a 52-53 week fiscal year, most years have 52 weeks (4 quarters of
        13 weeks each), but occasionally a year will have 53 weeks. When this
        occurs, one quarter will have 14 weeks instead of the standard 13 weeks.
        This method determines whether the fiscal year containing the given date
        is a 53-week year.

        Parameters
        ----------
        dt : datetime
            The date to check, which falls within some fiscal year.

        Returns
        -------
        bool
            True if the fiscal year containing `dt` has 53 weeks, False if it
            has 52 weeks.

        See Also
        --------
        FY5253Quarter.get_weeks : Get the number of weeks in each quarter.
        FY5253Quarter.qtr_with_extra_week : Get the quarter number that receives
            the extra week in 53-week years.

        Examples
        --------
        >>> offset = pd.offsets.FY5253Quarter(
        ...     weekday=5, startingMonth=12, qtr_with_extra_week=1
        ... )
        >>> offset.year_has_extra_week(pd.Timestamp("2014-04-02"))
        True
        >>> offset.year_has_extra_week(pd.Timestamp("2010-04-02"))
        False
        """
        # Avoid round-down errors --> normalize to get
        # e.g. '370D' instead of '360D23H'
        norm = Timestamp(dt).normalize().tz_localize(None)

        next_year_end = self._offset.rollforward(norm)
        prev_year_end = norm - self._offset
        weeks_in_year = (next_year_end - prev_year_end).days / 7
        assert weeks_in_year in [52, 53], weeks_in_year
        return weeks_in_year == 53

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method checks if a given datetime falls on a fiscal quarter end date
        as defined by the 52-53 week fiscal year calendar.

        Parameters
        ----------
        dt : datetime
            Timestamp to check.

        Returns
        -------
        bool
            True if the timestamp is on a fiscal quarter end, False otherwise.

        See Also
        --------
        FY5253.is_on_offset : Check if timestamp is on fiscal year end.
        DateOffset.is_on_offset : Check if timestamp intersects with frequency.

        Examples
        --------
        >>> offset = pd.offsets.FY5253Quarter(
        ...     weekday=4, startingMonth=12, variation="last"
        ... )
        >>> ts = pd.Timestamp(2022, 4, 1)
        >>> offset.is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 4, 3)
        >>> offset.is_on_offset(ts)
        False
        """
        if self._normalize and not _is_normalized(dt):
            return False
        if self._offset.is_on_offset(dt):
            return True

        next_year_end = dt - self._offset

        qtr_lens = self.get_weeks(dt)

        current = next_year_end
        for qtr_len in qtr_lens:
            current = _shift_day(current, days=qtr_len * 7)
            if dt == current:
                return True
        return False

    @property
    def rule_code(self) -> str:
        """
        Return a string representing the frequency with fiscal year quarter suffix.

        This property generates a rule code string that combines the offset's
        prefix with the fiscal year suffix containing the variation, starting
        month, weekday, and quarter with extra week.

        Returns
        -------
        str
            The rule code string in the format
            "{prefix}-{variation}-{month}-{weekday}-{qtr}" where prefix is the
            offset type prefix ("REQ"), variation is "N" for nearest or "L" for
            last, month is the three-letter month abbreviation, weekday is the
            three-letter weekday abbreviation, and qtr is the quarter number
            with extra week.

        See Also
        --------
        FY5253.rule_code : Return the complete rule code string for FY5253.
        FY5253.get_rule_code_suffix : Return the suffix component of the rule code.

        Examples
        --------
        >>> offset = pd.offsets.FY5253Quarter(
        ...     weekday=4, startingMonth=12, variation="nearest", qtr_with_extra_week=1
        ... )
        >>> offset.rule_code
        'REQ-N-DEC-FRI-1'

        >>> offset = pd.offsets.FY5253Quarter(
        ...     weekday=0, startingMonth=1, variation="last", qtr_with_extra_week=4
        ... )
        >>> offset.rule_code
        'REQ-L-JAN-MON-4'
        """
        suffix = FY5253Mixin.rule_code.__get__(self)
        qtr = self.qtr_with_extra_week
        return f"{suffix}-{qtr}"

    @classmethod
    def _from_name(cls, *args):
        return cls(
            **dict(FY5253._parse_suffix(*args[:-1]), qtr_with_extra_week=int(args[-1]))
        )


cdef class Easter(SingleConstructorOffset):
    """
    DateOffset for the Easter holiday using logic defined in dateutil.

    Right now uses the revised method which is valid in years 1583-4099.

    Parameters
    ----------
    n : int, default 1
        The number of years represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    method : int, default 3
        The method used to calculate the date of Easter. Valid options are:
        - 1 (EASTER_JULIAN): Original calculation in Julian calendar
        - 2 (EASTER_ORTHODOX): Original method, date converted to Gregorian calendar
        - 3 (EASTER_WESTERN): Revised method, in Gregorian calendar
        These constants are defined in the `dateutil.easter` module.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    >>> ts = pd.Timestamp(2022, 1, 1)
    >>> ts + pd.offsets.Easter()
    Timestamp('2022-04-17 00:00:00')

    Attributes
    ----------
    method

    Methods
    -------
    None
    """

    _attributes = tuple(["n", "normalize", "method"])

    cdef readonly:
        int method

    def __init__(self, n=1, normalize=False, method=EASTER_WESTERN):
        BaseOffset.__init__(self, n, normalize)

        self.method = method

        if method < 1 or method > 3:
            raise ValueError(f"Method must be 1<=method<=3, got {method}")

    cpdef __setstate__(self, state):
        from dateutil.easter import EASTER_WESTERN
        self._n = state.pop("n")
        self._normalize = state.pop("normalize")
        self.method = state.pop("method", EASTER_WESTERN)

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        from dateutil.easter import easter

        current_easter = easter(other.year, method=self.method)
        current_easter = datetime(
            current_easter.year, current_easter.month, current_easter.day
        )
        current_easter = localize_pydatetime(current_easter, other.tzinfo)

        n = self._n
        if n >= 0 and other < current_easter:
            n -= 1
        elif n < 0 and other > current_easter:
            n += 1
        # TODO: Why does this handle the 0 case the opposite of others?

        # NOTE: easter returns a datetime.date so we have to convert to type of
        # other
        new = easter(other.year + n, method=self.method)
        new = datetime(
            new.year,
            new.month,
            new.day,
            other.hour,
            other.minute,
            other.second,
            other.microsecond,
        )
        return new

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method determines if a given timestamp falls on Easter Sunday,
        as defined by the calculation method specified in the offset.
        If ``normalize`` is True, it also checks that the time component is midnight.

        Parameters
        ----------
        dt : datetime
            Timestamp to check intersection with frequency.

        Returns
        -------
        bool
            True if the timestamp falls on Easter Sunday, False otherwise.

        See Also
        --------
        tseries.offsets.Easter : DateOffset for the Easter holiday.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 4, 17)
        >>> pd.offsets.Easter().is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 4, 18)
        >>> pd.offsets.Easter().is_on_offset(ts)
        False
        """
        if self._normalize and not _is_normalized(dt):
            return False

        from dateutil.easter import easter

        return date(dt.year, dt.month, dt.day) == easter(dt.year, method=self.method)


# ----------------------------------------------------------------------
# Custom Offset classes


cdef class CustomBusinessDay(BusinessDay):
    """
    DateOffset subclass representing possibly n custom business days.

    In CustomBusinessDay we can use custom weekmask, holidays, and calendar.

    Parameters
    ----------
    n : int, default 1
        The number of days represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    weekmask : str, Default 'Mon Tue Wed Thu Fri'
        Weekmask of valid business days, passed to ``numpy.busdaycalendar``.
    holidays : list
        List/array of dates to exclude from the set of valid business days,
        passed to ``numpy.busdaycalendar``.
    calendar : np.busdaycalendar
        Calendar to integrate.
    offset : timedelta, default timedelta(0)
        Time offset to apply.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    In the example below the default parameters give the next business day.

    >>> ts = pd.Timestamp(2022, 8, 5, 16)
    >>> ts + pd.offsets.CustomBusinessDay()
    Timestamp('2022-08-08 16:00:00')

    Business days can be specified by ``weekmask`` parameter. To convert
    the returned datetime object to its string representation
    the function strftime() is used in the next example.

    >>> import datetime as dt
    >>> freq = pd.offsets.CustomBusinessDay(weekmask="Mon Wed Fri")
    >>> pd.date_range(dt.datetime(2022, 12, 10), dt.datetime(2022, 12, 21),
    ...               freq=freq).strftime('%a %d %b %Y %H:%M')
    Index(['Mon 12 Dec 2022 00:00', 'Wed 14 Dec 2022 00:00',
           'Fri 16 Dec 2022 00:00', 'Mon 19 Dec 2022 00:00',
           'Wed 21 Dec 2022 00:00'],
           dtype='str')

    Using NumPy business day calendar you can define custom holidays.

    >>> import datetime as dt
    >>> bdc = np.busdaycalendar(holidays=['2022-12-12', '2022-12-14'])
    >>> freq = pd.offsets.CustomBusinessDay(calendar=bdc)
    >>> pd.date_range(dt.datetime(2022, 12, 10), dt.datetime(2022, 12, 25), freq=freq)
    DatetimeIndex(['2022-12-13', '2022-12-15', '2022-12-16', '2022-12-19',
                   '2022-12-20', '2022-12-21', '2022-12-22', '2022-12-23'],
                   dtype='datetime64[us]', freq='C')

    If you want to shift the result on n day you can use the parameter ``offset``.

    >>> pd.Timestamp(2022, 8, 5, 16) + pd.offsets.CustomBusinessDay(1)
    Timestamp('2022-08-08 16:00:00')

    >>> import datetime as dt
    >>> ts = pd.Timestamp(2022, 8, 5, 16)
    >>> ts + pd.offsets.CustomBusinessDay(1, offset=dt.timedelta(days=1))
    Timestamp('2022-08-09 16:00:00')

    Attributes
    ----------
    weekmask
    holidays
    calendar
    offset

    Methods
    -------
    None
    """

    _prefix = "C"
    _attributes = tuple(
        ["n", "normalize", "weekmask", "holidays", "calendar", "offset"]
    )

    @property
    def _period_dtype_code(self):
        # GH#52534
        raise ValueError(f"{self.base} is not supported as period frequency")

    def _add_datetime_ndarray(self, dtarr: np.ndarray) -> np.ndarray:
        if Timedelta(self._offset).nanoseconds:
            # the scalar path drops the sub-microsecond part of self.offset
            raise NotImplementedError(
                "CustomBusinessDay with a sub-microsecond offset "
                "does not have a vectorized implementation"
            )

        offset_value = 0
        if self._offset:
            dtarr, delta = _match_reso(dtarr, Timedelta(self._offset))
            offset_value = delta._value
        reso = get_unit_from_dtype(dtarr.dtype)

        i8other = dtarr.view("i8")
        nat_mask = i8other == NPY_NAT
        days = i8other // periods_per_day(reso)
        days[nat_mask] = NPY_NAT

        roll = "forward" if self._n <= 0 else "backward"
        shifted = np.busday_offset(
            days.view("M8[D]"), self._n, roll=roll, busdaycal=self._calendar
        )
        day_shift = shifted.view("i8") - days
        day_shift[nat_mask] = NPY_NAT

        # GH#66549 add the shift in one pass, so an out-of-bounds intermediate
        #  does not reject a representable result
        try:
            shift = astype_overflowsafe(
                day_shift.view("m8[D]"), np.dtype(f"m8[{npy_unit_to_abbrev(reso)}]")
            ).view("i8")
            if offset_value:
                shift = add_overflowsafe(shift, np.array(offset_value, dtype="i8"))
            res = add_overflowsafe(i8other, shift)
        except (OverflowError, OutOfBoundsTimedelta) as err:
            raise OutOfBoundsDatetime(
                f"Out of bounds {npy_unit_to_attrname[reso]} timestamp"
            ) from err
        return res.view(dtarr.dtype)

    def __init__(
        self,
        n=1,
        normalize=False,
        weekmask="Mon Tue Wed Thu Fri",
        holidays=None,
        calendar=None,
        offset=timedelta(0),
    ):
        BusinessDay.__init__(self, n, normalize, offset)
        self._init_custom(weekmask, holidays, calendar)

    cpdef __setstate__(self, state):
        self._holidays = state.pop("holidays")
        self._weekmask = state.pop("weekmask")
        BusinessDay.__setstate__(self, state)

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        if self._n <= 0:
            roll = "forward"
        else:
            roll = "backward"

        np_dt = np.datetime64(other.date())

        np_incr_dt = np.busday_offset(
            np_dt, self._n, roll=roll, busdaycal=self._calendar
        )

        # Timestamp, unlike datetime, keeps the offset's nanoseconds
        result = other + (np_incr_dt - np_dt).item()

        if self._offset:
            result = result + self._offset
        return result

    def _add_timedelta(self, other: timedelta | np.timedelta64 | BaseOffset):
        if not is_any_td_scalar(other):
            return NotImplemented
        # NB: returns a plain BDay, dropping weekmask/holidays/calendar
        td = Timedelta(self._offset) + other
        return BDay(self._n, offset=td.to_pytimedelta(), normalize=self._normalize)

    def is_on_offset(self, dt: datetime) -> bool:
        """
        Return boolean whether a timestamp intersects with this frequency.

        This method determines if a given timestamp falls on a custom business day,
        as defined by the ``weekmask``, ``holidays``, and ``calendar`` parameters.
        If ``normalize`` is True, it also checks that the time component is midnight.

        Parameters
        ----------
        dt : datetime
            Timestamp to check intersection with frequency.

        Returns
        -------
        bool
            True if the timestamp is on a custom business day, False otherwise.

        See Also
        --------
        tseries.offsets.BusinessDay.is_on_offset : Check if timestamp is on a
            standard business day.
        tseries.offsets.CustomBusinessDay : Represents custom business day offset.

        Examples
        --------
        >>> ts = pd.Timestamp(2022, 8, 5)
        >>> ts.day_name()
        'Friday'
        >>> pd.offsets.CustomBusinessDay().is_on_offset(ts)
        True

        >>> ts = pd.Timestamp(2022, 8, 6)
        >>> ts.day_name()
        'Saturday'
        >>> pd.offsets.CustomBusinessDay().is_on_offset(ts)
        False

        With a custom weekmask including Saturday:

        >>> ts = pd.Timestamp(2022, 8, 6)
        >>> freq = pd.offsets.CustomBusinessDay(weekmask="Mon Tue Wed Thu Fri Sat")
        >>> freq.is_on_offset(ts)
        True

        With custom holidays:

        >>> import datetime as dt
        >>> holiday = dt.datetime(2022, 8, 5)
        >>> ts = pd.Timestamp(2022, 8, 5)
        >>> pd.offsets.CustomBusinessDay(holidays=[holiday]).is_on_offset(ts)
        False

        With ``normalize=True``, the timestamp must also be at midnight:

        >>> ts = pd.Timestamp(2022, 8, 5, 12, 0)
        >>> pd.offsets.CustomBusinessDay(normalize=True).is_on_offset(ts)
        False

        >>> ts = pd.Timestamp(2022, 8, 5)
        >>> pd.offsets.CustomBusinessDay(normalize=True).is_on_offset(ts)
        True
        """
        from pandas.core.dtypes.cast import maybe_unbox_numpy_scalar

        if self._normalize and not _is_normalized(dt):
            return False
        day64 = _to_dt64D(dt)
        result = np.is_busday(day64, busdaycal=self._calendar)
        result = maybe_unbox_numpy_scalar(result)
        return result

    def _get_daily_offset_mask(self, dt64values: np.ndarray) -> np.ndarray:
        days = dt64values.astype("datetime64[D]")
        return np.is_busday(days, busdaycal=self._calendar)


cdef class CustomBusinessHour(BusinessHour):
    """
    DateOffset subclass representing possibly n custom business days.

    In CustomBusinessHour we can use custom weekmask, holidays, and calendar.

    Parameters
    ----------
    n : int, default 1
        The number of hours represented.
    normalize : bool, default False
        Normalize start/end dates to midnight before generating date range.
    weekmask : str, Default 'Mon Tue Wed Thu Fri'
        Weekmask of valid business days, passed to ``numpy.busdaycalendar``.
    holidays : list
        List/array of dates to exclude from the set of valid business days,
        passed to ``numpy.busdaycalendar``.
    calendar : np.busdaycalendar
        Calendar to integrate.
    start : str, time, or list of str/time, default "09:00"
        Start time of your custom business hour in 24h format.
    end : str, time, or list of str/time, default: "17:00"
        End time of your custom business hour in 24h format.
    offset : timedelta, default timedelta(0)
        Time offset to apply.

    See Also
    --------
    :class:`~pandas.tseries.offsets.BusinessHour` :
        DateOffset subclass representing possibly n business hours.
    :class:`~pandas.tseries.offsets.CustomBusinessDay` :
        DateOffset subclass representing custom business days.

    Examples
    --------
    In the example below the default parameters give the next business hour.

    >>> ts = pd.Timestamp(2022, 8, 5, 16)
    >>> ts + pd.offsets.CustomBusinessHour()
    Timestamp('2022-08-08 09:00:00')

    We can also change the start and the end of business hours.

    >>> ts = pd.Timestamp(2022, 8, 5, 16)
    >>> ts + pd.offsets.CustomBusinessHour(start="11:00")
    Timestamp('2022-08-08 11:00:00')

    >>> from datetime import time as dt_time
    >>> ts = pd.Timestamp(2022, 8, 5, 16)
    >>> ts + pd.offsets.CustomBusinessHour(end=dt_time(19, 0))
    Timestamp('2022-08-05 17:00:00')

    >>> ts = pd.Timestamp(2022, 8, 5, 22)
    >>> ts + pd.offsets.CustomBusinessHour(end=dt_time(19, 0))
    Timestamp('2022-08-08 10:00:00')

    Each hour is 60 minutes of business time; any part of an hour that does
    not fit before closing continues from the next opening.

    >>> ts = pd.Timestamp(2022, 8, 5, 15, 30)
    >>> ts + pd.offsets.CustomBusinessHour(start="09:30", end="16:00")
    Timestamp('2022-08-08 10:00:00')

    You can divide your business day hours into several parts.

    >>> import datetime as dt
    >>> freq = pd.offsets.CustomBusinessHour(start=["06:00", "10:00", "15:00"],
    ...                                      end=["08:00", "12:00", "17:00"])
    >>> pd.date_range(dt.datetime(2022, 12, 9), dt.datetime(2022, 12, 13), freq=freq)
    DatetimeIndex(['2022-12-09 06:00:00', '2022-12-09 07:00:00',
                   '2022-12-09 10:00:00', '2022-12-09 11:00:00',
                   '2022-12-09 15:00:00', '2022-12-09 16:00:00',
                   '2022-12-12 06:00:00', '2022-12-12 07:00:00',
                   '2022-12-12 10:00:00', '2022-12-12 11:00:00',
                   '2022-12-12 15:00:00', '2022-12-12 16:00:00'],
                   dtype='datetime64[us]', freq='cbh')

    Business days can be specified by ``weekmask`` parameter. To convert
    the returned datetime object to its string representation
    the function strftime() is used in the next example.

    >>> import datetime as dt
    >>> freq = pd.offsets.CustomBusinessHour(weekmask="Mon Wed Fri",
    ...                                      start="10:00", end="13:00")
    >>> pd.date_range(dt.datetime(2022, 12, 10), dt.datetime(2022, 12, 18),
    ...               freq=freq).strftime('%a %d %b %Y %H:%M')
    Index(['Mon 12 Dec 2022 10:00', 'Mon 12 Dec 2022 11:00',
           'Mon 12 Dec 2022 12:00', 'Wed 14 Dec 2022 10:00',
           'Wed 14 Dec 2022 11:00', 'Wed 14 Dec 2022 12:00',
           'Fri 16 Dec 2022 10:00', 'Fri 16 Dec 2022 11:00',
           'Fri 16 Dec 2022 12:00'],
           dtype='str')

    Using NumPy business day calendar you can define custom holidays.

    >>> import datetime as dt
    >>> bdc = np.busdaycalendar(holidays=['2022-12-12', '2022-12-14'])
    >>> freq = pd.offsets.CustomBusinessHour(calendar=bdc, start="10:00", end="13:00")
    >>> pd.date_range(dt.datetime(2022, 12, 10), dt.datetime(2022, 12, 18), freq=freq)
    DatetimeIndex(['2022-12-13 10:00:00', '2022-12-13 11:00:00',
                   '2022-12-13 12:00:00', '2022-12-15 10:00:00',
                   '2022-12-15 11:00:00', '2022-12-15 12:00:00',
                   '2022-12-16 10:00:00', '2022-12-16 11:00:00',
                   '2022-12-16 12:00:00'],
                   dtype='datetime64[us]', freq='cbh')

    Attributes
    ----------
    weekmask
    holidays
    calendar
    start
    end
    offset

    Methods
    -------
    None
    """

    _prefix = "cbh"
    _anchor = 0
    _attributes = tuple(
        ["n", "normalize", "weekmask", "holidays", "calendar", "start", "end", "offset"]
    )

    def __init__(
        self,
        n=1,
        normalize=False,
        weekmask="Mon Tue Wed Thu Fri",
        holidays=None,
        calendar=None,
        start="09:00",
        end="17:00",
        offset=timedelta(0),
    ):
        BusinessHour.__init__(self, n, normalize, start=start, end=end, offset=offset)
        self._init_custom(weekmask, holidays, calendar)


cdef class _CustomBusinessMonth(BusinessMixin):
    _attributes = tuple(
        ["n", "normalize", "weekmask", "holidays", "calendar", "offset"]
    )
    _keeps_nanosecond = True

    def __init__(
        self,
        n=1,
        normalize=False,
        weekmask="Mon Tue Wed Thu Fri",
        holidays=None,
        calendar=None,
        offset=timedelta(0),
    ):
        BusinessMixin.__init__(self, n, normalize, offset)
        self._init_custom(weekmask, holidays, calendar)

    @cache_readonly
    def _cbday_roll(self):
        """
        Define default roll function to be called in apply method.

        Returns ``CustomBusinessDay.rollback`` for month-end offsets and
        ``CustomBusinessDay.rollforward`` for month-begin offsets.

        Returns
        -------
        callable
            The bound ``rollback`` or ``rollforward`` method of a
            ``CustomBusinessDay`` instance.
        """
        cbday_kwds = self.kwds.copy()
        cbday_kwds["offset"] = timedelta(0)

        cbday = CustomBusinessDay(n=1, normalize=False, **cbday_kwds)

        if self._prefix.endswith("S"):
            # MonthBegin
            roll_func = cbday.rollforward
        else:
            # MonthEnd
            roll_func = cbday.rollback
        return roll_func

    @cache_readonly
    def m_offset(self):
        """
        Return a MonthBegin or MonthEnd offset.

        This is used internally to compute the month-based component
        of the custom business month offset calculation.

        See Also
        --------
        tseries.offsets.MonthBegin : Represents the start of the month.
        tseries.offsets.MonthEnd : Represents the end of the month.

        Examples
        --------
        >>> pd.offsets.CustomBusinessMonthBegin().m_offset
        <MonthBegin>

        >>> pd.offsets.CustomBusinessMonthEnd().m_offset
        <MonthEnd>
        """
        if self._prefix.endswith("S"):
            # MonthBegin
            moff = MonthBegin(n=1, normalize=False)
        else:
            # MonthEnd
            moff = MonthEnd(n=1, normalize=False)
        return moff

    @cache_readonly
    def _month_roll(self):
        """
        Define default roll function to be called in apply method.

        Returns ``MonthEnd.rollforward`` for month-end offsets and
        ``MonthBegin.rollback`` for month-begin offsets.

        Returns
        -------
        callable
            The bound ``rollforward`` or ``rollback`` method of the
            underlying ``m_offset`` instance.
        """
        if self._prefix.endswith("S"):
            # MonthBegin
            roll_func = self.m_offset.rollback
        else:
            # MonthEnd
            roll_func = self.m_offset.rollforward
        return roll_func

    @apply_wraps
    def _add_datetime(self, other: datetime) -> datetime:
        # First move to month offset
        cur_month_offset_date = self._month_roll(other)

        # Find this custom month offset
        compare_date = self._cbday_roll(cur_month_offset_date)
        n = roll_convention(other.day, self._n, compare_date.day)

        new = cur_month_offset_date + n * self.m_offset
        result = self._cbday_roll(new)

        if self._offset:
            result = result + self._offset
        return result


cdef class _CustomBusinessMonthEnd(_CustomBusinessMonth):
    _prefix = "CBME"


class CustomBusinessMonthEnd(_CustomBusinessMonthEnd):
    """
    DateOffset subclass representing custom business month(s).

    Increments between end of month dates.

    Parameters
    ----------
    n : int, default 1
        The number of months represented.
    normalize : bool, default False
        Normalize end dates to midnight before generating date range.
    weekmask : str, Default 'Mon Tue Wed Thu Fri'
        Weekmask of valid business days, passed to ``numpy.busdaycalendar``.
    holidays : list
        List/array of dates to exclude from the set of valid business days,
        passed to ``numpy.busdaycalendar``.
    calendar : np.busdaycalendar
        Calendar to integrate.
    offset : timedelta, default timedelta(0)
        Time offset to apply.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    In the example below we use the default parameters.

    >>> ts = pd.Timestamp(2022, 8, 5)
    >>> ts + pd.offsets.CustomBusinessMonthEnd()
    Timestamp('2022-08-31 00:00:00')

    Custom business month end can be specified by ``weekmask`` parameter.
    To convert the returned datetime object to its string representation
    the function strftime() is used in the next example.

    >>> import datetime as dt
    >>> freq = pd.offsets.CustomBusinessMonthEnd(weekmask="Wed Thu")
    >>> pd.date_range(dt.datetime(2022, 7, 10), dt.datetime(2022, 12, 18),
    ...               freq=freq).strftime('%a %d %b %Y %H:%M')
    Index(['Thu 28 Jul 2022 00:00', 'Wed 31 Aug 2022 00:00',
           'Thu 29 Sep 2022 00:00', 'Thu 27 Oct 2022 00:00',
           'Wed 30 Nov 2022 00:00'],
           dtype='str')

    Using NumPy business day calendar you can define custom holidays.

    >>> import datetime as dt
    >>> bdc = np.busdaycalendar(holidays=['2022-08-01', '2022-09-30',
    ...                                   '2022-10-31', '2022-11-01'])
    >>> freq = pd.offsets.CustomBusinessMonthEnd(calendar=bdc)
    >>> pd.date_range(dt.datetime(2022, 7, 10), dt.datetime(2022, 11, 10), freq=freq)
    DatetimeIndex(['2022-07-29', '2022-08-31', '2022-09-29', '2022-10-28'],
                   dtype='datetime64[us]', freq='CBME')

    Attributes
    ----------
    m_offset
    weekmask
    holidays
    calendar
    offset

    Methods
    -------
    None
    """

    def __init__(
        self,
        n=1,
        normalize=False,
        weekmask="Mon Tue Wed Thu Fri",
        holidays=None,
        calendar=None,
        offset=timedelta(0),
    ):
        super().__init__(
            n=n,
            normalize=normalize,
            weekmask=weekmask,
            holidays=holidays,
            calendar=calendar,
            offset=offset,
        )


cdef class _CustomBusinessMonthBegin(_CustomBusinessMonth):
    _prefix = "CBMS"


class CustomBusinessMonthBegin(_CustomBusinessMonthBegin):
    """
    DateOffset subclass representing custom business month(s).

    Increments between beginning of month dates.

    Parameters
    ----------
    n : int, default 1
        The number of months represented.
    normalize : bool, default False
        Normalize start dates to midnight before generating date range.
    weekmask : str, Default 'Mon Tue Wed Thu Fri'
        Weekmask of valid business days, passed to ``numpy.busdaycalendar``.
    holidays : list
        List/array of dates to exclude from the set of valid business days,
        passed to ``numpy.busdaycalendar``.
    calendar : np.busdaycalendar
        Calendar to integrate.
    offset : timedelta, default timedelta(0)
        Time offset to apply.

    See Also
    --------
    :class:`~pandas.tseries.offsets.DateOffset` : Standard kind of date increment.

    Examples
    --------
    In the example below we use the default parameters.

    >>> ts = pd.Timestamp(2022, 8, 5)
    >>> ts + pd.offsets.CustomBusinessMonthBegin()
    Timestamp('2022-09-01 00:00:00')

    Custom business month start can be specified by ``weekmask`` parameter.
    To convert the returned datetime object to its string representation
    the function strftime() is used in the next example.

    >>> import datetime as dt
    >>> freq = pd.offsets.CustomBusinessMonthBegin(weekmask="Wed Thu")
    >>> pd.date_range(dt.datetime(2022, 7, 10), dt.datetime(2022, 12, 18),
    ...               freq=freq).strftime('%a %d %b %Y %H:%M')
    Index(['Wed 03 Aug 2022 00:00', 'Thu 01 Sep 2022 00:00',
           'Wed 05 Oct 2022 00:00', 'Wed 02 Nov 2022 00:00',
           'Thu 01 Dec 2022 00:00'],
           dtype='str')

    Using NumPy business day calendar you can define custom holidays.

    >>> import datetime as dt
    >>> bdc = np.busdaycalendar(holidays=['2022-08-01', '2022-09-30',
    ...                                   '2022-10-31', '2022-11-01'])
    >>> freq = pd.offsets.CustomBusinessMonthBegin(calendar=bdc)
    >>> pd.date_range(dt.datetime(2022, 7, 10), dt.datetime(2022, 11, 10), freq=freq)
    DatetimeIndex(['2022-08-02', '2022-09-01', '2022-10-03', '2022-11-02'],
                   dtype='datetime64[us]', freq='CBMS')

    Attributes
    ----------
    m_offset
    weekmask
    holidays
    calendar
    offset

    Methods
    -------
    None
    """

    def __init__(
        self,
        n=1,
        normalize=False,
        weekmask="Mon Tue Wed Thu Fri",
        holidays=None,
        calendar=None,
        offset=timedelta(0),
    ):
        super().__init__(
            n=n,
            normalize=normalize,
            weekmask=weekmask,
            holidays=holidays,
            calendar=calendar,
            offset=offset,
        )


BDay = BusinessDay
BMonthEnd = BusinessMonthEnd
BMonthBegin = BusinessMonthBegin
CBMonthEnd = CustomBusinessMonthEnd
CBMonthBegin = CustomBusinessMonthBegin
CDay = CustomBusinessDay

# ----------------------------------------------------------------------
# to_offset helpers

prefix_mapping = {
    offset._prefix: offset
    for offset in [
        YearBegin,  # 'YS'
        YearEnd,  # 'YE'
        BYearBegin,  # 'BYS'
        BYearEnd,  # 'BYE'
        BusinessDay,  # 'B'
        BusinessMonthBegin,  # 'BMS'
        BusinessMonthEnd,  # 'BME'
        BQuarterEnd,  # 'BQE'
        BQuarterBegin,  # 'BQS'
        BHalfYearEnd,  # 'BHYE'
        BHalfYearBegin,  # 'BHYS'
        BusinessHour,  # 'bh'
        CustomBusinessDay,  # 'C'
        CustomBusinessMonthEnd,  # 'CBME'
        CustomBusinessMonthBegin,  # 'CBMS'
        CustomBusinessHour,  # 'cbh'
        MonthEnd,  # 'ME'
        MonthBegin,  # 'MS'
        Nano,  # 'ns'
        SemiMonthEnd,  # 'SME'
        SemiMonthBegin,  # 'SMS'
        Week,  # 'W'
        Second,  # 's'
        Minute,  # 'min'
        Micro,  # 'us'
        QuarterEnd,  # 'QE'
        QuarterBegin,  # 'QS'
        HalfYearEnd,  # 'HYE'
        HalfYearBegin,  # 'HYS'
        Milli,  # 'ms'
        Hour,  # 'h'
        Day,  # 'D'
        WeekOfMonth,  # 'WOM'
        LastWeekOfMonth,  # 'LWOM'
        FY5253,
        FY5253Quarter,
    ]
}

# hack to handle WOM-1MON
opattern = re.compile(
    r"([+\-]?\d*|[+\-]?\d*\.\d*)\s*([A-Za-z]+([\-][\dA-Za-z\-]+)?)"
)

_lite_rule_alias = {
    "W": "W-SUN",
    "QE": "QE-DEC",

    "YE": "YE-DEC",      # YearEnd(month=12),
    "YS": "YS-JAN",    # YearBegin(month=1),
    "BYE": "BYE-DEC",    # BYearEnd(month=12),
    "BYS": "BYS-JAN",  # BYearBegin(month=1),

    "Min": "min",
}

_dont_uppercase = {"min", "h", "bh", "cbh", "s", "ms", "us", "ns"}

# Map tick-prefix string -> (Tick subclass, factor relative to that class's unit).
# Used to fast-path to_offset for integer strides; matches what
# ``delta_to_tick(Timedelta(1, unit=name))`` returns. ``D`` produces ``Hour``
# (not ``Day``) because ``Day`` is not a ``Tick``; the ``Day`` post-processing
# in ``to_offset`` converts back when appropriate.
_tick_klass_factor = {
    "D": (Hour, 24),
    "h": (Hour, 1),
    "min": (Minute, 1),
    "s": (Second, 1),
    "ms": (Milli, 1),
    "us": (Micro, 1),
    "ns": (Nano, 1),
}

# Precomputed set of values from c_PERIOD_AND_OFFSET_DEPR_FREQSTR so that
# membership tests in ``_warn_about_deprecated_aliases`` don't recompute
# ``.values()`` on every call.
_period_and_offset_depr_freqstr_values = frozenset(
    c_PERIOD_AND_OFFSET_DEPR_FREQSTR.values()
)


INVALID_FREQ_ERR_MSG = "Invalid frequency: {0}"


deprec_to_valid_alias = {
    "H": "h",
    "BH": "bh",
    "CBH": "cbh",
    "T": "min",
    "S": "s",
    "L": "ms",
    "U": "us",
    "N": "ns",
    "AS": "YS",
    "AS-JAN": "YS-JAN",
    "AS-FEB": "YS-FEB",
    "AS-MAR": "YS-MAR",
    "AS-APR": "YS-APR",
    "AS-MAY": "YS-MAY",
    "AS-JUN": "YS-JUN",
    "AS-JUL": "YS-JUL",
    "AS-AUG": "YS-AUG",
    "AS-SEP": "YS-SEP",
    "AS-OCT": "YS-OCT",
    "AS-NOV": "YS-NOV",
    "AS-DEC": "YS-DEC",
    "A": "Y",
    "A-JAN": "Y-JAN",
    "A-FEB": "Y-FEB",
    "A-MAR": "Y-MAR",
    "A-APR": "Y-APR",
    "A-MAY": "Y-MAY",
    "A-JUN": "Y-JUN",
    "A-JUL": "Y-JUL",
    "A-AUG": "Y-AUG",
    "A-SEP": "Y-SEP",
    "A-OCT": "Y-OCT",
    "A-NOV": "Y-NOV",
    "A-DEC": "Y-DEC",
}


def raise_invalid_freq(freq: object, extra_message: str | None = None) -> None:
    if not isinstance(freq, str):
        raise TypeError(
            "freq must be a str, datetime.timedelta or BaseOffset, "
            f"got {type(freq).__name__}"
        )
    msg = f"Invalid frequency: {freq}."
    if extra_message is not None:
        msg += f" {extra_message}"
    if freq in deprec_to_valid_alias:
        msg += f" Did you mean {deprec_to_valid_alias[freq]}?"
    raise ValueError(msg)


cdef str _warn_about_deprecated_aliases(str name, bint is_period):
    cdef:
        str _name, replacement

    if name in _lite_rule_alias:
        return name
    replacement = c_PERIOD_AND_OFFSET_DEPR_FREQSTR.get(name)
    if replacement is not None:
        from pandas.errors import Pandas4Warning

        # https://github.com/pandas-dev/pandas/pull/59240
        warnings.warn(
            f"\'{name}\' is deprecated and will be removed "
            f"in a future version, please use "
            f"\'{replacement}\' "
            f"instead.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
            )
        return replacement

    for _name in (name.lower(), name.upper()):
        if name == _name:
            continue
        if _name in _period_and_offset_depr_freqstr_values:
            from pandas.errors import Pandas4Warning

            # https://github.com/pandas-dev/pandas/pull/59240
            warnings.warn(
                f"\'{name}\' is deprecated and will be removed "
                f"in a future version, please use "
                f"\'{_name}\' "
                f"instead.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
                )
            return _name

    return name


cdef _validate_to_offset_alias(str alias, bint is_period):
    cdef:
        str alias_upper, renamed, period_alias

    if not is_period:
        if alias in deprec_to_valid_alias:
            raise_invalid_freq(freq=alias)
        alias_upper = alias.upper()
        renamed = c_OFFSET_RENAMED_FREQSTR.get(alias_upper)
        if renamed is not None:
            raise ValueError(
                f"\'{alias}\' is no longer supported for offsets. Please "
                f"use \'{renamed}\' instead."
            )
        if (alias_upper != alias and
                alias.lower() not in {"s", "ms", "us", "ns"} and
                alias_upper.split("-")[0].endswith(("S", "E"))):
            raise ValueError(raise_invalid_freq(freq=alias))
    else:
        period_alias = c_OFFSET_TO_PERIOD_FREQSTR.get(alias)
        if period_alias is not None and period_alias != alias:
            raise ValueError(
                f"for Period, please use \'{period_alias}\' "
                f"instead of \'{alias}\'"
            )


# TODO: better name?
def _get_offset(name: str) -> BaseOffset:
    """
    Return DateOffset object associated with rule name.

    Examples
    --------
    _get_offset('EOM') --> BMonthEnd(1)
    """
    try:
        split = name.split("-")
        klass = prefix_mapping[split[0]]
        # handles case where there's no suffix (and will TypeError if too
        # many '-')
        return klass._from_name(*split[1:])
    except (ValueError, TypeError, KeyError) as err:
        # bad prefix or suffix
        raise_invalid_freq(
            freq=name,
            extra_message=f"Failed to parse with error message: {repr(err)}."
        )


cpdef to_offset(freq, bint is_period=False):
    """
    Return DateOffset object from string or datetime.timedelta object.

    This function converts a frequency string (e.g. ``"5min"``, ``"1D1h"``,
    ``"2W"``) or a ``datetime.timedelta`` into a pandas ``DateOffset`` subclass.
    It can also pass through existing ``BaseOffset`` instances unchanged.

    Parameters
    ----------
    freq : str, datetime.timedelta, BaseOffset or None
        The frequency represented.
    is_period : bool, default False
        Convert string denoting period frequency to corresponding offsets
        frequency if is_period=True.

    Returns
    -------
    BaseOffset subclass or None

    Raises
    ------
    ValueError
        If freq is an invalid frequency
    TypeError
        If freq is not a str, datetime.timedelta, BaseOffset or None

    See Also
    --------
    BaseOffset : Standard kind of date increment used for a date range.

    Examples
    --------
    >>> from pandas.tseries.frequencies import to_offset
    >>> to_offset("5min")
    <5 * Minutes>

    >>> to_offset("1D1h")
    <25 * Hours>

    >>> to_offset("2W")
    <2 * Weeks: weekday=6>

    >>> to_offset("2B")
    <2 * BusinessDays>

    >>> to_offset(pd.Timedelta(days=1))
    <24 * Hours>

    >>> to_offset(pd.offsets.Hour())
    <Hour>

    Passing the parameter ``is_period`` equal to True, you can use a string
    denoting period frequency:

    >>> freq = to_offset(freq="ME", is_period=False)
    >>> freq.rule_code
    'ME'

    >>> freq = to_offset(freq="M", is_period=True)
    >>> freq.rule_code
    'ME'
    """
    if freq is None:
        return None

    if isinstance(freq, tuple):
        raise TypeError(
            f"to_offset does not support tuples {freq}, pass as a string instead"
        )

    if isinstance(freq, BaseOffset):
        result = freq

    elif PyDelta_Check(freq):
        result = delta_to_tick(freq)

    elif isinstance(freq, PeriodDtypeBase):
        return period_dtype_to_offset(freq)

    elif isinstance(freq, str):
        result = None
        stride_sign = None

        try:
            split = opattern.split(freq)
            if split[-1] != "" and not split[-1].isspace():
                # the last element must be blank
                raise ValueError("last element must be blank")

            # split has 4*N + 1 elements where N is the number of segments
            n_segments = (len(split) - 1) // 4
            for n in range(n_segments):
                sep = split[n * 4]
                stride = split[n * 4 + 1]
                name = split[n * 4 + 2]
                name = _warn_about_deprecated_aliases(name, is_period)
                _validate_to_offset_alias(name, is_period)
                if is_period:
                    if name.upper() in c_PERIOD_TO_OFFSET_FREQSTR:
                        if name.upper() != name:
                            raise ValueError(
                                f"\'{name}\' is no longer supported, "
                                f"please use \'{name.upper()}\' instead.",
                            )
                        name = c_PERIOD_TO_OFFSET_FREQSTR[name.upper()]
                name = _lite_rule_alias.get(name, name)

                if sep != "" and not sep.isspace():
                    raise ValueError("separator must be spaces")
                if stride_sign is None:
                    stride_sign = -1 if stride.startswith("-") else 1
                if not stride:
                    stride = 1

                tick_info = _tick_klass_factor.get(name)
                if tick_info is None:
                    offset = _get_offset(name)
                if tick_info is not None and isinstance(stride, str) and \
                        "." in stride:
                    # For these prefixes, fractional strides like "2.5min"
                    #  go through Tick.__mul__(float) which handles unit
                    #  promotion to a higher-resolution Tick subclass.
                    td = Timedelta(1, unit=name)
                    off = delta_to_tick(td)
                    offset = off * float(stride)
                    if n != 0:
                        # If n==0, stride_sign is already in the offset
                        offset *= stride_sign
                else:
                    int_stride = int(stride)
                    if n != 0:
                        # If n==0, stride_sign is already in stride
                        int_stride *= stride_sign
                    if tick_info is not None:
                        # Integer-stride tick: construct directly to skip
                        #  Timedelta + delta_to_tick + Tick.__mul__(float).
                        klass, factor = tick_info
                        offset = klass(int_stride * factor)
                    else:
                        offset *= int_stride

                if result is None:
                    result = offset
                else:
                    result = result + offset
        except (ValueError, TypeError) as err:
            raise_invalid_freq(
                freq=freq,
                extra_message=f"Failed to parse with error message: {repr(err)}"
            )

        # TODO(4.0) once deprecation of "d" is enforced, the check for it here
        #  can be removed
        if (
                isinstance(result, Hour)
                and result.n % 24 == 0
                and ("d" in freq or "D" in freq)
        ):
            # Since Day is no longer a Tick, delta_to_tick returns Hour above,
            #  so we convert back here.
            result = Day(result.n // 24)
    else:
        result = None

    if result is None:
        raise_invalid_freq(freq=freq)

    try:
        has_period_dtype_code = hasattr(result, "_period_dtype_code")
    except ValueError:
        has_period_dtype_code = False

    if is_period and not has_period_dtype_code:
        if isinstance(freq, str):
            raise ValueError(f"{result.rule_code} is not supported as period frequency")
        else:
            raise ValueError(f"{freq} is not supported as period frequency")

    return result


cpdef validate_floor_ceil_offset(BaseOffset offset):
    """
    Raise if floor/ceil cannot snap to the midnights that ``offset`` is on.

    That is well-defined only for a single step of a date-anchored offset.
    """
    if isinstance(offset, (BusinessDay, _CustomBusinessMonth)):
        if offset.offset:
            raise ValueError(
                f"floor and ceil do not support {offset} with a nonzero 'offset'"
            )
        supported = True
    elif isinstance(offset, Week):
        # without a weekday every day is on-offset
        supported = offset.weekday is not None
    else:
        supported = isinstance(
            offset,
            (
                YearOffset,
                HalfYearOffset,
                QuarterOffset,
                MonthOffset,
                SemiMonthOffset,
                WeekOfMonthMixin,
                FY5253Mixin,
                Easter,
            ),
        )
    if offset.n != 1 or not supported:
        raise ValueError(
            f"{offset} is a non-fixed frequency; floor and ceil support only "
            "a single step of a date-anchored frequency, e.g. 'MS' or 'W-SUN'"
        )


def period_dtype_to_offset(PeriodDtypeBase dtype):
    cdef:
        PeriodDtypeCode code = dtype._dtype_code

    if code == PeriodDtypeCode.D:
        return Day(dtype._n)
    elif code == PeriodDtypeCode.H:
        return Hour(dtype._n)
    elif code == PeriodDtypeCode.T:
        return Minute(dtype._n)
    elif code == PeriodDtypeCode.S:
        return Second(dtype._n)
    elif code == PeriodDtypeCode.L:
        return Milli(dtype._n)
    elif code == PeriodDtypeCode.U:
        return Micro(dtype._n)
    elif code == PeriodDtypeCode.N:
        return Nano(dtype._n)
    elif code == PeriodDtypeCode.B:
        return BusinessDay(dtype._n)
    elif code == PeriodDtypeCode.M:
        return MonthEnd(dtype._n)

    base, anchor = divmod(code, 1000)
    base = base * 1000
    if base == PeriodDtypeCode.A:
        if anchor == 0:
            anchor = 12
        return YearEnd(dtype._n, month=anchor)
    elif base == PeriodDtypeCode.Q_DEC:
        if anchor == 0:
            anchor = 12
        return QuarterEnd(dtype._n, startingMonth=anchor)
    elif base == PeriodDtypeCode.W_SUN:
        if anchor == 0:
            anchor = 7
        return Week(dtype._n, weekday=anchor - 1)
    else:
        raise NotImplementedError(dtype._dtype_code, base, anchor)


# ----------------------------------------------------------------------
# RelativeDelta Arithmetic

cdef datetime _shift_day(datetime other, int days):
    """
    Increment the datetime `other` by the given number of days, retaining
    the time-portion of the datetime.  For tz-naive datetimes this is
    equivalent to adding a timedelta.  For tz-aware datetimes it is similar to
    dateutil's relativedelta.__add__, but handles pytz tzinfo objects.

    Parameters
    ----------
    other : datetime or Timestamp
    days : int

    Returns
    -------
    shifted: datetime or Timestamp
    """
    if other.tzinfo is None:
        return other + timedelta(days=days)

    tz = other.tzinfo
    naive = other.replace(tzinfo=None)
    shifted = naive + timedelta(days=days)
    return localize_pydatetime(shifted, tz)


cdef int64_t year_add_months(npy_datetimestruct dts, int64_t months) noexcept nogil:
    """
    New year number after shifting npy_datetimestruct number of months.
    """
    return dts.year + (dts.month + months - 1) // 12


cdef int month_add_months(npy_datetimestruct dts, int64_t months) noexcept nogil:
    """
    New month number after shifting npy_datetimestruct
    number of months.
    """
    cdef:
        int64_t new_month = (dts.month + months) % 12
    return 12 if new_month == 0 else <int>new_month


cdef int _week_of_month_day(
    int64_t year, int month, int week, int weekday
) noexcept nogil:
    """
    Day of the month on which WeekOfMonth (week 0-3) or LastWeekOfMonth
    (week -1) falls, as their _get_offset_day.
    """
    cdef:
        int days_in_month

    if week == -1:
        days_in_month = get_days_in_month(year, month)
        return days_in_month - (
            dayofweek(year, month, days_in_month) - weekday
        ) % 7
    return 1 + (weekday - dayofweek(year, month, 1)) % 7 + week * 7


cdef ndarray _shift_quarters_out_of_range(
    ndarray dtindex,
    ndarray out,
    int64_t quarters,
    int q1start_month,
    _DayOpt day_opt_enum,
    int modby,
    NPY_DATETIMEUNIT reso,
):
    """
    Handle a `quarters` so large that `modby * quarters` does not fit in int64.

    No element can shift to a representable date, so raise the way the scalar
    path does, naming the same year (GH#66549). An all-NaT input has nothing to
    shift and still comes back all-NaT.
    """
    cdef:
        npy_datetimestruct dts
        int months_since
        int64_t val, n

    i8values = dtindex.ravel()
    i8values = i8values[i8values != NPY_NAT]
    if i8values.size == 0:
        out.fill(NPY_NAT)
        return out

    val = i8values[0]
    pandas_datetime_to_datetimestruct(val, reso, &dts)
    months_since = (dts.month - q1start_month) % modby
    n = _roll_qtrday(&dts, quarters, months_since, day_opt_enum)

    # Python ints, since the shift is precisely what does not fit in int64
    months = int(modby) * int(n) - months_since
    raise OutOfBoundsDatetime(
        f"Out of bounds {npy_unit_to_attrname[reso]} timestamp: year "
        f"{int(dts.year) + (months + dts.month - 1) // 12}"
    )


@cython.wraparound(False)
@cython.boundscheck(False)
cdef ndarray shift_quarters(
    ndarray dtindex,
    int64_t quarters,
    int q1start_month,
    str day_opt,
    int modby=3,
    NPY_DATETIMEUNIT reso=NPY_DATETIMEUNIT.NPY_FR_ns,
):
    """
    Given an int64 array representing nanosecond timestamps, shift all elements
    by the specified number of quarters using DateOffset semantics.

    Parameters
    ----------
    dtindex : int64_t[:] timestamps for input dates
    quarters : int64_t number of quarters to shift
    q1start_month : int month in which Q1 begins by convention
    day_opt : {'start', 'end', 'business_start', 'business_end'}
    modby : int (3 for quarters, 12 for years)
    reso : NPY_DATETIMEUNIT, default NPY_FR_ns

    Returns
    -------
    out : ndarray[int64_t]
    """
    cdef:
        Py_ssize_t count = dtindex.size
        ndarray out = cnp.PyArray_EMPTY(dtindex.ndim, dtindex.shape, cnp.NPY_INT64, 0)
        Py_ssize_t _
        int64_t val, res_val
        int months_since
        int64_t n
        # `modby * n - months_since` is formed below, and year_add_months goes
        #  on to form `dts.month + months`; months_since < modby, dts.month
        #  <= 12, and _roll_qtrday never moves |n| outward.
        int64_t quarters_limit = (INT64_MAX - modby - 12) // modby - 1
        npy_datetimestruct dts
        cnp.broadcast mi = cnp.PyArray_MultiIterNew2(out, dtindex)
        _DayOpt day_opt_enum = _str_to_day_opt(day_opt)

    if not -quarters_limit <= quarters <= quarters_limit:
        # GH#66549 `modby * quarters` would wrap, silently shifting by the
        #  wrapped number of months, e.g. 12 * 2**62 == 0. Split out so the
        #  loop below stays free of a per-element overflow check.
        return _shift_quarters_out_of_range(
            dtindex, out, quarters, q1start_month, day_opt_enum, modby, reso
        )

    try:
        with nogil:
            for _ in range(count):
                # Analogous to: val = dtindex[i]
                val = (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 1))[0]

                if val == NPY_NAT:
                    res_val = NPY_NAT
                else:
                    pandas_datetime_to_datetimestruct(val, reso, &dts)
                    n = quarters

                    months_since = (dts.month - q1start_month) % modby
                    n = _roll_qtrday(&dts, n, months_since, day_opt_enum)

                    dts.year = year_add_months(dts, modby * n - months_since)
                    dts.month = month_add_months(dts, modby * n - months_since)
                    dts.day = get_day_of_month(&dts, day_opt_enum)

                    res_val = npy_datetimestruct_to_datetime(reso, &dts)

                # Analogous to: out[i] = res_val
                (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 0))[0] = res_val

                cnp.PyArray_MultiIter_NEXT(mi)
    except OverflowError as err:
        # GH#66549 dts holds the unrepresentable result
        _raise_out_of_bounds(&dts, reso, err)

    return out


@cython.wraparound(False)
@cython.boundscheck(False)
@cython.cdivision(True)
cdef ndarray _shift_months_and_add(
    ndarray dtindex,  # int64_t, arbitrary ndim
    int64_t months,
    int64_t offset,
    NPY_DATETIMEUNIT reso,
):
    """
    Shift by `months` and then add `offset`, given in `reso` units, in one pass.

    Doing the two in sequence would store the month-shifted intermediate, so a
    composed offset whose final result is representable would be rejected when
    that intermediate is not (GH#66549).
    """
    cdef:
        Py_ssize_t _
        npy_datetimestruct dts
        int count = dtindex.size
        ndarray out = cnp.PyArray_EMPTY(dtindex.ndim, dtindex.shape, cnp.NPY_INT64, 0)
        int64_t per_day = periods_per_day(reso)
        int64_t offset_days = offset / per_day
        int64_t offset_rem = offset - offset_days * per_day
        int64_t val, res_val, day_val, tod
        bint overflowed = False

        cnp.broadcast mi = cnp.PyArray_MultiIterNew2(out, dtindex)

    if offset_rem < 0:
        # Split `offset` so that the remainder is a time-of-day, i.e. floor
        #  rather than truncate towards zero.
        offset_rem += per_day
        offset_days -= 1

    try:
        with nogil:
            for _ in range(count):
                # Analogous to: val = dtindex[i]
                val = (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 1))[0]

                if val == NPY_NAT:
                    res_val = NPY_NAT
                else:
                    pandas_datetime_to_datetimestruct(val, reso, &dts)
                    dts.year = year_add_months(dts, months)
                    dts.month = month_add_months(dts, months)
                    dts.day = min(dts.day, get_days_in_month(dts.year, dts.month))

                    # The month shift leaves the time-of-day alone, so the
                    #  result is the shifted date plus the original
                    #  time-of-day plus the offset. Accumulate the date part in
                    #  days, where no pandas-representable value can overflow.
                    day_val = npy_datetimestruct_to_datetime(
                        NPY_DATETIMEUNIT.NPY_FR_D, &dts
                    ) + offset_days
                    tod = val % per_day
                    if tod < 0:
                        tod += per_day
                    tod += offset_rem
                    if tod >= per_day:
                        tod -= per_day
                        day_val += 1

                    # Converting the result date rather than the shifted one is
                    #  what keeps an out-of-range intermediate from being stored
                    pandas_datetime_to_datetimestruct(
                        day_val, NPY_DATETIMEUNIT.NPY_FR_D, &dts
                    )
                    res_val = npy_datetimestruct_to_datetime(reso, &dts)
                    if checked_add(res_val, tod, &res_val) or res_val == NPY_NAT:
                        overflowed = True
                        break

                # Analogous to: out[i] = res_val
                (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 0))[0] = res_val

                cnp.PyArray_MultiIter_NEXT(mi)
    except OverflowError as err:
        # GH#66549 dts holds the unrepresentable result
        _raise_out_of_bounds(&dts, reso, err)

    if overflowed:
        _raise_out_of_bounds(&dts, reso, None)

    return out


@cython.wraparound(False)
@cython.boundscheck(False)
def shift_months(
    ndarray dtindex,  # int64_t, arbitrary ndim
    int64_t months,
    str day_opt=None,
    NPY_DATETIMEUNIT reso=NPY_DATETIMEUNIT.NPY_FR_ns,
):
    """
    Given an int64-based datetime index, shift all elements
    specified number of months using DateOffset semantics

    day_opt: {None, 'start', 'end', 'business_start', 'business_end'}
       * None: day of month
       * 'start' 1st day of month
       * 'end' last day of month
    """
    cdef:
        Py_ssize_t _
        npy_datetimestruct dts
        int count = dtindex.size
        ndarray out = cnp.PyArray_EMPTY(dtindex.ndim, dtindex.shape, cnp.NPY_INT64, 0)
        int64_t months_to_roll
        int64_t val, res_val
        _DayOpt day_opt_enum

        cnp.broadcast mi = cnp.PyArray_MultiIterNew2(out, dtindex)

    try:
        if day_opt is None:
            # TODO: can we combine this with the non-None case?
            with nogil:
                for _ in range(count):
                    # Analogous to: val = i8other[i]
                    val = (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 1))[0]

                    if val == NPY_NAT:
                        res_val = NPY_NAT
                    else:
                        pandas_datetime_to_datetimestruct(val, reso, &dts)
                        dts.year = year_add_months(dts, months)
                        dts.month = month_add_months(dts, months)

                        dts.day = min(
                            dts.day, get_days_in_month(dts.year, dts.month)
                        )
                        res_val = npy_datetimestruct_to_datetime(reso, &dts)

                    # Analogous to: out[i] = res_val
                    (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 0))[0] = res_val

                    cnp.PyArray_MultiIter_NEXT(mi)

        else:
            day_opt_enum = _str_to_day_opt(day_opt)
            with nogil:
                for _ in range(count):

                    # Analogous to: val = i8other[i]
                    val = (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 1))[0]

                    if val == NPY_NAT:
                        res_val = NPY_NAT
                    else:
                        pandas_datetime_to_datetimestruct(val, reso, &dts)
                        months_to_roll = months

                        months_to_roll = _roll_qtrday(
                            &dts, months_to_roll, 0, day_opt_enum
                        )

                        dts.year = year_add_months(dts, months_to_roll)
                        dts.month = month_add_months(dts, months_to_roll)
                        dts.day = get_day_of_month(&dts, day_opt_enum)

                        res_val = npy_datetimestruct_to_datetime(reso, &dts)

                    # Analogous to: out[i] = res_val
                    (<int64_t*>cnp.PyArray_MultiIter_DATA(mi, 0))[0] = res_val

                    cnp.PyArray_MultiIter_NEXT(mi)
    except OverflowError as err:
        # GH#66549 dts holds the unrepresentable result
        _raise_out_of_bounds(&dts, reso, err)

    return out


cdef void _dt_to_dtstruct(datetime stamp, npy_datetimestruct *dts) noexcept:
    """
    Fill `dts` from a datetime or Timestamp.

    Unlike pydate_to_dtstruct, this gets the year right for a Timestamp outside
    the range representable by datetime.datetime, whose C-level year field
    holds a placeholder (GH#53125).
    """
    pydate_to_dtstruct(stamp, dts)
    if isinstance(stamp, _Timestamp):
        dts.year = (<_Timestamp>stamp)._year


def shift_month(stamp: datetime, months: int, day_opt: object = None) -> datetime:
    """
    Given a datetime (or Timestamp) `stamp`, an integer `months` and an
    option `day_opt`, return a new datetimelike that many months later,
    with day determined by `day_opt` using relativedelta semantics.

    Scalar analogue of shift_months.

    Parameters
    ----------
    stamp : datetime or Timestamp
    months : int
    day_opt : None, 'start', 'end', 'business_start', 'business_end', or int
        None: returned datetimelike has the same day as the input, or the
              last day of the month if the new month is too short
        'start': returned datetimelike has day=1
        'end': returned datetimelike has day on the last day of the month
        'business_start': returned datetimelike has day on the first
            business day of the month
        'business_end': returned datetimelike has day on the last
            business day of the month
        int: returned datetimelike has day equal to day_opt

    Returns
    -------
    shifted : datetime or Timestamp (same as input `stamp`)
    """
    cdef:
        int month, day
        int days_in_month
        int64_t year, dy
        npy_datetimestruct dts

    _dt_to_dtstruct(stamp, &dts)

    dy = (dts.month + months) // 12
    month = (dts.month + months) % 12

    if month == 0:
        month = 12
        dy -= 1

    # Python ints, since `dts.year + dy` is precisely the sum that overflows
    #  for a `months` this large (GH#66549)
    new_year = int(dts.year) + int(dy)
    if not INT64_MIN <= new_year <= INT64_MAX:
        raise OutOfBoundsDatetime(f"Out of bounds timestamp: year {new_year}")
    year = new_year

    if day_opt is None:
        days_in_month = get_days_in_month(year, month)
        day = min(dts.day, days_in_month)
    elif day_opt == "start":
        day = 1
    elif day_opt == "end":
        day = get_days_in_month(year, month)
    elif day_opt == "business_start":
        # first business day of month
        day = get_firstbday(year, month)
    elif day_opt == "business_end":
        # last business day of month
        day = get_lastbday(year, month)
    elif is_integer_object(day_opt):
        days_in_month = get_days_in_month(year, month)
        day = min(day_opt, days_in_month)
    else:
        raise ValueError(day_opt)
    return stamp.replace(year=year, month=month, day=day)


cdef int get_day_of_month(npy_datetimestruct* dts, _DayOpt day_opt) noexcept nogil:
    """
    Find the day in `other`'s month that satisfies a DateOffset's is_on_offset
    policy, as described by the `day_opt` argument.

    Parameters
    ----------
    dts : npy_datetimestruct*
    day_opt : _DayOpt enum value

    Returns
    -------
    day_of_month : int
    """
    if day_opt == DAY_OPT_START:
        return 1
    elif day_opt == DAY_OPT_END:
        return get_days_in_month(dts.year, dts.month)
    elif day_opt == DAY_OPT_BUSINESS_START:
        return get_firstbday(dts.year, dts.month)
    else:
        # i.e. day_opt == DAY_OPT_BUSINESS_END
        return get_lastbday(dts.year, dts.month)


cpdef int64_t roll_convention(int other, int64_t n, int compare) noexcept nogil:
    """
    Possibly increment or decrement the number of periods to shift
    based on rollforward/rollbackward conventions.

    Parameters
    ----------
    other : int, generally the day component of a datetime
    n : number of periods to increment, before adjusting for rolling
    compare : int, generally the day component of a datetime, in the same
              month as the datetime form which `other` was taken.

    Returns
    -------
    n : int64_t number of periods to increment
    """
    if n > 0 and other < compare:
        n -= 1
    elif n <= 0 and other > compare:
        # as if rolled forward already
        n += 1
    return n


def roll_qtrday(other: datetime, n: int, month: int,
                day_opt: str, modby: int) -> int:
    """
    Possibly increment or decrement the number of periods to shift
    based on rollforward/rollbackward conventions.

    Parameters
    ----------
    other : datetime or Timestamp
    n : number of periods to increment, before adjusting for rolling
    month : int reference month giving the first month of the year
    day_opt : {'start', 'end', 'business_start', 'business_end'}
        The convention to use in finding the day in a given month against
        which to compare for rollforward/rollbackward decisions.
    modby : int 3 for quarters, 12 for years

    Returns
    -------
    n : int number of periods to increment

    See Also
    --------
    get_day_of_month : Find the day in a month provided an offset.
    """
    cdef:
        int months_since
        npy_datetimestruct dts
        _DayOpt day_opt_enum = _str_to_day_opt(day_opt)

    _dt_to_dtstruct(other, &dts)

    if modby == 12:
        # We care about the month-of-year, not month-of-quarter, so skip mod
        months_since = other.month - month
    else:
        months_since = other.month % modby - month % modby

    return _roll_qtrday(&dts, n, months_since, day_opt_enum)


cdef int64_t _roll_qtrday(npy_datetimestruct* dts,
                          int64_t n,
                          int months_since,
                          _DayOpt day_opt) noexcept nogil:
    """
    See roll_qtrday.__doc__
    """

    if n > 0:
        if months_since < 0 or (months_since == 0 and
                                dts.day < get_day_of_month(dts, day_opt)):
            # pretend to roll back if on same month but
            # before compare_day
            n -= 1
    else:
        if months_since > 0 or (months_since == 0 and
                                dts.day > get_day_of_month(dts, day_opt)):
            # make sure to roll forward, so negate
            n += 1
    return n
