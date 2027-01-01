from __future__ import annotations

import contextlib
import datetime as pydt
from datetime import (
    datetime,
    tzinfo,
)
import functools
from itertools import chain
from typing import (
    TYPE_CHECKING,
    Any,
    cast,
)

import matplotlib as mpl
import matplotlib.dates as mdates
import matplotlib.units as munits
import numpy as np

from pandas._config.config import _global_config as config

from pandas._libs import lib
from pandas._libs.tslibs import (
    NaT,
    Timedelta,
    Timestamp,
    to_offset,
)
from pandas._libs.tslibs.dtypes import (
    FreqGroup,
    periods_per_day,
)

from pandas.core.dtypes.base import (
    _registry as _ea_dtypes_registry,
)
from pandas.core.dtypes.common import (
    is_float,
    is_float_dtype,
    is_integer,
    is_integer_dtype,
    is_nested_list_like,
)

from pandas import (
    Index,
    Series,
)
import pandas.core.common as com
from pandas.core.indexes.datetimes import (
    DatetimeIndex,
    date_range,
)
from pandas.core.indexes.period import (
    Period,
    PeriodIndex,
    period_range,
)
import pandas.core.tools.datetimes as tools

if TYPE_CHECKING:
    from collections.abc import Generator

    from matplotlib.axis import Axis

    from pandas._libs.tslibs.offsets import BaseOffset
    from pandas._typing import (
        F,
        TimeUnit,
        npt,
    )


# Cache for units overwritten by us
_mpl_units: dict[type, munits.ConversionInterface] = {}


def plottable_ea_pairs() -> list[tuple[type, type[munits.ConversionInterface]]]:
    """Return a list of (type, Converter) pairs of all plottable ExtensionDtypes."""
    converter_pairs = list(
        chain.from_iterable(
            dtype._get_plot_converter() for dtype in _ea_dtypes_registry.dtypes
        )
    )
    return converter_pairs


def plottable_types() -> list[type]:
    """Return a list of plottable types."""
    types: list[type] = [
        np.number,
        np.datetime64,
        np.timedelta64,
        Timestamp,
        pydt.date,
        pydt.datetime,
        pydt.time,
        pydt.timedelta,
    ]
    # Get the types supported by ExtensionDtypes that are plottable
    types.extend([pair[0] for pair in plottable_ea_pairs()])
    return types


def get_pairs() -> list[tuple[type, type[munits.ConversionInterface]]]:
    """Return a list of (type, converter) pairs for the matplotlib units registry."""
    pairs = [
        (Timestamp, DatetimeConverter),
        (Period, PeriodConverter),
        (pydt.datetime, DatetimeConverter),
        (pydt.date, DatetimeConverter),
        (pydt.time, TimeConverter),
        (np.datetime64, DatetimeConverter),
    ]
    pairs.extend(plottable_ea_pairs())  # pyrefly: ignore[bad-argument-type]
    return pairs  # pyrefly: ignore[bad-return]


def register_pandas_matplotlib_converters(func: F) -> F:
    """
    Decorator applying pandas_converters.
    """

    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        with pandas_converters():
            return func(*args, **kwargs)

    return cast("F", wrapper)


@contextlib.contextmanager
def pandas_converters() -> Generator[None]:
    """
    Context manager registering pandas' converters for a plot.

    See Also
    --------
    register_pandas_matplotlib_converters : Decorator that applies this.
    """
    value = config["plotting"]["matplotlib"]["register_converters"]

    if value:
        # register for True or "auto"
        register()
    try:
        yield
    finally:
        if value == "auto":
            # only deregister for "auto"
            deregister()


def register() -> None:
    pairs = get_pairs()
    for type_, cls in pairs:
        # Cache previous converter if present
        if type_ in munits.registry and not isinstance(munits.registry[type_], cls):
            previous = munits.registry[type_]
            _mpl_units[type_] = previous
        # Replace with pandas converter
        munits.registry[type_] = cls()


def deregister() -> None:
    # Renamed in pandas.plotting.__init__
    for type_, cls in get_pairs():
        # We use type to catch our classes directly, no inheritance
        if type(munits.registry.get(type_)) is cls:
            munits.registry.pop(type_)

    # restore the old keys
    for unit, formatter in _mpl_units.items():
        if type(formatter) not in {DatetimeConverter, PeriodConverter, TimeConverter}:
            # make it idempotent by excluding ours.
            munits.registry[unit] = formatter


def _to_ordinalf(tm: pydt.time) -> float:
    tot_sec = tm.hour * 3600 + tm.minute * 60 + tm.second + tm.microsecond / 10**6
    return tot_sec


def time2num(d):
    if isinstance(d, str):
        parsed = Timestamp(d)
        return _to_ordinalf(parsed.time())
    if isinstance(d, pydt.time):
        return _to_ordinalf(d)
    return d


def bday_count(dt) -> int:
    """Business-day ordinal for a date (replaces deprecated Period[B].ordinal)."""
    return int(
        np.busday_count(np.datetime64("1970-01-01", "D"), np.datetime64(dt, "D"))
    )


def bday_to_datetime(ordinal: int) -> datetime:
    """Inverse of bday_count (replaces Period(ordinal=N, freq='B'))."""
    dt64 = np.busday_offset(np.datetime64("1970-01-01", "D"), ordinal)
    return dt64.astype("datetime64[us]").item()  # pyrefly: ignore[no-any-return-explicit]


def bday_count_array(dates: np.ndarray) -> np.ndarray:
    """Vectorized bday_count: datetime64 values to business-day ordinals."""
    return np.busday_count(
        np.datetime64("1970-01-01", "D"), dates.astype("datetime64[D]")
    )


def bday_offset_array(ordinals: np.ndarray) -> np.ndarray:
    """Vectorized bday_to_datetime: business-day ordinals to datetime64[D]."""
    return np.busday_offset(np.datetime64("1970-01-01", "D"), ordinals)


class TimeConverter(munits.ConversionInterface):
    @staticmethod
    def convert(value, unit, axis):  # pyrefly: ignore[bad-override-param-name]
        valid_types = (str, pydt.time)
        if isinstance(value, valid_types) or is_integer(value) or is_float(value):
            return time2num(value)
        if isinstance(value, Index):
            return value.map(time2num)
        if isinstance(value, (list, tuple, np.ndarray, Index)):
            return [time2num(x) for x in value]
        return value

    @staticmethod
    def axisinfo(unit, axis) -> munits.AxisInfo | None:  # pyrefly: ignore[bad-override]
        if unit != "time":
            return None

        majloc = mpl.ticker.AutoLocator()  # pyrefly: ignore[implicit-import]
        majfmt = TimeFormatter(majloc)
        return munits.AxisInfo(majloc=majloc, majfmt=majfmt, label="time")

    @staticmethod
    def default_units(x, axis) -> str:  # pyrefly: ignore[bad-override]
        return "time"


# time formatter
class TimeFormatter(mpl.ticker.Formatter):  # pyrefly: ignore[implicit-import]
    def __init__(self, locs) -> None:
        self.set_locs(locs)

    def __call__(self, x, pos: int | None = 0) -> str:
        """
        Return the time of day as a formatted string.

        Parameters
        ----------
        x : float
            The time of day specified as seconds since 00:00 (midnight),
            with up to microsecond precision.
        pos
            Unused

        Returns
        -------
        str
            A string in HH:MM:SS.mmmuuu format. Microseconds,
            milliseconds and seconds are only displayed if non-zero.
        """
        fmt = "%H:%M:%S.%f"
        s = int(x)
        msus = round((x - s) * 10**6)
        ms = msus // 1000
        us = msus % 1000
        m, s = divmod(s, 60)
        h, m = divmod(m, 60)
        _, h = divmod(h, 24)
        if us != 0:
            return pydt.time(h, m, s, msus).strftime(fmt)
        elif ms != 0:
            return pydt.time(h, m, s, msus).strftime(fmt)[:-3]
        elif s != 0:
            return pydt.time(h, m, s).strftime("%H:%M:%S")

        return pydt.time(h, m).strftime("%H:%M")


# Period Conversion


class PeriodConverter(mdates.DateConverter):
    @staticmethod
    def convert(values, unit, axis: Axis):  # pyrefly: ignore[bad-override-param-name]
        # Reached via e.g. `ax.set_xlim`

        # In tests as of 2025-09-24, unit is always None except for 3 tests
        #  that directly call this with unit="";
        #  axis is always specifically a matplotlib.axis.XAxis

        if not hasattr(axis, "freq"):
            raise TypeError("Axis must have `freq` set to convert to Periods")
        freq = to_offset(axis.freq, is_period=True)
        return PeriodConverter.convert_from_freq(values, freq)

    @staticmethod
    def convert_from_freq(values, freq: BaseOffset):
        if is_nested_list_like(values):
            values = [PeriodConverter._convert_1d(v, freq) for v in values]
        else:
            values = PeriodConverter._convert_1d(values, freq)
        return values

    @staticmethod
    def _convert_1d(values, freq: BaseOffset):
        # error: "BaseOffset" has no attribute "_period_dtype_code"
        dtype_code = freq._period_dtype_code  # type: ignore[attr-defined]  # pyrefly: ignore[missing-attribute]
        is_bday = FreqGroup.from_period_dtype_code(dtype_code) == FreqGroup.FR_BUS

        valid_types = (str, datetime, Period, pydt.date, np.datetime64)
        if isinstance(values, valid_types) or is_integer(values) or is_float(values):
            return _get_datevalue(values, freq)
        elif isinstance(values, PeriodIndex):
            if is_bday:
                # Return ordinals directly; asfreq would create Period[B].
                return values.asi8
            return values.asfreq(freq).asi8
        elif (
            isinstance(values, DatetimeIndex)
            and FreqGroup.from_period_dtype_code(dtype_code).value
            >= FreqGroup.FR_DAY.value
            and freq.base.nanos % Timedelta(1, unit=values.unit).value == 0
        ):
            # vectorized _get_datevalue, with the same float arithmetic
            base = freq.base.nanos // Timedelta(1, unit=values.unit).value
            i8values = values.tz_localize(None).asi8
            ordinals = i8values // base
            result = ordinals + (i8values - ordinals * base) / base
            result[values.isna()] = np.nan
            return result
        elif isinstance(values, Index):
            return values.map(lambda x: _get_datevalue(x, freq))
        elif isinstance(values, np.ndarray) and values.dtype.kind in "iuf":
            # Already ordinal-numeric (e.g. from PeriodIndex._mpl_repr);
            # nothing to convert.  GH#10578
            return values
        elif lib.infer_dtype(values, skipna=False) == "period":
            # https://github.com/pandas-dev/pandas/issues/24304
            # convert ndarray[period] -> ordinals
            if is_bday:
                return np.array([p.ordinal for p in values], dtype=np.int64)
            return PeriodIndex(values, freq=freq).asi8
        elif isinstance(values, (list, tuple, np.ndarray)):
            return [_get_datevalue(x, freq) for x in values]
        return values


def _get_datevalue(date, freq):
    if date is NaT:
        return np.nan
    if isinstance(date, Period):
        freq_obj = to_offset(freq, is_period=True)
        dtype_code = freq_obj._period_dtype_code
        if FreqGroup.from_period_dtype_code(dtype_code) == FreqGroup.FR_BUS:
            # Avoid creating deprecated Period[B] via asfreq.  If the Period
            # is already BDay, its ordinal IS the business-day count; otherwise
            # convert via timestamp.
            if date.freqstr == "B":
                return date.ordinal
            return bday_count(date.to_timestamp())
        return date.asfreq(freq).ordinal
    elif isinstance(date, (str, datetime, pydt.date, np.datetime64)):
        if isinstance(date, datetime) and date.tzinfo is not None:
            # match maybe_convert_index, which plots tz-aware data at wall time
            date = date.replace(tzinfo=None)
        freq_obj = to_offset(freq, is_period=True)
        dtype_code = freq_obj._period_dtype_code
        if FreqGroup.from_period_dtype_code(dtype_code) == FreqGroup.FR_BUS:
            # Avoid creating deprecated Period[B]; use numpy business-day count.
            return bday_count(date)
        if isinstance(date, datetime):
            # wall-clock time, matching how tz-aware indexes become periods;
            # avoids Period's tz-dropping warning
            date = date.replace(tzinfo=None)
        period = Period(date, freq)
        if FreqGroup.from_period_dtype_code(dtype_code).value < FreqGroup.FR_DAY.value:
            # Coarser axes keep flooring: their own data and user ticks sit
            #  at the period that contains them.
            return period.ordinal  # pyrefly: ignore[missing-attribute]
        # GH#18467 place off-period dates between ordinals instead of flooring;
        #  a string can still carry a tz, and Period used its wall time
        offset = Timestamp(date).tz_localize(None) - period.start_time  # pyrefly: ignore[missing-attribute]
        return period.ordinal + offset.value / freq_obj.base.nanos  # pyrefly: ignore[missing-attribute]
    elif is_integer(date) or is_float(date):
        return date
    elif date is None:
        return None
    raise ValueError(f"Unrecognizable date '{date}'")


# Datetime Conversion
class DatetimeConverter(mdates.DateConverter):
    @staticmethod
    def convert(values, unit, axis: Axis):  # pyrefly: ignore[bad-override-param-name]
        # Reached via e.g. `ax.set_xlim`

        # In tests as of 2025-09-24, unit is always None except for 3 tests
        #  that directly call this with unit="";
        #  axis is always specifically a matplotlib.axis.XAxis

        # values might be a 1-d array, or a list-like of arrays.
        if is_nested_list_like(values):
            values = [DatetimeConverter._convert_1d(v, unit, axis) for v in values]
        else:
            values = DatetimeConverter._convert_1d(values, unit, axis)
        return values

    @staticmethod
    def _convert_1d(values, unit, axis):
        def try_parse(values):
            try:
                return mdates.date2num(tools.to_datetime(values))
            except Exception:
                return values

        if isinstance(values, (datetime, pydt.date, np.datetime64, pydt.time)):
            return mdates.date2num(values)
        elif is_integer(values) or is_float(values):
            return values
        elif isinstance(values, str):
            return try_parse(values)
        elif isinstance(values, (list, tuple, np.ndarray, Index, Series)):
            if isinstance(values, Series):
                # https://github.com/matplotlib/matplotlib/issues/11391
                # Series was skipped. Convert to DatetimeIndex to get asi8
                values = Index(values)
            if isinstance(values, Index):
                values = values._values
            if not isinstance(values, np.ndarray):
                values = com.asarray_tuplesafe(values)

            if is_integer_dtype(values) or is_float_dtype(values):
                return values

            try:
                values = tools.to_datetime(values)
            except Exception:
                pass

            if isinstance(values, DatetimeIndex) and values.tz is not None:
                # date2num converts tz-aware values elementwise, which fails on NaT
                values = values.tz_convert(None)

            values = mdates.date2num(values)

        return values

    @staticmethod
    def axisinfo(unit: tzinfo | None, axis) -> munits.AxisInfo:
        """
        Return the :class:`~matplotlib.units.AxisInfo` for *unit*.

        *unit* is a tzinfo instance or None.
        The *axis* argument is required but not used.
        """
        tz = unit

        majloc = PandasAutoDateLocator(tz=tz)
        majfmt = PandasAutoDateFormatter(majloc, tz=tz)
        datemin = pydt.date(2000, 1, 1)
        datemax = pydt.date(2010, 1, 1)

        return munits.AxisInfo(
            majloc=majloc, majfmt=majfmt, label="", default_limits=(datemin, datemax)
        )


class PandasAutoDateFormatter(mdates.AutoDateFormatter):
    def __init__(self, locator, tz=None, defaultfmt: str = "%Y-%m-%d") -> None:  # pyrefly: ignore[missing-super-call]
        mdates.AutoDateFormatter.__init__(self, locator, tz, defaultfmt)


class PandasAutoDateLocator(mdates.AutoDateLocator):
    def get_locator(self, dmin, dmax):
        """Pick the best locator based on a distance."""
        tot_sec = (dmax - dmin).total_seconds()

        if abs(tot_sec) < self.minticks:
            self._freq = -1
            locator = MilliSecondLocator(self.tz)
            locator.set_axis(self.axis)

            # error: Item "None" of "Axis | _DummyAxis | _AxisWrapper | None"
            # has no attribute "get_data_interval"
            locator.axis.set_view_interval(  # type: ignore[union-attr]  # pyrefly: ignore[missing-attribute]
                *self.axis.get_view_interval()  # type: ignore[union-attr]  # pyrefly: ignore[missing-attribute]
            )
            locator.axis.set_data_interval(  # type: ignore[union-attr]  # pyrefly: ignore[missing-attribute]
                *self.axis.get_data_interval()  # type: ignore[union-attr]  # pyrefly: ignore[missing-attribute]
            )
            return locator

        return mdates.AutoDateLocator.get_locator(self, dmin, dmax)

    def _get_unit(self):
        return MilliSecondLocator.get_unit_generic(self._freq)


class MilliSecondLocator(mdates.DateLocator):
    UNIT = 1.0 / (24 * 3600 * 1000)

    def __init__(self, tz) -> None:  # pyrefly: ignore[missing-super-call]
        mdates.DateLocator.__init__(self, tz)
        self._interval = 1.0

    def _get_unit(self):  # pyrefly: ignore[bad-override]
        return self.get_unit_generic(-1)

    @staticmethod
    def get_unit_generic(freq):
        unit = mdates.RRuleLocator.get_unit_generic(freq)
        if unit < 0:
            return MilliSecondLocator.UNIT
        return unit

    def __call__(self):
        # if no data have been set, this will tank with a ValueError
        try:
            dmin, dmax = self.viewlim_to_dt()
        except ValueError:
            return []

        # We need to cap at the endpoints of valid datetime
        nmax, nmin = mdates.date2num((dmax, dmin))

        num = (nmax - nmin) * 86400 * 1000
        max_millis_ticks = 6
        for interval in [1, 10, 50, 100, 200, 500]:
            if num <= interval * (max_millis_ticks - 1):
                self._interval = interval
                break
            # We went through the whole loop without breaking, default to 1
            self._interval = 1000.0

        estimate = (nmax - nmin) / (self._get_unit() * self._get_interval())

        if estimate > self.MAXTICKS * 2:
            raise RuntimeError(
                "MillisecondLocator estimated to generate "
                f"{estimate:d} ticks from {dmin} to {dmax}: exceeds Locator.MAXTICKS"
                f"* 2 ({self.MAXTICKS * 2:d}) "
            )

        interval = self._get_interval()
        freq = f"{interval}ms"
        tz = self.tz.tzname(None)
        st = dmin.replace(tzinfo=None)
        ed = dmax.replace(tzinfo=None)
        all_dates = date_range(start=st, end=ed, freq=freq, tz=tz).astype(object)

        try:
            if len(all_dates) > 0:
                locs = self.raise_if_exceeds(mdates.date2num(all_dates))  # pyrefly: ignore[bad-argument-type]
                return locs
        except Exception:  # pragma: no cover
            pass

        lims = mdates.date2num([dmin, dmax])
        return lims

    def _get_interval(self):  # pyrefly: ignore[bad-override]
        return self._interval

    def autoscale(self):
        """
        Set the view limits to include the data range.
        """
        # We need to cap at the endpoints of valid datetime
        dmin, dmax = self.datalim_to_dt()

        vmin = mdates.date2num(dmin)
        vmax = mdates.date2num(dmax)

        return self.nonsingular(vmin, vmax)


# Fixed frequency dynamic tick locators and formatters

# -------------------------------------------------------------------------
# --- Locators ---
# -------------------------------------------------------------------------


def _get_default_annual_spacing(nyears) -> tuple[int, int]:
    """
    Returns a default spacing between consecutive ticks for annual data.
    """
    if nyears < 11:
        (min_spacing, maj_spacing) = (1, 1)
    elif nyears < 20:
        (min_spacing, maj_spacing) = (1, 2)
    elif nyears < 50:
        (min_spacing, maj_spacing) = (1, 5)
    elif nyears < 100:
        (min_spacing, maj_spacing) = (5, 10)
    elif nyears < 200:
        (min_spacing, maj_spacing) = (5, 25)
    elif nyears < 600:
        (min_spacing, maj_spacing) = (10, 50)
    else:
        factor = nyears // 1000 + 1
        (min_spacing, maj_spacing) = (factor * 20, factor * 100)
    return (min_spacing, maj_spacing)


def _period_break(
    dates: PeriodIndex | DatetimeIndex, period: str
) -> npt.NDArray[np.intp]:
    """
    Returns the indices where the given period changes.

    Parameters
    ----------
    dates : PeriodIndex or DatetimeIndex
        Array of intervals to monitor.
    period : str
        Name of the period to monitor.
    """
    mask = _period_break_mask(dates, period)
    return np.nonzero(mask)[0]  # pyrefly: ignore[no-any-return-implicit]


def _period_break_mask(
    dates: PeriodIndex | DatetimeIndex, period: str
) -> npt.NDArray[np.bool_]:
    # DatetimeIndex has no .week attribute; use .isocalendar().week instead
    if period == "week" and isinstance(dates, DatetimeIndex):
        current = dates.isocalendar().week.values
        previous = (dates - 1 * dates.freq).isocalendar().week.values  # type: ignore[operator]  # pyrefly: ignore[unsupported-operation]
    else:
        current = getattr(dates, period)
        previous = getattr(dates - 1 * dates.freq, period)  # type: ignore[operator]  # pyrefly: ignore[unsupported-operation]
    return current != previous  # pyrefly: ignore[no-any-return-explicit]


def has_level_label(label_flags: npt.NDArray[np.intp], vmin: float) -> bool:
    """
    Returns true if the ``label_flags`` indicate there is at least one label
    for this level.

    if the minimum view limit is not an exact integer, then the first tick
    label won't be shown, so we must adjust for that.
    """
    if label_flags.size == 0 or (
        label_flags.size == 1 and label_flags[0] == 0 and vmin % 1 > 0.0
    ):
        return False
    else:
        return True


def _get_periods_per_ymd(freq: BaseOffset) -> tuple[int, int, int]:
    # error: "BaseOffset" has no attribute "_period_dtype_code"
    dtype_code = freq._period_dtype_code  # type: ignore[attr-defined]  # pyrefly: ignore[missing-attribute]
    freq_group = FreqGroup.from_period_dtype_code(dtype_code)

    ppd = -1  # placeholder for above-day freqs

    if dtype_code >= FreqGroup.FR_HR.value:
        # error: "BaseOffset" has no attribute "_creso"
        ppd = periods_per_day(freq._creso)  # type: ignore[attr-defined]  # pyrefly: ignore[missing-attribute]
        ppm = 28 * ppd
        ppy = 365 * ppd
    elif freq_group == FreqGroup.FR_BUS:
        ppm = 19
        ppy = 261
    elif freq_group == FreqGroup.FR_DAY:
        ppm = 28
        ppy = 365
    elif freq_group == FreqGroup.FR_WK:
        ppm = 3
        ppy = 52
    elif freq_group == FreqGroup.FR_MTH:
        ppm = 1
        ppy = 12
    elif freq_group == FreqGroup.FR_QTR:
        ppm = -1  # placeholder
        ppy = 4
    elif freq_group == FreqGroup.FR_ANN:
        ppm = -1  # placeholder
        ppy = 1
    else:
        raise NotImplementedError(f"Unsupported frequency: {dtype_code}")

    return ppd, ppm, ppy


def _finder_view_bounds(
    vmin: float, vmax: float, freq: BaseOffset, anchor: int | None
) -> tuple[int, int]:
    """
    Integer view bounds for a finder's tick grid.

    The grid runs from the lower bound in steps of ``freq.n``, so that bound
    fixes its phase.  ``anchor`` is an ordinal the caller needs the grid to
    fall on: a bar plot pads its limits by half a period either side, which
    puts ``vmin`` below the first bar and would otherwise put every tick of a
    multiplied frequency between the bars.  Callers that do not care -- line
    plots, whose limits already sit on the data -- pass None and get the
    unshifted grid.
    """
    lo, hi = int(vmin), int(vmax)
    if anchor is not None:
        n = freq.n
        # the largest ordinal <= vmin that is congruent to anchor modulo n,
        # so the grid keeps covering the view but lands on the caller's data
        lo = anchor + int(np.floor((vmin - anchor) / n)) * n
    return lo, hi


@functools.cache
def _daily_finder(
    vmin: float, vmax: float, freq: BaseOffset, anchor: int | None = None
) -> np.ndarray:
    # error: "BaseOffset" has no attribute "_period_dtype_code"
    dtype_code = freq._period_dtype_code  # type: ignore[attr-defined]  # pyrefly: ignore[missing-attribute]
    freq_group = FreqGroup.from_period_dtype_code(dtype_code)

    periodsperday, periodspermonth, periodsperyear = _get_periods_per_ymd(freq)

    # When the frequency has a multiplier n > 1 (e.g. '1000ms' instead of
    # '1ms'), the period_range below steps by n, so span is n times smaller
    # than the raw ordinal count.  Adjust the per-day/month/year counts to
    # match so that the threshold comparisons remain correct.  GH#50355
    n = freq.n
    if n > 1:
        if periodsperday > 0:
            periodsperday = max(1, periodsperday // n)
            periodspermonth = 28 * periodsperday
            periodsperyear = 365 * periodsperday
        else:
            periodspermonth = max(1, periodspermonth // n)
            periodsperyear = max(1, periodsperyear // n)

    # save this for later usage
    vmin_orig = vmin
    (vmin, vmax) = _finder_view_bounds(vmin, vmax, freq, anchor)

    dates_: DatetimeIndex | PeriodIndex
    if freq_group == FreqGroup.FR_BUS:
        # BDay branch: use numpy business-day arithmetic to avoid
        #  (deprecated) Period[B].
        ordinals = np.arange(vmin, vmax + 1, step=freq.n, dtype=np.int64)
        dates_ = DatetimeIndex(
            bday_offset_array(ordinals).astype("datetime64[ns]"),
            freq=freq,
        )
    else:
        dates_ = period_range(
            start=Period(ordinal=vmin, freq=freq),
            end=Period(ordinal=vmax, freq=freq),
            freq=freq,
        )
        ordinals = dates_.asi8

    span = len(ordinals)

    # Initialize the output
    info = np.zeros(
        span, dtype=[("val", np.int64), ("maj", bool), ("min", bool), ("fmt", "|S20")]
    )
    info["val"][:] = ordinals
    info["fmt"][:] = ""
    info["maj"][[0, -1]] = True
    # .. and set some shortcuts
    info_maj = info["maj"]
    info_min = info["min"]
    info_fmt = info["fmt"]

    def first_label(label_flags):
        if (label_flags[0] == 0) and (label_flags.size > 1) and ((vmin_orig % 1) > 0.0):
            return label_flags[1]
        else:
            return label_flags[0]

    # Case 1. Less than a month
    if span <= periodspermonth:
        day_start = _period_break(dates_, "day")
        month_start = _period_break(dates_, "month")
        year_start = _period_break(dates_, "year")

        def _hour_finder(label_interval: int, force_year_start: bool) -> None:
            target = dates_.hour
            mask = _period_break_mask(dates_, "hour")
            info_maj[day_start] = True
            info_min[mask & (target % label_interval == 0)] = True
            info_fmt[mask & (target % label_interval == 0)] = "%H:%M"
            info_fmt[day_start] = "%H:%M\n%d-%b"
            info_fmt[year_start] = "%H:%M\n%d-%b\n%Y"
            if force_year_start and not has_level_label(year_start, vmin_orig):
                info_fmt[first_label(day_start)] = "%H:%M\n%d-%b\n%Y"

        def _minute_finder(label_interval: int) -> None:
            target = dates_.minute
            hour_start = _period_break(dates_, "hour")
            mask = _period_break_mask(dates_, "minute")
            info_maj[hour_start] = True
            info_min[mask & (target % label_interval == 0)] = True
            info_fmt[mask & (target % label_interval == 0)] = "%H:%M"
            info_fmt[day_start] = "%H:%M\n%d-%b"
            info_fmt[year_start] = "%H:%M\n%d-%b\n%Y"

        def _second_finder(label_interval: int) -> None:
            target = dates_.second
            minute_start = _period_break(dates_, "minute")
            mask = _period_break_mask(dates_, "second")
            info_maj[minute_start] = True
            info_min[mask & (target % label_interval == 0)] = True
            info_fmt[mask & (target % label_interval == 0)] = "%H:%M:%S"
            info_fmt[day_start] = "%H:%M:%S\n%d-%b"
            info_fmt[year_start] = "%H:%M:%S\n%d-%b\n%Y"

        # skip second/minute levels with no break in view (e.g. minutes for
        #  hourly data): no tick would get a label, GH#31548
        if span < periodsperday / 400 and _period_break_mask(dates_, "second").any():
            if span < periodsperday / 12000:
                _second_finder(1)
            elif span < periodsperday / 6000:
                _second_finder(2)
            elif span < periodsperday / 2400:
                _second_finder(5)
            elif span < periodsperday / 1200:
                _second_finder(10)
            elif span < periodsperday / 800:
                _second_finder(15)
            else:
                _second_finder(30)
        elif span < periodsperday / 6 and _period_break_mask(dates_, "minute").any():
            if span < periodsperday / 150:
                _minute_finder(1)
            elif span < periodsperday / 70:
                _minute_finder(2)
            elif span < periodsperday / 24:
                _minute_finder(5)
            elif span < periodsperday / 12:
                _minute_finder(15)
            else:
                _minute_finder(30)
        elif span < periodsperday / 2.5:
            _hour_finder(1, False)
        elif span < periodsperday / 1.5:
            _hour_finder(2, False)
        elif span < periodsperday * 1.25:
            _hour_finder(3, False)
        elif span < periodsperday * 2.5:
            _hour_finder(6, True)
        elif span < periodsperday * 4:
            _hour_finder(12, True)
        else:
            info_maj[month_start] = True
            info_min[day_start] = True
            info_fmt[day_start] = "%d"
            info_fmt[month_start] = "%d\n%b"
            info_fmt[year_start] = "%d\n%b\n%Y"
            if not has_level_label(year_start, vmin_orig):
                if not has_level_label(month_start, vmin_orig):
                    info_fmt[first_label(day_start)] = "%d\n%b\n%Y"
                else:
                    info_fmt[first_label(month_start)] = "%d\n%b\n%Y"

    # Case 2. Less than three months
    elif span <= periodsperyear // 4:
        month_start = _period_break(dates_, "month")
        info_maj[month_start] = True
        if dtype_code < FreqGroup.FR_HR.value:
            info["min"] = True
        else:
            day_start = _period_break(dates_, "day")
            info["min"][day_start] = True
        week_start = _period_break(dates_, "week")
        year_start = _period_break(dates_, "year")
        info_fmt[week_start] = "%d"
        info_fmt[month_start] = "\n\n%b"
        info_fmt[year_start] = "\n\n%b\n%Y"
        if not has_level_label(year_start, vmin_orig):
            if not has_level_label(month_start, vmin_orig):
                info_fmt[first_label(week_start)] = "\n\n%b\n%Y"
            else:
                info_fmt[first_label(month_start)] = "\n\n%b\n%Y"
    # Case 3. Less than 14 months ...............
    elif span <= 1.15 * periodsperyear:
        year_start = _period_break(dates_, "year")
        month_start = _period_break(dates_, "month")
        week_start = _period_break(dates_, "week")
        info_maj[month_start] = True
        info_min[week_start] = True
        info_min[year_start] = False
        info_min[month_start] = False
        info_fmt[month_start] = "%b"
        info_fmt[year_start] = "%b\n%Y"
        if not has_level_label(year_start, vmin_orig):
            info_fmt[first_label(month_start)] = "%b\n%Y"
    # Case 4. Less than 2.5 years ...............
    elif span <= 2.5 * periodsperyear:
        year_start = _period_break(dates_, "year")
        quarter_start = _period_break(dates_, "quarter")
        month_start = _period_break(dates_, "month")
        info_maj[quarter_start] = True
        info_min[month_start] = True
        info_fmt[quarter_start] = "%b"
        info_fmt[year_start] = "%b\n%Y"
    # Case 4. Less than 4 years .................
    elif span <= 4 * periodsperyear:
        year_start = _period_break(dates_, "year")
        month_start = _period_break(dates_, "month")
        info_maj[year_start] = True
        info_min[month_start] = True
        info_min[year_start] = False

        month_break = dates_[month_start].month
        jan_or_jul = month_start[(month_break == 1) | (month_break == 7)]
        info_fmt[jan_or_jul] = "%b"
        info_fmt[year_start] = "%b\n%Y"
    # Case 5. Less than 11 years ................
    elif span <= 11 * periodsperyear:
        year_start = _period_break(dates_, "year")
        quarter_start = _period_break(dates_, "quarter")
        info_maj[year_start] = True
        info_min[quarter_start] = True
        info_min[year_start] = False
        info_fmt[year_start] = "%Y"
    # Case 6. More than 12 years ................
    else:
        year_start = _period_break(dates_, "year")
        year_break = dates_[year_start].year
        nyears = span / periodsperyear
        (min_anndef, maj_anndef) = _get_default_annual_spacing(nyears)
        major_idx = year_start[(year_break % maj_anndef == 0)]
        info_maj[major_idx] = True
        minor_idx = year_start[(year_break % min_anndef == 0)]
        info_min[minor_idx] = True
        info_fmt[major_idx] = "%Y"

    return info


@functools.cache
def _monthly_finder(
    vmin: float, vmax: float, freq: BaseOffset, anchor: int | None = None
) -> np.ndarray:
    _, _, periodsperyear = _get_periods_per_ymd(freq)

    vmin_orig = vmin
    (vmin, vmax) = _finder_view_bounds(vmin, vmax, freq, anchor)
    span = vmax - vmin + 1

    # Initialize the output
    info = np.zeros(
        span, dtype=[("val", int), ("maj", bool), ("min", bool), ("fmt", "|S8")]
    )
    info["val"] = np.arange(vmin, vmax + 1)
    dates_ = info["val"]
    info["fmt"] = ""
    year_start = (dates_ % 12 == 0).nonzero()[0]
    info_maj = info["maj"]
    info_fmt = info["fmt"]

    if span <= 1.15 * periodsperyear:
        info_maj[year_start] = True
        info["min"] = True

        info_fmt[:] = "%b"
        info_fmt[year_start] = "%b\n%Y"

        if not has_level_label(year_start, vmin_orig):
            if dates_.size > 1:
                idx = 1
            else:
                idx = 0
            info_fmt[idx] = "%b\n%Y"

    elif span <= 2.5 * periodsperyear:
        quarter_start = (dates_ % 3 == 0).nonzero()
        info_maj[year_start] = True
        # TODO: Check the following : is it really info['fmt'] ?
        #  2023-09-15 this is reached in test_finder_monthly
        info["fmt"][quarter_start] = True
        info["min"] = True

        info_fmt[quarter_start] = "%b"
        info_fmt[year_start] = "%b\n%Y"

    elif span <= 4 * periodsperyear:
        info_maj[year_start] = True
        info["min"] = True

        jan_or_jul = (dates_ % 12 == 0) | (dates_ % 12 == 6)
        info_fmt[jan_or_jul] = "%b"
        info_fmt[year_start] = "%b\n%Y"

    elif span <= 11 * periodsperyear:
        quarter_start = (dates_ % 3 == 0).nonzero()
        info_maj[year_start] = True
        info["min"][quarter_start] = True

        info_fmt[year_start] = "%Y"

    else:
        nyears = span / periodsperyear
        (min_anndef, maj_anndef) = _get_default_annual_spacing(nyears)
        years = dates_[year_start] // 12 + 1
        major_idx = year_start[(years % maj_anndef == 0)]
        info_maj[major_idx] = True
        info["min"][year_start[(years % min_anndef == 0)]] = True

        info_fmt[major_idx] = "%Y"

    return info


@functools.cache
def _quarterly_finder(
    vmin: float, vmax: float, freq: BaseOffset, anchor: int | None = None
) -> np.ndarray:
    _, _, periodsperyear = _get_periods_per_ymd(freq)
    vmin_orig = vmin
    (vmin, vmax) = _finder_view_bounds(vmin, vmax, freq, anchor)
    span = vmax - vmin + 1

    info = np.zeros(
        span, dtype=[("val", int), ("maj", bool), ("min", bool), ("fmt", "|S8")]
    )
    info["val"] = np.arange(vmin, vmax + 1)
    info["fmt"] = ""
    dates_ = info["val"]
    info_maj = info["maj"]
    info_fmt = info["fmt"]
    year_start = (dates_ % 4 == 0).nonzero()[0]

    if span <= 3.5 * periodsperyear:
        info_maj[year_start] = True
        info["min"] = True

        info_fmt[:] = "Q%q"
        info_fmt[year_start] = "Q%q\n%F"
        if not has_level_label(year_start, vmin_orig):
            if dates_.size > 1:
                idx = 1
            else:
                idx = 0
            info_fmt[idx] = "Q%q\n%F"

    elif span <= 11 * periodsperyear:
        info_maj[year_start] = True
        info["min"] = True
        info_fmt[year_start] = "%F"

    else:
        # https://github.com/pandas-dev/pandas/pull/47602
        years = dates_[year_start] // 4 + 1970
        nyears = span / periodsperyear
        (min_anndef, maj_anndef) = _get_default_annual_spacing(nyears)
        major_idx = year_start[(years % maj_anndef == 0)]
        info_maj[major_idx] = True
        info["min"][year_start[(years % min_anndef == 0)]] = True
        info_fmt[major_idx] = "%F"

    return info


@functools.cache
def _annual_finder(
    vmin: float, vmax: float, freq: BaseOffset, anchor: int | None = None
) -> np.ndarray:
    # Note: small difference here vs other finders in adding 1 to vmax
    (vmin, vmax) = _finder_view_bounds(vmin, vmax + 1, freq, anchor)
    span = vmax - vmin + 1

    info = np.zeros(
        span, dtype=[("val", int), ("maj", bool), ("min", bool), ("fmt", "|S8")]
    )
    info["val"] = np.arange(vmin, vmax + 1)
    info["fmt"] = ""
    dates_ = info["val"]

    (min_anndef, maj_anndef) = _get_default_annual_spacing(span)
    major_idx = dates_ % maj_anndef == 0
    minor_idx = dates_ % min_anndef == 0
    info["maj"][major_idx] = True
    info["min"][minor_idx] = True
    info["fmt"][major_idx] = "%Y"

    return info


def get_finder(freq: BaseOffset):
    # error: "BaseOffset" has no attribute "_period_dtype_code"
    dtype_code = freq._period_dtype_code  # type: ignore[attr-defined]  # pyrefly: ignore[missing-attribute]
    fgroup = FreqGroup.from_period_dtype_code(dtype_code)

    if fgroup == FreqGroup.FR_ANN:
        return _annual_finder
    elif fgroup == FreqGroup.FR_QTR:
        return _quarterly_finder
    elif fgroup == FreqGroup.FR_MTH:
        return _monthly_finder
    elif (dtype_code >= FreqGroup.FR_BUS.value) or fgroup == FreqGroup.FR_WK:
        return _daily_finder
    else:  # pragma: no cover
        raise NotImplementedError(f"Unsupported frequency: {dtype_code}")


class TimeSeries_DateLocator(mpl.ticker.Locator):  # pyrefly: ignore[implicit-import]
    """
    Locates the ticks along an axis controlled by a :class:`Series`.

    Parameters
    ----------
    freq : BaseOffset
        Valid frequency specifier.
    minor_locator : bool, default False
        Whether the locator is for minor ticks.
    dynamic_mode : bool, default True
        Whether the locator should work in dynamic mode.
    """

    axis: Axis  # pyrefly: ignore[bad-override-mutable-attribute, uninitialized-instance-variable]

    def __init__(
        self,
        freq: BaseOffset,
        minor_locator: bool = False,
        dynamic_mode: bool = True,
        plot_obj=None,
        anchor: int | None = None,
    ) -> None:
        freq = to_offset(freq, is_period=True)
        self.freq = freq
        self.isminor = minor_locator
        self.plot_obj = plot_obj
        self.anchor = anchor
        self.finder = get_finder(freq)

    def _get_default_locs(self, vmin, vmax):
        """Returns the default locations of ticks."""
        locator = self.finder(vmin, vmax, self.freq, self.anchor)

        if self.isminor:
            return np.compress(locator["min"], locator["val"])
        return np.compress(locator["maj"], locator["val"])

    def __call__(self):
        """Return the locations of the ticks."""
        vi = tuple(self.axis.get_view_interval())
        vmin, vmax = vi
        if vmax < vmin:
            vmin, vmax = vmax, vmin
        return self._get_default_locs(vmin, vmax)

    def autoscale(self):
        """
        Sets the view limits to the nearest multiples of base that contain the
        data.
        """
        (vmin, vmax) = self.axis.get_data_interval()

        locs = self._get_default_locs(vmin, vmax)
        (vmin, vmax) = locs[[0, -1]]
        if vmin == vmax:
            vmin -= 1
            vmax += 1
        return mpl.transforms.nonsingular(vmin, vmax)  # pyrefly: ignore[implicit-import]


# -------------------------------------------------------------------------
# --- Formatter ---
# -------------------------------------------------------------------------


class TimeSeries_DateFormatter(mpl.ticker.Formatter):  # pyrefly: ignore[implicit-import]
    """
    Formats the ticks along an axis controlled by a :class:`PeriodIndex`.

    Parameters
    ----------
    freq : BaseOffset
        Valid frequency specifier.
    minor_locator : bool, default False
        Whether the current formatter should apply to minor ticks (True) or
        major ticks (False).
    dynamic_mode : bool, default True
        Whether the formatter works in dynamic mode or not.
    """

    axis: Axis  # pyrefly: ignore[bad-override-mutable-attribute, uninitialized-instance-variable]

    def __init__(
        self,
        freq: BaseOffset,
        minor_locator: bool = False,
        dynamic_mode: bool = True,
        plot_obj=None,
        anchor: int | None = None,
    ) -> None:
        freq = to_offset(freq, is_period=True)
        self.freq = freq
        self.formatdict: dict[Any, Any] | None = None
        self.isminor = minor_locator
        self.plot_obj = plot_obj
        self.anchor = anchor
        self.finder = get_finder(freq)

    def _set_default_format(self, vmin, vmax):
        """Returns the default ticks spacing."""
        info = self.finder(vmin, vmax, self.freq, self.anchor)

        if self.isminor:
            format = np.compress(info["min"] & np.logical_not(info["maj"]), info)
        else:
            format = np.compress(info["maj"], info)
        self.formatdict = {x: f for (x, _, _, f) in format}
        return self.formatdict

    def set_locs(self, locs) -> None:
        """Sets the locations of the ticks"""
        # don't actually use the locs. This is just needed to work with
        # matplotlib. Force to use vmin, vmax

        super().set_locs(locs)

        (vmin, vmax) = tuple(self.axis.get_view_interval())
        if vmax < vmin:
            (vmin, vmax) = (vmax, vmin)
        self._set_default_format(vmin, vmax)

    def __call__(self, x, pos: int | None = 0) -> str:
        # error: "BaseOffset" has no attribute "_period_dtype_code"
        dtype_code = self.freq._period_dtype_code  # type: ignore[attr-defined]  # pyrefly: ignore[missing-attribute]
        freq_group = FreqGroup.from_period_dtype_code(dtype_code)
        is_bday = freq_group == FreqGroup.FR_BUS

        if self.isminor:
            # our minor labels assume our own ticks, e.g. "Feb" next to "Jan\n2015"
            if not isinstance(
                self.axis.get_major_locator(), TimeSeries_DateLocator
            ) or not isinstance(self.axis.get_minor_locator(), TimeSeries_DateLocator):
                return ""
        elif not isinstance(self.axis.get_major_locator(), TimeSeries_DateLocator):
            # user-placed ticks (e.g. ax.set_xticks) mostly miss formatdict,
            # so label each one in full, GH#18881
            ordinal = round(x)
            if abs(x - ordinal) > 1e-6:
                if (
                    isinstance(
                        self.axis.get_major_locator(),
                        mpl.ticker.FixedLocator,  # pyrefly: ignore[implicit-import]
                    )
                    and freq_group.value >= FreqGroup.FR_DAY.value
                ):
                    # a user's datetime between periods, placed exactly by
                    #  _get_datevalue (GH#18467): label its own time
                    floor = int(np.floor(x))
                    # whole microseconds drop float error, e.g. 03:19:59.99999993
                    offset = int(round((x - floor) * self.freq.base.nanos, -3))
                    start = Period(ordinal=floor, freq=self.freq).start_time
                    return str(start + Timedelta(offset, "ns"))
                # e.g. MaxNLocator after zooming in; between periods, so no label
                return ""
            if is_bday:
                return bday_to_datetime(ordinal).strftime("%Y-%m-%d")
            period = Period(ordinal=ordinal, freq=self.freq)
            if freq_group == FreqGroup.FR_WK:
                # str() of a weekly period is a "start/end" range
                return period.strftime("%Y-%m-%d")
            return str(period)

        if self.formatdict is None:
            return ""
        else:
            fmt = self.formatdict.pop(x, "")
            if isinstance(fmt, np.bytes_):
                fmt = fmt.decode("utf-8")
            if is_bday:
                # Use bday_to_datetime to avoid (deprecated) Period[B]
                return bday_to_datetime(int(x)).strftime(fmt)
            period = Period(ordinal=int(x), freq=self.freq)
            assert isinstance(period, Period)
            return period.strftime(fmt)


class TimeSeries_TimedeltaFormatter(mpl.ticker.Formatter):  # pyrefly: ignore[implicit-import]
    """
    Formats the ticks along an axis controlled by a :class:`TimedeltaIndex`.
    """

    def __init__(self, unit: TimeUnit = "ns"):
        self.unit = unit
        super().__init__()

    axis: Axis  # pyrefly: ignore[bad-override-mutable-attribute, uninitialized-instance-variable]

    @staticmethod
    def format_timedelta_ticks(x, pos, n_decimals: int, exp: int = 9) -> str:
        """
        Convert seconds to 'D days HH:MM:SS.F'
        """
        s, ns = divmod(x, 10**exp)
        m, s = divmod(s, 60)
        h, m = divmod(m, 60)
        d, h = divmod(h, 24)
        decimals = int(ns * 10 ** (n_decimals - exp))
        s = f"{int(h):02d}:{int(m):02d}:{int(s):02d}"
        if n_decimals > 0:
            s += f".{decimals:0{n_decimals}d}"
        if d != 0:
            s = f"{int(d):d} days {s}"
        return s

    def __call__(self, x, pos: int | None = 0) -> str:
        exp = {"ns": 9, "us": 6, "ms": 3, "s": 0}[self.unit]
        (vmin, vmax) = tuple(self.axis.get_view_interval())
        n_decimals = min(int(np.ceil(np.log10(100 * 10**exp / abs(vmax - vmin)))), exp)
        return self.format_timedelta_ticks(x, pos, n_decimals, exp)
