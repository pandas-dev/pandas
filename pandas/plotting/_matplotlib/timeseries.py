# TODO: Use the fact that axis can have units to simplify the process

from __future__ import annotations

from datetime import date
import functools
from typing import (
    TYPE_CHECKING,
    Any,
    cast,
)

import numpy as np

from pandas._libs.tslibs import (
    BaseOffset,
    Period,
    to_offset,
)
from pandas._libs.tslibs.dtypes import (
    OFFSET_TO_PERIOD_FREQSTR,
    FreqGroup,
)

from pandas.core.dtypes.common import is_integer_dtype
from pandas.core.dtypes.generic import (
    ABCDatetimeIndex,
    ABCPeriodIndex,
    ABCTimedeltaIndex,
)

from pandas import (
    DatetimeIndex,
    Index,
)

from pandas.io.formats.printing import pprint_thing
from pandas.plotting._matplotlib.converter import (
    PeriodConverter,
    TimeSeries_DateFormatter,
    TimeSeries_DateLocator,
    TimeSeries_TimedeltaFormatter,
    bday_count_array,
    bday_offset_array,
    bday_to_datetime,
)
from pandas.tseries.frequencies import (
    get_period_alias,
    is_subperiod,
    is_superperiod,
)

if TYPE_CHECKING:
    from collections.abc import Sequence
    from datetime import timedelta

    from matplotlib.axes import Axes
    from matplotlib.axis import Axis

    from pandas._typing import NDFrameT

    from pandas import Series

# ---------------------------------------------------------------------
# Plotting functions and monkey patches


def _asfreq_plotting(index: Index, freq: str | BaseOffset) -> Index:
    """
    Re-express a time-series plotting index at frequency ``freq``.

    ``index`` is a DatetimeIndex, a PeriodIndex, or a plain int64 index of
    business-day ordinals -- the representation used for BDay data to avoid the
    deprecated Period[B].  Returns int64 business-day ordinals when ``freq`` is
    business-daily, otherwise a PeriodIndex at ``freq``.
    """
    if isinstance(index, ABCDatetimeIndex):
        # Convert timestamps directly rather than via a coarser Period, which
        # would move e.g. month-end dates to the 1st (GH#11574).
        source_freq = _get_index_freq(index)
        index = index.tz_localize(None)
        if _get_period_alias(freq) == "B":
            # Avoid creating deprecated Period[B]; use numpy business-day
            # arithmetic to map each timestamp to its business-day ordinal.
            dates = _roll_to_bday(index, source_freq)
            return Index(bday_count_array(dates), dtype=np.int64)
        return index.to_period(freq)
    if _get_period_alias(freq) == "B":
        if is_integer_dtype(index):
            # already business-day ordinals
            return index
        # PeriodIndex -> timestamps -> business-day ordinals
        dti = index.to_timestamp()  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
        return Index(bday_count_array(dti.values), dtype=np.int64)
    if is_integer_dtype(index):
        # business-day ordinals -> timestamps -> PeriodIndex at freq
        dt64 = bday_offset_array(np.asarray(index, dtype=np.int64))
        return DatetimeIndex(dt64).to_period(freq)
    return index.asfreq(freq, how="S")  # type: ignore[attr-defined]  # ty: ignore[missing-attribute, unsound-return]


def _roll_to_bday(index: DatetimeIndex, source_freq: BaseOffset | None) -> np.ndarray:
    """
    Move weekend dates to a business day, staying within their period at
    ``source_freq`` where possible.

    Rolls forward by default, but rolls back when only that keeps the date in
    its own period, e.g. a Saturday month-end or a W-SUN date.
    """
    days = index.values.astype("datetime64[D]")
    forward = np.busday_offset(days, 0, roll="forward")
    alias = None if source_freq is None else _get_period_alias(source_freq)
    if alias is None or (forward == days).all():
        return forward
    backward = np.busday_offset(days, 0, roll="backward")
    periods = index.to_period(alias)
    use_backward = (DatetimeIndex(forward).to_period(alias) != periods) & (
        DatetimeIndex(backward).to_period(alias) == periods
    )
    return np.where(use_backward, backward, forward)


def maybe_resample(
    series: Series,
    ax: Axes,
    kwargs: dict[str, Any],
    index_freq: str | None = None,
    timestamps: Index | None = None,
):
    # resample against axes freq if necessary
    # timestamps is the DatetimeIndex series was converted from, if any; the
    # returned timestamps line up with the returned series, or are None

    if "how" in kwargs:
        raise ValueError(
            "'how' is not a valid keyword for plotting functions. If plotting "
            "multiple objects on shared axes, resample manually first."
        )

    freq, ax_freq = _get_freq(ax, series, index_freq)

    if freq is None:  # pragma: no cover
        raise ValueError("Cannot use dynamic axis without frequency info")

    if ax_freq is not None and freq != ax_freq:
        if is_superperiod(freq, ax_freq):  # upsample input
            series = series.copy(deep=False)
            index = series.index if timestamps is None else timestamps
            series.index = _asfreq_plotting(index, ax_freq)
            freq = ax_freq
        elif _is_sup(freq, ax_freq):  # one is weekly
            how = "last"
            if timestamps is not None:
                series = series.copy(deep=False)
                series.index = _asfreq_plotting(timestamps, "D")
            elif is_integer_dtype(series.index):
                # business-day ordinals cannot be resampled; re-express them
                # as daily Periods first (GH#66222)
                series = series.copy(deep=False)
                series.index = _asfreq_plotting(series.index, "D")
            series = getattr(series.resample("D"), how)().dropna()  # ty: ignore[unsound-assignment]
            series = getattr(series.resample(ax_freq), how)().dropna()  # ty: ignore[unsound-assignment]
            freq = ax_freq
            if timestamps is not None:
                # put each weekly bin on its last day, where the timestamps of
                # weekly data fall
                timestamps = series.index.asfreq("D", how="E").to_timestamp()  # type: ignore[attr-defined]  # ty: ignore[unsound-assignment]
        elif is_subperiod(freq, ax_freq) or _is_sub(freq, ax_freq):
            _upsample_others(ax, freq, kwargs)  # ty: ignore[invalid-argument-type]
        else:  # pragma: no cover
            raise ValueError("Incompatible frequency conversion")
    return freq, series, timestamps


def _is_sub(f1: str, f2: str) -> bool:
    return (f1.startswith("W") and is_subperiod("D", f2)) or (
        f2.startswith("W") and is_subperiod(f1, "D")
    )


def _is_sup(f1: str, f2: str) -> bool:
    return (f1.startswith("W") and is_superperiod("D", f2)) or (
        f2.startswith("W") and is_superperiod(f1, "D")
    )


def _upsample_others(ax: Axes, freq: BaseOffset, kwargs: dict[str, Any]) -> None:
    legend = ax.get_legend()
    lines, labels = _replot_ax(ax, freq)
    _replot_ax(ax, freq)

    other_ax = None
    if hasattr(ax, "left_ax"):
        other_ax = ax.left_ax
    if hasattr(ax, "right_ax"):
        other_ax = ax.right_ax

    if other_ax is not None:
        rlines, rlabels = _replot_ax(other_ax, freq)  # ty: ignore[invalid-argument-type]
        lines.extend(rlines)
        labels.extend(rlabels)

    if legend is not None and kwargs.get("legend", True) and len(lines) > 0:
        title: str | None = legend.get_title().get_text()
        if title == "None":
            title = None
        ax.legend(lines, labels, loc="best", title=title)


def _replot_ax(ax: Axes, freq: BaseOffset):
    _drop_removed_lines(ax)
    data = getattr(ax, "_plot_data", None)

    # clear current axes and data
    # TODO #54485
    ax._plot_data = []  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
    ax.clear()

    decorate_axes(ax, freq)

    lines = []
    labels = []
    if data is not None:
        stacks = set()
        for series, kind, kwds, _ in data:
            index = _asfreq_plotting(series.index, freq)

            # for tsplot
            plotf = kind
            if isinstance(plotf, str):
                from pandas.plotting._matplotlib import PLOT_CLASSES

                plot_cls = PLOT_CLASSES[plotf]
                plotf = plot_cls._plot
                # the stack's first column may have been removed
                stacking_id = kwds.get("stacking_id")
                if stacking_id not in stacks:
                    stacks.add(stacking_id)
                    # only the line/area plot classes define _initialize_stacker
                    plot_cls._initialize_stacker(  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
                        ax, stacking_id, len(series)
                    )

            values = np.asarray(series._values)
            line = plotf(ax, index._mpl_repr(), values, **kwds)[0]
            # keep the cached index as-is so a later replot also converts from
            # the original timestamps
            # TODO #54485
            ax._plot_data.append((series, kind, kwds, line))  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
            lines.append(line)
            labels.append(pprint_thing(series.name))

    return lines, labels


def _drop_removed_lines(ax: Axes) -> None:
    """
    Forget cached series whose line (or area fill) is no longer on ``ax``.

    Once ``ax.clear()`` has removed every one of them, the axes freq is reset
    as well, so the cleared axes plots like a new one (GH#54485).
    """
    data = getattr(ax, "_plot_data", None)
    if not data:
        return
    # errorbar(fmt="none") draws no data line; such entries are never dropped
    live = [entry for entry in data if entry[-1] is None or entry[-1].axes is ax]
    # TODO #54485
    ax._plot_data = live  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
    # True after clear() (or relim() with nothing left); after line.remove()
    # other artists may still be drawn in this freq's units
    if not live and ax.ignore_existing_data_limits:
        ax.freq = None  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
        ax.xaxis.freq = None  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]


def decorate_axes(ax: Axes, freq: BaseOffset) -> None:
    """Initialize axes for time-series plotting"""
    if not hasattr(ax, "_plot_data"):
        # TODO #54485
        ax._plot_data = []  # type: ignore[attr-defined]  # ty: ignore[invalid-assignment]

    # TODO #54485
    ax.freq = freq  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
    xaxis = ax.get_xaxis()
    # TODO #54485
    xaxis.freq = freq  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]


def _get_ax_freq(ax: Axes):
    """
    Get the freq attribute of the ax object if set.
    Also checks shared axes (eg when using secondary yaxis, sharex=True
    or twinx)
    """
    ax_freq = _live_ax_freq(ax)
    if ax_freq is None:
        # check for left/right ax in case of secondary yaxis
        if hasattr(ax, "left_ax"):
            ax_freq = _live_ax_freq(ax.left_ax)  # ty: ignore[invalid-argument-type]
        elif hasattr(ax, "right_ax"):
            ax_freq = _live_ax_freq(ax.right_ax)  # ty: ignore[invalid-argument-type]
    if ax_freq is None:
        # check if a shared ax (sharex/twinx) has already freq set
        shared_axes = ax.get_shared_x_axes().get_siblings(ax)
        if len(shared_axes) > 1:
            for shared_ax in shared_axes:
                ax_freq = _live_ax_freq(shared_ax)
                if ax_freq is not None:
                    break
    return ax_freq


def _live_ax_freq(ax: Axes):
    _drop_removed_lines(ax)
    return getattr(ax, "freq", None)


def _get_period_alias(freq: timedelta | BaseOffset | str) -> str | None:
    if isinstance(freq, BaseOffset):
        n = freq.n
        try:
            freqstr = freq.rule_code
        except NotImplementedError:
            # DateOffset and Easter have no rule_code, see GH#26921
            return None
    else:
        offset = to_offset(freq, is_period=True)
        n = offset.n
        freqstr = offset.rule_code

    alias = get_period_alias(freqstr)
    if alias is None:
        return None
    # Don't apply multiplier for business days — Period[B] is deprecated
    # and the special-case BDay handling doesn't support multiplied freq.
    if alias == "B":
        return alias
    # Use abs(n) because the sign only indicates traversal direction
    # (e.g. descending DatetimeIndex infers freq "-1D"), not period span.
    # GH#64819
    n = abs(n)
    if n != 1:
        return f"{n}{alias}"
    return alias


def _get_freq(ax: Axes, series: Series, index_freq: str | None = None):
    # index_freq is non-None when the caller already knows the frequency from
    # maybe_convert_index; for BDay data that produces an int64 ordinal index
    # (to avoid the deprecated Period[B]) which carries no freq of its own, so
    # the frequency cannot be re-derived here.
    freq: Any = index_freq
    if freq is None:
        # get frequency from data
        freq = getattr(series.index, "freq", None)
        if freq is None:
            freq = getattr(series.index, "_inferred_freq_str", None)
            freq = to_offset(freq, is_period=True)

    ax_freq = _get_ax_freq(ax)

    # use axes freq if no data freq
    if freq is None:
        freq = ax_freq

    # get the period frequency
    freq = _get_period_alias(freq)  # ty: ignore[invalid-argument-type]
    return freq, ax_freq


def use_dynamic_x(ax: Axes, index: Index) -> bool:
    freq = _get_index_freq(index)
    ax_freq = _get_ax_freq(ax)

    if freq is None:  # convert irregular if axes has freq info
        freq = ax_freq
    # do not use tsplot if irregular was plotted first, also on a shared-x
    # sibling (GH#40470); on a sibling only date lines count (GH#71436)
    elif ax_freq is None and (
        len(ax.get_lines()) > 0
        or any(
            _has_date_lines(shared_ax)
            for shared_ax in ax.get_shared_x_axes().get_siblings(ax)
        )
    ):
        return False

    if freq is None:
        return False

    freq_str = _get_period_alias(freq)

    if freq_str is None:
        return False

    # GH#2571: for DatetimeIndex, fall back to non-dynamic plotting if the
    # timestamps don't align with the inferred period frequency. We only
    # inspect the first element because the index has a (possibly inferred)
    # freq, so the rest are evenly spaced relative to it.
    if isinstance(index, ABCDatetimeIndex):
        # error: "BaseOffset" has no attribute "_period_dtype_code"
        freq_str = OFFSET_TO_PERIOD_FREQSTR.get(freq_str, freq_str)
        base = to_offset(freq_str, is_period=True)._period_dtype_code  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
        if base <= FreqGroup.FR_DAY.value:
            # Daily-or-coarser: any midnight timestamp is valid (e.g. month-end
            # dates plotted monthly). Avoids tz_localize() on DST gaps.
            return index[:1].is_normalized  # ty: ignore[unsound-return]
        period = Period(index[0].tz_localize(None), freq_str)
        assert isinstance(period, Period)
        # GH#62936: compare wall-clock times. Localizing the period's timestamp
        # back to index.tz raises when it is ambiguous or nonexistent (DST).
        return period.to_timestamp() == index[0].tz_localize(None)
    return True


def _has_date_lines(ax: Axes) -> bool:
    # A line drawn at matplotlib date numbers keeps its dates as the original
    # x data; period-ordinal lines, bar error caps and axhline are numeric.
    for line in ax.get_lines():
        xdata = cast("Sequence[Any]", line.get_xdata(orig=True))
        if len(xdata) > 0 and isinstance(xdata[0], (date, np.datetime64)):
            return True
    return False


def get_period_offset(ax: Axes, index: Index) -> BaseOffset | None:
    """
    Resolve the period frequency to plot `index` with on `ax`, or None.

    The freq is resolved the same way :func:`use_dynamic_x` resolves it, since
    that is what decides whether the dynamic date axis is used at all: the
    index ``freq`` attribute may be unset even when the index is regular (the
    freq is then inferred), and an already-decorated axes carries the freq of
    whatever was plotted on it first.  The result is normalized to a period
    offset, because an axes stores its freq as a period alias string.
    """
    freq = _get_index_freq(index)
    if freq is None:
        freq = _get_ax_freq(ax)
    if freq is None:
        return None

    freq_str = _get_period_alias(freq)
    if freq_str is None:
        return None
    freq_str = OFFSET_TO_PERIOD_FREQSTR.get(freq_str, freq_str)
    return to_offset(freq_str, is_period=True)


def _get_index_freq(index: Index) -> BaseOffset | None:
    freq = getattr(index, "freq", None)
    if freq is None:
        freq = getattr(index, "_inferred_freq_str", None)
        freq = to_offset(freq)
    return freq  # ty: ignore[unsound-return]


def maybe_convert_index(ax: Axes, data: NDFrameT) -> tuple[NDFrameT, str | None]:
    # Convert DatetimeIndex to ordinal-integer index for plotting, so the
    # x-axis uses consecutive integers rather than matplotlib date2num floats.
    # This ensures evenly-spaced points: for BDay freq, Fri→Mon is a 1-unit
    # step rather than a 3-unit gap.  See GH#1482.
    # Also return the freq alias used for the conversion, or None if the index
    # is not datetime-like: the int64 ordinal index produced for "B" carries
    # no freq of its own, so callers cannot re-derive it from the result.
    freq_str: str | None = None
    if isinstance(data.index, (ABCDatetimeIndex, ABCPeriodIndex)):
        freq = _get_index_freq(data.index)

        if freq is None:
            freq = _get_ax_freq(ax)

        if freq is None:
            raise ValueError("Could not get frequency alias for plotting")

        freq_str = _get_period_alias(freq)

        if isinstance(data.index, ABCDatetimeIndex):
            # use_dynamic_x has already rejected a freq with no period alias
            assert freq_str is not None
            data = data.copy(deep=False)
            data.index = _asfreq_plotting(data.index, freq_str)
        elif isinstance(data.index, ABCPeriodIndex):
            if freq_str == "B":
                # Extract the existing Period[B] ordinals as plain int64 to
                # avoid creating new (deprecated) Period[B] objects.
                data = data.copy(deep=False)
                data.index = Index(data.index.asi8, dtype=np.int64)
            else:
                data.index = data.index.asfreq(freq=freq_str, how="start")
    return data, freq_str


# Patch methods for subplot.


def _format_coord(freq, t, y) -> str:
    if _get_period_alias(freq) == "B":
        # Avoid creating deprecated Period[B]; convert ordinal to datetime
        # using numpy business-day arithmetic.
        return f"t = {bday_to_datetime(int(t)).strftime('%Y-%m-%d')}  y = {y:8f}"
    time_period = Period(ordinal=int(t), freq=freq)
    return f"t = {time_period}  y = {y:8f}"


def set_period_converter(ax: Axes) -> None:
    """
    Register PeriodConverter on the x-axis of ``ax``.

    The x-axis holds plain int64 ordinals (Period ordinals for PeriodIndex
    plots; business-day ordinals for BDay), so matplotlib's units machinery
    never registers a converter of its own.  Setting it explicitly is what lets
    ax.set_xlim("2020-01-01"), axvline(timestamp) and user-supplied datetime
    xticks map to those ordinals via _get_datevalue().
    """
    xaxis = ax.get_xaxis()
    if hasattr(xaxis, "set_converter"):
        # matplotlib >= 3.10: only set if not already a PeriodConverter
        if not isinstance(xaxis.get_converter(), PeriodConverter):
            xaxis.set_converter(PeriodConverter())
    else:
        xaxis.converter = PeriodConverter()


def adopt_period_converter(ax: Axes) -> None:
    """
    Give ``ax`` a PeriodConverter at a shared-x sibling's freq if it has none.

    matplotlib does not share converters, so datetimes plotted on a sibling of a
    time-series axes would otherwise land at date-numbers far outside the shared
    limits (GH#40470).  Skipped once ``clear()`` has reset the shared tick
    formatter, as the sibling's time-series setup no longer applies.
    """
    xaxis: Axis = ax.get_xaxis()
    if xaxis.get_converter() is not None or not isinstance(
        xaxis.get_major_formatter(), TimeSeries_DateFormatter
    ):
        return
    for other in ax.get_shared_x_axes().get_siblings(ax):
        other_xaxis = other.get_xaxis()
        freq = getattr(other_xaxis, "freq", None)
        if freq is not None and isinstance(
            other_xaxis.get_converter(), PeriodConverter
        ):
            # TODO #54485
            xaxis.freq = freq  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
            set_period_converter(ax)
            return


def format_dateaxis(
    subplot,
    freq: BaseOffset,
    index: Index,
    anchor: int | None = None,
) -> None:
    """
    Pretty-formats the date axis (x-axis).

    Major and minor ticks are automatically set for the frequency of the
    current underlying series.  As the dynamic mode is activated by
    default, changing the limits of the x axis will intelligently change
    the positions of the ticks.

    ``anchor`` is an ordinal the tick grid has to land on; a bar plot passes
    the ordinal of its first bar, since its axis limits sit half a period
    below it.  Line plots leave it unset.
    """
    import matplotlib.pyplot as plt

    # handle index specific formatting
    # Note: DatetimeIndex does not use this
    # interface. DatetimeIndex uses matplotlib.date directly
    if isinstance(index, ABCPeriodIndex) or _get_period_alias(freq) == "B":
        # For BDay freq the index is a plain int64 of business-day ordinals
        # (not a PeriodIndex) to avoid the deprecated Period[B].  The tick
        # locator and formatter both operate on those ordinals directly.
        majlocator = TimeSeries_DateLocator(
            freq,
            dynamic_mode=True,
            minor_locator=False,
            plot_obj=subplot,
            anchor=anchor,
        )
        minlocator = TimeSeries_DateLocator(
            freq,
            dynamic_mode=True,
            minor_locator=True,
            plot_obj=subplot,
            anchor=anchor,
        )
        subplot.xaxis.set_major_locator(majlocator)
        subplot.xaxis.set_minor_locator(minlocator)

        majformatter = TimeSeries_DateFormatter(
            freq,
            dynamic_mode=True,
            minor_locator=False,
            plot_obj=subplot,
            anchor=anchor,
        )
        minformatter = TimeSeries_DateFormatter(
            freq,
            dynamic_mode=True,
            minor_locator=True,
            plot_obj=subplot,
            anchor=anchor,
        )
        subplot.xaxis.set_major_formatter(majformatter)
        subplot.xaxis.set_minor_formatter(minformatter)

        # x and y coord info
        subplot.format_coord = functools.partial(_format_coord, freq)

        set_period_converter(subplot)

    elif isinstance(index, ABCTimedeltaIndex):
        subplot.xaxis.set_major_formatter(TimeSeries_TimedeltaFormatter(index.unit))
    else:
        raise TypeError("index type not supported")

    plt.draw_if_interactive()


def prepare_ts_data(
    series: Series,
    ax: Axes,
    kwargs: dict[str, Any],
    index_freq: str | None = None,
    timestamps: Index | None = None,
) -> tuple[BaseOffset | str, Series, Index | None]:
    freq, data, timestamps = maybe_resample(series, ax, kwargs, index_freq, timestamps)  # ty: ignore[unsound-assignment]

    # Set ax with freq info
    decorate_axes(ax, freq)  # ty: ignore[invalid-argument-type]
    # digging deeper
    if hasattr(ax, "left_ax"):
        decorate_axes(ax.left_ax, freq)  # ty: ignore[invalid-argument-type]
    if hasattr(ax, "right_ax"):
        decorate_axes(ax.right_ax, freq)  # ty: ignore[invalid-argument-type]

    return freq, data, timestamps  # ty: ignore[unsound-return]
