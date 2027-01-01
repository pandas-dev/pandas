"""
Helper functions to generate range-like data for DatetimeArray
(and possibly TimedeltaArray/PeriodArray)
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pandas._libs.lib import i8max
from pandas._libs.tslibs import (
    BaseOffset,
    Day,
    OutOfBoundsDatetime,
    Tick,
    Timedelta,
    Timestamp,
    iNaT,
)
from pandas._libs.tslibs.offsets import (
    HalfYearOffset,
    MonthOffset,
    QuarterOffset,
    SemiMonthOffset,
    Week,
    YearOffset,
)

from pandas.core.construction import range_to_ndarray

if TYPE_CHECKING:
    from pandas._typing import (
        TimeUnit,
        npt,
    )


def generate_regular_range(
    start: Timestamp | Timedelta | None,
    end: Timestamp | Timedelta | None,
    periods: int | None,
    freq: BaseOffset,
    unit: TimeUnit = "ns",
) -> npt.NDArray[np.intp]:
    """
    Generate a range of dates or timestamps with the spans between dates
    described by the given `freq` DateOffset.

    Parameters
    ----------
    start : Timedelta, Timestamp or None
        First point of produced date range.
    end : Timedelta, Timestamp or None
        Last point of produced date range.
    periods : int or None
        Number of periods in produced date range.
    freq : Tick
        Describes space between dates in produced date range.
    unit : {'s', 'ms', 'us', 'ns'}, default "ns"
        The resolution the output is meant to represent.

    Returns
    -------
    ndarray[np.int64]
        Representing the given resolution.
    """
    istart = start._value if start is not None else None
    iend = end._value if end is not None else None
    if isinstance(freq, Day):
        # In contexts without a timezone, a Day offset is unambiguously
        #  interpretable as Timedelta-like.
        td = Timedelta(days=freq.n)
    else:
        freq.nanos  # raises if non-fixed frequency
        assert isinstance(freq, Tick)
        td = Timedelta(freq)
    b: int
    e: int
    try:
        td = td.as_unit(unit, round_ok=False)
    except ValueError as err:
        raise ValueError(
            f"freq={freq} is incompatible with unit={unit}. "
            "Use a lower freq or a higher unit instead."
        ) from err
    stride = int(td._value)  # pyrefly: ignore[unnecessary-type-conversion]

    if periods is None and istart is not None and iend is not None:
        b = istart
        # cannot just use e = Timestamp(end) + 1 because arange breaks when
        # stride is too large, see GH10887
        e = b + (iend - b) // stride * stride + stride // 2 + 1
    elif istart is not None and periods is not None:
        b = istart
        e = _generate_range_overflow_safe(b, periods, stride, side="start")
    elif iend is not None and periods is not None:
        e = iend + stride
        b = _generate_range_overflow_safe(e, periods, stride, side="end")
    else:
        raise ValueError(
            "at least 'start' or 'end' should be specified if a 'period' is given."
        )

    return range_to_ndarray(range(b, e, stride))


def generate_daily_offset_range(
    start: Timestamp | None,
    end: Timestamp | None,
    periods: int | None,
    freq: BaseOffset,
    unit: TimeUnit = "ns",
) -> npt.NDArray[np.int64]:
    """
    Generate a range for offsets whose on-offset dates are a subset of a
    daily grid, by generating a daily range and filtering.

    This is a performance optimization (GH#16463) for offsets like BusinessDay
    that implement ``_get_daily_offset_mask``. Instead of iteratively applying
    the offset, we generate a daily range and filter it vectorized.

    Parameters
    ----------
    start : Timestamp or None
    end : Timestamp or None
    periods : int or None
    freq : BaseOffset
        Must have ``_supports_daily_offset_mask`` and ``n >= 1``
        (caller ensures both).
    unit : str, default "ns"

    Returns
    -------
    ndarray[int64]
        The filtered i8 values.
    """
    abs_n = freq.n  # caller ensures n >= 1

    # Resolve the endpoints with offset arithmetic so the on-offset count is
    # exact regardless of holidays/weekmasks. The old ``needed * 7 + 6``-day
    # buffer assumed >=1 on-offset day per 7 calendar days, which fails for e.g.
    # a CustomBusinessDay whose holidays blank out whole weeks -- the result was
    # then silently short (GH#64648 post-merge). Arithmetic runs on normalized
    # dates with the time-of-day re-attached, so ``normalize=True`` offsets
    # don't strip it from the output (GH#44025).
    if periods is not None and end is not None:
        # end + periods: anchor at the last on-offset date <= end so that
        # ``periods`` on-offset dates are returned (GH#64834).
        tod: Timedelta = end - end.normalize()
        anchor: Timestamp = Timestamp(freq.rollback(end.normalize()))
        start = (anchor - (periods - 1) * freq + tod).as_unit(unit)
        end = (anchor + tod).as_unit(unit)
    else:
        # start is guaranteed non-None here by the caller (exactly two of
        # start/end/periods are given, and this branch is not end+periods).
        assert start is not None
        # Roll an off-offset start forward to the first on-offset date (n >= 1).
        tod = start - start.normalize()
        anchor = Timestamp(freq.rollforward(start.normalize()))
        start = (anchor + tod).as_unit(unit)
        if periods is not None:
            # start + periods.
            end = (anchor + (periods - 1) * freq + tod).as_unit(unit)

    i8values = generate_regular_range(start, end, None, Day(), unit=unit)
    dt64 = i8values.view(f"datetime64[{unit}]")
    i8values = i8values[freq._get_daily_offset_mask(dt64)]  # type: ignore[attr-defined]  # pyrefly: ignore[missing-attribute]

    if abs_n > 1:
        # start is the first on-offset date and end the last, so a forward
        # stride anchored at the front lands on end (GH#64648, GH#65604).
        i8values = i8values[::abs_n]

    return i8values  # pyrefly: ignore[no-any-return-explicit]


# Anchored offsets with a vectorized _add_datetime_ndarray, for which k steps
#  of ``freq`` from an on-offset date land where one step of ``k * freq`` does.
#  Not RelativeDeltaOffset: DateOffset(months=1) steps Jan 31 -> Feb 29 -> Mar 29,
#  but 2 * DateOffset(months=1) gives Mar 31.
_MULTIPLES_RANGE_OFFSETS = (
    HalfYearOffset,
    MonthOffset,
    QuarterOffset,
    SemiMonthOffset,
    Week,
    YearOffset,
)


def supports_multiples_range(freq: BaseOffset) -> bool:
    """
    Whether :func:`generate_multiples_range` can generate a range of ``freq``.
    """
    # _add_datetime_ndarray leaves normalize to its caller
    return (
        isinstance(freq, _MULTIPLES_RANGE_OFFSETS)
        and freq.n != 0
        and not freq.normalize
    )


def generate_multiples_range(
    start: Timestamp,
    end: Timestamp,
    periods: int | None,
    freq: BaseOffset,
    unit: TimeUnit,
) -> npt.NDArray[np.int64]:
    """
    Generate ``start + k * freq`` for ``k = 0, 1, ...`` up to ``end``.

    The vectorized equivalent of stepping ``freq`` from ``start``, for offsets
    where :func:`supports_multiples_range` holds. Each round shifts the values
    so far by ``len(values) * freq``, doubling them, so a range of ``n`` values
    takes about ``log2(n)`` vectorized additions.

    Parameters
    ----------
    start : Timestamp
        The first on-offset date, as ``_range_endpoints`` resolves it.
    end : Timestamp
        The bound to generate up to (down to, for negative ``n``), as
        ``_range_endpoints`` resolves it; on-offset only when ``periods`` is given.
    periods : int or None
        The number of values, if known; otherwise generate up to ``end``.
    freq : BaseOffset
    unit : str

    Returns
    -------
    ndarray[int64]
    """
    forward = freq.n > 0
    if (start > end) if forward else (start < end):
        return np.array([], dtype=np.int64)

    dtype = np.dtype(f"M8[{unit}]")
    end_i8 = end.as_unit(unit)._value
    i8values = np.array([start.as_unit(unit)._value], dtype=np.int64)
    while True:
        count = len(i8values)
        if periods is not None:
            if count >= periods:
                break
            # stop at the last value, which the caller already computed, so as
            #  not to overflow past it
            take = min(count, periods - count)
        elif (i8values[-1] >= end_i8) if forward else (i8values[-1] <= end_i8):
            break
        else:
            take = count
        shifted = (count * freq)._add_datetime_ndarray(i8values[:take].view(dtype))
        i8values = np.concatenate([i8values, shifted.view(np.int64)])

    if periods is None:
        if forward:
            i8values = i8values[: i8values.searchsorted(end_i8, side="right")]
        else:
            i8values = i8values[i8values >= end_i8]
    return i8values


def generate_linspace_range(
    start_i8: int, end_i8: int, periods: int
) -> npt.NDArray[np.int64]:
    """
    Generate evenly spaced integers from start to end, both included.

    Like ``np.linspace(start_i8, end_i8, periods, dtype="int64")``, including
    rounding down, but exact, whereas np.linspace computes in float64.

    Parameters
    ----------
    start_i8, end_i8 : int
    periods : int

    Returns
    -------
    np.ndarray[int64]
    """
    if periods < 0:
        raise ValueError(f"Number of samples, {periods}, must be non-negative.")

    div = max(int(periods) - 1, 1)  # pyrefly: ignore[unnecessary-type-conversion]
    quot, rem = divmod(end_i8 - start_i8, div)

    # The results fit in int64 but end - start may not, so rely on uint64
    #  arithmetic wrapping around
    steps = np.arange(periods, dtype=np.uint64)
    result = steps * np.uint64(quot % 2**64)
    result += steps * np.uint64(rem) // np.uint64(div)
    result += np.uint64(start_i8 % 2**64)
    return result.view(np.int64)


def trim_range_endpoints(
    i8values: npt.NDArray[np.int64],
    start_i8: int | None,
    end_i8: int | None,
    left_inclusive: bool,
    right_inclusive: bool,
) -> npt.NDArray[np.int64]:
    """
    Drop the generated values that sit on an excluded endpoint.

    Parameters
    ----------
    i8values : np.ndarray[int64]
        The generated range, including any values on its endpoints.
    start_i8, end_i8 : int or None
        The endpoints as integers in the unit of ``i8values``; None to treat
        the first/last value as the endpoint.
    left_inclusive, right_inclusive : bool

    Returns
    -------
    np.ndarray[int64]
    """
    if left_inclusive and right_inclusive:
        return i8values

    # NaT endpoints (from nonexistent/ambiguous="NaT") are never equal
    if start_i8 is not None and start_i8 == end_i8 and start_i8 != iNaT:
        return i8values[1:-1]

    if not left_inclusive and len(i8values):
        if start_i8 is None or i8values[0] == start_i8:
            i8values = i8values[1:]
    if not right_inclusive and len(i8values):
        if end_i8 is None or i8values[-1] == end_i8:
            i8values = i8values[:-1]
    return i8values


def _generate_range_overflow_safe(
    endpoint: int, periods: int, stride: int, side: str = "start"
) -> int:
    """
    Calculate the second endpoint for passing to np.arange, checking
    to avoid an integer overflow.  Catch OverflowError and re-raise
    as OutOfBoundsDatetime.

    Parameters
    ----------
    endpoint : int
        nanosecond timestamp of the known endpoint of the desired range
    periods : int
        number of periods in the desired range
    stride : int
        nanoseconds between periods in the desired range
    side : {'start', 'end'}
        which end of the range `endpoint` refers to

    Returns
    -------
    other_end : int

    Raises
    ------
    OutOfBoundsDatetime
    """
    # GH#14187 raise instead of incorrectly wrapping around
    assert side in ["start", "end"]

    i64max = np.uint64(i8max)
    msg = f"Cannot generate range with {side}={endpoint} and periods={periods}"

    with np.errstate(over="raise"):
        # if periods * strides cannot be multiplied within the *uint64* bounds,
        #  we cannot salvage the operation by recursing, so raise
        try:
            addend = np.uint64(periods) * np.uint64(np.abs(stride))
        except FloatingPointError as err:
            raise OutOfBoundsDatetime(msg) from err

    if np.abs(addend) <= i64max:
        # relatively easy case without casting concerns
        return _generate_range_overflow_safe_signed(endpoint, periods, stride, side)

    elif (endpoint > 0 and side == "start" and stride > 0) or (
        endpoint < 0 < stride and side == "end"
    ):
        # no chance of not-overflowing
        raise OutOfBoundsDatetime(msg)

    elif side == "end" and endpoint - stride <= i64max < endpoint:
        # in _generate_regular_range we added `stride` thereby overflowing
        #  the bounds.  Adjust to fix this.
        return _generate_range_overflow_safe(
            endpoint - stride, periods - 1, stride, side
        )

    # split into smaller pieces
    mid_periods = periods // 2
    remaining = periods - mid_periods
    assert 0 < remaining < periods, (remaining, periods, endpoint, stride)

    midpoint = int(_generate_range_overflow_safe(endpoint, mid_periods, stride, side))  # pyrefly: ignore[unnecessary-type-conversion]
    return _generate_range_overflow_safe(midpoint, remaining, stride, side)


def _generate_range_overflow_safe_signed(
    endpoint: int, periods: int, stride: int, side: str
) -> int:
    """
    A special case for _generate_range_overflow_safe where `periods * stride`
    can be calculated without overflowing int64 bounds.
    """
    assert side in ["start", "end"]
    if side == "end":
        stride *= -1

    with np.errstate(over="raise"):
        addend = np.int64(periods) * np.int64(stride)
        try:
            # easy case with no overflows
            result = np.int64(endpoint) + addend
            if result == iNaT:
                # Putting this into a DatetimeArray/TimedeltaArray
                #  would incorrectly be interpreted as NaT
                raise OverflowError
            return int(result)
        except (FloatingPointError, OverflowError):
            # with endpoint negative and addend positive we risk
            #  FloatingPointError; with reversed signed we risk OverflowError
            pass

        # if stride and endpoint had opposite signs, then endpoint + addend
        #  should never overflow.  so they must have the same signs
        assert (stride > 0 and endpoint >= 0) or (stride < 0 and endpoint <= 0)

        if stride > 0:
            # watch out for very special case in which we just slightly
            #  exceed implementation bounds, but when passing the result to
            #  np.arange will get a result slightly within the bounds

            uresult = np.uint64(endpoint) + np.uint64(addend)
            i64max = np.uint64(i8max)
            assert uresult > i64max
            if uresult <= i64max + np.uint64(stride):
                return int(uresult)

    raise OutOfBoundsDatetime(
        f"Cannot generate range with {side}={endpoint} and periods={periods}"
    )
