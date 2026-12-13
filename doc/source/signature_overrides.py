"""
Define signature overrides for Cython classes used in the documentation.

Cython classes do not expose the signature for documentation
building. We must overwrite the signature manually for it to
appear in the docs. See
https://github.com/cython/cython/issues/3873
"""

from datetime import timedelta
import inspect

import pandas as pd

_OFFSET_PARAMETERS = {
    "n": inspect.Parameter(
        "n",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=1,
    ),
    "normalize": inspect.Parameter(
        "normalize",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=False,
    ),
    "weekmask": inspect.Parameter(
        "weekmask",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default="Mon Tue Wed Thu Fri",
    ),
    "holidays": inspect.Parameter(
        "holidays",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=None,
    ),
    "calendar": inspect.Parameter(
        "calendar",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=None,
    ),
    "offset": inspect.Parameter(
        "offset",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=timedelta(0),
    ),
    "month": inspect.Parameter(
        "month",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=None,
    ),
    "startingMonth": inspect.Parameter(
        "startingMonth",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=None,
    ),
    "start": inspect.Parameter(
        "start",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default="09:00",
    ),
    "end": inspect.Parameter(
        "end",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default="17:00",
    ),
    "weekday": inspect.Parameter(
        "weekday",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=None,
    ),
    "method": inspect.Parameter(
        "method",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=3,
    ),
    "day_of_month": inspect.Parameter(
        "day_of_month",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=15,
    ),
    # FY5253 and FY5253Quarter use different defaults for weekday and
    # startingMonth than Week and the quarter offsets, so they get their own keys
    "fy_weekday": inspect.Parameter(
        "weekday",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=0,
    ),
    "fy_startingMonth": inspect.Parameter(
        "startingMonth",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=1,
    ),
    "variation": inspect.Parameter(
        "variation",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default="nearest",
    ),
    "qtr_with_extra_week": inspect.Parameter(
        "qtr_with_extra_week",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=1,
    ),
    "week": inspect.Parameter(
        "week",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=0,
    ),
    "wom_weekday": inspect.Parameter(
        "weekday",
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        default=0,
    ),
    "kwds": inspect.Parameter("kwds", inspect.Parameter.VAR_KEYWORD),
}

_OFFSET_SIGNATURES = {
    pd.tseries.offsets.DateOffset: (
        "n",
        "normalize",
        "kwds",
    ),
    pd.tseries.offsets.BusinessDay: (
        "n",
        "normalize",
        "offset",
    ),
    pd.tseries.offsets.CustomBusinessDay: (
        "n",
        "normalize",
        "weekmask",
        "holidays",
        "calendar",
        "offset",
    ),
    pd.tseries.offsets.BYearEnd: (
        "n",
        "normalize",
        "month",
    ),
    pd.tseries.offsets.BYearBegin: (
        "n",
        "normalize",
        "month",
    ),
    pd.tseries.offsets.YearBegin: (
        "n",
        "normalize",
        "month",
    ),
    pd.tseries.offsets.QuarterEnd: (
        "n",
        "normalize",
        "startingMonth",
    ),
    pd.tseries.offsets.QuarterBegin: (
        "n",
        "normalize",
        "startingMonth",
    ),
    pd.tseries.offsets.HalfYearEnd: (
        "n",
        "normalize",
        "startingMonth",
    ),
    pd.tseries.offsets.HalfYearBegin: (
        "n",
        "normalize",
        "startingMonth",
    ),
    pd.tseries.offsets.BHalfYearEnd: (
        "n",
        "normalize",
        "startingMonth",
    ),
    pd.tseries.offsets.BHalfYearBegin: (
        "n",
        "normalize",
        "startingMonth",
    ),
    pd.tseries.offsets.BQuarterEnd: (
        "n",
        "normalize",
        "startingMonth",
    ),
    pd.tseries.offsets.BQuarterBegin: (
        "n",
        "normalize",
        "startingMonth",
    ),
    pd.tseries.offsets.BusinessHour: (
        "n",
        "normalize",
        "start",
        "end",
        "offset",
    ),
    pd.tseries.offsets.CustomBusinessHour: (
        "n",
        "normalize",
        "weekmask",
        "holidays",
        "calendar",
        "start",
        "end",
        "offset",
    ),
    pd.tseries.offsets.MonthEnd: (
        "n",
        "normalize",
    ),
    pd.tseries.offsets.MonthBegin: (
        "n",
        "normalize",
    ),
    pd.tseries.offsets.Tick: (
        "n",
        "normalize",
    ),
    pd.tseries.offsets.Day: (
        "n",
        "normalize",
    ),
    pd.tseries.offsets.Hour: (
        "n",
        "normalize",
    ),
    pd.tseries.offsets.Minute: (
        "n",
        "normalize",
    ),
    pd.tseries.offsets.Second: (
        "n",
        "normalize",
    ),
    pd.tseries.offsets.Milli: (
        "n",
        "normalize",
    ),
    pd.tseries.offsets.Micro: (
        "n",
        "normalize",
    ),
    pd.tseries.offsets.Nano: (
        "n",
        "normalize",
    ),
    pd.tseries.offsets.BusinessMonthEnd: (
        "n",
        "normalize",
    ),
    pd.tseries.offsets.BusinessMonthBegin: (
        "n",
        "normalize",
    ),
    pd.tseries.offsets.CustomBusinessMonthEnd: (
        "n",
        "normalize",
        "weekmask",
        "holidays",
        "calendar",
        "offset",
    ),
    pd.tseries.offsets.CustomBusinessMonthBegin: (
        "n",
        "normalize",
        "weekmask",
        "holidays",
        "calendar",
        "offset",
    ),
    pd.tseries.offsets.SemiMonthEnd: (
        "n",
        "normalize",
        "day_of_month",
    ),
    pd.tseries.offsets.SemiMonthBegin: (
        "n",
        "normalize",
        "day_of_month",
    ),
    pd.tseries.offsets.YearEnd: (
        "n",
        "normalize",
        "month",
    ),
    pd.tseries.offsets.Week: (
        "n",
        "normalize",
        "weekday",
    ),
    pd.tseries.offsets.Easter: (
        "n",
        "normalize",
        "method",
    ),
    pd.tseries.offsets.FY5253: (
        "n",
        "normalize",
        "fy_weekday",
        "fy_startingMonth",
        "variation",
    ),
    pd.tseries.offsets.FY5253Quarter: (
        "n",
        "normalize",
        "fy_weekday",
        "fy_startingMonth",
        "qtr_with_extra_week",
        "variation",
    ),
    pd.tseries.offsets.WeekOfMonth: (
        "n",
        "normalize",
        "week",
        "wom_weekday",
    ),
    pd.tseries.offsets.LastWeekOfMonth: (
        "n",
        "normalize",
        "wom_weekday",
    ),
}


def apply_signature_overrides() -> None:
    for offset_class, parameter_names in _OFFSET_SIGNATURES.items():
        signature = inspect.Signature(
            parameters=[_OFFSET_PARAMETERS[name] for name in parameter_names]
        )

        # compare _params because a bare Tick() cannot be compared with ==
        assert (
            offset_class()._params
            == offset_class(
                **{
                    name: param.default
                    for name, param in signature.parameters.items()
                    if param.kind is not inspect.Parameter.VAR_KEYWORD
                }
            )._params
        )

        offset_class.__signature__ = signature
