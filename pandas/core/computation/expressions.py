"""
Expressions
-----------

Offer fast expression evaluation through numexpr

"""

from __future__ import annotations

import operator
from typing import TYPE_CHECKING
import warnings

import numpy as np

from pandas._config.config import _global_config as config

from pandas.util._exceptions import find_stack_level

from pandas.core import roperator
from pandas.core.computation.check import (
    NUMEXPR_BLOCKED_VERSION,
    NUMEXPR_INSTALLED,
    warn_numexpr_blocked,
)

if NUMEXPR_INSTALLED:
    import numexpr as ne

if TYPE_CHECKING:
    from pandas._typing import FuncType

_TEST_MODE: bool | None = None
_TEST_RESULT: list[bool] = []
USE_NUMEXPR = NUMEXPR_INSTALLED
_evaluate: FuncType | None = None
_where: FuncType | None = None

# the set of dtypes that we will allow pass to numexpr
_ALLOWED_DTYPES = {
    "evaluate": {"int64", "int32", "float64", "float32", "bool"},
    "where": {"int64", "float64", "bool"},
}

# the minimum prod shape that we will use numexpr
_MIN_ELEMENTS = 1_000_000


def set_use_numexpr(v: bool = True) -> None:
    # set/unset to use numexpr
    global USE_NUMEXPR
    if NUMEXPR_INSTALLED:
        USE_NUMEXPR = v

    # choose what we are going to do
    global _evaluate, _where

    if USE_NUMEXPR:
        _evaluate = _evaluate_numexpr
        _where = _where_numexpr
    elif v and NUMEXPR_BLOCKED_VERSION is not None:
        _evaluate = _evaluate_blocked
        _where = _where_blocked
    else:
        _evaluate = _evaluate_standard
        _where = _where_standard


def set_numexpr_threads(n=None) -> None:
    # if we are using numexpr, set the threads to n
    # otherwise reset
    if NUMEXPR_INSTALLED and USE_NUMEXPR:
        if n is None:
            n = ne.detect_number_of_cores()
        ne.set_num_threads(n)


def _evaluate_standard(op, op_str, left_op, right_op):
    """
    Standard evaluation.
    """
    if _TEST_MODE:
        _store_test_result(False)
    return op(left_op, right_op)


def _evaluate_blocked(op, op_str, left_op, right_op):
    """
    Standard evaluation, warning that an unusable numexpr was skipped.
    """
    if _can_use_numexpr(op, op_str, left_op, right_op, "evaluate"):
        warn_numexpr_blocked()
    return _evaluate_standard(op, op_str, left_op, right_op)


def _can_use_numexpr(op, op_str, left_op, right_op, dtype_check) -> bool:
    """return left_op boolean if we WILL be using numexpr"""
    if op_str == "**" and not any(
        operand.dtype.kind == "f"
        if hasattr(operand, "dtype")
        else isinstance(operand, float)
        for operand in [left_op, right_op]
    ):
        # numexpr computes integer pow in float64, losing precision GH#54546
        return False
    if op_str is not None:
        # required min elements (otherwise we are adding overhead)
        if left_op.size > _MIN_ELEMENTS:
            # check for dtype compatibility
            dtypes: set[str] = set()
            for o in [left_op, right_op]:
                # ndarray and Series Case
                if hasattr(o, "dtype"):
                    dtypes |= {o.dtype.name}

            if "float32" in dtypes and dtypes & {"int32", "int64"}:
                # numexpr computes int with float32 in float32, numpy in float64,
                #  losing precision GH#71272
                return False

            # allowed are a superset
            if not len(dtypes) or _ALLOWED_DTYPES[dtype_check] >= dtypes:
                return True

    return False


def normalize_numexpr_result(result):
    """
    View a numexpr result with numpy's canonical dtype for its itemsize/kind.

    numexpr may return e.g. ``longlong`` where numpy's int64 is ``long``; the
    two compare equal but have different ``dtype.type``, see GH#17945.
    """
    if isinstance(result, np.ndarray):
        canonical = np.dtype(result.dtype.str)
        # only view when needed, so the result otherwise keeps owning its data
        if canonical.type is not result.dtype.type:
            result = result.view(canonical)
    return result


def _evaluate_numexpr(op, op_str, left_op, right_op):
    result = None

    if _can_use_numexpr(op, op_str, left_op, right_op, "evaluate"):
        left_value = left_op
        right_value = right_op
        if type(right_value) in (int, float):
            # numexpr treats Python scalars as int64/float64 instead of weak
            # scalars (NEP 50), e.g. float32 * float -> float64; cast to the
            # NumPy result dtype first (GH#61951).
            try:
                right_value = np.result_type(left_value, right_value).type(right_value)
            except OverflowError:
                # scalar does not fit the array dtype (e.g. int32 + 2**40);
                # fall back to NumPy, which raises or compares correctly
                return _evaluate_standard(op, op_str, left_op, right_op)

        if op.__name__.strip("_").startswith("r"):
            # we were originally called by a reversed op method
            left_value, right_value = right_value, left_value

        try:
            result = ne.evaluate(
                f"left_value {op_str} right_value",
                local_dict={"left_value": left_value, "right_value": right_value},
                casting="safe",
            )
        except TypeError:
            # fall back to numpy for anything numexpr rejects
            pass
        except NotImplementedError:
            if _bool_arith_fallback(op_str, left_value, right_value):
                pass
            else:
                raise
        else:
            result = normalize_numexpr_result(result)

    if _TEST_MODE:
        _store_test_result(result is not None)

    if result is None:
        result = _evaluate_standard(op, op_str, left_op, right_op)

    return result


_op_str_mapping = {
    operator.add: "+",
    roperator.radd: "+",
    operator.mul: "*",
    roperator.rmul: "*",
    operator.sub: "-",
    roperator.rsub: "-",
    operator.truediv: "/",
    roperator.rtruediv: "/",
    # numexpr's floordiv disagrees with numpy on inf, e.g. inf // 2.0
    operator.floordiv: None,
    roperator.rfloordiv: None,
    # we require Python semantics for mod of negative for backwards compatibility
    # see https://github.com/pydata/numexpr/issues/365
    # so sticking with unaccelerated for now GH#36552
    operator.mod: None,
    roperator.rmod: None,
    operator.pow: "**",
    roperator.rpow: "**",
    operator.eq: "==",
    operator.ne: "!=",
    operator.le: "<=",
    operator.lt: "<",
    operator.ge: ">=",
    operator.gt: ">",
    operator.and_: "&",
    roperator.rand_: "&",
    operator.or_: "|",
    roperator.ror_: "|",
    operator.xor: "^",
    roperator.rxor: "^",
    divmod: None,
    roperator.rdivmod: None,
}


def _where_standard(cond, left_op, right_op):
    # Caller is responsible for extracting ndarray if necessary
    return np.where(cond, left_op, right_op)


def _where_blocked(cond, left_op, right_op):
    if _can_use_numexpr(None, "where", left_op, right_op, "where"):
        warn_numexpr_blocked()
    return _where_standard(cond, left_op, right_op)


def _where_numexpr(cond, left_op, right_op):
    # Caller is responsible for extracting ndarray if necessary
    result = None

    if _can_use_numexpr(None, "where", left_op, right_op, "where"):
        result = ne.evaluate(
            "where(cond_value, a_value, b_value)",
            local_dict={"cond_value": cond, "a_value": left_op, "b_value": right_op},
            casting="safe",
        )
        result = normalize_numexpr_result(result)

    if result is None:
        result = _where_standard(cond, left_op, right_op)

    return result


# turn myself on
set_use_numexpr(config["compute"]["use_numexpr"])


def _has_bool_dtype(x):
    try:
        return x.dtype == bool
    except AttributeError:
        return isinstance(x, (bool, np.bool_))


_BOOL_OP_UNSUPPORTED = {"-": "^"}


def _bool_arith_fallback(op_str, left_op, right_op) -> bool:
    """
    Check if we should fallback to the python `_evaluate_standard` in case
    of an unsupported operation by numexpr, which is the case for some
    boolean ops.
    """
    if _has_bool_dtype(left_op) and _has_bool_dtype(right_op):
        if op_str in _BOOL_OP_UNSUPPORTED:
            warnings.warn(
                f"evaluating in Python space because the {op_str!r} "
                "operator is not supported by numexpr for the bool dtype, "
                f"use {_BOOL_OP_UNSUPPORTED[op_str]!r} instead.",
                stacklevel=find_stack_level(),
            )
            return True
    return False


def evaluate(op, left_op, right_op, use_numexpr: bool = True):
    """
    Evaluate and return the expression of the op on left_op and right_op.

    Parameters
    ----------
    op : the actual operand
    left_op : left operand
    right_op : right operand
    use_numexpr : bool, default True
        Whether to try to use numexpr.
    """
    op_str = _op_str_mapping[op]
    if op_str is not None:
        if use_numexpr:
            # error: "None" not callable
            return _evaluate(op, op_str, left_op, right_op)  # type: ignore[misc]
    return _evaluate_standard(op, op_str, left_op, right_op)


def where(cond, left_op, right_op, use_numexpr: bool = True):
    """
    Evaluate the where condition cond on left_op and right_op.

    Parameters
    ----------
    cond : np.ndarray[bool]
    left_op : return if cond is True
    right_op : return if cond is False
    use_numexpr : bool, default True
        Whether to try to use numexpr.
    """
    assert _where is not None
    if use_numexpr:
        return _where(cond, left_op, right_op)
    else:
        return _where_standard(cond, left_op, right_op)


def set_test_mode(v: bool = True) -> None:
    """
    Keeps track of whether numexpr was used.

    Stores an additional ``True`` for every successful use of evaluate with
    numexpr since the last ``get_test_result``.
    """
    global _TEST_MODE, _TEST_RESULT
    _TEST_MODE = v
    _TEST_RESULT = []


def _store_test_result(used_numexpr: bool) -> None:
    if used_numexpr:
        _TEST_RESULT.append(used_numexpr)


def get_test_result() -> list[bool]:
    """
    Get test result and reset test_results.
    """
    global _TEST_RESULT
    res = _TEST_RESULT
    _TEST_RESULT = []
    return res
