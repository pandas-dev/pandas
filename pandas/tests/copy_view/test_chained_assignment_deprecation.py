import numpy as np
import pytest

from pandas.compat import CHAINED_WARNING_DISABLED
from pandas.errors import (
    ChainedAssignmentError,
    Pandas4Warning,
)

import pandas as pd
import pandas._testing as tm


@pytest.mark.parametrize(
    "indexer", [0, [0, 1], slice(0, 2), np.array([True, False, True])]
)
def test_series_setitem(indexer):
    # ensure we only get a single warning for those typical cases of chained
    # assignment
    df = pd.DataFrame({"a": [1, 2, 3], "b": 1})

    # using custom check instead of tm.assert_produces_warning because that doesn't
    # fail if multiple warnings are raised
    if CHAINED_WARNING_DISABLED:
        return
    with pytest.warns() as record:  # noqa: TID251
        df["a"][indexer] = 0
    assert len(record) == 1
    assert record[0].category == ChainedAssignmentError


@pytest.mark.parametrize(
    "indexer", ["a", ["a", "b"], slice(0, 2), np.array([True, False, True])]
)
def test_frame_setitem(indexer):
    df = pd.DataFrame({"a": [1, 2, 3, 4, 5], "b": 1})

    with tm.raises_chained_assignment_error():
        df[0:3][indexer] = 10


@pytest.mark.parametrize(
    "indexer", [0, [0, 1], slice(0, 2), np.array([True, False, True])]
)
def test_series_iloc_setitem(indexer):
    df = pd.DataFrame({"a": [1, 2, 3], "b": 1})

    with tm.raises_chained_assignment_error():
        df["a"].iloc[indexer] = 0


@pytest.mark.parametrize(
    "indexer", [0, [0, 1], slice(0, 2), np.array([True, False, True])]
)
def test_frame_iloc_setitem(indexer):
    df = pd.DataFrame({"a": [1, 2, 3, 4, 5], "b": 1})

    with tm.raises_chained_assignment_error():
        df[0:3].iloc[indexer] = 10


@pytest.mark.parametrize(
    "indexer", [0, [0, 1], slice(0, 2), np.array([True, False, True])]
)
def test_series_loc_setitem(indexer):
    df = pd.DataFrame({"a": [1, 2, 3], "b": 1})

    with tm.raises_chained_assignment_error():
        df["a"].loc[indexer] = 0


@pytest.mark.parametrize(
    "indexer", [0, [0, 1], (0, "a"), slice(0, 2), np.array([True, False, True])]
)
def test_frame_loc_setitem(indexer):
    df = pd.DataFrame({"a": [1, 2, 3, 4, 5], "b": 1})

    with tm.raises_chained_assignment_error():
        df[0:3].loc[indexer] = 10


def test_series_at_setitem():
    df = pd.DataFrame({"a": [1, 2, 3], "b": 1})

    with tm.raises_chained_assignment_error():
        df["a"].at[0] = 0


def test_frame_at_setitem():
    df = pd.DataFrame({"a": [1, 2, 3, 4, 5], "b": 1})

    with tm.raises_chained_assignment_error():
        df[0:3].at[0, "a"] = 10


def test_series_iat_setitem():
    df = pd.DataFrame({"a": [1, 2, 3], "b": 1})

    with tm.raises_chained_assignment_error():
        df["a"].iat[0] = 0


def test_frame_iat_setitem():
    df = pd.DataFrame({"a": [1, 2, 3, 4, 5], "b": 1})

    with tm.raises_chained_assignment_error():
        df[0:3].iat[0, 0] = 10


def test_setitem_not_through_subscript_syntax():
    # GH#51315 a setitem call that does not originate from a subscript
    # assignment in the calling Python frame (e.g. from a function compiled
    # with Cython) is never chained assignment, even though the refcount of
    # the object is as low as for actual chained assignment
    df = pd.DataFrame({"a": [1, 2, 3], "b": 1})

    with tm.assert_produces_warning(None):
        df["a"].__setitem__(0, 100)

    with tm.assert_produces_warning(None):
        df[["a"]].__setitem__("a", 100)


# GH#56456 the detection inspects the calling code, so each call is spelled out
unpacked_inplace_calls = pytest.mark.parametrize(
    "call",
    [
        lambda objs, key, args=(0,): objs[key].fillna(*args, inplace=True),
        lambda objs, key, kwargs={"inplace": True}: objs[key].fillna(0, **kwargs),
        lambda objs, key, kwargs={"inplace": True}: objs[key].ffill(**kwargs),
        lambda objs, key, kwargs={"inplace": True}: objs[key].bfill(**kwargs),
        lambda objs, key, args=(1, 5): objs[key].replace(*args, inplace=True),
        lambda objs, key, kwargs={"inplace": True}: objs[key].interpolate(**kwargs),
        lambda objs, key, args=(1, 2): objs[key].clip(*args, inplace=True),
        lambda objs, key, args=(pd.isna,): objs[key].where(*args, inplace=True),
        lambda objs, key, args=(pd.isna,): objs[key].mask(*args, inplace=True),
        lambda objs, key, args=({"a": [5.0]},): objs[key].update(*args),
    ],
)


@pytest.mark.parametrize("key", ["a", slice(0, 2)])
@unpacked_inplace_calls
def test_inplace_method_unpacked_arguments(call, key):
    df = pd.DataFrame({"a": [1.0, 2.0, np.nan], "b": 1.0})
    with tm.raises_chained_assignment_error():
        call(df, key)


@pytest.mark.parametrize("key", ["ser", "df"])
@unpacked_inplace_calls
def test_inplace_method_unpacked_arguments_not_chained(call, key):
    objs = {
        "ser": pd.Series([1.0, 2.0, np.nan]),
        "df": pd.DataFrame({"a": [1.0, 2.0, np.nan]}),
    }
    with tm.assert_produces_warning(None):
        call(objs, key)


def test_inplace_method_plain_arguments_not_chained():
    # GH#56456 same refcount as a chained call with unpacked arguments
    objs = {"ser": pd.Series([1.0, 2.0, np.nan])}
    with tm.assert_produces_warning(None):
        objs["ser"].fillna(0, inplace=True)
    with tm.assert_produces_warning(None):
        objs["ser"].update({0: 5.0})


def test_inplace_method_unbound_unpacked_arguments_not_chained():
    # GH#56456
    objs = {"ser": pd.Series([1.0, 2.0, np.nan])}
    kwargs = {"inplace": True}
    with tm.assert_produces_warning(None):
        pd.Series.fillna(objs["ser"], 0, **kwargs)
    tm.assert_series_equal(objs["ser"], pd.Series([1.0, 2.0, 0.0]))


@pytest.mark.parametrize("value", [None, "warn", "raise"])
def test_chained_assignment_option_deprecation(value):
    # GH#67987
    msg = "The 'mode.chained_assignment' option is deprecated"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        with pd.option_context("mode.chained_assignment", value):
            pass

    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        pd.get_option("mode.chained_assignment")
