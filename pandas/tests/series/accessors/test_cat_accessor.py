import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays.categorical import CategoricalAccessor
from pandas.core.indexes.accessors import Properties


class TestCatAccessor:
    @pytest.mark.parametrize(
        "method",
        [
            lambda x: x.cat.set_categories([1, 2, 3]),
            lambda x: x.cat.reorder_categories([2, 3, 1], ordered=True),
            lambda x: x.cat.rename_categories([1, 2, 3]),
            lambda x: x.cat.remove_unused_categories(),
            lambda x: x.cat.remove_categories([2]),
            lambda x: x.cat.add_categories([4]),
            lambda x: x.cat.as_ordered(),
            lambda x: x.cat.as_unordered(),
            lambda x: x.cat.to_dense(),
        ],
    )
    def test_getname_categorical_accessor(self, method):
        # GH#17509
        ser = pd.Series([1, 2, 3], name="A").astype("category")
        expected = "A"
        result = method(ser).name
        assert result == expected

    @pytest.mark.parametrize(
        "method, args",
        [
            ("rename_categories", (["x", "y", "unused"],)),
            ("reorder_categories", (["b", "a", "unused"],)),
            ("add_categories", (["new"],)),
            ("remove_categories", (["unused"],)),
            ("remove_unused_categories", ()),
            ("set_categories", (["b", "a", "other"],)),
            ("set_categories", (["x", "y"], None, True)),
            ("as_ordered", ()),
            ("as_unordered", ()),
        ],
    )
    @pytest.mark.parametrize("ordered", [True, False])
    def test_cat_accessor_reuses_new_codes(self, method, args, ordered, monkeypatch):
        # GH#52510: the delegated method already owns a copy of the codes.
        cat = pd.Categorical(
            ["a", "b", None, "a"], categories=["a", "b", "unused"], ordered=ordered
        )
        ser = pd.Series(cat, index=list("abcd"), name="A")
        expected_array = getattr(cat, method)(*args)
        expected = pd.Series(expected_array, index=ser.index, name=ser.name)

        copied = []
        original_copy = pd.Categorical.copy

        def record_copy(categorical, order="C"):
            result = original_copy(categorical, order=order)
            copied.append(result)
            return result

        monkeypatch.setattr(pd.Categorical, "copy", record_copy)
        result = getattr(ser.cat, method)(*args)

        tm.assert_series_equal(result, expected)
        assert len(copied) == 1
        assert np.shares_memory(result.array.codes, copied[0].codes)
        assert not np.shares_memory(result.array.codes, ser.array.codes)

        ser.iloc[0] = np.nan
        tm.assert_series_equal(result, expected)
        result.iloc[1] = np.nan
        assert ser.iloc[1] == "b"

    @pytest.mark.parametrize("method", ["set_categories", "reorder_categories"])
    def test_cat_accessor_same_categories_result_is_writable(self, method):
        ser = pd.Series(pd.Categorical(["a", "b"], categories=["a", "b"]))
        result = getattr(ser.cat, method)(ser.cat.categories)
        result.iloc[0] = "b"
        assert ser.iloc[0] == "a"
        assert result.iloc[0] == "b"

    def test_cat_codes_result_does_not_share_codes(self):
        ser = pd.Series(pd.Categorical(["a", "b"], categories=["a", "b"]))
        codes = ser.cat.codes
        codes.iloc[0] = 1
        assert ser.iloc[0] == "a"
        ser.iloc[1] = "a"
        assert codes.iloc[1] == 1

    @pytest.mark.parametrize(
        "categories",
        [pd.Index([1, 2], dtype="Int64"), pd.Index(["a", "b"], dtype=object)],
    )
    def test_cat_accessor_to_dense(self, categories):
        # GH#26410
        cat = pd.Categorical.from_codes([0, 1, -1, 0], categories=categories)
        ser = pd.Series(cat, index=list("abcd"), name="A")
        result = ser.cat.to_dense()
        expected = pd.Series(
            [categories[0], categories[1], np.nan, categories[0]],
            index=list("abcd"),
            name="A",
            dtype=categories.dtype,
        )
        tm.assert_series_equal(result, expected)

    def test_cat_accessor(self):
        ser = pd.Series(pd.Categorical(["a", "b", np.nan, "a"]))
        tm.assert_index_equal(ser.cat.categories, pd.Index(["a", "b"]))
        assert not ser.cat.ordered

        exp = pd.Categorical(["a", "b", np.nan, "a"], categories=["b", "a"])

        res = ser.cat.set_categories(["b", "a"])
        tm.assert_categorical_equal(res.values, exp)

        ser[:] = "a"
        ser = ser.cat.remove_unused_categories()
        tm.assert_index_equal(ser.cat.categories, pd.Index(["a"]))

    def test_cat_accessor_api(self):
        # GH#9322

        assert pd.Series.cat is CategoricalAccessor
        ser = pd.Series(list("aabbcde")).astype("category")
        assert isinstance(ser.cat, CategoricalAccessor)

        invalid = pd.Series([1])
        with pytest.raises(AttributeError, match="only use .cat accessor"):
            invalid.cat
        assert not hasattr(invalid, "cat")

    def test_cat_accessor_no_new_attributes(self):
        # https://github.com/pandas-dev/pandas/issues/10673
        cat = pd.Series(list("aabbcde")).astype("category")
        with pytest.raises(AttributeError, match="You cannot add any new attribute"):
            cat.cat.xlabel = "a"

    def test_categorical_delegations(self):
        # invalid accessor
        msg = r"Can only use \.cat accessor with a 'category' dtype"
        with pytest.raises(AttributeError, match=msg):
            pd.Series([1, 2, 3]).cat
        with pytest.raises(AttributeError, match=msg):
            pd.Series([1, 2, 3]).cat()
        with pytest.raises(AttributeError, match=msg):
            pd.Series(["a", "b", "c"]).cat
        with pytest.raises(AttributeError, match=msg):
            pd.Series(np.arange(5.0)).cat
        with pytest.raises(AttributeError, match=msg):
            pd.Series([pd.Timestamp("20130101")]).cat

        # Series should delegate calls to '.categories', '.codes', '.ordered'
        # and the methods '.set_categories()' 'drop_unused_categories()' to the
        # categorical
        ser = pd.Series(pd.Categorical(["a", "b", "c", "a"], ordered=True))
        exp_categories = pd.Index(["a", "b", "c"])
        tm.assert_index_equal(ser.cat.categories, exp_categories)
        ser = ser.cat.rename_categories([1, 2, 3])
        exp_categories = pd.Index([1, 2, 3])
        tm.assert_index_equal(ser.cat.categories, exp_categories)

        exp_codes = pd.Series([0, 1, 2, 0], dtype="int8")
        tm.assert_series_equal(ser.cat.codes, exp_codes)

        assert ser.cat.ordered
        ser = ser.cat.as_unordered()
        assert not ser.cat.ordered

        ser = ser.cat.as_ordered()
        assert ser.cat.ordered

        # reorder
        ser = pd.Series(pd.Categorical(["a", "b", "c", "a"], ordered=True))
        exp_categories = pd.Index(["c", "b", "a"])
        exp_values = np.array(["a", "b", "c", "a"], dtype=np.object_)
        ser = ser.cat.set_categories(["c", "b", "a"])
        tm.assert_index_equal(ser.cat.categories, exp_categories)
        tm.assert_numpy_array_equal(ser.values.__array__(), exp_values)
        tm.assert_numpy_array_equal(ser.__array__(), exp_values)

        # remove unused categories
        ser = pd.Series(
            pd.Categorical(["a", "b", "b", "a"], categories=["a", "b", "c"])
        )
        exp_categories = pd.Index(["a", "b"])
        exp_values = np.array(["a", "b", "b", "a"], dtype=np.object_)
        ser = ser.cat.remove_unused_categories()
        tm.assert_index_equal(ser.cat.categories, exp_categories)
        tm.assert_numpy_array_equal(ser.values.__array__(), exp_values)
        tm.assert_numpy_array_equal(ser.__array__(), exp_values)

        # This method is likely to be confused, so test that it raises an error
        # on wrong inputs:
        msg = "'Series' object has no attribute 'set_categories'"
        with pytest.raises(AttributeError, match=msg):
            ser.set_categories([4, 3, 2, 1])

        # right: ser.cat.set_categories([4,3,2,1])

        # GH#18862 (let Series.cat.rename_categories take callables)
        ser = pd.Series(pd.Categorical(["a", "b", "c", "a"], ordered=True))
        result = ser.cat.rename_categories(lambda x: x.upper())
        expected = pd.Series(
            pd.Categorical(
                ["A", "B", "C", "A"], categories=["A", "B", "C"], ordered=True
            )
        )
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "idx",
        [
            pd.date_range("1/1/2015", periods=5, unit="ns"),
            pd.date_range("1/1/2015", periods=5, tz="MET", unit="ns"),
            pd.period_range("1/1/2015", freq="D", periods=5),
            pd.timedelta_range("1 days", "10 days"),
        ],
    )
    def test_dt_accessor_api_for_categorical(self, idx):
        # https://github.com/pandas-dev/pandas/issues/10661

        ser = pd.Series(idx)
        cat = ser.astype("category")

        # only testing field (like .day)
        # and bool (is_month_start)
        # ``freq`` is exposed on the dt accessor but not on the underlying
        # array's _datetimelike_ops list, so add it explicitly.
        attr_names = list(type(ser._values)._datetimelike_ops)
        if isinstance(idx, (pd.DatetimeIndex, pd.TimedeltaIndex)):
            attr_names.append("freq")

        assert isinstance(cat.dt, Properties)

        special_func_defs = [
            ("strftime", ("%Y-%m-%d",), {}),
            ("round", ("D",), {}),
            ("floor", ("D",), {}),
            ("ceil", ("D",), {}),
            ("asfreq", ("D",), {}),
            ("as_unit", ("s"), {}),
        ]
        if idx.dtype == "M8[ns]":
            # exclude dt64tz since that is already localized and would raise
            tup = ("tz_localize", ("UTC",), {})
            special_func_defs.append(tup)
        elif idx.dtype.kind == "M":
            # exclude dt64 since that is not localized so would raise
            tup = ("tz_convert", ("EST",), {})
            special_func_defs.append(tup)

        _special_func_names = [f[0] for f in special_func_defs]

        _ignore_names = ["components", "tz_localize", "tz_convert"]
        _deprecated = {"dayofweek", "dayofyear", "daysinmonth", "weekday"}

        func_names = [
            fname
            for fname in dir(ser.dt)
            if not (
                fname.startswith("_")
                or fname in attr_names
                or fname in _special_func_names
                or fname in _ignore_names
                or fname in _deprecated
            )
        ]

        func_defs = [(fname, (), {}) for fname in func_names]
        func_defs.extend(
            f_def for f_def in special_func_defs if f_def[0] in dir(ser.dt)
        )

        for func, args, kwargs in func_defs:
            warn_cls = []
            warn_msg = []
            if func == "to_period" and getattr(idx, "tz", None) is not None:
                # dropping TZ
                warn_cls.append(UserWarning)
                warn_msg.append("will drop timezone information")
            elif func == "to_pytimedelta":
                # GH 57463
                warn_cls.append(Pandas4Warning)
                warn_msg.append("to_pytimedelta is deprecated")
            if warn_cls:
                warn_cls = tuple(warn_cls)
                warn_msg = tuple(warn_msg)
            else:
                warn_cls = None
                warn_msg = None
            with tm.assert_produces_warning(warn_cls, match=warn_msg):
                res = getattr(cat.dt, func)(*args, **kwargs)
                exp = getattr(ser.dt, func)(*args, **kwargs)

            tm.assert_equal(res, exp)

        for attr in attr_names:
            if attr in _deprecated:
                continue
            if attr == "freq" and idx.dtype.kind in "Mm":
                warn_cls = Pandas4Warning
            else:
                warn_cls = None
            msg = "will return a BaseOffset object instead of a string"
            with tm.assert_produces_warning(warn_cls, match=msg):
                res = getattr(cat.dt, attr)
                exp = getattr(ser.dt, attr)

            tm.assert_equal(res, exp)

    def test_dt_accessor_api_for_categorical_invalid(self):
        invalid = pd.Series([1, 2, 3]).astype("category")
        msg = "Can only use .dt accessor with datetimelike"

        with pytest.raises(AttributeError, match=msg):
            invalid.dt
        assert not hasattr(invalid, "str")

    def test_set_categories_setitem(self):
        # GH#43334

        df = pd.DataFrame({"Survived": [1, 0, 1], "Sex": [0, 1, 1]}, dtype="category")

        df["Survived"] = df["Survived"].cat.rename_categories(["No", "Yes"])
        df["Sex"] = df["Sex"].cat.rename_categories(["female", "male"])

        # values should not be coerced to NaN
        assert list(df["Sex"]) == ["female", "male", "male"]
        assert list(df["Survived"]) == ["Yes", "No", "Yes"]

        df["Sex"] = pd.Categorical(
            df["Sex"], categories=["female", "male"], ordered=False
        )
        df["Survived"] = pd.Categorical(
            df["Survived"], categories=["No", "Yes"], ordered=False
        )

        # values should not be coerced to NaN
        assert list(df["Sex"]) == ["female", "male", "male"]
        assert list(df["Survived"]) == ["Yes", "No", "Yes"]

    def test_categorical_of_booleans_is_boolean(self):
        # https://github.com/pandas-dev/pandas/issues/46313
        df = pd.DataFrame(
            {"int_cat": [1, 2, 3], "bool_cat": [True, False, False]}, dtype="category"
        )
        value = df["bool_cat"].cat.categories.dtype
        expected = np.dtype(np.bool_)
        assert value is expected
