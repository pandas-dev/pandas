import decimal

import numpy as np
import pytest

import pandas._testing as tm
from pandas.core.arraylike import OpsMixin
from pandas.tests.extension.decimal.array import DecimalArray


def to_dec(values):
    return [decimal.Decimal(x) for x in values]


class CustomAddArray(DecimalArray):
    def __add__(self, other):
        return type(self)([x + other * 2 for x in self])


CustomAddArray._add_arithmetic_ops()


class CustomEqArray(DecimalArray):
    def __eq__(self, other):
        return np.ones(len(self), dtype=bool)


CustomEqArray._add_comparison_ops()


class PlainArray(DecimalArray):
    # Scalar mixin doesn't ship one
    @classmethod
    def _create_logical_method(cls, op):
        return cls._create_method(op)


PlainArray._add_arithmetic_ops()
PlainArray._add_comparison_ops()
PlainArray._add_logical_ops()


def test_custom_arithmetic_op_is_preserved():
    # GH#50767
    arr = CustomAddArray(to_dec([1, 2, 3]))
    result = arr + decimal.Decimal(3)
    tm.assert_extension_array_equal(result, CustomAddArray(to_dec([7, 8, 9])))


def test_other_arithmetic_ops_still_pinned():
    # GH#50767
    assert CustomAddArray.__sub__ is not OpsMixin.__sub__
    arr = CustomAddArray(to_dec([4, 5, 6]))
    result = arr - decimal.Decimal(1)
    tm.assert_extension_array_equal(result, CustomAddArray(to_dec([3, 4, 5])))


def test_custom_comparison_op_is_preserved():
    # GH#50767
    arr = CustomEqArray(to_dec([1, 2]))
    tm.assert_numpy_array_equal(arr == decimal.Decimal(5), np.array([True, True]))

    assert CustomEqArray.__lt__ is not OpsMixin.__lt__
    tm.assert_numpy_array_equal(arr < decimal.Decimal(2), np.array([True, False]))


@pytest.mark.parametrize(
    "op_name",
    [
        "__add__",
        "__rsub__",
        "__truediv__",
        "__divmod__",
        "__rdivmod__",
        "__eq__",
        "__ne__",
        "__lt__",
        "__and__",
        "__ror__",
        "__rxor__",
    ],
)
def test_default_ops_get_pinned(op_name):
    # GH#50767 ops inherited from OpsMixin count as undefined and get pinned
    assert getattr(PlainArray, op_name) is not getattr(OpsMixin, op_name)
