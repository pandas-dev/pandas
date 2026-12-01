import collections

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm


class TestSeriesToDict:
    @pytest.mark.parametrize(
        "mapping", (dict, collections.defaultdict(list), collections.OrderedDict)
    )
    def test_to_dict(self, mapping, datetime_series):
        # GH#16122
        result = pd.Series(datetime_series.to_dict(into=mapping), name="ts")
        expected = datetime_series.copy()
        expected.index = expected.index._with_freq(None)
        tm.assert_series_equal(result, expected)

        from_method = pd.Series(datetime_series.to_dict(into=collections.Counter))
        from_constructor = pd.Series(collections.Counter(datetime_series.items()))
        tm.assert_series_equal(from_method, from_constructor)

    @pytest.mark.parametrize(
        "input",
        (
            {"a": np.int64(64), "b": 10},
            {"a": np.int64(64), "b": 10, "c": "ABC"},
            {"a": np.uint64(64), "b": 10, "c": "ABC"},
        ),
    )
    def test_to_dict_return_types(self, input, using_python_scalars):
        # GH25969
        ser = pd.Series(input)
        d = ser.to_dict()
        if using_python_scalars and ser.dtype == object:
            # NumPy scalars stored in object dtype are returned unchanged
            assert type(d["a"]) is type(input["a"])
        else:
            assert type(d["a"]) is int
        assert type(d["b"]) is int

    @pytest.mark.parametrize("dtype", [object, "Sparse[complex128]"])
    def test_to_dict_complex_native(self, dtype, using_python_scalars):
        # GH#27616
        ser = pd.Series([np.complex128(1 + 2j)], dtype=dtype)
        result = ser.to_dict()
        assert result == {0: 1 + 2j}
        if using_python_scalars and dtype is object:
            # NumPy scalars stored in object dtype are returned unchanged
            assert type(result[0]) is np.complex128
        else:
            assert type(result[0]) is complex

    def test_to_dict_object_dtype_stored_values(self, using_python_scalars):
        # GH#64266
        ser = pd.Series([np.int8(1), pd.NA], dtype=object)
        result = ser.to_dict()
        if using_python_scalars:
            # values stored in object dtype are returned unchanged
            assert type(result[0]) is np.int8
            assert result[1] is pd.NA
        else:
            assert type(result[0]) is int
            assert result[1] is None
