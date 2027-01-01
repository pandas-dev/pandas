import cmath
import math

import numpy as np

from numpy cimport import_array

import_array()

from pandas._libs.lib import item_from_zerodim
from pandas._libs.missing cimport (
    checknull,
    is_matching_na,
)
from pandas._libs.util cimport (
    is_array,
    is_complex_object,
    is_float_object,
    is_integer_object,
    is_real_number_object,
)


from pandas.core.dtypes.missing import array_equivalent

from pandas.io.formats.printing import pprint_thing


cdef bint isiterable(obj):
    if not hasattr(obj, "__iter__"):
        return False

    # GH#45240 exclude zero-dimensional duck-arrays, effectively scalars, as
    #  lib.c_is_list_like does. pint's and astropy's scalar Quantity are one of these:
    #  they define __iter__ and __len__ that delegate to their scalar magnitude.
    return not (hasattr(obj, "ndim") and obj.ndim == 0)


cdef bint has_length(obj):
    return hasattr(obj, "__len__")


cdef bint is_dictlike(obj):
    return hasattr(obj, "keys") and hasattr(obj, "__getitem__")


cpdef assert_dict_equal(a, b, bint compare_keys=True):
    assert is_dictlike(a) and is_dictlike(b), (
        "Cannot compare dict objects, one or both is not dict-like"
    )

    a_keys = frozenset(a.keys())
    b_keys = frozenset(b.keys())

    if compare_keys:
        assert a_keys == b_keys

    for k in a_keys:
        assert_almost_equal(a[k], b[k])

    return True


cpdef assert_almost_equal(a, b,
                          rtol=1.e-5, atol=1.e-8,
                          bint check_dtype=True,
                          obj=None, lobj=None, robj=None, index_values=None):
    """
    Check that left and right objects are almost equal.

    Parameters
    ----------
    a : object
    b : object
    rtol : float, default 1e-5
        Relative tolerance. Only applied to numeric dtypes; values of other
        dtypes, such as interval, are always compared exactly.
    atol : float, default 1e-8
        Absolute tolerance. Only applied to numeric dtypes; values of other
        dtypes, such as interval, are always compared exactly.
    check_dtype: bool, default True
        check dtype if both a and b are np.ndarray.
    obj : str, default None
        Specify object name being compared, internally used to show
        appropriate assertion message.
    lobj : str, default None
        Specify left object name being compared, internally used to show
        appropriate assertion message.
    robj : str, default None
        Specify right object name being compared, internally used to show
        appropriate assertion message.
    index_values : Index | ndarray, default None
        Specify shared index values of objects being compared, internally used
        to show appropriate assertion message.

    """
    cdef:
        double diff = 0.0
        Py_ssize_t i, na, nb
        double fa, fb
        bint is_unequal = False, a_is_ndarray, b_is_ndarray, a_is_multidim = False
        str first_diff = ""

    if lobj is None:
        lobj = a
    if robj is None:
        robj = b

    if isinstance(a, set) or isinstance(b, set):
        assert a == b, f"{a} != {b}"
        return True

    if isinstance(a, dict) or isinstance(b, dict):
        return assert_dict_equal(a, b)

    if isinstance(a, str) or isinstance(b, str):
        assert a == b, f"{a} != {b}"
        return True

    a_is_ndarray = is_array(a)
    b_is_ndarray = is_array(b)
    a_is_multidim = a_is_ndarray and a.ndim != 1

    if obj is None:
        if a_is_ndarray or b_is_ndarray:
            obj = "numpy array"
        else:
            obj = "Iterable"

    if a_is_ndarray and b_is_ndarray:
        if a.shape != b.shape:
            from pandas._testing import raise_assert_detail
            raise_assert_detail(
                obj, f"{obj} shapes are different", a.shape, b.shape)

        if check_dtype and a.dtype != b.dtype:
            from pandas._testing import assert_attr_equal
            assert_attr_equal("dtype", a, b, obj=obj)

        if array_equivalent(a, b, strict_nan=True):
            if a.dtype.kind in "iu" and b.dtype.kind == "f":
                int_arr = a
            elif a.dtype.kind == "f" and b.dtype.kind in "iu":
                int_arr = b
            else:
                return True

            if not int_arr.size or (
                int_arr.max() <= 2**53
                and (int_arr.dtype.kind == "u" or int_arr.min() >= -(2**53))
            ):
                return True

            # array_equivalent compared after a lossy cast to float64; redo
            #  it at full integer precision. A float outside the integer
            #  dtype's range has no exact cast, so leave that to the loop.
            flt_arr = b if int_arr is a else a
            info = np.iinfo(int_arr.dtype)
            if ((flt_arr >= info.min) & (flt_arr < info.max + 1)).all():
                if np.array_equal(int_arr, flt_arr.astype(int_arr.dtype)):
                    return True

        # flatten so the loop compares values, not rows; see GH#68366 and
        #  test_assert_almost_equal_value_mismatch_2d_percentage
        # A zerodim array is converted to a 1-D array by ravel,
        #  check prevents RecursionError on loop; see GH#68927
        if a.ndim != 0:
            a = a.ravel()
            b = b.ravel()
        else:
            a = item_from_zerodim(a)
            b = item_from_zerodim(b)
            # Check if still a numpy array
            a_is_ndarray = is_array(a)
            b_is_ndarray = is_array(b)

    if isiterable(a):

        if not isiterable(b):
            from pandas._testing import assert_class_equal

            # classes can't be the same, to raise error
            assert_class_equal(a, b, obj=obj)

        assert has_length(a) and has_length(b), (
            f"Can't compare objects without length, one or both is invalid: ({a}, {b})"
        )

        if a_is_ndarray and b_is_ndarray:
            na, nb = a.size, b.size
        else:
            na, nb = len(a), len(b)

        if na != nb:
            from pandas._testing import raise_assert_detail

            # if we have a small diff set, print it
            if abs(na - nb) < 10:
                try:
                    r = list(set(a) ^ set(b))
                except TypeError:
                    # GH#69014: Nested sequences can contain unhashable elements.
                    r = None
            else:
                r = None

            raise_assert_detail(obj, f"{obj} length are different", na, nb, r)

        diff_pos = []
        for i in range(len(a)):
            try:
                assert_almost_equal(
                    a[i], b[i], check_dtype=check_dtype, rtol=rtol, atol=atol
                )
            except AssertionError:
                is_unequal = True
                diff += 1
                if index_values is not None and len(diff_pos) <= 10:
                    diff_pos.append(i)
                if not first_diff:
                    first_diff = (
                        f"At positional index {i}, first diff: "
                        f"{pprint_thing(a[i], quote_strings=True)} != "
                        f"{pprint_thing(b[i], quote_strings=True)}"
                    )

        if is_unequal:
            from pandas._testing import raise_assert_detail
            msg = (f"{obj} values are different "
                   f"({np.round(diff * 100.0 / na, 5)} %)")
            diff_index = None
            if (
                index_values is not None
                and diff_pos
                and not a_is_multidim
                and (not is_array(lobj) or lobj.ndim == 1)
            ):
                from pandas.core.indexes.base import Index

                if (
                    isinstance(index_values, (Index, np.ndarray))
                    and index_values.ndim == 1
                    and len(index_values) == na
                ):
                    diff_index = np.asarray(index_values)[diff_pos]
            raise_assert_detail(
                obj,
                msg,
                lobj,
                robj,
                first_diff=first_diff,
                index_values=index_values,
                diff_index=diff_index,
            )

        return True

    elif isiterable(b):
        from pandas._testing import assert_class_equal

        # classes can't be the same, to raise error
        assert_class_equal(a, b, obj=obj)

    if checknull(a):
        # nan / None comparison
        if is_matching_na(a, b, nan_matches_none=False):
            return True
        elif checknull(b):
            # GH#18463
            raise AssertionError(f"Mismatched null-like values {a} != {b}")
        raise AssertionError(f"{a} != {b}")
    elif checknull(b):
        raise AssertionError(f"{a} != {b}")

    # GH#66699 avoid casting a large integer to float64 before applying
    #  tolerances when the float operand is itself an integer value.
    if rtol >= 0 and atol >= 0 and (
        (
            is_integer_object(a)
            and is_float_object(b)
            and b.is_integer()
        )
        or (
            is_float_object(a)
            and a.is_integer()
            and is_integer_object(b)
        )
    ):
        ia = int(a)
        ib = int(b)

        if abs(ia - ib) > max(rtol * max(abs(ia), abs(ib)), atol):
            assert False, (f"expected {ib}.00000 but got {ia}.00000, "
                           f"with rtol={rtol}, atol={atol}")
        return True

    if a == b:
        # object comparison
        return True

    # GH#66400 float64 cannot hold integers above 2**53 exactly, so the
    #  tolerance below would be applied to rounded values. Negative tolerances
    #  are left to math.isclose, which rejects them.
    if (is_integer_object(a) and is_integer_object(b)
            and rtol >= 0 and atol >= 0):
        ia = int(a)
        ib = int(b)

        if abs(ia - ib) > max(rtol * max(abs(ia), abs(ib)), atol):
            # whole numbers render the same as the ".5f" used below
            assert False, (f"expected {ib}.00000 but got {ia}.00000, "
                           f"with rtol={rtol}, atol={atol}")
        return True

    if is_real_number_object(a) and is_real_number_object(b):
        fa, fb = a, b

        if not math.isclose(fa, fb, rel_tol=rtol, abs_tol=atol):
            assert False, (f"expected {fb:.5f} but got {fa:.5f}, "
                           f"with rtol={rtol}, atol={atol}")
        return True

    if is_complex_object(a) and is_complex_object(b):
        if not cmath.isclose(a, b, rel_tol=rtol, abs_tol=atol):
            assert False, (f"expected {b:.5f} but got {a:.5f}, "
                           f"with rtol={rtol}, atol={atol}")
        return True

    if a_is_ndarray and b_is_ndarray:
        # np.isclose does not work for all dtypes, e.g. StrDType
        try:
            isclose = np.isclose(a, b, rtol=rtol, atol=atol)
        except TypeError:
            pass
        else:
            if not isclose:
                assert False, (f"expected {b:.5f} but got {a:.5f}, "
                               f"with rtol={rtol}, atol={atol}")
            return True

    raise AssertionError(f"{a} != {b}")
