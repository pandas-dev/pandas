import copy
import re

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm


def test_assert_numpy_array_equal_shape_mismatch():
    msg = """numpy array are different

numpy array shapes are different
\\[left\\]:  \\(2L*,\\)
\\[right\\]: \\(3L*,\\)"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(np.array([1, 2]), np.array([3, 4, 5]))


def test_assert_numpy_array_equal_bad_type():
    expected = "Expected type"

    with pytest.raises(AssertionError, match=expected):
        tm.assert_numpy_array_equal(1, 2)


@pytest.mark.parametrize(
    "a,b,klass1,klass2",
    [(np.array([1]), 1, "ndarray", "int"), (1, np.array([1]), "int", "ndarray")],
)
def test_assert_numpy_array_equal_class_mismatch(a, b, klass1, klass2):
    msg = f"""numpy array are different

numpy array classes are different
\\[left\\]:  {klass1}
\\[right\\]: {klass2}"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(a, b)


def test_assert_numpy_array_equal_value_mismatch1():
    msg = """numpy array are different

numpy array values are different \\(66\\.66667 %\\)
\\[left\\]:  \\[nan, 2\\.0, 3\\.0\\]
\\[right\\]: \\[1\\.0, nan, 3\\.0\\]"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(np.array([np.nan, 2, 3]), np.array([1, np.nan, 3]))


def test_assert_numpy_array_equal_value_mismatch2():
    msg = """numpy array are different

numpy array values are different \\(50\\.0 %\\)
\\[left\\]:  \\[1, 2\\]
\\[right\\]: \\[1, 3\\]"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(np.array([1, 2]), np.array([1, 3]))


def test_assert_numpy_array_equal_value_mismatch3():
    msg = """numpy array are different

numpy array values are different \\(16\\.66667 %\\)
\\[left\\]:  \\[\\[1, 2\\], \\[3, 4\\], \\[5, 6\\]\\]
\\[right\\]: \\[\\[1, 3\\], \\[3, 4\\], \\[5, 6\\]\\]"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(
            np.array([[1, 2], [3, 4], [5, 6]]), np.array([[1, 3], [3, 4], [5, 6]])
        )


def test_assert_numpy_array_equal_value_mismatch4():
    msg = """numpy array are different

numpy array values are different \\(50\\.0 %\\)
\\[left\\]:  \\[1\\.1, 2\\.000001\\]
\\[right\\]: \\[1\\.1, 2.0\\]"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(np.array([1.1, 2.000001]), np.array([1.1, 2.0]))


def test_assert_numpy_array_equal_value_mismatch5():
    msg = """numpy array are different

numpy array values are different \\(16\\.66667 %\\)
\\[left\\]:  \\[\\[1, 2\\], \\[3, 4\\], \\[5, 6\\]\\]
\\[right\\]: \\[\\[1, 3\\], \\[3, 4\\], \\[5, 6\\]\\]"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(
            np.array([[1, 2], [3, 4], [5, 6]]), np.array([[1, 3], [3, 4], [5, 6]])
        )


def test_assert_numpy_array_equal_value_mismatch6():
    msg = """numpy array are different

numpy array values are different \\(25\\.0 %\\)
\\[left\\]:  \\[\\[1, 2\\], \\[3, 4\\]\\]
\\[right\\]: \\[\\[1, 3\\], \\[3, 4\\]\\]"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(
            np.array([[1, 2], [3, 4]]), np.array([[1, 3], [3, 4]])
        )


def test_assert_numpy_array_equal_value_mismatch_2d_percentage():
    # GH#68366 the percentage counts differing values, not differing rows
    msg = """numpy array are different

numpy array values are different \\(100\\.0 %\\)
\\[left\\]:  \\[\\[1, 2\\], \\[3, 4\\]\\]
\\[right\\]: \\[\\[9, 9\\], \\[9, 9\\]\\]"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(
            np.array([[1, 2], [3, 4]]), np.array([[9, 9], [9, 9]])
        )


def test_assert_numpy_array_equal_shape_mismatch_override():
    msg = """Index are different

Index shapes are different
\\[left\\]:  \\(2L*,\\)
\\[right\\]: \\(3L*,\\)"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(np.array([1, 2]), np.array([3, 4, 5]), obj="Index")


def test_numpy_array_equal_unicode():
    # see gh-20503
    #
    # Test ensures that `tm.assert_numpy_array_equals` raises the right
    # exception when comparing np.arrays containing differing unicode objects.
    msg = """numpy array are different

numpy array values are different \\(33\\.33333 %\\)
\\[left\\]:  \\[á, à, ä\\]
\\[right\\]: \\[á, à, å\\]"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(
            np.array(["á", "à", "ä"]), np.array(["á", "à", "å"])
        )


def test_numpy_array_equal_object():
    a = np.array([pd.Timestamp("2011-01-01"), pd.Timestamp("2011-01-01")])
    b = np.array([pd.Timestamp("2011-01-01"), pd.Timestamp("2011-01-02")])

    msg = """numpy array are different

numpy array values are different \\(50\\.0 %\\)
\\[left\\]:  \\[2011-01-01 00:00:00, 2011-01-01 00:00:00\\]
\\[right\\]: \\[2011-01-01 00:00:00, 2011-01-02 00:00:00\\]"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(a, b)


@pytest.mark.parametrize("other_type", ["same", "copy"])
@pytest.mark.parametrize("check_same", ["same", "copy"])
def test_numpy_array_equal_copy_flag(other_type, check_same):
    a = np.array([1, 2, 3])
    msg = None

    if other_type == "same":
        other = a.view()
    else:
        other = a.copy()

    if check_same != other_type:
        msg = (
            r"array\(\[1, 2, 3\]\) is not array\(\[1, 2, 3\]\)"
            if check_same == "same"
            else r"array\(\[1, 2, 3\]\) is array\(\[1, 2, 3\]\)"
        )

    if msg is not None:
        with pytest.raises(AssertionError, match=msg):
            tm.assert_numpy_array_equal(a, other, check_same=check_same)
    else:
        tm.assert_numpy_array_equal(a, other, check_same=check_same)


def test_numpy_array_equal_contains_na():
    # https://github.com/pandas-dev/pandas/issues/31881
    a = np.array([True, False])
    b = np.array([True, pd.NA], dtype=object)

    msg = """numpy array are different

numpy array values are different \\(50.0 %\\)
\\[left\\]:  \\[True, False\\]
\\[right\\]: \\[True, <NA>\\]"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(a, b, check_dtype=False)


def test_numpy_array_equal_identical_na(nulls_fixture):
    a = np.array([nulls_fixture], dtype=object)

    tm.assert_numpy_array_equal(a, a)

    # matching but not the identical object
    if hasattr(nulls_fixture, "copy"):
        other = nulls_fixture.copy()
    else:
        other = copy.copy(nulls_fixture)
    b = np.array([other], dtype=object)
    tm.assert_numpy_array_equal(a, b)


def test_numpy_array_equal_different_na():
    a = np.array([np.nan], dtype=object)
    b = np.array([pd.NA], dtype=object)

    msg = """numpy array are different

numpy array values are different \\(100.0 %\\)
\\[left\\]:  \\[nan\\]
\\[right\\]: \\[<NA>\\]"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(a, b)


@pytest.mark.parametrize("left_dtype", ["m8[s]", "M8[s]"])
@pytest.mark.parametrize("right_dtype", ["m8[us]", "M8[us]"])
def test_numpy_array_equal_nat_different_unit(left_dtype, right_dtype):
    # GH#68459 report the dtype mismatch, not a value difference
    left = np.array(["NaT"], dtype=left_dtype)
    right = np.array(["NaT"], dtype=right_dtype)

    msg = f"""numpy array are different

Attribute "dtype" are different
\\[left\\]:  {re.escape(str(left.dtype))}
\\[right\\]: {re.escape(str(right.dtype))}"""

    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(left, right)


def test_numpy_array_equal_different_dtype_err_msg():
    # GH#68459 a custom err_msg still takes precedence over the dtype message
    with pytest.raises(AssertionError, match="^custom$"):
        tm.assert_numpy_array_equal(
            np.array([1, 2]), np.array([1.0, 3.0]), err_msg="custom"
        )


def test_numpy_array_equal_different_dtype_and_shape():
    # GH#68459 shape mismatch is reported before the dtype mismatch
    msg = "numpy array shapes are different"
    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(np.array([1, 2, 3]), np.array([1.0, 2.0]))


@pytest.mark.parametrize(
    "left, right",
    [
        pytest.param(
            np.array([1, 2, 3, 4], dtype="int64"),
            np.array([1, 9, 3, 8], dtype="int64"),
            id="int64",
        ),
        pytest.param(
            np.array([1.0, 2.0, 3.0, 4.0], dtype="float64"),
            np.array([1.0, 9.0, 3.0, 8.0], dtype="float64"),
            id="float64",
        ),
        pytest.param(
            np.array([True, False, True, False], dtype="bool"),
            np.array([True, True, True, True], dtype="bool"),
            id="bool",
        ),
        pytest.param(
            np.array(["a", "b", "c", "d"], dtype=object),
            np.array(["a", "x", "c", "y"], dtype=object),
            id="object",
        ),
        pytest.param(
            np.array([1 + 0j, 2 + 0j, 3 + 0j, 4 + 0j], dtype="complex128"),
            np.array([1 + 0j, 9 + 0j, 3 + 0j, 8 + 0j], dtype="complex128"),
            id="complex128",
        ),
    ],
)
@pytest.mark.parametrize(
    "index",
    [
        pytest.param(pd.Index(["a", "b", "c", "d"]), id="Index"),
        pytest.param(np.array(["a", "b", "c", "d"]), id="ndarray"),
    ],
)
def test_numpy_array_equal_diff_index(left, right, index):
    # GH#39967 include differing index labels when index_values is provided
    msg = r"\[diff index\]: \[b, d\]"
    with pytest.raises(AssertionError, match=msg):
        tm.assert_numpy_array_equal(left, right, index_values=index)


@pytest.mark.parametrize(
    "index_values",
    [
        pytest.param(np.array(0), id="0d-ndarray"),
        pytest.param("abcd", id="str"),
        pytest.param(np.array([["a", "b"], ["c", "d"]]), id="2d-ndarray"),
        pytest.param(["a", "b", "c", "d"], id="list"),
        pytest.param(pd.Index(["a", "b"]), id="wrong-length"),
    ],
)
def test_numpy_array_equal_diff_index_invalid_or_non_1d(index_values):
    # GH#39967 ignore invalid, non-1D, or mismatched-length index_values
    left = np.array([1, 2, 3, 4])
    right = np.array([1, 9, 3, 8])
    with pytest.raises(AssertionError) as exc_info:
        tm.assert_numpy_array_equal(left, right, index_values=index_values)
    assert "[diff index]" not in str(exc_info.value)


def test_numpy_array_equal_diff_index_2d_omitted():
    # GH#39967 do not emit misleading flat diff index labels for 2D arrays
    left = np.array([[1, 2], [3, 4]])
    right = np.array([[1, 9], [3, 4]])
    index = pd.Index(["a", "b", "c", "d"])
    with pytest.raises(AssertionError) as exc_info:
        tm.assert_numpy_array_equal(left, right, index_values=index)
    assert "[diff index]" not in str(exc_info.value)


@pytest.mark.parametrize(
    "n_diff, expected",
    [
        (10, r"\[diff index\]: \[r0, r1, r2, r3, r4, r5, r6, r7, r8, r9\]"),
        (11, r"\[diff index\]: \[r0, r1, r2, r3, r4, r5, r6, r7, r8, r9, \.\.\.\]"),
    ],
)
def test_numpy_array_equal_diff_index_truncation_boundary(n_diff, expected):
    # GH#39967 truncate diff index only when more than 10 elements differ
    left = np.arange(12)
    right = left.copy()
    right[:n_diff] = 99
    index = pd.Index([f"r{i}" for i in range(12)])
    with pytest.raises(AssertionError, match=expected):
        tm.assert_numpy_array_equal(left, right, index_values=index)
