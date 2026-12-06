import string
import sys

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays.sparse import SparseArray


class TestSeriesAccessor:
    def test_to_dense(self):
        ser = pd.Series([0, 1, 0, 10], dtype="Sparse[int64]")
        result = ser.sparse.to_dense()
        expected = pd.Series([0, 1, 0, 10])
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("attr", ["npoints", "density", "fill_value", "sp_values"])
    def test_get_attributes(self, attr):
        arr = SparseArray([0, 1])
        ser = pd.Series(arr)

        result = getattr(ser.sparse, attr)
        expected = getattr(arr, attr)
        assert result == expected

    def test_from_coo(self):
        scipy_sparse = pytest.importorskip("scipy.sparse")

        row = [0, 3, 1, 0]
        col = [0, 3, 1, 2]
        data = [4, 5, 7, 9]

        sp_array = scipy_sparse.coo_matrix((data, (row, col)))
        result = pd.Series.sparse.from_coo(sp_array)

        index = pd.MultiIndex.from_arrays(
            [
                np.array([0, 0, 1, 3], dtype=np.int32),
                np.array([0, 2, 1, 3], dtype=np.int32),
            ],
        )
        expected = pd.Series([4, 9, 7, 5], index=index, dtype="Sparse[int]")
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("coordinate_dtype", [np.int32, np.int64])
    @pytest.mark.parametrize(
        "data, columns, expected_values",
        [
            (
                [5.0, 7.0],
                [2, 1],
                [np.nan, 7.0, 5.0, np.nan, np.nan, np.nan],
            ),
            ([], [], [np.nan] * 6),
        ],
    )
    def test_from_coo_dense_index(
        self, data, columns, expected_values, coordinate_dtype
    ):
        # GH#72622
        scipy_sparse = pytest.importorskip("scipy.sparse")
        shape = (2, 3)
        matrix = scipy_sparse.coo_matrix(
            (data, ([0] * len(data), columns)), shape=shape
        )
        matrix.coords = tuple(axis.astype(coordinate_dtype) for axis in matrix.coords)

        result = pd.Series.sparse.from_coo(matrix, dense_index=True)

        index = pd.MultiIndex.from_product(
            [
                np.arange(shape[0], dtype=coordinate_dtype),
                np.arange(shape[1], dtype=coordinate_dtype),
            ]
        )
        expected = pd.Series(expected_values, index=index, dtype="Sparse[float64]")
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "shape",
        [(0, 3), (2, 0), (0, 0), (0, sys.maxsize // 2), (sys.maxsize // 2, 0)],
    )
    def test_from_coo_dense_index_zero_axis(self, shape):
        # GH#72622
        scipy_sparse = pytest.importorskip("scipy.sparse")
        matrix = scipy_sparse.coo_matrix(shape, dtype=np.float64)

        result = pd.Series.sparse.from_coo(matrix, dense_index=True)

        index = pd.MultiIndex.from_arrays(
            [
                np.array([], dtype=matrix.row.dtype),
                np.array([], dtype=matrix.col.dtype),
            ]
        )
        expected = pd.Series([], index=index, dtype="Sparse[float64]")
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "sort_labels, expected_rows, expected_cols, expected_values_pos",
        [
            (
                False,
                [("b", 2), ("a", 2), ("b", 1), ("a", 1)],
                [("z", 1), ("z", 2), ("x", 2), ("z", 0)],
                {1: (1, 0), 3: (3, 3)},
            ),
            (
                True,
                [("a", 1), ("a", 2), ("b", 1), ("b", 2)],
                [("x", 2), ("z", 0), ("z", 1), ("z", 2)],
                {1: (1, 2), 3: (0, 1)},
            ),
        ],
    )
    def test_to_coo(
        self, sort_labels, expected_rows, expected_cols, expected_values_pos
    ):
        sp_sparse = pytest.importorskip("scipy.sparse")

        values = SparseArray([0, np.nan, 1, 0, None, 3], fill_value=0)
        index = pd.MultiIndex.from_tuples(
            [
                ("b", 2, "z", 1),
                ("a", 2, "z", 2),
                ("a", 2, "z", 1),
                ("a", 2, "x", 2),
                ("b", 1, "z", 1),
                ("a", 1, "z", 0),
            ]
        )
        ss = pd.Series(values, index=index)

        expected_A = np.zeros((4, 4))
        for value, (row, col) in expected_values_pos.items():
            expected_A[row, col] = value

        A, rows, cols = ss.sparse.to_coo(
            row_levels=(0, 1), column_levels=(2, 3), sort_labels=sort_labels
        )
        assert isinstance(A, sp_sparse.coo_matrix)
        tm.assert_numpy_array_equal(A.toarray(), expected_A)
        assert rows == expected_rows
        assert cols == expected_cols

    def test_density_empty(self):
        # GH#68468
        ser = pd.Series(SparseArray(np.array([], dtype="float64")))
        assert np.isnan(ser.sparse.density)

    def test_non_sparse_raises(self):
        ser = pd.Series([1, 2, 3])
        with pytest.raises(AttributeError, match=".sparse"):
            ser.sparse.density


class TestFrameAccessor:
    def test_accessor_raises(self):
        df = pd.DataFrame({"A": [0, 1]})
        with pytest.raises(AttributeError, match="sparse"):
            df.sparse

    @pytest.mark.parametrize("format", ["csc", "csr", "coo"])
    @pytest.mark.parametrize("labels", [None, list(string.ascii_letters[:10])])
    @pytest.mark.parametrize("dtype", [np.complex128, np.float64, np.int64, bool])
    def test_from_spmatrix(self, format, labels, dtype):
        sp_sparse = pytest.importorskip("scipy.sparse")

        sp_dtype = pd.SparseDtype(dtype, np.array(0, dtype=dtype).item())

        sp_mat = sp_sparse.eye(10, format=format, dtype=dtype)
        result = pd.DataFrame.sparse.from_spmatrix(sp_mat, index=labels, columns=labels)
        expected = pd.DataFrame(
            np.eye(10, dtype=dtype), index=labels, columns=labels
        ).astype(sp_dtype)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("format", ["csc", "csr", "coo"])
    @pytest.mark.parametrize("dtype", [np.complex128, np.float64, np.int64, bool])
    def test_from_spmatrix_including_explicit_zero(self, format, dtype):
        sp_sparse = pytest.importorskip("scipy.sparse")

        sp_dtype = pd.SparseDtype(dtype, np.array(0, dtype=dtype).item())

        sp_mat = sp_sparse.random(10, 2, density=0.5, format=format, dtype=dtype)
        sp_mat.data[0] = 0
        result = pd.DataFrame.sparse.from_spmatrix(sp_mat)
        expected = pd.DataFrame(sp_mat.toarray()).astype(sp_dtype)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "columns",
        [["a", "b"], pd.MultiIndex.from_product([["A"], ["a", "b"]]), ["a", "a"]],
    )
    def test_from_spmatrix_columns(self, columns):
        sp_sparse = pytest.importorskip("scipy.sparse")

        sp_dtype = pd.SparseDtype(np.float64, 0.0)

        sp_mat = sp_sparse.random(10, 2, density=0.5)
        result = pd.DataFrame.sparse.from_spmatrix(sp_mat, columns=columns)
        expected = pd.DataFrame(sp_mat.toarray(), columns=columns).astype(sp_dtype)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "columns", [("A", "B"), (1, 2), (1, pd.NA), (0.1, 0.2), ("x", "x"), (0, 0)]
    )
    @pytest.mark.parametrize("dtype", [np.complex128, np.float64, np.int64, bool])
    def test_to_coo(self, columns, dtype):
        sp_sparse = pytest.importorskip("scipy.sparse")

        sp_dtype = pd.SparseDtype(dtype, np.array(0, dtype=dtype).item())

        expected = sp_sparse.random(10, 2, density=0.5, format="coo", dtype=dtype)
        result = pd.DataFrame(
            expected.toarray(), columns=columns, dtype=sp_dtype
        ).sparse.to_coo()
        assert (result != expected).nnz == 0

    @pytest.mark.parametrize("fill_value", [1, np.nan, pd.NA])
    def test_to_coo_nonzero_fill_val_raises(self, fill_value):
        # GH#24817
        pytest.importorskip("scipy")
        df = pd.DataFrame(
            {
                "A": SparseArray(
                    [fill_value, fill_value, fill_value, 2], fill_value=fill_value
                ),
                "B": SparseArray(
                    [fill_value, 2, fill_value, fill_value], fill_value=fill_value
                ),
            }
        )
        with pytest.raises(ValueError, match="fill value must be 0"):
            df.sparse.to_coo()

    def test_to_coo_midx_categorical(self):
        # GH#50996
        sp_sparse = pytest.importorskip("scipy.sparse")

        midx = pd.MultiIndex.from_arrays(
            [
                pd.CategoricalIndex(list("ab"), name="x"),
                pd.CategoricalIndex([0, 1], name="y"),
            ]
        )

        ser = pd.Series(1, index=midx, dtype="Sparse[int]")
        result = ser.sparse.to_coo(row_levels=["x"], column_levels=["y"])[0]
        expected = sp_sparse.coo_matrix(
            (np.array([1, 1]), (np.array([0, 1]), np.array([0, 1]))), shape=(2, 2)
        )
        assert (result != expected).nnz == 0

    def test_to_dense(self):
        df = pd.DataFrame(
            {
                "A": SparseArray([1, 0], dtype=pd.SparseDtype("int64", 0)),
                "B": SparseArray([1, 0], dtype=pd.SparseDtype("int64", 1)),
                "C": SparseArray([1.0, 0.0], dtype=pd.SparseDtype("float64", 0.0)),
            },
            index=["b", "a"],
        )
        result = df.sparse.to_dense()
        expected = pd.DataFrame(
            {"A": [1, 0], "B": [1, 0], "C": [1.0, 0.0]}, index=["b", "a"]
        )
        tm.assert_frame_equal(result, expected)

    def test_density(self):
        df = pd.DataFrame(
            {
                "A": SparseArray([1, 0, 2, 1], fill_value=0),
                "B": SparseArray([0, 1, 1, 1], fill_value=0),
            }
        )
        res = df.sparse.density
        expected = 0.75
        assert res == expected

    def test_density_empty(self):
        # GH#68468
        df = pd.DataFrame({"A": SparseArray(np.array([], dtype="float64"))})
        assert np.isnan(df.sparse.density)

    def test_density_no_columns(self):
        # GH#68564 - np.mean of an empty list warns; the nan result was already correct
        df = pd.DataFrame(index=[0, 1])
        with tm.assert_produces_warning(None):
            result = df.sparse.density
        assert np.isnan(result)

    @pytest.mark.parametrize("dtype", ["int64", "float64"])
    @pytest.mark.parametrize("dense_index", [True, False])
    def test_series_from_coo(self, dtype, dense_index):
        sp_sparse = pytest.importorskip("scipy.sparse")

        A = sp_sparse.eye(3, format="coo", dtype=dtype)
        result = pd.Series.sparse.from_coo(A, dense_index=dense_index)

        index = pd.MultiIndex.from_tuples(
            [
                np.array([0, 0], dtype=np.int32),
                np.array([1, 1], dtype=np.int32),
                np.array([2, 2], dtype=np.int32),
            ],
        )
        expected = pd.Series(SparseArray(np.array([1, 1, 1], dtype=dtype)), index=index)
        if dense_index:
            expected = expected.reindex(pd.MultiIndex.from_product(index.levels))

        tm.assert_series_equal(result, expected)

    def test_series_from_coo_incorrect_format_raises(self):
        # gh-26554
        sp_sparse = pytest.importorskip("scipy.sparse")

        m = sp_sparse.csr_matrix(np.array([[0, 1], [0, 0]]))
        with pytest.raises(
            TypeError, match="Expected coo_matrix. Got csr_matrix instead."
        ):
            pd.Series.sparse.from_coo(m)

    def test_with_column_named_sparse(self):
        # https://github.com/pandas-dev/pandas/issues/30758
        df = pd.DataFrame({"sparse": pd.arrays.SparseArray([1, 2])})
        assert isinstance(df.sparse, pd.core.arrays.sparse.accessor.SparseFrameAccessor)

    def test_subclassing(self):
        df = tm.SubclassedDataFrame({"sparse": pd.arrays.SparseArray([1, 2])})
        assert isinstance(df.sparse.to_dense(), tm.SubclassedDataFrame)
