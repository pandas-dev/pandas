import operator
import re

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm
from pandas.core.api import DataFrame
from pandas.core.computation import expressions as expr


@pytest.fixture
def _frame():
    return DataFrame(
        np.random.default_rng(2).standard_normal((10001, 4)),
        columns=list("ABCD"),
        dtype="float64",
    )


@pytest.fixture
def _frame2():
    return DataFrame(
        np.random.default_rng(2).standard_normal((100, 4)),
        columns=list("ABCD"),
        dtype="float64",
    )


@pytest.fixture
def _mixed(_frame):
    return DataFrame(
        {
            "A": _frame["A"],
            "B": _frame["B"].astype("float32"),
            "C": _frame["C"].astype("int64"),
            "D": _frame["D"].astype("int32"),
        }
    )


@pytest.fixture
def _mixed2(_frame2):
    return DataFrame(
        {
            "A": _frame2["A"],
            "B": _frame2["B"].astype("float32"),
            "C": _frame2["C"].astype("int64"),
            "D": _frame2["D"].astype("int32"),
        }
    )


@pytest.fixture
def _integer():
    return DataFrame(
        np.random.default_rng(2).integers(1, 100, size=(10001, 4)),
        columns=list("ABCD"),
        dtype="int64",
    )


@pytest.fixture
def _integer_integers(_integer):
    # integers to get a case with zeros
    return _integer * np.random.default_rng(2).integers(0, 2, size=np.shape(_integer))


@pytest.fixture
def _integer2():
    return DataFrame(
        np.random.default_rng(2).integers(1, 100, size=(101, 4)),
        columns=list("ABCD"),
        dtype="int64",
    )


@pytest.fixture
def _array(_frame):
    return _frame["A"].to_numpy()


@pytest.fixture
def _array2(_frame2):
    return _frame2["A"].to_numpy()


@pytest.fixture
def _array_mixed(_mixed):
    return _mixed["D"].to_numpy()


@pytest.fixture
def _array_mixed2(_mixed2):
    return _mixed2["D"].to_numpy()


@pytest.mark.skipif(not expr.USE_NUMEXPR, reason="not using numexpr")
class TestExpressions:
    @staticmethod
    def call_op(df, other, flex: bool, opname: str):
        if flex:
            op = lambda x, y: getattr(x, opname)(y)
            op.__name__ = opname
        else:
            op = getattr(operator, opname)

        with pd.option_context("compute.use_numexpr", False):
            expected = op(df, other)

        expr.get_test_result()

        result = op(df, other)
        return result, expected

    @pytest.mark.parametrize(
        "fixture",
        [
            "_integer",
            "_integer2",
            "_integer_integers",
            "_frame",
            "_frame2",
            "_mixed",
            "_mixed2",
        ],
    )
    @pytest.mark.parametrize("flex", [True, False])
    @pytest.mark.parametrize(
        "arith", ["add", "sub", "mul", "mod", "truediv", "floordiv"]
    )
    def test_run_arithmetic(self, request, fixture, flex, arith, monkeypatch):
        df = request.getfixturevalue(fixture)
        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            result, expected = self.call_op(df, df, flex, arith)

            if arith == "truediv":
                assert all(x.kind == "f" for x in expected.dtypes.values)
            tm.assert_equal(expected, result)

            for i in range(len(df.columns)):
                result, expected = self.call_op(
                    df.iloc[:, i], df.iloc[:, i], flex, arith
                )
                if arith == "truediv":
                    assert expected.dtype.kind == "f"
                tm.assert_equal(expected, result)

    @pytest.mark.parametrize(
        "fixture",
        [
            "_integer",
            "_integer2",
            "_integer_integers",
            "_frame",
            "_frame2",
            "_mixed",
            "_mixed2",
        ],
    )
    @pytest.mark.parametrize("flex", [True, False])
    def test_run_binary(self, request, fixture, flex, comparison_op, monkeypatch):
        """
        tests solely that the result is the same whether or not numexpr is
        enabled.  Need to test whether the function does the correct thing
        elsewhere.
        """
        df = request.getfixturevalue(fixture)
        arith = comparison_op.__name__
        with pd.option_context("compute.use_numexpr", False):
            other = df + 1

        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            expr.set_test_mode(True)

            result, expected = self.call_op(df, other, flex, arith)

            used_numexpr = expr.get_test_result()
            assert used_numexpr, "Did not use numexpr as expected."
            tm.assert_equal(expected, result)

            for i in range(len(df.columns)):
                binary_comp = other.iloc[:, i] + 1
                self.call_op(df.iloc[:, i], binary_comp, flex, "add")

    def test_invalid(self):
        array = np.random.default_rng(2).standard_normal(1_000_001)
        array2 = np.random.default_rng(2).standard_normal(100)

        # no op
        result = expr._can_use_numexpr(operator.add, None, array, array, "evaluate")
        assert not result

        # min elements
        result = expr._can_use_numexpr(operator.add, "+", array2, array2, "evaluate")
        assert not result

        # ok, we only check on first part of expression
        result = expr._can_use_numexpr(operator.add, "+", array, array2, "evaluate")
        assert result

    @pytest.mark.filterwarnings("ignore:invalid value encountered in:RuntimeWarning")
    @pytest.mark.parametrize(
        "opname,op_str",
        [("add", "+"), ("sub", "-"), ("mul", "*"), ("truediv", "/"), ("pow", "**")],
    )
    @pytest.mark.parametrize(
        "left_fix,right_fix", [("_array", "_array2"), ("_array_mixed", "_array_mixed2")]
    )
    def test_binary_ops(self, request, opname, op_str, left_fix, right_fix):
        left = request.getfixturevalue(left_fix)
        right = request.getfixturevalue(right_fix)

        def testit(left, right, opname, op_str):
            if opname == "pow":
                left = np.abs(left)

            op = getattr(operator, opname)

            # array has 0s
            result = expr.evaluate(op, left, left, use_numexpr=True)
            expected = expr.evaluate(op, left, left, use_numexpr=False)
            tm.assert_numpy_array_equal(result, expected)

            result = expr._can_use_numexpr(op, op_str, right, right, "evaluate")
            assert not result

        with pd.option_context("compute.use_numexpr", False):
            testit(left, right, opname, op_str)

        expr.set_numexpr_threads(1)
        testit(left, right, opname, op_str)
        expr.set_numexpr_threads()
        testit(left, right, opname, op_str)

    @pytest.mark.parametrize(
        "left_fix,right_fix", [("_array", "_array2"), ("_array_mixed", "_array_mixed2")]
    )
    def test_comparison_ops(self, request, comparison_op, left_fix, right_fix):
        left = request.getfixturevalue(left_fix)
        right = request.getfixturevalue(right_fix)

        def testit():
            f12 = left + 1
            f22 = right + 1

            op = comparison_op

            result = expr.evaluate(op, left, f12, use_numexpr=True)
            expected = expr.evaluate(op, left, f12, use_numexpr=False)
            tm.assert_numpy_array_equal(result, expected)

            result = expr._can_use_numexpr(op, op, right, f22, "evaluate")
            assert not result

        with pd.option_context("compute.use_numexpr", False):
            testit()

        expr.set_numexpr_threads(1)
        testit()
        expr.set_numexpr_threads()
        testit()

    @pytest.mark.parametrize("cond", [True, False])
    @pytest.mark.parametrize("fixture", ["_frame", "_frame2", "_mixed", "_mixed2"])
    def test_where(self, request, cond, fixture):
        df = request.getfixturevalue(fixture)

        def testit():
            c = np.empty(df.shape, dtype=np.bool_)
            c.fill(cond)
            result = expr.where(c, df.values, df.values + 1)
            expected = np.where(c, df.values, df.values + 1)
            tm.assert_numpy_array_equal(result, expected)

        with pd.option_context("compute.use_numexpr", False):
            testit()

        expr.set_numexpr_threads(1)
        testit()
        expr.set_numexpr_threads()
        testit()

    @pytest.mark.parametrize(
        "op_str,opname", [("/", "truediv"), ("//", "floordiv"), ("**", "pow")]
    )
    def test_bool_ops_raise_on_arithmetic(self, op_str, opname):
        df = DataFrame(
            {
                "a": np.random.default_rng(2).random(10) > 0.5,
                "b": np.random.default_rng(2).random(10) > 0.5,
            }
        )

        msg = f"operator '{opname}' not implemented for bool dtypes"
        f = getattr(operator, opname)
        err_msg = re.escape(msg)

        with pytest.raises(NotImplementedError, match=err_msg):
            f(df, df)

        with pytest.raises(NotImplementedError, match=err_msg):
            f(df.a, df.b)

        with pytest.raises(NotImplementedError, match=err_msg):
            f(df.a, True)

        with pytest.raises(NotImplementedError, match=err_msg):
            f(False, df.a)

        with pytest.raises(NotImplementedError, match=err_msg):
            f(False, df)

        with pytest.raises(NotImplementedError, match=err_msg):
            f(df, True)

    @pytest.mark.parametrize("opname, logical", [("add", "or_"), ("mul", "and_")])
    def test_bool_arithmetic_matches_logical_ops(self, opname, logical, monkeypatch):
        n = 10
        df = DataFrame(
            {
                "a": np.random.default_rng(2).random(n) > 0.5,
                "b": np.random.default_rng(2).random(n) > 0.5,
            }
        )

        f = getattr(operator, opname)
        fe = getattr(operator, logical)

        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 5)
            with pd.option_context("compute.use_numexpr", True):
                with tm.assert_produces_warning(None):
                    r = f(df, df)
                    e = fe(df, df)
                    tm.assert_frame_equal(r, e)

                with tm.assert_produces_warning(None):
                    r = f(df.a, df.b)
                    e = fe(df.a, df.b)
                    tm.assert_series_equal(r, e)

                with tm.assert_produces_warning(None):
                    r = f(df.a, True)
                    e = fe(df.a, True)
                    tm.assert_series_equal(r, e)

                with tm.assert_produces_warning(None):
                    r = f(False, df.a)
                    e = fe(False, df.a)
                    tm.assert_series_equal(r, e)

                with tm.assert_produces_warning(None):
                    r = f(False, df)
                    e = fe(False, df)
                    tm.assert_frame_equal(r, e)

                with tm.assert_produces_warning(None):
                    r = f(df, True)
                    e = fe(df, True)
                    tm.assert_frame_equal(r, e)

    @pytest.mark.parametrize(
        "test_input,expected",
        [
            (
                DataFrame(
                    [[0, 1, 2, "aa"], [0, 1, 2, "aa"]], columns=["a", "b", "c", "dtype"]
                ),
                DataFrame([[False, False], [False, False]], columns=["a", "dtype"]),
            ),
            (
                DataFrame(
                    [[0, 3, 2, "aa"], [0, 4, 2, "aa"], [0, 1, 1, "bb"]],
                    columns=["a", "b", "c", "dtype"],
                ),
                DataFrame(
                    [[False, False], [False, False], [False, False]],
                    columns=["a", "dtype"],
                ),
            ),
        ],
    )
    def test_bool_ops_column_name_dtype(self, test_input, expected):
        # GH 22383 - .ne fails if columns containing column name 'dtype'
        result = test_input.loc[:, ["a", "dtype"]].ne(test_input.loc[:, ["a", "dtype"]])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "arith", ("add", "sub", "mul", "mod", "truediv", "floordiv")
    )
    @pytest.mark.parametrize("axis", (0, 1))
    def test_frame_series_axis(self, axis, arith, _frame, monkeypatch):
        # GH#26736 Dataframe.floordiv(Series, axis=1) fails

        df = _frame
        if axis == 1:
            other = df.iloc[0, :]
        else:
            other = df.iloc[:, 0]

        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)

            op_func = getattr(df, arith)

            with pd.option_context("compute.use_numexpr", False):
                expected = op_func(other, axis=axis)

            result = op_func(other, axis=axis)
            tm.assert_frame_equal(expected, result)

    @pytest.mark.parametrize(
        "op",
        [
            "__mod__",
            "__rmod__",
            "__floordiv__",
            "__rfloordiv__",
        ],
    )
    @pytest.mark.parametrize("scalar", [-5, 5])
    def test_python_semantics_with_numexpr_installed(
        self, op, box_with_array, scalar, monkeypatch
    ):
        # https://github.com/pandas-dev/pandas/issues/36047
        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            data = np.arange(-50, 50)
            obj = box_with_array(data)
            method = getattr(obj, op)
            result = method(scalar)

            # compare result with numpy
            with pd.option_context("compute.use_numexpr", False):
                expected = method(scalar)

            tm.assert_equal(result, expected)

            # compare result element-wise with Python
            for i, elem in enumerate(data):
                if box_with_array == DataFrame:
                    scalar_result = result.iloc[i, 0]
                else:
                    scalar_result = result[i]
                try:
                    expected = getattr(int(elem), op)(scalar)
                except ZeroDivisionError:
                    pass
                else:
                    assert scalar_result == expected

    @pytest.mark.parametrize("dtype", ["int64", "int32", "float64", "float32"])
    def test_result_dtype_type_matches_numpy(self, dtype, monkeypatch):
        # GH#17945 numexpr returns longlong for int64; ensure we get np.int64
        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            ser = pd.Series(np.arange(10, dtype=dtype))
            arith = ser - ser
            where = ser.where(ser > 5, ser)

        assert arith.dtype.type is np.dtype(dtype).type
        assert where.dtype.type is np.dtype(dtype).type

    @pytest.mark.parametrize("dtype", ["int64", "int32", "bool"])
    @pytest.mark.parametrize("exponent", [2, 39])
    @pytest.mark.parametrize("box_other", [int, np.int64, lambda x: np.array([x, x])])
    @pytest.mark.parametrize("op", ["__pow__", "__rpow__"])
    @pytest.mark.parametrize("box", [pd.Index, pd.Series, DataFrame])
    def test_integer_pow_matches_numpy(
        self, dtype, exponent, box_other, op, box, monkeypatch
    ):
        # GH#54546 numexpr computes integer pow in float64, losing precision
        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            obj = tm.box_expected(np.array([3, 39], dtype=dtype), box)
            method = getattr(obj, op)
            result = method(box_other(exponent))

            with pd.option_context("compute.use_numexpr", False):
                expected = method(box_other(exponent))

        tm.assert_equal(result, expected)

    @pytest.mark.parametrize("dtype", ["int64", "int32", "bool"])
    def test_integer_pow_negative_exponent_raises(self, dtype, monkeypatch):
        # GH#54546 numexpr returned 0 instead of raising like numpy
        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            ser = pd.Series([3, 39], dtype=dtype)
            with pytest.raises(ValueError, match="negative integer powers"):
                ser**-1

    @pytest.mark.parametrize(
        "dtype,other,expected",
        [
            ("int64", 2, False),
            ("int64", np.int64(2), False),
            ("int64", 2.0, True),
            ("float64", 2, True),
            ("float64", np.int64(2), True),
        ],
    )
    def test_can_use_numexpr_pow(self, dtype, other, expected, monkeypatch):
        # GH#54546 only pow with a float operand goes through numexpr
        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            arr = np.arange(3, dtype=dtype)
            result = expr._can_use_numexpr(operator.pow, "**", arr, other, "evaluate")
        assert result is expected

    @pytest.mark.parametrize("int_dtype", ["int64", "int32"])
    @pytest.mark.parametrize("reverse", [False, True])
    @pytest.mark.parametrize(
        "op",
        [
            operator.add,
            operator.sub,
            operator.mul,
            operator.truediv,
            operator.eq,
            operator.gt,
        ],
    )
    @pytest.mark.parametrize("box", [pd.Index, pd.Series, DataFrame])
    def test_int_with_float32_matches_numpy(
        self, int_dtype, reverse, op, box, monkeypatch
    ):
        # GH#71272 numexpr computes int with float32 in float32, losing precision
        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            left = tm.box_expected(np.array([16777217, 3], dtype=int_dtype), box)
            right = tm.box_expected(np.array([16777216, 2], dtype="float32"), box)
            if reverse:
                left, right = right, left
            result = op(left, right)

            with pd.option_context("compute.use_numexpr", False):
                expected = op(left, right)

        tm.assert_equal(result, expected)

    @pytest.mark.parametrize(
        "left_dtype,right_dtype,expected",
        [
            ("int32", "float32", False),
            ("float32", "int64", False),
            ("float32", "float32", True),
            ("int32", "float64", True),
            ("bool", "float32", True),
        ],
    )
    def test_can_use_numexpr_int_with_float32(
        self, left_dtype, right_dtype, expected, monkeypatch
    ):
        # GH#71272 only int mixed with float32 is kept away from numexpr
        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            left = np.ones(3, dtype=left_dtype)
            right = np.ones(3, dtype=right_dtype)
            result = expr._can_use_numexpr(operator.add, "+", left, right, "evaluate")
        assert result is expected

    @pytest.mark.parametrize(
        "dtype,scalar",
        [
            ("float32", 3),
            ("float32", 0.1),
            ("float32", np.float32(0.1)),
            ("float32", float("inf")),
            ("int32", 3),
            ("int32", 0.1),
            ("int32", np.int32(3)),
            ("float64", 2**64),
        ],
    )
    @pytest.mark.parametrize(
        "opname",
        [
            "__add__",
            "__radd__",
            "__rsub__",
            "__mul__",
            "__truediv__",
            "__eq__",
            "__lt__",
            "__gt__",
        ],
    )
    @pytest.mark.parametrize("box", [pd.Index, pd.Series, DataFrame])
    def test_scalar_op_matches_numpy(self, opname, scalar, dtype, box, monkeypatch):
        # GH#61951 numexpr treated Python scalars as int64/float64, upcasting
        # float32/int32 results and comparing float32 values at float64 precision
        obj = tm.box_expected(np.array([-2, 0, 0.1, 1, 2.5, 3]).astype(dtype), box)
        op = getattr(obj, opname)
        with pd.option_context("compute.use_numexpr", False):
            expected = op(scalar)

        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            expr.set_test_mode(True)
            try:
                result = op(scalar)
                used_numexpr = expr.get_test_result()
            finally:
                expr.set_test_mode(False)

        assert used_numexpr, "Did not use numexpr as expected."
        tm.assert_equal(result, expected)

    @pytest.mark.parametrize(
        "dtype,scalar",
        [
            ("int32", 2**40),
            ("int32", -(2**40)),
            ("int64", 2**64),
        ],
    )
    @pytest.mark.parametrize("box", [pd.Index, pd.Series, DataFrame])
    def test_scalar_cmp_out_of_bounds(
        self, comparison_op, dtype, scalar, box, monkeypatch
    ):
        # GH#61951 out-of-bounds Python int cannot be cast for numexpr;
        # comparison falls back to NumPy
        obj = tm.box_expected(np.array([-2, 0, 1, 3], dtype=dtype), box)
        with pd.option_context("compute.use_numexpr", False):
            expected = comparison_op(obj, scalar)

        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            expr.set_test_mode(True)
            try:
                result = comparison_op(obj, scalar)
                used_numexpr = expr.get_test_result()
            finally:
                expr.set_test_mode(False)

        assert not used_numexpr, "Used numexpr unexpectedly."
        tm.assert_equal(result, expected)

    @pytest.mark.parametrize(
        "dtype,scalar,msg",
        [
            ("int32", 2**40, "|".join(["out of bounds for int32", "too large"])),
            ("int64", 2**64, "too (large|big) to convert"),
            ("float32", 2**1024, "too large to convert"),
        ],
    )
    @pytest.mark.parametrize("opname", ["__add__", "__rsub__"])
    @pytest.mark.parametrize("box", [pd.Index, pd.Series, DataFrame])
    def test_scalar_arith_out_of_bounds_raises(
        self, dtype, scalar, msg, opname, box, monkeypatch
    ):
        # GH#61951 like NumPy, an op with an out-of-bounds Python int raises
        obj = tm.box_expected(np.array([-2, 0, 1, 3], dtype=dtype), box)
        op = getattr(obj, opname)
        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            expr.set_test_mode(True)
            try:
                with pytest.raises(OverflowError, match=msg):
                    op(scalar)
                used_numexpr = expr.get_test_result()
            finally:
                expr.set_test_mode(False)

        assert not used_numexpr, "Used numexpr unexpectedly."

    def test_inplace_mul_float32_column_numexpr(self, monkeypatch):
        # GH#61951 in-place *= on a large float32 column raised TypeError when
        # numexpr upcast the result to float64
        df = DataFrame({"foo": np.full(10, 0.001, dtype="float32")})
        with monkeypatch.context() as m:
            m.setattr(expr, "_MIN_ELEMENTS", 0)
            df.loc[:, "foo"] *= np.float32(0.001)
        expected = DataFrame(
            {"foo": np.full(10, np.float32(0.001) * np.float32(0.001), dtype="float32")}
        )
        tm.assert_frame_equal(df, expected)
