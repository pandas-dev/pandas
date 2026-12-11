from decimal import Decimal
from functools import partial
import re

import numpy as np
import pytest

from pandas.errors import Pandas4Warning
from pandas.errors.messages import REDUCTION_MESSAGE
import pandas.util._test_decorators as td

from pandas.core.dtypes.common import is_integer_dtype

import pandas as pd
import pandas._testing as tm
from pandas.core import nanops

COMPLEX_MSG = "deprecated on complex data"

use_bn = nanops._USE_BOTTLENECK


@pytest.fixture
def disable_bottleneck(monkeypatch):
    with monkeypatch.context() as m:
        m.setattr(nanops, "_USE_BOTTLENECK", False)
        yield


@pytest.fixture
def arr_shape():
    return 11, 7


@pytest.fixture
def arr_float(arr_shape):
    return np.random.default_rng(2).standard_normal(arr_shape)


@pytest.fixture
def arr_complex(arr_float):
    return arr_float + arr_float * 1j


@pytest.fixture
def arr_int(arr_shape):
    return np.random.default_rng(2).integers(-10, 10, arr_shape)


@pytest.fixture
def arr_bool(arr_shape):
    return np.random.default_rng(2).integers(0, 2, arr_shape) == 0


@pytest.fixture
def arr_str(arr_float):
    return np.abs(arr_float).astype("S")


@pytest.fixture
def arr_utf(arr_float):
    return np.abs(arr_float).astype("U")


@pytest.fixture
def arr_date(arr_shape):
    return np.random.default_rng(2).integers(0, 20000, arr_shape).astype("M8[ns]")


@pytest.fixture
def arr_tdelta(arr_shape):
    return np.random.default_rng(2).integers(0, 20000, arr_shape).astype("m8[ns]")


@pytest.fixture
def arr_nan(arr_shape):
    return np.tile(np.nan, arr_shape)


@pytest.fixture
def arr_float_nan(arr_float, arr_nan):
    return np.vstack([arr_float, arr_nan])


@pytest.fixture
def arr_nan_float1(arr_nan, arr_float):
    return np.vstack([arr_nan, arr_float])


@pytest.fixture
def arr_nan_nan(arr_nan):
    return np.vstack([arr_nan, arr_nan])


@pytest.fixture
def arr_inf(arr_float):
    return arr_float * np.inf


@pytest.fixture
def arr_float_inf(arr_float, arr_inf):
    return np.vstack([arr_float, arr_inf])


@pytest.fixture
def arr_nan_inf(arr_nan, arr_inf):
    return np.vstack([arr_nan, arr_inf])


@pytest.fixture
def arr_float_nan_inf(arr_float, arr_nan, arr_inf):
    return np.vstack([arr_float, arr_nan, arr_inf])


@pytest.fixture
def arr_nan_nan_inf(arr_nan, arr_inf):
    return np.vstack([arr_nan, arr_nan, arr_inf])


@pytest.fixture
def arr_obj(
    arr_float, arr_int, arr_bool, arr_complex, arr_str, arr_utf, arr_date, arr_tdelta
):
    return np.vstack(
        [
            arr_float.astype("O"),
            arr_int.astype("O"),
            arr_bool.astype("O"),
            arr_complex.astype("O"),
            arr_str.astype("O"),
            arr_utf.astype("O"),
            arr_date.astype("O"),
            arr_tdelta.astype("O"),
        ]
    )


@pytest.fixture
def arr_nan_nanj(arr_nan):
    with np.errstate(invalid="ignore"):
        return arr_nan + arr_nan * 1j


@pytest.fixture
def arr_complex_nan(arr_complex, arr_nan_nanj):
    with np.errstate(invalid="ignore"):
        return np.vstack([arr_complex, arr_nan_nanj])


@pytest.fixture
def arr_nan_infj(arr_inf):
    with np.errstate(invalid="ignore"):
        return arr_inf * 1j


@pytest.fixture
def arr_complex_nan_infj(arr_complex, arr_nan_infj):
    with np.errstate(invalid="ignore"):
        return np.vstack([arr_complex, arr_nan_infj])


@pytest.fixture
def arr_float_1d(arr_float):
    return arr_float[:, 0]


@pytest.fixture
def arr_nan_1d(arr_nan):
    return arr_nan[:, 0]


@pytest.fixture
def arr_float_nan_1d(arr_float_nan):
    return arr_float_nan[:, 0]


@pytest.fixture
def arr_float1_nan_1d(arr_float1_nan):
    return arr_float1_nan[:, 0]


@pytest.fixture
def arr_nan_float1_1d(arr_nan_float1):
    return arr_nan_float1[:, 0]


@pytest.fixture(
    params=[
        "nanany",
        "nanall",
        "nansum",
        "nanmean",
        "nanmedian",
        "nanstd",
        "nanvar",
        "nansem",
        "nanargmax",
        "nanargmin",
        "nanmax",
        "nanmin",
        "nanskew",
        "nankurt",
        "nanprod",
    ]
)
def nanops_univariate_methods(request):
    return request.param


class TestnanopsDataFrame:
    def setup_method(self):
        nanops._USE_BOTTLENECK = False

        arr_shape = (11, 7)

        self.arr_float = np.random.default_rng(2).standard_normal(arr_shape)
        self.arr_float1 = np.random.default_rng(2).standard_normal(arr_shape)
        self.arr_complex = self.arr_float + self.arr_float1 * 1j
        self.arr_int = np.random.default_rng(2).integers(-10, 10, arr_shape)
        self.arr_bool = np.random.default_rng(2).integers(0, 2, arr_shape) == 0
        self.arr_str = np.abs(self.arr_float).astype("S")
        self.arr_utf = np.abs(self.arr_float).astype("U")
        self.arr_date = (
            np.random.default_rng(2).integers(0, 20000, arr_shape).astype("M8[ns]")
        )
        self.arr_tdelta = (
            np.random.default_rng(2).integers(0, 20000, arr_shape).astype("m8[ns]")
        )

        self.arr_nan = np.tile(np.nan, arr_shape)
        self.arr_float_nan = np.vstack([self.arr_float, self.arr_nan])
        self.arr_float1_nan = np.vstack([self.arr_float1, self.arr_nan])
        self.arr_nan_float1 = np.vstack([self.arr_nan, self.arr_float1])
        self.arr_nan_nan = np.vstack([self.arr_nan, self.arr_nan])

        self.arr_inf = self.arr_float * np.inf
        self.arr_float_inf = np.vstack([self.arr_float, self.arr_inf])

        self.arr_nan_inf = np.vstack([self.arr_nan, self.arr_inf])
        self.arr_float_nan_inf = np.vstack([self.arr_float, self.arr_nan, self.arr_inf])
        self.arr_nan_nan_inf = np.vstack([self.arr_nan, self.arr_nan, self.arr_inf])
        self.arr_obj = np.vstack(
            [
                self.arr_float.astype("O"),
                self.arr_int.astype("O"),
                self.arr_bool.astype("O"),
                self.arr_complex.astype("O"),
                self.arr_str.astype("O"),
                self.arr_utf.astype("O"),
                self.arr_date.astype("O"),
                self.arr_tdelta.astype("O"),
            ]
        )

        with np.errstate(invalid="ignore"):
            self.arr_nan_nanj = self.arr_nan + self.arr_nan * 1j
            self.arr_complex_nan = np.vstack([self.arr_complex, self.arr_nan_nanj])

            self.arr_nan_infj = self.arr_inf * 1j
            self.arr_complex_nan_infj = np.vstack([self.arr_complex, self.arr_nan_infj])

        self.arr_float_2d = self.arr_float
        self.arr_float1_2d = self.arr_float1

        self.arr_nan_2d = self.arr_nan
        self.arr_float_nan_2d = self.arr_float_nan
        self.arr_float1_nan_2d = self.arr_float1_nan
        self.arr_nan_float1_2d = self.arr_nan_float1

        self.arr_float_1d = self.arr_float[:, 0]
        self.arr_float1_1d = self.arr_float1[:, 0]

        self.arr_nan_1d = self.arr_nan[:, 0]
        self.arr_float_nan_1d = self.arr_float_nan[:, 0]
        self.arr_float1_nan_1d = self.arr_float1_nan[:, 0]
        self.arr_nan_float1_1d = self.arr_nan_float1[:, 0]

    def teardown_method(self):
        nanops._USE_BOTTLENECK = use_bn

    def check_results(self, targ, res, axis, check_dtype=True):
        res = getattr(res, "asm8", res)

        if (
            axis != 0
            and hasattr(targ, "shape")
            and targ.ndim
            and targ.shape != res.shape
        ):
            res = np.split(res, [targ.shape[0]], axis=0)[0]

        try:
            tm.assert_almost_equal(targ, res, check_dtype=check_dtype)
        except AssertionError:
            # handle timedelta dtypes
            if hasattr(targ, "dtype") and targ.dtype == "m8[ns]":
                raise

            # There are sometimes rounding errors with
            # complex and object dtypes.
            # If it isn't one of those, re-raise the error.
            if not hasattr(res, "dtype") or res.dtype.kind not in ["c", "O"]:
                raise
            # convert object dtypes to something that can be split into
            # real and imaginary parts
            if res.dtype.kind == "O":
                if targ.dtype.kind != "O":
                    res = res.astype(targ.dtype)
                else:
                    cast_dtype = "c16" if hasattr(np, "complex128") else "f8"
                    res = res.astype(cast_dtype)
                    targ = targ.astype(cast_dtype)
            # there should never be a case where numpy returns an object
            # but nanops doesn't, so make that an exception
            elif targ.dtype.kind == "O":
                raise
            tm.assert_almost_equal(np.real(targ), np.real(res), check_dtype=check_dtype)
            tm.assert_almost_equal(np.imag(targ), np.imag(res), check_dtype=check_dtype)

    def check_fun_data(
        self,
        testfunc,
        targfunc,
        testar,
        testarval,
        targarval,
        skipna,
        check_dtype=True,
        empty_targfunc=None,
        **kwargs,
    ):
        for axis in [*list(range(targarval.ndim)), None]:
            targartempval = targarval if skipna else testarval
            if skipna and empty_targfunc and pd.isna(targartempval).all():
                targ = empty_targfunc(targartempval, axis=axis, **kwargs)
            else:
                targ = targfunc(targartempval, axis=axis, **kwargs)

            if targartempval.dtype == object and (
                targfunc is np.any or targfunc is np.all
            ):
                # GH#12863 the numpy functions will retain e.g. floatiness
                if isinstance(targ, np.ndarray):
                    targ = targ.astype(bool)
                else:
                    targ = bool(targ)

            if testfunc.__name__ in ["nanargmax", "nanargmin"] and (
                testar.startswith("arr_nan")
                or (testar.endswith("nan") and (not skipna or axis == 1))
            ):
                with pytest.raises(ValueError, match="Encountered .* NA value"):
                    testfunc(testarval, axis=axis, skipna=skipna, **kwargs)
                return
            res = testfunc(testarval, axis=axis, skipna=skipna, **kwargs)

            if (
                isinstance(targ, np.complex128)
                and isinstance(res, float)
                and np.isnan(targ)
                and np.isnan(res)
            ):
                # GH#18463
                targ = res

            self.check_results(targ, res, axis, check_dtype=check_dtype)
            if skipna:
                res = testfunc(testarval, axis=axis, **kwargs)
                self.check_results(targ, res, axis, check_dtype=check_dtype)
            if axis is None:
                res = testfunc(testarval, skipna=skipna, **kwargs)
                self.check_results(targ, res, axis, check_dtype=check_dtype)
            if skipna and axis is None:
                res = testfunc(testarval, **kwargs)
                self.check_results(targ, res, axis, check_dtype=check_dtype)

        if testarval.ndim <= 1:
            return

        # Recurse on lower-dimension
        testarval2 = np.take(testarval, 0, axis=-1)
        targarval2 = np.take(targarval, 0, axis=-1)
        self.check_fun_data(
            testfunc,
            targfunc,
            testar,
            testarval2,
            targarval2,
            skipna=skipna,
            check_dtype=check_dtype,
            empty_targfunc=empty_targfunc,
            **kwargs,
        )

    def check_fun(
        self, testfunc, targfunc, testar, skipna, empty_targfunc=None, **kwargs
    ):
        targar = testar
        if testar.endswith("_nan") and hasattr(self, testar[:-4]):
            targar = testar[:-4]

        testarval = getattr(self, testar)
        targarval = getattr(self, targar)
        self.check_fun_data(
            testfunc,
            targfunc,
            testar,
            testarval,
            targarval,
            skipna=skipna,
            empty_targfunc=empty_targfunc,
            **kwargs,
        )

    def check_funs(
        self,
        testfunc,
        targfunc,
        skipna,
        allow_complex=True,
        allow_all_nan=True,
        allow_date=True,
        allow_tdelta=True,
        allow_obj=True,
        **kwargs,
    ):
        self.check_fun(testfunc, targfunc, "arr_float", skipna, **kwargs)
        self.check_fun(testfunc, targfunc, "arr_float_nan", skipna, **kwargs)
        self.check_fun(testfunc, targfunc, "arr_int", skipna, **kwargs)
        self.check_fun(testfunc, targfunc, "arr_bool", skipna, **kwargs)
        objs = [
            self.arr_float.astype("O"),
            self.arr_int.astype("O"),
            self.arr_bool.astype("O"),
        ]

        if allow_all_nan:
            self.check_fun(testfunc, targfunc, "arr_nan", skipna, **kwargs)

        if allow_complex:
            self.check_fun(testfunc, targfunc, "arr_complex", skipna, **kwargs)
            self.check_fun(testfunc, targfunc, "arr_complex_nan", skipna, **kwargs)
            if allow_all_nan:
                self.check_fun(testfunc, targfunc, "arr_nan_nanj", skipna, **kwargs)
            objs += [self.arr_complex.astype("O")]

        if allow_date:
            targfunc(self.arr_date)
            self.check_fun(testfunc, targfunc, "arr_date", skipna, **kwargs)
            objs += [self.arr_date.astype("O")]

        if allow_tdelta:
            try:
                targfunc(self.arr_tdelta)
            except TypeError:
                pass
            else:
                self.check_fun(testfunc, targfunc, "arr_tdelta", skipna, **kwargs)
                objs += [self.arr_tdelta.astype("O")]

        if allow_obj:
            self.arr_obj = np.vstack(objs)
            # some nanops handle object dtypes better than their numpy
            # counterparts, so the numpy functions need to be given something
            # else
            if allow_obj == "convert":
                targfunc = partial(
                    self._badobj_wrap, func=targfunc, allow_complex=allow_complex
                )
            self.check_fun(testfunc, targfunc, "arr_obj", skipna, **kwargs)

    def _badobj_wrap(self, value, func, allow_complex=True, **kwargs):
        if value.dtype.kind == "O":
            if allow_complex:
                value = value.astype("c16")
            else:
                value = value.astype("f8")
        return func(value, **kwargs)

    @pytest.mark.parametrize(
        "nan_op,np_op", [(nanops.nanany, np.any), (nanops.nanall, np.all)]
    )
    def test_nan_funcs(self, nan_op, np_op, skipna):
        self.check_funs(nan_op, np_op, skipna, allow_all_nan=False, allow_date=False)

    def test_nansum(self, skipna):
        self.check_funs(
            nanops.nansum,
            np.sum,
            skipna,
            allow_date=False,
            check_dtype=False,
            empty_targfunc=np.nansum,
        )

    def test_nanmean(self, skipna):
        self.check_funs(
            nanops.nanmean, np.mean, skipna, allow_obj=False, allow_date=False
        )

    def test_nanmedian(self, skipna):
        self.check_funs(
            nanops.nanmedian,
            np.median,
            skipna,
            allow_complex=False,
            allow_date=False,
            allow_obj="convert",
        )

    @pytest.mark.parametrize("ddof", range(3))
    def test_nanvar(self, ddof, skipna):
        self.check_funs(
            nanops.nanvar,
            np.var,
            skipna,
            allow_complex=False,
            allow_date=False,
            allow_obj="convert",
            ddof=ddof,
        )

    @pytest.mark.parametrize("ddof", range(3))
    def test_nanstd(self, ddof, skipna):
        self.check_funs(
            nanops.nanstd,
            np.std,
            skipna,
            allow_complex=False,
            allow_date=False,
            allow_obj="convert",
            ddof=ddof,
        )

    @pytest.mark.parametrize("ddof", range(3))
    def test_nansem(self, ddof, skipna):
        sp_stats = pytest.importorskip("scipy.stats")

        with np.errstate(invalid="ignore"):
            self.check_funs(
                nanops.nansem,
                sp_stats.sem,
                skipna,
                allow_complex=False,
                allow_date=False,
                allow_tdelta=False,
                allow_obj="convert",
                ddof=ddof,
            )

    @pytest.mark.filterwarnings(
        "ignore:.*deprecated on complex data:pandas.errors.Pandas4Warning"
    )
    @pytest.mark.parametrize(
        "nan_op,np_op", [(nanops.nanmin, np.min), (nanops.nanmax, np.max)]
    )
    def test_nanops_with_warnings(self, nan_op, np_op, skipna):
        self.check_funs(nan_op, np_op, skipna, allow_obj=False)

    def _argminmax_wrap(self, value, axis=None, func=None):
        res = func(value, axis)
        nans = np.min(value, axis)
        nullnan = pd.isna(nans)
        if res.ndim:
            res[nullnan] = -1
        elif (hasattr(nullnan, "all") and nullnan.all()) or (
            not hasattr(nullnan, "all") and nullnan
        ):
            res = -1
        return res

    @pytest.mark.filterwarnings(
        "ignore:.*deprecated on complex data:pandas.errors.Pandas4Warning"
    )
    def test_nanargmax(self, skipna):
        func = partial(self._argminmax_wrap, func=np.argmax)
        self.check_funs(nanops.nanargmax, func, skipna, allow_obj=False)

    @pytest.mark.filterwarnings(
        "ignore:.*deprecated on complex data:pandas.errors.Pandas4Warning"
    )
    def test_nanargmin(self, skipna):
        func = partial(self._argminmax_wrap, func=np.argmin)
        self.check_funs(nanops.nanargmin, func, skipna, allow_obj=False)

    def _skew_kurt_wrap(self, values, axis=None, func=None):
        if not isinstance(values.dtype.type, np.floating):
            values = values.astype("f8")
        result = func(values, axis=axis, bias=False)
        return result

    def test_nanskew(self, skipna):
        sp_stats = pytest.importorskip("scipy.stats")

        func = partial(self._skew_kurt_wrap, func=sp_stats.skew)
        with np.errstate(invalid="ignore"):
            self.check_funs(
                nanops.nanskew,
                func,
                skipna,
                allow_complex=False,
                allow_date=False,
                allow_tdelta=False,
            )

    def test_nankurt(self, skipna):
        sp_stats = pytest.importorskip("scipy.stats")

        func1 = partial(sp_stats.kurtosis, fisher=True)
        func = partial(self._skew_kurt_wrap, func=func1)
        with np.errstate(invalid="ignore"):
            self.check_funs(
                nanops.nankurt,
                func,
                skipna,
                allow_complex=False,
                allow_date=False,
                allow_tdelta=False,
            )

    def test_nanprod(self, skipna):
        self.check_funs(
            nanops.nanprod,
            np.prod,
            skipna,
            allow_date=False,
            allow_tdelta=False,
            empty_targfunc=np.nanprod,
        )

    def check_nancorr_nancov_2d(self, checkfun, targ0, targ1, **kwargs):
        res00 = checkfun(self.arr_float_2d, self.arr_float1_2d, **kwargs)
        res01 = checkfun(
            self.arr_float_2d,
            self.arr_float1_2d,
            min_periods=len(self.arr_float_2d) - 1,
            **kwargs,
        )
        tm.assert_almost_equal(targ0, res00)
        tm.assert_almost_equal(targ0, res01)

        res10 = checkfun(self.arr_float_nan_2d, self.arr_float1_nan_2d, **kwargs)
        res11 = checkfun(
            self.arr_float_nan_2d,
            self.arr_float1_nan_2d,
            min_periods=len(self.arr_float_2d) - 1,
            **kwargs,
        )
        tm.assert_almost_equal(targ1, res10)
        tm.assert_almost_equal(targ1, res11)

        targ2 = np.nan
        res20 = checkfun(self.arr_nan_2d, self.arr_float1_2d, **kwargs)
        res21 = checkfun(self.arr_float_2d, self.arr_nan_2d, **kwargs)
        res22 = checkfun(self.arr_nan_2d, self.arr_nan_2d, **kwargs)
        res23 = checkfun(self.arr_float_nan_2d, self.arr_nan_float1_2d, **kwargs)
        res24 = checkfun(
            self.arr_float_nan_2d,
            self.arr_nan_float1_2d,
            min_periods=len(self.arr_float_2d) - 1,
            **kwargs,
        )
        res25 = checkfun(
            self.arr_float_2d,
            self.arr_float1_2d,
            min_periods=len(self.arr_float_2d) + 1,
            **kwargs,
        )
        tm.assert_almost_equal(targ2, res20)
        tm.assert_almost_equal(targ2, res21)
        tm.assert_almost_equal(targ2, res22)
        tm.assert_almost_equal(targ2, res23)
        tm.assert_almost_equal(targ2, res24)
        tm.assert_almost_equal(targ2, res25)

    def check_nancorr_nancov_1d(self, checkfun, targ0, targ1, **kwargs):
        res00 = checkfun(self.arr_float_1d, self.arr_float1_1d, **kwargs)
        res01 = checkfun(
            self.arr_float_1d,
            self.arr_float1_1d,
            min_periods=len(self.arr_float_1d) - 1,
            **kwargs,
        )
        tm.assert_almost_equal(targ0, res00)
        tm.assert_almost_equal(targ0, res01)

        res10 = checkfun(self.arr_float_nan_1d, self.arr_float1_nan_1d, **kwargs)
        res11 = checkfun(
            self.arr_float_nan_1d,
            self.arr_float1_nan_1d,
            min_periods=len(self.arr_float_1d) - 1,
            **kwargs,
        )
        tm.assert_almost_equal(targ1, res10)
        tm.assert_almost_equal(targ1, res11)

        targ2 = np.nan
        res20 = checkfun(self.arr_nan_1d, self.arr_float1_1d, **kwargs)
        res21 = checkfun(self.arr_float_1d, self.arr_nan_1d, **kwargs)
        res22 = checkfun(self.arr_nan_1d, self.arr_nan_1d, **kwargs)
        res23 = checkfun(self.arr_float_nan_1d, self.arr_nan_float1_1d, **kwargs)
        res24 = checkfun(
            self.arr_float_nan_1d,
            self.arr_nan_float1_1d,
            min_periods=len(self.arr_float_1d) - 1,
            **kwargs,
        )
        res25 = checkfun(
            self.arr_float_1d,
            self.arr_float1_1d,
            min_periods=len(self.arr_float_1d) + 1,
            **kwargs,
        )
        tm.assert_almost_equal(targ2, res20)
        tm.assert_almost_equal(targ2, res21)
        tm.assert_almost_equal(targ2, res22)
        tm.assert_almost_equal(targ2, res23)
        tm.assert_almost_equal(targ2, res24)
        tm.assert_almost_equal(targ2, res25)

    def test_nancorr(self):
        targ0 = np.corrcoef(self.arr_float_2d, self.arr_float1_2d)[0, 1]
        targ1 = np.corrcoef(self.arr_float_2d.flat, self.arr_float1_2d.flat)[0, 1]
        self.check_nancorr_nancov_2d(nanops.nancorr, targ0, targ1)
        targ0 = np.corrcoef(self.arr_float_1d, self.arr_float1_1d)[0, 1]
        targ1 = np.corrcoef(self.arr_float_1d.flat, self.arr_float1_1d.flat)[0, 1]
        self.check_nancorr_nancov_1d(nanops.nancorr, targ0, targ1, method="pearson")

    def test_nancorr_pearson(self):
        targ0 = np.corrcoef(self.arr_float_2d, self.arr_float1_2d)[0, 1]
        targ1 = np.corrcoef(self.arr_float_2d.flat, self.arr_float1_2d.flat)[0, 1]
        self.check_nancorr_nancov_2d(nanops.nancorr, targ0, targ1, method="pearson")
        targ0 = np.corrcoef(self.arr_float_1d, self.arr_float1_1d)[0, 1]
        targ1 = np.corrcoef(self.arr_float_1d.flat, self.arr_float1_1d.flat)[0, 1]
        self.check_nancorr_nancov_1d(nanops.nancorr, targ0, targ1, method="pearson")

    @pytest.mark.parametrize("dtype", [np.float64, np.float32, np.int64])
    def test_nancorr_pearson_matches_corrcoef_1d_numeric(self, dtype):
        a = np.array([1, 2, 4, 8, 16], dtype=dtype)
        b = np.array([2, 3, 5, 9, 17], dtype=dtype)

        result = nanops.nancorr(a, b, method="pearson")
        expected = np.corrcoef(a, b)[0, 1]

        assert type(result) is type(expected)
        tm.assert_almost_equal(result, expected)

    @pytest.mark.parametrize(
        "a, b",
        [
            (
                np.array([1 + 1j, 2 + 2j, 4 + 4j]),
                np.array([2 + 2j, 3 + 3j, 5 + 5j]),
            ),
            (
                np.array([[1.0, 2.0], [4.0, 8.0]]),
                np.array([[2.0, 3.0], [5.0, 9.0]]),
            ),
        ],
    )
    def test_nancorr_pearson_fallback_matches_corrcoef(self, a, b):
        corr_func = nanops.get_corr_func("pearson")

        result = corr_func(a, b)
        expected = np.corrcoef(a, b)[0, 1]

        tm.assert_almost_equal(result, expected)

    def test_nancorr_pearson_pairwise_complete_matches_corrcoef(self):
        a = np.array([1.0, np.nan, 4.0, 8.0, 16.0])
        b = np.array([2.0, 3.0, 5.0, 9.0, np.nan])
        valid = ~pd.isna(a) & ~pd.isna(b)

        result = nanops.nancorr(a, b, method="pearson")
        expected = np.corrcoef(a[valid], b[valid])[0, 1]

        tm.assert_almost_equal(result, expected)

    @pytest.mark.parametrize(
        "a, b, expected",
        [
            (
                np.array([1e100, 2e100, 3e100]),
                np.array([1e100, 2e100, 3e100]),
                1.0,
            ),
            (
                np.array([1e-160, 2e-160, 3e-160]),
                np.array([1e-160, 2e-160, 3e-160]),
                1.0,
            ),
            (
                np.array([1e100, 2e100, 3e100]),
                np.array([1e-160, 2e-160, 3e-160]),
                1.0,
            ),
            (
                np.array([1e100, 2e100, 3e100]),
                np.array([3e-160, 2e-160, 1e-160]),
                -1.0,
            ),
        ],
    )
    def test_nancorr_pearson_extreme_magnitudes(self, a, b, expected):
        result = nanops.nancorr(a, b, method="pearson")

        tm.assert_almost_equal(result, expected)

    @pytest.mark.parametrize(
        "a, b",
        [
            (np.array([1.0]), np.array([2.0])),
            (np.array([1.0, 1.0, 1.0]), np.array([2.0, 3.0, 4.0])),
        ],
    )
    def test_nancorr_pearson_not_well_defined(self, a, b):
        result = nanops.nancorr(a, b, method="pearson")

        assert pd.isna(result)

    def test_nancorr_kendall(self):
        sp_stats = pytest.importorskip("scipy.stats")

        targ0 = sp_stats.kendalltau(self.arr_float_2d, self.arr_float1_2d)[0]
        targ1 = sp_stats.kendalltau(self.arr_float_2d.flat, self.arr_float1_2d.flat)[0]
        self.check_nancorr_nancov_2d(nanops.nancorr, targ0, targ1, method="kendall")
        targ0 = sp_stats.kendalltau(self.arr_float_1d, self.arr_float1_1d)[0]
        targ1 = sp_stats.kendalltau(self.arr_float_1d.flat, self.arr_float1_1d.flat)[0]
        self.check_nancorr_nancov_1d(nanops.nancorr, targ0, targ1, method="kendall")

    def test_nancorr_spearman(self):
        sp_stats = pytest.importorskip("scipy.stats")

        targ0 = sp_stats.spearmanr(self.arr_float_2d, self.arr_float1_2d)[0]
        targ1 = sp_stats.spearmanr(self.arr_float_2d.flat, self.arr_float1_2d.flat)[0]
        self.check_nancorr_nancov_2d(nanops.nancorr, targ0, targ1, method="spearman")
        targ0 = sp_stats.spearmanr(self.arr_float_1d, self.arr_float1_1d)[0]
        targ1 = sp_stats.spearmanr(self.arr_float_1d.flat, self.arr_float1_1d.flat)[0]
        self.check_nancorr_nancov_1d(nanops.nancorr, targ0, targ1, method="spearman")

    def test_invalid_method(self):
        pytest.importorskip("scipy")
        targ0 = np.corrcoef(self.arr_float_2d, self.arr_float1_2d)[0, 1]
        targ1 = np.corrcoef(self.arr_float_2d.flat, self.arr_float1_2d.flat)[0, 1]
        msg = "Unknown method 'foo', expected one of 'kendall', 'spearman'"
        with pytest.raises(ValueError, match=msg):
            self.check_nancorr_nancov_1d(nanops.nancorr, targ0, targ1, method="foo")

    def test_nancov(self):
        targ0 = np.cov(self.arr_float_2d, self.arr_float1_2d)[0, 1]
        targ1 = np.cov(self.arr_float_2d.flat, self.arr_float1_2d.flat)[0, 1]
        self.check_nancorr_nancov_2d(nanops.nancov, targ0, targ1)
        targ0 = np.cov(self.arr_float_1d, self.arr_float1_1d)[0, 1]
        targ1 = np.cov(self.arr_float_1d.flat, self.arr_float1_1d.flat)[0, 1]
        self.check_nancorr_nancov_1d(nanops.nancov, targ0, targ1)


@pytest.mark.parametrize(
    "arr, correct",
    [
        ("arr_complex", False),
        ("arr_int", False),
        ("arr_bool", False),
        ("arr_str", False),
        ("arr_utf", False),
        ("arr_complex_nan", False),
        ("arr_nan_nanj", False),
        ("arr_nan_infj", True),
        ("arr_complex_nan_infj", True),
    ],
)
def test_has_infs_non_float(request, arr, correct, disable_bottleneck):
    val = request.getfixturevalue(arr)
    while getattr(val, "ndim", True):
        res0 = nanops._has_infs(val)
        if correct:
            assert res0
        else:
            assert not res0

        if not hasattr(val, "ndim"):
            break

        # Reduce dimension for next step in the loop
        val = np.take(val, 0, axis=-1)


@pytest.mark.parametrize(
    "arr, correct",
    [
        ("arr_float", False),
        ("arr_nan", False),
        ("arr_float_nan", False),
        ("arr_nan_nan", False),
        ("arr_float_inf", True),
        ("arr_inf", True),
        ("arr_nan_inf", True),
        ("arr_float_nan_inf", True),
        ("arr_nan_nan_inf", True),
    ],
)
@pytest.mark.parametrize("astype", [None, "f4", "f2"])
def test_has_infs_floats(request, arr, correct, astype, disable_bottleneck):
    val = request.getfixturevalue(arr)
    if astype is not None:
        val = val.astype(astype)
    while getattr(val, "ndim", True):
        res0 = nanops._has_infs(val)
        if correct:
            assert res0
        else:
            assert not res0

        if not hasattr(val, "ndim"):
            break

        # Reduce dimension for next step in the loop
        val = np.take(val, 0, axis=-1)


@pytest.mark.parametrize(
    "fixture", ["arr_float", "arr_complex", "arr_int", "arr_bool", "arr_str", "arr_utf"]
)
def test_bn_ok_dtype(fixture, request, disable_bottleneck):
    obj = request.getfixturevalue(fixture)
    assert nanops._bn_ok_dtype(obj.dtype, "test")


@pytest.mark.parametrize(
    "fixture",
    [
        "arr_date",
        "arr_tdelta",
        "arr_obj",
    ],
)
def test_bn_not_ok_dtype(fixture, request, disable_bottleneck):
    obj = request.getfixturevalue(fixture)
    assert not nanops._bn_ok_dtype(obj.dtype, "test")


@pytest.mark.parametrize("scalar", [complex, np.complex64, np.complex128])
@pytest.mark.parametrize("func", ["nanmean", "nanmedian", "nanvar", "nanstd"])
def test_object_complex_matches_native(func, scalar):
    # an object array of complex reduces exactly as the complex128 array it
    #  represents, whichever flavour of complex scalar it holds
    vals = [scalar(1 + 2j), scalar(3 - 1j), scalar(-2j)]
    objarr = np.empty(3, dtype=object)
    objarr[:] = vals
    warn = Pandas4Warning if func == "nanmedian" else None
    with tm.assert_produces_warning(warn, match=COMPLEX_MSG):
        expected = getattr(nanops, func)(np.array(vals, dtype=np.complex128))
        assert getattr(nanops, func)(objarr) == expected


@pytest.mark.parametrize(
    "nat", [pd.NaT, np.datetime64("NaT", "ns"), np.timedelta64("NaT", "ns")]
)
@pytest.mark.parametrize("func", ["nanmean", "nanmedian", "nanvar", "nanstd", "nansem"])
def test_object_nat_is_na(func, nat):
    # GH#34671 a NaT is missing-ness rather than a datetime, so it is masked
    #  out like any other NA whichever flavour of NaT it is
    objarr = np.empty(3, dtype=object)
    objarr[:] = [1.0, nat, 3.0]
    expected = getattr(nanops, func)(np.array([1.0, np.nan, 3.0]))
    assert getattr(nanops, func)(objarr) == expected


def test_nanmedian_complex_without_bottleneck(disable_bottleneck):
    # the imaginary part was silently discarded on builds without bottleneck
    values = np.array([1 + 2j, 3 + 4j, 5j, 1j])
    with tm.assert_produces_warning(Pandas4Warning, match=COMPLEX_MSG):
        assert nanops.nanmedian(values) == 0.5 + 3.5j


@pytest.mark.parametrize("dtype", ["float32", "float64", "complex64", "complex128"])
def test_nanmedian_skipna_false_keeps_dtype(disable_bottleneck, dtype):
    # GH#68487 the propagated NaN was a bare float, so the 2-D result took its
    #  dtype from whichever slice was reduced first
    values = np.array([1, np.nan, 3], dtype=dtype)
    warn = Pandas4Warning if values.dtype.kind == "c" else None

    with tm.assert_produces_warning(warn, match=COMPLEX_MSG):
        result = nanops.nanmedian(values, skipna=False)
    assert result.dtype == values.dtype

    with tm.assert_produces_warning(warn, match=COMPLEX_MSG):
        result = nanops.nanmedian(values.reshape(1, 3), axis=1, skipna=False)
    assert result.dtype == values.dtype


@pytest.mark.parametrize("dtype", ["float16", "float32"])
@pytest.mark.parametrize("ddof", [1, 3, 5])
@pytest.mark.parametrize("func", ["nanvar", "nanstd", "nansem"])
def test_nanvar_family_keeps_dtype(disable_bottleneck, func, ddof, dtype):
    # GH#68487 count and its degrees of freedom went to a bare float once
    #  ddof >= count, which widened the 1-D result but not the 2-D one
    values = np.array([1, 2, 3], dtype=dtype)
    # GH#41277 float16 upcasts to float64, like nansum/nanmean
    expected_dtype = np.float64 if dtype == "float16" else values.dtype

    result = getattr(nanops, func)(values, ddof=ddof)
    assert result.dtype == expected_dtype

    result = getattr(nanops, func)(values.reshape(1, 3), axis=1, ddof=ddof)
    assert result.dtype == expected_dtype


@pytest.mark.parametrize("shape", [(1, 1), (1, 3), (3, 1), (3, 3)])
@pytest.mark.parametrize("axis", [0, 1])
@pytest.mark.parametrize("skipna", [True, False])
def test_nanmedian_2d_matches_numpy(disable_bottleneck, shape, axis, skipna):
    # GH#68191: the squeezable fastpath returned a 0-d result for a (1, 1) array
    values = np.arange(shape[0] * shape[1], dtype="f8").reshape(shape)
    if values.shape[axis] > 1:
        # an all-NaN slice would only be testing numpy's warning behaviour
        values[0, 0] = np.nan
    expected = (
        np.nanmedian(values, axis=axis) if skipna else np.median(values, axis=axis)
    )
    result = nanops.nanmedian(values, axis=axis, skipna=skipna)
    tm.assert_numpy_array_equal(result, expected)


def test_ensure_numeric_passthrough():
    # non-object dtypes are handed back untouched
    values = np.array([1, 2, 3])
    assert nanops._ensure_numeric(values) is values


@pytest.mark.parametrize(
    "values, expected",
    [
        ([1, 2, 3], np.array([1.0, 2.0, 3.0])),
        ([1.0, None, 3.0], np.array([1.0, np.nan, 3.0])),
        ([1.0, pd.NA, 3.0], np.array([1.0, np.nan, 3.0])),
        # a NaT is missing-ness, not a datetime, whichever flavour it is
        ([1.0, pd.NaT, 3.0], np.array([1.0, np.nan, 3.0])),
        ([1.0, np.datetime64("NaT", "ns"), 3.0], np.array([1.0, np.nan, 3.0])),
        ([1.0, np.timedelta64("NaT", "ns"), 3.0], np.array([1.0, np.nan, 3.0])),
        ([Decimal(1), Decimal(2)], np.array([1.0, 2.0])),
        ([True, False], np.array([1.0, 0.0])),
        ([1 + 2j, 3.0], np.array([1 + 2j, 3 + 0j])),
        # numpy complex scalars have __float__, unlike Python complex, so a
        #  float64 attempt would silently discard the imaginary part
        ([np.complex64(1 - 1j), 3.0], np.array([1 - 1j, 3 + 0j])),
        ([np.complex128(1 - 1j), 3.0], np.array([1 - 1j, 3 + 0j])),
    ],
)
def test_ensure_numeric_object(values, expected):
    result = nanops._ensure_numeric(np.array(values, dtype=object))
    tm.assert_numpy_array_equal(result, expected)


@pytest.mark.parametrize(
    "values, match",
    [
        (["1", "2", "3"], "'1'"),
        ([1.0, "2", 3.0], "'2'"),
        (["foo", "bar"], "'foo'"),
        ([b"1", b"2"], "b'1'"),
        ([np.datetime64("2020-01-01"), np.datetime64("2020-01-02")], "datetime64"),
        ([np.timedelta64(1, "D")], "timedelta64"),
        # a leading NaT does not let the datetime64 behind it through
        ([1.0, np.datetime64("NaT", "ns"), np.datetime64("2020-01-01")], "datetime64"),
        ([1.0, np.timedelta64("NaT", "ns"), np.timedelta64(1, "D")], "timedelta64"),
        ([pd.Timestamp("2020-01-01")], "Timestamp"),
        # the NA is not the culprit; the message names the element that is
        ([1 + 2j, pd.NA, pd.Timestamp("2020-01-01")], "Timestamp"),
        ([[1, 2], [3, 4]], r"\[1, 2\]"),
        ([{}, {}], r"\{\}"),
    ],
)
def test_ensure_numeric_raises(values, match):
    # GH#44008, GH#36703 nothing that is not a number is converted implicitly
    arr = np.empty(len(values), dtype=object)
    arr[:] = values
    with pytest.raises(TypeError, match=f"Could not convert .*{match}"):
        nanops._ensure_numeric(arr)


@pytest.mark.parametrize(
    "values, expected",
    [
        # numpy's own object->complex128 cast maps None to nan+nanj, not nan+0j
        ([1 + 2j, None], np.array([1 + 2j, complex(np.nan, np.nan)])),
        ([1 + 2j, np.nan], np.array([1 + 2j, complex(np.nan, 0)])),
        # NaT/pd.NA numpy refuses outright, so they get the same NaN as None
        ([1 + 2j, pd.NaT], np.array([1 + 2j, complex(np.nan, np.nan)])),
        ([1 + 2j, pd.NA], np.array([1 + 2j, complex(np.nan, np.nan)])),
        # each NA maps the same way whichever other NAs share the array
        (
            [1 + 2j, None, np.nan],
            np.array([1 + 2j, complex(np.nan, np.nan), complex(np.nan, 0)]),
        ),
        (
            [1 + 2j, pd.NA, np.nan],
            np.array([1 + 2j, complex(np.nan, np.nan), complex(np.nan, 0)]),
        ),
        (
            [1 + 2j, pd.NaT, np.nan],
            np.array([1 + 2j, complex(np.nan, np.nan), complex(np.nan, 0)]),
        ),
        (
            [1 + 2j, np.datetime64("NaT", "ns")],
            np.array([1 + 2j, complex(np.nan, np.nan)]),
        ),
        (
            [1 + 2j, np.timedelta64("NaT", "ns"), np.nan],
            np.array([1 + 2j, complex(np.nan, np.nan), complex(np.nan, 0)]),
        ),
        # a Decimal NaN is one numpy can cast itself, so it keeps nan+0j even
        #  when it shares the array with an NA that numpy refuses
        ([1 + 2j, Decimal("NaN")], np.array([1 + 2j, complex(np.nan, 0)])),
        (
            [1 + 2j, pd.NA, Decimal("NaN")],
            np.array([1 + 2j, complex(np.nan, np.nan), complex(np.nan, 0)]),
        ),
    ],
)
def test_ensure_numeric_complex_na(values, expected):
    # the NaN standing in for NA keeps its imaginary part
    arr = np.empty(len(values), dtype=object)
    arr[:] = values
    tm.assert_numpy_array_equal(nanops._ensure_numeric(arr), expected)


@pytest.mark.parametrize("dtype", ["U1", "S1", np.dtypes.StringDType()])
def test_ensure_numeric_str_dtype(dtype):
    # numeric-looking strings are rejected whichever string dtype holds them
    values = np.array(["1", "2"], dtype=dtype)
    with pytest.raises(TypeError, match="Could not convert .* values to numeric"):
        nanops._ensure_numeric(values)


class TestNanvarFixedValues:
    # xref GH10242
    # Samples from a normal distribution.
    @pytest.fixture
    def variance(self):
        return 3.0

    @pytest.fixture
    def samples(self, variance):
        return self.prng.normal(scale=variance**0.5, size=100000)

    def test_nanvar_all_finite(self, samples, variance):
        actual_variance = nanops.nanvar(samples)
        tm.assert_almost_equal(actual_variance, variance, rtol=1e-2)

    def test_nanvar_nans(self, samples, variance):
        samples_test = np.nan * np.ones(2 * samples.shape[0])
        samples_test[::2] = samples

        actual_variance = nanops.nanvar(samples_test, skipna=True)
        tm.assert_almost_equal(actual_variance, variance, rtol=1e-2)

        actual_variance = nanops.nanvar(samples_test, skipna=False)
        tm.assert_almost_equal(actual_variance, np.nan, rtol=1e-2)

    def test_nanstd_nans(self, samples, variance):
        samples_test = np.nan * np.ones(2 * samples.shape[0])
        samples_test[::2] = samples

        actual_std = nanops.nanstd(samples_test, skipna=True)
        tm.assert_almost_equal(actual_std, variance**0.5, rtol=1e-2)

        actual_std = nanops.nanvar(samples_test, skipna=False)
        tm.assert_almost_equal(actual_std, np.nan, rtol=1e-2)

    def test_nanvar_axis(self, samples, variance):
        # Generate some sample data.
        samples_unif = self.prng.uniform(size=samples.shape[0])
        samples = np.vstack([samples, samples_unif])

        actual_variance = nanops.nanvar(samples, axis=1)
        tm.assert_almost_equal(
            actual_variance, np.array([variance, 1.0 / 12]), rtol=1e-2
        )

    def test_nanvar_ddof(self):
        n = 5
        samples = self.prng.uniform(size=(10000, n + 1))
        samples[:, -1] = np.nan  # Force use of our own algorithm.

        variance_0 = nanops.nanvar(samples, axis=1, skipna=True, ddof=0).mean()
        variance_1 = nanops.nanvar(samples, axis=1, skipna=True, ddof=1).mean()
        variance_2 = nanops.nanvar(samples, axis=1, skipna=True, ddof=2).mean()

        # The unbiased estimate.
        var = 1.0 / 12
        tm.assert_almost_equal(variance_1, var, rtol=1e-2)

        # The underestimated variance.
        tm.assert_almost_equal(variance_0, (n - 1.0) / n * var, rtol=1e-2)

        # The overestimated variance.
        tm.assert_almost_equal(variance_2, (n - 1.0) / (n - 2.0) * var, rtol=1e-2)

    @pytest.mark.parametrize("axis", range(2))
    @pytest.mark.parametrize("ddof", range(3))
    def test_ground_truth(self, axis, ddof):
        # Test against values that were precomputed with Numpy.
        samples = np.empty((4, 4))
        samples[:3, :3] = np.array(
            [
                [0.97303362, 0.21869576, 0.55560287],
                [0.72980153, 0.03109364, 0.99155171],
                [0.09317602, 0.60078248, 0.15871292],
            ]
        )
        samples[3] = samples[:, 3] = np.nan

        # Actual variances along axis=0, 1 for ddof=0, 1, 2
        variance = np.array(
            [
                [
                    [0.13762259, 0.05619224, 0.11568816],
                    [0.20643388, 0.08428837, 0.17353224],
                    [0.41286776, 0.16857673, 0.34706449],
                ],
                [
                    [0.09519783, 0.16435395, 0.05082054],
                    [0.14279674, 0.24653093, 0.07623082],
                    [0.28559348, 0.49306186, 0.15246163],
                ],
            ]
        )

        # Test nanvar.
        var = nanops.nanvar(samples, skipna=True, axis=axis, ddof=ddof)
        tm.assert_almost_equal(var[:3], variance[axis, ddof])
        assert np.isnan(var[3])

        # Test nanstd.
        std = nanops.nanstd(samples, skipna=True, axis=axis, ddof=ddof)
        tm.assert_almost_equal(std[:3], variance[axis, ddof] ** 0.5)
        assert np.isnan(std[3])

    @pytest.mark.parametrize("ddof", range(3))
    @pytest.mark.parametrize("axis", [0, 1, None])
    @pytest.mark.parametrize("method", ["var", "std", "sem"])
    def test_complex_nanvar(self, ddof, axis, method):
        arr = self.prng.standard_normal((5, 4)) + self.prng.standard_normal((5, 4)) * 1j
        nanops_method = getattr(nanops, f"nan{method}")
        if method in {"var", "std"}:
            comparator_method = getattr(np, method)
        elif method == "sem":
            comparator_method = pytest.importorskip("scipy.stats").sem
        result = nanops_method(arr, axis=axis, ddof=ddof)
        expected = comparator_method(arr, axis=axis, ddof=ddof)
        tm.assert_almost_equal(result, expected)

    @pytest.mark.parametrize("ddof", range(3))
    @pytest.mark.parametrize("axis", [0, 1, None])
    @pytest.mark.parametrize("method", ["var", "std", "sem"])
    @pytest.mark.parametrize("skipna", [True, False])
    def test_complex_nanvar_partial_nan(self, ddof, axis, method, skipna):
        real = self.prng.standard_normal((5, 4))
        imag = self.prng.standard_normal((5, 4))

        real[0, 0] = np.nan
        imag[1, 1] = np.nan
        real[2, 2] = imag[2, 2] = np.nan

        arr = np.empty_like(real, dtype=np.complex128)
        arr.real = real
        arr.imag = imag

        nanops_method = getattr(nanops, f"nan{method}")

        if method in {"var", "std"}:
            nan_prefix = "nan" if skipna else ""
            comparator_method = getattr(np, nan_prefix + method)
        elif method == "sem":
            st_sem = pytest.importorskip("scipy.stats").sem
            nan_policy = "omit" if skipna else "propagate"
            comparator_method = partial(st_sem, nan_policy=nan_policy)

        result = nanops_method(arr, axis=axis, ddof=ddof, skipna=skipna)
        expected = comparator_method(arr, axis=axis, ddof=ddof)
        if not skipna and method == "sem":
            # scipy returns a complex number,
            # the correct part is in the real component :-/
            expected = expected.real
        tm.assert_almost_equal(result, expected)

    @pytest.mark.parametrize("ddof", range(3))
    def test_nanstd_roundoff(self, ddof):
        # Regression test for GH 10242 (test data taken from GH 10489). Ensure
        # that variance is stable.
        data = pd.Series(766897346 * np.ones(10))
        result = data.std(ddof=ddof)
        assert result == 0.0

    @property
    def prng(self):
        return np.random.default_rng(2)


class TestNanskewFixedValues:
    # xref GH 11974
    # Test data + skewness value (computed with scipy.stats.skew)
    @pytest.fixture
    def samples(self):
        return np.sin(np.linspace(0, 1, 200))

    @pytest.fixture
    def actual_skew(self):
        return -0.1875895205961754

    @pytest.mark.parametrize("val", [3075.2, 3075.3, 3075.5])
    def test_constant_series(self, val):
        # xref GH 11974, 62864
        data = val * np.ones(300)
        skew = nanops.nanskew(data)
        assert np.isnan(skew)

    def test_all_finite(self):
        alpha, beta = 0.3, 0.1
        left_tailed = self.prng.beta(alpha, beta, size=100)
        assert nanops.nanskew(left_tailed) < 0

        alpha, beta = 0.1, 0.3
        right_tailed = self.prng.beta(alpha, beta, size=100)
        assert nanops.nanskew(right_tailed) > 0

    def test_ground_truth(self, samples, actual_skew):
        skew = nanops.nanskew(samples)
        tm.assert_almost_equal(skew, actual_skew)

    def test_axis(self, samples, actual_skew):
        samples = np.vstack([samples, np.nan * np.ones(len(samples))])
        skew = nanops.nanskew(samples, axis=1)
        tm.assert_almost_equal(skew, np.array([actual_skew, np.nan]))

    def test_nans(self, samples):
        samples = np.hstack([samples, np.nan])
        skew = nanops.nanskew(samples, skipna=False)
        assert np.isnan(skew)

    def test_nans_skipna(self, samples, actual_skew):
        samples = np.hstack([samples, np.nan])
        skew = nanops.nanskew(samples, skipna=True)
        tm.assert_almost_equal(skew, actual_skew)

    @pytest.mark.parametrize(
        "initial_data, nobs",
        [
            ([-2.05191341e-05, -4.10391103e-05], 27),
            ([-2.05191341e-10, -4.10391103e-10], 27),
            ([-2.05191341e-05, -4.10391103e-05], 10_000),
            ([-2.05191341e-10, -4.10391103e-10], 10_000),
        ],
    )
    def test_low_variance(self, initial_data, nobs):
        st = pytest.importorskip("scipy.stats")
        data = np.zeros((nobs,), dtype=np.float64)
        data[: len(initial_data)] = initial_data
        skew = nanops.nanskew(data)
        expected = st.skew(data, bias=False)
        tm.assert_almost_equal(skew, expected)

    @property
    def prng(self):
        return np.random.default_rng(2)


class TestNankurtFixedValues:
    # xref GH 11974
    # Test data + kurtosis value (computed with scipy.stats.kurtosis)
    @pytest.fixture
    def samples(self):
        return np.sin(np.linspace(0, 1, 200))

    @pytest.fixture
    def actual_kurt(self):
        return -1.2058303433799713

    @pytest.mark.parametrize("val", [3075.2, 3075.3, 3075.5])
    def test_constant_series(self, val):
        # xref GH 11974, 62864
        data = val * np.ones(300)
        kurt = nanops.nankurt(data)
        tm.assert_equal(kurt, np.nan)

    def test_all_finite(self):
        alpha, beta = 0.3, 0.1
        left_tailed = self.prng.beta(alpha, beta, size=100)
        assert nanops.nankurt(left_tailed) < 2

        alpha, beta = 0.1, 0.3
        right_tailed = self.prng.beta(alpha, beta, size=100)
        assert nanops.nankurt(right_tailed) < 0

    def test_ground_truth(self, samples, actual_kurt):
        kurt = nanops.nankurt(samples)
        tm.assert_almost_equal(kurt, actual_kurt)

    def test_axis(self, samples, actual_kurt):
        samples = np.vstack([samples, np.nan * np.ones(len(samples))])
        kurt = nanops.nankurt(samples, axis=1)
        tm.assert_almost_equal(kurt, np.array([actual_kurt, np.nan]))

    def test_nans(self, samples):
        samples = np.hstack([samples, np.nan])
        kurt = nanops.nankurt(samples, skipna=False)
        assert np.isnan(kurt)

    def test_nans_skipna(self, samples, actual_kurt):
        samples = np.hstack([samples, np.nan])
        kurt = nanops.nankurt(samples, skipna=True)
        tm.assert_almost_equal(kurt, actual_kurt)

    @pytest.mark.parametrize(
        "initial_data, nobs",
        [
            ([-2.05191341e-05, -4.10391103e-05], 27),
            ([-2.05191341e-10, -4.10391103e-10], 27),
            ([-2.05191341e-05, -4.10391103e-05], 10_000),
            ([-2.05191341e-10, -4.10391103e-10], 10_000),
        ],
    )
    def test_low_variance(self, initial_data, nobs):
        # GH#57972
        st = pytest.importorskip("scipy.stats")
        data = np.zeros((nobs,), dtype=np.float64)
        data[: len(initial_data)] = initial_data
        kurt = nanops.nankurt(data)
        expected = st.kurtosis(data, bias=False)
        tm.assert_almost_equal(kurt, expected)

    @property
    def prng(self):
        return np.random.default_rng(2)


class TestDatetime64NaNOps:
    # Enabling mean changes the behavior of DataFrame.mean
    # See https://github.com/pandas-dev/pandas/issues/24752
    def test_nanmean(self, unit):
        dti = pd.date_range("2016-01-01", periods=3).as_unit(unit)
        expected = dti[1]

        for obj in [dti, dti._data]:
            result = nanops.nanmean(obj)
            assert result == expected

        dti2 = dti.insert(1, pd.NaT)

        for obj in [dti2, dti2._data]:
            result = nanops.nanmean(obj)
            assert result == expected

    @pytest.mark.parametrize("constructor", ["M8", "m8"])
    def test_nanmean_skipna_false(self, constructor, unit):
        dtype = f"{constructor}[{unit}]"
        arr = np.arange(12).astype(np.int64).view(dtype).reshape(4, 3)

        arr[-1, -1] = "NaT"

        result = nanops.nanmean(arr, skipna=False)
        assert np.isnat(result)
        assert result.dtype == dtype

        result = nanops.nanmean(arr, axis=0, skipna=False)
        expected = np.array([4, 5, "NaT"], dtype=arr.dtype)
        tm.assert_numpy_array_equal(result, expected)

        result = nanops.nanmean(arr, axis=1, skipna=False)
        expected = np.array([arr[0, 1], arr[1, 1], arr[2, 1], arr[-1, -1]])
        tm.assert_numpy_array_equal(result, expected)


def test_use_bottleneck():
    if nanops._BOTTLENECK_INSTALLED:
        with pd.option_context("use_bottleneck", True):
            assert pd.get_option("use_bottleneck")

        with pd.option_context("use_bottleneck", False):
            assert not pd.get_option("use_bottleneck")


@pytest.mark.parametrize(
    "numpy_op, expected",
    [
        (np.sum, 10),
        (np.nansum, 10),
        (np.mean, 2.5),
        (np.nanmean, 2.5),
        (np.median, 2.5),
        (np.nanmedian, 2.5),
        (np.min, 1),
        (np.max, 4),
        (np.nanmin, 1),
        (np.nanmax, 4),
    ],
)
def test_numpy_ops(numpy_op, expected):
    # GH8383
    result = numpy_op(pd.Series([1, 2, 3, 4]))
    assert result == expected


def test_nanops_independent_of_mask_param(nanops_univariate_methods):
    # GH22764
    operation = getattr(nanops, nanops_univariate_methods)
    ser = pd.Series([1, 2, np.nan, 3, np.nan, 4])
    mask = ser.isna()
    median_expected = operation(ser._values)
    median_result = operation(ser._values, mask=mask._values)
    assert median_expected == median_result


@pytest.mark.parametrize(
    "nanops_operation",
    [
        "nansum",
        "nanmean",
        "nanstd",
        "nanvar",
        "nansem",
        "nanmax",
        "nanmin",
        "nanskew",
        "nankurt",
        "nanprod",
    ],
)
@pytest.mark.parametrize("axis", [None, 0, 1])
def test_nanops_reductions_dont_skip_nan_with_mask(nanops_operation, skipna, axis):
    if axis is None:
        expected = np.nan
    else:
        expected = np.array([np.nan, np.nan, np.nan, np.nan, np.nan])
    values = np.array(
        [
            [np.nan, 1.0, 2.0, 3.0, 4.0],
            [0.0, np.nan, 2.0, 3.0, 4.0],
            [0.0, 1.0, np.nan, 3.0, 4.0],
            [0.0, 1.0, 2.0, np.nan, 4.0],
            [0.0, 1.0, 2.0, 3.0, np.nan],
        ]
    )
    mask = np.array(
        [
            [False, True, False, False, False],
            [False, False, True, False, False],
            [False, False, False, True, False],
            [False, False, False, False, True],
            [True, False, False, False, False],
        ]
    )
    operation = getattr(nanops, nanops_operation)
    result = operation(values, mask=mask, skipna=skipna, axis=axis)
    tm.assert_equal(result, expected)


@pytest.mark.parametrize("axis", [0, 1])
@pytest.mark.parametrize("nanops_operation", ["nanvar", "nanstd", "nansem"])
def test_partial_mask_no_skipna_is_per_slice(nanops_operation, axis):
    # GH#65373 masked entries propagate NaN only into the slices containing them
    values = np.arange(25, dtype=np.float64).reshape(5, 5)
    mask = np.zeros((5, 5), dtype=bool)
    mask[0, 0] = True

    result = getattr(nanops, nanops_operation)(
        values, mask=mask, skipna=False, axis=axis
    )
    expected = nanops.nanskew(values, mask=mask, skipna=False, axis=axis)
    tm.assert_numpy_array_equal(np.isnan(result), np.isnan(expected))
    assert np.isnan(result[0])
    assert not np.isnan(result[1:]).any()


@pytest.mark.parametrize("axis", [None, 0])
@pytest.mark.parametrize("dtype", ["f8", "f4", "i8", "u8", "bool", "c16", "O"])
@pytest.mark.parametrize("nanops_operation", ["nanvar", "nanstd", "nansem"])
def test_masked_non_nan_value_no_skipna_propagates(nanops_operation, dtype, axis):
    # GH#65373 the entry under an explicit mask is a fill value; skipna=False
    #  propagates NaN, and only into the slice holding it
    values = np.array([[1, 1], [5, 2], [3, 0]], dtype=dtype)
    mask = np.array([[False, False], [True, False], [False, False]])

    operation = getattr(nanops, nanops_operation)
    result = operation(values, mask=mask, skipna=False, axis=axis)
    if axis is None:
        assert np.isnan(result)
    else:
        assert np.isnan(result[0])
        assert not np.isnan(result[1])


@pytest.mark.parametrize("axis", [None, 0])
@pytest.mark.parametrize("dtype", ["f8", "f4", "i8", "u8", "bool", "c16", "O"])
@pytest.mark.parametrize("nanops_operation", ["nanvar", "nanstd", "nansem"])
def test_masked_non_nan_value_skipna_is_excluded(nanops_operation, dtype, axis):
    # GH#65373 with skipna=True the masked entry drops out of both the numerator
    #  and the denominator
    values = np.array([[1, 1], [5, 2], [3, 0]], dtype=dtype)
    mask = np.array([[False, False], [True, True], [False, False]])

    result = getattr(nanops, nanops_operation)(
        values, mask=mask, skipna=True, axis=axis
    )
    expected = getattr(nanops, nanops_operation)(values[[0, 2]], skipna=True, axis=axis)
    tm.assert_almost_equal(result, expected)


@pytest.mark.parametrize("min_count", [-1, 0])
def test_check_below_min_count_negative_or_zero_min_count(min_count):
    # GH35227
    result = nanops.check_below_min_count((21, 37), None, min_count)
    expected_result = False
    assert result == expected_result


@pytest.mark.parametrize(
    "mask", [None, np.array([False, False, True]), np.array([True] + 9 * [False])]
)
@pytest.mark.parametrize("min_count, expected_result", [(1, False), (101, True)])
def test_check_below_min_count_positive_min_count(mask, min_count, expected_result):
    # GH35227
    shape = (10, 10)
    result = nanops.check_below_min_count(shape, mask, min_count)
    assert result == expected_result


@td.skip_if_windows
@td.skip_if_32bit
@pytest.mark.parametrize("min_count, expected_result", [(1, False), (2812191852, True)])
def test_check_below_min_count_large_shape(min_count, expected_result):
    # GH35227 large shape used to show that the issue is fixed
    shape = (2244367, 1253)
    result = nanops.check_below_min_count(shape, mask=None, min_count=min_count)
    assert result == expected_result


@pytest.mark.parametrize("func", ["nanmean", "nansum"])
def test_check_bottleneck_disallow(any_real_numpy_dtype, func):
    # GH 42878 bottleneck sometimes produces unreliable results for mean and sum
    assert not nanops._bn_ok_dtype(np.dtype(any_real_numpy_dtype).type, func)


def test_nanmean_float16_overflow(disable_bottleneck):
    # GH#43929 float16 sum overflows easily; upcast to float64 like numpy does
    ser = pd.Series([60000.0, 60000.0], dtype=np.float16)
    result = ser.mean()
    assert result == 60000.0

    result = ser.sum()
    assert result == 120000.0


@pytest.mark.parametrize("use_bottleneck", [True, False])
@pytest.mark.parametrize("method", ["var", "std", "sem"])
@pytest.mark.parametrize(
    "values",
    [
        # the variance overflows float16 even though the data does not
        [11111, 22222, 3333],
        # the count overflows float16
        np.arange(70_000) % 7,
    ],
)
def test_nanvar_family_float16_overflow(use_bottleneck, method, values):
    # GH#41277
    ser = pd.Series(values, dtype=np.float16)
    expected = getattr(ser.astype(np.float64), method)()
    with pd.option_context("compute.use_bottleneck", use_bottleneck):
        result = getattr(ser, method)()
        result_2d = getattr(ser.to_frame().T, method)(axis=1).iloc[0]
    tm.assert_almost_equal(result, expected)
    tm.assert_almost_equal(result_2d, expected)


@pytest.mark.parametrize("use_bottleneck", [True, False])
@pytest.mark.parametrize("method", ["var", "std", "sem"])
def test_nanvar_family_float32_precision(use_bottleneck, method):
    # GH#70945 Ensure correctness of result regardless of compute.use_bottleneck
    rng = np.random.default_rng(2)
    values = (rng.standard_normal(1_000_000) * 3 + 1000).astype(np.float32)
    df = pd.DataFrame({"a": values})
    expected = getattr(df.astype(np.float64), method)().astype(np.float32)
    with pd.option_context("compute.use_bottleneck", use_bottleneck):
        result = getattr(df, method)()
    tm.assert_series_equal(result, expected, rtol=1e-4)


@pytest.mark.parametrize("with_nan", [True, False])
@pytest.mark.parametrize(
    "values",
    [
        # the count is inexact in float16
        np.ones(2049),
        # the count overflows float16
        np.arange(70_000) % 7,
    ],
)
def test_nanmean_float16_count(with_nan, values):
    # GH#43929 the count must be upcast along with the sum
    expected = values.mean()
    if with_nan:
        values = np.append(values, np.nan)
    ser = pd.Series(values, dtype=np.float16)
    assert ser.mean() == expected
    assert ser.to_frame().T.mean(axis=1).iloc[0] == expected


@pytest.mark.parametrize("val", [2**55, -(2**55), 20150515061816532])
def test_nanmean_overflow(disable_bottleneck, val, using_python_scalars):
    # GH 10155
    # In the previous implementation mean can overflow for int dtypes, it
    # is now consistent with numpy

    ser = pd.Series(val, index=range(500), dtype=np.int64)
    result = ser.mean()
    assert result == val
    if using_python_scalars:
        assert type(result) == float
    else:
        np_result = ser.values.mean()
        assert result == np_result
        assert result.dtype == np.float64


@pytest.mark.parametrize(
    "dtype",
    [
        np.int16,
        np.int32,
        np.int64,
        np.float32,
        np.float64,
        getattr(np, "float128", None),
    ],
)
@pytest.mark.parametrize("method", ["mean", "std", "var", "skew", "kurt", "min", "max"])
def test_returned_dtype(disable_bottleneck, dtype, method, using_python_scalars):
    if dtype is None:
        pytest.skip("np.float128 not available")

    ser = pd.Series(range(10), dtype=dtype)
    result = getattr(ser, method)()
    if using_python_scalars:
        if is_integer_dtype(dtype) and method in ["min", "max"]:
            assert isinstance(result, int)
        else:
            assert type(result) == float
    elif is_integer_dtype(dtype) and method not in ["min", "max"]:
        assert result.dtype == np.float64
    else:
        assert result.dtype == dtype


@pytest.mark.parametrize("na_pos", [0, 3])
def test_nanargminmax_uint64_with_mask(na_pos):
    # GH#64478 the +/-inf fill for masked uint64 values must stay uint64;
    # an int64 fill promotes uint64/int64 to float64 and loses precision above
    # 2**53, and i8max cannot bracket uint64 values above 2**63.
    values = np.array([2**63 + 1, 2**63 + 2, 2**63 + 3, 0], dtype=np.uint64)
    mask = np.zeros(4, dtype=bool)
    mask[na_pos] = True
    valid = np.flatnonzero(~mask)

    argmax = nanops.nanargmax(values, mask=mask)
    argmin = nanops.nanargmin(values, mask=mask)
    assert argmax == valid[values[valid].argmax()]
    assert argmin == valid[values[valid].argmin()]

    assert nanops.nanmax(values, mask=mask) == values[valid].max()
    assert nanops.nanmin(values, mask=mask) == values[valid].min()


def test_idxminmax_uint64_with_na():
    # GH#64478 idxmax/idxmin on a nullable UInt64 column with values above 2**53
    values = pd.array([2**63 + 1, 2**63 + 2, 2**63 + 3, pd.NA], dtype="UInt64")
    df = pd.DataFrame({"a": values})
    assert df.idxmax().tolist() == [2]
    assert df.idxmin().tolist() == [0]


@pytest.mark.parametrize("tie_value", [0, 2**64 - 1])
def test_nanargminmax_uint64_na_tie(tie_value):
    # GH#64478 the NA fill values equal the dtype extremes; when every
    # unmasked value ties with the fill, the NA position must not win
    values = np.full(3, tie_value, dtype=np.uint64)
    mask = np.array([True, False, False])
    assert nanops.nanargmax(values, mask=mask) == 1
    assert nanops.nanargmin(values, mask=mask) == 1


def test_nanargminmax_int64_na_tie():
    # GH#64478 same tie at the signed extremes
    mask = np.array([True, False, False])
    int64_info = np.iinfo(np.int64)
    values = np.full(3, int64_info.min, dtype=np.int64)
    assert nanops.nanargmax(values, mask=mask) == 1
    values = np.full(3, int64_info.max, dtype=np.int64)
    assert nanops.nanargmin(values, mask=mask) == 1


def test_nanargminmax_float_inf_tie():
    # GH#64478 NaN filled with -inf/+inf ties real infinities
    assert nanops.nanargmax(np.array([np.nan, -np.inf, -np.inf])) == 1
    assert nanops.nanargmin(np.array([np.nan, np.inf, np.inf])) == 1


def test_idxminmax_uint64_all_zero_with_na():
    # GH#64478 all-zero UInt64 column with a leading NA: idxmax must not
    # return the NA row
    df = pd.DataFrame({"a": pd.array([pd.NA, 0, 0], dtype="UInt64")})
    assert df.idxmax().tolist() == [1]
    assert df.idxmin().tolist() == [1]


def test_idxminmax_float_inf_tie():
    # GH#64478 2-D path: NaN filled with -inf/+inf ties real infinities
    df = pd.DataFrame({"a": [np.nan, -np.inf, -np.inf], "b": [1.0, 3.0, 2.0]})
    assert df.idxmax().tolist() == [1, 1]
    assert df.idxmin().tolist() == [1, 0]
    assert df["a"].idxmax() == 1
    assert df["a"].idxmin() == 1


def test_idxminmax_boolean_with_na():
    # GH#71833 the NA fill must not be cast to True ahead of a real True
    df = pd.DataFrame(
        {
            "a": pd.array([False, pd.NA, True], dtype="boolean"),
            "b": pd.array([pd.NA, True, False], dtype="boolean"),
        }
    )
    assert df.idxmax().tolist() == [2, 1]
    assert df.idxmin().tolist() == [0, 2]


def test_nanminmax_bool_with_mask():
    # GH#71833 a masked first slot must not win under either fill
    mask = np.array([True, False, False])
    assert nanops.nanargmax(np.array([True, False, True]), mask=mask) == 2
    assert not nanops.nanmax(np.array([True, False, False]), mask=mask)
    assert nanops.nanargmin(np.array([False, True, False]), mask=mask) == 2
    assert nanops.nanmin(np.array([False, True, True]), mask=mask)


def _copy_array_with_layout(arr, layout):
    if layout == "strided":
        base = np.zeros((arr.shape[0], arr.shape[1] * 2), dtype=arr.dtype)
        base[:, ::2] = arr
        return base[:, ::2]

    return arr.copy(order=layout)


@pytest.mark.parametrize("axis", [0, 1, None])
@pytest.mark.parametrize("arr_layout", ["C", "F", "strided"])
@pytest.mark.parametrize("mask_layout", ["C", "F", "strided"])
def test_mask_memory_layout_mismatch(
    disable_bottleneck, nanops_univariate_methods, axis, arr_layout, mask_layout
):
    func = getattr(nanops, nanops_univariate_methods)

    rng = np.random.default_rng(2)
    base_arr = rng.random((6, 5))
    base_arr[0, 1] = np.nan
    base_mask = np.isnan(base_arr)

    arr = _copy_array_with_layout(base_arr, arr_layout)
    mask = _copy_array_with_layout(base_mask, mask_layout)

    expected = func(base_arr, axis=axis, mask=base_mask)
    result = func(arr, axis=axis, mask=mask)

    tm.assert_almost_equal(result, expected)


class TestNanopsEmptyInput:
    # GH#18976 - each nanops function should handle empty inputs on its own.

    FUNCS_NAN_FOR_EMPTY = [
        nanops.nanmean,
        nanops.nanmedian,
        nanops.nanvar,
        nanops.nanstd,
        nanops.nansem,
        nanops.nanmin,
        nanops.nanmax,
        nanops.nanskew,
        nanops.nankurt,
    ]
    EMPTY_DTYPES = ["f8", "M8[ns]", "m8[ns]"]

    @pytest.fixture(params=[True, False], name="bottleneck_context")
    def _bottleneck_context(self, request, monkeypatch):
        """Test with and without Bottleneck to catch regressions."""
        with monkeypatch.context() as m:
            m.setattr(nanops, "_USE_BOTTLENECK", request.param)
            yield

    @pytest.mark.parametrize("func", FUNCS_NAN_FOR_EMPTY)
    @pytest.mark.parametrize("dtype", EMPTY_DTYPES)
    def test_empty_1d_returns_na(self, func, dtype, bottleneck_context):
        arr = np.array([], dtype=dtype)
        if dtype in ["M8[ns]", "m8[ns]"] and func.__name__ in [
            "nanvar",
            "nansem",
            "nanskew",
            "nankurt",
        ]:
            op_name = func.__name__.replace("nan", "")
            msg = REDUCTION_MESSAGE.format(dtype=arr.dtype, name=op_name)
            with pytest.raises(TypeError, match=re.escape(msg)):
                func(arr)
            return

        result = func(arr)
        assert pd.isna(result)

    @pytest.mark.parametrize("func", FUNCS_NAN_FOR_EMPTY)
    @pytest.mark.parametrize("dtype", EMPTY_DTYPES)
    @pytest.mark.parametrize("axis", [0, 1, None])
    def test_empty_2d_returns_na(self, func, dtype, axis, bottleneck_context):
        shape = (0, 3) if axis == 0 else ((3, 0) if axis == 1 else (0, 3))
        arr = np.empty(shape, dtype=dtype)

        if dtype in ["M8[ns]", "m8[ns]"] and func.__name__ in [
            "nanvar",
            "nansem",
            "nanskew",
            "nankurt",
        ]:
            op_name = func.__name__.replace("nan", "")
            msg = REDUCTION_MESSAGE.format(dtype=arr.dtype, name=op_name)
            with pytest.raises(TypeError, match=re.escape(msg)):
                func(arr, axis=axis)
            return

        result = func(arr, axis=axis)

        if axis is not None:
            assert result.shape == (3,)
            assert pd.isna(result).all()
        else:
            assert pd.isna(result)

    @pytest.mark.parametrize(
        "func", [nanops.nanmean, nanops.nanvar, nanops.nanstd, nanops.nansem]
    )
    @pytest.mark.parametrize("dtype", ["c8", "c16"])
    @pytest.mark.parametrize("axis", [0, 1, None])
    def test_empty_complex_no_warning(self, func, dtype, axis, bottleneck_context):
        # GH#72552
        arr_1d = np.array([], dtype=dtype)
        with tm.assert_produces_warning(None):
            res_1d = func(arr_1d)
        assert pd.isna(res_1d)

        shape = (0, 3) if axis in (0, None) else (3, 0)
        arr_2d = np.empty(shape, dtype=dtype)
        with tm.assert_produces_warning(None):
            res_2d = func(arr_2d, axis=axis)
        if axis is not None:
            assert res_2d.shape == (3,)
            assert res_2d.dtype == np.dtype("float64")
            assert pd.isna(res_2d).all()
        else:
            assert pd.isna(res_2d)


@pytest.mark.parametrize("unit", ["s", "ms", "us", "ns"])
def test_nanstd_empty_datetime64_returns_timedelta(unit):
    # GH#18976 std of datetimes is a timedelta, empty input included
    dtype = f"M8[{unit}]"
    result = nanops.nanstd(np.array([], dtype=dtype))
    assert result.dtype == np.dtype(f"m8[{unit}]")
    assert pd.isna(result)

    result = nanops.nanstd(np.empty((0, 3), dtype=dtype), axis=0)
    assert result.dtype == np.dtype(f"m8[{unit}]")
    assert pd.isna(result).all()
