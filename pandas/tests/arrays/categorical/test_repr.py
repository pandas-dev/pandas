import numpy as np

import pandas as pd


class TestCategoricalReprWithFactor:
    def test_print(self, using_infer_string):
        factor = pd.Categorical(["a", "b", "b", "a", "a", "c", "c", "c"], ordered=True)
        dtype = "str" if using_infer_string else "object"
        expected = [
            "['a', 'b', 'b', 'a', 'a', 'c', 'c', 'c']",
            f"Categories (3, {dtype}): ['a' < 'b' < 'c']",
        ]
        expected = "\n".join(expected)
        actual = repr(factor)
        assert actual == expected


class TestCategoricalRepr:
    def test_big_print(self):
        codes = np.array([0, 1, 2, 0, 1, 2] * 100)
        dtype = pd.CategoricalDtype(categories=pd.Index(["a", "b", "c"], dtype=object))
        factor = pd.Categorical.from_codes(codes, dtype=dtype)
        expected = [
            "['a', 'b', 'c', 'a', 'b', ..., 'b', 'c', 'a', 'b', 'c']",
            "Length: 600",
            "Categories (3, object): ['a', 'b', 'c']",
        ]
        expected = "\n".join(expected)

        actual = repr(factor)

        assert actual == expected

    def test_empty_print(self):
        factor = pd.Categorical([], pd.Index(["a", "b", "c"], dtype=object))
        expected = "[], Categories (3, object): ['a', 'b', 'c']"
        actual = repr(factor)
        assert actual == expected

        assert expected == actual
        factor = pd.Categorical(
            [], pd.Index(["a", "b", "c"], dtype=object), ordered=True
        )
        expected = "[], Categories (3, object): ['a' < 'b' < 'c']"
        actual = repr(factor)
        assert expected == actual

        factor = pd.Categorical([], [])
        expected = "[], Categories (0, object): []"
        assert expected == repr(factor)

    def test_print_none_width(self):
        # GH10087
        a = pd.Series(pd.Categorical([1, 2, 3, 4]))
        exp = (
            "0    1\n1    2\n2    3\n3    4\n"
            "dtype: category\nCategories (4, int64): [1, 2, 3, 4]"
        )

        with pd.option_context("display.width", None):
            assert exp == repr(a)

    def test_values_repr_respects_display_width(self):
        # GH#12066 - values line should respect display.width
        cat = pd.Categorical(pd.date_range("2013-01-01 09:00", periods=10))
        with pd.option_context("display.width", 80):
            result = repr(cat)
            # Values lines are everything before the "Categories" footer
            values_lines = result.split("Categories")[0].rstrip("\n").split("\n")
            for line in values_lines:
                # allow 1 char over for trailing comma before line break
                assert len(line) <= 81

    def test_unicode_print(self, using_infer_string):
        c = pd.Categorical(["aaaaa", "bb", "cccc"] * 20)
        expected = """\
['aaaaa', 'bb', 'cccc', 'aaaaa', 'bb', ..., 'bb', 'cccc', 'aaaaa', 'bb', 'cccc']
Length: 60
Categories (3, object): ['aaaaa', 'bb', 'cccc']"""

        if using_infer_string:
            expected = expected.replace("object", "str")

        assert repr(c) == expected

        c = pd.Categorical(["ああああ", "いいいいい", "ううううううう"] * 20)
        expected = (
            "['ああああ', 'いいいいい', 'ううううううう', 'ああああ', 'いいいいい', "
            "..., 'いいいいい', 'ううううううう', 'ああああ',\n"
            " 'いいいいい', 'ううううううう']\n"
            "Length: 60\n"
            "Categories (3, object): ['ああああ', 'いいいいい', 'ううううううう']"
        )

        if using_infer_string:
            expected = expected.replace("object", "str")

        assert repr(c) == expected

        # unicode option should not affect to Categorical, as it doesn't care
        # the repr width
        with pd.option_context("display.unicode.east_asian_width", True):
            c = pd.Categorical(["ああああ", "いいいいい", "ううううううう"] * 20)
            expected = (
                "['ああああ', 'いいいいい', 'ううううううう', 'ああああ', 'いいいいい', "  # noqa: E501
                "..., 'いいいいい', 'ううううううう', 'ああああ',\n"
                " 'いいいいい', 'ううううううう']\n"
                "Length: 60\n"
                "Categories (3, object): ['ああああ', 'いいいいい', 'ううううううう']"
            )

        if using_infer_string:
            expected = expected.replace("object", "str")

        assert repr(c) == expected

    def test_categorical_repr(self):
        c = pd.Categorical([1, 2, 3])
        exp = """[1, 2, 3]
Categories (3, int64): [1, 2, 3]"""

        assert repr(c) == exp

        c = pd.Categorical([1, 2, 3, 1, 2, 3], categories=[1, 2, 3])
        exp = """[1, 2, 3, 1, 2, 3]
Categories (3, int64): [1, 2, 3]"""

        assert repr(c) == exp

        c = pd.Categorical([1, 2, 3, 4, 5] * 10)
        exp = """[1, 2, 3, 4, 5, ..., 1, 2, 3, 4, 5]
Length: 50
Categories (5, int64): [1, 2, 3, 4, 5]"""

        assert repr(c) == exp

        c = pd.Categorical(np.arange(20, dtype=np.int64))
        exp = """[0, 1, 2, 3, 4, ..., 15, 16, 17, 18, 19]
Length: 20
Categories (20, int64): [0, 1, 2, 3, ..., 16, 17, 18, 19]"""

        assert repr(c) == exp

    def test_categorical_repr_ordered(self):
        c = pd.Categorical([1, 2, 3], ordered=True)
        exp = """[1, 2, 3]
Categories (3, int64): [1 < 2 < 3]"""

        assert repr(c) == exp

        c = pd.Categorical([1, 2, 3, 1, 2, 3], categories=[1, 2, 3], ordered=True)
        exp = """[1, 2, 3, 1, 2, 3]
Categories (3, int64): [1 < 2 < 3]"""

        assert repr(c) == exp

        c = pd.Categorical([1, 2, 3, 4, 5] * 10, ordered=True)
        exp = """[1, 2, 3, 4, 5, ..., 1, 2, 3, 4, 5]
Length: 50
Categories (5, int64): [1 < 2 < 3 < 4 < 5]"""

        assert repr(c) == exp

        c = pd.Categorical(np.arange(20, dtype=np.int64), ordered=True)
        exp = """[0, 1, 2, 3, 4, ..., 15, 16, 17, 18, 19]
Length: 20
Categories (20, int64): [0 < 1 < 2 < 3 ... 16 < 17 < 18 < 19]"""

        assert repr(c) == exp

    def test_categorical_repr_datetime(self):
        idx = pd.date_range("2011-01-01 09:00", freq="h", periods=5, unit="ns")
        c = pd.Categorical(idx)

        exp = (
            "[2011-01-01 09:00:00, 2011-01-01 10:00:00, 2011-01-01 11:00:00,\n"
            " 2011-01-01 12:00:00, 2011-01-01 13:00:00]\n"
            "Categories (5, datetime64[ns]): [2011-01-01 09:00:00, "
            "2011-01-01 10:00:00,\n"
            "                                 2011-01-01 11:00:00, "
            "2011-01-01 12:00:00,\n"
            "                                 2011-01-01 13:00:00]"
        )
        assert repr(c) == exp

        c = pd.Categorical(idx.append(idx), categories=idx)
        exp = (
            "[2011-01-01 09:00:00, 2011-01-01 10:00:00, 2011-01-01 11:00:00,\n"
            " 2011-01-01 12:00:00, 2011-01-01 13:00:00, 2011-01-01 09:00:00,\n"
            " 2011-01-01 10:00:00, 2011-01-01 11:00:00, 2011-01-01 12:00:00,\n"
            " 2011-01-01 13:00:00]\n"
            "Categories (5, datetime64[ns]): [2011-01-01 09:00:00, "
            "2011-01-01 10:00:00,\n"
            "                                 2011-01-01 11:00:00, "
            "2011-01-01 12:00:00,\n"
            "                                 2011-01-01 13:00:00]"
        )

        assert repr(c) == exp

        idx = pd.date_range(
            "2011-01-01 09:00", freq="h", periods=5, tz="America/New_York", unit="ns"
        )
        c = pd.Categorical(idx)
        exp = (
            "[2011-01-01 09:00:00-05:00, 2011-01-01 10:00:00-05:00, "
            "2011-01-01 11:00:00-05:00,\n"
            " 2011-01-01 12:00:00-05:00, 2011-01-01 13:00:00-05:00]\n"
            "Categories (5, datetime64[ns, America/New_York]): "
            "[2011-01-01 09:00:00-05:00,\n"
            "                                                   "
            "2011-01-01 10:00:00-05:00,\n"
            "                                                   "
            "2011-01-01 11:00:00-05:00,\n"
            "                                                   "
            "2011-01-01 12:00:00-05:00,\n"
            "                                                   "
            "2011-01-01 13:00:00-05:00]"
        )

        assert repr(c) == exp

        c = pd.Categorical(idx.append(idx), categories=idx)
        exp = (
            "[2011-01-01 09:00:00-05:00, 2011-01-01 10:00:00-05:00, "
            "2011-01-01 11:00:00-05:00,\n"
            " 2011-01-01 12:00:00-05:00, 2011-01-01 13:00:00-05:00, "
            "2011-01-01 09:00:00-05:00,\n"
            " 2011-01-01 10:00:00-05:00, 2011-01-01 11:00:00-05:00, "
            "2011-01-01 12:00:00-05:00,\n"
            " 2011-01-01 13:00:00-05:00]\n"
            "Categories (5, datetime64[ns, America/New_York]): "
            "[2011-01-01 09:00:00-05:00,\n"
            "                                                   "
            "2011-01-01 10:00:00-05:00,\n"
            "                                                   "
            "2011-01-01 11:00:00-05:00,\n"
            "                                                   "
            "2011-01-01 12:00:00-05:00,\n"
            "                                                   "
            "2011-01-01 13:00:00-05:00]"
        )

        assert repr(c) == exp

    def test_categorical_repr_datetime_ordered(self):
        idx = pd.date_range("2011-01-01 09:00", freq="h", periods=5, unit="ns")
        c = pd.Categorical(idx, ordered=True)
        exp = (
            "[2011-01-01 09:00:00, 2011-01-01 10:00:00, 2011-01-01 11:00:00,\n"
            " 2011-01-01 12:00:00, 2011-01-01 13:00:00]\n"
            "Categories (5, datetime64[ns]): "
            "[2011-01-01 09:00:00 < 2011-01-01 10:00:00 <\n"
            "                                 "
            "2011-01-01 11:00:00 < 2011-01-01 12:00:00 <\n"
            "                                 "
            "2011-01-01 13:00:00]"
        )

        assert repr(c) == exp

        c = pd.Categorical(idx.append(idx), categories=idx, ordered=True)
        exp = (
            "[2011-01-01 09:00:00, 2011-01-01 10:00:00, 2011-01-01 11:00:00,\n"
            " 2011-01-01 12:00:00, 2011-01-01 13:00:00, 2011-01-01 09:00:00,\n"
            " 2011-01-01 10:00:00, 2011-01-01 11:00:00, 2011-01-01 12:00:00,\n"
            " 2011-01-01 13:00:00]\n"
            "Categories (5, datetime64[ns]): "
            "[2011-01-01 09:00:00 < 2011-01-01 10:00:00 <\n"
            "                                 "
            "2011-01-01 11:00:00 < 2011-01-01 12:00:00 <\n"
            "                                 "
            "2011-01-01 13:00:00]"
        )

        assert repr(c) == exp

        idx = pd.date_range(
            "2011-01-01 09:00", freq="h", periods=5, tz="America/New_York", unit="ns"
        )
        c = pd.Categorical(idx, ordered=True)
        exp = (
            "[2011-01-01 09:00:00-05:00, 2011-01-01 10:00:00-05:00, "
            "2011-01-01 11:00:00-05:00,\n"
            " 2011-01-01 12:00:00-05:00, 2011-01-01 13:00:00-05:00]\n"
            "Categories (5, datetime64[ns, America/New_York]): "
            "[2011-01-01 09:00:00-05:00 <\n"
            "                                                   "
            "2011-01-01 10:00:00-05:00 <\n"
            "                                                   "
            "2011-01-01 11:00:00-05:00 <\n"
            "                                                   "
            "2011-01-01 12:00:00-05:00 <\n"
            "                                                   "
            "2011-01-01 13:00:00-05:00]"
        )

        assert repr(c) == exp

        c = pd.Categorical(idx.append(idx), categories=idx, ordered=True)
        exp = (
            "[2011-01-01 09:00:00-05:00, 2011-01-01 10:00:00-05:00, "
            "2011-01-01 11:00:00-05:00,\n"
            " 2011-01-01 12:00:00-05:00, 2011-01-01 13:00:00-05:00, "
            "2011-01-01 09:00:00-05:00,\n"
            " 2011-01-01 10:00:00-05:00, 2011-01-01 11:00:00-05:00, "
            "2011-01-01 12:00:00-05:00,\n"
            " 2011-01-01 13:00:00-05:00]\n"
            "Categories (5, datetime64[ns, America/New_York]): "
            "[2011-01-01 09:00:00-05:00 <\n"
            "                                                   "
            "2011-01-01 10:00:00-05:00 <\n"
            "                                                   "
            "2011-01-01 11:00:00-05:00 <\n"
            "                                                   "
            "2011-01-01 12:00:00-05:00 <\n"
            "                                                   "
            "2011-01-01 13:00:00-05:00]"
        )

        assert repr(c) == exp

    def test_categorical_repr_int_with_nan(self):
        c = pd.Categorical([1, 2, np.nan])
        c_exp = """[1, 2, NaN]\nCategories (2, int64): [1, 2]"""
        assert repr(c) == c_exp

        s = pd.Series([1, 2, np.nan], dtype="object").astype("category")
        s_exp = """0      1\n1      2\n2    NaN
dtype: category
Categories (2, int64): [1, 2]"""
        assert repr(s) == s_exp

    def test_categorical_repr_period(self):
        idx = pd.period_range("2011-01-01 09:00", freq="h", periods=5)
        c = pd.Categorical(idx)
        exp = (
            "[2011-01-01 09:00, 2011-01-01 10:00, 2011-01-01 11:00, "
            "2011-01-01 12:00,\n"
            " 2011-01-01 13:00]\n"
            "Categories (5, period[h]): [2011-01-01 09:00, "
            "2011-01-01 10:00, 2011-01-01 11:00,\n"
            "                            "
            "2011-01-01 12:00, 2011-01-01 13:00]"
        )

        assert repr(c) == exp

        c = pd.Categorical(idx.append(idx), categories=idx)
        exp = (
            "[2011-01-01 09:00, 2011-01-01 10:00, 2011-01-01 11:00, "
            "2011-01-01 12:00,\n"
            " 2011-01-01 13:00, 2011-01-01 09:00, 2011-01-01 10:00, "
            "2011-01-01 11:00,\n"
            " 2011-01-01 12:00, 2011-01-01 13:00]\n"
            "Categories (5, period[h]): [2011-01-01 09:00, "
            "2011-01-01 10:00, 2011-01-01 11:00,\n"
            "                            "
            "2011-01-01 12:00, 2011-01-01 13:00]"
        )

        assert repr(c) == exp

        idx = pd.period_range("2011-01", freq="M", periods=5)
        c = pd.Categorical(idx)
        exp = """[2011-01, 2011-02, 2011-03, 2011-04, 2011-05]
Categories (5, period[M]): [2011-01, 2011-02, 2011-03, 2011-04, 2011-05]"""

        assert repr(c) == exp

        c = pd.Categorical(idx.append(idx), categories=idx)
        exp = (
            "[2011-01, 2011-02, 2011-03, 2011-04, 2011-05, 2011-01, 2011-02, 2011-03, 2011-04,\n"  # noqa: E501
            " 2011-05]\n"
            "Categories (5, period[M]): [2011-01, 2011-02, 2011-03, 2011-04, 2011-05]"
        )

        assert repr(c) == exp

    def test_categorical_repr_period_ordered(self):
        idx = pd.period_range("2011-01-01 09:00", freq="h", periods=5)
        c = pd.Categorical(idx, ordered=True)
        exp = (
            "[2011-01-01 09:00, 2011-01-01 10:00, 2011-01-01 11:00, "
            "2011-01-01 12:00,\n"
            " 2011-01-01 13:00]\n"
            "Categories (5, period[h]): "
            "[2011-01-01 09:00 < 2011-01-01 10:00 <\n"
            "                            "
            "2011-01-01 11:00 < 2011-01-01 12:00 <\n"
            "                            "
            "2011-01-01 13:00]"
        )

        assert repr(c) == exp

        c = pd.Categorical(idx.append(idx), categories=idx, ordered=True)
        exp = (
            "[2011-01-01 09:00, 2011-01-01 10:00, 2011-01-01 11:00, "
            "2011-01-01 12:00,\n"
            " 2011-01-01 13:00, 2011-01-01 09:00, 2011-01-01 10:00, "
            "2011-01-01 11:00,\n"
            " 2011-01-01 12:00, 2011-01-01 13:00]\n"
            "Categories (5, period[h]): "
            "[2011-01-01 09:00 < 2011-01-01 10:00 <\n"
            "                            "
            "2011-01-01 11:00 < 2011-01-01 12:00 <\n"
            "                            "
            "2011-01-01 13:00]"
        )

        assert repr(c) == exp

        idx = pd.period_range("2011-01", freq="M", periods=5)
        c = pd.Categorical(idx, ordered=True)
        exp = """[2011-01, 2011-02, 2011-03, 2011-04, 2011-05]
Categories (5, period[M]): [2011-01 < 2011-02 < 2011-03 < 2011-04 < 2011-05]"""

        assert repr(c) == exp

        c = pd.Categorical(idx.append(idx), categories=idx, ordered=True)
        exp = (
            "[2011-01, 2011-02, 2011-03, 2011-04, 2011-05, 2011-01, 2011-02, 2011-03, 2011-04,\n"  # noqa: E501
            " 2011-05]\n"
            "Categories (5, period[M]): [2011-01 < 2011-02 < 2011-03 < 2011-04 < 2011-05]"  # noqa: E501
        )

        assert repr(c) == exp

    def test_categorical_repr_timedelta(self):
        idx = pd.timedelta_range("1 days", periods=5)
        c = pd.Categorical(idx)
        exp = """[1 days, 2 days, 3 days, 4 days, 5 days]
Categories (5, timedelta64[us]): [1 days, 2 days, 3 days, 4 days, 5 days]"""

        assert repr(c) == exp

        c = pd.Categorical(idx.append(idx), categories=idx)
        exp = """[1 days, 2 days, 3 days, 4 days, 5 days, 1 days, 2 days, 3 days, 4 days, 5 days]
Categories (5, timedelta64[us]): [1 days, 2 days, 3 days, 4 days, 5 days]"""  # noqa: E501

        assert repr(c) == exp

        idx = pd.timedelta_range("1 hours", periods=20)
        c = pd.Categorical(idx)
        exp = (
            "[0 days 01:00:00, 1 days 01:00:00, 2 days 01:00:00, "
            "3 days 01:00:00,\n"
            " 4 days 01:00:00, ..., 15 days 01:00:00, "
            "16 days 01:00:00, 17 days 01:00:00,\n"
            " 18 days 01:00:00, 19 days 01:00:00]\n"
            "Length: 20\n"
            "Categories (20, timedelta64[us]): [0 days 01:00:00, "
            "1 days 01:00:00,\n"
            "                                   "
            "2 days 01:00:00, 3 days 01:00:00, ...,\n"
            "                                   "
            "16 days 01:00:00, 17 days 01:00:00,\n"
            "                                   "
            "18 days 01:00:00, 19 days 01:00:00]"
        )

        assert repr(c) == exp

        c = pd.Categorical(idx.append(idx), categories=idx)
        exp = (
            "[0 days 01:00:00, 1 days 01:00:00, 2 days 01:00:00, "
            "3 days 01:00:00,\n"
            " 4 days 01:00:00, ..., 15 days 01:00:00, "
            "16 days 01:00:00, 17 days 01:00:00,\n"
            " 18 days 01:00:00, 19 days 01:00:00]\n"
            "Length: 40\n"
            "Categories (20, timedelta64[us]): [0 days 01:00:00, "
            "1 days 01:00:00,\n"
            "                                   "
            "2 days 01:00:00, 3 days 01:00:00, ...,\n"
            "                                   "
            "16 days 01:00:00, 17 days 01:00:00,\n"
            "                                   "
            "18 days 01:00:00, 19 days 01:00:00]"
        )

        assert repr(c) == exp

    def test_categorical_repr_timedelta_ordered(self):
        idx = pd.timedelta_range("1 days", periods=5)
        c = pd.Categorical(idx, ordered=True)
        exp = """[1 days, 2 days, 3 days, 4 days, 5 days]
Categories (5, timedelta64[us]): [1 days < 2 days < 3 days < 4 days < 5 days]"""

        assert repr(c) == exp

        c = pd.Categorical(idx.append(idx), categories=idx, ordered=True)
        exp = """[1 days, 2 days, 3 days, 4 days, 5 days, 1 days, 2 days, 3 days, 4 days, 5 days]
Categories (5, timedelta64[us]): [1 days < 2 days < 3 days < 4 days < 5 days]"""  # noqa: E501

        assert repr(c) == exp

        idx = pd.timedelta_range("1 hours", periods=20)
        c = pd.Categorical(idx, ordered=True)
        exp = (
            "[0 days 01:00:00, 1 days 01:00:00, 2 days 01:00:00, "
            "3 days 01:00:00,\n"
            " 4 days 01:00:00, ..., 15 days 01:00:00, "
            "16 days 01:00:00, 17 days 01:00:00,\n"
            " 18 days 01:00:00, 19 days 01:00:00]\n"
            "Length: 20\n"
            "Categories (20, timedelta64[us]): "
            "[0 days 01:00:00 < 1 days 01:00:00 <\n"
            "                                   "
            "2 days 01:00:00 < 3 days 01:00:00 < ... <\n"
            "                                   "
            "16 days 01:00:00 < 17 days 01:00:00 <\n"
            "                                   "
            "18 days 01:00:00 < 19 days 01:00:00]"
        )

        assert repr(c) == exp

        c = pd.Categorical(idx.append(idx), categories=idx, ordered=True)
        exp = (
            "[0 days 01:00:00, 1 days 01:00:00, 2 days 01:00:00, "
            "3 days 01:00:00,\n"
            " 4 days 01:00:00, ..., 15 days 01:00:00, "
            "16 days 01:00:00, 17 days 01:00:00,\n"
            " 18 days 01:00:00, 19 days 01:00:00]\n"
            "Length: 40\n"
            "Categories (20, timedelta64[us]): "
            "[0 days 01:00:00 < 1 days 01:00:00 <\n"
            "                                   "
            "2 days 01:00:00 < 3 days 01:00:00 < ... <\n"
            "                                   "
            "16 days 01:00:00 < 17 days 01:00:00 <\n"
            "                                   "
            "18 days 01:00:00 < 19 days 01:00:00]"
        )

        assert repr(c) == exp

    def test_categorical_index_repr(self):
        idx = pd.CategoricalIndex(pd.Categorical([1, 2, 3]))
        exp = (
            "CategoricalIndex([1, 2, 3], categories=[1, 2, 3], ordered=False,\n"
            "                 dtype='category')"
        )
        assert repr(idx) == exp

        i = pd.CategoricalIndex(pd.Categorical(np.arange(10, dtype=np.int64)))
        exp = (
            "CategoricalIndex([0, 1, 2, 3, 4, 5, 6, 7, 8, 9],\n"
            "                 categories=[0, 1, 2, 3, ..., 6, 7, 8, 9],"
            " ordered=False,\n"
            "                 dtype='category')"
        )
        assert repr(i) == exp

    def test_categorical_index_repr_ordered(self):
        i = pd.CategoricalIndex(pd.Categorical([1, 2, 3], ordered=True))
        exp = (
            "CategoricalIndex([1, 2, 3], categories=[1, 2, 3], "
            "ordered=True, dtype='category')"
        )
        assert repr(i) == exp

        i = pd.CategoricalIndex(
            pd.Categorical(np.arange(10, dtype=np.int64), ordered=True)
        )
        exp = (
            "CategoricalIndex([0, 1, 2, 3, 4, 5, 6, 7, 8, 9],\n"
            "                 categories=[0, 1, 2, 3, ..., 6, 7, 8, 9],"
            " ordered=True,\n"
            "                 dtype='category')"
        )
        assert repr(i) == exp

    def test_categorical_index_repr_datetime(self):
        idx = pd.date_range("2011-01-01 09:00", freq="h", periods=5)
        i = pd.CategoricalIndex(pd.Categorical(idx))
        exp = (
            "CategoricalIndex(['2011-01-01 09:00:00', '2011-01-01 10:00:00',\n"
            "                  '2011-01-01 11:00:00', '2011-01-01 12:00:00',\n"
            "                  '2011-01-01 13:00:00'],\n"
            "                 categories=[2011-01-01 09:00:00, 2011-01-01 10:00:00, "
            "2011-01-01 11:00:00, 2011-01-01 12:00:00, 2011-01-01 13:00:00],\n"
            "                 ordered=False, dtype='category')"
        )

        assert repr(i) == exp

        idx = pd.date_range(
            "2011-01-01 09:00", freq="h", periods=5, tz="America/New_York"
        )
        i = pd.CategoricalIndex(pd.Categorical(idx))
        exp = (
            "CategoricalIndex(['2011-01-01 09:00:00-05:00', "
            "'2011-01-01 10:00:00-05:00',\n"
            "                  '2011-01-01 11:00:00-05:00', "
            "'2011-01-01 12:00:00-05:00',\n"
            "                  '2011-01-01 13:00:00-05:00'],\n"
            "                 categories=[2011-01-01 09:00:00-05:00, "
            "2011-01-01 10:00:00-05:00, 2011-01-01 11:00:00-05:00, "
            "2011-01-01 12:00:00-05:00, 2011-01-01 13:00:00-05:00],\n"
            "                 ordered=False, dtype='category')"
        )

        assert repr(i) == exp

    def test_categorical_index_repr_datetime_ordered(self):
        idx = pd.date_range("2011-01-01 09:00", freq="h", periods=5)
        i = pd.CategoricalIndex(pd.Categorical(idx, ordered=True))
        exp = (
            "CategoricalIndex(['2011-01-01 09:00:00', '2011-01-01 10:00:00',\n"
            "                  '2011-01-01 11:00:00', '2011-01-01 12:00:00',\n"
            "                  '2011-01-01 13:00:00'],\n"
            "                 categories=[2011-01-01 09:00:00, 2011-01-01 10:00:00, "
            "2011-01-01 11:00:00, 2011-01-01 12:00:00, 2011-01-01 13:00:00],\n"
            "                 ordered=True, dtype='category')"
        )

        assert repr(i) == exp

        idx = pd.date_range(
            "2011-01-01 09:00", freq="h", periods=5, tz="America/New_York"
        )
        i = pd.CategoricalIndex(pd.Categorical(idx, ordered=True))
        exp = (
            "CategoricalIndex(['2011-01-01 09:00:00-05:00', "
            "'2011-01-01 10:00:00-05:00',\n"
            "                  '2011-01-01 11:00:00-05:00', "
            "'2011-01-01 12:00:00-05:00',\n"
            "                  '2011-01-01 13:00:00-05:00'],\n"
            "                 categories=[2011-01-01 09:00:00-05:00, "
            "2011-01-01 10:00:00-05:00, 2011-01-01 11:00:00-05:00, "
            "2011-01-01 12:00:00-05:00, 2011-01-01 13:00:00-05:00],\n"
            "                 ordered=True, dtype='category')"
        )

        assert repr(i) == exp

        i = pd.CategoricalIndex(pd.Categorical(idx.append(idx), ordered=True))
        exp = (
            "CategoricalIndex(['2011-01-01 09:00:00-05:00', "
            "'2011-01-01 10:00:00-05:00',\n"
            "                  '2011-01-01 11:00:00-05:00', "
            "'2011-01-01 12:00:00-05:00',\n"
            "                  '2011-01-01 13:00:00-05:00', "
            "'2011-01-01 09:00:00-05:00',\n"
            "                  '2011-01-01 10:00:00-05:00', "
            "'2011-01-01 11:00:00-05:00',\n"
            "                  '2011-01-01 12:00:00-05:00', "
            "'2011-01-01 13:00:00-05:00'],\n"
            "                 categories=[2011-01-01 09:00:00-05:00, "
            "2011-01-01 10:00:00-05:00, 2011-01-01 11:00:00-05:00, "
            "2011-01-01 12:00:00-05:00, 2011-01-01 13:00:00-05:00],\n"
            "                 ordered=True, dtype='category')"
        )

        assert repr(i) == exp

    def test_categorical_index_repr_period(self):
        # test all length
        idx = pd.period_range("2011-01-01 09:00", freq="h", periods=1)
        i = pd.CategoricalIndex(pd.Categorical(idx))
        exp = (
            "CategoricalIndex(['2011-01-01 09:00'], "
            "categories=[2011-01-01 09:00],\n"
            "                 ordered=False, dtype='category')"
        )
        assert repr(i) == exp

        idx = pd.period_range("2011-01-01 09:00", freq="h", periods=2)
        i = pd.CategoricalIndex(pd.Categorical(idx))
        exp = (
            "CategoricalIndex(['2011-01-01 09:00', '2011-01-01 10:00'],\n"
            "                 categories=[2011-01-01 09:00, "
            "2011-01-01 10:00], ordered=False,\n"
            "                 dtype='category')"
        )
        assert repr(i) == exp

        idx = pd.period_range("2011-01-01 09:00", freq="h", periods=3)
        i = pd.CategoricalIndex(pd.Categorical(idx))
        exp = (
            "CategoricalIndex(['2011-01-01 09:00', '2011-01-01 10:00', "
            "'2011-01-01 11:00'],\n"
            "                 categories=[2011-01-01 09:00, "
            "2011-01-01 10:00, 2011-01-01 11:00],\n"
            "                 ordered=False, dtype='category')"
        )
        assert repr(i) == exp

        idx = pd.period_range("2011-01-01 09:00", freq="h", periods=5)
        i = pd.CategoricalIndex(pd.Categorical(idx))
        exp = (
            "CategoricalIndex(['2011-01-01 09:00', '2011-01-01 10:00', "
            "'2011-01-01 11:00',\n"
            "                  '2011-01-01 12:00', '2011-01-01 13:00'],\n"
            "                 categories=[2011-01-01 09:00, 2011-01-01 10:00, "
            "2011-01-01 11:00, 2011-01-01 12:00, 2011-01-01 13:00],\n"
            "                 ordered=False, dtype='category')"
        )

        assert repr(i) == exp

        i = pd.CategoricalIndex(pd.Categorical(idx.append(idx)))
        exp = (
            "CategoricalIndex(['2011-01-01 09:00', '2011-01-01 10:00', "
            "'2011-01-01 11:00',\n"
            "                  '2011-01-01 12:00', '2011-01-01 13:00', "
            "'2011-01-01 09:00',\n"
            "                  '2011-01-01 10:00', '2011-01-01 11:00', "
            "'2011-01-01 12:00',\n"
            "                  '2011-01-01 13:00'],\n"
            "                 categories=[2011-01-01 09:00, 2011-01-01 10:00, "
            "2011-01-01 11:00, 2011-01-01 12:00, 2011-01-01 13:00],\n"
            "                 ordered=False, dtype='category')"
        )

        assert repr(i) == exp

        idx = pd.period_range("2011-01", freq="M", periods=5)
        i = pd.CategoricalIndex(pd.Categorical(idx))
        exp = (
            "CategoricalIndex(['2011-01', '2011-02', '2011-03', '2011-04', "
            "'2011-05'],\n"
            "                 categories=[2011-01, 2011-02, 2011-03, "
            "2011-04, 2011-05],\n"
            "                 ordered=False, dtype='category')"
        )
        assert repr(i) == exp

    def test_categorical_index_repr_period_ordered(self):
        idx = pd.period_range("2011-01-01 09:00", freq="h", periods=5)
        i = pd.CategoricalIndex(pd.Categorical(idx, ordered=True))
        exp = (
            "CategoricalIndex(['2011-01-01 09:00', '2011-01-01 10:00', "
            "'2011-01-01 11:00',\n"
            "                  '2011-01-01 12:00', '2011-01-01 13:00'],\n"
            "                 categories=[2011-01-01 09:00, 2011-01-01 10:00, "
            "2011-01-01 11:00, 2011-01-01 12:00, 2011-01-01 13:00],\n"
            "                 ordered=True, dtype='category')"
        )

        assert repr(i) == exp

        idx = pd.period_range("2011-01", freq="M", periods=5)
        i = pd.CategoricalIndex(pd.Categorical(idx, ordered=True))
        exp = (
            "CategoricalIndex(['2011-01', '2011-02', '2011-03', '2011-04', "
            "'2011-05'],\n"
            "                 categories=[2011-01, 2011-02, 2011-03, "
            "2011-04, 2011-05],\n"
            "                 ordered=True, dtype='category')"
        )
        assert repr(i) == exp

    def test_categorical_index_repr_timedelta(self):
        idx = pd.timedelta_range("1 days", periods=5)
        i = pd.CategoricalIndex(pd.Categorical(idx))
        exp = (
            "CategoricalIndex(['1 days', '2 days', '3 days', '4 days', "
            "'5 days'],\n"
            "                 categories=[1 days, 2 days, 3 days, 4 days, "
            "5 days],\n"
            "                 ordered=False, dtype='category')"
        )
        assert repr(i) == exp

        idx = pd.timedelta_range("1 hours", periods=10)
        i = pd.CategoricalIndex(pd.Categorical(idx))
        exp = (
            "CategoricalIndex(['0 days 01:00:00', '1 days 01:00:00', "
            "'2 days 01:00:00',\n"
            "                  '3 days 01:00:00', '4 days 01:00:00', "
            "'5 days 01:00:00',\n"
            "                  '6 days 01:00:00', '7 days 01:00:00', "
            "'8 days 01:00:00',\n"
            "                  '9 days 01:00:00'],\n"
            "                 categories=[0 days 01:00:00, 1 days 01:00:00, "
            "2 days 01:00:00, 3 days 01:00:00, ..., 6 days 01:00:00, "
            "7 days 01:00:00, 8 days 01:00:00, 9 days 01:00:00],\n"
            "                 ordered=False, dtype='category')"
        )

        assert repr(i) == exp

    def test_categorical_index_repr_timedelta_ordered(self):
        idx = pd.timedelta_range("1 days", periods=5)
        i = pd.CategoricalIndex(pd.Categorical(idx, ordered=True))
        exp = (
            "CategoricalIndex(['1 days', '2 days', '3 days', '4 days', "
            "'5 days'],\n"
            "                 categories=[1 days, 2 days, 3 days, 4 days, "
            "5 days],\n"
            "                 ordered=True, dtype='category')"
        )
        assert repr(i) == exp

        idx = pd.timedelta_range("1 hours", periods=10)
        i = pd.CategoricalIndex(pd.Categorical(idx, ordered=True))
        exp = (
            "CategoricalIndex(['0 days 01:00:00', '1 days 01:00:00', "
            "'2 days 01:00:00',\n"
            "                  '3 days 01:00:00', '4 days 01:00:00', "
            "'5 days 01:00:00',\n"
            "                  '6 days 01:00:00', '7 days 01:00:00', "
            "'8 days 01:00:00',\n"
            "                  '9 days 01:00:00'],\n"
            "                 categories=[0 days 01:00:00, 1 days 01:00:00, "
            "2 days 01:00:00, 3 days 01:00:00, ..., 6 days 01:00:00, "
            "7 days 01:00:00, 8 days 01:00:00, 9 days 01:00:00],\n"
            "                 ordered=True, dtype='category')"
        )

        assert repr(i) == exp

    def test_categorical_str_repr(self):
        # GH 33676
        result = repr(pd.Categorical([1, "2", 3, 4]))
        expected = "[1, '2', 3, 4]\nCategories (4, object): [1, 3, 4, '2']"
        assert result == expected

    def test_categorical_with_string_dtype(self, string_dtype_no_object):
        # GH 63045 - ensure categories are quoted for string dtypes
        s = pd.Series(
            ["apple", "banana", "cherry", "cherry"], dtype=string_dtype_no_object
        )
        result = repr(pd.Categorical(s))
        expected = f"['apple', 'banana', 'cherry', 'cherry']\nCategories (3, {string_dtype_no_object!s}): ['apple', 'banana', 'cherry']"  # noqa: E501

        assert result == expected
