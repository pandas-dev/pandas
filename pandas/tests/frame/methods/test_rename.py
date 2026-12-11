from collections import ChainMap
import inspect

import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm


class TestRename:
    def test_rename_signature(self):
        sig = inspect.signature(pd.DataFrame.rename)
        parameters = set(sig.parameters)
        assert parameters == {
            "self",
            "mapper",
            "index",
            "columns",
            "axis",
            "inplace",
            "copy",
            "level",
            "errors",
        }

    def test_rename_mi(self, frame_or_series):
        obj = frame_or_series(
            [11, 21, 31],
            index=pd.MultiIndex.from_tuples([("A", x) for x in ["a", "B", "c"]]),
        )
        obj.rename(str.lower)

    def test_rename(self, float_frame):
        mapping = {"A": "a", "B": "b", "C": "c", "D": "d"}

        renamed = float_frame.rename(columns=mapping)
        renamed2 = float_frame.rename(columns=str.lower)

        tm.assert_frame_equal(renamed, renamed2)
        tm.assert_frame_equal(
            renamed2.rename(columns=str.upper), float_frame, check_names=False
        )

        # index
        data = {"A": {"foo": 0, "bar": 1}}

        df = pd.DataFrame(data)
        renamed = df.rename(index={"foo": "bar", "bar": "foo"})
        tm.assert_index_equal(renamed.index, pd.Index(["bar", "foo"]))

        renamed = df.rename(index=str.upper)
        tm.assert_index_equal(renamed.index, pd.Index(["FOO", "BAR"]))

        # have to pass something
        with pytest.raises(TypeError, match="must pass an index to rename"):
            float_frame.rename()

        # partial columns
        renamed = float_frame.rename(columns={"C": "foo", "D": "bar"})
        tm.assert_index_equal(renamed.columns, pd.Index(["A", "B", "foo", "bar"]))

        # other axis
        renamed = float_frame.T.rename(index={"C": "foo", "D": "bar"})
        tm.assert_index_equal(renamed.index, pd.Index(["A", "B", "foo", "bar"]))

        # index with name
        index = pd.Index(["foo", "bar"], name="name")
        renamer = pd.DataFrame(data, index=index)
        renamed = renamer.rename(index={"foo": "bar", "bar": "foo"})
        tm.assert_index_equal(renamed.index, pd.Index(["bar", "foo"], name="name"))
        assert renamed.index.name == renamer.index.name

    @pytest.mark.parametrize(
        "args,kwargs",
        [
            ((ChainMap({"A": "a"}, {"B": "b"}),), {"axis": "columns"}),
            ((), {"columns": ChainMap({"A": "a"}, {"B": "b"})}),
        ],
    )
    def test_rename_chainmap(self, args, kwargs):
        # see gh-23859
        colAData = range(1, 11)
        colBdata = np.random.default_rng(2).standard_normal(10)

        df = pd.DataFrame({"A": colAData, "B": colBdata})
        result = df.rename(*args, **kwargs)

        expected = pd.DataFrame({"a": colAData, "b": colBdata})
        tm.assert_frame_equal(result, expected)

    def test_rename_multiindex(self):
        tuples_index = [("foo1", "bar1"), ("foo2", "bar2")]
        tuples_columns = [("fizz1", "buzz1"), ("fizz2", "buzz2")]
        index = pd.MultiIndex.from_tuples(tuples_index, names=["foo", "bar"])
        columns = pd.MultiIndex.from_tuples(tuples_columns, names=["fizz", "buzz"])
        df = pd.DataFrame([(0, 0), (1, 1)], index=index, columns=columns)

        #
        # without specifying level -> across all levels

        renamed = df.rename(
            index={"foo1": "foo3", "bar2": "bar3"},
            columns={"fizz1": "fizz3", "buzz2": "buzz3"},
        )
        new_index = pd.MultiIndex.from_tuples(
            [("foo3", "bar1"), ("foo2", "bar3")], names=["foo", "bar"]
        )
        new_columns = pd.MultiIndex.from_tuples(
            [("fizz3", "buzz1"), ("fizz2", "buzz3")], names=["fizz", "buzz"]
        )
        tm.assert_index_equal(renamed.index, new_index)
        tm.assert_index_equal(renamed.columns, new_columns)
        assert renamed.index.names == df.index.names
        assert renamed.columns.names == df.columns.names

        #
        # with specifying a level (GH13766)

        # dict
        new_columns = pd.MultiIndex.from_tuples(
            [("fizz3", "buzz1"), ("fizz2", "buzz2")], names=["fizz", "buzz"]
        )
        renamed = df.rename(columns={"fizz1": "fizz3", "buzz2": "buzz3"}, level=0)
        tm.assert_index_equal(renamed.columns, new_columns)
        renamed = df.rename(columns={"fizz1": "fizz3", "buzz2": "buzz3"}, level="fizz")
        tm.assert_index_equal(renamed.columns, new_columns)

        new_columns = pd.MultiIndex.from_tuples(
            [("fizz1", "buzz1"), ("fizz2", "buzz3")], names=["fizz", "buzz"]
        )
        renamed = df.rename(columns={"fizz1": "fizz3", "buzz2": "buzz3"}, level=1)
        tm.assert_index_equal(renamed.columns, new_columns)
        renamed = df.rename(columns={"fizz1": "fizz3", "buzz2": "buzz3"}, level="buzz")
        tm.assert_index_equal(renamed.columns, new_columns)

        # function
        func = str.upper
        new_columns = pd.MultiIndex.from_tuples(
            [("FIZZ1", "buzz1"), ("FIZZ2", "buzz2")], names=["fizz", "buzz"]
        )
        renamed = df.rename(columns=func, level=0)
        tm.assert_index_equal(renamed.columns, new_columns)
        renamed = df.rename(columns=func, level="fizz")
        tm.assert_index_equal(renamed.columns, new_columns)

        new_columns = pd.MultiIndex.from_tuples(
            [("fizz1", "BUZZ1"), ("fizz2", "BUZZ2")], names=["fizz", "buzz"]
        )
        renamed = df.rename(columns=func, level=1)
        tm.assert_index_equal(renamed.columns, new_columns)
        renamed = df.rename(columns=func, level="buzz")
        tm.assert_index_equal(renamed.columns, new_columns)

        # index
        new_index = pd.MultiIndex.from_tuples(
            [("foo3", "bar1"), ("foo2", "bar2")], names=["foo", "bar"]
        )
        renamed = df.rename(index={"foo1": "foo3", "bar2": "bar3"}, level=0)
        tm.assert_index_equal(renamed.index, new_index)

    def test_rename_nocopy(self, float_frame):
        renamed = float_frame.rename(columns={"C": "foo"})

        assert np.shares_memory(renamed["foo"]._values, float_frame["C"]._values)

        renamed.loc[:, "foo"] = 1.0
        assert not (float_frame["C"] == 1.0).all()

    @pytest.mark.filterwarnings("ignore:The inplace keyword in DataFrame.rename is")
    def test_rename_inplace(self, float_frame):
        float_frame.rename(columns={"C": "foo"})
        assert "C" in float_frame
        assert "foo" not in float_frame

        c_values = float_frame["C"]
        float_frame = float_frame.copy()
        return_value = float_frame.rename(columns={"C": "foo"}, inplace=True)
        assert return_value is None

        assert "C" not in float_frame
        assert "foo" in float_frame
        # GH 44153
        # Used to be id(float_frame["foo"]) != c_id, but flaky in the CI
        assert float_frame["foo"] is not c_values

    def test_rename_inplace_depr(self, float_frame):
        msg = "The inplace keyword in DataFrame.rename is deprecated"

        # uses keyword, sets to true, warning
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            float_frame.rename(columns={"C": "foo"}, inplace=True)
        # uses keyword, sets to false, warning
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            float_frame.rename(columns={"C": "foo"}, inplace=False)
        # does not use keyword, no warning
        with tm.assert_produces_warning(False):
            float_frame.rename(columns={"C": "foo"})

    def test_rename_bug(self):
        # GH 5344
        # rename set ref_locs, and set_index was not resetting
        df = pd.DataFrame({0: ["foo", "bar"], 1: ["bah", "bas"], 2: [1, 2]})
        df = df.rename(columns={0: "a"})
        df = df.rename(columns={1: "b"})
        df = df.set_index(["a", "b"])
        df.columns = ["2001-01-01"]
        expected = pd.DataFrame(
            [[1], [2]],
            index=pd.MultiIndex.from_tuples(
                [("foo", "bah"), ("bar", "bas")], names=["a", "b"]
            ),
            columns=["2001-01-01"],
        )
        tm.assert_frame_equal(df, expected)

    def test_rename_bug2(self):
        # GH 19497
        # rename was changing Index to MultiIndex if Index contained tuples

        df = pd.DataFrame(
            data=np.arange(3),
            index=pd.Index([(0, 0), (1, 1), (2, 2)], tupleize_cols=False),
            columns=["a"],
        )
        df = df.rename({(1, 1): (5, 4)}, axis="index")
        expected = pd.DataFrame(
            data=np.arange(3),
            index=pd.Index([(0, 0), (5, 4), (2, 2)], tupleize_cols=False),
            columns=["a"],
        )
        tm.assert_frame_equal(df, expected)

    def test_rename_errors_raises(self):
        df = pd.DataFrame(columns=["A", "B", "C", "D"])
        with pytest.raises(KeyError, match="'E'] not found in axis"):
            df.rename(columns={"A": "a", "E": "e"}, errors="raise")

    @pytest.mark.parametrize(
        "mapper, errors, expected_columns",
        [
            ({"A": "a", "E": "e"}, "ignore", ["a", "B", "C", "D"]),
            ({"A": "a"}, "raise", ["a", "B", "C", "D"]),
            (str.lower, "raise", ["a", "b", "c", "d"]),
        ],
    )
    def test_rename_errors(self, mapper, errors, expected_columns):
        # GH 13473
        # rename now works with errors parameter
        df = pd.DataFrame(columns=["A", "B", "C", "D"])
        result = df.rename(columns=mapper, errors=errors)
        expected = pd.DataFrame(columns=expected_columns)
        tm.assert_frame_equal(result, expected)

    def test_rename_objects(self, float_string_frame):
        renamed = float_string_frame.rename(columns=str.upper)

        assert "FOO" in renamed
        assert "foo" not in renamed

    def test_rename_axis_style(self):
        # https://github.com/pandas-dev/pandas/issues/12392
        df = pd.DataFrame({"A": [1, 2], "B": [1, 2]}, index=["X", "Y"])
        expected = pd.DataFrame({"a": [1, 2], "b": [1, 2]}, index=["X", "Y"])

        result = df.rename(str.lower, axis=1)
        tm.assert_frame_equal(result, expected)

        result = df.rename(str.lower, axis="columns")
        tm.assert_frame_equal(result, expected)

        result = df.rename({"A": "a", "B": "b"}, axis=1)
        tm.assert_frame_equal(result, expected)

        result = df.rename({"A": "a", "B": "b"}, axis="columns")
        tm.assert_frame_equal(result, expected)

        # Index
        expected = pd.DataFrame({"A": [1, 2], "B": [1, 2]}, index=["x", "y"])
        result = df.rename(str.lower, axis=0)
        tm.assert_frame_equal(result, expected)

        result = df.rename(str.lower, axis="index")
        tm.assert_frame_equal(result, expected)

        result = df.rename({"X": "x", "Y": "y"}, axis=0)
        tm.assert_frame_equal(result, expected)

        result = df.rename({"X": "x", "Y": "y"}, axis="index")
        tm.assert_frame_equal(result, expected)

        result = df.rename(mapper=str.lower, axis="index")
        tm.assert_frame_equal(result, expected)

    def test_rename_mapper_multi(self):
        df = pd.DataFrame({"A": ["a", "b"], "B": ["c", "d"], "C": [1, 2]}).set_index(
            ["A", "B"]
        )
        result = df.rename(str.upper)
        expected = df.rename(index=str.upper)
        tm.assert_frame_equal(result, expected)

    def test_rename_positional_named(self):
        # https://github.com/pandas-dev/pandas/issues/12392
        df = pd.DataFrame({"a": [1, 2], "b": [1, 2]}, index=["X", "Y"])
        result = df.rename(index=str.lower, columns=str.upper)
        expected = pd.DataFrame({"A": [1, 2], "B": [1, 2]}, index=["x", "y"])
        tm.assert_frame_equal(result, expected)

    def test_rename_axis_style_raises(self):
        # see gh-12392
        df = pd.DataFrame({"A": [1, 2], "B": [1, 2]}, index=["0", "1"])

        # Named target and axis
        over_spec_msg = "Cannot specify both 'axis' and any of 'index' or 'columns'"
        with pytest.raises(TypeError, match=over_spec_msg):
            df.rename(index=str.lower, axis=1)

        with pytest.raises(TypeError, match=over_spec_msg):
            df.rename(index=str.lower, axis="columns")

        with pytest.raises(TypeError, match=over_spec_msg):
            df.rename(columns=str.lower, axis="columns")

        with pytest.raises(TypeError, match=over_spec_msg):
            df.rename(index=str.lower, axis=0)

        # Multiple targets and axis
        with pytest.raises(TypeError, match=over_spec_msg):
            df.rename(str.lower, index=str.lower, axis="columns")

        # Too many targets
        over_spec_msg = "Cannot specify both 'mapper' and any of 'index' or 'columns'"
        with pytest.raises(TypeError, match=over_spec_msg):
            df.rename(str.lower, index=str.lower, columns=str.lower)

        # Duplicates
        with pytest.raises(TypeError, match="multiple values"):
            df.rename(id, mapper=id)

    def test_rename_positional_raises(self):
        # GH 29136
        df = pd.DataFrame(columns=["A", "B"])
        msg = r"rename\(\) takes from 1 to 2 positional arguments"

        with pytest.raises(TypeError, match=msg):
            df.rename(None, str.lower)

    def test_rename_no_mappings_raises(self):
        # GH 29136
        df = pd.DataFrame([[1]])
        msg = "must pass an index to rename"
        with pytest.raises(TypeError, match=msg):
            df.rename()

        with pytest.raises(TypeError, match=msg):
            df.rename(None, index=None)

        with pytest.raises(TypeError, match=msg):
            df.rename(None, columns=None)

        with pytest.raises(TypeError, match=msg):
            df.rename(None, columns=None, index=None)

    def test_rename_mapper_and_positional_arguments_raises(self):
        # GH 29136
        df = pd.DataFrame([[1]])
        msg = "Cannot specify both 'mapper' and any of 'index' or 'columns'"
        with pytest.raises(TypeError, match=msg):
            df.rename({}, index={})

        with pytest.raises(TypeError, match=msg):
            df.rename({}, columns={})

        with pytest.raises(TypeError, match=msg):
            df.rename({}, columns={}, index={})

    def test_rename_with_duplicate_columns(self):
        # GH#4403
        df4 = pd.DataFrame(
            {"RT": [0.0454], "TClose": [22.02], "TExg": [0.0422]},
            index=pd.MultiIndex.from_tuples(
                [(600809, 20130331)], names=["STK_ID", "RPT_Date"]
            ),
        )

        df5 = pd.DataFrame(
            {
                "RPT_Date": [20120930, 20121231, 20130331],
                "STK_ID": [600809] * 3,
                "STK_Name": ["饡驦", "饡驦", "饡驦"],
                "TClose": [38.05, 41.66, 30.01],
            },
            index=pd.MultiIndex.from_tuples(
                [(600809, 20120930), (600809, 20121231), (600809, 20130331)],
                names=["STK_ID", "RPT_Date"],
            ),
        )
        # TODO: can we construct this without merge?
        k = pd.merge(df4, df5, how="inner", left_index=True, right_index=True)
        result = k.rename(columns={"TClose_x": "TClose", "TClose_y": "QT_Close"})

        expected = pd.DataFrame(
            [[0.0454, 22.02, 0.0422, 20130331, 600809, "饡驦", 30.01]],
            columns=[
                "RT",
                "TClose",
                "TExg",
                "RPT_Date",
                "STK_ID",
                "STK_Name",
                "QT_Close",
            ],
        ).set_index(["STK_ID", "RPT_Date"], drop=False)
        tm.assert_frame_equal(result, expected)

    def test_rename_boolean_index(self):
        df = pd.DataFrame(np.arange(15).reshape(3, 5), columns=[False, True, 2, 3, 4])
        mapper = {0: "foo", 1: "bar", 2: "bah"}
        res = df.rename(index=mapper)
        exp = pd.DataFrame(
            np.arange(15).reshape(3, 5),
            columns=[False, True, 2, 3, 4],
            index=["foo", "bar", "bah"],
        )
        tm.assert_frame_equal(res, exp)

    def test_rename_preserves_nullable_int_index(self):
        # GH#65315
        df = pd.DataFrame(
            {"val": [1, 2, 3]},
            index=pd.Index(pd.array([1, 2, 3], dtype="Int64"), name="id"),
        )
        result = df.rename({1: 9})
        expected = pd.Index(pd.array([9, 2, 3], dtype="Int64"), name="id")
        tm.assert_index_equal(result.index, expected)

    def test_rename_preserves_nullable_float_columns(self):
        # GH#65315
        df = pd.DataFrame(
            [[1, 2, 3]],
            columns=pd.Index(pd.array([1.0, 2.0, 3.0], dtype="Float64")),
        )
        result = df.rename(columns={1.0: 9.0})
        expected = pd.Index(pd.array([9.0, 2.0, 3.0], dtype="Float64"))
        tm.assert_index_equal(result.columns, expected)

    def test_rename_nullable_index_to_na(self):
        # GH#65315
        df = pd.DataFrame(
            {"val": [1, 2, 3]},
            index=pd.Index(pd.array([1, 2, 3], dtype="Int64")),
        )
        result = df.rename({1: pd.NA})
        expected = pd.Index(pd.array([pd.NA, 2, 3], dtype="Int64"))
        tm.assert_index_equal(result.index, expected)

    def test_rename_empty_nullable_index(self):
        # GH#65315
        df = pd.DataFrame({"val": []}, index=pd.Index(pd.array([], dtype="Int64")))
        result = df.rename(index={})
        tm.assert_index_equal(result.index, df.index)

    def test_rename_nullable_index_type_change_widens(self):
        # GH#65315
        df = pd.DataFrame(
            {"val": [1, 2, 3]},
            index=pd.Index(pd.array([1, 2, 3], dtype="Int64")),
        )
        result = df.rename(lambda x: f"label_{x}")
        assert list(result.index) == ["label_1", "label_2", "label_3"]
        assert result.index.dtype != "Int64"

    def test_rename_tuple_columns_not_multiindex(self):
        # GH#65315
        df = pd.DataFrame(
            [[1, 2]],
            columns=pd.Index(pd.array([1, 2], dtype="Int64")),
        )
        result = df.rename(columns=lambda x: (x, x))
        assert not isinstance(result.columns, pd.MultiIndex)
        tm.assert_index_equal(
            result.columns, pd.Index([(1, 1), (2, 2)], tupleize_cols=False)
        )

    def test_rename_multiindex_full_tuple_keys(self, frame_or_series):
        # GH#4160
        mi = pd.MultiIndex.from_tuples(
            [("Quantity", "Carl"), ("Quantity", "Mark"), ("Price", "Carl")],
            names=["field", "buyer"],
        )
        obj = frame_or_series([1, 2, 3], index=mi)
        mapper = {("Quantity", "Carl"): ("Qty", "C"), "Mark": "M"}

        result = obj.rename(index=mapper)
        expected_index = pd.MultiIndex.from_tuples(
            [("Qty", "C"), ("Quantity", "M"), ("Price", "Carl")],
            names=["field", "buyer"],
        )
        expected = frame_or_series([1, 2, 3], index=expected_index)
        tm.assert_equal(result, expected)

        # full tuple keys are found by errors="raise"
        result = obj.rename(index={("Price", "Carl"): ("P", "C")}, errors="raise")
        assert result.index[2] == ("P", "C")

        # same through a Series mapper and on the columns axis
        series_mapper = pd.Series(
            [("Qty", "C")], index=pd.MultiIndex.from_tuples([("Quantity", "Carl")])
        )
        result = obj.rename(index=series_mapper)
        assert result.index[0] == ("Qty", "C")
        if frame_or_series is pd.DataFrame:
            result = obj.T.rename(columns=mapper)
            tm.assert_index_equal(result.columns, expected_index)

    @pytest.mark.parametrize("nan", [np.nan, float("nan")])
    def test_rename_multiindex_full_tuple_key_with_nan(self, frame_or_series, nan):
        # GH#4160
        mi = pd.MultiIndex.from_tuples([("a", np.nan), ("b", 1.0)])
        obj = frame_or_series([1, 2], index=mi)

        result = obj.rename({("a", nan): ("A", 0.0)})
        expected = frame_or_series(
            [1, 2], index=pd.MultiIndex.from_tuples([("A", 0.0), ("b", 1.0)])
        )
        tm.assert_equal(result, expected)

        result = obj.rename(index={("a", nan): ("A", 0.0)}, errors="raise")
        tm.assert_equal(result, expected)

    def test_rename_multiindex_full_tuple_key_scalar_value_raises(self):
        # GH#4160
        mi = pd.MultiIndex.from_tuples([("Quantity", "Carl"), ("Quantity", "Mark")])
        df = pd.DataFrame([[1, 2]], columns=mi)
        msg = "must be a tuple of length 2"
        with pytest.raises(ValueError, match=msg):
            df.rename(columns={("Quantity", "Carl"): "Carl_Qty"})

    @pytest.mark.filterwarnings("ignore:The inplace keyword in DataFrame.rename is")
    @pytest.mark.filterwarnings(
        "ignore:The inplace keyword in (Series|DataFrame).rename is"
    )
    def test_rename_non_unique_index_series(self):
        # GH#58621
        df = pd.DataFrame({"A": [1, 2, 3], "B": [4, 5, 6], "C": [7, 8, 9]})
        orig = df.copy(deep=True)

        rename_series = pd.Series(["X", "Y", "Z", "W"], index=["A", "B", "B", "C"])

        msg = "Cannot rename with a Series with non-unique index"
        with pytest.raises(ValueError, match=msg):
            df.rename(rename_series)
        with pytest.raises(ValueError, match=msg):
            df.rename(columns=rename_series)
        with pytest.raises(ValueError, match=msg):
            df.rename(columns=rename_series, inplace=True)

        # check we didn't corrupt the original
        tm.assert_frame_equal(df, orig)

        # Check the Series method while we're here
        ser = df.iloc[0]
        with pytest.raises(ValueError, match=msg):
            ser.rename(rename_series)
        with pytest.raises(ValueError, match=msg):
            ser.rename(index=rename_series)
        with pytest.raises(ValueError, match=msg):
            ser.rename(index=rename_series, inplace=True)

        # check we didn't corrupt the original
        tm.assert_series_equal(ser, orig.iloc[0])
