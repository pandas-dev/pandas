from collections import defaultdict
import json

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm

from pandas.io.json._normalize import nested_to_record


@pytest.fixture
def deep_nested():
    # deeply nested data
    return [
        {
            "country": "USA",
            "states": [
                {
                    "name": "California",
                    "cities": [
                        {"name": "San Francisco", "pop": 12345},
                        {"name": "Los Angeles", "pop": 12346},
                    ],
                },
                {
                    "name": "Ohio",
                    "cities": [
                        {"name": "Columbus", "pop": 1234},
                        {"name": "Cleveland", "pop": 1236},
                    ],
                },
            ],
        },
        {
            "country": "Germany",
            "states": [
                {"name": "Bayern", "cities": [{"name": "Munich", "pop": 12347}]},
                {
                    "name": "Nordrhein-Westfalen",
                    "cities": [
                        {"name": "Duesseldorf", "pop": 1238},
                        {"name": "Koeln", "pop": 1239},
                    ],
                },
            ],
        },
    ]


@pytest.fixture
def state_data():
    return [
        {
            "counties": [
                {"name": "Dade", "population": 12345},
                {"name": "Broward", "population": 40000},
                {"name": "Palm Beach", "population": 60000},
            ],
            "info": {"governor": "Rick Scott"},
            "shortname": "FL",
            "state": "Florida",
        },
        {
            "counties": [
                {"name": "Summit", "population": 1234},
                {"name": "Cuyahoga", "population": 1337},
            ],
            "info": {"governor": "John Kasich"},
            "shortname": "OH",
            "state": "Ohio",
        },
    ]


@pytest.fixture
def missing_metadata():
    return [
        {
            "name": "Alice",
            "addresses": [
                {
                    "number": 9562,
                    "street": "Morris St.",
                    "city": "Massillon",
                    "state": "OH",
                    "zip": 44646,
                }
            ],
            "previous_residences": {"cities": [{"city_name": "Foo York City"}]},
        },
        {
            "addresses": [
                {
                    "number": 8449,
                    "street": "Spring St.",
                    "city": "Elizabethton",
                    "state": "TN",
                    "zip": 37643,
                }
            ],
            "previous_residences": {"cities": [{"city_name": "Barmingham"}]},
        },
    ]


class TestJSONNormalize:
    def test_simple_records(self):
        recs = [
            {"a": 1, "b": 2, "c": 3},
            {"a": 4, "b": 5, "c": 6},
            {"a": 7, "b": 8, "c": 9},
            {"a": 10, "b": 11, "c": 12},
        ]

        result = pd.json_normalize(recs)
        expected = pd.DataFrame(recs)

        tm.assert_frame_equal(result, expected)

    def test_simple_normalize(self, state_data):
        result = pd.json_normalize(state_data[0], "counties")
        expected = pd.DataFrame(state_data[0]["counties"])
        tm.assert_frame_equal(result, expected)

        result = pd.json_normalize(state_data, "counties")

        expected = []
        for rec in state_data:
            expected.extend(rec["counties"])
        expected = pd.DataFrame(expected)

        tm.assert_frame_equal(result, expected)

        result = pd.json_normalize(state_data, "counties", meta="state")
        expected["state"] = np.array(["Florida", "Ohio"]).repeat([3, 2])

        tm.assert_frame_equal(result, expected)

    def test_fields_list_type_normalize(self):
        parse_metadata_fields_list_type = [
            {"values": [1, 2, 3], "metadata": {"listdata": [1, 2]}}
        ]
        result = pd.json_normalize(
            parse_metadata_fields_list_type,
            record_path=["values"],
            meta=[["metadata", "listdata"]],
        )
        expected = pd.DataFrame(
            {0: [1, 2, 3], "metadata.listdata": [[1, 2], [1, 2], [1, 2]]}
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("data", [[], [{"items": [{"x": 1}]}]])
    @pytest.mark.parametrize("errors", ["warn", pd.NA])
    def test_invalid_errors(self, data, errors):
        # GH 72530
        msg = "errors must be 'raise' or 'ignore'"
        with pytest.raises(ValueError, match=msg):
            pd.json_normalize(data, record_path="items", meta="name", errors=errors)

    def test_empty_array(self):
        result = pd.json_normalize([])
        expected = pd.DataFrame()
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "data, record_path, exception_type",
        [
            ([{"a": 0}, {"a": 1}], None, None),
            ({"a": [{"a": 0}, {"a": 1}]}, "a", None),
            ('{"a": [{"a": 0}, {"a": 1}]}', None, NotImplementedError),
            (None, None, NotImplementedError),
        ],
    )
    def test_accepted_input(self, data, record_path, exception_type):
        if exception_type is not None:
            with pytest.raises(exception_type, match="^$"):
                pd.json_normalize(data, record_path=record_path)
        else:
            result = pd.json_normalize(data, record_path=record_path)
            expected = pd.DataFrame([0, 1], columns=["a"])
            tm.assert_frame_equal(result, expected)

    def test_simple_normalize_with_separator(self, deep_nested):
        # GH 14883
        result = pd.json_normalize({"A": {"A": 1, "B": 2}})
        expected = pd.DataFrame([[1, 2]], columns=["A.A", "A.B"])
        tm.assert_frame_equal(result.reindex_like(expected), expected)

        result = pd.json_normalize({"A": {"A": 1, "B": 2}}, sep="_")
        expected = pd.DataFrame([[1, 2]], columns=["A_A", "A_B"])
        tm.assert_frame_equal(result.reindex_like(expected), expected)

        result = pd.json_normalize({"A": {"A": 1, "B": 2}}, sep="\u03c3")
        expected = pd.DataFrame([[1, 2]], columns=["A\u03c3A", "A\u03c3B"])
        tm.assert_frame_equal(result.reindex_like(expected), expected)

        result = pd.json_normalize(
            deep_nested,
            ["states", "cities"],
            meta=["country", ["states", "name"]],
            sep="_",
        )
        expected = pd.Index(["name", "pop", "country", "states_name"]).sort_values()
        assert result.columns.sort_values().equals(expected)

    def test_normalize_with_multichar_separator(self):
        # GH #43831
        data = {"a": [1, 2], "b": {"b_1": 2, "b_2": (3, 4)}}
        result = pd.json_normalize(data, sep="__")
        expected = pd.DataFrame(
            [[[1, 2], 2, (3, 4)]], columns=["a", "b__b_1", "b__b_2"]
        )
        tm.assert_frame_equal(result, expected)

    def test_value_array_record_prefix(self):
        # GH 21536
        result = pd.json_normalize({"A": [1, 2]}, "A", record_prefix="Prefix.")
        expected = pd.DataFrame([[1], [2]], columns=["Prefix.0"])
        tm.assert_frame_equal(result, expected)

    def test_nested_object_record_path(self):
        # GH 22706
        data = {
            "state": "Florida",
            "info": {
                "governor": "Rick Scott",
                "counties": [
                    {"name": "Dade", "population": 12345},
                    {"name": "Broward", "population": 40000},
                    {"name": "Palm Beach", "population": 60000},
                ],
            },
        }
        result = pd.json_normalize(data, record_path=["info", "counties"])
        expected = pd.DataFrame(
            [["Dade", 12345], ["Broward", 40000], ["Palm Beach", 60000]],
            columns=["name", "population"],
        )
        tm.assert_frame_equal(result, expected)

    def test_more_deeply_nested(self, deep_nested):
        result = pd.json_normalize(
            deep_nested, ["states", "cities"], meta=["country", ["states", "name"]]
        )
        ex_data = {
            "country": ["USA"] * 4 + ["Germany"] * 3,
            "states.name": [
                "California",
                "California",
                "Ohio",
                "Ohio",
                "Bayern",
                "Nordrhein-Westfalen",
                "Nordrhein-Westfalen",
            ],
            "name": [
                "San Francisco",
                "Los Angeles",
                "Columbus",
                "Cleveland",
                "Munich",
                "Duesseldorf",
                "Koeln",
            ],
            "pop": [12345, 12346, 1234, 1236, 12347, 1238, 1239],
        }

        expected = pd.DataFrame(ex_data, columns=result.columns)
        tm.assert_frame_equal(result, expected)

    def test_shallow_nested(self):
        data = [
            {
                "state": "Florida",
                "shortname": "FL",
                "info": {"governor": "Rick Scott"},
                "counties": [
                    {"name": "Dade", "population": 12345},
                    {"name": "Broward", "population": 40000},
                    {"name": "Palm Beach", "population": 60000},
                ],
            },
            {
                "state": "Ohio",
                "shortname": "OH",
                "info": {"governor": "John Kasich"},
                "counties": [
                    {"name": "Summit", "population": 1234},
                    {"name": "Cuyahoga", "population": 1337},
                ],
            },
        ]

        result = pd.json_normalize(
            data, "counties", ["state", "shortname", ["info", "governor"]]
        )
        ex_data = {
            "name": ["Dade", "Broward", "Palm Beach", "Summit", "Cuyahoga"],
            "state": ["Florida"] * 3 + ["Ohio"] * 2,
            "shortname": ["FL", "FL", "FL", "OH", "OH"],
            "info.governor": ["Rick Scott"] * 3 + ["John Kasich"] * 2,
            "population": [12345, 40000, 60000, 1234, 1337],
        }
        expected = pd.DataFrame(ex_data, columns=result.columns)
        tm.assert_frame_equal(result, expected)

    def test_nested_meta_path_with_nested_record_path(self, state_data):
        # GH 27220
        result = pd.json_normalize(
            data=state_data,
            record_path=["counties"],
            meta=["state", "shortname", ["info", "governor"]],
            errors="ignore",
        )

        ex_data = {
            "name": ["Dade", "Broward", "Palm Beach", "Summit", "Cuyahoga"],
            "population": [12345, 40000, 60000, 1234, 1337],
            "state": ["Florida"] * 3 + ["Ohio"] * 2,
            "shortname": ["FL"] * 3 + ["OH"] * 2,
            "info.governor": ["Rick Scott"] * 3 + ["John Kasich"] * 2,
        }

        expected = pd.DataFrame(ex_data)
        tm.assert_frame_equal(result, expected)

    def test_meta_name_conflict(self):
        data = [
            {
                "foo": "hello",
                "bar": "there",
                "data": [
                    {"foo": "something", "bar": "else"},
                    {"foo": "something2", "bar": "else2"},
                ],
            }
        ]

        msg = r"Conflicting metadata name (foo|bar), need distinguishing prefix"
        with pytest.raises(ValueError, match=msg):
            pd.json_normalize(data, "data", meta=["foo", "bar"])

        result = pd.json_normalize(
            data, "data", meta=["foo", "bar"], meta_prefix="meta"
        )

        for val in ["metafoo", "metabar", "foo", "bar"]:
            assert val in result

    def test_meta_parameter_not_modified(self):
        # GH 18610
        data = [
            {
                "foo": "hello",
                "bar": "there",
                "data": [
                    {"foo": "something", "bar": "else"},
                    {"foo": "something2", "bar": "else2"},
                ],
            }
        ]

        COLUMNS = ["foo", "bar"]
        result = pd.json_normalize(data, "data", meta=COLUMNS, meta_prefix="meta")

        assert COLUMNS == ["foo", "bar"]
        for val in ["metafoo", "metabar", "foo", "bar"]:
            assert val in result

    def test_record_prefix(self, state_data):
        result = pd.json_normalize(state_data[0], "counties")
        expected = pd.DataFrame(state_data[0]["counties"])
        tm.assert_frame_equal(result, expected)

        result = pd.json_normalize(
            state_data, "counties", meta="state", record_prefix="county_"
        )

        expected = []
        for rec in state_data:
            expected.extend(rec["counties"])
        expected = pd.DataFrame(expected)
        expected = expected.rename(columns=lambda x: "county_" + x)
        expected["state"] = np.array(["Florida", "Ohio"]).repeat([3, 2])

        tm.assert_frame_equal(result, expected)

    def test_record_prefix_no_record_path_series(self):
        # Ensure record_prefix is applied when record_path is None for Series input
        s = pd.Series([{"k": f"{i}", "m": "q"} for i in range(3)])
        result = pd.json_normalize(s, record_prefix="T.")
        expected = pd.DataFrame(
            [
                {"T.k": "0", "T.m": "q"},
                {"T.k": "1", "T.m": "q"},
                {"T.k": "2", "T.m": "q"},
            ]
        )
        tm.assert_frame_equal(result, expected)

    def test_non_ascii_key(self):
        testjson = (
            b'[{"\xc3\x9cnic\xc3\xb8de":0,"sub":{"A":1, "B":2}},'
            b'{"\xc3\x9cnic\xc3\xb8de":1,"sub":{"A":3, "B":4}}]'
        ).decode("utf8")

        testdata = {
            b"\xc3\x9cnic\xc3\xb8de".decode("utf8"): [0, 1],
            "sub.A": [1, 3],
            "sub.B": [2, 4],
        }
        expected = pd.DataFrame(testdata)

        result = pd.json_normalize(json.loads(testjson))
        tm.assert_frame_equal(result, expected)

    def test_missing_field(self):
        # GH20030:
        author_missing_data = [
            {"info": None},
            {
                "info": {"created_at": "11/08/1993", "last_updated": "26/05/2012"},
                "author_name": {"first": "Jane", "last_name": "Doe"},
            },
        ]
        result = pd.json_normalize(author_missing_data)
        ex_data = [
            {
                "info": np.nan,
                "info.created_at": np.nan,
                "info.last_updated": np.nan,
                "author_name.first": np.nan,
                "author_name.last_name": np.nan,
            },
            {
                "info": None,
                "info.created_at": "11/08/1993",
                "info.last_updated": "26/05/2012",
                "author_name.first": "Jane",
                "author_name.last_name": "Doe",
            },
        ]
        expected = pd.DataFrame(ex_data)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "max_level,expected",
        [
            (
                0,
                [
                    {
                        "TextField": "Some text",
                        "UserField": {"Id": "ID001", "Name": "Name001"},
                        "CreatedBy": {"Name": "User001"},
                        "Image": {"a": "b"},
                    },
                    {
                        "TextField": "Some text",
                        "UserField": {"Id": "ID001", "Name": "Name001"},
                        "CreatedBy": {"Name": "User001"},
                        "Image": {"a": "b"},
                    },
                ],
            ),
            (
                1,
                [
                    {
                        "TextField": "Some text",
                        "UserField.Id": "ID001",
                        "UserField.Name": "Name001",
                        "CreatedBy": {"Name": "User001"},
                        "Image": {"a": "b"},
                    },
                    {
                        "TextField": "Some text",
                        "UserField.Id": "ID001",
                        "UserField.Name": "Name001",
                        "CreatedBy": {"Name": "User001"},
                        "Image": {"a": "b"},
                    },
                ],
            ),
        ],
    )
    def test_max_level_with_records_path(self, max_level, expected):
        # GH23843: Enhanced JSON normalize
        test_input = [
            {
                "CreatedBy": {"Name": "User001"},
                "Lookup": [
                    {
                        "TextField": "Some text",
                        "UserField": {"Id": "ID001", "Name": "Name001"},
                    },
                    {
                        "TextField": "Some text",
                        "UserField": {"Id": "ID001", "Name": "Name001"},
                    },
                ],
                "Image": {"a": "b"},
                "tags": [
                    {"foo": "something", "bar": "else"},
                    {"foo": "something2", "bar": "else2"},
                ],
            }
        ]

        result = pd.json_normalize(
            test_input,
            record_path=["Lookup"],
            meta=[["CreatedBy"], ["Image"]],
            max_level=max_level,
        )
        expected_df = pd.DataFrame(data=expected, columns=result.columns.values)
        tm.assert_equal(expected_df, result)

    @pytest.mark.parametrize("max_level", [0, None])
    def test_json_normalize_non_dict_items(self, max_level):
        # gh-62829, gh-64188
        data_list = [np.nan, {"id": 12}, {"id": 13}]

        result = pd.json_normalize(data_list, max_level=max_level)
        expected = pd.DataFrame({"id": [np.nan, 12, 13]})
        tm.assert_frame_equal(result, expected)

        msg = "All items in data must be of type dict or NA-like, found float"
        with pytest.raises(TypeError, match=msg):
            pd.json_normalize([1.0, {"id": 12}], max_level=max_level)

    @pytest.mark.parametrize(
        "data, kwargs, expected",
        [
            ([{"top": {1: "x"}}], {"max_level": 1}, {"top.1": ["x"]}),
            ({"recs": [{"top": {1: "x"}}]}, {"record_path": "recs"}, {"top.1": ["x"]}),
            ([{1: {"a": "z"}, "b": 2}], {"max_level": 1}, {"b": [2], "1.a": ["z"]}),
        ],
    )
    def test_non_str_keys(self, data, kwargs, expected):
        # GH 71755
        result = pd.json_normalize(data, **kwargs)
        tm.assert_frame_equal(result, pd.DataFrame(expected))

    def test_max_level_name_collision(self):
        # GH 71755 a generated name equal to a pending key must not drop values
        data = [{"top": {"a": 1, "top.a": 2}}]
        result = pd.json_normalize(data, max_level=1)
        expected = pd.DataFrame({"top.a": [1], "top.top.a": [2]})
        tm.assert_frame_equal(result, expected)
        tm.assert_frame_equal(pd.json_normalize(data), expected)

    def test_nested_flattening_consistent(self):
        # see gh-21537
        df1 = pd.json_normalize([{"A": {"B": 1}}])
        df2 = pd.json_normalize({"dummy": [{"A": {"B": 1}}]}, "dummy")

        # They should be the same.
        tm.assert_frame_equal(df1, df2)

    def test_nonetype_record_path(self, nulls_fixture):
        # see gh-30148
        # should not raise TypeError
        result = pd.json_normalize(
            [
                {"state": "Texas", "info": nulls_fixture},
                {"state": "Florida", "info": [{"i": 2}]},
            ],
            record_path=["info"],
        )
        expected = pd.DataFrame({"i": 2}, index=range(1))
        tm.assert_equal(result, expected)

    def test_nonetype_nested_record_path(self, nulls_fixture):
        # GH#53719
        result = pd.json_normalize(
            [
                {"state": "Texas", "info": nulls_fixture},
                {"state": "Florida", "info": [{"counties": [{"i": 2}]}]},
            ],
            record_path=["info", "counties"],
            meta=["state"],
        )
        expected = pd.DataFrame(
            {"i": [2], "state": np.array(["Florida"], dtype=object)}
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("value", ["false", "true", "{}", "1", '"text"'])
    def test_non_list_record_path_errors(self, value):
        # see gh-30148, GH 26284
        parsed_value = json.loads(value)
        test_input = {"state": "Texas", "info": parsed_value}
        test_path = "info"
        msg = (
            f"Path must contain list or null, "
            f"but got {type(parsed_value).__name__} at 'info'"
        )
        with pytest.raises(TypeError, match=msg):
            pd.json_normalize([test_input], record_path=[test_path])

    def test_meta_non_iterable(self):
        # GH 31507
        data = """[{"id": 99, "data": [{"one": 1, "two": 2}]}]"""

        result = pd.json_normalize(json.loads(data), record_path=["data"], meta=["id"])
        expected = pd.DataFrame(
            {"one": [1], "two": [2], "id": np.array([99], dtype=object)}
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "data, record_path, meta_path, expected",
        [
            # leaves record_path at the top level
            (
                {"a": {"rows": [{"v": 1}]}, "z": {"m": "right"}},
                ["a", "rows"],
                ["z", "m"],
                ["right"],
            ),
            # same-named fields on the objects record_path passes through
            (
                {"a": {"rows": [{"v": 1}], "m": "wrong"}, "z": {"m": "right"}},
                ["a", "rows"],
                ["z", "m"],
                ["right"],
            ),
            (
                {"a": {"b": {"rows": [{"v": 1}]}, "m": "wrong"}, "z": {"m": "right"}},
                ["a", "b", "rows"],
                ["z", "m"],
                ["right"],
            ),
            (
                {
                    "a": {"rows": [{"v": 1}], "y": {"m": "wrong"}},
                    "z": {"y": {"m": "right"}},
                },
                ["a", "rows"],
                ["z", "y", "m"],
                ["right"],
            ),
            # leaves record_path below the top level
            (
                {"a": {"b": {"rows": [{"v": 1}], "m": "wrong"}, "c": {"m": "right"}}},
                ["a", "b", "rows"],
                ["a", "c", "m"],
                ["right"],
            ),
            # read once per object at the level where the path leaves record_path
            (
                [
                    {
                        "a": [
                            {"rows": [{"v": 1}, {"v": 2}], "x": {"m": "first"}},
                            {"rows": [{"v": 3}], "x": {"m": "second"}},
                        ],
                    },
                    {"a": {"rows": [{"v": 4}], "x": {"m": "third"}}},
                ],
                ["a", "rows"],
                ["a", "x", "m"],
                ["first", "first", "second", "third"],
            ),
            (
                [
                    {
                        "a": [{"rows": [{"v": 1}]}, {"rows": [{"v": 2}]}],
                        "z": {"m": "one"},
                    },
                    {"a": {"rows": [{"v": 3}]}, "z": {"m": "two"}},
                ],
                ["a", "rows"],
                ["z", "m"],
                ["one", "one", "two"],
            ),
            # non-str record_path keys
            (
                {1: {"rows": [{"v": 1}], "m": "right"}, "m": "wrong"},
                [1, "rows"],
                ["1", "m"],
                ["right"],
            ),
            (
                {pd.NA: {"rows": [{"v": 1}]}, "m": "right"},
                [pd.NA, "rows"],
                ["m"],
                ["right"],
            ),
            # following record_path to a non-final level returns that whole object
            (
                {"a": {"b": {"rows": [{"v": 1}]}}},
                ["a", "b", "rows"],
                ["a", "b"],
                [{"rows": [{"v": 1}]}],
            ),
        ],
    )
    def test_meta_path_leaves_record_path(self, data, record_path, meta_path, expected):
        # GH#60254
        result = pd.json_normalize(data, record_path, [meta_path])
        expected = pd.DataFrame(
            {"v": list(range(1, len(expected) + 1)), ".".join(meta_path): expected}
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("meta_path", [["z", "n"], ["y", "m"]])
    def test_meta_path_leaves_record_path_missing(self, meta_path):
        # GH#60254
        data = {"a": {"rows": [{"v": 1}], "m": 1, "n": 2}, "z": {"m": 3}}
        with pytest.raises(KeyError, match="not found"):
            pd.json_normalize(data, ["a", "rows"], [meta_path])

        result = pd.json_normalize(data, ["a", "rows"], [meta_path], errors="ignore")
        expected = pd.DataFrame(
            {"v": [1], ".".join(meta_path): np.array([np.nan], dtype=object)}
        )
        tm.assert_frame_equal(result, expected)

    def test_meta_path_leaves_record_path_missing_no_records(self):
        # GH#60254 raises even when no records are reached
        with pytest.raises(KeyError, match="not found"):
            pd.json_normalize({"a": []}, ["a", "rows"], [["z", "m"]])

    def test_meta_empty_path_raises(self):
        # GH#60254
        data = {"a": {"rows": [{"v": 1}]}}
        with pytest.raises(KeyError, match="''"):
            pd.json_normalize(data, ["a", "rows"], [[]])

    def test_generator(self, state_data):
        # GH35923 Fix pd.json_normalize to not skip the first element of a
        # generator input
        def generator_data():
            yield from state_data[0]["counties"]

        result = pd.json_normalize(generator_data())
        expected = pd.DataFrame(state_data[0]["counties"])

        tm.assert_frame_equal(result, expected)

    def test_top_column_with_leading_underscore(self):
        # 49861
        data = {"_id": {"a1": 10, "l2": {"l3": 0}}, "gg": 4}
        result = pd.json_normalize(data, sep="_")
        expected = pd.DataFrame([[4, 10, 0]], columns=["gg", "_id_a1", "_id_l2_l3"])

        tm.assert_frame_equal(result, expected)

    def test_series_index(self, state_data):
        idx = pd.Index([7, 8])
        series = pd.Series(state_data, index=idx)
        result = pd.json_normalize(series)
        tm.assert_index_equal(result.index, idx)
        result = pd.json_normalize(series, "counties")
        tm.assert_index_equal(result.index, idx.repeat([3, 2]))

    @pytest.mark.parametrize("max_level", [None, 1])
    @pytest.mark.parametrize(
        "dtype, all_columns",
        [
            ("Int64", True),
            ({"id": "Int64"}, False),
            (defaultdict(lambda: "Int64"), True),
        ],
    )
    def test_dtype(self, dtype, all_columns, max_level):
        # GH#33414 an int with a missing value must not round-trip through float64
        big = 2**53 + 1
        data = [{"id": big, "n": {"x": 1}}, {"n": {"x": 2}}]
        result = pd.json_normalize(data, max_level=max_level, dtype=dtype)
        expected = pd.DataFrame(
            {"id": pd.array([big, None], dtype="Int64"), "n.x": [1, 2]}
        )
        if all_columns:
            expected["n.x"] = expected["n.x"].astype("Int64")
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("max_level", [None, 1])
    def test_dtype_series_index(self, max_level):
        # GH#33414
        data = pd.Series([{"a": 1, "n": {"x": 1}}, {"n": {"x": 2}}], index=["p", "q"])
        result = pd.json_normalize(data, max_level=max_level, dtype={"a": "Int64"})
        expected = pd.DataFrame(
            {"a": pd.array([1, None], dtype="Int64"), "n.x": [1, 2]}, index=["p", "q"]
        )
        tm.assert_frame_equal(result, expected)

    def test_dtype_defaultdict_explicit_key(self):
        # GH#33414 a listed key beats the default, and the mapping is not modified
        dtype = defaultdict(lambda: "Int64", {"b": "float32"})
        result = pd.json_normalize([{"a": 1, "b": 2}], dtype=dtype)
        expected = pd.DataFrame(
            {"a": pd.array([1], dtype="Int64"), "b": np.array([2], dtype="float32")}
        )
        tm.assert_frame_equal(result, expected)
        assert dict(dtype) == {"b": "float32"}

    def test_dtype_record_path(self):
        # GH#33414 dict keys are the prefixed output names; unmatched keys ignored
        big = 2**53 + 1
        data = [
            {"k": big, "recs": [{"a": big}, {"a": None}]},
            {"k": None, "recs": [{"a": 1}]},
        ]
        dtype = {"r.a": "Int64", "m.k": "Int64", "a": "int8", "missing": "int8"}
        result = pd.json_normalize(
            data, "recs", meta=["k"], record_prefix="r.", meta_prefix="m.", dtype=dtype
        )
        expected = pd.DataFrame(
            {
                "r.a": pd.array([big, None, 1], dtype="Int64"),
                "m.k": pd.array([big, big, None], dtype="Int64"),
            }
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("dtype", [object, {"s": object, "k": object}])
    def test_dtype_object_keeps_strings_object(self, dtype):
        # GH#33414
        data = [{"k": "a", "recs": [{"s": "x"}, {"s": "y"}]}]
        result = pd.json_normalize(data, "recs", meta=["k"], dtype=dtype)
        expected = pd.DataFrame({"s": ["x", "y"], "k": ["a", "a"]}, dtype=object)
        tm.assert_frame_equal(result, expected)


class TestNestedToRecord:
    def test_flat_stays_flat(self):
        recs = [{"flat1": 1, "flat2": 2}, {"flat3": 3, "flat2": 4}]
        result = nested_to_record(recs)
        expected = recs
        assert result == expected

    def test_one_level_deep_flattens(self):
        data = {"flat1": 1, "dict1": {"c": 1, "d": 2}}

        result = nested_to_record(data)
        expected = {"dict1.c": 1, "dict1.d": 2, "flat1": 1}

        assert result == expected

    def test_nested_flattens(self):
        data = {
            "flat1": 1,
            "dict1": {"c": 1, "d": 2},
            "nested": {"e": {"c": 1, "d": 2}, "d": 2},
        }

        result = nested_to_record(data)
        expected = {
            "dict1.c": 1,
            "dict1.d": 2,
            "flat1": 1,
            "nested.d": 2,
            "nested.e.c": 1,
            "nested.e.d": 2,
        }

        assert result == expected

    def test_json_normalize_errors(self, missing_metadata):
        # GH14583:
        # If meta keys are not always present a new option to set
        # errors='ignore' has been implemented

        msg = (
            "Key 'name' not found. To replace missing values of "
            "'name' with np.nan, pass in errors='ignore'"
        )
        with pytest.raises(KeyError, match=msg):
            pd.json_normalize(
                data=missing_metadata,
                record_path="addresses",
                meta="name",
                errors="raise",
            )

    def test_missing_meta(self, missing_metadata):
        # GH25468
        # If metadata is nullable with errors set to ignore, the null values
        # should be numpy.nan values
        result = pd.json_normalize(
            data=missing_metadata, record_path="addresses", meta="name", errors="ignore"
        )
        ex_data = [
            [9562, "Morris St.", "Massillon", "OH", 44646, "Alice"],
            [8449, "Spring St.", "Elizabethton", "TN", 37643, np.nan],
        ]
        columns = ["number", "street", "city", "state", "zip", "name"]
        expected = pd.DataFrame(ex_data, columns=columns)
        tm.assert_frame_equal(result, expected)

    def test_missing_nested_meta(self):
        # GH44312
        # If errors="ignore" and nested metadata is null, we should return nan
        data = {"meta": "foo", "nested_meta": None, "value": [{"rec": 1}, {"rec": 2}]}
        result = pd.json_normalize(
            data,
            record_path="value",
            meta=["meta", ["nested_meta", "leaf"]],
            errors="ignore",
        )
        ex_data = [[1, "foo", np.nan], [2, "foo", np.nan]]
        columns = ["rec", "meta", "nested_meta.leaf"]
        expected = pd.DataFrame(ex_data, columns=columns).astype(
            {"nested_meta.leaf": object}
        )
        tm.assert_frame_equal(result, expected)

        # If errors="raise" and nested metadata is null, we should raise with the
        # key of the first missing level
        with pytest.raises(KeyError, match="'leaf' not found"):
            pd.json_normalize(
                data,
                record_path="value",
                meta=["meta", ["nested_meta", "leaf"]],
                errors="raise",
            )

    def test_missing_meta_multilevel_record_path_errors_raise(self, missing_metadata):
        # GH41876
        # Ensure errors='raise' works as intended even when a record_path of length
        # greater than one is passed in
        msg = (
            "Key 'name' not found. To replace missing values of "
            "'name' with np.nan, pass in errors='ignore'"
        )
        with pytest.raises(KeyError, match=msg):
            pd.json_normalize(
                data=missing_metadata,
                record_path=["previous_residences", "cities"],
                meta="name",
                errors="raise",
            )

    def test_missing_meta_multilevel_record_path_errors_ignore(self, missing_metadata):
        # GH41876
        # Ensure errors='ignore' works as intended even when a record_path of length
        # greater than one is passed in
        result = pd.json_normalize(
            data=missing_metadata,
            record_path=["previous_residences", "cities"],
            meta="name",
            errors="ignore",
        )
        ex_data = [
            ["Foo York City", "Alice"],
            ["Barmingham", np.nan],
        ]
        columns = ["city_name", "name"]
        expected = pd.DataFrame(ex_data, columns=columns)
        tm.assert_frame_equal(result, expected)

    def test_donot_drop_nonevalues(self):
        # GH21356
        data = [
            {"info": None, "author_name": {"first": "Smith", "last_name": "Appleseed"}},
            {
                "info": {"created_at": "11/08/1993", "last_updated": "26/05/2012"},
                "author_name": {"first": "Jane", "last_name": "Doe"},
            },
        ]
        result = nested_to_record(data)
        expected = [
            {
                "info": None,
                "author_name.first": "Smith",
                "author_name.last_name": "Appleseed",
            },
            {
                "author_name.first": "Jane",
                "author_name.last_name": "Doe",
                "info.created_at": "11/08/1993",
                "info.last_updated": "26/05/2012",
            },
        ]

        assert result == expected

    def test_nonetype_top_level_bottom_level(self):
        # GH21158: If inner level json has a key with a null value
        # make sure it does not do a new_d.pop twice and except
        data = {
            "id": None,
            "location": {
                "country": {
                    "state": {
                        "id": None,
                        "town.info": {
                            "id": None,
                            "region": None,
                            "x": 49.151580810546875,
                            "y": -33.148521423339844,
                            "z": 27.572303771972656,
                        },
                    }
                }
            },
        }
        result = nested_to_record(data)
        expected = {
            "id": None,
            "location.country.state.id": None,
            "location.country.state.town.info.id": None,
            "location.country.state.town.info.region": None,
            "location.country.state.town.info.x": 49.151580810546875,
            "location.country.state.town.info.y": -33.148521423339844,
            "location.country.state.town.info.z": 27.572303771972656,
        }
        assert result == expected

    def test_nonetype_multiple_levels(self):
        # GH21158: If inner level json has a key with a null value
        # make sure it does not do a new_d.pop twice and except
        data = {
            "id": None,
            "location": {
                "id": None,
                "country": {
                    "id": None,
                    "state": {
                        "id": None,
                        "town.info": {
                            "region": None,
                            "x": 49.151580810546875,
                            "y": -33.148521423339844,
                            "z": 27.572303771972656,
                        },
                    },
                },
            },
        }
        result = nested_to_record(data)
        expected = {
            "id": None,
            "location.id": None,
            "location.country.id": None,
            "location.country.state.id": None,
            "location.country.state.town.info.region": None,
            "location.country.state.town.info.x": 49.151580810546875,
            "location.country.state.town.info.y": -33.148521423339844,
            "location.country.state.town.info.z": 27.572303771972656,
        }
        assert result == expected

    @pytest.mark.parametrize(
        "max_level, expected",
        [
            (
                None,
                [
                    {
                        "CreatedBy.Name": "User001",
                        "Lookup.TextField": "Some text",
                        "Lookup.UserField.Id": "ID001",
                        "Lookup.UserField.Name": "Name001",
                        "Image.a": "b",
                    }
                ],
            ),
            (
                0,
                [
                    {
                        "CreatedBy": {"Name": "User001"},
                        "Lookup": {
                            "TextField": "Some text",
                            "UserField": {"Id": "ID001", "Name": "Name001"},
                        },
                        "Image": {"a": "b"},
                    }
                ],
            ),
            (
                1,
                [
                    {
                        "CreatedBy.Name": "User001",
                        "Lookup.TextField": "Some text",
                        "Lookup.UserField": {"Id": "ID001", "Name": "Name001"},
                        "Image.a": "b",
                    }
                ],
            ),
        ],
    )
    def test_with_max_level(self, max_level, expected):
        # GH23843: Enhanced JSON normalize
        max_level_test_input_data = [
            {
                "CreatedBy": {"Name": "User001"},
                "Lookup": {
                    "TextField": "Some text",
                    "UserField": {"Id": "ID001", "Name": "Name001"},
                },
                "Image": {"a": "b"},
            }
        ]
        output = nested_to_record(max_level_test_input_data, max_level=max_level)
        assert output == expected

    def test_with_large_max_level(self):
        # GH23843: Enhanced JSON normalize
        max_level = 100
        input_data = [
            {
                "CreatedBy": {
                    "user": {
                        "name": {"firstname": "Leo", "LastName": "Thomson"},
                        "family_tree": {
                            "father": {
                                "name": "Father001",
                                "father": {
                                    "Name": "Father002",
                                    "father": {
                                        "name": "Father003",
                                        "father": {"Name": "Father004"},
                                    },
                                },
                            }
                        },
                    }
                }
            }
        ]
        expected = [
            {
                "CreatedBy.user.name.firstname": "Leo",
                "CreatedBy.user.name.LastName": "Thomson",
                "CreatedBy.user.family_tree.father.name": "Father001",
                "CreatedBy.user.family_tree.father.father.Name": "Father002",
                "CreatedBy.user.family_tree.father.father.father.name": "Father003",
                "CreatedBy.user.family_tree.father.father.father.father.Name": "Father004",  # noqa: E501
            }
        ]
        output = nested_to_record(input_data, max_level=max_level)
        assert output == expected

    def test_series_non_zero_index(self):
        # GH 19020
        data = {
            0: {"id": 1, "name": "Foo", "elements": {"a": 1}},
            1: {"id": 2, "name": "Bar", "elements": {"b": 2}},
            2: {"id": 3, "name": "Baz", "elements": {"c": 3}},
        }
        s = pd.Series(data)
        s.index = [1, 2, 3]
        result = pd.json_normalize(s)
        expected = pd.DataFrame(
            {
                "id": [1, 2, 3],
                "name": ["Foo", "Bar", "Baz"],
                "elements.a": [1.0, np.nan, np.nan],
                "elements.b": [np.nan, 2.0, np.nan],
                "elements.c": [np.nan, np.nan, 3.0],
            },
            index=[1, 2, 3],
        )
        tm.assert_frame_equal(result, expected)

    def test_json_normalize_meta_string_validation(self):
        # GH 63019
        data = [{"a": 1, 12: "meta_value", "nested": [{"b": 2}]}]

        # Test non-string meta raises TypeError consistently
        with pytest.raises(TypeError, match="must be strings"):
            pd.json_normalize(data, meta=[12])

        with pytest.raises(TypeError, match="must be strings"):
            pd.json_normalize(data, record_path=["nested"], meta=[12])

    @pytest.mark.parametrize(
        "data, max_level, expected",
        [
            ({"top": {1.5: "x"}}, 1, {"top.1.5": "x"}),
            ({"top": {(1, 2): "x"}}, 1, {"top.(1, 2)": "x"}),
            ({"top": {1: {"a": "y"}}}, 1, {"top.1": {"a": "y"}}),
            ({"top": {1: {"a": "y"}}}, 2, {"top.1.a": "y"}),
        ],
    )
    def test_non_str_key_names(self, data, max_level, expected):
        # GH 71755
        assert nested_to_record(data, max_level=max_level) == expected

    def test_top_level_key_type_kept(self):
        # GH 71755
        result = nested_to_record({1: "x", "b": {"c": 1}})
        assert result == {1: "x", "b.c": 1}
        assert list(result) == [1, "b.c"]

    @pytest.mark.parametrize(
        "data, expected",
        [
            ({"a": {"b": 1}, "a.b": {"c": 2}}, {"a.b": 1, "a.b.c": 2}),
            ({"1": [], 1: {"a": 2}}, {"1": [], "1.a": 2}),
            ({"a": {"b": []}, "a.b": {}}, {"a.b": []}),
        ],
    )
    def test_name_collisions_keep_all_values(self, data, expected):
        # GH 71755
        assert nested_to_record(data) == expected
