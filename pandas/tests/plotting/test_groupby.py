"""Test cases for GroupBy.plot"""

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm
from pandas.tests.plotting.common import (
    _check_axes_shape,
    _check_colors,
    _check_legend_labels,
    _check_legend_marker,
)

mpl = pytest.importorskip("matplotlib")


class TestDataFrameGroupByPlots:
    def test_series_groupby_plotting_nominally_works(self):
        n = 10
        weight = pd.Series(np.random.default_rng(2).normal(166, 20, size=n))
        gender = np.random.default_rng(2).choice(["male", "female"], size=n)

        weight.groupby(gender).plot()

    def test_series_groupby_plotting_nominally_works_hist(self):
        n = 10
        height = pd.Series(np.random.default_rng(2).normal(60, 10, size=n))
        gender = np.random.default_rng(2).choice(["male", "female"], size=n)
        height.groupby(gender).hist()

    def test_series_groupby_plotting_nominally_works_alpha(self):
        n = 10
        height = pd.Series(np.random.default_rng(2).normal(60, 10, size=n))
        gender = np.random.default_rng(2).choice(["male", "female"], size=n)
        # Regression test for GH8733
        height.groupby(gender).plot(alpha=0.5)

    def test_plotting_with_float_index_works(self):
        # GH 7025
        df = pd.DataFrame(
            {
                "def": [1, 1, 1, 2, 2, 2, 3, 3, 3],
                "val": np.random.default_rng(2).standard_normal(9),
            },
            index=[1.0, 2.0, 3.0, 1.0, 2.0, 3.0, 1.0, 2.0, 3.0],
        )

        df.groupby("def")["val"].plot()

    def test_plotting_with_float_index_works_apply(self):
        # GH 7025
        df = pd.DataFrame(
            {
                "def": [1, 1, 1, 2, 2, 2, 3, 3, 3],
                "val": np.random.default_rng(2).standard_normal(9),
            },
            index=[1.0, 2.0, 3.0, 1.0, 2.0, 3.0, 1.0, 2.0, 3.0],
        )
        df.groupby("def")["val"].apply(lambda x: x.plot())

    def test_hist_single_row(self):
        # GH10214
        bins = np.arange(80, 100 + 2, 1)
        df = pd.DataFrame({"Name": ["AAA", "BBB"], "ByCol": [1, 2], "Mark": [85, 89]})
        df["Mark"].hist(by=df["ByCol"], bins=bins)

    def test_hist_single_row_single_bycol(self):
        # GH10214
        bins = np.arange(80, 100 + 2, 1)
        df = pd.DataFrame({"Name": ["AAA"], "ByCol": [1], "Mark": [85]})
        df["Mark"].hist(by=df["ByCol"], bins=bins)

    def test_plot_submethod_works(self):
        df = pd.DataFrame(
            {"x": [1, 2, 3, 4, 5], "y": [1, 2, 3, 2, 1], "z": list("ababa")}
        )
        df.groupby("z").plot.scatter("x", "y")

    def test_plot_submethod_works_line(self):
        df = pd.DataFrame(
            {"x": [1, 2, 3, 4, 5], "y": [1, 2, 3, 2, 1], "z": list("ababa")}
        )
        df.groupby("z")["x"].plot.line()

    def test_plot_kwargs(self):
        df = pd.DataFrame(
            {"x": [1, 2, 3, 4, 5], "y": [1, 2, 3, 2, 1], "z": list("ababa")}
        )

        res = df.groupby("z").plot(kind="scatter", x="x", y="y")
        # check that a scatter plot is effectively plotted: the axes should
        # contain a PathCollection from the scatter plot (GH11805)
        assert len(res["a"].collections) == 1

    def test_groupby_scatter_color_cycle(self):
        # GH#59846
        df = pd.DataFrame({"x": range(6), "y": range(6), "group": list("aabbcc")})
        _, ax = mpl.pyplot.subplots()
        colors = ["red", "green", "blue"]
        ax.set_prop_cycle(color=colors)

        df.groupby("group").plot(x="x", y="y", kind="scatter", ax=ax)

        _check_colors(ax.collections, facecolors=colors)

    def test_plot_kwargs_scatter(self):
        df = pd.DataFrame(
            {"x": [1, 2, 3, 4, 5], "y": [1, 2, 3, 2, 1], "z": list("ababa")}
        )
        res = df.groupby("z").plot.scatter(x="x", y="y")
        assert len(res["a"].collections) == 1

    @pytest.mark.parametrize("column, expected_axes_num", [(None, 2), ("b", 1)])
    def test_groupby_hist_frame_with_legend(self, column, expected_axes_num):
        # GH 6279 - DataFrameGroupBy histogram can have a legend
        expected_layout = (1, expected_axes_num)
        expected_labels = column or [["a"], ["b"]]

        index = pd.Index(15 * ["1"] + 15 * ["2"], name="c")
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((30, 2)),
            index=index,
            columns=["a", "b"],
        )
        g = df.groupby("c")

        for axes in g.hist(legend=True, column=column):
            _check_axes_shape(axes, axes_num=expected_axes_num, layout=expected_layout)
            for ax, expected_label in zip(axes[0], expected_labels, strict=True):
                _check_legend_labels(ax, expected_label)

    @pytest.mark.parametrize("column", [None, "b"])
    def test_groupby_hist_frame_with_legend_raises(self, column):
        # GH 6279 - DataFrameGroupBy histogram with legend and label raises
        index = pd.Index(15 * ["1"] + 15 * ["2"], name="c")
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((30, 2)),
            index=index,
            columns=["a", "b"],
        )
        g = df.groupby("c")

        with pytest.raises(ValueError, match="Cannot use both legend and label"):
            g.hist(legend=True, column=column, label="d")

    def test_groupby_hist_series_with_legend(self):
        # GH 6279 - SeriesGroupBy histogram can have a legend
        index = pd.Index(15 * ["1"] + 15 * ["2"], name="c")
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((30, 2)),
            index=index,
            columns=["a", "b"],
        )
        g = df.groupby("c")

        for ax in g["a"].hist(legend=True):
            _check_axes_shape(ax, axes_num=1, layout=(1, 1))
            _check_legend_labels(ax, ["1", "2"])

    def test_groupby_plot_series_with_legend(self):
        # GH#41090 - legend labels are the group keys, with no reliance on
        #  the name attribute being pinned to the group key as a side effect
        index = pd.Index(15 * ["1"] + 15 * ["2"], name="c")
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((30, 2)),
            index=index,
            columns=["a", "b"],
        )

        axes = df.groupby("c")["a"].plot(legend=True)
        _check_legend_labels(axes.iloc[0], ["1", "2"])

    @pytest.mark.parametrize(
        "method, args, kwargs",
        [
            ("box", (), {}),
            ("__call__", (), {"kind": "box"}),
        ],
    )
    @pytest.mark.parametrize("explicit_ax", [False, True])
    def test_groupby_plot_series_box(self, method, args, kwargs, explicit_ax):
        # GH#33059
        ser = pd.Series([1, 2, 3, 4, 5, 6], index=[1, 1, 2, 2, 3, 3])
        _, ax = mpl.pyplot.subplots()
        kwds = dict(kwargs, ax=ax) if explicit_ax else kwargs
        result = getattr(ser.groupby(level=0).plot, method)(*args, **kwds)

        if explicit_ax:
            assert all(group_ax is ax for group_ax in result)
        else:
            assert len({group_ax.figure for group_ax in result}) == 3
            assert all(group_ax is not ax for group_ax in result)
            assert [a.get_xticklabels()[0].get_text() for a in result] == [
                "1",
                "2",
                "3",
            ]

    @pytest.mark.parametrize("method", ["box", "__call__"])
    def test_groupby_plot_series_custom_accessor(self, method):
        # GH#33059
        class CustomPlot:
            def __init__(self, obj):
                self.obj = obj

            def box(self):
                return self.obj.sum()

            def __call__(self, *, kind):
                return self.box()

        class CustomSeries(pd.Series):
            _constructor = property(lambda self: CustomSeries)
            plot = pd.api.extensions.Accessor("plot", CustomPlot)

        ser = CustomSeries([1, 2, 3, 4])
        plot = ser.groupby([0, 0, 1, 1]).plot
        result = plot.box() if method == "box" else plot(kind="box")
        assert result.tolist() == [3, 7]

    def test_groupby_plot_series_legend_markers(self):
        # GH#9920 - every group's legend entry keeps its marker
        df = pd.DataFrame({"x": [2, 3, 2, 3, 2, 3], "key": [1, 2, 1, 2, 1, 2]})

        axes = df.groupby("key")["x"].plot(style="*", legend=True)
        _check_legend_labels(axes.iloc[0], ["1", "2"])
        _check_legend_marker(axes.iloc[0], expected_markers=["*", "*"])

    def test_groupby_plot_line_once_per_group(self):
        # GH#14486 - each group is plotted once, so one line and legend entry each
        df = pd.DataFrame({"x": [1, 2, 3, 4], "y": [5, 6, 7, 8], "k": [1, 1, 2, 2]})
        _, ax = mpl.pyplot.subplots()

        df.groupby("k").plot.line(x="x", y="y", ax=ax, legend=True)
        assert len(ax.get_lines()) == 2
        _check_legend_labels(ax, ["y", "y"])

    def test_groupby_plot_each_group_own_data(self):
        # GH#11434 - each group gets its own axes holding only that group's data
        df = pd.DataFrame({"x": [1, 2, 3, 4], "y": [5, 6, 7, 8], "k": [1, 1, 2, 2]})

        res = df.groupby("k").plot(x="x", y="y")
        assert res.iloc[0] is not res.iloc[1]
        for key, ax in res.items():
            lines = ax.get_lines()
            assert len(lines) == 1
            expected = df[df["k"] == key]
            tm.assert_numpy_array_equal(lines[0].get_xdata(), expected["x"].to_numpy())
            tm.assert_numpy_array_equal(lines[0].get_ydata(), expected["y"].to_numpy())

    def test_groupby_hist_series_with_legend_raises(self):
        # GH 6279 - SeriesGroupBy histogram with legend and label raises
        index = pd.Index(15 * ["1"] + 15 * ["2"], name="c")
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((30, 2)),
            index=index,
            columns=["a", "b"],
        )
        g = df.groupby("c")

        with pytest.raises(ValueError, match="Cannot use both legend and label"):
            g.hist(legend=True, label="d")

    def test_plot_kwargs_scatter_legend_labels(self):
        # https://github.com/pandas-dev/pandas/pull/66027
        df = pd.DataFrame(
            {
                "x": [1, 2, 3, 4, 5],
                "y": [1, 2, 3, 2, 1],
                "z": list("ababa"),
            }
        )

        res = df.groupby("z").plot.scatter(
            x="x",
            y="y",
            legend=True,
        )

        _check_legend_labels(res["a"], ["a"])
        _check_legend_labels(res["b"], ["b"])

    def test_plot_kwargs_scatter_no_legend(self):
        # https://github.com/pandas-dev/pandas/pull/66027
        df = pd.DataFrame(
            {
                "x": [1, 2, 3, 4, 5],
                "y": [1, 2, 3, 2, 1],
                "z": list("ababa"),
            }
        )

        res = df.groupby("z").plot.scatter(
            x="x",
            y="y",
            legend=False,
        )

        assert res["a"].get_legend() is None
        assert res["b"].get_legend() is None

    @pytest.mark.parametrize(
        "method, args, kwargs",
        [
            ("__call__", (), {}),
            ("__call__", ("x", "y"), {"kind": "bar"}),
            ("line", (), {}),
            ("scatter", ("x", "y"), {"legend": True}),
        ],
    )
    def test_groupby_plot_frame_title_is_group_key(self, method, args, kwargs):
        # GH#12452
        df = pd.DataFrame({"x": [1, 2, 3, 4], "y": [4, 3, 2, 1], "z": list("abab")})
        res = getattr(df.groupby("z").plot, method)(*args, **kwargs)
        assert [ax.get_title() for ax in res] == ["a", "b"]

    def test_groupby_plot_frame_title_subplots(self):
        # GH#12452 with subplots the group key becomes the figure title
        df = pd.DataFrame({"x": [1, 2, 3, 4], "z": [0, 0, 1, 1], "w": list("aabb")})
        res = df.groupby(["z", "w"]).plot(subplots=True)
        assert [axes[0].figure.get_suptitle() for axes in res] == ["(0, a)", "(1, b)"]

    @pytest.mark.parametrize(
        "call, expected",
        [
            (lambda gb: gb.plot(title="T"), "T"),
            (lambda gb: gb.plot(title=None), ""),
            (lambda gb: gb.plot(ax=mpl.pyplot.subplots()[1]), ""),
            (lambda gb: gb.plot("x", "y", "line", mpl.pyplot.subplots()[1]), ""),
            (lambda gb: gb["x"].plot(), ""),
        ],
        ids=["title", "title_none", "ax", "positional_ax", "series"],
    )
    def test_groupby_plot_title_not_defaulted(self, call, expected):
        # GH#12452 no group-key title when the user set one or groups share axes
        df = pd.DataFrame({"x": [1, 2, 3, 4], "y": [4, 3, 2, 1], "z": list("abab")})
        res = call(df.groupby("z"))
        assert [ax.get_title() for ax in res] == [expected, expected]

    @pytest.mark.parametrize("kind", ["line", "bar", "area", "hist", "box", "kde"])
    def test_groupby_plot_excludes_grouping_column(self, kind):
        # GH#22069 like apply, each group's plot leaves out the grouping column;
        #  for kde that constant column raised LinAlgError
        if kind == "kde":
            pytest.importorskip("scipy")
        df = pd.DataFrame({"x": [1.0, 3, 2, 5], "y": [4.0, 1, 3, 2], "g": [1, 1, 2, 2]})
        res = df.groupby("g").plot(kind=kind)
        for ax in res:
            if kind == "box":
                labels = [label.get_text() for label in ax.get_xticklabels()]
                assert labels == ["x", "y"]
            else:
                _check_legend_labels(ax, ["x", "y"])

    def test_groupby_hist_excludes_grouping_column(self):
        # GH#22069
        df = pd.DataFrame({"x": [1.0, 3, 2, 5], "y": [4.0, 1, 3, 2], "g": [1, 1, 2, 2]})
        res = df.groupby("g").hist()
        for axes in res:
            assert sorted(ax.get_title() for ax in axes.ravel()) == ["x", "y"]

    def test_groupby_plot_pie_string_grouping_column(self):
        # GH#22069 the string grouping column made pie raise TypeError
        df = pd.DataFrame({"x": [1.0, 2, 3, 4], "y": [2.0, 3, 4, 5], "g": list("aabb")})
        res = df.groupby("g").plot.pie(subplots=True)
        assert [len(axes) for axes in res] == [2, 2]

    @pytest.mark.parametrize(
        "call",
        [lambda gb: gb.plot(x=1, y=2), lambda gb: gb.plot(1, 2)],
        ids=["keyword", "positional"],
    )
    def test_groupby_plot_positions_include_grouping_column(self, call):
        # GH#22069 columns are not dropped when the call refers to them, so
        #  positions still count the grouping column
        df = pd.DataFrame({"g": [1, 1, 2, 2], "x": [1.0, 3, 2, 5], "y": [4.0, 1, 3, 2]})
        res = call(df.groupby("g"))
        for ax in res:
            assert ax.get_xlabel() == "x"
            _check_legend_labels(ax, ["y"])

    @pytest.mark.parametrize(
        "call",
        [
            lambda gb: gb.plot(subplots=True, ax=mpl.pyplot.subplots(1, 3)[1]),
            lambda gb: gb.hist(ax=mpl.pyplot.subplots(1, 3)[1]),
            lambda gb: gb.plot(subplots=True, title=["X", "Y", "G"]),
        ],
        ids=["plot_ax", "hist_ax", "title"],
    )
    def test_groupby_plot_per_column_args_include_grouping_column(self, call):
        # GH#22069 per-column sequences are sized to every column, so the
        #  grouping column is kept
        df = pd.DataFrame({"x": [1.0, 3, 2, 5], "y": [4.0, 1, 3, 2], "g": [1, 1, 2, 2]})
        for axes in call(df.groupby("g")):
            assert len(axes) == 3

    @pytest.mark.parametrize("kwarg", ["positions", "widths"])
    def test_groupby_plot_box_per_column_args_include_grouping_column(self, kwarg):
        # GH#22069
        df = pd.DataFrame({"x": [1.0, 3, 2, 5], "y": [4.0, 1, 3, 2], "g": [1, 1, 2, 2]})
        res = df.groupby("g").plot.box(**{kwarg: [0.1, 0.2, 0.3]})
        for ax in res:
            labels = [label.get_text() for label in ax.get_xticklabels()]
            assert labels == ["x", "y", "g"]

    @pytest.mark.parametrize("method", ["plot", "hist"])
    def test_groupby_plot_only_grouping_columns(self, method):
        # GH#22069 with nothing else to plot, the grouping columns are kept
        df = pd.DataFrame({"g": [1, 1, 2, 2], "h": [1, 2, 1, 2]})
        res = getattr(df.groupby(["g", "h"]), method)()
        assert len(res) == 4

    def test_series_groupby_plot_secondary_y_group_key(self):
        # GH#13041 secondary_y names a group, not each group's column
        ser = pd.Series([1, 2, 3, 4], name="v")
        with tm.assert_produces_warning(None):
            res = ser.groupby(np.array(["A", "A", "B", "B"])).plot(secondary_y="B")
        assert not hasattr(res["A"], "left_ax")
        assert hasattr(res["B"], "left_ax")
