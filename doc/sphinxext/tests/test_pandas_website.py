import datetime
import json
import pathlib
import sys
import time
from types import SimpleNamespace

import feedparser
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
import make
from pandas_website import (
    Preprocessors,
    copy_static,
    note_data_dependency,
)


def write_github_data(tmp_path: pathlib.Path, **data) -> dict:
    """Write ``doc/github_data.json`` next to ``tmp_path / "source"``."""
    (tmp_path / "github_data.json").write_text(json.dumps(data), encoding="utf-8")
    return {"source_path": tmp_path / "source"}


def test_web_preprocessor_adds_latest_release(tmp_path: pathlib.Path) -> None:
    latest_release = {
        "tag_name": "v3.1.2",
        "published_at": "2026-01-19T03:34:05Z",
        "browser_download_url": "https://example.com/pandas.tar.gz",
    }
    context = write_github_data(tmp_path, latest_release=latest_release)
    context = Preprocessors.home_add_latest_release(context)
    assert context["latest_release"] == {
        "name": "3.1.2",
        "published": datetime.datetime(2026, 1, 19, 3, 34, 5),
        "url": "https://example.com/pandas.tar.gz",
    }


def test_web_preprocessor_reads_maintainers(tmp_path: pathlib.Path) -> None:
    maintainers = {
        "active": ["mroeschke"],
        "inactive": [],
        "pandasstubs": [],
        "github_info": {"mroeschke": {"name": "Matthew Roeschke"}},
    }
    context = write_github_data(tmp_path, maintainers=maintainers)
    context = Preprocessors.maintainers_add_info(context)
    assert context["maintainers"] == maintainers


def test_web_preprocessor_requires_maintainer_profiles(
    tmp_path: pathlib.Path,
) -> None:
    maintainers = {
        "active": [],
        "inactive": ["hand-added"],
        "pandasstubs": [],
        "github_info": {},
    }
    context = write_github_data(tmp_path, maintainers=maintainers)
    with pytest.raises(ValueError, match="hand-added"):
        Preprocessors.maintainers_add_info(context)


def test_web_preprocessor_rejects_active_and_inactive_maintainers(
    tmp_path: pathlib.Path,
) -> None:
    maintainers = {
        "active": ["both"],
        "inactive": ["both"],
        "pandasstubs": [],
        "github_info": {"both": {}},
    }
    context = write_github_data(tmp_path, maintainers=maintainers)
    with pytest.raises(ValueError, match="both active and inactive"):
        Preprocessors.maintainers_add_info(context)


def test_web_preprocessor_adds_open_pdeps(tmp_path: pathlib.Path) -> None:
    (tmp_path / "source" / "pdeps").mkdir(parents=True)
    pdeps = [
        {
            "title": "PDEP-16: Consistent missing value handling",
            "html_url": "https://github.com/pandas-dev/pandas/pull/58988",
        }
    ]
    context = write_github_data(tmp_path, pdeps=pdeps)
    context["roadmap"] = {"pdeps_path": "pdeps"}

    context = Preprocessors.roadmap_pdeps(context)

    assert context["pdeps"]["Under discussion"] == [
        {
            "title": "PDEP-16: Consistent missing value handling",
            "url": "https://github.com/pandas-dev/pandas/pull/58988",
        }
    ]


def test_web_preprocessor_blog_posts_from_front_matter(tmp_path: pathlib.Path) -> None:
    posts_path = tmp_path / "community" / "blog"
    posts_path.mkdir(parents=True)
    (posts_path / "my-post.md").write_text(
        "---\n"
        "title: 'My post: a test'\n"
        "date: 2026-01-21\n"
        "---\n"
        "\n"
        "# My post: a test\n"
        "\n"
        "Some *text* in the post.\n",
        encoding="utf-8",
    )
    context = {
        "source_path": tmp_path,
        "blog": {
            "posts_path": "community/blog",
            "author": "pandas team",
            "feed_name": "pandas blog",
            "feed": [],
            "num_posts": 10,
        },
    }
    context = Preprocessors.blog_add_posts(context)
    (post,) = context["blog"]["posts"]
    assert post["title"] == "My post: a test"
    assert post["published"] == datetime.datetime(2026, 1, 21)
    assert post["link"] == "community/blog/my-post.html"
    assert post["summary"].strip() == "Some text in the post."


def test_website_root_copies_static_images(tmp_path: pathlib.Path, monkeypatch) -> None:
    source = tmp_path / "source"
    root = tmp_path / "root"
    build = tmp_path / "build"
    (source / "_static" / "img").mkdir(parents=True)
    (source / "_static" / "img" / "pandas.svg").write_bytes(b"logo")
    root.mkdir()
    (root / "versions.json").write_text("{}", encoding="utf-8")
    monkeypatch.setattr(make, "SOURCE_PATH", str(source))
    monkeypatch.setattr(make, "ROOT_PATH", str(root))
    monkeypatch.setattr(make, "BUILD_PATH", str(build))

    make.DocBuilder._build_site_root()

    assert (build / "root" / "static" / "img" / "pandas.svg").read_bytes() == b"logo"


@pytest.mark.parametrize("suffix, depends", [(".md", True), (".rst", False)])
def test_website_pages_depend_on_github_data(
    tmp_path: pathlib.Path, suffix: str, depends: bool
) -> None:
    dependencies: list[pathlib.Path] = []
    env = SimpleNamespace(
        docname="page",
        doc2path=lambda docname: pathlib.Path(docname + suffix),
        note_dependency=dependencies.append,
    )
    app = SimpleNamespace(env=env, srcdir=tmp_path / "source")

    note_data_dependency(app, None)

    assert dependencies == ([tmp_path / "github_data.json"] if depends else [])


def test_copy_static(tmp_path: pathlib.Path) -> None:
    source = tmp_path / "source"
    output = tmp_path / "output"
    (source / "_static" / "img" / "books").mkdir(parents=True)
    (source / "_static" / "img" / "books" / "book.gif").write_bytes(b"book")
    app = SimpleNamespace(
        srcdir=source, outdir=output, builder=SimpleNamespace(format="html")
    )

    copy_static(app, None)

    assert (output / "static" / "img" / "books" / "book.gif").read_bytes() == b"book"


@pytest.mark.skipif(not hasattr(time, "tzset"), reason="requires time.tzset")
@pytest.mark.parametrize("timezone", ["UTC", "EST5EDT"])
def test_web_preprocessor_blog_feed_dates_are_utc(
    tmp_path: pathlib.Path, monkeypatch, timezone: str
) -> None:
    posts_path = tmp_path / "blog"
    posts_path.mkdir()
    (posts_path / "local.md").write_text(
        "---\ntitle: Local post\ndate: 2024-07-20\n---\n# Local post\n",
        encoding="utf-8",
    )
    feed = feedparser.parse(
        """\
<rss version="2.0"><channel><title>Feed</title>
<item><title>Summer</title><link>https://example.com/summer</link>
<description>Summer post</description>
<pubDate>Fri, 19 Jul 2024 20:30:00 -0400</pubDate></item>
<item><title>Winter</title><link>https://example.com/winter</link>
<description>Winter post</description>
<pubDate>Sat, 20 Jan 2024 00:30:00 GMT</pubDate></item>
</channel></rss>
"""
    )
    context = {
        "source_path": tmp_path,
        "blog": {
            "posts_path": "blog",
            "author": "pandas team",
            "feed_name": "pandas blog",
            "feed": ["https://example.com/feed"],
            "num_posts": 10,
        },
    }
    try:
        with monkeypatch.context() as m:
            m.setenv("TZ", timezone)
            time.tzset()
            m.setattr(feedparser, "parse", lambda url: feed)
            posts = Preprocessors.blog_add_posts(context)["blog"]["posts"]
    finally:
        time.tzset()

    assert [(post["title"], post["published"]) for post in posts] == [
        ("Summer", datetime.datetime(2024, 7, 20, 0, 30)),
        ("Local post", datetime.datetime(2024, 7, 20)),
        ("Winter", datetime.datetime(2024, 1, 20, 0, 30)),
    ]


def test_legacy_heading_ids() -> None:
    # ids of the headings in the pages previously generated with Python-Markdown,
    # kept so links to sections of the website pages keep working
    from pandas_website import _legacy_heading_id

    used_ids: set[str] = set()
    titles = [
        "Sponsors",
        "Highlights of pandas 3.0",
        "1. Dedicated string data type by default",
        "PDEP-7: Consistent copy/view semantics in pandas with Copy-on-Write",
        "Sponsors",
        "Sponsors",
    ]
    assert [_legacy_heading_id(title, used_ids) for title in titles] == [
        "sponsors",
        "highlights-of-pandas-30",
        "1-dedicated-string-data-type-by-default",
        "pdep-7-consistent-copyview-semantics-in-pandas-with-copy-on-write",
        "sponsors_1",
        "sponsors_2",
    ]
