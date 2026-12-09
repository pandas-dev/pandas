import datetime
import json
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from pandas_website import Preprocessors

_releases_list = [
    {
        "prerelease": False,
        "published_at": "2024-01-19T03:34:05Z",
        "tag_name": "v1.5.6",
        "browser_download_url": "",
    },
    {
        "prerelease": False,
        "published_at": "2023-11-10T19:07:37Z",
        "tag_name": "v2.1.3",
        "browser_download_url": "",
    },
    {
        "prerelease": False,
        "published_at": "2023-08-30T13:24:32Z",
        "tag_name": "v2.1.0",
        "browser_download_url": "",
    },
    {
        "prerelease": False,
        "published_at": "2023-04-30T13:24:32Z",
        "tag_name": "v2.0.0",
        "browser_download_url": "",
    },
    {
        "prerelease": True,
        "published_at": "2023-01-19T03:34:05Z",
        "tag_name": "v1.5.3xd",
        "browser_download_url": "",
    },
    {
        "prerelease": False,
        "published_at": "2027-01-19T03:34:05Z",
        "tag_name": "v10.0.1",
        "browser_download_url": "",
    },
]


def test_web_preprocessor_creates_releases(tmp_path: pathlib.Path) -> None:
    data_path = tmp_path / "_website_data"
    data_path.mkdir()
    (data_path / "releases.json").write_text(
        json.dumps(_releases_list), encoding="utf-8"
    )
    context = Preprocessors.home_add_releases({"source_path": tmp_path / "source"})
    release_versions = [release["name"] for release in context["releases"]]
    assert release_versions == ["10.0.1", "2.1.3", "2.0.0", "1.5.6"]


def test_web_preprocessor_uses_cached_maintainers(tmp_path) -> None:
    source_path = tmp_path / "source"
    target_path = tmp_path / "html"
    cache_path = tmp_path / "_website_data"
    source_path.mkdir()
    target_path.mkdir()
    cache_path.mkdir()
    (cache_path / "maintainers.json").write_text(
        '{"mroeschke":{"name":"Matthew Roeschke","login":"mroeschke",'
        '"avatar_url":"https://example.com/avatar","html_url":"https://github.com/mroeschke",'
        '"blog":""}}',
        encoding="utf-8",
    )
    context = {
        "main": {"github_repo_url": "pandas-dev/pandas"},
        "source_path": source_path,
        "target_path": target_path,
        "maintainers": {
            "active": ["mroeschke"],
            "inactive": [],
            "pandasstubs": [],
        },
    }

    context = Preprocessors.maintainers_add_info(context)

    assert context["maintainers"]["github_info"]["mroeschke"]["name"] == (
        "Matthew Roeschke"
    )
    context["maintainers"]["active"].append("new-maintainer")
    with pytest.raises(ValueError, match="new-maintainer"):
        Preprocessors.maintainers_add_info(context)


def test_web_preprocessor_uses_cached_releases(tmp_path) -> None:
    source_path = tmp_path / "source"
    target_path = tmp_path / "html"
    cache_path = tmp_path / "_website_data"
    source_path.mkdir()
    target_path.mkdir()
    cache_path.mkdir()
    (cache_path / "releases.json").write_text(
        '[{"tag_name":"v3.1.2","published_at":"2026-11-30T18:03:38Z",'
        '"prerelease":false,"browser_download_url":"https://example.com/pandas.tar.gz"}]',
        encoding="utf-8",
    )
    context = {
        "main": {"github_repo_url": "pandas-dev/pandas"},
        "source_path": source_path,
        "target_path": target_path,
    }

    context = Preprocessors.home_add_releases(context)

    assert [release["name"] for release in context["releases"]] == ["3.1.2"]


def test_web_preprocessor_uses_cached_pdeps(tmp_path) -> None:
    source_path = tmp_path / "source"
    target_path = tmp_path / "html"
    cache_path = tmp_path / "_website_data"
    pdeps_path = source_path / "pdeps"
    pdeps_path.mkdir(parents=True)
    target_path.mkdir()
    cache_path.mkdir()
    (cache_path / "pdeps.json").write_text(
        '{"items":[{"title":"PDEP-16: Consistent missing value handling",'
        '"html_url":"https://github.com/pandas-dev/pandas/pull/58988"}]}',
        encoding="utf-8",
    )
    context = {
        "main": {"github_repo_url": "pandas-dev/pandas"},
        "source_path": source_path,
        "target_path": target_path,
        "roadmap": {"pdeps_path": "pdeps"},
    }

    context = Preprocessors.roadmap_pdeps(context)

    assert context["pdeps"]["Under discussion"] == [
        {
            "title": "PDEP-16: Consistent missing value handling",
            "url": "https://github.com/pandas-dev/pandas/pull/58988",
        }
    ]


def test_site_root_contains_website_data(tmp_path, monkeypatch) -> None:
    sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
    import make
    from make import DocBuilder

    doc_path = tmp_path / "doc"
    source_path = doc_path / "source"
    root_path = doc_path / "root"
    data_path = doc_path / "_website_data"
    build_path = doc_path / "build"
    (source_path / "static").mkdir(parents=True)
    root_path.mkdir()
    data_path.mkdir()
    (root_path / "versions.json").write_text("[]", encoding="utf-8")
    for filename in ("maintainers.json", "releases.json", "pdeps.json"):
        (data_path / filename).write_text('{"test": true}', encoding="utf-8")
    monkeypatch.setattr(make, "DOC_PATH", str(doc_path))
    monkeypatch.setattr(make, "SOURCE_PATH", str(source_path))
    monkeypatch.setattr(make, "ROOT_PATH", str(root_path))
    monkeypatch.setattr(make, "BUILD_PATH", str(build_path))
    DocBuilder._build_site_root()
    for filename in ("maintainers.json", "releases.json", "pdeps.json"):
        assert json.loads((build_path / "root" / filename).read_text()) == {
            "test": True
        }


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
