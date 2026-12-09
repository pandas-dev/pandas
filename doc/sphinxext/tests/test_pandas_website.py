import datetime
import pathlib
import sys
from unittest.mock import (  # noqa: TID251
    mock_open,
    patch,
)

import pytest
import requests

sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
import make
from pandas_website import (
    Preprocessors,
    is_website_docname,
)


class MockResponse:
    def __init__(self, status_code: int, response: dict) -> None:
        self.status_code = status_code
        self._resp = response

    def json(self):
        return self._resp

    @staticmethod
    def raise_for_status() -> None:
        return


@pytest.fixture
def context() -> dict:
    return {
        "main": {"github_repo_url": "pandas-dev/pandas"},
        "target_path": "test_target_path",
    }


@pytest.fixture
def mock_response(monkeypatch, request) -> None:
    def mocked_resp(*args, **kwargs):
        status_code, response = request.param
        return MockResponse(status_code, response)

    monkeypatch.setattr(requests, "get", mocked_resp)


_releases_list = [
    {
        "prerelease": False,
        "published_at": "2024-01-19T03:34:05Z",
        "tag_name": "v1.5.6",
        "assets": None,
    },
    {
        "prerelease": False,
        "published_at": "2023-11-10T19:07:37Z",
        "tag_name": "v2.1.3",
        "assets": None,
    },
    {
        "prerelease": False,
        "published_at": "2023-08-30T13:24:32Z",
        "tag_name": "v2.1.0",
        "assets": None,
    },
    {
        "prerelease": False,
        "published_at": "2023-04-30T13:24:32Z",
        "tag_name": "v2.0.0",
        "assets": None,
    },
    {
        "prerelease": True,
        "published_at": "2023-01-19T03:34:05Z",
        "tag_name": "v1.5.3xd",
        "assets": None,
    },
    {
        "prerelease": False,
        "published_at": "2027-01-19T03:34:05Z",
        "tag_name": "v10.0.1",
        "assets": None,
    },
]


@pytest.mark.parametrize("mock_response", [(200, _releases_list)], indirect=True)
def test_web_preprocessor_creates_releases(mock_response, context) -> None:
    m = mock_open()
    with patch("builtins.open", m):
        context = Preprocessors.home_add_releases(context)
        release_versions = [release["name"] for release in context["releases"]]
        assert release_versions == ["10.0.1", "2.1.3", "2.0.0", "1.5.6"]


@pytest.mark.parametrize(
    "body, summary",
    [
        ("Some *text* in the post.", "Some text in the post."),
        (
            "word " * 28 + "joined\nwords tail excluded",
            "word " * 28 + "joined\nwords tail",
        ),
    ],
)
def test_web_preprocessor_blog_posts_from_rst(
    tmp_path: pathlib.Path, body: str, summary: str
) -> None:
    posts_path = tmp_path / "community" / "blog"
    posts_path.mkdir(parents=True)
    (posts_path / "my-post.rst").write_text(
        ":date: 2026-01-21\n"
        "\n"
        ".. raw:: html\n"
        "\n"
        "   <style>body { color: red; }</style>\n"
        "\n"
        "My post: a test\n"
        "===============\n"
        "\n"
        f"{body}\n",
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
    assert post["summary"] == summary


@pytest.mark.parametrize(
    "docname, expected",
    [
        ("about/team", True),
        ("community/blog/index", True),
        ("pdeps/0007-copy-on-write", True),
        ("getting_started", True),
        ("getting_started/index", False),
        ("development/contributing", False),
    ],
)
def test_is_website_docname(docname: str, expected: bool) -> None:
    assert is_website_docname(docname) is expected


def test_website_redirects(tmp_path: pathlib.Path, monkeypatch) -> None:
    source = tmp_path / "source"
    root = tmp_path / "root"
    build = tmp_path / "build"
    (source / "about").mkdir(parents=True)
    (source / "getting_started").mkdir()
    (source / "static").mkdir()
    (source / "about" / "team.rst").touch()
    (source / "getting_started.rst").touch()
    (source / "getting_started" / "index.rst").touch()
    root.mkdir()
    (root / "versions.json").write_text("{}", encoding="utf-8")
    (build / "html").mkdir(parents=True)
    for name in ("maintainers.json", "releases.json", "pdeps.json"):
        (build / "html" / name).touch()
    monkeypatch.setattr(make, "SOURCE_PATH", str(source))
    monkeypatch.setattr(make, "ROOT_PATH", str(root))
    monkeypatch.setattr(make, "BUILD_PATH", str(build))

    make.DocBuilder._build_site_root()

    redirects = build / "redirects"
    assert 'location.replace("/docs/about/team.html"' in (
        redirects / "about" / "team.html"
    ).read_text(encoding="utf-8")
    assert (redirects / "getting_started.html").exists()
    assert not (redirects / "getting_started" / "index.html").exists()


def test_roadmap_reads_rst_pdeps(tmp_path: pathlib.Path, monkeypatch) -> None:
    pdeps = tmp_path / "pdeps"
    pdeps.mkdir()
    (pdeps / "0001-example.rst").write_text(
        "PDEP-1: Example\n===============\n\n- Status: Accepted\n",
        encoding="utf-8",
    )
    (pdeps / "ignored.md").write_text("ignored", encoding="utf-8")
    (pdeps / "ignored.RST").write_text("ignored", encoding="utf-8")
    monkeypatch.setattr(
        requests, "get", lambda *args, **kwargs: MockResponse(200, {"items": []})
    )
    context = {
        "source_path": tmp_path,
        "target_path": tmp_path,
        "roadmap": {"pdeps_path": "pdeps"},
        "main": {"github_repo_url": "pandas-dev/pandas"},
    }

    result = Preprocessors.roadmap_pdeps(context)

    assert result["pdeps"]["Accepted"] == [
        {"title": "PDEP-1: Example", "url": "pdeps/0001-example.html"}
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
