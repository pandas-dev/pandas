import io
import json
import pathlib
import sys
from urllib.parse import (
    parse_qs,
    urlparse,
)

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import update_website_data as update


def test_github_pages_paginates_and_checks_incomplete_results(monkeypatch) -> None:
    pages = []

    def urlopen(request, timeout):
        page = int(parse_qs(urlparse(request.full_url).query)["page"][0])
        pages.append(page)
        items = list(range(100)) if page == 1 else [100]
        return io.BytesIO(
            json.dumps({"items": items, "incomplete_results": False}).encode()
        )

    monkeypatch.setattr(update.request, "urlopen", urlopen)
    assert list(update.github_pages("search/issues", q="test")) == list(range(101))
    assert pages == [1, 2]

    def incomplete(request, timeout):
        return io.BytesIO(b'{"items": [], "incomplete_results": true}')

    monkeypatch.setattr(update.request, "urlopen", incomplete)
    with pytest.raises(RuntimeError, match="incomplete results"):
        list(update.github_pages("search/issues", q="test"))


def test_update_releases_and_pdeps(tmp_path, monkeypatch) -> None:
    def github_pages(path, **params):
        if path.endswith("/releases"):
            return iter(
                [
                    {
                        "tag_name": "v3.1.2",
                        "published_at": "2026-11-30T18:03:38Z",
                        "prerelease": False,
                        "assets": [{"browser_download_url": "https://example.com/a"}],
                        "unused": "ignored",
                    }
                ]
            )
        assert (
            params["q"] == "is:pr is:open label:PDEP draft:false repo:pandas-dev/pandas"
        )
        return iter(
            [{"title": "PDEP-16: Example", "html_url": "https://example.com/pr"}]
        )

    monkeypatch.setattr(update, "github_pages", github_pages)
    monkeypatch.setattr(update, "DATA_PATH", tmp_path)
    update.update_releases()
    update.update_pdeps()
    releases = json.loads((tmp_path / "releases.json").read_text(encoding="utf-8"))
    assert releases == [
        {
            "tag_name": "v3.1.2",
            "published_at": "2026-11-30T18:03:38Z",
            "prerelease": False,
            "browser_download_url": "https://example.com/a",
        }
    ]
    assert json.loads((tmp_path / "pdeps.json").read_text(encoding="utf-8")) == {
        "items": [{"title": "PDEP-16: Example", "html_url": "https://example.com/pr"}]
    }


def test_update_maintainers_uses_config_and_deduplicates(tmp_path, monkeypatch) -> None:
    source = tmp_path / "doc" / "source"
    source.mkdir(parents=True)
    (source / "conf.py").write_text(
        "pandas_website_data = {'maintainers': "
        "{'active': ['person'], 'inactive': [], 'pandasstubs': ['person']}}",
        encoding="utf-8",
    )
    calls = []

    def urlopen(request, timeout):
        calls.append(request.full_url)
        return io.BytesIO(
            json.dumps(
                {
                    "name": "Person",
                    "login": "person",
                    "avatar_url": "https://example.com/avatar",
                    "html_url": "https://example.com/person",
                    "blog": "",
                    "ignored": 123,
                }
            ).encode()
        )

    monkeypatch.setattr(update, "ROOT", tmp_path)
    monkeypatch.setattr(update, "DATA_PATH", tmp_path)
    monkeypatch.setattr(update.request, "urlopen", urlopen)
    update.update_maintainers()
    assert calls == ["https://api.github.com/users/person"]
    assert json.loads((tmp_path / "maintainers.json").read_text(encoding="utf-8")) == {
        "person": {
            "name": "Person",
            "login": "person",
            "avatar_url": "https://example.com/avatar",
            "html_url": "https://example.com/person",
            "blog": "",
        }
    }
