import copy
from email.message import Message
import pathlib
import sys
from urllib import error

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import update_website_data as update


def profile(login: str) -> dict:
    return {
        "name": login.title(),
        "login": login,
        "avatar_url": f"https://example.com/{login}.png",
        "html_url": f"https://github.com/{login}",
        "blog": "",
    }


def valid_data() -> dict:
    active = [f"user{i}" for i in range(6)]
    users = [*active, "old", "stubs"]
    return {
        "maintainers": {
            "active": active,
            "inactive": ["old"],
            "pandasstubs": ["stubs"],
            "github_info": {user: profile(user) for user in users},
        },
        "latest_release": {
            "tag_name": "v1.0.0",
            "published_at": "2020-01-01T00:00:00Z",
            "browser_download_url": "https://example.com/pandas.tar.gz",
        },
        "pdeps": [{"title": "PDEP-16: Example", "html_url": "https://example.com"}],
    }


def test_github_headers_requires_token(monkeypatch) -> None:
    monkeypatch.delenv("GITHUB_TOKEN", raising=False)
    with pytest.raises(RuntimeError, match="GITHUB_TOKEN"):
        update.github_headers()
    monkeypatch.setenv("GITHUB_TOKEN", "abc")
    assert update.github_headers()["Authorization"] == "Bearer abc"


def test_github_pages_paginates_and_checks_incomplete_results(monkeypatch) -> None:
    calls = []

    def github_get(path, **params):
        calls.append(params["page"])
        items = list(range(100)) if params["page"] == 1 else [100]
        return {"items": items, "incomplete_results": False}

    monkeypatch.setattr(update, "github_get", github_get)
    assert list(update.github_pages("search/issues", q="test")) == list(range(101))
    assert calls == [1, 2]

    monkeypatch.setattr(
        update, "github_get", lambda *a, **k: {"items": [], "incomplete_results": True}
    )
    with pytest.raises(RuntimeError, match="incomplete results"):
        list(update.github_pages("search/issues", q="test"))


def test_keep_order() -> None:
    assert update.keep_order(["b", "a", "gone"], ["Z", "a", "b", "c"]) == [
        "b",
        "a",
        "c",
        "Z",
    ]


def test_fetch_team_reads_list_responses(monkeypatch) -> None:
    monkeypatch.setattr(
        update, "github_get", lambda path, **params: [{"login": "someone"}]
    )
    assert update.fetch_team(update.ACTIVE_TEAM) == ["someone"]


def test_build_data_takes_active_and_stubs_from_teams(monkeypatch) -> None:
    previous = {
        "maintainers": {
            "active": ["stays", "leaves"],
            "inactive": ["returns", "retired"],
            "pandasstubs": ["stub"],
        }
    }
    teams = {
        update.ACTIVE_TEAM: ["stays", "returns", "new"],
        update.PANDAS_STUBS_TEAM: ["stub", "stub2"],
    }
    monkeypatch.setattr(update, "fetch_team", teams.__getitem__)
    monkeypatch.setattr(update, "fetch_profile", profile)
    monkeypatch.setattr(update, "fetch_latest_release", lambda: "release")
    monkeypatch.setattr(update, "fetch_pdeps", lambda: ["pdeps"])

    data = update.build_data(previous)

    maintainers = data["maintainers"]
    assert maintainers["active"] == ["stays", "new", "returns"]
    assert maintainers["inactive"] == ["retired", "leaves"]
    assert maintainers["pandasstubs"] == ["stub", "stub2"]
    assert list(maintainers["github_info"]) == [
        "stays",
        "new",
        "returns",
        "retired",
        "leaves",
        "stub",
        "stub2",
    ]
    assert data["latest_release"] == "release"
    assert data["pdeps"] == ["pdeps"]


def release(tag: str, **overrides) -> dict:
    return {
        "tag_name": tag,
        "published_at": "2020-01-01T00:00:00Z",
        "prerelease": False,
        "draft": False,
        "assets": [{"browser_download_url": f"https://example.com/{tag}"}],
        **overrides,
    }


def test_fetch_latest_release_is_the_highest_stable_version(monkeypatch) -> None:
    releases = [
        release("v9.0.1", published_at="2030-01-01T00:00:00Z"),
        release("v11.0.0", draft=True, published_at=None, assets=[]),
        release("v11.0.0rc0", prerelease=True),
        release("v10.0.0"),
    ]
    monkeypatch.setattr(update, "github_get", lambda path, **params: releases)
    assert update.fetch_latest_release() == {
        "tag_name": "v10.0.0",
        "published_at": "2020-01-01T00:00:00Z",
        "browser_download_url": "https://example.com/v10.0.0",
    }


@pytest.mark.parametrize(
    "releases, message",
    [([], "no stable releases"), ([release("nightly")], "release tag nightly")],
)
def test_fetch_latest_release_rejects_unexpected_releases(
    monkeypatch, releases, message
) -> None:
    monkeypatch.setattr(update, "github_get", lambda path, **params: releases)
    with pytest.raises(ValueError, match=message):
        update.fetch_latest_release()


def test_github_get_names_the_failed_request(monkeypatch) -> None:
    def urlopen(req, timeout):
        raise error.HTTPError(req.full_url, 404, "Not Found", Message(), None)

    monkeypatch.setenv("GITHUB_TOKEN", "abc")
    monkeypatch.setattr(update.request, "urlopen", urlopen)
    with pytest.raises(error.HTTPError) as excinfo:
        update.github_get("users/gone")
    assert "users/gone" in excinfo.value.__notes__[0]
    # unclosed, its ResourceWarning can fail a later, unrelated test
    excinfo.value.close()


def test_validate_accepts_expected_data() -> None:
    update.validate(valid_data())


@pytest.mark.parametrize(
    "change, message",
    [
        (lambda d: d["maintainers"].update(active=[]), "active maintainers"),
        (lambda d: d["maintainers"].update(pandasstubs=[]), "pandas-stubs"),
        (lambda d: d["maintainers"]["github_info"].pop("old"), "profile for old"),
        (
            lambda d: d["latest_release"].update(browser_download_url=""),
            "download URL",
        ),
        (lambda d: d["pdeps"][0].update(title="Not a PDEP"), "PDEP title"),
    ],
)
def test_validate_rejects_unexpected_data(change, message) -> None:
    data = copy.deepcopy(valid_data())
    change(data)
    with pytest.raises(ValueError, match=message):
        update.validate(data)


def test_main_does_not_write_invalid_data(tmp_path, monkeypatch) -> None:
    data_file = tmp_path / "github_data.json"
    data_file.write_text("{}", encoding="utf-8")
    bad = valid_data()
    bad["maintainers"]["active"] = []
    monkeypatch.setattr(update, "DATA_FILE", data_file)
    monkeypatch.setattr(update, "build_data", lambda previous: bad)
    with pytest.raises(ValueError, match="Unexpected website data"):
        update.main()
    assert data_file.read_text(encoding="utf-8") == "{}"
