"""
Refresh ``doc/github_data.json``, the GitHub data used by the website pages.

The documentation build reads that file instead of calling the GitHub API. It's
refreshed weekly by the "Update website data" workflow, which runs this script. The
active maintainers and the ``pandas-stubs`` maintainers come from the members of the
``pandas-core`` and ``pandas-stubs-team`` teams of the pandas-dev organization.
Inactive maintainers aren't a team: those who leave ``pandas-core`` are added to
that list in the JSON file, which can also be edited by hand. Running this script
adds the profile of a login added by hand, which the documentation build needs.

``GITHUB_TOKEN`` must be set, and it needs permission to read the organization's
teams (the token that GitHub Actions provides by default can't).

Nothing is written unless the new data passes the sanity checks in ``validate``.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import re
from typing import Any
from urllib import (
    error,
    request,
)
from urllib.parse import urlencode

ROOT = Path(__file__).resolve().parents[1]
DATA_FILE = ROOT / "doc" / "github_data.json"
ORG = "pandas-dev"
REPO = f"{ORG}/pandas"
ACTIVE_TEAM = "pandas-core"
PANDAS_STUBS_TEAM = "pandas-stubs-team"
PROFILE_KEYS = ("name", "login", "avatar_url", "html_url", "blog")
# name and blog are optional on GitHub profiles
REQUIRED_PROFILE_KEYS = ("login", "avatar_url", "html_url")

MIN_ACTIVE_MAINTAINERS = 5


def github_headers() -> dict[str, str]:
    """The headers for GitHub API requests, which need a token to read teams."""
    token = os.environ.get("GITHUB_TOKEN")
    if not token:
        raise RuntimeError(
            "GITHUB_TOKEN is not set; it's needed to read the organization teams."
        )
    return {"Accept": "application/vnd.github+json", "Authorization": f"Bearer {token}"}


def github_get(path: str, **params: Any) -> Any:
    """The decoded JSON response of a GET request to the GitHub API."""
    url = f"https://api.github.com/{path}?{urlencode(params)}"
    req = request.Request(url, headers=github_headers())
    try:
        with request.urlopen(req, timeout=30) as response:  # noqa: TID251
            return json.load(response)
    except error.HTTPError as err:
        # the message doesn't say what was requested, such as a renamed account
        err.add_note(f"Requested {url}")
        raise


def github_pages(path: str, **params: str):
    """The items of all the pages of a GitHub API list or search endpoint."""
    page = 1
    while True:
        data = github_get(path, **params, per_page=100, page=page)
        if isinstance(data, dict):
            if data["incomplete_results"]:
                raise RuntimeError("GitHub search returned incomplete results")
            items = data["items"]
        else:
            items = data
        yield from items
        if len(items) < 100:
            break
        page += 1


def fetch_team(slug: str) -> list[str]:
    """The logins of the members of a team of the organization."""
    return [
        member["login"] for member in github_pages(f"orgs/{ORG}/teams/{slug}/members")
    ]


def fetch_profile(login: str) -> dict[str, str | None]:
    """The public profile fields of a user shown on the team page."""
    info = github_get(f"users/{login}")
    return {key: info[key] for key in PROFILE_KEYS}


def version_key(release: dict) -> tuple[int, ...]:
    """The version number of a stable release, for comparisons."""
    match = re.fullmatch(r"v(\d+)\.(\d+)\.(\d+)", release["tag_name"])
    if not match:
        raise ValueError(f"Unexpected release tag {release['tag_name']}")
    return tuple(map(int, match.groups()))


def fetch_latest_release() -> dict:
    """The stable release with the highest version, as shown on the website."""
    # releases are listed from newest to oldest, so one page is enough
    releases = github_get(f"repos/{REPO}/releases", per_page=100)
    # tokens with push access also list drafts
    stable = [r for r in releases if not r["draft"] and not r["prerelease"]]
    if not stable:
        raise ValueError("There are no stable releases")
    latest = max(stable, key=version_key)
    return {
        "tag_name": latest["tag_name"],
        "published_at": latest["published_at"],
        "browser_download_url": (
            latest["assets"][0]["browser_download_url"] if latest["assets"] else ""
        ),
    }


def fetch_pdeps() -> list[dict]:
    """The open, non-draft PDEP pull requests, sorted by URL."""
    items = github_pages(
        "search/issues", q=f"is:pr is:open label:PDEP draft:false repo:{REPO}"
    )
    return sorted(
        ({"title": item["title"], "html_url": item["html_url"]} for item in items),
        key=lambda item: item["html_url"],
    )


def keep_order(current: list[str], fetched: list[str]) -> list[str]:
    """Maintainers who stay keep their position, and the new ones go last."""
    return [user for user in current if user in fetched] + sorted(
        set(fetched) - set(current), key=str.lower
    )


def build_data(previous: dict) -> dict:
    """The refreshed website data, given the contents of the previous data file."""
    maintainers = previous["maintainers"]
    active = keep_order(maintainers["active"], fetch_team(ACTIVE_TEAM))
    pandasstubs = keep_order(maintainers["pandasstubs"], fetch_team(PANDAS_STUBS_TEAM))
    # those who left the team become inactive, and those who rejoined it no longer are
    former = dict.fromkeys(maintainers["inactive"] + maintainers["active"])
    inactive = [user for user in former if user not in active]
    users = dict.fromkeys(active + inactive + pandasstubs)
    return {
        "maintainers": {
            "active": active,
            "inactive": inactive,
            "pandasstubs": pandasstubs,
            "github_info": {user: fetch_profile(user) for user in users},
        },
        "latest_release": fetch_latest_release(),
        "pdeps": fetch_pdeps(),
    }


def validate(data: dict) -> None:
    """Raise if the data doesn't look like what the website expects."""
    problems = []
    maintainers = data["maintainers"]
    if len(maintainers["active"]) < MIN_ACTIVE_MAINTAINERS:
        problems.append(f"fewer than {MIN_ACTIVE_MAINTAINERS} active maintainers")
    if not maintainers["pandasstubs"]:
        problems.append("no pandas-stubs maintainers")
    users = [maintainers[key] for key in ("active", "inactive", "pandasstubs")]
    for user in {user for group in users for user in group}:
        profile = maintainers["github_info"].get(user)
        if not profile or not all(profile.get(key) for key in REQUIRED_PROFILE_KEYS):
            problems.append(f"incomplete profile for {user}")

    if not data["latest_release"]["browser_download_url"]:
        problems.append("the latest release has no download URL")

    problems.extend(
        f"unexpected PDEP title {pdep['title']!r}"
        for pdep in data["pdeps"]
        if not re.match(r"PDEP-\d+", pdep["title"])
    )

    if problems:
        raise ValueError("Unexpected website data: " + "; ".join(problems))


def main() -> None:
    """Refresh the data file, unless the new data fails validation."""
    previous = json.loads(DATA_FILE.read_text(encoding="utf-8"))
    data = build_data(previous)
    validate(data)
    DATA_FILE.write_text(
        json.dumps(data, indent=2, ensure_ascii=True) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
