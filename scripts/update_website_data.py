"""
Refresh the GitHub data used by the website documentation.

Run ``python scripts/update_website_data.py`` after changing the maintainer
lists, or use ``--releases-only`` to update the releases. Set ``GITHUB_TOKEN``
to authenticate with the GitHub API and increase the rate limit.
"""

from __future__ import annotations

import argparse
import ast
import json
import os
from pathlib import Path
from urllib import request
from urllib.parse import urlencode

ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "doc" / "_website_data"
REPO = "pandas-dev/pandas"


def github_pages(path: str, **params: str):
    headers = {"Accept": "application/vnd.github+json"}
    if token := os.environ.get("GITHUB_TOKEN"):
        headers["Authorization"] = f"Bearer {token}"
    page = 1
    while True:
        query = urlencode({**params, "per_page": 100, "page": page})
        req = request.Request(f"https://api.github.com/{path}?{query}", headers=headers)
        with request.urlopen(req, timeout=30) as response:  # noqa: TID251
            data = json.load(response)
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


def update_releases() -> None:
    releases = [
        {
            "tag_name": release["tag_name"],
            "published_at": release["published_at"],
            "prerelease": release["prerelease"],
            "browser_download_url": (
                release["assets"][0]["browser_download_url"]
                if release["assets"]
                else ""
            ),
        }
        for release in github_pages(f"repos/{REPO}/releases")
    ]
    write_data("releases.json", releases)


def update_maintainers() -> None:
    conf = ast.parse((ROOT / "doc" / "source" / "conf.py").read_text(encoding="utf-8"))
    for node in conf.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(target, ast.Name) and target.id == "pandas_website_data"
            for target in node.targets
        ):
            data = ast.literal_eval(node.value)
            break
    else:
        raise RuntimeError("pandas_website_data not found in conf.py")

    users = data["maintainers"]
    maintainers = {}
    for user in dict.fromkeys(
        users["active"] + users["inactive"] + users["pandasstubs"]
    ):
        headers = {"Accept": "application/vnd.github+json"}
        if token := os.environ.get("GITHUB_TOKEN"):
            headers["Authorization"] = f"Bearer {token}"
        req = request.Request(f"https://api.github.com/users/{user}", headers=headers)
        with request.urlopen(req, timeout=30) as response:  # noqa: TID251
            info = json.load(response)
        maintainers[user] = {
            key: info[key]
            for key in ("name", "login", "avatar_url", "html_url", "blog")
        }
    write_data("maintainers.json", maintainers)


def update_pdeps() -> None:
    items = github_pages(
        "search/issues", q=f"is:pr is:open label:PDEP draft:false repo:{REPO}"
    )
    pdeps = sorted(
        ({"title": item["title"], "html_url": item["html_url"]} for item in items),
        key=lambda item: item["html_url"],
    )
    write_data("pdeps.json", {"items": pdeps})


def write_data(filename: str, data: object) -> None:
    (DATA_PATH / filename).write_text(
        json.dumps(data, indent=2, ensure_ascii=True) + "\n", encoding="utf-8"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--releases-only", action="store_true")
    args = parser.parse_args()
    update_releases()
    if not args.releases_only:
        update_maintainers()
        update_pdeps()


if __name__ == "__main__":
    main()
