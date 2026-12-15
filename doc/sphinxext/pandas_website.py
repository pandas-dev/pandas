"""
Sphinx extension for the pages of the pandas website.

The website (https://pandas.pydata.org/) is part of the documentation. Its
pages in ``doc/source`` are rendered with Jinja2 before being parsed, like the
rest of the pages (see
``rstjinja`` in ``doc/source/conf.py``). This extension adds to the context
used to render them the data in the ``pandas_website_data`` config value, enriched
by the context preprocessors (for example, to fetch the latest releases from
GitHub).

Fetching the context requires network access, so it's skipped when the
``pandas_website_context`` config value is false (e.g. when building a single
page); the pages using it are excluded from those builds.
"""

from __future__ import annotations

import collections
import copy
import datetime
import json
import operator
import os
import pathlib
import re
import shutil
import sys
from typing import (
    TYPE_CHECKING,
    Any,
)
import unicodedata

from docutils import nodes
from docutils.core import publish_doctree
from docutils.parsers.rst import roles
import feedparser
from packaging import version
import requests
from sphinx.util.nodes import split_explicit_title

if TYPE_CHECKING:
    from sphinx.application import Sphinx

api_token = os.environ.get("GITHUB_TOKEN")
if api_token is not None:
    GITHUB_API_HEADERS = {"Authorization": f"Bearer {api_token}"}
else:
    GITHUB_API_HEADERS = {}


def _role_as_title(
    name: str, rawtext: str, text: str, *args: object, **kwargs: object
) -> tuple[list[nodes.Node], list[nodes.system_message]]:
    """A Sphinx role as the text it displays, without resolving its target."""
    _, title, _ = split_explicit_title(text)
    return [nodes.Text(title)], []


def _parse_post(path: pathlib.Path) -> nodes.document:
    """Parse a blog post with plain docutils, which doesn't know Sphinx's roles."""
    # docutils only has a global role registry, so restore it afterwards. Sphinx's
    # docutils_namespace() also unregisters the node types of the extensions.
    registered_roles = roles._roles.copy()
    try:
        for name in ("class", "doc", "ref"):
            roles.register_local_role(name, _role_as_title)
        return publish_doctree(path.read_text(encoding="utf-8"), source_path=str(path))
    finally:
        roles._roles.clear()
        roles._roles.update(registered_roles)


class Preprocessors:
    """
    Built-in context preprocessors.

    Context preprocessors are functions that receive the context used to
    render the templates, and enriches it with additional information.

    The original context is the ``pandas_website_data`` config value, and
    anything else needed just be added with context preprocessors.
    """

    @staticmethod
    def blog_add_posts(context):
        """
        Given the blog feed defined in the website data, this context
        preprocessor fetches the posts in the feeds, and returns the relevant
        information for them (sorted from newest to oldest).
        """
        tag_expr = re.compile("<.*?>")
        posts = []
        # posts from the file system
        if context["blog"]["posts_path"]:
            posts_path = context["source_path"] / context["blog"]["posts_path"]
            for fname in posts_path.glob("*.rst"):
                if fname.name.startswith("index."):
                    continue
                link = f"{context['blog']['posts_path']}/{fname.stem}.html"
                doctree = _parse_post(fname)
                title_node = next(doctree.findall(nodes.title), None)
                date_node = next(doctree.findall(nodes.date), None)
                if title_node is None or date_node is None:
                    raise ValueError(f'Blog post "{fname}" must have a title and date')
                title = title_node.astext()
                date = datetime.date.fromisoformat(date_node.astext())
                section_text = title_node.parent.astext()
                summary = " ".join(section_text[len(title) :].split(" ")[:30]).strip()
                posts.append(
                    {
                        "title": title,
                        "author": context["blog"]["author"],
                        "published": datetime.datetime.combine(date, datetime.time()),
                        "feed": context["blog"]["feed_name"],
                        "link": link,
                        "description": summary,
                        "summary": summary,
                    }
                )
        # posts from rss feeds
        for feed_url in context["blog"]["feed"]:
            feed_data = feedparser.parse(feed_url)
            for entry in feed_data.entries:
                # feedparser normalizes dates to UTC; keep them naive like local posts.
                published = datetime.datetime(*entry.published_parsed[:6])
                summary = re.sub(tag_expr, "", entry.summary)
                posts.append(
                    {
                        "title": entry.title,
                        "author": entry.get("author"),
                        "published": published,
                        "feed": feed_data["feed"]["title"],
                        "link": entry.link,
                        "description": entry.description,
                        "summary": summary,
                    }
                )
        posts.sort(key=operator.itemgetter("published"), reverse=True)
        context["blog"]["posts"] = posts[: context["blog"]["num_posts"]]
        return context

    @staticmethod
    def maintainers_add_info(context):
        """
        Given the active maintainers defined in the website data, it fetches
        the GitHub user information for them.
        """
        repeated = set(context["maintainers"]["active"]) & set(
            context["maintainers"]["inactive"]
        )
        if repeated:
            raise ValueError(f"Maintainers {repeated} are both active and inactive")

        maintainers_info = {}
        for user in (
            context["maintainers"]["active"]
            + context["maintainers"]["inactive"]
            + context["maintainers"]["pandasstubs"]
        ):
            resp = requests.get(
                f"https://api.github.com/users/{user}",
                headers=GITHUB_API_HEADERS,
                timeout=5,
            )
            if resp.status_code == 403:
                sys.stderr.write(
                    "WARN: GitHub API quota exceeded when fetching maintainers\n"
                )
                # if we exceed github api quota, we use the github info
                # of maintainers saved with the website
                resp_bkp = requests.get(
                    context["main"]["production_url"] + "maintainers.json", timeout=5
                )
                resp_bkp.raise_for_status()
                maintainers_info = resp_bkp.json()
                break

            resp.raise_for_status()
            # only keep the fields used in the templates; the full response also
            # includes other fields that change independently (e.g. follower
            # count), causing a diff on every rebuild
            user_json = resp.json()
            maintainers_info[user] = {
                key: user_json[key]
                for key in ("name", "login", "avatar_url", "html_url", "blog")
            }

        context["maintainers"]["github_info"] = maintainers_info

        # save the data fetched from github to use it in case we exceed
        # git github api quota in the future
        with open(
            pathlib.Path(context["target_path"]) / "maintainers.json",
            "w",
            encoding="utf-8",
        ) as f:
            json.dump(maintainers_info, f)

        return context

    @staticmethod
    def home_add_releases(context):
        context["releases"] = []

        github_repo_url = context["main"]["github_repo_url"]
        resp = requests.get(
            f"https://api.github.com/repos/{github_repo_url}/releases",
            headers=GITHUB_API_HEADERS,
            timeout=5,
        )
        if resp.status_code == 403:
            sys.stderr.write("WARN: GitHub API quota exceeded when fetching releases\n")
            resp_bkp = requests.get(
                context["main"]["production_url"] + "releases.json", timeout=5
            )
            resp_bkp.raise_for_status()
            releases = resp_bkp.json()
        else:
            resp.raise_for_status()
            releases = resp.json()

            # only keep the fields actually used when rendering the site; the full
            # response also includes fields like download_count, causing the file
            # to change on every rebuild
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
                for release in releases
            ]

        with open(
            pathlib.Path(context["target_path"]) / "releases.json",
            "w",
            encoding="utf-8",
        ) as f:
            json.dump(releases, f, default=datetime.datetime.isoformat)

        for release in releases:
            if release["prerelease"]:
                continue
            name = release["tag_name"].lstrip("v")
            published = datetime.datetime.strptime(
                release["published_at"], "%Y-%m-%dT%H:%M:%SZ"
            )
            context["releases"].append(
                {
                    "name": name,
                    "published": published,
                    "url": release["browser_download_url"],
                }
            )
        context["releases"].sort(
            key=lambda r: version.parse(r["name"]),
            reverse=True,
        )
        return context

    @staticmethod
    def roadmap_pdeps(context):
        """
        PDEP's (pandas enhancement proposals) are not part of the bar
        navigation. They are included as lists in the "Roadmap" page
        and linked from there. This preprocessor obtains the list of
        PDEP's in different status from the directory tree and GitHub.
        """
        KNOWN_STATUS = {
            "Draft",
            "Under discussion",
            "Accepted",
            "Implemented",
            "Rejected",
            "Withdrawn",
        }
        context["pdeps"] = collections.defaultdict(list)

        # accepted, rejected and implemented
        pdeps_path = (
            pathlib.Path(context["source_path"]) / context["roadmap"]["pdeps_path"]
        )
        for pdep in sorted(pdeps_path.glob("*.rst", case_sensitive=True)):
            with pdep.open() as f:
                title = f.readline().strip()
                status = None
                for line in f:
                    if line.startswith("- Status: "):
                        status = line.strip().split(": ", 1)[1]
                        break
                if status not in KNOWN_STATUS:
                    raise RuntimeError(
                        f'PDEP "{pdep}" status "{status}" is unknown. '
                        f"Should be one of: {KNOWN_STATUS}"
                    )
            html_file = pdep.with_suffix(".html").name
            context["pdeps"][status].append(
                {
                    "title": title,
                    "url": f"pdeps/{html_file}",
                }
            )

        # under discussion
        github_repo_url = context["main"]["github_repo_url"]
        resp = requests.get(
            "https://api.github.com/search/issues?"
            f"q=is:pr is:open label:PDEP draft:false repo:{github_repo_url}",
            headers=GITHUB_API_HEADERS,
            timeout=5,
        )
        if resp.status_code == 403:
            sys.stderr.write("WARN: GitHub API quota exceeded when fetching pdeps\n")
            resp_bkp = requests.get(
                context["main"]["production_url"] + "pdeps.json", timeout=5
            )
            resp_bkp.raise_for_status()
            pdeps = resp_bkp.json()
        else:
            resp.raise_for_status()
            pdeps = resp.json()

        with open(
            pathlib.Path(context["target_path"]) / "pdeps.json", "w", encoding="utf-8"
        ) as f:
            json.dump(pdeps, f)

        compiled_pattern = re.compile(r"^PDEP-(\d+)")

        def sort_pdep(pdep: dict) -> int:
            title = pdep["title"]
            match = compiled_pattern.match(title)
            if not match:
                msg = f"""Could not find PDEP number in '{title}'. Please make sure to
                write the title as: 'PDEP-num: {title}'."""
                raise ValueError(msg)

            return int(match[1])

        context["pdeps"]["Under discussion"].extend(
            {"title": pdep["title"], "url": pdep["html_url"]}
            for pdep in sorted(pdeps["items"], key=sort_pdep)
        )

        return context


def get_context(data: dict, **kwargs) -> dict:
    """
    Copy the website data as the base context, and enrich it with the
    information added by the context preprocessors.
    """
    # copied so the preprocessors don't modify the config value
    context = copy.deepcopy(data)
    context.update(kwargs)

    for preprocessor in (
        Preprocessors.blog_add_posts,
        Preprocessors.maintainers_add_info,
        Preprocessors.home_add_releases,
        Preprocessors.roadmap_pdeps,
    ):
        context = preprocessor(context)
        msg = f"{preprocessor.__name__} is missing the return statement"
        assert context is not None, msg

    return context


def is_website_docname(docname: str) -> bool:
    """
    Whether ``docname`` is a page of the former standalone website.
    """
    return docname in {"contribute", "getting_started", "try"} or docname.startswith(
        ("about/", "community/", "pdeps/")
    )


def load_context(app: Sphinx) -> None:
    """
    Build the context used to render the website pages, and make it available
    to all pages and templates (as ``html_context``). The preprocessors save
    some of the data as JSON files in the output, to be used if the GitHub API
    quota is exceeded in a later build.
    """
    if not app.config.pandas_website_context:
        return
    outdir = pathlib.Path(app.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    context = get_context(
        app.config.pandas_website_data,
        source_path=pathlib.Path(app.srcdir),
        target_path=outdir,
    )
    app.config.html_context.update(context)


def _legacy_heading_id(title: str, used_ids: set[str]) -> str:
    """
    Return the id that the website generator previously used for a heading
    (Python-Markdown's ``toc`` extension), given the ids already used.
    """
    value = unicodedata.normalize("NFKD", title).encode("ascii", "ignore").decode()
    value = re.sub(r"[^\w\s-]", "", value).strip().lower()
    heading_id = re.sub(r"[-\s]+", "-", value)
    while heading_id in used_ids or not heading_id:
        match = re.match(r"^(.*)_([0-9]+)$", heading_id)
        if match:
            heading_id = f"{match.group(1)}_{int(match.group(2)) + 1}"
        else:
            heading_id = f"{heading_id}_1"
    used_ids.add(heading_id)
    return heading_id


def add_legacy_heading_ids(app: Sphinx, doctree: nodes.document) -> None:
    """
    Add to the headings of the website pages the ids they had before the
    website was part of the documentation, so links to their sections work.
    """
    if not is_website_docname(app.env.docname):
        return
    used_ids: set[str] = set()
    for section in doctree.findall(nodes.section):
        heading_id = _legacy_heading_id(section[0].astext(), used_ids)
        if heading_id not in doctree.ids:
            section["ids"].append(heading_id)
            doctree.ids[heading_id] = section


def copy_static(app: Sphinx, exception: Exception | None) -> None:
    """
    Preserve the website's ``static/img/`` URLs in the documentation output.
    """
    if exception is None and app.builder.format == "html":
        shutil.copytree(
            pathlib.Path(app.srcdir) / "_static" / "img",
            pathlib.Path(app.outdir) / "static" / "img",
            dirs_exist_ok=True,
        )


def setup(app: Sphinx) -> dict[str, Any]:
    app.add_config_value("pandas_website_context", True, "env", types=[bool])
    app.add_config_value("pandas_website_data", {}, "env", types=[dict])
    app.connect("builder-inited", load_context)
    app.connect("doctree-read", add_legacy_heading_ids)
    app.connect("build-finished", copy_static)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
