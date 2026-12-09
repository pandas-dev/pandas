"""
Sphinx extension for the pages of the pandas website.

The website (https://pandas.pydata.org/) is part of the documentation. Its
pages are the Markdown files in ``doc/source`` (parsed with MyST), which are
rendered with Jinja2 before being parsed, like the rest of the pages (see
``rstjinja`` in ``doc/source/conf.py``). This extension adds to the context
used to render them the data in the ``pandas_website_data`` config value, enriched
by the context preprocessors.

Fetching the context requires network access, so it's skipped when the
``pandas_website_context`` config value is false (e.g. when building a single
page); the pages using it are excluded from those builds.

GitHub-derived JSON is maintained in ``doc/_website_data`` by
``scripts/update_website_data.py`` and the website data update workflow.
"""

from __future__ import annotations

import collections
import copy
import datetime
import itertools
import json
import operator
import pathlib
import re
import shutil
import time
from typing import (
    TYPE_CHECKING,
    Any,
)
import unicodedata

from docutils import nodes
import feedparser
from markdown_it import MarkdownIt
from packaging import version
import yaml

if TYPE_CHECKING:
    from sphinx.application import Sphinx


class Preprocessors:
    """
    Built-in context preprocessors.

    Context preprocessors are functions that receive the context used to
    render the templates, and enrich them with additional information.

    The original context is the ``pandas_website_data`` config value, and
    anything else needed can be added with context preprocessors.
    """

    @staticmethod
    def _read_data(context: dict, filename: str) -> Any:
        path = pathlib.Path(context["source_path"]).parent / "_website_data" / filename
        with path.open(encoding="utf-8") as f:
            return json.load(f)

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
            for fname in posts_path.iterdir():
                if fname.name.startswith("index."):
                    continue
                link = f"{context['blog']['posts_path']}/{fname.stem}.html"
                with fname.open(encoding="utf-8") as f:
                    _, front_matter, body = f.read().split("---\n", 2)
                meta = yaml.safe_load(front_matter)
                html = MarkdownIt("commonmark").render(body)
                title = meta["title"]
                summary = re.sub(tag_expr, "", html)
                try:
                    body_position = summary.index(title) + len(title)
                except ValueError as err:
                    raise ValueError(
                        f'Blog post "{fname}" should have a markdown header '
                        f'corresponding to its "title" front matter "{title}"'
                    ) from err
                summary = " ".join(summary[body_position:].split(" ")[:30])
                posts.append(
                    {
                        "title": title,
                        "author": context["blog"]["author"],
                        "published": datetime.datetime.combine(
                            meta["date"], datetime.time()
                        ),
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
                published = datetime.datetime.fromtimestamp(
                    time.mktime(entry.published_parsed)
                )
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
        Add the GitHub user information for the maintainers.
        """
        repeated = set(context["maintainers"]["active"]) & set(
            context["maintainers"]["inactive"]
        )
        if repeated:
            raise ValueError(f"Maintainers {repeated} are both active and inactive")

        maintainers_info = Preprocessors._read_data(context, "maintainers.json")
        users = (
            context["maintainers"]["active"]
            + context["maintainers"]["inactive"]
            + context["maintainers"]["pandasstubs"]
        )
        missing = set(users) - maintainers_info.keys()
        if missing:
            raise ValueError(f"Missing website data for maintainers: {sorted(missing)}")
        context["maintainers"]["github_info"] = maintainers_info
        return context

    @staticmethod
    def home_add_releases(context):
        context["releases"] = []

        releases = Preprocessors._read_data(context, "releases.json")

        for release in releases:
            if release["prerelease"]:
                continue
            name = release["tag_name"].lstrip("v")
            parsed_version = version.parse(name)
            published = datetime.datetime.strptime(
                release["published_at"], "%Y-%m-%dT%H:%M:%SZ"
            )
            context["releases"].append(
                {
                    "name": name,
                    "parsed_version": parsed_version,
                    "short_name": f"{parsed_version.major}.{parsed_version.minor}",
                    "tag": release["tag_name"],
                    "published": published,
                    "url": release["browser_download_url"],
                }
            )
        context["releases"] = Preprocessors._group_releases(context["releases"])
        return context

    @staticmethod
    def _group_releases(releases: list[dict]) -> list[dict]:
        # sorting out obsolete versions
        grouped_releases = itertools.groupby(
            releases,
            key=lambda r: (r["parsed_version"].major, r["parsed_version"].minor),
        )
        releases = [
            max(release_group, key=lambda r: r["parsed_version"].minor)
            for _, release_group in grouped_releases
        ]
        # sorting releases by version number
        releases.sort(key=lambda r: r["parsed_version"], reverse=True)
        return releases

    @staticmethod
    def roadmap_pdeps(context):
        """
        PDEP's (pandas enhancement proposals) are not part of the bar
        navigation. They are included as lists in the "Roadmap" page
        and linked from there. This preprocessor obtains the list of
        PDEPs in different statuses from the directory tree and website data.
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
        for pdep in sorted(pdeps_path.iterdir()):
            if pdep.suffix != ".md":
                continue
            with pdep.open() as f:
                title = f.readline()[2:]  # removing markdown title "# "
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

        pdeps = Preprocessors._read_data(context, "pdeps.json")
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


def is_website_page(app: Sphinx, docname: str) -> bool:
    """
    Whether ``docname`` is a page of the website (i.e. a Markdown file).
    """
    return app.env.doc2path(docname).suffix == ".md"


def load_context(app: Sphinx) -> None:
    """
    Build the context used to render the website pages, and make it available
    to all pages and templates (as ``html_context``).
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
    if not is_website_page(app, app.env.docname):
        return
    used_ids: set[str] = set()
    for section in doctree.findall(nodes.section):
        heading_id = _legacy_heading_id(section[0].astext(), used_ids)
        if heading_id not in doctree.ids:
            section["ids"].append(heading_id)
            doctree.ids[heading_id] = section


def copy_static(app: Sphinx, exception: Exception | None) -> None:
    """
    Copy ``static/`` to the output keeping its path, since the website pages
    link to its files relative to the root of the site.
    """
    if exception is None and app.builder.format == "html":
        shutil.copytree(
            pathlib.Path(app.srcdir) / "static",
            pathlib.Path(app.outdir) / "static",
            dirs_exist_ok=True,
        )


def setup(app: Sphinx) -> dict[str, Any]:
    app.add_config_value("pandas_website_context", True, "env", types=[bool])
    app.add_config_value("pandas_website_data", {}, "env", types=[dict])
    app.connect("builder-inited", load_context)
    app.connect("doctree-read", add_legacy_heading_ids)
    app.connect("build-finished", copy_static)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
