"""
Decide what to do with a ``/benchmark`` comment on a pull request.

Only people with write access to the repository get past ``may_benchmark``. For
anyone else, nothing starts, stops or is posted.

GitHub runs this from the default branch, so a pull request cannot change it. It
calls the API with ``gh``, which reads ``GH_TOKEN`` from the environment.
"""

from __future__ import annotations

from datetime import (
    UTC,
    date,
    datetime,
)
import json
import os
import re
import subprocess
from typing import TypedDict
from urllib.parse import quote

COMMAND = "/benchmark"
WORKFLOW = "pr-benchmarks.yml"
# The Azure credit of pandas ends on October 2, 2027. After that, runs would be billed.
LAST_DAY = date(2027, 9, 30)


class User(TypedDict):
    login: str


class Comment(TypedDict):
    id: int
    body: str
    user: User


class Issue(TypedDict):
    number: int
    state: str


class Event(TypedDict):
    """The parts of an ``issue_comment`` event that are used here."""

    comment: Comment
    issue: Issue


def api(path: str, method: str = "GET", **fields: str) -> str:
    """Call the GitHub API, and return the JSON that it answers."""
    args = ["gh", "api", "--method", method, path]
    for name, value in fields.items():
        args += ["--raw-field", f"{name}={value}"]
    try:
        return subprocess.run(args, check=True, capture_output=True, text=True).stdout
    except subprocess.CalledProcessError as err:
        # The message of the error leaves out what GitHub answered.
        err.add_note(f"gh stderr: {err.stderr}")
        raise


def read_command(body: str) -> str | None:
    """What follows ``/benchmark`` on the first line, or None without the command."""
    words = body.partition("\n")[0].split(maxsplit=1)
    if not words or words[0] != COMMAND:
        return None
    return words[1].strip() if len(words) > 1 else ""


def valid_pattern(pattern: str) -> bool:
    if not re.fullmatch(r"[\w.*|^$()\[\]{}<>:=,'\" +?-]{0,300}", pattern, re.ASCII):
        return False
    try:
        re.compile(pattern)
    except re.error:
        return False
    return True


def may_benchmark(repo: str, user: str) -> bool:
    """
    Whether ``user`` has write access to the repository.

    GitHub reports the role "maintain" as "write" here, and "triage" as "read".
    """
    try:
        answer = api(f"repos/{repo}/collaborators/{quote(user, safe='')}/permission")
    except subprocess.CalledProcessError as err:
        # Some bots are not users.
        if "HTTP 404" in err.stderr:
            return False
        raise
    return json.loads(answer)["permission"] in {"admin", "write"}


def cancel_runs(repo: str, number: int, own_run: int) -> int:
    """Cancel the other runs of a pull request, and count them."""
    found = set()
    for status in ("in_progress", "queued", "pending", "waiting"):
        answer = api(
            f"repos/{repo}/actions/workflows/{WORKFLOW}/runs"
            f"?event=issue_comment&status={status}&per_page=100"
        )
        # The workflow gives its runs this name.
        found |= {
            run["id"]
            for run in json.loads(answer)["workflow_runs"]
            if run["display_title"] == f"Benchmarks for #{number}"
        }
    stopped = 0
    for run_id in found - {own_run}:
        try:
            api(f"repos/{repo}/actions/runs/{run_id}/cancel", "POST")
        except subprocess.CalledProcessError as err:
            # It may have ended in the meantime.
            print(f"::warning::Could not cancel run {run_id}: {err.stderr.strip()}")
        else:
            stopped += 1
    return stopped


def check(repo: str, event: Event, own_run: int) -> dict[str, str]:
    """The commits and pattern to benchmark, or nothing if no run should start."""
    comment, issue = event["comment"], event["issue"]
    pattern = read_command(comment["body"])
    if pattern is None:
        return {}
    user = comment["user"]["login"]
    if not may_benchmark(repo, user):
        print(f"::notice::{user} may not start benchmarks")
        return {}

    number = issue["number"]

    def answer(body: str) -> None:
        api(f"repos/{repo}/issues/{number}/comments", "POST", body=body)

    if pattern == "cancel":
        answer(f"Benchmark runs cancelled: {cancel_runs(repo, number, own_run)}.")
        return {}
    if datetime.now(UTC).date() > LAST_DAY:  # noqa: TID251
        answer(
            f"Benchmarks stopped after {LAST_DAY}, because the Azure credit that pays "
            "for them ends. See `scripts/pr_benchmarks/README.md`."
        )
        return {}
    if issue["state"] != "open":
        answer("Benchmarks only run on open pull requests.")
        return {}
    if not valid_pattern(pattern):
        answer(
            "That is not a benchmark name or pattern. "
            "Example: `/benchmark rolling.Methods`"
        )
        return {}

    pull = json.loads(api(f"repos/{repo}/pulls/{number}"))
    head = pull["head"]["sha"]
    # Compare with the last commit of the target branch that the pull request has,
    # so that other changes on that branch do not count. The "base" that GitHub
    # gives for a pull request can be older than that.
    target = quote(pull["base"]["ref"], safe="")
    compared = json.loads(api(f"repos/{repo}/compare/{target}...{head}?per_page=1"))
    api(
        f"repos/{repo}/issues/comments/{comment['id']}/reactions",
        "POST",
        content="eyes",
    )
    return {
        "allowed": "yes",
        "base": compared["merge_base_commit"]["sha"],
        "head": head,
        "pattern": pattern,
    }


def main() -> None:
    with open(os.environ["GITHUB_EVENT_PATH"], encoding="utf-8") as file:
        event = json.load(file)
    outputs = check(
        os.environ["GITHUB_REPOSITORY"], event, int(os.environ["GITHUB_RUN_ID"])
    )
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as file:
        file.writelines(f"{name}={value}\n" for name, value in outputs.items())


if __name__ == "__main__":
    main()
