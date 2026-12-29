from __future__ import annotations

from datetime import (
    UTC,
    datetime,
    timedelta,
)
import subprocess
from typing import TYPE_CHECKING

import pytest

from scripts.issue_assignment import (
    core,
    gate,
    label_awaiting_review,
    messages,
    unassign_inactive,
)
from scripts.issue_assignment.client import GitHubClient

if TYPE_CHECKING:
    from collections.abc import Iterator

NOW = datetime(2026, 6, 1, tzinfo=UTC)


def dt(days_ago: int) -> datetime:
    return NOW - timedelta(days=days_ago)


def review(
    state: str,
    days_ago: int,
    association: str = "MEMBER",
    author: str = "maint",
) -> core.Review:
    return {
        "author": author,
        "state": state,
        "submitted_at": dt(days_ago),
        "author_association": association,
    }


class TestIsExempt:
    @pytest.mark.parametrize("association", ["OWNER", "MEMBER", "COLLABORATOR"])
    def test_exempt_associations(self, association: str) -> None:
        assert core.is_exempt(association, False)

    @pytest.mark.parametrize(
        "association", ["CONTRIBUTOR", "NONE", "FIRST_TIMER", None]
    )
    def test_non_exempt_associations(self, association: str | None) -> None:
        assert not core.is_exempt(association, False)

    def test_bot_is_exempt_regardless(self) -> None:
        assert core.is_exempt("NONE", True)


class TestAwaitingContributor:
    def test_no_changes_requested(self) -> None:
        assert core.awaiting_contributor(None, dt(1)) is False

    def test_changes_requested_no_rereview(self) -> None:
        assert core.awaiting_contributor(dt(2), None) is True

    def test_rereview_requested_after_changes(self) -> None:
        # re-review (dt(2), newer) postdates changes-requested (dt(5)) -> ball moves
        assert core.awaiting_contributor(dt(5), dt(2)) is False

    def test_rereview_predates_latest_changes(self) -> None:
        # changes requested again (dt(2)) after the last re-review (dt(5))
        assert core.awaiting_contributor(dt(2), dt(5)) is True


class TestShouldLabelAwaitingReview:
    def test_open_no_review(self) -> None:
        assert (
            core.should_label_awaiting_review(True, False, None, dt(1), False) is True
        )

    def test_open_awaiting_contributor(self) -> None:
        assert (
            core.should_label_awaiting_review(True, False, dt(1), dt(3), False) is False
        )

    def test_draft_never_labeled(self) -> None:
        assert (
            core.should_label_awaiting_review(True, True, None, dt(1), False) is False
        )

    def test_closed_never_labeled(self) -> None:
        assert (
            core.should_label_awaiting_review(False, False, None, dt(1), False) is False
        )

    def test_fully_approved_not_labeled(self) -> None:
        # Awaiting merge, not review.
        assert core.should_label_awaiting_review(True, False, None, None, True) is False


class TestOutstandingChangesRequested:
    def test_outstanding_changes_requested_at(self) -> None:
        reviews: list[core.Review] = [
            review("CHANGES_REQUESTED", 5),
            review("CHANGES_REQUESTED", 3),
        ]
        assert core.outstanding_changes_requested_at(reviews) == dt(3)

    def test_none_without_changes_requested(self) -> None:
        reviews: list[core.Review] = [review("APPROVED", 1)]
        assert core.outstanding_changes_requested_at(reviews) is None

    def test_changes_requested_by_outsider_ignored(self) -> None:
        # A "request changes" from a non-member doesn't move the ball.
        reviews: list[core.Review] = [
            review("CHANGES_REQUESTED", 3, association="NONE", author="alice"),
            review("CHANGES_REQUESTED", 2, association="CONTRIBUTOR", author="bob"),
        ]
        assert core.outstanding_changes_requested_at(reviews) is None

    def test_changes_requested_owner_counts(self) -> None:
        reviews: list[core.Review] = [
            review("CHANGES_REQUESTED", 3, association="NONE", author="alice"),
            review("CHANGES_REQUESTED", 2, association="OWNER"),
        ]
        assert core.outstanding_changes_requested_at(reviews) == dt(2)

    def test_own_approval_supersedes_changes_requested(self) -> None:
        # The reviewer approving clears their outstanding request — the PR
        # must not sit in the contributor's court after being approved.
        reviews: list[core.Review] = [
            review("CHANGES_REQUESTED", 5),
            review("APPROVED", 2),
        ]
        assert core.outstanding_changes_requested_at(reviews) is None

    def test_comment_review_leaves_request_standing(self) -> None:
        reviews: list[core.Review] = [
            review("CHANGES_REQUESTED", 5),
            review("COMMENTED", 2),
        ]
        assert core.outstanding_changes_requested_at(reviews) == dt(5)

    def test_dismissed_review_does_not_count(self) -> None:
        # Dismissal rewrites the review's state in place.
        reviews: list[core.Review] = [review("DISMISSED", 5)]
        assert core.outstanding_changes_requested_at(reviews) is None

    def test_other_reviewer_approval_does_not_clear(self) -> None:
        # Reviewer beta approving leaves alpha's request outstanding.
        reviews: list[core.Review] = [
            review("CHANGES_REQUESTED", 5, author="alpha"),
            review("APPROVED", 2, author="beta"),
        ]
        assert core.outstanding_changes_requested_at(reviews) == dt(5)

    def test_renewed_changes_request_counts_again(self) -> None:
        reviews: list[core.Review] = [
            review("CHANGES_REQUESTED", 9),
            review("APPROVED", 6),
            review("CHANGES_REQUESTED", 2),
        ]
        assert core.outstanding_changes_requested_at(reviews) == dt(2)


class TestAllReviewersApproved:
    def test_single_approval(self) -> None:
        assert core.all_reviewers_approved([review("APPROVED", 1)], False) is True

    def test_no_reviews(self) -> None:
        assert core.all_reviewers_approved([], False) is False

    def test_pending_request_blocks(self) -> None:
        # One approval while another reviewer's request is still pending
        # leaves the PR awaiting review, not merge.
        assert core.all_reviewers_approved([review("APPROVED", 1)], True) is False

    def test_outstanding_changes_request_blocks(self) -> None:
        reviews: list[core.Review] = [
            review("CHANGES_REQUESTED", 3, author="alpha"),
            review("APPROVED", 1, author="beta"),
        ]
        assert core.all_reviewers_approved(reviews, False) is False

    def test_own_approval_supersedes_changes_request(self) -> None:
        reviews: list[core.Review] = [
            review("CHANGES_REQUESTED", 3),
            review("APPROVED", 1),
        ]
        assert core.all_reviewers_approved(reviews, False) is True

    def test_later_changes_request_supersedes_approval(self) -> None:
        reviews: list[core.Review] = [
            review("APPROVED", 3),
            review("CHANGES_REQUESTED", 1),
        ]
        assert core.all_reviewers_approved(reviews, False) is False

    def test_outsider_approval_does_not_count(self) -> None:
        reviews: list[core.Review] = [
            review("APPROVED", 1, association="NONE", author="alice")
        ]
        assert core.all_reviewers_approved(reviews, False) is False

    def test_dismissed_verdict_is_withdrawn(self) -> None:
        # A dismissed stance neither satisfies nor blocks full approval.
        assert core.all_reviewers_approved([review("DISMISSED", 1)], False) is False
        reviews: list[core.Review] = [
            review("DISMISSED", 3, author="alpha"),
            review("APPROVED", 1, author="beta"),
        ]
        assert core.all_reviewers_approved(reviews, False) is True

    def test_comment_review_leaves_approval_standing(self) -> None:
        reviews: list[core.Review] = [
            review("APPROVED", 3),
            review("COMMENTED", 1),
        ]
        assert core.all_reviewers_approved(reviews, False) is True


class TestLatestSelectors:
    def test_latest_review_submitted_at(self) -> None:
        reviews: list[core.Review] = [
            review("COMMENTED", 9, association="NONE", author="alice"),
            review("COMMENTED", 4, association="NONE", author="alice"),
            review("APPROVED", 1),
        ]
        assert core.latest_review_submitted_at(reviews, {"alice"}) == dt(4)

    def test_latest_review_submitted_none_for_others(self) -> None:
        reviews: list[core.Review] = [review("APPROVED", 1)]
        assert core.latest_review_submitted_at(reviews, {"alice"}) is None

    def test_latest_rereview_request_at(self) -> None:
        requests: list[core.ReviewRequest] = [
            {"actor": "alice", "requested_at": dt(8)},
            {"actor": "maintainer", "requested_at": dt(1)},
            {"actor": "alice", "requested_at": dt(4)},
        ]
        assert core.latest_rereview_request_at(requests, {"alice"}) == dt(4)

    def test_latest_rereview_request_none_for_other_actor(self) -> None:
        requests: list[core.ReviewRequest] = [{"actor": "bob", "requested_at": dt(1)}]
        assert core.latest_rereview_request_at(requests, {"alice"}) is None

    def test_latest_assignee_comment_at(self) -> None:
        comments: list[core.Comment] = [
            {"author": "alice", "created_at": dt(10)},
            {"author": "bob", "created_at": dt(1)},
            {"author": "alice", "created_at": dt(4)},
        ]
        assert core.latest_assignee_comment_at(comments, ["alice"]) == dt(4)

    def test_latest_assignee_comment_ignores_non_assignees(self) -> None:
        comments: list[core.Comment] = [{"author": "bob", "created_at": dt(1)}]
        assert core.latest_assignee_comment_at(comments, ["alice"]) is None


class TestGateDecision:
    def test_exempt_author_not_in_scope(self) -> None:
        out = core.gate_decision("maint", "MEMBER", False, [])
        assert out["outcome"] == "not_in_scope" and out["reason"] == "exempt"

    def test_no_linked_issue_not_in_scope(self) -> None:
        out = core.gate_decision("newbie", "NONE", False, [])
        assert out["outcome"] == "not_in_scope" and out["reason"] == "no_linked_issue"

    def test_author_is_assignee_valid(self) -> None:
        linked: list[core.LinkedIssue] = [{"number": 5, "assignees": ["newbie"]}]
        out = core.gate_decision("newbie", "NONE", False, linked)
        assert out["outcome"] == "valid_assignment"

    def test_author_assignee_on_one_of_several_valid(self) -> None:
        linked: list[core.LinkedIssue] = [
            {"number": 5, "assignees": ["someone"]},
            {"number": 6, "assignees": ["newbie"]},
        ]
        out = core.gate_decision("newbie", "NONE", False, linked)
        assert out["outcome"] == "valid_assignment"

    def test_unassigned_issue_invalid(self) -> None:
        linked: list[core.LinkedIssue] = [{"number": 7, "assignees": []}]
        out = core.gate_decision("newbie", "NONE", False, linked)
        assert out == {
            "outcome": "invalid_assignment",
            "variant": "unassigned",
            "issue": 7,
        }

    def test_assigned_to_other_invalid(self) -> None:
        linked: list[core.LinkedIssue] = [{"number": 8, "assignees": ["someone"]}]
        out = core.gate_decision("newbie", "NONE", False, linked)
        assert out == {
            "outcome": "invalid_assignment",
            "variant": "assigned_other",
            "issue": 8,
            "assignee": "someone",
        }

    def test_unassigned_preferred_over_assigned_other(self) -> None:
        linked: list[core.LinkedIssue] = [
            {"number": 8, "assignees": ["someone"]},
            {"number": 9, "assignees": []},
        ]
        out = core.gate_decision("newbie", "NONE", False, linked)
        assert out["variant"] == "unassigned" and out["issue"] == 9


INVALID_DECISION: core.GateDecision = {
    "outcome": "invalid_assignment",
    "variant": "unassigned",
    "issue": 7,
}


ASSIGNED_OTHER_DECISION: core.GateDecision = {
    "outcome": "invalid_assignment",
    "variant": "assigned_other",
    "issue": 7,
    "assignee": "bob",
}


class TestGateMessages:
    def test_assigned_other_closing_note(self) -> None:
        open_body = messages.gate_flagged("alice", ASSIGNED_OTHER_DECISION)
        closed_body = messages.gate_flagged("alice", ASSIGNED_OTHER_DECISION, True)
        assert "unlikely to be reviewed" in open_body
        assert "closed" not in open_body
        assert "I've closed this pull request" in closed_body
        assert "unlikely to be reviewed" not in closed_body

    def test_unassigned_never_has_closing_note(self) -> None:
        assert messages.gate_flagged("alice", INVALID_DECISION, True) == (
            messages.gate_flagged("alice", INVALID_DECISION)
        )


class TestGateAction:
    @pytest.mark.parametrize("close_assigned_other", [False, True])
    @pytest.mark.parametrize("label_present", [False, True])
    def test_exempt_never_touched(
        self, label_present: bool, close_assigned_other: bool
    ) -> None:
        # Exempt authors' PRs are never touched, not even to clear a label.
        decision: core.GateDecision = {"outcome": "not_in_scope", "reason": "exempt"}
        assert core.gate_action(decision, label_present, close_assigned_other) == "none"

    def test_no_linked_issue_clears_present_label(self) -> None:
        # e.g. the closing keyword was removed from the description
        decision: core.GateDecision = {
            "outcome": "not_in_scope",
            "reason": "no_linked_issue",
        }
        assert core.gate_action(decision, True, False) == "clear_label"

    def test_valid_clears_present_label(self) -> None:
        decision: core.GateDecision = {"outcome": "valid_assignment"}
        assert core.gate_action(decision, True, False) == "clear_label"

    def test_valid_without_label_noop(self) -> None:
        decision: core.GateDecision = {"outcome": "valid_assignment"}
        assert core.gate_action(decision, False, False) == "none"

    @pytest.mark.parametrize("close_assigned_other", [False, True])
    def test_unassigned_flags(self, close_assigned_other: bool) -> None:
        # An unclaimed issue never closes the PR, on open or in the sweep.
        assert core.gate_action(INVALID_DECISION, False, close_assigned_other) == (
            "flag"
        )

    @pytest.mark.parametrize("close_assigned_other", [False, True])
    def test_unassigned_already_flagged_not_recommented(
        self, close_assigned_other: bool
    ) -> None:
        # Reopening without fixing the assignment mustn't repost the comment.
        assert core.gate_action(INVALID_DECISION, True, close_assigned_other) == (
            "none"
        )

    @pytest.mark.parametrize("label_present", [False, True])
    def test_assigned_other_on_open_closes(self, label_present: bool) -> None:
        # Someone else holds the issue: comment and close, even on a reopen.
        assert (
            core.gate_action(ASSIGNED_OTHER_DECISION, label_present, True)
            == "flag_and_close"
        )

    def test_assigned_other_in_sweep_only_flags(self) -> None:
        # The daily re-check never closes: a lost assignment goes stale instead.
        assert core.gate_action(ASSIGNED_OTHER_DECISION, False, False) == "flag"
        assert core.gate_action(ASSIGNED_OTHER_DECISION, True, False) == "none"


class TestIssueIsActive:
    def test_open_pr_keeps_claim_even_when_old(self) -> None:
        assert core.issue_is_active(NOW, True, dt(99), 14) is True

    def test_recent_assignee_comment_active(self) -> None:
        assert core.issue_is_active(NOW, False, dt(13), 14) is True

    def test_stale_comment_inactive(self) -> None:
        assert core.issue_is_active(NOW, False, dt(15), 14) is False

    def test_no_pr_no_comment_inactive(self) -> None:
        assert core.issue_is_active(NOW, False, None, 14) is False

    def test_boundary_exactly_stale_days_inactive(self) -> None:
        assert core.issue_is_active(NOW, False, dt(14), 14) is False


class TestPrSubjectToStale:
    def test_exempt_author_never_subject(self) -> None:
        assert core.pr_subject_to_stale(True, False, False, dt(5), None) is False

    def test_draft_never_subject(self) -> None:
        assert core.pr_subject_to_stale(False, True, False, dt(5), None) is False

    def test_awaiting_contributor_is_subject(self) -> None:
        # changes requested, no re-review since
        assert core.pr_subject_to_stale(False, False, False, dt(5), None) is True

    def test_awaiting_review_not_subject(self) -> None:
        # author re-requested review after changes -> back in maintainers' court
        assert core.pr_subject_to_stale(False, False, False, dt(5), dt(2)) is False

    def test_no_changes_requested_not_subject(self) -> None:
        assert core.pr_subject_to_stale(False, False, False, None, None) is False

    def test_gated_is_subject(self) -> None:
        # Needs Issue Assignment: won't be reviewed, so the ball is with the author
        assert core.pr_subject_to_stale(False, False, True, None, None) is True

    def test_gated_after_rereview_still_subject(self) -> None:
        assert core.pr_subject_to_stale(False, False, True, dt(5), dt(2)) is True

    def test_gated_draft_not_subject(self) -> None:
        assert core.pr_subject_to_stale(False, True, True, None, None) is False

    def test_gated_exempt_not_subject(self) -> None:
        assert core.pr_subject_to_stale(True, False, True, None, None) is False


class TestPrStaleAction:
    def test_not_subject_no_label_noop(self) -> None:
        assert core.pr_stale_action(NOW, False, False, None, dt(99), 14, 7) == "none"

    def test_not_subject_clears_existing_label(self) -> None:
        out = core.pr_stale_action(NOW, False, True, dt(20), dt(99), 14, 7)
        assert out == "clear_stale"

    def test_active_author_clears_label(self) -> None:
        out = core.pr_stale_action(NOW, True, True, dt(20), dt(3), 14, 7)
        assert out == "clear_stale"

    def test_active_author_no_label_noop(self) -> None:
        assert core.pr_stale_action(NOW, True, False, None, dt(3), 14, 7) == "none"

    def test_inactive_marks_stale(self) -> None:
        out = core.pr_stale_action(NOW, True, False, None, dt(15), 14, 7)
        assert out == "mark_stale"

    def test_recent_mark_waits(self) -> None:
        # warned 4d ago: inside the 7-day close window
        assert core.pr_stale_action(NOW, True, True, dt(4), dt(18), 14, 7) == "none"

    def test_mark_older_than_close_window_closes(self) -> None:
        out = core.pr_stale_action(NOW, True, True, dt(8), dt(22), 14, 7)
        assert out == "close"

    def test_close_counts_from_mark_not_from_inactivity(self) -> None:
        # Author inactive 40d but the engine only warned 2d ago: the close
        # countdown runs from the warning, so it waits.
        assert core.pr_stale_action(NOW, True, True, dt(2), dt(40), 14, 7) == "none"

    def test_foreign_label_remarked_not_closed(self) -> None:
        # Stale label present but the engine never applied it (no label event):
        # warn first, never close cold.
        out = core.pr_stale_action(NOW, True, True, None, dt(40), 14, 7)
        assert out == "mark_stale"

    def test_no_action_ever_treated_inactive(self) -> None:
        out = core.pr_stale_action(NOW, True, False, None, None, 14, 7)
        assert out == "mark_stale"


class FakeClient:
    def __init__(
        self,
        prs: list[core.OpenPRState],
        linked: dict[int, list[core.LinkedIssue]] | None = None,
        activity: dict[int, core.IssueActivity] | None = None,
        exempt: set[str] | None = None,
        exact_comments: dict[int, datetime] | None = None,
        exact_pr_authors: dict[int, list[str]] | None = None,
    ) -> None:
        self._prs = prs
        self._linked = linked or {}
        self._activity = activity or {}
        self._exempt = exempt or set()
        self._exact_comments = exact_comments or {}
        self._exact_pr_authors = exact_pr_authors or {}
        self.added: list[tuple[int, tuple[str, ...]]] = []
        self.removed: list[tuple[int, str]] = []
        self.comments: list[tuple[int, str]] = []
        self.unassigned: list[tuple[int, tuple[str, ...]]] = []
        self.closed: list[int] = []
        self.exact_comment_reads: list[int] = []
        self.exempt_lookups: list[str] = []

    def iter_open_pull_requests_review_state(self) -> Iterator[core.OpenPRState]:
        return iter(self._prs)

    def linked_issues_for_pr(self, number: int) -> list[core.LinkedIssue]:
        return self._linked.get(number, [])

    def list_open_assigned_issue_numbers(self) -> list[int]:
        return sorted(self._activity)

    def issue_activity(self, number: int) -> core.IssueActivity:
        return self._activity.get(
            number,
            {
                "assignees": [],
                "assigned_at": None,
                "comments": [],
                "comments_truncated": False,
                "open_pr_authors": [],
                "crossrefs_truncated": False,
            },
        )

    def latest_comment_at_since(
        self, number: int, logins: set[str], since: datetime
    ) -> datetime | None:
        self.exact_comment_reads.append(number)
        found = self._exact_comments.get(number)
        return found if found is not None and found >= since else None

    def open_pr_authors_exact(self, number: int) -> list[str]:
        return self._exact_pr_authors.get(number, [])

    def is_exempt_collaborator(self, username: str) -> bool:
        self.exempt_lookups.append(username)
        return username in self._exempt

    def add_labels(self, number: int, labels: list[str]) -> None:
        self.added.append((number, tuple(labels)))

    def remove_label(self, number: int, label: str) -> None:
        self.removed.append((number, label))

    def comment(self, number: int, body: str) -> None:
        self.comments.append((number, body))

    def remove_assignees(self, number: int, assignees: list[str]) -> None:
        self.unassigned.append((number, tuple(assignees)))

    def close_pull_request(self, number: int) -> None:
        self.closed.append(number)


def pr(
    number: int,
    *,
    draft: bool = False,
    author: str | None = "alice",
    author_association: str | None = "NONE",
    author_is_bot: bool = False,
    linked_issues: list[core.LinkedIssue] | None = None,
    reviews: list[core.Review] | None = None,
    review_requests: list[core.ReviewRequest] | None = None,
    has_pending_review_requests: bool = False,
    last_commit_at: datetime | None = None,
    comments: list[core.Comment] | None = None,
    comments_truncated: bool = False,
    reopened_events: list[core.Comment] | None = None,
    labels: list[str] | None = None,
    stale_marked_at: datetime | None = None,
    gate_marked_at: datetime | None = None,
) -> core.OpenPRState:
    return {
        "number": number,
        "is_draft": draft,
        "author": author,
        "author_association": author_association,
        "author_is_bot": author_is_bot,
        "linked_issues": linked_issues if linked_issues is not None else [],
        "reviews": reviews if reviews is not None else [],
        "review_requests": review_requests if review_requests is not None else [],
        "has_pending_review_requests": has_pending_review_requests,
        "last_commit_at": last_commit_at,
        "comments": comments if comments is not None else [],
        "comments_truncated": comments_truncated,
        "reopened_events": reopened_events if reopened_events is not None else [],
        "labels": labels if labels is not None else [],
        "stale_marked_at": stale_marked_at,
        "gate_marked_at": gate_marked_at,
    }


def rereq(actor: str, days_ago: int) -> core.ReviewRequest:
    return {"actor": actor, "requested_at": dt(days_ago)}


AWAITING = core.AWAITING_REVIEW_LABEL
GATE = core.GATE_LABEL


class TestReconcileAll:
    def test_adds_when_wanted_and_absent(self) -> None:
        client = FakeClient([pr(1)])
        label_awaiting_review.reconcile_all(client)
        assert client.added == [(1, (AWAITING,))]
        assert client.removed == []

    def test_triage_author_not_labeled(self) -> None:
        # GITHUB_TOKEN reports a private org member as CONTRIBUTOR.
        client = FakeClient([pr(1, author_association="CONTRIBUTOR")], exempt={"alice"})
        label_awaiting_review.reconcile_all(client)
        assert client.added == []

    def test_removes_when_unwanted_and_present(self) -> None:
        client = FakeClient([pr(2, draft=True, labels=[AWAITING])])
        label_awaiting_review.reconcile_all(client)
        assert client.removed == [(2, AWAITING)]
        assert client.added == []

    def test_gated_pr_not_labeled(self) -> None:
        client = FakeClient([pr(20, labels=[GATE])])
        label_awaiting_review.reconcile_all(client)
        assert client.added == []
        assert client.removed == []

    def test_gated_pr_loses_awaiting_review(self) -> None:
        client = FakeClient([pr(21, labels=[GATE, AWAITING])])
        label_awaiting_review.reconcile_all(client)
        assert client.removed == [(21, AWAITING)]
        assert client.added == []

    def test_exempt_author_skipped(self) -> None:
        client = FakeClient([pr(22, author_association="MEMBER")])
        label_awaiting_review.reconcile_all(client)
        assert client.added == []
        assert client.removed == []

    def test_noop_when_already_correct(self) -> None:
        client = FakeClient(
            [
                pr(3, labels=[AWAITING]),
                pr(4, draft=True),
            ]
        )
        label_awaiting_review.reconcile_all(client)
        assert client.added == []
        assert client.removed == []

    def test_awaiting_contributor_pr_gets_label_removed(self) -> None:
        client = FakeClient(
            [
                pr(
                    5,
                    linked_issues=[{"number": 50, "assignees": ["alice"]}],
                    reviews=[review("CHANGES_REQUESTED", 3)],
                    labels=[AWAITING],
                )
            ]
        )
        label_awaiting_review.reconcile_all(client)
        assert client.removed == [(5, AWAITING)]
        assert client.added == []

    def test_push_alone_does_not_label(self) -> None:
        # A commit after changes-requested is no longer enough; without a
        # re-review request the PR stays in the contributor's court.
        client = FakeClient([pr(6, reviews=[review("CHANGES_REQUESTED", 3)])])
        label_awaiting_review.reconcile_all(client)
        assert client.added == []
        assert client.removed == []

    def test_rereview_request_relabels(self) -> None:
        client = FakeClient(
            [
                pr(
                    7,
                    reviews=[review("CHANGES_REQUESTED", 3)],
                    review_requests=[rereq("alice", 1)],
                )
            ]
        )
        label_awaiting_review.reconcile_all(client)
        assert client.added == [(7, (AWAITING,))]

    def test_rereview_request_by_non_contributor_ignored(self) -> None:
        # A maintainer wrangling reviewers isn't the contributor signalling ready.
        client = FakeClient(
            [
                pr(
                    8,
                    author="alice",
                    reviews=[review("CHANGES_REQUESTED", 3)],
                    review_requests=[rereq("maintainer", 1)],
                )
            ]
        )
        label_awaiting_review.reconcile_all(client)
        assert client.added == []
        assert client.removed == []

    def test_approved_pr_loses_label(self) -> None:
        # Fully approved -> awaiting merge; a manual label removal must not
        # be reverted by the nightly reconcile (GH#65029).
        client = FakeClient([pr(9, reviews=[review("APPROVED", 1)], labels=[AWAITING])])
        label_awaiting_review.reconcile_all(client)
        assert client.removed == [(9, AWAITING)]
        assert client.added == []

    def test_approved_pr_not_relabeled(self) -> None:
        client = FakeClient([pr(10, reviews=[review("APPROVED", 1)])])
        label_awaiting_review.reconcile_all(client)
        assert client.added == []
        assert client.removed == []

    def test_approval_with_pending_request_stays_labeled(self) -> None:
        # Another reviewer's review is still requested, so the PR is not
        # fully approved and remains awaiting review.
        client = FakeClient(
            [
                pr(
                    11,
                    reviews=[review("APPROVED", 1)],
                    has_pending_review_requests=True,
                    labels=[AWAITING],
                )
            ]
        )
        label_awaiting_review.reconcile_all(client)
        assert client.added == []
        assert client.removed == []

    def test_approval_beside_changes_request_stays_awaiting_contributor(
        self,
    ) -> None:
        # One reviewer approved, another still has changes requested: the
        # ball stays with the contributor, so no Awaiting Review label.
        client = FakeClient(
            [
                pr(
                    12,
                    reviews=[
                        review("CHANGES_REQUESTED", 3, author="alpha"),
                        review("APPROVED", 1, author="beta"),
                    ],
                    labels=[AWAITING],
                )
            ]
        )
        label_awaiting_review.reconcile_all(client)
        assert client.removed == [(12, AWAITING)]
        assert client.added == []


STALE = core.STALE_LABEL


def activity(
    comments: list[core.Comment],
    assignees: list[str] | None = None,
    assigned_at: datetime | None = None,
    comments_truncated: bool = False,
    open_pr_authors: list[str] | None = None,
    crossrefs_truncated: bool = False,
) -> core.IssueActivity:
    return {
        "assignees": assignees if assignees is not None else [],
        "assigned_at": assigned_at,
        "comments": comments,
        "comments_truncated": comments_truncated,
        "open_pr_authors": open_pr_authors if open_pr_authors is not None else [],
        "crossrefs_truncated": crossrefs_truncated,
    }


def ago(days: int) -> datetime:
    # The sweeps read the wall clock, so fixtures are relative to real now.
    return datetime.now(UTC) - timedelta(days=days)  # noqa: TID251


def changes(days_ago: int) -> list[core.Review]:
    # A member changes-requested review, dated relative to real now (the sweep's
    # clock anchors on this time, so it must line up with the ``ago``-based fixtures).
    return [
        {
            "author": "maint",
            "state": "CHANGES_REQUESTED",
            "submitted_at": ago(days_ago),
            "author_association": "MEMBER",
        }
    ]


class TestRunPrStaleSweep:
    def test_marks_stale_when_author_inactive(self) -> None:
        client = FakeClient([pr(1, reviews=changes(30), last_commit_at=ago(20))])
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == [(1, (STALE,))]
        assert client.comments == [(1, messages.pr_marked_stale())]
        assert client.closed == []

    def test_active_author_clears_stale(self) -> None:
        client = FakeClient(
            [pr(2, reviews=changes(30), last_commit_at=ago(2), labels=[STALE])]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.removed == [(2, STALE)]
        assert client.added == []

    def test_recent_changes_request_floors_clock(self) -> None:
        # Author pushed 30d ago, then review took a while and changes were
        # requested only 2d ago. The clock runs from the review, not the push,
        # so the PR is NOT stale — review latency never penalizes the author.
        client = FakeClient([pr(3, reviews=changes(2), last_commit_at=ago(30))])
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.closed == []

    def test_linked_issue_comment_prevents_stale(self) -> None:
        # PR untouched 20d, but the author commented on a linked issue 2d ago.
        client = FakeClient(
            [
                pr(
                    4,
                    linked_issues=[{"number": 40, "assignees": ["alice"]}],
                    reviews=changes(30),
                    last_commit_at=ago(20),
                )
            ],
            activity={40: activity([{"author": "alice", "created_at": ago(2)}])},
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.removed == []

    def test_linked_issue_comment_clears_existing_stale(self) -> None:
        client = FakeClient(
            [pr(5, reviews=changes(30), last_commit_at=ago(20), labels=[STALE])],
            activity={50: activity([{"author": "alice", "created_at": ago(2)}])},
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.removed == [(5, STALE)]

    def test_exempt_author_never_stale(self) -> None:
        client = FakeClient(
            [
                pr(
                    6,
                    author_association="MEMBER",
                    reviews=changes(30),
                    last_commit_at=ago(99),
                )
            ]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.closed == []

    def test_awaiting_review_not_swept(self) -> None:
        # No changes requested -> maintainers' court -> never stale, even if old.
        client = FakeClient([pr(7, last_commit_at=ago(99))])
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.closed == []

    def test_closes_and_unassigns_after_window(self) -> None:
        client = FakeClient(
            [
                pr(
                    8,
                    linked_issues=[{"number": 80, "assignees": ["alice", "bob"]}],
                    reviews=changes(30),
                    last_commit_at=ago(22),
                    labels=[STALE],
                    stale_marked_at=ago(8),
                )
            ],
            linked={8: [{"number": 80, "assignees": ["alice", "bob"]}]},
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.closed == [8]
        assert client.unassigned == [(80, ("alice",))]
        assert client.comments == [
            (8, messages.pr_closed_stale()),
            (80, messages.issue_freed_stale_pr()),
        ]

    def test_stale_within_close_window_waits(self) -> None:
        client = FakeClient(
            [
                pr(
                    9,
                    reviews=changes(30),
                    last_commit_at=ago(18),
                    labels=[STALE],
                    stale_marked_at=ago(4),
                )
            ]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.closed == []
        assert client.removed == []
        assert client.added == []

    def test_close_counts_from_mark_not_from_inactivity(self) -> None:
        # Author inactive far past 14+7, but the engine warned only 2d ago.
        client = FakeClient(
            [
                pr(
                    10,
                    reviews=changes(60),
                    last_commit_at=ago(50),
                    labels=[STALE],
                    stale_marked_at=ago(2),
                )
            ]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.closed == []
        assert client.added == []
        assert client.removed == []

    def test_foreign_stale_label_recycled_with_warning(self) -> None:
        # Label present but the engine never applied it (human / old bot):
        # cycle the label for a fresh event and warn — never close cold.
        client = FakeClient(
            [pr(11, reviews=changes(60), last_commit_at=ago(50), labels=[STALE])]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.closed == []
        assert client.removed == [(11, STALE)]
        assert client.added == [(11, (STALE,))]
        assert client.comments == [(11, messages.pr_marked_stale())]

    @pytest.mark.parametrize("actor", ["alice", "maint"])
    def test_reopen_counts_as_activity(self, actor: str) -> None:
        # Reopening — whether by the author or a maintainer — is an explicit
        # act of keeping the PR alive; it must not be insta-reclosed.
        client = FakeClient(
            [
                pr(
                    12,
                    reviews=changes(30),
                    last_commit_at=ago(20),
                    reopened_events=[{"author": actor, "created_at": ago(2)}],
                )
            ]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.closed == []

    def test_author_review_reply_counts_as_activity(self) -> None:
        # An inline reply creates an implicit COMMENTED review by the author.
        reply: core.Review = {
            "author": "alice",
            "state": "COMMENTED",
            "submitted_at": ago(2),
            "author_association": "NONE",
        }
        client = FakeClient(
            [pr(13, reviews=[*changes(30), reply], last_commit_at=ago(20))]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.closed == []

    def test_truncated_comments_checked_exactly_before_marking(self) -> None:
        client = FakeClient(
            [
                pr(
                    14,
                    reviews=changes(30),
                    last_commit_at=ago(20),
                    comments_truncated=True,
                )
            ],
            exact_comments={14: ago(2)},
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.exact_comment_reads == [14]
        assert client.added == []

    def test_untruncated_comments_skip_exact_read(self) -> None:
        client = FakeClient([pr(15, reviews=changes(30), last_commit_at=ago(20))])
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.exact_comment_reads == []
        assert client.added == [(15, (STALE,))]

    def test_gated_pr_marks_stale_without_review(self) -> None:
        # No changes requested — but the PR is gated, so the author's
        # inactivity counts and it goes stale like any awaiting-author PR.
        client = FakeClient(
            [
                pr(
                    16,
                    linked_issues=[{"number": 160, "assignees": []}],
                    labels=[GATE],
                    gate_marked_at=ago(15),
                    last_commit_at=ago(40),
                )
            ],
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.removed == []
        assert client.added == [(16, (STALE,))]
        assert client.comments == [(16, messages.pr_marked_stale(160))]
        assert client.closed == []

    def test_gated_pr_clock_floors_at_label(self) -> None:
        # Old commit, but the gate label was only applied 2d ago: the clock
        # runs from the bot's comment, not from the commit.
        client = FakeClient(
            [
                pr(
                    17,
                    linked_issues=[{"number": 170, "assignees": []}],
                    labels=[GATE],
                    gate_marked_at=ago(2),
                    last_commit_at=ago(40),
                )
            ],
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.removed == []

    def test_gated_pr_author_now_assigned_is_ungated(self) -> None:
        # The author ran /take since: drop the gate label and, with no changes
        # requested, the PR is back in the maintainers' court — Stale clears.
        client = FakeClient(
            [
                pr(
                    18,
                    linked_issues=[{"number": 180, "assignees": ["alice"]}],
                    labels=[GATE, STALE],
                    gate_marked_at=ago(30),
                    last_commit_at=ago(40),
                    stale_marked_at=ago(10),
                )
            ],
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.removed == [(18, GATE), (18, STALE)]
        assert client.added == []
        assert client.closed == []

    def test_gated_pr_without_linked_issue_is_ungated(self) -> None:
        # Closing keyword removed from the description: out of the gate's scope.
        client = FakeClient(
            [pr(19, labels=[GATE], gate_marked_at=ago(30), last_commit_at=ago(40))]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.removed == [(19, GATE)]
        assert client.added == []

    def test_gated_pr_still_invalid_keeps_label(self) -> None:
        # Issue now held by someone else: label stays, stale engine proceeds.
        client = FakeClient(
            [
                pr(
                    20,
                    linked_issues=[{"number": 200, "assignees": ["bob"]}],
                    labels=[GATE],
                    gate_marked_at=ago(15),
                    last_commit_at=ago(40),
                )
            ],
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.removed == []
        assert client.added == [(20, (STALE,))]
        # The warning points at claiming the issue, not at re-requesting
        # review, which does nothing for a gated PR.
        [(_, body)] = client.comments
        assert body == messages.pr_marked_stale(200)
        assert "`/take` on #200" in body
        assert "re-request a review" not in body
        assert "re-request a review" in messages.pr_marked_stale()

    def test_gated_pr_close_frees_no_issue(self) -> None:
        # The author never held the issue, so closing unassigns nothing.
        client = FakeClient(
            [
                pr(
                    21,
                    linked_issues=[{"number": 210, "assignees": ["bob"]}],
                    labels=[GATE, STALE],
                    gate_marked_at=ago(30),
                    last_commit_at=ago(40),
                    stale_marked_at=ago(8),
                )
            ],
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.closed == [21]
        assert client.unassigned == []
        assert client.comments == [(21, messages.pr_closed_stale())]

    def test_gated_draft_not_swept(self) -> None:
        client = FakeClient(
            [
                pr(
                    22,
                    linked_issues=[{"number": 220, "assignees": []}],
                    draft=True,
                    labels=[GATE],
                    gate_marked_at=ago(30),
                    last_commit_at=ago(40),
                )
            ],
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.removed == []

    def test_lost_assignment_is_reflagged(self) -> None:
        # The author held the issue when the gate last passed, then lost it
        # (/untake, inactivity release). The daily reconcile re-applies the
        # label with the gate comment; the stale clock starts from that
        # comment, so an old commit doesn't make it stale in the same run.
        client = FakeClient(
            [
                pr(
                    24,
                    linked_issues=[{"number": 240, "assignees": []}],
                    labels=[AWAITING],
                    last_commit_at=ago(40),
                )
            ]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == [(24, (GATE,))]
        assert client.comments == [(24, messages.gate_unassigned("alice", 240))]
        assert client.removed == []
        assert client.closed == []

    def test_issue_taken_by_other_is_reflagged(self) -> None:
        client = FakeClient(
            [
                pr(
                    25,
                    linked_issues=[{"number": 250, "assignees": ["bob"]}],
                    last_commit_at=ago(40),
                )
            ]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == [(25, (GATE,))]
        assert client.comments == [
            (25, messages.gate_assigned_other("alice", 250, "bob"))
        ]
        assert client.closed == []

    def test_valid_assignment_without_label_untouched(self) -> None:
        client = FakeClient(
            [
                pr(
                    26,
                    linked_issues=[{"number": 260, "assignees": ["alice"]}],
                    last_commit_at=ago(40),
                )
            ]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.removed == []
        assert client.comments == []

    def test_bot_author_not_flagged(self) -> None:
        client = FakeClient(
            [
                pr(
                    27,
                    author="dependabot",
                    author_is_bot=True,
                    linked_issues=[{"number": 270, "assignees": []}],
                    last_commit_at=ago(40),
                )
            ]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.comments == []

    def test_exempt_author_not_flagged(self) -> None:
        client = FakeClient(
            [
                pr(
                    28,
                    author_association="COLLABORATOR",
                    linked_issues=[{"number": 280, "assignees": []}],
                    last_commit_at=ago(40),
                )
            ]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.comments == []

    def test_gated_exempt_author_left_alone(self) -> None:
        # Exempt PRs are outside the engine entirely: no re-check, no stale.
        client = FakeClient(
            [
                pr(
                    23,
                    author_association="MEMBER",
                    labels=[GATE],
                    gate_marked_at=ago(30),
                    last_commit_at=ago(40),
                )
            ]
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.removed == []

    def test_triage_author_never_stale(self) -> None:
        # GITHUB_TOKEN reports a private org member as CONTRIBUTOR.
        client = FakeClient(
            [
                pr(
                    24,
                    author_association="CONTRIBUTOR",
                    reviews=changes(30),
                    last_commit_at=ago(99),
                )
            ],
            exempt={"alice"},
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.comments == []
        assert client.closed == []
        assert client.exempt_lookups == ["alice"]

    def test_triage_author_stale_label_cleared(self) -> None:
        client = FakeClient(
            [
                pr(
                    25,
                    author_association="CONTRIBUTOR",
                    reviews=changes(30),
                    last_commit_at=ago(99),
                    labels=[STALE],
                    stale_marked_at=ago(8),
                )
            ],
            exempt={"alice"},
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.removed == [(25, STALE)]
        assert client.closed == []

    def test_triage_author_not_gated(self) -> None:
        client = FakeClient(
            [
                pr(
                    26,
                    author_association="CONTRIBUTOR",
                    linked_issues=[{"number": 260, "assignees": []}],
                    last_commit_at=ago(40),
                )
            ],
            exempt={"alice"},
        )
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.comments == []
        assert client.exempt_lookups == ["alice"]

    def test_no_access_lookup_when_no_action_due(self) -> None:
        # Awaiting review and not gated: the sweep would do nothing, so it
        # must not spend an API request on the author's access.
        client = FakeClient([pr(27, last_commit_at=ago(99))])
        unassign_inactive.run_pr_stale_sweep(client)
        assert client.added == []
        assert client.exempt_lookups == []


class TestRunGate:
    @staticmethod
    def event_pr(association: str) -> dict:
        return {
            "number": 40,
            "author_association": association,
            "user": {"login": "alice", "type": "User"},
            "labels": [],
        }

    def test_flags_unassigned_author(self) -> None:
        client = FakeClient([], linked={40: [{"number": 400, "assignees": []}]})
        gate.run_gate(client, self.event_pr("CONTRIBUTOR"))
        assert client.added == [(40, (GATE,))]

    @pytest.mark.parametrize("assignees", [[], ["bob"]])
    def test_triage_author_not_flagged(self, assignees: list[str]) -> None:
        # GITHUB_TOKEN reports a private org member as CONTRIBUTOR.
        client = FakeClient(
            [],
            linked={40: [{"number": 400, "assignees": assignees}]},
            exempt={"alice"},
        )
        gate.run_gate(client, self.event_pr("CONTRIBUTOR"))
        assert client.added == []
        assert client.comments == []
        assert client.closed == []


class TestRunPrClosed:
    @staticmethod
    def event(association: str) -> dict:
        return {
            "pull_request": {
                "number": 30,
                "merged": False,
                "author_association": association,
                "user": {"login": "alice", "type": "User"},
                "labels": [{"name": STALE}],
            }
        }

    def test_frees_linked_issues(self) -> None:
        client = FakeClient([], linked={30: [{"number": 300, "assignees": ["alice"]}]})
        unassign_inactive.run_pr_closed(client, self.event("CONTRIBUTOR"))
        assert client.unassigned == [(300, ("alice",))]

    def test_triage_author_keeps_linked_issues(self) -> None:
        client = FakeClient(
            [],
            linked={30: [{"number": 300, "assignees": ["alice"]}]},
            exempt={"alice"},
        )
        unassign_inactive.run_pr_closed(client, self.event("CONTRIBUTOR"))
        assert client.unassigned == []
        assert client.comments == []


class TestRunSweep:
    @pytest.fixture(autouse=True)
    def _rollout_long_past(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setattr(core, "ROLLOUT_CUTOFF", ago(100))

    def test_unassigns_inactive_assignee(self) -> None:
        client = FakeClient(
            [], activity={1: activity([], assignees=["alice"], assigned_at=ago(30))}
        )
        unassign_inactive.run_sweep(client)
        assert client.unassigned == [(1, ("alice",))]
        assert client.comments == [(1, messages.issue_unassigned_inactive(["alice"]))]

    def test_fresh_assignment_without_comment_kept(self) -> None:
        # Assigned 2d ago, never commented: the clock runs from the assignment.
        client = FakeClient(
            [], activity={2: activity([], assignees=["alice"], assigned_at=ago(2))}
        )
        unassign_inactive.run_sweep(client)
        assert client.unassigned == []

    def test_recent_assignee_comment_kept(self) -> None:
        client = FakeClient(
            [],
            activity={
                3: activity(
                    [{"author": "alice", "created_at": ago(3)}],
                    assignees=["alice"],
                    assigned_at=ago(30),
                )
            },
        )
        unassign_inactive.run_sweep(client)
        assert client.unassigned == []

    def test_open_pr_keeps_claim(self) -> None:
        client = FakeClient(
            [],
            activity={
                4: activity(
                    [],
                    assignees=["alice"],
                    assigned_at=ago(90),
                    open_pr_authors=["alice"],
                )
            },
        )
        unassign_inactive.run_sweep(client)
        assert client.unassigned == []

    def test_pre_rollout_assignment_gets_grace(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # Assignment long predates the cutoff: the clock runs from the cutoff,
        # so nothing is expired retroactively at rollout.
        monkeypatch.setattr(core, "ROLLOUT_CUTOFF", ago(5))
        client = FakeClient(
            [], activity={5: activity([], assignees=["alice"], assigned_at=ago(400))}
        )
        unassign_inactive.run_sweep(client)
        assert client.unassigned == []

    def test_exempt_assignee_never_unassigned(self) -> None:
        client = FakeClient(
            [],
            activity={6: activity([], assignees=["maint"], assigned_at=ago(90))},
            exempt={"maint"},
        )
        unassign_inactive.run_sweep(client)
        assert client.unassigned == []
        assert client.comments == []

    def test_only_non_exempt_co_assignee_unassigned(self) -> None:
        client = FakeClient(
            [],
            activity={
                7: activity([], assignees=["maint", "alice"], assigned_at=ago(90))
            },
            exempt={"maint"},
        )
        unassign_inactive.run_sweep(client)
        assert client.unassigned == [(7, ("alice",))]
        assert client.comments == [(7, messages.issue_unassigned_inactive(["alice"]))]

    def test_truncated_comments_checked_exactly(self) -> None:
        client = FakeClient(
            [],
            activity={
                8: activity(
                    [],
                    assignees=["alice"],
                    assigned_at=ago(30),
                    comments_truncated=True,
                )
            },
            exact_comments={8: ago(2)},
        )
        unassign_inactive.run_sweep(client)
        assert client.exact_comment_reads == [8]
        assert client.unassigned == []

    def test_truncated_crossrefs_checked_exactly(self) -> None:
        client = FakeClient(
            [],
            activity={
                9: activity(
                    [],
                    assignees=["alice"],
                    assigned_at=ago(30),
                    crossrefs_truncated=True,
                )
            },
            exact_pr_authors={9: ["alice"]},
        )
        unassign_inactive.run_sweep(client)
        assert client.unassigned == []


class TestGitHubClientErrors:
    @pytest.fixture
    def gh_results(self, monkeypatch: pytest.MonkeyPatch) -> list[object]:
        """Queue of results for ``gh`` calls: a stdout string or an exit code."""
        results: list[object] = []

        def fake_run(cmd: list[str], **kwargs: object) -> subprocess.CompletedProcess:
            result = results.pop(0)
            if isinstance(result, int):
                raise subprocess.CalledProcessError(
                    result, cmd, output="", stderr="gh: HTTP 502"
                )
            return subprocess.CompletedProcess(cmd, 0, stdout=result, stderr="")

        monkeypatch.setattr("scripts.issue_assignment.client.subprocess.run", fake_run)
        monkeypatch.setattr(
            "scripts.issue_assignment.client.time.sleep", lambda seconds: None
        )
        return results

    def test_gh_failure_notes_stderr(self, gh_results: list[object]) -> None:
        gh_results.append(1)
        with pytest.raises(subprocess.CalledProcessError) as excinfo:
            GitHubClient("o/r")._gh(["api", "x"])
        assert excinfo.value.__notes__ == ["gh stderr: gh: HTTP 502"]

    def test_graphql_retries_then_succeeds(self, gh_results: list[object]) -> None:
        gh_results.extend([1, 1, '{"data": {"repository": {"a": 1}}}'])
        result = GitHubClient("o/r")._graphql("query")
        assert result == {"a": 1}
        assert gh_results == []

    def test_graphql_raises_after_retries(self, gh_results: list[object]) -> None:
        gh_results.extend([1, 1, 1, '{"data": {"repository": {"a": 1}}}'])
        with pytest.raises(subprocess.CalledProcessError):
            GitHubClient("o/r")._graphql("query")
        assert gh_results == ['{"data": {"repository": {"a": 1}}}']
