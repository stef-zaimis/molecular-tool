"""
The generalised Gap / Average similarity site-subset search.

`find_best_site_subsets` is `find_best_five_site_sets` with k free per
objective. Every result here is checked against a deliberately naive
reference that walks `itertools.combinations` and scores each combination
through the untouched public `compute_metrics` - the DEFINITION of the
metrics - and demands exact equality, floats included (no `approx`).

Pinned:

* k = 5 with both objectives reproduces `find_best_five_site_sets` bit for bit;
* any k, either objective alone, or different k per objective, matches the
  reference;
* equal k -> one traversal; different k -> two; a disabled objective is never
  computed;
* `C(n, k)` is reported exactly and every combination is evaluated;
* a k above the number of sites, below 1, or not a whole number is refused
  before any work, and no other k is substituted;
* progress and cancellation ride the shared throttled checkpoints.
"""

from __future__ import annotations

import random
from itertools import combinations
from math import comb

import pytest

from molecular_diagnosis.core import (
    SiteSubsetRequestError,
    compute_metrics,
    find_best_five_site_sets,
    find_best_site_subsets,
)
from molecular_diagnosis.focal import ExactHeaders
from molecular_diagnosis.progress import (
    STAGE_SITE_OPTIMISATION,
    RunCancelled,
    RunObserver,
)

STRICT = "ACGT"
MIXED = "ACGTRYSWKMBDHVN-?"
REF = "focal_0|AU|Target"


def alignment(n_focal: int, n_other: int, length: int, alphabet: str, seed: int):
    rng = random.Random(seed)
    sequences: dict[str, str] = {}
    for index in range(n_focal):
        sequences[f"focal_{index}|AU|Target"] = "".join(
            rng.choice(alphabet) for _ in range(length)
        )
    for index in range(n_other):
        sequences[f"other_{index}|FR|Contrast"] = "".join(
            rng.choice(alphabet) for _ in range(length)
        )
    return sequences


def reference(sequences, ref_id, sites, focal, k, states=None):
    """
    The naive definition: every k-subset, scored by `compute_metrics`, the
    first strict minimum winning. Returns (count, gap score, gap sites, avg
    score, avg sites).
    """
    count = 0
    best_gap = best_gap_sites = best_avg = best_avg_sites = None
    for combo in combinations(sites, k):
        count += 1
        max_sim, avg_sim, _gap = compute_metrics(
            sequences=sequences,
            ref_id=ref_id,
            sites=combo,
            focal_strings=focal,
            diagnostic_states=states,
        )
        if best_gap is None or max_sim < best_gap:
            best_gap, best_gap_sites = max_sim, combo
        if best_avg is None or avg_sim < best_avg:
            best_avg, best_avg_sites = avg_sim, combo
    return count, best_gap, best_gap_sites, best_avg, best_avg_sites


class Recorder(RunObserver):
    def __init__(self) -> None:
        self.events: list[tuple[str, dict]] = []
        self.progress_calls: list[tuple] = []

    def event(self, name, /, **fields):
        self.events.append((name, fields))

    def progress(self, stage, /, *, current=None, total=None, detail=None):
        self.progress_calls.append((stage, current, total, detail))


# ---------------------------------------------------------------------------
# k = 5: the legacy search, reproduced exactly
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("seed", range(6))
def test_k5_both_objectives_matches_the_five_site_search_bit_for_bit(seed):
    sequences = alignment(3, 7, 14, MIXED, seed=100 + seed)
    sites = list(range(0, 14, 1))[:11]
    states = {site: "ACGT"[(site + seed) % 4] for site in sites}

    for diagnostic_states in (None, states):
        legacy = find_best_five_site_sets(
            sequences, REF, sites, ["Target"], diagnostic_states
        )
        general = find_best_site_subsets(
            sequences,
            REF,
            sites,
            ["Target"],
            diagnostic_states,
            gap_site_count=5,
            average_site_count=5,
        )
        assert general.gap.best_score == legacy.best_gap_score
        assert general.gap.best_sites == legacy.best_gap_sites
        assert general.average.best_score == legacy.best_avg_score
        assert general.average.best_sites == legacy.best_avg_sites
        assert general.gap.combinations_evaluated == legacy.total_combinations_tested
        assert general.average.combinations_evaluated == legacy.total_combinations_tested


# ---------------------------------------------------------------------------
# Arbitrary k, against the definition
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("k", [1, 2, 3, 4, 6, 7, 9])
@pytest.mark.parametrize("seed", range(3))
def test_any_k_matches_the_reference_exactly(k, seed):
    sequences = alignment(2, 6, 12, MIXED, seed=200 + seed)
    sites = [0, 2, 3, 5, 6, 8, 9, 10, 11]
    states = {site: "ACGT"[site % 4] for site in sites}

    count, gap, gap_sites, avg, avg_sites = reference(
        sequences, REF, sites, ["Target"], k, states
    )
    result = find_best_site_subsets(
        sequences, REF, sites, ["Target"], states, gap_site_count=k, average_site_count=k
    )
    assert result.gap.best_score == gap, f"{result.gap.best_score!r} != {gap!r}"
    assert result.gap.best_sites == gap_sites
    assert result.average.best_score == avg, f"{result.average.best_score!r} != {avg!r}"
    assert result.average.best_sites == avg_sites
    assert result.gap.combinations_evaluated == count == comb(len(sites), k)


def test_exact_headers_selector_matches_the_reference():
    sequences = alignment(3, 5, 10, MIXED, seed=7)
    focal = ExactHeaders(["focal_0|AU|Target", "focal_2|AU|Target"])
    # focal_1 is NOT focal here, so it is a comparison sequence.
    sites = list(range(8))
    for k in (2, 4):
        count, gap, gap_sites, avg, avg_sites = reference(sequences, REF, sites, focal, k)
        result = find_best_site_subsets(
            sequences, REF, sites, focal, gap_site_count=k, average_site_count=k
        )
        assert (result.gap.best_score, result.gap.best_sites) == (gap, gap_sites)
        assert (result.average.best_score, result.average.best_sites) == (avg, avg_sites)
        assert result.comparison_sequence_count == 6


def test_different_k_per_objective_matches_each_reference():
    sequences = alignment(2, 8, 12, MIXED, seed=31)
    sites = list(range(10))

    _, gap3, gap3_sites, _, _ = reference(sequences, REF, sites, ["Target"], 3)
    _, _, _, avg5, avg5_sites = reference(sequences, REF, sites, ["Target"], 5)

    recorder = Recorder()
    result = find_best_site_subsets(
        sequences,
        REF,
        sites,
        ["Target"],
        gap_site_count=3,
        average_site_count=5,
        observer=recorder,
    )
    assert (result.gap.best_score, result.gap.best_sites) == (gap3, gap3_sites)
    assert (result.average.best_score, result.average.best_sites) == (avg5, avg5_sites)
    assert result.gap.label == "Gap3"
    assert result.average.label == "Avg5"
    assert result.gap.combinations_total == comb(10, 3)
    assert result.average.combinations_total == comb(10, 5)

    # Two separate traversals, gap first.
    start = dict(recorder.events)["site_optimisation.start"]
    assert [t["siteCount"] for t in start["traversals"]] == [3, 5]
    details = [call[3] for call in recorder.progress_calls]
    assert details[0] == "gap:3"
    assert details[-1] == "average:5"


def test_gap_8_and_average_5():
    sequences = alignment(2, 6, 12, STRICT, seed=44)
    sites = list(range(11))
    _, gap8, gap8_sites, _, _ = reference(sequences, REF, sites, ["Target"], 8)
    _, _, _, avg5, avg5_sites = reference(sequences, REF, sites, ["Target"], 5)
    result = find_best_site_subsets(
        sequences, REF, sites, ["Target"], gap_site_count=8, average_site_count=5
    )
    assert (result.gap.best_score, result.gap.best_sites) == (gap8, gap8_sites)
    assert (result.average.best_score, result.average.best_sites) == (avg5, avg5_sites)
    assert [o.label for o in result.objectives] == ["Gap8", "Avg5"]


def test_equal_k_is_one_traversal_computing_both():
    sequences = alignment(2, 5, 10, MIXED, seed=3)
    recorder = Recorder()
    result = find_best_site_subsets(
        sequences, REF, list(range(9)), ["Target"],
        gap_site_count=4, average_site_count=4, observer=recorder,
    )
    start = dict(recorder.events)["site_optimisation.start"]
    assert start["traversals"] == [
        {"siteCount": 4, "gap": True, "average": True, "combinations": comb(9, 4)}
    ]
    ends = [fields for name, fields in recorder.events if name == "site_optimisation.traversal.end"]
    assert ends == [{"site_count": 4, "objectives": "gap+average", "tested": comb(9, 4)}]
    assert result.gap.combinations_evaluated == result.average.combinations_evaluated == comb(9, 4)


# ---------------------------------------------------------------------------
# One objective only
# ---------------------------------------------------------------------------


def test_gap_only_never_computes_the_average():
    sequences = alignment(2, 5, 10, MIXED, seed=12)
    sites = list(range(8))
    _, gap, gap_sites, _, _ = reference(sequences, REF, sites, ["Target"], 3)
    recorder = Recorder()
    result = find_best_site_subsets(
        sequences, REF, sites, ["Target"],
        gap_site_count=3, average_site_count=None, observer=recorder,
    )
    assert result.average is None
    assert [o.label for o in result.objectives] == ["Gap3"]
    assert (result.gap.best_score, result.gap.best_sites) == (gap, gap_sites)
    start = dict(recorder.events)["site_optimisation.start"]
    assert start["traversals"] == [
        {"siteCount": 3, "gap": True, "average": False, "combinations": comb(8, 3)}
    ]


def test_average_only_never_computes_the_gap():
    sequences = alignment(2, 5, 10, MIXED, seed=13)
    sites = list(range(8))
    _, _, _, avg, avg_sites = reference(sequences, REF, sites, ["Target"], 6)
    result = find_best_site_subsets(
        sequences, REF, sites, ["Target"], gap_site_count=None, average_site_count=6
    )
    assert result.gap is None
    assert [o.label for o in result.objectives] == ["Avg6"]
    assert (result.average.best_score, result.average.best_sites) == (avg, avg_sites)


def test_one_objective_alone_equals_the_same_objective_from_a_combined_search():
    sequences = alignment(2, 7, 12, MIXED, seed=55)
    sites = list(range(10))
    both = find_best_site_subsets(
        sequences, REF, sites, ["Target"], gap_site_count=4, average_site_count=4
    )
    gap_only = find_best_site_subsets(
        sequences, REF, sites, ["Target"], gap_site_count=4, average_site_count=None
    )
    avg_only = find_best_site_subsets(
        sequences, REF, sites, ["Target"], gap_site_count=None, average_site_count=4
    )
    assert gap_only.gap == both.gap
    assert avg_only.average == both.average


# ---------------------------------------------------------------------------
# Refusals: never a substituted k
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "gap, average, fragment",
    [
        (6, None, "asks for 6 sites"),
        (None, 9, "asks for 9 sites"),
        (3, 6, "asks for 6 sites"),
        (0, None, "at least 1"),
        (None, -2, "at least 1"),
        (True, None, "whole number"),
        (2.0, None, "whole number"),
    ],
)
def test_impossible_site_counts_are_refused_before_any_work(gap, average, fragment):
    sequences = alignment(2, 4, 8, STRICT, seed=1)
    recorder = Recorder()
    with pytest.raises(SiteSubsetRequestError) as caught:
        find_best_site_subsets(
            sequences, REF, [0, 1, 2, 3, 4], ["Target"],
            gap_site_count=gap, average_site_count=average, observer=recorder,
        )
    assert fragment in str(caught.value)
    # Nothing was searched or reported.
    assert recorder.events == []
    assert recorder.progress_calls == []


def test_the_message_names_how_many_sites_exist():
    sequences = alignment(2, 4, 8, STRICT, seed=1)
    with pytest.raises(SiteSubsetRequestError) as caught:
        find_best_site_subsets(
            sequences, REF, [0, 1, 2, 3], ["Target"], gap_site_count=5, average_site_count=None
        )
    assert "only 4 unique diagnostic site(s)" in str(caught.value)


def test_nothing_selected_is_refused():
    sequences = alignment(2, 4, 8, STRICT, seed=1)
    with pytest.raises(SiteSubsetRequestError, match="nothing to compute"):
        find_best_site_subsets(
            sequences, REF, [0, 1, 2], ["Target"], gap_site_count=None, average_site_count=None
        )


def test_k_equal_to_n_is_exactly_one_combination():
    sequences = alignment(2, 4, 8, MIXED, seed=8)
    result = find_best_site_subsets(
        sequences, REF, [1, 3, 5, 7], ["Target"], gap_site_count=4, average_site_count=4
    )
    assert result.gap.combinations_total == 1
    assert result.gap.best_sites == (1, 3, 5, 7)


def test_no_comparison_sequences_is_refused():
    sequences = {"focal_0|AU|Target": "ACGT", "focal_1|AU|Target": "ACGT"}
    with pytest.raises(ValueError, match="No non-focal sequences"):
        find_best_site_subsets(
            sequences, REF, [0, 1, 2], ["Target"], gap_site_count=2, average_site_count=None
        )


# ---------------------------------------------------------------------------
# Tie-breaking and order
# ---------------------------------------------------------------------------


def test_a_total_tie_is_won_by_the_first_combination_for_any_k():
    sequences = {
        "focal_0|AU|Target": "AAAAAAAA",
        "other_0|FR|Contrast": "CCCCCCCC",
        "other_1|DE|Contrast": "AAAAAAAA",
    }
    for k in (2, 3, 6):
        result = find_best_site_subsets(
            sequences, REF, list(range(8)), ["Target"], gap_site_count=k, average_site_count=k
        )
        assert result.gap.best_sites == tuple(range(k))
        assert result.average.best_sites == tuple(range(k))


def test_site_order_follows_the_supplied_list():
    sequences = alignment(2, 5, 10, MIXED, seed=21)
    sites = [7, 2, 9, 0, 4, 6]
    _, gap, gap_sites, avg, avg_sites = reference(sequences, REF, sites, ["Target"], 3)
    result = find_best_site_subsets(
        sequences, REF, sites, ["Target"], gap_site_count=3, average_site_count=3
    )
    assert result.gap.best_sites == gap_sites
    assert result.average.best_sites == avg_sites


# ---------------------------------------------------------------------------
# Progress and cancellation
# ---------------------------------------------------------------------------


def test_progress_reports_the_site_optimisation_stage_with_exact_totals():
    sequences = alignment(2, 4, 12, STRICT, seed=2)
    recorder = Recorder()
    find_best_site_subsets(
        sequences, REF, list(range(10)), ["Target"],
        gap_site_count=4, average_site_count=None, observer=recorder,
    )
    final = recorder.progress_calls[-1]
    assert final == (STAGE_SITE_OPTIMISATION, comb(10, 4), comb(10, 4), "gap:4")


class StopImmediately(RunObserver):
    def checkpoint(self):
        raise RunCancelled()


def test_cancellation_stops_the_search_at_a_checkpoint():
    sequences = alignment(2, 4, 16, STRICT, seed=2)
    # C(14, 5) = 2002 > the 256-iteration checkpoint interval.
    with pytest.raises(RunCancelled):
        find_best_site_subsets(
            sequences, REF, list(range(14)), ["Target"],
            gap_site_count=5, average_site_count=5, observer=StopImmediately(),
        )
