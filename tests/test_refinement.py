"""
The two-stage Molecular Diagnosis workflow on a project.

Stage 1 (`project.runMolecularDiagnosis`) is the primary diagnosis only: it
never runs the Gap / Average similarity optimisation, and its outputs stand on
their own. Stage 2 (`project.refineMolecularDiagnosis`) runs only on request,
over the primary diagnosis's retained context, and writes separate files.

Pinned here:

* Stage 1 completes without the site-subset search, says so in its report, and
  writes a workbook with only the `Full` sheet;
* nothing of Stage 2 happens until it is asked for;
* the default refinement (Gap5 + Avg5) reproduces exactly what the legacy
  combined pipeline computed and wrote for the same inputs;
* Gap only, Average only, and different k per objective;
* refusals: unknown/lost context (restart), changed inputs of every kind,
  nothing selected, and impossible site counts;
* stopping or failing a refinement removes only its own files, and the
  primary outputs and context survive.
"""

from __future__ import annotations

import json
import queue
import subprocess
import sys
import threading
import time
from math import comb
from pathlib import Path

import pytest
from openpyxl import load_workbook

from molecular_diagnosis.core import find_best_five_site_sets
from molecular_diagnosis.focal import ExactHeaders, partition_headers
from molecular_diagnosis.pipeline import run_pipeline_on_sequences
from molecular_diagnosis.progress import (
    STAGE_FIVE_SITE,
    STAGE_SITE_OPTIMISATION,
    STAGE_WRITING_REFINEMENT,
    RunCancelled,
    RunObserver,
)
from molecular_diagnosis.project.service import ProjectError, ProjectService
from molecular_diagnosis.service import projects as rpc
from molecular_diagnosis.service.diagnostics import CancellationRegistry, RunDiagnostics
from molecular_diagnosis.service.errors import ServiceError

REPO = Path(__file__).resolve().parents[1]

# Two identical focal sequences against six contrasts: the primary diagnosis
# (max size 2) finds 12 unique diagnostic sites, and the best Gap5 and Avg5
# subsets DIFFER, so a mix-up between the objectives cannot pass unnoticed.
RECORDS = [
    ("F1_target", "TGGCCAGTAGAT"),
    ("F2_target", "TGGCCAGTAGAT"),
    ("C0_other", "CGAATTTTAAAA"),
    ("C1_other", "TGCCAACTCAAG"),
    ("C2_other", "AAACCAAGAGTT"),
    ("C3_other", "CGGGCATATCAT"),
    ("C4_other", "TGGTATGGGAGT"),
    ("C5_other", "CATCCATGGGAT"),
]
FOCAL = ["F1_target", "F2_target"]
OPTIONS = {"minCandidateSize": 1, "maxCandidateSize": 2}


def both(gap=5, average=5):
    return {
        "gap": {"enabled": gap is not None, "siteCount": gap if gap is not None else 5},
        "average": {
            "enabled": average is not None,
            "siteCount": average if average is not None else 5,
        },
    }


def write_fasta(path, records):
    path.write_text(
        "".join(f">{header}\n{sequence}\n" for header, sequence in records), encoding="utf-8"
    )
    return path


@pytest.fixture()
def project(tmp_path):
    service = ProjectService(tmp_path / "proj")
    service.open_project("Refine")
    yield service
    service.close()


@pytest.fixture()
def primary(project, tmp_path):
    """A linked file, a saved focal set, and a completed primary diagnosis."""
    row, _ = project.link_fasta(str(write_fasta(tmp_path / "a.fasta", RECORDS)))
    set_id = project.save_focal_set(focal_set_id=None, title="t", headers=FOCAL)["id"]
    result = project.run_molecular_diagnosis(
        focal_set_id=set_id, fasta_file_ids=[row.id], single_file=True, options=dict(OPTIONS)
    )
    return {"file_id": row.id, "set_id": set_id, "result": result, "fasta": tmp_path / "a.fasta"}


def refine(project, primary, refinement=None, *, observer=None, **overrides):
    kwargs = dict(
        primary_result_id=primary["result"]["primaryResultId"],
        focal_set_id=primary["set_id"],
        fasta_file_ids=[primary["file_id"]],
        single_file=True,
        options=dict(OPTIONS),
        refinement=refinement if refinement is not None else both(),
    )
    kwargs.update(overrides)
    if observer is not None:
        kwargs["observer"] = observer
    return project.refine_molecular_diagnosis(**kwargs)


def outputs(project) -> list[str]:
    return sorted(path.name for path in project.outputs_dir.iterdir())


class StageRecorder(RunObserver):
    def __init__(self) -> None:
        self.stages: list[str] = []

    def stage(self, name, /, **fields):
        self.stages.append(name)
        return super().stage(name, **fields)


# ---------------------------------------------------------------------------
# Stage 1 alone
# ---------------------------------------------------------------------------


def test_stage_one_never_runs_the_site_subset_search(project, tmp_path):
    row, _ = project.link_fasta(str(write_fasta(tmp_path / "a.fasta", RECORDS)))
    set_id = project.save_focal_set(focal_set_id=None, title="t", headers=FOCAL)["id"]
    recorder = StageRecorder()
    result = project.run_molecular_diagnosis(
        focal_set_id=set_id,
        fasta_file_ids=[row.id],
        single_file=True,
        options=dict(OPTIONS),
        observer=recorder,
    )
    assert STAGE_FIVE_SITE not in recorder.stages
    assert STAGE_SITE_OPTIMISATION not in recorder.stages
    assert result["primaryResultId"]
    assert result["refinementInputs"] == {"uniqueSiteCount": 12, "comparisonSequenceCount": 6}


def test_stage_one_outputs_do_not_imply_a_refinement(primary):
    outputs_ = primary["result"]["outputs"]
    report = Path(outputs_["reportTxt"]).read_text(encoding="utf-8")
    assert "5-site" not in report
    assert "Gap / Average similarity site-subset optimisation: not computed" in report
    assert "Not computed in this primary diagnosis" in report
    # The primary scientific content is all still there.
    assert "Unique diagnostic sites:" in report
    assert "Full diagnosis (12 sites):" in report

    workbook = load_workbook(outputs_["workbookXlsx"])
    assert workbook.sheetnames == ["Full"]


def test_stage_one_writes_no_refinement_files(project, primary):
    names = outputs(project)
    assert not [name for name in names if "refinement" in name]
    assert len(names) == 3  # report, workbook, consensus


def test_stage_one_science_is_unchanged_by_the_split(project, primary):
    """The primary DMC result equals the legacy combined pipeline's."""
    sequences = dict(RECORDS)
    focal, non_focal = partition_headers(list(sequences), ExactHeaders(FOCAL))
    out = project.project_dir / "legacy"
    out.mkdir()
    legacy = run_pipeline_on_sequences(
        sequences=sequences,
        selectors=ExactHeaders(FOCAL),
        focal_headers=focal,
        non_focal_headers=non_focal,
        alignment_length=12,
        source_label="a.fasta",
        output_dir=out,
        max_combination_length=2,
    )
    assert primary["result"]["dmc"]["uniqueSites"] == legacy.dmc.unique
    assert primary["result"]["dmc"]["states"] == {
        str(site): state for site, state in legacy.dmc.states.items()
    }
    # And the legacy path still writes its Gap5 / Avg5 sheets.
    assert load_workbook(legacy.xlsx_output_path).sheetnames == ["Full", "Gap5", "Avg5"]


# ---------------------------------------------------------------------------
# Stage 2: results
# ---------------------------------------------------------------------------


def test_default_refinement_reproduces_the_legacy_five_site_search(project, primary):
    sequences = dict(RECORDS)
    dmc = primary["result"]["dmc"]
    states = {int(site): state for site, state in dmc["states"].items()}
    legacy = find_best_five_site_sets(
        sequences, "F1_target", dmc["uniqueSites"], ExactHeaders(FOCAL), states
    )

    refined = refine(project, primary)
    gap, average = refined["objectives"]
    assert (gap["label"], average["label"]) == ("Gap5", "Avg5")
    assert tuple(gap["sites"]) == legacy.best_gap_sites
    assert gap["score"] == legacy.best_gap_score
    assert tuple(average["sites"]) == legacy.best_avg_sites
    assert average["score"] == legacy.best_avg_score
    assert gap["sites"] != average["sites"]  # the fixture discriminates them
    assert gap["combinationsTotal"] == gap["combinationsEvaluated"] == comb(12, 5)
    # Exact decimal strings too: a JSON number loses digits above 2^53 in the renderer.
    assert gap["combinationsTotalExact"] == gap["combinationsEvaluatedExact"] == str(comb(12, 5))
    assert gap["sharedTraversal"] is True
    assert gap["similarityGap"] == 1 - gap["score"]
    assert average["similarityGap"] is None
    assert refined["uniqueSiteCount"] == 12
    assert refined["comparisonSequenceCount"] == 6
    assert refined["referenceHeader"] == "F1_target"


def test_default_refinement_workbook_matches_the_legacy_sheets(project, primary):
    """Gap5 / Avg5 sheets: cell for cell what the old combined run wrote."""
    sequences = dict(RECORDS)
    focal, non_focal = partition_headers(list(sequences), ExactHeaders(FOCAL))
    out = project.project_dir / "legacy"
    out.mkdir()
    legacy = run_pipeline_on_sequences(
        sequences=sequences,
        selectors=ExactHeaders(FOCAL),
        focal_headers=focal,
        non_focal_headers=non_focal,
        alignment_length=12,
        source_label="a.fasta",
        output_dir=out,
        max_combination_length=2,
    )
    refined = refine(project, primary)

    old = load_workbook(legacy.xlsx_output_path)
    new = load_workbook(refined["outputs"]["workbookXlsx"])
    assert new.sheetnames == ["Gap5", "Avg5"]
    for name in ("Gap5", "Avg5"):
        old_rows = [[cell.value for cell in row] for row in old[name].iter_rows()]
        new_rows = [[cell.value for cell in row] for row in new[name].iter_rows()]
        assert new_rows == old_rows, name


def test_gap_only(project, primary):
    refined = refine(project, primary, both(gap=3, average=None))
    assert [o["label"] for o in refined["objectives"]] == ["Gap3"]
    assert refined["objectives"][0]["combinationsTotal"] == comb(12, 3)
    report = Path(refined["outputs"]["reportTxt"])
    assert report.name == "DMCs_refinement_Gap3.txt"
    text = report.read_text(encoding="utf-8")
    assert "Average similarity optimisation: not requested" in text
    assert "Avg" not in text.replace("Average", "")
    assert load_workbook(refined["outputs"]["workbookXlsx"]).sheetnames == ["Gap3"]


def test_average_only(project, primary):
    refined = refine(project, primary, both(gap=None, average=8))
    assert [o["label"] for o in refined["objectives"]] == ["Avg8"]
    assert Path(refined["outputs"]["workbookXlsx"]).name == "comparison_refinement_Avg8.xlsx"
    assert load_workbook(refined["outputs"]["workbookXlsx"]).sheetnames == ["Avg8"]
    text = Path(refined["outputs"]["reportTxt"]).read_text(encoding="utf-8")
    assert "Gap optimisation: not requested" in text


def test_different_counts_per_objective(project, primary):
    refined = refine(project, primary, both(gap=3, average=5))
    gap, average = refined["objectives"]
    assert (gap["label"], average["label"]) == ("Gap3", "Avg5")
    assert gap["combinationsTotal"] == comb(12, 3)
    assert average["combinationsTotal"] == comb(12, 5)
    assert gap["sharedTraversal"] is False
    text = Path(refined["outputs"]["reportTxt"]).read_text(encoding="utf-8")
    for expected in (
        "Gap3 - similarity gap optimisation",
        "Avg5 - average similarity optimisation",
        "Number of sites: 3",
        "Number of sites: 5",
        f"Combinations evaluated: {comb(12, 3)} of C(12, 3) = {comb(12, 3)}",
        f"Combinations evaluated: {comb(12, 5)} of C(12, 5) = {comb(12, 5)}",
        "Similarity gap (1 - maximum similarity):",
        "Primary report: DMCs_output.txt",
    ):
        assert expected in text, expected
    assert load_workbook(refined["outputs"]["workbookXlsx"]).sheetnames == ["Gap3", "Avg5"]


def test_refinement_never_touches_the_primary_files(project, primary):
    before = {
        name: (project.outputs_dir / name).read_bytes() for name in outputs(project)
    }
    refine(project, primary)
    for name, content in before.items():
        assert (project.outputs_dir / name).read_bytes() == content


def test_refinement_can_be_rerun_with_new_settings_without_stage_one(project, primary):
    first = refine(project, primary, both(gap=5, average=5))
    second = refine(project, primary, both(gap=2, average=7))
    assert [o["label"] for o in second["objectives"]] == ["Gap2", "Avg7"]
    third = refine(project, primary, both(gap=5, average=5))
    # Deterministic, and each run gets its own files.
    assert third["objectives"] == first["objectives"]
    assert third["outputs"]["reportTxt"] != first["outputs"]["reportTxt"]


# ---------------------------------------------------------------------------
# Stage 2: refusals
# ---------------------------------------------------------------------------


def refused(code, call):
    with pytest.raises(ProjectError) as caught:
        call()
    assert caught.value.code == code, caught.value.message
    return caught.value


def test_k_above_the_unique_site_count_is_refused(project, primary):
    error = refused("REFINE_SITE_COUNT_INVALID", lambda: refine(project, primary, both(13, None)))
    assert "only 12 unique diagnostic site(s)" in error.message
    refused("REFINE_SITE_COUNT_INVALID", lambda: refine(project, primary, both(5, 13)))
    refused("REFINE_SITE_COUNT_INVALID", lambda: refine(project, primary, both(0, 5)))
    assert not [name for name in outputs(project) if "refinement" in name]


def test_a_disabled_objectives_count_is_ignored(project, primary):
    settings = {"gap": {"enabled": True, "siteCount": 4}, "average": {"enabled": False, "siteCount": 99}}
    refined = refine(project, primary, settings)
    assert [o["label"] for o in refined["objectives"]] == ["Gap4"]


def test_nothing_selected_is_refused(project, primary):
    refused("REFINE_NOTHING_SELECTED", lambda: refine(project, primary, both(None, None)))


@pytest.mark.parametrize(
    "settings",
    [
        "gap5",
        {"gap": {"enabled": "yes", "siteCount": 5}},
        {"gap": {"enabled": True, "siteCount": "5"}},
        {"gap": {"enabled": True, "siteCount": True}},
        {"gap": {"enabled": True}},
    ],
)
def test_malformed_settings_are_refused(project, primary, settings):
    refused("REFINE_SETTINGS_INVALID", lambda: refine(project, primary, settings))


def test_an_unknown_primary_result_is_refused(project, primary):
    refused(
        "REFINE_CONTEXT_UNAVAILABLE",
        lambda: refine(project, primary, primary_result_id="not-a-real-id"),
    )


def test_a_restarted_backend_has_no_context(tmp_path):
    first = ProjectService(tmp_path / "proj")
    first.open_project("Refine")
    row, _ = first.link_fasta(str(write_fasta(tmp_path / "a.fasta", RECORDS)))
    set_id = first.save_focal_set(focal_set_id=None, title="t", headers=FOCAL)["id"]
    result = first.run_molecular_diagnosis(
        focal_set_id=set_id, fasta_file_ids=[row.id], single_file=True, options=dict(OPTIONS)
    )
    first.close()

    # A new process / reopened project: same database, no retained context.
    reopened = ProjectService(tmp_path / "proj", create_if_missing=False)
    try:
        state = {"file_id": row.id, "set_id": set_id, "result": result}
        refused("REFINE_CONTEXT_UNAVAILABLE", lambda: refine(reopened, state))
    finally:
        reopened.close()


def test_a_newer_primary_run_supersedes_the_old_context(project, primary):
    project.run_molecular_diagnosis(
        focal_set_id=primary["set_id"],
        fasta_file_ids=[primary["file_id"]],
        single_file=True,
        options=dict(OPTIONS),
    )
    refused("REFINE_CONTEXT_UNAVAILABLE", lambda: refine(project, primary))


def test_a_failed_newer_primary_run_also_withdraws_the_old_context(project, primary):
    with pytest.raises(ProjectError):
        project.run_molecular_diagnosis(
            focal_set_id=primary["set_id"],
            fasta_file_ids=[],
            single_file=True,
            options=dict(OPTIONS),
        )
    refused("REFINE_CONTEXT_UNAVAILABLE", lambda: refine(project, primary))


@pytest.mark.parametrize(
    "change",
    [
        {"ignoreGaps": True},
        {"giveBenefitOfDoubtToAmbiguousBases": True},
        {"minCandidateSize": 2},
        {"maxCandidateSize": 3},
    ],
)
def test_changed_options_refuse_the_refinement(project, primary, change):
    refused(
        "REFINE_INPUTS_CHANGED",
        lambda: refine(project, primary, options={**OPTIONS, **change}),
    )


def test_edited_focal_membership_refuses_the_refinement(project, primary):
    project.save_focal_set(
        focal_set_id=primary["set_id"], title="t", headers=["F1_target"]
    )
    refused("REFINE_INPUTS_CHANGED", lambda: refine(project, primary))


def test_a_changed_comparison_set_refuses_the_refinement(project, primary):
    project.save_focal_set(
        focal_set_id=primary["set_id"],
        title="t",
        headers=FOCAL,
        comparison_headers=["C0_other", "C1_other"],
    )
    refused("REFINE_INPUTS_CHANGED", lambda: refine(project, primary))


def test_another_focal_set_refuses_the_refinement(project, primary):
    other = project.save_focal_set(focal_set_id=None, title="o", headers=FOCAL)["id"]
    refused("REFINE_INPUTS_CHANGED", lambda: refine(project, primary, focal_set_id=other))


def test_a_different_scope_refuses_the_refinement(project, primary, tmp_path):
    extra, _ = project.link_fasta(
        str(write_fasta(tmp_path / "b.fasta", [("X_other", "A" * 12)]))
    )
    refused(
        "REFINE_INPUTS_CHANGED",
        lambda: refine(
            project,
            primary,
            fasta_file_ids=[primary["file_id"], extra.id],
            single_file=False,
        ),
    )


def test_an_edited_fasta_refuses_the_refinement(project, primary):
    edited = [(h, s) for h, s in RECORDS]
    edited[2] = ("C0_other", "TGGCCAGTAGAT"[:-1] + "C")
    write_fasta(primary["fasta"], edited)
    refused("REFINE_INPUTS_CHANGED", lambda: refine(project, primary))


def _rewrite_keeping_size_and_mtime(path: Path, records) -> None:
    """Change the bytes, then put the original size and timestamps back."""
    import os

    before = os.stat(path)
    original = path.read_bytes()
    write_fasta(path, records)
    assert path.read_bytes() != original
    assert path.stat().st_size == before.st_size
    os.utime(path, ns=(before.st_atime_ns, before.st_mtime_ns))
    after = os.stat(path)
    assert (after.st_size, after.st_mtime_ns) == (before.st_size, before.st_mtime_ns)


def _same_length_edit(records):
    """One comparison base swapped: same length, same headers, different bytes."""
    edited = list(records)
    header, sequence = edited[2]
    edited[2] = (header, ("A" if sequence[0] != "A" else "C") + sequence[1:])
    return edited


def test_an_edit_that_keeps_size_and_mtime_refuses_the_refinement(project, primary):
    """
    The session trusts a verified file while its size and mtime are unchanged,
    so this edit is invisible to the stat-based check. Stage 2 must still see
    it: it hashes the real bytes against those Stage 1 analysed.
    """
    _rewrite_keeping_size_and_mtime(primary["fasta"], _same_length_edit(RECORDS))
    error = refused("REFINE_INPUTS_CHANGED", lambda: refine(project, primary))
    assert "a.fasta" in error.message
    assert not any("refinement" in name for name in outputs(project))


def test_after_a_hidden_edit_stage_one_reads_the_real_contents(project, primary):
    """The refusal drops the stale session state, so 'run again' really rereads."""
    edited = _same_length_edit(RECORDS)
    _rewrite_keeping_size_and_mtime(primary["fasta"], edited)
    refused("REFINE_INPUTS_CHANGED", lambda: refine(project, primary))

    again = project.run_molecular_diagnosis(
        focal_set_id=primary["set_id"],
        fasta_file_ids=[primary["file_id"]],
        single_file=True,
        options=dict(OPTIONS),
    )
    context = project._primary_context
    assert context is not None
    assert context.sequences[edited[2][0]] == edited[2][1]
    refined = refine(project, {**primary, "result": again})
    assert [o["label"] for o in refined["objectives"]] == ["Gap5", "Avg5"]


def test_a_touch_with_identical_bytes_still_refines(project, primary):
    import os

    stat = os.stat(primary["fasta"])
    os.utime(primary["fasta"], ns=(stat.st_atime_ns, stat.st_mtime_ns + 10_000_000_000))
    assert refine(project, primary)["objectives"]


def test_a_missing_fasta_refuses_the_refinement(project, primary):
    primary["fasta"].unlink()
    refused("SOURCE_UNAVAILABLE", lambda: refine(project, primary))


# ---------------------------------------------------------------------------
# Stage 2: stopping and failing
# ---------------------------------------------------------------------------


class StopAt(RunDiagnostics):
    def __init__(self, stage: str, registry: CancellationRegistry) -> None:
        super().__init__("t", run_token="tok", cancellations=registry, log=lambda *a, **k: None)
        self._stop_stage = stage
        self._registry = registry

    def stage(self, name, /, **fields):
        if name == self._stop_stage:
            self._registry.request("tok")
        return super().stage(name, **fields)

    def progress(self, stage, /, **kwargs):
        if stage == self._stop_stage:
            self._registry.request("tok")
        super().progress(stage, **kwargs)


@pytest.mark.parametrize("stage", [STAGE_SITE_OPTIMISATION, "verifying_sources"])
def test_a_stopped_refinement_leaves_no_refinement_files(project, primary, stage):
    before = outputs(project)
    with pytest.raises(RunCancelled):
        refine(project, primary, observer=StopAt(stage, CancellationRegistry()))
    assert outputs(project) == before


def test_a_stop_while_writing_removes_only_the_refinement_files(project, primary):
    before = outputs(project)
    with pytest.raises(RunCancelled):
        refine(project, primary, observer=StopAt(STAGE_WRITING_REFINEMENT, CancellationRegistry()))
    assert outputs(project) == before


def test_the_primary_survives_a_stopped_refinement_and_can_be_refined_again(project, primary):
    with pytest.raises(RunCancelled):
        refine(project, primary, observer=StopAt(STAGE_SITE_OPTIMISATION, CancellationRegistry()))
    refined = refine(project, primary)
    assert [o["label"] for o in refined["objectives"]] == ["Gap5", "Avg5"]


def test_a_failing_writer_leaves_no_half_refinement(project, primary, monkeypatch):
    import molecular_diagnosis.refinement as refinement_module

    def explode(*_args, **_kwargs):
        raise OSError("disk full")

    monkeypatch.setattr(refinement_module, "write_refinement_workbook", explode)
    before = outputs(project)
    with pytest.raises(OSError):
        refine(project, primary)
    assert outputs(project) == before
    monkeypatch.undo()
    assert refine(project, primary)["objectives"]


def test_repeats_failures_and_stops_never_touch_an_earlier_refinement(
    project, primary, monkeypatch
):
    """
    The same settings again get NEW files; a later refinement that fails or is
    stopped removes only what it wrote itself. Every earlier file - primary
    and refinement - stays byte for byte as it was.
    """
    import molecular_diagnosis.refinement as refinement_module

    first = refine(project, primary)
    snapshot = {name: (project.outputs_dir / name).read_bytes() for name in outputs(project)}
    first_files = {Path(p).name for p in first["outputs"].values()}
    assert first_files <= set(snapshot)

    def unchanged():
        for name, content in snapshot.items():
            assert (project.outputs_dir / name).read_bytes() == content, name

    # Identical settings: new, numbered files; the first refinement's stay.
    again = refine(project, primary)
    again_files = {Path(p).name for p in again["outputs"].values()}
    assert again_files.isdisjoint(first_files)
    assert again["objectives"] == first["objectives"]
    unchanged()
    snapshot = {name: (project.outputs_dir / name).read_bytes() for name in outputs(project)}

    # A writer failure part-way through the SAME settings.
    def explode(*_args, **_kwargs):
        raise OSError("disk full")

    monkeypatch.setattr(refinement_module, "write_refinement_workbook", explode)
    with pytest.raises(OSError):
        refine(project, primary)
    monkeypatch.undo()
    assert outputs(project) == sorted(snapshot)
    unchanged()

    # A stop in each stage that can see files.
    for stage in (STAGE_SITE_OPTIMISATION, STAGE_WRITING_REFINEMENT):
        with pytest.raises(RunCancelled):
            refine(project, primary, observer=StopAt(stage, CancellationRegistry()))
        assert outputs(project) == sorted(snapshot)
        unchanged()


def test_a_large_search_is_stopped_part_way(project, tmp_path):
    """A refinement long enough to hit the ticker's checkpoints mid-search."""
    length = 24
    focal = "A" * length
    contrast = [
        "".join("C" if (site + shift) % 3 else "A" for site in range(length))
        for shift in range(3)
    ]
    records = [("F1_target", focal), ("F2_target", focal)] + [
        (f"C{i}_other", seq) for i, seq in enumerate(contrast)
    ]
    row, _ = project.link_fasta(str(write_fasta(tmp_path / "big.fasta", records)))
    set_id = project.save_focal_set(focal_set_id=None, title="t", headers=FOCAL)["id"]
    result = project.run_molecular_diagnosis(
        focal_set_id=set_id, fasta_file_ids=[row.id], single_file=True, options=dict(OPTIONS)
    )
    assert result["refinementInputs"]["uniqueSiteCount"] == length

    registry = CancellationRegistry()

    class StopMidSearch(RunDiagnostics):
        def progress(self, stage, /, *, current=None, **kwargs):
            if stage == STAGE_SITE_OPTIMISATION and current:
                registry.request("tok")
            super().progress(stage, current=current, **kwargs)

    observer = StopMidSearch(
        "t", run_token="tok", cancellations=registry, log=lambda *a, **k: None
    )
    before = outputs(project)
    with pytest.raises(RunCancelled):
        project.refine_molecular_diagnosis(
            primary_result_id=result["primaryResultId"],
            focal_set_id=set_id,
            fasta_file_ids=[row.id],
            single_file=True,
            options=dict(OPTIONS),
            refinement=both(gap=None, average=8),  # C(24, 8) = 735,471
            observer=observer,
        )
    # It stopped INSIDE the search, not at a later stage boundary.
    assert observer.last_stage == STAGE_SITE_OPTIMISATION
    assert outputs(project) == before


# ---------------------------------------------------------------------------
# The RPC boundary
# ---------------------------------------------------------------------------


@pytest.fixture()
def rpc_project(project, monkeypatch):
    monkeypatch.setitem(rpc._open, "current", project)
    yield project
    monkeypatch.delitem(rpc._open, "current", raising=False)


def test_the_rpc_method_refines(rpc_project, tmp_path):
    row, _ = rpc_project.link_fasta(str(write_fasta(tmp_path / "a.fasta", RECORDS)))
    set_id = rpc_project.save_focal_set(focal_set_id=None, title="t", headers=FOCAL)["id"]
    primary = rpc.run_project_molecular_diagnosis(
        {"focalSetId": set_id, "fastaFileIds": [row.id], "options": OPTIONS, "runToken": "p"}
    )
    refined = rpc.refine_project_molecular_diagnosis(
        {
            "primaryResultId": primary["primaryResultId"],
            "focalSetId": set_id,
            "fastaFileIds": [row.id],
            "singleFile": True,
            "options": OPTIONS,
            "refinement": both(gap=3, average=None),
            "runToken": "r",
        }
    )
    assert [o["label"] for o in refined["objectives"]] == ["Gap3"]
    json.dumps(refined)  # plain data only


def test_rpc_refusals_keep_their_code(rpc_project, tmp_path):
    row, _ = rpc_project.link_fasta(str(write_fasta(tmp_path / "a.fasta", RECORDS)))
    set_id = rpc_project.save_focal_set(focal_set_id=None, title="t", headers=FOCAL)["id"]
    with pytest.raises(ServiceError) as caught:
        rpc.refine_project_molecular_diagnosis(
            {
                "primaryResultId": "missing",
                "focalSetId": set_id,
                "fastaFileIds": [row.id],
                "options": OPTIONS,
                "refinement": both(),
            }
        )
    assert caught.value.code == "REFINE_CONTEXT_UNAVAILABLE"


def test_a_cancelled_rpc_refinement_is_its_own_outcome(rpc_project, tmp_path):
    row, _ = rpc_project.link_fasta(str(write_fasta(tmp_path / "a.fasta", RECORDS)))
    set_id = rpc_project.save_focal_set(focal_set_id=None, title="t", headers=FOCAL)["id"]
    primary = rpc.run_project_molecular_diagnosis(
        {"focalSetId": set_id, "fastaFileIds": [row.id], "options": OPTIONS}
    )
    before = outputs(rpc_project)
    rpc.CANCELLATIONS.request("tok-refine")
    with pytest.raises(ServiceError) as caught:
        rpc.refine_project_molecular_diagnosis(
            {
                "primaryResultId": primary["primaryResultId"],
                "focalSetId": set_id,
                "fastaFileIds": [row.id],
                "options": OPTIONS,
                "refinement": both(),
                "runToken": "tok-refine",
            }
        )
    assert caught.value.code == "RUN_CANCELLED"
    assert caught.value.message == "Refinement stopped."
    assert outputs(rpc_project) == before
    # The token is spent; the primary result is still refinable.
    assert not rpc.CANCELLATIONS.is_requested("tok-refine")
    again = rpc.refine_project_molecular_diagnosis(
        {
            "primaryResultId": primary["primaryResultId"],
            "focalSetId": set_id,
            "fastaFileIds": [row.id],
            "options": OPTIONS,
            "refinement": both(),
        }
    )
    assert again["objectives"]


# ---------------------------------------------------------------------------
# The real process
# ---------------------------------------------------------------------------


class Service:
    def __init__(self) -> None:
        self.proc = subprocess.Popen(
            [sys.executable, "-u", "-m", "molecular_diagnosis.service"],
            cwd=REPO,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            encoding="utf-8",
        )
        self.lines: queue.Queue[dict] = queue.Queue()
        threading.Thread(target=self._pump, daemon=True).start()
        self.wait(lambda m: m.get("id") == "ready")

    def _pump(self) -> None:
        for line in self.proc.stdout:
            self.lines.put(json.loads(line))

    def send(self, request_id: str, method: str, params: dict) -> None:
        self.proc.stdin.write(
            json.dumps({"id": request_id, "method": method, "params": params}) + "\n"
        )
        self.proc.stdin.flush()

    def wait(self, predicate, timeout: float = 60.0) -> dict:
        deadline = time.monotonic() + timeout
        while True:
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise TimeoutError("the service did not answer in time")
            message = self.lines.get(timeout=remaining)
            if predicate(message):
                return message

    def collect(self, request_id: str, timeout: float = 60.0) -> tuple[list[dict], dict]:
        progress: list[dict] = []
        while True:
            message = self.wait(lambda m: m.get("id") == request_id, timeout)
            if "ok" in message:
                return progress, message
            progress.append(message["progress"])

    def close(self) -> None:
        try:
            self.proc.stdin.close()
            self.proc.wait(timeout=10)
        finally:
            if self.proc.poll() is None:
                self.proc.kill()


def test_the_real_service_runs_both_stages_separately(tmp_path):
    fasta = write_fasta(tmp_path / "a.fasta", RECORDS)
    service = Service()
    try:
        service.send("1", "project.create", {"projectDir": str(tmp_path / "proj")})
        assert service.collect("1")[1]["ok"]
        service.send("2", "project.linkFasta", {"path": str(fasta)})
        file_id = service.collect("2")[1]["result"]["fastaFileId"]
        service.send("3", "project.saveFocalSet", {"title": "t", "headers": FOCAL})
        set_id = service.collect("3")[1]["result"]["focalSet"]["id"]

        service.send(
            "4",
            "project.runMolecularDiagnosis",
            {"focalSetId": set_id, "fastaFileIds": [file_id], "options": OPTIONS, "runToken": "A"},
        )
        progress, primary = service.collect("4")
        assert primary["ok"], primary
        stages = {item["stage"] for item in progress}
        assert "five_site" not in stages and "site_optimisation" not in stages
        outputs_dir = tmp_path / "proj" / "outputs"
        assert not [p for p in outputs_dir.iterdir() if "refinement" in p.name]

        service.send(
            "5",
            "project.refineMolecularDiagnosis",
            {
                "primaryResultId": primary["result"]["primaryResultId"],
                "focalSetId": set_id,
                "fastaFileIds": [file_id],
                "singleFile": True,
                "options": OPTIONS,
                "refinement": both(gap=3, average=5),
                "runToken": "B",
            },
        )
        progress, refined = service.collect("5")
        assert refined["ok"], refined
        assert all(item["runToken"] == "B" for item in progress)
        details = {item["detail"] for item in progress if item["stage"] == "site_optimisation"}
        assert {"gap:3", "average:5"} <= details
        labels = [o["label"] for o in refined["result"]["objectives"]]
        assert labels == ["Gap3", "Avg5"]
    finally:
        service.close()
