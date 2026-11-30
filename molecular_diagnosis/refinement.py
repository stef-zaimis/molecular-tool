"""
Stage 2 of Molecular Diagnosis: the refinement outputs.

The primary diagnosis (consensus, DMC search, diagnostic combinations, unique
diagnostic sites) is Stage 1 and writes its own report and workbook. The Gap
and Average similarity site-subset optimisations are Stage 2: run only when the
user asks, over Stage 1's unique diagnostic sites and diagnostic states, and
written to SEPARATE files so a refinement that fails or is stopped can never
damage the primary results.

Every objective is named with its site count (Gap3, Avg5, Gap8, ...), and only
the objectives that were requested appear.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from openpyxl import Workbook

from molecular_diagnosis.core import format_diag_from_states
from molecular_diagnosis.excel import build_sheet
from molecular_diagnosis.focal import FocalSelector, focal_label
from molecular_diagnosis.models import (
    OBJECTIVE_AVERAGE,
    OBJECTIVE_GAP,
    SiteSubsetObjectiveResult,
    SiteSubsetSearchResult,
)

#: Basenames for the refinement files. The objective labels are inserted, e.g.
#: `DMCs_refinement_Gap3_Avg5.txt`, so the files say what they hold.
REFINEMENT_TXT_PREFIX = "DMCs_refinement"
REFINEMENT_XLSX_PREFIX = "comparison_refinement"

OBJECTIVE_TITLES = {
    OBJECTIVE_GAP: "similarity gap optimisation",
    OBJECTIVE_AVERAGE: "average similarity optimisation",
}

OBJECTIVE_RULES = {
    OBJECTIVE_GAP: (
        "minimises the MAXIMUM (worst-case) similarity between the reference diagnostic "
        "states and any single comparison sequence"
    ),
    OBJECTIVE_AVERAGE: (
        "minimises the AVERAGE similarity between the reference diagnostic states and the "
        "comparison sequences"
    ),
}


def refinement_basenames(result: SiteSubsetSearchResult) -> tuple[str, str]:
    """`(report name, workbook name)` naming each computed objective with its k."""
    labels = "_".join(objective.label for objective in result.objectives)
    return f"{REFINEMENT_TXT_PREFIX}_{labels}.txt", f"{REFINEMENT_XLSX_PREFIX}_{labels}.xlsx"


def _format_score(value: float) -> str:
    # The exact float (repr round-trips) plus a readable percentage.
    return f"{value!r} ({value * 100:.2f}%)"


def _write_objective(
    file,
    objective: SiteSubsetObjectiveResult,
    states: dict[int, str],
    *,
    shared_with: str | None,
) -> None:
    file.write(f"{objective.label} - {OBJECTIVE_TITLES[objective.objective]}\n")
    file.write(f"Objective: {OBJECTIVE_RULES[objective.objective]}.\n")
    file.write(f"Number of sites: {objective.site_count}\n")
    file.write(
        f"Selected sites ({len(objective.best_sites)}): "
        f"{format_diag_from_states(objective.best_sites, states)}\n"
    )
    if objective.objective == OBJECTIVE_GAP:
        file.write(
            "Maximum similarity to any comparison sequence (minimised): "
            f"{_format_score(objective.best_score)}\n"
        )
        file.write(
            "Similarity gap (1 - maximum similarity): "
            f"{_format_score(1 - objective.best_score)}\n"
        )
    else:
        file.write(
            "Average similarity to the comparison sequences (minimised): "
            f"{_format_score(objective.best_score)}\n"
        )
    file.write(
        f"Combinations evaluated: {objective.combinations_evaluated} of "
        f"C({objective.candidate_site_count}, {objective.site_count}) = "
        f"{objective.combinations_total}\n"
    )
    if shared_with:
        file.write(f"Evaluated in the same traversal as {shared_with}.\n")
    file.write("\n")


def write_refinement_text_report(
    output_path: str | Path,
    *,
    result: SiteSubsetSearchResult,
    source_label: str,
    focal_strings: Sequence[str],
    ref_id: str,
    unique_sites: list[int],
    states: dict[int, str],
    primary_report: str | Path | None,
    primary_workbook: str | Path | None,
    comparison_summary: str | None,
    settings: dict[str, object],
) -> None:
    output_path = Path(output_path)
    gap, average = result.gap, result.average

    with open(output_path, "w", encoding="utf-8") as file:
        file.write("Molecular diagnostic refinement report\n\n")
        file.write(
            "This is a refinement of a completed primary diagnosis. It does not replace the "
            "primary report, which remains the record of the DMC search.\n\n"
        )

        file.write("Primary diagnosis:\n")
        if primary_report is not None:
            file.write(f"Primary report: {Path(primary_report).name}\n")
        if primary_workbook is not None:
            file.write(f"Primary workbook: {Path(primary_workbook).name}\n")
        file.write(f"FASTA file: {source_label}\n")
        file.write(f"Focal identifier string: {focal_label(focal_strings)}\n")
        for key, value in settings.items():
            file.write(f"{key}: {value}\n")
        file.write(f"Reference sequence selected: {ref_id}\n")
        if comparison_summary:
            file.write(f"Comparison set: {comparison_summary}\n")
        file.write(f"Comparison sequences scored: {result.comparison_sequence_count}\n")
        file.write(f"Unique diagnostic sites available: {result.candidate_site_count}\n")
        file.write(format_diag_from_states(unique_sites, states) + "\n\n")

        file.write("Optimisations requested:\n")
        file.write(
            "Gap optimisation: "
            + (f"{gap.site_count} sites ({gap.label})" if gap else "not requested")
            + "\n"
        )
        file.write(
            "Average similarity optimisation: "
            + (f"{average.site_count} sites ({average.label})" if average else "not requested")
            + "\n"
        )
        file.write(
            "Method: exhaustive search of every k-site subset of the unique diagnostic sites; "
            "ties go to the first subset in search order.\n\n"
        )

        shared = gap is not None and average is not None and gap.site_count == average.site_count
        if gap is not None:
            _write_objective(file, gap, states, shared_with=average.label if shared else None)
        if average is not None:
            _write_objective(file, average, states, shared_with=gap.label if shared else None)


def write_refinement_workbook(
    output_path: str | Path,
    *,
    result: SiteSubsetSearchResult,
    sequences: dict[str, str],
    ref_id: str,
    focal_strings: FocalSelector,
    diagnostic_states: dict[int, str],
) -> None:
    """One sheet per computed objective, named by its label (Gap3, Avg5, ...)."""
    workbook = Workbook()
    workbook.remove(workbook.active)

    for objective in result.objectives:
        build_sheet(
            workbook=workbook,
            name=objective.label,
            sequences=sequences,
            ref_id=ref_id,
            sites=objective.best_sites,
            focal_strings=focal_strings,
            diagnostic_states=diagnostic_states,
        )

    workbook.save(output_path)
