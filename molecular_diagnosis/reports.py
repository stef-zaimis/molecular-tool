from pathlib import Path

from collections.abc import Sequence

from molecular_diagnosis.core import format_diag_from_states
from molecular_diagnosis.focal import focal_label
from molecular_diagnosis.models import DMCResult, FiveSiteResult, PunishmentResult


#: What a primary-stage report says in place of the Gap5/Avg5 sections.
PRIMARY_ONLY_REFINEMENT_NOTE = (
    "Site-subset refinement (Gap / Average similarity optimisation):\n"
    "Not computed in this primary diagnosis. It is run only on request, as a separate "
    "refinement of the unique diagnostic sites listed above, and is written to its own "
    "refinement report and workbook. Nothing in this report is a Gap or Average similarity "
    "optimisation result.\n\n"
)


def _write_five_site_sections(file, five_site_result: FiveSiteResult, states: dict[int, str]) -> None:
    """The legacy combined pipeline's Gap5/Avg5 sections, byte-for-byte as before."""
    file.write("5-site diagnosis (for similarity gap optimisation):\n")
    if five_site_result.best_gap_sites is None:
        file.write("Not computed: fewer than 5 unique diagnostic sites.\n\n")
    else:
        file.write(format_diag_from_states(five_site_result.best_gap_sites, states) + "\n\n")

    file.write("5-site diagnosis (for average similarity optimisation):\n")
    if five_site_result.best_avg_sites is None:
        file.write("Not computed: fewer than 5 unique diagnostic sites.\n\n")
    else:
        file.write(format_diag_from_states(five_site_result.best_avg_sites, states) + "\n\n")


def format_combo(
    combo: tuple[int, ...],
    states: dict[int, str],
) -> str:
    return "[" + ", ".join(f"{site + 1}:{states[site]}" for site in combo) + "]"


def write_text_report(
    output_path: str | Path,
    fasta_path: str | Path,
    output_dir: str | Path,
    focal_strings: Sequence[str],
    sequences: dict[str, str],
    alignment_length: int,
    focal_headers: list[str],
    non_focal_headers: list[str],
    ref_id: str,
    dmc: DMCResult,
    five_site_result: FiveSiteResult | None,
    punishment_result: PunishmentResult | None = None,
    comparison_summary: str | None = None,
    sequences_read: int | None = None,
) -> None:
    """
    The primary Molecular Diagnosis report.

    `five_site_result` is the legacy combined pipeline's Gap5/Avg5 search, and
    is written exactly as before when supplied. `None` means the run was the
    PRIMARY stage of the two-stage workflow: no site-subset optimisation was
    computed, and the report says so in place of the five-site lines rather
    than printing anything that could be read as a Gap or Average result.
    """
    output_path = Path(output_path)
    sites = dmc.unique

    with open(output_path, "w", encoding="utf-8") as file:
        file.write("Molecular diagnostic report\n\n")

        file.write("Input settings:\n")
        file.write(f"FASTA file: {fasta_path}\n")
        file.write(f"Output directory: {output_dir}\n")
        # One selector formats exactly as the single-string pipeline did.
        file.write(f"Focal identifier string: {focal_label(focal_strings)}\n")
        if len(focal_strings) > 1:
            file.write(f"Focal identifier strings: {len(focal_strings)}\n")
            for selector in focal_strings:
                file.write(f"  {selector}\n")
        file.write(f"DMC ambiguous-site benefit of doubt: {dmc.include_ambiguous_dmc_bd}\n")
        file.write(f"DMC gappy consensus sites included: {dmc.include_gappy_consensus_dmc_sites}\n")
        file.write(f"Minimum combination length: {dmc.min_combination_length}\n")
        file.write(f"Maximum combination length: {dmc.max_combination_length}\n")
        file.write(f"Search started at combination length: {dmc.start_combination_length}\n\n")

        file.write("Sequence summary:\n")
        if sequences_read is None:
            file.write(f"Total sequences read: {len(sequences)}\n")
        else:
            # Explicit comparison set: `sequences` is only what was analysed,
            # so the scope's own count is reported as what was read.
            file.write(f"Total sequences read: {sequences_read}\n")
            file.write(f"Sequences analysed (focal + comparison set): {len(sequences)}\n")
        file.write(f"Alignment length: {alignment_length}\n")
        file.write(f"Focal sequences: {len(focal_headers)}\n")
        file.write(f"Non-focal sequences: {len(non_focal_headers)}\n")
        # Only for an explicit comparison set, so a default report is unchanged.
        if comparison_summary:
            file.write(f"Comparison set: {comparison_summary}\n")
        file.write(f"Reference sequence selected: {ref_id}\n\n")

        file.write("Run diagnostics:\n")
        file.write(
            "Sites skipped because focal column lacked an allowed consensus state "
            f"or contained disabled ambiguity/gap states: {dmc.skipped_non_acgt}\n"
        )
        file.write(f"Focal consensus sites retained before global filtering: {dmc.fixed_count}\n")
        file.write(f"Consensus sites removed as globally conserved: {dmc.globally_conserved_removed}\n")
        file.write(f"Candidate diagnostic sites retained: {dmc.candidate_count}\n")
        file.write(f"Candidate sites included using ambiguous-site BD: {len(dmc.ambiguous_bd_sites_included)}\n")
        file.write(f"Gappy consensus candidate sites included: {len(dmc.gappy_consensus_sites_included)}\n")
        file.write(f"Search stopped at combination length: {dmc.stopped_at_length}\n")
        file.write(f"Stop reason: {dmc.stop_reason}\n")

        file.write("Combinations tested by length:\n")
        if not dmc.combinations_tested_by_length:
            file.write("None\n")
        else:
            for combo_length in sorted(dmc.combinations_tested_by_length):
                file.write(
                    f"{combo_length}-site combinations tested after pruning: "
                    f"{dmc.combinations_tested_by_length[combo_length]}\n"
                )

        file.write(f"Total combinations tested after pruning: {dmc.total_combinations_tested}\n")
        file.write(f"Diagnostic combinations recovered: {len(dmc.diagnostic_combinations)}\n")
        file.write(f"1-site diagnoses found: {len(dmc.single)}\n")
        file.write(f"2-site diagnostic combinations recovered: {len(dmc.pairs)}\n")
        file.write(f"Unique sites participating in recovered diagnostic combinations: {len(sites)}\n")
        if five_site_result is not None:
            file.write(
                f"5-site combinations tested: {five_site_result.total_combinations_tested}\n\n"
            )
        else:
            file.write(
                "Gap / Average similarity site-subset optimisation: not computed in this "
                "primary diagnosis\n\n"
            )

        file.write("Diagnostic combinations by length:\n")

        if not dmc.diagnostic_combinations_by_length:
            file.write("None found\n\n")
        else:
            for combo_length in sorted(dmc.diagnostic_combinations_by_length):
                combos = dmc.diagnostic_combinations_by_length[combo_length]

                file.write(f"{combo_length}-site diagnostic combinations:\n")

                for combo in combos:
                    file.write(format_combo(combo, dmc.states) + "\n")

                file.write(f"Total {combo_length}-site combinations: {len(combos)}\n\n")

        file.write("Unique diagnostic sites:\n")
        file.write(format_diag_from_states(sites, dmc.states) + "\n\n")

        file.write(f"Full diagnosis ({len(sites)} sites):\n")
        file.write(format_diag_from_states(sites, dmc.states) + "\n\n")

        if five_site_result is None:
            file.write(PRIMARY_ONLY_REFINEMENT_NOTE)
        else:
            _write_five_site_sections(file, five_site_result, dmc.states)

        if punishment_result is not None:
            file.write("Punishment summary:\n")
            file.write(
                "Punishment results were supplied to the report writer, "
                "but detailed punishment text reporting is not currently implemented.\n"
            )