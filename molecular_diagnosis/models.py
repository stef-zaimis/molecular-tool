from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class DMCResult:
    single: list[int]
    pairs: list[tuple[int, int]]
    unique: list[int]

    states: dict[int, str]

    diagnostic_combinations: list[tuple[int, ...]]
    diagnostic_combinations_by_length: dict[int, list[tuple[int, ...]]]

    min_combination_length: int
    max_combination_length: int
    start_combination_length: int
    stopped_at_length: int
    stop_reason: str

    combinations_tested_by_length: dict[int, int]
    total_combinations_tested: int

    fixed_count: int
    skipped_non_acgt: int
    globally_conserved_removed: int
    candidate_count: int
    pairs_tested: int

    ambiguous_bd_sites_included: list[int]
    gappy_consensus_sites_included: list[int]

    include_ambiguous_dmc_bd: bool
    include_gappy_consensus_dmc_sites: bool


@dataclass(frozen=True)
class FiveSiteResult:
    total_combinations_tested: int
    best_gap_score: float | None
    best_gap_sites: tuple[int, ...] | None
    best_avg_score: float | None
    best_avg_sites: tuple[int, ...] | None


#: The two site-subset objectives. Strings, because they cross the service
#: boundary unchanged and name the refinement outputs.
OBJECTIVE_GAP = "gap"
OBJECTIVE_AVERAGE = "average"

#: Short prefix used in sheet names and labels: Gap3, Avg5, Gap8, ...
OBJECTIVE_LABEL_PREFIX = {OBJECTIVE_GAP: "Gap", OBJECTIVE_AVERAGE: "Avg"}


@dataclass(frozen=True)
class SiteSubsetObjectiveResult:
    """
    The best `site_count`-site subset of the unique diagnostic sites for ONE
    objective.

    `best_score` is the quantity the search MINIMISED, unchanged:

    * gap: the maximum (worst-case) similarity between the reference states and
      any comparison sequence. The similarity gap is `1 - best_score`, the same
      relation `core.compute_metrics` defines.
    * average: the mean similarity over the comparison sequences.

    `combinations_evaluated` is counted by the loop itself; it equals
    `combinations_total` (`C(n, k)`) for every completed search because nothing
    is pruned or capped.
    """

    objective: str
    site_count: int
    candidate_site_count: int
    combinations_total: int
    combinations_evaluated: int
    best_sites: tuple[int, ...]
    best_score: float

    @property
    def label(self) -> str:
        return f"{OBJECTIVE_LABEL_PREFIX[self.objective]}{self.site_count}"


@dataclass(frozen=True)
class SiteSubsetSearchResult:
    """What a refinement computed. An objective that was not requested is None."""

    gap: SiteSubsetObjectiveResult | None
    average: SiteSubsetObjectiveResult | None
    candidate_site_count: int
    comparison_sequence_count: int

    @property
    def objectives(self) -> list[SiteSubsetObjectiveResult]:
        return [result for result in (self.gap, self.average) if result is not None]


@dataclass(frozen=True)
class PunishmentEvent:
    sequence_id: str
    site: int
    state: str
    category: str
    score: float
    empty_fraction: float
    direction: str | None = None
    note: str = ""

@dataclass(frozen=True)
class PunishmentResult:
    total_scores: dict[str, float]
    polymorphism_scores: dict[str, float]
    balancing_scores: dict[str, float]
    prolongation_scores: dict[str, float]
    insertion_scores: dict[str, float]
    empty_weight_scores: dict[str, float]
    bd_counts: dict[str, int]
    prl_counts: dict[str, int]
    ins_counts: dict[str, int]
    events: list[PunishmentEvent]

@dataclass(frozen=True)
class PunishmentPipelineResult:
    xlsx_output_path: Path
    sequence_subsets_xlsx_output_path: Path | None = None
    

@dataclass(frozen=True)
class PipelineResult:
    txt_output_path: Path
    xlsx_output_path: Path
    dmc: DMCResult
    consensus_txt_output_path: Path | None = None
    #: The reference sequence the run used (the first focal header).
    ref_id: str | None = None