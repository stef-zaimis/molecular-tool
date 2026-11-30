import type {
  RefinementObjectiveName,
  RefinementObjectiveSetting,
  RefinementSettings,
} from '../../backendContract';

/**
 * Stage 2 of Molecular Diagnosis: the Gap / Average similarity refinement.
 *
 * Pure helpers only. The decision to refine is always the user's: nothing here
 * starts anything, and the gate below only explains why the button is or is
 * not available — the backend re-checks every rule.
 */

/** The behaviour the combined pipeline always had: both objectives, 5 sites each. */
export const DEFAULT_REFINEMENT_SETTINGS: RefinementSettings = {
  gap: { enabled: true, siteCount: 5 },
  average: { enabled: true, siteCount: 5 },
};

export const OBJECTIVE_NAMES: Readonly<Record<RefinementObjectiveName, string>> = {
  gap: 'Gap',
  average: 'Average similarity',
};

/** `Gap3`, `Avg5`: the label the backend gives the same objective. */
export function objectiveLabel(objective: RefinementObjectiveName, siteCount: number): string {
  return `${objective === 'gap' ? 'Gap' : 'Avg'}${siteCount}`;
}

/**
 * C(n, k), exactly.
 *
 * BigInt because the counts the user is warned about are exactly the ones a
 * float would round: C(60, 12) is beyond 2^53.
 */
export function binomial(n: number, k: number): bigint {
  if (!Number.isInteger(n) || !Number.isInteger(k) || k < 0 || n < 0 || k > n) return 0n;
  const r = Math.min(k, n - k);
  let result = 1n;
  for (let i = 1; i <= r; i += 1) {
    result = (result * BigInt(n - r + i)) / BigInt(i);
  }
  return result;
}

/** Thousands separators for a BigInt, independent of locale support for BigInt. */
export function formatCount(value: bigint): string {
  return value.toString().replace(/\B(?=(\d{3})+(?!\d))/g, ',');
}

/**
 * Site scores the search gets through per second, ROUGHLY.
 *
 * One combination of k sites scored against m comparison sequences is k x m
 * site scores. The backend's loop sustains about 25 million a second on a 2026
 * laptop (CPython 3.12); this is set a little lower so the estimate errs long.
 * It is used ONLY to tell the user whether a search is seconds, minutes, hours
 * or longer. Nothing is capped, sampled or approximated because of it.
 */
export const SITE_SCORES_PER_SECOND = 20_000_000;

/** Above this rough duration the panel warns that the search is long. */
export const WARN_AFTER_SECONDS = 60;

/** Above this rough duration Refine asks the user to confirm before starting. */
export const CONFIRM_AFTER_SECONDS = 15 * 60;

/** One pass over C(n, k) combinations, serving one or both objectives. */
export interface RefinementTraversal {
  /** `['Gap5', 'Avg5']` when both objectives share it. */
  readonly labels: readonly string[];
  readonly siteCount: number;
  readonly combinations: bigint;
}

export interface RefinementWorkload {
  /** In the order the backend runs them: shared, or Gap then Average. */
  readonly traversals: readonly RefinementTraversal[];
  /** Combinations over every traversal: exactly what will be evaluated. */
  readonly combinations: bigint;
  /** Combinations x site count x comparison sequences, summed: exact. */
  readonly siteScores: bigint;
  /** A ROUGH duration from `SITE_SCORES_PER_SECOND`; Infinity if beyond a double. */
  readonly roughSeconds: number;
  readonly warn: boolean;
  readonly confirm: boolean;
}

/**
 * What a refinement with these settings will compute, or null when the
 * settings cannot be run as they stand (nothing enabled, or a site count the
 * gate refuses).
 *
 * Mirrors the backend's plan: equal site counts for both objectives share one
 * traversal; otherwise each enabled objective has its own.
 */
export function estimateRefinementWork(
  settings: RefinementSettings,
  uniqueSiteCount: number,
  comparisonCount: number,
): RefinementWorkload | null {
  const enabled = OBJECTIVE_ORDER.filter((name) => settings[name].enabled);
  if (enabled.length === 0) return null;
  if (enabled.some((name) => objectiveProblem(name, settings[name], uniqueSiteCount) !== null)) {
    return null;
  }

  const traversals: RefinementTraversal[] = [];
  const shared =
    enabled.length === 2 && settings.gap.siteCount === settings.average.siteCount;
  const groups: RefinementObjectiveName[][] = shared ? [enabled] : enabled.map((name) => [name]);
  for (const group of groups) {
    const siteCount = settings[group[0]].siteCount;
    traversals.push({
      labels: group.map((name) => objectiveLabel(name, siteCount)),
      siteCount,
      combinations: binomial(uniqueSiteCount, siteCount),
    });
  }

  const m = BigInt(Math.max(0, comparisonCount));
  const combinations = traversals.reduce((sum, t) => sum + t.combinations, 0n);
  const siteScores = traversals.reduce(
    (sum, t) => sum + t.combinations * BigInt(t.siteCount) * m,
    0n,
  );
  const roughSeconds = Number(siteScores) / SITE_SCORES_PER_SECOND;
  return {
    traversals,
    combinations,
    siteScores,
    roughSeconds,
    warn: roughSeconds > WARN_AFTER_SECONDS,
    confirm: roughSeconds > CONFIRM_AFTER_SECONDS,
  };
}

const OBJECTIVE_ORDER: readonly RefinementObjectiveName[] = ['gap', 'average'];

/** "about 3 hours": an order of magnitude for a rough duration, never a promise. */
export function formatRoughDuration(seconds: number): string {
  const plural = (value: number, unit: string) =>
    `about ${value.toLocaleString('en-US')} ${unit}${value === 1 ? '' : 's'}`;
  if (!Number.isFinite(seconds)) return 'far longer than any practical run';
  if (seconds < 60) return 'under a minute';
  if (seconds < 3600) return plural(Math.round(seconds / 60), 'minute');
  if (seconds < 2 * 86400) return plural(Math.round(seconds / 3600), 'hour');
  if (seconds < 365 * 86400) return plural(Math.round(seconds / 86400), 'day');
  const years = Math.round(seconds / (365 * 86400));
  return years > 1000 ? 'more than 1,000 years' : plural(years, 'year');
}

/** Why one objective's setting cannot be used as it stands, or null. */
export function objectiveProblem(
  name: RefinementObjectiveName,
  setting: RefinementObjectiveSetting,
  uniqueSiteCount: number,
): string | null {
  if (!setting.enabled) return null;
  const label = OBJECTIVE_NAMES[name];
  if (!Number.isInteger(setting.siteCount) || setting.siteCount < 1) {
    return `${label}: choose at least 1 site.`;
  }
  if (setting.siteCount > uniqueSiteCount) {
    return (
      `${label}: ${setting.siteCount} sites requested, but the primary diagnosis found only ` +
      `${uniqueSiteCount} unique diagnostic site${uniqueSiteCount === 1 ? '' : 's'}.`
    );
  }
  return null;
}

export interface RefineGate {
  readonly canRefine: boolean;
  /** One sentence for the button's title and the status line, or null. */
  readonly reason: string | null;
  /** Per-objective problems, shown beside the control they concern. */
  readonly problems: Readonly<Record<RefinementObjectiveName, string | null>>;
}

/** Why refinement is refused while the focal-set draft has unsaved edits. */
export const DRAFT_DIRTY_REASON =
  'The focal set has unsaved changes, which a refinement would not include. Save them and ' +
  'run Molecular Diagnosis again, or undo them, to refine.';

export function evaluateRefineGate({
  settings,
  uniqueSiteCount,
  primaryAvailable,
  inputsCurrent,
  draftDirty,
  busy,
}: {
  readonly settings: RefinementSettings;
  /** Null when the primary result carries no refinement inputs. */
  readonly uniqueSiteCount: number | null;
  /** A successful primary result with a backend id. */
  readonly primaryAvailable: boolean;
  /** The current inputs are still the ones the primary result was produced with. */
  readonly inputsCurrent: boolean;
  /**
   * The active focal-set draft has unsaved edits. A refinement uses the SAVED
   * membership Stage 1 ran with, so refining now would look as if the edits
   * were included when they are not.
   */
  readonly draftDirty: boolean;
  /** A primary run or a refinement is in flight. */
  readonly busy: boolean;
}): RefineGate {
  const n = uniqueSiteCount ?? 0;
  // With no sites at all there is nothing to configure, so no per-objective
  // problem is reported: the one reason says it all.
  const problems =
    n === 0
      ? { gap: null, average: null }
      : {
          gap: objectiveProblem('gap', settings.gap, n),
          average: objectiveProblem('average', settings.average, n),
        };
  const refuse = (reason: string): RefineGate => ({ canRefine: false, reason, problems });

  if (!primaryAvailable || uniqueSiteCount === null) {
    return refuse('Run Molecular Diagnosis first; refinement uses its unique diagnostic sites.');
  }
  if (busy) return refuse('An analysis is already in progress.');
  if (uniqueSiteCount === 0) {
    return refuse('The primary diagnosis found no unique diagnostic sites to optimise.');
  }
  if (draftDirty) return refuse(DRAFT_DIRTY_REASON);
  if (!inputsCurrent) {
    return refuse(
      'The focal set, comparison set, FASTA pool or search options changed since the primary ' +
        'diagnosis ran. Run Molecular Diagnosis again before refining.',
    );
  }
  if (!settings.gap.enabled && !settings.average.enabled) {
    return refuse('Neither optimisation is enabled, so there is nothing to compute.');
  }
  const first = problems.gap ?? problems.average;
  if (first) return refuse(first);
  return { canRefine: true, reason: null, problems };
}

/**
 * A count from the backend, exactly: its decimal string when there is one
 * (a JSON number above 2^53 has already lost digits), else the number.
 */
export function exactCount(exact: string | undefined, fallback: number): bigint {
  if (exact !== undefined && /^\d+$/.test(exact)) return BigInt(exact);
  return BigInt(Math.round(fallback));
}

/**
 * The refinement's live line during the search, e.g. `Gap5 + Avg5 — 1,024 / 658,008`,
 * or null when `detail` is not a site-subset pass description.
 *
 * `detail` is the backend's `gap+average:5`. The total is C(n, k) computed
 * exactly here: the progress envelope's own `total` is a JSON number, which
 * the renderer has already rounded when it exceeds 2^53.
 */
export function describeSiteSubsetProgress(
  detail: string,
  current: number | null,
  uniqueSiteCount: number,
): string | null {
  const [names, count] = detail.split(':');
  const k = Number(count);
  if (!Number.isInteger(k) || k < 1) return null;
  const labels = names
    .split('+')
    .map((name) => objectiveLabel(name === 'gap' ? 'gap' : 'average', k))
    .join(' + ');
  if (current === null) return labels;
  return `${labels} — ${formatCount(BigInt(current))} / ${formatCount(binomial(uniqueSiteCount, k))}`;
}
