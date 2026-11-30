import { describe, expect, it } from 'vitest';
import type {
  DiagnosisProgress,
  ProjectDiagnosisResult,
  ProjectRefinementResult,
} from '../../backendContract';
import { appReducer, createInitialState, refinementInputKey } from './projectState';
import type { AppState } from './projectState';
import {
  CONFIRM_AFTER_SECONDS,
  DEFAULT_REFINEMENT_SETTINGS,
  DRAFT_DIRTY_REASON,
  SITE_SCORES_PER_SECOND,
  WARN_AFTER_SECONDS,
  binomial,
  describeSiteSubsetProgress,
  estimateRefinementWork,
  evaluateRefineGate,
  exactCount,
  formatCount,
  formatRoughDuration,
  objectiveLabel,
} from './refinement';

/**
 * Stage 2 state: the refinement slice and its gate.
 *
 * The rules pinned here are the ones that keep Stage 1 safe from Stage 2: a
 * refinement's progress, failure, stop and result are applied only to the
 * refinement whose token they carry, and never replace the primary result.
 */

const PRIMARY: ProjectDiagnosisResult = {
  primaryResultId: 'primary-1',
  refinementInputs: { uniqueSiteCount: 7, comparisonSequenceCount: 12 },
  focalSetId: 'set-1',
  focalHeaders: ['F1'],
  fastaFileIds: ['f1'],
  sequenceCount: 13,
  alignmentLength: 20,
  outputs: { reportTxt: '/o/DMCs_output.txt', workbookXlsx: '/o/comparison_output.xlsx', consensusTxt: null },
  dmc: {
    combinationsByLength: { '1': [[0], [1]] },
    singleSites: [0, 1],
    pairs: [],
    uniqueSites: [0, 1, 2, 3, 4, 5, 6],
    states: {},
    stopReason: 'found_at_or_above_minimum_length',
    stoppedAtLength: 1,
    minCombinationLength: 1,
    maxCombinationLength: 2,
    startCombinationLength: 1,
    diagnostics: {
      fixedCount: 7,
      skippedSites: 0,
      globallyConservedRemoved: 0,
      candidateCount: 7,
      pairsTested: 0,
      totalCombinationsTested: 7,
      combinationsTestedByLength: { '1': 7 },
      ambiguousBdSitesIncluded: [],
      gappyConsensusSitesIncluded: [],
    },
  },
  canContinue: false,
  resume: null,
};

const REFINED: ProjectRefinementResult = {
  primaryResultId: 'primary-1',
  focalSetId: 'set-1',
  fastaFileIds: ['f1'],
  referenceHeader: 'F1',
  uniqueSiteCount: 7,
  comparisonSequenceCount: 12,
  objectives: [],
  outputs: { reportTxt: '/o/DMCs_refinement_Gap5_Avg5.txt', workbookXlsx: '/o/x.xlsx' },
};

function withPrimary(): AppState {
  let state = createInitialState();
  state = appReducer(state, {
    type: 'diagnosisStarted',
    continuing: false,
    runToken: 'run-1',
    startedAt: 0,
    inputKey: 'k',
    refinementKey: 'rk',
  });
  return appReducer(state, { type: 'diagnosisSucceeded', runToken: 'run-1', result: PRIMARY });
}

function refining(): AppState {
  return appReducer(withPrimary(), {
    type: 'refinementStarted',
    runToken: 'ref-1',
    startedAt: 0,
    primaryResultId: 'primary-1',
    settings: DEFAULT_REFINEMENT_SETTINGS,
  });
}

const progress = (runToken: string, stage: DiagnosisProgress['stage']): DiagnosisProgress => ({
  runId: 'r',
  runToken,
  stage,
  current: 10,
  total: 35,
  detail: 'gap+average:5',
  elapsedMs: 5,
});

describe('helpers', () => {
  it('computes C(n, k) exactly, beyond float precision', () => {
    expect(binomial(12, 5)).toBe(792n);
    expect(binomial(5, 5)).toBe(1n);
    expect(binomial(4, 5)).toBe(0n);
    expect(binomial(60, 12)).toBe(1399358844975n);
    expect(binomial(100, 50)).toBe(100891344545564193334812497256n);
    expect(formatCount(1399358844975n)).toBe('1,399,358,844,975');
  });

  it('labels objectives with their site count', () => {
    expect(objectiveLabel('gap', 3)).toBe('Gap3');
    expect(objectiveLabel('average', 8)).toBe('Avg8');
  });

  it('defaults to the previous behaviour: both objectives, five sites each', () => {
    expect(DEFAULT_REFINEMENT_SETTINGS).toEqual({
      gap: { enabled: true, siteCount: 5 },
      average: { enabled: true, siteCount: 5 },
    });
  });
});

describe('the refine gate', () => {
  const base = {
    settings: DEFAULT_REFINEMENT_SETTINGS,
    uniqueSiteCount: 7,
    primaryAvailable: true,
    inputsCurrent: true,
    draftDirty: false,
    busy: false,
  };

  it('allows the default refinement', () => {
    expect(evaluateRefineGate(base)).toMatchObject({ canRefine: true, reason: null });
  });

  it('refuses with nothing selected, saying there is nothing to compute', () => {
    const gate = evaluateRefineGate({
      ...base,
      settings: { gap: { enabled: false, siteCount: 5 }, average: { enabled: false, siteCount: 5 } },
    });
    expect(gate.canRefine).toBe(false);
    expect(gate.reason).toMatch(/nothing to compute/);
  });

  it('refuses a k above the unique-site count, without changing it', () => {
    const settings = { gap: { enabled: true, siteCount: 9 }, average: { enabled: true, siteCount: 5 } };
    const gate = evaluateRefineGate({ ...base, settings });
    expect(gate.canRefine).toBe(false);
    expect(gate.problems.gap).toMatch(/9 sites requested, but the primary diagnosis found only 7/);
    expect(gate.problems.average).toBeNull();
    expect(settings.gap.siteCount).toBe(9);
  });

  it('ignores a disabled objective whose count is impossible', () => {
    const gate = evaluateRefineGate({
      ...base,
      settings: { gap: { enabled: true, siteCount: 3 }, average: { enabled: false, siteCount: 99 } },
    });
    expect(gate).toMatchObject({ canRefine: true, problems: { gap: null, average: null } });
  });

  it('refuses when the inputs changed, while busy, without a primary, or with no sites', () => {
    expect(evaluateRefineGate({ ...base, inputsCurrent: false }).reason).toMatch(/changed since/);
    expect(evaluateRefineGate({ ...base, busy: true }).canRefine).toBe(false);
    expect(evaluateRefineGate({ ...base, primaryAvailable: false }).canRefine).toBe(false);
    expect(evaluateRefineGate({ ...base, uniqueSiteCount: 0 }).reason).toMatch(/no unique diagnostic sites/);
  });

  it('refuses while the focal-set draft has unsaved edits, whatever else holds', () => {
    const gate = evaluateRefineGate({ ...base, draftDirty: true });
    expect(gate).toMatchObject({ canRefine: false, reason: DRAFT_DIRTY_REASON });
    expect(gate.reason).toMatch(/unsaved changes/);
    // Its own reason, not the generic "inputs changed" one.
    expect(evaluateRefineGate({ ...base, draftDirty: true, inputsCurrent: false }).reason).toBe(
      DRAFT_DIRTY_REASON,
    );
  });

  it('reports no per-objective problems when there are no sites at all', () => {
    const settings = { gap: { enabled: true, siteCount: 5 }, average: { enabled: true, siteCount: 9 } };
    const gate = evaluateRefineGate({ ...base, settings, uniqueSiteCount: 0 });
    expect(gate).toMatchObject({ canRefine: false, problems: { gap: null, average: null } });
  });

  it('lets a valid objective run once the impossible one is turned off', () => {
    const blocked = evaluateRefineGate({
      ...base,
      settings: { gap: { enabled: true, siteCount: 9 }, average: { enabled: true, siteCount: 4 } },
    });
    expect(blocked.canRefine).toBe(false);
    const open = evaluateRefineGate({
      ...base,
      settings: { gap: { enabled: false, siteCount: 9 }, average: { enabled: true, siteCount: 4 } },
    });
    expect(open).toMatchObject({ canRefine: true, problems: { gap: null, average: null } });
  });
});

describe('exact counts', () => {
  it('prefers the decimal string, which survives values beyond 2^53', () => {
    const exact = '9007199254740993'; // 2^53 + 1
    expect(exactCount(exact, Number(exact))).toBe(9_007_199_254_740_993n);
    // The parsed number has already lost the last digit:
    expect(BigInt(Number(exact))).toBe(9_007_199_254_740_992n);
    expect(exactCount(undefined, 658_008)).toBe(658_008n);
    expect(exactCount('not a number', 21)).toBe(21n);
  });

  it('describes a site-subset pass by its labels, against an exact C(n, k)', () => {
    // C(64, 32) = 1,832,624,140,942,590,534 is beyond 2^53: as a double it is not this.
    expect(describeSiteSubsetProgress('gap+average:32', 10, 64)).toBe(
      'Gap32 + Avg32 — 10 / 1,832,624,140,942,590,534',
    );
    expect(describeSiteSubsetProgress('gap:5', 10, 7)).toBe('Gap5 — 10 / 21');
    expect(describeSiteSubsetProgress('average:3', null, 7)).toBe('Avg3');
    expect(describeSiteSubsetProgress('nonsense', 1, 7)).toBeNull();
  });
});

describe('the refinement slice', () => {
  it('starts idle and is never started by a primary result arriving', () => {
    const state = withPrimary();
    expect(state.diagnosisRun.status).toBe('succeeded');
    expect(state.diagnosisRefinement).toEqual({ status: 'idle' });
  });

  it('routes progress by token: refinement progress never lands on the primary', () => {
    let state = refining();
    state = appReducer(state, { type: 'diagnosisProgress', progress: progress('ref-1', 'site_optimisation') });
    expect(state.diagnosisRefinement.status === 'running' && state.diagnosisRefinement.progress?.stage).toBe(
      'site_optimisation',
    );
    expect(state.diagnosisRun.status).toBe('succeeded');

    // A stray token changes nothing.
    const before = state;
    state = appReducer(state, { type: 'diagnosisProgress', progress: progress('other', 'dmc_search') });
    expect(state).toBe(before);
  });

  it('keeps the primary result through a failed refinement', () => {
    const state = appReducer(refining(), {
      type: 'refinementFailed',
      runToken: 'ref-1',
      error: { code: 'REFINE_INPUTS_CHANGED', message: 'changed' },
    });
    expect(state.diagnosisRefinement).toMatchObject({ status: 'failed', primaryResultId: 'primary-1' });
    expect(state.diagnosisRun).toMatchObject({ status: 'succeeded', result: PRIMARY });
  });

  it('keeps the primary result through a stopped refinement', () => {
    let state = appReducer(refining(), { type: 'refinementStopRequested', runToken: 'ref-1' });
    expect(state.diagnosisRefinement).toMatchObject({ status: 'running', stopping: true });
    state = appReducer(state, {
      type: 'refinementFailed',
      runToken: 'ref-1',
      error: { code: 'RUN_CANCELLED', message: 'Refinement stopped.' },
    });
    expect(state.diagnosisRefinement).toEqual({
      status: 'cancelled',
      primaryResultId: 'primary-1',
      previous: null,
    });
    expect(state.diagnosisRun).toMatchObject({ status: 'succeeded', result: PRIMARY });
  });

  it('applies a result only to the refinement that asked for it', () => {
    const stale = appReducer(refining(), { type: 'refinementSucceeded', runToken: 'ref-0', result: REFINED });
    expect(stale.diagnosisRefinement.status).toBe('running');
    const done = appReducer(refining(), { type: 'refinementSucceeded', runToken: 'ref-1', result: REFINED });
    expect(done.diagnosisRefinement).toMatchObject({ status: 'succeeded', result: REFINED });
  });

  it('refuses to start against a primary result that is not on screen, or twice', () => {
    const wrong = appReducer(withPrimary(), {
      type: 'refinementStarted',
      runToken: 'x',
      startedAt: 0,
      primaryResultId: 'some-other-primary',
      settings: DEFAULT_REFINEMENT_SETTINGS,
    });
    expect(wrong.diagnosisRefinement.status).toBe('idle');
    const twice = appReducer(refining(), {
      type: 'refinementStarted',
      runToken: 'ref-2',
      startedAt: 0,
      primaryResultId: 'primary-1',
      settings: DEFAULT_REFINEMENT_SETTINGS,
    });
    expect(twice.diagnosisRefinement).toMatchObject({ runToken: 'ref-1' });
  });

  it('is cleared when a new primary diagnosis starts', () => {
    const done = appReducer(refining(), { type: 'refinementSucceeded', runToken: 'ref-1', result: REFINED });
    const rerun = appReducer(done, {
      type: 'diagnosisStarted',
      continuing: false,
      runToken: 'run-2',
      startedAt: 0,
      inputKey: 'k',
      refinementKey: 'rk',
    });
    expect(rerun.diagnosisRefinement).toEqual({ status: 'idle' });
  });

  it('changes settings per objective without touching Stage 1', () => {
    const before = withPrimary();
    let state = appReducer(before, { type: 'setRefinementObjective', objective: 'gap', patch: { siteCount: 3 } });
    state = appReducer(state, { type: 'setRefinementObjective', objective: 'average', patch: { enabled: false } });
    expect(state.refinementSettings).toEqual({
      gap: { enabled: true, siteCount: 3 },
      average: { enabled: false, siteCount: 5 },
    });
    expect(state.diagnosisRun).toBe(before.diagnosisRun);
    expect(state.molecularDiagnosis).toBe(before.molecularDiagnosis);
  });
});

describe('refinementInputKey', () => {
  it('changes with the maximum candidate size, unlike the continuation key', () => {
    const state = createInitialState();
    const raised = appReducer(state, { type: 'updateMolecularDiagnosis', patch: { maxCandidateSize: 3 } });
    expect(refinementInputKey(raised)).not.toBe(refinementInputKey(state));
  });

  it('changes with Ignore Gaps and benefit of the doubt', () => {
    const state = createInitialState();
    for (const patch of [{ ignoreGaps: true }, { giveBenefitOfDoubtToAmbiguousBases: true }]) {
      const changed = appReducer(state, { type: 'updateMolecularDiagnosis', patch });
      expect(refinementInputKey(changed)).not.toBe(refinementInputKey(state));
    }
  });

  it('does not change with refinement settings', () => {
    const state = createInitialState();
    const changed = appReducer(state, {
      type: 'setRefinementObjective',
      objective: 'gap',
      patch: { siteCount: 2 },
    });
    expect(refinementInputKey(changed)).toBe(refinementInputKey(state));
  });
});

describe('an earlier successful refinement', () => {
  const succeeded = () =>
    appReducer(refining(), { type: 'refinementSucceeded', runToken: 'ref-1', result: REFINED });
  const restart = (state: AppState, runToken: string) =>
    appReducer(state, {
      type: 'refinementStarted',
      runToken,
      startedAt: 0,
      primaryResultId: 'primary-1',
      settings: { gap: { enabled: true, siteCount: 3 }, average: { enabled: false, siteCount: 5 } },
    });

  it('is carried through a later refinement that runs, fails or is stopped', () => {
    let state = restart(succeeded(), 'ref-2');
    const kept = { settings: DEFAULT_REFINEMENT_SETTINGS, result: REFINED };
    expect(state.diagnosisRefinement).toMatchObject({ status: 'running', previous: kept });

    state = appReducer(state, {
      type: 'refinementFailed',
      runToken: 'ref-2',
      error: { code: 'INTERNAL_ERROR', message: 'disk full' },
    });
    expect(state.diagnosisRefinement).toMatchObject({ status: 'failed', previous: kept });

    state = restart(state, 'ref-3');
    state = appReducer(state, {
      type: 'refinementFailed',
      runToken: 'ref-3',
      error: { code: 'RUN_CANCELLED', message: 'stopped' },
    });
    expect(state.diagnosisRefinement).toMatchObject({ status: 'cancelled', previous: kept });
  });

  it('is replaced by a newer success and dropped by a new primary diagnosis', () => {
    const newer = { ...REFINED, objectives: REFINED.objectives.slice(0, 1) };
    let state = restart(succeeded(), 'ref-2');
    state = appReducer(state, { type: 'refinementSucceeded', runToken: 'ref-2', result: newer });
    expect(state.diagnosisRefinement).toMatchObject({ status: 'succeeded', result: newer });
    expect('previous' in state.diagnosisRefinement).toBe(false);

    state = appReducer(state, {
      type: 'diagnosisStarted',
      continuing: false,
      runToken: 'run-2',
      startedAt: 0,
      inputKey: 'k',
      refinementKey: 'rk',
    });
    expect(state.diagnosisRefinement).toEqual({ status: 'idle' });
  });
});

describe('the refinement workload', () => {
  const settings = (gap: number | null, average: number | null) => ({
    gap: { enabled: gap !== null, siteCount: gap ?? 5 },
    average: { enabled: average !== null, siteCount: average ?? 5 },
  });

  it('counts one shared pass when both objectives use the same k', () => {
    const work = estimateRefinementWork(settings(5, 5), 30, 50);
    expect(work?.traversals).toEqual([
      { labels: ['Gap5', 'Avg5'], siteCount: 5, combinations: 142_506n },
    ]);
    expect(work?.combinations).toBe(142_506n);
    expect(work?.siteScores).toBe(142_506n * 5n * 50n);
    expect(work?.roughSeconds).toBeCloseTo((142_506 * 5 * 50) / SITE_SCORES_PER_SECOND);
  });

  it('counts each pass, in backend order, when the counts differ', () => {
    const work = estimateRefinementWork(settings(3, 7), 12, 6);
    expect(work?.traversals.map((t) => [t.labels, t.combinations])).toEqual([
      [['Gap3'], 220n],
      [['Avg7'], 792n],
    ]);
    expect(work?.combinations).toBe(1012n);
    expect(work?.siteScores).toBe(220n * 3n * 6n + 792n * 7n * 6n);
  });

  it('counts only enabled objectives, and nothing for unusable settings', () => {
    expect(estimateRefinementWork(settings(null, 4), 12, 6)?.traversals).toEqual([
      { labels: ['Avg4'], siteCount: 4, combinations: 495n },
    ]);
    expect(estimateRefinementWork(settings(null, null), 12, 6)).toBeNull();
    expect(estimateRefinementWork(settings(13, 5), 12, 6)).toBeNull();
  });

  it('stays exact beyond 2^53 and flags long and very long searches', () => {
    const huge = estimateRefinementWork(settings(30, 30), 60, 100);
    expect(huge?.combinations).toBe(118_264_581_564_861_424n);
    expect(huge?.confirm).toBe(true);

    const seconds = (work: ReturnType<typeof estimateRefinementWork>) => work?.roughSeconds ?? 0;
    const quick = estimateRefinementWork(settings(5, 5), 12, 6);
    expect(quick).toMatchObject({ warn: false, confirm: false });
    expect(seconds(quick)).toBeLessThan(WARN_AFTER_SECONDS);

    // C(60, 5) x 5 x 1,000 site scores: past both thresholds.
    const long = estimateRefinementWork(settings(5, 5), 60, 1000);
    expect(seconds(long)).toBeGreaterThan(CONFIRM_AFTER_SECONDS);
    expect(long).toMatchObject({ warn: true, confirm: true });
  });

  it('describes a rough duration as an order of magnitude', () => {
    expect(formatRoughDuration(5)).toBe('under a minute');
    expect(formatRoughDuration(60 * 14)).toBe('about 14 minutes');
    expect(formatRoughDuration(3600 * 5)).toBe('about 5 hours');
    expect(formatRoughDuration(86400 * 3)).toBe('about 3 days');
    expect(formatRoughDuration(86400 * 365 * 2)).toBe('about 2 years');
    expect(formatRoughDuration(86400 * 365 * 5000)).toBe('more than 1,000 years');
    expect(formatRoughDuration(Infinity)).toBe('far longer than any practical run');
  });
});
