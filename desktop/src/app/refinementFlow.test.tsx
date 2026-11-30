import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act, cleanup, render, screen, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { App } from './App';
import { ProjectProvider } from './state/ProjectContext';
import type {
  BackendResult,
  DiagnosisProgress,
  FocalSetPayload,
  OpenProjectResult,
  ProjectDiagnosisResult,
  ProjectRefinementRequest,
  ProjectRefinementResult,
  SourceStatusPayload,
} from '../backendContract';

/**
 * The two-stage workflow in the mounted workspace, against a stubbed backend.
 *
 * Stage 1 (Run Molecular Diagnosis) shows its results and files on its own.
 * Stage 2 (Refine diagnosis) is offered after it, never starts by itself, has
 * its own progress and Stop, and whatever happens to it the primary result
 * stays on screen. The backend's own refusals are covered by
 * tests/test_refinement.py.
 */

const SOURCE: SourceStatusPayload = {
  fastaFileId: 'f1',
  sourcePath: '/data/a.fasta',
  displayName: 'a.fasta',
  state: 'current',
  available: true,
  indexUsable: true,
  exists: true,
  currentSizeBytes: 10,
  currentMtimeNs: 1,
  indexedSizeBytes: 10,
  indexedMtimeNs: 1,
  indexRevision: 1,
  sequenceCount: 8,
  alignmentLength: 12,
  duplicateHeaderCount: 0,
  locked: false,
  message: null,
};

const OPEN_RESULT: OpenProjectResult = {
  projectDir: '/p',
  outputsDir: '/p/outputs',
  metadata: { projectUuid: 'u', title: 'Refine project' },
  capabilities: { sqliteVersion: '3', fts5: true, trigram: true, acceleratedSearch: true },
  sources: [SOURCE],
};

const SAVED_SET: FocalSetPayload = {
  id: 'set-1',
  title: 'Targets',
  locked: false,
  entries: [{ id: 'e1', header: 'focal_1|AU|Target' }],
};

const PRIMARY: ProjectDiagnosisResult = {
  primaryResultId: 'primary-1',
  refinementInputs: { uniqueSiteCount: 7, comparisonSequenceCount: 6 },
  focalSetId: 'set-1',
  focalHeaders: ['focal_1|AU|Target'],
  fastaFileIds: ['f1'],
  sequenceCount: 8,
  alignmentLength: 12,
  outputs: {
    reportTxt: '/p/outputs/DMCs_output.txt',
    workbookXlsx: '/p/outputs/comparison_output.xlsx',
    consensusTxt: '/p/outputs/focal_consensus_output.txt',
  },
  dmc: {
    combinationsByLength: { '1': [[0], [1], [2], [3], [4], [5], [6]] },
    singleSites: [0, 1, 2, 3, 4, 5, 6],
    pairs: [],
    uniqueSites: [0, 1, 2, 3, 4, 5, 6],
    states: { '0': 'A', '1': 'C', '2': 'G', '3': 'T', '4': 'A', '5': 'C', '6': 'G' },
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

function refined(request: ProjectRefinementRequest): ProjectRefinementResult {
  const objectives = (['gap', 'average'] as const)
    .filter((name) => request.refinement[name].enabled)
    .map((name) => {
      const k = request.refinement[name].siteCount;
      const sites = Array.from({ length: k }, (_, i) => i);
      return {
        objective: name,
        label: `${name === 'gap' ? 'Gap' : 'Avg'}${k}`,
        siteCount: k,
        sites,
        states: Object.fromEntries(sites.map((site) => [String(site), 'A'])),
        score: 0.25,
        similarityGap: name === 'gap' ? 0.75 : null,
        combinationsEvaluated: 35,
        combinationsTotal: 35,
        sharedTraversal: false,
      };
    });
  const labels = objectives.map((o) => o.label).join('_');
  return {
    primaryResultId: request.primaryResultId,
    focalSetId: 'set-1',
    fastaFileIds: ['f1'],
    referenceHeader: 'focal_1|AU|Target',
    uniqueSiteCount: 7,
    comparisonSequenceCount: 6,
    objectives,
    outputs: {
      reportTxt: `/p/outputs/DMCs_refinement_${labels}.txt`,
      workbookXlsx: `/p/outputs/comparison_refinement_${labels}.xlsx`,
    },
  };
}

const ok = <T,>(value: T): BackendResult<T> => ({ ok: true, result: value });

function makeBackend() {
  const runSettlers: Array<(value: BackendResult<ProjectDiagnosisResult>) => void> = [];
  const refineSettlers: Array<(value: BackendResult<ProjectRefinementResult>) => void> = [];
  const refineRequests: ProjectRefinementRequest[] = [];
  const runRequests: unknown[] = [];
  const cancelTokens: string[] = [];
  let progressListener: ((progress: DiagnosisProgress) => void) | null = null;

  const api = {
    window: {
      minimize: vi.fn(),
      toggleMaximize: vi.fn(),
      close: vi.fn(),
      isMaximized: () => Promise.resolve(false),
      onMaximizedChanged: () => () => undefined,
    },
    shell: {
      enterWorkspaceLayout: vi.fn(),
      enterLauncherLayout: vi.fn(),
      showItemInFolder: () => Promise.resolve(true),
    },
    dialog: {
      selectFastaFile: () => Promise.resolve(null),
      selectFastaFiles: () => Promise.resolve([]),
      exportFocalSet: () => Promise.resolve({ ok: true as const, path: '/x' }),
    },
    analysis: {
      ping: vi.fn(),
      loadFasta: vi.fn(),
      validateFocalStrings: vi.fn(),
      runMolecularDiagnosis: vi.fn(),
    },
    project: {
      create: () => Promise.resolve(ok(OPEN_RESULT)),
      open: () => Promise.resolve(ok(OPEN_RESULT)),
      close: () => Promise.resolve(ok({ closed: true })),
      setTitle: vi.fn(),
      refreshSources: () => Promise.resolve(ok({ sources: [SOURCE] })),
      validateFastaCandidate: vi.fn(),
      linkFasta: vi.fn(),
      setFastaFileLocked: vi.fn(),
      unlinkFasta: vi.fn(),
      relinkFasta: vi.fn(),
      reindexFasta: vi.fn(),
      searchHeaders: vi.fn(),
      resolveFocalAddQuery: (query: string) => Promise.resolve(ok({ query, headers: [] })),
      listFocalSets: () => Promise.resolve(ok({ focalSets: [SAVED_SET] })),
      getFocalSet: vi.fn(),
      createFocalSet: vi.fn(),
      renameFocalSet: vi.fn(),
      setFocalSetLocked: vi.fn(),
      deleteFocalSet: vi.fn(),
      replaceFocalEntries: vi.fn(),
      replaceFocalEntryHeaders: vi.fn(),
      saveFocalSet: vi.fn(),
      headerPresence: (headers: readonly string[]) =>
        Promise.resolve(
          ok({
            entries: headers.map((header) => ({
              header,
              state: 'present_current' as const,
              occurrences: { f1: 1 },
            })),
          }),
        ),
      matchFocalHeaders: vi.fn(),
      runMolecularDiagnosis: (request: unknown) => {
        runRequests.push(request);
        return new Promise<BackendResult<ProjectDiagnosisResult>>((resolve) => {
          runSettlers.push(resolve);
        });
      },
      refineMolecularDiagnosis: (request: ProjectRefinementRequest) => {
        refineRequests.push(request);
        return new Promise<BackendResult<ProjectRefinementResult>>((resolve) => {
          refineSettlers.push(resolve);
        });
      },
      cancelDiagnosis: (runToken: string) => {
        cancelTokens.push(runToken);
        return Promise.resolve(ok({ runToken, cancelRequested: true }));
      },
      onDiagnosisProgress: (listener: (progress: DiagnosisProgress) => void) => {
        progressListener = listener;
        return () => {
          progressListener = null;
        };
      },
    },
    projectDialog: { selectDirectory: () => Promise.resolve('/p') },
  };

  return {
    api,
    runRequests,
    refineRequests,
    cancelTokens,
    finishRun: async (index: number, value: BackendResult<ProjectDiagnosisResult>) => {
      await act(async () => {
        runSettlers[index](value);
        await Promise.resolve();
      });
    },
    finishRefine: async (index: number, value: BackendResult<ProjectRefinementResult>) => {
      await act(async () => {
        refineSettlers[index](value);
        await Promise.resolve();
      });
    },
    emitProgress: async (progress: DiagnosisProgress) => {
      await act(async () => {
        progressListener?.(progress);
        await Promise.resolve();
      });
    },
  };
}

let backend: ReturnType<typeof makeBackend>;

beforeEach(() => {
  vi.useFakeTimers({ shouldAdvanceTime: true });
  backend = makeBackend();
  (window as unknown as { desktop: unknown }).desktop = backend.api;
});

afterEach(() => {
  cleanup();
  vi.useRealTimers();
  delete (window as unknown as { desktop?: unknown }).desktop;
});

async function settle() {
  await act(async () => {
    vi.advanceTimersByTime(400);
    await Promise.resolve();
  });
}

const runButton = () =>
  screen.getByRole('button', { name: /run molecular diagnosis|running/i }) as HTMLButtonElement;
const refineButton = () =>
  screen.getByRole('button', { name: /refine diagnosis|refining|nothing to refine/i }) as HTMLButtonElement;
const refinementPanel = () => screen.getByRole('region', { name: 'Refinement' });

async function primaryDone(primary: ProjectDiagnosisResult = PRIMARY) {
  const user = userEvent.setup({ advanceTimers: vi.advanceTimersByTime });
  render(
    <ProjectProvider>
      <App />
    </ProjectProvider>,
  );
  await user.click(screen.getByRole('button', { name: /open existing/i }));
  await waitFor(() => expect(screen.getByText('Refine project')).toBeDefined());
  await user.click(screen.getByRole('tab', { name: 'Molecular Diagnosis' }));
  await settle();
  await waitFor(() => expect(runButton().disabled).toBe(false));

  // No refinement controls before a primary result exists.
  expect(screen.queryByRole('region', { name: 'Refinement' })).toBeNull();

  await user.click(runButton());
  await backend.finishRun(0, ok(primary));
  await waitFor(() => expect(screen.getByText(/7 unique diagnostic sites · stopped at size 1/)).toBeDefined());
  return user;
}

async function startRefine(user: ReturnType<typeof userEvent.setup>) {
  await user.click(refineButton());
  await waitFor(() => expect(backend.refineRequests.length).toBeGreaterThan(0));
}

describe('Stage 1 stands on its own', () => {
  it('shows primary results and files, and offers refinement without starting it', async () => {
    await primaryDone();
    expect(screen.getByText('Primary diagnosis')).toBeDefined();
    for (const name of ['DMCs_output.txt', 'comparison_output.xlsx', 'focal_consensus_output.txt']) {
      expect(screen.getByRole('button', { name })).toBeDefined();
    }
    expect(refinementPanel()).toBeDefined();
    await settle();
    expect(backend.refineRequests).toHaveLength(0);
  });

  it('defaults to Gap and Average similarity, five sites each, with C(n, k) shown', async () => {
    await primaryDone();
    const panel = within(refinementPanel());
    expect((panel.getByRole('checkbox', { name: 'Gap' }) as HTMLInputElement).checked).toBe(true);
    expect(
      (panel.getByRole('checkbox', { name: 'Average similarity' }) as HTMLInputElement).checked,
    ).toBe(true);
    expect((panel.getByLabelText('Gap site count') as HTMLInputElement).value).toBe('5');
    expect((panel.getByLabelText('Average similarity site count') as HTMLInputElement).value).toBe('5');
    expect(panel.getByText(/Gap5 · C\(7, 5\) = 21 combinations/)).toBeDefined();
    // Both objectives share one pass: said once, the count not repeated.
    expect(panel.getByText(/Same pass as Gap5/)).toBeDefined();
    expect(panel.queryByText(/Avg5 · C\(7, 5\)/)).toBeNull();
    expect(panel.getAllByText(/= 21 combinations/)).toHaveLength(1);
    expect(refineButton().disabled).toBe(false);
  });
});

describe('refinement settings', () => {
  it('enables each objective independently, and says when there is nothing to refine', async () => {
    const user = await primaryDone();
    const panel = within(refinementPanel());
    await user.click(panel.getByRole('checkbox', { name: 'Gap' }));
    expect(refineButton().disabled).toBe(false);
    await user.click(panel.getByRole('checkbox', { name: 'Average similarity' }));
    expect(refineButton().disabled).toBe(true);
    expect(refineButton().textContent).toBe('Nothing to refine');
    expect(panel.getByText(/nothing to compute/)).toBeDefined();
  });

  it('takes separate site counts and sends exactly them', async () => {
    const user = await primaryDone();
    const panel = within(refinementPanel());
    await user.click(panel.getByRole('button', { name: 'Decrease Gap site count' }));
    await user.click(panel.getByRole('button', { name: 'Decrease Gap site count' }));
    await user.click(panel.getByRole('button', { name: 'Increase Average similarity site count' }));
    expect(panel.getByText(/Gap3 · C\(7, 3\) = 35 combinations/)).toBeDefined();
    expect(panel.getByText(/Avg6 · C\(7, 6\) = 7 combinations/)).toBeDefined();

    await startRefine(user);
    expect(backend.refineRequests[0]).toMatchObject({
      primaryResultId: 'primary-1',
      focalSetId: 'set-1',
      fastaFileIds: ['f1'],
      refinement: {
        gap: { enabled: true, siteCount: 3 },
        average: { enabled: true, siteCount: 6 },
      },
    });
    // Stage 1 was not run again.
    expect(backend.runRequests).toHaveLength(1);
  });

  it('refuses a site count above the unique-site count instead of changing it', async () => {
    const user = await primaryDone();
    const panel = within(refinementPanel());
    for (let i = 0; i < 3; i += 1) {
      await user.click(panel.getByRole('button', { name: 'Increase Gap site count' }));
    }
    expect((panel.getByLabelText('Gap site count') as HTMLInputElement).value).toBe('8');
    expect(panel.getAllByText(/8 sites requested, but only 7 unique diagnostic sites exist/).length).toBeGreaterThan(0);
    expect(refineButton().disabled).toBe(true);
    await user.click(refineButton());
    expect(backend.refineRequests).toHaveLength(0);
  });
});

describe('running a refinement', () => {
  it('shows its own progress and can be stopped, leaving the primary result', async () => {
    const user = await primaryDone();
    await startRefine(user);
    const token = backend.refineRequests[0].runToken as string;

    await backend.emitProgress({
      runId: 'r',
      runToken: token,
      stage: 'site_optimisation',
      current: 10,
      total: 21,
      detail: 'gap+average:5',
      elapsedMs: 10,
    });
    expect(screen.getByText(/Gap5 \+ Avg5 — 10 \/ 21/)).toBeDefined();
    // Stage 1 cannot be started while Stage 2 occupies the backend.
    expect(runButton().disabled).toBe(true);

    await user.click(screen.getByRole('button', { name: 'Stop refinement' }));
    expect(backend.cancelTokens).toEqual([token]);
    await waitFor(() => expect(screen.getByRole('button', { name: 'Stopping…' })).toBeDefined());

    await backend.finishRefine(0, {
      ok: false,
      error: { code: 'RUN_CANCELLED', message: 'Refinement stopped.' },
    });
    await waitFor(() => expect(screen.getByText(/Refinement stopped\. Nothing from it was kept/)).toBeDefined());
    expect(screen.getByText(/7 unique diagnostic sites · stopped at size 1/)).toBeDefined();
    expect(screen.getByRole('button', { name: 'DMCs_output.txt' })).toBeDefined();
    expect(refineButton().disabled).toBe(false);
    expect(runButton().disabled).toBe(false);
  });

  it('keeps the primary result when the refinement fails', async () => {
    const user = await primaryDone();
    await startRefine(user);
    await backend.finishRefine(0, {
      ok: false,
      error: { code: 'REFINE_CONTEXT_UNAVAILABLE', message: 'The primary diagnosis is no longer available.' },
    });
    await waitFor(() => expect(screen.getByText(/Refinement failed: The primary diagnosis/)).toBeDefined());
    expect(screen.getByText(/7 unique diagnostic sites · stopped at size 1/)).toBeDefined();
    expect(screen.getByRole('button', { name: 'comparison_output.xlsx' })).toBeDefined();
  });

  it('shows refined results and files apart from the primary ones', async () => {
    const user = await primaryDone();
    const panel = within(refinementPanel());
    await user.click(panel.getByRole('checkbox', { name: 'Average similarity' }));
    await user.click(panel.getByRole('button', { name: 'Decrease Gap site count' }));
    await startRefine(user);
    await backend.finishRefine(0, ok(refined(backend.refineRequests[0])));

    const results = within(screen.getByLabelText('Refinement results'));
    expect(results.getByText('Refinement result')).toBeDefined();
    expect(results.getByText('Gap4', { selector: 'strong' })).toBeDefined();
    expect(results.getByText(/all 35 combinations evaluated/)).toBeDefined();
    expect(results.getByText(/worst-case similarity 25\.00% \(gap 75\.00%\)/)).toBeDefined();
    expect(results.getByRole('button', { name: 'DMCs_refinement_Gap4.txt' })).toBeDefined();
    expect(results.getByRole('button', { name: 'comparison_refinement_Gap4.xlsx' })).toBeDefined();
    expect(results.queryByText(/Avg\d/)).toBeNull();
    // The primary files are still the primary ones.
    expect(screen.getByRole('button', { name: 'DMCs_output.txt' })).toBeDefined();
  });

  it('reruns with new settings without rerunning Stage 1', async () => {
    const user = await primaryDone();
    await startRefine(user);
    await backend.finishRefine(0, ok(refined(backend.refineRequests[0])));
    await waitFor(() => expect(within(screen.getByLabelText('Refinement results')).getAllByText(/^(Gap5|Avg5)$/)).toHaveLength(2));

    const panel = within(refinementPanel());
    await user.click(panel.getByRole('button', { name: 'Decrease Average similarity site count' }));
    expect(panel.getByText(/settings above have changed/)).toBeDefined();
    await user.click(refineButton());
    await waitFor(() => expect(backend.refineRequests).toHaveLength(2));
    expect(backend.refineRequests[1].refinement.average.siteCount).toBe(4);
    expect(backend.runRequests).toHaveLength(1);
  });
});

describe('stale primary results', () => {
  it('withdraws refinement when a search option changes, and restores it when it is restored', async () => {
    const user = await primaryDone();
    await user.click(screen.getByRole('checkbox', { name: 'Ignore gaps' }));
    await waitFor(() => expect(refineButton().disabled).toBe(true));
    expect(within(refinementPanel()).getByText(/changed since the primary diagnosis ran/)).toBeDefined();
    await user.click(refineButton());
    expect(backend.refineRequests).toHaveLength(0);

    await user.click(screen.getByRole('checkbox', { name: 'Ignore gaps' }));
    await waitFor(() => expect(refineButton().disabled).toBe(false));
  });

  it('withdraws refinement when the maximum candidate size changes', async () => {
    const user = await primaryDone();
    await user.click(screen.getByRole('button', { name: 'Increase Maximum candidate DNC size' }));
    await waitFor(() => expect(refineButton().disabled).toBe(true));
  });

  it('withdraws refinement when the FASTA pool changes', async () => {
    const user = await primaryDone();
    await user.selectOptions(screen.getByLabelText('FASTA POOL'), 'all');
    await waitFor(() => expect(refineButton().disabled).toBe(true));
  });

  it('marks refined results as belonging to the earlier inputs once they change', async () => {
    const user = await primaryDone();
    await startRefine(user);
    await backend.finishRefine(0, ok(refined(backend.refineRequests[0])));
    await user.click(screen.getByRole('checkbox', { name: 'Ignore gaps' }));
    await waitFor(() =>
      expect(screen.getByText(/inputs have changed since/)).toBeDefined(),
    );
  });

  it('clears the refinement when Stage 1 is run again', async () => {
    const user = await primaryDone();
    await startRefine(user);
    await backend.finishRefine(0, ok(refined(backend.refineRequests[0])));
    await waitFor(() => expect(within(screen.getByLabelText('Refinement results')).getAllByText(/^(Gap5|Avg5)$/)).toHaveLength(2));

    await user.click(runButton());
    await waitFor(() => expect(screen.queryByRole('region', { name: 'Refinement' })).toBeNull());
    await backend.finishRun(1, ok({ ...PRIMARY, primaryResultId: 'primary-2' }));
    await waitFor(() => expect(refinementPanel()).toBeDefined());
    expect(screen.queryByLabelText('Refinement results')).toBeNull();
  });
});

describe('earlier refinements and long searches', () => {
  it('keeps listing an earlier refinement while a new one runs, and after it fails or is stopped', async () => {
    const user = await primaryDone();
    await startRefine(user);
    await backend.finishRefine(0, ok(refined(backend.refineRequests[0])));
    await waitFor(() => expect(within(screen.getByLabelText('Refinement results')).getAllByText(/^(Gap5|Avg5)$/)).toHaveLength(2));

    const panel = within(refinementPanel());
    await user.click(panel.getByRole('button', { name: 'Decrease Gap site count' }));
    await user.click(refineButton());
    await waitFor(() => expect(backend.refineRequests).toHaveLength(2));

    // While it runs: the earlier result is still there, labelled as earlier.
    let previous = within(screen.getByLabelText('Previous refinement results'));
    expect(previous.getAllByText(/^(Gap5|Avg5)$/)).toHaveLength(2);
    expect(previous.getByRole('button', { name: 'DMCs_refinement_Gap5_Avg5.txt' })).toBeDefined();
    // ...and the settings cannot be edited under the running refinement.
    expect((panel.getByLabelText('Gap site count') as HTMLInputElement).disabled).toBe(true);
    expect((panel.getByRole('checkbox', { name: 'Gap' }) as HTMLInputElement).disabled).toBe(true);

    await backend.finishRefine(1, {
      ok: false,
      error: { code: 'INTERNAL_ERROR', message: 'disk full' },
    });
    await waitFor(() => expect(screen.getByText(/Refinement failed: disk full/)).toBeDefined());
    previous = within(screen.getByLabelText('Previous refinement results'));
    expect(previous.getAllByText(/^(Gap5|Avg5)$/)).toHaveLength(2);
    expect(previous.getByText('Its files are unchanged.')).toBeDefined();
    expect((panel.getByLabelText('Gap site count') as HTMLInputElement).disabled).toBe(false);

    // A stopped third attempt keeps it too.
    await user.click(refineButton());
    await waitFor(() => expect(backend.refineRequests).toHaveLength(3));
    await backend.finishRefine(2, {
      ok: false,
      error: { code: 'RUN_CANCELLED', message: 'Refinement stopped.' },
    });
    await waitFor(() => expect(screen.getByText(/Refinement stopped\./)).toBeDefined());
    expect(within(screen.getByLabelText('Previous refinement results')).getAllByText(/^(Gap5|Avg5)$/)).toHaveLength(2);
  });

  it('sends one request for a double click', async () => {
    const user = await primaryDone();
    await user.dblClick(refineButton());
    await settle();
    expect(backend.refineRequests).toHaveLength(1);
  });

  it('shows the exact workload, and starts a very long search only after confirmation', async () => {
    // C(60, 5) = 5,461,512 combinations x 5 sites x 1,000 sequences: far past
    // the confirmation threshold. Nothing is capped or approximated.
    const user = await primaryDone({
      ...PRIMARY,
      refinementInputs: { uniqueSiteCount: 60, comparisonSequenceCount: 1000 },
    });
    const panel = within(refinementPanel());
    const workload = panel.getByLabelText('Refinement workload');
    expect(workload.textContent).toMatch(/^Long search · 60 unique sites · 1,000 comparison sequences · one pass · about \d+ (minutes|hours)/);
    expect(panel.getByText(/Gap5 · C\(60, 5\) = 5,461,512 combinations/)).toBeDefined();

    await user.click(refineButton());
    const confirm = within(screen.getByRole('group', { name: 'Confirm long refinement' }));
    expect(confirm.getByText(/will evaluate 5,461,512 combinations/)).toBeDefined();
    expect(backend.refineRequests).toHaveLength(0);

    // Declining sends nothing.
    await user.click(confirm.getByRole('button', { name: "Don't start" }));
    expect(screen.queryByRole('group', { name: 'Confirm long refinement' })).toBeNull();
    expect(backend.refineRequests).toHaveLength(0);

    // Changing a setting withdraws a pending confirmation.
    await user.click(refineButton());
    await user.click(panel.getByRole('button', { name: 'Increase Gap site count' }));
    expect(screen.queryByRole('group', { name: 'Confirm long refinement' })).toBeNull();

    // Confirming starts exactly the shown search.
    await user.click(refineButton());
    await user.click(screen.getByRole('button', { name: 'Start refinement' }));
    await waitFor(() => expect(backend.refineRequests).toHaveLength(1));
    expect(backend.refineRequests[0].refinement).toEqual({
      gap: { enabled: true, siteCount: 6 },
      average: { enabled: true, siteCount: 5 },
    });
  });

  it('starts a short search straight away', async () => {
    const user = await primaryDone();
    expect(within(refinementPanel()).getByLabelText('Refinement workload').textContent).toBe(
      '7 unique sites · 6 comparison sequences · one pass · under a minute (rough estimate)',
    );
    await startRefine(user);
    expect(screen.queryByRole('group', { name: 'Confirm long refinement' })).toBeNull();
  });
});

describe('when refinement is unavailable', () => {
  const NO_SITES: ProjectDiagnosisResult = {
    ...PRIMARY,
    refinementInputs: { uniqueSiteCount: 0, comparisonSequenceCount: 6 },
  };

  it('shows one explanation and no objective controls when there are no unique sites', async () => {
    await primaryDone(NO_SITES);
    const panel = within(refinementPanel());
    expect(panel.getByText(/no unique diagnostic sites to optimise/)).toBeDefined();
    expect(panel.queryByRole('checkbox')).toBeNull();
    expect(panel.queryByLabelText('Gap site count')).toBeNull();
    expect(panel.queryByRole('alert')).toBeNull();
    expect(panel.queryByRole('button', { name: /refine diagnosis|nothing to refine/i })).toBeNull();
  });

  it('points to continuing the primary search when it can continue', async () => {
    await primaryDone({
      ...NO_SITES,
      canContinue: true,
      resume: {
        startCombinationLength: 3,
        diagnosticCombinations: [],
        combinationsTestedByLength: { '1': 7, '2': 21 },
      },
    });
    expect(
      within(refinementPanel()).getByText(/Continue the primary DMC search above \(from size 3\) first/),
    ).toBeDefined();
  });

  it('keeps an impossible objective visible, unchanged, and lets the other run alone', async () => {
    const user = await primaryDone();
    const panel = within(refinementPanel());
    for (let i = 0; i < 3; i += 1) {
      await user.click(panel.getByRole('button', { name: 'Increase Average similarity site count' }));
    }
    expect((panel.getByLabelText('Average similarity site count') as HTMLInputElement).value).toBe('8');
    expect(panel.getByRole('alert').textContent).toMatch(
      /8 sites requested.*only 7.*Lower it to 7 or fewer, or turn Average similarity off\./,
    );
    expect(refineButton().disabled).toBe(true);

    await user.click(panel.getByRole('checkbox', { name: 'Average similarity' }));
    expect(panel.queryByRole('alert')).toBeNull();
    expect((panel.getByLabelText('Average similarity site count') as HTMLInputElement).value).toBe('8');
    await startRefine(user);
    expect(backend.refineRequests[0].refinement).toEqual({
      gap: { enabled: true, siteCount: 5 },
      average: { enabled: false, siteCount: 8 },
    });
  });

  it('blocks refinement while the focal set has unsaved edits, and says why', async () => {
    const user = await primaryDone();
    expect(refineButton().disabled).toBe(false);
    // Edit the focal list without saving. The saved membership (what Stage 1
    // ran with, and what a refinement would use) is unchanged; the draft is not.
    const editor = document.querySelector('.cm-content') as HTMLElement;
    await user.click(editor);
    await user.type(editor, '; C1_other');
    await settle();
    await waitFor(() => expect(refineButton().disabled).toBe(true));
    expect(within(refinementPanel()).getByText(/unsaved changes/)).toBeDefined();
    await user.click(refineButton());
    expect(backend.refineRequests).toHaveLength(0);
  });

  it('shows exact counts from the backend beyond 2^53', async () => {
    const user = await primaryDone();
    await startRefine(user);
    const base = refined(backend.refineRequests[0]);
    await backend.finishRefine(
      0,
      ok({
        ...base,
        objectives: base.objectives.map((objective) => ({
          ...objective,
          combinationsEvaluated: Number('9007199254740993'),
          combinationsTotal: Number('9007199254740993'),
          combinationsEvaluatedExact: '9007199254740993',
          combinationsTotalExact: '9007199254740993',
        })),
      }),
    );
    const results = within(screen.getByLabelText('Refinement results'));
    expect(results.getAllByText(/all 9,007,199,254,740,993 combinations evaluated/)).toHaveLength(2);
  });
});
