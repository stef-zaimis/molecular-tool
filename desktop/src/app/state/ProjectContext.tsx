import {
  createContext,
  useCallback,
  useContext,
  useEffect,
  useMemo,
  useReducer,
  useRef,
} from 'react';
import type { Dispatch, ReactNode } from 'react';
import {
  activeDraft as selectActiveDraft,
  appReducer,
  createInitialState,
  refinementInputKey,
  runInputKey,
  scopeFileIds,
  selectedFileId,
} from './projectState';
import type { AppAction, AppState } from './projectState';
import type { FocalDraft, HeaderListKind } from './focalDrafts';
import {
  headersOf,
  isDirty,
  lockBlockedReason,
  normaliseHeaders,
  saveRequestFor,
} from './focalDrafts';
import { evaluateRunGate } from './runGate';
import type { RunGate } from './runGate';
import { evaluateRefineGate } from './refinement';
import type { RefineGate } from './refinement';
import type { DiagnosisResumeState, FastaCandidate } from '../../backendContract';
import { desktop } from '../desktopApi';
import type { DesktopApi } from '../../preload';
import { describeSources, sourceBannerMessage } from './sourceStatus';
import type { SourceView } from './sourceStatus';

/** How long typing must settle before the backend is asked about presence. */
const PRESENCE_DEBOUNCE_MS = 300;

/**
 * A correlation id for one analysis run.
 *
 * `crypto.randomUUID` where it exists; a counter otherwise, which is enough
 * because the only thing it has to do is differ from the run before it.
 */
let runCounter = 0;
function nextRunToken(): string {
  runCounter += 1;
  const unique = globalThis.crypto?.randomUUID?.();
  return unique ?? `run-${runCounter}-${Date.now()}`;
}

interface ProjectContextValue {
  readonly state: AppState;
  readonly dispatch: Dispatch<AppAction>;

  /* ---- focal drafts ------------------------------------------------ */

  /** The working copy the workspace is editing. Never a database row. */
  readonly activeDraft: FocalDraft;
  /** Commit the working copy. The only focal write ordinary editing performs. */
  readonly saveActiveDraft: () => Promise<boolean>;
  /**
   * `+`: expand a query to exact headers within the current scope and append
   * them to `list` (the focal list unless told otherwise).
   */
  readonly addByQuery: (query: string, list?: HeaderListKind) => Promise<boolean>;
  /** `−`: drop working headers of `list` containing the query. Never searches the FASTA. */
  readonly removeByQuery: (query: string, list?: HeaderListKind) => Promise<boolean>;
  /**
   * Lock or unlock a SAVED, CLEAN draft.
   *
   * Refuses a new or dirty one rather than auto-saving: locking marks a set as
   * final, and there has to be a final version to mark.
   */
  readonly setDraftLocked: (key: string, locked: boolean) => Promise<boolean>;
  /**
   * Delete a draft. A saved set is deleted from the project; a never-saved one
   * only ever existed here, so it is dropped locally.
   */
  readonly deleteDraft: (key: string) => Promise<boolean>;

  /* ---- scope and run ----------------------------------------------- */

  /** The linked files the current scope covers, in project order. */
  readonly scopeSourceIds: readonly string[];
  readonly runGate: RunGate;
  /** Run, or continue, Molecular Diagnosis over the project scope. */
  readonly runDiagnosis: (resume?: DiagnosisResumeState | null) => Promise<void>;
  /** Ask the run in flight to stop. A second request while stopping is ignored. */
  readonly stopDiagnosis: () => Promise<void>;
  /**
   * Whether the offered continuation still belongs to the current inputs.
   * False once the focal set, comparison set, scope or a search option that
   * shapes the search has changed since the run that produced it.
   */
  readonly continuationCurrent: boolean;

  /* ---- refinement (Stage 2) ------------------------------------------ */

  /** Whether a refinement may start, and why not. Explains; the backend enforces. */
  readonly refineGate: RefineGate;
  /**
   * Refine the primary result on screen with the current refinement settings.
   * Only ever called from the user's click; nothing starts it automatically.
   */
  readonly refineDiagnosis: () => Promise<void>;
  /** Ask the refinement in flight to stop. The primary result is unaffected. */
  readonly stopRefinement: () => Promise<void>;
  /**
   * Whether the primary result on screen still belongs to the current inputs
   * (maximum size included). False withdraws refinement until Stage 1 reruns.
   */
  readonly refinementCurrent: boolean;

  /* ---- persistent project ------------------------------------------ */

  /** Every linked FASTA, already turned into display semantics. */
  readonly sourceViews: readonly SourceView[];
  /** One line summarising anything the user must deal with, or null. */
  readonly sourceBanner: string | null;
  /**
   * Open an EXISTING project directory. Resolves to whether it opened.
   *
   * Never creates one: a folder with no `project.sqlite` comes back as
   * `PROJECT_NOT_FOUND` and is surfaced as a notice.
   */
  readonly openProject: (projectDir: string) => Promise<boolean>;
  /** Initialise a NEW project. Refused if the folder already holds one. */
  readonly createProject: (projectDir: string, title?: string) => Promise<boolean>;
  /** Prompt for a directory, then open the existing project in it. */
  readonly chooseProjectDirectory: () => Promise<boolean>;
  /** Rename the open project. */
  readonly setProjectTitle: (title: string) => Promise<boolean>;
  /**
   * Re-read linked-file state.
   *
   * `strong` hashes files that have not been proven this session. It is for
   * deliberate user actions and for immediately before a run — never for
   * incidental refreshes, and never for typing.
   */
  readonly refreshSources: (strong?: boolean) => Promise<void>;
  /**
   * Prompt for FASTA files, VET each one, and either link them (project open)
   * or hold them as pending candidates (project not created yet).
   *
   * Valid files are always kept; rejected ones are reported inline and never
   * discard the rest of the selection.
   */
  readonly chooseFastaFiles: () => Promise<void>;
  /**
   * Link vetted candidates gathered before Create.
   *
   * Takes them as an argument rather than reading state: opening the new
   * project clears `pending`, so by the time this runs the list it was meant to
   * link is already gone. The caller captures it first.
   */
  readonly linkCandidates: (
    candidates: readonly FastaCandidate[],
    /** Paths locked before Create, re-applied through the backend once linked. */
    lockedPaths?: readonly string[],
  ) => Promise<void>;
  readonly unlinkSource: (fastaFileId: string) => Promise<void>;
  /** Lock or unlock a linked source. A locked source stays analysable. */
  readonly setSourceLocked: (fastaFileId: string, locked: boolean) => Promise<void>;
  readonly reindexSource: (fastaFileId: string) => Promise<void>;
  /** Prompt for the file's new location and repoint the link at it. */
  readonly relinkSource: (fastaFileId: string) => Promise<void>;
}

const ProjectContext = createContext<ProjectContextValue | null>(null);

/** `project.open` and `project.create` resolve to the same shape. */
type DesktopProjectOpen = DesktopApi['project']['open'];

export function ProjectProvider({ children }: { children: ReactNode }): JSX.Element {
  const [state, dispatch] = useReducer(appReducer, undefined, createInitialState);

  const activeDraft = selectActiveDraft(state);
  /*
   * THREE scopes, deliberately distinct.
   *
   *  1. run scope     — the files an analysis reads
   *  2. `+` scope     — the files a query searches
   *  3. presence scope — the files a header is COMPARED against
   *
   * (1) and (2) are the same thing and follow the FASTA pool selector. (3) is
   * always every linked file, because "present, but in a different file" is
   * only sayable if the other files were consulted. Widening (2) to match (3)
   * would make `+` add headers the run will not read; narrowing (3) to match
   * (2) would paint a header red that the project plainly contains.
   */
  const scopeSourceIds = useMemo(() => scopeFileIds(state), [state]);
  const presenceComparisonIds = useMemo(
    () => state.sources.items.map((item) => item.fastaFileId),
    [state.sources.items],
  );
  const selectedFasta = selectedFileId(state);

  /*
   * Read through refs so the FASTA callbacks stay stable. They are passed to
   * the picker, which is rendered on a page that re-renders as the title is
   * typed; rebuilding them each keystroke would churn every consumer.
   */
  const projectIsOpen = useRef(state.project.status === 'open');
  projectIsOpen.current = state.project.status === 'open';

  /* ------------------------------------------------------------------ *
   * Persistent project
   * ------------------------------------------------------------------ */

  const loadFocalSets = useCallback(async () => {
    const response = await desktop().project.listFocalSets();
    if (response.ok) {
      dispatch({ type: 'focalSetsLoaded', focalSets: response.result.focalSets });
    } else {
      dispatch({ type: 'showNotice', message: response.error.message });
    }
  }, []);

  /*
   * Opening and creating are separate calls to separate backend methods.
   *
   * They used to be one: `project.open` created a database if the folder did
   * not have one, which meant "Open Existing Project" on the wrong folder
   * produced an empty project that looked exactly like lost work.
   */
  const applyOpenResult = useCallback(
    async (projectDir: string, response: Awaited<ReturnType<DesktopProjectOpen>>) => {
      if (response.ok) {
        // The response already includes a status sweep, so a file that went
        // missing while the app was closed is visible on the first paint
        // rather than appearing a moment later.
        dispatch({ type: 'projectOpened', result: response.result });
        await loadFocalSets();
        return true;
      }
      dispatch({ type: 'projectOpenFailed', projectDir, error: response.error });
      dispatch({ type: 'showNotice', message: response.error.message });
      return false;
    },
    [loadFocalSets],
  );

  const openProject = useCallback(
    async (projectDir: string) => {
      dispatch({ type: 'projectOpening', projectDir });
      return applyOpenResult(projectDir, await desktop().project.open(projectDir));
    },
    [applyOpenResult],
  );

  const createProject = useCallback(
    async (projectDir: string, title?: string) => {
      dispatch({ type: 'projectOpening', projectDir });
      return applyOpenResult(projectDir, await desktop().project.create(projectDir, title));
    },
    [applyOpenResult],
  );

  const chooseProjectDirectory = useCallback(async () => {
    const directory = await desktop().projectDialog.selectDirectory();
    // A cancelled dialog is not a failure; leave any open project alone.
    if (!directory) return false;
    return openProject(directory);
  }, [openProject]);

  const setProjectTitle = useCallback(async (title: string) => {
    const response = await desktop().project.setTitle(title);
    if (response.ok) {
      dispatch({ type: 'projectTitleChanged', title: response.result.metadata.title });
      return true;
    }
    dispatch({ type: 'showNotice', message: response.error.message });
    return false;
  }, []);

  /*
   * Cheap by default. `refreshSources()` is a stat comparison per file, which
   * is what makes it safe to run on window focus and on every screen change;
   * `refreshSources(true)` escalates to SHA-256 for files not yet proven this
   * session, and is only ever called from an explicit user action.
   */
  const refreshSources = useCallback(async (strong = false) => {
    dispatch({ type: 'sourcesRefreshing' });
    const response = await desktop().project.refreshSources(strong);
    if (response.ok) {
      dispatch({ type: 'sourcesRefreshed', sources: response.result.sources });
    } else {
      dispatch({ type: 'sourcesRefreshFailed' });
    }
  }, []);

  /**
   * Vet a selection, one file at a time.
   *
   * Per file rather than all-or-nothing: one malformed file among five must not
   * throw away the other four, and the user has to be told WHICH one was
   * refused and why. The check is the backend's own scanner, so nothing is
   * judged by its extension.
   */
  const vetCandidates = useCallback(async (paths: readonly string[]) => {
    const accepted: FastaCandidate[] = [];
    const rejected: string[] = [];

    for (const path of paths) {
      const response = await desktop().project.validateFastaCandidate(path);
      if (response.ok) {
        accepted.push(response.result.candidate);
      } else {
        rejected.push(`${fileName(path)}: ${response.error.message}`);
      }
    }

    return { accepted, rejected };
  }, []);

  /**
   * Link paths, optionally carrying a lock the user set before the project
   * existed.
   *
   * The lock is applied through `project.setFastaFileLocked` the moment the
   * file HAS an id — the same call the row makes when it is clicked on a linked
   * source — so there is one lock mechanism, not a pending one and a real one.
   * A file that links but fails to lock stays linked and says so.
   */
  const linkFastaFiles = useCallback(
    async (paths: readonly string[], lockedPaths: readonly string[] = []) => {
      if (paths.length === 0) return [] as string[];

      const shouldLock = new Set(lockedPaths);
      const failures: string[] = [];
      for (const path of paths) {
        const response = await desktop().project.linkFasta(path);
        if (!response.ok) {
          failures.push(`${fileName(path)}: ${response.error.message}`);
          continue;
        }

        dispatch({ type: 'sourceUpdated', source: response.result.source });

        if (shouldLock.has(path)) {
          const locked = await desktop().project.setFastaFileLocked(
            response.result.fastaFileId,
            true,
          );
          if (locked.ok) {
            dispatch({ type: 'sourceUpdated', source: locked.result.source });
          } else {
            failures.push(`${fileName(path)}: ${locked.error.message}`);
          }
        }
      }
      return failures;
    },
    [],
  );

  const chooseFastaFiles = useCallback(async () => {
    const paths = await desktop().dialog.selectFastaFiles();
    if (paths.length === 0) return;

    dispatch({ type: 'setSourceError', message: null });
    const { accepted, rejected } = await vetCandidates(paths);

    if (projectIsOpen.current) {
      // The project exists: vetted files go straight in.
      const failures = await linkFastaFiles(accepted.map((candidate) => candidate.path));
      const problems = [...rejected, ...failures];
      if (problems.length > 0) dispatch({ type: 'setSourceError', message: problems.join(' · ') });
      return;
    }

    // No project yet: hold them, showing the same table the project will.
    if (accepted.length > 0) dispatch({ type: 'addPendingCandidates', candidates: accepted });
    if (rejected.length > 0) dispatch({ type: 'setSourceError', message: rejected.join(' · ') });
  }, [vetCandidates, linkFastaFiles]);

  const linkCandidates = useCallback(
    async (candidates: readonly FastaCandidate[], lockedPaths: readonly string[] = []) => {
      const failures = await linkFastaFiles(
        candidates.map((candidate) => candidate.path),
        lockedPaths,
      );
      if (failures.length > 0) dispatch({ type: 'setSourceError', message: failures.join(' · ') });
    },
    [linkFastaFiles],
  );

  const setSourceLocked = useCallback(async (fastaFileId: string, locked: boolean) => {
    const response = await desktop().project.setFastaFileLocked(fastaFileId, locked);
    if (response.ok) {
      dispatch({ type: 'sourceUpdated', source: response.result.source });
    } else {
      dispatch({ type: 'showNotice', message: response.error.message });
    }
  }, []);

  const unlinkSource = useCallback(async (fastaFileId: string) => {
    const response = await desktop().project.unlinkFasta(fastaFileId);
    if (response.ok) {
      dispatch({ type: 'sourceRemoved', fastaFileId });
    } else {
      dispatch({ type: 'showNotice', message: response.error.message });
    }
  }, []);

  const reindexSource = useCallback(async (fastaFileId: string) => {
    // The status shows "Re-indexing" for the whole read, so a large file does
    // not sit there still labelled "Changed on disk" with nothing happening.
    dispatch({ type: 'sourceActivity', fastaFileId, activity: 'reindexing' });
    const response = await desktop().project.reindexFasta(fastaFileId);
    if (response.ok) {
      dispatch({ type: 'sourceUpdated', source: response.result.source });
    } else {
      dispatch({ type: 'sourceActivity', fastaFileId, activity: 'idle' });
      dispatch({ type: 'showNotice', message: response.error.message });
    }
  }, []);

  const relinkSource = useCallback(async (fastaFileId: string) => {
    const path = await desktop().dialog.selectFastaFile();
    if (!path) return;

    dispatch({ type: 'sourceActivity', fastaFileId, activity: 'relinking' });
    const response = await desktop().project.relinkFasta(fastaFileId, path);
    if (response.ok) {
      dispatch({ type: 'sourceUpdated', source: response.result.source });
      dispatch({
        type: 'showNotice',
        message: response.result.identical
          ? 'Relinked to an identical copy; nothing needed rebuilding.'
          : 'Relinked and re-indexed from the new file.',
      });
    } else {
      dispatch({ type: 'sourceActivity', fastaFileId, activity: 'idle' });
      dispatch({ type: 'showNotice', message: response.error.message });
    }
  }, []);

  /* ------------------------------------------------------------------ *
   * Focal drafts
   * ------------------------------------------------------------------ */

  const saveActiveDraft = useCallback(async () => {
    const request = saveRequestFor(activeDraft);
    if (!request.title) {
      dispatch({ type: 'showNotice', message: 'Give the focal set a title before saving it.' });
      return false;
    }

    const response = await desktop().project.saveFocalSet(request);
    if (!response.ok) {
      dispatch({ type: 'showNotice', message: response.error.message });
      return false;
    }

    // The backend response is canonical — it carries the ids, ordering and
    // deduplication the database actually applied — so it replaces the working
    // copy rather than merely marking it clean.
    dispatch({ type: 'focalDraftSaved', key: activeDraft.key, focalSet: response.result.focalSet });
    return true;
  }, [activeDraft]);

  const setDraftLocked = useCallback(
    async (key: string, locked: boolean) => {
      const draft = state.focalDrafts.find((candidate) => candidate.key === key);
      if (!draft) return false;

      // Locking is only meaningful for something that exists and is settled.
      // Auto-saving first would commit a version the user never approved.
      const blocked = locked ? lockBlockedReason(draft) : null;
      if (blocked) {
        dispatch({ type: 'showNotice', message: blocked });
        return false;
      }
      if (draft.persistedId === null) {
        dispatch({ type: 'showNotice', message: 'Save this focal set before locking it.' });
        return false;
      }

      const response = await desktop().project.setFocalSetLocked(draft.persistedId, locked);
      if (!response.ok) {
        dispatch({ type: 'showNotice', message: response.error.message });
        return false;
      }

      // The canonical response decides, not the click.
      dispatch({ type: 'focalDraftLockChanged', key, focalSet: response.result.focalSet });
      return true;
    },
    [state.focalDrafts],
  );

  const deleteDraft = useCallback(
    async (key: string) => {
      const draft = state.focalDrafts.find((candidate) => candidate.key === key);
      if (!draft) return false;

      if (draft.locked) {
        dispatch({
          type: 'showNotice',
          message: 'This focal set is locked. Unlock it before deleting it.',
        });
        return false;
      }

      // A never-saved draft has no database row to remove; dropping it locally
      // IS the whole deletion.
      if (draft.persistedId !== null) {
        const response = await desktop().project.deleteFocalSet(draft.persistedId);
        if (!response.ok) {
          dispatch({ type: 'showNotice', message: response.error.message });
          return false;
        }
      }

      dispatch({ type: 'removeFocalDraft', key });
      return true;
    },
    [state.focalDrafts],
  );

  const addByQuery = useCallback(
    async (query: string, list: HeaderListKind = 'focal') => {
      if (!query.trim()) {
        dispatch({ type: 'showNotice', message: 'Type something to search for.' });
        return false;
      }

      /*
       * Resolved through `resolveFocalAddQuery`, NOT `searchHeaders`.
       *
       * `searchHeaders` is a capped preview: expanding `+` through it silently
       * truncated a query matching more headers than the cap, so the focal set
       * ended up smaller than the user asked for. This operation is uncapped,
       * and refuses outright (SEARCH_SCOPE_UNAVAILABLE) if a file in the scope
       * could not be searched, rather than returning a partial answer.
       *
       * The scope here is the ANALYSIS/search scope — one file when one is
       * selected — not the wider presence comparison scope.
       */
      const response = await desktop().project.resolveFocalAddQuery(query, scopeSourceIds);
      if (!response.ok) {
        dispatch({ type: 'showNotice', message: response.error.message });
        return false;
      }

      const { headers } = response.result;
      if (headers.length === 0) {
        dispatch({ type: 'showNotice', message: `No header contains "${query.trim()}".` });
        return false;
      }

      dispatch({
        type: 'setDraftHeaders',
        key: activeDraft.key,
        // Deterministic hit order, deduplicated against what is already there
        // by `normaliseHeaders`. The query itself is never stored.
        // No `coalesce`: `+` is one deliberate action and one undo step.
        // Nothing is filtered against the OTHER list: a header that lands in
        // both is shown as a conflict, never silently dropped.
        headers: [...headersOf(activeDraft, list), ...headers],
        list,
      });
      return true;
    },
    [activeDraft, scopeSourceIds],
  );

  const removeByQuery = useCallback(
    async (query: string, list: HeaderListKind = 'focal') => {
      if (!query.trim()) {
        dispatch({ type: 'showNotice', message: 'Type something to remove.' });
        return false;
      }

      // Matched in Python so `−` uses the same casefold as everything else,
      // and against the WORKING copy, not the FASTA.
      const current = headersOf(activeDraft, list);
      const response = await desktop().project.matchFocalHeaders(query, current);
      if (!response.ok) {
        dispatch({ type: 'showNotice', message: response.error.message });
        return false;
      }

      const doomed = new Set(response.result.matched);
      if (doomed.size === 0) {
        dispatch({
          type: 'showNotice',
          message: `No ${list === 'focal' ? 'focal' : 'comparison'} entry contains "${query.trim()}".`,
        });
        return false;
      }

      dispatch({
        type: 'setDraftHeaders',
        key: activeDraft.key,
        headers: current.filter((header) => !doomed.has(header)),
        list,
      });
      return true;
    },
    [activeDraft],
  );

  /* ------------------------------------------------------------------ *
   * Presence
   * ------------------------------------------------------------------ */

  /*
   * Debounced, generation-tagged, and index-only.
   *
   * `project.headerPresence` opens no file and hashes nothing, so there is no
   * filesystem work to cancel — the debounce exists to avoid pointless round
   * trips, and the generation token exists so an answer about an older draft
   * can never repaint the current one.
   */
  const presenceGeneration = useRef(0);
  /*
   * Presence is asked for focal AND comparison entries in one request. The
   * answer is keyed by header, so both editors and the run gate read the same
   * map, and the comparison list needs no presence machinery of its own.
   */
  const draftHeaders = useMemo(
    () => normaliseHeaders([...activeDraft.headers, ...activeDraft.comparison]),
    [activeDraft.headers, activeDraft.comparison],
  );
  const projectOpen = state.project.status === 'open';
  const comparisonKey = presenceComparisonIds.join(' ');
  const scopeKey = scopeSourceIds.join(' ');

  useEffect(() => {
    if (!projectOpen) return;

    const headers = normaliseHeaders(draftHeaders);
    if (headers.length === 0) {
      dispatch({ type: 'presenceCleared' });
      return;
    }

    /*
     * TWO questions, so up to two answers.
     *
     *  display — compared against every linked file, so "absent here, present
     *            over there" is sayable and can read orange;
     *  run     — compared against the analysis scope alone, because that is
     *            what a run will actually read.
     *
     * Gating on the display answer was a correctness bug: an unrelated
     * unavailable FASTA turned a header's display state UNKNOWN, and the gate
     * then blamed "a selected FASTA is unavailable" while the selected file was
     * healthy. Under All files the two scopes coincide, so one call serves both.
     */
    const sameScope = selectedFasta === null && comparisonKey === scopeKey;

    const ticket = ++presenceGeneration.current;
    const timer = setTimeout(() => {
      dispatch({ type: 'presenceRequested', generation: ticket });

      const display = desktop().project.headerPresence(
        headers,
        selectedFasta,
        presenceComparisonIds,
      );
      const run = sameScope
        ? display
        : desktop().project.headerPresence(headers, selectedFasta, scopeSourceIds);

      void Promise.all([display, run]).then(([displayResponse, runResponse]) => {
        if (!displayResponse.ok) {
          dispatch({ type: 'presenceFailed', generation: ticket, error: displayResponse.error });
          return;
        }
        if (!runResponse.ok) {
          dispatch({ type: 'presenceFailed', generation: ticket, error: runResponse.error });
          return;
        }
        dispatch({
          type: 'presenceLoaded',
          generation: ticket,
          entries: displayResponse.result.entries,
          runEntries: runResponse.result.entries,
        });
      });
    }, PRESENCE_DEBOUNCE_MS);

    return () => clearTimeout(timer);
    // The joined keys stand in for the id arrays so a re-render with equal
    // arrays does not re-ask.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [projectOpen, draftHeaders, selectedFasta, comparisonKey, scopeKey]);

  /*
   * Lifecycle refreshes.
   *
   * A linked file can change while the app is in the background, so the state
   * on screen is only trustworthy if it is re-read at the moments the user
   * comes back to it: regaining window focus, and entering a screen that shows
   * or acts on sources. Both take the cheap path.
   *
   * Note what is NOT here: nothing in the focal editor triggers this. Focal
   * edits are answered from the header index, so typing never causes a stat
   * sweep, let alone a rehash.
   */
  useEffect(() => {
    if (!projectOpen) return;
    const onFocus = () => void refreshSources(false);
    window.addEventListener('focus', onFocus);
    return () => window.removeEventListener('focus', onFocus);
  }, [projectOpen, refreshSources]);

  useEffect(() => {
    if (!projectOpen) return;
    void refreshSources(false);
  }, [projectOpen, state.screen, state.activeAnalysis, refreshSources]);

  /* ------------------------------------------------------------------ *
   * Runs
   * ------------------------------------------------------------------ */

  const scopeSources = useMemo(
    () => state.sources.items.filter((item) => scopeSourceIds.includes(item.fastaFileId)),
    [state.sources.items, scopeSourceIds],
  );

  const runGate = useMemo(
    () =>
      evaluateRunGate({
        draft: activeDraft,
        // The RUN-scope answer, never the display one.
        presence: state.runPresence,
        singleFileScope: state.fastaScope.kind === 'file',
        scopeSources,
        // A refinement occupies the backend just as a primary run does.
        running:
          state.diagnosisRun.status === 'running' ||
          state.diagnosisRefinement.status === 'running',
      }),
    [
      activeDraft,
      state.runPresence,
      state.fastaScope.kind,
      scopeSources,
      state.diagnosisRun.status,
      state.diagnosisRefinement.status,
    ],
  );

  /*
   * Live progress from the backend.
   *
   * Subscribed once for the lifetime of the provider, not per run: the
   * subscription is to the CHANNEL, and the reducer decides whether a given
   * notification belongs to the run currently in flight. Doing it per run would
   * mean a notification arriving in the gap between two runs had nowhere to go.
   */
  useEffect(() => {
    return desktop().project.onDiagnosisProgress((progress) => {
      dispatch({ type: 'diagnosisProgress', progress });
    });
  }, []);

  /* The inputs a continuation is bound to; see `runInputKey`. */
  const inputKey = useMemo(() => runInputKey(state), [state]);
  const continuationCurrent =
    state.diagnosisRun.status === 'succeeded' && state.diagnosisRun.inputKey === inputKey;

  /* The inputs a primary RESULT is bound to; see `refinementInputKey`. */
  const refinementKey = useMemo(() => refinementInputKey(state), [state]);
  const refinementCurrent =
    state.diagnosisRun.status === 'succeeded' &&
    state.diagnosisRun.refinementKey === refinementKey;

  const refineGate = useMemo(() => {
    const run = state.diagnosisRun;
    const primary = run.status === 'succeeded' ? run.result : null;
    return evaluateRefineGate({
      settings: state.refinementSettings,
      uniqueSiteCount: primary?.refinementInputs?.uniqueSiteCount ?? null,
      primaryAvailable: Boolean(primary?.primaryResultId),
      inputsCurrent: refinementCurrent,
      draftDirty: isDirty(activeDraft),
      busy: state.diagnosisRefinement.status === 'running',
    });
  }, [
    state.diagnosisRun,
    state.refinementSettings,
    state.diagnosisRefinement.status,
    refinementCurrent,
    activeDraft,
  ]);

  const runDiagnosis = useCallback(
    async (resume: DiagnosisResumeState | null = null) => {
      /*
       * The WHOLE gate is enforced here, not just the saved-set half.
       *
       * A disabled button is a hint, not a guarantee: a keyboard path, a stale
       * render, or a future caller can all reach this function while the gate
       * is closed. Re-checking it here means every refusal — dirty set, unknown
       * presence, an entry missing from the scope, no linked file — is caught
       * with the same sentence the button was showing, instead of becoming a
       * backend error after the fact.
       */
      if (!runGate.canRun) {
        if (runGate.reason) dispatch({ type: 'showNotice', message: runGate.reason });
        return;
      }

      /*
       * A continuation reuses combinations tested against the inputs of the
       * run that produced it. Against anything else it would be wrong, so it
       * is refused here (the panel has stopped offering it) and again by the
       * backend, which checks a fingerprint of the real inputs.
       */
      if (resume !== null && !continuationCurrent) {
        dispatch({
          type: 'showNotice',
          message:
            'The analysis inputs changed since that search stopped, so it cannot be continued. Run it again instead.',
        });
        return;
      }

      const focalSetId = activeDraft.persistedId;
      // Belt and braces: the gate already refuses a new draft, and there would
      // be no saved focal set for a report to name.
      if (focalSetId === null) {
        dispatch({
          type: 'showNotice',
          message: 'Save this focal set before running an analysis with it.',
        });
        return;
      }

      const config = state.molecularDiagnosis;
      const singleFile = state.fastaScope.kind === 'file';

      /*
       * One token per run, minted here.
       *
       * It goes out with the request and comes back on every progress
       * notification, which is how the reducer tells this run's progress from
       * that of a run the user has already replaced. The backend treats it as
       * opaque.
       */
      const runToken = nextRunToken();
      dispatch({
        type: 'diagnosisStarted',
        continuing: resume !== null,
        runToken,
        startedAt: Date.now(),
        inputKey,
        refinementKey,
      });

      const response = await desktop().project.runMolecularDiagnosis({
        focalSetId,
        fastaFileIds: scopeSourceIds,
        singleFile,
        runToken,
        options: {
          ignoreGaps: config.ignoreGaps,
          giveBenefitOfDoubtToAmbiguousBases: config.giveBenefitOfDoubtToAmbiguousBases,
          minCandidateSize: config.minCandidateSize,
          maxCandidateSize: config.maxCandidateSize,
        },
        resume,
      });

      // Tagged with the token: the reducer applies it only to this run.
      if (response.ok) {
        dispatch({ type: 'diagnosisSucceeded', runToken, result: response.result });
      } else {
        dispatch({ type: 'diagnosisFailed', runToken, error: response.error });
      }
    },
    [
      runGate,
      continuationCurrent,
      inputKey,
      refinementKey,
      activeDraft.persistedId,
      state.molecularDiagnosis,
      state.fastaScope.kind,
      scopeSourceIds,
    ],
  );

  const stopDiagnosis = useCallback(async () => {
    const run = state.diagnosisRun;
    // One request per run: Stop is disabled while stopping, and this guard
    // covers a double click that lands before the re-render.
    if (run.status !== 'running' || run.stopping) return;
    const { runToken } = run;
    dispatch({ type: 'diagnosisStopRequested', runToken });

    const response = await desktop().project.cancelDiagnosis(runToken);
    if (!response.ok) {
      dispatch({ type: 'diagnosisStopFailed', runToken });
      dispatch({ type: 'showNotice', message: `The analysis could not be stopped: ${response.error.message}` });
    }
    // On success there is nothing more to do here: the run's own request now
    // settles with RUN_CANCELLED, and that is what ends it.
  }, [state.diagnosisRun]);

  /*
   * Two clicks before the re-render that disables the button would both see
   * the open gate. The reducer ignores the second start, but its request would
   * still reach the backend and write a second set of files. This ref is set
   * synchronously, so at most one refinement request is ever in flight.
   */
  const refineInFlight = useRef(false);

  const refineDiagnosis = useCallback(async () => {
    // The whole gate again, for the same reason as `runDiagnosis`.
    if (!refineGate.canRefine) {
      if (refineGate.reason) dispatch({ type: 'showNotice', message: refineGate.reason });
      return;
    }
    const run = state.diagnosisRun;
    if (run.status !== 'succeeded' || !run.result.primaryResultId) return;
    if (refineInFlight.current) return;
    refineInFlight.current = true;
    try {
      const primary = run.result;
      const primaryResultId = run.result.primaryResultId;
      const settings = state.refinementSettings;
      const config = state.molecularDiagnosis;

      const runToken = nextRunToken();
      dispatch({
        type: 'refinementStarted',
        runToken,
        startedAt: Date.now(),
        primaryResultId,
        settings,
      });

      /*
       * Names the PRIMARY run's scope. The gate has established the current
       * inputs still equal it; the backend checks again against a fingerprint
       * of the real inputs and refuses on any difference.
       */
      const response = await desktop().project.refineMolecularDiagnosis({
        primaryResultId,
        focalSetId: primary.focalSetId,
        fastaFileIds: primary.fastaFileIds,
        singleFile: state.fastaScope.kind === 'file',
        runToken,
        options: {
          ignoreGaps: config.ignoreGaps,
          giveBenefitOfDoubtToAmbiguousBases: config.giveBenefitOfDoubtToAmbiguousBases,
          minCandidateSize: config.minCandidateSize,
          maxCandidateSize: config.maxCandidateSize,
        },
        refinement: settings,
      });

      if (response.ok) {
        dispatch({ type: 'refinementSucceeded', runToken, result: response.result });
      } else {
        dispatch({ type: 'refinementFailed', runToken, error: response.error });
      }
    } finally {
      refineInFlight.current = false;
    }
  }, [
    refineGate,
    state.diagnosisRun,
    state.refinementSettings,
    state.molecularDiagnosis,
    state.fastaScope.kind,
  ]);

  const stopRefinement = useCallback(async () => {
    const refinement = state.diagnosisRefinement;
    if (refinement.status !== 'running' || refinement.stopping) return;
    const { runToken } = refinement;
    dispatch({ type: 'refinementStopRequested', runToken });

    const response = await desktop().project.cancelDiagnosis(runToken);
    if (!response.ok) {
      dispatch({ type: 'refinementStopFailed', runToken });
      dispatch({
        type: 'showNotice',
        message: `The refinement could not be stopped: ${response.error.message}`,
      });
    }
  }, [state.diagnosisRefinement]);

  const sourceViews = useMemo(
    () => describeSources(state.sources.items, state.sources.activity),
    [state.sources.items, state.sources.activity],
  );

  const value = useMemo<ProjectContextValue>(
    () => ({
      state,
      dispatch,
      activeDraft,
      saveActiveDraft,
      addByQuery,
      removeByQuery,
      setDraftLocked,
      deleteDraft,
      scopeSourceIds,
      runGate,
      runDiagnosis,
      stopDiagnosis,
      continuationCurrent,
      refineGate,
      refineDiagnosis,
      stopRefinement,
      refinementCurrent,
      sourceViews,
      sourceBanner: sourceBannerMessage(sourceViews),
      openProject,
      createProject,
      chooseProjectDirectory,
      setProjectTitle,
      refreshSources,
      chooseFastaFiles,
      linkCandidates,
      unlinkSource,
      setSourceLocked,
      reindexSource,
      relinkSource,
    }),
    [
      state,
      activeDraft,
      saveActiveDraft,
      addByQuery,
      removeByQuery,
      setDraftLocked,
      deleteDraft,
      scopeSourceIds,
      runGate,
      runDiagnosis,
      stopDiagnosis,
      continuationCurrent,
      refineGate,
      refineDiagnosis,
      stopRefinement,
      refinementCurrent,
      sourceViews,
      openProject,
      createProject,
      chooseProjectDirectory,
      setProjectTitle,
      refreshSources,
      chooseFastaFiles,
      linkCandidates,
      unlinkSource,
      setSourceLocked,
      reindexSource,
      relinkSource,
    ],
  );

  return <ProjectContext.Provider value={value}>{children}</ProjectContext.Provider>;
}

/** Show just the file name; the full path goes in a title attribute. */
export function fileName(filePath: string): string {
  const parts = filePath.split(/[\\/]/);
  return parts[parts.length - 1] || filePath;
}

export function useProject(): ProjectContextValue {
  const context = useContext(ProjectContext);
  if (!context) throw new Error('useProject must be used inside <ProjectProvider>.');
  return context;
}
