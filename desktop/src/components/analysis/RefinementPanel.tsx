import { useEffect, useState } from 'react';
import type {
  ProjectDiagnosisResult,
  RefinementObjectiveName,
  RefinementObjectiveResult,
  RefinementObjectiveSetting,
  RefinementSettings,
} from '../../backendContract';
import type { RefinementOutcome, RefinementRunState } from '../../app/state/projectState';
import { previousRefinement } from '../../app/state/projectState';
import type { RefineGate, RefinementWorkload } from '../../app/state/refinement';
import {
  OBJECTIVE_NAMES,
  binomial,
  describeSiteSubsetProgress,
  estimateRefinementWork,
  exactCount,
  formatCount,
  formatRoughDuration,
  objectiveLabel,
} from '../../app/state/refinement';
import { HELP_TEXT } from '../../copy/helpText';
import { Checkbox, NumberSpinner } from '../controls/Controls';
import { HelpButton } from '../controls/HelpButton';
import { describeProgress, fileName, formatElapsed, useElapsed } from './DiagnosisRunPanel';
import './DiagnosisRunPanel.css';

/** A site count field never clamps to n: an impossible k is shown as a problem, not changed. */
const SITE_COUNT_FIELD_MAX = 99;

const OBJECTIVE_HELP: Readonly<Record<RefinementObjectiveName, string>> = {
  gap: HELP_TEXT.refineGap,
  average: HELP_TEXT.refineAverage,
};

interface RefinementPanelProps {
  /** The primary result being refined. The panel exists only alongside one. */
  readonly primary: ProjectDiagnosisResult;
  readonly settings: RefinementSettings;
  readonly refinement: RefinementRunState;
  readonly gate: RefineGate;
  /** The primary result still belongs to the current inputs. */
  readonly inputsCurrent: boolean;
  /**
   * The size the primary DMC search can continue from, when that is on offer
   * for the current inputs; otherwise null. Only used to explain what to do
   * when the primary diagnosis found nothing to refine.
   */
  readonly continueFromSize: number | null;
  readonly onSettingChange: (
    objective: RefinementObjectiveName,
    patch: Partial<RefinementObjectiveSetting>,
  ) => void;
  readonly onRefine: () => void;
  readonly onStop: () => void;
  readonly onReveal: (filePath: string) => void;
}

function sameSettings(a: RefinementSettings, b: RefinementSettings): boolean {
  const same = (x: RefinementObjectiveSetting, y: RefinementObjectiveSetting) =>
    x.enabled === y.enabled && (!x.enabled || x.siteCount === y.siteCount);
  return same(a.gap, b.gap) && same(a.average, b.average);
}

function percent(value: number): string {
  return `${(value * 100).toFixed(2)}%`;
}

function formatSites(objective: RefinementObjectiveResult): string {
  return objective.sites.map((site) => `${site + 1}:${objective.states[String(site)]}`).join(', ');
}

function plural(count: number, word: string): string {
  return `${count.toLocaleString('en-US')} ${word}${count === 1 ? '' : 's'}`;
}

/**
 * One line under the objectives: what the search is scored against and, when
 * it can run, how many passes and roughly how long. A single pass's count is
 * already on its objective row, so only a multi-pass total is repeated here.
 */
function describeSearch(
  uniqueSites: number,
  comparisonCount: number,
  workload: RefinementWorkload | null,
): string {
  const scope = `${plural(uniqueSites, 'unique site')} · ${plural(comparisonCount, 'comparison sequence')}`;
  if (!workload) return scope;
  const passes =
    workload.traversals.length === 1
      ? 'one pass'
      : `${workload.traversals.length} passes, ${formatCount(workload.combinations)} combinations`;
  return `${scope} · ${passes} · ${formatRoughDuration(workload.roughSeconds)} (rough estimate)`;
}

/**
 * Stage 2 of Molecular Diagnosis: Gap and Average similarity refinement.
 *
 * Laid out as a configuration section in the screen's own idiom (a section
 * label beside rows of controls, like SELECT PARAMETERS), not as another
 * result box, so it can never be read as part of the primary diagnosis above.
 * Its own results, when there are any, are result boxes like the primary's.
 *
 * Shown only after a primary diagnosis has succeeded, and only ever started by
 * its own button. Its progress, failure, stop and results are its own, so the
 * primary result is never replaced or hidden by anything that happens here.
 */
export function RefinementPanel({
  primary,
  settings,
  refinement,
  gate,
  inputsCurrent,
  continueFromSize,
  onSettingChange,
  onRefine,
  onStop,
  onReveal,
}: RefinementPanelProps): JSX.Element {
  const running = refinement.status === 'running';
  const stopping = refinement.status === 'running' && refinement.stopping;
  const elapsed = useElapsed(running ? refinement.startedAt : null);
  const uniqueSites = primary.refinementInputs?.uniqueSiteCount ?? 0;
  const comparisonCount = primary.refinementInputs?.comparisonSequenceCount ?? 0;
  const available = Boolean(primary.primaryResultId && primary.refinementInputs);
  const nothingSelected = !settings.gap.enabled && !settings.average.enabled;
  const workload = estimateRefinementWork(settings, uniqueSites, comparisonCount);
  // The latest successful refinement, kept visible while a later one runs, or
  // after it failed or was stopped: those never touch its files.
  const previous = refinement.status === 'succeeded' ? null : previousRefinement(refinement);
  const shared =
    workload !== null && workload.traversals.length === 1 && workload.traversals[0].labels.length === 2;

  /*
   * A very long search is started in two steps: Refine, then Start. Nothing
   * is capped; the confirmation only makes sure the cost was seen. Any change
   * to the settings, or a run starting, withdraws a pending confirmation.
   */
  const [confirming, setConfirming] = useState(false);
  useEffect(() => setConfirming(false), [settings, running]);
  const needsConfirmation = Boolean(workload?.confirm);
  const requestRefine = () => {
    if (needsConfirmation && !confirming) {
      setConfirming(true);
      return;
    }
    setConfirming(false);
    onRefine();
  };

  /** The quiet line under an objective: its count, its shared pass, or its problem. */
  const objectiveNote = (name: RefinementObjectiveName) => {
    const setting = settings[name];
    const problem = gate.problems[name];
    if (!setting.enabled) return null;
    if (problem) {
      return (
        <p className="refine__note refine__note--problem" role="alert">
          {setting.siteCount > uniqueSites
            ? `${setting.siteCount} sites requested, but only ${uniqueSites} unique diagnostic ` +
              `site${uniqueSites === 1 ? '' : 's'} exist. Lower it to ${uniqueSites} or fewer, ` +
              `or turn ${OBJECTIVE_NAMES[name]} off.`
            : problem}
        </p>
      );
    }
    const label = objectiveLabel(name, setting.siteCount);
    if (shared && name === 'average') {
      return (
        <p className="refine__note">
          Same pass as {objectiveLabel('gap', settings.gap.siteCount)}: both are computed together.
        </p>
      );
    }
    const total = formatCount(binomial(uniqueSites, setting.siteCount));
    return (
      <p className="refine__note">
        {label} · C({uniqueSites}, {setting.siteCount}) = {total} combinations
      </p>
    );
  };

  const objectiveRow = (name: RefinementObjectiveName) => {
    const setting = settings[name];
    const label = OBJECTIVE_NAMES[name];
    return (
      <div className={`refine__objective${setting.enabled ? '' : ' is-off'}`} key={name}>
        <div className="refine__objective-name">
          <Checkbox
            label={label}
            checked={setting.enabled}
            disabled={running}
            onChange={(enabled) => onSettingChange(name, { enabled })}
          />
        </div>
        <div className="refine__objective-sites">
          <NumberSpinner
            ariaLabel={`${label} site count`}
            value={setting.siteCount}
            min={1}
            max={Math.max(SITE_COUNT_FIELD_MAX, uniqueSites)}
            disabled={running}
            onChange={(siteCount) => onSettingChange(name, { siteCount })}
          />
          <span className="refine__unit">sites</span>
          <HelpButton label={`About ${label} optimisation`} text={OBJECTIVE_HELP[name]} />
        </div>
        <div className="refine__objective-note">{objectiveNote(name)}</div>
      </div>
    );
  };

  /*
   * The live line. During the search it names the pass by its labels (the
   * objectives are already spelled out above) and counts against C(n, k)
   * computed exactly here, not the envelope's JSON number.
   */
  const describeRefinementProgress = (): string => {
    const progress = refinement.status === 'running' ? refinement.progress : null;
    if (progress?.stage === 'site_optimisation' && progress.detail) {
      const line = describeSiteSubsetProgress(progress.detail, progress.current, uniqueSites);
      if (line) return line;
    }
    return describeProgress(progress);
  };

  return (
    <section className="refine" aria-label="Refinement">
      <div className="refine__heading">
        <span className="refine__title">REFINEMENT</span>
        <span className="refine__subtitle">optional</span>
      </div>

      <div className="refine__body">
        {!available && (
          <p className="refine__unavailable" role="status">
            This result cannot be refined. Run Molecular Diagnosis again.
          </p>
        )}

        {available && uniqueSites === 0 && (
          <div className="refine__unavailable" role="status">
            <p>Unavailable: the primary diagnosis found no unique diagnostic sites to optimise.</p>
            {continueFromSize !== null ? (
              <p>
                Continue the primary DMC search above (from size {continueFromSize}) first;
                refinement can then use any sites it finds.
              </p>
            ) : (
              primary.canContinue && (
                <p>
                  The search stopped at its maximum candidate size. Raise the maximum and run
                  Molecular Diagnosis again to search further before refining.
                </p>
              )
            )}
          </div>
        )}

        {available && uniqueSites > 0 && (
          <>
            <div className="refine__objectives" role="group" aria-label="Refinement objectives">
              {objectiveRow('gap')}
              {objectiveRow('average')}
            </div>

            <p
              className={`refine__search${workload?.warn ? ' refine__search--long' : ''}`}
              aria-label="Refinement workload"
            >
              {workload?.warn && <span className="refine__long">Long search · </span>}
              {describeSearch(uniqueSites, comparisonCount, workload)}
            </p>

            {confirming && workload && !running && (
              <div className="refine__confirm" role="group" aria-label="Confirm long refinement">
                <p className="run-panel__detail">
                  This refinement will evaluate {formatCount(workload.combinations)} combinations,
                  which could take {formatRoughDuration(workload.roughSeconds)}. Every combination
                  is evaluated; you can stop it at any time. Start it?
                </p>
                <div className="run-panel__actions">
                  <button
                    type="button"
                    className="run-panel__run run-panel__run--small"
                    onClick={requestRefine}
                    disabled={!gate.canRefine}
                  >
                    Start refinement
                  </button>
                  <button
                    type="button"
                    className="run-panel__stop run-panel__stop--small"
                    onClick={() => setConfirming(false)}
                  >
                    Don&apos;t start
                  </button>
                </div>
              </div>
            )}

            <div className="run-panel__actions refine__actions">
              <button
                type="button"
                className="run-panel__run run-panel__run--small"
                onClick={requestRefine}
                disabled={!gate.canRefine || confirming}
                title={gate.reason ?? undefined}
              >
                {running ? 'Refining...' : nothingSelected ? 'Nothing to refine' : 'Refine diagnosis'}
              </button>

              {running && (
                <button
                  type="button"
                  className="run-panel__stop run-panel__stop--small"
                  onClick={onStop}
                  disabled={stopping}
                >
                  {stopping ? 'Stopping…' : 'Stop refinement'}
                </button>
              )}

              {running && (
                <span
                  className="run-panel__status run-panel__status--running refine__progress"
                  role="status"
                >
                  <span className="run-panel__progress-state">
                    {stopping ? 'Stopping' : 'Refining'}
                  </span>
                  <span className="run-panel__progress-stage">
                    {describeRefinementProgress()}
                  </span>
                  <span className="run-panel__progress-clock">{formatElapsed(elapsed)}</span>
                </span>
              )}

              {/* A per-objective problem is already shown under its objective. */}
              {!running &&
                gate.reason &&
                gate.reason !== gate.problems.gap &&
                gate.reason !== gate.problems.average && (
                  <span className="run-panel__status refine__reason">{gate.reason}</span>
                )}
            </div>

            {refinement.status === 'cancelled' && (
              <p className="refine__outcome" role="status">
                Refinement stopped. Nothing from it was kept.
              </p>
            )}

            {refinement.status === 'failed' && (
              <div className="refine__outcome refine__outcome--error" role="alert">
                <p>Refinement failed: {refinement.error.message}</p>
                {refinement.error.detail && <p>{refinement.error.detail}</p>}
                <p className="refine__outcome-note">The primary diagnosis is unaffected.</p>
              </div>
            )}

            {refinement.status === 'succeeded' && (
              <div className="run-panel__result refine__result" aria-label="Refinement results">
                <p className="run-panel__section-label">Refinement result</p>
                <OutcomeDetails
                  outcome={{ settings: refinement.settings, result: refinement.result }}
                  onReveal={onReveal}
                />
                {!inputsCurrent && (
                  <p className="run-panel__hint">
                    These results belong to the primary diagnosis above; the analysis inputs have
                    changed since.
                  </p>
                )}
                {inputsCurrent && !sameSettings(settings, refinement.settings) && (
                  <p className="run-panel__hint">
                    The settings above have changed. Refine again to apply them.
                  </p>
                )}
              </div>
            )}

            {previous && (
              <div
                className="run-panel__result refine__result refine__result--previous"
                aria-label="Previous refinement results"
              >
                <p className="run-panel__section-label">Previous refinement</p>
                <OutcomeDetails outcome={previous} onReveal={onReveal} />
                <p className="run-panel__hint">
                  {refinement.status === 'running'
                    ? 'Kept while the new refinement runs; it writes its own files.'
                    : 'Its files are unchanged.'}
                </p>
              </div>
            )}
          </>
        )}
      </div>
    </section>
  );
}

/** One refinement's per-objective results and its output files. */
function OutcomeDetails({
  outcome,
  onReveal,
}: {
  readonly outcome: RefinementOutcome;
  readonly onReveal: (filePath: string) => void;
}): JSX.Element {
  return (
    <>
      <ul className="refine__objective-results">
        {outcome.result.objectives.map((objective) => {
          const evaluated = exactCount(
            objective.combinationsEvaluatedExact,
            objective.combinationsEvaluated,
          );
          const total = exactCount(objective.combinationsTotalExact, objective.combinationsTotal);
          return (
            <li key={objective.label} className="run-panel__detail">
              <strong className="refine__label">{objective.label}</strong>{' '}
              {objective.objective === 'gap'
                ? `worst-case similarity ${percent(objective.score)} (gap ${percent(
                    objective.similarityGap ?? 1 - objective.score,
                  )})`
                : `average similarity ${percent(objective.score)}`}
              {' · sites '}
              {formatSites(objective)}
              {' · '}
              {evaluated === total
                ? `all ${formatCount(total)} combinations evaluated`
                : `${formatCount(evaluated)} of ${formatCount(total)} combinations evaluated`}
            </li>
          );
        })}
      </ul>
      <ul className="run-panel__outputs">
        {[outcome.result.outputs.reportTxt, outcome.result.outputs.workbookXlsx].map(
          (filePath) => (
            <li key={filePath}>
              <button
                type="button"
                className="run-panel__output"
                onClick={() => onReveal(filePath)}
                title={filePath}
              >
                {fileName(filePath)}
              </button>
            </li>
          ),
        )}
      </ul>
    </>
  );
}
