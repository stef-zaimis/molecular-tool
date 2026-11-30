/**
 * Every tooltip string in the application, in one place.
 *
 * WHY CENTRAL: the final scientific wording has not been signed off. Keeping
 * the copy here means it can be reviewed and corrected in one pass, instead of
 * invented ad hoc inside components and then quietly diverging.
 *
 * STATUS KEY
 *   FROM DESIGN — reproduced verbatim from the reference mockups.
 *   PROVISIONAL — written from the observed behaviour of the Python code
 *                 (REPO_MAP.md); factual about what the code does, but NOT
 *                 reviewed as user-facing scientific wording. Needs sign-off.
 *
 * Nothing here should assert a scientific claim that the code does not
 * implement. Where the implementation is surprising, the copy says so plainly
 * rather than describing the intent.
 */

export const HELP_TEXT = {
  /* ---- Analyses (project creation) ---- */

  /** PROVISIONAL. */
  molecularDiagnosis:
    'Molecular Diagnosis searches an aligned FASTA for diagnostic molecular characters: ' +
    'alignment positions, or combinations of positions, whose states are shared by the ' +
    'focal group and by no sequence outside it. It reports the combinations found, the ' +
    'sites involved, and a similarity comparison against the non-focal sequences.',

  /** PROVISIONAL. */
  sequencePunishmentTest:
    'The Sequence Punishment Test scores each sequence in the focal group for internal ' +
    'disagreement. It examines the focal group only, weighing base-state polymorphism, ' +
    'gap-heavy regions, and terminal versus internal gaps, and ranks sequences by the ' +
    'total score so that anomalous members can be reviewed.',

  /** FROM DESIGN — verbatim from docs/02-project-creation.png. */
  consensusSequenceGeneration:
    'A consensus sequence generator combines aligned sequences from a selected focal ' +
    'group into a single representative sequence. It identifies the most common bases at ' +
    'each position, uses IUPAC ambiguity codes where variation exists, optionally removes ' +
    'gap-heavy columns, and produces consensus FASTA files plus a report comparing unique ' +
    'sequence groups with the consensus.',

  /* ---- Molecular Diagnosis parameters ---- */

  /**
   * PROVISIONAL.
   * Frontend name `ignoreGaps` maps 1:1 onto the Python keyword
   * `include_gappy_consensus_dmc_sites` — same polarity, no inversion.
   */
  ignoreGaps:
    'When enabled, alignment columns where part of the focal group has a gap can still ' +
    'contribute a diagnostic character, and a column may qualify on gap differences ' +
    'alone. When disabled, any gap in the focal column disqualifies the site. Columns ' +
    'that are mostly gaps within the focal group are excluded either way.',

  /**
   * PROVISIONAL.
   * Frontend name `giveBenefitOfDoubtToAmbiguousBases` maps 1:1 onto
   * `include_ambiguous_dmc_bd`.
   */
  benefitOfDoubt:
    'When enabled, IUPAC ambiguity codes are treated as compatible with any base they ' +
    'could represent, so an ambiguous state does not by itself rule a site in or out. ' +
    'When disabled, a site is skipped if an ambiguity code appears anywhere in that ' +
    'column, including in non-focal sequences.',

  /**
   * PROVISIONAL — and the note about the search floor is load-bearing, not a
   * caveat. See REPO_MAP.md §4.4 and §10.1, and UI_NOTES Q6.
   */
  minCandidateSize:
    'The smallest combination size the search is allowed to stop at. Note that the ' +
    'search still begins at size 1 regardless of this value: raising it does not skip ' +
    'smaller combinations, it only prevents the search from finishing before this size ' +
    'is reached.',

  /** PROVISIONAL. */
  maxCandidateSize:
    'The largest combination size the search will test. The search stops at the first ' +
    'size that yields results at or above the minimum; if it reaches this limit without ' +
    'stopping, it can be continued from the next size up.',

  /* ---- Refinement (Stage 2) ---- */

  refineGap:
    'Searches every subset of this many unique diagnostic sites for the one whose ' +
    'worst-case (maximum) similarity to any comparison sequence is lowest. Every ' +
    'combination is evaluated; nothing is sampled. Uses the primary diagnosis as it is ' +
    'and writes its own report and workbook.',

  refineAverage:
    'Searches every subset of this many unique diagnostic sites for the one whose ' +
    'average similarity to the comparison sequences is lowest. Every combination is ' +
    'evaluated; nothing is sampled. When Gap uses the same number of sites, both are ' +
    'computed in one pass.',

  /**
   * Project-backed focal sets resolve a search to COMPLETE headers once, and
   * membership afterwards is exact. The colours describe where each exact
   * header is, not whether a substring matched.
   */
  focalString:
    'Type a search string and press Enter. In + mode every FASTA header containing it ' +
    'is added to the set as a complete header; in − mode every entry containing it is ' +
    'removed. The search string itself is never stored. Green means the entry is in the ' +
    'selected FASTA, orange means it is only in another one, red means it is in none.',

  sequenceCount:
    'How many distinct sequence headers this FASTA contained when it was last indexed.',

  alignmentLength:
    'The number of alignment columns, in base pairs. Every sequence in an aligned FASTA ' +
    'has the same length, and a file whose sequences differ in length cannot be analysed.',

  pis:
    'Parsimony-informative sites. Not computed in this build, so it is shown as a dash ' +
    'rather than as a number that has not been calculated.',

  fastaPool:
    'Which linked FASTA files this analysis reads. A single file is analysed on its own; ' +
    'All files combines every linked alignment in memory. Focal entries must be present ' +
    'inside whichever scope you choose.',

  comparisonSet:
    'Optional. Leave it blank and the focal set is compared against every non-focal ' +
    'specimen in the FASTA pool. List exact headers here and only those specimens are ' +
    'compared against. Every entry must be present in the FASTA pool, and a specimen ' +
    'cannot be in both the focal and the comparison set. Saved with the focal set.',
} as const;

export type HelpTextKey = keyof typeof HELP_TEXT;

/**
 * Copy shown when an action exists in the design but is not implemented yet.
 * Kept here so unfinished states read consistently instead of leaking
 * developer placeholders into the UI.
 */
export const UNFINISHED_TEXT = {
  loadFocalStrings:
    'Loading focal strings from a file is not available yet. There is no focal-set ' +
    'file format in this build.',
} as const;
