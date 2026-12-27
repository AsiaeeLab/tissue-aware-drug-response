# E13 Stage C — leave an entire tissue out

Stage C trains one model pair for each of 1,643 drug and tissue combinations.
One prediction per drug and line is required for each of six arms. The E5
comparison uses the exact 1,622 archived keys. The seven three-tissue drugs
contribute the other 21 holdouts.

## Entry points

Run from this directory on Linux. Use the shell launcher so that affinity,
numerical thread limits, locale, R library and temporary space are set before R
loads. Test and smoke processes and their descendants use CPUs 24 and 25 only.
The script refuses an inconsistent mask. The default is one worker.

~~~bash
./stage_c.sh --test
./stage_c.sh --smoke --workers 2
./stage_c.sh --smoke --report-only
~~~

The unit suite reconstructs the full cohort, checks all 8,215 inner splits,
compares the seven Dabrafenib splits with E5, and exercises QL-XII-61 with two
training tissues. Synthetic fits test the production grids, scaler, mutation
support, isolation, sparse replay, paired decisions and crash recovery. A
disposable fixture tests all five report schemas at production dimensions.
Test files live under the Stage C temporary directory. The smoke run uses the
entire feature matrix and full grids on three QL-XII-61 and seven Dabrafenib
holdouts. Its checkpoints and reports are isolated in `smoke/`.

The production entry points are separate. Schedule fitting only when the
allocated cores are available. More than two workers require a matching
`SLOT_CORES` and the maximum is 24. The production launcher inherits the
scheduler's CPU mask.

~~~bash
slot --cores 24 --label 'E13 Stage C' -- ./stage_c.sh --all --workers 24
./stage_c.sh --report-only
~~~

Run the same fit command again to resume. Reporting always validates the whole
requested inventory and refuses missing, unexpected or inconsistent checkpoints.
Report-only mode cannot initiate a fit. No arguments will print usage and exit
with an error.

## Data and scheduling

All output lives under `$DSEN_STAGE_C_DIR` (default `results/revision/e13_stage_c/`).
Dependencies are R with caret, glmnet, Matrix, rjson, digest and filelock, plus
Python 3. The local E13 path loader finds the clean inputs via the user's paths
JSON. Each run checks the seven copied files against E13 main, audits all 44,039
mutation features as binary with possible missing values, and reconstructs 224
complete-case cohorts with at least 25 lines per included tissue. The ordered
line IDs and tissues must agree with E8. There are 442 distinct lines, eight
tissues and 85,143 drug–line observations.

The inventory verifies the E5 key set and test sizes against both
`expected_holdouts.csv` and `e5_lto_results.csv`. The 11 MAPK/SKIN keys come
from `mapk_skin_inventory.csv`, including replicate columns. For scheduling,
each drug's average E13 time for DSEN, EN and shared screening is multiplied by
the E5 holdout time divided by that drug's mean E5 time. The multiplier is one
for drugs outside E5. Workers take the next most expensive unit as they become
free. Historical scores have no role in fitting or ordering.

## Estimation

The held-out tissue is removed before fold construction. Its index in sorted
tissue order determines the seed, 1000 plus the one-based index. Five
tissue-stratified caret folds share one E13 screen and design per split across
EN and DSEN. Each path evaluates 100 explicit fractions from 1 to 0.01, with
12 alphas for EN and the same 12 crossed with five finite tau values for DSEN.
All cutoffs, population scaling, local support masks, penalty factors,
lambda maxima and path checks come from the byte-identical E13 core.

Each candidate minimizes mean inner-fold MSE. The paired difference is EN loss
minus finite DSEN loss on each of the five matching folds. The primary rule
requires a mean difference strictly greater than one standard error. The two
sensitivity rules use half and zero standard errors. Every fallback reuses the
entire EN fit, including its intercept, predictions and sparse coefficients.

The outer screen uses all remaining tissues and their training statistics.
The E13 design builder requires a validation matrix with known tissues, so it
receives one training row per tissue as a placeholder for the outer refit.
Its placeholder predictions are discarded. The refits follow their winning
paths through the selected index. Unseen rows use the intercept and standardized
shared features only. The training-mean arm uses the pooled training outcome
mean. The fit API has no access to the held-out outcomes.

## Checkpoints and validation

A fingerprint binds the fit sources, configuration, mode, input checksums,
R and package versions, RNG, collation and BLAS. Report-only changes can be
applied to saved fits. Each unit has a kernel lock and a file at
`checkpoints/units/<UTF-8 hex drug>__<tissue>.rds`. The writer fsyncs a
temporary file in the destination directory, atomically renames it under the
lock, then fsyncs the directory. An interrupted temporary file is never read
as a checkpoint. A mismatched fingerprint, identity or MD5 fails closed.

The RDS stores the ordered train/test data and fold IDs under `unit`.
Under `fit`, inspect `pred`, `mse`, `best`, `decisions`, `fits`,
`shared_nonzero`, `const_pred`, `mu`, `sd`, `eligible`, `screen` and
`timing`. The outer screen uses inner-fold index zero. Finite DSEN retains
training deviations for audit. Reporting replays both candidates with dense
shared vectors to tolerance 1e-12, checks exact reuse of each selected record,
and proves complete, nonduplicated prediction coverage within each drug.

## CSV reports

| File | Contents |
| --- | --- |
| `lto_per_holdout.csv` | One row per key, six MSEs, percent gains over EN, rule selections, nonzero counts, constant flags, BRAF recovery, membership, screen size and elapsed seconds. The suffix `finite` denotes the always-finite DSEN candidate. |
| `lto_per_drug.csv` | One row per drug column. Each tissue gets equal weight. Filter `in_e5_1622` for the 217 E5 drugs. The gain is 100 times the difference of mean MSEs divided by mean EN MSE. |
| `lto_summary.csv` | Each group has one row per comparator against EN. The primary test is the `dsen` row for `drugs_224`. Other groups cover holdouts, E5, canonical compounds and each tissue. Smoke labels use actual sample sizes. |
| `lto_mechanism_stratified.csv` | For all holdouts and E5, primary fallback versus finite selection crossed with both informative, only DSEN constant, only EN constant or both constant. Includes margins and empty cells. |
| `lto_mapk_skin.csv` | One row per flagged SKIN holdout plus one summary. BRAF columns count any nonzero shared BRAF mutation feature per fit, with a separate screen flag. The summary sums these indicators. |

Strict wins, exact ties and losses compare unrounded MSEs. The non-tied win
rate is undefined when all pairs tie. The two-sided paired Wilcoxon signed-rank
test uses the MSE differences, the normal approximation and continuity
correction. All ties give p = 1. Holdout tests are descriptive because each drug
contributes multiple tissues. As in Stage B, the canonical analysis retains
the first sorted column for each base name after removing the `_repl_` suffix
and ID, giving 211 compounds.

Rates are fractions. Drug-level totals average each drug's holdout rates with
equal drug weight. Empty means zero nonzero shared coefficients. Constant
means prediction SD exactly zero, which can also occur with a nonempty
shared block. The E5 subset reports percentage-point differences from the
archived 493/1,622 (30.4%) figure for both diagnostics. The training-mean
baseline has no selection or shared-block diagnostic.

Each CSV is read back and checked before atomic publication. Per-unit wall
seconds cover matrix extraction through scoring. The launcher separately
reports pool and end-to-end wall time. Its 24-core estimate scales each
scheduling cost by the observed-to-expected ratio on the smoke set and
simulates the longest-first queue on 24 workers, including the last partially
occupied batch. A flat extrapolation of the ten-unit mean is also shown.
Both estimates assume the same throughput per active worker. The smoke set covers only two drugs
and cannot establish actual 24-core throughput.
