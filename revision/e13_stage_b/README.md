# E13 Stage B external validation

Run from this directory on Linux. All output goes under
`$DSEN_STAGE_B_DIR` (default `results/revision/e13_stage_b/`). Use the launcher
so R, BLAS and the child processes inherit the numerical thread caps, locale,
library path and temporary directory before loading any packages.

~~~bash
./stage_b.sh --test
./stage_b.sh --smoke --workers 2
~~~

Both commands restrict their descendants to at most two available CPUs outside
0 and 1. The tests check all frozen cohorts, use synthetic data for fitting and
interrupted writes, and replay historical E3b results. Smoke runs both directions
for Dabrafenib and Gemcitabine, with identical fitting grids to production.
Its four checkpoints and all reports live under `smoke/`.

Production has two separate steps. `--step fit --workers N` fits or resumes all
162 units. The default is one worker, the maximum is 24, and above two workers
the launcher requires a matching `SLOT_CORES`. `--step summarize` reads the
complete validated checkpoint set without fitting. Production uses the output
root directly. Neither step consumes smoke checkpoints.

## Inputs and cohorts

* Every invocation checks the seven E3a SHA-256 hashes and the E8 genesets
  SHA-256. The four files in `lib/`, `durable.py`, `model.R` and
  `comparators.R` are byte copies of E13 main. The configuration and clean
  input hashes must match the E13 main fingerprint.
* All 880 CCLE rows passing `cls` remain available. All 44,039 mutation columns
  are audited as binary with missing values allowed. MUT_Expr and MUT_CN
  are continuous. The eligibility filters require matched finite outcomes,
  at least 25 lines per training tissue and three retained training tissues.
* Forward fits use E8's ordered GDSC IDs and stored five-fold assignments.
  The loader independently verifies seed 42 and the complete-case reconstruction.
  Among 85 GDSC columns, 79 have CTRPv2 targets and 17 have gCSI targets.
  Eleven use the same fit for both. Reverse fits independently filter CTRPv2,
  sort by CCLE name and create five tissue-stratified folds with seed 42.
  QS11 and Docetaxel have fewer than three eligible tissues. The other 77
  columns are evaluated on their corresponding GDSC cohorts.
* An evaluation row is shared for an exact training CCLE name or a nonmissing
  RRID in the training set. Tissue scope uses the actual training tissues.
  The primary stratum is `independent_seen`. The nine populated strata must
  exactly reproduce E3b's finalized counts. The tests also check every training
  and evaluation identity, fold, outcome and partition.

## Fitting and recovery

Each CV split and each full fit uses E13's training-only screen, pooled
population SD and local mutation support. The three glmnet families share the
five screens. Each path uses its own projected or weighted entry lambda and 100
explicit log fractions. EN and EN with tissue indicators each search 12 alphas.
Finite DSEN crosses these with five values of tau. The first minimizer of mean
fold MSE wins. Each refit follows the warm-start path through its winning
fraction. The three strict paired rules use the same finite candidate and
reuse the entire EN fit on fallback.

The adapter calls the original design constructor with a training row per
tissue in its held-out argument. These auxiliary predictions are discarded.
External linear predictions use the stored sparse coefficients and training
scaler. Unseen tissues receive the DSEN shared block, zero EN tissue dummies
and zero RF indicators. The tissue mean falls back to the overall training
mean. TG-LASSO tunes with one fresh screen per excluded training tissue and
returns NA for unseen tissues. RF selects the first OOB minimum from six
500-tree configurations with seed 2001 and one thread.

The dynamic queue starts with the largest training cohorts. `logs/` records
worker PIDs, elapsed times and retained features at each fold. Each unit
holds a kernel lock and publishes one complete checkpoint via same-directory
temporary file, file fsync, atomic rename and directory fsync. Reissue the
same command to resume. A killed, unpublished unit is fit again. Completed
units are checked for exact cohort and fingerprint identity, MD5 and internal
consistency. A mismatch stops the run.

`checkpoints/{forward,reverse}/<UTF-8 drug hex>.rds` contains the ordered
training outcomes and folds in `unit`, evaluation metadata in `unit$validation`,
and the nine prediction columns in `fit$pred`. Test IDs combine dataset and
cell line. `fit` also contains selected coefficients, mean CV grids, fold losses,
paired decisions, scaler, eligibility mask, RF tuning, per-tissue TG-LASSO
paths, fit times and peak resident memory.

## Reading the reports

| File | Contents |
| --- | --- |
| summary_predictions.csv | Drug-level medians and defined counts by dataset, stratum, model and constant policy |
| per_drug_predictions.csv | Pooled Spearman and Pearson, unweighted mean within-tissue Spearman and denominator diagnostics |
| pairwise_tests.csv | Paired DSEN comparisons by column and canonical base compound |
| cohort_summary.csv | E3b-compatible counts of populated evaluation strata |
| selection_diagnostics.csv | One row per fit with tuning, fallback decisions, feature counts, timing and resource use |
| signature_reproducibility.csv | Shared and matched tissue comparisons for EN, selected DSEN and finite DSEN |
| permutation_summary.csv | Matched and permuted means, quantiles, defined counts, upper-tail probabilities and BH results |
| sensitivity_summary.csv and sensitivity_per_drug.csv | The same prediction metrics for half-SE, argmin and finite DSEN |

The primary correlation convention is `zero`. Constant predictions score zero
only with variable outcomes and at least three pooled observations or ten
within a tissue. `drop_na` excludes those undefined correlations. Each policy
recomputes the within-tissue mean. Empty strata remain explicit in the per-drug
tables. TG-LASSO is excluded from unseen comparisons. Wilcoxon tests use
finite pairs, two-sided signed ranks and p = 1 for all ties. BH adjustment
groups model comparisons within direction, dataset, stratum, metric and unit.
The tissue-mean reference is a separate family. Base-compound sensitivity
keeps the first sorted column after grouping replicate suffixes.

Signatures use the original measured gene universe and the RPPA mapping.
Tissue blocks are deviations. An EN fallback supplies the shared coefficients
and empty deviation blocks. Empty unions and constant enrichment profiles
are undefined. A gene sign requires agreement across its selected modalities.
Hallmark and Reactome use only the pinned 2026.1.Hs E8 cache. Profiles contain
one-sided hypergeometric negative log10 p-values for sets of 5–500 measured
genes. Permutations shuffle CTRPv2 labels among 68 canonical compounds,
restricted to the fixed matched-tissue subset for each deviation block.
The global stream uses seed 7. The tissue stream uses seed 42, preserving
E3b's gene-draw order before the additional tissue pathway tests.
There are 1,000 draws per estimable test, or 100 in smoke. Fewer than two
eligible compounds gives zero draws and an explicit status. Gene and pathway
tests have separate BH families. No network access is needed.

`reports.rds` records the fit fingerprint digest, summary source and CSV
checksums, seeds, cache version and elapsed summary time. Summary changes can
be rerun without invalidating fitted models.
