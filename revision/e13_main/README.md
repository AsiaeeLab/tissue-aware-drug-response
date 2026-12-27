# E13 complete-case nested cross-validation

Six primary models share the E8 samples and folds. The output order is `dsen`, `en`, `en_ti`, `rf`, `tglasso`, `tmean`, `dsen_p05se`, `dsen_argmin`. The last two columns apply sensitivity rules to the same finite DSEN fit.

## Entry points

Run from this directory on Linux. The launcher sets all five numerical thread caps before R starts and puts temporary files, caches, logs and artifacts under `$DSEN_MAIN_DIR` (default `results/revision/e13_main/`). It uses the R library configured by the local environment. Dependencies include glmnet, Matrix, caret, ranger, rjson, filelock, digest and Python 3.

~~~bash
./e13.sh --test
~~~

The test launcher pins itself and its descendants to at most two available CPUs. It recomputes a single real outer fold in memory. The crash test uses disposable synthetic data under `tests/`. Only the test log and verified test fingerprint persist. Testing leaves the production manifest and checkpoint namespace untouched.

The following are separate production entry points. The smoke set comprises Ponatinib, Dabrafenib, Masitinib and AZD6482. The full run reuses any validated smoke folds.

~~~bash
slot --cores 4 --label 'E13 smoke' -- ./e13.sh --smoke --workers 4
slot --cores 24 --label 'E13 complete cases' -- ./e13.sh --all --workers 24
./e13.sh --smoke --report-only
./e13.sh --all --report-only
~~~

The default is one drug worker. For more than two workers, SLOT_CORES must match the requested count. Report-only mode validates the complete set of requested checkpoints and fails on missing folds.

## Cohort and training splits

The four files in `lib/` and the durability helper match E12 byte for byte. Each attempt verifies these copies, reconstructs all 224 drug cohorts from Sanger and the CCLE complete-case indicator, retains tissues with at least 25 lines, and checks the ordered IDs, tissue labels, outcomes and five outer assignments against E8. It regenerates each of the 1,120 named inner partitions using the original row order and seed 1000 plus the outer fold. All five inner labels per partition must match E8. The six E8 and four E11 reference predictions are also checked when reports are built.

The raw-data audit verifies 44,039 binary mutation columns, including their suffixes and values. MUT_Expr and MUT_CN are continuous. Each screen converts input to numeric, replaces missing values with zero and requires at least ceiling(0.05 times the training size) observations of each allele in binary columns. The copied preprocessor requires variance above 0.01 and absolute correlation above 0.1, then drops exact duplicates. Every retained column uses the pooled training mean and population SD for training and held-out rows. EN, EN with tissue intercepts and DSEN share the five inner screens and the outer screen. RF and the TG-LASSO refit reuse the outer screen. TG-LASSO also fits one independent screen for each tissue it holds out during tuning.

The reusable `screen_split(X_tr, y_tr, X_te)` function takes matrices with named columns. It returns `x` and `xt` in training feature order, the zero-imputed retained training matrix `raw`, and the named `mu` and `sd` vectors. The row-index wrapper checks the cell-line order and attaches held-out outcomes only after transformation.

## Estimation and selection

All glmnet fits have an intercept and disable internal feature standardization. Each design, split, alpha and penalty vector has its own entry lambda. On the public glmnet scale it is the largest absolute column inner product with the null residual, divided by training size, alpha and that column's normalized penalty. Only positive penalties compete for the maximum. The normalization divides by the mean over **all** columns, including unpenalized dummies. Each tuning path has 100 log-spaced fractions from 1 to 0.01. Explicit path columns must match in length and value within relative tolerance 1e-12. Any solver error or truncated path aborts the fold.

| Model | Training and tuning |
| --- | --- |
| en | Use the global-mean residual. Minimize mean inner-fold MSE over 12 alphas and 100 fractions. |
| en_ti | Append raw indicator columns for all training tissues except the first observed one. Their penalty is zero. Subtract the training tissue means from the outcome when computing entry scores. Tune independently on the same inner folds. |
| dsen | Retain shared columns with unit penalty. Add one tissue block per training tissue, using pooled z-scores inside that tissue and zeros elsewhere. Require positive block variance and, for mutations, at least three carriers and three noncarriers in the tissue. Ineligible slots stay zero in both matrices with unit penalty. Eligible deviations have penalty tau times the square root of the tissue's training fraction. |
| rf | Append all raw tissue indicators. Minimize OOB MSE with 500 trees, one thread, seed 2000 plus fold, node sizes 5 and 10 and distinct floored mtry values from the square root, tenth and third of the augmented width, bounded below by one. Predict with the winning forest. |
| tglasso | For each tissue, exclude it from the outer training data, fit a LASSO path and minimize MSE on the excluded tissue. Refit on every outer training row using the sorted union of the outer LASSO path and the selected absolute penalties. Cap each at the outer maximum and preserve values below the base path. Use the exact fitted column for each test tissue. |
| tmean | Map each held-out tissue to its outer-training response mean. |

The alpha grid is 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90 and 1.00. DSEN crosses it with tau values 1, sqrt(2), 2, 2 sqrt(2) and 4. Ties favor the first tau, then alpha, then fraction index. Outer refits follow the warm-start path through the winning fraction on the new training scale.

For each inner fold, subtract the finite DSEN winner's loss from the EN winner's loss. Compute the sample SD of those five differences divided by sqrt(5). Select finite DSEN only if the mean difference strictly exceeds 1, 0.5 or 0 times this SE for the primary, half-SE and argmin outputs, respectively. Otherwise the complete fitted EN record is reused with infinite tau. The finite candidate remains available even if all three rules select EN.

### Numerical check for tissue intercepts

The exact projected entry threshold determines every production `en_ti` path. Test 2 compares it with the unmodified automatic glmnet path on two real tissues for three alphas, and with a tightly converged automatic path on all eight tissues. With several correlated dummies, glmnet 5.0's default coordinate-descent tolerance can stop before the null tissue means converge. On AZD6482 outer fold 3, inner fold 1 at alpha 0.5, the exact entry was 0.045791293617119 and the default automatic path gave 0.045795574496386. The eight-tissue reference check therefore uses `control=list(thresh=1e-28)` on a short automatic path near entry. This setting is limited to the reference check. Production uses explicit lambdas and the E12 fit controls.

## Recovery and artifact layout

A run fingerprint binds source hashes, configuration, clean inputs, E8 folds, E8 and E11 references, E8 annotations, R and package versions, RNG, collation and BLAS. The first production attempt publishes `fingerprint.rds`. Each drug has a kernel lock and one file at `checkpoints/cc/<UTF-8 hex drug name>.rds`. After every fold the worker writes the completed prefix to a temporary file in that directory, fsyncs the file, renames it while holding the lock and fsyncs the directory. Reissue the same command to resume. Mismatched fingerprints, damaged checksums and invalid folds stop processing.

A checkpoint contains `header`, `status`, `folds` and `checksum`. For outer fold k, inspect `folds[[k]]` as follows.

| Field | Contents |
| --- | --- |
| pred, fold_mse, test_ids | The eight ordered prediction columns, fold MSEs and held-out IDs. |
| best, decisions, finite | Mean inner grids, winning settings and five losses, paired differences and decisions, and the single finite candidate. |
| fits | The selected records under the eight canonical names. Linear models store intercepts and sparse feature/coef pairs on the training z-score scale. Shared effects use shared, tissue deviations use deviations by tissue, and en_ti stores reference and dummies. A fallback has no deviations. |
| fits$tglasso | Combined fitted path and by_tissue records including validation losses, original and used penalties, fraction, refit intercept and coefficients. |
| fits$rf, fits$tmean | RF OOB grid, selection, seed and forest checksum, plus the tissue means in the tmean record. |
| mu, sd, eligible, mutations_dropped | Outer scaler, ordered features, local support mask and mutation filtering count. |
| timing, stage_peak_rss_kib, peak_rss_kib | Elapsed seconds, process RSS sampled at stage boundaries and every 20 ms, and the kernel worker high-water mark. Short peaks between samples can be missed. |

Shared screening and design time is separate. The dsen stage includes finite tuning and refitting. Sensitivity timings cover only the extra rule selection. TG-LASSO time includes its tissue-specific screens.

For example, after a production run, inspect AZD6482 fold 3 from this directory in R.

~~~r
code_dir <- getwd()
source("init.R")
z <- readRDS(drug_path(bulk, "AZD6482"))
f <- z$folds[[3L]]
f$fold_mse
f$decisions
f$fits$dsen$shared
f$finite$deviations[["SKIN"]]
f$fits$tglasso$by_tissue[["SKIN"]]$coefficients
~~~

## CSV reports

Prefixes are `smoke` and `e13`. All reports use the same held-out predictions. The three subgroups are all, solid_only and hematopoietic_only, using the E8 hematopoietic label HAEMATOPOIETIC_AND_LYMPHOID_TISSUE. Empty groups have missing scores. Outer MSE weights each nonempty fold equally and pooled MSE weights cells equally. Summary means weight evaluable drugs equally. Positive percentage gains favor E13 relative to the named reference. Zero reference MSE gives a missing percentage.

| Suffix | Contents |
| --- | --- |
| per_drug.csv, summary.csv | Scores and gains against matched EN by subgroup, with counts and aggregate wins. |
| per_drug_tissue.csv, tissue_summary.csv | The same scores by observed tissue, covering eight tissues across the inventory. |
| fold_diagnostics.csv | Per drug, fold, subgroup and output, with fold loss, effective hyperparameters, candidate diagnostics, five paired losses, selections and resources. Training diagnostics repeat across subgroups. p_screen is the common screen width and p_genomic is zero for tmean. |
| biomarker_summary.csv | Per drug, fold, subgroup and coefficient-bearing output, with nonzero counts, unique features and genes, targets retained by screening, recovered targets and recall. |
| vs_legacy_e8_e11.csv | Matched comparisons of each E13 output with all ten archived references, keyed by drug and subgroup. |
| predictions.csv, tglasso_tuning.csv | Ordered cell-level predictions and tissue-specific TG-LASSO tuning and refit details. |

Biomarker reporting uses the E8 e4_moa feature_gene_map.csv and drug_annotations.csv. Shared coefficients count once per subgroup. Tissue-specific coefficients count only for tissues present in that subgroup. A curated target is recovered if a nonzero genomic coefficient maps to it in any applicable block. Recall uses all curated targets in the E8 annotation as denominator and is missing when none are available. The report excludes intercepts and tissue indicators.

## Verification

1. Reconstruct the 224 cohorts and inner partitions, verify mutations, then exercise threshold boundaries, missing values and exact duplicates.
2. Check entry thresholds, local support, forced zeros and the combined TG-LASSO path endpoints.
3. Recompute AZD6482 fold 3 with the full production grid and compare the four matched outputs, candidate coefficients, losses and selections to the audited E12 checkpoint. Replay the sparse linear fits.
4. Scramble outer-test predictors and outcomes on a synthetic fold. Compare serialized training screens, inner losses, selected forest, coefficients and choices. Exercise strict paired-rule ties and fallback.
5. Kill a locked worker after two commits on the synthetic fixture, restart in a new process and compare all five folds with an uninterrupted run. Reject corrupt and mismatched checkpoints and round-trip every CSV. The recovery fixture reduces alpha, tau and fraction grids while retaining five folds and 500 trees.
