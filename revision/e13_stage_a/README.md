# E13 Stage A

Run from this directory using `stage_a.sh`. It sets the locale, the R library,
single-thread limits and temporary directory before starting R. All output is
under `$DSEN_STAGE_A_DIR` (default `results/revision/e13_stage_a/`).
The R files are sourced modules. The launcher is the only entry point.

## Verification

- `./stage_a.sh --test` verifies all 15 audited screens, replays a real draw
  with direct glmnet calls and checks both output branches. A small two-tissue
  fixture kills a child with SIGKILL after draw 21, resumes the saved 20-draw
  prefix and compares it with 23 uninterrupted refits. Only elapsed times
  are excluded from the comparison. Test files are under `tests/`.
- `./stage_a.sh --smoke --workers 2` uses ZG-10, Nutlin-3a (-) and Serdemetan
  with the full five-fold search, ten paired refits each, 100 permutations
  and both E4 analyses. Results are under `smoke/`. The affinity cap of two
  CPUs applies to the entire process tree of both verification modes.

## Production interface

The four steps run in order. Each requires an explicit `--step` argument.
The first two distribute drugs across up to 24 workers. Biology and figures
are sequential. There is no implicit production run.

```sh
./stage_a.sh --step tuning --workers 24
./stage_a.sh --step bootstrap --workers 24
./stage_a.sh --step biology
./stage_a.sh --step figures
```

Each invocation verifies the source and data manifest, including the original
fold inventory and audited checkpoint hashes. The shared library files and
durability helper must match E13 byte for byte. Stage A loads the complete
442-line reference to verify cohort membership even for smoke and tests.
Only the selected drugs are fit. Rerunning an interrupted step reuses valid
checkpoints. Changed model code or inputs and damaged checkpoints fail closed.
The bootstrap manifest additionally binds the tuning files, draw count, seed
convention and bootstrap code. E4 and figure edits do not invalidate model fits.

## Outputs and interpretation

- `final_tuning/final_hparams_cc.csv` contains single-level tuning losses.
  L_DSEN and the paired differences always use the finite candidate. Primary
  DSEN takes the EN parameters and infinite tau on fallback. The RDS under
  `checkpoints/tuning/` retains both grids and full-cohort sparse refits.
- Draw b uses seed 13000000 + 1000 times the one-based position of the drug
  in the E8 inventory + b. Within each tissue the sampled row indices replace
  the original positions. Both fits receive the same screened draw. The
  finite candidate is always fit, even for primary EN fallbacks. Audit fields
  lambda_dsen, nz_shared, and nz_tissue describe that finite fit.
- `checkpoints/bootstrap/` stores sparse replicate records, including the
  standardized coefficient and its slope and offset on the original feature
  scale. A per-drug lock covers restoration, fitting and publication. Every
  20 draws and at the end the completed prefix is checksummed, fsynced and
  atomically renamed. Aggregation always sums in draw order.
- `bootstrap/` contains two all_results archives, the per-draw audit and
  per-drug summary. The primary archive copies the selected branch exactly.
  The finite archive exposes the candidate through the same dsen_bootstrap
  field. Counts and means follow the 86,546 original feature names, with
  Shared first and tissue deviations in first-occurrence order.
- `e4_primary/` and `e4_finite/` contain the six MoA scenarios, paired Hallmark
  tests, tissue-fixed nulls, exact level shifts and independent validations.
  MSigDB 2026.1.Hs is read locally with a pinned SHA-256. The pooled projection
  is saved separately for comparison. The exact contribution sums x times
  A_tissue plus C_tissue across the retained features of the relevant tissue.
  The shared block is removed separately for residual offsets. A zero tissue
  variance has no defined between-tissue fraction.
- `tables/` and `figures/` use inclusive cutoffs and the primary bootstrap.
  Predictions and performance come from the audited nested E13 CSVs. The
  tissue summary reference always covers the full audited cohort. A named
  case with an EN fallback is explicitly labeled when its finite candidate
  is displayed. Full feature identifiers are retained in the case table.
- The stage timing CSV reports elapsed time for that invocation. Resumed
  stages include time spent validating and publishing existing results.
  Per-drug tuning seconds and per-draw screening and fitting times remain
  available in the tuning and audit tables for estimating worker demand.

## Verification record

The three-drug check passed on two CPUs. The first invocation completed
tuning and bootstrap. A rare-event validation check then failed when the
empirical SD was zero across 100 permutations. The revised check uses the
finite-population variance of the weighted hits under random gene relabeling.
It retains the six-standard-error criterion and leaves all draws and p-values
unchanged. The resumed invocation revalidated all model checkpoints, reran
both E4 branches and produced the tables and figures. All three primary
models fell back to EN. The active branch was also tested independently.
For production the case study code emits an active-only companion when a
nominated drug falls back and three active examples are available.

The verification logs are in `tests/verification.log` and `smoke/logs/`.
The saved `smoke/timing_calibration.csv` combines the original tuning and
bootstrap measurements with the passing biology and figure measurements.
Its rows sum to 709.576 seconds across attempts, excluding initial setup.
The final invocation's own wall time is in `smoke/timings_smoke.csv`.
The worker-demand calculation in `smoke/worker_calibration.csv` extrapolates
mean elapsed time per drug and draw under ideal load balancing on 24 cores.
It excludes production I/O, aggregation, E4, tables and figures. No production
timing has been measured.
