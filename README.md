# Tissue-Aware Drug Response Prediction (DSEN)

Code, compact result tables, and figure-generation scripts for:

**Strauch, J., Azinfar, L., Pua, H. H., Long, J. P., Coombes, K. R., and Asiaee, A. (2026).**
*Tissue-aware elastic net decomposition reveals shared and lineage-specific drug response biomarkers.*
Major revision for *Bioinformatics* (Oxford).

Companion leakage-audit study:

**Asiaee, A. et al. (2026).** *Widespread data leakage inflates performance estimates in cancer drug response prediction.* bioRxiv preprint doi: [10.64898/2026.02.05.704016](https://doi.org/10.64898/2026.02.05.704016).

## Overview

The **Data Shared Elastic Net (DSEN)** is a tissue-aware regularized regression model that decomposes each drug's genomic predictor into a pan-cancer shared coefficient block and size-calibrated lineage-specific deviation blocks (`w_t = τ · √(n_t / N)`), governed by an adaptive paired 1-SE selection rule that falls back to matched pooled elastic net (`τ = ∞`) when tissue deviations do not improve inner cross-validation loss by at least one paired standard error.

This repository contains the complete reproducible pipeline for the *Bioinformatics* revision (`revision/` and `results/revision/`), alongside the initial codebase (`methods/`, `experiments/`, `data/`, `results/`):

- **Nested 5-fold cross-validation (`revision/e13_main/`):** Leakage-free nested 5-fold CV comparing six matched models (DSEN, Elastic Net, Elastic Net + Tissue Intercepts, Random Forest, TG-LASSO, and Tissue Mean) across 224 complete-case GDSC drug profiles (442 CCLE cell lines, 8 lineages, 4 profiled molecular modalities: RNA-seq, copy number, RPPA, and somatic mutations).
- **Bootstrap stability & biological validation (`revision/e13_stage_a/`):** Paired 200-replicate tissue-stratified bootstrap stability selection, curated GDSC target recovery, own-tissue high-expression enrichment (`z > 1`), within-tissue slope vs. intercept variance decomposition, and same-target mechanism-of-action consistency.
- **Independent external validation (`revision/e13_stage_b/`):** Forward GDSC → CTRPv2 (79 profiles, 359 unseen lines), GDSC → gCSI (17 profiles, 155 unseen lines), and reverse CTRPv2 → GDSC (77 profiles, 388 unseen lines) validation with zero CCLE/RRID overlap, plus cross-cohort signature reproducibility across 68 shared GDSC/CTRPv2 compounds.
- **Leave-tissue-out transfer (`revision/e13_stage_c/`):** Training-only leave-tissue-out (LTO) evaluation across all 224 profiles (1,643 holdouts), including empty shared-block diagnostics and BRAF/MEK leave-skin-out holdouts.
- **Manuscript figures (`revision/e13_figures/`):** Reproducible Python script generating main Figures 1–4 and Supplementary Figures S1–S2 directly from the saved result tables.

## Summary of Main Results (224 Complete-Case GDSC Profiles)

- **Solid tumors vs. hematopoietic lines (nested 5-fold CV):** Across all seven solid-tumor lineages (65,600 observations, 77% of data), primary DSEN outperforms TG-LASSO (+3.49% mean MSE reduction, *p* = 5.7 × 10<sup>−24</sup>) and tissue-intercept elastic net (+1.65%, *p* = 7.8 × 10<sup>−8</sup>), while showing no statistically significant difference from matched pooled elastic net (+0.48%, *p* = 0.576) or random forest (*p* = 0.214). Heterogeneous hematopoietic/lymphoid lines (19,543 observations, nearly twice solid response variance) drive a small −0.51% pooled gap vs. elastic net.
- **Independent external validation (CTRPv2 and gCSI):** On independent unseen lines from training tissues, DSEN exceeds random forest in median pooled Spearman ρ across all three cohorts (GDSC → CTRPv2: 0.357 vs. 0.313; GDSC → gCSI: 0.237 vs. 0.166; reverse CTRPv2 → GDSC: 0.279 vs. 0.251, BH-adjusted *q* = 0.015), beats TG-LASSO in every cohort (CTRPv2 *q* = 0.0008), beats EN+TI on unseen CTRPv2 tissues (*q* = 0.00015), and shows no BH-significant difference from matched elastic net.
- **Leave-tissue-out generalization:** Primary DSEN matches elastic net (*p* = 0.089) while reducing empty shared-block collapse 6.6-fold relative to an earlier inverse-quarter-power tissue penalty (from 30.4% to 4.62% on the 1,622-holdout ≥5-tissue subset).
- **Sparsity and lineage-resolved biology (*B* = 200 bootstrap):** Among the 72 active primary-DSEN profiles, 50%-stable shared blocks are 3.6-fold sparser than matched elastic net (median 7.0 vs. 25.5 features). Tissue-deviation genes show a 7.17-fold odds-ratio enrichment for high own-tissue expression (*z* > 1, Mantel–Haenszel *p* = 0.001) across all eight lineages, retain 69.8%–79.3% median within-profile slope variance beyond constant tissue intercepts, and reproduce across independent GDSC and CTRPv2 fits (4.4-fold gene Jaccard enrichment over permutation null, *q* = 0.0032; hematopoietic block *q* = 0.021).

## Repository Structure

```text
revision/                  # Bioinformatics revision pipeline (224 complete-case profiles)
  e13_main/                # Nested 5-fold CV (6 matched models, paired 1-SE DSEN)
  e13_stage_a/             # Full-cohort tuning, B=200 bootstrap, specificity & MoA tests
  e13_stage_b/             # Independent external validation (CTRPv2, gCSI, reverse GDSC)
  e13_stage_c/             # Leave-tissue-out (LTO) validation (1,643 holdouts)
  e13_figures/             # Manuscript figure generation (Figures 1-4, S1-S2)
results/revision/          # Compact summary CSVs and final vector figure PDFs
  e13_main/                # Nested CV summary, per-drug, per-tissue, biomarker tables
  e13_stage_a/             # Sparsity, stability, specificity, variance, MoA tables
  e13_stage_b/             # External validation prediction & reproducibility tables
  e13_stage_c/             # LTO summary, per-drug, per-holdout, MAPK tables
  figures/                 # Final publication PDFs (fig1-fig4, figS1-figS2)
data/                      # Curated drug target and gene/RPPA mapping tables
methods/                   # Shared R utilities and earlier pipeline scripts
experiments/               # Earlier R Markdown analysis notebooks
```

## Public Data Sources

Raw molecular profiles and drug-sensitivity screens are publicly available from their original portals:

- **CCLE / DepMap (19Q3):** https://depmap.org
- **GDSC (v17 fitted dose-response):** https://www.cancerrxgene.org
- **CTRPv2:** https://portals.broadinstitute.org/ctrp.v2.1/
- **gCSI (PharmacoGx):** https://orcestra.ca

Configure local raw/clean data paths via `~/Paths/drugresponseprediction.json`:

```json
{
  "paths": {
    "raw": "/path/to/raw/data",
    "clean": "/path/to/clean/data",
    "scratch": "/path/to/scratch"
  }
}
```

## Reproducing the Revision Pipeline

### Software Requirements
- **R (≥ 4.2):** `glmnet`, `Matrix`, `caret`, `ranger`, `rjson`, `filelock`, `digest`, `data.table`
- **Python (≥ 3.10):** `numpy`, `pandas`, `matplotlib`, `scipy`

### Execution Order

```bash
# 1. Nested 5-fold CV across 224 complete-case profiles (6 matched models)
cd revision/e13_main && ./e13.sh

# 2. Full-cohort tuning, B=200 paired bootstrap, specificity & MoA analysis
cd ../e13_stage_a && ./stage_a.sh

# 3. External validation in CTRPv2, gCSI, and reverse CTRPv2 -> GDSC
cd ../e13_stage_b && ./stage_b.sh

# 4. Leave-tissue-out validation (1,643 holdouts)
cd ../e13_stage_c && ./stage_c.sh

# 5. Regenerate manuscript figures from saved result tables
cd ../e13_figures && DSEN_REVISION_DIR=../../results/revision python3 generate_manuscript_figures.py
```

Each stage supports configurable output locations via `DSEN_OUT_DIR` / `DSEN_MAIN_DIR` / `DSEN_STAGE_A_DIR` / `DSEN_STAGE_B_DIR` / `DSEN_STAGE_C_DIR` and includes unit tests (`test_e13.R`, `tests.R`).

## Contact

Amir Asiaee — Department of Biostatistics, Vanderbilt University Medical Center (`amir.asiaeetaheri@vumc.org`).

## License

MIT License (see `LICENSE`).
