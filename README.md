# Piperacillin-tazobactam versus meropenem and acute kidney injury: causal machine learning in MIMIC-IV and external validation in eICU-CRD

This repository contains the analysis code of a **target trial emulation** comparing the initiation of **piperacillin-tazobactam (PTZ)** with **meropenem** on the risk of **acute kidney injury (AKI) by day 7** in hospitalized adults starting empirical anti-pseudomonal therapy.

1. **Development (MIMIC-IV).** Causal machine-learning pipeline: doubly robust average treatment effect (DR ATE), selection of an individualized-treatment-effect (ITE) model, heterogeneity metrics, robustness and sensitivity analyses.
2. **External validation (eICU-CRD).** Transport of the average effect and of the heterogeneity predicted by a frozen MIMIC-IV model, following a statistical analysis plan (SAP) written and committed before the eICU outcomes were extracted, with outcomes kept blinded until the analysis plan was fixed. The SAP was registered on OSF after the analyses had been performed, so the validation is not pre-registered (see [`docs/SAP_eICU_note_post_unblinding.md`](docs/SAP_eICU_note_post_unblinding.md)).
3. **Post hoc analyses (not in the SAP).** Power of the external validation rule (plasmode simulation in eICU), transport of the average effect from MIMIC-IV to eICU, and frequency of creatinine testing by arm.

> **No data, outputs or trained models are included in this repository.** Everything is regenerated locally from your own credentialed PhysioNet access (see [Data access](#data-access--not-included-in-this-repository)).

---

## Study overview

```mermaid
flowchart TD
  A["MIMIC-IV 3.1 + MIMIC-IV-ED 2.2<br/>run_upstream.R: extraction, new-user cohort"] --> B["Population B<br/>first documented PTZ or meropenem administration"]
  B --> C["70/30 split (seed 42), stratified by treatment and AKI"]
  C --> D["Derivation set: 5 ITE learners compared by 5-fold CV<br/>(aggregate rank: adjusted Qini, AUTOC, C-for-benefit)"]
  D --> E["Locked test set, read once (time-stamped log)<br/>primary DR ATE + heterogeneity metrics"]
  B --> F["Full population: 10 estimators, sensitivity analyses,<br/>vancomycin joint strategies, per-protocol (IPCW)"]
  B --> G["Transportable X-learner on harmonized covariates<br/>frozen + SHA-256 hashes"]
  G --> H["eICU-CRD 2.0, outcome-blinded<br/>population, covariates, predictions, positivity"]
  H --> I["Unblinding (logged once)<br/>ATE; validation of heterogeneity: AUTOC, Qini,<br/>calibration, GATES; pre-specified decision rule"]
  I --> J["Additional analyses (not in the SAP)<br/>generic ML, PATH, eGFR curves, policytree, pooled data, BCF"]
```

- Reference method paper: Fromage Y, et al. *Pharm Res* 2026. doi:[10.1007/s11095-026-04239-5](https://doi.org/10.1007/s11095-026-04239-5).
- Statistical analysis plan of the external validation (registered on OSF after the analyses; not a pre-registration): [doi:10.17605/OSF.IO/CE7KV](https://doi.org/10.17605/OSF.IO/CE7KV). The SAP and the note on the SAP analyses run after unblinding are in [`docs/`](docs/).

---

## Data access — not included in this repository

This repository contains **no data, no derived data, no outputs and no trained models**: the models are fitted on restricted-access data and are therefore regenerated locally.

| Database | Version | PhysioNet page |
|---|---|---|
| MIMIC-IV | 3.1 | <https://physionet.org/content/mimiciv/3.1/> |
| MIMIC-IV-ED | 2.2 | <https://physionet.org/content/mimic-iv-ed/2.2/> |
| eICU Collaborative Research Database (eICU-CRD) | 2.0 | <https://physionet.org/content/eicu-crd/2.0/> |

To use them you must:

1. be a **credentialed PhysioNet user** (including the required human-subjects research training, e.g. CITI "Data or Specimens Only Research");
2. **sign the data use agreement** of each database;
3. **download the files yourself** from PhysioNet (`.csv.gz` files, unchanged).

Never redistribute the data, or anything derived from individual-level data, including the outputs and models produced by this code.

---

## Expected local layout

The data can be stored anywhere; only their locations are configured.

```
<mimic_dir>/            MIMIC-IV 3.1
  hosp/                 admissions, patients, labevents, d_labitems, emar, emar_detail, pharmacy,
                        prescriptions, microbiologyevents, diagnoses_icd, procedures_icd, omr, transfers, ...
  icu/                  icustays, chartevents, inputevents, procedureevents, d_items, ...
<mimic_ed_dir>/         MIMIC-IV-ED 2.2
  ed/                   edstays, triage, vitalsign, ...
<eicu_dir>/             eICU-CRD 2.0
  patient.csv.gz, lab.csv.gz, medication.csv.gz, infusionDrug.csv.gz, ..., SHA256SUMS.txt
<output_dir>/           created by the code (keep it outside the repository; never publish it)
```

Download complete modules (`hosp/`, `icu/`, `ed/`, all eICU tables) with their original names. The eICU inventory step checks the files against PhysioNet's `SHA256SUMS.txt`.

**Configuration.** Copy the template and fill in the four paths:

```bash
cp config/paths_template.yml config/paths.yml   # config/paths.yml is ignored by git
```

```yaml
mimic_dir: "/path/to/physionet.org/files/mimiciv/3.1"
mimic_ed_dir: "/path/to/physionet.org/files/mimic-iv-ed/2.2"
eicu_dir: "/path/to/physionet.org/files/eicu-crd/2.0"
output_dir: "/path/to/local/output"
```

Each key can be replaced by an environment variable: `MIMIC_DIR`, `MIMIC_ED_DIR`, `EICU_DIR`, `OUTPUT_DIR`. All paths are resolved in [`R/paths.R`](R/paths.R). If a required path is missing or does not exist, the code stops with an explicit message. The code has no other way of reaching the data.

---

## Software

- **R 4.4.2.** Exact package versions are recorded in [`renv.lock`](renv.lock) (CRAN packages only):

  ```r
  install.packages("renv")
  renv::restore()
  ```

- **Key packages:** `grf`, `xgboost`, `SuperLearner`, `glmnet`, `ranger`, `DoubleML` (with `mlr3`, `mlr3learners`), `tmle`, `dbarts`, `bcf`, `policytree`, `metafor`, `mice`, `EValue`, `sandwich`, `survey`, `duckdb`, `arrow`, `data.table`, `ggplot2`, `rmarkdown`, `testthat`. Covariate balance and generic machine-learning inference are implemented in the project code; neither the `cobalt` nor the `GenericML` package is used for the main results.
- **Optional:**
  - Google Chrome (`CHROME_PATH`) and `pdfinfo` (poppler), to count the pages of the main reports in the QA. The check is skipped if they are absent.
  - `tiffinfo` (libtiff), for the QA of the article figures (`FA_STEP=qa`); the Arial font for the article figures.
  - Internet access, to verify DOIs (Crossref, doi.org) and registry identifiers (ClinicalTrials.gov) for the bibliographies. No data are sent: only reference identifiers.
- **Indicative resources:**
  - These figures come from the original runs on an 11-core machine with 36 GB of RAM.
  - Run times:
    - upstream extraction: about 1–1.5 h;
    - each MIMIC-IV v4 phase: a few minutes to about 1 h;
    - v4.1 phase A (vancomycin, bootstrap): about 70 min;
    - eICU phase 4 (B = 1,000): about 3 h;
    - eICU phase 6b: about 4 h.
  - In total, count on roughly a day of computation, plus about 1.5 days for the post hoc analyses (plasmode simulation).
  - At least 32 GB of RAM is recommended: DuckDB reads `chartevents` and `labevents` directly from the `.csv.gz` files.

---

## How to reproduce

Run everything from the repository root. Each driver runs **one phase at a time** and stops, writing QA tables (`qa_*.csv`, PASS/FAIL) that should be checked before the next phase.

### 1. Upstream extraction (MIMIC-IV, MIMIC-IV-ED)

```bash
Rscript run_upstream.R
```

This builds the intermediate files read by the v4 pipeline in `<output_dir>/upstream/`: creatinine measurements, documented antibiotic administrations, laboratory values and the cohort of anti-pseudomonal beta-lactam initiators with covariates and emergency-department vital signs. Steps whose file already exists are skipped.

### 2. Development in MIMIC-IV (v4, then v4.1 revisions)

```bash
for p in 0 1 2 3 4 5 6; do V4_PHASE=$p Rscript run_all_v4.R; done
for p in A B C D E F; do V41_PHASE=$p Rscript run_all_v4.1.R; done
```

Phase R of `run_all_v4.1.R` (the MIMIC-IV report) is run after step 4, because the report reads tables and figures produced there.

- **v4 phases:**
  - 0: population, covariates, split, positivity; no outcome by arm.
  - 1: tables.
  - 2: model selection in the derivation set, freezing of test predictions, single access to the test outcomes, full-population cross-fitting, 10 estimators.
  - 3: secondary outcomes.
  - 4: heterogeneity.
  - 5: sensitivity analyses.
  - 6: Figure 1, key numbers, DOI verification.
- **v4.1 phases:**
  - A: vancomycin co-initiation and joint strategies.
  - B: per-protocol effect by IPCW.
  - C: report corrections.
  - D: heterogeneity by tertile.
  - E: literature and microbiological context.
  - F: pre-registration statement.
  - R: **renders the MIMIC-IV report**.
- **Settings:** bootstrap sizes and cores can be set with `V41_BOOT_B` and `V41_CORES`.

### 3. External validation in eICU-CRD

```bash
for p in 0 1 2 3; do EICU_PHASE=$p Rscript run_eicu.R; done          # outcome-blinded
EICU_UNLOCK=1 EICU_PHASE=4 Rscript run_eicu.R                        # unblinding + primary analyses
EICU_PHASE=5 Rscript run_eicu.R                                      # additional analyses (not in the SAP)
EICU_PHASE=6 Rscript run_eicu.R                                      # sensitivity analyses
EICU_UNLOCK=1 EICU_PHASE=6b Rscript run_eicu.R                       # remaining SAP analyses
```

Phase 7 (report, `results_eicu.json`, final QA) is run after step 4.

- **Phase 2 builds the frozen model.**
  - It fits the transportable X-learner and the baseline-risk model on MIMIC-IV population B, with the harmonized covariates only.
  - It then writes them to `<output_dir>/models_frozen/` with their SHA-256 hashes (`SHA256SUMS.csv`).
  - Each later use verifies the hash before loading the model and logs it (`output_eicu/logs/model_freeze.log`).
  - The models are never published.
- **Outcome blinding (phases 0–3).**
  - Every eICU query goes through a guard (`eicu_query()` in `R/eicu/eicu_00_setup.R`) that refuses outcome columns and reads laboratory values only up to T0.
- **Unblinding (phase 4).**
  - It requires `EICU_UNLOCK=1`.
  - Before any outcome is read, it writes `output_eicu/logs/unblinding_log.txt`. The log records the time stamp, the OSF reference (`EICU_OSF`), the git commit of the SAP, the decision rule, an MD5 of the patient identifiers and the verified hashes of the frozen models.
  - A second unblinding is refused.
- **Settings:**
  - Bootstrap sizes, splits and cores: `EICU_B`, `EICU_B_HTE`, `EICU_B5`, `EICU_BPP`, `EICU_SPLITS`, `EICU_MI_M`, `EICU_CORES`.
  - `EICU_DRYRUN=1` (phase 4) writes to a separate dry-run folder.

### 4. Internal review responses, article figures, then the two main reports

```bash
EICU_UNLOCK=1 Rscript R/review_responses/ry_01_controls.R      # design matrices, missing data by arm, IPCW complete cases, look-back table
EICU_UNLOCK=1 Rscript R/review_responses/ry_02_no_lactate.R    # sensitivity: eICU nuisance models without lactate (not in the SAP)
Rscript R/review_responses/ry_03_report_inputs.R               # redrawn report figure and tables (no estimation)
FA_STEP=figures Rscript run_figures_article.R                  # article figures (TIFF 600 dpi, PDF, PNG) and the PNG read by the reports
FA_STEP=qa Rscript run_figures_article.R                       # figure QA
V41_PHASE=R Rscript run_all_v4.1.R                             # MIMIC-IV report
EICU_PHASE=7 Rscript run_eicu.R                                # eICU report, results_eicu.json, final QA
```

- Nothing in this step re-reads the MIMIC-IV test set: the article figures read saved objects only and check that the test-access log is unchanged.

### 5. Post hoc analyses (not in the SAP)

```bash
PH_STEP=hash_before Rscript run_posthoc.R                      # SHA-256 of the existing results and frozen models
EICU_UNLOCK=1 PH_STEP=check16 Rscript run_posthoc.R            # the wrapped pipeline reproduces the observed eICU metrics exactly
EICU_UNLOCK=1 PH_STEP=pilot Rscript run_posthoc.R              # 5 replicates per scenario, time estimate
EICU_UNLOCK=1 PH_STEP=transport Rscript run_posthoc.R          # transport of the ATE (Dahabreh et al. 2020), 200 bootstrap replicates
EICU_UNLOCK=1 PH_STEP=plasmode Rscript run_posthoc.R           # plasmode power simulation, 3 scenarios x 500 replicates (resumable)
EICU_UNLOCK=1 PH_STEP=creatinine Rscript run_posthoc.R         # creatinine testing frequency by arm
EICU_UNLOCK=1 PH_STEP=eicu_table4 Rscript run_posthoc.R        # re-renders the eICU report and checks that no number changed
EICU_UNLOCK=1 PH_STEP=report Rscript run_posthoc.R             # tables, figures, QA (hashes after), report posthoc_analyses.html
```

- The frozen model is never refitted, and no existing result is modified (SHA-256 before and after, in the QA).
- Outputs contain aggregates only; cells with fewer than 10 patients are masked.
- Settings: `PH_WORKERS` (parallel workers, default 10), `PH_REPS` (replicates per scenario, default 500), `PH_R` (RATE bootstrap replicates, default 1,000), `PH_B_TRANSPORT` (default 200).
- Computing time with 10 workers: about 3 h for the transport and about 35 h for the plasmode simulation.

### Reports

The two main reports are rendered by `V41_PHASE=R` and `EICU_PHASE=7`, from `report/ptz_vs_meropenem_AKI_causalML_v4.1.Rmd` and `report/eicu_external_validation_HTE.Rmd`; the post hoc report by `PH_STEP=report`, from `report/posthoc_analyses.Rmd`.

- Every number in the text comes from inline R code reading the local result tables. Each number is logged and recomputed by the QA.
- The bibliographies `report/references_v4.1.bib` and `report/references_eicu.bib` are regenerated (and ignored by git).

To render a report manually after the corresponding phases have run:

```r
rmarkdown::render("report/eicu_external_validation_HTE.Rmd", output_dir = file.path(Sys.getenv("OUTPUT_DIR"), "reports"),
                  knit_root_dir = getwd(), envir = new.env())
```

### Where outputs are written

```
<output_dir>/
  upstream/            intermediate MIMIC-IV files (run_upstream.R)
  output_v4/           v4: derived_data, tables, figures, results, logs
  output_v4.1/         v4.1 revisions
  models_frozen/       frozen MIMIC-IV models, schema, thresholds, SHA256SUMS.csv
  data_eicu/           eICU derived data (blinded covariates, locked outcomes, predictions)
  output_eicu/         eICU tables, figures, results (results_eicu.json), logs (unblinding, model use)
  output_figures_article/  article figures (TIFF, PDF, PNG), legends, figure QA
  output_posthoc/      post hoc analyses: tables, figures, QA, cache, plasmode replicates
  reports/             rendered HTML reports
```

### Tests without data

```bash
V31_ROOT=$PWD Rscript -e 'testthat::test_file("tests/test_kdigo_v31.R")'
```

These are unit tests of the strict KDIGO definition on hand-coded synthetic creatinine trajectories. Phase 0 of `run_all_v4.R` runs them automatically.

---

## Reproducibility notes

- **Seed:** 42 for the split, cross-fitting and bootstraps (`SEED_V4`, `SEED_EICU`).
- **Split:**
  - One 70/30 split of population B, stratified by treatment × AKI.
  - The test outcomes are read once, in primary mode, and the access is logged (`output_v4/logs/test_set_access.log`).
  - The v4.1 revisions never re-read the test set.
- **Frozen model:**
  - Created in eICU phase 2 from MIMIC-IV only, before any eICU prediction.
  - SHA-256 verified at every use and again in the final QA.
- **Blinding:** in eICU, outcomes are inaccessible to phases 0–3 (guarded queries, plus a QA that scans the phase 0–3 scripts). Unblinding is logged once.
- **Expected differences:** other database versions (MIMIC-IV ≠ 3.1, MIMIC-IV-ED ≠ 2.2, eICU-CRD ≠ 2.0), other package versions (use `renv::restore()`), other BLAS libraries or numbers of threads can change cohort sizes and, slightly, stochastic estimates (random forests, XGBoost, bootstraps).
- **DOI verification depends on Crossref:** without internet access, the DOI-verification steps fail but nothing else is affected.
- **History of the code:**
  - `R/upstream/` contains functions from earlier versions of the project (v1–v3.2), kept unchanged and reduced to the definitions that `run_upstream.R` reaches. Three of these files (`53_`, `55_`, `57_`) are also used by the v4 pipeline.
  - Code comments are partly in French and refer to internal planning documents (`docs/*_plan.md`) that are not part of this repository.

---

## Repository structure

| Path | Role |
|---|---|
| `run_upstream.R` | Step 1: upstream MIMIC-IV / MIMIC-IV-ED extraction |
| `run_all_v4.R` | Step 2a: MIMIC-IV development pipeline (phases 0–6) |
| `run_all_v4.1.R` | Step 2b: v4.1 revisions and MIMIC-IV report (phases A–F, R) |
| `run_eicu.R` | Step 3: eICU external validation and report (phases 0–7) |
| `R/review_responses/` | Step 4: controls and sensitivity analysis added on internal review |
| `run_figures_article.R`, `R/figures_article/` | Step 4: article figures |
| `run_posthoc.R`, `R/posthoc/` | Step 5: post hoc analyses (not in the SAP) |
| `R/paths.R` | Resolution of all local paths (config or environment variables) |
| `R/upstream/` | Extraction and cohort functions inherited from v1–v3.2 |
| `R/v4/` | MIMIC-IV functions: population, covariates, split, learners, HTE metrics, estimators, figures, report helpers |
| `R/v4.1/` | v4.1 functions: vancomycin, per-protocol IPCW, heterogeneity, literature, report |
| `R/eicu/` | eICU functions: blinding guard, inventory, population, frozen models, predictions, outcomes, analyses, report |
| `report/` | R Markdown reports, style sheet, base bibliography |
| `tests/` | Unit tests without data |
| `config/` | Path template (`paths_template.yml`) and drug/laboratory name patterns (`extraction_patterns.yml`) |
| `docs/` | SAP of the external validation and note on the SAP analyses run after unblinding |
| `renv.lock` | Package versions |

---

## Citation

If you use this code, please cite:

- Fromage Y, Codde C, Woillard JB. Piperacillin-tazobactam versus meropenem and acute kidney injury: causal machine-learning target trial emulation in MIMIC-IV with external validation in eICU-CRD. Manuscript in preparation. SAP: [doi:10.17605/OSF.IO/CE7KV](https://doi.org/10.17605/OSF.IO/CE7KV).
- Fromage Y, et al. *Pharm Res* 2026. doi:[10.1007/s11095-026-04239-5](https://doi.org/10.1007/s11095-026-04239-5) (method).
- The databases: MIMIC-IV (Johnson AEW, et al. *Sci Data* 2023), MIMIC-IV-ED, eICU-CRD (Pollard TJ, et al. *Sci Data* 2018), and PhysioNet (Goldberger AL, et al. *Circulation* 2000), as required by their data use agreements.

## License

Code released under the [MIT License](LICENSE) © 2026 Yeleen Fromage, Cyrielle Codde, Jean-Baptiste Woillard. The license covers the code only. The MIMIC-IV, MIMIC-IV-ED and eICU-CRD data are governed by their PhysioNet data use agreements.

## Contact

Please open an [issue](https://github.com/jbwoillard/piptazo_vs_penem_ETT_causal_ML/issues) on this repository.
