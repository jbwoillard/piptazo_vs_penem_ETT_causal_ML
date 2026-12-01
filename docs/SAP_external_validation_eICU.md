---
title: "Statistical analysis plan — External validation in eICU of a causal machine-learning analysis of piperacillin-tazobactam versus meropenem and acute kidney injury"
subtitle: "Draft for registration on OSF Registries before any extraction of eICU outcomes"
date: "v0.1, 2026-11-26; amendment v0.2, 2026-11-27 (before any outcome access)"
---

# 0. Status and integrity statement

- **Status.** Draft for review by the investigators, to be registered on OSF Registries **before any outcome (creatinine after time zero, kidney replacement therapy, death) is extracted from eICU**. Items marked **[TO VERIFY IN eICU]** depend on the structure or content of eICU and must be resolved, without looking at outcomes, before registration; resolutions are recorded as dated amendments.
- **What is and is not pre-registered.** The development analyses in MIMIC-IV are already completed and are **not** presented as a priori. They applied, without modification, a causal machine-learning pipeline published previously (Fromage et al., Pharm Res 2026, doi:10.1007/s11095-026-04239-5); in MIMIC-IV, the heterogeneity interpretation rule was fixed before the locked test set was read (time-stamped log). This plan pre-specifies only the external validation (eICU) and, as a secondary analysis, a pooled multi-database analysis.
- **Frozen artefacts.** Before registration, the transported model, its design matrix specification and the tertile thresholds are saved, and their MD5 checksums are written in the registration (section 5).

# 1. Question

1. **Transportability of the average effect.** In adults starting empirical anti-pseudomonal beta-lactam therapy in the intensive care unit (ICU), is initiation of piperacillin-tazobactam (PTZ), compared with meropenem, associated with a higher risk of acute kidney injury (AKI) by day 7, as estimated in MIMIC-IV?
2. **External validation of heterogeneity.** Does the individualized treatment-effect model developed in MIMIC-IV (X-learner), frozen and applied without refitting, rank eICU patients by their benefit or harm from PTZ versus meropenem better than chance?

# 2. Data sources

- **Development:** MIMIC-IV 3.1 (single academic centre, Boston, USA), population B of the MIMIC analysis: new users of PTZ or meropenem, no anti-pseudomonal beta-lactam in the previous 90 days, no intravenous antibacterial in the previous 48 h.
- **External validation (primary):** eICU Collaborative Research Database v2.0 (Pollard et al., Sci Data 2018, doi:10.1038/sdata.2018.178): multicentre ICU database from hospitals in the United States, 2014–2015.
- **Optional (secondary, pooled analysis only):** Northwestern ICU (NWICU) database, PhysioNet 2024 (doi:10.13026/s84w-1829), whose structure follows MIMIC-IV. Inclusion in the pooled analysis is decided on feasibility (data access and mapping) **before** any outcome extraction.
- **Harmonization tools considered:** `ricu` (Bennett et al., GigaScience, doi:10.1093/gigascience/giad041) and YAIB (van de Water et al., arXiv 2023, doi:10.48550/arXiv.2306.05109). They will be used for concepts they already harmonize (creatinine, demographics, ICU stays) if their definitions match those below; otherwise direct SQL extraction is used. The choice is recorded per variable in the mapping table.

# 3. Target trial and its emulation in eICU

| Component | Target trial | Emulation in eICU | Known limits of eICU |
|---|---|---|---|
| Eligibility | Adults (>= 18 y) in the ICU starting empirical anti-pseudomonal beta-lactam therapy; no anti-pseudomonal beta-lactam in the previous 90 days; no IV antibacterial in the previous 48 h; baseline creatinine available; no AKI, kidney replacement therapy (KRT) or end-stage kidney disease at T0; one episode per patient | First order of PTZ or meropenem in `medication` (or `infusiondrug`) during the hospital stay (`patienthealthsystemstayid`, all unit stays); no anti-pseudomonal beta-lactam (PTZ, meropenem, other carbapenem, cefepime, ceftazidime, aztreonam) earlier in the available data of the stay; no IV antibacterial in the 48 h before T0 in the available data; age >= 18 (">89" coded as 90); baseline creatinine available; no AKI at T0 (same criteria as MIMIC); no dialysis before T0 (`treatment`, `intakeoutput`) [TO VERIFY IN eICU]; no end-stage kidney disease (`pasthistory`, `diagnosis`) [TO VERIFY IN eICU]; first eligible stay per patient (`uniquepid`) | No data before the hospital stay: the 90-day look-back is limited to the stay; antibiotics started on the ward before ICU admission may be invisible (prevalent users) — see sensitivity analysis S2 |
| Strategies | Initiation of IV PTZ vs IV meropenem; vancomycin co-initiation part of the strategy as delivered | Arm = first study drug ordered; co-initiation of vancomycin within 6 h described by arm | Medication records are **orders with start offsets** (`drugstartoffset`), not administrations (no eMAR) [TO VERIFY IN eICU: proportion of cancelled orders, `drugordercancelled`] |
| T0 | Initiation | `drugstartoffset` of the first study-drug order | Offsets in minutes from unit admission; no absolute dates |
| Outcome | AKI by day 7, KDIGO creatinine criteria, strict definition | Same algorithm as MIMIC (rise >= 0.3 mg/dL against any value of the preceding 48 h, pre-T0 values included; or >= 1.5 x baseline = minimum over [T0 - 7 d; T0]); KRT started in (T0; T0 + 7 d] = stage 3 | Creatinine from `lab` (`labname = 'creatinine'`); values after ICU discharge may be missing [TO VERIFY IN eICU]; evaluability rule as in MIMIC |
| Follow-up | T0 to day 7 (AKI); hospital discharge (death) | Same; `hospitaldischargeoffset`, `hospitaldischargestatus` | — |
| Estimand | Average treatment effect, risk difference PTZ minus meropenem | Same (doubly robust) | — |

# 4. Covariates and mapping

The covariates are those of the MIMIC model (37 variables in 32 groups), all measured at or before T0. Each is mapped to eICU before registration; the table records the eICU source, the window and the availability. When a variable cannot be built in eICU, it is set to its MIMIC reference value as the frozen design matrix requires; the list of such variables is part of the registration and is a pre-specified limitation.

| MIMIC covariate (window) | eICU source (candidate) | Availability |
|---|---|---|
| Age, sex | `patient.age`, `patient.gender` | Available |
| Baseline creatinine (min, 7 d), last creatinine, eGFR (CKD-EPI 2021) | `lab` (creatinine, offsets <= T0, including negative offsets) | Available; look-back limited to the stay [TO VERIFY IN eICU] |
| Blood urea nitrogen, white cells, platelets, bilirubin, lactate, glucose, bicarbonate, sodium, potassium (24 h before T0) | `lab` | Available; missingness to be measured [TO VERIFY IN eICU] |
| Charlson index and comorbidities from prior hospitalizations (CKD, diabetes, heart failure, liver disease, cancer, transplant) | `pasthistory`, `diagnosis`, APACHE comorbidity fields (`apachepredvar`) | Different source (current-stay history instead of prior-hospitalization codes) [TO VERIFY IN eICU] |
| In ICU at T0 | By construction (ICU database) | Constant = 1 in eICU |
| Vasopressor infusion (24 h) | `infusiondrug` (norepinephrine, epinephrine, phenylephrine, vasopressin, dopamine) | Available [TO VERIFY IN eICU] |
| Invasive ventilation (24 h) | `respiratorycare`, `respiratorycharting`, `treatment` | Available, definitions to harmonize [TO VERIFY IN eICU] |
| Time from hospital arrival to T0 | `hospitaladmitoffset` and T0 offset | Available |
| Period (MIMIC anchor year group) | Not applicable | Set to the MIMIC reference level |
| Loop diuretic, other nephrotoxins (48 h before T0) | `medication`, `infusiondrug` (orders) | Orders, not administrations |
| Culture site (24 h before T0) | `microlab.culturesite`, `culturetakenoffset` | Recorded in a subset of hospitals [TO VERIFY IN eICU] |
| Third-generation cephalosporin resistance or ESBL in the previous 12 months | Not available (no prior stays) | Set to 0 (MIMIC reference); limitation |

Missing values in eICU are handled with the MIMIC design specification (MIMIC medians and missingness indicators); the eICU missingness of each covariate is reported. No covariate is added or removed after registration.

# 5. Transport rule (frozen model)

1. **Model.** The X-learner (XGBoost; hyperparameters and nuisance models as in the MIMIC pipeline) is refitted once on the **whole** MIMIC population B (seed 42), outcome AKI by day 7. Its design specification (imputation medians, spline knots, factor levels), feature list and the two effect models are saved; the MD5 checksums of these files are written in the registration.
2. **Application.** The frozen model is applied to eICU patients without any refitting or recalibration to produce predicted individual effects (τ̂).
3. **Tertile thresholds.** Fixed on the out-of-fold τ̂ of the MIMIC population (5-fold cross-fitting, as in the MIMIC secondary analysis) and written in the registration.
4. **No access to eICU outcomes** occurs before steps 1–3 are completed and the registration is public. The first access to eICU outcomes is made by a single function that writes a time-stamped log entry with the MD5 of the patient identifiers (as in the MIMIC test set).

# 6. Analyses

## 6.1 Primary: average treatment effect in eICU

- Doubly robust estimator (augmented inverse probability weighting): propensity score (SuperLearner: logistic regression, elastic net, random forest; bounded to [0.01; 0.99]) and outcome models fitted **in eICU** with 5-fold cross-fitting. Risk difference and risk ratio, PTZ minus meropenem.
- Confidence interval: influence-function variance with clustering by hospital (`hospitalid`), and hospital cluster bootstrap (1,000 replicates) as a check.
- Positivity: propensity-score distributions, % of scores outside [0.01; 0.99] (if > 5%, the overlap-weighting estimate below becomes co-primary), effective sample sizes; balance after IPW (ATE).
- Reference: overlap weighting with an unpenalized logistic propensity score (estimand ATO).
- Comparator from MIMIC: the MIMIC estimate restricted to patients in the ICU at T0 (computed with the MIMIC pipeline, reported alongside, not tested).

## 6.2 Primary: external validation of heterogeneity

- Doubly robust scores computed in eICU (cross-fitted nuisances, as in 6.1).
- Metrics of the frozen τ̂ in eICU: adjusted Qini coefficient and AUTOC (rank-weighted average treatment effect, grf, doubly robust scores; confidence intervals by hospital cluster bootstrap, 1,000 replicates) and C-for-benefit.
- **Pre-specified decision rule (identical to MIMIC).** If the confidence intervals of the adjusted Qini coefficient and of the AUTOC both exclude 0 with a positive estimate, the heterogeneity found in MIMIC is considered externally **replicated**; if both include 0, **not replicated**; otherwise **inconclusive**.
- Calibration: doubly robust effect by tertile of τ̂ (thresholds from section 5), and best linear projection of the doubly robust scores on τ̂ (slope 1 = calibrated, 0 = no heterogeneity captured).
- Pre-specified modifiers (as in MIMIC): baseline eGFR (ICU at T0 is constant in eICU and is not examined).

## 6.3 Secondary: pooled multi-database analysis with leave-centres-out validation

- Data: MIMIC-IV population B (ICU at T0 or all, both reported) + eICU (+ NWICU if feasible).
- Centres: MIMIC as one centre; eICU hospitals grouped by US region (`hospital.region`) [TO VERIFY IN eICU: completeness of region]; NWICU as one centre.
- Procedure: for each held-out group, the five candidate learners are compared on the other groups with the MIMIC selection rule (50% adjusted Qini, 25% AUTOC, 25% C-for-benefit), the selected model is fitted on the other groups and evaluated once on the held-out group; metrics are combined across held-out groups by random-effects meta-analysis.
- Pooled average effect: doubly robust estimator with a database indicator and hospital clustering.

## 6.4 Secondary outcomes (exploratory, no p-values)

Stage 2–3 AKI, AKI or death by day 7, in-hospital mortality, persistent AKI (>= 48 h), change in creatinine from baseline to peak by day 7 (definitions as in MIMIC).

## 6.5 Sensitivity analyses

- S1. Per-protocol by artificial censoring with inverse-probability-of-censoring weights (same specification as MIMIC v4.1), if order stop offsets allow it [TO VERIFY IN eICU].
- S2. Restriction to initiations at least 24 h after ICU admission (prevalent-user bias from ward-initiated antibiotics).
- S3. Exclusion of hospitals without microbiology data.
- S4. Multiple imputation of covariates with 5–50% missing values (chained equations, m = 20).
- S5. Joint strategies with vancomycin (landmark at T0 + 6 h), as in MIMIC v4.1, if sample size allows (>= 50 meropenem initiators with vancomycin).
- E-values for the primary estimate.

# 7. Sample size and feasibility rules (applied before outcome extraction)

- The number of eligible PTZ and meropenem initiators and the blinded pooled AKI risk (both arms combined) are computed without arm-specific outcomes, and the expected half-width of the 95% confidence interval of the risk difference is reported.
- If eICU contains fewer than 300 eligible meropenem initiators, the heterogeneity validation (6.2) is reported as descriptive (no decision rule), and the average effect (6.1) remains primary.
- No interim look at outcomes.

# 8. Multiplicity and reporting

- One primary average-effect analysis and one primary heterogeneity decision; secondary and sensitivity analyses are exploratory and reported without p-values.
- Reporting follows the TARGET guideline for target trial emulation and TRIPOD+AI for the transported prediction model of treatment effects, where applicable.
- All deviations from this plan are reported with their date and reason.

# 9. Timeline

1. Mapping of eligibility, exposure and covariates in eICU (no outcome access); resolution of the [TO VERIFY IN eICU] items; dated amendment.
2. Refit and freezing of the X-learner on MIMIC (section 5); checksums.
3. Registration on OSF Registries (public).
4. Feasibility rule (section 7).
5. Single, logged access to eICU outcomes; analyses 6.1–6.5.

# 10. Items to verify in eICU before registration

- Coverage of `medication` versus `infusiondrug` for PTZ and meropenem, frequency of cancelled orders, and whether drug start offsets approximate administration.
- Availability of creatinine after ICU discharge (ward values) for the 7-day outcome; evaluability rate.
- Identification of kidney replacement therapy (`treatment`, `intakeoutput`) and of end-stage kidney disease.
- Comorbidity sources (`pasthistory`, `diagnosis`, APACHE variables) and their agreement with prior-hospitalization codes used in MIMIC.
- Microbiology coverage by hospital (`microlab`).
- Completeness of `hospital.region` for the leave-centres-out grouping.
- For NWICU: access, version, and whether eMAR administrations are available (as in MIMIC).

# References

- Fromage Y, Codde C, Sayadi H, et al. Renal safety of antistaphylococcal penicillins versus cefazolin in methicillin-susceptible Staphylococcus aureus bacteremia: a causal machine learning target trial emulation. Pharm Res. 2026. doi:10.1007/s11095-026-04239-5
- Pollard TJ, Johnson AEW, Raffa JD, et al. The eICU Collaborative Research Database, a freely available multi-center database for critical care research. Sci Data. 2018. doi:10.1038/sdata.2018.178
- Johnson AEW, Bulgarelli L, Shen L, et al. MIMIC-IV, a freely accessible electronic health record dataset. Sci Data. 2023. doi:10.1038/s41597-022-01899-x
- Northwestern ICU (NWICU) database. PhysioNet. 2024. doi:10.13026/s84w-1829
- Bennett N, Plečko D, Ukor IF, Meinshausen N, Bühlmann P. ricu: R's interface to intensive care data. GigaScience. 2023. doi:10.1093/gigascience/giad041
- van de Water R, Schmidt H, Elbers P, et al. Yet Another ICU Benchmark: a flexible multi-center framework for clinical ML. arXiv. 2023. doi:10.48550/arXiv.2306.05109
- Cashin AG, Hansford HJ, Hernán MA, et al. Transparent reporting of observational studies emulating a target trial — the TARGET statement. JAMA. 2025. doi:10.1001/jama.2025.13350
- Yadlowsky S, Fleming S, Shah N, Brunskill E, Wager S. Evaluating treatment prioritization rules via rank-weighted average treatment effects. J Am Stat Assoc. 2024. doi:10.1080/01621459.2024.2393466
- KDIGO Clinical Practice Guideline for Acute Kidney Injury. Kidney Int Suppl. 2012. doi:10.1038/kisup.2011.32

Author lists after the third author are abbreviated; DOIs verified on Crossref or DataCite on 2026-11-26.

---

# Amendment v0.2 (2026-11-27) — resolutions and deviations decided before any access to eICU outcomes

**Status.** Written after the outcome-blinded phases 0–3 (inventory, emulation, frozen model, predictions and positivity). No eICU outcome (creatinine after T0, dialysis after T0, death, discharge status) has been read: every query was filtered by a guard refusing outcome columns, laboratory values were read only up to T0, and no unblinding log exists. This amendment supersedes v0.1 where they differ.

## A. Resolution of the items to verify (section 10)

| Item | Resolution |
|---|---|
| Medication coverage, cancelled orders | Orders with `drugordercancelled = 'Yes'` excluded. About 60% of antibiotic orders have no drug name: drug classes are assigned from names and, for unnamed orders, from the HICL code (classes learned from named rows of `medication` and from `admissionDrug`). Unknown routes (MISC, .ROUTE, ZPYXVEND, DEVICE) count as intravenous for injectable beta-lactams only. Drug dictionary: `docs/eicu_drug_dictionary.csv`. |
| Hospital data coverage | Eligible hospitals: >= 80% of ICU stays with >= 1 non-cancelled medication order and >= 80% with >= 1 laboratory result (149 of 208 hospitals). |
| Creatinine after ICU discharge | Not available in eICU. Primary outcome redefined (deviation B2). |
| Kidney replacement therapy | `treatment` strings 'renal|dialysis|hemodialysis / C V V H(D) / peritoneal dialysis / ultrafiltration' (before T0: exclusion; after T0: stage 3). |
| End-stage kidney disease | `pastHistory` 'renal failure - hemodialysis / peritoneal dialysis', or diagnosis 'ESRD / end stage renal' or ICD-9 585.6 recorded at or before T0. |
| Comorbidities | `pastHistory` (pre-admission history) and `diagnosis` recorded at or before T0 (approximated definitions; mapping in `docs/covariate_mapping_mimic_eicu.csv`). |
| Microbiology | `microLab` recorded in 22 hospitals only (2.7% of stays on average): culture-site covariates unavailable (deviation B6). |
| Region | Missing for 26 of 208 hospitals; the leave-region-out analysis treats "region unknown" as its own group. |
| NWICU | Not used in this round (access not available); the pooled analysis is MIMIC-IV + eICU. |
| Look-back before T0 | Short: in most patients T0 falls within 6 h of ICU admission, so the 90-day new-user and 48-h antibacterial criteria are verified only on the observable data (major limitation). |

## B. Deviations from v0.1

| # | v0.1 | v0.2 | Reason |
|---|---|---|---|
| B1 | Transported model: full MIMIC X-learner, unavailable covariates set to the MIMIC reference value | **Primary:** X-learner refitted on the whole MIMIC population B with the 25 harmonized covariates only (14 identical, 11 approximated), same procedure and hyperparameters. **Sensitivity:** the v0.1 model; and a model restricted to the 14 identical covariates | Fixing unavailable covariates to a constant creates an uncontrolled transport bias |
| B2 | AKI by day 7 | **Primary:** strict KDIGO creatinine AKI within (T0; min(T0 + 7 d, ICU discharge)], dialysis = stage 3; follow-up time and % discharged before day 7 reported by arm. **Sensitivity:** inverse-probability-of-censoring weighting for ICU discharge; restriction to patients observed >= 72 h. The MIMIC comparator is recomputed with the same censored definition in MIMIC patients in the ICU at T0 | No laboratory follow-up after ICU discharge in eICU |
| B3 | All eligible hospitals | **Primary population:** hospitals with at least one initiator of each drug (96 hospitals). **Sensitivity:** hospitals with >= 5 initiators of each drug; all eligible hospitals | Structural positivity violation: many hospitals used no meropenem (patients with a zero probability of receiving it) |
| B4 | Propensity score and outcome models cross-fitted (cross-fitting grouping not specified) | Nuisance models (SuperLearner: logistic regression, elastic net, random forest) include **hospital indicators**, with 5-fold cross-fitting stratified on treatment; inference **clustered by hospital** (cluster-robust influence-function variance; hospital-cluster bootstrap, 1,000 replicates). Hospital-grouped folds are kept where the aim is generalization across hospitals (internal heterogeneity, pooled analysis) | Hospital-grouped nuisance folds cannot learn centre practice; outcome-blinded comparison showed a large residual imbalance on hospital and covariates, reduced by hospital indicators |
| B5 | Hospital-level restriction rule not specified | The Phase 3 rule (restriction primary only if > 5% of propensity scores fall outside [0.01; 0.99]) is replaced by B3 | That criterion is blind to hospital, the source of the positivity violation |
| B6 | Culture sites as covariates | Unavailable (microLab nearly empty; approximation from `treatment` not comparable with MIMIC) | Measurement not comparable |
| B7 | Calibration by tertiles | Tertiles (thresholds frozen on MIMIC out-of-fold predictions) remain the SAP calibration; quintiles are added and labelled as not in the SAP | Prompt request |
| B8 | Sensitivity S2 (initiation >= 24 h after ICU admission) | Kept, descriptive (fewer than 300 meropenem initiators); a sensitivity with >= 6 h of observable look-back is added | Short look-back |
| B9 | Secondary outcomes | Change in blood urea nitrogen added (not in the SAP) | Prompt request |

**Unchanged:** the question; the estimand; the doubly robust estimator; the decision rule for heterogeneity (section 6.2: **replicated** if the confidence intervals of the adjusted Qini coefficient and of the AUTOC both exclude 0 with positive estimates, **not replicated** if both include 0, otherwise **inconclusive**); the pre-specified modifier (baseline eGFR); multiplicity rules.

## C. Additional analyses (not in this SAP; reported separately)

Internal eICU heterogeneity (five learners, hospital-grouped selection, leave-hospitals-out evaluation); generic machine-learning inference (BLP, GATES, CLAN; 100 splits); risk-based heterogeneity (quartiles of the frozen baseline-risk model, predicted under meropenem); continuous effect curves by baseline eGFR (DR-learner); pooled MIMIC + eICU analysis with leave-hospitals-out cross-fitting, depth-2 policy tree and Bayesian causal forest; random-effects meta-analysis of hospital-level effects; vancomycin joint strategies (if >= 50 meropenem + vancomycin initiators).

## D. Frozen artefacts (SHA-256, written before any eICU prediction; verified identical at use)

| File | SHA-256 |
|---|---|
| models_frozen/xlearner_transport.rds | 7cec0897c91ba193544a16c66ce12cc156605b19dd7bcc1cdf66c0af375bd4ec |
| models_frozen/xlearner_identical_only.rds | 947e96f2e927dbf99abac0a001e5af918752ad96df80c75d66dec4ddbb7dd7c0 |
| models_frozen/xlearner_sap_v01_full.rds | 05a69173b76be40c2ba57b0457afcc5dead9ebee249fa1c69f5768fb854cd0e0 |
| models_frozen/baseline_risk.rds | d2f352dcd81b72fed970a85ec5340446e4f27f93687db14d0b0768affe0f4ad3 |
| models_frozen/schema.json | 5ec6b6cdbe89a208ae68d2477901f01160b2343bab4a79d8a6c74a2c588e6b06 |
| models_frozen/thresholds.csv | 5c0e1dffc76254bdafc29493c710c126c6d1e1699e4caaf2d7d510f8fd052bd6 |

## E. Feasibility (section 7, applied without outcomes)

eICU population: 10,642 first eligible ICU stays in 146 hospitals (9,737 PTZ, 905 meropenem initiators); primary population (hospitals using both drugs): 96 hospitals, 9,103 patients, 897 meropenem initiators. The threshold of 300 meropenem initiators is met; the heterogeneity decision rule applies.
