# Note to the OSF registration: analyses run after unblinding (2026-11-28)

**Registration status (corrected 2026-12-08):** SAP v0.1 (2026-11-26) and its amendment v0.2 (2026-11-27 10:00, git commit 1b09c99) were written and committed to the project repository before the eICU outcomes were extracted. They were registered on OSF ([doi:10.17605/OSF.IO/CE7KV](https://doi.org/10.17605/OSF.IO/CE7KV)) after the analyses had been performed and are provided for transparency; the validation should not be regarded as pre-registered. An earlier version of this note stated that SAP v0.1 had been deposited on OSF on 2026-11-26; that statement was inaccurate. The unblinding log (`output_eicu/logs/unblinding_log.txt`), written automatically at unblinding, repeats the inaccurate statement and is kept unchanged as part of the audit trail.

**Additional change on review (2026-12-08):** the IPCW sensitivity analysis for ICU discharge was found to rely on a completeness indicator that depends on the outcome (every patient with AKI has complete follow-up); it is kept for transparency but no longer counted among the analyses supporting the average effect. A sensitivity analysis with nuisance models without lactate was added (not in the SAP). The pooled analysis with MIMIC-IV patients in the ICU at T0 is now presented first.

**Unblinding:** 2026-11-27 13:28:40 CET. The unblinding log records the SAP commit, the decision rule, the MD5 of the patient identifiers and the verified SHA-256 hashes of the frozen models.

## Pre-specified analyses omitted from the first analysis

The following analyses of SAP v0.1 were omitted, by error, from the analyses run on 2026-11-27. They were run on 2026-11-28 with the pre-specified methods, after the primary average-effect and heterogeneity results were known:

| SAP section | Analysis | Implementation details decided at that time |
|---|---|---|
| 6.2 | Best linear projection of the doubly robust scores on baseline eGFR (pre-specified modifier) | Hospital-clustered standard errors |
| 6.3 | Pooled MIMIC-IV + eICU analysis: average effect, and leave-centres-out validation by US region (MIMIC-IV as one centre) with the five candidate learners, the MIMIC-IV selection rule and a random-effects meta-analysis | Database indicator entered as the MIMIC-IV hospital indicator; MIMIC-IV patients treated as independent clusters; "region unknown" as its own group (amendment v0.2, section A); inner selection by hospital-grouped 5-fold cross-validation; run with MIMIC-IV population B and with MIMIC-IV patients in the ICU at T0 |
| 6.4 | Secondary outcome: AKI or death by day 7 | Death = in-hospital death within 7 days of T0 |
| 6.5 S1 | Per-protocol effect by artificial censoring with inverse-probability weights | Deviations defined from order start and stop offsets (no administration records); IPTW from the cross-fitted SuperLearner propensity score of the primary analysis; hospital-cluster bootstrap (200 replicates) |
| 6.5 S3 | Exclusion of hospitals without microbiology data | Not estimable: 3 primary hospitals, 18 meropenem initiators. The estimability rule (at least 20 meropenem initiators in at least 2 hospitals) was fixed at that time |
| 6.5 | E-values for the primary estimate | Risk-ratio scale |

None of these analyses changed the primary analyses, the decision rule or its conclusion. Their results are reported in the external-validation report and flagged as run after unblinding (deviation P1).

## Other decisions made after unblinding

- **Generic machine-learning inference** (an additional analysis, not in the SAP). The GenericML package refuses propensity scores above 0.95, because it was designed for randomized trials. A doubly robust-score version was implemented instead (Semenova & Chernozhukov 2021).
- **Hospitals with microbiology data (S3).** The estimability rule described above was fixed after unblinding.
