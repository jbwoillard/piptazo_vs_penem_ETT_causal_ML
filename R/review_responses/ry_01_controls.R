# =============================================================================
# ry_01_controls.R — Réponses aux relectures internes :
#   A3 matrices X de chaque analyse (colonnes exactes, test eICU = schéma gelé),
#   B manquants eICU par bras, C non-évaluables et « complets » de l'IPCW,
#   E3 eTable 2c recalculée (recul observable). Aucune analyse causale, aucun
#   accès au jeu de test MIMIC (seuls les identifiants de la dérivation servent
#   aux nœuds de splines). Sorties agrégées uniquement.
# Usage : Rscript R/review_responses/ry_01_controls.R
# =============================================================================
options(warn = 1)
Sys.setenv(V4_OUT = "output_v4.1")
suppressPackageStartupMessages(library(data.table))
for (f in c(sort(list.files("R/v4", "^v4_.*\\.R$", full.names = TRUE)), sort(list.files("R/v4.1", "^v41_.*\\.R$", full.names = TRUE)),
            sort(list.files("R/eicu", "^eicu_.*\\.R$", full.names = TRUE)))) source(f)
OUT_RY <- OUT("output_eicu/tables")

map <- fread(TAB_E("covariate_mapping_mimic_eicu.csv")); harm <- map[status %in% c("identical", "approximated"), var]
spec <- readRDS(DERIN_V4("covariate_spec_v4.rds")); spec_h <- spec_subset_eicu(spec, harm)
schema <- jsonlite::fromJSON(OUT("models_frozen/schema.json"))$schema

# -----------------------------------------------------------------------------
# A3 — matrices X
# -----------------------------------------------------------------------------
cov <- readRDS(DERIN_V4("covariates_B_v4.rds")); setkey(cov, hadm_id)
split_B <- readRDS(DERIN_V4("split_B_v4.rds"))
der <- cov[J(split_B[set == "derivation", hadm_id])]            # covariables seules (aucun outcome)
prep_der <- prep_fit_v4(der, spec); prep_full <- prep_fit_v4(cov, spec)
Xr_m <- prep_apply_v4(prep_der, der[1:5], splines = FALSE); Xs_m <- prep_apply_v4(prep_der, der[1:5])
Xs_full <- prep_apply_v4(prep_full, cov[1:5])

de <- readRDS(DAT_E("covariates_eicu.rds")); oc <- readRDS(DAT_E("outcomes_locked.rds"))
d <- merge(de, oc, by = "patientunitstayid")
hm <- d[, .(n_ptz = sum(treatment == "PTZ"), n_mero = sum(treatment == "meropenem")), by = hospitalid]
prim <- hm[n_ptz >= 1 & n_mero >= 1, hospitalid]
dP <- d[hospitalid %in% prim & !is.na(aki_icu7)]               # population de l'AIPW primaire
X_nuis <- cbind(design_eicu(dP, spec_h), hospital_dummies_eicu(dP$hospitalid))

# modèle gelé appliqué à eICU : mêmes colonnes, même ordre que le schéma
m_tr <- load_frozen_eicu("xlearner_transport")
Xr_e <- prep_apply_v4(m_tr$prep, de, splines = FALSE); Xs_e <- prep_apply_v4(m_tr$prep, de)
frozen_ok <- identical(colnames(Xr_e), schema$xlearner_transport$features) && identical(colnames(Xr_e), m_tr$features)
ps_cols_frozen <- colnames(Xs_e)

# comparateur MIMIC réanimation (Phase 4 : spécification complète moins icu_at_t0)
sp_m <- copy(spec)[var == "icu_at_t0", decision := "excluded (constant in the ICU subgroup)"]
dMi <- cov[icu_at_t0 == 1L]
X_comp <- prep_apply_v4(prep_fit_v4(dMi, sp_m), dMi[1:5], splines = FALSE)

# base poolée (Phase 6b) : 25 harmonisées + indicateurs, médianes poolées, indicatrices d'hôpital (eICU + « MIMIC »)
pool <- rbind(copy(dP), cov, fill = TRUE)
X_pool <- prep_apply_v4(prep_fit_v4(pool, spec_h), pool[1:5], splines = FALSE)
n_hosp_pool <- length(prim) + 1L

grp_cols <- function(cn) {
  fcase(grepl("^hosp_", cn), "hospital indicator",
        grepl("^(numbedscategory|teachingstatus|region|unittype|unitadmitsource)_", cn), "eICU-only (categorical, 'missing' level)",
        cn == "log_h_icu_to_T0", "eICU-only (continuous)", grepl("_missing$", cn), "missingness indicator",
        grepl("^anchor_year_group_", cn), "period indicator", grepl("_ns[0-9]+$", cn), "spline basis", default = "covariate")
}
desc <- function(analysis, X, n_vars, impute, extra = "", n_hosp_cols = NULL) {
  cn <- colnames(X); g <- grp_cols(cn)
  data.table(analysis = analysis, n_variables = n_vars, n_columns = length(cn) + if (is.null(n_hosp_cols)) 0L else n_hosp_cols,
             n_covariate_columns = sum(g %in% c("covariate", "spline basis", "period indicator")), n_missing_indicators = sum(g == "missingness indicator"),
             n_eicu_only_columns = sum(grepl("^eICU-only", g)), n_hospital_indicators = sum(g == "hospital indicator") + if (is.null(n_hosp_cols)) 0L else n_hosp_cols,
             missing_indicators = paste(sub("_missing$", "", cn[g == "missingness indicator"]), collapse = ", "),
             imputation_source = impute, columns = paste(cn, collapse = " "), note = extra)
}
xm <- rbind(
  desc("MIMIC-IV v4.1 primary and ATE estimators: tree-based learners and SuperLearner (raw design)", Xr_m, length(prep_der$vars),
       "Derivation-set medians/modes (test set); training-fold medians/modes (full-cohort cross-fitting)", "30 covariates (35 variables; 6 culture sites)"),
  desc("MIMIC-IV v4.1 primary: ridge propensity score and penalized logistic models (natural-spline design, knots of the derivation set)", Xs_m, length(prep_der$vars),
       "Derivation-set medians/modes", "spline columns depend on the knots of the reference set"),
  desc("MIMIC-IV v4.1: spline design fitted on the whole population B (full-cohort reference)", Xs_full, length(prep_full$vars), "Population B medians/modes", ""),
  desc("Frozen transportable X-learner (MIMIC-IV population B), applied unchanged in eICU (raw design)", Xr_e, length(m_tr$prep$vars),
       "Population B medians/modes frozen in schema.json", sprintf("columns identical, in the same order, to schema.json: %s", frozen_ok)),
  desc("Frozen transportable X-learner: ridge propensity score used for tau = e tau0 + (1 - e) tau1 (spline design)", Xs_e, length(m_tr$prep$vars),
       "Population B medians/modes frozen in schema.json", ""),
  desc("eICU nuisance models (AIPW SuperLearner, primary population)", X_nuis, length(harm),
       "Medians/modes of the eICU analysis population (refitted for each sensitivity population)", "no eICU-specific missing-data rule: MIMIC-IV decisions reused"),
  desc("MIMIC-IV comparator in the ICU at T0, AKI censored at ICU discharge (AIPW SuperLearner)", X_comp, length(setdiff(prep_full$vars, "icu_at_t0")),
       "Medians/modes of the MIMIC-IV ICU subgroup", "29 covariates: full MIMIC-IV specification minus ICU at T0; inference clusters = patients"),
  desc("Pooled MIMIC-IV + eICU (AIPW SuperLearner, SAP 6.3)", X_pool, length(harm), "Medians/modes of the pooled data",
       "25 harmonized covariates + indicators; one indicator per eICU hospital and one for MIMIC-IV (all levels); no eICU-only variable", n_hosp_cols = n_hosp_pool))
fwrite(xm, file.path(OUT_RY, "etable_xmatrix_by_analysis.csv"))
print(xm[, .(analysis = substr(analysis, 1, 60), n_variables, n_columns, n_missing_indicators, n_eicu_only_columns, n_hospital_indicators)])

# -----------------------------------------------------------------------------
# B — manquants eICU (population primaire évaluable), par bras
# -----------------------------------------------------------------------------
miss <- rbindlist(lapply(harm, function(v) data.table(var = v, pct_missing_eicu_primary = 100 * mean(is.na(dP[[v]])),
  pct_missing_ptz = 100 * mean(is.na(dP[treatment == "PTZ"][[v]])), pct_missing_meropenem = 100 * mean(is.na(dP[treatment == "meropenem"][[v]])))))
miss <- merge(miss, spec[, .(var, mimic_decision = decision, pct_missing_mimic = pct_missing)], by = "var", sort = FALSE)
miss[, frozen_impute_value := vapply(var, function(v) as.character(schema$xlearner_transport$impute[[v]]), character(1))]
miss[, frozen_indicator := var %in% schema$xlearner_transport$indicators]
fwrite(miss, file.path(OUT_RY, "eicu_missing_by_arm_primary.csv"))
print(miss[pct_missing_eicu_primary > 0, .(var, eicu = round(pct_missing_eicu_primary, 1), ptz = round(pct_missing_ptz, 1), mero = round(pct_missing_meropenem, 1),
                                           mimic = round(pct_missing_mimic, 1), frozen_indicator)])

# -----------------------------------------------------------------------------
# C — non-évaluables ; « complets » de l'IPCW (population primaire)
# -----------------------------------------------------------------------------
dpa <- d[hospitalid %in% prim]
cc <- dpa[, .(n = .N, evaluable = sum(evaluable), not_evaluable = sum(!evaluable),
              complete_ipcw = sum(censored_icu == 0L & !is.na(aki_icu7)), censored_ipcw = sum(!(censored_icu == 0L & !is.na(aki_icu7))),
              aki_among_complete = sum(aki_icu7[censored_icu == 0L & !is.na(aki_icu7)]),
              pct_aki_among_complete = 100 * mean(aki_icu7[censored_icu == 0L & !is.na(aki_icu7)]),
              pct_aki_evaluable = 100 * mean(aki_icu7[!is.na(aki_icu7)]),
              pct_aki_patients_complete = 100 * mean(censored_icu[aki_icu7 %in% 1L] == 0L),
              died_icu_before_d7_no_aki = sum(censored_icu == 0L & aki_icu7 %in% 0L & follow_up_h < 168)), keyby = treatment]
fwrite(cc, file.path(OUT_RY, "eicu_ipcw_complete_cases.csv")); print(cc)

# -----------------------------------------------------------------------------
# E3 — eTable 2c recalculée : recul observable = T0 - première admission en réa de l'hospitalisation
# -----------------------------------------------------------------------------
thr_h <- c(0, 2, 6, 12, 24)
lb <- function(x, label) rbindlist(lapply(thr_h, function(h) x[lookback_h >= h, .(population = label, lookback_min_h = h, n = .N,
  n_ptz = sum(treatment == "PTZ"), n_mero = sum(treatment == "meropenem"), hospitals = uniqueN(hospitalid))]))
lbt <- rbind(lb(de, "All eligible first ICU stays"), lb(dP, "Primary population (hospitals using both drugs, evaluable AKI)"))
fwrite(lbt, file.path(OUT_RY, "eicu_counts_by_lookback.csv"))
# définition : première admission en réa vs séjour courant
lbd <- de[, .(n = .N, pct_first_icu_stay_is_current = 100 * mean(abs(lookback_h - pmax(0, t0 / 60)) < 1e-6),
              median_lookback_h = stats::median(lookback_h), median_h_icu_to_T0 = stats::median(pmax(0, t0 / 60)))]
fwrite(lbd, file.path(OUT_RY, "eicu_lookback_definition_check.csv")); print(lbd)

# -----------------------------------------------------------------------------
# F3 — concordance schema.json / eTable 3 / texte
# -----------------------------------------------------------------------------
f3 <- data.table(check = c("schema harmonized = mapping identical + approximated", "schema variables = 25, features = 27 (2 missingness indicators)",
                           "frozen model applied to eICU: same columns, same order as schema.json"),
                 ok = c(setequal(schema$xlearner_transport$variables, harm) && length(harm) == 25L,
                        length(schema$xlearner_transport$variables) == 25L && length(schema$xlearner_transport$features) == 27L, frozen_ok))
fwrite(f3, file.path(OUT_RY, "ry_qa_schema.csv")); print(f3)
