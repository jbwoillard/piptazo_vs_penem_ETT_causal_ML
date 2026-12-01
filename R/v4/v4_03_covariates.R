# =============================================================================
# v4_03_covariates.R — Dictionnaire des 32 covariables préspécifiées, QA
#   « tout <= T0 », règle des manquants, matrice de design fit/apply
#   (docs/v4_focus_plan.md §5)
# =============================================================================
# timing : "le"     = données horodatées <= T0 (colonne tmax__<var> vérifiée)
#          "lt"     = administrations strictement avant T0 (tmax__<var> < T0)
#          "prior"  = hospitalisations antérieures (tmax__prior_hosp <= T0)
#          "at_t0"  = calculée à T0 à partir d'horodatages administratifs
#          "static" = invariant (âge à l'admission, sexe, période)

.cv <- function(var, label, window, type, timing, tmax = NULL, group = var)
  data.table(var = var, label = label, window = window, type = type, timing = timing,
             tmax = if (is.null(tmax)) NA_character_ else tmax, group = group)

COVARIATES_V4 <- rbind(
  .cv("age", "Age, years", "at admission", "cont", "static"),
  .cv("female", "Female sex", "-", "bin", "static"),
  .cv("baseline_creat_min7d", "Baseline creatinine (minimum, 7 days before T0), mg/dL", "[T0-7 d; T0]", "cont", "le", "tmax__baseline_creat"),
  .cv("creat_last_pre_t0", "Last creatinine before T0, mg/dL", "last value in [T0-7 d; T0]", "cont", "le", "tmax__creat_last"),
  .cv("egfr_baseline", "Baseline eGFR (CKD-EPI 2021, from baseline creatinine), mL/min/1.73 m2", "[T0-7 d; T0]", "cont", "le", "tmax__baseline_creat"),
  .cv("lab_bun", "Blood urea nitrogen (mean, 24 h before T0), mg/dL", "[T0-24 h; T0]", "cont", "le", "tmax__lab_bun"),
  .cv("lab_wbc", "White blood cell count (last value, 24 h before T0), 10^9/L", "[T0-24 h; T0]", "cont", "le", "tmax__lab_wbc"),
  .cv("lab_platelets", "Platelets (minimum, 24 h before T0), 10^9/L", "[T0-24 h; T0]", "cont", "le", "tmax__lab_platelets"),
  .cv("lab_bilirubin", "Total bilirubin (maximum, 24 h before T0), mg/dL", "[T0-24 h; T0]", "cont", "le", "tmax__lab_bilirubin"),
  .cv("lab_lactate", "Lactate (maximum, 24 h before T0), mmol/L", "[T0-24 h; T0]", "cont", "le", "tmax__lab_lactate"),
  .cv("lab_glucose", "Glucose (last value, 24 h before T0), mg/dL", "[T0-24 h; T0]", "cont", "le", "tmax__lab_glucose"),
  .cv("lab_bicarbonate", "Bicarbonate (last value, 24 h before T0), mmol/L", "[T0-24 h; T0]", "cont", "le", "tmax__lab_bicarbonate"),
  .cv("lab_sodium", "Sodium (last value, 24 h before T0), mmol/L", "[T0-24 h; T0]", "cont", "le", "tmax__lab_sodium"),
  .cv("lab_potassium", "Potassium (last value, 24 h before T0), mmol/L", "[T0-24 h; T0]", "cont", "le", "tmax__lab_potassium"),
  .cv("charlson_score_priorhosp", "Charlson comorbidity index (prior hospitalizations)", "prior hospitalizations", "cont", "prior"),
  .cv("ckd_priorhosp", "Chronic kidney disease (prior hospitalizations)", "prior hospitalizations", "bin", "prior"),
  .cv("diabetes_priorhosp", "Diabetes (prior hospitalizations)", "prior hospitalizations", "bin", "prior"),
  .cv("heart_failure_priorhosp", "Heart failure (prior hospitalizations)", "prior hospitalizations", "bin", "prior"),
  .cv("liver_disease_priorhosp", "Liver disease (prior hospitalizations)", "prior hospitalizations", "bin", "prior"),
  .cv("cancer_or_heme_priorhosp", "Solid cancer or haematological malignancy (prior hospitalizations)", "prior hospitalizations", "bin", "prior"),
  .cv("transplant_priorhosp", "Solid-organ or stem-cell transplant (prior hospitalizations)", "prior hospitalizations", "bin", "prior"),
  .cv("icu_at_t0", "In intensive care unit at T0", "unit occupied at T0", "bin", "le", "tmax__icu_at_t0"),
  .cv("vasopressor_24h", "Vasopressor infusion, 24 h before T0", "infusion running in [T0-24 h; T0]", "bin", "le", "tmax__vasopressor_24h"),
  .cv("vent_invasive_24h", "Invasive mechanical ventilation, 24 h before T0", "[T0-24 h; T0]", "bin", "le", "tmax__vent_invasive_24h"),
  .cv("log_h_arrival_to_T0", "Time from hospital arrival to T0, hours (log(1 + h))", "arrival (ED or admission) to T0", "cont", "at_t0"),
  .cv("anchor_year_group", "Period (MIMIC-IV anchor year group)", "-", "cat", "static"),
  .cv("vanco_24h_pre", "Intravenous vancomycin, 24 h before T0", "[T0-24 h; T0)", "bin", "lt", "tmax__vanco_24h_pre"),
  .cv("aminoglycoside_48h_pre", "Intravenous aminoglycoside, 48 h before T0", "[T0-48 h; T0)", "bin", "lt", "tmax__aminoglycoside_48h_pre"),
  .cv("loop_diuretic_48h_pre", "Loop diuretic, 48 h before T0", "[T0-48 h; T0)", "bin", "lt", "tmax__loop_diuretic_48h_pre"),
  .cv("other_nephrotoxin_48h_pre", "Other nephrotoxin (amphotericin B, polymyxin, aciclovir, calcineurin inhibitor, NSAID), 48 h before T0", "[T0-48 h; T0)", "bin", "lt", "tmax__other_nephrotoxin_48h_pre"),
  .cv("site_blood", "Culture drawn 24 h before T0: blood", "[T0-24 h; T0]", "bin", "le", "tmax__site_blood", "culture_site"),
  .cv("site_urine", "Culture drawn 24 h before T0: urine", "[T0-24 h; T0]", "bin", "le", "tmax__site_urine", "culture_site"),
  .cv("site_respiratory", "Culture drawn 24 h before T0: respiratory", "[T0-24 h; T0]", "bin", "le", "tmax__site_respiratory", "culture_site"),
  .cv("site_abdominal", "Culture drawn 24 h before T0: abdominal", "[T0-24 h; T0]", "bin", "le", "tmax__site_abdominal", "culture_site"),
  .cv("site_skin_soft_tissue_bone", "Culture drawn 24 h before T0: skin, soft tissue or bone", "[T0-24 h; T0]", "bin", "le", "tmax__site_skin_soft_tissue_bone", "culture_site"),
  .cv("site_other", "Culture drawn 24 h before T0: other site", "[T0-24 h; T0]", "bin", "le", "tmax__site_other", "culture_site"),
  .cv("c3g_resistance_12mo", "Third-generation cephalosporin resistance or ESBL, 12 months before T0", "(T0-365 d; T0), other stays, result available", "bin", "lt", "tmax__c3g_resistance_12mo"))
COVARIATES_V4[var %like% "_priorhosp$", tmax := "tmax__prior_hosp"]
stopifnot(uniqueN(COVARIATES_V4$group) == 32L)

#' Assemble les covariables v4 pour `pop` (B, qui contient A et C)
assemble_covariates_v4 <- function(pop, ab, creat_dt) {
  key <- pop[, .(subject_id, hadm_id, T0)]
  d <- pop[, .(subject_id, hadm_id, T0, treatment, age, gender, baseline_creat_min7d, creat_last_pre_t0,
               baseline_creat_min7d_time, creat_at_t0, creat_at_t0_time, h_arrival_to_T0, arrival_time, anchor_year_group,
               charlson_score_priorhosp, ckd_priorhosp, diabetes_priorhosp, heart_failure_priorhosp, liver_disease_priorhosp,
               cancer_priorhosp, hematologic_malignancy, transplant_history,
               platelets_min, bilirubin_max, lactate_max, bun_baseline, care_location_t0)]
  d[, female := as.integer(toupper(gender) == "F")]
  d[, egfr_baseline := compute_egfr_ckd_epi_v4(baseline_creat_min7d, age, female)]
  d[, `:=`(tmax__baseline_creat = baseline_creat_min7d_time, tmax__creat_last = creat_at_t0_time)]
  d[, log_h_arrival_to_T0 := log1p(pmax(0, h_arrival_to_T0))]
  d[, cancer_or_heme_priorhosp := as.integer(cancer_priorhosp == 1L | hematologic_malignancy == 1L)]
  d[, transplant_priorhosp := transplant_history]
  labs <- extract_labs_pre_t0_v4(key)
  d <- merge(d, labs, by = c("subject_id", "hadm_id"), all.x = TRUE)
  for (x in list(extract_vaso_vent_v4(key), abx_pre_t0_v4(key, ab), extract_nephrotox_admin_v4(key),
                 icu_at_t0_v4(key), prior_hosp_tmax_v4(key)))
    d <- merge(d, x, by = "hadm_id", all.x = TRUE)
  d <- merge(d, microbiology_v4(key), by = c("subject_id", "hadm_id"), all.x = TRUE)
  setkey(d, hadm_id)
  attr(d, "lab_range_report") <- attr(labs, "range_report")
  d
}

compute_egfr_ckd_epi_v4 <- function(scr, age, female) {   # CKD-EPI 2021 (sans race)
  k <- ifelse(female == 1L, 0.7, 0.9); a <- ifelse(female == 1L, -0.241, -0.302)
  142 * pmin(scr / k, 1)^a * pmax(scr / k, 1)^(-1.2) * 0.9938^age * ifelse(female == 1L, 1.012, 1)
}

#' QA « tout <= T0 » : une ligne par covariable
qa_covariate_timing_v4 <- function(d) {
  rbindlist(lapply(seq_len(nrow(COVARIATES_V4)), function(i) {
    cv <- COVARIATES_V4[i]
    name_ok <- !grepl("_6h|_post|_d7|after", cv$var)
    if (is.na(cv$tmax)) return(data.table(var = cv$var, timing = cv$timing, n_checked = 0L, n_violations = 0L,
                                          ok = name_ok && nzchar(cv$window), rule = "no timestamp (static / computed at T0)"))
    tm <- d[[cv$tmax]]; chk <- !is.na(tm)
    viol <- if (cv$timing == "lt") tm[chk] >= d$T0[chk] else tm[chk] > d$T0[chk]
    data.table(var = cv$var, timing = cv$timing, n_checked = sum(chk), n_violations = sum(viol),
               ok = name_ok && nzchar(cv$window) && sum(viol) == 0L,
               rule = if (cv$timing == "lt") "max timestamp < T0" else "max timestamp <= T0")
  }))
}

#' Règle des manquants, calculée une fois sur la population de référence (B)
missing_rule_v4 <- function(d) {
  rbindlist(lapply(seq_len(nrow(COVARIATES_V4)), function(i) {
    v <- COVARIATES_V4$var[i]; x <- d[[v]]
    pm <- 100 * mean(is.na(x))
    data.table(var = v, label = COVARIATES_V4$label[i], pct_missing = pm,
               pct_missing_ptz = 100 * mean(is.na(x[d$treatment == "PTZ"])),
               pct_missing_meropenem = 100 * mean(is.na(x[d$treatment == "meropenem"])),
               decision = fcase(uniqueN(x[!is.na(x)]) < 2, "excluded (no variation in the population)",
                                pm > 50, "excluded (>50% missing)",
                                pm >= 5, "kept: median/mode imputation + missingness indicator",
                                pm > 0, "kept: median/mode imputation, no indicator (<5% missing)",
                                default = "kept: complete"))
  }))
}

# -----------------------------------------------------------------------
# Matrice de design : ajustée sur un jeu de référence (dérivation ou cohorte
# entière), appliquée telle quelle à un autre jeu (test). Continues :
# imputation par la médiane, splines naturelles (3 ddl) dont les nœuds sont
# fixés sur le jeu de référence ; binaires : mode ; catégorielles : niveaux
# du jeu de référence (référence = premier niveau trié).
# -----------------------------------------------------------------------
prep_fit_v4 <- function(ref, spec, df = 3) {
  kept <- spec[!grepl("^excluded", decision)]
  vars <- kept$var; type <- setNames(COVARIATES_V4$type, COVARIATES_V4$var)[vars]
  ind <- kept[grepl("indicator", decision) & !grepl("no indicator", decision), var]
  imp <- lapply(vars, function(v) { x <- ref[[v]]
    if (type[[v]] == "cont") stats::median(x, na.rm = TRUE)
    else { tb <- table(x); names(tb)[which.max(tb)] } })
  names(imp) <- vars
  # nœuds intérieurs aux quantiles ; valeurs répétées (scores discrets très
  # concentrés, p. ex. Charlson = 0) : nœuds dédoublonnés, éventuellement aucun (linéaire)
  knots <- lapply(vars[type[vars] == "cont"], function(v) {
    x <- ref[[v]]; x[is.na(x)] <- imp[[v]]
    bd <- range(x); k <- unique(stats::quantile(x, seq_len(df - 1) / df, names = FALSE))
    list(knots = k[k > bd[1] & k < bd[2]], boundary = bd) })
  names(knots) <- vars[type[vars] == "cont"]
  levels <- lapply(vars[type[vars] == "cat"], function(v) sort(unique(as.character(ref[[v]]))))
  names(levels) <- vars[type[vars] == "cat"]
  list(vars = vars, type = type, impute = imp, indicators = ind, knots = knots, levels = levels, df = df)
}

#' @param splines FALSE : continues brutes (imputées) — pour les arbres
prep_apply_v4 <- function(prep, d, splines = TRUE) {
  mats <- list()
  for (v in prep$vars) {
    x <- d[[v]]; tp <- prep$type[[v]]
    if (tp == "cont") {
      x <- as.numeric(x); x[is.na(x)] <- prep$impute[[v]]
      if (splines) {
        k <- prep$knots[[v]]
        b <- splines::ns(pmin(pmax(x, k$boundary[1]), k$boundary[2]), knots = k$knots, Boundary.knots = k$boundary)
        mats[[v]] <- matrix(as.numeric(b), nrow = length(x), dimnames = list(NULL, paste0(v, "_ns", seq_len(ncol(b)))))
      } else mats[[v]] <- matrix(x, ncol = 1, dimnames = list(NULL, v))
    } else if (tp == "bin") {
      x <- as.numeric(x); x[is.na(x)] <- as.numeric(prep$impute[[v]])
      mats[[v]] <- matrix(x, ncol = 1, dimnames = list(NULL, v))
    } else {
      x <- as.character(x); x[is.na(x)] <- prep$impute[[v]]
      lv <- prep$levels[[v]][-1]
      mats[[v]] <- matrix(vapply(lv, function(l) as.numeric(x == l), numeric(length(x))), nrow = length(x),
                          dimnames = list(NULL, paste0(v, "_", gsub("[^A-Za-z0-9]", "", lv))))
    }
  }
  for (v in prep$indicators) mats[[paste0(v, "_missing")]] <- matrix(as.numeric(is.na(d[[v]])), ncol = 1,
                                                                      dimnames = list(NULL, paste0(v, "_missing")))
  X <- do.call(cbind, mats); storage.mode(X) <- "double"
  attr(X, "dimnames") <- list(NULL, colnames(X))
  X
}
