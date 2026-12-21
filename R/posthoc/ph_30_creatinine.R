# =============================================================================
# ph_30_creatinine.R — Analyse 3 : fréquence des dosages de créatinine par bras
#   (descriptif, biais de détection ; post hoc, hors SAP)
# =============================================================================
# Fenêtre = celle de l'outcome principal de chaque base.
#  - MIMIC-IV (aki_d7_v31, compute_kdigo_v31 / kdigo_measurements_v31) : dosages
#    de creatinine_all.rds rattachés à l'hospitalisation (hadm_id) avec
#    0 < t <= 168 h. Le calcul de l'outcome n'applique pas d'autre borne : ce qui
#    arrête l'observation avant J7 est la fin de l'hospitalisation (sortie ou
#    décès), puisque seuls les dosages de l'hospitalisation sont rattachés.
#    Durée de suivi = min(T0 + 7 j, dischtime, deathtime) - T0.
#  - eICU (aki_icu7, build_outcomes_eicu) : dosages avec t0 < offset <=
#    min(t0 + 7 j, sortie de réa), valeurs 0,1-25 mg/dL (même filtre que l'outcome).
# Décompte : dosages strictement après T0 jusqu'à la fin du suivi incluse,
# doublons de même horodatage exclus.

creat_counts_mimic_ph <- function() {
  master <- readRDS(MASTER_V32_PATH)
  dM <- readRDS(DERIN_V4("covariates_B_v4.rds"))[, .(hadm_id, treatment)]
  key <- merge(dM, master[, .(subject_id, hadm_id, T0, dischtime, deathtime)], by = "hadm_id")
  stopifnot(nrow(key) == nrow(dM))
  cr <- readRDS(CREAT_PATH)[, .(subject_id, hadm_id, charttime, creat_mgdl)]
  cr <- merge(cr[!is.na(creat_mgdl)], key[, .(subject_id, hadm_id, T0)], by = c("subject_id", "hadm_id"))
  cr[, t := as.numeric(difftime(charttime, T0, units = "hours"))]
  cr <- unique(cr[t > 0 & t <= 168, .(hadm_id, t)])
  key[, fu_h := pmin(168, as.numeric(difftime(pmin(dischtime, fcoalesce(deathtime, dischtime), na.rm = TRUE), T0, units = "hours")), na.rm = TRUE)]
  # IPW de l'analyse principale MIMIC (B_full_secondary, +8,9 : outcome du X-learner sélectionné + PS ridge hors pli,
  # colonne e de full_crossfit_predictions_v4.rds ; aipw_scores_v4 avec ce PS reproduit exactement rd = 0,08859397)
  v <- readRDS(DERIN_V4("full_crossfit_predictions_v4.rds"))
  key[, e := v$e[match(hadm_id, v$hadm_id)]]
  list(key = key[, .(id = hadm_id, treatment, fu_h, e)], cr = cr[, .(id = hadm_id, t)], db = "MIMIC-IV population B")
}

creat_counts_eicu_ph <- function() {
  stopifnot(EICU_UNLOCKED())
  sc <- readRDS(DAT_E("eicu_primary_scores.rds")); oc <- readRDS(DAT_E("outcomes_locked.rds")); de <- readRDS(DAT_E("covariates_eicu.rds"))
  key <- merge(sc[, .(patientunitstayid, treatment, e)], oc[, .(patientunitstayid, follow_up_h)], by = "patientunitstayid")
  key <- merge(key, de[, .(patientunitstayid, t0)], by = "patientunitstayid"); stopifnot(nrow(key) == nrow(sc))
  cr <- eicu_query("SELECT l.patientunitstayid, l.labresultoffset, l.labresult FROM {lab} l JOIN k ON l.patientunitstayid = k.patientunitstayid
                    WHERE l.labname = 'creatinine' AND l.labresult IS NOT NULL AND l.labresultoffset > k.t0 AND l.labresultoffset <= k.t0 + 10080",
                   register = list(k = key[, .(patientunitstayid, t0)]))
  cr <- cr[labresult >= 0.1 & labresult <= 25]
  cr <- merge(cr, key[, .(patientunitstayid, t0, follow_up_h)], by = "patientunitstayid")
  cr[, t := (labresultoffset - t0) / 60]
  cr <- unique(cr[t > 0 & t <= follow_up_h + 1e-9, .(id = patientunitstayid, t)])
  list(key = key[, .(id = patientunitstayid, treatment, fu_h = follow_up_h, e)], cr = cr, db = "eICU primary population")
}

#' Indicateurs par patient (en mémoire seulement), puis agrégats par bras
creat_table_ph <- function(L) {
  k <- copy(L$key)
  a <- L$cr[, .(n_creat = .N, t_first = min(t), any48 = any(t <= 48)), by = id]
  k <- merge(k, a, by = "id", all.x = TRUE)
  k[is.na(n_creat), `:=`(n_creat = 0L, any48 = FALSE)]
  k[, `:=`(fu_d = fu_h / 24, per_day = fifelse(fu_h > 0, n_creat / (fu_h / 24), NA_real_), none = n_creat == 0L)]
  k[, arm := fifelse(treatment == "PTZ", "PTZ", "meropenem")]
  ec <- pmin(pmax(k$e, PS_CLIP_V4[1]), PS_CLIP_V4[2]); k[, ipw := fifelse(arm == "PTZ", 1 / ec, 1 / (1 - ec))]
  arms <- c("PTZ", "meropenem")
  rows <- list()
  add <- function(ind, type, f_txt, f_num) {
    v <- lapply(arms, function(ar) k[arm == ar]); txt <- vapply(v, f_txt, character(1)); num <- vapply(v, f_num, numeric(1))
    rows[[length(rows) + 1]] <<- data.table(database = L$db, indicator = ind, statistic = type, PTZ = txt[1], meropenem = txt[2],
                                            difference_ptz_minus_meropenem = if (!any(grepl("<|>", txt)) && ind != "Patients") num[1] - num[2] else NA_real_)
  }
  med <- function(col) function(x) med_iqr_ph(x[[col]]); medn <- function(col) function(x) stats::median(x[[col]], na.rm = TRUE)
  add("Patients", "n", function(x) if (nrow(x) < SMALL_CELL_PH) "< 10" else as.character(nrow(x)), function(x) nrow(x))
  add("Creatinine measurements in the follow-up window", "median [IQR]", med("n_creat"), medn("n_creat"))
  add("Creatinine measurements per day of follow-up", "median [IQR]", med("per_day"), medn("per_day"))
  add("At least one measurement within 48 h after T0", "%", function(x) pct_cell_ph(sum(x$any48), nrow(x)), function(x) 100 * mean(x$any48))
  add("No measurement in the follow-up window", "%", function(x) pct_cell_ph(sum(x$none), nrow(x)), function(x) 100 * mean(x$none))
  add("Time to first measurement after T0, h (patients with >= 1)", "median [IQR]", function(x) med_iqr_ph(x$t_first[!x$none]), function(x) stats::median(x$t_first[!x$none]))
  add("Follow-up, days", "median [IQR]", med("fu_d"), medn("fu_d"))
  wm <- function(col) function(x) formatC(stats::weighted.mean(as.numeric(x[[col]]), x$ipw, na.rm = TRUE) * (if (col %in% c("any48", "none")) 100 else 1), format = "f", digits = 2)
  wn <- function(col) function(x) stats::weighted.mean(as.numeric(x[[col]]), x$ipw, na.rm = TRUE) * (if (col %in% c("any48", "none")) 100 else 1)
  add("IPW-weighted: creatinine measurements in the window", "weighted mean", wm("n_creat"), wn("n_creat"))
  add("IPW-weighted: creatinine measurements per day", "weighted mean", wm("per_day"), wn("per_day"))
  wp <- function(col) function(x) { k <- sum(x[[col]]); n <- nrow(x); if (pct_cell_ph(k, n) %like% "<|>") pct_cell_ph(k, n) else wm(col)(x) }
  add("IPW-weighted: at least one measurement within 48 h", "weighted %", wp("any48"), wn("any48"))
  add("IPW-weighted: no measurement in the window", "weighted %", wp("none"), wn("none"))
  add("IPW-weighted: follow-up, days", "weighted mean", wm("fu_d"), wn("fu_d"))
  # fréquences cachées : le nombre de patients sans dosage (< 10 éventuel) est vérifié
  attr_small <- k[, .(n = .N, n_none = sum(none), n_any48 = sum(any48)), by = arm]
  out <- rbindlist(rows); attr(out, "counts") <- attr_small; out
}
