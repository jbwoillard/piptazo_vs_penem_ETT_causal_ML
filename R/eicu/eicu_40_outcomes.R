# =============================================================================
# eicu_40_outcomes.R — Phase 4 : déverrouillage (journal horodaté) et
#   construction des outcomes eICU (docs/eicu_plan.md, Phase 4 ; SAP v0.2 B2)
# =============================================================================
# Exécuté seulement avec EICU_UNLOCK=1. Le journal est écrit AVANT toute
# lecture d'outcome ; un second déverrouillage est refusé (les analyses
# suivantes relisent data_eicu/outcomes_locked.rds).

DECISION_RULE_EICU <- paste("SAP section 6.2 (unchanged in v0.2): replicated if the 95% confidence intervals of the adjusted Qini coefficient and of the AUTOC",
                            "both exclude 0 with positive estimates; not replicated if both include 0; otherwise inconclusive. Calibration slope reported as supporting evidence.")
PRIMARY_POPULATION_EICU <- "Hospitals with at least one initiator of each drug (SAP v0.2 B3)"

unblind_eicu <- function(osf = Sys.getenv("EICU_OSF", "SAP registered on OSF, doi:10.17605/OSF.IO/CE7KV")) {
  lf <- LOG_E("unblinding_log.txt")
  if (file.exists(lf)) stop("[eicu] outcomes already unblinded (", lf, "); analyses must read ", DAT_E("outcomes_locked.rds"))
  if (Sys.getenv("EICU_UNLOCK") != "1") stop("[eicu] EICU_UNLOCK=1 is required to unblind")
  de <- readRDS(DAT_E("covariates_eicu.rds"))
  sap_commit <- system2("git", c("log", "-1", shQuote("--format=%h %ci"), "--", "docs/SAP_external_validation_eICU.md"), stdout = TRUE)
  frz <- fread(OUT(FROZEN_REL("SHA256SUMS.csv")))
  ids <- tempfile(); writeLines(as.character(sort(de$patientunitstayid)), ids)
  lines <- c(paste0("UNBLINDING | ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             paste0("OSF | ", osf),
             paste0("SAP amendment v0.2 | git commit ", sap_commit, " (dated before unblinding; to be uploaded to OSF as an amendment)"),
             paste0("DECISION RULE | ", DECISION_RULE_EICU),
             paste0("PRIMARY POPULATION | ", PRIMARY_POPULATION_EICU),
             paste0("PATIENTS | n=", nrow(de), " | md5(patientunitstayid)=", unname(tools::md5sum(ids))),
             paste0("FROZEN | ", frz$file, " | sha256=", frz$sha256, " | verified=", vapply(OUT(frz$file), sha256_file, character(1)) == frz$sha256))
  writeLines(lines, lf)
  invisible(lines)
}

#' Outcomes eICU : AKI KDIGO stricte dans (T0 ; min(T0 + 7 j, sortie de réa)],
#' dialyse = stade 3 ; secondaires ; durée d'observation
build_outcomes_eicu <- function(de) {
  stopifnot(EICU_UNLOCKED())
  key <- de[, .(patientunitstayid, t0)]
  p <- eicu_query("SELECT patientunitstayid, unitdischargeoffset, unitdischargestatus, hospitaldischargeoffset, hospitaldischargestatus FROM {patient}")
  p <- merge(key, p, by = "patientunitstayid")
  p[, end_min := pmin(t0 + 7 * 1440, unitdischargeoffset)]
  cr <- eicu_query("SELECT l.patientunitstayid, l.labresultoffset, l.labresult FROM {lab} l JOIN k ON l.patientunitstayid = k.patientunitstayid
                    WHERE l.labname = 'creatinine' AND l.labresult IS NOT NULL AND l.labresultoffset >= k.t0 - 2880 AND l.labresultoffset <= k.t0 + 10080",
                   register = list(k = key), lab_pre_t0 = FALSE)
  cr <- cr[labresult >= 0.1 & labresult <= 25]
  bu <- eicu_query("SELECT l.patientunitstayid, l.labresultoffset, l.labresult FROM {lab} l JOIN k ON l.patientunitstayid = k.patientunitstayid
                    WHERE l.labname = 'BUN' AND l.labresult IS NOT NULL AND l.labresultoffset > k.t0 AND l.labresultoffset <= k.t0 + 10080", register = list(k = key))
  dia <- eicu_query("SELECT t.patientunitstayid, min(t.treatmentoffset) AS t_dial FROM {treatment} t JOIN k ON t.patientunitstayid = k.patientunitstayid
                     WHERE t.treatmentoffset > k.t0 AND regexp_matches(lower(t.treatmentstring), 'renal\\|dialysis\\|(hemodialysis|c v v h|peritoneal dialysis|ultrafiltration)')
                     GROUP BY 1", register = list(k = key))
  # KDIGO stricte (fonctions testées de 55_) sur un axe temporel factice : origine + offset (minutes)
  org <- as.POSIXct("2000-01-01", tz = "UTC")
  crt <- cr[, .(subject_id = patientunitstayid, hadm_id = patientunitstayid, charttime = org + labresultoffset * 60, creat_mgdl = labresult)]
  coh <- de[, .(subject_id = patientunitstayid, hadm_id = patientunitstayid, T0 = org + t0 * 60, baseline_creat_min7d)]
  m <- kdigo_measurements_v31(crt, coh, 7 * 24)
  m <- merge(m, p[, .(hadm_id = patientunitstayid, end_h = (end_min - t0) / 60)], by = "hadm_id")[t <= end_h]
  agg <- m[, .(n_creat_post = .N, aki_crit = as.integer(any(abs_crit == 1L | rel_crit == 1L)), stage_cr = max(stage),
               t_first_aki_h = if (any(abs_crit == 1L | rel_crit == 1L)) min(t[abs_crit == 1L | rel_crit == 1L]) else NA_real_,
               creat_peak = max(creat_mgdl)), by = .(patientunitstayid = hadm_id)]
  o <- merge(p, agg, by = "patientunitstayid", all.x = TRUE)
  o <- merge(o, dia, by = "patientunitstayid", all.x = TRUE)
  o[, dialysis_fu := as.integer(!is.na(t_dial) & t_dial <= end_min)]
  o[, follow_up_h := (end_min - t0) / 60]
  o[, evaluable := (!is.na(n_creat_post) & n_creat_post > 0) | dialysis_fu == 1L]
  o[, aki_icu7 := fifelse(evaluable, as.integer(aki_crit %in% 1L | dialysis_fu == 1L), NA_integer_)]
  o[, aki_stage23_icu7 := fifelse(evaluable, as.integer(pmax(fcoalesce(stage_cr, 0L), 3L * dialysis_fu) >= 2L), NA_integer_)]
  o[dialysis_fu == 1L & (is.na(t_first_aki_h) | (t_dial - t0) / 60 < t_first_aki_h), t_first_aki_h := (t_dial - t0) / 60]
  # AKI persistante >= 48 h (règle MIMIC : première créatinine >= 48 h après le début, encore au-dessus des seuils), dans la fenêtre observée
  ps <- merge(cr[, .(patientunitstayid, labresultoffset, labresult)], o[aki_icu7 == 1L, .(patientunitstayid, t0, t_first_aki_h, end_min)], by = "patientunitstayid")
  ps <- merge(ps, de[, .(patientunitstayid, baseline_creat_min7d)], by = "patientunitstayid")
  ps <- ps[(labresultoffset - t0) / 60 >= t_first_aki_h + 48 & labresultoffset <= end_min][order(patientunitstayid, labresultoffset)][, .SD[1], by = patientunitstayid]
  ps[, persist := as.integer(labresult >= 1.5 * baseline_creat_min7d - 1e-9 | labresult - baseline_creat_min7d >= 0.3 - 1e-9)]
  o <- merge(o, ps[, .(patientunitstayid, persist)], by = "patientunitstayid", all.x = TRUE)
  o[, aki_persistent_48h := fcase(is.na(aki_icu7), NA_integer_, aki_icu7 == 0L, 0L, !is.na(persist), persist, default = NA_integer_)]
  o <- merge(o, de[, .(patientunitstayid, baseline_creat_min7d, lab_bun)], by = "patientunitstayid")
  o[, creat_change_peak := fifelse(!is.na(creat_peak), creat_peak - baseline_creat_min7d, NA_real_)]
  bp <- merge(bu, o[, .(patientunitstayid, end_min)], by = "patientunitstayid")[labresultoffset <= end_min, .(bun_peak = max(labresult)), by = patientunitstayid]
  o <- merge(o, bp, by = "patientunitstayid", all.x = TRUE)
  o[, bun_change_peak := bun_peak - lab_bun]
  o[, death_inhosp := as.integer(hospitaldischargestatus == "Expired")]
  o[, discharged_alive_before_d7 := as.integer(unitdischargeoffset < t0 + 7 * 1440 & unitdischargestatus == "Alive")]
  o[, censored_icu := as.integer(discharged_alive_before_d7 == 1L & !(aki_icu7 %in% 1L))]
  o[, .(patientunitstayid, follow_up_h, discharged_alive_before_d7, censored_icu, evaluable, n_creat_post, aki_icu7, aki_stage23_icu7, t_first_aki_h,
        aki_persistent_48h, creat_change_peak, bun_change_peak, death_inhosp, dialysis_fu)]
}

#' MIMIC-IV, patients en réa à T0 : même définition censurée à la sortie de réa
mimic_icu_censored_outcome <- function(dM, master, creat, transfers) {
  icu <- merge(transfers[grepl("^ICU", group_service_v31(careunit)), .(hadm_id, intime, outtime)], dM[icu_at_t0 == 1L, .(hadm_id, T0)], by = "hadm_id")
  icu <- icu[intime <= T0 & (is.na(outtime) | outtime >= T0)][order(hadm_id, -intime)][, .SD[1], by = hadm_id]
  icu[, end_h := pmin(168, as.numeric(difftime(fcoalesce(outtime, T0 + 7 * 86400), T0, units = "hours")))]
  coh <- master[J(icu$hadm_id), .(subject_id, hadm_id, T0, baseline_creat_min7d, rrt_first_h)]
  m <- merge(kdigo_measurements_v31(creat, coh, 168), icu[, .(hadm_id, end_h)], by = "hadm_id")[t <= end_h]
  agg <- m[, .(n_post = .N, crit = as.integer(any(abs_crit == 1L | rel_crit == 1L))), by = hadm_id]
  o <- merge(merge(coh, icu[, .(hadm_id, end_h)], by = "hadm_id"), agg, by = "hadm_id", all.x = TRUE)
  o[, dial := !is.na(rrt_first_h) & rrt_first_h > 0 & rrt_first_h <= end_h]
  o[, aki_icu7 := fifelse((!is.na(n_post) & n_post > 0) | dial, as.integer(crit %in% 1L | dial), NA_integer_)]
  o[, .(hadm_id, aki_icu7, follow_up_h = end_h)]
}
