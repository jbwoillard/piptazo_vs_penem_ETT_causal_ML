# =============================================================================
# v4_10_outcomes.R — Outcomes secondaires (cohorte entière, exploratoires) et
#   Table 3 (docs/v4_focus_plan.md §7, Phase 3)
# =============================================================================
# Hiérarchie : un seul primaire (AKI-J7, test). Secondaires sans p-value ni
# correction de multiplicité (la multiplicité est contrôlée par la hiérarchie).

SECONDARY_OUTCOMES_V4 <- data.table(
  outcome = c("aki_stage23_d7", "aki_or_death_d7", "death_inhosp", "aki_persistent_48h", "creat_change_peak_d7", "bun_change_peak_d7"),
  label = c("Stage 2-3 AKI by day 7", "AKI or death by day 7", "In-hospital mortality", "Persistent AKI (>=48 h)",
            "Change in creatinine, baseline to peak by day 7 (mg/dL)", "Change in blood urea nitrogen, baseline to peak by day 7 (mg/dL)"),
  type = c("binary", "binary", "binary", "binary", "continuous", "continuous"),
  definition = c(
    "Maximum KDIGO stage >=2 in (T0; T0 + 7 days] (strict creatinine definition; kidney replacement therapy = stage 3)",
    "AKI by day 7 or death within 7 days of T0",
    "Death during the index hospitalization",
    "Among AKI by day 7: first creatinine >=48 h after AKI onset still >=1.5 x baseline or >=baseline + 0.3 mg/dL; no AKI = 0; AKI without a creatinine >=48 h later = not evaluable",
    "Peak creatinine in (T0; T0 + 7 days] minus baseline (minimum over [T0 - 7 days; T0])",
    "Peak blood urea nitrogen in (T0; T0 + 7 days] minus baseline (minimum over [T0 - 7 days; T0]); patients with a value on both sides"))

#' Urée [T0 - 7 j ; T0 + 7 j] (labevents 51006), lecture unique mise en cache
extract_bun_window_v4 <- function(key) {
  x <- .cache_v4("bun_window_long_v4.rds", {
    r <- .duckdb_window_query(MIMIC_V4("hosp", "labevents"), 51006L, .windows_v4(key, 7 * 24, 7 * 24),
                              c("subject_id", "hadm_id", "charttime", "valuenum"))
    r[, `:=`(subject_id = as.integer(subject_id), hadm_id = as.integer(hadm_id), charttime = as.POSIXct(charttime, tz = "UTC"))]
    r[!is.na(valuenum)]
  })
  x <- merge(x, key[, .(subject_id, hadm_id, T0)], by = c("subject_id", "hadm_id"))
  x <- x[.in_range_v4(valuenum, "bun")]
  base <- x[charttime <= T0 & charttime >= T0 - 7 * 86400, .(bun_baseline_min7d = min(valuenum)), by = hadm_id]
  peak <- x[charttime > T0 & charttime <= T0 + 7 * 86400, .(bun_peak_d7 = max(valuenum)), by = hadm_id]
  out <- Reduce(function(a, b) merge(a, b, by = "hadm_id", all.x = TRUE), list(key[, .(hadm_id)], base, peak))
  out[, bun_change_peak_d7 := bun_peak_d7 - bun_baseline_min7d]
  out
}

#' Outcomes secondaires pour `pop` (lignes de master_v32)
build_secondary_outcomes_v4 <- function(pop, creat_dt) {
  key <- pop[, .(subject_id, hadm_id, T0)]
  o <- pop[, .(hadm_id, aki_d7_v31, aki_stage23_d7 = aki_stage2_d7_v31,
               aki_or_death_d7 = as.integer(aki_d7_v31 == 1L | death_7d == 1L),
               death_inhosp = as.integer(!is.na(deathtime)),
               aki_persistent_48h = aki_persistent_48h_v31, baseline_creat_min7d)]
  cr <- merge(creat_dt[, .(subject_id, hadm_id, charttime, creat_mgdl)], key, by = c("subject_id", "hadm_id"))
  pk <- cr[charttime > T0 & charttime <= T0 + 7 * 86400, .(creat_peak_d7 = max(creat_mgdl)), by = hadm_id]
  o <- merge(o, pk, by = "hadm_id", all.x = TRUE)
  o[, creat_change_peak_d7 := creat_peak_d7 - baseline_creat_min7d]
  o <- merge(o, extract_bun_window_v4(key), by = "hadm_id", all.x = TRUE)
  o[, baseline_creat_min7d := NULL]   # déjà parmi les covariables : évite la collision de noms à la fusion
  setkey(o, hadm_id)
  o
}

#' Table 3 : primaire (test), primaire sur la cohorte entière, secondaires.
#' Tout est lu dans results_master_v4.
table3_v4 <- function(rm) {
  ids <- c("B_test_primary", "B_full_secondary", paste0("B_full_sec_", SECONDARY_OUTCOMES_V4$outcome))
  lab <- c("AKI by day 7 (primary analysis, held-out test set)", "AKI by day 7 (secondary analysis, full cohort)",
           paste0(SECONDARY_OUTCOMES_V4$label, " (exploratory, full cohort)"))
  rbindlist(lapply(seq_along(ids), function(i) {
    r <- rm[analysis_id == ids[i]]; stopifnot(nrow(r) == 1)
    cont <- is.na(r$events_ptz)
    data.table(Outcome = lab[i], N = format(r$n, big.mark = ","),
               `PTZ, observed` = if (cont) sprintf("mean %.2f (n = %s)", r$crude_risk_ptz, format(r$n_ptz, big.mark = ",")) else sprintf("%d/%s (%.1f%%)", r$events_ptz, format(r$n_ptz, big.mark = ","), 100 * r$crude_risk_ptz),
               `Meropenem, observed` = if (cont) sprintf("mean %.2f (n = %s)", r$crude_risk_mero, format(r$n_mero, big.mark = ",")) else sprintf("%d/%s (%.1f%%)", r$events_mero, format(r$n_mero, big.mark = ","), 100 * r$crude_risk_mero),
               `PTZ, DR-adjusted` = if (cont) sprintf("%.2f", r$risk_ptz) else sprintf("%.1f%%", 100 * r$risk_ptz),
               `Meropenem, DR-adjusted` = if (cont) sprintf("%.2f", r$risk_mero) else sprintf("%.1f%%", 100 * r$risk_mero),
               `DR ATE [95% CI]` = if (cont) sprintf("%+.2f mg/dL [%.2f; %.2f]", r$rd, r$rd_lo, r$rd_hi) else sprintf("%+.1f percentage points [%.1f; %.1f]", 100 * r$rd, 100 * r$rd_lo, 100 * r$rd_hi))
  }))
}
