# =============================================================================
# 40_outcomes_v3.R — Batterie d'outcomes v3 (§3.1) + correction de cohérence
#   avec la baseline créatinine min-7j (§2.1)
# =============================================================================
# IMPORTANT : la Phase B a changé la baseline créatinine utilisée comme
# CONFONDANT et comme critère d'exclusion (aki_at_t0), mais outcome_primary
# (AKI à J7, hérité du cache v2) était encore calculé contre l'ANCIENNE
# baseline ("closest to T0", R/07_define_outcomes.R v2). Incohérence
# méthodologique : le critère KDIGO x1.5 de l'OUTCOME doit être évalué
# contre la MÊME baseline (min-7j) que celle utilisée pour définir l'AKI à
# T0. Corrigé ici : tous les horizons (D2/D3/D7/D14/D30), les stades, la
# persistance (48h ET 72h, la 72h est nouvelle) et la récupération à J14
# sont recalculés contre baseline_creat_min7d.
# [publication] Fichier réduit aux définitions utilisées par run_upstream.R (1 sur 5).

#' RRT sur une fenêtre paramétrable (v2 n'avait que rrt_7d)
extract_rrt_window_v3 <- function(tbl_paths, cohort, window_days = 30) {
  paths <- tbl_paths$paths
  if (is.na(paths[["procedureevents"]])) {
    message("[40_outcomes_v3] procedureevents indisponible — rrt_", window_days, "d ignoré")
    return(cohort[, .(subject_id, hadm_id, rrt = 0L)][, setnames(.SD, "rrt", paste0("rrt_", window_days, "d"))])
  }
  pe <- read_mimic_table(paths[["procedureevents"]],
                          col_select = c("subject_id", "hadm_id", "itemid", "starttime"))
  rrt_item_ids <- c(225441L, 225802L, 225803L, 225805L, 225809L, 225955L, 226118L, 227290L)
  rrt_pe <- pe[itemid %in% rrt_item_ids]
  rrt_pe[, starttime := lubridate::ymd_hms(starttime, quiet = TRUE)]
  rrt_pe[, subject_id := as.integer(subject_id)]
  rrt_pe[, hadm_id := as.integer(hadm_id)]

  rrt_t0 <- merge(rrt_pe, cohort[, .(subject_id, hadm_id, T0)],
                   by = c("subject_id", "hadm_id"), all = FALSE, allow.cartesian = TRUE)
  col_name <- paste0("rrt_", window_days, "d")
  rrt_win <- rrt_t0[!is.na(starttime) & !is.na(T0) & starttime >= T0 &
                       starttime <= T0 + window_days * 24 * 3600,
                     .(flag = 1L), by = .(subject_id, hadm_id)]
  setnames(rrt_win, "flag", col_name)
  result <- merge(cohort[, .(subject_id, hadm_id)], rrt_win, by = c("subject_id", "hadm_id"), all.x = TRUE)
  result[is.na(get(col_name)), (col_name) := 0L]
  message("[40_outcomes_v3] ", col_name, " : ", sum(result[[col_name]]), " événements")
  result
}

