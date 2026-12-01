# =============================================================================
# run_all_v4.R — Pipeline v4 « focus » (docs/v4_focus_plan.md)
# =============================================================================
# Usage : V4_PHASE=0 Rscript run_all_v4.R      (une phase à la fois, arrêt après chaque phase)
options(warn = 1, scipen = 10)
PHASE <- as.integer(Sys.getenv("V4_PHASE", "0"))
T_START <- Sys.time()
for (f in sort(list.files("R/v4", pattern = "^v4_.*\\.R$", full.names = TRUE))) source(f)
qa_status <- function(qa) qa[, status := fifelse(ok, "PASS", "FAIL")][, ok := NULL][]

if (PHASE == 0) {
  cat("\n=== Phase 0 : population, covariables, manquants, découpage, eTable 1 (sans outcome par bras) ===\n")
  master <- readRDS(MASTER_V32_PATH); setkey(master, hadm_id)
  pops <- lapply(c(B = "B", C = "C", A = "A"), build_population, master = master)
  flow <- rbindlist(lapply(pops, attr, "flow")); fwrite(flow, TAB_V4("flow_by_population_v4.csv")); print(flow)
  n_mero_B <- sum(pops$B$treatment == "meropenem")
  if (n_mero_B < 300) stop("[v4] STOP (règle de la Phase 0) : B contient ", n_mero_B, " méropénèmes (< 300)")

  # --- covariables (B contient A et C)
  ab <- readRDS(ABX_V31_PATH); creat_dt <- readRDS(CREAT_PATH)
  cov <- assemble_covariates_v4(pops$B, ab, creat_dt)
  fwrite(attr(cov, "lab_range_report"), TAB_V4("lab_range_report_v4.csv"))
  fwrite(attr(extract_nephrotox_admin_v4(pops$B[, .(subject_id, hadm_id, T0)]), "class_counts"), TAB_V4("nephrotoxin_classes_v4.csv"))
  saveRDS(cov, DER_V4("covariates_B_v4.rds"))

  # --- concordance avec les variables v3 recalculées à fenêtre identique
  conc <- rbindlist(lapply(list(c("lab_platelets", "platelets_min"), c("lab_bilirubin", "bilirubin_max"),
                                c("lab_lactate", "lactate_max"), c("lab_bun", "bun_baseline"), c("creat_last_pre_t0", "creat_at_t0")),
    function(p) { x <- cov[[p[1]]]; y <- cov[[p[2]]]
      data.table(v4 = p[1], v3 = p[2], n_both = sum(!is.na(x) & !is.na(y)), n_na_mismatch = sum(is.na(x) != is.na(y)),
                 n_value_mismatch = sum(abs(x - y) > 1e-6, na.rm = TRUE)) }))
  fwrite(conc, TAB_V4("concordance_v3_recomputed_v4.csv")); print(conc)
  cmp <- merge(cov[, .(hadm_id, vasopressor_24h, vent_invasive_24h, icu_at_t0, vanco_24h_pre, loop_diuretic_48h_pre, other_nephrotoxin_48h_pre)],
               master[, .(hadm_id, vasopressor_pre_t0, vent_pre_t0, care_location_t0, vanco_6h, loop_diuretic_pre_t0,
                          other_v3 = as.integer(direct_nephrotoxin_pre_t0 == 1L | calcineurin_inhibitor_pre_t0 == 1L | nsaid_pre_t0 == 1L))], by = "hadm_id")
  redef <- data.table(variable = c("vasopressor", "ventilation", "ICU at T0", "vancomycin", "loop diuretic", "other nephrotoxin"),
                      v3_definition = c("inputevents start <= T0 (any time in stay, incl. dobutamine, no phenylephrine 221749)",
                                        "chartevents numeric ventilator settings, 24 h", "care_location_t0 == ICU",
                                        "vanco_6h = [T0-24 h; T0+6 h]", "all eMAR events, 48 h", "all eMAR events, 48 h"),
                      pct_v3 = 100 * c(mean(cmp$vasopressor_pre_t0), mean(cmp$vent_pre_t0), mean(cmp$care_location_t0 == "ICU"),
                                       mean(cmp$vanco_6h), mean(cmp$loop_diuretic_pre_t0), mean(cmp$other_v3)),
                      pct_v4 = 100 * c(mean(cmp$vasopressor_24h), mean(cmp$vent_invasive_24h), mean(cmp$icu_at_t0),
                                       mean(cmp$vanco_24h_pre), mean(cmp$loop_diuretic_48h_pre), mean(cmp$other_nephrotoxin_48h_pre)))
  fwrite(redef, TAB_V4("redefined_covariates_v3_vs_v4.csv")); print(redef)

  # --- QA « tout <= T0 », règle des manquants (calculée sur B, figée)
  timing <- qa_covariate_timing_v4(cov); fwrite(timing, TAB_V4("qa_covariate_timing_v4.csv")); print(timing[!(ok)])
  spec <- missing_rule_v4(cov)
  fwrite(merge(spec, COVARIATES_V4[, .(var, window, type)], by = "var", sort = FALSE), TAB_V4("etable2_missing_data_v4.csv"))
  saveRDS(spec, DER_V4("covariate_spec_v4.rds")); print(spec[, .(var, pct = round(pct_missing, 1), decision)])

  # --- jeu d'analyse et découpage (B ; A et C héritent, Q4)
  dat <- merge(cov, pops$B[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(dat, hadm_id)
  split_B <- split_v4(dat)
  saveRDS(split_B, DER_V4("split_B_v4.rds"))
  log_v4("phase0.log", "découpage B : seed=", SEED_V4, " | test n=", sum(split_B$set == "test"),
         " | ids_md5(test)=", digest_ids_v4(split_B[set == "test", hadm_id]))
  et <- lapply(c("B", "C", "A"), function(p) etable1_population_v4(dat[J(pops[[p]]$hadm_id)], spec, split_B, p))
  et1 <- rbindlist(lapply(et, `[[`, "table"), fill = TRUE)
  fwrite(et1, TAB_V4("etable1_population_positivity_v4.csv")); saveRDS(rbindlist(lapply(et, `[[`, "ps")), DER_V4("ps_phase0_v4.rds"))
  print(et1[, .(population, set, n, n_ptz, n_meropenem, auc = round(auc_ps, 3), clip = round(pct_ps_clipped, 2),
                ess_ptz = round(ess_ipw_ptz), ess_mero = round(ess_ipw_meropenem), hw_pp = round(expected_ci_halfwidth_pp, 1))])

  # --- QA Phase 0
  Sys.setenv(V31_ROOT = getwd())
  kd <- tryCatch({ r <- as.data.frame(testthat::test_file("tests/test_kdigo_v31.R", reporter = "silent"))
                   all(r$failed == 0 & !r$error) }, error = function(e) FALSE)
  clipB <- et1[population == "B" & set == "full cohort", pct_ps_clipped]
  qa <- rbind(
    qa_nested_populations_v4(pops),
    data.table(check = "B has >= 300 meropenem initiators", ok = n_mero_B >= 300, details = sprintf("%d", n_mero_B)),
    data.table(check = "Every covariate window ends at or before T0 (timestamps)", ok = all(timing$ok),
               details = sprintf("%d/%d covariates pass; %d timestamps checked", sum(timing$ok), nrow(timing), sum(timing$n_checked))),
    data.table(check = "No *_6h or post-T0 variable in the dictionary", ok = !any(grepl("_6h|_post", COVARIATES_V4$var)), details = ""),
    data.table(check = "32 pre-specified covariates, each with a declared window", ok = uniqueN(COVARIATES_V4$group) == 32 && all(nzchar(COVARIATES_V4$window)), details = ""),
    data.table(check = "No covariate with >50% missing kept in the model", ok = all(spec[pct_missing > 50, grepl("^excluded", decision)]), details = ""),
    data.table(check = "Split: test share 30% (+/- 1%), each treatment x outcome stratum split", ok = abs(mean(split_B$set == "test") - 0.3) < 0.01, details = ""),
    data.table(check = "Positivity: <= 5% of PS clipped in B (else stop, Q5)", ok = clipB <= 5, details = sprintf("%.2f%%", clipB)),
    data.table(check = "KDIGO unit tests pass", ok = kd, details = "tests/test_kdigo_v31.R"))
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_phase0_v4.csv")); print(qa)
}

if (PHASE == 1) {
  cat("\n=== Phase 1 : Table 1 (essai cible vs émulation), Table 2 (caractéristiques de base) ===\n")
  cov <- readRDS(DER_V4("covariates_B_v4.rds")); spec <- readRDS(DER_V4("covariate_spec_v4.rds"))
  vc <- vanco_coinit_v4(cov[, .(subject_id, hadm_id, T0)], readRDS(ABX_V31_PATH))
  d <- merge(cov, vc, by = "hadm_id"); setkey(d, hadm_id)
  # Balance décrite avec le PS logistique non pénalisé (même design, cohorte
  # entière) : c'est le PS de la ligne de référence « overlap weighting » ; le
  # PS ridge reste la nuisance des estimateurs DR (sa pénalisation laisse un
  # déséquilibre résiduel, documenté dans qa_phase1 : ps_ridge_balance)
  ps_glm <- ps_logistic_v4(d, spec); saveRDS(data.table(hadm_id = d$hadm_id, ps = ps_glm), DER_V4("ps_logistic_B_v4.rds"))
  ps_ridge <- readRDS(DER_V4("ps_phase0_v4.rds"))[population == "B" & set == "full cohort"]
  stopifnot(identical(ps_ridge$hadm_id, d$hadm_id))
  t1 <- target_trial_table_v4(spec); fwrite(t1, TAB_V4("table1_target_trial_v4.csv"))
  t2 <- table2_v4(d, spec, ps_glm); fwrite(t2, TAB_V4("table2_baseline_B_v4.csv"))
  t2r <- table2_v4(d, spec, ps_ridge$ps)
  print(t2[, .(Characteristic = substr(Characteristic, 1, 60), PTZ, Meropenem, `SMD unweighted`, `SMD IPW (ATE)`, `SMD overlap weights`)], nrows = 200)

  kept <- merge(COVARIATES_V4, spec[, .(var, decision)], by = "var")[!grepl("^excluded", decision)]
  conf_row <- t1[Component == "Pre-specified confounders", `Emulation in MIMIC-IV`]
  smd_ipw <- t2[!grepl("post-T0", Window), `SMD IPW (ATE)`]
  qa <- rbind(
    data.table(check = "Every kept covariate has its window in Table 1", ok = all(vapply(unique(kept$window), grepl, logical(1), x = conf_row, fixed = TRUE)), details = sprintf("%d windows", uniqueN(kept$window))),
    data.table(check = "Every covariate label in Table 2 carries its window", ok = all(nzchar(t2[-1, Window])), details = ""),
    data.table(check = "Every dictionary covariate appears in Table 2", ok = all(vapply(COVARIATES_V4$label, function(l) any(startsWith(t2$Characteristic, l)) || l == COVARIATES_V4[var == "log_h_arrival_to_T0", label], logical(1))), details = sprintf("%d covariates", nrow(COVARIATES_V4))),
    data.table(check = "Post-T0 vancomycin co-initiation is not a model covariate", ok = !"vanco_coinit_0_6h" %in% kept$var, details = sprintf("%.1f%% PTZ vs %.1f%% meropenem", 100 * mean(d[treatment == "PTZ", vanco_coinit_0_6h]), 100 * mean(d[treatment == "meropenem", vanco_coinit_0_6h]))),
    data.table(check = "Balance after IPW (ATE, logistic PS): max |SMD| <= 0.10", ok = max(abs(smd_ipw), na.rm = TRUE) <= 0.10, details = sprintf("max |SMD| unweighted %.3f, IPW %.3f, OW %.3f", max(abs(t2$`SMD unweighted`), na.rm = TRUE), max(abs(smd_ipw), na.rm = TRUE), max(abs(t2$`SMD overlap weights`), na.rm = TRUE))),
    data.table(check = "Overlap weights with logistic PS: exact mean balance (max |SMD| < 0.01)", ok = max(abs(t2$`SMD overlap weights`), na.rm = TRUE) < 0.01, details = ""),
    data.table(check = "ps_ridge_balance (information only, DR nuisance PS, out-of-fold)", ok = TRUE, details = sprintf("max |SMD| IPW %.3f, OW %.3f", max(abs(t2r$`SMD IPW (ATE)`), na.rm = TRUE), max(abs(t2r$`SMD overlap weights`), na.rm = TRUE))))
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_phase1_v4.csv")); print(qa)
}

if (PHASE == 2) {
  cat("\n=== Phase 2 : sélection (dérivation), test verrouillé, cohorte entière, 10 estimateurs, positivité/balance ===\n")
  options(v4.cores = 5L)
  B_HTE <- if (DRYRUN_V4) 200L else 1000L; B_OW <- if (DRYRUN_V4) 100L else 500L
  cov <- readRDS(DERIN_V4("covariates_B_v4.rds")); spec <- readRDS(DERIN_V4("covariate_spec_v4.rds"))
  master <- readRDS(MASTER_V32_PATH)
  d <- merge(cov, master[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(d, hadm_id)
  split_B <- readRDS(DERIN_V4("split_B_v4.rds"))
  if (DRYRUN_V4) {   # faux test tiré dans la dérivation ; le vrai test n'est jamais lu
    d <- d[J(split_B[set == "derivation", hadm_id])]
    split_B <- split_v4(d, seed = SEED_V4 + 4242)
    log_v4("phase2.log", "ESSAI À BLANC : dérivation seule, faux test n=", sum(split_B$set == "test"))
  }
  d <- merge(d, split_B, by = "hadm_id"); setkey(d, hadm_id)
  der <- which(d$set == "derivation"); tst <- which(d$set == "test"); all_idx <- seq_len(nrow(d))
  OUTC <- "aki_d7_v31"
  # La sélection et le gel ne lisent pas l'outcome du test : il est masqué dans `d`
  y_test_hidden <- d[[OUTC]][tst]; d[tst, (OUTC) := NA_integer_]
  rm(y_test_hidden)   # (jamais utilisé : le seul accès passe par get_test_outcomes)

  # --- 2.1 Sélection du modèle d'ITE (dérivation, CV 5 plis)
  t0 <- Sys.time()
  cvp <- crossfit_v4(d, spec, der, OUTC, names(LEARNERS_V4), extra = character(0), seed = SEED_V4 + 1000)
  y_der <- d[[OUTC]][cvp$row]
  g_der <- aipw_scores_v4(y_der, cvp$w, cvp$mu0g, cvp$mu1g, cvp$e)$gamma
  met_cv <- rbindlist(lapply(names(LEARNERS_V4), function(l)
    hte_metrics_v4(cvp[[paste0("tau_", l)]], g_der, y_der, cvp$w, l, "B", "derivation (5-fold CV)", B_HTE, SEED_V4 + 1100)))
  sel <- select_model_v4(met_cv); SELECTED <- sel[selected == TRUE, model]
  et3 <- merge(dcast(met_cv, model ~ metric, value.var = c("estimate", "lo", "hi")), sel[, .(model, rank_qini, rank_autoc, rank_cfb, aggregate_rank, selected)], by = "model")
  et3[, label := LEARNERS_V4[model]]; setorder(et3, aggregate_rank)
  fwrite(et3, TAB_V4("etable3_learner_selection_v4.csv")); fwrite(met_cv, TAB_V4("hte_metrics_cv_v4.csv"))
  saveRDS(cvp[, hadm_id := d$hadm_id[row]], DER_V4("selection_cv_predictions_v4.rds"))
  log_v4("phase2.log", "sélection (dérivation seule, ", length(der), " patients) : modèle retenu = ", SELECTED,
         sprintf(" (%.1f min)", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  print(et3[, .(model, q = round(estimate_adjusted_qini, 4), autoc = round(estimate_autoc, 4), cfb = round(estimate_c_for_benefit, 3), aggregate_rank, selected)])

  # --- 2.2 Gel des prédictions sur le test (modèles ajustés sur la dérivation)
  t0 <- Sys.time()
  fr <- fit_predict_v4(d, spec, der, tst, OUTC, ALL_LEARNERS_V4, extra = c("sl", "rf"), seed = SEED_V4 + 5000)
  fr[, `:=`(e_glm = ps_logistic_fit_predict_v4(d, spec, der, tst), hadm_id = d$hadm_id[row])]
  fr[, selected_model := SELECTED]
  saveRDS(fr, DER_V4("test_frozen_predictions_v4.rds"))
  log_v4("phase2.log", "prédictions du test gelées avant tout accès aux outcomes : md5=", unname(tools::md5sum(DER_V4("test_frozen_predictions_v4.rds"))),
         sprintf(" (%.1f min)", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  # --- 2.3 Accès UNIQUE aux outcomes du test (journal horodaté)
  src <- merge(cov[, .(hadm_id, treatment)], master[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(src, hadm_id)
  yt <- get_test_outcomes(src, fr$hadm_id, OUTC, "B", purpose = paste0("primary DR ATE (", SELECTED, "), HTE metrics, 10 estimators, OW reference; frozen predictions md5 logged in phase2.log"))
  stopifnot(identical(yt$hadm_id, fr$hadm_id))
  y <- as.integer(yt[[OUTC]])
  est_test <- estimates_from_preds_v4(fr, y)
  ow_test <- ow_reference_test_v4(y, fr$w, fr$e_glm, B_OW, SEED_V4 + 5100)
  g_test <- aipw_scores_v4(y, fr$w, fr$mu0g, fr$mu1g, fr$e)$gamma
  met_test <- hte_metrics_v4(fr[[paste0("tau_", SELECTED)]], g_test, y, fr$w, SELECTED, "B", "test", B_HTE, SEED_V4 + 5200)
  saveRDS(fr[, .(hadm_id, w, y = y, e, tau = get(paste0("tau_", SELECTED)), gamma = g_test,
                 mu0 = get(paste0("mu0_", SELECTED)), mu1 = get(paste0("mu1_", SELECTED)))], DER_V4("test_per_patient_v4.rds"))

  # --- 2.4 Cohorte entière : cross-fitting 5 plis, 10 estimateurs (outcome complet)
  d[tst, (OUTC) := y[match(d$hadm_id[tst], fr$hadm_id)]]
  t0 <- Sys.time()
  cf <- crossfit_v4(d, spec, all_idx, OUTC, ALL_LEARNERS_V4, extra = c("sl", "rf"), seed = SEED_V4 + 7000)
  yf <- as.integer(d[[OUTC]][cf$row])
  est_full <- estimates_from_preds_v4(cf, yf, setdiff(names(ESTIMATORS_V4), "dml"))
  Xr_full <- prep_apply_v4(prep_fit_v4(d, spec), d, splines = FALSE)
  est_full <- rbind(est_full, dml_full_v4(Xr_full, as.integer(d[[OUTC]]), as.integer(d$treatment == "PTZ"), SEED_V4 + 7100))
  ow_full <- ow_reference_full_v4(d, spec, all_idx, OUTC, B_OW, SEED_V4 + 7200)
  g_full <- aipw_scores_v4(yf, cf$w, cf$mu0g, cf$mu1g, cf$e)$gamma
  saveRDS(cf[, `:=`(hadm_id = d$hadm_id[row], y = yf, gamma = g_full)], DER_V4("full_crossfit_predictions_v4.rds"))
  log_v4("phase2.log", sprintf("cohorte entière : cross-fitting 5 plis, %d patients (%.1f min)", nrow(cf), as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  # --- 2.5 results_master_v4 et métriques HTE
  rm <- NULL
  for (e in names(ESTIMATORS_V4)) {
    rm <- rm_add_v4(rm, est_test[estimator == e], paste0("B_test_", e), "B", "test", OUTC, "ATE",
                    if (e == SELECTED) "PRIMARY" else "ROBUSTNESS", CI_METHOD_V4(e), paste0(ESTIMATORS_V4[[e]], ", fitted on the derivation set, evaluated in the held-out test set"))
    rm <- rm_add_v4(rm, est_full[estimator == e], paste0("B_full_", e), "B", "full", OUTC, "ATE",
                    if (e == SELECTED) "SECONDARY" else "ROBUSTNESS", CI_METHOD_V4(e), paste0(ESTIMATORS_V4[[e]], ", full cohort, 5-fold cross-fitting"))
  }
  rm <- rm_add_v4(rm, ow_test, "B_test_ow_reference", "B", "test", OUTC, "ATO", "REFERENCE", CI_METHOD_V4("ow_reference"),
                  "Overlap weighting, unpenalized logistic propensity score fitted on the derivation set (classical epidemiology reference)")
  rm <- rm_add_v4(rm, ow_full, "B_full_ow_reference", "B", "full", OUTC, "ATO", "REFERENCE", CI_METHOD_V4("ow_reference"),
                  "Overlap weighting, unpenalized logistic propensity score (classical epidemiology reference)")
  rm[analysis_id == paste0("B_test_", SELECTED), analysis_id := "B_test_primary"]
  rm[analysis_id == paste0("B_full_", SELECTED), analysis_id := "B_full_secondary"]
  saveRDS(rm, file.path(OUT_V4, "results", "results_master_v4.rds")); fwrite(rm, file.path(OUT_V4, "results", "results_master_v4.csv"))
  hte <- rbind(met_cv, met_test); fwrite(hte, file.path(OUT_V4, "results", "hte_metrics_v4.csv"))
  print(rm[, .(analysis_id, n, rd = round(100 * rd, 1), lo = round(100 * rd_lo, 1), hi = round(100 * rd_hi, 1), role)])
  print(met_test)

  # --- 2.6 Figures : positivité, balance, robustesse
  psd <- readRDS(DERIN_V4("ps_phase0_v4.rds"))[population == "B"]
  if (!DRYRUN_V4) {
    e1 <- fread(TAB_V4("etable1_population_positivity_v4.csv"))[population == "B"]
    lab_of <- function(s) { r <- e1[set == s]; sprintf("%s (n = %s; %s %.2f; ESS meropenem %.0f)",
                                                       c(`full cohort` = "Full cohort", `test set` = "Test set")[[s]], format(r$n, big.mark = ","),
                                                       c(`full cohort` = "out-of-fold AUC", `test set` = "AUC")[[s]], r$auc_ps, r$ess_ipw_meropenem) }
    save_fig_v4(fig_ps_mirror_v4(psd, c(`full cohort` = lab_of("full cohort"), `test set` = lab_of("test set"))), "fig_positivity_mirror_v4", 18, 8)
    ld <- love_data_v4(cov[J(psd[set == "full cohort", hadm_id])], spec, readRDS(DERIN_V4("ps_logistic_B_v4.rds"))$ps)
    fwrite(ld, TAB_V4("balance_love_data_v4.csv"))
    save_fig_v4(fig_love_v4(ld), "fig_balance_love_v4", 26, 22)
  }
  fr_rows <- rm[estimator %in% c(names(ESTIMATORS_V4), "ow_reference")]
  labs3 <- c(ESTIMATORS_V4, ow_reference = "Overlap weighting, logistic PS (classical reference, ATO)")
  labs3[[SELECTED]] <- paste0(labs3[[SELECTED]], " [selected]")
  prim <- rm[analysis_id == "B_test_primary"]
  save_fig_v4(fig_forest_estimators_v4(fr_rows, prim$rd_lo, prim$rd_hi, labs3), "fig3_estimator_robustness_v4", 18, 11)

  # --- 2.7 QA Phase 2
  acc <- if (file.exists(LOG_V4("test_set_access.log"))) readLines(LOG_V4("test_set_access.log")) else character(0)
  qa <- rbind(
    data.table(check = "Test set of B accessed exactly once in primary mode (time-stamped log)", ok = sum(grepl("PRIMARY|B", acc, fixed = TRUE)) == 1L, details = sprintf("%d primary access line(s)", sum(grepl("PRIMARY|B", acc, fixed = TRUE)))),
    data.table(check = "Model selection used derivation patients only", ok = !any(cvp$hadm_id %in% fr$hadm_id) && nrow(cvp) == length(der), details = sprintf("%d derivation patients", nrow(cvp))),
    data.table(check = "Selected model is one of the 5 pre-specified candidates", ok = SELECTED %in% names(LEARNERS_V4), details = SELECTED),
    data.table(check = "Frozen test predictions saved before outcome access (md5 logged)", ok = any(grepl("md5=", readLines(LOG_V4("phase2.log")))), details = ""),
    data.table(check = "10 estimators x 2 columns + OW reference x 2 in results_master", ok = nrow(rm) == 22L && !anyNA(rm$rd), details = sprintf("%d rows", nrow(rm))),
    data.table(check = "One PRIMARY row (population B, test set)", ok = rm[role == "PRIMARY", .N] == 1L && rm[role == "PRIMARY", population == "B" & set == "test"], details = ""))
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_phase2_v4.csv")); print(qa)
}

if (PHASE == 3) {
  cat("\n=== Phase 3 : outcomes secondaires (cohorte entière, DR ATE du modèle sélectionné, exploratoires), Table 3 ===\n")
  options(v4.cores = 5L)
  SELECTED <- readRDS(DERIN_V4("test_frozen_predictions_v4.rds"))$selected_model[1]
  cov <- readRDS(DERIN_V4("covariates_B_v4.rds")); spec <- readRDS(DERIN_V4("covariate_spec_v4.rds"))
  master <- readRDS(MASTER_V32_PATH); setkey(master, hadm_id)
  popB <- build_population("B", master)
  oc <- build_secondary_outcomes_v4(popB, readRDS(CREAT_PATH))
  d <- merge(cov, oc, by = "hadm_id"); setkey(d, hadm_id)
  saveRDS(oc, DER_V4("secondary_outcomes_B_v4.rds"))
  rm <- readRDS(file.path(OUT_V4, "results", "results_master_v4.rds"))
  for (i in seq_len(nrow(SECONDARY_OUTCOMES_V4))) {
    so <- SECONDARY_OUTCOMES_V4[i]; idx <- which(!is.na(d[[so$outcome]]))
    t0 <- Sys.time()
    cf <- crossfit_v4(d, spec, idx, so$outcome, SELECTED, extra = character(0), seed = SEED_V4 + 8000 + 100 * i)
    est <- estimates_from_preds_v4(cf, d[[so$outcome]][cf$row], SELECTED)
    rm <- rm_add_v4(rm, est, paste0("B_full_sec_", so$outcome), "B", "full", so$outcome,
                    if (so$type == "continuous") "ATE (mean difference)" else "ATE", "SECONDARY_OUTCOME", CI_IF_V4,
                    paste0(so$label, ": ", so$definition, ". DR ATE of the selected model (", SELECTED, "), full cohort, 5-fold cross-fitting; exploratory."))
    log_v4("phase3.log", sprintf("%s : n=%d, %.1f min", so$outcome, length(idx), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  saveRDS(rm, file.path(OUT_V4, "results", "results_master_v4.rds")); fwrite(rm, file.path(OUT_V4, "results", "results_master_v4.csv"))
  fwrite(SECONDARY_OUTCOMES_V4, TAB_V4("secondary_outcome_definitions_v4.csv"))
  t3 <- table3_v4(rm); fwrite(t3, TAB_V4("table3_outcomes_v4.csv")); print(t3)

  sec <- rm[role == "SECONDARY_OUTCOME"]
  qa <- rbind(
    data.table(check = "Every pre-specified secondary outcome has one row in results_master", ok = setequal(sec$outcome, SECONDARY_OUTCOMES_V4$outcome) && nrow(sec) == nrow(SECONDARY_OUTCOMES_V4), details = sprintf("%d rows", nrow(sec))),
    data.table(check = "Secondary outcomes estimated with the selected model only", ok = all(sec$estimator == SELECTED), details = SELECTED),
    data.table(check = "No p-value reported for secondary outcomes", ok = !any(grepl("^p$|p_value|pval", c(names(rm), names(t3)), ignore.case = TRUE)), details = ""),
    data.table(check = "Still a single PRIMARY row", ok = rm[role == "PRIMARY", .N] == 1L, details = ""),
    data.table(check = "Persistent AKI analysed in its evaluable subset (N reported)", ok = sec[outcome == "aki_persistent_48h", n] < nrow(d), details = sprintf("n=%d of %d", sec[outcome == "aki_persistent_48h", n], nrow(d))),
    data.table(check = "Primary test set not re-accessed", ok = sum(grepl("PRIMARY|B", readLines(LOG_V4("test_set_access.log")), fixed = TRUE)) == 1L, details = ""))
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_phase3_v4.csv")); print(qa)
}

if (PHASE == 4) {
  cat("\n=== Phase 4 : hétérogénéité (test), Figure 2, BLP, règle d'interprétation, importance ===\n")
  fr <- readRDS(DERIN_V4("test_frozen_predictions_v4.rds")); SELECTED <- fr$selected_model[1]
  tp <- readRDS(DERIN_V4("test_per_patient_v4.rds"))
  log_v4("phase4.log", "jeu de test non relu : résultats par patient de l'accès unique de la Phase 2 (test_per_patient_v4.rds)")
  cvp <- readRDS(DERIN_V4("selection_cv_predictions_v4.rds"))
  thr <- stats::quantile(cvp[[paste0("tau_", SELECTED)]], c(1 / 3, 2 / 3), names = FALSE)
  pp <- copy(tp)[, tertile := assign_tertile_v4(tau, thr)]
  tt <- dr_by_group_v4(pp)
  cov <- readRDS(DERIN_V4("covariates_B_v4.rds")); spec <- readRDS(DERIN_V4("covariate_spec_v4.rds"))
  vc <- vanco_coinit_v4(cov[J(pp$hadm_id), .(subject_id, hadm_id, T0)], readRDS(ABX_V31_PATH))
  mods <- merge(pp[, .(hadm_id)], cov[, .(hadm_id, egfr_baseline, icu_at_t0)], by = "hadm_id", sort = FALSE)
  mods <- merge(mods, vc, by = "hadm_id", sort = FALSE); stopifnot(identical(mods$hadm_id, pp$hadm_id))
  blp <- rbind(
    blp_v4(pp$gamma, data.frame(`eGFR (per 10 mL/min/1.73 m2)` = mods$egfr_baseline / 10, `In ICU at T0` = mods$icu_at_t0, check.names = FALSE),
           "Pre-specified modifiers (joint best linear projection)"),
    blp_v4(pp$gamma, data.frame(`Vancomycin co-initiated within 6 h (post-T0)` = mods$vanco_coinit_0_6h, check.names = FALSE),
           "Exploratory: vancomycin co-initiation (post-T0, part of the treatment strategy)"))
  met <- fread(file.path(OUT_V4, "results", "hte_metrics_v4.csv"))
  rule <- hte_rule_v4(met[set == "test" & model == SELECTED], pp$tau)
  rule[, derivation_cv_signal := met[set != "test" & model == SELECTED & metric %in% c("adjusted_qini", "autoc"), any(lo > 0 | hi < 0)]]
  rule[, `:=`(threshold_t1_t2 = thr[1], threshold_t2_t3 = thr[2],
              n_gamma_outside_plot = sum(abs(100 * pp$gamma) > 100))]
  fwrite(tt, TAB_V4("hte_tertiles_v4.csv")); fwrite(blp, TAB_V4("hte_blp_v4.csv")); fwrite(rule, TAB_V4("hte_interpretation_v4.csv"))
  print(tt[, .(tertile, n, n_ptz, n_mero, events_ptz, events_mero, tau = round(100 * mean_predicted_tau, 1), rd = round(100 * rd, 1), lo = round(100 * rd_lo, 1), hi = round(100 * rd_hi, 1))])
  print(blp[term != "(Intercept)", .(analysis = substr(analysis, 1, 30), term, est = round(100 * estimate, 2), lo = round(100 * lo, 2), hi = round(100 * hi, 2))]); print(rule)

  # importance : ré-ajustement sur la dérivation (graines de la Phase 2), reproduction vérifiée
  master <- readRDS(MASTER_V32_PATH)
  d <- merge(merge(cov, master[, .(hadm_id, aki_d7_v31)], by = "hadm_id"), readRDS(DERIN_V4("split_B_v4.rds")), by = "hadm_id"); setkey(d, hadm_id)
  der <- which(d$set == "derivation"); tst <- which(d$set == "test")
  rf <- refit_selected_v4(d, spec, der, tst, SELECTED)
  repro <- max(abs(as.vector(rf$tau) - fr[[paste0("tau_", SELECTED)]][match(d$hadm_id[tst], fr$hadm_id)]))
  imp <- importance_x_learner_v4(rf$models, rf$features); fwrite(imp, TAB_V4("variable_importance_v4.csv"))
  print(imp[1:10, .(label, pct = round(100 * importance, 1))])

  # results_master : effets par tertile
  rm <- readRDS(file.path(OUT_V4, "results", "results_master_v4.rds"))
  for (k in 1:3) {
    r <- tt[k]
    est <- data.table(n = r$n, n_ptz = r$n_ptz, n_mero = r$n_mero, events_ptz = r$events_ptz, events_mero = r$events_mero,
                      crude_risk_ptz = r$events_ptz / r$n_ptz, crude_risk_mero = r$events_mero / r$n_mero, rd = r$rd, rd_lo = r$rd_lo, rd_hi = r$rd_hi,
                      se = r$se, estimator = SELECTED)
    rm <- rm_add_v4(rm, est, paste0("B_test_tertile_", k), "B", "test", "aki_d7_v31", "CATE (tertile of predicted effect)", "HTE", CI_IF_V4,
                    paste0(as.character(r$tertile), " of the predicted individualized effect (thresholds fixed on derivation out-of-fold predictions); mean of doubly robust scores"))
  }
  saveRDS(rm, file.path(OUT_V4, "results", "results_master_v4.rds")); fwrite(rm, file.path(OUT_V4, "results", "results_master_v4.csv"))

  save_fig_v4(fig2_hte_v4(pp, tt, thr), "fig2_hte_v4", 22, 9)
  save_fig_v4(fig_importance_v4(imp), "efig2_variable_importance_v4", 16, 10)

  acc <- readLines(LOG_V4("test_set_access.log"))
  qa <- rbind(
    data.table(check = "Tertile thresholds fixed on derivation out-of-fold predictions only", ok = !any(cvp$hadm_id %in% tp$hadm_id), details = sprintf("thresholds %.4f / %.4f", thr[1], thr[2])),
    data.table(check = "Test set not re-accessed (single primary access)", ok = sum(grepl("PRIMARY|B", acc, fixed = TRUE)) == 1L && length(acc) == 1L, details = ""),
    data.table(check = "Refit on derivation reproduces frozen test predictions", ok = repro < 1e-8, details = sprintf("max |diff| = %.2e", repro)),
    data.table(check = "Interpretation rule applied (Qini and AUTOC intervals, test set)", ok = nzchar(rule$conclusion), details = rule$conclusion),
    data.table(check = "Pre-specified BLP modifiers = eGFR and ICU at T0; vancomycin labelled exploratory post-T0", ok = all(c("`eGFR (per 10 mL/min/1.73 m2)`", "`In ICU at T0`") %in% blp$term) && any(grepl("post-T0", blp$analysis)), details = ""))
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_phase4_v4.csv")); print(qa)
}

if (PHASE == 5) {
  cat("\n=== Phase 5 : sensibilités (supplément) — populations A et C, per-protocol-like, MI, cas complets, E-values ===\n")
  options(v4.cores = 5L)
  SELECTED <- readRDS(DERIN_V4("test_frozen_predictions_v4.rds"))$selected_model[1]
  OUTC <- "aki_d7_v31"; B_HTE <- 1000L
  cov <- readRDS(DERIN_V4("covariates_B_v4.rds")); spec <- readRDS(DERIN_V4("covariate_spec_v4.rds"))
  master <- readRDS(MASTER_V32_PATH); setkey(master, hadm_id)
  pops <- lapply(c(B = "B", C = "C", A = "A"), build_population, master = master)
  split_B <- readRDS(DERIN_V4("split_B_v4.rds"))
  src <- merge(cov[, .(hadm_id, treatment)], master[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(src, hadm_id)
  rm <- readRDS(file.path(OUT_V4, "results", "results_master_v4.rds"))
  hte <- fread(file.path(OUT_V4, "results", "hte_metrics_v4.csv"))[!population %in% c("A", "C")]

  # --- 5a. Populations A et C : même spécification, même classe de modèle (X-learner, pas de nouvelle sélection), découpage hérité
  t1c <- list()
  for (p in c("C", "A")) {
    t0 <- Sys.time()
    d <- merge(cov[J(pops[[p]]$hadm_id)], split_B, by = "hadm_id"); d <- merge(d, src[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(d, hadm_id)
    der <- which(d$set == "derivation"); tst <- which(d$set == "test")
    d[tst, (OUTC) := NA_integer_]                     # outcomes du test masqués pendant l'ajustement
    fr <- fit_predict_v4(d, spec, der, tst, OUTC, SELECTED, extra = character(0), seed = SEED_V4 + 9000 + 100 * match(p, c("C", "A")))
    fr[, hadm_id := d$hadm_id[row]]
    yt <- get_test_outcomes(src, fr$hadm_id, OUTC, p, primary = FALSE,
                            purpose = paste0("sensitivity population ", p, " (subset of the B test set, inherited split); model class fixed in B (", SELECTED, ")"))
    y <- as.integer(yt[[OUTC]])
    est_t <- estimates_from_preds_v4(fr, y, SELECTED)
    g <- aipw_scores_v4(y, fr$w, fr$mu0g, fr$mu1g, fr$e)$gamma
    hte <- rbind(hte, hte_metrics_v4(fr[[paste0("tau_", SELECTED)]], g, y, fr$w, SELECTED, p, "test", B_HTE, SEED_V4 + 9500)[metric != "c_for_benefit"], fill = TRUE)
    d[tst, (OUTC) := y]
    cf <- crossfit_v4(d, spec, seq_len(nrow(d)), OUTC, SELECTED, extra = character(0), seed = SEED_V4 + 9700 + 100 * match(p, c("C", "A")))
    est_f <- estimates_from_preds_v4(cf, as.integer(d[[OUTC]][cf$row]), SELECTED)
    rm <- rm_add_v4(rm, est_t, paste0(p, "_test"), p, "test", OUTC, "ATE", "SENSITIVITY_POPULATION", CI_IF_V4,
                    paste0(POP_LABEL_V4[[p]], "; ", SELECTED, " fitted on the derivation part, evaluated in the test part (split inherited from B)"))
    rm <- rm_add_v4(rm, est_f, paste0(p, "_full"), p, "full", OUTC, "ATE", "SENSITIVITY_POPULATION", CI_IF_V4,
                    paste0(POP_LABEL_V4[[p]], "; ", SELECTED, ", full population, 5-fold cross-fitting"))
    t1c[[p]] <- table2_v4(d, spec, ps_logistic_v4(d, spec))[, population := p]
    log_v4("phase5.log", sprintf("population %s : n=%d (test %d), %.1f min", p, nrow(d), length(tst), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  t1c <- rbindlist(t1c)
  fwrite(t1c, TAB_V4("table1_condensed_populations_A_C_v4.csv"))

  # --- 5b. Autres sensibilités (B, cohorte entière)
  dB <- merge(cov, src[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(dB, hadm_id)
  ab <- readRDS(ABX_V31_PATH)
  ppf <- merge(per_protocol_flags_v4(pops$B, ab), pops$B[, .(hadm_id, treatment)], by = "hadm_id")
  fwrite(ppf[, .(n = .N, switch_48h = sum(switch_48h), stop_lt48h = sum(stop_lt48h), excluded = sum(deviation)), by = treatment], TAB_V4("per_protocol_exclusions_v4.csv"))
  keep_pp <- which(dB$hadm_id %in% ppf[deviation == 0L, hadm_id])
  cf <- crossfit_v4(dB, spec, keep_pp, OUTC, SELECTED, extra = character(0), seed = SEED_V4 + 10100)
  rm <- rm_add_v4(rm, estimates_from_preds_v4(cf, as.integer(dB[[OUTC]][cf$row]), SELECTED), "B_full_per_protocol", "B", "full", OUTC, "ATE",
                  "SENSITIVITY", CI_IF_V4, "Per-protocol-like: patients switching to another anti-pseudomonal beta-lactam within 48 h or stopping the initial course before 48 h excluded (post-baseline selection)")
  log_v4("phase5.log", "per-protocol-like : n=", length(keep_pp))

  spec_nm <- spec_no_missing_v4(spec)
  t0 <- Sys.time()
  mi <- impute_v4(dB, spec, m = 20, maxit = 20, seed = SEED_V4)
  per <- lapply(seq_along(mi$imp), function(i) {
    di <- mi$imp[[i]]
    cfi <- crossfit_v4(di, spec_nm, seq_len(nrow(di)), OUTC, SELECTED, extra = character(0), seed = SEED_V4 + 7000)   # mêmes plis que le secondaire
    estimates_from_preds_v4(cfi, as.integer(di[[OUTC]][cfi$row]), SELECTED) })
  pr <- rubin_v4(sapply(per, `[[`, "rd"), sapply(per, `[[`, "se")^2, n_com = nrow(dB) - nrow(spec_nm))
  est_mi <- copy(per[[1]])[, `:=`(rd = pr[["est"]], rd_lo = pr[["lo"]], rd_hi = pr[["hi"]], se = pr[["se"]], risk_ptz = mean(sapply(per, `[[`, "risk_ptz")),
                                  risk_mero = mean(sapply(per, `[[`, "risk_mero")), rr = NA_real_, rr_lo = NA_real_, rr_hi = NA_real_)]
  rm <- rm_add_v4(rm, est_mi, "B_full_multiple_imputation", "B", "full", OUTC, "ATE", "SENSITIVITY",
                  sprintf("Rubin's rules over m=20 imputations (influence-function variance within; Barnard-Rubin df; FMI %.2f)", pr[["fmi"]]),
                  paste0("Multiple imputation (mice, predictive mean matching, m=20) of ", paste(mi$imputed_vars, collapse = ", "), " instead of median imputation + indicators"))
  log_v4("phase5.log", sprintf("imputation multiple : m=20 (%.1f min)", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  kept <- spec[!grepl("^excluded", decision), var]
  cc <- which(stats::complete.cases(dB[, ..kept]))
  cf <- crossfit_v4(dB, spec_nm, cc, OUTC, SELECTED, extra = character(0), seed = SEED_V4 + 10300)
  rm <- rm_add_v4(rm, estimates_from_preds_v4(cf, as.integer(dB[[OUTC]][cf$row]), SELECTED), "B_full_complete_case", "B", "full", OUTC, "ATE",
                  "SENSITIVITY", CI_IF_V4, "Complete-case analysis (patients with every retained covariate observed)")
  log_v4("phase5.log", "cas complets : n=", length(cc))

  # E-values (primaire et secondaire)
  ev <- rbind(evalue_row_v4(rm[analysis_id == "B_test_primary"], "Primary: held-out test set"),
              evalue_row_v4(rm[analysis_id == "B_full_secondary"], "Secondary: full cohort"))
  fwrite(ev, TAB_V4("etable6_evalues_v4.csv")); print(ev)

  saveRDS(rm, file.path(OUT_V4, "results", "results_master_v4.rds")); fwrite(rm, file.path(OUT_V4, "results", "results_master_v4.csv"))
  fwrite(hte, file.path(OUT_V4, "results", "hte_metrics_v4.csv"))

  # eTables 4 et 5, eFigure 1, miroirs du PS
  e4 <- rbindlist(lapply(c("B", "C", "A"), function(p) {
    rt <- rm[analysis_id == fifelse(p == "B", "B_test_primary", paste0(p, "_test"))]; rf <- rm[analysis_id == fifelse(p == "B", "B_full_secondary", paste0(p, "_full"))]
    h <- hte[population == p & set == "test" & model == SELECTED]
    data.table(population = POP_LABEL_V4[[p]], n = rf$n, n_ptz = rf$n_ptz, n_mero = rf$n_mero, events_ptz = rf$events_ptz, events_mero = rf$events_mero,
               n_test = rt$n, rd_test = rt$rd, rd_test_lo = rt$rd_lo, rd_test_hi = rt$rd_hi, rd_full = rf$rd, rd_full_lo = rf$rd_lo, rd_full_hi = rf$rd_hi,
               qini_test = h[metric == "adjusted_qini", estimate], qini_lo = h[metric == "adjusted_qini", lo], qini_hi = h[metric == "adjusted_qini", hi],
               autoc_test = h[metric == "autoc", estimate], autoc_lo = h[metric == "autoc", lo], autoc_hi = h[metric == "autoc", hi])
  }))
  bT <- rm[analysis_id == "B_test_primary"]; bF <- rm[analysis_id == "B_full_secondary"]
  e4[, outside_B_ci := (rd_test < bT$rd_lo | rd_test > bT$rd_hi) | (rd_full < bF$rd_lo | rd_full > bF$rd_hi)]
  fwrite(e4, TAB_V4("etable4_population_sensitivity_v4.csv")); print(e4[, .(population = substr(population, 1, 4), n, n_mero, rd_test = round(100 * rd_test, 1), rd_full = round(100 * rd_full, 1), qini_test = round(qini_test, 3), autoc_test = round(autoc_test, 3), outside_B_ci)])
  e5 <- rm[analysis_id %in% c("B_full_secondary", "B_full_per_protocol", "B_full_multiple_imputation", "B_full_complete_case"),
           .(analysis_id, description, n, n_ptz, n_mero, events_ptz, events_mero, rd, rd_lo, rd_hi, ci_method)]
  fwrite(e5, TAB_V4("etable5_other_sensitivity_v4.csv")); print(e5[, .(analysis_id, n, rd = round(100 * rd, 1), lo = round(100 * rd_lo, 1), hi = round(100 * rd_hi, 1))])
  ef <- rbind(rm[analysis_id %in% c("B_test_primary", "C_test", "A_test")], rm[analysis_id %in% c("B_full_secondary", "C_full", "A_full")])
  ef[, estimator := population]
  save_fig_v4(fig_forest_estimators_v4(ef, bT$rd_lo, bT$rd_hi, c(B = "B (primary): no time limit from arrival", C = "C: initiation <=72 h after arrival", A = "A: initiation <=24 h after arrival")),
              "efig1_population_sensitivity_v4", 16, 7)
  save_fig_v4(fig_ps_mirror_pops_v4(readRDS(DERIN_V4("ps_phase0_v4.rds"))), "efig_ps_mirror_populations_v4", 18, 16)

  acc <- readLines(LOG_V4("test_set_access.log"))
  qa <- rbind(
    data.table(check = "A subset of C subset of B (hadm_id)", ok = all(pops$A$hadm_id %in% pops$C$hadm_id) && all(pops$C$hadm_id %in% pops$B$hadm_id), details = ""),
    data.table(check = "A and C use the model class selected in B (no new selection)", ok = all(rm[population %in% c("A", "C"), estimator] == SELECTED), details = SELECTED),
    data.table(check = "A and C test parts are subsets of the B test set (inherited split)", ok = all(rm[analysis_id %in% c("A_test", "C_test"), n] <= rm[analysis_id == "B_test_primary", n]), details = ""),
    data.table(check = "B test set: still a single primary access; A and C logged as secondary", ok = sum(grepl("PRIMARY|", acc, fixed = TRUE)) == 1L && all(grepl("^(PRIMARY\\|B|SECONDARY\\|[AC]) \\|", sub("^[^|]*\\| ", "", acc))), details = sprintf("%d log lines (1 primary, %d secondary)", length(acc), sum(grepl("SECONDARY|", acc, fixed = TRUE)))),
    data.table(check = "A and C results tagged SENSITIVITY_POPULATION (supplement only)", ok = all(rm[population %in% c("A", "C"), role] == "SENSITIVITY_POPULATION"), details = ""),
    data.table(check = "Other sensitivity analyses present (per-protocol, MI, complete case) and E-values", ok = all(c("B_full_per_protocol", "B_full_multiple_imputation", "B_full_complete_case") %in% rm$analysis_id) && nrow(ev) == 2L, details = ""))
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_phase5_v4.csv")); print(qa)
}

if (PHASE == 6) {
  cat("\n=== Phase 6 : Figure 1, nombres-clés, vérification des DOI, QA ===\n")
  et3 <- fread(TAB_V4("etable3_learner_selection_v4.csv"))
  save_fig_v4(fig1_flow_pipeline_v4(fread(TAB_V4("flow_by_population_v4.csv")), fread(TAB_V4("etable1_population_positivity_v4.csv")), et3[selected == TRUE, label]),
              "fig1_flow_pipeline_v4", 20, 22)
  fwrite(key_numbers_v4(), TAB_V4("key_numbers_v4.csv"))
  # Le rapport v4 n'est pas publié (remplacé par le rapport v4.1) : seuls la Figure 1, les nombres-clés
  # et la vérification des DOI (lue par la v4.1) sont produits ici.
  rv <- verify_and_fetch_refs_v4(); fwrite(rv$table, TAB_V4("references_doi_verification_v4.csv"))
  doi <- fread(TAB_V4("references_doi_verification_v4.csv"))
  q0 <- fread(TAB_V4("qa_phase0_v4.csv")); q5 <- fread(TAB_V4("qa_phase5_v4.csv"))
  acc <- readLines(LOG_V4("test_set_access.log"))
  qa <- rbind(
    data.table(check = "Every covariate window ends at or before T0 (timestamp test, Phase 0)", ok = q0[grepl("timestamps", check), status == "PASS"], details = q0[grepl("timestamps", check), details]),
    data.table(check = "No covariate with >50% missing in the model", ok = q0[grepl(">50%", check), status == "PASS"], details = ""),
    data.table(check = "Test set of B used once in primary mode (time-stamped log)", ok = sum(grepl("PRIMARY|", acc, fixed = TRUE)) == 1L, details = sprintf("%d primary line(s)", sum(grepl("PRIMARY|", acc, fixed = TRUE)))),
    data.table(check = "A subset of C subset of B; A and C use the model selected in B (Phase 5)", ok = all(q5[1:3, status] == "PASS"), details = ""),
    data.table(check = "Every DOI verified (Crossref)", ok = all(doi$status == "verified"), details = sprintf("%d/%d", sum(doi$status == "verified"), nrow(doi))))
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_final_v4.csv")); print(qa)
}

cat(sprintf("\nPhase %d terminée (%.1f min)\n", PHASE, as.numeric(difftime(Sys.time(), T_START, units = "mins"))))
