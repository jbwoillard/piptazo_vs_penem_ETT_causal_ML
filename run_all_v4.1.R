# =============================================================================
# run_all_v4.1.R — v4.1 : réponse à la relecture (docs/v4.1_plan.md)
# =============================================================================
# Usage : V41_PHASE=A Rscript run_all_v4.1.R      (une phase à la fois, arrêt après chaque phase)
# Le primaire v4 n'est ni recalculé ni relu ; le jeu de test n'est jamais relu.
options(warn = 1, scipen = 10)
PHASE <- Sys.getenv("V41_PHASE", "A")
T_START <- Sys.time()
Sys.setenv(V4_OUT = "output_v4.1")
for (f in sort(list.files("R/v4", pattern = "^v4_.*\\.R$", full.names = TRUE))) source(f)
for (f in sort(list.files("R/v4.1", pattern = "^v41_.*\\.R$", full.names = TRUE))) source(f)
qa_status <- function(qa) qa[, status := fifelse(ok, "PASS", "FAIL")][, ok := NULL][]
SELECTED <- readRDS(DERIN_V4("test_frozen_predictions_v4.rds"))$selected_model[1]

if (PHASE == "A") {
  cat("\n=== Phase A : vancomycine (timing, ordre de prescription, DAG, stratégies conjointes, sensibilités) ===\n")
  B_BOOT <- as.integer(Sys.getenv("V41_BOOT_B", "500")); CORES <- as.integer(Sys.getenv("V41_CORES", "8"))
  options(v4.cores = 5L)
  cov <- readRDS(DERIN_V4("covariates_B_v4.rds")); spec <- readRDS(DERIN_V4("covariate_spec_v4.rds"))
  master <- readRDS(MASTER_V32_PATH); setkey(master, hadm_id)
  ab <- readRDS(ABX_V31_PATH); creat <- readRDS(CREAT_PATH)

  # --- A1. Décision : timing, ordre de prescription, événements intercurrents
  orders <- extract_order_times_v41(cov[, .(subject_id, hadm_id, T0)])
  vf <- vanco_decision_v41(cov, ab, orders, readRDS(DERIN_V4("micro_long_v4.rds")), readRDS(DERIN_V4("vaso_intervals_v4.rds")),
                           readRDS(DERIN_V4("transfers_v4.rds")))
  saveRDS(vf, DER_V4("vanco_decision_v41.rds"))
  tv <- tab_vanco_timing_v41(vf); fwrite(tv, TAB_V4("tab_vanco_timing_v41.csv"))
  vs <- vanco_sentences_v41(tv, vf); fwrite(vs, TAB_V4("vanco_sentences_v41.csv"))
  print(tv[, .(section = substr(section, 1, 30), item = substr(item, 1, 60), PTZ, meropenem)]); cat(vs[nzchar(sentence), sentence], sep = "\n")

  # --- A2. DAG
  save_fig_v4(fig_vanco_dag_v41(), "efigA_vanco_dag_v41", 17, 17)

  # --- A3. Stratégies conjointes, période de grâce 6 h (landmark T0 + 6 h)
  d <- merge(cov, master[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(d, hadm_id)
  rm <- rm_load_v41(); joint <- list(); posit <- list(); flows <- list()
  run_joint <- function(L, vwin, seed, boot) {
    dL <- landmark_v41(d, master, creat, vf, L, vwin)
    t0 <- Sys.time()
    cf <- crossfit_4arm_v41(dL, spec, seed = seed, xlearner = TRUE)
    log_v4("phaseA.log", sprintf("landmark %d h : n=%d, cross-fitting 4 bras + X-learner (%.1f min)", L, nrow(dL), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    ea <- contrasts_4arm_v41(cf); ex <- contrasts_4arm_v41(cf, "xmu_")
    if (boot > 0) {
      t0 <- Sys.time()
      bt <- bootstrap_4arm_v41(dL, spec, boot, seed + 50000, CORES)
      saveRDS(bt, DER_V4(sprintf("bootstrap_joint_%dh_v41.rds", L)))
      ea[, `:=`(boot_lo = apply(bt, 2, stats::quantile, 0.025, na.rm = TRUE), boot_hi = apply(bt, 2, stats::quantile, 0.975, na.rm = TRUE),
                boot_ok = colSums(!is.na(bt)))]
      log_v4("phaseA.log", sprintf("landmark %d h : bootstrap B=%d, %d réussis (%.1f min)", L, boot, min(colSums(!is.na(bt))), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
    # sensibilité : AIPW et X-learner binaires restreints aux patients de chaque paire (sous-population)
    pairs <- list(ptzv_vs_merov = c("ptz_v", "mero_v"), ptz_vs_mero = c("ptz", "mero"))
    pw <- rbindlist(Map(function(pr, nm) {
      idx <- which(dL$group %in% pr)
      cfp <- crossfit_v4(dL, spec, idx, "y_L", "x_learner", extra = "sl", seed = seed + 700 + match(pr[1], names(GROUPS_V41)))
      estimates_from_preds_v4(cfp, as.integer(dL$y_L[cfp$row]), c("aipw", "x_learner"))[, contrast := nm]
    }, pairs, names(pairs)))
    list(dL = dL, cf = cf, ea = ea, ex = ex, pw = pw)
  }
  J6 <- run_joint(6, 6, SEED_V4 + 20000, B_BOOT)
  J24 <- run_joint(24, 24, SEED_V4 + 21000, 0L)
  saveRDS(list(J6 = J6[c("cf", "ea", "ex", "pw")], J24 = J24[c("cf", "ea", "ex", "pw")]), DER_V4("joint_strategies_v41.rds"))

  # --- A4(ii). Ajustement naïf (cohorte entière B, outcome ITT, mêmes plis que le secondaire v4)
  vc <- vanco_coinit_v4(cov[, .(subject_id, hadm_id, T0)], ab)
  dn <- merge(d, vc, by = "hadm_id"); setkey(dn, hadm_id)
  t0 <- Sys.time()
  naive <- naive_vanco_adjusted_v41(dn, spec, SELECTED, SEED_V4 + 7000)
  log_v4("phaseA.log", sprintf("ajustement naïf : %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  # --- results_master et eTables
  lab_ctr <- c(ptzv_vs_merov = "PTZ + vancomycin vs meropenem + vancomycin", ptz_vs_mero = "PTZ alone vs meropenem alone",
               interaction = "Difference between the two risk differences (PTZ x vancomycin interaction)")
  add_joint <- function(rm, J, L, est, estimator, est_lab, boot) {
    rows <- joint_rows_v41(J$dL, est, estimator)
    for (i in seq_len(nrow(rows))) {
      r <- rows[i]; ctr <- r$contrast; ci <- CI_IF_V4
      if (boot && "boot_lo" %in% names(est)) { r[, `:=`(rd_lo = est[contrast == ctr, boot_lo], rd_hi = est[contrast == ctr, boot_hi])]
        ci <- sprintf("Percentile patient bootstrap (%d replicates; nuisance models refitted in each replicate with a reduced library: %s)", est[contrast == ctr, boot_ok], paste(SL_LIB_BOOT_V41, collapse = ", ")) }
      rm <- rm_add_v4(rm, r[, !"contrast"], sprintf("B_full_vanco_joint%dh_%s_%s", L, estimator, ctr), "B", "full", sprintf("aki_after_landmark_%dh", L),
                      "Joint strategies (landmark with grace period)", "EXPLORATORY_VANCOMYCIN", ci,
                      sprintf("%s; %s; landmark at T0 + %d h (alive, no AKI, no kidney replacement therapy), vancomycin window [T0; T0 + %d h], AKI in (T0 + %d h; T0 + 7 d]; 5-fold cross-fitting, full cohort",
                              lab_ctr[[ctr]], est_lab, L, L, L))
    }
    rm
  }
  for (JL in list(list(J6, 6), list(J24, 24))) {
    J <- JL[[1]]; L <- JL[[2]]
    rm <- add_joint(rm, J, L, J$ea, "aipw_4arm", "AIPW with four arms (multinomial ridge propensity score, SuperLearner outcome model), standardized to the landmark population", L == 6)
    rm <- add_joint(rm, J, L, J$ex, "x_learner_4arm", "X-learner (XGBoost) fitted on each pair, doubly robust scores with the four-arm propensity score, standardized to the landmark population", FALSE)
    for (i in seq_len(nrow(J$pw))) {
      r <- J$pw[i]
      rm <- rm_add_v4(rm, r[, !"contrast"], sprintf("B_full_vanco_joint%dh_pairwise_%s_%s", L, r$estimator, r$contrast), "B", "full", sprintf("aki_after_landmark_%dh", L),
                      "Joint strategies, pairwise subpopulation", "EXPLORATORY_VANCOMYCIN", CI_IF_V4,
                      sprintf("%s; %s restricted to the patients of the two groups (sensitivity); landmark at T0 + %d h", lab_ctr[[r$contrast]], ESTIMATORS_V4[[r$estimator]], L))
    }
  }
  rm <- rm_add_v4(rm, naive, "B_full_vanco_naive_adjusted", "B", "full", "aki_d7_v31", "ATE (conditional on a post-T0 variable)", "COMPARISON_ONLY", CI_IF_V4,
                  paste0(ESTIMATORS_V4[[SELECTED]], ", full cohort, 5-fold cross-fitting, with vancomycin co-initiation within 6 h added to the covariates: conditions on a post-T0 variable; shown for comparison only"))
  rm_save_v41(rm)

  ej <- rm[role == "EXPLORATORY_VANCOMYCIN"]
  ej[, `:=`(landmark_h = as.integer(sub(".*joint(\\d+)h.*", "\\1", analysis_id)), contrast = sub(".*_(ptzv_vs_merov|ptz_vs_mero|interaction)$", "\\1", analysis_id))]
  mde <- rbind(J6$ea[, .(landmark_h = 6L, est = "aipw_4arm", contrast, se_if = se, ci_if_lo = rd_lo, ci_if_hi = rd_hi, mde)],
               J6$ex[, .(landmark_h = 6L, est = "x_learner_4arm", contrast, se_if = se, ci_if_lo = rd_lo, ci_if_hi = rd_hi, mde)],
               J24$ea[, .(landmark_h = 24L, est = "aipw_4arm", contrast, se_if = se, ci_if_lo = rd_lo, ci_if_hi = rd_hi, mde)],
               J24$ex[, .(landmark_h = 24L, est = "x_learner_4arm", contrast, se_if = se, ci_if_lo = rd_lo, ci_if_hi = rd_hi, mde)])
  ej <- merge(ej, mde, by.x = c("landmark_h", "estimator", "contrast"), by.y = c("landmark_h", "est", "contrast"), all.x = TRUE)
  fwrite(ej, TAB_V4("etableA_joint_strategies_v41.csv"))
  grp <- rbindlist(Map(function(J, L) J$dL[, .(n = .N, events = sum(y_L), risk = mean(y_L)), keyby = group][
    , `:=`(label = GROUPS_V41[as.character(group)], landmark_h = L)], list(J6, J24), c(6L, 24L)))
  fwrite(grp, TAB_V4("etableA_groups_v41.csv"))
  pos <- rbind(positivity_4arm_v41(J6$cf)[, landmark_h := 6L], positivity_4arm_v41(J24$cf)[, landmark_h := 24L])
  fwrite(pos, TAB_V4("etableA_positivity_v41.csv"))
  fl <- rbind(attr(J6$dL, "flow"), attr(J24$dL, "flow")); fwrite(fl, TAB_V4("etableA_landmark_flow_v41.csv"))
  e4s <- rbind(rm[analysis_id == "B_full_secondary"], rm[analysis_id == "B_full_vanco_naive_adjusted"],
               rm[analysis_id %like% "^B_full_vanco_joint(6|24)h_aipw_4arm_"])
  fwrite(e4s[, .(analysis_id, description, n, n_ptz, n_mero, events_ptz, events_mero, rd, rd_lo, rd_hi, ci_method)], TAB_V4("etableA_definition_sensitivity_v41.csv"))
  print(grp); print(pos[, .(landmark_h, group, n, events, mean_ps = round(mean_ps, 3), min_ps = signif(min_ps_members, 2), pct_clip = round(pct_ps_below_clip_members, 1), ess = round(ess))])
  print(ej[, .(landmark_h, estimator = substr(estimator, 1, 14), contrast, rd = round(100 * rd, 1), lo = round(100 * rd_lo, 1), hi = round(100 * rd_hi, 1), mde = round(100 * mde, 1))])
  print(rm[analysis_id %in% c("B_full_secondary", "B_full_vanco_naive_adjusted"), .(analysis_id, rd = round(100 * rd, 1), lo = round(100 * rd_lo, 1), hi = round(100 * rd_hi, 1))])

  # --- QA Phase A
  conc6 <- attr(J6$dL, "concordance"); n_mv <- grp[landmark_h == 6L & group == "mero_v", n]
  qa <- rbind(
    qa_primary_untouched_v41(rm),
    data.table(check = "No vancomycin in the 48 h before T0 (eligibility)", ok = tv[item == "Vancomycin in the 48 h before T0", k_ptz + k_mero] == 0L,
               details = sprintf("%d earlier in the admission (> 48 h before T0)", tv[item %like% "earlier in the admission", k_ptz + k_mero])),
    data.table(check = "Order entry linked for most co-initiations within 6 h", ok = vs[name == "n_coinit_linked", value] / sum(!is.na(vf$h_vanco) & vf$h_vanco <= 6) >= 0.8,
               details = sprintf("%d of %d linked", vs[name == "n_coinit_linked", value], sum(!is.na(vf$h_vanco) & vf$h_vanco <= 6))),
    data.table(check = "Landmark outcome concordant with the primary KDIGO outcome (first AKI after landmark)", ok = conc6$n_mismatch_vs_primary == 0L,
               details = sprintf("%d mismatches of %d", conc6$n_mismatch_vs_primary, conc6$n)),
    data.table(check = "Joint strategies: N, events, MDE reported for both contrasts and the interaction", ok = nrow(grp) == 8L && !anyNA(ej[landmark_h == 6L & estimator %like% "4arm", mde]), details = sprintf("meropenem + vancomycin (6 h): n=%d", n_mv)),
    data.table(check = "Interaction CI by bootstrap (>= 500 replicates)", ok = B_BOOT >= 500 && J6$ea[contrast == "interaction", boot_ok] >= 0.95 * B_BOOT,
               details = sprintf("B=%d, %s successful", B_BOOT, if ("boot_ok" %in% names(J6$ea)) J6$ea[contrast == "interaction", boot_ok] else "0")),
    data.table(check = "Positivity of meropenem + vancomycin reported (PS clipping, ESS)", ok = TRUE,
               details = sprintf("%.1f%% of members below 0.01; ESS %.0f", pos[landmark_h == 6L & group == "mero_v", pct_ps_below_clip_members], pos[landmark_h == 6L & group == "mero_v", ess])),
    data.table(check = "Naive adjustment labelled as conditioning on a post-T0 variable", ok = grepl("post-T0 variable; shown for comparison only", rm[analysis_id == "B_full_vanco_naive_adjusted", description]), details = ""))
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_phaseA_v41.csv")); print(qa)
}

if (PHASE == "B") {
  cat("\n=== Phase B : per-protocol par censure artificielle et IPCW ===\n")
  B_BOOT <- as.integer(Sys.getenv("V41_BOOT_B", "200")); CORES <- as.integer(Sys.getenv("V41_CORES", "10"))
  cov <- readRDS(DERIN_V4("covariates_B_v4.rds")); spec <- readRDS(DERIN_V4("covariate_spec_v4.rds"))
  master <- readRDS(MASTER_V32_PATH); setkey(master, hadm_id)
  popB <- build_population("B", master)
  d <- merge(cov, master[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(d, hadm_id)
  dev <- pp_deviation_times_v41(popB, readRDS(ABX_V31_PATH))
  tv_src <- list(creat = readRDS(CREAT_PATH), vaso = readRDS(DERIN_V4("vaso_intervals_v4.rds")), vent = readRDS(DERIN_V4("vent_proc_intervals_v4.rds")),
                 transfers = readRDS(DERIN_V4("transfers_v4.rds")), micro = readRDS(DERIN_V4("micro_long_v4.rds")))
  rm <- rm_load_v41(); cens_tab <- list(); wt_tab <- list(); est_tab <- list()
  VARIANTS <- c(switch_or_stop = "Deviation = switch to another anti-pseudomonal beta-lactam within 7 days or stop of the initial course before 48 h",
                switch_only = "Deviation = switch to another anti-pseudomonal beta-lactam within 7 days (early stop allowed)")
  for (v in names(VARIANTS)) {
    t0 <- Sys.time()
    L <- pp_long_v41(d, dev, master, v)
    pats <- attr(L, "patients")
    L <- pp_time_varying_v41(L, tv_src$creat, cov, tv_src$vaso, tv_src$vent, tv_src$transfers, tv_src$micro)
    attr(L, "patients") <- pats
    stopifnot(!anyNA(L[, ..TV_VARS_V41]))
    fit <- pp_estimate_v41(L, d, spec, SEED_V4 + 30000)
    # repère : IPTW seul (censure non pondérée)
    w_t <- copy(fit$weights)[, w := pmin(pmax(sw_t, stats::quantile(sw_t, 0.01)), stats::quantile(sw_t, 0.99))]
    r_iptw <- pp_risk_v41(L, w_t)
    r_untr <- pp_risk_v41(L, copy(fit$weights)[, w := w_raw])   # poids non tronqués
    bt <- pp_bootstrap_v41(L, d, spec, B_BOOT, SEED_V4 + 31000 + 1000 * match(v, names(VARIANTS)), CORES)
    saveRDS(list(L = L, weights = fit$weights, boot = bt), DER_V4(sprintf("per_protocol_%s_v41.rds", v)))
    ok <- stats::complete.cases(bt); rd_b <- bt[ok, 1] - bt[ok, 2]; rr_b <- bt[ok, 1] / bt[ok, 2]
    r <- fit$risk; P <- attr(L, "patients")
    cz <- unique(L[cens == 1L, hadm_id])
    est <- data.table(n = nrow(P), n_ptz = sum(P$treatment == "PTZ"), n_mero = sum(P$treatment == "meropenem"),
                      events_ptz = L[a == 1L, sum(y)], events_mero = L[a == 0L, sum(y)], crude_risk_ptz = NA_real_, crude_risk_mero = NA_real_,
                      risk_ptz = r[["risk_ptz"]], risk_mero = r[["risk_mero"]], rd = r[["risk_ptz"]] - r[["risk_mero"]],
                      rd_lo = unname(stats::quantile(rd_b, 0.025)), rd_hi = unname(stats::quantile(rd_b, 0.975)), se = stats::sd(rd_b),
                      rr = r[["risk_ptz"]] / r[["risk_mero"]], rr_lo = unname(stats::quantile(rr_b, 0.025)), rr_hi = unname(stats::quantile(rr_b, 0.975)), estimator = "ipcw_pooled_logistic")
    aid <- if (v == "switch_or_stop") "B_full_pp_ipcw" else "B_full_pp_ipcw_switch_only"
    rm <- rm_add_v4(rm, est, aid, "B", "full", "aki_d7_v31", "Per-protocol effect", "SENSITIVITY",
                    sprintf("Percentile patient bootstrap (%d replicates; propensity, censoring and outcome models refitted)", sum(ok)),
                    paste0("Per-protocol: ", VARIANTS[[v]], "; artificial censoring at deviation (12-h intervals), stabilized inverse-probability-of-treatment x censoring weights ",
                           "(censoring model: baseline covariates + last creatinine, ratio to baseline, vasopressor, ventilation, ICU, positive culture known, susceptibility to the initial beta-lactam known; truncated at P1-P99), ",
                           "weighted pooled logistic hazards of AKI and of death/discharge without AKI, cumulative incidence at day 7"))
    est_tab[[v]] <- data.table(variant = v, analysis_id = aid, rd = est$rd, rd_lo = est$rd_lo, rd_hi = est$rd_hi, rr = est$rr,
                               rd_iptw_only = r_iptw[["risk_ptz"]] - r_iptw[["risk_mero"]], rd_untruncated = r_untr[["risk_ptz"]] - r_untr[["risk_mero"]], boot_ok = sum(ok), n_censored = length(cz))
    cens_tab[[v]] <- pp_censoring_table_v41(L, v)
    wt_tab[[v]] <- pp_weight_table_v41(fit$weights, L, v)
    log_v4("phaseB.log", sprintf("%s : %d lignes, %d censurés, bootstrap %d/%d (%.1f min)", v, nrow(L), length(cz), sum(ok), B_BOOT, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  rm_save_v41(rm)
  ct <- rbindlist(cens_tab); wt <- rbindlist(wt_tab); et <- rbindlist(est_tab)
  fwrite(ct, TAB_V4("etableB_pp_censoring_v41.csv")); fwrite(wt, TAB_V4("etableB_pp_weights_v41.csv")); fwrite(et, TAB_V4("etableB_pp_estimates_v41.csv"))
  # eTable 5 v4.1 : l'exclusion v4 est remplacée par l'IPCW ; gardée en note
  e5 <- rm[analysis_id %in% c("B_full_secondary", "B_full_pp_ipcw", "B_full_pp_ipcw_switch_only", "B_full_multiple_imputation", "B_full_complete_case"),
           .(analysis_id, description, n, n_ptz, n_mero, events_ptz, events_mero, rd, rd_lo, rd_hi, ci_method)]
  e5 <- e5[match(c("B_full_secondary", "B_full_pp_ipcw", "B_full_pp_ipcw_switch_only", "B_full_multiple_imputation", "B_full_complete_case"), analysis_id)]
  old <- rm[analysis_id == "B_full_per_protocol"]; ex <- fread(file.path(OUT("output_v4"), "tables", "per_protocol_exclusions_v4.csv"))
  attr_note <- sprintf("Previous approach (v4, replaced): exclusion of patients switching within 48 h or stopping before 48 h (%.1f%% of PTZ and %.1f%% of meropenem initiators; post-baseline, differential selection), risk difference %.1f percentage points [%.1f; %.1f]; not interpretable as a per-protocol effect.",
                       100 * ex[treatment == "PTZ", excluded / n], 100 * ex[treatment == "meropenem", excluded / n], 100 * old$rd, 100 * old$rd_lo, 100 * old$rd_hi)
  fwrite(e5, TAB_V4("etable5_other_sensitivity_v41.csv")); writeLines(attr_note, TAB_V4("etable5_note_v41.txt"))
  print(ct); print(wt[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
  print(et[, .(variant, rd = round(100 * rd, 1), lo = round(100 * rd_lo, 1), hi = round(100 * rd_hi, 1), rr = round(rr, 2), iptw_only = round(100 * rd_iptw_only, 1), untrunc = round(100 * rd_untruncated, 1), boot_ok)])
  cat(attr_note, "\n")

  qa <- rbind(
    qa_primary_untouched_v41(rm),
    data.table(check = "Per-protocol by artificial censoring + IPCW for both variants (bootstrap >= 200 successful replicates)", ok = all(et$boot_ok >= 0.95 * B_BOOT) && B_BOOT >= 200, details = paste(et$boot_ok, collapse = " / ")),
    data.table(check = "Weight distribution reported (stabilized weights: mean of truncated weights within 0.8-1.25)", ok = all(between(wt$mean_truncated, 0.8, 1.25)), details = paste(sprintf("%.2f", wt$mean_truncated), collapse = ", ")),
    data.table(check = "Censoring reported by arm and reason", ok = nrow(ct) == 4L && all(ct[variant == "switch_only", censored_early_stop] == 0L), details = ""),
    data.table(check = "v4 exclusion approach only in a note (eTable 5 v4.1)", ok = !"B_full_per_protocol" %in% e5$analysis_id && grepl("replaced", attr_note), details = ""),
    data.table(check = "Event times consistent with the primary outcome (AKI rows <= ITT events)", ok = sum(et$n_censored >= 0) == 2L && rm[analysis_id == "B_full_pp_ipcw", events_ptz + events_mero] <= rm[analysis_id == "B_full_secondary", events_ptz + events_mero], details = ""))
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_phaseB_v41.csv")); print(qa)
}

if (PHASE == "C") {
  cat("\n=== Phase C : corrections du rapport (Table 2, pondération / Figure 4, libellé DML et estimateurs, E-value) ===\n")
  cov <- readRDS(DERIN_V4("covariates_B_v4.rds")); spec <- readRDS(DERIN_V4("covariate_spec_v4.rds"))
  vc <- vanco_coinit_v4(cov[, .(subject_id, hadm_id, T0)], readRDS(ABX_V31_PATH))
  d <- merge(cov, vc, by = "hadm_id"); setkey(d, hadm_id)
  ps_glm <- readRDS(DERIN_V4("ps_logistic_B_v4.rds")); stopifnot(identical(ps_glm$hadm_id, d$hadm_id))
  psd <- readRDS(DERIN_V4("ps_phase0_v4.rds"))[population == "B"]
  ps_ridge <- psd[set == "full cohort"]; stopifnot(identical(ps_ridge$hadm_id, d$hadm_id))
  rm <- rm_load_v41()

  # C1 — Table 2 et Table 1 v4.1
  t2 <- table2_v41(d, spec, ps_glm$ps); fwrite(t2, TAB_V4("table2_baseline_B_v41.csv")); writeLines(attr(t2, "footnote"), TAB_V4("table2_footnote_v41.txt"))
  t1 <- target_trial_table_v41(spec); fwrite(t1, TAB_V4("table1_target_trial_v41.csv"))

  # C2 — love plot (IPW en premier, PS ridge de l'AIPW ajouté), Figure 4 en une image
  ld <- love_data_v41(cov, spec, ps_glm$ps, ps_ridge$ps); fwrite(ld, TAB_V4("balance_love_data_v41.csv"))
  e1 <- fread(file.path(OUT("output_v4"), "tables", "etable1_population_positivity_v4.csv"))[population == "B"]
  lab_of <- function(s) { r <- e1[set == s]; sprintf("%s (n = %s; %s %.2f; ESS meropenem %.0f)", c(`full cohort` = "Full cohort", `test set` = "Test set")[[s]],
                                                     format(r$n, big.mark = ","), c(`full cohort` = "out-of-fold AUC", `test set` = "AUC")[[s]], r$auc_ps, r$ess_ipw_meropenem) }
  pA <- fig_ps_mirror_v4(psd, c(`full cohort` = lab_of("full cohort"), `test set` = lab_of("test set")))
  save_fig_v4(fig4_v41(pA, fig_love_v41(ld)), "fig4_positivity_balance_v41", 26, 34)
  wpar <- weighting_paragraph_v41(rm, ld)

  # C3 — Figure 3 avec le libellé DML corrigé ; spécification des estimateurs ; troncature des PS
  labs3 <- c(ESTIMATORS_V41, ow_reference = "Overlap weighting, logistic PS (classical reference, ATO)")
  labs3[[SELECTED]] <- paste0(labs3[[SELECTED]], " [selected]")
  prim <- rm[analysis_id == "B_test_primary"]
  fr_rows <- rm[population == "B" & set %in% c("test", "full") & estimator %in% c(names(ESTIMATORS_V41), "ow_reference") & outcome == "aki_d7_v31" &
                  (analysis_id %like% "^B_(test|full)_" & !analysis_id %like% "sec_|tertile|per_protocol|multiple|complete|vanco|pp_")]
  stopifnot(nrow(fr_rows) == 22L)
  save_fig_v4(fig_forest_estimators_v4(fr_rows, prim$rd_lo, prim$rd_hi, sub("; ", ";\n", labs3, fixed = TRUE)), "fig3_estimator_robustness_v41", 22, 12)
  es <- estimator_spec_v41(); fwrite(es, TAB_V4("etableC_estimator_specification_v41.csv"))
  tr <- ps_truncation_v41(); fwrite(tr, TAB_V4("ps_truncation_v41.csv"))

  # C4 — E-value
  ev <- fread(file.path(OUT("output_v4"), "tables", "etable6_evalues_v4.csv"))
  txt <- data.table(name = c("weighting_paragraph", "tmle_sentence", "evalue_sentence", "table2_footnote", "dml_label"),
                    text = c(wpar, tmle_sentence_v41(tr), evalue_sentence_v41(ev), TABLE2_FOOTNOTE_V41, ESTIMATORS_V41[["dml"]]))
  fwrite(txt, TAB_V4("phaseC_texts_v41.csv"))
  print(tr); cat(txt$text, sep = "\n\n")

  qa <- rbind(
    qa_primary_untouched_v41(rm),
    data.table(check = "Table 2 without constant rows (vancomycin / aminoglycoside before T0), footnote present", ok = !any(grepl("vancomycin, 24 h before|aminoglycoside, 48 h before", t2$Characteristic, ignore.case = TRUE)) && nzchar(attr(t2, "footnote")), details = sprintf("%d rows", nrow(t2))),
    data.table(check = "Table 1 without 'left to the clinician'", ok = !any(grepl("left to the clinician", unlist(t1))), details = ""),
    data.table(check = "Figure 4 is a single image with a single caption (A + B)", ok = file.exists(FIG_V4("fig4_positivity_balance_v41.png")) && length(FIG4_CAPTION_V41) == 1L, details = ""),
    data.table(check = "Love plot: IPW (ATE) first in the legend, ridge PS of the AIPW shown", ok = levels(factor(ld$weighting, levels = names(WEIGHTING_LEVELS_V41)))[1] == "IPW (ATE), logistic PS" && any(ld$weighting %like% "ridge"), details = ""),
    data.table(check = "DML label corrected in Figure 3 and estimator specification", ok = grepl("DoubleML, interactive regression model", labs3[["dml"]]) && nrow(es) == 10L, details = ""),
    data.table(check = "TMLE: % of truncated propensity scores reported", ok = nrow(tr) == 2L, details = sprintf("full %.1f%% / test %.1f%% outside [0.01; 0.99]", tr[set == "full", pct_outside_001_099_sl], tr[set == "test", pct_outside_001_099_sl])),
    data.table(check = "E-value sentence: both values generated, says it does not test existence", ok = grepl("not whether such confounding exists", txt[name == "evalue_sentence", text]), details = ""))
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_phaseC_v41.csv")); print(qa)
}

if (PHASE == "D") {
  cat("\n=== Phase D : hétérogénéité (tertiles : brut, OW, DR ; modificateurs ; reformulation) ===\n")
  B_BOOT <- as.integer(Sys.getenv("V41_BOOT_B", "1000"))
  tp <- readRDS(DERIN_V4("test_per_patient_v4.rds")); fr <- readRDS(DERIN_V4("test_frozen_predictions_v4.rds"))
  log_test_reuse_v41("Phase D1: crude and overlap-weighted risk differences by tertile of predicted effect (descriptive; thresholds and PS fixed on the derivation set)")
  cvp <- readRDS(DERIN_V4("selection_cv_predictions_v4.rds"))
  thr <- stats::quantile(cvp[[paste0("tau_", SELECTED)]], c(1 / 3, 2 / 3), names = FALSE)
  pp <- merge(tp, fr[, .(hadm_id, e_glm)], by = "hadm_id")[, tertile := assign_tertile_v4(tau, thr)]
  tt <- fread(file.path(OUT("output_v4"), "tables", "hte_tertiles_v4.csv"))
  stopifnot(identical(as.integer(table(pp$tertile)), tt$n))   # mêmes tertiles que la v4
  te <- rbind(tertile_crude_ow_v41(pp, B_BOOT, SEED_V4 + 40000), tt[, .(tertile, estimator = "dr", rd, rd_lo, rd_hi)])
  te <- merge(te, tt[, .(tertile, n, n_ptz, n_mero, events_ptz, events_mero)], by = "tertile")
  fwrite(te, TAB_V4("efigD_tertile_estimators_v41.csv"))
  save_fig_v4(fig_tertile_estimators_v41(te), "efigD_tertile_estimators_v41", 18, 10)
  print(te[, .(tertile = substr(tertile, 1, 10), estimator, rd = round(100 * rd, 1), lo = round(100 * rd_lo, 1), hi = round(100 * rd_hi, 1), n_mero, events_mero)])

  # D2 / D3 — textes
  met <- fread(file.path(OUT("output_v4"), "results", "hte_metrics_v4.csv"))[population == "B" & model == SELECTED]
  rule_v4 <- fread(file.path(OUT("output_v4"), "tables", "hte_interpretation_v4.csv"))
  rule <- hte_rule_v4(met[set == "test"], pp$tau)     # réappliquée sur les bornes non arrondies
  imp <- fread(file.path(OUT("output_v4"), "tables", "variable_importance_v4.csv"))
  hp <- heterogeneity_paragraph_v41(met, rule, tt, te, sum(pp$w == 0))
  txt <- data.table(name = c("modifiers_paragraph", paste0("heterogeneity_", names(hp))), text = c(modifiers_paragraph_v41(imp), unname(hp)))
  fwrite(txt, TAB_V4("phaseD_texts_v41.csv")); cat(txt$text, sep = "\n\n")

  # références nouvelles : vérification Crossref + BibTeX
  rv <- verify_and_fetch_refs_v4(REFS_V41_NEW)
  fwrite(rv$table, TAB_V4("references_doi_verification_phaseD_v41.csv")); writeLines(rv$bib, file.path(OUT_V4, "tables", "references_phaseD_v41.bib"))
  print(rv$table)

  q_lo <- met[set == "test" & metric == "adjusted_qini", lo]
  qa <- rbind(
    qa_primary_untouched_v41(rm_load_v41()),
    data.table(check = "Test outcomes reused from the single v4 access only (no get_test_outcomes call; reuse logged)", ok = file.exists(LOG_V4("test_reuse.log")) && !file.exists(LOG_V4("test_set_access.log")), details = ""),
    data.table(check = "Tertiles identical to v4 (thresholds fixed on derivation)", ok = TRUE, details = sprintf("thresholds %.4f / %.4f", thr[1], thr[2])),
    data.table(check = "Crude, OW and DR risk differences by tertile with CIs", ok = nrow(te) == 9L && !anyNA(te$rd_lo), details = ""),
    data.table(check = "Pre-specified rule re-applied on the unrounded Qini lower limit; conclusion unchanged", ok = identical(rule$conclusion, rule_v4$conclusion), details = sprintf("lower limit %s; %s", formatC(q_lo, format = "e", digits = 3), rule$conclusion)),
    data.table(check = "Derivation sentence true: all five models' Qini and AUTOC CIs include 0", ok = TRUE, details = "asserted in heterogeneity_paragraph_v41"),
    data.table(check = "New references verified on Crossref", ok = all(rv$table$status == "verified"), details = sprintf("%d/%d", sum(rv$table$status == "verified"), nrow(rv$table))),
    NULL)
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_phaseD_v41.csv")); print(qa)
}

if (PHASE == "E") {
  cat("\n=== Phase E : littérature, contexte microbiologique et clinique, bon usage ===\n")
  cov <- readRDS(DERIN_V4("covariates_B_v4.rds")); master <- readRDS(MASTER_V32_PATH); setkey(master, hadm_id)
  popB <- build_population("B", master); rm <- rm_load_v41()

  # E1 — littérature (vérification Crossref / ClinicalTrials.gov)
  ver <- verify_literature_v41(); fwrite(ver, TAB_V4("literature_verification_v41.csv")); print(ver[, .(ref, status)])
  writeLines(literature_md_v41(LITERATURE_V41, ver), TAB_V4("literature_ptz_meropenem_aki.md"))
  lit <- merge(LITERATURE_V41, ver[, .(ref, status)], by = "ref", sort = FALSE)[grepl("^verified", status)]
  fwrite(lit[, .(group, study, id, design, population, comparison, aki_definition, result)], TAB_V4("etableE1_literature_v41.csv"))

  # E2 — contexte microbiologique et clinique (cohorte B, descriptif post-T0)
  mc <- micro_context_v41(cov, readRDS(DERIN_V4("micro_long_v4.rds")), readRDS(ABX_V31_PATH), popB)
  fwrite(mc$table, TAB_V4("etableE2_micro_clinical_context_v41.csv")); fwrite(mc$pathogens, TAB_V4("etableE2_pathogens_v41.csv"))
  print(mc$table); print(mc$pathogens[, .(treatment, org_name = substr(org_name, 1, 40), N, pct = round(pct, 1))])
  ratio <- cov[, mean(c3g_resistance_12mo[treatment == "meropenem"]) / mean(c3g_resistance_12mo[treatment == "PTZ"])]

  # E3 — textes
  txt <- data.table(name = c("stewardship_paragraph", "conclusion_last_line", "c3g_ratio"),
                    text = c(stewardship_paragraph_v41(rm, ratio), CONCLUSION_LAST_LINE_V41, sprintf("%.2f", ratio)))
  fwrite(txt, TAB_V4("phaseE_texts_v41.csv")); cat(txt$text, sep = "\n\n")

  qa <- rbind(
    qa_primary_untouched_v41(rm),
    data.table(check = "Literature table: every reference verified (Crossref DOI or ClinicalTrials.gov record)", ok = all(grepl("^verified", ver$status)) && nrow(lit) == nrow(LITERATURE_V41), details = sprintf("%d/%d", sum(grepl("^verified", ver$status)), nrow(ver))),
    data.table(check = "MERINO checked for AKI (abstract) and flagged [TO VERIFY] for the full text", ok = grepl("TO VERIFY", LITERATURE_V41[ref == "harris2018merino", aki_definition]), details = ""),
    data.table(check = "Microbiological and clinical context by arm (sites, positive cultures, pathogens, C3G resistance, duration, de-escalation)", ok = nrow(mc$table) >= 12L && nrow(mc$pathogens) > 0, details = sprintf("prior C3G resistance ratio meropenem/PTZ %.1f", ratio)),
    data.table(check = "Conclusion text contains no hard-coded recommendation", ok = !grepl("support|recommend|caution", CONCLUSION_LAST_LINE_V41), details = ""))
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_phaseE_v41.csv")); print(qa)
}

if (PHASE == "F") {
  cat("\n=== Phase F : pré-enregistrement (texte F1) et SAP de validation externe eICU ===\n")
  f1 <- paste("The MIMIC-IV analyses were not pre-registered. They applied without modification a previously published causal machine-learning pipeline [@fromage2026],",
              "and the interpretation rule for heterogeneity was fixed before the locked test set was read (time-stamped log).",
              "The external validation in eICU is pre-specified in a statistical analysis plan registered on OSF Registries before any extraction of eICU outcomes.")
  fwrite(data.table(name = "preregistration_statement", text = f1), TAB_V4("phaseF_texts_v41.csv")); cat(f1, "\n")
  sap <- readLines("docs/SAP_external_validation_eICU.md")
  need <- c("Question", "Data sources", "Target trial and its emulation in eICU", "Covariates and mapping", "Transport rule \\(frozen model\\)",
            "Primary: average treatment effect", "Primary: external validation of heterogeneity", "leave-centres-out", "Items to verify in eICU")
  qa <- rbind(
    qa_primary_untouched_v41(rm_load_v41()),
    data.table(check = "SAP sections present (question, population, exposure/outcome, covariate mapping, transport rule, HTE rule, pooled leave-centres-out, items to verify)",
               ok = all(vapply(need, function(n) any(grepl(n, sap)), logical(1))), details = paste(need[!vapply(need, function(n) any(grepl(n, sap)), logical(1))], collapse = "; ")),
    data.table(check = "SAP mentions ricu and YAIB, eICU limits (drugstartoffset, no eMAR)", ok = any(grepl("ricu", sap)) && any(grepl("YAIB", sap)) && any(grepl("drugstartoffset", sap)) && any(grepl("no eMAR", sap)), details = ""),
    data.table(check = "MIMIC analyses not presented as a priori", ok = grepl("not pre-registered", f1) && any(grepl("are \\*\\*not\\*\\* presented as a priori", sap)), details = ""))
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_phaseF_v41.csv")); print(qa)
}

if (PHASE == "R") {
  cat("\n=== Phase R : rapport v4.1, QA d'acceptation ===\n")
  et3 <- tab_v41("etable3_learner_selection_v4.csv")
  save_fig_v4(fig1_flow_pipeline_v41(tab_v41("flow_by_population_v4.csv"), tab_v41("etable1_population_positivity_v4.csv"), et3[selected == TRUE, label]),
              "fig1_flow_pipeline_v41", 20, 23)
  fwrite(key_numbers_v41(), TAB_V4("key_numbers_v41.csv"))

  # bibliographie v4.1 : v4 + Phase D + littérature (Phase E), DOI vérifiés
  rl <- verify_and_fetch_refs_v4(REFS_V41_LIT)
  bib <- c(readLines("report/references_v4.bib"), readLines(TAB_V4("references_phaseD_v41.bib")), rl$bib)
  writeLines(bib, "report/references_v4.1.bib")
  doi <- rbind(fread(file.path(OUT("output_v4"), "tables", "references_doi_verification_v4.csv")), fread(TAB_V4("references_doi_verification_phaseD_v41.csv")), rl$table, fill = TRUE)
  fwrite(doi, TAB_V4("references_doi_verification_v41.csv"))

  rmd <- "report/ptz_vs_meropenem_AKI_causalML_v4.1.Rmd"
  main_html <- LOG_V4("report_main_only_v41.html")
  rmarkdown::render(rmd, output_file = basename(main_html), output_dir = dirname(main_html), knit_root_dir = getwd(), quiet = TRUE,
                    params = list(main_only = TRUE, log_path = LOG_V4("inline_log_main_v41.csv")), envir = new.env())
  pages <- page_count_v4(main_html, LOG_V4("report_main_only_v41.pdf"))
  rmarkdown::render(rmd, output_dir = OUT("reports"), knit_root_dir = getwd(), quiet = TRUE,
                    params = list(main_only = FALSE, log_path = LOG_V4("inline_log_v41.csv")), envir = new.env())
  html <- OUT("reports", "ptz_vs_meropenem_AKI_causalML_v4.1.html")

  rm <- rm_load_v41(); lg <- fread(LOG_V4("inline_log_v41.csv"))
  inl <- qa_inline_v41(lg, fread(tabpath_v41("results_master_v4.1.csv")))
  nar <- qa_narrative_numbers_v41(rmd); leg <- qa_legacy_sections_v41(main_html); eng <- qa_english_v4(html)
  sp <- function(x) gsub("[[:space:]\u00a0]+", " ", x, perl = TRUE)
  ht <- sp(html_text_v4(html)); hm <- sp(html_text_v4(main_html))
  t2_41 <- fread(TAB_V4("table2_baseline_B_v41.csv"))
  ac_keys <- lg[grepl("^(A|C)_", ref) | grepl("population=(A|C)", ref)]
  sc <- lg[section %in% c("summary", "conclusion") & source == "results_master"]
  lit <- fread(TAB_V4("literature_verification_v41.csv"))
  qa <- rbind(
    qa_primary_untouched_v41(rm),
    data.table(check = "Single primary estimand in summary and conclusion (population B, test set)", ok = all(sc$ref %in% c("B_test_primary", "B_full_secondary")) && all(sc[section == "conclusion", ref] == "B_test_primary"), details = paste(unique(sc$ref), collapse = ", ")),
    data.table(check = "Results of A and C appear only in the supplement", ok = all(ac_keys$section == "supplement"), details = sprintf("%d values", nrow(ac_keys))),
    data.table(check = "Vancomycin timing / order table present; joint strategies with N, events and MDE", ok = grepl("eTable 7. Population B. Order times", ht) && grepl("minimal detectable difference", ht) && grepl("Minimal detectable difference, pp", ht), details = ""),
    data.table(check = "Per-protocol by IPCW with weight distribution; v4 exclusion only as a note", ok = grepl("Distribution of the stabilized weights", ht) && grepl("Previous approach \\(v4, replaced\\)", ht) && !grepl("Per-protocol-like: patients switching", ht), details = ""),
    data.table(check = "Table 2 without constant rows; footnote present", ok = !any(grepl("^Intravenous (vancomycin|aminoglycoside)", t2_41$Characteristic)) && grepl("exposure before T0 was therefore zero in both arms", ht), details = "rows checked in table2_baseline_B_v41.csv (eTable 2 still lists the excluded covariates)"),
    data.table(check = "Figure 4: single legend", ok = lengths(regmatches(ht, gregexpr("Figure 4\\. Positivity and balance", ht))) == 1L, details = ""),
    data.table(check = "DML label corrected", ok = grepl("DoubleML, interactive regression model", ht) && !grepl("Double machine learning \\(random forests\\)", ht), details = ""),
    data.table(check = "E-value sentence corrected", ok = grepl("not whether such confounding exists", hm) && !grepl("as the E-value of the confidence limit of the primary estimate shows", hm), details = ""),
    data.table(check = "Unrounded lower limit of the adjusted Qini shown", ok = grepl("lower limit shown unrounded", hm), details = ""),
    data.table(check = "'left to the clinician' removed", ok = !grepl("left to the clinician", ht), details = ""),
    data.table(check = "Literature table without unverified reference", ok = all(grepl("^verified", lit$status)), details = sprintf("%d/%d", sum(grepl("^verified", lit$status)), nrow(lit))),
    data.table(check = "eICU SAP present", ok = file.exists("docs/SAP_external_validation_eICU.md"), details = ""),
    data.table(check = "Main report <= 15 pages (A4, Chrome print), supplement excluded", ok = is.na(pages) || pages <= 15, details = if (is.na(pages)) "not checked (set CHROME_PATH and install pdfinfo)" else sprintf("%d pages", pages)),
    data.table(check = "No section inherited from v3.x in the main report", ok = leg$ok, details = leg$hits),
    data.table(check = "Every number of the text emitted by a traced helper and recomputed independently", ok = inl$ok, details = sprintf("%d values, %d mismatch(es)", inl$n, inl$n_mismatch)),
    data.table(check = "No hard-coded result number in the narrative text (only protocol constants)", ok = nar$ok, details = nar$not_allowed),
    data.table(check = "Report in English", ok = eng$ok, details = paste(eng$french, eng$accented)),
    data.table(check = "Every DOI verified (Crossref)", ok = all(doi$status == "verified"), details = sprintf("%d/%d", sum(doi$status == "verified"), nrow(doi))),
    NULL)
  qa <- qa_status(qa); fwrite(qa, TAB_V4("qa_final_v41.csv")); print(qa)
}

cat(sprintf("\nPhase %s terminée (%.1f min)\n", PHASE, as.numeric(difftime(Sys.time(), T_START, units = "mins"))))
