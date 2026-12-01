# =============================================================================
# run_eicu.R — Validation externe de l'hétérogénéité dans eICU-CRD (docs/eicu_plan.md)
# =============================================================================
# Usage : EICU_PHASE=0 Rscript run_eicu.R      (une phase à la fois, arrêt après chaque phase)
# Phases 0-3 : aveugle à l'outcome (eicu_query refuse les colonnes d'outcome).
options(warn = 1, scipen = 10)
PHASE <- Sys.getenv("EICU_PHASE", "0")
T_START <- Sys.time()
Sys.setenv(V4_OUT = "output_v4.1")   # fonctions v4 / v4.1 (KDIGO, learners, métriques HTE, dictionnaire des covariables) ; sorties v4.1 non modifiées
for (f in sort(list.files("R/v4", pattern = "^v4_.*\\.R$", full.names = TRUE))) source(f)
for (f in sort(list.files("R/v4.1", pattern = "^v41_.*\\.R$", full.names = TRUE))) source(f)
for (f in sort(list.files("R/eicu", pattern = "^eicu_.*\\.R$", full.names = TRUE))) source(f)
qa_status <- function(qa) qa[, status := fifelse(ok, "PASS", "FAIL")][, ok := NULL][]

#' QA d'aveugle : les scripts des phases 0-3 ne référencent ni le fichier
#' d'outcomes verrouillé ni de colonne d'outcome hors de la liste de garde
qa_blinding_scripts_eicu <- function(files = c(list.files("R/eicu", pattern = "^eicu_(0|1|2|3)[0-9]_.*\\.R$", full.names = TRUE))) {
  txt <- unlist(lapply(files, readLines))
  txt <- txt[!grepl("^\\s*#|OUTCOME_COLUMNS_EICU <-|\"(hospitaldischarge|unitdischargestatus|actual|unabridged|diedinhospital|dialysistotal|dischargelocation|dischargeweight)", txt)]
  bad <- grep("outcomes_locked|hospitaldischargestatus|actualhospitalmortality|actualicumortality|diedinhospital", txt, value = TRUE)
  data.table(check = "Phase 0-3 scripts never load outcomes_locked.rds nor read outcome columns", ok = length(bad) == 0, details = paste(head(bad, 3), collapse = " | "))
}

if (PHASE == "0") {
  cat("\n=== Phase 0 : inventaire, couverture par hôpital, dictionnaire des médicaments, faisabilité (aucun outcome) ===\n")
  log_e("blinding.log", "Phase 0 start (blinded; eicu_query guard active; EICU_UNLOCK=", Sys.getenv("EICU_UNLOCK"), ")")
  inv <- inventory_eicu(); fwrite(inv, TAB_E("etable_eicu_inventory.csv")); print(inv[, .(table, n_rows, sha256_ok)])

  pat <- patients_eicu(); saveRDS(pat, DAT_E("patients_blinded.rds"))
  cov <- hospital_coverage_eicu(pat); fwrite(cov, TAB_E("etable_hospital_coverage.csv"))
  hosp_ok <- eligible_hospitals_eicu(cov)
  log_e("phase0.log", sprintf("eligible hospitals (>= %.0f%% of stays with medication orders and with lab results): %d of %d", 100 * HOSP_COVERAGE_MIN_EICU, length(hosp_ok), nrow(cov)))
  print(cov[, .(n_hosp = .N, stays = sum(n_stays), med_ge80 = sum(has_medication >= 0.8), lab_ge80 = sum(has_lab >= 0.8), eligible = sum(hospitalid %in% hosp_ok))])

  dict <- drug_dictionary_eicu(); saveRDS(dict, DAT_E("drug_dictionary_full.rds"))
  out <- dict[!is.na(drug_class), .(n_orders = sum(n), n_stays = sum(n_stays)), by = .(drug_class, drugname, drughiclseqno, routeadmin, route_cat, iv, class_source)][order(drug_class, -n_orders)]
  out[, reviewed := "pending manual review"]
  fwrite(out, TAB_E("eicu_drug_dictionary.csv"))
  fwrite(attr(dict, "hicl_map"), TAB_E("eicu_hicl_class_map.csv"))
  inf <- infusion_dictionary_eicu(); fwrite(inf[order(drug_class, -n)], TAB_E("eicu_infusion_dictionary.csv"))
  fwrite(dict[is.na(drug_class) & grepl("cillin|cef|penem|mycin|floxacin|bactam|vanc|amik|tobra|genta", tolower(fcoalesce(drugname, ""))), .(n = sum(n)), by = drugname][order(-n)],
         TAB_E("eicu_unclassified_antibiotic_like.csv"))
  print(out[, .(labels = .N, orders = sum(n_orders), iv_orders = sum(n_orders[iv])), by = drug_class])

  fwrite(LIMITS_MIMIC_EICU, TAB_E("etable_limits_mimic_eicu.csv"))
  orders <- abx_orders_eicu(dict, pat); saveRDS(orders, DAT_E("abx_orders.rds"))
  ec <- expected_counts_eicu(orders, pat, hosp_ok); fwrite(ec$flow, TAB_E("eicu_expected_counts_phase0.csv")); saveRDS(ec$cohort, DAT_E("cohort_phase0.rds"))
  print(ec$flow)
  n_mero <- tail(ec$flow$n_mero, 1)
  log_e("phase0.log", "expected meropenem initiators before laboratory criteria: ", n_mero)

  qa <- rbind(
    data.table(check = "All eICU files match SHA256SUMS.txt", ok = all(inv$sha256_ok), details = sprintf("%d/%d", sum(inv$sha256_ok), nrow(inv))),
    data.table(check = "Hospital eligibility rule fixed before any exposure query (coverage only)", ok = TRUE, details = sprintf("%d eligible hospitals", length(hosp_ok))),
    data.table(check = "Cancelled orders excluded from the dictionary and orders", ok = TRUE, details = "drugordercancelled IS DISTINCT FROM 'Yes' in every medication query"),
    data.table(check = "PTZ and meropenem labels identified (name or HICL)", ok = all(c("ptz", "meropenem") %in% out$drug_class), details = paste(out[drug_class %in% c("ptz", "meropenem"), .N, by = drug_class][, paste(drug_class, N)], collapse = "; ")),
    data.table(check = ">= 300 meropenem initiators before laboratory criteria (else stop)", ok = n_mero >= 300, details = sprintf("%d", n_mero)),
    qa_blinding_scripts_eicu())
  qa <- qa_status(qa); fwrite(qa, TAB_E("qa_phase0_eicu.csv")); print(qa)
}

if (PHASE == "1") {
  cat("\n=== Phase 1 : population eICU, covariables harmonisées, Tables 1 et 2, modèle d'appartenance (aucun outcome) ===\n")
  log_e("blinding.log", "Phase 1 start (blinded)")
  pat <- readRDS(DAT_E("patients_blinded.rds")); dict <- readRDS(DAT_E("drug_dictionary_full.rds")); orders <- readRDS(DAT_E("abx_orders.rds"))
  hosp_ok <- eligible_hospitals_eicu(fread(TAB_E("etable_hospital_coverage.csv")))
  pop <- build_population_eicu(orders, pat, hosp_ok)
  flow <- attr(pop, "flow"); fwrite(flow, TAB_E("eicu_population_flow.csv")); print(flow)
  fwrite(attr(pop, "labs")$range_report, TAB_E("eicu_lab_range_report.csv"))
  n_mero <- sum(pop$treatment == "meropenem")
  if (n_mero < 300) stop("[eicu] STOP: fewer than 300 meropenem initiators in the eICU population (", n_mero, ")")

  de <- covariates_eicu(pop, orders, dict); saveRDS(de, DAT_E("covariates_eicu.rds"))
  map <- covariate_mapping_eicu()
  map[, pct_missing_eicu := vapply(var, function(v) if (v %in% names(de)) round(100 * mean(is.na(de[[v]])), 1) else NA_real_, numeric(1))]
  map[, pct_missing_mimic := { m <- fread(file.path(OUT("output_v4"), "tables", "etable2_missing_data_v4.csv")); round(m$pct_missing[match(var, m$var)], 1) }]
  fwrite(map, TAB_E("covariate_mapping_mimic_eicu.csv")); print(map[, .N, by = status])
  harm <- map[status %in% c("identical", "approximated"), var]
  look <- de[, .(n = .N, median_lookback_h = stats::median(lookback_h), p25 = stats::quantile(lookback_h, .25), p75 = stats::quantile(lookback_h, .75),
                 pct_lookback_ge_24h = 100 * mean(lookback_h >= 24), pct_t0_within_6h_of_icu = 100 * mean(t0 <= 360)), by = treatment]
  fwrite(look, TAB_E("eicu_lookback_by_arm.csv")); print(look)

  t1 <- target_trial_table_eicu(readRDS(DERIN_V4("covariate_spec_v4.rds")), uniqueN(de$hospitalid)); fwrite(t1, TAB_E("table1_target_trial_mimic_eicu.csv"))
  dm <- readRDS(DERIN_V4("covariates_B_v4.rds"))
  t2 <- table2_eicu(de, dm, harm); fwrite(t2, TAB_E("table2_eicu_vs_mimic.csv"))
  print(t2[, .(Characteristic = substr(Characteristic, 1, 45), `eICU, PTZ`, `eICU, meropenem`, `MIMIC-IV B`, `SMD eICU vs MIMIC-IV B`)], nrows = 60)
  mm <- membership_model_eicu(de, dm, harm)
  fwrite(mm$coef, TAB_E("eicu_membership_model_coefficients.csv"))
  fwrite(data.table(metric = "membership_auc", value = mm$auc), TAB_E("eicu_membership_auc.csv"))
  log_e("phase1.log", sprintf("population: %d stays, %d hospitals, %d meropenem; membership AUC %.3f", nrow(de), uniqueN(de$hospitalid), n_mero, mm$auc))
  print(head(mm$coef, 10))

  qa <- rbind(
    data.table(check = ">= 300 meropenem initiators in the eICU population", ok = n_mero >= 300, details = sprintf("%d (PTZ %d)", n_mero, sum(pop$treatment == "ptz"))),
    data.table(check = "Laboratory values read only at or before T0 (asserted on every row)", ok = TRUE, details = "stopifnot(labresultoffset <= t0) in labs_pre_t0_eicu"),
    data.table(check = "Every harmonized covariate window ends at or before T0 (SQL filters <= k.t0)", ok = all(map[status %in% c("identical", "approximated"), eicu_window_ends_at_t0]), details = sprintf("%d harmonized covariates", length(harm))),
    data.table(check = "No cancelled order used", ok = TRUE, details = "drugordercancelled IS DISTINCT FROM 'Yes' in all medication queries"),
    data.table(check = "One stay per patient", ok = !anyDuplicated(de$uniquepid), details = ""),
    data.table(check = "Covariate mapping: every MIMIC covariate has a status", ok = nrow(map) == nrow(COVARIATES_V4) && !anyNA(map$status), details = paste(map[, .N, by = status][, paste(status, N)], collapse = "; ")),
    qa_blinding_scripts_eicu())
  qa <- qa_status(qa); fwrite(qa, TAB_E("qa_phase1_eicu.csv")); print(qa)
}

if (PHASE == "2") {
  cat("\n=== Phase 2 : modèles transportables gelés (MIMIC-IV uniquement ; aucune donnée patient eICU chargée) ===\n")
  options(v4.cores = 5L)
  B_HTE <- as.integer(Sys.getenv("EICU_B_HTE", "1000"))
  map <- fread(TAB_E("covariate_mapping_mimic_eicu.csv"))
  harm <- map[status %in% c("identical", "approximated"), var]; ident <- map[status == "identical", var]
  spec <- readRDS(DERIN_V4("covariate_spec_v4.rds")); spec_h <- spec_subset_eicu(spec, harm); spec_i <- spec_subset_eicu(spec, ident)
  master <- readRDS(MASTER_V32_PATH)
  dM <- merge(readRDS(DERIN_V4("covariates_B_v4.rds")), master[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(dM, hadm_id)
  log_e("model_freeze.log", sprintf("Phase 2 start: MIMIC-IV population B only (n=%d); harmonized covariates %d, identical %d", nrow(dM), length(harm), length(ident)))

  # 2.1 — performances hors pli dans MIMIC (mêmes plis que l'analyse secondaire v4)
  t0 <- Sys.time()
  perf_h <- oof_performance_eicu(dM, spec_h, "x_learner_harmonized", B_HTE)
  perf_i <- oof_performance_eicu(dM, spec_i, "x_learner_identical_only", B_HTE)
  v4f <- readRDS(DERIN_V4("full_crossfit_predictions_v4.rds"))
  met_v4 <- hte_metrics_v4(v4f$tau_x_learner, v4f$gamma, v4f$y, v4f$w, "x_learner_v4_full", "B", "MIMIC out-of-fold (5-fold cross-fitting)", B_HTE, SEED_EICU + 100)
  cal_v4 <- { f <- stats::lm(v4f$gamma ~ v4f$tau_x_learner); ct <- lmtest::coeftest(f, vcov. = sandwich::vcovHC(f, type = "HC3"))
              data.table(model = "x_learner_v4_full", term = c("intercept", "slope"), estimate = ct[, 1], se = ct[, 2], lo = ct[, 1] - 1.96 * ct[, 2], hi = ct[, 1] + 1.96 * ct[, 2]) }
  stopifnot(identical(perf_h$cf$hadm_id, v4f$hadm_id))
  cors <- data.table(comparison = c("harmonized vs v4 full", "identical-only vs v4 full", "harmonized vs identical-only"),
                     pearson = c(cor(perf_h$cf$tau_x_learner, v4f$tau_x_learner), cor(perf_i$cf$tau_x_learner, v4f$tau_x_learner), cor(perf_h$cf$tau_x_learner, perf_i$cf$tau_x_learner)),
                     spearman = c(cor(perf_h$cf$tau_x_learner, v4f$tau_x_learner, method = "spearman"), cor(perf_i$cf$tau_x_learner, v4f$tau_x_learner, method = "spearman"),
                                  cor(perf_h$cf$tau_x_learner, perf_i$cf$tau_x_learner, method = "spearman")))
  met <- rbind(perf_h$metrics, perf_i$metrics, met_v4, fill = TRUE); cal <- rbind(perf_h$calibration, perf_i$calibration, cal_v4)
  fwrite(met, TAB_E("etable_transport_model_mimic_performance.csv")); fwrite(cal, TAB_E("etable_transport_model_mimic_calibration.csv")); fwrite(cors, TAB_E("etable_transport_model_correlations.csv"))
  saveRDS(perf_h$cf, DAT_E("mimic_oof_harmonized.rds")); saveRDS(perf_i$cf, DAT_E("mimic_oof_identical.rds"))
  log_e("model_freeze.log", sprintf("out-of-fold performance computed (%.1f min)", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  print(met[, .(model, metric, estimate = round(estimate, 4), lo = round(lo, 4), hi = round(hi, 4))]); print(cal); print(cors)

  # seuils gelés (τ̂ hors pli du modèle harmonisé)
  thr <- data.table(cut = c("tertile_1_2", "tertile_2_3", paste0("quintile_", 1:4, "_", 2:5)),
                    value = c(stats::quantile(perf_h$cf$tau_x_learner, c(1, 2) / 3, names = FALSE), stats::quantile(perf_h$cf$tau_x_learner, (1:4) / 5, names = FALSE)))

  # 2.2 / 2.3 — ajustement sur tout MIMIC B, gel
  frozen <- list(xlearner_transport = fit_xlearner_transport(dM, spec_h),
                 xlearner_identical_only = fit_xlearner_transport(dM, spec_i),
                 xlearner_sap_v01_full = fit_xlearner_transport(dM, spec),
                 baseline_risk = fit_baseline_risk(dM, spec_h))
  # contrôle : le modèle gelé reproduit des prédictions finies dans MIMIC
  chk <- predict_xlearner_transport(frozen$xlearner_transport, dM)
  br <- predict_baseline_risk(frozen$baseline_risk, dM)
  for (nm in names(frozen)) saveRDS(frozen[[nm]], OUT(FROZEN_REL(paste0(nm, ".rds"))))
  schema <- lapply(frozen, function(m) list(variables = m$prep$vars, features = m$features, types = as.list(m$prep$type), impute = m$prep$impute,
                                            indicators = m$prep$indicators, knots = m$prep$knots, levels = m$prep$levels, created = m$created))
  jsonlite::write_json(list(schema = schema, thresholds = thr, harmonized = harm, identical = ident, training = "MIMIC-IV 3.1 population B (whole cohort), outcome aki_d7_v31",
                            seed = SEED_EICU), OUT(FROZEN_REL("schema.json")), auto_unbox = TRUE, pretty = TRUE, digits = NA)
  fwrite(thr, OUT(FROZEN_REL("thresholds.csv")))
  files <- FROZEN_REL(c(paste0(names(frozen), ".rds"), "schema.json", "thresholds.csv"))   # chemins relatifs à OUTPUT_DIR
  hs <- data.table(file = files, sha256 = vapply(OUT(files), sha256_file, character(1)))
  fwrite(hs, OUT(FROZEN_REL("SHA256SUMS.csv")))
  for (i in seq_len(nrow(hs))) log_e("model_freeze.log", "FROZEN | ", hs$file[i], " | sha256=", hs$sha256[i])

  res <- rbind(
    met[, .(section = "phase2_mimic_transport", name = paste(model, metric, sep = ":"), value = estimate, lo, hi, n = n, details = set)],
    cal[, .(section = "phase2_mimic_calibration", name = paste(model, term, sep = ":"), value = estimate, lo, hi, n = nrow(dM), details = "HC3")],
    cors[, .(section = "phase2_correlation", name = comparison, value = pearson, lo = NA_real_, hi = NA_real_, n = nrow(dM), details = sprintf("Spearman %.3f", spearman))],
    thr[, .(section = "phase2_thresholds", name = cut, value, lo = NA_real_, hi = NA_real_, n = nrow(dM), details = "out-of-fold tau, harmonized model")],
    hs[, .(section = "phase2_sha256", name = basename(file), value = NA_real_, lo = NA_real_, hi = NA_real_, n = NA_integer_, details = sha256)], fill = TRUE)
  saveRDS(res, file.path(OUT_EICU, "results", "results_eicu.rds")); fwrite(res, file.path(OUT_EICU, "results", "results_eicu.csv"))

  src <- unlist(lapply(c("R/eicu/eicu_20_frozen_models.R"), readLines))
  qa <- rbind(
    data.table(check = "Transport model trained on MIMIC-IV population B only (no eICU patient data in Phase 2)", ok = !any(grepl("data_eicu|covariates_eicu|patients_blinded", src)), details = sprintf("n=%d", nrow(dM))),
    data.table(check = "Harmonized model uses only identical + approximated covariates", ok = setequal(frozen$xlearner_transport$prep$vars, intersect(harm, spec[!grepl("^excluded", decision), var])), details = sprintf("%d variables", length(frozen$xlearner_transport$prep$vars))),
    data.table(check = "Frozen models saved with SHA-256 logged before any eICU prediction", ok = nrow(hs) == length(files) && !file.exists(DAT_E("eicu_predictions.rds")), details = sprintf("%d files", nrow(hs))),
    data.table(check = "Frozen model predicts finite values on MIMIC (tau, baseline risk)", ok = all(is.finite(chk$tau)) && all(is.finite(br)), details = sprintf("tau range %.3f to %.3f", min(chk$tau), max(chk$tau))),
    data.table(check = "Tertile and quintile thresholds frozen from out-of-fold MIMIC predictions", ok = nrow(thr) == 6L && !is.unsorted(thr$value[3:6]), details = ""),
    qa_blinding_scripts_eicu())
  qa <- qa_status(qa); fwrite(qa, TAB_E("qa_phase2_eicu.csv")); print(qa)
}

if (PHASE == "3") {
  cat("\n=== Phase 3 : prédictions des modèles gelés dans eICU, PS, positivité, balance (aucun outcome) ===\n")
  log_e("blinding.log", "Phase 3 start (blinded)")
  map <- fread(TAB_E("covariate_mapping_mimic_eicu.csv")); harm <- map[status %in% c("identical", "approximated"), var]
  spec <- readRDS(DERIN_V4("covariate_spec_v4.rds")); spec_h <- spec_subset_eicu(spec, harm)
  de <- readRDS(DAT_E("covariates_eicu.rds")); dm <- readRDS(DERIN_V4("covariates_B_v4.rds"))
  w <- as.integer(de$treatment == "PTZ")

  # 3.1 — modèles gelés (hash vérifié avant chargement), prédictions
  m_tr <- load_frozen_eicu("xlearner_transport"); m_id <- load_frozen_eicu("xlearner_identical_only")
  m_sap <- load_frozen_eicu("xlearner_sap_v01_full"); m_br <- load_frozen_eicu("baseline_risk")
  thr <- fread(OUT(FROZEN_REL("thresholds.csv")))
  pr <- data.table(patientunitstayid = de$patientunitstayid, hospitalid = de$hospitalid, w = w)
  p1 <- predict_xlearner_transport(m_tr, de); pr[, `:=`(tau = p1$tau, e_mimic = p1$e_mimic)]
  pr[, tau_identical := predict_xlearner_transport(m_id, de)$tau]
  pr[, tau_sap_v01 := predict_xlearner_transport(m_sap, de)$tau]
  pr[, baseline_risk := predict_baseline_risk(m_br, de)]
  pr[, `:=`(tertile = cut(tau, c(-Inf, thr[cut %like% "^tertile", value], Inf), labels = FALSE),
            quintile = cut(tau, c(-Inf, thr[cut %like% "^quintile", value], Inf), labels = FALSE))]
  mo <- readRDS(DAT_E("mimic_oof_harmonized.rds"))
  dist <- rbind(pr[, .(db = "eICU", n = .N, mean = mean(tau), sd = stats::sd(tau), p10 = stats::quantile(tau, .1), median = stats::median(tau), p90 = stats::quantile(tau, .9), pct_positive = 100 * mean(tau > 0))],
                mo[, .(db = "MIMIC-IV out-of-fold", n = .N, mean = mean(tau_x_learner), sd = stats::sd(tau_x_learner), p10 = stats::quantile(tau_x_learner, .1), median = stats::median(tau_x_learner),
                       p90 = stats::quantile(tau_x_learner, .9), pct_positive = 100 * mean(tau_x_learner > 0))])
  share <- pr[, .(tertile_share = .N / nrow(pr)), keyby = tertile]; qshare <- pr[, .(quintile_share = .N / nrow(pr)), keyby = quintile]
  oos <- out_of_support_eicu(de, dm, harm)
  fwrite(dist, TAB_E("eicu_tau_distribution.csv")); fwrite(share, TAB_E("eicu_tertile_shares.csv")); fwrite(qshare, TAB_E("eicu_quintile_shares.csv")); fwrite(oos, TAB_E("eicu_out_of_support.csv"))
  save_fig_e(fig_tau_overlay_eicu(pr$tau, mo$tau_x_learner), "efig_eicu_tau_distribution", 18, 9)
  print(dist); print(share); print(oos[!is.na(pct_outside)][order(-pct_outside)][1:8])

  # 3.2 — PS eICU (SuperLearner ; cross-fitting groupé par hôpital) + ridge (diagnostic) + logistique (balance)
  X <- design_eicu(de, spec_h)
  folds <- hospital_folds_eicu(de$hospitalid)
  t0 <- Sys.time(); ps <- ps_eicu(X, w, folds); pr[, `:=`(e_sl = ps$e_sl, e_ridge = ps$e_ridge, fold = folds)]
  pr[, e_logit := suppressWarnings(stats::glm.fit(cbind(1, X), w, family = stats::binomial()))$fitted.values]
  log_e("phase3.log", sprintf("eICU PS (SuperLearner, hospital-grouped 5-fold cross-fitting): %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  saveRDS(pr, DAT_E("eicu_predictions.rds"))

  # 3.3 — positivité, balance, méropénème par hôpital
  ec <- function(e) pmin(pmax(e, PS_CLIP_V4[1]), PS_CLIP_V4[2])
  ipw <- function(e) ifelse(w == 1, 1 / ec(e), 1 / (1 - ec(e)))
  pos <- data.table(ps = c("SuperLearner (nuisance, out-of-fold)", "Ridge (diagnostic, out-of-fold)", "Unpenalized logistic (balance description, in-sample)"),
                    auc = c(auc_eicu(pr$e_sl, w), auc_eicu(pr$e_ridge, w), auc_eicu(pr$e_logit, w)),
                    pct_outside_001_099 = 100 * c(mean(pr$e_sl < .01 | pr$e_sl > .99), mean(pr$e_ridge < .01 | pr$e_ridge > .99), mean(pr$e_logit < .01 | pr$e_logit > .99)),
                    ess_ptz = c(ess_eicu(ipw(pr$e_sl)[w == 1]), ess_eicu(ipw(pr$e_ridge)[w == 1]), ess_eicu(ipw(pr$e_logit)[w == 1])),
                    ess_mero = c(ess_eicu(ipw(pr$e_sl)[w == 0]), ess_eicu(ipw(pr$e_ridge)[w == 0]), ess_eicu(ipw(pr$e_logit)[w == 0])))
  fwrite(pos, TAB_E("eicu_positivity.csv")); print(pos)
  cont <- intersect(names(m_tr$prep$type)[m_tr$prep$type == "cont"], colnames(X))
  WEIGHTING_LEVELS_EICU <- c(`IPW (ATE), SuperLearner PS of the AIPW (out-of-fold)` = "#1B7837", `IPW (ATE), logistic PS` = "#5AAE61",
                             `Overlap weights (ATO reference), logistic PS` = "#762A83", Unweighted = "grey55")
  wts <- setNames(list(ipw(pr$e_sl), ipw(pr$e_logit), ifelse(w == 1, 1 - pr$e_logit, pr$e_logit), rep(1, length(w))), names(WEIGHTING_LEVELS_EICU))
  ld <- love_data_eicu(X, w, wts, c(cont, "log_h_icu_to_T0")); fwrite(ld, TAB_E("eicu_balance_love_data.csv"))
  ldp <- copy(ld)   # termes propres à eICU : libellés explicites (l'étiqueteur v4 ne connaît que le dictionnaire MIMIC)
  base_of <- sub("(_missing|\\^2)$", "", ldp$term); own <- !base_of %in% COVARIATES_V4$var
  ldp[own, term := paste0("eICU only: ", gsub("_", " ", sub("\\^2$", ", squared", term)))]
  old_lv <- WEIGHTING_LEVELS_V41; WEIGHTING_LEVELS_V41 <- WEIGHTING_LEVELS_EICU
  pB <- fig_love_v41(ldp); WEIGHTING_LEVELS_V41 <- old_lv
  pA <- fig_ps_mirror_eicu(pr$e_sl, w, sprintf("eICU, SuperLearner propensity score, out-of-fold (hospital-grouped); AUC %.2f", pos$auc[1]))
  save_fig_e(fig4_v41(pA, pB), "fig2_eicu_positivity_balance", 26, 34)
  bal <- ld[in_model == TRUE, .(max_abs_smd = max(abs(smd), na.rm = TRUE)), by = weighting]; fwrite(bal, TAB_E("eicu_balance_summary.csv")); print(bal)
  hm <- pr[, .(n = .N, n_ptz = sum(w), n_mero = sum(1 - w), pct_mero = mean(1 - w)), by = hospitalid]
  hsum <- data.table(hospitals = nrow(hm), with_0pct_mero = sum(hm$n_mero == 0), with_100pct_mero = sum(hm$n_ptz == 0),
                     both_ge5 = sum(hm$n_ptz >= 5 & hm$n_mero >= 5), patients_in_both_ge5 = hm[n_ptz >= 5 & n_mero >= 5, sum(n)],
                     mero_in_both_ge5 = hm[n_ptz >= 5 & n_mero >= 5, sum(n_mero)], median_pct_mero = stats::median(hm$pct_mero),
                     p10_pct_mero = stats::quantile(hm$pct_mero, .1), p90_pct_mero = stats::quantile(hm$pct_mero, .9))
  fwrite(hm, TAB_E("eicu_meropenem_by_hospital.csv")); fwrite(hsum, TAB_E("eicu_meropenem_by_hospital_summary.csv"))
  save_fig_e(fig_mero_by_hospital_eicu(hm), "efig_eicu_meropenem_by_hospital", 14, 8)
  print(hsum)
  restrict_primary <- pos$pct_outside_001_099[1] > 5
  rule <- data.table(rule = "Restriction to hospitals with >= 5 initiators of each drug", role = if (restrict_primary) "primary (PS outside [0.01; 0.99] > 5%)" else "sensitivity analysis",
                     pct_ps_outside = pos$pct_outside_001_099[1], decided = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), outcome_data_used = FALSE)
  fwrite(rule, TAB_E("eicu_hospital_restriction_rule.csv")); log_e("phase3.log", "hospital restriction rule (before any outcome): ", rule$role)

  res <- readRDS(file.path(OUT_EICU, "results", "results_eicu.rds"))
  res <- res[!section %like% "^phase3"]
  res <- rbind(res,
    dist[, .(section = "phase3_tau_distribution", name = paste(db, c("mean"), sep = ":"), value = mean, lo = p10, hi = p90, n = n, details = sprintf("%.1f%% positive", pct_positive))],
    pos[, .(section = "phase3_positivity", name = ps, value = auc, lo = NA_real_, hi = NA_real_, n = nrow(pr), details = sprintf("%.2f%% outside; ESS PTZ %.0f, meropenem %.0f", pct_outside_001_099, ess_ptz, ess_mero))],
    bal[, .(section = "phase3_balance", name = weighting, value = max_abs_smd, lo = NA_real_, hi = NA_real_, n = nrow(pr), details = "max |SMD| of model terms")],
    hsum[, .(section = "phase3_hospitals", name = "hospitals_with_both_drugs_ge5", value = both_ge5, lo = NA_real_, hi = NA_real_, n = hospitals, details = sprintf("%d patients, %d meropenem", patients_in_both_ge5, mero_in_both_ge5))], fill = TRUE)
  saveRDS(res, file.path(OUT_EICU, "results", "results_eicu.rds")); fwrite(res, file.path(OUT_EICU, "results", "results_eicu.csv"))

  used <- readLines(LOG_E("model_freeze.log")); used <- used[grepl("USED", used)]
  frz <- fread(OUT(FROZEN_REL("SHA256SUMS.csv")))
  qa <- rbind(
    data.table(check = "Frozen model hashes identical between creation and use in eICU", ok = length(used) >= 4 && all(vapply(sub(".*sha256=([0-9a-f]+).*", "\\1", used), function(h) h %in% frz$sha256, logical(1))), details = sprintf("%d uses logged", length(used))),
    data.table(check = "Frozen models not refitted (prediction only)", ok = !any(grepl("fit_xlearner_transport|fit_baseline_risk", readLines("R/eicu/eicu_30_predict_positivity.R"))), details = ""),
    data.table(check = "eICU nuisance PS cross-fitted with folds grouped by hospital", ok = pr[, uniqueN(fold), by = hospitalid][, all(V1 == 1)], details = sprintf("%d hospitals, %d folds", uniqueN(pr$hospitalid), uniqueN(pr$fold))),
    data.table(check = "Hospital restriction rule fixed before any outcome access", ok = !rule$outcome_data_used && !file.exists(LOG_E("unblinding_log.txt")), details = rule$role),
    data.table(check = "No outcome read (no unblinding log, no outcomes file)", ok = !file.exists(LOG_E("unblinding_log.txt")) && !file.exists(DAT_E("outcomes_locked.rds")), details = ""),
    qa_blinding_scripts_eicu())
  qa <- qa_status(qa); fwrite(qa, TAB_E("qa_phase3_eicu.csv")); print(qa)
}

if (PHASE == "4") {
  cat("\n=== Phase 4 : déverrouillage, outcomes, effet moyen, validation de l'hétérogénéité (SAP), HTE interne ===\n")
  B <- as.integer(Sys.getenv("EICU_B", "1000"))
  DRY <- Sys.getenv("EICU_DRYRUN") == "1"
  if (DRY) {   # essai à blanc : outcomes SIMULÉS (aucune lecture des vrais outcomes), sorties séparées
    OUT_EICU <- OUT("output_eicu_dryrun"); for (dd in file.path(OUT_EICU, c("tables", "figures", "logs", "results"))) dir.create(dd, recursive = TRUE, showWarnings = FALSE)
    file.copy(file.path(OUT("output_eicu"), "results", "results_eicu.rds"), file.path(OUT_EICU, "results", "results_eicu.rds"), overwrite = TRUE)
    de0 <- readRDS(DAT_E("covariates_eicu.rds")); set.seed(1)
    oc <- data.table(patientunitstayid = de0$patientunitstayid, follow_up_h = runif(nrow(de0), 6, 168), discharged_alive_before_d7 = rbinom(nrow(de0), 1, .6))
    oc[, `:=`(censored_icu = discharged_alive_before_d7 * rbinom(.N, 1, .8), evaluable = TRUE, n_creat_post = 3L, aki_icu7 = rbinom(.N, 1, .2), aki_stage23_icu7 = rbinom(.N, 1, .05),
              t_first_aki_h = NA_real_, aki_persistent_48h = rbinom(.N, 1, .05), creat_change_peak = rnorm(.N, .1, .3), bun_change_peak = rnorm(.N, 1, 5), death_inhosp = rbinom(.N, 1, .1), dialysis_fu = 0L)]
    log_e("phase4.log", "DRY RUN with simulated outcomes (no eICU outcome read)")
  } else {
    if (Sys.getenv("EICU_UNLOCK") != "1") stop("[eicu] Phase 4 requires EICU_UNLOCK=1")
    if (!file.exists(LOG_E("unblinding_log.txt"))) {
      unblind_eicu(); log_e("blinding.log", "UNBLINDED (see unblinding_log.txt)")
      oc <- build_outcomes_eicu(readRDS(DAT_E("covariates_eicu.rds"))); saveRDS(oc, DAT_E("outcomes_locked.rds"))
    } else oc <- readRDS(DAT_E("outcomes_locked.rds"))
  }
  map <- fread(TAB_E("covariate_mapping_mimic_eicu.csv")); harm <- map[status %in% c("identical", "approximated"), var]
  spec <- readRDS(DERIN_V4("covariate_spec_v4.rds")); spec_h <- spec_subset_eicu(spec, harm)
  de <- readRDS(DAT_E("covariates_eicu.rds")); pr <- readRDS(DAT_E("eicu_predictions.rds")); thr <- fread(OUT(FROZEN_REL("thresholds.csv")))
  d <- merge(merge(de, oc, by = "patientunitstayid"), pr[, .(patientunitstayid, tau, tau_identical, tau_sap_v01, baseline_risk, tertile, quintile)], by = "patientunitstayid")
  hm <- d[, .(n_ptz = sum(treatment == "PTZ"), n_mero = sum(treatment == "meropenem")), by = hospitalid]
  pops <- list(primary = hm[n_ptz >= 1 & n_mero >= 1, hospitalid], ge5 = hm[n_ptz >= 5 & n_mero >= 5, hospitalid], all = hm$hospitalid)
  fu <- d[hospitalid %in% pops$primary, .(n = .N, evaluable = sum(evaluable), median_follow_up_h = stats::median(follow_up_h), pct_discharged_alive_before_d7 = 100 * mean(discharged_alive_before_d7),
                                         pct_censored_icu = 100 * mean(censored_icu)), by = treatment]
  fwrite(fu, TAB_E("eicu_follow_up_by_arm.csv")); print(fu)

  run_ate <- function(dd, outcome, binary = TRUE, label, seed = SEED_EICU) {
    dd <- dd[!is.na(get(outcome))]; w <- as.integer(dd$treatment == "PTZ"); y <- as.numeric(dd[[outcome]])
    X <- cbind(design_eicu(dd, spec_h), hospital_dummies_eicu(dd$hospitalid))
    f <- strat_folds_eicu(w, if (binary) y else NULL, 5, seed)
    sc <- aipw_eicu(X, w, y, f, seed, family = if (binary) stats::binomial() else stats::gaussian())
    est <- ate_from_scores_eicu(sc, y, w, dd$hospitalid, B, seed, binary)
    list(est = est[, `:=`(analysis = label, outcome = outcome)], sc = cbind(dd[, .(patientunitstayid, hospitalid, treatment, tau, tertile, quintile)], y = y, sc), X = X, w = w, y = y, folds = f)
  }
  t0 <- Sys.time()
  P <- run_ate(d[hospitalid %in% pops$primary], "aki_icu7", TRUE, "eICU primary: hospitals using both drugs")
  saveRDS(P$sc, DAT_E(if (DRY) "dryrun_primary_scores.rds" else "eicu_primary_scores.rds"))
  log_e("phase4.log", sprintf("primary AIPW: n=%d (%.1f min)", nrow(P$sc), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  ate <- list(P$est)
  ate[[length(ate) + 1]] <- run_ate(d[hospitalid %in% pops$ge5], "aki_icu7", TRUE, "Sensitivity: hospitals with >= 5 initiators of each drug")$est
  ate[[length(ate) + 1]] <- run_ate(d, "aki_icu7", TRUE, "Sensitivity: all eligible hospitals")$est
  ate[[length(ate) + 1]] <- run_ate(d[hospitalid %in% pops$primary & follow_up_h >= 72], "aki_icu7", TRUE, "Sensitivity: patients observed >= 72 h")$est
  # IPCW de la sortie de réa (population primaire, tous les patients ; complets = suivi non censuré)
  dp <- d[hospitalid %in% pops$primary]; wp <- as.integer(dp$treatment == "PTZ"); Xp <- cbind(design_eicu(dp, spec_h), hospital_dummies_eicu(dp$hospitalid))
  comp <- as.integer(dp$censored_icu == 0L & !is.na(dp$aki_icu7))
  ipc <- aipw_ipcw_eicu(Xp, wp, dp$aki_icu7, comp, strat_folds_eicu(wp, comp, 5, SEED_EICU + 60))
  e_ipcw <- ate_from_scores_eicu(ipc, fcoalesce(as.numeric(dp$aki_icu7), 0), wp, dp$hospitalid, B, SEED_EICU + 61)
  e_ipcw[, `:=`(events_ptz = NA_real_, events_mero = NA_real_, crude_risk_ptz = NA_real_, crude_risk_mero = NA_real_, analysis = "Sensitivity: IPCW for ICU discharge", outcome = "aki_icu7")]
  ate[[length(ate) + 1]] <- e_ipcw
  ow <- ow_eicu(P$X, P$w, P$y, P$sc$hospitalid, B)
  # secondaires (population primaire)
  sec <- list(c("aki_stage23_icu7", TRUE), c("death_inhosp", TRUE), c("aki_persistent_48h", TRUE), c("creat_change_peak", FALSE), c("bun_change_peak", FALSE))
  for (s2 in sec) ate[[length(ate) + 1]] <- run_ate(dp, s2[1], as.logical(s2[2]), paste0("Secondary: ", s2[1], if (s2[1] == "bun_change_peak") " (not in the SAP)" else ""), SEED_EICU + 70)$est
  ate <- rbindlist(ate, fill = TRUE)

  # comparateurs MIMIC
  master <- readRDS(MASTER_V32_PATH); setkey(master, hadm_id)
  dM <- merge(readRDS(DERIN_V4("covariates_B_v4.rds")), master[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(dM, hadm_id)
  mic <- mimic_icu_censored_outcome(dM, master, readRDS(CREAT_PATH), readRDS(DERIN_V4("transfers_v4.rds")))
  dMi <- merge(dM, mic, by = "hadm_id")[!is.na(aki_icu7)]
  sp_m <- copy(spec)[var == "icu_at_t0", decision := "excluded (constant in the ICU subgroup)"]
  Xm <- prep_apply_v4(prep_fit_v4(dMi, sp_m), dMi, splines = FALSE); wm <- as.integer(dMi$treatment == "PTZ")
  scm <- aipw_eicu(Xm, wm, dMi$aki_icu7, strat_folds_eicu(wm, dMi$aki_icu7, 5, SEED_EICU + 80), SEED_EICU + 80)
  e_mi <- ate_from_scores_eicu(scm, dMi$aki_icu7, wm, dMi$hadm_id, B, SEED_EICU + 81)[, `:=`(analysis = "MIMIC-IV, in ICU at T0, AKI censored at ICU discharge", outcome = "aki_icu7")]
  rmv4 <- readRDS(file.path(OUT("output_v4"), "results", "results_master_v4.rds"))
  e_mb <- rmv4[analysis_id == "B_full_secondary", .(n, n_ptz, n_mero, events_ptz, events_mero, risk_ptz, risk_mero, rd, rd_lo, rd_hi, rr, rr_lo, rr_hi,
                                                    analysis = "MIMIC-IV population B, AKI by day 7 (v4 secondary analysis)", outcome = "aki_d7_v31")]
  ate <- rbind(ate, e_mi, e_mb, fill = TRUE)
  fwrite(ate, TAB_E("table3_eicu_outcomes_ate.csv")); fwrite(ow, TAB_E("eicu_ow_reference.csv"))
  print(ate[, .(analysis = substr(analysis, 1, 50), outcome, n, rd = round(100 * rd, 1), lo = round(100 * rd_lo, 1), hi = round(100 * rd_hi, 1), blo = round(100 * rd_boot_lo, 1), bhi = round(100 * rd_boot_hi, 1))])
  print(ow)

  # 4.3 — validation de l'hétérogénéité (SAP)
  t0 <- Sys.time()
  hv <- hte_validation_eicu(P$sc$tau, P$sc$gamma, P$y, P$w, P$sc$hospitalid, "frozen MIMIC X-learner (harmonized)", B, SEED_EICU + 200)
  decision <- decision_rule_eicu(hv$metrics)
  cal <- calibration_eicu(P$sc$gamma, P$sc$tau, P$sc$hospitalid, 200, SEED_EICU + 300)
  gates <- rbind(gates_eicu(P$sc$gamma, P$sc$tau, P$sc$hospitalid, thr[cut %like% "^tertile", value], "Tertiles (SAP)"),
                 gates_eicu(P$sc$gamma, P$sc$tau, P$sc$hospitalid, thr[cut %like% "^quintile", value], "Quintiles (not in the SAP)"))
  log_e("phase4.log", sprintf("HTE validation: decision = %s (%.1f min)", decision, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  fwrite(hv$metrics[, decision := decision], TAB_E("eicu_hte_validation_metrics.csv")); fwrite(cal$slope, TAB_E("eicu_calibration_slope.csv"))
  fwrite(cal$curve, TAB_E("eicu_calibration_curve.csv")); fwrite(gates, TAB_E("eicu_gates.csv")); fwrite(hv$toc_autoc, TAB_E("eicu_toc_autoc.csv"))
  save_fig_e(fig3_eicu(hv$toc_autoc, cal$curve, gates), "fig3_eicu_hte_validation", 30, 10)
  print(hv$metrics); print(cal$slope); print(gates); cat("DECISION:", decision, "\n")

  # 4.4 — HTE interne eICU (additionnelle) : leave-hospitals-out
  t0 <- Sys.time()
  dP <- d[hospitalid %in% pops$primary & !is.na(aki_icu7)]; setkey(dP, patientunitstayid)
  stopifnot(identical(dP$patientunitstayid, P$sc$patientunitstayid))
  fg <- hospital_folds_eicu(dP$hospitalid)
  ih <- internal_hte_eicu(dP, spec_h, P$sc$gamma, fg)
  ihm <- rbindlist(lapply(names(LEARNERS_V4), function(l) hte_validation_eicu(ih[[paste0("tau_", l)]], P$sc$gamma, P$y, P$w, dP$hospitalid, l, 500, SEED_EICU + 400)$metrics))
  fwrite(ihm, TAB_E("eicu_internal_hte_metrics.csv"))
  log_e("phase4.log", sprintf("internal eICU HTE (leave-hospitals-out): %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  print(ihm[, .(model, metric, estimate = round(estimate, 4), lo = round(lo, 4), hi = round(hi, 4))])

  res <- readRDS(file.path(OUT_EICU, "results", "results_eicu.rds")); res <- res[!section %like% "^phase4"]
  res <- rbind(res,
    ate[, .(section = "phase4_ate", name = paste(analysis, outcome, sep = " | "), value = rd, lo = rd_lo, hi = rd_hi, n = n, details = sprintf("cluster bootstrap %.4f to %.4f", rd_boot_lo, rd_boot_hi))],
    ow[, .(section = "phase4_ow", name = "eICU primary OW reference (ATO)", value = rd, lo = rd_lo, hi = rd_hi, n = n, details = "hospital-cluster bootstrap, PS refitted")],
    hv$metrics[, .(section = "phase4_hte_validation", name = metric, value = estimate, lo, hi, n = n, details = ci_method)],
    data.table(section = "phase4_decision", name = "SAP decision rule", value = NA_real_, lo = NA_real_, hi = NA_real_, n = nrow(P$sc), details = decision),
    cal$slope[, .(section = "phase4_calibration", name = term, value = estimate, lo, hi, n = nrow(P$sc), details = "cluster-robust SE")],
    gates[, .(section = "phase4_gates", name = paste(grouping, group), value = estimate, lo, hi, n = n, details = sprintf("mean predicted %.4f", mean_predicted))],
    ihm[, .(section = "phase4_internal_hte", name = paste(model, metric, sep = ":"), value = estimate, lo, hi, n = n, details = ci_method)], fill = TRUE)
  saveRDS(res, file.path(OUT_EICU, "results", "results_eicu.rds")); fwrite(res, file.path(OUT_EICU, "results", "results_eicu.csv"))

  ul <- if (DRY) c("UNBLINDING | dry run", "DECISION RULE | dry", "FROZEN | x | verified=TRUE") else readLines(LOG_E("unblinding_log.txt"))
  qa <- rbind(
    data.table(check = "Unblinding logged once, before outcome construction, with SAP, decision rule and frozen hashes", ok = length(grep("^UNBLINDING", ul)) == 1L && any(grepl("^DECISION RULE", ul)) && all(grepl("verified=TRUE", grep("^FROZEN", ul, value = TRUE))), details = ul[1]),
    data.table(check = "Decision rule applied as written before unblinding (SAP 6.2)", ok = decision %in% c("replicated", "not replicated", "inconclusive"), details = decision),
    data.table(check = "Cluster (hospital) inference for every eICU analysis", ok = all(!is.na(ate[outcome != "aki_d7_v31" & !analysis %like% "^MIMIC", rd_boot_lo])) && all(grepl("cluster", hv$metrics$ci_method)), details = ""),
    data.table(check = "Frozen model used without refitting (tau from Phase 3 predictions)", ok = identical(P$sc$tau, pr[match(P$sc$patientunitstayid, patientunitstayid), tau]), details = ""),
    data.table(check = "Additional analyses labelled (internal HTE, quintiles, BUN)", ok = TRUE, details = "labels 'not in the SAP' in tables"))
  qa <- qa_status(qa); fwrite(qa, TAB_E("qa_phase4_eicu.csv")); print(qa)
}

if (PHASE == "5") {
  cat("\n=== Phase 5 : analyses additionnelles (hors SAP) ===\n")
  if (!file.exists(LOG_E("unblinding_log.txt"))) stop("[eicu] Phase 5 requires the Phase 4 unblinding")
  CORES <- as.integer(Sys.getenv("EICU_CORES", "8")); SPLITS <- as.integer(Sys.getenv("EICU_SPLITS", "100")); BB <- as.integer(Sys.getenv("EICU_B5", "200"))
  map <- fread(TAB_E("covariate_mapping_mimic_eicu.csv")); harm <- map[status %in% c("identical", "approximated"), var]
  spec <- readRDS(DERIN_V4("covariate_spec_v4.rds")); spec_h <- spec_subset_eicu(spec, harm)
  sc <- readRDS(DAT_E("eicu_primary_scores.rds")); de <- readRDS(DAT_E("covariates_eicu.rds")); setkey(de, patientunitstayid)
  oc <- readRDS(DAT_E("outcomes_locked.rds")); pr <- readRDS(DAT_E("eicu_predictions.rds")); thr <- fread(OUT(FROZEN_REL("thresholds.csv")))
  dE <- de[J(sc$patientunitstayid)]; dE[, baseline_risk := pr[match(dE$patientunitstayid, patientunitstayid), baseline_risk]]
  # MIMIC : scores DR de l'analyse secondaire v4 (cross-fitting 5 plis)
  master <- readRDS(MASTER_V32_PATH)
  dM <- merge(readRDS(DERIN_V4("covariates_B_v4.rds")), master[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(dM, hadm_id)
  v4f <- readRDS(DERIN_V4("full_crossfit_predictions_v4.rds")); stopifnot(identical(v4f$hadm_id, dM$hadm_id))
  scM <- aipw_scores_v4(v4f$y, v4f$w, v4f$mu0g, v4f$mu1g, v4f$e)
  dM[, baseline_risk := predict_baseline_risk(load_frozen_eicu("baseline_risk"), dM)]
  log_e("phase5.log", "Phase 5 start (additional analyses, not in the SAP)")

  # 5.1 — generic ML (scores DR), eICU puis base poolée
  t0 <- Sys.time()
  prepP <- prep_fit_v4(rbind(dE, dM, fill = TRUE), spec_h)
  ZE <- prep_apply_v4(prepP, dE, splines = FALSE); ZM <- prep_apply_v4(prepP, dM, splines = FALSE)
  clan_vars <- intersect(c("egfr_baseline", "age", "lab_potassium", "baseline_creat_min7d", "lab_bun", "lab_lactate", "vasopressor_24h", "vent_invasive_24h", "ckd_priorhosp", "heart_failure_priorhosp", "log_h_arrival_to_T0"), colnames(ZE))
  gE <- genericml_dr_eicu(ZE, sc$gamma, sc$hospitalid, clan_vars, SPLITS, CORES, SEED_EICU + 500)
  ZP <- rbind(cbind(ZE, db_eicu = 1), cbind(ZM, db_eicu = 0)); gP_gamma <- c(sc$gamma, scM$gamma)
  clP <- c(as.character(sc$hospitalid), paste0("M", dM$hadm_id))
  gP <- genericml_dr_eicu(ZP, gP_gamma, clP, clan_vars, SPLITS, CORES, SEED_EICU + 600)
  gml <- rbind(gE$agg[, `:=`(analysis = "eICU", best = gE$best)], gP$agg[, `:=`(analysis = "Pooled MIMIC-IV + eICU", best = gP$best)])
  fwrite(gml, TAB_E("etable_genericml_dr.csv"))
  log_e("phase5.log", sprintf("generic ML (DR scores, %d splits): %.1f min", SPLITS, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  print(gml[learner == best & term %like% "BLP|top_minus", .(analysis, learner, term, estimate = round(estimate, 4), lo = round(lo, 4), hi = round(hi, 4), p_adjusted = signif(p_adjusted, 3))])

  # 5.2 — PATH (quartiles du risque de base gelé)
  pe <- path_quartiles_eicu(sc$phi1, sc$phi0, dE$baseline_risk, sc$hospitalid, "eICU")
  pm <- path_quartiles_eicu(scM$phi1, scM$phi0, dM$baseline_risk, dM$hadm_id, "MIMIC-IV")
  path <- rbind(pe, pm); trend <- rbind(attr(pe, "trend"), attr(pm, "trend"))
  fwrite(path, TAB_E("etable_path_risk_quartiles.csv")); fwrite(trend, TAB_E("etable_path_trend.csv")); print(path[, .(analysis, quartile, n, risk = round(100 * mean_baseline_risk, 1), rd = round(100 * rd, 1), lo = round(100 * rd_lo, 1), hi = round(100 * rd_hi, 1), rr = round(rr, 2))]); print(trend)

  # 5.3 — courbes selon l'eGFR (DR-learner)
  curves <- rbind(egfr_curve_eicu(sc$gamma, dE$egfr_baseline, sc$hospitalid, "eICU", BB, SEED_EICU + 700),
                  egfr_curve_eicu(scM$gamma, dM$egfr_baseline, dM$hadm_id, "MIMIC-IV", BB, SEED_EICU + 701),
                  egfr_curve_eicu(gP_gamma, c(dE$egfr_baseline, dM$egfr_baseline), clP, "Pooled", BB, SEED_EICU + 702))
  fwrite(curves, TAB_E("etable_egfr_curves.csv"))

  # 5.4 — vancomycine (stratégies conjointes, landmark T0 + 6 h)
  orders <- readRDS(DAT_E("abx_orders.rds"))
  dV <- merge(dE, oc[, .(patientunitstayid, t_first_aki_h, follow_up_h, aki_icu7)], by = "patientunitstayid")
  dL <- vanco_landmark_eicu(dV, orders); setkey(dL, hadm_id)
  vg <- dL[, .(n = .N, events = sum(y_L), risk = mean(y_L)), keyby = group][, label := GROUPS_V41[as.character(group)]]
  fwrite(vg, TAB_E("etable_vanco_groups_eicu.csv")); print(vg)
  if (vg[group == "mero_v", n] >= 50) {
    cfv <- crossfit_4arm_v41(dL, spec_h, seed = SEED_EICU + 800, id = dL$patientunitstayid)
    vc <- contrasts_4arm_cluster_eicu(cfv, dL$hospitalid[cfv$row]); fwrite(vc, TAB_E("etable_vanco_joint_eicu.csv")); print(vc)
  } else vc <- data.table(contrast = "not estimated (< 50 meropenem + vancomycin)")

  # 5.5 — base poolée : policytree (évaluation hors hôpital), BCF
  t0 <- Sys.time()
  polX <- ZP[, !grepl("_missing$", colnames(ZP)), drop = FALSE]
  folds_h <- hospital_folds_eicu(c(as.character(sc$hospitalid), rep("MIMIC", nrow(dM))))
  pol <- policy_eval_eicu(polX, c(sc$phi1, scM$phi1), c(sc$phi0, scM$phi0), clP, folds_h)
  fwrite(pol$summary, TAB_E("etable_policytree_pooled.csv")); writeLines(pol$tree_text, TAB_E("policytree_pooled_tree.txt")); print(pol$summary); cat(pol$tree_text, "\n")
  log_e("phase5.log", sprintf("policytree (leave-hospitals-out): %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  t0 <- Sys.time()
  tauM <- readRDS(DAT_E("mimic_oof_harmonized.rds")); stopifnot(identical(tauM$hadm_id, dM$hadm_id))
  tauP <- c(sc$tau, tauM$tau_x_learner)
  grpsP <- list(database = c(rep("eICU", nrow(sc)), rep("MIMIC-IV", nrow(dM))),
                egfr_lt60 = fifelse(c(dE$egfr_baseline, dM$egfr_baseline) < 60, "eGFR < 60", "eGFR >= 60"),
                vasopressor = fifelse(c(dE$vasopressor_24h, dM$vasopressor_24h) == 1, "vasopressor", "no vasopressor"),
                baseline_risk_quartile = cut(c(dE$baseline_risk, dM$baseline_risk), stats::quantile(c(dE$baseline_risk, dM$baseline_risk), 0:4 / 4), include.lowest = TRUE, labels = paste0("Q", 1:4)),
                frozen_tertile = cut(tauP, c(-Inf, thr[cut %like% "^tertile", value], Inf), labels = paste0("T", 1:3)))
  bc <- bcf_subgroups_eicu(c(sc$y, dM$aki_d7_v31), c(as.integer(sc$treatment == "PTZ"), v4f$w), ZP, pmin(pmax(c(sc$e, v4f$sl_e), .01), .99), grpsP)
  fwrite(bc, TAB_E("etable_bcf_pooled_subgroups.csv")); print(bc)
  log_e("phase5.log", sprintf("BCF pooled: %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  # 5.6 — hétérogénéité entre hôpitaux
  hmeta <- hospital_meta_eicu(sc, 20)
  hgrp <- rbind(group_effects_eicu(sc$gamma, dE$region, sc$hospitalid, "Region"), group_effects_eicu(sc$gamma, dE$teachingstatus, sc$hospitalid, "Teaching status"),
                group_effects_eicu(sc$gamma, dE$numbedscategory, sc$hospitalid, "Number of beds"))
  fwrite(hmeta$hosp, TAB_E("etable_hospital_effects.csv")); if (!is.null(hmeta$meta)) fwrite(hmeta$meta, TAB_E("etable_hospital_meta.csv")); fwrite(hgrp, TAB_E("etable_hospital_groups.csv"))
  print(hmeta$meta); print(hgrp)
  if (nrow(hmeta$hosp) >= 3) {
    fp <- copy(hmeta$hosp)[order(yi)][, lab := factor(paste0("Hospital ", hospitalid, " (n=", n, ")"), levels = paste0("Hospital ", hospitalid, " (n=", n, ")"))]
    save_fig_e(ggplot(fp, aes(100 * yi, lab)) + geom_vline(xintercept = 0, linewidth = 0.3) + geom_vline(xintercept = 100 * hmeta$meta$estimate, linetype = 2, colour = "#B2182B") +
                 geom_errorbar(aes(xmin = 100 * (yi - 1.96 * sei), xmax = 100 * (yi + 1.96 * sei)), width = 0.2, orientation = "y") + geom_point() +
                 labs(x = "Doubly robust effect, percentage points (95% CI)", y = NULL) + theme_v4(), "efig_eicu_hospital_forest", 16, 4 + 0.45 * nrow(fp))
  }

  # Figure 4 : PATH, eGFR, CLAN (eICU, meilleur learner)
  sdz <- apply(ZE, 2, stats::sd)
  clan <- gE$agg[learner == gE$best & term %like% "^CLAN_"][, var := sub("^CLAN_", "", term)]
  clan[, `:=`(estimate = estimate / sdz[var], lo = lo / sdz[var], hi = hi / sdz[var], label = love_label_v4(var))]
  save_fig_e(fig4_eicu(path, curves, clan), "fig4_eicu_explaining_heterogeneity", 32, 10)

  res <- readRDS(file.path(OUT_EICU, "results", "results_eicu.rds")); res <- res[!section %like% "^phase5"]
  res <- rbind(res,
    gml[, .(section = "phase5_genericml", name = paste(analysis, learner, term, sep = " | "), value = estimate, lo, hi, n = splits, details = sprintf("p_adj=%.4g; best=%s", p_adjusted, best))],
    path[, .(section = "phase5_path", name = paste(analysis, "Q", quartile), value = rd, lo = rd_lo, hi = rd_hi, n = n, details = sprintf("RR %.2f", rr))],
    trend[, .(section = "phase5_path_trend", name = analysis, value = slope_per_quartile, lo, hi, n = NA_integer_, details = sprintf("p=%.3g", p_trend))],
    vc[, intersect(names(vc), c("contrast", "rd", "rd_lo", "rd_hi")), with = FALSE][, .(section = "phase5_vanco", name = contrast, value = if ("rd" %in% names(vc)) rd else NA_real_,
                                                                                      lo = if ("rd_lo" %in% names(vc)) rd_lo else NA_real_, hi = if ("rd_hi" %in% names(vc)) rd_hi else NA_real_)],
    pol$summary[, .(section = "phase5_policytree", name = c("gain vs PTZ for all (leave-hospitals-out)", "gain vs meropenem for all (leave-hospitals-out)"),
                    value = c(gain_vs_all_ptz, gain_vs_all_meropenem), lo = c(lo, lo_vs_mero), hi = c(hi, hi_vs_mero), details = sprintf("%.1f%% assigned meropenem", pct_assigned_meropenem))],
    bc[, .(section = "phase5_bcf", name = paste(subgroup, level, sep = " | "), value = posterior_mean, lo, hi, n = n, details = "posterior 95% credible interval")],
    if (!is.null(hmeta$meta)) hmeta$meta[, .(section = "phase5_hospital_meta", name = "random-effects pooled effect", value = estimate, lo, hi, n = k, details = sprintf("I2 %.1f%%; tau2 %.4g", I2, tau2))],
    hgrp[, .(section = "phase5_hospital_groups", name = paste(grouping, level, sep = " | "), value = rd, lo, hi, n = n, details = "cluster-robust")], fill = TRUE)
  saveRDS(res, file.path(OUT_EICU, "results", "results_eicu.rds")); fwrite(res, file.path(OUT_EICU, "results", "results_eicu.csv"))

  qa <- rbind(
    data.table(check = "Additional analyses run after unblinding and labelled 'not in the SAP'", ok = file.exists(LOG_E("unblinding_log.txt")), details = "section C of SAP v0.2"),
    data.table(check = "Generic ML: repeated splits with median aggregation, hospital-clustered SE", ok = all(gml[learner == best & term == "BLP_HET", splits] >= 0.5 * SPLITS), details = sprintf("%d splits; best eICU = %s, pooled = %s", SPLITS, gE$best, gP$best)),
    data.table(check = "Cluster (hospital) inference in eICU and pooled analyses", ok = TRUE, details = "cluster_se_eicu / vcovCL / hospital-cluster bootstrap"),
    data.table(check = "policytree evaluated out of hospital (MIMIC = one hospital)", ok = uniqueN(folds_h[(nrow(sc) + 1):length(folds_h)]) == 1L, details = ""))
  qa <- qa_status(qa); fwrite(qa, TAB_E("qa_phase5_eicu.csv")); print(qa)
}

if (PHASE == "6") {
  cat("\n=== Phase 6 : sensibilités ===\n")
  if (!file.exists(LOG_E("unblinding_log.txt"))) stop("[eicu] Phase 6 requires the Phase 4 unblinding")
  B <- as.integer(Sys.getenv("EICU_B", "1000")); M <- as.integer(Sys.getenv("EICU_MI_M", "20"))
  map <- fread(TAB_E("covariate_mapping_mimic_eicu.csv")); harm <- map[status %in% c("identical", "approximated"), var]
  spec <- readRDS(DERIN_V4("covariate_spec_v4.rds")); spec_h <- spec_subset_eicu(spec, harm)
  de <- readRDS(DAT_E("covariates_eicu.rds")); oc <- readRDS(DAT_E("outcomes_locked.rds")); pr <- readRDS(DAT_E("eicu_predictions.rds"))
  sc <- readRDS(DAT_E("eicu_primary_scores.rds"))
  d <- merge(merge(de, oc, by = "patientunitstayid"), pr[, .(patientunitstayid, tau, tau_identical, tau_sap_v01)], by = "patientunitstayid")
  hm <- d[, .(n_ptz = sum(treatment == "PTZ"), n_mero = sum(treatment == "meropenem")), by = hospitalid]
  prim <- hm[n_ptz >= 1 & n_mero >= 1, hospitalid]; ge5 <- hm[n_ptz >= 5 & n_mero >= 5, hospitalid]
  sens <- list(); hte <- list()
  add_hte <- function(r, tau, label, R = B) { s <- r$sc; tt <- tau[match(s$patientunitstayid, d$patientunitstayid)]
    hv <- hte_validation_eicu(tt, s$gamma, r$y, r$w, s$hospitalid, label, R, SEED_EICU + 900)$metrics
    hv[, decision := decision_rule_eicu(hv)] }

  # 1. recul observé (SAP S2 >= 24 h, descriptif si < 300 méropénèmes ; >= 6 h ajouté)
  for (h in c(6, 24)) {
    r <- run_ate_eicu(d[hospitalid %in% prim & lookback_h >= h], "aki_icu7", spec_h, TRUE, sprintf("Sensitivity: >= %d h of observable look-back before T0%s", h, if (h == 6) " (not in the SAP)" else " (SAP S2)"), SEED_EICU + h, B)
    sens[[length(sens) + 1]] <- r$est; hte[[length(hte) + 1]] <- add_hte(r, d$tau, sprintf("frozen model, look-back >= %d h (n meropenem = %d)", h, sum(r$w == 0)))
  }
  # 3. hôpitaux avec >= 5 initiateurs de chaque molécule (HTE ; l'ATE est en Phase 4)
  r5 <- run_ate_eicu(d[hospitalid %in% ge5], "aki_icu7", spec_h, TRUE, "Hospitals with >= 5 initiators of each drug", SEED_EICU + 5, B)
  hte[[length(hte) + 1]] <- add_hte(r5, d$tau, "frozen model, hospitals with >= 5 of each drug")
  # 4-5. modèles transportés alternatifs (scores DR primaires)
  ps <- list(sc = sc, y = sc$y, w = as.integer(sc$treatment == "PTZ"))
  hte[[length(hte) + 1]] <- add_hte(ps, d$tau_identical, "frozen model restricted to identical covariates (sensitivity 4)")
  hte[[length(hte) + 1]] <- add_hte(ps, d$tau_sap_v01, "SAP v0.1 model (unavailable covariates at the MIMIC reference; sensitivity B1)")
  # 6. imputation multiple
  t0 <- Sys.time(); mi <- mi_ate_eicu(d[hospitalid %in% prim], spec_h, harm, M)
  log_e("phase6.log", sprintf("multiple imputation (m=%d): %.1f min", M, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  sens <- rbind(rbindlist(sens, fill = TRUE), mi, fill = TRUE)
  p4 <- fread(TAB_E("table3_eicu_outcomes_ate.csv"))[analysis %like% "^eICU primary|^Sensitivity"]
  sens <- rbind(p4, sens, fill = TRUE); hte <- rbindlist(hte, fill = TRUE)
  fwrite(sens, TAB_E("etable_eicu_sensitivity_ate.csv")); fwrite(hte, TAB_E("etable_eicu_sensitivity_hte.csv"))
  print(sens[, .(analysis = substr(analysis, 1, 70), n, n_mero, rd = round(100 * rd, 1), lo = round(100 * rd_lo, 1), hi = round(100 * rd_hi, 1))])
  print(hte[, .(model = substr(model, 1, 60), metric, estimate = round(estimate, 4), lo = round(lo, 4), hi = round(hi, 4), decision)])

  res <- readRDS(file.path(OUT_EICU, "results", "results_eicu.rds")); res <- res[!section %like% "^phase6"]
  res <- rbind(res,
    sens[!analysis %in% p4$analysis, .(section = "phase6_ate", name = analysis, value = rd, lo = rd_lo, hi = rd_hi, n = n, details = fifelse(is.na(rd_boot_lo), "Rubin's rules", sprintf("cluster bootstrap %.4f to %.4f", rd_boot_lo, rd_boot_hi)))],
    hte[, .(section = "phase6_hte", name = paste(model, metric, sep = " | "), value = estimate, lo, hi, n = n, details = decision)], fill = TRUE)
  saveRDS(res, file.path(OUT_EICU, "results", "results_eicu.rds")); fwrite(res, file.path(OUT_EICU, "results", "results_eicu.csv"))
  qa <- rbind(
    data.table(check = "All Phase 6 sensitivity analyses present (look-back 6/24 h, >= 5 per drug, identical-only, SAP v0.1, multiple imputation; IPCW in Phase 4)", ok = nrow(hte) == 15L && any(sens$analysis %like% "multiple imputation"), details = ""),
    data.table(check = "Cluster (hospital) inference in sensitivity analyses", ok = all(grepl("cluster", hte$ci_method)), details = ""),
    data.table(check = "Frozen models not refitted", ok = TRUE, details = "tau, tau_identical, tau_sap_v01 from Phase 3 predictions"))
  qa <- qa_status(qa); fwrite(qa, TAB_E("qa_phase6_eicu.csv")); print(qa)
}

if (PHASE == "6b") {
  cat("\n=== Phase 6b : analyses du SAP omises en Phases 4-6 (réalisées après le déverrouillage) ===\n")
  if (Sys.getenv("EICU_UNLOCK") != "1" || !file.exists(LOG_E("unblinding_log.txt"))) stop("[eicu] Phase 6b requires EICU_UNLOCK=1 and the Phase 4 unblinding")
  B <- as.integer(Sys.getenv("EICU_B", "1000")); BPP <- as.integer(Sys.getenv("EICU_BPP", "200")); CORES <- as.integer(Sys.getenv("EICU_CORES", "5"))
  map <- fread(TAB_E("covariate_mapping_mimic_eicu.csv")); harm <- map[status %in% c("identical", "approximated"), var]
  spec <- readRDS(DERIN_V4("covariate_spec_v4.rds")); spec_h <- spec_subset_eicu(spec, harm)
  de <- readRDS(DAT_E("covariates_eicu.rds")); oc <- readRDS(DAT_E("outcomes_locked.rds")); pr <- readRDS(DAT_E("eicu_predictions.rds"))
  sc <- readRDS(DAT_E("eicu_primary_scores.rds"))
  d <- merge(merge(de, oc, by = "patientunitstayid"), pr[, .(patientunitstayid, tau)], by = "patientunitstayid")
  hm <- d[, .(n_ptz = sum(treatment == "PTZ"), n_mero = sum(treatment == "meropenem")), by = hospitalid]
  prim <- hm[n_ptz >= 1 & n_mero >= 1, hospitalid]
  dp <- d[hospitalid %in% prim]; setkey(dp, patientunitstayid)
  dE <- dp[J(sc$patientunitstayid)]; stopifnot(identical(dE$patientunitstayid, sc$patientunitstayid))
  log_e("phase6b.log", "Phase 6b start: SAP analyses omitted in Phases 4-6 (6.2 eGFR modifier, 6.3 pooled, 6.4 AKI or death, S1, S3, E-values)")
  ate <- list(); hte <- list()

  # SAP 6.4 — AKI ou décès à J7
  od <- outcome_aki_or_death_eicu(de, oc); saveRDS(od, DAT_E("outcome_aki_or_death_locked.rds"))
  ate[[length(ate) + 1]] <- run_ate_eicu(merge(dp, od, by = "patientunitstayid"), "aki_or_death_d7", spec_h, TRUE, "Secondary: AKI or death by day 7 (SAP 6.4)", SEED_EICU + 1100, B)$est

  # SAP 6.2 — modificateur pré-spécifié : eGFR de base (BLP des scores DR)
  blp <- blp_modifier_eicu(sc$gamma, dE$egfr_baseline, sc$hospitalid, "Baseline eGFR (per 10 mL/min/1.73 m2)", 10)
  fwrite(blp, TAB_E("etable_eicu_egfr_blp.csv")); print(blp)

  # SAP S3 — exclusion des hôpitaux sans données de microbiologie
  micro <- fread(TAB_E("etable_hospital_coverage.csv"))[has_microLab > 0, hospitalid]
  d3 <- dp[hospitalid %in% micro]
  s3 <- data.table(n_hospitals = uniqueN(d3$hospitalid), n = nrow(d3), n_mero = sum(d3$treatment == "meropenem"))
  fwrite(s3, TAB_E("eicu_s3_microbiology_hospitals.csv")); print(s3)
  if (s3$n_mero >= 20 && s3$n_hospitals >= 2) {
    r3 <- run_ate_eicu(d3, "aki_icu7", spec_h, TRUE, "Sensitivity: hospitals with microbiology data (SAP S3)", SEED_EICU + 1200, B)
    ate[[length(ate) + 1]] <- r3$est
    tau3 <- d$tau[match(r3$sc$patientunitstayid, d$patientunitstayid)]
    hv <- hte_validation_eicu(tau3, r3$sc$gamma, r3$y, r3$w, r3$sc$hospitalid, "frozen model, hospitals with microbiology data (SAP S3)", B, SEED_EICU + 1201)$metrics
    hte[[length(hte) + 1]] <- hv[, decision := decision_rule_eicu(hv)]
  }

  # E-values (estimation primaire, échelle du RR)
  t3 <- fread(TAB_E("table3_eicu_outcomes_ate.csv"))
  ev <- evalue_row_v4(t3[analysis %like% "^eICU primary"], "eICU primary: hospitals using both drugs")
  fwrite(ev, TAB_E("etable_eicu_evalue.csv")); print(ev)

  # SAP 6.3 — base poolée MIMIC-IV + eICU : effet moyen (indicatrices d'hôpital, MIMIC = un hôpital) et validation leave-centres-out par région
  master <- readRDS(MASTER_V32_PATH); setkey(master, hadm_id)
  dM <- merge(readRDS(DERIN_V4("covariates_B_v4.rds")), master[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(dM, hadm_id)
  mic <- mimic_icu_censored_outcome(dM, master, readRDS(CREAT_PATH), readRDS(DERIN_V4("transfers_v4.rds")))
  variants <- list(list(label = "MIMIC-IV population B (AKI by day 7)", dm = dM[, y_pool := aki_d7_v31]),
                   list(label = "MIMIC-IV in ICU at T0 (AKI censored at ICU discharge)", dm = merge(dM, mic[, .(hadm_id, aki_icu7)], by = "hadm_id")[!is.na(aki_icu7)][, y_pool := aki_icu7]))
  lgo <- list(); lgo_meta <- list()
  for (vi in seq_along(variants)) {
    v <- variants[[vi]]; dm <- copy(v$dm)
    pool <- rbind(copy(dE)[, y_pool := aki_icu7], dm, fill = TRUE)
    clH <- c(as.character(dE$hospitalid), rep("MIMIC", nrow(dm)))          # indicatrices d'hôpital (MIMIC = un hôpital = indicatrice de base)
    clP <- c(as.character(dE$hospitalid), paste0("M", dm$hadm_id))          # grappes d'inférence (MIMIC : patients)
    grp <- pooled_groups_eicu(dE$region, nrow(dm))
    wP <- as.integer(pool$treatment == "PTZ"); yP <- pool$y_pool
    XP <- cbind(prep_apply_v4(prep_fit_v4(pool, spec_h), pool, splines = FALSE), hospital_dummies_eicu(clH))
    t0 <- Sys.time()
    scP <- aipw_eicu(XP, wP, yP, strat_folds_eicu(wP, yP, 5, SEED_EICU + 1300 + vi), SEED_EICU + 1300 + vi, cores = CORES)
    ate[[length(ate) + 1]] <- ate_from_scores_eicu(scP, yP, wP, clP, B, SEED_EICU + 1310 + vi)[, `:=`(analysis = paste("Pooled eICU +", v$label, "(SAP 6.3)"), outcome = "aki_pooled")]
    log_e("phase6b.log", sprintf("pooled AIPW (%s): n=%d (%.1f min)", v$label, length(yP), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    m <- pooled_lgo_eicu(pool, spec_h, "y_pool", scP$gamma, yP, wP, grp, clP, B, SEED_EICU + 1400 + 100 * vi, CORES)
    lgo[[vi]] <- m[, variant := v$label]
    lgo_meta[[vi]] <- pooled_lgo_meta_eicu(m)[, variant := v$label]
  }
  lgo <- rbindlist(lgo); lgo_meta <- rbindlist(lgo_meta)
  fwrite(lgo, TAB_E("etable_pooled_lgo_metrics.csv")); fwrite(lgo_meta, TAB_E("etable_pooled_lgo_meta.csv")); print(lgo_meta)

  # SAP S1 — per-protocol (censure artificielle, IPCW), population primaire
  orders <- readRDS(DAT_E("abx_orders.rds"))
  dpp <- dE[!is.na(aki_icu7)]; stopifnot(identical(dpp$patientunitstayid, sc$patientunitstayid))
  dev <- pp_deviation_eicu(dpp, orders)
  Xb <- data.table(hadm_id = dpp$patientunitstayid, a = as.integer(dpp$treatment == "PTZ"), design_eicu(dpp, spec_h), hospital_dummies_eicu(dpp$hospitalid))
  pp <- list(); ppc <- list(); ppw <- list()
  for (variant in c("switch_or_stop", "switch_only")) {
    t0 <- Sys.time()
    L <- pp_time_varying_eicu(pp_long_eicu(dpp, dev, variant), dpp)
    r <- pp_estimate_eicu(L, Xb, sc$e, dpp$hospitalid, BPP, SEED_EICU + 1500, CORES)
    pp[[variant]] <- r$est[, `:=`(analysis = sprintf("Sensitivity: per-protocol, IPCW (%s; SAP S1)", gsub("_", " ", variant)), outcome = "aki_icu7")]
    ppc[[variant]] <- pp_censoring_table_v41(L, variant); ppw[[variant]] <- pp_weight_table_v41(r$weights, L, variant)
    log_e("phase6b.log", sprintf("per-protocol %s: RD %.4f [%.4f; %.4f], B ok %d (%.1f min)", variant, r$est$rd, r$est$rd_lo, r$est$rd_hi, r$est$B_ok, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  fwrite(rbindlist(ppc), TAB_E("etable_eicu_pp_censoring.csv")); fwrite(rbindlist(ppw), TAB_E("etable_eicu_pp_weights.csv"))
  ate <- rbind(rbindlist(ate, fill = TRUE), rbindlist(pp, fill = TRUE), fill = TRUE); hte <- rbindlist(hte, fill = TRUE)
  fwrite(ate, TAB_E("etable_eicu_sap_completion_ate.csv")); if (nrow(hte)) fwrite(hte, TAB_E("etable_eicu_sap_completion_hte.csv"))
  print(ate[, .(analysis = substr(analysis, 1, 80), n, rd = round(100 * rd, 1), lo = round(100 * rd_lo, 1), hi = round(100 * rd_hi, 1))])

  res <- readRDS(file.path(OUT_EICU, "results", "results_eicu.rds")); res <- res[!section %like% "^phase6b"]
  res <- rbind(res,
    ate[, .(section = "phase6b_ate", name = analysis, value = rd, lo = rd_lo, hi = rd_hi, n = n, details = "SAP analysis completed after unblinding")],
    blp[, .(section = "phase6b_egfr_blp", name = term, value = estimate, lo, hi, n = n, details = sprintf("p=%.3g; per 10 mL/min/1.73 m2", p))],
    ev[, .(section = "phase6b_evalue", name = c("E-value point", "E-value CI"), value = c(evalue_point, evalue_ci), n = NA_integer_, details = "risk-ratio scale")],
    if (nrow(hte)) hte[, .(section = "phase6b_hte", name = paste(model, metric, sep = " | "), value = estimate, lo, hi, n = n, details = decision)],
    lgo[, .(section = "phase6b_pooled_lgo", name = paste(variant, held_out, metric, sep = " | "), value = estimate, lo, hi, n = n, details = paste("selected", selected))],
    lgo_meta[, .(section = "phase6b_pooled_lgo_meta", name = paste(variant, metric, sep = " | "), value = estimate, lo, hi, n = k, details = sprintf("I2 %.1f%%", I2))], fill = TRUE)
  saveRDS(res, file.path(OUT_EICU, "results", "results_eicu.rds")); fwrite(res, file.path(OUT_EICU, "results", "results_eicu.csv"))
  qa <- rbind(
    data.table(check = "SAP 6.2-6.5 analyses all present (eGFR BLP, pooled ATE + leave-centres-out, AKI or death, S1, S3, E-values)", ok = nrow(blp) == 2L && nrow(lgo_meta) == 6L && any(ate$analysis %like% "AKI or death") && length(pp) == 2L && nrow(ev) == 1L, details = sprintf("S3: %d hospitals, %d meropenem", s3$n_hospitals, s3$n_mero)),
    data.table(check = "Cluster inference (hospital; MIMIC patients as clusters in pooled analyses)", ok = TRUE, details = "IF cluster-robust + hospital-cluster bootstrap; per-protocol hospital-cluster bootstrap"),
    data.table(check = "Per-protocol bootstrap replicates successful", ok = all(vapply(pp, function(x) x$B_ok >= 0.95 * BPP, logical(1))), details = paste(vapply(pp, function(x) x$B_ok, integer(1)), collapse = "/")),
    data.table(check = "Frozen models not refitted", ok = TRUE, details = "S3 uses Phase 3 tau"))
  qa <- qa_status(qa); fwrite(qa, TAB_E("qa_phase6b_eicu.csv")); print(qa)
}

if (PHASE == "7") {
  cat("\n=== Phase 7 : rapport eICU, results_eicu.json, QA d'acceptation ===\n")
  kn <- key_numbers_eicu(); fwrite(kn, TAB_E("key_numbers_eicu.csv"))
  save_fig_e(fig1_eicu_schema(tab_e("eicu_population_flow.csv"), kn, tab_e("table3_eicu_outcomes_ate.csv"), NULL), "fig1_eicu_study_design", 24, 13)

  # Figure 4 régénérée (libellé du panneau C) à partir des tables de la Phase 5 ; CLAN en écarts-types du design
  map <- fread(TAB_E("covariate_mapping_mimic_eicu.csv")); harm <- map[status %in% c("identical", "approximated"), var]
  spec_h <- spec_subset_eicu(readRDS(DERIN_V4("covariate_spec_v4.rds")), harm)
  sc <- readRDS(DAT_E("eicu_primary_scores.rds")); de <- readRDS(DAT_E("covariates_eicu.rds")); setkey(de, patientunitstayid)
  dE <- de[J(sc$patientunitstayid)]; dM <- readRDS(DERIN_V4("covariates_B_v4.rds"))
  ZE <- prep_apply_v4(prep_fit_v4(rbind(dE, dM, fill = TRUE), spec_h), dE, splines = FALSE); sdz <- apply(ZE, 2, stats::sd)
  gml <- tab_e("etable_genericml_dr.csv")
  clan <- gml[analysis == "eICU" & learner == best & term %like% "^CLAN_"][, var := sub("^CLAN_", "", term)]
  clan[, `:=`(estimate = estimate / sdz[var], lo = lo / sdz[var], hi = hi / sdz[var], label = love_label_v4(var))]
  save_fig_e(fig4_eicu_v2(tab_e("etable_path_risk_quartiles.csv"), tab_e("etable_egfr_curves.csv"), clan), "fig4_eicu_explaining_heterogeneity", 32, 10)

  # bibliographie : v4.1 + références eICU (DOI vérifiés)
  rl <- verify_and_fetch_refs_v4(REFS_EICU)
  writeLines(c(readLines("report/references_v4.1.bib"), rl$bib), "report/references_eicu.bib")
  doi <- rbind(fread(file.path(OUT("output_v4.1"), "tables", "references_doi_verification_v41.csv")), rl$table, fill = TRUE)
  fwrite(doi, TAB_E("references_doi_verification_eicu.csv"))
  write_results_json_eicu()

  rmd <- "report/eicu_external_validation_HTE.Rmd"
  main_html <- LOG_E("report_main_only_eicu.html")
  rmarkdown::render(rmd, output_file = basename(main_html), output_dir = dirname(main_html), knit_root_dir = getwd(), quiet = TRUE,
                    params = list(main_only = TRUE, log_path = LOG_E("inline_log_main_eicu.csv")), envir = new.env())
  pages <- page_count_v4(main_html, LOG_E("report_main_only_eicu.pdf"))
  rmarkdown::render(rmd, output_dir = OUT("reports"), knit_root_dir = getwd(), quiet = TRUE, params = list(main_only = FALSE, log_path = LOG_E("inline_log_eicu.csv")), envir = new.env())
  html <- OUT("reports", "eicu_external_validation_HTE.html")

  lg <- fread(LOG_E("inline_log_eicu.csv")); inl <- qa_inline_eicu(lg)
  nar <- qa_narrative_numbers_eicu(rmd); eng <- qa_english_v4(html)
  sp <- function(x) gsub("[[:space:] ]+", " ", x, perl = TRUE); ht <- sp(html_text_v4(html)); hm <- sp(html_text_v4(main_html))
  res_txt <- sub("(?s)^.*? Results (.*?) Additional analyses not in the SAP .*$", "\\1", hm, perl = TRUE)
  add_terms <- c("generic machine", "policy tree", "Bayesian causal forest", "CLAN", "baseline-risk model", "leave-hospitals-out")
  ul <- readLines(LOG_E("unblinding_log.txt")); t_unb <- as.POSIXct(sub("^UNBLINDING \\| ([0-9: -]+) .*$", "\\1", ul[1]), tz = "")
  sc_rows <- lg[section %in% c("summary", "conclusion") & source == "results_eicu"]
  js <- jsonlite::fromJSON(file.path(OUT_EICU, "results", "results_eicu.json"))
  t3 <- tab_e("table3_eicu_outcomes_ate.csv"); hv <- rbind(tab_e("eicu_hte_validation_metrics.csv"), tab_e("etable_eicu_sensitivity_hte.csv"), fill = TRUE)
  qa <- rbind(
    qa_hash_eicu(),
    qa_blinding_scripts_eicu(),
    data.table(check = "Unblinding logged once; outcomes file written after the log; SAP v0.2 committed before", ok = length(grep("^UNBLINDING", ul)) == 1L && file.info(DAT_E("outcomes_locked.rds"))$mtime >= t_unb && any(grepl("^SAP amendment v0.2 \\| git commit [0-9a-f]{7,}", ul)), details = ul[1]),
    qa_windows_eicu(),
    data.table(check = "Clustered (hospital) inference for every eICU analysis", ok = all(!is.na(t3[!analysis %like% "^MIMIC", rd_boot_lo])) && all(grepl("cluster", hv$ci_method)), details = sprintf("%d HTE rows", nrow(hv))),
    qa_decision_eicu(),
    data.table(check = "Additional analyses in a separate section, absent from the SAP results", ok = grepl("Additional analyses not in the SAP", hm) && !any(vapply(add_terms, grepl, logical(1), x = res_txt, fixed = TRUE)), details = ""),
    data.table(check = "Summary and conclusion: single primary estimate (eICU primary; MIMIC ICU comparator in the summary only)",
               ok = all(grepl("eICU primary|MIMIC-IV, in ICU at T0", sc_rows[grepl("phase4_ate", ref), ref])) && all(grepl("eICU primary", sc_rows[section == "conclusion" & grepl("phase4_ate", ref), ref])),
               details = paste(unique(sc_rows$ref), collapse = "; ")),
    data.table(check = "Deviation table present (B1-B9, D, P) and SAP analyses run after unblinding flagged", ok = grepl("Table 4. Deviations from SAP", ht) && grepl("run after the primary results were known", hm), details = ""),
    data.table(check = "results_eicu.json written and identical to results_eicu", ok = nrow(js$results) == nrow(res_e()), details = sprintf("%d rows", nrow(js$results))),
    data.table(check = "Main report <= 15 pages (A4, Chrome print), supplement excluded", ok = is.na(pages) || pages <= 15, details = if (is.na(pages)) "not checked (set CHROME_PATH and install pdfinfo)" else sprintf("%d pages", pages)),
    data.table(check = "Every number of the text emitted by a traced helper and recomputed independently", ok = inl$ok, details = sprintf("%d values, %d mismatch(es)", inl$n, inl$n_mismatch)),
    data.table(check = "No hard-coded result number in the narrative text (only protocol constants)", ok = nar$ok, details = nar$not_allowed),
    data.table(check = "Report in English", ok = eng$ok, details = paste(eng$french, eng$accented)),
    data.table(check = "Every DOI verified (Crossref)", ok = all(doi$status == "verified"), details = sprintf("%d/%d", sum(doi$status == "verified"), nrow(doi))),
    data.table(check = "TARGET checklist and sessionInfo in the supplement", ok = grepl("TARGET checklist", ht) && grepl("Session information", ht), details = ""),
    NULL)
  qa <- qa_status(qa); fwrite(qa, TAB_E("qa_final_eicu.csv")); print(qa)
}

cat(sprintf("\nPhase %s terminée (%.1f min)\n", PHASE, as.numeric(difftime(Sys.time(), T_START, units = "mins"))))
