# =============================================================================
# ph_10_plasmode.R — Analyse 1 : puissance de la règle de validation externe
#   de l'hétérogénéité dans eICU (simulation plasmode ; post hoc, hors SAP)
# =============================================================================
# Covariables, traitement et hôpital observés conservés ; seul l'outcome est
# simulé. Fonctions réutilisées sans modification (R/eicu/eicu_41_analysis.R) :
#   strat_folds_eicu, aipw_eicu (argument e_fixed = PS hors pli de l'analyse
#   principale), hte_validation_eicu (Qini, AUTOC ; grf RATE avec bootstrap
#   par grappes d'hôpitaux), decision_rule_eicu (règle préspécifiée, SAP 6.2).
# La pente de calibration est calculée par calibration_slope_ph(), copie des
# deux lignes « pente » de calibration_eicu() (la courbe GAM et son bootstrap,
# inutiles ici, sont omis) ; l'identité avec calibration_eicu() est vérifiée
# au contrôle 1.6.

#' Charge un modèle figé après vérification du hash (sans écrire dans les journaux eICU)
load_frozen_ph <- function(name) {
  f <- file.path(OUT("models_frozen"), paste0(name, ".rds"))
  ref <- fread(OUT(FROZEN_REL("SHA256SUMS.csv")))[file == f, sha256]; obs <- sha256_file(OUT(f))
  if (length(ref) != 1 || obs != ref) stop("[posthoc] frozen model hash mismatch: ", f)
  log_ph("USED (read only) | ", f, " | sha256=", obs, " | identical to SHA256SUMS.csv")
  readRDS(OUT(f))
}

calibration_slope_ph <- function(gamma, tau, cl) {   # = calibration_eicu()$slope (mêmes lignes de code)
  f <- stats::lm(gamma ~ tau); ct <- lmtest::coeftest(f, vcov. = sandwich::vcovCL(f, cluster = cl))
  data.table(term = c("intercept", "slope"), estimate = ct[, 1], se = ct[, 2], lo = ct[, 1] - 1.96 * ct[, 2], hi = ct[, 1] + 1.96 * ct[, 2])
}

#' Données de la simulation : population principale eICU (scores de l'analyse
#' principale), matrice des nuisances identique à run_eicu.R Phase 4
plasmode_data_ph <- function() {
  map <- fread(TAB_E("covariate_mapping_mimic_eicu.csv")); harm <- map[status %in% c("identical", "approximated"), var]
  spec <- readRDS(DERIN_V4("covariate_spec_v4.rds")); spec_h <- spec_subset_eicu(spec, harm)
  sc <- readRDS(DAT_E("eicu_primary_scores.rds"))
  de <- readRDS(DAT_E("covariates_eicu.rds")); setkey(de, patientunitstayid)
  dd <- de[J(sc$patientunitstayid)]
  stopifnot(identical(dd$hospitalid, sc$hospitalid), identical(dd$treatment, sc$treatment))
  X <- cbind(design_eicu(dd, spec_h), hospital_dummies_eicu(dd$hospitalid))
  m_tr <- load_frozen_ph("xlearner_transport")
  tau_frozen <- predict_xlearner_transport(m_tr, dd)$tau     # schéma vérifié dans la fonction (stopifnot sur les colonnes)
  stopifnot(isTRUE(all.equal(tau_frozen, sc$tau, tolerance = 1e-12)))
  list(X = X, w = as.integer(dd$treatment == "PTZ"), y = sc$y, cl = sc$hospitalid, e = sc$e, mu0 = sc$mu0, gamma = sc$gamma,
       tau = tau_frozen, n = nrow(sc), n_hosp = uniqueN(sc$hospitalid))
}

#' Pente de calibration hors pli du modèle harmonisé dans MIMIC (source du scénario 2)
mimic_slope_ph <- function() {
  f <- file.path(OUT_EICU, "tables", "etable_transport_model_mimic_calibration.csv")
  cal <- fread(f); i <- which(cal$model == "x_learner_harmonized" & cal$term == "slope")
  list(value = cal$estimate[i], source = sprintf("%s, data row %d (model = x_learner_harmonized, term = slope; HC3 SE), written by run_eicu.R Phase 2 (oof_performance_eicu)", f, i))
}

#' τ(x) vrai par scénario, troncature
plasmode_truth_ph <- function(D, slope_mimic) {
  m <- mean(D$tau)
  tau_s <- list(`1` = D$tau, `2` = m + slope_mimic * (D$tau - m), `3` = rep(m, D$n))
  lapply(tau_s, function(t) {
    p0 <- pmin(pmax(D$mu0, 0), 1); p1r <- p0 + t; p1 <- pmin(pmax(p1r, 0), 1)
    list(p0 = p0, p1 = p1, tau_real = p1 - p0, pct_trunc = 100 * mean(p1r < 0 | p1r > 1), pct_trunc_low = 100 * mean(p1r < 0), pct_trunc_high = 100 * mean(p1r > 1))
  })
}

#' Valeurs oracle (population) de l'AUTOC et du Qini du modèle figé : τ réalisé connu à la place des scores DR
oracle_ph <- function(tau_real, tau_hat, cl) {
  set.seed(SEED_PH_PLASMODE)
  q <- grf::rank_average_treatment_effect.fit(tau_real, tau_hat, target = "QINI", R = 2, clusters = as.integer(factor(cl)))
  a <- grf::rank_average_treatment_effect.fit(tau_real, tau_hat, target = "AUTOC", R = 2, clusters = as.integer(factor(cl)))
  c(qini = unname(q$estimate), autoc = unname(a$estimate))
}

#' Pipeline enveloppé : nuisances d'outcome ré-ajustées (PS fixé), scores DR,
#' métriques du SAP, pente, décision. Aucune ligne de calcul n'est réécrite.
validation_pipeline_ph <- function(D, y, seed_nuis, seed_rate, R, cores = 1L) {
  f <- strat_folds_eicu(D$w, y, 5, seed_nuis)
  sc <- aipw_eicu(D$X, D$w, y, f, seed_nuis, e_fixed = D$e, cores = cores)
  hv <- hte_validation_eicu(D$tau, sc$gamma, y, D$w, D$cl, "frozen MIMIC X-learner (harmonized)", R, seed_rate)
  dec <- decision_rule_eicu(hv$metrics)
  cal <- calibration_slope_ph(sc$gamma, D$tau, D$cl)
  list(sc = sc, metrics = hv$metrics, decision = dec, slope = cal)
}

#' Un réplicat (scénario s, réplicat r) : résultats agrégés seulement
plasmode_rep_ph <- function(s, r, D, truth, R) {
  f_out <- file.path(OUT_PH, "reps", sprintf("s%d_r%03d.rds", s, r))
  if (file.exists(f_out)) return(readRDS(f_out))
  t0 <- Sys.time()
  RNGkind("L'Ecuyer-CMRG"); seed <- SEED_PH_PLASMODE + 1000L * s + r
  set.seed(seed)
  tr <- truth[[as.character(s)]]
  y <- stats::rbinom(D$n, 1, ifelse(D$w == 1, tr$p1, tr$p0))
  out <- tryCatch({
    p <- validation_pipeline_ph(D, y, seed, seed + 200L, R)
    mt <- p$metrics
    data.table(scenario = s, rep = r, seed = seed, events = sum(y), ate_dr = mean(p$sc$gamma),
               qini = mt[metric == "adjusted_qini", estimate], qini_lo = mt[metric == "adjusted_qini", lo], qini_hi = mt[metric == "adjusted_qini", hi],
               autoc = mt[metric == "autoc", estimate], autoc_lo = mt[metric == "autoc", lo], autoc_hi = mt[metric == "autoc", hi],
               c_for_benefit = mt[metric == "c_for_benefit", estimate],
               slope = p$slope[term == "slope", estimate], slope_lo = p$slope[term == "slope", lo], slope_hi = p$slope[term == "slope", hi],
               decision = p$decision, R = R, ok = TRUE, error = NA_character_)
  }, error = function(e) data.table(scenario = s, rep = r, seed = seed, ok = FALSE, error = conditionMessage(e)))
  out[, minutes := as.numeric(difftime(Sys.time(), t0, units = "mins"))]
  saveRDS(out, f_out); out
}

run_plasmode_ph <- function(D, truth, reps, R, workers) {
  jobs <- CJ(s = 1:3, r = reps)
  future::plan(future::multicore, workers = workers)
  on.exit(future::plan(future::sequential), add = TRUE)
  res <- furrr::future_pmap(list(jobs$s, jobs$r), function(s, r) plasmode_rep_ph(s, r, D, truth, R),
                            .options = furrr::furrr_options(seed = NULL, scheduling = 1))
  rbindlist(res, fill = TRUE)
}

#' Tableau 1 (une ligne par scénario)
table1_plasmode_ph <- function(reps, truth, oracle, R) {
  lab <- c(`1` = "Scenario 1: true effect = frozen-model prediction", `2` = "Scenario 2: prediction amplified by the MIMIC out-of-fold calibration slope",
           `3` = "Scenario 3 (null): constant effect = mean frozen-model prediction")
  rbindlist(lapply(1:3, function(s) {
    x <- reps[scenario == s & ok == TRUE]; n <- nrow(x); k <- sum(x$decision == "replicated"); ci <- wilson_ph(k, n)
    tr <- truth[[as.character(s)]]
    data.table(scenario = s, description = lab[[as.character(s)]],
               pct_p1_truncated = tr$pct_trunc, tau_realized_mean = mean(tr$tau_real), tau_realized_sd = stats::sd(tr$tau_real),
               oracle_autoc = oracle[[s]][["autoc"]], oracle_qini = oracle[[s]][["qini"]],
               pct_replicated = 100 * k / n, pct_replicated_lo = 100 * ci[1], pct_replicated_hi = 100 * ci[2],
               pct_inconclusive = 100 * mean(x$decision == "inconclusive"), pct_not_replicated = 100 * mean(x$decision == "not replicated"),
               mean_qini = mean(x$qini), sd_qini = stats::sd(x$qini), mean_autoc = mean(x$autoc), sd_autoc = stats::sd(x$autoc),
               mean_slope = mean(x$slope), sd_slope = stats::sd(x$slope), mean_ate_dr = mean(x$ate_dr),
               n_valid_replicates = n, n_failed_replicates = sum(reps$scenario == s & !reps$ok), bootstrap_replicates_per_replicate = R)
  }))
}

fig_autoc_ph <- function(reps, oracle, observed) {
  x <- reps[ok == TRUE]; x[, sc := factor(paste("Scenario", scenario), levels = paste("Scenario", 1:3))]
  ref <- rbind(data.table(sc = factor(paste("Scenario", 1:3), levels = paste("Scenario", 1:3)), value = vapply(oracle, `[[`, numeric(1), "autoc"), what = "Oracle (true) AUTOC"),
               data.table(sc = factor(paste("Scenario", 1:3), levels = paste("Scenario", 1:3)), value = observed, what = "Observed in eICU"))
  ggplot(x, aes(100 * autoc)) + geom_histogram(bins = 40, fill = "grey70", colour = "white") +
    geom_vline(data = ref, aes(xintercept = 100 * value, linetype = what, colour = what), linewidth = 0.6) +
    scale_colour_manual(values = c(`Oracle (true) AUTOC` = "#B2182B", `Observed in eICU` = "#2166AC"), name = NULL) +
    scale_linetype_manual(values = c(`Oracle (true) AUTOC` = 1, `Observed in eICU` = 2), name = NULL) +
    facet_wrap(~ sc, ncol = 3) + labs(x = "Estimated AUTOC of the frozen model, percentage points", y = "Simulated replicates") + theme_v4() +
    theme(legend.position = "bottom")
}
