# =============================================================================
# v4_08_pipeline.R — Sélection (dérivation, CV 5 plis), test verrouillé
#   (gel des prédictions puis accès unique aux outcomes), cohorte entière
#   (cross-fitting 5 plis), 10 estimateurs, ligne de référence OW,
#   results_master_v4 (docs/v4_focus_plan.md §6)
# =============================================================================

ESTIMATORS_V4 <- c(plogit_int = "Penalized logistic regression with interactions", aipw = "AIPW (SuperLearner)",
                   tmle = "TMLE (SuperLearner initial estimates)", dml = "Double machine learning (random forests)",
                   causal_forest = "Causal forest (grf)", bart = "BART", bcf = "Bayesian causal forest",
                   r_learner = "R-learner (XGBoost)", x_learner = "X-learner (XGBoost)", t_learner = "T-learner (XGBoost)")
ALL_LEARNERS_V4 <- c(names(LEARNERS_V4), "bart", "bcf")

#' Ajuste sur tr et prédit sur te (aucun outcome de te n'est lu)
#' @param learners learners à ajuster ; extra : "sl" (AIPW/TMLE), "rf" (DML)
fit_predict_v4 <- function(d, spec, tr, te, outcome, learners, extra = c("sl", "rf"), seed) {
  D <- designs_v4(d, spec, tr, te, outcome)
  N <- nuisances_v4(D, seed)
  out <- data.table(row = te, w = D$w_te, e = N$e_te, mu0g = N$mu0g_te, mu1g = N$mu1g_te)
  for (l in learners) {
    p <- LEARNER_FUNS_V4[[l]](D, N, seed + 100 * match(l, ALL_LEARNERS_V4))
    out[, (paste0(c("tau_", "mu0_", "mu1_"), l)) := list(as.vector(p$tau), as.vector(p$mu0), as.vector(p$mu1))]
  }
  if ("sl" %in% extra) { s <- fit_sl_nuisances_v4(D, seed + 2000); out[, `:=`(sl_mu0 = s$mu0, sl_mu1 = s$mu1, sl_e = s$e)] }
  if ("rf" %in% extra) { r <- fit_rf_nuisances_v4(D, seed + 3000); out[, `:=`(rf_mu0 = r$mu0, rf_mu1 = r$mu1, rf_e = r$e)] }
  out
}

#' Cross-fitting K plis (stratifiés traitement x outcome) sur les lignes `idx`
crossfit_v4 <- function(d, spec, idx, outcome, learners, extra = c("sl", "rf"), K = 5, seed,
                        cores = getOption("v4.cores", 1L)) {
  f <- .foldid_v4(as.integer(d$treatment[idx] == "PTZ"), d[[outcome]][idx], K, seed)
  run <- function(k) fit_predict_v4(d, spec, idx[f != k], idx[f == k], outcome, learners, extra, seed + 10000 * k)
  res <- if (cores > 1) parallel::mclapply(seq_len(K), run, mc.cores = cores, mc.preschedule = FALSE) else lapply(seq_len(K), run)
  bad <- which(vapply(res, function(r) inherits(r, "try-error") || is.null(r), logical(1)))
  for (k in bad) res[[k]] <- run(k)                        # relance en série (graines fixées dans chaque tâche)
  out <- rbindlist(res)[order(row)]
  out[, fold := f[match(row, idx)]]
  out
}

#' Estimations à partir de prédictions (cross-fittées ou gelées) et des outcomes
estimates_from_preds_v4 <- function(pp, y, estimators = names(ESTIMATORS_V4)) {
  w <- pp$w
  rbindlist(lapply(estimators, function(est) {
    r <- switch(est,
      aipw = dr_ate_v4(aipw_scores_v4(y, w, pp$sl_mu0, pp$sl_mu1, pp$sl_e), y, w),
      tmle = tmle_v4(y, w, pp$sl_mu0, pp$sl_mu1, pp$sl_e),
      dml = dr_ate_v4(aipw_scores_v4(y, w, pp$rf_mu0, pp$rf_mu1, pp$rf_e), y, w),
      dr_ate_v4(aipw_scores_v4(y, w, pp[[paste0("mu0_", est)]], pp[[paste0("mu1_", est)]], pp$e), y, w))
    r[, estimator := est]
  }))
}

#' DML sur la cohorte entière avec le package DoubleML (IRM, score ATE, 5 plis,
#' forêts aléatoires ranger, PS tronqué à 0,01)
dml_full_v4 <- function(Xr, y, w, seed) {
  lgr::get_logger("mlr3")$set_threshold("warn")
  dt <- data.table(Xr); setnames(dt, make.names(colnames(Xr), unique = TRUE)); xc <- copy(names(dt))   # copy : names() est mis à jour par référence par :=
  dt[, `:=`(y = y, w = w)]
  set.seed(seed)
  dd <- DoubleML::DoubleMLData$new(dt, y_col = "y", d_cols = "w", x_cols = xc)
  lr <- function() mlr3::lrn("classif.ranger", predict_type = "prob", num.trees = 500, min.node.size = 10, num.threads = 1)
  m <- DoubleML::DoubleMLIRM$new(dd, ml_g = lr(), ml_m = lr(), n_folds = 5, score = "ATE", trimming_threshold = PS_CLIP_V4[1])
  m$fit()
  data.table(n = length(y), n_ptz = sum(w), n_mero = sum(1 - w), events_ptz = sum(y[w == 1]), events_mero = sum(y[w == 0]),
             crude_risk_ptz = mean(y[w == 1]), crude_risk_mero = mean(y[w == 0]), risk_ptz = NA_real_, risk_mero = NA_real_,
             rd = m$coef, rd_lo = m$coef - 1.96 * m$se, rd_hi = m$coef + 1.96 * m$se, se = m$se,
             rr = NA_real_, rr_lo = NA_real_, rr_hi = NA_real_, estimator = "dml")
}

#' Ligne de référence « épidémiologie classique » : overlap weighting, PS
#' logistique non pénalisé (ATO). Cohorte entière : PS ré-ajusté dans chaque
#' réplique bootstrap. Test : PS ajusté sur la dérivation, fixé ; bootstrap des patients du test.
ow_reference_full_v4 <- function(d, spec, idx, outcome, B = 500, seed) {
  one <- function(ii) { dd <- d[ii]; .ow_rd(as.integer(dd[[outcome]]), as.integer(dd$treatment == "PTZ"), ps_logistic_v4(dd, spec)) }
  pt <- one(idx); set.seed(seed)
  bt <- vapply(seq_len(B), function(b) { r <- tryCatch(one(idx[sample.int(length(idx), replace = TRUE)]), error = function(e) c(NA, NA)); r[1] - r[2] }, numeric(1))
  .ow_row(d[[outcome]][idx], as.integer(d$treatment[idx] == "PTZ"), pt, bt)
}
ow_reference_test_v4 <- function(y, w, e, B = 500, seed) {
  pt <- .ow_rd(y, w, e); set.seed(seed)
  bt <- vapply(seq_len(B), function(b) { s <- sample.int(length(y), replace = TRUE); r <- .ow_rd(y[s], w[s], e[s]); r[[1]] - r[[2]] }, numeric(1))
  .ow_row(y, w, pt, bt)
}
.ow_row <- function(y, w, pt, bt) data.table(n = length(y), n_ptz = sum(w), n_mero = sum(1 - w), events_ptz = sum(y[w == 1]),
  events_mero = sum(y[w == 0]), crude_risk_ptz = mean(y[w == 1]), crude_risk_mero = mean(y[w == 0]),
  risk_ptz = pt[["mu1"]], risk_mero = pt[["mu0"]], rd = pt[["mu1"]] - pt[["mu0"]],
  rd_lo = unname(stats::quantile(bt, 0.025, na.rm = TRUE)), rd_hi = unname(stats::quantile(bt, 0.975, na.rm = TRUE)),
  se = stats::sd(bt, na.rm = TRUE), rr = pt[["mu1"]] / pt[["mu0"]], rr_lo = NA_real_, rr_hi = NA_real_, estimator = "ow_reference")

# -----------------------------------------------------------------------
# results_master_v4 : une ligne par estimation (source de vérité unique)
# -----------------------------------------------------------------------
RM_COLS_V4 <- c("analysis_id", "population", "set", "estimator", "outcome", "estimand", "role", "n", "n_ptz", "n_mero",
                "events_ptz", "events_mero", "crude_risk_ptz", "crude_risk_mero", "risk_ptz", "risk_mero",
                "rd", "rd_lo", "rd_hi", "se", "rr", "rr_lo", "rr_hi", "ci_method", "description")
rm_add_v4 <- function(rm, est, analysis_id, population, set, outcome, estimand, role, ci_method, description) {
  x <- copy(est)[, `:=`(analysis_id = analysis_id, population = population, set = set, outcome = outcome, estimand = estimand,
                        role = role, ci_method = ci_method, description = description)]
  for (cc in setdiff(RM_COLS_V4, names(x))) x[, (cc) := NA]
  x <- x[, RM_COLS_V4, with = FALSE]
  if (!is.null(rm) && any(rm$analysis_id %in% x$analysis_id)) rm <- rm[!analysis_id %in% x$analysis_id]
  rbind(rm, x, fill = TRUE)
}
CI_IF_V4 <- "Normal approximation with the influence-function standard error"
CI_METHOD_V4 <- function(est) switch(est, tmle = "TMLE influence-curve standard error (tmle package)",
  dml = "DoubleML standard error (orthogonal score)", ow_reference = "Percentile bootstrap (500 replicates)", CI_IF_V4)
