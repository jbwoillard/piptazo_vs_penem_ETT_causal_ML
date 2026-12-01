# =============================================================================
# eicu_20_frozen_models.R — Phase 2 : modèles transportables ajustés dans
#   MIMIC-IV population B uniquement, puis gelés (docs/eicu_plan.md, Phase 2)
# =============================================================================
# Le X-learner transportable reproduit fit_x_learner_v4 (mêmes hyperparamètres
# XGBoost, même PS ridge pour la pondération τ = e τ0 + (1 - e) τ1), mais
# conserve tous les objets nécessaires à la prédiction sur de nouvelles données.

#' Spécification restreinte (règles de manquants de MIMIC v4 inchangées)
spec_subset_eicu <- function(spec, vars) { s <- copy(spec); s[!var %in% vars, decision := "excluded (not harmonized with eICU)"]; s }

#' Ajuste le X-learner sur toutes les lignes de d et renvoie un objet prédictible
fit_xlearner_transport <- function(d, spec, outcome = "aki_d7_v31", seed = SEED_EICU) {
  prep <- prep_fit_v4(d, spec)
  Xs <- prep_apply_v4(prep, d); Xr <- prep_apply_v4(prep, d, splines = FALSE)
  y <- as.numeric(d[[outcome]]); w <- as.integer(d$treatment == "PTZ"); D <- list(binary = TRUE)
  set.seed(seed + 30)
  ps <- glmnet::cv.glmnet(Xs, w, family = "binomial", alpha = 0, nfolds = 5)
  t1 <- w == 1; t0 <- !t1
  mu0 <- .xgb_v4(Xr[t0, , drop = FALSE], y[t0], Xr[t1, , drop = FALSE], "binary:logistic", seed + 1)
  mu1 <- .xgb_v4(Xr[t1, , drop = FALSE], y[t1], Xr[t0, , drop = FALSE], "binary:logistic", seed + 2)
  tau1 <- .xgb_v4(Xr[t1, , drop = FALSE], y[t1] - as.vector(mu0), Xr[1:2, , drop = FALSE], "reg:squarederror", seed + 3)
  tau0 <- .xgb_v4(Xr[t0, , drop = FALSE], as.vector(mu1) - y[t0], Xr[1:2, , drop = FALSE], "reg:squarederror", seed + 4)
  structure(list(prep = prep, features = colnames(Xr), ps = ps, mu0 = attr(mu0, "model"), mu1 = attr(mu1, "model"),
                 tau0 = attr(tau0, "model"), tau1 = attr(tau1, "model"), outcome = outcome, n_train = nrow(d),
                 xgb_params = XGB_PARAMS_V4, seed = seed, created = format(Sys.time(), "%Y-%m-%d %H:%M:%S")), class = "xlearner_transport")
}

#' Prédit τ̂ (et e, μ0) pour de nouvelles données ; variables absentes -> valeur de référence MIMIC (imputation du schéma)
predict_xlearner_transport <- function(m, newdata) {
  nd <- copy(newdata)
  for (v in setdiff(m$prep$vars, names(nd))) set(nd, j = v, value = NA)   # indisponible : imputé à la valeur de référence MIMIC
  Xs <- prep_apply_v4(m$prep, nd); Xr <- prep_apply_v4(m$prep, nd, splines = FALSE)
  stopifnot(identical(colnames(Xr), m$features))
  e <- as.vector(stats::predict(m$ps, Xs, s = "lambda.min", type = "response"))
  dm <- xgboost::xgb.DMatrix(Xr)
  t0 <- stats::predict(m$tau0, dm); t1 <- stats::predict(m$tau1, dm)
  data.table(e_mimic = e, tau = e * t0 + (1 - e) * t1, mu0 = stats::predict(m$mu0, dm))
}

#' Risque de base d'AKI (PATH) : logistique pénalisée (elastic net), traitement
#' en covariable non pénalisée, prédiction sous méropénème pour tous
fit_baseline_risk <- function(d, spec, outcome = "aki_d7_v31", seed = SEED_EICU) {
  prep <- prep_fit_v4(d, spec); X <- prep_apply_v4(prep, d)
  Z <- cbind(PTZ = as.integer(d$treatment == "PTZ"), X)
  set.seed(seed + 50)
  cv <- glmnet::cv.glmnet(Z, d[[outcome]], family = "binomial", alpha = 0.5, nfolds = 5, penalty.factor = c(0, rep(1, ncol(X))))
  structure(list(prep = prep, model = cv, features = colnames(Z), created = format(Sys.time(), "%Y-%m-%d %H:%M:%S")), class = "baseline_risk")
}
predict_baseline_risk <- function(m, newdata) {
  nd <- copy(newdata); for (v in setdiff(m$prep$vars, names(nd))) set(nd, j = v, value = NA)
  X <- prep_apply_v4(m$prep, nd); Z <- cbind(PTZ = 0L, X); stopifnot(identical(colnames(Z), m$features))
  as.vector(stats::predict(m$model, Z, s = "lambda.min", type = "response"))
}

#' Performance hors pli dans MIMIC d'un X-learner restreint à `spec`
#' (cross-fitting 5 plis, mêmes graines que l'analyse secondaire v4)
oof_performance_eicu <- function(d, spec, label, B = 1000, seed = SEED_V4 + 7000) {
  cf <- crossfit_v4(d, spec, seq_len(nrow(d)), "aki_d7_v31", "x_learner", extra = character(0), seed = seed)
  y <- as.integer(d$aki_d7_v31[cf$row]); g <- aipw_scores_v4(y, cf$w, cf$mu0g, cf$mu1g, cf$e)$gamma
  met <- hte_metrics_v4(cf$tau_x_learner, g, y, cf$w, label, "B", "MIMIC out-of-fold (5-fold cross-fitting)", B, SEED_EICU + 100)
  cal <- stats::lm(g ~ cf$tau_x_learner); ct <- lmtest::coeftest(cal, vcov. = sandwich::vcovHC(cal, type = "HC3"))
  calib <- data.table(model = label, term = c("intercept", "slope"), estimate = ct[, 1], se = ct[, 2], lo = ct[, 1] - 1.96 * ct[, 2], hi = ct[, 1] + 1.96 * ct[, 2])
  list(cf = cf[, `:=`(hadm_id = d$hadm_id[row], y = y, gamma = g)], metrics = met, calibration = calib)
}

sha256_file <- function(f) unname(strsplit(system2("shasum", c("-a", "256", shQuote(f)), stdout = TRUE), " ")[[1]][1])
