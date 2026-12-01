# =============================================================================
# v4_06_learners.R — Nuisances, 5 learners d'ITE candidats, BART, BCF,
#   AIPW (SuperLearner), TMLE, DML, scores AIPW et DR ATE
#   (docs/v4_focus_plan.md §6.2-6.5)
# =============================================================================
# Convention : tau(x) = P(AKI | PTZ, x) - P(AKI | méropénème, x) ; W = 1 pour PTZ.
# Chaque fonction « fit_predict » s'ajuste sur `tr` et prédit sur `te` ; aucune
# n'utilise l'outcome de `te`.

#' Matrices de design (splines pour les modèles paramétriques, brutes pour les
#' arbres) ajustées sur tr, appliquées à te
designs_v4 <- function(d, spec, tr, te, outcome = "aki_d7_v31") {
  prep <- prep_fit_v4(d[tr], spec)
  list(Xs_tr = prep_apply_v4(prep, d[tr]), Xs_te = prep_apply_v4(prep, d[te]),
       Xr_tr = prep_apply_v4(prep, d[tr], splines = FALSE), Xr_te = prep_apply_v4(prep, d[te], splines = FALSE),
       y_tr = as.numeric(d[[outcome]][tr]), w_tr = as.integer(d$treatment[tr] == "PTZ"),
       w_te = as.integer(d$treatment[te] == "PTZ"), binary = all(d[[outcome]][tr] %in% c(0, 1)))
}

.foldid_v4 <- function(w, y, K, seed) {
  set.seed(seed); f <- integer(length(w))
  strata <- if (all(y %in% c(0, 1))) paste(w, y) else w   # outcome continu : strates = traitement seul
  for (s in split(seq_along(w), strata)) f[s] <- sample(rep(seq_len(K), length.out = length(s)))
  f
}

.ridge_v4 <- function(X, y, Xnew, seed) {
  set.seed(seed)
  cv <- glmnet::cv.glmnet(X, y, family = "binomial", alpha = 0, nfolds = 5)
  as.vector(stats::predict(cv, Xnew, s = "lambda.min", type = "response"))
}

#' Nuisances communes pour un couple (tr, te) :
#'  e  : PS ridge (design à splines) ; e_tr_oof : idem hors pli dans tr
#'  m  : E[Y | X] (forêt de régression grf) ; m_tr_oob : OOB dans tr
#'  mu0g, mu1g : E[Y | X, W = a] (forêts par bras) — scores AIPW génériques
nuisances_v4 <- function(D, seed) {
  f <- .foldid_v4(D$w_tr, D$y_tr, 5, seed)
  e_tr <- numeric(length(f))
  for (k in 1:5) e_tr[f == k] <- .ridge_v4(D$Xs_tr[f != k, , drop = FALSE], D$w_tr[f != k], D$Xs_tr[f == k, , drop = FALSE], seed + k)
  rf <- grf::regression_forest(D$Xr_tr, D$y_tr, num.trees = 2000, seed = seed + 10, num.threads = 1)
  mu <- lapply(0:1, function(a) {
    s <- D$w_tr == a
    stats::predict(grf::regression_forest(D$Xr_tr[s, , drop = FALSE], D$y_tr[s], num.trees = 2000, seed = seed + 20 + a, num.threads = 1),
                   D$Xr_te)$predictions })
  list(e_te = .ridge_v4(D$Xs_tr, D$w_tr, D$Xs_te, seed + 30), e_tr_oof = e_tr,
       m_te = stats::predict(rf, D$Xr_te)$predictions, m_tr_oob = stats::predict(rf)$predictions,
       mu0g_te = mu[[1]], mu1g_te = mu[[2]])
}

.clip01 <- function(p, lo = 1e-4) pmin(pmax(p, lo), 1 - lo)
# outcome binaire : probabilités bornées et objectif logistique ; continu : ni borne ni lien
.cl <- function(D, p) if (D$binary) .clip01(p) else p
.obj <- function(D) if (D$binary) "binary:logistic" else "reg:squarederror"
#' Pour les learners qui ne donnent que tau : mu1 = m + (1 - e) tau, mu0 = m - e tau
.mu_from_tau <- function(tau, m, e, D) list(tau = tau, mu0 = .cl(D, m - e * tau), mu1 = .cl(D, m + (1 - e) * tau))

# --- xgboost : hyperparamètres fixes, nombre d'arbres par CV 5 plis (arrêt précoce)
XGB_PARAMS_V4 <- list(eta = 0.05, max_depth = 3, subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 5, nthread = 1)
.xgb_v4 <- function(X, y, Xnew, objective, seed, weight = NULL) {
  dtr <- xgboost::xgb.DMatrix(X, label = y, weight = weight)
  p <- c(XGB_PARAMS_V4, list(objective = objective, seed = seed))
  set.seed(seed)
  cv <- xgboost::xgb.cv(params = p, data = dtr, nrounds = 1000, nfold = 5, early_stopping_rounds = 20, verbose = 0)
  b <- xgboost::xgb.train(params = p, data = dtr, nrounds = max(cv$early_stop$best_iteration, 1L), verbose = 0)
  structure(stats::predict(b, xgboost::xgb.DMatrix(Xnew)), model = b)   # modèle en attribut (importance des variables)
}

# -----------------------------------------------------------------------
# Learners (interface commune : list(tau, mu0, mu1) sur te)
# -----------------------------------------------------------------------
LEARNERS_V4 <- c(plogit_int = "Penalized logistic regression with treatment-by-covariate interactions",
                 causal_forest = "Causal forest (grf)", r_learner = "R-learner (XGBoost)",
                 x_learner = "X-learner (XGBoost)", t_learner = "T-learner (XGBoost)")

fit_plogit_int_v4 <- function(D, N, seed) {
  stopifnot(D$binary)
  Z <- function(X, w) cbind(W = w, X, X * w)
  set.seed(seed)
  cv <- glmnet::cv.glmnet(Z(D$Xs_tr, D$w_tr), D$y_tr, family = "binomial", alpha = 1, nfolds = 5,
                          penalty.factor = c(0, rep(1, 2 * ncol(D$Xs_tr))))
  pr <- function(w) as.vector(stats::predict(cv, Z(D$Xs_te, rep(w, nrow(D$Xs_te))), s = "lambda.min", type = "response"))
  mu1 <- pr(1); mu0 <- pr(0)
  list(tau = mu1 - mu0, mu0 = mu0, mu1 = mu1, model = cv)
}

fit_causal_forest_v4 <- function(D, N, seed) {
  cf <- grf::causal_forest(D$Xr_tr, D$y_tr, D$w_tr, W.hat = N$e_tr_oof, Y.hat = N$m_tr_oob, num.trees = 2000,
                           honesty = TRUE, tune.parameters = "all", seed = seed, num.threads = 1)
  c(.mu_from_tau(stats::predict(cf, D$Xr_te)$predictions, N$m_te, N$e_te, D), list(model = cf))
}

fit_r_learner_v4 <- function(D, N, seed) {
  r <- D$w_tr - N$e_tr_oof
  tau <- .xgb_v4(D$Xr_tr, (D$y_tr - N$m_tr_oob) / r, D$Xr_te, "reg:squarederror", seed, weight = r^2)
  .mu_from_tau(tau, N$m_te, N$e_te, D)
}

fit_x_learner_v4 <- function(D, N, seed) {
  t1 <- D$w_tr == 1; t0 <- !t1
  mu0_all <- .xgb_v4(D$Xr_tr[t0, , drop = FALSE], D$y_tr[t0], rbind(D$Xr_tr[t1, , drop = FALSE], D$Xr_te), .obj(D), seed + 1)
  mu1_all <- .xgb_v4(D$Xr_tr[t1, , drop = FALSE], D$y_tr[t1], rbind(D$Xr_tr[t0, , drop = FALSE], D$Xr_te), .obj(D), seed + 2)
  n1 <- sum(t1); n0 <- sum(t0)
  d1 <- D$y_tr[t1] - mu0_all[seq_len(n1)]; d0 <- mu1_all[seq_len(n0)] - D$y_tr[t0]
  tau1 <- .xgb_v4(D$Xr_tr[t1, , drop = FALSE], d1, D$Xr_te, "reg:squarederror", seed + 3)
  tau0 <- .xgb_v4(D$Xr_tr[t0, , drop = FALSE], d0, D$Xr_te, "reg:squarederror", seed + 4)
  tau <- as.vector(N$e_te * tau0 + (1 - N$e_te) * tau1)
  mu0 <- as.vector(mu0_all[-seq_len(n1)])
  list(tau = tau, mu0 = .cl(D, mu0), mu1 = .cl(D, mu0 + tau),
       models = list(tau0 = attr(tau0, "model"), tau1 = attr(tau1, "model"), weight_tau0 = mean(N$e_te)))
}

fit_t_learner_v4 <- function(D, N, seed) {
  mu <- lapply(0:1, function(a) { s <- D$w_tr == a
    .xgb_v4(D$Xr_tr[s, , drop = FALSE], D$y_tr[s], D$Xr_te, .obj(D), seed + a) })
  list(tau = mu[[2]] - mu[[1]], mu0 = .cl(D, mu[[1]]), mu1 = .cl(D, mu[[2]]))
}

fit_bart_v4 <- function(D, N, seed) {
  stopifnot(D$binary)
  nte <- nrow(D$Xr_te)
  xte <- rbind(cbind(D$Xr_te, W = 1), cbind(D$Xr_te, W = 0))
  b <- dbarts::bart(x.train = cbind(D$Xr_tr, W = D$w_tr), y.train = D$y_tr, x.test = xte, ntree = 200, ndpost = 1000,
                    nskip = 500, keeptrees = FALSE, verbose = FALSE, seed = seed, nthread = 1)
  p <- colMeans(stats::pnorm(b$yhat.test))     # y binaire : probit
  mu1 <- p[seq_len(nte)]; mu0 <- p[nte + seq_len(nte)]
  list(tau = mu1 - mu0, mu0 = .clip01(mu0), mu1 = .clip01(mu1))
}

#' Bayesian causal forest (bcf 2.0 ; outcome binaire traité en probabilité
#' linéaire, π̂ = PS ridge hors pli). La prédiction exige les arbres sur disque.
fit_bcf_v4 <- function(D, N, seed) {
  stopifnot(D$binary)
  td <- file.path(tempdir(), paste0("bcf_", seed)); dir.create(td, showWarnings = FALSE)
  lf <- file.path(td, "bcf.log")
  f <- bcf::bcf(D$y_tr, D$w_tr, D$Xr_tr, D$Xr_tr, N$e_tr_oof, nburn = 1000, nsim = 1000, n_chains = 1, n_threads = 1,
                random_seed = seed, no_output = FALSE, save_tree_directory = td, log_file = lf, verbose = FALSE)
  zp <- D$w_te; if (length(unique(zp)) < 2) zp[1] <- 1L - zp[1]
  p <- suppressMessages(predict(f, x_predict_control = D$Xr_te, x_predict_moderate = D$Xr_te, pi_pred = N$e_te,
                                z_pred = zp, save_tree_directory = td, log_file = lf, n_cores = 1, verbose = FALSE))
  mu0 <- colMeans(p$mu); tau <- colMeans(p$tau)
  unlink(td, recursive = TRUE)
  list(tau = tau, mu0 = .clip01(mu0), mu1 = .clip01(mu0 + tau))
}

LEARNER_FUNS_V4 <- list(plogit_int = fit_plogit_int_v4, causal_forest = fit_causal_forest_v4, r_learner = fit_r_learner_v4,
                        x_learner = fit_x_learner_v4, t_learner = fit_t_learner_v4, bart = fit_bart_v4, bcf = fit_bcf_v4)

# -----------------------------------------------------------------------
# AIPW avec SuperLearner, DML (forêts aléatoires) : nuisances sur tr -> te
# -----------------------------------------------------------------------
SL_LIB_V4 <- c("SL.glm", "SL.glmnet", "SL.ranger")
fit_sl_nuisances_v4 <- function(D, seed) {
  stopifnot(D$binary)
  Xtr <- as.data.frame(D$Xr_tr); Xte <- as.data.frame(D$Xr_te)
  set.seed(seed)
  q <- SuperLearner::SuperLearner(D$y_tr, data.frame(W = D$w_tr, Xtr), family = stats::binomial(), SL.library = SL_LIB_V4,
                                  cvControl = list(V = 5))
  g <- SuperLearner::SuperLearner(D$w_tr, Xtr, family = stats::binomial(), SL.library = SL_LIB_V4, cvControl = list(V = 5))
  pr <- function(w) as.vector(stats::predict(q, data.frame(W = w, Xte), onlySL = TRUE)$pred)
  list(mu1 = .clip01(pr(1)), mu0 = .clip01(pr(0)), e = as.vector(stats::predict(g, Xte, onlySL = TRUE)$pred))
}

fit_rf_nuisances_v4 <- function(D, seed) {
  stopifnot(D$binary)
  rf <- function(X, y, Xn, s) stats::predict(ranger::ranger(x = X, y = factor(y, levels = 0:1), probability = TRUE, num.trees = 500,
                                                           min.node.size = 10, seed = s, num.threads = 1), Xn)$predictions[, "1"]
  mu <- lapply(0:1, function(a) { s <- D$w_tr == a; rf(D$Xr_tr[s, , drop = FALSE], D$y_tr[s], D$Xr_te, seed + a) })
  list(mu0 = .clip01(mu[[1]]), mu1 = .clip01(mu[[2]]), e = rf(D$Xr_tr, D$w_tr, D$Xr_te, seed + 2))
}

# -----------------------------------------------------------------------
# Scores AIPW, DR ATE, TMLE
# -----------------------------------------------------------------------
aipw_scores_v4 <- function(y, w, mu0, mu1, e) {
  e <- pmin(pmax(e, PS_CLIP_V4[1]), PS_CLIP_V4[2])
  phi1 <- mu1 + w * (y - mu1) / e; phi0 <- mu0 + (1 - w) * (y - mu0) / (1 - e)
  data.table(phi1 = phi1, phi0 = phi0, gamma = phi1 - phi0)
}

#' DR ATE, IC par la fonction d'influence ; RR (delta-méthode sur le log)
dr_ate_v4 <- function(sc, y, w) {
  n <- nrow(sc); m1 <- mean(sc$phi1); m0 <- mean(sc$phi0); rd <- m1 - m0
  se <- stats::sd(sc$gamma) / sqrt(n)
  if (!all(y %in% c(0, 1)))   # outcome continu : différence de moyennes, pas d'événements ni de RR
    return(data.table(n = n, n_ptz = sum(w), n_mero = sum(1 - w), events_ptz = NA_integer_, events_mero = NA_integer_,
                      crude_risk_ptz = mean(y[w == 1]), crude_risk_mero = mean(y[w == 0]), risk_ptz = m1, risk_mero = m0,
                      rd = rd, rd_lo = rd - 1.96 * se, rd_hi = rd + 1.96 * se, se = se, rr = NA_real_, rr_lo = NA_real_, rr_hi = NA_real_))
  ifl <- (sc$phi1 - m1) / m1 - (sc$phi0 - m0) / m0; se_lrr <- stats::sd(ifl) / sqrt(n)
  data.table(n = n, n_ptz = sum(w), n_mero = sum(1 - w), events_ptz = sum(y[w == 1]), events_mero = sum(y[w == 0]),
             crude_risk_ptz = mean(y[w == 1]), crude_risk_mero = mean(y[w == 0]),
             risk_ptz = m1, risk_mero = m0, rd = rd, rd_lo = rd - 1.96 * se, rd_hi = rd + 1.96 * se, se = se,
             rr = m1 / m0, rr_lo = exp(log(m1 / m0) - 1.96 * se_lrr), rr_hi = exp(log(m1 / m0) + 1.96 * se_lrr))
}

#' TMLE (tmle::tmle) avec estimations initiales fournies (hors pli ou ajustées
#' sur la dérivation) : seule l'étape de ciblage utilise les outcomes de l'échantillon
tmle_v4 <- function(y, w, mu0, mu1, e) {
  t <- tmle::tmle(Y = y, A = w, W = data.frame(c = rep(1, length(y))), Q = cbind(Q0W = mu0, Q1W = mu1),
                  g1W = pmin(pmax(e, PS_CLIP_V4[1]), PS_CLIP_V4[2]), family = "binomial")
  a <- t$estimates$ATE; r <- t$estimates$RR
  data.table(n = length(y), n_ptz = sum(w), n_mero = sum(1 - w), events_ptz = sum(y[w == 1]), events_mero = sum(y[w == 0]),
             crude_risk_ptz = mean(y[w == 1]), crude_risk_mero = mean(y[w == 0]),
             risk_ptz = NA_real_, risk_mero = NA_real_, rd = a$psi, rd_lo = a$CI[1], rd_hi = a$CI[2], se = sqrt(a$var.psi),
             rr = r$psi, rr_lo = r$CI[1], rr_hi = r$CI[2])
}

#' Overlap weighting, PS logistique non pénalisé (ligne de référence, ATO)
.ow_rd <- function(y, w, e) { ow <- ifelse(w == 1, 1 - e, e)
  c(mu1 = sum(ow[w == 1] * y[w == 1]) / sum(ow[w == 1]), mu0 = sum(ow[w == 0] * y[w == 0]) / sum(ow[w == 0])) }
