# =============================================================================
# v4_04_split_phase0.R — Découpage 70/30 et eTable 1 (effectifs, positivité,
#   précision attendue) sans outcome par bras (docs/v4_focus_plan.md §6.1, Q2, Q4, Q5)
# =============================================================================

PS_CLIP_V4 <- c(0.01, 0.99)   # borne préspécifiée du PS pour l'ATE (Q5)

#' 70 % dérivation / 30 % test, stratifié sur traitement x AKI-J7, une fois.
#' L'outcome ne sert qu'à former les strates (aucune statistique n'en est tirée).
split_v4 <- function(d, outcome = "aki_d7_v31", p_test = 0.3, seed = SEED_V4) {
  strata <- paste(d$treatment, d[[outcome]])
  set.seed(seed)
  set <- rep("derivation", nrow(d))
  for (s in sort(unique(strata))) {
    idx <- which(strata == s)
    set[idx[sample.int(length(idx), round(p_test * length(idx)))]] <- "test"
  }
  data.table(hadm_id = d$hadm_id, set = set)
}

#' PS ridge (glmnet, alpha = 0, lambda.min par CV 5 plis) ajusté sur `tr`, prédit sur `te`
ps_ridge_fit_predict_v4 <- function(d, spec, tr, te, seed) {
  prep <- prep_fit_v4(d[tr], spec)
  Xtr <- prep_apply_v4(prep, d[tr]); Xte <- prep_apply_v4(prep, d[te])
  a <- as.integer(d$treatment[tr] == "PTZ")
  set.seed(seed)
  cv <- glmnet::cv.glmnet(Xtr, a, family = "binomial", alpha = 0, nfolds = 5)
  as.vector(stats::predict(cv, Xte, s = "lambda.min", type = "response"))
}

#' PS logistique non pénalisé (même design), ajusté et prédit sur le même jeu :
#' PS de la ligne de référence « overlap weighting » et des diagnostics de balance
ps_logistic_v4 <- function(d, spec) {
  X <- prep_apply_v4(prep_fit_v4(d, spec), d)
  fit <- suppressWarnings(stats::glm.fit(cbind(1, X), as.integer(d$treatment == "PTZ"), family = stats::binomial()))
  fit$fitted.values
}

#' Même PS logistique, ajusté sur tr et appliqué à te (référence OW sur le test)
ps_logistic_fit_predict_v4 <- function(d, spec, tr, te) {
  prep <- prep_fit_v4(d[tr], spec)
  fit <- suppressWarnings(stats::glm.fit(cbind(1, prep_apply_v4(prep, d[tr])), as.integer(d$treatment[tr] == "PTZ"), family = stats::binomial()))
  cf <- fit$coefficients; cf[is.na(cf)] <- 0
  as.vector(stats::plogis(cbind(1, prep_apply_v4(prep, d[te])) %*% cf))
}

#' PS hors pli (5 plis stratifiés sur le traitement) sur un jeu entier
ps_oof_v4 <- function(d, spec, K = 5, seed = SEED_V4) {
  set.seed(seed); f <- integer(nrow(d))
  for (s in split(seq_len(nrow(d)), d$treatment)) f[s] <- sample(rep(seq_len(K), length.out = length(s)))
  e <- numeric(nrow(d))
  for (k in seq_len(K)) e[f == k] <- ps_ridge_fit_predict_v4(d, spec, which(f != k), which(f == k), seed + k)
  e
}

.kish <- function(w) sum(w)^2 / sum(w^2)

#' Diagnostics de positivité et précision attendue pour un jeu (PS donné)
#' @param p_blind risque d'AKI global de la population, à l'aveugle du bras (Q2)
positivity_row_v4 <- function(a, e, p_blind, population, set, ps_source) {
  ec <- pmin(pmax(e, PS_CLIP_V4[1]), PS_CLIP_V4[2])
  w_ipw <- ifelse(a == 1, 1 / ec, 1 / (1 - ec)); w_ow <- ifelse(a == 1, 1 - e, e)
  ess1 <- .kish(w_ipw[a == 1]); ess0 <- .kish(w_ipw[a == 0])
  data.table(population = population, set = set, ps_source = ps_source,
             n = length(a), n_ptz = sum(a), n_meropenem = sum(1 - a),
             auc_ps = as.numeric(pROC::auc(pROC::roc(a, e, quiet = TRUE, direction = "<"))),
             pct_ps_clipped = 100 * mean(e < PS_CLIP_V4[1] | e > PS_CLIP_V4[2]),
             ps_min_meropenem = min(e[a == 0]), ps_max_ptz = max(e[a == 1]),
             max_ipw_weight = max(w_ipw),
             ess_ipw_ptz = ess1, ess_ipw_meropenem = ess0,
             ess_ow_ptz = .kish(w_ow[a == 1]), ess_ow_meropenem = .kish(w_ow[a == 0]),
             blinded_pooled_risk = p_blind,
             expected_ci_halfwidth_pp = 100 * 1.96 * sqrt(p_blind * (1 - p_blind) * (1 / ess1 + 1 / ess0)))
}

#' eTable 1 pour une population : cohorte entière (PS hors pli) et test (PS
#' ajusté sur la dérivation, appliqué au test)
etable1_population_v4 <- function(d, spec, split_ids, population) {
  a <- as.integer(d$treatment == "PTZ")
  p_blind <- mean(d$aki_d7_v31)
  log_v4("phase0.log", "population ", population, " : risque d'AKI global (aveugle du bras) utilisé pour la précision attendue")
  e_full <- ps_oof_v4(d, spec)
  tr <- which(d$hadm_id %in% split_ids[set == "derivation", hadm_id]); te <- which(d$hadm_id %in% split_ids[set == "test", hadm_id])
  e_test <- ps_ridge_fit_predict_v4(d, spec, tr, te, SEED_V4 + 100)
  list(table = rbind(positivity_row_v4(a, e_full, p_blind, population, "full cohort", "out-of-fold (5 folds)"),
                     positivity_row_v4(a[te], e_test, p_blind, population, "test set", "fitted on derivation set"),
                     data.table(population = population, set = "derivation set", ps_source = "-", n = length(tr),
                                n_ptz = sum(a[tr]), n_meropenem = sum(1 - a[tr])), fill = TRUE),
       ps = rbind(data.table(hadm_id = d$hadm_id, treatment = d$treatment, ps = e_full, set = "full cohort", population = population),
                  data.table(hadm_id = d$hadm_id[te], treatment = d$treatment[te], ps = e_test, set = "test set", population = population)))
}
