# =============================================================================
# v4_07_hte_metrics.R — Métriques d'hétérogénéité et règle de sélection
#   (docs/v4_focus_plan.md §6.2-6.3)
# =============================================================================
# Priorité = tau prédit (excès de risque sous PTZ) : une métrique élevée
# signifie que le modèle identifie les patients au plus grand excès de risque.
#  - Qini ajusté : RATE (grf), pondération Qini, scores doublement robustes ;
#  - AUTOC       : RATE (grf), pondération AUTOC ;
#  - C-for-benefit (van Klaveren 2018) : appariement 1:1 PTZ-méropénème sur
#    tau prédit ; effet observé de la paire = Y(PTZ) - Y(méropénème) ;
#    concordance entre effet prédit (moyenne de la paire) et effet observé.

rate_v4 <- function(gamma, tau, target, R = 1000, seed = SEED_V4) {
  set.seed(seed)
  r <- grf::rank_average_treatment_effect.fit(gamma, tau, target = target, R = R)
  c(estimate = unname(r$estimate), se = unname(r$std.err))
}

.match_pairs_v4 <- function(tau, w, seed) {
  set.seed(seed)
  t_idx <- which(w == 1); c_idx <- which(w == 0)
  if (length(c_idx) > length(t_idx)) { tmp <- t_idx; t_idx <- c_idx; c_idx <- tmp; swapped <- TRUE } else swapped <- FALSE
  avail <- rep(TRUE, length(t_idx)); pairs <- matrix(NA_integer_, length(c_idx), 2)
  for (i in sample(seq_along(c_idx))) {
    dd <- abs(tau[t_idx] - tau[c_idx[i]]); dd[!avail] <- Inf
    j <- which.min(dd); avail[j] <- FALSE
    pairs[i, ] <- if (swapped) c(c_idx[i], t_idx[j]) else c(t_idx[j], c_idx[i])
  }
  pairs   # colonne 1 = PTZ, colonne 2 = méropénème
}

.cindex_pairs <- function(pred, obs) {
  dp <- outer(pred, pred, "-"); do <- outer(obs, obs, "-")
  use <- upper.tri(do) & do != 0
  conc <- sum((dp[use] * do[use]) > 0) + 0.5 * sum(dp[use] == 0)
  conc / sum(use)
}

c_for_benefit_v4 <- function(tau, y, w, B = 1000, seed = SEED_V4) {
  p <- .match_pairs_v4(tau, w, seed)
  pred <- (tau[p[, 1]] + tau[p[, 2]]) / 2; obs <- y[p[, 1]] - y[p[, 2]]
  est <- .cindex_pairs(pred, obs)
  set.seed(seed + 1)
  bt <- replicate(B, { s <- sample.int(length(pred), replace = TRUE); .cindex_pairs(pred[s], obs[s]) })
  c(estimate = est, lo = unname(stats::quantile(bt, 0.025, na.rm = TRUE)), hi = unname(stats::quantile(bt, 0.975, na.rm = TRUE)),
    n_pairs = length(pred))
}

#' Les trois métriques d'un modèle (IC 95 % : RATE ± 1,96 SE bootstrap grf ;
#' C-for-benefit : bootstrap percentile des paires)
hte_metrics_v4 <- function(tau, gamma, y, w, model, population, set, B = 1000, seed = SEED_V4) {
  q <- rate_v4(gamma, tau, "QINI", B, seed); a <- rate_v4(gamma, tau, "AUTOC", B, seed + 1)
  cb <- c_for_benefit_v4(tau, y, w, B, seed + 2)
  data.table(population = population, set = set, model = model,
             metric = c("adjusted_qini", "autoc", "c_for_benefit"),
             estimate = c(q[["estimate"]], a[["estimate"]], cb[["estimate"]]),
             lo = c(q[["estimate"]] - 1.96 * q[["se"]], a[["estimate"]] - 1.96 * a[["se"]], cb[["lo"]]),
             hi = c(q[["estimate"]] + 1.96 * q[["se"]], a[["estimate"]] + 1.96 * a[["se"]], cb[["hi"]]),
             n = length(tau), n_pairs = c(NA, NA, cb[["n_pairs"]]))
}

#' Règle préspécifiée : rang agrégé = 0,50 rang(Qini) + 0,25 rang(AUTOC) +
#' 0,25 rang(C-for-benefit) (rang 1 = meilleur) ; égalité : Qini puis ordre de la liste
select_model_v4 <- function(met) {
  w <- dcast(met, model ~ metric, value.var = "estimate")
  w[, `:=`(rank_qini = rank(-adjusted_qini, ties.method = "min"), rank_autoc = rank(-autoc, ties.method = "min"),
           rank_cfb = rank(-c_for_benefit, ties.method = "min"))]
  w[, aggregate_rank := 0.50 * rank_qini + 0.25 * rank_autoc + 0.25 * rank_cfb]
  w[, list_order := match(model, names(LEARNERS_V4))]
  setorder(w, aggregate_rank, -adjusted_qini, list_order)
  w[, selected := seq_len(.N) == 1L]
  w[]
}
