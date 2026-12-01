# =============================================================================
# v4_11_hte.R — Hétérogénéité de l'effet (jeu de test) : Figure 2 (ITE triés
#   par tertile ; DR ATE par tertile), BLP, règle d'interprétation
#   préspécifiée, importance des variables (docs/v4_focus_plan.md §7, Phase 4)
# =============================================================================
# Le jeu de test n'est pas relu : on utilise les résultats par patient de
# l'accès unique de la Phase 2 (test_per_patient_v4.rds). Seuils des tertiles
# figés sur les τ̂ hors pli de la dérivation (CV de sélection).

TERTILE_LEVELS_V4 <- c("Tertile 1 (lowest predicted effect)", "Tertile 2", "Tertile 3 (highest predicted effect)")
COL_TERTILE_V4 <- setNames(c("#2166AC", "grey55", "#B2182B"), TERTILE_LEVELS_V4)

assign_tertile_v4 <- function(tau, thr) factor(TERTILE_LEVELS_V4[1 + (tau > thr[1]) + (tau > thr[2])], levels = TERTILE_LEVELS_V4)

#' DR ATE par groupe : moyenne des scores AIPW Γ, IC normal
dr_by_group_v4 <- function(pp) {
  pp[, .(n = .N, n_ptz = sum(w), n_mero = sum(1 - w), events_ptz = sum(y[w == 1]), events_mero = sum(y[w == 0]),
         mean_predicted_tau = mean(tau), min_predicted_tau = min(tau), max_predicted_tau = max(tau),
         rd = mean(gamma), se = stats::sd(gamma) / sqrt(.N),
         rd_lo = mean(gamma) - 1.96 * stats::sd(gamma) / sqrt(.N), rd_hi = mean(gamma) + 1.96 * stats::sd(gamma) / sqrt(.N)),
     keyby = tertile]
}

#' Best linear projection : moindres carrés des Γ sur les modificateurs, SE HC3
blp_v4 <- function(gamma, X, analysis) {
  f <- stats::lm(gamma ~ ., data = data.frame(gamma = gamma, X, check.names = FALSE))
  ct <- lmtest::coeftest(f, vcov. = sandwich::vcovHC(f, type = "HC3"))
  data.table(analysis = analysis, term = rownames(ct), estimate = ct[, 1], se = ct[, 2],
             lo = ct[, 1] - 1.96 * ct[, 2], hi = ct[, 1] + 1.96 * ct[, 2], n = length(gamma))
}

#' Règle préspécifiée sur les IC du Qini ajusté et de l'AUTOC (test)
hte_rule_v4 <- function(met_test, tau_test) {
  ex0 <- function(m) met_test[metric == m, lo > 0 | hi < 0]
  q <- ex0("adjusted_qini"); a <- ex0("autoc")
  data.table(qini_ci_excludes_0 = q, autoc_ci_excludes_0 = a,
             conclusion = if (!q && !a) "no evidence of heterogeneity" else if (q && a) "evidence of heterogeneity" else "inconclusive (one of the two intervals includes 0)",
             tertile_figure_role = if (!q && !a) "calibration check" else "heterogeneity result",
             importance_placement = if (!q && !a) "supplement only" else "supplement (eFigure 2), cited in the main text",
             pct_tau_positive = 100 * mean(tau_test > 0), all_same_sign = all(tau_test > 0) || all(tau_test < 0))
}

#' Ré-ajuste le modèle sélectionné sur la dérivation avec les graines de la
#' Phase 2 (même chemin que fit_predict_v4) et renvoie aussi les modèles
refit_selected_v4 <- function(d, spec, der, tst, selected, seed = SEED_V4 + 5000) {
  D <- designs_v4(d, spec, der, tst, "aki_d7_v31")
  N <- nuisances_v4(D, seed)
  p <- LEARNER_FUNS_V4[[selected]](D, N, seed + 100 * match(selected, ALL_LEARNERS_V4))
  c(p, list(features = colnames(D$Xr_tr)))
}

#' Importance des variables du X-learner : gain XGBoost des deux modèles de
#' l'effet (τ0 ajusté sur les méropénèmes, τ1 sur les PTZ), pondéré comme dans
#' la prédiction (τ = e τ0 + (1 - e) τ1)
importance_x_learner_v4 <- function(models, features) {
  g <- function(b) { im <- xgboost::xgb.importance(model = b); setNames(im$Gain, im$Feature)[features] }
  g0 <- g(models$tau0); g1 <- g(models$tau1); g0[is.na(g0)] <- 0; g1[is.na(g1)] <- 0
  imp <- data.table(feature = features, gain_tau0 = g0, gain_tau1 = g1,
                    importance = models$weight_tau0 * g0 + (1 - models$weight_tau0) * g1)
  imp[, importance := importance / sum(importance)]
  setorder(imp, -importance)
  imp[, label := love_label_v4(feature)]
  imp[]
}

fig2_hte_v4 <- function(pp, tt, thr, ylim_b = c(-100, 100)) {
  a <- copy(pp)[order(tau)][, rank := .I]
  cut_ranks <- c(a[tau <= thr[1], max(rank)], a[tau <= thr[2], max(rank)]) + 0.5
  pa <- ggplot(a, aes(rank, 100 * tau, colour = tertile)) + geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_vline(xintercept = cut_ranks, linetype = 2, linewidth = 0.3) + geom_point(size = 0.7) +
    scale_colour_manual(values = COL_TERTILE_V4, name = NULL) +
    labs(x = "Patients of the held-out test set, ranked by predicted effect", y = "Predicted individualized effect,\npercentage points (PTZ minus meropenem)", tag = "A") +
    theme_v4()
  pb <- ggplot() + geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_jitter(data = pp, aes(tertile, 100 * gamma, colour = tertile), width = 0.25, height = 0, size = 0.4, alpha = 0.15) +
    geom_errorbar(data = tt, aes(tertile, ymin = 100 * rd_lo, ymax = 100 * rd_hi, colour = tertile), width = 0.15, linewidth = 0.7) +
    geom_point(data = tt, aes(tertile, 100 * rd, colour = tertile), size = 3) +
    geom_point(data = tt, aes(tertile, 100 * mean_predicted_tau), shape = 4, size = 2.5, colour = "black") +
    scale_colour_manual(values = COL_TERTILE_V4, guide = "none") + coord_cartesian(ylim = ylim_b) +
    scale_x_discrete(labels = c("Tertile 1", "Tertile 2", "Tertile 3")) +
    labs(x = NULL, y = "Observed doubly robust effect,\npercentage points (95% CI)", tag = "B") + theme_v4()
  patchwork::wrap_plots(pa, pb, ncol = 2, widths = c(1.5, 1))
}

fig_importance_v4 <- function(imp, top = 15) {
  x <- imp[seq_len(min(top, .N))][, label := factor(label, levels = rev(label))]
  ggplot(x, aes(100 * importance, label)) + geom_col(fill = "grey40", width = 0.7) +
    labs(x = "Relative importance in the effect models (% of XGBoost gain)", y = NULL) + theme_v4()
}
