# =============================================================================
# fa_mimic_fig2.R — MIMIC-IV Figure 2 : ITE prédits du jeu de test classés (A)
#   et effet doublement robuste observé par tertile (B), format Cloceba Fig. 2
# Sources : test_per_patient_v4.rds (τ̂ de l'accès unique de la Phase 2 ; objet
#   sauvegardé, le jeu de test n'est pas relu), seuils de hte_interpretation_v4.csv,
#   B_test_tertile_1..3 de results_master_v4.1
# =============================================================================

fig_mimic2_fa <- function() {
  tp <- readRDS(OUT("output_v4/derived_data/test_per_patient_v4.rds"))[, .(tau)]   # τ̂ seulement
  it <- fread(OUT("output_v4/tables/hte_interpretation_v4.csv"))
  thr <- c(it$threshold_t1_t2, it$threshold_t2_t3)
  rm <- RM_FA(); tt <- rbindlist(lapply(1:3, function(k) row_fa(rm, paste0("B_test_tertile_", k))[, k := k]))
  a <- copy(tp)[order(tau)][, `:=`(rank = .I, k = as.integer(assign_tertile_v4(tau, thr)))]
  n_k <- a[, .N, keyby = k]
  stopifnot(identical(n_k$N, tt$n), nrow(a) == row_fa(rm, "B_test_primary")$n)
  cut_ranks <- a[, max(rank), by = k][k < 3, V1] + 0.5
  a[, kf := factor(k)]

  pa <- ggplot(a, aes(rank, 100 * tau, colour = kf)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") +
    geom_vline(xintercept = cut_ranks, linetype = 2, linewidth = 0.3, colour = "grey60") +
    geom_point(size = 0.55) +
    scale_colour_manual(values = setNames(COL_TERT_FA, 1:3), guide = "none") +
    scale_x_continuous(breaks = NULL, expand = expansion(mult = 0.01)) +
    labs(x = "Patients grouped by predicted individualized treatment effect", y = "Predicted individualized\ntreatment effect, %", tag = "A") +
    theme_fa()

  tt[, `:=`(kf = factor(k), lab = sprintf("%s\n(95%% CI, %s to %s)", pct1_fa(rd), pct1_fa(rd_lo), pct1_fa(rd_hi)))]
  xlab <- sprintf("%s\n(n = %s)", c("T1: lowest predicted ITE", "T2: middle predicted ITE", "T3: highest predicted ITE"), fmtn_fa(tt$n))
  pts <- a[, .(kf, tau)]
  tt[, y_lab := 100 * pmax(rd_hi, a[, max(tau), keyby = k]$V1) + 1.5]   # étiquette au-dessus de l'IC et des points
  y_top <- max(tt$y_lab) + 8; y_bot <- min(100 * c(tt$rd_lo, a$tau)) - 2
  pb <- ggplot() +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey40") +
    geom_point(data = pts, aes(as.numeric(kf), 100 * tau, colour = kf), size = 0.5, alpha = 0.3,
               position = position_jitter(width = 0.15, height = 0, seed = 20261209)) +
    geom_errorbar(data = tt, aes(x = k, ymin = 100 * rd_lo, ymax = 100 * rd_hi), width = 0.08, linewidth = 0.4, colour = "black") +
    geom_point(data = tt, aes(k, 100 * rd, colour = kf), size = 2.6) +
    geom_text(data = tt, aes(k, y_lab, label = lab), vjust = 0, size = pt2size(PT_FA[["label"]]), lineheight = 0.95, family = FONT_FA) +
    scale_colour_manual(values = setNames(COL_TERT_FA, 1:3), guide = "none") +
    scale_x_continuous(breaks = 1:3, labels = xlab, limits = c(0.5, 3.5)) +
    coord_cartesian(ylim = c(y_bot, y_top)) +
    labs(x = "Predicted individualized treatment effect tertile",
         y = "Observed absolute risk difference for 7-day AKI\n(doubly robust ATE, PTZ vs meropenem), %", tag = "B") +
    theme_fa()
  p <- patchwork::wrap_plots(pa, pb, ncol = 1, heights = c(1, 1.35))
  list(plot = p, h = 200, components = list(pa, pb),
       displayed = rbind(disp_fa("MIMIC_Fig2", paste0("B_test_tertile_", 1:3, " label"), tt$lab),
                         disp_fa("MIMIC_Fig2", paste0("B_test_tertile_", 1:3, " n"), xlab)),
       tertile_n = n_k$N)
}
