# =============================================================================
# fa_mimic_fig4.R — MIMIC-IV Figure 4 : positivité (A, histogrammes miroirs du
#   PS) et balance (B, love plot : SMD des 40 termes du modèle, un libellé
#   propre par terme, trié par |SMD brut| décroissant)
# Sources : ps_phase0_v4.rds (PS hors pli / dérivation, population B),
#   etable1_population_positivity_v4.csv, balance_love_data_v41.csv
# =============================================================================

W_LOVE_MIMIC_FA <- c(`IPW (ATE), ridge PS of the AIPW (out-of-fold)` = "IPW, ridge PS of the AIPW (doubly robust estimator)",
                     `IPW (ATE), logistic PS` = "IPW, logistic PS",
                     `Overlap weights (ATO reference), logistic PS` = "Overlap weights, logistic PS",
                     Unweighted = "Unweighted")

fig_mimic4_fa <- function() {
  psd <- readRDS(OUT("output_v4/derived_data/ps_phase0_v4.rds"))
  psd <- psd[population == "B", .(ps, ptz = treatment == "PTZ", set)]
  e1 <- fread(OUT("output_v4/tables/etable1_population_positivity_v4.csv"))[population == "B"]
  lab_of <- function(s) { r <- e1[set == s]; stopifnot(nrow(r) == 1L, r$n == psd[set == s, .N])
    sprintf("%s (n = %s)\n%s %.2f; ESS meropenem %.0f", c(`full cohort` = "Full cohort", `test set` = "Test set")[[s]],
            fmtn_fa(r$n), c(`full cohort` = "out-of-fold AUC", `test set` = "AUC")[[s]], r$auc_ps, r$ess_ipw_meropenem) }
  facet_lab <- c(`full cohort` = lab_of("full cohort"), `test set` = lab_of("test set"))
  pa <- mirror_fa(psd$ps, psd$ptz, factor(facet_lab[psd$set], levels = unname(facet_lab))) + labs(tag = "A")

  ld <- fread(OUT("output_v4.1/tables/balance_love_data_v41.csv"))[in_model == TRUE]
  stopifnot(setequal(unique(ld$weighting), names(W_LOVE_MIMIC_FA)), ld[, .N, by = term][, all(N == 4L)])
  ld[, lab := label_fa(term)]
  ord <- ld[weighting == "Unweighted"][order(abs(smd)), lab]          # plus grand |SMD brut| en haut
  ld[, `:=`(lab = factor(lab, levels = ord), weighting = factor(W_LOVE_MIMIC_FA[weighting], levels = unname(W_LOVE_MIMIC_FA)))]
  pb <- love_plot_fa(ld, unname(W_LOVE_MIMIC_FA)) + labs(tag = "B")
  p <- patchwork::wrap_plots(patchwork::wrap_elements(full = pa), pb, ncol = 1, heights = c(1.35, 3.9))
  list(plot = p, h = 225, components = list(pa, pb), labels = c(levels(ld$lab), unname(facet_lab)),
       displayed = disp_fa("MIMIC_Fig4", c("panel full", "panel test"), unname(facet_lab)), n_terms = uniqueN(ld$term))
}
