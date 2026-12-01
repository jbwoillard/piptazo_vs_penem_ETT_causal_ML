# =============================================================================
# v41_04_hte.R — Phase D : hétérogénéité (point 7 ; docs/v4.1_plan.md, Phase D)
#   D1 tertiles du test : RD brute, RD pondérée OW (PS ajusté sur la
#   dérivation), DR (inchangé) ; D2 justification des modificateurs ;
#   D3 reformulation (borne non arrondie du Qini, dérivation, non-monotonie)
# =============================================================================
# Le jeu de test n'est pas relu : outcomes de l'accès unique de la Phase 2 v4
# (test_per_patient_v4.rds), PS logistique ajusté sur la dérivation sans
# outcome (test_frozen_predictions_v4.rds$e_glm) ; réutilisation journalisée
# dans test_reuse.log (plan Q5). La règle préspécifiée n'est pas modifiée.

# Références nouvelles (DOI vérifiés sur Crossref le 2026-11-26)
REFS_V41_NEW <- data.table(
  ref = c("hsu2008ckdaki", "hoste2015akiepi", "hammond2017vptz", "luther2018vptz", "rutter2017vptz", "brookes2004subgroup", "kent2020path"),
  doi = c("10.1038/ki.2008.107", "10.1007/s00134-015-3934-7", "10.1093/cid/ciw811", "10.1097/CCM.0000000000002769",
          "10.1128/AAC.02089-16", "10.1016/j.jclinepi.2003.08.009", "10.7326/M18-3667"),
  expected_title = c("The risk of acute renal failure in patients with chronic kidney disease",
                     "Epidemiology of acute kidney injury in critically ill patients: the multinational AKI-EPI study",
                     "Systematic review and metaanalysis of acute kidney injury associated with concomitant vancomycin and piperacillin/tazobactam",
                     "Vancomycin plus piperacillin-tazobactam and acute kidney injury in adults: a systematic review and meta-analysis",
                     "Nephrotoxicity during vancomycin therapy in combination with piperacillin-tazobactam or cefepime",
                     "Subgroup analyses in randomized trials: risks of subgroup-specific analyses",
                     "The Predictive Approaches to Treatment effect Heterogeneity (PATH) Statement"))

TERTILE_ESTIMATORS_V41 <- c(crude = "Crude risk difference (unadjusted; confounded)",
                            ow = "Overlap-weighted risk difference (logistic PS fitted on the derivation set)",
                            dr = "Doubly robust effect (mean of AIPW scores; primary figure)")

#' RD brute et RD OW par tertile, IC bootstrap patient intra-tertile
tertile_crude_ow_v41 <- function(pp, B, seed) {
  rd_c <- function(y, w) mean(y[w == 1]) - mean(y[w == 0])
  rd_o <- function(y, w, e) { r <- .ow_rd(y, w, e); r[["mu1"]] - r[["mu0"]] }
  rbindlist(lapply(levels(pp$tertile), function(tl) {
    x <- pp[tertile == tl]; set.seed(seed + match(tl, levels(pp$tertile)))
    bt <- t(vapply(seq_len(B), function(b) { s <- sample.int(nrow(x), replace = TRUE); ys <- x$y[s]; ws <- x$w[s]
      if (length(unique(ws)) < 2) return(c(NA_real_, NA_real_)); c(rd_c(ys, ws), rd_o(ys, ws, x$e_glm[s])) }, numeric(2)))
    rbind(data.table(tertile = tl, estimator = "crude", rd = rd_c(x$y, x$w), rd_lo = stats::quantile(bt[, 1], 0.025, na.rm = TRUE), rd_hi = stats::quantile(bt[, 1], 0.975, na.rm = TRUE)),
          data.table(tertile = tl, estimator = "ow", rd = rd_o(x$y, x$w, x$e_glm), rd_lo = stats::quantile(bt[, 2], 0.025, na.rm = TRUE), rd_hi = stats::quantile(bt[, 2], 0.975, na.rm = TRUE)))
  }))
}

fig_tertile_estimators_v41 <- function(te) {
  te <- copy(te)[, `:=`(tertile = factor(tertile, levels = TERTILE_LEVELS_V4, labels = c("Tertile 1\n(lowest predicted effect)", "Tertile 2", "Tertile 3\n(highest predicted effect)")),
                        estimator = factor(TERTILE_ESTIMATORS_V41[estimator], levels = TERTILE_ESTIMATORS_V41))]
  ggplot(te, aes(tertile, 100 * rd, colour = estimator, shape = estimator)) + geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_errorbar(aes(ymin = 100 * rd_lo, ymax = 100 * rd_hi), width = 0.2, position = position_dodge(width = 0.55), linewidth = 0.5) +
    geom_point(size = 2.3, position = position_dodge(width = 0.55)) +
    scale_colour_manual(values = setNames(c("grey45", "#762A83", "#B2182B"), TERTILE_ESTIMATORS_V41), name = NULL) +
    scale_shape_manual(values = setNames(c(1, 15, 16), TERTILE_ESTIMATORS_V41), name = NULL) +
    labs(x = NULL, y = "AKI by day 7, PTZ minus meropenem,\npercentage points (95% CI)") + theme_v4() + guides(colour = guide_legend(ncol = 1))
}
EFIGD_LEGEND_V41 <- paste("Held-out test set, tertiles of the predicted effect (thresholds fixed on the derivation set). The crude difference is confounded and is shown only",
                          "as a calibration benchmark; it is less variable than the doubly robust scores in small groups. Bootstrap (1,000 replicates within tertile) for the crude",
                          "and overlap-weighted differences; influence-function interval for the doubly robust effect. The pre-specified interpretation rule is unchanged.")

# --- Textes générés --------------------------------------------------------
fmt_lo_v41 <- function(x) if (abs(x) < 0.001) formatC(x, format = "f", digits = 5) else sprintf("%.3f", x)

modifiers_paragraph_v41 <- function(imp) {
  k_rank <- match("lab_potassium", imp$feature)
  sprintf(paste(
    "The two pre-specified modifiers were chosen on clinical grounds before any analysis: baseline eGFR, because reduced kidney reserve is a major risk factor for AKI [@hsu2008ckdaki]",
    "and the excess of AKI reported with piperacillin-tazobactam, mainly in combination with vancomycin [@hammond2017vptz; @luther2018vptz; @rutter2017vptz], may be larger when reserve is low;",
    "and intensive care at T0, as a marker of severity and of exposure to other renal insults [@hoste2015akiepi]. Vancomycin before T0, initially considered as a third modifier, is zero by design in population B;",
    "vancomycin co-initiation is analysed separately as part of the treatment strategy (joint strategies). Potassium, ranked %s in the variable importance of the selected model (eFigure 2),",
    "is a data-driven, exploratory finding, not a pre-specified modifier."), c("first", "second", "third", "fourth", "fifth")[k_rank])
}

heterogeneity_paragraph_v41 <- function(met, rule, tt, te, n_mero_test) {
  mono <- function(r) all(diff(r) >= 0)
  nm <- c(crude = !mono(te[estimator == "crude"][match(TERTILE_LEVELS_V4, tertile), rd]), ow = !mono(te[estimator == "ow"][match(TERTILE_LEVELS_V4, tertile), rd]))
  bench <- if (all(nm)) "crude and overlap-weighted differences were not monotonic (eFigure D)" else if (!any(nm)) "crude and overlap-weighted differences increased across tertiles (eFigure D)" else "crude and overlap-weighted differences did not agree on the pattern (eFigure D)"
  q <- met[set == "test" & metric == "adjusted_qini"]; a <- met[set == "test" & metric == "autoc"]
  der <- met[set != "test" & metric %in% c("adjusted_qini", "autoc")]
  stopifnot(all(der$lo < 0 & der$hi > 0))   # la phrase « included 0 for all five models » doit être vraie
  c(qini = sprintf("In the test set, the adjusted Qini coefficient was %.3f (95%% CI %s to %.3f; lower limit shown unrounded) and the AUTOC %.3f (%.3f to %.3f); under the pre-specified rule, applied to the unrounded limits, this is %s.",
                   q$estimate, fmt_lo_v41(q$lo), q$hi, a$estimate, a$lo, a$hi, rule$conclusion),
    derivation = sprintf("Cross-validated metrics of the five candidate models in the derivation set are in eTable 3 (%d meropenem initiators in the test set).", n_mero_test),
    tertiles = sprintf("Observed effects by tertile are in Figure 2B, with %s meropenem events per tertile; %s.", paste0(paste(head(tt$events_mero, -1), collapse = ", "), " and ", tail(tt$events_mero, 1)), bench))
}
