# =============================================================================
# v41_03_report_fixes.R — Phase C : corrections du rapport (points 4, 5, 6, 8)
#   C1 Table 2 sans lignes constantes ; C2 pondération (Figure 4 à légende
#   unique, IPW en premier) ; C3 libellé DML et spécification des estimateurs ;
#   C4 phrase E-value (docs/v4.1_plan.md, Phase C)
# =============================================================================

# --- C1 ---------------------------------------------------------------
TABLE2_FOOTNOTE_V41 <- paste("No patient received an intravenous antibacterial in the 48 h before T0 (eligibility criterion);",
                             "vancomycin and aminoglycoside exposure before T0 was therefore zero in both arms.")
table2_v41 <- function(d, spec, ps) {
  t2 <- table2_v4(d, spec, ps)
  const <- merge(COVARIATES_V4, spec[grepl("^excluded \\(no variation", decision), .(var)], by = "var")$label
  t2 <- t2[!vapply(Characteristic, function(x) any(startsWith(x, const)), logical(1))]
  t2[, Note := sub("^0 in both arms by design.*$", "", Note)]
  attr(t2, "footnote") <- TABLE2_FOOTNOTE_V41
  t2
}

# --- C2 ---------------------------------------------------------------
WEIGHTING_LEVELS_V41 <- c(`IPW (ATE), logistic PS` = "#1B7837", `IPW (ATE), ridge PS of the AIPW (out-of-fold)` = "#5AAE61",
                          `Overlap weights (ATO reference), logistic PS` = "#762A83", Unweighted = "grey55")

#' Données du love plot : IPW avec le PS logistique et avec le PS ridge hors
#' pli réellement utilisé par l'AIPW ; OW (référence ATO) ; non pondéré
love_data_v41 <- function(d, spec, ps_logistic, ps_ridge) {
  a <- love_data_v4(d, spec, ps_logistic)
  b <- love_data_v4(d, spec, ps_ridge)[weighting == "IPW (ATE)"]
  a[, weighting := fcase(weighting == "IPW (ATE)", "IPW (ATE), logistic PS", weighting == "Overlap weights", "Overlap weights (ATO reference), logistic PS", default = weighting)]
  b[, weighting := "IPW (ATE), ridge PS of the AIPW (out-of-fold)"]
  rbind(a, b)
}

fig_love_v41 <- function(ld) {
  ld <- copy(ld)[, lab := love_label_v4(term)]
  ld[!(in_model), lab := paste0(lab, " (not in model)")]
  ord <- ld[weighting == "Unweighted"][order(abs(smd)), lab]
  ld[, lab := factor(lab, levels = unique(ord))]
  ld[, weighting := factor(weighting, levels = names(WEIGHTING_LEVELS_V41))]
  sh <- setNames(c(17, 2, 15, 16), names(WEIGHTING_LEVELS_V41))
  p1 <- ggplot(ld, aes(smd, lab, colour = weighting, shape = weighting)) + geom_vline(xintercept = c(-0.1, 0, 0.1), linetype = c(2, 1, 2), linewidth = 0.3) +
    geom_point(size = 1.3) + scale_colour_manual(values = WEIGHTING_LEVELS_V41, name = NULL) + scale_shape_manual(values = sh, name = NULL) +
    labs(x = "Standardized mean difference\n(PTZ minus meropenem)", y = NULL) + theme_v4(7) + guides(colour = guide_legend(nrow = 2))
  p2 <- ggplot(ld[!is.na(variance_ratio)], aes(variance_ratio, lab, colour = weighting, shape = weighting)) +
    geom_vline(xintercept = c(0.5, 1, 2), linetype = c(2, 1, 2), linewidth = 0.3) + geom_point(size = 1.3) +
    scale_x_log10() + scale_colour_manual(values = WEIGHTING_LEVELS_V41, name = NULL) + scale_shape_manual(values = sh, name = NULL) +
    labs(x = "Variance ratio\n(log scale)", y = NULL) + theme_v4(7) + guides(colour = guide_legend(nrow = 2))
  patchwork::wrap_plots(p1, p2 + theme(axis.text.y = element_blank()), ncol = 2, widths = c(1.4, 1), guides = "collect") +
    patchwork::plot_annotation(theme = theme(legend.position = "bottom"))
}

#' Figure 4 en une seule image (A miroir du PS, B love plot) : une seule légende
fig4_v41 <- function(pA, pB) patchwork::wrap_plots(pA + labs(tag = "A"), patchwork::wrap_elements(full = pB) + labs(tag = "B"), ncol = 1, heights = c(1, 2.6))

FIG4_CAPTION_V41 <- paste(
  "Figure 4. Positivity and balance in population B. A, mirror histograms of the propensity score (piperacillin-tazobactam above, meropenem below),",
  "out-of-fold in the full population and fitted on the derivation set for the test set. B, standardized mean differences and variance ratios after",
  "inverse probability weighting for the average treatment effect (IPW, ATE; the diagnostic relevant to the primary AIPW estimator), with an unpenalized logistic",
  "propensity score and with the ridge propensity score used by the AIPW; after overlap weighting (classical reference, overlap-population estimand, ATO); and unweighted.",
  "With a logistic propensity score, overlap weights balance the mean of every covariate in the model exactly (Li, Morgan & Zaslavsky 2018);",
  "balance is therefore also shown for variance ratios and for terms not in the model.")

# --- C3 ---------------------------------------------------------------
ESTIMATORS_V41 <- ESTIMATORS_V4
ESTIMATORS_V41[["dml"]] <- "Double machine learning (DoubleML, interactive regression model; random-forest nuisance models)"

#' Spécification des estimateurs (une source pour l'eTable et le texte)
estimator_spec_v41 <- function() {
  ps_ridge <- "Ridge logistic regression (glmnet), natural splines; bounded to [0.01; 0.99]"
  cf_txt <- "Test set: fitted on the derivation set; full cohort: 5-fold cross-fitting"
  data.table(
    estimator = names(ESTIMATORS_V41), label = unname(ESTIMATORS_V41),
    r_package = c("glmnet", "SuperLearner", "tmle (initial estimates from SuperLearner)", "DoubleML (mlr3, ranger)", "grf", "dbarts", "bcf", "xgboost, grf", "xgboost", "xgboost"),
    outcome_models = c("Lasso logistic regression with treatment-by-covariate interactions (treatment unpenalized), natural splines",
                       "SuperLearner (main-terms logistic regression, elastic net, random forest) with treatment as a covariate",
                       "Same SuperLearner as AIPW, then targeting step",
                       "Random forests (ranger, 500 trees, minimum node size 10)",
                       "Honest causal forest (2,000 trees, tuned), centred with a regression forest",
                       "Bayesian additive regression trees, probit (200 trees; 1,000 posterior draws after 500 burn-in)",
                       "Bayesian causal forest (1,000 draws after 1,000 burn-in), propensity score as covariate",
                       "XGBoost effect model on the R-loss, regression forest for E[Y|X]",
                       "XGBoost outcome models by arm, then XGBoost effect models weighted by the propensity score",
                       "XGBoost outcome models by arm"),
    propensity_model = c(ps_ridge, "SuperLearner (same library); bounded to [0.01; 0.99]", "SuperLearner (same library); bounded to [0.01; 0.99], then the tmle package default bound",
                         "Random forest (ranger); trimmed at 0.01 (DoubleML trimming_threshold)", ps_ridge, ps_ridge, ps_ridge, ps_ridge, ps_ridge, ps_ridge),
    cross_fitting = c(cf_txt, cf_txt, cf_txt, "Full cohort: DoubleML 5-fold cross-fitting; test set: nuisances fitted on the derivation set, orthogonal score", cf_txt, cf_txt, cf_txt, cf_txt, cf_txt, cf_txt),
    average_effect = c(rep("Mean of augmented inverse-probability-weighted scores (influence-function CI)", 2), "TMLE (influence-curve CI)", "Orthogonal (AIPW) score (DoubleML standard error)",
                       rep("Mean of augmented inverse-probability-weighted scores built with the model's outcome predictions (influence-function CI)", 6)),
    reference = c("", "@vanderlaan2007superlearner", "@gruber2012tmle", "@chernozhukov2018dml; @bach2024doubleml", "@athey2019grf", "@hill2011bart", "@hahn2020bcf",
                  "@nie2021rlearner", "@kunzel2019metalearners", "@kunzel2019metalearners"))
}

#' Troncature des PS des estimateurs SuperLearner (dont TMLE) : borne
#' [0,01 ; 0,99] et borne par défaut du package tmle (5 / (sqrt(n) log n))
ps_truncation_v41 <- function() {
  f <- readRDS(DERIN_V4("full_crossfit_predictions_v4.rds")); t <- readRDS(DERIN_V4("test_frozen_predictions_v4.rds"))
  rbindlist(lapply(list(full = f, test = t), function(x) {
    n <- nrow(x); gb <- 5 / sqrt(n) / log(n)
    data.table(n = n, min_ps_sl = min(x$sl_e), max_ps_sl = max(x$sl_e),
               pct_outside_001_099_sl = 100 * mean(x$sl_e < PS_CLIP_V4[1] | x$sl_e > PS_CLIP_V4[2]),
               tmle_default_bound = gb, pct_outside_tmle_bound = 100 * mean(x$sl_e < gb | x$sl_e > 1 - gb),
               pct_outside_001_099_ridge = 100 * mean(x$e < PS_CLIP_V4[1] | x$e > PS_CLIP_V4[2]),
               pct_below_001_rf = 100 * mean(x$rf_e < PS_CLIP_V4[1] | x$rf_e > PS_CLIP_V4[2]))
  }), idcol = "set")
}

# --- Textes générés (méthodes, limites), relus en Phase R ----------------
weighting_paragraph_v41 <- function(rm, ld) {
  mx <- function(w) max(abs(ld[weighting == w & (in_model), smd]), na.rm = TRUE)
  sprintf(paste(
    "The primary estimator is augmented inverse probability weighting (AIPW), whose estimand is the average treatment effect (ATE) in population B.",
    "Its propensity score is a ridge-penalized logistic regression bounded to [0.01; 0.99].",
    "Neither inverse probability weighting (IPW) nor overlap weighting is the adjustment used: AIPW combines the propensity score with outcome models and remains consistent if either is correctly specified.",
    "Balance after IPW for the ATE is the diagnostic relevant to the AIPW and is shown first in Figure 4B: maximum absolute standardized mean difference %.3f with an unpenalized logistic propensity score",
    "and %.3f with the ridge propensity score used by the AIPW (whose outcome models address residual imbalance).",
    "Overlap weighting is shown because it is the classical reference of Figure 3; its estimand is the average effect in the overlap (equipoise) population (ATO), and with a logistic propensity score it balances every covariate mean exactly.",
    "The two estimands answer different questions; in the full population: ATE %+.1f and ATO %+.1f percentage points."),
    mx("IPW (ATE), logistic PS"), mx("IPW (ATE), ridge PS of the AIPW (out-of-fold)"),
    100 * rm[analysis_id == "B_full_secondary", rd], 100 * rm[analysis_id == "B_full_ow_reference", rd])
}

tmle_sentence_v41 <- function(tr) sprintf(paste(
  "TMLE is sensitive to extreme propensity scores; SuperLearner propensity scores ranged from %.2f to %.2f in the full population,",
  "with %.1f%% outside [0.01; 0.99] and %.1f%% beyond the default bound of the tmle package."),
  tr[set == "full", min_ps_sl], tr[set == "full", max_ps_sl], tr[set == "full", pct_outside_001_099_sl], tr[set == "full", pct_outside_tmle_bound])

evalue_sentence_v41 <- function(ev) {
  p <- ev[analysis %like% "^Primary"]
  sprintf(paste(
    "Residual confounding by indication cannot be excluded. The E-value indicates that an unmeasured confounder would need to be associated with both treatment choice and AKI",
    "by a risk ratio of %.2f each to explain away the point estimate, but of only %.2f to move the confidence interval of the primary estimate to include the null",
    "(on the risk-ratio scale, whose interval reaches %.3f, although that of the risk difference excludes 0); it quantifies the strength of confounding required, not whether such confounding exists."),
    p$evalue_point, p$evalue_ci, p$rr_lo)
}
