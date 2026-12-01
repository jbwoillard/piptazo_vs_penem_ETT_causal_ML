# =============================================================================
# v4_09_figures.R — Positivité (histogrammes miroirs), balance (love plot :
#   SMD et ratios de variance), Figure 3 (robustesse aux estimateurs)
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })   # patchwork attaché : méthodes des opérateurs & et +
COL_PTZ_V4 <- "#B2182B"; COL_MERO_V4 <- "#2166AC"
theme_v4 <- function(base = 9) theme_classic(base_size = base) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), legend.position = "bottom")
save_fig_v4 <- function(p, name, w_cm, h_cm) {
  ggsave(FIG_V4(paste0(name, ".png")), p, width = w_cm, height = h_cm, units = "cm", dpi = 300)
  ggsave(FIG_V4(paste0(name, ".pdf")), p, width = w_cm, height = h_cm, units = "cm")
}

#' Histogrammes miroirs : PTZ au-dessus, méropénème en dessous (effectifs)
fig_ps_mirror_v4 <- function(psd, facet_labels) {
  psd <- copy(psd)[, panel := factor(facet_labels[set], levels = unname(facet_labels))]
  br <- seq(0, 1, by = 0.02)
  h <- psd[, { hh <- graphics::hist(ps, breaks = br, plot = FALSE); .(mid = hh$mids, count = hh$counts) }, by = .(panel, treatment)]
  h[, y := fifelse(treatment == "PTZ", count, -count)]
  ggplot(h, aes(mid, y, fill = treatment)) + geom_col(width = 0.02, colour = NA) + geom_hline(yintercept = 0, linewidth = 0.3) +
    facet_wrap(~panel, scales = "free_y") + scale_fill_manual(values = c(PTZ = COL_PTZ_V4, meropenem = COL_MERO_V4),
                                                              labels = c(PTZ = "Piperacillin-tazobactam", meropenem = "Meropenem"), name = NULL) +
    scale_y_continuous(labels = abs) + labs(x = "Propensity score (probability of receiving piperacillin-tazobactam)", y = "Patients") +
    coord_cartesian(xlim = c(0, 1)) + theme_v4()
}

#' Données du love plot : termes du modèle (covariables, niveaux, indicateurs
#' de manquant) + termes hors modèle (carrés des continues standardisées,
#' interactions cliniques) ; SMD et ratio de variance, brut / IPW / OW
love_data_v4 <- function(d, spec, ps) {
  prep <- prep_fit_v4(d, spec); X <- prep_apply_v4(prep, d, splines = FALSE)
  cont <- names(prep$type)[prep$type == "cont"]
  Z <- scale(X[, cont, drop = FALSE])
  extra <- cbind(Z^2, X[, "icu_at_t0"] * X[, "vasopressor_24h"], X[, "icu_at_t0"] * X[, "vent_invasive_24h"], Z[, "age"] * Z[, "egfr_baseline"])
  colnames(extra) <- c(paste0(cont, "^2"), "icu_at_t0 x vasopressor_24h", "icu_at_t0 x vent_invasive_24h", "age x egfr_baseline")
  X <- cbind(X, extra); in_model <- c(rep(TRUE, ncol(X) - ncol(extra)), rep(FALSE, ncol(extra)))
  a <- as.integer(d$treatment == "PTZ"); ec <- pmin(pmax(ps, PS_CLIP_V4[1]), PS_CLIP_V4[2])
  W <- list(Unweighted = rep(1, length(a)), `IPW (ATE)` = ifelse(a == 1, 1 / ec, 1 / (1 - ec)), `Overlap weights` = ifelse(a == 1, 1 - ps, ps))
  wvar <- function(x, w) { m <- sum(w * x) / sum(w); sum(w * (x - m)^2) / sum(w) }
  rbindlist(lapply(seq_len(ncol(X)), function(j) {
    x <- X[, j]; binary <- all(x %in% c(0, 1))
    rbindlist(lapply(names(W), function(nm) { w <- W[[nm]]
      data.table(term = colnames(X)[j], in_model = in_model[j], binary = binary, weighting = nm, smd = .smd_v4(x, a, w),
                 variance_ratio = if (binary) NA_real_ else wvar(x[a == 1], w[a == 1]) / wvar(x[a == 0], w[a == 0])) }))
  }))
}

LOVE_LEGEND_V4 <- paste("With a logistic propensity score, overlap weights balance the mean of every covariate in the model exactly",
                        "(Li, Morgan & Zaslavsky 2018); balance is therefore also shown for variance ratios and for terms not in the model.")

#' Libellés lisibles des termes du love plot (indicateurs de manquant, niveaux, carrés, interactions)
love_label_v4 <- function(term) {
  short <- setNames(sub(" \\(.*$", "", COVARIATES_V4$label), COVARIATES_V4$var)
  full <- setNames(COVARIATES_V4$label, COVARIATES_V4$var)
  vapply(term, function(t) {
    if (t %in% names(full)) return(full[[t]])
    if (grepl("_missing$", t)) return(paste0(short[[sub("_missing$", "", t)]], ": missing (indicator)"))
    if (grepl("^anchor_year_group_", t)) { y <- sub("^anchor_year_group_", "", t); return(paste0("Period: ", substr(y, 1, 4), "-", substr(y, 5, 8))) }
    if (grepl("\\^2$", t)) return(paste0(short[[sub("\\^2$", "", t)]], ", squared"))
    if (grepl(" x ", t)) return(paste(short[strsplit(t, " x ")[[1]]], collapse = " x "))
    t }, character(1), USE.NAMES = FALSE)
}

fig_love_v4 <- function(ld, labels = NULL) {
  ld <- copy(ld)[, lab := love_label_v4(term)]
  ld[!(in_model), lab := paste0(lab, " (not in model)")]
  ord <- ld[weighting == "Unweighted"][order(abs(smd)), lab]
  ld[, lab := factor(lab, levels = unique(ord))]
  cols <- c(Unweighted = "grey55", `IPW (ATE)` = "#1B7837", `Overlap weights` = "#762A83")
  p1 <- ggplot(ld, aes(smd, lab, colour = weighting, shape = weighting)) + geom_vline(xintercept = c(-0.1, 0, 0.1), linetype = c(2, 1, 2), linewidth = 0.3) +
    geom_point(size = 1.4) + scale_colour_manual(values = cols, name = NULL) + scale_shape_manual(values = c(16, 17, 15), name = NULL) +
    labs(x = "Standardized mean difference (PTZ minus meropenem)", y = NULL) + theme_v4(7)
  p2 <- ggplot(ld[!is.na(variance_ratio)], aes(variance_ratio, lab, colour = weighting, shape = weighting)) +
    geom_vline(xintercept = c(0.5, 1, 2), linetype = c(2, 1, 2), linewidth = 0.3) + geom_point(size = 1.4) +
    scale_x_log10() + scale_colour_manual(values = cols, name = NULL) + scale_shape_manual(values = c(16, 17, 15), name = NULL) +
    labs(x = "Variance ratio (log scale)", y = NULL) + theme_v4(7)
  # légende en bas via theme_v4 ; l'opérateur `&` de patchwork n'est pas compatible avec ggplot2 4 (S7)
  patchwork::wrap_plots(p1, p2 + theme(axis.text.y = element_blank()), ncol = 2, widths = c(1.4, 1), guides = "collect")
}

#' Figure 3 : 10 estimateurs (+ référence OW), test (carré) et cohorte entière (rond)
fig_forest_estimators_v4 <- function(rows, primary_lo, primary_hi, labels) {
  r <- copy(rows)[, lab := factor(labels[estimator], levels = rev(unname(labels)))]
  r[, set := factor(set, levels = c("test", "full"), labels = c("Held-out test set", "Full cohort"))]
  ggplot(r, aes(100 * rd, lab, colour = set, shape = set)) +
    annotate("rect", xmin = 100 * primary_lo, xmax = 100 * primary_hi, ymin = -Inf, ymax = Inf, fill = "#F4C7C3", alpha = 0.5) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
    geom_errorbar(aes(xmin = 100 * rd_lo, xmax = 100 * rd_hi), width = 0.25, orientation = "y", position = position_dodge(width = 0.6), linewidth = 0.4) +
    geom_point(size = 2, position = position_dodge(width = 0.6)) +
    scale_colour_manual(values = c(`Held-out test set` = COL_PTZ_V4, `Full cohort` = COL_MERO_V4), name = NULL) +
    scale_shape_manual(values = c(`Held-out test set` = 15, `Full cohort` = 16), name = NULL) +
    labs(x = "Risk difference in AKI by day 7, percentage points (PTZ minus meropenem)", y = NULL) + theme_v4()
}
