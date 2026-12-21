# =============================================================================
# fa_mimic_fig3.R — MIMIC-IV Figure 3 (et 3b) : robustesse de l'ATE aux 10
#   estimateurs, format Cloceba Fig. 3 (graphique + deux colonnes de texte)
# Source : results_master_v4.1 (lignes B_test_* / B_full_* des estimateurs,
#   B_test_primary / B_full_secondary pour le X-learner retenu)
# =============================================================================

ESTIM_FA <- data.table(
  estimator = c("x_learner", "plogit_int", "aipw", "tmle", "dml", "causal_forest", "bart", "bcf", "r_learner", "t_learner"),
  label = c("X-learner (selected model)", "Penalized logistic regression with treatment interaction",
            "Augmented inverse probability weighting", "Targeted maximum likelihood estimation", "Double machine learning",
            "Generalized random forests (causal forest)", "Bayesian additive regression trees", "Bayesian causal forest",
            "R-learner", "T-learner"),
  block = c(1L, 2L, 2L, 2L, 2L, 3L, 3L, 3L, 4L, 4L))           # fond gris : blocs 1 et 3
OW_LABEL_FA <- "Overlap weighting (classical reference; ATO)"

#' Lignes de la figure lues dans results_master (test = primaire, full = secondaire)
fig3_rows_fa <- function(rm, with_ow) {
  id <- function(e, s) if (e == "x_learner") c(test = "B_test_primary", full = "B_full_secondary")[[s]] else paste0("B_", s, "_", e)
  est <- if (with_ow) rbind(ESTIM_FA, data.table(estimator = "ow_reference", label = OW_LABEL_FA, block = 5L)) else ESTIM_FA
  rbindlist(lapply(seq_len(nrow(est)), function(i) rbindlist(lapply(c("test", "full"), function(s) {
    ids <- id(est$estimator[i], s); r <- rm[analysis_id == ids]
    if (nrow(r) == 0L) return(data.table(row = i, estimator = est$estimator[i], label = est$label[i], block = est$block[i], set = s,
                                         analysis_id = ids, n = NA_integer_, rd = NA_real_, rd_lo = NA_real_, rd_hi = NA_real_))
    stopifnot(nrow(r) == 1L, r$estimator == est$estimator[i])
    data.table(row = i, estimator = est$estimator[i], label = est$label[i], block = est$block[i], set = s,
               analysis_id = ids, n = r$n, rd = r$rd, rd_lo = r$rd_lo, rd_hi = r$rd_hi) }))))
}

fig_mimic3_fa <- function(with_ow = FALSE) {
  rm <- RM_FA(); r <- fig3_rows_fa(rm, with_ow)
  prim <- row_fa(rm, "B_test_primary"); sec <- row_fa(rm, "B_full_secondary")
  n10 <- nrow(ESTIM_FA)
  r[, y := fifelse(row <= n10, (n10 + 1 - row) + if (with_ow) 1.3 else 0, 1)]
  r[, y_pt := y + fifelse(set == "test", 0.16, -0.16)]
  r[, txt := fifelse(is.na(rd), "—", ci_cloceba_fa(rd, rd_lo, rd_hi))]
  rows <- unique(r[, .(row, label, block, y)])
  bands <- rows[block %in% c(1L, 3L), .(ymin = min(y) - 0.5, ymax = max(y) + 0.5), by = block]
  ylim <- c(min(rows$y) - 0.6, max(rows$y) + 0.6)
  lev_set <- c(test = sprintf("Primary analysis (held-out test set, N = %s)", fmtn_fa(prim$n)),
               full = sprintf("Secondary analysis (full cohort refit, N = %s)", fmtn_fa(sec$n)))
  r[, setf := factor(lev_set[set], levels = unname(lev_set))]
  brk <- c("Penalized logistic regression with treatment interaction" = "Penalized logistic regression<br>with treatment interaction",
           "Augmented inverse probability weighting" = "Augmented inverse<br>probability weighting",
           "Targeted maximum likelihood estimation" = "Targeted maximum<br>likelihood estimation",
           "Generalized random forests (causal forest)" = "Generalized random forests<br>(causal forest)",
           "Bayesian additive regression trees" = "Bayesian additive<br>regression trees")
  brk[[OW_LABEL_FA]] <- "Overlap weighting<br>(classical reference; ATO)"
  wrapl <- function(x) ifelse(x %in% names(brk), brk[x], x)   # retours à la ligne (affichage seulement)
  ylab <- ifelse(rows$row == 1L, paste0("**", rows$label, "**"), wrapl(rows$label))
  xr <- range(100 * c(r$rd_lo, r$rd_hi), 0, na.rm = TRUE)

  pf <- ggplot(r[!is.na(rd)]) +
    geom_rect(data = bands, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), fill = COL_BAND_FA, inherit.aes = FALSE) +
    annotate("rect", xmin = 100 * prim$rd_lo, xmax = 100 * prim$rd_hi, ymin = -Inf, ymax = Inf, fill = "#E8A49C", alpha = 0.3) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey30") +
    geom_errorbar(aes(y = y_pt, xmin = 100 * rd_lo, xmax = 100 * rd_hi, colour = setf), width = 0.14, linewidth = 0.4, orientation = "y", show.legend = FALSE) +
    geom_point(aes(100 * rd, y_pt, colour = setf, shape = setf), size = 1.9) +
    scale_colour_manual(values = setNames(c(COL_RED_FA, COL_BLUE_FA), lev_set), name = NULL) +
    scale_shape_manual(values = setNames(c(15, 16), lev_set), name = NULL) +
    scale_y_continuous(breaks = rows$y, labels = ylab, expand = c(0, 0)) +
    scale_x_continuous(breaks = scales::breaks_pretty(6)) +
    coord_cartesian(ylim = ylim, xlim = xr + c(-1, 1)) +
    labs(x = "Absolute risk difference for 7-day AKI (PTZ vs meropenem), %", y = NULL) +
    theme_fa() + theme(axis.text.y = ggtext::element_markdown(size = PT_FA[["axis"]], colour = "black", lineheight = 1.05, halign = 1),
                       legend.position = "bottom", legend.direction = "vertical", legend.justification = "left")
  if (with_ow) pf <- pf + geom_hline(yintercept = 1.65, linewidth = 0.4, colour = "grey40")

  tx <- dcast(r, row + y ~ set, value.var = "txt")
  hdr_y <- ylim[2] + 0.15
  pt <- ggplot(tx) +
    geom_rect(data = bands, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), fill = COL_BAND_FA, inherit.aes = FALSE) +
    geom_text(aes(0.02, y, label = test), hjust = 0, colour = COL_RED_FA, size = pt2size(PT_FA[["label"]]), family = FONT_FA) +
    geom_text(aes(0.52, y, label = full), hjust = 0, colour = COL_BLUE_FA, size = pt2size(PT_FA[["label"]]), family = FONT_FA) +
    annotate("text", x = c(0.02, 0.52), y = hdr_y, label = c("Primary ATE\n(95% CI)", "Secondary ATE\n(95% CI)"), hjust = 0, vjust = 0,
             colour = c(COL_RED_FA, COL_BLUE_FA), fontface = "bold", size = pt2size(PT_FA[["label"]]), lineheight = 0.95, family = FONT_FA) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(ylim = ylim, clip = "off") + theme_void(base_family = FONT_FA) + theme(plot.margin = margin(9, 2, 2, 0, "mm"))
  if (with_ow) pt <- pt + geom_hline(yintercept = 1.65, linewidth = 0.4, colour = "grey40")
  pf <- pf + theme(plot.margin = margin(9, 1, 2, 2, "mm"))
  p <- patchwork::wrap_plots(pf, pt, ncol = 2, widths = c(1.25, 1))
  list(plot = p, h = if (with_ow) 160 else 150, components = list(pf, pt), rows = r,
       displayed = rbind(disp_fa(if (with_ow) "MIMIC_Fig3b" else "MIMIC_Fig3", paste(r$analysis_id, "text"), r$txt),
                         disp_fa(if (with_ow) "MIMIC_Fig3b" else "MIMIC_Fig3", c("legend primary", "legend secondary"), unname(lev_set))))
}
