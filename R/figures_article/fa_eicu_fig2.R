# =============================================================================
# fa_eicu_fig2.R — eICU Figure 2 : positivité (A, miroir du PS SuperLearner
#   hors pli) et balance (B : 25 covariables harmonisées + 2 indicateurs de
#   manquant ; variables propres à eICU résumées en 6 lignes « max |SMD| »)
# Sources : data_eicu/eicu_predictions.rds (e_sl, w seulement),
#   eicu_positivity.csv, eicu_balance_love_data.csv
# Les données de balance ne contiennent pas d'indicatrices d'hôpital (le PS de
#   cette figure n'en comporte pas) : signalé dans la légende (Q6 du plan).
# =============================================================================

W_LOVE_EICU_FA <- c(`IPW (ATE), SuperLearner PS of the AIPW (out-of-fold)` = "IPW, SuperLearner PS of the AIPW (doubly robust estimator)",
                    `IPW (ATE), logistic PS` = "IPW, logistic PS",
                    `Overlap weights (ATO reference), logistic PS` = "Overlap weights, logistic PS",
                    Unweighted = "Unweighted")
EICU_GROUPS_FA <- data.table(
  pattern = c("^numbedscategory_", "^teachingstatus_", "^region_", "^unittype_", "^unitadmitsource_", "^log_h_icu_to_T0$"),
  label = c("Hospital bed count (max |SMD|)", "Teaching hospital (|SMD|)", "US region (max |SMD|)", "ICU type (max |SMD|)",
            "ICU admission source (max |SMD|)", "Time from ICU admission to T0 (|SMD|)"))

fig_eicu2_fa <- function() {
  pr <- readRDS(OUT("data_eicu/eicu_predictions.rds"))[, .(e_sl, w)]
  pos <- fread(OUT("output_eicu/tables/eicu_positivity.csv"))[ps == "SuperLearner (nuisance, out-of-fold)"]
  stopifnot(nrow(pos) == 1L)
  pa <- mirror_fa(pr$e_sl, pr$w == 1) + labs(tag = "A")

  ld <- fread(OUT("output_eicu/tables/eicu_balance_love_data.csv"))[in_model == TRUE]
  stopifnot(!any(grepl("^hosp", ld$term)), setequal(unique(ld$weighting), names(W_LOVE_EICU_FA)))
  ld[, grp := NA_character_]
  for (i in seq_len(nrow(EICU_GROUPS_FA))) ld[grepl(EICU_GROUPS_FA$pattern[i], term), grp := EICU_GROUPS_FA$label[i]]
  harm <- ld[is.na(grp)][, lab := label_fa(term)]
  stopifnot(uniqueN(harm$term) == 27L)
  own <- ld[!is.na(grp), .(smd = max(abs(smd), na.rm = TRUE), n_terms = .N), by = .(lab = grp, weighting)]
  ord_h <- harm[weighting == "Unweighted"][order(abs(smd)), lab]
  lev <- c(rev(EICU_GROUPS_FA$label), ord_h)                    # variables propres à eICU en bas, sous un trait
  d <- rbind(harm[, .(lab, weighting, smd)], own[, .(lab, weighting, smd)])
  d[, `:=`(lab = factor(lab, levels = lev), weighting = factor(W_LOVE_EICU_FA[weighting], levels = unname(W_LOVE_EICU_FA)))]
  pb <- love_plot_fa(d, unname(W_LOVE_EICU_FA), sep_y = nrow(EICU_GROUPS_FA) + 0.5) + labs(tag = "B")
  p <- patchwork::wrap_plots(patchwork::wrap_elements(full = pa), pb, ncol = 1, heights = c(1.2, 3.4))
  list(plot = p, h = 200, components = list(pa, pb), labels = lev, auc = pos$auc,
       n_harmonized_lines = uniqueN(harm$term), n_own_terms = ld[!is.na(grp), uniqueN(term)],
       displayed = disp_fa("eICU_Fig2", "labels", lev))
}
