# =============================================================================
# ry_03_report_inputs.R — Tables et figures redessinées pour les corrections
#   des rapports : tracés et mises en forme
#   seulement, à partir de résultats déjà sauvegardés (aucune estimation).
#   - v4.1 : Figure 3 avec l'estimation primaire en premier (D2) ; eTable des
#     matrices X (MIMIC, A3)
#   - eICU : effets par hôpital anonymisés + ligne poolée (E5), eFigure 3
#     avec les mêmes libellés
# Usage : Rscript R/review_responses/ry_03_report_inputs.R
# =============================================================================
options(warn = 1)
Sys.setenv(V4_OUT = "output_v4.1")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
for (f in c(sort(list.files("R/v4", "^v4_.*\\.R$", full.names = TRUE)), sort(list.files("R/v4.1", "^v41_.*\\.R$", full.names = TRUE)),
            sort(list.files("R/eicu", "^eicu_.*\\.R$", full.names = TRUE)))) source(f)

# --- v4.1, Figure 3 : primaire (X-learner sélectionné) en haut -----------------
rm <- rm_load_v41()
SELECTED <- tab_v41("etable3_learner_selection_v4.csv")[selected == TRUE, model]
labs3 <- c(ESTIMATORS_V41, ow_reference = "Overlap weighting, logistic PS (classical reference, ATO)")
labs3[[SELECTED]] <- paste0(labs3[[SELECTED]], " [selected; primary]")
labs3 <- labs3[c(SELECTED, setdiff(names(labs3), SELECTED))]
prim <- rm[analysis_id == "B_test_primary"]
fr_rows <- rm[population == "B" & set %in% c("test", "full") & estimator %in% c(names(ESTIMATORS_V41), "ow_reference") & outcome == "aki_d7_v31" &
                (analysis_id %like% "^B_(test|full)_" & !analysis_id %like% "sec_|tertile|per_protocol|multiple|complete|vanco|pp_")]
stopifnot(nrow(fr_rows) == 22L)
save_fig_v4(fig_forest_estimators_v4(fr_rows, prim$rd_lo, prim$rd_hi, sub("; ", ";\n", labs3, fixed = TRUE)), "fig3_estimator_robustness_v41", 22, 12)

# --- v4.1, eTable des matrices X (lignes MIMIC) ------------------------------
xm <- fread(OUT("output_eicu/tables/etable_xmatrix_by_analysis.csv"))
fwrite(xm[analysis %like% "^MIMIC-IV v4.1"], TAB_V4("etableF_xmatrix_v41.csv"))

# --- eICU, effets par hôpital (≥ 20 patients par bras) -------------------------
h <- fread(file.path(OUT_EICU, "tables", "etable_hospital_effects.csv"))[order(-n, hospitalid)]
h[, hospital := paste("Hospital", seq_len(.N))]                  # anonymisé, par effectif décroissant
mt <- fread(file.path(OUT_EICU, "tables", "etable_hospital_meta.csv"))
fwrite(h[, .(hospital, n, n_ptz, n_mero, yi, sei, lo = yi - 1.96 * sei, hi = yi + 1.96 * sei)], file.path(OUT_EICU, "tables", "etable_hospital_effects_anonymized.csv"))
fp <- copy(h)[order(yi)][, lab := factor(paste0(hospital, " (n=", n, ")"), levels = paste0(hospital, " (n=", n, ")"))]
save_fig_e(ggplot(fp, aes(100 * yi, lab)) + geom_vline(xintercept = 0, linewidth = 0.3) + geom_vline(xintercept = 100 * mt$estimate, linetype = 2, colour = "#B2182B") +
             geom_errorbar(aes(xmin = 100 * (yi - 1.96 * sei), xmax = 100 * (yi + 1.96 * sei)), width = 0.2, orientation = "y") + geom_point() +
             labs(x = "Doubly robust effect, percentage points (95% CI)", y = NULL) + theme_v4(), "efig_eicu_hospital_forest", 16, 4 + 0.45 * nrow(fp))
# --- eICU, estimateurs MIMIC-IV mis en regard (D3) : lignes recopiées de results_master_v4.1
me <- rm[analysis_id %in% c("B_test_primary", "B_full_secondary", "B_test_aipw", "B_full_aipw"),
         .(analysis_id, set, estimator, n, n_ptz, n_mero, events_ptz, events_mero, risk_ptz, risk_mero, rd, rd_lo, rd_hi, rr, rr_lo, rr_hi, ci_method)]
me[, analysis := fcase(analysis_id == "B_test_primary", "MIMIC-IV population B, X-learner AIPW, test set (primary)",
                       analysis_id == "B_full_secondary", "MIMIC-IV population B, X-learner AIPW, full population (secondary)",
                       analysis_id == "B_test_aipw", "MIMIC-IV population B, AIPW SuperLearner, test set",
                       analysis_id == "B_full_aipw", "MIMIC-IV population B, AIPW SuperLearner, full population")]
fwrite(me, file.path(OUT_EICU, "tables", "mimic_ate_estimators_for_eicu.csv"))
cat("ok\n")
