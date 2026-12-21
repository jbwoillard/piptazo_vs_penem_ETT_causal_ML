# =============================================================================
# run_figures_article.R — Figures de l'article en TIFF 600 dpi (demandes des
#   co-auteurs). Aucun résultat recalculé : tout est
#   lu dans les objets sauvegardés ; le jeu de test n'est pas relu.
# Usage : FA_STEP=figures|qa Rscript run_figures_article.R
#   figures : 7 figures (TIFF/PDF/PNG) + légendes + PNG 300 dpi lus par les deux rapports
#   qa      : figures_qa.csv + planche-contact
# Les rapports sont rendus ensuite par run_all_v4.1.R (V41_PHASE=R) et run_eicu.R (EICU_PHASE=7).
# =============================================================================
source("R/figures_article/fa_00_setup.R")
for (f in sort(list.files("R/figures_article", pattern = "^fa_(mimic|eicu|legends|qa)", full.names = TRUE))) source(f)
STEP <- Sys.getenv("FA_STEP", "figures")
stopifnot(md5_access_ok_fa())

FIGS_FA <- c("MIMIC_Fig1_flow_pipeline", "MIMIC_Fig2_ITE_tertiles", "MIMIC_Fig3_estimators", "MIMIC_Fig3b_estimators_with_OW",
             "MIMIC_Fig4_positivity_balance", "eICU_Fig1_study_design", "eICU_Fig2_positivity_balance")
REPORT_PNG_FA <- c(MIMIC_Fig1_flow_pipeline = OUT("output_v4.1/figures/fig1_flow_pipeline_article.png"),
                   MIMIC_Fig2_ITE_tertiles = OUT("output_v4.1/figures/fig2_hte_article.png"),
                   MIMIC_Fig3b_estimators_with_OW = OUT("output_v4.1/figures/fig3_estimator_robustness_article.png"),   # Q1 : 3b dans le rapport
                   MIMIC_Fig4_positivity_balance = OUT("output_v4.1/figures/fig4_positivity_balance_article.png"),
                   eICU_Fig1_study_design = OUT("output_eicu/figures/fig1_eicu_study_design_article.png"),
                   eICU_Fig2_positivity_balance = OUT("output_eicu/figures/fig2_eicu_positivity_balance_article.png"))

build_all_fa <- function() list(
  MIMIC_Fig1_flow_pipeline = fig_mimic1_fa(), MIMIC_Fig2_ITE_tertiles = fig_mimic2_fa(),
  MIMIC_Fig3_estimators = fig_mimic3_fa(FALSE), MIMIC_Fig3b_estimators_with_OW = fig_mimic3_fa(TRUE),
  MIMIC_Fig4_positivity_balance = fig_mimic4_fa(), eICU_Fig1_study_design = fig_eicu1_fa(), eICU_Fig2_positivity_balance = fig_eicu2_fa())

if (STEP == "figures") {
  cat("\n=== Figures de l'article ===\n")
  # réutilisation descriptive des τ̂ du test déjà lus (convention v4.1), sans nouvel accès
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | DESCRIPTIVE|B | source=output_v4/derived_data/test_per_patient_v4.rds | md5=",
      unname(tools::md5sum(OUT("output_v4/derived_data/test_per_patient_v4.rds"))),
      " | no new access, no model fitted on test outcomes | purpose=article Figure 2 (predicted ITE ranked; tertile thresholds from derivation)\n",
      sep = "", file = OUT("output_v4.1/logs/test_reuse.log"), append = TRUE)
  F <- build_all_fa()
  dims <- rbindlist(lapply(FIGS_FA, function(n) save_fa(F[[n]]$plot, n, F[[n]]$h, report_png = if (n %in% names(REPORT_PNG_FA)) REPORT_PNG_FA[[n]] else NULL)))
  legends_fa(F$MIMIC_Fig3b_estimators_with_OW)
  print(dims)
  stopifnot(md5_access_ok_fa())
}

if (STEP == "qa") {
  cat("\n=== QA des figures de l'article ===\n")
  F <- build_all_fa()
  tq <- rbindlist(lapply(FIGS_FA, function(n) {
    tp <- tiff_props_fa(file.path(OUT_FA, paste0(n, ".tiff"))); h_mm <- F[[n]]$h
    exp_w <- round(W_FA / 25.4 * DPI_FA); exp_h <- round(h_mm / 25.4 * DPI_FA)
    minpt <- min(vapply(F[[n]]$components, min_text_pt_fa, 1))
    strs <- unique(c(unlist(lapply(F[[n]]$components, strings_fa)), F[[n]]$texts, F[[n]]$labels))
    bad <- strs[grepl(FORBIDDEN_FA, strs, ignore.case = TRUE)]
    files_ok <- all(file.exists(file.path(OUT_FA, paste0(n, c(".tiff", ".pdf", ".png")))))
    data.table(figure = n,
               check = c("TIFF resolution 600 x 600 dpi (pixels/inch)", "TIFF compression LZW", "TIFF RGB, 3 samples x 8 bits",
                         "TIFF width 180 mm", "TIFF height <= 230 mm (as specified)", "Smallest text >= 7 pt at final size",
                         "No code variable name or raw technical text", "TIFF + PDF + PNG present"),
               details = c(sprintf("%s x %s %s", tp$res_x, tp$res_y, tp$res_unit), tp$compression, sprintf("%s, %s x %s", tp$photometric, tp$samples, tp$bits),
                           sprintf("%d px (expected %d)", tp$width_px, exp_w), sprintf("%d px = %.1f mm (expected %d)", tp$height_px, tp$height_px / DPI_FA * 25.4, exp_h),
                           sprintf("%.1f pt", minpt), if (length(bad)) paste(bad, collapse = " | ") else sprintf("%d strings checked", length(strs)), ""),
               ok = c(tp$res_x == 600 && tp$res_y == 600 && grepl("inch", tp$res_unit), grepl("LZW", tp$compression, ignore.case = TRUE),
                      grepl("RGB", tp$photometric) && tp$samples == 3L && tp$bits == 8L,
                      abs(tp$width_px - exp_w) <= 1, abs(tp$height_px - exp_h) <= 1 && h_mm <= H_MAX_FA, minpt >= PT_MIN_FA, length(bad) == 0L, files_ok))
  }))
  cc <- concordance_fa(F$MIMIC_Fig2_ITE_tertiles, F$MIMIC_Fig3_estimators, F$MIMIC_Fig3b_estimators_with_OW)
  fn <- flow_numbers_fa(F$MIMIC_Fig1_flow_pipeline, F$eICU_Fig1_study_design)
  leg <- readLines(file.path(OUT_FA, "legends_figures_article.md"))
  other <- rbind(
    data.table(figure = "MIMIC_Fig4", check = "Love plot: one clean label per model term (40), no spline term", details = sprintf("%d terms", F$MIMIC_Fig4_positivity_balance$n_terms),
               ok = F$MIMIC_Fig4_positivity_balance$n_terms == 40L && !any(grepl("ns\\(|spline", F$MIMIC_Fig4_positivity_balance$labels))),
    data.table(figure = "eICU_Fig2", check = "Love plot: 27 harmonized lines + eICU-specific variables in 6 summary lines", details = sprintf("%d + %d terms summarized",
               F$eICU_Fig2_positivity_balance$n_harmonized_lines, F$eICU_Fig2_positivity_balance$n_own_terms),
               ok = F$eICU_Fig2_positivity_balance$n_harmonized_lines == 27L && length(F$eICU_Fig2_positivity_balance$labels) == 33L),
    data.table(figure = "legends", check = "Legends written, no NA, every figure covered", details = "",
               ok = !any(grepl("\\bNA\\b", leg)) && sum(grepl("^\\*\\*Figure", leg)) == 6L),
    data.table(figure = "all", check = "MIMIC test set not re-read (test_set_access.log md5 unchanged)", details = MD5_ACCESS_FA, ok = md5_access_ok_fa()))
  qa <- rbind(tq, cc[, .(figure, check = paste("Displayed value =", reference, ":", item), details = displayed, ok)],
              fn[, .(figure, check = paste("Flow numbers:", item), details = displayed, ok)], other)
  qa[, status := fifelse(ok, "PASS", "FAIL")]
  fwrite(qa, file.path(OUT_FA, "figures_qa.csv"))
  contact_sheet_fa(FIGS_FA)
  print(qa[, .N, by = status]); print(qa[status == "FAIL"])
}

