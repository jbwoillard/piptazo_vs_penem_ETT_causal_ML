# =============================================================================
# v41_06_report.R — Phase R : rapport v4.1 (résolution des tables v4 / v4.1,
#   nombres-clés, Figure 1 mise à jour, checklist TARGET, bibliographie, QA)
#   (docs/v4.1_plan.md, Phase R)
# =============================================================================

#' Chemin d'une table : output_v4.1 d'abord, puis output_v4 (tables v4 inchangées)
tabpath_v41 <- function(f) {
  for (o in OUT(c("output_v4.1", "output_v4"))) for (d in c("tables", "results")) {
    p <- file.path(o, d, basename(f)); if (file.exists(p)) return(p) }
  stop("table not found: ", f)
}
tab_v41 <- function(f) fread(tabpath_v41(f))

#' Nombres dérivés cités dans le texte, calculés depuis les tables (v4 et v4.1)
key_numbers_v41 <- function() {
  e1 <- tab_v41("etable1_population_positivity_v4.csv"); e2 <- tab_v41("etable2_missing_data_v4.csv")
  t2 <- tab_v41("table2_baseline_B_v41.csv"); rm <- tab_v41("results_master_v4.1.csv")
  ev <- tab_v41("etable6_evalues_v4.csv"); it <- tab_v41("hte_interpretation_v4.csv")
  ld <- tab_v41("balance_love_data_v41.csv")[in_model == TRUE]
  imp <- tab_v41("variable_importance_v4.csv"); cov_ratio <- as.numeric(tab_v41("phaseE_texts_v41.csv")[name == "c3g_ratio", text])
  tv <- tab_v41("tab_vanco_timing_v41.csv")
  kept <- merge(COVARIATES_V4, e2[, .(var, decision)], by = "var")[!grepl("^excluded", decision)]
  rob <- rm[role %in% c("PRIMARY", "SECONDARY", "ROBUSTNESS")]
  vc <- t2[grepl("^Vancomycin IV co-initiated", Characteristic)]
  pct_of <- function(s) as.numeric(sub("^[0-9,]+ \\(([0-9.]+)\\)$", "\\1", s))
  mx <- function(w) max(abs(ld[weighting == w, smd]), na.rm = TRUE)
  data.table(name = c("n_covariates", "n_covariates_constant", "pct_missing_lactate", "pct_missing_bilirubin",
                      "auc_full", "auc_test", "ess_mero_full", "ess_mero_test", "pct_clipped_full",
                      "max_smd_raw", "max_smd_ipw", "max_smd_ipw_ridge", "max_smd_ow", "vanco_coinit_pct_ptz", "vanco_coinit_pct_mero",
                      "rob_test_min", "rob_test_max", "rob_full_min", "rob_full_max",
                      "evalue_primary", "evalue_primary_ci", "rr_lo_primary", "pct_tau_positive",
                      "potassium_rank", "c3g_ratio", "n_vanco_earlier"),
             value = c(uniqueN(kept$group), e2[grepl("no variation", decision), .N], e2[var == "lab_lactate", pct_missing], e2[var == "lab_bilirubin", pct_missing],
                       e1[population == "B" & set == "full cohort", auc_ps], e1[population == "B" & set == "test set", auc_ps],
                       e1[population == "B" & set == "full cohort", ess_ipw_meropenem], e1[population == "B" & set == "test set", ess_ipw_meropenem],
                       e1[population == "B" & set == "full cohort", pct_ps_clipped],
                       mx("Unweighted"), mx("IPW (ATE), logistic PS"), mx("IPW (ATE), ridge PS of the AIPW (out-of-fold)"), mx("Overlap weights (ATO reference), logistic PS"),
                       pct_of(vc$PTZ), pct_of(vc$Meropenem),
                       min(rob[set == "test", rd]), max(rob[set == "test", rd]), min(rob[set == "full", rd]), max(rob[set == "full", rd]),
                       ev[1, evalue_point], ev[1, evalue_ci], ev[1, rr_lo], it$pct_tau_positive,
                       match("lab_potassium", imp$feature), cov_ratio, tv[item %like% "earlier in the admission", k_ptz + k_mero]))
}

#' Figure 1 v4 avec la ligne des sensibilités mise à jour (per-protocol IPCW,
#' stratégies conjointes avec la vancomycine)
fig1_flow_pipeline_v41 <- function(flow, e1, selected_label) {
  p <- fig1_flow_pipeline_v4(flow, e1, selected_label)
  old <- "Sensitivity (supplement): populations A (<=24 h) and C (<=72 h), per-protocol-like, multiple imputation, complete cases"
  new <- "Sensitivity and exploratory (supplement): populations A (<=24 h) and C (<=72 h), per-protocol (IPCW),\nvancomycin joint strategies (6-h grace period), multiple imputation, complete cases"
  for (i in seq_along(p$layers)) if (is.data.frame(p$layers[[i]]$data) && "txt" %in% names(p$layers[[i]]$data)) {
    dd <- copy(p$layers[[i]]$data); hit <- grepl(old, dd$txt, fixed = TRUE)
    stopifnot(any(hit)); dd[hit, `:=`(txt = sub(old, new, txt, fixed = TRUE), h = 0.9, y = y + 0.05)]; p$layers[[i]]$data <- dd
  }
  p$coordinates$limits$y <- c(-6.9, 10.8)
  p
}

target_checklist_v41 <- function() {
  t <- target_checklist_v4()
  t[item == "7b", location := "Table 1; Methods (vancomycin co-initiation); eTables 7-9, eFigure 3 (timing, order entry, DAG, joint strategies)"]
  t[item == "7h.ii", location := "Supplement (eTables 4-10, eFigures 1 and 4)"]
  t[item == "15", location := "Discussion; Conclusion; eTable 12"]
  t[item == "18", `:=`(location = "MIMIC-IV analyses not pre-registered (Methods); eICU validation plan committed before the eICU outcomes were extracted and registered on OSF (doi:10.17605/OSF.IO/CE7KV) after the analyses (not pre-registered; separate report)", status = "reported")]
  t[item == "19", location := "Code in the project repository (run_all_v4.R, run_all_v4.1.R, R/v4, R/v4.1); data via PhysioNet"]
  t[]
}

# Bibliographie v4.1 = v4 + références des Phases D et E (DOI vérifiés)
REFS_V41_LIT <- data.table(
  ref = c("harris2018merino", "qian2023acorn", "alshehri2022vptz", "alshehri2025vptz", "pan2024vptz"),
  doi = c("10.1001/jama.2018.12163", "10.1001/jama.2023.20583", "10.3390/antibiotics11040526", "10.1186/s12879-024-10227-0", "10.1093/jac/dkae410"),
  expected_title = c("Effect of Piperacillin-Tazobactam vs Meropenem on 30-Day Mortality for Patients With",
                     "Cefepime vs Piperacillin-Tazobactam in Adults Hospitalized With Acute Infection",
                     "Comparative Risk of Acute Kidney Injury Following Concurrent Administration of Vancomycin with Piperacillin/Tazobactam or Meropenem",
                     "Evaluating the risk of acute kidney injury and mortality associated with concomitant use of vancomycin with piperacillin/tazobactam or meropenem",
                     "Vancomycin combined with piperacillin/tazobactam increases the risk of acute kidney injury"))

#' Recalcule chaque nombre émis (tables résolues comme dans le Rmd)
qa_inline_v41 <- function(log, rm) {
  if (is.null(log) || nrow(log) == 0) return(data.table(ok = FALSE, n = 0L, n_mismatch = NA_integer_))
  re <- vapply(seq_len(nrow(log)), function(i) {
    l <- log[i]
    v <- if (l$source == "results_master") rm[analysis_id == l$ref][[l$field]] else {
      t <- tab_v41(l$source)
      for (kc in strsplit(strsplit(l$ref, "&", fixed = TRUE)[[1]], "=", fixed = TRUE)) t <- t[as.character(get(kc[1])) == kc[2]]
      t[[l$field]] }
    if (length(v) != 1) return(NA_character_)
    fmt_v4(v, l$fmt, l$scale)
  }, character(1))
  data.table(ok = all(!is.na(re) & re == log$emitted), n = nrow(log), n_mismatch = sum(is.na(re) | re != log$emitted))
}

# Constantes de protocole admises dans le texte narratif (v4 + v4.1 : fenêtres
# de vancomycine et de landmark, intervalles de 12 h, percentiles de troncature)
PROTOCOL_NUMBERS_V41 <- union(PROTOCOL_NUMBERS_V4, c("99", "200", "500", "1,000", "2004", "2008", "2015", "2022", "2023", "11", "8", "9", "13", "60",
                                                     "000"))   # « 1,000 » (constante de protocole : réplicats bootstrap)
qa_narrative_numbers_v41 <- function(rmd) {
  r <- qa_narrative_numbers_v4(rmd)
  bad <- setdiff(strsplit(r$not_allowed, ", ")[[1]], PROTOCOL_NUMBERS_V41)
  data.table(ok = length(bad) == 0, n_numbers = r$n_numbers, not_allowed = paste(bad, collapse = ", "))
}

#' Sections héritées de v3.x (ACORN est désormais cité comme littérature, hors section héritée)
qa_legacy_sections_v41 <- function(html_main) {
  t <- html_text_v4(html_main)
  hits <- regmatches(t, gregexpr("\\b(broad population|three-arm|3-arm|negative control|reconciliation|waterfall|cascade)\\b", t, ignore.case = TRUE, perl = TRUE))[[1]]
  data.table(ok = length(hits) == 0, hits = paste(unique(hits), collapse = ", "))
}
