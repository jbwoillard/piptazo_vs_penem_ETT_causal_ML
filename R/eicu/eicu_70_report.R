# =============================================================================
# eicu_70_report.R — Phase 7 : rapport eICU (tables résolues, nombres-clés,
#   déviations, Figure 1, Figure 4 corrigée, checklist TARGET, results_eicu.json,
#   QA d'acceptation)
# =============================================================================

#' Chemin d'une table : output_eicu (tables, results), puis docs et le dossier des modèles gelés
tabpath_e <- function(f) {
  for (p in c(file.path(OUT_EICU, c("tables", "results"), f), file.path("docs", f), file.path(FROZEN_DIR, f))) if (file.exists(p)) return(p)
  stop("table not found: ", f)
}
tab_e <- function(f) fread(tabpath_e(f))
res_e <- function() readRDS(file.path(OUT_EICU, "results", "results_eicu.rds"))

#' Ligne(s) d'une table filtrée par une liste nommée de clés (comparaison en caractères)
lookup_e <- function(source, key) {
  t <- if (identical(source, "results_eicu")) res_e() else tab_e(source)
  for (nm in names(key)) t <- t[as.character(get(nm)) == as.character(key[[nm]])]
  t
}

#' Nombres dérivés cités dans le texte (une ligne par clé), calculés depuis les tables
key_numbers_eicu <- function() {
  cov <- tab_e("etable_hospital_coverage.csv"); flow <- tab_e("eicu_population_flow.csv"); map <- tab_e("covariate_mapping_mimic_eicu.csv")
  look <- tab_e("eicu_lookback_by_arm.csv"); hs <- tab_e("eicu_meropenem_by_hospital_summary.csv"); fu <- tab_e("eicu_follow_up_by_arm.csv")
  t3 <- tab_e("table3_eicu_outcomes_ate.csv"); ld <- tab_e("eicu_balance_love_data.csv")[in_model == TRUE & !grepl("^hosp_", term)]
  ih <- tab_e("eicu_internal_hte_metrics.csv"); gml <- tab_e("etable_genericml_dr.csv"); bc <- tab_e("etable_bcf_pooled_subgroups.csv")
  sh <- tab_e("eicu_tertile_shares.csv"); hte6 <- tab_e("etable_eicu_sensitivity_hte.csv")
  prim <- t3[analysis %like% "^eICU primary"]
  elig <- cov[has_medication >= HOSP_COVERAGE_MIN_EICU & has_lab >= HOSP_COVERAGE_MIN_EICU]
  last <- flow[.N]; pop_h <- tab_e("eicu_meropenem_by_hospital.csv")
  data.table(name = c("n_hospitals_total", "n_hospitals_eligible", "n_hospitals_population", "n_hospitals_zero_mero", "n_hospitals_primary", "n_hospitals_micro",
                      "n_population", "n_population_ptz", "n_population_mero", "n_primary_all", "n_primary_mero_all",
                      "n_harmonized", "n_identical", "n_approximated", "n_unavailable", "n_constant",
                      "pct_t0_6h_ptz", "pct_t0_6h_mero", "pct_lookback24_ptz", "pct_lookback24_mero", "median_followup_ptz", "median_followup_mero",
                      "pct_discharged_ptz", "pct_discharged_mero", "pct_evaluable_primary",
                      "max_smd_ipw_sl_nohosp", "internal_qini_max_hi", "n_internal_learners", "bcf_min", "bcf_max", "pct_tertile1_eicu",
                      "gml_best_het_p_eicu", "gml_best_het_p_pooled", "n_sens_hte_models", "mimic_n", "mimic_mero"),
             value = c(nrow(cov), nrow(elig), nrow(pop_h), hs$with_0pct_mero, prim$n_hospitals, sum(cov$has_microLab > 0),
                       last$n, last$n_ptz, last$n_mero, sum(fu$n), fu[treatment == "meropenem", n],
                       map[status %in% c("identical", "approximated"), .N], map[status == "identical", .N], map[status == "approximated", .N],
                       map[status == "unavailable", .N], map[!status %in% c("identical", "approximated", "unavailable"), .N],
                       look[treatment == "PTZ", pct_t0_within_6h_of_icu], look[treatment == "meropenem", pct_t0_within_6h_of_icu],
                       look[treatment == "PTZ", pct_lookback_ge_24h], look[treatment == "meropenem", pct_lookback_ge_24h],
                       fu[treatment == "PTZ", median_follow_up_h], fu[treatment == "meropenem", median_follow_up_h],
                       fu[treatment == "PTZ", pct_discharged_alive_before_d7], fu[treatment == "meropenem", pct_discharged_alive_before_d7],
                       100 * prim$n / sum(fu$n),
                       max(abs(ld[weighting %like% "SuperLearner", smd]), na.rm = TRUE), max(ih[metric == "adjusted_qini", hi]), uniqueN(ih$model),
                       min(bc$posterior_mean), max(bc$posterior_mean), 100 * sh[tertile == 1, tertile_share],
                       gml[analysis == "eICU" & learner == best & term == "BLP_HET", p_adjusted], gml[analysis != "eICU" & learner == best & term == "BLP_HET", p_adjusted],
                       uniqueN(hte6$model), t3[outcome == "aki_d7_v31", n], t3[outcome == "aki_d7_v31", n_mero]))
}

#' Déviations : divergences prompt/SAP (D), amendement v0.2 avant déverrouillage (B),
#' décisions postérieures au déverrouillage (P). Texte uniquement (aucun résultat).
deviations_eicu <- function() rbind(
  data.table(id = paste0("B", 1:9), timing = "Amendment v0.2 (before unblinding)",
    sap = c("Transported model: full MIMIC X-learner, unavailable covariates set to the MIMIC reference",
            "Primary outcome: AKI by day 7", "All eligible hospitals", "Cross-fitting grouping not specified",
            "Restriction rule: > 5% of propensity scores outside [0.01; 0.99]", "Culture sites as covariates",
            "Calibration by tertiles", "S2: initiation >= 24 h after ICU admission", "Secondary outcomes as listed"),
    done = c("X-learner refitted on MIMIC population B with the harmonized covariates only (primary); v0.1 model and identical-covariates model as sensitivity analyses",
             "AKI within (T0; min(T0 + 7 d, ICU discharge)]; IPCW and >= 72 h of follow-up as sensitivity analyses; MIMIC comparator recomputed with the same censored definition",
             "Primary population: hospitals with at least one initiator of each drug; >= 5 of each drug and all hospitals as sensitivity analyses",
             "Nuisance models with hospital indicators and folds stratified on treatment; inference clustered by hospital",
             "Replaced by B3 (restriction by hospital)", "Unavailable in eICU (eTable 3)",
             "Tertiles kept (SAP); quintiles added, labelled not in the SAP", "Kept (descriptive if fewer than 300 meropenem initiators); >= 6 h of look-back added",
             "Change in blood urea nitrogen added (not in the SAP)")),
  data.table(id = paste0("D", c(5, 6, 7, 8, 11, 12)), timing = "Plan (before unblinding)",
    sap = c("Propensity score: SuperLearner", "Hospital eligibility not specified", "Pooled analysis: leave-centres-out by region",
            "No internal eICU heterogeneity, generic ML, PATH, eGFR curves or hospital meta-analysis", "Fewer than 300 meropenem initiators: descriptive heterogeneity",
            "Model frozen before registration"),
    done = c("SuperLearner with hospital-grouped (then, B4, treatment-stratified) cross-fitting; ridge as positivity diagnostic only",
             "Coverage rule fixed before looking at exposure (>= 80% of stays with medication and laboratory data)",
             "Done as specified (Phase 6b); leave-hospitals-out policy tree and Bayesian causal forest added as additional analyses",
             "Reported as additional analyses not in the SAP", "Decision rule applied as pre-specified",
             "Harmonized covariate list from the eICU structure (no outcome); model frozen and hashed before any eICU prediction")),
  data.table(id = paste0("P", 1:9), timing = "After unblinding",
    sap = c("SAP 6.2 (eGFR modifier), 6.3 (pooled analysis), 6.4 (AKI or death by day 7), S1 (per-protocol), S3 (hospitals with microbiology), E-values",
            "S1: per-protocol as in MIMIC v4.1", "6.3: pooled average effect with a database indicator and hospital clustering",
            "Generic machine-learning inference (GenericML package)", "SAP registered on OSF before the eICU outcomes were extracted",
            "Sensitivity: IPCW for ICU discharge", "Missing data: rules of MIMIC-IV (no sensitivity analysis without lactate)", "6.3: pooled analysis with MIMIC-IV population B and with MIMIC-IV patients in the ICU at T0", "Not in the SAP"),
    done = c("Omitted from Phases 4-6 by error and run on 2026-11-28 with the pre-specified methods, after the primary results were known; S3 estimated only with at least 20 meropenem initiators in at least 2 hospitals (rule fixed at that time)",
             "Deviations defined from order start and stop offsets (no administration records); IPTW from the cross-fitted SuperLearner propensity score of the primary analysis; hospital-cluster bootstrap",
             "Database indicator entered as the MIMIC-IV hospital indicator; MIMIC-IV patients treated as independent clusters (single centre)",
             "Package refuses propensity scores above 0.95 (designed for randomized trials): doubly robust-score version implemented (additional analysis)",
             "Not done: SAP v0.1 (2026-11-26) and amendment v0.2 (2026-11-27) were written and committed to the project repository before the eICU outcomes were extracted, and registered on OSF (doi:10.17605/OSF.IO/CE7KV) after the analyses had been performed (provided for transparency; the validation is not pre-registered)",
             "Run as specified; on review (2026-12-08), completeness of follow-up was found to depend on the outcome (every patient with AKI is complete), so the assumption of the analysis is violated; kept for transparency, not counted among the sensitivity analyses supporting the average effect",
             "Added on review (2026-12-08): nuisance models without lactate (missing in more than half of eICU patients); the frozen model is unchanged",
             "On review (2026-12-08), the variant with MIMIC-IV patients in the ICU at T0, whose outcome has the same censored definition as in eICU, is presented first; both variants are reported",
             "Post hoc analyses requested during manuscript writing: power of the external validation rule, transport of the ATE, creatinine testing frequency (reported separately, report posthoc_analyses; no analysis of this report modified)")))

# --- Figure 1 : schéma d'étude -------------------------------------------------
fig1_eicu_schema <- function(flow, kn, t3, hs) {
  K <- function(n) kn[name == n, value]; f <- function(x) format(round(x), big.mark = ",")
  prim <- t3[analysis %like% "^eICU primary"]
  bx <- data.table(
    x = c(1, 1, 1, 3.1, 3.1, 3.1, 3.1, 5.2, 5.2, 5.2),
    y = c(5.2, 3.6, 2.0, 5.2, 3.9, 2.6, 1.3, 5.2, 3.6, 2.0),
    w = c(1.8, 1.8, 1.8, 1.9, 1.9, 1.9, 1.9, 1.8, 1.8, 1.8), h = c(1.1, 1.1, 1.1, 0.95, 0.95, 0.95, 0.95, 1.1, 1.1, 1.1),
    fill = c(rep("#DCE6F2", 3), rep("#F2F2F2", 4), "#F6DADA", "#F6DADA", "#EDEDED"),
    txt = c(sprintf("MIMIC-IV population B\n%s patients (%s meropenem)\nAKI by day 7", f(K("mimic_n")), f(K("mimic_mero"))),
            sprintf("Transportable X-learner\n%s harmonized covariates\n(%s identical, %s approximated)", K("n_harmonized"), K("n_identical"), K("n_approximated")),
            "Frozen model (SHA-256)\n+ baseline-risk model\n+ MIMIC tertile/quintile cuts",
            sprintf("eICU-CRD v2.0: %s hospitals\n%s with data coverage", f(K("n_hospitals_total")), f(K("n_hospitals_eligible"))),
            sprintf("Eligible first ICU stays\n%s (%s meropenem), %s hospitals", f(K("n_population")), f(K("n_population_mero")), f(K("n_hospitals_population"))),
            sprintf("Primary: hospitals using both drugs\n%s hospitals, %s patients\n(%s with evaluable AKI)", f(prim$n_hospitals), f(K("n_primary_all")), f(prim$n)),
            "Frozen predictions, propensity\nscores, positivity and balance\n(no outcome read)",
            "SAP primary\nDR average effect (clustered)\nHTE validation: Qini + AUTOC rule",
            "SAP secondary and sensitivity\noutcomes, pooled leave-region-out,\nper-protocol, look-back, MI",
            "Additional (not in the SAP)\ngeneric ML, PATH, eGFR curves,\nvancomycin, policy tree, BCF"))
  ar <- data.table(x = c(1, 1, 1.9, 3.1, 3.1, 3.1, 4.05, 4.05, 4.05), xend = c(1, 1, 2.15, 3.1, 3.1, 3.1, 4.3, 4.3, 4.3),
                   y = c(4.65, 3.05, 2.0, 4.725, 3.425, 2.125, 1.3, 1.3, 1.3), yend = c(4.15, 2.55, 1.5, 4.375, 3.075, 1.775, 5.2, 3.6, 2.0))
  ggplot() +
    annotate("rect", xmin = 2.05, xmax = 4.15, ymin = 0.65, ymax = 5.85, fill = NA, colour = "grey50", linetype = 2) +
    annotate("text", x = 3.1, y = 6.05, label = "eICU, blinded to outcomes (Phases 0-3)", size = 3, fontface = "italic") +
    annotate("text", x = 1, y = 6.05, label = "Derivation (MIMIC-IV)", size = 3, fontface = "italic") +
    annotate("text", x = 5.2, y = 6.05, label = "After logged unblinding", size = 3, fontface = "italic") +
    geom_rect(data = bx, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2, fill = fill), colour = "grey30", linewidth = 0.3) +
    geom_text(data = bx, aes(x, y, label = txt), size = 2.55, lineheight = 0.95) +
    geom_segment(data = ar, aes(x = x, xend = xend, y = y, yend = yend), arrow = grid::arrow(length = grid::unit(0.12, "cm")), linewidth = 0.35) +
    scale_fill_identity() + coord_cartesian(xlim = c(0, 6.2), ylim = c(0.6, 6.2), expand = FALSE) + theme_void()
}

# --- Figure 4 : libellé de l'axe du panneau C raccourci -------------------------
fig4_eicu_v2 <- function(path, curves, clan) {
  p <- fig4_eicu(path, curves, clan)
  p[[3]] <- p[[3]] + labs(x = "CLAN, eICU: most minus least affected\nfifth, standard deviations")
  p
}

target_checklist_eicu <- function() {
  t <- target_checklist_v4()
  t[item == "1b", location := "Summary; Methods (data, external validation)"]
  t[item %in% c("5", "7a", "7c", "7d", "7e", "7f"), location := "Table 1 (three columns: target trial, MIMIC-IV, eICU)"]
  t[item == "6h", location := "Methods (SAP and deviations); Table of deviations"]
  t[item == "7b", location := "Table 1; eTable 7 (vancomycin joint strategies)"]
  t[item == "7g.i", location := "Table 1; Figure 2 (positivity and balance)"]
  t[item == "7g.ii", location := "Table 2; eTable 3 (covariate mapping, windows ending at T0)"]
  t[item == "7h.i", location := "Methods (estimation and clustered inference; missing data)"]
  t[item == "7h.ii", location := "eTables 10-11 (sensitivity analyses, per-protocol)"]
  t[item == "8", location := "Figure 1; eTable 2 (hospital coverage and population flow)"]
  t[item == "9", location := "Table 2"]
  t[item == "10", location := "Methods (outcomes and censoring); Table 3 note"]
  t[item == "11", location := "Table 2 (% missing); eTable 3"]
  t[item == "12", location := "Table 3"]
  t[item == "13", location := "Table 3; Figure 3"]
  t[item == "14", location := "Sensitivity analyses; additional analyses; eTables 5-11"]
  t[item == "15", location := "Discussion; Conclusion"]
  t[item == "17", location := "To be completed by the authors (MIMIC-IV and eICU-CRD credentialed access)"]
  t[item == "18", `:=`(location = "SAP v0.1 and amendment v0.2 committed to the repository before the eICU outcomes were extracted; registered on OSF (doi:10.17605/OSF.IO/CE7KV) after the analyses (not pre-registered); Methods and Table 4 (P5)", status = "reported")]
  t[item == "19", location := "Code in the project repository (run_eicu.R, R/eicu); data via PhysioNet"]
  t[]
}

REFS_EICU <- data.table(
  ref = c("pollard2018eicu", "chernozhukov2025genericml", "semenova2021dml", "kent2020path", "athey2021policy", "viechtbauer2010metafor",
          "collins2024tripodai", "kennedy2023drlearner"),
  doi = c("10.1038/sdata.2018.178", "10.3982/ECTA19303", "10.1093/ectj/utaa027", "10.7326/M18-3667", "10.3982/ECTA15732", "10.18637/jss.v036.i03",
          "10.1136/bmj-2023-078378", "10.1214/23-EJS2157"),
  expected_title = c("The eICU Collaborative Research Database, a freely available multi-center database for critical care research",
                     "Fisher-Schultz Lecture: Generic Machine Learning Inference on Heterogeneous Treatment Effects in Randomized Experiments",
                     "Debiased machine learning of conditional average treatment effects and other causal functions",
                     "The Predictive Approaches to Treatment effect Heterogeneity (PATH) Statement", "Policy Learning With Observational Data",
                     "Conducting Meta-Analyses in R with the metafor Package",
                     "TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods",
                     "Towards optimal doubly robust estimation of heterogeneous causal effects"))

#' results_eicu.json : résultats (results_eicu) + métadonnées (hashes, décision, déverrouillage)
write_results_json_eicu <- function(path = file.path(OUT_EICU, "results", "results_eicu.json")) {
  res <- res_e(); ul <- readLines(LOG_E("unblinding_log.txt"))
  out <- list(generated = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), seed = SEED_EICU,
              unblinding = ul[grepl("^UNBLINDING", ul)], decision_rule = DECISION_RULE_EICU,
              decision = res[section == "phase4_decision", details], frozen = fread(OUT(FROZEN_REL("SHA256SUMS.csv"))),
              results = res)
  jsonlite::write_json(out, path, pretty = TRUE, digits = NA, na = "null", auto_unbox = TRUE)
  invisible(path)
}

# --- QA -------------------------------------------------------------------------
#' Recalcule chaque nombre émis dans le texte
qa_inline_eicu <- function(log) {
  if (is.null(log) || nrow(log) == 0) return(data.table(ok = FALSE, n = 0L, n_mismatch = NA_integer_))
  re <- vapply(seq_len(nrow(log)), function(i) { l <- log[i]
    v <- lookup_e(l$source, jsonlite::fromJSON(gsub("\"\"", "\"", l$ref, fixed = TRUE)))[[l$field]]
    if (length(v) != 1) NA_character_ else fmt_v4(v, l$fmt, l$scale) }, character(1))
  data.table(ok = all(!is.na(re) & re == log$emitted), n = nrow(log), n_mismatch = sum(is.na(re) | re != log$emitted))
}

PROTOCOL_NUMBERS_EICU <- union(PROTOCOL_NUMBERS_V4, c("500", "3.92", "80", "100", "200", "300", "1,000", "2014", "2015", "2013", "2023", "8", "9", "11", "13", "16", "28", "26", "27", "0.95", "0.05", "1.0", "2008", "6.1", "6.2", "6.3", "6.4", "6.5", "256", "0.2", "0.1", "000"))
qa_narrative_numbers_eicu <- function(rmd) {
  r <- qa_narrative_numbers_v4(rmd)
  bad <- setdiff(strsplit(r$not_allowed, ", ")[[1]], PROTOCOL_NUMBERS_EICU)
  data.table(ok = length(bad) == 0, n_numbers = r$n_numbers, not_allowed = paste(bad, collapse = ", "))
}

#' Hash : identiques entre création (SHA256SUMS) et chaque utilisation journalisée
qa_hash_eicu <- function() {
  ref <- fread(OUT(FROZEN_REL("SHA256SUMS.csv"))); now <- vapply(OUT(ref$file), sha256_file, character(1))
  used <- grep("^.*USED \\|", readLines(LOG_E("model_freeze.log")), value = TRUE)
  uh <- sub(".*sha256=([0-9a-f]+).*", "\\1", used); uf <- sub(".*USED \\| ([^ ]+) \\|.*", "\\1", used)
  ok_use <- all(uh == ref$sha256[match(uf, ref$file)])
  data.table(check = "Frozen model hashes identical at creation, at every use and now", ok = all(now == ref$sha256) && ok_use && length(used) > 0,
             details = sprintf("%d files; %d logged uses", nrow(ref), length(used)))
}

#' Fenêtres des covariables <= T0 ; ordres annulés exclus (code et dictionnaire)
qa_windows_eicu <- function() {
  map <- fread(TAB_E("covariate_mapping_mimic_eicu.csv"))
  src <- paste(readLines("R/eicu/eicu_01_inventory.R"), collapse = "\n")
  ok_cancel <- grepl("drugordercancelled", src) && grepl("IS DISTINCT FROM 'Yes'|<> 'Yes'|!= 'Yes'", src)
  data.table(check = "All eICU covariate windows end at or before T0; cancelled orders excluded",
             ok = all(map[status %in% c("identical", "approximated"), eicu_window_ends_at_t0]) && ok_cancel,
             details = sprintf("%d harmonized covariates; cancelled-order filter in the order extraction: %s", map[status %in% c("identical", "approximated"), .N], ok_cancel))
}

#' Règle de décision : texte identique à celui du journal de déverrouillage et au SAP ; décision recalculée
qa_decision_eicu <- function() {
  ul <- readLines(LOG_E("unblinding_log.txt")); met <- tab_e("eicu_hte_validation_metrics.csv")
  logged <- sub("^DECISION RULE \\| ", "", grep("^DECISION RULE", ul, value = TRUE))
  sap <- paste(readLines("docs/SAP_external_validation_eICU.md"), collapse = " ")
  dec <- decision_rule_eicu(met); stored <- unique(met$decision)
  data.table(check = "HTE decision rule applied as written before unblinding (logged text; SAP 6.2; recomputed decision)",
             ok = identical(logged, DECISION_RULE_EICU) && grepl("both exclude 0 with a positive estimate", sap) && identical(dec, stored),
             details = dec)
}
