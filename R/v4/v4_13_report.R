# =============================================================================
# v4_13_report.R — Figure 1 (flux + pipeline), checklist TARGET, références
#   (DOI vérifiés), QA d'acceptation du rapport (docs/v4_focus_plan.md §10)
# =============================================================================

.fmtn <- function(x) format(x, big.mark = ",")
.arms <- function(r) sprintf("PTZ %s, meropenem %s", .fmtn(r$n_ptz), .fmtn(r$n_meropenem))

#' Figure 1 : flux de la population B et pipeline (dérivation/test, sélection,
#' validation), effectifs lus dans les tables de la Phase 0 et le modèle retenu
fig1_flow_pipeline_v4 <- function(flow, e1, selected_label) {
  f <- flow[population == "B"]; s <- function(st) f[step == st]
  der <- e1[population == "B" & set == "derivation set"]; tst <- e1[population == "B" & set == "test set"]
  ex <- function(a, b) .fmtn(s(a)$n - s(b)$n)
  main <- data.table(
    x = 0, y = c(10, 8.2, 6.6, 5.0, 3.4, 1.8),
    txt = c(sprintf("First documented IV administration of PTZ, cefepime or meropenem\n(MIMIC-IV 3.1; one episode per patient; adult; baseline creatinine;\nno RRT; no ESRD)  n = %s", .fmtn(s("unified_cohort")$n)),
            sprintf("PTZ or meropenem at T0  n = %s", .fmtn(s("ptz_or_meropenem")$n)),
            sprintf("No AKI at T0  n = %s", .fmtn(s("no_aki_t0")$n)),
            sprintf("New users: no anti-pseudomonal beta-lactam in 90 days  n = %s", .fmtn(s("new_user_90d")$n)),
            sprintf("No IV antibacterial in the 48 h before T0  n = %s", .fmtn(s("no_iv_abx_48h")$n)),
            sprintf("Population B: AKI by day 7 evaluable  n = %s\n(%s)", .fmtn(s("aki_d7_evaluable")$n), .arms(s("aki_d7_evaluable")))))
  excl <- data.table(x = 6.8, y = c(9.1, 7.4, 5.8, 4.2, 2.6),
    txt = c(sprintf("Cefepime first: %s", ex("unified_cohort", "ptz_or_meropenem")),
            sprintf("AKI at T0: %s", ex("ptz_or_meropenem", "no_aki_t0")),
            sprintf("Prior anti-pseudomonal beta-lactam: %s", ex("no_aki_t0", "new_user_90d")),
            sprintf("IV antibacterial in previous 48 h: %s", ex("new_user_90d", "no_iv_abx_48h")),
            sprintf("AKI by day 7 not evaluable: %s", ex("no_iv_abx_48h", "aki_d7_evaluable"))))
  pipe <- data.table(
    x = c(-3.2, 3.2, -3.2, 3.2, 0), y = c(-0.6, -0.6, -3.0, -3.0, -5.3),
    txt = c(sprintf("Derivation set (70%%)  n = %s\n(%s)", .fmtn(der$n), .arms(der)),
            sprintf("Locked held-out test set (30%%)  n = %s\n(%s)", .fmtn(tst$n), .arms(tst)),
            paste0("Model selection (derivation only, 5-fold CV)\n5 ITE learners ranked by 50% adjusted Qini,\n25% AUTOC, 25% C-for-benefit\nSelected: ", selected_label),
            "Primary analysis (single access)\nSelected model and nuisances fitted on the\nderivation set: DR ATE of AKI by day 7;\nadjusted Qini, AUTOC, C-for-benefit; tertiles",
            "Secondary analyses (full population B, 5-fold cross-fitting)\nDR ATE of the selected model; secondary outcomes; robustness across 10 estimators\nSensitivity (supplement): populations A (<=24 h) and C (<=72 h), per-protocol-like, multiple imputation, complete cases"))
  w_main <- 4.6; w_pipe <- 2.9
  boxes <- rbind(main[, .(x, y, txt, w = w_main, h = fifelse(grepl("\n.*\n", txt), 0.62, fifelse(grepl("\n", txt), 0.48, 0.32)), fill = "white")],
                 excl[, .(x, y, txt, w = 1.9, h = 0.3, fill = "grey95")],
                 pipe[, .(x, y, txt, w = fifelse(x == 0, 6.4, w_pipe), h = fifelse(grepl("\n.*\n.*\n", txt), 0.95, fifelse(grepl("\n.*\n", txt), 0.8, 0.5)), fill = "#FBEDEA")])
  arr <- rbind(data.table(x = 0, xend = 0, y = main$y[-6] - c(0.62, 0.32, 0.32, 0.32, 0.32), yend = main$y[-1] + c(0.32, 0.32, 0.32, 0.32, 0.48)),
               data.table(x = 0, xend = 4.85, y = excl$y, yend = excl$y),
               data.table(x = c(0, 0), xend = c(-3.2, 3.2), y = 1.8 - 0.48, yend = -0.6 + 0.48),
               data.table(x = -3.2, xend = -3.2, y = -0.6 - 0.48, yend = -3.0 + 0.95),
               data.table(x = -0.3, xend = 0.3, y = -3.0, yend = -3.0),
               data.table(x = 3.2, xend = 3.2, y = -0.6 - 0.48, yend = -3.0 + 0.95),
               data.table(x = c(-3.2, 3.2), xend = c(-1.5, 1.5), y = -3.0 - 0.95, yend = -5.3 + 0.95))
  ggplot() +
    geom_segment(data = arr, aes(x = x, xend = xend, y = y, yend = yend), arrow = grid::arrow(length = grid::unit(0.12, "cm"), type = "closed"), linewidth = 0.3) +
    geom_rect(data = boxes, aes(xmin = x - w, xmax = x + w, ymin = y - h, ymax = y + h, fill = fill), colour = "grey30", linewidth = 0.3) +
    geom_text(data = boxes, aes(x = x, y = y, label = txt), size = 2.5, lineheight = 0.95) +
    scale_fill_identity() + coord_cartesian(xlim = c(-6.5, 8.9), ylim = c(-6.4, 10.8), expand = FALSE) + theme_void()
}

target_checklist_v4 <- function() data.table(
  item = c("1a", "1b", "1c", "2", "3", "4", "5", "6a", "6b", "6c", "6d", "6e", "6f", "6g", "6h",
           "7a", "7b", "7c", "7d", "7e", "7f", "7g.i", "7g.ii", "7h.i", "7h.ii",
           "8", "9", "10", "11", "12", "13", "14", "15", "16", "17", "18", "19", "20", "21"),
  topic = c("Identification as a target trial emulation", "Data sources", "Assumptions, methods, findings, conclusions",
            "Background and knowledge gap", "Causal question", "Rationale for emulation", "Data sources and setting",
            "Eligibility criteria", "Treatment strategies", "Assignment procedures", "Start and end of follow-up", "Outcomes",
            "Causal contrasts", "Identifying assumptions", "Analysis plan",
            "Eligibility (emulation)", "Treatment strategies (emulation)", "Assignment (emulation)", "Follow-up (emulation)", "Outcomes (emulation)",
            "Causal contrasts (emulation)", "Identifying assumptions (emulation)", "Variables for the assumptions", "Analysis and missing data",
            "Sensitivity analyses", "Participant flow", "Baseline characteristics", "Follow-up", "Missing data", "Outcome frequency",
            "Effect estimates with precision", "Sensitivity and additional analyses", "Interpretation", "Limitations",
            "Ethics approval", "Protocol registration", "Data and code availability", "Funding", "Conflicts of interest"),
  location = c("Title; Summary", "Summary; Methods (data)", "Summary; Conclusion", "To be written by the authors (manuscript introduction)",
               "Table 1", "Methods (design)", "Methods (data)", rep("Table 1", 8),
               "Table 1; Figure 1", "Table 1 (vancomycin co-initiation part of the strategy)", "Table 1; Methods (covariates)", "Table 1",
               "Table 1; Methods (outcomes)", "Table 1", "Table 1; Positivity and balance (mirror histograms, love plot); eTable 1",
               "Table 1 (windows); Table 2; eTable 2", "Methods (causal machine learning, missing data)", "Supplement (eTables 4-6, eFigure 1)",
               "Figure 1", "Table 2", "Table 1 (follow-up); Methods (outcomes)", "eTable 2", "Table 3", "Table 3; Figure 3", "eTables 4-6; Figure 2",
               "Conclusion", "Limitations", "To be completed by the authors (MIMIC-IV credentialed access)", "To be completed by the authors",
               "Code in the project repository (run_all_v4.R, R/v4); data via PhysioNet", "To be completed by the authors", "To be completed by the authors"),
  status = c("reported", "reported", "reported", "author", rep("reported", 21), rep("reported", 9), "author", "author", "reported", "author", "author"))

REFS_V4 <- data.table(
  ref = c("fromage2026", "hernan2016target", "target2025", "johnson2023mimic", "kdigo2012", "inker2021ckdepi", "li2018overlap",
          "kunzel2019metalearners", "nie2021rlearner", "athey2019grf", "hill2011bart", "hahn2020bcf", "chernozhukov2018dml", "bach2024doubleml",
          "vanderlaan2007superlearner", "gruber2012tmle", "chen2016xgboost", "yadlowsky2024rate", "vanklaveren2018cbenefit",
          "vanbuuren2011mice", "barnard1999df", "vanderweele2017evalue", "friedman2010glmnet"),
  doi = c("10.1007/s11095-026-04239-5", "10.1093/aje/kwv254", "10.1001/jama.2025.13350", "10.1038/s41597-022-01899-x", "10.1038/kisup.2011.32",
          "10.1056/NEJMoa2102953", "10.1080/01621459.2016.1260466", "10.1073/pnas.1804597116", "10.1093/biomet/asaa076", "10.1214/18-AOS1709",
          "10.1198/jcgs.2010.08162", "10.1214/19-BA1195", "10.1111/ectj.12097", "10.18637/jss.v108.i03", "10.2202/1544-6115.1309",
          "10.18637/jss.v051.i13", "10.1145/2939672.2939785", "10.1080/01621459.2024.2393466", "10.1016/j.jclinepi.2017.10.021",
          "10.18637/jss.v045.i03", "10.1093/biomet/86.4.948", "10.7326/M16-2607", "10.18637/jss.v033.i01"),
  expected_title = c("Renal Safety of Antistaphylococcal Penicillins Versus Cefazolin in MSSA Bacteremia: A Causal Machine Learning Target Trial Emulation",
                     "Using Big Data to Emulate a Target Trial When a Randomized Trial Is Not Available",
                     "Transparent Reporting of Observational Studies Emulating a Target Trial",
                     "MIMIC-IV, a freely accessible electronic health record dataset", "Section 2: AKI Definition",
                     "New Creatinine- and Cystatin C-Based Equations to Estimate GFR without Race",
                     "Balancing Covariates via Propensity Score Weighting",
                     "Metalearners for estimating heterogeneous treatment effects using machine learning",
                     "Quasi-oracle estimation of heterogeneous treatment effects", "Generalized random forests",
                     "Bayesian Nonparametric Modeling for Causal Inference",
                     "Bayesian Regression Tree Models for Causal Inference: Regularization, Confounding, and Heterogeneous Effects (with Discussion)",
                     "Double/debiased machine learning for treatment and structural parameters",
                     "DoubleML: An Object-Oriented Implementation of Double Machine Learning in R",
                     "Super Learner", "tmle: An R Package for Targeted Maximum Likelihood Estimation",
                     "XGBoost: A Scalable Tree Boosting System",
                     "Evaluating Treatment Prioritization Rules via Rank-Weighted Average Treatment Effects",
                     "The proposed 'concordance-statistic for benefit' provided a useful metric when modeling heterogeneous treatment effects",
                     "mice: Multivariate Imputation by Chained Equations in R", "Small-sample degrees of freedom with multiple imputation",
                     "Sensitivity Analysis in Observational Research: Introducing the E-Value",
                     "Regularization Paths for Generalized Linear Models via Coordinate Descent"))

.norm_title_v4 <- function(x) { x <- tolower(gsub("<[^>]+>", " ", x)); x <- gsub("[^a-z0-9 ]", " ", x); unique(strsplit(trimws(gsub(" +", " ", x)), " ")[[1]]) }

#' Vérifie chaque DOI (Crossref) et récupère la notice BibTeX (négociation de
#' contenu doi.org) ; titre renvoyé comparé au titre attendu (recouvrement >= 0,8)
verify_and_fetch_refs_v4 <- function(refs = REFS_V4) {
  rows <- list(); bib <- character(0)
  for (i in seq_len(nrow(refs))) {
    Sys.sleep(0.2)
    m <- tryCatch(jsonlite::fromJSON(paste0("https://api.crossref.org/works/", utils::URLencode(refs$doi[i], reserved = TRUE)))$message, error = function(e) NULL)
    title <- if (is.null(m)) NA_character_ else m$title[1]
    ov <- if (is.na(title)) 0 else { te <- .norm_title_v4(refs$expected_title[i]); tr <- .norm_title_v4(title); max(mean(te %in% tr), mean(tr %in% te)) }
    b <- tryCatch({ r <- curl::curl_fetch_memory(paste0("https://doi.org/", refs$doi[i]),
                                                 handle = curl::handle_setheaders(curl::new_handle(followlocation = TRUE), Accept = "application/x-bibtex"))
                    if (r$status_code == 200) rawToChar(r$content) else NA_character_ }, error = function(e) NA_character_)
    # notices Crossref : balises HTML et sauts de ligne dans les titres ; suffixe parasite « : Table 1. »
    if (!is.na(b)) b <- gsub(":[[:space:]]*Table[[:space:][:blank:]\u00a0]1\\.", "", gsub("\\s+", " ", gsub("<[^>]+>", "", b)))
    if (!is.na(b)) bib <- c(bib, sub("^@(\\w+)\\{[^,]*,", paste0("@\\1{", refs$ref[i], ","), trimws(b)))
    rows[[i]] <- data.table(ref = refs$ref[i], doi = refs$doi[i], returned_title = title, overlap = ov,
                            status = if (is.na(title)) "unverified (no response)" else if (ov >= 0.8) "verified" else "unverified (title mismatch)",
                            bibtex = !is.na(b))
  }
  list(table = rbindlist(rows), bib = bib)
}

#' Formatage unique des nombres émis dans le texte (utilisé par le Rmd et la QA)
fmt_v4 <- function(value, fmt, scale = 1) {
  v <- as.numeric(value) * scale
  if (fmt == "count") format(round(v), big.mark = ",", scientific = FALSE, trim = TRUE) else sprintf(fmt, v)
}

#' Nombres dérivés cités dans le texte (une ligne par clé), calculés depuis les tables
key_numbers_v4 <- function() {
  e1 <- fread(TAB_V4("etable1_population_positivity_v4.csv")); e2 <- fread(TAB_V4("etable2_missing_data_v4.csv"))
  t2 <- fread(TAB_V4("table2_baseline_B_v4.csv")); rm <- fread(file.path(OUT_V4, "results", "results_master_v4.csv"))
  ev <- fread(TAB_V4("etable6_evalues_v4.csv")); it <- fread(TAB_V4("hte_interpretation_v4.csv"))
  ppx <- fread(TAB_V4("per_protocol_exclusions_v4.csv"))
  kept <- merge(COVARIATES_V4, e2[, .(var, decision)], by = "var")[!grepl("^excluded", decision)]
  rob <- rm[role %in% c("PRIMARY", "SECONDARY", "ROBUSTNESS")]
  vc <- t2[grepl("^Vancomycin IV co-initiated", Characteristic)]
  pct_of <- function(s) as.numeric(sub("^[0-9]+ \\(([0-9.]+)\\)$", "\\1", s))
  data.table(name = c("n_covariates", "n_covariates_constant", "pct_missing_lactate", "pct_missing_bilirubin",
                     "auc_full", "auc_test", "ess_mero_full", "ess_mero_test", "pct_clipped_full",
                     "max_smd_raw", "max_smd_ipw", "max_smd_ow", "vanco_coinit_pct_ptz", "vanco_coinit_pct_mero",
                     "rob_test_min", "rob_test_max", "rob_full_min", "rob_full_max",
                     "evalue_primary", "evalue_primary_ci", "evalue_secondary", "evalue_secondary_ci",
                     "pct_tau_positive", "pp_excluded_pct", "n_test_access_primary"),
             value = c(uniqueN(kept$group), e2[grepl("no variation", decision), .N], e2[var == "lab_lactate", pct_missing], e2[var == "lab_bilirubin", pct_missing],
                       e1[population == "B" & set == "full cohort", auc_ps], e1[population == "B" & set == "test set", auc_ps],
                       e1[population == "B" & set == "full cohort", ess_ipw_meropenem], e1[population == "B" & set == "test set", ess_ipw_meropenem],
                       e1[population == "B" & set == "full cohort", pct_ps_clipped],
                       max(abs(t2$`SMD unweighted`), na.rm = TRUE), max(abs(t2[!grepl("post-T0", Window), `SMD IPW (ATE)`]), na.rm = TRUE), max(abs(t2$`SMD overlap weights`), na.rm = TRUE),
                       pct_of(vc$PTZ), pct_of(vc$Meropenem),
                       min(rob[set == "test", rd]), max(rob[set == "test", rd]), min(rob[set == "full", rd]), max(rob[set == "full", rd]),
                       ev[1, evalue_point], ev[1, evalue_ci], ev[2, evalue_point], ev[2, evalue_ci],
                       it$pct_tau_positive, 100 * sum(ppx$excluded) / sum(ppx$n),
                       length(grep("PRIMARY|B", readLines(LOG_V4("test_set_access.log")), fixed = TRUE))))
}

# -----------------------------------------------------------------------
# QA d'acceptation
# -----------------------------------------------------------------------
#' Recalcule indépendamment chaque nombre émis par les helpers du Rmd
qa_inline_v4 <- function(log, rm, tab_dir) {
  if (is.null(log) || nrow(log) == 0) return(data.table(ok = FALSE, n = 0L, n_mismatch = NA_integer_))
  re <- vapply(seq_len(nrow(log)), function(i) {
    l <- log[i]
    v <- if (l$source == "results_master") rm[analysis_id == l$ref][[l$field]] else {
      t <- fread(file.path(tab_dir, l$source))
      for (kc in strsplit(strsplit(l$ref, "&", fixed = TRUE)[[1]], "=", fixed = TRUE)) t <- t[as.character(get(kc[1])) == kc[2]]
      t[[l$field]] }
    if (length(v) != 1) return(NA_character_)
    fmt_v4(v, l$fmt, l$scale)
  }, character(1))
  data.table(ok = all(!is.na(re) & re == log$emitted), n = nrow(log), n_mismatch = sum(is.na(re) | re != log$emitted))
}

#' Le texte narratif du Rmd (hors blocs de code et code inline) ne contient
#' aucun nombre de résultat codé en dur : seuls les paramètres de protocole
#' listés sont admis
PROTOCOL_NUMBERS_V4 <- c("0", "1", "2", "3", "4", "5", "6", "7", "10", "12", "14", "15", "18", "20", "24", "25", "30", "32", "42", "48", "50", "70", "72", "90", "95", "365",
                         "0.01", "0.99", "0.3", "1.5", "1.73", "2.0", "3.1", "2021", "2018", "2016", "2017", "2019", "2020", "2024", "2025", "2026", "2007", "2010", "2011", "2012", "1999")
qa_narrative_numbers_v4 <- function(rmd) {
  x <- paste(readLines(rmd, warn = FALSE), collapse = "\n")
  x <- gsub("(?s)```\\{r.*?```", " ", x, perl = TRUE); x <- gsub("`r [^`]*`", " ", x)
  x <- gsub("(?s)^---.*?---", " ", x, perl = TRUE); x <- gsub("\\[@[^]]*\\]|@[A-Za-z0-9]+", " ", x)
  x <- gsub("eTable [0-9]+|eFigure [0-9]+|Table [0-9]+|Figure [0-9]+|Fig\\. [0-9]+|CKD-EPI 2021|MIMIC-IV(-ED)? [0-9.]+|[A-Z]?[0-9]+-fold|T0[+-]?[0-9]*", " ", x)
  nums <- regmatches(x, gregexpr("(?<![A-Za-z0-9_.])[0-9]+(\\.[0-9]+)?(?![A-Za-z0-9_])", x, perl = TRUE))[[1]]
  bad <- setdiff(unique(nums), PROTOCOL_NUMBERS_V4)
  data.table(ok = length(bad) == 0, n_numbers = length(nums), not_allowed = paste(bad, collapse = ", "))
}

#' Rapport principal (hors supplément) imprimé en PDF A4 par Chrome headless ; nombre de pages
page_count_v4 <- function(html_main, pdf_out) {
  # Optionnel : Chrome (CHROME_PATH) et pdfinfo (poppler) ; NA si indisponibles
  chrome <- Sys.getenv("CHROME_PATH", "")
  if (!nzchar(chrome) || !file.exists(chrome) || !nzchar(Sys.which("pdfinfo"))) return(NA_integer_)
  system2(chrome, c("--headless=new", "--disable-gpu", "--no-pdf-header-footer", paste0("--print-to-pdf=", shQuote(normalizePath(pdf_out, mustWork = FALSE))),
                    shQuote(paste0("file://", normalizePath(html_main)))), stdout = FALSE, stderr = FALSE)
  info <- system2("pdfinfo", shQuote(pdf_out), stdout = TRUE)
  as.integer(sub("^Pages:\\s+", "", grep("^Pages:", info, value = TRUE)))
}

#' Texte visible du HTML (hors scripts, styles, code, bibliographie)
html_text_v4 <- function(html) {
  s <- paste(readLines(html, warn = FALSE), collapse = "\n")
  s <- gsub("(?s)<script.*?</script>|<style.*?</style>|<pre.*?</pre>", " ", s, perl = TRUE)
  s <- sub("(?s)<div id=\"refs\".*$", " ", s, perl = TRUE)
  t <- gsub("<[^>]+>", " ", s); gsub("&[a-z#0-9]+;", " ", t)
}

qa_legacy_sections_v4 <- function(html_main) {
  t <- html_text_v4(html_main)
  hits <- regmatches(t, gregexpr("\\b(broad population|three-arm|3-arm|ACORN|negative control|reconciliation|waterfall|cascade)\\b", t, ignore.case = TRUE, perl = TRUE))[[1]]
  data.table(ok = length(hits) == 0, hits = paste(unique(hits), collapse = ", "))
}

qa_english_v4 <- function(html) {
  t <- html_text_v4(html)
  fr <- c("\\bles\\b", "\\bdes\\b", "\\bune\\b", "\\bpour\\b", "\\bavec\\b", "\\bdans\\b", "\\best\\b", "\\bsont\\b", "\\bcohorte\\b", "\\bdonn[ée]es\\b", "\\bmanquants?\\b")
  hits <- unlist(lapply(fr, function(p) regmatches(t, gregexpr(p, t, ignore.case = TRUE, perl = TRUE))[[1]]))
  acc <- setdiff(unique(regmatches(t, gregexpr("[A-Za-z]*[éèêàùçôîâ][A-Za-z]*", t, perl = TRUE))[[1]]), c("Hernán"))
  data.table(ok = length(hits) == 0 && length(acc) == 0, french = paste(unique(hits), collapse = ", "), accented = paste(acc, collapse = ", "))
}
