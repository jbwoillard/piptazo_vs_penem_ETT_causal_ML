# =============================================================================
# run_posthoc.R — Analyses post hoc (hors SAP) demandées pendant la rédaction
#   Aucune analyse existante n'est modifiée.
# =============================================================================
# Usage : PH_STEP=<étape> Rscript run_posthoc.R
#   hash_before | check16 | pilot | plasmode | transport | creatinine | report | hash_after
# Les étapes lisant des outcomes eICU exigent EICU_UNLOCK=1 (déverrouillage déjà journalisé).
options(warn = 1, scipen = 10)
STEP <- Sys.getenv("PH_STEP", "hash_before")
Sys.setenv(V4_OUT = "output_v4.1")   # fonctions v4 / v4.1 / eICU sourcées telles quelles ; leurs sorties ne sont pas écrites
for (f in sort(list.files("R/v4", pattern = "^v4_.*\\.R$", full.names = TRUE))) source(f)
for (f in sort(list.files("R/v4.1", pattern = "^v41_.*\\.R$", full.names = TRUE))) source(f)
for (f in sort(list.files("R/eicu", pattern = "^eicu_.*\\.R$", full.names = TRUE))) source(f)
for (f in sort(list.files("R/posthoc", pattern = "^ph_.*\\.R$", full.names = TRUE))) source(f)
WORKERS <- as.integer(Sys.getenv("PH_WORKERS", "10"))
R_RATE <- as.integer(Sys.getenv("PH_R", "1000"))      # réplicats bootstrap RATE (analyse principale : EICU_B = 1000)
N_REPS <- as.integer(Sys.getenv("PH_REPS", "500"))

if (STEP == "hash_before") {
  hs <- hash_snapshot_ph(); fwrite(hs, LOG_PH("hashes_before.csv"))
  log_ph("hash_before: ", nrow(hs), " files hashed")
}

if (STEP %in% c("check16", "pilot", "plasmode")) {
  stopifnot(EICU_UNLOCKED())
  D <- plasmode_data_ph()
  sl <- mimic_slope_ph(); log_ph("scenario 2 slope: ", sprintf("%.6f", sl$value), " | source: ", sl$source)
  truth <- plasmode_truth_ph(D, sl$value)
}

if (STEP == "check16") {
  # Contrôle 1.6 : outcomes observés, graines et RNG de l'analyse principale (run_eicu.R Phase 4 : plis SEED_EICU, RATE SEED_EICU + 200)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  t0 <- Sys.time()
  p <- validation_pipeline_ph(D, D$y, SEED_EICU, SEED_EICU + 200L, R_RATE, cores = 5L)
  cal_full <- calibration_eicu(p$sc$gamma, D$tau, D$cl, 200, SEED_EICU + 300)$slope
  ref_m <- fread(TAB_E("eicu_hte_validation_metrics.csv")); ref_c <- fread(TAB_E("eicu_calibration_slope.csv"))
  cmp <- rbind(
    data.table(quantity = "DR scores (max abs difference vs saved primary scores)", reproduced = max(abs(p$sc$gamma - D$gamma)), reference = 0),
    data.table(quantity = paste(p$metrics$metric, "estimate"), reproduced = p$metrics$estimate, reference = ref_m$estimate[match(p$metrics$metric, ref_m$metric)]),
    data.table(quantity = paste(p$metrics$metric, "lower"), reproduced = p$metrics$lo, reference = ref_m$lo[match(p$metrics$metric, ref_m$metric)]),
    data.table(quantity = paste(p$metrics$metric, "upper"), reproduced = p$metrics$hi, reference = ref_m$hi[match(p$metrics$metric, ref_m$metric)]),
    data.table(quantity = paste("calibration", p$slope$term, c("estimate")), reproduced = p$slope$estimate, reference = ref_c$estimate),
    data.table(quantity = paste("calibration", p$slope$term, "lower"), reproduced = p$slope$lo, reference = ref_c$lo),
    data.table(quantity = "calibration_slope_ph() vs calibration_eicu() slope (max abs difference)", reproduced = max(abs(unlist(cal_full[, .(estimate, se, lo, hi)]) - unlist(p$slope[, .(estimate, se, lo, hi)]))), reference = 0))
  cmp[, abs_diff := abs(reproduced - reference)][, identical := abs_diff < 1e-10]
  dec_ref <- unique(ref_m$decision)
  cmp <- rbind(cmp, data.table(quantity = sprintf("decision (reproduced: %s; reference: %s)", p$decision, dec_ref), reproduced = NA, reference = NA, abs_diff = NA, identical = p$decision == dec_ref))
  fwrite(cmp, file.path(OUT_PH, "posthoc_check16_reproduction.csv")); print(cmp)
  log_ph(sprintf("check 1.6: %s (%.1f min)", if (all(cmp$identical)) "PASS, exact reproduction" else "FAIL", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (!all(cmp$identical)) stop("[posthoc] check 1.6 failed: the wrapped pipeline does not reproduce the primary analysis")
}

if (STEP %in% c("pilot", "plasmode")) {
  if (!file.exists(file.path(OUT_PH, "posthoc_check16_reproduction.csv")) || !all(fread(file.path(OUT_PH, "posthoc_check16_reproduction.csv"))$identical))
    stop("[posthoc] run and pass check16 first")
  reps <- if (STEP == "pilot") 1:5 else seq_len(N_REPS)
  t0 <- Sys.time()
  res <- run_plasmode_ph(D, truth, reps, R_RATE, WORKERS)
  el <- as.numeric(difftime(Sys.time(), t0, units = "hours"))
  log_ph(sprintf("%s: %d replicates (%d valid), wall time %.2f h, mean %.1f min per replicate (one core each), %d workers",
                 STEP, nrow(res), sum(res$ok), el, mean(res$minutes, na.rm = TRUE), WORKERS))
  print(res[, .(n = .N, ok = sum(ok), minutes = mean(minutes), replicated = sum(decision == "replicated", na.rm = TRUE)), by = scenario])
  if (STEP == "plasmode") {
    oracle <- lapply(1:3, function(s) oracle_ph(truth[[s]]$tau_real, D$tau, D$cl))
    t1 <- table1_plasmode_ph(res, truth, oracle, R_RATE)
    fwrite(t1, file.path(OUT_PH, "posthoc_table1_plasmode_power.csv")); print(t1)
    obs <- fread(TAB_E("eicu_hte_validation_metrics.csv"))[metric == "autoc", estimate]
    agg <- res[, .(scenario, rep, ok, events, ate_dr, qini, qini_lo, qini_hi, autoc, autoc_lo, autoc_hi, slope, slope_lo, slope_hi, decision, minutes)]
    saveRDS(list(reps = agg, oracle = oracle, observed_autoc = obs, slope_source = sl, n = D$n, n_hosp = D$n_hosp,
                 truth = lapply(truth, function(t) t[c("pct_trunc", "pct_trunc_low", "pct_trunc_high")])), CACHE_PH("plasmode_summary.rds"))
    p <- fig_autoc_ph(res, oracle, obs)
    ggplot2::ggsave(FIG_PH("posthoc_fig1_autoc_by_scenario.png"), p, width = 24, height = 9, units = "cm", dpi = 300)
    ggplot2::ggsave(FIG_PH("posthoc_fig1_autoc_by_scenario.pdf"), p, width = 24, height = 9, units = "cm")
  }
  if (STEP == "pilot") {
    est <- data.table(per_rep_min = mean(res$minutes), workers = WORKERS, total_reps = 3 * N_REPS)
    est[, est_hours := per_rep_min * total_reps / workers / 60]
    fwrite(est, LOG_PH("pilot_time_estimate.csv")); print(est)
  }
}

if (STEP == "transport") {
  stopifnot(EICU_UNLOCKED())
  m_tr <- load_frozen_ph("xlearner_transport")
  master <- readRDS(MASTER_V32_PATH); setkey(master, hadm_id)
  dM <- merge(readRDS(DERIN_V4("covariates_B_v4.rds")), master[, .(hadm_id, aki_d7_v31)], by = "hadm_id"); setkey(dM, hadm_id)
  mic <- mimic_icu_censored_outcome(dM, master, readRDS(CREAT_PATH), readRDS(DERIN_V4("transfers_v4.rds")))
  dMi <- merge(dM, mic, by = "hadm_id")[!is.na(aki_icu7)]
  sc <- readRDS(DAT_E("eicu_primary_scores.rds")); de <- readRDS(DAT_E("covariates_eicu.rds")); setkey(de, patientunitstayid); dE <- de[J(sc$patientunitstayid)]
  XB <- x27_ph(m_tr, dM); XI <- x27_ph(m_tr, dMi); XE <- x27_ph(m_tr, dE)
  aB <- as.integer(dM$treatment == "PTZ"); yB <- as.numeric(dM$aki_d7_v31); aI <- as.integer(dMi$treatment == "PTZ"); yI <- as.numeric(dMi$aki_icu7)
  aE <- as.integer(dE$treatment == "PTZ"); yE <- sc$y
  log_ph(sprintf("transport data: MIMIC B n=%d, MIMIC ICU n=%d, eICU n=%d; %d columns (%s)", nrow(XB), nrow(XI), nrow(XE), ncol(XB), paste(colnames(XB), collapse = ", ")))
  stopifnot(nrow(XB) == length(yB), nrow(XI) == length(yI), nrow(XE) == length(yE), ncol(XB) == 27L, ncol(XI) == 27L, ncol(XE) == 27L)

  # lignes de référence
  t3 <- fread(TAB_E("table3_eicu_outcomes_ate.csv"))
  ex <- function(lab, row, cov) t3[analysis == lab, .(row = row, analysis = paste0(row, " ", lab, " [existing result, ", cov, "]"), n, ate = rd, lo = rd_lo, hi = rd_hi, boot_lo = rd_boot_lo, boot_hi = rd_boot_hi)]
  ref <- rbind(
    ex("MIMIC-IV population B, AKI by day 7 (v4 secondary analysis)", "(a)", "full specification, 30 covariates"),
    cbind(row = "(b)", reference_ate_ph(XB, aB, yB, dM$hadm_id, "(b) MIMIC-IV population B, not transported, 27 harmonized columns", 1000L, SEED_PH_TRANSPORT + 1)[
      , .(analysis, n, ate = rd, lo = rd_lo, hi = rd_hi, boot_lo = rd_boot_lo, boot_hi = rd_boot_hi)]),
    ex("MIMIC-IV, in ICU at T0, AKI censored at ICU discharge", "(c)", "29 covariates"),
    cbind(row = "(c)", reference_ate_ph(XI, aI, yI, dMi$hadm_id, "(c) MIMIC-IV in ICU at T0, outcome censored at ICU discharge, not transported, 27 harmonized columns", 1000L, SEED_PH_TRANSPORT + 2)[
      , .(analysis, n, ate = rd, lo = rd_lo, hi = rd_hi, boot_lo = rd_boot_lo, boot_hi = rd_boot_hi)]),
    ex("eICU primary: hospitals using both drugs", "(d)", "harmonized covariates + eICU-specific variables + hospital indicators"),
    cbind(row = "(d)", reference_ate_ph(XE, aE, yE, dE$hospitalid, "(d) eICU observed, 27 harmonized columns only (no eICU-specific variables, no hospital indicators)", 1000L, SEED_PH_TRANSPORT + 3)[
      , .(analysis, n, ate = rd, lo = rd_lo, hi = rd_hi, boot_lo = rd_boot_lo, boot_hi = rd_boot_hi)]), fill = TRUE)
  stopifnot(nrow(ref) == 6L)
  saveRDS(ref, CACHE_PH("transport_reference.rds")); print(ref[, .(analysis = substr(analysis, 1, 70), n, ate = round(100 * ate, 1), lo = round(100 * lo, 1), hi = round(100 * hi, 1))])

  BT <- as.integer(Sys.getenv("PH_B_TRANSPORT", B_PH_TRANSPORT))
  rB <- transport_source_ph("MIMIC-IV population B (AKI by day 7)", XB, aB, yB, dM$hadm_id, XE, dE$hospitalid, BT, SEED_PH_TRANSPORT + 100, WORKERS)
  rI <- transport_source_ph("MIMIC-IV in ICU at T0 (AKI censored at ICU discharge)", XI, aI, yI, dMi$hadm_id, XE, dE$hospitalid, BT, SEED_PH_TRANSPORT + 200, WORKERS)
  saveRDS(list(B = rB[setdiff(names(rB), "boot")], I = rI[setdiff(names(rI), "boot")], boot = rbind(rB$boot, rI$boot), B_requested = BT), CACHE_PH("transport_results.rds"))
  print(rbind(rB$est, rI$est)[, .(source = substr(source, 1, 30), estimator = substr(estimator, 1, 12), weights, ate = round(100 * ate, 1), lo = round(100 * lo, 1), hi = round(100 * hi, 1),
                                 blo = round(100 * boot_lo, 1), bhi = round(100 * boot_hi, 1))])
  print(rbind(rB$diag, rI$diag))
}

if (STEP == "creatinine") {
  stopifnot(EICU_UNLOCKED())
  tm <- creat_table_ph(creat_counts_mimic_ph()); te <- creat_table_ph(creat_counts_eicu_ph())
  tab <- rbind(tm, te)
  cnt <- rbind(cbind(database = "MIMIC-IV population B", attr(tm, "counts")), cbind(database = "eICU primary population", attr(te, "counts")))
  fwrite(tab, file.path(OUT_PH, "posthoc_table3_creatinine_frequency.csv")); saveRDS(cnt, CACHE_PH("creatinine_counts.rds"))
  print(tab, nrows = 50); print(cnt)
  log_ph("creatinine table written (", nrow(tab), " rows)")
}

if (STEP == "eicu_table4") {
  # une ligne P9 dans la Table 4 du rapport eICU (deviations_eicu), re-rendu, journal de comparaison des chiffres
  before <- CACHE_PH("inline_log_eicu_before.csv")
  if (!file.exists(before)) file.copy(LOG_E("inline_log_eicu.csv"), before)
  rmarkdown::render("report/eicu_external_validation_HTE.Rmd", output_dir = OUT("reports"), knit_root_dir = getwd(), quiet = TRUE,
                    params = list(main_only = FALSE, log_path = LOG_E("inline_log_eicu.csv")), envir = new.env())
  k <- c("source", "ref", "field", "fmt", "scale")
  a <- unique(fread(before)[, c(k, "emitted"), with = FALSE]); b <- unique(fread(LOG_E("inline_log_eicu.csv"))[, c(k, "emitted"), with = FALSE])
  m <- merge(a, b, by = k, all = TRUE, suffixes = c("_before", "_after"))
  m[, status := fcase(is.na(emitted_after), "removed from the text", is.na(emitted_before), "new in the text", emitted_before == emitted_after, "identical", default = "CHANGED")]
  fwrite(m, file.path(OUT_PH, "posthoc_eicu_report_number_comparison.csv")); print(m[, .N, by = status])
  log_ph("eICU report re-rendered with deviation P9; numbers: ", paste(m[, .N, by = status][, paste(status, N)], collapse = "; "))
}

if (STEP == "report") {
  ref <- readRDS(CACHE_PH("transport_reference.rds")); TR <- readRDS(CACHE_PH("transport_results.rds"))
  t2 <- table2_transport_ph(ref, TR); fwrite(t2, file.path(OUT_PH, "posthoc_table2_transport.csv"))
  writeLines(reading_transport_ph(t2, TR$B$diag, TR$I$diag), CACHE_PH("transport_reading.txt"))
  fwrite(rbind(TR$B$diag, TR$I$diag), file.path(OUT_PH, "posthoc_transport_diagnostics.csv"))
  fwrite(rbind(TR$B$wq, TR$I$wq), file.path(OUT_PH, "posthoc_transport_weights_quantiles.csv"))
  fwrite(rbind(TR$B$smd, TR$I$smd), file.path(OUT_PH, "posthoc_transport_smd.csv"))
  p2 <- fig_transport_ph(rbind(TR$B$hist, TR$I$hist), rbind(TR$B$whist, TR$I$whist), rbind(TR$B$diag, TR$I$diag))
  ggplot2::ggsave(FIG_PH("posthoc_fig2_transport_overlap_weights.png"), p2, width = 28, height = 14, units = "cm", dpi = 300)
  ggplot2::ggsave(FIG_PH("posthoc_fig2_transport_overlap_weights.pdf"), p2, width = 28, height = 14, units = "cm")

  PS <- readRDS(CACHE_PH("plasmode_summary.rds")); t1 <- fread(file.path(OUT_PH, "posthoc_table1_plasmode_power.csv"))
  writeLines(sprintf(paste("Under the null (scenario 3) the rule declared replication in %.1f%% of replicates (95%% Monte Carlo CI %.1f to %.1f), its actual type I error.",
                           "If the true effects were the frozen-model predictions (scenario 1), replication would have been declared in %.1f%% (%.1f to %.1f) of replicates, and %.1f%% (%.1f to %.1f) if they were amplified by the MIMIC-IV calibration slope (scenario 2).",
                           "The power refers to heterogeneity of the size predicted by the frozen model in this eICU population and design; it does not cover smaller or differently ranked heterogeneity."),
                     t1$pct_replicated[3], t1$pct_replicated_lo[3], t1$pct_replicated_hi[3], t1$pct_replicated[1], t1$pct_replicated_lo[1], t1$pct_replicated_hi[1],
                     t1$pct_replicated[2], t1$pct_replicated_lo[2], t1$pct_replicated_hi[2]), CACHE_PH("plasmode_reading.txt"))
  t3 <- fread(file.path(OUT_PH, "posthoc_table3_creatinine_frequency.csv")); cnt <- readRDS(CACHE_PH("creatinine_counts.rds"))
  g3 <- function(db, ind) t3[database == db & indicator == ind]
  rr <- function(db) { x <- g3(db, "Creatinine measurements per day of follow-up"); w <- g3(db, "IPW-weighted: creatinine measurements per day")
    sprintf("%s: median %s vs %s measurements per day of follow-up (PTZ vs meropenem; IPW-weighted means %s vs %s)", db, sub(" .*", "", x$PTZ), sub(" .*", "", x$meropenem), w$PTZ, w$meropenem) }
  writeLines(paste0(rr("MIMIC-IV population B"), "; ", rr("eICU primary population"),
                    ". These descriptive differences do not by themselves establish or exclude detection bias; the risk of AKI also depends on the timing of the measurements and on the baseline creatinine."),
             CACHE_PH("creatinine_reading.txt"))

  # --- QA
  hb <- fread(LOG_PH("hashes_before.csv")); ha <- hash_snapshot_ph(); fwrite(ha, LOG_PH("hashes_after.csv"))
  hm <- merge(hb, ha, by = "file", all = TRUE, suffixes = c("_before", "_after"))
  ch <- fread(file.path(OUT_PH, "posthoc_check16_reproduction.csv"))
  ids <- c("patientunitstayid", "hadm_id", "subject_id", "uniquepid", "id")
  nB <- TR$B$diag$n_source; nI <- TR$I$diag$n_source; nE <- TR$B$diag$n_target
  nset <- as.integer(c(nB, nI, nE, nB + nE, nI + nE))   # tailles des populations : un objet de cette longueur serait individuel
  scan_obj <- function(x) { if (is.data.frame(x)) return(any(names(x) %in% ids) || nrow(x) %in% nset)
    if (is.list(x)) return(any(vapply(x, scan_obj, logical(1)))); is.atomic(x) && length(x) %in% nset }
  fl <- list.files(OUT_PH, recursive = TRUE, full.names = TRUE)
  bad_ind <- c(Filter(function(f) scan_obj(fread(f)), grep("[.]csv$", fl[!grepl("/logs/", fl)], value = TRUE)),
               Filter(function(f) scan_obj(readRDS(f)), grep("[.]rds$", fl, value = TRUE)))
  hist_all <- rbind(TR$B$hist, TR$I$hist, TR$B$whist, TR$I$whist, fill = TRUE)
  small <- c(any(hist_all$count %between% c(1, SMALL_CELL_PH - 1), na.rm = TRUE), any(cnt$n < SMALL_CELL_PH), any(unlist(cnt[, .(n_none, n_any48)]) %between% c(1, SMALL_CELL_PH - 1) & !any(grepl("fewer than 10|< 10", c(t3$PTZ, t3$meropenem)))))
  rmd <- readLines("report/posthoc_analyses.Rmd"); caps <- regmatches(rmd, regexpr("\"(Table|Figure) [0-9][a-d]?\\.[^\"]*\"", rmd)); caps <- caps[nchar(caps) > 0]
  dec_unchanged <- length(suppressWarnings(system2("git", c("diff", "HEAD", "--", "R/eicu/eicu_41_analysis.R"), stdout = TRUE, stderr = FALSE))) == 0
  cmpE <- if (file.exists(file.path(OUT_PH, "posthoc_eicu_report_number_comparison.csv"))) fread(file.path(OUT_PH, "posthoc_eicu_report_number_comparison.csv")) else NULL
  qa <- rbind(
    data.table(check = "Existing analyses and frozen model unchanged (SHA-256 before = after)", ok = all(hm$sha256_before == hm$sha256_after, na.rm = FALSE) && !anyNA(hm$sha256_before) && !anyNA(hm$sha256_after),
               details = sprintf("%d files; %d differ", nrow(hm), sum(hm$sha256_before != hm$sha256_after | is.na(hm$sha256_before) | is.na(hm$sha256_after)))),
    data.table(check = "Frozen model never refitted (no fitting call in R/posthoc)", ok = !any(grepl("fit_xlearner_transport\\(|fit_baseline_risk\\(", unlist(lapply(list.files("R/posthoc", full.names = TRUE), readLines)))), details = "read via load_frozen_ph(), hash verified"),
    data.table(check = "Check 1.6: wrapped pipeline reproduces the observed Qini, AUTOC, calibration slope and decision exactly", ok = all(ch$identical), details = sprintf("max abs difference %.1e", max(ch$abs_diff, na.rm = TRUE))),
    data.table(check = "Decision function = decision_rule_eicu() of the main analysis, unchanged since the commit", ok = dec_unchanged, details = "R/eicu/eicu_41_analysis.R; three categories as coded"),
    data.table(check = "Scenario 3 (null): type I error of the rule not above 5%", ok = t1$pct_replicated[3] <= 5,
               details = sprintf("%.1f%% replicated (95%% MC CI %.1f to %.1f), %d replicates", t1$pct_replicated[3], t1$pct_replicated_lo[3], t1$pct_replicated_hi[3], t1$n_valid_replicates[3])),
    data.table(check = "All plasmode replicates valid", ok = all(t1$n_failed_replicates == 0), details = paste(t1$n_valid_replicates, collapse = " / ")),
    data.table(check = "Transport: ESS and weight distribution reported for each source", ok = all(is.finite(c(TR$B$diag$ess_truncated, TR$I$diag$ess_truncated))) && nrow(rbind(TR$B$wq, TR$I$wq)) == 4L,
               details = sprintf("ESS (P99-truncated) %.0f of %d and %.0f of %d", TR$B$diag$ess_truncated, TR$B$diag$n_source, TR$I$diag$ess_truncated, TR$I$diag$n_source)),
    data.table(check = "Transport: influence-function and bootstrap CIs reported", ok = !anyNA(t2[row == "transported", .(lo, hi, boot_lo, boot_hi)]), details = sprintf("%d bootstrap replicates requested; percentile CI flagged unstable in %d estimate(s) with replicates outside [-1; 1]", TR$B_requested, sum(t2$n_boot_impossible > 0L, na.rm = TRUE))),
    data.table(check = "No individual data in output_posthoc (no identifier column, no patient-length object)", ok = length(bad_ind) == 0, details = paste(basename(bad_ind), collapse = ", ")),
    data.table(check = "No cell with fewer than 10 patients displayed", ok = !any(small), details = "histogram bins 1-9 masked; counts checked"),
    data.table(check = "Every table and figure labelled post hoc, not in the SAP", ok = all(grepl("post hoc, not in the SAP", caps, fixed = TRUE)), details = sprintf("%d captions", length(caps))),
    data.table(check = "eICU report: deviation P9 added, 0 number changed", ok = !is.null(cmpE) && !any(cmpE$status == "CHANGED") && !any(cmpE$status == "removed from the text"),
               details = if (is.null(cmpE)) "not run" else paste(cmpE[, .N, by = status][, paste(status, N)], collapse = "; ")))
  qa <- qa_status(qa); fwrite(qa, file.path(OUT_PH, "posthoc_qa.csv")); print(qa)
  rmarkdown::render("report/posthoc_analyses.Rmd", output_file = "posthoc_analyses.html", output_dir = OUT_PH, knit_root_dir = getwd(), quiet = TRUE, envir = new.env())
  log_ph("report rendered: ", file.path(OUT_PH, "posthoc_analyses.html"), "; QA ", sum(qa$status == "PASS"), "/", nrow(qa))
}
