# =============================================================================
# v4_05_tables.R — Table 1 (essai cible vs émulation) et Table 2
#   (caractéristiques de base, fenêtres explicites, SMD bruts et pondérés)
#   (docs/v4_focus_plan.md §6, Phase 1)
# =============================================================================

#' Covariables par fenêtre, à partir du dictionnaire (aucune saisie manuelle)
.covariates_by_window_v4 <- function(spec) {
  kept <- merge(COVARIATES_V4, spec[, .(var, decision)], by = "var", sort = FALSE)[!grepl("^excluded", decision)]
  kept[, short := sub(",.*$| \\(.*$", "", label)]
  kept[group == "culture_site", short := "site of cultures drawn (blood, urine, respiratory, abdominal, skin/soft tissue/bone, other)"]
  kept <- unique(kept[, .(group, short, window)])
  w <- kept[, .(items = paste(unique(short), collapse = "; ")), by = window]
  paste0(w$window, ": ", w$items, collapse = " | ")
}

target_trial_table_v4 <- function(spec) {
  n_cov <- uniqueN(merge(COVARIATES_V4, spec, by = "var")[!grepl("^excluded", decision), group])
  data.table(
    Component = c("Eligibility criteria", "Treatment strategies", "Treatment assignment", "Time zero (T0)", "Follow-up",
                  "Outcomes", "Causal contrast", "Pre-specified confounders", "Statistical analysis", "Identifying assumptions"),
    `Hypothetical target trial` = c(
      "Hospitalized adults (>=18 years) starting empirical anti-pseudomonal beta-lactam therapy, without any anti-pseudomonal beta-lactam in the previous 90 days and without any intravenous antibacterial in the previous 48 h, with a baseline creatinine available, no acute kidney injury (AKI) at randomization, no kidney replacement therapy and no end-stage kidney disease. One episode per patient.",
      "Initiation of intravenous piperacillin-tazobactam (PTZ) versus intravenous meropenem; vancomycin co-administration left to the clinician in both arms.",
      "Random allocation at time zero.",
      "Initiation of the assigned treatment.",
      "From time zero to day 7 for AKI; to hospital discharge for in-hospital mortality.",
      "Primary: AKI by day 7 (KDIGO creatinine criteria). Secondary: stage 2-3 AKI, AKI or death by day 7, in-hospital mortality, persistent AKI >=48 h, change in creatinine and in blood urea nitrogen from baseline to peak by day 7.",
      "Intention-to-treat effect: population-average difference in the 7-day risk of AKI under initiation of PTZ versus meropenem (PTZ minus meropenem).",
      "Not needed (randomization).",
      "Comparison of risks by arm.",
      "None beyond randomization."),
    `Emulation in MIMIC-IV` = c(
      paste0("First documented intravenous administration (eMAR) of PTZ or meropenem, no time limit from hospital arrival (time from arrival is a covariate); no administration of PTZ, meropenem, another carbapenem, cefepime, ceftazidime or aztreonam in the 90 days before T0 (all hospitalizations); no intravenous antibacterial administered in the 48 h before T0; age >=18 years; first eligible episode per patient; baseline creatinine (minimum over the 7 days before T0) available; no AKI at T0 (creatinine at T0 >=1.5 x baseline or +0.3 mg/dL within 48 h); no kidney replacement therapy before T0; no end-stage kidney disease code; AKI by day 7 evaluable. Patients co-initiating cefepime or another carbapenem within 24 h are excluded. Alternative definitions restricted to initiation <=24 h (A) or <=72 h (C) after arrival are sensitivity analyses."),
      "Arm defined by the first study drug administered. Vancomycin co-initiated within 6 h of T0 is part of the strategy, described by arm and not adjusted for (it is post-T0). Subsequent switches and stops are ignored (intention to treat).",
      paste0("Not randomized. Adjustment for ", n_cov, " pre-specified baseline covariates measured at or before T0 through doubly robust causal machine-learning estimators."),
      "Time of the first documented administration (eMAR charttime) of the study drug.",
      "Follow-up starts at T0; creatinine values in (T0; T0 + 7 days]; death from hospital records.",
      "AKI: strict KDIGO creatinine definition; absolute criterion = rise >=0.3 mg/dL against any value in the preceding 48 h (pre-T0 values included, no fallback), relative criterion = >=1.5 x baseline; kidney replacement therapy in (T0; T0 + 7 days] counts as stage 3. Baseline = minimum creatinine over [T0 - 7 days; T0]. Peak = maximum value in (T0; T0 + 7 days].",
      "Doubly robust average treatment effect (DR ATE), absolute risk difference PTZ minus meropenem, in a locked held-out test set (30%, primary) and in the full cohort (secondary).",
      .covariates_by_window_v4(spec),
      "70/30 derivation/test split stratified by treatment and AKI (seed 42). Five individualized-treatment-effect learners compared by 5-fold cross-validation in the derivation set (aggregate rank: 50% adjusted Qini, 25% AUTOC, 25% C-for-benefit); the selected model is fitted on the derivation set and evaluated once in the test set; secondary refit in the full cohort with 5-fold cross-fitting. Missing covariates: median/mode imputation (missingness indicator when 5-50% missing); covariates >50% missing excluded.",
      "Conditional exchangeability given the measured covariates; positivity (assessed with propensity-score distributions, out-of-fold AUC and effective sample sizes; propensity score bounded to [0.01; 0.99]); consistency; no interference. Residual confounding cannot be excluded."))
}

# -----------------------------------------------------------------------
# Table 2
# -----------------------------------------------------------------------
.smd_v4 <- function(x, a, w = NULL) {
  ok <- !is.na(x); x <- x[ok]; a <- a[ok]; w <- if (is.null(w)) rep(1, length(x)) else w[ok]
  sp <- sqrt((stats::var(x[a == 1]) + stats::var(x[a == 0])) / 2)
  if (!is.finite(sp) || sp == 0) return(NA_real_)
  (stats::weighted.mean(x[a == 1], w[a == 1]) - stats::weighted.mean(x[a == 0], w[a == 0])) / sp
}

.fmt_cont_v4 <- function(x, digits = 1) { x <- x[!is.na(x)]
  q <- stats::quantile(x, c(.5, .25, .75), names = FALSE); sprintf("%.*f [%.*f; %.*f]", digits, q[1], digits, q[2], digits, q[3]) }
.fmt_bin_v4 <- function(x) sprintf("%s (%.1f)", format(sum(x == 1, na.rm = TRUE), big.mark = ","), 100 * mean(x == 1, na.rm = TRUE))

#' @param d données de la population (covariables brutes + treatment)
#' @param ps PS hors pli (même ordre que d) ; SMD pondérés IPW (ATE, PS borné) et OW
table2_v4 <- function(d, spec, ps) {
  a <- as.integer(d$treatment == "PTZ")
  ec <- pmin(pmax(ps, PS_CLIP_V4[1]), PS_CLIP_V4[2])
  w_ipw <- ifelse(a == 1, 1 / ec, 1 / (1 - ec)); w_ow <- ifelse(a == 1, 1 - ps, ps)
  sp <- merge(COVARIATES_V4, spec[, .(var, pct_missing, decision)], by = "var", sort = FALSE)
  digits <- c(age = 0, lab_platelets = 0, lab_glucose = 0, lab_bun = 0, egfr_baseline = 0, charlson_score_priorhosp = 0)
  rows <- list()
  add <- function(label, window, x_ptz, x_mero, smd_raw, smd_ipw, smd_ow, note = "")
    rows[[length(rows) + 1]] <<- data.table(Characteristic = label, Window = window, PTZ = x_ptz, Meropenem = x_mero,
                                            `SMD unweighted` = smd_raw, `SMD IPW (ATE)` = smd_ipw, `SMD overlap weights` = smd_ow, Note = note)
  add("Patients, n", "", format(sum(a), big.mark = ","), format(sum(1 - a), big.mark = ","), NA, NA, NA)
  for (i in seq_len(nrow(sp))) {
    r <- sp[i]; x <- d[[r$var]]
    note <- fcase(grepl("^excluded \\(no variation", r$decision), "0 in both arms by design (no IV antibacterial in the 48 h before T0); not in the model",
                  grepl("indicator", r$decision) & !grepl("no indicator", r$decision), sprintf("%.1f%% missing; median imputation + missingness indicator", r$pct_missing),
                  r$pct_missing > 0, sprintf("%.1f%% missing; median imputation", r$pct_missing), default = "")
    if (r$type == "cat") {
      for (lv in sort(unique(as.character(x)))) {
        z <- as.integer(as.character(x) == lv)
        add(paste0(r$label, ": ", lv), r$window, .fmt_bin_v4(z[a == 1]), .fmt_bin_v4(z[a == 0]),
            .smd_v4(z, a), .smd_v4(z, a, w_ipw), .smd_v4(z, a, w_ow), note)
      }
      next
    }
    if (r$type == "cont") {
      disp <- if (r$var == "log_h_arrival_to_T0") expm1(x) else x
      lab <- if (r$var == "log_h_arrival_to_T0") "Time from hospital arrival to T0, hours (SMD on log(1 + h))" else r$label
      dg <- if (r$var %in% names(digits)) digits[[r$var]] else 1
      add(paste0(lab, ", median [IQR]"), r$window, .fmt_cont_v4(disp[a == 1], dg), .fmt_cont_v4(disp[a == 0], dg),
          .smd_v4(x, a), .smd_v4(x, a, w_ipw), .smd_v4(x, a, w_ow), note)
    } else {
      add(paste0(r$label, ", n (%)"), r$window, .fmt_bin_v4(x[a == 1]), .fmt_bin_v4(x[a == 0]),
          .smd_v4(x, a), .smd_v4(x, a, w_ipw), .smd_v4(x, a, w_ow), note)
    }
  }
  # co-traitement postérieur à T0, décrit seulement
  if ("vanco_coinit_0_6h" %in% names(d))
    add("Vancomycin IV co-initiated within 6 h of T0, n (%)", "[T0; T0+6 h] (post-T0)", .fmt_bin_v4(d$vanco_coinit_0_6h[a == 1]),
        .fmt_bin_v4(d$vanco_coinit_0_6h[a == 0]), .smd_v4(d$vanco_coinit_0_6h, a), NA, NA,
        "Part of the treatment strategy (post-T0): described, not adjusted for")
  out <- rbindlist(rows)
  for (s in c("SMD unweighted", "SMD IPW (ATE)", "SMD overlap weights")) set(out, j = s, value = round(out[[s]], 3))
  out
}
