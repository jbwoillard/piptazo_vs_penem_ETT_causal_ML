# =============================================================================
# eicu_11_tables.R — Phase 1 : Table 1 (essai cible, MIMIC-IV, eICU), Table 2
#   (eICU par bras vs MIMIC B et MIMIC réa à T0, SMD entre bases), modèle
#   d'appartenance MIMIC vs eICU (aucun outcome)
# =============================================================================

target_trial_table_eicu <- function(spec, n_hosp) {
  t1 <- target_trial_table_v41(spec)
  eicu <- c(
    `Eligibility criteria` = paste0("eICU-CRD v2.0, ", n_hosp, " hospitals meeting the pre-specified data-coverage rule. First non-cancelled intravenous order (drugstartoffset) of PTZ or meropenem during the ICU stay; ",
                                    "no anti-pseudomonal beta-lactam earlier in the observable hospitalization (all ICU stays aligned on hospital admission); no intravenous antibacterial in the observable 48 h before T0; age >=18 years; ",
                                    "baseline creatinine in [T0 - 7 d; T0]; no AKI at T0 (MIMIC definition); no dialysis before T0; no end-stage kidney disease (past history, diagnoses at or before T0); ",
                                    "no cefepime or other carbapenem co-initiated within 24 h; first eligible ICU stay per patient. Observation before ICU admission is limited (look-back described by arm)."),
    `Treatment strategies` = "As in MIMIC-IV (arm = first study drug ordered); vancomycin co-initiation described, joint strategies as an additional analysis.",
    `Treatment assignment` = "Not randomized; doubly robust estimation with nuisance models fitted in eICU (cross-fitting grouped by hospital).",
    `Time zero (T0)` = "Start time of the first non-cancelled order of the study drug (minutes from ICU admission); orders, not administrations.",
    `Follow-up` = "From T0 to ICU discharge or day 7, whichever first (no laboratory follow-up after ICU discharge); in-hospital death from hospital records.",
    `Outcomes` = "Strict KDIGO creatinine definition as in MIMIC-IV within (T0; min(T0 + 7 d, ICU discharge)]; dialysis (treatment records) counts as stage 3.",
    `Causal contrast` = "Doubly robust average treatment effect in eICU (risk difference, PTZ minus meropenem); external validation of the frozen MIMIC-IV effect model (SAP rule).",
    `Pre-specified confounders` = "Harmonized covariates (identical or approximated definitions, all measured at or before T0) plus eICU-only variables for the nuisance models (hospital size, teaching status, region, unit type and admission source, time from ICU admission to T0).",
    `Statistical analysis` = "Frozen MIMIC-IV X-learner applied without refitting; doubly robust scores in eICU; Qini, AUTOC, C-for-benefit and calibration with hospital-cluster bootstrap; decision rule of the statistical analysis plan.",
    `Identifying assumptions` = "As in MIMIC-IV, plus transportability of the effect model across databases (assessed with a membership model).")
  t1[, `eICU emulation` := eicu[Component]]
  t1[]
}

.smd_db <- function(x, g) { x <- as.numeric(x); ok <- !is.na(x); x <- x[ok]; g <- g[ok]
  sp <- sqrt((stats::var(x[g == 1]) + stats::var(x[g == 0])) / 2); if (!is.finite(sp) || sp == 0) return(NA_real_)
  (mean(x[g == 1]) - mean(x[g == 0])) / sp }

#' Table 2 : covariables harmonisées ; eICU par bras et total, MIMIC B, MIMIC réa
table2_eicu <- function(de, dm, vars) {
  dmi <- dm[icu_at_t0 == 1L]
  fmt <- function(x, type, digits = 1) {
    x <- as.numeric(x)
    if (type == "cont") { q <- stats::quantile(x, c(.5, .25, .75), na.rm = TRUE); sprintf("%.*f [%.*f; %.*f]", digits, q[1], digits, q[2], digits, q[3]) }
    else sprintf("%s (%.1f)", format(sum(x == 1, na.rm = TRUE), big.mark = ","), 100 * mean(x == 1, na.rm = TRUE)) }
  ty <- setNames(COVARIATES_V4$type, COVARIATES_V4$var); lab <- setNames(COVARIATES_V4$label, COVARIATES_V4$var)
  rows <- lapply(vars, function(v) {
    t <- ty[[v]]; xe <- de[[v]]; xm <- dm[[v]]; xi <- dmi[[v]]
    if (v == "log_h_arrival_to_T0") { f <- function(z) expm1(z); xe2 <- f(xe); xm2 <- f(xm); xi2 <- f(xi) } else { xe2 <- xe; xm2 <- xm; xi2 <- xi }
    data.table(Characteristic = if (v == "log_h_arrival_to_T0") "Time from hospital arrival or admission to T0, hours (SMD on log(1 + h))" else lab[[v]],
               `eICU, PTZ` = fmt(xe2[de$treatment == "PTZ"], t), `eICU, meropenem` = fmt(xe2[de$treatment == "meropenem"], t), `eICU, all` = fmt(xe2, t),
               `MIMIC-IV B` = fmt(xm2, t), `MIMIC-IV B, in ICU at T0` = fmt(xi2, t),
               `% missing, eICU` = round(100 * mean(is.na(xe)), 1),
               `SMD PTZ vs meropenem, eICU` = round(.smd_db(xe, as.integer(de$treatment == "PTZ")), 3),
               `SMD eICU vs MIMIC-IV B` = round(.smd_db(c(xe, xm), c(rep(1L, length(xe)), rep(0L, length(xm)))), 3),
               `SMD eICU vs MIMIC-IV ICU` = round(.smd_db(c(xe, xi), c(rep(1L, length(xe)), rep(0L, length(xi)))), 3))
  })
  head <- data.table(Characteristic = "Patients, n", `eICU, PTZ` = format(sum(de$treatment == "PTZ"), big.mark = ","), `eICU, meropenem` = format(sum(de$treatment == "meropenem"), big.mark = ","),
                     `eICU, all` = format(nrow(de), big.mark = ","), `MIMIC-IV B` = format(nrow(dm), big.mark = ","), `MIMIC-IV B, in ICU at T0` = format(nrow(dmi), big.mark = ","))
  head2 <- data.table(Characteristic = "Meropenem initiators, n (%)", `eICU, all` = fmt(as.integer(de$treatment == "meropenem"), "bin"),
                      `MIMIC-IV B` = fmt(as.integer(dm$treatment == "meropenem"), "bin"), `MIMIC-IV B, in ICU at T0` = fmt(as.integer(dmi$treatment == "meropenem"), "bin"))
  rbind(head, head2, rbindlist(rows), fill = TRUE)
}

#' Modèle d'appartenance (eICU = 1, MIMIC B = 0) sur les covariables harmonisées :
#' ridge logistique, AUC hors pli (plis groupés par hôpital pour eICU, aléatoires pour MIMIC)
membership_model_eicu <- function(de, dm, vars, seed = SEED_EICU) {
  x <- rbind(de[, c(vars, "hospitalid"), with = FALSE][, db := 1L], dm[, vars, with = FALSE][, `:=`(hospitalid = -1L, db = 0L)])
  set.seed(seed)
  hf <- data.table(hospitalid = unique(de$hospitalid)); hf[, f := sample(rep(1:5, length.out = .N))]
  x <- merge(x, hf, by = "hospitalid", all.x = TRUE); x[db == 0L, f := sample(rep(1:5, length.out = .N))]
  X <- as.matrix(x[, lapply(.SD, function(z) { z <- as.numeric(z); m <- stats::median(z, na.rm = TRUE); fifelse(is.na(z), m, z) }), .SDcols = vars])
  miss <- as.matrix(x[, lapply(.SD, function(z) as.numeric(is.na(z))), .SDcols = vars]); miss <- miss[, colSums(miss) > 0, drop = FALSE]
  colnames(miss) <- paste0(colnames(miss), "_missing"); X <- cbind(X, miss)
  p <- numeric(nrow(x))
  for (k in 1:5) { tr <- x$f != k
    cv <- glmnet::cv.glmnet(X[tr, ], x$db[tr], family = "binomial", alpha = 0, nfolds = 5)
    p[!tr] <- as.vector(stats::predict(cv, X[!tr, ], s = "lambda.min", type = "response")) }
  auc <- { r <- rank(p); n1 <- sum(x$db == 1); n0 <- sum(x$db == 0); (sum(r[x$db == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
  full <- glmnet::cv.glmnet(X, x$db, family = "binomial", alpha = 0, nfolds = 5)
  co <- as.matrix(stats::coef(full, s = "lambda.min"))[-1, 1]
  sdx <- apply(X, 2, stats::sd)
  list(auc = auc, coef = data.table(term = names(co), std_coef = co * sdx)[order(-abs(std_coef))], p = data.table(db = x$db, p = p))
}
