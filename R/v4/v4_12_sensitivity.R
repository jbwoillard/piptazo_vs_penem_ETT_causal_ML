# =============================================================================
# v4_12_sensitivity.R — Sensibilités (toutes en supplément) : populations A et
#   C (même modèle, découpage hérité de B), per-protocol-like, imputation
#   multiple, cas complets, E-values (docs/v4_focus_plan.md §7, Phase 5)
# =============================================================================

#' Spécification pour des données sans manquant (MI, cas complets) : mêmes
#' covariables retenues, sans indicateur de manquant (il serait constant)
spec_no_missing_v4 <- function(spec) {
  s <- copy(spec); s[!grepl("^excluded", decision), decision := "kept: complete"]; s
}

#' Per-protocol-like : exclut les patients qui (i) reçoivent une autre
#' bêta-lactamine anti-pyocyanique IV dans (T0 ; T0 + 48 h] ou (ii) arrêtent le
#' cycle initial avant 48 h (dernière dose < 48 h, suivie de plus de 24 h sans
#' dose, le patient étant encore hospitalisé et vivant). Même règle de cycle
#' que R/archive_v3/81_ (exposure_patient_v33).
per_protocol_flags_v4 <- function(pop, ab) {
  key <- pop[, .(subject_id, hadm_id, T0, treatment, end_t = fcoalesce(deathtime, dischtime))]
  a <- merge(ab[iv == 1L], key, by = c("subject_id", "hadm_id"))[, h := as.numeric(difftime(t, T0, units = "hours"))][h >= 0]
  own <- a[(treatment == "PTZ" & abx_class == "ptz") | (treatment == "meropenem" & abx_class == "meropenem")][order(hadm_id, h)]
  crs <- own[, { hh <- c(h, Inf); i <- which(diff(hh) > 24)[1]; .(last_dose_h = h[i]) }, by = hadm_id]
  sw <- a[h > 0 & h <= 48 & abx_class %in% c("ptz", "meropenem", "carbapenem_other", "cefepime", "ceftazidime", "aztreonam") &
            !((treatment == "PTZ" & abx_class == "ptz") | (treatment == "meropenem" & abx_class == "meropenem")),
          .(switch_48h = 1L), by = hadm_id]
  p <- merge(key, crs, by = "hadm_id", all.x = TRUE); p <- merge(p, sw, by = "hadm_id", all.x = TRUE)
  p[is.na(switch_48h), switch_48h := 0L]
  p[, follow_h := as.numeric(difftime(end_t, T0, units = "hours"))]
  p[, stop_lt48h := as.integer(!is.na(last_dose_h) & last_dose_h < 48 & (is.na(follow_h) | follow_h > last_dose_h + 24))]
  p[, deviation := as.integer(switch_48h == 1L | stop_lt48h == 1L)]
  p[, .(hadm_id, switch_48h, stop_lt48h, deviation)]
}

#' Imputation multiple (mice, pmm) des covariables retenues ; prédicteurs =
#' covariables + traitement + outcome primaire. Renvoie m jeux complétés.
impute_v4 <- function(d, spec, m = 20, maxit = 20, seed = SEED_V4) {
  vars <- spec[!grepl("^excluded", decision), var]
  df <- as.data.frame(d[, c(vars, "treatment", "aki_d7_v31"), with = FALSE])
  for (v in names(df)) if (is.character(df[[v]])) df[[v]] <- factor(df[[v]])
  meth <- mice::make.method(df); meth[meth != ""] <- "pmm"
  mids <- mice::mice(df, m = m, maxit = maxit, method = meth, seed = seed, printFlag = FALSE)
  imp_vars <- names(meth)[meth != ""]
  list(imp = lapply(seq_len(m), function(i) { ci <- mice::complete(mids, i); x <- copy(d)
         for (v in imp_vars) set(x, j = v, value = if (is.factor(ci[[v]])) as.character(ci[[v]]) else ci[[v]]); setkey(x, hadm_id); x }),
       imputed_vars = imp_vars, logged_events = mids$loggedEvents)
}

#' Règles de Rubin, ddl de Barnard & Rubin (1999)
rubin_v4 <- function(q, u, n_com) {
  m <- length(q); qbar <- mean(q); ubar <- mean(u); b <- stats::var(q)
  tt <- ubar + (1 + 1 / m) * b; lam <- (1 + 1 / m) * b / tt
  df_old <- (m - 1) / max(lam, 1e-12)^2; df_obs <- (n_com + 1) / (n_com + 3) * n_com * (1 - lam)
  df <- 1 / (1 / df_old + 1 / df_obs); tq <- stats::qt(0.975, df)
  c(est = qbar, se = sqrt(tt), lo = qbar - tq * sqrt(tt), hi = qbar + tq * sqrt(tt), fmi = lam, df = df)
}

#' E-value (VanderWeele & Ding 2017) sur l'échelle du risque relatif DR
evalue_row_v4 <- function(r, label) {
  ev <- EValue::evalues.RR(est = r$rr, lo = r$rr_lo, hi = r$rr_hi)
  data.table(analysis = label, rr = r$rr, rr_lo = r$rr_lo, rr_hi = r$rr_hi,
             evalue_point = unname(ev["E-values", "point"]),
             evalue_ci = unname(if (r$rr >= 1) ev["E-values", "lower"] else ev["E-values", "upper"]))
}

fig_ps_mirror_pops_v4 <- function(psd) {
  psd <- copy(psd)[, pop := factor(population, levels = c("B", "C", "A"),
                                   labels = c("B (primary): no time limit", "C: initiation <=72 h", "A: initiation <=24 h"))]
  psd[, set := factor(set, levels = c("full cohort", "test set"), labels = c("Full cohort (out-of-fold PS)", "Test set (PS fitted on derivation)"))]
  br <- seq(0, 1, by = 0.02)
  h <- psd[, { hh <- graphics::hist(ps, breaks = br, plot = FALSE); .(mid = hh$mids, count = hh$counts) }, by = .(pop, set, treatment)]
  h[, y := fifelse(treatment == "PTZ", count, -count)]
  ggplot(h, aes(mid, y, fill = treatment)) + geom_col(width = 0.02, colour = NA) + geom_hline(yintercept = 0, linewidth = 0.3) +
    facet_grid(pop ~ set, scales = "free_y") +
    scale_fill_manual(values = c(PTZ = COL_PTZ_V4, meropenem = COL_MERO_V4), labels = c(PTZ = "Piperacillin-tazobactam", meropenem = "Meropenem"), name = NULL) +
    scale_y_continuous(labels = abs) + labs(x = "Propensity score (probability of receiving piperacillin-tazobactam)", y = "Patients") + theme_v4(8)
}

EFIG1_LEGEND_V4 <- "Sensitivity to the definition of the eligible population; A and C are subsets of B restricted by time from arrival to treatment initiation."
