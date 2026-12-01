# =============================================================================
# eicu_60_sap_completion.R — Phase 6b : analyses du SAP omises en Phases 4-6,
#   réalisées après le déverrouillage et signalées comme telles dans le rapport
#   (SAP 6.2 modificateur eGFR, 6.3 base poolée, 6.4 AKI ou décès J7, S1
#   per-protocol, S3 hôpitaux avec microbiologie, E-values)
# =============================================================================

#' Outcome secondaire du SAP 6.4 : AKI ou décès à J7 (AKI dans la fenêtre de réa
#' ; décès hospitalier dans les 7 jours). Fichier séparé de outcomes_locked.rds.
outcome_aki_or_death_eicu <- function(de, oc) {
  stopifnot(EICU_UNLOCKED())
  p <- eicu_query("SELECT patientunitstayid, hospitaldischargeoffset, hospitaldischargestatus FROM {patient}")
  x <- merge(merge(de[, .(patientunitstayid, t0)], p, by = "patientunitstayid"), oc[, .(patientunitstayid, aki_icu7)], by = "patientunitstayid")
  x[, death_d7 := as.integer(hospitaldischargestatus %in% "Expired" & hospitaldischargeoffset <= t0 + 7 * 1440)]
  x[, aki_or_death_d7 := fifelse(death_d7 == 1L, 1L, aki_icu7)]
  x[, .(patientunitstayid, death_d7, aki_or_death_d7)]
}

#' Projection linéaire des scores DR sur un modificateur (SE robustes aux grappes)
blp_modifier_eicu <- function(gamma, x, cl, label, per = 1) {
  ok <- !is.na(x); f <- stats::lm(gamma[ok] ~ I(x[ok] / per))
  ct <- lmtest::coeftest(f, vcov. = sandwich::vcovCL(f, cluster = cl[ok]))
  data.table(modifier = label, term = c("intercept", "slope"), estimate = ct[, 1], se = ct[, 2], lo = ct[, 1] - 1.96 * ct[, 2], hi = ct[, 1] + 1.96 * ct[, 2],
             p = ct[, 4], n = sum(ok), n_clusters = uniqueN(cl[ok]))
}

# -----------------------------------------------------------------------
# SAP 6.3 — base poolée MIMIC-IV + eICU, validation leave-centres-out par région
# -----------------------------------------------------------------------

#' Groupes : MIMIC-IV = un centre ; hôpitaux eICU groupés par région (région manquante = groupe propre)
pooled_groups_eicu <- function(region_e, n_mimic) c(fifelse(is.na(region_e) | region_e == "", "eICU, region unknown", paste0("eICU, ", region_e)), rep("MIMIC-IV", n_mimic))

#' Pour chaque groupe exclu : sélection des 5 learners sur les autres groupes
#' (CV 5 plis groupés par hôpital, règle MIMIC 50/25/25), ajustement du modèle
#' retenu sur les autres groupes, évaluation unique sur le groupe exclu
pooled_lgo_eicu <- function(d, spec, outcome, gamma, y, w, group, cl, R = 1000, seed = SEED_EICU, cores = 5L) {
  lv <- names(LEARNERS_V4)
  rbindlist(lapply(sort(unique(group)), function(g) {
    t0 <- Sys.time(); gi <- match(g, sort(unique(group)))
    tr <- which(group != g); te <- which(group == g)
    fin <- hospital_folds_eicu(cl[tr], 5, seed + gi)
    run <- function(k) fit_predict_v4(d, spec, tr[fin != k], tr[fin == k], outcome, lv, extra = character(0), seed = seed + 100 * gi + k)
    inner <- rbindlist(parallel::mclapply(1:5, run, mc.cores = cores, mc.preschedule = FALSE))
    inner <- inner[match(tr, row)]
    met <- rbindlist(lapply(lv, function(l) { tau <- inner[[paste0("tau_", l)]]
      q <- rate_cluster_eicu(gamma[tr], tau, cl[tr], "QINI", 200, seed + gi); a <- rate_cluster_eicu(gamma[tr], tau, cl[tr], "AUTOC", 200, seed + gi + 1)
      data.table(model = l, metric = c("adjusted_qini", "autoc", "c_for_benefit"),
                 estimate = c(q$estimate, a$estimate, .cindex_cfb_point(tau, y[tr], w[tr], seed + gi))) }))
    sel <- select_model_v4(met)
    best <- sel[selected == TRUE, model]
    out <- fit_predict_v4(d, spec, tr, te, outcome, best, extra = character(0), seed = seed + 100 * gi + 50)
    tau <- out[match(te, row)][[paste0("tau_", best)]]
    hv <- hte_validation_eicu(tau, gamma[te], y[te], w[te], cl[te], paste("held out:", g), R, seed + gi)$metrics
    log_e("phase6b.log", sprintf("pooled leave-centres-out, held out %s (n=%d): selected %s (%.1f min)", g, length(te), best, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    hv[, `:=`(held_out = g, selected = best, n_train = length(tr))]
  }))
}

#' C-for-benefit (estimation ponctuelle, pour la sélection)
.cindex_cfb_point <- function(tau, y, w, seed) { p <- .match_pairs_v4(tau, w, seed); .cindex_pairs((tau[p[, 1]] + tau[p[, 2]]) / 2, y[p[, 1]] - y[p[, 2]]) }

#' Méta-analyse à effets aléatoires des métriques des groupes exclus (SE = largeur de l'IC / 3,92)
pooled_lgo_meta_eicu <- function(m) {
  rbindlist(lapply(unique(m$metric), function(mt) { x <- m[metric == mt]
    r <- metafor::rma(yi = x$estimate, sei = (x$hi - x$lo) / (2 * 1.96), method = "REML")
    data.table(metric = mt, k = nrow(x), estimate = as.numeric(r$b), lo = r$ci.lb, hi = r$ci.ub, I2 = r$I2, tau2 = r$tau2) }))
}

# -----------------------------------------------------------------------
# SAP S1 — per-protocol par censure artificielle et IPCW (spécification v4.1,
#   transposée aux ordres eICU ; fenêtre de suivi = celle de l'ITT)
# -----------------------------------------------------------------------

#' Déviations : switch = début d'un ordre d'une autre β-lactamine anti-pyocyanique
#' dans (T0 ; T0 + 7 j] ; arrêt précoce = fin de couverture par les ordres de la
#' molécule initiale < 48 h, sans nouvel ordre dans les 24 h (constaté à fin + 24 h)
pp_deviation_eicu <- function(d, orders) {
  a <- merge(orders[drug_class %in% APBL_CLASSES_V41, .(patientunitstayid, drug_class, drugstartoffset, drugstopoffset)],
             d[, .(patientunitstayid, t0, treatment, follow_h = follow_up_h)], by = "patientunitstayid")
  a[, `:=`(hs = (drugstartoffset - t0) / 60, he = (fifelse(drugstopoffset > drugstartoffset, drugstopoffset, drugstartoffset) - t0) / 60)]
  a[, own := (treatment == "PTZ" & drug_class == "ptz") | (treatment == "meropenem" & drug_class == "meropenem")]
  own <- a[own == TRUE & he >= 0][order(patientunitstayid, hs)]
  cov <- own[, { ce <- cummax(he); gap <- c(hs[-1], Inf) - ce; i <- which(gap > 24)[1]; .(cover_end = ce[i]) }, by = patientunitstayid]
  sw <- a[own == FALSE & hs > 0 & hs <= 168, .(t_switch = min(hs)), by = patientunitstayid]
  p <- merge(merge(d[, .(patientunitstayid, follow_h = follow_up_h)], cov, by = "patientunitstayid", all.x = TRUE), sw, by = "patientunitstayid", all.x = TRUE)
  p[, t_stop := fifelse(!is.na(cover_end) & cover_end < 48 & follow_h > cover_end + 24, cover_end + 24, NA_real_)]
  p[, .(hadm_id = patientunitstayid, t_switch, t_stop)]
}

#' Données personne-intervalle (même structure que pp_long_v41 ; hadm_id = patientunitstayid)
pp_long_eicu <- function(d, dev, variant = c("switch_or_stop", "switch_only")) {
  variant <- match.arg(variant)
  x <- merge(d[, .(hadm_id = patientunitstayid, t0, hospitalid, treatment, t_aki = t_first_aki_h, t_abs = follow_up_h)], dev, by = "hadm_id")
  x[, t_dev := if (variant == "switch_only") t_switch else pmin(t_switch, t_stop, na.rm = TRUE)]
  x[, dev_reason := fifelse(is.na(t_dev), NA_character_, fifelse(!is.na(t_switch) & t_switch == t_dev, "switch", "early stop"))]
  L <- x[rep(seq_len(.N), each = PP_K_V41)][, k := rep(seq_len(PP_K_V41) - 1L, nrow(x))]
  L[, `:=`(s = k * PP_INTERVAL_H_V41, e = (k + 1L) * PP_INTERVAL_H_V41)]
  L <- L[(is.na(t_aki) | t_aki > s) & t_abs > s & (is.na(t_dev) | t_dev > s)]
  L[, y := as.integer(!is.na(t_aki) & t_aki <= e)]
  L[, cens := as.integer(!is.na(t_dev) & t_dev <= e & (is.na(t_aki) | t_dev < t_aki))]
  L[cens == 1L, y := 0L]
  L[, absorb := as.integer(y == 0L & cens == 0L & t_abs <= e)]
  L[, a := as.integer(treatment == "PTZ")]
  setkey(L, hadm_id, k); attr(L, "patients") <- x
  L
}

#' Covariables temps-dépendantes au début de l'intervalle (connues à T0 + s) :
#' dernière créatinine et rapport à la baseline, vasopresseur (perfusion dans les
#' 12 h précédentes), ventilation invasive (période en cours ou traitement < 24 h)
pp_time_varying_eicu <- function(L, de) {
  stopifnot(EICU_UNLOCKED())
  pat <- attr(L, "patients")
  key <- unique(L[, .(patientunitstayid = hadm_id, t0)])
  cr <- eicu_query("SELECT l.patientunitstayid, l.labresultoffset, l.labresult FROM {lab} l JOIN k ON l.patientunitstayid = k.patientunitstayid
                    WHERE l.labname = 'creatinine' AND l.labresult >= 0.1 AND l.labresult <= 25 AND l.labresultoffset > k.t0 AND l.labresultoffset <= k.t0 + 10080", register = list(k = key))
  vi <- eicu_query("SELECT i.patientunitstayid, i.infusionoffset, i.drugname FROM {infusionDrug} i JOIN k ON i.patientunitstayid = k.patientunitstayid
                    WHERE i.infusionoffset > k.t0 - 720 AND i.infusionoffset <= k.t0 + 10080", register = list(k = key))
  vi <- vi[classify_drug_eicu(drugname) %in% "vasopressor"]
  vr <- eicu_query("SELECT r.patientunitstayid, r.ventstartoffset, r.ventendoffset FROM {respiratoryCare} r JOIN k ON r.patientunitstayid = k.patientunitstayid
                    WHERE r.ventstartoffset <> 0 AND r.ventstartoffset <= k.t0 + 10080", register = list(k = key))
  vt <- eicu_query("SELECT t.patientunitstayid, t.treatmentoffset FROM {treatment} t JOIN k ON t.patientunitstayid = k.patientunitstayid
                    WHERE t.treatmentoffset > k.t0 - 1440 AND t.treatmentoffset <= k.t0 + 10080
                      AND regexp_matches(lower(t.treatmentstring), 'mechanical ventilation') AND NOT regexp_matches(lower(t.treatmentstring), 'non-invasive')", register = list(k = key))
  L <- copy(L)[, ts := t0 + s * 60]
  c2 <- cr[, .(hadm_id = patientunitstayid, ts = labresultoffset, cr = labresult)][order(hadm_id, ts)]
  L <- c2[L, on = .(hadm_id, ts), roll = Inf]; setnames(L, "cr", "tv_creat_last")
  L <- merge(L, de[, .(hadm_id = patientunitstayid, baseline_creat_min7d)], by = "hadm_id")
  L[is.na(tv_creat_last), tv_creat_last := baseline_creat_min7d]
  L[, tv_creat_ratio := tv_creat_last / baseline_creat_min7d]
  hit <- function(ev) { r <- unique(ev[L[, .(hadm_id, k, ts)], on = .(hadm_id, lo <= ts, hi >= ts), nomatch = NULL, .(hadm_id, k = i.k)])
    as.integer(paste(L$hadm_id, L$k) %in% paste(r$hadm_id, r$k)) }
  L[, tv_vasopressor := hit(vi[, .(hadm_id = patientunitstayid, lo = infusionoffset, hi = infusionoffset + 720)])]
  vent <- rbind(vr[, .(hadm_id = patientunitstayid, lo = ventstartoffset, hi = fifelse(ventendoffset > ventstartoffset, ventendoffset, ventstartoffset + 1440))],
                vt[, .(hadm_id = patientunitstayid, lo = treatmentoffset, hi = treatmentoffset + 1440)])
  L[, tv_ventilation := hit(vent)]
  setkey(L, hadm_id, k); attr(L, "patients") <- pat
  L
}
TV_VARS_EICU <- c("tv_creat_last", "tv_creat_ratio", "tv_vasopressor", "tv_ventilation")

#' Poids : IPTW stabilisé (PS SuperLearner cross-fitté de l'analyse primaire,
#' borné à [0,01 ; 0,99]) x IPCW stabilisé (ridge par bras : covariables de T0,
#' indicatrices d'hôpital, temps-dépendantes, intervalle). Troncature P1-P99.
pp_weights_eicu <- function(L, Xb, e) {
  pa <- mean(L[k == 0L, a])
  base <- data.table(hadm_id = Xb$hadm_id, sw_t = fifelse(Xb$a == 1L, pa / pmin(pmax(e, .01), .99), (1 - pa) / (1 - pmin(pmax(e, .01), .99))))
  W <- merge(L[, c("hadm_id", "k", "a", "cens", TV_VARS_EICU), with = FALSE], Xb[, !"a"], by = "hadm_id")
  W[, `:=`(p_den = 0, p_num = 0)]
  for (arm in 0:1) {
    i <- which(W$a == arm)
    K <- .ns_k(W$k[i]); colnames(K) <- paste0("k_ns", seq_len(ncol(K)))
    X <- cbind(K, as.matrix(W[i, !c("hadm_id", "k", "a", "cens", "p_den", "p_num")]))
    X <- X[, apply(X, 2, stats::var) > 0, drop = FALSE]; nk <- sum(grepl("^k_ns", colnames(X)))
    set.seed(SEED_EICU + arm)
    cv <- glmnet::cv.glmnet(X, W$cens[i], family = "binomial", alpha = 0, nfolds = 5, penalty.factor = c(rep(0, nk), rep(1, ncol(X) - nk)))
    W[i, p_den := as.vector(stats::predict(cv, X, s = "lambda.min", type = "response"))]
    W[i, p_num := stats::glm.fit(cbind(1, K), W$cens[i], family = stats::binomial())$fitted.values]
  }
  setkey(W, hadm_id, k)
  W[, sw_c := cumprod((1 - p_num) / (1 - p_den)), by = hadm_id]
  W <- merge(W[, .(hadm_id, k, sw_c, p_den)], base, by = "hadm_id")
  W[, w_raw := sw_t * sw_c]
  q <- stats::quantile(W$w_raw, c(0.01, 0.99), names = FALSE)
  W[, w := pmin(pmax(w_raw, q[1]), q[2])]
  W[]
}

#' Estimation + bootstrap de grappes (hôpitaux ; poids de censure ré-ajustés, PS fixé)
pp_estimate_eicu <- function(L, Xb, e, cl, B = 200, seed = SEED_EICU, cores = 5L) {
  w <- pp_weights_eicu(L, Xb, e); r <- pp_risk_v41(L, w)
  pid <- Xb$hadm_id; u <- unique(cl); idx <- split(seq_along(pid), cl)
  one <- function(b) tryCatch({
    set.seed(seed + b); s <- unlist(idx[as.character(sample(u, replace = TRUE))], use.names = FALSE)
    m <- data.table(hadm_id = pid[s], new_id = seq_along(s))
    Lb <- merge(m, L, by = "hadm_id", allow.cartesian = TRUE)[, hadm_id := new_id][, new_id := NULL]; setkey(Lb, hadm_id, k)
    Xbb <- copy(Xb[s])[, hadm_id := seq_along(s)]
    pp_risk_v41(Lb, pp_weights_eicu(Lb, Xbb, e[s]))
  }, error = function(err) c(risk_ptz = NA_real_, risk_mero = NA_real_))
  bt <- do.call(rbind, parallel::mclapply(seq_len(B), one, mc.cores = cores, mc.preschedule = FALSE))
  rd_b <- bt[, "risk_ptz"] - bt[, "risk_mero"]
  list(est = data.table(risk_ptz = r[["risk_ptz"]], risk_mero = r[["risk_mero"]], rd = r[["risk_ptz"]] - r[["risk_mero"]],
                        rd_lo = unname(stats::quantile(rd_b, .025, na.rm = TRUE)), rd_hi = unname(stats::quantile(rd_b, .975, na.rm = TRUE)),
                        n = nrow(Xb), n_hospitals = length(u), B_ok = sum(!is.na(rd_b))), weights = w)
}
