# =============================================================================
# v41_02_per_protocol.R — Phase B : per-protocol par censure artificielle et
#   IPCW (point 3 de la relecture ; docs/v4.1_plan.md, Phase B)
# =============================================================================
# Stratégie : poursuivre la β-lactamine initiale au moins 48 h, sans passer à
# une autre β-lactamine anti-pyocyanique pendant 7 jours. Sortie vivante ou
# décès avant 48 h avec un traitement en cours : pas une déviation.
# Déviation : switch = heure de la première dose de l'autre β-lactamine ;
# arrêt précoce = dernière dose < 48 h suivie de > 24 h sans dose (règle v4),
# constaté à dernière dose + 24 h (aucune information future).
# Intervalles de 12 h k = 0..13 sur (T0 ; T0 + 7 j]. Censure dans l'intervalle
# k si la déviation y survient avant tout événement : la ligne k sort du modèle
# d'outcome. AKI (KDIGO stricte, RRT = stade 3) ; décès ou sortie sans AKI =
# état absorbant sans AKI (comme dans l'ITT, où ils comptent « pas d'AKI »).

PP_INTERVAL_H_V41 <- 12
PP_K_V41 <- 14L
APBL_CLASSES_V41 <- c("ptz", "meropenem", "carbapenem_other", "cefepime", "ceftazidime", "aztreonam")

#' Heures de déviation par patient (switch ; arrêt précoce constaté)
pp_deviation_times_v41 <- function(pop, ab) {
  key <- pop[, .(subject_id, hadm_id, T0, treatment, end_t = fcoalesce(deathtime, dischtime))]
  a <- merge(ab[iv == 1L & abx_class %in% APBL_CLASSES_V41], key, by = c("subject_id", "hadm_id"))[, h := as.numeric(difftime(t, T0, units = "hours"))][h >= 0]
  a[, own := (treatment == "PTZ" & abx_class == "ptz") | (treatment == "meropenem" & abx_class == "meropenem")]
  own <- a[own == TRUE][order(hadm_id, h)]
  crs <- own[, { hh <- c(h, Inf); i <- which(diff(hh) > 24)[1]; .(last_dose_h = h[i]) }, by = hadm_id]
  sw <- a[own == FALSE & h > 0 & h <= 168, .(t_switch = min(h)), by = hadm_id]
  p <- merge(merge(key, crs, by = "hadm_id", all.x = TRUE), sw, by = "hadm_id", all.x = TRUE)
  p[, follow_h := as.numeric(difftime(end_t, T0, units = "hours"))]
  p[, t_stop := fifelse(!is.na(last_dose_h) & last_dose_h < 48 & (is.na(follow_h) | follow_h > last_dose_h + 24), last_dose_h + 24, NA_real_)]
  p[, .(hadm_id, t_switch, t_stop)]
}

#' Données personne-intervalle (un patient = au plus 14 lignes)
#' @param variant "switch_or_stop" (principal) ou "switch_only"
pp_long_v41 <- function(d, dev, master, variant = c("switch_or_stop", "switch_only")) {
  variant <- match.arg(variant)
  x <- merge(d[, .(hadm_id, subject_id, T0, treatment)], dev, by = "hadm_id")
  x <- merge(x, master[, .(hadm_id, t_aki = t_first_aki_h_d7_v31, rrt_first_h, death_h, dischtime)], by = "hadm_id")
  x[, t_aki := pmin(t_aki, fifelse(!is.na(rrt_first_h) & rrt_first_h > 0 & rrt_first_h <= 168, rrt_first_h, NA_real_), na.rm = TRUE)]
  x[, t_abs := pmin(death_h, as.numeric(difftime(dischtime, T0, units = "hours")), na.rm = TRUE)]
  x[, t_dev := if (variant == "switch_only") t_switch else pmin(t_switch, t_stop, na.rm = TRUE)]
  x[, dev_reason := fifelse(is.na(t_dev), NA_character_, fifelse(!is.na(t_switch) & t_switch == t_dev, "switch", "early stop"))]
  L <- x[rep(seq_len(.N), each = PP_K_V41)][, k := rep(seq_len(PP_K_V41) - 1L, nrow(x))]
  L[, `:=`(s = k * PP_INTERVAL_H_V41, e = (k + 1L) * PP_INTERVAL_H_V41)]
  L <- L[(is.na(t_aki) | t_aki > s) & (is.na(t_abs) | t_abs > s) & (is.na(t_dev) | t_dev > s)]   # à risque et non censuré au début de k
  L[, y := as.integer(!is.na(t_aki) & t_aki <= e)]
  L[, cens := as.integer(!is.na(t_dev) & t_dev <= e & (is.na(t_aki) | t_dev < t_aki))]
  L[cens == 1L, y := 0L]
  L[, absorb := as.integer(y == 0L & cens == 0L & !is.na(t_abs) & t_abs <= e)]
  L[, a := as.integer(treatment == "PTZ")]
  setkey(L, hadm_id, k)
  attr(L, "patients") <- x
  L
}

#' Covariables temps-dépendantes au début de chaque intervalle (connues à T0 + s)
pp_time_varying_v41 <- function(L, creat, base, vaso, vent, transfers, micro) {
  L <- copy(L)[, ts := T0 + s * 3600]
  # dernière créatinine connue (depuis T0 - 7 j) et rapport à la baseline
  cr <- creat[!is.na(hadm_id) & hadm_id %in% L$hadm_id, .(hadm_id, ts = charttime, cr = creat_mgdl)][order(hadm_id, ts)]
  L <- cr[L, on = .(hadm_id, ts), roll = Inf]; setnames(L, "cr", "tv_creat_last")
  L <- merge(L, base[, .(hadm_id, baseline_creat_min7d)], by = "hadm_id")
  L[, tv_creat_ratio := tv_creat_last / baseline_creat_min7d]
  L[is.na(tv_creat_last), `:=`(tv_creat_last = baseline_creat_min7d, tv_creat_ratio = 1)]
  running <- function(iv) {   # intervalle actif à T0 + s
    iv <- iv[, .(hadm_id = as.integer(hadm_id), st = as.POSIXct(st, tz = "UTC"), en = as.POSIXct(en, tz = "UTC"))][!is.na(st)]
    iv[is.na(en), en := st]
    r <- unique(iv[L[, .(hadm_id, k, ts)], on = .(hadm_id, st <= ts, en >= ts), nomatch = NULL, .(hadm_id, k = i.k)])
    as.integer(paste(L$hadm_id, L$k) %in% paste(r$hadm_id, r$k))
  }
  L[, tv_vasopressor := running(vaso)]
  L[, tv_ventilation := running(vent)]
  L[, tv_icu := running(transfers[grepl("^ICU", group_service_v31(careunit)), .(hadm_id, st = intime, en = fcoalesce(outtime, intime + 30 * 86400))])]
  # microbiologie de l'hospitalisation : culture positive disponible ; sensibilité à la β-lactamine initiale
  m <- micro[hadm_id %in% L$hadm_id & !is.na(storetime)]
  pos <- m[!is.na(org_name), .(t_pos = min(storetime)), by = hadm_id]
  m <- merge(m, unique(L[, .(hadm_id, treatment)]), by = "hadm_id")
  su <- m[(treatment == "PTZ" & ab_name == "PIPERACILLIN/TAZO") | (treatment == "meropenem" & ab_name == "MEROPENEM")]
  su <- su[toupper(interpretation) %in% c("S", "I", "R"), .(t_s = suppressWarnings(min(storetime[toupper(interpretation) == "S"])),
                                                           t_r = suppressWarnings(min(storetime[toupper(interpretation) %in% c("I", "R")]))), by = hadm_id]
  L <- merge(merge(L, pos, by = "hadm_id", all.x = TRUE), su, by = "hadm_id", all.x = TRUE)
  L[, tv_culture_positive_known := as.integer(!is.na(t_pos) & t_pos <= ts)]
  L[, tv_susc_resistant := as.integer(is.finite(t_r) & t_r <= ts)]
  L[, tv_susc_susceptible := as.integer(tv_susc_resistant == 0L & is.finite(t_s) & t_s <= ts)]
  L[, c("t_pos", "t_s", "t_r") := NULL]
  setkey(L, hadm_id, k)
  L[]
}
TV_VARS_V41 <- c("tv_creat_last", "tv_creat_ratio", "tv_vasopressor", "tv_ventilation", "tv_icu", "tv_culture_positive_known", "tv_susc_resistant", "tv_susc_susceptible")

.ns_k <- function(k) splines::ns(k, knots = c(2, 5), Boundary.knots = c(0, PP_K_V41 - 1))

#' Poids : IPTW stabilisé (PS logistique de T0) x IPCW stabilisé (dénominateur :
#' ridge, covariables de T0 + temps-dépendantes + intervalle, par bras ;
#' numérateur : intervalle, par bras). Troncature P1-P99 du poids final.
pp_weights_v41 <- function(L, d, spec, seed) {
  ps <- ps_logistic_v4(d, spec); pa <- mean(d$treatment == "PTZ")
  iptw <- data.table(hadm_id = d$hadm_id, sw_t = fifelse(d$treatment == "PTZ", pa / ps, (1 - pa) / (1 - ps)))
  Xb <- prep_apply_v4(prep_fit_v4(d, spec), d, splines = FALSE)
  Xb <- data.table(hadm_id = d$hadm_id, Xb)
  W <- merge(L[, c("hadm_id", "k", "a", "cens", TV_VARS_V41), with = FALSE], Xb, by = "hadm_id")
  W[, `:=`(p_den = 0, p_num = 0)]
  for (arm in 0:1) {
    i <- which(W$a == arm)
    K <- .ns_k(W$k[i]); colnames(K) <- paste0("k_ns", seq_len(ncol(K)))
    X <- cbind(K, as.matrix(W[i, !c("hadm_id", "k", "a", "cens", "p_den", "p_num")]))
    set.seed(seed + arm)
    cv <- glmnet::cv.glmnet(X, W$cens[i], family = "binomial", alpha = 0, nfolds = 5, penalty.factor = c(rep(0, ncol(K)), rep(1, ncol(X) - ncol(K))))
    W[i, p_den := as.vector(stats::predict(cv, X, s = "lambda.min", type = "response"))]
    W[i, p_num := stats::glm.fit(cbind(1, K), W$cens[i], family = stats::binomial())$fitted.values]
  }
  setkey(W, hadm_id, k)
  W[, sw_c := cumprod((1 - p_num) / (1 - p_den)), by = hadm_id]   # inclut l'intervalle courant (non censuré à la fin de k)
  W <- merge(W[, .(hadm_id, k, sw_c, p_den)], iptw, by = "hadm_id")
  W[, w_raw := sw_t * sw_c]
  q <- stats::quantile(W$w_raw, c(0.01, 0.99), names = FALSE)
  W[, w := pmin(pmax(w_raw, q[1]), q[2])]
  W[]
}

#' Risque d'AKI à J7 par bras : hazards poolés pondérés (AKI ; décès/sortie
#' sans AKI), incidence cumulée
pp_risk_v41 <- function(L, w) {
  D <- merge(L[cens == 0L, .(hadm_id, k, a, y, absorb)], w[, .(hadm_id, k, w)], by = c("hadm_id", "k"))
  fit <- function(resp, rows) { K <- .ns_k(D$k[rows]); X <- cbind(1, K, D$a[rows], K * D$a[rows])
    b <- suppressWarnings(stats::glm.fit(X, resp, weights = D$w[rows], family = stats::quasibinomial()))$coefficients
    function(a) { Kp <- .ns_k(0:(PP_K_V41 - 1)); as.vector(stats::plogis(cbind(1, Kp, a, Kp * a) %*% b)) } }
  hy <- fit(D$y, seq_len(nrow(D))); ry <- which(D$y == 0L); hd <- fit(D$absorb[ry], ry)
  risk <- function(a) { h <- hy(a); g <- hd(a); S <- cumprod(c(1, ((1 - h) * (1 - g))[-PP_K_V41])); sum(h * S) }
  c(risk_ptz = risk(1), risk_mero = risk(0))
}

#' Une estimation complète (poids ré-ajustés) sur un jeu de patients
pp_estimate_v41 <- function(L, d, spec, seed) {
  w <- pp_weights_v41(L, d, spec, seed)
  r <- pp_risk_v41(L, w)
  list(risk = r, weights = w)
}

#' Bootstrap patient (tous les modèles ré-ajustés) ; identifiants recodés
pp_bootstrap_v41 <- function(L, d, spec, B, seed, cores) {
  one <- function(b) tryCatch({
    set.seed(seed + b); ids <- sample(d$hadm_id, replace = TRUE)
    m <- data.table(hadm_id = ids, new_id = seq_along(ids))
    db <- merge(m, d, by = "hadm_id")[, hadm_id := new_id][, new_id := NULL]
    Lb <- merge(m, L, by = "hadm_id", allow.cartesian = TRUE)[, hadm_id := new_id][, new_id := NULL]
    setkey(Lb, hadm_id, k)
    pp_estimate_v41(Lb, db, spec, seed + 1000 + b)$risk
  }, error = function(e) c(risk_ptz = NA_real_, risk_mero = NA_real_))
  do.call(rbind, parallel::mclapply(seq_len(B), one, mc.cores = cores, mc.preschedule = FALSE))
}

#' Répartition des censures par bras et motif
pp_censoring_table_v41 <- function(L, variant) {
  P <- attr(L, "patients")
  cz <- unique(L[cens == 1L, .(hadm_id)])
  P[, censored := hadm_id %in% cz$hadm_id]
  P[, .(variant = variant, n = .N, censored = sum(censored), pct_censored = 100 * mean(censored),
        censored_switch = sum(censored & dev_reason == "switch", na.rm = TRUE), censored_early_stop = sum(censored & dev_reason == "early stop", na.rm = TRUE),
        median_h_to_censoring = as.numeric(stats::median(t_dev[censored]))), keyby = treatment]
}

pp_weight_table_v41 <- function(w, L, variant) {
  x <- merge(w, L[, .(hadm_id, k, treatment)], by = c("hadm_id", "k"))
  x[, .(variant = variant, rows = .N, min_raw = min(w_raw), p1_raw = stats::quantile(w_raw, 0.01), median_raw = stats::median(w_raw),
        mean_raw = mean(w_raw), p99_raw = stats::quantile(w_raw, 0.99), max_raw = max(w_raw), mean_truncated = mean(w), max_truncated = max(w)), keyby = treatment]
}
