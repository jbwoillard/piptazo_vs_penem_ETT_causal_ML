# =============================================================================
# v41_01_vanco.R — Phase A : vancomycine (point 1 de la relecture)
#   A1 timing / ordre de prescription / événements intercurrents,
#   A2 DAG, A3 stratégies conjointes avec période de grâce (landmark, AIPW à
#   4 bras + X-learner), A4 sensibilités (fenêtre 24 h, ajustement naïf)
#   (docs/v4.1_plan.md, Phase A)
# =============================================================================

VANCO_CLASSES_V41 <- c("At T0 (same timestamp)", "(0; 1 h]", "(1; 6 h]", "(6; 24 h]", "(24; 72 h]", "None within 72 h")
GROUPS_V41 <- c(ptz_v = "PTZ + vancomycin", ptz = "PTZ alone", mero_v = "Meropenem + vancomycin", mero = "Meropenem alone")

#' Première vancomycine IV administrée à partir de T0 (heures) et vancomycine
#' plus tôt dans l'hospitalisation (avant T0)
vanco_first_v41 <- function(key, ab) {
  a <- merge(ab[iv == 1L & abx_class == "vancomycin"], key[, .(subject_id, hadm_id, T0)], by = c("subject_id", "hadm_id"))
  a[, h := as.numeric(difftime(t, T0, units = "hours"))]
  post <- a[h >= 0, .(t_vanco = min(t), h_vanco = min(h)), by = hadm_id]
  pre <- a[h < 0, .(vanco_pre_any = 1L, h_vanco_pre_last = max(h)), by = hadm_id]
  out <- Reduce(function(x, y) merge(x, y, by = "hadm_id", all.x = TRUE), list(key[, .(hadm_id, T0)], post, pre))
  out[is.na(vanco_pre_any), vanco_pre_any := 0L]
  out[, vanco_class := factor(fcase(is.na(h_vanco) | h_vanco > 72, VANCO_CLASSES_V41[6], h_vanco == 0, VANCO_CLASSES_V41[1],
                                    h_vanco <= 1, VANCO_CLASSES_V41[2], h_vanco <= 6, VANCO_CLASSES_V41[3],
                                    h_vanco <= 24, VANCO_CLASSES_V41[4], default = VANCO_CLASSES_V41[5]), levels = VANCO_CLASSES_V41)]
  out[]
}

#' Ordres de prescription (POE) des doses eMAR de β-lactamine et de vancomycine
#' dans [T0 - 1 h ; T0 + 72 h] : emar.poe_id -> poe.ordertime, order_provider_id ;
#' emar.pharmacy_id -> pharmacy.entertime (repli)
extract_order_times_v41 <- function(key) .cache_v4("order_times_v41.rds", {
  con <- duckdb::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  on.exit(duckdb::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  duckdb::duckdb_register(con, "k", as.data.frame(key[, .(hadm_id = as.integer(hadm_id), t_lo = T0 - 3600, t_hi = T0 + 72 * 3600)]))
  sql <- sprintf(
    "WITH e AS (
       SELECT e.hadm_id, coalesce(e.charttime, e.scheduletime) AS t, e.medication, e.poe_id, e.pharmacy_id
       FROM read_csv_auto('%s') e JOIN k ON e.hadm_id = k.hadm_id
       WHERE regexp_matches(lower(e.medication), 'vancomycin|piperacillin|zosyn|meropenem') AND e.event_txt IN (%s)
         AND coalesce(e.charttime, e.scheduletime) BETWEEN k.t_lo AND k.t_hi)
     SELECT e.*, p.ordertime, p.order_provider_id, ph.entertime, ph.starttime
     FROM e LEFT JOIN read_csv_auto('%s') p ON e.poe_id = p.poe_id
            LEFT JOIN read_csv_auto('%s') ph ON e.pharmacy_id = ph.pharmacy_id",
    MIMIC_V4("hosp", "emar"), paste0("'", EMAR_ADMIN_EVENTS_V31, "'", collapse = ", "), MIMIC_V4("hosp", "poe"), MIMIC_V4("hosp", "pharmacy"))
  r <- as.data.table(DBI::dbGetQuery(con, sql))
  for (v in c("t", "ordertime", "entertime", "starttime")) set(r, j = v, value = as.POSIXct(r[[v]], tz = "UTC"))
  r[, hadm_id := as.integer(hadm_id)]
  unique(r)
})

#' A1 — table de timing, ordre de prescription et événements intercurrents, par bras
vanco_decision_v41 <- function(cov, ab, orders, micro, vaso, transfers) {
  key <- cov[, .(subject_id, hadm_id, T0, treatment, icu_at_t0)]
  vf <- merge(key, vanco_first_v41(key, ab)[, !"T0"], by = "hadm_id")
  # dose de β-lactamine à T0 et première vancomycine (même horodatage que l'eMAR administré)
  o <- copy(orders)[, cls := fifelse(grepl("vancomycin", tolower(medication)), "vancomycin",
                                     fifelse(grepl("meropenem", tolower(medication)), "meropenem", "PTZ"))]
  o[, order_t := fcoalesce(ordertime, entertime)][, src := fifelse(!is.na(ordertime), "poe", fifelse(!is.na(entertime), "pharmacy", NA_character_))]
  pick <- function(x) x[order(is.na(order_t), order_t)][1]
  bl <- merge(o[cls != "vancomycin"], key[, .(hadm_id, T0, treatment)], by = "hadm_id")[cls == treatment & abs(as.numeric(difftime(t, T0, units = "mins"))) < 1]
  bl <- bl[, pick(.SD), by = hadm_id][, .(hadm_id, bl_order_t = order_t, bl_src = src, bl_provider = order_provider_id)]
  vo <- merge(o[cls == "vancomycin"], vf[!is.na(t_vanco), .(hadm_id, t_vanco)], by = "hadm_id")[abs(as.numeric(difftime(t, t_vanco, units = "mins"))) < 1]
  vo <- vo[, pick(.SD), by = hadm_id][, .(hadm_id, v_order_t = order_t, v_src = src, v_provider = order_provider_id)]
  vf <- merge(merge(vf, bl, by = "hadm_id", all.x = TRUE), vo, by = "hadm_id", all.x = TRUE)
  vf[, delta_order_min := as.numeric(difftime(v_order_t, bl_order_t, units = "mins"))]
  # événements dans (T0 ; première vancomycine]
  mic <- merge(micro[!is.na(storetime), .(hadm_id, storetime, positive = !is.na(org_name))], vf[!is.na(t_vanco), .(hadm_id, T0, t_vanco)], by = "hadm_id")
  ev_mic <- mic[storetime > T0 & storetime <= t_vanco, .(ev_micro_result = 1L, ev_micro_positive = as.integer(any(positive))), by = hadm_id]
  vs <- merge(vaso[, .(hadm_id = as.integer(hadm_id), st = as.POSIXct(st, tz = "UTC"), en = as.POSIXct(en, tz = "UTC"))], vf[!is.na(t_vanco), .(hadm_id, T0, t_vanco)], by = "hadm_id")
  run_t0 <- vs[st <= T0 & (is.na(en) | en >= T0), unique(hadm_id)]
  ev_vaso <- vs[st > T0 & st <= t_vanco & !hadm_id %in% run_t0, .(ev_vasopressor_start = 1L), by = hadm_id]
  tr <- merge(transfers[, .(hadm_id, careunit, intime)], vf[!is.na(t_vanco) & icu_at_t0 == 0L, .(hadm_id, T0, t_vanco)], by = "hadm_id")
  ev_icu <- tr[intime > T0 & intime <= t_vanco & grepl("^ICU", group_service_v31(careunit)), .(ev_icu_transfer = 1L), by = hadm_id]
  vf <- Reduce(function(x, y) merge(x, y, by = "hadm_id", all.x = TRUE), list(vf, ev_mic, ev_vaso, ev_icu))
  for (v in c("ev_micro_result", "ev_micro_positive", "ev_vasopressor_start", "ev_icu_transfer")) vf[is.na(get(v)), (v) := 0L]
  vf[, ev_any := as.integer(ev_micro_result == 1L | ev_vasopressor_start == 1L | ev_icu_transfer == 1L)]
  vf[]
}

EVENT_LABELS_V41 <- c(ev_micro_result = "Microbiology result stored between T0 and vancomycin",
                      ev_micro_positive = "Positive microbiology result stored between T0 and vancomycin",
                      ev_vasopressor_start = "Vasopressor started between T0 and vancomycin",
                      ev_icu_transfer = "Transfer to an ICU between T0 and vancomycin (not in ICU at T0)",
                      ev_any = "Any of these events (microbiology result, vasopressor start, ICU transfer)")

.np <- function(x, n) sprintf("%s (%.1f)", format(sum(x), big.mark = ","), 100 * sum(x) / n)

#' Table de synthèse par bras (lignes = indicateurs ; dénominateurs explicites)
tab_vanco_timing_v41 <- function(vf) {
  arms <- c("PTZ", "meropenem"); rows <- list()
  add <- function(section, item, f_num, f_den) rows[[length(rows) + 1]] <<- data.table(section = section, item = item,
    PTZ = { s <- vf[treatment == "PTZ"]; d <- f_den(s); if (d == 0) "-" else .np(f_num(s), d) },
    meropenem = { s <- vf[treatment == "meropenem"]; d <- f_den(s); if (d == 0) "-" else .np(f_num(s), d) },
    n_ptz = f_den(vf[treatment == "PTZ"]), n_mero = f_den(vf[treatment == "meropenem"]),
    k_ptz = sum(f_num(vf[treatment == "PTZ"])), k_mero = sum(f_num(vf[treatment == "meropenem"])))
  add("Eligibility check", "Vancomycin in the 48 h before T0", function(s) s$vanco_pre_any == 1L & s$h_vanco_pre_last >= -48, nrow)
  add("Eligibility check", "Vancomycin earlier in the admission (> 48 h before T0)", function(s) s$vanco_pre_any == 1L & s$h_vanco_pre_last < -48, nrow)
  for (cl in VANCO_CLASSES_V41) add("Time from the beta-lactam (T0) to the first intravenous vancomycin", cl, function(s) s$vanco_class == cl, nrow)
  co <- function(s) !is.na(s$h_vanco) & s$h_vanco <= 6
  linked <- function(s) co(s) & !is.na(s$delta_order_min)
  add("Order entry (vancomycin co-initiated within 6 h)", "Both orders linked (POE order time or pharmacy entry time)", linked, function(s) sum(co(s)))
  add("Order entry (vancomycin co-initiated within 6 h)", "Vancomycin ordered within 30 min of the beta-lactam order", function(s) linked(s) & abs(s$delta_order_min) <= 30, function(s) sum(linked(s)))
  add("Order entry (vancomycin co-initiated within 6 h)", "Vancomycin ordered within 60 min of the beta-lactam order", function(s) linked(s) & abs(s$delta_order_min) <= 60, function(s) sum(linked(s)))
  add("Order entry (vancomycin co-initiated within 6 h)", "Vancomycin ordered before the beta-lactam", function(s) linked(s) & s$delta_order_min < 0, function(s) sum(linked(s)))
  add("Order entry (vancomycin co-initiated within 6 h)", "Same ordering provider", function(s) linked(s) & !is.na(s$bl_provider) & !is.na(s$v_provider) & s$bl_provider == s$v_provider,
      function(s) sum(linked(s) & !is.na(s$bl_provider) & !is.na(s$v_provider)))
  late <- function(s) !is.na(s$h_vanco) & s$h_vanco > 1 & s$h_vanco <= 6
  for (ev in names(EVENT_LABELS_V41))
    add("New event before vancomycin started in (1; 6 h]", EVENT_LABELS_V41[[ev]], function(s) late(s) & s[[ev]] == 1L, function(s) sum(late(s)))
  rbindlist(rows)
}

#' Phrases de synthèse générées depuis la table (texte principal)
vanco_sentences_v41 <- function(tv, vf) {
  co <- vf[!is.na(h_vanco) & h_vanco <= 6 & !is.na(delta_order_min)]
  p30 <- 100 * mean(abs(co$delta_order_min) <= 30); p60 <- 100 * mean(abs(co$delta_order_min) <= 60)
  same_ts <- 100 * mean(vf[!is.na(h_vanco) & h_vanco <= 6, h_vanco == 0])
  late <- vf[!is.na(h_vanco) & h_vanco > 1 & h_vanco <= 6]
  data.table(name = c("pct_order_30", "pct_order_60", "pct_same_timestamp", "n_coinit_linked", "pct_late_new_event"),
             value = c(p30, p60, same_ts, nrow(co), 100 * mean(late$ev_any == 1L)),
             sentence = c(sprintf("%.0f%% of vancomycin co-initiations within 6 h were ordered within 30 min of the beta-lactam order (%.0f%% within 60 min).", p30, p60),
                          "", sprintf("%.0f%% of vancomycin co-initiations within 6 h were administered at the same documented time as the beta-lactam.", same_ts), "",
                          sprintf("Among vancomycin initiations between 1 and 6 h, %.0f%% were preceded by a new event (microbiology result, vasopressor start or ICU transfer).", 100 * mean(late$ev_any == 1L))))
}

# -----------------------------------------------------------------------
# A3 / A4 — landmark et stratégies conjointes
# -----------------------------------------------------------------------
#' Population du landmark à T0 + L h : vivants, sans AKI ni RRT à L ; outcome =
#' première AKI KDIGO stricte dans (T0 + L ; T0 + 7 j] (mêmes critères que
#' 55_ : référence 48 h glissante incluant les valeurs antérieures ; RRT = stade 3)
landmark_v41 <- function(d, master, creat, vf, L, vwin) {
  coh <- master[J(d$hadm_id), .(subject_id, hadm_id, T0, baseline_creat_min7d, aki_d7_v31, rrt_first_h, death_h, dischtime)]
  m <- kdigo_measurements_v31(creat, coh, 7 * 24)
  m[, crit := abs_crit == 1L | rel_crit == 1L]
  early <- m[crit & t <= L, unique(hadm_id)]
  agg <- m[t > L, .(n_post_L = .N, aki_L = as.integer(any(crit))), by = hadm_id]
  x <- merge(coh, agg, by = "hadm_id", all.x = TRUE)
  x[, h_disch := as.numeric(difftime(dischtime, T0, units = "hours"))]
  x[, rrt_L := !is.na(rrt_first_h) & rrt_first_h > L & rrt_first_h <= 168]
  x[, `:=`(excl_aki = hadm_id %in% early, excl_rrt = !is.na(rrt_first_h) & rrt_first_h <= L, excl_death = !is.na(death_h) & death_h <= L)]
  x[, evaluable := (!is.na(n_post_L) & n_post_L > 0) | rrt_L]
  x[, y_L := fifelse(evaluable, as.integer(aki_L %in% 1L | rrt_L), NA_integer_)]
  x <- merge(x, vf[, .(hadm_id, h_vanco)], by = "hadm_id")
  flow <- data.table(landmark_h = L, step = c("Population B", "AKI by landmark", "Kidney replacement therapy by landmark", "Death by landmark",
                                              "Outcome not evaluable after landmark", "Landmark population"),
                     n = c(nrow(x), sum(x$excl_aki), sum(!x$excl_aki & x$excl_rrt), sum(!x$excl_aki & !x$excl_rrt & x$excl_death),
                           sum(!x$excl_aki & !x$excl_rrt & !x$excl_death & !x$evaluable), sum(!x$excl_aki & !x$excl_rrt & !x$excl_death & x$evaluable)))
  x <- x[!excl_aki & !excl_rrt & !excl_death & evaluable]
  x[, vanco := as.integer(!is.na(h_vanco) & h_vanco <= vwin)]
  out <- merge(d, x[, .(hadm_id, y_L, vanco, aki_d7_v31_check = aki_d7_v31)], by = "hadm_id")
  out[, group := factor(fifelse(treatment == "PTZ", fifelse(vanco == 1L, "ptz_v", "ptz"), fifelse(vanco == 1L, "mero_v", "mero")), levels = names(GROUPS_V41))]
  setkey(out, hadm_id)
  attr(out, "flow") <- flow
  attr(out, "concordance") <- out[, .(n = .N, n_mismatch_vs_primary = sum(y_L != aki_d7_v31_check, na.rm = TRUE))]
  out
}

.fold_by_id_v41 <- function(id, strata, K, seed) {
  u <- unique(data.table(id = id, s = strata), by = "id"); set.seed(seed)
  u[, f := sample(rep(seq_len(K), length.out = .N)), by = s]
  u$f[match(id, u$id)]
}

#' AIPW à 4 bras, cross-fitting K plis : PS multinomial ridge (glmnet, design à
#' splines) ; un SuperLearner d'outcome (mêmes bibliothèques que v4) avec
#' indicatrices de groupe ; optionnellement X-learner par paire (ajusté sur les
#' deux groupes de la paire, prédit sur tous les patients du pli)
crossfit_4arm_v41 <- function(dL, spec, K = 5, seed, xlearner = FALSE, id = dL$hadm_id, sl_lib = SL_LIB_V4) {
  g <- as.integer(dL$group); y <- dL$y_L
  f <- .fold_by_id_v41(id, paste(g, y), K, seed)
  G <- names(GROUPS_V41)
  res <- lapply(seq_len(K), function(k) {
    tr <- which(f != k); te <- which(f == k)
    prep <- prep_fit_v4(dL[tr], spec)
    Xs_tr <- prep_apply_v4(prep, dL[tr]); Xs_te <- prep_apply_v4(prep, dL[te])
    Xr_tr <- prep_apply_v4(prep, dL[tr], splines = FALSE); Xr_te <- prep_apply_v4(prep, dL[te], splines = FALSE)
    set.seed(seed + k)
    cvm <- glmnet::cv.glmnet(Xs_tr, factor(G[g[tr]], levels = G), family = "multinomial", alpha = 0, nfolds = 5)
    p <- stats::predict(cvm, Xs_te, s = "lambda.min", type = "response")[, G, 1]
    dum <- function(gg) { m <- sapply(G[-2], function(l) as.integer(gg == l)); colnames(m) <- paste0("G_", G[-2]); m }
    q <- SuperLearner::SuperLearner(y[tr], data.frame(dum(G[g[tr]]), Xr_tr), family = stats::binomial(), SL.library = sl_lib, cvControl = list(V = 5))
    mu <- sapply(G, function(l) .clip01(as.vector(stats::predict(q, data.frame(dum(rep(l, length(te))), Xr_te), onlySL = TRUE)$pred)))
    out <- data.table(row = te, group = g[te], y = y[te], fold = k)
    out[, paste0("p_", G) := as.data.table(matrix(p, ncol = 4))]
    out[, paste0("mu_", G) := as.data.table(matrix(mu, ncol = 4))]
    if (xlearner) for (pr in list(c("ptz_v", "mero_v"), c("ptz", "mero"))) {
      trp <- tr[G[g[tr]] %in% pr]
      x <- fit_predict_v4(dL, spec, trp, te, "y_L", "x_learner", extra = character(0), seed = seed + 100 * k + match(pr[1], G))
      out[, paste0("xmu_", pr) := list(x$mu1_x_learner, x$mu0_x_learner)]
    }
    out
  })
  rbindlist(res)[order(row)]
}

#' Scores AIPW multi-bras, risques standardisés, contrastes et interaction (IC IF)
contrasts_4arm_v41 <- function(cf, mu_prefix = "mu_") {
  G <- names(GROUPS_V41)
  phi <- sapply(G, function(l) { p <- pmin(pmax(cf[[paste0("p_", l)]], PS_CLIP_V4[1]), PS_CLIP_V4[2]); m <- cf[[paste0(mu_prefix, l)]]
    m + (G[cf$group] == l) * (cf$y - m) / p })
  n <- nrow(phi)
  ctr <- list(ptzv_vs_merov = phi[, "ptz_v"] - phi[, "mero_v"], ptz_vs_mero = phi[, "ptz"] - phi[, "mero"])
  ctr$interaction <- ctr$ptzv_vs_merov - ctr$ptz_vs_mero
  est <- rbindlist(lapply(names(ctr), function(cn) { s <- ctr[[cn]]; se <- stats::sd(s) / sqrt(n)
    data.table(contrast = cn, rd = mean(s), se = se, rd_lo = mean(s) - 1.96 * se, rd_hi = mean(s) + 1.96 * se, mde = 2.80 * se) }))
  attr(est, "risks") <- colMeans(phi)
  est
}

#' Positivité par groupe (PS multinomial hors pli)
positivity_4arm_v41 <- function(cf) {
  G <- names(GROUPS_V41)
  rbindlist(lapply(seq_along(G), function(j) { p <- cf[[paste0("p_", G[j])]]; mem <- cf$group == j
    w <- 1 / pmax(p[mem], PS_CLIP_V4[1])
    data.table(group = G[j], label = GROUPS_V41[[j]], n = sum(mem), events = sum(cf$y[mem]), mean_ps = mean(p), min_ps_members = min(p[mem]),
               pct_ps_below_clip_all = 100 * mean(p < PS_CLIP_V4[1]), pct_ps_below_clip_members = 100 * mean(p[mem] < PS_CLIP_V4[1]),
               ess = sum(w)^2 / sum(w^2)) }))
}

#' Bootstrap patient des contrastes AIPW à 4 bras (nuisances ré-ajustées).
#' Bibliothèque allégée (glm, glmnet) : le SuperLearner complet coûte ~4 min par
#' réplique, au-delà du seuil de 3 h pour B = 500 (plan Q10)
SL_LIB_BOOT_V41 <- c("SL.glm", "SL.glmnet")
bootstrap_4arm_v41 <- function(dL, spec, B, seed, cores, sl_lib = SL_LIB_BOOT_V41) {
  one <- function(b) tryCatch({
    set.seed(seed + b); ii <- sample.int(nrow(dL), replace = TRUE)
    db <- dL[ii]; idb <- dL$hadm_id[ii]
    cfb <- crossfit_4arm_v41(db, spec, seed = seed + 100000 + b, id = idb, sl_lib = sl_lib)
    contrasts_4arm_v41(cfb)$rd
  }, error = function(e) rep(NA_real_, 3))
  r <- parallel::mclapply(seq_len(B), one, mc.cores = cores, mc.preschedule = FALSE)
  m <- do.call(rbind, lapply(r, function(x) if (is.numeric(x) && length(x) == 3) x else rep(NA_real_, 3)))
  colnames(m) <- c("ptzv_vs_merov", "ptz_vs_mero", "interaction"); m
}

#' Lignes results_master d'une analyse conjointe
joint_rows_v41 <- function(dL, est, estimator) {
  G <- names(GROUPS_V41); n_g <- table(factor(as.integer(dL$group), levels = 1:4)); e_g <- tapply(dL$y_L, factor(as.integer(dL$group), levels = 1:4), sum)
  pairs <- list(ptzv_vs_merov = c(1, 3), ptz_vs_mero = c(2, 4), interaction = c(NA, NA))
  rk <- attr(est, "risks")
  rbindlist(lapply(seq_len(nrow(est)), function(i) { r <- est[i]; pr <- pairs[[r$contrast]]
    data.table(n = if (is.na(pr[1])) nrow(dL) else sum(n_g[pr]), n_ptz = if (is.na(pr[1])) sum(n_g[1:2]) else n_g[[pr[1]]],
               n_mero = if (is.na(pr[1])) sum(n_g[3:4]) else n_g[[pr[2]]], events_ptz = if (is.na(pr[1])) sum(e_g[1:2]) else e_g[[pr[1]]],
               events_mero = if (is.na(pr[1])) sum(e_g[3:4]) else e_g[[pr[2]]],
               crude_risk_ptz = if (is.na(pr[1])) NA_real_ else e_g[[pr[1]]] / n_g[[pr[1]]], crude_risk_mero = if (is.na(pr[1])) NA_real_ else e_g[[pr[2]]] / n_g[[pr[2]]],
               risk_ptz = if (is.na(pr[1])) NA_real_ else rk[[pr[1]]], risk_mero = if (is.na(pr[1])) NA_real_ else rk[[pr[2]]],
               rd = r$rd, rd_lo = r$rd_lo, rd_hi = r$rd_hi, se = r$se, rr = NA_real_, rr_lo = NA_real_, rr_hi = NA_real_, estimator = estimator, contrast = r$contrast) }))
}

#' A4(ii) — ajustement naïf sur la co-initiation de vancomycine (variable
#' post-T0 traitée comme une covariable de base ; comparaison seulement)
naive_vanco_adjusted_v41 <- function(d, spec, selected, seed) {
  old <- COVARIATES_V4; on.exit(COVARIATES_V4 <<- old, add = TRUE)
  COVARIATES_V4 <<- rbind(old, .cv("vanco_coinit_0_6h", "Vancomycin co-initiated within 6 h of T0 (post-T0)", "[T0; T0+6 h]", "bin", "post"))
  sp <- rbind(spec, data.table(var = "vanco_coinit_0_6h", label = "Vancomycin co-initiated within 6 h of T0 (post-T0)", pct_missing = 0,
                               pct_missing_ptz = 0, pct_missing_meropenem = 0, decision = "kept: complete"), fill = TRUE)
  cf <- crossfit_v4(d, sp, seq_len(nrow(d)), "aki_d7_v31", selected, extra = character(0), seed = seed)
  estimates_from_preds_v4(cf, as.integer(d$aki_d7_v31[cf$row]), selected)
}

# -----------------------------------------------------------------------
# A2 — DAG (deux scénarios)
# -----------------------------------------------------------------------
fig_vanco_dag_v41 <- function() {
  node <- function(p, lab, x, y, fill) data.table(panel = p, lab = lab, x = x, y = y, fill = fill)
  P <- c(a = "(a) Vancomycin decided with the beta-lactam at T0", b = "(b) Vancomycin added after T0 in response to the clinical course")
  nd <- rbind(node(P[["a"]], "Confounders at T0\n(severity, indication)", 0, 1, "c"), node(P[["a"]], "Beta-lactam\n(PTZ or meropenem)", 1, 1.6, "a"),
              node(P[["a"]], "Vancomycin\nwithin 6 h", 1, 0.4, "v"), node(P[["a"]], "AKI by day 7", 2, 1, "y"),
              node(P[["b"]], "Confounders at T0\n(severity, indication)", 0, 1, "c"), node(P[["b"]], "Beta-lactam\n(PTZ or meropenem)", 0.8, 1.6, "a"),
              node(P[["b"]], "Clinical course\nafter T0 (L)", 1.4, 1, "l"), node(P[["b"]], "Vancomycin\nadded later", 1.4, 0.4, "v"),
              node(P[["b"]], "AKI by day 7", 2.2, 1, "y"))
  ed <- function(p, x, y, xend, yend, lt = "solid") data.table(panel = p, x = x, y = y, xend = xend, yend = yend, lt = lt)
  sh <- 0.2
  e <- rbind(ed(P[["a"]], 0 + sh, 1.1, 0.72, 1.5), ed(P[["a"]], 0 + sh, 0.9, 1 - sh, 0.45), ed(P[["a"]], 1 + sh, 1.55, 2 - sh, 1.08),
             ed(P[["a"]], 1 + sh, 0.45, 2 - sh, 0.92), ed(P[["a"]], 0 + sh, 1, 2 - sh, 1),
             ed(P[["b"]], 0 + sh, 1.1, 0.52, 1.5), ed(P[["b"]], 0.8 + sh * 0.6, 1.5, 1.4 - sh * 0.6, 1.1), ed(P[["b"]], 0 + sh, 0.95, 1.4 - sh, 1),
             ed(P[["b"]], 1.4, 0.88, 1.4, 0.52), ed(P[["b"]], 1.4 + sh, 0.45, 2.2 - sh, 0.92), ed(P[["b"]], 0.8 + sh, 1.6, 2.2 - sh, 1.1),
             ed(P[["b"]], 1.4 + sh, 1, 2.2 - sh, 1), ed(P[["b"]], 0 + sh, 0.9, 1.4 - sh, 0.42, "dashed"))
  cap <- data.table(panel = P, x = 1.1, y = -0.25, lab = c(
    "Vancomycin is a component of the treatment strategy.\nValid: intention-to-treat (strategy as delivered) and joint strategies with a 6-h grace period.\nNaive adjustment for vancomycin changes the estimand (it is not confounding control).",
    "Vancomycin is a post-treatment variable, possibly a mediator of the beta-lactam effect.\nValid: intention-to-treat only. Joint strategies would require adjustment for L (not measured here).\nNaive adjustment for vancomycin is biased (conditions on a mediator / collider)."))
  ggplot() + geom_segment(data = e, aes(x, y, xend = xend, yend = yend, linetype = lt), arrow = grid::arrow(length = grid::unit(2, "mm"), type = "closed"),
                          colour = "grey35", linewidth = 0.4) +
    geom_label(data = nd, aes(x, y, label = lab, fill = fill), size = 2.6, linewidth = 0.3, lineheight = 0.9) +
    geom_text(data = cap, aes(x, y, label = lab), size = 2.3, lineheight = 0.95, vjust = 1) +
    scale_fill_manual(values = c(c = "grey90", a = "#D9EFEC", v = "#FBE5CC", y = "grey90", l = "#F2F2F2"), guide = "none") +
    scale_linetype_identity() + facet_wrap(~panel, ncol = 1) + coord_cartesian(xlim = c(-0.35, 2.55), ylim = c(-0.95, 1.85)) +
    theme_void(base_size = 8) + theme(strip.text = element_text(face = "bold", hjust = 0, size = 8))
}
DAG_LEGEND_V41 <- "Dashed arrow in (b): vancomycin added after T0 on the basis of information already available at T0 (a variant of scenario a). The analyses valid under each scenario are listed below each graph."

# -----------------------------------------------------------------------
# A5 — Formulation (Table 1, méthodes) : « left to the clinician » supprimé
# -----------------------------------------------------------------------
VANCO_STRATEGY_TEXT_V41 <- paste(
  "Vancomycin was not part of the eligibility or assignment. Its co-initiation within 6 h of T0 was considered a component of the treatment strategy as delivered in practice;",
  "in population B, no patient received vancomycin in the 48 h before T0. Because co-initiation could differ between arms, we estimated the effect under joint strategies",
  "with a 6-h grace period (PTZ with vs without vancomycin, meropenem with vs without vancomycin).")

target_trial_table_v41 <- function(spec) {
  t1 <- target_trial_table_v4(spec)
  t1[Component == "Treatment strategies", `:=`(
    `Hypothetical target trial` = paste("Initiation of intravenous piperacillin-tazobactam (PTZ) versus intravenous meropenem. Vancomycin is not part of eligibility or assignment;",
                                        "its co-initiation is a component of each strategy as delivered in practice. Exploratory joint strategies: each beta-lactam with versus without vancomycin started within a 6-h grace period."),
    `Emulation in MIMIC-IV` = paste("Arm defined by the first study drug administered. Vancomycin co-initiated in [T0; T0 + 6 h] is part of the strategy, described by arm (timing and order entry, eTable A1)",
                                    "and not adjusted for in the primary analysis (it is post-T0). Joint strategies emulated with a landmark at T0 + 6 h (grace period; eTable A2).",
                                    "Subsequent switches and stops are ignored (intention to treat); per-protocol analysis with artificial censoring and inverse-probability-of-censoring weights in the supplement."))]
  stopifnot(!any(grepl("left to the clinician", unlist(t1))))
  t1
}
