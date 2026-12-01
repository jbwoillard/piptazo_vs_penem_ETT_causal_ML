# =============================================================================
# eicu_41_analysis.R — Phase 4 : analyses du SAP (effet moyen, validation de
#   l'hétérogénéité) et HTE interne eICU (additionnelle) ; inférence groupée
#   par hôpital (SAP v0.2 B3-B4)
# =============================================================================

#' Indicatrices d'hôpital
hospital_dummies_eicu <- function(h) { H <- stats::model.matrix(~ factor(h) - 1); colnames(H) <- paste0("hosp_", levels(factor(h))); H }

#' Plis stratifiés sur traitement x outcome (nuisances, SAP v0.2 B4)
strat_folds_eicu <- function(w, y, K = 5, seed = SEED_EICU) {
  set.seed(seed); f <- integer(length(w)); st <- paste(w, fcoalesce(as.character(y), "na"))
  for (s in split(seq_along(w), st)) f[s] <- sample(rep(seq_len(K), length.out = length(s))); f
}

#' AIPW cross-fitté : PS et outcome SuperLearner (glm, glmnet, ranger) avec
#' indicatrices d'hôpital ; renvoie les scores par patient
aipw_eicu <- function(X, w, y, folds, seed = SEED_EICU, family = stats::binomial(), e_fixed = NULL, cores = as.integer(Sys.getenv("EICU_CORES", "5"))) {
  n <- length(y)
  one <- function(k) {   # un pli : graine fixée par pli (résultat indépendant du parallélisme)
    tr <- folds != k; te <- !tr
    set.seed(seed + k)
    q <- SuperLearner::SuperLearner(y[tr], data.frame(W = w[tr], X[tr, , drop = FALSE]), family = family, SL.library = SL_LIB_EICU, cvControl = list(V = 5))
    pr <- function(a) as.vector(stats::predict(q, data.frame(W = rep(a, sum(te)), X[te, , drop = FALSE]), onlySL = TRUE)$pred)
    e <- if (is.null(e_fixed)) {
      g <- SuperLearner::SuperLearner(w[tr], data.frame(X[tr, , drop = FALSE]), family = stats::binomial(), SL.library = SL_LIB_EICU, cvControl = list(V = 5))
      as.vector(stats::predict(g, data.frame(X[te, , drop = FALSE]), onlySL = TRUE)$pred) } else NA_real_
    data.table(row = which(te), mu1 = pr(1), mu0 = pr(0), e = e)
  }
  r <- rbindlist(parallel::mclapply(sort(unique(folds)), one, mc.cores = cores, mc.preschedule = FALSE))[order(row)]
  mu0 <- r$mu0; mu1 <- r$mu1; e <- if (!is.null(e_fixed)) e_fixed else r$e
  if (identical(family$family, "binomial")) { mu0 <- .clip01(mu0); mu1 <- .clip01(mu1) }
  ec <- pmin(pmax(e, PS_CLIP_V4[1]), PS_CLIP_V4[2])
  phi1 <- mu1 + w * (y - mu1) / ec; phi0 <- mu0 + (1 - w) * (y - mu0) / (1 - ec)
  data.table(mu0 = mu0, mu1 = mu1, e = e, phi1 = phi1, phi0 = phi0, gamma = phi1 - phi0)
}

# ranger à un fil par processus (plis en parallèle) ; même bibliothèque que v4 (glm, glmnet, ranger)
SL.ranger.1 <- function(...) SuperLearner::SL.ranger(..., num.threads = 1)
SL_LIB_EICU <- c("SL.glm", "SL.glmnet", "SL.ranger.1")

#' Estimation à partir des scores, IC par IF robuste aux grappes et bootstrap de grappes (scores fixés)
ate_from_scores_eicu <- function(sc, y, w, cl, B = 1000, seed = SEED_EICU, binary = TRUE) {
  n <- nrow(sc); m1 <- mean(sc$phi1); m0 <- mean(sc$phi0); rd <- m1 - m0
  cse <- function(phi) sqrt(sum(tapply(phi - mean(phi), cl, sum)^2)) / n
  se <- cse(sc$gamma)
  set.seed(seed); u <- unique(cl); idx <- split(seq_len(n), cl)
  bt <- vapply(seq_len(B), function(b) { s <- unlist(idx[as.character(sample(u, replace = TRUE))], use.names = FALSE); mean(sc$gamma[s]) }, numeric(1))
  out <- data.table(n = n, n_ptz = sum(w), n_mero = sum(1 - w), n_hospitals = length(u),
                    events_ptz = if (binary) sum(y[w == 1]) else NA_real_, events_mero = if (binary) sum(y[w == 0]) else NA_real_,
                    crude_risk_ptz = mean(y[w == 1]), crude_risk_mero = mean(y[w == 0]), risk_ptz = m1, risk_mero = m0, rd = rd,
                    rd_lo = rd - 1.96 * se, rd_hi = rd + 1.96 * se, se = se,
                    rd_boot_lo = unname(stats::quantile(bt, .025)), rd_boot_hi = unname(stats::quantile(bt, .975)))
  if (binary) { ifl <- (sc$phi1 - m1) / m1 - (sc$phi0 - m0) / m0; sl <- cse(ifl)
    out[, `:=`(rr = m1 / m0, rr_lo = exp(log(m1 / m0) - 1.96 * sl), rr_hi = exp(log(m1 / m0) + 1.96 * sl))] }
  out[]
}

#' Overlap weighting (PS logistique avec indicatrices d'hôpital), bootstrap de grappes (PS ré-ajusté)
ow_eicu <- function(X, w, y, cl, B = 1000, seed = SEED_EICU) {
  one <- function(ii) { e <- suppressWarnings(stats::glm.fit(cbind(1, X[ii, , drop = FALSE]), w[ii], family = stats::binomial()))$fitted.values
    r <- .ow_rd(y[ii], w[ii], e); r[["mu1"]] - r[["mu0"]] }
  pt <- one(seq_along(y)); set.seed(seed); u <- unique(cl); idx <- split(seq_along(y), cl)
  bt <- vapply(seq_len(B), function(b) tryCatch(one(unlist(idx[as.character(sample(u, replace = TRUE))], use.names = FALSE)), error = function(e) NA_real_), numeric(1))
  data.table(rd = pt, rd_lo = unname(stats::quantile(bt, .025, na.rm = TRUE)), rd_hi = unname(stats::quantile(bt, .975, na.rm = TRUE)), n = length(y))
}

#' IPCW pour la sortie de réa (censure informative) : complets = AKI observée ou suivi complet / décès
aipw_ipcw_eicu <- function(X, w, y, complete, folds, seed = SEED_EICU) {
  n <- length(w); pc <- mu0 <- mu1 <- e <- numeric(n)
  for (k in sort(unique(folds))) {
    tr <- folds != k; te <- !tr; trc <- tr & complete == 1L
    set.seed(seed + k)
    cv <- glmnet::cv.glmnet(cbind(W = w[tr], X[tr, ]), complete[tr], family = "binomial", alpha = 0, nfolds = 5)
    pc[te] <- as.vector(stats::predict(cv, cbind(W = w[te], X[te, ]), s = "lambda.min", type = "response"))
    q <- SuperLearner::SuperLearner(y[trc], data.frame(W = w[trc], X[trc, , drop = FALSE]), family = stats::binomial(), SL.library = SL_LIB_EICU, cvControl = list(V = 5))
    pr <- function(a) as.vector(stats::predict(q, data.frame(W = rep(a, sum(te)), X[te, , drop = FALSE]), onlySL = TRUE)$pred)
    mu1[te] <- .clip01(pr(1)); mu0[te] <- .clip01(pr(0))
    g <- SuperLearner::SuperLearner(w[tr], data.frame(X[tr, , drop = FALSE]), family = stats::binomial(), SL.library = SL_LIB_EICU, cvControl = list(V = 5))
    e[te] <- as.vector(stats::predict(g, data.frame(X[te, , drop = FALSE]), onlySL = TRUE)$pred)
  }
  ec <- pmin(pmax(e, PS_CLIP_V4[1]), PS_CLIP_V4[2]); pcc <- pmax(pc, 0.01); yy <- fcoalesce(as.numeric(y), 0)
  phi1 <- mu1 + complete / pcc * w * (yy - mu1) / ec; phi0 <- mu0 + complete / pcc * (1 - w) * (yy - mu0) / (1 - ec)
  data.table(phi1 = phi1, phi0 = phi0, gamma = phi1 - phi0, p_complete = pc)
}

# -----------------------------------------------------------------------
# Validation de l'hétérogénéité (modèle gelé = score de priorisation)
# -----------------------------------------------------------------------
rate_cluster_eicu <- function(gamma, tau, cl, target, R = 1000, seed = SEED_EICU) {
  set.seed(seed)
  r <- grf::rank_average_treatment_effect.fit(gamma, tau, target = target, R = R, clusters = as.integer(factor(cl)))
  list(estimate = unname(r$estimate), se = unname(r$std.err), toc = as.data.table(r$TOC))
}

c_for_benefit_cluster_eicu <- function(tau, y, w, cl, B = 500, seed = SEED_EICU) {
  p <- .match_pairs_v4(tau, w, seed)
  pred <- (tau[p[, 1]] + tau[p[, 2]]) / 2; obs <- y[p[, 1]] - y[p[, 2]]
  est <- .cindex_pairs(pred, obs)
  pc <- cl[p[, 2]]; u <- unique(pc); idx <- split(seq_along(pc), pc)   # grappe = hôpital du membre méropénème
  set.seed(seed + 1)
  bt <- vapply(seq_len(B), function(b) { s <- unlist(idx[as.character(sample(u, replace = TRUE))], use.names = FALSE); .cindex_pairs(pred[s], obs[s]) }, numeric(1))
  c(estimate = est, lo = unname(stats::quantile(bt, .025, na.rm = TRUE)), hi = unname(stats::quantile(bt, .975, na.rm = TRUE)), n_pairs = length(pred))
}

#' Métriques du SAP pour un score de priorisation donné
hte_validation_eicu <- function(tau, gamma, y, w, cl, label, R = 1000, seed = SEED_EICU) {
  q <- rate_cluster_eicu(gamma, tau, cl, "QINI", R, seed); a <- rate_cluster_eicu(gamma, tau, cl, "AUTOC", R, seed + 1)
  cb <- c_for_benefit_cluster_eicu(tau, y, w, cl, min(R, 500), seed + 2)
  met <- data.table(model = label, metric = c("adjusted_qini", "autoc", "c_for_benefit"),
                    estimate = c(q$estimate, a$estimate, cb[["estimate"]]),
                    lo = c(q$estimate - 1.96 * q$se, a$estimate - 1.96 * a$se, cb[["lo"]]), hi = c(q$estimate + 1.96 * q$se, a$estimate + 1.96 * a$se, cb[["hi"]]),
                    n = length(tau), n_hospitals = uniqueN(cl), ci_method = c(rep("grf RATE, hospital-cluster bootstrap", 2), "pair bootstrap clustered by hospital"))
  list(metrics = met, toc_autoc = a$toc, toc_qini = q$toc)
}

decision_rule_eicu <- function(met) {
  q <- met[metric == "adjusted_qini"]; a <- met[metric == "autoc"]
  pos <- function(r) r$lo > 0; inc0 <- function(r) r$lo <= 0 & r$hi >= 0
  if (pos(q) && pos(a)) "replicated" else if (inc0(q) && inc0(a)) "not replicated" else "inconclusive"
}

#' Calibration : pente/ordonnée (SE robuste aux grappes) ; courbe GAM avec bande par bootstrap de grappes
calibration_eicu <- function(gamma, tau, cl, B = 200, seed = SEED_EICU) {
  f <- stats::lm(gamma ~ tau); ct <- lmtest::coeftest(f, vcov. = sandwich::vcovCL(f, cluster = cl))
  slope <- data.table(term = c("intercept", "slope"), estimate = ct[, 1], se = ct[, 2], lo = ct[, 1] - 1.96 * ct[, 2], hi = ct[, 1] + 1.96 * ct[, 2])
  grid <- seq(stats::quantile(tau, .01), stats::quantile(tau, .99), length.out = 60)
  dd <- data.frame(g = gamma, t = tau)
  fitg <- function(ii) { g <- mgcv::gam(g ~ s(t, k = 8), data = dd[ii, ]); as.vector(stats::predict(g, newdata = data.frame(t = grid))) }
  est <- fitg(seq_along(tau)); set.seed(seed); u <- unique(cl); idx <- split(seq_along(tau), cl)
  bt <- vapply(seq_len(B), function(b) fitg(unlist(idx[as.character(sample(u, replace = TRUE))], use.names = FALSE)), numeric(length(grid)))
  list(slope = slope, curve = data.table(tau = grid, estimate = est, lo = apply(bt, 1, stats::quantile, .025), hi = apply(bt, 1, stats::quantile, .975)))
}

#' GATES : moyenne des scores DR par groupe de τ̂ (seuils gelés MIMIC), IC robustes aux grappes
gates_eicu <- function(gamma, tau, cl, cuts, label) {
  g <- cut(tau, c(-Inf, cuts, Inf), labels = FALSE)
  rbindlist(lapply(sort(unique(g)), function(k) { s <- g == k; phi <- gamma[s]; n <- sum(s)
    se <- sqrt(sum(tapply(phi - mean(phi), cl[s], sum)^2)) / n
    data.table(grouping = label, group = k, n = n, mean_predicted = mean(tau[s]), estimate = mean(phi), lo = mean(phi) - 1.96 * se, hi = mean(phi) + 1.96 * se) }))
}

#' HTE interne eICU (additionnelle) : 5 learners v4, cross-fitting à plis
#' groupés par hôpital (leave-hospitals-out), métriques avec scores DR primaires
internal_hte_eicu <- function(d, spec, gamma, folds, seed = SEED_EICU, cores = 5L) {
  idx <- seq_len(nrow(d))
  run <- function(k) fit_predict_v4(d, spec, idx[folds != k], idx[folds == k], "aki_icu7", names(LEARNERS_V4), extra = character(0), seed = seed + 1000 * k)
  res <- parallel::mclapply(sort(unique(folds)), run, mc.cores = cores, mc.preschedule = FALSE)
  rbindlist(res)[order(row)]
}

#' Figure 3 : A courbe TOC (AUTOC) du modèle gelé ; B calibration continue ; C GATES (tertiles SAP, quintiles)
fig3_eicu <- function(toc, cal, gates) {
  pa <- ggplot(toc, aes(100 * q, 100 * estimate)) + geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_ribbon(aes(ymin = 100 * (estimate - 1.96 * std.err), ymax = 100 * (estimate + 1.96 * std.err)), fill = "grey80") + geom_line(linewidth = 0.6) +
    labs(x = "Patients treated first by predicted harm of PTZ, %", y = "TOC: excess effect in the top q%,\npercentage points (95% CI)", tag = "A") + theme_v4()
  pb <- ggplot(cal, aes(100 * tau, 100 * estimate)) + geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3) + geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), fill = "grey80") + geom_line(linewidth = 0.6) +
    labs(x = "Predicted effect (frozen MIMIC model), percentage points", y = "Observed doubly robust effect,\npercentage points (95% CI)", tag = "B") + theme_v4()
  g <- copy(gates)[, grp := factor(paste(grouping, group), levels = unique(paste(grouping, group)))]
  pc <- ggplot(g, aes(100 * mean_predicted, 100 * estimate, colour = grouping, shape = grouping)) + geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3) +
    geom_hline(yintercept = 0, linewidth = 0.3) + geom_errorbar(aes(ymin = 100 * lo, ymax = 100 * hi), width = 0.6, linewidth = 0.5) + geom_point(size = 2.3) +
    scale_colour_manual(values = c(`Tertiles (SAP)` = "#B2182B", `Quintiles (not in the SAP)` = "grey40"), name = NULL) +
    scale_shape_manual(values = c(`Tertiles (SAP)` = 16, `Quintiles (not in the SAP)` = 1), name = NULL) +
    labs(x = "Mean predicted effect in the group, percentage points", y = "Observed doubly robust effect,\npercentage points (95% CI)", tag = "C") + theme_v4()
  patchwork::wrap_plots(pa, pb, pc, ncol = 3)
}

#' AIPW (indicatrices d'hôpital, plis stratifiés) sur une sous-population ; renvoie estimation et scores
run_ate_eicu <- function(dd, outcome, spec_h, binary = TRUE, label, seed = SEED_EICU, B = 1000) {
  dd <- dd[!is.na(get(outcome))]; w <- as.integer(dd$treatment == "PTZ"); y <- as.numeric(dd[[outcome]])
  X <- cbind(design_eicu(dd, spec_h), hospital_dummies_eicu(dd$hospitalid))
  f <- strat_folds_eicu(w, if (binary) y else NULL, 5, seed)
  sc <- aipw_eicu(X, w, y, f, seed, family = if (binary) stats::binomial() else stats::gaussian())
  est <- ate_from_scores_eicu(sc, y, w, dd$hospitalid, B, seed, binary)[, `:=`(analysis = label, outcome = outcome)]
  list(est = est, sc = cbind(dd[, .(patientunitstayid, hospitalid, treatment)], y = y, sc), w = w, y = y)
}

#' Imputation multiple (mice, pmm) des covariables harmonisées manquantes ;
#' AIPW par imputation ; règles de Rubin (variance intra = IF robuste aux grappes)
mi_ate_eicu <- function(dd, spec_h, harm, m = 20, maxit = 10, seed = SEED_EICU) {
  dd <- dd[!is.na(aki_icu7)]
  vars <- intersect(harm, names(dd)); miss <- vars[vapply(vars, function(v) anyNA(dd[[v]]), logical(1))]
  df <- as.data.frame(dd[, c(vars, "aki_icu7"), with = FALSE]); df$ptz <- as.integer(dd$treatment == "PTZ")
  meth <- mice::make.method(df); meth[setdiff(names(meth), miss)] <- ""; meth[miss] <- "pmm"
  imp <- mice::mice(df, m = m, maxit = maxit, method = meth, seed = seed, printFlag = FALSE)
  spec_nm <- copy(spec_h)[!grepl("^excluded", decision), decision := "kept: complete"]
  per <- lapply(seq_len(m), function(i) {
    ci <- mice::complete(imp, i); x <- copy(dd); for (v in miss) set(x, j = v, value = ci[[v]])
    r <- run_ate_eicu(x, "aki_icu7", spec_nm, TRUE, paste("MI", i), seed + 10 * i, B = 50)
    c(rd = r$est$rd, se = r$est$se) })
  q <- sapply(per, `[[`, "rd"); u <- sapply(per, `[[`, "se")^2
  pr <- rubin_v4(q, u, n_com = nrow(dd) - length(vars))
  data.table(analysis = sprintf("Sensitivity: multiple imputation (m = %d) of %s", m, paste(miss, collapse = ", ")), outcome = "aki_icu7", n = nrow(dd),
             rd = pr[["est"]], rd_lo = pr[["lo"]], rd_hi = pr[["hi"]], se = pr[["se"]], fmi = pr[["fmi"]])
}
