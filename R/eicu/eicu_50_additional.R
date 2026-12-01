# =============================================================================
# eicu_50_additional.R — Phase 5 : analyses additionnelles, hors SAP
#   (docs/eicu_plan.md, Phase 5 ; SAP v0.2 section C). Inférence groupée par
#   hôpital pour eICU ; MIMIC = patients indépendants.
# =============================================================================

cluster_se_eicu <- function(phi, cl) { n <- length(phi); sqrt(sum(tapply(phi - mean(phi), cl, sum)^2)) / n }

# --- 5.1 Generic ML inference (version scores doublement robustes) ------------
# Le package GenericML exige des PS dans [0,05 ; 0,95] (méthode conçue pour les
# essais randomisés) ; ici le PTZ domine largement les initiations. Implémentation sur scores
# DR (Semenova & Chernozhukov 2021) avec l'inférence par découpages répétés de
# Chernozhukov, Demirer, Duflo & Fernández-Val : proxy S(X) appris sur la moitié
# auxiliaire, BLP / GATES / CLAN sur la moitié principale (SE groupées par
# hôpital), agrégation par médianes, p-valeur ajustée = min(1, 2 x médiane).
.proxy_fit <- function(learner, Z, g, Znew, seed) {
  if (learner == "lasso") { set.seed(seed); cv <- glmnet::cv.glmnet(Z, g, alpha = 1, nfolds = 5); return(as.vector(stats::predict(cv, Znew, s = "lambda.min"))) }
  stats::predict(ranger::ranger(x = Z, y = g, num.trees = 300, min.node.size = 50, seed = seed, num.threads = 1), Znew)$predictions
}
genericml_dr_eicu <- function(Z, gamma, cl, clan_vars, splits = 100, cores = 8L, seed = SEED_EICU, learners = c("lasso", "random_forest")) {
  one <- function(s) {
    set.seed(seed + s); u <- unique(cl); aux_cl <- sample(u, length(u) %/% 2); aux <- cl %in% aux_cl   # découpage par hôpital
    if (length(u) < 4) { aux <- seq_along(gamma) %in% sample(length(gamma), length(gamma) %/% 2) }
    m <- !aux
    rbindlist(lapply(learners, function(l) {
      S <- .proxy_fit(l, Z[aux, , drop = FALSE], gamma[aux], Z[m, , drop = FALSE], seed + 1000 * s)
      gm <- gamma[m]; cm <- cl[m]; Sc <- S - mean(S)
      if (stats::sd(S) < 1e-8) return(data.table(term = "BLP_HET", estimate = NA_real_, se = NA_real_, learner = l, split = s, lambda = 0))   # proxy constant : aucune hétérogénéité captée
      f <- stats::lm(gm ~ Sc); ct <- lmtest::coeftest(f, vcov. = sandwich::vcovCL(f, cluster = cm))
      q <- cut(S, unique(stats::quantile(S, 0:5 / 5)), include.lowest = TRUE, labels = FALSE)
      ga <- rbindlist(lapply(sort(unique(q)), function(k) { ss <- q == k; se <- cluster_se_eicu(gm[ss], cm[ss]); data.table(term = paste0("GATES_", k), estimate = mean(gm[ss]), se = se) }))
      top <- q == max(q); bot <- q == min(q)
      dif <- ga[term == paste0("GATES_", max(q)), estimate] - ga[term == "GATES_1", estimate]
      dse <- sqrt(ga[term == paste0("GATES_", max(q)), se]^2 + ga[term == "GATES_1", se]^2)
      cla <- rbindlist(lapply(clan_vars, function(v) { x <- Z[m, v]; a <- x[top]; b <- x[bot]
        data.table(term = paste0("CLAN_", v), estimate = mean(a) - mean(b), se = sqrt(stats::var(a) / length(a) + stats::var(b) / length(b))) }))
      lam <- ct[2, 1]^2 * stats::var(S)
      rbind(data.table(term = c("BLP_ATE", "BLP_HET"), estimate = ct[, 1], se = ct[, 2]), ga, data.table(term = "GATES_top_minus_bottom", estimate = dif, se = dse), cla)[
        , `:=`(learner = l, split = s, lambda = lam)]
    }))
  }
  r <- rbindlist(parallel::mclapply(seq_len(splits), one, mc.cores = cores, mc.preschedule = TRUE))
  r[, `:=`(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se, p = 2 * stats::pnorm(-abs(estimate / se)))]
  best <- r[term == "BLP_HET", .(lambda = stats::median(lambda)), by = learner][which.max(lambda), learner]
  agg <- r[!is.na(estimate), .(estimate = stats::median(estimate), lo = stats::median(lo), hi = stats::median(hi), p_adjusted = min(1, 2 * stats::median(p)), splits = .N), by = .(learner, term)]
  agg <- merge(agg, r[term == "BLP_HET", .(pct_constant_proxy = 100 * mean(is.na(estimate))), by = learner], by = "learner")
  list(raw = r, agg = agg, best = best)
}

# --- 5.2 PATH : quartiles de risque de base ---------------------------------
path_quartiles_eicu <- function(phi1, phi0, risk, cl, label) {
  q <- cut(risk, stats::quantile(risk, 0:4 / 4), include.lowest = TRUE, labels = FALSE); g <- phi1 - phi0
  tab <- rbindlist(lapply(1:4, function(k) { s <- q == k; m1 <- mean(phi1[s]); m0 <- mean(phi0[s])
    se <- cluster_se_eicu(g[s], cl[s]); sl <- cluster_se_eicu((phi1[s] - m1) / m1 - (phi0[s] - m0) / m0, cl[s])
    data.table(analysis = label, quartile = k, n = sum(s), mean_baseline_risk = mean(risk[s]), risk_ptz = m1, risk_mero = m0, rd = m1 - m0,
               rd_lo = m1 - m0 - 1.96 * se, rd_hi = m1 - m0 + 1.96 * se, rr = m1 / m0, rr_lo = exp(log(m1 / m0) - 1.96 * sl), rr_hi = exp(log(m1 / m0) + 1.96 * sl)) }))
  f <- stats::lm(g ~ q); ct <- lmtest::coeftest(f, vcov. = sandwich::vcovCL(f, cluster = cl))
  attr(tab, "trend") <- data.table(analysis = label, slope_per_quartile = ct[2, 1], lo = ct[2, 1] - 1.96 * ct[2, 2], hi = ct[2, 1] + 1.96 * ct[2, 2], p_trend = ct[2, 4])
  tab
}

# --- 5.3 Courbe d'effet selon l'eGFR (DR-learner) --------------------------
egfr_curve_eicu <- function(gamma, egfr, cl, label, B = 200, seed = SEED_EICU) {
  ok <- !is.na(egfr); g <- gamma[ok]; x <- pmin(egfr[ok], 150); c2 <- cl[ok]
  grid <- seq(stats::quantile(x, .02), stats::quantile(x, .98), length.out = 50)
  kn <- stats::quantile(x, c(.25, .5, .75)); bk <- range(x)
  fitc <- function(ii) { f <- stats::lm(g[ii] ~ splines::ns(x[ii], knots = kn, Boundary.knots = bk)); as.vector(cbind(1, splines::ns(grid, knots = kn, Boundary.knots = bk)) %*% stats::coef(f)) }
  est <- fitc(seq_along(g)); set.seed(seed); u <- unique(c2); idx <- split(seq_along(g), c2)
  bt <- vapply(seq_len(B), function(b) fitc(unlist(idx[as.character(sample(u, replace = TRUE))], use.names = FALSE)), numeric(length(grid)))
  data.table(analysis = label, egfr = grid, estimate = est, lo = apply(bt, 1, stats::quantile, .025, na.rm = TRUE), hi = apply(bt, 1, stats::quantile, .975, na.rm = TRUE))
}

# --- 5.4 Vancomycine : stratégies conjointes (landmark T0 + 6 h) ------------
vanco_landmark_eicu <- function(d, orders, L = 6) {
  v <- merge(orders[drug_class == "vancomycin", .(patientunitstayid, drugstartoffset)], d[, .(patientunitstayid, t0)], by = "patientunitstayid")
  v <- v[drugstartoffset >= t0 & drugstartoffset <= t0 + L * 60, unique(patientunitstayid)]
  x <- copy(d)[(is.na(t_first_aki_h) | t_first_aki_h > L) & follow_up_h > L & !is.na(aki_icu7)]
  x[, `:=`(vanco = as.integer(patientunitstayid %in% v), y_L = aki_icu7, hadm_id = patientunitstayid)]
  x[, group := factor(fifelse(treatment == "PTZ", fifelse(vanco == 1L, "ptz_v", "ptz"), fifelse(vanco == 1L, "mero_v", "mero")), levels = names(GROUPS_V41))]
  x[]
}
contrasts_4arm_cluster_eicu <- function(cf, cl) {
  G <- names(GROUPS_V41)
  phi <- sapply(G, function(l) { p <- pmin(pmax(cf[[paste0("p_", l)]], PS_CLIP_V4[1]), PS_CLIP_V4[2]); m <- cf[[paste0("mu_", l)]]; m + (G[cf$group] == l) * (cf$y - m) / p })
  ctr <- list(ptzv_vs_merov = phi[, "ptz_v"] - phi[, "mero_v"], ptz_vs_mero = phi[, "ptz"] - phi[, "mero"])
  ctr$interaction <- ctr$ptzv_vs_merov - ctr$ptz_vs_mero
  rbindlist(lapply(names(ctr), function(cn) { s <- ctr[[cn]]; se <- cluster_se_eicu(s, cl)
    data.table(contrast = cn, rd = mean(s), rd_lo = mean(s) - 1.96 * se, rd_hi = mean(s) + 1.96 * se, se = se, mde = 2.8 * se) }))
}

# --- 5.5 Base poolée : policytree (évaluation hors hôpital), BCF -------------
policy_eval_eicu <- function(X, phi1, phi0, cl, folds, depth = 2, split_step = 100, min_node = 200) {
  Gm <- cbind(meropenem = -phi0, PTZ = -phi1)   # récompense = - risque d'AKI
  act <- integer(nrow(X))
  for (k in sort(unique(folds))) { tr <- folds != k
    t <- policytree::policy_tree(X[tr, , drop = FALSE], Gm[tr, ], depth = depth, split.step = split_step, min.node.size = min_node)
    act[!tr] <- stats::predict(t, X[!tr, , drop = FALSE]) }
  rew <- ifelse(act == 1L, Gm[, 1], Gm[, 2])
  gain <- rew - Gm[, 2]; se <- cluster_se_eicu(gain, cl)          # vs « PTZ pour tous » (reflète surtout l'effet moyen)
  gm <- rew - Gm[, 1]; sem <- cluster_se_eicu(gm, cl)             # vs « méropénème pour tous » (bénéfice propre à l'hétérogénéité)
  full <- policytree::policy_tree(X, Gm, depth = depth, split.step = split_step, min.node.size = min_node)
  list(summary = data.table(pct_assigned_meropenem = 100 * mean(act == 1L), gain_vs_all_ptz = mean(gain), lo = mean(gain) - 1.96 * se, hi = mean(gain) + 1.96 * se,
                            gain_vs_all_meropenem = mean(gm), lo_vs_mero = mean(gm) - 1.96 * sem, hi_vs_mero = mean(gm) + 1.96 * sem),
       tree = full, tree_text = paste(utils::capture.output(print(full)), collapse = "\n"))
}

bcf_subgroups_eicu <- function(y, w, X, pihat, groups, nburn = 500, nsim = 500, seed = SEED_EICU) {
  td <- file.path(tempdir(), "bcf_pool"); dir.create(td, showWarnings = FALSE)
  f <- bcf::bcf(y, w, X, X, pihat, nburn = nburn, nsim = nsim, n_chains = 1, n_threads = 4, random_seed = seed, no_output = TRUE,
                save_tree_directory = td, log_file = file.path(td, "bcf.log"), verbose = FALSE)
  tau <- f$tau   # nsim x n
  out <- rbindlist(lapply(names(groups), function(gn) { g <- groups[[gn]]
    rbindlist(lapply(sort(unique(g[!is.na(g)])), function(lv) { s <- which(g == lv); draws <- rowMeans(tau[, s, drop = FALSE])
      data.table(subgroup = gn, level = as.character(lv), n = length(s), posterior_mean = mean(draws), lo = stats::quantile(draws, .025), hi = stats::quantile(draws, .975)) })) }))
  unlink(td, recursive = TRUE); out
}

# --- 5.6 Hétérogénéité entre hôpitaux -----------------------------------------
hospital_meta_eicu <- function(sc, min_per_arm = 20) {
  h <- sc[, .(n = .N, n_ptz = sum(treatment == "PTZ"), n_mero = sum(treatment == "meropenem"), yi = mean(gamma), sei = stats::sd(gamma) / sqrt(.N)), by = hospitalid]
  h <- h[n_ptz >= min_per_arm & n_mero >= min_per_arm]
  if (nrow(h) < 3) return(list(hosp = h, meta = NULL))
  m <- metafor::rma(yi = h$yi, sei = h$sei, method = "REML")
  list(hosp = h, meta = data.table(k = m$k, estimate = as.numeric(m$b), lo = m$ci.lb, hi = m$ci.ub, tau2 = m$tau2, I2 = m$I2, Q_p = m$QEp))
}
group_effects_eicu <- function(gamma, g, cl, label) rbindlist(lapply(sort(unique(g[!is.na(g)])), function(lv) { s <- g == lv & !is.na(g)
  se <- cluster_se_eicu(gamma[s], cl[s]); data.table(grouping = label, level = as.character(lv), n = sum(s), rd = mean(gamma[s]), lo = mean(gamma[s]) - 1.96 * se, hi = mean(gamma[s]) + 1.96 * se) }))

# --- Figure 4 : PATH, eGFR, CLAN ------------------------------------------------
fig4_eicu <- function(path, curves, clan) {
  pa <- ggplot(path, aes(factor(quartile), 100 * rd, colour = analysis)) + geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_errorbar(aes(ymin = 100 * rd_lo, ymax = 100 * rd_hi), width = 0.2, position = position_dodge(width = 0.5)) + geom_point(size = 2.2, position = position_dodge(width = 0.5)) +
    scale_colour_manual(values = c(eICU = "#B2182B", `MIMIC-IV` = "#2166AC"), name = NULL) +
    labs(x = "Quartile of baseline AKI risk (frozen model, under meropenem)", y = "Doubly robust effect,\npercentage points (95% CI)", tag = "A") + theme_v4()
  pb <- ggplot(curves, aes(egfr, 100 * estimate, colour = analysis, fill = analysis)) + geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.6) +
    scale_colour_manual(values = c(eICU = "#B2182B", `MIMIC-IV` = "#2166AC", Pooled = "grey30"), name = NULL) +
    scale_fill_manual(values = c(eICU = "#B2182B", `MIMIC-IV` = "#2166AC", Pooled = "grey30"), name = NULL) +
    labs(x = "Baseline eGFR, mL/min/1.73 m2", y = "Doubly robust effect,\npercentage points (95% band)", tag = "B") + theme_v4()
  pc <- ggplot(clan, aes(estimate, label)) + geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, orientation = "y") + geom_point(size = 2) +
    labs(x = "Difference between the 20% most and least affected (CLAN, eICU)", y = NULL, tag = "C") + theme_v4()
  patchwork::wrap_plots(pa, pb, pc, ncol = 3, widths = c(1, 1, 1.1))
}
