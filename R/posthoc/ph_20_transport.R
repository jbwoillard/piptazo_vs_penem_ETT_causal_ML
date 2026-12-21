# =============================================================================
# ph_20_transport.R — Analyse 2 : transport de l'ATE de MIMIC-IV vers eICU
#   (Dahabreh et al., Stat Med 2020 ; post hoc, hors SAP)
# =============================================================================
# Notation : S = 1 cible (eICU, outcomes non utilisés par l'estimateur),
# S = 0 source (MIMIC). Covariables : les 27 colonnes du modèle figé
# (25 covariables harmonisées + 2 indicateurs de manquants), construites par
# prep_apply_v4() avec le prep du modèle figé (médianes d'imputation du schéma).
#
# Estimateur doublement robuste (Dahabreh et al. 2020, estimateur augmenté
# pour la population cible, échelle de la différence de risque) :
#   psi_a = (1 / n_T) * sum_i [ S_i mu_a(X_i)
#                               + (1 - S_i) 1(A_i = a) w_a(X_i) (Y_i - mu_a(X_i)) ],
#   w_a(X) = [ p(X) / (1 - p(X)) ] / P(A = a | X, S = 0),  p(X) = P(S = 1 | X),
#   ATE_T = psi_1 - psi_0 ; w tronqué au 99e percentile (patients source).
# Pondération seule (IOW x IPW, Hájek) :
#   psi_a = sum_{S=0, A=a} w_a Y / sum_{S=0, A=a} w_a.
# Variance : fonction d'influence empirique (nuisances fixées), robuste aux
# grappes (hôpital pour la cible, patient pour la source) ; contrôle par
# bootstrap (200 réplicats, rééchantillonnage stratifié source / cible, tous
# les modèles ré-ajustés, plis hérités de l'observation d'origine).

#' 27 colonnes harmonisées (prep du modèle figé)
x27_ph <- function(m, newdata) {
  nd <- copy(newdata); for (v in setdiff(m$prep$vars, names(nd))) set(nd, j = v, value = NA)
  X <- prep_apply_v4(m$prep, nd, splines = FALSE); stopifnot(identical(colnames(X), m$features)); X
}

.sl_fit_ph <- function(y, X, seed) { set.seed(seed)
  SuperLearner::SuperLearner(y, as.data.frame(X), family = stats::binomial(), SL.library = SL_LIB_EICU, cvControl = list(V = 5)) }
.sl_pred_ph <- function(f, X) as.vector(stats::predict(f, as.data.frame(X), onlySL = TRUE)$pred)

#' Ajuste toutes les nuisances (cross-fitting 5 plis) pour un échantillon donné.
#' fold_s, fold_m : plis (source : traitement x outcome ; empilé : S) fixés à l'avance.
transport_fit_ph <- function(Xs, a, y, Xt, fold_s, fold_m, seed) {
  ns <- nrow(Xs); nt <- nrow(Xt)
  Z <- rbind(Xs, Xt); S <- c(rep(0L, ns), rep(1L, nt)); p <- numeric(ns + nt)
  for (k in 1:5) { tr <- fold_m != k; f <- .sl_fit_ph(S[tr], Z[tr, , drop = FALSE], seed + k); p[!tr] <- .sl_pred_ph(f, Z[!tr, , drop = FALSE]) }
  mu1 <- mu0 <- e <- numeric(ns); t1 <- t0 <- matrix(NA_real_, nt, 5)
  for (k in 1:5) {
    tr <- fold_s != k; te <- !tr
    q <- .sl_fit_ph(y[tr], data.frame(W = a[tr], Xs[tr, , drop = FALSE]), seed + 10 + k)
    pr <- function(aa, XX) .clip01(.sl_pred_ph(q, data.frame(W = rep(aa, nrow(XX)), XX)))
    mu1[te] <- pr(1, Xs[te, , drop = FALSE]); mu0[te] <- pr(0, Xs[te, , drop = FALSE])
    t1[, k] <- pr(1, Xt); t0[, k] <- pr(0, Xt)
    g <- .sl_fit_ph(a[tr], Xs[tr, , drop = FALSE], seed + 20 + k); e[te] <- .sl_pred_ph(g, Xs[te, , drop = FALSE])
  }
  list(p = p, S = S, mu1 = mu1, mu0 = mu0, e = e, mu1_t = rowMeans(t1), mu0_t = rowMeans(t0))
}

#' Estimations (DR et IOW, avec et sans troncature) à partir des nuisances
transport_estimates_ph <- function(fit, a, y, cl_s, cl_t, trunc_q = 0.99) {
  ns <- length(a); nt <- length(fit$mu1_t); n <- ns + nt
  ps <- fit$p[seq_len(ns)]; ps <- pmin(pmax(ps, 1e-6), 1 - 1e-6)
  odds <- ps / (1 - ps); ec <- pmin(pmax(fit$e, PS_CLIP_V4[1]), PS_CLIP_V4[2])
  w_raw <- odds / ifelse(a == 1, ec, 1 - ec)
  cap <- stats::quantile(w_raw, trunc_q, names = FALSE); w_tr <- pmin(w_raw, cap)
  cl <- c(paste0("s", cl_s), paste0("t", cl_t))
  cse <- function(IF) sqrt(sum(tapply(IF, cl, sum)^2)) / n
  one <- function(w, label_w) {
    # DR (Dahabreh 2020)
    phi <- c(a * w * (y - fit$mu1) - (1 - a) * w * (y - fit$mu0), fit$mu1_t - fit$mu0_t)
    It <- c(rep(0, ns), rep(1, nt)); psi <- sum(phi) / nt
    IF <- (phi - It * psi) * n / nt
    dr <- data.table(estimator = "DR (augmented, Dahabreh 2020)", weights = label_w, ate = psi, se = cse(IF),
                     risk_ptz = (sum(a * w * (y - fit$mu1)) + sum(fit$mu1_t)) / nt, risk_mero = (sum((1 - a) * w * (y - fit$mu0)) + sum(fit$mu0_t)) / nt)
    # IOW x IPW (Hájek)
    m1 <- sum(a * w * y) / sum(a * w); m0 <- sum((1 - a) * w * y) / sum((1 - a) * w)
    IF1 <- c(a * w * (y - m1) / (sum(a * w) / n), rep(0, nt)); IF0 <- c((1 - a) * w * (y - m0) / (sum((1 - a) * w) / n), rep(0, nt))
    iow <- data.table(estimator = "IOW x IPW (weighting only, Hajek)", weights = label_w, ate = m1 - m0, se = cse(IF1 - IF0), risk_ptz = m1, risk_mero = m0)
    rbind(dr, iow)
  }
  est <- rbind(one(w_tr, sprintf("truncated at P%d", round(100 * trunc_q))), one(w_raw, "untruncated"))
  est[, `:=`(lo = ate - 1.96 * se, hi = ate + 1.96 * se)]
  list(est = est, w_raw = w_raw, w_tr = w_tr, cap = cap, odds = odds, ps = ps)
}

#' Plis fixés (source : traitement x outcome ; empilé : S)
transport_folds_ph <- function(a, y, nt, seed) {
  list(s = strat_folds_eicu(a, y, 5, seed), m = strat_folds_eicu(c(rep(0L, length(a)), rep(1L, nt)), NULL, 5, seed + 1))
}

#' Une source : estimations, bootstrap, diagnostics (agrégats seulement)
transport_source_ph <- function(label, Xs, a, y, id_s, Xt, hosp_t, B, seed, workers) {
  ns <- nrow(Xs); nt <- nrow(Xt)
  fo <- transport_folds_ph(a, y, nt, seed)
  fit <- transport_fit_ph(Xs, a, y, Xt, fo$s, fo$m, seed)
  te <- transport_estimates_ph(fit, a, y, id_s, hosp_t)
  # bootstrap stratifié source / cible ; plis hérités de l'observation d'origine
  one_b <- function(b) {
    RNGkind("L'Ecuyer-CMRG"); set.seed(seed + 1000L + b)
    is <- sample.int(ns, ns, replace = TRUE); it <- sample.int(nt, nt, replace = TRUE)
    fb <- transport_fit_ph(Xs[is, , drop = FALSE], a[is], y[is], Xt[it, , drop = FALSE], fo$s[is], c(fo$m[is], fo$m[ns + it]), seed + 1000L + b)
    eb <- transport_estimates_ph(fb, a[is], y[is], seq_len(ns), hosp_t[it])$est
    eb[, b := b]
  }
  t0 <- Sys.time()
  future::plan(future::multicore, workers = workers); on.exit(future::plan(future::sequential), add = TRUE)
  bt <- rbindlist(furrr::future_map(seq_len(B), function(b) tryCatch(one_b(b), error = function(e) NULL), .options = furrr::furrr_options(seed = NULL, scheduling = 1)))
  log_ph(sprintf("transport %s: %d/%d bootstrap replicates (%.1f min)", label, uniqueN(bt$b), B, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  bci <- bt[, .(boot_lo = stats::quantile(ate, .025, names = FALSE), boot_hi = stats::quantile(ate, .975, names = FALSE), boot_sd = stats::sd(ate), n_boot = .N), by = .(estimator, weights)]
  est <- merge(te$est, bci, by = c("estimator", "weights"), sort = FALSE)[, source := label]
  # diagnostics
  auc <- auc_eicu(fit$p, fit$S)
  Z <- rbind(Xs, Xt); S <- fit$S
  smd_un <- vapply(seq_len(ncol(Z)), function(j) wsmd_ph(Z[, j], S), numeric(1))
  smd_w <- vapply(seq_len(ncol(Z)), function(j) wsmd_ph(Z[, j], S, c(te$odds, rep(1, nt))), numeric(1))
  sm <- data.table(term = colnames(Z), smd_unweighted = smd_un, smd_iow = smd_w)
  qs <- c(.01, .25, .5, .75, .99)
  wq <- rbind(data.table(weights = "untruncated", t(stats::quantile(te$w_raw, qs, names = FALSE)), max = max(te$w_raw)),
              data.table(weights = "truncated at P99", t(stats::quantile(te$w_tr, qs, names = FALSE)), max = max(te$w_tr)))
  setnames(wq, paste0("V", 1:5), c("P1", "P25", "P50", "P75", "P99"))
  ess <- c(untruncated = kish_ess_ph(te$w_raw), truncated = kish_ess_ph(te$w_tr), iow_only = kish_ess_ph(te$odds))
  diag <- data.table(source = label, n_source = ns, n_target = nt, membership_auc = auc,
                     pct_scores_outside_001_099 = 100 * mean(fit$p < .01 | fit$p > .99),
                     pct_scores_outside_source = 100 * mean(fit$p[S == 0] < .01 | fit$p[S == 0] > .99),
                     pct_scores_outside_target = 100 * mean(fit$p[S == 1] < .01 | fit$p[S == 1] > .99),
                     pct_weights_truncated = 100 * mean(te$w_raw > te$cap), truncation_cap = te$cap,
                     ess_truncated = ess[["truncated"]], ess_truncated_pct = 100 * ess[["truncated"]] / ns,
                     ess_untruncated = ess[["untruncated"]], ess_untruncated_pct = 100 * ess[["untruncated"]] / ns,
                     ess_iow_only = ess[["iow_only"]], ess_iow_only_pct = 100 * ess[["iow_only"]] / ns,
                     max_abs_smd_unweighted = max(abs(smd_un)), max_abs_smd_iow = max(abs(smd_w)))
  br <- seq(0, 1, by = 0.02)
  hist <- rbind(hist_counts_ph(fit$p[S == 0], br, "MIMIC-IV (source)"), hist_counts_ph(fit$p[S == 1], br, "eICU (target)"))[, source := label]
  whist <- hist_counts_ph(log10(te$w_raw), seq(floor(min(log10(te$w_raw))), ceiling(max(log10(te$w_raw))), by = 0.1), "untruncated")[, source := label]
  list(est = est, diag = diag, smd = sm[, source := label], wq = wq[, source := label], hist = hist, whist = whist, boot = bt[, source := label])
}

#' Lignes de référence (b), (c) et (d) : AIPW SuperLearner existant (aipw_eicu) sur les 27 colonnes
reference_ate_ph <- function(X, a, y, cl, label, B, seed) {
  f <- strat_folds_eicu(a, y, 5, seed)
  sc <- aipw_eicu(X, a, y, f, seed)
  ate_from_scores_eicu(sc, y, a, cl, B, seed)[, `:=`(analysis = label)]
}

fig_transport_ph <- function(hist, whist, diag) {
  h <- copy(hist)[, y := fifelse(group == "eICU (target)", count, -count)]
  h[, panel := factor(source, levels = unique(source))]
  pa <- ggplot(h[!is.na(y)], aes(mid, y, fill = group)) + geom_col(width = 0.02, colour = NA) + geom_hline(yintercept = 0, linewidth = 0.3) +
    facet_wrap(~ panel, ncol = 1, scales = "free_y") + scale_y_continuous(labels = abs) +
    scale_fill_manual(values = c(`eICU (target)` = "#B2182B", `MIMIC-IV (source)` = "#2166AC"), name = NULL) +
    labs(x = "Membership score P(eICU | 27 harmonized columns), out-of-fold", y = "Patients", tag = "A") + theme_v4() + theme(legend.position = "bottom")
  pb <- ggplot(whist[!is.na(count)], aes(mid, count)) + geom_col(width = 0.1, fill = "grey45", colour = NA) +
    geom_vline(data = diag, aes(xintercept = log10(truncation_cap)), linetype = 2, colour = "#B2182B") +
    facet_wrap(~ factor(source, levels = unique(diag$source)), ncol = 1, scales = "free_y") +
    labs(x = "Transport weight (inverse odds x inverse PS), log10 scale; dashed line = P99 truncation", y = "Source patients", tag = "B") + theme_v4()
  patchwork::wrap_plots(pa, pb, ncol = 2)
}

#' Tableau 2 : lignes de référence (a)-(d), puis estimations transportées
table2_transport_ph <- function(ref, R) {
  r1 <- ref[, .(row, estimate = analysis, source = NA_character_, estimator = "AIPW SuperLearner (not transported)", weights = NA_character_, n,
               ate, lo, hi, boot_lo, boot_hi, ci_boot = "scores fixed (existing) or hospital/patient-cluster bootstrap of fixed scores",
               ess = NA_real_, ess_pct = NA_real_, max_abs_smd_weighted = NA_real_, weight_p99 = NA_real_, weight_max = NA_real_, n_boot_impossible = NA_integer_)]
  # réplicats bootstrap hors de [-1 ; 1] (différence de risques impossible) : signalés, IC percentile non affiché
  imp <- R$boot[, .(n_boot_impossible = sum(abs(ate) > 1)), by = .(source, estimator, weights)]
  tr <- rbindlist(lapply(list(R$B, R$I), function(x) {
    e <- copy(x$est); d <- x$diag
    e[, `:=`(ess = fifelse(estimator %like% "^DR|^IOW", fifelse(weights == "untruncated", d$ess_untruncated, d$ess_truncated), NA_real_))]
    e[, ess_pct := 100 * ess / d$n_source]
    wq <- x$wq
    e[, `:=`(weight_p99 = fifelse(weights == "untruncated", wq[weights == "untruncated", P99], wq[weights != "untruncated", P99]),
             weight_max = fifelse(weights == "untruncated", wq[weights == "untruncated", max], wq[weights != "untruncated", max]),
             max_abs_smd_weighted = d$max_abs_smd_iow, n = d$n_source + d$n_target)]
    e[, .(row = "transported", estimate = paste0(source, " transported to eICU: ", estimator, ", weights ", weights), source, estimator, weights, n,
          ate, lo, hi, boot_lo, boot_hi, ci_boot = sprintf("stratified bootstrap, all models refitted (%d replicates)", n_boot),
          ess, ess_pct, max_abs_smd_weighted, weight_p99, weight_max)]
  }))
  tr[imp, n_boot_impossible := i.n_boot_impossible, on = c("source", "estimator", "weights")]
  rbind(r1, tr, use.names = TRUE)
}

#' Phrase de lecture (générée, sans surinterprétation)
reading_transport_ph <- function(t2, diagB, diagI) {
  g <- function(pat, col = "ate") t2[grepl(pat, estimate, fixed = TRUE)][[col]][1]
  b27 <- g("(b) MIMIC-IV population B, not transported"); bt <- t2[source %like% "population B" & estimator %like% "^DR" & weights %like% "truncated at", ate][1]
  e27 <- g("(d) eICU observed, 27 harmonized"); it <- t2[source %like% "in ICU" & estimator %like% "^DR" & weights %like% "truncated at", ate][1]
  sprintf(paste("Transporting the population B effect to the eICU case-mix changed it from %+.1f (not transported, same 27 columns) to %+.1f percentage points (doubly robust, P99-truncated weights);",
                "transporting the effect estimated in MIMIC-IV ICU patients with the ICU-censored outcome gave %+.1f, against %+.1f observed in eICU with the same 27 columns.",
                "These comparisons assume that the 27 harmonized columns capture every effect modifier whose distribution differs between the databases; the membership model separated the databases (AUC %.2f and %.2f), so the weights were extreme and the effective sample sizes small (%.0f and %.0f source patients after truncation)."),
          100 * b27, 100 * bt, 100 * it, 100 * e27, diagB$membership_auc, diagI$membership_auc, diagB$ess_truncated, diagI$ess_truncated)
}
