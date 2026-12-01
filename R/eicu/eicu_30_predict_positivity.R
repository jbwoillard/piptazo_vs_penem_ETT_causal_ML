# =============================================================================
# eicu_30_predict_positivity.R — Phase 3 : prédictions des modèles gelés dans
#   eICU, nuisance PS (cross-fitting groupé par hôpital), positivité et balance
#   (docs/eicu_plan.md, Phase 3). Aucun outcome.
# =============================================================================

#' Charge un modèle gelé après vérification de son SHA-256 (journalisée)
load_frozen_eicu <- function(name) {
  f <- FROZEN_REL(paste0(name, ".rds"))   # chemin relatif à OUTPUT_DIR, tel qu'enregistré dans SHA256SUMS.csv
  ref <- fread(OUT(FROZEN_REL("SHA256SUMS.csv")))[file == f, sha256]
  obs <- sha256_file(OUT(f))
  if (length(ref) != 1 || obs != ref) stop("[eicu] frozen model hash mismatch: ", f)
  log_e("model_freeze.log", "USED | ", f, " | sha256=", obs, " | identical to creation")
  readRDS(OUT(f))
}

#' % de valeurs eICU hors du support MIMIC (min-max des valeurs observées), par covariable
out_of_support_eicu <- function(de, dm, vars) {
  ty <- setNames(COVARIATES_V4$type, COVARIATES_V4$var)
  rbindlist(lapply(vars, function(v) {
    if (ty[[v]] != "cont") return(data.table(var = v, pct_below = NA_real_, pct_above = NA_real_, pct_outside = NA_real_))
    r <- range(dm[[v]], na.rm = TRUE); x <- de[[v]]; x <- x[!is.na(x)]
    data.table(var = v, pct_below = 100 * mean(x < r[1]), pct_above = 100 * mean(x > r[2]), pct_outside = 100 * mean(x < r[1] | x > r[2]))
  }))
}

#' Matrice de design eICU pour les nuisances : covariables harmonisées (schéma
#' MIMIC : médianes, indicateurs) + variables propres à eICU (indicatrices, « missing » explicite)
design_eicu <- function(de, spec_h, splines = FALSE, extra = TRUE) {
  prep <- prep_fit_v4(de, spec_h)
  X <- prep_apply_v4(prep, de, splines = splines)
  if (!extra) return(X)
  cat_vars <- c("numbedscategory", "teachingstatus", "region", "unittype", "unitadmitsource")
  E <- do.call(cbind, lapply(cat_vars, function(v) {
    z <- fifelse(is.na(de[[v]]) | de[[v]] == "", "missing", as.character(de[[v]]))
    lv <- sort(unique(z)); lv <- lv[-1]
    m <- vapply(lv, function(l) as.numeric(z == l), numeric(length(z))); m <- matrix(m, nrow = length(z))
    colnames(m) <- paste0(v, "_", gsub("[^A-Za-z0-9]", "", lv)); m }))
  cbind(X, E, log_h_icu_to_T0 = de$log_h_icu_to_T0)
}

#' Plis groupés par hôpital (K plis d'hôpitaux, seed fixe)
hospital_folds_eicu <- function(hosp, K = 5, seed = SEED_EICU) {
  set.seed(seed); u <- unique(hosp); f <- setNames(sample(rep(seq_len(K), length.out = length(u))), u)
  unname(f[as.character(hosp)])
}

#' PS eICU hors pli : SuperLearner (glm, glmnet, ranger ; SAP) et ridge (diagnostic)
ps_eicu <- function(X, w, folds, seed = SEED_EICU) {
  e_sl <- e_ridge <- numeric(length(w))
  for (k in sort(unique(folds))) {
    tr <- folds != k
    set.seed(seed + k)
    sl <- SuperLearner::SuperLearner(w[tr], as.data.frame(X[tr, ]), family = stats::binomial(), SL.library = SL_LIB_V4, cvControl = list(V = 5))
    e_sl[!tr] <- as.vector(stats::predict(sl, as.data.frame(X[!tr, ]), onlySL = TRUE)$pred)
    cv <- glmnet::cv.glmnet(X[tr, ], w[tr], family = "binomial", alpha = 0, nfolds = 5)
    e_ridge[!tr] <- as.vector(stats::predict(cv, X[!tr, ], s = "lambda.min", type = "response"))
  }
  data.table(e_sl = e_sl, e_ridge = e_ridge)
}

auc_eicu <- function(p, y) { r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
ess_eicu <- function(w) sum(w)^2 / sum(w^2)

#' Balance : SMD et ratios de variance (termes du design + carrés des continues)
love_data_eicu <- function(X, w, weights, cont_cols) {
  Z <- scale(X[, cont_cols, drop = FALSE]); colnames(Z) <- paste0(cont_cols, "^2")
  XX <- cbind(X, Z^2); in_model <- c(rep(TRUE, ncol(X)), rep(FALSE, ncol(Z)))
  wvar <- function(x, ww) { m <- sum(ww * x) / sum(ww); sum(ww * (x - m)^2) / sum(ww) }
  rbindlist(lapply(seq_len(ncol(XX)), function(j) { x <- XX[, j]; binary <- all(x %in% c(0, 1))
    rbindlist(lapply(names(weights), function(nm) { ww <- weights[[nm]]
      data.table(term = colnames(XX)[j], in_model = in_model[j], binary = binary, weighting = nm, smd = .smd_v4(x, w, ww),
                 variance_ratio = if (binary) NA_real_ else wvar(x[w == 1], ww[w == 1]) / wvar(x[w == 0], ww[w == 0])) })) }))
}

fig_tau_overlay_eicu <- function(tau_e, tau_m) {
  x <- rbind(data.table(db = "eICU (frozen model)", tau = tau_e), data.table(db = "MIMIC-IV (out-of-fold)", tau = tau_m))
  ggplot(x, aes(100 * tau, fill = db)) + geom_histogram(aes(y = after_stat(density)), bins = 60, alpha = 0.55, position = "identity", colour = NA) +
    geom_vline(xintercept = 0, linewidth = 0.3) + scale_fill_manual(values = c(`eICU (frozen model)` = "#B2182B", `MIMIC-IV (out-of-fold)` = "#2166AC"), name = NULL) +
    labs(x = "Predicted individualized effect, percentage points (PTZ minus meropenem)", y = "Density") + theme_v4()
}

fig_ps_mirror_eicu <- function(e, w, lab) {
  br <- seq(0, 1, by = 0.02)
  h <- rbindlist(lapply(c(1, 0), function(a) { hh <- graphics::hist(e[w == a], breaks = br, plot = FALSE)
    data.table(mid = hh$mids, count = hh$counts, treatment = if (a == 1) "PTZ" else "meropenem") }))
  h[, y := fifelse(treatment == "PTZ", count, -count)]
  ggplot(h, aes(mid, y, fill = treatment)) + geom_col(width = 0.02, colour = NA) + geom_hline(yintercept = 0, linewidth = 0.3) +
    scale_fill_manual(values = c(PTZ = COL_PTZ_V4, meropenem = COL_MERO_V4), labels = c(PTZ = "Piperacillin-tazobactam", meropenem = "Meropenem"), name = NULL) +
    scale_y_continuous(labels = abs) + labs(x = "Propensity score (probability of receiving piperacillin-tazobactam)", y = "Patients", subtitle = lab) + theme_v4()
}

fig_mero_by_hospital_eicu <- function(hm) {
  ggplot(hm, aes(100 * pct_mero)) + geom_histogram(binwidth = 2.5, fill = "grey45", colour = "white") +
    labs(x = "Meropenem initiators in the hospital, % of eligible initiators", y = "Hospitals") + theme_v4()
}
