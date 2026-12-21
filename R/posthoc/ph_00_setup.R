# =============================================================================
# ph_00_setup.R — Analyses post hoc (hors SAP) demandées pendant la rédaction
#   : chemins, graines, hashes, règles de diffusion
# =============================================================================
# Aucune analyse existante n'est modifiée : les fonctions v4 / v4.1 / eICU sont
# sourcées telles quelles et réutilisées ; les sorties vont dans output_posthoc/.

OUT_PH <- OUT("output_posthoc")
for (d in file.path(OUT_PH, c("", "figures", "logs", "reps", "cache"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
FIG_PH <- function(f) file.path(OUT_PH, "figures", f)
LOG_PH <- function(f) file.path(OUT_PH, "logs", f)
CACHE_PH <- function(f) file.path(OUT_PH, "cache", f)   # objets agrégés intermédiaires (aucune donnée patient)

SEED_PH_PLASMODE <- 20261218L        # graine de base ; réplicat r du scénario s : base + 1000 * s + r
SEED_PH_TRANSPORT <- 20261219L
B_PH_TRANSPORT <- 200L
SMALL_CELL_PH <- 10L

log_ph <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(...))
  cat(line, "\n", file = LOG_PH("posthoc.log"), append = TRUE); message(line)
}

# -----------------------------------------------------------------------
# Hashes : analyses existantes et modèle figé (avant / après)
# -----------------------------------------------------------------------
HASHED_PATHS_PH <- c(OUT("output_v4.1/results"), OUT("output_v4.1/tables"), OUT("output_v4/results"), OUT("output_eicu/results"), OUT("output_eicu/tables"),
                     OUT("models_frozen"), OUT("data_eicu/eicu_primary_scores.rds"), OUT("data_eicu/eicu_predictions.rds"), OUT("data_eicu/outcomes_locked.rds"),
                     OUT("data_eicu/covariates_eicu.rds"), OUT("output_v4/derived_data/full_crossfit_predictions_v4.rds"), OUT("output_v4/derived_data/covariates_B_v4.rds"))
hash_snapshot_ph <- function(paths = HASHED_PATHS_PH) {
  files <- unlist(lapply(paths, function(p) if (dir.exists(p)) list.files(p, full.names = TRUE, recursive = TRUE) else p))
  files <- sort(files[file.exists(files)])
  data.table(file = files, sha256 = vapply(files, sha256_file, character(1)), bytes = file.size(files))
}

# -----------------------------------------------------------------------
# Diffusion : agrégats seulement, aucune cellule < 10 patients
# -----------------------------------------------------------------------
#' Pourcentage avec son numérateur : "< 10" si 1 <= numérateur < 10 (ou complément < 10)
pct_cell_ph <- function(k, n, digits = 1) {
  if (n < SMALL_CELL_PH) return("< 10")
  if (k > 0 && k < SMALL_CELL_PH) return(sprintf("< %s (fewer than 10 patients)", formatC(100 * SMALL_CELL_PH / n, format = "f", digits = digits)))
  if (n - k > 0 && n - k < SMALL_CELL_PH) return(sprintf("> %s (fewer than 10 patients without)", formatC(100 * (n - SMALL_CELL_PH) / n, format = "f", digits = digits)))
  formatC(100 * k / n, format = "f", digits = digits)
}
#' Médiane [IQR] : supprimée si moins de 10 patients
med_iqr_ph <- function(x, digits = 1) {
  x <- x[!is.na(x)]; if (length(x) < SMALL_CELL_PH) return("< 10")
  q <- stats::quantile(x, c(.5, .25, .75), names = FALSE)
  sprintf("%s [%s; %s]", formatC(q[1], format = "f", digits = digits), formatC(q[2], format = "f", digits = digits), formatC(q[3], format = "f", digits = digits))
}
#' Histogramme agrégé : comptes par classe ; classes de 1 à 9 patients masquées (NA)
hist_counts_ph <- function(x, breaks, group = NULL) {
  h <- graphics::hist(pmin(pmax(x, min(breaks)), max(breaks)), breaks = breaks, plot = FALSE)
  out <- data.table(lo = head(breaks, -1), hi = breaks[-1], mid = h$mids, count = h$counts)
  out[count > 0 & count < SMALL_CELL_PH, count := NA_integer_]
  if (!is.null(group)) out[, group := group]
  out[]
}

wilson_ph <- function(k, n, z = 1.96) {
  if (n == 0) return(c(NA_real_, NA_real_))
  p <- k / n; den <- 1 + z^2 / n; c0 <- (p + z^2 / (2 * n)) / den; h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  c(c0 - h, c0 + h)
}

kish_ess_ph <- function(w) sum(w)^2 / sum(w^2)
wsmd_ph <- function(x, s, w = rep(1, length(x))) {   # SMD source (s = 0, pondérée) vs cible (s = 1, non pondérée)
  m1 <- mean(x[s == 1]); v1 <- stats::var(x[s == 1])
  ws <- w[s == 0]; xs <- x[s == 0]; m0 <- sum(ws * xs) / sum(ws); v0 <- sum(ws * (xs - m0)^2) / sum(ws)
  sdp <- sqrt((v1 + stats::var(xs)) / 2); if (sdp == 0) return(0); (m0 - m1) / sdp
}

#' Statut QA : PASS / FAIL à partir de la colonne logique ok
qa_status <- function(qa) {
  qa <- data.table::copy(qa); qa[, status := data.table::fifelse(!is.na(ok) & ok, "PASS", "FAIL")]
  qa[, .(check, status, details)]
}
