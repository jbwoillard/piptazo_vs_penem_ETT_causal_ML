# =============================================================================
# v4_00_setup.R — Paramètres, chemins, dépendances v3 et garde du jeu de test
#   (docs/v4_focus_plan.md §3)
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(glmnet); library(SuperLearner) })   # SuperLearner : ses fonctions (screen.All, SL.*) sont cherchées dans l environnement attaché
PKG_AVAILABLE <- function(p) isTRUE(requireNamespace(p, quietly = TRUE))

SEED_V4 <- 42L
source("R/paths.R")   # config/paths.yml or MIMIC_DIR / MIMIC_ED_DIR / EICU_DIR / OUTPUT_DIR
OUT_V4 <- OUT(Sys.getenv("V4_OUT", "output_v4"))
for (d in c("derived_data", "tables", "figures", "results", "logs"))
  dir.create(file.path(OUT_V4, d), recursive = TRUE, showWarnings = FALSE)
DRYRUN_V4 <- Sys.getenv("V4_DRYRUN") == "1"   # essai à blanc : faux « test » tiré dans la dérivation
if (DRYRUN_V4 && basename(OUT_V4) == "output_v4") stop("[v4] V4_DRYRUN=1 exige V4_OUT différent de output_v4")
DERIN_V4 <- function(f) file.path(OUT("output_v4"), "derived_data", f)   # entrées des phases précédentes (toujours output_v4)
TAB_V4 <- function(f) file.path(OUT_V4, "tables", f)
DER_V4 <- function(f) file.path(OUT_V4, "derived_data", f)
FIG_V4 <- function(f) file.path(OUT_V4, "figures", f)
LOG_V4 <- function(f) file.path(OUT_V4, "logs", f)

MIMIC_V4 <- function(module, table) normalizePath(file.path(MIMIC_DIR(), module, paste0(table, ".csv.gz")))

# Entrées gelées (lecture seule), produites par run_upstream.R
MASTER_V32_PATH <- UPSTREAM("master_v32.rds")
ABX_V31_PATH    <- UPSTREAM("abx_administered_v31.rds")
LABS_V31_PATH   <- UPSTREAM("labs_long_v31.rds")
CREAT_PATH      <- UPSTREAM("creatinine_all.rds")

# Code v3 réutilisé (fonctions uniquement, rien n'est exécuté au chargement)
for (f in c("R/upstream/53_extract_v3.1.R",          # .duckdb_window_query, PHYSIO_RANGES_V31, .in_range
            "R/upstream/55_outcomes_v3.1.R",         # KDIGO stricte (testée)
            "R/upstream/57_antipseudo_cohort_v3.1.R" # EMAR_ADMIN_EVENTS_V31
            )) source(f)

#' Journal horodaté (une ligne par événement)
log_v4 <- function(file, ...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(...))
  cat(line, "\n", file = LOG_V4(file), append = TRUE)
  message(line)
}

#' Seul accès autorisé aux outcomes du jeu de test. En mode primaire, un
#' second accès pour la même population lève une erreur (journal horodaté).
get_test_outcomes <- function(dt, test_ids, outcome, population, purpose, primary = TRUE) {
  lf <- LOG_V4("test_set_access.log")
  key <- paste0("PRIMARY|", population)
  if (primary && file.exists(lf) && any(grepl(key, readLines(lf), fixed = TRUE)))
    stop("[v4] le jeu de test de la population ", population, " a déjà été utilisé en mode primaire")
  ids_hash <- digest_ids_v4(test_ids)
  log_v4("test_set_access.log", if (primary) key else paste0("SECONDARY|", population),
         " | outcome=", outcome, " | n=", length(test_ids), " | ids_md5=", ids_hash,
         " | purpose=", purpose, " | caller=", paste(deparse(sys.call(-1)), collapse = ""))
  dt[J(test_ids), c("hadm_id", "treatment", outcome), with = FALSE]
}

digest_ids_v4 <- function(ids) {
  f <- tempfile(); writeLines(as.character(sort(ids)), f)
  unname(tools::md5sum(f))
}
