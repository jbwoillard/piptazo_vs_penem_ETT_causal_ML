# =============================================================================
# v41_00_setup.R — Paramètres v4.1 (docs/v4.1_plan.md §1) : sorties
#   output_v4.1/, entrées figées output_v4/, garde du jeu de test,
#   results_master_v4.1 = lignes v4 recopiées telles quelles + lignes nouvelles
# =============================================================================
# Sourcé APRÈS R/v4/* avec V4_OUT=output_v4.1 : TAB_V4/DER_V4/FIG_V4/LOG_V4
# écrivent dans output_v4.1, DERIN_V4 lit toujours output_v4/derived_data.
stopifnot(basename(OUT_V4) == "output_v4.1")

RM_V4_PATH <- file.path(OUT("output_v4"), "results", "results_master_v4.rds")
RM_V41_PATH <- file.path(OUT_V4, "results", "results_master_v4.1.rds")
TEST_LOG_V4_PATH <- file.path(OUT("output_v4"), "logs", "test_set_access.log")

# Les extractions v4 déjà en cache sont relues dans output_v4 (pas de ré-extraction)
.cache_v4 <- function(name, expr) {
  for (p in c(DERIN_V4(name), DER_V4(name))) if (file.exists(p)) { message("[v41] cache ", p); return(readRDS(p)) }
  t0 <- Sys.time(); x <- expr; saveRDS(x, DER_V4(name))
  message(sprintf("[v41] %s : %d lignes (%.1f min)", name, nrow(x), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  x
}

# v4.1 ne relit jamais le jeu de test (prompt v4.1 ; plan Q5)
get_test_outcomes <- function(...) stop("[v4.1] accès au jeu de test interdit : les nouvelles analyses se font sur la cohorte entière")

#' Réutilisation descriptive des résultats déjà lus du test (D1) : journal séparé
log_test_reuse_v41 <- function(purpose)
  log_v4("test_reuse.log", "DESCRIPTIVE|B | source=output_v4/derived_data/test_per_patient_v4.rds | md5=",
         unname(tools::md5sum(DERIN_V4("test_per_patient_v4.rds"))), " | no new access, no model fitted on test outcomes | purpose=", purpose)

#' results_master v4.1 : initialisé par copie des lignes v4, puis enrichi
rm_load_v41 <- function() if (file.exists(RM_V41_PATH)) readRDS(RM_V41_PATH) else readRDS(RM_V4_PATH)
rm_save_v41 <- function(rm) {
  saveRDS(rm, RM_V41_PATH); fwrite(rm, sub("\\.rds$", ".csv", RM_V41_PATH))
}
#' QA : lignes v4 inchangées (primaire compris) et journal d'accès au test inchangé
qa_primary_untouched_v41 <- function(rm) {
  v4 <- readRDS(RM_V4_PATH)
  same <- isTRUE(all.equal(v4, rm[analysis_id %in% v4$analysis_id][match(v4$analysis_id, analysis_id)], check.attributes = FALSE))
  acc <- readLines(TEST_LOG_V4_PATH)
  rbind(data.table(check = "results_master: every v4 row (primary included) identical in v4.1", ok = same, details = sprintf("%d v4 rows", nrow(v4))),
        data.table(check = "Test set not re-read: v4 access log unchanged (1 primary + 2 secondary lines), no v4.1 access log",
                   ok = length(acc) == 3L && sum(grepl("PRIMARY|B", acc, fixed = TRUE)) == 1L && !file.exists(LOG_V4("test_set_access.log")),
                   details = sprintf("%d lines; md5 %s", length(acc), unname(tools::md5sum(TEST_LOG_V4_PATH)))))
}
