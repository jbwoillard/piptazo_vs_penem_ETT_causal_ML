# =============================================================================
# eicu_00_setup.R — Paramètres, chemins et garde d'aveugle à l'outcome
#   (docs/eicu_plan.md §1, §0.3)
# =============================================================================
suppressPackageStartupMessages({ library(data.table) })

SEED_EICU <- 42L
source("R/paths.R")   # config/paths.yml or EICU_DIR / OUTPUT_DIR
OUT_EICU <- OUT("output_eicu")
for (d in c(file.path(OUT_EICU, c("tables", "figures", "logs", "results")), OUT("data_eicu"), FROZEN_DIR))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
TAB_E <- function(f) file.path(OUT_EICU, "tables", f)
FIG_E <- function(f) file.path(OUT_EICU, "figures", f)
LOG_E <- function(f) file.path(OUT_EICU, "logs", f)
DAT_E <- function(f) file.path(OUT("data_eicu"), f)
EICU_FILE <- function(table) normalizePath(file.path(EICU_DIR(), paste0(table, ".csv.gz")))

log_e <- function(file, ...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(...))
  cat(line, "\n", file = LOG_E(file), append = TRUE); message(line)
}

# -----------------------------------------------------------------------
# Aveugle à l'outcome (Phases 0-3) : toute requête passe par eicu_query(),
# qui refuse les colonnes d'outcome. Le laboratoire n'est lu qu'avec un
# filtre labresultoffset <= T0 écrit dans le SQL (vérifié ici).
# -----------------------------------------------------------------------
OUTCOME_COLUMNS_EICU <- c("hospitaldischargestatus", "hospitaldischargeoffset", "hospitaldischargelocation", "hospitaldischargetime24",
                          "unitdischargestatus", "unitdischargelocation", "actualicumortality", "actualhospitalmortality",
                          "actualiculos", "actualhospitallos", "unabridgedunitlos", "unabridgedhosplos", "actualventdays",
                          "unabridgedactualventdays", "diedinhospital", "dialysistotal", "dischargelocation", "dischargeweight")
EICU_UNLOCKED <- function() Sys.getenv("EICU_UNLOCK") == "1" && file.exists(LOG_E("unblinding_log.txt"))

.duck_con <- function() {
  con <- duckdb::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  DBI::dbExecute(con, "SET threads TO 8"); con
}

#' Requête DuckDB gardée. `tables` : noms des tables eICU référencés sous la
#' forme {table} dans le SQL (remplacés par read_csv_auto). `lab_pre_t0` : la
#' requête lit `lab` et contient un filtre explicite sur T0.
eicu_query <- function(sql, register = list(), lab_pre_t0 = FALSE) {
  low <- tolower(sql)
  if (!EICU_UNLOCKED()) {
    hit <- OUTCOME_COLUMNS_EICU[vapply(OUTCOME_COLUMNS_EICU, function(c) grepl(paste0("\\b", c, "\\b"), low), logical(1))]
    if (length(hit)) stop("[eicu] blinded phase: outcome column(s) requested: ", paste(hit, collapse = ", "))
    if (grepl("\\{lab\\}", sql) && grepl("labresult\\b", low) && !lab_pre_t0)
      stop("[eicu] blinded phase: lab values may only be read before T0 (lab_pre_t0 = TRUE with an explicit filter)")
    if (lab_pre_t0 && !grepl("labresultoffset\\s*<=\\s*[a-z_.]*t0", low)) stop("[eicu] lab query without an explicit labresultoffset <= T0 filter")
    if (grepl("select\\s+\\*", low)) stop("[eicu] blinded phase: SELECT * is not allowed (column whitelist)")
  }
  for (tb in unique(regmatches(sql, gregexpr("\\{[A-Za-z]+\\}", sql))[[1]]))
    sql <- gsub(tb, sprintf("read_csv_auto('%s', sample_size = 200000, quote = '\"', escape = '\"', header = true)",EICU_FILE(gsub("[{}]", "", tb))), sql, fixed = TRUE)
  con <- .duck_con(); on.exit(duckdb::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  for (nm in names(register)) duckdb::duckdb_register(con, nm, as.data.frame(register[[nm]]))
  as.data.table(DBI::dbGetQuery(con, sql))
}

#' Figures eICU (même format que save_fig_v4, dossier output_eicu)
save_fig_e <- function(p, name, w_cm, h_cm) {
  ggplot2::ggsave(FIG_E(paste0(name, ".png")), p, width = w_cm, height = h_cm, units = "cm", dpi = 300)
  ggplot2::ggsave(FIG_E(paste0(name, ".pdf")), p, width = w_cm, height = h_cm, units = "cm")
}
