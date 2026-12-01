# =============================================================================
# paths.R — Local data and output locations
# =============================================================================
# Every path to PhysioNet data or to local outputs is resolved here, from
# config/paths.yml (copy config/paths_template.yml) or, when a key is missing
# there, from the environment variables MIMIC_DIR, MIMIC_ED_DIR, EICU_DIR and
# OUTPUT_DIR. Nothing is hard-coded and nothing is downloaded: the data must be
# obtained by each user from PhysioNet under their own credentialed access.
# Sourced by every driver, by R/v4/v4_00_setup.R and by R/eicu/eicu_00_setup.R.
# =============================================================================

if (!exists(".PATHS_LOADED", inherits = FALSE)) {
  .PATHS_KEYS <- c(mimic_dir = "MIMIC_DIR", mimic_ed_dir = "MIMIC_ED_DIR", eicu_dir = "EICU_DIR", output_dir = "OUTPUT_DIR")
  .PATHS_CFG <- if (file.exists("config/paths.yml")) yaml::read_yaml("config/paths.yml") else list()

  #' Resolve one configured path; stop with a clear message if it is missing.
  #' @param key one of mimic_dir, mimic_ed_dir, eicu_dir, output_dir
  #' @param must_exist the directory must already exist (data directories)
  path_cfg <- function(key, must_exist = TRUE) {
    v <- .PATHS_CFG[[key]]
    if (is.null(v) || !nzchar(v)) v <- Sys.getenv(.PATHS_KEYS[[key]], "")
    if (!nzchar(v))
      stop(sprintf("[paths] '%s' is not configured. Copy config/paths_template.yml to config/paths.yml and set '%s', or set the environment variable %s.",
                   key, key, .PATHS_KEYS[[key]]), call. = FALSE)
    v <- path.expand(v)
    if (must_exist && !dir.exists(v)) stop(sprintf("[paths] '%s' = '%s' does not exist.", key, v), call. = FALSE)
    normalizePath(v, mustWork = FALSE)
  }

  #' Root of all local outputs (created if needed); OUT(...) builds a path inside it
  OUTPUT_DIR <- path_cfg("output_dir", must_exist = FALSE)
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  OUT <- function(...) file.path(OUTPUT_DIR, ...)

  #' Data directories are resolved lazily, so that rendering a report does not
  #' require the raw data to be present
  MIMIC_DIR <- function() path_cfg("mimic_dir")        # contains hosp/ and icu/
  MIMIC_ED_DIR <- function() path_cfg("mimic_ed_dir")  # contains ed/
  EICU_DIR <- function() path_cfg("eicu_dir")          # contains patient.csv.gz, lab.csv.gz, ...

  #' Intermediate files of the upstream chain (run_upstream.R), read by the v4 pipeline
  UPSTREAM <- function(f) OUT("upstream", f)
  #' Frozen MIMIC-IV models: SHA256SUMS.csv stores paths relative to OUTPUT_DIR
  FROZEN_DIR <- OUT("models_frozen")
  FROZEN_REL <- function(f) file.path("models_frozen", f)
  .PATHS_LOADED <- TRUE
}
