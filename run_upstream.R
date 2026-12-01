# =============================================================================
# run_upstream.R — Step 1: upstream MIMIC-IV extraction (run before run_all_v4.R)
# =============================================================================
# Builds the four intermediate files read by the v4 pipeline (R/v4/v4_00_setup.R),
# in <output_dir>/upstream/:
#   creatinine_all.rds          all creatinine measurements (labevents)
#   abx_administered_v31.rds    documented antibiotic administrations (eMAR)
#   labs_long_v31.rds           laboratory values in extraction windows
#   master_v32.rds              cohort of anti-pseudomonal beta-lactam initiators
#                               (PTZ, cefepime, meropenem) with covariates,
#                               creatinine trajectory and ED vital signs
# plus the intermediate caches they depend on. The functions come from earlier
# versions of the project (v1 to v3.2) and are kept unchanged in R/upstream/,
# reduced to the definitions that this script reaches.
#
# Usage: Rscript run_upstream.R        (each step is skipped if its file exists)
# Requires config/paths.yml (or MIMIC_DIR, MIMIC_ED_DIR, OUTPUT_DIR).
# =============================================================================
options(warn = 1, scipen = 10)
suppressPackageStartupMessages({ library(data.table); library(dplyr) })
PKG_AVAILABLE <- function(p) isTRUE(requireNamespace(p, quietly = TRUE))
source("R/paths.R")
for (f in sort(list.files("R/upstream", pattern = "\\.R$", full.names = TRUE))) source(f)
dir.create(OUT("upstream", "tables"), recursive = TRUE, showWarnings = FALSE)
T_START <- Sys.time()

cfg <- load_config("config/extraction_patterns.yml")
tbl_paths <- detect_mimic_tables(MIMIC_DIR())

#' Run `expr` and save its value to `path`, unless `path` already exists
step <- function(label, path, expr) {
  if (file.exists(path)) { message("[upstream] ", label, ": cached (", basename(path), ")"); return(readRDS(path)) }
  t0 <- Sys.time(); message("[upstream] ", label, " ...")
  x <- expr
  if (!file.exists(path)) saveRDS(x, path)
  message(sprintf("[upstream] %s: done (%.1f min)", label, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  x
}

# U1 — creatinine (v1, R/upstream/04_extract_labs.R)
creat <- step("U1 creatinine", UPSTREAM("creatinine_all.rds"), extract_creatinine(tbl_paths, cfg))

# U2 — medications, v3 classes (R/upstream/03b_extract_medications_v3.R)
meds <- step("U2 medications", UPSTREAM("medications_all_v3.rds"), extract_medications_v3(tbl_paths, cfg))

# U3 — extraction windows, labevents and chartevents in long format (v3.1)
win <- step("U3a extraction windows", UPSTREAM("extraction_windows_v31.rds"), build_extraction_windows_v31(meds))
lab <- extract_labs_long_v31(tbl_paths, win)          # cached in UPSTREAM("labs_long_v31.rds")
ce <- extract_chartevents_long_v31(tbl_paths, win)    # cached in UPSTREAM("chartevents_long_v31.rds")

# U4 — documented administrations and anti-pseudomonal initiator cohort (v3.1)
ab <- extract_administered_antibiotics_v31(tbl_paths) # cached in UPSTREAM("abx_administered_v31.rds")
ap <- step("U4 anti-pseudomonal cohort", UPSTREAM("antipseudo_v31.rds"), {
  c0 <- build_antipseudo_initiators_v31(ab, tbl_paths, creat)
  saveRDS(attr(c0, "flow"), UPSTREAM("antipseudo_flow_v31.rds"))
  add_covariates_outcomes_antipseudo_v31(c0, ab, meds, ce, lab, creat, tbl_paths)
})

# U5 — ED vital signs (MIMIC-IV-ED) and master cohort v3.2
master <- step("U5 master cohort", UPSTREAM("master_v32.rds"), {
  ed_long <- extract_ed_vitals_long_v32(unique(ap$hadm_id))   # cached in UPSTREAM("ed_vitals_long_v32.rds")
  build_master_v32(ap, ce, ed_long, creat, tbl_paths, out_tables = OUT("upstream", "tables"))
})

need <- UPSTREAM(c("master_v32.rds", "abx_administered_v31.rds", "labs_long_v31.rds", "creatinine_all.rds"))
stopifnot(all(file.exists(need)))
cat(sprintf("\nUpstream chain complete (%.1f min). Next: V4_PHASE=0 Rscript run_all_v4.R\n",
            as.numeric(difftime(Sys.time(), T_START, units = "mins"))))
