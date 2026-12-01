# =============================================================================
# 04_extract_labs.R — Extraction créatinine et autres biomarqueurs depuis MIMIC-IV
# =============================================================================
# [publication] Fichier réduit aux définitions utilisées par run_upstream.R (2 sur 4).

#' Extraire les valeurs de créatinine depuis labevents
#' @return data.table (subject_id, hadm_id, charttime, creat_mgdl)
extract_creatinine <- function(tbl_paths, cfg) {

  paths <- tbl_paths$paths

  if (is.na(paths[["labevents"]]) || is.na(paths[["d_labitems"]])) {
    stop("[04_labs] labevents ou d_labitems indisponible — créatinine impossible à extraire")
  }

  # Identifier les item_id créatinine
  d_lab <- read_mimic_table(paths[["d_labitems"]],
                              col_select = c("itemid", "label", "fluid",
                                             "category", "valueuom"))

  if (is.null(d_lab)) stop("[04_labs] d_labitems vide")

  creat_pat <- paste(cfg$labs$creatinine_patterns, collapse = "|")
  creat_ids <- d_lab[grepl(creat_pat, label, ignore.case = TRUE) &
                       grepl("blood|serum", fluid, ignore.case = TRUE) &
                       !grepl("urine|csf|pleural|dialysate", fluid,
                              ignore.case = TRUE), itemid]

  if (length(creat_ids) == 0) {
    # Fallback : créatinine sanguine sans filtre fluide
    creat_ids <- d_lab[grepl("^creatinine$", label, ignore.case = TRUE), itemid]
  }

  if (length(creat_ids) == 0) {
    # Dernier recours
    creat_ids <- d_lab[grepl(creat_pat, label, ignore.case = TRUE), itemid]
  }

  message("[04_labs] item_id créatinine détectés : ",
          paste(creat_ids, collapse = ", "),
          " (labels : ", paste(d_lab[itemid %in% creat_ids, label],
                                collapse = ", "), ")")

  # Lire labevents (grand fichier — utiliser duckdb si disponible)
  lab <- read_mimic_table(paths[["labevents"]],
                           col_select = c("subject_id", "hadm_id", "itemid",
                                          "charttime", "valuenum", "valueuom",
                                          "flag"),
                           use_duckdb = TRUE)

  if (is.null(lab)) stop("[04_labs] labevents vide")

  creat <- lab[itemid %in% creat_ids & !is.na(valuenum) & valuenum > 0]

  # Conversion µmol/L → mg/dL si nécessaire
  # Seuil heuristique : si médiane > 20, probablement µmol/L
  median_val <- median(creat$valuenum, na.rm = TRUE)
  if (median_val > 20) {
    message("[04_labs] Conversion µmol/L -> mg/dL détectée (médiane = ",
            round(median_val, 1), ")")
    creat[, valuenum := valuenum / 88.42]
  }

  # Filtrer valeurs physiologiquement impossibles
  creat <- creat[valuenum >= 0.1 & valuenum <= 30]

  creat[, charttime := lubridate::ymd_hms(charttime, quiet = TRUE)]
  creat[, creat_mgdl := valuenum]
  creat[, subject_id := as.integer(subject_id)]
  creat[, hadm_id    := as.integer(hadm_id)]

  setorder(creat, subject_id, charttime)

  message("[04_labs] Mesures créatinine valides : ", nrow(creat),
          " pour ", uniqueN(creat$subject_id), " patients")

  save_derived(creat[, .(subject_id, hadm_id, charttime, creat_mgdl)],
               "creatinine_all", format = "rds")

  creat[, .(subject_id, hadm_id, charttime, creat_mgdl)]
}

#' Calculer eGFR CKD-EPI 2021 (sans race)
#' @param creat_mgdl vecteur créatinine mg/dL
#' @param age vecteur âge
#' @param sex vecteur sexe ("M" ou "F")
compute_egfr_ckd_epi <- function(creat_mgdl, age, sex) {
  # CKD-EPI 2021 race-free
  kappa  <- ifelse(toupper(sex) == "F", 0.7, 0.9)
  alpha  <- ifelse(toupper(sex) == "F", -0.241, -0.302)
  sex_m  <- ifelse(toupper(sex) == "F", 1.012, 1.0)

  scr_k  <- creat_mgdl / kappa
  term1  <- pmin(scr_k, 1)^alpha
  term2  <- pmax(scr_k, 1)^(-1.200)

  142 * term1 * term2 * (0.9938^age) * sex_m
}

