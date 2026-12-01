# =============================================================================
# v4_02_extract.R — Extractions complémentaires v4, toutes pré-T0, avec
#   l'horodatage maximal utilisé par patient (QA « tout <= T0 »)
#   (docs/v4_focus_plan.md §5)
# =============================================================================
# Chaque fonction prend `key` = data.table(subject_id, hadm_id, T0) (union des
# populations ; B contient A et C) et met son résultat en cache.

LAB_ITEMS_V4 <- list(wbc = c(51301L, 51300L), bicarbonate = 50882L,
                     sodium = c(50983L, 50824L), potassium = c(50971L, 50822L),
                     glucose = c(50931L, 50809L), platelets = 51265L, bilirubin = 50885L,
                     lactate = 50813L, bun = 51006L)
PHYSIO_RANGES_V4 <- c(PHYSIO_RANGES_V31, list(wbc = c(0.1, 500), bicarbonate = c(2, 60),
                                              sodium = c(100, 185), potassium = c(1.5, 10)))
.in_range_v4 <- function(x, var) { r <- PHYSIO_RANGES_V4[[var]]; !is.na(x) & x >= r[1] & x <= r[2] }

# Vasopresseurs (inputevents) : liste MIMIC-Code « vasoactive agents » sans
# les inotropes (dobutamine, milrinone). v3 incluait la dobutamine et omettait
# la phényléphrine 221749 ; v3 cherchait aussi ces itemids dans chartevents,
# où ils n'existent pas.
VASO_ITEMS_V4 <- c(norepinephrine = 221906L, epinephrine = 221289L, epinephrine2 = 229617L,
                   phenylephrine = 221749L, phenylephrine2 = 229630L, phenylephrine3 = 229632L,
                   vasopressin = 222315L, dopamine = 221662L)
INVASIVE_VENT_PROC_V4 <- 225792L                   # procedureevents « Invasive Ventilation »
INVASIVE_VENT_CHART_V4 <- c(224688L, 224696L)      # Respiratory Rate (Set), Plateau Pressure

.windows_v4 <- function(key, pre_h, post_h = 0)
  key[, .(hadm_id = as.integer(hadm_id), t_lo = T0 - pre_h * 3600, t_hi = T0 + post_h * 3600)]

.cache_v4 <- function(name, expr) {
  p <- DER_V4(name)
  if (file.exists(p)) { message("[v4_extract] cache ", p); return(readRDS(p)) }
  t0 <- Sys.time(); x <- expr; saveRDS(x, p)
  message(sprintf("[v4_extract] %s : %d lignes (%.1f min)", name, nrow(x), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  x
}

#' Biologies [T0 - 24 h ; T0] : nouvelles (labevents, une lecture DuckDB) +
#' celles déjà en cache v3.1 (labs_long_v31.rds) recalculées avec horodatage
extract_labs_pre_t0_v4 <- function(key) {
  w <- .windows_v4(key, 24)
  new <- .cache_v4("labs_extra_long_v4.rds", {
    x <- .duckdb_window_query(MIMIC_V4("hosp", "labevents"), unlist(LAB_ITEMS_V4[c("wbc", "bicarbonate", "sodium", "potassium")]),
                              w, c("subject_id", "hadm_id", "itemid", "charttime", "valuenum"))
    x[, `:=`(subject_id = as.integer(subject_id), hadm_id = as.integer(hadm_id), itemid = as.integer(itemid),
             charttime = as.POSIXct(charttime, tz = "UTC"))]
    x[!is.na(valuenum)]
  })
  old <- readRDS(LABS_V31_PATH)[itemid %in% unlist(LAB_ITEMS_V4[c("glucose", "platelets", "bilirubin", "lactate", "bun")])]
  lab <- rbind(new, old[, .(subject_id, hadm_id, itemid, charttime, valuenum)])
  lab <- merge(lab, key[, .(subject_id, hadm_id, T0)], by = c("subject_id", "hadm_id"))
  lab <- lab[charttime <= T0 & charttime >= T0 - 24 * 3600]
  var_of <- setNames(rep(names(LAB_ITEMS_V4), lengths(LAB_ITEMS_V4)), unlist(LAB_ITEMS_V4))
  lab[, var := var_of[as.character(itemid)]]
  rng <- lab[, .(n_meas = .N, n_out_of_range = sum(!.in_range_v4(valuenum, var[1]))), by = var]
  lab <- lab[, .SD[.in_range_v4(valuenum, var[1])], by = var]
  # résumé par variable : dernière valeur, sauf plaquettes (min), bilirubine et lactate (max), urée (moyenne)
  summ <- list(wbc = "last", bicarbonate = "last", sodium = "last", potassium = "last", glucose = "last",
               platelets = "min", bilirubin = "max", lactate = "max", bun = "mean")
  out <- key[, .(subject_id, hadm_id)]
  for (v in names(summ)) {
    s <- lab[var == v][order(subject_id, hadm_id, charttime)]
    a <- s[, .(val = switch(summ[[v]], last = valuenum[.N], min = min(valuenum), max = max(valuenum), mean = mean(valuenum)),
               t_max = max(charttime)), by = .(subject_id, hadm_id)]
    setnames(a, c("val", "t_max"), c(paste0("lab_", v), paste0("tmax__lab_", v)))
    out <- merge(out, a, by = c("subject_id", "hadm_id"), all.x = TRUE)
  }
  attr(out, "range_report") <- rng
  out
}

#' Vasopresseur (perfusion active sur [T0 - 24 h ; T0]) et ventilation invasive
#' (procédure active sur la fenêtre, ou réglage ventilatoire invasif saisi)
extract_vaso_vent_v4 <- function(key) {
  con <- duckdb::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  on.exit(duckdb::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  duckdb::duckdb_register(con, "h", data.frame(hadm_id = unique(as.integer(key$hadm_id))))
  iv <- .cache_v4("vaso_intervals_v4.rds", as.data.table(DBI::dbGetQuery(con, sprintf(
    "SELECT i.hadm_id, i.itemid, i.starttime st, i.endtime en FROM read_csv_auto('%s') i JOIN h ON i.hadm_id = h.hadm_id WHERE i.itemid IN (%s)",
    MIMIC_V4("icu", "inputevents"), paste(VASO_ITEMS_V4, collapse = ",")))))
  pv <- .cache_v4("vent_proc_intervals_v4.rds", as.data.table(DBI::dbGetQuery(con, sprintf(
    "SELECT p.hadm_id, p.starttime st, p.endtime en FROM read_csv_auto('%s') p JOIN h ON p.hadm_id = h.hadm_id WHERE p.itemid = %d",
    MIMIC_V4("icu", "procedureevents"), INVASIVE_VENT_PROC_V4))))
  cv <- .cache_v4("vent_chart_v4.rds", .duckdb_window_query(MIMIC_V4("icu", "chartevents"), INVASIVE_VENT_CHART_V4,
                                                           .windows_v4(key, 24), c("hadm_id", "itemid", "charttime")))
  k <- key[, .(hadm_id = as.integer(hadm_id), T0)]
  ovl <- function(x, name) {
    x <- merge(x[, .(hadm_id = as.integer(hadm_id), st = as.POSIXct(st, tz = "UTC"), en = as.POSIXct(en, tz = "UTC"))], k, by = "hadm_id")
    x <- x[!is.na(st) & st <= T0 & (is.na(en) | en >= T0 - 24 * 3600)]
    r <- x[, .(flag = 1L, t_max = max(st)), by = hadm_id]
    setnames(r, c("flag", "t_max"), c(name, paste0("tmax__", name))); r
  }
  vaso <- ovl(iv, "vasopressor_24h")
  vproc <- ovl(pv, "vent_proc")
  vch <- merge(cv[, .(hadm_id = as.integer(hadm_id), t = as.POSIXct(charttime, tz = "UTC"))], k, by = "hadm_id")[t <= T0 & t >= T0 - 24 * 3600]
  vch <- vch[, .(vent_chart = 1L, tmax__vent_chart = max(t)), by = hadm_id]
  out <- Reduce(function(a, b) merge(a, b, by = "hadm_id", all.x = TRUE), list(k[, .(hadm_id)], vaso, vproc, vch))
  out[, vent_invasive_24h := as.integer(vent_proc %in% 1L | vent_chart %in% 1L)]
  out[, tmax__vent_invasive_24h := pmax(tmax__vent_proc, tmax__vent_chart, na.rm = TRUE)]
  out[is.na(vasopressor_24h), vasopressor_24h := 0L]
  out[, .(hadm_id, vasopressor_24h, tmax__vasopressor_24h, vent_invasive_24h, tmax__vent_invasive_24h)]
}

#' Antibactériens IV administrés : vancomycine [T0 - 24 h ; T0), aminoside [T0 - 48 h ; T0)
abx_pre_t0_v4 <- function(key, ab) {
  a <- merge(ab[iv == 1L & abx_class %in% c("vancomycin", "aminoglycoside")], key[, .(subject_id, hadm_id, T0)],
             by = c("subject_id", "hadm_id"))
  f <- function(cls, h, name) {
    r <- a[abx_class == cls & t >= T0 - h * 3600 & t < T0, .(flag = 1L, t_max = max(t)), by = hadm_id]
    setnames(r, c("flag", "t_max"), c(name, paste0("tmax__", name))); r
  }
  out <- Reduce(function(x, y) merge(x, y, by = "hadm_id", all.x = TRUE),
                list(key[, .(hadm_id)], f("vancomycin", 24, "vanco_24h_pre"), f("aminoglycoside", 48, "aminoglycoside_48h_pre")))
  for (v in c("vanco_24h_pre", "aminoglycoside_48h_pre")) out[is.na(get(v)), (v) := 0L]
  out
}

#' Vancomycine IV co-initiée dans [T0 ; T0 + 6 h] : partie de la stratégie de
#' traitement (« vancomycine associée au choix du clinicien »), décrite par
#' bras, JAMAIS utilisée comme covariable d'ajustement (postérieure à T0).
#' Dans B, aucune vancomycine n'est administrée avant T0 (critère « aucun
#' antibactérien IV dans les 48 h »).
vanco_coinit_v4 <- function(key, ab) {
  a <- merge(ab[iv == 1L & abx_class == "vancomycin"], key[, .(subject_id, hadm_id, T0)], by = c("subject_id", "hadm_id"))
  r <- a[t >= T0 & t <= T0 + 6 * 3600, .(vanco_coinit_0_6h = 1L), by = hadm_id]
  out <- merge(key[, .(hadm_id)], r, by = "hadm_id", all.x = TRUE)
  out[is.na(vanco_coinit_0_6h), vanco_coinit_0_6h := 0L]
  out
}

# Néphrotoxiques non antibiotiques : ré-extraction eMAR, administrations
# effectives seulement (v3 gardait Not Given / Hold / Stopped).
NEPHRO_CLASSES_V4 <- list(
  loop_diuretic = "furosemide|bumetanide|torsemide|ethacrynic",
  direct_nephrotoxin = "amphotericin|colistin|colistimethate|polymyxin|acyclovir",
  calcineurin_inhibitor = "tacrolimus|cyclosporine",
  nsaid = "ibuprofen|ketorolac|naproxen|indomethacin|diclofenac|celecoxib|meloxicam|piroxicam")
NEPHRO_EXCLUDE_V4 <- "ophth|otic|topical|ointment|cream|gel|eye|drop|patch|lotion|inhal|neb"
NEPHRO_EXCLUDE_ROUTE_V4 <- c("TP", "OU", "OD", "OS", "IH", "NEB", "BOTH EYES", "LEFT EYE", "RIGHT EYE", "VG", "PR TOPICAL")

extract_nephrotox_admin_v4 <- function(key) {
  x <- .cache_v4("nephrotox_admin_long_v4.rds", {
    con <- duckdb::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
    on.exit(duckdb::dbDisconnect(con, shutdown = TRUE), add = TRUE)
    duckdb::duckdb_register(con, "h", data.frame(hadm_id = unique(as.integer(key$hadm_id))))
    sql <- sprintf(
      "SELECT e.subject_id, e.hadm_id, coalesce(e.charttime, e.scheduletime) AS t, e.medication, e.event_txt, p.route
       FROM read_csv_auto('%s') e JOIN h ON e.hadm_id = h.hadm_id
       LEFT JOIN read_csv_auto('%s') p ON e.pharmacy_id = p.pharmacy_id
       WHERE regexp_matches(lower(e.medication), '%s') AND e.event_txt IN (%s)",
      MIMIC_V4("hosp", "emar"), MIMIC_V4("hosp", "pharmacy"), paste(unlist(NEPHRO_CLASSES_V4), collapse = "|"),
      paste0("'", EMAR_ADMIN_EVENTS_V31, "'", collapse = ", "))
    r <- as.data.table(DBI::dbGetQuery(con, sql))
    r[, `:=`(subject_id = as.integer(subject_id), hadm_id = as.integer(hadm_id), t = as.POSIXct(t, tz = "UTC"))]
    r
  })
  x <- x[!grepl(NEPHRO_EXCLUDE_V4, tolower(medication)) & !(toupper(fcoalesce(route, "")) %in% NEPHRO_EXCLUDE_ROUTE_V4)]
  m <- tolower(x$medication)
  x[, cls := fcase(grepl(NEPHRO_CLASSES_V4$loop_diuretic, m), "loop_diuretic",
                   grepl(NEPHRO_CLASSES_V4$direct_nephrotoxin, m), "direct_nephrotoxin",
                   grepl(NEPHRO_CLASSES_V4$calcineurin_inhibitor, m), "calcineurin_inhibitor",
                   grepl(NEPHRO_CLASSES_V4$nsaid, m), "nsaid")]
  x <- merge(x, key[, .(subject_id, hadm_id, T0)], by = c("subject_id", "hadm_id"))[t >= T0 - 48 * 3600 & t < T0]
  loop <- x[cls == "loop_diuretic", .(loop_diuretic_48h_pre = 1L, tmax__loop_diuretic_48h_pre = max(t)), by = hadm_id]
  oth <- x[cls != "loop_diuretic", .(other_nephrotoxin_48h_pre = 1L, tmax__other_nephrotoxin_48h_pre = max(t)), by = hadm_id]
  out <- Reduce(function(a, b) merge(a, b, by = "hadm_id", all.x = TRUE), list(key[, .(hadm_id)], loop, oth))
  for (v in c("loop_diuretic_48h_pre", "other_nephrotoxin_48h_pre")) out[is.na(get(v)), (v) := 0L]
  attr(out, "class_counts") <- x[, .(n_admin = .N, n_patients = uniqueN(hadm_id)), by = cls]
  out
}

#' Microbiologie : site des cultures prélevées [T0 - 24 h ; T0] (même règle que
#' R/53_:build_infection_site_v31) et résistance C3G/BLSE dans les 12 mois
#' (résultat disponible, storetime < T0, autres séjours ; même règle que R/32_)
microbiology_v4 <- function(key) {
  mic <- .cache_v4("micro_long_v4.rds", {
    r <- fread(MIMIC_V4("hosp", "microbiologyevents"),
               select = c("subject_id", "hadm_id", "chartdate", "charttime", "storetime", "spec_type_desc", "org_name", "ab_name", "interpretation"),
               na.strings = c("", "NA"))
    r <- r[subject_id %in% key$subject_id]
    r[, `:=`(subject_id = as.integer(subject_id), hadm_id = as.integer(hadm_id),
             charttime = as.POSIXct(charttime, tz = "UTC"), storetime = as.POSIXct(storetime, tz = "UTC"),
             chartdate = as.POSIXct(substr(chartdate, 1, 10), tz = "UTC"))]
    r
  })
  # --- site
  m <- copy(mic)[, t := fcoalesce(charttime, chartdate + 86399)]
  m <- merge(m, key[, .(subject_id, hadm_id, T0)], by = c("subject_id", "hadm_id"))[!is.na(t) & t <= T0 & t >= T0 - 24 * 3600]
  s <- tolower(m$spec_type_desc)
  m[, site := fcase(
    grepl("blood culture", s), "blood", grepl("urine", s), "urine",
    grepl("sputum|bronch|bal|tracheal|respiratory|pleural|lung", s), "respiratory",
    grepl("peritoneal|abdom|bile|biliary|ascites|stool|c\\. diff|fecal", s), "abdominal",
    grepl("swab|wound|tissue|abscess|skin|bone|joint|fluid received in blood culture bottles", s), "skin_soft_tissue_bone",
    grepl("mrsa screen|screen|serology|blood \\(", s), NA_character_, default = "other")]
  m <- m[!is.na(site)]
  out <- key[, .(subject_id, hadm_id)]
  for (st in c("blood", "urine", "respiratory", "abdominal", "skin_soft_tissue_bone", "other")) {
    col <- paste0("site_", st)
    f <- m[site == st, .(v = 1L, tm = max(t)), by = .(subject_id, hadm_id)]
    setnames(f, c("v", "tm"), c(col, paste0("tmax__", col)))
    out <- merge(out, f, by = c("subject_id", "hadm_id"), all.x = TRUE)
    out[is.na(get(col)), (col) := 0L]
  }
  # --- résistance C3G / BLSE, 12 mois, autres séjours, résultat disponible avant T0
  h <- merge(mic, key[, .(subject_id, hadm_id_index = hadm_id, T0)], by = "subject_id", allow.cartesian = TRUE)
  h <- h[(is.na(hadm_id) | hadm_id != hadm_id_index) & !is.na(storetime) & storetime < T0 & storetime > T0 - 365 * 86400]
  h <- h[(toupper(interpretation) %in% "R" & grepl("ceftriaxone|ceftazidime|cefotaxime|cefepime", ab_name, ignore.case = TRUE)) |
           grepl("ESBL|extended.spectrum", org_name, ignore.case = TRUE)]
  r <- h[, .(c3g_resistance_12mo = 1L, tmax__c3g_resistance_12mo = max(storetime)), by = .(subject_id, hadm_id = hadm_id_index)]
  out <- merge(out, r, by = c("subject_id", "hadm_id"), all.x = TRUE)
  out[is.na(c3g_resistance_12mo), c3g_resistance_12mo := 0L]
  out
}

#' Présence en réanimation à T0 (transfers : unité occupée à T0) — même
#' regroupement que R/53_:group_service_v31
icu_at_t0_v4 <- function(key) {
  tr <- .cache_v4("transfers_v4.rds", {
    r <- fread(MIMIC_V4("hosp", "transfers"), select = c("subject_id", "hadm_id", "eventtype", "careunit", "intime", "outtime"),
               na.strings = c("", "NA"))
    r <- r[hadm_id %in% key$hadm_id & eventtype != "discharge"]
    r[, `:=`(hadm_id = as.integer(hadm_id), intime = as.POSIXct(intime, tz = "UTC"), outtime = as.POSIXct(outtime, tz = "UTC"))]
    r
  })
  x <- merge(tr, key[, .(hadm_id = as.integer(hadm_id), T0)], by = "hadm_id")[intime <= T0 & (is.na(outtime) | outtime >= T0)]
  x <- x[order(hadm_id, -intime)][, .SD[1], by = hadm_id]
  x[, icu_at_t0 := as.integer(grepl("^ICU", group_service_v31(careunit)))]
  out <- merge(key[, .(hadm_id = as.integer(hadm_id))], x[, .(hadm_id, icu_at_t0, tmax__icu_at_t0 = intime)], by = "hadm_id", all.x = TRUE)
  out[is.na(icu_at_t0), icu_at_t0 := 0L]
  out
}

#' Horodatage maximal des hospitalisations antérieures (comorbidités CIM :
#' codées à la sortie du séjour antérieur) — pour la QA « <= T0 »
prior_hosp_tmax_v4 <- function(key) {
  adm <- fread(MIMIC_V4("hosp", "admissions"), select = c("subject_id", "hadm_id", "admittime", "dischtime"))
  adm <- adm[subject_id %in% key$subject_id]
  adm[, `:=`(admittime = as.POSIXct(admittime, tz = "UTC"), dischtime = as.POSIXct(dischtime, tz = "UTC"))]
  idx <- adm[hadm_id %in% key$hadm_id, .(subject_id, hadm_id_index = hadm_id, admit_index = admittime)]
  p <- merge(adm, idx, by = "subject_id", allow.cartesian = TRUE)[hadm_id != hadm_id_index & admittime < admit_index]
  p[, .(tmax__prior_hosp = max(dischtime)), by = .(hadm_id = hadm_id_index)]
}
