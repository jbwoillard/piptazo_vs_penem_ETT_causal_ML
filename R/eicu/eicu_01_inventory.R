# =============================================================================
# eicu_01_inventory.R — Phase 0 : inventaire, couverture par hôpital,
#   dictionnaire des médicaments, limites structurelles, effectifs attendus
#   (docs/eicu_plan.md, Phase 0). Aucun outcome.
# =============================================================================

#' 0.1 — tables, nombres de lignes, SHA-256 vérifiés
inventory_eicu <- function() {
  sums <- fread(file.path(EICU_DIR(), "SHA256SUMS.txt"), header = FALSE, col.names = c("sha256_expected", "file"))
  sums <- sums[grepl("\\.csv\\.gz$", file)]
  sums[, sha256_observed := vapply(file, function(f) strsplit(system2("shasum", c("-a", "256", shQuote(file.path(EICU_DIR(), f))), stdout = TRUE), " ")[[1]][1], character(1))]
  sums[, n_rows := vapply(sub("\\.csv\\.gz$", "", file), function(t) eicu_query(sprintf("SELECT count(*) AS n FROM {%s}", t))$n, numeric(1))]
  sums[, `:=`(table = sub("\\.csv\\.gz$", "", file), sha256_ok = sha256_expected == sha256_observed)]
  sums[, .(table, n_rows, sha256_ok, sha256 = sha256_observed)]
}

# Colonnes de `patient` autorisées en phase aveugle (aucune issue de séjour)
PATIENT_COLS_EICU <- c("patientunitstayid", "patienthealthsystemstayid", "uniquepid", "hospitalid", "gender", "age", "ethnicity",
                       "hospitaladmitoffset", "hospitaladmitsource", "hospitaldischargeyear", "unittype", "unitadmitsource",
                       "unitvisitnumber", "unitstaytype", "admissionweight", "admissionheight", "unitdischargeoffset", "apacheadmissiondx")
patients_eicu <- function() {
  p <- eicu_query(sprintf("SELECT %s FROM {patient}", paste(PATIENT_COLS_EICU, collapse = ", ")))
  p[, age_num := suppressWarnings(as.numeric(fifelse(age == "> 89", "90", age)))]
  p[]
}

#' 0.2 — présence de données par séjour et par table, agrégée par hôpital
COVERAGE_TABLES_EICU <- c(medication = "drugordercancelled IS DISTINCT FROM 'Yes'", lab = "TRUE", infusionDrug = "TRUE", microLab = "TRUE",
                          treatment = "TRUE", pastHistory = "TRUE", apachePatientResult = "TRUE", apachePredVar = "TRUE")
hospital_coverage_eicu <- function(pat) {
  stays <- pat[, .(patientunitstayid, hospitalid)]
  for (tb in names(COVERAGE_TABLES_EICU)) {
    ids <- eicu_query(sprintf("SELECT DISTINCT patientunitstayid FROM {%s} WHERE %s", tb, COVERAGE_TABLES_EICU[[tb]]))$patientunitstayid
    stays[, (paste0("has_", tb)) := as.integer(patientunitstayid %in% ids)]
  }
  cov <- stays[, c(list(n_stays = .N), lapply(.SD, mean)), by = hospitalid, .SDcols = patterns("^has_")]
  hosp <- eicu_query("SELECT hospitalid, numbedscategory, teachingstatus, region FROM {hospital}")
  merge(cov, hosp, by = "hospitalid", all.x = TRUE)
}
#' Critère préspécifié (plan Q7), fixé avant toute requête d'exposition
HOSP_COVERAGE_MIN_EICU <- 0.80
eligible_hospitals_eicu <- function(cov) cov[has_medication >= HOSP_COVERAGE_MIN_EICU & has_lab >= HOSP_COVERAGE_MIN_EICU, hospitalid]

# -----------------------------------------------------------------------
# 0.3 — dictionnaire des médicaments
# -----------------------------------------------------------------------
DRUG_CLASSES_EICU <- list(
  ptz = "piperac|zosyn|pip[ -/]?tazo",
  meropenem = "meropenem|merrem",
  cefepime = "cefepime|maxipime",
  ceftazidime = "ceftazidime|fortaz|tazicef|avycaz",
  aztreonam = "aztreonam|azactam|cayston",
  carbapenem_other = "imipenem|primaxin|ertapenem|invanz|doripenem|doribax",
  vancomycin = "vancomycin|vancocin",
  aminoglycoside = "gentamicin|tobramycin|amikacin|garamycin|nebcin|tobi\\b",
  other_antibacterial = paste0("cefazolin|ancef|ceftriaxone|rocephin|cefuroxime|cefoxitin|cefotaxime|ceftaroline|cefotetan|ampicillin|unasyn|nafcillin|oxacillin|",
                               "penicillin|clindamycin|cleocin|metronidazole|flagyl|levofloxacin|levaquin|ciprofloxacin|cipro\\b|moxifloxacin|avelox|azithromycin|zithromax|",
                               "doxycycline|minocycline|linezolid|zyvox|daptomycin|cubicin|tigecycline|tygacil|colisti|polymyxin|sulfamethoxazole|bactrim|septra|",
                               "erythromycin|rifampin|quinupristin|telavancin|dalbavancin|oritavancin|chloramphenicol|cefiderocol|ceftolozane|zerbaxa"),
  loop_diuretic = "furosemide|lasix|bumetanide|bumex|torsemide|demadex|ethacrynic",
  other_nephrotoxin = "amphotericin|ambisome|abelcet|acyclovir|tacrolimus|prograf|cyclosporin|ibuprofen|motrin|ketorolac|toradol|naproxen|indomethacin|diclofenac|celecoxib|meloxicam",
  vasopressor = "norepinephrine|levophed|^epinephrine|[^a-z]epinephrine|adrenalin|phenylephrine|neo-?synephrine|vasopressin|vasostrict|dopamine")
DRUG_CLASS_ORDER_EICU <- names(DRUG_CLASSES_EICU)   # premier motif qui correspond (ptz avant tout autre)

classify_drug_eicu <- function(name) {
  n <- tolower(name); out <- rep(NA_character_, length(n))
  for (cl in rev(DRUG_CLASS_ORDER_EICU)) out[!is.na(n) & grepl(DRUG_CLASSES_EICU[[cl]], n)] <- cl
  out[grepl("dobutamine|milrinone", n) & out %in% "vasopressor"] <- NA_character_   # inotropes exclus
  out
}

#' Voie : IV / orale / inhalée / autre / inconnue
route_category_eicu <- function(route, name) {
  r <- trimws(toupper(fcoalesce(route, ""))); n <- toupper(fcoalesce(name, ""))
  fcase(grepl("^(MISC|MISCELLANEOUS|\\.ROUTE|ZPYXVEND|DEVICE|SEE INSTRUCT.*|OTHER|N/A|)$", r), "unknown_route",
        grepl("INTRAVEN|^IV\\b|^IV[ (]|IVPB|^IVP$|PUSH|INFUS|CENTRAL|PICC", r), "iv",
        grepl("^PO\\b|ORAL|^NG|NG TUBE|PEG|TUBE|^SL$|BUCC|^G-T|^J-T|FEED", r), "oral",
        grepl("INH|NEB|^SVN$|AEROS|MDI", r), "inhaled",
        grepl("^(TOP|TOPICAL|TD|TRANSDERM.*|PR|RECTAL|RE|OPHTH.*|OTIC|EYE.*|EAR.*|VAG.*|IM|INTRAMUSC.*|SC|SUBQ|SUBCUT.*|INTRATHEC.*|IRRIG.*|DERM.*|INTRAVES.*|NASAL)$", r), "other",
        default = "unknown_route") -> rc
  fcase(rc != "unknown_route", rc,
        grepl(" IV|IVPB|INJ|VIAL|SOLR|MINI-BAG|PREMIX|IN NS|IN D5W| PB\\b", n), "iv",
        grepl("CAP|TAB|ORAL| PO\\b|SUSP|SOLN ORAL", n), "oral",
        grepl("INHAL|NEB", n), "inhaled",
        default = "unknown")
}
# Classes injectables seulement (voie inconnue = IV) ; vancomycine et aminosides : IV si voie IV, ou inconnue sans forme orale/inhalée
IV_ONLY_CLASSES_EICU <- c("ptz", "meropenem", "cefepime", "ceftazidime", "carbapenem_other")

#' Dictionnaire : libellés (nom, HICL, voie) non annulés avec effectifs ; les
#' HICL des lignes sans nom héritent de la classe majoritaire (>= 95 %) des lignes nommées
drug_dictionary_eicu <- function() {
  m <- eicu_query("SELECT drugname, drughiclseqno, routeadmin, count(*) AS n, count(DISTINCT patientunitstayid) AS n_stays
                   FROM {medication} WHERE drugordercancelled IS DISTINCT FROM 'Yes' GROUP BY 1, 2, 3")
  m[, `:=`(drug_class = classify_drug_eicu(drugname), route_cat = route_category_eicu(routeadmin, drugname))]
  # Beaucoup d'ordres d'antibiotiques n'ont pas de nom dans `medication` ; certains
  # HICL n'y sont jamais nommés (gentamicine, aztréonam, imipénem, ceftazidime...).
  # Les noms d'`admissionDrug` (médicaments à l'admission, avec HICL) complètent la correspondance HICL -> classe.
  ad <- eicu_query("SELECT drughiclseqno, drugname, count(*) AS n FROM {admissionDrug} WHERE drugname IS NOT NULL AND drughiclseqno IS NOT NULL GROUP BY 1, 2")
  ad[, drug_class := classify_drug_eicu(drugname)]
  hm <- rbind(m[!is.na(drugname) & !is.na(drughiclseqno), .(n = sum(n)), by = .(drughiclseqno, drug_class)],
              ad[, .(n = sum(n)), by = .(drughiclseqno, drug_class)])[, .(n = sum(n)), by = .(drughiclseqno, drug_class)]
  hm[, share := n / sum(n), by = drughiclseqno]
  hicl_map <- hm[!is.na(drug_class) & share >= 0.95, .(drughiclseqno, hicl_class = drug_class, hicl_share = share)]
  m <- merge(m, hicl_map, by = "drughiclseqno", all.x = TRUE)
  m[, class_source := fifelse(!is.na(drug_class), "name", fifelse(is.na(drugname) & !is.na(hicl_class), "hicl", NA_character_))]
  m[is.na(drug_class) & is.na(drugname) & !is.na(hicl_class), drug_class := hicl_class]
  m[, iv := fcase(drug_class %in% IV_ONLY_CLASSES_EICU, route_cat %in% c("iv", "unknown"),
                  drug_class == "aztreonam", route_cat %in% c("iv", "unknown") & !grepl("cayston", tolower(fcoalesce(drugname, ""))),
                  drug_class %in% c("vancomycin", "aminoglycoside", "other_antibacterial"), route_cat %in% c("iv", "unknown") & !grepl("cap|tab|oral|inhal|neb|tobi\\b|ophth|drop|cream|oint", tolower(fcoalesce(drugname, ""))),
                  default = route_cat %in% c("iv", "unknown"))]
  # libellés administratifs (consultation pharmacie, dosage, taux résiduel) : pas des administrations
  m[grepl("consult|level|trough|random", tolower(fcoalesce(drugname, ""))), iv := FALSE]
  attr(m, "hicl_map") <- hicl_map
  m
}

#' Perfusions (infusionDrug) : libellés et classes (vasopresseurs, antibiotiques en perfusion)
infusion_dictionary_eicu <- function() {
  x <- eicu_query("SELECT drugname, count(*) AS n, count(DISTINCT patientunitstayid) AS n_stays FROM {infusionDrug} GROUP BY 1")
  x[, drug_class := classify_drug_eicu(drugname)]
  x[]
}

# -----------------------------------------------------------------------
# 0.4 — limites structurelles (texte, aucun nombre)
# -----------------------------------------------------------------------
LIMITS_MIMIC_EICU <- data.table(
  aspect = c("Medication data", "Observation window", "Prior hospitalizations", "Microbiology history", "Time from arrival", "Calendar period", "Setting", "Kidney replacement therapy"),
  mimic = c("Electronic medication administration record (eMAR): documented administrations with timestamps",
            "Whole hospital stay (ward and ICU) with laboratory values before and after ICU stays",
            "All previous admissions at the same centre (comorbidity codes, prior resistance)",
            "Culture results with storage times, 12-month history of resistance",
            "Arrival = emergency department registration or admission",
            "2008-2022 (anchor year groups)", "Single academic centre (ward and ICU)", "Procedures and charted dialysis"),
  eicu = c("Medication orders (drugstartoffset, minutes from ICU admission); cancelled orders excluded; no administration record",
           "Mostly the ICU stay; few values before ICU admission (negative offsets); no laboratory follow-up after ICU discharge",
           "None (only the current hospitalization; comorbidities from past history, diagnoses and APACHE)",
           "Cultures in a subset of hospitals; no 12-month resistance history",
           "Hospital admission (hospitaladmitoffset), approximating arrival",
           "2014-2015", "ICU stays in multiple US hospitals", "Treatment and intake/output records (dialysis)"))

# -----------------------------------------------------------------------
# 0.5 — effectifs attendus (sans outcome) : premiers ordres de PTZ / méropénème
# -----------------------------------------------------------------------
#' Ordres IV non annulés des classes d'intérêt, alignés sur l'admission hospitalière
#' (h_hosp = heures depuis l'admission à l'hôpital ; comparables entre séjours de
#' réanimation d'une même hospitalisation)
abx_orders_eicu <- function(dict, pat) {
  keep <- dict[iv == TRUE & drug_class %in% c("ptz", "meropenem", "cefepime", "ceftazidime", "aztreonam", "carbapenem_other", "vancomycin", "aminoglycoside", "other_antibacterial")]
  keys <- unique(keep[, .(drugname, drughiclseqno, routeadmin, drug_class)])
  o <- eicu_query("SELECT m.patientunitstayid, m.drugorderoffset, m.drugstartoffset, m.drugstopoffset, m.drugname, m.drughiclseqno, m.routeadmin
                   FROM {medication} m JOIN k ON m.drugname IS NOT DISTINCT FROM k.drugname AND m.drughiclseqno IS NOT DISTINCT FROM k.drughiclseqno
                     AND m.routeadmin IS NOT DISTINCT FROM k.routeadmin
                   WHERE m.drugordercancelled IS DISTINCT FROM 'Yes'", register = list(k = keys[, .(drugname, drughiclseqno, routeadmin)]))
  o <- merge(o, keys, by = c("drugname", "drughiclseqno", "routeadmin"))
  o <- merge(o, pat[, .(patientunitstayid, patienthealthsystemstayid, hospitaladmitoffset)], by = "patientunitstayid")
  o[, h_hosp := (drugstartoffset - hospitaladmitoffset) / 60]
  o[]
}

#' Étapes de sélection disponibles en Phase 0 (les critères biologiques sont en Phase 1)
expected_counts_eicu <- function(orders, pat, hosp_ok, first_per_patient = TRUE) {
  apbl <- c("ptz", "meropenem", "cefepime", "ceftazidime", "aztreonam", "carbapenem_other")
  st <- orders[drug_class %in% c("ptz", "meropenem")][order(patientunitstayid, drugstartoffset)][, .SD[1], by = patientunitstayid]
  st <- merge(st[, .(patientunitstayid, patienthealthsystemstayid, t0 = drugstartoffset, t0_hosp = h_hosp, treatment = drug_class)],
              pat[, .(patientunitstayid, uniquepid, hospitalid, age_num, unitvisitnumber, hospitaldischargeyear, unitdischargeoffset)], by = "patientunitstayid")
  flow <- list(); add <- function(step, d) flow[[length(flow) + 1]] <<- d[, .(step = step, n = .N, n_ptz = sum(treatment == "ptz"), n_mero = sum(treatment == "meropenem"))]
  add("ICU stays with a non-cancelled IV PTZ or meropenem order", st)
  st <- st[hospitalid %in% hosp_ok]; add("Eligible hospitals (coverage criterion)", st)
  st <- st[!is.na(age_num) & age_num >= 18]; add("Adults", st)
  st <- st[t0 < unitdischargeoffset]; add("T0 before ICU discharge", st)
  # aucune β-lactamine anti-pyocyanique avant T0 dans l'hospitalisation (tous séjours de réa)
  pri <- merge(orders[drug_class %in% apbl, .(patienthealthsystemstayid, h_hosp)], st[, .(patientunitstayid, patienthealthsystemstayid, t0_hosp)],
               by = "patienthealthsystemstayid", allow.cartesian = TRUE)[h_hosp < t0_hosp, unique(patientunitstayid)]
  st <- st[!patientunitstayid %in% pri]; add("No anti-pseudomonal beta-lactam earlier in the hospitalization", st)
  ivp <- merge(orders[, .(patienthealthsystemstayid, h_hosp, drug_class)], st[, .(patientunitstayid, patienthealthsystemstayid, t0_hosp)],
               by = "patienthealthsystemstayid", allow.cartesian = TRUE)[h_hosp < t0_hosp & h_hosp >= t0_hosp - 48, unique(patientunitstayid)]
  st <- st[!patientunitstayid %in% ivp]; add("No IV antibacterial in the observable 48 h before T0", st)
  co <- merge(orders[drug_class %in% c("cefepime", "carbapenem_other"), .(patienthealthsystemstayid, h_hosp)], st[, .(patientunitstayid, patienthealthsystemstayid, t0_hosp)],
              by = "patienthealthsystemstayid", allow.cartesian = TRUE)[h_hosp >= t0_hosp & h_hosp <= t0_hosp + 24, unique(patientunitstayid)]
  st <- st[!patientunitstayid %in% co]; add("No cefepime or other carbapenem co-initiated within 24 h", st)
  if (first_per_patient) {
    st <- st[order(uniquepid, hospitaldischargeyear, patienthealthsystemstayid, unitvisitnumber)][, .SD[1], by = uniquepid]
    add("First eligible stay per patient", st)
  }
  list(flow = rbindlist(flow), cohort = st)
}
