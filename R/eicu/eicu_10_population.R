# =============================================================================
# eicu_10_population.R — Phase 1 : population eICU (transposition de B) et
#   covariables harmonisées, toutes mesurées au plus tard à T0 (aucun outcome)
#   (docs/eicu_plan.md, Phase 1)
# =============================================================================
# Temps : offsets en minutes depuis l'admission en réanimation (séjour courant).
# Les critères « avant T0 » sur les antibiotiques utilisent l'axe de
# l'hospitalisation (h_hosp, tous séjours de réa alignés par hospitaladmitoffset).

LAB_NAMES_EICU <- c(creatinine = "creatinine", bun = "BUN", wbc = "WBC x 1000", platelets = "platelets x 1000", bilirubin = "total bilirubin",
                    lactate = "lactate", glucose = "glucose", bicarbonate = "bicarbonate", sodium = "sodium", potassium = "potassium")
LAB_SUMMARY_EICU <- c(bun = "mean", wbc = "last", platelets = "min", bilirubin = "max", lactate = "max", glucose = "last", bicarbonate = "last", sodium = "last", potassium = "last")

#' Biologie pré-T0 : créatinine sur [T0 - 7 j ; T0], autres sur [T0 - 24 h ; T0]
labs_pre_t0_eicu <- function(key) {
  x <- eicu_query(sprintf(
    "SELECT l.patientunitstayid, l.labname, l.labresultoffset, l.labresult FROM {lab} l JOIN k ON l.patientunitstayid = k.patientunitstayid
     WHERE l.labname IN (%s) AND l.labresult IS NOT NULL AND l.labresultoffset <= k.t0
       AND l.labresultoffset >= k.t0 - CASE WHEN l.labname = 'creatinine' THEN 7 * 1440 ELSE 1440 END",
    paste0("'", LAB_NAMES_EICU, "'", collapse = ", ")), register = list(k = key[, .(patientunitstayid, t0)]), lab_pre_t0 = TRUE)
  x[, var := names(LAB_NAMES_EICU)[match(labname, LAB_NAMES_EICU)]]
  x <- merge(x, key[, .(patientunitstayid, t0)], by = "patientunitstayid")
  stopifnot(all(x$labresultoffset <= x$t0))
  rng <- c(PHYSIO_RANGES_V4, list(creatinine = c(0.1, 25)))
  x[, ok := { r <- rng[[var[1]]]; is.null(r) | (labresult >= r[1] & labresult <= r[2]) }, by = var]
  attr_rng <- x[, .(n = .N, n_out_of_range = sum(!ok)), by = var]
  x <- x[ok == TRUE]
  list(values = x, range_report = attr_rng)
}

#' Créatinine de baseline (minimum sur 7 j), dernière valeur avant T0, AKI à T0
#' (définition MIMIC : dernière valeur >= 1,5 x baseline ou >= +0,3 mg/dL par
#' rapport au minimum des 48 h précédant cette dernière valeur)
creatinine_t0_eicu <- function(labv) {
  cr <- labv[var == "creatinine"][order(patientunitstayid, labresultoffset)]
  b <- cr[, .(baseline_creat_min7d = min(labresult), creat_last_pre_t0 = labresult[.N], t_last = labresultoffset[.N],
              tmax_creat = max(labresultoffset), n_creat_7d = .N), by = patientunitstayid]
  ref <- merge(cr, b[, .(patientunitstayid, t_last)], by = "patientunitstayid")[labresultoffset < t_last & labresultoffset >= t_last - 48 * 60,
                                                                                .(creat_48h_ref = min(labresult)), by = patientunitstayid]
  b <- merge(b, ref, by = "patientunitstayid", all.x = TRUE)
  b[, aki_at_t0 := as.integer(creat_last_pre_t0 >= 1.5 * baseline_creat_min7d | (!is.na(creat_48h_ref) & creat_last_pre_t0 - creat_48h_ref >= 0.3))]
  b[]
}

#' Dialyse avant T0 (treatment), IRC terminale (antécédents, diagnostics <= T0)
renal_exclusions_eicu <- function(key) {
  rrt <- eicu_query("SELECT t.patientunitstayid, min(t.treatmentoffset) AS t_rrt FROM {treatment} t JOIN k ON t.patientunitstayid = k.patientunitstayid
                     WHERE t.treatmentoffset < k.t0 AND regexp_matches(lower(t.treatmentstring), 'renal\\|dialysis\\|(hemodialysis|c v v h|peritoneal dialysis|ultrafiltration)')
                     GROUP BY 1", register = list(k = key[, .(patientunitstayid, t0)]))
  ph <- eicu_query("SELECT DISTINCT patientunitstayid FROM {pastHistory}
                    WHERE regexp_matches(lower(pasthistorypath), 'renal failure - (hemodialysis|peritoneal dialysis)')")
  dx <- eicu_query("SELECT DISTINCT d.patientunitstayid FROM {diagnosis} d JOIN k ON d.patientunitstayid = k.patientunitstayid
                    WHERE d.diagnosisoffset <= k.t0 AND (regexp_matches(lower(d.diagnosisstring), 'esrd|end stage renal') OR d.icd9code LIKE '%585.6%')",
                   register = list(k = key[, .(patientunitstayid, t0)]))
  data.table(patientunitstayid = key$patientunitstayid, rrt_pre_t0 = as.integer(key$patientunitstayid %in% rrt$patientunitstayid),
             esrd = as.integer(key$patientunitstayid %in% c(ph$patientunitstayid, dx$patientunitstayid)))
}

#' Population eICU complète (Phase 0 + critères biologiques et rénaux), puis
#' premier séjour éligible par patient
build_population_eicu <- function(orders, pat, hosp_ok) {
  ec <- expected_counts_eicu(orders, pat, hosp_ok, first_per_patient = FALSE)
  st <- ec$cohort; flow <- ec$flow
  add <- function(step, d) flow <<- rbind(flow, d[, .(step = step, n = .N, n_ptz = sum(treatment == "ptz"), n_mero = sum(treatment == "meropenem"))])
  key <- st[, .(patientunitstayid, t0)]
  lab <- labs_pre_t0_eicu(key); cr <- creatinine_t0_eicu(lab$values)
  st <- merge(st, cr, by = "patientunitstayid", all.x = TRUE)
  st <- st[!is.na(baseline_creat_min7d)]; add("Baseline creatinine in [T0 - 7 d; T0]", st)
  st <- st[aki_at_t0 == 0L]; add("No AKI at T0", st)
  rx <- renal_exclusions_eicu(st[, .(patientunitstayid, t0)])
  st <- merge(st, rx, by = "patientunitstayid")
  st <- st[rrt_pre_t0 == 0L]; add("No kidney replacement therapy before T0", st)
  st <- st[esrd == 0L]; add("No end-stage kidney disease", st)
  st <- st[order(uniquepid, hospitaldischargeyear, patienthealthsystemstayid, unitvisitnumber)][, .SD[1], by = uniquepid]
  add("First eligible stay per patient (population)", st)
  # recul observable pour les ordres de médicaments : depuis la première admission en réa de l'hospitalisation
  fa <- pat[, .(first_icu_h = min(-hospitaladmitoffset) / 60), by = patienthealthsystemstayid]
  st <- merge(st, fa, by = "patienthealthsystemstayid", all.x = TRUE)
  st[, lookback_h := pmax(0, t0_hosp - first_icu_h)]
  attr(st, "flow") <- flow; attr(st, "labs") <- lab
  st
}

# -----------------------------------------------------------------------
# Covariables harmonisées (fenêtres relatives à T0, toutes <= T0)
# -----------------------------------------------------------------------
CULTURE_SITES_EICU <- c(blood = "cultures\\|blood", urine = "cultures\\|urine", respiratory = "cultures\\|(sputum|bal|tracheal|bronch|pleural)",
                        abdominal = "cultures\\|(peritoneal|stool|bile|abdom)|c\\. difficile", skin_soft_tissue_bone = "cultures\\|(wound|surgical specimen|tissue|abscess|bone|joint|skin)",
                        other = "cultures\\|(csf|catheter tip|biopsy|other|body fluid)")
COMORB_PATTERNS_EICU <- list(
  ckd_priorhosp = list(ph = "renal insufficiency|renal failure", dx = "chronic kidney disease|chronic renal"),
  diabetes_priorhosp = list(ph = "diabetes", dx = "diabetes"),
  heart_failure_priorhosp = list(ph = "congestive heart failure", dx = "congestive heart failure|\\bchf\\b"),
  liver_disease_priorhosp = list(ph = "cirrhosis|liver transplant", dx = "cirrhosis|chronic liver|hepatic failure|portal hypertension"),
  cancer_or_heme_priorhosp = list(ph = "/cancer/|hematologic malignancy", dx = "cancer|malignan|lymphoma|leukemia|myeloma|metasta"),
  transplant_priorhosp = list(ph = "transplant", dx = "transplant"))

covariates_eicu <- function(pop, orders, dict) {
  key <- pop[, .(patientunitstayid, t0)]
  d <- pop[, .(patientunitstayid, uniquepid, patienthealthsystemstayid, hospitalid, treatment, t0, t0_hosp, age = age_num,
               baseline_creat_min7d, creat_last_pre_t0, aki_at_t0, lookback_h)]
  g <- eicu_query("SELECT patientunitstayid, gender, hospitaladmitoffset, unittype, unitadmitsource, hospitaladmitsource, apacheadmissiondx FROM {patient}")
  d <- merge(d, g, by = "patientunitstayid")
  d[, female := as.integer(gender == "Female")]
  d[, egfr_baseline := compute_egfr_ckd_epi_v4(baseline_creat_min7d, age, female)]
  # délai admission hospitalière -> T0 (approxime l'arrivée MIMIC) ; délai admission en réa -> T0 (eICU seulement)
  d[, log_h_arrival_to_T0 := log1p(pmax(0, (t0 - hospitaladmitoffset) / 60))]
  d[, log_h_icu_to_T0 := log1p(pmax(0, t0 / 60))]
  # biologie 24 h
  lv <- attr(pop, "labs")$values[patientunitstayid %in% d$patientunitstayid & var != "creatinine"]
  lv <- merge(lv, key, by = "patientunitstayid", suffixes = c("", ".k"))[labresultoffset >= t0 - 1440][order(patientunitstayid, labresultoffset)]
  for (v in names(LAB_SUMMARY_EICU)) {
    s <- lv[var == v, .(val = switch(LAB_SUMMARY_EICU[[v]], last = labresult[.N], min = min(labresult), max = max(labresult), mean = mean(labresult))), by = patientunitstayid]
    setnames(s, "val", paste0("lab_", v)); d <- merge(d, s, by = "patientunitstayid", all.x = TRUE)
  }
  # vasopresseur (perfusion ou ordre actif sur [T0 - 24 h ; T0])
  vi <- eicu_query("SELECT DISTINCT i.patientunitstayid, i.drugname FROM {infusionDrug} i JOIN k ON i.patientunitstayid = k.patientunitstayid
                    WHERE i.infusionoffset <= k.t0 AND i.infusionoffset >= k.t0 - 1440", register = list(k = key))
  vi <- vi[classify_drug_eicu(drugname) %in% "vasopressor", unique(patientunitstayid)]
  med_active <- function(cls, h, only_iv = TRUE) {
    keys <- unique(dict[drug_class %in% cls & (iv | !only_iv), .(drugname, drughiclseqno, routeadmin)])
    o <- eicu_query(sprintf("SELECT DISTINCT m.patientunitstayid FROM {medication} m
                     JOIN q ON m.drugname IS NOT DISTINCT FROM q.drugname AND m.drughiclseqno IS NOT DISTINCT FROM q.drughiclseqno AND m.routeadmin IS NOT DISTINCT FROM q.routeadmin
                     JOIN k ON m.patientunitstayid = k.patientunitstayid
                     WHERE m.drugordercancelled IS DISTINCT FROM 'Yes' AND m.drugstartoffset < k.t0
                       AND (m.drugstopoffset IS NULL OR m.drugstopoffset = 0 OR m.drugstopoffset >= k.t0 - %d)", h * 60), register = list(q = keys, k = key))
    o$patientunitstayid
  }
  d[, vasopressor_24h := as.integer(patientunitstayid %in% c(vi, med_active("vasopressor", 24)))]
  # ventilation invasive (traitement ou période de ventilation sur [T0 - 24 h ; T0])
  vt <- eicu_query("SELECT DISTINCT t.patientunitstayid FROM {treatment} t JOIN k ON t.patientunitstayid = k.patientunitstayid
                    WHERE t.treatmentoffset <= k.t0 AND t.treatmentoffset >= k.t0 - 1440
                      AND regexp_matches(lower(t.treatmentstring), 'mechanical ventilation') AND NOT regexp_matches(lower(t.treatmentstring), 'non-invasive')", register = list(k = key))
  vr <- eicu_query("SELECT DISTINCT r.patientunitstayid FROM {respiratoryCare} r JOIN k ON r.patientunitstayid = k.patientunitstayid
                    WHERE r.ventstartoffset <> 0 AND r.ventstartoffset <= k.t0 AND (r.ventendoffset = 0 OR r.ventendoffset >= k.t0 - 1440)", register = list(k = key))
  d[, vent_invasive_24h := as.integer(patientunitstayid %in% c(vt$patientunitstayid, vr$patientunitstayid))]
  # néphrotoxiques (ordres actifs sur [T0 - 48 h ; T0), toutes voies sauf topiques)
  d[, loop_diuretic_48h_pre := as.integer(patientunitstayid %in% med_active("loop_diuretic", 48, only_iv = FALSE))]
  d[, other_nephrotoxin_48h_pre := as.integer(patientunitstayid %in% med_active("other_nephrotoxin", 48, only_iv = FALSE))]
  # sites de culture (treatment, [T0 - 24 h ; T0]) — microLab quasi vide dans eICU
  cu <- eicu_query("SELECT t.patientunitstayid, lower(t.treatmentstring) AS s FROM {treatment} t JOIN k ON t.patientunitstayid = k.patientunitstayid
                    WHERE t.treatmentoffset <= k.t0 AND t.treatmentoffset >= k.t0 - 1440 AND regexp_matches(lower(t.treatmentstring), 'culture|c\\. difficile')", register = list(k = key))
  for (site in names(CULTURE_SITES_EICU)) d[, (paste0("site_", site)) := as.integer(patientunitstayid %in% cu[grepl(CULTURE_SITES_EICU[[site]], s), patientunitstayid])]
  # comorbidités : antécédents (histoire pré-admission) + diagnostics enregistrés <= T0
  ph <- eicu_query("SELECT patientunitstayid, lower(pasthistorypath) AS p FROM {pastHistory}")[patientunitstayid %in% d$patientunitstayid]
  dx <- eicu_query("SELECT d.patientunitstayid, lower(d.diagnosisstring) AS s FROM {diagnosis} d JOIN k ON d.patientunitstayid = k.patientunitstayid WHERE d.diagnosisoffset <= k.t0",
                   register = list(k = key))
  for (cm in names(COMORB_PATTERNS_EICU)) {
    pp <- COMORB_PATTERNS_EICU[[cm]]
    ids <- c(ph[grepl(pp$ph, p) & !grepl("renal failure - (hemodialysis|peritoneal)", p), patientunitstayid], dx[grepl(pp$dx, s), patientunitstayid])
    d[, (cm) := as.integer(patientunitstayid %in% ids)]
  }
  # vancomycine et aminosides avant T0 : 0 par construction (aucun antibactérien IV dans les 48 h)
  d[, `:=`(vanco_24h_pre = 0L, aminoglycoside_48h_pre = 0L)]
  # caractéristiques hôpital (nuisances eICU seulement)
  h <- eicu_query("SELECT hospitalid, numbedscategory, teachingstatus, region FROM {hospital}")
  d <- merge(d, h, by = "hospitalid", all.x = TRUE)
  d[, treatment := fifelse(treatment == "ptz", "PTZ", "meropenem")]
  setkey(d, patientunitstayid)
  d[]
}

# -----------------------------------------------------------------------
# Correspondance MIMIC -> eICU (statut identique / approchée / indisponible)
# -----------------------------------------------------------------------
covariate_mapping_eicu <- function() {
  m <- COVARIATES_V4[, .(var, label, mimic_window = window, type)]
  st <- function(v) fcase(v %in% c("age", "female", "baseline_creat_min7d", "creat_last_pre_t0", "egfr_baseline", "lab_bun", "lab_wbc", "lab_platelets",
                                   "lab_bilirubin", "lab_lactate", "lab_glucose", "lab_bicarbonate", "lab_sodium", "lab_potassium"), "identical",
                          v %in% c("charlson_score_priorhosp", "anchor_year_group", "c3g_resistance_12mo", "icu_at_t0"), "unavailable",
                          grepl("^site_", v), "unavailable",   # approximation par `treatment` non comparable (Phase 1 : ~1 % vs ~27 % d'hémocultures ; décision validée)
                          v %in% c("vanco_24h_pre", "aminoglycoside_48h_pre"), "constant (0 by design in both databases; excluded)",
                          default = "approximated")
  m[, status := st(var)]
  m[, eicu_definition := fcase(
    var == "age", "patient.age ('> 89' coded 90)", var == "female", "patient.gender",
    var %in% c("baseline_creat_min7d", "creat_last_pre_t0", "egfr_baseline"), "lab 'creatinine' in [T0 - 7 d; T0] (current ICU stay, negative offsets included); eGFR CKD-EPI 2021",
    grepl("^lab_", var), "lab (same name and summary) in [T0 - 24 h; T0]",
    var == "charlson_score_priorhosp", "No prior hospitalizations in eICU",
    grepl("_priorhosp$", var), "pastHistory (pre-admission history) and diagnosis entered at or before T0",
    var == "icu_at_t0", "Constant (1) in eICU: removed", var == "vasopressor_24h", "infusionDrug record or active IV medication order in [T0 - 24 h; T0]",
    var == "vent_invasive_24h", "treatment 'mechanical ventilation' (not non-invasive) or respiratoryCare ventilation period overlapping [T0 - 24 h; T0]",
    var == "log_h_arrival_to_T0", "Time from hospital admission (hospitaladmitoffset) to T0, log(1 + h)",
    var == "anchor_year_group", "Not available (2014-2015 only)",
    var %in% c("loop_diuretic_48h_pre", "other_nephrotoxin_48h_pre"), "Active medication order (any non-topical route) in [T0 - 48 h; T0) (orders, not administrations)",
    grepl("^site_", var), "Not comparable: microLab nearly empty; cultures charted in treatment in [T0 - 24 h; T0] were rare (approximation rejected after Phase 1)",
    var == "c3g_resistance_12mo", "Not available (no prior stays, no 12-month microbiology)",
    default = "Constant 0 by design (no IV antibacterial in the observable 48 h before T0)")]
  m[, eicu_window_ends_at_t0 := !status %in% "unavailable"]
  m
}

EICU_ONLY_NUISANCE_VARS <- c("log_h_icu_to_T0", "numbedscategory", "teachingstatus", "region", "unittype", "unitadmitsource")
