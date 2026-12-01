# =============================================================================
# v41_05_context.R — Phase E : positionnement clinique et bon usage (point 9 ;
#   docs/v4.1_plan.md, Phase E) : E1 tableau de littérature (DOI et registres
#   vérifiés le 2026-11-26), E2 contexte microbiologique et clinique par bras
#   (descriptif, post-T0), E3 textes « interpretation and stewardship » et
#   conclusion
# =============================================================================

# --- E1 -------------------------------------------------------------------
# Contenu extrait des résumés PubMed (E-utilities) et des fiches
# ClinicalTrials.gov (API v2) ; aucune valeur n'est recopiée d'une autre source.
# verified = DOI confirmé sur Crossref (titre) ou identifiant confirmé sur le registre.
LITERATURE_V41 <- data.table(
  ref = c("harris2018merino", "qian2023acorn", "nct07556107", "nct07818265", "hammond2017vptz", "luther2018vptz",
          "cannon2017vptz", "alshehri2022vptz", "alshehri2025vptz", "pan2024vptz"),
  group = c("a", "b", "d", "d", "c", "c", "c", "c", "c", "c"),
  study = c("Harris et al., JAMA 2018 (MERINO)", "Qian et al., JAMA 2023 (ACORN)", "VPS study (NCT07556107)", "NCT07818265",
            "Hammond et al., Clin Infect Dis 2017", "Luther et al., Crit Care Med 2018", "Cannon et al., Spartan Med Res J 2017 (PMID 33655128)",
            "Alshehri et al., Antibiotics 2022 (PMC9031739)", "Alshehri et al., BMC Infect Dis 2025", "Pan et al., J Antimicrob Chemother 2024"),
  id = c("10.1001/jama.2018.12163", "10.1001/jama.2023.20583", "NCT07556107", "NCT07818265", "10.1093/cid/ciw811", "10.1097/CCM.0000000000002769",
         "10.51894/001c.6440", "10.3390/antibiotics11040526", "10.1186/s12879-024-10227-0", "10.1093/jac/dkae410"),
  design = c("Randomized, open-label, non-inferiority trial", "Pragmatic randomized open-label comparative safety trial", "Randomized controlled trial (recruiting; estimated n = 852)",
             "Prospective observational comparative study (recruiting; estimated n = 304)", "Systematic review and meta-analysis (14 observational studies, 3,549 patients)",
             "Systematic review and meta-analysis (15 studies + 17 abstracts, >= 24,799 patients)", "Single-centre retrospective matched cohort (266 patients)",
             "Systematic review and meta-analysis (12 observational studies, 14,511 patients)", "Systematic review and meta-analysis (17 observational studies, 80,595 patients)",
             "Systematic review and network meta-analysis (70 studies, 76,638 patients)"),
  population = c("Adults with ceftriaxone-non-susceptible E. coli or K. pneumoniae bloodstream infection (definitive therapy)", "Adults hospitalized with acute infection, mostly enrolled in the emergency department (77% received vancomycin)",
                 "Patients receiving vancomycin with an anti-pseudomonal beta-lactam", "Patients receiving vancomycin with piperacillin-tazobactam or meropenem",
                 "Patients receiving vancomycin with or without piperacillin-tazobactam (adults and children)", "Adults, general and critically ill",
                 "Adults without pre-existing renal dysfunction receiving the combination >= 72 h", "Adults in general wards or ICU receiving the combination >= 48 h",
                 "Critically and non-critically ill patients", "Patients receiving vancomycin with an anti-pseudomonal beta-lactam"),
  comparison = c("PTZ vs meropenem", "PTZ vs cefepime", "Vancomycin + PTZ vs vancomycin + meropenem", "Vancomycin + PTZ vs vancomycin + meropenem",
                 "Vancomycin + PTZ vs vancomycin without PTZ", "Vancomycin + PTZ vs vancomycin, vancomycin + cefepime or carbapenem, or PTZ alone",
                 "Vancomycin + PTZ vs vancomycin + meropenem", "Vancomycin + PTZ vs vancomycin + meropenem", "Vancomycin + PTZ vs vancomycin + meropenem",
                 "Vancomycin + PTZ vs vancomycin + cefepime, meropenem or other beta-lactams"),
  aki_definition = c("Not an outcome in the abstract (nonfatal serious adverse events only); renal adverse events in the full text or supplement [TO VERIFY]",
                     "Highest KDIGO stage of AKI or death by day 14 (ordinal); major adverse kidney events at day 14", "Primary outcome: serum cystatin C (renal effects)",
                     "True nephrotoxicity vs pseudo-nephrotoxicity using serum creatinine and cystatin C", "As defined in the included studies (not stated in the abstract)",
                     "As defined in the included studies (not stated in the abstract)", "Creatinine rise >= 0.5 mg/dL or >= 50% above baseline during treatment",
                     "As defined in the included studies (not stated in the abstract)", "As defined in the included studies (not stated in the abstract)",
                     "Creatinine rise >= 0.3 mg/dL or >= 50%; stage 2-3 AKI"),
  result = c("30-day mortality 12.3% vs 3.7% (non-inferiority not shown); nonfatal serious adverse events 2.7% vs 1.6%",
             "Stage 3 AKI 7.5% (PTZ) vs 7.0% (cefepime), death 6.0% vs 7.6%; OR 0.95 (0.80-1.13); major adverse kidney events 8.8% vs 10.2%",
             "Ongoing; no result", "Ongoing; no result", "AKI: unadjusted OR 3.12 (2.04-4.78), adjusted OR 3.11 (1.77-5.47)",
             "Versus vancomycin + cefepime or carbapenem: OR 2.68 (1.83-3.91); in critically ill: OR 1.43 (0.83-2.47)",
             "AKI 25% vs 9.5% (p = 0.008); denominators inconsistent in the abstract (74/292 vs 266 patients evaluated)",
             "AKI: OR 2.31 (1.69-3.15); no difference in renal replacement therapy or mortality", "AKI: OR 2.02 (1.56-2.62); renal replacement therapy OR 1.55 (1.23-1.96); no difference in mortality",
             "Versus vancomycin + meropenem: AKI OR 2.26 (1.71-3.02); stage 2-3 AKI OR 1.96 (1.22-3.25); no difference in dialysis or mortality"),
  verified = TRUE)

#' Vérifie les DOI (Crossref) et les identifiants de registre (ClinicalTrials.gov)
verify_literature_v41 <- function(lit = LITERATURE_V41) {
  rbindlist(lapply(seq_len(nrow(lit)), function(i) {
    id <- lit$id[i]; Sys.sleep(0.2)
    if (grepl("^NCT", id)) {
      x <- tryCatch(jsonlite::fromJSON(paste0("https://clinicaltrials.gov/api/v2/studies/", id, "?fields=protocolSection.identificationModule,protocolSection.statusModule.overallStatus")), error = function(e) NULL)
      data.table(ref = lit$ref[i], id = id, returned = if (is.null(x)) NA_character_ else x$protocolSection$identificationModule$briefTitle,
                 status = if (is.null(x)) "unverified" else paste("verified (registry:", x$protocolSection$statusModule$overallStatus, ")"))
    } else {
      m <- tryCatch(jsonlite::fromJSON(paste0("https://api.crossref.org/works/", utils::URLencode(id, reserved = TRUE)))$message, error = function(e) NULL)
      data.table(ref = lit$ref[i], id = id, returned = if (is.null(m)) NA_character_ else gsub("\\s+", " ", gsub("<[^>]+>", "", m$title[1])),
                 status = if (is.null(m)) "unverified" else "verified (Crossref)")
    }
  }))
}

literature_md_v41 <- function(lit, ver) {
  grp <- c(a = "(a) Randomized trials comparing PTZ and meropenem", b = "(b) Randomized trials of PTZ vs another beta-lactam with a renal outcome",
           c = "(c) Cohorts and meta-analyses: vancomycin + PTZ vs vancomycin + meropenem (or other beta-lactams)", d = "(d) Ongoing studies")
  x <- merge(lit, ver[, .(ref, status)], by = "ref", sort = FALSE)
  out <- c("# Literature: piperacillin-tazobactam vs meropenem and acute kidney injury", "",
           "Generated by `R/v4.1/v41_05_context.R` (Phase E). Content from PubMed abstracts (E-utilities) and ClinicalTrials.gov records (API v2), 2026-11-26; every DOI checked on Crossref and every registry identifier on ClinicalTrials.gov (column `status`). `[TO VERIFY]` marks what the abstract does not report.", "")
  for (g in names(grp)) {
    y <- x[group == g]; if (!nrow(y)) next
    out <- c(out, paste("##", grp[[g]]), "", "| Study | Identifier | Design | Population | Comparison | AKI definition | Result | Check |", "|---|---|---|---|---|---|---|---|")
    out <- c(out, y[, sprintf("| %s | %s | %s | %s | %s | %s | %s | %s |", study, id, design, population, comparison, aki_definition, result, status)], "")
  }
  c(out, "## Not found", "", "- No randomized trial comparing PTZ and meropenem with AKI as a reported outcome was identified; the abstract of MERINO does not report AKI.")
}

# --- E2 -------------------------------------------------------------------
ENTEROBACTERALES_V41 <- "ESCHERICHIA|KLEBSIELLA|ENTEROBACTER|PROTEUS|SERRATIA|CITROBACTER|MORGANELLA|PROVIDENCIA|SALMONELLA|HAFNIA|KLUYVERA|RAOULTELLA"
.not_org_v41 <- "CANCELLED|NO GROWTH|^NEGATIVE|^POSITIVE FOR|SCREEN|MIXED|CONTAMINA|NOT DONE|NO FUNGUS"

#' Contexte microbiologique et clinique par bras (cohorte B, descriptif post-T0)
micro_context_v41 <- function(cov, micro, ab, popB) {
  key <- cov[, .(subject_id, hadm_id, T0, treatment)]
  m <- merge(micro, key, by = c("subject_id", "hadm_id"))
  m[, t := fcoalesce(charttime, chartdate + 86399)]
  m <- m[!is.na(t) & t >= T0 - 24 * 3600 & t <= T0 + 72 * 3600]   # prélèvements de [T0 - 24 h ; T0 + 72 h]
  org <- m[!is.na(org_name) & !grepl(.not_org_v41, toupper(org_name))]
  pos <- unique(org[, .(hadm_id)])[, positive := 1L]
  top <- unique(org[, .(hadm_id, treatment, org_name = toupper(org_name))])
  ent <- org[grepl(ENTEROBACTERALES_V41, toupper(org_name))]
  ent_pat <- unique(ent[, .(hadm_id)])
  r3 <- ent[grepl("CEFTRIAXONE|CEFTAZIDIME|CEFOTAXIME", toupper(ab_name)) & toupper(interpretation) %in% c("R", "I"), unique(hadm_id)]
  pse <- unique(org[grepl("PSEUDOMONAS AERUGINOSA", toupper(org_name)), .(hadm_id)])
  # cycle du traitement initial et suites (règle de la Phase B)
  a <- merge(ab[iv == 1L], key, by = c("subject_id", "hadm_id"))[, h := as.numeric(difftime(t, T0, units = "hours"))][h >= 0 & h <= 14 * 24]
  own <- a[(treatment == "PTZ" & abx_class == "ptz") | (treatment == "meropenem" & abx_class == "meropenem")][order(hadm_id, h)]
  crs <- own[, { hh <- c(h, Inf); i <- which(diff(hh) > 24)[1]; .(last_dose_h = h[i]) }, by = hadm_id]
  x <- merge(key, crs, by = "hadm_id", all.x = TRUE)
  x <- merge(x, popB[, .(hadm_id, end_h = as.numeric(difftime(fcoalesce(deathtime, dischtime), T0, units = "hours")))], by = "hadm_id")
  nxt <- merge(a, x[, .(hadm_id, last_dose_h)], by = "hadm_id")[h > last_dose_h & h <= last_dose_h + 48]
  apbl <- c("ptz", "meropenem", "carbapenem_other", "cefepime", "ceftazidime", "aztreonam")
  sw <- nxt[abx_class %in% apbl & !((treatment == "PTZ" & abx_class == "ptz") | (treatment == "meropenem" & abx_class == "meropenem")), .(other_apbl = TRUE), by = hadm_id]
  de <- nxt[abx_class == "other_antibacterial", .(other_ab = TRUE), by = hadm_id]
  x <- merge(merge(x, sw, by = "hadm_id", all.x = TRUE), de, by = "hadm_id", all.x = TRUE)
  x[, stopped_in_hosp := last_dose_h < 7 * 24 & (is.na(end_h) | end_h > last_dose_h + 24)]
  x[, deescalation := stopped_in_hosp & !(other_apbl %in% TRUE) & (other_ab %in% TRUE)]
  x <- merge(merge(merge(x, pos, by = "hadm_id", all.x = TRUE), ent_pat[, ent := 1L], by = "hadm_id", all.x = TRUE), pse[, pa := 1L], by = "hadm_id", all.x = TRUE)
  x <- merge(x, cov[, .(hadm_id, c3g_resistance_12mo, site_blood, site_urine, site_respiratory, site_abdominal, site_skin_soft_tissue_bone, site_other)], by = "hadm_id")
  x[, `:=`(positive = positive %in% 1L, ent = ent %in% 1L, pa = pa %in% 1L, ent_r3 = hadm_id %in% r3)]
  pct <- function(v, n = length(v)) sprintf("%s (%.1f)", format(sum(v), big.mark = ","), 100 * sum(v) / n)
  rows <- function(s) { n <- nrow(s); list(
    `Patients, n` = format(n, big.mark = ","),
    `Culture drawn 24 h before T0: blood, n (%)` = pct(s$site_blood == 1L), `Culture drawn 24 h before T0: urine, n (%)` = pct(s$site_urine == 1L),
    `Culture drawn 24 h before T0: respiratory, n (%)` = pct(s$site_respiratory == 1L), `Culture drawn 24 h before T0: abdominal, n (%)` = pct(s$site_abdominal == 1L),
    `Culture drawn 24 h before T0: skin, soft tissue or bone, n (%)` = pct(s$site_skin_soft_tissue_bone == 1L),
    `Positive culture drawn in [T0 - 24 h; T0 + 72 h], n (%)` = pct(s$positive),
    `Enterobacterales isolated, n (%)` = pct(s$ent),
    `Enterobacterales resistant (R or I) to a third-generation cephalosporin, n (% of patients with Enterobacterales)` = if (sum(s$ent)) pct(s$ent_r3[s$ent]) else "-",
    `Pseudomonas aeruginosa isolated, n (%)` = pct(s$pa),
    `Third-generation cephalosporin resistance or ESBL in the 12 months before T0, n (%)` = pct(s$c3g_resistance_12mo == 1L),
    `Time from the first to the last dose of the initial course, days, median [IQR] (0 = single dose)` = { q <- stats::quantile(s$last_dose_h / 24, c(.5, .25, .75), na.rm = TRUE); sprintf("%.1f [%.1f; %.1f]", q[1], q[2], q[3]) },
    `Initial course stopped within 7 days in hospital and replaced by a non-anti-pseudomonal antibacterial (de-escalation), n (%)` = pct(s$deescalation)) }
  tab <- data.table(Characteristic = names(rows(x[treatment == "PTZ"])), PTZ = unlist(rows(x[treatment == "PTZ"])), Meropenem = unlist(rows(x[treatment == "meropenem"])))
  pats <- top[, .N, by = .(treatment, org_name)][order(treatment, -N)][, .SD[1:8], by = treatment][!is.na(org_name)]
  pats <- merge(pats, x[, .(n_arm = .N), by = treatment], by = "treatment")[, pct := 100 * N / n_arm]
  list(table = tab, pathogens = pats, patient = x)
}

# --- E3 -------------------------------------------------------------------
stewardship_paragraph_v41 <- function(rm, ratio_c3g) {
  # Texte descriptif (valeurs calculées), sans interprétation
  r <- function(id) rm[analysis_id == id]
  f <- function(id) sprintf("%+.1f percentage points, 95%% CI %.1f to %.1f", 100 * r(id)$rd, 100 * r(id)$rd_lo, 100 * r(id)$rd_hi)
  sprintf(paste(
    "Stage 2-3 AKI: %s; change in blood urea nitrogen: %+.2f mg/dL (95%% CI %.2f to %.2f); in-hospital mortality: %s; persistent AKI: %s.",
    "Prior resistance to third-generation cephalosporins was %.0f times more frequent among meropenem than among PTZ initiators."),
    f("B_full_sec_aki_stage23_d7"), r("B_full_sec_bun_change_peak_d7")$rd, r("B_full_sec_bun_change_peak_d7")$rd_lo, r("B_full_sec_bun_change_peak_d7")$rd_hi,
    f("B_full_sec_death_inhosp"), f("B_full_sec_aki_persistent_48h"), ratio_c3g)
}

CONCLUSION_LAST_LINE_V41 <- "Randomized evidence on the renal effects of piperacillin-tazobactam versus meropenem is still lacking."
