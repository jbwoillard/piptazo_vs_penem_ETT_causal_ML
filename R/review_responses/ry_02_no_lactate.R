# =============================================================================
# ry_02_no_lactate.R — Sensibilité ATE eICU sans lactate (ni son indicateur)
#   dans les nuisances. Population
#   primaire, même fonction, même graine et même B que l'analyse primaire de la
#   Phase 4 ; la ligne primaire est d'abord reproduite à l'identique (contrôle).
#   Le modèle gelé n'est pas concerné (sa matrice X contient le lactate).
# Usage : Rscript R/review_responses/ry_02_no_lactate.R
# =============================================================================
options(warn = 1)
Sys.setenv(V4_OUT = "output_v4.1")
suppressPackageStartupMessages(library(data.table))
for (f in c(sort(list.files("R/v4", "^v4_.*\\.R$", full.names = TRUE)), sort(list.files("R/v4.1", "^v41_.*\\.R$", full.names = TRUE)),
            sort(list.files("R/eicu", "^eicu_.*\\.R$", full.names = TRUE)))) source(f)
B <- 1000L
map <- fread(TAB_E("covariate_mapping_mimic_eicu.csv")); harm <- map[status %in% c("identical", "approximated"), var]
spec <- readRDS(DERIN_V4("covariate_spec_v4.rds"))
spec_h <- spec_subset_eicu(spec, harm); spec_nl <- spec_subset_eicu(spec, setdiff(harm, "lab_lactate"))
de <- readRDS(DAT_E("covariates_eicu.rds")); oc <- readRDS(DAT_E("outcomes_locked.rds"))
d <- merge(de, oc, by = "patientunitstayid")
hm <- d[, .(n_ptz = sum(treatment == "PTZ"), n_mero = sum(treatment == "meropenem")), by = hospitalid]
dp <- d[hospitalid %in% hm[n_ptz >= 1 & n_mero >= 1, hospitalid]]

t0 <- Sys.time()
rep_p <- run_ate_eicu(dp, "aki_icu7", spec_h, TRUE, "Reproduction of the eICU primary analysis (control)", SEED_EICU, B)$est
nl <- run_ate_eicu(dp, "aki_icu7", spec_nl, TRUE, "Sensitivity: nuisance models without lactate (not in the SAP)", SEED_EICU, B)$est
prim <- fread(OUT("output_eicu/tables/table3_eicu_outcomes_ate.csv"))[analysis %like% "^eICU primary"]
chk <- data.table(check = "Primary AIPW reproduced exactly with run_ate_eicu (same seed, B)",
                  ok = isTRUE(all.equal(rep_p$rd, prim$rd, tolerance = 1e-10)) && isTRUE(all.equal(rep_p$rd_lo, prim$rd_lo, tolerance = 1e-10)),
                  details = sprintf("reproduced %.6f vs stored %.6f", rep_p$rd, prim$rd))
print(chk)
out <- rbind(rep_p, nl, fill = TRUE)
fwrite(out, OUT("output_eicu/tables/etable_eicu_no_lactate_ate.csv")); fwrite(chk, OUT("output_eicu/tables/ry_qa_no_lactate.csv"))
print(out[, .(analysis, n, rd = round(100 * rd, 2), lo = round(100 * rd_lo, 2), hi = round(100 * rd_hi, 2))])
log_e("phase_ry.log", sprintf("no-lactate sensitivity: RD %.4f [%.4f; %.4f]; primary reproduced: %s (%.1f min)", nl$rd, nl$rd_lo, nl$rd_hi, chk$ok,
                              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
