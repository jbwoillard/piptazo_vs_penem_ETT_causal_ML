# =============================================================================
# fa_mimic_fig1.R — MIMIC-IV Figure 1 : flux de la population B et pipeline
#   (même contenu que fig1_flow_pipeline_v41, recomposé à 180 mm, texte 8 pt)
# Sources : flow_by_population_v4.csv, etable1_population_positivity_v4.csv,
#   etable3_learner_selection_v4.csv
# =============================================================================

fig_mimic1_fa <- function() {
  fl <- fread(OUT("output_v4/tables/flow_by_population_v4.csv"))[population == "B"]
  e1 <- fread(OUT("output_v4/tables/etable1_population_positivity_v4.csv"))[population == "B"]
  sel <- fread(OUT("output_v4/tables/etable3_learner_selection_v4.csv"))[selected == TRUE]
  s <- function(st) { r <- fl[step == st]; stopifnot(nrow(r) == 1L); r }
  ex <- function(a, b) fmtn_fa(s(a)$n - s(b)$n)
  arms <- function(r) sprintf("PTZ %s, meropenem %s", fmtn_fa(r$n_ptz), fmtn_fa(r$n_meropenem))
  der <- e1[set == "derivation set"]; tst <- e1[set == "test set"]
  sel_lab <- sub(" \\(.*$", "", sel$label)

  main_txt <- c(
    sprintf("First documented IV administration of PTZ, cefepime or meropenem\n(MIMIC-IV 3.1; one episode per patient; adult; baseline creatinine;\nno RRT; no ESRD)  n = %s", fmtn_fa(s("unified_cohort")$n)),
    sprintf("PTZ or meropenem at T0  n = %s", fmtn_fa(s("ptz_or_meropenem")$n)),
    sprintf("No AKI at T0  n = %s", fmtn_fa(s("no_aki_t0")$n)),
    sprintf("New users: no anti-pseudomonal beta-lactam in 90 days  n = %s", fmtn_fa(s("new_user_90d")$n)),
    sprintf("No IV antibacterial in the 48 h before T0  n = %s", fmtn_fa(s("no_iv_abx_48h")$n)),
    sprintf("Population B: AKI by day 7 evaluable  n = %s\n(%s)", fmtn_fa(s("aki_d7_evaluable")$n), arms(s("aki_d7_evaluable"))))
  excl_txt <- c(sprintf("Cefepime first:\nn = %s", ex("unified_cohort", "ptz_or_meropenem")),
                sprintf("AKI at T0:\nn = %s", ex("ptz_or_meropenem", "no_aki_t0")),
                sprintf("Prior anti-pseudomonal\nbeta-lactam: n = %s", ex("no_aki_t0", "new_user_90d")),
                sprintf("IV antibacterial in the\nprevious 48 h: n = %s", ex("new_user_90d", "no_iv_abx_48h")),
                sprintf("AKI by day 7 not\nevaluable: n = %s", ex("no_iv_abx_48h", "aki_d7_evaluable")))
  pipe_txt <- c(
    sprintf("Derivation set (70%%)  n = %s\n(%s)", fmtn_fa(der$n), arms(der)),
    sprintf("Locked held-out test set (30%%)  n = %s\n(%s)", fmtn_fa(tst$n), arms(tst)),
    paste0("Model selection (derivation only, 5-fold CV)\n5 ITE learners ranked by 50% adjusted Qini,\n25% AUTOC, 25% C-for-benefit\nSelected: ", sel_lab),
    "Primary analysis (single access)\nSelected model and nuisances fitted on the\nderivation set: DR ATE of AKI by day 7;\nadjusted Qini, AUTOC, C-for-benefit; tertiles",
    paste0("Secondary analyses (full population B, 5-fold cross-fitting)\nDR ATE of the selected model; secondary outcomes; robustness across 10 estimators\n",
           "Sensitivity and exploratory (supplement): populations A (≤24 h) and C (≤72 h), per-protocol (IPCW),\n",
           "vancomycin joint strategies (6-h grace period), multiple imputation, complete cases"))

  # mise en page verticale (mm, du haut vers le bas)
  H <- 196; xm <- 60; wm <- 112; xe <- 152; we <- 50; gap <- 12.5
  hm <- box_h_fa(main_txt); ym <- numeric(6); top <- H - 2
  for (i in 1:6) { ym[i] <- top - hm[i] / 2; top <- top - hm[i] - gap }
  ye <- (ym[-6] - hm[-6] / 2 + ym[-1] + hm[-1] / 2) / 2
  hp <- box_h_fa(pipe_txt); xl <- 45; xr <- 135; wp <- 86
  y_split <- ym[6] - hm[6] / 2 - 9 - hp[1] / 2
  y_mod <- y_split - hp[1] / 2 - 8 - hp[3] / 2
  y_sec <- y_mod - hp[3] / 2 - 9 - hp[5] / 2
  stopifnot(y_sec - hp[5] / 2 > 1)
  off <- y_sec - hp[5] / 2 - 2          # rogne la marge basse : hauteur = contenu
  ym <- ym - off; ye <- ye - off; y_split <- y_split - off; y_mod <- y_mod - off; y_sec <- y_sec - off; H <- H - off
  boxes <- rbind(
    data.table(x = xm, y = ym, w = wm, h = hm, txt = main_txt, fill = "white"),
    data.table(x = xe, y = ye, w = we, h = box_h_fa(excl_txt), txt = excl_txt, fill = "grey95"),
    data.table(x = c(xl, xr, xl, xr, 90), y = c(y_split, y_split, y_mod, y_mod, y_sec), w = c(wp, wp, wp, wp, 176),
               h = hp, txt = pipe_txt, fill = "#F9EBE9"))
  bot <- function(i) ym[i] - hm[i] / 2; topm <- function(i) ym[i] + hm[i] / 2
  arrows <- rbind(
    data.table(x = xm, xend = xm, y = bot(1:5), yend = topm(2:6)),
    data.table(x = xm, xend = xe - we / 2, y = ye, yend = ye),
    data.table(x = c(xm, xm), xend = c(xl, xr), y = bot(6), yend = y_split + hp[1] / 2),
    data.table(x = c(xl, xr), xend = c(xl, xr), y = y_split - hp[1] / 2, yend = y_mod + hp[3] / 2),
    data.table(x = xl + wp / 2, xend = xr - wp / 2, y = y_mod, yend = y_mod),
    data.table(x = c(xl, xr), xend = c(xl + 15, xr - 15), y = y_mod - hp[3] / 2, yend = y_sec + hp[5] / 2))
  p <- box_diagram_fa(boxes, arrows, W_FA, H)
  list(plot = p, h = H, components = list(p), texts = boxes$txt,
       displayed = disp_fa("MIMIC_Fig1", "box text", boxes$txt))
}
