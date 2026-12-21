# =============================================================================
# fa_eicu_fig1.R — eICU Figure 1 : schéma de l'étude (même contenu que
#   fig1_eicu_schema, recomposé à 180 mm, texte 8 pt ; nombre d'initiateurs de méropénème ajouté
#   dans la boîte primaire, Q8 du plan)
# Sources : key_numbers_eicu.csv, table3_eicu_outcomes_ate.csv
# =============================================================================

fig_eicu1_fa <- function() {
  kn <- fread(OUT("output_eicu/tables/key_numbers_eicu.csv"))
  K <- function(n) { v <- kn[name == n, value]; stopifnot(length(v) == 1L); v }
  t3 <- fread(OUT("output_eicu/tables/table3_eicu_outcomes_ate.csv"))
  prim <- t3[analysis %like% "^eICU primary"][1]; stopifnot(nrow(prim) == 1L)
  f <- fmtn_fa
  txt <- c(
    sprintf("MIMIC-IV population B\n%s patients (%s meropenem)\nAKI by day 7", f(K("mimic_n")), f(K("mimic_mero"))),
    sprintf("Transportable X-learner\n%s harmonized covariates\n(%s identical, %s approximated)", f(K("n_harmonized")), f(K("n_identical")), f(K("n_approximated"))),
    "Frozen model (SHA-256)\n+ baseline-risk model\n+ MIMIC-IV tertile and\nquintile cut-offs",
    sprintf("eICU-CRD v2.0: %s hospitals\n%s with data coverage", f(K("n_hospitals_total")), f(K("n_hospitals_eligible"))),
    sprintf("Eligible first ICU stays\n%s (%s meropenem)\n%s hospitals", f(K("n_population")), f(K("n_population_mero")), f(K("n_hospitals_population"))),
    sprintf("Primary: hospitals using both drugs\n%s hospitals, %s patients\n(%s with evaluable AKI;\n%s meropenem)", f(prim$n_hospitals), f(K("n_primary_all")), f(prim$n), f(prim$n_mero)),
    "Frozen predictions,\npropensity scores, positivity\nand balance (no outcome read)",
    "SAP primary\nDR average effect (clustered)\nHTE validation:\nQini + AUTOC rule",
    "SAP secondary and sensitivity\noutcomes, pooled leave-region-out,\nper-protocol, look-back, MI",
    "Additional (not in the SAP)\ngeneric ML, PATH, eGFR curves,\nvancomycin, policy tree, BCF")
  col <- c(1, 1, 1, 2, 2, 2, 2, 3, 3, 3)
  xc <- c(30, 90, 150)[col]; w <- 54
  fill <- c(rep("#DCE6F2", 3), rep("#F2F2F2", 4), rep(COL_PINK_FA, 2), "#EDEDED")
  h <- box_h_fa(txt)
  H <- 0; gap <- 7; y <- numeric(length(txt))
  hdr <- 9                                              # bande des en-têtes de colonnes
  col_h <- tapply(h, col, sum) + gap * (tabulate(col) - 1)
  H <- max(col_h) + hdr + 6
  for (cc in 1:3) { top <- H - hdr - 2; for (i in which(col == cc)) { y[i] <- top - h[i] / 2; top <- top - h[i] - gap } }
  boxes <- data.table(x = xc, y = y, w = w, h = h, txt = txt, fill = fill)
  b <- function(i) y[i] - h[i] / 2; t <- function(i) y[i] + h[i] / 2
  arrows <- rbind(
    data.table(x = 30, xend = 30, y = b(1:2), yend = t(2:3)),
    data.table(x = 30 + w / 2, xend = 90 - w / 2, y = y[3], yend = y[3]),
    data.table(x = 90, xend = 90, y = b(4:6), yend = t(5:7)),
    data.table(x = 90 + w / 2, xend = 150 - w / 2, y = y[7], yend = y[8:10]))
  dash <- list(annotate("rect", xmin = 90 - w / 2 - 2.5, xmax = 90 + w / 2 + 2.5, ymin = b(7) - 2.5, ymax = H - hdr + 0.5,
                        fill = NA, colour = "grey50", linetype = 2, linewidth = 0.3),
               annotate("text", x = c(30, 90, 150), y = H - hdr / 2 - 0.5,
                        label = c("Derivation (MIMIC-IV)", "eICU, blinded to outcomes (Phases 0–3)", "After logged unblinding"),
                        size = pt2size(PT_FA[["box"]]), fontface = "italic", family = FONT_FA))
  p <- box_diagram_fa(boxes, arrows, W_FA, H, extra = dash)
  list(plot = p, h = H, components = list(p), texts = boxes$txt,
       displayed = disp_fa("eICU_Fig1", "box text", boxes$txt))
}
