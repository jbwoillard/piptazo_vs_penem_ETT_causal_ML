# =============================================================================
# fa_00_setup.R — Figures de l'article (demandes des co-auteurs) : thème à la taille
#   d'impression, export TIFF 600 dpi LZW / PDF vectoriel / PNG, libellés
#   propres, lecteurs des résultats sauvegardés
# Aucun résultat n'est recalculé : tout est lu dans les objets sauvegardés.
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
Sys.setenv(V4_OUT = "output_v4.1")
invisible(lapply(sort(list.files("R/v4", pattern = "^v4_.*\\.R$", full.names = TRUE)), source))
invisible(lapply(sort(list.files("R/v4.1", pattern = "^v41_.*\\.R$", full.names = TRUE)), source))

OUT_FA <- OUT("output_figures_article")
dir.create(OUT_FA, showWarnings = FALSE)
# le jeu de test MIMIC-IV n'est pas relu : l'empreinte du journal d'accès, relevée au chargement, ne doit pas changer
md5_access_fa <- function() unname(tools::md5sum(OUT(OUT("output_v4/logs/test_set_access.log"))))
MD5_ACCESS_FA <- md5_access_fa()
md5_access_ok_fa <- function() identical(md5_access_fa(), MD5_ACCESS_FA)

# --- Dimensions, polices, couleurs (Cloceba, relevées dans le PDF) -------------
W_FA <- 180; H_MAX_FA <- 230; DPI_FA <- 600
FONT_FA <- "Arial"
PT_MIN_FA <- 7
PT_FA <- c(text = 8, axis = 8, title = 9, tag = 11, label = 7.5, box = 8)
pt2size <- function(pt) pt / ggplot2::.pt          # taille ggplot (mm) d'un texte en points
COL_RED_FA <- "#C0362C"; COL_BLUE_FA <- "#2B6CB0"; COL_GREY_FA <- "#8C8C8C"
COL_BAND_FA <- "#F5F5F5"; COL_PINK_FA <- "#F9EBE9"
COL_TERT_FA <- c(COL_BLUE_FA, COL_GREY_FA, COL_RED_FA)

theme_fa <- function() {
  theme_classic(base_size = PT_FA[["text"]], base_family = FONT_FA) +
    theme(axis.text = element_text(size = PT_FA[["axis"]], colour = "black"),
          axis.title = element_text(size = PT_FA[["title"]]),
          legend.text = element_text(size = PT_FA[["text"]]), legend.title = element_blank(),
          strip.text = element_text(size = PT_FA[["text"]], face = "bold"), strip.background = element_blank(),
          plot.tag = element_text(size = PT_FA[["tag"]], face = "bold"),
          plot.title = element_blank(), plot.subtitle = element_text(size = PT_FA[["text"]]),
          axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
          legend.key.size = unit(3.5, "mm"), plot.margin = margin(2, 2, 2, 2, "mm"))
}

#' Exporte une figure : TIFF RGB 600 dpi LZW, PDF vectoriel (cairo), PNG 150 dpi
#' (aperçu) ; optionnellement PNG 300 dpi pour un rapport
save_fa <- function(p, name, h_mm, w_mm = W_FA, report_png = NULL) {
  stopifnot(w_mm <= W_FA, h_mm <= H_MAX_FA)
  f <- function(ext) file.path(OUT_FA, paste0(name, ext))
  ragg::agg_tiff(f(".tiff"), width = w_mm, height = h_mm, units = "mm", res = DPI_FA, compression = "lzw", background = "white")
  print(p); invisible(dev.off())
  grDevices::cairo_pdf(f(".pdf"), width = w_mm / 25.4, height = h_mm / 25.4, family = FONT_FA)
  print(p); invisible(dev.off())
  ragg::agg_png(f(".png"), width = w_mm, height = h_mm, units = "mm", res = 150, background = "white")
  print(p); invisible(dev.off())
  if (!is.null(report_png)) {
    ragg::agg_png(report_png, width = w_mm, height = h_mm, units = "mm", res = 300, background = "white")
    print(p); invisible(dev.off())
  }
  data.table(figure = name, width_mm = w_mm, height_mm = h_mm)
}

# --- Formats ---------------------------------------------------------------------
fmtn_fa <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
pct1_fa <- function(x) sprintf("%.1f%%", 100 * x)                  # 0.0997 -> "10.0%"
ci_cloceba_fa <- function(rd, lo, hi) sprintf("%s (%s, %s)", pct1_fa(rd), pct1_fa(lo), pct1_fa(hi))

# --- Résultats sauvegardés ------------------------------------------------------
RM_FA <- function() fread(OUT("output_v4.1/results/results_master_v4.1.csv"))
row_fa <- function(rm, id) { r <- rm[analysis_id == id]; stopifnot(nrow(r) == 1L); r }

# --- Libellés propres des covariables (Table 2 abrégée) --------------------------
LABELS_FA <- c(
  age = "Age", female = "Female sex",
  baseline_creat_min7d = "Creatinine, baseline (min 7 d)", creat_last_pre_t0 = "Creatinine, last before T0",
  egfr_baseline = "eGFR, baseline", lab_bun = "Blood urea nitrogen, mean 24 h", lab_wbc = "White blood cells, last 24 h",
  lab_platelets = "Platelets, min 24 h", lab_bilirubin = "Bilirubin, max 24 h", lab_lactate = "Lactate, max 24 h",
  lab_glucose = "Glucose, last 24 h", lab_bicarbonate = "Bicarbonate, last 24 h", lab_sodium = "Sodium, last 24 h",
  lab_potassium = "Potassium, last 24 h",
  charlson_score_priorhosp = "Charlson comorbidity index", ckd_priorhosp = "Chronic kidney disease",
  diabetes_priorhosp = "Diabetes", heart_failure_priorhosp = "Heart failure", liver_disease_priorhosp = "Liver disease",
  cancer_or_heme_priorhosp = "Cancer or haematological malignancy", transplant_priorhosp = "Solid-organ or stem-cell transplant",
  icu_at_t0 = "In ICU at T0", vasopressor_24h = "Vasopressor, 24 h", vent_invasive_24h = "Invasive ventilation, 24 h",
  log_h_arrival_to_T0 = "Time from arrival to T0", loop_diuretic_48h_pre = "Loop diuretic, 48 h", other_nephrotoxin_48h_pre = "Other nephrotoxin, 48 h",
  site_blood = "Culture site: blood", site_urine = "Culture site: urine", site_respiratory = "Culture site: respiratory",
  site_abdominal = "Culture site: abdominal", site_skin_soft_tissue_bone = "Culture site: skin, soft tissue or bone",
  site_other = "Culture site: other", c3g_resistance_12mo = "Prior 3rd-gen. cephalosporin resistance or ESBL",
  lab_bilirubin_missing = "Bilirubin missing", lab_lactate_missing = "Lactate missing")
label_fa <- function(term) {
  out <- ifelse(term %in% names(LABELS_FA), LABELS_FA[term], NA_character_)
  per <- grepl("^anchor_year_group_", term)
  y <- sub("^anchor_year_group_", "", term[per]); out[per] <- paste0("Period: ", substr(y, 1, 4), "–", substr(y, 5, 8))
  if (anyNA(out)) stop("no clean label for: ", paste(term[is.na(out)], collapse = ", "))
  unname(out)
}

# --- Pondérations du love plot (formes distinctes : lisible en niveaux de gris) --
#  ordre : IPW avec le PS du doubly robust en premier, puis IPW logistique, OW, brut
love_scales_fa <- function(levels_in, labels_out) {
  cols <- setNames(c(COL_RED_FA, "#D98880", COL_BLUE_FA, "grey35"), labels_out)
  shp <- setNames(c(17, 2, 15, 1), labels_out)
  list(scale_colour_manual(values = cols, breaks = labels_out, name = NULL),
       scale_shape_manual(values = shp, breaks = labels_out, name = NULL))
}

#' Love plot (SMD seulement) : ld = data.table(lab, weighting, smd, block) ;
#' lab ordonné (facteur) ; ligne pointillée à |SMD| = 0,1
love_plot_fa <- function(ld, weight_labels, sep_y = NULL) {
  sc <- love_scales_fa(NULL, weight_labels)
  p <- ggplot(ld, aes(smd, lab, colour = weighting, shape = weighting)) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_vline(xintercept = c(-0.1, 0.1), linetype = 2, linewidth = 0.3, colour = "grey30")
  if (!is.null(sep_y)) p <- p + geom_hline(yintercept = sep_y, linewidth = 0.3, colour = "grey50")
  p + geom_point(size = 1.3, stroke = 0.5) + sc +
    labs(x = "Standardized mean difference (PTZ minus meropenem)", y = NULL) +
    theme_fa() + theme(axis.text.y = element_text(size = 7.5), legend.position = "bottom",
                       panel.grid.major.y = element_line(linewidth = 0.2, colour = "grey92")) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 2, byrow = TRUE))
}

#' Histogrammes miroirs (effectifs) : PTZ au-dessus, méropénème en dessous
mirror_fa <- function(ps, ptz, panel = NULL) {
  br <- seq(0, 1, by = 0.02)
  d <- data.table(ps = ps, ptz = ptz, panel = if (is.null(panel)) "all" else panel)
  h <- d[, { r <- rbindlist(lapply(c(TRUE, FALSE), function(a) { hh <- graphics::hist(ps[ptz == a], breaks = br, plot = FALSE)
    data.table(mid = hh$mids, count = hh$counts, treatment = if (a) "Piperacillin-tazobactam" else "Meropenem") })); r }, by = panel]
  h[, y := fifelse(treatment == "Piperacillin-tazobactam", count, -count)]
  h[, treatment := factor(treatment, levels = c("Piperacillin-tazobactam", "Meropenem"))]
  p <- ggplot(h, aes(mid, y, fill = treatment)) + geom_col(width = 0.02, colour = NA) + geom_hline(yintercept = 0, linewidth = 0.3) +
    scale_fill_manual(values = c(`Piperacillin-tazobactam` = COL_RED_FA, Meropenem = COL_BLUE_FA), name = NULL) +
    scale_y_continuous(labels = abs) + coord_cartesian(xlim = c(0, 1)) +
    labs(x = "Propensity score (probability of receiving piperacillin-tazobactam)", y = "Patients") +
    theme_fa() + theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
  if (!is.null(panel)) p <- p + facet_wrap(~panel, scales = "free_y")
  p
}

#' Diagramme en boîtes (Figures 1) : coordonnées en mm, texte en points
#' boxes = data.table(x, y, w, h, txt, fill[, fontface]) ; arrows = data.table(x, y, xend, yend)
box_diagram_fa <- function(boxes, arrows, w_mm, h_mm, extra = NULL) {
  if (!"fontface" %in% names(boxes)) boxes[, fontface := "plain"]
  p <- ggplot() +
    geom_segment(data = arrows, aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.35,
                 arrow = grid::arrow(length = grid::unit(1.6, "mm"), type = "closed"))
  if (!is.null(extra)) p <- p + extra
  p + geom_rect(data = boxes, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2, fill = fill), colour = "grey30", linewidth = 0.3) +
    geom_text(data = boxes, aes(x = x, y = y, label = txt, fontface = fontface), size = pt2size(PT_FA[["box"]]), lineheight = 0.95, family = FONT_FA) +
    scale_fill_identity() + coord_fixed(xlim = c(0, w_mm), ylim = c(0, h_mm), expand = FALSE) + theme_void(base_family = FONT_FA)
}
#' Hauteur (mm) d'une boîte de n lignes de texte à 8 pt
box_h_fa <- function(txt) { n <- lengths(regmatches(txt, gregexpr("\n", txt))) + 1; n * 3.55 + 3.2 }

#' Valeurs affichées (pour le test de concordance)
disp_fa <- function(figure, element, text) data.table(figure = figure, element = element, displayed = text)
