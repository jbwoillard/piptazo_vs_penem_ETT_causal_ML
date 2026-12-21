# =============================================================================
# fa_qa.R — Contrôle qualité des figures de l'article : TIFF (tiffinfo),
#   taille du texte, libellés sans nom de code, concordance des valeurs
#   affichées avec le Table 3 / results_master_v4.1 (eTable 11) et les tables
#   de flux, jeu de test non relu ; planche-contact
# =============================================================================

#' Propriétés d'un TIFF lues par tiffinfo (libtiff)
tiff_props_fa <- function(f) {
  x <- system2("tiffinfo", shQuote(f), stdout = TRUE, stderr = TRUE)
  g <- function(re) { l <- grep(re, x, value = TRUE); if (length(l)) l[1] else NA_character_ }
  wl <- g("Image Width"); res <- g("Resolution")
  data.table(width_px = as.integer(sub(".*Image Width: ([0-9]+).*", "\\1", wl)),
             height_px = as.integer(sub(".*Image Length: ([0-9]+).*", "\\1", wl)),
             res_x = as.numeric(sub(".*Resolution: ([0-9.]+), ([0-9.]+).*", "\\1", res)),
             res_y = as.numeric(sub(".*Resolution: ([0-9.]+), ([0-9.]+).*", "\\2", res)),
             res_unit = trimws(sub(".*Resolution: [0-9.]+, [0-9.]+ ?", "", res)),
             compression = trimws(sub(".*Compression Scheme: ", "", g("Compression Scheme"))),
             photometric = trimws(sub(".*Photometric Interpretation: ", "", g("Photometric Interpretation"))),
             samples = as.integer(sub(".*Samples/Pixel: ([0-9]+).*", "\\1", g("Samples/Pixel"))),
             bits = as.integer(sub(".*Bits/Sample: ([0-9]+).*", "\\1", g("Bits/Sample"))))
}

#' Plus petite taille de texte (pt) d'un ggplot : éléments du thème + couches texte
min_text_pt_fa <- function(p) {
  th <- p$theme
  els <- c("axis.text.x", "axis.text.y", "axis.title.x", "axis.title.y", "legend.text", "strip.text.x", "plot.tag")
  s_th <- unlist(lapply(els, function(e) { el <- tryCatch(ggplot2::calc_element(e, th), error = function(err) NULL)
    if (is.null(el) || inherits(el, "element_blank") || is.null(el$size)) NULL else el$size }))
  s_ly <- unlist(lapply(p$layers, function(l) if (inherits(l$geom, c("GeomText", "GeomLabel", "GeomRichText"))) l$aes_params$size * ggplot2::.pt))
  min(c(s_th, s_ly))
}

#' Toutes les chaînes affichées par un ggplot (axes, titres, légendes, textes)
strings_fa <- function(p) {
  b <- ggplot2::ggplot_build(p)
  s <- unlist(p$labels[c("x", "y")])
  for (pp in b$layout$panel_params) for (ax in c("x", "y")) s <- c(s, tryCatch(as.character(pp[[ax]]$get_labels()), error = function(e) NULL))
  for (sc in b$plot$scales$scales) s <- c(s, tryCatch(as.character(sc$get_labels()), error = function(e) NULL))
  for (l in b$data) if ("label" %in% names(l)) s <- c(s, as.character(l$label))
  if (!is.null(b$layout$layout$panel) && length(b$plot$facet$params$facets)) s <- c(s, as.character(unique(b$layout$layout[[names(b$plot$facet$params$facets)[1]]])))
  unique(s[!is.na(s) & nzchar(s)])
}
FORBIDDEN_FA <- "_|selected primary|initial estimates|interactive regression model|random-forest nuisance|\\[selected\\]|aki_icu7|\\blab |priorhosp|anchor"

nums_fa <- function(x) as.numeric(gsub(",", "", unlist(regmatches(x, gregexpr("-?[0-9][0-9,]*\\.?[0-9]*", x)))))

#' Concordance : valeurs affichées des Figures 2 et 3 = Table 3 / results_master
concordance_fa <- function(f2, f3, f3b) {
  rm <- fread(OUT("output_v4.1/results/results_master_v4.1.csv"))          # relu indépendamment
  t3 <- fread(OUT("output_v4/tables/table3_outcomes_v4.csv"))
  r1 <- function(x) round(100 * x, 1)
  out <- list()
  for (f in list(f3, f3b)) {
    fig <- f$displayed$figure[1]
    for (i in seq_len(nrow(f$rows))) { r <- f$rows[i]
      shown <- r$txt; ref <- rm[analysis_id == r$analysis_id]
      ok <- if (nrow(ref) == 0L) shown == "—" else isTRUE(all.equal(nums_fa(shown), c(r1(ref$rd), r1(ref$rd_lo), r1(ref$rd_hi)), tolerance = 1e-9))
      out[[length(out) + 1]] <- data.table(figure = fig, item = r$analysis_id, displayed = shown, reference = "results_master_v4.1 (eTable 11 / Figure 3 rows)", ok = ok) }
    for (s in c("test", "full")) {
      shown <- f$rows[estimator == "x_learner" & set == s, txt]
      t3row <- t3[grepl(if (s == "test") "primary analysis, held-out test set" else "secondary analysis, full cohort", Outcome)][["DR ATE [95% CI]"]]
      out[[length(out) + 1]] <- data.table(figure = fig, item = paste0("X-learner ", s, " vs Table 3"), displayed = shown, reference = paste("Table 3:", t3row),
                                           ok = length(t3row) == 1L && isTRUE(all.equal(nums_fa(shown), nums_fa(sub("percentage points", "", t3row)))))
    }
    n_leg <- nums_fa(f$displayed[element %like% "^legend", displayed])
    out[[length(out) + 1]] <- data.table(figure = fig, item = "N in legend", displayed = paste(n_leg, collapse = " / "), reference = "results_master n (B_test_primary, B_full_secondary)",
                                         ok = identical(n_leg, as.numeric(c(rm[analysis_id == "B_test_primary", n], rm[analysis_id == "B_full_secondary", n]))))
  }
  for (k in 1:3) {
    ref <- rm[analysis_id == paste0("B_test_tertile_", k)]
    lab <- f2$displayed[element == paste0("B_test_tertile_", k, " label"), displayed]
    nl <- f2$displayed[element == paste0("B_test_tertile_", k, " n"), displayed]
    out[[length(out) + 1]] <- data.table(figure = "MIMIC_Fig2", item = paste0("tertile ", k, " label"), displayed = gsub("\n", " ", lab), reference = "results_master_v4.1 B_test_tertile",
                                         ok = isTRUE(all.equal(nums_fa(lab)[c(1, 3, 4)], c(r1(ref$rd), r1(ref$rd_lo), r1(ref$rd_hi)))))
    out[[length(out) + 1]] <- data.table(figure = "MIMIC_Fig2", item = paste0("tertile ", k, " n"), displayed = gsub("\n", " ", nl), reference = "results_master_v4.1 B_test_tertile n",
                                         ok = tail(nums_fa(nl), 1) == ref$n && f2$tertile_n[k] == ref$n)
  }
  rbindlist(out)
}

#' N des Figures 1 : nombres requis présents, et tout nombre affiché provient des tables
flow_numbers_fa <- function(f1m, f1e) {
  rm <- fread(OUT("output_v4.1/results/results_master_v4.1.csv"))
  fl <- fread(OUT("output_v4/tables/flow_by_population_v4.csv"))[population == "B"]
  e1 <- fread(OUT("output_v4/tables/etable1_population_positivity_v4.csv"))[population == "B"]
  kn <- fread(OUT("output_eicu/tables/key_numbers_eicu.csv")); t3e <- fread(OUT("output_eicu/tables/table3_eicu_outcomes_ate.csv"))[analysis %like% "^eICU primary"]
  P <- rm[analysis_id == "B_test_primary"]; S <- rm[analysis_id == "B_full_secondary"]
  req_m <- c(S$n, S$n_ptz, S$n_mero, P$n, P$n_ptz, P$n_mero, e1[set == "derivation set", n])
  pool_m <- c(req_m, fl$n, fl$n_ptz, fl$n_meropenem, -diff(fl$n), fl[step == "unified_cohort", n_cefepime], e1$n, e1$n_ptz, e1$n_meropenem)
  const_m <- c(3.1, 70, 30, 90, 48, 5, 50, 25, 10, 24, 72, 6, 7, 0)    # protocole (version, %, fenêtres, plis)
  req_e <- c(kn[name %in% c("n_population", "n_hospitals_population", "n_primary_all", "n_population_mero", "mimic_n", "mimic_mero", "n_harmonized", "n_identical", "n_approximated", "n_hospitals_total", "n_hospitals_eligible"), value],
             t3e$n, t3e$n_mero, t3e$n_hospitals)
  const_e <- c(2.0, 256, 0, 3, 7)
  chk <- function(fig, txt, req, pool, const) {
    shown <- abs(nums_fa(paste(txt, collapse = "\n")))
    data.table(figure = fig, item = c("required N present", "no number outside the tables"),
               displayed = c(paste(fmtn_fa(sort(unique(req))), collapse = " / "), paste(setdiff(shown, c(pool, const)), collapse = " / ")),
               reference = "flow / positivity / key-number tables, results_master",
               ok = c(all(req %in% shown), all(shown %in% c(pool, const))))
  }
  rbind(chk("MIMIC_Fig1", f1m$texts, req_m, pool_m, const_m), chk("eICU_Fig1", f1e$texts, req_e, req_e, const_e))
}

#' Planche-contact : PNG 150 dpi à leur taille réelle, en mosaïque (3 colonnes)
contact_sheet_fa <- function(names, file = file.path(OUT_FA, "contact_sheet.png")) {
  im <- lapply(names, function(n) png::readPNG(file.path(OUT_FA, paste0(n, ".png"))))
  wpx <- vapply(im, function(x) dim(x)[2], 1); hpx <- vapply(im, function(x) dim(x)[1], 1)
  nc <- 3; nr <- ceiling(length(im) / nc); pad <- 60; lab_h <- 50
  cw <- max(wpx) + pad; rh <- vapply(seq_len(nr), function(r) max(hpx[((r - 1) * nc + 1):min(r * nc, length(im))]), 1) + pad + lab_h
  W <- nc * cw + pad; H <- sum(rh) + pad
  ragg::agg_png(file, width = W, height = H, units = "px", res = 150, background = "grey85")
  grid::grid.newpage()
  y0 <- H - pad / 2
  for (r in seq_len(nr)) { for (c in seq_len(nc)) { i <- (r - 1) * nc + c; if (i > length(im)) next
      x0 <- pad / 2 + (c - 1) * cw
      grid::grid.text(names[i], x = grid::unit(x0, "native"), y = grid::unit(y0 - lab_h / 2, "native"), just = "left",
                      gp = grid::gpar(fontsize = 11, fontface = "bold", fontfamily = FONT_FA), vp = grid::viewport(xscale = c(0, W), yscale = c(0, H)))
      grid::grid.raster(im[[i]], x = grid::unit(x0, "native"), y = grid::unit(y0 - lab_h, "native"), width = grid::unit(wpx[i], "native"), height = grid::unit(hpx[i], "native"),
                        just = c("left", "top"), vp = grid::viewport(xscale = c(0, W), yscale = c(0, H))) }
    y0 <- y0 - rh[r] }
  invisible(dev.off()); file
}
