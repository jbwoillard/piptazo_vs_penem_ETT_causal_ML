# =============================================================================
# 61_hte_v3.1.R — (v3.1) seule la fonction utilitaire approx_admit_year_v31 est
#   conservée ; elle est appelée par build_master_v32 (R/upstream/70_master_v3.2.R)
# =============================================================================
# [publication] Fichier réduit aux définitions utilisées par run_upstream.R (1 sur 21).

#' Année d'admission réelle approximative (anchor_year_group réaligné)
approx_admit_year_v31 <- function(d) {
  mid <- as.numeric(substr(d$anchor_year_group, 1, 4)) + 1
  mid + (lubridate::year(d$admittime) - d$anchor_year)
}

