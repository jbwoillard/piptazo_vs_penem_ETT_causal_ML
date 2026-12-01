# =============================================================================
# v4_01_population.R — Population unique B et sensibilités A, C
#   (docs/v4_focus_plan.md §4)
# =============================================================================
# Point de départ : cohorte unifiée v3.2 (master_v32.rds, gelée). Les critères
# hérités (premier épisode, >= 18 ans, baseline min 7 j, pas de RRT, pas
# d'ESRD) y sont déjà appliqués (R/57_). On ajoute :
#   - pas d'AKI à T0, PTZ ou méropénème ;
#   - nouvel utilisateur 90 j (aucune bêta-lactamine anti-pyocyanique) ;
#   - aucun antibactérien IV administré dans les 48 h ;
#   - AKI-J7 évaluable ;
#   - A : T0 <= 24 h après l'arrivée ; C : <= 72 h ; B : sans limite.

POP_MAX_H_V4 <- c(B = Inf, C = 72, A = 24)
POP_LABEL_V4 <- c(
  B = "B (primary): new users of PTZ or meropenem, no time limit from arrival",
  C = "C (sensitivity): as B, initiation <= 72 h after arrival",
  A = "A (sensitivity): as B, initiation <= 24 h after arrival")

#' @return data.table (une ligne par épisode) avec l'attribut "flow" (N par bras à chaque étape)
build_population <- function(def = c("B", "A", "C"), master) {
  def <- match.arg(def)
  steps <- list(
    list("unified_cohort", "First documented IV administration of PTZ, cefepime or meropenem (one episode per patient, adult, baseline creatinine, no RRT, no ESRD)", NULL),
    list("ptz_or_meropenem", "PTZ or meropenem at T0", quote(treatment %in% c("PTZ", "meropenem"))),
    list("no_aki_t0", "No AKI at T0", quote(aki_at_t0 == 0L)),
    list("new_user_90d", "No anti-pseudomonal beta-lactam in the 90 days before T0", quote(true_new_user_90d == 1L)),
    list("no_iv_abx_48h", "No IV antibacterial administered in the 48 h before T0", quote(any_iv_abx_48h_pre == 0L)),
    list("aki_d7_evaluable", "AKI by day 7 evaluable", quote(!is.na(aki_d7_v31))))
  if (is.finite(POP_MAX_H_V4[[def]]))
    steps[[length(steps) + 1]] <- list(paste0("within_", POP_MAX_H_V4[[def]], "h"),
                                       sprintf("Initiation <= %d h after arrival", POP_MAX_H_V4[[def]]),
                                       bquote(h_arrival_to_T0 <= .(POP_MAX_H_V4[[def]])))
  d <- copy(master); flow <- list()
  for (s in steps) {
    if (!is.null(s[[3]])) d <- d[eval(s[[3]], d) %in% TRUE]
    flow[[length(flow) + 1]] <- data.table(population = def, step = s[[1]], description = s[[2]], n = nrow(d),
                                           n_ptz = sum(d$treatment == "PTZ"), n_meropenem = sum(d$treatment == "meropenem"),
                                           n_cefepime = sum(d$treatment == "cefepime"))
  }
  d[, population := def]
  setkey(d, hadm_id)
  attr(d, "flow") <- rbindlist(flow)
  d
}

#' QA : A ⊂ C ⊂ B sur les hadm_id
qa_nested_populations_v4 <- function(pops) {
  data.table(check = c("A subset of C", "C subset of B"),
             ok = c(all(pops$A$hadm_id %in% pops$C$hadm_id), all(pops$C$hadm_id %in% pops$B$hadm_id)),
             details = sprintf("nA=%d nC=%d nB=%d", nrow(pops$A), nrow(pops$C), nrow(pops$B)))
}
