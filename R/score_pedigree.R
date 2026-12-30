# Truth scoring for typed parentage pedigrees.

#' Score an inferred parentage pedigree against the truth
#'
#' @param inferred data.frame(id, dam, sire) from \code{assign_parents}.
#' @param truth data.frame(id, dam, sire) ground truth.
#' @param typed_ids optional IDs of all genotyped individuals. When supplied,
#'   true parents that are not genotyped count as no parent, so assigning a
#'   parent on such a side is a false assignment.
#' @details Parents coded \code{NA}, \code{""} or \code{"0"} count as no
#'   parent. Individuals absent from \code{truth} are scored as having no true
#'   parents, with a warning.
#' @return list with per-parent (dam, sire) counts: assigned, correct, wrong,
#'   missed, precision, recall, and true-null assignment accuracy.
#' @examples
#' ex <- pap_example
#' first <- ex$LifeHistData$ID[ex$LifeHistData$BirthYear <= 2016]
#' ped <- assign_parents(ex$GenoM[first, ], ex$LifeHistData,
#'                       Dropout = 0.005, Foreign = 5e-4)
#' str(score_pedigree(ped, ex$Pedigree, typed_ids = first))
#' @export
score_pedigree <- function(inferred, truth, typed_ids = NULL) {
  # Numeric IDs take the spelling used in their own table, else in the others.
  known <- .written_ids(inferred$id, inferred$dam, inferred$sire,
                        truth$id, truth$dam, truth$sire, typed_ids)
  inferred <- .plain_pedigree(inferred, "inferred", known)
  truth <- .plain_pedigree(truth, "truth", known)
  for (name in c("inferred", "truth")) {
    ids <- get(name)$id
    if (anyDuplicated(ids))
      stop(name, " lists an individual more than once: ",
           paste(utils::head(unique(ids[duplicated(ids)]), 10L), collapse = ", "),
           call. = FALSE)
  }
  absent <- sum(!inferred$id %in% truth$id)
  if (absent)
    warning(absent, " individual(s) in inferred are absent from truth and are ",
            "scored as having no true parents", call. = FALSE)
  if (!is.null(typed_ids))
    truth <- .typed_truth(truth, .id_text(typed_ids, .written_ids(truth$id, truth$dam, truth$sire)))
  tr <- truth[match(inferred$id, truth$id), , drop = FALSE]
  one <- function(inf, tru) {
    truth <- tru
    genotyped_truth <- !is.na(truth)
    assigned <- !is.na(inf)
    correct  <- assigned & genotyped_truth & inf == truth
    correct_null <- !assigned & is.na(truth)
    wrong    <- assigned & (is.na(truth) | inf != truth)
    missed   <- genotyped_truth & !correct
    true_null <- is.na(truth)
    list(assigned = sum(assigned), correct = sum(correct),
         wrong = sum(wrong), missed = sum(missed),
         precision = sum(correct) / max(1, sum(assigned)),
         recall = sum(correct) / max(1, sum(genotyped_truth)),
         true_null = sum(true_null), correct_null = sum(correct_null),
         false_positive_true_null = sum(assigned & true_null),
         null_accuracy = sum(correct_null) / max(1, sum(true_null)))
  }
  list(dam = one(inferred$dam, tr$dam), sire = one(inferred$sire, tr$sire))
}

# id, dam and sire as character, with parents coded "" or "0" as NA.
# Numeric IDs take the spelling of `first`, then of the table's own text
# columns, then of `known`.
.plain_pedigree <- function(ped, name, known = NULL, first = NULL) {
  if (!is.data.frame(ped) || !all(c("id", "dam", "sire") %in% names(ped)))
    stop(name, " must contain id, dam, and sire", call. = FALSE)
  own <- .written_ids(ped$id, ped$dam, ped$sire)
  text <- function(x) .id_text(x, first, own, known)
  out <- data.frame(id = text(ped$id), dam = text(ped$dam), sire = text(ped$sire),
                    stringsAsFactors = FALSE)
  for (side in c("dam", "sire"))
    out[[side]][out[[side]] %in% c("", "0")] <- NA_character_
  out
}

# The truth restricted to genotyped individuals: a true parent that is not
# genotyped becomes NA.
.typed_truth <- function(truth, typed_ids) {
  if (!is.data.frame(truth) || !all(c("id", "dam", "sire") %in% names(truth)))
    stop("truth must contain id, dam, and sire", call. = FALSE)
  typed_ids <- unique(.id_text(typed_ids, truth$id))
  if (anyNA(typed_ids) || any(!nzchar(typed_ids)))
    stop("typed_ids must be nonmissing nonempty IDs", call. = FALSE)
  out <- truth[, c("id", "dam", "sire"), drop = FALSE]
  out$id <- as.character(out$id)
  out <- out[out$id %in% typed_ids, , drop = FALSE]
  for (side in c("dam", "sire")) {
    value <- as.character(out[[side]])
    value[is.na(value) | !nzchar(value) | value == "0" | !value %in% typed_ids] <- NA_character_
    out[[side]] <- value
  }
  out
}
