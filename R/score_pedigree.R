# Truth scoring for typed parentage pedigrees.

#' Score an inferred parentage pedigree against the truth
#'
#' Who the parents are and which one is the mother are scored apart. An
#' assigned parent of unknown sex counts among the \code{parents}, and neither
#' as the \code{dam} nor as the \code{sire}.
#'
#' @param inferred data.frame(id, dam, sire) from \code{assign_parents},
#'   with its columns for parents of unknown sex if it has them.
#' @param truth data.frame(id, dam, sire) ground truth.
#' @param typed_ids optional IDs of all genotyped individuals. When supplied,
#'   true parents that are not genotyped count as no parent, so assigning a
#'   parent on such a side is a false assignment.
#' @details Parents coded \code{NA}, \code{""} or \code{"0"} count as no
#'   parent. Individuals absent from \code{truth} are scored as having no true
#'   parents, with a warning.
#' @return list with \code{dam} and \code{sire}, the per-column counts: assigned,
#'   correct, wrong, missed, precision, recall, and true-null assignment
#'   accuracy; \code{parents}, the same counts of whether each individual named
#'   is a parent of that child, whichever column it is in; and \code{roles}, of
#'   the parents named correctly, how many are in the right role, in the wrong
#'   role, or open. An individual named in more than one column for a child
#'   counts once in \code{parents} and once in \code{roles}.
#' @examples
#' ex <- pap_example
#' first <- ex$LifeHistData$ID[ex$LifeHistData$BirthYear <= 2016]
#' ped <- assign_parents(ex$GenoM[first, ], ex$LifeHistData,
#'                       Dropout = 0.005, Foreign = 5e-4)
#' str(score_pedigree(ped, ex$Pedigree, typed_ids = first))
#' @export
score_pedigree <- function(inferred, truth, typed_ids = NULL) {
  # Numeric IDs take the spelling used in their own table, else in the others.
  known <- unique(c(.pedigree_ids(inferred), .pedigree_ids(truth), .written_ids(typed_ids)))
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
    truth <- .typed_truth(truth, .id_text(typed_ids, .pedigree_ids(truth)))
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
  parents <- function() {
    named <- vapply(c("dam", "sire", .open_parent_columns), function(column)
      if (column %in% names(inferred)) .parent_names(inferred[[column]]) else rep(NA_character_, nrow(inferred)),
      character(nrow(inferred)))
    dim(named) <- c(nrow(inferred), 4L)
    dam <- .parent_names(tr$dam); sire <- .parent_names(tr$sire)
    same <- function(x, y) !is.na(x) & !is.na(y) & x == y
    # An individual counts once for a child, at the first column that names it.
    once <- !is.na(named)
    for (j in 2:4) for (k in seq_len(j - 1L)) once[, j] <- once[, j] & !same(named[, j], named[, k])
    is_dam <- same(named, dam); is_sire <- same(named, sire)
    right <- once & (is_dam | is_sire)
    # Its role is what the mother and father columns say of it; wrong if either is.
    as_dam <- same(named, named[, 1L]); as_sire <- same(named, named[, 2L])
    wrong_role <- (as_dam & !is_dam) | (as_sire & !is_sire)
    assigned <- sum(once); correct <- sum(right)
    genotyped <- sum(!is.na(dam)) + sum(!is.na(sire) & !same(sire, dam))
    list(parents = list(assigned = assigned, correct = correct, wrong = assigned - correct,
           missed = genotyped - correct, precision = correct / max(1, assigned),
           recall = correct / max(1, genotyped)),
         roles = list(right = sum(right & (as_dam | as_sire) & !wrong_role),
           wrong = sum(right & wrong_role), open = sum(right & !as_dam & !as_sire)))
  }
  c(list(dam = one(inferred$dam, tr$dam), sire = one(inferred$sire, tr$sire)), parents())
}

# The IDs written as text in a pedigree, whichever column they are in.
.pedigree_ids <- function(ped) if (is.data.frame(ped)) do.call(.written_ids,
  unname(as.list(ped)[intersect(c("id", "dam", "sire", .open_parent_columns), names(ped))]))

# id and the parent columns as character, with parents coded "" or "0" as NA.
# Numeric IDs take the spelling of `first`, then of the table's own text
# columns, then of `known`.
.plain_pedigree <- function(ped, name, known = NULL, first = NULL) {
  if (!is.data.frame(ped) || !all(c("id", "dam", "sire") %in% names(ped)))
    stop(name, " must contain id, dam, and sire", call. = FALSE)
  own <- .pedigree_ids(ped)
  parents <- intersect(c("dam", "sire", .open_parent_columns), names(ped))
  out <- data.frame(id = .id_text(ped$id, first, own, known), stringsAsFactors = FALSE)
  out[parents] <- lapply(ped[parents], .parent_names, first, own, known)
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
