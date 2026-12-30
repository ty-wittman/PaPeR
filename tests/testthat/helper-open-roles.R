# Planted families for the tests of parents of unrecorded sex.
# Every test states who is truly whose parent; `Sex` is recorded only where it
# says so. Genotypes: `loci` loci with six equally common alleles, passed down
# the stated pedigree without errors, so that a true parent is never in doubt.

# rows: id, true mother, true father, sex as recorded ("F", "M", "?"), birth
# year. "-": not genotyped or a founder.
open_role_rows <- function(...) {
  m <- matrix(c(...), ncol = 5L, byrow = TRUE)
  parent <- function(x) ifelse(x == "-", NA_character_, x)
  data.frame(id = m[, 1L], dam = parent(m[, 2L]), sire = parent(m[, 3L]),
             sex = unname(c(F = 1L, M = 2L, `?` = NA)[m[, 4L]]), year = as.integer(m[, 5L]),
             stringsAsFactors = FALSE)
}

open_role_calls <- function(rows, loci = 40L, seed = 1L) {
  withr::with_seed(seed, {
    carried <- list(); waiting <- rows$id
    while (length(waiting)) for (id in waiting) {
      parents <- unlist(rows[rows$id == id, c("dam", "sire")])
      if (!all(is.na(parents) | parents %in% names(carried))) next
      carried[[id]] <- vapply(parents, function(parent)
        if (is.na(parent)) sample(6L, loci, TRUE) else
          carried[[parent]][cbind(seq_len(loci), sample(2L, loci, TRUE))], integer(loci))
      waiting <- setdiff(waiting, id)
    }
    calls <- t(vapply(rows$id, function(id) paste(pmin(carried[[id]][, 1L], carried[[id]][, 2L]),
      pmax(carried[[id]][, 1L], carried[[id]][, 2L]), sep = "/"), character(loci)))
    dimnames(calls) <- list(rows$id, sprintf("L%02d", seq_len(loci)))
    calls
  })
}

open_role_life <- function(rows) data.frame(ID = rows$id, Sex = rows$sex, BirthYear = rows$year)

open_role_control <- function(calls, ...) utils::modifyList(list(error_calibration = "none",
  frequencies = rep(list(rep(1 / 6, 6L)), ncol(calls))), list(...))

open_role_assign <- function(rows, calls = open_role_calls(rows), ...)
  assign_parents(calls, open_role_life(rows), Dropout = .005, Foreign = 5e-4,
                 control = open_role_control(calls, ...))

# One child's assigned parents, as text: mother, father, and those of unknown sex.
open_role_parents <- function(ped, child) {
  r <- ped[ped$id == child, ]
  named <- function(x) if (all(is.na(x))) "none" else paste(sort(x[!is.na(x)]), collapse = " and ")
  sprintf("mother %s, father %s, sex unknown %s", named(r$dam), named(r$sire),
          named(c(r$parent1_sex_unknown, r$parent2_sex_unknown)))
}
open_role_all <- function(ped, children) vapply(children, open_role_parents, "", ped = ped)

# One comparison of named individuals, stated in full when it fails.
expect_open_role <- function(actual, expected, rule, roles) testthat::expect_identical(actual, expected,
  info = sprintf("Rule: %s\nIndividuals: %s\nExpected: %s\nActual: %s", rule, roles,
    paste(names(expected), expected, sep = ": ", collapse = "; "), paste(names(actual), actual, sep = ": ", collapse = "; ")))

# The role table's row of one parent, as text.
open_role_basis <- function(ped, id) {
  t <- attr(ped, "inferred_sex"); r <- t[t$id == id, ]
  if (nrow(r) != 1L) return(sprintf("%d rows", nrow(r)))
  sprintf("%s, %s, mate %s, child %s, through %s, agreeing mates %d, linked parents %d", r$role, r$basis,
          r$mate, r$child, r$through, r$agreeing_mates, r$linked_parents)
}
