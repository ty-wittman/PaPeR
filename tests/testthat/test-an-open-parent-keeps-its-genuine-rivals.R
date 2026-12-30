# Rule: treating the two arrangements of the same parents as
# one answer removes no genuine rival. Another individual still competes at the
# same margin as when all sexes are recorded, and a parent whose role is open
# has to beat the rivals of both roles: its support is the lower of the two.

source(test_path("helper-open-roles.R"), local = TRUE)

# The last value of each child's identity margin (natural log), as the search recorded it.
margins <- function(rows, calls) {
  tables <- .pap_tables(calls, .005, 5e-4, pap_control(open_role_control(calls)))
  run <- .pap_search(calls, open_role_life(rows), tables, pap_control(open_role_control(calls)))
  d <- do.call(rbind, run$focal_summaries)
  d <- d[is.finite(d$identity_margin_ln), ]
  d <- d[!duplicated(d$focal, fromLast = TRUE), ]
  list(margin = setNames(d$identity_margin_ln, rows$id[d$focal]), pedigree = run$pedigree)
}

test_that("the parent's full sibling is as strong a rival whether or not sexes are recorded", {
  # C and its full sister S fit K equally well at most loci; C is the parent.
  rows <- open_role_rows("A", "-", "-", "F", 0, "B", "-", "-", "M", 0, "C", "A", "B", "F", 2, "S", "A", "B", "F", 2,
    "K", "C", "-", "F", 4)
  roles <- "K: child of C and an ungenotyped father; S: C's full sister; A, B: their parents"
  for (n in c(8L, 16L, 40L)) {
    calls <- open_role_calls(rows, n, seed = 4)
    recorded <- margins(rows, calls)
    open <- rows; open$sex[open$id %in% c("C", "S")] <- NA
    masked <- margins(open, calls)
    expect_equal(masked$margin[["K"]], recorded$margin[["K"]], tolerance = 1e-9,
      info = sprintf(paste("Rule: K's lead over the best other individual does not depend on whether C's and S's sexes",
        "are recorded. Individuals: %s; %d loci"), roles, n))
    named <- function(p) sort(unlist(p[p$id == "K", c("dam", "sire", "parent1_sex_unknown", "parent2_sex_unknown")]))
    expect_identical(unname(named(masked$pedigree)), unname(named(recorded$pedigree)),
      info = sprintf("Rule: the same parent is named, in whichever column. Individuals: %s; %d loci", roles, n))
  }
})

test_that("a parent whose role is open has the lower of its values as mother and as father", {
  # C's mother G is assigned, its father is not genotyped. K carries, at the
  # first `through` loci, the allele C had from that father, elsewhere G's. As
  # K's mother, C is not mistaken for a half sibling sharing G. As its father it
  # can be one sharing the unknown father.
  n <- 12L; roles <- "K: child of C and O, C's sex not recorded; G: C's mother; O: recorded male, female or not at all"
  life <- data.frame(ID = c("G", "C", "O", "K"), Sex = c(1L, NA, NA, 1L), BirthYear = c(0L, 3L, 3L, 5L))
  one <- function(through) {
    calls <- rbind(G = rep("1/2", n), C = rep("1/4", n), O = rep("5/6", n),
                   K = paste0(rep(c("4", "1"), c(through, n - through)), "/5"))
    colnames(calls) <- sprintf("L%02d", seq_len(n))
    value <- function(sex_of_O) {
      L <- life; L$Sex[3L] <- sex_of_O; open <- is.na(sex_of_O); none <- NA_character_
      p <- data.frame(id = c("K", "C"), dam = c(if (open) none else c("O", "C")[sex_of_O], "G"),
        sire = c(if (open) none else c("C", "O")[sex_of_O], none),
        parent1_sex_unknown = c(if (open) "C" else none, none), parent2_sex_unknown = c(if (open) "O" else none, none))
      r <- calc_llr(p, calls, L, .005, 5e-4, control = open_role_control(calls))[1L, ]
      found <- assign_parents(calls, L, .005, 5e-4, control = open_role_control(calls))
      list(llr = if (open) r$LLRparent1 else c(r$LLRsire, r$LLRdam)[sex_of_O],
           assigned = grepl("C", open_role_parents(found, "K")))
    }
    list(mother = value(2L), father = value(1L), open = value(NA_integer_))
  }
  for (through in c(6L, 10L, 12L)) {
    v <- one(through)
    expect_equal(v$open$llr, min(v$mother$llr, v$father$llr), tolerance = 1e-12,
      info = sprintf("Rule: an open parent's support is the lower of the two roles'. %s. As mother %.3f, as father %.3f, open %.3f log10 (%d loci through C's father)",
        roles, v$mother$llr, v$father$llr, v$open$llr, through))
    expect_identical(v$open$assigned, v$mother$assigned && v$father$assigned,
      info = sprintf("Rule: an open parent is assigned if it passes in both roles. %s. As mother %s, as father %s, open %s",
        roles, v$mother$assigned, v$father$assigned, v$open$assigned))
  }
  expect_true(v$mother$llr > .5 && v$father$llr < .5, info = sprintf(
    "The planted case decides: C passes as the mother (%.3f) and not as the father (%.3f). %s", v$mother$llr, v$father$llr, roles))
})

test_that("a parent's LLR is the same in either unknown-sex column, whatever the age limits", {
  # Three generations, no sex recorded, the middle one's birth years uncertain
  # by a year either way; mothers from age 1, fathers from age 2. The two
  # columns only name the parents, so exchanging them for every child must leave
  # every value as it was.
  family <- function(seed) withr::with_seed(seed, {
    generation <- rep(1:3, c(6L, 8L, 8L)); id <- paste0(c("A", "B", "C")[generation], c(1:6, 1:8, 1:8))
    pick <- function(half) vapply(seq_along(id), function(i) if (generation[i] == 1L) "-" else {
      older <- id[generation == generation[i] - 1L]
      sample(older[(seq_along(older) > length(older) / 2) == half], 1L)
    }, "")
    do.call(open_role_rows, as.list(rbind(id, pick(FALSE), pick(TRUE), "?",
      c(0, 2, 4)[generation] + sample(0:1, length(id), TRUE))))
  })
  for (seed in 1:3) {
    rows <- family(seed); calls <- open_role_calls(rows, 30L, seed)
    life <- transform(open_role_life(rows), BY.min = BirthYear, BY.max = BirthYear)
    middle <- grepl("^B", life$ID)
    life[middle, c("BirthYear", "BY.min", "BY.max")] <- cbind(NA, life$BirthYear[middle] - 1L, life$BirthYear[middle] + 1L)
    values <- function(first, second) {
      z <- calc_llr(data.frame(id = rows$id, dam = NA_character_, sire = NA_character_, parent1_sex_unknown = first,
        parent2_sex_unknown = second), calls, life, .005, 5e-4, control = open_role_control(calls, MinAgeParent = c(1, 2)))
      named <- do.call(rbind, Map(function(parent, llr) data.frame(link = paste(z[[parent]], "of", z$id), llr = z[[llr]])[!is.na(z[[parent]]), ],
        c("dam", "sire", "parent1_sex_unknown", "parent2_sex_unknown"), c("LLRdam", "LLRsire", "LLRparent1", "LLRparent2")))
      setNames(named$llr, named$link)[order(named$link)]
    }
    one <- values(rows$dam, rows$sire); other <- values(rows$sire, rows$dam)
    moved <- names(one)[is.na(other[names(one)]) != is.na(one) | abs(one - other[names(one)]) > 1e-9]
    expect_identical(moved[!is.na(moved)], character(), info = paste0(
      "Rule: which column names a parent of unknown sex carries no information.\nIndividuals: A, B, C are three generations; ",
      "'B1 of C2' is the parent B1 of C2 (seed ", seed, ").\nExpected: no value changes.\nActual: ",
      paste(sprintf("%s %.4f and %.4f", moved, one[moved], other[moved]), collapse = "; ")))
    expect_true(length(one) == 32L && all(is.finite(one)), info = paste(
      "Rule: every true parent can be compared. Expected 32 finite values; actual", sum(is.finite(one)), "of", length(one)))
  }
})
