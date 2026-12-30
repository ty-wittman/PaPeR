# Rule: a genotyped parent whose sex is not recorded is
# assigned like any other. The same two parents the other way round are the same
# answer, never a rival to it, and nothing arbitrary (input order, storage
# column) settles which is the mother: the role is reported as open.
#
# Planted families (all genotyped unless said otherwise; "?": sex not recorded):
#   X ?, Y ?       parents;  K1, K2, K3  children of X and an ungenotyped parent;
#   Q1, Q2         children of X and Y;  W ?  mates with Y: R is their child.

source(test_path("helper-open-roles.R"), local = TRUE)
one_parent <- "X (sex not recorded) is the only genotyped parent of each child"

test_that("one parent of unknown sex is assigned to one child or to several, with an open role", {
  one <- open_role_rows("X", "-", "-", "?", 0, "K1", "X", "-", "F", 2)
  expect_open_role(open_role_all(open_role_assign(one), "K1"),
    c(K1 = "mother none, father none, sex unknown X"),
    "a parent of unknown sex is assigned and its role left open", one_parent)
  three <- rbind(one, open_role_rows("K2", "X", "-", "M", 3, "K3", "X", "-", "?", 4))
  ped <- open_role_assign(three)
  expect_open_role(open_role_all(ped, c("K1", "K2", "K3")),
    c(K1 = "mother none, father none, sex unknown X", K2 = "mother none, father none, sex unknown X",
      K3 = "mother none, father none, sex unknown X"),
    "all children of one parent of unknown sex are assigned it, and more children give no sex", one_parent)
  expect_open_role(c(X = open_role_basis(ped, "X")),
    c(X = "open, none, mate NA, child NA, through NA, agreeing mates 0, linked parents 1"),
    "the role table says that nothing settles the role", one_parent)
})

test_that("two parents of unknown sex are assigned together, neither called the mother", {
  rows <- open_role_rows("X", "-", "-", "?", 0, "Y", "-", "-", "?", 0, "W", "-", "-", "?", 0,
    "Q1", "X", "Y", "F", 2, "Q2", "X", "Y", "M", 3, "R", "W", "Y", "F", 3)
  roles <- "X and Y are the parents of Q1 and Q2, W and Y of R; none of the three has a recorded sex"
  ped <- open_role_assign(rows)
  expect_open_role(open_role_all(ped, c("Q1", "Q2", "R")),
    c(Q1 = "mother none, father none, sex unknown X and Y", Q2 = "mother none, father none, sex unknown X and Y",
      R = "mother none, father none, sex unknown W and Y"),
    "a pair of parents of unknown sex is one answer, not two rivals", roles)
  expect_open_role(c(W = open_role_basis(ped, "W")),
    c(W = "open, none, mate NA, child NA, through NA, agreeing mates 0, linked parents 3"),
    "parents linked by shared children are settled together or not at all", roles)
})

test_that("the order of the individuals changes neither the parents nor which roles are open", {
  rows <- open_role_rows("X", "-", "-", "?", 0, "Y", "-", "-", "?", 0, "W", "-", "-", "?", 0,
    "V", "-", "-", "?", 0, "M", "-", "-", "M", 0,
    "Q1", "X", "Y", "F", 2, "Q2", "X", "Y", "M", 3, "R", "W", "Y", "F", 3, "K", "V", "-", "?", 3, "S", "V", "M", "F", 4)
  calls <- open_role_calls(rows)
  children <- c("Q1", "Q2", "R", "K", "S")
  expected <- c(Q1 = "mother none, father none, sex unknown X and Y", Q2 = "mother none, father none, sex unknown X and Y",
    R = "mother none, father none, sex unknown W and Y", K = "mother V, father none, sex unknown none",
    S = "mother V, father M, sex unknown none")
  for (seed in 1:4) {
    order <- withr::with_seed(seed, sample(nrow(rows)))
    ped <- open_role_assign(rows[order, ], calls[order, ])
    expect_open_role(open_role_all(ped, children), expected,
      paste("no order of the input gives a parent a sex; order", paste(rows$id[order], collapse = " ")),
      "X, Y, W, V: parents of unrecorded sex; M: male, V's mate; Q1, Q2, R, K, S: their children")
  }
})

test_that("calc_llr values the parents of unknown sex as the search found them", {
  rows <- open_role_rows("X", "-", "-", "?", 0, "Y", "-", "-", "?", 0, "V", "-", "-", "?", 0, "M", "-", "-", "M", 0,
    "Q1", "X", "Y", "F", 2, "K1", "X", "-", "F", 3, "S", "V", "M", "F", 4)
  calls <- open_role_calls(rows)
  found <- open_role_assign(rows, calls, CalcLLR = TRUE)
  columns <- c("id", "dam", "sire", "parent1_sex_unknown", "parent2_sex_unknown")
  again <- calc_llr(found[columns], calls, open_role_life(rows), .005, 5e-4, control = open_role_control(calls))
  expect_equal(as.data.frame(again)[names(found)], as.data.frame(found), ignore_attr = TRUE, tolerance = 1e-12,
    info = "Rule: a result scored again from its own columns gives the same values")
  at <- function(id, column) found[found$id == id, column]
  expect_true(all(c(at("Q1", "LLRparent1"), at("Q1", "LLRparent2"), at("K1", "LLRparent1"), at("S", "LLRdam")) > .5),
    info = "Rule: true parents (X and Y of Q1, X of K1, V of S) exceed Tassign wherever they are named")
  expect_equal(at("Q1", "LLRpair"), min(at("Q1", "LLRparent1"), at("Q1", "LLRparent2")),
    info = "Rule: the pair's value is the smaller of its two parents', of either kind (Q1: X and Y)")
  expect_identical(c(at("Q1", "Parent1LLRStatus"), at("Q1", "DamLLRStatus"), at("Q1", "PairLLRStatus")),
    c("available", "not_assigned", "available"),
    info = "Rule: each column's status says whether a parent is named there (Q1: X and Y of unknown sex)")
  expect_identical(c(at("Q1", "OHparent1"), at("Q1", "OHparent2"), at("Q1", "MEpair")), c(0L, 0L, 0L),
    info = "Rule: error-free true parents have no opposite homozygotes or Mendelian errors (Q1: X and Y)")
  # Scored alone, a stated mother is taken to be the mother; stating it cannot contradict a recorded sex.
  stated <- data.frame(id = c("Q1", "K1"), dam = c("X", NA), sire = c("Y", "X"))
  expect_error(calc_llr(stated, calls, open_role_life(rows), .005, 5e-4, control = open_role_control(calls)),
    "inferred_role_conflict", info = "Rule: one individual (X), one sex: stated mother of Q1 and father of K1")
})

test_that("get_maybe_rel does not list an assigned parent of unknown sex, or its other children, as missed relatives", {
  rows <- open_role_rows("X", "-", "-", "?", 0, "C1", "X", "-", "F", 2, "C2", "X", "-", "M", 2)
  calls <- open_role_calls(rows)
  pairs <- function(ped) { m <- get_maybe_rel(calls, .005, 5e-4, Pedigree = ped, thresh = -Inf, control = open_role_control(calls))
    sort(paste(pmin(m$ID1, m$ID2), pmax(m$ID1, m$ID2))) }
  roles <- "X: parent of C1 and C2, sex not recorded, role open"
  expect_open_role(c(pairs = paste(pairs(NULL), collapse = "; ")), c(pairs = "C1 C2; C1 X; C2 X"),
    "without a pedigree every pair is listed at any LLR", roles)
  expect_open_role(c(pairs = paste(pairs(open_role_assign(rows, calls)), collapse = "; ")), c(pairs = ""),
    "pairs already related in the result are left out, whether or not the parent's role is known", roles)
})
