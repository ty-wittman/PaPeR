# Rule: the role of a parent of unrecorded sex is worked out
# from the present pedigree. One mate of recorded sex settles it for the parent
# and for everybody linked to it by shared children, in every child, earlier or
# later. So do hard age limits that leave one arrangement. The basis is
# reported. When the link goes, the role is open again. A pair that would need
# one role twice is not assigned, and is reported.

source(test_path("helper-open-roles.R"), local = TRUE)

test_that("a mate of recorded sex on a later child gives the role in every earlier one, and only while it is there", {
  rows <- open_role_rows("X", "-", "-", "?", 0, "M", "-", "-", "M", 0, "M2", "-", "-", "M", 0,
    "K1", "X", "-", "F", 2, "K2", "X", "-", "M", 3, "C1", "X", "M", "F", 6, "C2", "X", "M2", "F", 7)
  calls <- open_role_calls(rows); children <- c("K1", "K2", "C1")
  roles <- "X: parent of K1, K2, C1 and C2, sex not recorded; M, M2: males, fathers of C1 and C2"
  run <- function(without) open_role_assign(rows[!rows$id %in% without, ], calls[!rows$id %in% without, ])
  with_mate <- run(c("M2", "C2"))
  expect_open_role(open_role_all(with_mate, children),
    c(K1 = "mother X, father none, sex unknown none", K2 = "mother X, father none, sex unknown none",
      C1 = "mother X, father M, sex unknown none"),
    "one mate of recorded sex settles the parent's role for all its children", roles)
  expect_open_role(c(X = open_role_basis(with_mate, "X")),
    c(X = "mother, mate of recorded sex, mate M, child C1, through X, agreeing mates 1, linked parents 1"),
    "the role names the mate and child it rests on, and that it rests on one", roles)
  expect_open_role(c(X = open_role_basis(run(character()), "X")),
    c(X = "mother, mate of recorded sex, mate M, child C1, through X, agreeing mates 2, linked parents 1"),
    "a second mate of the same sex is counted", roles)
  expect_open_role(open_role_all(run(c("M", "M2", "C2")), children),
    c(K1 = "mother none, father none, sex unknown X", K2 = "mother none, father none, sex unknown X",
      C1 = "mother none, father none, sex unknown X"),
    "without the mate the role is open in every child", roles)
})

test_that("a wrong role says that it rests on one mate", {
  # F is C1's true father, but wrongly recorded as female, so X, the true mother, is read as the father.
  rows <- open_role_rows("X", "-", "-", "?", 0, "F", "-", "-", "F", 0, "K1", "X", "-", "F", 2, "C1", "X", "F", "F", 6)
  ped <- open_role_assign(rows)
  roles <- "X: true mother of K1 and C1, sex not recorded; F: C1's true father, recorded as female"
  expect_open_role(open_role_all(ped, "K1"), c(K1 = "mother none, father X, sex unknown none"),
    "a role follows the mate it rests on, right or wrong; the parent itself stays", roles)
  expect_open_role(c(X = open_role_basis(ped, "X")),
    c(X = "father, mate of recorded sex, mate F, child C1, through X, agreeing mates 1, linked parents 1"),
    "a role resting on one mate is visible as such", roles)
})

test_that("two linked groups joined by a later child get consistent roles", {
  # A x B and C x D are linked pairs of their own; J's parents A and C join them.
  rows <- open_role_rows("A", "-", "-", "?", 0, "B", "-", "-", "?", 0, "C", "-", "-", "?", 0, "D", "-", "-", "?", 0,
    "M", "-", "-", "M", 0, "Q1", "A", "B", "F", 2, "Q2", "D", "C", "F", 2, "J", "A", "C", "F", 3, "S", "A", "M", "F", 4)
  calls <- open_role_calls(rows); children <- c("Q1", "Q2", "J")
  roles <- "A, D: truly mothers, B, C: truly fathers, none recorded; Q1: A x B, Q2: D x C, J: A x C; M: male, mate of A"
  for (order in list(1:9, c(3, 4, 1, 2, 5:9), c(2, 1, 4, 3, 5, 7, 6, 8, 9))) {
    open <- order[!rows$id[order] %in% c("M", "S")]
    ped <- open_role_assign(rows[open, ], calls[open, ])
    expect_open_role(open_role_all(ped, children),
      c(Q1 = "mother none, father none, sex unknown A and B", Q2 = "mother none, father none, sex unknown C and D",
        J = "mother none, father none, sex unknown A and C"),
      "joining two open groups needs no parent dropped and settles no role", roles)
    expect_open_role(c(D = open_role_basis(ped, "D")),
      c(D = "open, none, mate NA, child NA, through NA, agreeing mates 0, linked parents 4"),
      "joined groups are settled together", roles)
    settled <- open_role_assign(rows[order, ], calls[order, ])
    expect_open_role(open_role_all(settled, children),
      c(Q1 = "mother A, father B, sex unknown none", Q2 = "mother D, father C, sex unknown none",
        J = "mother A, father C, sex unknown none"),
      "one mate of recorded sex settles everybody linked to its partner", roles)
    expect_open_role(c(D = open_role_basis(settled, "D")),
      c(D = "mother, mate of recorded sex, mate M, child S, through A, agreeing mates 1, linked parents 4"),
      "a role reached through linked parents names whose mate it rests on", roles)
  }
})

test_that("a pair that would need one role twice is not assigned and is reported", {
  # K carries one allele of X and one of Y at every locus, but both are mothers by their mates.
  rows <- open_role_rows("X", "-", "-", "?", 0, "Y", "-", "-", "?", 0, "M", "-", "-", "M", 0, "N", "-", "-", "M", 0,
    "C1", "X", "M", "F", 2, "C2", "Y", "N", "F", 2, "K", "X", "Y", "F", 5)
  ped <- open_role_assign(rows)
  roles <- "X, Y: sex not recorded, mothers of C1 (father M) and C2 (father N); K's genotype fits X and Y together"
  named <- unlist(ped[ped$id == "K", c("dam", "sire", "parent1_sex_unknown", "parent2_sex_unknown")])
  expect_true(sum(!is.na(named)) < 2L, info = paste(
    "Rule: one individual, one sex: two mothers are never a child's parents.", roles, "| assigned:", open_role_parents(ped, "K")))
  conflicts <- attr(ped, "role_conflicts")
  expect_open_role(c(conflict = paste(conflicts$child, conflicts$parent1, conflicts$parent2, collapse = ";")),
    c(conflict = "K X Y"), "the refused pair is reported with its child", roles)
})

test_that("age limits that differ between the sexes give a role when they leave one", {
  # X is two years older than K: old enough for a mother (1), too young for a father (3).
  rows <- open_role_rows("X", "-", "-", "?", 0, "Y", "-", "-", "?", 0, "K", "X", "-", "F", 2, "Q", "X", "Y", "F", 6)
  ped <- open_role_assign(rows, MinAgeParent = c(1, 3))
  roles <- "X: parent of K at age 2 and, with Y, of Q at age 6; neither sex recorded; mothers from age 1, fathers from age 3"
  expect_open_role(open_role_all(ped, c("K", "Q")),
    c(K = "mother X, father none, sex unknown none", Q = "mother X, father Y, sex unknown none"),
    "hard age limits settle a role, for the parent and its linked mate", roles)
  expect_open_role(c(X = open_role_basis(ped, "X"), Y = open_role_basis(ped, "Y")),
    c(X = "mother, age limits, mate NA, child K, through X, agreeing mates 0, linked parents 2",
      Y = "father, age limits, mate NA, child K, through X, agreeing mates 0, linked parents 2"),
    "age limits are named as the basis", roles)
  same <- open_role_assign(rows, MinAgeParent = 1)
  expect_open_role(open_role_all(same, "K"), c(K = "mother none, father none, sex unknown X"),
    "limits that are the same for both sexes settle nothing", roles)
})

test_that("a link that would settle a role the birth years cannot allow is refused", {
  # Mothers are at least 2 years older than their child, fathers at least 3. Y,
  # born in year 3 to 5, is K's mother (K: year 6), so Y was born by year 4, and
  # its parent U (year 2) can only be its mother.
  rows <- open_role_rows("U", "-", "-", "?", "2",  "F", "-", "-", "F", "2",  "Y", "U", "-", "F", "4",
                         "K", "Y", "-", "F", "6",  "C", "F", "U", "F", "7")
  years <- transform(open_role_life(rows), BY.min = BirthYear, BY.max = BirthYear)
  years[years$ID == "Y", c("BirthYear", "BY.min", "BY.max")] <- c(NA, 3L, 5L)
  calls <- open_role_calls(rows)
  ped <- assign_parents(calls, years, .005, 5e-4, control = open_role_control(calls, MinAgeParent = c(2, 3)))
  expect_open_role(open_role_all(ped, c("Y", "K", "C")),
    c(Y = "mother none, father none, sex unknown U", K = "mother Y, father none, sex unknown none",
      C = "mother none, father none, sex unknown U"),
    "F (female) as C's mother would make U a father, which its grandchild K's birth year rules out",
    "U: sex not recorded; Y: its daughter; K: Y's child; C: child of U and F by its genotype")
})
