# Rule: a parent is assigned only when it leads, by the identity
# margin, everyone else who could stand in its place, also a candidate whose own
# evidence is too weak to assign it. That candidate still cannot be named. Four
# limits: a pair refused for one parent never stands against the other parent
# alone; a candidate that can only be the child's other parent contests nothing;
# and one that is clearly a relative of another kind, or that fits just as well
# as the child's own child, contests nobody.

source(test_path("helper-open-roles.R"), local = TRUE)

# Families at SNPs with equally common alleles, passed down the stated pedigree
# without errors. The seeds are families in which the stated situation arises.
snp_calls <- function(rows, loci, seed, leave_out = character()) withr::with_seed(seed, {
  carried <- list()
  for (i in seq_len(nrow(rows))) carried[[rows$id[i]]] <- vapply(c(rows$dam[i], rows$sire[i]), function(parent)
    if (is.na(parent)) sample(2L, loci, TRUE) else
      carried[[parent]][cbind(seq_len(loci), sample(2L, loci, TRUE))], integer(loci))
  calls <- t(vapply(carried, function(h) paste(pmin(h[, 1L], h[, 2L]), pmax(h[, 1L], h[, 2L]), sep = "/"),
                    character(loci)))
  dimnames(calls) <- list(rows$id, sprintf("s%02d", seq_len(loci)))
  calls[!rownames(calls) %in% leave_out, , drop = FALSE]
})
snp_control <- function(calls) list(error_model = "sequoia", Err = .005, error_calibration = "none",
  frequencies = rep(list(c(.5, .5)), ncol(calls)), MaxAgeParent = 6L)
life_of <- function(rows, calls) { r <- rows[match(rownames(calls), rows$id), ]
  data.frame(ID = r$id, Sex = r$sex, BirthYear = r$year) }
parents_of <- function(rows, calls, child = "K")
  open_role_parents(assign_parents(calls, life_of(rows, calls), control = snp_control(calls)), child)

# How much better the child's genotypes fit with these parents than with none:
# log10, by hand from Mendel's rules, without the program. A false parent may
# mismatch: the wrong allele is passed on with probability .005.
fit <- function(calls, child, mother = NULL, father = NULL) {
  second <- function(id) if (is.null(id)) .5 else c(`1/1` = .005, `1/2` = .5, `2/2` = .995)[calls[id, ]]
  m <- second(mother); f <- second(father); k <- calls[child, ]
  p <- ifelse(k == "1/1", (1 - m) * (1 - f), ifelse(k == "2/2", m * f, m * (1 - f) + f * (1 - m)))
  sum(log10(p / c(`1/1` = .25, `1/2` = .5, `2/2` = .25)[k]))
}
# Parenthood against the best other relationship of one candidate, log10 (the public value).
own_evidence <- function(rows, calls, given, child, candidate, side) {
  ped <- data.frame(id = rownames(calls), dam = NA_character_, sire = NA_character_)
  for (id in names(given)) ped[ped$id == id, c("dam", "sire")] <- given[[id]]
  ped[ped$id == child, side] <- candidate
  r <- calc_llr(ped, calls, life_of(rows, calls), control = snp_control(calls))
  r[[if (side == "dam") "LLRdam" else "LLRsire"]][r$id == child]
}
expect_parents <- function(actual, expected, rule, roles, values = "")
  expect_identical(actual, expected, info = sprintf("Rule: %s\nIndividuals: %s\nEvidence: %s\nExpected: %s\nActual: %s",
    rule, roles, values, expected, actual))
expect_situation <- function(holds, what, roles, values)
  expect_true(holds, info = sprintf("The planted situation: %s\nIndividuals: %s\nValues: %s", what, roles, values))

# T: K's true parent, no parents of its own known. F: not a relative, both parents known.
rival_family <- function(sex) open_role_rows("T", "-", "-", sex, 2, "M", "-", "-", "F", 0, "P", "-", "-", "M", 0,
  "F", "M", "P", sex, 2, "K", "-", "T", if (sex == "F") "M" else "F", 5)

test_that("a true parent too weak to assign still blocks a false one that fits worse", {
  for (sex in c("M", "F")) {
    side <- if (sex == "M") "sire" else "dam"; word <- if (sex == "M") "father" else "mother"
    roles <- sprintf("K: the child; T: its true %s, own parents unknown; F: not a relative, parents M and P genotyped", word)
    rows <- rival_family(sex); calls <- snp_calls(rows, 40L, 290L); known <- list(F = c("M", "P"))
    fits <- c(T = if (sex == "M") fit(calls, "K", father = "T") else fit(calls, "K", mother = "T"),
              F = if (sex == "M") fit(calls, "K", father = "F") else fit(calls, "K", mother = "F"))
    own <- c(T = own_evidence(rows, calls, known, "K", "T", side), F = own_evidence(rows, calls, known, "K", "F", side))
    values <- sprintf("T fits K %.2f and F %.2f log10 better than no parent; parenthood against the best other relationship: T %.2f, F %.2f (0.5 needed)",
      fits[["T"]], fits[["F"]], own[["T"]], own[["F"]])
    expect_situation(fits[["T"]] > fits[["F"]] + .5 && own[["T"]] < .5 && own[["T"]] > -2 && own[["F"]] > .5,
      "T fits better but falls short of the threshold; F passes it", roles, values)
    expect_parents(parents_of(rows, calls), "mother none, father none, sex unknown none",
      sprintf("F does not lead T, who could be the %s as well, so nobody is assigned", word), roles, values)
    alone <- calls[rownames(calls) != "T", ]
    expect_parents(parents_of(rows, alone), if (sex == "M") "mother none, father F, sex unknown none" else
      "mother F, father none, sex unknown none", "without T nobody contests the place: only T's evidence blocked F", roles, values)
  }
})

test_that("a pair refused for one parent does not stand against the other parent alone", {
  # B is the full brother (or sister) of K's true, ungenotyped second parent X.
  for (sex in c("M", "F")) {
    other <- if (sex == "M") "F" else "M"
    rows <- open_role_rows("G", "-", "-", "F", 0, "H", "-", "-", "M", 0, "X", "G", "H", sex, 2, "B", "G", "H", sex, 2,
      "D", "-", "-", other, 2, "K", "D", "X", "F", 5)
    calls <- snp_calls(rows, 60L, 18L, leave_out = c("G", "H", "X"))
    roles <- "K: the child; D: a true parent; X: the other true parent, not genotyped; B: X's full sibling"
    both <- if (sex == "M") fit(calls, "K", "D", "B") else fit(calls, "K", "B", "D")
    values <- sprintf("D alone fits K %.2f log10 better than no parent, D with B %.2f", fit(calls, "K", "D"), both)
    expect_situation(both > fit(calls, "K", "D") + .5, "the false pair fits better than D alone", roles, values)
    expect_parents(parents_of(rows, calls), if (sex == "M") "mother D, father none, sex unknown none" else
      "mother none, father D, sex unknown none", "B is refused, and D is assigned alone", roles, values)
  }
})

test_that("with one parent of the best pair contested, the other is assigned alone", {
  # B, K's older full brother, fits as K's father beside D better than S does.
  rows <- open_role_rows("D", "-", "-", "F", 0, "S", "-", "-", "M", 0, "B", "D", "S", "M", 2, "K", "D", "S", "F", 5)
  calls <- snp_calls(rows, 30L, 92L)
  roles <- "K: the child; D: its true mother; S: its true father; B: its older full brother"
  known <- list(B = c("D", "S"), K = c("D", NA))
  own <- own_evidence(rows, calls, known, "K", "B", "sire")
  values <- sprintf("fit with D and S %.2f, with D and B %.2f; B's parenthood against its best other relationship, beside D: %.2f",
    fit(calls, "K", "D", "S"), fit(calls, "K", "D", "B"), own)
  expect_situation(fit(calls, "K", "D", "S") < fit(calls, "K", "D", "B") + .5 && own < .5 && own > -2,
    "B is refused as father, but not clearly another relative, and S does not lead it", roles, values)
  expect_parents(parents_of(rows, calls), "mother D, father none, sex unknown none",
    "the father's place is contested and stays empty; nobody contests D", roles, values)
})

test_that("a candidate that is clearly another relative contests nobody", {
  # B, K's older full brother, fits K better than its father S does.
  rows <- open_role_rows("Q", "-", "-", "F", 0, "S", "-", "-", "M", 0, "B", "Q", "S", "M", 2, "K", "Q", "S", "F", 5)
  calls <- snp_calls(rows, 60L, 43L, leave_out = "Q")
  roles <- "K: the child; S: its true father; B: its older full brother; Q: their mother, not genotyped"
  own <- own_evidence(rows, calls, list(B = c(NA, "S")), "K", "B", "sire")
  values <- sprintf("S fits K %.2f and B %.2f log10 better than no parent; B's parenthood against its best other relationship: %.2f",
    fit(calls, "K", father = "S"), fit(calls, "K", father = "B"), own)
  expect_situation(fit(calls, "K", father = "B") > fit(calls, "K", father = "S") + .5 && own < -2,
    "B fits better, but another relationship explains it more than 100 times better than parenthood", roles, values)
  expect_parents(parents_of(rows, calls), "mother none, father S, sex unknown none", "B does not block S", roles, values)
})

test_that("a candidate that could as well be the child's own child contests nobody", {
  # O's birth year is only known to lie between P's and its own, so that by age it could be K's mother.
  rows <- open_role_rows("P", "-", "-", "F", 0, "K", "P", "-", "F", 3, "O", "K", "-", "F", 6)
  calls <- snp_calls(rows, 60L, 1L); life <- life_of(rows, calls)
  life$BY.min <- life$BY.max <- life$BirthYear
  life$BirthYear[3L] <- NA; life$BY.min[3L] <- 0L
  roles <- "K: the child; P: its true mother; O: K's own daughter, birth year 0 to 6"
  values <- sprintf("P fits K %.2f and O %.2f log10 better than no parent", fit(calls, "K", "P"), fit(calls, "K", "O"))
  expect_situation(fit(calls, "K", "O") > fit(calls, "K", "P") + .5, "O fits K better than P does", roles, values)
  found <- assign_parents(calls, life, control = snp_control(calls))
  expect_parents(open_role_parents(found, "K"), "mother P, father none, sex unknown none",
    "parent and child fit each other equally well, so O says nothing against P", roles, values)
  expect_parents(open_role_parents(found, "O"), "mother K, father none, sex unknown none",
    "with K's mother known, K is O's mother and not its daughter", roles, values)
})

test_that("a refused candidate contests only the places it can take", {
  # The first family again, with other sexes recorded. Z and C are T's mate and their child.
  rows <- rbind(rival_family("M"), open_role_rows("Z", "-", "-", "M", 2, "C", "T", "Z", "F", 5))
  calls <- snp_calls(rows, 40L, 290L)
  one <- function(T, F, keep) { r <- rows; r$sex[r$id == "T"] <- T; r$sex[r$id == "F"] <- F
    parents_of(r, calls[setdiff(rownames(calls), if (keep) character() else c("Z", "C")), ]) }
  roles <- "K: the child; T: refused although it fits K better than F; F: passes its own gates; C: child of T and the male Z"
  expect_parents(one(NA, 2L, FALSE), "mother none, father none, sex unknown none", "T of unrecorded sex could be the father: it contests F", roles)
  expect_parents(one(NA, NA, FALSE), "mother none, father none, sex unknown none", "neither sex recorded: they contest the same place", roles)
  expect_parents(one(1L, 2L, FALSE), "mother none, father F, sex unknown none", "T recorded female can only be the mother: F is not contested", roles)
  expect_parents(one(NA, 2L, TRUE), "mother none, father F, sex unknown none", "T is known as a mother through C and Z: F is not contested", roles)
})
