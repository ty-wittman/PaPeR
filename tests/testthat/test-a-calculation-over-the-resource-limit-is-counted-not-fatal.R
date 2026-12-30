# Rule: a calculation above the memory or work limit of `pap_control()`
# is counted as unavailable. The search goes on without it, and it is never read
# as evidence: while the comparison of a child's likeliest parents has no value,
# nobody else becomes a parent of that child in their place.
#
# The family. GM and GF are the parents of the sister MO and the brother FA, who
# are the parents of the sister C1 and the brother C2, who are the parents of D1.
# All are genotyped and of known sex. To compare C1 + C2 as D1's parents, the
# genotypes of several relatives have to be held at once. At one very variable
# locus that is a table over the default limits (64 MiB, 400 million operations),
# which are also the smallest that can be set. At all other loci it is small.
#
# The trap: MO, truly D1's grandmother (its parents' mother), passes every test as
# D1's only parent. The parents who beat her are the ones without a value.

source(test_path("helper-open-roles.R"), local = TRUE)

family <- open_role_rows(
  "GM", "-", "-", "F", 1,  "GF", "-", "-", "M", 1,
  "MO", "GM", "GF", "F", 3,  "FA", "GM", "GF", "M", 3,
  "C1", "MO", "FA", "F", 5,  "C2", "MO", "FA", "M", 5,
  "D1", "C1", "C2", "F", 7)
roles <- paste("D1: the child; C1, C2: its true mother and father, sister and brother; MO, FA: the parents of C1 and C2, also",
  "sister and brother; GM, GF: the parents of MO and FA")
truth <- open_role_all(family, family$id)

# 40 ordinary loci and one with `alleles` alleles. The family carries four of
# those; the others are carried by unrelated individuals too young to be parents.
planted <- function(alleles) {
  others <- sprintf("N%02d", seq_len((alleles - 4L) / 2L))
  rows <- rbind(family, data.frame(id = others, dam = NA, sire = NA, sex = rep(1:2, length.out = length(others)), year = 9L))
  own <- 3L + 2L * seq_along(others)
  variable <- c(GM = "1/2", GF = "3/4", MO = "1/3", FA = "2/4", C1 = "1/2", C2 = "3/4", D1 = "1/3",
                setNames(sprintf("%d/%d", own, own + 1L), others))
  list(rows = rows, calls = cbind(open_role_calls(rows), V = variable[rows$id]),
       frequencies = c(rep(list(rep(1 / 6, 6L)), 40L), list(rep(1 / alleles, alleles))))
}

# The search, or the message it stopped with, and the native reasons for the
# calculations left without a value.
searched <- function(p, ...) {
  reasons <- character(); native <- PaPeR:::run_parentage_cpp
  testthat::local_mocked_bindings(.package = "PaPeR", run_parentage_cpp = function(compiled, compact, inputs) {
    z <- native(compiled, compact, inputs)
    reasons <<- c(reasons, as.character(z$likelihood_parallel_refusals$reason)); z
  })
  ped <- tryCatch(assign_parents(p$calls, open_role_life(p$rows), Dropout = .005, Foreign = 5e-4,
    control = list(error_calibration = "none", frequencies = p$frequencies, ...)), error = conditionMessage)
  list(ped = ped, reasons = unique(reasons))
}
expect_finished <- function(s, rule) {
  expect_true(is.data.frame(s$ped), info = sprintf("Rule: %s\nIndividuals: %s\nExpected: a pedigree\nActual: stopped with \"%s\"",
    rule, roles, if (is.data.frame(s$ped)) "" else s$ped))
  is.data.frame(s$ped)
}
expect_counted <- function(s, limit) {
  counts <- attr(s$ped, "unavailable")[c("unavailable_hypothesis_locus_cells", "program_refused_hypothesis_locus_cells")]
  expect_true(all(is.finite(counts) & counts > 0) && any(grepl(limit, s$reasons)), info = sprintf(paste(
    "Rule: a calculation over the limit is counted as unavailable, with its reason\nIndividuals: %s",
    "\nExpected: counts above 0, and a reason naming '%s'\nActual: %s; reasons: %s"), roles, limit,
    paste(names(counts), counts, sep = " ", collapse = ", "), paste(s$reasons, collapse = "; ")))
}

for (suite in c("S7", "S37")) test_that(sprintf("over the work limit the search finishes and nobody replaces the parents without a value (%s)", suite), {
  s <- searched(planted(24L), hypotheses = suite)
  if (!expect_finished(s, "a calculation over the work limit is counted, and the search finishes")) return(invisible())
  expect_counted(s, "elimination work exceeds 400M")
  expected <- truth; expected[["D1"]] <- "mother none, father none, sex unknown none"
  expect_open_role(open_role_all(s$ped, family$id), expected,
    "C1 + C2 have no value as D1's parents, so D1 gets no parent, and not its grandmother MO; all others keep their true parents", roles)
})

test_that("with room for the same calculation the true parents are assigned", {
  s <- searched(planted(24L), memory_mib = 256L, work_millions = 2000L)
  if (!expect_finished(s, "within raised limits the search finishes")) return(invisible())
  expect_open_role(open_role_all(s$ped, family$id), truth, "every calculation has a value, so every child gets its true parents", roles)
  counts <- attr(s$ped, "unavailable")[["unavailable_hypothesis_locus_cells"]]
  expect_identical(counts, 0, info = sprintf("Rule: within the limits nothing is unavailable\nIndividuals: %s\nExpected: 0\nActual: %s", roles, counts))
})

test_that("over the memory limit the search finishes and assigns only true parents", {
  s <- searched(planted(40L))
  if (!expect_finished(s, "a calculation over the memory limit is counted, and the search finishes")) return(invisible())
  expect_counted(s, "table exceeds 64 MiB")
  expected <- truth; expected[c("C1", "C2")] <- "mother none, father none, sex unknown none"
  expect_open_role(open_role_all(s$ped, family$id), expected,
    "with more alleles MO + FA have no value as the parents of C1 and C2 either: those two get no parent, never a wrong one, and D1 gets its true parents", roles)
})

test_that("the final LLR of parents without a value is unavailable, and the grandmother alone would have passed", {
  p <- planted(24L)
  scored <- function(mother, father) {
    ped <- p$rows[, c("id", "dam", "sire")]; ped[ped$id == "D1", c("dam", "sire")] <- c(mother, father)
    r <- tryCatch(calc_llr(ped, p$calls, open_role_life(p$rows), Dropout = .005, Foreign = 5e-4,
                           control = list(frequencies = p$frequencies)), error = conditionMessage)
    if (!is.data.frame(r)) return(list(text = paste("stopped with", r), llr = NA_real_))
    r <- r[r$id == "D1", ]
    list(text = sprintf("mother %s, father %s", r$DamLLRStatus, r$SireLLRStatus), llr = r$LLRdam)
  }
  pair <- scored("C1", "C2"); grandmother <- scored("MO", NA)
  expect_open_role(c(D1 = pair$text), c(D1 = "mother unavailable, father unavailable"), "a comparison over the limit has no LLR", roles)
  expect_true(is.na(pair$llr), info = sprintf("Rule: a comparison over the limit has no LLR\nIndividuals: %s\nExpected: NA\nActual: %s", roles, pair$llr))
  expect_true(isTRUE(grandmother$llr > .5), info = sprintf(paste("The planted trap: MO alone, truly D1's grandmother, leads every relationship as its mother",
    "\nIndividuals: %s\nExpected: an LLR above 0.5, the default threshold\nActual: %s (%s)"), roles, grandmother$llr, grandmother$text))
})
