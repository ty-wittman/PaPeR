# Rule: a parent is assigned only when it leads, by the margin, also a
# third-degree relative of the child by whatever path. The relationships with a
# stated path (half sibling, full or half aunt or uncle) run through the
# candidate's own parents. Once those are typed and assigned, they can say no
# more than "unrelated" where a few chance matches look like parenthood. The
# other proposed parent stays the child's parent in this comparison too, and the
# ages along a path nobody knows rule nothing out.

source(test_path("helper-open-roles.R"), local = TRUE)

# Genotypes locus by locus, by hand, at SNPs with equally common alleles. K: the child; B: the candidate mother, one
# year older than K; D and S: B's parents; C: K's true father. D and S are heterozygous wherever K and B say something about
# each other, so whatever runs through them is worth as much as no relationship.
planted <- function(match, opposite, beside_father = 0L) {
  part <- function(n, K, B, D, S, C) matrix(rep(c(K = K, B = B, D = D, S = S, C = C), n), 5L, dimnames = list(c("K", "B", "D", "S", "C"), NULL))
  calls <- cbind(part(match, "1/1", "1/1", "1/2", "1/2", "1/2"), part(opposite, "2/2", "1/1", "1/2", "1/2", "2/2"),
    part(beside_father, "1/2", "1/1", "1/2", "1/2", "2/2"),                            # says something about B only when C is K's father
    part(16L, "1/2", "1/1", "1/1", "1/2", "1/2"), part(16L, "1/2", "2/2", "1/2", "2/2", "1/2"),       # D and S are B's parents, and not K's
    part(14L, "2/2", "1/2", "1/2", "1/2", "2/2"))                                       # C is K's father; the others have no say
  colnames(calls) <- sprintf("s%02d", seq_len(ncol(calls))); calls
}
life <- data.frame(ID = c("K", "B", "D", "S", "C"), Sex = c(2L, 1L, 1L, 2L, 2L), BirthYear = c(5L, 4L, 3L, 3L, 3L))
settings <- function(calls, ...) c(list(error_model = "sequoia", Err = .005, error_calibration = "none",
  frequencies = rep(list(c(.5, .5)), ncol(calls))), list(...))
assigned <- function(calls, child = "K") open_role_parents(assign_parents(calls, life[match(rownames(calls), life$ID), ], control = settings(calls)), child)

# K's genotype given what its mother's side passes on, from Mendel's rules alone: log10, against no relationship. A parent
# that cannot have passed on K's allele is a misread genotype, probability .005.
lead <- function(calls, over, father = NULL) {
  two <- function(id) c(`1/1` = 0, `1/2` = .5, `2/2` = 1)[calls[id, ]]; k <- calls["K", ]; f <- if (is.null(father)) .5 else two(father)
  value <- function(m) { m <- pmin(pmax(m, .005), .995); f <- pmin(pmax(f, .005), .995)
    sum(log10(ifelse(k == "1/1", (1 - m) * (1 - f), ifelse(k == "2/2", m * f, m * (1 - f) + f * (1 - m))))) }
  b <- two("B"); d <- two("D"); s <- two("S")
  value(b) - switch(over, unrelated = value(.5), `half sibling` = max(value(d), value(s)), `full aunt` = value((d + s) / 2),
    `half aunt` = max(value((d + .5) / 2), value((s + .5) / 2)), `third degree` = value(b / 4 + .5 * 3 / 4))
}
stated <- c("unrelated", "half sibling", "full aunt", "half aunt")
report <- function(calls, father = NULL) paste("B's lead as K's mother, log10, by hand:", paste(sprintf("over %s %.2f", c(stated, "third degree"),
  vapply(c(stated, "third degree"), function(o) lead(calls, o, father), 0)), collapse = ", "), "(0.5 needed)")
expect_mother <- function(actual, expected, rule, roles, values) expect_identical(actual, expected,
  info = sprintf("Rule: %s\nIndividuals: %s\nValues: %s\nExpected: %s\nActual: %s", rule, roles, values, expected, actual))
roles <- "K: the child; B: the candidate mother, one year older; D and S: B's assigned parents"

test_that("a few chance matches do not make a mother of a candidate whose own parents are known", {
  calls <- planted(match = 10L, opposite = 1L)[c("K", "B", "D", "S"), ]; values <- report(calls)
  over <- vapply(c(stated, "third degree"), function(o) lead(calls, o), 0)
  expect_true(all(over[stated] > .8) && over[["third degree"]] < .3, info = paste("The planted situation: B leads every stated relationship and not a third-degree relative.", values))
  expect_mother(assigned(calls, "B"), "mother D, father S, sex unknown none", "B's own parents are assigned", roles, values)
  expect_mother(assigned(calls), "mother none, father none, sex unknown none", "B does not lead a third-degree relative by the margin", roles, values)
  expect_mother(assigned(calls[c("K", "B"), ]), "mother none, father none, sex unknown none",
    "with D and S not typed a half aunt is that relative: knowing B's parents must not turn the answer round", roles, values)
})

test_that("a true mother in the same position is assigned", {
  calls <- planted(match = 20L, opposite = 1L)[c("K", "B", "D", "S"), ]; values <- report(calls)
  expect_true(lead(calls, "third degree") > 1, info = paste("The planted situation: with one misread genotype B still leads a third-degree relative.", values))
  expect_mother(assigned(calls), "mother B, father none, sex unknown none", "enough evidence, also with one misread genotype", roles, values)
})

test_that("the father stays the child's father when the mother is compared with a third-degree relative", {
  calls <- planted(match = 10L, opposite = 1L, beside_father = 10L); who <- paste0(roles, "; C: K's true father")
  values <- paste0(report(calls), "; the same beside C: over third degree ", sprintf("%.2f", lead(calls, "third degree", "C")))
  expect_true(lead(calls, "third degree") < .3 && lead(calls, "third degree", "C") > 1.5,
    info = paste("The planted situation: only beside C does B lead a third-degree relative.", values))
  expect_mother(assigned(calls[c("K", "B", "D", "S"), ]), "mother none, father none, sex unknown none", "without C's genotype B is refused", who, values)
  expect_mother(assigned(calls), "mother B, father C, sex unknown none", "beside C, whose genotypes show which allele came from the mother, B is assigned", who, values)
})
