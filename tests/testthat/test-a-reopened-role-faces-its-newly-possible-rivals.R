# Rule: when the link that settled a role
# is dropped, the role is open again, and every assignment whose acceptance
# depended on it must face the rivals it had ruled out. A parent that does not
# lead an admissible new rival by the assignment margin is withdrawn.
#
# How the role is lost, in every case: the starting pedigree gives C1 a false
# mother, X, beside its true father M (male). That makes X, whose sex is not
# recorded, a mother. C1's true mother T resembles X and fits C1 better; when
# X and T are given their own mother in the first round, C1 is asked again and T
# replaces X. X's role is then open, after K, an older child, was settled.
#
# Genotypes are written out so that each lead is known: at `one` half as likely
# through a heterozygous parent (log10 2 for each such locus).

source(test_path("helper-open-roles.R"), local = TRUE)
loci <- 40L
draw <- function() matrix(sample(6L, 2L * loci, TRUE), loci, 2L)
passed <- function(parent) parent[cbind(seq_len(loci), sample(2L, loci, TRUE))]
another <- function(allele) allele %% 6L + 1L
as_calls <- function(all) {
  calls <- t(vapply(all, function(x) paste(pmin(x[, 1L], x[, 2L]), pmax(x[, 1L], x[, 2L]), sep = "/"), character(nrow(all[[1L]]))))
  colnames(calls) <- sprintf("L%02d", seq_len(ncol(calls)))
  calls
}

# X is K's father; Y, a mother by her mate N (father of C2), is K's true mother;
# Z, sex not recorded, resembles Y. While X counts as a mother, X with Y is
# impossible for K, and X with Z is accepted.
rival_pair <- function(fits_K) withr::with_seed(3, {
  one <- 1:8; two <- 9:16
  T <- draw(); M <- draw(); Y <- draw(); N <- draw()
  P <- cbind(T[, 1L], draw()[, 1L]); T[one, 2L] <- T[one, 1L]
  X <- T; X[one, 2L] <- another(T[one, 1L])
  Y[two, 2L] <- Y[two, 1L]; Z <- Y
  if (fits_K == "Y") Z[two, 2L] <- another(Y[two, 1L])
  if (fits_K == "Z") Y[two, 2L] <- another(Z[two, 1L])
  from_X <- passed(X); from_X[one] <- X[one, 2L]
  from_Y <- passed(Z); from_Y[two] <- Z[two, 1L]
  to_C2 <- passed(Y); if (fits_K == "Z") to_C2[two] <- Y[two, 2L]
  as_calls(list(P = P, T = T, M = M, X = X, Y = Y, Z = Z, N = N, K = cbind(from_Y, from_X),
                C1 = cbind(passed(T), passed(M)), C2 = cbind(to_C2, passed(N))))
})
life <- data.frame(ID = c("P", "T", "M", "X", "Y", "Z", "N", "K", "C1", "C2"),
  Sex = c(1L, 1L, 2L, NA, NA, NA, 2L, 1L, 1L, 1L), BirthYear = c(7L, 10L, 10L, 10L, 10L, 10L, 10L, 12L, 15L, 15L))
start <- data.frame(id = c("C1", "C2"), dam = c("X", "Y"), sire = c("M", "N"))
who <- paste("K: the child; X: its father, sex not recorded, first a mother by the false link to C1;",
  "Y: its true mother, a mother by her mate N; Z: resembles Y, sex not recorded; T, M: C1's true parents")
search <- function(fits_K, start, ...) {
  calls <- rival_pair(fits_K)
  assign_parents(calls, life, .005, 5e-4, control = open_role_control(calls, pedigree = start, ...))
}
reopened <- function(ped) {
  r <- attr(ped, "role_reconsidered")
  c(comparison = paste(r$child, "had", r$parent1, r$parent2, "rival", r$rival1, r$rival2, sprintf("lead %.2f", r$lead_log10),
                       r$outcome, collapse = "; "))
}

test_that("while the role holds, the pair it rules out is reported and the other is accepted", {
  # Without P nothing asks C1 again, so X stays a mother.
  calls <- rival_pair("neither")[-1L, ]
  ped <- assign_parents(calls, life[-1L, ], .005, 5e-4, control = open_role_control(calls, pedigree = start))
  expect_open_role(open_role_all(ped, c("K", "C1")),
    c(K = "mother X, father Z, sex unknown none", C1 = "mother X, father M, sex unknown none"),
    "a settled role holds in every child", who)
  conflicts <- attr(ped, "role_conflicts")
  expect_open_role(c(refused = paste(conflicts$child, conflicts$parent1, conflicts$parent2, collapse = "; ")),
    c(refused = "K X Y"), "two mothers are refused as a pair, and reported", who)
})

test_that("a parent that does not lead the pair now possible is withdrawn", {
  # Y and Z have the same genotype: K's data cannot tell X with Y from X with Z.
  ped <- search("neither", start)
  expect_open_role(open_role_all(ped, c("C1", "K")),
    c(C1 = "mother T, father M, sex unknown none", K = "mother none, father none, sex unknown X"),
    "Z, accepted while Y was ruled out, is withdrawn once Y is possible; X, whom nobody contests, stays", who)
  expect_open_role(reopened(ped), c(comparison = "K had X Z rival Y X lead 0.00 withdrawn"),
    "the comparison that decided is reported", who)
})

test_that("a pair now possible that fits better replaces the pair it was kept out by", {
  ped <- search("Y", start)
  expect_open_role(open_role_all(ped, "K"), c(K = "mother Y, father X, sex unknown none"),
    "Y, eight times log10(2) better than Z, takes its place once X can be the father", who)
  expect_open_role(reopened(ped), c(comparison = "K had X Z rival Y X lead -2.06 replaced"),
    "the comparison that decided is reported", who)
})

test_that("a pair that leads the pair now possible is kept, with its roles open", {
  ped <- search("Z", start)
  expect_open_role(open_role_all(ped, "K"), c(K = "mother none, father none, sex unknown X and Z"),
    "Z, better than Y by more than the margin, stays", who)
  expect_open_role(reopened(ped), c(comparison = "K had X Z rival Y X lead 2.06 kept"),
    "the comparison that decided is reported", who)
})

test_that("a pair the ranking of candidates left out before a role ruled it out becomes a rival too", {
  # Only the best candidate of each side is paired (prescreen_K = 1), so X with Y is first
  # met as a completion of the best pair, X with Z, and refused there.
  ped <- search("Z", start, prescreen_K = 1)
  expect_open_role(open_role_all(ped, "K"), c(K = "mother none, father none, sex unknown X and Z"),
    "Z, better than Y by more than the margin, stays", who)
  expect_open_role(reopened(ped), c(comparison = "K had X Z rival Y X lead 2.06 kept"),
    "the pair left out by the ranking is compared once the role is open", who)
})

test_that("a role that only the child's own parents still settle is open to that child", {
  # As above, but Z is a father by its child C3 with W (female). When C1 drops X, X is still
  # a mother in the pedigree: by K itself, beside Z. K cannot take its own answer as evidence.
  search_own <- function(fits_K) {
    calls <- rival_pair(fits_K)
    calls <- rbind(calls, withr::with_seed(4, {
      W <- draw(); Z <- t(vapply(strsplit(calls["Z", ], "/"), as.integer, integer(2L)))
      as_calls(list(W = W, C3 = cbind(passed(W), passed(Z))))
    }))
    assign_parents(calls, rbind(life, data.frame(ID = c("W", "C3"), Sex = 1L, BirthYear = c(10L, 15L))), .005, 5e-4,
      control = open_role_control(calls, pedigree = rbind(start, data.frame(id = "C3", dam = "W", sire = "Z"))))
  }
  own <- paste0(who, "; Z is also the father of C3, whose mother W is recorded as female")
  ped <- search_own("neither")
  expect_open_role(open_role_all(ped, c("C1", "C3", "K")),
    c(C1 = "mother T, father M, sex unknown none", C3 = "mother W, father Z, sex unknown none",
      K = "mother none, father none, sex unknown X"),
    "Z, accepted while Y was ruled out, is withdrawn once Y is possible for K", own)
  expect_open_role(reopened(ped), c(comparison = "K had X Z rival Y X lead 0.00 withdrawn"),
    "the comparison that decided is reported", own)
  expect_open_role(open_role_all(search_own("Z"), "K"), c(K = "mother X, father Z, sex unknown none"),
    "Z, better than Y by more than the margin, stays, and settles X's role again", own)
})

test_that("a parent accepted in one role has to pass in both once the roles are open", {
  # C's mother G is assigned; at every locus K carries the allele C had from its
  # ungenotyped father. As K's mother, C leads all rivals. As the father it does
  # not: K and C could as well share that father. O, K's other parent, counts as
  # a father by its supplied link to C1 beside W, a female. That link is true in
  # the first case. In the second it is false: C1's true father is T, O's brother.
  n <- 12L
  run <- function(father_of_C1) {
    calls <- rbind(G = rep("1/2", n), C = rep("1/4", n), H = rep("5/5", n), O = rep("5/6", n), T = rep("5/5", n),
      W = rep("3/3", n), K = rep(c("4/5", "4/6"), n / 2L),
      C1 = if (father_of_C1 == "T") rep("3/5", n) else rep(c("3/5", "3/6"), n / 2L))
    colnames(calls) <- sprintf("L%02d", seq_len(n))
    born <- data.frame(ID = rownames(calls), Sex = c(1L, NA, 1L, NA, 2L, 1L, 1L, 1L),
                       BirthYear = c(0L, 3L, 0L, 3L, 3L, 3L, 5L, 7L))
    open_role_all(assign_parents(calls, born, .005, 5e-4, control = open_role_control(calls,
      pedigree = data.frame(id = "C1", dam = "W", sire = "O"))), c("C", "O", "C1", "K"))
  }
  roles <- paste("K: the child of C and O, neither sex recorded; G: C's mother; H: mother of O and T;",
    "C1: supplied as the child of W and O")
  expect_open_role(run("O"),
    c(C = "mother G, father none, sex unknown none", O = "mother H, father none, sex unknown none",
      C1 = "mother W, father O, sex unknown none", K = "mother C, father O, sex unknown none"),
    "while O is a father, C has only a mother's rivals, and is accepted", roles)
  expect_open_role(run("T"),
    c(C = "mother G, father none, sex unknown none", O = "mother H, father none, sex unknown none",
      C1 = "mother W, father T, sex unknown none", K = "mother none, father none, sex unknown O"),
    "once C may be the father, it must also beat the half sibling through its unknown father, and does not", roles)
})

# U was first C1's false father, beside its true mother M (female); its true
# father T resembles U and replaces it once both have their mother P. `also`
# adds K's family, from U and a draw of new parents.
false_father <- function(also) withr::with_seed(3, {
  one <- 1:8
  T <- draw(); M <- draw()
  P <- cbind(T[, 1L], draw()[, 1L]); T[one, 2L] <- T[one, 1L]
  U <- T; U[one, 2L] <- another(T[one, 1L])
  from_U <- passed(U); from_U[one] <- U[one, 2L]
  as_calls(c(list(P = P, T = T, M = M, U = U, C1 = cbind(passed(T), passed(M))), also(U, from_U)))
})
# Birth years as single years or ranges; the least age of a mother and of a father.
by_sex_search <- function(calls, sex, years, start, least = c(1, 3)) {
  years <- vapply(years, function(x) as.integer(range(x)), integer(2L))[, rownames(calls)]
  assign_parents(calls, data.frame(ID = rownames(calls), Sex = unname(sex[rownames(calls)]),
    BirthYear = ifelse(years[1L, ] == years[2L, ], years[1L, ], NA), BY.min = years[1L, ], BY.max = years[2L, ]),
    .005, 5e-4, control = open_role_control(calls, pedigree = start, MinAgeParent = least))
}

test_that("a candidate ruled out alone, by the only role its age allows, becomes a rival too", {
  # A mother is at least 1 year older than her child here, a father at least 3.
  # K is 2 years younger than its mother U: U can only be its mother, and counts
  # as a father until T replaces it at C1. Z has the same genotype as U.
  roles <- paste("K: the child; U: its true mother, sex not recorded, first a father by the false link to C1;",
    "Z: same genotype as U, sex not recorded; D: K's true father (male); T, M: C1's true parents")
  run <- function(with_D) {
    calls <- false_father(function(U, from_U) { D <- draw()
      c(list(Z = U, K = cbind(from_U, passed(D))), if (with_D) list(D = D)) })
    by_sex_search(calls, c(P = 1L, T = 2L, M = 1L, U = NA, Z = NA, K = 1L, C1 = 1L, D = 2L),
      list(P = 7, T = 10, M = 10, U = 10, Z = 10, K = 12, C1 = 15, D = 7), data.frame(id = "C1", dam = "M", sire = "U"))
  }
  alone <- run(FALSE)
  expect_open_role(open_role_all(alone, c("C1", "K")),
    c(C1 = "mother M, father T, sex unknown none", K = "mother none, father none, sex unknown none"),
    "Z, accepted while U could not be the mother, is withdrawn once U can: the data cannot tell them apart", roles)
  expect_open_role(sub(";.*", "", reopened(alone)), c(comparison = "K had Z NA rival U NA lead 0.00 withdrawn"),
    "the comparison that decided is reported", roles)
  # K has both parents here, so only the recorded refusal brings it back.
  both <- run(TRUE)
  expect_open_role(open_role_all(both, "K"), c(K = "mother none, father D, sex unknown none"),
    "in a complete pair, the contested mother is withdrawn and the uncontested father stays", roles)
})

test_that("a candidate ruled out by years that a role elsewhere had narrowed becomes a rival too", {
  # Mothers are at least 2 years older here. Y, born in year 15 or before, is the
  # child of U (born in year 12). While U is a father Y was born in year 15, too
  # late to be the mother of K (year 16). If U is a mother, year 14 is possible.
  roles <- paste("K: the child; Y: its true mother (female), child of U; U: sex not recorded, first a father by the",
    "false link to C1; Z (female): fits K as well as Y does within 0.02; T, M: C1's true parents")
  calls <- false_father(function(U, from_U) {
    from_V <- draw()[, 1L]; other <- draw()[, 1L]
    to_K <- passed(cbind(from_U, from_V)); kept <- ifelse(to_K == from_U, from_V, from_U)
    # Z has the allele Y passed to K, and beside it another one than Y unless
    # that would change how well it fits K.
    beside <- ifelse(kept == to_K | kept == other, kept,
      vapply(seq_len(loci), function(l) setdiff(1:6, c(kept[l], to_K[l], other[l]))[1L], 1L))
    list(Y = cbind(from_U, from_V), Z = cbind(beside, to_K), K = cbind(to_K, other))
  })
  ped <- by_sex_search(calls, c(P = 1L, T = 2L, M = 1L, U = NA, Y = 1L, Z = 1L, K = 1L, C1 = 1L),
    list(P = 7, T = 12, M = 12, U = 12, Y = 10:15, Z = 14, K = 16, C1 = 17),
    data.frame(id = c("C1", "Y"), dam = c("M", NA), sire = c("U", "U")), c(2, 3))
  expect_open_role(open_role_all(ped, c("C1", "Y", "K")),
    c(C1 = "mother M, father T, sex unknown none", Y = "mother none, father none, sex unknown U",
      K = "mother none, father none, sex unknown none"),
    "Z, accepted while Y was too young, is withdrawn once U's open role makes Y old enough", roles)
  expect_open_role(reopened(ped), c(comparison = "K had Z NA rival Y NA lead -0.02 withdrawn"),
    "the comparison that decided is reported", roles)
})
