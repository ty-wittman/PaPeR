# Rule: when the search compares possible parent pairs of a child, each proposed parent brings the evidence of its own assigned ancestors,
# once and in full, even when the pedigree contains a loop.
#
# The engine reads the pedigree as a forest, so where relatives have mated one
# parent link of the loop is "cut". The comparison used to read a proposed
# parent's own birth through that cut forest: the evidence behind the cut link
# was then missing. Births of the proposed parents and of the child's
# grandparents are now stated in the question itself.
#
# Independent answer: exact summation over every genotype of the child, the
# proposed parents and all their assigned ancestors (helper-exact-partition-
# oracle.R shares no code with the engine and is checked below). Individuals, all cases:
#   F        the child whose parents are asked;  D, S  its proposed mother/father
#   G1, G2   D's mother and father;              G4, G3  S's mother and father
#   A*,B*,C* earlier ancestors of G1 or of G1 and G2
#   X, Y, Z  offspring of these ancestors: descendants or collaterals, which are
#            not Stage 1 evidence but whose links can cut the forest elsewhere.
# The first-listed family of a loop keeps its links, so row order decides which
# link is cut; each case names it.

source(test_path("helper-parentage-fixture.R"), local = TRUE)
source(test_path("helper-exact-partition-oracle.R"), local = TRUE)

alleles <- c(.35, .65)
pedigree_rows <- function(...) {
  m <- matrix(c(...), ncol = 4L, byrow = TRUE)
  parent <- function(x) ifelse(x == "-", NA_character_, x)
  data.frame(id = m[, 1], dam = parent(m[, 2]), sire = parent(m[, 3]),
             year = as.integer(m[, 4]))
}

# Genotypes passed down the true pedigree (F is truly the child of D and S).
inherited_calls <- function(ped, loci, seed) {
  set.seed(seed)
  carried <- list(); waiting <- ped$id
  while (length(waiting)) for (id in waiting) {
    parents <- unlist(ped[ped$id == id, c("dam", "sire")])
    if (!all(is.na(parents) | parents %in% names(carried))) next
    carried[[id]] <- vapply(parents, function(parent)
      if (is.na(parent)) sample(1:2, loci, TRUE, alleles)
      else carried[[parent]][cbind(seq_len(loci), sample(1:2, loci, TRUE))],
      integer(loci))
    waiting <- setdiff(waiting, id)
  }
  calls <- t(vapply(ped$id, function(id) paste(
    pmin(carried[[id]][, 1], carried[[id]][, 2]),
    pmax(carried[[id]][, 1], carried[[id]][, 2]), sep = "/"), character(loci)))
  dimnames(calls) <- list(ped$id, paste0("L", seq_len(loci)))
  calls
}

# One frozen visit to F on the pedigree without F's parents. The acceptance
# threshold is lowered so that every configuration's comparison is valued; the
# comparison itself does not read it.
ask_parents_of_F <- function(ped, calls, evidence = "ancestral") {
  assigned <- ped; assigned[assigned$id == "F", c("dam", "sire")] <- NA
  links <- function(side) { k <- !is.na(assigned[[side]])
    setNames(assigned[[side]][k], assigned$id[k]) }
  f <- .scientific_fixture(calls, dam = links("dam"), sire = links("sire"),
    dam_candidates = "D", sire_candidates = "S", focal = "F", p = alleles,
    Complex = "full", birth_year = setNames(ped$year, ped$id))
  q <- f$input
  q$pedigree_likelihood <- TRUE
  q <- PaPeR:::.engine_defaults(q)
  q$likelihood_evidence <- evidence
  q$likelihood_ancestral <- evidence == "ancestral"
  q$Tassign_ln <- -1e6
  q$configuration_diagnostics <- TRUE
  q$configuration_locus_diagnostics <- FALSE
  q$private_frozen_decision_audit <- q$recheck_only <- TRUE
  q$recheck_focals <- q$diagnostic_visit_order <- match("F", ped$id)
  q$focal_start_position <- q$focal_end_position <- 1L
  cp <- PaPeR:::build_snapshot_cpp(f$compact_inputs)
  invisible(PaPeR:::publish_messages_cpp(cp, q$parents, q$start_graph_revision,
                                         q$message_revision, 1L))
  z <- PaPeR:::run_parentage_cpp(cp, f$compact_inputs, q)
  d <- z$configuration_diagnostics
  name <- function(i) ifelse(i > 0L, ped$id[pmax(i, 1L)], "none")
  list(values = setNames(d$identity_objective_ln,
         paste0(name(d$dam), "+", name(d$sire))),
       loop_questions = z$likelihood_work[["questions_with_ancestry_cut"]],
       assigned = assigned, tables = f$tables, calls = calls)
}
configurations <- list(`D+none` = c("D", NA), `none+S` = c(NA, "S"),
                       `D+S` = c("D", "S"))

# Exact ln P(genotypes | F is the child of `parents`) minus the same with F
# unrelated. `without_link` removes one parent link, list(c(child, "dam")).
exact_value <- function(asked, parents, observed = NULL, without_link = list()) {
  ped <- asked$assigned
  with_ancestors <- function(ids) repeat {
    more <- unique(c(ids, na.omit(unlist(ped[ped$id %in% setdiff(ids, "F"),
                                             c("dam", "sire")]))))
    if (length(more) == length(ids)) return(ids)
    ids <- more
  }
  evidence <- with_ancestors(c("F", na.omit(parents)))
  if (!is.null(observed)) evidence <- observed
  people <- with_ancestors(evidence)
  # Position of each call in the engine's genotype order; NA is untyped.
  rows <- setNames(ifelse(people %in% evidence, match(people, ped$id), NA), people)
  index <- vapply(seq_along(asked$tables), function(l) {
    a <- strsplit(asked$calls[, l], "/", fixed = TRUE)
    vapply(a, function(x) { x <- as.integer(x); g <- asked$tables[[l]]$geno
      if (x[1] == 0L) NA_integer_ else
        which(g[, 1] == min(x) & g[, 2] == max(x)) - 1L }, integer(1))
  }, integer(nrow(asked$calls)))
  value <- function(of_F) {
    births <- list(); unknown <- character()
    for (id in people) {
      p <- if (id == "F") of_F else unlist(ped[ped$id == id, c("dam", "sire")])
      for (link in without_link) if (link[1] == id)
        p[match(link[2], c("dam", "sire"))] <- NA
      if (all(is.na(p))) { births[[id]] <- character(); next }
      gap <- is.na(p); p[gap] <- paste0("unknown_", id, "_", c("dam", "sire")[gap])
      unknown <- c(unknown, p[gap]); births[[id]] <- unname(p)
    }
    for (id in unknown) births[[id]] <- character()
    r <- setNames(rows[names(births)], names(births))
    .test_exact_partition_evaluate(.test_exact_partition_request(
      "F", names(births), births, r, index, asked$tables))$logZ_all_ln
  }
  value(parents) - value(c(NA, NA))
}

expect_values <- function(asked, rule, tolerance = 1e-10, ...) {
  for (k in names(configurations)) {
    expected <- exact_value(asked, configurations[[k]], ...)
    actual <- unname(asked$values[k])
    expect_true(is.finite(actual) && abs(actual - expected) < tolerance,
      label = sprintf(paste0("%s Child F, proposed mother+father %s: expected ",
        "%.12f ln, actual %.12f, difference %.3g; within %g"),
        rule, k, expected, actual, actual - expected, tolerance))
  }
}

founders <- function(ids, year = 0) as.vector(rbind(ids, "-", "-", year))
no_loop <- pedigree_rows(founders(paste0("G", 1:4)), "X", "G1", "G3", 2,
  "D", "G1", "G2", 2, "S", "G4", "G3", 2, "F", "D", "S", 4)
cases <- list(
  # X and Y join the two grandparental couples in a mating web. The ancestry of
  # F has no loop at all, yet S's link to its father G3 is cut.
  web = list(link = list(c("S", "sire")),
    ped = pedigree_rows(founders(paste0("G", 1:4)), "X", "G1", "G3", 2,
      "Y", "G4", "G2", 2, "D", "G1", "G2", 2, "S", "G4", "G3", 2,
      "F", "D", "S", 4)),
  # D also has a child Z by her own father; Z's family comes first, so D's own
  # birth (both links) is cut.
  own_father = list(link = list(c("D", "dam"), c("D", "sire")),
    ped = pedigree_rows(founders(paste0("G", 1:4)), "Z", "D", "G2", 4,
      "D", "G1", "G2", 2, "S", "G4", "G3", 2, "F", "D", "S", 4)),
  # D's parents are maternal half siblings: a loop in F's ancestry, closed at
  # D's link to her father G2.
  half_sib_parents = list(link = list(c("D", "sire")),
    ped = pedigree_rows(founders(paste0("A", 1:3)), founders(c("G3", "G4"), 2),
      "G1", "A1", "A2", 2, "G2", "A1", "A3", 2, "D", "G1", "G2", 4,
      "S", "G4", "G3", 4, "F", "D", "S", 6)),
  # One generation earlier: G1's parents are half siblings; G1's link to her
  # father A2 is cut.
  half_sib_grandparents = list(link = list(c("G1", "sire")),
    ped = pedigree_rows(founders(paste0("B", 1:3)), founders(c("G2", "G3", "G4"), 4),
      "A1", "B1", "B2", 2, "A2", "B1", "B3", 2, "G1", "A1", "A2", 4,
      "D", "G1", "G2", 6, "S", "G4", "G3", 6, "F", "D", "S", 8)))

test_that("the exact oracle equals enumeration of every genotype on a looped pedigree", {
  ped <- cases$half_sib_parents$ped; n <- nrow(ped)
  calls <- inherited_calls(ped, 2L, 3L); calls["G4", 1L] <- "0/0"
  tables <- build_tables(setNames(rep(list(alleles), 2L), colnames(calls)), Err = .01)
  index <- matrix(match(calls, c("1/1", "1/2", "2/2")) - 1L, n)
  index[is.na(index)] <- -1L
  births <- setNames(lapply(seq_len(n), function(i) {
    p <- c(ped$dam[i], ped$sire[i]); if (anyNA(p)) character() else p }), ped$id)
  got <- .test_exact_partition_evaluate(.test_exact_partition_request(
    "all", ped$id, births, setNames(seq_len(n), ped$id), index, tables))$logZ_all_ln
  grid <- as.matrix(expand.grid(rep(list(1:3), n)))
  pass <- cbind(c(1, .5, 0), c(0, .5, 1))            # allele passed by 1/1, 1/2, 2/2
  expected <- sum(vapply(1:2, function(l) {
    emission <- dense_emission_oracle_compact(tables[[l]]); weight <- rep(1, nrow(grid))
    for (i in seq_len(n)) {
      g <- grid[, i]; p <- match(births[[i]], ped$id)
      weight <- weight * if (!length(p)) c(.35^2, 2 * .35 * .65, .65^2)[g] else {
        d <- pass[grid[, p[1L]], ]; s <- pass[grid[, p[2L]], ]
        cbind(d[, 1] * s[, 1], d[, 1] * s[, 2] + d[, 2] * s[, 1], d[, 2] * s[, 2])[
          cbind(seq_along(g), g)] }
      if (index[i, l] >= 0L) weight <- weight * emission[g, index[i, l] + 1L]
    }
    log(sum(weight))
  }, 0))
  expect_equal(got, expected, tolerance = 1e-12)
})

test_that("a pedigree without a loop is valued exactly", {
  ped <- no_loop
  for (seed in 1:2) {
    asked <- ask_parents_of_F(ped, inherited_calls(ped, 12L, seed))
    expect_equal(asked$loop_questions, 0, label =
      "Case without a loop: questions touching a cut link (input: whole visit)")
    expect_values(asked, "No loop: parent-pair evidence equals the exact value.")
  }
})

test_that("evidence behind a cut parent link is neither omitted nor repeated", {
  for (case in names(cases)) for (seed in 1:2) {
    z <- cases[[case]]; ped <- z$ped
    asked <- ask_parents_of_F(ped, inherited_calls(ped, 12L, seed))
    expect_gt(asked$loop_questions, 0, label = sprintf(
      "Case %s: questions touching a cut link (0 means no loop was planted)", case))
    # The planted link matters: leaving it out moves the exact value by far
    # more than the tolerance, so an omission cannot pass unseen.
    pair <- configurations[["D+S"]]
    lost <- exact_value(asked, pair, without_link = z$link) - exact_value(asked, pair)
    expect_gt(abs(lost), 1e-5, label = sprintf(paste0("Case %s: change of the ",
      "exact value for F's parents D+S when %s is left out (test power)"), case,
      paste(vapply(z$link, paste, "", collapse = "'s "), collapse = " and ")))
    expect_values(asked, sprintf(
      "Case %s: a cut parent link keeps its evidence, once.", case))
  }
})

test_that("each ancestor's genotype counts once and other relatives not at all", {
  # The evidence of one individual is what the value loses without its genotype.
  # Equal losses, one individual at a time, leave no room for an omission in one
  # place hidden by a repeat in another.
  for (case in c("web", "own_father", "half_sib_parents")) {
    ped <- cases[[case]]$ped; calls <- inherited_calls(ped, 12L, 1L)
    all <- ask_parents_of_F(ped, calls)
    for (id in setdiff(ped$id, "F")) {
      blank <- calls; blank[id, ] <- "0/0"
      one <- ask_parents_of_F(ped, blank)
      actual <- unname(all$values["D+S"] - one$values["D+S"])
      expected <- if (id %in% c("X", "Y", "Z")) 0 else
        exact_value(all, c("D", "S")) - exact_value(one, c("D", "S"))
      expect_true(is.finite(actual) && abs(actual - expected) < 1e-10,
        label = sprintf(paste0("Case %s, child F, parents D+S: evidence of %s (%s) ",
          "expected %.12f ln, actual %.12f; equal"), case, id,
          if (id %in% c("X", "Y", "Z")) "a descendant or collateral, not evidence"
          else "a proposed parent or its ancestor", expected, actual))
    }
  }
})

test_that("with full evidence the comparison between parent pairs is exact too", {
  # `evidence = "full"` also reads X, Y and Z. Every configuration, the empty one
  # included, then carries the same constant, so contrasts are compared.
  for (case in names(cases)) {
    ped <- cases[[case]]$ped
    asked <- ask_parents_of_F(ped, inherited_calls(ped, 12L, 1L), "full")
    expected <- vapply(configurations, function(p)
      exact_value(asked, p, observed = ped$id), 0)
    actual <- asked$values[names(configurations)] - asked$values[["none+none"]]
    expect_true(all(is.finite(actual)) && max(abs(actual - expected)) < 1e-10,
      label = sprintf("Case %s, full evidence, child F: %s; equal", case,
        paste(sprintf("parents %s expected %.12f actual %.12f",
          names(configurations), expected, actual), collapse = "; ")))
  }
})

test_that("a link cut above the grandparents is left out, with whoever is reached only through it", {
  # A1, F's great-grandparent through D and G1, has half-sibling parents B1 and
  # B2. A1's birth lies above the births the question states, so A1's link to
  # its father B2 stays cut. B2 and his father C3 have no other line to F and
  # are not read; C1, the shared grandparent, is still read through B1.
  # This is a stated limit of the forest, not an exact value: the value equals
  # the exact one without that link and without B2's genotype. C3 hangs on B2
  # alone, so leaving C3's genotype out as well gives the same value.
  ped <- pedigree_rows(founders(paste0("C", 1:3)), founders("A2", 4),
    founders(c("G2", "G3", "G4"), 6), "B1", "C1", "C2", 2, "B2", "C1", "C3", 2,
    "A1", "B1", "B2", 4, "G1", "A1", "A2", 6, "D", "G1", "G2", 8,
    "S", "G4", "G3", 8, "F", "D", "S", 10)
  for (seed in 1:2) {
    asked <- ask_parents_of_F(ped, inherited_calls(ped, 12L, seed))
    expect_gt(asked$loop_questions, 0,
      label = "Deep loop: questions touching a cut link")
    for (lost in list("B2", c("B2", "C3")))
      expect_values(asked, paste("Exact value apart from the cut link and", paste(lost, collapse = ", ")),
        without_link = list(c("A1", "sire")), observed = setdiff(ped$id, lost))
    expect_values(asked, "What the deep cut leaves out is small.", tolerance = 1e-5)
  }
})
