# Inputs that used to be ignored, misread or rejected with an unrelated error.

small <- function(n = 40L) {
  ex <- pap_example
  list(g = ex$GenoM[seq_len(n), ], snp = ex$GenoM_snp[seq_len(n), ], lh = ex$LifeHistData)
}

test_that("settings edited in a resolved control list are used", {
  s <- pap_control(list(verbose = FALSE))
  s$prescreen_K <- 3L; s$memory_mib <- 256; s$prescreen_margin_ln <- 1
  controls <- .engine_controls(pap_control(s), 1)
  expect_identical(controls$pair_rescue_top_k, 3L)
  expect_equal(controls$pair_rescue_margin_ln, 1)
  expect_equal(controls$likelihood_memory_mib, 256)
  expect_null(controls$likelihood_work_millions)
  # An unedited resolved list still leaves the evidence-mode defaults alone.
  expect_null(.engine_controls(pap_control(pap_control()), 1)$pair_rescue)
})

test_that("mismatch ceilings must be whole numbers", {
  expect_error(pap_control(list(T = 2.7)), "control\\$T must be NULL or one nonnegative whole")
  expect_error(pap_control(list(MaxMendelE = -1)), "control\\$MaxMendelE")
  expect_error(pap_control(list(T = "a")), "control\\$T")
  expect_equal(pap_control(list(T = 3, MaxMendelE = 5))$T, 3)
})

test_that("get_maybe_rel reads 0, empty and NA parents alike", {
  x <- small()
  scan <- function(ped) get_maybe_rel(x$g, 0.005, 5e-4, Pedigree = ped, thresh = 0)
  ped <- data.frame(id = rownames(x$g), dam = NA_character_, sire = NA_character_)
  all_pairs <- scan(NULL)
  expect_gt(nrow(all_pairs), 0L)
  expect_identical(rownames(all_pairs), as.character(seq_len(nrow(all_pairs))))
  for (code in c("0", "")) {
    coded <- ped; coded$dam <- coded$sire <- code
    expect_equal(scan(coded), all_pairs)
  }
  # A real link is still left out, from character or factor columns.
  ped$dam[ped$id == all_pairs$ID1[1L]] <- all_pairs$ID2[1L]
  expect_equal(nrow(scan(ped)), nrow(all_pairs) - 1L)
  factors <- as.data.frame(lapply(ped, factor))
  expect_equal(nrow(scan(factors)), nrow(all_pairs) - 1L)
})

test_that("score_pedigree reads 0, empty and factor parents without typed_ids", {
  inferred <- data.frame(id = c("a", "b"), dam = c(NA, "x"), sire = c(NA, "y"))
  truth <- data.frame(id = c("a", "b"), dam = c("0", "x"), sire = c("", "y"))
  for (t in list(truth, as.data.frame(lapply(truth, factor)))) {
    s <- score_pedigree(inferred, t)
    expect_equal(c(s$dam$correct, s$dam$missed, s$dam$true_null), c(1, 0, 1))
    expect_equal(c(s$sire$correct, s$sire$missed, s$sire$true_null), c(1, 0, 1))
  }
})

test_that("an individual missing from LifeHistData is named despite extra columns", {
  x <- small()
  lh <- x$lh[x$lh$ID != rownames(x$g)[1L], ]; lh$Site <- "north"
  expect_error(assign_parents(x$g, lh, 0.005, 5e-4), paste("missing for:", rownames(x$g)[1L]))
})

test_that("pair and trio likelihoods reject bad indices plainly", {
  x <- small()
  for (bad in list(0L, 41L, 1.7))
    expect_error(calc_pair_LL(x$g, bad, 2, 0.005, 5e-4), "out of range")
  for (bad in list(NA_integer_, 1:2))
    expect_error(calc_trio_LL(x$g, bad, 2, 3, 0.005, 5e-4), "one ID or one row number")
  expect_equal(calc_pair_LL(x$g, factor(rownames(x$g)[10L]), 2, 0.005, 5e-4),
               calc_pair_LL(x$g, 10, 2, 0.005, 5e-4))
})

test_that("a SNP fixed in the sample is kept and a one-allele frequency vector is named", {
  x <- small(); x$snp[, 3L] <- "1/1"
  control <- list(error_model = "sequoia", Err = 0.005)
  expect_length(.pap_tables(x$snp, NULL, NULL, pap_control(control))[[3L]]$p, 2L)
  freqs <- setNames(rep(list(c(.5, .5)), ncol(x$snp)), colnames(x$snp))
  freqs[[3L]] <- 1
  expect_error(.pap_tables(x$snp, NULL, NULL, pap_control(c(control, list(frequencies = freqs)))),
               paste0("monomorphic.*", colnames(x$snp)[3L]))
})

test_that("negative years are unknown, not real years", {
  lh <- data.frame(ID = c("a", "b", "c"), Sex = c(1, 2, 3), BirthYear = c(-999, -1, 2001),
                   BY.min = c(1999, -9, NA), BY.max = c(2000, -9, NA), Year.last = c(-9, NA, 2005))
  out <- .normalize_life_history(lh)
  expect_identical(out$BirthYear, c(NA, NA, 2001L))
  expect_identical(out$BY.min, c(1999L, NA, 2001L))
  expect_identical(out$BY.max, c(2000L, NA, 2001L))
  expect_identical(out$Year.last, c(NA, NA, 2005L))
  # A genotyped individual left without any birth year is named, not assigned.
  x <- small(); x$lh$BirthYear[x$lh$ID == rownames(x$g)[2L]] <- -999
  expect_error(assign_parents(x$g, x$lh, 0.005, 5e-4), paste("missing for:", rownames(x$g)[2L]))
})

test_that("fractional sex codes are rejected", {
  lh <- data.frame(ID = "a", Sex = 1.5, BirthYear = 2001)
  expect_error(.normalize_life_history(lh), "Sex must be 1=female")
})

test_that("named parental age bounds are read by name", {
  age <- function(x) .normalize_age_vector(x, "MinAgeParent")
  expect_identical(age(c(sire = 1, dam = 3)), c(3L, 1L))
  expect_identical(age(c(P = 1, M = 3)), c(3L, 1L))
  expect_identical(age(c(M = 3, P = 1)), c(3L, 1L))
  expect_identical(age(c(3, 1)), c(3L, 1L))
  expect_identical(age(2), c(2L, 2L))
  expect_error(age(c(dam = 3, dam = 1)), "dam and sire")
  expect_error(age(c(dam = 3, male = 1)), "dam and sire")
})

test_that("the all-pairs screen equals pair-by-pair likelihoods", {
  x <- small(12L); x$g[2L, 1:5] <- "0"; x$g[7L, ] <- "0"
  tables <- .pap_utility_tables(x$g, 0.005, 5e-4, list())
  e <- rel_edges(x$g, tables, "RELATED", alts = "U", thresh = -Inf, oh_max = -1L,
                 operation = "diagnostic")
  expect_equal(nrow(e), choose(12, 2))
  direct <- .score_unconditional_pairs(.new_inference_context(x$g, tables), e$id1, e$id2)
  focal <- attr(e, "relationship_universe")$focal_configurations
  expect_equal(e$llr, unname(apply(direct[, focal, drop = FALSE], 1L, max) - direct[, "U"]) / log(10),
               tolerance = 1e-10)
})

test_that("numeric IDs are read in full", {
  expect_identical(.id_text(c(100000, 5, NA, 2e15)), c("100000", "5", NA, "2000000000000000"))
  expect_identical(.id_text(factor("100000")), "100000")
  # Row names made from the same numbers keep the short form.
  expect_identical(.id_text(100000, "1e+05"), "1e+05")
  # A number never merges two individuals: the full spelling is its own.
  expect_identical(.id_text(100000, c("1e+05", "100000")), "100000")
  expect_identical(.id_text(c("1e+05", "100000")), c("1e+05", "100000"))
  lh <- data.frame(ID = c(100000, 100001), Sex = 1:2, BirthYear = 2001:2002)
  expect_identical(.normalize_life_history(lh, c("100001", "100000"))$BirthYear, 2002:2001)
  expect_identical(.normalize_life_history(lh, c("100001", "1e+05"))$BirthYear, 2002:2001)
  truth <- data.frame(id = c(100000, 100001), dam = c(NA, 100000), sire = NA)
  inferred <- data.frame(id = c("100000", "100001"), dam = c(NA, "100000"), sire = NA)
  expect_no_warning(sc <- score_pedigree(inferred, truth, typed_ids = truth$id))
  expect_equal(unlist(sc$dam[c("correct", "wrong", "missed")]), c(correct = 1, wrong = 0, missed = 0))
  expect_equal(.normalize_supplied_pedigree(truth, inferred$id)$parents[, "dam"], c(`100000` = 0L, `100001` = 1L))
})

test_that("a single age bound must be unnamed", {
  expect_error(.normalize_age_vector(c(dam = 6), "MaxAgeParent"), "must be unnamed")
  expect_identical(.normalize_age_vector(6, "MaxAgeParent"), c(6L, 6L))
})

test_that("text that is not a year is an error, not an unknown year", {
  lh <- data.frame(ID = c("a", "b"), Sex = 1:2, BirthYear = c("2001", ""), BY.min = c(NA, "2000"),
                   BY.max = c("NA", "2002"))
  expect_identical(.normalize_life_history(lh)$BirthYear, c(2001L, NA))
  lh$Year.last <- c("unknown?", NA)
  expect_error(.normalize_life_history(lh), "Year.last must contain whole numbers or NA")
})

test_that("an individual cannot stand twice in one question or one pedigree", {
  x <- small()
  expect_error(calc_pair_LL(x$g, 1, rownames(x$g)[1L], 0.005, 5e-4), "named twice")
  expect_error(calc_trio_LL(x$g, 1, 2, 2, 0.005, 5e-4), "named twice")
  ped <- data.frame(id = c("a", "b", "b"), dam = NA, sire = NA)
  expect_error(score_pedigree(ped, ped[1:2, ]), "inferred lists an individual more than once: b")
  expect_error(score_pedigree(ped[1:2, ], ped), "truth lists an individual more than once: b")
})

test_that("number and text IDs match in either column, whatever options(scipen) is", {
  counts <- function(...) unlist(score_pedigree(...)$dam[c("correct", "wrong", "missed")])
  right <- c(correct = 1, wrong = 0, missed = 0)
  text_id <- data.frame(id = c("1e+05", "7"), dam = c(NA, 100000), sire = NA)
  text_dam <- data.frame(id = c(100000, 7), dam = c(NA, "1e+05"), sire = NA)
  numeric <- data.frame(id = c(100000, 7), dam = c(NA, 100000), sire = NA)
  integer <- data.frame(id = c(100000L, 7L), dam = c(NA, 100000L), sire = NA)
  text <- data.frame(id = c("1e+05", "7"), dam = c(NA, "1e+05"), sire = NA)
  full <- data.frame(id = c("100000", "7"), dam = c(NA, 100000), sire = NA)
  short <- list(text_id, text_dam, numeric, integer, text)
  for (scipen in c(-9, 0, 20)) withr::with_options(list(scipen = scipen), {
    for (a in short) for (b in short) {
      expect_no_warning(got <- counts(a, b)); expect_equal(got, right)
      expect_equal(counts(a, b, typed_ids = c(100000, 7)), right)
      expect_equal(counts(a, b, typed_ids = c("1e+05", "7")), right)
    }
    for (a in list(full, numeric, integer)) for (b in list(full, numeric, integer))
      expect_equal(counts(a, b, typed_ids = c("100000", "7")), right)
    expect_identical(.id_text(c(100000, 7, 123456, 0.5)), c("100000", "7", "123456", "0.5"))
    lh <- data.frame(ID = c(100000, 7), Sex = 1:2, BirthYear = 2001:2002)
    for (id in c("100000", "1e+05")) {
      expect_identical(.normalize_life_history(lh, c("7", id))$BirthYear, 2002:2001)
      expect_equal(unname(.normalize_supplied_pedigree(numeric, c("7", id))$parents[, "dam"]), c(2L, 0L))
      expect_true(paste(id, "7") %in% .known_related_pairs(numeric, c("7", id)))
    }
  })
})

test_that("IDs that differ as text stay two individuals", {
  ped <- data.frame(id = c("1e+05", "100000", "7"), dam = c(NA, NA, "1e+05"), sire = NA)
  other <- ped; other$dam[3L] <- "100000"
  expect_equal(score_pedigree(ped, ped)$dam$correct, 1)
  expect_equal(score_pedigree(ped, other)$dam$wrong, 1)
  # The unknown-sex columns are read alike.
  open <- data.frame(id = c("1e+05", "7"), dam = NA, sire = NA, parent1_sex_unknown = c(NA, 100000))
  true <- data.frame(id = c(100000, 7), dam = c(NA, "1e+05"), sire = NA)
  expect_equal(score_pedigree(open, true)$roles$open, 1)
  # Beside both spellings a number is the one written in full.
  number <- data.frame(id = ped$id, dam = c(NA, NA, 100000), sire = NA)
  expect_equal(score_pedigree(number, other)$dam$correct, 1)
  expect_equal(score_pedigree(number, ped)$dam$wrong, 1)
})
