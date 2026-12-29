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

test_that("a panel with no known sex warns", {
  x <- small(); x$lh$Sex <- 3L
  expect_warning(assign_parents(x$g, x$lh, 0.005, 5e-4, list(error_calibration = "none")),
                 "known Sex")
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
