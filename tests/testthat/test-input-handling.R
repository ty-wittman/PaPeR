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
    expect_error(calc_pair_LL(x$g, bad, 2, 0.005, 5e-4), "whole number from 1 to 40")
  for (bad in list(NA_integer_, 1:2))
    expect_error(calc_trio_LL(x$g, bad, 2, 3, 0.005, 5e-4), "one individual at a time")
  expect_equal(calc_pair_LL(x$g, factor(rownames(x$g)[10L]), 2, 0.005, 5e-4),
               calc_pair_LL(x$g, 10, 2, 0.005, 5e-4))
})

test_that("a single-allele SNP is named", {
  x <- small(); x$snp[, 3L] <- "1/1"
  expect_error(assign_parents(x$snp, x$lh, control = list(error_model = "sequoia", Err = 0.005)),
               paste0("monomorphic.*", colnames(x$snp)[3L]))
})
