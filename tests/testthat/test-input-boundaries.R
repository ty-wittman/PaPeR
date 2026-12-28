# IDs, pedigrees, settings and life histories in the forms users supply them.

boundary_data <- function() {
  ex <- pap_example
  kid <- "ID0151"
  row <- ex$Pedigree[match(kid, ex$Pedigree$id), ]
  ids <- c("ID0003", kid, "ID0002", as.character(row$dam), as.character(row$sire))
  list(ids = ids, G = ex$GenoM[ids, ], kid = kid, dam = as.character(row$dam),
       sire = as.character(row$sire), lh = ex$LifeHistData)
}

test_that("factor IDs score the named individuals", {
  x <- boundary_data()
  pair <- function(i, j) c(calc_pair_LL(x$G, i, j, .005, 5e-4))
  trio <- function(o, d, s) c(calc_trio_LL(x$G, o, d, s, .005, 5e-4))
  expect_identical(pair(factor(x$kid), factor(x$dam)), pair(x$kid, x$dam))
  expect_identical(pair(2, 4), pair(x$kid, x$dam))
  expect_identical(trio(factor(x$kid), factor(x$dam), factor(x$sire)),
                   trio(x$kid, x$dam, x$sire))
  expect_error(pair(0, 2), "out of range")
  expect_error(pair(1, 99), "out of range")
  expect_error(trio(1.5, 2, 3), "out of range")
  expect_error(pair(x$ids[1:2], x$dam), "one ID or one row number")
})

test_that("get_maybe_rel reads factor and zero-coded pedigrees", {
  x <- boundary_data()
  key <- function(z) sort(paste(pmin(z$ID1, z$ID2), pmax(z$ID1, z$ID2)))
  scan <- function(ped) key(get_maybe_rel(x$G, .005, 5e-4, Pedigree = ped))
  po <- sort(c(paste(min(x$kid, x$dam), max(x$kid, x$dam)),
               paste(min(x$kid, x$sire), max(x$kid, x$sire))))
  all_pairs <- scan(NULL)
  expect_true(all(po %in% all_pairs))
  for (none in c("0", ""))
    expect_identical(scan(data.frame(id = x$ids, dam = none, sire = none)), all_pairs)
  ped <- data.frame(id = x$kid, dam = x$dam, sire = x$sire, stringsAsFactors = TRUE)
  expect_identical(scan(ped), setdiff(all_pairs, po))
})

test_that("score_pedigree reads factors and zero codes and reports absent rows", {
  truth <- data.frame(id = c("a", "b", "c"), dam = c("d", NA, "e"), sire = NA_character_)
  inferred <- data.frame(id = c("a", "b", "c"), dam = c("d", "0", ""), sire = "0")
  got <- score_pedigree(inferred, truth)$dam
  expect_equal(c(got$assigned, got$correct, got$wrong, got$missed), c(1, 1, 0, 1))
  as_factor <- function(p) as.data.frame(lapply(p, factor))
  expect_identical(score_pedigree(as_factor(inferred), as_factor(truth))$dam, got)
  expect_warning(score_pedigree(inferred, truth[-1, ]), "absent from truth")
})

test_that("settings edited after pap_control are used", {
  s <- pap_control(list(Tassign = 1))
  s$prescreen_K <- 3
  s$memory_mib <- 256
  used <- PaPeR:::.engine_controls(pap_control(s), 1L)
  expect_identical(used$pair_rescue_top_k, 3L)
  expect_identical(used$likelihood_memory_mib, 256)
  expect_identical(attr(pap_control(pap_control()), "supplied"), character())
  for (bad in list(list(T = 2.5), list(T = NA), list(MaxMendelE = 1.9),
                   list(MaxMendelE = -1), list(max_rounds = 1e10)))
    expect_error(pap_control(bad), "whole number")
})

test_that("a SNP fixed for either allele does not stop the Sequoia model", {
  x <- boundary_data()
  G <- pap_example$GenoM_snp[x$ids, ]
  one <- two <- G
  one[, 1] <- "1/1"
  two[, 1] <- "2/2"
  ctl <- list(error_model = "sequoia", Err = .005)
  score <- function(g) c(calc_pair_LL(g, x$kid, x$dam, control = ctl))
  expect_equal(score(one), score(two))
})

test_that("a missing individual is named when LifeHistData has extra columns", {
  x <- boundary_data()
  lh <- x$lh[x$lh$ID != x$kid, ]
  lh$Site <- "north"
  expect_error(assign_parents(x$G, lh, .005, 5e-4), paste0("missing for: ", x$kid))
})
