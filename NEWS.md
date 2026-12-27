# PaPeR (development version)

* `pap_control()`: settings changed in an already resolved list (for example
  `s <- pap_control(list(verbose = TRUE)); s$prescreen_K <- 20`) are now used.
  `prescreen_K`, `prescreen_margin_ln`, `memory_mib` and `work_millions` were
  silently ignored when changed that way.
* `get_maybe_rel()`: missing parents coded `"0"` or `""` in `Pedigree` no longer
  count as one shared parent, which silently dropped every pair of founders.
  Factor columns work, and row names run from 1.
* `score_pedigree()`: `"0"` and `""` count as no parent with or without
  `typed_ids`, and factor columns work.
* `assign_parents()` warns when no genotyped individual has a known sex, since
  dams and sires then cannot be told apart.
* `control$T` and `control$MaxMendelE` must be whole numbers; fractions were
  silently truncated.
* Clearer errors for genotyped individuals missing from a `LifeHistData` that
  has extra columns, for bad `calc_pair_LL()` and `calc_trio_LL()` indices, and
  for single-allele loci under the Sequoia error model (now named).

# PaPeR 0.1.0

First public release.

* `assign_parents()` assigns genotyped dams and sires from microhaplotype or
  SNP genotypes and life-history data, with exact local pedigree likelihoods,
  the seven-relationship (S7) rival suite and Sequoia-style `Tassign` and
  `Tfilter` thresholds.
* Error models: dropout/foreign for microhaplotypes (`Dropout`, `Foreign`) and
  Sequoia's model for SNPs (`control$error_model = "sequoia"`, `Err`).
* Error-rate calibration from confident trios (`control$error_calibration`,
  default `"raise_guarded"`).
* Final LLRs for the assigned parents (`control$CalcLLR`) and for any fixed
  pedigree (`calc_llr()`).
* Diagnostics: `MHStats()`, `find_duplicates()`, `get_maybe_rel()`,
  `calc_pair_LL()`, `calc_trio_LL()` and `score_pedigree()`.
* Simulated example data `pap_example` and the getting-started vignette
  (`vignette("PaPeR")`).
