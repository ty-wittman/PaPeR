# PaPeR (development version)

Bug fixes:

* `calc_pair_LL()` and `calc_trio_LL()` scored the wrong individuals when IDs
  were factors. Row numbers out of range now give a clear error.
* `get_maybe_rel()` treated all individuals whose parents were coded `"0"` or
  `""` as siblings and dropped their pairs, and ignored pedigrees with factor
  columns.
* `score_pedigree()` accepts factor columns and parents coded `"0"`, and warns
  about individuals absent from the truth.
* `pap_control()` settings edited after the list was made (for example
  `s$prescreen_K <- 3`) were ignored in some cases.
* `error_model = "sequoia"` no longer stops at a SNP fixed for allele 1.
* `LifeHistData` with extra columns and a missing individual now names the
  individual instead of failing in `rbind()`.
* `control$T` and `control$MaxMendelE` reject fractions instead of truncating.
* The vignette's `recode_alleles()` keeps `"0/0"` missing.
* Negative years in `LifeHistData` (Sequoia's code for unknown, such as -999)
  are read as missing. They were taken as real years, which could assign wrong
  parents without a warning.
* `MinAgeParent` and `MaxAgeParent` with two named values are read by name
  (`dam` and `sire`); the order used to decide even when the names disagreed.
* Fractional `Sex` codes are rejected instead of truncated.
* `assign_parents()` warns when no genotyped individual has a known sex.
* `get_maybe_rel()` row names run from 1.

Improvements:

* `get_maybe_rel()` and `find_duplicates()` compute each pair of genotypes once
  per locus instead of once per pair of individuals, with identical results,
  and can be interrupted.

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
