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
* Numeric IDs such as 100000 were read as `"1e+05"`. `assign_parents()` then
  stopped with a missing birth year, and `score_pedigree()` counted correct
  parents as wrong. Numbers now match the spelling used elsewhere, in either
  column and under any `options(scipen)`; IDs that differ as text stay distinct.
* One age bound with a name, such as `MaxAgeParent = c(dam = 6)`, was used for
  both parents. It is now refused.
* Text that is not a number in `BirthYear`, `BY.min`, `BY.max` or `Year.last` is
  an error; it was read as unknown without a word.
* `calc_pair_LL()` and `calc_trio_LL()` refuse an individual named twice.
* `score_pedigree()` refuses individuals listed twice, which were counted twice.

Changes to assignments:

* The comparison between possible parents now reads each proposed parent's own
  birth in full. Where matings between relatives, or a web of shared mates, make
  a loop in the pedigree, one parent link of the loop was left out there and the
  evidence behind it was lost. Close calls near such loops can change.

Improvements:

* `get_maybe_rel()` and `find_duplicates()` compute each pair of genotypes once
  per locus instead of once per pair of individuals, with identical results.
* `calc_llr()` is several times faster, and so are searches that start from a
  supplied pedigree and `CalcLLR = TRUE`: genotype messages are no longer
  computed a second time in R. Results are unchanged.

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
