# Genotyped parents of unrecorded sex. Who the parents are and
# which one is the mother are separate questions. A role is worked out from the
# present pedigree: from a mate of recorded sex, directly or through linked
# mates, or from hard age limits that leave one arrangement. Otherwise it is
# open, and the parent is reported as a parent of unknown sex.

.open_parent_columns <- c("parent1_sex_unknown", "parent2_sex_unknown")

# Parents as text, with NA, "" and "0" as no parent; numbers take a spelling
# as in .id_text().
.parent_names <- function(x, ...) {
  x <- .id_text(x, ...)
  x[is.na(x) | !nzchar(x) | x == "0"] <- NA_character_
  x
}

# Lay out a parent matrix and work out its roles. `stated`: children whose
# columns were given as mother and father. `held`: a stated role that nothing
# else settles is kept (a pedigree that is only being evaluated).
.parent_roles <- function(state, parents = state$parents,
                          stated = rep(FALSE, nrow(parents)), held = FALSE) {
  lh <- state$life_history
  out <- parent_roles_cpp(unname(parents), stated, as.integer(state$sex),
    as.integer(lh$BY.min), as.integer(lh$BY.max), as.integer(lh$Year.last),
    as.numeric(state$min_age_parent), as.numeric(state$max_age_parent), held)
  if (!out$conflict) dimnames(out$parents) <- dimnames(parents)
  out
}

# The IDs of native indices, NA for 0.
.id_names <- function(x, ids) {
  out <- rep(NA_character_, length(x))
  out[x > 0L] <- ids[x[x > 0L]]
  out
}

# A state's pedigree for the user: a parent whose role is open is named in the
# unknown-sex columns, in genotype order, so nothing can be read from its place.
.public_pedigree <- function(state, roles = .parent_roles(state)) {
  ids <- .parentage_state_ids(state)
  p <- unname(state$parents)
  open <- which(roles$open)
  other <- matrix(0L, length(ids), 2L)
  for (child in open) {
    found <- sort(p[child, p[child, ] > 0L])
    other[child, seq_along(found)] <- found
  }
  p[open, ] <- 0L
  data.frame(id = ids, dam = .id_names(p[, 1L], ids), sire = .id_names(p[, 2L], ids),
             parent1_sex_unknown = .id_names(other[, 1L], ids), parent2_sex_unknown = .id_names(other[, 2L], ids),
             stringsAsFactors = FALSE)
}

# Every parent of unrecorded sex, its role and what the role rests on.
.inferred_sex <- function(state, roles = .parent_roles(state)) {
  ids <- .parentage_state_ids(state)
  t <- roles$table
  data.frame(id = ids[t$parent],
    role = c("open", "mother", "father")[t$role + 1L],
    basis = c("none", "mate of recorded sex", "age limits", "supplied")[t$basis + 1L],
    mate = .id_names(t$mate, ids), child = .id_names(t$child, ids), through = .id_names(t$through, ids),
    agreeing_mates = as.integer(t$mates), linked_parents = as.integer(t$linked),
    stringsAsFactors = FALSE)
}

# Every accepted parent whose role is open: one row per child and parent.
.open_parents <- function(pedigree) {
  columns <- intersect(.open_parent_columns, names(pedigree))
  rows <- lapply(columns, function(column) {
    parent <- .parent_names(pedigree[[column]]); keep <- !is.na(parent)
    data.frame(child = as.character(pedigree$id)[keep], parent = parent[keep], stringsAsFactors = FALSE)
  })
  out <- if (length(rows)) do.call(rbind, rows) else
    data.frame(child = character(), parent = character(), stringsAsFactors = FALSE)
  out <- out[order(match(out$child, as.character(pedigree$id)), out$parent), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# The columns of an assign_parents() result, in order.
.stage1_result_columns <- c("id", "dam", "sire", .open_parent_columns,
  "LLRdam", "LLRsire", "LLRparent1", "LLRparent2", "LLRpair",
  "OHdam", "OHsire", "OHparent1", "OHparent2", "MEpair",
  "DamLLRStatus", "SireLLRStatus", "Parent1LLRStatus", "Parent2LLRStatus", "PairLLRStatus")

# A single candidate comes as the second of a pair without a first.
.role_conflicts <- function(native, ids) {
  one <- native$parent1 == 0L
  data.frame(child = ids[native$child], parent1 = ids[ifelse(one, native$parent2, native$parent1)],
    parent2 = .id_names(ifelse(one, 0L, native$parent2), ids), stringsAsFactors = FALSE)
}

.role_reconsidered <- function(native, ids) {
  data.frame(round = as.integer(native$round), child = .id_names(native$child, ids),
    parent1 = .id_names(native$parent1, ids), parent2 = .id_names(native$parent2, ids),
    rival1 = .id_names(native$rival1, ids), rival2 = .id_names(native$rival2, ids),
    lead_log10 = .llr_log10(native$lead_ln), outcome = c("kept", "withdrawn", "replaced")[native$outcome + 1L],
    stringsAsFactors = FALSE)
}
