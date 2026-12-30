# Reusable production messages for typed-parent Stage-1 search.
#
# Current Sequoia publishes individual genotype messages (LindX) in
# UpdateAllProbs(), then uses bounded CalcLind/ParProb/setParTmp calculations
# while SelectParent() temporarily changes local parent slots.  The production
# route below follows that boundary: one immutable ancestry-message snapshot is
# published per message_revision, while focal and nuclear-family contractions
# are derived lazily from those frozen boundary messages.

.message_schema <- "simp-message-snapshot-v2"

.message_locus_data <- function(ctx, locus, ids,
                             child_observation_cache_enabled = TRUE) {
  tab <- ctx$markers[[locus]]
  k <- as.integer(tab$k); G <- as.integer(tab$G)
  geno <- tab$geno
  child_index <- matrix(0L, k, k)
  for (a in seq_len(k)) for (b in a:k)
    child_index[a, b] <- (a - 1L) * k - (a - 1L) * (a - 2L) / 2L +
      (b - a) + 1L
  log_p <- log(as.numeric(tab$p))
  prior <- vapply(seq_len(G), function(g) {
    a <- geno[g, 1L]; b <- geno[g, 2L]
    if (a == b) 2 * log_p[a] else log(2) + log_p[a] + log_p[b]
  }, numeric(1))
  transmission_log_weight <- matrix(-Inf, G, k)
  for (g in seq_len(G)) {
    a <- geno[g, 1L]; b <- geno[g, 2L]
    transmission_log_weight[g, a] <- log(if (a == b) 1 else .5)
    transmission_log_weight[g, b] <- log(if (a == b) 1 else .5)
  }
  # The emission depends only on the locus and the observed genotype, so each
  # distinct observation is computed once and shared.
  observed <- as.integer(ctx$obsidx[, locus])
  distinct <- unique(observed)
  by_value <- lapply(distinct, function(value) {
    if (value < 0L) return(rep(0, G))
    emission <- emission_probabilities_cpp(
      tab, as.integer(seq_len(G) - 1L), rep.int(value, G))
    .log_probability_ln(emission, "simp observed-genotype emission")
  })
  observation <- by_value[match(observed, distinct)]
  names(observation) <- ids
  list(tab = tab, k = k, G = G, geno = geno, child_index = child_index,
       log_p = log_p, prior_ln = prior,
       transmission_log_weight = transmission_log_weight,
       observation_ln = observation,
       parent_joint_cache = new.env(parent = emptyenv()),
       child_observation_cache = new.env(parent = emptyenv()),
       child_observation_cache_enabled = isTRUE(
         child_observation_cache_enabled))
}

.message_topological_order <- function(parents) {
  n <- nrow(parents)
  indegree <- rowSums(parents > 0L)
  reverse <- vector("list", n)
  for (child in seq_len(n)) for (parent in parents[child, ])
    if (parent > 0L) reverse[[parent]] <- c(reverse[[parent]], child)
  queue <- which(indegree == 0L); out <- integer()
  while (length(queue)) {
    node <- queue[1L]; queue <- queue[-1L]
    out <- c(out, node)
    for (child in reverse[[node]]) {
      indegree[child] <- indegree[child] - 1L
      if (indegree[child] == 0L) queue <- c(queue, child)
    }
  }
  if (length(out) != n) stop("simp snapshot requires an acyclic parent graph",
                             call. = FALSE)
  out
}

.message_snapshot_families <- function(ids, parents) {
  assigned <- which(rowSums(parents > 0L) > 0L)
  if (!length(assigned)) return(list(families = list(), by_parent =
    setNames(vector("list", length(ids)), ids)))
  key <- paste(parents[assigned, 1L], parents[assigned, 2L], sep = ":")
  groups <- split(assigned, key)
  families <- lapply(names(groups), function(k) {
    child <- groups[[k]]
    list(key = k, dam = parents[child[1L], 1L],
         sire = parents[child[1L], 2L], children = child)
  })
  names(families) <- names(groups)
  by_parent <- vector("list", length(ids)); names(by_parent) <- ids
  for (i in seq_along(families)) for (parent in
    unique(c(families[[i]]$dam, families[[i]]$sire)))
    if (parent > 0L) by_parent[[parent]] <- c(by_parent[[parent]], i)
  list(families = families, by_parent = by_parent)
}

.message_snapshot_lock <- function(snapshot) {
  for (nm in ls(snapshot, all.names = TRUE)) lockBinding(nm, snapshot)
  snapshot
}

.message_compact_snapshot_inputs <- function(snapshot) {
  ids <- snapshot$genotype_state_metadata$ids
  list(
    n_individuals = as.integer(length(ids)),
    message_revision = as.integer(snapshot$message_revision),
    prior_ln = lapply(snapshot$loci, `[[`, "prior_ln"),
    log_p = lapply(snapshot$loci, `[[`, "log_p"),
    transmission_log_weight = lapply(
      snapshot$loci, `[[`, "transmission_log_weight"),
    child_index = lapply(snapshot$loci, `[[`, "child_index"),
    observations_ln = lapply(snapshot$loci, function(locus)
      do.call(cbind, locus$observation_ln)),
    genotype_alleles = snapshot$context_identity$G,
    observed_genotypes = snapshot$context_identity$obsidx,
    id_index = setNames(as.integer(seq_along(ids)), ids)
  )
}


#' Build the initial message snapshot.
#' @noRd
.build_message_snapshot <- function(ctx, state,
                                         child_observation_cache_enabled = TRUE,
                                         purpose = c("search", "final-output-scoring")) {
  purpose <- match.arg(purpose)
  if (!inherits(ctx, "PaPeR_inference_context") ||
      !ctx$Complex %in% c("simp", "full"))
    stop("the Stage-1 message snapshot requires a Complex='simp' or 'full' context",
         call. = FALSE)
  if (!inherits(state, "PaPeR_PedigreeState"))
    stop("the simp message snapshot requires a ParentageState", call. = FALSE)
  ids <- .parentage_state_ids(state)
  if (!identical(ids, rownames(ctx$G)))
    stop("state IDs must match the inference context", call. = FALSE)
  snapshot <- new.env(parent = emptyenv())
  snapshot$schema_version <- .message_schema
  snapshot$context_identity <- ctx
  snapshot$purpose <- purpose
  parents <- state$parents
  order <- .message_topological_order(parents)
  loci <- lapply(seq_along(ctx$markers), function(l)
    .message_locus_data(
      ctx, l, ids,
      child_observation_cache_enabled = child_observation_cache_enabled))
  # The messages themselves are computed natively: every search and final
  # scoring publishes all of them from the parents before any is read.
  names(loci) <- names(ctx$markers)
  routing <- .message_snapshot_families(ids, parents)
  snapshot$context_token <- paste0(ctx$schema_version, ":",
    length(ids), ":", length(loci), ":", state$message_revision)
  snapshot$purpose <- purpose
  snapshot$prepared_locus_metadata <- lapply(loci, function(x)
    list(k = x$k, G = x$G,
         maximum_temporary_joint_cells = x$G^2,
         maximum_temporary_joint_bytes = 8 * x$G^2))
  snapshot$genotype_state_metadata <- list(
    ids = ids, id_index = setNames(as.integer(seq_along(ids)), ids),
    G_dim = dim(ctx$G), obs_dim = dim(ctx$obsidx),
    locus_names = attr(ctx$G, "locus_names", exact = TRUE),
    n_alleles = attr(ctx$G, "n_alleles", exact = TRUE))
  snapshot$message_revision <- as.integer(state$message_revision)
  snapshot$graph_revision <- as.integer(state$graph_revision)
  snapshot$message_signature <- paste0("message-revision=", state$message_revision)
  snapshot$parents_at_construction <- parents
  snapshot$topological_order <- order
  snapshot$loci <- loci
  snapshot$families <- routing$families
  snapshot$families_by_parent <- routing$by_parent
  snapshot$graph_provenance <- list(
    message_revision = as.integer(state$message_revision),
    graph_revision = as.integer(state$graph_revision),
    parents_at_construction = parents,
    purpose = purpose)
  snapshot$bounded_cache_metadata <- list(
    persistent_dense_parent_pair_tables = 0L,
    cached_loci = length(loci),
    cached_individual_locus_messages = length(ids) * length(loci),
    child_observation_cache_enabled = isTRUE(child_observation_cache_enabled),
    maximum_temporary_joint_cells = max(vapply(loci, function(x) x$G^2,
                                                numeric(1))),
    maximum_temporary_joint_bytes = max(vapply(loci, function(x) 8 * x$G^2,
                                                numeric(1))))
  snapshot$diagnostic_metadata <- list(
    topology_status = "relationship_source_mapped",
    supported_motifs = c("repeated_full_siblings", "maternal_half_siblings",
      "paternal_half_siblings", "repeated_breeders", "multigenerational_typed",
      "direct_ancestral_mating", "deeper_shared_ancestry_search_approximation"),
    exact_equality_boundary = c("relationship_acyclic_parentage",
      "repeated_full_sibling_families", "half_sibling_families",
      "direct_parent_offspring_co_parents"),
    approximation_boundary =
      "multiply connected and deeper shared-ancestry simp routing",
    publication = if (identical(purpose, "final-output-scoring"))
      "final-output-only" else "frozen within one parentage pass",
    snapshot_purpose = purpose,
    local_scratch = "bounded current-family calculations",
    log_base = "e")
  if (purpose %in% c("search", "final-output-scoring")) {
    compact_inputs <- .message_compact_snapshot_inputs(snapshot)
    snapshot$compiled <- build_snapshot_cpp(compact_inputs)
  } else snapshot$compiled <- NULL
  class(snapshot) <- c("PaPeR_message_snapshot",
                       "PaPeR_message_provider")
  .message_snapshot_lock(snapshot)
  snapshot
}
