# Test-only exact partition oracle.
#
# An independent, deliberately plain R evaluator of the whole-pedigree genetic
# likelihood on compact locus tables, for tests that check another route's
# value against exact variable elimination. It shares no code with production:
#
#   * every node is a genotype variable on the compact genotype list
#     (`tab$geno`, canonical sorted allele pairs, 1-based);
#   * a node without parents has the founder prior `tab$pi` (unless its prior
#     is replaced by a boundary factor, `replaced_founder_priors`);
#   * a node with a parent pair has Mendelian transmission (each parent passes
#     one of its two alleles with probability 1/2);
#   * a typed node (row in `node_rows`, called genotype `obsidx[row, locus] >= 0`)
#     has the emission of the compact error model of its table
#     (compact-locus-v1 `Err`/`ErrProfile`, or compact-locus-v2
#     dropout/foreign); an untyped call (-1) has none;
#   * `outside_factors` multiply in boundary factors on one or two nodes
#     (log values by locus plus a per-locus log scale; for two nodes the first
#     node is the most significant index);
#   * the "evidence" partition removes the observations of the excluded nodes;
#     the conditional is all minus evidence; all values are natural logs.
#
# Loci are independent. Each is summed out by greedy min-degree variable
# elimination in log space (log-sum-exp), so any pedigree with loops works.
#
#   .test_exact_partition_request(): the same canonical request fields the
#       production tests used to build (sorted node ids, parent_pairs, ...).
#   .test_exact_partition_evaluate(): the result fields tests read: `exact`,
#       `logZ_all_ln`, `logZ_evidence_ln`, `conditional_ln`, and `per_locus`
#       (each with `all$logZ_ln` and `evidence$logZ_ln`).
# It also accepts a native-format request list (node_ids, parent_pairs,
# node_rows, obsidx, locus_tables, excluded_nodes, outside_factors, ...).
# It is itself checked against full enumeration in
# test-parent-pair-evidence-reads-cut-links-exactly.R.

.test_exact_partition_request <- function(
    request_id, node_ids, parents, node_rows, obsidx, locus_tables,
    excluded_observation_nodes = character(), topology_provenance = NULL,
    hypothesis_id = NA_character_) {
  if (!is.character(node_ids) || !length(node_ids) || anyNA(node_ids) ||
      any(!nzchar(node_ids)) || anyDuplicated(node_ids))
    stop("node_ids must be unique nonempty character IDs", call. = FALSE)
  if (!is.list(parents) || !setequal(names(parents), node_ids))
    stop("parents must be a list named by exactly node_ids", call. = FALSE)
  ids <- sort(as.character(node_ids), method = "radix")
  pairs <- matrix(0L, length(ids), 2L)
  for (i in seq_along(ids)) {
    parent <- as.character(parents[[ids[[i]]]])
    if (length(parent) == 0L) next
    if (length(parent) != 2L || anyNA(parent) || parent[[1L]] == parent[[2L]] ||
        ids[[i]] %in% parent || any(!parent %in% ids))
      stop("node '", ids[[i]], "' must have zero or two distinct known parents, not itself",
           call. = FALSE)
    pairs[i, ] <- match(parent, ids)
  }
  indegree <- rowSums(pairs > 0L); queue <- which(indegree == 0L); seen <- 0L
  while (length(queue)) {
    node <- queue[[1L]]; queue <- queue[-1L]; seen <- seen + 1L
    for (child in which(pairs[, 1L] == node | pairs[, 2L] == node)) {
      indegree[[child]] <- indegree[[child]] - 1L
      if (indegree[[child]] == 0L) queue <- c(queue, child)
    }
  }
  if (seen != length(ids)) stop("topology contains a directed ancestry cycle", call. = FALSE)
  if (!is.matrix(obsidx) || ncol(obsidx) != length(locus_tables))
    stop("obsidx must be a matrix with one column per locus table", call. = FALSE)
  obs <- matrix(as.integer(obsidx), nrow(obsidx), ncol(obsidx), dimnames = dimnames(obsidx))
  obs[is.na(obs)] <- -1L
  for (l in seq_along(locus_tables))
    if (any(obs[, l] < -1L | obs[, l] >= locus_tables[[l]]$G))
      stop("obsidx contains an out-of-range genotype index", call. = FALSE)
  if (is.null(names(node_rows)) || !setequal(names(node_rows), ids))
    stop("node_rows must be named by exactly node_ids", call. = FALSE)
  rows <- as.integer(node_rows[ids])
  if (any(!is.na(rows) & (rows < 1L | rows > nrow(obs))) || anyDuplicated(rows[!is.na(rows)]))
    stop("node_rows must map nodes to distinct observation rows", call. = FALSE)
  excluded <- sort(as.character(excluded_observation_nodes), method = "radix")
  if (any(!excluded %in% ids) || anyDuplicated(excluded) || anyNA(rows[match(excluded, ids)]))
    stop("excluded_observation_nodes must be unique observed nodes", call. = FALSE)
  request <- list(
    request_id = request_id, hypothesis_id = hypothesis_id,
    node_ids = ids, parents = lapply(seq_along(ids), function(i) ids[pairs[i, pairs[i, ] > 0L]]),
    parent_pairs = pairs, node_rows = stats::setNames(rows, ids),
    excluded_nodes = match(excluded, ids), excluded_observation_nodes = excluded,
    obsidx = obs, locus_tables = locus_tables, topology_provenance = topology_provenance,
    requested_partition = "all_and_evidence")
  names(request$parents) <- ids
  class(request) <- "TestExactPartitionRequest"
  request
}

# Compact genotype index (1-based) of the allele pair (a, b), vectorized.
.test_exact_partition_geno_index <- function(a, b, k) {
  lo <- pmin(a, b); hi <- pmax(a, b)
  (lo - 1L) * k - (lo - 1L) * (lo - 2L) / 2L + (hi - lo) + 1L
}

# Mendelian transmission array [dam, sire, child] on the genotype list.
.test_exact_partition_transmission <- function(tab) {
  G <- tab$G; k <- tab$k; geno <- tab$geno
  pair <- expand.grid(a = seq_len(G), b = seq_len(G))
  out <- array(0, c(G, G, G))
  for (i in 1:2) for (j in 1:2) {
    child <- .test_exact_partition_geno_index(geno[pair$a, i], geno[pair$b, j], k)
    out[cbind(pair$a, pair$b, child)] <- out[cbind(pair$a, pair$b, child)] + 0.25
  }
  out
}

# Emission matrix [true genotype, called genotype] of the table's error model.
.test_exact_partition_emission <- function(tab) {
  G <- tab$G; geno <- tab$geno
  out <- matrix(0, G, G)
  v2 <- identical(tab$schema_version, "compact-locus-v2")
  if (v2) {
    q <- function(truth, observed)
      (truth == observed) * (1 - tab$Foreign) + tab$Foreign * tab$ForeignQ[observed]
    residual <- function(ta, tb, oa, ob) {
      if (oa == ob) q(ta, oa) * q(tb, oa) else q(ta, oa) * q(tb, ob) + q(ta, ob) * q(tb, oa)
    }
  }
  for (t in seq_len(G)) for (o in seq_len(G)) {
    ta <- geno[t, 1L]; tb <- geno[t, 2L]; oa <- geno[o, 1L]; ob <- geno[o, 2L]
    out[t, o] <- if (v2) {
      if (ta == tb) residual(ta, tb, oa, ob) else
        (1 - tab$Dropout) * residual(ta, tb, oa, ob) +
          tab$Dropout / 2 * (residual(ta, ta, oa, ob) + residual(tb, tb, oa, ob))
    } else if (t == o) {
      1 - tab$Err
    } else if (tab$Err == 0) {
      0
    } else {
      overlap <- if (ta == tb) (oa == ta) + (ob == ta) else
        as.integer(oa == ta || ob == ta) + as.integer(oa == tb || ob == tb)
      weight <- if (overlap == 0L) tab$ErrProfile[["w_Far"]] else
        if (oa == ob) tab$ErrProfile[["w_Hom"]] else tab$ErrProfile[["w_Het"]]
      tab$Err * weight / if (ta == tb) tab$Z_hom else tab$Z_het
    }
  }
  out
}

# Cached digit matrices: row = cell of a table over m variables of G states
# (first variable fastest), column p = the state (0-based) of variable p.
.test_exact_partition_digits <- local({
  cache <- new.env()
  function(G, m) {
    key <- paste(G, m)
    if (is.null(cache[[key]])) {
      cell <- seq_len(G^m) - 1
      cache[[key]] <- vapply(seq_len(m), function(p) (cell %/% G^(p - 1L)) %% G, numeric(G^m))
      if (!is.matrix(cache[[key]])) cache[[key]] <- matrix(cache[[key]], ncol = m)
    }
    cache[[key]]
  }
})

# A factor is list(vars, ln): `ln` is the log value table, first variable
# fastest. Eliminates `v` from the product of `factors` (all containing v).
.test_exact_partition_eliminate <- function(factors, v, G) {
  vars <- unique(c(unlist(lapply(factors, `[[`, "vars")), v))
  vars <- c(setdiff(vars, v), v)
  m <- length(vars)
  digits <- .test_exact_partition_digits(G, m)
  total <- numeric(nrow(digits))
  for (f in factors) {
    place <- match(f$vars, vars)
    index <- 1 + as.vector(digits[, place, drop = FALSE] %*% G^(seq_along(place) - 1L))
    total <- total + f$ln[index]
  }
  if (m == 1L) {
    top <- max(total)
    return(list(vars = integer(), ln = if (is.infinite(top)) -Inf else top + log(sum(exp(total - top)))))
  }
  mat <- matrix(total, nrow = G^(m - 1L), ncol = G)
  top <- mat[cbind(seq_len(nrow(mat)), max.col(mat, ties.method = "first"))]
  out <- ifelse(is.infinite(top), -Inf, top + log(rowSums(exp(mat - ifelse(is.infinite(top), 0, top)))))
  list(vars = vars[-m], ln = out)
}

# Greedy min-degree elimination order on the interaction graph of the scopes.
.test_exact_partition_order <- function(n, scopes) {
  adjacent <- lapply(seq_len(n), function(i) integer())
  for (s in scopes) if (length(s) > 1L) for (a in s) adjacent[[a]] <- union(adjacent[[a]], setdiff(s, a))
  remaining <- seq_len(n)
  order <- integer()
  while (length(remaining)) {
    degree <- vapply(remaining, function(a) length(intersect(adjacent[[a]], remaining)), 0L)
    pick <- remaining[[which.min(degree)]]
    neighbours <- intersect(adjacent[[pick]], remaining)
    for (a in neighbours) adjacent[[a]] <- union(adjacent[[a]], setdiff(neighbours, a))
    order <- c(order, pick)
    remaining <- setdiff(remaining, pick)
  }
  order
}

# Natural-log partition of one locus with the given emissions kept.
.test_exact_partition_locus <- function(request, l, order, kept, model) {
  tab <- request$locus_tables[[l]]; G <- tab$G; n <- length(request$node_ids)
  pairs <- request$parent_pairs
  replaced <- if (is.null(request$replaced_founder_priors)) integer() else
    as.integer(request$replaced_founder_priors)
  factors <- list()
  for (i in seq_len(n)) {
    if (all(pairs[i, ] == 0L)) {
      if (!i %in% replaced) factors[[length(factors) + 1L]] <- list(vars = i, ln = log(tab$pi))
    } else {
      factors[[length(factors) + 1L]] <- list(vars = c(pairs[i, ], i), ln = model$ln_transmission)
    }
    row <- request$node_rows[[i]]
    if (i %in% kept && !is.na(row)) {
      called <- request$obsidx[row, l]
      if (called >= 0L) factors[[length(factors) + 1L]] <- list(vars = i, ln = model$ln_emission[, called + 1L])
    }
  }
  for (factor in request$outside_factors) {
    ln <- as.double(factor$values_ln_by_locus[[l]]) + as.double(factor$scale_ln_by_locus[[l]])
    # The request lists the first node as the most significant index; factor
    # tables here run the first variable fastest.
    if (length(factor$node_indices) == 2L) ln <- as.vector(matrix(ln, G, G, byrow = TRUE))
    factors[[length(factors) + 1L]] <- list(vars = as.integer(factor$node_indices), ln = ln)
  }
  for (v in order) {
    hit <- vapply(factors, function(f) v %in% f$vars, logical(1))
    if (!any(hit)) next
    factors <- c(factors[!hit], list(.test_exact_partition_eliminate(factors[hit], v, G)))
  }
  sum(vapply(factors, function(f) f$ln, numeric(1)))
}

.test_exact_partition_evaluate <- function(request) {
  n <- length(request$node_ids)
  excluded <- if (is.null(request$excluded_nodes)) integer() else as.integer(request$excluded_nodes)
  all_only <- identical(request$requested_partition, "all_only")
  factor_scopes <- lapply(request$outside_factors, function(f) as.integer(f$node_indices))
  scopes <- c(lapply(seq_len(n), function(i) {
    p <- request$parent_pairs[i, ]; if (all(p == 0L)) i else c(p, i)
  }), factor_scopes)
  order <- .test_exact_partition_order(n, scopes)
  models <- list()
  per_locus <- vector("list", length(request$locus_tables))
  for (l in seq_along(per_locus)) {
    tab <- request$locus_tables[[l]]
    model <- NULL
    for (m in models) if (identical(m$tab, tab)) model <- m
    if (is.null(model)) {
      model <- list(tab = tab,
        ln_transmission = log(as.vector(.test_exact_partition_transmission(tab))),
        ln_emission = log(.test_exact_partition_emission(tab)))
      models[[length(models) + 1L]] <- model
    }
    all_ln <- .test_exact_partition_locus(request, l, order, seq_len(n), model)
    evidence_ln <- if (all_only) NA_real_ else if (!length(excluded)) all_ln else
      .test_exact_partition_locus(request, l, order, setdiff(seq_len(n), excluded), model)
    per_locus[[l]] <- list(locus_index = l, all = list(logZ_ln = all_ln),
      evidence = list(logZ_ln = evidence_ln),
      conditional_ln = if (all_only || !is.finite(evidence_ln)) NA_real_ else all_ln - evidence_ln)
  }
  total <- function(x) if (any(is.infinite(x) & x < 0)) -Inf else sum(x)
  all_total <- total(vapply(per_locus, function(x) x$all$logZ_ln, numeric(1)))
  evidence_total <- if (all_only) NA_real_ else
    total(vapply(per_locus, function(x) x$evidence$logZ_ln, numeric(1)))
  list(request_id = request$request_id, exact = TRUE,
    requested_partition = if (all_only) "all_only" else "all_and_evidence",
    logZ_all_ln = all_total, logZ_evidence_ln = evidence_total,
    conditional_ln = if (all_only || !is.finite(evidence_total)) NA_real_ else
      if (is.infinite(all_total)) -Inf else all_total - evidence_total,
    per_locus = per_locus)
}
