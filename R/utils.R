# Use full SVD near the dimension limit, where a truncated SVD is unsuitable.
child_factor_basis <- function(Y, node_rank) {
  if (node_rank == 0) return(matrix(0, nrow(Y), 0))
  if (min(dim(Y)) < 30 || 2 * node_rank >= min(dim(Y))) {
    svd(Y, nu = node_rank, nv = 0)$u
  } else {
    irlba::irlba(Y, nv = 0, nu = node_rank, work = 10 + node_rank,
                 tol = 1e-10, svtol = 1e-10)$u
  }
}

# Eigenvalues of (P_L + P_R)/2 from principal cosines, including the lower
# branch and zero eigenvalues when K exceeds the retained signal dimension.
calculate_split_spectrum <- function(Y_L, Y_R, node_rank, K) {
  if (min(dim(Y_L)) < node_rank || min(dim(Y_R)) < node_rank) return(NULL)
  if (node_rank == 0) return(numeric(K))
  U_L <- child_factor_basis(Y_L, node_rank)
  U_R <- child_factor_basis(Y_R, node_rank)
  cosines <- svd(crossprod(U_L, U_R), nu = 0, nv = 0)$d
  cosines <- pmin(1, pmax(0, cosines))
  # Exact shared directions should not acquire a spurious gap from roundoff.
  cosines[1 - cosines <= 8 * .Machine$double.eps * nrow(Y_L)] <- 1
  spectrum <- sort(c((1 + cosines) / 2, (1 - cosines) / 2),
                   decreasing = TRUE)
  head(c(spectrum, numeric(K)), K)
}

# Sum leading eigenvalues of the average child projector.
#' @importFrom utils head tail
calculate_split_statistic <- function(Y_L, Y_R, node_rank, r_c) {
  spectrum <- calculate_split_spectrum(Y_L, Y_R, node_rank, r_c)
  if (is.null(spectrum)) Inf else sum(spectrum)
}

# Scan all candidates once. Track extrema and the best cumulative score for
# every rank, so rank selection and split selection use exactly the same set.
#' @importFrom foreach foreach %dopar%
scan_node_splits <- function(X_node, Y_node, node_rank, K, control) {
  n_node <- ncol(Y_node)
  min_child <- max(control$minbucket, ceiling(n_node * 0.1), node_rank)
  scan_feature <- function(j) {
    values <- sort(unique(X_node[, j]))
    if (length(values) < 2L) return(NULL)
    cuts <- head(values, -1L) / 2 + tail(values, -1L) / 2
    step <- if (identical(control$sep, "auto")) {
      if (n_node > 800) ceiling(n_node / 200) else 1L
    } else control$sep
    cuts <- cuts[seq.int(1L, length(cuts), by = step)]
    upper <- rep(-Inf, K)
    lower <- scores <- rep(Inf, K)
    best_cuts <- rep(NA_real_, K)
    n_candidates <- 0L
    for (cut in cuts) {
      left <- X_node[, j] < cut
      if (min(sum(left), sum(!left)) < min_child) next
      spectrum <- calculate_split_spectrum(Y_node[, left, drop = FALSE],
        Y_node[, !left, drop = FALSE], node_rank, K)
      if (is.null(spectrum)) next
      upper <- pmax(upper, spectrum)
      lower <- pmin(lower, spectrum)
      cumulative <- cumsum(spectrum)
      improved <- cumulative < scores
      scores[improved] <- cumulative[improved]
      best_cuts[improved] <- cut
      n_candidates <- n_candidates + 1L
    }
    if (!n_candidates) return(NULL)
    list(upper = upper, lower = lower, scores = scores, cuts = best_cuts,
         variable = j, n_candidates = n_candidates)
  }
  j <- NULL
  if (isTRUE(control$parallel) && ncol(X_node) > 1L) {
    results <- foreach::foreach(j = seq_len(ncol(X_node)),
      .export = c("calculate_split_spectrum", "child_factor_basis"),
      .packages = "irlba") %dopar% {
      scan_feature(j)
    }
  } else {
    results <- lapply(seq_len(ncol(X_node)), scan_feature)
  }
  results <- Filter(Negate(is.null), results)
  if (!length(results)) return(list(n_candidates = 0L))
  upper <- rep(-Inf, K)
  lower <- scores <- rep(Inf, K)
  variables <- rep(NA_integer_, K)
  cuts <- rep(NA_real_, K)
  n_candidates <- 0L
  for (result in results) {
    upper <- pmax(upper, result$upper)
    lower <- pmin(lower, result$lower)
    improved <- result$scores < scores
    scores[improved] <- result$scores[improved]
    variables[improved] <- result$variable
    cuts[improved] <- result$cuts[improved]
    n_candidates <- n_candidates + result$n_candidates
  }
  list(upper = upper, lower = lower, scores = scores, variables = variables,
       cuts = cuts, n_candidates = n_candidates)
}
