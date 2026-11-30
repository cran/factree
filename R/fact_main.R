#' Factor-Augmented Clustering Tree
#'
#' @description
#' Recursively clusters time series using covariate splits. The comparison rank
#' is selected once at the root from averaged-projector eigenvalues, or
#' supplied in \code{control$r_c}. All descendants inherit that rank.
#'
#' @param X Finite numeric covariate matrix with dimension \eqn{N \times p}.
#' @param Y Finite numeric time series matrix with dimension \eqn{T \times N}.
#' @param control A list with the following optional entries:
#'   \describe{
#'     \item{\code{rank_max}}{Maximum candidate factor rank; default \code{12}.}
#'     \item{\code{r_c}}{Use \code{NULL} to select the comparison rank at the root (default), or supply a positive integer for the whole tree.}
#'     \item{\code{minsplit}}{Minimum parent size for splitting; default \code{90}.}
#'     \item{\code{minbucket}}{Minimum child size; default \code{30}.}
#'     \item{\code{sep}}{Candidate split stride: a positive integer or \code{"auto"}; default \code{1}.}
#'     \item{\code{parallel}}{Parallel split search; default \code{FALSE}.}
#'     \item{\code{n_cores}}{Number of workers; \code{NULL} selects automatically.}
#'     \item{\code{verbose}}{Print progress; default \code{FALSE}.}
#'   }
#' @param rank_method Working-rank criterion: \code{"PC2"} (default, Bai--Ng \eqn{PC_{p2}}),
#'   \code{"BIC1"}, or Bai--Ng \code{"BIC3"}.
#'
#' @details
#' Each node uses one working rank for both candidate children, selected by PC2
#' by default. Splits compare their factor spaces through projector eigenvalues.
#' The stopping tolerance uses the PCA residual energy at the selected rank.
#' In automatic mode the root selects the smallest qualifying rank, using
#' the upper and lower eigenvalue extrema across admissible splits. With
#' \eqn{\hat{\ell}_0=1}{ell_0 = 1} and a working rank above one, rank one
#' qualifies when \eqn{\hat{\ell}_1<1-h\le\hat{u}_1}{ell_1 < 1-h <= u_1}.
#' An empty qualifying set makes the root terminal. Given a comparison rank \eqn{k},
#' an eligible descendant splits when its working rank exceeds \eqn{k} and the
#' minimum \eqn{k}-th eigenvalue across admissible splits is below \eqn{1-5h/3},
#' where \eqn{h} is the node's stopping tolerance. With a supplied rank, the
#' root uses the cutoff \eqn{1-h}. The chosen split minimises
#' the sum of the leading \eqn{k} eigenvalues.
#'
#' @return An object of class \code{"FACT"},
#'   containing \code{frame} (node and
#'   split information), \code{diagnostics} (candidate spectra and scores),
#'   \code{membership} (terminal node labels), \code{control}, \code{terms},
#'   factor estimates \code{G}, \code{F}, and loading estimates \code{Gamma},
#'   \code{Lambda}. Local estimates are lists named by terminal node ID.
#'   Absent factors and loadings are zero-column matrices. \code{terms$r_c}
#'   gives the comparison rank, zero for an empty qualifying set, or
#'   \code{NA} if a size or covariate restriction precluded root selection.
#'   For evaluated splits, \code{frame$lower_eigenvalue} and
#'   \code{frame$threshold} record the minimum eigenvalue at the comparison
#'   rank and its cutoff. \code{frame$statistic} records the minimum sum used
#'   to choose the cut.
#'
#' @references
#' Bai, J. and Ng, S. (2002). Determining the number of factors in approximate
#' factor models. Econometrica, 70(1), 191--221. \doi{10.1111/1468-0262.00273}.
#'
#' @seealso \code{\link{recover_factors}}, \code{\link{print.FACT}}, \code{\link{plot.FACT}}
#' @examples
#' \donttest{
#' dat <- gendata(seed = 1, T = 60, N = rep(50, 4), p = 3)
#' fit <- FACT(dat$X, dat$Y, control = list(sep = 2))
#' table(dat$group, fit$membership)
#' dim(fit$G)
#' lapply(fit$F, dim)
#' plot(fit)
#' }
#' @export
FACT <- function(X, Y, control = list(), rank_method = c("PC2", "BIC1", "BIC3")) {
  rank_method <- match.arg(rank_method)
  defaults <- list(rank_max = 12L, r_c = NULL,
    minsplit = 90L, minbucket = 30L, sep = 1L,
    parallel = FALSE, n_cores = NULL, verbose = FALSE)
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || any(!nzchar(names(control)))))) {
    stop("control must be a named list.", call. = FALSE)
  }
  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown)) {
    stop("Unsupported FACT control parameter(s): ", paste(unknown, collapse = ", "),
         ".", call. = FALSE)
  }
  control <- utils::modifyList(defaults, control, keep.null = TRUE)
  if (!is.matrix(X) || !is.numeric(X) || !is.matrix(Y) || !is.numeric(Y) ||
      nrow(X) != ncol(Y) || min(dim(X)) < 1 || min(dim(Y)) < 1 ||
      any(!is.finite(X)) || any(!is.finite(Y))) {
    stop("X and Y must be finite numeric matrices with nrow(X) = ncol(Y).",
         call. = FALSE)
  }
  positive_integer <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x >= 1 && x == floor(x)
  }
  for (name in c("rank_max", "minsplit", "minbucket")) {
    if (!positive_integer(control[[name]])) {
      stop("control$", name, " must be a positive integer.", call. = FALSE)
    }
  }
  if (!is.null(control$r_c) &&
      (!positive_integer(control$r_c) || control$r_c > min(control$rank_max, nrow(Y)))) {
    stop("control$r_c must be NULL or a positive integer no larger than ",
         "min(control$rank_max, nrow(Y)).", call. = FALSE)
  }
  if (!identical(control$sep, "auto") && !positive_integer(control$sep)) {
    stop("control$sep must be a positive integer or 'auto'.", call. = FALSE)
  }
  for (name in c("parallel", "verbose")) {
    if (!is.logical(control[[name]]) || length(control[[name]]) != 1L ||
        is.na(control[[name]])) {
      stop("control$", name, " must be TRUE or FALSE.", call. = FALSE)
    }
  }
  if (!is.null(control$n_cores) && !positive_integer(control$n_cores)) {
    stop("control$n_cores must be NULL or a positive integer.", call. = FALSE)
  }
  if (is.null(colnames(X))) colnames(X) <- paste0("X", seq_len(ncol(X)))
  K <- min(control$rank_max, nrow(Y))
  if (control$parallel && ncol(X) > 1L) {
    cores <- control$n_cores
    if (is.null(cores)) {
      detected <- parallel::detectCores()
      cores <- if (is.na(detected)) 1L else max(1L, detected - 1L)
    }
    cl <- parallel::makeCluster(min(cores, ncol(X)))
    doParallel::registerDoParallel(cl)
    on.exit({ parallel::stopCluster(cl); foreach::registerDoSEQ() }, add = TRUE)
  }

  new_node <- function(id, n, parent, rc) {
    data.frame(node_id = id, is_leaf = FALSE, n_obs = n, parent_id = parent,
      rank = NA_integer_, rank_cap = NA_integer_,
      r_c = rc,
      noise_variance = NA_real_, noise_fraction = NA_real_, h = NA_real_,
      lower_eigenvalue = NA_real_, threshold = NA_real_, n_candidates = 0L,
      stop_reason = NA_character_,
      split_var = NA_character_, split_val = NA_real_, statistic = NA_real_,
      left_child = NA_integer_, right_child = NA_integer_,
      stringsAsFactors = FALSE)
  }
  root_rc <- if (is.null(control$r_c)) NA_integer_ else as.integer(control$r_c)
  nodes <- new_node(1L, ncol(Y), 0L, root_rc)
  diagnostics <- list()
  membership <- integer(ncol(Y))
  grow <- function(node_id, indices) {
    X_node <- X[indices, , drop = FALSE]
    Y_node <- Y[, indices, drop = FALSE]
    n_node <- length(indices)
    row <- match(node_id, nodes$node_id)
    rc <- nodes$r_c[row]
    rank_fit <- select_rank(Y_node, control$rank_max, method = rank_method)
    noise <- estimate_node_residual(rank_fit$singular_values, n_node, nrow(Y),
                                    rank_fit$rank)
    nodes[row, c("rank", "rank_cap", "noise_variance", "noise_fraction", "h")] <<-
      list(rank_fit$rank, rank_fit$cap, noise$variance, noise$fraction, noise$h)
    diagnostics[[as.character(node_id)]] <<- list(upper = numeric(),
      lower = numeric(), accepted = integer(), scores = numeric())
    stop_node <- function(reason) {
      nodes[row, "is_leaf"] <<- TRUE
      nodes[row, "stop_reason"] <<- reason
      membership[indices] <<- node_id
    }
    if (n_node < control$minsplit) return(stop_node("minsplit"))
    if (nrow(unique(X_node)) < 2L) return(stop_node("no_covariate_split"))
    if (is.na(rc) && rank_fit$rank <= 1L) {
      nodes$r_c[row] <<- 0L
      return(stop_node("empty_rank_set"))
    }
    if (!is.na(rc) && rank_fit$rank <= rc) {
      return(stop_node("rank_not_above_rc"))
    }
    if (control$verbose) message("Scanning node ", node_id, " (n=", n_node, ").")
    scan <- scan_node_splits(X_node, Y_node, rank_fit$rank, K, control)
    nodes[row, "n_candidates"] <<- scan$n_candidates
    if (!scan$n_candidates) return(stop_node("no_admissible_split"))
    accepted <- integer()
    if (is.na(rc)) {
      selected <- select_comparison_rank(scan$upper, scan$lower, noise$h, rank_fit$rank)
      rc <- selected$rank
      accepted <- selected$accepted
      nodes$r_c[row] <<- rc
    }
    diagnostics[[as.character(node_id)]] <<- list(upper = scan$upper,
      lower = scan$lower, accepted = accepted, scores = scan$scores)
    if (rc == 0L) return(stop_node("empty_rank_set"))

    variable <- scan$variables[rc]
    cut <- scan$cuts[rc]
    lower_eigenvalue <- scan$lower[rc]
    threshold <- if (node_id == 1L) 1 - noise$h else 1 - (5 / 3) * noise$h
    nodes[row, c("split_var", "split_val", "statistic", "lower_eigenvalue", "threshold")] <<-
      list(colnames(X)[variable], cut, scan$scores[rc], lower_eigenvalue, threshold)
    if (lower_eigenvalue >= threshold) return(stop_node("threshold"))
    left <- indices[X_node[, variable] < cut]
    right <- indices[X_node[, variable] >= cut]
    left_id <- nrow(nodes) + 1L
    right_id <- left_id + 1L
    nodes[row, c("left_child", "right_child")] <<- list(left_id, right_id)
    nodes <<- rbind(nodes, new_node(left_id, length(left), node_id, rc),
                    new_node(right_id, length(right), node_id, rc))
    grow(left_id, left)
    grow(right_id, right)
  }
  grow(1L, seq_len(ncol(Y)))
  nodes <- nodes[order(nodes$node_id), , drop = FALSE]
  rownames(nodes) <- NULL
  diagnostics <- diagnostics[as.character(nodes$node_id)]
  leaf_ranks <- NULL
  if (rank_method == "PC2") {
    leaf_ranks <- stats::setNames(nodes$rank[nodes$is_leaf], nodes$node_id[nodes$is_leaf])
  }
  factors <- recover_group_factors(Y, membership, control$rank_max, leaf_ranks)
  structure(list(frame = nodes, membership = membership,
    diagnostics = diagnostics, control = control,
    G = factors$G, F = factors$F, Gamma = factors$Gamma, Lambda = factors$Lambda,
    terms = list(X_names = colnames(X), Y_dim = dim(Y), rank_method = rank_method,
      rank_max = control$rank_max, K = K,
      r_c = nodes$r_c[1L],
      comparison_rank_method = if (is.null(control$r_c)) "root_extrema"
        else "fixed")), class = "FACT")
}
