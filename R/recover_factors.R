# Select the node working rank and retain its singular values for residuals.
select_rank <- function(Y_node, rank_max, method = c("BIC1", "PC2", "BIC3")) {
  method <- match.arg(method)
  T_node <- nrow(Y_node)
  n_node <- ncol(Y_node)
  rank_max <- min(rank_max, T_node, n_node)
  if (rank_max < 1) {
    return(list(rank = 0L, cap = rank_max,
                singular_values = numeric(min(T_node, n_node))))
  }
  gram <- if (n_node < T_node) crossprod(Y_node) else tcrossprod(Y_node)
  values <- pmax(eigen(gram, symmetric = TRUE, only.values = TRUE)$values, 0)
  values[values <= .Machine$double.eps * max(dim(Y_node)) * max(values)] <- 0
  residual <- c(rev(cumsum(rev(values))), 0)[seq_len(rank_max + 1)] /
    (T_node * n_node)
  k <- 0:rank_max
  criterion <- if (method == "BIC1") {
    residual + k * residual[rank_max + 1] * log(T_node) / T_node
  } else if (method == "PC2") {
    residual + k * residual[rank_max + 1] *
      (n_node + T_node) / (n_node * T_node) * log(min(n_node, T_node))
  } else {
    residual + k * residual[rank_max + 1] *
      (n_node + T_node - k) / (n_node * T_node) * log(n_node * T_node)
  }
  list(rank = which.min(criterion) - 1, cap = rank_max,
       singular_values = sqrt(values))
}

#' Recover Global and Local Factors
#'
#' @param Y Numeric time series matrix, with series in columns.
#' @param membership Group label for each series.
#' @param rank_max Maximum candidate factor rank; default \code{12}.
#' @details
#' Group ranks use PC2. Averaged projections recover global factors; PCA of
#' the remaining data recovers local factors. With one group, all factors
#' are treated as global.
#' @return A list with factor estimates \code{G}, \code{F} and loading estimates
#'   \code{Gamma}, \code{Lambda}. \code{F} and \code{Lambda} are lists named by
#'   group label. Loading rows follow the original series order within each
#'   group; \code{Gamma} follows the full input order. Absent factors and their
#'   loadings are zero-column matrices.
#' @seealso \code{\link{FACT}}
#' @export
recover_factors <- function(Y, membership, rank_max = 12) {
  if (!is.matrix(Y) || !is.numeric(Y) || min(dim(Y)) < 1 ||
      any(!is.finite(Y)) || !is.atomic(membership) ||
      !is.null(dim(membership)) || length(membership) != ncol(Y) ||
      anyNA(membership)) {
    stop("Y must be a finite numeric matrix with one nonmissing group label per column.",
         call. = FALSE)
  }
  if (!is.numeric(rank_max) || length(rank_max) != 1 || !is.finite(rank_max) ||
      rank_max < 1 || rank_max != floor(rank_max)) {
    stop("rank_max must be a positive integer.", call. = FALSE)
  }
  recover_group_factors(Y, membership, rank_max)
}

recover_group_factors <- function(Y, membership, rank_max, leaf_ranks = NULL) {
  groups <- split(seq_len(ncol(Y)), membership, drop = TRUE)
  M <- length(groups)
  T <- nrow(Y)
  N <- ncol(Y)
  if (M > 1L) {
    Psi <- matrix(0, T, T)
    residual_energy <- 0
  }
  group_ranks <- numeric(M)
  bases <- vector("list", M)
  for (m in seq_along(groups)) {
    Ym <- Y[, groups[[m]], drop = FALSE]
    group_ranks[m] <- if (is.null(leaf_ranks)) {
      select_rank(Ym, rank_max, method = "PC2")$rank
    } else {
      leaf_ranks[[names(groups)[m]]]
    }
    U <- if (group_ranks[m] > 0) svd(Ym, nu = group_ranks[m], nv = 0)$u else matrix(0, T, 0)
    bases[[m]] <- U
    if (M > 1L) {
      Psi <- Psi + tcrossprod(U) / M
      residual_energy <- residual_energy + sum((Ym - U %*% crossprod(U, Ym))^2)
    }
  }
  if (M == 1) {
    G <- sqrt(T) * bases[[1]]
  } else if (min(group_ranks) == 0) {
    G <- matrix(0, T, 0)
  } else {
    noise_fraction <- residual_energy / sum(Y^2)
    tau <- (1 / sqrt(N) + 1 / sqrt(T)) * log(log(sqrt(min(N, T)))) *
      exp(noise_fraction) * (1 - 1 / M)
    decomposition <- eigen(Psi, symmetric = TRUE)
    r0 <- sum(decomposition$values[seq_len(min(group_ranks))] >= 1 - tau)
    G <- sqrt(T) * decomposition$vectors[, seq_len(r0), drop = FALSE]
  }
  Gamma <- crossprod(Y, G) / T
  F <- Lambda <- vector("list", M)
  names(F) <- names(Lambda) <- names(groups)
  for (m in seq_along(groups)) {
    Ym <- Y[, groups[[m]], drop = FALSE]
    local_rank <- group_ranks[m] - ncol(G)
    F[[m]] <- if (local_rank > 0) {
      residual <- Ym - G %*% crossprod(G, Ym) / T
      sqrt(T) * svd(residual, nu = local_rank, nv = 0)$u
    } else matrix(0, T, 0)
    Lambda[[m]] <- crossprod(Ym, F[[m]]) / T
  }
  list(G = G, F = F, Gamma = Gamma, Lambda = Lambda)
}

#' Factor-Space Distance
#'
#' @param Ghat Estimated factors, scaled as in \code{FACT} so that
#'   \eqn{Ghat'Ghat = T I}.
#' @param G Reference factors with the same number of rows and full column rank.
#' @return Spectral-norm distance between the two orthogonal projectors.
#'   Zero-column matrices represent absent factors.
#' @examples
#' G <- diag(4)[, 1:2]
#' projector_distance(2 * G, G)
#' @export
projector_distance <- function(Ghat, G) {
  if (!is.matrix(Ghat) || !is.numeric(Ghat) || !is.matrix(G) || !is.numeric(G) ||
      nrow(G) < 1 || nrow(Ghat) != nrow(G) ||
      any(!is.finite(Ghat)) || any(!is.finite(G))) {
    stop("Ghat and G must be finite numeric matrices with the same positive row count.",
         call. = FALSE)
  }
  Q <- if (ncol(G) > 0) {
    basis <- qr(G)
    if (basis$rank < ncol(G)) stop("G must have full column rank.", call. = FALSE)
    qr.Q(basis)
  } else matrix(0, nrow(G), 0)
  norm(tcrossprod(Ghat) / nrow(G) - tcrossprod(Q), "2")
}
