# Median estimator retained for the node-noise comparison experiments.
mp_median <- function(beta) {
  lower <- (1 - sqrt(beta))^2
  upper <- (1 + sqrt(beta))^2
  density <- function(x) {
    sqrt(pmax(0, (upper - x) * (x - lower))) / (2 * pi * beta * x)
  }
  stats::uniroot(function(x) {
    if (x == lower) return(-0.5)
    stats::integrate(density, lower, x, rel.tol = 1e-9)$value - 0.5
  }, c(lower, upper), tol = 1e-10)$root
}

# Keep the square outside median(): they differ for an even number of values.
estimate_node_noise <- function(singular_values, n_node, T_node) {
  mean_energy <- sum(singular_values^2) / (n_node * T_node)
  if (mean_energy == 0) {
    return(list(variance = 0, fraction = 0, h = 0))
  }
  beta <- min(n_node, T_node) / max(n_node, T_node)
  variance <- stats::median(singular_values)^2 /
    (max(n_node, T_node) * mp_median(beta))
  fraction <- variance / mean_energy
  list(variance = variance, fraction = fraction,
       h = 3 * fraction * (log(n_node) / n_node + log(T_node) / T_node))
}

# PCA residual at the selected parent rank, without a degrees-of-freedom correction.
estimate_node_residual <- function(singular_values, n_node, T_node, node_rank) {
  energy <- sum(singular_values^2)
  residual_energy <- sum(singular_values[seq_along(singular_values) > node_rank]^2)
  fraction <- if (energy == 0) 0 else residual_energy / energy
  list(variance = residual_energy / (n_node * T_node), fraction = fraction,
       h = 3 * fraction * (log(n_node) / n_node + log(T_node) / T_node))
}

# The first lower reference is 1 - h, so k = 1 requires lower[1] < 1 - 2*h.
select_comparison_rank <- function(upper, lower, h, node_rank) {
  accepted <- which(seq_along(upper) < node_rank & upper >= 1 - h &
    lower < c(1 - h, head(lower, -1L)) - h)
  list(rank = if (length(accepted)) accepted[1L] else 0L,
       accepted = accepted)
}
