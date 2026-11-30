# PCA residual at the selected parent rank, without a degrees-of-freedom correction.
estimate_node_residual <- function(singular_values, n_node, T_node, node_rank) {
  energy <- sum(singular_values^2)
  residual_energy <- sum(singular_values[seq_along(singular_values) > node_rank]^2)
  fraction <- if (energy == 0) 0 else residual_energy / energy
  list(variance = residual_energy / (n_node * T_node), fraction = fraction,
       h = 3 * fraction * (log(n_node) / n_node + log(T_node) / T_node))
}

# The first lower reference is 1, so k = 1 requires lower[1] < 1 - h.
select_comparison_rank <- function(upper, lower, h, node_rank) {
  accepted <- which(seq_along(upper) < node_rank & upper >= 1 - h &
    lower < c(1, head(lower, -1L)) - h)
  list(rank = if (length(accepted)) accepted[1L] else 0L,
       accepted = accepted)
}
