#' Print a FACT Tree Object
#'
#' Provides a concise textual representation of the FACT tree structure.
#'
#' @param x An object of class `FACT`, typically the result of a call to `FACT()`.
#' @param ... Additional arguments (not used).
#'
#' @return Invisibly returns the original `FACT` object.
#' @export
#' @method print FACT
print.FACT <- function(x, ...) {
  cat("Factor-Augmented Clustering Tree\n\n")
  cat("Node structure:\n")
  print_node <- function(node_id, depth) {
    node_info <- x$frame[x$frame$node_id == node_id, ]
    prefix <- paste(rep("  ", depth), collapse = "")
    if (node_info$is_leaf) {
      cat(sprintf("%s* Node %d (n=%d, Leaf)\n", prefix, node_info$node_id, node_info$n_obs))
    } else {
      split_text <- sprintf("%s < %.3f", node_info$split_var, node_info$split_val)
      stat_text <- sprintf("stat=%.3f", node_info$statistic)
      cat(sprintf("%s- Node %d (n=%d): %s (%s)\n", prefix, node_info$node_id, node_info$n_obs, split_text, stat_text))
      print_node(node_info$left_child, depth + 1)
      print_node(node_info$right_child, depth + 1)
    }
  }
  print_node(node_id = 1, depth = 0)
  invisible(x)
}


#' Plot a FACT Tree Object
#'
#' Draws a vertical tree with a rounded root box, split variables at internal
#' nodes, thresholds on branches, and narrow terminal-node boxes. Only terminal
#' nodes display sample counts. No caption is added, and outer margins are small.
#'
#' @param x An object of class \code{FACT}, returned by \code{FACT()}.
#' @param cex Text-size multiplier; the default \code{0.8} uses the standard sizes.
#' @param compact Use shorter terminal-node labels.
#' @param labels Optional named character vector mapping covariate names to
#'   short display labels. Unmapped names are shown as supplied in the tree.
#' @param ... Additional arguments (not used).
#'
#' @return Invisibly returns the displayed \code{ggplot} object.
#' @export
#' @method plot FACT
plot.FACT <- function(x, ..., cex = 0.8, compact = FALSE, labels = NULL) {
  if (!is.numeric(cex) || length(cex) != 1L || !is.finite(cex) || cex <= 0) {
    stop("cex must be a positive finite number.", call. = FALSE)
  }
  if (!is.null(labels) && (!is.character(labels) || is.null(names(labels)))) {
    stop("labels must be a named character vector.", call. = FALSE)
  }
  # Declare columns used in ggplot2 expressions for package code checks.
  y <- xend <- yend <- colour <- title <- title_y <- sample <-
    label <- label_x <- label_y <- NULL
  nodes <- x$frame
  root_id <- nodes$node_id[!nodes$parent_id %in% nodes$node_id][1L]
  parents <- nodes[!nodes$is_leaf, , drop = FALSE]
  edges <- data.frame(from = rep(parents$node_id, each = 2L),
    to = as.vector(t(as.matrix(parents[, c("left_child", "right_child"), drop = FALSE]))),
    left = rep(c(TRUE, FALSE), nrow(parents)))
  graph <- igraph::graph_from_data_frame(edges[, c("from", "to")], directed = TRUE,
    vertices = data.frame(name = as.character(nodes$node_id)))
  coordinates <- igraph::layout_as_tree(graph,
    root = match(as.character(root_id), igraph::V(graph)$name), mode = "out")
  coordinates <- coordinates[match(as.character(nodes$node_id), igraph::V(graph)$name), , drop = FALSE]
  nodes$x <- coordinates[, 1]
  nodes$y <- coordinates[, 2] * 1.2
  nodes$variable <- as.character(nodes$split_var)
  if (!is.null(labels)) {
    mapped <- unname(labels[nodes$variable])
    use <- !is.na(mapped)
    nodes$variable[use] <- mapped[use]
  }
  nodes$title <- ifelse(nodes$is_leaf,
    if (compact) paste0("L", nodes$node_id) else paste("Leaf", nodes$node_id),
    nodes$variable)
  nodes$sample <- if (compact) paste0("n", nodes$n_obs) else paste("n =", nodes$n_obs)
  nodes$colour <- ifelse(nodes$is_leaf, "#4C6F83", "#263B4A")
  nodes$title_y <- nodes$y + ifelse(nodes$is_leaf, .10, 0)
  root <- nodes$node_id == root_id
  nodes$title_y[root] <- nodes$y[root] - .10
  # A one-node tree is both the root and a terminal node.
  if (nrow(nodes) == 1L) nodes$title_y[root] <- nodes$y[root]
  parent <- match(edges$from, nodes$node_id)
  child <- match(edges$to, nodes$node_id)
  cuts <- trimws(formatC(nodes$split_val, digits = 6, format = "fg"))
  edges$x <- nodes$x[parent]
  edges$xend <- nodes$x[child]
  edges$y <- nodes$y[parent] - .32
  edges$yend <- nodes$y[child] + .32
  edges$label <- paste(ifelse(edges$left, "<", ">="), cuts[parent])
  edges$label_x <- edges$x * .48 + edges$xend * .52
  edges$label_y <- edges$y * .48 + edges$yend * .52
  cards <- nodes[nodes$is_leaf & !root, , drop = FALSE]
  root_node <- nodes[root, , drop = FALSE]
  samples <- nodes[nodes$is_leaf, , drop = FALSE]
  samples$sample_y <- samples$y - if (nrow(nodes) == 1L) .20 else .13
  sample_y <- NULL
  size <- cex / 0.8
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = edges, ggplot2::aes(x, y, xend = xend, yend = yend),
      colour = "#A0AAB5", linewidth = .45) +
    ggplot2::geom_rect(data = cards,
      ggplot2::aes(xmin = x - .21, xmax = x + .21,
                   ymin = y - .32, ymax = y + .32, colour = colour),
      fill = "white", linewidth = .45) +
    ggplot2::scale_colour_identity() +
    ggplot2::annotation_custom(
      grid::roundrectGrob(r = grid::unit(.12, "snpc"),
        gp = grid::gpar(fill = "#F4F7F9", col = "#4C6F83", lwd = .8)),
      xmin = root_node$x - .21, xmax = root_node$x + .21,
      ymin = root_node$y - .32, ymax = root_node$y + .36)
  branch_labels <- list(data = edges,
    mapping = ggplot2::aes(label_x, label_y, label = label),
    size = 2.65 * size, fill = "white", label.padding = grid::unit(.08, "lines"),
    colour = "#536372")
  if (utils::packageVersion("ggplot2") >= "4.0.0") {
    branch_labels$linewidth <- 0
  } else {
    branch_labels$label.size <- 0
  }
  p <- p + do.call(ggplot2::geom_label, branch_labels) +
    ggplot2::geom_text(data = nodes, ggplot2::aes(x, y = title_y, label = title),
      size = 3.1 * size, fontface = "bold", colour = nodes$colour) +
    ggplot2::geom_text(data = samples, ggplot2::aes(x, y = sample_y, label = sample),
      size = 2.65 * size, colour = "#66727D") +
    ggplot2::geom_text(data = root_node, ggplot2::aes(x, y = y + .18),
      label = "Root", size = 2.65 * size, colour = "#66727D") +
    ggplot2::coord_cartesian(
      xlim = if (nrow(nodes) == 1L) c(-2, 2) else range(nodes$x) + c(-.27, .27),
      ylim = if (nrow(nodes) == 1L) c(-3, 3) else range(nodes$y) + c(-.40, .42),
      expand = FALSE, clip = "off") +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(plot.margin = ggplot2::margin(3, 3, 3, 3))
  print(p)
  invisible(p)
}
