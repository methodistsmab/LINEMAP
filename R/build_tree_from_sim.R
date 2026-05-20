#' Build ground-truth phylogenetic trees from simulation output
#'
#' Converts simulation histories and edge tables from `simulate_lineage()` into
#' `phylo` trees. The primary tree uses simulated edge times, and an optional
#' second tree can be built with all edge lengths set to one for
#' division-scaled comparisons.
#'
#' @param sim Simulation output from `simulate_lineage()`.
#' @param gRNA.num Integer. Number of gRNA/barcode positions.
#' @param which Character. Barcode model to use, either `"hg"` or `"sg"`.
#' @param use_full_edges Logical. If `TRUE`, use edge tables whose node labels
#'   include barcode states and timing metadata.
#' @param keep_alive_only Logical. If `TRUE`, prune edges that do not lead to
#'   terminal alive cells.
#' @param set_all_edge_time_to_one Logical. If `TRUE`, also return `phy1`, a
#'   tree with all retained edge lengths set to one.
#' @param rename_cells Logical. If `TRUE`, rename tip labels to cell IDs such as
#'   `"C1"`, `"C2"`.
#' @param plot Logical. If `TRUE`, plot selected output trees.
#' @param plot_which Character. Which tree to plot: `"phy"`, `"phy1"`, `"both"`,
#'   or `"none"`.
#'
#' @return A list with `phy`, optional `phy1`, the retained alive network,
#'   terminal histories, and simple diagnostics.
#'
#' @export
build_tree_from_sim <- function(sim,
                                gRNA.num,
                                which = c("hg", "sg"),
                                use_full_edges = TRUE,   # TRUE -> network.cell.single.*  (has timers in from/to strings)
                                keep_alive_only = TRUE,  # TRUE -> run alive_network_iterative(...)
                                set_all_edge_time_to_one = FALSE, # reproduce your phy1 behavior
                                rename_cells = TRUE,     # map tip labels to C1,C2,...
                                plot = FALSE,
                                plot_which = c("phy", "phy1", "both", "none")) {
  
  which <- match.arg(which)
  
  # ---- pick history list ----
  # supports sim$history$hg / sim$history$sg (recommended)
  # also supports older sim$history$list_hg naming if you used that
  hist_list <- NULL
  if (!is.null(sim$history[[which]])) {
    hist_list <- sim$history[[which]]
  } else if (which == "hg" && !is.null(sim$history$list_hg)) {
    hist_list <- sim$history$list_hg
  } else if (which == "sg" && !is.null(sim$history$list_sg)) {
    hist_list <- sim$history$list_sg
  } else {
    stop("Cannot find sim$history for: ", which)
  }
  
  # ---- name cells like your original list/list1 ----
  names(hist_list) <- paste0("C", seq_along(hist_list))
  
  # ---- choose edge table ----
  if (use_full_edges) {
    edge_mat <- if (which == "hg") sim$edges$hg_full else sim$edges$sg_full
  } else {
    edge_mat <- if (which == "hg") sim$edges$hg else sim$edges$sg
  }
  
  # safety
  edge_df <- as.data.frame(edge_mat, stringsAsFactors = FALSE)
  colnames(edge_df) <- c("from", "to", "time")
  edge_df$time <- as.numeric(edge_df$time)
  
  # ---- alive network (optional) ----
  alive_df <- edge_df
  if (keep_alive_only) {
    # alive_network_iterative expects (network, list_of_cells)
    alive_mat <- alive_network_iterative(edge_mat, hist_list)
    colnames(alive_mat) <- c("from", "to", "time")
    alive_df <- as.data.frame(alive_mat, stringsAsFactors = FALSE)
    alive_df$time <- as.numeric(alive_df$time)
  }
  
  # ---- build phylo ----
  phy <- edges_to_phylo_from_table(alive_df)
  
  # optional: build "all edge length = 1" tree, like your phy1
  phy1 <- NULL
  if (set_all_edge_time_to_one) {
    alive_df_ones <- alive_df
    alive_df_ones$time <- 1
    phy1 <- edges_to_phylo_from_table(alive_df_ones)
  }
  
  # ---- rename tip labels: map tip (status string) -> C#
  # In your code: status_strings derived from list1 last column and collapse with "|"
  if (rename_cells) {
    status_strings <- sapply(hist_list, function(status.tmp) {
      paste(status.tmp[1:(gRNA.num + 3), ncol(status.tmp)], collapse = "|")
    })
    # map: status_string -> cell_id (C#)
    cell_map <- setNames(names(hist_list), status_strings)
    
    idx <- match(phy$tip.label, names(cell_map))
    phy$tip.label <- as.character(cell_map[idx])
    
    if (!is.null(phy1)) {
      idx <- match(phy1$tip.label, names(cell_map))
      phy1$tip.label <- as.character(cell_map[idx])
    }
  }
  
  plot_which <- match.arg(plot_which)
  
  if (plot) {
    if (plot_which %in% c("phy", "both")) {
      plot_time_scaled(phy)
      title("Time-scaled tree (phy)")
    }
    
    if (!is.null(phy1) && plot_which %in% c("phy1", "both")) {
      plot_time_scaled(phy1)
      title("Unit-length tree (phy1)")
    }
  }
  
  
  # ---- quick diagnostics you used ----
  diag <- list(
    n_cell_division_hist = table(unlist(lapply(hist_list, ncol))),
    n_tips = length(phy$tip.label),
    n_edges_alive = nrow(alive_df)
  )
  
  list(
    phy = phy,
    phy1 = phy1,
    alive.network = alive_df,
    history = hist_list,
    diag = diag
  )
}



#' Prune simulation edges to terminal alive cells
#'
#' Iteratively removes edges that end in leaves not matching terminal alive cell
#' states.
#'
#' @param network Matrix or data frame with at least `from` and `to` columns.
#' @param list List of terminal cell history matrices.
#'
#' @return The pruned network with pruning diagnostics stored as attributes.
#'
#' @noRd
alive_network_iterative <- function(network, list) {
  # Accept matrix or data.frame input.
  if (is.null(network) || nrow(network) == 0) return(network)
  if (ncol(network) < 2) stop("`network` must have at least two columns: from, to")
  
  gRNA.num = nrow(list[[1]]) -3
  status_strings <- sapply(list, function(x) {
    paste(x[1:(gRNA.num+3), ncol(x)], collapse = " ")
  })
  
  iter <- 0L
  removed_edges <- 0L
  
  repeat {
    iter <- iter + 1L
    froms <- network[, 1]
    tos   <- network[, 2]
    
    # Current leaves appear only in `to`, not in `from`.
    leaves <- setdiff(tos, froms)
    if (length(leaves) == 0) break
    
    # Leaves not matching any terminal alive status string.
    bad_leaves <- setdiff(leaves, status_strings)
    if (length(bad_leaves) == 0) {
      break
    }
    
    # Remove edges pointing to non-terminal leaves.
    keep_mask <- !(tos %in% bad_leaves)
    removed_edges <- removed_edges + sum(!keep_mask)
    network <- network[keep_mask, , drop = FALSE]
    
    if (nrow(network) == 0) break
  }
  
  attr(network, "prune_iterations") <- iter - 1L
  attr(network, "removed_edges")    <- removed_edges
  network
}

#' Convert an edge table to a phylo object
#'
#' Builds a rooted `phylo` object from a simulation edge table whose node labels
#' include barcode states and trailing numeric metadata.
#'
#' @param network Data frame with columns `from`, `to`, and optionally `time`.
#' @param trailing_numeric Number of numeric metadata fields at the end of each
#'   node label.
#' @param time_pos Which trailing numeric field stores absolute node time.
#' @param use_edge_time Logical. If `TRUE`, use `network$time` as edge lengths;
#'   otherwise use differences in parsed node times.
#'
#' @return A `phylo` object with node times stored in the `node_time` attribute.
#'
#' @noRd
edges_to_phylo_from_table <- function(network,
                                      trailing_numeric = 3,
                                      time_pos = 1,
                                      use_edge_time = TRUE) {
  stopifnot(all(c("from","to") %in% names(network)))
  parent_raw <- as.character(network$from)
  child_raw  <- as.character(network$to)
  
  P <- lapply(parent_raw, parse_node_string, trailing_numeric = trailing_numeric, time_pos = time_pos)
  C <- lapply(child_raw,  parse_node_string, trailing_numeric = trailing_numeric, time_pos = time_pos)
  
  # Collect absolute node times (key -> time).
  node_time <- new.env(parent = emptyenv())
  add_node <- function(node) {
    if (!exists(node$key, envir = node_time, inherits = FALSE)) {
      assign(node$key, node$time, envir = node_time)
    } else {
      old <- get(node$key, envir = node_time, inherits = FALSE)
      if (is.finite(node$time) && abs(old - node$time) > 1e-9) {
        warning(
          "Node ", node$key, " has inconsistent times; using first value ",
          old, " instead of ", node$time, "."
        )
      }
    }
  }
  for (i in seq_along(P)) { add_node(P[[i]]); add_node(C[[i]]) }
  
  # Deduplicate edges.
  df <- unique(data.frame(
    parent = vapply(P, `[[`, "", "key"),
    child  = vapply(C, `[[`, "", "key"),
    stringsAsFactors = FALSE
  ))
  
  # Branch lengths.
  if (use_edge_time) {
    if (!"time" %in% names(network)) stop("`network` is missing a `time` column.")
    edge_lengths <- as.numeric(network$time)
    tmp <- data.frame(parent = vapply(P, `[[`, "", "key"),
                      child  = vapply(C, `[[`, "", "key"),
                      elen   = as.numeric(network$time),
                      stringsAsFactors = FALSE)
    tmp <- aggregate(elen ~ parent + child, data = tmp, FUN = function(x) x[1])
    df <- merge(df, tmp, by = c("parent","child"), all.x = TRUE, sort = FALSE)
    edge_lengths <- df$elen
  } else {
    # Fallback: child time minus parent time.
    get_time <- function(k) get(k, envir = node_time, inherits = FALSE)
    edge_lengths <- mapply(function(pa, ch) {
      max(0, get_time(ch) - get_time(pa))
    }, df$parent, df$child)
  }
  
  if (any(!is.finite(edge_lengths) | edge_lengths < -1e-9)) {
    stop("Invalid branch lengths detected (NA or negative).")
  }
  edge_lengths[edge_lengths < 0] <- 0
  
  all_nodes <- unique(c(df$parent, df$child))
  
  # Root nodes have indegree 0; add a super-root if there are multiple roots.
  indeg <- setNames(integer(length(all_nodes)), all_nodes)
  for (ch in df$child) indeg[ch] <- indeg[ch] + 1
  roots <- names(indeg[indeg == 0])
  
  if (length(roots) > 1) {
    tmin <- min(sapply(all_nodes, function(k) get(k, envir = node_time, inherits = FALSE)))
    super_root <- sprintf("SUPER_ROOT@%.9f", tmin)
    assign(super_root, tmin, envir = node_time)
    df <- rbind(data.frame(parent = super_root, child = roots, elen = 0, stringsAsFactors = FALSE),
                df)
    all_nodes <- unique(c(super_root, all_nodes))
  } else if (length(roots) == 0) {
    stop("No root found (the network may contain a cycle).")
  }
  
  # Leaves have outdegree 0.
  outdeg <- setNames(integer(length(all_nodes)), all_nodes)
  for (pa in df$parent) outdeg[pa] <- outdeg[pa] + 1
  leaves <- names(outdeg[outdeg == 0])
  
  tip.label <- leaves
  
  # Map nodes to phylo indices: tips first, then internal nodes by time.
  Ntip <- length(leaves)
  tip_index <- setNames(seq_len(Ntip), leaves)
  internal_nodes <- setdiff(all_nodes, leaves)
  get_time <- function(k) get(k, envir = node_time, inherits = FALSE)
  internal_nodes <- internal_nodes[order(sapply(internal_nodes, get_time), decreasing = FALSE)]
  int_index <- setNames(Ntip + seq_along(internal_nodes), internal_nodes)
  node_index <- c(tip_index, int_index)
  
  edge <- cbind(parent = node_index[df$parent], child = node_index[df$child])
  ord <- order(edge[,1], edge[,2])
  phy <- list(
    edge = edge[ord, , drop = FALSE],
    edge.length = df$elen[ord],
    tip.label = tip.label,
    Nnode = length(internal_nodes)
  )
  class(phy) <- "phylo"
  phy <- reorder.phylo(phy, "postorder")
  
  node_time_vec <- setNames(sapply(c(leaves, internal_nodes), get_time), c(leaves, internal_nodes))
  attr(phy, "node_time") <- node_time_vec
  
  phy
}
