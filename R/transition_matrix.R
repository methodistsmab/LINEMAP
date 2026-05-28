#' Row-normalize a matrix
#'
#' Internal helper that divides each row by its row sum. Rows with total zero are
#' left as all zeros.
#'
#' @param M Numeric matrix.
#'
#' @return Row-normalized matrix.
#'
#' @noRd
.row_normalize <- function(M) {
  rs <- rowSums(M)
  out <- M
  nonzero <- rs != 0
  out[nonzero, ] <- out[nonzero, , drop = FALSE] / rs[nonzero]
  out
}

#' Estimate a transition matrix from observed barcode sequences
#'
#' Estimates a simple sgRNA-like transition matrix from observed barcode states.
#' The initial state can transition to other non-deletion states. Biological
#' deletion states can be modeled as absorbing states. Technical missing values
#' are excluded from endpoint frequency estimation by default, because missing
#' observations are handled later by marginalization in
#' `build_pair_loglik_tables()`.
#'
#' This function is useful when users provide only an observed cell-by-barcode
#' sequence matrix and do not already have a transition matrix.
#'
#' @param sequence Matrix or data frame of observed barcode states. Rows are
#'   cells and columns are barcode/gRNA positions.
#' @param division Numeric scalar. Assumed number of divisions used to convert
#'   observed endpoint frequencies into per-division transition probabilities.
#' @param initial_state Character or numeric scalar giving the unedited/root
#'   barcode state.
#' @param true_states Optional vector of known non-missing states. If `NULL`,
#'   states are inferred from `sequence`.
#' @param deletion_states Optional vector of biological deletion states.
#' @param missing_values Optional vector of values used in `sequence` for
#'   technical missing observations, for example `""`, `"-"`, or `"NA"`. These
#'   values are excluded from transition-matrix estimation.
#' @param missing_symbol Deprecated alias for `missing_values`, kept for
#'   compatibility with older scripts.
#' @param include_missing_as_state Logical. If `TRUE`, missing values are modeled
#'   as absorbing states. The recommended default is `FALSE` when using
#'   missing-aware distance dictionaries.
#'
#' @return A square transition matrix whose row and column names are barcode
#'   state labels.
#'
#' @export
estimate_transition_matrix <- function(sequence,
                                       division,
                                       initial_state = "0",
                                       true_states = NULL,
                                       deletion_states = NULL,
                                       missing_values = c("", "-", "MISSING"),
                                       missing_symbol = NULL,
                                       include_missing_as_state = FALSE) {
  if (is.data.frame(sequence)) {
    sequence <- as.matrix(sequence)
  }
  if (!is.matrix(sequence)) {
    stop("`sequence` must be a matrix or data frame.")
  }
  if (!is.numeric(division) || length(division) != 1L || is.na(division) || division <= 0) {
    stop("`division` must be a positive numeric scalar.")
  }

  initial_state <- as.character(initial_state)
  deletion_states <- as.character(deletion_states)
  if (!is.null(missing_symbol)) {
    missing_values <- missing_symbol
  }
  missing_values <- as.character(missing_values)
  missing_state <- if (length(missing_values) == 0L || !isTRUE(include_missing_as_state)) {
    character(0)
  } else {
    missing_values
  }

  seq_chr <- matrix(as.character(sequence), nrow = nrow(sequence), dimnames = dimnames(sequence))
  seq_vec <- as.vector(seq_chr)
  seq_vec <- seq_vec[!is.na(seq_vec)]
  if (!isTRUE(include_missing_as_state) && length(missing_values) > 0L) {
    seq_vec <- seq_vec[!seq_vec %in% missing_values]
  }

  excluded_states <- unique(c(deletion_states, missing_state))
  observed_non_special <- seq_vec[!seq_vec %in% excluded_states]

  if (length(observed_non_special) == 0L && is.null(true_states)) {
    stop("No observed non-missing and non-deletion states were found in `sequence`.")
  }

  if (is.null(true_states)) {
    state_pool <- unique(c(initial_state, observed_non_special, deletion_states, missing_state))
  } else {
    state_pool <- unique(c(initial_state, as.character(true_states), deletion_states, missing_state))
  }

  state_pool <- state_pool[!is.na(state_pool)]
  non_initial <- setdiff(state_pool, initial_state)
  special_states <- unique(c(deletion_states, missing_state))
  middle_states <- sort(setdiff(non_initial, special_states))
  states <- unique(c(initial_state, middle_states, special_states))

  counts <- table(factor(seq_vec, levels = states))
  node <- data.frame(
    mutationID = names(counts),
    n = as.numeric(counts),
    stringsAsFactors = FALSE
  )

  node <- node[node$n > 0 | node$mutationID == initial_state, , drop = FALSE]
  if (nrow(node) == 0L) {
    stop("No states remain after filtering.")
  }
  if (!initial_state %in% node$mutationID) {
    node <- rbind(
      data.frame(mutationID = initial_state, n = 1, stringsAsFactors = FALSE),
      node
    )
  }
  if (node$n[node$mutationID == initial_state] == 0) {
    node$n[node$mutationID == initial_state] <- 1
  }

  states <- node$mutationID
  special_present <- intersect(states, special_states)
  non_special <- setdiff(states, special_present)

  P <- diag(length(states))
  rownames(P) <- colnames(P) <- states

  denom_non_special <- sum(node$n[node$mutationID %in% non_special])
  n_initial <- node$n[node$mutationID == initial_state]
  if (denom_non_special <= 0) {
    stop("Non-deletion/non-missing states have zero total count.")
  }

  p_initial_initial_target <- n_initial / denom_non_special
  P[initial_state, ] <- 0
  P[initial_state, initial_state] <- p_initial_initial_target^(1 / division)

  other_non_special <- setdiff(non_special, initial_state)
  if (length(other_non_special) > 0L) {
    other_counts <- node$n[match(other_non_special, node$mutationID)]
    P[initial_state, other_non_special] <-
      other_counts / sum(other_counts) * (1 - P[initial_state, initial_state])
  }

  if (length(special_present) > 0L) {
    special_count <- sum(node$n[node$mutationID %in% special_present])
    total_count <- sum(node$n)
    p_special_per_division <- 1 - (1 - special_count / total_count)^(1 / division)

    special_weights <- node$n[match(special_present, node$mutationID)]
    special_weights <- special_weights / sum(special_weights)

    non_special_rows <- which(rownames(P) %in% non_special)
    special_cols <- match(special_present, colnames(P))

    for (row_idx in non_special_rows) {
      P[row_idx, non_special_rows] <- P[row_idx, non_special_rows] * (1 - p_special_per_division)
      P[row_idx, special_cols] <- p_special_per_division * special_weights
    }

    for (state in special_present) {
      state_idx <- match(state, rownames(P))
      P[state_idx, ] <- 0
      P[state_idx, state_idx] <- 1
    }
  }

  .row_normalize(P)
}

#' Estimate transition matrices for barcode-position groups
#'
#' Estimates transition matrices from a cell-by-barcode sequence matrix. By
#' default, one transition matrix is estimated per column. If `groups` is
#' provided, columns with the same group label are pooled to estimate one shared
#' transition matrix, and the returned list is expanded back to one matrix per
#' column.
#'
#' @param sequence Matrix or data frame of observed barcode states.
#' @param division Numeric scalar. Assumed number of divisions.
#' @param groups Optional vector of group labels with length equal to
#'   `ncol(sequence)`. Columns with the same label share one transition matrix.
#'   If `NULL`, each column is estimated separately.
#' @param return_by_position Logical. If `TRUE`, return a list with one matrix per
#'   sequence column. If `FALSE`, return one matrix per unique group.
#' @param ... Additional arguments passed to `estimate_transition_matrix()`.
#'
#' @return A list of transition matrices.
#'
#' @export
estimate_transition_matrices <- function(sequence,
                                         division,
                                         groups = NULL,
                                         return_by_position = TRUE,
                                         ...) {
  if (is.data.frame(sequence)) {
    sequence <- as.matrix(sequence)
  }
  if (!is.matrix(sequence)) {
    stop("`sequence` must be a matrix or data frame.")
  }

  if (is.null(groups)) {
    groups <- seq_len(ncol(sequence))
  }
  if (length(groups) != ncol(sequence)) {
    stop("`groups` must have length equal to `ncol(sequence)`.")
  }
  groups <- as.character(groups)
  group_levels <- unique(groups)

  group_mats <- lapply(group_levels, function(g) {
    cols <- which(groups == g)
    estimate_transition_matrix(
      sequence = sequence[, cols, drop = FALSE],
      division = division,
      ...
    )
  })
  names(group_mats) <- group_levels

  if (!isTRUE(return_by_position)) {
    return(group_mats)
  }

  out <- lapply(seq_len(ncol(sequence)), function(k) group_mats[[groups[k]]])
  names(out) <- if (!is.null(colnames(sequence))) colnames(sequence) else paste0("position", seq_len(ncol(sequence)))
  out
}

#' Legacy alias for `estimate_transition_matrix()`
#'
#' This alias is kept for compatibility with older analysis scripts.
#'
#' @param division Numeric scalar. Assumed number of divisions.
#' @param sequence Matrix or data frame of observed barcode states.
#' @param initial_state Character or numeric scalar giving the unedited/root
#'   barcode state.
#' @param true_states Optional vector of known non-missing states.
#' @param deletion_states Optional vector of biological deletion states.
#' @param missing_symbol Optional value used for technical missing observations.
#'
#' @return A square transition matrix.
#'
#' @export
calculate_transition_matrix <- function(division,
                                        sequence,
                                        initial_state = "0",
                                        true_states = NULL,
                                        deletion_states = NULL,
                                        missing_symbol = "") {
  estimate_transition_matrix(
    sequence = sequence,
    division = division,
    initial_state = initial_state,
    true_states = true_states,
    deletion_states = deletion_states,
    missing_values = missing_symbol,
    include_missing_as_state = FALSE
  )
}
