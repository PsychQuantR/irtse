enumeration_error <- function(reason) {
  stop(paste0("exact enumeration is not available for this design: ", reason,
              "; the package does not approximate."), call. = FALSE)
}

check_atom_count <- function(n, limit, caller) {
  if (!is.finite(n) || n > limit) {
    enumeration_error(paste0(
      "the law of T has ", format(n, scientific = FALSE, big.mark = ""),
      " atoms, above the ", caller, " limit of ",
      format(limit, scientific = FALSE, big.mark = "")
    ))
  }
  invisible(NULL)
}

# Positive integer lattice weights give at least J + 1 attainable totals (the
# partial sums 0 < w1 < w1 + w2 < ... are distinct), and at least J - 1 without
# the two extreme totals, which the MLE leaves out. A design whose bound is
# already above the limit is refused before the attainable totals are
# enumerated; the message gives the bound, not the count.
check_atom_bound <- function(J, truncated, limit, caller) {
  bound <- J + 1 - 2 * truncated
  if (bound > limit) {
    enumeration_error(paste0(
      "the law of T has at least ", format(bound, scientific = FALSE, big.mark = ""),
      " atoms, above the ", caller, " limit of ",
      format(limit, scientific = FALSE, big.mark = "")
    ))
  }
  invisible(NULL)
}

lattice_weights <- function(a) {
  ratios <- a / min(a)
  for (m in seq_len(1000L)) {
    scaled <- m * ratios
    if (all(is.finite(scaled)) &&
        all(abs(scaled - round(scaled)) <= 8 * .Machine$double.eps * scaled)) {
      return(list(weights = round(scaled), step = min(a) / m))
    }
  }
  NULL
}

# The attainable totals: the sums of subsets of the weights. The m items of one
# weight w add a multiple 0 to m of it; the multiples 1, 2, 4, ... of w with a
# last one that completes m reach the same totals in about log2(m) steps.
reachable_points <- function(weights) {
  steps <- unlist(lapply(unique(weights), function(w) {
    m <- sum(weights == w)
    parts <- 2^seq.int(0, length.out = floor(log2(m)))
    w * c(parts, m - sum(parts))
  }))
  reachable <- TRUE
  for (w in steps) {
    old <- seq_along(reachable)
    next_reachable <- rep(FALSE, length(reachable) + w)
    next_reachable[old] <- reachable
    next_reachable[old + w] <- next_reachable[old + w] | reachable
    reachable <- next_reachable
  }
  which(reachable) - 1L
}

atom_plan <- function(a, estimator, limit, caller) {
  truncated <- estimator == "MLE"
  lattice <- lattice_weights(a)
  if (is.null(lattice)) return(pattern_plan(a, truncated, limit, caller))
  width <- sum(lattice$weights)
  if (!is.finite(width) || width > 1e6) {
    # A short test on a wide lattice: the patterns of the identified design.
    if (2^length(a) - 2 * truncated <= limit) {
      return(pattern_plan(a, truncated, limit, caller, lattice))
    }
    enumeration_error(paste0(
      "the lattice width is ",
      format(width, scientific = FALSE, big.mark = ""),
      ", above the limit 1e6 (largest lattice weight ",
      format(max(lattice$weights), scientific = FALSE, big.mark = ""),
      "), and the response patterns are more than the ", caller, " limit of ",
      format(limit, scientific = FALSE, big.mark = "")
    ))
  }
  check_atom_bound(length(lattice$weights), truncated, limit, caller)
  points <- reachable_points(lattice$weights)
  if (truncated) points <- points[points > 0 & points < width]
  check_atom_count(length(points), limit, caller)
  list(type = "lattice", T = points * lattice$step, keep = points + 1L,
       a = lattice$weights * lattice$step,
       weights = lattice$weights, truncated = truncated)
}

# One atom for every response pattern. With a `lattice`, the totals are its
# integer totals times its step, so that patterns with equal totals of the
# identified design have the same double as total and the same estimate.
pattern_plan <- function(a, truncated, limit, caller, lattice = NULL) {
  count <- 2^length(a)
  check_atom_count(count - 2 * truncated, limit, caller)
  ids <- if (truncated) seq_len(count - 2L) else 0:(count - 1L)
  patterns <- vapply(seq_along(a), function(j) {
    (ids %/% 2^(j - 1L)) %% 2 == 1
  }, logical(length(ids)))
  T <- if (is.null(lattice)) as.vector(patterns %*% a) else {
    as.vector(patterns %*% lattice$weights) * lattice$step
  }
  list(type = "patterns", T = T,
       a = if (is.null(lattice)) a else lattice$weights * lattice$step,
       patterns = patterns, truncated = truncated)
}
