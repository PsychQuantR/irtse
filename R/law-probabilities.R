lattice_probabilities <- function(weights, log_p, log_q) {
  mass <- 0
  for (j in seq_along(weights)) {
    n <- length(mass)
    w <- weights[[j]]
    wrong <- mass + log_q[[j]]
    right <- mass + log_p[[j]]
    if (w >= n) {
      mass <- c(wrong, rep(-Inf, w - n), right)
      next
    }
    # Only the totals from w to n - 1 are reached in both ways.
    mass <- c(wrong[seq_len(w)],
              log_add(wrong[seq.int(w + 1, n)], right[seq_len(n - w)]),
              right[seq.int(n - w + 1, n)])
  }
  mass
}

# lattice_probabilities() at the attainable totals `points`, carrying only the
# totals attained so far. The same additions in the same order give the same
# doubles; the time depends on the number of atoms, not on the lattice width.
sparse_lattice_probabilities <- function(weights, log_p, log_q, points) {
  totals <- mass <- 0
  for (j in seq_along(weights)) {
    moved <- totals + weights[[j]]
    right <- mass + log_p[[j]]
    mass <- mass + log_q[[j]]
    place <- match(moved, totals)
    both <- which(!is.na(place))
    mass[place[both]] <- log_add(mass[place[both]], right[both])
    new <- is.na(place)
    totals <- c(totals, moved[new])
    mass <- c(mass, right[new])
  }
  mass[match(points, totals)]
}

pattern_probabilities <- function(patterns, log_p, log_q) {
  mass <- numeric(nrow(patterns))
  for (j in seq_along(log_p)) {
    mass <- mass + c(log_q[[j]], log_p[[j]])[patterns[, j] + 1L]
  }
  mass
}

atom_log_probabilities <- function(plan, eta) {
  probabilities <- log_probabilities(eta)
  mass <- if (plan$type == "lattice") {
    if (4 * length(plan$keep) < sum(plan$weights)) {
      sparse_lattice_probabilities(plan$weights, probabilities$p, probabilities$q,
                                   plan$keep - 1L)
    } else {
      lattice_probabilities(plan$weights, probabilities$p, probabilities$q)[plan$keep]
    }
  } else {
    pattern_probabilities(plan$patterns, probabilities$p, probabilities$q)
  }
  total <- log_sum(mass)
  if (!is.finite(total)) representation_error("law of T at this theta")
  mass - total
}

atom_probabilities <- function(plan, b, theta) {
  exp(atom_log_probabilities(plan, plan$a * (theta - b)))
}

law_sd <- function(plan, estimates, eta) {
  weighted_sd(atom_log_probabilities(plan, eta), estimates)
}

weighted_sd <- function(logs, estimates) {
  # Centre relative to the modal estimate, preserving translation invariance
  # when all estimates are far from zero.
  offsets <- estimates - estimates[[which.max(logs)]]
  centre <- sum(exp(logs) * offsets)
  distances <- abs(offsets - centre)
  if (all(distances == 0)) return(0)
  variance <- log_sum(logs + 2 * log(distances))
  exp_value(variance / 2, what = "bootstrap SE")
}
