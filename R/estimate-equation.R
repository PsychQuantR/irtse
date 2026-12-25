# The number of abilities whose estimating equation is evaluated together:
# max(1, floor(1e6 / J)). A block of n abilities makes temporary matrices
# of n rows and at most 2J + 2 columns (the residual's terms in score_terms()
# have 2J, the scaled terms of the equation J + 2), so their size does not
# depend on the number of abilities.
equation_block <- function(J) max(1L, as.integer(floor(1e6 / J)))

# The row numbers 1 to n in blocks of at most equation_block(J) rows.
row_blocks <- function(n, J) {
  size <- equation_block(J)
  starts <- if (n == 0L) 1L else seq.int(1L, n, by = size)
  lapply(starts, function(start) {
    seq_len(n)[seq.int(start, length.out = min(size, n - start + 1L))]
  })
}

# The estimating equation at each ability `theta` with its total `T` (recycled
# to the length of `theta`). Every row is computed from that row alone, so the
# rows are evaluated in blocks of equation_block() rows, which bounds the size of
# the temporary matrices by the block, not by the number of abilities. The checks
# of the largest log weight, of the value and of the derivative run on all rows
# after the last block, in the order of an evaluation of all rows at once. The
# check of the logits runs in each block; its message does not depend on the
# row, and an evaluation at once runs it first. So the blocks change neither a
# returned double nor the error a call stops with.
estimate_equation <- function(theta, a, b, estimator, T = 0) {
  T <- rep_len(T, length(theta))
  parts <- lapply(row_blocks(length(theta), length(a)), function(rows) {
    equation_rows(theta[rows], a, b, estimator, T[rows])
  })
  part <- function(name) unlist(lapply(parts, `[[`, name), use.names = FALSE)
  if (any(!is.finite(part("largest")))) representation_error("estimating equation")
  value <- part("value")
  scale <- part("scale")
  list(value = finite_value(sign(value) * exp(log(abs(value)) + scale),
                            "estimating equation"),
       derivative = finite_value(-exp(part("log_information")) +
                                   part("correction_derivative"),
                                 "estimating derivative"),
       scaled_value = value, scaled_derivative = part("scaled_derivative"),
       log_scale = scale)
}

# The derivative of the estimating equation, which does not depend on the total:
# the element `derivative` of estimate_equation() at every ability.
estimate_derivative <- function(theta, a, b, estimator) {
  parts <- lapply(row_blocks(length(theta), length(a)), function(rows) {
    items <- item_rows(theta[rows], a, b, estimator)
    if (any(!is.finite(items$largest))) representation_error("estimating equation")
    -exp(items$log_information) + items$correction_derivative
  })
  finite_value(unlist(parts, use.names = FALSE), "estimating derivative")
}

# The quantities of the estimating equation for one block of rows, before the
# checks of estimate_equation(). A row whose largest log weight is not finite
# gives values that are not finite here; the caller stops on it.
equation_rows <- function(theta, a, b, estimator, T) {
  items <- item_rows(theta, a, b, estimator)
  terms <- score_terms(items, a)
  residual <- compensated_rows(terms$bounded, T)
  logs <- cbind(log(abs(residual)), terms$logs, log(abs(items$correction)))
  scale <- row_max(logs)
  scale[scale == -Inf] <- 0 # An exactly zero function needs no rescaling.
  signs <- cbind(sign(residual), terms$signs, sign(items$correction))
  value <- compensated_rows(signs * exp(logs - scale))
  slope <- items$correction_derivative
  scaled_derivative <- -exp(items$log_information - scale) +
    sign(slope) * exp(log(abs(slope)) - scale)
  list(largest = items$largest, log_information = items$log_information,
       value = value, scale = scale, scaled_derivative = scaled_derivative,
       correction_derivative = slope)
}

# What the rows need from the items and what does not depend on the total T: the
# logits, the log probability of the less likely response of every item (`tail`),
# the log information and, for the WLE, the correction and its derivative.
item_rows <- function(theta, a, b, estimator) {
  n <- length(theta)
  eta <- (matrix(theta, n, length(b)) - rep(b, each = n)) * rep(a, each = n)
  distance <- abs(checked_logits(eta))
  tail <- stats::plogis(-distance, log.p = TRUE)
  body <- stats::plogis(distance, log.p = TRUE)
  log_weights <- tail + body + rep(2 * log(a), each = n)
  largest <- row_max(log_weights)
  weights <- exp(log_weights - largest)
  total <- rowSums(weights)
  correction <- correction_derivative <- numeric(n)
  if (estimator == "WLE") {
    third <- rowSums(weights * (-tanh(eta / 2)) * rep(a, each = n)) / total
    u <- exp(tail) * exp(body)
    fourth <- rowSums(weights * (1 - 6 * u) * rep(a^2, each = n)) / total
    correction <- third / 2
    correction_derivative <- (fourth - third^2) / 2
  }
  list(eta = eta, tail = tail, largest = largest,
       log_information = largest + log(total), correction = correction,
       correction_derivative = correction_derivative)
}

# The terms whose sum with the total T and the correction is the estimating
# function. An item with a logit in (-1, 1) enters as -a / 2 and the deviation of
# a P from it; any other item enters as -a (positive logit) or 0 and the tail
# term a Q or -a P, given by its logarithm and sign. `bounded` holds the terms
# other than the tail terms, without the columns that are 0 in every row.
score_terms <- function(items, a) {
  eta <- items$eta
  n <- nrow(eta)
  positive <- eta > 0
  is_central <- abs(eta) < 1
  central <- which(is_central)
  halves <- rep(a / 2, each = n)[central]
  constant <- -(positive * rep(a, each = n))
  constant[central] <- -halves
  deviation <- matrix(0, n, ncol(eta))
  # Keep the deviation from 1/2 separately even when probabilities round to it.
  deviation[central] <- -halves * tanh(eta[central] / 2)
  logs <- items$tail + rep(log(a), each = n)
  logs[central] <- -Inf
  in_constant <- colSums(positive | is_central) > 0
  in_deviation <- colSums(is_central) > 0
  list(bounded = cbind(constant[, in_constant, drop = FALSE],
                       deviation[, in_deviation, drop = FALSE]),
       logs = logs, signs = 2 * positive - 1)
}

# The largest element of every row.
row_max <- function(x) {
  n <- nrow(x)
  x[seq_len(n) + (max.col(x, "first") - 1) * n]
}

# Sum every row from left to right and add the rounding errors of its additions
# (Neumaier). The error of one addition is formed without comparing the operands
# (Knuth); it is exact whenever the sum does not overflow.
compensated_rows <- function(terms, initial = 0) {
  total <- rep_len(initial, nrow(terms))
  compensation <- numeric(nrow(terms))
  for (j in seq_len(ncol(terms))) {
    term <- terms[, j]
    next_total <- total + term
    added <- next_total - total
    compensation <- compensation + ((total - (next_total - added)) + (term - added))
    total <- next_total
  }
  total + compensation
}
