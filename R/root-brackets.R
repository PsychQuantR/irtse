root_error <- function(T, estimator, detail) {
  stop(sprintf("%s root for T = %.17g: %s.", estimator, T, detail), call. = FALSE)
}

root_brackets <- function(T, a, b, estimator, interval) {
  if (estimator == "MLE") {
    low <- rep(interval[[1L]], length(T))
    high <- rep(interval[[2L]], length(T))
    fl <- estimate_equation(low, a, b, estimator, T)$scaled_value
    fh <- estimate_equation(high, a, b, estimator, T)$scaled_value
    bad <- which(fl < 0 | fh > 0)
    if (length(bad)) root_error(T[bad[[1L]]], estimator, "no sign change")
    return(list(low = low, high = high))
  }
  grid <- wle_grid(a, b, interval)
  parts <- grid_parts(grid, a, b)
  derivatives <- parts$derivative
  extrema <- which(sign(derivatives[-length(grid)]) * sign(derivatives[-1L]) < 0)
  roots <- derivative_extrema(grid, derivatives, a, b)
  if (length(extrema)) {
    roots <- c(roots, refine_roots(rep(0, length(extrema)), grid[extrema],
                          grid[extrema + 1L], a, b, estimator, derivative = TRUE))
  }
  added <- setdiff(roots, grid)
  if (length(added)) {
    added_parts <- grid_parts(added, a, b)
    order <- order(c(grid, added))
    grid <- c(grid, added)[order]
    parts <- list(value = c(parts$value, added_parts$value)[order],
                  size = c(parts$size, added_parts$size)[order])
  }
  brackets <- vapply(T, function(total) {
    signs <- grid_signs(total, grid, parts, a, b)
    hits <- which(signs == 0)
    changes <- which(signs[-length(signs)] * signs[-1L] < 0)
    if (length(hits) + length(changes) != 1L) {
      root_error(total, estimator, "zero or multiple roots on the grid and its extrema")
    }
    if (length(hits)) return(rep(grid[hits], 2L))
    grid[c(changes, changes + 1L)]
  }, numeric(2))
  list(low = brackets[1L, ], high = brackets[2L, ])
}

wle_grid <- function(a, b, interval) {
  size <- max(2001L, 40 * length(a) + 1)
  grid <- seq(interval[[1L]], interval[[2L]], length.out = size)
  # Local grids resolve sharp transitions of highly discriminating items.
  span <- 4 * (log(max(a)) - log(min(a))) + log(4 * length(a)) + 1
  need_local <- which(a * (diff(interval) / (size - 1)) > span / 1000)
  designs <- unique(data.frame(a = a[need_local], b = b[need_local]))
  local <- lapply(seq_len(nrow(designs)), function(i) {
    designs$b[[i]] + seq(-span, span, length.out = 2001L) / designs$a[[i]]
  })
  points <- c(grid, unlist(local, use.names = FALSE))
  sort(unique(points[points >= interval[[1L]] & points <= interval[[2L]]]))
}

# What the grid needs of the WLE estimating function and does not depend on the
# total T, from one evaluation of every point in blocks of rows: the function
# without its total (`value`), the sum of the absolute terms of `value` (`size`)
# and the derivative.
grid_parts <- function(grid, a, b) {
  blocks <- lapply(row_blocks(length(grid), length(a)), function(rows) {
    items <- item_rows(grid[rows], a, b, "WLE")
    if (any(!is.finite(items$largest))) representation_error("estimating equation")
    terms <- score_terms(items, a)
    tails <- exp(terms$logs)
    list(value = rowSums(terms$bounded) + rowSums(terms$signs * tails) +
           items$correction,
         size = rowSums(abs(terms$bounded)) + rowSums(tails) + abs(items$correction),
         derivative = -exp(items$log_information) + items$correction_derivative)
  })
  part <- function(name) unlist(lapply(blocks, `[[`, name), use.names = FALSE)
  list(value = part("value"), size = part("size"),
       derivative = finite_value(part("derivative"), "estimating derivative"))
}

# The sign of the scaled value of estimate_equation() at every point of the grid
# for one total. That value and `total + value` round the same terms: the terms
# of one ability differ by the rounding of a logarithm and an exponential, and the
# two sums by the rounding of at most 3J + 2 additions. In the supported range,
# with fewer than 1e5 items, both differences stay below 1e-10 of the sum of
# the absolute terms. So the two have the same sign, and neither is 0, wherever
# `total + value` exceeds 1e-9 of that sum. The other points are evaluated with
# estimate_equation() itself.
grid_signs <- function(total, grid, parts, a, b) {
  value <- total + parts$value
  close <- which(!(abs(value) > 1e-9 * (abs(total) + parts$size)))
  if (length(close)) {
    value[close] <- estimate_equation(grid[close], a, b, "WLE", total)$scaled_value
  }
  sign(value)
}

sampled_extrema <- function(values) {
  middle <- seq.int(2L, length(values) - 1L)
  left <- values[middle - 1L]
  right <- values[middle + 1L]
  here <- values[middle]
  maxima <- here >= left & here >= right & (here > left | here > right)
  minima <- here <= left & here <= right & (here < left | here < right)
  list(indices = middle[maxima | minima], maximum = maxima[maxima | minima])
}

derivative_extrema <- function(grid, derivatives, a, b) {
  candidates <- sampled_extrema(derivatives)
  derivative <- function(t) estimate_derivative(t, a, b, "WLE")
  roots <- numeric()
  for (j in seq_along(candidates$indices)) {
    i <- candidates$indices[[j]]
    neighbours <- grid[c(i - 1L, i + 1L)]
    extreme <- stats::optimize(derivative, neighbours,
      maximum = candidates$maximum[[j]],
      tol = sqrt(.Machine$double.eps) * diff(neighbours))
    point <- extreme[[1L]]
    if (extreme$objective != 0 &&
        sign(extreme$objective) == sign(derivatives[[i]])) next
    opposite <- sign(extreme$objective) * sign(derivatives[c(i - 1L, i + 1L)]) < 0
    if (any(opposite)) {
      ends <- neighbours[opposite]
      roots <- c(roots, refine_roots(rep(0, length(ends)), pmin(point, ends),
        pmax(point, ends), a, b, "WLE", derivative = TRUE))
    }
    if (extreme$objective == 0) roots <- c(roots, point)
  }
  roots
}
