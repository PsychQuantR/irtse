# The root of every total in its bracket, by Newton steps kept inside the bracket
# and bisection, down to an exact zero or two adjacent doubles. A Newton step
# that leaves the middle eight tenths of the bracket is replaced by a bisection,
# which is so for most steps once Newton's method has converged to one end.
# certain_steps() follows those bisections without evaluating the equation; the
# abilities visited, and so the roots, are the ones of the loop without it.
refine_roots <- function(T, low, high, a, b, estimator, derivative = FALSE) {
  evaluate <- function(x, totals) {
    if (derivative) {
      return(list(value = estimate_derivative(x, a, b, estimator),
                  derivative = rep(0, length(x))))
    }
    eq <- estimate_equation(x, a, b, estimator, totals)
    list(value = eq$scaled_value, derivative = eq$scaled_derivative,
         slope = eq$derivative)
  }
  fl <- evaluate(low, T)$value
  fh <- evaluate(high, T)$value
  side <- sign(fl)
  roots <- low + (high - low) / 2
  roots[fl == 0] <- low[fl == 0]
  roots[fh == 0] <- high[fh == 0]
  model <- list(centre = numeric(length(T)), error = rep(Inf, length(T)),
                curvature = numeric(length(T)))
  active <- which(fl != 0 & fh != 0 & low != high)
  for (iteration in seq_len(2200L)) {
    if (!length(active)) return(roots)
    x <- roots[active]
    eq <- evaluate(x, T[active])
    f <- eq$value
    exact <- f == 0
    left <- sign(f) == side[active] & !exact
    right <- !left & !exact
    low[active[left]] <- x[left]
    fl[active[left]] <- f[left]
    high[active[right]] <- x[right]
    fh[active[right]] <- f[right]
    middle <- low[active] + (high[active] - low[active]) / 2
    adjacent <- middle == low[active] | middle == high[active]
    done <- exact | adjacent
    # certain_steps() leaves the value at an end that it moved as NA.
    for (i in active[adjacent & !exact]) {
      if (is.na(fl[[i]])) fl[[i]] <- evaluate(low[[i]], T[[i]])$value
      if (is.na(fh[[i]])) fh[[i]] <- evaluate(high[[i]], T[[i]])$value
    }
    best <- ifelse(abs(fl[active]) <= abs(fh[active]),
                   low[active], high[active])
    roots[active[done]] <- ifelse(exact[done], x[done], best[done])
    newton <- x - f / eq$derivative
    width <- high[active] - low[active]
    safe <- is.finite(newton) & newton > low[active] + width / 10 &
      newton < high[active] - width / 10
    next_x <- ifelse(safe, newton, middle)
    roots[active[!done]] <- next_x[!done]
    if (!derivative) {
      local <- local_model(x, newton, eq$slope, side[active], a, b, estimator)
      better <- which(local$error < model$error[active])
      for (name in names(model)) {
        model[[name]][active[better]] <- local[[name]][better]
      }
    }
    active <- active[!done]
    if (derivative || !length(active)) next
    moved <- certain_steps(roots[active], low[active], high[active],
                           lapply(model, `[`, active))
    roots[active] <- moved$x
    fl[active[moved$low != low[active]]] <- NA
    fh[active[moved$high != high[active]]] <- NA
    low[active] <- moved$low
    high[active] <- moved$high
  }
  root_error(T[active[[1L]]], estimator, "refinement did not converge")
}

# Where the root lies, from one evaluation at `x` with its Newton step.
#
# Let A = max(a) and D the derivative of the estimating function F at x. The
# information I satisfies |I'| <= A I. The WLE correction C is half a weighted mean
# of a (1 - 2P), which lies in [-A, A], with weights whose logarithmic derivatives
# are a (1 - 2P); hence |C'| <= A^2 / 2 and |C''| <= 1.01 A^3. So D changes by
# less than the fraction 1.1 * curvature * d of itself within a distance d, with
# curvature = A for the MLE and 1.1 A + 2 A^3 / |D| for the WLE, as long as
# curvature * d is at most 0.05. The absolute terms of F sum to at most 3 sum(a)
# plus the correction, and each passes through a logarithm and an exponential, so
# that the computed value errs by less than 1e-13 sum(a) for fewer than 1e5
# items in the supported range. The rounding of the abilities is a few units of
# their last place. Then the root lies within `error` of the Newton step
# `centre`. `error` is Inf where this does not hold: too far from the root, or F
# does not decrease through it.
local_model <- function(x, newton, slope, side, a, b, estimator) {
  largest <- max(a)
  curvature <- rep(largest, length(x))
  if (estimator == "WLE") {
    curvature <- 1.1 * largest + 2 * largest^3 / abs(slope)
  }
  step <- abs(newton - x)
  rounding <- 2.5e-13 * sum(a) / abs(slope) +
    16 * .Machine$double.eps * (abs(x) + max(abs(b)))
  error <- 1.1 * curvature * step^2 + rounding
  error[!(side > 0 & slope < 0 & curvature * (step + error) <= 0.05)] <- Inf
  list(centre = newton, error = error, curvature = curvature)
}

# Follow the steps of refine_roots() from the next ability `x` for as long as the
# local model decides both what an evaluation at x would decide: the sign of the
# function, because x is farther from the root than the error of the model, and
# the step after it, because the Newton step from x would land within `reach` of
# the centre, closer to one end than a tenth of the bracket. That step is then
# the bisection of the new bracket.
certain_steps <- function(x, low, high, model) {
  repeat {
    distance <- abs(x - model$centre)
    new_low <- ifelse(x < model$centre, x, low)
    new_high <- ifelse(x < model$centre, high, x)
    width <- new_high - new_low
    far <- distance + model$error
    reach <- 2 * model$error + 1.1 * model$curvature * far^2
    certain <- which(
      distance > 2 * model$error & model$curvature * far <= 0.05 &
        (model$centre + reach < new_low + 0.099 * width |
           model$centre - reach > new_high - 0.099 * width))
    if (!length(certain)) return(list(x = x, low = low, high = high))
    low[certain] <- new_low[certain]
    high[certain] <- new_high[certain]
    x[certain] <- low[certain] + (high[certain] - low[certain]) / 2
  }
}

estimate_atoms <- function(T, a, b, estimator) {
  L <- (log(4 * length(a)) + log(max(a)) - log(min(a))) / min(a) + 1
  interval <- finite_value(c(min(b) - L, max(b) + L), "root interval")
  totals <- unique(T)
  bracket <- root_brackets(totals, a, b, estimator, interval)
  roots <- refine_roots(totals, bracket$low, bracket$high, a, b, estimator)
  roots[match(T, totals)]
}
