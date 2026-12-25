# Evaluations that save time return the doubles of the plain computation that
# they replace. The plain computations are written out here.

# Neumaier's sum of one row, comparing the operands at every step.
compared_sum <- function(terms, initial) {
  total <- initial
  compensation <- 0
  for (term in terms) {
    next_total <- total + term
    compensation <- compensation + if (abs(total) >= abs(term)) {
      (total - next_total) + term
    } else {
      (term - next_total) + total
    }
    total <- next_total
  }
  total + compensation
}

# The convolution of the law of T, one item at a time over the whole lattice.
plain_convolution <- function(weights, log_p, log_q) {
  mass <- 0
  for (j in seq_along(weights)) {
    wrong <- c(mass + log_q[[j]], rep(-Inf, weights[[j]]))
    right <- c(rep(-Inf, weights[[j]]), mass + log_p[[j]])
    largest <- pmax(wrong, right)
    mass <- ifelse(largest == -Inf, -Inf,
                   largest + log1p(exp(-abs(wrong - right))))
  }
  mass
}

# The estimates of all atoms, with and without certain_steps().
estimates_with <- function(a, b, estimator, every_step) {
  if (every_step) {
    testthat::local_mocked_bindings(
      certain_steps = function(x, low, high, model) list(x = x, low = low, high = high),
      .package = "irtse")
  }
  plan <- irtse:::atom_plan(a, estimator, 100000, "se_boot()")
  irtse:::estimate_atoms(plan$T, plan$a, irtse:::reference_coordinates(b)$b, estimator)
}

designs <- list(
  list(a = rep(1, 30), b = seq(-2, 2, length.out = 30)),
  list(a = rep(c(1, 2), 6), b = rep(c(-0.5, 1), 6)),
  list(a = rep(1000, 5), b = c(-1000, -1, 0, 0.001, 1000)),
  list(a = rep(1e-3, 4), b = c(-3, 0, 0, 7)),
  list(a = c(0.7, 1.3, 2.1, 0.4), b = c(-0.4, 0.2, 1.1, 30)))

# Requirement: Estimators on the sufficient statistic
test_that("Compensated rows give the doubles of the comparing form", {
  set.seed(1)
  terms <- rbind(
    matrix(rnorm(40 * 12) * 10^runif(40 * 12, -20, 3), 40),
    matrix(sample(c(-3, -1, 0, 2^-1074, -2^-1074, 1, 3), 10 * 12, TRUE), 10))
  initial <- c(rnorm(40), rep(0, 10))
  expected <- vapply(seq_len(50), function(i) compared_sum(terms[i, ], initial[[i]]),
                     numeric(1))
  expect_identical(irtse:::compensated_rows(terms, initial), expected)
})

# Requirement: Estimators on the sufficient statistic
test_that("Bisections followed without evaluation leave every estimate unchanged", {
  followed <- 0
  original <- irtse:::certain_steps
  testthat::local_mocked_bindings(certain_steps = function(x, low, high, model) {
    result <- original(x, low, high, model)
    followed <<- followed + sum(result$x != x)
    result
  }, .package = "irtse")
  for (design in designs) {
    for (estimator in c("MLE", "WLE")) {
      outcome <- function(every_step) {
        tryCatch(estimates_with(design$a, design$b, estimator, every_step),
                 error = conditionMessage)
      }
      expect_identical(outcome(FALSE), outcome(TRUE), info = estimator)
    }
  }
  # The comparison is not empty: steps were followed.
  expect_gt(followed, 100)
})

# Requirement: Estimators on the sufficient statistic
test_that("The signs on the WLE grid are those of the estimating equation", {
  evaluated <- 0
  original <- irtse:::estimate_equation
  testthat::local_mocked_bindings(estimate_equation = function(theta, ...) {
    evaluated <<- evaluated + length(theta)
    original(theta, ...)
  }, .package = "irtse")
  for (design in designs) {
    a <- design$a
    b <- irtse:::reference_coordinates(design$b)$b
    grid <- irtse:::wle_grid(a, b, range(b) + c(-1, 1) * 40 / min(a))
    # Ability 0 is the root of the central total of the first design.
    grid <- sort(unique(c(0, grid[seq(1, length(grid), length.out = 1500)])))
    parts <- irtse:::grid_parts(grid, a, b)
    expect_identical(parts$derivative, original(grid, a, b, "WLE")$derivative)
    for (total in c(0, a[[1L]], sum(a) / 2, sum(a))) {
      expect_identical(irtse:::grid_signs(total, grid, parts, a, b),
                       sign(original(grid, a, b, "WLE", total)$scaled_value))
    }
  }
  # A point close to a zero is evaluated; most are not.
  expect_gt(evaluated, 0)
  expect_lt(evaluated, 0.5 * length(designs) * 4 * 1500)
})

# Requirement: Exact law of the sufficient statistic
test_that("The law of T is that of the plain convolution on both kinds of lattice", {
  set.seed(2)
  for (weights in list(rep(1, 12), c(1, 2, 3, 1, 2, 3), c(999, rep(1, 8)),
                       c(rep(1, 8), 999), c(40, 1377, 7, 500, 40))) {
    eta <- rnorm(length(weights)) * sample(c(1, 30, 900), 1)
    log_p <- plogis(eta, log.p = TRUE)
    log_q <- plogis(-eta, log.p = TRUE)
    expected <- plain_convolution(weights, log_p, log_q)
    points <- irtse:::reachable_points(weights)
    subsets <- as.matrix(expand.grid(rep(list(0:1), length(weights))))
    expect_equal(points, sort(unique(as.vector(subsets %*% weights))))
    expect_identical(irtse:::lattice_probabilities(weights, log_p, log_q), expected)
    expect_identical(irtse:::sparse_lattice_probabilities(weights, log_p, log_q, points),
                     expected[points + 1])
  }
})

# Requirement: Exact law of the sufficient statistic
test_that("The law of T does not depend on how many probabilities are added together", {
  # In some builds of R, exp() rounds one small number unlike the same number in a
  # vector. Two items with nearly equal logits add a single pair.
  set.seed(3)
  for (difference in 10^runif(200, -9.5, -7.5)) {
    eta <- c(0.5, 0.5 - difference, rnorm(1))
    log_p <- plogis(eta, log.p = TRUE)
    log_q <- plogis(-eta, log.p = TRUE)
    expected <- plain_convolution(c(1, 1, 1), log_p, log_q)
    expect_identical(irtse:::lattice_probabilities(c(1, 1, 1), log_p, log_q), expected)
    expect_identical(irtse:::sparse_lattice_probabilities(c(1, 1, 1), log_p, log_q, 0:3),
                     expected)
  }
})
