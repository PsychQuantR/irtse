#' Information-based standard error
#'
#' @param a Numeric vector of finite positive item discriminations.
#' @param b Finite numeric difficulties, of the same length as `a`.
#' @param theta Single finite ability, or ability estimate.
#' @return The actual standard error `1 / sqrt(sum(a^2 * P * Q))`,
#'   without multiplication by `sqrt(J)`.
#' @details
#' Item probabilities are computed on the log scale as
#' `log P = plogis(eta, log.p = TRUE)` and `log Q = plogis(-eta, log.p = TRUE)`,
#' where `eta = a * (theta - b)`. Information is accumulated on the log scale.
#' @template numerical-accuracy
#' @export
#' @examples
#' se_info(rep(1, 6), rep(0, 6), 0)
se_info <- function(a, b, theta) {
  validate_design(a, b, theta)
  information_se(a, a * (theta - b))
}

information_se <- function(a, eta) {
  design <- log_information(a, eta)
  exp_value(-(log(length(a)) + design$log_k2) / 2, what = "information SE")
}

#' Exact parametric-bootstrap standard error
#'
#' @param a Numeric vector of finite positive item discriminations.
#' @param b Finite numeric difficulties, of the same length as `a`.
#' @param theta Single finite generating ability, or plug-in ability estimate.
#' @param estimator Required: exactly `"MLE"` or `"WLE"`.
#' @return The actual standard deviation of the ability estimator at `theta`,
#'   without multiplication by `sqrt(J)`.
#' @details
#' The MLE law is conditional on responses that are neither all correct nor
#' all wrong and requires at least two items. The WLE law includes all responses.
#' Equal and commensurable discriminations use the same lattice convolution,
#' with every lattice weight equal to 1 for equal discriminations. Other designs
#' enumerate response patterns. The law is convolved on the log scale before
#' conditioning, preserving small conditional probabilities. Item probabilities
#' are computed as `log P = plogis(eta, log.p = TRUE)` and
#' `log Q = plogis(-eta, log.p = TRUE)`, where `eta = a * (theta - b)`.
#' Computation stops if the atom count exceeds 100000. A commensurable design
#' whose lattice is wider than 1e6 (few items with very different
#' discriminations) is enumerated by response patterns, as the design it is
#' identified with, when these are at most 100000, and stops otherwise. The
#' package stops instead of approximating. A missing or non-unique
#' estimator root also causes an error naming the sufficient statistic T; with
#' the WLE this is common when discriminations differ by a large factor.
#'
#' Running times measured on 2026-12-25 on a virtual machine with 4 cores of an
#' Intel Xeon at 2.10 GHz (R 4.6.2, x86_64 Linux), one call per R process, with
#' the one-minute load average below 4 before and after each call. For the MLE:
#' 101 s for 3000 equal discriminations (2999 atoms), 844 s for
#' `a = rep(c(1, 317), 315)` (630 items, 99854 atoms), less than 0.1 s for two
#' items with lattice width 999999, and less than 0.1 s to refuse 150000 equal
#' discriminations, whose lower bound of the atom count is above the limit. For
#' the WLE: 21 s for 1000 equal discriminations (1001 atoms). All difficulties
#' and the ability are 0 in these calls. With more items near the same atom
#' count or lattice width a call can take much longer; no such call was timed.
#'
#' WLE roots are counted on a grid and at function extrema located by derivative
#' sign changes and searches at sampled local extrema of the derivative.
#' Features narrower than the grid spacing can still be missed; this count
#' does not certify global uniqueness. The grid has at least 40 points per item
#' and, for every distinct item whose discrimination is high for the spacing of
#' that grid, 2001 further points. The search keeps several vectors of the
#' length of the grid, about 130 KB of memory for each such item, or more than
#' 1 GB for 10000 of them.
#' @template numerical-accuracy
#' @export
#' @examples
#' se_boot(rep(1, 4), rep(0, 4), 0, "MLE")
se_boot <- function(a, b, theta, estimator) {
  validate_design(a, b, theta)
  validate_law_estimator(a, estimator)
  bootstrap_se(a, b, theta, estimator)
}

bootstrap_se <- function(a, b, theta, estimator) {
  plan <- atom_plan(a, estimator, 100000, "se_boot()")
  eta <- checked_logits(plan$a * (theta - b))
  estimates <- estimate_atoms(plan$T, plan$a, reference_coordinates(b)$b, estimator)
  law_sd(plan, estimates, eta)
}
