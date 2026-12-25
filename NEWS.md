# irtse 0.0.0.9000

Unreleased development version.

* `delta3()` returns the third-order coefficient for the WLE as well, from its
  own closed form; it returned `NA` with a message before. The `delta3` field of
  `se_diagnostic()` and `se_select()` is that number under the WLE.
  This changes results of the provisional rule under the WLE: within `margin`
  the sign of Delta_3 now decides, where the rule made no choice before, so
  `choice`, `se` and `reason` of `se_select()` and `smse_select` and `p_select`
  of `risk_diff(..., margin = )` can differ. At an extreme ability or estimate
  where Delta_3 is not representable, `se_diagnostic()`, `se_select()` and
  `risk_diff(..., margin = )` now stop under the WLE, as they do under the MLE.
  `se_info()`, `se_boot()`, `delta2()`, everything under the MLE and
  `risk_diff()` without `margin` are unchanged.

* The help page of `se_select()` and the README state the scope of the rule for
  both estimators, and that the proofs have not been published. They no longer
  give a formula for the sign of the term of order `J^(-3/2)`: it does not hold
  for every rule, for example not where the rule switches at a zero of Delta_3
  within `margin`.

* The tests need testthat 3.2.0 or later.

* A design with few items whose lattice is wider than 1e6, such as `a = c(1,
  999.999)`, is enumerated by its response patterns when these are within the
  atom limit of the calling function. It was refused before. Above that limit
  it still is, and the message now also says that the patterns are more than the
  limit, and names the limit. With the WLE such a design usually has several
  roots, and the call stops for that reason.

* Exact enumeration is faster and returned the same doubles as before in every
  design compared. The search for WLE roots evaluates its grid once instead of
  once for every total; bisections whose outcome is certain are followed without
  evaluating the estimating equation; on a wide lattice with few attainable
  totals the law is carried on those totals only. On one machine (R 4.6.2, x86_64 Linux) `se_boot(rep(1, J),
  seq(-2, 2, length.out = J), 0, "WLE")` took 26 s at J = 100 and now takes
  0.5 s, the same call with the MLE took 31 s at J = 1000 and now takes 12.5 s,
  and one evaluation of the law for `a = c(999, rep(0.001, 999))` took 110 s and
  now takes 0.1 s.

* The help page of `se_boot()` states the memory of the grid on which WLE roots
  are searched.

* The outcomes near the limits of the double range are documented for R 4.6.1
  and 4.6.2 on aarch64 macOS.

* The running times on the help pages of `se_boot()` and `risk_diff()` were
  measured again, now also for the WLE and on another machine.

* Root solving evaluates the estimating equation in blocks of at most
  `max(1, floor(1e6 / J))` abilities, so its memory no longer grows with the
  number of totals times J. Returned values and errors are unchanged. For
  `se_boot(rep(1, J), seq(-2, 2, length.out = J), 0, "MLE")` the peak of the R
  heap (`gc()`, "max used") was 178 MB at J = 750 and 420 MB at J = 1500
  before, and is 178, 254 and 261 MB at J = 750, 1500 and 3000 now; the peak
  resident memory at J = 3000 fell from 5.2 GB to 1.4 GB. When the number of
  totals times J exceeds 1e6, so that root solving runs in more than one block,
  the blocks add running time, more for more items.

* The help pages of `se_boot()` and `risk_diff()` give measured running times
  of calls near the limits of exact enumeration, with the machine, the R
  version and the load under which they were measured.

* A lattice design whose number of attainable totals is certainly above the
  atom limit, because J positive integer weights give at least J + 1 of them
  (J - 1 for the MLE, which leaves out the two extreme totals), is refused
  before the totals are enumerated; the message reads "the law of T has at
  least B atoms", B being that lower bound. These designs were refused before
  as well, after the enumeration.

* Correct what the documents say about the limits of the double range. A scaled
  risk stops the call when the logarithm the summation computes is below
  `log(2^-1074)` or when the value rebuilt from it is not finite or is 0. That
  logarithm
  is computed from rounded reports, target and log weights, so the outcome need
  not agree with the side of the limit on which the exact risk lies; when a
  report and the target nearly agree the computed risk can be wrong by a large
  factor. The earlier text claimed that this happens only within a relative
  1e-12 of either limit; no width is claimed now. No function changed.

* Clarify scaled-risk accuracy near both ends of the double range: rounding the
  logarithm from which a risk is rebuilt contributes a relative error of the
  order of 1e-13, rounding the result to a subnormal double can contribute much
  more, and subnormal risks are not guaranteed to be within one spacing.
  Cancellation in `diff` amplifies the errors of its terms.

* Sum all four scaled risks on the log scale, retaining representable terms
  despite underflowing weights or overflowing squared reports. Stop when the
  logarithm computed for a risk is below `log(2^-1074)`, even when ordinary
  arithmetic would round the value up, and name the field in range errors.
  Exactly cancelling `diff` terms return 0: the two
  risks are not distinguished in double precision.

* Reject classed numeric arguments and classed `estimator` values before any
  class method is called; continue to accept named plain numeric vectors.

* Form weighted score terms on the log scale and locate roots from a common
  scale for the function and derivative, including beyond the double range.

* Stop for scaled risks whose computed value underflows, including the selection
  risk, while preserving exact zeros from rounded reports or cancelling
  differences.

* Reject numeric arguments carrying a class before arithmetic; continue to
  accept named plain numeric vectors.

* Retain score tails representable only as subnormal numbers by obtaining
  probabilities from their logarithms, correcting MLE roots and bootstrap SEs
  for separated difficulties.

* Use the identified discriminations throughout law-based computations,
  including estimating equations, laws, reports and rule coefficients at
  estimates. Keep supplied discriminations for information and coefficients
  at the supplied ability.

* Restrict supplied inputs to 1e-3 <= a_j <= 1e3, |b_j| <= 1e3 and |theta| <= 1e3 (inclusive); estimates and internal evaluation points remain unrestricted by these bounds.

* Preserve supplied-ability logits, search diagnostic zeros in offsets from theta, reject unrepresentable logits, and clarify accuracy and lattice identification.

* Numerical range and root accuracy: retain small-logit odd cumulants and
  saturated score tails, compute information independently of higher cumulants,
  and use log scales for extreme abilities and discriminations. Law-based
  calculations keep estimates in shifted design coordinates.
  Exact opposite item pairs cancel before summation; unresolved cancellation
  stops with "not resolved". WLE root counts include function extrema found
  through derivative sign changes and searches at sampled derivative extrema.
  Inputs within eight relative machine epsilons of a commensurable design are
  identified with it, including distinct supplied doubles. Selection
  and its exact risk use the same coefficients, and a no-choice atom makes the
  selection risk undefined even when its probability underflows. Documentation
  states the numerical and root-search limits and the compact-set scope of the
  provisional rule.

* `se_info()`: information-based standard error at an ability estimate.
* `se_boot()`: exact parametric-bootstrap standard error, by exact enumeration
  of the law of the sufficient statistic (lattice convolution for equal or
  commensurable discriminations, pattern enumeration otherwise; `P` and `Q`
  both computed with `plogis(..., log.p = TRUE)`); MLE conditional on responses that are neither
  all correct nor all wrong, WLE on all responses.
* `design_cumulants()`: design averages k2 to k7.
* `delta2()`, `delta3()`: closed forms of the second- and third-order
  coefficients of the difference of the two scaled mean squared errors; the
  MLE and the WLE have separate closed forms.
* `risk_diff()`: exact finite-length scaled mean squared errors and their
  difference; with `margin`, also the exact scaled risk of the selection rule.
* `se_diagnostic()`: Delta_2, Delta_3, the sign of Delta_2 and the nearest zero
  of Delta_2, without choosing a standard error.
* `se_select()`: provisional selection rule with a required `margin`; not a
  recommendation (see the README for what is and is not known about it).
* Exact enumeration stops with an error above its limits (100000 atoms for
  `se_boot()`, 2000 for `risk_diff()`), stating the limit
  and the reason, instead of approximating.
* No dependency other than `stats`.
