# A resample can give zero weight to every row of a rare factor level, so that
# level's dummy column is constant among the rows that count. Its coefficient is
# then not identified and the fit must fail. The cold start caught this, but
# the warm-started cached-Schur solvers (used by bootstrap refits) skipped the
# check and returned the warm-start value of the unidentified coefficient.

test_that("warm-started cached-Schur solvers reject a column that is constant among weighted rows", {
  withr::local_seed(5)
  n <- 600
  g <- stats::rbinom(n, 1, 0.03)
  X <- cbind(x1 = stats::rnorm(n), g = g, x3 = stats::rnorm(n))
  y <- as.integer(cut(X[, 1] * 0.5 + 0.8 * g + stats::rlogis(n), c(-Inf, -1, 0, 1, Inf)))
  z0 <- mostr_solve_core(X, y, 3L, double(), NULL)
  a <- z0$info$a
  cache <- cpp_mostr_factor_schur_cache(a[, 1], a[-nrow(a), 2], z0$info$ab, z0$info$b)

  w <- as.numeric(stats::rmultinom(1, n, rep(1, n)))
  w[g == 1] <- 0

  cold <- mostr_solve_core(X, y, 3L, w, NULL, compute_info = FALSE, compute_vcov = FALSE)
  expect_true(isTRUE(cold$fail))
  for (s in c("auto", "shamanskii", "lbfgs_schur_h0")) {
    warm <- mostr_solve_core(
      X, y, 3L, w, NULL,
      initial = z0$coef,
      schur_cache = cache,
      compute_info = FALSE,
      compute_vcov = FALSE,
      solver = s
    )
    expect_true(isTRUE(warm$fail), info = s)
  }
})
