# A smoothing parameter fixed at 0 leaves its term unpenalised. When another
# smoothing parameter is chosen by REML, the fixed-zero term must drop out of
# the penalty log-determinant instead of making the REML criterion undefined
# (log 0), which made every such fit fail with a misleading "did not reach a
# finite solution" error.

sim_zero_sp_data <- function(n_pat = 200, times = 1:5, K = 4, seed = 21) {
  withr::local_seed(seed)
  d <- expand.grid(time = times, id = seq_len(n_pat))[, 2:1]
  d$tx <- as.integer(d$id > n_pat / 2)
  y <- integer(nrow(d))
  yp <- integer(nrow(d))
  r <- 0
  M <- K - 1
  for (i in seq_len(n_pat)) {
    cur <- sample.int(K, 1)
    for (t in times) {
      r <- r + 1
      yp[r] <- cur
      eta <- seq(1.5, -1.5, length.out = M) + 0.5 * (cur - K / 2) - 0.1 * t +
        d$tx[r] * seq(-0.4, 0.4, length.out = M) - 0.3 * d$tx[r]
      cp <- stats::plogis(sort(eta, decreasing = TRUE))
      p <- c(1 - cp[1], cp[1:(M - 1)] - cp[2:M], cp[M])
      cur <- sample.int(K, 1, prob = p)
      y[r] <- cur
    }
  }
  d$y <- ordered(y, levels = 1:K)
  d$yprev <- factor(yp, levels = 1:K)
  d
}

test_that("non_po_sp = 0 with a REML-selected s() fits and is the limit of a tiny fixed sp", {
  d <- sim_zero_sp_data()
  fit0 <- mostm(y ~ yprev + s(time) + tx, non_po = ~tx, non_po_sp = 0, data = d, id_var = "id")
  fit_eps <- mostm(y ~ yprev + s(time) + tx, non_po = ~tx, non_po_sp = 1e-10, data = d, id_var = "id")
  fixed <- fit0$smooth_summary$method == "fixed"
  expect_identical(sum(fixed), 1L)
  expect_identical(unname(fit0$sp[fixed]), 0)

  # The REML choice of the s(time) penalty and the coefficients are continuous
  # as the fixed non-PO penalty goes to 0.
  expect_equal(fit0$sp[!fixed], fit_eps$sp[!fixed], tolerance = 1e-4)
  # The s() term label carries its `sp`, so compare the values only.
  expect_equal(unname(coef(fit0)), unname(coef(fit_eps)), tolerance = 1e-5)

  # Holding the s(time) penalty at its REML value gives the same fit.
  all_fixed <- mostm(
    y ~ yprev + s(time, sp = unname(fit0$sp[!fixed])) + tx,
    non_po = ~tx,
    non_po_sp = 0,
    data = d,
    id_var = "id"
  )
  expect_equal(unname(coef(all_fixed)), unname(coef(fit0)), tolerance = 1e-6)
})

test_that("s(time, sp = 0) with a REML-selected non_po penalty fits and is the limit of a tiny fixed sp", {
  skip_on_cran() # Slow (> 0.4 s); fixed `non_po_sp = 0` with REML `s()` runs on CRAN above.
  d <- sim_zero_sp_data()
  fit0 <- mostm(y ~ yprev + s(time, sp = 0) + tx, non_po = ~tx, data = d, id_var = "id")
  fit_eps <- mostm(y ~ yprev + s(time, sp = 1e-10) + tx, non_po = ~tx, data = d, id_var = "id")
  fixed <- fit0$smooth_summary$method == "fixed"
  expect_identical(sum(fixed), 1L)
  expect_identical(unname(fit0$sp[fixed]), 0)

  expect_equal(fit0$sp[!fixed], fit_eps$sp[!fixed], tolerance = 1e-4)
  # The s() term label carries its `sp`, so compare the values only.
  expect_equal(unname(coef(fit0)), unname(coef(fit_eps)), tolerance = 1e-5)

  all_fixed <- mostm(
    y ~ yprev + s(time, sp = 0) + tx,
    non_po = ~tx,
    non_po_sp = unname(fit0$sp[!fixed]),
    data = d,
    id_var = "id"
  )
  expect_equal(unname(coef(all_fixed)), unname(coef(fit0)), tolerance = 1e-6)
})
