# Tests for frequentist rms::orm() Y-dependent effects (yde / ytrans).

make_orm_yde_panel <- function(seed = 20261217L, n_id = 80L, n_times = 6L) {
  withr::local_seed(seed)
  n_states <- 4L
  rows <- vector("list", n_id)
  for (i in seq_len(n_id)) {
    tx <- if (i <= n_id %/% 2L) 0 else 1
    zgrp <- sample(c("low", "high"), 1L)
    wt <- stats::runif(1L, 0.5, 2.0)
    # Start in non-absorbing states 1..3
    y_hist <- integer(n_times + 2L)
    y_hist[1L] <- sample(1:3, 1L)
    y_hist[2L] <- sample(1:3, 1L)
    for (t_idx in seq_len(n_times)) {
      yp <- y_hist[t_idx + 1L]
      ypp <- y_hist[t_idx]
      if (yp == 4L) {
        y_hist[t_idx + 2L] <- 4L
        next
      }
      # Non-PO DGP: tx and time have threshold-varying effects
      alpha <- c(1.2, -0.1, -1.6)
      base <- 0.5 * (yp - 2) + 0.15 * (ypp - 2) - 0.12 * t_idx + 0.35 * tx +
        if (zgrp == "high") 0.25 else 0
      # Threshold-specific shift on tx and time
      h <- c(0, 0.4, -0.5)
      eta <- alpha + base + h * (0.6 * tx - 0.15 * t_idx)
      cum_p <- stats::plogis(eta)
      probs <- c(1 - cum_p[1L], cum_p[1L] - cum_p[2L], cum_p[2L] - cum_p[3L], cum_p[3L])
      probs <- pmax(probs, 1e-4)
      probs <- probs / sum(probs)
      y_hist[t_idx + 2L] <- sample.int(n_states, 1L, prob = probs)
    }
    # Keep transitions while previous state is non-absorbing (absorbing state 4)
    keep_t <- seq_len(n_times)[y_hist[2:(n_times + 1L)] < 4L]
    rows[[i]] <- data.frame(
      id = i,
      time = keep_t,
      y = y_hist[keep_t + 2L],
      yprev = factor(y_hist[keep_t + 1L], levels = 1:3),
      ypprev = factor(y_hist[keep_t], levels = 1:3),
      tx = tx,
      zgrp = factor(zgrp, levels = c("low", "high")),
      w = rep(wt, length(keep_t))
    )
  }
  d <- do.call(rbind, rows)
  rownames(d) <- NULL
  d$y_ord <- ordered(d$y, levels = 1:4)
  d
}

test_that("orm_yde helpers handle 1-col, multi-col, S3 rms basis, and ytrans='all'", {
  skip_on_cran() # The pass depends on the seed.
  d <- make_orm_yde_panel()

  fit_po <- rms::orm(y ~ time + yprev + tx, data = d, x = TRUE, y = TRUE)
  expect_false(mostr:::orm_has_yde(fit_po))
  expect_identical(mostr:::orm_yde_col_prefix(), ".yde::")
  expect_identical(
    dim(mostr:::orm_z_design_matrix(fit_po, d[1:5, , drop = FALSE])),
    c(5L, 0L)
  )

  # 1-column linear ytrans + yde-only factor predictor
  fit_1 <- rms::orm(
    y_ord ~ time + yprev + tx,
    yde = ~ tx + zgrp,
    ytrans = function(y) as.numeric(y),
    data = d,
    x = TRUE,
    y = TRUE
  )
  expect_true(mostr:::orm_has_yde(fit_1))
  H1 <- mostr:::orm_ytrans_cut_matrix(fit_1)
  expect_true(is.matrix(H1))
  expect_identical(dim(H1), c(3L, 1L))
  expect_equal(as.numeric(H1[, 1L]), c(2, 3, 4))
  expect_identical(mostr:::model_factor_levels(fit_1, "zgrp"), c("low", "high"))

  # Recomputing H from ytrans(yunique) when ytransmat is absent (borm layout)
  fit_1_no_mat <- fit_1
  fit_1_no_mat$ytransmat <- NULL
  expect_equal(mostr:::orm_ytrans_cut_matrix(fit_1_no_mat), H1)

  # Multi-column ytrans returning an S3 "rms" object (rms::pol)
  fit_pol <- rms::orm(
    y ~ time + yprev + tx,
    yde = ~ tx,
    ytrans = function(y) rms::pol(as.numeric(y), 2),
    data = d,
    x = TRUE,
    y = TRUE
  )
  H_pol <- mostr:::orm_ytrans_cut_matrix(fit_pol)
  expect_identical(class(H_pol), c("matrix", "array"))
  expect_identical(dim(H_pol), c(3L, 2L))
  expect_equal(unname(H_pol), cbind(c(2, 3, 4), c(4, 9, 16)))

  # ytrans = "all"
  fit_all <- rms::orm(
    y ~ time + yprev + tx,
    yde = ~ tx,
    ytrans = "all",
    data = d,
    x = TRUE,
    y = TRUE
  )
  H_all <- mostr:::orm_ytrans_cut_matrix(fit_all)
  expect_identical(dim(H_all), c(3L, 2L))
  expect_equal(unname(H_all), rbind(c(0, 0), c(1, 0), c(0, 1)))
  fit_all_char <- fit_all
  fit_all_char$ytransmat <- NULL
  fit_all_char$ytrans <- "all"
  expect_equal(
    unname(mostr:::orm_ytrans_cut_matrix(fit_all_char)),
    unname(H_all)
  )

  # Deparsed character ytrans (rmsb 2.0-0 style)
  fit_1_deparse <- fit_1
  fit_1_deparse$ytransmat <- NULL
  fit_1_deparse$ytrans <- deparse(fit_1$ytrans)
  expect_equal(mostr:::orm_ytrans_cut_matrix(fit_1_deparse), H1)
})

test_that("orm yde single-step predictions match rms::predict.orm to 1e-14", {
  skip_on_cran() # The pass depends on the seed.
  d <- make_orm_yde_panel()
  nd <- d[d$time == 1L, , drop = FALSE][1:12, , drop = FALSE]
  # Also test a 1-row slice with a single constant time value (rcs knots must not recompute)
  nd_single <- nd[1L, , drop = FALSE]

  fits <- list(
    linear_1col = rms::orm(
      y_ord ~ time + yprev + tx,
      yde = ~ tx + zgrp,
      ytrans = function(y) as.numeric(y),
      data = d,
      x = TRUE,
      y = TRUE
    ),
    quad_rcs = rms::orm(
      y ~ rms::rcs(time, 3) + yprev + tx,
      yde = ~ rms::rcs(time, 3) + tx,
      ytrans = function(y) cbind(y, y^2),
      data = d,
      x = TRUE,
      y = TRUE
    ),
    ytrans_all = rms::orm(
      y ~ time + yprev + tx,
      yde = ~ tx + zgrp,
      ytrans = "all",
      data = d,
      x = TRUE,
      y = TRUE
    )
  )

  for (nm in names(fits)) {
    fit <- fits[[nm]]
    pred_mostr <- mostr:::predict_orm_response_markov(fit, nd)
    pred_rms <- unname(stats::predict(fit, newdata = nd, type = "fitted.ind"))
    expect_equal(
      unname(pred_mostr),
      pred_rms,
      tolerance = 1e-14,
      info = paste("multi-row", nm)
    )

    pred_mostr_1 <- mostr:::predict_orm_response_markov(fit, nd_single)
    pred_rms_1 <- matrix(
      as.numeric(stats::predict(fit, newdata = nd_single, type = "fitted.ind")),
      nrow = 1L
    )
    expect_equal(
      unname(pred_mostr_1),
      pred_rms_1,
      tolerance = 1e-14,
      info = paste("single-row", nm)
    )

    # include_intercept = FALSE returns X only unless include_yde = TRUE
    X_only <- mostr:::model_design_matrix(fit, nd, include_intercept = FALSE)
    expect_identical(ncol(X_only), ncol(fit$x))
    X_with_yde <- mostr:::model_design_matrix(
      fit,
      nd,
      include_intercept = FALSE,
      include_yde = TRUE
    )
    expect_identical(ncol(X_with_yde), ncol(fit$x) + ncol(fit$z))
  }
})

test_that("orm yde does not hardcode rms 8.3-0 vs 8.3-1 tau suffix names", {
  skip_on_cran() # Covered by faster CRAN tests; avoids extra model fit.
  d <- make_orm_yde_panel()
  fit <- rms::orm(
    y ~ time + yprev + tx,
    yde = ~ tx,
    ytrans = function(y) cbind(y, y^2),
    data = d,
    x = TRUE,
    y = TRUE
  )
  # Simulate rms 8.3-1 default naming ("g1", "g2" instead of "yt1", "yt2")
  fit_831 <- fit
  new_names <- sub("\\* yt([0-9]+)$", "* g\\1", names(fit$coefficients))
  names(fit_831$coefficients) <- new_names
  fit_831$info.matrix$xname <- sub(
    "\\* yt([0-9]+)$",
    "* g\\1",
    fit$info.matrix$xname
  )

  nd <- d[1:10, , drop = FALSE]
  expect_equal(
    mostr:::predict_orm_response_markov(fit_831, nd),
    mostr:::predict_orm_response_markov(fit, nd),
    tolerance = 1e-15
  )
  expect_equal(
    unname(mostr:::compute_scores_orm(fit_831)),
    unname(mostr:::compute_scores_orm(fit)),
    tolerance = 1e-15
  )
  expect_identical(
    colnames(mostr:::compute_scores_orm(fit_831)),
    new_names
  )
  rc_orig <- mostr:::robcov_orm(fit, cluster = d$id, cadjust = FALSE)
  rc_831 <- mostr:::robcov_orm(fit_831, cluster = d$id, cadjust = FALSE)
  expect_equal(unname(rc_831$var), unname(rc_orig$var), tolerance = 1e-15)
  expect_identical(colnames(rc_831$var), new_names)
})

test_that("robcov_orm() with yde matches rms::robcov(mscore = TRUE) to 1e-12", {
  skip_on_cran() # The pass depends on the seed.
  d <- make_orm_yde_panel()

  fits <- list(
    linear_1col = rms::orm(
      y_ord ~ time + yprev + tx,
      yde = ~ tx + zgrp,
      ytrans = function(y) as.numeric(y),
      data = d,
      x = TRUE,
      y = TRUE,
      mscore = TRUE
    ),
    quad_rcs = rms::orm(
      y ~ rms::rcs(time, 3) + yprev + tx,
      yde = ~ rms::rcs(time, 3) + tx,
      ytrans = function(y) cbind(y - 2.5, (y - 2.5)^2),
      data = d,
      x = TRUE,
      y = TRUE,
      mscore = TRUE
    ),
    ytrans_all = rms::orm(
      y ~ time + yprev + tx,
      yde = ~ tx,
      ytrans = "all",
      data = d,
      x = TRUE,
      y = TRUE,
      mscore = TRUE
    ),
    weighted = suppressWarnings(rms::orm(
      y ~ time + yprev + tx,
      yde = ~ tx + zgrp,
      ytrans = function(y) as.numeric(y),
      data = d,
      weights = w,
      x = TRUE,
      y = TRUE,
      mscore = TRUE
    ))
  )

  for (nm in names(fits)) {
    fit <- fits[[nm]]
    scores_mostr <- mostr:::compute_scores_orm(fit)
    scores_rms <- as.matrix(fit$mscore)
    expect_equal(
      unname(scores_mostr),
      unname(scores_rms),
      tolerance = 1e-12,
      info = paste("scores", nm)
    )

    # Clustered HC0 without cadjust matches rms::robcov()
    rc_mostr <- mostr:::robcov_orm(fit, cluster = d$id, type = "HC0", cadjust = FALSE)
    rc_rms <- rms::robcov(fit, cluster = d$id)
    expect_lt(
      max(abs(unname(rc_mostr$var) - unname(as.matrix(rc_rms$var)))),
      1e-12
    )

    # Clustered with cadjust = TRUE scales by G / (G - 1)
    n_cl <- length(unique(d$id))
    rc_adj <- mostr:::robcov_orm(fit, cluster = d$id, type = "HC0", cadjust = TRUE)
    expect_equal(
      rc_adj$var,
      rc_mostr$var * (n_cl / (n_cl - 1)),
      tolerance = 1e-14,
      info = paste("cadjust", nm)
    )

    # Unclustered HC0 matches rms::robcov(fit)
    rc_uncl <- mostr:::robcov_orm(fit, cluster = NULL, type = "HC0", cadjust = FALSE)
    rc_rms_uncl <- rms::robcov(fit)
    expect_lt(
      max(abs(unname(rc_uncl$var) - unname(as.matrix(rc_rms_uncl$var)))),
      1e-12
    )
  }
})

test_that("orm_penalty_gradient() and robcov_orm() penalize beta only (not tau)", {
  skip_on_cran() # The pass depends on the seed.
  d <- make_orm_yde_panel()
  X <- stats::model.matrix(~ time + yprev + tx, data = d)[, -1L, drop = FALSE]
  Z <- stats::model.matrix(~ tx, data = d)[, -1L, drop = FALSE]
  P <- diag(2, ncol(X))

  # Fit via rms::orm.fit() directly (bypasses rms 8.3-0's unpenalized refit
  # dimnames bug inside rms::orm() when penalty > 0 and yde is used)
  fp <- rms::orm.fit(
    x = X,
    y = d$y,
    Z = Z,
    ytrans = function(y) cbind(y, y^2),
    penalty.matrix = P,
    mscore = TRUE
  )
  fp$x <- X
  fp$z <- Z
  fp$y <- d$y
  fp$penalty <- 2

  beta <- stats::coef(fp)
  M <- fp$non.slopes
  p_x <- ncol(X)
  qm <- ncol(Z) * ncol(fp$ytransmat)

  grad <- mostr:::orm_penalty_gradient(fp, beta)
  expect_identical(names(grad), names(beta))
  # Intercepts and tau must have exact zero penalty gradient
  expect_equal(unname(grad[seq_len(M)]), rep(0, M))
  expect_equal(unname(grad[M + seq_len(p_x)]), as.vector(P %*% beta[M + seq_len(p_x)]))
  expect_equal(unname(grad[M + p_x + seq_len(qm)]), rep(0, qm))

  # At the penalized MLE, raw score column sums equal the penalty gradient
  scores <- mostr:::compute_scores_orm(fp)
  expect_equal(
    unname(scores),
    unname(as.matrix(fp$mscore)),
    tolerance = 1e-12
  )
  expect_equal(
    unname(colSums(scores)),
    unname(grad),
    tolerance = 1e-8
  )

  # robcov_orm_components removes penalty_gradient / G so centered cluster scores sum to 0
  comp <- mostr:::robcov_orm_components(fp, cluster = d$id, cadjust = FALSE)
  expect_true(comp$penalty_gradient_removed)
  cl_scores <- rowsum(scores, as.factor(d$id), reorder = FALSE)
  cl_centered <- sweep(cl_scores, 2L, grad / nrow(cl_scores))
  B <- as.matrix(stats::vcov(fp, intercepts = "all"))
  expected_var <- B %*% crossprod(cl_centered) %*% B
  expect_equal(unname(comp$covariance), unname(expected_var), tolerance = 1e-12)
})

test_that("orm ytrans='all' matches VGAM::vglm(parallel = FALSE ~ ...) on logLik, SOPs, and robcov", {
  skip_on_cran() # The pass depends on the seed.
  d <- make_orm_yde_panel()

  fit_orm <- rms::orm(
    y ~ time + yprev + tx,
    yde = ~ tx,
    ytrans = "all",
    data = d,
    x = TRUE,
    y = TRUE,
    eps = 1e-8
  )
  fit_vglm <- VGAM::vglm(
    y ~ time + yprev + tx,
    family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ tx),
    data = d,
    control = VGAM::vglm.control(epsilon = 1e-10, maxit = 100)
  )

  # Exact log-likelihood match
  ll_orm <- unname(-0.5 * fit_orm$deviance[length(fit_orm$deviance)])
  ll_vglm <- as.numeric(stats::logLik(fit_vglm))
  expect_equal(ll_orm, ll_vglm, tolerance = 1e-9)

  # Exact single-step transition probabilities match
  nd <- d[d$time == 1L, , drop = FALSE][1:15, , drop = FALSE]
  p_orm <- mostr:::predict_orm_response_markov(fit_orm, nd)
  p_vglm <- VGAM::predict(fit_vglm, newdata = nd, type = "response")
  expect_equal(unname(p_orm), unname(p_vglm), tolerance = 1e-6)

  # Exact Track 1 SOPs match across times 1..5 with absorbing state 4
  settings <- mostr:::markov_settings(
    id_var = "id",
    time_var = "time",
    p_var = "yprev",
    y_levels = as.character(1:4),
    absorb = "4"
  )
  plan_orm <- mostr:::build_sop_plan(fit_orm, nd, times = 1:5, settings = settings)
  plan_vglm <- mostr:::build_sop_plan(fit_vglm, nd, times = 1:5, settings = settings)
  sops_orm <- mostr:::run_sop_plan_order1(plan_orm, mostr:::model_gamma_matrix(fit_orm))
  sops_vglm <- mostr:::run_sop_plan_order1(plan_vglm, mostr:::model_gamma_matrix(fit_vglm))
  expect_equal(unname(sops_orm), unname(sops_vglm), tolerance = 1e-6)

  # Exact cluster-robust covariance match via linear reparameterization:
  # vglm tx slopes are (beta_tx, beta_tx + tau_3, beta_tx + tau_4)
  rc_orm <- mostr:::robcov_orm(fit_orm, cluster = d$id, type = "HC0", cadjust = TRUE)
  rc_vglm <- mostr:::robcov_vglm(fit_vglm, cluster = d$id, bread = "observed", type = "HC0", cadjust = TRUE)

  # Map orm coefs -> vglm coefs:
  # orm: y>=2, y>=3, y>=4, time, yprev=2, yprev=3, tx, tx*3, tx*4
  # vglm: (Intercept):1..3, time, yprev2, yprev3, tx:1, tx:2, tx:3
  L <- diag(length(stats::coef(fit_orm)))
  tx_idx <- which(names(stats::coef(fit_orm)) == "tx")
  L[tx_idx + 1L, tx_idx] <- 1
  L[tx_idx + 2L, tx_idx] <- 1
  # Verify mapped coefficients match vglm coefficients
  expect_equal(
    as.numeric(L %*% stats::coef(fit_orm)),
    as.numeric(VGAM::coef(fit_vglm)),
    tolerance = 1e-5
  )
  cov_orm_mapped <- L %*% rc_orm$var %*% t(L)
  expect_lt(max(abs(unname(cov_orm_mapped) - unname(rc_vglm$var))), 1e-6)
})

test_that("Track 1 compiled, streamed, pure-R, and slow-loop agree for orm yde (Order 1 & 2)", {
  skip_on_cran() # The pass depends on the seed.
  d <- make_orm_yde_panel()
  nd <- d[d$time == 1L, , drop = FALSE][1:8, , drop = FALSE]
  times <- 1:5

  # --- First-order model with rcs() in yde and absorbing state 4 ---
  m1 <- mostm(
    y ~ rms::rcs(time, 3) + yprev + tx,
    data = d,
    id_var = "id",
    time_var = "time",
    p_var = "yprev",
    absorb = 4,
    engine = "orm",
    yde = ~ rms::rcs(time, 3) + tx + zgrp,
    ytrans = function(y) cbind(y, y^2)
  )
  settings1 <- m1$settings

  plan1 <- mostr:::build_sop_plan(m1, nd, times = times, settings = settings1)
  arr_compiled1 <- mostr:::run_sop_plan(plan1, mostr:::model_gamma_matrix(m1))
  arr_streamed1 <- withr::with_options(
    list(mostr.execution_plan_max_bytes = 256L),
    mostr:::run_sop_streamed_order1(m1, nd, times = times, settings = settings1)
  )
  arr_pure_r1 <- withr::with_options(
    list(mostr.use_r_engine = TRUE),
    mostr:::soprob_markov_pure_r(m1, nd, times = times, settings = settings1)
  )

  expect_equal(arr_streamed1, arr_compiled1, tolerance = 1e-14)
  expect_equal(unname(arr_pure_r1), unname(arr_compiled1), tolerance = 1e-14)
  expect_identical(dimnames(arr_pure_r1)[2:3], dimnames(arr_compiled1)[2:3])

  # Compare against independent slow-loop oracle using rms::predict.orm()
  pred_fn1 <- slow_predictor(m1)
  for (i in 1:3) {
    slow_i <- slow_first_order_sops(
      pred_fn1,
      nd[i, , drop = FALSE],
      times = times,
      states = settings1$y_levels,
      absorb = settings1$absorb
    )
    expect_equal(unname(arr_compiled1[i, , ]), unname(slow_i), tolerance = 1e-13)
  }

  # Public sops() and avg_sops() work cleanly
  s1 <- sops(m1, newdata = nd, times = times, ci = FALSE)
  expect_true(all(is.finite(s1$estimate)))
  a1 <- avg_sops(m1, newdata = nd, times = times, ci = FALSE)
  expect_true(all(is.finite(a1$estimate)))

  # --- Second-order model with yde and absorbing state 4 ---
  m2 <- mostm(
    y ~ time + yprev + ypprev + tx,
    data = d,
    id_var = "id",
    time_var = "time",
    p_var = "yprev",
    p2_var = "ypprev",
    absorb = 4,
    engine = "orm",
    yde = ~ tx + yprev,
    ytrans = "all"
  )
  settings2 <- m2$settings

  plan2 <- mostr:::build_sop_plan(m2, nd, times = times, settings = settings2)
  arr_compiled2 <- mostr:::run_sop_plan(plan2, mostr:::model_gamma_matrix(m2))
  arr_streamed2 <- withr::with_options(
    list(mostr.execution_plan_max_bytes = 256L),
    mostr:::run_sop_streamed_order2(m2, nd, times = times, settings = settings2)
  )
  arr_pure_r2 <- withr::with_options(
    list(mostr.use_r_engine = TRUE),
    mostr:::soprob_markov_pure_r(m2, nd, times = times, settings = settings2)
  )

  expect_equal(arr_streamed2, arr_compiled2, tolerance = 1e-14)
  expect_equal(unname(arr_pure_r2), unname(arr_compiled2), tolerance = 1e-14)
  expect_identical(dimnames(arr_pure_r2)[2:3], dimnames(arr_compiled2)[2:3])

  pred_fn2 <- slow_predictor(m2)
  for (i in 1:3) {
    slow_i <- slow_second_order_sops(
      pred_fn2,
      nd[i, , drop = FALSE],
      times = times,
      states = settings2$y_levels,
      absorb = settings2$absorb
    )
    expect_equal(unname(arr_compiled2[i, , ]), unname(slow_i), tolerance = 1e-13)
  }
})

test_that("orm yde detects crossed thresholds consistently across compiled, streamed, and pure-R", {
  skip_on_cran() # The pass depends on the seed.
  d <- make_orm_yde_panel()
  m <- mostm(
    y ~ time + yprev + tx,
    data = d,
    id_var = "id",
    time_var = "time",
    p_var = "yprev",
    absorb = 4,
    engine = "orm",
    yde = ~ tx,
    ytrans = function(y) as.numeric(y)
  )
  # Choose a moderate tx that crosses cut-points (eta_2 > eta_1) without
  # saturating plogis() to 0 or 1.
  beta <- stats::coef(m$fit)
  tau_tx <- unname(beta[length(beta)])
  alpha_gap <- unname(beta[1L] - beta[2L])
  tx_cross <- sign(tau_tx) * (alpha_gap + 1.5) / abs(tau_tx)
  nd_extreme <- d[d$time == 1L, , drop = FALSE][1:2, , drop = FALSE]
  nd_extreme$tx <- c(0, tx_cross)

  expect_error(
    sops(m, newdata = nd_extreme, times = 1:3),
    class = "mostr_crossed_thresholds"
  )
  expect_error(
    withr::with_options(
      list(mostr.execution_plan_max_bytes = 64L),
      mostr:::run_sop_streamed_order1(m, nd_extreme, times = 1:3, settings = m$settings)
    ),
    class = "mostr_crossed_thresholds"
  )
  expect_error(
    withr::with_options(
      list(mostr.use_r_engine = TRUE),
      mostr:::soprob_markov_pure_r(m, nd_extreme, times = 1:3, settings = m$settings)
    ),
    class = "mostr_crossed_thresholds"
  )
})

test_that("get_effective_coef_map() is exact for orm yde and delta refuses orm yde", {
  skip_on_cran() # Covered by faster CRAN tests; avoids extra model fits.
  d <- make_orm_yde_panel()
  m_yde <- mostm(
    y ~ time + yprev + tx,
    data = d,
    id_var = "id",
    time_var = "time",
    p_var = "yprev",
    absorb = 4,
    engine = "orm",
    yde = ~ tx + zgrp,
    ytrans = function(y) cbind(y, y^2)
  )

  A <- mostr:::get_effective_coef_map(m_yde)
  Gamma <- mostr:::model_gamma_matrix(m_yde)
  beta <- stats::coef(m_yde$fit)
  expect_equal(as.numeric(A %*% beta), as.numeric(Gamma), tolerance = 1e-14)
  expect_identical(attr(A, "gamma_dim"), dim(Gamma))

  # Also check ytrans = "all"
  fit_all <- rms::orm(
    y ~ time + yprev + tx,
    yde = ~ tx,
    ytrans = "all",
    data = d,
    x = TRUE,
    y = TRUE
  )
  A_all <- mostr:::get_effective_coef_map(fit_all)
  expect_equal(
    as.numeric(A_all %*% stats::coef(fit_all)),
    as.numeric(mostr:::model_gamma_matrix(fit_all)),
    tolerance = 1e-14
  )

  # Delta validation refuses orm with yde and directs to mvn or bootstrap
  expect_error(
    mostr:::delta_validate_full_po_model(m_yde),
    regexp = "yde.*mvn.*bootstrap|proportional-odds"
  )
  s <- sops(m_yde, newdata = d[d$time == 1L, ][1:3, ], times = 1:3, ci = FALSE)
  expect_error(
    inferences(s, method = "delta"),
    regexp = "yde|proportional-odds"
  )
})

test_that("Ocens censored orm fits and missing fit$z are explicitly refused", {
  skip_on_cran() # The pass depends on the seed.
  d <- make_orm_yde_panel()
  yc <- rms::Ocens(d$y, ifelse(d$y == 4L, Inf, d$y))
  fit_cens <- rms::orm(yc ~ time + tx, data = d, x = TRUE, y = TRUE)

  expect_error(
    mostr:::validate_markov_model_orm(fit_cens),
    regexp = "Ocens|Censored"
  )
  expect_error(
    mostr:::robcov_orm(fit_cens, cluster = d$id),
    regexp = "Ocens|censored"
  )

  fit_no_z <- rms::orm(
    y ~ time + yprev + tx,
    yde = ~ tx,
    ytrans = function(y) as.numeric(y),
    data = d,
    x = TRUE,
    y = TRUE
  )
  fit_no_z$z <- NULL
  expect_error(
    mostr:::robcov_orm(fit_no_z, cluster = d$id),
    regexp = "fit\\$z|Y-dependent"
  )
})

test_that("markov_rms_model_frame() and markov_prepare_stored_data() respect secondary_formula", {
  d <- make_orm_yde_panel()
  d_na <- d
  d_na$zgrp[c(2L, 7L)] <- NA

  mf <- mostr:::markov_rms_model_frame(
    y ~ time + yprev + tx,
    data = d_na,
    dots = list(),
    secondary_formula = ~ tx + zgrp
  )
  expect_identical(nrow(mf), nrow(d_na) - 2L)
  expect_false(any(c("2", "7") %in% rownames(mf)))

  # markov_prepare_stored_data includes yde-only variable in required_variables
  stored <- mostr:::markov_prepare_stored_data(
    data = d,
    formula = y ~ time + yprev + tx,
    subset = NULL,
    fit_data = d,
    id_var = "id",
    time_var = "time",
    first_followup_time = 1,
    starting_profiles = TRUE,
    secondary_formula = ~ tx + zgrp
  )
  expect_true("zgrp" %in% stored$starting_profile_metadata$required_variables)
  expect_true("zgrp" %in% stored$starting_profile_metadata$predictor_variables)
})

test_that("mostm(engine = 'orm') with yde/ytrans works end-to-end across public workflows", {
  skip_on_cran() # The pass depends on the seed.
  d <- make_orm_yde_panel(n_id = 80L, n_times = 6L)
  nd <- d[d$time == 1L, , drop = FALSE][1:6, , drop = FALSE]
  times <- 1:4

  m <- mostm(
    y ~ rms::rcs(time, 3) + yprev + tx,
    data = d,
    id_var = "id",
    time_var = "time",
    p_var = "yprev",
    absorb = 4,
    engine = "orm",
    yde = ~ rms::rcs(time, 3) + tx + zgrp,
    ytrans = function(y) cbind(y, y^2)
  )

  # Point estimation across all public SOP, time-in-state, and comparison APIs
  s_ind <- sops(m, newdata = nd, times = times, ci = FALSE)
  expect_s3_class(s_ind, "markov_sops")
  expect_true(all(is.finite(s_ind$estimate)))

  s_avg <- avg_sops(m, newdata = nd, variables = list(tx = c(0, 1)), times = times, ci = FALSE)
  expect_s3_class(s_avg, "markov_avg_sops")
  expect_true(all(is.finite(s_avg$estimate)))

  st_ind <- state_time(m, newdata = nd, times = times, state_sets = list(good = 1:2, dead = 4), ci = FALSE)
  expect_s3_class(st_ind, "markov_state_time")
  expect_true(all(is.finite(st_ind$estimate)))

  st_avg <- avg_state_time(
    m,
    newdata = nd,
    variables = list(tx = c(0, 1)),
    times = times,
    state_sets = list(good = 1:2, dead = 4),
    ci = FALSE
  )
  expect_s3_class(st_avg, "markov_avg_state_time")
  expect_true(all(is.finite(st_avg$estimate)))

  cmp_ind <- comparisons(
    m,
    newdata = nd,
    variables = list(tx = c(0, 1)),
    times = times,
    state_sets = list(good = 1:2),
    ci = FALSE
  )
  expect_s3_class(cmp_ind, "markov_comparisons")
  expect_true(all(is.finite(cmp_ind$estimate)))

  cmp_avg <- avg_comparisons(
    m,
    newdata = nd,
    variables = list(tx = c(0, 1)),
    estimand = "time_in_state",
    times = times,
    state_sets = list(good = 1:2),
    ci = FALSE
  )
  expect_s3_class(cmp_avg, "markov_avg_comparisons")
  expect_true(all(is.finite(cmp_avg$estimate)))

  cmp_tb <- avg_comparisons(
    m,
    newdata = nd,
    variables = list(tx = c(0, 1)),
    estimand = "time_benefit",
    times = times,
    ci = FALSE
  )
  expect_s3_class(cmp_tb, "markov_avg_comparisons")
  expect_true(all(is.finite(cmp_tb$estimate)))

  # MVN inference: compiled Track 2 vs pure-R exact parity
  forbid_cpp <- function(...) stop("pure-R path must not call C++")
  mvn_sops_cpp <- inferences(s_avg, method = "mvn", n_draws = 12, seed = 42, return_draws = TRUE)
  mvn_sops_r <- withr::with_options(
    list(mostr.use_r_engine = TRUE),
    with_mocked_bindings(
      cpp_markov_update_draws = forbid_cpp,
      cpp_logits_to_probs_draws = forbid_cpp,
      cpp_reduce_sops_draws = forbid_cpp,
      inferences(s_avg, method = "mvn", n_draws = 12, seed = 42, return_draws = TRUE)
    )
  )
  expect_equal(
    mvn_sops_r[, c("estimate", "conf.low", "conf.high", "std.error")],
    mvn_sops_cpp[, c("estimate", "conf.low", "conf.high", "std.error")],
    tolerance = 1e-12
  )
  expect_equal(
    get_draws(mvn_sops_r)$draw,
    get_draws(mvn_sops_cpp)$draw,
    tolerance = 1e-12
  )

  mvn_cmp_cpp <- inferences(cmp_avg, method = "mvn", n_draws = 12, seed = 43)
  mvn_cmp_r <- withr::with_options(
    list(mostr.use_r_engine = TRUE),
    inferences(cmp_avg, method = "mvn", n_draws = 12, seed = 43)
  )
  expect_equal(
    mvn_cmp_r[, c("estimate", "conf.low", "conf.high", "std.error")],
    mvn_cmp_cpp[, c("estimate", "conf.low", "conf.high", "std.error")],
    tolerance = 1e-12
  )

  # Bootstrap inference refits the orm yde model cleanly
  m_simple <- mostm(
    y ~ time + yprev + tx,
    data = d,
    id_var = "id",
    time_var = "time",
    p_var = "yprev",
    absorb = 4,
    engine = "orm",
    yde = ~tx,
    ytrans = function(y) as.numeric(y)
  )
  avg_simple <- avg_sops(m_simple, variables = list(tx = c(0, 1)), times = 1:3, ci = FALSE)
  boot_res <- inferences(avg_simple, method = "bootstrap", n_draws = 4, seed = 99)
  expect_identical(attr(boot_res, "method"), "bootstrap")
  expect_equal(attr(boot_res, "n_successful"), 4L)
  expect_true(all(is.finite(boot_res$std.error)))

  # Analytical delta inference is refused across SOP, time, and comparison objects
  for (obj in list(s_ind, s_avg, st_avg, cmp_avg)) {
    expect_error(
      inferences(obj, method = "delta", vcov = "conditional"),
      regexp = "yde|proportional-odds",
      class = "mostr_error"
    )
  }
  expect_error(
    inferences(avg_simple, method = "delta"),
    regexp = "yde|proportional-odds",
    class = "mostr_error"
  )

  # plot_lp_difference() works cleanly on orm with yde and shows threshold-varying contrasts
  profile <- nd[1L, c("tx", "zgrp", "yprev"), drop = FALSE]
  p <- plot_lp_difference(
    m,
    newdata = profile,
    variables = list(tx = c(0, 1)),
    times = 1:4
  )
  expect_s3_class(p, "ggplot")
  expect_setequal(unique(p$data$threshold), c("eta1", "eta2", "eta3"))
  # Verify plotted differences match direct Gamma %*% X contrasts per threshold
  check_row <- p$data[p$data$time == 2 & as.character(p$data$previous_state) == "1", ]
  row0 <- data.frame(time = 2, yprev = factor(1, levels = 1:3), tx = 0, zgrp = profile$zgrp)
  row1 <- data.frame(time = 2, yprev = factor(1, levels = 1:3), tx = 1, zgrp = profile$zgrp)
  gamma <- mostr:::model_gamma_matrix(m$fit)
  x0 <- mostr:::model_design_matrix(m$fit, row0, include_intercept = TRUE)[, colnames(gamma), drop = FALSE]
  x1 <- mostr:::model_design_matrix(m$fit, row1, include_intercept = TRUE)[, colnames(gamma), drop = FALSE]
  expected_diff <- as.numeric(tcrossprod(x1 - x0, gamma))
  actual_diff <- check_row$estimate[match(c("eta1", "eta2", "eta3"), check_row$threshold)]
  expect_equal(actual_diff, expected_diff, tolerance = 1e-12)
  # Thresholds differ because tx is in yde
  expect_gt(max(abs(diff(actual_diff))), 1e-6)
})

test_that("mostm(engine = 'orm') refuses invalid yde/ytrans arguments and Ocens() upfront", {
  d <- data.frame(
    id = c(1L, 1L, 2L, 2L),
    time = c(1L, 2L, 1L, 2L),
    y = c(1L, 2L, 2L, 3L),
    yprev = factor(c(1L, 1L, 1L, 2L), levels = 1:3),
    tx = c(0L, 0L, 1L, 1L),
    zgrp = factor(c("low", "low", "high", "high"))
  )

  expect_error(
    mostm(y ~ time + yprev + tx, data = d, id_var = "id", absorb = 4, yde = ~tx),
    "`yde` and `ytrans` must be given together",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      y ~ time + yprev + tx,
      data = d,
      id_var = "id",
      absorb = 4,
      ytrans = function(y) as.numeric(y)
    ),
    "`yde` and `ytrans` must be given together",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      y ~ time + yprev + tx,
      data = d,
      id_var = "id",
      absorb = 4,
      yde = "tx",
      ytrans = function(y) as.numeric(y)
    ),
    "`yde` must be a one-sided formula",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      y ~ time + yprev + tx,
      data = d,
      id_var = "id",
      absorb = 4,
      yde = ~ factor(tx),
      ytrans = function(y) as.numeric(y)
    ),
    "converted to a factor inside the `yde` formula",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      y ~ time + yprev + tx,
      data = d,
      id_var = "id",
      absorb = 4,
      yde = ~ splines::ns(time, 2),
      ytrans = function(y) as.numeric(y)
    ),
    "evaluated again on the prediction rows",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      y ~ time + yprev + tx,
      data = d,
      id_var = "id",
      absorb = 4,
      yde = ~ cluster(id),
      ytrans = function(y) as.numeric(y)
    ),
    "does not support random effects",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      y ~ time + yprev + tx,
      data = d,
      id_var = "id",
      absorb = 4,
      yde = ~ strat(zgrp),
      ytrans = function(y) as.numeric(y)
    ),
    "in the `yde` formula",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      y ~ time + yprev + tx,
      data = d,
      id_var = "id",
      absorb = 4,
      yde = ~ offset(time),
      ytrans = function(y) as.numeric(y)
    ),
    "offset",
    class = "mostr_error"
  )
  expect_error(
    mostm(
      rms::Ocens(y, y) ~ time + yprev + tx,
      data = d,
      id_var = "id",
      absorb = 4
    ),
    "Ocens",
    class = "mostr_error"
  )
})
