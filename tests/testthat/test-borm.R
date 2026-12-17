# Comprehensive tests for Bayesian `mostm(engine = "borm")` (rmsb::borm)
# supporting PO, 1-column ytrans, multi-column ytrans, ytrans = "all",
# Order 1 & Order 2 Markov models, cluster(id) random intercepts, Track 2
# compiled vs pure-R vs readable slow-loop parity, crossed thresholds,
# backend = "stanli", and all upfront/model refusals.

make_borm_all_ytrans_fn <- function(ylevels = c("1", "2", "3", "4")) {
  force(ylevels)
  function(y) {
    kk <- length(ylevels)
    nn <- length(y)
    Z <- matrix(0L, nn, kk - 2L)
    colnames(Z) <- as.character(ylevels[3L:kk])
    e <- match(as.character(y), as.character(ylevels))
    use <- which(e > 2L)
    if (length(use)) {
      Z[cbind(use, e[use] - 2L)] <- 1L
    }
    Z
  }
}

make_borm_live_panel <- function(seed = 20261218L, n = 45L, times = 1:6) {
  tr <- sim_markov("violet", n = n, times = times, seed = seed)
  d <- prepare_markov_data(tr, absorb = 4)
  d <- d[order(d$id, d$time), , drop = FALSE]
  ypprev <- ave(
    as.integer(as.character(d$yprev)),
    d$id,
    FUN = function(v) c(v[1L], v[-length(v)])
  )
  d$y_ord <- ordered(d$y, levels = 1:4)
  d$yprev <- factor(d$yprev, levels = 1:3)
  d$ypprev <- factor(ypprev, levels = 1:3)
  rownames(d) <- NULL
  d
}

borm_has_rmsb2 <- function() {
  requireNamespace("rmsb", quietly = TRUE) &&
    exists("borm", envir = asNamespace("rmsb"), inherits = FALSE)
}

# ---- Fast CRAN-safe deterministic mock checks ----

test_that("borm mock fixtures match pure-R and slow-loop across PO, 1-col/multi-col/all ytrans, Order 1/2, and include_re", {
  skip_on_cran() # Slow; test-sops-native-borm-slow-loop.R checks borm vs slow-loop on CRAN.
  base_draws <- rbind(
    c(1.3, 0.2, -1.2, 0.35, 0.06, -0.50, -0.20),
    c(1.0, -0.1, -1.4, 0.15, 0.02, -0.40, -0.30),
    c(1.5, 0.4, -1.1, 0.55, 0.10, -0.65, -0.10)
  )
  colnames(base_draws) <- c("y>=2", "y>=3", "y>=4", "tx", "time", "yprev", "ypprev")
  gamma <- rbind(
    c(0.25, -0.30, 0.10),
    c(-0.15, 0.20, -0.05),
    c(0.05, -0.10, 0.35)
  )
  colnames(gamma) <- c("gamma[1]", "gamma[2]", "gamma[3]")

  profiles <- data.frame(
    id = c("p1", "p2", "p3"),
    time = 1,
    tx = c(0, 1, 1),
    yprev = factor(c(1, 2, 3), levels = 1:4),
    ypprev = factor(c(2, 1, 2), levels = 1:4),
    stringsAsFactors = FALSE
  )
  design_fn <- fake_borm_design(
    c("tx", "time", "yprev", "ypprev"),
    yde_columns = c("time", "tx")
  )
  design_1col <- fake_borm_design(
    c("tx", "time", "yprev", "ypprev"),
    yde_columns = "time"
  )

  yt_1 <- function(y) as.numeric(y) - 1
  yt_quad <- function(y) {
    yn <- as.numeric(y) - 1
    cbind(yn, yn^2)
  }
  yt_all <- make_borm_all_ytrans_fn(1:4)

  specs <- list(
    list(
      label = "Order 1 PO + RE",
      draws = base_draws,
      qyde = 0L,
      ytrans = NULL,
      design = design_1col,
      p2_var = NULL,
      include_re = TRUE
    ),
    list(
      label = "Order 1 1-col ytrans",
      draws = cbind(base_draws, "time * yt1" = c(0.04, -0.06, 0.08)),
      qyde = 1L,
      ytrans = yt_1,
      design = design_1col,
      p2_var = NULL,
      include_re = FALSE
    ),
    list(
      label = "Order 1 multi-col ytrans (q=2, m=2) + RE",
      draws = cbind(
        base_draws,
        "time * g1" = c(0.03, -0.04, 0.05),
        "tx * g1" = c(-0.05, 0.06, -0.03),
        "time * g2" = c(-0.01, 0.01, -0.02),
        "tx * g2" = c(0.02, -0.02, 0.01)
      ),
      qyde = 2L,
      ytrans = yt_quad,
      design = design_fn,
      p2_var = NULL,
      include_re = TRUE
    ),
    list(
      label = "Order 1 ytrans='all' (q=2, m=2)",
      draws = cbind(
        base_draws,
        "time * 3" = c(0.04, -0.05, 0.06),
        "tx * 3" = c(-0.08, 0.07, -0.04),
        "time * 4" = c(-0.02, 0.03, -0.01),
        "tx * 4" = c(0.05, -0.06, 0.03)
      ),
      qyde = 2L,
      ytrans = yt_all,
      design = design_fn,
      p2_var = NULL,
      include_re = FALSE
    ),
    list(
      label = "Order 2 multi-col ytrans + RE",
      draws = cbind(
        base_draws,
        "time * g1" = c(0.03, -0.04, 0.05),
        "tx * g1" = c(-0.05, 0.06, -0.03),
        "time * g2" = c(-0.01, 0.01, -0.02),
        "tx * g2" = c(0.02, -0.02, 0.01)
      ),
      qyde = 2L,
      ytrans = yt_quad,
      design = design_fn,
      p2_var = "ypprev",
      include_re = TRUE
    )
  )

  forbid_cpp <- function(...) stop("pure-R path must not call C++")
  times <- 1:3

  for (spec in specs) {
    local_mocked_bindings(borm_design_matrix = spec$design)
    model <- fake_borm(
      spec$draws,
      qyde = spec$qyde,
      ytrans = spec$ytrans,
      cluster = TRUE,
      gamma_draws = gamma,
      p2_var = spec$p2_var,
      absorb = 4L
    )
    model$fit$clusterInfo <- list(name = "id", cluster = profiles$id)

    res_cpp <- sops(
      model,
      newdata = profiles,
      times = times,
      include_re = spec$include_re,
      n_draws = NULL,
      return_draws = TRUE
    )
    res_r <- withr::with_options(
      list(mostr.use_r_engine = TRUE),
      with_mocked_bindings(
        cpp_blrm_probabilities = forbid_cpp,
        cpp_logits_to_probs_draws = forbid_cpp,
        cpp_markov_update_draws = forbid_cpp,
        cpp_markov_update_second_order_draws = forbid_cpp,
        cpp_reduce_sops_draws = forbid_cpp,
        sops(
          model,
          newdata = profiles,
          times = times,
          include_re = spec$include_re,
          n_draws = NULL,
          return_draws = TRUE
        )
      )
    )
    expect_equal(
      get_draws(res_r)$draw,
      get_draws(res_cpp)$draw,
      tolerance = 1e-12,
      info = paste(spec$label, "compiled vs pure-R")
    )

    # Independent slow-loop check for draw 2, profile 2
    d_idx <- 2L
    p_idx <- 2L
    cc <- model$fit$draws[d_idx, ]
    H <- if (spec$qyde > 0L) {
      mat <- spec$ytrans(1:4)
      if (!is.matrix(mat)) mat <- matrix(mat, ncol = 1L)
      mat[-1L, , drop = FALSE]
    }
    u_val <- if (spec$include_re) gamma[d_idx, p_idx] else 0
    step_fn <- function(row) {
      x <- spec$design(model, row, second = FALSE)
      lin <- sum(x[1L, ] * cc[colnames(x)]) + u_val
      yde_shift <- if (spec$qyde > 0L) {
        z <- as.numeric(spec$design(model, row, second = TRUE)[1L, ])
        tau_mat <- matrix(
          cc[seq.int(length(cc) - spec$qyde * ncol(H) + 1L, length(cc))],
          nrow = spec$qyde,
          ncol = ncol(H)
        )
        as.numeric(H %*% crossprod(tau_mat, z))
      } else {
        0
      }
      p <- stats::plogis(cc[1:3] + lin + yde_shift)
      -diff(c(1, p, 0))
    }
    slow_mat <- if (is.null(spec$p2_var)) {
      slow_first_order_sops(step_fn, profiles[p_idx, , drop = FALSE], times, 1:4, 4L)
    } else {
      slow_second_order_sops(step_fn, profiles[p_idx, , drop = FALSE], times, 1:4, 4L)
    }
    d_rows <- get_draws(res_cpp)
    d_rows <- d_rows[d_rows$draw_id == d_idx & d_rows$rowid == p_idx, ]
    actual_mat <- matrix(NA_real_, nrow = length(times), ncol = 4L)
    for (r in seq_len(nrow(d_rows))) {
      actual_mat[d_rows$time[r], as.integer(as.character(d_rows$state[r]))] <- d_rows$draw[r]
    }
    expect_equal(actual_mat, unname(slow_mat), tolerance = 1e-12, info = paste(spec$label, "vs slow loop"))
  }
})

test_that("borm multi-column yde crossed thresholds report crossing draws cleanly", {
  draws <- rbind(
    c(1.2, 0.1, -1.3, 0.30, 0.05, -0.50, 0.02, 0.01),
    c(1.2, 0.1, -1.3, 0.30, 0.05, -0.50, 0.10, 0.25),
    c(1.2, 0.1, -1.3, 0.30, 0.05, -0.50, 0.01, -0.01)
  )
  colnames(draws) <- c("y>=2", "y>=3", "y>=4", "tx", "time", "yprev", "time * g1", "time * g2")
  model <- fake_borm(
    draws,
    qyde = 1L,
    ytrans = function(y) {
      yn <- as.numeric(y) - 1
      cbind(yn, yn^2)
    },
    absorb = 4L
  )
  profiles <- data.frame(
    id = c("a", "b"),
    time = 1,
    tx = c(0, 1),
    yprev = factor(c(1, 2), levels = 1:4)
  )
  local_mocked_bindings(
    borm_design_matrix = fake_borm_design(c("tx", "time", "yprev"), yde_columns = "time")
  )
  # Draw 2 crosses at time 2: eta2 - eta1 = -1.1 + 2 * (0.10 * 1 + 0.25 * 3) = +0.60 > 0
  expect_error(
    sops(model, newdata = profiles, times = 1:2, n_draws = NULL),
    "cross for 2 of the 2 profiles at time 2 in 1 of the 3 posterior draws",
    class = "mostr_crossed_thresholds"
  )
  # Pure-R multi-column path reports the same crossing
  expect_error(
    withr::with_options(
      list(mostr.use_r_engine = TRUE),
      sops(model, newdata = profiles, times = 1:2, n_draws = NULL)
    ),
    "cross for 2 of the 2 profiles at time 2 in 1 of the 3 posterior draws",
    class = "mostr_crossed_thresholds"
  )
})

test_that("get_borm_gamma_draws() supports backend = 'stanli' via stanli::as_draws_array", {
  skip_on_cran() # Loading rmsb/rstan/stanli takes >2s; stanli is not on CRAN.
  skip_if_not_installed("rmsb")
  skip_if_not_installed("posterior")
  skip_if_not_installed("stanli")

  draws <- rbind(
    c(0.5, -0.5, 0.2),
    c(0.8, -0.8, -0.1),
    c(0.4, -0.6, 0.1)
  )
  colnames(draws) <- c("y>=2", "y>=3", "tx")
  model <- fake_borm(draws, cluster = TRUE)
  model$fit$backend <- "stanli"
  model$fit$clusterInfo <- list(name = "id", cluster = c("id10", "id2", "id10", "id2"))

  # Build a 3-iteration x 1-chain x 3-variable draws array matching stanli::as_draws_array()
  arr <- array(
    c(
      0.11, 0.12, 0.13, # beta[1] (ignored)
      1.01, 1.02, 1.03, # gamma[1] -> "id10"
      2.01, 2.02, 2.03  # gamma[2] -> "id2"
    ),
    dim = c(3L, 1L, 3L),
    dimnames = list(NULL, "chain:1", c("beta[1]", "gamma[1]", "gamma[2]"))
  )

  local_mocked_bindings(
    stanGet = function(fit) structure(list(), class = "mock_stanli_fit"),
    .package = "rmsb"
  )
  local_mocked_bindings(
    as_draws_array = function(x) arr,
    .package = "stanli"
  )

  got <- mostr:::get_borm_gamma_draws(model, c(3L, 1L))
  expect_identical(colnames(got), c("id10", "id2"))
  expect_equal(unname(got[, "id10"]), c(1.03, 1.01), tolerance = 1e-12)
  expect_equal(unname(got[, "id2"]), c(2.03, 2.01), tolerance = 1e-12)
})

test_that("borm upfront and model-level refusals reject every unsupported configuration", {
  d_min <- data.frame(
    id = c(1L, 1L, 2L, 2L),
    time = c(1L, 2L, 1L, 2L),
    y = c(1L, 2L, 2L, 3L),
    yprev = factor(c(1L, 1L, 1L, 2L), levels = 1:3),
    tx = c(0L, 0L, 1L, 1L)
  )

  # engine = "blrm" points to engine = "borm"
  expect_error(
    mostm(ordered(y) ~ time + tx + yprev, data = d_min, id_var = "id", absorb = 4, engine = "blrm"),
    "`engine = \"blrm\"` has been replaced by `engine = \"borm\"`",
    fixed = TRUE,
    class = "mostr_error"
  )
  # Raw blrm and borm objects are refused
  expect_error(
    sops(structure(list(), class = c("blrm", "orm")), times = 1:2),
    "`rmsb::blrm()` has been replaced by `rmsb::borm()`",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    sops(structure(list(), class = c("borm", "rmsb", "rms")), times = 1:2),
    "Refit this model with `mostm(engine = \"borm\")`",
    fixed = TRUE,
    class = "mostr_error"
  )

  # Model-level validation on fake borm objects (no rmsb needed)
  base_draws <- rbind(c(1.0, -0.5, 0.2), c(0.8, -0.7, 0.1))
  colnames(base_draws) <- c("y>=2", "y>=3", "tx")

  bad_family <- fake_borm(base_draws, family = "probit")
  expect_error(
    mostr:::validate_markov_model_borm(bad_family),
    regexp = "probit|logistic|link",
    class = "mostr_error"
  )

  cens_fit <- fake_borm(base_draws)
  cens_fit$fit$Ncens1 <- c(0L, 2L, 0L)
  expect_error(
    mostr:::validate_markov_model_borm(cens_fit),
    regexp = "Ocens|Censored",
    class = "mostr_error"
  )

  mix_fit <- fake_borm(base_draws)
  mix_fit$fit$use_mre <- TRUE
  expect_error(
    mostr:::validate_markov_model_borm(mix_fit),
    regexp = "mix_re",
    class = "mostr_error"
  )

  opt_fit <- fake_borm(base_draws)
  opt_fit$fit$draws <- NULL
  expect_error(
    mostr:::validate_markov_model_borm(opt_fit),
    "does not contain posterior draws",
    fixed = TRUE,
    class = "mostr_error"
  )

  # Upfront mostm(engine = "borm") refusals (need rmsb >= 2.0-0)
  skip_on_cran() # Loading rmsb/rstan takes a few seconds on cold start.
  skip_if_not(borm_has_rmsb2(), "rmsb (>= 2.0-0) with borm() is not available")

  d <- make_borm_live_panel(n = 20L, times = 1:4)
  d$w <- 1
  d$mre <- as.numeric(d$time > 1)

  sampler_stub <- function(...) stop("mostm() reached Stan sampler instead of refusing.")
  local_mocked_bindings(mostm_fit_borm = sampler_stub)

  expect_error(
    mostm(
      ordered(y) ~ time + tx + yprev,
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm",
      family = "probit"
    ),
    regexp = "probit|logistic|link",
    class = "mostr_error"
  )
  expect_error(
    mostm(
      rms::Ocens(y, y) ~ time + tx + yprev,
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm"
    ),
    regexp = "Ocens|Censored",
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ time + tx + yprev + mix_re(mre),
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm"
    ),
    "mix_re",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ time + tx + yprev + rms::cluster(id),
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm"
    ),
    "`rmsb::borm()` would fit",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ time + tx + yprev,
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm",
      method = "optimizing"
    ),
    "`method = \"optimizing\"` is not supported",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ time + tx + yprev,
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm",
      weights = w
    ),
    "`weights` is not available for `engine = \"borm\"`",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ time + tx + yprev,
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm",
      type = "HC1"
    ),
    "`type` and `cadjust`",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ time + tx + yprev,
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm",
      cadjust = FALSE
    ),
    "`type` and `cadjust`",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ time + tx + yprev,
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm",
      yde = ~time
    ),
    "`yde` and `ytrans` must be given together",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ time + tx + yprev,
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm",
      ytrans = function(y) as.numeric(y)
    ),
    "`yde` and `ytrans` must be given together",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ time + tx + yprev,
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm",
      yde = ~ factor(tx),
      ytrans = function(y) as.numeric(y)
    ),
    "converted to a factor inside the `yde` formula",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ time + tx + yprev,
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm",
      yde = ~ splines::ns(time, 2),
      ytrans = function(y) as.numeric(y)
    ),
    "evaluated again on the prediction rows",
    fixed = TRUE,
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ time + tx + yprev,
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm",
      yde = ~ cluster(id),
      ytrans = function(y) as.numeric(y)
    ),
    "not allowed in the `yde` formula",
    fixed = TRUE,
    class = "mostr_error"
  )
})

# ---- Live rmsb::borm() Stan integration tests (skip_on_cran) ----

test_that("live rmsb::borm() matches predict.borm (< 1e-13), pure-R, and slow-loop across PO, yde/ytrans, Order 2, and cluster(id)", {
  skip_on_cran() # Live Stan sampling; too slow for CRAN.
  skip_if_not(borm_has_rmsb2(), "rmsb (>= 2.0-0) with borm() is not available")

  d <- make_borm_live_panel(n = 45L, times = 1:6)
  nd <- d[d$time == 1L, , drop = FALSE][1:4, , drop = FALSE]
  nd_single <- nd[1L, , drop = FALSE]
  times <- 1:3
  draw_ids <- 1:5

  fit_borm_fast <- function(formula, ...) {
    suppressWarnings(mostm(
      formula,
      data = d,
      id_var = "id",
      absorb = 4,
      engine = "borm",
      iter = 120,
      warmup = 60,
      chains = 1,
      method = "sampling",
      loo = FALSE,
      refresh = 0,
      sampling.args = list(seed = 2026),
      ...
    ))
  }

  fits <- list(
    po = list(
      fit = fit_borm_fast(y_ord ~ time + tx + yprev),
      second_order = FALSE
    ),
    yde_1col = list(
      fit = fit_borm_fast(
        y_ord ~ time + tx + yprev,
        yde = ~time,
        ytrans = function(y) as.numeric(y)
      ),
      second_order = FALSE
    ),
    yde_multi_linear = list(
      fit = fit_borm_fast(
        y_ord ~ time + tx + yprev,
        yde = ~ time + tx,
        ytrans = function(y) {
          yn <- as.numeric(y)
          cbind(yn, yn^2)
        }
      ),
      second_order = FALSE
    ),
    yde_multi_rcs = list(
      fit = fit_borm_fast(
        y_ord ~ rms::rcs(time, 3) + tx + yprev,
        yde = ~ rms::rcs(time, 3) + tx,
        ytrans = function(y) {
          yn <- as.numeric(y)
          cbind(yn, yn^2)
        }
      ),
      second_order = FALSE
    ),
    yde_all = list(
      fit = fit_borm_fast(
        y_ord ~ time + tx + yprev,
        yde = ~tx,
        ytrans = "all"
      ),
      second_order = FALSE
    ),
    order2 = list(
      fit = fit_borm_fast(
        y_ord ~ time + tx + yprev + ypprev,
        p2_var = "ypprev"
      ),
      second_order = TRUE
    )
  )

  for (nm in names(fits)) {
    fit <- fits[[nm]]$fit
    second_order <- fits[[nm]]$second_order
    has_yde <- mostr:::borm_has_yde(fit)
    has_rcs_yde <- identical(nm, "yde_multi_rcs")

    # Exact single-step parity with rmsb::predict.borm(..., type = "fitted.ind").
    # Note: for `yde` fits, rmsb 2.0-0 supports `type = "fitted.ind"` only with
    # `posterior.summary = "mean"`, and `rmsb:::bormYdeZ()` recomputes spline
    # knots from `newdata`, so for `rcs()` in `yde` we compare on `d` (which
    # has the training knot quantiles) and verify 1-row constant-time knot
    # invariance against `d[1, ]`.
    if (!has_yde) {
      p_mostr <- mostr:::predict_borm_response_markov(fit, nd, draw_indices = draw_ids)
      p_rmsb <- stats::predict(
        fit$fit,
        newdata = nd,
        type = "fitted.ind",
        posterior.summary = "all",
        cint = FALSE
      )[draw_ids, , , drop = FALSE]
      expect_lt(
        max(abs(unname(p_mostr) - unname(p_rmsb))),
        1e-13,
        label = paste(nm, "multi-row parity with predict.borm")
      )

      p_mostr_1 <- mostr:::predict_borm_response_markov(fit, nd_single, draw_indices = draw_ids)
      p_rmsb_1 <- stats::predict(
        fit$fit,
        newdata = nd_single,
        type = "fitted.ind",
        posterior.summary = "all",
        cint = FALSE
      )[draw_ids, , , drop = FALSE]
      expect_lt(
        max(abs(unname(p_mostr_1) - unname(p_rmsb_1))),
        1e-13,
        label = paste(nm, "single-row parity with predict.borm")
      )
    } else if (!has_rcs_yde) {
      p_mostr_all <- mostr:::predict_borm_response_markov(fit, nd, draw_indices = NULL)
      p_mostr_mean <- apply(p_mostr_all, c(2L, 3L), mean)
      p_rmsb_mean <- unname(stats::predict(
        fit$fit,
        newdata = nd,
        type = "fitted.ind",
        posterior.summary = "mean",
        cint = FALSE
      ))
      expect_lt(
        max(abs(unname(p_mostr_mean) - p_rmsb_mean)),
        1e-13,
        label = paste(nm, "posterior-mean parity with predict.borm")
      )

      # Single-row slice matches row 1 of multi-row prediction
      p_mostr_1 <- mostr:::predict_borm_response_markov(
        fit,
        nd_single,
        draw_indices = NULL
      )
      expect_lt(
        max(abs(unname(p_mostr_1[, 1L, ]) - unname(p_mostr_all[, 1L, ]))),
        1e-14,
        label = paste(nm, "single-row parity")
      )
    } else {
      # rmsb 2.0-0's internal bormYdeZ() errors on rcs() inside yde when
      # calling predict.borm(newdata = ...), so verify mostr's design matrices
      # reproduce the exact training X and Z matrices stored by rmsb::borm()
      # and preserve knots on a 1-row constant-time slice.
      X_rebuilt <- mostr:::borm_design_matrix(fit, d, second = FALSE)
      Z_rebuilt <- mostr:::borm_design_matrix(fit, d, second = TRUE)
      expect_lt(
        max(abs(unname(X_rebuilt) - unname(fit$fit$x))),
        1e-13,
        label = paste(nm, "rebuilt X matches fit$x")
      )
      expect_lt(
        max(abs(unname(Z_rebuilt) - unname(fit$fit$z))),
        1e-13,
        label = paste(nm, "rebuilt Z matches fit$z")
      )
      p_mostr_all <- mostr:::predict_borm_response_markov(fit, d, draw_indices = NULL)
      p_mostr_1 <- mostr:::predict_borm_response_markov(
        fit,
        d[1L, , drop = FALSE],
        draw_indices = NULL
      )
      expect_lt(
        max(abs(unname(p_mostr_1[, 1L, ]) - unname(p_mostr_all[, 1L, ]))),
        1e-14,
        label = paste(nm, "single-row knot-preserving parity")
      )
    }

    # Compiled Track 2 vs pure-R parity
    s_cpp <- sops(fit, newdata = nd, times = times, n_draws = 5, seed = 11, return_draws = TRUE)
    s_r <- withr::with_options(
      list(mostr.use_r_engine = TRUE),
      sops(fit, newdata = nd, times = times, n_draws = 5, seed = 11, return_draws = TRUE)
    )
    expect_equal(
      get_draws(s_r)$draw,
      get_draws(s_cpp)$draw,
      tolerance = 1e-12,
      info = paste(nm, "Track 2 compiled vs pure-R")
    )

    # Independent slow-loop check for the first selected draw and profile 1
    first_draw <- attr(s_cpp, "draw_ids")[1L]
    pred_fn <- if (!has_yde) {
      function(row) {
        all_p <- stats::predict(
          fit$fit,
          newdata = row,
          type = "fitted.ind",
          posterior.summary = "all",
          cint = FALSE
        )
        as.numeric(all_p[first_draw, 1L, ])
      }
    } else if (!has_rcs_yde) {
      fit_1draw <- fit$fit
      fit_1draw$draws <- fit$fit$draws[first_draw, , drop = FALSE]
      function(row) {
        as.numeric(stats::predict(
          fit_1draw,
          newdata = row,
          type = "fitted.ind",
          posterior.summary = "mean",
          cint = FALSE
        ))
      }
    } else {
      function(row) {
        as.numeric(mostr:::predict_borm_response_impl(
          fit,
          newdata = row,
          draw_indices = first_draw,
          use_native = FALSE
        )[1L, 1L, ])
      }
    }
    slow_mat <- if (second_order) {
      slow_second_order_sops(pred_fn, nd[1L, , drop = FALSE], times, 1:4, 4L)
    } else {
      slow_first_order_sops(pred_fn, nd[1L, , drop = FALSE], times, 1:4, 4L)
    }
    d_rows <- get_draws(s_cpp)
    d_rows <- d_rows[d_rows$draw_id == first_draw & d_rows$rowid == 1L, ]
    actual_mat <- matrix(NA_real_, nrow = length(times), ncol = 4L)
    for (r in seq_len(nrow(d_rows))) {
      actual_mat[d_rows$time[r], as.integer(as.character(d_rows$state[r]))] <- d_rows$draw[r]
    }
    expect_equal(actual_mat, unname(slow_mat), tolerance = 1e-12, info = paste(nm, "vs slow loop"))
  }

  # plot_lp_difference() works cleanly on a live borm fit with multi-col yde + rcs()
  p_lp <- plot_lp_difference(
    fits$yde_multi_rcs$fit,
    newdata = nd[1L, c("tx", "yprev"), drop = FALSE],
    variables = list(tx = c(0, 1)),
    times = 1:4
  )
  expect_s3_class(p_lp, "ggplot")
  expect_setequal(unique(p_lp$data$threshold), c("eta1", "eta2", "eta3"))

  # Live cluster(id) + include_re = TRUE parity (compiled vs pure-R vs slow-loop)
  assign("cluster", function(x) x, envir = globalenv())
  withr::defer(rm("cluster", envir = globalenv()))
  fit_re <- fit_borm_fast(y_ord ~ time + tx + yprev + cluster(id))

  s_re_cpp <- sops(
    fit_re,
    newdata = nd,
    times = times,
    include_re = TRUE,
    n_draws = 5,
    seed = 21,
    return_draws = TRUE
  )
  s_re_r <- withr::with_options(
    list(mostr.use_r_engine = TRUE),
    sops(
      fit_re,
      newdata = nd,
      times = times,
      include_re = TRUE,
      n_draws = 5,
      seed = 21,
      return_draws = TRUE
    )
  )
  expect_equal(
    get_draws(s_re_r)$draw,
    get_draws(s_re_cpp)$draw,
    tolerance = 1e-12
  )
  avg_re <- avg_sops(
    fit_re,
    newdata = nd,
    variables = list(tx = c(0, 1)),
    times = times,
    include_re = TRUE,
    n_draws = 5,
    seed = 21
  )
  expect_s3_class(avg_re, "markov_avg_sops")
  expect_true(all(is.finite(avg_re$estimate)))
})

test_that("live rmsb::borm() with backend = 'stanli' supports cluster(id) + include_re = TRUE", {
  skip_on_cran() # Live Stan sampling; too slow for CRAN.
  skip_if_not(borm_has_rmsb2(), "rmsb (>= 2.0-0) with borm() is not available")
  skip_if_not_installed("stanli")
  supported_backends <- tryCatch(eval(formals(rmsb::borm)$backend), error = function(e) character())
  skip_if_not(
    "stanli" %in% supported_backends,
    "installed rmsb::borm() does not yet support backend = 'stanli'"
  )

  d <- make_borm_live_panel(n = 35L, times = 1:5)
  nd <- d[d$time == 1L, , drop = FALSE][1:4, , drop = FALSE]

  assign("cluster", function(x) x, envir = globalenv())
  withr::defer(rm("cluster", envir = globalenv()))

  fit_stanli <- suppressWarnings(mostm(
    y_ord ~ time + tx + yprev + cluster(id),
    data = d,
    id_var = "id",
    absorb = 4,
    engine = "borm",
    backend = "stanli",
    iter = 200,
    warmup = 100,
    chains = 1,
    method = "sampling",
    loo = FALSE,
    refresh = 0,
    sampling.args = list(seed = 2026)
  ))

  s_cpp <- sops(
    fit_stanli,
    newdata = nd,
    times = 1:3,
    include_re = TRUE,
    n_draws = 5,
    seed = 7,
    return_draws = TRUE
  )
  s_r <- withr::with_options(
    list(mostr.use_r_engine = TRUE),
    sops(
      fit_stanli,
      newdata = nd,
      times = 1:3,
      include_re = TRUE,
      n_draws = 5,
      seed = 7,
      return_draws = TRUE
    )
  )
  expect_true(all(is.finite(s_cpp$estimate)))
  expect_equal(get_draws(s_r)$draw, get_draws(s_cpp)$draw, tolerance = 1e-12)
})
