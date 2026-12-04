# A `non_po` / `s()` fit with `engine = "mostr"` measures its intercepts from
# an anchor threshold `kmid`, set by the median state of the data it was fitted
# to. A bootstrap refit keeps the full fit's design (`spec_override`), so it
# must also keep the full fit's anchor. A resample whose median state differs
# from the full data's must still be fitted and read with the full fit's
# anchor; otherwise every intercept moves by one threshold gap and the non_po
# slopes land on the wrong threshold.

# Five states whose cumulative frequency at state 2 is 0.497, so about half of
# the resamples have their median at state 2 instead of 3 and their own anchor
# would be 1 instead of 2.
sim_anchor_data <- function(n_pat = 60, times = 1:5, K = 5, seed = 19) {
  withr::local_seed(seed)
  d <- expand.grid(time = times, id = seq_len(n_pat))[, 2:1]
  d$tx <- as.integer(d$id > n_pat / 2)
  d$age <- stats::rnorm(n_pat, 60, 10)[d$id]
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
        0.02 * (d$age[r] - 60) +
        d$tx[r] * seq(-0.8, 0.8, length.out = M) * 0.5 - 0.3 * d$tx[r]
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

# Data of one bootstrap draw with each drawn patient given a new id, as the
# bootstrap refits it.
materialise_draw <- function(data, unique_ids, sampled_pos) {
  ids <- unique_ids[sampled_pos]
  out <- lapply(seq_along(ids), function(i) {
    rows <- data[as.character(data$id) == as.character(ids[i]), , drop = FALSE]
    rows$id <- i
    rows
  })
  do.call(rbind, out)
}

draw_kmids <- function(data, unique_ids, sampled_pos) {
  vapply(seq_len(ncol(sampled_pos)), function(b) {
    bd <- materialise_draw(data, unique_ids, sampled_pos[, b])
    mostr_recode_y(bd$y)$kmid
  }, integer(1))
}

test_that("non_po bootstrap refits agree between the batch and R paths when the median state flips", {
  skip_on_cran() # The flip of the median state depends on the seed.
  d <- sim_anchor_data()
  fit <- mostm(y ~ yprev + time + tx, non_po = ~tx, data = d, id_var = "id")
  expect_identical(fit$nonpo_spec$kmid, 2L)

  n_draws <- 8L
  rd <- markov_model_refit_data(fit)
  samp <- withr::with_seed(42L, bootstrap_sample_matrix(rd, "id", n_draws))
  kmids <- draw_kmids(rd, samp$unique_ids, samp$sampled_pos)
  # Without a flipped draw the comparison below could not catch the bug.
  expect_true(any(kmids != fit$nonpo_spec$kmid))
  expect_true(any(kmids == fit$nonpo_spec$kmid))

  batch <- withr::with_options(
    list(mostr.fast_path = TRUE),
    withr::with_seed(42L, bootstrap_model_coefs(fit, n_draws = n_draws))
  )
  r_path <- withr::with_options(
    list(mostr.fast_path = FALSE),
    withr::with_seed(42L, bootstrap_model_coefs(fit, n_draws = n_draws))
  )
  expect_equal(r_path, batch, tolerance = 1e-6)

  # The public SOP bootstrap reaches the same R refit when the batch path is
  # switched off.
  s <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:3)
  sop_batch <- withr::with_options(
    list(mostr.sop_bootstrap_batch = TRUE),
    inferences(s, method = "bootstrap", n_draws = n_draws, seed = 42L, workers = 1L)
  )
  sop_r <- withr::with_options(
    list(mostr.sop_bootstrap_batch = FALSE),
    inferences(s, method = "bootstrap", n_draws = n_draws, seed = 42L, workers = 1L)
  )
  expect_equal(sop_r$std.error, sop_batch$std.error, tolerance = 1e-6)
  expect_equal(sop_r$conf.low, sop_batch$conf.low, tolerance = 1e-6)
})

test_that("an R-path non_po refit of a flipped resample equals mostm() on that resample", {
  skip_on_cran() # The flip of the median state depends on the seed.
  d <- sim_anchor_data()
  fit <- mostm(y ~ yprev + time + tx, non_po = ~tx, data = d, id_var = "id")

  n_draws <- 8L
  rd <- markov_model_refit_data(fit)
  samp <- withr::with_seed(42L, bootstrap_sample_matrix(rd, "id", n_draws))
  kmids <- draw_kmids(rd, samp$unique_ids, samp$sampled_pos)
  b <- which(kmids != fit$nonpo_spec$kmid)[1L]
  expect_false(is.na(b))

  r_path <- withr::with_options(
    list(mostr.fast_path = FALSE),
    withr::with_seed(42L, bootstrap_model_coefs(fit, n_draws = n_draws))
  )
  # The bootstrap fixes the smoothing parameters at the full fit's values.
  bd <- materialise_draw(rd, samp$unique_ids, samp$sampled_pos[, b])
  direct <- mostm(
    y ~ yprev + time + tx,
    non_po = ~tx,
    non_po_sp = fit$sp,
    data = bd,
    id_var = "id"
  )
  refit <- unlist(r_path[b, names(coef(fit))])
  # The intercepts `y>=k` mean the same whichever threshold anchors the fit.
  ints <- grep("^y>=", names(coef(fit)), value = TRUE)
  expect_equal(refit[ints], coef(direct)[ints], tolerance = 1e-5)
  # The location slope `tx` is the effect at the anchor threshold, which is the
  # full fit's for the refit and the resample's own for `direct`, so compare
  # the fitted cumulative log-odds at every threshold instead.
  expect_equal(
    mostr_nonpo_predict_eta(fit, newdata = bd, theta = refit),
    mostr_nonpo_predict_eta(direct, newdata = bd),
    tolerance = 1e-5
  )
})

test_that("second-order non_po SOP bootstrap draws equal mostm() refits under default options", {
  skip_on_cran() # The flip of the median state depends on the seed.
  d <- sim_anchor_data()
  d <- d[order(d$id, d$time), ]
  d$yprev2 <- stats::ave(
    as.integer(as.character(d$yprev)),
    d$id,
    FUN = function(x) c(x[1L], x[-length(x)])
  )
  d$yprev2 <- factor(d$yprev2, levels = levels(d$yprev))
  fit_fn <- function(data, ...) {
    mostm(
      y ~ yprev + yprev2 + time + tx,
      non_po = ~tx,
      p2_var = "yprev2",
      data = data,
      id_var = "id",
      ...
    )
  }
  fit <- fit_fn(d)
  expect_identical(fit$nonpo_spec$kmid, 2L)

  n_draws <- 6L
  s <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:3)
  res <- inferences(s, method = "bootstrap", n_draws = n_draws, seed = 3L, workers = 1L)
  draws <- attr(res, "draws")

  rd <- stored_refit_bootstrap_data(res, fit)
  samp <- withr::with_seed(3L, bootstrap_sample_matrix(rd, "id", n_draws))
  kmids <- draw_kmids(rd, samp$unique_ids, samp$sampled_pos)
  expect_true(any(kmids != fit$nonpo_spec$kmid))

  for (b in which(kmids != fit$nonpo_spec$kmid)) {
    bd <- materialise_draw(rd, samp$unique_ids, samp$sampled_pos[, b])
    direct <- fit_fn(bd, non_po_sp = fit$sp)
    direct_sops <- as.data.frame(
      avg_sops(direct, variables = list(tx = c(0, 1)), times = 1:3)
    )
    both <- merge(
      direct_sops,
      draws[draws$draw_id == b, ],
      by = c("time", "state", "tx")
    )
    expect_identical(nrow(both), nrow(direct_sops))
    expect_equal(both$estimate.y, both$estimate.x, tolerance = 1e-5)
  }
})

test_that("s() takes k and sp from variables in the caller's environment", {
  d <- sim_anchor_data(n_pat = 40, times = 1:4, K = 4, seed = 21)
  kk <- 4
  spv <- 1
  by_variable <- mostm(
    y ~ yprev + s(time, k = kk) + tx,
    non_po = ~ s(time, k = kk, sp = spv),
    data = d,
    id_var = "id"
  )
  by_value <- mostm(
    y ~ yprev + s(time, k = 4) + tx,
    non_po = ~ s(time, k = 4, sp = 1),
    data = d,
    id_var = "id"
  )
  # The coefficient names repeat the `s()` call as written, so compare values.
  expect_equal(unname(coef(by_variable)), unname(coef(by_value)))
  expect_identical(nrow(by_variable$x), nrow(d))
})
