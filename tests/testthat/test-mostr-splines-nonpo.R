# Comprehensive zero-rms tests for `engine = "mostr"` penalized splines `s()`
# and guaranteed non-crossing log-spacing `non_po = ~ ...`.

make_nonpo_synthetic_step <- function(
  n_patients = 220L,
  times = 1:5,
  step_gap = 2L,
  step_size = 1.3,
  seed = 9101L
) {
  withr::with_seed(seed, {
    d <- expand.grid(id = seq_len(n_patients), time = times)
    d <- d[order(d$id, d$time), , drop = FALSE]
    rownames(d) <- NULL
    d$tx <- as.integer(d$id > (n_patients %/% 2L))
    d$age <- stats::rnorm(n_patients, 60, 10)[d$id]
    d$grp <- factor(rep(c("A", "B", "C"), length.out = n_patients))[d$id]
    # Simulate clean 1st-order transitions across 6 states (state 6 absorbing)
    K <- 6L
    M <- 5L
    G <- 4L
    kmid <- 3L
    y_out <- integer(nrow(d))
    yp_out <- integer(nrow(d))
    row_i <- 0L
    for (pid in seq_len(n_patients)) {
      cur <- sample(1:5, 1L)
      tx_p <- as.integer(pid > (n_patients %/% 2L))
      for (tt in times) {
        row_i <- row_i + 1L
        yp_out[row_i] <- cur
        if (cur == K) {
          y_out[row_i] <- K
          next
        }
        eta_mid <- -1.2 + 0.55 * cur - 0.12 * tt - 0.5 * tx_p
        u <- rep(-0.15, G)
        u[step_gap] <- u[step_gap] + step_size * tx_p
        Delta <- exp(u)
        eta <- numeric(M)
        eta[kmid] <- eta_mid
        for (m in seq(kmid - 1L, 1L, by = -1L)) eta[m] <- eta[m + 1L] + Delta[m]
        for (m in seq(kmid + 1L, M, by = 1L)) eta[m] <- eta[m - 1L] - Delta[m - 1L]
        cp <- stats::plogis(eta)
        probs <- c(1 - cp[1L], cp[1:(M - 1L)] - cp[2:M], cp[M])
        cur <- sample.int(K, 1L, prob = pmax(probs, 0))
        y_out[row_i] <- cur
      }
    }
    d$y <- ordered(y_out, levels = seq_len(K))
    d$yprev <- factor(yp_out, levels = seq_len(K))
    # Drop transitions out of absorbing state 6
    d <- d[as.integer(as.character(d$yprev)) < K, , drop = FALSE]
    d$yprev <- droplevels(d$yprev)
    rownames(d) <- NULL
    d
  })
}

make_large_k_data <- function(n_patients = 160L, K = 25L, times = 1:4, seed = 9102L) {
  withr::with_seed(seed, {
    d <- expand.grid(id = seq_len(n_patients), time = times)
    d <- d[order(d$id, d$time), , drop = FALSE]
    d$tx <- as.integer(d$id > (n_patients %/% 2L))
    d$yprev <- sample.int(K - 1L, nrow(d), replace = TRUE)
    # Latent continuous variable discretized into K states so every state occurs
    # at least once with smooth state-axis non-PO tilt.
    z <- 0.35 * (d$yprev - K / 2) - 0.4 * d$tx + 0.1 * d$time +
      stats::rlogis(nrow(d), scale = 1 + 0.35 * d$tx)
    brks <- stats::quantile(z, probs = seq(0, 1, length.out = K + 1L))
    brks[1L] <- -Inf
    brks[K + 1L] <- Inf
    d$y <- ordered(as.integer(cut(z, breaks = brks, labels = FALSE)), levels = seq_len(K))
    rownames(d) <- NULL
    d
  })
}

test_that("s() is not exported and never masks mgcv::s or brms::s", {
  expect_false("s" %in% getNamespaceExports("mostr"))
  expect_false(exists("s", envir = asNamespace("mostr"), inherits = FALSE))
})

test_that("guardrail errors catch invalid s(), non_po, and delta usage cleanly", {
  skip_on_cran() # Uses sim_markov() data and fits a non_po spline model (> 0.5s).
  traj <- sim_markov("actt2", n_patients = 50, times = 1:5, seed = 9001)
  md <- prepare_markov_data(traj, absorb = 8)
  md$grp <- factor(ifelse(md$tx == 1, "B", "A"))

  # Binary numeric or factor inside s() in main formula
  expect_error(
    mostm(ordered(y) ~ yprev + s(tx) + time, data = md, id_var = "id", absorb = "8"),
    "at least 3 distinct values",
    class = "mostr_error"
  )
  expect_error(
    mostm(ordered(y) ~ yprev + s(grp) + time, data = md, id_var = "id", absorb = "8"),
    "must be numeric",
    class = "mostr_error"
  )

  # Qualified s() rejected (parsed via as.formula to avoid static namespace import check)
  expect_error(
    mostm(
      stats::as.formula("ordered(y) ~ yprev + mgcv::s(time) + tx"),
      data = md,
      id_var = "id",
      absorb = "8"
    ),
    "bare `s\\(\\.\\.\\.\\)`",
    class = "mostr_error"
  )

  # non_po variable not in formula
  md$extra <- seq_len(nrow(md))
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      non_po = ~ extra,
      data = md,
      id_var = "id",
      absorb = "8"
    ),
    "Every variable in `non_po` must also appear",
    class = "mostr_error"
  )

  # Two-sided non_po formula rejected
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      non_po = y ~ tx,
      data = md,
      id_var = "id",
      absorb = "8"
    ),
    "one-sided formula",
    class = "mostr_error"
  )

  # non_po or s() refused on non-mostr engines
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      non_po = ~ tx,
      engine = "vglm",
      data = md,
      id_var = "id",
      absorb = "8"
    ),
    "only supported for `engine = \"mostr\"`",
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ yprev + s(time) + tx,
      engine = "vglm",
      data = md,
      id_var = "id",
      absorb = "8"
    ),
    "only supported for `engine = \"mostr\"`",
    class = "mostr_error"
  )
  if (requireNamespace("rms", quietly = TRUE)) {
    expect_error(
      mostm(
        ordered(y) ~ yprev + time + tx,
        non_po = ~ tx,
        engine = "orm",
        data = md,
        id_var = "id",
        absorb = "8"
      ),
      "only supported for `engine = \"mostr\"`",
      class = "mostr_error"
    )
  }

  # Binary outcome (K = 2, G = 0) refuses non_po cleanly
  md_bin <- md
  md_bin$y_bin <- ordered(ifelse(as.integer(as.character(md_bin$y)) >= 5L, 2L, 1L))
  expect_error(
    mostm(y_bin ~ yprev + time + tx, non_po = ~ tx, data = md_bin, id_var = "id"),
    "at least 3 observed outcome states",
    class = "mostr_error"
  )

  # method = "delta" refused on mostr_fit (both pure PO and non-PO)
  fit_npo <- mostm(
    ordered(y) ~ yprev + s(time, k = 4, sp = 10) + tx,
    non_po = ~ tx,
    non_po_sp = 10,
    data = md,
    id_var = "id",
    absorb = "8"
  )
  s_avg <- avg_sops(fit_npo, variables = list(tx = c(0, 1)), times = 1:5)
  expect_error(
    inferences(s_avg, method = "delta"),
    class = "mostr_delta_unsupported_engine"
  )
})

test_that("Option A syntax works across s(), tx * s(time), non_po variants, large K, and fixed sp", {
  skip_on_cran() # Fits multiple penalized models; fast subset tested separately on CRAN.

  traj <- sim_markov("actt2", n_patients = 300, times = 1:10, seed = 101)
  md <- prepare_markov_data(traj, absorb = 8)

  # 1. s(time) + tx * s(time) in formula (no non_po)
  f_s <- mostm(
    ordered(y) ~ yprev + tx * s(time),
    data = md,
    id_var = "id",
    absorb = "8"
  )
  expect_s3_class(f_s, "mostr_fit")
  expect_true(mostr:::mostr_is_nonpo_fit(f_s))
  expect_true(all(is.finite(stats::coef(f_s))))
  expect_true(all(diag(stats::vcov(f_s)) > 0))
  expect_true(any(grepl("s\\(time\\)", f_s$smooth_summary$term)))
  expect_true(any(grepl("tx:s\\(time\\)", f_s$smooth_summary$term)))

  # 2. non_po = ~ tx, ~ tx + time, ~ tx + s(time)
  f_tx <- mostm(ordered(y) ~ yprev + s(time) + tx, non_po = ~ tx, data = md, id_var = "id", absorb = "8")
  f_tx_t <- mostm(ordered(y) ~ yprev + s(time) + tx, non_po = ~ tx + time, data = md, id_var = "id", absorb = "8")
  f_2d <- mostm(ordered(y) ~ yprev + s(time) + tx, non_po = ~ tx + s(time), data = md, id_var = "id", absorb = "8")
  expect_identical(ncol(f_tx$nonpo_spec$term_B_list[[1L]]), 6L) # G = 6 <= 10 -> I_6
  expect_identical(ncol(f_2d$nonpo_spec$term_B_list[[2L]]), 5L) # default k_state = min(6, 5) = 5

  # 3. Option A overrides: s(tx, k = 5), s(time, k = c(6, 4)), s(time, k = c(1, 3)), s(tx, k = 1)
  f_opt <- mostm(
    ordered(y) ~ yprev + s(time, k = 6) + tx,
    non_po = ~ s(tx, k = 5) + s(time, k = c(6, 4)),
    data = md,
    id_var = "id",
    absorb = "8"
  )
  expect_identical(ncol(f_opt$nonpo_spec$term_B_list[[1L]]), 5L)
  expect_identical(f_opt$nonpo_spec$term_z_len[2L], 6L)
  expect_identical(ncol(f_opt$nonpo_spec$term_B_list[[2L]]), 4L)

  f_lin3 <- mostm(
    ordered(y) ~ yprev + s(time) + tx,
    non_po = ~ s(tx, k = 1) + s(time, k = c(1, 3)),
    data = md,
    id_var = "id",
    absorb = "8"
  )
  expect_identical(ncol(f_lin3$nonpo_spec$term_B_list[[1L]]), 1L) # exact 1-df tilt
  expect_equal(f_lin3$nonpo_spec$term_B_list[[1L]], matrix(1, nrow = 6L, ncol = 1L))
  expect_identical(f_lin3$nonpo_spec$term_z_len[2L], 1L) # linear in time
  expect_identical(ncol(f_lin3$nonpo_spec$term_B_list[[2L]]), 3L) # 3 eigenfunctions

  # 4. Fixed sp inside s(...) and non_po_sp
  f_fix <- mostm(
    ordered(y) ~ yprev + s(time, k = 5, sp = 25) + tx,
    non_po = ~ tx + s(time, k = c(4, 3), sp = c(10, 20)),
    non_po_sp = 50,
    data = md,
    id_var = "id",
    absorb = "8"
  )
  expect_true(all(f_fix$smooth_summary$method == "fixed"))
  expect_equal(sort(f_fix$sp), sort(c(25, 50, 20, 10)), tolerance = 1e-12)

  # 5. print() and summary() display edf/max_k, sp, and phi cleanly
  p_txt <- utils::capture.output(print(f_2d))
  expect_true(any(grepl("Smooth and non-PO terms", p_txt)))
  expect_true(any(grepl("Quasi-REML", p_txt)))
  s_txt <- utils::capture.output(print(summary(f_2d)))
  expect_true(any(grepl("edf / max_k", s_txt)))
  expect_true(any(grepl("Wood-unconditional", s_txt)))

  # 6. Large K (K = 25, G = 23): automatic compression k_state = min(23, 10) = 10
  d_big <- make_large_k_data(n_patients = 150L, K = 25L, times = 1:4, seed = 9003L)
  f_big <- mostm(
    y ~ yprev + time + tx,
    non_po = ~ tx,
    data = d_big,
    id_var = "id",
    absorb = "25"
  )
  expect_identical(f_big$nonpo_spec$G, 23L)
  expect_identical(ncol(f_big$nonpo_spec$term_B_list[[1L]]), 10L)
  probs_big <- stats::predict(f_big, newdata = d_big[1:10, ], type = "fitted.ind")
  expect_true(all(probs_big >= 0 & probs_big <= 1))
  expect_equal(unname(rowSums(probs_big)), rep(1, 10L), tolerance = 1e-13)
})

test_that("guaranteed non-crossing holds under extreme extrapolation and wild MVN draws", {
  skip_on_cran() # The pass depends on the seed (sim_markov + MVN draws, > 0.8s).
  traj <- sim_markov("violet", n_patients = 80, times = 1:5, seed = 9004)
  md <- prepare_markov_data(traj, absorb = 4)

  fit <- mostm(
    ordered(y) ~ yprev + s(time, k = 4, sp = 5) + tx,
    non_po = ~ tx + s(time, k = c(4, 2), sp = c(5, 5)),
    non_po_sp = 5,
    data = md,
    id_var = "id",
    absorb = "4"
  )

  # Extreme extrapolation far outside training range (time = -50 and +200, tx = 50)
  nd_ext <- md[1:4, ]
  nd_ext$time <- c(-50, 0, 50, 200)
  nd_ext$tx <- c(-20, 0, 10, 50)
  eta_ext <- stats::predict(fit, newdata = nd_ext, type = "lp")
  probs_ext <- stats::predict(fit, newdata = nd_ext, type = "fitted.ind")
  expect_true(all(is.finite(eta_ext)))
  expect_true(all(t(apply(eta_ext, 1L, diff)) <= 1e-12))
  expect_true(all(probs_ext >= 0 & probs_ext <= 1))
  expect_equal(unname(rowSums(probs_ext)), rep(1, 4L), tolerance = 1e-13)

  # Wildly inflated MVN covariance (100x vcov) still never crosses thresholds!
  s_avg <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:5)
  V_wild <- stats::vcov(fit) * 100
  inf_wild <- inferences(s_avg, method = "mvn", vcov = V_wild, n_draws = 20L, seed = 7L)
  expect_true(all(is.finite(inf_wild$conf.low) & is.finite(inf_wild$conf.high)))
  expect_true(all(inf_wild$conf.low >= 0 & inf_wild$conf.high <= 1))
})

test_that("automatic REML shrinks PO ACTT-2, recovers VIOLET non-PO, and recovers 1-threshold step", {
  skip_on_cran() # The pass depends on the seed.

  # 1. ACTT-2 (pure PO truth): non_po edf shrinks close to 0
  actt <- prepare_markov_data(
    sim_markov("actt2", n_patients = 250, times = 1:10, seed = 9005),
    absorb = 8
  )
  f_actt <- mostm(
    ordered(y) ~ yprev + s(time) + tx,
    non_po = ~ tx,
    data = actt,
    id_var = "id",
    absorb = "8"
  )
  npo_edf_actt <- f_actt$smooth_summary$edf[f_actt$smooth_summary$part == "non_po"]
  expect_lt(npo_edf_actt, 2.0)

  # 2. VIOLET (time non-PO truth): non_po = ~ s(time) substantially improves logLik.
  # Use n_patients = 1200 so the day-1->2 non-PO kink in VIOLET is well-powered
  # for a 10-df non-PO spline under exact REML (at n = 350 the unpenalized LRT
  # can be ~12 on 10 df, which exact REML legitimately shrinks toward PO).
  viol <- prepare_markov_data(
    sim_markov("violet", n_patients = 1200, times = 1:12, seed = 9006),
    absorb = 4
  )
  f_v_po <- mostm(ordered(y) ~ yprev + s(time) + tx, data = viol, id_var = "id", absorb = "4")
  f_v_npo <- mostm(
    ordered(y) ~ yprev + s(time) + tx,
    non_po = ~ s(time),
    data = viol,
    id_var = "id",
    absorb = "4"
  )
  expect_gt(as.numeric(stats::logLik(f_v_npo)) - as.numeric(stats::logLik(f_v_po)), 5.0)
  expect_gt(f_v_npo$smooth_summary$edf[f_v_npo$smooth_summary$part == "non_po"], 0.5)
  # Complete separation on yprev == "1" must not corrupt V_rob or REML convergence.
  expect_true(all(diag(f_v_po$nonpo_fit_info$V_rob) >= 0))
  expect_true(all(diag(f_v_npo$nonpo_fit_info$V_rob) >= 0))

  # 3. Synthetic 1-threshold step at gap 2 (true shift = +1.3 on gap 2, 0 on gaps 1,3,4)
  d_step <- make_nonpo_synthetic_step(n_patients = 500L, times = 1:5, step_gap = 2L, step_size = 1.3, seed = 9007L)
  f_step <- mostm(
    y ~ yprev + time + tx,
    non_po = ~ tx,
    data = d_step,
    id_var = "id",
    absorb = "6"
  )
  g_est <- unname(stats::coef(f_step)[grep("^non_po:tx:", names(stats::coef(f_step)))])
  expect_identical(which.max(abs(g_est)), 2L)
  expect_gt(g_est[2L], 0.8)
  expect_lt(max(abs(g_est[-2L])), 0.4)
})

test_that("fast_path TRUE vs FALSE parity and workers = 1 vs 4 bit-exactness across all endpoints", {
  skip_on_cran() # The pass depends on the seed.

  md <- prepare_markov_data(
    sim_markov("violet", n_patients = 120, times = 1:6, seed = 9008),
    absorb = 4
  )
  fml <- ordered(y) ~ yprev + s(time, k = 5) + tx
  npo <- ~ tx + s(time, k = c(4, 2))
  ss <- list(home = "1", hosp = c("2", "3"), dead = "4")

  fit <- mostm(fml, non_po = npo, data = md, id_var = "id", absorb = "4")

  # Point estimates: sops, avg_sops, avg_state_time, avg_comparisons (sop, time_in_state, time_benefit)
  nd_sub <- md[md$time == 1, ][1:8, ]
  s_ind_fast <- withr::with_options(list(mostr.fast_path = TRUE), sops(fit, newdata = nd_sub, times = 1:6))
  s_ind_ref <- withr::with_options(list(mostr.fast_path = FALSE), sops(fit, newdata = nd_sub, times = 1:6))
  expect_equal(s_ind_fast$estimate, s_ind_ref$estimate, tolerance = 1e-12)

  s_avg_fast <- withr::with_options(list(mostr.fast_path = TRUE), avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:6))
  s_avg_ref <- withr::with_options(list(mostr.fast_path = FALSE), avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:6))
  expect_equal(s_avg_fast$estimate, s_avg_ref$estimate, tolerance = 1e-12)

  st_fast <- withr::with_options(list(mostr.fast_path = TRUE), avg_state_time(fit, variables = list(tx = c(0, 1)), state_sets = ss, times = 1:6))
  st_ref <- withr::with_options(list(mostr.fast_path = FALSE), avg_state_time(fit, variables = list(tx = c(0, 1)), state_sets = ss, times = 1:6))
  expect_equal(st_fast$estimate, st_ref$estimate, tolerance = 1e-12)

  cmp_tis_fast <- withr::with_options(list(mostr.fast_path = TRUE), avg_comparisons(fit, variables = list(tx = c(0, 1)), estimand = "time_in_state", state_sets = ss, times = 1:6))
  cmp_tis_ref <- withr::with_options(list(mostr.fast_path = FALSE), avg_comparisons(fit, variables = list(tx = c(0, 1)), estimand = "time_in_state", state_sets = ss, times = 1:6))
  expect_equal(cmp_tis_fast$estimate, cmp_tis_ref$estimate, tolerance = 1e-12)

  cmp_tb_fast <- withr::with_options(list(mostr.fast_path = TRUE), avg_comparisons(fit, variables = list(tx = c(0, 1)), estimand = "time_benefit", times = 1:6))
  cmp_tb_ref <- withr::with_options(list(mostr.fast_path = FALSE), avg_comparisons(fit, variables = list(tx = c(0, 1)), estimand = "time_benefit", times = 1:6))
  expect_equal(cmp_tb_fast$estimate, cmp_tb_ref$estimate, tolerance = 1e-12)

  # MVN, bootstrap, FWB parity: fast_path TRUE vs FALSE + workers 1 vs 4 bit-exact
  for (meth in c("mvn", "fwb", "bootstrap")) {
    n_d <- if (meth == "mvn") 24L else 6L
    inf_f1 <- withr::with_options(
      list(mostr.fast_path = TRUE),
      inferences(s_avg_fast, method = meth, n_draws = n_d, seed = 41L, workers = 1L)
    )
    inf_f4 <- withr::with_options(
      list(mostr.fast_path = TRUE),
      inferences(s_avg_fast, method = meth, n_draws = n_d, seed = 41L, workers = 4L)
    )
    inf_ref <- withr::with_options(
      list(mostr.fast_path = FALSE),
      inferences(s_avg_ref, method = meth, n_draws = n_d, seed = 41L, workers = 1L)
    )
    # 1T vs 4T bit-exact 0.0e+00!
    expect_identical(as.data.frame(inf_f1), as.data.frame(inf_f4))
    # fast_path TRUE vs FALSE exact numerical agreement
    expect_equal(inf_f1$std.error, inf_ref$std.error, tolerance = 1e-6, info = meth)
    expect_equal(inf_f1$conf.low, inf_ref$conf.low, tolerance = 1e-6, info = meth)
    expect_equal(inf_f1$conf.high, inf_ref$conf.high, tolerance = 1e-6, info = meth)
  }

  # Time-benefit MVN & FWB parity + 1T vs 4T bit-exactness
  for (meth in c("mvn", "fwb")) {
    n_d <- if (meth == "mvn") 24L else 6L
    tb_1 <- withr::with_options(
      list(mostr.fast_path = TRUE),
      inferences(cmp_tb_fast, method = meth, n_draws = n_d, seed = 42L, workers = 1L)
    )
    tb_4 <- withr::with_options(
      list(mostr.fast_path = TRUE),
      inferences(cmp_tb_fast, method = meth, n_draws = n_d, seed = 42L, workers = 4L)
    )
    tb_r <- withr::with_options(
      list(mostr.fast_path = FALSE),
      inferences(cmp_tb_ref, method = meth, n_draws = n_d, seed = 42L, workers = 1L)
    )
    expect_identical(as.data.frame(tb_1), as.data.frame(tb_4))
    expect_equal(tb_1$std.error, tb_r$std.error, tolerance = 1e-6, info = paste("tb", meth))
  }

  # bootstrap_model_coefs parity + 1T vs 4T bit-exactness
  bc_1 <- withr::with_options(
    list(mostr.fast_path = TRUE),
    withr::with_seed(43L, bootstrap_model_coefs(fit, n_draws = 6L, workers = 1L))
  )
  bc_4 <- withr::with_options(
    list(mostr.fast_path = TRUE),
    withr::with_seed(43L, bootstrap_model_coefs(fit, n_draws = 6L, workers = 4L))
  )
  bc_r <- withr::with_options(
    list(mostr.fast_path = FALSE),
    withr::with_seed(43L, bootstrap_model_coefs(fit, n_draws = 6L, workers = 1L))
  )
  expect_identical(bc_1, bc_4)
  expect_equal(bc_1, bc_r, tolerance = 1e-6)

  # Plotting functions work seamlessly on non-PO mostr_fit
  expect_s3_class(plot_sops(inferences(s_avg_fast, method = "mvn", n_draws = 10L, seed = 1L)), "ggplot")
  expect_s3_class(plot_time(inferences(st_fast, method = "mvn", n_draws = 10L, seed = 1L)), "ggplot")
  expect_s3_class(plot_comparisons(inferences(cmp_tis_fast, method = "mvn", n_draws = 10L, seed = 1L)), "ggplot")
  expect_s3_class(
    plot_lp_difference(
      fit,
      newdata = data.frame(tx = 0),
      variables = list(tx = c(0, 1)),
      times = 1:6
    ),
    "ggplot"
  )
  expect_s3_class(plot_transitions(fit, times = 1:3), "ggplot")
})

test_that("mostr_fit (is_nonpo) exposes derived baseline intercepts, exact Jacobian vcov, and pure-PO parity", {
  # 1. Analytic Jacobian J and inverse J^{-1} match central finite differences
  #    (< 1e-9) across binary (K = 2) and multi-state (K = 3, 4, 5, 6) kmid values
  cases <- list(
    list(K = 2L, kmid = 1L, p_loc = 2L, p_npo = 0L),
    list(K = 3L, kmid = 1L, p_loc = 2L, p_npo = 1L),
    list(K = 4L, kmid = 2L, p_loc = 3L, p_npo = 2L),
    list(K = 5L, kmid = 4L, p_loc = 1L, p_npo = 3L),
    list(K = 6L, kmid = 3L, p_loc = 2L, p_npo = 4L)
  )
  eps <- 1e-6
  max_rt_err <- 0
  max_fd_err <- 0
  max_inv_err <- 0
  for (cs in cases) {
    M <- cs$K - 1L
    G <- cs$K - 2L
    P <- 1L + cs$p_loc + G + cs$p_npo
    spec <- list(
      K = cs$K,
      M = M,
      G = G,
      kmid = cs$kmid,
      p_loc = cs$p_loc,
      p_npo = cs$p_npo,
      P_tot = P,
      loc_names = if (cs$p_loc > 0L) paste0("x", seq_len(cs$p_loc)) else character(0),
      gamma_names = if (cs$p_npo > 0L) paste0("non_po:z:g", seq_len(cs$p_npo)) else character(0)
    )
    ylevels <- as.character(seq_len(cs$K))
    th_int <- seq(-0.4, 0.7, length.out = P)
    th_pub <- mostr_nonpo_theta_to_public(th_int, spec, ylevels = ylevels)
    expected_int_nms <- if (M == 1L) "Intercept" else paste0("y>=", ylevels[-1L])
    expect_identical(
      names(th_pub),
      c(expected_int_nms, spec$loc_names, spec$gamma_names)
    )
    expect_false(any(grepl("log_gap_|alpha_mid|^delta\\[", names(th_pub))))
    if (M > 1L) {
      expect_true(all(diff(th_pub[seq_len(M)]) < 0))
    }

    # Round-trip public -> internal
    th_back <- mostr_nonpo_public_to_theta(th_pub, spec, ylevels = ylevels)
    max_rt_err <- max(max_rt_err, max(abs(unname(th_back) - th_int)))

    # Exact Jacobian vs central finite differences
    J <- mostr_nonpo_public_jacobian(th_int, spec, ylevels = ylevels)
    J_inv <- mostr_nonpo_inv_jacobian(th_int, spec, ylevels = ylevels)
    J_fd <- matrix(0.0, nrow = P, ncol = P)
    for (j in seq_len(P)) {
      step <- numeric(P)
      step[j] <- eps
      f_plus <- mostr_nonpo_theta_to_public(th_int + step, spec)
      f_minus <- mostr_nonpo_theta_to_public(th_int - step, spec)
      J_fd[, j] <- (f_plus - f_minus) / (2 * eps)
    }
    max_fd_err <- max(max_fd_err, max(abs(unname(J) - J_fd)))
    max_inv_err <- max(
      max_inv_err,
      max(abs(unname(J %*% J_inv) - diag(P))),
      max(abs(unname(J_inv %*% J) - diag(P)))
    )
  }
  expect_lt(max_rt_err, 1e-13)
  expect_lt(max_fd_err, 1e-9)
  expect_lt(max_inv_err, 1e-13)

  # Refuses crossed / non-decreasing public thresholds
  spec3 <- list(K = 4L, M = 3L, G = 2L, kmid = 2L, p_loc = 1L, p_npo = 0L, P_tot = 4L,
                loc_names = "tx", gamma_names = character(0))
  expect_error(
    mostr_nonpo_public_to_theta(c(1.0, 1.0, 0.2, 0.5), spec3, ylevels = as.character(1:4)),
    class = "mostr_error"
  )
})

test_that("mostr_fit (is_nonpo) derived intercepts match pure-PO fits, Jacobian vcov, set_coef, and K = 2", {
  skip_on_cran() # The pass depends on the seed.

  # 1. Pure-PO vs is_nonpo parity (K = 4) using unseparated covariates
  md <- prepare_markov_data(
    sim_markov("violet", n_patients = 80, times = 1:5, seed = 9101),
    absorb = 4
  )
  fit_po <- mostm(
    ordered(y) ~ time + tx,
    data = md,
    id_var = "id",
    absorb = "4"
  )
  # Huge non_po_sp shrinks non_po shifts to 0 -> exact pure-PO limit
  fit_npo_lim <- mostm(
    ordered(y) ~ time + tx,
    non_po = ~ tx,
    non_po_sp = 1e12,
    unconditional_vcov = FALSE,
    data = md,
    id_var = "id",
    absorb = "4"
  )
  po_nms <- names(stats::coef(fit_po))
  npo_nms <- names(stats::coef(fit_npo_lim))
  expect_identical(npo_nms[seq_along(po_nms)], po_nms)
  expect_false(any(grepl("log_gap_|alpha_mid|^delta\\[", npo_nms)))
  expect_equal(stats::coef(fit_npo_lim)[po_nms], stats::coef(fit_po), tolerance = 1e-6)
  expect_equal(
    stats::vcov(fit_npo_lim)[po_nms, po_nms],
    stats::vcov(fit_po),
    tolerance = 1e-6
  )
  expect_equal(
    sqrt(diag(stats::vcov(fit_npo_lim)))[po_nms],
    sqrt(diag(stats::vcov(fit_po))),
    tolerance = 1e-6
  )
  expect_identical(
    rownames(summary(fit_npo_lim)$coefficients)[seq_along(po_nms)],
    rownames(summary(fit_po)$coefficients)
  )

  # 2. Real s() + non_po fit: coef, vcov, get_vcov_robust, print, summary, set_coef, MVN
  fit_mix <- mostm(
    ordered(y) ~ yprev + s(time, k = 4) + tx,
    non_po = ~ tx,
    data = md,
    id_var = "id",
    absorb = "4"
  )
  cf_mix <- stats::coef(fit_mix)
  V_mix <- stats::vcov(fit_mix)
  sm_mix <- summary(fit_mix)
  expect_identical(
    names(cf_mix),
    c("y>=2", "y>=3", "y>=4", fit_mix$nonpo_spec$loc_names, fit_mix$nonpo_spec$gamma_names)
  )
  expect_identical(rownames(V_mix), names(cf_mix))
  expect_identical(colnames(V_mix), names(cf_mix))
  expect_identical(get_vcov_robust(fit_mix), V_mix)
  expect_identical(rownames(sm_mix$coefficients), names(cf_mix))
  expect_false(any(grepl("log_gap_|alpha_mid|^delta\\[", names(cf_mix))))
  pr_txt <- paste(utils::capture.output(print(fit_mix)), collapse = "\n")
  sm_txt <- paste(utils::capture.output(print(sm_mix)), collapse = "\n")
  expect_match(pr_txt, "y>=2")
  expect_match(sm_txt, "y>=2")
  expect_false(grepl("log_gap_|alpha_mid", pr_txt))
  expect_false(grepl("log_gap_|alpha_mid", sm_txt))

  # Exact Jacobian propagation: V_mix == J V_internal J^T
  J_mix <- mostr:::mostr_nonpo_public_jacobian(
    fit_mix$theta_internal,
    fit_mix$nonpo_spec,
    ylevels = fit_mix$yunique
  )
  V_expected <- J_mix %*% fit_mix$var_internal %*% t(J_mix)
  V_expected <- 0.5 * (V_expected + t(V_expected))
  expect_equal(unname(V_mix), unname(V_expected), tolerance = 1e-12)

  # set_coef() handles both public derived intercepts and internal vectors cleanly
  cf_shifted <- cf_mix
  cf_shifted["y>=2"] <- cf_shifted["y>=2"] + 0.15
  cf_shifted["tx"] <- cf_shifted["tx"] - 0.1
  fit_sh <- set_coef(fit_mix, cf_shifted)
  expect_equal(stats::coef(fit_sh), cf_shifted, tolerance = 1e-13)
  expect_false(isTRUE(all.equal(
    stats::predict(fit_sh, newdata = md[1:3, ], type = "lp"),
    stats::predict(fit_mix, newdata = md[1:3, ], type = "lp")
  )))
  cf_crossed <- cf_mix
  cf_crossed["y>=2"] <- cf_crossed["y>=3"] - 0.5
  expect_error(set_coef(fit_mix, cf_crossed), class = "mostr_error")
  fit_int_set <- set_coef(fit_mix, fit_mix$theta_internal)
  expect_equal(stats::coef(fit_int_set), cf_mix, tolerance = 1e-13)

  # MVN with default vcov = NULL matches explicit public vcov = vcov(fit)
  # (tolerance 1e-8 absorbs cross-platform BLAS/LAPACK eigenvector rotation on
  # near-degenerate heavily shrunk smooth eigenvalues in mvtnorm::rmvnorm).
  s_avg <- avg_sops(fit_mix, variables = list(tx = c(0, 1)), times = 1:4)
  inf_def <- inferences(s_avg, method = "mvn", n_draws = 15L, seed = 17L)
  inf_pub <- inferences(s_avg, method = "mvn", vcov = V_mix, n_draws = 15L, seed = 17L)
  expect_equal(inf_def$std.error, inf_pub$std.error, tolerance = 1e-8)
  expect_equal(inf_def$conf.low, inf_pub$conf.low, tolerance = 1e-8)
  expect_equal(inf_def$conf.high, inf_pub$conf.high, tolerance = 1e-8)

  # 3. Binary outcome (K = 2): "Intercept" matches pure-PO mostr_fit verbatim
  md_bin <- md
  md_bin$y_bin <- ordered(ifelse(as.integer(md_bin$y) >= 3L, 2L, 1L), levels = c(1L, 2L))
  fit_bin_po <- mostm(
    y_bin ~ yprev + tx,
    data = md_bin,
    id_var = "id",
    absorb = NULL
  )
  fit_bin_s <- mostm(
    y_bin ~ yprev + s(time, k = 3) + tx,
    data = md_bin,
    id_var = "id",
    absorb = NULL
  )
  expect_identical(names(stats::coef(fit_bin_po))[1L], "Intercept")
  expect_identical(names(stats::coef(fit_bin_s))[1L], "Intercept")
  expect_identical(rownames(stats::vcov(fit_bin_s)), names(stats::coef(fit_bin_s)))
  expect_identical(rownames(summary(fit_bin_s)$coefficients)[1L], "Intercept")
})
