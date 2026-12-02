# Tests for forward-simulated and one-step `posterior_predict()` on `bmostr_fit`.

# Deterministic zero-RNG helper for CRAN-safe unit tests.
make_ppc_mock_bmostr <- function(factor_time = FALSE) {
  n_pat <- 6L
  times <- if (isTRUE(factor_time)) paste0("D", 1:4) else 1:4
  grid <- expand.grid(time = times, id = seq_len(n_pat), stringsAsFactors = FALSE)
  idx <- seq_len(nrow(grid))
  y_val <- ((idx - 1L) %% 4L) + 1L
  yp_val <- ((idx - 1L) %% 3L) + 1L
  df <- data.frame(
    id = grid$id,
    time = if (isTRUE(factor_time)) {
      factor(grid$time, levels = times)
    } else {
      as.numeric(grid$time)
    },
    y = ordered(y_val, levels = 1:4),
    yprev = factor(yp_val, levels = 1:3),
    tx = as.integer(grid$id %% 2L == 0L),
    stringsAsFactors = FALSE
  )
  rec <- mostr_recode_y(df$y)
  des <- mostr_build_nonpo_design(
    formula = ordered(y) ~ yprev + time + tx,
    non_po = ~ tx,
    fit_data = df,
    K = 4L,
    kmid = rec$kmid,
    eval_env = baseenv()
  )
  n_draws <- 6L
  theta <- matrix(0.0, nrow = n_draws, ncol = des$P_tot)
  for (d in seq_len(n_draws)) {
    theta[d, ] <- seq(-0.3, 0.3, length.out = des$P_tot) + 0.02 * d
  }
  colnames(theta) <- c(
    paste0("y>=", rec$ylevels[rec$kmid + 1L]),
    des$loc_names,
    paste0("log_gap_", seq_len(des$G)),
    des$gamma_names
  )
  spec <- des
  spec$X_loc <- NULL
  spec$Z_npo <- NULL

  fit <- structure(
    list(
      formula = ordered(y) ~ yprev + time + tx,
      fixed_formula = ordered(y) ~ yprev + time + tx,
      non_po = ~ tx,
      draws_theta = theta,
      draws_re = list(),
      draws_re_sd = NULL,
      re_spec = list(has_re = FALSE, terms = list(), group_vars = character(0), slope_vars = character(0)),
      nonpo_spec = spec,
      diagnostics = list(chains = 2L, iter_sampling = 3L, n_draws = n_draws),
      yunique = rec$ylevels,
      yname = "y",
      non.slopes = 3L,
      kmid = rec$kmid,
      xlevels = des$loc_spec$xlevels
    ),
    class = "bmostr_fit"
  )
  fit <- markov_set_settings(
    fit,
    markov_settings(
      id_var = "id",
      time_var = "time",
      p_var = "yprev",
      y_levels = rec$ylevels,
      absorb = "4",
      from_fit = c("id_var", "time_var", "p_var", "y_levels", "absorb")
    )
  )
  stored <- markov_prepare_stored_data(
    data = df,
    formula = ordered(y) ~ yprev + time + tx,
    subset = NULL,
    fit_data = df,
    id_var = "id",
    time_var = "time",
    first_followup_time = if (isTRUE(factor_time)) "D1" else 1,
    starting_profiles = TRUE
  )
  fit <- markov_attach_model_data(
    fit,
    data = df,
    id_var = "id",
    refit_data = stored$refit_data,
    starting_profile_data = stored$starting_profile_data,
    starting_profile_metadata = stored$starting_profile_metadata
  )
  list(fit = fit, df = df, X_loc = des$X_loc, Z_npo = des$Z_npo)
}

# =============================================================================
# Fast deterministic CRAN-safe unit tests (zero RNG, no stanli/bayesplot)
# =============================================================================

test_that("posterior_predict.default() refuses non-bmostr objects", {
  expect_error(
    posterior_predict(list(a = 1)),
    regexp = "bmostr_fit",
    class = "mostr_error"
  )
  expect_error(
    posterior_predict(structure(list(), class = "mostr_fit")),
    regexp = "bmostr_fit",
    class = "mostr_error"
  )
})

test_that("posterior_predict() invalid arguments and bmostr_ppc_unpack_theta() work deterministically", {
  skip_on_cran() # Builds mock non-PO bmostr design (> 0.8s); default refusal and observed-grid tests run on CRAN.
  mock <- make_ppc_mock_bmostr()
  fit <- mock$fit

  expect_error(
    posterior_predict(fit, type = "bogus"),
    regexp = "type",
    class = "mostr_error"
  )
  expect_error(
    posterior_predict(fit, re_mode = "bogus"),
    regexp = "re_mode",
    class = "mostr_error"
  )
  for (bad_n in list(0, -2, 1.5, Inf, "10", NA_real_)) {
    expect_error(
      posterior_predict(fit, n_draws = bad_n),
      regexp = "n_draws",
      class = "mostr_error"
    )
  }
  expect_error(
    posterior_predict(fit, type = "one_step", times = 1:3),
    regexp = "times",
    class = "mostr_error"
  )
  expect_error(
    posterior_predict(fit, absorb = "4"),
    regexp = "absorb",
    class = "mostr_error"
  )
  expect_error(
    posterior_predict(fit, newdata = data.frame()),
    regexp = "non-empty data frame",
    class = "mostr_error"
  )

  # Exact machine-precision parity of unpacked theta blocks vs `mostr_nonpo_eval_eta()`.
  spec <- fit$nonpo_spec
  theta <- fit$draws_theta
  packed <- bmostr_ppc_unpack_theta(spec, theta)
  X <- mock$X_loc
  Z <- mock$Z_npo
  S <- nrow(theta)
  N <- nrow(X)

  for (s in seq_len(S)) {
    eta_ref <- mostr_nonpo_eval_eta(spec, X, Z, as.double(theta[s, ]))
    eta_mid <- packed$alpha_vec[s] + as.double(X %*% packed$Beta_mat[, s])
    Delta <- matrix(0.0, nrow = N, ncol = spec$G)
    for (g in seq_len(spec$G)) {
      u_g <- packed$delta_mat[s, g] + as.double(Z %*% packed$M_by_g[[g]][, s])
      Delta[, g] <- exp(pmin(pmax(u_g, -50), 50))
    }
    eta_chk <- matrix(0.0, nrow = N, ncol = spec$M)
    eta_chk[, spec$kmid] <- eta_mid
    if (spec$kmid > 1L) {
      for (m in seq(spec$kmid - 1L, 1L, by = -1L)) {
        eta_chk[, m] <- eta_chk[, m + 1L] + Delta[, m]
      }
    }
    if (spec$kmid < spec$M) {
      for (m in seq(spec$kmid + 1L, spec$M, by = 1L)) {
        eta_chk[, m] <- eta_chk[, m - 1L] - Delta[, m - 1L]
      }
    }
    expect_equal(eta_chk, eta_ref, tolerance = 1e-13)
  }
})

test_that("bmostr_ppc_build_observed_grid() carries absorbing states forward and masks missing non-absorbing visits", {
  # Four deterministic patients over times = 1:5 with absorbing state "8":
  # - id 1: observed on all days 1..5, never absorbs (states 4, 3, 2, 2, 1)
  # - id 2: enters absorbing state 8 on day 2; post-absorbing days 3..5 dropped
  #         from fit_data -> carried forward as 8 on days 3, 4, 5
  # - id 3: observed on days 1..2 (non-absorbing 5, 5), then right-censored ->
  #         days 3..5 masked out
  # - id 4: intermittent missingness on day 2, observed days 1 (6) and 3 (8) ->
  #         day 2 masked out, days 4..5 carried forward as 8
  start_profiles <- data.frame(
    id = 1:4,
    time = rep(1, 4),
    yprev = factor(c("4", "6", "5", "6"), levels = as.character(1:7)),
    tx = c(0L, 1L, 0L, 1L),
    stringsAsFactors = FALSE
  )
  fit_data <- data.frame(
    id = c(
      1L, 1L, 1L, 1L, 1L,
      2L, 2L,
      3L, 3L,
      4L, 4L
    ),
    time = c(
      1, 2, 3, 4, 5,
      1, 2,
      1, 2,
      1, 3
    ),
    y = ordered(
      c(
        4, 3, 2, 2, 1,
        7, 8,
        5, 5,
        6, 8
      ),
      levels = 1:8
    ),
    stringsAsFactors = FALSE
  )
  time_info <- list(is_factor = FALSE, levels = NULL, ordered = FALSE)

  grid <- bmostr_ppc_build_observed_grid(
    start_profiles = start_profiles,
    fit_data = fit_data,
    resolved_times = 1:5,
    time_info = time_info,
    id_var = "id",
    time_var = "time",
    yname = "y",
    ylevels = as.character(1:8),
    absorb_idx = 8L
  )

  expect_false(anyNA(grid$y_obs))
  expect_equal(length(grid$y_obs), 5L + 5L + 2L + 4L)
  expect_equal(
    grid$pat_idx,
    c(rep(1L, 5L), rep(2L, 5L), rep(3L, 2L), rep(4L, 4L))
  )
  expect_equal(
    grid$time_idx,
    c(1L, 2L, 3L, 4L, 5L, 1L, 2L, 3L, 4L, 5L, 1L, 2L, 1L, 3L, 4L, 5L)
  )
  expect_equal(
    grid$y_obs,
    c(4L, 3L, 2L, 2L, 1L, 7L, 8L, 8L, 8L, 8L, 5L, 5L, 6L, 8L, 8L, 8L)
  )

  # Subsetting numeric `times = c(1, 3, 5)` carries forward id 2's day-2 death.
  grid_sub <- bmostr_ppc_build_observed_grid(
    start_profiles = start_profiles,
    fit_data = fit_data,
    resolved_times = c(1, 3, 5),
    time_info = time_info,
    id_var = "id",
    time_var = "time",
    yname = "y",
    ylevels = as.character(1:8),
    absorb_idx = 8L
  )
  expect_false(anyNA(grid_sub$y_obs))
  expect_equal(grid_sub$y_obs[grid_sub$pat_idx == 2L], c(7L, 8L, 8L))
  expect_equal(grid_sub$y_obs[grid_sub$pat_idx == 3L], 5L)

  # Subsetting factor `times = c("D1", "D3", "D5")` with levels `D1..D5` also
  # carries forward id 2's `"D2"` absorbing event to `"D3"` and `"D5"`.
  fac_levels <- paste0("D", 1:5)
  start_fac <- start_profiles
  start_fac$time <- factor("D1", levels = fac_levels)
  fit_fac <- fit_data
  fit_fac$time <- factor(paste0("D", fit_data$time), levels = fac_levels)
  time_info_fac <- list(is_factor = TRUE, levels = fac_levels, ordered = FALSE)

  grid_fac_sub <- bmostr_ppc_build_observed_grid(
    start_profiles = start_fac,
    fit_data = fit_fac,
    resolved_times = factor(c("D1", "D3", "D5"), levels = fac_levels),
    time_info = time_info_fac,
    id_var = "id",
    time_var = "time",
    yname = "y",
    ylevels = as.character(1:8),
    absorb_idx = 8L
  )
  expect_false(anyNA(grid_fac_sub$y_obs))
  expect_equal(grid_fac_sub$y_obs[grid_fac_sub$pat_idx == 2L], c(7L, 8L, 8L))
  expect_equal(grid_fac_sub$y_obs[grid_fac_sub$pat_idx == 3L], 5L)
  expect_equal(grid_fac_sub$y_obs[grid_fac_sub$pat_idx == 4L], c(6L, 8L, 8L))
})

test_that("posterior_predict() warns via warn_skipped_sop_visits() when times skips fitted visits", {
  skip_on_cran() # Runs 7 posterior_predict() draws (> 0.6s); deterministic PPC unit tests above run on CRAN.
  mock_num <- make_ppc_mock_bmostr(factor_time = FALSE)
  fit_num <- mock_num$fit
  prof <- data.frame(yprev = factor("1", levels = c("1", "2", "3")), tx = 0L)

  # Case A (stored cohort), Case B (longitudinal), Case C (baseline) all warn on skipped visits.
  expect_warning(
    posterior_predict(fit_num, times = c(1, 3), n_draws = 2L, seed = 1L),
    class = "mostr_warning_skipped_visits"
  )
  df_skip <- mock_num$df[mock_num$df$time %in% c(1, 3), , drop = FALSE]
  expect_warning(
    posterior_predict(fit_num, newdata = df_skip, times = c(1, 3), n_draws = 2L, seed = 1L),
    class = "mostr_warning_skipped_visits"
  )
  expect_warning(
    posterior_predict(fit_num, newdata = prof, times = c(1, 3), n_draws = 2L, seed = 1L),
    class = "mostr_warning_skipped_visits"
  )
  expect_no_warning(
    posterior_predict(fit_num, newdata = prof, times = 1:4, n_draws = 2L, seed = 1L)
  )

  # Factor-time model also warns on skipped factor visits (including baseline newdata without time col).
  mock_fac <- make_ppc_mock_bmostr(factor_time = TRUE)
  fit_fac <- mock_fac$fit
  expect_warning(
    posterior_predict(fit_fac, times = c("D1", "D3"), n_draws = 2L, seed = 1L),
    class = "mostr_warning_skipped_visits"
  )
  expect_warning(
    posterior_predict(fit_fac, newdata = prof, times = c("D1", "D3"), n_draws = 2L, seed = 1L),
    class = "mostr_warning_skipped_visits"
  )
  expect_no_warning(
    posterior_predict(fit_fac, newdata = prof, times = paste0("D", 1:4), n_draws = 2L, seed = 1L)
  )
})

# =============================================================================
# Live `stanli` + `bayesplot` integration tests (skipped on CRAN)
# =============================================================================

test_that("posterior_predict() trajectory, one_step, bayesplot PPC, and LLN vs avg_sops() work with s() + non_po + absorb", {
  skip_on_cran()
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")
  skip_if_not_installed("bayesplot")
  skip_if_not_installed("ggplot2")

  traj <- sim_markov("actt2", n_patients = 80L, times = 1:7, seed = 2026L)
  md <- prepare_markov_data(traj, absorb = 8)

  fit <- suppressWarnings(mostm(
    ordered(y) ~ yprev + s(time) + tx,
    non_po = ~ tx,
    data = md,
    id_var = "id",
    absorb = "8",
    engine = "bmostr",
    chains = 2L,
    iter_warmup = 120L,
    iter_sampling = 120L,
    seed = 101L
  ))

  # 1. Case A (`newdata = NULL`): RNG hygiene, reproducibility, absorbing invariant,
  #    exact alignment with full `traj`, and bayesplot ppc_* compatibility.
  set.seed(999L)
  seed_before <- .Random.seed
  yrep_a <- posterior_predict(fit, n_draws = 60L, seed = 7L)
  expect_identical(.Random.seed, seed_before)

  yrep_a2 <- posterior_predict(fit, n_draws = 60L, seed = 7L)
  expect_identical(yrep_a, yrep_a2)

  expect_true(is.matrix(yrep_a))
  expect_true(is.integer(yrep_a))
  expect_identical(class(yrep_a), c("matrix", "array"))
  expect_equal(nrow(yrep_a), 60L)
  expect_equal(ncol(yrep_a), nrow(traj))
  expect_false(anyNA(yrep_a))
  expect_true(all(yrep_a >= 1L & yrep_a <= 8L))

  y_a <- attr(yrep_a, "y")
  nd_a <- attr(yrep_a, "newdata")
  expect_true(is.integer(y_a))
  expect_false(anyNA(y_a))
  expect_equal(length(y_a), ncol(yrep_a))
  expect_equal(nrow(nd_a), ncol(yrep_a))
  expect_identical(attr(yrep_a, "ylevels"), as.character(1:8))
  expect_identical(attr(yrep_a, "type"), "trajectory")
  expect_identical(attr(yrep_a, "re_mode"), "marginal")
  expect_equal(length(attr(yrep_a, "draw_indices")), 60L)
  expect_equal(length(attr(yrep_a, "chain")), 60L)
  expect_equal(length(attr(yrep_a, "iteration")), 60L)

  # Exact 1-to-1 agreement between Case A reconstructed `y` and full `traj$y`
  # (matched by `(id, time)`).
  key_a <- paste(nd_a$id, nd_a$time, sep = "_")
  key_t <- paste(traj$id, traj$time, sep = "_")
  expect_equal(y_a, as.integer(traj$y[match(key_a, key_t)]))

  # Absorbing state invariant: once state 8 is entered in any simulated trajectory,
  # it NEVER leaves state 8 at any later visit.
  for (pid in unique(nd_a$id)) {
    cols_p <- which(nd_a$id == pid)
    cols_p <- cols_p[order(nd_a$time[cols_p])]
    sub_m <- yrep_a[, cols_p, drop = FALSE]
    for (s in seq_len(nrow(sub_m))) {
      hit8 <- which(sub_m[s, ] == 8L)
      if (length(hit8) > 0L) {
        expect_true(all(sub_m[s, hit8[1L]:ncol(sub_m)] == 8L))
      }
    }
  }

  # `bayesplot::ppc_*()` rendering via `ggplot2::ggplot_build()`.
  p_bars <- bayesplot::ppc_bars(y_a, yrep_a)
  expect_s3_class(ggplot2::ggplot_build(p_bars), "ggplot_built")

  p_grp <- bayesplot::ppc_bars_grouped(y_a, yrep_a, group = nd_a$time)
  expect_s3_class(ggplot2::ggplot_build(p_grp), "ggplot_built")

  last_day <- nd_a$time == max(nd_a$time)
  p_mort <- bayesplot::ppc_stat(
    y_a[last_day],
    yrep_a[, last_day, drop = FALSE],
    stat = function(x) mean(x == 8L)
  )
  expect_s3_class(ggplot2::ggplot_build(p_mort), "ggplot_built")

  # Mean transitions per patient statistic across full trajectories.
  pat_groups <- split(seq_len(ncol(yrep_a)), nd_a$id)
  mean_transitions <- function(x) {
    mean(vapply(pat_groups, function(idx) sum(diff(x[idx]) != 0L), integer(1)))
  }
  p_trans <- bayesplot::ppc_stat(y_a, yrep_a, stat = mean_transitions)
  expect_s3_class(ggplot2::ggplot_build(p_trans), "ggplot_built")

  # 2. Case B: longitudinal `newdata = traj` (including post-absorbing `yprev = 8` rows).
  yrep_b <- posterior_predict(fit, newdata = traj, n_draws = 40L, seed = 8L)
  expect_equal(dim(yrep_b), c(40L, nrow(traj)))
  expect_equal(attr(yrep_b, "y"), as.integer(traj$y))
  expect_equal(nrow(attr(yrep_b, "newdata")), nrow(traj))

  expect_error(
    posterior_predict(fit, newdata = traj, times = 1:4, n_draws = 10L, seed = 8L),
    regexp = "Uncovered time",
    class = "mostr_error"
  )

  # 3. Case C: baseline-only counterfactual profiles.
  profiles <- data.frame(
    yprev = factor(c("4", "5"), levels = as.character(1:7)),
    tx = c(0L, 1L)
  )
  yrep_c <- posterior_predict(fit, newdata = profiles, times = 1:7, n_draws = 40L, seed = 9L)
  expect_equal(dim(yrep_c), c(40L, 2L * 7L))
  expect_null(attr(yrep_c, "y", exact = TRUE))
  nd_c <- attr(yrep_c, "newdata")
  expect_equal(nrow(nd_c), 14L)
  expect_equal(nd_c$time, rep(1:7, times = 2L))
  expect_equal(nd_c$tx, rep(c(0L, 1L), each = 7L))

  # 4. `type = "one_step"` on default `fit_data` AND on full `traj` (with `yprev == 8`).
  yrep_1 <- posterior_predict(fit, type = "one_step", n_draws = 40L, seed = 10L)
  expect_equal(dim(yrep_1), c(40L, nrow(md)))
  expect_equal(attr(yrep_1, "y"), as.integer(md$y))
  expect_identical(attr(yrep_1, "type"), "one_step")

  yrep_1_full <- posterior_predict(fit, newdata = traj, type = "one_step", n_draws = 20L, seed = 10L)
  expect_equal(dim(yrep_1_full), c(20L, nrow(traj)))
  abs_cols <- which(traj$yprev == 8)
  if (length(abs_cols) > 0L) {
    expect_true(all(yrep_1_full[, abs_cols] == 8L))
  }

  # 5. Monte Carlo LLN vs analytical `avg_sops()` parity check.
  #    Replicate 2 baseline profiles 150x (`N = 300`, `S = 200` -> 60,000 trajectories;
  #    MC SE <= 0.5 / sqrt(60000) ~ 0.002).
  n_rep_prof <- 150L
  big_prof <- profiles[rep(1:2, each = n_rep_prof), , drop = FALSE]
  rownames(big_prof) <- NULL
  yrep_lln <- posterior_predict(
    fit,
    newdata = big_prof,
    times = 1:7,
    type = "trajectory",
    re_mode = "marginal",
    n_draws = 200L,
    seed = 2026L
  )
  nd_lln <- attr(yrep_lln, "newdata")

  sop_ana <- avg_sops(
    fit,
    newdata = profiles,
    times = 1:7,
    n_draws = 200L,
    re_mode = "marginal",
    summary = "mean",
    seed = 2026L
  )
  sop_df <- as.data.frame(sop_ana)

  max_err <- 0.0
  for (ti in 1:7) {
    cols_t <- which(nd_lln$time == ti)
    vals_t <- as.integer(yrep_lln[, cols_t])
    emp_p <- tabulate(vals_t, nbins = 8L) / length(vals_t)
    ana_sub <- sop_df[sop_df$time == ti, ]
    ana_p <- ana_sub$estimate[match(as.character(1:8), as.character(ana_sub$state))]
    max_err <- max(max_err, max(abs(emp_p - ana_p)))
  }
  expect_lt(max_err, 0.015)
})

test_that("posterior_predict() handles nested hierarchical REs, unseen groups, LLN parity, and within-patient persistence", {
  skip_on_cran()
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  sim <- sim_markov("actt2", n_patients = 50L, times = 1:6, seed = 303L)
  md <- prepare_markov_data(sim, absorb = 8)
  ids <- unique(md$id)
  pat_meta <- data.frame(
    id = ids,
    center = factor(paste0("C", ((seq_along(ids) - 1L) %% 5L) + 1L)),
    stringsAsFactors = FALSE
  )
  md <- merge(md, pat_meta, by = "id", sort = FALSE)

  fit_re <- suppressWarnings(mostm(
    ordered(y) ~ yprev + s(time) + tx + (1 | center / id),
    data = md,
    id_var = "id",
    absorb = "8",
    engine = "bmostr",
    chains = 2L,
    iter_warmup = 100L,
    iter_sampling = 100L,
    seed = 303L
  ))

  # Stored cohort under both `re_mode = "marginal"` and `re_mode = "fitted"`.
  yr_m <- posterior_predict(fit_re, re_mode = "marginal", n_draws = 40L, seed = 11L)
  yr_f <- posterior_predict(fit_re, re_mode = "fitted", n_draws = 40L, seed = 11L)
  expect_equal(dim(yr_m), dim(yr_f))
  expect_identical(attr(yr_m, "y"), attr(yr_f, "y"))
  expect_identical(attr(yr_m, "re_mode"), "marginal")
  expect_identical(attr(yr_f, "re_mode"), "fitted")

  # Mixed seen + unseen `center` / `id` levels under `re_mode = "fitted"`.
  mix_prof <- data.frame(
    id = c(ids[1L], 9999L),
    center = factor(c("C1", "C_NEW")),
    yprev = factor(c("4", "4"), levels = levels(md$yprev)),
    tx = c(0L, 1L)
  )
  yr_mix <- posterior_predict(fit_re, newdata = mix_prof, times = 1:6, re_mode = "fitted", n_draws = 40L, seed = 12L)
  expect_equal(dim(yr_mix), c(40L, 12L))
  expect_false(anyNA(yr_mix))

  # Counterfactual profiles WITHOUT `center` or `id` columns get independent
  # marginal RE draws and match `avg_sops(..., re_mode = "marginal")`.
  base_no_re <- data.frame(
    yprev = factor(c("4", "5"), levels = levels(md$yprev)),
    tx = c(0L, 1L)
  )
  big_no_re <- base_no_re[rep(1:2, each = 120L), , drop = FALSE]
  rownames(big_no_re) <- NULL
  yr_marg <- posterior_predict(
    fit_re,
    newdata = big_no_re,
    times = 1:6,
    re_mode = "marginal",
    n_draws = 160L,
    seed = 13L
  )
  nd_marg <- attr(yr_marg, "newdata")
  sop_marg <- as.data.frame(avg_sops(
    fit_re,
    newdata = base_no_re,
    times = 1:6,
    re_mode = "marginal",
    n_draws = 160L,
    summary = "mean",
    seed = 13L
  ))
  max_err_m <- 0.0
  for (ti in 1:6) {
    cols_t <- which(nd_marg$time == ti)
    vals_t <- as.integer(yr_marg[, cols_t])
    emp_p <- tabulate(vals_t, nbins = 8L) / length(vals_t)
    ana_sub <- sop_marg[sop_marg$time == ti, ]
    ana_p <- ana_sub$estimate[match(as.character(1:8), as.character(ana_sub$state))]
    max_err_m <- max(max_err_m, max(abs(emp_p - ana_p)))
  }
  expect_lt(max_err_m, 0.02)

  # `re_mode = "fitted"` LLN check on seen `(center, id)` profiles.
  seen_prof <- data.frame(
    id = ids[1:2],
    center = pat_meta$center[1:2],
    yprev = factor(c("4", "5"), levels = levels(md$yprev)),
    tx = c(0L, 1L)
  )
  big_seen <- seen_prof[rep(1:2, each = 120L), , drop = FALSE]
  rownames(big_seen) <- NULL
  yr_fit_lln <- posterior_predict(
    fit_re,
    newdata = big_seen,
    times = 1:6,
    re_mode = "fitted",
    n_draws = 160L,
    seed = 14L
  )
  nd_fit_lln <- attr(yr_fit_lln, "newdata")
  sop_fit <- as.data.frame(avg_sops(
    fit_re,
    newdata = seen_prof,
    times = 1:6,
    re_mode = "fitted",
    n_draws = 160L,
    summary = "mean",
    seed = 14L
  ))
  max_err_f <- 0.0
  for (ti in 1:6) {
    cols_t <- which(nd_fit_lln$time == ti)
    vals_t <- as.integer(yr_fit_lln[, cols_t])
    emp_p <- tabulate(vals_t, nbins = 8L) / length(vals_t)
    ana_sub <- sop_fit[sop_fit$time == ti, ]
    ana_p <- ana_sub$estimate[match(as.character(1:8), as.character(ana_sub$state))]
    max_err_f <- max(max_err_f, max(abs(emp_p - ana_p)))
  }
  expect_lt(max_err_f, 0.02)

  # Within-patient RE persistence check: holding `b_{id}` constant across `t = 1..T`
  # produces strictly stronger lag-3 within-patient correlation when `sigma_id` is
  # large (`2.5`) than when `sigma_id == 0`.
  fit_hi <- fit_re
  fit_lo <- fit_re
  fit_hi$draws_re_sd[, "center:(Intercept)"] <- 0.0
  fit_hi$draws_re_sd[, "center:id:(Intercept)"] <- 2.5
  fit_lo$draws_re_sd[, "center:(Intercept)"] <- 0.0
  fit_lo$draws_re_sd[, "center:id:(Intercept)"] <- 0.0

  prof_pers <- data.frame(
    yprev = factor(rep("4", 120L), levels = levels(md$yprev)),
    tx = rep(0L, 120L)
  )
  yr_hi <- posterior_predict(fit_hi, newdata = prof_pers, times = 1:6, re_mode = "marginal", n_draws = 50L, seed = 55L)
  yr_lo <- posterior_predict(fit_lo, newdata = prof_pers, times = 1:6, re_mode = "marginal", n_draws = 50L, seed = 55L)
  nd_p <- attr(yr_hi, "newdata")

  lag3_cor <- function(yrep_mat) {
    c1 <- which(nd_p$time == 1)
    c4 <- which(nd_p$time == 4)
    mean(vapply(seq_len(nrow(yrep_mat)), function(s) {
      stats::cor(yrep_mat[s, c1], yrep_mat[s, c4])
    }, numeric(1)), na.rm = TRUE)
  }
  expect_gt(lag3_cor(yr_hi), lag3_cor(yr_lo) + 0.15)
})

test_that("posterior_predict() supports second-order Markov models (p2_var)", {
  skip_on_cran()
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  sim <- sim_markov("violet", n_patients = 100L, times = 1:6, seed = 1L)
  md <- prepare_markov_data(sim, absorb = 4)
  # Construct second-order lag `ypprev` (using `yprev` at day 1 as initial two-back state).
  md <- md[order(md$id, md$time), ]
  md$ypprev <- md$yprev
  for (pid in unique(md$id)) {
    rows_p <- which(md$id == pid)
    if (length(rows_p) >= 2L) {
      md$ypprev[rows_p[-1L]] <- md$yprev[rows_p[-length(rows_p)]]
    }
  }
  md$ypprev <- factor(md$ypprev, levels = levels(md$yprev))

  fit_2nd <- suppressWarnings(mostm(
    ordered(y) ~ yprev + ypprev + s(time) + tx,
    data = md,
    id_var = "id",
    p2_var = "ypprev",
    absorb = "4",
    engine = "bmostr",
    chains = 2L,
    iter_warmup = 100L,
    iter_sampling = 100L,
    seed = 404L
  ))

  yrep_2a <- posterior_predict(fit_2nd, n_draws = 40L, seed = 21L)
  expect_true(is.matrix(yrep_2a) && is.integer(yrep_2a))
  expect_false(anyNA(yrep_2a))
  expect_equal(nrow(yrep_2a), 40L)
  expect_equal(ncol(yrep_2a), nrow(sim))
  expect_false(anyNA(attr(yrep_2a, "y")))

  # Absorbing state invariant on 2nd-order trajectory (state 4 is absorbing).
  nd_2a <- attr(yrep_2a, "newdata")
  for (pid in unique(nd_2a$id)) {
    cols_p <- which(nd_2a$id == pid)
    cols_p <- cols_p[order(nd_2a$time[cols_p])]
    sub_m <- yrep_2a[, cols_p, drop = FALSE]
    for (s in seq_len(nrow(sub_m))) {
      hit4 <- which(sub_m[s, ] == 4L)
      if (length(hit4) > 0L) {
        expect_true(all(sub_m[s, hit4[1L]:ncol(sub_m)] == 4L))
      }
    }
  }

  # LLN parity vs analytical `avg_sops()` for 2nd-order model (K = 4 states ->
  # fast pure-R second-order SOP reference).
  prof2 <- data.frame(
    yprev = factor(c("2", "3"), levels = levels(md$yprev)),
    ypprev = factor(c("3", "3"), levels = levels(md$yprev)),
    tx = c(0L, 1L)
  )
  big_prof2 <- prof2[rep(1:2, each = 300L), , drop = FALSE]
  rownames(big_prof2) <- NULL
  yrep_2c <- posterior_predict(
    fit_2nd,
    newdata = big_prof2,
    times = 1:6,
    n_draws = 40L,
    seed = 22L
  )
  nd_2c <- attr(yrep_2c, "newdata")
  sop_2 <- as.data.frame(avg_sops(
    fit_2nd,
    newdata = prof2,
    times = 1:6,
    n_draws = 40L,
    summary = "mean",
    seed = 22L
  ))
  max_err_2 <- 0.0
  for (ti in 1:6) {
    cols_t <- which(nd_2c$time == ti)
    vals_t <- as.integer(yrep_2c[, cols_t])
    emp_p <- tabulate(vals_t, nbins = 4L) / length(vals_t)
    ana_sub <- sop_2[sop_2$time == ti, ]
    ana_p <- ana_sub$estimate[match(as.character(1:4), as.character(ana_sub$state))]
    max_err_2 <- max(max_err_2, max(abs(emp_p - ana_p)))
  }
  expect_lt(max_err_2, 0.02)

  # One-step PPC on 2nd-order model.
  yrep_2_1 <- posterior_predict(fit_2nd, type = "one_step", n_draws = 20L, seed = 23L)
  expect_equal(dim(yrep_2_1), c(20L, nrow(md)))
})
