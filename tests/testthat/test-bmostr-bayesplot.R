# Tests for `bayesplot` and `posterior` compatibility on `bmostr_fit` models
# and draw-bearing `mostr` outputs.

# Deterministic zero-RNG synthetic `bmostr_fit` builder for fast CRAN tests.
make_synthetic_bmostr_fit <- function(
  n_iter = 6L,
  n_chains = 3L,
  K = 4L,
  kmid = 2L,
  with_npo = TRUE,
  with_re = TRUE,
  with_sampler = TRUE
) {
  n_draws <- n_iter * n_chains
  M <- K - 1L
  G <- K - 2L
  ylevels <- as.character(seq_len(K))

  # Deterministic distinct values indexed by (it, ch, var) so any transpose or
  # chain-interleaving bug is immediately caught.
  make_block <- function(n_col, offset) {
    arr <- array(0.0, dim = c(n_iter, n_chains, n_col))
    for (v in seq_len(n_col)) {
      for (ch in seq_len(n_chains)) {
        for (it in seq_len(n_iter)) {
          arr[it, ch, v] <- offset + 0.1 * v + 0.01 * ch + 0.001 * it
        }
      }
    }
    list(arr = arr, mat = matrix(as.double(arr), nrow = n_draws, ncol = n_col))
  }

  blk_alpha <- make_block(1L, 0.5)
  blk_loc <- make_block(3L, -0.4)
  blk_delta <- if (G > 0L) make_block(G, -0.2) else list(arr = NULL, mat = matrix(numeric(0), n_draws, 0L))
  blk_npo <- if (with_npo && G > 0L) make_block(2L, 0.05) else list(arr = NULL, mat = matrix(numeric(0), n_draws, 0L))

  draws_theta <- cbind(blk_alpha$mat, blk_loc$mat, blk_delta$mat, blk_npo$mat)
  anchor_nm <- if (M == 1L) "Intercept" else paste0("y>=", ylevels[kmid + 1L])
  loc_nms <- c("yprev2", "tx", "s(time).lin")
  delta_nms <- if (G > 0L) paste0("log_gap_", seq_len(G)) else character(0)
  npo_nms <- if (with_npo && G > 0L) c("npo_tx_1", "npo_tx_2") else character(0)
  colnames(draws_theta) <- c(anchor_nm, loc_nms, delta_nms, npo_nms)

  hyper_cols <- list()
  hyper_nms <- character(0)
  blk_sds <- make_block(1L, 0.3)
  hyper_cols[[1L]] <- blk_sds$mat
  hyper_nms <- c(hyper_nms, "sds:s(time)")
  if (with_npo && G > 0L) {
    blk_sd_npo <- make_block(1L, 0.25)
    hyper_cols[[length(hyper_cols) + 1L]] <- blk_sd_npo$mat
    hyper_nms <- c(hyper_nms, "sd_non_po:tx")
  }
  draws_re <- list()
  if (with_re) {
    blk_re_c <- make_block(2L, -0.1)
    colnames(blk_re_c$mat) <- c("C1", "C2")
    draws_re[["center:(Intercept)"]] <- blk_re_c$mat

    blk_re_d <- make_block(2L, 0.15)
    colnames(blk_re_d$mat) <- c("D1", "D2")
    draws_re[["diagnosis:tx"]] <- blk_re_d$mat

    blk_sd_c <- make_block(1L, 0.4)
    blk_sd_d <- make_block(1L, 0.2)
    hyper_cols[[length(hyper_cols) + 1L]] <- blk_sd_c$mat
    hyper_cols[[length(hyper_cols) + 1L]] <- blk_sd_d$mat
    hyper_nms <- c(hyper_nms, "sd:center:(Intercept)", "sd:diagnosis:tx")
  }
  draws_hyper <- do.call(cbind, hyper_cols)
  colnames(draws_hyper) <- hyper_nms

  sp <- if (with_sampler) {
    p_cols <- c("accept_stat__", "treedepth__", "stepsize__", "divergent__", "n_leapfrog__", "energy__")
    lapply(seq_len(n_chains), function(ch) {
      m <- matrix(0.0, nrow = n_iter, ncol = length(p_cols), dimnames = list(NULL, p_cols))
      m[, "accept_stat__"] <- 0.8 + 0.01 * ch + 0.005 * seq_len(n_iter)
      m[, "treedepth__"] <- rep(3.0, n_iter)
      m[, "stepsize__"] <- rep(0.15, n_iter)
      m[, "divergent__"] <- rep(0.0, n_iter)
      m[, "n_leapfrog__"] <- rep(7.0, n_iter)
      m[, "energy__"] <- 100.0 + ch + 0.5 * seq_len(n_iter)
      m
    })
  } else {
    NULL
  }

  lp <- if (with_sampler) {
    m <- matrix(0.0, nrow = n_iter, ncol = n_chains)
    for (ch in seq_len(n_chains)) {
      m[, ch] <- -50.0 - ch - 0.1 * seq_len(n_iter)
    }
    m
  } else {
    NULL
  }

  fit <- structure(
    list(
      draws_theta = draws_theta,
      draws_hyper = draws_hyper,
      draws_re = draws_re,
      diagnostics = list(
        n_divergent = 0L,
        max_treedepth_hits = 0L,
        rhat_max = 1.0,
        ess_bulk_min = as.double(n_draws),
        n_draws = as.integer(n_draws),
        chains = as.integer(n_chains),
        iter_warmup = 10L,
        iter_sampling = as.integer(n_iter),
        sampler_params = sp,
        lp = lp
      ),
      nonpo_spec = list(
        K = as.integer(K),
        M = as.integer(M),
        G = as.integer(G),
        kmid = as.integer(kmid),
        p_loc = 3L,
        p_npo = ncol(blk_npo$mat),
        P_tot = ncol(draws_theta)
      ),
      yunique = ylevels,
      non.slopes = as.integer(M),
      kmid = as.integer(kmid),
      interceptRef = as.integer(kmid)
    ),
    class = "bmostr_fit"
  )

  list(
    fit = fit,
    raw_alpha = blk_alpha$arr,
    raw_loc = blk_loc$arr,
    raw_delta = blk_delta$arr,
    raw_npo = blk_npo$arr
  )
}

# =============================================================================
# Fast deterministic CRAN-safe unit tests (no stanli/posterior/bayesplot, zero RNG)
# =============================================================================

test_that("as.array() and as.matrix() on bmostr_fit preserve exact 3D chain order and derived thresholds", {
  syn <- make_synthetic_bmostr_fit(n_iter = 6L, n_chains = 3L, K = 4L, kmid = 2L)
  fit <- syn$fit

  arr <- as.array(fit)
  mat <- as.matrix(fit)

  expect_true(is.array(arr))
  expect_equal(dim(arr)[1L:2L], c(6L, 3L))
  expect_identical(dimnames(arr)$chains, c("chain:1", "chain:2", "chain:3"))
  expect_null(dimnames(arr)$iterations)

  vnames <- dimnames(arr)$parameters
  expect_false(anyDuplicated(vnames) > 0L)
  expect_true(all(c(
    "Intercept[y>=2]", "Intercept[y>=3]", "Intercept[y>=4]",
    "alpha_mid", "yprev2", "tx", "s(time).lin",
    "delta[1]", "delta[2]", "npo_tx_1", "npo_tx_2",
    "sds[s(time)]", "sd_non_po[tx]", "sd[center:(Intercept)]", "sd[diagnosis:tx]",
    "r_center[C1]", "r_center[C2]", "r_diagnosis:tx[D1]", "r_diagnosis:tx[D2]"
  ) %in% vnames))

  # Bit-exact chain/iteration correspondence (max_abs_diff == 0)
  expect_identical(max(abs(arr[, , "alpha_mid"] - syn$raw_alpha[, , 1L])), 0.0)
  expect_identical(max(abs(arr[, , "yprev2"] - syn$raw_loc[, , 1L])), 0.0)
  expect_identical(max(abs(arr[, , "tx"] - syn$raw_loc[, , 2L])), 0.0)
  expect_identical(max(abs(arr[, , "s(time).lin"] - syn$raw_loc[, , 3L])), 0.0)
  expect_identical(max(abs(arr[, , "delta[1]"] - syn$raw_delta[, , 1L])), 0.0)
  expect_identical(max(abs(arr[, , "delta[2]"] - syn$raw_delta[, , 2L])), 0.0)
  expect_identical(max(abs(arr[, , "npo_tx_1"] - syn$raw_npo[, , 1L])), 0.0)

  # Derived baseline threshold identities (kmid = 2, M = 3, G = 2):
  # Intercept[y>=3] == alpha_mid
  # Intercept[y>=2] == alpha_mid + exp(delta[1])
  # Intercept[y>=4] == alpha_mid - exp(delta[2])
  expect_identical(max(abs(arr[, , "Intercept[y>=3]"] - arr[, , "alpha_mid"])), 0.0)
  expect_equal(
    arr[, , "Intercept[y>=2]"],
    arr[, , "alpha_mid"] + exp(arr[, , "delta[1]"]),
    tolerance = 0
  )
  expect_equal(
    arr[, , "Intercept[y>=4]"],
    arr[, , "alpha_mid"] - exp(arr[, , "delta[2]"]),
    tolerance = 0
  )
  expect_true(all(arr[, , "Intercept[y>=2]"] > arr[, , "Intercept[y>=3]"]))
  expect_true(all(arr[, , "Intercept[y>=3]"] > arr[, , "Intercept[y>=4]"]))

  # as.matrix() stacks chain 1 iterations 1..6, chain 2 iterations 1..6, etc.
  expect_true(is.matrix(mat))
  expect_equal(dim(mat), c(18L, length(vnames)))
  expect_identical(colnames(mat), vnames)
  expect_identical(max(abs(mat[1:6, "tx"] - arr[, 1L, "tx"])), 0.0)
  expect_identical(max(abs(mat[7:12, "tx"] - arr[, 2L, "tx"])), 0.0)
  expect_identical(max(abs(mat[13:18, "tx"] - arr[, 3L, "tx"])), 0.0)

  # Binary outcome (K = 2, G = 0) works cleanly
  syn_bin <- make_synthetic_bmostr_fit(n_iter = 4L, n_chains = 2L, K = 2L, kmid = 1L, with_npo = FALSE, with_re = FALSE)
  arr_bin <- as.array(syn_bin$fit)
  expect_equal(dim(arr_bin)[1L:2L], c(4L, 2L))
  expect_true("Intercept[y>=2]" %in% dimnames(arr_bin)$parameters)
  expect_identical(max(abs(arr_bin[, , "Intercept[y>=2]"] - arr_bin[, , "alpha_mid"])), 0.0)

  # Public coef(), vcov(), print(), and summary() expose exact derived baseline
  # intercepts (y>=2..y>=K for K >= 3; "Intercept" for K = 2) with zero raw
  # log_gap_ / alpha_mid / delta[ names, matching draw-by-draw calculations < 1e-14
  derived_k4 <- mostr:::bmostr_derived_thresholds(
    fit$draws_theta, fit$yunique, p_loc = 3L, M = 3L, G = 2L, kmid = 2L
  )
  colnames(derived_k4) <- c("y>=2", "y>=3", "y>=4")
  expected_mat <- cbind(
    derived_k4,
    fit$draws_theta[, c("yprev2", "tx", "s(time).lin", "npo_tx_1", "npo_tx_2"), drop = FALSE]
  )
  cf_med <- stats::coef(fit, summary = "median")
  cf_mn <- stats::coef(fit, summary = "mean")
  V_bm <- stats::vcov(fit)
  sm_bm <- summary(fit)
  expect_identical(names(cf_med), colnames(expected_mat))
  expect_identical(names(cf_mn), colnames(expected_mat))
  expect_identical(rownames(V_bm), colnames(expected_mat))
  expect_identical(colnames(V_bm), colnames(expected_mat))
  expect_identical(rownames(sm_bm$coefficients), colnames(expected_mat))
  expect_false(any(grepl("log_gap_|alpha_mid|^delta\\[", names(cf_med))))
  expect_equal(cf_med, apply(expected_mat, 2L, stats::median), tolerance = 1e-14)
  expect_equal(cf_mn, colMeans(expected_mat), tolerance = 1e-14)
  expect_equal(V_bm, stats::cov(expected_mat), tolerance = 1e-14)
  expect_equal(unname(sm_bm$coefficients[, "Median"]), unname(cf_med), tolerance = 1e-14)
  expect_equal(unname(sm_bm$coefficients[, "Mean"]), unname(cf_mn), tolerance = 1e-14)
  expect_equal(unname(sm_bm$coefficients[, "SD"]), unname(sqrt(diag(V_bm))), tolerance = 1e-14)
  pr_bm <- paste(utils::capture.output(print(fit)), collapse = "\n")
  sm_pr_bm <- paste(utils::capture.output(print(sm_bm)), collapse = "\n")
  expect_match(pr_bm, "y>=2")
  expect_match(sm_pr_bm, "y>=2")
  expect_false(grepl("log_gap_|alpha_mid|delta\\[", pr_bm))
  expect_false(grepl("log_gap_|alpha_mid|delta\\[", sm_pr_bm))

  # Binary K = 2 public naming matches pure-PO mostr_fit ("Intercept")
  cf_bin <- stats::coef(syn_bin$fit)
  expect_identical(names(cf_bin), c("Intercept", "yprev2", "tx", "s(time).lin"))
  expect_identical(rownames(stats::vcov(syn_bin$fit)), names(cf_bin))
  expect_identical(rownames(summary(syn_bin$fit)$coefficients), names(cf_bin))
})

test_that("nuts_params and log_posterior schema and missing-diagnostics refusals work without bayesplot", {
  skip_on_cran() # Synthetic reshaping covered by as.array()/select_posterior_draws() on CRAN (> 0.3s).
  syn <- make_synthetic_bmostr_fit(n_iter = 5L, n_chains = 2L)
  fit <- syn$fit

  np <- mostr:::nuts_params.bmostr_fit(fit)
  expect_s3_class(np, "data.frame")
  expect_identical(names(np), c("Chain", "Iteration", "Parameter", "Value"))
  expect_true(is.integer(np$Chain))
  expect_true(is.integer(np$Iteration))
  expect_true(is.factor(np$Parameter))
  expect_true(is.double(np$Value))
  expect_equal(nrow(np), 2L * 5L * 6L)
  expect_identical(
    levels(np$Parameter),
    c("accept_stat__", "treedepth__", "stepsize__", "divergent__", "n_leapfrog__", "energy__")
  )

  # `pars` filtering
  np_sub <- mostr:::nuts_params.bmostr_fit(fit, pars = c("divergent__", "energy__"))
  expect_equal(nrow(np_sub), 2L * 5L * 2L)
  expect_identical(levels(np_sub$Parameter), c("divergent__", "energy__"))

  expect_error(
    mostr:::nuts_params.bmostr_fit(fit, pars = "nonexistent__"),
    regexp = "Unknown NUTS sampler parameter",
    class = "mostr_error"
  )

  # `log_posterior` schema
  lp <- mostr:::log_posterior.bmostr_fit(fit)
  expect_s3_class(lp, "data.frame")
  expect_identical(names(lp), c("Chain", "Iteration", "Value"))
  expect_true(is.integer(lp$Chain))
  expect_true(is.integer(lp$Iteration))
  expect_true(is.double(lp$Value))
  expect_equal(nrow(lp), 10L)

  # Missing diagnostics refuse clearly
  fit_no_sp <- make_synthetic_bmostr_fit(with_sampler = FALSE)$fit
  expect_error(
    mostr:::nuts_params.bmostr_fit(fit_no_sp),
    regexp = "No NUTS sampler diagnostics",
    class = "mostr_error"
  )
  expect_error(
    mostr:::log_posterior.bmostr_fit(fit_no_sp),
    regexp = "No log-posterior",
    class = "mostr_error"
  )
})

test_that("select_posterior_draws() preserves balanced chains for bmostr_fit", {
  fit <- make_synthetic_bmostr_fit(n_iter = 20L, n_chains = 2L)$fit

  # Full draws
  idx_all <- mostr:::select_posterior_draws(fit, n_draws = NULL)
  expect_identical(as.integer(idx_all), seq_len(40L))
  cm_all <- attr(idx_all, "bmostr_chain_map")
  expect_equal(cm_all$n_chains, 2L)
  expect_equal(cm_all$n_iterations, 20L)
  expect_identical(cm_all$chain, rep(1:2, each = 20L))
  expect_identical(cm_all$iteration, rep(1:20, times = 2L))

  # Deterministic evenly-spaced subsampling (zero RNG)
  idx_det <- mostr:::select_posterior_draws(fit, n_draws = 10L, seed = NULL)
  expect_length(idx_det, 10L)
  cm_det <- attr(idx_det, "bmostr_chain_map")
  expect_equal(cm_det$n_chains, 2L)
  expect_equal(cm_det$n_iterations, 5L)
  expect_identical(cm_det$chain, rep(1:2, each = 5L))
  expect_identical(cm_det$iteration, rep(1:5, times = 2L))
  # Chain 1 indices in 1..20, chain 2 indices in 21..40, identical relative positions
  expect_true(all(idx_det[1:5] >= 1L & idx_det[1:5] <= 20L))
  expect_identical(as.integer(idx_det[6:10] - 20L), as.integer(idx_det[1:5]))

  # Seeded per-chain subsampling is balanced, sorted per chain, reproducible, and restores RNG
  idx_s1 <- mostr:::select_posterior_draws(fit, n_draws = 10L, seed = 42L)
  idx_s2 <- mostr:::select_posterior_draws(fit, n_draws = 10L, seed = 42L)
  expect_identical(idx_s1, idx_s2)
  expect_true(all(diff(idx_s1[1:5]) > 0L))
  expect_true(all(diff(idx_s1[6:10]) > 0L))
  expect_true(all(idx_s1[1:5] <= 20L) && all(idx_s1[6:10] >= 21L))
  expect_equal(attr(idx_s1, "bmostr_chain_map")$n_chains, 2L)
})

test_that("output variable naming, multi-chain/1-chain reshaping, and missing-draws refusal work cleanly", {
  skip_on_cran() # Slow synthetic reshaping & time_in_state checks (> 0.6s); core as.array() checks run on CRAN.
  # 1. markov_avg_comparisons (time_benefit, time_in_state with by, sop with time)
  cmp_tb <- structure(
    data.frame(
      estimand = "time_benefit",
      term = "tx",
      reference_level = 0,
      comparison_level = 1,
      contrast = "1 - 0",
      comparison = "difference",
      estimate = 0.4,
      stringsAsFactors = FALSE
    ),
    class = c("markov_avg_comparisons", "data.frame")
  )
  expect_identical(mostr:::mostr_output_var_names(cmp_tb), "tx=1 - 0")

  # Refuses when no draws stored
  expect_error(as.array(cmp_tb), regexp = "return_draws = TRUE", class = "mostr_error")
  expect_error(as.matrix(cmp_tb), regexp = "return_draws = TRUE", class = "mostr_error")

  cmp_by <- structure(
    data.frame(
      estimand = "sop",
      time = c(28, 28),
      state_set = c("1", "1"),
      term = c("tx", "tx"),
      reference_level = c(0, 0),
      comparison_level = c(1, 1),
      contrast = c("1 - 0", "1 - 0"),
      comparison = c("difference", "difference"),
      diagnosis = c("A", "B"),
      estimate = c(0.1, 0.2),
      stringsAsFactors = FALSE
    ),
    class = c("markov_avg_comparisons", "data.frame")
  )
  expect_identical(
    mostr:::mostr_output_var_names(cmp_by),
    c("tx=1 - 0 [state=1, diagnosis=A, t=28]", "tx=1 - 0 [state=1, diagnosis=B, t=28]")
  )

  # Attach balanced 2-chain draws and verify exact 3D array
  draws_2ch <- expand.grid(row = 1:2, it = 1:4, ch = 1:2)
  draws_df <- data.frame(
    estimand = "sop",
    time = 28,
    state_set = "1",
    term = "tx",
    reference_level = 0,
    comparison_level = 1,
    contrast = "1 - 0",
    comparison = "difference",
    diagnosis = c("A", "B")[draws_2ch$row],
    draw_id = (draws_2ch$ch - 1L) * 4L + draws_2ch$it,
    .chain = draws_2ch$ch,
    .iteration = draws_2ch$it,
    estimate = 10 * draws_2ch$row + draws_2ch$ch + 0.1 * draws_2ch$it,
    stringsAsFactors = FALSE
  )
  attr(cmp_by, "draws") <- draws_df
  arr_2ch <- as.array(cmp_by)
  expect_equal(dim(arr_2ch), c(4L, 2L, 2L))
  expect_identical(dimnames(arr_2ch)$chains, c("chain:1", "chain:2"))
  expect_identical(
    dimnames(arr_2ch)$parameters,
    c("tx=1 - 0 [state=1, diagnosis=A, t=28]", "tx=1 - 0 [state=1, diagnosis=B, t=28]")
  )
  expect_equal(arr_2ch[3L, 2L, 1L], 10 * 1 + 2 + 0.3, tolerance = 0)
  expect_equal(arr_2ch[4L, 1L, 2L], 10 * 2 + 1 + 0.4, tolerance = 0)

  # 1-chain fallback when `.chain`/`.iteration` are absent (e.g. MVN/blrm)
  draws_1ch <- draws_df[, setdiff(names(draws_df), c(".chain", ".iteration"))]
  attr(cmp_by, "draws") <- draws_1ch
  arr_1ch <- as.array(cmp_by)
  expect_equal(dim(arr_1ch), c(8L, 1L, 2L))
  expect_identical(dimnames(arr_1ch)$chains, "chain:1")

  # 2. markov_avg_state_time naming
  st_obj <- structure(
    data.frame(
      state_set = c("1", "2"),
      tx = c(1, 1),
      diagnosis = c("A", "A"),
      estimate = c(3.2, 4.1),
      stringsAsFactors = FALSE
    ),
    class = c("markov_avg_state_time", "data.frame")
  )
  expect_identical(
    mostr:::mostr_output_var_names(st_obj),
    c("state=1 [tx=1, diagnosis=A]", "state=2 [tx=1, diagnosis=A]")
  )
  st_plain <- structure(
    data.frame(state_set = c("1", "2"), estimate = c(3.2, 4.1), stringsAsFactors = FALSE),
    class = c("markov_avg_state_time", "data.frame")
  )
  expect_identical(mostr:::mostr_output_var_names(st_plain), c("state=1", "state=2"))

  # 3. markov_avg_sops and individual markov_sops naming
  asop_obj <- structure(
    data.frame(
      time = c(28, 28),
      state = c("1", "2"),
      tx = c(1, 1),
      estimate = c(0.4, 0.6),
      stringsAsFactors = FALSE
    ),
    class = c("markov_avg_sops", "data.frame")
  )
  expect_identical(
    mostr:::mostr_output_var_names(asop_obj),
    c("state=1 [tx=1, t=28]", "state=2 [tx=1, t=28]")
  )
  ind_sop <- structure(
    data.frame(
      rowid = c(1L, 2L),
      time = c(14, 14),
      state = c("1", "1"),
      estimate = c(0.3, 0.5),
      stringsAsFactors = FALSE
    ),
    class = c("markov_sops", "data.frame")
  )
  expect_identical(
    mostr:::mostr_output_var_names(ind_sop),
    c("state=1 [rowid=1, t=14]", "state=1 [rowid=2, t=14]")
  )

  # 4. time_in_state() handles `.chain` and `.iteration` cleanly on stored draws
  mk_sop_2ch <- function(with_tx = TRUE) {
    grid <- if (with_tx) {
      expand.grid(time = 1:2, state = c("1", "2"), tx = c(0, 1), KEEP.OUT.ATTRS = FALSE)
    } else {
      expand.grid(time = 1:2, state = c("1", "2"), KEEP.OUT.ATTRS = FALSE)
    }
    grid$estimate <- ifelse(grid$state == "1", 0.4, 0.6)
    grid$conf.low <- grid$estimate - 0.05
    grid$conf.high <- grid$estimate + 0.05
    grid$std.error <- 0.02
    d_list <- list()
    k <- 1L
    for (ch in 1:2) {
      for (it in 1:4) {
        di <- grid[, setdiff(names(grid), c("estimate", "conf.low", "conf.high", "std.error")), drop = FALSE]
        di$draw_id <- (ch - 1L) * 4L + it
        di$.chain <- ch
        di$.iteration <- it
        shift <- 0.01 * ch + 0.005 * it
        di$estimate <- ifelse(di$state == "1", 0.4 + shift, 0.6 - shift)
        d_list[[k]] <- di
        k <- k + 1L
      }
    }
    obj <- structure(grid, class = c("markov_avg_sops", "data.frame"))
    attr(obj, "method") <- "posterior"
    attr(obj, "posterior_summary") <- "mean"
    attr(obj, "conf_level") <- 0.95
    attr(obj, "draws") <- do.call(rbind, d_list)
    obj
  }
  tis_tx <- time_in_state(mk_sop_2ch(TRUE), state_sets = "1")
  expect_true(all(c("tx", "total_time", "conf.low", "conf.high", "std.error") %in% names(tis_tx)))
  expect_equal(nrow(tis_tx), 2L)
  expect_true(all(c(".chain", ".iteration", "draw_id") %in% names(attr(tis_tx, "draws"))))
  expect_false(any(c(".chain", ".iteration") %in% names(tis_tx)))

  tis_plain <- time_in_state(mk_sop_2ch(FALSE), state_sets = "1")
  expect_equal(nrow(tis_plain), 1L)
  expect_true(all(c("total_time", "conf.low", "conf.high", "std.error") %in% names(tis_plain)))
  expect_true(all(c(".chain", ".iteration", "draw_id") %in% names(attr(tis_plain, "draws"))))
})

# =============================================================================
# Live `stanli` + `posterior` + `bayesplot` integration tests (skipped on CRAN)
# =============================================================================

test_that("bmostr_fit works seamlessly with posterior and bayesplot (model & outputs)", {
  skip_on_cran() # Uses MCMC sampling via stanli and seed-dependent draws.
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")
  skip_if_not_installed("posterior")
  skip_if_not_installed("bayesplot")

  # Verify bit-exact parity of bmostr_extract_stanli_matrix() against raw stanli draws
  sl_mod <- stanli::stanli_model(
    code = "parameters { vector[2] b; } model { b ~ std_normal(); }",
    seed = 11L
  )
  sl_fit <- stanli::sample_model(
    sl_mod,
    chains = 2L,
    warmup = 30L,
    samples = 40L,
    seed = 11L,
    refresh = 0L
  )
  ext <- mostr:::bmostr_extract_stanli_matrix(sl_fit)
  raw_da <- stanli::as_draws_array(sl_fit, include_sampler = FALSE, inc_warmup = FALSE)
  rebuilt <- array(ext$mat, dim = dim(raw_da), dimnames = dimnames(raw_da))
  expect_identical(max(abs(as.double(rebuilt) - as.double(raw_da))), 0.0)

  # Fit a full-featured bmostr model: s(time), non_po = ~ tx, (1 | center) + (1 + tx || diagnosis)
  sim <- sim_markov("actt2", n_patients = 60L, times = 1:8, seed = 101L)
  md <- prepare_markov_data(sim, absorb = 8)
  ids <- unique(md$id)
  pat_meta <- data.frame(
    id = ids,
    center = factor(paste0("C", ((seq_along(ids) - 1L) %% 4L) + 1L)),
    diagnosis = factor(paste0("D", ((seq_along(ids) - 1L) %% 4L) + 1L)),
    stringsAsFactors = FALSE
  )
  md <- merge(md, pat_meta, by = "id", sort = FALSE)

  fit <- suppressWarnings(mostm(
    ordered(y) ~ yprev + s(time, k = 4) + tx + (1 | center) + (1 + tx || diagnosis),
    data = md,
    non_po = ~ tx,
    id_var = "id",
    absorb = "8",
    engine = "bmostr",
    chains = 2L,
    iter_warmup = 100L,
    iter_sampling = 100L,
    seed = 77L
  ))

  # --- 1. Model-level array/matrix/posterior methods ---
  arr <- as.array(fit)
  expect_equal(dim(arr)[1L:2L], c(100L, 2L))
  vnames <- dimnames(arr)$parameters
  expect_false(anyDuplicated(vnames) > 0L)
  expect_true(all(c(
    "alpha_mid", "tx", "sds[s(time, k = 4)]", "sd_non_po[tx]",
    "sd[center:(Intercept)]", "sd[diagnosis:(Intercept)]", "sd[diagnosis:tx]",
    "r_center[C1]", "r_diagnosis[D1]", "r_diagnosis:tx[D1]"
  ) %in% vnames))

  # Derived baseline thresholds match alpha_mid + exp(delta) and zero-covariate eta
  kmid <- fit$kmid
  M <- fit$non.slopes
  G <- M - 1L
  ylevels <- as.character(fit$yunique)
  int_names <- paste0("Intercept[y>=", ylevels[-1L], "]")
  expect_true(all(int_names %in% vnames))
  expect_identical(max(abs(arr[, , int_names[kmid]] - arr[, , "alpha_mid"])), 0.0)
  for (g in seq_len(G)) {
    expect_equal(
      arr[, , int_names[g]] - arr[, , int_names[g + 1L]],
      exp(arr[, , paste0("delta[", g, "]")]),
      tolerance = 1e-13
    )
  }

  # Exact correspondence between as.array(fit) and stored draws_theta / draws_hyper / draws_re
  mat_tx_from_arr <- as.double(arr[, , "tx"])
  expect_identical(max(abs(mat_tx_from_arr - fit$draws_theta[, "tx"])), 0.0)
  expect_identical(
    max(abs(as.double(arr[, , "sd[center:(Intercept)]"]) - fit$draws_hyper[, "sd:center:(Intercept)"])),
    0.0
  )
  expect_identical(
    max(abs(as.double(arr[, , "r_diagnosis:tx[D1]"]) - fit$draws_re[["diagnosis:tx"]][, "D1"])),
    0.0
  )

  # posterior methods
  da <- posterior::as_draws_array(fit)
  dm <- posterior::as_draws_matrix(fit)
  df <- posterior::as_draws_df(fit)
  d0 <- posterior::as_draws(fit)
  expect_s3_class(da, "draws_array")
  expect_s3_class(dm, "draws_matrix")
  expect_s3_class(df, "draws_df")
  expect_s3_class(d0, "draws_array")
  expect_equal(posterior::nchains(da), 2L)
  expect_equal(posterior::niterations(da), 100L)
  expect_equal(nrow(dm), 200L)
  expect_true(all(c(".chain", ".iteration", ".draw") %in% names(df)))

  sm_fit <- suppressWarnings(posterior::summarise_draws(fit, "mean", "sd", "rhat", "ess_bulk"))
  expect_s3_class(sm_fit, "data.frame")
  expect_true(all(is.finite(sm_fit$rhat)))
  expect_true(all(is.finite(sm_fit$ess_bulk)))

  # bayesplot::nuts_params() & log_posterior()
  np <- bayesplot::nuts_params(fit)
  lp <- bayesplot::log_posterior(fit)
  expect_s3_class(np, "data.frame")
  expect_identical(names(np), c("Chain", "Iteration", "Parameter", "Value"))
  expect_equal(nrow(np), 2L * 100L * 6L)
  expect_s3_class(lp, "data.frame")
  expect_identical(names(lp), c("Chain", "Iteration", "Value"))
  expect_equal(nrow(lp), 200L)

  # Live bayesplot plotting on fit (use temp null PDF device so Rplots.pdf is never written)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  b_trace <- ggplot2::ggplot_build(bayesplot::mcmc_trace(fit, pars = "tx"))
  expect_equal(length(unique(b_trace$data[[1L]]$colour)), 2L)
  expect_no_error(ggplot2::ggplot_build(bayesplot::mcmc_rank_overlay(fit, pars = "tx")))
  expect_no_error(ggplot2::ggplot_build(bayesplot::mcmc_areas(fit, pars = "tx")))
  expect_no_error(ggplot2::ggplot_build(bayesplot::mcmc_intervals(fit, regex_pars = "^sd\\[")))
  expect_no_error(suppressWarnings(suppressMessages(ggplot2::ggplot_build(bayesplot::mcmc_nuts_energy(np)))))
  expect_true(inherits(
    suppressWarnings(suppressMessages(bayesplot::mcmc_nuts_treedepth(np, lp))),
    "grob"
  ))
  expect_true(inherits(
    suppressWarnings(suppressMessages(bayesplot::mcmc_nuts_divergence(np, lp))),
    "grob"
  ))
  expect_true(inherits(
    suppressWarnings(suppressMessages(bayesplot::mcmc_nuts_acceptance(np, lp))),
    "grob"
  ))
  expect_true(inherits(
    suppressWarnings(suppressMessages(bayesplot::mcmc_pairs(fit, pars = c("alpha_mid", "tx"), np = np, lp = lp))),
    "grob"
  ))

  # --- 2. Downstream marginalized & individual outputs (full draws + subsampled draws) ---
  check_output_posterior <- function(res, expected_chains, expected_iter, label) {
    gd <- get_draws(res)
    expect_true(all(c(".chain", ".iteration", "draw_id", "draw") %in% names(gd)), info = label)
    da_res <- posterior::as_draws_array(res)
    expect_equal(posterior::nchains(da_res), expected_chains, info = label)
    expect_equal(posterior::niterations(da_res), expected_iter, info = label)
    expect_s3_class(posterior::as_draws_matrix(res), "draws_matrix")
    expect_s3_class(posterior::as_draws_df(res), "draws_df")
    sm_res <- suppressWarnings(posterior::summarise_draws(res, "mean", "rhat", "ess_bulk"))
    expect_true(all(is.finite(sm_res$rhat)), info = label)
    expect_true(all(is.finite(sm_res$ess_bulk)), info = label)

    expect_no_error(ggplot2::ggplot_build(bayesplot::mcmc_trace(res)))
    b_tr_arr <- ggplot2::ggplot_build(bayesplot::mcmc_trace(as.array(res)))
    expect_equal(length(unique(b_tr_arr$data[[1L]]$colour)), expected_chains, info = label)
    expect_no_error(ggplot2::ggplot_build(bayesplot::mcmc_rank_overlay(res)))
    expect_no_error(ggplot2::ggplot_build(bayesplot::mcmc_rank_overlay(as.array(res))))
    expect_no_error(ggplot2::ggplot_build(bayesplot::mcmc_areas(res)))
    expect_no_error(ggplot2::ggplot_build(bayesplot::mcmc_intervals(res)))
  }

  # Full draws (n_draws = NULL -> 2 chains x 100 iterations)
  cmp_full <- avg_comparisons(
    fit,
    variables = list(tx = c(0, 1)),
    by = "diagnosis",
    estimand = "time_in_state",
    state_sets = list(home = c("1", "2")),
    times = 1:4,
    n_draws = NULL,
    return_draws = TRUE
  )
  check_output_posterior(cmp_full, 2L, 100L, "avg_comparisons full")

  # Subsampled deterministic (n_draws = 80, seed = NULL -> 2 chains x 40 iterations)
  cmp_det <- avg_comparisons(
    fit,
    variables = list(tx = c(0, 1)),
    by = "diagnosis",
    estimand = "time_in_state",
    state_sets = list(home = c("1", "2")),
    times = 1:4,
    n_draws = 80L,
    seed = NULL,
    return_draws = TRUE
  )
  check_output_posterior(cmp_det, 2L, 40L, "avg_comparisons subsampled seed=NULL")

  # Subsampled seeded (n_draws = 80, seed = 42 -> 2 chains x 40 iterations)
  cmp_seed <- avg_comparisons(
    fit,
    variables = list(tx = c(0, 1)),
    by = "diagnosis",
    estimand = "time_in_state",
    state_sets = list(home = c("1", "2")),
    times = 1:4,
    n_draws = 80L,
    seed = 42L,
    return_draws = TRUE
  )
  check_output_posterior(cmp_seed, 2L, 40L, "avg_comparisons subsampled seed=42")

  # avg_sops, avg_state_time (including time_map interpolation), time_in_state, and time_benefit
  asop <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:3, n_draws = 80L, seed = 42L, return_draws = TRUE)
  check_output_posterior(asop, 2L, 40L, "avg_sops")

  # time_in_state() on bmostr_fit avg_sops (discrete & time_map, with & without variables)
  tmap3 <- c("1" = 1, "2" = 2, "3" = 3)
  tis_avg_disc <- time_in_state(asop, state_sets = c("1", "2"))
  expect_equal(nrow(tis_avg_disc), 2L)
  expect_true(all(c("tx", "total_time", "conf.low", "conf.high", "std.error") %in% names(tis_avg_disc)))
  expect_false(any(c(".chain", ".iteration") %in% names(tis_avg_disc)))
  expect_true(all(c(".chain", ".iteration", "draw_id") %in% names(attr(tis_avg_disc, "draws"))))

  tis_avg_tmap <- time_in_state(asop, state_sets = c("1", "2"), time_map = tmap3)
  expect_equal(nrow(tis_avg_tmap), 2L)
  expect_true(all(is.finite(tis_avg_tmap$total_time)))
  expect_true(all(is.finite(tis_avg_tmap$std.error)))
  expect_true(all(c(".chain", ".iteration", "draw_id") %in% names(attr(tis_avg_tmap, "draws"))))

  asop_novar <- avg_sops(fit, times = 1:3, n_draws = 40L, seed = 42L, return_draws = TRUE)
  tis_avg_novar <- time_in_state(asop_novar, state_sets = c("1", "2"))
  expect_equal(nrow(tis_avg_novar), 1L)
  expect_true(all(is.finite(tis_avg_novar$total_time)))
  expect_true(all(c(".chain", ".iteration", "draw_id") %in% names(attr(tis_avg_novar, "draws"))))

  ast <- avg_state_time(
    fit,
    variables = list(tx = c(0, 1)),
    state_sets = list(home = c("1", "2"), dead = "8"),
    times = 1:4,
    time_map = c("1" = 1, "2" = 2, "3" = 3, "4" = 4),
    n_draws = 80L,
    seed = 42L,
    return_draws = TRUE
  )
  check_output_posterior(ast, 2L, 40L, "avg_state_time with time_map")

  tb <- avg_comparisons(
    fit,
    variables = list(tx = c(0, 1)),
    estimand = "time_benefit",
    times = 1:4,
    n_draws = 80L,
    seed = 42L,
    return_draws = TRUE
  )
  check_output_posterior(tb, 2L, 40L, "avg_comparisons time_benefit")

  # Individual sops, time_in_state on sops (discrete & time_map), state_time, comparisons
  nd2 <- md[md$time == 1, ][1:2, ]
  s_ind <- sops(fit, newdata = nd2, times = 1:3, n_draws = 80L, seed = 42L, return_draws = TRUE)
  check_output_posterior(s_ind, 2L, 40L, "individual sops")

  tis_ind_disc <- time_in_state(s_ind, state_sets = c("1", "2"))
  expect_equal(nrow(tis_ind_disc), 2L)
  expect_true(all(is.finite(tis_ind_disc$total_time)))
  expect_true(all(is.finite(tis_ind_disc$std.error)))
  expect_false(any(c(".chain", ".iteration") %in% names(tis_ind_disc)))
  expect_true(all(c(".chain", ".iteration", "draw_id") %in% names(attr(tis_ind_disc, "draws"))))

  tis_ind_tmap <- time_in_state(s_ind, state_sets = c("1", "2"), time_map = tmap3)
  expect_equal(nrow(tis_ind_tmap), 2L)
  expect_true(all(is.finite(tis_ind_tmap$total_time)))
  expect_true(all(is.finite(tis_ind_tmap$std.error)))
  expect_true(all(c(".chain", ".iteration", "draw_id") %in% names(attr(tis_ind_tmap, "draws"))))

  st_ind <- state_time(
    fit,
    newdata = nd2,
    state_sets = list(home = c("1", "2")),
    times = 1:3,
    n_draws = 80L,
    seed = 42L,
    return_draws = TRUE
  )
  check_output_posterior(st_ind, 2L, 40L, "individual state_time")

  c_ind <- comparisons(
    fit,
    newdata = nd2,
    variables = list(tx = c(0, 1)),
    estimand = "time_in_state",
    state_sets = list(home = c("1", "2")),
    times = 1:3,
    n_draws = 80L,
    seed = 42L,
    return_draws = TRUE
  )
  check_output_posterior(c_ind, 2L, 40L, "individual comparisons")
})

test_that("frequentist mostr_fit + inferences(method = 'mvn') works with posterior and bayesplot", {
  skip_on_cran() # Uses MVN simulation draws (seed-dependent).
  skip_if_not_installed("posterior")
  skip_if_not_installed("bayesplot")

  sim <- sim_markov("actt2", n_patients = 80L, times = 1:6, seed = 5L)
  md <- prepare_markov_data(sim, absorb = 8)
  fit <- mostm(
    ordered(y) ~ yprev + splines::ns(time, 3) + tx,
    data = md,
    id_var = "id",
    absorb = "8",
    engine = "mostr"
  )

  cmp_raw <- avg_comparisons(
    fit,
    variables = list(tx = c(0, 1)),
    estimand = "time_in_state",
    state_sets = list(home = c("1", "2"), dead = "8"),
    times = 1:6
  )
  expect_error(as.matrix(cmp_raw), regexp = "return_draws = TRUE", class = "mostr_error")

  cmp_mvn <- inferences(cmp_raw, method = "mvn", n_draws = 40L, seed = 5L, return_draws = TRUE)
  mat <- as.matrix(cmp_mvn)
  arr <- as.array(cmp_mvn)
  expect_equal(dim(mat), c(40L, 2L))
  expect_equal(dim(arr), c(40L, 1L, 2L))
  expect_s3_class(posterior::as_draws_matrix(cmp_mvn), "draws_matrix")
  expect_s3_class(posterior::as_draws_array(cmp_mvn), "draws_array")
  expect_equal(posterior::nchains(posterior::as_draws_array(cmp_mvn)), 1L)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(ggplot2::ggplot_build(bayesplot::mcmc_areas(cmp_mvn)))
  expect_no_error(ggplot2::ggplot_build(bayesplot::mcmc_intervals(cmp_mvn)))
})
