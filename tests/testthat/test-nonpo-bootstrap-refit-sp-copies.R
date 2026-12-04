# With `options(mostr.bootstrap_refit_sp = TRUE)` each bootstrap refit of a
# `non_po` fit re-estimates its smoothing parameters by quasi-REML, whose
# dispersion comes from the patient-clustered score outer product. A patient
# drawn k times is k independent patients in the resample, so it adds
# k * s s' to that outer product. The compiled batch kept it as one cluster of
# weight k, which adds k^2 * s s', inflated the dispersion and over-smoothed
# the draw. Fractional-weighted bootstrap weights are genuine weights on one
# patient and keep the one-cluster treatment.

refit_sp_copies_data <- function() {
  raw <- make_markov_trajectories(
    n_patients = 150,
    times = 1:8,
    seed = 1,
    treatment_effect = -0.5
  )
  prepare_markov_data(raw, absorb = 6)
}

refit_sp_copies_fit <- function(data, ...) {
  mostm(y ~ tx + yprev + time, data = data, id_var = "id", absorb = 6, non_po = ~tx, ...)
}

# Single compiled fit of the rows `rows` of a bootstrap context, with `pat` as
# the patient of each row and the batch's starting values, so that it differs
# from a batch draw only in how the draw is represented. The quasi-REML search
# stops its dispersion update once that changes by under 5%, so fits from
# other starting values (such as mostm() on the resample) agree only roughly.
refit_sp_copies_single <- function(ctx, rows, pat, w) {
  res <- cpp_mostr_nonpo_fit(
    X_loc = ctx$X_loc[rows, , drop = FALSE],
    Z_npo = ctx$Z_npo[rows, , drop = FALSE],
    y = as.integer(ctx$y_int[rows] - 1L),
    K = ctx$K,
    kmid = ctx$kmid,
    weights = as.double(w),
    pat_id = as.integer(pat - 1L),
    term_z_start = ctx$spec$term_z_start,
    term_z_len = ctx$spec$term_z_len,
    term_B_list = ctx$spec$term_B_list,
    S_list = ctx$spec$S_list,
    sp_init = ctx$sp,
    sp_fixed_mask = ctx$sp_fixed_mask,
    use_quasi_reml = ctx$use_quasi_reml,
    theta_init = ctx$theta_init,
    maxit = ctx$maxit,
    gtol = ctx$gtol,
    max_outer = ctx$max_outer,
    reml_tol = ctx$reml_tol,
    compute_vcov = FALSE,
    compute_uncond_vcov = FALSE,
    n_threads = 1L
  )
  list(theta = as.double(res$theta), sp = as.double(res$sp), phi = res$phi)
}

test_that("batch bootstrap refits with refit_sp count a patient drawn k times as k patients", {
  skip_on_cran() # The pass depends on the seed (which patients are redrawn).
  d <- refit_sp_copies_data()
  fit <- refit_sp_copies_fit(d)

  rd <- markov_model_refit_data(fit)
  n_draws <- 3L
  samp <- withr::with_seed(5L, bootstrap_sample_matrix(rd, id_var = "id", n_boot = n_draws))
  ctx <- mostr_nonpo_build_bootstrap_context(fit, rd, "id")
  pw <- samp$pat_mult
  storage.mode(pw) <- "double"
  pw <- pw[match(ctx$pat_ids, as.character(samp$unique_ids)), , drop = FALSE]
  batch <- mostr_nonpo_bootstrap_refit_batch(ctx, "bootstrap", pw, 1L, refit_sp = TRUE)
  expect_true(all(batch$status == 0L))
  # Without a redrawn patient the comparison could not catch the bug.
  expect_true(all(apply(pw, 2L, max) > 1))

  orig_w <- ctx$orig_w_full
  for (b in seq_len(n_draws)) {
    # Materialise the draw: every copy of a patient gets its own id.
    drawn <- rep(seq_len(ctx$n_pat), times = pw[, b])
    rows <- unlist(lapply(drawn, function(p) which(ctx$row_pat_idx == p)))
    pat <- rep(seq_along(drawn), times = vapply(drawn, function(p) sum(ctx$row_pat_idx == p), 1L))
    direct <- refit_sp_copies_single(ctx, rows, pat, orig_w[rows])
    expect_equal(batch$sp_mat[, b], direct$sp, tolerance = 1e-6, info = paste("draw", b))
    expect_equal(batch$theta_mat[, b], direct$theta, tolerance = 1e-6, info = paste("draw", b))
  }

  # A resampled mostm() refit, which starts elsewhere, lands close by.
  ids <- samp$unique_ids[samp$sampled_pos[, 1L]]
  bd <- do.call(rbind, lapply(seq_along(ids), function(i) {
    x <- d[d$id == ids[i], , drop = FALSE]
    x$id <- i
    x
  }))
  hand <- refit_sp_copies_fit(bd)
  expect_identical(hand$nonpo_spec$kmid, fit$nonpo_spec$kmid)
  expect_equal(batch$sp_mat[, 1L], unname(hand$sp), tolerance = 0.2)
})

test_that("batch FWB refits with refit_sp equal a weighted fit on the original patients", {
  skip_on_cran() # The pass depends on the seed (the FWB weights).
  d <- refit_sp_copies_data()
  fit <- refit_sp_copies_fit(d)
  rd <- markov_model_refit_data(fit)
  n_draws <- 2L
  fw <- withr::with_seed(5L, fwb_weight_matrix(rd, id_var = "id", n_boot = n_draws))
  ctx <- mostr_nonpo_build_bootstrap_context(fit, rd, "id")
  pw <- fw$pat_weights[match(ctx$pat_ids, as.character(fw$cluster_ids)), , drop = FALSE]
  batch <- mostr_nonpo_bootstrap_refit_batch(ctx, "fwb", pw, 1L, refit_sp = TRUE)
  expect_true(all(batch$status == 0L))

  for (b in seq_len(n_draws)) {
    dw <- d
    # FWB weights stay genuine weights on the original patients.
    rows <- seq_len(nrow(ctx$X_loc))
    w <- ctx$orig_w_full * pw[ctx$row_pat_idx, b]
    direct <- refit_sp_copies_single(ctx, rows, ctx$row_pat_idx, w)
    expect_equal(batch$sp_mat[, b], direct$sp, tolerance = 1e-6, info = paste("draw", b))
    expect_equal(batch$theta_mat[, b], direct$theta, tolerance = 1e-6, info = paste("draw", b))
  }
})
