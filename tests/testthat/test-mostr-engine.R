# Native zero-rms tests for the default `"mostr"` engine (`mostr_fit`),
# S3 methods, base R basis functions (`splines::ns()`, `bs()`, `poly()`,
# inline `factor()`), C++ `ns()` bootstrap/SOP paths, and global
# `options(mostr.fast_path = FALSE)` equivalence.

make_mostr_engine_data <- function(n_patients = 140L, times = 1:8, seed = 601L) {
  traj <- withr::with_seed(
    seed,
    make_markov_trajectories(
      n_patients = n_patients,
      times = times,
      n_states = 4,
      thresholds = c(-1.2, 0.0, 1.2),
      allowed_start_state = 1:3,
      absorb = 4,
      treatment_effect = 0.4,
      seed = seed
    )
  )
  pids <- unique(traj$id)
  withr::with_seed(seed + 1L, {
    pat_cov <- data.frame(
      id = pids,
      age = 55 + stats::rnorm(length(pids), 0, 10),
      grp = factor(sample(c("A", "B"), length(pids), replace = TRUE)),
      pw = stats::runif(length(pids), 0.5, 2.0)
    )
  })
  traj <- merge(traj, pat_cov, by = "id", sort = FALSE)
  traj <- traj[order(traj$id, traj$time), , drop = FALSE]
  prepare_markov_data(traj, absorb = 4)
}

test_that("default mostm() uses the native mostr engine and implements all S3 methods without rms", {
  md <- make_mostr_engine_data(n_patients = 100L, times = 1:6, seed = 601L)

  fit <- mostm(
    ordered(y) ~ yprev + splines::ns(time, 3) + tx + age,
    data = md,
    id_var = "id",
    absorb = "4"
  )

  expect_s3_class(fit, "mostr_fit")
  expect_identical(attr(fit, "markov_engine"), "mostr")
  expect_false(isTRUE(fit$fail))

  # Standard S3 methods
  cf <- stats::coef(fit)
  expect_true(is.numeric(cf) && length(cf) == fit$non.slopes + ncol(fit$x))
  expect_true(all(is.finite(cf)))

  V <- stats::vcov(fit)
  expect_true(is.matrix(V) && identical(dim(V), c(length(cf), length(cf))))
  expect_equal(V, t(V), tolerance = 1e-14)
  expect_true(all(diag(V) > 0))
  expect_equal(V, get_vcov_robust(fit), tolerance = 1e-15)

  ll <- stats::logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_identical(attr(ll, "df"), length(cf))
  expect_identical(attr(ll, "nobs"), nrow(md))
  expect_identical(stats::nobs(fit), nrow(md))
  expect_s3_class(stats::terms(fit), "terms")
  expect_true(inherits(stats::formula(fit), "formula"))

  mf <- stats::model.frame(fit)
  expect_true(is.data.frame(mf) && nrow(mf) == nrow(md))

  mm_full <- stats::model.matrix(fit)
  expect_identical(dim(mm_full), c(nrow(fit$x), ncol(fit$x) + 1L))
  mm_sub <- stats::model.matrix(fit, newdata = md[1:5, ])
  expect_equal(unname(mm_sub[, -1L, drop = FALSE]), unname(fit$x[1:5, , drop = FALSE]), tolerance = 1e-13)

  # predict() modes: lp, fitted, fitted.ind
  nd <- md[1:5, ]
  p_lp <- stats::predict(fit, newdata = nd, type = "lp")
  p_cum <- stats::predict(fit, newdata = nd, type = "fitted")
  p_ind <- stats::predict(fit, newdata = nd, type = "fitted.ind")
  expect_identical(dim(p_lp), c(5L, 3L))
  expect_identical(dim(p_cum), c(5L, 3L))
  expect_identical(dim(p_ind), c(5L, 4L))
  expect_equal(p_cum, stats::plogis(p_lp), tolerance = 1e-15)
  expect_equal(unname(rowSums(p_ind)), rep(1, 5L), tolerance = 1e-14)
  expect_true(all(p_ind >= 0 & p_ind <= 1))

  # print / summary / print.summary
  out_print <- utils::capture.output(print(fit))
  expect_true(any(grepl("Markov Ordinal State Transition Model", out_print)))
  sm <- summary(fit)
  expect_s3_class(sm, "summary.mostr_fit")
  expect_true(is.matrix(sm$coefficients))
  expect_identical(
    colnames(sm$coefficients),
    c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
  )
  out_sum <- utils::capture.output(print(sm))
  expect_true(any(grepl("Coefficients:", out_sum)))

  # set_coef()
  cf2 <- cf + 0.01
  fit2 <- set_coef(fit, cf2)
  expect_identical(stats::coef(fit2), cf2)
  expect_error(set_coef(fit, cf[-1L]), class = "mostr_error")
})

test_that("mostr engine supports splines::bs(), stats::poly(), inline factor(), weights, subset, scale, penalty, and intercept-only", {
  skip_on_cran() # Fits 9 separate models on simulated data (> 0.7s); core mostr engine runs on CRAN above.
  md <- make_mostr_engine_data(n_patients = 100L, times = 1:6, seed = 602L)

  # splines::bs(), stats::poly(), inline factor()
  fit_bases <- mostm(
    ordered(y) ~ yprev + splines::bs(time, df = 3) + stats::poly(age, 2) + factor(tx),
    data = md,
    id_var = "id",
    absorb = "4"
  )
  expect_s3_class(fit_bases, "mostr_fit")
  s_bases <- avg_sops(fit_bases, variables = list(tx = c(0, 1)), times = 1:6)
  expect_true(all(is.finite(s_bases$estimate)))
  expect_error(
    inferences(s_bases, method = "delta"),
    class = "mostr_delta_unsupported_engine"
  )
  m_bases <- inferences(s_bases, method = "mvn", n_draws = 12L, seed = 602L)
  expect_true(all(is.finite(m_bases$std.error) & m_bases$std.error >= 0))

  # subset + zero weights + normwt + scale + penalty (scalar & matrix, simple & sandwich)
  md_w <- md
  md_w$w0 <- md_w$pw
  md_w$w0[seq_len(15L)] <- 0

  fit_sub <- mostm(
    ordered(y) ~ yprev + splines::ns(time, 3) + tx + age,
    data = md_w,
    id_var = "id",
    absorb = "4",
    subset = time <= 5,
    weights = w0,
    normwt = TRUE,
    scale = TRUE,
    penalty = 2.0,
    var.penalty = "sandwich"
  )
  expect_s3_class(fit_sub, "mostr_fit")
  expect_true(all(is.finite(stats::coef(fit_sub))))
  expect_true(all(diag(stats::vcov(fit_sub)) > 0))

  p_dim <- ncol(fit_sub$x)
  pm <- diag(1.5, p_dim)
  fit_pm <- mostm(
    ordered(y) ~ yprev + splines::ns(time, 3) + tx + age,
    data = md,
    id_var = "id",
    absorb = "4",
    penalty.matrix = pm,
    var.penalty = "simple"
  )
  expect_s3_class(fit_pm, "mostr_fit")
  expect_true(all(is.finite(stats::coef(fit_pm))))

  # Intercept-only model
  fit_int <- suppressWarnings(mostm(
    ordered(y) ~ 1,
    data = md,
    id_var = "id",
    absorb = "4"
  ))
  expect_s3_class(fit_int, "mostr_fit")
  expect_identical(length(stats::coef(fit_int)), 3L)
  expect_true(all(is.finite(stats::coef(fit_int))))

  # Rank-deficient column errors cleanly via mostr_error
  md_col <- md
  md_col$tx_dup <- md_col$tx * 2
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx + tx_dup,
      data = md_col,
      id_var = "id",
      absorb = "4"
    ),
    class = "mostr_error"
  )
})

test_that("full mostr workflow (SOPs, comparisons, mvn/fwb/bootstrap, plots) runs without rms and refuses delta", {
  skip_on_cran() # The pass depends on the seed.

  md <- make_mostr_engine_data(n_patients = 140L, times = 1:6, seed = 603L)
  fit <- mostm(
    ordered(y) ~ yprev + splines::ns(time, 3) + tx + age,
    data = md,
    id_var = "id",
    absorb = "4"
  )

  ss <- list(home = "1", hosp = c("2", "3"), dead = "4")
  s_ind <- sops(fit, newdata = md[md$time == 1, ][1:4, ], times = 1:6)
  s_avg <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:6)
  st_avg <- avg_state_time(fit, variables = list(tx = c(0, 1)), state_sets = ss, times = 1:6)
  cmp_tis <- avg_comparisons(
    fit,
    variables = list(tx = c(0, 1)),
    estimand = "time_in_state",
    state_sets = ss,
    times = 1:6
  )
  cmp_tb <- avg_comparisons(
    fit,
    variables = list(tx = c(0, 1)),
    estimand = "time_benefit",
    times = 1:6
  )

  expect_error(
    inferences(s_avg, method = "delta", vcov = "unconditional"),
    class = "mostr_delta_unsupported_engine"
  )
  expect_error(
    inferences(s_avg, method = "delta", vcov = "conditional"),
    class = "mostr_delta_unsupported_engine"
  )
  expect_error(
    inferences(s_ind, method = "delta"),
    class = "mostr_delta_unsupported_engine"
  )
  expect_error(
    inferences(st_avg, method = "delta"),
    class = "mostr_delta_unsupported_engine"
  )
  expect_error(
    inferences(cmp_tis, method = "delta"),
    class = "mostr_delta_unsupported_engine"
  )
  s_mvn <- inferences(s_avg, method = "mvn", n_draws = 15L, seed = 11L)
  m_mvn <- inferences(cmp_tb, method = "mvn", n_draws = 15L, seed = 11L)
  m_fwb <- inferences(cmp_tis, method = "fwb", n_draws = 6L, seed = 11L)
  m_boot <- inferences(s_avg, method = "bootstrap", n_draws = 6L, seed = 11L)
  bc <- withr::with_seed(11L, bootstrap_model_coefs(fit, n_draws = 6L, workers = 1L))

  expect_true(all(is.finite(s_mvn$std.error)))
  expect_true(all(is.finite(m_mvn$std.error)))
  expect_true(all(is.finite(m_fwb$std.error)))
  expect_true(all(is.finite(m_boot$std.error)))
  expect_identical(nrow(bc), 6L)

  expect_s3_class(plot_sops(s_mvn), "ggplot")
  expect_s3_class(plot_comparisons(m_fwb), "ggplot")
  expect_s3_class(plot_time(inferences(st_avg, method = "mvn", n_draws = 12L, seed = 11L)), "ggplot")
  expect_s3_class(plot_transitions(fit, times = 1:3), "ggplot")
  expect_s3_class(plot_correlation(fit, times = 1:4), "ggplot")
  expect_s3_class(plot_variogram(fit, times = 1:4), "ggplot")
  expect_s3_class(
    plot_lp_difference(
      fit,
      newdata = data.frame(tx = 0, age = 55),
      variables = list(tx = c(0, 1)),
      times = 1:6
    ),
    "ggplot"
  )
})

test_that("options(mostr.fast_path = FALSE) matches TRUE across fitting, SOPs, comparisons, and bootstrap/FWB", {
  skip_on_cran() # The pass depends on the seed.

  expect_true(mostr:::mostr_use_fast_path())
  expect_error(
    withr::with_options(list(mostr.fast_path = "no"), mostr:::mostr_use_fast_path()),
    class = "mostr_error"
  )
  expect_error(
    withr::with_options(list(mostr.fast_path = NA), mostr:::mostr_use_fast_path()),
    class = "mostr_error"
  )
  expect_error(
    withr::with_options(list(mostr.fast_path = c(TRUE, FALSE)), mostr:::mostr_use_fast_path()),
    class = "mostr_error"
  )

  md <- make_mostr_engine_data(n_patients = 140L, times = 1:6, seed = 604L)
  fml <- ordered(y) ~ yprev + splines::ns(time, 3) * age + tx
  ss <- list(home = "1", hosp = c("2", "3"), dead = "4")

  fit_fast <- withr::with_options(
    list(mostr.fast_path = TRUE),
    mostm(fml, data = md, id_var = "id", absorb = "4")
  )
  fit_ref <- withr::with_options(
    list(mostr.fast_path = FALSE),
    mostm(fml, data = md, id_var = "id", absorb = "4")
  )
  expect_equal(stats::coef(fit_fast), stats::coef(fit_ref), tolerance = 1e-13)
  expect_equal(stats::vcov(fit_fast), stats::vcov(fit_ref), tolerance = 1e-13)

  s_fast <- withr::with_options(
    list(mostr.fast_path = TRUE),
    avg_sops(fit_fast, variables = list(tx = c(0, 1)), times = 1:6)
  )
  s_ref <- withr::with_options(
    list(mostr.fast_path = FALSE),
    avg_sops(fit_ref, variables = list(tx = c(0, 1)), times = 1:6)
  )
  expect_equal(s_fast$estimate, s_ref$estimate, tolerance = 1e-12)

  tb_fast <- withr::with_options(
    list(mostr.fast_path = TRUE),
    avg_comparisons(fit_fast, variables = list(tx = c(0, 1)), estimand = "time_benefit", times = 1:6)
  )
  tb_ref <- withr::with_options(
    list(mostr.fast_path = FALSE),
    avg_comparisons(fit_ref, variables = list(tx = c(0, 1)), estimand = "time_benefit", times = 1:6)
  )
  expect_equal(tb_fast$estimate, tb_ref$estimate, tolerance = 1e-12)

  for (meth in c("mvn", "bootstrap", "fwb")) {
    inf_fast <- withr::with_options(
      list(mostr.fast_path = TRUE),
      inferences(s_fast, method = meth, n_draws = 6L, seed = 31L, workers = 1L)
    )
    inf_ref <- withr::with_options(
      list(mostr.fast_path = FALSE),
      inferences(s_ref, method = meth, n_draws = 6L, seed = 31L, workers = 1L)
    )
    tol_m <- if (meth == "mvn") 1e-12 else 1e-9
    expect_equal(inf_fast$estimate, inf_ref$estimate, tolerance = 1e-12, info = meth)
    expect_equal(inf_fast$std.error, inf_ref$std.error, tolerance = tol_m, info = meth)
    expect_equal(inf_fast$conf.low, inf_ref$conf.low, tolerance = tol_m, info = meth)
    expect_equal(inf_fast$conf.high, inf_ref$conf.high, tolerance = tol_m, info = meth)
  }

  # Fast MVN workers = 1 vs 4 bit-exact parity across sops, avg_sops, avg_state_time,
  # avg_comparisons(sop, time_in_state, time_benefit)
  mvn_objs <- list(
    avg_sops = s_fast,
    sops = sops(fit_fast, newdata = md[md$time == 1, ][1:6, ], times = 1:6),
    avg_st = avg_state_time(fit_fast, variables = list(tx = c(0, 1)), state_sets = ss, times = 1:6),
    cmp_sop = avg_comparisons(fit_fast, variables = list(tx = c(0, 1)), estimand = "sop", state_sets = ss, times = 1:6),
    cmp_tis = avg_comparisons(fit_fast, variables = list(tx = c(0, 1)), estimand = "time_in_state", state_sets = ss, times = 1:6),
    tb = tb_fast
  )
  for (onm in names(mvn_objs)) {
    m1 <- inferences(mvn_objs[[onm]], method = "mvn", n_draws = 20L, seed = 41L, workers = 1L, return_draws = TRUE)
    m4 <- inferences(mvn_objs[[onm]], method = "mvn", n_draws = 20L, seed = 41L, workers = 4L, return_draws = TRUE)
    m_ref <- withr::with_options(
      list(mostr.fast_path = FALSE),
      inferences(mvn_objs[[onm]], method = "mvn", n_draws = 20L, seed = 41L, workers = 1L, return_draws = TRUE)
    )
    expect_identical(as.data.frame(m1), as.data.frame(m4), info = paste(onm, "1T vs 4T"))
    expect_identical(get_draws(m1), get_draws(m4), info = paste(onm, "draws 1T vs 4T"))
    expect_equal(m1$std.error, m_ref$std.error, tolerance = 1e-12, info = paste(onm, "fast vs ref"))
    expect_equal(m1$conf.low, m_ref$conf.low, tolerance = 1e-12, info = paste(onm, "fast vs ref"))
    expect_equal(m1$conf.high, m_ref$conf.high, tolerance = 1e-12, info = paste(onm, "fast vs ref"))
  }

  bc_fast <- withr::with_options(
    list(mostr.fast_path = TRUE),
    withr::with_seed(31L, bootstrap_model_coefs(fit_fast, n_draws = 6L, workers = 1L))
  )
  bc_ref <- withr::with_options(
    list(mostr.fast_path = FALSE),
    withr::with_seed(31L, bootstrap_model_coefs(fit_ref, n_draws = 6L, workers = 1L))
  )
  expect_equal(bc_fast, bc_ref, tolerance = 1e-9)
})

test_that("C++ splines::ns() bootstrap hits 0 fallbacks, matches 1T == 4T bit-for-bit, and matches R refits", {
  skip_on_cran() # The pass depends on the seed.

  md <- make_mostr_engine_data(n_patients = 220L, times = 1:10, seed = 605L)
  ns <- splines::ns

  formulas <- list(
    ns_time_x_age = ordered(y) ~ yprev + splines::ns(time, 4) * age + tx,
    ns_time_plus_ns_age = ordered(y) ~ yprev + splines::ns(time, 4) + splines::ns(age, 4) + tx,
    bare_ns = ordered(y) ~ yprev + ns(time, df = 3) + tx + age,
    fixed_knots_ns = ordered(y) ~ yprev + splines::ns(time, knots = c(4, 7), Boundary.knots = c(1, 10)) + tx + age,
    ns_time_x_ns_age = ordered(y) ~ yprev + splines::ns(time, 3) * splines::ns(age, 3) + tx
  )

  for (nm in names(formulas)) {
    fit <- mostm(formulas[[nm]], data = md, id_var = "id", absorb = "4")
    ref_d <- attr(fit, "markov_refit_data", exact = TRUE)
    ctx <- mostr:::mostr_build_bootstrap_context(fit, ref_d, "id")
    expect_false(is.null(ctx), info = nm)

    bm <- withr::with_seed(88L, mostr:::bootstrap_sample_matrix(ref_d, "id", 10L))
    b1 <- mostr:::mostr_bootstrap_refit_batch(ctx, "bootstrap", bm$pat_mult, n_threads = 1L)
    b4 <- mostr:::mostr_bootstrap_refit_batch(ctx, "bootstrap", bm$pat_mult, n_threads = 4L)
    expect_false(any(b1$fallback), info = nm)
    expect_identical(b1$coef_mat, b4$coef_mat, info = nm)

    if (nm == "fixed_knots_ns") {
      expect_null(b1$draw_knots, info = nm)
    }

    s_pt <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:10)
    r_fast <- inferences(s_pt, method = "bootstrap", n_draws = 10L, seed = 88L, workers = 1L)
    r_ref <- withr::with_options(
      list(mostr.fast_path = FALSE),
      inferences(s_pt, method = "bootstrap", n_draws = 10L, seed = 88L, workers = 1L)
    )
    expect_equal(r_fast$std.error, r_ref$std.error, tolerance = 1e-9, info = nm)
    expect_equal(r_fast$conf.low, r_ref$conf.low, tolerance = 1e-9, info = nm)
    expect_equal(r_fast$conf.high, r_ref$conf.high, tolerance = 1e-9, info = nm)
  }
})

test_that("bootstrap_sample_matrix and fwb_weight_matrix match legacy RNG streams bit-for-bit", {
  skip_on_cran() # The pass depends on the seed.

  md <- make_mostr_engine_data(n_patients = 80L, times = 1:5, seed = 606L)
  B <- 8L

  b_leg <- withr::with_seed(123L, mostr:::fast_group_bootstrap(md, "id", B))
  b_mat <- withr::with_seed(123L, mostr:::bootstrap_sample_matrix(md, "id", B))
  for (b in seq_len(B)) {
    tbl <- mostr:::bootstrap_id_table_from_pos(b_mat$unique_ids, b_mat$sampled_pos[, b], b)
    expect_identical(tbl, b_leg[[b]])
  }

  f_leg <- withr::with_seed(456L, mostr:::generate_fwb_bootstrap_weights(md, "id", B))
  f_mat <- withr::with_seed(456L, mostr:::fwb_weight_matrix(md, "id", B))
  for (b in seq_len(B)) {
    tbl <- mostr:::fwb_weight_table_from_col(f_mat$cluster_ids, f_mat$pat_weights[, b], b)
    expect_equal(tbl, f_leg[[b]], tolerance = 0)
  }
})

test_that("mostr batch refits default to 1 thread and match full R refits across solver modes 0, 1, 6, 7", {
  skip_on_cran() # The pass depends on the seed.

  expect_identical(formals(mostr:::mostr_bootstrap_refit_batch)$n_threads, 1L)

  md <- make_mostr_engine_data(n_patients = 140L, times = 1:6, seed = 607L)
  fit_def <- mostm(
    ordered(y) ~ yprev + splines::ns(time, 3) + tx + splines::ns(age, 3),
    data = md,
    id_var = "id",
    absorb = "4"
  )
  fit_1t <- withr::with_options(
    list(mostr.threads = 1L),
    mostm(
      ordered(y) ~ yprev + splines::ns(time, 3) + tx + splines::ns(age, 3),
      data = md,
      id_var = "id",
      absorb = "4"
    )
  )
  fit_2t <- withr::with_options(
    list(mostr.threads = 2L),
    mostm(
      ordered(y) ~ yprev + splines::ns(time, 3) + tx + splines::ns(age, 3),
      data = md,
      id_var = "id",
      absorb = "4"
    )
  )
  expect_identical(stats::coef(fit_def), stats::coef(fit_1t))
  expect_equal(stats::coef(fit_1t), stats::coef(fit_2t), tolerance = 1e-12)

  ref_d <- attr(fit_def, "markov_refit_data", exact = TRUE)
  ctx <- mostr:::mostr_build_bootstrap_context(fit_def, ref_d, "id")
  bm <- withr::with_seed(812L, mostr:::bootstrap_sample_matrix(ref_d, "id", 5L))
  b_ref <- withr::with_options(
    list(mostr.fast_path = FALSE),
    withr::with_seed(812L, bootstrap_model_coefs(fit_def, n_draws = 5L, workers = 1L))
  )
  fm <- withr::with_seed(813L, mostr:::fwb_weight_matrix(ref_d, "id", 5L))

  for (m in c(0L, 1L, 6L, 7L)) {
    rb1 <- mostr:::mostr_bootstrap_refit_batch(ctx, "bootstrap", bm$pat_mult, n_threads = 1L, solver_mode = m)
    rb2 <- mostr:::mostr_bootstrap_refit_batch(ctx, "bootstrap", bm$pat_mult, n_threads = 2L, solver_mode = m)
    rf1 <- mostr:::mostr_bootstrap_refit_batch(ctx, "fwb", fm$pat_weights, n_threads = 1L, solver_mode = m)
    rf2 <- mostr:::mostr_bootstrap_refit_batch(ctx, "fwb", fm$pat_weights, n_threads = 2L, solver_mode = m)
    expect_false(any(rb1$fallback))
    expect_false(any(rf1$fallback))
    expect_identical(rb1$coef_mat, rb2$coef_mat)
    expect_identical(rf1$coef_mat, rf2$coef_mat)
    expect_equal(unname(t(rb1$coef_mat)), unname(as.matrix(b_ref[, -1L, drop = FALSE])), tolerance = 1e-9)
  }
})

test_that("cpp_mostr_fit protects optional info/vcov/lp outputs across GC", {
  skip_on_cran() # Exercises base::gctorture(); runs in CI across all platforms.
  n <- 120L
  p <- 4L
  X <- matrix(sin(seq_len(n * p) * 0.7), nrow = n, ncol = p)
  y <- as.integer((seq_len(n) - 1L) %% 4L)
  pm <- diag(2.0, p)

  base::gctorture(TRUE)
  on.exit(base::gctorture(FALSE), add = TRUE)
  res <- mostr:::cpp_mostr_fit(
    x = X,
    y = y,
    K = 4L,
    weights = double(),
    offset = double(),
    penalty_matrix = pm,
    initial = double(),
    maxit = 30L,
    objtol = 5e-4,
    gradtol = 1e-3,
    paramtol = 1e10,
    maxetastep = 15,
    compute_vcov = TRUE,
    return_info = TRUE,
    compute_lp = TRUE,
    kmid = 2L,
    scale_grad = TRUE,
    n_grad_scale = n,
    solver_mode = 0L,
    cache_Daa = double(),
    cache_Laa = double(),
    cache_Z = matrix(0, 0L, 0L),
    cache_Ls = matrix(0, 0L, 0L),
    n_threads = 1L
  )
  base::gctorture(FALSE)

  expect_false(isTRUE(res$fail))
  expect_true(is.matrix(res$info_a) && identical(dim(res$info_a), c(3L, 2L)))
  expect_true(is.matrix(res$info_ab) && identical(dim(res$info_ab), c(3L, p)))
  expect_true(is.matrix(res$info_b) && identical(dim(res$info_b), c(p, p)))
  expect_true(is.matrix(res$vcov) && identical(dim(res$vcov), c(3L + p, 3L + p)))
  expect_true(is.numeric(res$lp) && identical(length(res$lp), n))
  expect_true(all(is.finite(res$info_a)) && all(is.finite(res$info_b)))
})
