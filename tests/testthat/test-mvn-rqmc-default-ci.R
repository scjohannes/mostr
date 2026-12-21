# Tests for Correlation-PCA hash-scrambled Sobol' (RQMC) MVN draws (`n_draws = NULL`
# -> 4096L single-replicate default), default frequentist MVN CIs (`ci = TRUE`)
# across all six prediction functions, default `return_draws = FALSE` on
# `inferences()`, shared per-profile deduplication/chunking (MVN and Bayesian
# `borm`), `null`/`conf_type` on comparisons, and crossed-threshold draw dropping.

test_that("cpp_sobol_owen_normal() has exact 1D stratification, key determinism, and hybrid p > 256 support", {
  # Exact (0, 6, 1)-net 1D dyadic stratification across all 256 supported dims:
  # for 64 points, every bin of size 1/64 in U = pnorm(Z) gets exactly one point.
  Z_256 <- mostr:::cpp_sobol_owen_normal(
    n = 64L,
    dim = 256L,
    key = 12345L
  )
  expect_identical(dim(Z_256), c(64L, 256L))
  expect_true(all(is.finite(Z_256)))
  U_256 <- stats::pnorm(Z_256)
  expect_true(all(U_256 > 0 & U_256 < 1))
  bins <- floor(U_256 * 64)
  all_stratified <- all(vapply(
    seq_len(256L),
    function(j) identical(sort(as.integer(bins[, j])), 0:63),
    logical(1)
  ))
  expect_true(all_stratified)

  # Same key is bit-exact reproducible; different keys produce distinct sequences.
  Z_a1 <- mostr:::cpp_sobol_owen_normal(n = 32L, dim = 12L, key = 11L)
  Z_a2 <- mostr:::cpp_sobol_owen_normal(n = 32L, dim = 12L, key = 11L)
  Z_b <- mostr:::cpp_sobol_owen_normal(n = 32L, dim = 12L, key = 29L)
  expect_identical(Z_a1, Z_a2)
  expect_false(identical(Z_a1, Z_b))

  # Hybrid extension when p > 256 produces finite matrix with expected dimensions.
  p_big <- 260L
  fake_plan <- list(
    beta_hat = rep(0, p_big),
    coef_names = paste0("b", seq_len(p_big)),
    factor_t = diag(p_big),
    p = p_big
  )
  draws_big <- withr::with_seed(
    7L,
    mostr:::generate_mvn_rqmc_draws(fake_plan, 32L)
  )
  expect_identical(dim(draws_big), c(32L, p_big))
  expect_true(all(is.finite(draws_big)))
})

test_that("hybrid p > 256 RQMC extension reproduces target mean and covariance", {
  skip_on_cran() # The pass depends on the seed.
  p_big <- 260L
  beta_hat <- stats::setNames(seq(-1, 1, length.out = p_big), paste0("b", seq_len(p_big)))
  # Build a structured PSD covariance with varying scales and cross-block
  # correlations between leading Sobol' coordinates and trailing RNG coordinates.
  sds <- rep(c(0.5, 1.0, 1.5, 2.0), length.out = p_big)
  R <- diag(p_big)
  R[1L, 257L] <- R[257L, 1L] <- 0.6
  R[2L, 258L] <- R[258L, 2L] <- -0.5
  R[259L, 260L] <- R[260L, 259L] <- 0.45
  R[1L, 2L] <- R[2L, 1L] <- 0.35
  Sigma <- outer(sds, sds) * R
  dimnames(Sigma) <- list(names(beta_hat), names(beta_hat))

  fake_mod <- structure(list(coefficients = beta_hat), class = "fake_mod")
  plan <- with_mocked_bindings(
    get_coef = function(m) m$coefficients,
    mostr:::prepare_mvn_pca_plan(fake_mod, vcov = Sigma)
  )
  draws_big <- withr::with_seed(
    2026L,
    mostr:::generate_mvn_rqmc_draws(plan, 2048L)
  )
  expect_identical(dim(draws_big), c(2048L, p_big))
  expect_true(all(is.finite(draws_big)))

  emp_mean <- colMeans(draws_big)
  emp_cov <- stats::cov(draws_big)
  expect_lt(max(abs(emp_mean - beta_hat) / sds), 0.1)
  rel_var_err <- abs(diag(emp_cov) - diag(Sigma)) / diag(Sigma)
  expect_lt(max(rel_var_err), 0.15)
  check_pairs <- list(c(1L, 257L), c(2L, 258L), c(259L, 260L), c(1L, 2L))
  for (pr in check_pairs) {
    emp_r <- emp_cov[pr[1L], pr[2L]] / sqrt(emp_cov[pr[1L], pr[1L]] * emp_cov[pr[2L], pr[2L]])
    expect_lt(abs(emp_r - R[pr[1L], pr[2L]]), 0.08)
  }
})

test_that("RQMC MVN draws obey Option B RNG semantics and exact reproducibility", {
  case <- make_comparisons_case()
  model <- case$model

  # Explicit `seed` restores caller's `.Random.seed` and is bit-exact reproducible.
  set.seed(2026)
  rng_before <- .Random.seed
  a1 <- avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, n_draws = 64, seed = 42)
  expect_identical(.Random.seed, rng_before)
  a2 <- avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, n_draws = 64, seed = 42)
  expect_identical(a1, a2)

  # `seed = NULL` advances `.Random.seed`.
  set.seed(2026)
  rng_before_null <- .Random.seed
  invisible(avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, n_draws = 16))
  expect_false(identical(.Random.seed, rng_before_null))

  # `ci = FALSE` does NOT advance `.Random.seed`.
  set.seed(2026)
  rng_before_noci <- .Random.seed
  invisible(avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, ci = FALSE))
  expect_identical(.Random.seed, rng_before_noci)

  # `set.seed()` outside reproduces `seed = NULL` calls identically.
  s1 <- withr::with_seed(
    99,
    avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, n_draws = 64)
  )
  s2 <- withr::with_seed(
    99,
    avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, n_draws = 64)
  )
  expect_identical(s1, s2)

  # Option B: two consecutive `seed = NULL` calls draw independent scramble keys
  # rather than repeating identical finite-D quantile offsets.
  withr::with_seed(123, {
    u1 <- avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, n_draws = 64)
    u2 <- avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, n_draws = 64)
  })
  expect_equal(u1$estimate, u2$estimate)
  expect_false(identical(u1$conf.low, u2$conf.low))

  # Nested `inferences(avg_sops(..., ci = FALSE), seed = 7)` matches separated calls identically.
  sep_obj <- avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, ci = FALSE)
  sep_inf <- inferences(sep_obj, method = "mvn", n_draws = 32, seed = 7)
  nest_inf <- inferences(
    avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, ci = FALSE),
    method = "mvn",
    n_draws = 32,
    seed = 7
  )
  expect_identical(nest_inf$conf.low, sep_inf$conf.low)
  expect_identical(nest_inf$std.error, sep_inf$std.error)
  expect_null(attr(sep_inf, "draws"))

  # Fixed `n_draws = 64L` and `100L` are bit-exact deterministic with `seed`.
  for (nd_fixed in c(64L, 100L)) {
    res_f1 <- avg_sops(
      model,
      variables = list(tx = c(0, 1)),
      times = 1:2,
      n_draws = nd_fixed,
      seed = 55
    )
    res_f2 <- avg_sops(
      model,
      variables = list(tx = c(0, 1)),
      times = 1:2,
      n_draws = nd_fixed,
      seed = 55
    )
    expect_identical(res_f1, res_f2, info = paste("n_draws =", nd_fixed))
    expect_identical(attr(res_f1, "n_draws"), nd_fixed)
  }
})

test_that("all six frequentist prediction functions compute default MVN CIs and support ci = FALSE", {
  case <- make_comparisons_case()
  model <- case$model
  nd <- case$profiles[1:3, , drop = FALSE]

  calls <- list(
    sops = function(...) sops(model, newdata = nd, times = 1:2, ...),
    avg_sops = function(...) avg_sops(model, newdata = nd, variables = list(tx = c(0, 1)), times = 1:2, ...),
    state_time = function(...) state_time(model, newdata = nd, state_sets = "1", times = 1:2, ...),
    avg_state_time = function(...) avg_state_time(model, newdata = nd, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:2, ...),
    comparisons = function(...) comparisons(model, newdata = nd, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:2, ...),
    avg_comparisons = function(...) avg_comparisons(model, newdata = nd, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:2, ...)
  )

  for (nm in names(calls)) {
    # Default ci = TRUE (using small fixed n_draws here for fast CRAN checks;
    # default n_draws = NULL -> 4096L is verified below).
    res_ci <- calls[[nm]](n_draws = 16, seed = 11)
    expect_contains(
      names(res_ci),
      c("estimate", "std.error", "conf.low", "conf.high")
    )
    expect_identical(attr(res_ci, "method"), "mvn", info = nm)
    expect_identical(attr(res_ci, "n_draws"), 16L, info = nm)
    expect_null(attr(res_ci, "draws"), info = nm)
    expect_true(all(is.finite(res_ci$std.error) & res_ci$std.error >= 0), info = nm)
    expect_true(all(res_ci$conf.low <= res_ci$conf.high), info = nm)

    # ci = FALSE returns point estimates only with zero inference metadata and
    # leaves `.Random.seed` untouched.
    set.seed(77)
    rng_before <- .Random.seed
    res_pt <- calls[[nm]](ci = FALSE)
    expect_identical(.Random.seed, rng_before, info = nm)
    expect_false(any(c("std.error", "conf.low", "conf.high") %in% names(res_pt)), info = nm)
    expect_null(attr(res_pt, "method"), info = nm)
    expect_equal(res_ci$estimate, res_pt$estimate, info = nm)
  }

  # return_draws = TRUE attaches draws extractable with get_draws()
  expect_s3_class(get_draws(calls$avg_sops(n_draws = 16, seed = 11, return_draws = TRUE)), "data.frame")
  expect_s3_class(get_draws(calls$comparisons(n_draws = 16, seed = 11, return_draws = TRUE)), "data.frame")

  # ci = FALSE rejects malformed `seed`, allows `n_draws = NULL`, rejects invalid
  # non-NULL `n_draws`, and warns on `return_draws = TRUE`.
  expect_error(
    avg_sops(model, times = 1:2, ci = FALSE, seed = 1.5),
    class = "mostr_error"
  )
  expect_no_error(
    avg_sops(model, times = 1:2, ci = FALSE, n_draws = NULL)
  )
  expect_error(
    avg_sops(model, times = 1:2, ci = FALSE, n_draws = "invalid"),
    class = "mostr_error"
  )
  expect_warning(
    pt_warn <- avg_sops(model, times = 1:2, ci = FALSE, return_draws = TRUE),
    "return_draws = TRUE"
  )
  expect_null(attr(pt_warn, "draws"))

  # Unused comparison variable short-circuits BEFORE MVN draws and returns NA uncertainty.
  nd_unused <- nd
  nd_unused$note <- c(0, 1, 0)
  with_mocked_bindings(
    run_mvn_rqmc_draws = function(...) {
      stop("run_mvn_rqmc_draws() should not be called for an unused variable")
    },
    run_mvn_chunked_profile_draws = function(...) {
      stop("run_mvn_chunked_profile_draws() should not be called for an unused variable")
    },
    {
      u_avg <- avg_comparisons(
        model,
        newdata = nd_unused,
        variables = list(note = c(0, 1)),
        state_sets = "1",
        times = 1:2
      )
      expect_true(all(u_avg$estimate == 0))
      expect_true(all(is.na(u_avg$std.error)))
      expect_true(all(is.na(u_avg$conf.low)))
      expect_true(all(is.na(u_avg$conf.high)))

      u_prof <- comparisons(
        model,
        newdata = nd_unused,
        variables = list(note = c(0, 1)),
        state_sets = "1",
        times = 1:2
      )
      expect_true(all(u_prof$estimate == 0))
      expect_true(all(is.na(u_prof$std.error)))
      expect_true(all(is.na(u_prof$conf.low)))
      expect_true(all(is.na(u_prof$conf.high)))
    }
  )

  # conf_type = "logit", ci = NA, and non-numeric n_draws are refused.
  expect_error(
    avg_sops(model, times = 1:2, conf_type = "logit"),
    "delta",
    class = "mostr_error"
  )
  expect_error(
    avg_sops(model, times = 1:2, ci = NA),
    "`ci` must be `TRUE` or `FALSE`.",
    class = "mostr_error"
  )
  for (bad_nd in list("all", 1L, 2.5, Inf, NA)) {
    expect_error(
      avg_sops(model, times = 1:2, n_draws = bad_nd),
      class = "mostr_error"
    )
    expect_error(
      sops(model, newdata = nd, times = 1:2, n_draws = bad_nd),
      class = "mostr_error"
    )
    expect_error(
      inferences(
        avg_sops(model, times = 1:2, ci = FALSE),
        method = "mvn",
        n_draws = bad_nd
      ),
      class = "mostr_error"
    )
    expect_error(
      inferences(
        avg_sops(model, times = 1:2, ci = FALSE),
        method = "bootstrap",
        n_draws = bad_nd
      ),
      class = "mostr_error"
    )
  }
})

test_that("n_draws = NULL defaults to 4096L for MVN and 1000L for bootstrap/fwb, and inferences() defaults to return_draws = FALSE", {
  case <- make_comparisons_case()
  model <- case$model

  # Default omitted / NULL n_draws resolves to 4096L single-replicate RQMC
  # across avg_sops, avg_state_time, avg_comparisons, and inferences(method = "mvn").
  res_default <- avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, seed = 101)
  res_explicit <- avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, n_draws = 4096L, seed = 101)
  expect_identical(attr(res_default, "n_draws"), 4096L)
  expect_identical(res_default, res_explicit)

  res_time <- avg_state_time(
    model,
    variables = list(tx = c(0, 1)),
    state_sets = list(alive = c("1", "2")),
    times = 1:3,
    time_map = case$time_map,
    seed = 102
  )
  expect_identical(attr(res_time, "n_draws"), 4096L)

  res_tb <- avg_comparisons(
    model,
    variables = list(tx = c(0, 1)),
    estimand = "time_benefit",
    times = 1:3,
    seed = 103
  )
  expect_identical(attr(res_tb, "n_draws"), 4096L)

  pt <- avg_sops(model, variables = list(tx = c(0, 1)), times = 1:3, ci = FALSE)
  inf_mvn <- inferences(pt, method = "mvn", seed = 101)
  expect_identical(attr(inf_mvn, "n_draws"), 4096L)
  expect_null(attr(inf_mvn, "draws"))
  expect_equal(inf_mvn$conf.low, res_default$conf.low, tolerance = 1e-12)
  expect_equal(inf_mvn$conf.high, res_default$conf.high, tolerance = 1e-12)

  # Bootstrap and FWB default `n_draws = NULL` -> 1000L and `return_draws = FALSE`.
  for (meth in c("bootstrap", "fwb")) {
    seen <- NULL
    with_mocked_bindings(
      inferences_bootstrap = function(object, method, n_boot, return_draws, ...) {
        seen <<- list(n_boot = n_boot, return_draws = return_draws)
        object
      },
      inferences(pt, method = meth, n_draws = NULL)
    )
    expect_identical(seen$n_boot, 1000L, info = meth)
    expect_identical(seen$return_draws, FALSE, info = meth)
  }
})

test_that("inferences(sops(fit, ci = FALSE)) succeeds on 200 profiles (22,400 rows) under default return_draws = FALSE", {
  skip_on_cran()
  d200 <- prepare_markov_data(
    sim_markov("actt2", n = 200, times = 1:14, seed = 1),
    absorb = 8
  )
  fit200 <- mostm(
    ordered(y) ~ yprev + rms::rcs(time, 3) + tx,
    data = d200,
    id_var = "id",
    absorb = "8"
  )
  s_pt <- sops(fit200, times = 1:14, ci = FALSE)
  expect_identical(nrow(s_pt), 200L * 14L * 8L)

  # Default return_draws = FALSE uses profile deduplication + chunking cleanly.
  s_ci <- inferences(s_pt, seed = 1)
  expect_identical(attr(s_ci, "n_draws"), 4096L)
  expect_null(attr(s_ci, "draws"))
  expect_true(all(is.finite(s_ci$std.error)))
  expect_true(all(s_ci$conf.low <= s_ci$conf.high))

  # Explicit return_draws = TRUE enforces `mostr.max_sops_draw_cells` on the
  # full 22,400 x 4,096 = 91,750,400 draw cells (> 5e7 default cap).
  expect_error(
    inferences(s_pt, seed = 1, return_draws = TRUE),
    "mostr.max_sops_draw_cells",
    class = "mostr_error"
  )
})

test_that("inferences() override after default-CI avg_*() works across delta, bootstrap, fwb, and mvn", {
  skip_on_cran()
  case <- make_comparisons_case()
  model <- case$model

  objs <- list(
    avg_sops = avg_sops(model, variables = list(tx = c(0, 1)), times = 1:2, n_draws = 32, seed = 21),
    avg_state_time = avg_state_time(model, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:2, n_draws = 32, seed = 22),
    avg_comparisons = avg_comparisons(model, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:2, n_draws = 32, seed = 23)
  )

  for (nm in names(objs)) {
    obj <- objs[[nm]]
    expect_identical(attr(obj, "n_crossed_draws"), 0L, info = nm)

    # delta override clears n_crossed_draws
    res_delta <- inferences(obj, method = "delta", vcov = "conditional")
    expect_identical(attr(res_delta, "method"), "delta", info = paste(nm, "delta"))
    expect_null(attr(res_delta, "n_crossed_draws"), info = paste(nm, "delta"))

    # bootstrap override clears n_crossed_draws
    res_boot <- suppressWarnings(inferences(obj, method = "bootstrap", n_draws = 3, seed = 31))
    expect_identical(attr(res_boot, "method"), "bootstrap", info = paste(nm, "bootstrap"))
    expect_null(attr(res_boot, "n_crossed_draws"), info = paste(nm, "bootstrap"))

    # fwb override clears n_crossed_draws
    res_fwb <- suppressWarnings(inferences(obj, method = "fwb", n_draws = 3, seed = 32))
    expect_identical(attr(res_fwb, "method"), "fwb", info = paste(nm, "fwb"))
    expect_null(attr(res_fwb, "n_crossed_draws"), info = paste(nm, "fwb"))

    # mvn override updates n_draws cleanly
    res_mvn <- inferences(obj, method = "mvn", n_draws = 16, seed = 33)
    expect_identical(attr(res_mvn, "method"), "mvn", info = paste(nm, "mvn"))
    expect_identical(attr(res_mvn, "n_draws"), 16L, info = paste(nm, "mvn"))
    expect_identical(attr(res_mvn, "n_crossed_draws"), 0L, info = paste(nm, "mvn"))
  }
})

test_that("comparisons() and avg_comparisons() support null and conf_type matching inferences()", {
  case <- make_comparisons_case()
  model <- case$model
  nd <- case$profiles[1:2, , drop = FALSE]

  # Default conf_type = "auto" (perc) gives no Wald test columns; explicit numeric
  # null warns just like inferences().
  c_perc <- avg_comparisons(
    model,
    variables = list(tx = c(0, 1)),
    state_sets = "1",
    times = 1:3,
    n_draws = 32,
    seed = 5
  )
  expect_false(any(c("statistic", "p.value", "s.value") %in% names(c_perc)))
  expect_warning(
    avg_comparisons(
      model,
      variables = list(tx = c(0, 1)),
      state_sets = "1",
      times = 1:3,
      n_draws = 32,
      seed = 5,
      null = 0
    ),
    "percentile intervals are reported without a test"
  )

  # conf_type = "wald" with default null = "auto" tests against 0 (difference) / 1 (ratio).
  c_wald_diff <- avg_comparisons(
    model,
    variables = list(tx = c(0, 1)),
    state_sets = "1",
    times = 1:3,
    n_draws = 32,
    seed = 5,
    conf_type = "wald"
  )
  expect_identical(attr(c_wald_diff, "null"), 0)
  expect_contains(names(c_wald_diff), c("statistic", "p.value", "s.value"))
  expect_equal(c_wald_diff$statistic, c_wald_diff$estimate / c_wald_diff$std.error)

  c_wald_custom <- avg_comparisons(
    model,
    variables = list(tx = c(0, 1)),
    state_sets = "1",
    times = 1:3,
    n_draws = 32,
    seed = 5,
    conf_type = "wald",
    null = 0.05
  )
  expect_identical(attr(c_wald_custom, "null"), 0.05)
  expect_equal(
    c_wald_custom$statistic,
    (c_wald_custom$estimate - 0.05) / c_wald_custom$std.error
  )

  c_wald_ratio <- comparisons(
    model,
    newdata = nd,
    variables = list(tx = c(0, 1)),
    state_sets = "1",
    comparison = "ratio",
    times = 1:3,
    n_draws = 32,
    seed = 5,
    conf_type = "wald"
  )
  expect_identical(attr(c_wald_ratio, "null"), 1)
  expect_error(
    avg_comparisons(
      model,
      variables = list(tx = c(0, 1)),
      state_sets = "1",
      comparison = "ratio",
      times = 1:3,
      null = 0
    ),
    "Ratio comparisons cannot be tested against `null = 0`.",
    class = "mostr_error"
  )

  # Matches inferences(..., method = "mvn", conf_type = "wald", null = 0.05) identically.
  via_inf <- inferences(
    avg_comparisons(
      model,
      variables = list(tx = c(0, 1)),
      state_sets = "1",
      times = 1:3,
      ci = FALSE
    ),
    method = "mvn",
    n_draws = 32,
    seed = 5,
    conf_type = "wald",
    null = 0.05,
    return_draws = FALSE
  )
  cols_cmp <- c(
    "estimate",
    "std.error",
    "conf.low",
    "conf.high",
    "statistic",
    "p.value",
    "s.value"
  )
  expect_identical(
    as.data.frame(c_wald_custom)[, cols_cmp],
    as.data.frame(via_inf)[, cols_cmp]
  )
  expect_identical(attr(c_wald_custom, "null"), attr(via_inf, "null"))
  expect_identical(attr(c_wald_custom, "n_draws"), attr(via_inf, "n_draws"))
})

test_that("borm refuses ci = FALSE, uses all stored draws when n_draws = NULL, and rejects string n_draws", {
  coefficients <- rbind(
    c(0.5, -0.5, 0.4, 1.2),
    c(2, 1, -0.8, -1.1),
    c(-0.4, -2, 1.5, 0.2)
  )
  colnames(coefficients) <- c("y>=2", "y>=3", "tx", "time")
  model <- fake_borm(coefficients)
  profiles <- data.frame(
    id = c("a", "b"),
    tx = c(0, 1),
    yprev = factor(c(1, 2), levels = 1:3),
    time = 1
  )
  local_mocked_bindings(borm_design_matrix = fake_borm_design(c("tx", "time")))

  expect_error(
    sops(model, newdata = profiles, times = 1:2, ci = FALSE),
    "`ci = FALSE` applies only to frequentist models",
    class = "mostr_error"
  )
  expect_error(
    avg_sops(model, newdata = profiles, times = 1:2, ci = FALSE),
    "`ci = FALSE` applies only to frequentist models",
    class = "mostr_error"
  )
  expect_error(
    state_time(model, newdata = profiles, times = 1:2, state_sets = "1", ci = FALSE),
    "`ci = FALSE` applies only to frequentist models",
    class = "mostr_error"
  )
  expect_error(
    avg_state_time(model, newdata = profiles, times = 1:2, state_sets = "1", ci = FALSE),
    "`ci = FALSE` applies only to frequentist models",
    class = "mostr_error"
  )
  expect_error(
    comparisons(model, newdata = profiles, variables = list(tx = c(0, 1)), times = 1:2, ci = FALSE),
    "`ci = FALSE` applies only to frequentist models",
    class = "mostr_error"
  )
  expect_error(
    avg_comparisons(model, newdata = profiles, variables = list(tx = c(0, 1)), times = 1:2, ci = FALSE),
    "`ci = FALSE` applies only to frequentist models",
    class = "mostr_error"
  )

  # Default n_draws = NULL uses all stored posterior draws (3 here).
  out_small <- avg_sops(model, newdata = profiles, times = 1:2, seed = 1)
  expect_identical(attr(out_small, "method"), "posterior")
  expect_identical(attr(out_small, "n_draws"), 3L)

  # When > 100 stored draws exist (120 draws), default omitted n_draws and
  # explicit n_draws = NULL both use all 120 stored draws; an integer subsamples.
  coefs_120 <- coefficients[rep(seq_len(3L), times = 40L), , drop = FALSE]
  model_120 <- fake_borm(coefs_120)
  out_120 <- avg_sops(model_120, newdata = profiles, times = 1:2, seed = 1)
  out_120_null <- avg_sops(model_120, newdata = profiles, times = 1:2, n_draws = NULL, seed = 1)
  expect_identical(attr(out_120, "method"), "posterior")
  expect_identical(attr(out_120, "n_draws"), 120L)
  expect_identical(out_120, out_120_null)

  out_sub <- avg_sops(model_120, newdata = profiles, times = 1:2, n_draws = 25L, seed = 1)
  expect_identical(attr(out_sub, "n_draws"), 25L)

  # Non-numeric n_draws values are refused cleanly on borm.
  for (bad_nd in list("all", 0L, 1.5, Inf)) {
    expect_error(
      avg_sops(model, newdata = profiles, times = 1:2, n_draws = bad_nd),
      class = "mostr_error"
    )
    expect_error(
      mostr:::select_posterior_draws(model, n_draws = bad_nd),
      class = "mostr_error"
    )
  }

  # Explicit numeric null on borm warns just like inferences()
  expect_warning(
    avg_comparisons(
      model,
      newdata = profiles,
      variables = list(tx = c(0, 1)),
      times = 1:2,
      n_draws = 3,
      seed = 1,
      null = 0
    ),
    "Wald null tests are not computed for Bayesian posterior outputs."
  )
})

test_that("avg_state_time() and avg_comparisons() RQMC MVN match compiled C++ vs pure-R engine", {
  case <- make_comparisons_case()
  model <- case$model
  vars <- list(tx = c(0, 1))

  withr::local_options(list(mostr.threads = 1L))

  check_parity <- function(expr, label) {
    res_cpp <- withr::with_options(list(mostr.use_r_engine = FALSE), eval(expr))
    res_r <- withr::with_options(list(mostr.use_r_engine = TRUE), eval(expr))
    expect_identical(attr(res_cpp, "n_draws"), attr(res_r, "n_draws"), info = label)
    for (col in c("estimate", "std.error", "conf.low", "conf.high")) {
      expect_equal(res_cpp[[col]], res_r[[col]], tolerance = 1e-12, info = paste(label, col))
    }
  }

  check_parity(
    quote(avg_state_time(model, variables = vars, state_sets = list(alive = c("1", "2")), times = 1:3, n_draws = 64, seed = 61)),
    "avg_state_time visits"
  )
  check_parity(
    quote(avg_state_time(model, variables = vars, state_sets = list(alive = c("1", "2")), times = 1:3, time_map = case$time_map, n_draws = 64, seed = 62)),
    "avg_state_time time_map"
  )
  check_parity(
    quote(avg_comparisons(model, variables = vars, state_sets = "1", times = 1:3, n_draws = 64, seed = 63)),
    "avg_comparisons sop"
  )
  check_parity(
    quote(avg_comparisons(model, variables = vars, estimand = "time_in_state", state_sets = list(alive = c("1", "2")), times = 1:3, time_map = case$time_map, n_draws = 64, seed = 64)),
    "avg_comparisons time_in_state"
  )
  check_parity(
    quote(avg_comparisons(model, variables = vars, estimand = "time_benefit", times = 1:3, n_draws = 64, seed = 65)),
    "avg_comparisons time_benefit"
  )
})

test_that("per-profile MVN chunks within posterior_working_bytes (including baseline-only state sets) and guards return_draws = TRUE", {
  skip_on_cran()
  case <- make_comparisons_case()
  model <- case$model
  # Include repeated profiles + distinct covariates to exercise both dedup and chunking.
  nd <- case$profiles[c(1:8, 1:4), , drop = FALSE]
  nd$id <- seq_len(nrow(nd))

  # 1) With return_draws = FALSE, a tiny `mostr.max_sops_draw_cells` does NOT block
  #    or warn on per-profile sops(), state_time(), or comparisons().
  withr::with_options(list(mostr.max_sops_draw_cells = 100), {
    expect_no_warning(
      s_small <- sops(model, newdata = nd, times = 1:3, n_draws = 32, seed = 71)
    )
    expect_contains(names(s_small), c("std.error", "conf.low", "conf.high"))
    expect_no_warning(
      t_small <- state_time(model, newdata = nd, state_sets = "1", times = 1:3, n_draws = 32, seed = 72)
    )
    expect_contains(names(t_small), c("std.error", "conf.low", "conf.high"))
    expect_no_warning(
      c_small <- comparisons(model, newdata = nd, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:3, n_draws = 32, seed = 73)
    )
    expect_contains(names(c_small), c("std.error", "conf.low", "conf.high"))
  })

  # 2) Multi-chunk (`posterior_working_bytes` small) vs single-chunk (`256 MB`)
  #    matches to <= 1e-12 across sops(), state_time(), and comparisons(),
  #    both with return_draws = FALSE and return_draws = TRUE.
  check_chunk_parity <- function(expr, label) {
    unchunked <- withr::with_options(
      list(mostr.posterior_working_bytes = 256 * 1024^2),
      eval(expr)
    )
    chunked <- withr::with_options(
      list(mostr.posterior_working_bytes = 2e3),
      eval(expr)
    )
    expect_identical(attr(chunked, "n_draws"), attr(unchunked, "n_draws"), info = label)
    expect_identical(attr(chunked, "n_successful"), attr(unchunked, "n_successful"), info = label)
    expect_identical(attr(chunked, "n_crossed_draws"), attr(unchunked, "n_crossed_draws"), info = label)
    for (col in c("estimate", "std.error", "conf.low", "conf.high")) {
      expect_equal(chunked[[col]], unchunked[[col]], tolerance = 1e-12, info = paste(label, col))
    }
    if (!is.null(attr(unchunked, "draws"))) {
      expect_equal(get_draws(chunked)$draw, get_draws(unchunked)$draw, tolerance = 1e-12, info = paste(label, "draws"))
    }
  }

  check_chunk_parity(
    quote(sops(model, newdata = nd, times = 1:3, n_draws = 32, seed = 74)),
    "sops chunked"
  )
  check_chunk_parity(
    quote(sops(model, newdata = nd, times = 1:3, n_draws = 32, seed = 74, return_draws = TRUE)),
    "sops chunked return_draws"
  )
  check_chunk_parity(
    quote(state_time(model, newdata = nd, state_sets = "1", times = 1:3, n_draws = 32, seed = 75)),
    "state_time chunked"
  )
  check_chunk_parity(
    quote(state_time(model, newdata = nd, state_sets = "1", times = 1:3, n_draws = 32, seed = 75, return_draws = TRUE)),
    "state_time chunked return_draws"
  )
  check_chunk_parity(
    quote(comparisons(model, newdata = nd, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:3, n_draws = 32, seed = 76)),
    "comparisons sop chunked"
  )
  check_chunk_parity(
    quote(comparisons(model, newdata = nd, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:3, n_draws = 32, seed = 76, return_draws = TRUE)),
    "comparisons sop chunked return_draws"
  )
  check_chunk_parity(
    quote(comparisons(model, newdata = nd, variables = list(tx = c(0, 1)), estimand = "time_benefit", times = 1:3, n_draws = 32, seed = 77)),
    "comparisons time_benefit chunked"
  )

  # 3) Baseline-only (unfitted) starting state in `state_sets` with `time_map`
  #    chunks cleanly with exact <= 1e-12 parity across chunks (even when some
  #    chunks lack participants starting in the baseline-only state).
  d_base <- make_test_data(n_patients = 40, times = 1:6, seed = 7101)
  d_base$y[d_base$y == 5L] <- 4L
  d_base$yprev <- factor(as.character(d_base$yprev), levels = as.character(1:5))
  d_base$yprev[d_base$time > 1L & d_base$yprev == "5"] <- "4"
  d_base$yprev[d_base$time == 1L & d_base$id <= 6L] <- "5"
  fit_base <- mostm(
    ordered(y) ~ time + tx + yprev,
    data = d_base,
    id_var = "id",
    absorb = 6,
    engine = "orm"
  )
  nd_base <- d_base[d_base$time == 1L, , drop = FALSE][c(1:3, 10:15), , drop = FALSE]
  tmap_base <- c("1" = 2, "2" = 5, "3" = 10)
  ss_base <- list(scr = "5", alive = c("1", "2", "3", "4", "5"))
  withr::with_options(list(mostr.max_sops_draw_cells = 100), {
    check_chunk_parity(
      quote(state_time(fit_base, newdata = nd_base, times = 1:3, time_map = tmap_base, state_sets = ss_base, n_draws = 32, seed = 78)),
      "baseline-only state_time chunked"
    )
    check_chunk_parity(
      quote(comparisons(fit_base, newdata = nd_base, variables = list(tx = c(0, 1)), times = 1:3, time_map = tmap_base, estimand = "time_in_state", state_sets = ss_base, n_draws = 32, seed = 79)),
      "baseline-only comparisons chunked"
    )
  })

  # 4) Crossed PPO draws across multiple profile chunks emit ONE global warning
  #    and match single-chunk intervals to <= 1e-12.
  skip_if_not_installed("VGAM")
  data_ppo <- case$data
  data_ppo$score <- withr::with_seed(1L, stats::rnorm(nrow(data_ppo)))
  m_ppo <- mostm(
    ordered(y) ~ time + tx + score + yprev,
    family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ score),
    data = data_ppo,
    first_followup_time = 1,
    id_var = "id",
    absorb = 3,
    engine = "vglm"
  )
  prof_ppo <- data_ppo[data_ppo$time == 1, , drop = FALSE][1:4, , drop = FALSE]
  prof_ppo$score <- c(0, 0.5, -5.5, -6.0)

  w_unch <- character()
  res_ppo_unch <- withr::with_options(
    list(mostr.posterior_working_bytes = 256 * 1024^2),
    withCallingHandlers(
      sops(m_ppo, newdata = prof_ppo, times = 1:3, n_draws = 64, seed = 1),
      mostr_warning_crossed_threshold_draws = function(w) {
        w_unch <<- c(w_unch, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  )
  w_ch <- character()
  res_ppo_ch <- withr::with_options(
    list(mostr.posterior_working_bytes = 2e3),
    withCallingHandlers(
      sops(m_ppo, newdata = prof_ppo, times = 1:3, n_draws = 64, seed = 1),
      mostr_warning_crossed_threshold_draws = function(w) {
        w_ch <<- c(w_ch, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  )
  expect_length(w_unch, 1L)
  expect_length(w_ch, 1L)
  expect_identical(w_ch, w_unch)
  expect_identical(attr(res_ppo_ch, "n_crossed_draws"), attr(res_ppo_unch, "n_crossed_draws"))
  expect_identical(attr(res_ppo_ch, "n_successful"), attr(res_ppo_unch, "n_successful"))
  for (col in c("estimate", "std.error", "conf.low", "conf.high")) {
    expect_equal(res_ppo_ch[[col]], res_ppo_unch[[col]], tolerance = 1e-12, info = paste("ppo chunked", col))
  }

  # 5) `return_draws = TRUE` still enforces `mostr.max_sops_draw_cells` on the
  #    full expanded row count (even when deduplicated cells are below the cap),
  #    with context-appropriate messages for prediction vs inferences().
  expect_error(
    withr::with_options(
      list(mostr.max_sops_draw_cells = 100),
      sops(model, newdata = nd, times = 1:3, n_draws = 32, seed = 80, return_draws = TRUE)
    ),
    "ci = FALSE",
    class = "mostr_error"
  )
  s_pt <- sops(model, newdata = nd, times = 1:3, ci = FALSE)
  err_inf <- tryCatch(
    withr::with_options(
      list(mostr.max_sops_draw_cells = 100),
      inferences(s_pt, method = "mvn", n_draws = 32, seed = 80, return_draws = TRUE)
    ),
    error = identity
  )
  expect_s3_class(err_inf, "mostr_error")
  expect_match(conditionMessage(err_inf), "mostr.max_sops_draw_cells", fixed = TRUE)
  expect_false(grepl("ci = FALSE", conditionMessage(err_inf), fixed = TRUE))

  # Heavily duplicated profiles (12 rows, 2 unique covariate patterns):
  # cap sits strictly between dedup cells and expanded cells.
  nd_dup <- nd[rep(1:2, each = 6L), , drop = FALSE]
  # sops: dedup = 2*3*3*32 = 576 < 1500 < 3456 = 12*3*3*32 expanded
  withr::with_options(list(mostr.max_sops_draw_cells = 1500), {
    expect_s3_class(
      sops(model, newdata = nd_dup, times = 1:3, n_draws = 32, seed = 81),
      "markov_sops"
    )
    expect_error(
      sops(model, newdata = nd_dup, times = 1:3, n_draws = 32, seed = 81, return_draws = TRUE),
      "mostr.max_sops_draw_cells",
      class = "mostr_error"
    )
  })
  # state_time: dedup = 2*32 = 64 < 150 < 384 = 12*32 expanded
  withr::with_options(list(mostr.max_sops_draw_cells = 150), {
    expect_s3_class(
      state_time(model, newdata = nd_dup, state_sets = "1", times = 1:3, n_draws = 32, seed = 82),
      "markov_state_time"
    )
    expect_error(
      state_time(model, newdata = nd_dup, state_sets = "1", times = 1:3, n_draws = 32, seed = 82, return_draws = TRUE),
      "mostr.max_sops_draw_cells",
      class = "mostr_error"
    )
  })
  # comparisons: dedup = 2*3*32 = 192 < 500 < 1152 = 12*3*32 expanded
  withr::with_options(list(mostr.max_sops_draw_cells = 500), {
    expect_s3_class(
      comparisons(model, newdata = nd_dup, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:3, n_draws = 32, seed = 83),
      "markov_comparisons"
    )
    expect_error(
      comparisons(model, newdata = nd_dup, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:3, n_draws = 32, seed = 83, return_draws = TRUE),
      "mostr.max_sops_draw_cells",
      class = "mostr_error"
    )
  })
})

test_that("per-profile borm chunks within posterior_working_bytes and guards return_draws = TRUE", {
  # Deterministic 24-draw borm fixture with cluster random effects.
  n_d <- 24L
  idx <- seq_len(n_d)
  coefs <- cbind(
    "y>=2" = 0.8 + 0.3 * sin(idx * 0.5),
    "y>=3" = -0.6 + 0.25 * cos(idx * 0.4),
    tx = 0.4 + 0.2 * sin(idx * 0.3),
    time = -0.15 + 0.1 * cos(idx * 0.7)
  )
  cluster_ids <- paste0("p", 1:6)
  gamma_draws <- outer(sin(idx * 0.6), seq(-0.4, 0.4, length.out = length(cluster_ids)))
  colnames(gamma_draws) <- paste0("gamma[", seq_along(cluster_ids), "]")
  model <- fake_borm(
    coefs,
    cluster = TRUE,
    gamma_draws = gamma_draws
  )
  model$fit$clusterInfo$cluster <- cluster_ids
  # Repeat covariates across rows while keeping distinct cluster IDs so RE
  # dedup keeps distinct clusters separate.
  profiles <- data.frame(
    id = c("p1", "p2", "p3", "p4", "p5", "p6", "p1", "p2"),
    tx = c(0, 1, 0, 1, 0, 1, 0, 1),
    yprev = factor(c(1, 2, 1, 2, 1, 2, 1, 2), levels = 1:3),
    time = 1
  )
  tmap <- c("1" = 1, "2" = 3, "3" = 7)
  local_mocked_bindings(borm_design_matrix = fake_borm_design(c("tx", "time")))

  # 1) Chunking matches unchunked execution to <= 1e-12 across sops(),
  #    state_time(), and comparisons() (both return_draws = FALSE and TRUE,
  #    and both include_re = FALSE and TRUE). With return_draws = FALSE,
  #    a tiny `mostr.max_sops_draw_cells` does NOT block execution.
  check_borm_chunk_parity <- function(expr, label, max_cells = 50) {
    unchunked <- withr::with_options(
      list(
        mostr.posterior_working_bytes = 256 * 1024^2,
        mostr.max_sops_draw_cells = max_cells
      ),
      eval(expr)
    )
    chunked <- withr::with_options(
      list(
        mostr.posterior_working_bytes = 1e3,
        mostr.max_sops_draw_cells = max_cells
      ),
      eval(expr)
    )
    expect_identical(attr(chunked, "n_draws"), attr(unchunked, "n_draws"), info = label)
    expect_identical(nrow(chunked), nrow(unchunked), info = label)
    for (col in c("estimate", "std.error", "conf.low", "conf.high")) {
      expect_equal(chunked[[col]], unchunked[[col]], tolerance = 1e-12, info = paste(label, col))
    }
    if (!is.null(attr(unchunked, "draws"))) {
      d_ch <- get_draws(chunked)
      d_un <- get_draws(unchunked)
      expect_identical(nrow(d_ch), nrow(d_un), info = paste(label, "draws nrow"))
      expect_identical(d_ch$draw_id, d_un$draw_id, info = paste(label, "draw_id"))
      expect_equal(d_ch$draw, d_un$draw, tolerance = 1e-12, info = paste(label, "draws"))
    }
    chunked
  }

  for (re in c(FALSE, TRUE)) {
    tag <- if (re) "borm +RE" else "borm no-RE"
    s_res <- check_borm_chunk_parity(
      quote(sops(model, newdata = profiles, times = 1:3, include_re = re)),
      paste(tag, "sops")
    )
    expect_identical(attr(s_res, "n_draws"), n_d, info = tag)
    if (re) {
      # Rows 1 (p1) and 3 (p3) have identical covariates but different REs.
      r1 <- s_res[s_res$rowid == 1L & s_res$time == 1 & s_res$state == "1", ]
      r3 <- s_res[s_res$rowid == 3L & s_res$time == 1 & s_res$state == "1", ]
      expect_false(isTRUE(all.equal(r1$estimate, r3$estimate)))
    }
    check_borm_chunk_parity(
      quote(sops(model, newdata = profiles, times = 1:3, include_re = re, return_draws = TRUE)),
      paste(tag, "sops return_draws"),
      max_cells = 1e6
    )
    check_borm_chunk_parity(
      quote(state_time(model, newdata = profiles, state_sets = "1", times = 1:3, time_map = tmap, include_re = re)),
      paste(tag, "state_time")
    )
    check_borm_chunk_parity(
      quote(state_time(model, newdata = profiles, state_sets = "1", times = 1:3, time_map = tmap, include_re = re, return_draws = TRUE)),
      paste(tag, "state_time return_draws"),
      max_cells = 1e6
    )
    check_borm_chunk_parity(
      quote(comparisons(model, newdata = profiles, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:3, include_re = re)),
      paste(tag, "comparisons sop")
    )
    check_borm_chunk_parity(
      quote(comparisons(model, newdata = profiles, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:3, include_re = re, return_draws = TRUE)),
      paste(tag, "comparisons sop return_draws"),
      max_cells = 1e6
    )
    check_borm_chunk_parity(
      quote(comparisons(model, newdata = profiles, variables = list(tx = c(0, 1)), estimand = "time_in_state", state_sets = "1", times = 1:3, time_map = tmap, include_re = re)),
      paste(tag, "comparisons tis")
    )
    check_borm_chunk_parity(
      quote(comparisons(model, newdata = profiles, variables = list(tx = c(0, 1)), estimand = "time_in_state", state_sets = "1", times = 1:3, time_map = tmap, include_re = re, return_draws = TRUE)),
      paste(tag, "comparisons tis return_draws"),
      max_cells = 1e6
    )
  }

  # 2) `return_draws = TRUE` enforces `mostr.max_sops_draw_cells` on the full
  #    expanded row count (strictly between dedup cells and expanded cells)
  #    across borm sops(), state_time(), and comparisons().
  # With include_re = FALSE, `profiles` has 8 rows with 2 unique covariate patterns:
  # - sops: dedup = 2*3*3*24 = 432 < 1000 < 1728 = 8*3*3*24 expanded
  withr::with_options(list(mostr.max_sops_draw_cells = 1000), {
    expect_s3_class(
      sops(model, newdata = profiles, times = 1:3, include_re = FALSE),
      "markov_sops"
    )
    expect_error(
      sops(model, newdata = profiles, times = 1:3, include_re = FALSE, return_draws = TRUE),
      "mostr.max_sops_draw_cells",
      class = "mostr_error"
    )
  })
  # - state_time: dedup = 2*24 = 48 < 100 < 192 = 8*24 expanded
  withr::with_options(list(mostr.max_sops_draw_cells = 100), {
    expect_s3_class(
      state_time(model, newdata = profiles, state_sets = "1", times = 1:3, time_map = tmap, include_re = FALSE),
      "markov_state_time"
    )
    expect_error(
      state_time(model, newdata = profiles, state_sets = "1", times = 1:3, time_map = tmap, include_re = FALSE, return_draws = TRUE),
      "mostr.max_sops_draw_cells",
      class = "mostr_error"
    )
  })
  # - comparisons: dedup = 2*3*24 = 144 < 300 < 576 = 8*3*24 expanded
  withr::with_options(list(mostr.max_sops_draw_cells = 300), {
    expect_s3_class(
      comparisons(model, newdata = profiles, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:3, include_re = FALSE),
      "markov_comparisons"
    )
    expect_error(
      comparisons(model, newdata = profiles, variables = list(tx = c(0, 1)), state_sets = "1", times = 1:3, include_re = FALSE, return_draws = TRUE),
      "mostr.max_sops_draw_cells",
      class = "mostr_error"
    )
  })
})

test_that("crossed MVN draws are dropped with classed warning (no >5% extra text) and abort if < 2 remain", {
  skip_on_cran() # The pass depends on the seed.
  case <- make_comparisons_case()
  data <- case$data
  withr::local_seed(1)
  data$score <- stats::rnorm(nrow(data))
  model <- mostm(
    ordered(y) ~ time + tx + score + yprev,
    family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ score),
    data = data,
    first_followup_time = 1,
    id_var = "id",
    absorb = 3,
    engine = "vglm"
  )
  profiles <- data[data$time == 1, , drop = FALSE][1:2, , drop = FALSE]
  profiles$score <- c(0, -6)

  # Partial crossing: warns with exact count & percentage, no extra >5% caution.
  w_msg <- NULL
  res <- withCallingHandlers(
    avg_sops(model, newdata = profiles, times = 1:3, n_draws = 64, seed = 1),
    mostr_warning_crossed_threshold_draws = function(w) {
      w_msg <<- conditionMessage(w)
      invokeRestart("muffleWarning")
    }
  )
  expect_false(is.null(w_msg))
  expect_match(w_msg, "^[0-9]+ of 64 simulation draws \\([0-9]+\\.[0-9]%\\) had crossed thresholds")
  expect_false(grepl("more than 5%|exceeds 5%|caution|substantial", w_msg, ignore.case = TRUE))
  expect_gt(attr(res, "n_crossed_draws"), 0L)
  expect_identical(attr(res, "n_successful") + attr(res, "n_crossed_draws"), 64L)
  expect_true(all(is.finite(res$conf.low) & is.finite(res$conf.high)))

  # Pure-R engine matches compiled C++ crossed-draw dropping identically.
  res_r <- suppressWarnings(withr::with_options(
    list(mostr.use_r_engine = TRUE),
    avg_sops(model, newdata = profiles, times = 1:3, n_draws = 64, seed = 1)
  ))
  expect_identical(attr(res_r, "n_crossed_draws"), attr(res, "n_crossed_draws"))
  expect_equal(res_r$conf.low, res$conf.low, tolerance = 1e-12)
  expect_equal(res_r$conf.high, res$conf.high, tolerance = 1e-12)
  expect_equal(res_r$std.error, res$std.error, tolerance = 1e-12)

  # Fewer than 2 non-crossed draws remaining aborts with mostr_crossed_thresholds
  # (verified deterministically through run_mvn_rqmc_draws() for any seed).
  expect_error(
    mostr:::run_mvn_rqmc_draws(
      model = model,
      n_draws = 4L,
      conf_level = 0.95,
      conf_type = "perc",
      point_estimates = 0.5,
      eval_batch_fn = function(beta_batch) {
        list(
          draw_values = matrix(c(0.5, NA_real_, NA_real_, NA_real_), ncol = 1L),
          crossed = c(FALSE, TRUE, TRUE, TRUE)
        )
      }
    ),
    "3 of 4 simulation draws; only 1 valid draw remains \\(at least 2 are required",
    class = "mostr_crossed_thresholds"
  )
  # Point-estimate crossing still aborts with mostr_crossed_thresholds.
  profiles_cross <- profiles
  profiles_cross$score <- c(0, -10)
  expect_error(
    avg_sops(model, newdata = profiles_cross, times = 1:3, ci = FALSE),
    class = "mostr_crossed_thresholds"
  )
})

test_that("audit regressions: PCA near-singular & small-scale indefinite vcov, input guards, and failed draws", {
  # 1) Correlation-PCA PSD projection prevents variance blow-up on near-zero
  #    diagonal with tiny off-diagonal rounding noise.
  Sigma_ns <- matrix(c(1, 1e-16, 1e-16, 1e-40), nrow = 2L, ncol = 2L)
  dimnames(Sigma_ns) <- list(c("a", "b"), c("a", "b"))
  fake_mod <- structure(list(coefficients = c(a = 0, b = 0)), class = "fake_mod")
  plan <- with_mocked_bindings(
    get_coef = function(m) m$coefficients,
    mostr:::prepare_mvn_pca_plan(fake_mod, vcov = Sigma_ns)
  )
  reconstructed <- crossprod(plan$factor_t)
  expect_equal(reconstructed[1L, 1L], 1, tolerance = 1e-12)
  expect_lte(reconstructed[2L, 2L], 1e-15)

  # Small-scale indefinite vcov (eigenvalues 1e-10 and -1e-9) MUST be refused,
  # not silently projected to PSD.
  Sigma_small_indef <- diag(c(1e-10, -1e-9))
  dimnames(Sigma_small_indef) <- list(c("a", "b"), c("a", "b"))
  expect_error(
    with_mocked_bindings(
      get_coef = function(m) m$coefficients,
      mostr:::prepare_mvn_pca_plan(fake_mod, vcov = Sigma_small_indef)
    ),
    "positive semidefinite",
    class = "mostr_error"
  )

  # 2) Non-finite / asymmetric vcov, NA scramble key, integer overflow, bad seed
  Sigma_na <- matrix(c(1, NA_real_, NA_real_, 1), 2L, 2L)
  dimnames(Sigma_na) <- list(c("a", "b"), c("a", "b"))
  expect_error(
    with_mocked_bindings(
      get_coef = function(m) m$coefficients,
      mostr:::prepare_mvn_pca_plan(fake_mod, vcov = Sigma_na)
    ),
    "finite",
    class = "mostr_error"
  )
  Sigma_asym <- matrix(c(1, 0.5, 0.1, 1), 2L, 2L)
  dimnames(Sigma_asym) <- list(c("a", "b"), c("a", "b"))
  expect_error(
    with_mocked_bindings(
      get_coef = function(m) m$coefficients,
      mostr:::prepare_mvn_pca_plan(fake_mod, vcov = Sigma_asym)
    ),
    "symmetric",
    class = "mostr_error"
  )
  expect_error(
    mostr:::cpp_sobol_owen_normal(4L, 2L, NA_integer_),
    "NA"
  )
  expect_error(mostr:::validate_n_draws(3e9), class = "mostr_error")
  expect_error(mostr:::validate_n_draws("invalid"), class = "mostr_error")
  expect_identical(
    mostr:::validate_n_draws(NULL, min = 2L, default = mostr:::mostr_const("mvn_default_n_draws")),
    4096L
  )
  expect_identical(
    mostr:::validate_n_draws(NULL, min = 2L, default = mostr:::mostr_const("bootstrap_default_n_draws")),
    1000L
  )
  expect_null(mostr:::validate_n_draws(NULL, min = 1L, default = NULL))
  expect_error(mostr:::with_local_seed(1.5, 1), class = "mostr_error")
  expect_error(mostr:::with_local_seed(1e12, 1), class = "mostr_error")

  # 3) select_posterior_draws rejects Inf, fractional, and string values
  fake_borm <- list(draws = matrix(0, nrow = 10L, ncol = 2L))
  expect_error(mostr:::select_posterior_draws(fake_borm, n_draws = Inf), class = "mostr_error")
  expect_error(mostr:::select_posterior_draws(fake_borm, n_draws = 1.5), class = "mostr_error")
  expect_error(mostr:::select_posterior_draws(fake_borm, n_draws = "all"), class = "mostr_error")

  # 4) Pure-R non-crossed failures are excluded from valid draw counts
  #    (1 crossed + 3 non-crossed failed => 0 valid => abort with crossed class)
  expect_error(
    with_mocked_bindings(
      get_coef = function(m) m$coefficients,
      mostr:::run_mvn_rqmc_draws(
        model = fake_mod,
        n_draws = 4L,
        vcov = diag(2L),
        conf_level = 0.95,
        conf_type = "perc",
        point_estimates = 0.5,
        eval_batch_fn = function(beta_batch) {
          list(
            draw_values = matrix(NA_real_, nrow = 4L, ncol = 1L),
            crossed = c(TRUE, FALSE, FALSE, FALSE),
            failed = c(FALSE, TRUE, TRUE, TRUE)
          )
        }
      )
    ),
    class = "mostr_crossed_thresholds"
  )

  # 5) Fixed n_draws respects max_draw_cells cap
  expect_error(
    with_mocked_bindings(
      get_coef = function(m) m$coefficients,
      mostr:::run_mvn_rqmc_draws(
        model = fake_mod,
        n_draws = 100L,
        vcov = diag(2L),
        conf_level = 0.95,
        conf_type = "perc",
        point_estimates = rep(0.5, 10L),
        eval_batch_fn = function(beta_batch) stop("should not run"),
        n_cells = 10L,
        max_draw_cells = 500
      )
    ),
    "mostr.max_sops_draw_cells",
    class = "mostr_error"
  )

  # 6) ci = FALSE still validates non-NULL n_draws
  case <- make_comparisons_case()
  expect_error(
    avg_sops(case$model, times = 1:2, ci = FALSE, n_draws = "bogus"),
    class = "mostr_error"
  )

  # 7) get_draws() on borm without stored draws does not misdirect to inferences()
  fake_borm_res <- structure(
    data.frame(time = 1, state = "1", estimate = 0.5),
    class = c("markov_avg_sops", "data.frame"),
    method = "posterior"
  )
  expect_error(
    get_draws(fake_borm_res),
    "Rerun `sops\\(\\)`",
    class = "mostr_error"
  )
})
