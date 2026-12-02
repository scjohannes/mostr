# Tests for `engine = "bmostr"` (`class = "bmostr_fit"`, `stanli`-backed).

# Deterministic, zero-RNG fixture covering states 1..8 for fast CRAN unit tests.
bmostr_cran_data <- function() {
  n_pat <- 24L
  times <- 1:4
  grid <- expand.grid(time = times, id = seq_len(n_pat))
  idx <- seq_len(nrow(grid))
  y_val <- ((idx - 1L) %% 8L) + 1L
  yp_val <- ((idx - 1L) %% 7L) + 1L
  data.frame(
    id = grid$id,
    time = as.numeric(grid$time),
    y = ordered(y_val, levels = 1:8),
    yprev = factor(yp_val, levels = 1:7),
    tx = as.integer(grid$id %% 2L == 0L),
    center = factor(paste0("C", ((grid$id - 1L) %% 5L) + 1L)),
    diagnosis = factor(paste0("D", ((grid$id - 1L) %% 4L) + 1L)),
    small_grp = factor(paste0("G", ((grid$id - 1L) %% 2L) + 1L)),
    biomarker = seq(-1.5, 1.5, length.out = n_pat)[grid$id],
    stringsAsFactors = FALSE
  )
}

bmostr_test_data <- function(n_patients = 60L, times = 1:8, seed = 42L) {
  sim <- sim_markov("actt2", n_patients = n_patients, times = times, seed = seed)
  md <- prepare_markov_data(sim, absorb = 8)
  ids <- unique(md$id)
  set.seed(seed + 100L)
  pat_meta <- data.frame(
    id = ids,
    center = factor(paste0("C", ((seq_along(ids) - 1L) %% 5L) + 1L)),
    diagnosis = factor(paste0("D", ((seq_along(ids) - 1L) %% 4L) + 1L)),
    small_grp = factor(paste0("G", ((seq_along(ids) - 1L) %% 2L) + 1L)),
    biomarker = stats::rnorm(length(ids)),
    stringsAsFactors = FALSE
  )
  merge(md, pat_meta, by = "id", sort = FALSE)
}

# =============================================================================
# Fast CRAN-safe unit tests (no `stanli` required)
# =============================================================================

test_that("bmostr_parse_re() handles intercepts, nested, double-bar, and refusals", {
  p1 <- bmostr_parse_re(ordered(y) ~ yprev + s(time) + tx + (1 | center))
  expect_true(p1$has_re)
  expect_equal(length(p1$terms), 1L)
  expect_equal(p1$terms[[1L]]$label, "center:(Intercept)")
  expect_equal(deparse1(p1$fixed_formula), "ordered(y) ~ yprev + s(time) + tx")

  # Nested `(1 | center / id)` expands to `(1 | center) + (1 | center:id)`
  p2 <- bmostr_parse_re(ordered(y) ~ yprev + tx + (1 | center / id))
  expect_equal(length(p2$terms), 2L)
  expect_equal(
    vapply(p2$terms, function(x) x$label, character(1)),
    c("center:(Intercept)", "center:id:(Intercept)")
  )
  expect_equal(p2$terms[[2L]]$group_vars, c("center", "id"))

  # Uncorrelated `(1 + tx || diagnosis)` expands to intercept + slope
  p3 <- bmostr_parse_re(ordered(y) ~ yprev + tx + (1 + tx || diagnosis))
  expect_equal(length(p3$terms), 2L)
  expect_equal(
    vapply(p3$terms, function(x) x$label, character(1)),
    c("diagnosis:(Intercept)", "diagnosis:tx")
  )
  expect_true(p3$terms[[1L]]$is_intercept)
  expect_false(p3$terms[[2L]]$is_intercept)

  # Single random slope `(0 + tx | diagnosis)` is allowed
  p4 <- bmostr_parse_re(ordered(y) ~ yprev + tx + (0 + tx | diagnosis))
  expect_equal(length(p4$terms), 1L)
  expect_equal(p4$terms[[1L]]$label, "diagnosis:tx")

  # Correlated random slope `(1 + tx | diagnosis)` is refused with || guidance
  expect_error(
    bmostr_parse_re(ordered(y) ~ yprev + tx + (1 + tx | diagnosis)),
    regexp = "\\|\\|",
    class = "mostr_error"
  )
})

test_that("default_priors() lists uniform defaults and exact overridable names", {
  skip_on_cran() # Builds multiple mgcv smooths (> 0.6s); default_priors() is checked on CRAN in test-bmostr-missing-states.R.
  md <- bmostr_cran_data()
  dp <- default_priors(
    ordered(y) ~ yprev + s(time) + tx * s(biomarker) + (1 | center) + (1 + tx || diagnosis),
    data = md,
    non_po = ~ tx + s(time)
  )
  expect_s3_class(dp, "mostr_priors")
  expect_s3_class(dp, "data.frame")
  expect_true(all(c("class", "coef", "prior", "description") %in% names(dp)))

  K <- length(unique(md$y))
  conc_exp <- 1 / (0.8 + 0.35 * max(K - 3L, 0L))
  expect_equal(attr(dp, "dirichlet_conc_exact"), conc_exp, tolerance = 1e-12)
  expect_true(grepl("^dirichlet\\(", dp$prior[dp$class == "intercept"]))

  expect_true(all(dp$prior[dp$class == "b_yprev"] == "student_t(3, 0, 10)"))
  expect_true(all(dp$prior[dp$class == "b"] == "normal(0, 5)"))
  expect_true("tx" %in% dp$coef[dp$class == "b"])

  sds_rows <- dp[dp$class == "sds", ]
  expect_equal(sds_rows$prior[sds_rows$coef == "s(time)"], "exponential(1)")
  expect_equal(sds_rows$prior[sds_rows$coef == "s(biomarker)"], "exponential(1)")
  expect_true(all(sds_rows$prior[grepl(":", sds_rows$coef)] == "exponential(2)"))

  npo_rows <- dp[dp$class == "sd_non_po", ]
  expect_setequal(npo_rows$coef, c("tx", "s(time)"))
  expect_true(all(npo_rows$prior == "exponential(2)"))

  sd_rows <- dp[dp$class == "sd", ]
  expect_equal(sd_rows$prior[sd_rows$coef == "center:(Intercept)"], "exponential(1)")
  expect_equal(sd_rows$prior[sd_rows$coef == "diagnosis:(Intercept)"], "exponential(1)")
  expect_equal(sd_rows$prior[sd_rows$coef == "diagnosis:tx"], "exponential(2)")

  expect_output(print(dp), "dirichlet\\(")
})

test_that("prior parsing validates overrides, rejects typos, and refuses flat on scale/intercept", {
  skip_on_cran() # Rebuilds multiple mgcv smooths (> 1s); prior parsing is checked on CRAN in test-bmostr-missing-states.R.
  md <- bmostr_cran_data()
  dp <- default_priors(
    ordered(y) ~ yprev + s(time) + tx + (1 + tx || diagnosis),
    data = md,
    non_po = ~ tx
  )

  # Valid overrides: single string, named vector + default fallback, flat on b
  res <- bmostr_resolve_priors(
    list(
      intercept = "dirichlet(1)",
      b = c(tx = "normal(0, 1)", default = "normal(0, 3)"),
      b_yprev = "flat",
      sds = "half_normal(0, 1)",
      sd_non_po = c(tx = "exponential(3)"),
      sd = c("diagnosis:tx" = "half_normal(0, 0.4)")
    ),
    dp
  )
  tbl <- res$table
  expect_equal(tbl$prior[tbl$class == "intercept"], "dirichlet(1)")
  expect_equal(tbl$prior[tbl$class == "b" & tbl$coef == "tx"], "normal(0, 1)")
  expect_equal(tbl$prior[tbl$class == "b" & tbl$coef == "s(time).lin"], "normal(0, 3)")
  expect_true(all(tbl$prior[tbl$class == "b_yprev"] == "flat"))
  expect_equal(tbl$prior[tbl$class == "sd" & tbl$coef == "diagnosis:tx"], "half_normal(0, 0.4)")
  expect_equal(tbl$prior[tbl$class == "sd" & tbl$coef == "diagnosis:(Intercept)"], "exponential(1)")

  # Typo in coef name fails immediately
  expect_error(
    bmostr_resolve_priors(list(b = c(tx_typo = "normal(0, 1)")), dp),
    regexp = "tx_typo",
    class = "mostr_error"
  )
  # Unknown prior class fails immediately
  expect_error(
    bmostr_resolve_priors(list(beta_bad = "normal(0, 1)"), dp),
    regexp = "Unknown prior class",
    class = "mostr_error"
  )
  # Flat refused on sd, sds, sd_non_po, and intercept
  for (cls in c("sd", "sds", "sd_non_po", "intercept")) {
    expect_error(
      bmostr_resolve_priors(stats::setNames(list("flat"), cls), dp),
      regexp = "flat",
      class = "mostr_error"
    )
  }
})

test_that("small-J random-slope guardrail warns and Stan code builds cleanly", {
  skip_on_cran() # Builds 2D mgcv smooths (> 0.7s); Stan code generation is checked on CRAN in test-bmostr-missing-states.R.
  md <- bmostr_cran_data()
  re_parsed <- bmostr_parse_re(ordered(y) ~ yprev + tx + (1 + tx || small_grp))
  expect_warning(
    re_spec <- bmostr_build_re_design(re_parsed, md, parent.frame(), warn_small_j = TRUE),
    regexp = "J <= 3"
  )

  # Stan code generation with 2D non_po = ~ tx + s(time), compression, and sample_prior = "only"
  re_ok <- bmostr_parse_re(ordered(y) ~ yprev + s(time) + tx + (1 | center))
  rec <- mostr_recode_y(md$y)
  des <- mostr_build_nonpo_design(
    re_ok$fixed_formula,
    non_po = ~ tx + s(time),
    fit_data = md,
    K = length(rec$ylevels),
    kmid = rec$kmid,
    eval_env = parent.frame()
  )
  re_s <- bmostr_build_re_design(re_ok, md, parent.frame(), warn_small_j = FALSE)
  dp <- bmostr_build_default_priors(des, re_s)
  pr <- bmostr_resolve_priors(NULL, dp)

  spec_post <- bmostr_build_stan_model_spec(
    y_int = rec$y_int,
    design = des,
    re_spec = re_s,
    priors_resolved = pr,
    sample_prior = "no",
    compress = TRUE
  )
  expect_true(grepl("simplex\\[K\\] pi_base;", spec_post$stan_code))
  expect_true(grepl("log1m_exp\\(-gap", spec_post$stan_code))
  expect_true(grepl("L_time_2", spec_post$stan_code))
  expect_true(grepl("L_state_1", spec_post$stan_code))

  spec_prior <- bmostr_build_stan_model_spec(
    y_int = rec$y_int,
    design = des,
    re_spec = re_s,
    priors_resolved = pr,
    sample_prior = "only",
    compress = TRUE
  )
  expect_false(grepl("target \\+=", spec_prior$stan_code))

  # Flat + sample_prior = "only" refused
  pr_flat <- bmostr_resolve_priors(list(b = "flat"), dp)
  expect_error(
    bmostr_build_stan_model_spec(
      y_int = rec$y_int,
      design = des,
      re_spec = re_s,
      priors_resolved = pr_flat,
      sample_prior = "only"
    ),
    regexp = "proper priors",
    class = "mostr_error"
  )
})

test_that("mostm(engine = 'bmostr') refuses weights, type, cadjust, cluster(), and correlated slopes", {
  md <- bmostr_cran_data()
  md$w <- 1.0

  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      data = md,
      id_var = "id",
      absorb = "8",
      engine = "bmostr",
      weights = w
    ),
    regexp = "weights",
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      data = md,
      id_var = "id",
      absorb = "8",
      engine = "bmostr",
      type = "HC1"
    ),
    regexp = "type",
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      data = md,
      id_var = "id",
      absorb = "8",
      engine = "bmostr",
      cadjust = TRUE
    ),
    regexp = "cadjust",
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx + (1 + tx | diagnosis),
      data = md,
      id_var = "id",
      absorb = "8",
      engine = "bmostr"
    ),
    regexp = "\\|\\|",
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx + cluster(center),
      data = md,
      id_var = "id",
      absorb = "8",
      engine = "bmostr"
    ),
    regexp = "lme4-style",
    class = "mostr_error"
  )
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx + (1 | center),
      data = md,
      id_var = "id",
      absorb = "8",
      engine = "mostr"
    ),
    regexp = "bmostr",
    class = "mostr_error"
  )
})

# =============================================================================
# Live `stanli` integration tests (skipped on CRAN)
# =============================================================================

test_that("bmostr fits PO + s(time) + non_po = ~tx with S3 methods, SOPs, and C++/R parity", {
  skip_on_cran() # Uses MCMC sampling via stanli and seed-dependent draws.
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  md <- bmostr_test_data(n_patients = 60L, times = 1:8, seed = 101L)
  fit <- suppressWarnings(mostm(
    ordered(y) ~ yprev + s(time) + tx,
    data = md,
    non_po = ~ tx,
    id_var = "id",
    absorb = "8",
    engine = "bmostr",
    chains = 2L,
    iter_warmup = 200L,
    iter_sampling = 200L,
    seed = 101L
  ))

  expect_s3_class(fit, "bmostr_fit")
  expect_equal(nrow(fit$draws_theta), 400L)
  expect_equal(ncol(fit$draws_theta), length(coef(fit)))
  expected_pub_names <- c(
    paste0("y>=", as.character(fit$yunique[-1L])),
    fit$nonpo_spec$loc_names,
    fit$nonpo_spec$gamma_names
  )
  expect_identical(names(coef(fit)), expected_pub_names)
  expect_identical(names(coef(fit, summary = "mean")), expected_pub_names)
  expect_false(any(grepl("log_gap_|alpha_mid|^delta\\[", names(coef(fit)))))
  expect_true(is.matrix(vcov(fit)))
  expect_equal(dim(vcov(fit)), c(length(coef(fit)), length(coef(fit))))
  expect_identical(rownames(vcov(fit)), expected_pub_names)
  expect_identical(colnames(vcov(fit)), expected_pub_names)
  # Exact draw-by-draw parity with bmostr_derived_thresholds() (< 1e-14)
  pub_dr <- mostr:::bmostr_public_draws_theta(fit)
  expect_equal(coef(fit, summary = "median"), apply(pub_dr, 2L, stats::median), tolerance = 1e-14)
  expect_equal(coef(fit, summary = "mean"), colMeans(pub_dr), tolerance = 1e-14)
  expect_equal(vcov(fit), stats::cov(pub_dr), tolerance = 1e-14)
  expect_equal(nobs(fit), nrow(md))
  expect_s3_class(terms(fit), "terms")
  expect_s3_class(formula(fit), "formula")
  expect_equal(length(coef(fit, summary = "mean")), length(coef(fit, summary = "median")))

  lp <- predict(fit, type = "lp")
  pr <- predict(fit, type = "fitted.ind")
  expect_equal(nrow(lp), nrow(md))
  expect_equal(ncol(lp), fit$non.slopes)
  expect_equal(ncol(pr), length(fit$yunique))
  expect_equal(unname(rowSums(pr)), rep(1, nrow(md)), tolerance = 1e-12)

  pr_out <- paste(utils::capture.output(print(fit)), collapse = "\n")
  expect_match(pr_out, "bmostr")
  expect_match(pr_out, "y>=2")
  expect_false(grepl("log_gap_|alpha_mid|delta\\[", pr_out))
  sm <- summary(fit)
  expect_s3_class(sm, "summary.bmostr_fit")
  expect_identical(rownames(sm$coefficients), expected_pub_names)
  sm_out <- paste(utils::capture.output(print(sm)), collapse = "\n")
  expect_match(sm_out, "credible intervals")
  expect_false(grepl("log_gap_|alpha_mid|delta\\[", sm_out))

  # Downstream SOPs, state_time, comparisons, inferences, get_draws
  s_ind <- sops(fit, newdata = md[md$time == 1, ][1:4, ], times = 1:6, n_draws = 30L, seed = 1L, return_draws = TRUE)
  expect_s3_class(s_ind, "markov_sops")
  expect_true(all(c("estimate", "conf.low", "conf.high", "std.error") %in% names(s_ind)))
  expect_true(is.data.frame(get_draws(s_ind)))

  s_avg_fast <- withr::with_options(
    list(mostr.fast_path = TRUE),
    avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:8, n_draws = 40L, seed = 7L, return_draws = TRUE)
  )
  s_avg_slow <- withr::with_options(
    list(mostr.fast_path = FALSE),
    avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:8, n_draws = 40L, seed = 7L, return_draws = TRUE)
  )
  expect_s3_class(s_avg_fast, "markov_avg_sops")
  expect_equal(s_avg_fast$estimate, s_avg_slow$estimate, tolerance = 1e-12)
  expect_equal(s_avg_fast$conf.low, s_avg_slow$conf.low, tolerance = 1e-12)
  expect_equal(s_avg_fast$conf.high, s_avg_slow$conf.high, tolerance = 1e-12)
  expect_equal(s_avg_fast$std.error, s_avg_slow$std.error, tolerance = 1e-12)

  # State-time and comparisons
  st <- avg_state_time(fit, variables = list(tx = c(0, 1)), times = 1:8, n_draws = 40L, seed = 7L, return_draws = TRUE)
  expect_s3_class(st, "markov_avg_state_time")
  expect_true(is.data.frame(get_draws(st)))

  cmp_fast <- withr::with_options(
    list(mostr.fast_path = TRUE),
    avg_comparisons(
      fit,
      variables = list(tx = c(0, 1)),
      estimand = "time_in_state",
      times = 1:8,
      n_draws = 40L,
      seed = 7L,
      return_draws = TRUE
    )
  )
  cmp_slow <- withr::with_options(
    list(mostr.fast_path = FALSE),
    avg_comparisons(
      fit,
      variables = list(tx = c(0, 1)),
      estimand = "time_in_state",
      times = 1:8,
      n_draws = 40L,
      seed = 7L,
      return_draws = TRUE
    )
  )
  expect_s3_class(cmp_fast, "markov_avg_comparisons")
  expect_equal(cmp_fast$estimate, cmp_slow$estimate, tolerance = 1e-12)
  expect_equal(cmp_fast$std.error, cmp_slow$std.error, tolerance = 1e-12)

  # inferences() returns Bayesian posterior object unchanged; delta & bootstrap refused
  inf_same <- inferences(cmp_fast)
  expect_identical(inf_same$estimate, cmp_fast$estimate)
  expect_error(inferences(cmp_fast, method = "delta"), regexp = "bmostr", class = "mostr_error")
  expect_error(bootstrap_model_coefs(fit, n_draws = 5L), class = "mostr_error")

  # Diagnostic & visualization helpers accept bmostr_fit
  p_lp <- plot_lp_difference(
    fit,
    newdata = md[md$time == 1, ][1, , drop = FALSE],
    variables = list(tx = c(0, 1)),
    times = 1:6
  )
  expect_s3_class(p_lp, "ggplot")
})

test_that("bmostr supports sample_prior = 'only' prior predictive checks", {
  skip_on_cran() # Uses MCMC sampling via stanli.
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  md <- bmostr_test_data(n_patients = 60L, times = 1:8, seed = 101L)
  fit_pp <- suppressWarnings(mostm(
    ordered(y) ~ yprev + time + tx,
    data = md,
    id_var = "id",
    absorb = "8",
    engine = "bmostr",
    sample_prior = "only",
    chains = 2L,
    iter_warmup = 150L,
    iter_sampling = 150L,
    seed = 202L
  ))
  expect_equal(fit_pp$sample_prior, "only")
  s_pp <- avg_sops(fit_pp, variables = list(tx = c(0, 1)), times = 1:6, n_draws = 30L, seed = 2L)
  expect_true(all(is.finite(s_pp$estimate)))
  expect_true(all(s_pp$estimate >= 0 & s_pp$estimate <= 1))
  day6_tx0 <- s_pp[s_pp$time == 6 & s_pp$tx == 0, ]
  expect_equal(sum(day6_tx0$estimate), 1, tolerance = 1e-10)
})

test_that("bmostr handles (1 | center) + (1 + tx || diagnosis) and unseen-center GH marginalization", {
  skip_on_cran() # Uses MCMC sampling via stanli.
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  md <- bmostr_test_data(n_patients = 60L, times = 1:8, seed = 101L)
  fit_re <- suppressWarnings(mostm(
    ordered(y) ~ yprev + time + tx + (1 | center) + (1 + tx || diagnosis),
    data = md,
    id_var = "id",
    absorb = "8",
    engine = "bmostr",
    chains = 2L,
    iter_warmup = 200L,
    iter_sampling = 200L,
    seed = 303L
  ))

  expect_true(isTRUE(fit_re$re_spec$has_re))
  expect_setequal(
    names(fit_re$draws_re),
    c("center:(Intercept)", "diagnosis:(Intercept)", "diagnosis:tx")
  )

  # Subgroup comparisons by diagnosis (fitted REs) + C++ vs R parity
  cmp_fast <- withr::with_options(
    list(mostr.fast_path = TRUE),
    avg_comparisons(
      fit_re,
      variables = list(tx = c(0, 1)),
      by = "diagnosis",
      estimand = "time_in_state",
      times = 1:6,
      n_draws = 30L,
      seed = 3L
    )
  )
  cmp_slow <- withr::with_options(
    list(mostr.fast_path = FALSE),
    avg_comparisons(
      fit_re,
      variables = list(tx = c(0, 1)),
      by = "diagnosis",
      estimand = "time_in_state",
      times = 1:6,
      n_draws = 30L,
      seed = 3L
    )
  )
  expect_equal(cmp_fast$estimate, cmp_slow$estimate, tolerance = 1e-12)
  expect_equal(cmp_fast$std.error, cmp_slow$std.error, tolerance = 1e-12)

  # Unseen center in newdata triggers automatic 9-point GH marginalization for
  # center while keeping seen diagnosis REs at their fitted draws!
  nd_base <- md[md$time == 1, ][1:8, ]
  nd_new_center <- nd_base
  nd_new_center$center <- factor("C_UNSEEN", levels = c(levels(md$center), "C_UNSEEN"))

  s_unseen_fast <- withr::with_options(
    list(mostr.fast_path = TRUE),
    avg_sops(
      fit_re,
      newdata = nd_new_center,
      variables = list(tx = c(0, 1)),
      by = "diagnosis",
      times = 1:6,
      n_draws = 30L,
      seed = 3L
    )
  )
  s_unseen_slow <- withr::with_options(
    list(mostr.fast_path = FALSE),
    avg_sops(
      fit_re,
      newdata = nd_new_center,
      variables = list(tx = c(0, 1)),
      by = "diagnosis",
      times = 1:6,
      n_draws = 30L,
      seed = 3L
    )
  )
  expect_true(all(is.finite(s_unseen_fast$estimate)))
  expect_equal(s_unseen_fast$estimate, s_unseen_slow$estimate, tolerance = 1e-12)
  expect_equal(s_unseen_fast$std.error, s_unseen_slow$std.error, tolerance = 1e-12)

  # Explicit `re_mode = "marginal"` with `by = "diagnosis"` marginalizes center
  # and matches `nd_new_center` identically on the exact same profiles!
  s_marg_by <- avg_sops(
    fit_re,
    newdata = nd_base,
    variables = list(tx = c(0, 1)),
    by = "diagnosis",
    times = 1:6,
    n_draws = 30L,
    seed = 3L,
    re_mode = "marginal"
  )
  expect_equal(s_marg_by$estimate, s_unseen_fast$estimate, tolerance = 1e-12)
})

test_that("bmostr handles nested (1 | center / id) and fitted vs marginal RE modes", {
  skip_on_cran() # Uses MCMC sampling via stanli.
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  md <- bmostr_test_data(n_patients = 60L, times = 1:8, seed = 101L)
  fit_nest <- suppressWarnings(mostm(
    ordered(y) ~ yprev + time + tx + (1 | center / id),
    data = md,
    id_var = "id",
    absorb = "8",
    engine = "bmostr",
    chains = 2L,
    iter_warmup = 200L,
    iter_sampling = 200L,
    seed = 404L
  ))

  expect_setequal(
    names(fit_nest$draws_re),
    c("center:(Intercept)", "center:id:(Intercept)")
  )

  # Default stored-cohort fitted RE vs explicit `re_mode = "marginal"` and `include_re = FALSE`
  s_fitted_fast <- withr::with_options(
    list(mostr.fast_path = TRUE),
    avg_sops(fit_nest, variables = list(tx = c(0, 1)), times = 1:6, n_draws = 30L, seed = 4L)
  )
  s_fitted_slow <- withr::with_options(
    list(mostr.fast_path = FALSE),
    avg_sops(fit_nest, variables = list(tx = c(0, 1)), times = 1:6, n_draws = 30L, seed = 4L)
  )
  expect_equal(s_fitted_fast$estimate, s_fitted_slow$estimate, tolerance = 1e-12)

  s_marg <- avg_sops(
    fit_nest,
    variables = list(tx = c(0, 1)),
    times = 1:6,
    n_draws = 30L,
    seed = 4L,
    re_mode = "marginal"
  )
  s_inc_false <- avg_sops(
    fit_nest,
    variables = list(tx = c(0, 1)),
    times = 1:6,
    n_draws = 30L,
    seed = 4L,
    include_re = FALSE
  )
  expect_equal(s_marg$estimate, s_inc_false$estimate, tolerance = 1e-12)
  expect_equal(s_marg$std.error, s_inc_false$std.error, tolerance = 1e-12)
  # Fitted-RE finite-sample cohort average and GH-marginalized population average
  # are both valid probabilities summing to 1 and generally differ slightly.
  day6_f <- s_fitted_fast[s_fitted_fast$time == 6 & s_fitted_fast$tx == 0, ]
  day6_m <- s_marg[s_marg$time == 6 & s_marg$tx == 0, ]
  expect_equal(sum(day6_f$estimate), 1, tolerance = 1e-10)
  expect_equal(sum(day6_m$estimate), 1, tolerance = 1e-10)

  # Internal predict_markov_sops() maps include_re = FALSE to "marginal" and TRUE to "fitted".
  nd_sub <- md[md$time == 1, ][1:4, ]
  sett <- resolve_markov_settings(fit_nest)
  p_false <- predict_markov_sops(fit_nest, nd_sub, times = 1:4, settings = sett, include_re = FALSE, n_draws = 10L, seed = 4L)
  p_marg <- predict_markov_sops(fit_nest, nd_sub, times = 1:4, settings = sett, n_draws = 10L, seed = 4L, .re_mode = "marginal")
  p_true <- predict_markov_sops(fit_nest, nd_sub, times = 1:4, settings = sett, include_re = TRUE, n_draws = 10L, seed = 4L)
  expect_equal(p_false, p_marg, tolerance = 1e-12)
  expect_gt(max(abs(p_true - p_false)), 1e-6)
})
