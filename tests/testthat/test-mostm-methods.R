# Tests for the Option A1 `mostm` S3 class, its unified S3 methods,
# the `mostr_warning_subset_na` warning, and `inferences()` defaults.

test_that("mostm() returns Option A1 structure and unified S3 methods for orm and vglm", {
  skip_if_not_installed("rms")
  skip_if_not_installed("VGAM")

  data <- make_test_data(n_patients = 40, times = 1:6, seed = 9101)
  fit_orm <- mostm(
    ordered(y) ~ time + tx + yprev,
    data = data,
    id_var = "id",
    absorb = 6,
    engine = "orm"
  )
  fit_vglm <- mostm(
    ordered(y) ~ time + tx + yprev,
    data = data,
    id_var = "id",
    absorb = 6,
    engine = "vglm"
  )

  # Raw orm fit is unmutated: no orig.var overwrite from rms::robcov().
  expect_null(fit_orm$fit$orig.var)

  fits <- list(orm = fit_orm, vglm = fit_vglm)
  for (engine in names(fits)) {
    fit <- fits[[engine]]
    expect_identical(class(fit), c(paste0("mostm_", engine), "mostm"))
    expect_named(fit, c("fit", "engine", "settings", "call", "vcov", "data"))
    expect_named(fit$vcov, c("robust", "model", "info"))
    expect_named(
      fit$data,
      c(
        "fit",
        "refit",
        "starting_profiles",
        "starting_profile_metadata",
        "refit_args",
        "prior_weight_column"
      )
    )
    expect_identical(fit$engine, engine)
    expect_s3_class(fit$settings, "markov_settings")

    # coef()
    beta <- stats::coef(fit)
    expect_identical(beta, stats::coef(fit$fit))
    expect_true(is.numeric(beta) && length(beta) > 0L)

    # vcov() with default "robust" and explicit "robust" / "model"
    v_default <- stats::vcov(fit)
    v_robust <- stats::vcov(fit, type = "robust")
    v_model <- stats::vcov(fit, type = "model")
    expect_identical(v_default, v_robust)
    expect_identical(v_robust, fit$vcov$robust)
    expect_identical(v_model, fit$vcov$model)
    expect_equal(dim(v_robust), c(length(beta), length(beta)))
    expect_equal(dim(v_model), c(length(beta), length(beta)))
    expect_false(isTRUE(all.equal(v_robust, v_model, tolerance = 1e-8)))

    # logLik() and formula()
    expect_equal(as.numeric(stats::logLik(fit)), as.numeric(stats::logLik(fit$fit)))
    expect_equal(
      deparse1(stats::formula(fit)),
      deparse1(stats::formula(fit$fit))
    )

    # print() returns x invisibly and shows key metadata
    out_print <- utils::capture.output(ret_print <- print(fit))
    expect_identical(ret_print, fit)
    expect_true(any(grepl("Markov ordinal state transition model", out_print, fixed = TRUE)))
    expect_true(any(grepl(paste0("Engine: ", engine), out_print, fixed = TRUE)))
    expect_true(any(grepl("Coefficients:", out_print, fixed = TRUE)))

    # summary() and print.summary.mostm()
    s <- summary(fit)
    expect_s3_class(s, "summary.mostm")
    expect_identical(s$engine, engine)
    expect_true(is.matrix(s$coefficients))
    expect_identical(
      colnames(s$coefficients),
      c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
    )
    expect_equal(unname(s$coefficients[, "Estimate"]), unname(beta))
    expect_equal(
      unname(s$coefficients[, "Std. Error"]),
      unname(sqrt(diag(v_robust)))
    )
    out_sum <- utils::capture.output(ret_sum <- print(s))
    expect_identical(ret_sum, s)
    expect_true(any(grepl("Engine:", out_sum, fixed = TRUE)))
  }

  # Both engines maximize the same proportional-odds log-likelihood.
  expect_equal(
    as.numeric(stats::logLik(fit_orm)),
    as.numeric(stats::logLik(fit_vglm)),
    tolerance = 1e-6
  )
})

test_that("mostm S3 methods handle borm fits and refuse frequentist-only methods", {
  draws <- rbind(
    c(0.50, -0.50, 0.25),
    c(1.00, -1.00, -0.25),
    c(0.25, -0.75, 0.10)
  )
  colnames(draws) <- c("y>=2", "y>=3", "tx")
  fit_borm <- fake_borm(draws, absorb = 3)
  expect_identical(class(fit_borm), c("mostm_borm", "mostm"))

  expect_error(
    stats::vcov(fit_borm),
    "posterior draws",
    class = "mostr_error"
  )
  expect_error(
    stats::vcov(fit_borm, type = "model"),
    "posterior draws",
    class = "mostr_error"
  )
  expect_error(
    stats::logLik(fit_borm),
    "not available",
    class = "mostr_error"
  )

  out_print <- utils::capture.output(ret_print <- print(fit_borm))
  expect_identical(ret_print, fit_borm)
  expect_true(any(grepl("Posterior draws: 3", out_print, fixed = TRUE)))

  s <- summary(fit_borm)
  expect_s3_class(s, "summary.mostm")
  expect_identical(s$n_draws, 3L)
  expect_identical(
    colnames(s$coefficients),
    c("Mean", "Median", "SD", "2.5%", "97.5%")
  )
  expect_equal(unname(s$coefficients[, "Mean"]), unname(colMeans(draws)))
  out_sum <- utils::capture.output(ret_sum <- print(s))
  expect_identical(ret_sum, s)
  expect_true(any(grepl("Posterior draws: 3", out_sum, fixed = TRUE)))
})

test_that("mostm() warns with mostr_warning_subset_na when subset evaluates to NA", {
  skip_if_not_installed("rms")

  data <- make_test_data(n_patients = 35, times = 1:6, seed = 9102)
  data$flag <- data$time <= 4

  # No NA in subset: no warning.
  expect_no_warning(
    mostm(
      ordered(y) ~ time + tx + yprev,
      data = data,
      id_var = "id",
      absorb = 6,
      subset = flag
    ),
    class = "mostr_warning_subset_na"
  )

  # Single NA in subset: singular wording and row excluded.
  data_one <- data
  later <- which(data_one$time > 2)
  data_one$flag[later[1L]] <- NA
  w1 <- expect_warning(
    fit_one <- mostm(
      ordered(y) ~ time + tx + yprev,
      data = data_one,
      id_var = "id",
      absorb = 6,
      subset = flag
    ),
    class = "mostr_warning_subset_na"
  )
  expect_match(conditionMessage(w1), "1 row; this row is excluded", fixed = TRUE)
  expect_equal(nrow(fit_one$data$fit), sum(isTRUE(data_one$flag) | (!is.na(data_one$flag) & data_one$flag)))

  # Multiple NAs in subset: plural wording and rows excluded.
  data_many <- data
  data_many$flag[later[1:3]] <- NA
  w3 <- expect_warning(
    fit_many <- mostm(
      ordered(y) ~ time + tx + yprev,
      data = data_many,
      id_var = "id",
      absorb = 6,
      subset = flag
    ),
    class = "mostr_warning_subset_na"
  )
  expect_match(conditionMessage(w3), "3 rows; these rows are excluded", fixed = TRUE)
  expect_equal(nrow(fit_many$data$fit), sum(!is.na(data_many$flag) & data_many$flag))

  # Suppressed during coefficient-only bootstrap refits.
  expect_no_warning(
    mostr:::with_mostr_state(
      "refit_coefficients_only",
      TRUE,
      mostm(
        ordered(y) ~ time + tx + yprev,
        data = data_many,
        id_var = "id",
        absorb = 6,
        subset = flag
      )
    ),
    class = "mostr_warning_subset_na"
  )
})

test_that("inferences() defaults to method = 'mvn' and keeps method = 'delta' public", {
  skip_on_cran() # The pass depends on the seed.
  skip_if_not_installed("rms")
  skip_if_not_installed("mvtnorm")

  data <- make_test_data(n_patients = 40, times = 1:6, seed = 9103)
  fit <- mostm(
    ordered(y) ~ time + tx + yprev,
    data = data,
    id_var = "id",
    absorb = 6
  )
  point <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:3)

  default_ci <- inferences(point, n_draws = 10, seed = 42)
  explicit_mvn <- inferences(point, method = "mvn", n_draws = 10, seed = 42)
  expect_identical(attr(default_ci, "method"), "mvn")
  expect_equal(as.data.frame(default_ci), as.data.frame(explicit_mvn))

  delta_uncond <- inferences(point, method = "delta")
  delta_cond <- inferences(point, method = "delta", vcov = "conditional")
  expect_identical(attr(delta_uncond, "method"), "delta")
  expect_identical(attr(delta_cond, "method"), "delta")
  expect_true(all(is.finite(delta_uncond$std.error)))
  expect_true(all(is.finite(delta_cond$std.error)))
})
