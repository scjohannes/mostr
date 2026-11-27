test_that("soprobMarkovOrdm and soprob_markov yield identical results - single patient", {
  skip_on_cran()
  skip_if_not_installed("Hmisc")
  skip_if_not_installed("rms")
  withr::local_seed(1234)

  follow_up <- 30

  data <- make_test_data(
    n_patients = 100,
    times = seq_len(follow_up),
    seed = 12345,
    treatment_effect = 0
  ) |>
    dplyr::group_by(id) |>
    dplyr::mutate(age = stats::rnorm(1, 50, 10)) |>
    dplyr::ungroup()
  baseline_data <- data[data$time == 1, ]

  absorb <- 6
  y_levels <- factor(sort(unique(data$y)), ordered = FALSE)
  times <- 1:follow_up

  fit.b <- VGAM::vglm(
    y ~ rms::rcs(time, 3) *
      tx +
      yprev +
      age,
    family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
    data = data
  )

  # The same model fitted by mostm(), which records the absorbing state.
  fit.a <- suppressWarnings(mostm(
    y ~ rms::rcs(time, 3) *
      tx +
      yprev +
      age,
    family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
    data = data,
    id_var = "id",
    absorb = absorb,
    engine = "vglm"
  ))$vglm_fit

  # Test single patient (first patient)
  a <- Hmisc::soprobMarkovOrdm(
    fit.b,
    baseline_data[1, ],
    times = times,
    ylevels = y_levels,
    absorb = absorb
  )

  b <- soprob_markov(
    model = fit.a,
    newdata = baseline_data[1, ],
    times = times
  )[1, , ]

  expect_equal(a, b, tolerance = 1e-15)
})

test_that("soprobMarkovOrdm and soprob_markov yield identical results - single patient; partial PO", {
  skip_on_cran()
  skip_if_not_installed("Hmisc")
  skip_if_not_installed("rms")
  withr::local_seed(1234)

  follow_up <- 30

  data <- make_test_data(
    n_patients = 100,
    times = seq_len(follow_up),
    seed = 12345,
    treatment_effect = 0
  ) |>
    dplyr::group_by(id) |>
    dplyr::mutate(age = stats::rnorm(1, 50, 10)) |>
    dplyr::ungroup()

  baseline_data <- data[data$time == 1, ]

  absorb <- 6
  y_levels <- factor(sort(unique(data$y)), ordered = FALSE)
  times <- 1:follow_up

  fit.b <- VGAM::vglm(
    y ~ rms::rcs(time, 3) +
      tx +
      yprev +
      age,
    family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ tx),
    data = data
  )

  # The same model fitted by mostm(), which records the absorbing state.
  fit.a <- suppressWarnings(mostm(
    y ~ rms::rcs(time, 3) +
      tx +
      yprev +
      age,
    family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ tx),
    data = data,
    id_var = "id",
    absorb = absorb,
    engine = "vglm"
  ))$vglm_fit

  # Test single patient (first patient)
  a <- Hmisc::soprobMarkovOrdm(
    fit.b,
    baseline_data[1, ],
    times = times,
    ylevels = y_levels,
    absorb = absorb
  )

  b <- soprob_markov(
    model = fit.a,
    newdata = baseline_data[1, ],
    times = times
  )[1, , ]

  expect_equal(a, b, tolerance = 1e-15)
})

test_that("soprobMarkovOrdm and soprob_markov yield identical results - all patients", {
  skip_on_cran()
  skip_if_not_installed("Hmisc")
  skip_if_not_installed("rms")
  withr::local_seed(7890)

  follow_up <- 30

  data <- make_test_data(
    n_patients = 50, # Use smaller sample for full comparison
    times = seq_len(follow_up),
    seed = 12345,
    treatment_effect = 0
  ) |>
    dplyr::group_by(id) |>
    dplyr::mutate(age = stats::rnorm(1, 50, 10)) |>
    dplyr::ungroup()

  baseline_data <- data[data$time == 1, ]
  y_levels <- factor(sort(unique(data$y)), ordered = FALSE)
  times <- 1:follow_up
  absorb <- 6

  fit.b <- VGAM::vglm(
    y ~ rms::rcs(time, 3) +
      tx +
      yprev +
      age,
    family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ tx),
    data = data
  )

  # The same model fitted by mostm(), which records the absorbing state.
  fit.a <- suppressWarnings(mostm(
    y ~ rms::rcs(time, 3) +
      tx +
      yprev +
      age,
    family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ tx),
    data = data,
    id_var = "id",
    absorb = absorb,
    engine = "vglm"
  ))$vglm_fit

  # Test ALL patients
  # Get results from soprobMarkovOrdm (one patient at a time)
  results_hmisc <- array(
    dim = c(nrow(baseline_data), length(times), length(y_levels)),
    dimnames = list(NULL, NULL, levels(y_levels))
  )

  for (i in seq_len(nrow(baseline_data))) {
    results_hmisc[i, , ] <- Hmisc::soprobMarkovOrdm(
      fit.b,
      baseline_data[i, ],
      times = times,
      ylevels = y_levels,
      absorb = absorb
    )
  }

  # Get results from soprob_markov (all at once)
  results_new <- soprob_markov(
    model = fit.a,
    newdata = baseline_data,
    times = times
  )

  # Strip dimnames for fair comparison (soprob_markov adds them, manual loop doesn't)
  dimnames(results_new)[1:2] <- list(NULL, NULL)

  expect_equal(results_hmisc, results_new, tolerance = 1e-15)
})


# The effective coefficient matrix of a vglm fit, one row per linear predictor
# and one column per design column, from its coefficient vector `beta` and
# constraint matrices `C_list` (`VGAM::constraints()`).
constrained_coefficients <- function(beta, C_list) {
  M <- nrow(C_list[[1]])
  G <- matrix(
    0,
    nrow = M,
    ncol = length(C_list),
    dimnames = list(paste0("eta", 1:M), names(C_list))
  )
  curr <- 1
  for (j in seq_along(C_list)) {
    k <- ncol(C_list[[j]])
    G[, j] <- C_list[[j]] %*% beta[curr:(curr + k - 1)]
    curr <- curr + k
  }
  G
}

test_that("compiled plan matches markov_msm_build() and the R reference for PPO, with and without constraints", {
  skip_on_cran()
  follow_up <- 30
  times <- 1:follow_up
  absorb <- 6

  # User constraint matrices: a linear trend in the time effect across
  # thresholds and a separate treatment effect at the last threshold. Time
  # enters as `time` and `log(time)`, inline terms that prediction evaluates
  # at each requested time, so each can have its own constraint.
  constraints <- list(
    "(Intercept)" = diag(5),
    "time" = cbind(time_1 = 1, time_5 = 0:4),
    "log(time)" = cbind(PO_effect = 1),
    "tx" = cbind(PO_effect = rep(1, 5), Deviation_5th = c(rep(0, 4), 1)),
    "yprev" = cbind(PO_effect = 1),
    "age" = cbind(PO_effect = 1),
    "time:tx" = cbind(PO_effect = 1),
    "log(time):tx" = cbind(PO_effect = 1),
    "time:yprev" = cbind(PO_effect = 1),
    "tx:age" = cbind(PO_effect = 1)
  )
  cases <- list(
    list(
      label = "constrained PPO",
      n_patients = 100,
      age_seed = 12345,
      constraints = constraints,
      manual_tolerance = 1e-15
    ),
    list(
      label = "PPO",
      n_patients = 200,
      age_seed = 1234567,
      constraints = NULL,
      manual_tolerance = 1e-10
    )
  )

  for (case in cases) {
    data <- withr::with_seed(case$age_seed, {
      make_test_data(
        n_patients = case$n_patients,
        times = seq_len(follow_up),
        seed = 12345
      ) |>
        dplyr::group_by(id) |>
        dplyr::mutate(age = stats::rnorm(1, 50, 10)) |>
        dplyr::ungroup()
    })
    y_levels <- factor(sort(unique(data$y)), ordered = FALSE)

    # `constraints = NULL` keeps VGAM's constraints from `parallel`.
    fit <- suppressWarnings(mostm(
      y ~ time +
        log(time) +
        tx +
        yprev +
        age +
        time:tx +
        log(time):tx +
        yprev:time +
        tx:age,
      family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ tx + time),
      data = data,
      id_var = "id",
      absorb = absorb,
      constraints = case$constraints,
      engine = "vglm"
    ))$vglm_fit

    newdata <- data[data$time == 1, ] # Baseline rows

    # Both paths run the same native recursion in markov_msm_run(); they differ
    # only in how the design matrices and effective coefficients are built.
    # --- COMPILED PLAN (soprob_markov) ---
    res_plan <- soprob_markov(
      model = fit,
      newdata = newdata,
      times = times
    )

    # --- MANUAL BUILD (markov_msm_build + markov_msm_run) ---
    components <- markov_msm_build(
      model = fit,
      newdata = newdata,
      times = times,
      settings = markov_settings(y_levels = y_levels, absorb = absorb)
    )
    Gamma_hat <- constrained_coefficients(
      get_coef(fit),
      VGAM::constraints(fit)
    )
    res_manual <- markov_msm_run(
      components = components,
      Gamma = Gamma_hat,
      times = times,
      absorb = absorb
    )

    # --- R REFERENCE (pure-R recursion, coefficients read from VGAM) ---
    plan <- compile_sop_execution_plan(
      model = fit,
      newdata = newdata,
      times = times,
      settings = markov_settings(
        y_levels = y_levels,
        absorb = absorb
      )
    )
    res_reference <- reference_first_order_plan_sops(
      plan,
      reference_backend_gamma(fit, plan$components$col_names),
      category_probabilities = reference_checked_probabilities
    )

    # Fix dimnames for comparison
    dimnames(res_plan)[1:2] <- list(NULL)

    expect_equal(
      res_plan,
      res_manual,
      tolerance = case$manual_tolerance,
      info = case$label
    )
    expect_equal(
      unname(res_plan),
      res_reference,
      tolerance = 1e-12,
      info = case$label
    )
  }
})
