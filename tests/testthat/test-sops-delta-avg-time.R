delta_avg_time_case <- local({
  cases <- list()
  function(factor_time = FALSE) {
    skip_if_not_installed("VGAM")
    skip_if_not_installed("rms")
    key <- as.character(factor_time)
    if (is.null(cases[[key]])) {
      data <- make_test_data(n_patients = 35, times = 1:6, seed = 9461)
      if (factor_time) {
        data$time <- factor(data$time)
      }
      fit <- suppressWarnings(mostm(
        ordered(y) ~ time + tx + yprev,
        family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
        data = data,
        id_var = "id",
        first_followup_time = if (factor_time) levels(data$time)[1L] else 1,
        absorb = 6,
        engine = "vglm"
      ))
      cases[[key]] <<- list(
        fit = fit,
        times = if (factor_time) levels(data$time)[1:3] else 1:3,
        time_map = c("1" = 3, "2" = 7, "3" = 14)
      )
    }
    cases[[key]]
  }
})

test_that("average-time conditional variance agrees with numerical derivatives", {
  skip_on_cran()
  case <- delta_avg_time_case(factor_time = TRUE)
  for (real_time in c(FALSE, TRUE)) {
    point <- function(model) {
      avg_state_time(
        model,
        variables = list(tx = c(0, 1)),
        times = case$times,
        state_sets = list(lower = c("1", "2"), all = as.character(1:6)),
        time_map = if (real_time) case$time_map else NULL,
        target_times = if (real_time) c(0, 1, 4, 9, 14) else NULL,
        ci = FALSE
      )
    }
    raw <- point(case$fit)
    inferred <- inferences(raw, method = "delta", vcov = stats::vcov(case$fit))
    numerical <- numeric_jacobian(
      case$fit,
      function(model) point(model)$estimate
    )
    covariance <- stats::vcov(case$fit)[colnames(numerical), colnames(numerical)]
    expected <- numerical %*% covariance %*% t(numerical)

    expect_equal(inferred$estimate, raw$estimate, tolerance = 1e-12)
    expect_equal(
      unname(get_jacobian(inferred)),
      unname(numerical),
      tolerance = 2e-6
    )
    expect_equal(
      unname(mostr:::delta_vcov(inferred)),
      unname(expected),
      tolerance = 2e-6
    )
    expect_equal(
      inferred$std.error,
      sqrt(pmax(diag(expected), 0)),
      tolerance = 2e-6
    )
    all <- inferred$state_set == "all"
    expect_equal(
      inferred$estimate[all],
      rep(if (real_time) 14 else 3, sum(all))
    )
    expect_lt(max(inferred$std.error[all]), 1e-10)
    expect_identical(attr(inferred, "conf_type"), "wald")
    expect_null(attr(inferred, "draws"))
  }
})

test_that("unconditional average time includes baseline sampling and joint covariance", {
  skip_on_cran()
  case <- delta_avg_time_case()
  states <- list(
    lower = c("1", "2"),
    upper = as.character(3:6),
    all = as.character(1:6)
  )
  variables <- list(tx = c(0, 1))
  target_times <- c(0, 1, 4, 9, 14)
  point <- avg_state_time(
    case$fit,
    variables = variables,
    times = case$times,
    state_sets = states,
    time_map = case$time_map,
    target_times = target_times,
    ci = FALSE
  )
  inferred <- inferences(point, method = "delta")
  avg <- avg_sops(
    case$fit,
    variables = variables,
    times = case$times,
    ci = FALSE
  ) |>
    inferences(method = "delta", conf_type = "wald")
  source <- attr(avg, "analytical")
  baseline <- attr(avg, "newdata_pred")[
    seq_along(source$profile_ids),
    ,
    drop = FALSE
  ]

  nodes <- c(0, unname(case$time_map))
  weights <- vapply(
    seq_along(nodes),
    function(i) {
      values <- stats::approx(
        nodes,
        as.numeric(seq_along(nodes) == i),
        xout = target_times
      )$y
      sum(diff(target_times) * (head(values, -1L) + tail(values, -1L)) / 2)
    },
    numeric(1)
  )
  operator <- matrix(0, nrow(inferred), nrow(avg))
  anchor <- matrix(0, nrow(baseline), nrow(inferred))
  for (i in seq_len(nrow(inferred))) {
    selected <- as.character(avg$state) %in%
      states[[inferred$state_set[i]]] &
      avg$tx == inferred$tx[i]
    operator[i, ] <- selected * weights[-1L][match(avg$time, case$times)]
    indicator <- as.numeric(
      as.character(baseline$yprev) %in% states[[inferred$state_set[i]]]
    )
    anchor[, i] <- weights[1L] * (indicator - mean(indicator))
  }
  without_anchor <- source$influence %*% t(operator)
  influence <- without_anchor + anchor
  covariance <- stats::cov(influence) / nrow(influence)

  expect_equal(
    unname(attr(inferred, "analytical")$influence),
    unname(influence),
    tolerance = 1e-12
  )
  expect_equal(
    unname(mostr:::delta_vcov(inferred)),
    unname(covariance),
    tolerance = 1e-12
  )
  expect_equal(
    inferred$std.error^2,
    unname(diag(covariance)),
    tolerance = 1e-12
  )
  expect_gt(
    max(abs(covariance - stats::cov(without_anchor) / nrow(influence))),
    1e-4
  )
  expect_lt(max(inferred$std.error[inferred$state_set == "all"]), 1e-10)
  selected_rows <- c(1L, 3L)
  expect_equal(
    unname(mostr:::delta_vcov(inferred, rows = selected_rows)),
    unname(covariance[selected_rows, selected_rows]),
    tolerance = 1e-12
  )
})

test_that("real-time covariance respects omitted anchors and zero-length intervals", {
  skip_on_cran()
  case <- delta_avg_time_case()
  # A grid of mapped visit times only never reaches the starting-state time, so
  # the result matches omitting the starting state altogether.
  anchored <- avg_state_time(
    case$fit,
    times = case$times,
    time_map = case$time_map,
    target_times = unname(case$time_map),
    ci = FALSE
  ) |>
    inferences(method = "delta")
  unanchored <- avg_state_time(
    case$fit,
    times = case$times,
    time_map = case$time_map,
    baseline_time = NULL,
    ci = FALSE
  ) |>
    inferences(method = "delta")
  expect_equal(anchored$estimate, unanchored$estimate, tolerance = 1e-12)
  expect_equal(
    mostr:::delta_vcov(anchored),
    mostr:::delta_vcov(unanchored),
    tolerance = 1e-12
  )

  point <- avg_state_time(
    case$fit,
    times = case$times,
    time_map = case$time_map,
    target_times = 7,
    ci = FALSE
  )
  for (variance in c("conditional", "unconditional")) {
    inferred <- inferences(point, method = "delta", vcov = variance)
    expect_equal(inferred$estimate, rep(0, nrow(inferred)))
    expect_equal(inferred$std.error, rep(0, nrow(inferred)))
  }
})

test_that("unconditional observed-cohort times agree with patient-weight refits", {
  skip_on_cran()
  case <- delta_avg_time_case()
  point <- avg_state_time(
    case$fit,
    times = case$times,
    state_sets = list(lower = c("1", "2")),
    time_map = case$time_map,
    target_times = 0:14,
    ci = FALSE
  )
  inferred <- inferences(point, method = "delta")
  analytical <- attr(inferred, "analytical")
  fit_data <- case$fit$data$fit
  baseline <- attr(point, "newdata_pred")
  n <- nrow(baseline)
  patient_ids <- as.character(baseline$id[c(
    1L,
    which(as.character(baseline$yprev) %in% c("1", "2"))[1L]
  )])
  step <- 1e-2
  for (patient_id in unique(patient_ids)) {
    estimates <- vapply(
      c(-1, 1),
      function(direction) {
        fit_weights <- 1 +
          direction * step * (as.character(fit_data$id) == patient_id)
        fitted <- VGAM::vglm(
          ordered(y) ~ time + tx + yprev,
          family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
          data = fit_data,
          weights = fit_weights,
          coefstart = get_coef(case$fit),
          control = VGAM::vglm.control(epsilon = 1e-10, maxit = 100)
        )
        individual <- sops(
          mostr:::set_coef(case$fit, stats::coef(fitted)),
          newdata = baseline,
          times = case$times,
          ci = FALSE
        )
        total <- mostr:::time_in_state(
          individual,
          state_sets = c("1", "2"),
          time_map = case$time_map,
          target_times = 0:14
        )
        profile_weights <- 1 +
          direction * step * (as.character(total$id) == patient_id)
        stats::weighted.mean(total$total_time, profile_weights)
      },
      numeric(1)
    )
    numerical <- n * diff(estimates) / (2 * step)
    expected <- analytical$influence[
      match(patient_id, analytical$profile_ids),
      1L
    ]
    expect_equal(unname(numerical), unname(expected), tolerance = 2e-3)
  }
})

test_that("average-time analytical inference preserves restrictions and row alignment", {
  skip_on_cran()
  case <- delta_avg_time_case()
  point <- avg_state_time(case$fit, times = case$times, ci = FALSE)
  inferred <- inferences(point, method = "delta")
  reordered <- point[nrow(point):1L, , drop = FALSE]
  result <- inferences(reordered, method = "delta")
  expect_equal(result$std.error, rev(inferred$std.error), tolerance = 1e-12)

  supplied <- avg_state_time(
    case$fit,
    newdata = attr(point, "newdata_pred"),
    times = case$times,
    ci = FALSE
  )
  expect_snapshot(inferences(supplied, method = "delta"), error = TRUE)
  expect_no_error(inferences(supplied, method = "delta", vcov = "conditional"))
  grouped <- avg_state_time(case$fit, times = case$times, by = "tx", ci = FALSE)
  expect_snapshot(inferences(grouped, method = "delta"), error = TRUE)
})

starting_state_manual_time <- function(case, state, state_sets, target_times) {
  baseline <- attr(
    avg_sops(case$fit, times = case$times, ci = FALSE),
    "newdata_pred"
  )
  baseline$yprev[] <- as.character(state)
  individual <- sops(
    case$fit,
    newdata = baseline,
    times = case$times,
    ci = FALSE
  )
  mean(mostr:::time_in_state(
    individual,
    state_sets = state_sets,
    time_map = case$time_map,
    target_times = target_times
  )$total_time)
}

test_that("counterfactual starting states anchor the baseline at the set state", {
  skip_on_cran()
  case <- delta_avg_time_case()
  levels <- levels(attr(
    avg_sops(case$fit, times = case$times, ci = FALSE),
    "newdata_pred"
  )$yprev)
  starts <- factor(c("1", "2"), levels = levels)
  result <- avg_state_time(
    case$fit,
    variables = list(yprev = starts),
    times = case$times,
    state_sets = "1",
    time_map = case$time_map,
    target_times = 0:14,
    ci = FALSE
  )
  manual <- vapply(
    c("1", "2"),
    function(state) starting_state_manual_time(case, state, "1", 0:14),
    numeric(1)
  )
  expect_equal(
    result$estimate[match(c("1", "2"), as.character(result$yprev))],
    unname(manual),
    tolerance = 1e-10
  )

  comparison <- avg_comparisons(
    case$fit,
    variables = list(yprev = starts),
    times = case$times,
    state_sets = "1",
    estimand = "time_in_state",
    time_map = case$time_map,
    target_times = 0:14,
    ci = FALSE
  )
  expect_equal(
    comparison$estimate,
    unname(manual[["2"]] - manual[["1"]]),
    tolerance = 1e-10
  )
})

test_that("counterfactual starting states allow only conditional variance", {
  skip_on_cran()
  case <- delta_avg_time_case()
  levels <- levels(attr(
    avg_sops(case$fit, times = case$times, ci = FALSE),
    "newdata_pred"
  )$yprev)
  variables <- list(yprev = factor(c("1", "2"), levels = levels))
  point_fun <- function(model) {
    avg_state_time(
      model,
      variables = variables,
      times = case$times,
      state_sets = list(lower = c("1", "2")),
      time_map = case$time_map,
      target_times = 0:14,
      ci = FALSE
    )
  }
  point <- point_fun(case$fit)
  inferred <- inferences(point, method = "delta", vcov = "conditional")
  numerical <- numeric_jacobian(
    case$fit,
    function(model) point_fun(model)$estimate
  )
  covariance <- stats::vcov(case$fit)[colnames(numerical), colnames(numerical)]
  expect_equal(inferred$estimate, point$estimate, tolerance = 1e-12)
  expect_equal(
    unname(mostr:::delta_vcov(inferred)),
    unname(numerical %*% covariance %*% t(numerical)),
    tolerance = 2e-6
  )
  expect_no_error(inferences(point, method = "mvn", n_draws = 3, seed = 1))

  # The default variance of an average is unconditional, which is refused
  # here. Explicit unconditional variance and the bootstrap methods are rows
  # I04 to I07 of test-refusals.R.
  unconditional <- "starting state.*conditional"
  expect_error(inferences(point, method = "delta"), unconditional)
  sop_average <- avg_sops(
    case$fit,
    variables = variables,
    times = case$times,
    ci = FALSE
  )
  expect_no_error(
    inferences(sop_average, method = "delta", vcov = "conditional")
  )
  comparison <- avg_comparisons(
    case$fit,
    variables = variables,
    times = case$times,
    state_sets = "1",
    estimand = "time_in_state",
    time_map = case$time_map,
    target_times = 0:14,
    ci = FALSE
  )
  expect_error(inferences(comparison, method = "delta"), unconditional)
  expect_no_error(
    inferences(comparison, method = "delta", vcov = "conditional")
  )
})

test_that("interpolated SOP estimates and draws start at the set starting state", {
  skip_on_cran()
  case <- delta_avg_time_case()
  levels <- levels(attr(
    avg_sops(case$fit, times = case$times, ci = FALSE),
    "newdata_pred"
  )$yprev)
  avg <- avg_sops(
    case$fit,
    variables = list(yprev = factor(c("1", "3"), levels = levels)),
    times = case$times,
    ci = FALSE
  ) |>
    inferences(method = "mvn", n_draws = 4, seed = 1, return_draws = TRUE)
  interpolated <- interpolate_sops(avg, time_map = case$time_map)
  start <- interpolated[interpolated$time == 0, , drop = FALSE]
  expect_equal(
    start$estimate,
    as.numeric(as.character(start$state) == as.character(start$yprev))
  )
  draws <- attr(interpolated, "draws")
  start_draws <- draws[draws$time == 0, , drop = FALSE]
  expect_equal(nrow(start_draws), 4L * nrow(start))
  value <- if ("draw" %in% names(start_draws)) "draw" else "estimate"
  expect_equal(
    start_draws[[value]],
    as.numeric(
      as.character(start_draws$state) == as.character(start_draws$yprev)
    )
  )
})

test_that("time_in_state() on delta SOPs keeps the uncertainty avg_state_time() gives", {
  # Expected time in a set of states is a weighted sum of SOPs, so its delta
  # standard error follows from the SOPs' covariances. avg_state_time() computes
  # the same total directly, which gives an independent value to compare with.
  case <- delta_avg_time_case()
  variables <- list(tx = c(0, 1))
  for (variance in c("conditional", "unconditional")) {
    sop <- avg_sops(
      case$fit,
      variables = variables,
      times = case$times,
      ci = FALSE
    ) |>
      inferences(method = "delta", vcov = variance)
    total <- mostr:::time_in_state(sop, state_sets = c("1", "2"))
    direct <- avg_state_time(
      case$fit,
      variables = variables,
      times = case$times,
      state_sets = list(lower = c("1", "2")),
      ci = FALSE
    ) |>
      inferences(method = "delta", vcov = variance)
    direct <- direct[match(total$tx, direct$tx), , drop = FALSE]
    expect_equal(total$total_time, direct$estimate, tolerance = 1e-10)
    expect_true(all(c("std.error", "conf.low", "conf.high") %in% names(total)))
    expect_equal(total$std.error, direct$std.error, tolerance = 1e-8, label = variance)
    expect_equal(total$conf.low, direct$conf.low, tolerance = 1e-8, label = variance)
    expect_equal(total$conf.high, direct$conf.high, tolerance = 1e-8, label = variance)
  }
})

test_that("time_in_state() keeps delta uncertainty on the real-time scale", {
  # On the real-time scale the total also counts the time spent in the
  # starting state from `baseline_time`. Under unconditional variance, the
  # share of sampled patients starting in a target state varies with the
  # sample, which avg_state_time() includes.
  skip_on_cran()
  case <- delta_avg_time_case()
  variables <- list(tx = c(0, 1))
  for (variance in c("conditional", "unconditional")) {
    for (target_times in list(NULL, 0:14)) {
      sop <- avg_sops(
        case$fit,
        variables = variables,
        times = case$times,
        ci = FALSE
      ) |>
        inferences(method = "delta", vcov = variance)
      total <- mostr:::time_in_state(
        sop,
        state_sets = c("1", "2"),
        time_map = case$time_map,
        target_times = target_times
      )
      direct <- avg_state_time(
        case$fit,
        variables = variables,
        times = case$times,
        state_sets = list(lower = c("1", "2")),
        time_map = case$time_map,
        target_times = target_times,
        ci = FALSE
      ) |>
        inferences(method = "delta", vcov = variance)
      direct <- direct[match(total$tx, direct$tx), , drop = FALSE]
      label <- paste(variance, length(target_times))
      expect_equal(total$total_time, direct$estimate, tolerance = 1e-10)
      expect_equal(total$std.error, direct$std.error, tolerance = 1e-8, label = label)
      expect_equal(total$conf.low, direct$conf.low, tolerance = 1e-8, label = label)
      expect_equal(total$conf.high, direct$conf.high, tolerance = 1e-8, label = label)
    }
  }
})

test_that("time_in_state() on per-profile delta SOPs matches state_time()", {
  skip_on_cran()
  case <- delta_avg_time_case()
  variables <- list(tx = c(0, 1))
  sop <- sops(
    case$fit,
    variables = variables,
    times = case$times,
    ci = FALSE
  ) |>
    inferences(method = "delta")
  for (time_map in list(NULL, case$time_map)) {
    total <- mostr:::time_in_state(
      sop,
      state_sets = c("1", "2"),
      time_map = time_map
    )
    direct <- state_time(
      case$fit,
      variables = variables,
      times = case$times,
      state_sets = list(lower = c("1", "2")),
      time_map = time_map,
      ci = FALSE
    ) |>
      inferences(method = "delta")
    expect_equal(nrow(total), nrow(direct))
    direct <- direct[match(total$rowid, direct$rowid), , drop = FALSE]
    label <- if (is.null(time_map)) "visits" else "real time"
    expect_equal(total$total_time, direct$estimate, tolerance = 1e-10)
    expect_gt(min(total$std.error), 0)
    expect_equal(total$std.error, direct$std.error, tolerance = 1e-8, label = label)
    expect_equal(total$conf.low, direct$conf.low, tolerance = 1e-8, label = label)
    expect_equal(total$conf.high, direct$conf.high, tolerance = 1e-8, label = label)
  }

  # Interpolated SOPs no longer match the stored derivatives, so time_in_state()
  # stops instead of returning totals without their uncertainty.
  interpolated <- suppressWarnings(
    interpolate_sops(sop, time_map = case$time_map)
  )
  expect_error(
    mostr:::time_in_state(interpolated, state_sets = "1"),
    "already interpolated",
    class = "mostr_error"
  )
  # Without the other states, interpolation renormalizes the remaining
  # probabilities, which the stored derivatives do not describe.
  kept <- sop[as.character(sop$state) %in% c("1", "2"), , drop = FALSE]
  expect_error(
    mostr:::time_in_state(kept, state_sets = "1", time_map = case$time_map),
    "all states",
    class = "mostr_error"
  )
})

test_that("time_in_state() follows the latest inferences() run, not an earlier delta one", {
  # A second inferences() run replaces the first. The delta run's derivatives
  # must not stay on the result, or time_in_state() reports delta standard
  # errors for SOPs whose uncertainty now comes from simulation draws.
  case <- delta_avg_time_case()
  sop <- avg_sops(
    case$fit,
    variables = list(tx = c(0, 1)),
    times = case$times,
    ci = FALSE
  )
  fresh <- inferences(sop, method = "mvn", n_draws = 50, seed = 2718, return_draws = TRUE)
  rerun <- sop |>
    inferences(method = "delta") |>
    inferences(method = "mvn", n_draws = 50, seed = 2718, return_draws = TRUE)
  expect_equal(rerun$conf.low, fresh$conf.low)
  expect_null(attr(rerun, "analytical", exact = TRUE))

  total_fresh <- mostr:::time_in_state(fresh, state_sets = c("1", "2"))
  total_rerun <- mostr:::time_in_state(rerun, state_sets = c("1", "2"))
  expect_equal(total_rerun$conf.low, total_fresh$conf.low)
  expect_equal(total_rerun$conf.high, total_fresh$conf.high)
  expect_equal(names(total_rerun), names(total_fresh))
})

test_that("time_in_state() follows a delta inferences() run after an mvn one", {
  # The reverse order: the simulation draws of the first run must not stay on
  # the delta result, where they would be read in place of its derivatives.
  case <- delta_avg_time_case()
  sop <- avg_sops(
    case$fit,
    variables = list(tx = c(0, 1)),
    times = case$times,
    ci = FALSE
  )
  fresh <- inferences(sop, method = "delta")
  rerun <- sop |>
    inferences(method = "mvn", n_draws = 50, seed = 2718, return_draws = TRUE) |>
    inferences(method = "delta")
  expect_null(attr(rerun, "draws"))
  expect_null(attr(rerun, "n_draws"))
  expect_equal(rerun$std.error, fresh$std.error)
  expect_equal(rerun$conf.low, fresh$conf.low)

  total_fresh <- mostr:::time_in_state(fresh, state_sets = c("1", "2"))
  total_rerun <- mostr:::time_in_state(rerun, state_sets = c("1", "2"))
  expect_equal(total_rerun, total_fresh)
})
