# State labels are names, so relabelling the states (keeping their order) must
# not change any result, including bootstrap refits. Bootstrap resamples can
# lack a state; the refit then drops it and keeps the labels of the rest, which
# must work for letter labels on factor columns as it does for numbers.

letter_case <- function() {
  case <- make_comparisons_case()
  data <- case$data
  labels <- c("1" = "a", "2" = "b", "3" = "c")
  data$y <- factor(labels[as.character(data$y)], levels = c("a", "b", "c"))
  data$yprev <- factor(labels[as.character(data$yprev)], levels = c("a", "b", "c"))
  model <- mostm(
    ordered(y) ~ time + tx + marker + yprev,
    family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
    data = data,
    first_followup_time = 1,
    id_var = "id",
    absorb = "c",
    engine = "vglm"
  )
  list(numbers = case, letters = list(model = model, data = data))
}

test_that("bootstrap results don't depend on whether states are numbers or letters", {
  skip_on_cran()
  cases <- letter_case()
  numbers <- avg_sops(cases$numbers$model, times = 1:3, ci = FALSE)
  letters <- avg_sops(cases$letters$model, times = 1:3, ci = FALSE)
  expect_equal(letters$estimate, numbers$estimate, tolerance = 1e-8)

  skip_on_cran()
  for (method in c("bootstrap", "fwb")) {
    with_numbers <- inferences(numbers, method = method, n_draws = 5, seed = 7)
    expect_no_warning(
      with_letters <- inferences(letters, method = method, n_draws = 5, seed = 7)
    )
    expect_equal(
      with_letters$std.error,
      with_numbers$std.error,
      tolerance = 1e-6,
      info = method
    )
  }
})

# Every resample below holds only the patients who never reach state 3, so
# each refit lacks that state.
resample_never_absorbed <- function(data) {
  ids <- setdiff(unique(data$id), data$id[data$y == 3])
  function(data, id_var, n_boot) {
    replicate(
      n_boot,
      data.frame(original_id = ids, new_id = paste0(ids, "_1"), boot_id = 1),
      simplify = FALSE
    )
  }
}

# Such resamples also lose the absorbing state, which is reported.
muffle_absent_absorbing_state <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      if (grepl("Absorbing state(s) 3 not present", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

test_that("a resample that lacks a state is relabelled whatever the response is called", {
  skip_on_cran()
  case <- make_comparisons_case()
  renamed <- case$data
  names(renamed)[names(renamed) == "y"] <- "state"
  renamed_model <- mostm(
    ordered(state) ~ time + tx + marker + yprev,
    family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
    data = renamed,
    first_followup_time = 1,
    id_var = "id",
    absorb = 3,
    engine = "vglm"
  )
  with_y <- avg_sops(case$model, times = 1:2)
  with_state <- avg_sops(renamed_model, times = 1:2)
  expect_equal(with_state$estimate, with_y$estimate, tolerance = 1e-8)

  local_mocked_bindings(fast_group_bootstrap = resample_never_absorbed(case$data))
  boot_y <- muffle_absent_absorbing_state(
    inferences(with_y, method = "bootstrap", n_draws = 2, seed = 1)
  )
  boot_state <- muffle_absent_absorbing_state(
    inferences(with_state, method = "bootstrap", n_draws = 2, seed = 1)
  )
  expect_equal(boot_state$conf.low, boot_y$conf.low, tolerance = 1e-8)
  expect_equal(boot_state$conf.high, boot_y$conf.high, tolerance = 1e-8)
  # The absent state has probability 0 in every refit.
  expect_true(all(boot_y$conf.high[boot_y$state == 3] == 0))
})

# Covariate factors are not states: their levels must neither hide a missing
# state nor be renumbered.
test_that("bootstrap refits relabel only the response and yprev", {
  skip_on_cran()
  case <- make_comparisons_case()
  data <- case$data
  data$tx <- factor(data$tx)
  fit <- mostm(
    ordered(y) ~ time + tx + marker + yprev,
    family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
    data = data,
    first_followup_time = 1,
    id_var = "id",
    absorb = 3,
    engine = "vglm"
  )
  never_absorbed <- data[!data$id %in% unique(data$id[data$y == 3]), , drop = FALSE]
  as_factor <- mostr:::bootstrap_analysis_wrapper(
    boot_data = never_absorbed,
    model = fit,
    factor_cols = character(0),
    original_data = data
  )
  as_number <- mostr:::bootstrap_analysis_wrapper(
    boot_data = case$data[!case$data$id %in% unique(case$data$id[case$data$y == 3]), , drop = FALSE],
    model = case$model,
    factor_cols = character(0),
    original_data = case$data
  )
  expect_equal(
    unname(stats::coef(as_factor$model)["tx1"]),
    unname(stats::coef(as_number$model)["tx"]),
    tolerance = 1e-8
  )
  # One threshold is left of the original two.
  expect_true(is.finite(stats::coef(as_factor$model)[["(Intercept)"]]))
  expect_false("(Intercept):2" %in% names(stats::coef(as_factor$model)))
})

# The previous-state column is the one named in `mostm(p_var = )`, whatever it
# is called. A resample that lacks a state must drop that state's level from
# it, as from a column called `yprev`; `rms::orm()` cannot fit with an empty
# level.
test_that("bootstrap refits drop absent states from a renamed previous-state column", {
  skip_on_cran()
  skip_if_not_installed("rms")
  data <- make_test_data(n_patients = 120, times = 1:6, seed = 9461)
  data$yprev <- factor(data$yprev)
  renamed <- data
  names(renamed)[names(renamed) == "yprev"] <- "prev_state"
  fit_yprev <- mostm(
    ordered(y) ~ time + tx + yprev,
    data = data,
    id_var = "id",
    absorb = 6
  )
  fit_renamed <- mostm(
    ordered(y) ~ time + tx + prev_state,
    data = renamed,
    id_var = "id",
    p_var = "prev_state",
    absorb = 6
  )

  # Resample holding only the participants who were never in state 1.
  ids <- setdiff(unique(data$id), data$id[data$y == 1 | data$yprev == 1])
  boot_yprev <- data[data$id %in% ids, , drop = FALSE]
  boot_renamed <- renamed[renamed$id %in% ids, , drop = FALSE]
  refit_yprev <- mostr:::bootstrap_analysis_wrapper(
    boot_data = boot_yprev,
    model = fit_yprev,
    factor_cols = c("y", "yprev"),
    original_data = data
  )
  refit_renamed <- mostr:::bootstrap_analysis_wrapper(
    boot_data = boot_renamed,
    model = fit_renamed,
    factor_cols = c("y", "prev_state"),
    original_data = renamed
  )
  expect_false("1" %in% levels(refit_renamed$data$prev_state))
  expect_equal(
    unname(stats::coef(refit_renamed$model)),
    unname(stats::coef(refit_yprev$model)),
    tolerance = 1e-8
  )
})

# With a numeric response, results give `state` as a number. The refit
# bootstrap and FWB built the draws of `by` groups and of individual SOPs with
# `state` as a factor, and `interpolate_sops()` joins the draws to the result
# with data.table, which refuses to join a factor to a number.
test_that("bootstrap and FWB draws of a numeric response can be interpolated", {
  skip_on_cran()
  skip_if_not_installed("rms")
  case <- make_comparisons_case()
  fit_with <- function(y) {
    data <- case$data
    data$y <- y
    mostm(
      y ~ time + tx + marker + yprev,
      data = data,
      first_followup_time = 1,
      id_var = "id",
      absorb = 3
    )
  }
  numeric_model <- fit_with(as.integer(as.character(case$data$y)))
  factor_model <- fit_with(factor(case$data$y, ordered = TRUE))
  expect_true(is.numeric(avg_sops(numeric_model, times = 1:2, ci = FALSE)$state))

  for (method in c("bootstrap", "fwb")) {
    by_group <- function(model) {
      interpolate_sops(
        inferences(
          avg_sops(model, times = 1:4, by = "marker", ci = FALSE),
          method = method,
          n_draws = 4,
          seed = 11,
          return_draws = TRUE
        ),
        time_map = case$time_map
      )
    }
    with_numbers <- by_group(numeric_model)
    with_factor <- by_group(factor_model)
    expect_equal(with_numbers$conf.low, with_factor$conf.low, tolerance = 1e-8, info = method)
    expect_equal(with_numbers$conf.high, with_factor$conf.high, tolerance = 1e-8, info = method)

    totals <- function(model) {
      inferences(
        avg_state_time(model, times = 1:4, time_map = case$time_map, by = "marker", ci = FALSE),
        method = method,
        n_draws = 4,
        seed = 11
      )
    }
    expect_equal(
      totals(numeric_model)$conf.low,
      totals(factor_model)$conf.low,
      tolerance = 1e-8,
      info = method
    )
  }

  individual <- function(model) {
    interpolate_sops(
      inferences(
        sops(model, times = 1:4, ci = FALSE),
        method = "fwb",
        n_draws = 4,
        seed = 11,
        return_draws = TRUE
      ),
      time_map = case$time_map
    )
  }
  expect_equal(
    individual(numeric_model)$conf.low,
    individual(factor_model)$conf.low,
    tolerance = 1e-8
  )
})
