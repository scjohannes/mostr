# The compiled fast path and the reference path in R
# (`options(mostr.fast_path = FALSE)`) must agree when `by` names a column of
# the result (`time`, `state`, `estimate`) and when `baseline_time` is invalid
# for a time-benefit comparison with `time_map`.

build_by_collision_case <- function() {
  data <- make_markov_trajectories(
    n_patients = 80,
    times = 1:4,
    n_states = 4,
    thresholds = c(-1.5, 0, 1.5),
    allowed_start_state = 1:3,
    absorb = 4,
    treatment_effect = 0.4,
    seed = 2711
  ) |>
    prepare_markov_data(absorb = 4)
  # Data columns named like the result's `state` and `estimate` columns.
  data$grp <- ifelse(data$id %% 3 == 0, "a", "b")
  data$state <- data$grp
  data$estimate <- data$id %% 2
  model <- suppressWarnings(mostm(
    ordered(y) ~ yprev + time * tx + grp,
    data = data,
    first_followup_time = 1,
    id_var = "id",
    absorb = 4,
    engine = "mostr"
  ))
  list(model = model, data = data)
}

by_collision_case <- function() {
  grid_fixture("by collision case", build_by_collision_case)
}

# The result as a plain data frame without the stored model and settings.
plain_result <- function(x) {
  x <- as.data.frame(x)
  keep <- attributes(x)[c("names", "row.names")]
  attributes(x) <- keep
  class(x) <- "data.frame"
  x
}

# `code` once on the fast path and once on the reference path.
both_paths <- function(code) {
  code <- substitute(code)
  env <- parent.frame()
  list(
    fast = withr::with_options(list(mostr.fast_path = TRUE), eval(code, env)),
    reference = withr::with_options(
      list(mostr.fast_path = FALSE),
      eval(code, env)
    )
  )
}

expect_paths_agree <- function(res) {
  expect_equal(
    plain_result(res$fast),
    plain_result(res$reference),
    tolerance = 1e-10
  )
}

tx <- list(tx = c(0, 1))

test_that("avg_sops(by = 'time') keeps one row per visit on both paths", {
  model <- by_collision_case()$model
  res <- both_paths(avg_sops(model, variables = tx, times = 1:3, by = "time"))
  expect_paths_agree(res)
  expect_setequal(unique(res$fast$time), 1:3)
  # `time` already splits the averages, so grouping by it changes nothing.
  plain <- avg_sops(model, variables = tx, times = 1:3)
  expect_equal(
    plain_result(res$fast)[names(plain)],
    plain_result(plain),
    tolerance = 1e-10
  )
})

test_that("avg_sops(by = 'state') agrees when the data have a `state` column", {
  model <- by_collision_case()$model
  res <- both_paths(avg_sops(model, variables = tx, times = 1:3, by = "state"))
  expect_paths_agree(res)
  res <- both_paths(
    avg_sops(model, variables = tx, times = 1:3, by = c("time", "grp"))
  )
  expect_paths_agree(res)
})

test_that("avg_comparisons(estimand = 'sop', by = 'time') gives one row per visit", {
  model <- by_collision_case()$model
  res <- both_paths(avg_comparisons(
    model,
    variables = tx,
    estimand = "sop",
    state_sets = list(dead = "4"),
    times = 1:3,
    by = "time"
  ))
  expect_paths_agree(res)
  expect_identical(nrow(res$fast), 3L)
  expect_setequal(res$fast$time, 1:3)
})

test_that("avg_state_time(by = 'time') agrees on both paths", {
  model <- by_collision_case()$model
  res <- both_paths(avg_state_time(
    model,
    variables = tx,
    state_sets = list(low = c("1", "2"), dead = "4"),
    times = 1:3,
    by = "time"
  ))
  expect_paths_agree(res)
  # `time` is dropped from `by`, so the totals cover all visits.
  plain <- avg_state_time(
    model,
    variables = tx,
    state_sets = list(low = c("1", "2"), dead = "4"),
    times = 1:3
  )
  expect_equal(plain_result(res$fast), plain_result(plain), tolerance = 1e-10)
})

test_that("inferences() on avg_sops(by = 'time') runs on both paths", {
  skip_on_cran() # Slow (> 0.3 s); point-estimate `by = 'time'` parity runs on CRAN.
  model <- by_collision_case()$model
  res <- both_paths(inferences(
    avg_sops(model, variables = tx, times = 1:3, by = "time"),
    method = "mvn",
    n_draws = 20,
    seed = 1
  ))
  expect_equal(res$fast$estimate, res$reference$estimate, tolerance = 1e-10)
  expect_equal(res$fast$time, res$reference$time)
  expect_true(all(is.finite(res$fast$conf.low)))
})

test_that("`by = 'estimate'` is refused on both paths", {
  model <- by_collision_case()$model
  calls <- list(
    function() avg_sops(model, variables = tx, times = 1:3, by = "estimate"),
    function() {
      avg_state_time(
        model,
        variables = tx,
        state_sets = list(dead = "4"),
        times = 1:3,
        by = "estimate"
      )
    },
    function() {
      avg_comparisons(
        model,
        variables = tx,
        estimand = "sop",
        state_sets = list(dead = "4"),
        times = 1:3,
        by = "estimate"
      )
    },
    function() {
      avg_comparisons(
        model,
        variables = tx,
        estimand = "time_benefit",
        times = 1:3,
        by = "estimate"
      )
    }
  )
  for (call in calls) {
    for (fast in c(TRUE, FALSE)) {
      withr::with_options(list(mostr.fast_path = fast), {
        expect_error(call(), class = "mostr_error", regexp = "`estimate`")
      })
    }
  }
})

test_that("time benefit with `time_map` validates `baseline_time` on both paths", {
  skip_on_cran() # Slow (> 0.7 s); `validate_interpolation_baseline_time()` is covered on CRAN.
  model <- by_collision_case()$model
  time_map <- c("1" = 1, "2" = 3, "3" = 4, "4" = 7)
  time_benefit <- function(baseline_time) {
    avg_comparisons(
      model,
      variables = tx,
      estimand = "time_benefit",
      times = 1:4,
      time_map = time_map,
      baseline_time = baseline_time
    )
  }

  res <- both_paths(time_benefit(0))
  expect_paths_agree(res)

  too_late <- "must be earlier than the earliest mapped SOP time"
  not_scalar <- "must be a single finite numeric value"
  bad <- list(
    list(2, too_late),
    list(1, too_late),
    list(12, too_late),
    list(Inf, not_scalar),
    list(-Inf, not_scalar),
    list(c(0, 0.5), not_scalar),
    list("0", not_scalar)
  )
  for (case in bad) {
    for (fast in c(TRUE, FALSE)) {
      withr::with_options(list(mostr.fast_path = fast), {
        expect_error(
          time_benefit(case[[1]]),
          class = "mostr_error",
          regexp = case[[2]],
          fixed = TRUE
        )
      })
    }
  }

  # The MVN interval replays the same point calculation.
  withr::with_options(list(mostr.fast_path = TRUE), {
    expect_error(
      inferences(time_benefit(2), method = "mvn", n_draws = 10, seed = 1),
      class = "mostr_error",
      regexp = too_late,
      fixed = TRUE
    )
  })
})
