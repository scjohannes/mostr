test_that("analytical averaging checks scenario and starting-profile order", {
  skip_on_cran()
  skip_if_not_installed("VGAM")
  skip_if_not_installed("rms")
  data <- make_test_data(n_patients = 48, times = 1:6, seed = 2711)
  model <- make_test_model(data)
  baseline <- data[!duplicated(data$id), , drop = FALSE][1:8, , drop = FALSE]
  baseline$metadata <- I(cbind(first = 1:8, second = 8:1))
  variables <- list(tx = c(0, 1))
  average <- avg_sops(
    model,
    newdata = baseline,
    variables = variables,
    times = 1:3,
    ci = FALSE
  )
  inferred <- inferences(average, method = "delta", vcov = stats::vcov(model))
  newdata <- attr(average, "newdata_pred")
  plan <- delta_compile_plan(
    average,
    model,
    newdata,
    times = 1:3
  )
  full <- run_sop_delta_plan(plan, model)
  reference <- delta_average_profile_arrays(
    full$probabilities,
    full$jacobian,
    grid = do.call(expand.grid, variables),
    times = 1:3,
    y_levels = 1:6,
    variables = variables,
    n_each = nrow(baseline)
  )
  index <- delta_match_cells(average, reference$cells, c("time", "state", "tx"))
  expect_equal(
    average$estimate,
    reference$cells$estimate[index],
    tolerance = 1e-12
  )
  expect_equal(
    unname(get_jacobian(inferred)),
    unname(reference$jacobian[index, , drop = FALSE]),
    tolerance = 1e-12
  )

  n <- nrow(baseline)
  reordered <- average
  attr(reordered, "newdata_pred") <- newdata[
    c(rev(seq_len(n)), n + rev(seq_len(n))),
    ,
    drop = FALSE
  ]
  expect_equal(
    inferences(
      reordered,
      method = "delta",
      vcov = stats::vcov(model)
    )$std.error,
    inferred$std.error,
    tolerance = 1e-12
  )
  layouts <- list(
    interleaved = as.vector(rbind(seq_len(n), n + seq_len(n))),
    reversed_scenarios = c(n + seq_len(n), seq_len(n)),
    reversed_second_profile_order = c(seq_len(n), n + rev(seq_len(n)))
  )
  for (rows in layouts) {
    malformed <- average
    attr(malformed, "newdata_pred") <- newdata[rows, , drop = FALSE]
    expect_error(
      inferences(malformed, method = "delta", vcov = stats::vcov(model)),
      "same starting-profile order"
    )
  }
})

# `sops()` and `comparisons()` copy the profile columns into their result, and
# each result row's key is built from those columns. A matrix column, such as
# one made with `I(cbind(a, b))`, must give one key per row: `as.character()`
# of a two-column matrix gave two, so `vcov()` asked for rows that don't exist.
test_that("vcov() of delta results whose profiles have a matrix column has one row per result row", {
  skip_if_not_installed("VGAM")
  skip_if_not_installed("rms")
  data <- make_test_data(n_patients = 48, times = 1:6, seed = 2711)
  model <- make_test_model(data)
  profiles <- data[!duplicated(data$id), , drop = FALSE][1:4, , drop = FALSE]
  profiles$metadata <- I(cbind(first = 1:4, second = 4:1))

  individual <- inferences(
    sops(model, newdata = profiles, times = 1:3, ci = FALSE),
    method = "delta"
  )
  covariance <- mostr:::delta_vcov(individual)
  expect_identical(dim(covariance), c(nrow(individual), nrow(individual)))
  expect_equal(sqrt(diag(covariance)), individual$std.error, ignore_attr = TRUE)
  expect_false(anyDuplicated(rownames(covariance)) > 0)

  contrast <- inferences(
    comparisons(model, newdata = profiles, variables = "tx", times = 1:3, ci = FALSE),
    method = "delta"
  )
  covariance <- mostr:::delta_vcov(contrast)
  expect_identical(dim(covariance), c(nrow(contrast), nrow(contrast)))
  expect_equal(sqrt(diag(covariance)), contrast$std.error, ignore_attr = TRUE)
})
