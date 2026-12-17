test_that("plot_transitions creates empirical joint-proportion heatmaps", {
  data <- data.frame(
    id = rep(1:4, each = 2),
    week = rep(1:2, times = 4),
    yprev = c(1, 1, 1, 2, 2, 2, 2, 3),
    y = c(1, 2, 2, 2, 2, 3, 3, 3),
    tx = rep(c(0, 1), each = 4)
  )

  plot <- plot_transitions(
    data,
    time_var = "week",
    y_var = "y",
    p_var = "yprev"
  )

  expect_s3_class(plot, "ggplot")
  expect_s3_class(plot$layers[[1]]$geom, "GeomTile")
  expect_equal(plot$labels$fill, "Transition proportion")
  expect_equal(
    as.numeric(tapply(plot$data$estimate, plot$data$.time_key, sum)),
    c(1, 1)
  )
  # One of the four patients goes from state 1 to state 1 at week 1.
  stay_in_1 <- plot$data$.time_key == "1" &
    plot$data$previous_state == "1" &
    plot$data$state == "1"
  expect_equal(plot$data$estimate[stay_in_1], 0.25)
})

test_that("plot_transitions orders time facets chronologically", {
  skip_on_cran()
  # Numeric-looking character and factor weeks sort as numbers, and sparse
  # unsorted numeric times sort chronologically.
  twelve_weeks <- data.frame(
    id = rep(1:2, each = 12),
    week = rep(1:12, times = 2),
    yprev = rep(1, 24),
    y = rep(1, 24)
  )
  sparse <- data.frame(
    id = rep(1:2, each = 3),
    week = rep(c(7, 14, 1), times = 2),
    yprev = rep(1, 6),
    y = rep(1, 6)
  )
  cases <- list(
    list(
      label = "character weeks",
      data = transform(twelve_weeks, week = as.character(week)),
      times = NULL,
      expected = paste0("Time ", 1:12)
    ),
    list(
      label = "factor weeks",
      data = transform(twelve_weeks, week = factor(as.character(week))),
      times = NULL,
      expected = paste0("Time ", 1:12)
    ),
    list(
      label = "sparse numeric weeks",
      data = sparse,
      times = c(1, 7, 14),
      expected = paste0("Time ", c(1, 7, 14))
    )
  )

  for (case in cases) {
    plot <- plot_transitions(
      case$data,
      times = case$times,
      time_var = "week",
      y_var = "y",
      p_var = "yprev"
    )
    expect_equal(levels(plot$data$.panel), case$expected, info = case$label)
  }
})

test_that("model transition diagnostics evaluate full sparse numeric grids for both Markov orders", {
  base_model <- structure(list(), class = "vglm", markov_id_var = "id")
  # The visits are filled in from the fit's own visits, here daily ones.
  attr(base_model, "markov_refit_data") <- data.frame(id = 1, time = 1:14)
  orders <- list(
    first = list(
      newdata = data.frame(id = 1, time = 0, yprev = factor(1, levels = 1:2)),
      p2_var = NULL
    ),
    second = list(
      newdata = data.frame(
        id = 1,
        time = 0,
        ypprev = factor(1, levels = 1:2),
        yprev = factor(1, levels = 1:2)
      ),
      p2_var = "ypprev"
    )
  )

  for (order in names(orders)) {
    order_model <- with_fit_settings(
      base_model,
      id_var = "id",
      y_levels = 1:2,
      p2_var = orders[[order]]$p2_var
    )
    predicted_times <- numeric()
    with_mocked_bindings(
      validate_markov_model = function(object) NULL,
      predict_vglm_response_markov = function(object, newdata) {
        predicted_times <<- c(predicted_times, unique(newdata$time))
        out <- matrix(c(1, 0), nrow = nrow(newdata), ncol = 2, byrow = TRUE)
        colnames(out) <- c("1", "2")
        out
      },
      {
        plot <- plot_transitions(
          order_model,
          newdata = orders[[order]]$newdata,
          times = c(1, 7, 14),
          y_levels = 1:2,
          p2_var = orders[[order]]$p2_var,
          seed = 1,
          show_values = FALSE
        )
      }
    )

    expect_equal(predicted_times, 1:14, info = order)
    expect_equal(
      levels(plot$data$.panel),
      paste0("Time ", c(1, 7, 14)),
      info = order
    )
    expect_setequal(as.character(plot$data$.time_key), c("1", "7", "14"))
  }
})

test_that("model diagnostics expand sparse factor visit grids", {
  time_info <- list(
    is_factor = TRUE,
    levels = paste0("visit", 1:4),
    ordered = TRUE
  )
  requested <- factor(
    c("visit2", "visit4"),
    levels = time_info$levels,
    ordered = TRUE
  )

  # Stored starting profiles start at the first follow-up visit.
  model <- with_fit_settings(
    structure(
      list(),
      class = "vglm",
      markov_id_var = "id",
      markov_starting_profile_metadata = list(first_followup_time = "visit1")
    ),
    y_levels = 1:2
  )

  out <- complete_plot_recursion_times(
    requested,
    time_info,
    model = model,
    time_var = "time",
    newdata_supplied = FALSE
  )

  expect_equal(as.character(out), paste0("visit", 1:4))
  expect_equal(levels(out), time_info$levels)
  expect_equal(is.ordered(out), TRUE)
})

test_that("transition traces preserve first- and second-order SOP marginals", {
  model <- structure(list(), class = "vglm", markov_id_var = "id")
  model_first <- with_fit_settings(model, y_levels = 1:2)
  model_second <- with_fit_settings(model, p2_var = "ypprev", y_levels = 1:2)
  first_order <- data.frame(
    id = 1:2,
    time = 0,
    yprev = factor(c(1, 2), levels = 1:2)
  )
  second_order <- data.frame(
    id = 1:2,
    time = 0,
    ypprev = factor(c(1, 2), levels = 1:2),
    yprev = factor(c(1, 2), levels = 1:2)
  )

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    predict_vglm_response_markov = function(object, newdata) {
      p2 <- ifelse(as.character(newdata$yprev) == "1", 0.25, 0.75)
      cbind("1" = 1 - p2, "2" = p2)
    },
    {
      trace_first <- mostr:::markov_transition_trace(
        model,
        data = first_order,
        times = 1:3,
        settings = markov_settings(id_var = "id", y_levels = 1:2)
      )
      sops_first <- soprob_markov(
        model_first,
        newdata = first_order,
        times = 1:3
      )
      trace_second <- mostr:::markov_transition_trace(
        model,
        data = second_order,
        times = 1:3,
        settings = markov_settings(
          id_var = "id",
          p2_var = "ypprev",
          y_levels = 1:2
        )
      )
      sops_second <- soprob_markov(
        model_second,
        newdata = second_order,
        times = 1:3
      )
    }
  )

  expect_equal(trace_first$sops, sops_first)
  expect_equal(
    apply(trace_first$transitions, c(1, 2, 4), sum),
    trace_first$sops
  )
  expect_equal(trace_second$sops, sops_second)
  expect_equal(
    apply(trace_second$transitions, c(1, 2, 4), sum),
    trace_second$sops
  )
})

test_that("plot_transitions computes second-order treatment differences", {
  model <- with_fit_settings(
    structure(list(), class = "vglm", markov_id_var = "id"),
    p2_var = "ypprev",
    y_levels = 1:2
  )
  newdata <- data.frame(
    id = 1:2,
    time = 0,
    ypprev = factor(1, levels = 1:2),
    yprev = factor(1, levels = 1:2),
    tx = 0
  )

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    predict_vglm_response_markov = function(object, newdata) {
      out <- cbind(
        "1" = ifelse(newdata$tx == 0, 1, 0),
        "2" = ifelse(newdata$tx == 0, 0, 1)
      )
      out
    },
    {
      plot <- plot_transitions(
        model,
        newdata = newdata,
        times = 1,
        variables = list(tx = c(0, 1)),
        comparison = "difference",
        y_levels = 1:2,
        p2_var = "ypprev",
        seed = 1
      )
    }
  )

  diff_12 <- plot$data$estimate[
    plot$data$previous_state == "1" & plot$data$state == "2"
  ]
  diff_11 <- plot$data$estimate[
    plot$data$previous_state == "1" & plot$data$state == "1"
  ]

  expect_s3_class(plot, "ggplot")
  expect_equal(plot$labels$fill, "Difference in transition proportion")
  expect_equal(diff_12, 1)
  expect_equal(diff_11, -1)
})

test_that("model-based plots take settings from the fit and refuse others", {
  model <- with_fit_settings(
    structure(list(), class = "vglm", markov_id_var = "id"),
    id_var = "id",
    p2_var = "ypprev",
    y_levels = 1:2
  )
  newdata <- data.frame(
    id = 1:2,
    time = 0,
    ypprev = factor(c(1, 2), levels = 1:2),
    yprev = factor(c(2, 1), levels = 1:2),
    tx = 0
  )

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    predict_vglm_response_markov = function(object, newdata) {
      p2 <- ifelse(as.character(newdata$ypprev) == "2", 0.8, 0.3)
      cbind("1" = 1 - p2, "2" = p2)
    },
    {
      fitted_order <- plot_transitions(model, newdata = newdata, times = 1:3)
      explicit <- plot_transitions(
        model,
        newdata = newdata,
        times = 1:3,
        p2_var = "ypprev"
      )
      expect_error(
        plot_transitions(model, newdata = newdata, times = 1:3, p2_var = "y2"),
        "does not match the fitted model"
      )
      expect_error(
        plot_correlation(model, newdata = newdata, times = 1:3, time_var = "t"),
        "does not match the fitted model"
      )
      expect_error(
        plot_variogram(model, newdata = newdata, times = 1:3, id_var = "pid"),
        "does not match the fitted model"
      )
      expect_error(
        plot_correlation(model, newdata = newdata, times = 1:3, y_levels = 2:1),
        "fitted order"
      )
    }
  )

  # Leaving `p2_var` out plots the fit's second-order recursion.
  expect_equal(fitted_order$data, explicit$data)
})

test_that("plot_transitions carries absorbing states absent from yprev levels", {
  model <- with_fit_settings(
    structure(list(), class = "vglm", markov_id_var = "id"),
    y_levels = 1:2,
    absorb = 2
  )
  newdata <- data.frame(
    id = 1,
    time = 0,
    yprev = factor(1, levels = 1)
  )

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    predict_vglm_response_markov = function(object, newdata) {
      if (anyNA(newdata$yprev)) {
        stop("missing previous state")
      }
      out <- matrix(c(0, 1), nrow = nrow(newdata), ncol = 2, byrow = TRUE)
      colnames(out) <- c("1", "2")
      out
    },
    {
      plot <- plot_transitions(
        model,
        newdata = newdata,
        times = 1:2,
        seed = 1
      )
    }
  )

  expect_s3_class(plot, "ggplot")
  expect_equal(sum(plot$data$n), 2)
  # The patient moves from state 1 to state 2 at visit 1 and stays in the
  # absorbing state 2 at visit 2, although 2 is not a level of `yprev`.
  transition <- function(visit, from, to) {
    plot$data$estimate[
      plot$data$.time_key == visit &
        plot$data$previous_state == from &
        plot$data$state == to
    ]
  }
  expect_equal(transition("1", "1", "2"), 1)
  expect_equal(transition("2", "2", "2"), 1)
  expect_false(anyNA(plot$data$estimate))
})

test_that("plot_transitions summarizes blrm transition draws without sampling", {
  model <- with_fit_settings(
    structure(
      list(
        y_levels = 1:2,
        draws = matrix(0, nrow = 3, ncol = 1)
      ),
      class = "blrm",
      markov_id_var = "id"
    ),
    y_levels = 1:2
  )
  newdata <- data.frame(
    time = 0,
    yprev = factor(1, levels = 1:2)
  )
  calls <- list()

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    predict_blrm_response_markov = function(
      object,
      newdata,
      include_re,
      id_var,
      draw_indices,
      gamma_draws
    ) {
      calls[[length(calls) + 1L]] <<- list(
        include_re = include_re,
        id_var = id_var,
        draw_indices = draw_indices,
        gamma_draws = gamma_draws
      )
      out <- array(
        NA_real_,
        dim = c(length(draw_indices), nrow(newdata), 2L),
        dimnames = list(draw_indices, rownames(newdata), c("1", "2"))
      )
      out[,, 1] <- matrix(
        rep(c(1, 0, 0), nrow(newdata)),
        nrow = length(draw_indices)
      )
      out[,, 2] <- matrix(
        rep(c(0, 1, 1), nrow(newdata)),
        nrow = length(draw_indices)
      )
      out
    },
    {
      plot <- plot_transitions(
        model,
        newdata = newdata,
        times = 1,
        y_levels = 1:2,
        seed = 1,
        n_draws = NULL
      )
    }
  )

  estimate <- plot$data$estimate[
    plot$data$previous_state == "1" & plot$data$state == "2"
  ]

  expect_equal(estimate, 2 / 3)
  expect_length(calls, 1)
  expect_false(calls[[1]]$include_re)
  expect_equal(calls[[1]]$id_var, "id")
  expect_equal(calls[[1]]$draw_indices, 1:3)
  expect_null(calls[[1]]$gamma_draws)
})

test_that("plot_transitions passes n_draws to blrm diagnostics", {
  model <- with_fit_settings(
    structure(
      list(
        y_levels = 1:2,
        draws = matrix(0, nrow = 3, ncol = 1)
      ),
      class = "blrm",
      markov_id_var = "id"
    ),
    y_levels = 1:2
  )
  newdata <- data.frame(
    time = 0,
    yprev = factor(1, levels = 1:2)
  )
  selected <- NULL
  calls <- list()

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    select_posterior_draws = function(model, n_draws = 100L, seed = NULL) {
      selected <<- list(n_draws = n_draws, seed = seed)
      seq_len(n_draws)
    },
    predict_blrm_response_markov = function(
      object,
      newdata,
      include_re,
      id_var,
      draw_indices,
      gamma_draws
    ) {
      calls[[length(calls) + 1L]] <<- draw_indices
      out <- array(
        0,
        dim = c(length(draw_indices), nrow(newdata), 2L),
        dimnames = list(draw_indices, rownames(newdata), c("1", "2"))
      )
      out[,, 1] <- 1
      out
    },
    {
      plot <- plot_transitions(
        model,
        newdata = newdata,
        times = 1,
        y_levels = 1:2,
        seed = 123,
        n_draws = 1
      )
    }
  )

  expect_s3_class(plot, "ggplot")
  expect_equal(selected$n_draws, 1)
  expect_equal(selected$seed, 123)
  expect_equal(calls, list(1L))
})

test_that("plot_correlation creates ordinal correlation heatmaps", {
  data <- data.frame(
    id = rep(1:4, each = 3),
    time = rep(1:3, times = 4),
    y = c(1, 1, 1, 1, 2, 2, 2, 3, 3, 2, 3, 3)
  )

  plot <- plot_correlation(data, facet_var = NULL)

  expect_s3_class(plot, "ggplot")
  expect_s3_class(plot$layers[[1]]$geom, "GeomTile")
  expect_equal(nrow(plot$data), 3L)
  expect_equal(levels(plot$data$time_1), c("1", "2", "3"))
  expect_equal(plot$scales$get_scales("fill")$limits, c(0, 1))
  explicit <- plot_correlation(data, fill_limits = c(-1, 1))
  expect_equal(explicit$scales$get_scales("fill")$limits, c(-1, 1))
})

test_that("correlation color limits handle zero and missing correlations", {
  skip_on_cran()
  data <- data.frame(time_1 = 1:2, time_2 = 2:3, correlation = c(0, NA_real_))
  plot <- plot_correlation_heatmap(data, FALSE, 2, NULL)
  expect_equal(plot$scales$get_scales("fill")$limits, c(0, 1))

  data$correlation <- NA_real_
  plot <- plot_correlation_heatmap(data, FALSE, 2, NULL)
  expect_equal(plot$scales$get_scales("fill")$limits, c(-1, 1))
  expect_equal(ggplot2::ggplot_build(plot)$data[[1]]$fill, rep("grey90", 2))
})

test_that("plot_variogram plots correlations by time difference", {
  data <- data.frame(
    id = rep(1:4, each = 3),
    time = rep(1:3, times = 4),
    y = c(1, 1, 1, 1, 2, 2, 2, 3, 3, 2, 3, 3)
  )

  plot <- plot_variogram(data, smooth = FALSE)

  expect_s3_class(plot, "ggplot")
  expect_s3_class(plot$layers[[1]]$geom, "GeomPoint")
  expect_equal(plot$labels$x, "Absolute Time Difference")
  expect_s3_class(plot$coordinates, "CoordCartesian")
  expect_equal(plot$coordinates$limits$y, c(0, 1))
})

test_that("correlation diagnostics preserve negative correlations", {
  skip_on_cran()
  data <- data.frame(
    id = rep(1:4, each = 2),
    time = rep(1:2, times = 4),
    y = c(1, 2, 2, 1, 1, 2, 2, 1)
  )

  correlation <- plot_correlation(data, show_values = FALSE)
  correlation_build <- ggplot2::ggplot_build(correlation)

  expect_equal(as.numeric(correlation$data$correlation), -1)
  expect_equal(correlation$scales$get_scales("fill")$limits, c(-1, 1))
  expect_equal(sum(correlation_build$data[[1]]$fill == "grey90"), 0L)

  variogram <- plot_variogram(data, smooth = FALSE)
  variogram_build <- ggplot2::ggplot_build(variogram)

  expect_equal(as.numeric(variogram$data$correlation), -1)
  expect_equal(variogram$coordinates$limits$y, c(-1, 1))
  expect_equal(variogram_build$data[[1]]$y, -1)
})

test_that("plot_correlation uses first-order model-implied moments", {
  model <- with_fit_settings(
    structure(list(), class = "vglm", markov_id_var = "id"),
    y_levels = 1:2
  )
  newdata <- data.frame(
    time = 0,
    yprev = factor(c(1, 2), levels = 1:2)
  )

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    predict_vglm_response_markov = function(object, newdata) {
      yprev <- as.character(newdata$yprev)
      p2 <- ifelse(
        newdata$time == 1,
        ifelse(yprev == "2", 1, 0),
        ifelse(yprev == "1", 0.5, 1)
      )
      cbind("1" = 1 - p2, "2" = p2)
    },
    {
      plot <- plot_correlation(
        model,
        newdata = newdata,
        times = 1:2,
        y_levels = 1:2,
        show_values = FALSE
      )
      variogram <- plot_variogram(
        model,
        newdata = newdata,
        times = 1:2,
        y_levels = 1:2,
        smooth = FALSE
      )
    }
  )

  expected <- 1 / sqrt(3)
  expect_equal(as.numeric(plot$data$correlation), expected, tolerance = 1e-6)
  expect_equal(
    as.numeric(variogram$data$correlation),
    expected,
    tolerance = 1e-6
  )
})

test_that("plot_correlation summarizes blrm correlations by draw", {
  model <- with_fit_settings(
    structure(
      list(
        y_levels = 1:2,
        draws = matrix(0, nrow = 2, ncol = 1)
      ),
      class = "blrm",
      markov_id_var = "id"
    ),
    y_levels = 1:2
  )
  newdata <- data.frame(
    time = 0,
    yprev = factor(1, levels = 1:2)
  )
  calls <- list()

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    predict_blrm_response_markov = function(
      object,
      newdata,
      include_re,
      id_var,
      draw_indices,
      gamma_draws
    ) {
      calls[[length(calls) + 1L]] <<- draw_indices
      out <- array(
        NA_real_,
        dim = c(length(draw_indices), nrow(newdata), 2L),
        dimnames = list(draw_indices, rownames(newdata), c("1", "2"))
      )
      yprev <- as.character(newdata$yprev)
      for (i in seq_along(draw_indices)) {
        draw <- draw_indices[i]
        if (all(newdata$time == 1)) {
          p2 <- rep(0.5, nrow(newdata))
        } else if (draw == 1L) {
          p2 <- yprev == "2"
        } else {
          p2 <- yprev == "1"
        }
        out[i, , 1] <- 1 - p2
        out[i, , 2] <- p2
      }
      out
    },
    {
      plot <- plot_correlation(
        model,
        newdata = newdata,
        times = 1:2,
        y_levels = 1:2,
        seed = 1,
        n_draws = NULL,
        show_values = FALSE
      )
    }
  )

  expect_equal(as.numeric(plot$data$correlation), 0, tolerance = 1e-6)
  expect_equal(calls, list(1:2, 1:2))
})

test_that("plot_correlation and plot_variogram pass n_draws to blrm diagnostics", {
  model <- with_fit_settings(
    structure(
      list(
        y_levels = 1:2,
        draws = matrix(0, nrow = 4, ncol = 1)
      ),
      class = "blrm",
      markov_id_var = "id"
    ),
    y_levels = 1:2
  )
  newdata <- data.frame(
    time = 0,
    yprev = factor(1, levels = 1:2)
  )
  selected <- list()
  calls <- list()

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    select_posterior_draws = function(model, n_draws = 100L, seed = NULL) {
      selected[[length(selected) + 1L]] <<- list(n_draws = n_draws, seed = seed)
      seq_len(n_draws)
    },
    predict_blrm_response_markov = function(
      object,
      newdata,
      include_re,
      id_var,
      draw_indices,
      gamma_draws
    ) {
      calls[[length(calls) + 1L]] <<- draw_indices
      out <- array(
        NA_real_,
        dim = c(length(draw_indices), nrow(newdata), 2L),
        dimnames = list(draw_indices, rownames(newdata), c("1", "2"))
      )
      p2 <- ifelse(newdata$time == 1, 0.5, as.character(newdata$yprev) == "2")
      for (i in seq_along(draw_indices)) {
        out[i, , 1] <- 1 - p2
        out[i, , 2] <- p2
      }
      out
    },
    {
      correlation <- plot_correlation(
        model,
        newdata = newdata,
        times = 1:2,
        y_levels = 1:2,
        seed = 321,
        n_draws = 1,
        show_values = FALSE
      )
      variogram <- plot_variogram(
        model,
        newdata = newdata,
        times = 1:2,
        y_levels = 1:2,
        seed = 654,
        n_draws = 1,
        smooth = FALSE
      )
    }
  )

  expect_s3_class(correlation, "ggplot")
  expect_s3_class(variogram, "ggplot")
  expect_equal(
    selected,
    list(
      list(n_draws = 1, seed = 321),
      list(n_draws = 1, seed = 654)
    )
  )
  expect_true(all(vapply(calls, identical, logical(1), 1L)))
})

test_that("plot_lp_difference plots profile-based contrasts by previous state", {
  model <- with_fit_settings(
    structure(list(), class = "vglm", markov_id_var = "id"),
    y_levels = 1:2,
    fit_data = data.frame(yprev = factor(1:2, levels = 1:2))
  )
  profile <- data.frame(
    tx = 0,
    age = 59,
    yprev = factor(1, levels = 1:2)
  )

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    markov_linear_predictor_matrix = function(model, newdata) {
      cbind(
        eta1 = as.numeric(newdata$tx) + as.numeric(as.character(newdata$yprev)),
        eta2 = 2 * as.numeric(newdata$tx)
      )
    },
    {
      plot <- plot_lp_difference(
        model,
        newdata = profile,
        variables = list(tx = c(0, 1)),
        times = 1:2,
        previous_states = 1:2
      )
    }
  )

  eta1 <- plot$data$estimate[plot$data$threshold == "eta1"]
  eta2 <- plot$data$estimate[plot$data$threshold == "eta2"]

  expect_s3_class(plot, "ggplot")
  expect_equal(unique(eta1), 1)
  expect_equal(unique(eta2), 2)
})

test_that("plot_lp_difference supports blrm posterior median linear predictors", {
  model <- with_fit_settings(
    structure(
      list(ylevels = 1:3),
      class = "blrm",
      markov_id_var = "id"
    ),
    fit_data = data.frame(yprev = factor(1:2, levels = 1:3))
  )
  profile <- data.frame(
    tx = 0,
    yprev = factor(1, levels = 1:3)
  )
  calls <- list()

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    plot_blrm_predict = function(model, newdata, type, ...) {
      args <- list(...)
      calls[[length(calls) + 1L]] <<- c(list(type = type), args)
      10 * args$kint + as.numeric(newdata$tx)
    },
    {
      plot <- plot_lp_difference(
        model,
        newdata = profile,
        variables = list(tx = c(0, 1)),
        times = 1:2,
        previous_states = 1:2
      )
    }
  )

  eta1 <- plot$data$estimate[plot$data$threshold == "eta1"]
  eta2 <- plot$data$estimate[plot$data$threshold == "eta2"]

  expect_equal(vapply(calls, `[[`, integer(1), "kint"), 1:2)
  expect_equal(vapply(calls, `[[`, character(1), "type"), c("lp", "lp"))
  expect_equal(
    vapply(calls, `[[`, character(1), "posterior.summary"),
    c("median", "median")
  )
  expect_identical(vapply(calls, `[[`, logical(1), "cint"), c(FALSE, FALSE))
  expect_equal(unique(eta1), 1)
  expect_equal(unique(eta2), 1)
})

# Issue #22: with one row of `newdata`, `vapply()` returns a vector rather
# than a 1 x thresholds matrix, and `as.matrix()` turned it into a column.
test_that("blrm linear predictor matrix keeps one row for one-row newdata", {
  model <- structure(list(ylevels = 1:3), class = "blrm")
  newdata <- data.frame(
    tx = 1,
    yprev = factor(1, levels = 1:3),
    row.names = "patient"
  )

  eta <- with_mocked_bindings(
    plot_blrm_predict = function(model, newdata, type, ...) {
      10 * list(...)$kint + as.numeric(newdata$tx)
    },
    markov_linear_predictor_matrix(model, newdata)
  )

  expect_equal(
    eta,
    matrix(
      c(11, 21),
      nrow = 1,
      dimnames = list("patient", c("eta1", "eta2"))
    )
  )
})


test_that("correlation methods match R with ties and pairwise missing values", {
  skip_on_cran()
  mat <- cbind(c(1, 1, 2, 3, 3, NA), c(1, 2, 2, 2, 3, 1), c(3, 2, 1, 1, NA, 2))
  data <- data.frame(id = rep(1:6, 3), time = rep(1:3, each = 6), y = c(mat))
  for (method in c("spearman", "pearson")) {
    expected <- cor(mat, method = method, use = "pairwise.complete.obs")
    heatmap <- plot_correlation(data, method = method)
    variogram <- plot_variogram(data, method = method, smooth = FALSE)
    expect_equal(heatmap$data$correlation, expected[upper.tri(expected)])
    expect_equal(variogram$data$correlation, heatmap$data$correlation)
  }
  expect_equal(
    plot_correlation(data)$data,
    plot_correlation(data, method = "spearman")$data
  )
})

test_that("model correlations match exact trajectories for both Markov orders", {
  skip_on_cran()
  for (second_order in c(FALSE, TRUE)) {
    # The fit records the order and the absorbing state 3.
    model <- with_fit_settings(
      structure(list(), class = "vglm", markov_id_var = "id"),
      y_levels = 1:3,
      p2_var = if (second_order) "ypprev",
      absorb = 3
    )
    probabilities <- function(time, previous, second_previous) {
      if (time == 1) {
        return(c(0.2, 0.3, 0.5))
      }
      if (previous == 3) {
        return(c(0, 0, 1))
      }
      if (second_order && second_previous == 2) {
        return(c(0.5, 0.1, 0.4))
      }
      if (previous == 1) c(0.6, 0.3, 0.1) else c(0.1, 0.6, 0.3)
    }
    paths <- expand.grid(t1 = 1:3, t2 = 1:3, t3 = 1:3)
    weights <- apply(paths, 1, function(y) {
      probabilities(1, 1, 1)[y[1]] *
        probabilities(2, y[1], 1)[y[2]] *
        probabilities(3, y[2], y[1])[y[3]]
    })
    mat <- as.matrix(paths[rep(seq_len(nrow(paths)), round(1000 * weights)), ])
    newdata <- data.frame(
      time = 0,
      yprev = factor(1, levels = 1:3),
      ypprev = factor(1, levels = 1:3)
    )
    with_mocked_bindings(
      validate_markov_model = function(object) NULL,
      predict_vglm_response_markov = function(object, newdata) {
        out <- t(vapply(
          seq_len(nrow(newdata)),
          function(i) {
            probabilities(
              newdata$time[i],
              as.integer(newdata$yprev[i]),
              as.integer(newdata$ypprev[i])
            )
          },
          numeric(3)
        ))
        colnames(out) <- as.character(1:3)
        out
      },
      {
        for (method in c("spearman", "pearson")) {
          args <- list(
            x = model,
            newdata = newdata,
            times = 1:3,
            method = method
          )
          expected <- cor(mat, method = method)
          plot <- do.call(plot_correlation, args)
          expect_equal(
            plot$data$correlation,
            expected[upper.tri(expected)],
            tolerance = 1e-10
          )
          expect_equal(
            do.call(plot_variogram, args)$data$correlation,
            plot$data$correlation
          )
          args$method <- NULL
          expect_equal(
            do.call(plot_correlation, args)$data$correlation,
            cor(mat, method = "spearman")[upper.tri(expected)],
            tolerance = 1e-10
          )
        }
      }
    )
  }
})

test_that("plot_lp_difference() on a real fit leaves out the absorbing state, for vglm as for orm", {
  # The absorbing state never appears as a previous state in the fitted data,
  # so the default previous states leave it out whether or not the fit
  # records it as absorbing.
  for (engine in c("orm", "vglm")) {
    cell <- grid_cell(engine)
    fit <- grid_fit(cell)
    unrecorded <- markov_set_settings(
      fit,
      markov_settings_update(markov_model_settings(fit), absorb = NULL)
    )
    args <- list(
      newdata = grid_profiles(cell)[1, , drop = FALSE],
      variables = list(tx = c(0, 1)),
      times = 1:4
    )
    recorded <- do.call(plot_lp_difference, c(list(fit), args))
    without <- do.call(plot_lp_difference, c(list(unrecorded), args))
    expect_equal(without$data, recorded$data, label = engine)
    expect_false(
      as.character(grid_n_states) %in% as.character(recorded$data$previous_state),
      label = engine
    )
  }
})

test_that("plot_variogram shows correlations below zero", {
  negative <- data.frame(
    id = rep(1:4, each = 2),
    time = rep(1:2, times = 4),
    y = c(1, 2, 2, 1, 1, 2, 2, 1)
  )
  positive <- data.frame(
    id = rep(1:4, each = 3),
    time = rep(1:3, times = 4),
    y = c(1, 1, 1, 1, 2, 2, 2, 3, 3, 2, 3, 3)
  )

  variogram <- plot_variogram(negative, smooth = FALSE)
  panel <- ggplot2::ggplot_build(variogram)$layout$panel_params[[1]]
  expect_equal(as.numeric(variogram$data$correlation), -1)
  expect_equal(variogram$coordinates$limits$y, c(-1, 1))
  expect_lte(panel$y.range[1], -1)

  # Without a negative correlation the panel still starts at 0.
  expect_gt(min(plot_variogram(positive, smooth = FALSE)$data$correlation), 0)
  expect_equal(
    plot_variogram(positive, smooth = FALSE)$coordinates$limits$y,
    c(0, 1)
  )
})

test_that("observed correlations keep integer state scores when a state is missing", {
  # Patient 4 has no state at visit 2. Scoring states as text puts "10" second,
  # so state 10 used to get score 2 as soon as any state was missing.
  data <- data.frame(
    id = rep(1:4, each = 2),
    time = rep(1:2, times = 4),
    y = c(1, 2, 3, 10, 5, 9, 2, NA)
  )
  expect_identical(plot_state_scores(c(1:10, NA)), c(1:10, NA))

  # Pearson correlation of the states themselves for the three patients seen
  # at both visits.
  expected <- stats::cor(c(1, 3, 5), c(2, 10, 9))
  plot <- plot_correlation(data, method = "pearson", show_values = FALSE)
  expect_equal(plot$data$correlation, expected)
  variogram <- plot_variogram(data, method = "pearson", smooth = FALSE)
  expect_equal(variogram$data$correlation, expected)

  expected <- stats::cor(c(1, 3, 5), c(2, 10, 9), method = "spearman")
  plot <- plot_correlation(data, show_values = FALSE)
  expect_equal(plot$data$correlation, expected)
})

test_that("a missing facet_var value forms its own stratum in diagnostic plots", {
  skip_on_cran() # Slow; the other #52 tests run on CRAN.
  model <- with_fit_settings(
    structure(list(), class = "vglm", markov_id_var = "id"),
    y_levels = 1:2
  )
  newdata <- data.frame(
    id = 1:5,
    time = 0,
    yprev = factor(c(1, 2, 1, 2, 2), levels = 1:2),
    site = c("a", "a", "b", NA, "b")
  )
  # The chance of state 2 depends on the previous state and the visit, so the
  # correlations between visits are defined and differ between strata.
  predict_mock <- function(object, newdata) {
    yprev <- as.character(newdata$yprev)
    p2 <- ifelse(yprev == "1", 0.2, 0.7) + 0.05 * newdata$time
    cbind("1" = 1 - p2, "2" = p2)
  }
  draw <- function(fun, data, ...) {
    with_mocked_bindings(
      validate_markov_model = function(object) NULL,
      predict_vglm_response_markov = predict_mock,
      fun(model, newdata = data, times = 1:3, y_levels = 1:2, ...)
    )$data
  }
  # Results for one stratum, computed from that stratum's rows alone.
  alone <- function(fun, rows, ...) {
    data <- newdata[rows, , drop = FALSE]
    data$site <- NULL
    draw(fun, data, facet_var = NULL, ...)
  }
  strata <- list(a = newdata$site %in% "a", b = newdata$site %in% "b",
    missing = is.na(newdata$site))

  plots <- list(
    transitions = list(fun = plot_transitions, value = "estimate",
      args = list(show_values = FALSE)),
    spearman = list(fun = plot_correlation, value = "correlation",
      args = list(show_values = FALSE)),
    pearson = list(fun = plot_correlation, value = "correlation",
      args = list(show_values = FALSE, method = "pearson")),
    variogram = list(fun = plot_variogram, value = "correlation",
      args = list(smooth = FALSE))
  )
  for (name in names(plots)) {
    p <- plots[[name]]
    faceted <- do.call(draw, c(list(p$fun, newdata, facet_var = "site"), p$args))
    for (stratum in names(strata)) {
      in_stratum <- if (stratum == "missing") {
        is.na(faceted$site)
      } else {
        faceted$site %in% stratum
      }
      expected <- do.call(alone, c(list(p$fun, strata[[stratum]]), p$args))
      expect_false(anyNA(expected[[p$value]]), info = paste(name, stratum))
      expect_equal(
        faceted[[p$value]][in_stratum],
        expected[[p$value]],
        info = paste(name, stratum)
      )
    }
  }
})

test_that("observed correlations accept a missing facet_var value", {
  data <- data.frame(
    id = rep(1:6, each = 3),
    time = rep(1:3, times = 6),
    y = c(1, 1, 2, 1, 2, 2, 2, 2, 3, 1, 3, 3, 2, 3, 3, 3, 2, 1),
    site = rep(c("a", "a", "b", "b", "a", NA), each = 3)
  )
  # stats::cor() warns that the standard deviation is zero for the
  # one-patient stratum of the missing value and for visits where every
  # patient of a stratum is in the same state.
  plot <- suppressWarnings(
    plot_correlation(data, facet_var = "site", show_values = FALSE)
  )
  for (stratum in c("a", "b")) {
    expected <- suppressWarnings(plot_correlation(
      data[data$site %in% stratum, c("id", "time", "y")],
      show_values = FALSE
    ))$data$correlation
    expect_equal(
      plot$data$correlation[plot$data$site %in% stratum],
      expected,
      info = stratum
    )
  }
  # A single patient has no variation between patients, so every correlation
  # in the stratum of the missing value is undefined.
  expect_true(all(is.na(plot$data$correlation[is.na(plot$data$site)])))
})
