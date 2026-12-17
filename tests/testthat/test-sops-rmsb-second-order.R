make_fake_borm <- function(
  draws = NULL,
  gamma_draws = NULL,
  qyde = 0L,
  ytrans = NULL,
  p2_var = NULL
) {
  if (is.null(draws)) {
    draws <- rbind(
      c(0.50, -0.50, 0.25),
      c(1.00, -1.00, -0.25),
      c(0.25, -0.75, 0.10)
    )
    colnames(draws) <- c("y>=2", "y>=3", "tx")
  }

  fake_borm(
    draws,
    qyde = qyde,
    ytrans = ytrans,
    gamma_draws = gamma_draws,
    p2_var = p2_var
  )
}

tx_borm_design <- fake_borm_design("tx", yde_columns = "tx")

test_that("Markov workflows reject raw borm and blrm fits", {
  model <- make_fake_borm()$fit

  expect_error(
    mostr:::validate_markov_model(model),
    "Refit this model with `mostm(engine = \"borm\")`",
    fixed = TRUE
  )

  raw_blrm <- structure(list(), class = c("blrm", "orm"))
  expect_error(
    mostr:::validate_markov_model(raw_blrm),
    "`rmsb::blrm()` has been replaced by `rmsb::borm()`",
    fixed = TRUE
  )
})

test_that("soprob_markov handles second-order recursion and absorbing states", {
  model <- with_fit_settings(
    structure(list(), class = "vglm"),
    p2_var = "ypprev",
    y_levels = 1:3,
    absorb = 3
  )

  transition <- function(h, j) {
    if (j == 3) {
      return(c(0, 0, 1))
    }
    if (h == 1 && j == 1) {
      return(c(0.2, 0.8, 0.0))
    }
    if (h == 1 && j == 2) {
      return(c(0.1, 0.6, 0.3))
    }
    if (h == 2 && j == 1) {
      return(c(0.5, 0.5, 0.0))
    }
    if (h == 2 && j == 2) {
      return(c(0.0, 0.7, 0.3))
    }
    c(0, 0, 1)
  }

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    predict_vglm_response_markov = function(object, newdata) {
      out <- matrix(NA_real_, nrow = nrow(newdata), ncol = 3)
      for (i in seq_len(nrow(newdata))) {
        h <- as.integer(as.character(newdata$ypprev[i]))
        j <- as.integer(as.character(newdata$yprev[i]))
        out[i, ] <- transition(h, j)
      }
      colnames(out) <- as.character(1:3)
      out
    },
    {
      data <- data.frame(
        id = 1,
        time = 1,
        ypprev = factor(1, levels = 1:3),
        yprev = factor(1, levels = 1:3)
      )

      withr::local_options(mostr.second_order_working_bytes = 1)
      out <- soprob_markov(
        model = model,
        newdata = data,
        times = 1:2
      )
      withr::local_options(
        mostr.second_order_working_bytes = 256 * 1024^2
      )
      out_large_chunk <- soprob_markov(
        model = model,
        newdata = data,
        times = 1:2
      )

      # A patient cannot start in an absorbing state.
      absorb_data <- data
      absorb_data$ypprev <- factor(3, levels = 1:3)
      absorb_data$yprev <- factor(3, levels = 1:3)
      expect_error(
        soprob_markov(
          model = model,
          newdata = absorb_data,
          times = 1:2
        ),
        "`yprev` is the absorbing state 3 for 1 of the 1 prediction rows",
        fixed = TRUE
      )
    }
  )

  expect_equal(out[1, 1, ], c("1" = 0.2, "2" = 0.8, "3" = 0), tolerance = 1e-12)
  expect_equal(
    out[1, 2, ],
    c("1" = 0.12, "2" = 0.64, "3" = 0.24),
    tolerance = 1e-12
  )
  expect_identical(out, out_large_chunk)
})

test_that("soprob_markov handles single first-order time points", {
  model <- with_fit_settings(
    structure(list(), class = "vglm"),
    y_levels = 1:3,
    absorb = 3
  )

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    predict_vglm_response_markov = function(object, newdata) {
      out <- matrix(
        c(0.2, 0.3, 0.5),
        nrow = nrow(newdata),
        ncol = 3,
        byrow = TRUE
      )
      colnames(out) <- as.character(1:3)
      out
    },
    {
      out <- soprob_markov(
        model = model,
        newdata = data.frame(
          id = 1,
          time = 1,
          yprev = factor(1, levels = 1:3)
        ),
        times = 1
      )
    }
  )

  expect_equal(dim(out), c(1L, 1L, 3L))
  expect_equal(
    out[1, 1, ],
    c("1" = 0.2, "2" = 0.3, "3" = 0.5),
    tolerance = 1e-12
  )
})

test_that("soprob_markov carries absorbing labels that are not column positions", {
  model <- with_fit_settings(
    structure(list(), class = "vglm"),
    y_levels = 0:2,
    absorb = 2
  )

  with_mocked_bindings(
    validate_markov_model = function(object) NULL,
    predict_vglm_response_markov = function(object, newdata) {
      out <- matrix(0, nrow = nrow(newdata), ncol = 3)
      colnames(out) <- c("0", "1", "2")

      if (nrow(newdata) == 1L) {
        out[1, ] <- c(0.1, 0.2, 0.7)
        return(out)
      }

      for (i in seq_len(nrow(newdata))) {
        out[i, ] <- switch(
          as.character(newdata$yprev[i]),
          "0" = c(1, 0, 0),
          "1" = c(0, 1, 0),
          "2" = c(0, 0, 1)
        )
      }
      out
    },
    {
      out <- soprob_markov(
        model = model,
        newdata = data.frame(
          id = 1,
          time = 1,
          yprev = factor(0, levels = 0:2)
        ),
        times = 1:2
      )
    }
  )

  expect_equal(
    out[1, 2, ],
    c("0" = 0.1, "1" = 0.2, "2" = 0.7),
    tolerance = 1e-12
  )
})

test_that("compiled second-order ORM plans match the reference recursion", {
  set.seed(119)
  data <- expand.grid(
    id = seq_len(20L),
    time = seq_len(6L),
    KEEP.OUT.ATTRS = FALSE
  )
  data <- data[order(data$id, data$time), , drop = FALSE]
  data$tx <- rep(rep(0:1, each = 10L), each = 6L)
  data$y <- factor(sample(1:3, nrow(data), replace = TRUE), levels = 1:3)
  data$yprev <- ave(as.integer(data$y), data$id, FUN = function(value) {
    c(value[1L], value[-length(value)])
  })
  data$ypprev <- ave(data$yprev, data$id, FUN = function(value) {
    c(value[1L], value[-length(value)])
  })
  data$yprev <- factor(data$yprev, levels = 1:3)
  data$ypprev <- factor(data$ypprev, levels = 1:3)
  model <- suppressWarnings(mostm(
    y ~ tx + time + yprev + ypprev,
    data = data[data$time > 2L, ],
    id_var = "id",
    first_followup_time = 3
  ))
  baseline <- data[data$time == 1L, ]
  withr::local_options(mostr.execution_plan_max_bytes = 1)
  condition <- tryCatch(
    mostr:::build_sop_plan(
      model,
      baseline,
      times = 1:6,
      settings = markov_settings(
        y_levels = 1:3,
        p2_var = "ypprev"
      )
    ),
    error = function(e) e
  )
  expect_s3_class(condition, "mostr_execution_plan_too_large")
  expect_gt(condition$required_bytes, condition$max_bytes)

  withr::local_options(
    mostr.execution_plan_max_bytes = 256 * 1024^2
  )
  plan <- mostr:::build_sop_plan(
    model,
    baseline,
    times = 1:6,
    settings = markov_settings(
      y_levels = 1:3,
      p2_var = "ypprev"
    )
  )
  actual <- mostr:::run_sop_plan(
    plan,
    mostr:::model_gamma_matrix(model)
  )
  expected <- mostr:::soprob_markov_pure_r(
    model,
    baseline,
    times = 1:6,
    settings = markov_settings(
      y_levels = 1:3,
      p2_var = "ypprev"
    )
  )

  expect_equal(plan$recursion_order, 2L)
  expect_lte(plan$design_bytes, plan$workspace_bytes)
  expect_equal(actual, expected, tolerance = 1e-11, ignore_attr = TRUE)
})

test_that("borm posterior draw sampling is random, capped, and reproducible", {
  draws <- matrix(0, nrow = 150, ncol = 3)
  colnames(draws) <- c("y>=2", "y>=3", "tx")
  model <- make_fake_borm(draws = draws)

  draw_ids_a <- mostr:::select_posterior_draws(
    model,
    n_draws = 100L,
    seed = 11
  )
  draw_ids_b <- mostr:::select_posterior_draws(
    model,
    n_draws = 100L,
    seed = 11
  )

  expect_length(draw_ids_a, 100)
  expect_identical(draw_ids_a, draw_ids_b)
  expect_false(identical(draw_ids_a, seq_len(100)))
  expect_identical(
    mostr:::select_posterior_draws(model, n_draws = NULL),
    seq_len(150)
  )
})


test_that("manual borm prediction supports PO, yde/ytrans, and random effects", {
  local_mocked_bindings(borm_design_matrix = tx_borm_design)

  gamma <- rbind(
    c(0.50, -0.50),
    c(1.00, -1.00),
    c(0.25, -0.25)
  )
  colnames(gamma) <- c("a", "b")
  model <- make_fake_borm(gamma_draws = gamma)
  newdata <- data.frame(
    id = c("a", "b"),
    tx = c(1, 0),
    yprev = factor(c(1, 1), levels = 1:3)
  )

  # Hand calculation: with linear predictors eta_k = alpha_k + tx * beta +
  # u_id + tau * tx * ytrans(k + 1) for the two cut-points, the state
  # probabilities are 1 - P(y >= 2), P(y >= 2) - P(y >= 3) and P(y >= 3).
  state_probabilities <- function(eta) {
    p <- stats::plogis(eta)
    c(1 - p[1], p[1] - p[2], p[2])
  }
  expected_array <- function(draw_indices, random_effects) {
    out <- array(0, dim = c(length(draw_indices), nrow(newdata), 3L))
    for (d in seq_along(draw_indices)) {
      draw <- model$fit$draws[draw_indices[d], ]
      for (i in seq_len(nrow(newdata))) {
        u <- if (random_effects) gamma[draw_indices[d], newdata$id[i]] else 0
        eta <- draw[c("y>=2", "y>=3")] + newdata$tx[i] * draw[["tx"]] + u
        out[d, i, ] <- state_probabilities(eta)
      }
    }
    out
  }

  no_re <- mostr:::predict_borm_response_markov(
    model,
    newdata,
    draw_indices = 1:2
  )
  with_re <- mostr:::predict_borm_response_markov(
    model,
    newdata,
    include_re = TRUE,
    draw_indices = 1:2
  )

  expected_p1 <- 1 - stats::plogis(0.50 + 0.25)
  expected_p2 <- stats::plogis(0.50 + 0.25) - stats::plogis(-0.50 + 0.25)
  expected_p3 <- stats::plogis(-0.50 + 0.25)

  expect_equal(dim(no_re), c(2L, 2L, 3L))
  expect_equal(
    unname(no_re[1, 1, ]),
    c(expected_p1, expected_p2, expected_p3),
    tolerance = 1e-12
  )
  expect_equal(unname(no_re), expected_array(1:2, FALSE), tolerance = 1e-12)
  expect_equal(unname(with_re), expected_array(1:2, TRUE), tolerance = 1e-12)

  # Y-dependent effects: ytrans(y) = y - 1 scales the tau effect by 1 at the
  # first cut-point and 2 at the second.
  yde_draws <- cbind(model$fit$draws, "tx * yt1" = c(0.10, -0.20, 0.15))
  yde_model <- make_fake_borm(
    draws = yde_draws,
    qyde = 1L,
    ytrans = function(y) as.numeric(y) - 1
  )
  yde_out <- mostr:::predict_borm_response_markov(
    yde_model,
    newdata[1, , drop = FALSE],
    draw_indices = 1
  )
  expect_equal(
    unname(yde_out[1, 1, ]),
    state_probabilities(c(0.50, -0.50) + 0.25 + 0.10 * c(1, 2)),
    tolerance = 1e-12
  )

  # Deparsed character vector ytrans (as stored by rmsb 2.0-0) matches function form.
  yde_model$fit$ytrans <- deparse(function(y) as.numeric(y) - 1)
  yde_deparsed <- mostr:::predict_borm_response_markov(
    yde_model,
    newdata[1, , drop = FALSE],
    draw_indices = 1
  )
  expect_equal(yde_deparsed, yde_out, tolerance = 1e-12)

  yde_model$fit$ytrans <- "not a valid function"
  expect_error(
    mostr:::predict_borm_response_markov(
      yde_model,
      newdata[1, , drop = FALSE],
      draw_indices = 1
    ),
    "usable `ytrans` function",
    fixed = TRUE
  )

  unknown <- newdata[1, , drop = FALSE]
  unknown$id <- "z"
  expect_error(
    mostr:::predict_borm_response_markov(
      model,
      unknown,
      include_re = TRUE,
      draw_indices = 1
    ),
    "not present",
    fixed = TRUE
  )
})

test_that("sops() summarizes borm posterior SOP draws and stores optional draws", {
  model <- make_fake_borm()
  newdata <- data.frame(
    id = "a",
    tx = 1,
    yprev = factor(1, levels = 1:3),
    time = 1
  )

  with_mocked_bindings(
    borm_design_matrix = tx_borm_design,
    {
      result <- sops(
        model,
        newdata = newdata,
        times = 1:2,
        n_draws = 2,
        seed = 4,
        posterior_summary = "mean",
        return_draws = TRUE
      )
      inferred <- inferences(result, method = "bootstrap", n_draws = 2)
    }
  )

  expect_s3_class(result, "markov_sops")
  expect_contains(
    names(result),
    c("estimate", "conf.low", "conf.high", "std.error")
  )
  expect_equal(attr(result, "n_draws"), 2L)
  expect_length(attr(result, "draw_ids"), 2)
  expect_s3_class(attr(result, "draws"), "data.frame")
  expect_identical(inferred, result)

  draws <- get_draws(result)
  expect_contains(names(draws), c("draw_id", "draw"))

  first_cell <- attr(result, "draws")
  first_cell <- first_cell[first_cell$time == 1 & first_cell$state == 1, ]
  expect_equal(
    result$estimate[result$time == 1 & result$state == 1],
    mean(first_cell$estimate)
  )
  expect_s3_class(plot_sops(result, geom = "line"), "ggplot")
})

test_that("avg_sops() streams and summarizes borm posterior draws", {
  gamma <- rbind(
    c(0.50, -0.50),
    c(1.00, -1.00),
    c(0.25, -0.25)
  )
  colnames(gamma) <- c("a", "b")
  model <- make_fake_borm(gamma_draws = gamma)
  model$fit$clusterInfo <- list(name = "subject", cluster = c("a", "b"))
  # As for `mostm(..., id_var = "subject")` with `cluster(subject)`
  model <- with_fit_settings(model, id_var = "subject")
  newdata <- data.frame(
    subject = c("a", "b"),
    tx = c(0, 1),
    yprev = factor(c(1, 2), levels = 1:3),
    time = 1
  )

  gamma_calls <- 0L
  with_mocked_bindings(
    borm_design_matrix = tx_borm_design,
    get_borm_gamma_draws = function(model, draw_indices) {
      gamma_calls <<- gamma_calls + 1L
      raw <- if (inherits(model, "mostm")) model$fit else model
      raw$gamma_draws[draw_indices, , drop = FALSE]
    },
    {
      withr::local_options(list(mostr.borm_avg_chunk_size = 1L))
      result <- avg_sops(
        model,
        newdata = newdata,
        variables = list(tx = c(0, 1)),
        times = 1:2,
        include_re = TRUE,
        n_draws = 3,
        seed = 12,
        posterior_summary = "median",
        return_draws = TRUE
      )
    }
  )

  expect_s3_class(result, "markov_avg_sops")
  expect_contains(
    names(result),
    c("estimate", "conf.low", "conf.high", "std.error")
  )
  expect_equal(attr(result, "n_draws"), 3L)
  expect_equal(gamma_calls, 1L)
  expect_s3_class(attr(result, "draws"), "data.frame")
  expect_contains(names(get_draws(result)), c("draw_id", "draw"))
  draw_sums <- stats::aggregate(
    estimate ~ draw_id + tx + time,
    attr(result, "draws"),
    sum
  )
  expect_equal(draw_sums$estimate, rep(1, nrow(draw_sums)), tolerance = 1e-12)
  expect_s3_class(plot_sops(result, geom = "line", facet_var = "tx"), "ggplot")
})

test_that("observed borm averages reduce individual posterior draws", {
  model <- make_fake_borm()
  newdata <- data.frame(
    id = c("a", "b"),
    tx = c(0, 1),
    yprev = factor(c(1, 2), levels = 1:3),
    time = 1
  )
  local_mocked_bindings(borm_design_matrix = tx_borm_design)
  individual <- sops(
    model,
    newdata = newdata,
    times = 1:2,
    n_draws = NULL,
    return_draws = TRUE
  )
  for (by in list(TRUE, "tx")) {
    result <- avg_sops(
      model,
      newdata = newdata,
      by = by,
      times = 1:2,
      n_draws = NULL,
      posterior_summary = "median",
      return_draws = TRUE
    )
    keys <- c("draw_id", "time", "state", if (is.character(by)) by)
    draws <- attr(individual, "draws")
    manual <- stats::aggregate(draws$estimate, draws[keys], mean)
    names(manual)[names(manual) == "x"] <- "manual"
    compared <- merge(attr(result, "draws"), manual, by = keys)
    expect_equal(compared$estimate, compared$manual, tolerance = 1e-12)
    cells <- setdiff(keys, "draw_id")
    medians <- stats::aggregate(manual$manual, manual[cells], stats::median)
    names(medians)[names(medians) == "x"] <- "manual"
    compared <- merge(result, medians, by = cells)
    expect_equal(compared$estimate, compared$manual, tolerance = 1e-12)
    expect_null(attr(result, "avg_args")$variables)
  }
})

test_that("second-order borm posterior results are invariant to outer draw chunks", {
  model <- make_fake_borm(p2_var = "ypprev")
  newdata <- data.frame(
    id = "a",
    tx = 1,
    yprev = factor(1, levels = 1:3),
    ypprev = factor(1, levels = 1:3),
    time = 1
  )

  run_chunked <- function(chunk_size) {
    withr::with_options(
      list(
        mostr.borm_chunk_size = chunk_size,
        mostr.second_order_working_bytes = 144
      ),
      sops(
        model,
        newdata = newdata,
        times = 1:3,
        n_draws = 3,
        return_draws = TRUE
      )
    )
  }

  with_mocked_bindings(
    borm_design_matrix = tx_borm_design,
    {
      one <- run_chunked(1L)
      two <- run_chunked(2L)
      all <- run_chunked(10L)
    }
  )

  expect_equal(one, two)
  expect_equal(one, all)
  expect_equal(attr(one, "draws"), attr(two, "draws"))
  expect_equal(attr(one, "draws"), attr(all, "draws"))
})

test_that("grouped borm summaries refuse a missing grouping value", {
  # A profile with a missing `by` value would be left out of every group, so
  # the posterior averages refuse it like the frequentist ones.
  model <- make_fake_borm()
  newdata <- data.frame(
    id = c("a", "b", "c"),
    tx = c(0, 1, 0),
    grp = c("a", NA, "b"),
    yprev = factor(c(1, 2, 1), levels = 1:3),
    time = 1
  )
  complete <- newdata[!is.na(newdata$grp), , drop = FALSE]

  with_mocked_bindings(
    borm_design_matrix = tx_borm_design,
    {
      expect_error(
        sops(model, newdata = newdata, times = 1:2, by = "grp", n_draws = 3),
        "`grp`, which is missing for 1 of the 3 profiles",
        fixed = TRUE
      )
      expect_error(
        avg_sops(
          model,
          newdata = newdata,
          variables = list(tx = c(0, 1)),
          times = 1:2,
          by = "grp",
          n_draws = 3
        ),
        "`grp`, which is missing for 1 of the 3 profiles",
        fixed = TRUE
      )
      avg_complete <- avg_sops(
        model,
        newdata = complete,
        variables = list(tx = c(0, 1)),
        times = 1:2,
        by = "grp",
        n_draws = 3,
        return_draws = TRUE
      )
    }
  )

  expect_setequal(unique(avg_complete$grp), c("a", "b"))
})

test_that("grouped borm summaries reject entirely incomplete grouping rows", {
  skip_on_cran()
  model <- make_fake_borm()
  newdata <- data.frame(
    id = c("a", "b"),
    tx = c(0, 1),
    grp = c(NA_character_, NA_character_),
    yprev = factor(c(1, 2), levels = 1:3),
    time = 1
  )

  with_mocked_bindings(
    borm_design_matrix = tx_borm_design,
    {
      expect_snapshot(
        sops(
          model,
          newdata = newdata,
          times = 1:2,
          by = "grp",
          n_draws = 2
        ),
        error = TRUE
      )
      expect_snapshot(
        avg_sops(
          model,
          newdata = newdata,
          variables = list(tx = c(0, 1)),
          times = 1:2,
          by = "grp",
          n_draws = 2
        ),
        error = TRUE
      )
    }
  )
})
