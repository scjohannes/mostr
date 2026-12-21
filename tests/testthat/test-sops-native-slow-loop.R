# Are the fast paths right? These tests compare public results with the readable
# loops in helper-slow-loop.R, which use only the fitting package's predict(), so
# a bug anywhere between the fit and the output has nothing to hide behind. That
# includes how prediction rows are built, which comparisons on prebuilt designs
# cannot see.
#
# The file name keeps these tests in the native-safety CI jobs.

test_that("sops() matches the readable loop on every model set-up", {
  # On CRAN, check the four set-ups whose fits the consistency checks already
  # cache, so that one comparison with the readable loop runs there cheaply.
  cells <- if (grid_on_cran()) grid_consistency_cells() else grid_core_cells()
  for (cell in cells) {
    fit <- grid_fit(cell)
    profiles <- grid_profiles(cell)
    result <- do.call(
      sops,
      c(list(fit, newdata = profiles, ci = FALSE), grid_public_args(cell))
    )
    reference <- grid_slow_sops(cell, fit, profiles, grid_n_states)

    expect_identical(nrow(result), nrow(profiles) * 4L * grid_n_states)
    expect_lt(
      grid_largest_gap(result, reference, result$rowid, grid_times(cell)),
      1e-9,
      label = grid_label(cell)
    )
  }
})

test_that("sops() matches the loop with several absorbing states, inner ones included", {
  skip_on_cran()
  for (cell in lapply(grid_core_cells(), grid_inner_absorbing)) {
    fit <- grid_fit(cell)
    profiles <- grid_profiles(cell)
    result <- do.call(
      sops,
      c(list(fit, newdata = profiles, ci = FALSE), grid_public_args(cell))
    )
    reference <- grid_slow_sops(cell, fit, profiles, cell$absorb)

    expect_lt(
      grid_largest_gap(result, reference, result$rowid, grid_times(cell)),
      1e-9,
      label = grid_label(cell)
    )
  }
})

test_that("sops() matches the loop for gaps, log time, numeric states and weights", {
  skip_on_cran()
  cells <- list(
    grid_cell("orm", visit = "gap"),
    grid_cell("vglm", visit = "gap"),
    grid_cell("orm", time = "log"),
    grid_cell("vglm", time = "log"),
    grid_cell("orm", previous = "numeric"),
    grid_cell("vglm", previous = "numeric"),
    grid_cell("orm", weighted = TRUE),
    grid_cell("vglm", weighted = TRUE)
  )
  for (cell in cells) {
    fit <- grid_fit(cell)
    profiles <- grid_profiles(cell)
    result <- suppressWarnings(do.call(
      sops,
      c(list(fit, newdata = profiles, ci = FALSE), grid_public_args(cell))
    ))
    reference <- grid_slow_sops(cell, fit, profiles, grid_n_states)

    expect_lt(
      grid_largest_gap(result, reference, result$rowid, grid_times(cell)),
      1e-9,
      label = grid_label(cell)
    )
  }
})

test_that("avg_sops() matches averaging the loop, within groups and under each treatment", {
  skip_on_cran()
  for (cell in grid_core_cells(times = c("linear", "factor"))) {
    fit <- grid_fit(cell)
    times <- grid_times(cell)
    profiles <- grid_profiles(cell)
    # Unequal groups: a wrong weighting would not cancel.
    profiles$marker <- c(1L, 1L, 0L)

    for (tx in c(0, 1)) {
      treated <- profiles
      treated$tx <- tx
      reference <- grid_slow_sops(cell, fit, treated, grid_n_states)
      average <- list(Reduce(`+`, reference) / length(reference))
      groups <- list(
        Reduce(`+`, reference[profiles$marker == 0L]) /
          sum(profiles$marker == 0L),
        Reduce(`+`, reference[profiles$marker == 1L]) /
          sum(profiles$marker == 1L)
      )

      overall <- do.call(
        avg_sops,
        c(
          list(fit, newdata = profiles, variables = list(tx = tx), ci = FALSE),
          grid_public_args(cell)
        )
      )
      expect_lt(
        grid_largest_gap(overall, average, rep(1L, nrow(overall)), times),
        1e-9,
        label = grid_label(cell)
      )

      grouped <- do.call(
        avg_sops,
        c(
          list(fit, newdata = treated, by = "marker", ci = FALSE),
          grid_public_args(cell)
        )
      )
      expect_lt(
        grid_largest_gap(grouped, groups, grouped$marker + 1L, times),
        1e-9,
        label = paste(grid_label(cell), "by group")
      )
    }
  }
})

test_that("sops() on the stored patients matches the loop on their baseline rows", {
  skip_on_cran()
  for (cell in grid_core_cells(times = c("linear", "factor"))) {
    fit <- grid_fit(cell)
    times <- grid_times(cell)
    result <- do.call(sops, c(list(fit, ci = FALSE), grid_public_args(cell)))

    data <- grid_cell_data(cell)
    baseline <- data[as.character(data$time) == "1", , drop = FALSE]
    checked <- baseline[1:3, , drop = FALSE]
    reference <- grid_slow_sops(cell, fit, checked, grid_n_states)
    keep <- result[result$id %in% checked$id, , drop = FALSE]

    expect_identical(nrow(keep), 3L * 4L * grid_n_states)
    expect_lt(
      grid_largest_gap(keep, reference, match(keep$id, checked$id), times),
      1e-9,
      label = grid_label(cell)
    )
  }
})

test_that("second-order recursion on a first-order fit reproduces first-order SOPs", {
  skip_on_cran()
  # A first-order model ignores the older state, so the same model fitted
  # with `p2_var`, which makes the predictions use second-order recursion,
  # must give the same SOPs.
  cells <- Filter(function(cell) cell$order == 1L, grid_core_cells())
  for (cell in cells) {
    fit <- grid_fit(cell)
    second_fit <- grid_fit_to(cell, grid_cell_data(cell), p2_var = "ypprev")
    profiles <- grid_profiles(cell)
    args <- grid_public_args(cell)
    first <- do.call(sops, c(list(fit, newdata = profiles, ci = FALSE), args))
    second <- do.call(sops, c(list(second_fit, newdata = profiles, ci = FALSE), args))
    expect_identical(markov_model_settings(second_fit)$order, 2L)

    expect_lt(
      max(abs(first$estimate - second$estimate)),
      1e-9,
      label = grid_label(cell)
    )
  }
})

test_that("analytical derivatives match numerical differences of public results", {
  skip_on_cran()
  # Analytical inference supports first-order, full proportional-odds fits.
  cells <- Filter(
    function(cell) cell$order == 1L && cell$odds == "full",
    grid_core_cells()
  )
  # The age column is large, which inflates the error of a central difference,
  # so this tolerance is looser than the loop's. Planted derivative bugs move
  # these numbers by 0.1 or more.
  tolerance <- 1e-5

  for (cell in cells) {
    fit <- grid_fit(cell)
    profiles <- grid_profiles(cell)
    args <- grid_public_args(cell)

    per_profile <- function(model) {
      do.call(sops, c(list(model, newdata = profiles, ci = FALSE), args))$estimate
    }
    point <- do.call(sops, c(list(fit, newdata = profiles, ci = FALSE), args))
    inferred <- inferences(point, method = "delta", vcov = "conditional")
    analytical <- get_jacobian(inferred)
    numerical <- numeric_jacobian(fit, per_profile)
    expect_lt(
      max(abs(analytical - numerical[, colnames(analytical), drop = FALSE])),
      tolerance,
      label = paste(grid_label(cell), "sops")
    )

    averaged <- function(model) {
      do.call(
        avg_sops,
        c(list(model, newdata = profiles, variables = list(tx = c(0, 1)), ci = FALSE), args)
      )$estimate
    }
    point <- do.call(
      avg_sops,
      c(list(fit, newdata = profiles, variables = list(tx = c(0, 1)), ci = FALSE), args)
    )
    inferred <- inferences(point, method = "delta", vcov = "conditional")
    analytical <- get_jacobian(inferred)
    numerical <- numeric_jacobian(fit, averaged)
    expect_lt(
      max(abs(analytical - numerical[, colnames(analytical), drop = FALSE])),
      tolerance,
      label = paste(grid_label(cell), "avg_sops")
    )
  }
})

test_that("Track 1 compiled plan, chunked C++ streaming, and pure-R engine agree to 1e-12", {
  skip_on_cran()
  forbid_cpp <- function(...) {
    stop("Unexpected C++ kernel call under options(mostr.use_r_engine = TRUE).")
  }
  cells <- c(
    grid_core_cells(times = c("linear", "factor")),
    list(
      grid_inner_absorbing(grid_cell("orm")),
      grid_inner_absorbing(grid_cell("vglm", order = 2L, odds = "partial"))
    )
  )

  for (cell in cells) {
    fit <- grid_fit(cell)
    profiles <- grid_profiles(cell)
    profiles$marker <- rep_len(c(1L, 0L, 1L), nrow(profiles))
    args <- grid_public_args(cell)
    label <- grid_label(cell)

    expect_no_message(
      fast_sops <- suppressWarnings(do.call(
        sops,
        c(list(fit, newdata = profiles, ci = FALSE), args)
      ))
    )
    # Tight execution-plan budget streams via chunked C++ Track 1 with zero R
    # fallback message.
    expect_no_message(
      streamed_sops <- withr::with_options(
        list(mostr.execution_plan_max_bytes = 1),
        suppressWarnings(do.call(
          sops,
          c(list(fit, newdata = profiles, ci = FALSE), args)
        ))
      )
    )
    expect_equal(
      streamed_sops,
      fast_sops,
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(label, "sops streamed vs compiled")
    )

    # Explicit pure-R opt-in calls zero C++ kernels and matches to 1e-12.
    pure_sops <- withr::with_options(
      list(mostr.use_r_engine = TRUE),
      with_mocked_bindings(
        cpp_markov_update_logits = forbid_cpp,
        cpp_markov_update_po = forbid_cpp,
        cpp_markov_update_draws = forbid_cpp,
        cpp_markov_update_second_order = forbid_cpp,
        cpp_markov_update_second_order_po = forbid_cpp,
        cpp_markov_update_second_order_draws = forbid_cpp,
        cpp_blrm_probabilities = forbid_cpp,
        cpp_logits_to_probs_draws = forbid_cpp,
        cpp_reduce_sops_draws = forbid_cpp,
        expect_no_message(suppressWarnings(do.call(
          sops,
          c(list(fit, newdata = profiles, ci = FALSE), args)
        )))
      )
    )
    expect_equal(
      pure_sops,
      fast_sops,
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(label, "sops pure-R vs compiled")
    )

    avg_args <- c(
      list(
        fit,
        newdata = profiles,
        variables = list(tx = c(0, 1)),
        by = "marker",
        ci = FALSE
      ),
      args
    )
    expect_no_message(
      fast_avg <- suppressWarnings(do.call(avg_sops, avg_args))
    )
    expect_no_message(
      streamed_avg <- withr::with_options(
        list(mostr.execution_plan_max_bytes = 1),
        suppressWarnings(do.call(avg_sops, avg_args))
      )
    )
    expect_equal(
      streamed_avg,
      fast_avg,
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(label, "avg_sops streamed vs compiled")
    )

    pure_avg <- withr::with_options(
      list(mostr.use_r_engine = TRUE),
      with_mocked_bindings(
        cpp_markov_update_logits = forbid_cpp,
        cpp_markov_update_po = forbid_cpp,
        cpp_markov_update_draws = forbid_cpp,
        cpp_markov_update_second_order = forbid_cpp,
        cpp_markov_update_second_order_po = forbid_cpp,
        cpp_markov_update_second_order_draws = forbid_cpp,
        cpp_blrm_probabilities = forbid_cpp,
        cpp_logits_to_probs_draws = forbid_cpp,
        cpp_reduce_sops_draws = forbid_cpp,
        expect_no_message(suppressWarnings(do.call(avg_sops, avg_args)))
      )
    )
    expect_equal(
      pure_avg,
      fast_avg,
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(label, "avg_sops pure-R vs compiled")
    )
  }
})

test_that("Track 2 unified multi-draw C++ matches pure-R across MVN and borm to 1e-12", {
  skip_on_cran()
  forbid_cpp <- function(...) {
    stop("Unexpected C++ kernel call under options(mostr.use_r_engine = TRUE).")
  }

  # Frequentist MVN across orm/vglm, 1st/2nd order, PO/PPO, and all 3 MVN callers.
  mvn_cells <- list(
    grid_cell("orm", order = 1L),
    grid_cell("orm", order = 2L),
    grid_cell("vglm", order = 1L, odds = "full"),
    grid_cell("vglm", order = 1L, odds = "partial"),
    grid_cell("vglm", order = 2L, odds = "full"),
    grid_cell("vglm", order = 2L, odds = "partial")
  )
  for (cell in mvn_cells) {
    fit <- grid_fit(cell)
    profiles <- grid_profiles(cell)
    profiles$marker <- rep_len(c(1L, 0L, 1L), nrow(profiles))
    args <- grid_public_args(cell)
    label <- grid_label(cell)

    # 1. Individual sops() MVN (chunked draws + streamed designs vs pure-R).
    ind <- suppressWarnings(do.call(
      sops,
      c(list(fit, newdata = profiles, ci = FALSE), args)
    ))
    ind_cpp <- inferences(ind, method = "mvn", n_draws = 5, seed = 41, return_draws = TRUE)
    ind_chunked <- withr::with_options(
      list(mostr.posterior_working_bytes = 1, mostr.execution_plan_max_bytes = 1),
      inferences(ind, method = "mvn", n_draws = 5, seed = 41, return_draws = TRUE)
    )
    ind_pure <- withr::with_options(
      list(mostr.use_r_engine = TRUE),
      with_mocked_bindings(
        cpp_markov_update_logits = forbid_cpp,
        cpp_markov_update_po = forbid_cpp,
        cpp_markov_update_draws = forbid_cpp,
        cpp_markov_update_second_order = forbid_cpp,
        cpp_markov_update_second_order_po = forbid_cpp,
        cpp_markov_update_second_order_draws = forbid_cpp,
        cpp_blrm_probabilities = forbid_cpp,
        cpp_logits_to_probs_draws = forbid_cpp,
        cpp_reduce_sops_draws = forbid_cpp,
        inferences(ind, method = "mvn", n_draws = 5, seed = 41, return_draws = TRUE)
      )
    )
    expect_equal(
      ind_chunked[, c("conf.low", "conf.high", "std.error")],
      ind_cpp[, c("conf.low", "conf.high", "std.error")],
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(label, "sops MVN chunked vs compiled")
    )
    expect_equal(
      ind_pure[, c("conf.low", "conf.high", "std.error")],
      ind_cpp[, c("conf.low", "conf.high", "std.error")],
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(label, "sops MVN pure-R vs compiled")
    )
    expect_equal(
      get_draws(ind_pure)$estimate,
      get_draws(ind_cpp)$estimate,
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(label, "sops MVN draws pure-R vs compiled")
    )

    # 2. Averaged avg_sops(..., by = "marker") MVN.
    avg <- suppressWarnings(do.call(
      avg_sops,
      c(list(fit, newdata = profiles, variables = list(tx = c(0, 1)), by = "marker", ci = FALSE), args)
    ))
    avg_cpp <- inferences(avg, method = "mvn", n_draws = 5, seed = 42, return_draws = TRUE)
    avg_pure <- withr::with_options(
      list(mostr.use_r_engine = TRUE),
      with_mocked_bindings(
        cpp_markov_update_logits = forbid_cpp,
        cpp_markov_update_po = forbid_cpp,
        cpp_markov_update_draws = forbid_cpp,
        cpp_markov_update_second_order = forbid_cpp,
        cpp_markov_update_second_order_po = forbid_cpp,
        cpp_markov_update_second_order_draws = forbid_cpp,
        cpp_blrm_probabilities = forbid_cpp,
        cpp_logits_to_probs_draws = forbid_cpp,
        cpp_reduce_sops_draws = forbid_cpp,
        inferences(avg, method = "mvn", n_draws = 5, seed = 42, return_draws = TRUE)
      )
    )
    expect_equal(
      avg_pure[, c("conf.low", "conf.high", "std.error")],
      avg_cpp[, c("conf.low", "conf.high", "std.error")],
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(label, "avg_sops MVN pure-R vs compiled")
    )
    expect_equal(
      get_draws(avg_pure)$estimate,
      get_draws(avg_cpp)$estimate,
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(label, "avg_sops MVN draws pure-R vs compiled")
    )

    # 3. Individual comparisons() MVN (comparison_simulation_draws).
    cmp <- suppressWarnings(do.call(
      comparisons,
      c(list(fit, newdata = profiles, variables = list(tx = c(0, 1)), state_sets = "1", ci = FALSE), args)
    ))
    cmp_cpp <- inferences(cmp, method = "mvn", n_draws = 5, seed = 43, return_draws = TRUE)
    cmp_pure <- withr::with_options(
      list(mostr.use_r_engine = TRUE),
      with_mocked_bindings(
        cpp_markov_update_logits = forbid_cpp,
        cpp_markov_update_po = forbid_cpp,
        cpp_markov_update_draws = forbid_cpp,
        cpp_markov_update_second_order = forbid_cpp,
        cpp_markov_update_second_order_po = forbid_cpp,
        cpp_markov_update_second_order_draws = forbid_cpp,
        cpp_blrm_probabilities = forbid_cpp,
        cpp_logits_to_probs_draws = forbid_cpp,
        cpp_reduce_sops_draws = forbid_cpp,
        inferences(cmp, method = "mvn", n_draws = 5, seed = 43, return_draws = TRUE)
      )
    )
    expect_equal(
      cmp_pure[, c("conf.low", "conf.high", "std.error")],
      cmp_cpp[, c("conf.low", "conf.high", "std.error")],
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(label, "comparisons MVN pure-R vs compiled")
    )

    # 4. avg_comparisons(estimand = "time_benefit") MVN.
    tb <- suppressWarnings(do.call(
      avg_comparisons,
      c(
        list(
          fit,
          newdata = profiles,
          variables = list(tx = c(0, 1)),
          estimand = "time_benefit",
          ci = FALSE
        ),
        args
      )
    ))
    tb_cpp <- inferences(tb, method = "mvn", n_draws = 5, seed = 44, return_draws = TRUE)
    tb_pure <- withr::with_options(
      list(mostr.use_r_engine = TRUE),
      with_mocked_bindings(
        cpp_markov_update_logits = forbid_cpp,
        cpp_markov_update_po = forbid_cpp,
        cpp_markov_update_draws = forbid_cpp,
        cpp_markov_update_second_order = forbid_cpp,
        cpp_markov_update_second_order_po = forbid_cpp,
        cpp_markov_update_second_order_draws = forbid_cpp,
        cpp_blrm_probabilities = forbid_cpp,
        cpp_logits_to_probs_draws = forbid_cpp,
        cpp_reduce_sops_draws = forbid_cpp,
        inferences(tb, method = "mvn", n_draws = 5, seed = 44, return_draws = TRUE)
      )
    )
    expect_equal(
      tb_pure[, c("conf.low", "conf.high", "std.error")],
      tb_cpp[, c("conf.low", "conf.high", "std.error")],
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(label, "time_benefit MVN pure-R vs compiled")
    )
  }

  # Bayesian borm Track 2 (1st & 2nd order, PO, 1-col yde, multi-col yde, chunked draws) vs pure-R.
  borm_draws <- rbind(
    c(1.2, 0.1, -1.3, 0.40, 0.08, -0.60, -0.25),
    c(0.9, -0.2, -1.1, 0.10, 0.03, -0.45, -0.35),
    c(1.5, 0.3, -1.6, 0.70, 0.12, -0.75, -0.15),
    c(1.1, 0.0, -1.2, 0.25, 0.05, -0.55, -0.20)
  )
  colnames(borm_draws) <- c(
    "y>=2", "y>=3", "y>=4", "tx", "time", "yprev", "ypprev"
  )
  borm_design <- fake_borm_design(
    c("tx", "time", "yprev", "ypprev"),
    yde_columns = "time"
  )
  borm_profiles <- data.frame(
    id = c("a", "b"),
    time = 1,
    tx = c(0, 1),
    yprev = factor(c(1, 2), levels = 1:4),
    ypprev = factor(c(2, 1), levels = 1:4)
  )
  local_mocked_bindings(borm_design_matrix = borm_design)
  withr::local_options(mostr.borm_chunk_size = 2L, mostr.borm_avg_chunk_size = 2L)

  borm_cases <- list(
    list(label = "borm 1st PO", yde = "none", second_order = FALSE),
    list(label = "borm 1st 1-col yde", yde = "single", second_order = FALSE),
    list(label = "borm 1st multi-col yde", yde = "multi", second_order = FALSE),
    list(label = "borm 2nd PO", yde = "none", second_order = TRUE),
    list(label = "borm 2nd 1-col yde", yde = "single", second_order = TRUE),
    list(label = "borm 2nd multi-col yde", yde = "multi", second_order = TRUE)
  )
  for (case in borm_cases) {
    p2_var <- if (case$second_order) "ypprev"
    model <- if (case$yde == "single") {
      fake_borm(
        cbind(borm_draws, "time * yt1" = c(0.05, -0.10, 0.12, -0.04)),
        qyde = 1L,
        ytrans = function(y) as.numeric(y) - 1,
        p2_var = p2_var,
        absorb = 4L
      )
    } else if (case$yde == "multi") {
      fake_borm(
        cbind(
          borm_draws,
          "time * g1" = c(0.04, -0.06, 0.08, -0.02),
          "time * g2" = c(-0.01, 0.02, -0.02, 0.01)
        ),
        qyde = 1L,
        ytrans = function(y) {
          yn <- as.numeric(y) - 1
          cbind(yn, yn^2)
        },
        p2_var = p2_var,
        absorb = 4L
      )
    } else {
      fake_borm(borm_draws, p2_var = p2_var, absorb = 4L)
    }

    sops_cpp <- sops(model, newdata = borm_profiles, times = 1:4, n_draws = NULL, return_draws = TRUE)
    sops_pure <- withr::with_options(
      list(mostr.use_r_engine = TRUE),
      with_mocked_bindings(
        cpp_markov_update_draws = forbid_cpp,
        cpp_markov_update_second_order_draws = forbid_cpp,
        cpp_blrm_probabilities = forbid_cpp,
        cpp_logits_to_probs_draws = forbid_cpp,
        cpp_reduce_sops_draws = forbid_cpp,
        sops(model, newdata = borm_profiles, times = 1:4, n_draws = NULL, return_draws = TRUE)
      )
    )
    expect_equal(
      sops_pure[, c("estimate", "conf.low", "conf.high", "std.error")],
      sops_cpp[, c("estimate", "conf.low", "conf.high", "std.error")],
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(case$label, "sops")
    )
    expect_equal(
      get_draws(sops_pure)$estimate,
      get_draws(sops_cpp)$estimate,
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(case$label, "sops draws")
    )

    avg_cpp <- avg_sops(model, newdata = borm_profiles, variables = list(tx = c(0, 1)), times = 1:4, n_draws = NULL, return_draws = TRUE)
    avg_pure <- withr::with_options(
      list(mostr.use_r_engine = TRUE),
      with_mocked_bindings(
        cpp_markov_update_draws = forbid_cpp,
        cpp_markov_update_second_order_draws = forbid_cpp,
        cpp_blrm_probabilities = forbid_cpp,
        cpp_logits_to_probs_draws = forbid_cpp,
        cpp_reduce_sops_draws = forbid_cpp,
        avg_sops(model, newdata = borm_profiles, variables = list(tx = c(0, 1)), times = 1:4, n_draws = NULL, return_draws = TRUE)
      )
    )
    expect_equal(
      avg_pure[, c("estimate", "conf.low", "conf.high", "std.error")],
      avg_cpp[, c("estimate", "conf.low", "conf.high", "std.error")],
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(case$label, "avg_sops")
    )
    expect_equal(
      get_draws(avg_pure)$estimate,
      get_draws(avg_cpp)$estimate,
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(case$label, "avg_sops draws")
    )
  }
})
