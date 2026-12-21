# In a partial proportional-odds model the cut-points can cross for some
# patients, so the model implies a negative probability for a state. SOPs are
# then not defined, and every route stops with an error instead of clipping the
# negative probability to zero and rescaling the rest.

# A partial proportional-odds vglm fit with a non-proportional effect of a
# continuous `score`. At score = -20 the fitted cut-points cross (state 2 gets
# a predicted probability of about -0.06); at score = 0 they don't. Made once
# per test run.
make_crossed_threshold_case <- function() {
  case <- make_comparisons_case()
  grid_fixture("crossed threshold case", function() {
    build_crossed_threshold_case(case)
  })
}

build_crossed_threshold_case <- function(case) {
  data <- case$data
  withr::local_seed(1)
  data$score <- stats::rnorm(nrow(data))
  model <- mostm(
    ordered(y) ~ time + tx + score + yprev,
    family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ score),
    data = data,
    first_followup_time = 1,
    id_var = "id",
    absorb = 3,
    engine = "vglm"
  )
  profiles <- data[data$time == 1, , drop = FALSE][1:3, , drop = FALSE]
  profiles$score <- c(0, 1, -20)
  list(model = model, data = data, profiles = profiles)
}

expect_crossed_threshold_error <- function(expr, info) {
  err <- tryCatch(expr, error = function(e) e)
  expect_s3_class(err, "error")
  if (!inherits(err, "error")) {
    return(invisible())
  }
  expect_match(conditionMessage(err), "cross", info = info)
  expect_match(conditionMessage(err), "negative", info = info)
}

test_that("the fixture's thresholds really cross at score = -20", {
  skip_on_cran() # The pass depends on the seed.
  case <- make_crossed_threshold_case()
  fit <- case$model$fit
  probabilities <- VGAM::predict(fit, newdata = case$profiles, type = "response")
  expect_true(all(probabilities[1:2, ] >= 0))
  expect_lt(min(probabilities[3, ]), 0)
})

test_that("SOP calls stop when the fitted thresholds cross", {
  skip_on_cran() # The pass depends on the seed.
  case <- make_crossed_threshold_case()
  base <- list(case$model, newdata = case$profiles, times = 1:3)
  compare <- c(base, list(variables = list(tx = c(0, 1)), state_sets = "1"))
  calls <- list(
    sops = function() do.call(sops, base),
    avg_sops = function() do.call(avg_sops, base),
    state_time = function() do.call(state_time, c(base, list(state_sets = "1"))),
    comparisons = function() do.call(comparisons, compare),
    avg_comparisons = function() do.call(avg_comparisons, compare)
  )
  for (name in names(calls)) {
    expect_crossed_threshold_error(calls[[name]](), name)
  }
})

test_that("the error says how many profiles cross, and when", {
  skip_on_cran() # The pass depends on the seed.
  case <- make_crossed_threshold_case()
  err <- tryCatch(
    sops(case$model, newdata = case$profiles, times = 1:3),
    error = function(e) e
  )
  expect_s3_class(err, "mostr_crossed_thresholds")
  expect_match(conditionMessage(err), "for 1 of the 3 profiles at time 1")
  expect_match(conditionMessage(err), "outside the range of the data")

  # Comparisons predict each profile once per compared value.
  expect_error(
    comparisons(
      case$model,
      newdata = case$profiles,
      times = 1:3,
      variables = list(tx = c(0, 1)),
      state_sets = "1"
    ),
    "for 2 of the 6 profiles at time 1",
    class = "mostr_crossed_thresholds"
  )
})

test_that("sops() agrees with the readable loop on both sides of the crossing", {
  skip_on_cran() # The pass depends on the seed.
  case <- make_crossed_threshold_case()
  predict_transition <- slow_predictor(case$model)
  loop <- function(i) {
    slow_first_order_sops(
      predict_transition,
      case$profiles[i, , drop = FALSE],
      times = 1:3,
      states = 1:3,
      absorb = 3
    )
  }

  out <- sops(
    case$model,
    newdata = case$profiles[1:2, , drop = FALSE],
    times = 1:3,
    ci = FALSE
  )
  for (i in 1:2) {
    rows <- out[out$rowid == i, , drop = FALSE]
    expected <- loop(i)[cbind(rows$time, as.integer(as.character(rows$state)))]
    expect_equal(rows$estimate, expected, tolerance = 1e-8)
  }
  expect_error(loop(3L), "cut-points cross")
})

test_that("the pure-R engine, which predicts with VGAM, also stops", {
  skip_on_cran() # The pass depends on the seed.
  case <- make_crossed_threshold_case()
  expect_error(
    soprob_markov_pure_r(
      case$model,
      newdata = case$profiles,
      times = 1:3,
      settings = markov_settings(y_levels = 1:3, absorb = 3)
    ),
    "cross for 1 of the 3 profiles at time 1",
    class = "mostr_crossed_thresholds"
  )
})

test_that("rounding negatives are set to zero instead of stopping", {
  # Nearly equal cut-points: the middle probability is about -2e-13.
  eta <- matrix(c(0.3, 0.3 + 1e-12), nrow = 1L)
  raw <- c(1 - stats::plogis(eta[1L]), -diff(stats::plogis(eta[1L, ])))
  expect_lt(raw[2L], 0)
  probabilities <- lp_to_probs(eta, 2L)
  expect_true(all(probabilities >= 0))
  expect_equal(sum(probabilities), 1)
  expect_no_error(check_crossed_thresholds(probabilities, 1L, 1))
  expect_no_error(
    check_crossed_thresholds(matrix(c(0.5, -1e-11, 0.5), nrow = 1L), 1L, 1)
  )
  expect_error(
    check_crossed_thresholds(matrix(c(0.5, -1e-9, 0.5), nrow = 1L), 1L, 1),
    class = "mostr_crossed_thresholds"
  )
})

# At score = -6 the estimated cut-points don't cross, but they do for some
# coefficient draws around the estimate and for some bootstrap refits.
# MVN drops crossed draws with a classed warning (aborting only if < 2 valid
# draws remain); bootstrap refits still stop with an error.
test_that("MVN drops crossed draws with a warning while bootstrap stops", {
  skip_on_cran() # The pass depends on the seed.
  case <- make_crossed_threshold_case()
  profiles <- case$profiles[1:2, , drop = FALSE]
  profiles$score[2L] <- -6

  mvn_cases <- list(
    list(
      label = "sops(), simulation draws",
      result = sops(case$model, newdata = profiles, times = 1:3, ci = FALSE),
      n_draws = 32L,
      seed = 1L
    ),
    list(
      label = "avg_comparisons(), simulation draws",
      result = avg_comparisons(
        case$model,
        newdata = profiles,
        times = 1:3,
        variables = list(tx = c(0, 1)),
        state_sets = "1",
        ci = FALSE
      ),
      n_draws = 32L,
      seed = 2L
    )
  )
  for (row in mvn_cases) {
    res <- NULL
    expect_warning(
      res <- inferences(
        row$result,
        method = "mvn",
        n_draws = row$n_draws,
        seed = row$seed
      ),
      "of 32 simulation draws .*had crossed thresholds.*dropped from the interval",
      class = "mostr_warning_crossed_threshold_draws",
      info = row$label
    )
    expect_gt(attr(res, "n_crossed_draws"), 0L)
    expect_identical(
      attr(res, "n_successful") + attr(res, "n_crossed_draws"),
      row$n_draws
    )
    expect_true(all(is.finite(res$conf.low) & is.finite(res$conf.high)))
  }

  # Bootstrap refits still abort when cut-points cross.
  avg_pt <- avg_sops(case$model, newdata = profiles, times = 1:3, ci = FALSE)
  withr::with_seed(3L, {
    expect_error(
      inferences(avg_pt, method = "bootstrap", n_draws = 10),
      "cross in [0-9]+ of the 10 bootstrap samples",
      class = "mostr_crossed_thresholds"
    )
  })
})

# A hand-made borm fit with a Y-dependent effect of time,
# P(Y >= k) = plogis(alpha_k + x * beta + time * tau * (k - 1)), as in
# test-sops-native-borm-slow-loop.R. With tau = 0.5 the first two cut-points
# cross once time * tau > 1.1, that is from time 3 on.
crossed_fake_borm <- function() {
  draws <- rbind(
    c(1.2, 0.1, -1.3, 0.40, 0.08, -0.60, 0.05),
    c(1.2, 0.1, -1.3, 0.10, 0.03, -0.45, 0.50),
    c(1.2, 0.1, -1.3, 0.70, 0.12, -0.75, 0.50),
    c(1.2, 0.1, -1.3, 0.25, 0.05, -0.55, 0.02)
  )
  colnames(draws) <- c("y>=2", "y>=3", "y>=4", "tx", "time", "yprev", "time * yt1")
  fake_borm(
    draws,
    qyde = 1L,
    ytrans = function(y) as.numeric(y) - 1,
    absorb = 4L
  )
}

crossed_fake_design <- fake_borm_design(c("tx", "time", "yprev"), yde_columns = "time")

test_that("borm yde fits stop where cut-points cross", {
  local_mocked_bindings(borm_design_matrix = crossed_fake_design)
  model <- crossed_fake_borm()
  profiles <- data.frame(
    id = c("a", "b"),
    time = 1,
    tx = c(0, 1),
    yprev = factor(c(1, 2), levels = 1:4)
  )

  before <- sops(model, newdata = profiles, times = 1:2, n_draws = NULL)
  expect_true(all(before$estimate >= 0))

  expect_error(
    sops(model, newdata = profiles, times = 1:3, n_draws = NULL),
    "cross for 2 of the 2 profiles at time 3 in 2 of the 4 posterior draws",
    class = "mostr_crossed_thresholds"
  )
})

# Posterior draws are predicted in chunks, and the error stops at the first
# chunk that crosses, so it reports the call's number of draws and the count
# found so far as a lower bound. Draws 2 and 3 cross; chunks of 2 draws stop
# in the first chunk, which holds only draw 2.
test_that("crossed cut-points in chunked posterior draws report the call's draws", {
  local_mocked_bindings(borm_design_matrix = crossed_fake_design)
  model <- crossed_fake_borm()
  profiles <- data.frame(
    id = c("a", "b"),
    time = 1,
    tx = c(0, 1),
    yprev = factor(c(1, 2), levels = 1:4)
  )
  withr::local_options(mostr.borm_chunk_size = 2L, mostr.borm_avg_chunk_size = 2L)
  calls <- list(
    sops = function() sops(model, newdata = profiles, times = 1:3, n_draws = NULL),
    avg_sops = function() {
      avg_sops(model, newdata = profiles, times = 1:3, n_draws = NULL)
    }
  )
  for (name in names(calls)) {
    error <- expect_error(
      calls[[name]](),
      "at time 3 in at least 1 of the 4 posterior draws",
      fixed = TRUE,
      class = "mostr_crossed_thresholds",
      info = name
    )
    expect_identical(error$n_draws, 4L, info = name)
    expect_identical(error$draws, 1L, info = name)
    expect_true(error$draws_lower_bound, info = name)
  }
})

# The second-order R recursion predicts all draws at once but the pairs of
# previous states in chunks, so its count is a lower bound when there is more
# than one pair chunk.
test_that("crossed cut-points in chunked second-order histories are a lower bound", {
  design <- fake_borm_design(c("tx", "time", "yprev", "ypprev"), yde_columns = "time")
  local_mocked_bindings(borm_design_matrix = design)
  draws <- cbind(crossed_fake_borm()$fit$draws, ypprev = -0.2)
  draws <- draws[, c("y>=2", "y>=3", "y>=4", "tx", "time", "yprev", "ypprev", "time * yt1")]
  model <- fake_borm(
    draws,
    qyde = 1L,
    ytrans = function(y) as.numeric(y) - 1,
    p2_var = "ypprev",
    absorb = 4L
  )
  profiles <- data.frame(
    id = c("a", "b"),
    time = 1,
    tx = c(0, 1),
    yprev = factor(c(1, 2), levels = 1:4),
    ypprev = factor(c(1, 1), levels = 1:4)
  )
  withr::local_options(mostr.second_order_working_bytes = 1)
  error <- expect_error(
    sops(model, newdata = profiles, times = 1:3, n_draws = NULL),
    "at time 3 in at least 2 of the 4 posterior draws",
    fixed = TRUE,
    class = "mostr_crossed_thresholds"
  )
  expect_identical(error$n_draws, 4L)
  expect_true(error$draws_lower_bound)
})

# The diagnostic plots trace posterior draws in chunks too.
test_that("crossed cut-points in a chunked diagnostic trace report the call's draws", {
  local_mocked_bindings(borm_design_matrix = crossed_fake_design)
  model <- crossed_fake_borm()
  profiles <- data.frame(
    id = c("a", "b"),
    time = 1,
    tx = c(0, 1),
    yprev = factor(c(1, 2), levels = 1:4)
  )
  withr::local_options(mostr.borm_avg_chunk_size = 2L)
  error <- expect_error(
    plot_transitions(model, newdata = profiles, times = 1:3, n_draws = NULL),
    "at time 3 in at least 1 of the 4 posterior draws",
    fixed = TRUE,
    class = "mostr_crossed_thresholds"
  )
  expect_identical(error$n_draws, 4L)
  expect_true(error$draws_lower_bound)
})

test_that("chunked crossed-draw accumulator tracks posterior and simulation draws", {
  ok_chunk <- array(c(0.2, 0.3, 0.4, 0.5, 0.4, 0.2), dim = c(2L, 1L, 3L))
  # A tiny rounding negative within tolerance must not be flagged.
  rounding_chunk <- array(c(0.5, -1e-11, 0.5), dim = c(1L, 1L, 3L))

  # No crossings -> silent no-op for both units.
  for (unit in c("simulation draws", "posterior draws")) {
    acc <- mostr:::new_crossed_draw_accumulator(
      n_draws = 3L,
      n_profiles = 1L,
      unit = unit
    )
    acc <- mostr:::accumulate_crossed_draw_indices(
      acc,
      ok_chunk,
      draw_indices = 1:2,
      time = 1,
      visit_index = 1L
    )
    acc <- mostr:::accumulate_crossed_draw_indices(
      acc,
      rounding_chunk,
      draw_indices = 3L,
      time = 2,
      visit_index = 2L
    )
    expect_no_error(mostr:::abort_if_crossed_draws(acc))
  }

  # Build two draw chunks across 5 total draws and 2 profiles (4 stacked rows
  # = 2 profiles x 2 previous states).
  # Chunk 1 covers draws 1..2: draw 2 crosses at time 2 for profile 1 (-0.05),
  # and crosses again at time 3 for both profiles (-0.12). Its first crossing
  # must stay at time 2 for 1 profile.
  chunk1_t2 <- array(0.25, dim = c(2L, 4L, 4L))
  chunk1_t2[2L, 3L, 2L] <- -0.05 # row 3 -> profile (3-1) %% 2 + 1 = 1
  chunk1_t3 <- array(0.25, dim = c(2L, 4L, 4L))
  chunk1_t3[2L, 1L, 2L] <- -0.12
  chunk1_t3[2L, 2L, 2L] <- -0.09

  # Chunk 2 covers draws 3..5: draw 4 crosses at time 1 for profile 2 (-0.08),
  # and draw 5 crosses at time 2 for profile 2 (-0.04) across two partial row
  # slices at the same visit.
  chunk2_t1 <- array(0.25, dim = c(3L, 2L, 4L))
  chunk2_t1[2L, 2L, 3L] <- -0.08 # draw 4, profile 2
  chunk2_t2_part1 <- array(0.25, dim = c(3L, 2L, 4L))
  chunk2_t2_part1[3L, 2L, 2L] <- -0.04 # draw 5, profile 2
  chunk2_t2_part2 <- array(0.25, dim = c(3L, 2L, 4L))
  chunk2_t2_part2[3L, 1L, 2L] <- -0.07 # draw 5, profile 1 (same visit)

  # --- Simulation draws (MVN), including parallel chunk merge ---
  sim_acc1 <- mostr:::new_crossed_draw_accumulator(
    n_draws = 5L,
    n_profiles = 2L,
    unit = "simulation draws"
  )
  sim_acc1 <- mostr:::accumulate_crossed_draw_indices(
    sim_acc1,
    chunk1_t2,
    draw_indices = 1:2,
    time = 2,
    visit_index = 2L
  )
  sim_acc1 <- mostr:::accumulate_crossed_draw_indices(
    sim_acc1,
    chunk1_t3,
    draw_indices = 1:2,
    time = 3,
    visit_index = 3L
  )

  sim_acc2 <- mostr:::new_crossed_draw_accumulator(
    n_draws = 5L,
    n_profiles = 2L,
    unit = "simulation draws"
  )
  sim_acc2 <- mostr:::accumulate_crossed_draw_indices(
    sim_acc2,
    chunk2_t1,
    draw_indices = 3:5,
    time = 1,
    visit_index = 1L
  )
  sim_acc2 <- mostr:::accumulate_crossed_draw_indices(
    sim_acc2,
    chunk2_t2_part1,
    draw_indices = 3:5,
    time = 2,
    rows = 1:2,
    visit_index = 2L
  )
  sim_acc2 <- mostr:::accumulate_crossed_draw_indices(
    sim_acc2,
    chunk2_t2_part2,
    draw_indices = 3:5,
    time = 2,
    rows = 3:4,
    visit_index = 2L
  )

  merged_sim <- mostr:::merge_crossed_draw_accumulators(
    list(sim_acc1, sim_acc2)
  )
  # Draw 5 crossed for both profiles across the two slices at time 2.
  expect_identical(merged_sim$first_by_draw[["5"]]$profiles, 2L)
  expect_identical(merged_sim$first_by_draw[["5"]]$minimum_probability, -0.07)

  sim_err <- expect_error(
    mostr:::abort_if_crossed_draws(merged_sim),
    "cross in 3 of the 5 simulation draws",
    fixed = TRUE,
    class = "mostr_crossed_thresholds"
  )
  expect_match(
    conditionMessage(sim_err),
    "In the first such draw (number 2), the cut-points cross for 1 of the 2 profiles at time 2.",
    fixed = TRUE
  )
  expect_identical(sim_err$draws, 3L)
  expect_identical(sim_err$n_draws, 5L)
  expect_identical(sim_err$first$profiles, 1L)
  expect_identical(sim_err$first$n_profiles, 2L)
  expect_identical(sim_err$first$time, 2)
  expect_identical(sim_err$first$minimum_probability, -0.05)

  # --- Posterior draws (borm): complete vs early-stop partial ---
  post_acc <- mostr:::new_crossed_draw_accumulator(
    n_draws = 4L,
    n_profiles = 2L,
    unit = "posterior draws"
  )
  post_c1 <- array(0.25, dim = c(2L, 2L, 4L))
  post_c1[2L, 1L, 2L] <- -0.06 # draw 2, profile 1 at time 3
  post_c2 <- array(0.25, dim = c(2L, 2L, 4L))
  post_c2[1L, 2L, 2L] <- -0.11 # draw 3, profile 2 at time 3

  post_acc <- mostr:::accumulate_crossed_draw_indices(
    post_acc,
    post_c1,
    draw_indices = 1:2,
    time = 3,
    visit_index = 3L
  )
  partial_err <- expect_error(
    mostr:::abort_if_crossed_draws(post_acc, partial = TRUE),
    "cross for 1 of the 2 profiles at time 3 in at least 1 of the 4 posterior draws",
    fixed = TRUE,
    class = "mostr_crossed_thresholds"
  )
  expect_identical(partial_err$draws, 1L)
  expect_identical(partial_err$n_draws, 4L)
  expect_true(partial_err$draws_lower_bound)

  post_acc <- mostr:::accumulate_crossed_draw_indices(
    post_acc,
    post_c2,
    draw_indices = 3:4,
    time = 3,
    visit_index = 3L
  )
  full_err <- expect_error(
    mostr:::abort_if_crossed_draws(post_acc),
    "cross for 2 of the 2 profiles at time 3 in 2 of the 4 posterior draws",
    fixed = TRUE,
    class = "mostr_crossed_thresholds"
  )
  expect_identical(full_err$draws, 2L)
  expect_identical(full_err$n_draws, 4L)
  expect_false(full_err$draws_lower_bound)
  expect_identical(full_err$minimum_probability, -0.11)
})

test_that("soprob_markov_pure_r() matches soprob_markov() with zero C++ calls", {
  skip_on_cran() # Fits multiple cached grid cells; parity is deterministic.
  forbid_cpp <- function(...) {
    stop("Unexpected C++ kernel call inside soprob_markov_pure_r().")
  }

  # Frequentist cells: orm (1st & 2nd order) and vglm (1st & 2nd order, PO & PPO).
  cells <- list(
    grid_cell("orm", order = 1L),
    grid_cell("orm", order = 2L),
    grid_cell("vglm", order = 1L, odds = "full"),
    grid_cell("vglm", order = 1L, odds = "partial"),
    grid_cell("vglm", order = 2L, odds = "full"),
    grid_cell("vglm", order = 2L, odds = "partial")
  )
  for (cell in cells) {
    fit <- grid_fit(cell)
    profiles <- grid_profiles(cell)[1:3, , drop = FALSE]
    settings <- mostr:::resolve_markov_settings(fit)
    expected <- soprob_markov(fit, newdata = profiles, times = 1:4)

    pure_out <- with_mocked_bindings(
      cpp_markov_update_logits = forbid_cpp,
      cpp_markov_update_po = forbid_cpp,
      cpp_markov_update_draws = forbid_cpp,
      cpp_markov_update_second_order = forbid_cpp,
      cpp_markov_update_second_order_po = forbid_cpp,
      cpp_blrm_probabilities = forbid_cpp,
      mostr:::soprob_markov_pure_r(
        fit,
        newdata = profiles,
        times = 1:4,
        settings = settings
      )
    )
    expect_equal(
      pure_out,
      expected,
      tolerance = MOSTR_TOL_INTERNAL,
      info = grid_label(cell)
    )

    # Also check single-profile edge case (n_pat = 1) for dimension safety.
    one_profile <- profiles[1L, , drop = FALSE]
    expected_one <- soprob_markov(fit, newdata = one_profile, times = 1:4)
    pure_one <- with_mocked_bindings(
      cpp_markov_update_logits = forbid_cpp,
      cpp_markov_update_po = forbid_cpp,
      cpp_markov_update_draws = forbid_cpp,
      cpp_markov_update_second_order = forbid_cpp,
      cpp_markov_update_second_order_po = forbid_cpp,
      cpp_blrm_probabilities = forbid_cpp,
      mostr:::soprob_markov_pure_r(
        fit,
        newdata = one_profile,
        times = 1:4,
        settings = settings
      )
    )
    expect_equal(
      pure_one,
      expected_one,
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(grid_label(cell), "n=1")
    )
  }

  # Mock borm cells: 1st-order PO/yde and 2nd-order PO/yde (plus single draw).
  borm_draws <- rbind(
    c(1.2, 0.1, -1.3, 0.40, 0.08, -0.60, -0.25),
    c(0.9, -0.2, -1.1, 0.10, 0.03, -0.45, -0.35),
    c(1.5, 0.3, -1.6, 0.70, 0.12, -0.75, -0.15)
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

  borm_cases <- list(
    list(label = "borm 1st-order PO", yde = FALSE, second_order = FALSE),
    list(label = "borm 1st-order yde", yde = TRUE, second_order = FALSE),
    list(label = "borm 2nd-order PO", yde = FALSE, second_order = TRUE),
    list(label = "borm 2nd-order yde", yde = TRUE, second_order = TRUE)
  )
  for (case in borm_cases) {
    p2_var <- if (case$second_order) "ypprev"
    model <- if (case$yde) {
      fake_borm(
        cbind(borm_draws, "time * yt1" = c(0.05, -0.10, 0.12)),
        qyde = 1L,
        ytrans = function(y) as.numeric(y) - 1,
        p2_var = p2_var,
        absorb = 4L
      )
    } else {
      fake_borm(borm_draws, p2_var = p2_var, absorb = 4L)
    }
    settings <- mostr:::resolve_markov_settings(model)
    expected <- soprob_markov(
      model,
      newdata = borm_profiles,
      times = 1:4,
      n_draws = NULL
    )
    pure_out <- with_mocked_bindings(
      cpp_markov_update_logits = forbid_cpp,
      cpp_markov_update_po = forbid_cpp,
      cpp_markov_update_draws = forbid_cpp,
      cpp_markov_update_second_order = forbid_cpp,
      cpp_markov_update_second_order_po = forbid_cpp,
      cpp_blrm_probabilities = forbid_cpp,
      mostr:::soprob_markov_pure_r(
        model,
        newdata = borm_profiles,
        times = 1:4,
        settings = settings,
        n_draws = NULL
      )
    )
    expect_equal(
      pure_out,
      expected,
      tolerance = MOSTR_TOL_INTERNAL,
      info = case$label
    )

    # Single-draw + single-profile check for borm.
    expected_single <- soprob_markov(
      model,
      newdata = borm_profiles[1L, , drop = FALSE],
      times = 1:3,
      n_draws = 1L,
      seed = 7
    )
    pure_single <- with_mocked_bindings(
      cpp_markov_update_logits = forbid_cpp,
      cpp_markov_update_po = forbid_cpp,
      cpp_markov_update_draws = forbid_cpp,
      cpp_markov_update_second_order = forbid_cpp,
      cpp_markov_update_second_order_po = forbid_cpp,
      cpp_blrm_probabilities = forbid_cpp,
      mostr:::soprob_markov_pure_r(
        model,
        newdata = borm_profiles[1L, , drop = FALSE],
        times = 1:3,
        settings = settings,
        n_draws = 1L,
        seed = 7
      )
    )
    expect_equal(
      pure_single,
      expected_single,
      tolerance = MOSTR_TOL_INTERNAL,
      info = paste(case$label, "single draw/profile")
    )
  }

  # Pure-R borm also stops with `mostr_crossed_thresholds` when cut-points cross.
  local_mocked_bindings(borm_design_matrix = crossed_fake_design)
  crossed_model <- crossed_fake_borm()
  expect_error(
    with_mocked_bindings(
      cpp_blrm_probabilities = forbid_cpp,
      cpp_markov_update_draws = forbid_cpp,
      mostr:::soprob_markov_pure_r(
        crossed_model,
        newdata = borm_profiles[, c("id", "time", "tx", "yprev")],
        times = 1:3,
        settings = mostr:::resolve_markov_settings(crossed_model),
        n_draws = NULL
      )
    ),
    "cross for 2 of the 2 profiles at time 3 in 2 of the 4 posterior draws",
    class = "mostr_crossed_thresholds"
  )
})
