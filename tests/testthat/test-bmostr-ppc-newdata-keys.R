# Longitudinal `newdata` in `posterior_predict()` on a `bmostr_fit` maps every
# row to one simulated trajectory by its `(id, time)` pair, so a repeated pair
# cannot get its own trajectory.

test_that("posterior_predict() refuses longitudinal newdata with repeated (id, time) rows", {
  skip_on_cran()
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  traj <- sim_markov("actt2", n_patients = 80L, times = 1:7, seed = 2026L)
  md <- prepare_markov_data(traj, absorb = 8)
  fit <- suppressWarnings(mostm(
    ordered(y) ~ yprev + time + tx,
    data = md,
    id_var = "id",
    absorb = "8",
    engine = "bmostr",
    chains = 2L,
    iter_warmup = 80L,
    iter_sampling = 80L,
    seed = 404L
  ))

  # Stacking counterfactual copies of the same patients repeats every
  # `(id, time)` pair. Before the refusal the `tx = 1` block silently reused
  # the trajectories simulated for the `tx = 0` block.
  stacked <- rbind(transform(md, tx = 0L), transform(md, tx = 1L))
  expect_error(
    posterior_predict(fit, newdata = stacked, n_draws = 5L, seed = 1L),
    regexp = "unique",
    class = "mostr_error"
  )
  expect_error(
    posterior_predict(fit, newdata = stacked, n_draws = 5L, seed = 1L),
    regexp = "distinct"
  )

  # Counterfactual copies with distinct ids are simulated separately.
  relabelled <- rbind(
    transform(md, tx = 0L),
    transform(md, tx = 1L, id = paste0("cf_", id))
  )
  fit_strong <- fit
  fit_strong$draws_theta[, "tx"] <- -3
  yrep <- posterior_predict(fit_strong, newdata = relabelled, n_draws = 20L, seed = 1L)
  nd <- attr(yrep, "newdata")
  expect_equal(ncol(yrep), nrow(relabelled))
  expect_false(identical(yrep[, nd$tx == 0L], yrep[, nd$tx == 1L]))
})
