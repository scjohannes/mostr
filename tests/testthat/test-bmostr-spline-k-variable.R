# `k` and `sp` inside `s()` given as variables of the caller's environment,
# for `engine = "bmostr"`. They are settings, not data columns; taking them as
# columns made the model frame fail with "variable lengths differ (found for
# 'kk')".

test_that("bmostr s() takes k and sp from variables in the caller's environment", {
  skip_on_cran() # Uses MCMC sampling via stanli.
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  md <- prepare_markov_data(
    sim_markov("actt2", n_patients = 60L, times = 1:6, seed = 101L),
    absorb = 8
  )
  kk <- 3
  spv <- 1
  fit_bmostr <- function(formula, non_po) {
    suppressWarnings(mostm(
      formula,
      data = md,
      non_po = non_po,
      id_var = "id",
      absorb = "8",
      engine = "bmostr",
      chains = 1L,
      iter_warmup = 50L,
      iter_sampling = 50L,
      seed = 7L
    ))
  }
  by_variable <- fit_bmostr(
    ordered(y) ~ yprev + s(time, k = kk) + tx,
    ~ s(time, k = kk, sp = spv)
  )
  by_value <- fit_bmostr(
    ordered(y) ~ yprev + s(time, k = 3) + tx,
    ~ s(time, k = 3, sp = 1)
  )
  # The coefficient names repeat the `s()` call as written, so compare values.
  expect_equal(unname(by_variable$draws_theta), unname(by_value$draws_theta))
})
