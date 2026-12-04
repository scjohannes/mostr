# Parallel bootstrap workers are separate R processes: a function called in
# the model formula, such as `rms::rcs()`, must come from a package the worker
# attaches, or every refit fails with 'could not find function'.

# Attach `pkg` for the duration of a test and detach every package its Depends
# added to `search()`. `withr::local_package("rms")` detaches only `rms`,
# leaving `Hmisc` attached ahead of `testthat`; `Hmisc::describe()` then masks
# `testthat::describe()` and drops snapshot prefixes in later test files.
local_attach_package <- function(pkg, envir = parent.frame()) {
  before <- search()
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  added <- setdiff(search(), before)
  withr::defer(
    for (p in added) {
      if (p %in% search()) {
        detach(p, character.only = TRUE, unload = FALSE)
      }
    },
    envir = envir
  )
}

test_that("bootstrap_worker_packages() includes the packages of functions in a mostr_fit formula", {
  skip_if_not_installed("rms")
  d <- make_markov_trajectories(n_patients = 60L, times = 1:6, seed = 3L)
  d <- prepare_markov_data(d, absorb = 6)

  local_attach_package("rms")
  fit_rcs <- mostm(y ~ tx + yprev + rcs(time, 3), data = d, id_var = "id", absorb = 6)
  expect_true("rms" %in% bootstrap_worker_packages(fit_rcs))

  fit_ns <- mostm(
    y ~ tx + yprev + splines::ns(time, 2),
    data = d,
    id_var = "id",
    absorb = 6
  )
  expect_true("splines" %in% bootstrap_worker_packages(fit_ns))

  fit_plain <- mostm(y ~ tx + yprev + time, data = d, id_var = "id", absorb = 6)
  expect_setequal(bootstrap_worker_packages(fit_plain), c("stats", "splines"))
})

test_that("parallel bootstrap refits a mostr_fit whose formula uses rcs()", {
  skip_on_cran()
  skip_if_not_installed("rms")
  skip_if_not_installed("future.callr")
  # The R bootstrap path, which refits in the workers; the batched path
  # refits in this process.
  withr::local_options(mostr.sop_bootstrap_batch = FALSE)
  withr::defer(future::plan(future::sequential))
  # As for a user who attached rms: this process finds rcs(), the workers
  # only through the packages they are told to attach.
  local_attach_package("rms")
  d <- make_markov_trajectories(n_patients = 60L, times = 1:6, seed = 3L)
  d <- prepare_markov_data(d, absorb = 6)
  fit <- mostm(y ~ tx + yprev + rcs(time, 3), data = d, id_var = "id", absorb = 6)
  res <- suppressWarnings(inferences(
    avg_sops(fit, times = 1:6),
    method = "bootstrap",
    n_draws = 4L,
    seed = 7L,
    workers = 2L
  ))
  expect_false(anyNA(as.data.frame(res)$std.error))
})
