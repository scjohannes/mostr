# Path-likelihood fits (`engine = "mostr"` with unobserved states, `Ocens()`
# ranges or `start_states`) must not depend on the class or the row names of
# `data`, and must refit resamples that contain no absorbing state.

# Four states, state 4 absorbing; plain base R so the fixture is independent
# of package code.
missing_input_sim <- function(n_pat = 70L, n_times = 5L, seed = 5L) {
  set.seed(seed)
  alpha <- c(1, -0.6, -2.2)
  out <- vector("list", n_pat)
  for (i in seq_len(n_pat)) {
    x <- stats::rnorm(1L)
    cur <- sample.int(3L, 1L)
    ys <- integer(0)
    yp <- integer(0)
    for (t in seq_len(n_times)) {
      if (cur == 4L) {
        break
      }
      eta <- 0.5 * (cur - 1) - 0.15 * t + 0.4 * x
      up <- c(1, stats::plogis(alpha + eta), 0)
      nxt <- sample.int(4L, 1L, prob = -diff(up))
      ys <- c(ys, nxt)
      yp <- c(yp, cur)
      cur <- nxt
    }
    out[[i]] <- data.frame(
      id = i,
      time = seq_along(ys),
      y = ys,
      yprev = yp,
      x = x
    )
  }
  do.call(rbind, out)
}

# Hide states (never the absorbing one) and optionally replace some by
# `Ocens()` ranges; a visit after a hidden or ranged state loses its previous
# state.
missing_input_mask <- function(d, p_na = 0.15, p_rng = 0, seed = 8L) {
  set.seed(seed)
  n <- nrow(d)
  d$lo <- d$y
  d$hi <- d$y
  # The first visit stays exact so that no patient loses every row (mostm()
  # would warn about patients left out of the fit).
  later <- d$time > 1L
  na <- stats::runif(n) < p_na & d$y != 4L & later
  rng <- !na & stats::runif(n) < p_rng & d$y != 4L & later
  d$lo[na] <- NA
  d$hi[na] <- NA
  d$lo[rng] <- pmax(d$y[rng] - 1L, 1L)
  d$hi[rng] <- pmin(d$lo[rng] + 1L, 3L)
  exact <- !is.na(d$lo) & d$lo == d$hi
  same <- c(FALSE, d$id[-1L] == d$id[-n])
  d$yprev[same & c(FALSE, !exact[-n])] <- NA
  d$yprevf <- factor(d$yprev, levels = 1:3)
  d
}

# The same rows as `d`, in the input forms a user might pass.
missing_input_variants <- function(d) {
  out <- list(data.frame = d)
  odd <- d
  rownames(odd) <- rev(seq_len(nrow(d))) + 1000L
  out$odd_rownames <- odd
  if (requireNamespace("tibble", quietly = TRUE)) {
    out$tibble <- tibble::as_tibble(d)
  }
  if (requireNamespace("data.table", quietly = TRUE)) {
    out$data.table <- data.table::as.data.table(d)
  }
  out
}

expect_same_path_fit <- function(fits) {
  ref <- fits[[1L]]
  expect_true(markov_is_path_fit(ref))
  for (nm in names(fits)[-1L]) {
    fit <- fits[[nm]]
    expect_equal(stats::coef(fit), stats::coef(ref), tolerance = 1e-8, label = nm)
    expect_equal(fit$loglik, ref$loglik, tolerance = 1e-8, label = nm)
    expect_equal(stats::vcov(fit), stats::vcov(ref), tolerance = 1e-6, label = nm)
  }
}

fit_variants <- function(d, formula, ...) {
  lapply(missing_input_variants(d), function(dat) {
    mostm(
      formula,
      data = dat,
      id_var = "id",
      p_var = "yprevf",
      absorb = 4,
      engine = "mostr",
      ...
    )
  })
}

test_that("unobserved states: tibble, data.table and row names give the data.frame fit", {
  skip_on_cran() # Fits four path models (> 0.3 s).
  d <- missing_input_mask(missing_input_sim())
  expect_same_path_fit(fit_variants(d, ordered(lo) ~ yprevf + time + x))
})

test_that("Ocens() ranges: tibble, data.table and row names give the data.frame fit", {
  skip_on_cran() # Fits four path models (> 0.3 s).
  d <- missing_input_mask(missing_input_sim(), p_rng = 0.1)
  expect_true(any(d$lo != d$hi, na.rm = TRUE))
  expect_same_path_fit(fit_variants(d, Ocens(lo, hi) ~ yprevf + time + x))
})

test_that("non_po path fits: tibble, data.table and row names give the data.frame fit", {
  skip_on_cran() # Fits four non-PO path models (> 0.3 s).
  d <- missing_input_mask(missing_input_sim(n_pat = 120L))
  expect_same_path_fit(fit_variants(d, ordered(lo) ~ yprevf + time + x, non_po = ~x))
})

test_that("start_states: tibble, data.table and row names give the data.frame fit", {
  skip_on_cran() # Fits four path models with unknown starting states (> 0.3 s).
  d <- missing_input_mask(missing_input_sim(n_pat = 120L))
  first <- !duplicated(d$id)
  d$yprevf[first & d$id %% 3L == 0L] <- NA
  expect_same_path_fit(fit_variants(d, ordered(lo) ~ yprevf + time + x, start_states = 1:3))
})

test_that("`subset` and rows dropped for missing covariates do not shift path-fit rows", {
  skip_on_cran() # Fits four path models (> 0.3 s).
  skip_if_not_installed("tibble")
  d <- missing_input_mask(missing_input_sim())
  # A missing covariate on a patient's last visit, when that visit is an
  # exactly observed transition, drops a row that no stretch needs, so the
  # reference fit can have the row removed up front.
  last <- !duplicated(d$id, fromLast = TRUE) & d$time > 1L
  droppable <- which(last & !is.na(d$lo) & !is.na(d$yprevf))
  na_x <- droppable[c(2L, 5L, 9L, 14L)]
  d$x[na_x] <- NA
  keep <- !is.na(d$x) & d$id != 40L
  ref <- mostm(
    ordered(lo) ~ yprevf + time + x,
    data = d[keep, , drop = FALSE],
    id_var = "id",
    p_var = "yprevf",
    absorb = 4,
    engine = "mostr"
  )
  fits <- lapply(missing_input_variants(d), function(dat) {
    mostm(
      ordered(lo) ~ yprevf + time + x,
      data = dat,
      id_var = "id",
      p_var = "yprevf",
      absorb = 4,
      engine = "mostr",
      subset = id != 40L
    )
  })
  expect_same_path_fit(c(list(reference = ref), fits))
})

# A bootstrap resample can miss every patient who reached the absorbing state.
# Complete-data refits then still work; path refits must too.
absorbing_free_data <- function() {
  d <- missing_input_sim(seed = 7L)
  dead <- unique(d$id[d$y == 4L])
  missing_input_mask(d[!d$id %in% dead, , drop = FALSE], seed = 3L)
}

test_that("a path fit on data without the absorbing state equals the fit without `absorb`", {
  d <- absorbing_free_data()
  expect_false(any(d$y == 4L))
  expect_true(anyNA(d$lo))
  with_absorb <- markov_with_coefficients_only_refit(mostm(
    ordered(lo) ~ yprevf + time + x,
    data = d,
    id_var = "id",
    p_var = "yprevf",
    absorb = 4,
    engine = "mostr"
  ))
  without <- markov_with_coefficients_only_refit(mostm(
    ordered(lo) ~ yprevf + time + x,
    data = d,
    id_var = "id",
    p_var = "yprevf",
    engine = "mostr"
  ))
  expect_equal(stats::coef(with_absorb), stats::coef(without), tolerance = 1e-8)
})

test_that("a non_po path fit on data without the absorbing state equals the fit without `absorb`", {
  skip_on_cran() # Fits two non-PO path models (> 0.3 s).
  d <- absorbing_free_data()
  with_absorb <- markov_with_coefficients_only_refit(mostm(
    ordered(lo) ~ yprevf + time + x,
    data = d,
    id_var = "id",
    p_var = "yprevf",
    absorb = 4,
    engine = "mostr",
    non_po = ~x
  ))
  without <- markov_with_coefficients_only_refit(mostm(
    ordered(lo) ~ yprevf + time + x,
    data = d,
    id_var = "id",
    p_var = "yprevf",
    engine = "mostr",
    non_po = ~x
  ))
  expect_equal(stats::coef(with_absorb), stats::coef(without), tolerance = 1e-8)
})

test_that("bootstrap of a path fit with a rare absorbing state loses no draws", {
  skip_on_cran() # Runs a bootstrap (> 0.3 s).
  d <- missing_input_sim(seed = 7L)
  dead <- unique(d$id[d$y == 4L])
  # Two patients reach the absorbing state, so some resamples contain none.
  d <- missing_input_mask(d[!d$id %in% dead[-(1:2)], , drop = FALSE], seed = 3L)
  fit <- mostm(
    ordered(lo) ~ yprevf + time + x,
    data = d,
    id_var = "id",
    p_var = "yprevf",
    absorb = 4,
    engine = "mostr"
  )
  warnings <- character()
  res <- withCallingHandlers(
    inferences(avg_sops(fit, times = 1:3), method = "bootstrap", n_draws = 40, seed = 1),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_s3_class(res, "data.frame")
  # Resamples without the absorbing state give the same warning as for a
  # complete-data fit; nothing else, in particular no failed draws.
  absent <- "Absorbing state(s) 4 not present in data. Set to NULL."
  expect_true(absent %in% warnings)
  expect_identical(setdiff(warnings, absent), character())
})
