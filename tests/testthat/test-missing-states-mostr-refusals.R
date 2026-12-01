# Fast, deterministic (zero-RNG) guardrail tests for intermittent missingness
# and unknown starting states on `engine = "mostr"`, plus strict engine scope.

make_small_deterministic_markov <- function() {
  # 24 patients, 3 visits, 3 states (state 3 absorbing), deterministic outcomes
  # with every state observed as outcome and every non-absorbing state observed
  # as previous state.
  rows <- vector("list", 24L)
  y_pat <- list(
    c(1L, 1L, 2L), c(1L, 2L, 2L), c(1L, 2L, 3L), c(2L, 1L, 1L),
    c(2L, 2L, 3L), c(2L, 1L, 2L), c(1L, 1L, 1L), c(2L, 2L, 2L),
    c(1L, 3L, NA_integer_), c(2L, 3L, NA_integer_), c(1L, 2L, 1L), c(2L, 1L, 3L)
  )
  y0_pat <- c(1L, 1L, 1L, 2L, 2L, 2L, 1L, 2L, 1L, 2L, 1L, 2L)
  for (i in seq_len(24L)) {
    k <- ((i - 1L) %% 12L) + 1L
    ys <- y_pat[[k]]
    yprev <- c(y0_pat[k], ys[1L], ys[2L])
    keep <- !is.na(ys)
    rows[[i]] <- data.frame(
      id = i,
      time = seq_len(3L)[keep],
      y = ys[keep],
      yprev = yprev[keep],
      tx = as.integer(i > 12L),
      x = ((i - 1L) %% 6L - 2.5) / 2,
      stringsAsFactors = FALSE
    )
  }
  df <- do.call(rbind, rows)
  df$yprev <- factor(df$yprev, levels = c("1", "2"))
  rownames(df) <- NULL
  df
}

test_that("complete-data engine = 'mostr' is bit-identical across missing_states modes", {
  dat <- make_small_deterministic_markov()
  fit_avg <- mostm(
    ordered(y) ~ yprev + time + tx,
    data = dat,
    id_var = "id",
    absorb = "3",
    engine = "mostr",
    missing_states = "average"
  )
  fit_drop <- mostm(
    ordered(y) ~ yprev + time + tx,
    data = dat,
    id_var = "id",
    absorb = "3",
    engine = "mostr",
    missing_states = "drop"
  )

  expect_false(markov_is_path_fit(fit_avg))
  expect_identical(stats::coef(fit_avg), stats::coef(fit_drop))
  expect_identical(as.numeric(stats::logLik(fit_avg)), as.numeric(stats::logLik(fit_drop)))
  expect_identical(stats::vcov(fit_avg), stats::vcov(fit_drop))
})

test_that("non-mostr/bmostr engines refuse missing_states = 'average', Ocens, and start_states", {
  dat <- make_small_deterministic_markov()
  dat_miss <- dat
  # Introduce a genuine intermittent missing visit for patient 1 at time 2
  idx_t2 <- which(dat_miss$id == 1L & dat_miss$time == 2L)
  idx_t3 <- which(dat_miss$id == 1L & dat_miss$time == 3L)
  dat_miss$y[idx_t2] <- NA_integer_
  dat_miss$yprev[idx_t3] <- NA

  dat_oc <- dat
  dat_oc$lo <- dat_oc$y
  dat_oc$hi <- dat_oc$y
  dat_oc$lo[idx_t2] <- 1L
  dat_oc$hi[idx_t2] <- 2L
  dat_oc$yprev[idx_t3] <- NA

  engines_to_check <- if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    c("orm", "vglm", "blrm")
  } else {
    c("orm", "vglm")
  }
  for (eng in engines_to_check) {
    expect_error(
      mostm(
        ordered(y) ~ yprev + time + tx,
        data = dat,
        id_var = "id",
        absorb = "3",
        engine = eng,
        missing_states = "average"
      ),
      class = "mostr_error",
      regexp = "mostr.*bmostr"
    )
    expect_error(
      mostm(
        ordered(y) ~ yprev + time + tx,
        data = dat_miss,
        id_var = "id",
        absorb = "3",
        engine = eng
      ),
      class = "mostr_error",
      regexp = "missing_states = \"drop\""
    )
    expect_error(
      mostm(
        Ocens(lo, hi) ~ yprev + time + tx,
        data = dat_oc,
        id_var = "id",
        absorb = "3",
        engine = eng
      ),
      class = "mostr_error",
      regexp = "Ocens"
    )
    expect_error(
      mostm(
        ordered(y) ~ yprev + time + tx,
        data = dat,
        id_var = "id",
        absorb = "3",
        engine = eng,
        start_states = c("1", "2")
      ),
      class = "mostr_error",
      regexp = "start_states"
    )
    expect_error(
      mostm(
        ordered(y) ~ yprev + time + tx,
        data = dat,
        id_var = "id",
        absorb = "3",
        engine = eng,
        start_formula = ~ x
      ),
      class = "mostr_error",
      regexp = "start_formula"
    )
  }
})

test_that("orm and vglm accept missing_states = 'drop' on plain NA data", {
  skip_on_cran() # Fits orm and vglm (> 0.3s); refusal checks above run on CRAN.
  dat <- make_small_deterministic_markov()
  dat_miss <- dat
  idx_t2 <- which(dat_miss$id == 1L & dat_miss$time == 2L)
  idx_t3 <- which(dat_miss$id == 1L & dat_miss$time == 3L)
  dat_miss$y[idx_t2] <- NA_integer_
  dat_miss$yprev[idx_t3] <- NA

  # `orm` and `vglm` still accept `missing_states = "drop"` on plain NA data
  if (requireNamespace("rms", quietly = TRUE)) {
    fit_orm_drop <- mostm(
      ordered(y) ~ yprev + time + tx,
      data = dat_miss,
      id_var = "id",
      absorb = "3",
      engine = "orm",
      missing_states = "drop"
    )
    expect_s3_class(fit_orm_drop, "orm")
  }
  if (requireNamespace("VGAM", quietly = TRUE)) {
    fit_vglm_drop <- suppressWarnings(mostm(
      ordered(y) ~ yprev + time + tx,
      data = dat_miss,
      id_var = "id",
      absorb = "3",
      engine = "vglm",
      missing_states = "drop"
    ))
    expect_s3_class(fit_vglm_drop, "robcov_vglm")
  }
})

test_that("engine = 'bmostr' refuses p2_var and invalid start_formula with unobserved states", {
  dat <- make_small_deterministic_markov()
  idx_t2 <- which(dat$id == 1L & dat$time == 2L)
  idx_t3 <- which(dat$id == 1L & dat$time == 3L)
  dat$yprev2 <- dat$yprev
  dat$y[idx_t2] <- NA_integer_
  dat$yprev[idx_t3] <- NA

  expect_error(
    mostm(
      ordered(y) ~ yprev + yprev2 + time + tx,
      data = dat,
      id_var = "id",
      p2_var = "yprev2",
      absorb = "3",
      engine = "bmostr"
    ),
    class = "mostr_error",
    regexp = "second-order"
  )
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      data = dat,
      id_var = "id",
      absorb = "3",
      engine = "bmostr",
      start_formula = ~ x
    ),
    class = "mostr_error",
    regexp = "start_states"
  )
})

test_that("path-fit argument, data-integrity, start_states, and downstream refusals trigger cleanly", {
  dat <- make_small_deterministic_markov()
  idx_t2 <- which(dat$id == 1L & dat$time == 2L)
  idx_t3 <- which(dat$id == 1L & dat$time == 3L)

  # 1. Invalid missing_states value
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      data = dat,
      id_var = "id",
      absorb = "3",
      engine = "mostr",
      missing_states = "bogus"
    ),
    class = "mostr_error",
    regexp = "average.*drop"
  )

  # 2. Second-order (p2_var) refused with unobserved states
  dat_p2 <- dat
  dat_p2$yprev2 <- dat_p2$yprev
  dat_p2$y[idx_t2] <- NA_integer_
  dat_p2$yprev[idx_t3] <- NA
    expect_error(
      mostm(
        ordered(y) ~ yprev + yprev2 + time + tx,
        data = dat_p2,
        id_var = "id",
        p2_var = "yprev2",
        absorb = "3",
        engine = "mostr"
      ),
      class = "mostr_error",
      regexp = "second-order"
    )

  # 3. LOCF yprev after unobserved visit refused
  dat_locf <- dat
  dat_locf$y[idx_t2] <- NA_integer_
  # yprev at idx_t3 left non-NA (carried forward)
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      data = dat_locf,
      id_var = "id",
      absorb = "3",
      engine = "mostr"
    ),
    class = "mostr_error",
    regexp = "Set `yprev` to `NA`"
  )

  # 4. Dangling NA yprev after observed visit refused
  dat_dang <- dat
  dat_dang$yprev[idx_t3] <- NA
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      data = dat_dang,
      id_var = "id",
      absorb = "3",
      engine = "mostr"
    ),
    class = "mostr_error",
    regexp = "has an observed state"
  )

  # 5. Invalid Ocens bounds (lower > upper) refused
  dat_bad_oc <- dat
  dat_bad_oc$lo <- dat_bad_oc$y
  dat_bad_oc$hi <- dat_bad_oc$y
  dat_bad_oc$lo[idx_t2] <- 3L
  dat_bad_oc$hi[idx_t2] <- 1L
  expect_error(
    mostm(
      Ocens(lo, hi) ~ yprev + time + tx,
      data = dat_bad_oc,
      id_var = "id",
      absorb = "3",
      engine = "mostr"
    ),
    class = "mostr_error",
    regexp = "lower <= upper"
  )

  # 6. start_states validation errors
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      data = dat,
      id_var = "id",
      absorb = "3",
      engine = "mostr",
      start_states = c("1", "2", "3")
    ),
    class = "mostr_error",
    regexp = "absorbing"
  )
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      data = dat,
      id_var = "id",
      absorb = "3",
      engine = "mostr",
      start_states = c("1")
    ),
    class = "mostr_error",
    regexp = "outside `start_states`"
  )
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      data = dat,
      id_var = "id",
      absorb = "3",
      engine = "mostr",
      start_formula = ~ x
    ),
    class = "mostr_error",
    regexp = "together with `start_states`"
  )
  # Time-varying covariate in start_formula refused
  expect_error(
    mostm(
      ordered(y) ~ yprev + time + tx,
      data = dat,
      id_var = "id",
      absorb = "3",
      engine = "mostr",
      start_states = c("1", "2"),
      start_formula = ~ time
    ),
    class = "mostr_error",
    regexp = "varies within"
  )

  # 7. Custom cluster in get_vcov_robust() and method = "delta" refused
  dat_miss <- dat
  dat_miss$y[idx_t2] <- NA_integer_
  dat_miss$yprev[idx_t3] <- NA
  fit_path <- mostm(
    ordered(y) ~ yprev + time + tx,
    data = dat_miss,
    id_var = "id",
    absorb = "3",
    engine = "mostr"
  )
  expect_true(markov_is_path_fit(fit_path))
  expect_error(
    get_vcov_robust(fit_path, cluster = seq_len(nrow(fit_path$x))),
    class = "mostr_error",
    regexp = "Custom `cluster` is not supported"
  )
  avg <- avg_sops(fit_path, times = 1:3)
  expect_error(
    inferences(avg, method = "delta"),
    class = "mostr_error"
  )
})

test_that("deterministic CRAN-safe path fit matches exact closed-form 1-gap likelihood", {
  dat <- make_small_deterministic_markov()
  # Make patient 1 and patient 13 have an intermittent gap at time 2
  for (pid in c(1L, 13L)) {
    dat$y[dat$id == pid & dat$time == 2L] <- NA_integer_
    dat$yprev[dat$id == pid & dat$time == 3L] <- NA
  }

  fit <- mostm(
    ordered(y) ~ yprev + time + tx,
    data = dat,
    id_var = "id",
    absorb = "3",
    engine = "mostr"
  )
  expect_s3_class(fit, "mostr_fit")
  expect_true(markov_is_path_fit(fit))

  # Compute exact log-likelihood at `coef(fit)` directly from transition probs
  b <- stats::coef(fit)
  trans_p <- function(yprev_val, time_val, tx_val) {
    eta1 <- b["y>=2"] + (if (yprev_val == 2L) b["yprev2"] else 0) +
      b["time"] * time_val + b["tx"] * tx_val
    eta2 <- b["y>=3"] + (if (yprev_val == 2L) b["yprev2"] else 0) +
      b["time"] * time_val + b["tx"] * tx_val
    p1 <- 1 - stats::plogis(eta1)
    p2 <- stats::plogis(eta1) - stats::plogis(eta2)
    p3 <- stats::plogis(eta2)
    c(p1, p2, p3)
  }

  ll_manual <- 0
  for (pid in unique(dat$id)) {
    sub <- dat[dat$id == pid, , drop = FALSE]
    if (pid %in% c(1L, 13L)) {
      # t = 1 observed: yprev[1] -> y[1]
      p_t1 <- trans_p(as.integer(as.character(sub$yprev[1L])), sub$time[1L], sub$tx[1L])[sub$y[1L]]
      # t = 2 unobserved (non-absorbing: 1 or 2), t = 3 observed: y[3]
      p_gap <- 0
      for (s2 in c(1L, 2L)) {
        p_gap <- p_gap +
          trans_p(sub$y[1L], sub$time[2L], sub$tx[2L])[s2] *
          trans_p(s2, sub$time[3L], sub$tx[3L])[sub$y[3L]]
      }
      ll_manual <- ll_manual + log(p_t1) + log(p_gap)
    } else {
      for (r in seq_len(nrow(sub))) {
        p_r <- trans_p(as.integer(as.character(sub$yprev[r])), sub$time[r], sub$tx[r])[sub$y[r]]
        ll_manual <- ll_manual + log(p_r)
      }
    }
  }

  expect_equal(as.numeric(stats::logLik(fit)), unname(ll_manual), tolerance = 1e-12)
  # Check fast_path TRUE vs FALSE exact parity on point predictions
  old_fp <- getOption("mostr.fast_path")
  on.exit(options(mostr.fast_path = old_fp), add = TRUE)
  options(mostr.fast_path = TRUE)
  s_fast <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:3)
  options(mostr.fast_path = FALSE)
  s_ref <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:3)
  expect_equal(s_fast$estimate, s_ref$estimate, tolerance = 1e-12)
})
