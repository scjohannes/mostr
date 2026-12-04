# Model sides of `plot_transitions()` and `plot_correlation()` for fits whose
# stored starting profiles have unknown starting states (`start_states`), and
# for `bmostr` fits with a patient random effect.

# Four states, state 4 absorbing, a patient random intercept with standard
# deviation `re_sd`, and an unknown starting state (`yprev` missing at the
# first visit) for a share `p_miss_start` of patients. Plain base R so the
# fixture does not depend on package code.
diag_trace_sim <- function(
  n_pat = 60L,
  n_times = 5L,
  seed = 5L,
  re_sd = 0,
  p_miss_start = 0.25
) {
  set.seed(seed)
  alpha <- c(1, -0.6, -2.2)
  out <- vector("list", n_pat)
  for (i in seq_len(n_pat)) {
    x <- stats::rnorm(1L)
    b <- stats::rnorm(1L, 0, re_sd)
    cur <- sample.int(3L, 1L)
    ys <- integer(0)
    yp <- integer(0)
    for (t in seq_len(n_times)) {
      if (cur == 4L) {
        break
      }
      eta <- 0.8 * (cur - 1) - 0.15 * t + 0.4 * x + b
      up <- c(1, stats::plogis(alpha + eta), 0)
      nxt <- sample.int(4L, 1L, prob = -diff(up))
      ys <- c(ys, nxt)
      yp <- c(yp, cur)
      cur <- nxt
    }
    out[[i]] <- data.frame(id = i, time = seq_along(ys), y = ys, yprev = yp, x = x)
  }
  d <- do.call(rbind, out)
  miss <- d$time == 1L & stats::runif(nrow(d)) < p_miss_start
  d$yprev[miss] <- NA
  d$yprev <- factor(d$yprev, levels = 1:3)
  d$lo <- d$y
  d$hi <- d$y
  d
}

# State occupancy probabilities on the model side of `plot_transitions()`:
# the transition shares summed over the previous state.
plot_transitions_sops <- function(p) {
  out <- stats::aggregate(estimate ~ .time_key + state, data = p$data, FUN = sum)
  out$time <- as.numeric(as.character(out$.time_key))
  out[order(out$state, out$time), c("time", "state", "estimate")]
}

sops_in_order <- function(a) {
  a <- as.data.frame(a)
  a <- a[order(a$state, a$time), ]
  a$estimate
}

test_that("model-based plots mix over start_states for a mostr fit with unknown starting states", {
  skip_on_cran() # Path-likelihood fit (about 1 s); refusal and plot tests elsewhere run on CRAN.
  d <- diag_trace_sim()
  expect_true(anyNA(d$yprev[d$time == 1L]))
  fit <- mostm(
    Ocens(lo, hi) ~ yprev + time + x,
    data = d,
    id_var = "id",
    absorb = "4",
    start_states = c("1", "2", "3")
  )

  # Stored cohort: as `avg_sops()`, the unknown starting states are weighted
  # by their probabilities given each patient's follow-up.
  p <- plot_transitions(fit, times = 1:5)
  expect_equal(
    plot_transitions_sops(p)$estimate,
    sops_in_order(avg_sops(fit, times = 1:5)),
    tolerance = 1e-8
  )
  first <- p$data[p$data$.time_key == "1", ]
  expect_equal(sum(first$estimate), 1, tolerance = 1e-10)

  # Supplied `newdata`: weighted by the starting-state model alone.
  base <- d[d$time == 1L, ]
  p_new <- plot_transitions(fit, newdata = base, times = 1:5)
  expect_equal(
    plot_transitions_sops(p_new)$estimate,
    sops_in_order(avg_sops(fit, newdata = base, times = 1:5)),
    tolerance = 1e-8
  )

  pc <- plot_correlation(fit, times = 1:5)
  expect_false(anyNA(pc$data$correlation))
  expect_true(all(abs(pc$data$correlation) <= 1))
})

test_that("model-based plots mix over start_states for a bmostr fit with unknown starting states", {
  skip_on_cran()
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  d <- diag_trace_sim()
  fit <- suppressWarnings(mostm(
    Ocens(lo, hi) ~ yprev + time + x,
    data = d,
    id_var = "id",
    absorb = "4",
    start_states = c("1", "2", "3"),
    engine = "bmostr",
    chains = 2L,
    iter_warmup = 100L,
    iter_sampling = 100L,
    seed = 5L
  ))

  p <- plot_transitions(fit, times = 1:5, n_draws = 20L, seed = 1L)
  a <- avg_sops(fit, times = 1:5, n_draws = 20L, seed = 1L)
  expect_identical(attr(a, "posterior_summary"), "mean")
  expect_equal(plot_transitions_sops(p)$estimate, sops_in_order(a), tolerance = 1e-8)

  pc <- plot_correlation(fit, times = 1:5, n_draws = 20L, seed = 1L)
  expect_false(anyNA(pc$data$correlation))
  expect_true(all(abs(pc$data$correlation) <= 1))
})

test_that("model-based plots of a bmostr fit hold the patient random effect fixed along each trajectory", {
  skip_on_cran() # The pass depends on the seed.
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  d <- diag_trace_sim(re_sd = 1, p_miss_start = 0, seed = 7L)
  fit <- suppressWarnings(mostm(
    ordered(y) ~ yprev + time + x + (1 | id),
    data = d,
    id_var = "id",
    absorb = "4",
    engine = "bmostr",
    chains = 2L,
    iter_warmup = 100L,
    iter_sampling = 100L,
    seed = 7L
  ))
  # A large frailty makes chaining per-visit marginal kernels visibly wrong:
  # it treated the patient effect as redrawn at every visit.
  fit$draws_re_sd[] <- 1.5

  # Occupancy probabilities: `avg_sops(re_mode = "marginal")` integrates the
  # effect out per trajectory with Gauss-Hermite quadrature.
  p <- plot_transitions(fit, times = 1:5, n_draws = 40L, seed = 1L)
  a <- avg_sops(fit, times = 1:5, n_draws = 40L, seed = 1L, re_mode = "marginal")
  expect_equal(plot_transitions_sops(p)$estimate, sops_in_order(a), tolerance = 0.005)
  # The reported counts stay on the scale of the patients plotted.
  expect_equal(unique(p$data$total), length(unique(d$id)))

  # Serial correlations: compare with trajectories simulated by
  # `posterior_predict()`, which draws one effect per patient and keeps it.
  base <- d[d$time == 1L, ]
  n_rep <- 30L
  cohort <- base[rep(seq_len(nrow(base)), times = n_rep), ]
  cohort$id <- seq_len(nrow(cohort))
  yrep <- posterior_predict(
    fit,
    newdata = cohort,
    times = 1:5,
    n_draws = 40L,
    seed = 1L,
    re_mode = "marginal"
  )
  nd <- attr(yrep, "newdata")
  sim_cor <- array(NA_real_, dim = c(nrow(yrep), 5L, 5L))
  for (s in seq_len(nrow(yrep))) {
    by_time <- sapply(1:5, function(t) yrep[s, nd$time == t])
    sim_cor[s, , ] <- stats::cor(by_time, method = "spearman")
  }
  sim_cor <- apply(sim_cor, c(2L, 3L), mean)

  pc <- plot_correlation(fit, times = 1:5, n_draws = 40L, seed = 1L)$data
  ref <- sim_cor[cbind(
    as.integer(as.character(pc$time_1)),
    as.integer(as.character(pc$time_2))
  )]
  expect_equal(pc$correlation, ref, tolerance = 0.03)
})
