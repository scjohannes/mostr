# SOPs of `engine = "bmostr"` fits whose random slopes change along the
# predicted trajectory: a slope on the time variable, which takes a new value at
# every visit, and a slope on a function of the previous state, which takes a
# different value for every origin state of a transition. The Stan likelihood
# evaluates these slopes row by row, so prediction has to evaluate them per
# visit and per origin state too. An earlier version froze them at their value
# on the supplied prediction row, which was silently wrong by up to 0.05 in SOP.
#
# The reference below is a plain Markov recursion written for this file. It
# uses the package only to evaluate the fixed-effect linear predictor (checked
# by the other bmostr tests) and computes every random-effect contribution by
# hand from the posterior draws, evaluating each slope variable at the visit and
# origin state of the transition.

bmostr_slope_test_data <- function() {
  sim <- sim_markov("actt2", n_patients = 40L, times = 1:6, seed = 7L)
  md <- prepare_markov_data(sim, absorb = 8)
  ids <- unique(md$id)
  pm <- data.frame(
    id = ids,
    center = factor(paste0("C", ((seq_along(ids) - 1L) %% 4L) + 1L)),
    diagnosis = factor(paste0("D", ((seq_along(ids) - 1L) %% 3L) + 1L))
  )
  merge(md, pm, by = "id", sort = FALSE)
}

# Hand-written slope values for the random-effect terms of the fit below.
slope_by_hand <- function(label, nd) {
  switch(
    label,
    "center:(Intercept)" = rep(1, nrow(nd)),
    "center:time" = as.numeric(nd$time),
    "diagnosis:tx" = as.numeric(nd$tx),
    "diagnosis:I(as.integer(as.character(yprev)) > 4)TRUE" =
      as.numeric(as.integer(as.character(nd$yprev)) > 4),
    stop("unexpected random-effect term ", label)
  )
}

# Gauss-Hermite rule for a standard normal variable (Golub-Welsch), written out
# here so the marginal reference does not share the package's quadrature code.
gh_normal_by_hand <- function(n) {
  J <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L) / 2)
  J[cbind(seq_len(n - 1L), 2:n)] <- off
  J[cbind(2:n, seq_len(n - 1L))] <- off
  e <- eigen(J, symmetric = TRUE)
  list(nodes = sqrt(2) * e$values, weights = e$vectors[1L, ]^2)
}

# SOPs `[times x K]` of one profile `row` for coefficient draw `d`, with the
# random effects of the row's groups fixed at `b` (named by term label, one
# value per term, or a matrix with one column per quadrature node).
hand_sops_given_b <- function(fit, row, times, d, b, absorb = "8") {
  spec <- fit$nonpo_spec
  labs <- as.character(fit$yunique)
  K <- length(labs)
  th <- as.double(fit$draws_theta[d, ])
  n_node <- ncol(b)
  # Transition probabilities `[n_node x K]` for one design row `nd`.
  probs <- function(nd) {
    des <- mostr_nonpo_eval_design(fit, nd)
    eta_fix <- mostr_nonpo_eval_eta(spec, des$X_loc, des$Z_npo, th)
    off <- numeric(n_node)
    for (lab in rownames(b)) {
      off <- off + b[lab, ] * slope_by_hand(lab, nd)
    }
    eta <- matrix(eta_fix, nrow = n_node, ncol = ncol(eta_fix), byrow = TRUE) + off
    lp_to_probs(eta, spec$M)
  }
  out <- array(0, dim = c(n_node, length(times), K))
  nd <- row
  nd$time <- times[1L]
  S <- probs(nd)
  out[, 1L, ] <- S
  non_abs <- setdiff(labs, absorb)
  for (it in seq_along(times)[-1L]) {
    S_next <- matrix(0, n_node, K)
    S_next[, labs %in% absorb] <- S[, labs %in% absorb]
    for (o in non_abs) {
      nd <- row
      nd$time <- times[it]
      nd$yprev <- factor(o, levels = levels(row$yprev))
      S_next <- S_next + S[, labs == o] * probs(nd)
    }
    S <- S_next
    out[, it, ] <- S
  }
  out
}

# Fitted random effects: the row's own posterior draws.
hand_sops_fitted <- function(fit, row, times, d) {
  labs <- names(fit$draws_re)
  b <- matrix(0, length(labs), 1L, dimnames = list(labs, NULL))
  for (tm in fit$re_spec$terms) {
    lev <- match(as.character(row[[tm$group_vars]]), tm$levels)
    b[tm$label, 1L] <- fit$draws_re[[tm$label]][d, lev]
  }
  hand_sops_given_b(fit, row, times, d, b)[1L, , ]
}

# Marginal random effects: integrate every term over N(0, sd^2) with a tensor
# Gauss-Hermite rule, one dimension per term.
hand_sops_marginal <- function(fit, row, times, d, n_gh = 9L) {
  labs <- names(fit$draws_re)
  gh <- gh_normal_by_hand(n_gh)
  grid <- as.matrix(expand.grid(rep(list(seq_len(n_gh)), length(labs))))
  w <- apply(grid, 1L, function(ix) prod(gh$weights[ix]))
  b <- t(sapply(seq_along(labs), function(r) {
    gh$nodes[grid[, r]] * fit$draws_re_sd[d, labs[r]]
  }))
  rownames(b) <- labs
  P <- hand_sops_given_b(fit, row, times, d, b)
  apply(P, c(2L, 3L), function(v) sum(w * v))
}

# Copy of `fit` with the named random-effect terms switched off.
drop_re_terms <- function(fit, labels) {
  for (lab in labels) {
    fit$draws_re[[lab]][] <- 0
    fit$draws_re_sd[, lab] <- 0
  }
  fit
}

test_that("dynamic random slopes are refused where they cannot be handled exactly", {
  # Each marginalized dynamic slope needs its own quadrature dimension.
  expect_length(bmostr_re_quad_grid(9L, has_static = TRUE, n_dyn = 2L)$w, 729L)
  expect_equal(sum(bmostr_re_quad_grid(9L, has_static = FALSE, n_dyn = 2L)$w), 1)
  expect_error(
    bmostr_re_quad_grid(9L, has_static = TRUE, n_dyn = 3L),
    regexp = "4-dimensional",
    class = "mostr_error"
  )

  # Record-updated starting-state weights take one offset per patient.
  re_cls <- list(
    has_re = TRUE,
    term_info = list(list(label = "center:time", dynamic = TRUE, use_fitted = c(TRUE, FALSE)))
  )
  expect_error(
    bmostr_check_dynamic_start_offsets(re_cls, 1L, "updated", "fitted"),
    regexp = "center:time",
    class = "mostr_error"
  )
  expect_null(bmostr_check_dynamic_start_offsets(re_cls, 2L, "updated", "fitted"))
  expect_null(bmostr_check_dynamic_start_offsets(re_cls, 1L, "prior", "fitted"))
  expect_null(bmostr_check_dynamic_start_offsets(re_cls, 1L, "updated", "marginal"))
})

test_that("bmostr SOPs evaluate time and previous-state random slopes at every visit", {
  skip_on_cran() # Uses MCMC sampling via stanli.
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  md <- bmostr_slope_test_data()
  fit <- suppressWarnings(mostm(
    ordered(y) ~ yprev + time + tx + (1 + time || center) +
      (0 + tx + I(as.integer(as.character(yprev)) > 4) || diagnosis),
    data = md,
    id_var = "id",
    absorb = "8",
    engine = "bmostr",
    chains = 1L,
    iter_warmup = 100L,
    iter_sampling = 10L,
    seed = 11L
  ))
  lab_time <- "center:time"
  lab_yprev <- "diagnosis:I(as.integer(as.character(yprev)) > 4)TRUE"
  expect_setequal(
    names(fit$draws_re),
    c("center:(Intercept)", lab_time, "diagnosis:tx", lab_yprev)
  )

  times <- 1:6
  rows <- md[md$time == 1, ][c(1L, 2L, 6L), ]
  settings <- resolve_markov_settings(fit)
  draws <- c(1L, 4L, 10L)

  max_gap_fitted <- function(f, fast) {
    P <- withr::with_options(
      list(mostr.fast_path = fast),
      bmostr_predict_sops_draws(
        f, rows, times = times, settings = settings,
        draw_indices = draws, re_mode = "fitted"
      )
    )
    gaps <- vapply(seq_along(draws), function(k) {
      max(vapply(seq_len(nrow(rows)), function(i) {
        max(abs(P[k, i, , ] - hand_sops_fitted(f, rows[i, , drop = FALSE], times, draws[k])))
      }, numeric(1)))
    }, numeric(1))
    max(gaps)
  }

  fit_static <- drop_re_terms(fit, c(lab_time, lab_yprev))
  fit_time <- drop_re_terms(fit, lab_yprev)
  fit_yprev <- drop_re_terms(fit, lab_time)
  for (fast in c(TRUE, FALSE)) {
    # Control: random intercept and a slope on a covariate that stays fixed.
    expect_lt(max_gap_fitted(fit_static, fast), 1e-10)
    # Slope on time only, on the previous state only, and both together.
    expect_lt(max_gap_fitted(fit_time, fast), 1e-10)
    expect_lt(max_gap_fitted(fit_yprev, fast), 1e-10)
    expect_lt(max_gap_fitted(fit, fast), 1e-10)
  }

  # Marginal random effects, integrated over the whole trajectory with one
  # draw of each group's effects. The row has tx = 0 so the static terms reduce
  # to the intercept and the package's quadrature grid equals the reference's.
  row0 <- rows[rows$tx == 0, , drop = FALSE][1L, , drop = FALSE]
  for (fast in c(TRUE, FALSE)) {
    for (f in list(fit_static, fit)) {
      P <- withr::with_options(
        list(mostr.fast_path = fast),
        bmostr_predict_sops_draws(
          f, row0, times = times, settings = settings,
          draw_indices = 4L, re_mode = "marginal"
        )
      )
      expect_lt(max(abs(P[1L, 1L, , ] - hand_sops_marginal(f, row0, times, 4L))), 1e-10)
    }
  }

  # Public API: posterior mean of `sops(include_re = TRUE)` over all draws.
  n_d <- nrow(fit$draws_theta)
  s <- as.data.frame(sops(
    fit,
    newdata = rows[1L, , drop = FALSE],
    times = times,
    n_draws = n_d,
    seed = 1L,
    include_re = TRUE
  ))
  hand_mean <- Reduce(`+`, lapply(seq_len(n_d), function(d) {
    hand_sops_fitted(fit, rows[1L, , drop = FALSE], times, d)
  })) / n_d
  labs <- as.character(fit$yunique)
  est <- matrix(NA_real_, length(times), length(labs))
  est[cbind(match(s$time, times), match(as.character(s$state), labs))] <- s$estimate
  expect_lt(max(abs(est - hand_mean)), 1e-10)
})
