# Deterministic (zero-RNG, CRAN-safe) exactness tests for C++ path-likelihood,
# non-PO path REML, batched updated starting-state weights, and zero-expansion
# mixed-start SOP / time_benefit kernels against the plain-R expand.grid() oracle.

# Helper: build a deterministic K = 4 (absorb = 4) toy dataset with both
# observed transitions and stretches (including Ocens intervals, mixed starts,
# absorbing state, additive & non-additive yprev, and Z_npo).
make_kernel_fixture <- function(n_obs = 12L, m_stretch = 6L, additive = FALSE, max_len = 3L) {
  K <- 4L
  M <- 3L
  absorb <- 4L
  p <- 3L # (x_cov, prev_s2, prev_s3)

  make_x <- function(cov_val, prev_state) {
    c(cov_val, as.numeric(prev_state == 2L), as.numeric(prev_state == 3L))
  }

  # Observed rows (deterministic covariates & states)
  if (n_obs > 0L) {
    obs_cov <- sin(seq_len(n_obs) * 0.7)
    obs_prev <- ((seq_len(n_obs) - 1L) %% 3L) + 1L
    x_obs <- t(vapply(
      seq_len(n_obs),
      function(i) make_x(obs_cov[i], obs_prev[i]),
      numeric(p)
    ))
    y_obs <- ((seq_len(n_obs) * 2L - 1L) %% K) + 1L
    w_obs <- ifelse(seq_len(n_obs) %% 5L == 0L, 1.5, 1.0)
    n_groups <- max(3L, as.integer(ceiling(n_obs / 2L)))
    group_obs <- ((seq_len(n_obs) - 1L) %% n_groups) + 1L
    z_obs <- cbind(obs_cov, cos(seq_len(n_obs) * 0.4))
  } else {
    x_obs <- matrix(0, 0L, p)
    y_obs <- integer()
    w_obs <- numeric()
    n_groups <- 0L
    group_obs <- integer()
    z_obs <- matrix(0, 0L, 2L)
  }

  # Build stretches: mix of 2-step & 3-step stretches, Ocens intervals,
  # known starts and mixed starts (start_weights over states 1..3).
  start_weights <- rbind(
    c(0.5, 0.35, 0.15, 0.0),
    c(0.2, 0.5, 0.3, 0.0)
  )

  x_prev <- if (additive) {
    rbind(
      c(0, 0, 0),
      c(0, 1, 0),
      c(0, 0, 1),
      c(0, 0, 0)
    )
  } else {
    matrix(0, 0L, 0L)
  }

  x_gap_list <- list()
  z_gap_list <- list()
  lo_vec <- integer()
  hi_vec <- integer()
  step_rows_list <- list()
  step_z_rows_list <- list()
  first_row <- integer(m_stretch)
  first_z_row <- integer(m_stretch)
  first_prev <- integer(m_stretch)
  first_step <- integer(m_stretch)
  n_steps <- integer(m_stretch)
  stretch_weight <- numeric(m_stretch)
  stretch_sw <- integer(m_stretch)

  # Deduplicated Z_npo pool (6 distinct rows shared across steps)
  z_pool <- cbind(
    sin(seq_len(6L) * 0.5),
    cos(seq_len(6L) * 0.8)
  )
  z_gap <- unname(z_pool)

  add_x_row <- function(vec) {
    x_gap_list[[length(x_gap_list) + 1L]] <<- vec
    length(x_gap_list)
  }

  cursor <- 1L
  for (s in seq_len(m_stretch)) {
    first_step[s] <- cursor
    st_len <- if (max_len >= 3L && s %% 3L == 0L) 3L else 2L
    n_steps[s] <- st_len
    stretch_weight[s] <- if (s %% 4L == 0L) 1.25 else 1.0
    is_mixed <- (s %% 2L == 0L)
    stretch_sw[s] <- if (is_mixed) as.integer(((s %/% 2L - 1L) %% 2L) + 1L) else 0L
    fp <- ((s - 1L) %% 3L) + 1L
    first_prev[s] <- if (is_mixed) 0L else fp

    for (t in seq_len(st_len)) {
      cov_val <- cos((s * 3.1 + t * 1.3))
      z_id <- ((s + t - 2L) %% nrow(z_gap)) + 1L
      # Ranges: include full non-absorbing gap 1..3, Ocens interval 2..3,
      # exact state, and terminal absorbing state 4.
      if (t < st_len) {
        if ((s + t) %% 3L == 0L) {
          lo_t <- 2L; hi_t <- 3L
        } else if ((s + t) %% 3L == 1L) {
          lo_t <- 1L; hi_t <- 3L
        } else {
          lo_t <- 1L; hi_t <- 4L
        }
      } else {
        # Final step: exact state or interval
        if (s %% 5L == 0L) {
          lo_t <- 2L; hi_t <- 4L
        } else {
          y_end <- ((s - 1L) %% K) + 1L
          lo_t <- y_end; hi_t <- y_end
        }
      }
      lo_vec <- c(lo_vec, lo_t)
      hi_vec <- c(hi_vec, hi_t)

      srow <- integer(K)
      szrow <- integer(K)
      if (additive) {
        r_base <- add_x_row(c(cov_val, 0, 0))
        if (t == 1L && !is_mixed) {
          first_row[s] <- r_base
          first_z_row[s] <- z_id
        } else {
          for (j in 1:3) {
            srow[j] <- r_base
            szrow[j] <- z_id
          }
        }
      } else {
        if (t == 1L && !is_mixed) {
          first_row[s] <- add_x_row(make_x(cov_val, fp))
          first_z_row[s] <- z_id
        } else {
          for (j in 1:3) {
            # Include a small state-by-cov interaction in non-additive mode
            x_j <- make_x(cov_val + 0.1 * (j - 2), j)
            srow[j] <- add_x_row(x_j)
            szrow[j] <- z_id
          }
        }
      }
      step_rows_list[[length(step_rows_list) + 1L]] <- srow
      step_z_rows_list[[length(step_z_rows_list) + 1L]] <- szrow
      cursor <- cursor + 1L
    }
  }

  x_gap <- do.call(rbind, x_gap_list)
  storage.mode(x_gap) <- "double"
  step_rows <- do.call(rbind, step_rows_list)
  storage.mode(step_rows) <- "integer"
  step_z_rows <- do.call(rbind, step_z_rows_list)
  storage.mode(step_z_rows) <- "integer"

  list(
    K = K, M = M, G = K - 2L, p = p, absorb = absorb,
    x_obs = x_obs, y_obs = as.integer(y_obs), w_obs = w_obs,
    group_obs = as.integer(group_obs), n_groups = n_groups,
    z_obs = z_obs,
    x_gap = x_gap, x_prev = x_prev, z_gap = z_gap,
    stretch_first_row = first_row,
    stretch_first_z_row = first_z_row,
    stretch_first_prev = first_prev,
    stretch_first_step = first_step,
    stretch_n_steps = n_steps,
    stretch_weight = stretch_weight,
    step_lo = as.integer(lo_vec),
    step_hi = as.integer(hi_vec),
    step_rows = step_rows,
    step_z_rows = step_z_rows,
    start_weights = start_weights,
    stretch_start_weight = stretch_sw
  )
}

oracle_po_loglik_total <- function(fx, alpha, beta, cluster_shift = numeric(0),
                                   obs_cluster = integer(0), stretch_cluster = integer(0)) {
  ll <- 0
  if (nrow(fx$x_obs) > 0L) {
    for (i in seq_len(nrow(fx$x_obs))) {
      sh <- if (length(cluster_shift) > 0L) cluster_shift[obs_cluster[i]] else 0
      eta <- sum(fx$x_obs[i, ] * beta) + sh
      ll <- ll + fx$w_obs[i] * log(oracle_cell_prob(alpha, eta, fx$y_obs[i]))
    }
  }
  xp <- if (nrow(fx$x_prev) > 0L) fx$x_prev else NULL
  for (s in seq_along(fx$stretch_first_row)) {
    idx <- fx$stretch_first_step[s] + seq_len(fx$stretch_n_steps[s]) - 1L
    sw_i <- fx$stretch_start_weight[s]
    sw <- if (sw_i > 0L) fx$start_weights[sw_i, ] else NULL
    sh <- if (length(cluster_shift) > 0L) cluster_shift[stretch_cluster[s]] else 0
    ps <- oracle_stretch_prob(
      K = fx$K,
      lo = fx$step_lo[idx],
      hi = fx$step_hi[idx],
      absorb = fx$absorb,
      x_gap = fx$x_gap,
      step_rows = fx$step_rows[idx, , drop = FALSE],
      first_row = fx$stretch_first_row[s],
      first_prev = if (sw_i == 0L) fx$stretch_first_prev[s] else NA_integer_,
      x_prev = xp,
      start_w = sw,
      shift = sh,
      alpha = alpha,
      beta = beta
    )
    ll <- ll + fx$stretch_weight[s] * log(ps)
  }
  ll
}

oracle_nonpo_loglik_total <- function(fx, theta, kmid, q_tot,
                                      term_z_start, term_z_len, term_B_list) {
  p_loc <- fx$p
  beta <- theta[1L + seq_len(p_loc)]
  nonpo <- list(
    theta = theta, beta = beta, kmid = kmid, p_loc = p_loc, q_tot = q_tot,
    term_z_start = term_z_start, term_z_len = term_z_len, term_B_list = term_B_list
  )
  ll <- 0
  if (nrow(fx$x_obs) > 0L) {
    for (i in seq_len(nrow(fx$x_obs))) {
      zr <- if (q_tot > 0L) fx$z_obs[i, ] else numeric(0)
      cuts <- oracle_nonpo_cutpoints(
        theta, fx$K, kmid, p_loc, q_tot, term_z_start, term_z_len, term_B_list, zr
      )
      eta <- sum(fx$x_obs[i, ] * beta)
      ll <- ll + fx$w_obs[i] * log(oracle_cell_prob(cuts, eta, fx$y_obs[i]))
    }
  }
  xp <- if (nrow(fx$x_prev) > 0L) fx$x_prev else NULL
  for (s in seq_along(fx$stretch_first_row)) {
    idx <- fx$stretch_first_step[s] + seq_len(fx$stretch_n_steps[s]) - 1L
    sw_i <- fx$stretch_start_weight[s]
    sw <- if (sw_i > 0L) fx$start_weights[sw_i, ] else NULL
    ps <- oracle_stretch_prob(
      K = fx$K,
      lo = fx$step_lo[idx],
      hi = fx$step_hi[idx],
      absorb = fx$absorb,
      x_gap = fx$x_gap,
      step_rows = fx$step_rows[idx, , drop = FALSE],
      first_row = fx$stretch_first_row[s],
      first_prev = if (sw_i == 0L) fx$stretch_first_prev[s] else NA_integer_,
      x_prev = xp,
      start_w = sw,
      nonpo = nonpo,
      z_gap = fx$z_gap,
      first_z_row = fx$stretch_first_z_row[s],
      step_z_rows = fx$step_z_rows[idx, , drop = FALSE]
    )
    ll <- ll + fx$stretch_weight[s] * log(ps)
  }
  ll
}

# -----------------------------------------------------------------------------
# 1. cpp_path_loglik() vs plain-R expand.grid() oracle + OpenMP 1T == 4T
# -----------------------------------------------------------------------------
test_that("cpp_path_loglik matches plain-R expand.grid oracle on compact CRAN fixture", {
  alpha <- c(1.1, -0.2, -1.4)
  beta <- c(0.45, -0.3, 0.25)
  fx <- make_kernel_fixture(n_obs = 4L, m_stretch = 2L, additive = TRUE)
  cl_shift <- c(0.15, -0.22, 0.08)
  obs_cl <- ((seq_len(nrow(fx$x_obs)) - 1L) %% 3L) + 1L
  str_cl <- ((seq_along(fx$stretch_first_row) - 1L) %% 3L) + 1L

  res <- cpp_path_loglik(
    alpha = alpha, beta = beta,
    x_obs = fx$x_obs, y_obs = fx$y_obs, w_obs = fx$w_obs,
    group_obs = fx$group_obs, n_groups = fx$n_groups,
    x_gap = fx$x_gap, x_prev = fx$x_prev, absorb = fx$absorb,
    stretch_first_row = fx$stretch_first_row,
    stretch_first_prev = fx$stretch_first_prev,
    stretch_first_step = fx$stretch_first_step,
    stretch_n_steps = fx$stretch_n_steps,
    stretch_weight = fx$stretch_weight,
    step_lo = fx$step_lo, step_hi = fx$step_hi, step_rows = fx$step_rows,
    cluster_shift = cl_shift, obs_cluster = obs_cl, stretch_cluster = str_cl,
    start_weights = fx$start_weights,
    stretch_start_weight = fx$stretch_start_weight,
    order = 2L, n_threads = 1L
  )

  ll_ref <- oracle_po_loglik_total(fx, alpha, beta, cl_shift, obs_cl, str_cl)
  expect_lt(abs(res$loglik - ll_ref), 1e-12)
  summed_score <- colSums(res$obs_group_scores) +
    as.numeric(crossprod(fx$stretch_weight, res$stretch_scores))
  expect_lt(max(abs(summed_score - res$score)), 1e-12)
})

test_that("cpp_path_loglik matches plain-R expand.grid oracle for order 0, 1, 2 (general and additive)", {
  skip_on_cran() # Exhaustive finite-difference score & Hessian oracle (> 1s); compact oracle check above runs on CRAN.
  alpha <- c(1.1, -0.2, -1.4)
  beta <- c(0.45, -0.3, 0.25)
  theta <- c(alpha, beta)

  for (additive in c(FALSE, TRUE)) {
    fx <- make_kernel_fixture(n_obs = 10L, m_stretch = 6L, additive = additive)
    cl_shift <- c(0.15, -0.22, 0.08)
    obs_cl <- ((seq_len(nrow(fx$x_obs)) - 1L) %% 3L) + 1L
    str_cl <- ((seq_along(fx$stretch_first_row) - 1L) %% 3L) + 1L

    res <- cpp_path_loglik(
      alpha = alpha, beta = beta,
      x_obs = fx$x_obs, y_obs = fx$y_obs, w_obs = fx$w_obs,
      group_obs = fx$group_obs, n_groups = fx$n_groups,
      x_gap = fx$x_gap, x_prev = fx$x_prev, absorb = fx$absorb,
      stretch_first_row = fx$stretch_first_row,
      stretch_first_prev = fx$stretch_first_prev,
      stretch_first_step = fx$stretch_first_step,
      stretch_n_steps = fx$stretch_n_steps,
      stretch_weight = fx$stretch_weight,
      step_lo = fx$step_lo, step_hi = fx$step_hi, step_rows = fx$step_rows,
      cluster_shift = cl_shift, obs_cluster = obs_cl, stretch_cluster = str_cl,
      start_weights = fx$start_weights,
      stretch_start_weight = fx$stretch_start_weight,
      order = 2L, n_threads = 1L
    )

    ll_ref <- oracle_po_loglik_total(fx, alpha, beta, cl_shift, obs_cl, str_cl)
    expect_lt(abs(res$loglik - ll_ref), 1e-12)

    fd_score <- oracle_fd_grad(
      function(th) oracle_po_loglik_total(fx, th[1:3], th[4:6], cl_shift, obs_cl, str_cl),
      theta
    )
    expect_lt(max(abs(res$score - fd_score)), 1e-8)

    # Group + weighted stretch scores sum exactly to total score
    summed_score <- colSums(res$obs_group_scores) +
      as.numeric(crossprod(fx$stretch_weight, res$stretch_scores))
    expect_lt(max(abs(summed_score - res$score)), 1e-12)

    # Exact Hessian matches central FD of exact score
    score_fn <- function(th) {
      cpp_path_loglik(
        alpha = th[1:3], beta = th[4:6],
        x_obs = fx$x_obs, y_obs = fx$y_obs, w_obs = fx$w_obs,
        group_obs = fx$group_obs, n_groups = fx$n_groups,
        x_gap = fx$x_gap, x_prev = fx$x_prev, absorb = fx$absorb,
        stretch_first_row = fx$stretch_first_row,
        stretch_first_prev = fx$stretch_first_prev,
        stretch_first_step = fx$stretch_first_step,
        stretch_n_steps = fx$stretch_n_steps,
        stretch_weight = fx$stretch_weight,
        step_lo = fx$step_lo, step_hi = fx$step_hi, step_rows = fx$step_rows,
        cluster_shift = cl_shift, obs_cluster = obs_cl, stretch_cluster = str_cl,
        start_weights = fx$start_weights,
        stretch_start_weight = fx$stretch_start_weight,
        order = 1L, n_threads = 1L
      )$score
    }
    fd_hess <- oracle_fd_hess_from_grad(score_fn, theta)
    expect_lt(max(abs(res$hessian - fd_hess)), 1e-7)

    # Cluster shift scores match FD wrt cluster_shift
    fd_cl <- oracle_fd_grad(
      function(cs) oracle_po_loglik_total(fx, alpha, beta, cs, obs_cl, str_cl),
      cl_shift
    )
    expect_lt(max(abs(res$cluster_scores - fd_cl)), 1e-8)
  }
})

test_that("cpp_path_loglik is bit-exact across 1T vs 4T OpenMP", {
  # n_obs = 600 (>= 512 -> 4 chunks), m = 100 (>= 64 -> 4 chunks)
  fx <- make_kernel_fixture(n_obs = 600L, m_stretch = 100L, additive = TRUE)
  alpha <- c(1.2, -0.1, -1.3)
  beta <- c(0.35, -0.25, 0.4)

  run_t <- function(nt) {
    cpp_path_loglik(
      alpha = alpha, beta = beta,
      x_obs = fx$x_obs, y_obs = fx$y_obs, w_obs = fx$w_obs,
      group_obs = fx$group_obs, n_groups = fx$n_groups,
      x_gap = fx$x_gap, x_prev = fx$x_prev, absorb = fx$absorb,
      stretch_first_row = fx$stretch_first_row,
      stretch_first_prev = fx$stretch_first_prev,
      stretch_first_step = fx$stretch_first_step,
      stretch_n_steps = fx$stretch_n_steps,
      stretch_weight = fx$stretch_weight,
      step_lo = fx$step_lo, step_hi = fx$step_hi, step_rows = fx$step_rows,
      cluster_shift = numeric(0), obs_cluster = integer(0), stretch_cluster = integer(0),
      start_weights = fx$start_weights,
      stretch_start_weight = fx$stretch_start_weight,
      order = 2L, n_threads = nt
    )
  }
  r1 <- run_t(1L)
  r4 <- run_t(4L)
  expect_identical(r1$loglik, r4$loglik)
  expect_identical(r1$stretch_loglik, r4$stretch_loglik)
  expect_identical(r1$score, r4$score)
  expect_identical(r1$obs_group_scores, r4$obs_group_scores)
  expect_identical(r1$stretch_scores, r4$stretch_scores)
  expect_identical(r1$hessian, r4$hessian)
})

# -----------------------------------------------------------------------------
# 2. cpp_mostr_path_fit() vs stats::optim() on plain-R oracle
# -----------------------------------------------------------------------------
test_that("cpp_mostr_path_fit matches stats::optim on plain-R oracle (unpenalized, penalized, n_obs = 0)", {
  skip_on_cran() # Slow stats::optim() oracle comparison (> 0.3s); fast kernel checks run on CRAN.
  fx <- make_kernel_fixture(n_obs = 10L, m_stretch = 4L, additive = FALSE, max_len = 2L)
  th0 <- c(1.0, 0.0, -1.0, 0.0, 0.0, 0.0)

  # Unpenalized fit
  fit_unpen <- cpp_mostr_path_fit(
    theta_init = th0, thresholds = fx$M,
    x_obs = fx$x_obs, y_obs = fx$y_obs, w_obs = fx$w_obs,
    group_obs = fx$group_obs, n_groups = fx$n_groups,
    x_gap = fx$x_gap, x_prev = fx$x_prev, absorb = fx$absorb,
    stretch_first_row = fx$stretch_first_row,
    stretch_first_prev = fx$stretch_first_prev,
    stretch_first_step = fx$stretch_first_step,
    stretch_n_steps = fx$stretch_n_steps,
    stretch_weight = fx$stretch_weight,
    step_lo = fx$step_lo, step_hi = fx$step_hi, step_rows = fx$step_rows,
    start_weights = fx$start_weights,
    stretch_start_weight = fx$stretch_start_weight,
    penalty_matrix = matrix(0, 0L, 0L),
    maxit = 60L, tol = 1e-10, n_threads = 1L
  )
  expect_true(fit_unpen$converged)
  expect_lt(max(abs(fit_unpen$score)), 1e-9)

  obj_unpen <- function(th) {
    if (any(diff(th[1:3]) >= 0)) return(1e12)
    -oracle_po_loglik_total(fx, th[1:3], th[4:6])
  }
  expect_lt(max(abs(oracle_fd_grad(obj_unpen, fit_unpen$theta, eps = 1e-5))), 1e-8)
  opt_unpen <- stats::optim(
    fit_unpen$theta + 0.02,
    fn = obj_unpen,
    gr = function(th) oracle_fd_grad(obj_unpen, th, eps = 1e-5),
    method = "BFGS",
    control = list(reltol = 1e-15, abstol = 1e-15, maxit = 100L)
  )
  expect_lt(max(abs(fit_unpen$theta - opt_unpen$par)), 1e-7)
  expect_lt(abs(fit_unpen$loglik - (-opt_unpen$value)), 1e-10)

  # Penalized fit with quadratic slope penalty matrix
  P_pen <- matrix(c(2.0, 0.3, -0.1, 0.3, 1.5, 0.2, -0.1, 0.2, 1.2), 3L, 3L)
  fit_pen <- cpp_mostr_path_fit(
    theta_init = th0, thresholds = fx$M,
    x_obs = fx$x_obs, y_obs = fx$y_obs, w_obs = fx$w_obs,
    group_obs = fx$group_obs, n_groups = fx$n_groups,
    x_gap = fx$x_gap, x_prev = fx$x_prev, absorb = fx$absorb,
    stretch_first_row = fx$stretch_first_row,
    stretch_first_prev = fx$stretch_first_prev,
    stretch_first_step = fx$stretch_first_step,
    stretch_n_steps = fx$stretch_n_steps,
    stretch_weight = fx$stretch_weight,
    step_lo = fx$step_lo, step_hi = fx$step_hi, step_rows = fx$step_rows,
    start_weights = fx$start_weights,
    stretch_start_weight = fx$stretch_start_weight,
    penalty_matrix = P_pen,
    maxit = 60L, tol = 1e-10, n_threads = 1L
  )
  expect_true(fit_pen$converged)
  expect_lt(max(abs(fit_pen$score)), 1e-9)

  obj_pen <- function(th) {
    if (any(diff(th[1:3]) >= 0)) return(1e12)
    b <- th[4:6]
    -oracle_po_loglik_total(fx, th[1:3], b) + 0.5 * sum(b * as.numeric(P_pen %*% b))
  }
  expect_lt(max(abs(oracle_fd_grad(obj_pen, fit_pen$theta, eps = 1e-5))), 1e-8)
  opt_pen <- stats::optim(
    fit_pen$theta + 0.02,
    fn = obj_pen,
    gr = function(th) oracle_fd_grad(obj_pen, th, eps = 1e-5),
    method = "BFGS",
    control = list(reltol = 1e-15, abstol = 1e-15, maxit = 100L)
  )
  expect_lt(max(abs(fit_pen$theta - opt_pen$par)), 1e-7)
  expect_lt(abs(fit_pen$penalized_loglik - (-opt_pen$value)), 1e-10)

  # All-stretch irregular data with n_obs == 0
  fx0 <- make_kernel_fixture(n_obs = 0L, m_stretch = 6L, additive = TRUE, max_len = 2L)
  fit0 <- cpp_mostr_path_fit(
    theta_init = th0, thresholds = fx0$M,
    x_obs = fx0$x_obs, y_obs = fx0$y_obs, w_obs = fx0$w_obs,
    group_obs = fx0$group_obs, n_groups = fx0$n_groups,
    x_gap = fx0$x_gap, x_prev = fx0$x_prev, absorb = fx0$absorb,
    stretch_first_row = fx0$stretch_first_row,
    stretch_first_prev = fx0$stretch_first_prev,
    stretch_first_step = fx0$stretch_first_step,
    stretch_n_steps = fx0$stretch_n_steps,
    stretch_weight = fx0$stretch_weight,
    step_lo = fx0$step_lo, step_hi = fx0$step_hi, step_rows = fx0$step_rows,
    start_weights = fx0$start_weights,
    stretch_start_weight = fx0$stretch_start_weight,
    penalty_matrix = diag(0.5, 3L),
    maxit = 60L, tol = 1e-10, n_threads = 1L
  )
  expect_true(fit0$converged)
  obj0 <- function(th) {
    if (any(diff(th[1:3]) >= 0)) return(1e12)
    b <- th[4:6]
    -oracle_po_loglik_total(fx0, th[1:3], b) + 0.25 * sum(b^2)
  }
  expect_lt(max(abs(oracle_fd_grad(obj0, fit0$theta, eps = 1e-5))), 1e-8)
  opt0 <- stats::optim(
    fit0$theta + 0.02,
    fn = obj0,
    gr = function(th) oracle_fd_grad(obj0, th, eps = 1e-5),
    method = "BFGS",
    control = list(reltol = 1e-15, abstol = 1e-15, maxit = 100L)
  )
  expect_lt(max(abs(fit0$theta - opt0$par)), 1e-7)
})

# -----------------------------------------------------------------------------
# 3. cpp_mostr_nonpo_path_eval() & cpp_mostr_nonpo_path_fit()
#    Both s()-only (q_tot == 0) AND general non_po (q_tot > 0), including n_obs == 0
# -----------------------------------------------------------------------------
test_that("cpp_mostr_nonpo_path_eval matches plain-R oracle (s()-only and general non_po, n_obs >= 0)", {
  skip_on_cran() # Slow finite-difference oracle (> 0.3s); fast kernel checks run on CRAN.
  kmid <- 2L
  B1 <- matrix(c(1, 0, 0, 1), nrow = 2L, ncol = 2L)
  B2 <- matrix(c(1, -1), nrow = 2L, ncol = 1L)

  for (mode in c("s_only", "nonpo", "s_only_nobs0", "nonpo_nobs0")) {
    is_npo <- grepl("^nonpo", mode)
    n_obs <- if (grepl("nobs0$", mode)) 0L else 10L
    fx <- make_kernel_fixture(n_obs = n_obs, m_stretch = 8L, additive = !is_npo)

    q_tot <- if (is_npo) 2L else 0L
    Z_obs <- if (is_npo) fx$z_obs else matrix(0, n_obs, 0L)
    term_z_start <- if (is_npo) c(0L, 1L) else integer()
    term_z_len <- if (is_npo) c(1L, 1L) else integer()
    term_B_list <- if (is_npo) list(B1, B2) else list()
    theta <- if (is_npo) {
      c(-0.15, 0.4, -0.3, 0.25, 0.2, -0.1, 0.18, -0.12, 0.22)
    } else {
      c(-0.15, 0.4, -0.3, 0.25, 0.2, -0.1)
    }
    P <- length(theta)
    S_list <- list(list(idx = c(1L, 2L), S = diag(2L)))
    sp <- 0.8

    n_pat_tot <- 4L
    pat_id <- if (n_obs > 0L) as.integer((seq_len(n_obs) - 1L) %% n_pat_tot) else integer()
    stretch_pat_id <- as.integer((seq_along(fx$stretch_first_row) - 1L) %% n_pat_tot)

    path_data <- list(
      x_gap = fx$x_gap,
      x_prev = fx$x_prev,
      z_gap = if (is_npo) fx$z_gap else matrix(0, 0L, 0L),
      absorb = fx$absorb,
      stretch_first_row = fx$stretch_first_row,
      stretch_first_z_row = if (is_npo) fx$stretch_first_z_row else integer(),
      stretch_first_prev = fx$stretch_first_prev,
      stretch_first_step = fx$stretch_first_step,
      stretch_n_steps = fx$stretch_n_steps,
      stretch_weight = fx$stretch_weight,
      stretch_pat_id = stretch_pat_id,
      n_pat_total = n_pat_tot,
      step_lo = fx$step_lo,
      step_hi = fx$step_hi,
      step_rows = fx$step_rows,
      step_z_rows = if (is_npo) fx$step_z_rows else matrix(0L, 0L, 0L),
      start_weights = fx$start_weights,
      stretch_start_weight = fx$stretch_start_weight
    )

    ev <- cpp_mostr_nonpo_path_eval(
      X_loc = fx$x_obs, Z_npo = Z_obs, y = as.integer(fx$y_obs - 1L),
      K = fx$K, kmid = kmid, weights = fx$w_obs, pat_id = pat_id,
      term_z_start = term_z_start, term_z_len = term_z_len, term_B_list = term_B_list,
      S_list = S_list, sp = sp, path_data = path_data, theta = theta,
      need_hess = TRUE, compute_J_cluster = TRUE, n_threads = 1L
    )
    expect_true(ev$ok)

    ll_ref <- oracle_nonpo_loglik_total(
      fx, theta, kmid, q_tot, term_z_start, term_z_len, term_B_list
    )
    expect_lt(abs(ev$ll - ll_ref), 1e-12)

    fd_grad <- oracle_fd_grad(
      function(th) -oracle_nonpo_loglik_total(
        fx, th, kmid, q_tot, term_z_start, term_z_len, term_B_list
      ),
      theta
    )
    expect_lt(max(abs(ev$grad_nll - fd_grad)), 1e-8)

    grad_fn <- function(th) {
      cpp_mostr_nonpo_path_eval(
        X_loc = fx$x_obs, Z_npo = Z_obs, y = as.integer(fx$y_obs - 1L),
        K = fx$K, kmid = kmid, weights = fx$w_obs, pat_id = pat_id,
        term_z_start = term_z_start, term_z_len = term_z_len, term_B_list = term_B_list,
        S_list = S_list, sp = sp, path_data = path_data, theta = th,
        need_hess = FALSE, compute_J_cluster = FALSE, n_threads = 1L
      )$grad_nll
    }
    fd_hess <- oracle_fd_hess_from_grad(grad_fn, theta)
    expect_lt(max(abs(ev$H_nll - fd_hess)), 1e-7)

    # Verify J_cluster against manual patient-by-patient NLL scores + penalty share
    pen_grad <- ev$grad_pen - ev$grad_nll
    J_ref <- matrix(0, P, P)
    n_act <- 0L
    pat_scores <- vector("list", n_pat_tot)
    for (c0 in seq_len(n_pat_tot) - 1L) {
      w_obs_c <- if (n_obs > 0L) as.numeric(ifelse(pat_id == c0, fx$w_obs, 0)) else numeric(0)
      w_str_c <- as.numeric(ifelse(stretch_pat_id == c0, fx$stretch_weight, 0))
      if (sum(w_obs_c) + sum(w_str_c) == 0) next
      n_act <- n_act + 1L
      pd_c <- path_data
      pd_c$stretch_weight <- w_str_c
      ev_c <- cpp_mostr_nonpo_path_eval(
        X_loc = fx$x_obs, Z_npo = Z_obs, y = as.integer(fx$y_obs - 1L),
        K = fx$K, kmid = kmid, weights = w_obs_c, pat_id = pat_id,
        term_z_start = term_z_start, term_z_len = term_z_len, term_B_list = term_B_list,
        S_list = S_list, sp = sp, path_data = pd_c, theta = theta,
        need_hess = FALSE, compute_J_cluster = FALSE, n_threads = 1L
      )
      pat_scores[[n_act]] <- ev_c$grad_nll
    }
    for (k in seq_len(n_act)) {
      sc_k <- pat_scores[[k]] + pen_grad / n_act
      J_ref <- J_ref + tcrossprod(sc_k)
    }
    expect_lt(max(abs(ev$J_cluster - J_ref)), 1e-11)
  }
})

test_that("cpp_mostr_nonpo_path_eval is bit-exact 1T == 4T and REML fit matches oracle optim", {
  skip_on_cran() # Slow REML + stats::optim() oracle (> 0.3s); fast kernel checks run on CRAN.
  # 1T == 4T bit-exactness with m = 80 stretches (>= 64 -> 4 chunks)
  fx_big <- make_kernel_fixture(n_obs = 600L, m_stretch = 80L, additive = FALSE)
  kmid <- 2L
  B1 <- matrix(c(1, 0, 0, 1), nrow = 2L, ncol = 2L)
  B2 <- matrix(c(1, -1), nrow = 2L, ncol = 1L)
  term_z_start <- c(0L, 1L)
  term_z_len <- c(1L, 1L)
  term_B_list <- list(B1, B2)
  theta_big <- c(-0.1, 0.3, -0.25, 0.2, 0.15, -0.1, 0.1, -0.05, 0.08)
  S_list <- list(
    list(idx = c(1L, 2L), S = diag(2L)),
    list(idx = c(6L, 7L, 8L), S = diag(3L))
  )
  pat_id_big <- as.integer((seq_len(nrow(fx_big$x_obs)) - 1L) %% 300L)
  str_pat_big <- as.integer((seq_along(fx_big$stretch_first_row) - 1L) %% 300L)
  pd_big <- list(
    x_gap = fx_big$x_gap, x_prev = fx_big$x_prev, z_gap = fx_big$z_gap,
    absorb = fx_big$absorb,
    stretch_first_row = fx_big$stretch_first_row,
    stretch_first_z_row = fx_big$stretch_first_z_row,
    stretch_first_prev = fx_big$stretch_first_prev,
    stretch_first_step = fx_big$stretch_first_step,
    stretch_n_steps = fx_big$stretch_n_steps,
    stretch_weight = fx_big$stretch_weight,
    stretch_pat_id = str_pat_big, n_pat_total = 300L,
    step_lo = fx_big$step_lo, step_hi = fx_big$step_hi,
    step_rows = fx_big$step_rows, step_z_rows = fx_big$step_z_rows,
    start_weights = fx_big$start_weights,
    stretch_start_weight = fx_big$stretch_start_weight
  )

  e1 <- cpp_mostr_nonpo_path_eval(
    X_loc = fx_big$x_obs, Z_npo = fx_big$z_obs, y = as.integer(fx_big$y_obs - 1L),
    K = fx_big$K, kmid = kmid, weights = fx_big$w_obs, pat_id = pat_id_big,
    term_z_start = term_z_start, term_z_len = term_z_len, term_B_list = term_B_list,
    S_list = S_list, sp = c(1.0, 2.0), path_data = pd_big, theta = theta_big,
    need_hess = TRUE, compute_J_cluster = TRUE, n_threads = 1L
  )
  e4 <- cpp_mostr_nonpo_path_eval(
    X_loc = fx_big$x_obs, Z_npo = fx_big$z_obs, y = as.integer(fx_big$y_obs - 1L),
    K = fx_big$K, kmid = kmid, weights = fx_big$w_obs, pat_id = pat_id_big,
    term_z_start = term_z_start, term_z_len = term_z_len, term_B_list = term_B_list,
    S_list = S_list, sp = c(1.0, 2.0), path_data = pd_big, theta = theta_big,
    need_hess = TRUE, compute_J_cluster = TRUE, n_threads = 4L
  )
  expect_identical(e1$ll, e4$ll)
  expect_identical(e1$grad_nll, e4$grad_nll)
  expect_identical(e1$H_nll, e4$H_nll)
  expect_identical(e1$J_cluster, e4$J_cluster)

  # End-to-end REML fit on small deterministic dataset vs optim() on plain-R oracle
  fx_sm <- make_kernel_fixture(n_obs = 10L, m_stretch = 4L, additive = FALSE, max_len = 2L)
  pd_sm <- list(
    x_gap = fx_sm$x_gap, x_prev = fx_sm$x_prev, z_gap = fx_sm$z_gap,
    absorb = fx_sm$absorb,
    stretch_first_row = fx_sm$stretch_first_row,
    stretch_first_z_row = fx_sm$stretch_first_z_row,
    stretch_first_prev = fx_sm$stretch_first_prev,
    stretch_first_step = fx_sm$stretch_first_step,
    stretch_n_steps = fx_sm$stretch_n_steps,
    stretch_weight = fx_sm$stretch_weight,
    stretch_pat_id = integer(), n_pat_total = 0L,
    step_lo = fx_sm$step_lo, step_hi = fx_sm$step_hi,
    step_rows = fx_sm$step_rows, step_z_rows = fx_sm$step_z_rows,
    start_weights = fx_sm$start_weights,
    stretch_start_weight = fx_sm$stretch_start_weight
  )
  fit_reml <- cpp_mostr_nonpo_path_fit(
    X_loc = fx_sm$x_obs, Z_npo = fx_sm$z_obs, y = as.integer(fx_sm$y_obs - 1L),
    K = fx_sm$K, kmid = kmid, weights = fx_sm$w_obs, pat_id = integer(),
    term_z_start = term_z_start, term_z_len = term_z_len, term_B_list = term_B_list,
    S_list = S_list, sp_init = c(1.0, 1.0), sp_fixed_mask = c(FALSE, FALSE),
    use_quasi_reml = FALSE, theta_init = numeric(),
    maxit = 60L, gtol = 1e-9, max_outer = 40L, reml_tol = 1e-6,
    compute_vcov = TRUE, compute_uncond_vcov = TRUE,
    path_data = pd_sm, n_threads = 1L
  )
  expect_true(fit_reml$converged)
  expect_false(fit_reml$fail)
  expect_lt(max(abs(fit_reml$grad)), 1e-7)

  # Verify inner penalized optimum AND Laplace REML value at converged sp
  # directly against the plain-R expand.grid() oracle!
  sp_hat <- fit_reml$sp
  obj_reml_inner <- function(th) {
    ll <- oracle_nonpo_loglik_total(
      fx_sm, th, kmid, 2L, term_z_start, term_z_len, term_B_list
    )
    pen <- 0.5 * sp_hat[1L] * sum(th[2:3]^2) + 0.5 * sp_hat[2L] * sum(th[7:9]^2)
    -ll + pen
  }
  expect_lt(max(abs(oracle_fd_grad(obj_reml_inner, fit_reml$theta, eps = 1e-5))), 1e-7)
  opt_inner <- stats::optim(
    fit_reml$theta + 0.02,
    fn = obj_reml_inner,
    gr = function(th) oracle_fd_grad(obj_reml_inner, th, eps = 1e-5),
    method = "BFGS",
    control = list(reltol = 1e-15, abstol = 1e-15, maxit = 100L)
  )
  expect_lt(max(abs(fit_reml$theta - opt_inner$par)), 1e-6)
  expect_lt(abs(fit_reml$nll_pen - opt_inner$value), 1e-9)

  # Independent REML criterion check: nll_pen + 0.5*log|H_pen| - 0.5*log+|P|
  logdet_H <- as.numeric(determinant(fit_reml$H_pen, logarithm = TRUE)$modulus)
  logdet_P <- 2 * log(sp_hat[1L]) + 3 * log(sp_hat[2L])
  reml_oracle <- opt_inner$value + 0.5 * logdet_H - 0.5 * logdet_P
  expect_lt(abs(fit_reml$reml - reml_oracle), 1e-9)

  # Also verify s()-only (q_tot == 0) REML fit with n_obs == 0 & quasi-REML
  fx_s0 <- make_kernel_fixture(n_obs = 0L, m_stretch = 10L, additive = TRUE)
  pd_s0 <- list(
    x_gap = fx_s0$x_gap, x_prev = fx_s0$x_prev, z_gap = matrix(0, 0L, 0L),
    absorb = fx_s0$absorb,
    stretch_first_row = fx_s0$stretch_first_row,
    stretch_first_z_row = integer(),
    stretch_first_prev = fx_s0$stretch_first_prev,
    stretch_first_step = fx_s0$stretch_first_step,
    stretch_n_steps = fx_s0$stretch_n_steps,
    stretch_weight = fx_s0$stretch_weight,
    stretch_pat_id = as.integer((seq_len(10L) - 1L) %% 5L),
    n_pat_total = 5L,
    step_lo = fx_s0$step_lo, step_hi = fx_s0$step_hi,
    step_rows = fx_s0$step_rows, step_z_rows = matrix(0L, 0L, 0L),
    start_weights = fx_s0$start_weights,
    stretch_start_weight = fx_s0$stretch_start_weight
  )
  fit_s0 <- cpp_mostr_nonpo_path_fit(
    X_loc = fx_s0$x_obs, Z_npo = matrix(0, 0L, 0L), y = integer(),
    K = fx_s0$K, kmid = kmid, weights = numeric(), pat_id = integer(),
    term_z_start = integer(), term_z_len = integer(), term_B_list = list(),
    S_list = list(list(idx = c(1L, 2L), S = diag(2L))),
    sp_init = 1.0, sp_fixed_mask = FALSE,
    use_quasi_reml = TRUE, theta_init = numeric(),
    maxit = 60L, gtol = 1e-9, max_outer = 40L, reml_tol = 1e-6,
    compute_vcov = TRUE, compute_uncond_vcov = TRUE,
    path_data = pd_s0, n_threads = 1L
  )
  expect_true(fit_s0$converged)
  expect_false(fit_s0$fail)
  expect_lt(max(abs(fit_s0$grad)), 1e-7)
  expect_true(all(is.finite(fit_s0$V_hyb)))
})

# -----------------------------------------------------------------------------
# 4. cpp_path_start_weights_batch() vs plain-R expand.grid() Bayes rule
# -----------------------------------------------------------------------------
test_that("cpp_path_start_weights_batch matches plain-R Bayes rule (PO & non-PO, fixed & per-draw prior, RE offsets)", {
  fx <- make_kernel_fixture(n_obs = 0L, m_stretch = 6L, additive = FALSE)
  # Pick the 3 mixed-start stretches (indices 2, 4, 6) + one trimmed (0-step) profile
  mix_s <- c(2L, 4L, 6L)
  U_miss <- 4L
  start_state_idx <- c(1L, 2L, 3L)
  S <- length(start_state_idx)
  fstep <- c(fx$stretch_first_step[mix_s], 1L)
  nstep <- c(fx$stretch_n_steps[mix_s], 0L)
  D <- 4L

  w_prior_fixed <- matrix(
    c(0.5, 0.3, 0.2,  0.2, 0.5, 0.3,  0.4, 0.4, 0.2,  0.1, 0.6, 0.3),
    nrow = S * U_miss, ncol = 1L
  )
  w_prior_draws <- vapply(
    seq_len(D),
    function(d) {
      raw <- as.numeric(w_prior_fixed) + 0.05 * sin(seq_len(S * U_miss) + d)
      raw <- pmax(raw, 0.05)
      for (u in seq_len(U_miss)) {
        idx <- (u - 1L) * S + seq_len(S)
        raw[idx] <- raw[idx] / sum(raw[idx])
      }
      raw
    },
    numeric(S * U_miss)
  )
  re_mat <- matrix(sin(seq_len(U_miss * D) * 0.6) * 0.4, nrow = U_miss, ncol = D)

  # --- Case A: Pure PO ---
  theta_po <- cbind(
    c(1.1, -0.2, -1.4, 0.4, -0.3, 0.2),
    c(0.9, -0.1, -1.2, -0.2, 0.5, 0.1),
    c(1.4, 0.1, -1.0, 0.1, -0.1, -0.3),
    c(0.7, -0.4, -1.6, 0.3, 0.2, 0.4)
  )

  for (use_per_draw in c(FALSE, TRUE)) {
    for (use_re in c(FALSE, TRUE)) {
      w_in <- if (use_per_draw) w_prior_draws else w_prior_fixed
      re_in <- if (use_re) re_mat else matrix(0, 0L, 0L)

      v1 <- cpp_path_start_weights_batch(
        theta_draws = theta_po, is_nonpo = FALSE, K = fx$K, kmid = 2L,
        term_z_start = integer(), term_z_len = integer(), term_B_list = list(),
        x_gap = fx$x_gap, x_prev = fx$x_prev, z_npo_gap = matrix(0, 0L, 0L),
        absorb = fx$absorb, start_state_idx = start_state_idx,
        stretch_first_step = as.integer(fstep), stretch_n_steps = as.integer(nstep),
        step_lo = fx$step_lo, step_hi = fx$step_hi,
        step_rows = fx$step_rows, step_z_rows = matrix(0L, 0L, 0L),
        w_prior_mat = w_in, re_offsets = re_in, n_threads = 1L
      )
      v4 <- cpp_path_start_weights_batch(
        theta_draws = theta_po, is_nonpo = FALSE, K = fx$K, kmid = 2L,
        term_z_start = integer(), term_z_len = integer(), term_B_list = list(),
        x_gap = fx$x_gap, x_prev = fx$x_prev, z_npo_gap = matrix(0, 0L, 0L),
        absorb = fx$absorb, start_state_idx = start_state_idx,
        stretch_first_step = as.integer(fstep), stretch_n_steps = as.integer(nstep),
        step_lo = fx$step_lo, step_hi = fx$step_hi,
        step_rows = fx$step_rows, step_z_rows = matrix(0L, 0L, 0L),
        w_prior_mat = w_in, re_offsets = re_in, n_threads = 4L
      )
      expect_identical(v1, v4)

      # Compare against plain-R expand.grid() Bayes rule
      v_ref <- matrix(0, nrow = S * U_miss, ncol = D)
      for (d in seq_len(D)) {
        alpha_d <- theta_po[1:3, d]
        beta_d <- theta_po[4:6, d]
        w_col <- w_in[, if (use_per_draw) d else 1L]
        for (u in seq_len(U_miss)) {
          idx_u <- (u - 1L) * S + seq_len(S)
          pw <- w_col[idx_u]
          if (nstep[u] == 0L) {
            v_ref[idx_u, d] <- pw / sum(pw)
          } else {
            sh <- if (use_re) re_mat[u, d] else 0
            st_idx <- fstep[u] + seq_len(nstep[u]) - 1L
            Ls <- vapply(
              start_state_idx,
              function(j0) {
                oracle_stretch_prob(
                  K = fx$K, lo = fx$step_lo[st_idx], hi = fx$step_hi[st_idx],
                  absorb = fx$absorb, x_gap = fx$x_gap,
                  step_rows = fx$step_rows[st_idx, , drop = FALSE],
                  first_row = fx$step_rows[st_idx[1L], j0],
                  first_prev = j0, shift = sh, alpha = alpha_d, beta = beta_d
                )
              },
              numeric(1)
            )
            num <- pw * Ls
            v_ref[idx_u, d] <- num / sum(num)
          }
        }
      }
      expect_lt(max(abs(v1 - v_ref)), 1e-13)
    }
  }

  # --- Case B: Log-spacing non_po (q_tot = 2) ---
  kmid <- 2L
  B1 <- matrix(c(1, 0, 0, 1), nrow = 2L, ncol = 2L)
  B2 <- matrix(c(1, -1), nrow = 2L, ncol = 1L)
  term_z_start <- c(0L, 1L)
  term_z_len <- c(1L, 1L)
  term_B_list <- list(B1, B2)
  theta_npo <- cbind(
    c(-0.15, 0.4, -0.3, 0.25, 0.2, -0.1, 0.18, -0.12, 0.22),
    c(0.10, -0.2, 0.35, -0.1, -0.1, 0.25, -0.15, 0.20, -0.08),
    c(-0.30, 0.15, 0.10, 0.4, 0.3, 0.05, 0.05, -0.25, 0.14),
    c(0.25, -0.35, -0.15, 0.1, 0.0, -0.2, 0.22, 0.10, -0.18)
  )

  v_npo <- cpp_path_start_weights_batch(
    theta_draws = theta_npo, is_nonpo = TRUE, K = fx$K, kmid = kmid,
    term_z_start = term_z_start, term_z_len = term_z_len, term_B_list = term_B_list,
    x_gap = fx$x_gap, x_prev = fx$x_prev, z_npo_gap = fx$z_gap,
    absorb = fx$absorb, start_state_idx = start_state_idx,
    stretch_first_step = as.integer(fstep), stretch_n_steps = as.integer(nstep),
    step_lo = fx$step_lo, step_hi = fx$step_hi,
    step_rows = fx$step_rows, step_z_rows = fx$step_z_rows,
    w_prior_mat = w_prior_draws, re_offsets = re_mat, n_threads = 1L
  )
  v_npo_ref <- matrix(0, nrow = S * U_miss, ncol = D)
  for (d in seq_len(D)) {
    th_d <- theta_npo[, d]
    nonpo_d <- list(
      theta = th_d, beta = th_d[2:4], kmid = kmid, p_loc = 3L, q_tot = 2L,
      term_z_start = term_z_start, term_z_len = term_z_len, term_B_list = term_B_list
    )
    for (u in seq_len(U_miss)) {
      idx_u <- (u - 1L) * S + seq_len(S)
      pw <- w_prior_draws[idx_u, d]
      if (nstep[u] == 0L) {
        v_npo_ref[idx_u, d] <- pw / sum(pw)
      } else {
        st_idx <- fstep[u] + seq_len(nstep[u]) - 1L
        Ls <- vapply(
          start_state_idx,
          function(j0) {
            oracle_stretch_prob(
              K = fx$K, lo = fx$step_lo[st_idx], hi = fx$step_hi[st_idx],
              absorb = fx$absorb, x_gap = fx$x_gap,
              step_rows = fx$step_rows[st_idx, , drop = FALSE],
              first_row = fx$step_rows[st_idx[1L], j0],
              first_prev = j0, shift = re_mat[u, d],
              nonpo = nonpo_d, z_gap = fx$z_gap,
              first_z_row = fx$step_z_rows[st_idx[1L], j0],
              step_z_rows = fx$step_z_rows[st_idx, , drop = FALSE]
            )
          },
          numeric(1)
        )
        num <- pw * Ls
        v_npo_ref[idx_u, d] <- num / sum(num)
      }
    }
  }
  expect_lt(max(abs(v_npo - v_npo_ref)), 1e-13)
})

# -----------------------------------------------------------------------------
# 5. Zero-expansion mixed-start p0_weights in cpp_run_sop_nonpo_batch() and
#    cpp_run_sop_factorized_batch() (all 4 output modes + tb_rt baseline anchor)
# -----------------------------------------------------------------------------
test_that("zero-expansion p0_weights matches explicit S-row expansion in cpp_run_sop_nonpo_batch", {
  K <- 4L; M <- 3L; G_gap <- 2L; kmid <- 2L
  T_vis <- 4L; O <- 3L; non_absorb <- 1:3; absorb <- 4L
  U_base <- 5L; n_cf <- 2L; U <- U_base * n_cf
  p_loc <- 4L # (tx, age, prev2, prev3)
  q_tot <- 2L # (tx, prev2)
  B1 <- matrix(c(1, 0, 0, 1), 2L, 2L)
  B2 <- matrix(c(1, -1), 2L, 1L)
  term_z_start <- c(0L, 1L); term_z_len <- c(1L, 1L); term_B_list <- list(B1, B2)
  D <- 3L
  theta_draws <- cbind(
    c(-0.1, 0.35, -0.25, 0.5, 0.9, 0.15, -0.1, 0.12, -0.08, 0.15),
    c(0.05, -0.15, 0.2, 0.4, 0.8, -0.05, 0.2, -0.1, 0.14, -0.06),
    c(-0.2, 0.25, -0.1, 0.6, 1.1, 0.1, 0.05, 0.08, -0.12, 0.1)
  )

  # Base profiles: 1, 3, 5 known start; 2, 4 missing start across both arms (cf=0,1)
  age_base <- c(-0.8, -0.2, 0.3, 0.7, 1.1)
  start_base <- c(1L, NA_integer_, 2L, NA_integer_, 3L)
  tx_u <- rep(c(0, 1), each = U_base)
  age_u <- rep(age_base, times = n_cf)
  start_u <- rep(start_base, times = n_cf)

  start_state_idx <- c(1L, 2L, 3L)
  S <- length(start_state_idx)
  miss_u_idx <- which(is.na(start_u))
  U_miss <- length(miss_u_idx)

  make_row_x <- function(tx, age, prev_st) {
    c(tx, age, as.numeric(prev_st == 2L), as.numeric(prev_st == 3L))
  }
  make_row_z <- function(tx, prev_st) {
    c(tx, as.numeric(prev_st == 2L))
  }

  # Known-start initial matrices (dummy prev=1 for missing-start rows, overridden by mix)
  X_loc_init <- t(vapply(seq_len(U), function(u) {
    make_row_x(tx_u[u], age_u[u], if (is.na(start_u[u])) 1L else start_u[u])
  }, numeric(p_loc)))
  Z_npo_init <- t(vapply(seq_len(U), function(u) {
    make_row_z(tx_u[u], if (is.na(start_u[u])) 1L else start_u[u])
  }, numeric(q_tot)))

  # Mixed-start compact matrices [S * U_miss x ...]
  X_loc_init_mix <- matrix(0, S * U_miss, p_loc)
  Z_npo_init_mix <- matrix(0, S * U_miss, q_tot)
  for (im in seq_len(U_miss)) {
    u <- miss_u_idx[im]
    for (s in seq_len(S)) {
      r <- (im - 1L) * S + s
      X_loc_init_mix[r, ] <- make_row_x(tx_u[u], age_u[u], start_state_idx[s])
      Z_npo_init_mix[r, ] <- make_row_z(tx_u[u], start_state_idx[s])
    }
  }

  # Per-draw p0_weights (shared across counterfactual arms for same base profile)
  p0_base <- matrix(0, S * 2L, D)
  for (d in seq_len(D)) {
    w1 <- c(0.5, 0.3, 0.2) + 0.04 * c(d - 2, 1 - d * 0.5, 0.5 * d - 1)
    w2 <- c(0.2, 0.45, 0.35) + 0.03 * c(1 - d * 0.5, d - 2, 0.5 * d - 1)
    p0_base[1:3, d] <- w1 / sum(w1)
    p0_base[4:6, d] <- w2 / sum(w2)
  }
  p0_weights <- rbind(p0_base, p0_base) # cf = 0 and cf = 1 share same updated weights

  X_loc_trans <- lapply(seq_len(T_vis - 1L), function(tv) {
    do.call(rbind, lapply(non_absorb, function(st) {
      t(vapply(seq_len(U), function(u) make_row_x(tx_u[u], age_u[u] + 0.05 * tv, st), numeric(p_loc)))
    }))
  })
  Z_npo_trans <- lapply(seq_len(T_vis - 1L), function(tv) {
    do.call(rbind, lapply(non_absorb, function(st) {
      t(vapply(seq_len(U), function(u) make_row_z(tx_u[u], st), numeric(q_tot)))
    }))
  })

  # Real-time interpolation spec including baseline anchor (src_visit = 0L)
  tb_rt <- list(
    k_all = K,
    interp_left = c(1L, 2L, 3L, 4L, 5L),
    interp_right = c(1L, 3L, 3L, 5L, 5L),
    interp_weight = c(0.0, 0.5, 0.0, 0.5, 0.0),
    trap_weight = c(0.5, 1.0, 1.0, 1.0, 0.5),
    src_visit = c(0L, 1L, 2L, 3L, 4L),
    fitted_pos = 1:4,
    start_state = as.integer(ifelse(is.na(start_u), 0L, start_u))
  )

  # Mode 1: individual SOPs (zero-expansion vs explicit S-row expansion)
  res_mix_1 <- cpp_run_sop_nonpo_batch(
    X_loc_init = X_loc_init, Z_npo_init = Z_npo_init,
    X_loc_trans = X_loc_trans, Z_npo_trans = Z_npo_trans,
    theta_draws = theta_draws, term_z_start = term_z_start,
    term_z_len = term_z_len, term_B_list = term_B_list,
    K = K, kmid = kmid, skip_draws = rep(FALSE, D),
    non_absorb = non_absorb, absorb = absorb, n_times = T_vis,
    profile_counts = rep(1L, U), output_mode = 1L,
    n_groups = 1L, row_group = integer(), row_weights = matrix(0, 0L, 0L),
    n_cf = 0L, tb_rt = list(),
    miss_u_idx = miss_u_idx, X_loc_init_mix = X_loc_init_mix,
    Z_npo_init_mix = Z_npo_init_mix, p0_weights = p0_weights,
    start_state_idx = start_state_idx, n_threads = 1L
  )

  # Explicit expansion: expand each missing-start profile into S rows
  exp_u <- integer()
  exp_st <- integer()
  for (u in seq_len(U)) {
    if (is.na(start_u[u])) {
      exp_u <- c(exp_u, rep(u, S))
      exp_st <- c(exp_st, start_state_idx)
    } else {
      exp_u <- c(exp_u, u)
      exp_st <- c(exp_st, start_u[u])
    }
  }
  U_exp <- length(exp_u)
  X_init_exp <- t(vapply(seq_len(U_exp), function(i) make_row_x(tx_u[exp_u[i]], age_u[exp_u[i]], exp_st[i]), numeric(p_loc)))
  Z_init_exp <- t(vapply(seq_len(U_exp), function(i) make_row_z(tx_u[exp_u[i]], exp_st[i]), numeric(q_tot)))
  X_tr_exp <- lapply(seq_len(T_vis - 1L), function(tv) {
    do.call(rbind, lapply(non_absorb, function(st) {
      t(vapply(seq_len(U_exp), function(i) make_row_x(tx_u[exp_u[i]], age_u[exp_u[i]] + 0.05 * tv, st), numeric(p_loc)))
    }))
  })
  Z_tr_exp <- lapply(seq_len(T_vis - 1L), function(tv) {
    do.call(rbind, lapply(non_absorb, function(st) {
      t(vapply(seq_len(U_exp), function(i) make_row_z(tx_u[exp_u[i]], st), numeric(q_tot)))
    }))
  })
  res_exp_1 <- cpp_run_sop_nonpo_batch(
    X_loc_init = X_init_exp, Z_npo_init = Z_init_exp,
    X_loc_trans = X_tr_exp, Z_npo_trans = Z_tr_exp,
    theta_draws = theta_draws, term_z_start = term_z_start,
    term_z_len = term_z_len, term_B_list = term_B_list,
    K = K, kmid = kmid, skip_draws = rep(FALSE, D),
    non_absorb = non_absorb, absorb = absorb, n_times = T_vis,
    profile_counts = rep(1L, U_exp), output_mode = 1L,
    n_groups = 1L, row_group = integer(), row_weights = matrix(0, 0L, 0L),
    n_cf = 0L, tb_rt = list(),
    miss_u_idx = integer(), X_loc_init_mix = matrix(0, 0L, 0L),
    Z_npo_init_mix = matrix(0, 0L, 0L), p0_weights = matrix(0, 0L, 0L),
    start_state_idx = integer(), n_threads = 1L
  )

  # Collapse expanded SOPs manually and compare to zero-expansion output
  for (d in seq_len(D)) {
    arr_mix <- array(res_mix_1$values[d, ], dim = c(U, T_vis, K))
    arr_exp <- array(res_exp_1$values[d, ], dim = c(U_exp, T_vis, K))
    arr_col <- array(0, dim = c(U, T_vis, K))
    for (u in seq_len(U)) {
      rows_u <- which(exp_u == u)
      if (length(rows_u) == 1L) {
        arr_col[u, , ] <- arr_exp[rows_u, , ]
      } else {
        im <- match(u, miss_u_idx)
        pw <- p0_weights[(im - 1L) * S + seq_len(S), d]
        for (s in seq_len(S)) arr_col[u, , ] <- arr_col[u, , ] + pw[s] * arr_exp[rows_u[s], , ]
      }
    }
    expect_lt(max(abs(arr_mix - arr_col)), 1e-14)
  }

  # Mode 3 (individual time_benefit WITH tb_rt baseline anchor) vs manual computation from collapsed SOPs
  res_mix_tb3 <- cpp_run_sop_nonpo_batch(
    X_loc_init = X_loc_init, Z_npo_init = Z_npo_init,
    X_loc_trans = X_loc_trans, Z_npo_trans = Z_npo_trans,
    theta_draws = theta_draws, term_z_start = term_z_start,
    term_z_len = term_z_len, term_B_list = term_B_list,
    K = K, kmid = kmid, skip_draws = rep(FALSE, D),
    non_absorb = non_absorb, absorb = absorb, n_times = T_vis,
    profile_counts = rep(1L, U), output_mode = 3L,
    n_groups = 1L, row_group = integer(), row_weights = matrix(0, 0L, 0L),
    n_cf = n_cf, tb_rt = tb_rt,
    miss_u_idx = miss_u_idx, X_loc_init_mix = X_loc_init_mix,
    Z_npo_init_mix = Z_npo_init_mix, p0_weights = p0_weights,
    start_state_idx = start_state_idx, n_threads = 1L
  )

  # Mode 2 (grouped time_benefit WITH tb_rt) vs weighted average of Mode 3
  w_base <- matrix(c(0.15, 0.25, 0.2, 0.3, 0.1), nrow = U_base, ncol = 1L)
  res_mix_tb2 <- cpp_run_sop_nonpo_batch(
    X_loc_init = X_loc_init, Z_npo_init = Z_npo_init,
    X_loc_trans = X_loc_trans, Z_npo_trans = Z_npo_trans,
    theta_draws = theta_draws, term_z_start = term_z_start,
    term_z_len = term_z_len, term_B_list = term_B_list,
    K = K, kmid = kmid, skip_draws = rep(FALSE, D),
    non_absorb = non_absorb, absorb = absorb, n_times = T_vis,
    profile_counts = rep(1L, U), output_mode = 2L,
    n_groups = 1L, row_group = rep(1L, U_base), row_weights = w_base,
    n_cf = n_cf, tb_rt = tb_rt,
    miss_u_idx = miss_u_idx, X_loc_init_mix = X_loc_init_mix,
    Z_npo_init_mix = Z_npo_init_mix, p0_weights = p0_weights,
    start_state_idx = start_state_idx, n_threads = 1L
  )

  pairwise_ben <- function(ref, cmp) {
    out <- 0
    for (s in seq_along(ref)) {
      lower <- if (s > 1L) sum(cmp[seq_len(s - 1L)]) else 0
      upper <- if (s < length(ref)) sum(cmp[(s + 1L):length(ref)]) else 0
      out <- out + ref[s] * (lower - upper)
    }
    out
  }
  for (d in seq_len(D)) {
    arr_mix <- array(res_mix_1$values[d, ], dim = c(U, T_vis, K))
    tb_ref_u <- numeric(U_base)
    for (ub in seq_len(U_base)) {
      p0_u <- if (is.na(start_base[ub])) {
        im <- match(ub, miss_u_idx)
        v <- numeric(K)
        v[start_state_idx] <- p0_weights[(im - 1L) * S + seq_len(S), d]
        v
      } else {
        v <- numeric(K); v[start_base[ub]] <- 1; v
      }
      ref_src <- rbind(p0_u, arr_mix[ub, , ])
      cmp_src <- rbind(p0_u, arr_mix[U_base + ub, , ])
      tb_u <- 0
      for (m in seq_along(tb_rt$trap_weight)) {
        wr <- tb_rt$interp_weight[m]
        p_r <- (1 - wr) * ref_src[tb_rt$interp_left[m], ] + wr * ref_src[tb_rt$interp_right[m], ]
        p_c <- (1 - wr) * cmp_src[tb_rt$interp_left[m], ] + wr * cmp_src[tb_rt$interp_right[m], ]
        tb_u <- tb_u + tb_rt$trap_weight[m] * pairwise_ben(p_r, p_c)
      }
      tb_ref_u[ub] <- tb_u
    }
    expect_lt(max(abs(res_mix_tb3$values[d, ] - tb_ref_u)), 1e-14)
    expect_lt(abs(res_mix_tb2$values[d, 1L] - sum(w_base[, 1L] * tb_ref_u)), 1e-14)
  }
})

test_that("zero-expansion p0_weights matches explicit S-row expansion in cpp_run_sop_factorized_batch (including tile-4 and tb_rt)", {
  K <- 4L; M <- 3L; T_vis <- 4L; O <- 3L
  non_absorb <- 1:3; absorb <- 4L
  U_base <- 5L; n_cf <- 2L; U <- U_base * n_cf # U = 10 exercises 4-wide tiles AND scalar tail!
  n_po <- 4L # (tx, age, prev2, prev3)
  D <- 3L

  cutpoints <- cbind(c(1.1, -0.1, -1.3), c(0.9, -0.2, -1.1), c(1.3, 0.0, -1.4))
  po_coefs <- cbind(c(0.4, -0.2, 0.5, 0.9), c(-0.2, 0.3, 0.4, 0.8), c(0.25, -0.1, 0.6, 1.0))

  age_base <- c(-0.8, -0.2, 0.3, 0.7, 1.1)
  start_base <- c(1L, NA_integer_, 2L, NA_integer_, 3L)
  tx_u <- rep(c(0, 1), each = U_base)
  age_u <- rep(age_base, times = n_cf)
  start_u <- rep(start_base, times = n_cf)

  start_state_idx <- c(1L, 2L, 3L)
  S <- length(start_state_idx)
  miss_u_idx <- which(is.na(start_u))
  U_miss <- length(miss_u_idx)

  make_row_x <- function(tx, age, prev_st) {
    c(tx, age, as.numeric(prev_st == 2L), as.numeric(prev_st == 3L))
  }
  X_init_po <- t(vapply(seq_len(U), function(u) {
    make_row_x(tx_u[u], age_u[u], if (is.na(start_u[u])) 1L else start_u[u])
  }, numeric(n_po)))
  X_init_po_mix <- matrix(0, S * U_miss, n_po)
  for (im in seq_len(U_miss)) {
    u <- miss_u_idx[im]
    for (s in seq_len(S)) {
      X_init_po_mix[(im - 1L) * S + s, ] <- make_row_x(tx_u[u], age_u[u], start_state_idx[s])
    }
  }
  # Factorized transition tables: pat_inv = (prev2, prev3), stat = (tx, age)
  X_pat_po <- do.call(rbind, lapply(seq_len(T_vis - 1L), function(tv) {
    rbind(c(0, 0), c(1, 0), c(0, 1))
  }))
  X_stat_po <- cbind(tx_u, age_u)

  p0_base <- matrix(0, S * 2L, D)
  for (d in seq_len(D)) {
    w1 <- c(0.45, 0.35, 0.2) + 0.03 * c(d - 2, 0.5 - 0.25 * d, 0.25 * d - 0.5)
    w2 <- c(0.25, 0.4, 0.35) + 0.02 * c(0.5 - 0.25 * d, d - 2, 0.25 * d - 0.5)
    p0_base[1:3, d] <- w1 / sum(w1)
    p0_base[4:6, d] <- w2 / sum(w2)
  }
  p0_weights <- rbind(p0_base, p0_base)

  tb_rt <- list(
    k_all = K,
    interp_left = c(1L, 2L, 3L, 4L, 5L),
    interp_right = c(1L, 3L, 3L, 5L, 5L),
    interp_weight = c(0.0, 0.5, 0.0, 0.5, 0.0),
    trap_weight = c(0.5, 1.0, 1.0, 1.0, 0.5),
    src_visit = c(0L, 1L, 2L, 3L, 4L),
    fitted_pos = 1:4,
    start_state = as.integer(ifelse(is.na(start_u), 0L, start_u))
  )

  run_fac <- function(X_i, X_s, U_cur, mode, grp = integer(), w_mat = matrix(0, 0L, 0L),
                      ncf = 0L, tbrt = list(), mix_idx = integer(),
                      X_mix = matrix(0, 0L, 0L), p0w = matrix(0, 0L, 0L),
                      s_idx = integer()) {
    cpp_run_sop_factorized_batch(
      X_init_po = X_i, X_init_npo = matrix(0, U_cur, 0L),
      X_pat_po = X_pat_po, X_pat_npo = matrix(0, nrow(X_pat_po), 0L),
      X_stat_po = X_s, X_stat_npo = matrix(0, U_cur, 0L),
      X_time = matrix(0, T_vis - 1L, 0L), X_prev = matrix(0, O, 0L),
      bvis_coef_idx = integer(), bvis_stat_idx = integer(), bvis_time_idx = integer(),
      bprev_coef_idx = integer(), bprev_stat_idx = integer(), bprev_prev_idx = integer(),
      X_vis_po = matrix(0, (T_vis - 1L) * U_cur, 0L),
      X_vis_npo = matrix(0, (T_vis - 1L) * U_cur, 0L),
      X_bp_po = matrix(0, U_cur * O, 0L),
      X_bp_npo = matrix(0, U_cur * O, 0L),
      pat_po_coef_idx = c(3L, 4L), pat_npo_coef_idx = integer(),
      stat_po_coef_idx = c(1L, 2L), stat_npo_coef_idx = integer(),
      vis_po_coef_idx = integer(), vis_npo_coef_idx = integer(),
      bp_po_coef_idx = integer(), bp_npo_coef_idx = integer(),
      cutpoints = cutpoints, po_coefs = po_coefs, npo_coefs = matrix(0, 0L, D),
      skip_draws = rep(FALSE, D), non_absorb = non_absorb, absorb = absorb,
      n_times = T_vis, profile_counts = rep(1L, U_cur),
      output_mode = as.integer(mode), n_groups = 1L,
      row_group = grp, row_weights = w_mat, n_cf = as.integer(ncf),
      tb_rt = tbrt, rcs_stat_updates = list(), rcs_time_updates = list(),
      miss_u_idx = as.integer(mix_idx), X_init_po_mix = X_mix,
      X_init_npo_mix = matrix(0, 0L, 0L), p0_weights = p0w,
      start_state_idx = as.integer(s_idx), n_threads = 1L
    )
  }

  # Mode 1 zero-expansion vs explicit S-row expansion
  res_mix_1 <- run_fac(
    X_init_po, X_stat_po, U, mode = 1L,
    mix_idx = miss_u_idx, X_mix = X_init_po_mix, p0w = p0_weights, s_idx = start_state_idx
  )

  exp_u <- integer(); exp_st <- integer()
  for (u in seq_len(U)) {
    if (is.na(start_u[u])) {
      exp_u <- c(exp_u, rep(u, S)); exp_st <- c(exp_st, start_state_idx)
    } else {
      exp_u <- c(exp_u, u); exp_st <- c(exp_st, start_u[u])
    }
  }
  U_exp <- length(exp_u)
  X_i_exp <- t(vapply(seq_len(U_exp), function(i) make_row_x(tx_u[exp_u[i]], age_u[exp_u[i]], exp_st[i]), numeric(n_po)))
  X_s_exp <- cbind(tx_u[exp_u], age_u[exp_u])
  res_exp_1 <- run_fac(X_i_exp, X_s_exp, U_exp, mode = 1L)

  for (d in seq_len(D)) {
    arr_mix <- array(res_mix_1$values[d, ], dim = c(U, T_vis, K))
    arr_exp <- array(res_exp_1$values[d, ], dim = c(U_exp, T_vis, K))
    arr_col <- array(0, dim = c(U, T_vis, K))
    for (u in seq_len(U)) {
      rows_u <- which(exp_u == u)
      if (length(rows_u) == 1L) {
        arr_col[u, , ] <- arr_exp[rows_u, , ]
      } else {
        im <- match(u, miss_u_idx)
        pw <- p0_weights[(im - 1L) * S + seq_len(S), d]
        for (s in seq_len(S)) arr_col[u, , ] <- arr_col[u, , ] + pw[s] * arr_exp[rows_u[s], , ]
      }
    }
    expect_lt(max(abs(arr_mix - arr_col)), 1e-14)
  }

  # Mode 0 (grouped SOP) matches weighted average of Mode 1
  w_u <- matrix(rep(1 / U, U), nrow = U, ncol = 1L)
  res_mix_0 <- run_fac(
    X_init_po, X_stat_po, U, mode = 0L, grp = rep(1L, U), w_mat = w_u,
    mix_idx = miss_u_idx, X_mix = X_init_po_mix, p0w = p0_weights, s_idx = start_state_idx
  )
  for (d in seq_len(D)) {
    arr_mix <- array(res_mix_1$values[d, ], dim = c(U, T_vis, K))
    avg_ref <- apply(arr_mix, c(2L, 3L), mean)
    avg_got <- matrix(res_mix_0$values[d, ], nrow = T_vis, ncol = K)
    expect_lt(max(abs(avg_got - avg_ref)), 1e-14)
  }

  # Mode 2 & 3 (time_benefit WITH tb_rt baseline anchor) match manual calculation
  w_base <- matrix(c(0.15, 0.25, 0.2, 0.3, 0.1), nrow = U_base, ncol = 1L)
  res_mix_tb3 <- run_fac(
    X_init_po, X_stat_po, U, mode = 3L, ncf = n_cf, tbrt = tb_rt,
    mix_idx = miss_u_idx, X_mix = X_init_po_mix, p0w = p0_weights, s_idx = start_state_idx
  )
  res_mix_tb2 <- run_fac(
    X_init_po, X_stat_po, U, mode = 2L, grp = rep(1L, U_base), w_mat = w_base,
    ncf = n_cf, tbrt = tb_rt,
    mix_idx = miss_u_idx, X_mix = X_init_po_mix, p0w = p0_weights, s_idx = start_state_idx
  )
  pairwise_ben <- function(ref, cmp) {
    out <- 0
    for (s in seq_along(ref)) {
      lower <- if (s > 1L) sum(cmp[seq_len(s - 1L)]) else 0
      upper <- if (s < length(ref)) sum(cmp[(s + 1L):length(ref)]) else 0
      out <- out + ref[s] * (lower - upper)
    }
    out
  }
  for (d in seq_len(D)) {
    arr_mix <- array(res_mix_1$values[d, ], dim = c(U, T_vis, K))
    tb_ref_u <- numeric(U_base)
    for (ub in seq_len(U_base)) {
      p0_u <- if (is.na(start_base[ub])) {
        im <- match(ub, miss_u_idx)
        v <- numeric(K); v[start_state_idx] <- p0_weights[(im - 1L) * S + seq_len(S), d]; v
      } else {
        v <- numeric(K); v[start_base[ub]] <- 1; v
      }
      ref_src <- rbind(p0_u, arr_mix[ub, , ])
      cmp_src <- rbind(p0_u, arr_mix[U_base + ub, , ])
      tb_u <- 0
      for (m in seq_along(tb_rt$trap_weight)) {
        wr <- tb_rt$interp_weight[m]
        p_r <- (1 - wr) * ref_src[tb_rt$interp_left[m], ] + wr * ref_src[tb_rt$interp_right[m], ]
        p_c <- (1 - wr) * cmp_src[tb_rt$interp_left[m], ] + wr * cmp_src[tb_rt$interp_right[m], ]
        tb_u <- tb_u + tb_rt$trap_weight[m] * pairwise_ben(p_r, p_c)
      }
      tb_ref_u[ub] <- tb_u
    }
    expect_lt(max(abs(res_mix_tb3$values[d, ] - tb_ref_u)), 1e-14)
    expect_lt(abs(res_mix_tb2$values[d, 1L] - sum(w_base[, 1L] * tb_ref_u)), 1e-14)
  }

  # Empty miss_u_idx is bit-identical across repeated calls
  res_empty_a <- run_fac(X_init_po, X_stat_po, U, mode = 1L)
  res_empty_b <- run_fac(X_init_po, X_stat_po, U, mode = 1L)
  expect_identical(res_empty_a$values, res_empty_b$values)
})
