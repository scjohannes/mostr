# Plain-R brute-force `expand.grid()` + `optim()` oracle grid, iterative
# path-reweighting EM equivalence test, and downstream fast_path TRUE/FALSE
# parity suite for `engine = "mostr"` intermittent missingness and unknown
# starting states.
#
# All heavy optimization, simulation, and bootstrap tests skip on CRAN so the
# CRAN suite stays fast and seed-independent. Clean seeds only (1, 7, 11, 2026).

# =============================================================================
# Plain-R Brute-Force `expand.grid()` Oracle (Zero Package Internals)
# =============================================================================

# Simulate a 3-state (state 3 absorbing) first-order Markov cohort over T visits
# using plain base R (deterministic given `seed`).
oracle_sim_markov <- function(n_pat = 60L, n_times = 4L, seed = 1L) {
  set.seed(seed)
  # True PO parameters: states 1, 2, 3 (3 absorbing)
  a1 <- -0.35
  a2 <- -1.85
  b_yprev2 <- 1.15
  b_time <- -0.18
  b_tx <- -0.55
  b_x <- 0.35

  out <- vector("list", n_pat)
  for (i in seq_len(n_pat)) {
    tx <- as.integer(i > n_pat / 2)
    x <- stats::rnorm(1L)
    site <- factor(if (i %% 2L == 0L) "B" else "A", levels = c("A", "B"))
    # Starting state depends on x so start_formula = ~ x is informative
    p_s2 <- stats::plogis(-0.2 + 0.9 * x + 0.3 * (site == "B"))
    y0 <- if (stats::runif(1L) < p_s2) 2L else 1L

    ys <- integer(n_times)
    yps <- integer(n_times)
    cur <- y0
    keep_len <- 0L
    for (t in seq_len(n_times)) {
      if (cur == 3L) {
        break
      }
      lp <- (if (cur == 2L) b_yprev2 else 0) + b_time * t + b_tx * tx + b_x * x
      p1 <- 1 - stats::plogis(a1 + lp)
      p2 <- stats::plogis(a1 + lp) - stats::plogis(a2 + lp)
      p3 <- stats::plogis(a2 + lp)
      nxt <- sample.int(3L, size = 1L, prob = c(p1, p2, p3))
      keep_len <- t
      yps[t] <- cur
      ys[t] <- nxt
      cur <- nxt
    }
    out[[i]] <- data.frame(
      id = i,
      time = seq_len(keep_len),
      y = ys[seq_len(keep_len)],
      yprev = yps[seq_len(keep_len)],
      tx = tx,
      x = x,
      site = site,
      stringsAsFactors = FALSE
    )
  }
  df <- do.call(rbind, out)
  df$yprev <- factor(df$yprev, levels = c("1", "2"))
  rownames(df) <- NULL
  df
}

# Plain-R transition probabilities P(Y_t = 1..3 | yprev, time, tx, x; theta)
# for pure PO `ordered(y) ~ yprev + time + tx + x` (or subset of covariates).
oracle_trans_probs_po <- function(theta, yprev_int, time_val, tx_val, x_val = NULL) {
  a1 <- theta[1L]
  a2 <- theta[2L]
  lp <- (if (yprev_int == 2L) theta[3L] else 0) +
    theta[4L] * time_val +
    theta[5L] * tx_val +
    (if (!is.null(x_val) && length(theta) >= 6L) theta[6L] * x_val else 0)
  p1 <- 1 - stats::plogis(a1 + lp)
  p2 <- stats::plogis(a1 + lp) - stats::plogis(a2 + lp)
  p3 <- stats::plogis(a2 + lp)
  c(p1, p2, p3)
}

# Plain-R brute-force patient log-likelihood by enumerating EVERY valid path
# with `expand.grid()`. Supports:
# - exact states (lo == hi)
# - intermittent NA (lo = 1, hi = 2 between recorded visits; trailing NA trimmed)
# - Ocens(lo, hi) ranges (absorbing state 3 allowed only on the last step)
# - unknown starting states with fixed weights `start_w` (length-3 numeric vector)
oracle_patient_loglik <- function(
  sub,
  theta,
  lo_vec,
  hi_vec,
  absorb_state = 3L,
  start_w = NULL,
  use_x = TRUE,
  trans_fn = NULL
) {
  sub <- sub[order(sub$time), , drop = FALSE]
  n_r <- nrow(sub)
  yprev_raw <- suppressWarnings(as.integer(as.character(sub$yprev)))

  # Trim trailing completely unknown rows (NA lo/hi or 1..3 full range)
  is_uninformative <- is.na(lo_vec) | (lo_vec <= 1L & hi_vec >= 3L)
  if (all(is_uninformative)) {
    return(0)
  }
  last_info <- max(which(!is_uninformative))
  sub <- sub[seq_len(last_info), , drop = FALSE]
  lo_vec <- lo_vec[seq_len(last_info)]
  hi_vec <- hi_vec[seq_len(last_info)]
  yprev_raw <- yprev_raw[seq_len(last_info)]
  n_r <- nrow(sub)

  # Leading unknown start without start_w: drop leading rows up to first known state
  if (is.na(yprev_raw[1L]) && is.null(start_w)) {
    first_obs <- which(!is.na(lo_vec) & lo_vec == hi_vec)
    if (!length(first_obs) || first_obs[1L] >= n_r) {
      return(0)
    }
    keep_idx <- seq.int(first_obs[1L] + 1L, n_r)
    sub <- sub[keep_idx, , drop = FALSE]
    lo_vec <- lo_vec[keep_idx]
    hi_vec <- hi_vec[keep_idx]
    yprev_raw <- yprev_raw[keep_idx]
    n_r <- nrow(sub)
  }

  # Build allowed sets for y0 and y_1..y_{n_r}
  allowed <- vector("list", n_r + 1L)
  if (is.na(yprev_raw[1L])) {
    allowed[[1L]] <- which(start_w > 0)
  } else {
    allowed[[1L]] <- yprev_raw[1L]
  }
  for (t in seq_len(n_r)) {
    if (is.na(lo_vec[t])) {
      allowed[[t + 1L]] <- setdiff(1:3, absorb_state)
    } else {
      st <- seq.int(max(1L, lo_vec[t]), min(3L, hi_vec[t]))
      if (t < n_r) {
        st <- setdiff(st, absorb_state)
      }
      allowed[[t + 1L]] <- st
    }
  }

  paths <- as.matrix(do.call(expand.grid, c(allowed, list(KEEP.OUT.ATTRS = FALSE))))
  total_prob <- 0
  for (p_i in seq_len(nrow(paths))) {
    st_seq <- paths[p_i, ]
    prob <- if (is.na(yprev_raw[1L])) start_w[st_seq[1L]] else 1.0
    for (t in seq_len(n_r)) {
      prev_s <- st_seq[t]
      curr_s <- st_seq[t + 1L]
      if (prev_s == absorb_state) {
        prob <- if (curr_s == absorb_state) prob else 0
      } else if (!is.null(trans_fn)) {
        prob <- prob * trans_fn(theta, prev_s, sub[t, , drop = FALSE])[curr_s]
      } else {
        x_val <- if (use_x) sub$x[t] else NULL
        prob <- prob * oracle_trans_probs_po(theta, prev_s, sub$time[t], sub$tx[t], x_val)[curr_s]
      }
      if (prob == 0) break
    }
    total_prob <- total_prob + prob
  }
  log(total_prob)
}

oracle_fit_and_vcov <- function(
  dat,
  lo_col = "y",
  hi_col = "y",
  start_weights_by_id = NULL,
  use_x = TRUE,
  theta_init = NULL
) {
  ids <- unique(dat$id)
  p <- if (use_x) 6L else 5L
  if (is.null(theta_init)) {
    theta_init <- c(0.0, -1.5, rep(0, p - 2L))
  }
  pat_ll <- function(theta) {
    vapply(ids, function(pid) {
      idx <- which(dat$id == pid)
      sub <- dat[idx, , drop = FALSE]
      lo <- sub[[lo_col]]
      hi <- sub[[hi_col]]
      sw <- if (!is.null(start_weights_by_id) && as.character(pid) %in% rownames(start_weights_by_id)) {
        as.numeric(start_weights_by_id[as.character(pid), ])
      } else {
        NULL
      }
      oracle_patient_loglik(sub, theta, lo, hi, absorb_state = 3L, start_w = sw, use_x = use_x)
    }, numeric(1))
  }
  obj <- function(theta) {
    if (!all(is.finite(theta)) || theta[1L] <= theta[2L]) {
      return(1e30)
    }
    val <- -sum(pat_ll(theta))
    if (!is.finite(val)) 1e30 else val
  }
  gr <- function(theta) {
    eps_g <- 1e-6
    g <- numeric(p)
    for (j in seq_len(p)) {
      step <- numeric(p)
      step[j] <- eps_g
      g[j] <- (obj(theta + step) - obj(theta - step)) / (2 * eps_g)
    }
    g
  }
  opt <- stats::optim(
    par = theta_init,
    fn = obj,
    gr = gr,
    method = "BFGS",
    control = list(reltol = 1e-13, maxit = 1000L)
  )
  if (!identical(opt$convergence, 0L)) {
    opt2 <- stats::nlminb(
      start = opt$par,
      objective = obj,
      gradient = gr,
      control = list(rel.tol = 1e-12, iter.max = 500L, eval.max = 1000L)
    )
    if (is.finite(opt2$objective) && opt2$objective <= opt$value) {
      opt$par <- opt2$par
      opt$value <- opt2$objective
    }
  }
  theta_hat <- opt$par

  # Central finite-difference patient scores and accurate 2nd-order Hessian
  eps_s <- 1e-6
  n_pat <- length(ids)
  scores <- matrix(0, nrow = n_pat, ncol = p)
  for (j in seq_len(p)) {
    step <- numeric(p)
    step[j] <- eps_s
    scores[, j] <- (pat_ll(theta_hat + step) - pat_ll(theta_hat - step)) / (2 * eps_s)
  }
  # Exact symmetric second-difference Hessian of -logLik with h = 1e-4
  h <- 1e-4
  f0 <- obj(theta_hat)
  H <- matrix(0, nrow = p, ncol = p)
  for (j in seq_len(p)) {
    ej <- numeric(p)
    ej[j] <- h
    H[j, j] <- (obj(theta_hat + ej) - 2 * f0 + obj(theta_hat - ej)) / (h * h)
    if (j < p) {
      for (k in (j + 1L):p) {
        ek <- numeric(p)
        ek[k] <- h
        val <- (obj(theta_hat + ej + ek) - obj(theta_hat + ej - ek) -
          obj(theta_hat - ej + ek) + obj(theta_hat - ej - ek)) / (4 * h * h)
        H[j, k] <- val
        H[k, j] <- val
      }
    }
  }
  H_inv <- solve(H)
  meat <- crossprod(scores)
  # Default robcov_mostr uses type = "HC0", cadjust = TRUE: G / (G - 1)
  n_active <- sum(rowSums(abs(scores)) > 0)
  vcov_hc0_cadj <- (n_active / (n_active - 1)) * (H_inv %*% meat %*% H_inv)
  vcov_hc0_nocadj <- H_inv %*% meat %*% H_inv

  list(
    coef = theta_hat,
    loglik = -opt$value,
    vcov_hc0_cadj = vcov_hc0_cadj,
    vcov_hc0_nocadj = vcov_hc0_nocadj,
    scores = scores
  )
}

# =============================================================================
# Cell 1: Pure PO + Intermittent NA + Absorb vs Brute-Force Oracle
# =============================================================================

test_that("Cell 1: pure PO + intermittent NA + absorb matches brute-force expand.grid oracle", {
  skip_on_cran() # Heavy optim() oracle grid.
  dat <- oracle_sim_markov(n_pat = 50L, n_times = 4L, seed = 1L)
  # Mask visits 2 and/or 3 intermittently for ~35% of patients
  for (pid in seq_len(50L)) {
    idx <- which(dat$id == pid)
    if (length(idx) >= 3L && pid %% 3L == 0L) {
      dat$y[idx[2L]] <- NA_integer_
      dat$yprev[idx[3L]] <- NA
    }
    if (length(idx) >= 4L && pid %% 5L == 0L) {
      dat$y[idx[3L]] <- NA_integer_
      dat$yprev[idx[4L]] <- NA
    }
  }

  fit <- mostm(
    ordered(y) ~ yprev + time + tx + x,
    data = dat,
    id_var = "id",
    absorb = "3",
    engine = "mostr"
  )
  oracle <- oracle_fit_and_vcov(dat, use_x = TRUE, theta_init = unname(stats::coef(fit)))

  expect_equal(unname(stats::coef(fit)), oracle$coef, tolerance = 1e-6)
  expect_equal(as.numeric(stats::logLik(fit)), oracle$loglik, tolerance = 1e-8)
  expect_equal(unname(stats::vcov(fit)), oracle$vcov_hc0_cadj, tolerance = 1e-5)
  expect_equal(
    unname(get_vcov_robust(fit, type = "HC0", cadjust = FALSE)),
    oracle$vcov_hc0_nocadj,
    tolerance = 1e-5
  )

  # Plain-R Markov propagation oracle for avg_sops(tx = 0, 1)
  base_rows <- dat[dat$time == 1L, , drop = FALSE]
  b <- unname(stats::coef(fit))
  oracle_avg <- function(tx_val) {
    acc <- matrix(0, nrow = 4L, ncol = 3L)
    for (r in seq_len(nrow(base_rows))) {
      p_cur <- numeric(3L)
      p_cur[as.integer(as.character(base_rows$yprev[r]))] <- 1.0
      for (t in 1:4) {
        p_nxt <- numeric(3L)
        p_nxt[3L] <- p_cur[3L]
        for (s in 1:2) {
          if (p_cur[s] > 0) {
            p_nxt <- p_nxt + p_cur[s] * oracle_trans_probs_po(b, s, t, tx_val, base_rows$x[r])
          }
        }
        p_cur <- p_nxt
        acc[t, ] <- acc[t, ] + p_cur
      }
    }
    acc / nrow(base_rows)
  }

  avg <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:4)
  for (tx_val in c(0, 1)) {
    exp_mat <- oracle_avg(tx_val)
    sub_avg <- avg[avg$tx == tx_val, , drop = FALSE]
    for (t in 1:4) {
      for (s in 1:3) {
        val <- sub_avg$estimate[sub_avg$time == t & as.character(sub_avg$state) == as.character(s)]
        expect_equal(val, exp_mat[t, s], tolerance = 1e-12)
      }
    }
  }
})

# =============================================================================
# Cell 2: Ocens(lo, hi) Interval-Censored States + Trailing NA Trimming
# =============================================================================

test_that("Cell 2: Ocens(lo, hi) (numeric, +/-Inf, factor) + trailing NA trimming matches oracle", {
  skip_on_cran() # Heavy optim() oracle grid.
  dat <- oracle_sim_markov(n_pat = 50L, n_times = 4L, seed = 7L)
  dat$lo <- dat$y
  dat$hi <- dat$y

  for (pid in seq_len(50L)) {
    idx <- which(dat$id == pid)
    # Interval-censored alive (1..2) at intermediate visit
    if (length(idx) >= 3L && pid %% 4L == 0L) {
      dat$lo[idx[2L]] <- 1L
      dat$hi[idx[2L]] <- 2L
      dat$yprev[idx[3L]] <- NA
    }
    # Interval-censored terminal visit (known alive 1..2 at last visit!)
    if (length(idx) >= 4L && pid %% 6L == 0L && dat$y[idx[4L]] != 3L) {
      dat$lo[idx[4L]] <- 1L
      dat$hi[idx[4L]] <- 2L
    }
  }

  fit_num <- mostm(
    Ocens(lo, hi) ~ yprev + time + tx + x,
    data = dat,
    id_var = "id",
    absorb = "3",
    engine = "mostr"
  )
  oracle <- oracle_fit_and_vcov(
    dat,
    lo_col = "lo",
    hi_col = "hi",
    use_x = TRUE,
    theta_init = unname(stats::coef(fit_num))
  )

  expect_equal(unname(stats::coef(fit_num)), oracle$coef, tolerance = 1e-6)
  expect_equal(as.numeric(stats::logLik(fit_num)), oracle$loglik, tolerance = 1e-8)
  expect_equal(unname(stats::vcov(fit_num)), oracle$vcov_hc0_cadj, tolerance = 1e-5)

  # Open-bound equivalence: Ocens(-Inf, 2) == Ocens(1, 2)
  dat_inf <- dat
  open_rows <- dat_inf$lo == 1L & dat_inf$hi == 2L
  dat_inf$lo[open_rows] <- -Inf
  fit_inf <- mostm(
    Ocens(lo, hi) ~ yprev + time + tx + x,
    data = dat_inf,
    id_var = "id",
    absorb = "3",
    engine = "mostr"
  )
  expect_equal(stats::coef(fit_inf), stats::coef(fit_num), tolerance = 1e-12)
  expect_equal(as.numeric(stats::logLik(fit_inf)), as.numeric(stats::logLik(fit_num)), tolerance = 1e-12)

  # Factor bounds equivalence
  dat_fac <- dat
  dat_fac$lo_f <- factor(dat_fac$lo, levels = c("1", "2", "3"), ordered = TRUE)
  dat_fac$hi_f <- factor(dat_fac$hi, levels = c("1", "2", "3"), ordered = TRUE)
  fit_fac <- mostm(
    Ocens(lo_f, hi_f) ~ yprev + time + tx + x,
    data = dat_fac,
    id_var = "id",
    absorb = "3",
    engine = "mostr"
  )
  expect_equal(stats::coef(fit_fac), stats::coef(fit_num), tolerance = 1e-12)

  # Trailing completely unobserved NA rows are trimmed with identical fit
  extra_rows <- do.call(rbind, lapply(1:5, function(pid) {
    last_r <- dat[max(which(dat$id == pid)), , drop = FALSE]
    if (last_r$hi == 3L && last_r$lo == 3L) return(NULL)
    nxt <- last_r
    nxt$time <- last_r$time + 1L
    nxt$y <- NA_integer_
    nxt$lo <- NA_integer_
    nxt$hi <- NA_integer_
    nxt$yprev <- factor(NA_character_, levels = levels(dat$yprev))
    if (last_r$lo == last_r$hi) {
      nxt$yprev <- factor(as.character(last_r$lo), levels = levels(dat$yprev))
    }
    nxt
  }))
  dat_trail <- rbind(dat, extra_rows)
  dat_trail <- dat_trail[order(dat_trail$id, dat_trail$time), , drop = FALSE]
  fit_trail <- mostm(
    Ocens(lo, hi) ~ yprev + time + tx + x,
    data = dat_trail,
    id_var = "id",
    absorb = "3",
    engine = "mostr"
  )
  expect_equal(stats::coef(fit_trail), stats::coef(fit_num), tolerance = 1e-12)
  expect_equal(as.numeric(stats::logLik(fit_trail)), as.numeric(stats::logLik(fit_num)), tolerance = 1e-12)
})

# =============================================================================
# Cell 3: Irregular/Sparse Visits (n_obs == 0, Zero Fully Observed Transitions)
# =============================================================================

test_that("Cell 3: n_obs == 0 (zero fully observed transitions) matches oracle and S3 methods work", {
  skip_on_cran() # Heavy optim() oracle grid.
  dat <- oracle_sim_markov(n_pat = 60L, n_times = 4L, seed = 11L)
  # Mask visit 1 and visit 3 for EVERY patient (keeping yprev at t=1 and y at t=2,4),
  # and remove any single-visit deaths so ZERO rows have both y and yprev observed
  # and every patient in `dat` contributes at least one stretch!
  keep_rows <- rep(TRUE, nrow(dat))
  for (pid in unique(dat$id)) {
    idx <- which(dat$id == pid)
    if (length(idx) == 1L) {
      keep_rows[idx] <- FALSE
      next
    }
    dat$y[idx[1L]] <- NA_integer_
    dat$yprev[idx[2L]] <- NA
    if (length(idx) == 3L) {
      # Mask visit 3 as trailing NA so row 3 is not an observed transition
      dat$y[idx[3L]] <- NA_integer_
    } else if (length(idx) >= 4L) {
      dat$y[idx[3L]] <- NA_integer_
      dat$yprev[idx[4L]] <- NA
    }
  }
  dat <- dat[keep_rows, , drop = FALSE]
  rownames(dat) <- NULL
  # Ensure zero rows have both y and yprev observed
  expect_equal(sum(!is.na(dat$y) & !is.na(dat$yprev)), 0L)

  fit <- mostm(
    ordered(y) ~ yprev + time + tx + x,
    data = dat,
    id_var = "id",
    absorb = "3",
    engine = "mostr"
  )
  expect_equal(nrow(fit$x), 0L)
  expect_true(stats::nobs(fit) > 0L)

  oracle <- oracle_fit_and_vcov(dat, use_x = TRUE, theta_init = unname(stats::coef(fit)))
  expect_equal(unname(stats::coef(fit)), oracle$coef, tolerance = 1e-6)
  expect_equal(as.numeric(stats::logLik(fit)), oracle$loglik, tolerance = 1e-8)
  expect_equal(unname(stats::vcov(fit)), oracle$vcov_hc0_cadj, tolerance = 1e-5)

  # All S3 methods and downstream calls must work cleanly when nrow(fit$x) == 0
  expect_no_error(utils::capture.output(print(fit)))
  s_fit <- summary(fit)
  expect_no_error(utils::capture.output(print(s_fit)))
  expect_equal(nrow(stats::model.matrix(fit)), 0L)
  nd_pred <- dat[dat$time == 1L, , drop = FALSE][1:2, , drop = FALSE]
  expect_equal(nrow(stats::predict(fit, newdata = nd_pred)), 2L)
  avg <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:4)
  expect_true(all(is.finite(avg$estimate)))
})

# =============================================================================
# Cell 4: Unknown Starting States (start_formula = ~1, ~x, ~s(x) + site)
#         + Zero-Expansion Fast Path TRUE vs FALSE Parity (< 1e-12)
# =============================================================================

test_that("Cell 4: start_states (~1, ~x, ~s(x)+site) matches oracle and fast_path T vs F < 1e-12", {
  skip_on_cran() # Heavy optim() oracle + full fast_path parity grid.
  dat <- oracle_sim_markov(n_pat = 60L, n_times = 4L, seed = 2026L)
  # Make 12 patients have missing starting state (yprev = NA at t = 1)
  # AND make 6 of them also have an intermittent gap at t = 2!
  miss_start_ids <- seq(2L, 24L, by = 2L)
  for (pid in miss_start_ids) {
    idx <- which(dat$id == pid)
    dat$yprev[idx[1L]] <- NA
    if (length(idx) >= 3L && pid %% 4L == 0L) {
      dat$y[idx[2L]] <- NA_integer_
      dat$yprev[idx[3L]] <- NA
    }
  }
  # Also add intermittent gaps on known-start patients
  for (pid in c(5L, 15L, 25L, 35L)) {
    idx <- which(dat$id == pid)
    if (length(idx) >= 3L) {
      dat$y[idx[2L]] <- NA_integer_
      dat$yprev[idx[3L]] <- NA
    }
  }

  # 4A. start_formula = ~ 1 (Dirichlet(0.5) closed-form weights)
  fit_const <- mostm(
    ordered(y) ~ yprev + time + tx + x,
    data = dat,
    id_var = "id",
    absorb = "3",
    engine = "mostr",
    start_states = c("1", "2"),
    start_formula = ~ 1
  )
  si_const <- markov_start_states_info(fit_const)
  expect_identical(si_const$model$type, "frequency")
  obs_starts <- dat$yprev[dat$time == 1L & !is.na(dat$yprev)]
  exp_w <- c(sum(obs_starts == "1") + 0.5, sum(obs_starts == "2") + 0.5, 0)
  exp_w <- exp_w / sum(exp_w)
  expect_equal(as.numeric(si_const$model$weights), exp_w, tolerance = 1e-12)

  oracle_const <- oracle_fit_and_vcov(
    dat,
    start_weights_by_id = si_const$patient_weights,
    use_x = TRUE,
    theta_init = unname(stats::coef(fit_const))
  )
  expect_equal(unname(stats::coef(fit_const)), oracle_const$coef, tolerance = 1e-6)
  expect_equal(as.numeric(stats::logLik(fit_const)), oracle_const$loglik, tolerance = 1e-8)
  expect_equal(unname(stats::vcov(fit_const)), oracle_const$vcov_hc0_cadj, tolerance = 1e-5)

  # 4B. start_formula = ~ x (zero-rms auto-REML ridge penalty)
  fit_cov <- mostm(
    ordered(y) ~ yprev + time + tx + x,
    data = dat,
    id_var = "id",
    absorb = "3",
    engine = "mostr",
    start_states = c("1", "2"),
    start_formula = ~ x
  )
  si_cov <- markov_start_states_info(fit_cov)
  expect_identical(si_cov$model$type, "mostr_reml")
  expect_true(all(si_cov$model$sp > 0))
  expect_equal(unname(rowSums(si_cov$patient_weights)), rep(1, length(miss_start_ids)), tolerance = 1e-12)
  expect_true(all(si_cov$patient_weights[, "3"] == 0))

  oracle_cov <- oracle_fit_and_vcov(
    dat,
    start_weights_by_id = si_cov$patient_weights,
    use_x = TRUE,
    theta_init = unname(stats::coef(fit_cov))
  )
  expect_equal(unname(stats::coef(fit_cov)), oracle_cov$coef, tolerance = 1e-6)
  expect_equal(as.numeric(stats::logLik(fit_cov)), oracle_cov$loglik, tolerance = 1e-8)
  expect_equal(unname(stats::vcov(fit_cov)), oracle_cov$vcov_hc0_cadj, tolerance = 1e-5)

  # 4C. start_formula = ~ s(x, k = 5) + site (smooth + parametric auto-REML!)
  fit_smooth_start <- mostm(
    ordered(y) ~ yprev + time + tx + x,
    data = dat,
    id_var = "id",
    absorb = "3",
    engine = "mostr",
    start_states = c("1", "2"),
    start_formula = ~ s(x, k = 5) + site
  )
  si_sm <- markov_start_states_info(fit_smooth_start)
  expect_identical(si_sm$model$type, "mostr_reml")
  expect_true(length(si_sm$model$sp) >= 2L)
  expect_true(all(is.finite(si_sm$patient_weights)))
  expect_equal(unname(rowSums(si_sm$patient_weights)), rep(1, length(miss_start_ids)), tolerance = 1e-12)

  # 4D. Stored cohort (updated weights v_{ij}) vs supplied newdata (prior weights w_{ij})
  # Check that stored-cohort sops for a missing-start patient differ from prior-weight
  # prediction on the exact same baseline covariates supplied as `newdata`.
  s_stored <- sops(fit_cov, times = 1:4)
  pid_test <- miss_start_ids[1L]
  row_stored <- dat[dat$id == pid_test & dat$time == 1L, , drop = FALSE]
  s_supplied <- sops(fit_cov, newdata = row_stored, times = 1:4)
  est_stored <- s_stored$estimate[s_stored$id == pid_test]
  est_supplied <- s_supplied$estimate
  expect_true(max(abs(est_stored - est_supplied)) > 1e-3)

  # 4E. Exhaustive options(mostr.fast_path = TRUE) vs FALSE parity (< 1e-12)
  old_fp <- getOption("mostr.fast_path")
  on.exit(options(mostr.fast_path = old_fp), add = TRUE)
  tmap <- c("1" = 2, "2" = 5, "3" = 10, "4" = 14)

  run_downstream <- function(fp) {
    options(mostr.fast_path = fp)
    s_ind <- sops(fit_cov, times = 1:4)
    s_avg <- avg_sops(fit_cov, variables = list(tx = c(0, 1)), times = 1:4)
    s_avg_by <- avg_sops(fit_cov, variables = list(tx = c(0, 1)), by = "site", times = 1:4)
    s_interp <- interpolate_sops(s_avg, time_map = tmap, baseline_time = 0, target_times = c(0, 3, 7, 14))
    st_ind <- state_time(fit_cov, times = 1:4, time_map = tmap, baseline_time = 0)
    st_avg_disc <- avg_state_time(fit_cov, variables = list(tx = c(0, 1)), times = 1:4)
    st_avg_rt <- avg_state_time(fit_cov, variables = list(tx = c(0, 1)), times = 1:4, time_map = tmap, baseline_time = 0)
    cmp_ind <- comparisons(fit_cov, variables = list(tx = c(0, 1)), estimand = "time_benefit", times = 1:4, time_map = tmap, baseline_time = 0)
    cmp_sop <- avg_comparisons(fit_cov, variables = list(tx = c(0, 1)), estimand = "sop", times = 1:4)
    cmp_tis <- avg_comparisons(fit_cov, variables = list(tx = c(0, 1)), estimand = "time_in_state", times = 1:4, time_map = tmap, baseline_time = 0)
    cmp_tb_disc <- avg_comparisons(fit_cov, variables = list(tx = c(0, 1)), estimand = "time_benefit", times = 1:4)
    cmp_tb_rt <- avg_comparisons(fit_cov, variables = list(tx = c(0, 1)), estimand = "time_benefit", times = 1:4, time_map = tmap, baseline_time = 0)

    # MVN inference parity with identical seed
    inf_s_ind <- inferences(s_ind, method = "mvn", n_draws = 15L, seed = 7L)
    inf_s_avg <- inferences(s_avg, method = "mvn", n_draws = 15L, seed = 7L, return_draws = TRUE)
    inf_s_interp <- interpolate_sops(inf_s_avg, time_map = tmap, baseline_time = 0, target_times = c(0, 3, 7, 14))
    inf_st_ind <- inferences(st_ind, method = "mvn", n_draws = 15L, seed = 7L)
    inf_st_rt <- inferences(st_avg_rt, method = "mvn", n_draws = 15L, seed = 7L)
    inf_cmp_ind <- inferences(cmp_ind, method = "mvn", n_draws = 15L, seed = 7L)
    inf_cmp_tis <- inferences(cmp_tis, method = "mvn", n_draws = 15L, seed = 7L)
    inf_cmp_tb_disc <- inferences(cmp_tb_disc, method = "mvn", n_draws = 15L, seed = 7L)
    inf_cmp_tb_rt <- inferences(cmp_tb_rt, method = "mvn", n_draws = 15L, seed = 7L)

    # Also test user-supplied newdata with missing starts!
    nd <- dat[dat$id %in% c(1L, miss_start_ids[1:3]) & dat$time == 1L, , drop = FALSE]
    nd_avg <- avg_sops(fit_cov, newdata = nd, variables = list(tx = c(0, 1)), times = 1:4)
    nd_st_rt <- avg_state_time(fit_cov, newdata = nd, variables = list(tx = c(0, 1)), times = 1:4, time_map = tmap, baseline_time = 0)
    nd_inf_rt <- inferences(nd_st_rt, method = "mvn", n_draws = 15L, seed = 7L)

    list(
      s_ind = s_ind, s_avg = s_avg, s_avg_by = s_avg_by, s_interp = s_interp,
      st_ind = st_ind, st_avg_disc = st_avg_disc, st_avg_rt = st_avg_rt,
      cmp_ind = cmp_ind, cmp_sop = cmp_sop, cmp_tis = cmp_tis,
      cmp_tb_disc = cmp_tb_disc, cmp_tb_rt = cmp_tb_rt,
      inf_s_ind = inf_s_ind, inf_s_avg = inf_s_avg, inf_s_interp = inf_s_interp,
      inf_st_ind = inf_st_ind, inf_st_rt = inf_st_rt, inf_cmp_ind = inf_cmp_ind,
      inf_cmp_tis = inf_cmp_tis, inf_cmp_tb_disc = inf_cmp_tb_disc, inf_cmp_tb_rt = inf_cmp_tb_rt,
      nd_avg = nd_avg, nd_st_rt = nd_st_rt, nd_inf_rt = nd_inf_rt
    )
  }

  r_fast <- run_downstream(TRUE)
  r_slow <- run_downstream(FALSE)

  for (nm in names(r_fast)) {
    expect_equal(r_fast[[nm]]$estimate, r_slow[[nm]]$estimate, tolerance = 1e-12, label = paste0(nm, "$estimate"))
    if ("std.error" %in% names(r_fast[[nm]])) {
      expect_equal(r_fast[[nm]]$std.error, r_slow[[nm]]$std.error, tolerance = 1e-12, label = paste0(nm, "$std.error"))
      expect_equal(r_fast[[nm]]$conf.low, r_slow[[nm]]$conf.low, tolerance = 1e-12, label = paste0(nm, "$conf.low"))
      expect_equal(r_fast[[nm]]$conf.high, r_slow[[nm]]$conf.high, tolerance = 1e-12, label = paste0(nm, "$conf.high"))
    }
  }
})

# =============================================================================
# Cell 5: Penalized Spline s() + non_po + Ocens + start_states + REML Oracle
#         + MVN / FWB / Bootstrap + n_obs == 0 with non_po
# =============================================================================

test_that("Cell 5: s(time) + non_po + Ocens + start_states matches brute-force penalized NLL oracle", {
  skip_on_cran() # Heavy nonpo REML + bootstrap/FWB verification.
  dat <- oracle_sim_markov(n_pat = 80L, n_times = 5L, seed = 11L)
  dat$lo <- dat$y
  dat$hi <- dat$y

  for (pid in seq_len(80L)) {
    idx <- which(dat$id == pid)
    if (pid %% 8L == 0L) {
      dat$yprev[idx[1L]] <- NA
    }
    if (length(idx) >= 3L && pid %% 5L == 0L) {
      dat$lo[idx[2L]] <- 1L
      dat$hi[idx[2L]] <- 2L
      dat$yprev[idx[3L]] <- NA
    }
    if (length(idx) >= 4L && pid %% 7L == 0L) {
      dat$lo[idx[3L]] <- NA_integer_
      dat$hi[idx[3L]] <- NA_integer_
      dat$yprev[idx[4L]] <- NA
    }
  }

  fit <- mostm(
    Ocens(lo, hi) ~ yprev + s(time, k = 4) + tx + x,
    non_po = ~ tx,
    data = dat,
    id_var = "id",
    absorb = "3",
    engine = "mostr",
    start_states = c("1", "2"),
    start_formula = ~ x
  )
  expect_s3_class(fit, "mostr_fit")
  expect_true(mostr_is_nonpo_fit(fit))
  expect_true(markov_is_path_fit(fit))
  expect_true(all(is.finite(stats::coef(fit))))
  expect_true(all(diag(stats::vcov(fit)) > 0))
  expect_true(all(c("y>=2", "y>=3") %in% names(stats::coef(fit))))
  expect_false(any(grepl("log_gap_|alpha_mid|^delta\\[", names(stats::coef(fit)))))
  expect_identical(rownames(stats::vcov(fit)), names(stats::coef(fit)))
  expect_identical(rownames(summary(fit)$coefficients), names(stats::coef(fit)))

  # Plain-R brute-force `expand.grid()` oracle for penalized NLL at fitted sp
  si <- markov_start_states_info(fit)
  spec <- fit$nonpo_spec
  sp_hat <- as.double(fit$sp)
  # Assemble exact penalty matrix S_lam = sum_l sp_l * S_l from spec$S_list
  # (spec$S_list indexes internal unconstrained `fit$theta_internal`)
  n_par <- length(fit$theta_internal)
  S_lam <- matrix(0, nrow = n_par, ncol = n_par)
  for (l in seq_along(spec$S_list)) {
    pb <- spec$S_list[[l]]
    idx_p <- as.integer(pb$idx) + 1L
    S_lam[idx_p, idx_p] <- S_lam[idx_p, idx_p] + sp_hat[l] * pb$S
  }

  # Precompute design rows for every (row, yprev) pair once via fit's basis
  trans_nonpo <- function(theta, prev_s, row_df) {
    r_eval <- row_df
    r_eval$yprev <- factor(as.character(prev_s), levels = levels(dat$yprev))
    des <- mostr_nonpo_eval_design(fit, r_eval)
    eta <- mostr_nonpo_eval_eta(spec, des$X_loc, des$Z_npo, theta)
    as.numeric(lp_to_probs(eta, ncol(eta)))
  }

  ids <- unique(dat$id)
  ll_brute <- function(theta) {
    sum(vapply(ids, function(pid) {
      sub <- dat[dat$id == pid, , drop = FALSE]
      sw <- if (as.character(pid) %in% rownames(si$patient_weights)) {
        as.numeric(si$patient_weights[as.character(pid), ])
      } else {
        NULL
      }
      oracle_patient_loglik(
        sub, theta, sub$lo, sub$hi,
        absorb_state = 3L, start_w = sw, trans_fn = trans_nonpo
      )
    }, numeric(1)))
  }

  # 1. Exact logLik match at fitted internal theta
  theta_fit <- unname(fit$theta_internal)
  expect_equal(as.numeric(stats::logLik(fit)), ll_brute(theta_fit), tolerance = 1e-10)

  # 2. Penalized NLL gradient must be ~0 at theta_fit (proving exact optimality!)
  pnll <- function(theta) {
    -ll_brute(theta) + 0.5 * drop(crossprod(theta, S_lam %*% theta))
  }
  eps <- 1e-5
  grad_pen <- vapply(seq_len(n_par), function(j) {
    step <- numeric(n_par)
    step[j] <- eps
    (pnll(theta_fit + step) - pnll(theta_fit - step)) / (2 * eps)
  }, numeric(1))
  expect_true(max(abs(grad_pen)) < 1e-4)

  # 3. fast_path TRUE vs FALSE parity (< 1e-12) for non_po + s() + start_states
  old_fp <- getOption("mostr.fast_path")
  on.exit(options(mostr.fast_path = old_fp), add = TRUE)
  tmap <- c("1" = 2, "2" = 5, "3" = 9, "4" = 12, "5" = 15)

  options(mostr.fast_path = TRUE)
  a_fast <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:5)
  st_fast <- avg_state_time(fit, variables = list(tx = c(0, 1)), times = 1:5, time_map = tmap, baseline_time = 0)
  tb_fast <- avg_comparisons(fit, variables = list(tx = c(0, 1)), estimand = "time_benefit", times = 1:5, time_map = tmap, baseline_time = 0)
  m_a_fast <- inferences(a_fast, method = "mvn", n_draws = 12L, seed = 1L)
  m_st_fast <- inferences(st_fast, method = "mvn", n_draws = 12L, seed = 1L)
  m_tb_fast <- inferences(tb_fast, method = "mvn", n_draws = 12L, seed = 1L)

  options(mostr.fast_path = FALSE)
  a_slow <- avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:5)
  st_slow <- avg_state_time(fit, variables = list(tx = c(0, 1)), times = 1:5, time_map = tmap, baseline_time = 0)
  tb_slow <- avg_comparisons(fit, variables = list(tx = c(0, 1)), estimand = "time_benefit", times = 1:5, time_map = tmap, baseline_time = 0)
  m_a_slow <- inferences(a_slow, method = "mvn", n_draws = 12L, seed = 1L)
  m_st_slow <- inferences(st_slow, method = "mvn", n_draws = 12L, seed = 1L)
  m_tb_slow <- inferences(tb_slow, method = "mvn", n_draws = 12L, seed = 1L)

  expect_equal(a_fast$estimate, a_slow$estimate, tolerance = 1e-12)
  expect_equal(st_fast$estimate, st_slow$estimate, tolerance = 1e-12)
  expect_equal(tb_fast$estimate, tb_slow$estimate, tolerance = 1e-12)
  expect_equal(m_a_fast$std.error, m_a_slow$std.error, tolerance = 1e-12)
  expect_equal(m_st_fast$std.error, m_st_slow$std.error, tolerance = 1e-12)
  expect_equal(m_tb_fast$std.error, m_tb_slow$std.error, tolerance = 1e-12)

  # 4. FWB and ordinary bootstrap work cleanly on non_po + Ocens + start_states
  options(mostr.fast_path = TRUE)
  fwb_res <- inferences(a_fast, method = "fwb", n_draws = 6L, seed = 1L)
  expect_true(all(is.finite(fwb_res$std.error)))
  expect_true(all(fwb_res$conf.low <= fwb_res$conf.high))

  fwb_tb <- inferences(tb_fast, method = "fwb", n_draws = 5L, seed = 1L)
  expect_true(all(is.finite(fwb_tb$std.error)))

  boot_res <- inferences(a_fast, method = "bootstrap", n_draws = 5L, seed = 7L)
  expect_true(all(is.finite(boot_res$std.error)))

  # 5. n_obs == 0 with s() + non_po works cleanly (6 visits, odd visits masked -> 3 distinct observed times)
  dat_z <- oracle_sim_markov(n_pat = 70L, n_times = 6L, seed = 7L)
  keep_z <- rep(TRUE, nrow(dat_z))
  for (pid in unique(dat_z$id)) {
    idx <- which(dat_z$id == pid)
    if (length(idx) == 1L) {
      keep_z[idx] <- FALSE
      next
    }
    for (k in seq_along(idx)) {
      if (k %% 2L == 1L) {
        dat_z$y[idx[k]] <- NA_integer_
        if (k < length(idx)) {
          dat_z$yprev[idx[k + 1L]] <- NA
        }
      }
    }
  }
  dat_z <- dat_z[keep_z, , drop = FALSE]
  rownames(dat_z) <- NULL
  expect_equal(sum(!is.na(dat_z$y) & !is.na(dat_z$yprev)), 0L)
  fit_z_npo <- mostm(
    ordered(y) ~ yprev + s(time, k = 4) + tx,
    non_po = ~ tx,
    data = dat_z,
    id_var = "id",
    absorb = "3",
    engine = "mostr"
  )
  expect_equal(nrow(fit_z_npo$x), 0L)
  expect_true(all(is.finite(stats::coef(fit_z_npo))))
  expect_true(all(diag(stats::vcov(fit_z_npo)) > 0))
  expect_no_error(utils::capture.output(print(fit_z_npo)))
  expect_no_error(utils::capture.output(print(summary(fit_z_npo))))
})

# =============================================================================
# Cell 6: Plain-R Iterative Path-Reweighting EM Equivalence Test
# =============================================================================

test_that("Cell 6: plain-R textbook EM fixed point matches compiled engine = 'mostr' MLE (< 1e-6)", {
  skip_on_cran() # Iterative EM convergence check.
  dat <- oracle_sim_markov(n_pat = 55L, n_times = 4L, seed = 7L)
  # Add intermittent NAs, Ocens ranges, AND unknown starting states
  dat$lo <- dat$y
  dat$hi <- dat$y
  for (pid in seq_len(55L)) {
    idx <- which(dat$id == pid)
    if (pid <= 8L) {
      dat$yprev[idx[1L]] <- NA
    }
    if (length(idx) >= 3L && pid %% 4L == 0L) {
      dat$lo[idx[2L]] <- NA_integer_
      dat$hi[idx[2L]] <- NA_integer_
      dat$yprev[idx[3L]] <- NA
    }
    if (length(idx) >= 4L && pid %% 5L == 0L) {
      dat$lo[idx[3L]] <- 1L
      dat$hi[idx[3L]] <- 2L
      dat$yprev[idx[4L]] <- NA
    }
  }

  fit <- mostm(
    Ocens(lo, hi) ~ yprev + time + tx + x,
    data = dat,
    id_var = "id",
    absorb = "3",
    engine = "mostr",
    start_states = c("1", "2"),
    start_formula = ~ 1
  )
  si <- markov_start_states_info(fit)
  w_start <- as.numeric(si$model$weights)

  # Pre-enumerate all valid paths per patient with `expand.grid()` once
  ids <- unique(dat$id)
  pat_paths <- lapply(ids, function(pid) {
    sub <- dat[dat$id == pid, , drop = FALSE]
    sub <- sub[order(sub$time), , drop = FALSE]
    n_r <- nrow(sub)
    yprev1 <- suppressWarnings(as.integer(as.character(sub$yprev[1L])))
    allowed <- vector("list", n_r + 1L)
    allowed[[1L]] <- if (is.na(yprev1)) c(1L, 2L) else yprev1
    for (t in seq_len(n_r)) {
      if (is.na(sub$lo[t])) {
        allowed[[t + 1L]] <- c(1L, 2L)
      } else {
        st <- seq.int(sub$lo[t], sub$hi[t])
        if (t < n_r) st <- setdiff(st, 3L)
        allowed[[t + 1L]] <- st
      }
    }
    list(
      sub = sub,
      miss_start = is.na(yprev1),
      paths = as.matrix(do.call(expand.grid, c(allowed, list(KEEP.OUT.ATTRS = FALSE))))
    )
  })

  # Textbook EM loop:
  # E-step: weight every (t, yprev, y) transition by posterior path probabilities
  # M-step: maximize complete-data weighted ordinal logit log-likelihood
  theta <- c(0.0, -1.5, 0.0, 0.0, 0.0, 0.0)
  for (em_it in seq_len(200L)) {
    # E-step: collect weighted complete transitions (y, yprev, time, tx, x, w)
    y_e <- integer()
    yp_e <- integer()
    tm_e <- numeric()
    tx_e <- numeric()
    x_e <- numeric()
    w_e <- numeric()

    for (pp in pat_paths) {
      sub <- pp$sub
      paths <- pp$paths
      n_r <- nrow(sub)
      p_w <- numeric(nrow(paths))
      for (k in seq_len(nrow(paths))) {
        seq_k <- paths[k, ]
        pr <- if (pp$miss_start) w_start[seq_k[1L]] else 1.0
        for (t in seq_len(n_r)) {
          pr <- pr * oracle_trans_probs_po(theta, seq_k[t], sub$time[t], sub$tx[t], sub$x[t])[seq_k[t + 1L]]
        }
        p_w[k] <- pr
      }
      p_w <- p_w / sum(p_w)
      for (t in seq_len(n_r)) {
        for (k in seq_len(nrow(paths))) {
          if (p_w[k] > 0) {
            y_e <- c(y_e, paths[k, t + 1L])
            yp_e <- c(yp_e, paths[k, t])
            tm_e <- c(tm_e, sub$time[t])
            tx_e <- c(tx_e, sub$tx[t])
            x_e <- c(x_e, sub$x[t])
            w_e <- c(w_e, p_w[k])
          }
        }
      }
    }

    # M-step: maximize weighted complete-data ordinal logit log-likelihood
    # with exact analytic gradient so BFGS reaches < 1e-12 precision.
    X_m <- cbind(as.numeric(yp_e == 2L), tm_e, tx_e, x_e)
    q_nll <- function(th) {
      lp <- as.numeric(X_m %*% th[3:6])
      p_ge2 <- stats::plogis(th[1L] + lp)
      p_ge3 <- stats::plogis(th[2L] + lp)
      prob <- ifelse(y_e == 1L, 1 - p_ge2, ifelse(y_e == 2L, p_ge2 - p_ge3, p_ge3))
      if (any(prob <= 0)) return(1e12)
      -sum(w_e * log(prob))
    }
    q_grad <- function(th) {
      lp <- as.numeric(X_m %*% th[3:6])
      F1 <- stats::plogis(th[1L] + lp)
      F2 <- stats::plogis(th[2L] + lp)
      dF1 <- F1 * (1 - F1)
      dF2 <- F2 * (1 - F2)
      prob <- ifelse(y_e == 1L, 1 - F1, ifelse(y_e == 2L, F1 - F2, F2))
      d_a1 <- ifelse(y_e == 1L, -dF1, ifelse(y_e == 2L, dF1, 0)) / prob
      d_a2 <- ifelse(y_e == 1L, 0, ifelse(y_e == 2L, -dF2, dF2)) / prob
      d_lp <- d_a1 + d_a2
      -c(sum(w_e * d_a1), sum(w_e * d_a2), as.numeric(crossprod(X_m, w_e * d_lp)))
    }
    opt <- stats::optim(
      theta,
      q_nll,
      gr = q_grad,
      method = "BFGS",
      control = list(reltol = 1e-14, maxit = 200L)
    )
    diff_max <- max(abs(opt$par - theta))
    theta <- opt$par
    if (diff_max < 1e-10) break
  }

  expect_equal(unname(stats::coef(fit)), theta, tolerance = 1e-6)
  ll_em <- sum(vapply(ids, function(pid) {
    sub <- dat[dat$id == pid, , drop = FALSE]
    sw <- if (as.character(pid) %in% rownames(si$patient_weights)) {
      as.numeric(si$patient_weights[as.character(pid), ])
    } else {
      NULL
    }
    oracle_patient_loglik(sub, theta, sub$lo, sub$hi, absorb_state = 3L, start_w = sw, use_x = TRUE)
  }, numeric(1)))
  expect_equal(as.numeric(stats::logLik(fit)), ll_em, tolerance = 1e-8)
})
