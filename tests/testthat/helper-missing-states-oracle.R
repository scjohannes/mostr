# Plain-R brute-force path-enumeration oracle for intermittent missingness.
# Calls ZERO package code so maintainers can verify every likelihood term,
# derivative, REML objective, and Bayes-rule start-weight update by eye.

oracle_nonpo_cutpoints <- function(
  theta, K, kmid, p_loc, q_tot = 0L,
  term_z_start = integer(), term_z_len = integer(), term_B_list = list(),
  z_row = numeric(0)
) {
  M <- K - 1L
  G <- K - 2L
  alpha_mid <- theta[1L]
  delta <- if (G > 0L) theta[(1L + p_loc + 1L):(1L + p_loc + G)] else numeric(0)
  u <- delta
  if (q_tot > 0L && length(term_B_list) > 0L && G > 0L) {
    gamma <- theta[(1L + p_loc + G + 1L):length(theta)]
    g_off <- 0L
    for (tm in seq_along(term_B_list)) {
      zs <- term_z_start[tm]
      qt <- term_z_len[tm]
      Bt <- term_B_list[[tm]]
      ks <- ncol(Bt)
      Wt <- matrix(gamma[g_off + seq_len(qt * ks)], nrow = qt, ncol = ks)
      g_off <- g_off + qt * ks
      z_sub <- z_row[zs + seq_len(qt)]
      u <- u + as.numeric(Bt %*% as.numeric(crossprod(Wt, z_sub)))
    }
  }
  gaps <- exp(u)
  cuts <- numeric(M)
  cuts[kmid] <- alpha_mid
  if (kmid > 1L) {
    for (m in (kmid - 1L):1L) cuts[m] <- cuts[m + 1L] + gaps[m]
  }
  if (kmid < M) {
    for (m in (kmid + 1L):M) cuts[m] <- cuts[m - 1L] - gaps[m - 1L]
  }
  cuts
}

oracle_cell_prob <- function(cuts, eta, y) {
  M <- length(cuts)
  c_lo <- if (y > 1L) stats::plogis(cuts[y - 1L] + eta) else 1
  c_hi <- if (y <= M) stats::plogis(cuts[y] + eta) else 0
  c_lo - c_hi
}

# Brute-force expand.grid() probability of one stretch (PO or log-spacing non-PO).
oracle_stretch_prob <- function(
  K, lo, hi, absorb, x_gap, step_rows,
  first_row = NA_integer_, first_prev = NA_integer_, x_prev = NULL,
  start_w = NULL, shift = 0,
  alpha = NULL, beta = numeric(0),
  nonpo = NULL, z_gap = NULL, first_z_row = NA_integer_, step_z_rows = NULL
) {
  steps <- length(lo)
  ranges <- lapply(seq_len(steps), function(t) seq.int(lo[t], hi[t]))
  start_cand <- if (is.null(start_w)) {
    if (is.na(first_prev)) 1L else first_prev
  } else {
    which(start_w > 0)
  }
  grid <- expand.grid(c(list(y0 = start_cand), ranges), KEEP.OUT.ATTRS = FALSE)
  total <- 0
  for (r in seq_len(nrow(grid))) {
    y_path <- as.integer(grid[r, ])
    p_path <- if (is.null(start_w)) 1 else start_w[y_path[1L]]
    for (t in seq_len(steps)) {
      j_prev <- y_path[t]
      y_cur <- y_path[t + 1L]
      if (t > 1L && (j_prev %in% absorb)) {
        p_path <- p_path * as.numeric(y_cur == j_prev)
      } else {
        row_idx <- if (t == 1L && is.null(start_w)) first_row else step_rows[t, j_prev]
        x_row <- x_gap[row_idx, ]
        if (!is.null(x_prev)) x_row <- x_row + x_prev[j_prev, ]
        if (is.null(nonpo)) {
          cuts <- alpha
          eta <- sum(x_row * beta) + shift
        } else {
          z_idx <- if (t == 1L && is.null(start_w)) first_z_row else step_z_rows[t, j_prev]
          z_row <- if (nonpo$q_tot > 0L) z_gap[z_idx, ] else numeric(0)
          cuts <- oracle_nonpo_cutpoints(
            nonpo$theta, K, nonpo$kmid, nonpo$p_loc, nonpo$q_tot,
            nonpo$term_z_start, nonpo$term_z_len, nonpo$term_B_list, z_row
          )
          eta <- sum(x_row * nonpo$beta) + shift
        }
        p_path <- p_path * oracle_cell_prob(cuts, eta, y_cur)
      }
      if (p_path == 0) break
    }
    total <- total + p_path
  }
  total
}

oracle_fd_grad <- function(fn, x, eps = 1e-6) {
  g <- numeric(length(x))
  for (i in seq_along(x)) {
    dx <- numeric(length(x))
    dx[i] <- eps
    g[i] <- (fn(x + dx) - fn(x - dx)) / (2 * eps)
  }
  g
}

oracle_fd_hess_from_grad <- function(grad_fn, x, eps = 1e-6) {
  p <- length(x)
  H <- matrix(0, p, p)
  for (i in seq_len(p)) {
    dx <- numeric(p)
    dx[i] <- eps
    H[, i] <- (grad_fn(x + dx) - grad_fn(x - dx)) / (2 * eps)
  }
  0.5 * (H + t(H))
}
