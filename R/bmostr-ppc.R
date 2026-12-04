# Forward-simulated and one-step posterior predictive checks
# (`posterior_predict()`) for `bmostr_fit` models (`engine = "bmostr"`).
#
# Returns a plain integer `[S x N_col]` matrix (state codes `1..K` matching
# `seq_along(object$yunique)`) accepted directly by `bayesplot::ppc_*()`,
# with aligned `y`, `ylevels`, `newdata`, `type`, `re_mode`, `draw_indices`,
# `chain`, and `iteration` attributes.

# =============================================================================
# Validation & Argument Helpers
# =============================================================================

bmostr_ppc_match_arg <- function(arg, choices, arg_name) {
  if (!is.character(arg) || length(arg) == 0L || anyNA(arg)) {
    mostr_abort(
      "`",
      arg_name,
      "` must be one of ",
      paste0("\"", choices, "\"", collapse = ", "),
      "."
    )
  }
  val <- arg[1L]
  if (!val %in% choices) {
    mostr_abort(
      "`",
      arg_name,
      "` must be one of ",
      paste0("\"", choices, "\"", collapse = ", "),
      ", not \"",
      val,
      "\"."
    )
  }
  val
}

bmostr_ppc_validate_n_draws <- function(n_draws) {
  if (is.null(n_draws)) {
    return(NULL)
  }
  if (
    !is.numeric(n_draws) ||
      length(n_draws) != 1L ||
      !is.finite(n_draws) ||
      n_draws < 1 ||
      n_draws != as.integer(n_draws)
  ) {
    mostr_abort("`n_draws` must be a positive integer or NULL.")
  }
  as.integer(n_draws)
}

bmostr_ppc_response_name <- function(object) {
  if (is.character(object$yname) && length(object$yname) == 1L && nzchar(object$yname)) {
    return(object$yname)
  }
  if (inherits(object$formula, "formula") && length(object$formula) == 3L) {
    vars <- all.vars(object$formula[[2L]])
    if (length(vars) >= 1L) {
      return(vars[1L])
    }
  }
  NULL
}

# Encode an observed outcome column to integer codes `1..K` matching `ylevels`.
# Preserves `NA`s cleanly and aborts if non-missing values fall outside `ylevels`.
bmostr_ppc_encode_y <- function(y_col, ylevels, yname = "y") {
  if (is.null(y_col)) {
    return(NULL)
  }
  ch <- as_state_labels(y_col)
  ch[is.na(y_col)] <- NA_character_
  codes <- match(ch, ylevels)
  bad <- !is.na(ch) & is.na(codes)
  if (any(bad)) {
    bad_vals <- unique(ch[bad])
    mostr_abort(
      "Column `",
      yname,
      "` contains state(s) not present in the fitted model: ",
      paste0("\"", utils::head(bad_vals, 5L), "\"", collapse = ", "),
      if (length(bad_vals) > 5L) " ..." else "",
      "."
    )
  }
  as.integer(codes)
}

# Encode exact observed outcomes for a `bmostr_fit`, supporting both plain
# univariate responses and `Ocens(lo, hi)` (where `lo == hi` is exact and
# multi-state ranges `lo != hi` or `NA` return `NA_integer_`).
bmostr_ppc_encode_obs_response <- function(object, df, yname, ylevels) {
  if (!is.data.frame(df) || nrow(df) == 0L) {
    return(NULL)
  }
  if (
    !is.null(object) &&
      inherits(object$fixed_formula, "formula") &&
      length(object$fixed_formula) == 3L &&
      markov_is_ocens_call(object$fixed_formula[[2L]])
  ) {
    rng <- tryCatch(
      markov_state_ranges(object$fixed_formula, df, environment(object$formula)),
      error = function(e) NULL
    )
    if (is.null(rng)) {
      return(NULL)
    }
    exact <- !is.na(rng$lo) & rng$lo == rng$hi
    out <- rep(NA_integer_, nrow(df))
    if (any(exact)) {
      out[exact] <- as.integer(match(rng$labels[rng$lo[exact]], ylevels))
    }
    return(out)
  }
  if (!is.null(yname) && yname %in% names(df)) {
    return(bmostr_ppc_encode_y(df[[yname]], ylevels, yname = yname))
  }
  NULL
}

# Vectorized categorical sampler over `[S_start * U_miss x S_draws]` probability
# columns (state inner, patient outer), returning `[U_miss x S_draws]` indices
# in `1..S_start`.
bmostr_ppc_sample_categorical <- function(w_mat, U_miss, S_start, S_draws) {
  if (U_miss == 0L || S_draws == 0L) {
    return(matrix(integer(0), nrow = U_miss, ncol = S_draws))
  }
  if (S_start == 1L) {
    return(matrix(1L, nrow = U_miss, ncol = S_draws))
  }
  u_rand <- matrix(stats::runif(U_miss * S_draws), nrow = U_miss, ncol = S_draws)
  res <- matrix(as.integer(S_start), nrow = U_miss, ncol = S_draws)
  cum_p <- matrix(0.0, nrow = U_miss, ncol = S_draws)
  assigned <- matrix(FALSE, nrow = U_miss, ncol = S_draws)
  row_base <- (seq_len(U_miss) - 1L) * S_start
  for (s in seq_len(S_start - 1L)) {
    cum_p <- cum_p + w_mat[row_base + s, , drop = FALSE]
    hit <- !assigned & (u_rand <= cum_p)
    if (any(hit)) {
      res[hit] <- as.integer(s)
      assigned[hit] <- TRUE
    }
  }
  res
}

# Resolve `times` and `time_info` for `bmostr_fit`, handling numeric, character,
# and factor visit times consistently with `resolve_sop_times()`.
bmostr_ppc_resolve_times <- function(object, ref_data, times, time_var) {
  time_info <- get_time_info(object, ref_data, time_var)
  # `get_model_factor_levels()` checks `mostr_fit` but not `bmostr_fit`;
  # pick up factor time levels stored on `object$xlevels` here as well.
  if (!isTRUE(time_info$is_factor) && !is.null(object$xlevels[[time_var]])) {
    ref_t <- if (!is.null(ref_data) && time_var %in% names(ref_data)) {
      ref_data[[time_var]]
    } else {
      NULL
    }
    fitted_t <- markov_model_refit_data(object)[[time_var]]
    if (is.factor(fitted_t) || is.factor(ref_t) || is.null(ref_t)) {
      time_info <- list(
        is_factor = TRUE,
        levels = as.character(object$xlevels[[time_var]]),
        ordered = is.ordered(ref_t)
      )
    }
  }

  if (is.null(times)) {
    if (isTRUE(time_info$is_factor)) {
      times <- time_info$levels
    } else if (!is.null(ref_data) && time_var %in% names(ref_data)) {
      t_vals <- ref_data[[time_var]]
      t_vals <- t_vals[!is.na(t_vals)]
      if (length(t_vals) == 0L) {
        mostr_abort(
          "`times` must be specified when `",
          time_var,
          "` has no non-missing values."
        )
      }
      times <- sort(unique(t_vals))
    } else {
      mostr_abort(
        "`times` must be specified when `",
        time_var,
        "` is not available in the model data."
      )
    }
  }

  if (length(times) == 0L || anyNA(times)) {
    mostr_abort("`times` must be a non-empty vector without missing values.")
  }

  if (isTRUE(time_info$is_factor)) {
    times <- coerce_visit_times(times, time_info, time_var)
    if (anyDuplicated(as.character(times))) {
      mostr_abort("`times` must not contain duplicate values.")
    }
  } else if (is.numeric(times)) {
    t_num <- as.double(times)
    if (any(!is.finite(t_num))) {
      mostr_abort("Numeric `times` must contain only finite values.")
    }
    if (anyDuplicated(t_num)) {
      mostr_abort("`times` must not contain duplicate values.")
    }
    if (length(t_num) > 1L && any(diff(t_num) <= 0)) {
      mostr_abort("Numeric `times` must be strictly increasing.")
    }
  } else {
    if (anyDuplicated(as.character(times))) {
      mostr_abort("`times` must not contain duplicate values.")
    }
  }

  list(times = times, time_info = time_info)
}

# Match vector `x` against `resolved_times`, returning 1-based indices (or NA).
bmostr_ppc_match_time <- function(x, resolved_times, time_info) {
  if (isTRUE(time_info$is_factor) || !is.numeric(resolved_times)) {
    match(as.character(x), as.character(resolved_times))
  } else {
    match(as.double(x), as.double(resolved_times))
  }
}

# =============================================================================
# Case A Observed + Post-Absorbing Carry-Forward Grid Builder
# =============================================================================

# Reconstruct the observed + post-absorbing-known `(patient, time)` grid on
# `resolved_times` for fitted patients (`newdata = NULL`).
#
# Rules:
# - Every visit directly present in `fit_data` with a non-missing observed state
#   keeps its observed state.
# - If a patient entered an absorbing state `a` at an observed visit `t_a` in
#   `fit_data`, every later time `t > t_a` in `resolved_times` is known to be
#   state `a` (carrying absorbing states forward, matching full trajectories
#   before `prepare_markov_data()` dropped post-absorbing rows).
# - Genuinely unobserved non-absorbing visits (intermittent missingness or
#   right-censoring after a non-absorbing state) remain NA and are masked out so
#   the returned aligned `y` vector contains zero NAs.
bmostr_ppc_build_observed_grid <- function(
  start_profiles,
  fit_data,
  resolved_times,
  time_info,
  id_var,
  time_var,
  yname,
  ylevels,
  absorb_idx,
  object = NULL,
  refit_data = NULL
) {
  n_pat <- nrow(start_profiles)
  n_times <- length(resolved_times)
  pat_ids <- as.character(start_profiles[[id_var]])

  y_grid <- matrix(NA_integer_, nrow = n_pat, ncol = n_times)
  obs_row_grid <- matrix(NA_integer_, nrow = n_pat, ncol = n_times)

  is_path_or_ocens <- !is.null(object) && (
    markov_is_path_fit(object) ||
      (inherits(object$fixed_formula, "formula") &&
        length(object$fixed_formula) == 3L &&
        markov_is_ocens_call(object$fixed_formula[[2L]]))
  )
  obs_src <- if (is_path_or_ocens && is.data.frame(refit_data) && nrow(refit_data) > 0L) {
    refit_data
  } else {
    fit_data
  }
  fit_y <- if (
    is.data.frame(obs_src) &&
      nrow(obs_src) > 0L &&
      id_var %in% names(obs_src) &&
      time_var %in% names(obs_src)
  ) {
    bmostr_ppc_encode_obs_response(object, obs_src, yname, ylevels)
  } else {
    NULL
  }

  if (!is.null(fit_y)) {
    fit_ids <- as.character(obs_src[[id_var]])
    fit_pidx <- match(fit_ids, pat_ids)
    fit_t_raw <- obs_src[[time_var]]
    fit_tidx <- bmostr_ppc_match_time(fit_t_raw, resolved_times, time_info)

    # 1. Fill directly observed visits present on `resolved_times`.
    direct <- which(!is.na(fit_pidx) & !is.na(fit_tidx) & !is.na(fit_y))
    if (length(direct) > 0L) {
      # Keep the first row if duplicate (id, time) pairs exist in `fit_data`.
      slots <- fit_pidx[direct] + n_pat * (fit_tidx[direct] - 1L)
      first_hit <- !duplicated(slots)
      d_use <- direct[first_hit]
      s_use <- slots[first_hit]
      y_grid[s_use] <- fit_y[d_use]
      obs_row_grid[s_use] <- d_use
    }

    # 2. Carry absorbing states forward to all strictly later `resolved_times`.
    if (length(absorb_idx) > 0L) {
      is_num_time <- !isTRUE(time_info$is_factor) &&
        is.numeric(resolved_times) &&
        is.numeric(fit_t_raw)
      is_ranked_factor <- isTRUE(time_info$is_factor) &&
        length(time_info$levels) > 0L

      if (is_num_time || is_ranked_factor) {
        # Rank visits on a common ordered scale (numeric time or factor level
        # index) so absorbing events entered between requested subset visits
        # (for example `D2` when `times = c("D1", "D3", "D5")`) still carry
        # forward to all strictly later visits.
        t_rank_res <- if (is_num_time) {
          as.double(resolved_times)
        } else {
          as.double(match(as.character(resolved_times), time_info$levels))
        }
        t_rank_fit <- if (is_num_time) {
          as.double(fit_t_raw)
        } else {
          as.double(match(as.character(fit_t_raw), time_info$levels))
        }
        obs_abs <- which(
          !is.na(fit_pidx) &
            !is.na(fit_y) &
            (fit_y %in% absorb_idx) &
            is.finite(t_rank_fit)
        )
        if (length(obs_abs) > 0L) {
          # Order by rank so earliest absorbing event wins per patient.
          ord_a <- order(t_rank_fit[obs_abs])
          obs_abs <- obs_abs[ord_a]
          first_p <- !duplicated(fit_pidx[obs_abs])
          obs_abs <- obs_abs[first_p]
          for (row_a in obs_abs) {
            pi <- fit_pidx[row_a]
            t_a <- t_rank_fit[row_a]
            st_a <- fit_y[row_a]
            later <- which(is.finite(t_rank_res) & t_rank_res > t_a & is.na(y_grid[pi, ]))
            if (length(later) > 0L) {
              y_grid[pi, later] <- st_a
            }
          }
        }
      } else {
        # Unranked character time: scan `resolved_times` in declared visit order.
        for (pi in seq_len(n_pat)) {
          row_y <- y_grid[pi, ]
          hit_a <- which(!is.na(row_y) & (row_y %in% absorb_idx))
          if (length(hit_a) > 0L) {
            m0 <- hit_a[1L]
            if (m0 < n_times) {
              st_a <- row_y[m0]
              later <- (m0 + 1L):n_times
              fill_m <- later[is.na(y_grid[pi, later])]
              if (length(fill_m) > 0L) {
                y_grid[pi, fill_m] <- st_a
              }
            }
          }
        }
      }
    }
  }

  # Extract kept `(patient, time)` coordinates in patient-major order:
  # `(i = 1, m = 1..T), (i = 2, m = 1..T), ...`
  keep_mat <- !is.na(y_grid)
  # Transpose to iterate patient-major in R's column-major order.
  keep_t <- t(keep_mat)
  nz <- which(keep_t)
  if (length(nz) == 0L) {
    return(list(
      pat_idx = integer(0),
      time_idx = integer(0),
      y_obs = integer(0),
      obs_row = integer(0),
      y_grid = y_grid
    ))
  }
  time_idx <- ((nz - 1L) %% n_times) + 1L
  pat_idx <- ((nz - 1L) %/% n_times) + 1L
  slots_kept <- pat_idx + n_pat * (time_idx - 1L)

  list(
    pat_idx = as.integer(pat_idx),
    time_idx = as.integer(time_idx),
    y_obs = as.integer(y_grid[slots_kept]),
    obs_row = as.integer(obs_row_grid[slots_kept]),
    y_grid = y_grid
  )
}

# =============================================================================
# Precomputed Parameter Blocks & Random-Effect Sampler
# =============================================================================

# Unpack `[S x P_tot]` `draws_theta` into vectorized BLAS blocks for fast
# multi-draw evaluation without rebuilding `M_all` at every time step.
bmostr_ppc_unpack_theta <- function(spec, theta_sub) {
  S <- nrow(theta_sub)
  p_loc <- spec$p_loc
  M <- spec$M
  G <- spec$G
  kmid <- spec$kmid
  p_npo <- spec$p_npo

  alpha_vec <- as.double(theta_sub[, 1L])
  Beta_mat <- if (p_loc > 0L) {
    bm <- t(theta_sub[, 1L + seq_len(p_loc), drop = FALSE])
    storage.mode(bm) <- "double"
    bm
  } else {
    matrix(0.0, nrow = 0L, ncol = S)
  }

  delta_mat <- if (G > 0L) {
    dm <- theta_sub[, 1L + p_loc + seq_len(G), drop = FALSE]
    storage.mode(dm) <- "double"
    dm
  } else {
    matrix(0.0, nrow = S, ncol = 0L)
  }

  # For pure PO (`p_npo == 0`), threshold offsets `off_mat [S x M]` depend only
  # on draw `s` and are computed once.
  off_mat <- NULL
  M_by_g <- NULL

  if (G > 0L && p_npo == 0L) {
    Delta_s <- exp(pmin(pmax(delta_mat, -50), 50))
    off_mat <- matrix(0.0, nrow = S, ncol = M)
    if (kmid > 1L) {
      for (m in seq(kmid - 1L, 1L, by = -1L)) {
        off_mat[, m] <- off_mat[, m + 1L] + Delta_s[, m]
      }
    }
    if (kmid < M) {
      for (m in seq(kmid + 1L, M, by = 1L)) {
        off_mat[, m] <- off_mat[, m - 1L] - Delta_s[, m - 1L]
      }
    }
  } else if (G > 0L && p_npo > 0L) {
    q_tot <- spec$q_tot
    M_by_g <- replicate(G, matrix(0.0, nrow = q_tot, ncol = S), simplify = FALSE)
    g_pos <- 0L
    for (t_idx in seq_along(spec$term_B_list)) {
      z0 <- spec$term_z_start[t_idx]
      q_t <- spec$term_z_len[t_idx]
      B_t <- spec$term_B_list[[t_idx]] # [G x k_s]
      k_s <- ncol(B_t)
      n_blk <- q_t * k_s
      gamma_blk <- theta_sub[, 1L + p_loc + G + g_pos + seq_len(n_blk), drop = FALSE]
      for (r in seq_len(q_t)) {
        # Column-major W_t(r, b) sits at `(b - 1) * q_t + r`.
        W_r <- gamma_blk[, (seq_len(k_s) - 1L) * q_t + r, drop = FALSE] # [S x k_s]
        contrib_r <- B_t %*% t(W_r) # [G x S]
        for (g in seq_len(G)) {
          M_by_g[[g]][z0 + r, ] <- contrib_r[g, ]
        }
      }
      g_pos <- g_pos + n_blk
    }
  }

  list(
    S = S,
    K = spec$K,
    M = M,
    G = G,
    kmid = kmid,
    p_loc = p_loc,
    p_npo = p_npo,
    alpha_vec = alpha_vec,
    Beta_mat = Beta_mat,
    delta_mat = delta_mat,
    off_mat = off_mat,
    M_by_g = M_by_g
  )
}

# Sample group-level random effects for every RE term across draws `draw_indices`.
#
# - `re_mode = "marginal"`: draws ONE fresh `b_{r,g}^{(s,rep)} ~ N(0, sigma_r^{(s)2})`
#   per unique group key `g` and draw `s`, held constant across all visits `t = 1..T`.
# - `re_mode = "fitted"`: uses the posterior draw `b_{r,g}^{(s)}` for every group
#   level `g` seen during training, and draws fresh `N(0, sigma_r^{(s)2})` (held
#   constant across `t`) for any unseen group level `g`.
# - Any row whose grouping column is absent or `NA` gets its own unique synthetic
#   group key so independent counterfactual profiles never share a single RE draw.
bmostr_ppc_draw_re <- function(
  object,
  data,
  draw_indices,
  re_mode = c("marginal", "fitted"),
  varying_vars = character(0)
) {
  re_mode <- match.arg(re_mode)
  n_rows <- nrow(data)
  S <- length(draw_indices)

  if (!isTRUE(object$re_spec$has_re)) {
    return(list(
      has_re = FALSE,
      static_off = matrix(0.0, nrow = n_rows, ncol = S),
      dynamic_terms = list()
    ))
  }

  terms <- object$re_spec$terms
  n_re <- length(terms)
  re_sd_sub <- object$draws_re_sd[draw_indices, , drop = FALSE]
  storage.mode(re_sd_sub) <- "double"

  static_off <- matrix(0.0, nrow = n_rows, ncol = S)
  dynamic_terms <- list()

  for (r in seq_len(n_re)) {
    tm <- terms[[r]]
    raw_keys <- bmostr_re_group_keys(data, tm$group_vars)
    na_mask <- is.na(raw_keys)
    keys <- raw_keys
    if (any(na_mask)) {
      keys[na_mask] <- paste0(".__ppc_unseen_", which(na_mask), "__")
    }
    u_keys <- unique(keys)
    n_g <- length(u_keys)
    g_idx <- match(keys, u_keys)
    sd_r <- as.double(re_sd_sub[, r])

    # Draw `[n_g x S]` group-level random effects for term `r`.
    b_mat <- matrix(0.0, nrow = n_g, ncol = S)
    if (identical(re_mode, "marginal")) {
      z_std <- matrix(stats::rnorm(n_g * S), nrow = n_g, ncol = S)
      b_mat <- sweep(z_std, 2L, sd_r, "*")
    } else {
      # `re_mode = "fitted"`: use posterior draws for seen levels, fresh draws for unseen.
      # Synthetic unseen keys cannot match real training levels unless colliding;
      # explicitly exclude rows that had NA group keys from matching `tm$levels`.
      u_is_na <- startsWith(u_keys, ".__ppc_unseen_") & endsWith(u_keys, "__")
      matched <- match(u_keys, tm$levels)
      matched[u_is_na] <- NA_integer_
      seen <- which(!is.na(matched))
      unseen <- which(is.na(matched))
      if (length(seen) > 0L) {
        re_post <- object$draws_re[[tm$label]][draw_indices, matched[seen], drop = FALSE]
        b_mat[seen, ] <- t(re_post)
      }
      if (length(unseen) > 0L) {
        z_std <- matrix(stats::rnorm(length(unseen) * S), nrow = length(unseen), ncol = S)
        b_mat[unseen, ] <- sweep(z_std, 2L, sd_r, "*")
      }
    }

    slope_vars_r <- if (!isTRUE(tm$is_intercept) && !is.null(tm$slope_spec$terms)) {
      all.vars(tm$slope_spec$terms)
    } else {
      character(0)
    }
    is_dynamic <- !isTRUE(tm$is_intercept) && any(slope_vars_r %in% varying_vars)

    if (is_dynamic) {
      dynamic_terms[[length(dynamic_terms) + 1L]] <- list(
        term = tm,
        b_mat = b_mat,
        g_idx = g_idx
      )
    } else {
      slope_vals <- bmostr_eval_re_slope(tm, data)
      contrib <- b_mat[g_idx, , drop = FALSE]
      if (!isTRUE(tm$is_intercept)) {
        contrib <- contrib * slope_vals
      }
      static_off <- static_off + contrib
    }
  }

  list(
    has_re = TRUE,
    static_off = static_off,
    dynamic_terms = dynamic_terms
  )
}

# =============================================================================
# Vectorized Exact Non-Crossing Cumulative Logit Sampler
# =============================================================================

# Sample integer states `1..K` for `n_act` active `(row, draw)` pairs using the
# exact logistic latent-variable representation of the non-crossing cumulative
# logit model:
#   P(Y >= m + 1) = plogis(eta_m) = P(L < eta_m),  L ~ Logistic(0, 1)
# Because Delta_g = exp(u_g) > 0, eta_1 >= eta_2 >= ... >= eta_M everywhere, so
#   Y = 1 + sum_{m = 1}^M I(L < eta_m)
# is exact with zero threshold crossing, zero plogis() overflow/underflow, and
# zero probability normalization error.
bmostr_ppc_sample_states_chunk <- function(
  packed,
  X_loc,
  Z_npo,
  row_act,
  s_act,
  re_off_act
) {
  n_act <- length(row_act)
  if (n_act == 0L) {
    return(integer(0))
  }
  R <- nrow(X_loc)
  S_use <- ncol(packed$Beta_mat)
  M <- packed$M
  G <- packed$G
  kmid <- packed$kmid

  # Chunk over draws inside `S_use` only when `R * S_use` would be very large,
  # keeping peak memory bounded while preserving single-BLAS speed on typical sizes.
  max_cells <- 2000000L
  if (as.double(R) * as.double(S_use) <= max_cells || S_use == 1L) {
    flat_idx <- row_act + R * (s_act - 1L)
    eta_mid <- packed$alpha_vec[s_act] + re_off_act
    if (packed$p_loc > 0L) {
      eta_mat <- X_loc %*% packed$Beta_mat
      eta_mid <- eta_mid + eta_mat[flat_idx]
    }
    L <- stats::rlogis(n_act)
    if (M == 1L) {
      return(1L + as.integer(L < eta_mid))
    }
    if (packed$p_npo == 0L) {
      y_new <- rep.int(1L, n_act)
      off_mat <- packed$off_mat
      for (m_k in seq_len(M)) {
        y_new <- y_new + as.integer(L < (eta_mid + off_mat[s_act, m_k]))
      }
      return(y_new)
    }
    # Non-PO log-spacings.
    Delta_act <- matrix(0.0, nrow = n_act, ncol = G)
    delta_mat <- packed$delta_mat
    M_by_g <- packed$M_by_g
    for (g in seq_len(G)) {
      U_g_mat <- Z_npo %*% M_by_g[[g]]
      u_g <- delta_mat[s_act, g] + U_g_mat[flat_idx]
      Delta_act[, g] <- exp(pmin(pmax(u_g, -50), 50))
    }
    off_act <- matrix(0.0, nrow = n_act, ncol = M)
    if (kmid > 1L) {
      for (m in seq(kmid - 1L, 1L, by = -1L)) {
        off_act[, m] <- off_act[, m + 1L] + Delta_act[, m]
      }
    }
    if (kmid < M) {
      for (m in seq(kmid + 1L, M, by = 1L)) {
        off_act[, m] <- off_act[, m - 1L] - Delta_act[, m - 1L]
      }
    }
    y_new <- rep.int(1L, n_act)
    for (m_k in seq_len(M)) {
      y_new <- y_new + as.integer(L < (eta_mid + off_act[, m_k]))
    }
    return(y_new)
  }

  # Draw-chunked path for very large `(R, S)` problems.
  chunk_s <- max(1L, as.integer(floor(max_cells / max(1L, R))))
  y_out <- integer(n_act)
  starts <- seq.int(1L, S_use, by = chunk_s)
  for (s1 in starts) {
    s2 <- min(S_use, s1 + chunk_s - 1L)
    hit <- which(s_act >= s1 & s_act <= s2)
    if (length(hit) == 0L) {
      next
    }
    sub_s <- s1:s2
    packed_sub <- list(
      S = length(sub_s),
      K = packed$K,
      M = M,
      G = G,
      kmid = kmid,
      p_loc = packed$p_loc,
      p_npo = packed$p_npo,
      alpha_vec = packed$alpha_vec[sub_s],
      Beta_mat = packed$Beta_mat[, sub_s, drop = FALSE],
      delta_mat = if (G > 0L) packed$delta_mat[sub_s, , drop = FALSE] else packed$delta_mat,
      off_mat = if (!is.null(packed$off_mat)) packed$off_mat[sub_s, , drop = FALSE] else NULL,
      M_by_g = if (!is.null(packed$M_by_g)) {
        lapply(packed$M_by_g, function(mg) mg[, sub_s, drop = FALSE])
      } else {
        NULL
      }
    )
    y_out[hit] <- bmostr_ppc_sample_states_chunk(
      packed = packed_sub,
      X_loc = X_loc,
      Z_npo = Z_npo,
      row_act = row_act[hit],
      s_act = s_act[hit] - s1 + 1L,
      re_off_act = re_off_act[hit]
    )
  }
  y_out
}

# =============================================================================
# Time-Varying Covariate Detection & Visit Frame Builder
# =============================================================================

# Detect model covariate columns (excluding time, gap, id, lag states, response)
# that actually vary within at least one patient across `panel_data`.
bmostr_ppc_detect_varying_covariates <- function(object, panel_data, settings) {
  if (is.null(panel_data) || !is.data.frame(panel_data) || nrow(panel_data) <= 1L) {
    return(character(0))
  }
  id_var <- settings$id_var
  if (is.null(id_var) || !id_var %in% names(panel_data)) {
    return(character(0))
  }
  model_vars <- markov_model_variables(object) %||% character(0)
  skip_vars <- c(
    settings$id_var,
    settings$time_var,
    settings$gap_var,
    settings$p_var,
    settings$p2_var,
    bmostr_ppc_response_name(object)
  )
  cand <- intersect(setdiff(model_vars, skip_vars), names(panel_data))
  if (length(cand) == 0L) {
    return(character(0))
  }

  ids <- as.character(panel_data[[id_var]])
  first_pos <- match(ids, ids)
  varying <- character(0)
  for (col in cand) {
    v <- panel_data[[col]]
    v_first <- v[first_pos]
    differs <- if (is.numeric(v)) {
      any((is.na(v) != is.na(v_first)) | (!is.na(v) & v != v_first))
    } else {
      c_v <- as.character(v)
      c_f <- as.character(v_first)
      any((is.na(c_v) != is.na(c_f)) | (!is.na(c_v) & c_v != c_f))
    }
    if (isTRUE(differs)) {
      varying <- c(varying, col)
    }
  }
  varying
}

# Build per-visit `[n_pat]` data frames carrying last observed time-varying
# covariate values forward whenever `varying_cols` is non-empty.
bmostr_ppc_build_visit_covariates <- function(
  start_profiles,
  panel_data,
  resolved_times,
  time_info,
  id_var,
  time_var,
  varying_cols
) {
  n_pat <- nrow(start_profiles)
  n_times <- length(resolved_times)
  if (length(varying_cols) == 0L || is.null(panel_data) || nrow(panel_data) == 0L) {
    return(NULL)
  }

  pat_ids <- as.character(start_profiles[[id_var]])
  p_pidx <- match(as.character(panel_data[[id_var]]), pat_ids)
  p_tidx <- bmostr_ppc_match_time(panel_data[[time_var]], resolved_times, time_info)
  ok <- which(!is.na(p_pidx) & !is.na(p_tidx))

  # Map each `(pat, time)` to its first row in `panel_data`.
  row_map <- matrix(NA_integer_, nrow = n_pat, ncol = n_times)
  if (length(ok) > 0L) {
    slots <- p_pidx[ok] + n_pat * (p_tidx[ok] - 1L)
    first_hit <- !duplicated(slots)
    row_map[slots[first_hit]] <- ok[first_hit]
  }

  visit_dfs <- vector("list", n_times)
  cur_df <- start_profiles
  for (m in seq_len(n_times)) {
    rm_m <- row_map[, m]
    hit <- which(!is.na(rm_m))
    if (length(hit) > 0L) {
      src_rows <- rm_m[hit]
      for (col in varying_cols) {
        vals <- panel_data[[col]][src_rows]
        non_na <- !is.na(vals)
        if (any(non_na)) {
          cur_df[[col]][hit[non_na]] <- vals[non_na]
        }
      }
    }
    visit_dfs[[m]] <- cur_df
  }
  visit_dfs
}

# =============================================================================
# Core Forward Trajectory Simulator
# =============================================================================

# Simulate full Markov trajectories over `resolved_times` for `n_pat` patients
# across `S` posterior draws, returning an integer array `[S, n_pat, n_times]`
# with values in `1..K` (and `NA_integer_` strictly before staggered `start_t_idx[i]`).
bmostr_ppc_simulate_trajectories <- function(
  object,
  start_profiles,
  resolved_times,
  time_info,
  settings,
  draw_indices,
  re_mode = "marginal",
  start_t_idx = NULL,
  panel_data = NULL,
  newdata_supplied = FALSE
) {
  n_pat <- nrow(start_profiles)
  n_times <- length(resolved_times)
  S <- length(draw_indices)
  spec <- object$nonpo_spec
  ylevels <- as_state_labels(object$yunique)
  K <- length(ylevels)
  p_var <- settings$p_var
  p2_var <- settings$p2_var
  second_order <- !is.null(p2_var)

  absorb_idx <- which(ylevels %in% as_state_labels(settings$absorb))
  non_absorb_idx <- setdiff(seq_len(K), absorb_idx)
  O <- length(non_absorb_idx)
  state_to_o <- integer(K)
  state_to_o[non_absorb_idx] <- seq_len(O)

  if (is.null(start_t_idx)) {
    start_t_idx <- rep.int(1L, n_pat)
  }

  # Handle missing starting states (`start_states`) by drawing concrete
  # starting states per draw from record-updated v_{ij}^{(s)} (stored cohort +
  # `re_mode = "fitted"`) or prior w_{ij}(psi^{(s)}) (`re_mode = "marginal"` or
  # supplied `newdata`).
  miss_start <- which(is.na(start_profiles[[p_var]]))
  has_miss_start <- length(miss_start) > 0L
  start_labels_mix <- NULL
  S_st_mix <- 0L
  start_profiles_safe <- start_profiles
  if (has_miss_start) {
    st_info <- markov_start_states_info(object)
    if (is.null(st_info)) {
      mostr_abort(
        "Starting profiles contain missing `",
        p_var,
        "` values; refit the model with `start_states` to simulate trajectories ",
        "for patients whose starting state is unknown."
      )
    }
    start_labels_mix <- st_info$start_states
    S_st_mix <- length(start_labels_mix)
    start_profiles_safe[[p_var]][miss_start] <- markov_previous_state_values(
      rep(start_labels_mix[1L], length(miss_start)),
      start_profiles[[p_var]]
    )
  }

  # Detect time-varying covariates (in `panel_data`) and dynamic RE slopes.
  varying_cols <- bmostr_ppc_detect_varying_covariates(object, panel_data, settings)
  varying_re_vars <- unique(c(varying_cols, settings$time_var, settings$gap_var))
  visit_dfs <- bmostr_ppc_build_visit_covariates(
    start_profiles = start_profiles_safe,
    panel_data = panel_data,
    resolved_times = resolved_times,
    time_info = time_info,
    id_var = settings$id_var,
    time_var = settings$time_var,
    varying_cols = varying_cols
  )

  # Unpack posterior draws once and sample persistent group-level REs once.
  theta_sub <- object$draws_theta[draw_indices, , drop = FALSE]
  packed <- bmostr_ppc_unpack_theta(spec, theta_sub)
  re_drawn <- bmostr_ppc_draw_re(
    object = object,
    data = start_profiles_safe,
    draw_indices = draw_indices,
    re_mode = re_mode,
    varying_vars = varying_re_vars
  )

  # Sample starting states for missing-start patients across all draws `S`.
  y0_pos_miss <- NULL
  if (has_miss_start) {
    re_off_miss <- if (
      isTRUE(object$re_spec$has_re) &&
        !isTRUE(newdata_supplied) &&
        identical(re_mode, "fitted")
    ) {
      re_drawn$static_off[miss_start, , drop = FALSE]
    } else {
      NULL
    }
    w_init <- bmostr_resolve_mixed_p0_weights(
      model = object,
      miss_rows_df = start_profiles[miss_start, , drop = FALSE],
      draw_indices = draw_indices,
      mode = if (isTRUE(newdata_supplied)) "prior" else "updated",
      re_mode = re_mode,
      id_var = settings$id_var,
      re_offsets = re_off_miss,
      n_threads = 1L
    )
    y0_pos_miss <- bmostr_ppc_sample_categorical(w_init, length(miss_start), S_st_mix, S)
  }

  # Helper to get `[n_pat x S]` RE offset matrix at visit `m`.
  get_re_off_m <- function(m, pat_df_m) {
    off <- re_drawn$static_off
    if (length(re_drawn$dynamic_terms) > 0L) {
      for (dt in re_drawn$dynamic_terms) {
        sv <- bmostr_eval_re_slope(dt$term, pat_df_m)
        off <- off + dt$b_mat[dt$g_idx, , drop = FALSE] * sv
      }
    }
    off
  }

  if (n_times >= 2L) {
    validate_fast_previous_state_support(object, settings)
  }

  # Output `[n_pat, S, n_times]` (time slices `[n_pat x S]` are contiguous).
  sim_arr <- array(NA_integer_, dim = c(n_pat, S, n_times))

  # Starting states from `start_profiles` (validate non-missing entries).
  known_start <- setdiff(seq_len(n_pat), miss_start)
  init_p1 <- rep(NA_integer_, n_pat)
  if (length(known_start) > 0L) {
    init_p1[known_start] <- match(as_state_labels(start_profiles[[p_var]][known_start]), ylevels)
    if (anyNA(init_p1[known_start])) {
      mostr_abort(
        "Starting profiles contain `",
        p_var,
        "` value(s) not present in the fitted states."
      )
    }
  }

  # Current state matrix `[n_pat x S]` held across steps.
  curr_state <- matrix(NA_integer_, nrow = n_pat, ncol = S)
  prev2_state <- if (second_order) matrix(NA_integer_, nrow = n_pat, ncol = S) else NULL

  # Precompute stacked template for first-order transitions when covariates are
  # time-invariant (the common fast case).
  static_edata_base <- NULL
  if (!second_order && is.null(visit_dfs) && n_times >= 2L && O > 0L) {
    static_edata_base <- start_profiles_safe[rep(seq_len(n_pat), times = O), , drop = FALSE]
    static_edata_base[[p_var]] <- make_previous_state_column(
      states = ylevels[non_absorb_idx],
      prototype = start_profiles_safe[[p_var]],
      n = n_pat,
      p_var = p_var
    )
  }

  for (m in seq_len(n_times)) {
    pat_df_m <- if (!is.null(visit_dfs)) visit_dfs[[m]] else start_profiles_safe
    pat_df_m <- assign_sop_visit(pat_df_m, settings, resolved_times, m, time_info)
    re_off_m <- get_re_off_m(m, pat_df_m)

    next_state <- matrix(NA_integer_, nrow = n_pat, ncol = S)

    # 1. Patients starting at this visit `m` (all patients when `m == 1` without
    #    staggered entry): use their baseline `p_var` (and `p2_var`), or drawn
    #    starting states `y0_pos_miss` for missing-start patients.
    starting_pats <- which(start_t_idx == m)
    if (length(starting_pats) > 0L) {
      st_known <- if (has_miss_start) setdiff(starting_pats, miss_start) else starting_pats
      if (length(st_known) > 0L) {
        d_start <- pat_df_m[st_known, , drop = FALSE]
        des_s <- mostr_nonpo_eval_design(object, d_start)
        n_st <- length(st_known)
        row_act <- rep(seq_len(n_st), times = S)
        s_act <- rep(seq_len(S), each = n_st)
        re_act <- as.double(re_off_m[st_known, , drop = FALSE])
        y_st <- bmostr_ppc_sample_states_chunk(
          packed = packed,
          X_loc = des_s$X_loc,
          Z_npo = des_s$Z_npo,
          row_act = row_act,
          s_act = s_act,
          re_off_act = re_act
        )
        next_state[st_known, ] <- matrix(y_st, nrow = n_st, ncol = S)
        if (second_order) {
          prev2_state[st_known, ] <- rep(init_p1[st_known], times = S)
        }
      }

      if (has_miss_start) {
        st_miss <- intersect(starting_pats, miss_start)
        if (length(st_miss) > 0L) {
          n_sm <- length(st_miss)
          d_sm <- pat_df_m[rep(st_miss, each = S_st_mix), , drop = FALSE]
          d_sm[[p_var]] <- make_previous_state_column(
            states = rep(start_labels_mix, times = n_sm),
            prototype = start_profiles_safe[[p_var]],
            n = 1L,
            p_var = p_var
          )
          des_sm <- mostr_nonpo_eval_design(object, d_sm)
          y0_sub <- y0_pos_miss[match(st_miss, miss_start), , drop = FALSE]
          u_rep <- rep(seq_len(n_sm), times = S)
          s_act <- rep(seq_len(S), each = n_sm)
          row_act <- (u_rep - 1L) * S_st_mix + as.integer(y0_sub)
          re_act <- as.double(re_off_m[st_miss, , drop = FALSE])
          y_sm <- bmostr_ppc_sample_states_chunk(
            packed = packed,
            X_loc = des_sm$X_loc,
            Z_npo = des_sm$Z_npo,
            row_act = row_act,
            s_act = s_act,
            re_off_act = re_act
          )
          next_state[st_miss, ] <- matrix(y_sm, nrow = n_sm, ncol = S)
        }
      }
    }

    # 2. Patients already running (`start_t_idx < m`): carry absorbing states
    #    forward and simulate transitions for non-absorbing states.
    running_pats <- which(start_t_idx < m)
    if (length(running_pats) > 0L) {
      curr_run <- curr_state[running_pats, , drop = FALSE]

      # Carry absorbing states forward with probability 1.
      is_abs <- if (length(absorb_idx) > 0L) {
        matrix(curr_run %in% absorb_idx, nrow = length(running_pats), ncol = S)
      } else {
        matrix(FALSE, nrow = length(running_pats), ncol = S)
      }
      if (any(is_abs)) {
        abs_idx <- which(is_abs, arr.ind = TRUE)
        p_abs <- running_pats[abs_idx[, 1L]]
        s_abs <- abs_idx[, 2L]
        slot_abs <- p_abs + n_pat * (s_abs - 1L)
        next_state[slot_abs] <- curr_state[slot_abs]
        if (second_order) {
          prev2_state[slot_abs] <- curr_state[slot_abs]
        }
      }

      # Simulate non-absorbing `(patient, draw)` pairs.
      non_abs_rc <- which(!is_abs & !is.na(curr_run), arr.ind = TRUE)
      if (nrow(non_abs_rc) > 0L) {
        p_act <- running_pats[non_abs_rc[, 1L]]
        s_act <- non_abs_rc[, 2L]
        slot_act <- p_act + n_pat * (s_act - 1L)

        if (!second_order) {
          # First-order Markov step: build `[O * n_pat]` design once per visit `m`.
          if (!is.null(static_edata_base)) {
            edata_m <- assign_sop_visit(static_edata_base, settings, resolved_times, m, time_info)
          } else {
            edata_m <- pat_df_m[rep(seq_len(n_pat), times = O), , drop = FALSE]
            edata_m[[p_var]] <- make_previous_state_column(
              states = ylevels[non_absorb_idx],
              prototype = start_profiles[[p_var]],
              n = n_pat,
              p_var = p_var
            )
          }
          des_m <- mostr_nonpo_eval_design(object, edata_m)
          o_act <- state_to_o[curr_state[slot_act]]
          row_act <- (o_act - 1L) * n_pat + p_act
          re_act <- re_off_m[slot_act]
          y_act <- bmostr_ppc_sample_states_chunk(
            packed = packed,
            X_loc = des_m$X_loc,
            Z_npo = des_m$Z_npo,
            row_act = row_act,
            s_act = s_act,
            re_off_act = re_act
          )
          next_state[slot_act] <- y_act
        } else {
          # Second-order Markov step: group active entries by occurring `(prev2, prev1)` pair.
          s1_vec <- curr_state[slot_act]
          s2_vec <- prev2_state[slot_act]
          pair_key <- s2_vec * (K + 1L) + s1_vec
          u_pairs <- unique(pair_key)
          y_act <- integer(length(slot_act))

          for (pk in u_pairs) {
            idx_pk <- which(pair_key == pk)
            s1_val <- s1_vec[idx_pk[1L]]
            s2_val <- s2_vec[idx_pk[1L]]
            p_sub <- p_act[idx_pk]
            s_sub <- s_act[idx_pk]
            u_pats <- unique(p_sub)

            ed_pk <- pat_df_m[u_pats, , drop = FALSE]
            ed_pk[[p_var]] <- make_previous_state_column(
              states = ylevels[s1_val],
              prototype = start_profiles[[p_var]],
              n = length(u_pats),
              p_var = p_var
            )
            ed_pk[[p2_var]] <- make_previous_state_column(
              states = ylevels[s2_val],
              prototype = start_profiles[[p2_var]],
              n = length(u_pats),
              p_var = p2_var
            )
            des_pk <- mostr_nonpo_eval_design(object, ed_pk)
            row_sub <- match(p_sub, u_pats)
            re_sub <- re_off_m[p_sub + n_pat * (s_sub - 1L)]
            y_act[idx_pk] <- bmostr_ppc_sample_states_chunk(
              packed = packed,
              X_loc = des_pk$X_loc,
              Z_npo = des_pk$Z_npo,
              row_act = row_sub,
              s_act = s_sub,
              re_off_act = re_sub
            )
          }
          next_state[slot_act] <- y_act
          prev2_state[slot_act] <- s1_vec
        }
      }
    }

    curr_state <- next_state
    sim_arr[, , m] <- curr_state
  }

  sim_arr
}

# =============================================================================
# One-Step Conditional Simulator
# =============================================================================

bmostr_ppc_simulate_one_step <- function(
  object,
  newdata,
  settings,
  draw_indices,
  re_mode = "marginal"
) {
  n_obs <- nrow(newdata)
  S <- length(draw_indices)
  spec <- object$nonpo_spec
  ylevels <- as_state_labels(object$yunique)
  p_var <- settings$p_var
  absorb_labels <- as_state_labels(settings$absorb)

  if (!p_var %in% names(newdata)) {
    mostr_abort(
      "`newdata` must contain the previous-state column `",
      p_var,
      "` for `type = \"one_step\"`."
    )
  }

  prev_labels <- as_state_labels(newdata[[p_var]])
  is_abs_row <- if (length(absorb_labels) > 0L) {
    !is.na(newdata[[p_var]]) & (prev_labels %in% absorb_labels)
  } else {
    rep(FALSE, n_obs)
  }

  yrep <- matrix(NA_integer_, nrow = S, ncol = n_obs)

  # Absorbing previous states remain in the same absorbing state with probability 1.
  if (any(is_abs_row)) {
    abs_rows <- which(is_abs_row)
    abs_codes <- match(prev_labels[abs_rows], ylevels)
    yrep[, abs_rows] <- rep(as.integer(abs_codes), each = S)
  }

  non_abs_rows <- which(!is_abs_row)
  if (length(non_abs_rows) > 0L) {
    nd_na <- newdata[non_abs_rows, , drop = FALSE]
    nd_na <- prepare_prediction_rows(object, nd_na, settings)
    des <- mostr_nonpo_eval_design(object, nd_na)
    theta_sub <- object$draws_theta[draw_indices, , drop = FALSE]
    packed <- bmostr_ppc_unpack_theta(spec, theta_sub)

    # Sample one RE per unique group level per draw across ALL rows of `nd_na`.
    re_drawn <- bmostr_ppc_draw_re(
      object = object,
      data = nd_na,
      draw_indices = draw_indices,
      re_mode = re_mode,
      varying_vars = character(0)
    )
    re_off <- re_drawn$static_off # [n_na x S]

    n_na <- length(non_abs_rows)
    row_act <- rep(seq_len(n_na), times = S)
    s_act <- rep(seq_len(S), each = n_na)
    re_act <- as.double(re_off)
    y_sim <- bmostr_ppc_sample_states_chunk(
      packed = packed,
      X_loc = des$X_loc,
      Z_npo = des$Z_npo,
      row_act = row_act,
      s_act = s_act,
      re_off_act = re_act
    )
    # `y_sim` is length `n_na * S`, ordered observation-inner, draw-outer ->
    # `matrix(y_sim, nrow = n_na, ncol = S)` transposed gives `[S x n_na]`.
    yrep[, non_abs_rows] <- t(matrix(y_sim, nrow = n_na, ncol = S))
  }

  storage.mode(yrep) <- "integer"
  yrep
}

# =============================================================================
# Exported S3 Generic & Methods
# =============================================================================

#' Posterior Predictive Simulation for Markov Transition Models
#'
#' Draws replicated ordinal state outcomes from the posterior predictive
#' distribution of a Bayesian Markov transition model fitted with
#' `mostm(..., engine = "bmostr")`. Returns a plain integer matrix ready for
#' graphical posterior predictive checks in \pkg{bayesplot} (for example
#' `bayesplot::ppc_bars()`, `bayesplot::ppc_bars_grouped()`, and
#' `bayesplot::ppc_stat()`).
#'
#' @param object A fitted model object (currently `bmostr_fit` models fitted
#'   with `mostm(..., engine = "bmostr")`).
#' @param newdata Optional data frame controlling what is simulated:
#'   - For `type = "trajectory"`:
#'     * `NULL` (default): simulates forward from every fitted patient's stored
#'       starting profile over `times` and aligns replicated outcomes to the
#'       patient's known observed trajectory (direct observations in the fitted
#'       data plus absorbing states carried forward to later `times`, while
#'       masking unobserved non-absorbing visits so `attr(yrep, "y")` contains
#'       no `NA`s).
#'     * Longitudinal panel data (multiple rows per patient ID, such as full
#'       trajectories or a held-out test set): starts each patient from their
#'       earliest row in `newdata`, simulates forward over `times`, and returns
#'       columns aligned 1-to-1 with the rows of `newdata`. Each patient ID
#'       and visit time pair must appear only once; give counterfactual
#'       copies of the same patients distinct IDs.
#'     * Baseline-only profiles (one row per patient, or no patient ID column,
#'       such as counterfactual profiles): simulates full trajectories across
#'       `times` and returns `n_draws` rows by `nrow(newdata) * length(times)`
#'       columns in patient-major `(patient, time)` order, matching
#'       `attr(yrep, "newdata")` row-for-row, with `attr(yrep, "y") = NULL`.
#'   - For `type = "one_step"`: defaults to the stored transition rows used in
#'     fitting (`NULL`), or evaluates one-step transitions on every row of a
#'     supplied data frame.
#' @param times Optional vector of follow-up visit times for
#'   `type = "trajectory"`. Defaults to the sorted unique follow-up times in
#'   the stored fitting data (when `newdata = NULL` or baseline-only) or in
#'   `newdata` (when `newdata` is longitudinal). Must cover every time present
#'   in longitudinal `newdata`, and cannot be supplied when
#'   `type = "one_step"`.
#' @param type Type of posterior predictive simulation:
#'   - `"trajectory"` (default, recommended for Markov PPCs): full forward
#'     Markov simulation from each patient's starting state over `times`. At
#'     each step the simulated state feeds forward as the next visit's previous
#'     state, and absorbing states are carried forward with probability 1 once
#'     entered. This checks whether multi-step state occupancy, cumulative
#'     mortality, and within-patient persistence match the observed data.
#'   - `"one_step"`: conditional one-step-ahead simulation given each row's
#'     observed previous state `yprev`. Useful for checking single-transition
#'     calibration, though it cannot detect cumulative drift over follow-up.
#' @param re_mode How group-level random effects are handled when the model
#'   contains random-effect terms such as `(1 | center)`, `(1 | id)`,
#'   `(1 | center / id)`, or `(1 + tx || diagnosis)`:
#'   - `"marginal"` (default, recommended for cohort PPCs): for each posterior
#'     draw and each random-effect term, draws one fresh group-level effect
#'     \eqn{b_{r,g}^{(s,\mathrm{rep})} \sim \mathcal{N}(0, \sigma_r^{(s)2})}
#'     per unique group level and holds it constant across all visits
#'     \eqn{t = 1, \dots, T} of that patient or group, reproducing within-group
#'     persistence for a newly sampled cohort.
#'   - `"fitted"`: uses the posterior draw \eqn{b_{r,g}^{(s)}} for any group
#'     level observed during fitting and draws fresh
#'     \eqn{\mathcal{N}(0, \sigma_r^{(s)2})} (held constant across visits) for
#'     any unseen group level.
#' @param n_draws Positive integer number of posterior draws to simulate
#'   (default `100L`), or `NULL` to use all stored posterior draws. Draws are
#'   selected in balanced per-chain fashion via `select_posterior_draws()`.
#' @param seed Optional finite numeric seed for reproducible draw selection and
#'   simulation. When supplied, the caller's `.Random.seed` is saved and
#'   restored on exit.
#' @param ... Additional arguments (currently unused; removed fit-time
#'   arguments such as `absorb` or `p_var` are rejected with an informative
#'   error).
#'
#' @return A plain `S x N_col` integer matrix of simulated state indices in
#'   `1..K` (matching `seq_along(object$yunique)`), directly accepted by
#'   \pkg{bayesplot} `ppc_*()` functions. The matrix carries the following
#'   attributes:
#'   \describe{
#'     \item{`y`}{Integer vector of aligned observed state indices (`1..K`), or
#'       absent (`attr(yrep, "y", exact = TRUE)` is `NULL`) when no observed
#'       response is available (for example, baseline-only counterfactual
#'       profiles; use `exact = TRUE` when checking for absence so base R does
#'       not partially match `ylevels`).}
#'     \item{`ylevels`}{Character vector of state labels (`object$yunique`).}
#'     \item{`newdata`}{Data frame with `N_col` rows aligned column-for-column
#'       with the returned matrix, containing patient IDs, visit times, and
#'       covariates so grouping expressions such as
#'       `group = attr(yrep, "newdata")$time` or `group = attr(yrep, "newdata")$tx`
#'       work directly.}
#'     \item{`type`}{`"trajectory"` or `"one_step"`.}
#'     \item{`re_mode`}{`"marginal"` or `"fitted"`.}
#'     \item{`draw_indices`}{Integer vector of selected posterior draw indices.}
#'     \item{`chain`}{Integer vector of chain IDs corresponding to each row.}
#'     \item{`iteration`}{Integer vector of within-chain iteration indices.}
#'   }
#'
#' @details
#' For longitudinal Markov models, full forward simulation
#' (`type = "trajectory"`) is the primary posterior predictive check. Because
#' `prepare_markov_data()` drops rows whose previous state is absorbing (such
#' as days after death), calling `posterior_predict(fit)` with `newdata = NULL`
#' reconstructs the known post-absorbing visits on `times` by carrying each
#' patient's absorbing state forward while masking genuinely unobserved
#' non-absorbing visits (intermittent missingness or right-censoring after a
#' non-absorbing state). Thus both `attr(yrep, "y")` and the simulated
#' trajectories reflect the complete known cohort trajectory with zero `NA`s.
#'
#' Under `re_mode = "marginal"`, averaging simulated state indicators across
#' many forward trajectories converges to the analytical marginal state
#' occupancy probabilities returned by `avg_sops(..., re_mode = "marginal")`;
#' under `re_mode = "fitted"`, they converge to
#' `avg_sops(..., re_mode = "fitted")`.
#'
#' For models fitted with unobserved states (`NA` or `Ocens(lower, upper)`) or
#' unknown starting states (`start_states` and `start_formula`), exact observed
#' visits (including carried-forward absorbing states) are kept in
#' `attr(yrep, "y")`, while unobserved and multi-state `Ocens()` visits are
#' masked so `attr(yrep, "y")` contains zero `NA`s and aligns directly with
#' `yrep`. For patients with a missing starting state, `posterior_predict()`
#' draws concrete starting states from their record-updated weights under
#' `re_mode = "fitted"` (for the stored cohort) or from their prior
#' starting-state weights under `re_mode = "marginal"` or supplied `newdata`.
#'
#' See [the Bayesian bmostr article](https://scjohannes.github.io/mostr/articles/bayesian-bmostr.html)
#' for worked posterior predictive check recipes, including multi-step
#' calibration, transition volatility, dwell time, and detecting unmodeled
#' patient-level frailty, and
#' [the unobserved states article](https://scjohannes.github.io/mostr/articles/missing-states.html)
#' for PPCs with intermittent missingness, `Ocens()`, and unknown starting
#' states.
#'
#' @seealso [mostm()], [avg_sops()], [bmostr_fit-methods],
#'   [plot_transitions()], [plot_correlation()]
#'
#' @examples
#' \donttest{
#' if (requireNamespace("stanli", quietly = TRUE) &&
#'     isTRUE(stanli::stanli_available()) &&
#'     requireNamespace("bayesplot", quietly = TRUE)) {
#'   traj <- sim_markov("actt2", n_patients = 80, times = 1:7, seed = 1)
#'   md <- prepare_markov_data(traj, absorb = 8)
#'   fit <- mostm(
#'     ordered(y) ~ yprev + s(time) + tx,
#'     data = md,
#'     id_var = "id",
#'     absorb = "8",
#'     engine = "bmostr",
#'     chains = 2,
#'     iter_warmup = 150,
#'     iter_sampling = 150,
#'     seed = 1
#'   )
#'
#'   # Forward-simulated trajectory PPC (default)
#'   yrep <- posterior_predict(fit, n_draws = 100, seed = 1)
#'   y <- attr(yrep, "y")
#'   nd <- attr(yrep, "newdata")
#'
#'   bayesplot::ppc_bars_grouped(y, yrep, group = nd$time)
#'
#'   # Check final-day mortality (state 8)
#'   last_day <- nd$time == max(nd$time)
#'   bayesplot::ppc_stat(
#'     y[last_day],
#'     yrep[, last_day, drop = FALSE],
#'     stat = function(x) mean(x == 8L)
#'   )
#' }
#' }
#'
#' @export
posterior_predict <- function(object, ...) {
  UseMethod("posterior_predict")
}

#' @rdname posterior_predict
#' @export
posterior_predict.default <- function(object, ...) {
  mostr_abort(
    "`posterior_predict()` currently supports `bmostr_fit` models fitted ",
    "with `mostm(..., engine = \"bmostr\")`, not objects of class `",
    paste(class(object), collapse = "/"),
    "`."
  )
}

#' @rdname posterior_predict
#' @export
posterior_predict.bmostr_fit <- function(
  object,
  newdata = NULL,
  times = NULL,
  type = c("trajectory", "one_step"),
  re_mode = c("marginal", "fitted"),
  n_draws = 100L,
  seed = NULL,
  ...
) {
  stop_removed_fit_arguments(...)

  type <- bmostr_ppc_match_arg(type, c("trajectory", "one_step"), "type")
  re_mode <- bmostr_ppc_match_arg(re_mode, c("marginal", "fitted"), "re_mode")
  n_draws <- bmostr_ppc_validate_n_draws(n_draws)

  if (
    !is.matrix(object$draws_theta) ||
      nrow(object$draws_theta) == 0L ||
      ncol(object$draws_theta) == 0L
  ) {
    mostr_abort("This `bmostr_fit` object does not contain posterior draws.")
  }

  if (identical(type, "one_step") && !is.null(times)) {
    mostr_abort(
      "`times` is only used when `type = \"trajectory\"`. ",
      "For `type = \"one_step\"`, pass the desired transition rows in `newdata`."
    )
  }

  settings <- resolve_markov_settings(object)
  id_var <- settings$id_var
  time_var <- settings$time_var
  p_var <- settings$p_var
  p2_var <- settings$p2_var
  gap_var <- settings$gap_var
  ylevels <- as_state_labels(object$yunique)
  yname <- bmostr_ppc_response_name(object)
  absorb_idx <- which(ylevels %in% as_state_labels(settings$absorb))

  with_local_seed(seed, {
    draw_indices_raw <- select_posterior_draws(
      object,
      n_draws = n_draws,
      seed = seed
    )
    cmap <- attr(draw_indices_raw, "bmostr_chain_map", exact = TRUE)
    draw_indices <- as.integer(draw_indices_raw)
    S <- length(draw_indices)
    chain_vec <- if (!is.null(cmap)) {
      as.integer(cmap$chain)
    } else {
      rep.int(1L, S)
    }
    iter_vec <- if (!is.null(cmap)) {
      as.integer(cmap$iteration)
    } else {
      seq_len(S)
    }

    # --- Branch 1: One-step conditional posterior predictive draws ---
    if (identical(type, "one_step")) {
      nd_use <- if (is.null(newdata)) {
        fd <- markov_model_data(object)
        if (is.null(fd) || !is.data.frame(fd) || nrow(fd) == 0L) {
          mostr_abort(
            "Provide `newdata`: this `bmostr_fit` object has no stored ",
            "fitting data for `type = \"one_step\"`."
          )
        }
        fd
      } else {
        if (!is.data.frame(newdata) || nrow(newdata) == 0L) {
          mostr_abort("`newdata` must be a non-empty data frame.")
        }
        newdata
      }

      yrep <- bmostr_ppc_simulate_one_step(
        object = object,
        newdata = nd_use,
        settings = settings,
        draw_indices = draw_indices,
        re_mode = re_mode
      )
      y_aligned <- bmostr_ppc_encode_obs_response(object, nd_use, yname, ylevels)
      nd_out <- drop_markov_internal_columns(nd_use)
      rownames(nd_out) <- NULL

      return(structure(
        yrep,
        y = y_aligned,
        ylevels = ylevels,
        newdata = nd_out,
        type = type,
        re_mode = re_mode,
        draw_indices = draw_indices,
        chain = chain_vec,
        iteration = iter_vec
      ))
    }

    # --- Branch 2: Forward-simulated trajectory PPC ---
    fit_data <- markov_model_data(object)
    refit_data <- markov_model_refit_data(object)

    if (is.null(newdata)) {
      # Case A: Stored fitted cohort (`newdata = NULL`).
      start_profiles <- markov_validate_starting_profiles(
        object,
        required_variables = c(time_var, p_var, p2_var)
      )
      start_profiles <- drop_markov_internal_columns(start_profiles)
      stop_absorbing_start(start_profiles, settings, source = "stored")
      start_profiles <- prepare_prediction_rows(object, start_profiles, settings)

      is_path_fit <- markov_is_path_fit(object) ||
        (inherits(object$fixed_formula, "formula") &&
          length(object$fixed_formula) == 3L &&
          markov_is_ocens_call(object$fixed_formula[[2L]]))
      ref_time_data <- if (is_path_fit && is.data.frame(refit_data) && nrow(refit_data) > 0L) {
        refit_data
      } else if (is.data.frame(fit_data) && nrow(fit_data) > 0L) {
        fit_data
      } else {
        refit_data
      }
      time_res <- bmostr_ppc_resolve_times(object, ref_time_data, times, time_var)
      resolved_times <- time_res$times
      time_info <- time_res$time_info
      warn_skipped_sop_visits(
        object,
        ref_time_data,
        resolved_times,
        settings,
        newdata_supplied = FALSE
      )

      obs_grid <- bmostr_ppc_build_observed_grid(
        start_profiles = start_profiles,
        fit_data = fit_data,
        resolved_times = resolved_times,
        time_info = time_info,
        id_var = id_var,
        time_var = time_var,
        yname = yname,
        ylevels = ylevels,
        absorb_idx = absorb_idx,
        object = object,
        refit_data = refit_data
      )
      if (length(obs_grid$pat_idx) == 0L) {
        mostr_abort(
          "No observed or post-absorbing visits match the requested `times` ",
          "in the stored fitting data. Pass baseline profiles in `newdata` ",
          "to simulate trajectories without observed outcomes."
        )
      }

      sim_arr <- bmostr_ppc_simulate_trajectories(
        object = object,
        start_profiles = start_profiles,
        resolved_times = resolved_times,
        time_info = time_info,
        settings = settings,
        draw_indices = draw_indices,
        re_mode = re_mode,
        start_t_idx = rep.int(1L, nrow(start_profiles)),
        panel_data = ref_time_data,
        newdata_supplied = FALSE
      )

      # Extract kept `(patient, time)` columns into `[S x N_col]` directly
      # without allocating per-draw matrix slices.
      n_pat <- nrow(start_profiles)
      n_col <- length(obs_grid$pat_idx)
      yrep <- matrix(NA_integer_, nrow = S, ncol = n_col)
      base_slot <- obs_grid$pat_idx + (n_pat * S) * (obs_grid$time_idx - 1L)
      for (s in seq_len(S)) {
        yrep[s, ] <- sim_arr[base_slot + n_pat * (s - 1L)]
      }
      storage.mode(yrep) <- "integer"

      # Build aligned `newdata` carrying visit-specific covariates for direct
      # observations and updated `time_var` / observed `y` everywhere.
      nd_out <- start_profiles[obs_grid$pat_idx, , drop = FALSE]
      nd_out[[time_var]] <- if (isTRUE(time_info$is_factor)) {
        factor(
          as.character(resolved_times[obs_grid$time_idx]),
          levels = time_info$levels,
          ordered = isTRUE(time_info$ordered)
        )
      } else {
        resolved_times[obs_grid$time_idx]
      }
      if (!is.null(gap_var) && is.numeric(resolved_times)) {
        gaps_t <- c(resolved_times[1L], diff(as.double(resolved_times)))
        nd_out[[gap_var]] <- gaps_t[obs_grid$time_idx]
      }
      varying_cols <- bmostr_ppc_detect_varying_covariates(object, ref_time_data, settings)
      if (length(varying_cols) > 0L && is.data.frame(ref_time_data)) {
        has_obs <- which(!is.na(obs_grid$obs_row))
        if (length(has_obs) > 0L) {
          for (col in varying_cols) {
            nd_out[[col]][has_obs] <- ref_time_data[[col]][obs_grid$obs_row[has_obs]]
          }
        }
      }
      if (!is.null(yname) && yname %in% names(nd_out)) {
        nd_out[[yname]] <- factor(ylevels[obs_grid$y_obs], levels = ylevels, ordered = TRUE)
      }
      rownames(nd_out) <- NULL

      return(structure(
        yrep,
        y = obs_grid$y_obs,
        ylevels = ylevels,
        newdata = nd_out,
        type = type,
        re_mode = re_mode,
        draw_indices = draw_indices,
        chain = chain_vec,
        iteration = iter_vec
      ))
    }

    # `newdata` was supplied: distinguish Case B (longitudinal panel) vs Case C (baseline-only).
    if (!is.data.frame(newdata) || nrow(newdata) == 0L) {
      mostr_abort("`newdata` must be a non-empty data frame.")
    }

    is_longitudinal <- !is.null(id_var) &&
      id_var %in% names(newdata) &&
      time_var %in% names(newdata) &&
      anyDuplicated(newdata[[id_var]]) != 0L &&
      length(unique(newdata[[time_var]][!is.na(newdata[[time_var]])])) > 1L

    if (is_longitudinal) {
      # Case B: Longitudinal panel data aligned 1-to-1 to the exact rows of `newdata`.
      if (anyNA(newdata[[id_var]])) {
        mostr_abort("`", id_var, "` in `newdata` must not contain missing values.")
      }
      if (anyNA(newdata[[time_var]])) {
        mostr_abort("`", time_var, "` in `newdata` must not contain missing values.")
      }

      time_res <- bmostr_ppc_resolve_times(object, newdata, times, time_var)
      resolved_times <- time_res$times
      time_info <- time_res$time_info
      warn_skipped_sop_visits(
        object,
        newdata,
        resolved_times,
        settings,
        newdata_supplied = TRUE
      )

      row_tidx <- bmostr_ppc_match_time(newdata[[time_var]], resolved_times, time_info)
      if (anyNA(row_tidx)) {
        missing_t <- unique(as.character(newdata[[time_var]][is.na(row_tidx)]))
        mostr_abort(
          "`times` must cover every visit time present in longitudinal `newdata`. ",
          "Uncovered time(s): ",
          paste0("\"", utils::head(missing_t, 5L), "\"", collapse = ", "),
          if (length(missing_t) > 5L) " ..." else "",
          "."
        )
      }

      # Extract each patient's earliest row (by `row_tidx`) in first-seen ID order.
      id_ch <- as.character(newdata[[id_var]])
      u_ids <- unique(id_ch)
      row_pidx <- match(id_ch, u_ids)
      n_pat <- length(u_ids)

      # Each row is read from the one trajectory simulated for its patient at
      # its visit. Rows sharing `(id, time)`, such as counterfactual copies
      # stacked with `rbind()`, would all receive that same trajectory, and a
      # covariate that differs between them would be taken from the first
      # row only, so the copies would silently be identical.
      dup_key <- duplicated(data.frame(row_pidx, row_tidx))
      if (any(dup_key)) {
        first_dup <- which(dup_key)[1L]
        mostr_abort(
          "Each (`", id_var, "`, `", time_var, "`) pair must be unique in ",
          "longitudinal `newdata`, because each patient gets one simulated ",
          "trajectory. ", sum(dup_key), " row", if (sum(dup_key) > 1L) "s repeat" else " repeats",
          " an earlier pair, the first with `", id_var, "` = ",
          id_ch[first_dup], " and `", time_var, "` = ",
          as.character(newdata[[time_var]][first_dup]), ". ",
          "To simulate counterfactual copies of the same patients, give each ",
          "copy distinct `", id_var, "` values."
        )
      }

      ord_rows <- order(row_pidx, row_tidx, seq_len(nrow(newdata)))
      first_pos <- ord_rows[!duplicated(row_pidx[ord_rows])]
      start_profiles <- drop_markov_internal_columns(newdata[first_pos, , drop = FALSE])
      start_t_idx <- as.integer(row_tidx[first_pos])

      stop_absorbing_start(start_profiles, settings, source = "newdata")
      start_profiles <- prepare_prediction_rows(object, start_profiles, settings)

      sim_arr <- bmostr_ppc_simulate_trajectories(
        object = object,
        start_profiles = start_profiles,
        resolved_times = resolved_times,
        time_info = time_info,
        settings = settings,
        draw_indices = draw_indices,
        re_mode = re_mode,
        start_t_idx = start_t_idx,
        panel_data = newdata,
        newdata_supplied = TRUE
      )

      n_col <- nrow(newdata)
      yrep <- matrix(NA_integer_, nrow = S, ncol = n_col)
      base_slot <- row_pidx + (n_pat * S) * (row_tidx - 1L)
      for (s in seq_len(S)) {
        yrep[s, ] <- sim_arr[base_slot + n_pat * (s - 1L)]
      }
      storage.mode(yrep) <- "integer"

      y_aligned <- bmostr_ppc_encode_obs_response(object, newdata, yname, ylevels)
      nd_out <- drop_markov_internal_columns(newdata)
      rownames(nd_out) <- NULL

      return(structure(
        yrep,
        y = y_aligned,
        ylevels = ylevels,
        newdata = nd_out,
        type = type,
        re_mode = re_mode,
        draw_indices = draw_indices,
        chain = chain_vec,
        iteration = iter_vec
      ))
    }

    # Case C: Baseline-only profiles (1 row per patient or no `id_var`).
    start_profiles <- drop_markov_internal_columns(newdata)
    stop_absorbing_start(start_profiles, settings, source = "newdata")
    start_profiles <- prepare_prediction_rows(object, start_profiles, settings)

    ref_time_data <- if (is.data.frame(fit_data) && nrow(fit_data) > 0L) {
      fit_data
    } else if (is.data.frame(refit_data) && nrow(refit_data) > 0L) {
      refit_data
    } else {
      start_profiles
    }
    time_res <- bmostr_ppc_resolve_times(object, ref_time_data, times, time_var)
    resolved_times <- time_res$times
    time_info <- time_res$time_info
    warn_skipped_sop_visits(
      object,
      ref_time_data,
      resolved_times,
      settings,
      newdata_supplied = TRUE
    )

    n_pat <- nrow(start_profiles)
    n_times <- length(resolved_times)

    sim_arr <- bmostr_ppc_simulate_trajectories(
      object = object,
      start_profiles = start_profiles,
      resolved_times = resolved_times,
      time_info = time_info,
      settings = settings,
      draw_indices = draw_indices,
      re_mode = re_mode,
      start_t_idx = rep.int(1L, n_pat),
      panel_data = NULL,
      newdata_supplied = TRUE
    )

    # Order columns patient-major `(patient, time)` matching `nd_out` row-for-row.
    pat_idx <- rep(seq_len(n_pat), each = n_times)
    time_idx <- rep(seq_len(n_times), times = n_pat)
    base_slot <- pat_idx + (n_pat * S) * (time_idx - 1L)
    n_col <- n_pat * n_times
    yrep <- matrix(NA_integer_, nrow = S, ncol = n_col)
    for (s in seq_len(S)) {
      yrep[s, ] <- sim_arr[base_slot + n_pat * (s - 1L)]
    }
    storage.mode(yrep) <- "integer"

    nd_out <- start_profiles[pat_idx, , drop = FALSE]
    nd_out[[time_var]] <- if (isTRUE(time_info$is_factor)) {
      factor(
        as.character(resolved_times[time_idx]),
        levels = time_info$levels,
        ordered = isTRUE(time_info$ordered)
      )
    } else {
      resolved_times[time_idx]
    }
    if (!is.null(gap_var) && is.numeric(resolved_times)) {
      gaps_t <- c(resolved_times[1L], diff(as.double(resolved_times)))
      nd_out[[gap_var]] <- gaps_t[time_idx]
    }
    if (!is.null(yname) && yname %in% names(nd_out)) {
      nd_out[[yname]] <- NULL
    }
    rownames(nd_out) <- NULL

    structure(
      yrep,
      y = NULL,
      ylevels = ylevels,
      newdata = nd_out,
      type = type,
      re_mode = re_mode,
      draw_indices = draw_indices,
      chain = chain_vec,
      iteration = iter_vec
    )
  })
}
