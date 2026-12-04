# Bayesian Markov ordinal state transition engine (`engine = "bmostr"`,
# S3 class `"bmostr_fit"`, powered by `stanli`).
#
# Reuses Track 1's orthogonalized `s()` smooths and non-crossing log-spacing
# `non_po = ~ ...` parameterization (`R/mostr-splines-nonpo.R`) so posterior
# draws live in the exact `mostr_nonpo` parameter layout and feed directly into
# the compiled OpenMP C++ SOP engine (`cpp_run_sop_nonpo_batch()`).

# =============================================================================
# Exact Sufficient-Statistic Row Compression & Unique non_po Table
# =============================================================================

# Group identical `(y_int, X_loc, Z_npo, RE levels & slopes)` rows into exact
# sufficient-statistic multiplicities `w_row` whenever compression shrinks the
# dataset to <= 75% of its raw size. Exact same log-posterior, ~2-4x faster HMC.
bmostr_compress_rows <- function(y_int, X_loc, Z_npo, re_spec, compress = TRUE) {
  .datatable.aware <- TRUE
  n <- length(y_int)
  if (!isTRUE(compress) || n <= 1L) {
    return(list(
      keep_idx = seq_len(n),
      w_row = rep(1.0, n),
      compressed = FALSE
    ))
  }

  cols <- list(.y = as.integer(y_int))
  if (ncol(X_loc) > 0L) {
    for (j in seq_len(ncol(X_loc))) {
      cols[[paste0(".x", j)]] <- as.double(X_loc[, j])
    }
  }
  if (ncol(Z_npo) > 0L) {
    for (j in seq_len(ncol(Z_npo))) {
      cols[[paste0(".z", j)]] <- as.double(Z_npo[, j])
    }
  }
  if (isTRUE(re_spec$has_re)) {
    for (r in seq_along(re_spec$terms)) {
      tm <- re_spec$terms[[r]]
      cols[[paste0(".re_id_", r)]] <- as.integer(tm$level_idx)
      if (!isTRUE(tm$is_intercept)) {
        cols[[paste0(".re_x_", r)]] <- as.double(tm$slope_vec)
      }
    }
  }

  dt <- data.table::as.data.table(cols)
  key_cols <- names(cols)
  data.table::set(dt, j = ".orig_row", value = seq_len(n))
  agg <- dt[, list(.first = .orig_row[1L], .cnt = .N), by = key_cols]

  if (nrow(agg) <= 0.75 * n) {
    return(list(
      keep_idx = as.integer(agg$.first),
      w_row = as.double(agg$.cnt),
      compressed = TRUE
    ))
  }

  list(
    keep_idx = seq_len(n),
    w_row = rep(1.0, n),
    compressed = FALSE
  )
}

# Deduplicate rows of `Z_npo` into `Z_npo_u` (`[U_npo x q_tot]`) + 1-based index
# `npo_id` so Stan evaluates `exp(u)` and `log1m_exp(-gap)` only `U_npo * G`
# times per leapfrog step instead of `N * G` times.
bmostr_unique_npo_table <- function(Z_npo) {
  .datatable.aware <- TRUE
  n <- nrow(Z_npo)
  q <- ncol(Z_npo)
  if (q == 0L) {
    return(list(
      U_npo = 0L,
      Z_npo_u = matrix(numeric(0), nrow = 0L, ncol = 0L),
      npo_id = integer(0)
    ))
  }
  cols <- lapply(seq_len(q), function(j) as.double(Z_npo[, j]))
  names(cols) <- paste0(".z", seq_len(q))
  dt <- data.table::as.data.table(cols)
  key_cols <- names(cols)
  data.table::set(dt, j = ".orig_row", value = seq_len(n))
  u_dt <- dt[, list(.first = .orig_row[1L]), by = key_cols]
  data.table::set(u_dt, j = ".uid", value = seq_len(nrow(u_dt)))
  joined <- u_dt[dt, on = key_cols, nomatch = 0L]
  ord <- order(joined$.orig_row)
  npo_id <- as.integer(joined$.uid[ord])
  Z_npo_u <- Z_npo[as.integer(u_dt$.first), , drop = FALSE]
  storage.mode(Z_npo_u) <- "double"
  list(
    U_npo = nrow(Z_npo_u),
    Z_npo_u = Z_npo_u,
    npo_id = npo_id
  )
}

# Pack outcome state indices 1..K into contiguous slices for vectorized Stan
# cumulative logit likelihood.
bmostr_pack_y_slices <- function(y_int, K) {
  n <- length(y_int)
  ord_idx <- order(y_int)
  n_k <- tabulate(y_int, nbins = K)
  start_k <- pmin(cumsum(c(1L, utils::head(n_k, -1L))), n)
  list(
    n_k = as.array(as.integer(n_k)),
    ord_idx = as.array(as.integer(ord_idx)),
    start_k = as.array(as.integer(start_k))
  )
}

# Precompute lower-triangular Cholesky factors `L_state = t(chol(solve(S_state)))`
# and (for 2D tensor smooths) `L_time = t(chol(solve(S_time)))` so Stan uses
# pure matrix multiplications `W = tau * (L_time * Z * L_state')` with zero
# matrix inversions inside HMC.
bmostr_build_npo_chol <- function(design) {
  n_terms <- length(design$npo_term_specs)
  if (n_terms == 0L) {
    return(list())
  }
  G <- design$G
  z_names_all <- design$npo_spec$expected_cols %||% character(0)
  out <- vector("list", n_terms)

  for (t_idx in seq_len(n_terms)) {
    ts <- design$npo_term_specs[[t_idx]]
    k_s <- as.integer(ts$k_state)
    q_t <- as.integer(ts$z_len)
    z0 <- as.integer(ts$z_start)
    B_t <- design$term_B_list[[t_idx]]
    st_basis <- mostr_build_state_basis(G, k_s)
    S_state <- st_basis$S
    S_state_inv <- solve(S_state)
    S_state_inv <- 0.5 * (S_state_inv + t(S_state_inv))
    L_state <- t(chol(S_state_inv))
    storage.mode(L_state) <- "double"

    L_time <- NULL
    if (isTRUE(ts$has_var_smooth) && q_t >= 2L) {
      z_cn <- z_names_all[(z0 + 1L):(z0 + q_t)]
      is_curved <- grepl("\\.c[0-9]+($|:)", z_cn)
      # Ridge 0.25 on linear mode vs 1.0 on curved modes (normalized to mean
      # diagonal = 1, matching S_state) so S_time is strictly positive definite
      # and both linear and curved non-PO shrink smoothly to 0 under pure PO.
      s_diag <- ifelse(is_curved, 1.0, 0.25)
      s_diag <- s_diag / mean(s_diag)
      S_time <- diag(s_diag, nrow = q_t, ncol = q_t)
      L_time <- t(chol(solve(S_time)))
      storage.mode(L_time) <- "double"
    }

    out[[t_idx]] <- list(
      term_label = ts$term_label,
      z_start = z0,
      q_t = q_t,
      k_s = k_s,
      B_t = B_t,
      L_state = L_state,
      L_time = L_time,
      is_2d = !is.null(L_time)
    )
  }
  out
}

# =============================================================================
# Stan Code & Data Generator (`bmostr_build_stan_model_spec()`)
# =============================================================================

bmostr_build_stan_model_spec <- function(
  y_int,
  design,
  re_spec,
  priors_resolved,
  p_var = "yprev",
  p2_var = NULL,
  sample_prior = c("no", "only"),
  compress = TRUE
) {
  sample_prior <- match.arg(sample_prior)
  K <- as.integer(design$K)
  M <- as.integer(design$M)
  G <- as.integer(design$G)
  kmid <- as.integer(design$kmid)
  X_loc <- design$X_loc
  Z_npo <- design$Z_npo

  part <- bmostr_partition_loc_columns(design, p_var = p_var, p2_var = p2_var)
  unpen_cols <- part$unpen_cols
  P_u <- length(unpen_cols)
  smooth_blocks <- part$smooth_blocks
  n_smooth <- length(smooth_blocks)
  npo_chol <- bmostr_build_npo_chol(design)
  n_npo <- length(npo_chol)
  n_re <- if (isTRUE(re_spec$has_re)) length(re_spec$terms) else 0L

  prior_tbl <- priors_resolved$table
  prior_parsed <- priors_resolved$parsed

  # Refuse improper flat priors when sampling from the prior only.
  if (identical(sample_prior, "only")) {
    flat_rows <- which(vapply(prior_parsed, function(p) p$dist == "flat", logical(1)))
    if (length(flat_rows) > 0L) {
      mostr_abort(
        "`sample_prior = \"only\"` requires proper priors on all parameters, ",
        "but \"flat\" was specified for: ",
        paste0("`", prior_tbl$coef[flat_rows], "`", collapse = ", "),
        "."
      )
    }
  }

  # Helper to look up parsed prior by (class, coef).
  get_parsed_prior <- function(cls, coef_nm) {
    hit <- which(prior_tbl$class == cls & prior_tbl$coef == coef_nm)
    if (length(hit) != 1L) {
      mostr_abort(
        "Internal error: could not resolve prior for class `",
        cls,
        "`, coef `",
        coef_nm,
        "`."
      )
    }
    prior_parsed[[hit]]
  }

  # Compute exact centering offsets on the raw (uncompressed) unpenalized
  # columns so Stan's centered baseline simplex `pi_base ~ dirichlet(conc)` is
  # anchored at the population mean covariate profile.
  x_center <- if (P_u > 0L) {
    as.double(colMeans(X_loc[, unpen_cols, drop = FALSE]))
  } else {
    numeric(0)
  }

  # Exact sufficient-statistic row compression.
  comp <- bmostr_compress_rows(
    y_int = y_int,
    X_loc = X_loc,
    Z_npo = Z_npo,
    re_spec = re_spec,
    compress = compress && identical(sample_prior, "no")
  )
  keep <- comp$keep_idx
  N_use <- length(keep)
  y_use <- y_int[keep]
  X_loc_use <- X_loc[keep, , drop = FALSE]
  Z_npo_use <- Z_npo[keep, , drop = FALSE]
  use_w_row <- isTRUE(comp$compressed)

  # Unique non_po design table on the working rows.
  npo_tbl <- bmostr_unique_npo_table(Z_npo_use)

  # --- Assemble Stan data list ---
  stan_data <- list(
    N = as.integer(N_use),
    K = as.integer(K),
    kmid = as.integer(kmid)
  )
  if (P_u > 0L) {
    X_uc <- sweep(X_loc_use[, unpen_cols, drop = FALSE], 2L, x_center, "-")
    storage.mode(X_uc) <- "double"
    stan_data$P_u <- as.integer(P_u)
    stan_data$X_uc <- X_uc
    stan_data$x_center <- as.array(as.double(x_center))
  }
  for (s in seq_len(n_smooth)) {
    cols_s <- smooth_blocks[[s]]$cols
    Z_s <- X_loc_use[, cols_s, drop = FALSE]
    storage.mode(Z_s) <- "double"
    stan_data[[paste0("Z_s", s)]] <- Z_s
  }
  if (n_npo > 0L) {
    stan_data$U_npo <- as.integer(npo_tbl$U_npo)
    stan_data$Q_npo <- as.integer(ncol(npo_tbl$Z_npo_u))
    stan_data$Z_npo_u <- npo_tbl$Z_npo_u
    stan_data$npo_id <- as.array(as.integer(npo_tbl$npo_id))
    for (t_idx in seq_len(n_npo)) {
      nc <- npo_chol[[t_idx]]
      stan_data[[paste0("B_npo_", t_idx)]] <- nc$B_t
      stan_data[[paste0("L_state_", t_idx)]] <- nc$L_state
      if (isTRUE(nc$is_2d)) {
        stan_data[[paste0("L_time_", t_idx)]] <- nc$L_time
      }
    }
  }
  if (n_re > 0L) {
    for (r in seq_len(n_re)) {
      tm <- re_spec$terms[[r]]
      stan_data[[paste0("re_id_", r)]] <- as.array(as.integer(tm$level_idx[keep]))
      if (!isTRUE(tm$is_intercept)) {
        stan_data[[paste0("re_x_", r)]] <- as.array(as.double(tm$slope_vec[keep]))
      }
    }
  }
  if (identical(sample_prior, "no")) {
    slices <- bmostr_pack_y_slices(y_use, K)
    stan_data$n_k <- slices$n_k
    stan_data$ord_idx <- slices$ord_idx
    stan_data$start_k <- slices$start_k
    if (use_w_row) {
      stan_data$w_row <- as.array(as.double(comp$w_row))
    }
  }

  # --- Generate Stan source code ---
  data_lines <- c(
    "  int<lower=1> N;",
    "  int<lower=2> K;",
    "  int<lower=1, upper=K-1> kmid;"
  )
  if (P_u > 0L) {
    data_lines <- c(
      data_lines,
      "  int<lower=1> P_u;",
      "  matrix[N, P_u] X_uc;",
      "  row_vector[P_u] x_center;"
    )
  }
  for (s in seq_len(n_smooth)) {
    q_s <- length(smooth_blocks[[s]]$cols)
    data_lines <- c(data_lines, sprintf("  matrix[N, %d] Z_s%d;", q_s, s))
  }
  if (n_npo > 0L) {
    data_lines <- c(
      data_lines,
      "  int<lower=1> U_npo;",
      "  int<lower=1> Q_npo;",
      "  matrix[U_npo, Q_npo] Z_npo_u;",
      "  array[N] int<lower=1, upper=U_npo> npo_id;"
    )
    for (t_idx in seq_len(n_npo)) {
      nc <- npo_chol[[t_idx]]
      data_lines <- c(
        data_lines,
        sprintf("  matrix[%d, %d] B_npo_%d;", G, nc$k_s, t_idx),
        sprintf("  matrix[%d, %d] L_state_%d;", nc$k_s, nc$k_s, t_idx)
      )
      if (isTRUE(nc$is_2d)) {
        data_lines <- c(
          data_lines,
          sprintf("  matrix[%d, %d] L_time_%d;", nc$q_t, nc$q_t, t_idx)
        )
      }
    }
  }
  if (n_re > 0L) {
    for (r in seq_len(n_re)) {
      tm <- re_spec$terms[[r]]
      data_lines <- c(
        data_lines,
        sprintf("  array[N] int<lower=1, upper=%d> re_id_%d;", tm$J, r)
      )
      if (!isTRUE(tm$is_intercept)) {
        data_lines <- c(data_lines, sprintf("  vector[N] re_x_%d;", r))
      }
    }
  }
  if (identical(sample_prior, "no")) {
    data_lines <- c(
      data_lines,
      "  array[K] int<lower=0> n_k;",
      "  array[N] int<lower=1, upper=N> ord_idx;",
      "  array[K] int<lower=1> start_k;"
    )
    if (use_w_row) {
      data_lines <- c(data_lines, "  vector[N] w_row;")
    }
  }

  tdata_lines <- c("  int M = K - 1;", "  int G = K - 2;")

  int_prior <- get_parsed_prior("intercept", "(Intercept)")
  use_dirichlet <- identical(int_prior$dist, "dirichlet")

  param_lines <- character(0)
  tparam_lines <- character(0)
  model_lines <- character(0)

  if (use_dirichlet) {
    param_lines <- c(param_lines, "  simplex[K] pi_base;")
    if (K == 2L) {
      tparam_lines <- c(
        tparam_lines,
        "  real alpha_c = log(pi_base[2]) - log(pi_base[1]);"
      )
    } else {
      tparam_lines <- c(
        tparam_lines,
        "  vector[K] cum_low = cumulative_sum(pi_base);",
        "  vector[M] S_surv;",
        "  for (m in 1:M) {",
        "    S_surv[m] = sum(pi_base[(m + 1):K]);",
        "  }",
        "  real alpha_c = log(S_surv[kmid]) - log(cum_low[kmid]);",
        "  vector[G] delta;",
        "  for (g in 1:G) {",
        "    delta[g] = log(log1p(pi_base[g + 1] / S_surv[g + 1]) + log1p(pi_base[g + 1] / cum_low[g]));",
        "  }"
      )
    }
    conc_str <- formatC(int_prior$args[1L], digits = 12L, format = "g")
    model_lines <- c(
      model_lines,
      sprintf("  pi_base ~ dirichlet(rep_vector(%s, K));", conc_str)
    )
  } else {
    param_lines <- c(param_lines, "  real alpha_c;")
    if (G >= 1L) {
      param_lines <- c(param_lines, "  vector[G] delta;")
      model_lines <- c(model_lines, "  delta ~ normal(0, 2.5);")
    }
    stmt <- bmostr_prior_to_stan_stmt("alpha_c", int_prior)
    if (!is.null(stmt)) {
      model_lines <- c(model_lines, paste0("  ", stmt))
    }
  }

  if (P_u > 0L) {
    param_lines <- c(param_lines, "  vector[P_u] beta_u;")
    tparam_lines <- c(
      tparam_lines,
      "  real alpha_mid = alpha_c - dot_product(x_center, beta_u);"
    )
    # Emit prior for each unpenalized slope column (respecting b_yprev vs b and
    # per-variable overrides).
    yprev_set <- part$yprev_cols
    loc_names <- design$loc_names
    for (p_i in seq_len(P_u)) {
      orig_col <- unpen_cols[p_i]
      cls_i <- if (orig_col %in% yprev_set) "b_yprev" else "b"
      pr_i <- get_parsed_prior(cls_i, loc_names[orig_col])
      stmt <- bmostr_prior_to_stan_stmt(sprintf("beta_u[%d]", p_i), pr_i)
      if (!is.null(stmt)) {
        model_lines <- c(model_lines, paste0("  ", stmt))
      }
    }
  } else {
    tparam_lines <- c(tparam_lines, "  real alpha_mid = alpha_c;")
  }

  for (s in seq_len(n_smooth)) {
    sb <- smooth_blocks[[s]]
    q_s <- length(sb$cols)
    param_lines <- c(
      param_lines,
      sprintf("  vector[%d] z_s%d;", q_s, s),
      sprintf("  real<lower=0> tau_s%d;", s)
    )
    tparam_lines <- c(
      tparam_lines,
      sprintf("  vector[%d] w_s%d = tau_s%d * z_s%d;", q_s, s, s, s)
    )
    pr_s <- get_parsed_prior("sds", sb$term_label)
    model_lines <- c(
      model_lines,
      sprintf("  z_s%d ~ std_normal();", s),
      paste0("  ", bmostr_prior_to_stan_stmt(sprintf("tau_s%d", s), pr_s))
    )
  }

  for (t_idx in seq_len(n_npo)) {
    nc <- npo_chol[[t_idx]]
    param_lines <- c(
      param_lines,
      sprintf("  matrix[%d, %d] Z_npo_%d;", nc$q_t, nc$k_s, t_idx),
      sprintf("  real<lower=0> tau_npo_%d;", t_idx)
    )
    if (isTRUE(nc$is_2d)) {
      tparam_lines <- c(
        tparam_lines,
        sprintf(
          "  matrix[%d, %d] W_npo_%d = tau_npo_%d * (L_time_%d * Z_npo_%d * L_state_%d');",
          nc$q_t, nc$k_s, t_idx, t_idx, t_idx, t_idx, t_idx
        )
      )
    } else {
      tparam_lines <- c(
        tparam_lines,
        sprintf(
          "  matrix[%d, %d] W_npo_%d = tau_npo_%d * (Z_npo_%d * L_state_%d');",
          nc$q_t, nc$k_s, t_idx, t_idx, t_idx, t_idx
        )
      )
    }
    pr_t <- get_parsed_prior("sd_non_po", nc$term_label)
    model_lines <- c(
      model_lines,
      sprintf("  to_vector(Z_npo_%d) ~ std_normal();", t_idx),
      paste0("  ", bmostr_prior_to_stan_stmt(sprintf("tau_npo_%d", t_idx), pr_t))
    )
  }

  for (r in seq_len(n_re)) {
    tm <- re_spec$terms[[r]]
    param_lines <- c(
      param_lines,
      sprintf("  vector[%d] z_re_%d;", tm$J, r),
      sprintf("  real<lower=0> sd_re_%d;", r)
    )
    tparam_lines <- c(
      tparam_lines,
      sprintf("  vector[%d] r_re_%d = sd_re_%d * z_re_%d;", tm$J, r, r, r)
    )
    pr_r <- get_parsed_prior("sd", tm$label)
    model_lines <- c(
      model_lines,
      sprintf("  z_re_%d ~ std_normal();", r),
      paste0("  ", bmostr_prior_to_stan_stmt(sprintf("sd_re_%d", r), pr_r))
    )
  }

  # --- Likelihood block (omitted when `sample_prior == "only"`) ---
  if (identical(sample_prior, "no")) {
    eta_terms <- if (P_u > 0L) {
      c("alpha_c + X_uc * beta_u")
    } else {
      c("rep_vector(alpha_c, N)")
    }
    for (s in seq_len(n_smooth)) {
      eta_terms <- c(eta_terms, sprintf("Z_s%d * w_s%d", s, s))
    }
    for (r in seq_len(n_re)) {
      tm <- re_spec$terms[[r]]
      if (isTRUE(tm$is_intercept)) {
        eta_terms <- c(eta_terms, sprintf("r_re_%d[re_id_%d]", r, r))
      } else {
        eta_terms <- c(eta_terms, sprintf("(r_re_%d[re_id_%d] .* re_x_%d)", r, r, r))
      }
    }
    model_lines <- c(
      model_lines,
      paste0("  vector[N] eta_mid = ", paste(eta_terms, collapse = " + "), ";")
    )

    add_ll <- function(expr) {
      if (use_w_row) {
        sprintf("target += dot_product(w_row[idx], %s);", expr)
      } else {
        sprintf("target += sum(%s);", expr)
      }
    }

    if (K == 2L) {
      model_lines <- c(
        model_lines,
        "  if (n_k[1] > 0) {",
        "    array[n_k[1]] int idx = ord_idx[start_k[1]:(start_k[1] + n_k[1] - 1)];",
        paste0("    ", add_ll("log_inv_logit(-eta_mid[idx])")),
        "  }",
        "  if (n_k[2] > 0) {",
        "    array[n_k[2]] int idx = ord_idx[start_k[2]:(start_k[2] + n_k[2] - 1)];",
        paste0("    ", add_ll("log_inv_logit(eta_mid[idx])")),
        "  }"
      )
    } else if (n_npo == 0L) {
      # Pure PO likelihood with cancellation-free log1m_exp(-gap).
      model_lines <- c(
        model_lines,
        "  vector[G] gap = exp(delta);",
        "  vector[G] l1m = log1m_exp(-gap);",
        "  vector[M] off;",
        "  off[kmid] = 0.0;"
      )
      if (kmid > 1L) {
        model_lines <- c(
          model_lines,
          "  for (step in 1:(kmid - 1)) {",
          "    int m = kmid - step;",
          "    off[m] = off[m + 1] + gap[m];",
          "  }"
        )
      }
      if (kmid < M) {
        model_lines <- c(
          model_lines,
          "  for (m in (kmid + 1):M) {",
          "    off[m] = off[m - 1] - gap[m - 1];",
          "  }"
        )
      }
      model_lines <- c(
        model_lines,
        "  if (n_k[1] > 0) {",
        "    array[n_k[1]] int idx = ord_idx[start_k[1]:(start_k[1] + n_k[1] - 1)];",
        paste0("    ", add_ll("log_inv_logit(-(eta_mid[idx] + off[1]))")),
        "  }",
        "  for (k in 2:(K - 1)) {",
        "    if (n_k[k] > 0) {",
        "      array[n_k[k]] int idx = ord_idx[start_k[k]:(start_k[k] + n_k[k] - 1)];",
        "      vector[n_k[k]] em = eta_mid[idx];",
        paste0("      ", add_ll("log_inv_logit(em + off[k - 1]) + log_inv_logit(-(em + off[k])) + l1m[k - 1]")),
        "    }",
        "  }",
        "  if (n_k[K] > 0) {",
        "    array[n_k[K]] int idx = ord_idx[start_k[K]:(start_k[K] + n_k[K] - 1)];",
        paste0("    ", add_ll("log_inv_logit(eta_mid[idx] + off[M])")),
        "  }"
      )
    } else {
      # Non-PO log-spacing likelihood evaluated on the deduplicated U_npo table.
      model_lines <- c(
        model_lines,
        "  matrix[U_npo, G] u_npo = rep_matrix(delta', U_npo);"
      )
      for (t_idx in seq_len(n_npo)) {
        nc <- npo_chol[[t_idx]]
        c1 <- nc$z_start + 1L
        c2 <- nc$z_start + nc$q_t
        model_lines <- c(
          model_lines,
          sprintf(
            "  u_npo += Z_npo_u[, %d:%d] * (W_npo_%d * B_npo_%d');",
            c1, c2, t_idx, t_idx
          )
        )
      }
      model_lines <- c(
        model_lines,
        "  matrix[U_npo, G] gap;",
        "  matrix[U_npo, G] l1m;",
        "  for (g in 1:G) {",
        "    gap[, g] = exp(u_npo[, g]);",
        "    l1m[, g] = log1m_exp(-gap[, g]);",
        "  }",
        "  matrix[U_npo, M] off;",
        "  off[, kmid] = rep_vector(0.0, U_npo);"
      )
      if (kmid > 1L) {
        model_lines <- c(
          model_lines,
          "  for (step in 1:(kmid - 1)) {",
          "    int m = kmid - step;",
          "    off[, m] = off[, m + 1] + gap[, m];",
          "  }"
        )
      }
      if (kmid < M) {
        model_lines <- c(
          model_lines,
          "  for (m in (kmid + 1):M) {",
          "    off[, m] = off[, m - 1] - gap[, m - 1];",
          "  }"
        )
      }
      model_lines <- c(
        model_lines,
        "  if (n_k[1] > 0) {",
        "    array[n_k[1]] int idx = ord_idx[start_k[1]:(start_k[1] + n_k[1] - 1)];",
        paste0("    ", add_ll("log_inv_logit(-(eta_mid[idx] + off[npo_id[idx], 1]))")),
        "  }",
        "  for (k in 2:(K - 1)) {",
        "    if (n_k[k] > 0) {",
        "      array[n_k[k]] int idx = ord_idx[start_k[k]:(start_k[k] + n_k[k] - 1)];",
        "      array[n_k[k]] int nid = npo_id[idx];",
        "      vector[n_k[k]] em = eta_mid[idx];",
        paste0("      ", add_ll("log_inv_logit(em + off[nid, k - 1]) + log_inv_logit(-(em + off[nid, k])) + l1m[nid, k - 1]")),
        "    }",
        "  }",
        "  if (n_k[K] > 0) {",
        "    array[n_k[K]] int idx = ord_idx[start_k[K]:(start_k[K] + n_k[K] - 1)];",
        paste0("    ", add_ll("log_inv_logit(eta_mid[idx] + off[npo_id[idx], M])")),
        "  }"
      )
    }
  }

  stan_code <- paste(
    c(
      "data {",
      data_lines,
      "}",
      "transformed data {",
      tdata_lines,
      "}",
      "parameters {",
      param_lines,
      "}",
      "transformed parameters {",
      tparam_lines,
      "}",
      "model {",
      model_lines,
      "}"
    ),
    collapse = "\n"
  )

  list(
    stan_code = stan_code,
    stan_data = stan_data,
    part = part,
    npo_chol = npo_chol,
    x_center = x_center,
    n_compressed = as.integer(N_use),
    compressed = use_w_row
  )
}

# =============================================================================
# `stanli` Draw Extraction & MCMC Diagnostics
# =============================================================================

# Extract a plain numeric `[n_draws x n_vars]` matrix from a `stanli` fit.
bmostr_extract_stanli_matrix <- function(sl_fit) {
  da <- stanli::as_draws_array(sl_fit, include_sampler = FALSE, inc_warmup = FALSE)
  dims <- dim(da)
  if (length(dims) == 3L) {
    # Dimensions: [iteration, chain, variable]. Flattening the first two
    # dimensions in R's column-major order stacks chain 1 iterations 1..n_iter,
    # then chain 2 iterations 1..n_iter, etc., so `array(mat, c(n_iter, n_ch, n_var))`
    # reproduces `da` bit-for-bit without `drop = TRUE` edge cases.
    n_iter <- dims[1L]
    n_ch <- dims[2L]
    n_var <- dims[3L]
    vnames <- dimnames(da)[[3L]]
    mat <- matrix(as.double(da), nrow = n_iter * n_ch, ncol = n_var)
    colnames(mat) <- vnames
    return(list(mat = mat, draws_array = da))
  }
  mat <- unclass(as.matrix(da))
  list(mat = mat, draws_array = da)
}

# Compute MCMC diagnostics (divergences, max treedepth hits, max R-hat, min bulk ESS)
# and retain per-chain post-warmup NUTS sampler parameters and `lp__` for `bayesplot`.
bmostr_compute_diagnostics <- function(
  sl_fit,
  draws_array,
  key_vars,
  chains,
  iter_warmup,
  iter_sampling,
  max_treedepth
) {
  n_div <- 0L
  n_td <- 0L
  sp <- tryCatch(
    stanli::get_sampler_params(sl_fit, inc_warmup = FALSE),
    error = function(e) NULL
  )
  sampler_params <- NULL
  if (is.list(sp) && length(sp) > 0L) {
    cleaned <- vector("list", length(sp))
    all_mat <- TRUE
    for (ci in seq_along(sp)) {
      ch_mat <- sp[[ci]]
      if (is.matrix(ch_mat)) {
        if ("divergent__" %in% colnames(ch_mat)) {
          n_div <- n_div + as.integer(sum(ch_mat[, "divergent__"] > 0, na.rm = TRUE))
        }
        if ("treedepth__" %in% colnames(ch_mat)) {
          n_td <- n_td + as.integer(sum(ch_mat[, "treedepth__"] >= max_treedepth, na.rm = TRUE))
        }
        m <- matrix(
          as.double(ch_mat),
          nrow = nrow(ch_mat),
          ncol = ncol(ch_mat),
          dimnames = list(NULL, colnames(ch_mat))
        )
        cleaned[[ci]] <- m
      } else {
        all_mat <- FALSE
      }
    }
    if (all_mat) {
      sampler_params <- cleaned
    }
  }

  lp_mat <- tryCatch(
    {
      da_s <- stanli::as_draws_array(
        sl_fit,
        include_sampler = TRUE,
        inc_warmup = FALSE
      )
      if (length(dim(da_s)) == 3L && "lp__" %in% dimnames(da_s)[[3L]]) {
        matrix(
          as.double(da_s[, , "lp__", drop = FALSE]),
          nrow = dim(da_s)[1L],
          ncol = dim(da_s)[2L]
        )
      } else {
        NULL
      }
    },
    error = function(e) NULL
  )

  rhat_max <- NA_real_
  ess_bulk_min <- NA_real_
  avail_vars <- intersect(key_vars, dimnames(draws_array)[[3L]])
  if (length(avail_vars) > 0L && requireNamespace("posterior", quietly = TRUE)) {
    sub_da <- draws_array[, , avail_vars, drop = FALSE]
    summ <- tryCatch(
      suppressWarnings(posterior::summarise_draws(sub_da, "rhat", "ess_bulk")),
      error = function(e) NULL
    )
    if (is.data.frame(summ)) {
      rh <- summ$rhat[is.finite(summ$rhat)]
      es <- summ$ess_bulk[is.finite(summ$ess_bulk)]
      if (length(rh) > 0L) rhat_max <- max(rh)
      if (length(es) > 0L) ess_bulk_min <- min(es)
    }
  } else if (length(avail_vars) > 0L && length(dim(draws_array)) == 3L && dim(draws_array)[2L] >= 2L) {
    # Base-R split-Rhat fallback if `posterior` is not installed.
    rhats <- vapply(
      avail_vars,
      function(v) {
        m <- draws_array[, , v]
        n_it <- nrow(m)
        if (n_it < 4L) return(NA_real_)
        half <- floor(n_it / 2L)
        chains_split <- cbind(m[seq_len(half), , drop = FALSE], m[(n_it - half + 1L):n_it, , drop = FALSE])
        W <- mean(apply(chains_split, 2L, stats::var))
        B <- half * stats::var(colMeans(chains_split))
        if (!is.finite(W) || W <= 0) return(NA_real_)
        sqrt(((half - 1) / half * W + B / half) / W)
      },
      numeric(1)
    )
    rh <- rhats[is.finite(rhats)]
    if (length(rh) > 0L) rhat_max <- max(rh)
  }

  list(
    n_divergent = as.integer(n_div),
    max_treedepth_hits = as.integer(n_td),
    rhat_max = as.double(rhat_max),
    ess_bulk_min = as.double(ess_bulk_min),
    n_draws = as.integer(chains * iter_sampling),
    chains = as.integer(chains),
    iter_warmup = as.integer(iter_warmup),
    iter_sampling = as.integer(iter_sampling),
    sampler_params = sampler_params,
    lp = lp_mat
  )
}

# =============================================================================
# Core Fitter: `mostm_fit_bmostr()`
# =============================================================================

mostm_fit_bmostr <- function(
  setup,
  non_po = NULL,
  p_var = "yprev",
  p2_var = NULL,
  prior = NULL,
  sample_prior = c("no", "only"),
  chains = 4L,
  iter_warmup = 500L,
  iter_sampling = 500L,
  parallel_chains = NULL,
  seed = NULL,
  adapt_delta = 0.90,
  max_treedepth = 10L,
  refresh = 0L,
  compress = TRUE,
  ...
) {
  if (!requireNamespace("stanli", quietly = TRUE)) {
    mostr_abort(
      "Package 'stanli' is required for `engine = \"bmostr\"`. ",
      "Install it with:\n",
      "  install.packages(\"stanli\", repos = \"https://seantalts.r-universe.dev\")"
    )
  }
  if (!isTRUE(stanli::stanli_available())) {
    mostr_abort(
      "The 'stanli' runtime library is not installed for `engine = \"bmostr\"`. ",
      "Run `stanli::stanli_install()` once, or set the `STANLI_RUNTIME` ",
      "environment variable to a locally built runtime library."
    )
  }

  sample_prior <- match.arg(sample_prior)
  chains <- as.integer(chains)
  iter_warmup <- as.integer(iter_warmup)
  iter_sampling <- as.integer(iter_sampling)
  max_treedepth <- as.integer(max_treedepth)
  refresh <- as.integer(refresh)
  adapt_delta <- as.double(adapt_delta)
  if (!is.finite(chains) || chains < 1L) {
    mostr_abort("`chains` must be a positive integer.")
  }
  if (!is.finite(iter_warmup) || iter_warmup < 1L) {
    mostr_abort("`iter_warmup` must be a positive integer.")
  }
  if (!is.finite(iter_sampling) || iter_sampling < 1L) {
    mostr_abort("`iter_sampling` must be a positive integer.")
  }
  if (!is.finite(adapt_delta) || adapt_delta <= 0 || adapt_delta >= 1) {
    mostr_abort("`adapt_delta` must be strictly between 0 and 1.")
  }
  if (!is.finite(max_treedepth) || max_treedepth < 1L) {
    mostr_abort("`max_treedepth` must be a positive integer.")
  }

  if (is.null(parallel_chains)) {
    parallel_chains <- mostr_resolve_threads(workers = NULL, use_option = TRUE)
  } else {
    parallel_chains <- as.integer(parallel_chains)
    if (!is.finite(parallel_chains) || parallel_chains < 1L) {
      mostr_abort("`parallel_chains` must be a positive integer or NULL.")
    }
  }
  parallel_chains <- min(parallel_chains, chains)

  formula <- setup$formula
  data <- setup$data
  subset_rows <- setup$subset_rows
  eval_env <- setup$eval_env

  old_contrasts <- options(
    contrasts = c(unordered = "contr.treatment", ordered = "contr.treatment")
  )
  on.exit(options(old_contrasts), add = TRUE)

  # 1. Parse random effects and extract clean fixed-effects formula.
  re_parsed <- bmostr_parse_re(formula)
  fixed_formula <- re_parsed$fixed_formula

  # 2. Subset data and drop incomplete rows across all formula, non_po, and RE
  #    variables.
  data_sub <- if (!is.null(subset_rows)) {
    data[mostm_subset_row_index(subset_rows, nrow(data)), , drop = FALSE]
  } else {
    data
  }
  # `k` and `sp` inside `s()` are settings, not columns (see `mostr_data_vars()`).
  all_needed_vars <- unique(c(
    mostr_data_vars(fixed_formula),
    if (!is.null(non_po)) mostr_data_vars(non_po) else character(0),
    re_parsed$group_vars,
    re_parsed$slope_vars
  ))
  resp_expr <- fixed_formula[[2L]]
  rhs_plain_vars <- setdiff(all_needed_vars, all.vars(resp_expr))
  plain_rhs <- if (length(rhs_plain_vars) > 0L) {
    paste(sprintf("`%s`", rhs_plain_vars), collapse = " + ")
  } else {
    "1"
  }
  plain_fml <- stats::as.formula(
    paste(deparse1(resp_expr), "~", plain_rhs),
    env = environment(formula) %||% eval_env
  )
  mf_plain <- stats::model.frame(
    plain_fml,
    data = data_sub,
    na.action = stats::na.omit,
    drop.unused.levels = TRUE
  )
  nact <- attr(mf_plain, "na.action")
  Y <- stats::model.response(mf_plain, "any")
  if (is.null(Y)) {
    mostr_abort("The model formula must have a response variable.")
  }
  if (NCOL(Y) > 1L) {
    mostr_abort(
      "`engine = \"bmostr\"` requires a univariate ordinal response; matrix or ",
      "censored responses are not supported."
    )
  }
  n <- length(Y)
  if (n < 2L) {
    mostr_abort(
      "`engine = \"bmostr\"` requires at least two complete observations ",
      "after removing missing values."
    )
  }
  omitted <- na_action_omitted_rows(nact)
  fit_data <- if (length(omitted) == 0L && nrow(data_sub) == n) {
    data_sub
  } else {
    kept_idx <- seq_len(nrow(data_sub))
    if (length(omitted) > 0L) {
      kept_idx <- kept_idx[-omitted]
    }
    if (length(kept_idx) == n) {
      data_sub[kept_idx, , drop = FALSE]
    } else {
      markov_align_model_data(data_sub, mf_plain)
    }
  }

  # 3. Recode outcome and build fixed/spline/non_po design + RE design.
  rec <- mostr_recode_y(Y)
  y_int <- rec$y_int
  ylevels <- rec$ylevels
  K <- length(ylevels)
  M <- K - 1L
  G <- K - 2L
  kmid <- rec$kmid
  yname <- all.vars(formula)[1L]

  design <- mostr_build_nonpo_design(
    formula = fixed_formula,
    non_po = non_po,
    fit_data = fit_data,
    K = K,
    kmid = kmid,
    eval_env = eval_env
  )
  re_spec <- bmostr_build_re_design(
    re_parsed = re_parsed,
    fit_data = fit_data,
    eval_env = eval_env,
    warn_small_j = TRUE
  )

  # 4. Resolve priors and build Stan source & data.
  default_tbl <- bmostr_build_default_priors(
    design = design,
    re_spec = re_spec,
    p_var = p_var,
    p2_var = p2_var
  )
  priors_res <- bmostr_resolve_priors(prior, default_tbl)
  stan_spec <- bmostr_build_stan_model_spec(
    y_int = y_int,
    design = design,
    re_spec = re_spec,
    priors_resolved = priors_res,
    p_var = p_var,
    p2_var = p2_var,
    sample_prior = sample_prior,
    compress = compress
  )

  # 5. Compile / instantiate Stan model and run NUTS via `stanli`.
  stan_seed <- if (is.null(seed)) {
    sample.int(.Machine$integer.max, 1L)
  } else {
    as.integer(seed)
  }
  sl_model <- stanli::stanli_model(
    code = stan_spec$stan_code,
    data = stan_spec$stan_data,
    seed = stan_seed
  )
  sl_fit <- stanli::sample_model(
    model = sl_model,
    chains = chains,
    seed = stan_seed,
    warmup = iter_warmup,
    samples = iter_sampling,
    delta = adapt_delta,
    max_depth = max_treedepth,
    init_radius = 0.5,
    parallel_chains = parallel_chains,
    refresh = refresh
  )

  # 6. Extract draws and assemble exact `mostr_nonpo` `draws_theta` layout:
  #    theta = [alpha_mid (1), beta (p_loc), delta (G), gamma (p_npo)]
  ext <- bmostr_extract_stanli_matrix(sl_fit)
  raw_mat <- ext$mat
  n_draws <- nrow(raw_mat)

  anchor_name <- if (M == 1L) "Intercept" else paste0("y>=", as.character(ylevels[kmid + 1L]))
  delta_names <- if (G > 0L) paste0("log_gap_", seq_len(G)) else character(0)
  coef_names <- c(anchor_name, design$loc_names, delta_names, design$gamma_names)

  draws_theta <- matrix(0.0, nrow = n_draws, ncol = design$P_tot)
  colnames(draws_theta) <- coef_names

  # alpha_mid
  draws_theta[, 1L] <- raw_mat[, "alpha_mid"]

  # Unpenalized fixed-effect slopes beta_u -> their exact positions in X_loc.
  unpen_cols <- stan_spec$part$unpen_cols
  if (length(unpen_cols) > 0L) {
    bu_nms <- paste0("beta_u[", seq_along(unpen_cols), "]")
    draws_theta[, 1L + unpen_cols] <- raw_mat[, bu_nms, drop = FALSE]
  }

  # Penalized smooth coefficients w_s -> their exact positions in X_loc.
  smooth_blocks <- stan_spec$part$smooth_blocks
  hyper_cols <- list()
  hyper_names <- character(0)
  key_diag_vars <- c("alpha_mid")
  if (length(unpen_cols) > 0L) {
    key_diag_vars <- c(key_diag_vars, paste0("beta_u[", seq_along(unpen_cols), "]"))
  }

  for (s in seq_along(smooth_blocks)) {
    cols_s <- smooth_blocks[[s]]$cols
    ws_nms <- paste0("w_s", s, "[", seq_along(cols_s), "]")
    draws_theta[, 1L + cols_s] <- raw_mat[, ws_nms, drop = FALSE]
    tau_nm <- paste0("tau_s", s)
    hyper_cols[[length(hyper_cols) + 1L]] <- raw_mat[, tau_nm]
    hyper_names <- c(hyper_names, paste0("sds:", smooth_blocks[[s]]$term_label))
    key_diag_vars <- c(key_diag_vars, tau_nm)
  }

  # Baseline log-spacings delta[1..G].
  if (G > 0L) {
    d_nms <- paste0("delta[", seq_len(G), "]")
    draws_theta[, 1L + design$p_loc + seq_len(G)] <- raw_mat[, d_nms, drop = FALSE]
    key_diag_vars <- c(key_diag_vars, d_nms)
  }

  # Non-PO gamma coefficients in exact column-major order W_t(r, b).
  if (length(stan_spec$npo_chol) > 0L) {
    g_pos <- 0L
    for (t_idx in seq_along(stan_spec$npo_chol)) {
      nc <- stan_spec$npo_chol[[t_idx]]
      w_nms <- character(nc$q_t * nc$k_s)
      k_i <- 1L
      for (b in seq_len(nc$k_s)) {
        for (r in seq_len(nc$q_t)) {
          w_nms[k_i] <- sprintf("W_npo_%d[%d,%d]", t_idx, r, b)
          k_i <- k_i + 1L
        }
      }
      g_idx <- 1L + design$p_loc + G + g_pos + seq_len(length(w_nms))
      draws_theta[, g_idx] <- raw_mat[, w_nms, drop = FALSE]
      g_pos <- g_pos + length(w_nms)

      tau_nm <- paste0("tau_npo_", t_idx)
      hyper_cols[[length(hyper_cols) + 1L]] <- raw_mat[, tau_nm]
      hyper_names <- c(hyper_names, paste0("sd_non_po:", nc$term_label))
      key_diag_vars <- c(key_diag_vars, tau_nm)
    }
  }

  # Random-effect draws and SDs.
  draws_re <- list()
  draws_re_sd <- NULL
  if (isTRUE(re_spec$has_re)) {
    n_re <- length(re_spec$terms)
    draws_re_sd <- matrix(0.0, nrow = n_draws, ncol = n_re)
    re_sd_names <- character(n_re)
    for (r in seq_len(n_re)) {
      tm <- re_spec$terms[[r]]
      r_nms <- paste0("r_re_", r, "[", seq_len(tm$J), "]")
      r_mat <- raw_mat[, r_nms, drop = FALSE]
      colnames(r_mat) <- tm$levels
      draws_re[[tm$label]] <- r_mat

      sd_nm <- paste0("sd_re_", r)
      draws_re_sd[, r] <- raw_mat[, sd_nm]
      re_sd_names[r] <- tm$label
      hyper_cols[[length(hyper_cols) + 1L]] <- raw_mat[, sd_nm]
      hyper_names <- c(hyper_names, paste0("sd:", tm$label))
      key_diag_vars <- c(key_diag_vars, sd_nm)
    }
    colnames(draws_re_sd) <- re_sd_names
  }

  draws_hyper <- if (length(hyper_cols) > 0L) {
    hm <- do.call(cbind, hyper_cols)
    colnames(hm) <- hyper_names
    hm
  } else {
    matrix(numeric(0), nrow = n_draws, ncol = 0L)
  }

  # 7. Diagnostics and user-friendly convergence warnings.
  diagnostics <- bmostr_compute_diagnostics(
    sl_fit = sl_fit,
    draws_array = ext$draws_array,
    key_vars = key_diag_vars,
    chains = chains,
    iter_warmup = iter_warmup,
    iter_sampling = iter_sampling,
    max_treedepth = max_treedepth
  )
  if (diagnostics$n_divergent > 0L) {
    warning(
      "Stan reported ",
      diagnostics$n_divergent,
      " divergent transition(s) during sampling. Consider increasing ",
      "`adapt_delta` (for example `adapt_delta = 0.95`) or tightening ",
      "weakly identified priors.",
      call. = FALSE
    )
  }
  if (is.finite(diagnostics$rhat_max) && diagnostics$rhat_max > 1.05) {
    warning(
      "Maximum R-hat is ",
      formatC(diagnostics$rhat_max, digits = 3L, format = "f"),
      " (> 1.05), indicating chains may not have mixed. Consider increasing ",
      "`iter_warmup` and `iter_sampling`.",
      call. = FALSE
    )
  }

  # Posterior medians on the public `[y>=2..y>=K, beta, gamma]` scale.
  pub_draws_theta <- bmostr_public_draws_theta_mat(
    draws_theta = draws_theta,
    yunique = ylevels,
    p_loc = design$p_loc,
    M = M,
    G = G,
    kmid = kmid
  )
  kof <- apply(pub_draws_theta, 2L, stats::median)

  # Strip training row indices/vectors from stored `re_spec` & `nonpo_spec` to
  # keep the fitted object lightweight.
  nonpo_spec <- design
  nonpo_spec$X_loc <- NULL
  nonpo_spec$Z_npo <- NULL

  re_spec_light <- re_spec
  if (isTRUE(re_spec_light$has_re)) {
    re_spec_light$terms <- lapply(re_spec_light$terms, function(tm) {
      tm$level_idx <- NULL
      tm$slope_vec <- NULL
      tm
    })
  }

  Terms_full <- attr(mf_plain, "terms")
  xlevels_all <- unique_named_list(design$loc_spec$xlevels, design$npo_spec$xlevels)

  fit <- structure(
    list(
      call = NULL,
      formula = formula,
      fixed_formula = fixed_formula,
      non_po = non_po,
      terms = Terms_full,
      xlevels = xlevels_all,
      contrasts = design$loc_spec$contrasts,
      na.action = nact,
      coefficients = kof,
      draws_theta = draws_theta,
      draws_re = draws_re,
      draws_re_sd = draws_re_sd,
      draws_hyper = draws_hyper,
      diagnostics = diagnostics,
      priors = priors_res$table,
      sample_prior = sample_prior,
      stan_code = stan_spec$stan_code,
      re_spec = re_spec_light,
      nonpo_spec = nonpo_spec,
      yunique = ylevels,
      freq = rec$freq,
      non.slopes = as.integer(M),
      kmid = as.integer(kmid),
      interceptRef = as.integer(kmid),
      nobs = as.integer(n),
      n_compressed = stan_spec$n_compressed,
      compressed = stan_spec$compressed,
      yname = yname,
      family = "logistic",
      x = design$X_loc,
      z_npo = design$Z_npo,
      y = Y
    ),
    class = "bmostr_fit"
  )

  list(fit = fit, fit_data = fit_data)
}

# =============================================================================
# Intermittent Missingness, Ocens(), & Joint Bayesian `start_formula`
# (Mega-Vectorized A3 Pure-Stan Hybrid HMM)
# =============================================================================

# Prepare patient-level starting-state data and design matrices for joint
# Bayesian estimation of `start_formula` inside Stan.
bmostr_prepare_start_model_data <- function(
  start_spec,
  sub_data,
  id_var,
  time_var,
  p_var,
  eval_env
) {
  if (is.null(start_spec)) {
    return(NULL)
  }
  first_info <- markov_patient_first_rows(sub_data, id_var, time_var)
  first_df <- sub_data[first_info$first_row, , drop = FALSE]
  ids <- first_info$ids
  s0_chr <- as_state_labels(first_df[[p_var]])
  recorded <- !is.na(s0_chr)

  rec_idx <- which(recorded)
  miss_idx <- which(!recorded)
  N_rec <- length(rec_idx)
  miss_ids <- ids[miss_idx]
  start_labels <- start_spec$start_labels
  S_start <- length(start_labels)

  if (N_rec == 0L) {
    mostr_abort(
      "No patient has a recorded starting state (`",
      p_var,
      "` on their first row) in `start_states` (",
      paste(start_labels, collapse = ", "),
      "), so starting-state weights cannot be estimated."
    )
  }

  y_start_rec <- as.integer(match(s0_chr[rec_idx], start_labels))
  start_counts <- as.double(tabulate(y_start_rec, nbins = S_start))
  rec_df <- first_df[rec_idx, , drop = FALSE]
  miss_df <- first_df[miss_idx, , drop = FALSE]

  start_design <- NULL
  start_part <- NULL
  X_start_rec <- NULL
  x_center_start <- numeric(0)
  X_start_mix_u <- NULL
  miss_id_to_mix <- stats::setNames(rep.int(1L, length(miss_ids)), miss_ids)

  if (isTRUE(start_spec$has_covariates) && S_start >= 2L) {
    if (length(miss_idx) > 0L) {
      for (v in start_spec$vars) {
        if (is.factor(rec_df[[v]]) || is.character(rec_df[[v]])) {
          seen_vals <- unique(as.character(rec_df[[v]]))
          needed_vals <- unique(as.character(miss_df[[v]]))
          unseen <- setdiff(needed_vals, seen_vals)
          if (length(unseen)) {
            mostr_abort(
              "The `start_formula` covariate `",
              v,
              "` has level",
              if (length(unseen) > 1L) "s " else " ",
              paste(unseen, collapse = ", "),
              " only among patients with a missing starting state, so ",
              "starting-state weights cannot be estimated for ",
              if (length(unseen) > 1L) "those levels." else "that level."
            )
          }
        }
      }
    }

    rec_df$.markov_start_state <- factor(
      s0_chr[rec_idx],
      levels = start_labels,
      ordered = TRUE
    )
    start_fml <- stats::update(start_spec$formula, .markov_start_state ~ .)
    kmid_start <- max(1L, as.integer(ceiling((S_start - 1L) / 2)))
    start_design <- tryCatch(
      mostr_build_nonpo_design(
        formula = start_fml,
        non_po = NULL,
        fit_data = rec_df,
        K = S_start,
        kmid = kmid_start,
        eval_env = environment(start_spec$formula) %||% eval_env
      ),
      error = function(e) {
        mostr_abort(
          "The starting-state model (`start_formula = ",
          deparse1(start_spec$formula),
          "`) could not be constructed: ",
          conditionMessage(e)
        )
      }
    )
    start_part <- bmostr_partition_start_columns(start_design)
    X_start_rec <- start_design$X_loc
    storage.mode(X_start_rec) <- "double"
    if (length(start_part$unpen_cols) > 0L) {
      x_center_start <- as.double(colMeans(X_start_rec[, start_part$unpen_cols, drop = FALSE]))
    }

    if (length(miss_idx) > 0L) {
      X_start_miss <- mostr_nonpo_eval_design(
        list(nonpo_spec = start_design, yunique = start_labels),
        miss_df
      )$X_loc
      mix_grp <- markov_distinct_rows(X_start_miss)
      X_start_mix_u <- unname(X_start_miss[!duplicated(mix_grp), , drop = FALSE])
      storage.mode(X_start_mix_u) <- "double"
      miss_id_to_mix <- stats::setNames(as.integer(mix_grp), miss_ids)
    } else {
      X_start_mix_u <- matrix(numeric(0), nrow = 0L, ncol = start_design$p_loc)
      miss_id_to_mix <- integer(0)
    }
  }

  list(
    S_start = as.integer(S_start),
    start_labels = start_labels,
    start_pos = as.integer(start_spec$start_pos),
    has_covariates = isTRUE(start_spec$has_covariates) && S_start >= 2L,
    N_rec = as.integer(N_rec),
    y_start_rec = y_start_rec,
    start_counts = start_counts,
    miss_ids = miss_ids,
    miss_df = miss_df,
    miss_id_to_mix = miss_id_to_mix,
    start_design = start_design,
    start_part = start_part,
    X_start_rec = X_start_rec,
    x_center_start = x_center_start,
    X_start_mix_u = X_start_mix_u,
    N_mix = if (!is.null(X_start_mix_u)) as.integer(nrow(X_start_mix_u)) else 0L
  )
}

# Pre-index stretch transitions into mega-vectorized A3 exact-step (`ex_*`) and
# range-step (`rg_*`) flat arrays so the Stan forward loop has zero exp() or
# inv_logit() calls and handles arbitrary absorbing state sets, additive or
# general `yprev` layouts, `non_po` (including `non_po` with `yprev`), and REs.
bmostr_build_a3_plan <- function(
  plan,
  start_spec,
  start_prep,
  npo_row_map,
  re_spec,
  step_data_rep,
  p_var
) {
  S_str <- length(plan$stretch_n_steps)
  T_str <- length(plan$step_lo)
  if (S_str == 0L || T_str == 0L) {
    return(NULL)
  }

  K <- length(plan$labels)
  absorb <- as.integer(plan$absorb)
  additive <- identical(plan$layout, "additive")
  has_npo <- !is.null(npo_row_map) && length(npo_row_map) > 0L
  first_step <- as.integer(plan$stretch_first_step)
  n_steps <- as.integer(plan$stretch_n_steps)
  first_prev <- as.integer(plan$stretch_first_prev)
  stretch_weight <- as.double(plan$stretch_weight)
  use_w_str <- any(stretch_weight != 1.0)

  # Map each stretch to its mixed-start covariate profile index (0 if known start).
  stretch_mix_id <- integer(S_str)
  if (!is.null(start_spec)) {
    for (s in seq_len(S_str)) {
      if (first_prev[s] == 0L) {
        rep_inst <- match(s, plan$instances$stretch)
        rep_id <- as.character(plan$instances$id[rep_inst])
        if (isTRUE(start_prep$has_covariates)) {
          stretch_mix_id[s] <- as.integer(start_prep$miss_id_to_mix[[rep_id]])
        } else {
          stretch_mix_id[s] <- 1L
        }
      }
    }
  }

  ex_u <- integer()
  ex_j <- integer()
  ex_k <- integer()
  ex_gap_row <- integer()
  ex_npo <- integer()

  rg_u <- integer()
  rg_j <- integer()
  rg_gap_row <- integer()
  rg_npo <- integer()

  step_is_exact <- integer(T_str)
  step_pstart <- integer(T_str)
  step_plen <- integer(T_str)
  step_is_mix <- integer(T_str)
  step_abs_start <- integer(T_str)
  step_abs_len <- integer(T_str)
  abs_carry_state <- integer()

  for (s in seq_len(S_str)) {
    u0 <- first_step[s]
    ns <- n_steps[s]
    fp <- first_prev[s]
    for (t in seq_len(ns)) {
      u <- u0 + t - 1L
      lo_u <- plan$step_lo[u]
      hi_u <- plan$step_hi[u]
      is_ex <- as.integer(lo_u == hi_u)
      step_is_exact[u] <- is_ex

      if (t == 1L && fp > 0L) {
        js <- fp
        step_is_mix[u] <- 0L
        abs_carry <- integer(0)
        gap_rows <- as.integer(plan$stretch_first_row[s])
        z_rows <- if (has_npo) as.integer(npo_row_map[plan$stretch_first_z_row[s]]) else integer(0)
      } else if (t == 1L) {
        js <- as.integer(start_spec$start_pos)
        step_is_mix[u] <- 1L
        abs_carry <- integer(0)
        gap_rows <- as.integer(plan$step_rows[u, js])
        z_rows <- if (has_npo) as.integer(npo_row_map[plan$step_z_rows[u, js]]) else integer(0)
      } else {
        plo <- plan$step_lo[u - 1L]
        phi <- plan$step_hi[u - 1L]
        prev_range <- seq.int(plo, phi)
        js <- setdiff(prev_range, absorb)
        abs_carry <- intersect(intersect(prev_range, absorb), seq.int(lo_u, hi_u))
        step_is_mix[u] <- 0L
        gap_rows <- if (length(js) > 0L) as.integer(plan$step_rows[u, js]) else integer(0)
        z_rows <- if (has_npo && length(js) > 0L) {
          as.integer(npo_row_map[plan$step_z_rows[u, js]])
        } else {
          integer(0)
        }
      }

      step_abs_len[u] <- length(abs_carry)
      if (length(abs_carry) > 0L) {
        step_abs_start[u] <- length(abs_carry_state) + 1L
        abs_carry_state <- c(abs_carry_state, as.integer(abs_carry))
      } else {
        step_abs_start[u] <- 1L
      }

      n_j <- length(js)
      step_plen[u] <- n_j
      if (n_j > 0L) {
        if (is_ex == 1L) {
          step_pstart[u] <- length(ex_u) + 1L
          ex_u <- c(ex_u, rep.int(u, n_j))
          ex_j <- c(ex_j, as.integer(js))
          ex_k <- c(ex_k, rep.int(lo_u, n_j))
          ex_gap_row <- c(ex_gap_row, gap_rows)
          if (has_npo) ex_npo <- c(ex_npo, z_rows)
        } else {
          step_pstart[u] <- length(rg_u) + 1L
          rg_u <- c(rg_u, rep.int(u, n_j))
          rg_j <- c(rg_j, as.integer(js))
          rg_gap_row <- c(rg_gap_row, gap_rows)
          if (has_npo) rg_npo <- c(rg_npo, z_rows)
        }
      } else {
        step_pstart[u] <- 1L
      }
    }
  }

  N_ex <- length(ex_u)
  ex_ord <- if (N_ex > 0L) order(ex_k) else integer(0)
  ex_nk <- if (N_ex > 0L) tabulate(ex_k, nbins = K) else rep.int(0L, K)
  ex_sk <- if (N_ex > 0L) {
    pmin(cumsum(c(1L, utils::head(ex_nk, -1L))), N_ex)
  } else {
    rep.int(1L, K)
  }

  # Evaluate RE group IDs and slopes on the representative stretch step rows.
  re_terms_str <- list()
  if (isTRUE(re_spec$has_re)) {
    labels <- plan$labels
    for (r in seq_along(re_spec$terms)) {
      tm <- re_spec$terms[[r]]
      keys_rep <- bmostr_re_group_keys(step_data_rep, tm$group_vars)
      step_re_id <- as.integer(match(keys_rep, tm$levels))
      if (anyNA(step_re_id)) {
        mostr_abort(
          "Internal error: stretch step row has an unseen random-effect level in `",
          tm$group_label,
          "`."
        )
      }
      if (isTRUE(tm$is_intercept)) {
        re_terms_str[[r]] <- list(
          step_re_id = step_re_id,
          is_intercept = TRUE,
          pair_dependent = FALSE,
          step_re_x = NULL,
          ex_re_x = NULL,
          rg_re_x = NULL
        )
      } else {
        slope_vars_r <- if (!is.null(tm$slope_spec$terms)) {
          all.vars(tm$slope_spec$terms)
        } else {
          character(0)
        }
        if (p_var %in% slope_vars_r) {
          ex_re_x <- if (N_ex > 0L) {
            df_ex <- step_data_rep[ex_u, , drop = FALSE]
            df_ex[[p_var]] <- markov_previous_state_values(labels[ex_j], step_data_rep[[p_var]])
            bmostr_eval_re_slope(tm, df_ex)
          } else {
            numeric(0)
          }
          rg_re_x <- if (length(rg_u) > 0L) {
            df_rg <- step_data_rep[rg_u, , drop = FALSE]
            df_rg[[p_var]] <- markov_previous_state_values(labels[rg_j], step_data_rep[[p_var]])
            bmostr_eval_re_slope(tm, df_rg)
          } else {
            numeric(0)
          }
          re_terms_str[[r]] <- list(
            step_re_id = step_re_id,
            is_intercept = FALSE,
            pair_dependent = TRUE,
            step_re_x = NULL,
            ex_re_x = ex_re_x,
            rg_re_x = rg_re_x
          )
        } else {
          re_terms_str[[r]] <- list(
            step_re_id = step_re_id,
            is_intercept = FALSE,
            pair_dependent = FALSE,
            step_re_x = bmostr_eval_re_slope(tm, step_data_rep),
            ex_re_x = NULL,
            rg_re_x = NULL
          )
        }
      }
    }
  }

  list(
    S_str = as.integer(S_str),
    T_str = as.integer(T_str),
    G_gap = as.integer(nrow(plan$x_gap)),
    additive = additive,
    first_step = first_step,
    n_steps = n_steps,
    first_prev = first_prev,
    stretch_weight = stretch_weight,
    use_w_str = use_w_str,
    stretch_mix_id = as.integer(stretch_mix_id),
    has_mixed = any(step_is_mix == 1L),
    step_lo = as.integer(plan$step_lo),
    step_hi = as.integer(plan$step_hi),
    step_is_exact = step_is_exact,
    has_exact_steps = any(step_is_exact == 1L),
    has_range_steps = any(step_is_exact == 0L),
    step_pstart = step_pstart,
    step_plen = step_plen,
    step_is_mix = step_is_mix,
    step_abs_start = step_abs_start,
    step_abs_len = step_abs_len,
    N_abs_carry = as.integer(length(abs_carry_state)),
    abs_carry_state = as.integer(abs_carry_state),
    N_ex = as.integer(N_ex),
    ex_u = as.integer(ex_u),
    ex_j = as.integer(ex_j),
    ex_gap_row = as.integer(ex_gap_row),
    ex_npo = as.integer(ex_npo),
    ex_ord = as.integer(ex_ord),
    ex_nk = as.integer(ex_nk),
    ex_sk = as.integer(ex_sk),
    N_rg = as.integer(length(rg_u)),
    rg_u = as.integer(rg_u),
    rg_j = as.integer(rg_j),
    rg_gap_row = as.integer(rg_gap_row),
    rg_npo = as.integer(rg_npo),
    re_terms_str = re_terms_str
  )
}

# Build Stan source code & data for the A3 hybrid HMM + optional joint Bayesian
# `start_formula` model. Supports N_obs >= 0, S_str >= 0, additive & general
# `yprev` layouts, `s()`, `non_po`, arbitrary absorbing states, all RE terms,
# `Ocens()`, and `sample_prior = "only"`.
bmostr_build_stan_path_model_spec <- function(
  y_obs_int,
  X_loc_obs,
  Z_npo_obs,
  re_obs_spec,
  plan,
  a3,
  design,
  re_spec,
  priors_resolved,
  x_center,
  start_spec = NULL,
  start_prep = NULL,
  npo_u_table = NULL,
  npo_id_obs = integer(0),
  p_var = "yprev",
  p2_var = NULL,
  sample_prior = c("no", "only"),
  compress = TRUE
) {
  sample_prior <- match.arg(sample_prior)
  K <- as.integer(design$K)
  M <- as.integer(design$M)
  G <- as.integer(design$G)
  kmid <- as.integer(design$kmid)

  part <- bmostr_partition_loc_columns(design, p_var = p_var, p2_var = p2_var)
  unpen_cols <- part$unpen_cols
  P_u <- length(unpen_cols)
  smooth_blocks <- part$smooth_blocks
  n_smooth <- length(smooth_blocks)
  npo_chol <- bmostr_build_npo_chol(design)
  n_npo <- length(npo_chol)
  n_re <- if (isTRUE(re_spec$has_re)) length(re_spec$terms) else 0L

  prior_tbl <- priors_resolved$table
  prior_parsed <- priors_resolved$parsed

  if (identical(sample_prior, "only")) {
    flat_rows <- which(vapply(prior_parsed, function(p) p$dist == "flat", logical(1)))
    if (length(flat_rows) > 0L) {
      mostr_abort(
        "`sample_prior = \"only\"` requires proper priors on all parameters, ",
        "but \"flat\" was specified for: ",
        paste0("`", prior_tbl$coef[flat_rows], "`", collapse = ", "),
        "."
      )
    }
  }

  get_parsed_prior <- function(cls, coef_nm) {
    hit <- which(prior_tbl$class == cls & prior_tbl$coef == coef_nm)
    if (length(hit) != 1L) {
      mostr_abort(
        "Internal error: could not resolve prior for class `",
        cls,
        "`, coef `",
        coef_nm,
        "`."
      )
    }
    prior_parsed[[hit]]
  }

  has_lik <- identical(sample_prior, "no")

  # --- Block 1: Observed-to-observed transitions (N_obs >= 0) ---
  N_obs_raw <- length(y_obs_int)
  N_obs_use <- 0L
  use_w_obs <- FALSE
  comp_obs <- NULL
  if (has_lik && N_obs_raw > 0L) {
    comp_obs <- bmostr_compress_rows(
      y_int = y_obs_int,
      X_loc = X_loc_obs,
      Z_npo = Z_npo_obs,
      re_spec = re_obs_spec,
      compress = compress
    )
    keep_obs <- comp_obs$keep_idx
    N_obs_use <- length(keep_obs)
    y_obs_use <- y_obs_int[keep_obs]
    X_loc_obs_use <- X_loc_obs[keep_obs, , drop = FALSE]
    npo_id_obs_use <- if (n_npo > 0L) npo_id_obs[keep_obs] else integer(0)
    use_w_obs <- isTRUE(comp_obs$compressed)
  }

  # --- Block 2: Stretches (S_str >= 0) ---
  has_str <- has_lik && !is.null(a3) && a3$S_str > 0L
  has_ex <- has_str && a3$N_ex > 0L
  has_rg <- has_str && a3$N_rg > 0L
  has_abs_carry <- has_str && a3$N_abs_carry > 0L
  has_mixed <- has_str && isTRUE(a3$has_mixed)

  # --- Starting-state model (joint in Stan when S_start >= 2) ---
  has_start_model <- !is.null(start_prep) && start_prep$S_start >= 2L
  S_start <- if (has_start_model) as.integer(start_prep$S_start) else 0L
  Ms <- max(0L, S_start - 1L)
  Gs <- max(0L, S_start - 2L)
  has_start_cov <- has_start_model && isTRUE(start_prep$has_covariates)
  start_part <- if (has_start_cov) start_prep$start_part else NULL
  P_u_start <- if (has_start_cov) length(start_part$unpen_cols) else 0L
  smooth_blocks_start <- if (has_start_cov) start_part$smooth_blocks else list()
  n_smooth_start <- length(smooth_blocks_start)
  has_start_rec_lik <- has_lik && has_start_model && start_prep$N_rec > 0L
  has_start_mix_cov <- has_lik && has_start_cov && has_mixed && start_prep$N_mix > 0L

  # Determine which smooth blocks in main model depend on `yprev` (nonzero in x_prev).
  smooth_has_prev <- rep(FALSE, n_smooth)
  if (has_str && isTRUE(a3$additive) && n_smooth > 0L && !is.null(plan$x_prev)) {
    for (s in seq_len(n_smooth)) {
      cols_s <- smooth_blocks[[s]]$cols
      smooth_has_prev[s] <- any(plan$x_prev[, cols_s, drop = FALSE] != 0)
    }
  }

  # --- Assemble Stan data list ---
  stan_data <- list(
    K = as.integer(K),
    kmid = as.integer(kmid)
  )
  if (P_u > 0L) {
    stan_data$P_u <- as.integer(P_u)
    stan_data$x_center <- as.array(as.double(x_center))
  }
  if (n_npo > 0L) {
    for (t_idx in seq_len(n_npo)) {
      nc <- npo_chol[[t_idx]]
      stan_data[[paste0("L_state_", t_idx)]] <- nc$L_state
      if (isTRUE(nc$is_2d)) {
        stan_data[[paste0("L_time_", t_idx)]] <- nc$L_time
      }
      if (has_lik) {
        stan_data[[paste0("B_npo_", t_idx)]] <- nc$B_t
      }
    }
    if (has_lik) {
      stan_data$U_npo <- as.integer(npo_u_table$U_npo)
      stan_data$Q_npo <- as.integer(ncol(npo_u_table$Z_npo_u))
      stan_data$Z_npo_u <- npo_u_table$Z_npo_u
    }
  }

  if (N_obs_use > 0L) {
    stan_data$N_obs <- as.integer(N_obs_use)
    if (P_u > 0L) {
      X_obs_uc <- sweep(X_loc_obs_use[, unpen_cols, drop = FALSE], 2L, x_center, "-")
      storage.mode(X_obs_uc) <- "double"
      stan_data$X_obs_uc <- X_obs_uc
    }
    for (s in seq_len(n_smooth)) {
      cols_s <- smooth_blocks[[s]]$cols
      Z_s <- X_loc_obs_use[, cols_s, drop = FALSE]
      storage.mode(Z_s) <- "double"
      stan_data[[paste0("Z_s", s, "_obs")]] <- Z_s
    }
    if (n_npo > 0L) {
      stan_data$npo_id_obs <- as.array(as.integer(npo_id_obs_use))
    }
    if (n_re > 0L) {
      for (r in seq_len(n_re)) {
        tm_obs <- re_obs_spec$terms[[r]]
        stan_data[[paste0("re_id_", r, "_obs")]] <- as.array(as.integer(tm_obs$level_idx[keep_obs]))
        if (!isTRUE(tm_obs$is_intercept)) {
          stan_data[[paste0("re_x_", r, "_obs")]] <- as.array(as.double(tm_obs$slope_vec[keep_obs]))
        }
      }
    }
    slices_obs <- bmostr_pack_y_slices(y_obs_use, K)
    stan_data$n_k <- slices_obs$n_k
    stan_data$ord_idx <- slices_obs$ord_idx
    stan_data$start_k <- slices_obs$start_k
    if (use_w_obs) {
      stan_data$w_obs <- as.array(as.double(comp_obs$w_row))
    }
  }

  if (has_str) {
    stan_data$S_str <- as.integer(a3$S_str)
    stan_data$T_str <- as.integer(a3$T_str)
    stan_data$G_gap <- as.integer(a3$G_gap)
    if (P_u > 0L) {
      X_gap_uc <- sweep(plan$x_gap[, unpen_cols, drop = FALSE], 2L, x_center, "-")
      storage.mode(X_gap_uc) <- "double"
      stan_data$X_gap_uc <- X_gap_uc
      if (isTRUE(a3$additive)) {
        X_prev_u <- plan$x_prev[, unpen_cols, drop = FALSE]
        storage.mode(X_prev_u) <- "double"
        stan_data$X_prev_u <- X_prev_u
      }
    }
    for (s in seq_len(n_smooth)) {
      cols_s <- smooth_blocks[[s]]$cols
      Z_sg <- plan$x_gap[, cols_s, drop = FALSE]
      storage.mode(Z_sg) <- "double"
      stan_data[[paste0("Z_s", s, "_gap")]] <- Z_sg
      if (isTRUE(smooth_has_prev[s])) {
        Z_sp <- plan$x_prev[, cols_s, drop = FALSE]
        storage.mode(Z_sp) <- "double"
        stan_data[[paste0("Z_s", s, "_prev")]] <- Z_sp
      }
    }
    if (n_re > 0L) {
      for (r in seq_len(n_re)) {
        rt <- a3$re_terms_str[[r]]
        stan_data[[paste0("step_re_id_", r)]] <- as.array(as.integer(rt$step_re_id))
        if (!isTRUE(rt$is_intercept)) {
          if (!isTRUE(rt$pair_dependent)) {
            stan_data[[paste0("step_re_x_", r)]] <- as.array(as.double(rt$step_re_x))
          } else {
            if (has_ex) stan_data[[paste0("ex_re_x_", r)]] <- as.array(as.double(rt$ex_re_x))
            if (has_rg) stan_data[[paste0("rg_re_x_", r)]] <- as.array(as.double(rt$rg_re_x))
          }
        }
      }
    }
    stan_data$first_step <- as.array(as.integer(a3$first_step))
    stan_data$n_steps <- as.array(as.integer(a3$n_steps))
    if (isTRUE(a3$use_w_str)) {
      stan_data$stretch_weight <- as.array(as.double(a3$stretch_weight))
    }
    stan_data$step_lo <- as.array(as.integer(a3$step_lo))
    stan_data$step_hi <- as.array(as.integer(a3$step_hi))
    if (isTRUE(a3$has_exact_steps) && isTRUE(a3$has_range_steps)) {
      stan_data$step_is_exact <- as.array(as.integer(a3$step_is_exact))
    }
    stan_data$step_pstart <- as.array(as.integer(a3$step_pstart))
    stan_data$step_plen <- as.array(as.integer(a3$step_plen))
    if (has_mixed) {
      stan_data$step_is_mix <- as.array(as.integer(a3$step_is_mix))
      if (has_start_cov) {
        stan_data$stretch_mix_id <- as.array(as.integer(a3$stretch_mix_id))
      }
    }
    if (has_abs_carry) {
      stan_data$N_abs_carry <- as.integer(a3$N_abs_carry)
      stan_data$abs_carry_state <- as.array(as.integer(a3$abs_carry_state))
      stan_data$step_abs_start <- as.array(as.integer(a3$step_abs_start))
      stan_data$step_abs_len <- as.array(as.integer(a3$step_abs_len))
    }
    if (has_ex) {
      stan_data$N_ex <- as.integer(a3$N_ex)
      stan_data$ex_u <- as.array(as.integer(a3$ex_u))
      stan_data$ex_j <- as.array(as.integer(a3$ex_j))
      stan_data$ex_gap_row <- as.array(as.integer(a3$ex_gap_row))
      if (n_npo > 0L) stan_data$ex_npo <- as.array(as.integer(a3$ex_npo))
      stan_data$ex_ord <- as.array(as.integer(a3$ex_ord))
      stan_data$ex_nk <- as.array(as.integer(a3$ex_nk))
      stan_data$ex_sk <- as.array(as.integer(a3$ex_sk))
    }
    if (has_rg) {
      stan_data$N_rg <- as.integer(a3$N_rg)
      stan_data$rg_u <- as.array(as.integer(a3$rg_u))
      stan_data$rg_j <- as.array(as.integer(a3$rg_j))
      stan_data$rg_gap_row <- as.array(as.integer(a3$rg_gap_row))
      if (n_npo > 0L) stan_data$rg_npo <- as.array(as.integer(a3$rg_npo))
    }
  }

  if (has_start_model) {
    stan_data$S_start <- as.integer(S_start)
    if (!has_start_cov) {
      if (has_start_rec_lik) {
        stan_data$start_counts <- as.array(as.double(start_prep$start_counts))
      }
    } else {
      if (P_u_start > 0L) {
        stan_data$P_u_start <- as.integer(P_u_start)
        stan_data$x_center_start <- as.array(as.double(start_prep$x_center_start))
      }
      if (has_start_rec_lik) {
        stan_data$N_rec <- as.integer(start_prep$N_rec)
        if (P_u_start > 0L) {
          X_sr_uc <- sweep(
            start_prep$X_start_rec[, start_part$unpen_cols, drop = FALSE],
            2L,
            start_prep$x_center_start,
            "-"
          )
          storage.mode(X_sr_uc) <- "double"
          stan_data$X_start_rec_uc <- X_sr_uc
        }
        for (ss in seq_len(n_smooth_start)) {
          cols_ss <- smooth_blocks_start[[ss]]$cols
          Z_ss <- start_prep$X_start_rec[, cols_ss, drop = FALSE]
          storage.mode(Z_ss) <- "double"
          stan_data[[paste0("Z_s_start", ss, "_rec")]] <- Z_ss
        }
        sl_s <- bmostr_pack_y_slices(start_prep$y_start_rec, S_start)
        stan_data$n_ks <- sl_s$n_k
        stan_data$ord_idx_s <- sl_s$ord_idx
        stan_data$start_ks <- sl_s$start_k
      }
      if (has_start_mix_cov) {
        stan_data$N_mix <- as.integer(start_prep$N_mix)
        if (P_u_start > 0L) {
          X_sm_uc <- sweep(
            start_prep$X_start_mix_u[, start_part$unpen_cols, drop = FALSE],
            2L,
            start_prep$x_center_start,
            "-"
          )
          storage.mode(X_sm_uc) <- "double"
          stan_data$X_start_mix_uc <- X_sm_uc
        }
        for (ss in seq_len(n_smooth_start)) {
          cols_ss <- smooth_blocks_start[[ss]]$cols
          Z_ssm <- start_prep$X_start_mix_u[, cols_ss, drop = FALSE]
          storage.mode(Z_ssm) <- "double"
          stan_data[[paste0("Z_s_start", ss, "_mix")]] <- Z_ssm
        }
      }
    }
  }

  # --- Generate Stan source code ---
  data_lines <- c(
    "  int<lower=2> K;",
    "  int<lower=1, upper=K-1> kmid;"
  )
  if (P_u > 0L) {
    data_lines <- c(data_lines, "  int<lower=1> P_u;", "  row_vector[P_u] x_center;")
  }
  if (n_npo > 0L) {
    for (t_idx in seq_len(n_npo)) {
      nc <- npo_chol[[t_idx]]
      data_lines <- c(
        data_lines,
        sprintf("  matrix[%d, %d] L_state_%d;", nc$k_s, nc$k_s, t_idx)
      )
      if (isTRUE(nc$is_2d)) {
        data_lines <- c(
          data_lines,
          sprintf("  matrix[%d, %d] L_time_%d;", nc$q_t, nc$q_t, t_idx)
        )
      }
      if (has_lik) {
        data_lines <- c(
          data_lines,
          sprintf("  matrix[%d, %d] B_npo_%d;", G, nc$k_s, t_idx)
        )
      }
    }
    if (has_lik) {
      data_lines <- c(
        data_lines,
        "  int<lower=1> U_npo;",
        "  int<lower=1> Q_npo;",
        "  matrix[U_npo, Q_npo] Z_npo_u;"
      )
    }
  }
  if (N_obs_use > 0L) {
    data_lines <- c(data_lines, "  int<lower=1> N_obs;")
    if (P_u > 0L) data_lines <- c(data_lines, "  matrix[N_obs, P_u] X_obs_uc;")
    for (s in seq_len(n_smooth)) {
      q_s <- length(smooth_blocks[[s]]$cols)
      data_lines <- c(data_lines, sprintf("  matrix[N_obs, %d] Z_s%d_obs;", q_s, s))
    }
    if (n_npo > 0L) {
      data_lines <- c(data_lines, "  array[N_obs] int<lower=1, upper=U_npo> npo_id_obs;")
    }
    if (n_re > 0L) {
      for (r in seq_len(n_re)) {
        tm <- re_spec$terms[[r]]
        data_lines <- c(
          data_lines,
          sprintf("  array[N_obs] int<lower=1, upper=%d> re_id_%d_obs;", tm$J, r)
        )
        if (!isTRUE(tm$is_intercept)) {
          data_lines <- c(data_lines, sprintf("  vector[N_obs] re_x_%d_obs;", r))
        }
      }
    }
    data_lines <- c(
      data_lines,
      "  array[K] int<lower=0> n_k;",
      "  array[N_obs] int<lower=1, upper=N_obs> ord_idx;",
      "  array[K] int<lower=1> start_k;"
    )
    if (use_w_obs) {
      data_lines <- c(data_lines, "  vector[N_obs] w_obs;")
    }
  }
  if (has_str) {
    data_lines <- c(
      data_lines,
      "  int<lower=1> S_str;",
      "  int<lower=1> T_str;",
      "  int<lower=1> G_gap;"
    )
    if (P_u > 0L) {
      data_lines <- c(data_lines, "  matrix[G_gap, P_u] X_gap_uc;")
      if (isTRUE(a3$additive)) {
        data_lines <- c(data_lines, "  matrix[K, P_u] X_prev_u;")
      }
    }
    for (s in seq_len(n_smooth)) {
      q_s <- length(smooth_blocks[[s]]$cols)
      data_lines <- c(data_lines, sprintf("  matrix[G_gap, %d] Z_s%d_gap;", q_s, s))
      if (isTRUE(smooth_has_prev[s])) {
        data_lines <- c(data_lines, sprintf("  matrix[K, %d] Z_s%d_prev;", q_s, s))
      }
    }
    if (n_re > 0L) {
      for (r in seq_len(n_re)) {
        tm <- re_spec$terms[[r]]
        rt <- a3$re_terms_str[[r]]
        data_lines <- c(
          data_lines,
          sprintf("  array[T_str] int<lower=1, upper=%d> step_re_id_%d;", tm$J, r)
        )
        if (!isTRUE(rt$is_intercept)) {
          if (!isTRUE(rt$pair_dependent)) {
            data_lines <- c(data_lines, sprintf("  vector[T_str] step_re_x_%d;", r))
          } else {
            if (has_ex) data_lines <- c(data_lines, sprintf("  vector[%d] ex_re_x_%d;", a3$N_ex, r))
            if (has_rg) data_lines <- c(data_lines, sprintf("  vector[%d] rg_re_x_%d;", a3$N_rg, r))
          }
        }
      }
    }
    data_lines <- c(
      data_lines,
      "  array[S_str] int<lower=1> first_step;",
      "  array[S_str] int<lower=1> n_steps;"
    )
    if (isTRUE(a3$use_w_str)) {
      data_lines <- c(data_lines, "  vector[S_str] stretch_weight;")
    }
    data_lines <- c(
      data_lines,
      "  array[T_str] int<lower=1, upper=K> step_lo;",
      "  array[T_str] int<lower=1, upper=K> step_hi;"
    )
    if (isTRUE(a3$has_exact_steps) && isTRUE(a3$has_range_steps)) {
      data_lines <- c(data_lines, "  array[T_str] int<lower=0, upper=1> step_is_exact;")
    }
    data_lines <- c(
      data_lines,
      "  array[T_str] int<lower=1> step_pstart;",
      "  array[T_str] int<lower=0> step_plen;"
    )
    if (has_mixed) {
      data_lines <- c(data_lines, "  array[T_str] int<lower=0, upper=1> step_is_mix;")
      if (has_start_cov) {
        data_lines <- c(data_lines, "  array[S_str] int<lower=0> stretch_mix_id;")
      }
    }
    if (has_abs_carry) {
      data_lines <- c(
        data_lines,
        "  int<lower=1> N_abs_carry;",
        "  array[N_abs_carry] int<lower=1, upper=K> abs_carry_state;",
        "  array[T_str] int<lower=1> step_abs_start;",
        "  array[T_str] int<lower=0> step_abs_len;"
      )
    }
    if (has_ex) {
      data_lines <- c(
        data_lines,
        "  int<lower=1> N_ex;",
        "  array[N_ex] int<lower=1, upper=T_str> ex_u;",
        "  array[N_ex] int<lower=1, upper=K> ex_j;",
        "  array[N_ex] int<lower=1, upper=G_gap> ex_gap_row;"
      )
      if (n_npo > 0L) {
        data_lines <- c(data_lines, "  array[N_ex] int<lower=1, upper=U_npo> ex_npo;")
      }
      data_lines <- c(
        data_lines,
        "  array[N_ex] int<lower=1, upper=N_ex> ex_ord;",
        "  array[K] int<lower=0> ex_nk;",
        "  array[K] int<lower=1> ex_sk;"
      )
    }
    if (has_rg) {
      data_lines <- c(
        data_lines,
        "  int<lower=1> N_rg;",
        "  array[N_rg] int<lower=1, upper=T_str> rg_u;",
        "  array[N_rg] int<lower=1, upper=K> rg_j;",
        "  array[N_rg] int<lower=1, upper=G_gap> rg_gap_row;"
      )
      if (n_npo > 0L) {
        data_lines <- c(data_lines, "  array[N_rg] int<lower=1, upper=U_npo> rg_npo;")
      }
    }
  }
  if (has_start_model) {
    data_lines <- c(data_lines, "  int<lower=2> S_start;")
    if (!has_start_cov) {
      if (has_start_rec_lik) {
        data_lines <- c(data_lines, "  vector[S_start] start_counts;")
      }
    } else {
      if (P_u_start > 0L) {
        data_lines <- c(
          data_lines,
          "  int<lower=1> P_u_start;",
          "  row_vector[P_u_start] x_center_start;"
        )
      }
      if (has_start_rec_lik) {
        data_lines <- c(data_lines, "  int<lower=1> N_rec;")
        if (P_u_start > 0L) {
          data_lines <- c(data_lines, "  matrix[N_rec, P_u_start] X_start_rec_uc;")
        }
        for (ss in seq_len(n_smooth_start)) {
          q_ss <- length(smooth_blocks_start[[ss]]$cols)
          data_lines <- c(data_lines, sprintf("  matrix[N_rec, %d] Z_s_start%d_rec;", q_ss, ss))
        }
        data_lines <- c(
          data_lines,
          "  array[S_start] int<lower=0> n_ks;",
          "  array[N_rec] int<lower=1, upper=N_rec> ord_idx_s;",
          "  array[S_start] int<lower=1> start_ks;"
        )
      }
      if (has_start_mix_cov) {
        data_lines <- c(data_lines, "  int<lower=1> N_mix;")
        if (P_u_start > 0L) {
          data_lines <- c(data_lines, "  matrix[N_mix, P_u_start] X_start_mix_uc;")
        }
        for (ss in seq_len(n_smooth_start)) {
          q_ss <- length(smooth_blocks_start[[ss]]$cols)
          data_lines <- c(data_lines, sprintf("  matrix[N_mix, %d] Z_s_start%d_mix;", q_ss, ss))
        }
      }
    }
  }

  tdata_lines <- c("  int M = K - 1;", "  int G = K - 2;")
  if (has_start_model) {
    tdata_lines <- c(tdata_lines, "  int Ms = S_start - 1;", "  int Gs = S_start - 2;")
  }

  # --- Parameters, Transformed Parameters, & Priors ---
  param_lines <- character(0)
  tparam_lines <- character(0)
  model_lines <- character(0)

  int_prior <- get_parsed_prior("intercept", "(Intercept)")
  use_dirichlet <- identical(int_prior$dist, "dirichlet")
  if (use_dirichlet) {
    param_lines <- c(param_lines, "  simplex[K] pi_base;")
    if (K == 2L) {
      tparam_lines <- c(
        tparam_lines,
        "  real alpha_c = log(pi_base[2]) - log(pi_base[1]);"
      )
    } else {
      tparam_lines <- c(
        tparam_lines,
        "  vector[K] cum_low = cumulative_sum(pi_base);",
        "  vector[M] S_surv;",
        "  for (m in 1:M) {",
        "    S_surv[m] = sum(pi_base[(m + 1):K]);",
        "  }",
        "  real alpha_c = log(S_surv[kmid]) - log(cum_low[kmid]);",
        "  vector[G] delta;",
        "  for (g in 1:G) {",
        "    delta[g] = log(log1p(pi_base[g + 1] / S_surv[g + 1]) + log1p(pi_base[g + 1] / cum_low[g]));",
        "  }"
      )
    }
    conc_str <- formatC(int_prior$args[1L], digits = 12L, format = "g")
    model_lines <- c(
      model_lines,
      sprintf("  pi_base ~ dirichlet(rep_vector(%s, K));", conc_str)
    )
  } else {
    param_lines <- c(param_lines, "  real alpha_c;")
    if (G >= 1L) {
      param_lines <- c(param_lines, "  vector[G] delta;")
      model_lines <- c(model_lines, "  delta ~ normal(0, 2.5);")
    }
    stmt <- bmostr_prior_to_stan_stmt("alpha_c", int_prior)
    if (!is.null(stmt)) model_lines <- c(model_lines, paste0("  ", stmt))
  }

  if (P_u > 0L) {
    param_lines <- c(param_lines, "  vector[P_u] beta_u;")
    tparam_lines <- c(
      tparam_lines,
      "  real alpha_mid = alpha_c - dot_product(x_center, beta_u);"
    )
    yprev_set <- part$yprev_cols
    loc_names <- design$loc_names
    for (p_i in seq_len(P_u)) {
      orig_col <- unpen_cols[p_i]
      cls_i <- if (orig_col %in% yprev_set) "b_yprev" else "b"
      pr_i <- get_parsed_prior(cls_i, loc_names[orig_col])
      stmt <- bmostr_prior_to_stan_stmt(sprintf("beta_u[%d]", p_i), pr_i)
      if (!is.null(stmt)) model_lines <- c(model_lines, paste0("  ", stmt))
    }
  } else {
    tparam_lines <- c(tparam_lines, "  real alpha_mid = alpha_c;")
  }

  for (s in seq_len(n_smooth)) {
    sb <- smooth_blocks[[s]]
    q_s <- length(sb$cols)
    param_lines <- c(
      param_lines,
      sprintf("  vector[%d] z_s%d;", q_s, s),
      sprintf("  real<lower=0> tau_s%d;", s)
    )
    tparam_lines <- c(
      tparam_lines,
      sprintf("  vector[%d] w_s%d = tau_s%d * z_s%d;", q_s, s, s, s)
    )
    pr_s <- get_parsed_prior("sds", sb$term_label)
    model_lines <- c(
      model_lines,
      sprintf("  z_s%d ~ std_normal();", s),
      paste0("  ", bmostr_prior_to_stan_stmt(sprintf("tau_s%d", s), pr_s))
    )
  }

  for (t_idx in seq_len(n_npo)) {
    nc <- npo_chol[[t_idx]]
    param_lines <- c(
      param_lines,
      sprintf("  matrix[%d, %d] Z_npo_%d;", nc$q_t, nc$k_s, t_idx),
      sprintf("  real<lower=0> tau_npo_%d;", t_idx)
    )
    if (isTRUE(nc$is_2d)) {
      tparam_lines <- c(
        tparam_lines,
        sprintf(
          "  matrix[%d, %d] W_npo_%d = tau_npo_%d * (L_time_%d * Z_npo_%d * L_state_%d');",
          nc$q_t, nc$k_s, t_idx, t_idx, t_idx, t_idx, t_idx
        )
      )
    } else {
      tparam_lines <- c(
        tparam_lines,
        sprintf(
          "  matrix[%d, %d] W_npo_%d = tau_npo_%d * (Z_npo_%d * L_state_%d');",
          nc$q_t, nc$k_s, t_idx, t_idx, t_idx, t_idx
        )
      )
    }
    pr_t <- get_parsed_prior("sd_non_po", nc$term_label)
    model_lines <- c(
      model_lines,
      sprintf("  to_vector(Z_npo_%d) ~ std_normal();", t_idx),
      paste0("  ", bmostr_prior_to_stan_stmt(sprintf("tau_npo_%d", t_idx), pr_t))
    )
  }

  for (r in seq_len(n_re)) {
    tm <- re_spec$terms[[r]]
    param_lines <- c(
      param_lines,
      sprintf("  vector[%d] z_re_%d;", tm$J, r),
      sprintf("  real<lower=0> sd_re_%d;", r)
    )
    tparam_lines <- c(
      tparam_lines,
      sprintf("  vector[%d] r_re_%d = sd_re_%d * z_re_%d;", tm$J, r, r, r)
    )
    pr_r <- get_parsed_prior("sd", tm$label)
    model_lines <- c(
      model_lines,
      sprintf("  z_re_%d ~ std_normal();", r),
      paste0("  ", bmostr_prior_to_stan_stmt(sprintf("sd_re_%d", r), pr_r))
    )
  }

  # Starting-state parameters & priors
  if (has_start_model) {
    int_st_prior <- get_parsed_prior("intercept_start", "(Intercept)")
    use_dirichlet_start <- identical(int_st_prior$dist, "dirichlet")
    if (use_dirichlet_start) {
      param_lines <- c(param_lines, "  simplex[S_start] pi_start;")
      conc_s_str <- formatC(int_st_prior$args[1L], digits = 12L, format = "g")
      model_lines <- c(
        model_lines,
        sprintf("  pi_start ~ dirichlet(rep_vector(%s, S_start));", conc_s_str)
      )
      if (has_start_cov) {
        if (S_start == 2L) {
          tparam_lines <- c(
            tparam_lines,
            "  vector[1] alpha_start_c;",
            "  alpha_start_c[1] = log(pi_start[2]) - log(pi_start[1]);"
          )
        } else {
          tparam_lines <- c(
            tparam_lines,
            "  vector[S_start] cum_s = cumulative_sum(pi_start);",
            "  vector[Ms] S_surv_s;",
            "  for (m in 1:Ms) S_surv_s[m] = sum(pi_start[(m + 1):S_start]);",
            "  vector[Ms] alpha_start_c;",
            "  for (m in 1:Ms) alpha_start_c[m] = log(S_surv_s[m]) - log(cum_s[m]);",
            "  vector[Gs] gap_start;",
            "  for (g in 1:Gs) gap_start[g] = log1p(pi_start[g + 1] / S_surv_s[g + 1]) + log1p(pi_start[g + 1] / cum_s[g]);"
          )
        }
      }
    } else {
      kmid_s <- max(1L, as.integer(ceiling(Ms / 2)))
      param_lines <- c(param_lines, "  real alpha_start_mid_c;")
      stmt <- bmostr_prior_to_stan_stmt("alpha_start_mid_c", int_st_prior)
      if (!is.null(stmt)) model_lines <- c(model_lines, paste0("  ", stmt))
      if (Gs >= 1L) {
        param_lines <- c(param_lines, "  vector[Gs] delta_start;")
        model_lines <- c(model_lines, "  delta_start ~ normal(0, 2.5);")
        tparam_lines <- c(
          tparam_lines,
          "  vector[Gs] gap_start = exp(delta_start);",
          "  vector[Ms] alpha_start_c;",
          sprintf("  alpha_start_c[%d] = alpha_start_mid_c;", kmid_s)
        )
        if (kmid_s > 1L) {
          tparam_lines <- c(
            tparam_lines,
            sprintf("  for (step in 1:%d) { int m = %d - step; alpha_start_c[m] = alpha_start_c[m + 1] + gap_start[m]; }", kmid_s - 1L, kmid_s)
          )
        }
        if (kmid_s < Ms) {
          tparam_lines <- c(
            tparam_lines,
            sprintf("  for (m in %d:Ms) alpha_start_c[m] = alpha_start_c[m - 1] - gap_start[m - 1];", kmid_s + 1L)
          )
        }
        tparam_lines <- c(
          tparam_lines,
          "  vector[S_start] pi_start;",
          "  pi_start[1] = inv_logit(-alpha_start_c[1]);",
          "  for (k in 2:(S_start - 1)) pi_start[k] = inv_logit(alpha_start_c[k - 1]) * inv_logit(-alpha_start_c[k]) * (-expm1(-gap_start[k - 1]));",
          "  pi_start[S_start] = inv_logit(alpha_start_c[Ms]);"
        )
      } else {
        tparam_lines <- c(
          tparam_lines,
          "  vector[1] alpha_start_c;",
          "  alpha_start_c[1] = alpha_start_mid_c;",
          "  vector[2] pi_start;",
          "  pi_start[1] = inv_logit(-alpha_start_mid_c);",
          "  pi_start[2] = inv_logit(alpha_start_mid_c);"
        )
      }
    }

    if (has_start_cov) {
      if (P_u_start > 0L) {
        param_lines <- c(param_lines, "  vector[P_u_start] beta_start_u;")
        tparam_lines <- c(
          tparam_lines,
          "  vector[Ms] alpha_start = alpha_start_c - dot_product(x_center_start, beta_start_u);"
        )
        loc_names_s <- start_prep$start_design$loc_names
        for (p_i in seq_len(P_u_start)) {
          orig_col <- start_part$unpen_cols[p_i]
          pr_i <- get_parsed_prior("b_start", loc_names_s[orig_col])
          stmt <- bmostr_prior_to_stan_stmt(sprintf("beta_start_u[%d]", p_i), pr_i)
          if (!is.null(stmt)) model_lines <- c(model_lines, paste0("  ", stmt))
        }
      } else {
        tparam_lines <- c(tparam_lines, "  vector[Ms] alpha_start = alpha_start_c;")
      }
      for (ss in seq_len(n_smooth_start)) {
        sb <- smooth_blocks_start[[ss]]
        q_ss <- length(sb$cols)
        param_lines <- c(
          param_lines,
          sprintf("  vector[%d] z_s_start%d;", q_ss, ss),
          sprintf("  real<lower=0> tau_s_start%d;", ss)
        )
        tparam_lines <- c(
          tparam_lines,
          sprintf("  vector[%d] w_s_start%d = tau_s_start%d * z_s_start%d;", q_ss, ss, ss, ss)
        )
        pr_ss <- get_parsed_prior("sds_start", sb$term_label)
        model_lines <- c(
          model_lines,
          sprintf("  z_s_start%d ~ std_normal();", ss),
          paste0("  ", bmostr_prior_to_stan_stmt(sprintf("tau_s_start%d", ss), pr_ss))
        )
      }
    }
  }

  # --- Likelihood blocks (omitted when `sample_prior == "only"`) ---
  if (has_lik) {
    # 1. Recorded starting-state likelihood
    if (has_start_rec_lik) {
      if (!has_start_cov) {
        model_lines <- c(
          model_lines,
          "  target += dot_product(start_counts, log(pi_start));"
        )
      } else {
        eta_sr_terms <- character(0)
        if (P_u_start > 0L) eta_sr_terms <- c(eta_sr_terms, "X_start_rec_uc * beta_start_u")
        for (ss in seq_len(n_smooth_start)) {
          eta_sr_terms <- c(eta_sr_terms, sprintf("Z_s_start%d_rec * w_s_start%d", ss, ss))
        }
        eta_sr_expr <- if (length(eta_sr_terms) > 0L) {
          paste(eta_sr_terms, collapse = " + ")
        } else {
          "rep_vector(0.0, N_rec)"
        }
        model_lines <- c(
          model_lines,
          "  {",
          paste0("    vector[N_rec] eta_sr = ", eta_sr_expr, ";")
        )
        if (S_start == 2L) {
          model_lines <- c(
            model_lines,
            "    if (n_ks[1] > 0) {",
            "      array[n_ks[1]] int idx = ord_idx_s[start_ks[1]:(start_ks[1] + n_ks[1] - 1)];",
            "      target += sum(log_inv_logit(-(eta_sr[idx] + alpha_start_c[1])));",
            "    }",
            "    if (n_ks[2] > 0) {",
            "      array[n_ks[2]] int idx = ord_idx_s[start_ks[2]:(start_ks[2] + n_ks[2] - 1)];",
            "      target += sum(log_inv_logit(eta_sr[idx] + alpha_start_c[1]));",
            "    }"
          )
        } else {
          model_lines <- c(
            model_lines,
            "    vector[Gs] l1m_s = log1m_exp(-gap_start);",
            "    if (n_ks[1] > 0) {",
            "      array[n_ks[1]] int idx = ord_idx_s[start_ks[1]:(start_ks[1] + n_ks[1] - 1)];",
            "      target += sum(log_inv_logit(-(eta_sr[idx] + alpha_start_c[1])));",
            "    }",
            "    for (k in 2:(S_start - 1)) {",
            "      if (n_ks[k] > 0) {",
            "        array[n_ks[k]] int idx = ord_idx_s[start_ks[k]:(start_ks[k] + n_ks[k] - 1)];",
            "        vector[n_ks[k]] em = eta_sr[idx];",
            "        target += sum(log_inv_logit(em + alpha_start_c[k - 1]) + log_inv_logit(-(em + alpha_start_c[k])) + l1m_s[k - 1]);",
            "      }",
            "    }",
            "    if (n_ks[S_start] > 0) {",
            "      array[n_ks[S_start]] int idx = ord_idx_s[start_ks[S_start]:(start_ks[S_start] + n_ks[S_start] - 1)];",
            "      target += sum(log_inv_logit(eta_sr[idx] + alpha_start_c[Ms]));",
            "    }"
          )
        }
        model_lines <- c(model_lines, "  }")
      }
    }

    # 2. Shared transition threshold offsets (`off`, `gap`, `l1m`, `e1m`)
    if (K >= 3L && n_npo == 0L) {
      model_lines <- c(
        model_lines,
        "  vector[G] gap = exp(delta);",
        if (N_obs_use > 0L) "  vector[G] l1m = log1m_exp(-gap);",
        if (has_str) "  vector[G] e1m = -expm1(-gap);",
        "  vector[M] off;",
        "  off[kmid] = 0.0;"
      )
      if (kmid > 1L) {
        model_lines <- c(
          model_lines,
          "  for (step in 1:(kmid - 1)) {",
          "    int m = kmid - step;",
          "    off[m] = off[m + 1] + gap[m];",
          "  }"
        )
      }
      if (kmid < M) {
        model_lines <- c(
          model_lines,
          "  for (m in (kmid + 1):M) {",
          "    off[m] = off[m - 1] - gap[m - 1];",
          "  }"
        )
      }
    } else if (K >= 3L && n_npo > 0L) {
      model_lines <- c(
        model_lines,
        "  matrix[U_npo, G] u_npo = rep_matrix(delta', U_npo);"
      )
      for (t_idx in seq_len(n_npo)) {
        nc <- npo_chol[[t_idx]]
        c1 <- nc$z_start + 1L
        c2 <- nc$z_start + nc$q_t
        model_lines <- c(
          model_lines,
          sprintf(
            "  u_npo += Z_npo_u[, %d:%d] * (W_npo_%d * B_npo_%d');",
            c1, c2, t_idx, t_idx
          )
        )
      }
      model_lines <- c(
        model_lines,
        "  matrix[U_npo, G] gap;",
        if (N_obs_use > 0L) "  matrix[U_npo, G] l1m;",
        if (has_str) "  matrix[U_npo, G] e1m;",
        "  for (g in 1:G) {",
        "    gap[, g] = exp(u_npo[, g]);",
        if (N_obs_use > 0L) "    l1m[, g] = log1m_exp(-gap[, g]);",
        if (has_str) "    e1m[, g] = -expm1(-gap[, g]);",
        "  }",
        "  matrix[U_npo, M] off;",
        "  off[, kmid] = rep_vector(0.0, U_npo);"
      )
      if (kmid > 1L) {
        model_lines <- c(
          model_lines,
          "  for (step in 1:(kmid - 1)) {",
          "    int m = kmid - step;",
          "    off[, m] = off[, m + 1] + gap[, m];",
          "  }"
        )
      }
      if (kmid < M) {
        model_lines <- c(
          model_lines,
          "  for (m in (kmid + 1):M) {",
          "    off[, m] = off[, m - 1] - gap[, m - 1];",
          "  }"
        )
      }
    }

    # 3. Block 1: Observed-to-observed transitions
    if (N_obs_use > 0L) {
      eta_obs_terms <- if (P_u > 0L) {
        c("alpha_c + X_obs_uc * beta_u")
      } else {
        c("rep_vector(alpha_c, N_obs)")
      }
      for (s in seq_len(n_smooth)) {
        eta_obs_terms <- c(eta_obs_terms, sprintf("Z_s%d_obs * w_s%d", s, s))
      }
      for (r in seq_len(n_re)) {
        tm <- re_spec$terms[[r]]
        if (isTRUE(tm$is_intercept)) {
          eta_obs_terms <- c(eta_obs_terms, sprintf("r_re_%d[re_id_%d_obs]", r, r))
        } else {
          eta_obs_terms <- c(eta_obs_terms, sprintf("(r_re_%d[re_id_%d_obs] .* re_x_%d_obs)", r, r, r))
        }
      }
      add_ll_obs <- function(expr) {
        if (use_w_obs) {
          sprintf("target += dot_product(w_obs[idx], %s);", expr)
        } else {
          sprintf("target += sum(%s);", expr)
        }
      }
      model_lines <- c(
        model_lines,
        "  {",
        paste0("    vector[N_obs] eta_obs = ", paste(eta_obs_terms, collapse = " + "), ";")
      )
      if (K == 2L) {
        model_lines <- c(
          model_lines,
          "    if (n_k[1] > 0) {",
          "      array[n_k[1]] int idx = ord_idx[start_k[1]:(start_k[1] + n_k[1] - 1)];",
          paste0("      ", add_ll_obs("log_inv_logit(-eta_obs[idx])")),
          "    }",
          "    if (n_k[2] > 0) {",
          "      array[n_k[2]] int idx = ord_idx[start_k[2]:(start_k[2] + n_k[2] - 1)];",
          paste0("      ", add_ll_obs("log_inv_logit(eta_obs[idx])")),
          "    }"
        )
      } else if (n_npo == 0L) {
        model_lines <- c(
          model_lines,
          "    if (n_k[1] > 0) {",
          "      array[n_k[1]] int idx = ord_idx[start_k[1]:(start_k[1] + n_k[1] - 1)];",
          paste0("      ", add_ll_obs("log_inv_logit(-(eta_obs[idx] + off[1]))")),
          "    }",
          "    for (k in 2:(K - 1)) {",
          "      if (n_k[k] > 0) {",
          "        array[n_k[k]] int idx = ord_idx[start_k[k]:(start_k[k] + n_k[k] - 1)];",
          "        vector[n_k[k]] em = eta_obs[idx];",
          paste0("        ", add_ll_obs("log_inv_logit(em + off[k - 1]) + log_inv_logit(-(em + off[k])) + l1m[k - 1]")),
          "      }",
          "    }",
          "    if (n_k[K] > 0) {",
          "      array[n_k[K]] int idx = ord_idx[start_k[K]:(start_k[K] + n_k[K] - 1)];",
          paste0("      ", add_ll_obs("log_inv_logit(eta_obs[idx] + off[M])")),
          "    }"
        )
      } else {
        model_lines <- c(
          model_lines,
          "    if (n_k[1] > 0) {",
          "      array[n_k[1]] int idx = ord_idx[start_k[1]:(start_k[1] + n_k[1] - 1)];",
          paste0("      ", add_ll_obs("log_inv_logit(-(eta_obs[idx] + off[npo_id_obs[idx], 1]))")),
          "    }",
          "    for (k in 2:(K - 1)) {",
          "      if (n_k[k] > 0) {",
          "        array[n_k[k]] int idx = ord_idx[start_k[k]:(start_k[k] + n_k[k] - 1)];",
          "        array[n_k[k]] int nid = npo_id_obs[idx];",
          "        vector[n_k[k]] em = eta_obs[idx];",
          paste0("        ", add_ll_obs("log_inv_logit(em + off[nid, k - 1]) + log_inv_logit(-(em + off[nid, k])) + l1m[nid, k - 1]")),
          "      }",
          "    }",
          "    if (n_k[K] > 0) {",
          "      array[n_k[K]] int idx = ord_idx[start_k[K]:(start_k[K] + n_k[K] - 1)];",
          paste0("      ", add_ll_obs("log_inv_logit(eta_obs[idx] + off[npo_id_obs[idx], M])")),
          "    }"
        )
      }
      model_lines <- c(model_lines, "  }")
    }

    # 4. Mixed-start weights `w_start_mix` for covariate `start_formula`
    if (has_start_mix_cov) {
      eta_sm_terms <- character(0)
      if (P_u_start > 0L) eta_sm_terms <- c(eta_sm_terms, "X_start_mix_uc * beta_start_u")
      for (ss in seq_len(n_smooth_start)) {
        eta_sm_terms <- c(eta_sm_terms, sprintf("Z_s_start%d_mix * w_s_start%d", ss, ss))
      }
      eta_sm_expr <- if (length(eta_sm_terms) > 0L) {
        paste(eta_sm_terms, collapse = " + ")
      } else {
        "rep_vector(0.0, N_mix)"
      }
      model_lines <- c(
        model_lines,
        "  matrix[N_mix, S_start] w_start_mix;",
        "  {",
        paste0("    vector[N_mix] eta_sm = ", eta_sm_expr, ";")
      )
      if (S_start == 2L) {
        model_lines <- c(
          model_lines,
          "    w_start_mix[, 1] = inv_logit(-(eta_sm + alpha_start_c[1]));",
          "    w_start_mix[, 2] = inv_logit(eta_sm + alpha_start_c[1]);"
        )
      } else {
        model_lines <- c(
          model_lines,
          "    vector[Gs] e1m_s = -expm1(-gap_start);",
          "    vector[N_mix] cs_prev;",
          "    for (m in 1:Ms) {",
          "      vector[N_mix] zs = eta_sm + alpha_start_c[m];",
          "      vector[N_mix] cs_m = inv_logit(zs);",
          "      vector[N_mix] qs_m = inv_logit(-zs);",
          "      if (m == 1) w_start_mix[, 1] = qs_m;",
          "      else w_start_mix[, m] = (cs_prev .* qs_m) * e1m_s[m - 1];",
          "      if (m == Ms) w_start_mix[, S_start] = cs_m;",
          "      cs_prev = cs_m;",
          "    }"
        )
      }
      model_lines <- c(model_lines, "  }")
    }

    # 5. Block 2: Mega-vectorized A3 forward recursion on stretches
    if (has_str) {
      model_lines <- c(model_lines, "  {")
      eta_gap_terms <- if (P_u > 0L) {
        c("alpha_c + X_gap_uc * beta_u")
      } else {
        c("rep_vector(alpha_c, G_gap)")
      }
      for (s in seq_len(n_smooth)) {
        eta_gap_terms <- c(eta_gap_terms, sprintf("Z_s%d_gap * w_s%d", s, s))
      }
      model_lines <- c(
        model_lines,
        paste0("    vector[G_gap] eta_gap = ", paste(eta_gap_terms, collapse = " + "), ";")
      )

      has_eta_prev <- isTRUE(a3$additive) && (P_u > 0L || any(smooth_has_prev))
      if (has_eta_prev) {
        ep_terms <- character(0)
        if (P_u > 0L) ep_terms <- c(ep_terms, "X_prev_u * beta_u")
        for (s in seq_len(n_smooth)) {
          if (isTRUE(smooth_has_prev[s])) {
            ep_terms <- c(ep_terms, sprintf("Z_s%d_prev * w_s%d", s, s))
          }
        }
        model_lines <- c(
          model_lines,
          paste0("    vector[K] eta_prev = ", paste(ep_terms, collapse = " + "), ";")
        )
      }

      # Precompute step-level RE sum (only T_str ops instead of N_ex + N_rg!)
      re_step_terms <- character(0)
      pair_re_idx <- integer(0)
      if (n_re > 0L) {
        for (r in seq_len(n_re)) {
          rt <- a3$re_terms_str[[r]]
          if (isTRUE(rt$is_intercept)) {
            re_step_terms <- c(re_step_terms, sprintf("r_re_%d[step_re_id_%d]", r, r))
          } else if (!isTRUE(rt$pair_dependent)) {
            re_step_terms <- c(re_step_terms, sprintf("(r_re_%d[step_re_id_%d] .* step_re_x_%d)", r, r, r))
          } else {
            pair_re_idx <- c(pair_re_idx, r)
          }
        }
      }
      has_re_step <- length(re_step_terms) > 0L
      if (has_re_step) {
        model_lines <- c(
          model_lines,
          paste0("    vector[T_str] re_step = ", paste(re_step_terms, collapse = " + "), ";")
        )
      }

      # Precompute exact-step probabilities `p_ex` in one vectorized pass
      if (has_ex) {
        ex_terms <- c("eta_gap[ex_gap_row]")
        if (has_eta_prev) ex_terms <- c(ex_terms, "eta_prev[ex_j]")
        if (has_re_step) ex_terms <- c(ex_terms, "re_step[ex_u]")
        for (r in pair_re_idx) {
          ex_terms <- c(ex_terms, sprintf("(r_re_%d[step_re_id_%d[ex_u]] .* ex_re_x_%d)", r, r, r))
        }
        model_lines <- c(
          model_lines,
          "    vector[N_ex] p_ex;",
          paste0("    vector[N_ex] eta_ex = ", paste(ex_terms, collapse = " + "), ";")
        )
        if (K == 2L) {
          model_lines <- c(
            model_lines,
            "    if (ex_nk[1] > 0) {",
            "      array[ex_nk[1]] int idx = ex_ord[ex_sk[1]:(ex_sk[1] + ex_nk[1] - 1)];",
            "      p_ex[idx] = inv_logit(-eta_ex[idx]);",
            "    }",
            "    if (ex_nk[2] > 0) {",
            "      array[ex_nk[2]] int idx = ex_ord[ex_sk[2]:(ex_sk[2] + ex_nk[2] - 1)];",
            "      p_ex[idx] = inv_logit(eta_ex[idx]);",
            "    }"
          )
        } else if (n_npo == 0L) {
          model_lines <- c(
            model_lines,
            "    if (ex_nk[1] > 0) {",
            "      array[ex_nk[1]] int idx = ex_ord[ex_sk[1]:(ex_sk[1] + ex_nk[1] - 1)];",
            "      p_ex[idx] = inv_logit(-(eta_ex[idx] + off[1]));",
            "    }",
            "    for (k in 2:(K - 1)) {",
            "      if (ex_nk[k] > 0) {",
            "        array[ex_nk[k]] int idx = ex_ord[ex_sk[k]:(ex_sk[k] + ex_nk[k] - 1)];",
            "        vector[ex_nk[k]] em = eta_ex[idx];",
            "        p_ex[idx] = (inv_logit(em + off[k - 1]) .* inv_logit(-(em + off[k]))) * e1m[k - 1];",
            "      }",
            "    }",
            "    if (ex_nk[K] > 0) {",
            "      array[ex_nk[K]] int idx = ex_ord[ex_sk[K]:(ex_sk[K] + ex_nk[K] - 1)];",
            "      p_ex[idx] = inv_logit(eta_ex[idx] + off[M]);",
            "    }"
          )
        } else {
          model_lines <- c(
            model_lines,
            "    if (ex_nk[1] > 0) {",
            "      array[ex_nk[1]] int idx = ex_ord[ex_sk[1]:(ex_sk[1] + ex_nk[1] - 1)];",
            "      p_ex[idx] = inv_logit(-(eta_ex[idx] + off[ex_npo[idx], 1]));",
            "    }",
            "    for (k in 2:(K - 1)) {",
            "      if (ex_nk[k] > 0) {",
            "        array[ex_nk[k]] int idx = ex_ord[ex_sk[k]:(ex_sk[k] + ex_nk[k] - 1)];",
            "        array[ex_nk[k]] int nid = ex_npo[idx];",
            "        vector[ex_nk[k]] em = eta_ex[idx];",
            "        p_ex[idx] = inv_logit(em + off[nid, k - 1]) .* inv_logit(-(em + off[nid, k])) .* e1m[nid, k - 1];",
            "      }",
            "    }",
            "    if (ex_nk[K] > 0) {",
            "      array[ex_nk[K]] int idx = ex_ord[ex_sk[K]:(ex_sk[K] + ex_nk[K] - 1)];",
            "      p_ex[idx] = inv_logit(eta_ex[idx] + off[ex_npo[idx], M]);",
            "    }"
          )
        }
      }

      # Precompute range-step probabilities `P_rg` in ONLY M vectorized inv_logit() calls
      if (has_rg) {
        rg_terms <- c("eta_gap[rg_gap_row]")
        if (has_eta_prev) rg_terms <- c(rg_terms, "eta_prev[rg_j]")
        if (has_re_step) rg_terms <- c(rg_terms, "re_step[rg_u]")
        for (r in pair_re_idx) {
          rg_terms <- c(rg_terms, sprintf("(r_re_%d[step_re_id_%d[rg_u]] .* rg_re_x_%d)", r, r, r))
        }
        model_lines <- c(
          model_lines,
          "    matrix[N_rg, K] P_rg;",
          paste0("    vector[N_rg] eta_rg = ", paste(rg_terms, collapse = " + "), ";")
        )
        if (K == 2L) {
          model_lines <- c(
            model_lines,
            "    P_rg[, 1] = inv_logit(-eta_rg);",
            "    P_rg[, 2] = inv_logit(eta_rg);"
          )
        } else if (n_npo == 0L) {
          model_lines <- c(
            model_lines,
            "    vector[N_rg] c_prev;",
            "    for (m in 1:M) {",
            "      vector[N_rg] z = eta_rg + off[m];",
            "      vector[N_rg] c_m = inv_logit(z);",
            "      vector[N_rg] q_m = inv_logit(-z);",
            "      if (m == 1) P_rg[, 1] = q_m;",
            "      else P_rg[, m] = (c_prev .* q_m) * e1m[m - 1];",
            "      if (m == M) P_rg[, K] = c_m;",
            "      c_prev = c_m;",
            "    }"
          )
        } else {
          model_lines <- c(
            model_lines,
            "    vector[N_rg] c_prev;",
            "    for (m in 1:M) {",
            "      vector[N_rg] z = eta_rg + off[rg_npo, m];",
            "      vector[N_rg] c_m = inv_logit(z);",
            "      vector[N_rg] q_m = inv_logit(-z);",
            "      if (m == 1) P_rg[, 1] = q_m;",
            "      else P_rg[, m] = (c_prev .* q_m) .* e1m[rg_npo, m - 1];",
            "      if (m == M) P_rg[, K] = c_m;",
            "      c_prev = c_m;",
            "    }"
          )
        }
      }

      # Pure probability-space forward recursion (ZERO exp() or inv_logit()!)
      mix_ex_expr <- if (!has_mixed) {
        ""
      } else if (!has_start_model) {
        "p_ex[ps]"
      } else if (!has_start_cov) {
        "dot_product(pi_start, p_ex[ps:pe])"
      } else {
        "dot_product(w_start_mix[stretch_mix_id[s]], p_ex[ps:pe])"
      }
      mix_rg_expr <- if (!has_mixed) {
        ""
      } else if (!has_start_model) {
        "P_rg[ps, lo_u:hi_u]"
      } else if (!has_start_cov) {
        "pi_start' * P_rg[ps:pe, lo_u:hi_u]"
      } else {
        "w_start_mix[stretch_mix_id[s]] * P_rg[ps:pe, lo_u:hi_u]"
      }

      build_exact_body <- function(indent) {
        lines <- c(
          paste0(indent, if (has_abs_carry) "real c_sc = (step_abs_len[u] > 0) ? a_cur[lo_u] : 0.0;" else "real c_sc = 0.0;"),
          if (has_ex) paste0(indent, "if (pl > 0) {"),
          if (has_ex && has_mixed) paste0(indent, "  if (step_is_mix[u] == 1) {"),
          if (has_ex && has_mixed) paste0(indent, "    c_sc += ", mix_ex_expr, ";"),
          if (has_ex && has_mixed) paste0(indent, "  } else if (t == 1) {"),
          if (has_ex && !has_mixed) paste0(indent, "  if (t == 1) {"),
          if (has_ex) paste0(indent, "    c_sc += p_ex[ps];"),
          if (has_ex) paste0(indent, "  } else if (pl == 1) {"),
          if (has_ex) paste0(indent, "    c_sc += a_cur[ex_j[ps]] * p_ex[ps];"),
          if (has_ex) paste0(indent, "  } else {"),
          if (has_ex) paste0(indent, "    c_sc += dot_product(a_cur[ex_j[ps:pe]], p_ex[ps:pe]);"),
          if (has_ex) paste0(indent, "  }"),
          if (has_ex) paste0(indent, "}"),
          paste0(indent, "lp_s += log(c_sc);"),
          paste0(indent, "if (t < ns) {"),
          paste0(indent, "  a_cur = rep_row_vector(0.0, K);"),
          paste0(indent, "  a_cur[lo_u] = 1.0;"),
          paste0(indent, "}")
        )
        lines
      }

      build_range_body <- function(indent) {
        lines <- c(
          paste0(indent, "int w_u = hi_u - lo_u + 1;"),
          paste0(indent, "row_vector[w_u] a_sub;"),
          if (has_rg) paste0(indent, "if (pl > 0) {"),
          if (has_rg && has_mixed) paste0(indent, "  if (step_is_mix[u] == 1) {"),
          if (has_rg && has_mixed) paste0(indent, "    a_sub = ", mix_rg_expr, ";"),
          if (has_rg && has_mixed) paste0(indent, "  } else if (t == 1) {"),
          if (has_rg && !has_mixed) paste0(indent, "  if (t == 1) {"),
          if (has_rg) paste0(indent, "    a_sub = P_rg[ps, lo_u:hi_u];"),
          if (has_rg) paste0(indent, "  } else if (pl == 1) {"),
          if (has_rg) paste0(indent, "    a_sub = a_cur[rg_j[ps]] * P_rg[ps, lo_u:hi_u];"),
          if (has_rg) paste0(indent, "  } else {"),
          if (has_rg) paste0(indent, "    a_sub = a_cur[rg_j[ps:pe]] * P_rg[ps:pe, lo_u:hi_u];"),
          if (has_rg) paste0(indent, "  }"),
          if (has_rg) paste0(indent, "} else {"),
          if (has_rg) paste0(indent, "  a_sub = rep_row_vector(0.0, w_u);"),
          if (has_rg) paste0(indent, "}"),
          if (!has_rg) paste0(indent, "a_sub = rep_row_vector(0.0, w_u);"),
          if (has_abs_carry) paste0(indent, "if (step_abs_len[u] > 0) {"),
          if (has_abs_carry) paste0(indent, "  for (ai in step_abs_start[u]:(step_abs_start[u] + step_abs_len[u] - 1)) {"),
          if (has_abs_carry) paste0(indent, "    int ast = abs_carry_state[ai];"),
          if (has_abs_carry) paste0(indent, "    a_sub[ast - lo_u + 1] += a_cur[ast];"),
          if (has_abs_carry) paste0(indent, "  }"),
          if (has_abs_carry) paste0(indent, "}"),
          paste0(indent, "real c_sc = sum(a_sub);"),
          paste0(indent, "lp_s += log(c_sc);"),
          paste0(indent, "if (t < ns) {"),
          paste0(indent, "  a_cur = rep_row_vector(0.0, K);"),
          paste0(indent, "  a_cur[lo_u:hi_u] = a_sub / c_sc;"),
          paste0(indent, "}")
        )
        lines
      }

      model_lines <- c(
        model_lines,
        "    real lp_stretches = 0.0;",
        "    for (s in 1:S_str) {",
        "      int u0 = first_step[s];",
        "      int ns = n_steps[s];",
        "      real lp_s = 0.0;",
        "      row_vector[K] a_cur = rep_row_vector(0.0, K);",
        "      for (t in 1:ns) {",
        "        int u = u0 + t - 1;",
        "        int lo_u = step_lo[u];",
        "        int hi_u = step_hi[u];",
        "        int ps = step_pstart[u];",
        "        int pl = step_plen[u];",
        "        int pe = ps + pl - 1;"
      )
      if (isTRUE(a3$has_exact_steps) && isTRUE(a3$has_range_steps)) {
        model_lines <- c(
          model_lines,
          "        if (step_is_exact[u] == 1) {",
          build_exact_body("          "),
          "        } else {",
          build_range_body("          "),
          "        }"
        )
      } else if (isTRUE(a3$has_exact_steps)) {
        model_lines <- c(model_lines, build_exact_body("        "))
      } else {
        model_lines <- c(model_lines, build_range_body("        "))
      }
      model_lines <- c(
        model_lines,
        "      }",
        if (isTRUE(a3$use_w_str)) {
          "      lp_stretches += stretch_weight[s] * lp_s;"
        } else {
          "      lp_stretches += lp_s;"
        },
        "    }",
        "    target += lp_stretches;",
        "  }"
      )
    }
  }

  stan_code <- paste(
    c(
      "data {",
      data_lines,
      "}",
      "transformed data {",
      tdata_lines,
      "}",
      "parameters {",
      param_lines,
      "}",
      "transformed parameters {",
      tparam_lines,
      "}",
      "model {",
      model_lines,
      "}"
    ),
    collapse = "\n"
  )

  list(
    stan_code = stan_code,
    stan_data = stan_data,
    part = part,
    npo_chol = npo_chol,
    x_center = x_center,
    n_obs = as.integer(N_obs_raw),
    n_compressed = as.integer(N_obs_use),
    compressed = use_w_obs,
    has_start_model = has_start_model,
    has_start_cov = has_start_cov,
    start_part = start_part
  )
}

# Prepare design, layout, A3 plan, priors, and Stan code/data for a `bmostr`
# path-likelihood and/or `start_states` fit (separated from `stanli` sampling
# so CRAN-safe unit tests and `log_prob_grad()` exactness checks can inspect
# the compiled Stan specification directly).
bmostr_prepare_path_spec <- function(
  setup,
  ranges,
  path,
  non_po = NULL,
  p_var = "yprev",
  p2_var = NULL,
  prior = NULL,
  sample_prior = c("no", "only"),
  compress = TRUE,
  warn_small_j = TRUE
) {
  sample_prior <- match.arg(sample_prior)
  formula <- setup$formula
  data <- setup$data
  subset_rows <- setup$subset_rows
  eval_env <- setup$eval_env

  old_contrasts <- options(
    contrasts = c(unordered = "contr.treatment", ordered = "contr.treatment")
  )
  on.exit(options(old_contrasts), add = TRUE)

  re_parsed <- bmostr_parse_re(formula)
  fixed_formula <- re_parsed$fixed_formula

  subset_index <- mostm_subset_row_index(subset_rows, nrow(data))
  data_sub <- data[subset_index, , drop = FALSE]
  ranges_sub <- list(
    labels = ranges$labels,
    lo = ranges$lo[subset_index],
    hi = ranges$hi[subset_index],
    ocens = isTRUE(ranges$ocens)
  )

  layout <- markov_path_layout(
    data = data_sub,
    ranges = ranges_sub,
    absorb = match(as_state_labels(path$absorb), ranges$labels),
    id_var = path$id_var,
    time_var = path$time_var,
    p_var = path$p_var,
    weights = NULL,
    start = path$start_states
  )

  # Identify fully observed transitions (exact state & recorded previous state
  # & complete covariates / RE variables).
  all_rhs_vars <- unique(c(
    setdiff(mostr_data_vars(fixed_formula), all.vars(fixed_formula[[2L]])),
    if (!is.null(non_po)) mostr_data_vars(non_po) else character(0),
    re_parsed$group_vars,
    re_parsed$slope_vars
  ))
  rhs_complete_sub <- if (length(all_rhs_vars) > 0L) {
    stats::complete.cases(data_sub[, all_rhs_vars, drop = FALSE])
  } else {
    rep(TRUE, nrow(data_sub))
  }
  # Also check non-p_var predictors on stretch steps (p_var is allowed to be NA).
  non_p_vars <- setdiff(all_rhs_vars, p_var)
  if (layout$n_steps_total > 0L && length(non_p_vars) > 0L) {
    bad_str <- which(!stats::complete.cases(data_sub[layout$step_data_rows, non_p_vars, drop = FALSE]))
    if (length(bad_str) > 0L) {
      bad_row <- layout$step_data_rows[bad_str[1L]]
      mostr_abort(
        "A visit with an unobserved state needs every predictor of the model, ",
        "because the model predicts the transitions into and out of it. ",
        length(bad_str),
        " such row",
        if (length(bad_str) > 1L) "s have" else " has",
        " a missing predictor (first: `",
        path$id_var,
        "` = ",
        as.character(data_sub[[path$id_var]][bad_row]),
        "). Fill in the predictors, or remove the patient's rows from that ",
        "visit on."
      )
    }
  }

  obs_mask_sub <- layout$exact & !is.na(data_sub[[p_var]]) & rhs_complete_sub
  obs_rows_sub <- which(obs_mask_sub)
  all_active_rows_sub <- sort(unique(c(obs_rows_sub, layout$step_data_rows)))
  if (length(all_active_rows_sub) < 2L) {
    mostr_abort(
      "`engine = \"bmostr\"` requires at least two usable observations or ",
      "stretch steps after removing missing values."
    )
  }

  set_up <- markov_path_setup(setup, ranges, path)
  if (layout$n_steps_total > 0L) {
    mostm_check_setup_states(ranges, set_up, layout, path$p_var)
  }

  labels <- ranges$labels
  K <- length(labels)
  M <- K - 1L
  G <- K - 2L

  # Determine kmid from exact observed states across active rows (matching
  # `mostr_recode_y()`), falling back to central threshold if needed.
  exact_lo_active <- ranges_sub$lo[all_active_rows_sub]
  exact_hi_active <- ranges_sub$hi[all_active_rows_sub]
  exact_vals <- exact_lo_active[!is.na(exact_lo_active) & exact_lo_active == exact_hi_active]
  if (length(exact_vals) > 0L) {
    freq_ex <- tabulate(exact_vals, nbins = K)
    wm <- which(cumsum(freq_ex) >= 0.5 * length(exact_vals))[1L]
    kmid <- if (K == 2L) 1L else max(as.integer(wm) - 1L, 1L)
  } else {
    kmid <- max(1L, as.integer(ceiling(M / 2)))
  }

  # Build design setup data covering ALL active rows (observed + stretch steps)
  # so spline knots, factor xlevels, and RE levels span the full fitted cohort,
  # even when `N_obs == 0` or a patient/center appears only in stretches.
  design_df <- data_sub[all_active_rows_sub, , drop = FALSE]
  prev_filled <- set_up$previous[subset_index][all_active_rows_sub]
  if (anyNA(prev_filled)) {
    fill_state <- if (!is.null(path$start_spec)) {
      path$start_spec$start_labels[1L]
    } else {
      non_na_p <- prev_filled[!is.na(prev_filled)]
      if (length(non_na_p) > 0L) as.character(non_na_p[1L]) else labels[1L]
    }
    prev_filled[is.na(prev_filled)] <- markov_previous_state_values(
      rep(fill_state, sum(is.na(prev_filled))),
      design_df[[p_var]]
    )
  }
  design_df[[p_var]] <- prev_filled
  design_df$.markov_state <- factor(
    rep_len(labels, nrow(design_df)),
    levels = labels,
    ordered = TRUE
  )
  design_fml <- fixed_formula
  design_fml[[2L]] <- quote(.markov_state)

  design <- mostr_build_nonpo_design(
    formula = design_fml,
    non_po = non_po,
    fit_data = design_df,
    K = K,
    kmid = kmid,
    eval_env = eval_env
  )
  re_spec <- bmostr_build_re_design(
    re_parsed = re_parsed,
    fit_data = design_df,
    eval_env = eval_env,
    warn_small_j = warn_small_j
  )

  # Compute centering offset `x_center` on observed rows when available, else on
  # active design rows (guaranteed well-defined even when `N_obs == 0`).
  part <- bmostr_partition_loc_columns(design, p_var = p_var, p2_var = p2_var)
  fit_data <- data_sub[obs_rows_sub, , drop = FALSE]
  if (nrow(fit_data) > 0L) {
    des_obs <- mostr_nonpo_eval_design(
      list(nonpo_spec = design, yunique = labels),
      fit_data
    )
    X_loc_obs <- des_obs$X_loc
    Z_npo_obs <- des_obs$Z_npo
    y_obs_int <- as.integer(ranges_sub$lo[obs_rows_sub])
    x_center <- if (length(part$unpen_cols) > 0L) {
      as.double(colMeans(X_loc_obs[, part$unpen_cols, drop = FALSE]))
    } else {
      numeric(0)
    }
  } else {
    X_loc_obs <- matrix(numeric(0), nrow = 0L, ncol = design$p_loc)
    Z_npo_obs <- matrix(numeric(0), nrow = 0L, ncol = design$q_tot)
    y_obs_int <- integer(0)
    x_center <- if (length(part$unpen_cols) > 0L) {
      as.double(colMeans(design$X_loc[, part$unpen_cols, drop = FALSE]))
    } else {
      numeric(0)
    }
  }

  # Build observed-row RE index spec aligned to `fit_data`.
  re_obs_spec <- list(has_re = FALSE, terms = list())
  if (isTRUE(re_spec$has_re) && nrow(fit_data) > 0L) {
    re_obs_terms <- vector("list", length(re_spec$terms))
    for (r in seq_along(re_spec$terms)) {
      tm <- re_spec$terms[[r]]
      keys_obs <- bmostr_re_group_keys(fit_data, tm$group_vars)
      re_obs_terms[[r]] <- list(
        is_intercept = tm$is_intercept,
        level_idx = as.integer(match(keys_obs, tm$levels)),
        slope_vec = if (isTRUE(tm$is_intercept)) rep(1.0, nrow(fit_data)) else bmostr_eval_re_slope(tm, fit_data)
      )
    }
    re_obs_spec <- list(has_re = TRUE, terms = re_obs_terms)
  }

  # Prepare starting-state model data on active patients.
  start_spec <- path$start_spec
  fit_ids <- if (nrow(fit_data) > 0L) as.character(fit_data[[path$id_var]]) else character()
  stretch_ids_first <- if (layout$n_steps_total > 0L) {
    as.character(layout$id[layout$step_data_rows[layout$is_first]])
  } else {
    character()
  }
  patient_ids <- unique(c(fit_ids, stretch_ids_first))

  start_prep <- NULL
  if (!is.null(start_spec)) {
    active_pat_sub <- data_sub[as.character(data_sub[[path$id_var]]) %in% patient_ids, , drop = FALSE]
    start_prep <- bmostr_prepare_start_model_data(
      start_spec = start_spec,
      sub_data = active_pat_sub,
      id_var = path$id_var,
      time_var = path$time_var,
      p_var = path$p_var,
      eval_env = eval_env
    )
  }

  # Build stretch plan (never merging stretches that differ in REs or
  # `start_formula` covariates; merges identical stretches when `compress = TRUE`).
  plan <- NULL
  a3 <- NULL
  npo_u_table <- NULL
  npo_id_obs <- integer(0)
  if (layout$n_steps_total > 0L) {
    # Construct cluster key for `markov_path_plan_design()` so stretches with
    # different RE levels/slopes or start-formula covariate profiles never merge.
    cluster_key <- NULL
    if (!isTRUE(compress)) {
      cluster_key <- match(as.character(data_sub[[path$id_var]]), unique(as.character(data_sub[[path$id_var]])))
    } else {
      key_parts <- list()
      if (isTRUE(re_spec$has_re)) {
        re_varies_within_pat <- FALSE
        pat_idx_all <- match(as.character(data_sub[[path$id_var]]), unique(as.character(data_sub[[path$id_var]])))
        for (r in seq_along(re_spec$terms)) {
          tm <- re_spec$terms[[r]]
          rk <- bmostr_re_group_keys(data_sub, tm$group_vars)
          key_parts[[length(key_parts) + 1L]] <- rk
          if (!isTRUE(tm$is_intercept)) {
            sv_vars <- if (!is.null(tm$slope_spec$terms)) all.vars(tm$slope_spec$terms) else character(0)
            if (p_var %in% sv_vars || path$time_var %in% sv_vars) {
              re_varies_within_pat <- TRUE
            } else {
              sv <- tryCatch(bmostr_eval_re_slope(tm, data_sub), error = function(e) NULL)
              if (is.null(sv)) {
                re_varies_within_pat <- TRUE
              } else {
                key_parts[[length(key_parts) + 1L]] <- sv
              }
            }
          }
        }
        if (re_varies_within_pat) {
          key_parts <- list(pat_idx_all)
        }
      }
      if (!is.null(start_prep) && isTRUE(start_prep$has_covariates)) {
        id_all <- as.character(data_sub[[path$id_var]])
        mix_per_row <- integer(nrow(data_sub))
        if (length(start_prep$miss_id_to_mix) > 0L) {
          hit_m <- match(id_all, names(start_prep$miss_id_to_mix))
          ok_m <- !is.na(hit_m)
          mix_per_row[ok_m] <- unname(start_prep$miss_id_to_mix[hit_m[ok_m]])
        }
        key_parts[[length(key_parts) + 1L]] <- mix_per_row
      }
      if (length(key_parts) > 0L) {
        cluster_key <- data.table::frankv(key_parts, ties.method = "dense")
      }
    }

    # Uniform placeholder start weights on `start_pos` for `markov_path_plan_design()`
    # so every allowed starting state in `start_pos` is expanded in `step_rows`.
    dummy_sw <- if (!is.null(start_spec)) {
      w0 <- numeric(K)
      w0[start_spec$start_pos] <- 1 / length(start_spec$start_pos)
      w0
    } else {
      NULL
    }

    des_stub <- list(nonpo_spec = design, yunique = labels)
    plan <- markov_path_plan_design(
      layout = layout,
      design = function(rows) mostr_nonpo_eval_design(des_stub, rows),
      additive = TRUE,
      cluster = cluster_key,
      start_weights = dummy_sw
    )

    # Deduplicate `Z_npo` jointly across observed rows and `plan$z_gap`.
    npo_row_map <- NULL
    if (length(design$npo_term_specs) > 0L) {
      Z_comb <- rbind(
        if (nrow(Z_npo_obs) > 0L) Z_npo_obs else matrix(numeric(0), nrow = 0L, ncol = design$q_tot),
        if (!is.null(plan$z_gap) && nrow(plan$z_gap) > 0L) plan$z_gap else matrix(numeric(0), nrow = 0L, ncol = design$q_tot)
      )
      npo_u_table <- bmostr_unique_npo_table(Z_comb)
      n_o <- nrow(Z_npo_obs)
      npo_id_obs <- if (n_o > 0L) npo_u_table$npo_id[seq_len(n_o)] else integer(0)
      n_zg <- if (!is.null(plan$z_gap)) nrow(plan$z_gap) else 0L
      npo_row_map <- if (n_zg > 0L) {
        npo_u_table$npo_id[(n_o + 1L):(n_o + n_zg)]
      } else {
        integer(0)
      }
    }

    step_data_rep <- data_sub[plan$kept_step_data_rows, , drop = FALSE]
    a3 <- bmostr_build_a3_plan(
      plan = plan,
      start_spec = start_spec,
      start_prep = start_prep,
      npo_row_map = npo_row_map,
      re_spec = re_spec,
      step_data_rep = step_data_rep,
      p_var = p_var
    )
  } else if (length(design$npo_term_specs) > 0L && nrow(Z_npo_obs) > 0L) {
    npo_u_table <- bmostr_unique_npo_table(Z_npo_obs)
    npo_id_obs <- npo_u_table$npo_id
  }

  default_tbl <- bmostr_build_default_priors(
    design = design,
    re_spec = re_spec,
    p_var = p_var,
    p2_var = p2_var,
    start_spec = start_spec,
    start_design = if (!is.null(start_prep)) start_prep$start_design else NULL
  )
  priors_res <- bmostr_resolve_priors(prior, default_tbl)

  stan_spec <- bmostr_build_stan_path_model_spec(
    y_obs_int = y_obs_int,
    X_loc_obs = X_loc_obs,
    Z_npo_obs = Z_npo_obs,
    re_obs_spec = re_obs_spec,
    plan = plan,
    a3 = a3,
    design = design,
    re_spec = re_spec,
    priors_resolved = priors_res,
    x_center = x_center,
    start_spec = start_spec,
    start_prep = start_prep,
    npo_u_table = npo_u_table,
    npo_id_obs = npo_id_obs,
    p_var = p_var,
    p2_var = p2_var,
    sample_prior = sample_prior,
    compress = compress
  )

  list(
    formula = formula,
    fixed_formula = fixed_formula,
    non_po = non_po,
    design = design,
    re_spec = re_spec,
    priors_res = priors_res,
    stan_spec = stan_spec,
    layout = layout,
    set_up = set_up,
    plan = plan,
    a3 = a3,
    fit_data = fit_data,
    X_loc_obs = X_loc_obs,
    Z_npo_obs = Z_npo_obs,
    y_obs_int = y_obs_int,
    labels = labels,
    K = K,
    M = M,
    G = G,
    kmid = kmid,
    patient_ids = patient_ids,
    start_spec = start_spec,
    start_prep = start_prep,
    design_df = design_df,
    design_fml = design_fml
  )
}

# Core path-likelihood & joint Bayesian `start_formula` fitter for
# `engine = "bmostr"`.
mostm_fit_bmostr_paths <- function(
  setup,
  ranges,
  path,
  non_po = NULL,
  p_var = "yprev",
  p2_var = NULL,
  prior = NULL,
  sample_prior = c("no", "only"),
  chains = 4L,
  iter_warmup = 500L,
  iter_sampling = 500L,
  parallel_chains = NULL,
  seed = NULL,
  adapt_delta = 0.90,
  max_treedepth = 10L,
  refresh = 0L,
  compress = TRUE,
  ...
) {
  if (!requireNamespace("stanli", quietly = TRUE)) {
    mostr_abort(
      "Package 'stanli' is required for `engine = \"bmostr\"`. ",
      "Install it with:\n",
      "  install.packages(\"stanli\", repos = \"https://seantalts.r-universe.dev\")"
    )
  }
  if (!isTRUE(stanli::stanli_available())) {
    mostr_abort(
      "The 'stanli' runtime library is not installed for `engine = \"bmostr\"`. ",
      "Run `stanli::stanli_install()` once, or set the `STANLI_RUNTIME` ",
      "environment variable to a locally built runtime library."
    )
  }

  sample_prior <- match.arg(sample_prior)
  chains <- as.integer(chains)
  iter_warmup <- as.integer(iter_warmup)
  iter_sampling <- as.integer(iter_sampling)
  max_treedepth <- as.integer(max_treedepth)
  refresh <- as.integer(refresh)
  adapt_delta <- as.double(adapt_delta)
  if (!is.finite(chains) || chains < 1L) mostr_abort("`chains` must be a positive integer.")
  if (!is.finite(iter_warmup) || iter_warmup < 1L) mostr_abort("`iter_warmup` must be a positive integer.")
  if (!is.finite(iter_sampling) || iter_sampling < 1L) mostr_abort("`iter_sampling` must be a positive integer.")
  if (!is.finite(adapt_delta) || adapt_delta <= 0 || adapt_delta >= 1) {
    mostr_abort("`adapt_delta` must be strictly between 0 and 1.")
  }
  if (!is.finite(max_treedepth) || max_treedepth < 1L) {
    mostr_abort("`max_treedepth` must be a positive integer.")
  }
  if (is.null(parallel_chains)) {
    parallel_chains <- mostr_resolve_threads(workers = NULL, use_option = TRUE)
  } else {
    parallel_chains <- as.integer(parallel_chains)
    if (!is.finite(parallel_chains) || parallel_chains < 1L) {
      mostr_abort("`parallel_chains` must be a positive integer or NULL.")
    }
  }
  parallel_chains <- min(parallel_chains, chains)

  # If all unobserved rows were trimmed away AND no `start_states` model is
  # requested, delegate directly to complete-data `mostm_fit_bmostr()`.
  layout_chk <- mostm_path_layout(setup, ranges, path)
  if (layout_chk$n_steps_total == 0L && is.null(path$start_spec)) {
    return(mostm_fit_bmostr(
      markov_observed_transition_setup(setup, ranges),
      non_po = non_po,
      p_var = p_var,
      p2_var = p2_var,
      prior = prior,
      sample_prior = sample_prior,
      chains = chains,
      iter_warmup = iter_warmup,
      iter_sampling = iter_sampling,
      parallel_chains = parallel_chains,
      seed = seed,
      adapt_delta = adapt_delta,
      max_treedepth = max_treedepth,
      refresh = refresh,
      compress = compress,
      ...
    ))
  }

  prep <- bmostr_prepare_path_spec(
    setup = setup,
    ranges = ranges,
    path = path,
    non_po = non_po,
    p_var = p_var,
    p2_var = p2_var,
    prior = prior,
    sample_prior = sample_prior,
    compress = compress,
    warn_small_j = TRUE
  )

  stan_spec <- prep$stan_spec
  design <- prep$design
  re_spec <- prep$re_spec
  labels <- prep$labels
  K <- prep$K
  M <- prep$M
  G <- prep$G
  kmid <- prep$kmid

  # Instantiate Stan model and sample via `stanli`.
  stan_seed <- if (is.null(seed)) {
    sample.int(.Machine$integer.max, 1L)
  } else {
    as.integer(seed)
  }
  sl_model <- stanli::stanli_model(
    code = stan_spec$stan_code,
    data = stan_spec$stan_data,
    seed = stan_seed
  )
  sl_fit <- stanli::sample_model(
    model = sl_model,
    chains = chains,
    seed = stan_seed,
    warmup = iter_warmup,
    samples = iter_sampling,
    delta = adapt_delta,
    max_depth = max_treedepth,
    init_radius = 0.5,
    parallel_chains = parallel_chains,
    refresh = refresh
  )

  # Extract draws in exact `mostr_nonpo` layout.
  ext <- bmostr_extract_stanli_matrix(sl_fit)
  raw_mat <- ext$mat
  n_draws <- nrow(raw_mat)

  anchor_name <- if (M == 1L) "Intercept" else paste0("y>=", as.character(labels[kmid + 1L]))
  delta_names <- if (G > 0L) paste0("log_gap_", seq_len(G)) else character(0)
  coef_names <- c(anchor_name, design$loc_names, delta_names, design$gamma_names)

  draws_theta <- matrix(0.0, nrow = n_draws, ncol = design$P_tot)
  colnames(draws_theta) <- coef_names
  draws_theta[, 1L] <- raw_mat[, "alpha_mid"]

  unpen_cols <- stan_spec$part$unpen_cols
  if (length(unpen_cols) > 0L) {
    bu_nms <- paste0("beta_u[", seq_along(unpen_cols), "]")
    draws_theta[, 1L + unpen_cols] <- raw_mat[, bu_nms, drop = FALSE]
  }

  smooth_blocks <- stan_spec$part$smooth_blocks
  hyper_cols <- list()
  hyper_names <- character(0)
  key_diag_vars <- c("alpha_mid")
  if (length(unpen_cols) > 0L) {
    key_diag_vars <- c(key_diag_vars, paste0("beta_u[", seq_along(unpen_cols), "]"))
  }

  for (s in seq_along(smooth_blocks)) {
    cols_s <- smooth_blocks[[s]]$cols
    ws_nms <- paste0("w_s", s, "[", seq_along(cols_s), "]")
    draws_theta[, 1L + cols_s] <- raw_mat[, ws_nms, drop = FALSE]
    tau_nm <- paste0("tau_s", s)
    hyper_cols[[length(hyper_cols) + 1L]] <- raw_mat[, tau_nm]
    hyper_names <- c(hyper_names, paste0("sds:", smooth_blocks[[s]]$term_label))
    key_diag_vars <- c(key_diag_vars, tau_nm)
  }

  if (G > 0L) {
    d_nms <- paste0("delta[", seq_len(G), "]")
    draws_theta[, 1L + design$p_loc + seq_len(G)] <- raw_mat[, d_nms, drop = FALSE]
    key_diag_vars <- c(key_diag_vars, d_nms)
  }

  if (length(stan_spec$npo_chol) > 0L) {
    g_pos <- 0L
    for (t_idx in seq_along(stan_spec$npo_chol)) {
      nc <- stan_spec$npo_chol[[t_idx]]
      w_nms <- character(nc$q_t * nc$k_s)
      k_i <- 1L
      for (b in seq_len(nc$k_s)) {
        for (r in seq_len(nc$q_t)) {
          w_nms[k_i] <- sprintf("W_npo_%d[%d,%d]", t_idx, r, b)
          k_i <- k_i + 1L
        }
      }
      g_idx <- 1L + design$p_loc + G + g_pos + seq_len(length(w_nms))
      draws_theta[, g_idx] <- raw_mat[, w_nms, drop = FALSE]
      g_pos <- g_pos + length(w_nms)

      tau_nm <- paste0("tau_npo_", t_idx)
      hyper_cols[[length(hyper_cols) + 1L]] <- raw_mat[, tau_nm]
      hyper_names <- c(hyper_names, paste0("sd_non_po:", nc$term_label))
      key_diag_vars <- c(key_diag_vars, tau_nm)
    }
  }

  draws_re <- list()
  draws_re_sd <- NULL
  if (isTRUE(re_spec$has_re)) {
    n_re <- length(re_spec$terms)
    draws_re_sd <- matrix(0.0, nrow = n_draws, ncol = n_re)
    re_sd_names <- character(n_re)
    for (r in seq_len(n_re)) {
      tm <- re_spec$terms[[r]]
      r_nms <- paste0("r_re_", r, "[", seq_len(tm$J), "]")
      r_mat <- raw_mat[, r_nms, drop = FALSE]
      colnames(r_mat) <- tm$levels
      draws_re[[tm$label]] <- r_mat

      sd_nm <- paste0("sd_re_", r)
      draws_re_sd[, r] <- raw_mat[, sd_nm]
      re_sd_names[r] <- tm$label
      hyper_cols[[length(hyper_cols) + 1L]] <- raw_mat[, sd_nm]
      hyper_names <- c(hyper_names, paste0("sd:", tm$label))
      key_diag_vars <- c(key_diag_vars, sd_nm)
    }
    colnames(draws_re_sd) <- re_sd_names
  }

  # Extract starting-state draws (when `start_states` was supplied).
  draws_start <- NULL
  start_model <- NULL
  start_info <- NULL
  if (!is.null(prep$start_spec)) {
    sp_prep <- prep$start_prep
    S_st <- sp_prep$S_start
    st_labels <- sp_prep$start_labels
    pi_start_mat <- NULL
    alpha_start_mat <- NULL
    beta_start_mat <- NULL
    tau_s_start_mat <- NULL

    if (isTRUE(stan_spec$has_start_model)) {
      pi_nms <- paste0("pi_start[", seq_len(S_st), "]")
      pi_start_mat <- raw_mat[, pi_nms, drop = FALSE]
      storage.mode(pi_start_mat) <- "double"
      colnames(pi_start_mat) <- st_labels
      key_diag_vars <- c(key_diag_vars, pi_nms)

      if (isTRUE(stan_spec$has_start_cov)) {
        Ms_st <- S_st - 1L
        as_nms <- paste0("alpha_start[", seq_len(Ms_st), "]")
        alpha_start_mat <- raw_mat[, as_nms, drop = FALSE]
        storage.mode(alpha_start_mat) <- "double"
        colnames(alpha_start_mat) <- paste0("Intercept_start[y>=", st_labels[-1L], "]")
        key_diag_vars <- c(key_diag_vars, as_nms)

        sd_loc_n <- sp_prep$start_design$p_loc
        if (sd_loc_n > 0L) {
          beta_start_mat <- matrix(0.0, nrow = n_draws, ncol = sd_loc_n)
          colnames(beta_start_mat) <- sp_prep$start_design$loc_names
          u_cols_s <- stan_spec$start_part$unpen_cols
          if (length(u_cols_s) > 0L) {
            bsu_nms <- paste0("beta_start_u[", seq_along(u_cols_s), "]")
            beta_start_mat[, u_cols_s] <- raw_mat[, bsu_nms, drop = FALSE]
            key_diag_vars <- c(key_diag_vars, bsu_nms)
          }
          sbs <- stan_spec$start_part$smooth_blocks
          if (length(sbs) > 0L) {
            tau_cols <- vector("list", length(sbs))
            tau_nms_lbl <- character(length(sbs))
            for (ss in seq_along(sbs)) {
              cols_ss <- sbs[[ss]]$cols
              ws_nms <- paste0("w_s_start", ss, "[", seq_along(cols_ss), "]")
              beta_start_mat[, cols_ss] <- raw_mat[, ws_nms, drop = FALSE]
              t_nm <- paste0("tau_s_start", ss)
              tau_cols[[ss]] <- raw_mat[, t_nm]
              tau_nms_lbl[ss] <- paste0("sds_start:", sbs[[ss]]$term_label)
              hyper_cols[[length(hyper_cols) + 1L]] <- raw_mat[, t_nm]
              hyper_names <- c(hyper_names, tau_nms_lbl[ss])
              key_diag_vars <- c(key_diag_vars, t_nm)
            }
            tau_s_start_mat <- do.call(cbind, tau_cols)
            storage.mode(tau_s_start_mat) <- "double"
            colnames(tau_s_start_mat) <- tau_nms_lbl
          }
        }
      }
    } else {
      # S_start == 1L: deterministic single starting state.
      pi_start_mat <- matrix(1.0, nrow = n_draws, ncol = 1L, dimnames = list(NULL, st_labels))
    }

    draws_start <- list(
      pi_start = pi_start_mat,
      alpha_start = alpha_start_mat,
      beta_start = beta_start_mat,
      tau_s_start = tau_s_start_mat
    )

    st_design_light <- if (!is.null(sp_prep$start_design)) {
      sd_l <- sp_prep$start_design
      sd_l$X_loc <- NULL
      sd_l$Z_npo <- NULL
      sd_l
    } else {
      NULL
    }
    w_base_mean <- numeric(K)
    names(w_base_mean) <- labels
    w_base_mean[sp_prep$start_pos] <- colMeans(pi_start_mat)
    w_base_mean <- w_base_mean / sum(w_base_mean)

    start_model <- list(
      type = "bmostr_joint",
      formula = prep$start_spec$formula,
      has_covariates = isTRUE(sp_prep$has_covariates),
      vars = prep$start_spec$vars,
      labels = labels,
      start_states = st_labels,
      start_pos = as.integer(sp_prep$start_pos),
      S_start = as.integer(S_st),
      design_spec = st_design_light,
      weights = w_base_mean,
      draws_start = draws_start
    )

    # Compute posterior-mean prior weights per stored missing-start patient for
    # fallback anchors & deduplication.
    miss_ids <- sp_prep$miss_ids
    pw_mat <- if (length(miss_ids) > 0L) {
      w_dr <- bmostr_predict_start_weights_draws_core(
        start_model = start_model,
        draws_start = draws_start,
        newdata = sp_prep$miss_df,
        draw_indices = seq_len(n_draws)
      )
      w_mean_s <- matrix(rowMeans(w_dr), nrow = length(miss_ids), ncol = S_st, byrow = TRUE)
      out_pw <- matrix(0.0, nrow = length(miss_ids), ncol = K, dimnames = list(miss_ids, labels))
      out_pw[, sp_prep$start_pos] <- w_mean_s
      out_pw
    } else {
      matrix(numeric(0), nrow = 0L, ncol = K, dimnames = list(character(), labels))
    }

    start_info <- list(
      start_states = st_labels,
      start_pos = as.integer(sp_prep$start_pos),
      start_formula = prep$start_spec$formula,
      model = start_model,
      patient_weights = pw_mat,
      miss_first_df = sp_prep$miss_df,
      miss_ids = miss_ids,
      mixed_plan = if (!is.null(prep$plan)) markov_build_mixed_start_plan(prep$plan) else NULL
    )
  }

  draws_hyper <- if (length(hyper_cols) > 0L) {
    hm <- do.call(cbind, hyper_cols)
    colnames(hm) <- hyper_names
    hm
  } else {
    matrix(numeric(0), nrow = n_draws, ncol = 0L)
  }

  diagnostics <- bmostr_compute_diagnostics(
    sl_fit = sl_fit,
    draws_array = ext$draws_array,
    key_vars = key_diag_vars,
    chains = chains,
    iter_warmup = iter_warmup,
    iter_sampling = iter_sampling,
    max_treedepth = max_treedepth
  )
  if (diagnostics$n_divergent > 0L) {
    warning(
      "Stan reported ",
      diagnostics$n_divergent,
      " divergent transition(s) during sampling. Consider increasing ",
      "`adapt_delta` (for example `adapt_delta = 0.95`) or tightening ",
      "weakly identified priors.",
      call. = FALSE
    )
  }
  if (is.finite(diagnostics$rhat_max) && diagnostics$rhat_max > 1.05) {
    warning(
      "Maximum R-hat is ",
      formatC(diagnostics$rhat_max, digits = 3L, format = "f"),
      " (> 1.05), indicating chains may not have mixed. Consider increasing ",
      "`iter_warmup` and `iter_sampling`.",
      call. = FALSE
    )
  }

  pub_draws_theta <- bmostr_public_draws_theta_mat(
    draws_theta = draws_theta,
    yunique = labels,
    p_loc = design$p_loc,
    M = M,
    G = G,
    kmid = kmid
  )
  kof <- apply(pub_draws_theta, 2L, stats::median)

  nonpo_spec <- design
  nonpo_spec$X_loc <- NULL
  nonpo_spec$Z_npo <- NULL

  re_spec_light <- re_spec
  if (isTRUE(re_spec_light$has_re)) {
    re_spec_light$terms <- lapply(re_spec_light$terms, function(tm) {
      tm$level_idx <- NULL
      tm$slope_vec <- NULL
      tm
    })
  }

  Terms_full <- stats::terms(prep$design_fml, data = prep$design_df)
  xlevels_all <- unique_named_list(design$loc_spec$xlevels, design$npo_spec$xlevels)

  y_obs_fac <- factor(
    if (length(prep$y_obs_int) > 0L) labels[prep$y_obs_int] else character(0),
    levels = labels,
    ordered = TRUE
  )
  freq_obs <- stats::setNames(
    as.integer(tabulate(prep$y_obs_int, nbins = K)),
    labels
  )
  n_stretches_inst <- if (!is.null(prep$plan)) as.integer(nrow(prep$plan$instances)) else 0L
  n_likelihood_terms <- as.integer(length(prep$y_obs_int) + n_stretches_inst)
  yname <- if (markov_is_ocens_call(prep$fixed_formula[[2L]])) {
    deparse1(prep$fixed_formula[[2L]])
  } else {
    all.vars(prep$fixed_formula[[2L]])[1L]
  }

  fit <- structure(
    list(
      call = NULL,
      formula = prep$formula,
      fixed_formula = prep$fixed_formula,
      non_po = non_po,
      terms = Terms_full,
      xlevels = xlevels_all,
      contrasts = design$loc_spec$contrasts,
      na.action = NULL,
      coefficients = kof,
      draws_theta = draws_theta,
      draws_re = draws_re,
      draws_re_sd = draws_re_sd,
      draws_hyper = draws_hyper,
      draws_start = draws_start,
      start_model = start_model,
      diagnostics = diagnostics,
      priors = prep$priors_res$table,
      sample_prior = sample_prior,
      stan_code = stan_spec$stan_code,
      re_spec = re_spec_light,
      nonpo_spec = nonpo_spec,
      yunique = labels,
      freq = freq_obs,
      non.slopes = as.integer(M),
      kmid = as.integer(kmid),
      interceptRef = as.integer(kmid),
      nobs = n_likelihood_terms,
      n_compressed = stan_spec$n_compressed,
      compressed = stan_spec$compressed,
      yname = yname,
      family = "logistic",
      x = prep$X_loc_obs,
      z_npo = prep$Z_npo_obs,
      y = y_obs_fac
    ),
    class = "bmostr_fit"
  )

  if (!is.null(prep$plan) && prep$layout$n_steps_total > 0L) {
    attr(fit, "markov_path_fit") <- list(
      ids = prep$patient_ids,
      n_observed_transitions = as.integer(length(prep$y_obs_int)),
      n_stretches = n_stretches_inst,
      n_distinct_stretches = as.integer(length(prep$plan$stretch_n_steps)),
      n_unobserved_visits = as.integer(prep$plan$n_steps_total),
      n_likelihood_terms = n_likelihood_terms,
      support = markov_path_support(setup$data, prep$set_up, prep$layout, path$p_var),
      weighted = FALSE,
      start_states = if (!is.null(start_info)) start_info$start_states,
      start_states_info = start_info
    )
  }

  list(
    fit = fit,
    fit_data = prep$fit_data,
    fitted_ids = prep$patient_ids,
    start_info = start_info
  )
}

# =============================================================================
# Per-Draw Starting-State Prior & Record-Updated Posterior Weights (`bmostr`)
# =============================================================================

# Compute `[S_start * U_miss x D]` matrix of prior starting-state probabilities
# w_{u, s}(psi^{(d)}) (state s = 1..S_start inner, row u = 1..U_miss outer)
# from a `bmostr_fit`'s joint Bayesian starting-state model.
bmostr_predict_start_weights_draws_core <- function(
  start_model,
  draws_start,
  newdata,
  draw_indices
) {
  U <- nrow(newdata)
  D <- length(draw_indices)
  S <- as.integer(start_model$S_start)
  if (U == 0L || D == 0L) {
    return(matrix(numeric(0), nrow = S * U, ncol = D))
  }
  if (S == 1L) {
    return(matrix(1.0, nrow = U, ncol = D))
  }
  if (!isTRUE(start_model$has_covariates)) {
    pi_sub <- draws_start$pi_start[draw_indices, , drop = FALSE] # [D x S]
    out <- t(pi_sub)[rep(seq_len(S), times = U), , drop = FALSE]
    storage.mode(out) <- "double"
    return(out)
  }

  missing_cols <- setdiff(start_model$vars, names(newdata))
  if (length(missing_cols)) {
    mostr_abort(
      "Rows with a missing starting state need the covariates of ",
      "`start_formula` (",
      paste0("`", missing_cols, "`", collapse = ", "),
      ") to compute starting-state weights."
    )
  }
  for (v in start_model$vars) {
    if (anyNA(newdata[[v]])) {
      mostr_abort(
        "The `start_formula` covariate `",
        v,
        "` is missing on ",
        sum(is.na(newdata[[v]])),
        " row",
        if (sum(is.na(newdata[[v]])) > 1L) "s",
        " with a missing starting state."
      )
    }
  }

  des_s <- mostr_nonpo_eval_design(
    list(nonpo_spec = start_model$design_spec, yunique = start_model$start_states),
    newdata
  )
  X_s <- des_s$X_loc
  alpha_sub <- draws_start$alpha_start[draw_indices, , drop = FALSE] # [D x Ms]
  Ms <- ncol(alpha_sub)
  eta_mat <- if (ncol(X_s) > 0L) {
    X_s %*% t(draws_start$beta_start[draw_indices, , drop = FALSE]) # [U x D]
  } else {
    matrix(0.0, nrow = U, ncol = D)
  }

  out <- matrix(0.0, nrow = S * U, ncol = D)
  row_u_base <- (seq_len(U) - 1L) * S
  if (S == 2L) {
    a1 <- rep(alpha_sub[, 1L], each = U)
    z1 <- as.double(eta_mat) + a1
    p1 <- matrix(stats::plogis(-z1), nrow = U, ncol = D)
    p2 <- matrix(stats::plogis(z1), nrow = U, ncol = D)
    out[row_u_base + 1L, ] <- p1
    out[row_u_base + 2L, ] <- p2
    return(out)
  }

  # Cancellation-free cumulative-logit cell probabilities for S >= 3.
  gap_mat <- alpha_sub[, seq_len(Ms - 1L), drop = FALSE] -
    alpha_sub[, seq_len(Ms - 1L) + 1L, drop = FALSE] # [D x (Ms - 1)]
  e1m_mat <- -expm1(-pmax(gap_mat, 0.0)) # [D x (Ms - 1)]

  c_prev <- NULL
  for (m in seq_len(Ms)) {
    am <- rep(alpha_sub[, m], each = U)
    zm <- as.double(eta_mat) + am
    cm <- matrix(stats::plogis(zm), nrow = U, ncol = D)
    qm <- matrix(stats::plogis(-zm), nrow = U, ncol = D)
    if (m == 1L) {
      out[row_u_base + 1L, ] <- qm
    } else {
      em_vec <- rep(e1m_mat[, m - 1L], each = U)
      out[row_u_base + m, ] <- (c_prev * qm) * matrix(em_vec, nrow = U, ncol = D)
    }
    if (m == Ms) {
      out[row_u_base + S, ] <- cm
    }
    c_prev <- cm
  }
  out
}

bmostr_predict_start_weights_draws <- function(model, newdata, draw_indices) {
  if (is.null(model$start_model) || is.null(model$draws_start)) {
    mostr_abort(
      "Missing starting state: refit the model with `start_states` to predict ",
      "for patients whose starting state is unknown."
    )
  }
  bmostr_predict_start_weights_draws_core(
    start_model = model$start_model,
    draws_start = model$draws_start,
    newdata = newdata,
    draw_indices = draw_indices
  )
}

# Compute `[S * U_miss x D]` per-draw starting-state weights for a `bmostr_fit`:
# - When `mode == "updated"` and `re_mode == "fitted"`: record-updated posterior
#   weights v_{u, s}(theta^{(d)}, psi^{(d)}, b_u^{(d)}) via one batched OpenMP
#   call to `cpp_path_start_weights_batch()`.
# - When `mode == "prior"` OR `re_mode == "marginal"`: per-draw prior weights
#   w_{u, s}(psi^{(d)}) from `draws_start`.
bmostr_resolve_mixed_p0_weights <- function(
  model,
  miss_rows_df,
  draw_indices,
  mode = c("updated", "prior"),
  re_mode = c("fitted", "marginal"),
  id_var = NULL,
  re_offsets = NULL,
  n_threads = 1L
) {
  mode <- match.arg(mode)
  re_mode <- match.arg(re_mode)
  U_miss <- nrow(miss_rows_df)
  D <- length(draw_indices)
  if (U_miss == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = D))
  }

  info <- markov_start_states_info(model)
  if (is.null(info)) {
    mostr_abort("Missing starting state: refit the model with `start_states`.")
  }

  # Use prior weights when predicting on supplied `newdata` or under
  # `re_mode = "marginal"` (fresh cohort draw).
  if (identical(mode, "prior") || identical(re_mode, "marginal")) {
    return(bmostr_predict_start_weights_draws(model, miss_rows_df, draw_indices))
  }

  # Stored cohort + `re_mode = "fitted"`: record-updated posterior weights.
  if (is.null(id_var) || !id_var %in% names(miss_rows_df)) {
    mostr_abort(
      "Internal error: patient ID column `",
      id_var,
      "` is needed to compute record-updated starting-state weights."
    )
  }
  patient_ids <- as.character(miss_rows_df[[id_var]])

  # Compute per-draw prior weights on each missing-start patient's stored
  # baseline row (ensuring `start_formula` covariates match baseline even if
  # `variables = list(...)` modified other columns of `miss_rows_df`).
  src_df <- if (!is.null(info$miss_first_df) && !is.null(info$miss_ids)) {
    hit <- match(patient_ids, info$miss_ids)
    if (!anyNA(hit)) info$miss_first_df[hit, , drop = FALSE] else miss_rows_df
  } else {
    miss_rows_df
  }
  w_prior_draws <- bmostr_predict_start_weights_draws(model, src_df, draw_indices)

  theta_draws <- t(model$draws_theta[draw_indices, , drop = FALSE])
  storage.mode(theta_draws) <- "double"

  markov_start_updated_weights_batch(
    model = model,
    patient_ids = patient_ids,
    theta_draws = theta_draws,
    re_offsets = re_offsets,
    w_prior_mat = w_prior_draws,
    n_threads = n_threads
  )
}

# =============================================================================
# S3 Methods for `"bmostr_fit"`
# =============================================================================

#' S3 methods for `bmostr_fit` objects
#'
#' Standard R extractor, prediction, print, summary, `posterior`, and
#' `bayesplot` methods for Bayesian Markov ordinal transition models fitted
#' with `mostm(..., engine = "bmostr")`.
#'
#' @param object,x A fitted `bmostr_fit` object returned by
#'   `mostm(..., engine = "bmostr")`.
#' @param summary Posterior point summary for coefficients or predictions:
#'   `"median"` (default) or `"mean"`.
#' @param newdata Optional data frame for predictions. If `NULL`, uses the
#'   fitted design matrices.
#' @param type Prediction scale: `"lp"` for cumulative log-odds (`n x M` matrix)
#'   or `"fitted.ind"` for individual state probabilities (`n x K` matrix).
#' @param conf_level Width of the equal-tailed posterior credible interval in
#'   `summary()` (default `0.95`).
#' @param digits Number of significant digits to print.
#' @param pars Optional character vector of NUTS sampler diagnostic names
#'   (for example `"divergent__"`, `"energy__"`, `"treedepth__"`) for
#'   `nuts_params()`. If `NULL`, all stored NUTS parameters are returned.
#' @param ... Additional arguments passed to underlying methods (for example
#'   `posterior::as_draws_*()`).
#'
#' @return
#' * `coef()`: named numeric vector of posterior medians (or means) of the
#'   derived baseline cumulative-logit intercepts (`"Intercept"` for 2 states
#'   or `"y>=<state>"` for 3 or more states, evaluated at zero `non_po`
#'   predictors), location slopes (including any `s()` smooth basis
#'   coefficients), and `non_po` log-spacing shift coefficients.
#' * `vcov()`: exact draw-by-draw posterior covariance matrix on the same
#'   parameter scale as `coef()`.
#' * `nobs()`: number of fitted transition rows.
#' * `terms()`, `formula()`: model terms and formula.
#' * `predict()`: matrix of posterior-summary linear predictors (`"lp"`) or
#'   state probabilities (`"fitted.ind"`).
#' * `summary()`: an object of class `"summary.bmostr_fit"` with posterior
#'   summaries for coefficients, hyperparameters, and MCMC diagnostics.
#' * `as.array()`: 3D numeric array `[iteration, chain, parameter]` containing
#'   derived baseline thresholds (`Intercept[y>=<label>]`), `alpha_mid`, fixed
#'   and spline slopes, baseline log-spacings (`delta[1..G]`), `non_po`
#'   coefficients, hyperparameter SDs (`sds[...]`, `sd_non_po[...]`, `sd[...]`),
#'   and random effects (`r_<group>[<level>]` / `r_<group>:<coef>[<level>]`).
#'   Accepted directly by `bayesplot::mcmc_trace()`, `mcmc_rank_overlay()`,
#'   `mcmc_areas()`, `mcmc_intervals()`, and `mcmc_pairs()`.
#' * `as.matrix()`: 2D numeric matrix `[draw, parameter]` with the same columns.
#' * `posterior::as_draws()`, `as_draws_array()`, `as_draws_matrix()`,
#'   `as_draws_df()`: corresponding `posterior` draw objects (requires the
#'   suggested `posterior` package).
#' * `bayesplot::nuts_params()`: 4-column data frame (`Chain`, `Iteration`,
#'   `Parameter`, `Value`) of post-warmup NUTS diagnostics for
#'   `bayesplot::mcmc_nuts_*()` and `bayesplot::mcmc_pairs(..., np = ...)`.
#' * `bayesplot::log_posterior()`: 3-column data frame (`Chain`, `Iteration`,
#'   `Value`) of post-warmup log-posterior (`lp__`) values for
#'   `bayesplot::mcmc_nuts_divergence()`, `mcmc_nuts_treedepth()`,
#'   `mcmc_nuts_acceptance()`, and `mcmc_nuts_stepsize()`.
#'
#' @name bmostr_fit-methods
#' @export
coef.bmostr_fit <- function(object, summary = c("median", "mean"), ...) {
  summary <- match.arg(summary)
  pub_draws <- bmostr_public_draws_theta(object)
  if (summary == "median") {
    return(apply(pub_draws, 2L, stats::median))
  }
  colMeans(pub_draws)
}

#' @rdname bmostr_fit-methods
#' @export
vcov.bmostr_fit <- function(object, ...) {
  stats::cov(bmostr_public_draws_theta(object))
}

#' @rdname bmostr_fit-methods
#' @export
nobs.bmostr_fit <- function(object, ...) {
  as.integer(object$nobs)
}

#' @rdname bmostr_fit-methods
#' @export
terms.bmostr_fit <- function(x, ...) {
  x$terms
}

#' @rdname bmostr_fit-methods
#' @export
formula.bmostr_fit <- function(x, ...) {
  x$formula
}

#' @rdname bmostr_fit-methods
#' @export
predict.bmostr_fit <- function(
  object,
  newdata = NULL,
  type = c("lp", "fitted.ind"),
  summary = c("median", "mean"),
  ...
) {
  type <- match.arg(type)
  summary <- match.arg(summary)
  theta_pub <- stats::coef(object, summary = summary)
  theta_int <- tryCatch(
    mostr_nonpo_public_to_theta(
      theta_pub,
      spec = object$nonpo_spec,
      ylevels = object$yunique
    ),
    error = function(e) {
      if (summary == "median") {
        apply(object$draws_theta, 2L, stats::median)
      } else {
        colMeans(object$draws_theta)
      }
    }
  )
  eta <- mostr_nonpo_predict_eta(object, newdata = newdata, theta = theta_int)
  if (type == "lp") {
    return(eta)
  }
  probs <- lp_to_probs(eta, ncol(eta))
  colnames(probs) <- as_state_labels(object$yunique)
  rownames(probs) <- rownames(eta)
  probs
}

#' @rdname bmostr_fit-methods
#' @export
print.bmostr_fit <- function(
  x,
  digits = max(3L, getOption("digits") - 3L),
  ...
) {
  cat("\nBayesian Markov Ordinal State Transition Model (engine = \"bmostr\")\n\n")
  if (!is.null(x$call)) {
    cat("Call:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  }
  d <- x$diagnostics
  pinfo <- markov_path_fit_info(x)
  cat(
    "Observations:", x$nobs,
    if (isTRUE(x$compressed)) paste0(" (compressed: ", x$n_compressed, ")") else "",
    " | States:", length(x$yunique),
    " | Draws:", d$n_draws,
    sprintf(" (%d chains x %d)", d$chains, d$iter_sampling),
    if (identical(x$sample_prior, "only")) " | Prior predictive only" else "",
    "\n",
    sep = ""
  )
  if (!is.null(pinfo)) {
    cat(
      "Path likelihood: ", pinfo$n_observed_transitions,
      " observed transitions | ", pinfo$n_stretches,
      " stretches (", pinfo$n_unobserved_visits, " unobserved/censored visits)\n",
      sep = ""
    )
  }
  if (!is.null(x$start_model)) {
    cat(
      "Starting-state model: states = {",
      paste(x$start_model$start_states, collapse = ", "),
      "} | start_formula = ",
      deparse1(x$start_model$formula),
      "\n",
      sep = ""
    )
  }
  cat(
    "Diagnostics: divergent = ", d$n_divergent,
    " | max_treedepth = ", d$max_treedepth_hits,
    if (is.finite(d$rhat_max)) sprintf(" | max R-hat = %.3f", d$rhat_max) else "",
    if (is.finite(d$ess_bulk_min)) sprintf(" | min bulk ESS = %.0f", d$ess_bulk_min) else "",
    "\n\n",
    sep = ""
  )
  if (is.matrix(x$draws_hyper) && ncol(x$draws_hyper) > 0L) {
    cat("Hyperparameter SDs (posterior median):\n")
    hmed <- apply(x$draws_hyper, 2L, stats::median)
    print.default(format(hmed, digits = digits), print.gap = 2L, quote = FALSE)
    cat("\n")
  }
  if (!is.null(x$draws_start)) {
    st_mat <- bmostr_assemble_start_summary_mat(x$draws_start)
    if (is.matrix(st_mat) && ncol(st_mat) > 0L) {
      cat("Starting-state parameters (posterior median):\n")
      smed <- apply(st_mat, 2L, stats::median)
      print.default(format(smed, digits = digits), print.gap = 2L, quote = FALSE)
      cat("\n")
    }
  }
  cat("Coefficients (posterior median):\n")
  print.default(format(stats::coef(x, summary = "median"), digits = digits), print.gap = 2L, quote = FALSE)
  cat("\n")
  invisible(x)
}

# Combine `draws_start` components into a single labeled `[n_draws x P_start]`
# matrix for `print()`, `summary()`, and `as.array()` / `posterior` methods.
bmostr_assemble_start_summary_mat <- function(draws_start) {
  if (!is.list(draws_start)) {
    return(NULL)
  }
  blocks <- list()
  if (is.matrix(draws_start$pi_start) && ncol(draws_start$pi_start) > 0L) {
    m <- draws_start$pi_start
    storage.mode(m) <- "double"
    levs <- colnames(m) %||% as.character(seq_len(ncol(m)))
    colnames(m) <- paste0("pi_start[", levs, "]")
    blocks[[length(blocks) + 1L]] <- m
  }
  if (is.matrix(draws_start$alpha_start) && ncol(draws_start$alpha_start) > 0L) {
    m <- draws_start$alpha_start
    storage.mode(m) <- "double"
    blocks[[length(blocks) + 1L]] <- m
  }
  if (is.matrix(draws_start$beta_start) && ncol(draws_start$beta_start) > 0L) {
    m <- draws_start$beta_start
    storage.mode(m) <- "double"
    cn <- colnames(m) %||% as.character(seq_len(ncol(m)))
    colnames(m) <- paste0("b_start[", cn, "]")
    blocks[[length(blocks) + 1L]] <- m
  }
  if (length(blocks) == 0L) {
    return(NULL)
  }
  do.call(cbind, blocks)
}

#' @rdname bmostr_fit-methods
#' @export
summary.bmostr_fit <- function(object, conf_level = 0.95, ...) {
  conf_level <- validate_conf_level(conf_level)
  alpha <- 1 - conf_level
  probs <- c(alpha / 2, 1 - alpha / 2)

  summarize_mat <- function(mat) {
    if (!is.matrix(mat) || ncol(mat) == 0L) {
      return(NULL)
    }
    med <- apply(mat, 2L, stats::median)
    mn <- colMeans(mat)
    sd_v <- apply(mat, 2L, stats::sd)
    qs <- apply(mat, 2L, stats::quantile, probs = probs, names = FALSE)
    if (!is.matrix(qs)) {
      qs <- matrix(qs, nrow = 2L)
    }
    tbl <- cbind(
      Median = med,
      Mean = mn,
      SD = sd_v,
      `Lower` = qs[1L, ],
      `Upper` = qs[2L, ]
    )
    colnames(tbl)[4L:5L] <- sprintf(
      "%.1f%%",
      c(100 * probs[1L], 100 * probs[2L])
    )
    rownames(tbl) <- colnames(mat)
    tbl
  }

  pinfo <- markov_path_fit_info(object)
  st_mat <- bmostr_assemble_start_summary_mat(object$draws_start)

  structure(
    list(
      call = object$call,
      formula = object$formula,
      non_po = object$non_po,
      nobs = object$nobs,
      n_compressed = object$n_compressed,
      compressed = object$compressed,
      n_states = length(object$yunique),
      sample_prior = object$sample_prior,
      diagnostics = object$diagnostics,
      conf_level = conf_level,
      path_info = if (!is.null(pinfo)) {
        list(
          n_observed_transitions = pinfo$n_observed_transitions,
          n_stretches = pinfo$n_stretches,
          n_unobserved_visits = pinfo$n_unobserved_visits
        )
      } else {
        NULL
      },
      start_model = if (!is.null(object$start_model)) {
        list(
          start_states = object$start_model$start_states,
          formula = object$start_model$formula
        )
      } else {
        NULL
      },
      coefficients = summarize_mat(bmostr_public_draws_theta(object)),
      hyperparameters = summarize_mat(object$draws_hyper),
      start_parameters = summarize_mat(st_mat)
    ),
    class = "summary.bmostr_fit"
  )
}

#' @rdname bmostr_fit-methods
#' @export
print.summary.bmostr_fit <- function(
  x,
  digits = max(3L, getOption("digits") - 3L),
  ...
) {
  cat("\nBayesian Markov Ordinal State Transition Model (engine = \"bmostr\")\n\n")
  if (!is.null(x$call)) {
    cat("Call:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  }
  d <- x$diagnostics
  cat(
    "Observations:", x$nobs,
    if (isTRUE(x$compressed)) paste0(" (compressed: ", x$n_compressed, ")") else "",
    " | States:", x$n_states,
    " | Draws:", d$n_draws,
    sprintf(" (%d chains x %d)", d$chains, d$iter_sampling),
    if (identical(x$sample_prior, "only")) " | Prior predictive only" else "",
    "\n",
    sep = ""
  )
  if (!is.null(x$path_info)) {
    cat(
      "Path likelihood: ", x$path_info$n_observed_transitions,
      " observed transitions | ", x$path_info$n_stretches,
      " stretches (", x$path_info$n_unobserved_visits, " unobserved/censored visits)\n",
      sep = ""
    )
  }
  if (!is.null(x$start_model)) {
    cat(
      "Starting-state model: states = {",
      paste(x$start_model$start_states, collapse = ", "),
      "} | start_formula = ",
      deparse1(x$start_model$formula),
      "\n",
      sep = ""
    )
  }
  cat(
    "Diagnostics: divergent = ", d$n_divergent,
    " | max_treedepth = ", d$max_treedepth_hits,
    if (is.finite(d$rhat_max)) sprintf(" | max R-hat = %.3f", d$rhat_max) else "",
    if (is.finite(d$ess_bulk_min)) sprintf(" | min bulk ESS = %.0f", d$ess_bulk_min) else "",
    "\n\n",
    sep = ""
  )
  if (!is.null(x$hyperparameters)) {
    cat(sprintf("Hyperparameter SDs (%.0f%% credible intervals):\n", 100 * x$conf_level))
    print(round(x$hyperparameters, digits = digits))
    cat("\n")
  }
  if (!is.null(x$start_parameters)) {
    cat(sprintf("Starting-state parameters (%.0f%% credible intervals):\n", 100 * x$conf_level))
    print(round(x$start_parameters, digits = digits))
    cat("\n")
  }
  cat(sprintf("Coefficients (%.0f%% credible intervals):\n", 100 * x$conf_level))
  print(round(x$coefficients, digits = digits))
  cat("\n")
  invisible(x)
}

# =============================================================================
# Fast C++ Posterior SOPs & Gauss-Hermite RE Marginalization
# =============================================================================

# Golub-Welsch tridiagonal eigendecomposition for standard normal Z ~ N(0, 1).
# Exact with zero external dependencies.
bmostr_gh_std_normal <- function(n_nodes = 9L) {
  n_nodes <- as.integer(n_nodes)
  if (n_nodes <= 1L) {
    return(list(nodes = 0.0, weights = 1.0))
  }
  i <- seq_len(n_nodes - 1L)
  off <- sqrt(i / 2)
  J <- matrix(0.0, nrow = n_nodes, ncol = n_nodes)
  J[cbind(i, i + 1L)] <- off
  J[cbind(i + 1L, i)] <- off
  eig <- eigen(J, symmetric = TRUE)
  ord <- order(eig$values)
  list(
    nodes = as.double(sqrt(2) * eig$values[ord]),
    weights = as.double((eig$vectors[1L, ord])^2)
  )
}

# Return all grouping variable names used in a `bmostr_fit`'s random effects.
bmostr_re_group_vars <- function(model) {
  if (!inherits(model, "bmostr_fit") || !isTRUE(model$re_spec$has_re)) {
    return(character(0))
  }
  model$re_spec$group_vars %||% character(0)
}

# Resolve `re_mode` (`"fitted"` vs `"marginal"`) for a `bmostr_fit` from
# `include_re`, `include_re_supplied`, and optional `re_mode` passed in `...`.
bmostr_resolve_re_mode <- function(
  model,
  include_re = FALSE,
  include_re_supplied = FALSE,
  dots = list()
) {
  re_mode_arg <- dots$re_mode
  if (!inherits(model, "bmostr_fit")) {
    if (!is.null(re_mode_arg)) {
      mostr_abort("`re_mode` is only available for `engine = \"bmostr\"` models.")
    }
    return(NULL)
  }
  if (!is.null(re_mode_arg)) {
    re_mode <- match.arg(re_mode_arg, c("fitted", "marginal"))
    if (isTRUE(include_re_supplied)) {
      if (isTRUE(include_re) && identical(re_mode, "marginal")) {
        mostr_abort("Cannot combine `include_re = TRUE` with `re_mode = \"marginal\"`.")
      }
      if (!isTRUE(include_re) && identical(re_mode, "fitted")) {
        mostr_abort("Cannot combine `include_re = FALSE` with `re_mode = \"fitted\"`.")
      }
    }
    return(re_mode)
  }
  if (isTRUE(include_re_supplied)) {
    return(if (isTRUE(include_re)) "fitted" else "marginal")
  }
  # Default for `bmostr_fit`: use fitted RE draws for seen levels and
  # automatically GH-marginalize unseen levels.
  "fitted"
}

# Variables that SOP prediction changes along a trajectory: the visit time, the
# gap since the previous visit, and the previous state(s). A random slope on any
# of them takes a new value at every visit or for every origin state.
bmostr_re_dynamic_vars <- function(settings) {
  unique(as.character(c(
    settings$time_var,
    settings$gap_var,
    settings$p_var,
    settings$p2_var
  )))
}

# Classify every prediction row and RE term into fitted-draw vs GH-marginalized.
# Never silently sets b_i = 0: any unseen level (or nuisance RE under
# `re_mode = "marginal"`) is integrated out via Gauss-Hermite quadrature.
#
# A term is "dynamic" when its slope uses a variable in `dyn_vars` (see
# `bmostr_re_dynamic_vars()`): its slope must then be evaluated on each visit's
# design rows, not on the supplied prediction row, because the Stan likelihood
# evaluates it row by row. Freezing it at the prediction row's value gave SOPs
# off by up to 0.05 for `(1 + time || center)`. Marginalized dynamic terms
# cannot be folded into the single combined SD of the static terms (their
# contribution to the linear predictor is no longer the same scalar at every
# visit), so they are flagged in `marg_dyn` and get their own quadrature
# dimension; `w_marg` holds the static marginalized terms only. With the
# default `dyn_vars = character(0)` every term is static, which is exact when
# each row is predicted on its own (one-step predictions).
bmostr_classify_re_profiles <- function(
  model,
  newdata,
  draw_indices,
  re_mode = c("fitted", "marginal"),
  cond_vars = character(0),
  dyn_vars = character(0)
) {
  re_mode <- match.arg(re_mode)
  n_rows <- nrow(newdata)
  n_draws <- length(draw_indices)

  if (!isTRUE(model$re_spec$has_re)) {
    return(list(
      has_re = FALSE,
      fitted_offset = NULL,
      w_marg = matrix(0.0, nrow = n_rows, ncol = 0L),
      marg_dyn = matrix(FALSE, nrow = n_rows, ncol = 0L),
      re_sd_sub = matrix(0.0, nrow = n_draws, ncol = 0L),
      seen_cols_info = list()
    ))
  }

  terms <- model$re_spec$terms
  n_re <- length(terms)
  cond_vars <- as.character(cond_vars %||% character(0))
  dyn_vars <- as.character(dyn_vars %||% character(0))

  # w_marg[i, r] = (slope_{i,r})^2 when static RE term r is marginalized for
  # row i, else 0.
  w_marg <- matrix(0.0, nrow = n_rows, ncol = n_re)
  # marg_dyn[i, r] = TRUE when dynamic RE term r is marginalized for row i.
  marg_dyn <- matrix(FALSE, nrow = n_rows, ncol = n_re)
  # Per-term classification for seen REs.
  term_info <- vector("list", n_re)

  for (r in seq_len(n_re)) {
    tm <- terms[[r]]
    keys <- bmostr_re_group_keys(newdata, tm$group_vars)
    matched <- match(keys, tm$levels)
    is_seen <- !is.na(matched)
    is_cond <- length(cond_vars) > 0L && all(tm$group_vars %in% cond_vars)
    use_fitted <- is_seen & (identical(re_mode, "fitted") || is_cond)

    slope_vars <- if (!isTRUE(tm$is_intercept) && !is.null(tm$slope_spec$terms)) {
      all.vars(tm$slope_spec$terms)
    } else {
      character(0)
    }
    dynamic <- any(slope_vars %in% dyn_vars)

    slope_vals <- bmostr_eval_re_slope(tm, newdata)
    if (dynamic) {
      marg_dyn[!use_fitted, r] <- TRUE
    } else {
      w_marg[!use_fitted, r] <- slope_vals[!use_fitted]^2
    }

    term_info[[r]] <- list(
      label = tm$label,
      matched = matched,
      use_fitted = use_fitted,
      slope_vals = slope_vals,
      dynamic = dynamic,
      levels = tm$levels
    )
  }

  re_sd_sub <- model$draws_re_sd[draw_indices, , drop = FALSE]
  storage.mode(re_sd_sub) <- "double"

  list(
    has_re = TRUE,
    term_info = term_info,
    w_marg = w_marg,
    marg_dyn = marg_dyn,
    re_sd_sub = re_sd_sub
  )
}

# Dynamic RE terms that are marginalized for at least one of `rows`.
bmostr_re_dyn_marg_terms <- function(re_cls, rows) {
  if (!isTRUE(re_cls$has_re) || ncol(re_cls$marg_dyn) == 0L) {
    return(integer())
  }
  which(colSums(re_cls$marg_dyn[rows, , drop = FALSE]) > 0)
}

# Tensor-product Gauss-Hermite grid over the standard normal variables of the
# marginalized random effects: one dimension for the combined static terms
# (when `has_static`) and one per marginalized dynamic term. Returns `z`
# (`[n_nodes x (1 + n_dyn)]`, column 1 = static variable, 0 when absent) and
# `w` (weights summing to 1).
bmostr_re_quad_grid <- function(n_gh, has_static, n_dyn) {
  n_dim <- as.integer(isTRUE(has_static)) + as.integer(n_dyn)
  if (n_dim == 0L) {
    return(list(z = matrix(0.0, nrow = 1L, ncol = 1L + n_dyn), w = 1.0))
  }
  # Each dimension multiplies the work by `n_gh` (a full SOP recursion per
  # node); four dimensions would be 6561 recursions per posterior draw.
  if (n_dim > 3L) {
    mostr_abort(
      "Integrating out these random effects needs a ", n_dim, "-dimensional ",
      "quadrature: each random slope on the time variable or the previous ",
      "state takes a new value at every visit, so it cannot be combined with ",
      "the other random effects and needs its own dimension. At most 3 are ",
      "supported. Predict for grouping levels seen in the fit with ",
      "`re_mode = \"fitted\"` (`include_re = TRUE`), or refit with fewer such ",
      "random slopes."
    )
  }
  gh <- bmostr_gh_std_normal(n_gh)
  n_q <- length(gh$nodes)
  idx <- as.matrix(expand.grid(rep(list(seq_len(n_q)), n_dim)))
  z_dims <- matrix(gh$nodes[idx], nrow = nrow(idx))
  w <- apply(matrix(gh$weights[idx], nrow = nrow(idx)), 1L, prod)
  z <- if (isTRUE(has_static)) {
    z_dims
  } else {
    cbind(0.0, z_dims)
  }
  list(z = z, w = as.double(w))
}

# Design rows of every visit of a first-order SOP recursion, built exactly as
# `compile_sop_nonpo_plan()` builds them: `init` (visit 1, one row per
# profile), `mix` (visit 1 of missing-start profiles, one row per candidate
# start state, state inner) and `trans` (visits 2..T, origins outer, profiles
# inner). `*_prof` maps each row to its profile in `newdata_u`.
bmostr_sop_visit_frames <- function(
  model,
  newdata_u,
  times,
  settings,
  time_info,
  mix_spec = NULL
) {
  nd <- if (!is.null(mix_spec)) mix_spec$newdata_u_safe else newdata_u
  U <- nrow(nd)
  T_len <- length(times)
  ylevel_names <- as_state_labels(settings$y_levels)
  absorb_idx <- which(ylevel_names %in% as_state_labels(settings$absorb))
  non_absorb_idx <- setdiff(seq_along(ylevel_names), absorb_idx)
  O <- length(non_absorb_idx)

  init <- assign_sop_visit(nd, settings, times, 1L, time_info)
  mix <- NULL
  mix_prof <- integer()
  if (!is.null(mix_spec)) {
    mix_rows <- prepare_prediction_rows(model, mix_spec$mix_rows_base, settings)
    mix <- assign_sop_visit(mix_rows, settings, times, 1L, time_info)
    mix_prof <- rep(as.integer(mix_spec$miss_u_idx), each = mix_spec$S)
  }
  trans <- vector("list", max(0L, T_len - 1L))
  if (T_len >= 2L) {
    p_var <- settings$p_var
    edata_base <- nd[rep(seq_len(U), times = O), , drop = FALSE]
    edata_base[[p_var]] <- make_previous_state_column(
      states = ylevel_names[non_absorb_idx],
      prototype = nd[[p_var]],
      n = U,
      p_var = p_var
    )
    for (it in 2L:T_len) {
      trans[[it - 1L]] <- assign_sop_visit(edata_base, settings, times, it, time_info)
    }
  }
  list(
    nd = nd,
    init = init,
    init_prof = seq_len(U),
    mix = mix,
    mix_prof = mix_prof,
    trans = trans,
    trans_prof = rep(seq_len(U), times = O)
  )
}

# Random-effect contributions on one design frame `frame` whose rows belong to
# profiles `prof` (indices into the rows classified in `re_cls`):
#   off  `[D x n]` fitted-RE offset, slopes evaluated on `frame`;
#   dyn  `[n x length(dyn_terms)]` slope of each marginalized dynamic term
#        (0 where that term uses its fitted draws).
# Static terms reuse the slope of the prediction row: their slope variables are
# the same on every frame.
bmostr_re_frame_values <- function(model, re_cls, frame, prof, draw_indices, dyn_terms) {
  n <- length(prof)
  D <- length(draw_indices)
  off <- matrix(0.0, nrow = D, ncol = n)
  dyn <- matrix(0.0, nrow = n, ncol = length(dyn_terms))
  if (!isTRUE(re_cls$has_re)) {
    return(list(off = off, dyn = dyn))
  }
  for (r in seq_along(re_cls$term_info)) {
    ti <- re_cls$term_info[[r]]
    uf <- ti$use_fitted[prof]
    md <- re_cls$marg_dyn[prof, r]
    if (!any(uf) && !any(md)) {
      next
    }
    sv <- if (isTRUE(ti$dynamic)) {
      bmostr_eval_re_slope(model$re_spec$terms[[r]], frame)
    } else {
      ti$slope_vals[prof]
    }
    if (any(uf)) {
      idx <- which(uf)
      re_mat <- model$draws_re[[ti$label]][draw_indices, ti$matched[prof[idx]], drop = FALSE]
      off[, idx] <- off[, idx] + sweep(re_mat, 2L, sv[idx], "*")
    }
    j <- match(r, dyn_terms)
    if (!is.na(j) && any(md)) {
      dyn[md, j] <- sv[md]
    }
  }
  list(off = off, dyn = dyn)
}

# Record-updated starting-state weights (`re_mode = "fitted"` on the stored
# cohort) add one RE offset per patient to every step of the patient's observed
# record in compiled code. A fitted random slope on time or the previous state
# changes along that record, so the weights would be wrong; refuse instead.
bmostr_check_dynamic_start_offsets <- function(re_cls, miss_rows, mode, re_mode) {
  if (!isTRUE(re_cls$has_re) || length(miss_rows) == 0L ||
    !identical(mode, "updated") || !identical(re_mode, "fitted")) {
    return(invisible(NULL))
  }
  for (ti in re_cls$term_info) {
    if (isTRUE(ti$dynamic) && any(ti$use_fitted[miss_rows])) {
      mostr_abort(
        "Cannot predict for stored patients with a missing starting state ",
        "from their fitted random effect `", ti$label, "`: its slope changes ",
        "along each patient's record, and the starting-state weights updated ",
        "from that record assume one offset per patient. Use ",
        "`re_mode = \"marginal\"` (`include_re = FALSE`) or supply `newdata`."
      )
    }
  }
  invisible(NULL)
}

# Build sparse seen-RE augmentation columns and matching posterior draws for a
# subset of rows `row_idx`, on every design frame of `frames` (from
# `bmostr_sop_visit_frames()`, with `*_prof` indexing into `row_idx`). Fitted
# terms give one column per (term, level) with its draws in `B_re`; each
# marginalized dynamic term in `dyn_terms` gives one more column whose `B_re`
# row (`dyn_pos`) is a placeholder the caller fills with node * SD.
bmostr_build_seen_re_aug <- function(model, re_cls, row_idx, draw_indices, frames, dyn_terms = integer()) {
  n_draws <- length(draw_indices)
  has_mix <- !is.null(frames$mix)
  frame_list <- c(list(frames$init), if (has_mix) list(frames$mix), frames$trans)
  prof_list <- c(
    list(frames$init_prof),
    if (has_mix) list(frames$mix_prof),
    rep(list(frames$trans_prof), length(frames$trans))
  )
  n_f <- length(frame_list)
  x_cols <- rep(list(list()), n_f)
  b_rows <- list()
  dyn_pos <- integer()

  if (isTRUE(re_cls$has_re)) {
    for (r in seq_along(re_cls$term_info)) {
      ti <- re_cls$term_info[[r]]
      uf <- ti$use_fitted[row_idx]
      j_dyn <- match(r, dyn_terms)
      if (!any(uf) && is.na(j_dyn)) {
        next
      }
      sv_f <- lapply(seq_len(n_f), function(f) {
        if (isTRUE(ti$dynamic)) {
          bmostr_eval_re_slope(model$re_spec$terms[[r]], frame_list[[f]])
        } else {
          ti$slope_vals[row_idx][prof_list[[f]]]
        }
      })
      if (any(uf)) {
        m_sub <- ti$matched[row_idx]
        u_levs <- sort(unique(m_sub[uf]))
        re_mat <- model$draws_re[[ti$label]][draw_indices, u_levs, drop = FALSE]
        for (k in seq_along(u_levs)) {
          hit_u <- uf & (m_sub == u_levs[k])
          for (f in seq_len(n_f)) {
            hit <- hit_u[prof_list[[f]]]
            col_v <- numeric(length(hit))
            col_v[hit] <- sv_f[[f]][hit]
            x_cols[[f]][[length(x_cols[[f]]) + 1L]] <- col_v
          }
          b_rows[[length(b_rows) + 1L]] <- as.double(re_mat[, k])
        }
      }
      if (!is.na(j_dyn)) {
        md <- re_cls$marg_dyn[row_idx, r]
        for (f in seq_len(n_f)) {
          hit <- md[prof_list[[f]]]
          col_v <- numeric(length(hit))
          col_v[hit] <- sv_f[[f]][hit]
          x_cols[[f]][[length(x_cols[[f]]) + 1L]] <- col_v
        }
        b_rows[[length(b_rows) + 1L]] <- rep(0.0, n_draws)
        dyn_pos <- c(dyn_pos, length(b_rows))
      }
    }
  }

  to_mat <- function(cols, n) {
    if (length(cols) == 0L) {
      return(matrix(numeric(0), nrow = n, ncol = 0L))
    }
    m <- do.call(cbind, cols)
    storage.mode(m) <- "double"
    m
  }
  X_f <- lapply(seq_len(n_f), function(f) to_mat(x_cols[[f]], length(prof_list[[f]])))
  B_re <- if (length(b_rows) == 0L) {
    matrix(numeric(0), nrow = 0L, ncol = n_draws)
  } else {
    m <- do.call(rbind, b_rows)
    storage.mode(m) <- "double"
    m
  }
  list(
    X_init = X_f[[1L]],
    X_mix = if (has_mix) X_f[[2L]] else NULL,
    X_trans = X_f[(1L + as.integer(has_mix) + seq_along(frames$trans))],
    B_re = B_re,
    dyn_pos = dyn_pos
  )
}

# Augment a compiled `plan_npo` with RE columns built per design frame by
# `bmostr_build_seen_re_aug()` (`aug_re`), and `theta_draws` (`[P_tot x D]`)
# with its `B_re` (`[L x D]`). Returns the theta rows of the dynamic-term
# placeholders in `dyn_theta_rows`.
bmostr_augment_plan_and_theta <- function(plan, aug_re, theta_draws) {
  B_re <- aug_re$B_re
  L <- nrow(B_re)
  p_loc <- ncol(plan$X_loc_init)
  if (L == 0L) {
    return(list(plan = plan, theta_draws = theta_draws, dyn_theta_rows = integer()))
  }

  plan2 <- plan
  plan2$X_loc_init <- cbind(plan$X_loc_init, aug_re$X_init)
  if (length(plan$miss_u_idx) > 0L && nrow(plan$X_loc_init_mix) > 0L) {
    plan2$X_loc_init_mix <- cbind(plan$X_loc_init_mix, aug_re$X_mix)
  }
  if (length(plan$X_loc_trans) > 0L) {
    # Visits 2..T stack origins outer, profiles inner (`O * U` rows); the RE
    # columns were evaluated on these same rows, so time and previous-state
    # slopes take each visit's and origin's value.
    plan2$X_loc_trans <- Map(cbind, plan$X_loc_trans, aug_re$X_trans)
  }

  # Insert B_re immediately after beta (1 + p_loc) inside theta = [alpha, beta, delta, gamma].
  P_tot <- nrow(theta_draws)
  top <- theta_draws[seq_len(1L + p_loc), , drop = FALSE]
  bot <- if (P_tot > 1L + p_loc) {
    theta_draws[(1L + p_loc + 1L):P_tot, , drop = FALSE]
  } else {
    matrix(numeric(0), nrow = 0L, ncol = ncol(theta_draws))
  }
  theta2 <- rbind(top, B_re, bot)
  storage.mode(theta2) <- "double"

  list(
    plan = plan2,
    theta_draws = theta2,
    dyn_theta_rows = 1L + p_loc + as.integer(aug_re$dyn_pos)
  )
}

# Pure-R exact posterior SOP draw evaluator for `bmostr_fit` (used when
# `options(mostr.fast_path = FALSE)` or for second-order `p2_var` models, and
# serves as the exact parity reference against the compiled C++ path).
bmostr_predict_sops_r <- function(
  model,
  newdata,
  times,
  settings,
  draw_indices,
  re_mode = "fitted",
  cond_vars = character(0),
  n_gh = 9L,
  start_context = NULL,
  orig_row_idx = NULL
) {
  newdata <- prepare_prediction_rows(model, newdata, settings)
  time_res <- resolve_sop_times(
    model,
    newdata,
    times,
    settings$time_var,
    default = "unique"
  )
  resolved_times <- time_res$times
  time_info <- time_res$time_info

  n_pat <- nrow(newdata)
  n_times <- length(resolved_times)
  ylevel_names <- as_state_labels(settings$y_levels)
  K <- length(ylevel_names)
  absorb_idx <- which(ylevel_names %in% as_state_labels(settings$absorb))
  non_absorb_idx <- setdiff(seq_len(K), absorb_idx)
  O <- length(non_absorb_idx)
  D <- length(draw_indices)
  spec <- model$nonpo_spec

  re_cls <- bmostr_classify_re_profiles(
    model = model,
    newdata = newdata,
    draw_indices = draw_indices,
    re_mode = re_mode,
    cond_vars = cond_vars,
    dyn_vars = bmostr_re_dynamic_vars(settings)
  )
  dyn_terms <- bmostr_re_dyn_marg_terms(re_cls, seq_len(n_pat))

  # Fitted-RE offset [D x n_pat] on the prediction rows (used only for the
  # starting-state weights) and SD [D x n_pat] of the combined static
  # marginalized terms.
  re_fit_off <- bmostr_re_frame_values(
    model, re_cls, newdata, seq_len(n_pat), draw_indices, integer()
  )$off
  sigma_marg <- matrix(0.0, nrow = D, ncol = n_pat)
  if (isTRUE(re_cls$has_re) && any(re_cls$w_marg > 0)) {
    # re_sd_sub^2 is [D x n_re], t(w_marg) is [n_re x n_pat]; pmax() drops
    # matrix dims in R so preserve [D x n_pat] explicitly.
    var_m <- (re_cls$re_sd_sub^2) %*% t(re_cls$w_marg)
    sigma_marg <- matrix(sqrt(pmax(0.0, as.double(var_m))), nrow = D, ncol = n_pat)
  }
  quad <- bmostr_re_quad_grid(
    n_gh,
    has_static = any(sigma_marg > 0),
    n_dyn = length(dyn_terms)
  )
  sd_dyn <- re_cls$re_sd_sub[, dyn_terms, drop = FALSE]
  theta_sub <- model$draws_theta[draw_indices, , drop = FALSE]

  # Linear-predictor shift of the rows of one design frame (`v` from
  # `bmostr_re_frame_values()`, rows belonging to profiles `prof`) for draw `d`
  # at quadrature node `q`: fitted REs with slopes evaluated on the frame, plus
  # the static and dynamic marginalized REs at the node.
  frame_shift <- function(v, prof, d, q) {
    s <- v$off[d, ] + quad$z[q, 1L] * sigma_marg[d, prof]
    if (length(dyn_terms) > 0L) {
      s <- s + as.double(v$dyn %*% (quad$z[q, -1L] * sd_dyn[d, ]))
    }
    s
  }

  # Pre-evaluate design matrices for Visit 1 and Visits 2..T (first-order) or
  # handle second-order cleanly.
  second_order <- !is.null(settings$p2_var)
  p_var <- settings$p_var
  p2_var <- settings$p2_var

  if (!second_order) {
    mix_spec <- markov_prepare_mixed_start_u(
      model = model,
      newdata_u = newdata,
      settings = settings,
      start_context = start_context,
      orig_row_idx = orig_row_idx
    )
    frames <- bmostr_sop_visit_frames(
      model = model,
      newdata_u = newdata,
      times = resolved_times,
      settings = settings,
      time_info = time_info,
      mix_spec = mix_spec
    )
    des1_mix <- NULL
    v_mix <- NULL
    p0_w <- NULL
    if (!is.null(mix_spec)) {
      des1_mix <- mostr_nonpo_eval_design(model, frames$mix)
      v_mix <- bmostr_re_frame_values(
        model, re_cls, frames$mix, frames$mix_prof, draw_indices, dyn_terms
      )
      bmostr_check_dynamic_start_offsets(re_cls, mix_spec$miss_u_idx, mix_spec$mode, re_mode)
      re_off_miss <- if (isTRUE(re_cls$has_re)) {
        t(re_fit_off[, mix_spec$miss_u_idx, drop = FALSE])
      } else {
        NULL
      }
      p0_w <- bmostr_resolve_mixed_p0_weights(
        model = model,
        miss_rows_df = newdata[mix_spec$miss_u_idx, , drop = FALSE],
        draw_indices = draw_indices,
        mode = mix_spec$mode,
        re_mode = re_mode,
        id_var = settings$id_var,
        re_offsets = re_off_miss,
        n_threads = 1L
      )
    }

    des1 <- mostr_nonpo_eval_design(model, frames$init)
    v1 <- bmostr_re_frame_values(
      model, re_cls, frames$init, frames$init_prof, draw_indices, dyn_terms
    )
    des_trans <- lapply(frames$trans, function(fr) mostr_nonpo_eval_design(model, fr))
    v_trans <- lapply(frames$trans, function(fr) {
      bmostr_re_frame_values(model, re_cls, fr, frames$trans_prof, draw_indices, dyn_terms)
    })

    P_out <- array(
      0.0,
      dim = c(D, n_pat, n_times, K),
      dimnames = list(draw_indices, rownames(newdata), resolved_times, ylevel_names)
    )

    for (d in seq_len(D)) {
      th <- as.double(theta_sub[d, ])
      acc <- array(0.0, dim = c(n_pat, n_times, K))

      for (q in seq_along(quad$w)) {
        eta1 <- mostr_nonpo_eval_eta(spec, des1$X_loc, des1$Z_npo, th)
        eta1 <- sweep(eta1, 1L, frame_shift(v1, frames$init_prof, d, q), "+")
        S <- lp_to_probs(eta1, spec$M)
        if (!is.null(mix_spec)) {
          miss_u <- mix_spec$miss_u_idx
          S_st <- mix_spec$S
          shift_mix <- frame_shift(v_mix, frames$mix_prof, d, q)
          eta1_mix <- mostr_nonpo_eval_eta(spec, des1_mix$X_loc, des1_mix$Z_npo, th)
          eta1_mix <- sweep(eta1_mix, 1L, shift_mix, "+")
          P_mix <- lp_to_probs(eta1_mix, spec$M)
          for (ui in seq_along(miss_u)) {
            rows_u <- ((ui - 1L) * S_st + 1L):(ui * S_st)
            S[miss_u[ui], ] <- as.numeric(crossprod(p0_w[rows_u, d], P_mix[rows_u, , drop = FALSE]))
          }
        }
        acc[, 1L, ] <- acc[, 1L, ] + quad$w[q] * S

        if (n_times >= 2L) {
          for (it in 2L:n_times) {
            des_t <- des_trans[[it - 1L]]
            shift_trans <- frame_shift(v_trans[[it - 1L]], frames$trans_prof, d, q)
            eta_t <- mostr_nonpo_eval_eta(spec, des_t$X_loc, des_t$Z_npo, th)
            eta_t <- sweep(eta_t, 1L, shift_trans, "+")
            Pr <- lp_to_probs(eta_t, spec$M)
            S_next <- matrix(0.0, nrow = n_pat, ncol = K)
            if (length(absorb_idx) > 0L) {
              S_next[, absorb_idx] <- S[, absorb_idx, drop = FALSE]
            }
            for (o in seq_len(O)) {
              rows_o <- ((o - 1L) * n_pat + 1L):(o * n_pat)
              S_next <- S_next + Pr[rows_o, , drop = FALSE] * S[, non_absorb_idx[o]]
            }
            S <- S_next
            acc[, it, ] <- acc[, it, ] + quad$w[q] * S
          }
        }
      }
      P_out[d, , , ] <- acc
    }
    return(P_out)
  }

  # Second-order Markov recursion with posterior draws & GH marginalization.
  P_out <- array(
    0.0,
    dim = c(D, n_pat, n_times, K),
    dimnames = list(draw_indices, rownames(newdata), resolved_times, ylevel_names)
  )
  pat_prof <- seq_len(n_pat)
  d1 <- assign_sop_visit(newdata, settings, resolved_times, 1L, time_info)
  des1 <- mostr_nonpo_eval_design(model, d1)
  v1 <- bmostr_re_frame_values(model, re_cls, d1, pat_prof, draw_indices, dyn_terms)
  orig_p1_idx <- match(as_state_labels(newdata[[p_var]]), ylevel_names)

  # Design and RE values for every (visit, prev2, prev1) once, outside the
  # draw and node loops; random slopes on either previous state or on time
  # are evaluated on these rows.
  pair_frames <- vector("list", max(0L, n_times - 1L))
  if (n_times >= 2L) {
    for (it in 2L:n_times) {
      pair_frames[[it - 1L]] <- lapply(non_absorb_idx, function(s2) {
        lapply(non_absorb_idx, function(s1) {
          ed <- assign_sop_visit(newdata, settings, resolved_times, it, time_info)
          ed[[p_var]] <- make_previous_state_column(ylevel_names[s1], newdata[[p_var]], n_pat, p_var)
          ed[[p2_var]] <- make_previous_state_column(ylevel_names[s2], newdata[[p2_var]], n_pat, p2_var)
          list(
            des = mostr_nonpo_eval_design(model, ed),
            v = bmostr_re_frame_values(model, re_cls, ed, pat_prof, draw_indices, dyn_terms)
          )
        })
      })
    }
  }

  for (d in seq_len(D)) {
    th <- as.double(theta_sub[d, ])
    acc <- array(0.0, dim = c(n_pat, n_times, K))

    for (q in seq_along(quad$w)) {
      eta1 <- sweep(
        mostr_nonpo_eval_eta(spec, des1$X_loc, des1$Z_npo, th),
        1L,
        frame_shift(v1, pat_prof, d, q),
        "+"
      )
      P1 <- lp_to_probs(eta1, spec$M)
      acc[, 1L, ] <- acc[, 1L, ] + quad$w[q] * P1

      # Joint distribution over (prev2, prev1): [n_pat, K, K]
      J2 <- array(0.0, dim = c(n_pat, K, K))
      for (i in seq_len(n_pat)) {
        J2[i, orig_p1_idx[i], ] <- P1[i, ]
      }

      if (n_times >= 2L) {
        for (it in 2L:n_times) {
          J_next <- array(0.0, dim = c(n_pat, K, K))
          if (length(absorb_idx) > 0L) {
            for (a in absorb_idx) {
              J_next[, a, a] <- apply(J2[, , a, drop = FALSE], 1L, sum)
            }
          }
          for (i2 in seq_along(non_absorb_idx)) {
            s2 <- non_absorb_idx[i2]
            for (i1 in seq_along(non_absorb_idx)) {
              s1 <- non_absorb_idx[i1]
              w_pair <- J2[, s2, s1]
              if (all(w_pair == 0)) next
              pf <- pair_frames[[it - 1L]][[i2]][[i1]]
              eta_p <- sweep(
                mostr_nonpo_eval_eta(spec, pf$des$X_loc, pf$des$Z_npo, th),
                1L,
                frame_shift(pf$v, pat_prof, d, q),
                "+"
              )
              Pp <- lp_to_probs(eta_p, spec$M)
              for (k in seq_len(K)) {
                J_next[, s1, k] <- J_next[, s1, k] + w_pair * Pp[, k]
              }
            }
          }
          J2 <- J_next
          marg_t <- apply(J2, c(1L, 3L), sum)
          acc[, it, ] <- acc[, it, ] + quad$w[q] * marg_t
        }
      }
    }
    P_out[d, , , ] <- acc
  }
  P_out
}

# Fast compiled OpenMP C++ posterior SOP draw evaluator for `bmostr_fit`.
# Feeds posterior draws directly into `cpp_run_sop_nonpo_batch()` with automatic
# 9-point Gauss-Hermite marginalization for unseen/nuisance REs and exact parity
# with `bmostr_predict_sops_r()` when `options(mostr.fast_path = FALSE)`.
bmostr_predict_sops_draws <- function(
  model,
  newdata,
  times,
  settings,
  draw_indices,
  re_mode = "fitted",
  cond_vars = character(0),
  n_gh = 9L,
  n_threads = mostr_resolve_threads(use_option = TRUE),
  start_context = NULL,
  orig_row_idx = NULL
) {
  stop_absorbing_start(newdata, settings, source = "rows")
  newdata <- prepare_prediction_rows(model, newdata, settings)

  if (!mostr_use_fast_path() || !is.null(settings$p2_var)) {
    return(bmostr_predict_sops_r(
      model = model,
      newdata = newdata,
      times = times,
      settings = settings,
      draw_indices = draw_indices,
      re_mode = re_mode,
      cond_vars = cond_vars,
      n_gh = n_gh,
      start_context = start_context,
      orig_row_idx = orig_row_idx
    ))
  }

  time_res <- resolve_sop_times(
    model,
    newdata,
    times,
    settings$time_var,
    default = "unique"
  )
  resolved_times <- time_res$times
  n_pat <- nrow(newdata)
  n_times <- length(resolved_times)
  ylevel_names <- as_state_labels(settings$y_levels)
  K <- length(ylevel_names)
  D <- length(draw_indices)

  theta_mat_base <- t(model$draws_theta[draw_indices, , drop = FALSE])
  storage.mode(theta_mat_base) <- "double"

  re_cls <- bmostr_classify_re_profiles(
    model = model,
    newdata = newdata,
    draw_indices = draw_indices,
    re_mode = re_mode,
    cond_vars = cond_vars,
    dyn_vars = bmostr_re_dynamic_vars(settings)
  )

  # Partition rows by exact marginal-RE variance signature `w_marg[i, ]` (static
  # terms only) so all profiles in a partition share the exact same scalar GH SD
  # `sigma_d` per draw. Marginalized dynamic terms get their own quadrature
  # dimension through extra plan columns instead.
  if (!isTRUE(re_cls$has_re)) {
    part_ids <- rep.int(1L, n_pat)
    u_parts <- list(seq_len(n_pat))
    w_marg_parts <- list(numeric(0))
  } else {
    sig_keys <- apply(re_cls$w_marg, 1L, function(v) paste(sprintf("%.12g", v), collapse = "|"))
    u_keys <- unique(sig_keys)
    part_ids <- match(sig_keys, u_keys)
    u_parts <- lapply(seq_along(u_keys), function(p) which(part_ids == p))
    w_marg_parts <- lapply(u_parts, function(idx) as.double(re_cls$w_marg[idx[1L], ]))
  }

  P_out <- array(
    0.0,
    dim = c(D, n_pat, n_times, K),
    dimnames = list(draw_indices, rownames(newdata), resolved_times, ylevel_names)
  )

  # Cap seen-RE augmentation columns per C++ batch call to keep memory small
  # even for high-cardinality `(1 | id)` models.
  max_chunk_rows <- 64L

  for (p in seq_along(u_parts)) {
    rows_p <- u_parts[[p]]
    wm_p <- w_marg_parts[[p]]
    sigma_d <- if (length(wm_p) > 0L && any(wm_p > 0)) {
      sqrt(pmax(0.0, as.double((re_cls$re_sd_sub^2) %*% wm_p)))
    } else {
      rep(0.0, D)
    }
    use_gh_static <- any(sigma_d > 0)

    # Split into row chunks only when unique seen RE levels would create >
    # max_chunk_rows extra columns (e.g. `(1 | id)`), avoiding unnecessary
    # splitting for low-cardinality grouping factors such as `(1 | center)`.
    n_seen_cols_p <- if (isTRUE(re_cls$has_re)) {
      sum(vapply(
        re_cls$term_info,
        function(ti) {
          uf <- ti$use_fitted[rows_p]
          if (!any(uf)) 0L else length(unique(ti$matched[rows_p][uf]))
        },
        integer(1)
      ))
    } else {
      0L
    }
    sub_chunks <- if (n_seen_cols_p > max_chunk_rows && length(rows_p) > max_chunk_rows) {
      split(rows_p, ceiling(seq_along(rows_p) / max_chunk_rows))
    } else {
      list(rows_p)
    }

    for (chunk_rows in sub_chunks) {
      nd_sub <- newdata[chunk_rows, , drop = FALSE]
      n_sub <- nrow(nd_sub)
      chunk_orig_idx <- if (!is.null(orig_row_idx)) orig_row_idx[chunk_rows] else chunk_rows
      mix_sub <- markov_prepare_mixed_start_u(
        model = model,
        newdata_u = nd_sub,
        settings = settings,
        start_context = start_context,
        orig_row_idx = chunk_orig_idx
      )
      plan_sub <- compile_sop_nonpo_plan(
        model = model,
        newdata_u = nd_sub,
        times = resolved_times,
        settings = settings,
        profile_counts = rep.int(1L, n_sub),
        rows_prepared = TRUE,
        mix_spec = mix_sub
      )
      if (is.null(plan_sub)) {
        P_sub <- bmostr_predict_sops_r(
          model = model,
          newdata = nd_sub,
          times = resolved_times,
          settings = settings,
          draw_indices = draw_indices,
          re_mode = re_mode,
          cond_vars = cond_vars,
          n_gh = n_gh,
          start_context = start_context,
          orig_row_idx = chunk_orig_idx
        )
        P_out[, chunk_rows, , ] <- P_sub
        next
      }

      p0_sub <- matrix(numeric(0), nrow = 0L, ncol = 0L)
      if (!is.null(mix_sub)) {
        bmostr_check_dynamic_start_offsets(
          re_cls,
          chunk_rows[mix_sub$miss_u_idx],
          mix_sub$mode,
          re_mode
        )
        re_off_sub <- NULL
        if (isTRUE(re_cls$has_re) && identical(mix_sub$mode, "updated") && identical(re_mode, "fitted")) {
          miss_global <- chunk_rows[mix_sub$miss_u_idx]
          off_mat <- matrix(0.0, nrow = length(miss_global), ncol = D)
          for (ti in re_cls$term_info) {
            uf <- ti$use_fitted[miss_global]
            if (any(uf)) {
              loc_hit <- which(uf)
              re_m <- model$draws_re[[ti$label]][draw_indices, ti$matched[miss_global[loc_hit]], drop = FALSE]
              off_mat[loc_hit, ] <- off_mat[loc_hit, , drop = FALSE] +
                sweep(t(re_m), 1L, ti$slope_vals[miss_global[loc_hit]], "*")
            }
          }
          re_off_sub <- off_mat
        }
        p0_sub <- bmostr_resolve_mixed_p0_weights(
          model = model,
          miss_rows_df = nd_sub[mix_sub$miss_u_idx, , drop = FALSE],
          draw_indices = draw_indices,
          mode = mix_sub$mode,
          re_mode = re_mode,
          id_var = settings$id_var,
          re_offsets = re_off_sub,
          n_threads = n_threads
        )
      }

      # RE columns are evaluated on the plan's own design rows of every visit
      # and origin state, so random slopes on time or the previous state take
      # the value of each transition, as in the Stan likelihood.
      frames_sub <- bmostr_sop_visit_frames(
        model = model,
        newdata_u = nd_sub,
        times = resolved_times,
        settings = settings,
        time_info = time_res$time_info,
        mix_spec = mix_sub
      )
      dyn_sub <- bmostr_re_dyn_marg_terms(re_cls, chunk_rows)
      aug_re <- bmostr_build_seen_re_aug(
        model, re_cls, chunk_rows, draw_indices, frames_sub, dyn_sub
      )
      aug <- bmostr_augment_plan_and_theta(
        plan = plan_sub,
        aug_re = aug_re,
        theta_draws = theta_mat_base
      )
      plan_use <- aug$plan
      th_use <- aug$theta_draws
      quad <- bmostr_re_quad_grid(n_gh, has_static = use_gh_static, n_dyn = length(dyn_sub))
      sd_dyn <- re_cls$re_sd_sub[, dyn_sub, drop = FALSE]

      if (length(quad$w) == 1L) {
        res <- run_sop_nonpo_batch(
          plan = plan_use,
          theta_draws = th_use,
          output_mode = 1L,
          p0_weights = p0_sub,
          n_threads = n_threads
        )
        # res$values is [D, n_sub * T * K] with col = u + U * (t + T * k),
        # matching R's column-major array layout [D, n_sub, T, K] directly.
        P_out[, chunk_rows, , ] <- array(res$values, dim = c(D, n_sub, n_times, K))
      } else {
        acc <- array(0.0, dim = c(D, n_sub, n_times, K))
        for (q in seq_along(quad$w)) {
          th_q <- th_use
          th_q[1L, ] <- th_q[1L, ] + quad$z[q, 1L] * sigma_d
          for (j in seq_along(dyn_sub)) {
            th_q[aug$dyn_theta_rows[j], ] <- quad$z[q, 1L + j] * sd_dyn[, j]
          }
          res_q <- run_sop_nonpo_batch(
            plan = plan_use,
            theta_draws = th_q,
            output_mode = 1L,
            p0_weights = p0_sub,
            n_threads = n_threads
          )
          acc <- acc + quad$w[q] * array(res_q$values, dim = c(D, n_sub, n_times, K))
        }
        P_out[, chunk_rows, , ] <- acc
      }
    }
  }

  P_out
}

# One-step transition probabilities across posterior draws for `bmostr_fit`,
# returning `[D, n_obs, K]` (used by `markov_transition_trace()` for diagnostic
# plots such as `plot_transitions()` and `plot_correlation()`).
predict_bmostr_response_markov <- function(
  object,
  newdata,
  draw_indices = NULL,
  re_mode = "marginal",
  n_gh = 9L
) {
  if (is.null(draw_indices)) {
    draw_indices <- seq_len(nrow(object$draws_theta))
  }
  D <- length(draw_indices)
  n_obs <- nrow(newdata)
  spec <- object$nonpo_spec
  K <- spec$K
  des <- mostr_nonpo_eval_design(object, newdata)
  theta_sub <- object$draws_theta[draw_indices, , drop = FALSE]

  re_cls <- bmostr_classify_re_profiles(
    model = object,
    newdata = newdata,
    draw_indices = draw_indices,
    re_mode = re_mode,
    cond_vars = character(0)
  )
  re_fit_off <- matrix(0.0, nrow = D, ncol = n_obs)
  sigma_marg <- matrix(0.0, nrow = D, ncol = n_obs)
  if (isTRUE(re_cls$has_re)) {
    for (ti in re_cls$term_info) {
      if (any(ti$use_fitted)) {
        idx_u <- which(ti$use_fitted)
        re_mat <- object$draws_re[[ti$label]][draw_indices, ti$matched[idx_u], drop = FALSE]
        re_fit_off[, idx_u] <- re_fit_off[, idx_u] +
          sweep(re_mat, 2L, ti$slope_vals[idx_u], "*")
      }
    }
    if (any(re_cls$w_marg > 0)) {
      var_m <- (re_cls$re_sd_sub^2) %*% t(re_cls$w_marg)
      sigma_marg <- matrix(sqrt(pmax(0.0, as.double(var_m))), nrow = D, ncol = n_obs)
    }
  }
  gh <- if (any(sigma_marg > 0)) bmostr_gh_std_normal(n_gh) else list(nodes = 0.0, weights = 1.0)

  out <- array(
    0.0,
    dim = c(D, n_obs, K),
    dimnames = list(draw_indices, rownames(newdata), as_state_labels(object$yunique))
  )
  for (d in seq_len(D)) {
    eta_base <- mostr_nonpo_eval_eta(spec, des$X_loc, des$Z_npo, as.double(theta_sub[d, ]))
    acc <- matrix(0.0, nrow = n_obs, ncol = K)
    for (q in seq_along(gh$nodes)) {
      eta_q <- sweep(eta_base, 1L, re_fit_off[d, ] + gh$nodes[q] * sigma_marg[d, ], "+")
      acc <- acc + gh$weights[q] * lp_to_probs(eta_q, spec$M)
    }
    out[d, , ] <- acc
  }
  out
}
