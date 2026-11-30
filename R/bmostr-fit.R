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
  all_needed_vars <- unique(c(
    all.vars(fixed_formula),
    if (!is.null(non_po)) all.vars(non_po) else character(0),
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

  # Posterior medians for `coefficients`.
  kof <- apply(draws_theta, 2L, stats::median)
  names(kof) <- coef_names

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
#' * `coef()`: named numeric vector of posterior medians (or means) of all
#'   location, threshold log-spacing, and `non_po` parameters.
#' * `vcov()`: posterior covariance matrix of the model parameters.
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
  if (summary == "median") {
    return(object$coefficients)
  }
  colMeans(object$draws_theta)
}

#' @rdname bmostr_fit-methods
#' @export
vcov.bmostr_fit <- function(object, ...) {
  stats::cov(object$draws_theta)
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
  theta <- stats::coef(object, summary = summary)
  eta <- mostr_nonpo_predict_eta(object, newdata = newdata, theta = theta)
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
  cat("Coefficients (posterior median):\n")
  print.default(format(stats::coef(x, summary = "median"), digits = digits), print.gap = 2L, quote = FALSE)
  cat("\n")
  invisible(x)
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
      coefficients = summarize_mat(object$draws_theta),
      hyperparameters = summarize_mat(object$draws_hyper)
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

# Classify every prediction row and RE term into fitted-draw vs GH-marginalized.
# Never silently sets b_i = 0: any unseen level (or nuisance RE under
# `re_mode = "marginal"`) is integrated out via 9-point Gauss-Hermite quadrature.
bmostr_classify_re_profiles <- function(
  model,
  newdata,
  draw_indices,
  re_mode = c("fitted", "marginal"),
  cond_vars = character(0)
) {
  re_mode <- match.arg(re_mode)
  n_rows <- nrow(newdata)
  n_draws <- length(draw_indices)

  if (!isTRUE(model$re_spec$has_re)) {
    return(list(
      has_re = FALSE,
      fitted_offset = NULL,
      w_marg = matrix(0.0, nrow = n_rows, ncol = 0L),
      re_sd_sub = matrix(0.0, nrow = n_draws, ncol = 0L),
      seen_cols_info = list()
    ))
  }

  terms <- model$re_spec$terms
  n_re <- length(terms)
  cond_vars <- as.character(cond_vars %||% character(0))

  # w_marg[i, r] = (slope_{i,r})^2 when RE term r is marginalized for row i,
  # else 0.
  w_marg <- matrix(0.0, nrow = n_rows, ncol = n_re)
  # Per-term classification for seen REs.
  term_info <- vector("list", n_re)

  for (r in seq_len(n_re)) {
    tm <- terms[[r]]
    keys <- bmostr_re_group_keys(newdata, tm$group_vars)
    matched <- match(keys, tm$levels)
    is_seen <- !is.na(matched)
    is_cond <- length(cond_vars) > 0L && all(tm$group_vars %in% cond_vars)
    use_fitted <- is_seen & (identical(re_mode, "fitted") || is_cond)

    slope_vals <- bmostr_eval_re_slope(tm, newdata)
    w_marg[!use_fitted, r] <- slope_vals[!use_fitted]^2

    term_info[[r]] <- list(
      label = tm$label,
      matched = matched,
      use_fitted = use_fitted,
      slope_vals = slope_vals,
      levels = tm$levels
    )
  }

  re_sd_sub <- model$draws_re_sd[draw_indices, , drop = FALSE]
  storage.mode(re_sd_sub) <- "double"

  list(
    has_re = TRUE,
    term_info = term_info,
    w_marg = w_marg,
    re_sd_sub = re_sd_sub
  )
}

# Build sparse seen-RE augmentation columns `[n_sub x L_seen]` and matching
# posterior draws `[L_seen x D]` for a subset of rows `row_idx`.
bmostr_build_seen_re_aug <- function(model, re_cls, row_idx, draw_indices) {
  n_sub <- length(row_idx)
  n_draws <- length(draw_indices)
  if (!isTRUE(re_cls$has_re)) {
    return(list(
      X_re = matrix(numeric(0), nrow = n_sub, ncol = 0L),
      B_re = matrix(numeric(0), nrow = 0L, ncol = n_draws)
    ))
  }

  x_cols <- list()
  b_rows <- list()
  for (ti in re_cls$term_info) {
    uf <- ti$use_fitted[row_idx]
    if (!any(uf)) {
      next
    }
    m_sub <- ti$matched[row_idx]
    sv_sub <- ti$slope_vals[row_idx]
    u_levs <- sort(unique(m_sub[uf]))
    re_mat <- model$draws_re[[ti$label]][draw_indices, u_levs, drop = FALSE]
    for (k in seq_along(u_levs)) {
      lev <- u_levs[k]
      hit <- uf & (m_sub == lev)
      col_v <- numeric(n_sub)
      col_v[hit] <- sv_sub[hit]
      x_cols[[length(x_cols) + 1L]] <- col_v
      b_rows[[length(b_rows) + 1L]] <- as.double(re_mat[, k])
    }
  }

  if (length(x_cols) == 0L) {
    return(list(
      X_re = matrix(numeric(0), nrow = n_sub, ncol = 0L),
      B_re = matrix(numeric(0), nrow = 0L, ncol = n_draws)
    ))
  }
  X_re <- do.call(cbind, x_cols)
  storage.mode(X_re) <- "double"
  B_re <- do.call(rbind, b_rows)
  storage.mode(B_re) <- "double"
  list(X_re = X_re, B_re = B_re)
}

# Augment a compiled `plan_npo` with seen-RE columns `X_re` (`[U x L_seen]`)
# and augment `theta_draws` (`[P_tot x D]`) with `B_re` (`[L_seen x D]`).
bmostr_augment_plan_and_theta <- function(plan, X_re, theta_draws, B_re) {
  L <- ncol(X_re)
  if (L == 0L) {
    return(list(plan = plan, theta_draws = theta_draws))
  }
  p_loc <- ncol(plan$X_loc_init)
  O <- length(plan$non_absorb_idx)

  plan2 <- plan
  plan2$X_loc_init <- cbind(plan$X_loc_init, X_re)
  if (length(plan$X_loc_trans) > 0L) {
    # Visits 2..T stack origins outer, profiles inner (`O * U` rows).
    X_re_trans <- X_re[rep(seq_len(nrow(X_re)), times = O), , drop = FALSE]
    plan2$X_loc_trans <- lapply(
      plan$X_loc_trans,
      function(Xt) cbind(Xt, X_re_trans)
    )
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

  list(plan = plan2, theta_draws = theta2)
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
  n_gh = 9L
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
    cond_vars = cond_vars
  )

  # Compute exact fitted-RE offset matrix [D x n_pat] and marginal SD [D x n_pat].
  re_fit_off <- matrix(0.0, nrow = D, ncol = n_pat)
  sigma_marg <- matrix(0.0, nrow = D, ncol = n_pat)
  if (isTRUE(re_cls$has_re)) {
    for (ti in re_cls$term_info) {
      if (any(ti$use_fitted)) {
        idx_u <- which(ti$use_fitted)
        re_mat <- model$draws_re[[ti$label]][draw_indices, ti$matched[idx_u], drop = FALSE]
        re_fit_off[, idx_u] <- re_fit_off[, idx_u] +
          sweep(re_mat, 2L, ti$slope_vals[idx_u], "*")
      }
    }
    if (any(re_cls$w_marg > 0)) {
      # re_sd_sub^2 is [D x n_re], t(w_marg) is [n_re x n_pat]; pmax() drops
      # matrix dims in R so preserve [D x n_pat] explicitly.
      var_m <- (re_cls$re_sd_sub^2) %*% t(re_cls$w_marg)
      sigma_marg <- matrix(sqrt(pmax(0.0, as.double(var_m))), nrow = D, ncol = n_pat)
    }
  }

  has_marg <- any(sigma_marg > 0)
  gh <- if (has_marg) bmostr_gh_std_normal(n_gh) else list(nodes = 0.0, weights = 1.0)
  theta_sub <- model$draws_theta[draw_indices, , drop = FALSE]

  # Pre-evaluate design matrices for Visit 1 and Visits 2..T (first-order) or
  # handle second-order cleanly.
  second_order <- !is.null(settings$p2_var)
  p_var <- settings$p_var
  p2_var <- settings$p2_var

  if (!second_order) {
    d1 <- assign_sop_visit(newdata, settings, resolved_times, 1L, time_info)
    des1 <- mostr_nonpo_eval_design(model, d1)
    des_trans <- vector("list", max(0L, n_times - 1L))
    if (n_times >= 2L) {
      edata_base <- newdata[rep(seq_len(n_pat), times = O), , drop = FALSE]
      edata_base[[p_var]] <- make_previous_state_column(
        states = ylevel_names[non_absorb_idx],
        prototype = newdata[[p_var]],
        n = n_pat,
        p_var = p_var
      )
      for (it in 2L:n_times) {
        edata_t <- assign_sop_visit(edata_base, settings, resolved_times, it, time_info)
        des_trans[[it - 1L]] <- mostr_nonpo_eval_design(model, edata_t)
      }
    }

    P_out <- array(
      0.0,
      dim = c(D, n_pat, n_times, K),
      dimnames = list(draw_indices, rownames(newdata), resolved_times, ylevel_names)
    )

    for (d in seq_len(D)) {
      th <- as.double(theta_sub[d, ])
      off_d <- re_fit_off[d, ]
      sig_d <- sigma_marg[d, ]
      acc <- array(0.0, dim = c(n_pat, n_times, K))

      for (q in seq_along(gh$nodes)) {
        shift_q <- off_d + gh$nodes[q] * sig_d
        eta1 <- mostr_nonpo_eval_eta(spec, des1$X_loc, des1$Z_npo, th)
        eta1 <- sweep(eta1, 1L, shift_q, "+")
        S <- lp_to_probs(eta1, spec$M)
        acc[, 1L, ] <- acc[, 1L, ] + gh$weights[q] * S

        if (n_times >= 2L) {
          shift_trans <- rep(shift_q, times = O)
          for (it in 2L:n_times) {
            des_t <- des_trans[[it - 1L]]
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
            acc[, it, ] <- acc[, it, ] + gh$weights[q] * S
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
  d1 <- assign_sop_visit(newdata, settings, resolved_times, 1L, time_info)
  des1 <- mostr_nonpo_eval_design(model, d1)
  orig_p1_idx <- match(as_state_labels(newdata[[p_var]]), ylevel_names)

  for (d in seq_len(D)) {
    th <- as.double(theta_sub[d, ])
    off_d <- re_fit_off[d, ]
    sig_d <- sigma_marg[d, ]
    acc <- array(0.0, dim = c(n_pat, n_times, K))

    for (q in seq_along(gh$nodes)) {
      shift_q <- off_d + gh$nodes[q] * sig_d
      eta1 <- sweep(mostr_nonpo_eval_eta(spec, des1$X_loc, des1$Z_npo, th), 1L, shift_q, "+")
      P1 <- lp_to_probs(eta1, spec$M)
      acc[, 1L, ] <- acc[, 1L, ] + gh$weights[q] * P1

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
          for (s2 in non_absorb_idx) {
            for (s1 in non_absorb_idx) {
              w_pair <- J2[, s2, s1]
              if (all(w_pair == 0)) next
              ed <- assign_sop_visit(newdata, settings, resolved_times, it, time_info)
              ed[[p_var]] <- make_previous_state_column(ylevel_names[s1], newdata[[p_var]], n_pat, p_var)
              ed[[p2_var]] <- make_previous_state_column(ylevel_names[s2], newdata[[p2_var]], n_pat, p2_var)
              des_p <- mostr_nonpo_eval_design(model, ed)
              eta_p <- sweep(mostr_nonpo_eval_eta(spec, des_p$X_loc, des_p$Z_npo, th), 1L, shift_q, "+")
              Pp <- lp_to_probs(eta_p, spec$M)
              for (k in seq_len(K)) {
                J_next[, s1, k] <- J_next[, s1, k] + w_pair * Pp[, k]
              }
            }
          }
          J2 <- J_next
          marg_t <- apply(J2, c(1L, 3L), sum)
          acc[, it, ] <- acc[, it, ] + gh$weights[q] * marg_t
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
  n_threads = mostr_resolve_threads(use_option = TRUE)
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
      n_gh = n_gh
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
    cond_vars = cond_vars
  )

  # Partition rows by exact marginal-RE variance signature `w_marg[i, ]` so all
  # profiles in a partition share the exact same scalar GH SD `sigma_d` per draw.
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

  gh <- bmostr_gh_std_normal(n_gh)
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
    use_gh <- any(sigma_d > 0)

    # Split into row chunks if seen REs would create > max_chunk_rows extra cols.
    has_seen_p <- isTRUE(re_cls$has_re) &&
      any(vapply(re_cls$term_info, function(ti) any(ti$use_fitted[rows_p]), logical(1)))
    sub_chunks <- if (has_seen_p && length(rows_p) > max_chunk_rows) {
      split(rows_p, ceiling(seq_along(rows_p) / max_chunk_rows))
    } else {
      list(rows_p)
    }

    for (chunk_rows in sub_chunks) {
      nd_sub <- newdata[chunk_rows, , drop = FALSE]
      n_sub <- nrow(nd_sub)
      plan_sub <- compile_sop_nonpo_plan(
        model = model,
        newdata_u = nd_sub,
        times = resolved_times,
        settings = settings,
        profile_counts = rep.int(1L, n_sub),
        rows_prepared = TRUE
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
          n_gh = n_gh
        )
        P_out[, chunk_rows, , ] <- P_sub
        next
      }

      aug_re <- bmostr_build_seen_re_aug(model, re_cls, chunk_rows, draw_indices)
      aug <- bmostr_augment_plan_and_theta(
        plan = plan_sub,
        X_re = aug_re$X_re,
        theta_draws = theta_mat_base,
        B_re = aug_re$B_re
      )
      plan_use <- aug$plan
      th_use <- aug$theta_draws

      if (!use_gh) {
        res <- run_sop_nonpo_batch(
          plan = plan_use,
          theta_draws = th_use,
          output_mode = 1L,
          n_threads = n_threads
        )
        # res$values is [D, n_sub * T * K] with col = u + U * (t + T * k)
        # matching R's array column-major layout (n_sub, T, K).
        for (d in seq_len(D)) {
          P_out[d, chunk_rows, , ] <- array(res$values[d, ], dim = c(n_sub, n_times, K))
        }
      } else {
        acc <- array(0.0, dim = c(D, n_sub, n_times, K))
        for (q in seq_along(gh$nodes)) {
          th_q <- th_use
          th_q[1L, ] <- th_q[1L, ] + gh$nodes[q] * sigma_d
          res_q <- run_sop_nonpo_batch(
            plan = plan_use,
            theta_draws = th_q,
            output_mode = 1L,
            n_threads = n_threads
          )
          wq <- gh$weights[q]
          for (d in seq_len(D)) {
            acc[d, , , ] <- acc[d, , , ] +
              wq * array(res_q$values[d, ], dim = c(n_sub, n_times, K))
          }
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
