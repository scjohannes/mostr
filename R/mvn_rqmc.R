# Correlation-scaled PCA-ordered hash-scrambled Sobol' (RQMC) multivariate
# normal sampler.
#
# Standardizes `Sigma` to its correlation matrix and eigendecomposes
# `R = U diag(lambda) U^T` ordered by descending eigenvalue so the
# highest-uniformity Sobol' coordinates align with the dominant correlation
# directions of the model coefficients. Eigenvector signs are canonicalized
# (largest-magnitude entry positive) so seeded runs are reproducible across
# BLAS/LAPACK implementations.

# Build a reusable PCA MVN sampling plan `(beta_hat, factor_t, p)` where
# `beta_draws = rep(beta_hat, each = n) + Z %*% factor_t`.
prepare_mvn_pca_plan <- function(model, vcov = NULL) {
  beta_hat <- get_coef(model)
  p <- length(beta_hat)
  if (p < 1L) {
    mostr_abort("Model has no coefficients to simulate.")
  }
  if (!is.numeric(beta_hat) || !all(is.finite(beta_hat))) {
    mostr_abort("Model coefficients must be finite numbers.")
  }
  Sigma <- if (!is.null(vcov)) {
    validate_coef_vcov(beta_hat, vcov, arg = "vcov")
  } else {
    validate_coef_vcov(beta_hat, get_vcov_robust(model), arg = "model vcov")
  }
  if (!is.numeric(Sigma) || !all(is.finite(Sigma))) {
    mostr_abort("Coefficient covariance matrix must contain only finite numbers.")
  }
  sym_tol <- mostr_const("matrix_symmetry_tol") * max(1, max(abs(Sigma)))
  if (max(abs(Sigma - t(Sigma))) > sym_tol) {
    mostr_abort("Coefficient covariance matrix must be symmetric.")
  }

  Sigma_sym <- 0.5 * (Sigma + t(Sigma))
  # Check PSD on the covariance matrix first (refusing genuinely indefinite
  # matrices while projecting tiny numerical negative eigenvalues to PSD BEFORE
  # correlation-scaling so near-zero diagonals cannot produce off-diagonals
  # with |r| > 1 and explode reconstructed variances).
  cov_eig <- eigen(Sigma_sym, symmetric = TRUE)
  cov_vals <- cov_eig$values
  max_ev <- max(0, max(cov_vals))
  # Scale the negative-eigenvalue refusal tolerance by `max_ev` (not
  # `max(1, max_ev)`) so a small-scale indefinite matrix (for example
  # eigenvalues near 1e-10 with minimum -1e-9) is refused rather than silently
  # projected to PSD.
  neg_tol <- mostr_const("mvn_psd_neg_rel_tol") * max_ev * length(cov_vals)
  if (min(cov_vals) < -neg_tol) {
    mostr_abort(
      "Coefficient covariance matrix is not positive semidefinite ",
      "(minimum eigenvalue: ",
      format(min(cov_vals), digits = 4),
      ")."
    )
  }
  if (min(cov_vals) < 0) {
    cov_vecs <- cov_eig$vectors
    Sigma_psd <- cov_vecs %*% (pmax(cov_vals, 0) * t(cov_vecs))
    Sigma_psd <- 0.5 * (Sigma_psd + t(Sigma_psd))
  } else {
    Sigma_psd <- Sigma_sym
  }

  # Correlation-scaled PCA (`L = diag(sd) %*% U_cor %*% diag(sqrt(lambda_cor))`):
  # standardizing by parameter SDs before eigendecomposition prevents raw
  # predictor units (e.g. time on 1..28 vs intercepts) from pushing high-leverage
  # spline/covariate slopes into lower-uniformity tail Sobol' dimensions.
  # Empirically delivers ~9x effective sample size gain on SE and ~1.8x on 95%
  # percentile CIs vs i.i.d. MVN on ACTT-2 models.
  sd_v <- sqrt(pmax(diag(Sigma_psd), 0))
  pos <- sd_v > 0
  R_mat <- matrix(0, nrow(Sigma_psd), ncol(Sigma_psd))
  if (any(pos)) {
    sub <- Sigma_psd[pos, pos, drop = FALSE]
    inv_sd <- 1 / sd_v[pos]
    R_sub <- sub * outer(inv_sd, inv_sd)
    R_sub <- 0.5 * (R_sub + t(R_sub))
    R_sub <- pmin(pmax(R_sub, -1), 1)
    diag(R_sub) <- 1
    R_mat[pos, pos] <- R_sub
  }
  eig <- eigen(R_mat, symmetric = TRUE)
  vals <- pmax(eig$values, 0)
  vecs <- eig$vectors

  # Canonicalize eigenvector signs so `seed = <int>` is portable across
  # platforms / LAPACK versions: make the largest-magnitude entry of each
  # eigenvector positive (tie-breaking by first index).
  for (j in seq_len(ncol(vecs))) {
    col <- vecs[, j]
    k <- which.max(abs(col))
    if (col[k] < 0) {
      vecs[, j] <- -col
    }
  }

  # factor_t: t(L) = diag(sqrt(vals)) %*% t(vecs) %*% diag(sd_v), so
  # Z %*% factor_t ~ N(0, Sigma_psd).
  L <- (vecs * sd_v) * rep(sqrt(vals), each = nrow(vecs))
  factor_t <- t(L)
  list(
    beta_hat = as.numeric(beta_hat),
    coef_names = names(beta_hat),
    factor_t = factor_t,
    p = p
  )
}

# Generate `[n_draws x p]` MVN draws from one hash-scrambled Sobol' sequence
# ordered by correlation-scaled PCA, using one fresh 31-bit scramble key from
# R's RNG (independent across calls unless `set.seed()` or explicit `seed` is
# set). Always uses the same Sobol' draws regardless of `mostr.use_r_engine`,
# so compiled-vs-pure-R SOP engine verification receives identical `beta_draws`.
generate_mvn_rqmc_draws <- function(pca_plan, n_draws) {
  p <- pca_plan$p
  n_draws <- as.integer(n_draws)
  key <- as.integer(sample.int(.Machine$integer.max, size = 1L))

  max_sobol <- mostr_const("sobol_max_dim")
  sobol_dim <- min(p, max_sobol)
  Z_sobol <- cpp_sobol_owen_normal(
    n = n_draws,
    dim = as.integer(sobol_dim),
    key = key
  )
  if (p <= max_sobol) {
    Z <- Z_sobol
  } else {
    # Hybrid extension when p > `sobol_max_dim`: the leading `sobol_max_dim`
    # correlation-PCA components use hash-scrambled Sobol' draws, and the
    # remaining trailing components use R's normal RNG.
    Z_tail <- matrix(
      stats::rnorm(as.double(n_draws) * (p - max_sobol)),
      nrow = n_draws,
      ncol = p - max_sobol
    )
    Z <- cbind(Z_sobol, Z_tail)
  }

  draws <- Z %*% pca_plan$factor_t
  draws <- sweep(draws, 2L, pca_plan$beta_hat, "+")
  if (!is.null(pca_plan$coef_names)) {
    colnames(draws) <- pca_plan$coef_names
  }
  draws
}

# Shared `n_draws` validator across frequentist MVN (`min = 2L`, default
# `4096L`), bootstrap/FWB (`min = 2L`, default `1000L`), and Bayesian `borm`
# (`min = 1L`, default `NULL`, meaning all stored posterior draws).
validate_n_draws <- function(n_draws, min = 2L, default = NULL) {
  if (is.null(n_draws)) {
    return(default)
  }
  min <- as.integer(min)
  if (
    !is.numeric(n_draws) ||
      length(n_draws) != 1L ||
      !is.finite(n_draws) ||
      n_draws != round(n_draws) ||
      n_draws < min ||
      n_draws > .Machine$integer.max
  ) {
    mostr_abort(
      "`n_draws` must be `NULL` or a single whole number of at least ",
      min,
      "."
    )
  }
  as.integer(n_draws)
}

# Normalize logical draw status mask (`crossed` or `failed`) from a batch.
normalize_mvn_draw_mask <- function(mask, n_batch, arg) {
  if (is.null(mask)) {
    return(rep(FALSE, n_batch))
  }
  mask <- as.logical(mask)
  if (length(mask) != n_batch) {
    mostr_abort(
      "Internal error: `",
      arg,
      "` length (",
      length(mask),
      ") does not match batch size (",
      n_batch,
      ")."
    )
  }
  if (anyNA(mask)) {
    mask[is.na(mask)] <- FALSE
  }
  mask
}

# Shared draw-cell guard for per-profile simulation draws kept in memory (when
# `return_draws = TRUE` for MVN, or for unchunked per-profile bootstrap/FWB).
check_mvn_draw_cells <- function(
  n_draws_needed,
  n_cells,
  max_draw_cells,
  from_inferences = TRUE
) {
  if (is.null(max_draw_cells) || is.null(n_cells) || n_cells <= 0L) {
    return(invisible(NULL))
  }
  total_cells <- as.double(n_draws_needed) * as.double(n_cells)
  if (is.finite(total_cells) && total_cells > as.double(max_draw_cells)) {
    lead_action <- if (isTRUE(from_inferences)) {
      "Use `return_draws = FALSE`, lower `n_draws`, "
    } else {
      "Use `return_draws = FALSE`, lower `n_draws`, or pass `ci = FALSE` for point estimates only; "
    }
    mostr_abort(
      "Inference for one row per profile would keep at least ",
      format(total_cells, scientific = FALSE),
      " draw values (draws x result rows), above the current limit of ",
      format(max_draw_cells, scientific = FALSE),
      ". ",
      lead_action,
      "request fewer `times`, state sets, or profiles; average over the ",
      "profiles (`by = TRUE`); or increase option `mostr.max_sops_draw_cells` ",
      "if this allocation is intentional."
    )
  }
  invisible(NULL)
}

# Attach standard MVN inference metadata attributes returned by
# `run_mvn_rqmc_draws()` / `run_mvn_chunked_profile_draws()` consistently across
# all MVN inference callers.
attach_mvn_result_attrs <- function(
  result,
  mvn_res,
  conf_level,
  conf_type
) {
  attr(result, "method") <- "mvn"
  attr(result, "n_draws") <- mvn_res$n_draws
  attr(result, "n_successful") <- mvn_res$n_successful
  attr(result, "n_crossed_draws") <- mvn_res$n_crossed
  attr(result, "conf_level") <- conf_level
  attr(result, "conf_type") <- conf_type
  result
}

# Single-pass MVN draw runner using one hash-scrambled Sobol' RQMC sequence
# ordered by correlation-scaled PCA, with crossed-threshold draw dropping.
#
# `eval_batch_fn(beta_batch)` must return:
#   list(draw_values = matrix [B x n_cells], crossed = logical(B),
#        failed = optional logical(B))
run_mvn_rqmc_draws <- function(
  model,
  n_draws = NULL,
  vcov = NULL,
  conf_level,
  conf_type,
  point_estimates = NULL,
  eval_batch_fn,
  n_cells = NULL,
  workers = NULL,
  max_draw_cells = NULL,
  keep_draws = TRUE,
  from_inferences = TRUE
) {
  n_draws <- validate_n_draws(
    n_draws,
    min = 2L,
    default = mostr_const("mvn_default_n_draws")
  )
  pca_plan <- prepare_mvn_pca_plan(model, vcov = vcov)
  n_threads <- mostr_resolve_threads(
    workers = workers,
    use_option = is.null(workers)
  )
  check_mvn_draw_cells(
    n_draws,
    n_cells,
    max_draw_cells,
    from_inferences = from_inferences
  )

  # Single scrambled Sobol' replicate so all `n_draws` points form one
  # low-discrepancy net (~2.4x lower SE SD than splitting into 4 replicates).
  beta_draws <- generate_mvn_rqmc_draws(pca_plan, n_draws)
  batch <- eval_batch_fn(beta_draws)
  mat <- batch$draw_values
  n_total <- nrow(mat)
  crossed <- normalize_mvn_draw_mask(batch$crossed, n_total, "crossed")
  failed <- normalize_mvn_draw_mask(batch$failed, n_total, "failed")
  batch <- NULL

  keep <- !crossed & !failed
  valid_ids <- which(keep)
  n_valid <- length(valid_ids)
  n_crossed <- sum(crossed)
  if (n_valid < 2L) {
    if (n_crossed > 0L) {
      stop_insufficient_noncrossed_draws(n_crossed, n_total)
    }
    mostr_abort("All simulation draws failed.")
  }
  if (n_crossed > 0L) {
    warn_crossed_threshold_draws(n_crossed, n_total)
  }

  valid_mat <- if (all(keep)) mat else mat[keep, , drop = FALSE]
  mat <- NULL
  summary_stats <- summarize_sop_draw_matrix(
    draw_values = valid_mat,
    conf_level = conf_level,
    conf_type = conf_type,
    point_estimates = point_estimates,
    n_threads = n_threads,
    warn_undefined = TRUE
  )
  attr(summary_stats, "n_nan") <- NULL
  if (!isTRUE(keep_draws)) {
    valid_mat <- NULL
  }

  list(
    draw_values = valid_mat,
    draw_ids = valid_ids,
    summary = summary_stats,
    n_draws = n_total,
    n_successful = n_valid,
    n_crossed = n_crossed
  )
}

# Partition `1..n_profiles` into contiguous profile chunks sized so a single
# `[n_draws x chunk_cells]` double matrix stays at or below `working_bytes / 4`
# (leaving headroom for evaluation and summary buffers). Shared by per-profile
# frequentist MVN and Bayesian `borm` paths when `return_draws = FALSE`.
# Always returns at least one profile per chunk.
build_profile_draw_chunks <- function(
  n_profiles,
  cells_per_profile,
  n_draws = mostr_const("mvn_default_n_draws"),
  working_bytes = mostr_option("posterior_working_bytes")
) {
  n_profiles <- as.integer(n_profiles)
  if (n_profiles < 1L) {
    return(list())
  }
  if (is.null(n_draws)) {
    n_draws <- mostr_const("mvn_default_n_draws")
  }
  budget_draws <- max(1, as.double(n_draws))
  cells_per_profile <- max(1, as.double(cells_per_profile))
  # Reserve 4x headroom over one draw matrix (8 bytes per double).
  max_cells_per_chunk <- floor(
    as.double(working_bytes) / (32 * budget_draws)
  )
  profiles_per_chunk <- max(
    1L,
    as.integer(floor(max_cells_per_chunk / cells_per_profile))
  )
  if (profiles_per_chunk >= n_profiles) {
    return(list(seq_len(n_profiles)))
  }
  starts <- seq.int(1L, n_profiles, by = profiles_per_chunk)
  lapply(starts, function(s) {
    seq.int(s, min(n_profiles, s + profiles_per_chunk - 1L))
  })
}

# Unified profile-chunked MVN runner for per-profile summaries (handling both
# `keep_draws = FALSE` and `keep_draws = TRUE`).
#
# When `keep_draws = FALSE`, processes one profile chunk at a time so peak
# memory stays bounded by `mostr.posterior_working_bytes` without enforcing
# `mostr.max_sops_draw_cells` (unless `max_draw_cells` is explicitly passed).
# When `keep_draws = TRUE`, always enforces `mostr.max_sops_draw_cells` before
# materializing the full `[n_valid x n_total_cells]` draw matrix.
#
# Generates the shared `[n_draws x p]` RQMC `beta_draws` once with a single
# scramble key and passes it to every chunk. When `keep_draws = FALSE` and a
# later chunk crosses/fails a draw that an earlier chunk kept, only the
# affected earlier chunks are re-evaluated on the global valid-draw subset so
# chunked results match unchunked results to floating-point precision
# (`<= 1e-12`) with a single global crossed-threshold warning.
#
# `eval_chunk_batch_fn(chunk_idx, beta_batch)` must return:
#   list(draw_values = matrix [B x length(cell_indices_by_chunk[[chunk_idx]])],
#        crossed = logical(B), failed = optional logical(B))
run_mvn_chunked_profile_draws <- function(
  model,
  n_draws = NULL,
  vcov = NULL,
  conf_level,
  conf_type,
  profile_chunks,
  cell_indices_by_chunk,
  point_estimates,
  eval_chunk_batch_fn,
  workers = NULL,
  keep_draws = FALSE,
  max_draw_cells = NULL,
  from_inferences = TRUE
) {
  n_chunks <- length(profile_chunks)
  if (n_chunks < 1L || length(cell_indices_by_chunk) != n_chunks) {
    mostr_abort(
      "Internal error: `profile_chunks` and `cell_indices_by_chunk` must be ",
      "non-empty lists of equal length."
    )
  }
  n_total_cells <- length(point_estimates)
  n_draws <- validate_n_draws(
    n_draws,
    min = 2L,
    default = mostr_const("mvn_default_n_draws")
  )
  effective_max_cells <- if (isTRUE(keep_draws)) {
    max_draw_cells %||% mostr_option("max_sops_draw_cells")
  } else {
    max_draw_cells
  }

  # Single-chunk fast path: delegate directly to `run_mvn_rqmc_draws()`.
  if (n_chunks == 1L) {
    idx_1 <- cell_indices_by_chunk[[1L]]
    res <- run_mvn_rqmc_draws(
      model = model,
      n_draws = n_draws,
      vcov = vcov,
      conf_level = conf_level,
      conf_type = conf_type,
      point_estimates = point_estimates[idx_1],
      eval_batch_fn = function(beta_batch) eval_chunk_batch_fn(1L, beta_batch),
      n_cells = n_total_cells,
      workers = workers,
      max_draw_cells = effective_max_cells,
      keep_draws = keep_draws,
      from_inferences = from_inferences
    )
    if (!identical(as.integer(idx_1), seq_len(n_total_cells))) {
      full_summary <- data.frame(
        conf.low = rep(NA_real_, n_total_cells),
        conf.high = rep(NA_real_, n_total_cells),
        std.error = rep(NA_real_, n_total_cells)
      )
      full_summary$conf.low[idx_1] <- res$summary$conf.low
      full_summary$conf.high[idx_1] <- res$summary$conf.high
      full_summary$std.error[idx_1] <- res$summary$std.error
      res$summary <- full_summary
      if (isTRUE(keep_draws) && !is.null(res$draw_values)) {
        full_mat <- matrix(
          NA_real_,
          nrow = nrow(res$draw_values),
          ncol = n_total_cells
        )
        full_mat[, idx_1] <- res$draw_values
        res$draw_values <- full_mat
      }
    }
    return(res)
  }

  check_mvn_draw_cells(
    n_draws,
    n_total_cells,
    effective_max_cells,
    from_inferences = from_inferences
  )
  pca_plan <- prepare_mvn_pca_plan(model, vcov = vcov)
  n_threads <- mostr_resolve_threads(
    workers = workers,
    use_option = is.null(workers)
  )

  beta_draws <- generate_mvn_rqmc_draws(pca_plan, n_draws)
  global_crossed <- rep(FALSE, n_draws)
  global_failed <- rep(FALSE, n_draws)

  # When storing draws (`keep_draws = TRUE`), assemble the cell-guarded full
  # draw matrix directly across chunks and summarize once at the end.
  if (isTRUE(keep_draws)) {
    full_mat <- matrix(NA_real_, nrow = n_draws, ncol = n_total_cells)
    for (c in seq_len(n_chunks)) {
      idx_c <- cell_indices_by_chunk[[c]]
      batch <- eval_chunk_batch_fn(c, beta_draws)
      full_mat[, idx_c] <- batch$draw_values
      crossed_c <- normalize_mvn_draw_mask(batch$crossed, n_draws, "crossed")
      failed_c <- normalize_mvn_draw_mask(batch$failed, n_draws, "failed")
      batch <- NULL
      global_crossed <- global_crossed | crossed_c
      global_failed <- (global_failed | failed_c) & !global_crossed
    }
    final_keep <- !(global_crossed | global_failed)
    valid_ids <- which(final_keep)
    n_valid <- length(valid_ids)
    n_crossed <- sum(global_crossed)
    if (n_valid < 2L) {
      if (n_crossed > 0L) {
        stop_insufficient_noncrossed_draws(n_crossed, n_draws)
      }
      mostr_abort("All simulation draws failed.")
    }
    if (n_crossed > 0L) {
      warn_crossed_threshold_draws(n_crossed, n_draws)
    }
    valid_mat <- if (all(final_keep)) {
      full_mat
    } else {
      full_mat[final_keep, , drop = FALSE]
    }
    full_mat <- NULL
    summary_stats <- summarize_sop_draw_matrix(
      draw_values = valid_mat,
      conf_level = conf_level,
      conf_type = conf_type,
      point_estimates = point_estimates,
      n_threads = n_threads,
      warn_undefined = TRUE
    )
    attr(summary_stats, "n_nan") <- NULL
    return(list(
      draw_values = valid_mat,
      draw_ids = valid_ids,
      summary = summary_stats,
      n_draws = n_draws,
      n_successful = n_valid,
      n_crossed = n_crossed
    ))
  }

  chunk_summaries <- vector("list", n_chunks)
  chunk_n_nan <- vector("list", n_chunks)
  chunk_used_drop <- vector("list", n_chunks)

  for (c in seq_len(n_chunks)) {
    idx_c <- cell_indices_by_chunk[[c]]
    batch <- eval_chunk_batch_fn(c, beta_draws)
    mat <- batch$draw_values
    crossed_c <- normalize_mvn_draw_mask(batch$crossed, n_draws, "crossed")
    failed_c <- normalize_mvn_draw_mask(batch$failed, n_draws, "failed")
    batch <- NULL

    global_crossed <- global_crossed | crossed_c
    global_failed <- (global_failed | failed_c) & !global_crossed
    drop_now <- global_crossed | global_failed
    keep_now <- !drop_now

    if (sum(keep_now) >= 2L) {
      valid_mat <- if (all(keep_now)) mat else mat[keep_now, , drop = FALSE]
      mat <- NULL
      sc <- summarize_sop_draw_matrix(
        draw_values = valid_mat,
        conf_level = conf_level,
        conf_type = conf_type,
        point_estimates = point_estimates[idx_c],
        n_threads = n_threads,
        warn_undefined = FALSE
      )
      valid_mat <- NULL
      chunk_n_nan[[c]] <- attr(sc, "n_nan")
      attr(sc, "n_nan") <- NULL
      chunk_summaries[[c]] <- sc
      chunk_used_drop[[c]] <- drop_now
    } else {
      mat <- NULL
    }
  }

  final_drop <- global_crossed | global_failed
  final_keep <- !final_drop
  valid_ids <- which(final_keep)
  n_valid <- length(valid_ids)
  n_crossed <- sum(global_crossed)
  if (n_valid < 2L) {
    if (n_crossed > 0L) {
      stop_insufficient_noncrossed_draws(n_crossed, n_draws)
    }
    mostr_abort("All simulation draws failed.")
  }

  # Re-summarize any earlier chunk that kept a draw dropped by a later chunk
  # so every profile shares the exact same valid draw set as unchunked runs.
  if (any(final_drop)) {
    beta_valid <- beta_draws[final_keep, , drop = FALSE]
    for (c in seq_len(n_chunks)) {
      if (identical(chunk_used_drop[[c]], final_drop)) {
        next
      }
      idx_c <- cell_indices_by_chunk[[c]]
      batch <- eval_chunk_batch_fn(c, beta_valid)
      sc <- summarize_sop_draw_matrix(
        draw_values = batch$draw_values,
        conf_level = conf_level,
        conf_type = conf_type,
        point_estimates = point_estimates[idx_c],
        n_threads = n_threads,
        warn_undefined = FALSE
      )
      batch <- NULL
      chunk_n_nan[[c]] <- attr(sc, "n_nan")
      attr(sc, "n_nan") <- NULL
      chunk_summaries[[c]] <- sc
    }
  }

  if (n_crossed > 0L) {
    warn_crossed_threshold_draws(n_crossed, n_draws)
  }

  full_summary <- data.frame(
    conf.low = rep(NA_real_, n_total_cells),
    conf.high = rep(NA_real_, n_total_cells),
    std.error = rep(NA_real_, n_total_cells)
  )
  full_n_nan <- integer(n_total_cells)
  for (c in seq_len(n_chunks)) {
    idx_c <- cell_indices_by_chunk[[c]]
    sc <- chunk_summaries[[c]]
    full_summary$conf.low[idx_c] <- sc$conf.low
    full_summary$conf.high[idx_c] <- sc$conf.high
    full_summary$std.error[idx_c] <- sc$std.error
    nn <- chunk_n_nan[[c]]
    if (!is.null(nn)) {
      full_n_nan[idx_c] <- as.integer(nn)
    }
  }
  if (any(full_n_nan > 0L)) {
    warn_undefined_draw_counts(full_n_nan, rep.int(n_valid, n_total_cells))
  }

  list(
    draw_values = NULL,
    draw_ids = valid_ids,
    summary = full_summary,
    n_draws = n_draws,
    n_successful = n_valid,
    n_crossed = n_crossed
  )
}

# Normalize `predict_markov_sops_draws(..., chunk_reducer = ..., drop_crossed = TRUE)`
# output into `[n_batch x n_cols]` with `NA_real_` rows for crossed/failed draws
# plus length-`n_batch` logical `crossed` and `failed` masks. Handles both the
# native path (all `n_batch` rows with `NA_real_` in crossed rows) and the
# pure-R path (only succeeded non-crossed rows indexed by `draw_res$draw_ids`).
unpack_mvn_draw_chunks <- function(draw_res, n_batch, n_cols) {
  crossed <- normalize_mvn_draw_mask(
    draw_res$crossed_draws,
    n_batch,
    "crossed_draws"
  )
  ids <- draw_res$draw_ids
  chunks <- draw_res$chunks
  if (length(chunks) > 0L && length(ids) > 0L) {
    vals <- if (length(chunks) == 1L) chunks[[1L]] else do.call(rbind, chunks)
    if (nrow(vals) == n_batch && identical(as.integer(ids), seq_len(n_batch))) {
      return(list(
        draw_values = vals,
        crossed = crossed,
        failed = rep(FALSE, n_batch)
      ))
    }
    mat <- matrix(NA_real_, nrow = n_batch, ncol = n_cols)
    mat[ids, ] <- vals
    failed <- rep(TRUE, n_batch)
    failed[ids] <- FALSE
    failed[crossed] <- FALSE
    return(list(draw_values = mat, crossed = crossed, failed = failed))
  }
  mat <- matrix(NA_real_, nrow = n_batch, ncol = n_cols)
  failed <- !crossed
  list(draw_values = mat, crossed = crossed, failed = failed)
}
