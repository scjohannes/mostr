# Fast compiled factorized MVN simulation inference for `mostr_fit`, `orm`, and `vglm` fits.
#
# Reuses `compile_sop_factorized_plan()`, `cpp_run_sop_factorized_batch()`, and
# `cpp_summarize_draw_matrix()` to evaluate all `D` multivariate-normal
# coefficient draws in one OpenMP-parallel C++ call without spawning R worker
# processes. Every entry point gates on `mostr_use_fast_path()` after drawing
# `beta_draws` so `set.seed()` yields identical draws under
# `options(mostr.fast_path = TRUE)` and `options(mostr.fast_path = FALSE)`.

# Convert raw MVN draw matrix `beta_draws` [D x q] into the three column-major
# coefficient matrices expected by `cpp_run_sop_factorized_batch()`:
#   - `cutpoints` [M x D]
#   - `po_coefs`  [n_po x D]
#   - `npo_coefs` [(M * n_npo) x D]
# Returns NULL if the model cannot be mapped cleanly onto `plan`.
beta_draws_to_factorized_coefs <- function(beta_draws, plan, model_chk) {
  if (!is.matrix(beta_draws) || nrow(beta_draws) < 1L) {
    return(NULL)
  }
  D <- nrow(beta_draws)
  M <- plan$M
  n_po <- length(plan$po_cols)
  n_npo <- length(plan$npo_cols)

  if (inherits(model_chk, c("mostr_fit", "orm")) && !inherits(model_chk, "blrm")) {
    if (n_npo > 0L) {
      return(NULL)
    }
    coef_mat <- t(beta_draws)
    storage.mode(coef_mat) <- "double"
    if (nrow(coef_mat) < M) {
      return(NULL)
    }
    cutpoints <- coef_mat[seq_len(M), , drop = FALSE]
    coef_names <- names(get_coef(model_chk))
    if (is.null(coef_names) || length(coef_names) != nrow(coef_mat)) {
      return(NULL)
    }
    slope_names <- coef_names[-seq_len(M)]
    po_names <- plan$col_names[plan$po_cols]
    idx <- match(po_names, slope_names)
    if (anyNA(idx)) {
      return(NULL)
    }
    po_coefs <- if (n_po > 0L) {
      coef_mat[M + idx, , drop = FALSE]
    } else {
      matrix(numeric(0), nrow = 0L, ncol = D)
    }
    npo_coefs <- matrix(numeric(0), nrow = 0L, ncol = D)
    return(list(
      cutpoints = cutpoints,
      po_coefs = po_coefs,
      npo_coefs = npo_coefs
    ))
  }

  if (inherits(model_chk, "vglm") && methods::is(model_chk, "vglm")) {
    A <- tryCatch(get_effective_coef_map(model_chk), error = function(e) NULL)
    if (is.null(A) || ncol(A) != ncol(beta_draws)) {
      return(NULL)
    }
    gamma_cols <- attr(A, "gamma_dimnames")[[2L]]
    col_pos <- match(plan$col_names, gamma_cols)
    if (anyNA(col_pos)) {
      return(NULL)
    }

    # `plan$po_cols` was split using `Gamma_hat`; verify every PO column is
    # truly constrained equal across all M thresholds in `A`, not merely
    # accidentally equal at the point estimate (otherwise draws diverge across
    # thresholds and must use the NPO path).
    if (n_po > 0L && M > 1L) {
      for (j in plan$po_cols) {
        p_j <- col_pos[j]
        r0 <- (p_j - 1L) * M + 1L
        row1 <- A[r0, ]
        for (m_i in 2L:M) {
          if (any(A[r0 + m_i - 1L, ] != row1)) {
            return(NULL)
          }
        }
      }
    }

    # One dense BLAS call: [(M * P_model) x q] %*% [q x D] -> [(M * P_model) x D]
    Gamma_all <- A %*% t(beta_draws)
    storage.mode(Gamma_all) <- "double"

    p_int <- col_pos[plan$intercept]
    cut_rows <- (p_int - 1L) * M + seq_len(M)
    cutpoints <- Gamma_all[cut_rows, , drop = FALSE]

    po_coefs <- if (n_po > 0L) {
      po_rows <- (col_pos[plan$po_cols] - 1L) * M + 1L
      Gamma_all[po_rows, , drop = FALSE]
    } else {
      matrix(numeric(0), nrow = 0L, ncol = D)
    }

    npo_coefs <- if (n_npo > 0L) {
      npo_rows <- as.integer(unlist(
        lapply(col_pos[plan$npo_cols], function(p_j) (p_j - 1L) * M + seq_len(M)),
        use.names = FALSE
      ))
      Gamma_all[npo_rows, , drop = FALSE]
    } else {
      matrix(numeric(0), nrow = 0L, ncol = D)
    }

    return(list(
      cutpoints = cutpoints,
      po_coefs = po_coefs,
      npo_coefs = npo_coefs
    ))
  }

  NULL
}

# Compute byte size of a compiled factorized plan's design matrices.
factorized_plan_bytes <- function(plan) {
  (length(plan$X_init_po) +
    length(plan$X_init_npo) +
    length(plan$X_pat_po) +
    length(plan$X_pat_npo) +
    length(plan$X_stat_po) +
    length(plan$X_stat_npo) +
    length(plan$X_time) +
    length(plan$X_prev) +
    length(plan$X_vis_po) +
    length(plan$X_vis_npo) +
    length(plan$X_bp_po) +
    length(plan$X_bp_npo)) * 8
}

# Fast C++ replacement for `summarize_sop_draw_matrix()` when
# `mostr_use_fast_path()` is TRUE. Preserves exact quantile type = 7, two-pass
# SD, Inf/-Inf handling, undefined (0 / 0) draw warnings, and Wald centering.
warn_undefined_draw_counts <- function(n_nan, n_total) {
  affected <- which(!is.na(n_nan) & n_nan > 0L)
  if (length(affected) == 0L) {
    return(invisible(NULL))
  }
  worst <- affected[which.max(n_nan[affected])]
  counts <- paste(n_nan[[worst]], "of", n_total, "draws")
  if (length(affected) == 1L) {
    warning(
      counts,
      " of an estimate were undefined (0 / 0) and were left out of its ",
      "interval.",
      call. = FALSE
    )
  } else {
    warning(
      "Draws of ",
      length(affected),
      " estimates were undefined (0 / 0) and were left out of their ",
      "intervals: up to ",
      counts,
      " of an estimate.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

summarize_sop_draw_matrix_fast <- function(
  draw_values,
  conf_level,
  conf_type,
  point_estimates,
  n_threads = 1L,
  warn_undefined = FALSE
) {
  conf_level <- validate_conf_level(conf_level)
  alpha <- 1 - conf_level
  is_perc <- identical(conf_type, "perc")
  critical <- abs(stats::qnorm(alpha / 2))
  if (!is.matrix(draw_values)) {
    draw_values <- as.matrix(draw_values)
  }
  storage.mode(draw_values) <- "double"
  pt_vec <- if (is_perc) numeric(0) else as.double(point_estimates)
  res <- cpp_summarize_draw_matrix(
    draw_values = draw_values,
    alpha = alpha,
    is_perc = is_perc,
    critical = critical,
    point_estimates = pt_vec,
    n_threads = as.integer(n_threads)
  )
  if (isTRUE(warn_undefined)) {
    warn_undefined_draw_counts(res$n_nan, nrow(draw_values))
  }
  data.frame(
    conf.low = as.numeric(res$conf.low),
    conf.high = as.numeric(res$conf.high),
    std.error = as.numeric(res$std.error)
  )
}

# Fast compiled factorized MVN path for `inferences_simulation()` (`sops` and
# `avg_sops`, which also drives `avg_state_time` and linear `avg_comparisons`).
# When `return_matrix_only = TRUE` (with `is_avg = TRUE`), returns the compact
# `[D x (G * T * K)]` draw matrix plus group/time/state metadata directly so
# `avg_state_time()` and linear `avg_comparisons()` reduce in matrix form
# without materializing a `[D * G * T * K]` long `data.frame`.
# Returns NULL to fall back cleanly to `main`'s reference simulation loop.
inferences_simulation_fast <- function(
  object,
  model_chk,
  beta_draws,
  newdata_pred,
  is_avg,
  grid,
  variables,
  by,
  times,
  settings,
  n_cf,
  n_each,
  group_cols,
  object_keys,
  workers,
  conf_level,
  conf_type,
  return_draws,
  return_matrix_only = FALSE,
  newdata_supplied = NULL,
  base_newdata = NULL,
  model_full = NULL
) {
  if (!mostr_use_fast_path()) {
    return(NULL)
  }
  if (!is.null(settings$p2_var)) {
    return(NULL)
  }
  is_orm <- inherits(model_chk, c("mostr_fit", "orm")) && !inherits(model_chk, "blrm")
  is_vglm <- inherits(model_chk, "vglm") &&
    methods::is(model_chk, "vglm") &&
    isTRUE(tryCatch(
      !is.null(methods::slot(model_chk, "constraints")),
      error = function(e) FALSE
    ))
  if (!is_orm && !is_vglm) {
    return(NULL)
  }

  D <- nrow(beta_draws)
  n_threads <- mostr_resolve_threads(workers = workers, use_option = FALSE)
  max_plan_bytes <- execution_plan_max_bytes()
  model_full <- model_full %||% attr(object, "model") %||% model_chk
  nd_supplied <- if (!is.null(newdata_supplied)) {
    isTRUE(newdata_supplied)
  } else {
    isTRUE(attr(object, "newdata_supplied"))
  }
  base_nd <- base_newdata %||% attr(object, "newdata_orig")
  start_context <- markov_start_prediction_context(
    model = model_full,
    newdata_pred = newdata_pred,
    settings = settings,
    newdata_supplied = nd_supplied,
    base_newdata = base_nd
  )

  if (is_avg) {
    # `newdata_pred` holds `n_cf` stacked blocks of `n_each` baseline profiles.
    # Verify that each counterfactual scenario sets `names(variables)`
    # uniformly across its block and `by` columns stay aligned across blocks.
    baseline_1 <- newdata_pred[seq_len(n_each), , drop = FALSE]
    var_names <- names(variables)
    if (n_cf > 1L) {
      if (!is.null(by)) {
        for (bcol in by) {
          ref_b <- baseline_1[[bcol]]
          for (cf_i in 2L:n_cf) {
            blk <- ((cf_i - 1L) * n_each + 1L):(cf_i * n_each)
            if (!identical(newdata_pred[[bcol]][blk], ref_b)) {
              return(NULL)
            }
          }
        }
      }
    }

    if (n_each > 1L) {
      dedup_base <- deduplicate_sop_profiles(
        model_chk,
        baseline_1,
        settings,
        extra_keep_cols = unique(c(by, settings$p_var)),
        exclude_cols = setdiff(var_names, unique(c(by, settings$p_var))),
        start_context = start_context
      )
      if (is.null(dedup_base)) {
        return(NULL)
      }
      first_idx <- dedup_base$first_idx
      base_counts <- dedup_base$counts
    } else {
      first_idx <- 1L
      base_counts <- 1L
    }

    # Confirm deduplication is valid across all counterfactual blocks by
    # checking that overwritten `var_names` are constant within each block.
    for (cf_i in seq_len(n_cf)) {
      blk <- ((cf_i - 1L) * n_each + 1L):(cf_i * n_each)
      for (vn in var_names) {
        if (vn %in% names(newdata_pred)) {
          vals_v <- newdata_pred[[vn]][blk]
          if (length(vals_v) > 1L && any(vals_v != vals_v[1L] | (is.na(vals_v) != is.na(vals_v[1L])))) {
            return(NULL)
          }
        }
      }
    }

    baseline_u <- baseline_1[first_idx, , drop = FALSE]
    by_setup <- factorized_by_group_setup(baseline_u, variables, by)
    U_base <- nrow(baseline_u)
    n_by <- by_setup$n_by
    G <- n_cf * n_by

    idx_cf <- as.integer(unlist(
      lapply(seq_len(n_cf), function(cf_i) (cf_i - 1L) * n_each + first_idx),
      use.names = FALSE
    ))
    newdata_u_cf <- newdata_pred[idx_cf, , drop = FALSE]
    newdata_u_cf <- prepare_prediction_rows(model_chk, newdata_u_cf, settings)
    validate_fast_previous_state_support(model_chk, settings)

    mix_spec <- markov_prepare_mixed_start_u(
      model = model_full,
      newdata_u = newdata_u_cf,
      settings = settings,
      start_context = start_context,
      orig_row_idx = idx_cf
    )
    p0_weights <- markov_resolve_mixed_p0_weights(
      model = model_full,
      mix_spec = mix_spec,
      theta_draws = t(beta_draws),
      n_threads = n_threads
    )

    by_totals <- as.numeric(tabulate(
      rep(by_setup$u_to_by, times = base_counts),
      nbins = n_by
    ))
    w_base <- base_counts / by_totals[by_setup$u_to_by]
    row_weights <- matrix(
      rep(w_base, times = n_cf),
      nrow = n_cf * U_base,
      ncol = 1L
    )
    row_group <- as.integer(unlist(
      lapply(seq_len(n_cf), function(cf_i) (cf_i - 1L) * n_by + by_setup$u_to_by),
      use.names = FALSE
    ))
    prof_counts <- rep.int(as.integer(base_counts), times = n_cf)

    is_nonpo <- mostr_is_nonpo_fit(model_chk)
    plan <- if (is_nonpo) {
      compile_sop_nonpo_plan(
        model = model_chk,
        newdata_u = newdata_u_cf,
        times = times,
        settings = settings,
        profile_counts = prof_counts,
        rows_prepared = TRUE,
        mix_spec = mix_spec
      )
    } else {
      compile_sop_factorized_plan(
        model = model_chk,
        newdata_u = newdata_u_cf,
        times = times,
        settings = settings,
        profile_counts = prof_counts,
        rows_prepared = TRUE,
        mix_spec = mix_spec
      )
    }
    if (is.null(plan)) {
      return(NULL)
    }
    if (!is_nonpo && factorized_plan_bytes(plan) > max_plan_bytes) {
      return(NULL)
    }

    coefs <- if (!is_nonpo) {
      beta_draws_to_factorized_coefs(beta_draws, plan, model_chk)
    } else {
      NULL
    }
    if (!is_nonpo && is.null(coefs)) {
      return(NULL)
    }

    # Map C++ column layout [G x T x K] -> `object_keys` order once when
    # returning a formatted `markov_avg_sops` result.
    col_perm <- NULL
    if (!isTRUE(return_matrix_only)) {
      n_cells <- G * plan$T * plan$K
      meta_df <- format_grouped_sops_point_df(
        vals_vec = seq_len(n_cells),
        grid = grid,
        by_meta = by_setup$by_meta,
        times = plan$times,
        y_levels = settings$y_levels,
        variables = variables,
        by = by
      )
      meta_keys <- sop_draw_cell_key(meta_df, group_cols)
      idx_meta <- match(object_keys, meta_keys)
      if (anyNA(idx_meta)) {
        return(NULL)
      }
      col_perm <- as.integer(meta_df$estimate[idx_meta])
    }

    res <- if (is_nonpo) {
      r_npo <- run_sop_nonpo_batch(
        plan = plan,
        theta_draws = t(beta_draws),
        output_mode = 0L,
        n_groups = as.integer(G),
        row_group = row_group,
        row_weights = row_weights,
        n_cf = 0L,
        tb_rt = list(),
        skip_draws = rep(FALSE, D),
        p0_weights = p0_weights,
        n_threads = n_threads
      )
      r_npo$cross_visit <- integer(D)
      r_npo
    } else {
      cpp_run_sop_factorized_batch(
        X_init_po = plan$X_init_po,
        X_init_npo = plan$X_init_npo,
        X_pat_po = plan$X_pat_po,
        X_pat_npo = plan$X_pat_npo,
        X_stat_po = plan$X_stat_po,
        X_stat_npo = plan$X_stat_npo,
        X_time = plan$X_time,
        X_prev = plan$X_prev,
        bvis_coef_idx = plan$bvis_coef_idx,
        bvis_stat_idx = plan$bvis_stat_idx,
        bvis_time_idx = plan$bvis_time_idx,
        bprev_coef_idx = plan$bprev_coef_idx,
        bprev_stat_idx = plan$bprev_stat_idx,
        bprev_prev_idx = plan$bprev_prev_idx,
        X_vis_po = plan$X_vis_po,
        X_vis_npo = plan$X_vis_npo,
        X_bp_po = plan$X_bp_po,
        X_bp_npo = plan$X_bp_npo,
        pat_po_coef_idx = plan$pat_po_coef_idx,
        pat_npo_coef_idx = plan$pat_npo_coef_idx,
        stat_po_coef_idx = plan$stat_po_coef_idx,
        stat_npo_coef_idx = plan$stat_npo_coef_idx,
        vis_po_coef_idx = plan$vis_po_coef_idx,
        vis_npo_coef_idx = plan$vis_npo_coef_idx,
        bp_po_coef_idx = plan$bp_po_coef_idx,
        bp_npo_coef_idx = plan$bp_npo_coef_idx,
        cutpoints = coefs$cutpoints,
        po_coefs = coefs$po_coefs,
        npo_coefs = coefs$npo_coefs,
        skip_draws = rep(FALSE, D),
        non_absorb = plan$non_absorb_idx,
        absorb = plan$absorb_idx,
        n_times = plan$T,
        profile_counts = plan$profile_counts,
        output_mode = 0L,
        n_groups = as.integer(G),
        row_group = row_group,
        row_weights = row_weights,
        n_cf = 0L,
        tb_rt = list(),
        rcs_stat_updates = list(),
        rcs_time_updates = list(),
        miss_u_idx = plan$miss_u_idx %||% integer(),
        X_init_po_mix = plan$X_init_po_mix %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
        X_init_npo_mix = plan$X_init_npo_mix %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
        p0_weights = p0_weights,
        start_state_idx = plan$start_state_idx %||% integer(),
        n_threads = n_threads
      )
    }

    # Preserve exact crossed-threshold and failure diagnostics from the
    # reference simulation path whenever any draw crosses or fails.
    if (any(res$cross_visit > 0L) || any(res$error_code != 0L)) {
      return(NULL)
    }

    if (isTRUE(return_matrix_only)) {
      miss_u_base <- if (!is.null(mix_spec)) {
        mix_spec$miss_u_idx[mix_spec$miss_u_idx <= U_base]
      } else {
        integer()
      }
      p0_weights_base <- if (length(miss_u_base) > 0L) {
        p0_weights[seq_len(mix_spec$S * length(miss_u_base)), , drop = FALSE]
      } else {
        NULL
      }
      return(list(
        draw_mat = res$values,
        w_base = w_base,
        baseline_u = by_setup$baseline_u,
        by_setup = by_setup,
        grid = grid,
        variables = variables,
        by = by,
        times = plan$times,
        y_levels = settings$y_levels,
        settings = settings,
        n_successful = D,
        n_threads = n_threads,
        miss_u_base_idx = as.integer(miss_u_base),
        p0_weights_base = p0_weights_base,
        start_labels = if (!is.null(mix_spec)) mix_spec$start_labels
      ))
    }

    draw_values <- res$values[, col_perm, drop = FALSE]
    summary_stats <- summarize_sop_draw_matrix_fast(
      draw_values = draw_values,
      conf_level = conf_level,
      conf_type = conf_type,
      point_estimates = object$estimate,
      n_threads = n_threads
    )

    final_result <- object
    final_result$conf.low <- summary_stats$conf.low
    final_result$conf.high <- summary_stats$conf.high
    final_result$std.error <- summary_stats$std.error
    final_result <- restore_sops_attrs(final_result, object)
    attr(final_result, "n_successful") <- D
    if (isTRUE(return_draws)) {
      attr(final_result, "draws") <- sop_draw_matrix_to_df(
        draw_values,
        object,
        seq_len(D)
      )
      if (!is.null(start_context) && identical(start_context$mode, "updated")) {
        anchor_base <- baseline_rows_for_anchor(object)
        anchor_list <- lapply(seq_len(D), function(d) {
          empirical_baseline_anchor_from_data(
            x = object,
            baseline = anchor_base,
            baseline_time = 0,
            model = set_coef(model_full, beta_draws[d, ])
          )
        })
        attr(final_result, "baseline_anchor_draws") <-
          combine_baseline_anchor_draws(anchor_list, seq_len(D))
      }
    }
    return(final_result)
  }

  # Individual `sops()` MVN path (`output_mode = 1L` on deduplicated profiles).
  dedup <- if (nrow(newdata_pred) > 1L) {
    deduplicate_sop_profiles(
      model_chk,
      newdata_pred,
      settings,
      start_context = start_context
    )
  } else {
    NULL
  }
  has_dedup <- !is.null(dedup) && dedup$n_unique < nrow(newdata_pred)
  newdata_u <- if (has_dedup) {
    newdata_pred[dedup$first_idx, , drop = FALSE]
  } else {
    newdata_pred
  }
  prof_counts <- if (has_dedup) dedup$counts else rep.int(1L, nrow(newdata_u))
  orig_row_idx <- if (has_dedup) dedup$first_idx else seq_len(nrow(newdata_u))

  newdata_u_prep <- prepare_prediction_rows(model_chk, newdata_u, settings)
  validate_fast_previous_state_support(model_chk, settings)

  mix_spec <- markov_prepare_mixed_start_u(
    model = model_full,
    newdata_u = newdata_u_prep,
    settings = settings,
    start_context = start_context,
    orig_row_idx = orig_row_idx
  )
  p0_weights <- markov_resolve_mixed_p0_weights(
    model = model_full,
    mix_spec = mix_spec,
    theta_draws = t(beta_draws),
    n_threads = n_threads
  )

  is_nonpo <- mostr_is_nonpo_fit(model_chk)
  plan <- if (is_nonpo) {
    compile_sop_nonpo_plan(
      model = model_chk,
      newdata_u = newdata_u_prep,
      times = times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE,
      mix_spec = mix_spec
    )
  } else {
    compile_sop_factorized_plan(
      model = model_chk,
      newdata_u = newdata_u_prep,
      times = times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE,
      mix_spec = mix_spec
    )
  }
  if (is.null(plan) || (!is_nonpo && factorized_plan_bytes(plan) > max_plan_bytes)) {
    return(NULL)
  }

  # Keep batch draw matrix within memory budget; otherwise fall back cleanly.
  n_unique_cells <- as.double(plan$U) * plan$T * plan$K
  max_draw_cells <- getOption("mostr.max_sops_draw_cells", 5e7)
  if (
    as.double(D) * n_unique_cells * 8 > max_plan_bytes ||
      as.double(D) * n_unique_cells > max_draw_cells
  ) {
    return(NULL)
  }

  coefs <- if (!is_nonpo) {
    beta_draws_to_factorized_coefs(beta_draws, plan, model_chk)
  } else {
    NULL
  }
  if (!is_nonpo && is.null(coefs)) {
    return(NULL)
  }

  if (!"rowid" %in% names(object)) {
    return(NULL)
  }
  row_ids <- as.integer(object$rowid)
  if (anyNA(row_ids) || any(row_ids < 1L) || any(row_ids > nrow(newdata_pred))) {
    return(NULL)
  }
  u_idx <- if (has_dedup) dedup$map[row_ids] else row_ids
  t_idx <- match(as.character(object$time), as.character(plan$times))
  k_idx <- match(
    as_state_labels(object$state),
    as_state_labels(settings$y_levels)
  )
  if (anyNA(u_idx) || anyNA(t_idx) || anyNA(k_idx)) {
    return(NULL)
  }
  col_idx <- as.integer(
    u_idx + plan$U * ((t_idx - 1L) + plan$T * (k_idx - 1L))
  )

  res <- if (is_nonpo) {
    r_npo <- run_sop_nonpo_batch(
      plan = plan,
      theta_draws = t(beta_draws),
      output_mode = 1L,
      n_groups = 1L,
      row_group = integer(),
      row_weights = matrix(numeric(0), nrow = 0L, ncol = 0L),
      n_cf = 0L,
      tb_rt = list(),
      skip_draws = rep(FALSE, D),
      p0_weights = p0_weights,
      n_threads = n_threads
    )
    r_npo$cross_visit <- integer(D)
    r_npo
  } else {
    cpp_run_sop_factorized_batch(
      X_init_po = plan$X_init_po,
      X_init_npo = plan$X_init_npo,
      X_pat_po = plan$X_pat_po,
      X_pat_npo = plan$X_pat_npo,
      X_stat_po = plan$X_stat_po,
      X_stat_npo = plan$X_stat_npo,
      X_time = plan$X_time,
      X_prev = plan$X_prev,
      bvis_coef_idx = plan$bvis_coef_idx,
      bvis_stat_idx = plan$bvis_stat_idx,
      bvis_time_idx = plan$bvis_time_idx,
      bprev_coef_idx = plan$bprev_coef_idx,
      bprev_stat_idx = plan$bprev_stat_idx,
      bprev_prev_idx = plan$bprev_prev_idx,
      X_vis_po = plan$X_vis_po,
      X_vis_npo = plan$X_vis_npo,
      X_bp_po = plan$X_bp_po,
      X_bp_npo = plan$X_bp_npo,
      pat_po_coef_idx = plan$pat_po_coef_idx,
      pat_npo_coef_idx = plan$pat_npo_coef_idx,
      stat_po_coef_idx = plan$stat_po_coef_idx,
      stat_npo_coef_idx = plan$stat_npo_coef_idx,
      vis_po_coef_idx = plan$vis_po_coef_idx,
      vis_npo_coef_idx = plan$vis_npo_coef_idx,
      bp_po_coef_idx = plan$bp_po_coef_idx,
      bp_npo_coef_idx = plan$bp_npo_coef_idx,
      cutpoints = coefs$cutpoints,
      po_coefs = coefs$po_coefs,
      npo_coefs = coefs$npo_coefs,
      skip_draws = rep(FALSE, D),
      non_absorb = plan$non_absorb_idx,
      absorb = plan$absorb_idx,
      n_times = plan$T,
      profile_counts = plan$profile_counts,
      output_mode = 1L,
      n_groups = 1L,
      row_group = integer(),
      row_weights = matrix(numeric(0), nrow = 0L, ncol = 0L),
      n_cf = 0L,
      tb_rt = list(),
      rcs_stat_updates = list(),
      rcs_time_updates = list(),
      miss_u_idx = plan$miss_u_idx %||% integer(),
      X_init_po_mix = plan$X_init_po_mix %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
      X_init_npo_mix = plan$X_init_npo_mix %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
      p0_weights = p0_weights,
      start_state_idx = plan$start_state_idx %||% integer(),
      n_threads = n_threads
    )
  }

  if (any(res$cross_visit > 0L) || any(res$error_code != 0L)) {
    return(NULL)
  }

  # Summarize unique columns once; for Wald intervals center on each row's
  # stored `object$estimate` (profiles sharing a unique column share identical
  # point estimates, but centering on `object$estimate` preserves exactness).
  if (identical(conf_type, "perc")) {
    uniq_stats <- summarize_sop_draw_matrix_fast(
      draw_values = res$values,
      conf_level = conf_level,
      conf_type = "perc",
      point_estimates = numeric(0),
      n_threads = n_threads
    )
    summary_stats <- uniq_stats[col_idx, , drop = FALSE]
  } else {
    uniq_stats <- summarize_sop_draw_matrix_fast(
      draw_values = res$values,
      conf_level = conf_level,
      conf_type = "wald",
      point_estimates = numeric(ncol(res$values)),
      n_threads = n_threads
    )
    se <- uniq_stats$std.error[col_idx]
    summary_stats <- data.frame(
      conf.low = object$estimate + uniq_stats$conf.low[col_idx],
      conf.high = object$estimate + uniq_stats$conf.high[col_idx],
      std.error = se
    )
  }

  final_result <- object
  final_result$conf.low <- summary_stats$conf.low
  final_result$conf.high <- summary_stats$conf.high
  final_result$std.error <- summary_stats$std.error
  final_result <- restore_sops_attrs(final_result, object)
  attr(final_result, "n_successful") <- D
  if (isTRUE(return_draws)) {
    draw_values <- res$values[, col_idx, drop = FALSE]
    attr(final_result, "draws") <- sop_draw_matrix_to_df(
      draw_values,
      object,
      seq_len(D)
    )
  }
  final_result
}

# Fast compiled factorized MVN path for
# `inferences_avg_comparisons_time_benefit_simulation()`.
inferences_avg_comparisons_time_benefit_simulation_fast <- function(
  object,
  model,
  setup,
  args,
  beta_draws,
  workers,
  conf_level,
  conf_type,
  return_draws
) {
  if (!mostr_use_fast_path()) {
    return(NULL)
  }
  settings <- setup$settings
  if (!is.null(settings$p2_var)) {
    return(NULL)
  }
  model_fast <- if (inherits(model, "robcov_vglm")) model$vglm_fit else model
  is_orm <- inherits(model_fast, c("mostr_fit", "orm")) && !inherits(model_fast, "blrm")
  is_vglm <- inherits(model_fast, "vglm") &&
    methods::is(model_fast, "vglm") &&
    isTRUE(tryCatch(
      !is.null(methods::slot(model_fast, "constraints")),
      error = function(e) FALSE
    ))
  if (!is_orm && !is_vglm) {
    return(NULL)
  }

  time_res <- resolve_sop_times(
    model_fast,
    setup$newdata_pred,
    setup$times,
    settings$time_var,
    default = "unique"
  )
  resolved_times <- time_res$times

  start_context <- markov_start_prediction_context(
    model = model,
    newdata_pred = setup$newdata_pred,
    settings = settings,
    newdata_supplied = isTRUE(setup$newdata_supplied),
    base_newdata = setup$newdata_orig %||% setup$baseline_data
  )

  baseline_data <- setup$baseline_data
  if (nrow(baseline_data) > 1L) {
    dedup_base <- deduplicate_sop_profiles(
      model_fast,
      baseline_data,
      settings,
      extra_keep_cols = unique(c(setup$by, settings$p_var)),
      exclude_cols = setdiff(
        names(setup$variables),
        unique(c(setup$by, settings$p_var))
      ),
      start_context = start_context
    )
    if (is.null(dedup_base)) {
      return(NULL)
    }
    first_idx <- dedup_base$first_idx
    base_counts <- dedup_base$counts
  } else {
    first_idx <- 1L
    base_counts <- 1L
  }

  baseline_u <- baseline_data[first_idx, , drop = FALSE]
  by_setup <- factorized_by_group_setup(baseline_u, setup$variables, setup$by)
  U_base <- nrow(baseline_u)
  n_cf <- setup$n_cf
  n_by <- by_setup$n_by

  newdata_u_cf <- create_counterfactual_data(
    by_setup$baseline_u,
    setup$grid,
    setup$variables
  )
  newdata_u_cf <- prepare_prediction_rows(model_fast, newdata_u_cf, settings)
  validate_fast_previous_state_support(model_fast, settings)

  tb_rt <- if (!is.null(args$time_map)) {
    build_tb_rt_spec(
      times = resolved_times,
      y_levels = settings$y_levels,
      newdata_u_cf = newdata_u_cf,
      settings = settings,
      time_map = args$time_map,
      baseline_time = args$baseline_time,
      target_times = args$target_times
    )
  } else {
    list()
  }
  if (is.null(tb_rt)) {
    return(NULL)
  }

  D <- nrow(beta_draws)
  n_threads <- mostr_resolve_threads(workers = workers, use_option = FALSE)

  orig_row_idx <- as.integer(unlist(
    lapply(seq_len(n_cf), function(cf_i) {
      (cf_i - 1L) * nrow(baseline_data) + first_idx
    }),
    use.names = FALSE
  ))
  mix_spec <- markov_prepare_mixed_start_u(
    model = model,
    newdata_u = newdata_u_cf,
    settings = settings,
    start_context = start_context,
    orig_row_idx = orig_row_idx
  )
  p0_weights <- markov_resolve_mixed_p0_weights(
    model = model,
    mix_spec = mix_spec,
    theta_draws = t(beta_draws),
    n_threads = n_threads
  )

  by_totals <- as.numeric(tabulate(
    rep(by_setup$u_to_by, times = base_counts),
    nbins = n_by
  ))
  w_base <- base_counts / by_totals[by_setup$u_to_by]
  row_weights <- matrix(w_base, nrow = U_base, ncol = 1L)
  prof_counts <- rep.int(as.integer(base_counts), times = n_cf)

  is_nonpo <- mostr_is_nonpo_fit(model_fast)
  plan <- if (is_nonpo) {
    compile_sop_nonpo_plan(
      model = model_fast,
      newdata_u = newdata_u_cf,
      times = resolved_times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE,
      mix_spec = mix_spec
    )
  } else {
    compile_sop_factorized_plan(
      model = model_fast,
      newdata_u = newdata_u_cf,
      times = resolved_times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE,
      mix_spec = mix_spec
    )
  }
  if (is.null(plan) || (!is_nonpo && factorized_plan_bytes(plan) > execution_plan_max_bytes())) {
    return(NULL)
  }

  coefs <- if (!is_nonpo) {
    beta_draws_to_factorized_coefs(beta_draws, plan, model_fast)
  } else {
    NULL
  }
  if (!is_nonpo && is.null(coefs)) {
    return(NULL)
  }

  res <- if (is_nonpo) {
    r_npo <- run_sop_nonpo_batch(
      plan = plan,
      theta_draws = t(beta_draws),
      output_mode = 2L,
      n_groups = as.integer(n_by),
      row_group = by_setup$u_to_by,
      row_weights = row_weights,
      n_cf = as.integer(n_cf),
      tb_rt = tb_rt,
      skip_draws = rep(FALSE, D),
      p0_weights = p0_weights,
      n_threads = n_threads
    )
    r_npo$cross_visit <- integer(D)
    r_npo
  } else {
    cpp_run_sop_factorized_batch(
      X_init_po = plan$X_init_po,
      X_init_npo = plan$X_init_npo,
      X_pat_po = plan$X_pat_po,
      X_pat_npo = plan$X_pat_npo,
      X_stat_po = plan$X_stat_po,
      X_stat_npo = plan$X_stat_npo,
      X_time = plan$X_time,
      X_prev = plan$X_prev,
      bvis_coef_idx = plan$bvis_coef_idx,
      bvis_stat_idx = plan$bvis_stat_idx,
      bvis_time_idx = plan$bvis_time_idx,
      bprev_coef_idx = plan$bprev_coef_idx,
      bprev_stat_idx = plan$bprev_stat_idx,
      bprev_prev_idx = plan$bprev_prev_idx,
      X_vis_po = plan$X_vis_po,
      X_vis_npo = plan$X_vis_npo,
      X_bp_po = plan$X_bp_po,
      X_bp_npo = plan$X_bp_npo,
      pat_po_coef_idx = plan$pat_po_coef_idx,
      pat_npo_coef_idx = plan$pat_npo_coef_idx,
      stat_po_coef_idx = plan$stat_po_coef_idx,
      stat_npo_coef_idx = plan$stat_npo_coef_idx,
      vis_po_coef_idx = plan$vis_po_coef_idx,
      vis_npo_coef_idx = plan$vis_npo_coef_idx,
      bp_po_coef_idx = plan$bp_po_coef_idx,
      bp_npo_coef_idx = plan$bp_npo_coef_idx,
      cutpoints = coefs$cutpoints,
      po_coefs = coefs$po_coefs,
      npo_coefs = coefs$npo_coefs,
      skip_draws = rep(FALSE, D),
      non_absorb = plan$non_absorb_idx,
      absorb = plan$absorb_idx,
      n_times = plan$T,
      profile_counts = plan$profile_counts,
      output_mode = 2L,
      n_groups = as.integer(n_by),
      row_group = by_setup$u_to_by,
      row_weights = row_weights,
      n_cf = as.integer(n_cf),
      tb_rt = tb_rt,
      rcs_stat_updates = list(),
      rcs_time_updates = list(),
      miss_u_idx = plan$miss_u_idx %||% integer(),
      X_init_po_mix = plan$X_init_po_mix %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
      X_init_npo_mix = plan$X_init_npo_mix %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
      p0_weights = p0_weights,
      start_state_idx = plan$start_state_idx %||% integer(),
      n_threads = n_threads
    )
  }

  if (any(res$cross_visit > 0L) || any(res$error_code != 0L)) {
    return(NULL)
  }

  # Match C++ columns [n_by * n_comp] (col = g + n_by * c) to `object` rows.
  values <- setup$variables[[1L]]
  varname <- names(setup$variables)[1L]
  n_comp <- n_cf - 1L
  pieces <- vector("list", n_comp)
  for (c_i in seq_len(n_comp)) {
    level <- values[c_i + 1L]
    df <- if (is.null(setup$by)) {
      data.frame(.col_idx = (c_i - 1L) * n_by + seq_len(n_by))
    } else {
      out_c <- by_setup$by_meta
      out_c$.col_idx <- (c_i - 1L) * n_by + seq_len(n_by)
      out_c
    }
    df$estimand <- "time_benefit"
    df$term <- varname
    df$reference_level <- values[1L]
    df$comparison_level <- level
    df$contrast <- comparison_contrast_label(level, values[1L], args$comparison)
    df$comparison <- args$comparison
    pieces[[c_i]] <- df
  }
  meta_df <- bind_rows_fill(pieces)
  if (!is.null(args$time_unit)) {
    meta_df$time_unit <- args$time_unit
  }
  key_cols <- intersect(
    c(
      "estimand",
      "term",
      "reference_level",
      "comparison_level",
      "contrast",
      "comparison",
      setup$by,
      if (!is.null(args$time_unit)) "time_unit"
    ),
    names(object)
  )
  obj_keys <- sop_draw_cell_key(object, key_cols)
  meta_keys <- sop_draw_cell_key(meta_df, key_cols)
  idx_meta <- match(obj_keys, meta_keys)
  if (anyNA(idx_meta)) {
    return(NULL)
  }
  col_perm <- as.integer(meta_df$.col_idx[idx_meta])

  draw_values <- res$values[, col_perm, drop = FALSE]
  summary_stats <- summarize_sop_draw_matrix_fast(
    draw_values = draw_values,
    conf_level = conf_level,
    conf_type = conf_type,
    point_estimates = object$estimate,
    n_threads = n_threads
  )

  result <- as.data.frame(object)
  result$conf.low <- summary_stats$conf.low
  result$conf.high <- summary_stats$conf.high
  result$std.error <- summary_stats$std.error
  for (a in names(attributes(object))) {
    if (!a %in% c("names", "row.names", "class")) {
      attr(result, a) <- attr(object, a)
    }
  }
  attr(result, "n_draws") <- D
  attr(result, "n_successful") <- D
  attr(result, "conf_level") <- conf_level
  attr(result, "conf_type") <- conf_type
  attr(result, "method") <- "mvn"
  attr(result, "engine") <- "mvn"
  class(result) <- class(object)
  if (isTRUE(return_draws)) {
    attr(result, "draws") <- sop_draw_matrix_to_df(
      draw_values,
      object,
      seq_len(D)
    )
  } else {
    attr(result, "draws") <- NULL
  }
  result
}

# Fast compiled factorized MVN path for `comparison_simulation_draws()`
# (individual `state_time()` and `comparisons()` results).
comparison_simulation_draws_fast <- function(
  model,
  object,
  setup,
  reduce_draw,
  beta_draws,
  workers
) {
  if (!mostr_use_fast_path()) {
    return(NULL)
  }
  settings <- setup$settings
  if (!is.null(settings$p2_var)) {
    return(NULL)
  }
  model_fast <- if (inherits(model, "robcov_vglm")) model$vglm_fit else model
  is_orm <- inherits(model_fast, c("mostr_fit", "orm")) && !inherits(model_fast, "blrm")
  is_vglm <- inherits(model_fast, "vglm") &&
    methods::is(model_fast, "vglm") &&
    isTRUE(tryCatch(
      !is.null(methods::slot(model_fast, "constraints")),
      error = function(e) FALSE
    ))
  if (!is_orm && !is_vglm) {
    return(NULL)
  }

  D <- nrow(beta_draws)
  n_threads <- mostr_resolve_threads(workers = workers, use_option = FALSE)
  max_plan_bytes <- execution_plan_max_bytes()

  start_context <- markov_start_prediction_context(
    model = model,
    newdata_pred = setup$newdata_pred,
    settings = settings,
    newdata_supplied = isTRUE(setup$newdata_supplied),
    base_newdata = setup$newdata_orig %||% setup$baseline_data
  )

  # Deduplicate baseline profiles when possible so `profile_rows_from_stacked_sops`
  # only reduces `U_base` unique profiles per draw instead of all `n_each`.
  n_cf <- setup$n_cf
  n_each <- setup$n_each
  baseline_1 <- setup$newdata_pred[seq_len(n_each), , drop = FALSE]
  var_names <- names(setup$variables)

  can_dedup_base <- FALSE
  first_idx <- seq_len(n_each)
  base_map <- seq_len(n_each)
  base_counts <- rep.int(1L, n_each)
  if (n_each > 1L) {
    dedup_base <- deduplicate_sop_profiles(
      model_fast,
      baseline_1,
      settings,
      extra_keep_cols = unique(c(settings$p_var)),
      exclude_cols = setdiff(var_names, settings$p_var),
      start_context = start_context
    )
    if (!is.null(dedup_base) && dedup_base$n_unique < n_each) {
      # Verify `var_names` are constant within each counterfactual block.
      const_blocks <- TRUE
      for (cf_i in seq_len(n_cf)) {
        blk <- ((cf_i - 1L) * n_each + 1L):(cf_i * n_each)
        for (vn in var_names) {
          if (vn %in% names(setup$newdata_pred)) {
            vals_v <- setup$newdata_pred[[vn]][blk]
            if (length(vals_v) > 1L && any(vals_v != vals_v[1L] | (is.na(vals_v) != is.na(vals_v[1L])))) {
              const_blocks <- FALSE
              break
            }
          }
        }
        if (!const_blocks) break
      }
      if (const_blocks) {
        can_dedup_base <- TRUE
        first_idx <- dedup_base$first_idx
        base_map <- dedup_base$map
        base_counts <- dedup_base$counts
      }
    }
  }

  U_base <- length(first_idx)
  idx_cf <- as.integer(unlist(
    lapply(seq_len(n_cf), function(cf_i) (cf_i - 1L) * n_each + first_idx),
    use.names = FALSE
  ))
  newdata_u_cf <- setup$newdata_pred[idx_cf, , drop = FALSE]
  newdata_u_cf_prep <- prepare_prediction_rows(model_fast, newdata_u_cf, settings)
  validate_fast_previous_state_support(model_fast, settings)
  prof_counts <- rep.int(as.integer(base_counts), times = n_cf)

  mix_spec <- markov_prepare_mixed_start_u(
    model = model,
    newdata_u = newdata_u_cf_prep,
    settings = settings,
    start_context = start_context,
    orig_row_idx = idx_cf
  )
  p0_weights <- markov_resolve_mixed_p0_weights(
    model = model,
    mix_spec = mix_spec,
    theta_draws = t(beta_draws),
    n_threads = n_threads
  )

  is_nonpo <- mostr_is_nonpo_fit(model_fast)
  plan <- if (is_nonpo) {
    compile_sop_nonpo_plan(
      model = model_fast,
      newdata_u = newdata_u_cf_prep,
      times = setup$times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE,
      mix_spec = mix_spec
    )
  } else {
    compile_sop_factorized_plan(
      model = model_fast,
      newdata_u = newdata_u_cf_prep,
      times = setup$times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE,
      mix_spec = mix_spec
    )
  }
  if (is.null(plan) || (!is_nonpo && factorized_plan_bytes(plan) > max_plan_bytes)) {
    return(NULL)
  }

  # Memory guard on the [D x (U * T * K)] unique draw array.
  n_unique_cells <- as.double(plan$U) * plan$T * plan$K
  max_draw_cells <- getOption("mostr.max_sops_draw_cells", 5e7)
  if (
    as.double(D) * n_unique_cells * 8 > max_plan_bytes ||
      as.double(D) * n_unique_cells > max_draw_cells
  ) {
    return(NULL)
  }

  coefs <- if (!is_nonpo) {
    beta_draws_to_factorized_coefs(beta_draws, plan, model_fast)
  } else {
    NULL
  }
  if (!is_nonpo && is.null(coefs)) {
    return(NULL)
  }

  # Build a reduced setup on `U_base` profiles and verify exact row-mapping back
  # to `object` before running the batch.
  args <- attr(object, "comparison_args")
  reducer <- profile_array_reducer(profile_result_kind(object), args)
  setup_u <- setup
  setup_u$baseline_data <- setup$baseline_data[first_idx, , drop = FALSE]
  setup_u$newdata_pred <- newdata_u_cf
  setup_u$n_each <- U_base
  setup_u$times <- plan$times

  row_expand <- NULL
  if (can_dedup_base) {
    theta_pt_mat <- matrix(as.double(mostr_model_internal_coef(model_fast)), ncol = 1L)
    p0_pt <- markov_resolve_mixed_p0_weights(
      model = model,
      mix_spec = mix_spec,
      theta_draws = theta_pt_mat,
      n_threads = 1L
    )
    # Map every row of `object` to its corresponding row in `u_template` using
    # `rowid` / `rowidcf` (mapped to `1..U_base` via `base_map`) + key cols.
    u_vals0 <- if (is_nonpo) {
      as.double(run_sop_nonpo_batch(
        plan = plan,
        theta_draws = theta_pt_mat,
        output_mode = 1L,
        p0_weights = p0_pt,
        n_threads = 1L
      )$values)
    } else {
      as.double(run_sop_factorized_point(
        plan = plan,
        Gamma = get_effective_coefs(model_fast),
        output_mode = 1L,
        p0_weights = p0_pt
      ))
    }
    u_arr0 <- array(
      u_vals0,
      dim = c(plan$U, plan$T, plan$K),
      dimnames = list(NULL, plan$times, as_state_labels(settings$y_levels))
    )
    u_template <- profile_rows_from_stacked_sops(u_arr0, setup_u, reducer, args)
    # Match using key columns where profile id is replaced by its deduplicated index.
    # Prefer `rowid` over `rowidcf` so `state_time()` with multiple scenarios
    # preserves scenario identity (where `rowid` spans `1..(n_cf * U_base)`).
    id_col <- if ("rowid" %in% names(u_template) && "rowid" %in% names(object)) {
      "rowid"
    } else if ("rowidcf" %in% names(u_template) && "rowidcf" %in% names(object)) {
      "rowidcf"
    } else {
      return(NULL)
    }
    key_cols <- intersect(
      setdiff(comparison_key_columns(object), c("rowid", "rowidcf")),
      names(u_template)
    )
    obj_id_raw <- as.integer(object[[id_col]])
    u_id_raw <- as.integer(u_template[[id_col]])
    if (n_cf > 1L && max(u_id_raw) > U_base) {
      # Stacked scenario-profile `rowid` in `1..(n_cf * n_each)`: map scenario
      # and within-scenario profile index separately.
      cf_pos <- ((obj_id_raw - 1L) %/% n_each) + 1L
      pat_pos <- ((obj_id_raw - 1L) %% n_each) + 1L
      obj_id_u <- (cf_pos - 1L) * U_base + base_map[pat_pos]
    } else {
      obj_id_u <- base_map[obj_id_raw]
    }
    obj_match_df <- as.data.frame(object)[, key_cols, drop = FALSE]
    obj_match_df$.u_id <- obj_id_u
    u_match_df <- as.data.frame(u_template)[, key_cols, drop = FALSE]
    u_match_df$.u_id <- u_id_raw
    m_cols <- c(".u_id", key_cols)
    # `obj_match_df` intentionally repeats `.u_id` across duplicated profiles;
    # verify `u_match_df` keys are unique before expanding.
    u_match_keys <- do.call(
      paste,
      c(lapply(u_match_df[, m_cols, drop = FALSE], as.character), sep = "\r")
    )
    if (anyDuplicated(u_match_keys)) {
      return(NULL)
    }
    obj_match_keys <- do.call(
      paste,
      c(lapply(obj_match_df[, m_cols, drop = FALSE], as.character), sep = "\r")
    )
    row_expand <- match(obj_match_keys, u_match_keys)
    if (anyNA(row_expand)) {
      return(NULL)
    }
  }

  res <- if (is_nonpo) {
    r_npo <- run_sop_nonpo_batch(
      plan = plan,
      theta_draws = t(beta_draws),
      output_mode = 1L,
      n_groups = 1L,
      row_group = integer(),
      row_weights = matrix(numeric(0), nrow = 0L, ncol = 0L),
      n_cf = 0L,
      tb_rt = list(),
      skip_draws = rep(FALSE, D),
      p0_weights = p0_weights,
      n_threads = n_threads
    )
    r_npo$cross_visit <- integer(D)
    r_npo
  } else {
    cpp_run_sop_factorized_batch(
      X_init_po = plan$X_init_po,
      X_init_npo = plan$X_init_npo,
      X_pat_po = plan$X_pat_po,
      X_pat_npo = plan$X_pat_npo,
      X_stat_po = plan$X_stat_po,
      X_stat_npo = plan$X_stat_npo,
      X_time = plan$X_time,
      X_prev = plan$X_prev,
      bvis_coef_idx = plan$bvis_coef_idx,
      bvis_stat_idx = plan$bvis_stat_idx,
      bvis_time_idx = plan$bvis_time_idx,
      bprev_coef_idx = plan$bprev_coef_idx,
      bprev_stat_idx = plan$bprev_stat_idx,
      bprev_prev_idx = plan$bprev_prev_idx,
      X_vis_po = plan$X_vis_po,
      X_vis_npo = plan$X_vis_npo,
      X_bp_po = plan$X_bp_po,
      X_bp_npo = plan$X_bp_npo,
      pat_po_coef_idx = plan$pat_po_coef_idx,
      pat_npo_coef_idx = plan$pat_npo_coef_idx,
      stat_po_coef_idx = plan$stat_po_coef_idx,
      stat_npo_coef_idx = plan$stat_npo_coef_idx,
      vis_po_coef_idx = plan$vis_po_coef_idx,
      vis_npo_coef_idx = plan$vis_npo_coef_idx,
      bp_po_coef_idx = plan$bp_po_coef_idx,
      bp_npo_coef_idx = plan$bp_npo_coef_idx,
      cutpoints = coefs$cutpoints,
      po_coefs = coefs$po_coefs,
      npo_coefs = coefs$npo_coefs,
      skip_draws = rep(FALSE, D),
      non_absorb = plan$non_absorb_idx,
      absorb = plan$absorb_idx,
      n_times = plan$T,
      profile_counts = plan$profile_counts,
      output_mode = 1L,
      n_groups = 1L,
      row_group = integer(),
      row_weights = matrix(numeric(0), nrow = 0L, ncol = 0L),
      n_cf = 0L,
      tb_rt = list(),
      rcs_stat_updates = list(),
      rcs_time_updates = list(),
      miss_u_idx = plan$miss_u_idx %||% integer(),
      X_init_po_mix = plan$X_init_po_mix %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
      X_init_npo_mix = plan$X_init_npo_mix %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
      p0_weights = p0_weights,
      start_state_idx = plan$start_state_idx %||% integer(),
      n_threads = n_threads
    )
  }

  if (any(res$cross_visit > 0L) || any(res$error_code != 0L)) {
    return(NULL)
  }

  state_labs <- as_state_labels(settings$y_levels)
  arr_dims <- c(plan$U, plan$T, plan$K)
  arr_dn <- list(NULL, plan$times, state_labs)
  need_draw_model <- isTRUE(reducer$real_time) &&
    !is.null(start_context) &&
    identical(start_context$mode, "updated")
  vals_u_list <- vector("list", D)
  for (d in seq_len(D)) {
    arr_d <- array(res$values[d, ], dim = arr_dims, dimnames = arr_dn)
    model_d <- if (need_draw_model) set_coef(model, beta_draws[d, ]) else NULL
    vals_u_list[[d]] <- if (can_dedup_base) {
      profile_rows_from_stacked_sops(
        arr_d,
        setup_u,
        reducer,
        args,
        model = model_d %||% model
      )$estimate
    } else {
      reduce_draw(arr_d, model = model_d %||% model)
    }
  }
  values_mat <- do.call(rbind, vals_u_list)
  if (can_dedup_base) {
    values_mat <- values_mat[, row_expand, drop = FALSE]
  }

  list(
    values = values_mat,
    draw_ids = seq_len(D),
    metadata = list(n_successful = D)
  )
}

# Compute linear integration weights `(baseline_w, visit_w[1..T])` matching
# `interpolate_sops()` + `trapezoid_auc()` for real-time `avg_state_time()` and
# `avg_comparisons(estimand = "time_in_state")`. Returns NULL on unsupported
# corner cases (such as duplicated mapped source times) so callers fall back
# cleanly to the reference path.
compute_mvn_realtime_integration_weights <- function(
  times,
  time_map,
  baseline_time,
  target_times
) {
  tryCatch(
    {
      tm <- standardize_time_map(time_map)
      mapped_visits <- map_sop_time_values(times, tm)
      t_grid <- if (is.null(target_times)) {
        sort(unique(c(baseline_time, mapped_visits)))
      } else {
        lower <- min(c(baseline_time, mapped_visits))
        upper <- max(c(baseline_time, mapped_visits))
        validate_sop_xout(target_times, lower, upper)
      }

      if (!is.null(baseline_time)) {
        source_times <- c(as.numeric(baseline_time), mapped_visits)
        src_visit <- c(0L, seq_along(times))
      } else {
        source_times <- mapped_visits
        src_visit <- seq_along(times)
      }
      ord <- order(source_times)
      source_times <- source_times[ord]
      src_visit <- src_visit[ord]
      if (anyDuplicated(source_times)) {
        return(NULL)
      }
      plan <- compile_linear_interpolation_plan(source_times, t_grid)
      if (is.null(plan) || !all(plan$in_support)) {
        return(NULL)
      }

      n_tgt <- length(t_grid)
      trap_w <- numeric(n_tgt)
      if (n_tgt >= 2L) {
        widths <- diff(t_grid)
        trap_w[seq_len(n_tgt - 1L)] <- trap_w[seq_len(n_tgt - 1L)] + widths / 2
        trap_w[seq.int(2L, n_tgt)] <- trap_w[seq.int(2L, n_tgt)] + widths / 2
      }

      src_w <- numeric(length(source_times))
      for (m in seq_len(n_tgt)) {
        tw <- trap_w[m]
        if (tw == 0) {
          next
        }
        wl <- 1 - plan$weight[m]
        wr <- plan$weight[m]
        src_w[plan$left[m]] <- src_w[plan$left[m]] + tw * wl
        src_w[plan$right[m]] <- src_w[plan$right[m]] + tw * wr
      }

      baseline_w <- if (!is.null(baseline_time)) {
        src_w[src_visit == 0L]
      } else {
        0
      }
      visit_w <- numeric(length(times))
      v_pos <- which(src_visit > 0L)
      visit_w[src_visit[v_pos]] <- src_w[v_pos]
      list(baseline_w = baseline_w, visit_w = visit_w)
    },
    error = function(e) NULL
  )
}

# Matrix-level reduction from batched `avg_sops` draws `[D x (G * T * K)]`
# directly to `avg_state_time()` or `avg_comparisons(estimand = "sop" |
# "time_in_state")` without materializing any `[D * G * T * K]` long data.frame.
# Shared by both MVN (constant `batch$w_base` across draws) and batched
# bootstrap/FWB (per-draw `[U_base x D]` `draw_baseline_weights` / `batch$W_base`).
reduce_mvn_avg_sops_batch_to_metric <- function(
  batch,
  estimand,
  state_sets,
  comparison = NULL,
  time_map = NULL,
  baseline_time = 0,
  target_times = NULL,
  time_unit = NULL,
  is_avg_time = FALSE,
  draw_baseline_weights = NULL
) {
  if (!is.list(state_sets) || length(state_sets) == 0L || is.null(names(state_sets))) {
    return(NULL)
  }

  draw_mat <- batch$draw_mat
  storage.mode(draw_mat) <- "double"
  D <- nrow(draw_mat)
  grid <- batch$grid
  by_meta <- batch$by_setup$by_meta
  n_cf <- nrow(grid)
  n_by <- nrow(by_meta)
  G <- n_cf * n_by
  times <- batch$times
  n_times <- length(times)
  y_levels <- as_state_labels(batch$y_levels)
  n_states <- length(y_levels)
  variables <- batch$variables
  by <- batch$by
  n_sets <- length(state_sets)

  use_rt <- !is.null(time_map) &&
    (is_avg_time || identical(estimand, "time_in_state"))
  if (use_rt) {
    rt_w <- compute_mvn_realtime_integration_weights(
      times = times,
      time_map = time_map,
      baseline_time = baseline_time,
      target_times = target_times
    )
    if (is.null(rt_w)) {
      return(NULL)
    }
    visit_w <- rt_w$visit_w
    baseline_w <- rt_w$baseline_w
  } else {
    visit_w <- rep(1, n_times)
    baseline_w <- 0
  }

  # Baseline-anchor shares when `baseline_w != 0`:
  # - Constant `[G x n_sets]` matrix across draws for MVN, fixed supplied
  #   profiles, or counterfactual starting states (`p_var %in% names(variables)`).
  # - Per-draw `[D x (G * n_sets)]` matrix when resampled baseline weights
  #   `W_base [U_base x D]` are provided by bootstrap / FWB.
  anchor_mat <- NULL
  anchor_draw_mat <- NULL
  if (baseline_w != 0) {
    p_var <- batch$settings$p_var
    W_base <- if (!is.null(draw_baseline_weights)) {
      draw_baseline_weights
    } else {
      batch$W_base
    }
    if (!is.null(p_var) && p_var %in% names(variables)) {
      # Counterfactual scenario sets the starting state for every patient.
      anchor_mat <- matrix(0, nrow = G, ncol = n_sets)
      for (cf_i in seq_len(n_cf)) {
        set_st <- as_state_labels(grid[[p_var]][cf_i])
        g_rows <- ((cf_i - 1L) * n_by + 1L):(cf_i * n_by)
        for (s_i in seq_len(n_sets)) {
          if (set_st %in% as_state_labels(state_sets[[s_i]])) {
            anchor_mat[g_rows, s_i] <- 1
          }
        }
      }
    } else {
      if (is.null(p_var) || !p_var %in% names(batch$baseline_u)) {
        return(NULL)
      }
      start_labels <- as_state_labels(batch$baseline_u[[p_var]])
      u_to_by <- batch$by_setup$u_to_by
      U_base <- nrow(batch$baseline_u)
      if (anyNA(batch$baseline_u[[p_var]])) {
        miss_u <- batch$miss_u_base_idx
        p0_b <- batch$p0_weights_base
        s_labs <- batch$start_labels
        if (is.null(p0_b) || !length(miss_u) || !length(s_labs)) {
          return(NULL)
        }
        w_base <- if (!is.null(W_base)) {
          as.double(if (is.matrix(W_base)) W_base[, 1L] else W_base)
        } else {
          batch$w_base
        }
        S <- length(s_labs)
        per_draw_p0 <- is.matrix(p0_b) && ncol(p0_b) == D && D > 1L
        if (per_draw_p0) {
          anchor_draw_mat <- matrix(0, nrow = D, ncol = G * n_sets)
          for (s_i in seq_len(n_sets)) {
            set_labs <- as_state_labels(state_sets[[s_i]])
            sh_known <- numeric(n_by)
            in_known <- !is.na(batch$baseline_u[[p_var]]) & (start_labels %in% set_labs)
            for (u in which(in_known)) {
              sh_known[u_to_by[u]] <- sh_known[u_to_by[u]] + w_base[u]
            }
            sh_d <- matrix(sh_known, nrow = n_by, ncol = D)
            in_s <- which(s_labs %in% set_labs)
            if (length(in_s) > 0L) {
              for (im in seq_along(miss_u)) {
                u <- miss_u[im]
                rows_im <- (im - 1L) * S + in_s
                sh_d[u_to_by[u], ] <- sh_d[u_to_by[u], ] +
                  w_base[u] * colSums(p0_b[rows_im, , drop = FALSE])
              }
            }
            sh_t <- t(sh_d)
            s_off <- (s_i - 1L) * G
            for (cf_i in seq_len(n_cf)) {
              g_cols <- s_off + ((cf_i - 1L) * n_by + 1L):(cf_i * n_by)
              anchor_draw_mat[, g_cols] <- sh_t
            }
          }
        } else {
          p0_col <- as.double(p0_b[, 1L])
          anchor_mat <- matrix(0, nrow = G, ncol = n_sets)
          for (s_i in seq_len(n_sets)) {
            set_labs <- as_state_labels(state_sets[[s_i]])
            sh_by <- numeric(n_by)
            in_known <- !is.na(batch$baseline_u[[p_var]]) & (start_labels %in% set_labs)
            for (u in which(in_known)) {
              sh_by[u_to_by[u]] <- sh_by[u_to_by[u]] + w_base[u]
            }
            in_s <- which(s_labs %in% set_labs)
            if (length(in_s) > 0L) {
              for (im in seq_along(miss_u)) {
                u <- miss_u[im]
                rows_im <- (im - 1L) * S + in_s
                sh_by[u_to_by[u]] <- sh_by[u_to_by[u]] + w_base[u] * sum(p0_col[rows_im])
              }
            }
            anchor_mat[, s_i] <- rep.int(sh_by, times = n_cf)
          }
        }
      } else if (!is.null(W_base) && is.matrix(W_base) && ncol(W_base) == D && D > 1L) {
        anchor_draw_mat <- matrix(0, nrow = D, ncol = G * n_sets)
        for (s_i in seq_len(n_sets)) {
          in_set <- start_labels %in% as_state_labels(state_sets[[s_i]])
          if (!any(in_set)) {
            next
          }
          ind_mat <- matrix(0, nrow = n_by, ncol = U_base)
          idx_hit <- which(in_set)
          ind_mat[cbind(u_to_by[idx_hit], idx_hit)] <- 1
          # `[D x n_by]` anchor shares for state set `s_i`
          sh_t <- t(ind_mat %*% W_base)
          s_off <- (s_i - 1L) * G
          for (cf_i in seq_len(n_cf)) {
            g_cols <- s_off + ((cf_i - 1L) * n_by + 1L):(cf_i * n_by)
            anchor_draw_mat[, g_cols] <- sh_t
          }
        }
      } else {
        w_base <- if (!is.null(W_base)) {
          as.double(if (is.matrix(W_base)) W_base[, 1L] else W_base)
        } else {
          batch$w_base
        }
        anchor_mat <- matrix(0, nrow = G, ncol = n_sets)
        for (s_i in seq_len(n_sets)) {
          in_set <- start_labels %in% as_state_labels(state_sets[[s_i]])
          if (!any(in_set)) {
            next
          }
          sh_by <- numeric(n_by)
          idx_hit <- which(in_set)
          grp_hit <- u_to_by[idx_hit]
          w_hit <- w_base[idx_hit]
          for (hi in seq_along(idx_hit)) {
            sh_by[grp_hit[hi]] <- sh_by[grp_hit[hi]] + w_hit[hi]
          }
          anchor_mat[, s_i] <- rep.int(sh_by, times = n_cf)
        }
      }
    }
  }

  # Helper: build `[D x (G * n_sets)]` state-time totals via one dense BLAS
  # multiply `draw_mat %*% W_op` plus optional baseline-anchor offset.
  compute_state_time_totals <- function() {
    n_src <- G * n_times * n_states
    W_op <- matrix(0, nrow = n_src, ncol = G * n_sets)
    g_seq_1 <- seq_len(G)
    for (s_i in seq_len(n_sets)) {
      k_idx <- match(as_state_labels(state_sets[[s_i]]), y_levels)
      k_idx <- k_idx[!is.na(k_idx)]
      if (length(k_idx) == 0L) {
        next
      }
      col_block <- (s_i - 1L) * G + g_seq_1
      for (k in k_idx) {
        k_off <- G * n_times * (k - 1L)
        for (t_i in seq_len(n_times)) {
          w_t <- visit_w[t_i]
          if (w_t == 0) {
            next
          }
          row_block <- g_seq_1 + G * (t_i - 1L) + k_off
          W_op[cbind(row_block, col_block)] <- w_t
        }
      }
    }
    totals_mat <- draw_mat %*% W_op
    if (baseline_w != 0) {
      if (!is.null(anchor_draw_mat)) {
        totals_mat <- totals_mat + baseline_w * anchor_draw_mat
      } else if (!is.null(anchor_mat)) {
        anchor_vec <- baseline_w * as.vector(anchor_mat)
        if (any(anchor_vec != 0)) {
          totals_mat <- totals_mat + rep(anchor_vec, each = D)
        }
      }
    }
    totals_mat
  }

  # --- Case 1: avg_state_time() ---
  if (is_avg_time) {
    totals_mat <- compute_state_time_totals()
    s_seq <- rep(names(state_sets), each = G)
    g_seq <- rep(seq_len(G), times = n_sets)
    cf_seq <- ((g_seq - 1L) %/% n_by) + 1L
    by_seq <- ((g_seq - 1L) %% n_by) + 1L
    cells_meta <- data.frame(state_set = s_seq, stringsAsFactors = FALSE)
    for (v in names(grid)) {
      cells_meta[[v]] <- grid[[v]][cf_seq]
    }
    if (!is.null(by)) {
      for (bcol in by) {
        cells_meta[[bcol]] <- by_meta[[bcol]][by_seq]
      }
    }
    if (!is.null(time_unit)) {
      cells_meta$time_unit <- time_unit
    }
    return(list(draw_mat = totals_mat, cells = cells_meta))
  }

  # --- Case 2: avg_comparisons(estimand = "sop" | "time_in_state") ---
  if (length(variables) != 1L || n_cf < 2L) {
    return(NULL)
  }
  varname <- names(variables)[1L]
  values <- variables[[1L]]
  ref_val <- values[1L]
  comp_vals <- values[-1L]
  n_comp <- length(comp_vals)

  if (identical(estimand, "sop")) {
    n_block <- n_by * n_times
    out_mat <- matrix(0, nrow = D, ncol = n_sets * n_comp * n_block)
    meta_list <- vector("list", n_sets * n_comp)

    ref_g <- seq_len(n_by)
    t_offsets <- (seq_len(n_times) - 1L) * G
    ref_gt <- as.integer(outer(ref_g, t_offsets, "+"))
    comp_gt_list <- lapply(seq_len(n_comp), function(c_i) {
      comp_g <- (c_i * n_by + 1L):((c_i + 1L) * n_by)
      as.integer(outer(comp_g, t_offsets, "+"))
    })

    gt_stride <- G * n_times
    sum_gt_states <- function(gt_idx, k_idx) {
      if (length(k_idx) == 0L) {
        return(matrix(0, nrow = D, ncol = length(gt_idx)))
      }
      acc <- draw_mat[, gt_idx + gt_stride * (k_idx[1L] - 1L), drop = FALSE]
      if (length(k_idx) > 1L) {
        for (j in seq.int(2L, length(k_idx))) {
          acc <- acc + draw_mat[, gt_idx + gt_stride * (k_idx[j] - 1L), drop = FALSE]
        }
      }
      acc
    }

    by_seq <- rep(seq_len(n_by), times = n_times)
    t_seq <- rep(times, each = n_by)
    cursor <- 1L
    m_i <- 1L
    for (s_i in seq_len(n_sets)) {
      k_idx <- match(as_state_labels(state_sets[[s_i]]), y_levels)
      k_idx <- k_idx[!is.na(k_idx)]
      ref_mat <- sum_gt_states(ref_gt, k_idx)
      for (c_i in seq_len(n_comp)) {
        comp_mat <- sum_gt_states(comp_gt_list[[c_i]], k_idx)
        out_mat[, cursor:(cursor + n_block - 1L)] <- comparison_value(
          hi = comp_mat,
          lo = ref_mat,
          comparison = comparison
        )
        cursor <- cursor + n_block

        m_df <- data.frame(
          estimand = rep("sop", n_block),
          time = t_seq,
          state_set = rep(names(state_sets)[s_i], n_block),
          term = rep(varname, n_block),
          reference_level = rep(ref_val, n_block),
          comparison_level = rep(comp_vals[c_i], n_block),
          contrast = rep(
            comparison_contrast_label(comp_vals[c_i], ref_val, comparison),
            n_block
          ),
          comparison = rep(comparison, n_block),
          stringsAsFactors = FALSE
        )
        if (!is.null(by)) {
          for (bcol in by) {
            m_df[[bcol]] <- by_meta[[bcol]][by_seq]
          }
        }
        meta_list[[m_i]] <- m_df
        m_i <- m_i + 1L
      }
    }
    cells_meta <- bind_rows_fill(meta_list)
    if (!is.null(time_unit)) {
      cells_meta$time_unit <- time_unit
    }
    cells_meta <- restore_observed_by_names(cells_meta, variables)
    return(list(draw_mat = out_mat, cells = cells_meta))
  }

  if (identical(estimand, "time_in_state")) {
    totals_mat <- compute_state_time_totals()
    out_mat <- matrix(0, nrow = D, ncol = n_sets * n_comp * n_by)
    meta_list <- vector("list", n_sets * n_comp)
    ref_g <- seq_len(n_by)
    cursor <- 1L
    m_i <- 1L
    for (s_i in seq_len(n_sets)) {
      s_off <- (s_i - 1L) * G
      ref_tot <- totals_mat[, s_off + ref_g, drop = FALSE]
      for (c_i in seq_len(n_comp)) {
        comp_g <- (c_i * n_by + 1L):((c_i + 1L) * n_by)
        comp_tot <- totals_mat[, s_off + comp_g, drop = FALSE]
        out_mat[, cursor:(cursor + n_by - 1L)] <- comparison_value(
          hi = comp_tot,
          lo = ref_tot,
          comparison = comparison
        )
        cursor <- cursor + n_by

        m_df <- data.frame(
          estimand = rep("time_in_state", n_by),
          state_set = rep(names(state_sets)[s_i], n_by),
          term = rep(varname, n_by),
          reference_level = rep(ref_val, n_by),
          comparison_level = rep(comp_vals[c_i], n_by),
          contrast = rep(
            comparison_contrast_label(comp_vals[c_i], ref_val, comparison),
            n_by
          ),
          comparison = rep(comparison, n_by),
          stringsAsFactors = FALSE
        )
        if (!is.null(by)) {
          for (bcol in by) {
            m_df[[bcol]] <- by_meta[[bcol]]
          }
        }
        meta_list[[m_i]] <- m_df
        m_i <- m_i + 1L
      }
    }
    cells_meta <- bind_rows_fill(meta_list)
    if (!is.null(time_unit)) {
      cells_meta$time_unit <- time_unit
    }
    cells_meta <- restore_observed_by_names(cells_meta, variables)
    return(list(draw_mat = out_mat, cells = cells_meta))
  }

  NULL
}

# Save/restore `.Random.seed` helper so a fast MVN path that falls back after
# drawing `beta_draws` (for example on crossed thresholds) leaves the caller's
# RNG stream untouched for the reference path to replay identical draws.
mvn_snapshot_rng_state <- function() {
  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  list(
    has_seed = has_seed,
    seed = if (has_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  )
}

mvn_restore_rng_state <- function(state) {
  if (isTRUE(state$has_seed)) {
    assign(".Random.seed", state$seed, envir = .GlobalEnv)
  } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    rm(".Random.seed", envir = .GlobalEnv)
  }
  invisible(NULL)
}

# Shared eligibility check for matrix-level MVN reduction on `mostr_fit`, `orm`, and `vglm`.
mvn_model_supports_fast_path <- function(model, settings) {
  if (!mostr_use_fast_path()) {
    return(FALSE)
  }
  if (!is.null(settings$p2_var)) {
    return(FALSE)
  }
  model_chk <- if (inherits(model, "robcov_vglm")) model$vglm_fit else model
  is_orm <- inherits(model_chk, c("mostr_fit", "orm")) && !inherits(model_chk, "blrm")
  is_vglm <- inherits(model_chk, "vglm") &&
    methods::is(model_chk, "vglm") &&
    isTRUE(tryCatch(
      !is.null(methods::slot(model_chk, "constraints")),
      error = function(e) FALSE
    ))
  is_orm || is_vglm
}

# Shared post-reduction helper for matrix-reduced `avg_state_time()` and linear
# `avg_comparisons()` results (used by both MVN and batched bootstrap/FWB).
finalize_reduced_draw_matrix_result <- function(
  object,
  reduced,
  n_draws,
  method,
  engine,
  conf_level,
  conf_type,
  return_draws,
  n_threads,
  result_class = class(object),
  extra_attrs = NULL
) {
  key_cols <- intersect(names(reduced$cells), names(object))
  obj_key <- as.character(split_key(as.data.frame(object), key_cols, keep_na = TRUE))
  cel_key <- as.character(split_key(reduced$cells, key_cols, keep_na = TRUE))
  if (anyDuplicated(obj_key) || anyDuplicated(cel_key)) {
    return(NULL)
  }
  perm <- match(obj_key, cel_key)
  if (anyNA(perm)) {
    return(NULL)
  }

  draw_values <- reduced$draw_mat[, perm, drop = FALSE]
  D <- nrow(draw_values)
  summary_stats <- summarize_sop_draw_matrix_fast(
    draw_values = draw_values,
    conf_level = conf_level,
    conf_type = conf_type,
    point_estimates = object$estimate,
    n_threads = n_threads,
    warn_undefined = TRUE
  )

  result <- as.data.frame(object)
  result$conf.low <- summary_stats$conf.low
  result$conf.high <- summary_stats$conf.high
  result$std.error <- summary_stats$std.error
  result <- order_estimate_columns(result)
  for (a in setdiff(
    names(attributes(object)),
    c(
      "names",
      "row.names",
      "class",
      "draws",
      "analytical",
      "baseline_anchor_draws"
    )
  )) {
    attr(result, a) <- attr(object, a)
  }
  attr(result, "n_draws") <- n_draws
  attr(result, "n_successful") <- D
  attr(result, "conf_level") <- conf_level
  attr(result, "conf_type") <- conf_type
  attr(result, "method") <- method
  attr(result, "engine") <- engine
  if (!is.null(extra_attrs)) {
    for (nm in names(extra_attrs)) {
      attr(result, nm) <- extra_attrs[[nm]]
    }
  }
  if (isTRUE(return_draws)) {
    attr(result, "draws") <- sop_draw_matrix_to_df(
      draw_values,
      object,
      seq_len(D)
    )
  } else {
    attr(result, "draws") <- NULL
  }
  class(result) <- result_class
  result
}

# Fast matrix-level MVN path for `inferences_avg_time()` (`avg_state_time()`).
# Eliminates materializing a `[D * G * T * K]` intermediate `avg_sops` draw
# data.frame by reducing `draw_mat [D x (G * T * K)]` directly to `[D x (G * S)]`.
inferences_mvn_avg_state_time_fast <- function(
  object,
  n_draws,
  vcov,
  workers,
  conf_level,
  conf_type,
  return_draws
) {
  args <- attr(object, "time_args")
  avg_args <- attr(object, "avg_args")
  model <- attr(object, "model")
  newdata_pred <- attr(object, "newdata_pred")
  if (
    is.null(args) ||
      is.null(avg_args) ||
      is.null(model) ||
      is.null(newdata_pred) ||
      length(args$extra_args) > 0L
  ) {
    return(NULL)
  }
  settings <- markov_result_settings(object)
  if (!mvn_model_supports_fast_path(model, settings)) {
    return(NULL)
  }
  state_sets <- args$state_sets
  if (!is.list(state_sets) || length(state_sets) == 0L || is.null(names(state_sets))) {
    return(NULL)
  }

  variables <- avg_args$variables
  by <- avg_args$by
  times <- avg_args$times
  grid <- create_counterfactual_grid(variables)
  n_cf <- nrow(grid)
  if (nrow(newdata_pred) %% n_cf != 0L) {
    return(NULL)
  }
  n_each <- nrow(newdata_pred) %/% n_cf

  if (!is.null(args$time_map) && !is.null(times)) {
    rt_chk <- compute_mvn_realtime_integration_weights(
      times = times,
      time_map = args$time_map,
      baseline_time = args$baseline_time,
      target_times = args$target_times
    )
    if (is.null(rt_chk)) {
      return(NULL)
    }
  }

  rng_state <- mvn_snapshot_rng_state()
  beta_draws <- generate_sop_coefficient_draws(
    model = model,
    n_draws = n_draws,
    vcov = vcov
  )

  model_chk <- if (inherits(model, "robcov_vglm")) model$vglm_fit else model
  batch <- inferences_simulation_fast(
    object = NULL,
    model_chk = model_chk,
    beta_draws = beta_draws,
    newdata_pred = newdata_pred,
    is_avg = TRUE,
    grid = grid,
    variables = variables,
    by = by,
    times = times,
    settings = settings,
    n_cf = n_cf,
    n_each = n_each,
    group_cols = NULL,
    object_keys = NULL,
    workers = workers,
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = FALSE,
    return_matrix_only = TRUE,
    newdata_supplied = isTRUE(attr(object, "newdata_supplied")),
    base_newdata = attr(object, "newdata_orig"),
    model_full = model
  )
  if (is.null(batch)) {
    mvn_restore_rng_state(rng_state)
    return(NULL)
  }

  reduced <- reduce_mvn_avg_sops_batch_to_metric(
    batch = batch,
    estimand = "time_in_state",
    state_sets = state_sets,
    time_map = args$time_map,
    baseline_time = args$baseline_time,
    target_times = args$target_times,
    time_unit = args$time_unit,
    is_avg_time = TRUE
  )
  if (is.null(reduced)) {
    mvn_restore_rng_state(rng_state)
    return(NULL)
  }

  result <- finalize_reduced_draw_matrix_result(
    object = object,
    reduced = reduced,
    n_draws = n_draws,
    method = "mvn",
    engine = "mvn",
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = return_draws,
    n_threads = batch$n_threads,
    result_class = c("markov_avg_state_time", "data.frame")
  )
  if (is.null(result)) {
    mvn_restore_rng_state(rng_state)
    return(NULL)
  }
  result
}

# Fast matrix-level MVN path for `inferences_avg_comparisons_linear()`
# (`avg_comparisons(estimand = "sop" | "time_in_state")`). Eliminates
# materializing a `[D * G * T * K]` intermediate `avg_sops` draw data.frame.
inferences_mvn_avg_comparisons_linear_fast <- function(
  object,
  n_draws,
  vcov,
  workers,
  conf_level,
  conf_type,
  return_draws
) {
  args <- attr(object, "comparison_args")
  avg_args <- attr(object, "avg_args")
  model <- attr(object, "model")
  newdata_pred <- attr(object, "newdata_pred")
  if (
    is.null(args) ||
      is.null(avg_args) ||
      is.null(model) ||
      is.null(newdata_pred) ||
      length(args$extra_args) > 0L ||
      !args$estimand %in% c("sop", "time_in_state")
  ) {
    return(NULL)
  }
  settings <- markov_result_settings(object)
  if (!mvn_model_supports_fast_path(model, settings)) {
    return(NULL)
  }
  state_sets <- args$state_sets
  if (!is.list(state_sets) || length(state_sets) == 0L || is.null(names(state_sets))) {
    return(NULL)
  }

  variables <- avg_args$variables
  by <- avg_args$by
  times <- avg_args$times
  if (length(variables) != 1L) {
    return(NULL)
  }
  grid <- create_counterfactual_grid(variables)
  n_cf <- nrow(grid)
  if (n_cf < 2L || nrow(newdata_pred) %% n_cf != 0L) {
    return(NULL)
  }
  n_each <- nrow(newdata_pred) %/% n_cf

  if (
    identical(args$estimand, "time_in_state") &&
      !is.null(args$time_map) &&
      !is.null(times)
  ) {
    rt_chk <- compute_mvn_realtime_integration_weights(
      times = times,
      time_map = args$time_map,
      baseline_time = args$baseline_time,
      target_times = args$target_times
    )
    if (is.null(rt_chk)) {
      return(NULL)
    }
  }

  rng_state <- mvn_snapshot_rng_state()
  beta_draws <- generate_sop_coefficient_draws(
    model = model,
    n_draws = n_draws,
    vcov = vcov
  )

  model_chk <- if (inherits(model, "robcov_vglm")) model$vglm_fit else model
  batch <- inferences_simulation_fast(
    object = NULL,
    model_chk = model_chk,
    beta_draws = beta_draws,
    newdata_pred = newdata_pred,
    is_avg = TRUE,
    grid = grid,
    variables = variables,
    by = by,
    times = times,
    settings = settings,
    n_cf = n_cf,
    n_each = n_each,
    group_cols = NULL,
    object_keys = NULL,
    workers = workers,
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = FALSE,
    return_matrix_only = TRUE,
    newdata_supplied = isTRUE(attr(object, "newdata_supplied")),
    base_newdata = attr(object, "newdata_orig"),
    model_full = model
  )
  if (is.null(batch)) {
    mvn_restore_rng_state(rng_state)
    return(NULL)
  }

  reduced <- reduce_mvn_avg_sops_batch_to_metric(
    batch = batch,
    estimand = args$estimand,
    state_sets = state_sets,
    comparison = args$comparison,
    time_map = args$time_map,
    baseline_time = args$baseline_time,
    target_times = args$target_times,
    time_unit = args$time_unit,
    is_avg_time = FALSE
  )
  if (is.null(reduced)) {
    mvn_restore_rng_state(rng_state)
    return(NULL)
  }

  result <- finalize_reduced_draw_matrix_result(
    object = object,
    reduced = reduced,
    n_draws = n_draws,
    method = "mvn",
    engine = "mvn",
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = return_draws,
    n_threads = batch$n_threads,
    result_class = class(object)
  )
  if (is.null(result)) {
    mvn_restore_rng_state(rng_state)
    return(NULL)
  }
  result
}
