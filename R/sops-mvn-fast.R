# Fast compiled factorized MVN simulation inference for `orm` and `vglm` fits.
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

  if (inherits(model_chk, "orm") && !inherits(model_chk, "blrm")) {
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
# SD, Inf/-Inf handling, and Wald centering semantics.
summarize_sop_draw_matrix_fast <- function(
  draw_values,
  conf_level,
  conf_type,
  point_estimates,
  n_threads = 1L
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
  data.frame(
    conf.low = as.numeric(res$conf.low),
    conf.high = as.numeric(res$conf.high),
    std.error = as.numeric(res$std.error)
  )
}

# Fast compiled factorized MVN path for `inferences_simulation()` (`sops` and
# `avg_sops`, which also drives `avg_state_time` and linear `avg_comparisons`).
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
  return_draws
) {
  if (!mostr_use_fast_path()) {
    return(NULL)
  }
  if (!is.null(settings$p2_var)) {
    return(NULL)
  }
  is_orm <- inherits(model_chk, "orm") && !inherits(model_chk, "blrm")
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
        exclude_cols = setdiff(var_names, unique(c(by, settings$p_var)))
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

    plan <- compile_sop_factorized_plan(
      model = model_chk,
      newdata_u = newdata_u_cf,
      times = times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE
    )
    if (is.null(plan) || factorized_plan_bytes(plan) > max_plan_bytes) {
      return(NULL)
    }

    coefs <- beta_draws_to_factorized_coefs(beta_draws, plan, model_chk)
    if (is.null(coefs)) {
      return(NULL)
    }

    # Map C++ column layout [G x T x K] -> `object_keys` order once.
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

    res <- cpp_run_sop_factorized_batch(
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
      n_threads = n_threads
    )

    # Preserve exact crossed-threshold and failure diagnostics from the
    # reference simulation path whenever any draw crosses or fails.
    if (any(res$cross_visit > 0L) || any(res$error_code != 0L)) {
      return(NULL)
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
    }
    return(final_result)
  }

  # Individual `sops()` MVN path (`output_mode = 1L` on deduplicated profiles).
  dedup <- if (nrow(newdata_pred) > 1L) {
    deduplicate_sop_profiles(model_chk, newdata_pred, settings)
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

  newdata_u_prep <- prepare_prediction_rows(model_chk, newdata_u, settings)
  validate_fast_previous_state_support(model_chk, settings)

  plan <- compile_sop_factorized_plan(
    model = model_chk,
    newdata_u = newdata_u_prep,
    times = times,
    settings = settings,
    profile_counts = prof_counts,
    rows_prepared = TRUE
  )
  if (is.null(plan) || factorized_plan_bytes(plan) > max_plan_bytes) {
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

  coefs <- beta_draws_to_factorized_coefs(beta_draws, plan, model_chk)
  if (is.null(coefs)) {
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

  res <- cpp_run_sop_factorized_batch(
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
    n_threads = n_threads
  )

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
  is_orm <- inherits(model_fast, "orm") && !inherits(model_fast, "blrm")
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
      )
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

  by_totals <- as.numeric(tabulate(
    rep(by_setup$u_to_by, times = base_counts),
    nbins = n_by
  ))
  w_base <- base_counts / by_totals[by_setup$u_to_by]
  row_weights <- matrix(w_base, nrow = U_base, ncol = 1L)
  prof_counts <- rep.int(as.integer(base_counts), times = n_cf)

  plan <- compile_sop_factorized_plan(
    model = model_fast,
    newdata_u = newdata_u_cf,
    times = resolved_times,
    settings = settings,
    profile_counts = prof_counts,
    rows_prepared = TRUE
  )
  if (is.null(plan) || factorized_plan_bytes(plan) > execution_plan_max_bytes()) {
    return(NULL)
  }

  coefs <- beta_draws_to_factorized_coefs(beta_draws, plan, model_fast)
  if (is.null(coefs)) {
    return(NULL)
  }

  D <- nrow(beta_draws)
  n_threads <- mostr_resolve_threads(workers = workers, use_option = FALSE)

  res <- cpp_run_sop_factorized_batch(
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
    n_threads = n_threads
  )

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
  is_orm <- inherits(model_fast, "orm") && !inherits(model_fast, "blrm")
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
      exclude_cols = setdiff(var_names, settings$p_var)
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

  plan <- compile_sop_factorized_plan(
    model = model_fast,
    newdata_u = newdata_u_cf_prep,
    times = setup$times,
    settings = settings,
    profile_counts = prof_counts,
    rows_prepared = TRUE
  )
  if (is.null(plan) || factorized_plan_bytes(plan) > max_plan_bytes) {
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

  coefs <- beta_draws_to_factorized_coefs(beta_draws, plan, model_fast)
  if (is.null(coefs)) {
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
    # Map every row of `object` to its corresponding row in `u_template` using
    # `rowid` / `rowidcf` (mapped to `1..U_base` via `base_map`) + key cols.
    u_arr0 <- array(
      as.double(run_sop_factorized_point(
        plan = plan,
        Gamma = get_effective_coefs(model_fast),
        output_mode = 1L
      )),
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

  res <- cpp_run_sop_factorized_batch(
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
    n_threads = n_threads
  )

  if (any(res$cross_visit > 0L) || any(res$error_code != 0L)) {
    return(NULL)
  }

  state_labs <- as_state_labels(settings$y_levels)
  arr_dims <- c(plan$U, plan$T, plan$K)
  arr_dn <- list(NULL, plan$times, state_labs)
  vals_u_list <- vector("list", D)
  for (d in seq_len(D)) {
    arr_d <- array(res$values[d, ], dim = arr_dims, dimnames = arr_dn)
    vals_u_list[[d]] <- if (can_dedup_base) {
      profile_rows_from_stacked_sops(arr_d, setup_u, reducer, args)$estimate
    } else {
      reduce_draw(arr_d)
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
