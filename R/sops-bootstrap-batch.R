# Batched C++ bootstrap and FWB SOP / state-time / comparison inference engine.
#
# Replaces the per-draw R loop (`predict_markov_sops()` + model-matrix rebuilds
# x 1,000 draws + `data.table` reductions) with:
# 1. Exact RNG-parity patient multiplicity / FWB weight matrices (lazy ID table
#    materialization only on rare fallback draws).
# 2. One batched C++ native refit call (`mostr_bootstrap_refit_batch()`).
# 3. Profile deduplication + pre-built factorized design + one OpenMP-parallel
#    C++ call (`cpp_run_sop_factorized_batch()`) supporting per-draw weights,
#    shifted `splines::ns()` / `rms::rcs()` knots, and direct matrix-level
#    reduction via the shared helpers in `R/sops-mvn-fast.R`.
# 4. Exact per-draw R fallback for any draw with dropped outcome/factor support
#    or solver failure, preserving identical warnings, errors, and draw parity.

# Fast matrix-based pre-refit checks matching `check_bootstrap_starting_states()`
# and `check_bootstrap_by_groups()` with identical error messages.
check_bootstrap_starting_states_mat <- function(
  pat_mult,
  unique_ids,
  refit_data,
  id_var,
  state_cols,
  starting_states
) {
  starting <- unique(unlist(
    lapply(starting_states, as_state_labels),
    use.names = FALSE
  ))
  starting <- starting[!is.na(starting)]
  if (length(starting) == 0L) {
    return(invisible(NULL))
  }
  cols <- intersect(state_cols, names(refit_data))
  patients <- as.character(unique_ids)
  row_patient <- match(as.character(refit_data[[id_var]]), patients)
  holds <- matrix(0, nrow = length(patients), ncol = length(starting))
  for (col in cols) {
    st_idx <- match(as_state_labels(refit_data[[col]]), starting)
    keep <- !is.na(st_idx) & !is.na(row_patient)
    if (any(keep)) {
      holds[cbind(row_patient[keep], st_idx[keep])] <- 1
    }
  }
  present_mat <- crossprod(holds, (pat_mult > 0L) * 1.0) > 0
  missing_counts <- rowSums(!present_mat)
  names(missing_counts) <- starting
  missing_counts <- missing_counts[missing_counts > 0L]
  if (length(missing_counts) == 0L) {
    return(invisible(NULL))
  }
  states <- names(missing_counts)
  columns <- vapply(
    names(starting_states),
    function(column) {
      hits <- intersect(as_state_labels(starting_states[[column]]), states)
      if (length(hits) == 0L) return(NA_character_)
      paste0("`", column, "` = ", paste(hits, collapse = ", "))
    },
    character(1)
  )
  columns <- columns[!is.na(columns)]
  one <- length(states) == 1L
  mostr_abort(
    "The ordinary bootstrap left out every patient who was ever in ",
    bootstrap_count_text(missing_counts, ncol(pat_mult)),
    ", while the prediction profiles start from ",
    paste(columns, collapse = " and "),
    ". The refit of such a resample has no estimate for leaving ",
    if (one) "that state" else "those states",
    ", so it can't predict for profiles that start there. Use ",
    "`method = \"fwb\"`, which keeps every patient in every refit, or ",
    "remove profiles starting in ",
    if (one) "that state" else "those states",
    " from `newdata`."
  )
}

check_bootstrap_by_groups_mat <- function(
  pat_mult,
  unique_ids,
  baseline_data,
  id_var,
  by
) {
  if (is.null(by)) {
    return(invisible(NULL))
  }
  complete <- stats::complete.cases(baseline_data[, by, drop = FALSE])
  ids <- as.character(baseline_data[[id_var]])[complete]
  labels <- do.call(
    paste,
    c(
      lapply(by, function(col) {
        paste(
          observed_by_label(col),
          "=",
          as.character(baseline_data[[col]][complete])
        )
      }),
      sep = ", "
    )
  )
  groups <- unique(labels)
  patients <- as.character(unique_ids)
  p_idx <- match(ids, patients)
  g_idx <- match(labels, groups)
  holds <- matrix(0, nrow = length(patients), ncol = length(groups))
  keep <- !is.na(p_idx) & !is.na(g_idx)
  if (any(keep)) {
    holds[cbind(p_idx[keep], g_idx[keep])] <- 1
  }
  present_mat <- crossprod(holds, (pat_mult > 0L) * 1.0) > 0
  missing_counts <- rowSums(!present_mat)
  names(missing_counts) <- groups
  missing_counts <- missing_counts[missing_counts > 0L]
  if (length(missing_counts) == 0L) {
    return(invisible(NULL))
  }
  shown <- utils::head(missing_counts, 5L)
  mostr_abort(
    "The ordinary bootstrap left out every patient of ",
    paste0(
      "`",
      names(shown),
      "` in ",
      shown,
      " of ",
      ncol(pat_mult),
      " resamples",
      collapse = "; "
    ),
    if (length(missing_counts) > length(shown)) "; and other groups",
    ", so those groups' intervals would rest on fewer resamples. Use ",
    "`method = \"fwb\"`, which keeps every patient in every refit, or ",
    "combine small groups."
  )
}

# Report crossed thresholds and failed draws for a batched bootstrap/FWB run.
report_batch_bootstrap_draw_status <- function(
  failed,
  failure_reasons,
  crossed_list,
  n_boot
) {
  stop_crossed_threshold_draws(crossed_list, "bootstrap samples", "sample")

  n_failed <- sum(failed)
  if (n_failed == n_boot) {
    first_r <- failure_reasons[1L]
    first_text <- paste0(
      " The first failure (draw 1)",
      if (is.na(first_r)) "." else paste0(": ", first_r)
    )
    mostr_abort("All bootstrap iterations failed.", first_text)
  }
  if (n_failed > 0L) {
    first_idx <- which(failed)[1L]
    first_r <- failure_reasons[first_idx]
    n_left <- n_boot - n_failed
    warning(
      n_failed,
      " of the ",
      n_boot,
      " bootstrap draws failed and ",
      if (n_failed == 1L) "was" else "were",
      " left out, so the confidence intervals rest on the other ",
      n_left,
      if (n_left == 1L) " draw." else " draws.",
      " The first failure (draw ",
      first_idx,
      ")",
      if (is.na(first_r)) "." else paste0(": ", first_r),
      call. = FALSE
    )
  }
  invisible(NULL)
}

# Check whether an inference call qualifies for the batched C++ native bootstrap
# / FWB fast path. Runs strictly single-threaded when `workers` is NULL or 1,
# and uses `min(workers, omp_cap)` C++ OpenMP threads directly when `workers > 1`
# (avoiding heavy R `future` process spawning).
can_use_sop_bootstrap_batch <- function(model, settings, workers = NULL) {
  if (!mostr_use_fast_path()) {
    return(FALSE)
  }
  if (!isTRUE(getOption("mostr.sop_bootstrap_batch", TRUE))) {
    return(FALSE)
  }
  if (!is.null(settings$p2_var)) {
    return(FALSE)
  }
  # Respect test mocks of bootstrap helpers (e.g., local_mocked_bindings in
  # test-bootstrap-missing-start-state.R) by falling back when any hook is
  # replaced with a closure outside this package namespace.
  ns <- topenv()
  if (
    !identical(environment(fast_group_bootstrap), ns) ||
      !identical(environment(generate_fwb_bootstrap_weights), ns) ||
      !identical(environment(update_bootstrap_model), ns) ||
      !identical(environment(apply_to_bootstrap), ns) ||
      !identical(environment(apply_to_fwb_bootstrap), ns) ||
      !identical(environment(bootstrap_analysis_wrapper), ns)
  ) {
    return(FALSE)
  }
  mostr_can_fast_bootstrap(model) || mostr_can_fast_nonpo_bootstrap(model)
}

# Core batched C++ engine for `avg_sops` bootstrap & FWB draws.
# Returns either:
# - When `return_matrix_only = TRUE`: compact list with `draw_mat [D_ok x (G*T*K)]`,
#   `W_base_ok [U_base x D_ok]`, `baseline_u`, `by_setup`, `grid`, `times`,
#   `y_levels`, `n_successful`, `fallback_anchors` (for real-time reductions without
#   materializing 448k-row intermediate data frames!).
# - When `return_matrix_only = FALSE`: full summarized `markov_avg_sops` result.
inferences_bootstrap_avg_sops_fast <- function(
  object,
  method,
  n_boot,
  workers = NULL,
  conf_level,
  conf_type,
  return_draws,
  use_coefstart,
  return_matrix_only = FALSE
) {
  model <- attr(object, "model")
  prediction_data <- attr(object, "newdata_pred")
  newdata_supplied <- isTRUE(attr(object, "newdata_supplied"))
  avg_args <- attr(object, "avg_args")
  settings <- markov_result_settings(object)
  y_levels <- settings$y_levels
  variables <- avg_args$variables
  by <- avg_args$by
  times <- avg_args$times
  id_var <- settings$id_var

  refit_data <- stored_refit_bootstrap_data(object, model)
  validate_refit_bootstrap_data(refit_data, id_var, settings$time_var)
  first_followup_time <-
    markov_model_starting_profile_metadata(model)$first_followup_time

  is_nonpo <- mostr_is_nonpo_fit(model)
  mostr_ctx <- if (is_nonpo) {
    mostr_nonpo_build_bootstrap_context(model, refit_data, id_var)
  } else {
    mostr_build_bootstrap_context(model, refit_data, id_var)
  }
  if (is.null(mostr_ctx)) {
    return(NULL)
  }

  # Extract the original baseline profiles (one per patient, or supplied profiles).
  grid <- create_counterfactual_grid(variables)
  n_cf <- nrow(grid)
  if (newdata_supplied) {
    if (is.null(prediction_data) || nrow(prediction_data) %% n_cf != 0L) {
      mostr_abort("Stored prediction data is not aligned with counterfactual grid.")
    }
    n_each <- nrow(prediction_data) %/% n_cf
    baseline_orig <- prediction_data[seq_len(n_each), , drop = FALSE]
  } else {
    baseline_orig <- markov_bootstrap_starting_rows(
      refit_data,
      id_var = id_var,
      time_var = settings$time_var,
      first_followup_time = first_followup_time
    )
    baseline_orig <- add_observed_by_columns(baseline_orig, variables, by)
  }

  # Deduplicate baseline profiles on (model vars excluding set `variables`, by, p_var).
  dedup_base <- deduplicate_sop_profiles(
    model,
    baseline_orig,
    settings,
    extra_keep_cols = unique(c(by, settings$p_var)),
    exclude_cols = setdiff(names(variables), unique(c(by, settings$p_var)))
  )
  if (is.null(dedup_base)) {
    return(NULL)
  }
  baseline_u <- baseline_orig[dedup_base$first_idx, , drop = FALSE]
  by_setup <- factorized_by_group_setup(baseline_u, variables, by)
  U_base <- nrow(baseline_u)
  n_by <- by_setup$n_by
  G <- n_cf * n_by

  # Stack counterfactual scenarios on deduplicated baseline profiles ONLY.
  newdata_u_cf <- create_counterfactual_data(
    by_setup$baseline_u,
    grid,
    variables,
    by = by
  )
  stop_absorbing_start(newdata_u_cf, settings, source = "rows")
  newdata_u_cf <- prepare_prediction_rows(model, newdata_u_cf, settings)
  validate_fast_previous_state_support(model, settings)

  prof_counts <- rep.int(as.integer(dedup_base$counts), times = n_cf)
  plan <- if (is_nonpo) {
    compile_sop_nonpo_plan(
      model = model,
      newdata_u = newdata_u_cf,
      times = times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE
    )
  } else {
    compile_sop_factorized_plan(
      model = model,
      newdata_u = newdata_u_cf,
      times = times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE
    )
  }
  if (is.null(plan)) {
    return(NULL)
  }

  # Verify patient ID alignment BEFORE consuming RNG.
  refit_unique_ids <- unique(refit_data[[id_var]])
  ctx_idx <- match(mostr_ctx$pat_ids, as.character(refit_unique_ids))
  if (anyNA(ctx_idx)) {
    return(NULL)
  }

  # Now emit warnings & consume RNG stream (exact parity with baseline).
  if (newdata_supplied && method == "fwb") {
    warn_fixed_profile_bootstrap_weights("FWB")
  }

  if (method == "bootstrap") {
    samp <- bootstrap_sample_matrix(refit_data, id_var = id_var, n_boot = n_boot)
    unique_ids <- samp$unique_ids
    pat_weights_raw <- samp$pat_mult
    storage.mode(pat_weights_raw) <- "double"

    previous_cols <- c(settings$p_var, settings$p2_var)
    check_bootstrap_starting_states_mat(
      pat_mult = samp$pat_mult,
      unique_ids = unique_ids,
      refit_data = refit_data,
      id_var = id_var,
      state_cols = previous_cols,
      starting_states = bootstrap_starting_states(
        profiles = if (newdata_supplied) prediction_data,
        state_vars = previous_cols
      )
    )
    if (!newdata_supplied && !is.null(by)) {
      check_bootstrap_by_groups_mat(
        pat_mult = samp$pat_mult,
        unique_ids = unique_ids,
        baseline_data = baseline_orig,
        id_var = id_var,
        by = by
      )
    }
  } else {
    samp <- fwb_weight_matrix(refit_data, id_var = id_var, n_boot = n_boot)
    unique_ids <- samp$cluster_ids
    pat_weights_raw <- samp$pat_weights
  }

  # Align pat_weights columns with mostr_ctx$pat_ids (usually identical order).
  pat_weights_ctx <- if (identical(ctx_idx, seq_along(unique_ids))) {
    pat_weights_raw
  } else {
    pat_weights_raw[ctx_idx, , drop = FALSE]
  }

  n_threads <- mostr_resolve_threads(workers = workers)

  # 1. Batched mostr_fit refits for all n_boot draws.
  if (is_nonpo) {
    refit_res <- mostr_nonpo_bootstrap_refit_batch(
      ctx = mostr_ctx,
      method = method,
      pat_matrix = pat_weights_ctx,
      n_threads = n_threads
    )
    coef_mat <- refit_res$theta_mat
    fallback <- (refit_res$status != 0L) | !refit_res$converged
    draw_knots <- NULL
  } else {
    refit_res <- mostr_bootstrap_refit_batch(
      ctx = mostr_ctx,
      method = method,
      pat_weights = pat_weights_ctx,
      n_threads = n_threads
    )
    coef_mat <- refit_res$coef_mat
    fallback <- as.logical(refit_res$fallback)
    draw_knots <- refit_res$draw_knots
  }

  # 2. Build per-draw normalized unique-profile weights [U x (1 or n_boot)].
  if (newdata_supplied) {
    by_totals <- as.numeric(tabulate(
      rep(by_setup$u_to_by, times = dedup_base$counts),
      nbins = n_by
    ))
    w_base_fixed <- dedup_base$counts / by_totals[by_setup$u_to_by]
    W_base <- matrix(w_base_fixed, nrow = U_base, ncol = 1L)
    W_u <- matrix(rep(w_base_fixed, times = n_cf), nrow = n_cf * U_base, ncol = 1L)
  } else {
    base_pat_idx <- match(as.character(baseline_orig[[id_var]]), as.character(unique_ids))
    if (anyNA(base_pat_idx)) {
      mostr_abort("Baseline patient IDs do not align with bootstrap sample IDs.")
    }
    pat_weights_base <- if (identical(base_pat_idx, seq_along(unique_ids))) {
      pat_weights_raw
    } else {
      pat_weights_raw[base_pat_idx, , drop = FALSE]
    }
    W_base <- cpp_aggregate_group_weights(
      pat_to_u = as.integer(dedup_base$map),
      u_to_group = by_setup$u_to_by,
      pat_weights = pat_weights_base,
      n_u = U_base,
      n_groups = n_by,
      n_threads = n_threads
    )
    W_u <- if (n_cf == 1L) {
      W_base
    } else {
      W_base[rep.int(seq_len(U_base), times = n_cf), , drop = FALSE]
    }
  }

  row_group <- as.integer(unlist(lapply(seq_len(n_cf), function(cf_i) {
    (cf_i - 1L) * n_by + by_setup$u_to_by
  }), use.names = FALSE))

  if (is_nonpo) {
    cpp_res <- run_sop_nonpo_batch(
      plan = plan,
      theta_draws = coef_mat,
      output_mode = 0L,
      n_groups = G,
      row_group = row_group,
      row_weights = W_u,
      n_cf = n_cf,
      tb_rt = list(),
      skip_draws = fallback,
      n_threads = n_threads
    )
    cpp_res$cross_visit <- integer(n_boot)
    cpp_res$error_visit <- integer(n_boot)
  } else {
    # 3. Map refit coefficients + optional shifted rcs() knots into C++ inputs.
    coef_inputs <- orm_coef_mat_to_factorized(coef_mat, plan, model)
    if (is.null(coef_inputs)) {
      fallback[] <- TRUE
      coef_inputs <- list(
        cutpoints = matrix(0, nrow = plan$M, ncol = n_boot),
        po_coefs = matrix(0, nrow = length(plan$po_cols), ncol = n_boot),
        npo_coefs = matrix(numeric(0), nrow = 0L, ncol = n_boot)
      )
    }

    rcs_upd <- build_factorized_rcs_updates(
      plan = plan,
      model = model,
      newdata_u = newdata_u_cf,
      settings = settings,
      draw_knots = draw_knots,
      fallback = fallback
    )
    fallback <- rcs_upd$fallback

    # 4. Run ONE batched C++ call for all non-fallback draws!
    cpp_res <- cpp_run_sop_factorized_batch(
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
      cutpoints = coef_inputs$cutpoints,
      po_coefs = coef_inputs$po_coefs,
      npo_coefs = coef_inputs$npo_coefs,
      skip_draws = fallback,
      non_absorb = plan$non_absorb_idx,
      absorb = plan$absorb_idx,
      n_times = plan$T,
      profile_counts = plan$profile_counts,
      output_mode = 0L,
      n_groups = G,
      row_group = row_group,
      row_weights = W_u,
      n_cf = n_cf,
      tb_rt = list(),
      rcs_stat_updates = rcs_upd$stat,
      rcs_time_updates = rcs_upd$time,
      miss_u_idx = integer(),
      X_init_po_mix = matrix(numeric(0), nrow = 0L, ncol = 0L),
      X_init_npo_mix = matrix(numeric(0), nrow = 0L, ncol = 0L),
      p0_weights = matrix(numeric(0), nrow = 0L, ncol = 0L),
      start_state_idx = integer(),
      n_threads = n_threads
    )
  }

  draw_mat <- cpp_res$values
  failed <- rep(FALSE, n_boot)
  failure_reasons <- rep(NA_character_, n_boot)
  crossed_list <- vector("list", n_boot)

  # Record any errors or crossings from fast C++ draws.
  for (b in which(!fallback)) {
    if (cpp_res$error_code[b] != 0L) {
      msg <- paste0("soprob_markov failed: Invalid transition probabilities at visit ", cpp_res$error_visit[b])
      warning(msg, call. = FALSE)
      failed[b] <- TRUE
      failure_reasons[b] <- msg
    } else if (cpp_res$cross_visit[b] > 0L) {
      crossed_list[[b]] <- run_draw_recording_crossings(function() {
        stop_crossed_thresholds(
          profiles = cpp_res$cross_profiles[b],
          n_profiles = plan$n_profiles_orig,
          time = plan$times[cpp_res$cross_visit[b]],
          minimum = cpp_res$cross_min_prob[b]
        )
      })
    }
  }

  # 5. Execute exact R fallback ONLY for draws flagged in `fallback` (rare!).
  fb_draws <- which(fallback)
  if (length(fb_draws) > 0L) {
    factor_cols <- bootstrap_state_columns(model, refit_data, settings$p_var, settings$p2_var)
    row_plan <- if (method == "bootstrap") bootstrap_row_plan(refit_data, id_var) else NULL
    ylevel_names <- as_state_labels(y_levels)
    n_times_v <- length(times)
    n_states_v <- length(y_levels)

    # Canonical cell key to align fallback df rows into draw_mat columns
    # [col = g + G * (t + T * k)].
    canon_cells <- format_grouped_sops_point_df(
      vals_vec = numeric(G * n_times_v * n_states_v),
      grid = grid,
      by_meta = by_setup$by_meta,
      times = times,
      y_levels = y_levels,
      variables = variables,
      by = by
    )
    # Build mapping from (g, t, k) to canonical row index.
    # For fast lookup, key on c("time", "state", names(variables), by).
    align_cols <- unique(c("time", "state", names(variables), by))
    # Order of columns in draw_mat is col = g + G * (t + T * k) (1-based).
    g_seq <- rep(seq_len(G), times = n_times_v * n_states_v)
    t_seq <- rep(rep(times, each = G), times = n_states_v)
    k_seq <- rep(y_levels, each = G * n_times_v)
    col_df <- data.frame(time = t_seq, state = k_seq, stringsAsFactors = FALSE)
    cf_seq <- ((g_seq - 1L) %/% n_by) + 1L
    by_seq <- ((g_seq - 1L) %% n_by) + 1L
    for (v in names(grid)) col_df[[v]] <- grid[[v]][cf_seq]
    if (!is.null(by)) {
      for (bcol in by) col_df[[bcol]] <- by_setup$by_meta[[bcol]][by_seq]
    }
    col_key <- as.character(split_key(col_df, align_cols, keep_na = TRUE))

    for (b in fb_draws) {
      res_b <- run_draw_recording_failure(function() {
        run_draw_recording_crossings(function() {
          if (method == "bootstrap") {
            b_ids <- bootstrap_id_table_from_pos(unique_ids, samp$sampled_pos[, b], b)
            boot_data <- materialize_bootstrap_sample_indexed(b_ids, refit_data, id_var, row_plan)
            boot_data[[id_var]] <- boot_data$new_id
            fit_weights <- NULL
            fwb_w <- NULL
          } else {
            fwb_w <- fwb_weight_table_from_col(unique_ids, pat_weights_raw[, b], b)
            boot_data <- materialize_fwb_bootstrap_sample(fwb_w, refit_data, id_var)
            fit_weights <- boot_data$fwb_weight
          }
          boot_result <- bootstrap_analysis_wrapper(
            boot_data = boot_data,
            model = model,
            factor_cols = factor_cols,
            original_data = refit_data,
            y_levels = y_levels,
            absorb = settings$absorb,
            use_coefstart = use_coefstart,
            fit_weights = fit_weights
          )
          m_boot <- boot_result$model
          if (is.null(m_boot)) return(NULL)
          boot_data <- boot_result$data
          boot_ylevels <- boot_result$ylevels
          boot_absorb <- boot_result$absorb
          missing_states <- boot_result$missing_states

          if (newdata_supplied) {
            newdata_cf <- prediction_data
            baseline_weights <- NULL
          } else if (method == "bootstrap") {
            baseline_boot <- markov_bootstrap_starting_rows(
              boot_data, id_var = "new_id", time_var = settings$time_var,
              first_followup_time = first_followup_time
            )
            baseline_weights <- NULL
            newdata_cf <- create_counterfactual_data(baseline_boot, grid, variables, by = by)
          } else {
            baseline_boot <- markov_bootstrap_starting_rows(
              boot_data, id_var = id_var, time_var = settings$time_var,
              first_followup_time = first_followup_time
            )
            baseline_weights <- fwb_baseline_weights(fwb_w, baseline_boot, id_var)
            newdata_cf <- create_counterfactual_data(baseline_boot, grid, variables, by = by)
          }

          sops_array <- tryCatch(
            predict_markov_sops(
              model = m_boot,
              newdata = newdata_cf,
              times = times,
              settings = markov_settings_update(
                settings,
                y_levels = state_factor(boot_ylevels),
                absorb = boot_absorb
              )
            ),
            error = function(e) {
              rethrow_crossed_thresholds(e)
              warning("soprob_markov failed: ", e$message)
              NULL
            }
          )
          if (is.null(sops_array)) return(NULL)

          n_each_b <- nrow(newdata_cf) / n_cf
          boot_avg <- marginalize_sops_array(
            sops_array = sops_array,
            grid = grid,
            times = times,
            y_levels = state_factor(boot_ylevels),
            variables = variables,
            n_cf = n_cf,
            n_each = n_each_b,
            weights = baseline_weights,
            by = by,
            newdata = newdata_cf
          )
          if (length(missing_states) > 0L) {
            boot_avg <- complete_bootstrap_sop_states(
              boot_avg, times = times, y_levels = y_levels,
              variables = variables, by = by
            )
          }
          boot_avg
        })
      })

      if (inherits(res_b, "mostr_crossed_threshold_draw")) {
        crossed_list[[b]] <- res_b
      } else if (inherits(res_b, "mostr_failed_draw") || is.null(res_b)) {
        failed[b] <- TRUE
        failure_reasons[b] <- if (inherits(res_b, "mostr_failed_draw")) res_b$reason %||% NA_character_ else NA_character_
      } else {
        fb_key <- as.character(split_key(res_b, align_cols, keep_na = TRUE))
        idx_map <- match(col_key, fb_key)
        if (anyNA(idx_map)) {
          failed[b] <- TRUE
          failure_reasons[b] <- "Fallback bootstrap draw cells did not align."
        } else {
          draw_mat[b, ] <- as.double(res_b$estimate[idx_map])
        }
      }
    }
  }

  # 6. Report any crossed thresholds or failed draws identically to baseline.
  report_batch_bootstrap_draw_status(failed, failure_reasons, crossed_list, n_boot)

  ok_idx <- which(!failed)
  draw_mat_ok <- draw_mat[ok_idx, , drop = FALSE]
  W_base_ok <- if (ncol(W_base) == 1L) W_base else W_base[, ok_idx, drop = FALSE]
  n_ok <- length(ok_idx)

  if (isTRUE(return_matrix_only)) {
    return(list(
      draw_mat = draw_mat_ok,
      W_base = W_base_ok,
      baseline_u = by_setup$baseline_u,
      by_setup = by_setup,
      grid = grid,
      variables = variables,
      by = by,
      times = times,
      y_levels = y_levels,
      newdata_supplied = newdata_supplied,
      n_successful = n_ok,
      method = method,
      settings = settings
    ))
  }

  # 7. Align draw_mat columns to `object` row order and summarize in C++.
  n_times_v <- length(times)
  n_states_v <- length(y_levels)
  group_cols <- unique(c("time", "state", names(variables), by))

  g_seq <- rep(seq_len(G), times = n_times_v * n_states_v)
  t_seq <- rep(rep(times, each = G), times = n_states_v)
  k_seq <- rep(y_levels, each = G * n_times_v)
  col_df <- data.frame(time = t_seq, state = k_seq, stringsAsFactors = FALSE)
  cf_seq <- ((g_seq - 1L) %/% n_by) + 1L
  by_seq <- ((g_seq - 1L) %% n_by) + 1L
  for (v in names(grid)) col_df[[v]] <- grid[[v]][cf_seq]
  if (!is.null(by)) {
    for (bcol in by) col_df[[bcol]] <- by_setup$by_meta[[bcol]][by_seq]
  }
  if (is.numeric(object$state) && !is.numeric(col_df$state)) {
    col_df$state <- coerce_state_like(as_state_labels(col_df$state), object$state)
  }

  obj_key <- as.character(split_key(as.data.frame(object), group_cols, keep_na = TRUE))
  col_key <- as.character(split_key(col_df, group_cols, keep_na = TRUE))
  perm <- match(obj_key, col_key)
  if (anyNA(perm)) {
    mostr_abort("Internal error: batched bootstrap SOP cells did not align with object.")
  }
  draw_mat_aligned <- draw_mat_ok[, perm, drop = FALSE]

  ci <- summarize_sop_draw_matrix_fast(
    draw_values = draw_mat_aligned,
    conf_level = conf_level,
    conf_type = conf_type,
    point_estimates = object$estimate,
    n_threads = n_threads,
    warn_undefined = TRUE
  )
  final_result <- as.data.frame(object)
  final_result$conf.low <- ci$conf.low
  final_result$conf.high <- ci$conf.high
  final_result$std.error <- ci$std.error
  final_result <- restore_sops_attrs(final_result, object)
  attr(final_result, "n_successful") <- n_ok

  if (method == "fwb") {
    attr(final_result, "fwb_weight_type") <- "exponential"
    attr(final_result, "fwb_weight_scale") <- "cluster_mean_1"
    attr(final_result, "draw_weights_attached") <- FALSE
    attr(final_result, "draw_weight_omission_reason") <- "averaged_sops"
  }

  if (isTRUE(return_draws)) {
    cells_aligned <- col_df[perm, group_cols, drop = FALSE]
    rownames(cells_aligned) <- NULL
    attr(final_result, "draws") <- posterior_draw_matrix_to_df(
      draw_mat_aligned,
      cells_aligned,
      seq_len(n_ok)
    )
    if (!newdata_supplied) {
      attr(final_result, "baseline_anchor_draws") <- build_fast_baseline_anchor_draws(
        x = object,
        baseline_u = by_setup$baseline_u,
        by_setup = by_setup,
        grid = grid,
        variables = variables,
        by = by,
        W_base = W_base_ok,
        p_var = settings$p_var
      )
    }
  }

  final_result
}

# Build exact `baseline_anchor_draws` data frame for `avg_sops(return_draws = TRUE)`
# directly from normalized unique-profile weights `W_base [U_base x D_ok]`.
build_fast_baseline_anchor_draws <- function(
  x,
  baseline_u,
  by_setup,
  grid,
  variables,
  by,
  W_base,
  p_var
) {
  n_ok <- ncol(W_base)
  anchor_states <- real_time_anchor_states(x, baseline_u)
  n_st <- length(anchor_states)
  n_by <- by_setup$n_by
  n_cf <- nrow(grid)
  U_base <- nrow(baseline_u)

  # Indicator matrix [(n_by * n_st) x U_base] mapping baseline_u to (g_by, state).
  st_idx <- match(as_state_labels(baseline_u[[p_var]]), anchor_states)
  ind_mat <- matrix(0, nrow = n_by * n_st, ncol = U_base)
  valid <- !is.na(st_idx)
  if (any(valid)) {
    row_pos <- (by_setup$u_to_by[valid] - 1L) * n_st + st_idx[valid]
    ind_mat[cbind(row_pos, which(valid))] <- 1
  }
  # Shares: [(n_by * n_st) x n_ok]
  shares <- ind_mat %*% W_base

  # Build one template matching `empirical_baseline_anchor_from_data()` columns.
  group_cols <- unique(c(names(variables), by))
  combos <- if (length(group_cols) > 0L) {
    unique(x[, group_cols, drop = FALSE])
  } else {
    data.frame(.dummy = 1L)
  }
  n_combos <- max(1L, nrow(combos))
  template <- x[rep(NA_integer_, n_combos * n_st), , drop = FALSE]
  template$state <- extend_state_column(template$state, anchor_states)

  # Map each combo to its by_group index in 1..n_by.
  combo_by_idx <- if (is.null(by)) {
    rep.int(1L, n_combos)
  } else {
    c_key <- as.character(split_key(combos, by, keep_na = FALSE))
    b_key <- as.character(split_key(by_setup$by_meta, by, keep_na = FALSE))
    match(c_key, b_key)
  }

  for (ci in seq_len(n_combos)) {
    rows <- ((ci - 1L) * n_st + 1L):(ci * n_st)
    for (nm in group_cols) {
      template[[nm]][rows] <- combos[[nm]][ci]
    }
    template$state[rows] <- coerce_state_like(anchor_states, template$state)
    template$.sop_real_time[rows] <- 0
  }

  # Gather shares for each combo in [(n_combos * n_st) x n_ok].
  share_rows <- as.integer(unlist(lapply(combo_by_idx, function(bi) {
    ((bi - 1L) * n_st + 1L):(bi * n_st)
  }), use.names = FALSE))
  est_all <- as.vector(shares[share_rows, , drop = FALSE])

  out <- template[rep(seq_len(nrow(template)), times = n_ok), , drop = FALSE]
  out$estimate <- est_all
  if ("conf.low" %in% names(out)) out$conf.low <- est_all
  if ("conf.high" %in% names(out)) out$conf.high <- est_all
  if ("std.error" %in% names(out)) out$std.error <- 0
  if ("draw" %in% names(out)) out$draw <- est_all
  out$draw_id <- rep(seq_len(n_ok), each = nrow(template))
  rownames(out) <- NULL
  out
}

# Fast batched bootstrap / FWB inference for `avg_comparisons(estimand = "sop" | "time_in_state")`.
inferences_avg_comparisons_linear_fast <- function(
  object,
  method,
  n_draws,
  workers,
  conf_level,
  conf_type,
  return_draws,
  use_coefstart
) {
  model <- attr(object, "model")
  settings <- markov_result_settings(object)
  if (!can_use_sop_bootstrap_batch(model, settings, workers)) {
    return(NULL)
  }
  args <- attr(object, "comparison_args")
  avg <- replay_result_avg_sops(object, args, conf_level)
  if (identical(args$estimand, "time_in_state") && !is.null(args$time_map)) {
    rt_chk <- compute_mvn_realtime_integration_weights(
      times = attr(avg, "avg_args")$times,
      time_map = args$time_map,
      baseline_time = args$baseline_time,
      target_times = args$target_times
    )
    if (is.null(rt_chk)) {
      return(NULL)
    }
  }
  n_threads <- mostr_resolve_threads(workers = workers)
  batch <- inferences_bootstrap_avg_sops_fast(
    object = avg,
    method = method,
    n_boot = n_draws,
    workers = workers,
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = FALSE,
    use_coefstart = use_coefstart,
    return_matrix_only = TRUE
  )
  if (is.null(batch)) {
    return(NULL)
  }

  state_sets <- normalize_comparison_state_sets(
    args$state_sets,
    summary_state_labels(
      avg,
      if (identical(args$estimand, "time_in_state")) args$time_map,
      args$baseline_time
    )
  )
  reduced <- reduce_mvn_avg_sops_batch_to_metric(
    batch = batch,
    estimand = args$estimand,
    state_sets = state_sets,
    comparison = args$comparison,
    time_map = args$time_map,
    baseline_time = args$baseline_time,
    target_times = args$target_times,
    time_unit = args$time_unit,
    is_avg_time = FALSE,
    draw_baseline_weights = batch$W_base
  )
  if (is.null(reduced)) {
    return(NULL)
  }

  extra_attrs <- if (identical(method, "fwb")) {
    list(
      fwb_weight_type = "exponential",
      fwb_weight_scale = "cluster_mean_1",
      draw_weights_attached = FALSE,
      draw_weight_omission_reason = "averaged_sops"
    )
  } else {
    NULL
  }
  finalize_reduced_draw_matrix_result(
    object = object,
    reduced = reduced,
    n_draws = n_draws,
    method = method,
    engine = method,
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = return_draws,
    n_threads = n_threads,
    result_class = class(object),
    extra_attrs = extra_attrs
  )
}

# Fast batched bootstrap / FWB inference for `avg_state_time()`.
inferences_avg_time_fast <- function(
  object,
  method,
  n_draws,
  workers,
  conf_level,
  conf_type,
  return_draws,
  use_coefstart
) {
  model <- attr(object, "model")
  settings <- markov_result_settings(object)
  if (!can_use_sop_bootstrap_batch(model, settings, workers)) {
    return(NULL)
  }
  args <- attr(object, "time_args")
  avg <- replay_avg_time_sops(object, conf_level)
  if (!is.null(args$time_map)) {
    rt_chk <- compute_mvn_realtime_integration_weights(
      times = attr(avg, "avg_args")$times,
      time_map = args$time_map,
      baseline_time = args$baseline_time,
      target_times = args$target_times
    )
    if (is.null(rt_chk)) {
      return(NULL)
    }
  }
  n_threads <- mostr_resolve_threads(workers = workers)
  batch <- inferences_bootstrap_avg_sops_fast(
    object = avg,
    method = method,
    n_boot = n_draws,
    workers = workers,
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = FALSE,
    use_coefstart = use_coefstart,
    return_matrix_only = TRUE
  )
  if (is.null(batch)) {
    return(NULL)
  }

  reduced <- reduce_mvn_avg_sops_batch_to_metric(
    batch = batch,
    estimand = "time_in_state",
    state_sets = args$state_sets,
    time_map = args$time_map,
    baseline_time = args$baseline_time,
    target_times = args$target_times,
    time_unit = args$time_unit,
    is_avg_time = TRUE,
    draw_baseline_weights = batch$W_base
  )
  if (is.null(reduced)) {
    return(NULL)
  }

  extra_attrs <- if (identical(method, "fwb")) {
    list(
      fwb_weight_type = "exponential",
      fwb_weight_scale = "cluster_mean_1",
      draw_weights_attached = FALSE,
      draw_weight_omission_reason = "averaged_sops"
    )
  } else {
    NULL
  }
  finalize_reduced_draw_matrix_result(
    object = object,
    reduced = reduced,
    n_draws = n_draws,
    method = method,
    engine = method,
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = return_draws,
    n_threads = n_threads,
    result_class = c("markov_avg_state_time", "data.frame"),
    extra_attrs = extra_attrs
  )
}

# Fast batched bootstrap / FWB inference for `avg_comparisons(estimand = "time_benefit")`.
inferences_avg_comparisons_time_benefit_bootstrap_fast <- function(
  object,
  method,
  n_boot,
  workers,
  conf_level,
  conf_type,
  return_draws,
  use_coefstart
) {
  setup <- setup_from_avg_comparison_object(object)
  args <- attr(object, "comparison_args")
  model <- attr(object, "model")
  settings <- setup$settings
  if (!can_use_sop_bootstrap_batch(model, settings, workers)) {
    return(NULL)
  }

  refit_data <- stored_refit_bootstrap_data(object, model)
  newdata_supplied <- isTRUE(attr(object, "newdata_supplied"))
  id_var <- settings$id_var
  validate_refit_bootstrap_data(refit_data, id_var, settings$time_var)
  first_followup_time <-
    markov_model_starting_profile_metadata(model)$first_followup_time

  is_nonpo <- mostr_is_nonpo_fit(model)
  mostr_ctx <- if (is_nonpo) {
    mostr_nonpo_build_bootstrap_context(model, refit_data, id_var)
  } else {
    mostr_build_bootstrap_context(model, refit_data, id_var)
  }
  if (is.null(mostr_ctx)) {
    return(NULL)
  }

  baseline_orig <- if (newdata_supplied) {
    setup$baseline_data
  } else {
    markov_bootstrap_starting_rows(
      refit_data,
      id_var = id_var,
      time_var = settings$time_var,
      first_followup_time = first_followup_time
    )
  }

  dedup_base <- deduplicate_sop_profiles(
    model,
    baseline_orig,
    settings,
    extra_keep_cols = unique(c(setup$by, settings$p_var)),
    exclude_cols = setdiff(names(setup$variables), unique(c(setup$by, settings$p_var)))
  )
  if (is.null(dedup_base)) {
    return(NULL)
  }

  baseline_u <- baseline_orig[dedup_base$first_idx, , drop = FALSE]
  by_setup <- factorized_by_group_setup(baseline_u, setup$variables, setup$by)
  U_base <- nrow(baseline_u)
  n_cf <- setup$n_cf
  n_by <- by_setup$n_by
  n_comp <- n_cf - 1L

  newdata_u_cf <- create_counterfactual_data(
    by_setup$baseline_u,
    setup$grid,
    setup$variables
  )
  stop_absorbing_start(newdata_u_cf, settings, source = "rows")
  newdata_u_cf <- prepare_prediction_rows(model, newdata_u_cf, settings)
  validate_fast_previous_state_support(model, settings)

  tb_rt <- if (!is.null(args$time_map)) {
    build_tb_rt_spec(
      times = setup$times,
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

  prof_counts <- rep.int(as.integer(dedup_base$counts), times = n_cf)
  plan <- if (is_nonpo) {
    compile_sop_nonpo_plan(
      model = model,
      newdata_u = newdata_u_cf,
      times = setup$times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE
    )
  } else {
    compile_sop_factorized_plan(
      model = model,
      newdata_u = newdata_u_cf,
      times = setup$times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE
    )
  }
  if (is.null(plan)) {
    return(NULL)
  }

  refit_unique_ids <- unique(refit_data[[id_var]])
  ctx_idx <- match(mostr_ctx$pat_ids, as.character(refit_unique_ids))
  if (anyNA(ctx_idx)) {
    return(NULL)
  }

  if (newdata_supplied && method == "fwb") {
    warn_fixed_profile_bootstrap_weights("FWB")
  }

  if (method == "bootstrap") {
    samp <- bootstrap_sample_matrix(refit_data, id_var = id_var, n_boot = n_boot)
    unique_ids <- samp$unique_ids
    pat_weights_raw <- samp$pat_mult
    storage.mode(pat_weights_raw) <- "double"

    previous_cols <- c(settings$p_var, settings$p2_var)
    check_bootstrap_starting_states_mat(
      pat_mult = samp$pat_mult,
      unique_ids = unique_ids,
      refit_data = refit_data,
      id_var = id_var,
      state_cols = previous_cols,
      starting_states = bootstrap_starting_states(
        profiles = if (newdata_supplied) setup$newdata_pred,
        state_vars = previous_cols
      )
    )
    if (!newdata_supplied && !is.null(setup$by)) {
      check_bootstrap_by_groups_mat(
        pat_mult = samp$pat_mult,
        unique_ids = unique_ids,
        baseline_data = baseline_orig,
        id_var = id_var,
        by = setup$by
      )
    }
  } else {
    samp <- fwb_weight_matrix(refit_data, id_var = id_var, n_boot = n_boot)
    unique_ids <- samp$cluster_ids
    pat_weights_raw <- samp$pat_weights
  }

  pat_weights_ctx <- if (identical(ctx_idx, seq_along(unique_ids))) {
    pat_weights_raw
  } else {
    pat_weights_raw[ctx_idx, , drop = FALSE]
  }

  n_threads <- mostr_resolve_threads(workers = workers)
  if (is_nonpo) {
    refit_res <- mostr_nonpo_bootstrap_refit_batch(
      ctx = mostr_ctx,
      method = method,
      pat_matrix = pat_weights_ctx,
      n_threads = n_threads
    )
    coef_mat <- refit_res$theta_mat
    fallback <- (refit_res$status != 0L) | !refit_res$converged
    draw_knots <- NULL
  } else {
    refit_res <- mostr_bootstrap_refit_batch(
      ctx = mostr_ctx,
      method = method,
      pat_weights = pat_weights_ctx,
      n_threads = n_threads
    )
    coef_mat <- refit_res$coef_mat
    fallback <- as.logical(refit_res$fallback)
    draw_knots <- refit_res$draw_knots
  }

  if (newdata_supplied) {
    by_totals <- as.numeric(tabulate(
      rep(by_setup$u_to_by, times = dedup_base$counts),
      nbins = n_by
    ))
    W_base <- matrix(dedup_base$counts / by_totals[by_setup$u_to_by], nrow = U_base, ncol = 1L)
  } else {
    base_pat_idx <- match(as.character(baseline_orig[[id_var]]), as.character(unique_ids))
    pat_weights_base <- if (identical(base_pat_idx, seq_along(unique_ids))) {
      pat_weights_raw
    } else {
      pat_weights_raw[base_pat_idx, , drop = FALSE]
    }
    W_base <- cpp_aggregate_group_weights(
      pat_to_u = as.integer(dedup_base$map),
      u_to_group = by_setup$u_to_by,
      pat_weights = pat_weights_base,
      n_u = U_base,
      n_groups = n_by,
      n_threads = n_threads
    )
  }

  if (is_nonpo) {
    cpp_res <- run_sop_nonpo_batch(
      plan = plan,
      theta_draws = coef_mat,
      output_mode = 2L,
      n_groups = n_by,
      row_group = by_setup$u_to_by,
      row_weights = W_base,
      n_cf = n_cf,
      tb_rt = tb_rt,
      skip_draws = fallback,
      n_threads = n_threads
    )
    cpp_res$cross_visit <- integer(n_boot)
    cpp_res$error_visit <- integer(n_boot)
  } else {
    coef_inputs <- orm_coef_mat_to_factorized(coef_mat, plan, model)
    if (is.null(coef_inputs)) {
      fallback[] <- TRUE
      coef_inputs <- list(
        cutpoints = matrix(0, nrow = plan$M, ncol = n_boot),
        po_coefs = matrix(0, nrow = length(plan$po_cols), ncol = n_boot),
        npo_coefs = matrix(numeric(0), nrow = 0L, ncol = n_boot)
      )
    }

    rcs_upd <- build_factorized_rcs_updates(
      plan = plan,
      model = model,
      newdata_u = newdata_u_cf,
      settings = settings,
      draw_knots = draw_knots,
      fallback = fallback
    )
    fallback <- rcs_upd$fallback

    cpp_res <- cpp_run_sop_factorized_batch(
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
      cutpoints = coef_inputs$cutpoints,
      po_coefs = coef_inputs$po_coefs,
      npo_coefs = coef_inputs$npo_coefs,
      skip_draws = fallback,
      non_absorb = plan$non_absorb_idx,
      absorb = plan$absorb_idx,
      n_times = plan$T,
      profile_counts = plan$profile_counts,
      output_mode = 2L,
      n_groups = n_by,
      row_group = by_setup$u_to_by,
      row_weights = W_base,
      n_cf = n_cf,
      tb_rt = tb_rt,
      rcs_stat_updates = rcs_upd$stat,
      rcs_time_updates = rcs_upd$time,
      miss_u_idx = integer(),
      X_init_po_mix = matrix(numeric(0), nrow = 0L, ncol = 0L),
      X_init_npo_mix = matrix(numeric(0), nrow = 0L, ncol = 0L),
      p0_weights = matrix(numeric(0), nrow = 0L, ncol = 0L),
      start_state_idx = integer(),
      n_threads = n_threads
    )
  }

  draw_mat <- cpp_res$values
  failed <- rep(FALSE, n_boot)
  failure_reasons <- rep(NA_character_, n_boot)
  crossed_list <- vector("list", n_boot)

  for (b in which(!fallback)) {
    if (cpp_res$error_code[b] != 0L) {
      msg <- paste0("soprob_markov failed: Invalid transition probabilities at visit ", cpp_res$error_visit[b])
      warning(msg, call. = FALSE)
      failed[b] <- TRUE
      failure_reasons[b] <- msg
    } else if (cpp_res$cross_visit[b] > 0L) {
      crossed_list[[b]] <- run_draw_recording_crossings(function() {
        stop_crossed_thresholds(
          profiles = cpp_res$cross_profiles[b],
          n_profiles = plan$n_profiles_orig,
          time = plan$times[cpp_res$cross_visit[b]],
          minimum = cpp_res$cross_min_prob[b]
        )
      })
    }
  }

  # Canonical cell metadata for output columns [col = g_by + n_by * c].
  values <- setup$variables[[1L]]
  varname <- names(setup$variables)[1L]
  meta_pieces <- vector("list", n_comp)
  for (c_i in seq_len(n_comp)) {
    level <- values[c_i + 1L]
    df_c <- data.frame(
      estimand = rep("time_benefit", n_by),
      term = rep(varname, n_by),
      reference_level = rep(values[1L], n_by),
      comparison_level = rep(level, n_by),
      contrast = rep(comparison_contrast_label(level, values[1L], args$comparison), n_by),
      comparison = rep(args$comparison, n_by),
      stringsAsFactors = FALSE
    )
    if (!is.null(setup$by)) {
      for (bcol in setup$by) df_c[[bcol]] <- by_setup$by_meta[[bcol]]
    }
    meta_pieces[[c_i]] <- df_c
  }
  cells_meta <- bind_rows_fill(meta_pieces)
  if (!is.null(args$time_unit)) cells_meta$time_unit <- args$time_unit

  # Fallback draws in R (rare).
  fb_draws <- which(fallback)
  if (length(fb_draws) > 0L) {
    factor_cols <- bootstrap_state_columns(model, refit_data, settings$p_var, settings$p2_var)
    row_plan <- if (method == "bootstrap") bootstrap_row_plan(refit_data, id_var) else NULL
    align_cols <- names(cells_meta)
    col_key <- as.character(split_key(cells_meta, align_cols, keep_na = TRUE))

    for (b in fb_draws) {
      res_b <- run_draw_recording_failure(function() {
        run_draw_recording_crossings(function() {
          if (method == "bootstrap") {
            b_ids <- bootstrap_id_table_from_pos(unique_ids, samp$sampled_pos[, b], b)
            boot_data <- materialize_bootstrap_sample_indexed(b_ids, refit_data, id_var, row_plan)
            fit_weights <- NULL
            fwb_w <- NULL
          } else {
            fwb_w <- fwb_weight_table_from_col(unique_ids, pat_weights_raw[, b], b)
            boot_data <- materialize_fwb_bootstrap_sample(fwb_w, refit_data, id_var)
            fit_weights <- boot_data$fwb_weight
          }
          boot_result <- bootstrap_analysis_wrapper(
            boot_data = boot_data,
            model = model,
            factor_cols = factor_cols,
            original_data = refit_data,
            y_levels = settings$y_levels,
            absorb = settings$absorb,
            use_coefstart = use_coefstart,
            fit_weights = fit_weights
          )
          m_boot <- boot_result$model
          if (is.null(m_boot)) return(NULL)
          if (newdata_supplied) {
            newdata_cf <- setup$newdata_pred
            baseline_data <- setup$baseline_data
            baseline_weights <- NULL
          } else if (method == "bootstrap") {
            baseline_data <- markov_bootstrap_starting_rows(
              boot_result$data, id_var = "new_id", time_var = settings$time_var,
              first_followup_time = first_followup_time
            )
            baseline_data <- ensure_markov_rowid(baseline_data)
            newdata_cf <- create_counterfactual_data(baseline_data, setup$grid, setup$variables)
            baseline_weights <- NULL
          } else {
            baseline_data <- markov_bootstrap_starting_rows(
              boot_result$data, id_var = id_var, time_var = settings$time_var,
              first_followup_time = first_followup_time
            )
            baseline_data <- ensure_markov_rowid(baseline_data)
            newdata_cf <- create_counterfactual_data(baseline_data, setup$grid, setup$variables)
            baseline_weights <- fwb_baseline_weights(fwb_w, baseline_data, id_var)
          }
          sops_array <- tryCatch(
            predict_markov_sops(
              model = m_boot,
              newdata = newdata_cf,
              times = setup$times,
              settings = markov_settings_update(
                settings,
                y_levels = state_factor(boot_result$ylevels),
                absorb = boot_result$absorb
              )
            ),
            error = function(e) {
              rethrow_crossed_thresholds(e)
              warning("soprob_markov failed: ", e$message)
              NULL
            }
          )
          if (is.null(sops_array)) return(NULL)
          sops_array <- complete_comparison_sops_array_states(
            sops_array, boot_result$ylevels, settings$y_levels
          )
          boot_setup <- setup
          boot_setup$baseline_data <- baseline_data
          boot_setup$newdata_pred <- newdata_cf
          boot_setup$n_each <- nrow(baseline_data)
          reduce_time_benefit_array_for_setup(
            sops_array = sops_array,
            setup = boot_setup,
            comparison = args$comparison,
            weights = baseline_weights,
            time_unit = args$time_unit,
            time_map = args$time_map,
            baseline_time = args$baseline_time,
            target_times = args$target_times
          )
        })
      })
      if (inherits(res_b, "mostr_crossed_threshold_draw")) {
        crossed_list[[b]] <- res_b
      } else if (inherits(res_b, "mostr_failed_draw") || is.null(res_b)) {
        failed[b] <- TRUE
        failure_reasons[b] <- if (inherits(res_b, "mostr_failed_draw")) res_b$reason %||% NA_character_ else NA_character_
      } else {
        fb_key <- as.character(split_key(res_b, align_cols, keep_na = TRUE))
        idx_map <- match(col_key, fb_key)
        if (anyNA(idx_map)) {
          failed[b] <- TRUE
          failure_reasons[b] <- "Fallback time-benefit draw cells did not align."
        } else {
          draw_mat[b, ] <- as.double(res_b$estimate[idx_map])
        }
      }
    }
  }

  report_batch_bootstrap_draw_status(failed, failure_reasons, crossed_list, n_boot)

  ok_idx <- which(!failed)
  draw_mat_ok <- draw_mat[ok_idx, , drop = FALSE]

  extra_attrs <- list(n_boot = n_boot)
  if (identical(method, "fwb")) {
    extra_attrs$fwb_weight_type <- "exponential"
    extra_attrs$fwb_weight_scale <- "cluster_mean_1"
  }
  finalize_reduced_draw_matrix_result(
    object = object,
    reduced = list(draw_mat = draw_mat_ok, cells = cells_meta),
    n_draws = n_boot,
    method = "bootstrap",
    engine = if (identical(method, "fwb")) "fwb" else "standard",
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = return_draws,
    n_threads = n_threads,
    result_class = class(object),
    extra_attrs = extra_attrs
  )
}
