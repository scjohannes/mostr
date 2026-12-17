# SOP refit-bootstrap inference.

# =============================================================================
# BOOTSTRAP-BASED INFERENCE
# =============================================================================

#' Bootstrap-Based Inference for SOPs
#'
#' Internal function that implements bootstrap inference for SOPs. Resamples
#' participants with replacement, refits the model, and computes SOPs for each
#' bootstrap sample.
#'
#' @param object A `markov_avg_sops` object, or a `markov_sops` object when
#'   `method = "fwb"`.
#' @param method `"bootstrap"`, which resamples participants, or `"fwb"`, which
#'   reweights them.
#' @param n_boot Number of bootstrap iterations.
#' @param workers Number of parallel workers. If NULL or 1, uses sequential
#'   processing. If > 1, uses parallel processing.
#' @param conf_level Confidence level.
#' @param return_draws Store individual bootstrap draws?
#' @param use_coefstart Use original coefficients as starting values?
#'
#' @return The input object with added confidence intervals.
#'
#' @keywords internal
inferences_bootstrap <- function(
  object,
  method,
  n_boot,
  workers,
  conf_level,
  conf_type,
  return_draws,
  use_coefstart
) {
  if (!inherits(object, "markov_avg_sops")) {
    if (method != "fwb") {
      mostr_abort(
        "Standard refit bootstrap is not supported for individual-level ",
        "SOPs because ordinary resampling can drop outcome-state support ",
        "needed by fixed prediction rows. Use `method = \"fwb\"`, or call ",
        "`avg_sops()` for marginal bootstrap inference."
      )
    }
    return(inferences_bootstrap_sops_fwb(
      object = object,
      n_boot = n_boot,
      workers = workers,
      conf_level = conf_level,
      conf_type = conf_type,
      return_draws = return_draws,
      use_coefstart = use_coefstart
    ))
  }

  # --- 1. Extract Stored Attributes ---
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
  # Without `newdata`, each draw starts every participant at this visit, as the
  # point estimate does.
  first_followup_time <-
    markov_model_starting_profile_metadata(model)$first_followup_time

  if (newdata_supplied && method == "fwb") {
    warn_fixed_profile_bootstrap_weights("FWB")
  }

  # Dimensions for result expansion
  n_times <- length(times)
  n_states <- length(y_levels)
  ylevel_names <- as_state_labels(y_levels)
  grid <- create_counterfactual_grid(variables)
  n_cf <- nrow(grid)
  group_cols <- unique(c("time", "state", names(variables), by))
  group_cols_pred <- unique(c(names(variables), by))
  object_keys <- sop_draw_cell_key(object, group_cols)

  # Precompute object-cell alignment once so compiled draws return compact
  # numeric vectors aligned 1-to-1 with `object` rows.
  object_group_meta <- if (length(group_cols_pred) > 0L) {
    unique(as.data.frame(object)[, group_cols_pred, drop = FALSE])
  } else {
    data.frame(row.names = 1L)
  }
  object_group_keys <- if (length(group_cols_pred) > 0L) {
    sop_draw_cell_key(object_group_meta, group_cols_pred)
  } else {
    "1"
  }
  object_cells <- posterior_group_cells(object_group_meta, times, y_levels)
  object_cell_index <- match(
    object_keys,
    sop_draw_cell_key(object_cells, group_cols)
  )
  can_align_object <- !anyNA(object_cell_index)

  # --- 2. Identify State Columns & Pre-Compile Reusable FWB / SOP Plans ---
  factor_cols <- bootstrap_state_columns(
    model,
    refit_data,
    settings$p_var,
    settings$p2_var
  )

  refit_wrapper_mocked <- bootstrap_binding_is_mocked(
    bootstrap_analysis_wrapper
  )
  predict_sops_mocked <- bootstrap_binding_is_mocked(predict_markov_sops)

  fwb_refitter <- NULL
  baseline_fixed <- NULL
  newdata_cf_fixed <- NULL
  fwb_orig_id_raw <- NULL
  fwb_baseline_pos <- NULL
  if (method == "fwb") {
    if (!refit_wrapper_mocked) {
      fwb_refitter <- prepare_fwb_bootstrap_refitter(
        model = model,
        refit_data = refit_data,
        factor_cols = factor_cols,
        y_levels = y_levels,
        absorb = settings$absorb,
        use_coefstart = use_coefstart
      )
    }
    if (newdata_supplied) {
      newdata_cf_fixed <- prediction_data
    } else {
      baseline_fixed <- markov_bootstrap_starting_rows(
        refit_data,
        id_var = id_var,
        time_var = settings$time_var,
        first_followup_time = first_followup_time
      )
      newdata_cf_fixed <- create_counterfactual_data(
        baseline_fixed,
        grid,
        variables,
        by = by
      )
      fwb_orig_id_raw <- unique(refit_data[[id_var]])
      fwb_baseline_pos <- match(
        as.character(baseline_fixed[[id_var]]),
        as.character(fwb_orig_id_raw)
      )
    }
  } else if (newdata_supplied) {
    newdata_cf_fixed <- prediction_data
  }

  fixed_avg_plan <- NULL
  if (
    !predict_sops_mocked &&
      !is.null(newdata_cf_fixed) &&
      !isTRUE(mostr_option("use_r_engine")) &&
      inherits(model, "mostm") &&
      model_supports_compiled_sops(model) &&
      is.null(settings$p2_var) &&
      can_align_object
  ) {
    fixed_avg_plan <- tryCatch(
      prepare_avg_bootstrap_split_plan(
        model = model,
        newdata_cf = newdata_cf_fixed,
        grid = grid,
        variables = variables,
        by = by,
        times = times,
        settings = settings,
        object = object,
        group_cols = group_cols
      ),
      error = function(e) NULL
    )
  }

  # --- 3. Define Analysis Function ---
  analysis_fn <- function(boot_data, fwb_weights = NULL) {
    baseline_anchor <- NULL
    if (method == "bootstrap") {
      # A participant sampled more than once represents distinct bootstrap
      # participants, so the ID column takes the unique bootstrap identifier
      # instead of the repeated source identifier.
      boot_data[[id_var]] <- boot_data$new_id
    }

    fit_weights <- NULL
    if (method == "fwb") {
      fit_weights <- boot_data$fwb_weight
    }

    # A. Relevel factors and refit model
    boot_result <- if (method == "fwb" && !is.null(fwb_refitter)) {
      fwb_direct_refit_wrapper(
        fwb_refitter = fwb_refitter,
        fwb_weights = fwb_weights,
        model = model,
        boot_data = boot_data,
        fit_weights = fit_weights,
        use_coefstart = use_coefstart,
        y_levels = y_levels,
        absorb = settings$absorb
      )
    } else {
      bootstrap_analysis_wrapper(
        boot_data = boot_data,
        model = model,
        factor_cols = factor_cols,
        original_data = refit_data,
        y_levels = y_levels,
        absorb = settings$absorb,
        use_coefstart = use_coefstart,
        fit_weights = fit_weights
      )
    }

    m_boot <- boot_result$model
    boot_data <- boot_result$data
    boot_ylevels <- boot_result$ylevels
    boot_absorb <- boot_result$absorb
    missing_states <- boot_result$missing_states

    if (is.null(m_boot)) {
      return(NULL)
    }

    # Get states present in original numbering (for mapping back later)
    states_present <- ylevel_names[
      !ylevel_names %in% as_state_labels(missing_states)
    ]

    if (newdata_supplied) {
      newdata_cf <- prediction_data
      if (is.null(newdata_cf) || nrow(newdata_cf) %% n_cf != 0L) {
        mostr_abort(
          "Stored prediction data is not aligned with counterfactual grid."
        )
      }
      baseline_weights <- NULL
    } else {
      # B. Compute standardized SOPs using G-computation on bootstrap data
      # Extract baseline data (one row per participant, at `first_followup_time`
      # as in the point estimate)
      if (method == "bootstrap") {
        baseline_boot <- markov_bootstrap_starting_rows(
          boot_data,
          id_var = "new_id",
          time_var = settings$time_var,
          first_followup_time = first_followup_time
        )
        baseline_weights <- NULL
        newdata_cf <- create_counterfactual_data(
          baseline_boot,
          grid,
          variables,
          by = by
        )
      } else {
        baseline_boot <- baseline_fixed
        baseline_weights <- if (
          !is.null(fwb_baseline_pos) &&
            !anyNA(fwb_baseline_pos) &&
            is.data.frame(fwb_weights) &&
            identical(fwb_weights$original_id, fwb_orig_id_raw)
        ) {
          fwb_weights$fwb_weight[fwb_baseline_pos]
        } else {
          fwb_baseline_weights(
            fwb_weights = fwb_weights,
            baseline_data = baseline_boot,
            id_var = id_var
          )
        }
        newdata_cf <- newdata_cf_fixed
      }

      if (isTRUE(return_draws)) {
        baseline_anchor <- empirical_baseline_anchor_from_data(
          x = object,
          baseline = baseline_boot,
          baseline_time = 0,
          weights = baseline_weights
        )
      }
    }

    # Fast path 1: pre-compiled split-design plan (FWB & fixed-newdata bootstrap
    # when the refit keeps identical design structure and full state support).
    skip_compiled_avg <- FALSE
    if (!is.null(fixed_avg_plan) && length(missing_states) == 0L) {
      split_out <- tryCatch(
        run_avg_bootstrap_split_draw(
          fixed_plan = fixed_avg_plan,
          orig_model = model,
          m_boot = m_boot,
          boot_ylevels = boot_ylevels,
          boot_absorb = boot_absorb,
          settings = settings,
          baseline_weights = baseline_weights
        ),
        error = function(e) NULL
      )
      if (is.list(split_out)) {
        if (identical(split_out$status, "ok")) {
          vec <- split_out$values
          attr(vec, "baseline_anchor") <- baseline_anchor
          return(vec)
        }
        if (identical(split_out$status, "crossed_or_na")) {
          skip_compiled_avg <- TRUE
        }
      }
    }

    # Fast path 2: direct averaged draw matrix via `predict_avg_sops_draws_matrix()`
    # (ordinary bootstrap with resampled cohort, 2nd-order, base * yprev, or
    # resamples with shifted spline knots / dropped outcome states).
    if (
      !predict_sops_mocked &&
        !skip_compiled_avg &&
        !isTRUE(mostr_option("use_r_engine")) &&
        inherits(m_boot, "mostm") &&
        model_supports_compiled_sops(m_boot) &&
        can_align_object
    ) {
      boot_settings <- markov_settings_update(
        settings,
        y_levels = state_factor(boot_ylevels),
        absorb = boot_absorb
      )
      expanded_weights <- if (is.null(baseline_weights)) {
        NULL
      } else {
        rep(baseline_weights, times = n_cf)
      }
      avg_res <- tryCatch(
        predict_avg_sops_draws_matrix(
          model = m_boot,
          newdata_expanded = newdata_cf,
          grid = grid,
          variables = variables,
          by = by,
          times = times,
          settings = boot_settings,
          Gamma = model_gamma_matrix(sops_model_fit(m_boot)),
          workers = 1L,
          weights = expanded_weights
        ),
        error = function(e) {
          rethrow_crossed_thresholds(e)
          warning("soprob_markov failed: ", e$message)
          return(NULL)
        }
      )
      if (is.null(avg_res)) {
        return(NULL)
      }
      vec <- align_avg_draw_matrix_row(
        avg_res = avg_res,
        boot_ylevels = boot_ylevels,
        ylevel_names = ylevel_names,
        n_times = n_times,
        n_states = n_states,
        group_cols_pred = group_cols_pred,
        object_group_keys = object_group_keys,
        object_cell_index = object_cell_index
      )
      if (!is.null(vec)) {
        attr(vec, "baseline_anchor") <- baseline_anchor
        return(vec)
      }
    }

    # Compute individual SOPs for counterfactual data. The refit keeps the
    # original state labels, so supplied profiles are predicted as they are;
    # `check_bootstrap_starting_states()` has made sure that their starting
    # states are in every resample.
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
        return(NULL)
      }
    )

    if (is.null(sops_array)) {
      return(NULL)
    }

    # C. Marginalize (average) across participants for each counterfactual
    # sops_array is [n_pat, n_times, n_boot_states]
    n_each <- nrow(newdata_cf) / n_cf
    boot_avg <- marginalize_sops_array(
      sops_array = sops_array,
      grid = grid,
      times = times,
      y_levels = state_factor(boot_ylevels),
      variables = variables,
      n_cf = n_cf,
      n_each = n_each,
      weights = baseline_weights,
      by = by,
      newdata = newdata_cf
    )

    if (!is.null(by)) {
      if (length(missing_states) > 0) {
        boot_avg <- complete_bootstrap_sop_states(
          boot_avg,
          times = times,
          y_levels = y_levels,
          variables = variables,
          by = by
        )
      }
      attr(boot_avg, "baseline_anchor") <- baseline_anchor
      return(boot_avg)
    }

    avg_sops_list <- bootstrap_avg_df_to_matrices(
      boot_avg = boot_avg,
      grid = grid,
      times = times,
      states = state_factor(boot_ylevels),
      variables = variables
    )

    # D. Expand back to original state space with zero-padding: the refit's
    # states are the present states, in state order and with their labels.
    if (length(missing_states) > 0) {
      for (cf_i in seq_len(n_cf)) {
        avg_sops_mat <- avg_sops_list[[cf_i]]
        full_mat <- matrix(0, nrow = n_times, ncol = n_states)

        # Fill in states that were present
        for (i in seq_along(states_present)) {
          original_state <- states_present[i]
          original_idx <- which(ylevel_names == as_state_labels(original_state))
          full_mat[, original_idx] <- avg_sops_mat[, i]
        }

        avg_sops_list[[cf_i]] <- full_mat
      }
    }

    # E. Format as data frame
    result_list <- vector("list", n_cf)
    for (cf_i in seq_len(n_cf)) {
      avg_sops_mat <- avg_sops_list[[cf_i]]

      df <- expand.grid(time = times, state = y_levels)
      df$estimate <- as.vector(avg_sops_mat)

      # Add variable values for this counterfactual
      for (v in names(grid)) {
        df[[v]] <- grid[cf_i, v]
      }

      result_list[[cf_i]] <- df
    }

    result <- bind_rows_fill(result_list)
    attr(result, "baseline_anchor") <- baseline_anchor
    result
  }

  # --- 4. Apply to Bootstrap Samples ---
  if (method == "bootstrap") {
    boot_ids <- fast_group_bootstrap(
      data = refit_data,
      id_var = id_var,
      n_boot = n_boot
    )
    # Supplied profiles keep their starting states in every refit, so each
    # resample must hold those states as previous states.
    previous_cols <- c(settings$p_var, settings$p2_var)
    check_bootstrap_starting_states(
      boot_ids,
      refit_data = refit_data,
      id_var = id_var,
      state_cols = previous_cols,
      starting_states = bootstrap_starting_states(
        profiles = if (newdata_supplied) prediction_data,
        state_vars = previous_cols
      )
    )
    check_bootstrap_second_order_outcomes(
      boot_ids,
      refit_data = refit_data,
      id_var = id_var,
      response_col = bootstrap_response_column(model),
      previous_cols = previous_cols,
      p2_var = settings$p2_var
    )
    check_bootstrap_constraint_outcomes(
      boot_ids,
      refit_data = refit_data,
      id_var = id_var,
      response_col = bootstrap_response_column(model),
      model = model
    )
    # Supplied profiles are fixed and always contain every group. Otherwise
    # each resample's profiles come from its own rows, as in `analysis_fn`.
    if (!newdata_supplied && !is.null(by)) {
      check_bootstrap_by_groups(
        boot_ids,
        baseline_data = add_observed_by_columns(
          markov_bootstrap_starting_rows(
            refit_data,
            id_var = id_var,
            time_var = settings$time_var,
            first_followup_time = first_followup_time
          ),
          variables,
          by
        ),
        id_var = id_var,
        by = by
      )
    }

    boot_results <- apply_to_bootstrap(
      boot_samples = boot_ids,
      analysis_fn = analysis_fn,
      data = refit_data,
      id_var = id_var,
      workers = workers,
      packages = c("rms", "VGAM", "Hmisc", "stats")
    )
  } else {
    fwb_samples <- generate_fwb_bootstrap_weights(
      data = refit_data,
      id_var = id_var,
      n_boot = n_boot
    )

    boot_results <- apply_to_fwb_bootstrap(
      fwb_samples = fwb_samples,
      analysis_fn = analysis_fn,
      data = refit_data,
      id_var = id_var,
      workers = workers,
      packages = c("rms", "VGAM", "Hmisc", "stats")
    )
  }

  # --- 5. Combine and Compute Summary Statistics ---
  boot_results <- keep_successful_draws(boot_results)
  baseline_anchor_draws <- if (isTRUE(return_draws)) {
    combine_baseline_anchor_draws(
      lapply(boot_results, attr, "baseline_anchor"),
      seq_along(boot_results)
    )
  } else {
    NULL
  }

  if (all(vapply(boot_results, is.data.frame, logical(1)))) {
    summarized <- summarize_refit_draws(
      object,
      boot_results,
      group_cols = group_cols,
      conf_level = conf_level,
      conf_type = conf_type
    )
  } else {
    draw_vecs <- lapply(boot_results, function(el) {
      if (is.data.frame(el)) {
        pack_sop_draw_result(el, group_cols, object_keys)
      } else {
        as.numeric(el)
      }
    })
    draw_values <- matrix(
      unlist(draw_vecs, use.names = FALSE),
      nrow = length(draw_vecs),
      ncol = nrow(object),
      byrow = TRUE
    )
    summarized <- summarize_bootstrap_draw_matrix(
      object = object,
      draw_values = draw_values,
      conf_level = conf_level,
      conf_type = conf_type,
      return_draws = return_draws
    )
  }
  final_result <- summarized$result
  boot_df <- summarized$draws

  # Add bootstrap metadata
  if (method == "fwb") {
    attr(final_result, "fwb_weight_type") <- "exponential"
    attr(final_result, "fwb_weight_scale") <- "cluster_mean_1"
    attr(final_result, "draw_weights_attached") <- FALSE
    attr(final_result, "draw_weight_omission_reason") <- "averaged_sops"
  }

  # Store full bootstrap draws if requested
  if (return_draws) {
    attr(final_result, "draws") <- boot_df
    if (!is.null(baseline_anchor_draws)) {
      attr(final_result, "baseline_anchor_draws") <- baseline_anchor_draws
    }
  }

  final_result
}

inferences_bootstrap_sops_fwb <- function(
  object,
  n_boot,
  workers,
  conf_level,
  conf_type,
  return_draws,
  use_coefstart
) {
  model <- attr(object, "model")
  prediction_data <- attr(object, "newdata_pred")
  newdata_supplied <- isTRUE(attr(object, "newdata_supplied"))
  call_args <- attr(object, "call_args")

  settings <- markov_result_settings(object)
  y_levels <- settings$y_levels
  times <- call_args$times
  id_var <- markov_require_id_var(model, settings$id_var)
  refit_data <- stored_refit_bootstrap_data(object, model)
  validate_refit_bootstrap_data(refit_data, id_var, settings$time_var)

  prediction_data <- assign_markov_rowid(prediction_data)
  if (!newdata_supplied) {
    # Copies of a profile from `variables` share their participant's weight.
    validate_prediction_weight_ids(
      prediction_weight_profiles(prediction_data),
      id_var
    )
  } else if (isTRUE(return_draws)) {
    warn_fixed_profile_draw_weights("FWB")
  }

  draw_weight_col <- if (newdata_supplied) NULL else "fwb_weight"
  validate_draw_weight_column_available(prediction_data, draw_weight_col)
  draw_weights_attached <- !is.null(draw_weight_col) && isTRUE(return_draws)
  draw_weight_omission_reason <- if (newdata_supplied) {
    "user_supplied_newdata"
  } else {
    NULL
  }

  factor_cols <- bootstrap_state_columns(
    model,
    refit_data,
    settings$p_var,
    settings$p2_var
  )

  # Pre-compile direct FWB refitter, cluster-weight index map, cell alignment,
  # and deduplicated first-order split SOP plan once before the FWB loop.
  refit_wrapper_mocked <- bootstrap_binding_is_mocked(
    bootstrap_analysis_wrapper
  )
  predict_sops_mocked <- bootstrap_binding_is_mocked(predict_markov_sops)

  fwb_refitter <- if (refit_wrapper_mocked) {
    NULL
  } else {
    prepare_fwb_bootstrap_refitter(
      model = model,
      refit_data = refit_data,
      factor_cols = factor_cols,
      y_levels = y_levels,
      absorb = settings$absorb,
      use_coefstart = use_coefstart
    )
  }
  fwb_orig_id_raw <- unique(refit_data[[id_var]])
  fwb_pred_pos <- if (newdata_supplied) {
    NULL
  } else {
    match(
      as.character(prediction_data[[id_var]]),
      as.character(fwb_orig_id_raw)
    )
  }

  n_pat_pred <- nrow(prediction_data)
  n_times_pred <- length(times)
  n_states_pred <- length(y_levels)
  expected_sops_len <- n_pat_pred * n_times_pred * n_states_pred
  cell_align <- tryCatch(
    {
      cells <- data.frame(
        rowid = rep.int(prediction_data$rowid, times = n_times_pred * n_states_pred),
        time = rep(rep(times, each = n_pat_pred), times = n_states_pred),
        state = rep(y_levels, each = n_pat_pred * n_times_pred),
        stringsAsFactors = FALSE
      )
      object_keys <- sop_draw_cell_key(object, c("rowid", "time", "state"))
      idx <- match(
        object_keys,
        sop_draw_cell_key(cells, c("rowid", "time", "state"))
      )
      if (anyNA(idx)) {
        NULL
      } else {
        list(
          cell_index = idx,
          identity_order = identical(idx, seq_len(length(idx))),
          pat_idx = rep.int(seq_len(n_pat_pred), times = n_times_pred * n_states_pred)[idx]
        )
      }
    },
    error = function(e) NULL
  )
  can_align_sops <- !is.null(cell_align)

  fixed_sops_plan <- NULL
  if (
    !predict_sops_mocked &&
      !isTRUE(mostr_option("use_r_engine")) &&
      inherits(model, "mostm") &&
      model_supports_compiled_sops(model) &&
      is.null(settings$p2_var)
  ) {
    fixed_sops_plan <- tryCatch(
      prepare_sops_bootstrap_split_plan(
        model = model,
        prediction_data = prediction_data,
        times = times,
        settings = settings
      ),
      error = function(e) NULL
    )
  }

  analysis_fn <- function(boot_data, fwb_weights = NULL) {
    fit_weights <- boot_data$fwb_weight

    boot_result <- if (!is.null(fwb_refitter)) {
      fwb_direct_refit_wrapper(
        fwb_refitter = fwb_refitter,
        fwb_weights = fwb_weights,
        model = model,
        boot_data = boot_data,
        fit_weights = fit_weights,
        use_coefstart = use_coefstart,
        y_levels = y_levels,
        absorb = settings$absorb
      )
    } else {
      bootstrap_analysis_wrapper(
        boot_data = boot_data,
        model = model,
        factor_cols = factor_cols,
        original_data = refit_data,
        y_levels = y_levels,
        absorb = settings$absorb,
        use_coefstart = use_coefstart,
        fit_weights = fit_weights
      )
    }

    m_boot <- boot_result$model
    boot_ylevels <- boot_result$ylevels
    boot_absorb <- boot_result$absorb
    missing_states <- boot_result$missing_states

    if (is.null(m_boot)) {
      return(NULL)
    }
    if (length(missing_states) > 0) {
      warning(
        "Fractional weighted bootstrap unexpectedly dropped outcome-state ",
        "support; skipping this draw.",
        call. = FALSE
      )
      return(NULL)
    }

    sops_array <- NULL
    if (!is.null(fixed_sops_plan)) {
      sops_array <- tryCatch(
        run_sops_bootstrap_split_draw(
          fixed_plan = fixed_sops_plan,
          orig_model = model,
          m_boot = m_boot,
          boot_ylevels = boot_ylevels,
          boot_absorb = boot_absorb,
          settings = settings
        ),
        error = function(e) NULL
      )
    }

    if (is.null(sops_array)) {
      sops_array <- tryCatch(
        predict_markov_sops(
          model = m_boot,
          newdata = prediction_data,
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
          return(NULL)
        }
      )
    }

    if (is.null(sops_array)) {
      return(NULL)
    }

    prediction_weights <- if (newdata_supplied) {
      NULL
    } else if (
      !is.null(fwb_pred_pos) &&
        !anyNA(fwb_pred_pos) &&
        is.data.frame(fwb_weights) &&
        identical(fwb_weights$original_id, fwb_orig_id_raw)
    ) {
      fwb_weights$fwb_weight[fwb_pred_pos]
    } else {
      fwb_baseline_weights(
        fwb_weights = fwb_weights,
        baseline_data = prediction_data,
        id_var = id_var
      )
    }

    if (can_align_sops && length(sops_array) == expected_sops_len) {
      vals <- as.vector(sops_array)
      if (!cell_align$identity_order) {
        vals <- vals[cell_align$cell_index]
      }
      return(list(
        values = vals,
        weights = if (isTRUE(return_draws)) prediction_weights else NULL
      ))
    }

    array_to_df_individual(
      sops_array,
      times,
      state_factor(boot_ylevels),
      prediction_data,
      weights = prediction_weights,
      weight_col = draw_weight_col
    )
  }

  fwb_samples <- generate_fwb_bootstrap_weights(
    data = refit_data,
    id_var = id_var,
    n_boot = n_boot
  )

  boot_results <- apply_to_fwb_bootstrap(
    fwb_samples = fwb_samples,
    analysis_fn = analysis_fn,
    data = refit_data,
    id_var = id_var,
    workers = workers,
    packages = c("rms", "VGAM", "Hmisc", "stats")
  )

  boot_results <- keep_successful_draws(boot_results)

  if (can_align_sops && !any(vapply(boot_results, is.data.frame, logical(1)))) {
    n_ok <- length(boot_results)
    draw_values <- matrix(
      unlist(lapply(boot_results, `[[`, "values"), use.names = FALSE),
      nrow = n_ok,
      ncol = nrow(object),
      byrow = TRUE
    )
    summarized <- summarize_bootstrap_draw_matrix(
      object = object,
      draw_values = draw_values,
      conf_level = conf_level,
      conf_type = conf_type,
      return_draws = FALSE
    )
    final_result <- summarized$result
    boot_df <- if (isTRUE(return_draws)) {
      weight_mat <- if (!is.null(draw_weight_col)) {
        matrix(
          unlist(lapply(boot_results, `[[`, "weights"), use.names = FALSE),
          nrow = n_ok,
          ncol = n_pat_pred,
          byrow = TRUE
        )
      } else {
        NULL
      }
      build_sops_fwb_draws_df(
        draw_values = draw_values,
        prediction_data = prediction_data,
        object = object,
        pat_idx = cell_align$pat_idx,
        draw_ids = seq_len(n_ok),
        weight_mat = weight_mat,
        weight_col = draw_weight_col
      )
    } else {
      NULL
    }
  } else {
    summarized <- summarize_refit_draws(
      object,
      boot_results,
      group_cols = c("rowid", "time", "state"),
      conf_level = conf_level,
      conf_type = conf_type
    )
    final_result <- summarized$result
    boot_df <- summarized$draws
  }

  attr(final_result, "fwb_weight_type") <- "exponential"
  attr(final_result, "fwb_weight_scale") <- "cluster_mean_1"
  attr(final_result, "draw_weights_attached") <- draw_weights_attached
  attr(final_result, "draw_weight_col") <- draw_weight_col
  if (!is.null(draw_weight_omission_reason)) {
    attr(final_result, "draw_weight_omission_reason") <-
      draw_weight_omission_reason
  }

  if (return_draws) {
    attr(final_result, "draws") <- boot_df
  }

  final_result
}


# =============================================================================
# HELPER FUNCTIONS FOR INFERENCE
# =============================================================================

# The results of the successful refits as one data frame of draws, and
# `object` with the standard error and interval that these draws give each of
# its cells (the rows identified by `group_cols`).
summarize_refit_draws <- function(
  object,
  boot_results,
  group_cols,
  conf_level,
  conf_type
) {
  for (i in seq_along(boot_results)) {
    boot_results[[i]]$draw_id <- i
  }
  boot_df <- bind_rows_fill(boot_results)
  # The `by` and individual-SOP refits label their draws with
  # `state_factor()`, so a numeric response gives factor states in the draws
  # but numbers in `object`. The draws stored on the result are later joined
  # to it with data.table (`interpolate_sops()`, `avg_state_time()`), which
  # refuses to join a factor to an integer, so they take the result's type.
  # Factor and character states are left as they are.
  if (is.numeric(object$state) && !is.numeric(boot_df$state)) {
    boot_df$state <- coerce_state_like(
      as_state_labels(boot_df$state),
      object$state
    )
  }

  summary_stats <- compute_ci_from_draws(
    draws_df = boot_df,
    group_cols = group_cols,
    conf_level = conf_level,
    conf_type = conf_type,
    point_estimates = as.data.frame(object)
  )

  # merge() reorders the rows, so the cells are put back in their order.
  object$.sop_order <- seq_len(nrow(object))
  result <- merge(
    object,
    summary_stats,
    by = group_cols,
    all.x = TRUE,
    sort = FALSE
  )
  result <- result[order(result$.sop_order), , drop = FALSE]
  result$.sop_order <- NULL
  rownames(result) <- NULL
  result <- restore_sops_attrs(result, object)
  attr(result, "n_successful") <- length(boot_results)

  list(result = result, draws = boot_df)
}

# Refit bootstraps resample the refit data that `mostm()` stores on the
# model: they already exclude rows removed by `subset` and carry the row
# weights. SOP results keep that data in their "refit_data" attribute.
stored_refit_bootstrap_data <- function(object, model) {
  refit_data <- attr(object, "refit_data", exact = TRUE) %||%
    markov_model_refit_data(model)
  if (is.null(refit_data)) {
    mostr_abort(
      "Refit bootstrap inference resamples the data stored on the fitted ",
      "model, but this model has no stored data. Fit it with `mostm()`."
    )
  }
  refit_data
}

# The ordinary bootstrap resamples participants, so a small `by` group can be
# absent from a resample. That resample then has no estimate for the group,
# and the group's interval would rest on fewer resamples without notice. The
# sampled IDs are checked against the stored starting profiles before any
# refit. A missing `by` value among the starting profiles is refused by
# `stop_missing_by_values()` before the point estimate, so the complete-case
# filter below only guards against a profile that belongs to no group.
check_bootstrap_by_groups <- function(boot_ids, baseline_data, id_var, by) {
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
  missing_counts <- stats::setNames(integer(length(groups)), groups)
  for (sample in boot_ids) {
    present <- labels[match(as.character(sample$original_id), ids)]
    absent <- setdiff(groups, present)
    missing_counts[absent] <- missing_counts[absent] + 1L
  }
  missing_counts <- missing_counts[missing_counts > 0L]
  if (length(missing_counts) == 0L) {
    return(invisible(NULL))
  }
  shown <- utils::head(missing_counts, 5L)
  mostr_abort(
    "The ordinary bootstrap left out every participant of ",
    paste0(
      "`",
      names(shown),
      "` in ",
      shown,
      " of ",
      length(boot_ids),
      " resamples",
      collapse = "; "
    ),
    if (length(missing_counts) > length(shown)) "; and other groups",
    ", so those groups' intervals would rest on fewer resamples. Use ",
    "`method = \"fwb\"`, which keeps every participant in every refit, or ",
    "combine small groups."
  )
}

# The ordinary bootstrap can also leave out every participant who was ever
# observed after being in a rare state. That resample's refit has no estimate
# for leaving the state, so it can't predict for a prediction profile that
# starts there; with supplied `newdata`, such a profile is in every resample's
# predictions. The sampled IDs are checked against the refit data before any
# refit, as in `check_bootstrap_by_groups()`. A state counts as present when a
# sampled participant holds it in a previous-state column (`state_cols`: `p_var`,
# and `p2_var` for a second-order fit). The response does not count: a
# participant who only enters the state at the last visit shows nothing about
# leaving it, and the refit's previous-state column lacks that level. A state
# that no profile starts from may be missing: it gets probability 0 in that
# draw.
#
# `starting_states` is a named list from `bootstrap_starting_states()`: for
# each previous-state column, the state labels that prediction starts from.
check_bootstrap_starting_states <- function(
  boot_ids,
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
  present <- bootstrap_state_presence(
    boot_ids,
    refit_data = refit_data,
    id_var = id_var,
    cols = state_cols,
    states = starting
  )
  missing_counts <- colSums(!present)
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
      if (length(hits) == 0L) {
        return(NA_character_)
      }
      paste0("`", column, "` = ", paste(hits, collapse = ", "))
    },
    character(1)
  )
  columns <- columns[!is.na(columns)]
  one <- length(states) == 1L
  mostr_abort(
    "The ordinary bootstrap left out every participant who was ever in ",
    bootstrap_count_text(missing_counts, length(boot_ids)),
    " (counting a visit in a state only when the participant's next visit is ",
    "observed), but some prediction profiles start from ",
    if (one) "that state" else "those states",
    " (",
    paste(columns, collapse = "; "),
    "). The refit of such a resample has no estimate for leaving the ",
    "state, so it can't predict for those profiles. Use `method = \"fwb\"`, ",
    "which keeps every participant in every refit, or remove those profiles ",
    "from `newdata`."
  )
}

# A second-order model predicts each later visit from pairs of previous
# states that are outcome states of the fit, so it can't predict from a
# starting state that is not an outcome state (issue #55; this holds for the
# original fit too). An ordinary bootstrap resample can hold participants who
# start in a state (their previous state at the first visit) while no participant
# of the resample moves into it: its refit's outcome states then lack that
# state, and every prediction for those participants would fail. Rather than lose
# exactly those draws, which would bias the intervals, such resamples are
# refused before any refit. A first-order refit predicts these participants and
# gives the state probability 0, so the check applies only with `p2_var`.
check_bootstrap_second_order_outcomes <- function(
  boot_ids,
  refit_data,
  id_var,
  response_col,
  previous_cols,
  p2_var
) {
  if (is.null(p2_var)) {
    return(invisible(NULL))
  }
  previous_cols <- intersect(previous_cols, names(refit_data))
  states <- unique(unlist(
    lapply(previous_cols, function(col) observed_state_labels(refit_data, col)),
    use.names = FALSE
  ))
  if (length(states) == 0L) {
    return(invisible(NULL))
  }
  as_previous <- bootstrap_state_presence(
    boot_ids,
    refit_data = refit_data,
    id_var = id_var,
    cols = previous_cols,
    states = states
  )
  as_outcome <- bootstrap_state_presence(
    boot_ids,
    refit_data = refit_data,
    id_var = id_var,
    cols = response_col,
    states = states
  )
  counts <- colSums(as_previous & !as_outcome)
  names(counts) <- states
  counts <- counts[counts > 0L]
  if (length(counts) == 0L) {
    return(invisible(NULL))
  }
  one <- length(counts) == 1L
  mostr_abort(
    "The ordinary bootstrap drew resamples with participants who start in a ",
    "state that no participant of the resample moves into: ",
    bootstrap_count_text(counts, length(boot_ids)),
    ". The refit of such a resample has ",
    if (one) "that state" else "those states",
    " only as starting states, not as outcomes, and a second-order model ",
    "can't predict from a starting state that is not an outcome. Use ",
    "`method = \"fwb\"`, which keeps every participant in every refit."
  )
}

# The states that prediction starts from, for each previous-state column in
# `state_vars`: the values of supplied prediction `profiles` (NULL when the
# profiles come from each resample's own participants). `variables` never sets a
# previous-state column here: `inferences()` refuses that for the bootstrap.
bootstrap_starting_states <- function(profiles, state_vars) {
  out <- list()
  for (column in unique(state_vars)) {
    values <- if (is.data.frame(profiles) && column %in% names(profiles)) {
      as_state_labels(profiles[[column]])
    }
    values <- unique(values[!is.na(values)])
    if (length(values) > 0L) {
      out[[column]] <- values
    }
  }
  out
}

validate_refit_bootstrap_data <- function(refit_data, id_var, time_var) {
  validate_markov_id_var(
    id_var,
    refit_data,
    "the refit data stored on the fitted model"
  )

  if (!is.null(time_var) && time_var %in% names(refit_data)) {
    rows_per_participant <- tabulate(match(
      refit_data[[id_var]],
      unique(refit_data[[id_var]])
    ))

    if (all(rows_per_participant == 1)) {
      mostr_abort(
        "Bootstrap inference requires full longitudinal data (all time ",
        "points), but the refit data stored on the fitted model contain one ",
        "row per participant. Fit the model to the full longitudinal data.\n",
        "For simulation: baseline-only prediction profiles are supported."
      )
    }
  }

  invisible(NULL)
}

bootstrap_avg_df_to_matrices <- function(
  boot_avg,
  grid,
  times,
  states,
  variables
) {
  out <- vector("list", nrow(grid))

  for (cf_i in seq_len(nrow(grid))) {
    keep <- rep(TRUE, nrow(boot_avg))
    for (v in names(variables)) {
      keep <- keep & boot_avg[[v]] == grid[[v]][cf_i]
    }

    df <- boot_avg[keep, , drop = FALSE]
    mat <- matrix(
      df$estimate,
      nrow = length(times),
      ncol = length(states),
      byrow = FALSE
    )
    out[[cf_i]] <- mat
  }

  out
}

complete_bootstrap_sop_states <- function(
  boot_avg,
  times,
  y_levels,
  variables,
  by = NULL
) {
  group_cols <- unique(c(names(variables), by))
  group_values <- unique(boot_avg[, group_cols, drop = FALSE])
  base <- expand.grid(
    time = times,
    state = y_levels,
    KEEP.OUT.ATTRS = FALSE
  )

  pieces <- vector("list", nrow(group_values))
  for (i in seq_len(nrow(group_values))) {
    piece <- base
    for (col in group_cols) {
      piece[[col]] <- group_values[[col]][i]
    }
    pieces[[i]] <- piece
  }

  full <- bind_rows_fill(pieces)
  keys <- unique(c("time", "state", group_cols))
  out <- merge(full, boot_avg, by = keys, all.x = TRUE, sort = FALSE)
  out$estimate[is.na(out$estimate)] <- 0
  out
}

# =============================================================================
# DIRECT FWB REFITTING, PRE-COMPILED SPLIT PLANS & MATRIX SUMMARIZATION
# =============================================================================

# Detect when a test replaces an internal package binding (such as
# `predict_markov_sops` or `bootstrap_analysis_wrapper`) with a mock closure so
# the bootstrap paths defer to the mocked function instead of bypassing it.
bootstrap_binding_is_mocked <- function(fn) {
  env <- environment(fn)
  !is.environment(env) ||
    !isNamespace(env) ||
    !identical(getNamespaceName(env), "mostr")
}

# Prepare a reusable direct FWB refitter (`rms::orm.fit()` / `VGAM::vglm.fit()`)
# once before the FWB loop. Because FWB assigns strictly positive weights to
# every participant in `refit_data`, checking `drop_absent_states()` once on
# `refit_data` confirms no state or factor level is dropped on any draw.
prepare_fwb_bootstrap_refitter <- function(
  model,
  refit_data,
  factor_cols,
  y_levels,
  absorb,
  use_coefstart
) {
  present <- tryCatch(
    drop_absent_states(
      data = refit_data,
      factor_cols = factor_cols,
      response_col = bootstrap_response_column(model),
      original_data = refit_data,
      y_levels = y_levels,
      absorb = absorb
    ),
    error = function(e) NULL
  )
  if (
    is.null(present) ||
      length(present$missing_levels) > 0L ||
      isTRUE(present$levels_dropped)
  ) {
    return(NULL)
  }
  prepare_fwb_refitter(
    model = model,
    refit_data = refit_data,
    use_coefstart = use_coefstart
  )
}

# Run one FWB refit through `run_fwb_refit()`, preserving `use_coefstart`
# retry (`drop_coefstart = TRUE`) and failure-to-warning/NULL conversion
# identical to `bootstrap_analysis_wrapper()`.
fwb_direct_refit_wrapper <- function(
  fwb_refitter,
  fwb_weights,
  model,
  boot_data = NULL,
  fit_weights = NULL,
  use_coefstart = FALSE,
  y_levels = NULL,
  absorb = NULL
) {
  fit_model <- bootstrap_refit_model(model)
  coefstart <- NULL
  if (isTRUE(use_coefstart) && inherits(fit_model, c("mostm_vglm", "vglm"))) {
    coefstart <- fwb_refitter$model_coef %||% stats::coef(fit_model)
  }
  uses_coefstart <- !is.null(coefstart) ||
    !is.null(fwb_refitter$stored_coefstart) ||
    !is.null(bootstrap_model_call(fit_model)$coefstart)

  refit <- function(with_coefstart) {
    run_fwb_refit(
      refitter = fwb_refitter,
      fwb_weights = fwb_weights,
      model = model,
      boot_data = boot_data,
      fit_weights = fit_weights,
      coefstart = if (with_coefstart) coefstart else NULL,
      drop_coefstart = !with_coefstart
    )
  }

  m_boot <- tryCatch(
    if (uses_coefstart) {
      tryCatch(refit(TRUE), error = function(e) refit(FALSE))
    } else {
      refit(FALSE)
    },
    error = function(e) {
      warning("Bootstrap model fitting failed: ", e$message)
      NULL
    }
  )

  list(
    model = m_boot,
    data = boot_data,
    ylevels = y_levels,
    absorb = absorb,
    missing_states = character(0)
  )
}

# Compare the design-relevant fields of two rms `Design`/`zDesign` objects
# (ignoring sample summaries like `limits` that do not affect `model.matrix`).
rms_design_specs_identical <- function(d1, d2) {
  if (is.null(d1) && is.null(d2)) {
    return(TRUE)
  }
  if (is.null(d1) || is.null(d2)) {
    return(FALSE)
  }
  identical(d1$colnames, d2$colnames) &&
    identical(d1$name, d2$name) &&
    identical(d1$assume.code, d2$assume.code) &&
    identical(d1$parms, d2$parms) &&
    identical(d1$interactions, d2$interactions)
}

# Verify that a pre-compiled `split_plan` built from `orig_model` produces the
# exact same design matrices and threshold/constraint structure for `boot_model`.
# In ordinary bootstrap, data-dependent spline knots (`rcs(x, 3)`, `ns(x, 3)`)
# or dropped factor levels can differ between resamples, in which case this
# returns FALSE so the draw falls back cleanly to building its own design.
split_plan_compatible_with_refit <- function(
  split_plan,
  orig_model,
  boot_model,
  Gamma_boot,
  boot_ylevels,
  boot_absorb,
  settings
) {
  if (
    is.null(split_plan) ||
      !is.matrix(Gamma_boot) ||
      !identical(nrow(Gamma_boot), split_plan$M) ||
      !identical(colnames(Gamma_boot), split_plan$col_names) ||
      !identical(as_state_labels(boot_ylevels), split_plan$y_levels) ||
      !identical(
        as_state_labels(boot_absorb %||% character(0)),
        as_state_labels(settings$absorb %||% character(0))
      )
  ) {
    return(FALSE)
  }

  fit_orig <- sops_model_fit(orig_model)
  fit_boot <- sops_model_fit(boot_model)
  engine <- split_plan$engine

  if (identical(engine, "orm")) {
    return(
      rms_design_specs_identical(fit_boot$Design, fit_orig$Design) &&
        rms_design_specs_identical(fit_boot$zDesign, fit_orig$zDesign) &&
        identical(fit_boot$sformula, fit_orig$sformula) &&
        identical(fit_boot$zsformula, fit_orig$zsformula) &&
        identical(
          attr(fit_boot$terms, "predvars"),
          attr(fit_orig$terms, "predvars")
        )
    )
  }

  if (identical(engine, "vglm")) {
    terms_orig <- tryCatch(
      methods::slot(fit_orig, "terms")$terms,
      error = function(e) NULL
    )
    terms_boot <- tryCatch(
      methods::slot(fit_boot, "terms")$terms,
      error = function(e) NULL
    )
    if (is.null(terms_orig) || is.null(terms_boot)) {
      return(FALSE)
    }
    return(
      identical(
        attr(terms_boot, "predvars"),
        attr(terms_orig, "predvars")
      ) &&
        identical(
          methods::slot(fit_boot, "smart.prediction"),
          methods::slot(fit_orig, "smart.prediction")
        ) &&
        identical(
          methods::slot(fit_boot, "xlevels"),
          methods::slot(fit_orig, "xlevels")
        ) &&
        identical(
          methods::slot(fit_boot, "contrasts"),
          methods::slot(fit_orig, "contrasts")
        ) &&
        identical(
          methods::slot(fit_boot, "constraints"),
          methods::slot(fit_orig, "constraints")
        )
    )
  }

  FALSE
}

# Given total weight per unique initial profile (`init_w_total`), compute exact
# starting-state collapse weights (`init_weights`) and group-averaging weights
# (`chain_weights`). Because chain transitions after visit 1 are linear in the
# visit-1 state distribution, weighting initial profiles by
# `init_w / chain_w` and chains by `chain_w / group_w` is algebraically exact.
compute_avg_split_weights <- function(
  init_w_total,
  init_to_chain,
  do_collapse,
  chain_group,
  n_groups
) {
  if (do_collapse) {
    chain_w_total <- as.numeric(rowsum(
      init_w_total,
      init_to_chain,
      reorder = TRUE
    ))
    denom_init <- chain_w_total[init_to_chain]
    init_weights <- ifelse(denom_init > 0, init_w_total / denom_init, 0)
  } else {
    chain_w_total <- init_w_total
    init_weights <- numeric()
  }

  group_w_total <- numeric(n_groups)
  grp_sums <- rowsum(chain_w_total, chain_group, reorder = TRUE)
  group_w_total[as.integer(rownames(grp_sums))] <- as.numeric(grp_sums)
  denom_chain <- group_w_total[chain_group]
  chain_weights <- ifelse(denom_chain > 0, chain_w_total / denom_chain, 0)

  list(
    init_weights = as.double(init_weights),
    chain_weights = as.double(chain_weights)
  )
}

# Pre-compile a deduplicated + post-visit-1 collapsed split SOP plan for
# `avg_sops` bootstrap/FWB draws when `newdata_cf` is fixed across all draws.
prepare_avg_bootstrap_split_plan <- function(
  model,
  newdata_cf,
  grid,
  variables,
  by,
  times,
  settings,
  object,
  group_cols
) {
  n_cf <- nrow(grid)
  if (
    !is.data.frame(newdata_cf) ||
      nrow(newdata_cf) < 1L ||
      n_cf < 1L ||
      nrow(newdata_cf) %% n_cf != 0L
  ) {
    return(NULL)
  }
  n_each <- nrow(newdata_cf) / n_cf
  group_cols_pred <- unique(c(names(variables), by))
  group_setup <- if (is.null(by)) {
    list(
      rows = seq_len(nrow(newdata_cf)),
      groups = rep(seq_len(n_cf), each = n_each),
      n_groups = n_cf,
      metadata = grid[, names(variables), drop = FALSE]
    )
  } else {
    posterior_group_setup(newdata_cf, group_cols_pred)
  }

  prediction_data <- newdata_cf[group_setup$rows, , drop = FALSE]
  stop_absorbing_start(prediction_data, settings, source = "rows")
  prediction_data <- prepare_prediction_rows(model, prediction_data, settings)
  n_rows <- nrow(prediction_data)

  if (n_rows == 1L) {
    U_init <- 1L
    U_chain <- 1L
    do_collapse <- FALSE
    init_map <- 1L
    init_to_chain <- 1L
    newdata_init <- prediction_data
    newdata_chain <- prediction_data
    chain_group <- as.integer(group_setup$groups[1L])
    default_weights <- list(init_weights = numeric(), chain_weights = 1)
  } else {
    dedup_init <- deduplicate_sop_profiles(
      model = model,
      data = prediction_data,
      settings = settings,
      extra_keep_cols = group_cols_pred
    )
    if (is.null(dedup_init)) {
      return(NULL)
    }
    U_init <- dedup_init$n_unique
    init_map <- as.integer(dedup_init$map)
    newdata_init <- prediction_data[dedup_init$first_idx, , drop = FALSE]
    init_group <- as.integer(group_setup$groups[dedup_init$first_idx])
    init_counts <- as.double(dedup_init$counts)

    # Never collapse across a starting-state column that defines output groups.
    chain_exclude <- setdiff(c(settings$p_var, settings$p2_var), group_cols_pred)
    if (U_init == 1L || length(chain_exclude) == 0L) {
      U_chain <- U_init
      init_to_chain <- seq_len(U_init)
      chain_first_init <- seq_len(U_init)
      newdata_chain <- newdata_init
    } else {
      dedup_chain <- deduplicate_sop_profiles(
        model = model,
        data = newdata_init,
        settings = settings,
        extra_keep_cols = group_cols_pred,
        exclude_cols = chain_exclude
      )
      if (is.null(dedup_chain)) {
        U_chain <- U_init
        init_to_chain <- seq_len(U_init)
        chain_first_init <- seq_len(U_init)
        newdata_chain <- newdata_init
      } else {
        U_chain <- dedup_chain$n_unique
        init_to_chain <- as.integer(dedup_chain$map)
        chain_first_init <- as.integer(dedup_chain$first_idx)
        newdata_chain <- newdata_init[chain_first_init, , drop = FALSE]
      }
    }
    do_collapse <- U_chain < U_init
    chain_group <- as.integer(init_group[chain_first_init])
    default_weights <- compute_avg_split_weights(
      init_w_total = init_counts,
      init_to_chain = init_to_chain,
      do_collapse = do_collapse,
      chain_group = chain_group,
      n_groups = group_setup$n_groups
    )
  }

  split_plan <- build_sop_split_plan(
    model = model,
    newdata_u = newdata_init,
    times = times,
    settings = settings,
    init_to_chain = if (do_collapse) init_to_chain else integer(),
    init_weights = if (do_collapse) default_weights$init_weights else numeric(),
    newdata_chain = newdata_chain,
    rows_prepared = TRUE,
    require_budget = TRUE
  )
  if (is.null(split_plan)) {
    return(NULL)
  }

  cells <- posterior_group_cells(
    group_setup$metadata,
    split_plan$times,
    settings$y_levels
  )
  object_keys <- sop_draw_cell_key(object, group_cols)
  cell_index <- match(object_keys, sop_draw_cell_key(cells, group_cols))
  if (anyNA(cell_index)) {
    return(NULL)
  }

  list(
    split_plan = split_plan,
    group_setup = group_setup,
    n_cf = n_cf,
    n_each = n_each,
    do_collapse = do_collapse,
    init_map = init_map,
    init_to_chain = init_to_chain,
    chain_group = chain_group,
    default_chain_weights = default_weights$chain_weights,
    cell_index = cell_index,
    identity_order = identical(cell_index, seq_len(length(cell_index)))
  )
}

# Execute one `avg_sops` bootstrap/FWB draw on a pre-compiled split plan.
# Returns `list(status = "ok", values = <numeric>)`, `list(status = "incompatible")`,
# or `list(status = "crossed_or_na")` so callers route crossed/NA draws directly
# to un-deduplicated `predict_markov_sops()` for exact diagnostic counts.
run_avg_bootstrap_split_draw <- function(
  fixed_plan,
  orig_model,
  m_boot,
  boot_ylevels,
  boot_absorb,
  settings,
  baseline_weights = NULL
) {
  Gamma_boot <- model_gamma_matrix(sops_model_fit(m_boot))
  if (
    !split_plan_compatible_with_refit(
      split_plan = fixed_plan$split_plan,
      orig_model = orig_model,
      boot_model = m_boot,
      Gamma_boot = Gamma_boot,
      boot_ylevels = boot_ylevels,
      boot_absorb = boot_absorb,
      settings = settings
    )
  ) {
    return(list(status = "incompatible"))
  }

  sp <- fixed_plan$split_plan
  if (is.null(baseline_weights)) {
    chain_w <- fixed_plan$default_chain_weights
  } else {
    row_w <- rep(as.double(baseline_weights), times = fixed_plan$n_cf)[
      fixed_plan$group_setup$rows
    ]
    init_w_total <- as.numeric(rowsum(
      row_w,
      fixed_plan$init_map,
      reorder = TRUE
    ))
    w_res <- compute_avg_split_weights(
      init_w_total = init_w_total,
      init_to_chain = fixed_plan$init_to_chain,
      do_collapse = fixed_plan$do_collapse,
      chain_group = fixed_plan$chain_group,
      n_groups = fixed_plan$group_setup$n_groups
    )
    if (fixed_plan$do_collapse) {
      sp$init_weights <- w_res$init_weights
    }
    chain_w <- w_res$chain_weights
  }

  res <- run_sop_split_plan(
    split_plan = sp,
    model = m_boot,
    Gamma = Gamma_boot,
    n_groups = fixed_plan$group_setup$n_groups,
    chain_group = fixed_plan$chain_group,
    chain_weights = chain_w,
    n_threads = 1L
  )
  if (any(res$has_na) || any(res$crossed_draws)) {
    return(list(status = "crossed_or_na"))
  }

  vals <- as.numeric(aperm(res$values, c(1L, 3L, 4L, 2L)))
  if (!fixed_plan$identity_order) {
    vals <- vals[fixed_plan$cell_index]
  }
  list(status = "ok", values = vals)
}

# Zero-pad absent outcome states and align a single-draw `[1 x (G*T*K_boot)]`
# matrix from `predict_avg_sops_draws_matrix()` to `object`'s row order.
align_avg_draw_matrix_row <- function(
  avg_res,
  boot_ylevels,
  ylevel_names,
  n_times,
  n_states,
  group_cols_pred,
  object_group_keys,
  object_cell_index
) {
  if (length(avg_res$times) != n_times) {
    return(NULL)
  }
  G_draw <- avg_res$group_setup$n_groups
  boot_labels <- as_state_labels(boot_ylevels)
  k_boot <- length(boot_labels)
  vals <- as.numeric(avg_res$draw_values)
  if (length(vals) != n_times * k_boot * G_draw) {
    return(NULL)
  }

  if (k_boot < n_states || !identical(boot_labels, ylevel_names)) {
    present_idx <- match(boot_labels, ylevel_names)
    if (anyNA(present_idx)) {
      return(NULL)
    }
    arr_boot <- array(vals, dim = c(n_times, k_boot, G_draw))
    arr_full <- array(0, dim = c(n_times, n_states, G_draw))
    arr_full[, present_idx, ] <- arr_boot
  } else {
    arr_full <- array(vals, dim = c(n_times, n_states, G_draw))
  }

  n_obj_groups <- length(object_group_keys)
  if (length(group_cols_pred) > 0L) {
    draw_group_keys <- sop_draw_cell_key(
      avg_res$group_setup$metadata,
      group_cols_pred
    )
    grp_pos <- match(object_group_keys, draw_group_keys)
    if (anyNA(grp_pos)) {
      arr_out <- array(NA_real_, dim = c(n_times, n_states, n_obj_groups))
      ok <- !is.na(grp_pos)
      if (any(ok)) {
        arr_out[, , ok] <- arr_full[, , grp_pos[ok], drop = FALSE]
      }
      arr_full <- arr_out
    } else if (
      G_draw != n_obj_groups || !identical(grp_pos, seq_len(n_obj_groups))
    ) {
      arr_full <- arr_full[, , grp_pos, drop = FALSE]
    }
  } else if (G_draw != 1L) {
    return(NULL)
  }

  as.numeric(arr_full)[object_cell_index]
}

# Pre-compile a deduplicated first-order split SOP plan for individual `sops()`
# FWB draws where `prediction_data` is fixed across all draws.
prepare_sops_bootstrap_split_plan <- function(
  model,
  prediction_data,
  times,
  settings
) {
  stop_absorbing_start(prediction_data, settings, source = "rows")
  pred_prepared <- prepare_prediction_rows(model, prediction_data, settings)
  dedup <- deduplicate_sop_profiles(
    model = model,
    data = pred_prepared,
    settings = settings
  )
  is_reduced <- !is.null(dedup) && dedup$n_unique < nrow(pred_prepared)
  newdata_u <- if (is_reduced) {
    pred_prepared[dedup$first_idx, , drop = FALSE]
  } else {
    pred_prepared
  }
  split_plan <- build_sop_split_plan(
    model = model,
    newdata_u = newdata_u,
    times = times,
    settings = settings,
    rows_prepared = TRUE,
    require_budget = TRUE
  )
  if (is.null(split_plan)) {
    return(NULL)
  }
  list(
    split_plan = split_plan,
    is_reduced = is_reduced,
    map = if (is_reduced) dedup$map else NULL
  )
}

run_sops_bootstrap_split_draw <- function(
  fixed_plan,
  orig_model,
  m_boot,
  boot_ylevels,
  boot_absorb,
  settings
) {
  Gamma_boot <- model_gamma_matrix(sops_model_fit(m_boot))
  if (
    !split_plan_compatible_with_refit(
      split_plan = fixed_plan$split_plan,
      orig_model = orig_model,
      boot_model = m_boot,
      Gamma_boot = Gamma_boot,
      boot_ylevels = boot_ylevels,
      boot_absorb = boot_absorb,
      settings = settings
    )
  ) {
    return(NULL)
  }
  res <- run_sop_split_plan(
    split_plan = fixed_plan$split_plan,
    model = m_boot,
    Gamma = Gamma_boot,
    n_threads = 1L
  )
  if (any(res$has_na) || any(res$crossed_draws)) {
    return(NULL)
  }
  arr_u <- array(
    res$values,
    dim = c(
      fixed_plan$split_plan$U_chain,
      length(fixed_plan$split_plan$times),
      fixed_plan$split_plan$n_states
    )
  )
  if (fixed_plan$is_reduced) {
    arr_u[fixed_plan$map, , , drop = FALSE]
  } else {
    arr_u
  }
}

# Summarize a `[n_draws x n_cells]` draw matrix aligned 1-to-1 with `object`
# rows via `summarize_draw_matrix_native()` (respecting `use_r_engine = TRUE`).
summarize_bootstrap_draw_matrix <- function(
  object,
  draw_values,
  conf_level,
  conf_type,
  return_draws = FALSE
) {
  conf_level <- validate_conf_level(conf_level)
  if (
    !is.character(conf_type) ||
      length(conf_type) != 1L ||
      is.na(conf_type) ||
      !conf_type %in% c("perc", "wald")
  ) {
    mostr_abort("conf_type must be 'perc' or 'wald'")
  }

  alpha <- 1 - conf_level
  is_perc <- identical(conf_type, "perc")
  stats <- summarize_draw_matrix_native(
    draw_values = draw_values,
    alpha = alpha,
    is_perc = is_perc,
    critical = abs(stats::qnorm(alpha / 2)),
    point_estimates = if (is_perc) numeric() else as.double(object$estimate),
    summary_mode = 0L
  )
  warn_undefined_bootstrap_draw_counts(stats$n_nan, nrow(draw_values))

  result <- object
  result$conf.low <- as.numeric(stats$conf.low)
  result$conf.high <- as.numeric(stats$conf.high)
  result$std.error <- as.numeric(stats$std.error)
  rownames(result) <- NULL
  result <- restore_sops_attrs(result, object)
  attr(result, "n_successful") <- nrow(draw_values)

  boot_df <- if (isTRUE(return_draws)) {
    build_avg_bootstrap_draws_df(
      draw_values = draw_values,
      object = object,
      draw_ids = seq_len(nrow(draw_values))
    )
  } else {
    NULL
  }

  list(result = result, draws = boot_df)
}

warn_undefined_bootstrap_draw_counts <- function(n_nan, n_draws) {
  affected <- which(n_nan > 0L)
  if (length(affected) == 0L) {
    return(invisible(NULL))
  }
  worst <- max(n_nan[affected])
  counts <- paste(worst, "of", n_draws, "draws")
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

build_avg_bootstrap_draws_df <- function(draw_values, object, draw_ids) {
  meta_cols <- setdiff(names(object), inference_columns())
  meta <- as.data.frame(object)[, meta_cols, drop = FALSE]
  n_draws <- nrow(draw_values)
  n_cells <- ncol(draw_values)
  n_out <- n_draws * n_cells
  idx <- rep.int(seq_len(n_cells), times = n_draws)

  cols <- lapply(as.list(meta), function(col) {
    if (!is.null(dim(col))) {
      col[idx, , drop = FALSE]
    } else {
      rep(col, times = n_draws)
    }
  })
  cols$estimate <- as.vector(t(draw_values))
  cols$draw_id <- rep(draw_ids, each = n_cells)

  structure(
    cols,
    class = "data.frame",
    row.names = .set_row_names(n_out)
  )
}

build_sops_fwb_draws_df <- function(
  draw_values,
  prediction_data,
  object,
  pat_idx,
  draw_ids,
  weight_mat = NULL,
  weight_col = NULL
) {
  n_draws <- nrow(draw_values)
  n_cells <- ncol(draw_values)
  n_out <- n_draws * n_cells
  full_pat_idx <- rep.int(pat_idx, times = n_draws)

  cols <- lapply(as.list(prediction_data), function(col) {
    if (!is.null(dim(col))) {
      col[full_pat_idx, , drop = FALSE]
    } else {
      col[full_pat_idx]
    }
  })
  if (!"rowid" %in% names(cols)) {
    cols$rowid <- rep(object$rowid, times = n_draws)
  }
  cols$time <- rep(object$time, times = n_draws)
  cols$state <- rep(object$state, times = n_draws)
  cols$estimate <- as.vector(t(draw_values))
  if (!is.null(weight_mat) && !is.null(weight_col)) {
    cols[[weight_col]] <- as.vector(t(weight_mat[, pat_idx, drop = FALSE]))
  }
  cols$draw_id <- rep(draw_ids, each = n_cells)

  structure(
    cols,
    class = "data.frame",
    row.names = .set_row_names(n_out)
  )
}
