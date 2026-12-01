# SOP refit-bootstrap inference.

# =============================================================================
# BOOTSTRAP-BASED INFERENCE
# =============================================================================

#' Bootstrap-Based Inference for SOPs
#'
#' Internal function that implements bootstrap inference for SOPs. Resamples
#' patients with replacement, refits the model, and computes SOPs for each
#' bootstrap sample.
#'
#' @param object A `markov_avg_sops` object, or a `markov_sops` object when
#'   `method = "fwb"`.
#' @param method `"bootstrap"`, which resamples patients, or `"fwb"`, which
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

  if (
    can_use_sop_bootstrap_batch(
      attr(object, "model"),
      markov_result_settings(object),
      workers
    )
  ) {
    fast_res <- inferences_bootstrap_avg_sops_fast(
      object = object,
      method = method,
      n_boot = n_boot,
      workers = workers,
      conf_level = conf_level,
      conf_type = conf_type,
      return_draws = return_draws,
      use_coefstart = use_coefstart,
      return_matrix_only = FALSE
    )
    if (!is.null(fast_res)) {
      return(fast_res)
    }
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
  # Without `newdata`, each draw starts every patient at this visit, as the
  # point estimate does.
  first_followup_time <-
    markov_model_starting_profile_metadata(model)$first_followup_time

  if (newdata_supplied && method == "fwb") {
    warn_fixed_profile_bootstrap_weights("FWB")
  }

  # Dimensions for result expansion
  n_times <- length(times)
  n_states <- length(y_levels)

  # --- 2. Identify State Columns ---
  factor_cols <- bootstrap_state_columns(
    model,
    refit_data,
    settings$p_var,
    settings$p2_var
  )

  # Prebuilt native context for zero-formula-parsing FWB refits.
  orm_fwb_ctx <- if (method == "fwb" && mostr_can_fast_bootstrap(model)) {
    mostr_build_bootstrap_context(model, refit_data, id_var)
  } else {
    NULL
  }

  # --- 3. Define Analysis Function ---
  analysis_fn <- function(boot_data, fwb_weights = NULL) {
    baseline_anchor <- NULL
    if (method == "bootstrap") {
      # A patient sampled more than once represents distinct bootstrap
      # patients, so the ID column takes the unique bootstrap identifier
      # instead of the repeated source identifier.
      boot_data[[id_var]] <- boot_data$new_id
    }

    fit_weights <- NULL
    if (method == "fwb") {
      fit_weights <- boot_data$fwb_weight
    }

    # A. Relevel factors and refit model (fast invariant-X path for mostr_fit FWB)
    m_boot <- if (method == "fwb" && !is.null(orm_fwb_ctx) && !is.null(fwb_weights)) {
      mostr_fast_fwb_refit(orm_fwb_ctx, fwb_weights)
    } else {
      NULL
    }
    if (!is.null(m_boot)) {
      boot_ylevels <- y_levels
      boot_absorb <- settings$absorb
      missing_states <- character(0)
    } else {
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
      boot_data <- boot_result$data
      boot_ylevels <- boot_result$ylevels
      boot_absorb <- boot_result$absorb
      missing_states <- boot_result$missing_states
    }

    if (is.null(m_boot)) {
      return(NULL)
    }

    # Get states present in original numbering (for mapping back later)
    ylevel_names <- as_state_labels(y_levels)
    states_present <- ylevel_names[
      !ylevel_names %in% as_state_labels(missing_states)
    ]

    grid <- create_counterfactual_grid(variables)
    if (newdata_supplied) {
      newdata_cf <- prediction_data
      n_cf <- nrow(grid)
      if (is.null(newdata_cf) || nrow(newdata_cf) %% n_cf != 0L) {
        mostr_abort(
          "Stored prediction data is not aligned with counterfactual grid."
        )
      }
      baseline_weights <- NULL
    } else {
      # B. Compute standardized SOPs using G-computation on bootstrap data
      # Extract baseline data (one row per patient, at `first_followup_time`
      # as in the point estimate)
      if (method == "bootstrap") {
        baseline_boot <- markov_bootstrap_starting_rows(
          boot_data,
          id_var = "new_id",
          time_var = settings$time_var,
          first_followup_time = first_followup_time
        )
        baseline_weights <- NULL
      } else {
        baseline_boot <- markov_bootstrap_starting_rows(
          boot_data,
          id_var = id_var,
          time_var = settings$time_var,
          first_followup_time = first_followup_time
        )
        baseline_weights <- fwb_baseline_weights(
          fwb_weights = fwb_weights,
          baseline_data = baseline_boot,
          id_var = id_var
        )
      }

      baseline_anchor <- empirical_baseline_anchor_from_data(
        x = object,
        baseline = baseline_boot,
        baseline_time = 0,
        weights = baseline_weights,
        model = m_boot
      )

      # Create counterfactual datasets for each variable value
      newdata_cf <- create_counterfactual_data(
        baseline_boot,
        grid,
        variables,
        by = by
      )
    }

    # Compute marginalized SOPs for counterfactual data. When `newdata` was not
    # supplied, `avg_sops_point_factorized()` evaluates unique baseline profiles
    # once and aggregates directly in C++ (with FWB weights when present).
    boot_settings <- markov_settings_update(
      settings,
      y_levels = state_factor(boot_ylevels),
      absorb = boot_absorb
    )
    start_context <- markov_start_prediction_context(
      model = m_boot,
      newdata_pred = newdata_cf,
      settings = boot_settings,
      newdata_supplied = newdata_supplied,
      base_newdata = if (newdata_supplied) {
        attr(object, "newdata_orig")
      } else {
        baseline_boot
      }
    )
    boot_avg <- NULL
    if (
      !newdata_supplied &&
        mostr_use_fast_path() &&
        identical(predict_markov_sops, predict_markov_sops_default)
    ) {
      fast_status <- tryCatch(
        list(
          ok = TRUE,
          val = avg_sops_point_factorized(
            model = m_boot,
            baseline_data = baseline_boot,
            newdata_expanded = newdata_cf,
            grid = grid,
            variables = variables,
            by = by,
            times = times,
            settings = boot_settings,
            weights = baseline_weights,
            start_context = start_context
          )
        ),
        error = function(e) {
          rethrow_crossed_thresholds(e)
          warning("soprob_markov failed: ", e$message)
          list(ok = FALSE, val = NULL)
        }
      )
      if (!fast_status$ok) {
        return(NULL)
      }
      boot_avg <- fast_status$val
    }

    if (is.null(boot_avg)) {
      sops_array <- tryCatch(
        predict_markov_sops(
          model = m_boot,
          newdata = newdata_cf,
          times = times,
          settings = boot_settings,
          .start_context = start_context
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

      # C. Marginalize (average) across patients for each counterfactual
      # sops_array is [n_pat, n_times, n_boot_states]
      n_cf <- nrow(grid)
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
    } else {
      n_cf <- nrow(grid)
    }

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
      p2_var = settings$p2_var,
      model = model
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
      packages = bootstrap_worker_packages(model)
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
      packages = bootstrap_worker_packages(model)
    )
  }

  # --- 5. Combine and Compute Summary Statistics ---
  boot_results <- keep_successful_draws(boot_results)
  baseline_anchor_draws <- combine_baseline_anchor_draws(
    lapply(boot_results, attr, "baseline_anchor"),
    seq_along(boot_results)
  )

  group_cols <- c("time", "state", names(variables))
  if (!is.null(by)) {
    group_cols <- unique(c(group_cols, by))
  }
  summarized <- summarize_refit_draws(
    object,
    boot_results,
    group_cols = group_cols,
    conf_level = conf_level,
    conf_type = conf_type
  )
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

  prediction_data <- ensure_markov_rowid(prediction_data)
  if (!newdata_supplied) {
    # Copies of a profile from `variables` share their patient's weight.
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

  orm_fwb_ctx <- if (mostr_can_fast_bootstrap(model)) {
    mostr_build_bootstrap_context(model, refit_data, id_var)
  } else {
    NULL
  }

  analysis_fn <- function(boot_data, fwb_weights = NULL) {
    fit_weights <- boot_data$fwb_weight

    m_boot <- if (!is.null(orm_fwb_ctx) && !is.null(fwb_weights)) {
      mostr_fast_fwb_refit(orm_fwb_ctx, fwb_weights)
    } else {
      NULL
    }
    if (!is.null(m_boot)) {
      boot_ylevels <- y_levels
      boot_absorb <- settings$absorb
      missing_states <- character(0)
    } else {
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
      boot_ylevels <- boot_result$ylevels
      boot_absorb <- boot_result$absorb
      missing_states <- boot_result$missing_states
    }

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

    boot_settings <- markov_settings_update(
      settings,
      y_levels = state_factor(boot_ylevels),
      absorb = boot_absorb
    )
    start_context <- markov_start_prediction_context(
      model = m_boot,
      newdata_pred = prediction_data,
      settings = boot_settings,
      newdata_supplied = newdata_supplied,
      base_newdata = attr(object, "newdata_orig")
    )
    sops_array <- tryCatch(
      predict_markov_sops(
        model = m_boot,
        newdata = prediction_data,
        times = times,
        settings = boot_settings,
        .start_context = start_context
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

    prediction_weights <- if (newdata_supplied) {
      NULL
    } else {
      fwb_baseline_weights(
        fwb_weights = fwb_weights,
        baseline_data = prediction_data,
        id_var = id_var
      )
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
    packages = bootstrap_worker_packages(model)
  )

  boot_results <- keep_successful_draws(boot_results)

  summarized <- summarize_refit_draws(
    object,
    boot_results,
    group_cols = c("rowid", "time", "state"),
    conf_level = conf_level,
    conf_type = conf_type
  )
  final_result <- summarized$result
  boot_df <- summarized$draws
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

# The ordinary bootstrap resamples patients, so a small `by` group can be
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
    "The ordinary bootstrap left out every patient of ",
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
    "`method = \"fwb\"`, which keeps every patient in every refit, or ",
    "combine small groups."
  )
}

# The ordinary bootstrap can also leave out every patient who was ever
# observed after being in a rare state. That resample's refit has no estimate
# for leaving the state, so it can't predict for a prediction profile that
# starts there; with supplied `newdata`, such a profile is in every resample's
# predictions. The sampled IDs are checked against the refit data before any
# refit, as in `check_bootstrap_by_groups()`. A state counts as present when a
# sampled patient holds it in a previous-state column (`state_cols`: `p_var`,
# and `p2_var` for a second-order fit). The response does not count: a
# patient who only enters the state at the last visit shows nothing about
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
    "The ordinary bootstrap left out every patient who was ever in ",
    bootstrap_count_text(missing_counts, length(boot_ids)),
    " (counting a visit in a state only when the patient's next visit is ",
    "observed), but some prediction profiles start from ",
    if (one) "that state" else "those states",
    " (",
    paste(columns, collapse = "; "),
    "). The refit of such a resample has no estimate for leaving the ",
    "state, so it can't predict for those profiles. Use `method = \"fwb\"`, ",
    "which keeps every patient in every refit, or remove those profiles ",
    "from `newdata`."
  )
}

# A second-order model predicts each later visit from pairs of previous
# states that are outcome states of the fit, so it can't predict from a
# starting state that is not an outcome state (issue #55; this holds for the
# original fit too). An ordinary bootstrap resample can hold patients who
# start in a state (their previous state at the first visit) while no patient
# of the resample moves into it: its refit's outcome states then lack that
# state, and every prediction for those patients would fail. Rather than lose
# exactly those draws, which would bias the intervals, such resamples are
# refused before any refit. A first-order refit predicts these patients and
# gives the state probability 0, so the check applies only with `p2_var`.
check_bootstrap_second_order_outcomes <- function(
  boot_ids,
  refit_data,
  id_var,
  response_col,
  previous_cols,
  p2_var,
  model = NULL
) {
  if (is.null(p2_var)) {
    return(invisible(NULL))
  }
  if (!length(response_col) && !is.null(model)) {
    ocens_formula <- bootstrap_ocens_formula(model)
    if (!is.null(ocens_formula)) {
      response_col <- ".mostr_ocens_exact"
      refit_data[[response_col]] <- bootstrap_ocens_exact_states(
        ocens_formula,
        refit_data
      )
    }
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
    "The ordinary bootstrap drew resamples with patients who start in a ",
    "state that no patient of the resample moves into: ",
    bootstrap_count_text(counts, length(boot_ids)),
    ". The refit of such a resample has ",
    if (one) "that state" else "those states",
    " only as starting states, not as outcomes, and a second-order model ",
    "can't predict from a starting state that is not an outcome. Use ",
    "`method = \"fwb\"`, which keeps every patient in every refit."
  )
}

# The states that prediction starts from, for each previous-state column in
# `state_vars`: the values of supplied prediction `profiles` (NULL when the
# profiles come from each resample's own patients). `variables` never sets a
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
    rows_per_patient <- tabulate(match(
      refit_data[[id_var]],
      unique(refit_data[[id_var]])
    ))

    if (all(rows_per_patient == 1)) {
      mostr_abort(
        "Bootstrap inference requires full longitudinal data (all time ",
        "points), but the refit data stored on the fitted model contain one ",
        "row per patient. Fit the model to the full longitudinal data.\n",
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
