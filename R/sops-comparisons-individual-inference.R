# Draw-based inference for results with one row per prediction profile:
# comparisons from `comparisons()` and times from `state_time()`.

# "comparison" or "time", selecting the reduction in `profile_array_reducer()`.
profile_result_kind <- function(object) {
  if (inherits(object, "markov_state_time")) "time" else "comparison"
}

# The functions that return such a result, for error messages.
profile_result_source <- function(object) {
  if (identical(profile_result_kind(object), "time")) {
    "`state_time()` or `avg_state_time(by = FALSE)`"
  } else {
    "`comparisons()` or `avg_comparisons(by = FALSE)`"
  }
}

# The profile (participant) of each row: `rowidcf` when scenarios repeat the
# profiles, otherwise `rowid`.
profile_index <- function(data) {
  if ("rowidcf" %in% names(data)) data$rowidcf else data$rowid
}

inferences_profile_results <- function(
  object,
  method,
  n_draws,
  vcov,
  workers,
  conf_level,
  conf_type,
  return_draws,
  use_coefstart,
  skip_replay_check = FALSE
) {
  if (identical(method, "bootstrap")) {
    mostr_abort(
      "Standard refit bootstrap is not supported for results with one row ",
      "per profile, from ",
      profile_result_source(object),
      ", because a resample can lack outcome states that the fixed profiles ",
      "need. Use `method = \"fwb\"`, or average over the profiles ",
      "(`by = TRUE` or grouping columns) for ordinary bootstrap inference."
    )
  }
  model <- attr(object, "model")
  if (is.null(model)) {
    mostr_abort("Model not stored in object. Cannot perform inference.")
  }
  from_inferences <- !isTRUE(skip_replay_check)
  # Per-profile MVN with `return_draws = FALSE` deduplicates and chunks
  # profiles within `mostr.posterior_working_bytes`; `mostr.max_sops_draw_cells`
  # guards materialized draw storage (`return_draws = TRUE` or `method = "fwb"`).
  if (!identical(method, "mvn") || isTRUE(return_draws)) {
    validate_comparison_draw_cells(
      n_draws,
      nrow(object),
      from_inferences = from_inferences
    )
  }
  setup <- setup_from_avg_comparison_object(object)
  args <- attr(object, "comparison_args")
  plan <- if (can_use_matrix_fast_path(model)) {
    build_profile_matrix_plan(
      kind = profile_result_kind(object),
      setup = setup,
      args = args,
      resolved_times = setup$times
    )
  } else {
    NULL
  }
  reduce_draw <- if (!is.null(plan)) {
    function(sops_array) {
      as.numeric(reduce_profile_sops_draw_array(
        array(sops_array, dim = c(1L, dim(sops_array))),
        plan
      ))
    }
  } else {
    profile_draw_reducer(object, setup)
  }
  if (!isTRUE(skip_replay_check)) {
    check_comparison_replay(object, setup, reduce_draw, model)
  }

  draws <- if (identical(method, "fwb")) {
    comparison_fwb_draws(
      model = model,
      object = object,
      setup = setup,
      reduce_draw = reduce_draw,
      plan = plan,
      n_boot = n_draws,
      workers = workers,
      use_coefstart = use_coefstart,
      return_draws = return_draws
    )
  } else {
    comparison_simulation_draws(
      model = model,
      object = object,
      setup = setup,
      reduce_draw = reduce_draw,
      plan = plan,
      n_draws = n_draws,
      vcov = vcov,
      workers = workers,
      conf_level = conf_level,
      conf_type = conf_type,
      return_draws = return_draws,
      from_inferences = from_inferences
    )
  }

  summary_stats <- draws$summary %||%
    summarize_sop_draw_matrix(
      draw_values = draws$values,
      conf_level = conf_level,
      conf_type = conf_type,
      point_estimates = object$estimate
    )
  result <- clear_inference_results(object)
  result$conf.low <- summary_stats$conf.low
  result$conf.high <- summary_stats$conf.high
  result$std.error <- summary_stats$std.error
  if (!is.null(draws$mvn_res)) {
    result <- attach_mvn_result_attrs(
      result,
      draws$mvn_res,
      conf_level = conf_level,
      conf_type = conf_type
    )
  }
  for (name in names(draws$metadata)) {
    if (!is.null(draws$metadata[[name]])) {
      attr(result, name) <- draws$metadata[[name]]
    }
  }
  if (isTRUE(return_draws)) {
    keys <- as.data.frame(object)[,
      comparison_key_columns(object),
      drop = FALSE
    ]
    draws_df <- posterior_draw_matrix_to_df(
      draws$values,
      keys,
      draws$draw_ids
    )
    # Each row gets its participant's weight in that draw, in the same
    # draw-by-row order as the estimates.
    if (isTRUE(draws$metadata$draw_weights_attached)) {
      draws_df[[draws$metadata$draw_weight_col]] <- as.vector(t(
        draws$weights[, profile_index(keys), drop = FALSE]
      ))
    }
    attr(result, "draws") <- draws_df
  }
  result
}

# The draw values are held as a draws x result-rows matrix, and returned
# draws expand it further, so the size is checked before any draw is run.
validate_comparison_draw_cells <- function(
  n_draws,
  n_rows,
  from_inferences = TRUE
) {
  check_mvn_draw_cells(
    n_draws_needed = as.double(n_draws),
    n_cells = n_rows,
    max_draw_cells = mostr_option("max_sops_draw_cells"),
    from_inferences = from_inferences
  )
}

comparison_key_columns <- function(object) {
  intersect(
    c(
      "rowid",
      "rowidcf",
      "estimand",
      "time",
      "state_set",
      "term",
      "reference_level",
      "comparison_level",
      "contrast",
      "comparison",
      "time_unit"
    ),
    names(object)
  )
}

# Returns a function that reduces one stacked SOP array
# [scenario x profile, time, state] to the estimates, in the row order of
# `object`.
profile_draw_reducer <- function(object, setup) {
  args <- attr(object, "comparison_args")
  reducer <- profile_array_reducer(profile_result_kind(object), args)
  function(sops_array) {
    profile_rows_from_stacked_sops(sops_array, setup, reducer, args)$estimate
  }
}

# One stacked SOP array [scenario x profile, time, state] reduced to one row
# per profile by `reducer` (`profile_array_reducer()`); `args` holds the
# `time_map`, `baseline_time` and `target_times` of a real-time reduction.
profile_rows_from_stacked_sops <- function(sops_array, setup, reducer, args) {
  if (!reducer$real_time) {
    return(reducer$reduce_array(
      stacked_to_counterfactual_array(
        sops_array,
        n_cf = setup$n_cf,
        n_each = setup$n_each
      ),
      setup = setup
    ))
  }
  # Interpolation needs each row's starting state only; the other profile
  # columns would be copied into every interpolated row.
  slim_setup <- setup
  slim_setup$newdata_pred <- setup$newdata_pred[,
    intersect(setup$settings$p_var, names(setup$newdata_pred)),
    drop = FALSE
  ]
  tidy <- profile_tidy_reducer(
    time_benefit_sops_from_array(sops_array, slim_setup),
    setup = setup,
    reducer = reducer,
    time_map = args$time_map,
    baseline_time = args$baseline_time,
    target_times = args$target_times
  )
  tidy$reduce(as.data.frame(tidy$x), "estimate")
}

# [scenario x profile, time, state], with scenarios in consecutive blocks of
# `n_each` profiles -> [scenario, profile, time, state].
stacked_to_counterfactual_array <- function(sops_array, n_cf, n_each) {
  dims <- dim(sops_array)
  if (dims[1L] != n_cf * n_each) {
    mostr_abort(
      "Stacked SOP rows are not aligned with the comparison scenarios."
    )
  }
  aperm(
    array(sops_array, dim = c(n_each, n_cf, dims[2L], dims[3L])),
    c(2L, 1L, 3L, 4L)
  )
}

# Draws are reduced without their row labels, so first check that reducing
# the fitted model's predictions reproduces the stored estimates.
check_comparison_replay <- function(object, setup, reduce_draw, model) {
  replayed <- reduce_draw(predict_markov_sops(
    model = model,
    newdata = setup$newdata_pred,
    times = setup$times,
    settings = setup$settings
  ))
  stored <- object$estimate
  # Each draw goes through the same reducer, which drops row labels, so check
  # that a replay at the fitted coefficients rebuilds the stored rows in order.
  # The values are identical when both came from the compiled code and differ by
  # about 1e-14 when the estimates came from the R engine; a larger gap means
  # edited estimates or rows the draws would not line up with.
  same_missing <- identical(is.na(replayed), is.na(stored))
  ok <- !is.na(stored)
  if (
    length(replayed) != length(stored) ||
      !same_missing ||
      estimates_differ(replayed[ok], stored[ok])
  ) {
    mostr_abort(
      "Replaying `comparisons()` did not reproduce the stored estimates."
    )
  }
  invisible(NULL)
}

comparison_simulation_draws <- function(
  model,
  object,
  setup,
  reduce_draw,
  plan = NULL,
  n_draws,
  vcov,
  workers,
  conf_level,
  conf_type,
  return_draws = FALSE,
  from_inferences = TRUE
) {
  n_rows <- nrow(object)
  n_each <- as.integer(setup$n_each)
  if (n_each < 1L || n_rows %% n_each != 0L) {
    mostr_abort(
      "Stored profile rows are not aligned with the comparison profiles."
    )
  }

  # Deduplicate baseline profiles on model covariates + starting states
  # (excluding variables overwritten by the counterfactual grid) and route
  # both `return_draws = FALSE` and `return_draws = TRUE` through the single
  # profile-chunked runner (`mostr.posterior_working_bytes`).
  n_blocks <- n_rows %/% n_each
  dp <- dedup_profile_rows(
    model = model,
    data = setup$baseline_data,
    settings = setup$settings,
    exclude_cols = names(setup$variables)
  )
  first_idx <- dp$first_idx
  prof_map <- dp$map
  base_u <- dp$data_u
  n_u <- dp$n_u
  kind <- profile_result_kind(object)
  args <- attr(object, "comparison_args")

  profile_chunks <- build_profile_draw_chunks(
    n_profiles = n_u,
    cells_per_profile = n_blocks,
    n_draws = n_draws
  )
  cell_indices_by_chunk <- lapply(profile_chunks, function(u_idx) {
    rep(u_idx, times = n_blocks) +
      rep((seq_len(n_blocks) - 1L) * n_u, each = length(u_idx))
  })
  rep_orig_rows <- rep(first_idx, times = n_blocks) +
    rep((seq_len(n_blocks) - 1L) * n_each, each = n_u)
  point_estimates_u <- object$estimate[rep_orig_rows]

  n_cf <- as.integer(setup$n_cf)
  chunk_specs <- lapply(profile_chunks, function(u_idx) {
    n_chunk <- length(u_idx)
    chunk_setup <- setup
    chunk_setup$baseline_data <- base_u[u_idx, , drop = FALSE]
    chunk_setup$n_each <- n_chunk
    pred_rows <- rep(first_idx[u_idx], times = n_cf) +
      rep((seq_len(n_cf) - 1L) * n_each, each = n_chunk)
    chunk_pred <- setup$newdata_pred[pred_rows, , drop = FALSE]
    chunk_pred$rowid <- seq_len(nrow(chunk_pred))
    chunk_setup$newdata_pred <- chunk_pred
    chunk_plan <- if (!is.null(plan)) {
      build_profile_matrix_plan(
        kind = kind,
        setup = chunk_setup,
        args = args,
        resolved_times = chunk_setup$times
      )
    } else {
      NULL
    }
    n_rows_chunk <- n_chunk * n_blocks
    chunk_reducer <- if (!is.null(chunk_plan)) {
      function(arr, ids, pos) {
        reduce_profile_sops_draw_array(arr, chunk_plan)
      }
    } else {
      chunk_reduce_draw <- profile_draw_reducer(object, chunk_setup)
      function(arr, ids, pos) {
        n_c <- dim(arr)[1L]
        mat <- matrix(NA_real_, nrow = n_c, ncol = n_rows_chunk)
        for (b in seq_len(n_c)) {
          if (anyNA(arr[b, , , ])) {
            next
          }
          mat[b, ] <- chunk_reduce_draw(slice_draw_3d(arr, b))
        }
        mat
      }
    }
    stop_absorbing_start(chunk_pred, setup$settings, source = "rows")
    newdata_prep <- prepare_prediction_rows(model, chunk_pred, setup$settings)
    list(
      newdata_prep = newdata_prep,
      chunk_reducer = chunk_reducer,
      n_rows = n_rows_chunk
    )
  })

  eval_chunk_batch <- function(chunk_idx, beta_batch) {
    spec <- chunk_specs[[chunk_idx]]
    draw_res <- predict_markov_sops_draws(
      model = model,
      newdata = spec$newdata_prep,
      times = setup$times,
      settings = setup$settings,
      beta_draws = beta_batch,
      workers = workers,
      rows_prepared = TRUE,
      chunk_reducer = spec$chunk_reducer,
      drop_crossed = TRUE
    )
    unpack_mvn_draw_chunks(draw_res, nrow(beta_batch), spec$n_rows)
  }

  mvn_res <- run_mvn_chunked_profile_draws(
    model = model,
    n_draws = n_draws,
    vcov = vcov,
    conf_level = conf_level,
    conf_type = conf_type,
    profile_chunks = profile_chunks,
    cell_indices_by_chunk = cell_indices_by_chunk,
    point_estimates = point_estimates_u,
    eval_chunk_batch_fn = eval_chunk_batch,
    workers = workers,
    keep_draws = isTRUE(return_draws),
    max_draw_cells = if (isTRUE(return_draws)) {
      mostr_option("max_sops_draw_cells")
    } else {
      NULL
    },
    from_inferences = from_inferences
  )
  full_idx <- rep(prof_map, times = n_blocks) +
    rep((seq_len(n_blocks) - 1L) * n_u, each = n_each)
  summary_full <- mvn_res$summary[full_idx, , drop = FALSE]
  rownames(summary_full) <- NULL
  values_full <- if (isTRUE(return_draws)) {
    mvn_res$draw_values[, full_idx, drop = FALSE]
  } else {
    NULL
  }

  list(
    values = values_full,
    draw_ids = mvn_res$draw_ids,
    summary = summary_full,
    mvn_res = mvn_res,
    metadata = list()
  )
}

comparison_fwb_draws <- function(
  model,
  object,
  setup,
  reduce_draw,
  plan = NULL,
  n_boot,
  workers,
  use_coefstart,
  return_draws
) {
  refit_data <- stored_refit_bootstrap_data(object, model)
  validate_refit_bootstrap_data(
    refit_data,
    setup$settings$id_var,
    setup$settings$time_var
  )
  factor_cols <- bootstrap_state_columns(
    model,
    refit_data,
    setup$settings$p_var,
    setup$settings$p2_var
  )

  # The participant weights enter the comparisons only through the refits, but,
  # as for `sops()`, the stored participants' weights are returned with the draws
  # as `fwb_weight` so the comparisons can be averaged afterwards. Supplied
  # profiles cannot be matched to the bootstrap participants.
  weight_col <- if (setup$newdata_supplied) NULL else "fwb_weight"
  if (is.null(weight_col)) {
    if (isTRUE(return_draws)) {
      warn_fixed_profile_draw_weights("FWB")
    }
  } else {
    validate_prediction_weight_ids(setup$baseline_data, setup$settings$id_var)
    validate_draw_weight_column_available(setup$newdata_pred, weight_col)
  }

  use_fast <- can_use_matrix_fast_path(model)
  refitter <- if (use_fast) {
    prepare_fwb_refitter(
      model = model,
      refit_data = refit_data,
      use_coefstart = use_coefstart
    )
  } else {
    NULL
  }

  split_plan <- NULL
  dedup_map <- NULL
  if (use_fast && is.null(setup$settings$p2_var)) {
    dedup <- deduplicate_sop_profiles(
      model = model,
      data = setup$newdata_pred,
      settings = setup$settings
    )
    newdata_u <- if (!is.null(dedup) && dedup$n_unique < nrow(setup$newdata_pred)) {
      dedup_map <- dedup$map
      setup$newdata_pred[dedup$first_idx, , drop = FALSE]
    } else {
      setup$newdata_pred
    }
    split_plan <- build_sop_split_plan(
      model = model,
      newdata_u = newdata_u,
      times = setup$times,
      settings = setup$settings,
      require_budget = TRUE
    )
    if (is.null(split_plan)) {
      dedup_map <- NULL
    }
  }

  analysis_fn <- function(boot_data, fwb_weights = NULL) {
    if (!is.null(refitter)) {
      m_boot <- fwb_refit_one_draw(
        refitter = refitter,
        fwb_weights = fwb_weights,
        model = model,
        boot_data = boot_data,
        use_coefstart = use_coefstart
      )
      if (is.null(m_boot)) {
        return(NULL)
      }
      boot_ylevels <- NULL
      boot_absorb <- NULL
      missing_states <- character()
    } else {
      boot_result <- bootstrap_analysis_wrapper(
        boot_data = boot_data,
        model = model,
        factor_cols = factor_cols,
        original_data = refit_data,
        y_levels = setup$settings$y_levels,
        absorb = setup$settings$absorb,
        use_coefstart = use_coefstart,
        fit_weights = boot_data$fwb_weight
      )
      if (is.null(boot_result$model)) {
        return(NULL)
      }
      if (length(boot_result$missing_states) > 0L) {
        warning(
          "Fractional weighted bootstrap unexpectedly dropped outcome-state ",
          "support; skipping this draw.",
          call. = FALSE
        )
        return(NULL)
      }
      m_boot <- boot_result$model
      boot_ylevels <- boot_result$ylevels
      boot_absorb <- boot_result$absorb
      missing_states <- boot_result$missing_states
    }

    arr4 <- predict_refit_sops_array4(
      m_boot = m_boot,
      newdata = setup$newdata_pred,
      times = setup$times,
      settings = setup$settings,
      orig_model = model,
      split_plan = split_plan,
      dedup_map = dedup_map,
      boot_ylevels = boot_ylevels,
      boot_absorb = boot_absorb,
      missing_states = missing_states
    )
    if (is.null(arr4)) {
      return(NULL)
    }
    est <- if (!is.null(plan)) {
      as.numeric(reduce_profile_sops_draw_array(arr4, plan))
    } else {
      reduce_draw(slice_draw_3d(arr4, 1L))
    }
    list(
      estimate = est,
      weight = if (!is.null(weight_col)) {
        fwb_baseline_weights(
          fwb_weights,
          setup$baseline_data,
          setup$settings$id_var
        )
      }
    )
  }

  fwb_samples <- generate_fwb_bootstrap_weights(
    data = refit_data,
    id_var = setup$settings$id_var,
    n_boot = n_boot
  )
  worker_pkgs <- bootstrap_worker_packages(model)
  results <- if (!is.null(refitter)) {
    apply_fwb_direct(
      fwb_samples = fwb_samples,
      analysis_fn = analysis_fn,
      workers = workers,
      packages = worker_pkgs
    )
  } else {
    apply_to_fwb_bootstrap(
      fwb_samples = fwb_samples,
      analysis_fn = analysis_fn,
      data = refit_data,
      id_var = setup$settings$id_var,
      workers = workers,
      packages = worker_pkgs
    )
  }
  results <- keep_successful_draws(results)
  list(
    values = do.call(rbind, lapply(results, `[[`, "estimate")),
    draw_ids = seq_along(results),
    weights = if (!is.null(weight_col)) {
      do.call(rbind, lapply(results, `[[`, "weight"))
    },
    metadata = list(
      n_successful = length(results),
      draw_weights_attached = !is.null(weight_col) && isTRUE(return_draws),
      draw_weight_col = weight_col,
      draw_weight_omission_reason = if (is.null(weight_col)) {
        "user_supplied_newdata"
      },
      fwb_weight_type = "exponential",
      fwb_weight_scale = "cluster_mean_1"
    )
  )
}
