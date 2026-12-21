# Average comparison inference helpers.

# `method` is the `method` of `inferences()`: "mvn", "bootstrap" or "fwb".
inferences_avg_comparisons <- function(
  object,
  method,
  n_draws,
  vcov,
  cluster,
  workers,
  conf_level,
  conf_type,
  return_draws,
  use_coefstart
) {
  args <- attr(object, "comparison_args")
  estimand <- args$estimand

  if (estimand %in% c("sop", "time_in_state")) {
    return(inferences_avg_comparisons_linear(
      object = object,
      method = method,
      n_draws = n_draws,
      vcov = vcov,
      cluster = cluster,
      workers = workers,
      conf_level = conf_level,
      conf_type = conf_type,
      return_draws = return_draws,
      use_coefstart = use_coefstart
    ))
  }

  if (method == "mvn") {
    return(inferences_avg_comparisons_time_benefit_simulation(
      object = object,
      n_draws = n_draws,
      vcov = vcov,
      workers = workers,
      conf_level = conf_level,
      conf_type = conf_type,
      return_draws = return_draws
    ))
  }

  inferences_avg_comparisons_time_benefit_bootstrap(
    object = object,
    method = method,
    n_boot = n_draws,
    workers = workers,
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = return_draws,
    use_coefstart = use_coefstart
  )
}

inferences_avg_comparisons_linear <- function(
  object,
  method,
  n_draws,
  vcov,
  cluster,
  workers,
  conf_level,
  conf_type,
  return_draws,
  use_coefstart
) {
  args <- attr(object, "comparison_args")
  avg_args <- attr(object, "avg_args")
  model <- attr(object, "model")

  if (identical(method, "mvn")) {
    if (is.null(args) || is.null(avg_args)) {
      mostr_abort("Stored comparison arguments are required for inference.")
    }
    newdata_pred <- attr(object, "newdata_pred")
    newdata_orig <- attr(object, "newdata_orig")
    newdata_supplied <- isTRUE(attr(object, "newdata_supplied"))
    settings <- markov_result_settings(object)
    avg_replay <- NULL
    if (is.null(newdata_pred) || is.null(newdata_orig)) {
      avg_replay <- replay_result_avg_sops(object, args, conf_level)
      newdata_pred <- attr(avg_replay, "newdata_pred")
      newdata_orig <- attr(avg_replay, "newdata_orig")
      newdata_supplied <- isTRUE(attr(avg_replay, "newdata_supplied"))
      avg_args <- attr(avg_replay, "avg_args")
      settings <- markov_result_settings(avg_replay)
    }

    grid <- create_counterfactual_grid(avg_args$variables)
    baseline_data <- if (newdata_supplied) {
      newdata_orig
    } else {
      resolve_markov_prediction_data(
        newdata_orig,
        id_var = markov_require_id_var(model, settings$id_var),
        time_var = settings$time_var
      )
    }
    use_real_time <- identical(args$estimand, "time_in_state") &&
      !is.null(args$time_map)
    state_sets <- normalize_comparison_state_sets(
      args$state_sets,
      summary_state_labels_from_inputs(
        settings,
        avg_args$variables,
        baseline_data,
        if (use_real_time) args$time_map else NULL,
        args$baseline_time
      )
    )

    can_fast <- can_use_matrix_fast_path(model)
    rt <- if (can_fast) {
      if (identical(args$estimand, "time_in_state")) {
        compile_real_time_integration_weights(
          times = avg_args$times,
          time_map = args$time_map,
          baseline_time = args$baseline_time,
          target_times = args$target_times
        )
      } else {
        list(real_time = FALSE)
      }
    } else {
      NULL
    }
    use_fast_reduce <- can_fast && !is.null(rt)

    key_cols <- setdiff(names(object), inference_columns())
    object_cells <- as.data.frame(object)[, key_cols, drop = FALSE]
    object_keys <- sop_draw_cell_key(object_cells, key_cols)

    idx_cache <- NULL
    cells_cache <- NULL
    interp_plan <- NULL
    interp_ready <- FALSE

    eval_batch <- make_avg_sops_mvn_batch_evaluator(
      model = model,
      newdata_pred = newdata_pred,
      grid = grid,
      variables = avg_args$variables,
      by = avg_args$by,
      times = avg_args$times,
      settings = settings,
      workers = workers,
      reduce_batch_fn = function(avg_res) {
        if (use_fast_reduce) {
          red <- reduce_avg_sops_draw_matrix(
            draw_values = avg_res$draw_values,
            group_setup = avg_res$group_setup,
            times = avg_res$times,
            y_levels = avg_res$y_levels,
            baseline_data = baseline_data,
            variables = avg_args$variables,
            by = avg_args$by,
            settings = settings,
            mode = "comparison",
            estimand = args$estimand,
            state_sets = state_sets,
            comparison = args$comparison,
            time_map = if (use_real_time) args$time_map else NULL,
            baseline_time = args$baseline_time,
            target_times = args$target_times,
            time_unit = args$time_unit
          )
          if (!is.null(red)) {
            if (is.null(idx_cache)) {
              keys <- names(red$cells)
              idx <- match(
                sop_draw_cell_key(object, keys),
                sop_draw_cell_key(red$cells, keys)
              )
              if (!anyNA(idx)) {
                idx_cache <<- idx
                cells_cache <<- red$cells[idx, , drop = FALSE]
              }
            }
            if (!is.null(idx_cache)) {
              return(
                if (identical(idx_cache, seq_len(ncol(red$draw_values)))) {
                  red$draw_values
                } else {
                  red$draw_values[, idx_cache, drop = FALSE]
                }
              )
            }
          }
          use_fast_reduce <<- FALSE
        }

        # Tidy fallback reducer: runs inside `run_mvn_rqmc_draws()` directly
        # on the reduced contrasts.
        n_batch <- nrow(avg_res$draw_values)
        ok_idx <- which(!avg_res$crossed_draws & !avg_res$failed_draws)
        if (length(ok_idx) == 0L) {
          return(matrix(NA_real_, nrow = n_batch, ncol = nrow(object)))
        }
        draws_df <- tidy_avg_sops_batch_draws(avg_res, ok_idx)
        if (use_real_time) {
          if (!interp_ready) {
            if (is.null(avg_replay)) {
              avg_replay <<- replay_result_avg_sops(object, args, conf_level)
            }
            interp_plan <<- prepare_sop_draw_interpolation(
              avg_replay,
              time_map = args$time_map,
              target_times = args$target_times,
              baseline_time = args$baseline_time
            )
            interp_ready <<- TRUE
          }
          draws_df <- interpolate_sop_draws(
            draws = draws_df,
            time_map = interp_plan$time_map,
            target_times = interp_plan$target_times,
            anchor = interp_plan$anchor,
            normalize = TRUE,
            extra_states = interp_plan$extra_states,
            anchor_states = interp_plan$anchor_states
          )
        }
        reduced <- reduce_avg_sop_metric_df(
          data = draws_df,
          estimand = args$estimand,
          state_sets = state_sets,
          variables = avg_args$variables,
          by = avg_args$by,
          comparison = args$comparison,
          value_col = "estimate",
          real_time = use_real_time,
          time_unit = args$time_unit
        )
        reduced <- restore_observed_by_names(reduced, avg_args$variables)
        pack_tidy_draw_matrix(
          reduced = reduced,
          object_keys = object_keys,
          key_cols = key_cols,
          ok_idx = ok_idx,
          n_batch = n_batch
        )
      }
    )

    mvn_res <- run_mvn_rqmc_draws(
      model = model,
      n_draws = n_draws,
      vcov = vcov,
      conf_level = conf_level,
      conf_type = conf_type,
      point_estimates = object$estimate,
      eval_batch_fn = eval_batch,
      n_cells = nrow(object),
      workers = workers,
      keep_draws = isTRUE(return_draws)
    )
    res <- finalize_avg_comparison_matrix_inference(
      object = object,
      draw_mat = mvn_res$draw_values,
      cells = cells_cache %||% object_cells,
      draw_ids = mvn_res$draw_ids,
      conf_level = conf_level,
      conf_type = conf_type,
      return_draws = return_draws,
      summary_stats = mvn_res$summary,
      metadata = list(engine = "mvn")
    )
    return(attach_mvn_result_attrs(
      res,
      mvn_res,
      conf_level = conf_level,
      conf_type = conf_type
    ))
  }

  avg <- replay_result_avg_sops(object, args, conf_level)
  avg <- inferences_internal(
    avg,
    method = method,
    n_draws = n_draws,
    vcov = vcov,
    cluster = cluster,
    workers = workers,
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = TRUE,
    use_coefstart = use_coefstart
  )

  state_sets <- normalize_comparison_state_sets(
    args$state_sets,
    summary_state_labels(
      avg,
      if (identical(args$estimand, "time_in_state")) args$time_map,
      args$baseline_time
    )
  )
  result <- avg_comparison_from_avg_sops(
    avg,
    estimand = args$estimand,
    state_sets = state_sets,
    comparison = args$comparison,
    time_map = args$time_map,
    baseline_time = args$baseline_time,
    target_times = args$target_times,
    time_unit = args$time_unit,
    return_draws = return_draws
  )
  result <- restore_avg_comparison_inference_attrs(result, object, avg)
  if (!isTRUE(return_draws)) {
    attr(result, "draws") <- NULL
  }
  result
}

restore_avg_comparison_inference_attrs <- function(result, object, inferred) {
  result <- restore_sops_attrs(result, object)
  for (a in c(
    "n_draws",
    "n_successful",
    "n_crossed_draws",
    "conf_level",
    "conf_type",
    "method",
    "engine",
    "fwb_weight_type",
    "fwb_weight_scale",
    "draw_weights_attached",
    "draw_weight_col",
    "draw_weight_omission_reason"
  )) {
    if (!is.null(attr(inferred, a))) {
      attr(result, a) <- attr(inferred, a)
    }
  }
  class(result) <- class(object)
  result
}

inferences_avg_comparisons_time_benefit_simulation <- function(
  object,
  n_draws,
  vcov,
  workers,
  conf_level,
  conf_type,
  return_draws
) {
  setup <- setup_from_avg_comparison_object(object)
  args <- attr(object, "comparison_args")
  model <- attr(object, "model")

  # Vectorized chunked matrix path: deduplicates baseline profiles, reduces
  # each draw chunk directly to `[B x (n_by * n_levels)]`, and summarizes via
  # `summarize_draw_matrix_native()`.
  if (can_use_matrix_fast_path(model)) {
    tb_plan <- build_time_benefit_plan(
      model = model,
      setup = setup,
      comparison = args$comparison,
      time_map = args$time_map,
      baseline_time = args$baseline_time,
      target_times = args$target_times,
      time_unit = args$time_unit,
      include_re = FALSE,
      deduplicate_baseline = TRUE
    )
    if (!is.null(tb_plan)) {
      keys <- names(tb_plan$cells)
      idx <- match(
        sop_draw_cell_key(object, keys),
        sop_draw_cell_key(tb_plan$cells, keys)
      )
      if (!anyNA(idx)) {
        n_cells_tb <- length(idx)
        eval_batch <- function(beta_batch) {
          draw_res <- predict_markov_sops_draws(
            model = model,
            newdata = tb_plan$newdata_u_pred,
            times = tb_plan$times,
            settings = setup$settings,
            beta_draws = beta_batch,
            workers = workers,
            drop_crossed = TRUE,
            chunk_reducer = function(arr, ids, pos) {
              mat <- reduce_time_benefit_chunk_matrix(arr, tb_plan)
              if (identical(idx, seq_len(ncol(mat)))) {
                mat
              } else {
                mat[, idx, drop = FALSE]
              }
            }
          )
          unpack_mvn_draw_chunks(draw_res, nrow(beta_batch), n_cells_tb)
        }
        mvn_res <- run_mvn_rqmc_draws(
          model = model,
          n_draws = n_draws,
          vcov = vcov,
          conf_level = conf_level,
          conf_type = conf_type,
          point_estimates = object$estimate,
          eval_batch_fn = eval_batch,
          n_cells = n_cells_tb,
          workers = workers,
          keep_draws = isTRUE(return_draws)
        )
        res <- finalize_avg_comparison_matrix_inference(
          object = object,
          draw_mat = mvn_res$draw_values,
          cells = tb_plan$cells[idx, , drop = FALSE],
          draw_ids = mvn_res$draw_ids,
          conf_level = conf_level,
          conf_type = conf_type,
          return_draws = return_draws,
          summary_stats = mvn_res$summary,
          metadata = list(engine = "mvn")
        )
        return(attach_mvn_result_attrs(
          res,
          mvn_res,
          conf_level = conf_level,
          conf_type = conf_type
        ))
      }
    }
  }

  key_cols <- setdiff(names(object), inference_columns())
  object_cells <- as.data.frame(object)[, key_cols, drop = FALSE]
  object_keys <- sop_draw_cell_key(object_cells, key_cols)
  n_rows_tb <- nrow(object)

  chunk_reducer <- function(arr, ids, pos) {
    n_c <- dim(arr)[1L]
    mat <- matrix(NA_real_, nrow = n_c, ncol = n_rows_tb)
    for (b in seq_len(n_c)) {
      if (anyNA(arr[b, , , ])) {
        next
      }
      draw_b <- reduce_time_benefit_array_for_setup(
        sops_array = slice_draw_3d(arr, b),
        setup = setup,
        comparison = args$comparison,
        weights = NULL,
        time_unit = args$time_unit,
        time_map = args$time_map,
        baseline_time = args$baseline_time,
        target_times = args$target_times
      )
      idx_b <- match(object_keys, sop_draw_cell_key(draw_b, key_cols))
      if (anyNA(idx_b)) {
        mostr_abort(
          "A simulation draw did not return every requested comparison cell."
        )
      }
      mat[b, ] <- draw_b$estimate[idx_b]
    }
    mat
  }

  eval_batch <- function(beta_batch) {
    draw_res <- predict_markov_sops_draws(
      model = model,
      newdata = setup$newdata_pred,
      times = setup$times,
      settings = setup$settings,
      beta_draws = beta_batch,
      workers = workers,
      chunk_reducer = chunk_reducer,
      drop_crossed = TRUE
    )
    unpack_mvn_draw_chunks(draw_res, nrow(beta_batch), n_rows_tb)
  }

  mvn_res <- run_mvn_rqmc_draws(
    model = model,
    n_draws = n_draws,
    vcov = vcov,
    conf_level = conf_level,
    conf_type = conf_type,
    point_estimates = object$estimate,
    eval_batch_fn = eval_batch,
    n_cells = n_rows_tb,
    workers = workers,
    keep_draws = isTRUE(return_draws)
  )

  res <- finalize_avg_comparison_matrix_inference(
    object = object,
    draw_mat = mvn_res$draw_values,
    cells = object_cells,
    draw_ids = mvn_res$draw_ids,
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = return_draws,
    summary_stats = mvn_res$summary,
    metadata = list(engine = "mvn")
  )
  attach_mvn_result_attrs(
    res,
    mvn_res,
    conf_level = conf_level,
    conf_type = conf_type
  )
}

# Run one FWB refit via `run_fwb_refit()` with `datadist = NULL` and
# `use_coefstart` retry semantics matching `bootstrap_analysis_wrapper()`.
fwb_refit_one_draw <- function(
  refitter,
  fwb_weights,
  model,
  boot_data = NULL,
  use_coefstart = FALSE
) {
  old_options <- options(datadist = NULL)
  on.exit(options(old_options), add = TRUE)

  uses_coefstart <- !is.null(refitter) &&
    identical(refitter$engine, "vglm") &&
    (isTRUE(use_coefstart) || !is.null(refitter$stored_coefstart))

  tryCatch(
    if (uses_coefstart) {
      tryCatch(
        run_fwb_refit(
          refitter = refitter,
          fwb_weights = fwb_weights,
          model = model,
          boot_data = boot_data
        ),
        error = function(e) {
          run_fwb_refit(
            refitter = refitter,
            fwb_weights = fwb_weights,
            model = model,
            boot_data = boot_data,
            drop_coefstart = TRUE
          )
        }
      )
    } else {
      run_fwb_refit(
        refitter = refitter,
        fwb_weights = fwb_weights,
        model = model,
        boot_data = boot_data
      )
    },
    error = function(e) {
      warning("Bootstrap model fitting failed: ", conditionMessage(e))
      NULL
    }
  )
}

# Apply `analysis_fn(NULL, fwb_weights)` across FWB weight draws without
# materializing per-draw `boot_data` data frames (used when a direct
# `mostr_fwb_refitter` is active).
apply_fwb_direct <- function(
  fwb_samples,
  analysis_fn,
  workers = NULL,
  packages = c("rms", "VGAM", "Hmisc", "stats")
) {
  use_parallel <- !is.null(workers) && workers > 1
  record_crossings <- run_draw_recording_crossings
  record_failure <- run_draw_recording_failure

  wrapper_fn <- function(fwb_weights) {
    if (use_parallel) {
      # Prevent parallel R workers from oversubscribing OpenMP threads.
      old_threads <- options(mostr.threads = 1L)
      on.exit(options(old_threads), add = TRUE)
    }
    record_failure(function() {
      record_crossings(analysis_fn, NULL, fwb_weights)
    })
  }

  if (use_parallel) {
    closure_model <- bootstrap_closure_model(analysis_fn)
    worker_packages <- unique(c(
      packages,
      bootstrap_formula_packages(closure_model)
    ))
    if (!is.null(closure_model)) {
      env <- environment(analysis_fn)
      if (!bindingIsLocked("model", env)) {
        stripped_model <- strip_bootstrap_worker_model(closure_model)
        assign("model", stripped_model, envir = env)
        on.exit(assign("model", closure_model, envir = env), add = TRUE)
      }
    }
    old_plan <- future::plan(future.callr::callr, workers = workers)
    on.exit(future::plan(old_plan), add = TRUE)
    results <- furrr::future_map(
      fwb_samples,
      wrapper_fn,
      .options = furrr::furrr_options(
        packages = worker_packages,
        globals = c(
          "use_parallel",
          "analysis_fn",
          "record_crossings",
          "record_failure"
        )
      )
    )
  } else {
    results <- lapply(fwb_samples, wrapper_fn)
  }
  stop_crossed_threshold_draws(results, "bootstrap samples", "sample")
  collect_failed_draws(results)
}

# Check whether a refitted model `m_boot` shares the exact same prediction
# design basis (knots, levels, contrasts, constraints, thresholds) as `model`,
# so a pre-compiled `split_plan` can be reused safely. Ordinary bootstrap
# resamples can shift data-dependent spline knots (e.g. `rcs(age, 3)`); when
# that happens this returns `FALSE` and the caller falls back to
# `predict_markov_sops(m_boot, ...)`.
refit_split_plan_compatible <- function(orig_model, m_boot, split_plan) {
  if (is.null(orig_model) || is.null(m_boot) || is.null(split_plan)) {
    return(FALSE)
  }
  fit0 <- sops_model_fit(orig_model)
  fit1 <- sops_model_fit(m_boot)
  if (identical(split_plan$engine, "orm")) {
    if (
      !inherits(fit1, "orm") ||
        !identical(as.integer(fit1$non.slopes), split_plan$M) ||
        !identical(fit0$Design$colnames, fit1$Design$colnames) ||
        !identical(fit0$Design$parms, fit1$Design$parms) ||
        !identical(fit0$Design$values, fit1$Design$values)
    ) {
      return(FALSE)
    }
    if (orm_has_yde(fit0)) {
      if (
        !orm_has_yde(fit1) ||
          !identical(fit0$zDesign$colnames, fit1$zDesign$colnames) ||
          !identical(fit0$zDesign$parms, fit1$zDesign$parms) ||
          !identical(fit0$ytransmat, fit1$ytransmat)
      ) {
        return(FALSE)
      }
    }
    return(TRUE)
  }
  if (identical(split_plan$engine, "vglm")) {
    if (
      !isS4(fit1) ||
        !inherits(fit1, "vglm") ||
        !identical(as.integer(fit1@misc$M), split_plan$M) ||
        !identical(names(fit0@constraints), names(fit1@constraints)) ||
        !identical(fit0@smart.prediction, fit1@smart.prediction) ||
        !identical(fit0@xlevels, fit1@xlevels) ||
        !identical(fit0@contrasts, fit1@contrasts)
    ) {
      return(FALSE)
    }
    pv0 <- tryCatch(attr(fit0@terms$terms, "predvars"), error = function(e) NULL)
    pv1 <- tryCatch(attr(fit1@terms$terms, "predvars"), error = function(e) NULL)
    return(identical(pv0, pv1))
  }
  FALSE
}

# Predict a `[1, n_pred, T, K]` SOP array for a refitted model, reusing a
# pre-compiled `split_plan` (and optional `dedup_map`) whenever eligible.
predict_refit_sops_array4 <- function(
  m_boot,
  newdata,
  times,
  settings,
  orig_model = NULL,
  split_plan = NULL,
  dedup_map = NULL,
  boot_ylevels = NULL,
  boot_absorb = NULL,
  missing_states = character()
) {
  if (
    !is.null(split_plan) &&
      length(missing_states) == 0L &&
      refit_split_plan_compatible(orig_model, m_boot, split_plan)
  ) {
    Gamma_boot <- tryCatch(
      model_gamma_matrix(sops_model_fit(m_boot)),
      error = function(e) NULL
    )
    if (!is.null(Gamma_boot)) {
      res <- tryCatch(
        run_sop_split_plan(
          split_plan = split_plan,
          model = m_boot,
          Gamma = Gamma_boot,
          n_threads = 1L
        ),
        error = function(e) NULL
      )
      if (!is.null(res) && !any(res$has_na) && !any(res$crossed_draws)) {
        arr4 <- res$values
        if (!is.null(dedup_map)) {
          arr4 <- arr4[, dedup_map, , , drop = FALSE]
        }
        return(arr4)
      }
    }
  }

  pred_settings <- if (!is.null(boot_ylevels)) {
    markov_settings_update(
      settings,
      y_levels = state_factor(boot_ylevels),
      absorb = boot_absorb
    )
  } else {
    settings
  }
  sops_array <- tryCatch(
    predict_markov_sops(
      model = m_boot,
      newdata = newdata,
      times = times,
      settings = pred_settings
    ),
    error = function(e) {
      rethrow_crossed_thresholds(e)
      warning("soprob_markov failed: ", conditionMessage(e), call. = FALSE)
      NULL
    }
  )
  if (is.null(sops_array)) {
    return(NULL)
  }
  if (!is.null(boot_ylevels)) {
    sops_array <- complete_comparison_sops_array_states(
      sops_array = sops_array,
      boot_ylevels = boot_ylevels,
      y_levels = settings$y_levels
    )
  }
  array(sops_array, dim = c(1L, dim(sops_array)))
}

# `method` is "bootstrap", which resamples participants, or "fwb", which reweights
# them.
inferences_avg_comparisons_time_benefit_bootstrap <- function(
  object,
  method,
  n_boot,
  workers,
  conf_level,
  conf_type,
  return_draws,
  use_coefstart
) {
  method <- match.arg(method, choices = c("bootstrap", "fwb"))
  setup <- setup_from_avg_comparison_object(object)
  args <- attr(object, "comparison_args")
  model <- attr(object, "model")
  refit_data <- stored_refit_bootstrap_data(object, model)
  newdata_supplied <- isTRUE(attr(object, "newdata_supplied"))

  validate_refit_bootstrap_data(
    refit_data,
    setup$settings$id_var,
    setup$settings$time_var
  )
  # Without `newdata`, each draw starts every participant at this visit, as the
  # point estimate does.
  first_followup_time <-
    markov_model_starting_profile_metadata(model)$first_followup_time
  if (newdata_supplied && method == "fwb") {
    warn_fixed_profile_bootstrap_weights("FWB")
  }

  factor_cols <- bootstrap_state_columns(
    model,
    refit_data,
    setup$settings$p_var,
    setup$settings$p2_var
  )
  use_fast <- can_use_matrix_fast_path(model)

  # Direct FWB fast path: pre-compile direct refitter, deduplicated time_benefit
  # plan, and first-order split SOP plan once across all draws.
  if (method == "fwb" && use_fast) {
    baseline_fwb <- if (newdata_supplied) {
      setup$baseline_data
    } else {
      assign_markov_rowid(markov_bootstrap_starting_rows(
        refit_data,
        id_var = setup$settings$id_var,
        time_var = setup$settings$time_var,
        first_followup_time = first_followup_time
      ))
    }
    fwb_setup <- setup
    fwb_setup$baseline_data <- baseline_fwb
    fwb_setup$newdata_pred <- if (newdata_supplied) {
      setup$newdata_pred
    } else {
      create_counterfactual_data(baseline_fwb, setup$grid, setup$variables)
    }
    fwb_setup$n_each <- nrow(baseline_fwb)

    tb_plan <- build_time_benefit_plan(
      model = model,
      setup = fwb_setup,
      comparison = args$comparison,
      time_map = args$time_map,
      baseline_time = args$baseline_time,
      target_times = args$target_times,
      time_unit = args$time_unit,
      include_re = FALSE,
      deduplicate_baseline = TRUE
    )
    if (!is.null(tb_plan)) {
      keys <- names(tb_plan$cells)
      idx <- match(
        sop_draw_cell_key(object, keys),
        sop_draw_cell_key(tb_plan$cells, keys)
      )
      if (!anyNA(idx)) {
        refitter <- prepare_fwb_refitter(
          model = model,
          refit_data = refit_data,
          use_coefstart = use_coefstart
        )
        split_plan <- if (is.null(setup$settings$p2_var)) {
          build_sop_split_plan(
            model = model,
            newdata_u = tb_plan$newdata_u_pred,
            times = tb_plan$times,
            settings = setup$settings,
            require_budget = TRUE
          )
        } else {
          NULL
        }

        analysis_fn_fwb <- function(boot_data, fwb_weights = NULL) {
          if (!is.null(refitter)) {
            m_boot <- fwb_refit_one_draw(
              refitter = refitter,
              fwb_weights = fwb_weights,
              model = model,
              boot_data = boot_data,
              use_coefstart = use_coefstart
            )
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
            m_boot <- boot_result$model
            boot_ylevels <- boot_result$ylevels
            boot_absorb <- boot_result$absorb
            missing_states <- boot_result$missing_states
          }
          if (is.null(m_boot)) {
            return(NULL)
          }
          arr4 <- predict_refit_sops_array4(
            m_boot = m_boot,
            newdata = tb_plan$newdata_u_pred,
            times = tb_plan$times,
            settings = setup$settings,
            orig_model = model,
            split_plan = split_plan,
            boot_ylevels = boot_ylevels,
            boot_absorb = boot_absorb,
            missing_states = missing_states
          )
          if (is.null(arr4)) {
            return(NULL)
          }
          baseline_weights <- if (newdata_supplied) {
            NULL
          } else {
            fwb_baseline_weights(
              fwb_weights = fwb_weights,
              baseline_data = baseline_fwb,
              id_var = setup$settings$id_var
            )
          }
          as.numeric(reduce_time_benefit_chunk_matrix(
            arr4,
            tb_plan,
            weights = baseline_weights
          ))
        }

        fwb_samples <- generate_fwb_bootstrap_weights(
          data = refit_data,
          id_var = setup$settings$id_var,
          n_boot = n_boot
        )
        worker_pkgs <- bootstrap_worker_packages(model)
        boot_results <- if (!is.null(refitter)) {
          apply_fwb_direct(
            fwb_samples = fwb_samples,
            analysis_fn = analysis_fn_fwb,
            workers = workers,
            packages = worker_pkgs
          )
        } else {
          apply_to_fwb_bootstrap(
            fwb_samples = fwb_samples,
            analysis_fn = analysis_fn_fwb,
            data = refit_data,
            id_var = setup$settings$id_var,
            workers = workers,
            packages = worker_pkgs
          )
        }
        boot_results <- keep_successful_draws(boot_results)
        draw_mat <- do.call(rbind, boot_results)
        if (!identical(idx, seq_len(ncol(draw_mat)))) {
          draw_mat <- draw_mat[, idx, drop = FALSE]
        }
        return(finalize_avg_comparison_matrix_inference(
          object = object,
          draw_mat = draw_mat,
          cells = tb_plan$cells[idx, , drop = FALSE],
          draw_ids = seq_len(nrow(draw_mat)),
          conf_level = conf_level,
          conf_type = conf_type,
          return_draws = return_draws,
          metadata = list(
            n_boot = n_boot,
            n_successful = nrow(draw_mat),
            conf_level = conf_level,
            engine = "fwb",
            fwb_weight_type = "exponential",
            fwb_weight_scale = "cluster_mean_1"
          )
        ))
      }
    }
  }

  # Precompute fixed-profile time_benefit plan & split plan for ordinary
  # bootstrap when `newdata_supplied = TRUE`.
  fixed_tb_plan <- if (use_fast && newdata_supplied) {
    build_time_benefit_plan(
      model = model,
      setup = setup,
      comparison = args$comparison,
      time_map = args$time_map,
      baseline_time = args$baseline_time,
      target_times = args$target_times,
      time_unit = args$time_unit,
      include_re = FALSE,
      deduplicate_baseline = TRUE
    )
  } else {
    NULL
  }
  fixed_split_plan <- if (
    !is.null(fixed_tb_plan) && is.null(setup$settings$p2_var)
  ) {
    build_sop_split_plan(
      model = model,
      newdata_u = fixed_tb_plan$newdata_u_pred,
      times = fixed_tb_plan$times,
      settings = setup$settings,
      require_budget = TRUE
    )
  } else {
    NULL
  }

  analysis_fn <- function(boot_data, fwb_weights = NULL) {
    fit_weights <- if (method == "fwb") boot_data$fwb_weight else NULL
    boot_result <- bootstrap_analysis_wrapper(
      boot_data = boot_data,
      model = model,
      factor_cols = factor_cols,
      original_data = refit_data,
      y_levels = setup$settings$y_levels,
      absorb = setup$settings$absorb,
      use_coefstart = use_coefstart,
      fit_weights = fit_weights
    )
    m_boot <- boot_result$model
    if (is.null(m_boot)) {
      return(NULL)
    }

    if (newdata_supplied && !is.null(fixed_tb_plan)) {
      arr4 <- predict_refit_sops_array4(
        m_boot = m_boot,
        newdata = fixed_tb_plan$newdata_u_pred,
        times = fixed_tb_plan$times,
        settings = setup$settings,
        orig_model = model,
        split_plan = fixed_split_plan,
        boot_ylevels = boot_result$ylevels,
        boot_absorb = boot_result$absorb,
        missing_states = boot_result$missing_states
      )
      if (is.null(arr4)) {
        return(NULL)
      }
      out <- fixed_tb_plan$cells
      out$estimate <- as.numeric(reduce_time_benefit_chunk_matrix(
        arr4,
        fixed_tb_plan,
        weights = NULL
      ))
      return(out)
    }

    if (newdata_supplied) {
      newdata_cf <- setup$newdata_pred
      baseline_data <- setup$baseline_data
      baseline_weights <- NULL
    } else if (method == "bootstrap") {
      # Each participant starts at `first_followup_time`, as in the point
      # estimate.
      baseline_data <- markov_bootstrap_starting_rows(
        boot_result$data,
        id_var = "new_id",
        time_var = setup$settings$time_var,
        first_followup_time = first_followup_time
      )
      baseline_data <- assign_markov_rowid(baseline_data)
      newdata_cf <- create_counterfactual_data(
        baseline_data,
        setup$grid,
        setup$variables
      )
      baseline_weights <- NULL
    } else {
      baseline_data <- markov_bootstrap_starting_rows(
        boot_result$data,
        id_var = setup$settings$id_var,
        time_var = setup$settings$time_var,
        first_followup_time = first_followup_time
      )
      baseline_data <- assign_markov_rowid(baseline_data)
      newdata_cf <- create_counterfactual_data(
        baseline_data,
        setup$grid,
        setup$variables
      )
      baseline_weights <- fwb_baseline_weights(
        fwb_weights = fwb_weights,
        baseline_data = baseline_data,
        id_var = setup$settings$id_var
      )
    }

    boot_setup <- setup
    boot_setup$baseline_data <- baseline_data
    boot_setup$newdata_pred <- newdata_cf
    boot_setup$n_each <- nrow(baseline_data)

    if (use_fast) {
      draw_tb_plan <- build_time_benefit_plan(
        model = m_boot,
        setup = boot_setup,
        comparison = args$comparison,
        time_map = args$time_map,
        baseline_time = args$baseline_time,
        target_times = args$target_times,
        time_unit = args$time_unit,
        include_re = FALSE,
        deduplicate_baseline = TRUE
      )
      if (!is.null(draw_tb_plan)) {
        arr4 <- predict_refit_sops_array4(
          m_boot = m_boot,
          newdata = draw_tb_plan$newdata_u_pred,
          times = draw_tb_plan$times,
          settings = setup$settings,
          boot_ylevels = boot_result$ylevels,
          boot_absorb = boot_result$absorb,
          missing_states = boot_result$missing_states
        )
        if (is.null(arr4)) {
          return(NULL)
        }
        out <- draw_tb_plan$cells
        out$estimate <- as.numeric(reduce_time_benefit_chunk_matrix(
          arr4,
          draw_tb_plan,
          weights = baseline_weights
        ))
        return(out)
      }
    }

    sops_array <- tryCatch(
      predict_markov_sops(
        model = m_boot,
        newdata = newdata_cf,
        times = setup$times,
        settings = markov_settings_update(
          setup$settings,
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
    if (is.null(sops_array)) {
      return(NULL)
    }

    # The refit keeps the original state labels, so its states are matched
    # to the original ones by label; a missing state gets probability 0.
    sops_array <- complete_comparison_sops_array_states(
      sops_array = sops_array,
      boot_ylevels = boot_result$ylevels,
      y_levels = setup$settings$y_levels
    )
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
  }

  if (method == "bootstrap") {
    boot_ids <- fast_group_bootstrap(
      data = refit_data,
      id_var = setup$settings$id_var,
      n_boot = n_boot
    )
    # Supplied profiles keep their starting states in every refit, so each
    # resample must hold those states as previous states.
    previous_cols <- c(setup$settings$p_var, setup$settings$p2_var)
    check_bootstrap_starting_states(
      boot_ids,
      refit_data = refit_data,
      id_var = setup$settings$id_var,
      state_cols = previous_cols,
      starting_states = bootstrap_starting_states(
        profiles = if (newdata_supplied) setup$newdata_pred,
        state_vars = previous_cols
      )
    )
    check_bootstrap_second_order_outcomes(
      boot_ids,
      refit_data = refit_data,
      id_var = setup$settings$id_var,
      response_col = bootstrap_response_column(model),
      previous_cols = previous_cols,
      p2_var = setup$settings$p2_var
    )
    check_bootstrap_constraint_outcomes(
      boot_ids,
      refit_data = refit_data,
      id_var = setup$settings$id_var,
      response_col = bootstrap_response_column(model),
      model = model
    )
    # Supplied profiles are fixed and always contain every group.
    if (!newdata_supplied) {
      check_bootstrap_by_groups(
        boot_ids,
        baseline_data = setup$baseline_data,
        id_var = setup$settings$id_var,
        by = setup$by
      )
    }
    boot_results <- apply_to_bootstrap(
      boot_samples = boot_ids,
      analysis_fn = analysis_fn,
      data = refit_data,
      id_var = setup$settings$id_var,
      workers = workers,
      packages = c("rms", "VGAM", "Hmisc", "stats")
    )
  } else {
    fwb_samples <- generate_fwb_bootstrap_weights(
      data = refit_data,
      id_var = setup$settings$id_var,
      n_boot = n_boot
    )
    boot_results <- apply_to_fwb_bootstrap(
      fwb_samples = fwb_samples,
      analysis_fn = analysis_fn,
      data = refit_data,
      id_var = setup$settings$id_var,
      workers = workers,
      packages = c("rms", "VGAM", "Hmisc", "stats")
    )
  }

  boot_results <- keep_successful_draws(boot_results)
  for (i in seq_along(boot_results)) {
    boot_results[[i]]$draw_id <- i
  }
  boot_df <- bind_rows_fill(boot_results)

  finalize_avg_comparison_draw_inference(
    object = object,
    draws_df = boot_df,
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = return_draws,
    metadata = list(
      n_boot = n_boot,
      n_successful = length(boot_results),
      conf_level = conf_level,
      # The stored name of the resampling scheme.
      engine = if (method == "fwb") "fwb" else "standard",
      fwb_weight_type = if (method == "fwb") "exponential" else NULL,
      fwb_weight_scale = if (method == "fwb") "cluster_mean_1" else NULL
    )
  )
}

setup_from_avg_comparison_object <- function(object) {
  avg_args <- attr(object, "avg_args")
  call_args <- attr(object, "call_args")
  list(
    variables = avg_args$variables,
    by = avg_args$by,
    times = avg_args$times,
    newdata_orig = attr(object, "newdata_orig"),
    refit_data = attr(object, "refit_data"),
    newdata_supplied = isTRUE(attr(object, "newdata_supplied")),
    baseline_data = attr(object, "comparison_baseline_data"),
    grid = attr(object, "comparison_grid"),
    newdata_pred = attr(object, "newdata_pred"),
    n_cf = nrow(attr(object, "comparison_grid")),
    n_each = attr(object, "comparison_n_each"),
    call_args = call_args,
    settings = markov_result_settings(object)
  )
}

# The averaged time benefit of one stacked SOP array
# [scenario x profile, time, state]: each profile's time benefit, as in
# `comparisons()`, averaged over the profiles of each `setup$by` group.
reduce_time_benefit_array_for_setup <- function(
  sops_array,
  setup,
  comparison,
  weights,
  time_unit,
  time_map = NULL,
  baseline_time = 0,
  target_times = NULL
) {
  args <- list(
    estimand = "time_benefit",
    comparison = comparison,
    time_map = time_map,
    baseline_time = baseline_time,
    target_times = target_times
  )
  out <- average_time_benefit(
    profile_rows_from_stacked_sops(
      sops_array,
      setup = setup,
      reducer = profile_array_reducer("comparison", args),
      args = args
    ),
    setup = setup,
    weights = weights
  )
  if (!is.null(time_unit)) {
    out$time_unit <- time_unit
  }
  out
}

time_benefit_sops_from_array <- function(sops_array, setup) {
  newdata <- setup$newdata_pred
  if (is.null(newdata)) {
    mostr_abort(
      "`setup$newdata_pred` is required for real-time time-benefit inference."
    )
  }
  newdata$rowid <- seq_len(nrow(newdata))

  out <- array_to_df_individual(
    sops_array = sops_array,
    times = setup$times,
    y_levels = setup$settings$y_levels,
    newdata = newdata
  )
  attr(out, "settings") <- setup$settings
  attr(out, "call_args") <- setup$call_args %||% sops_call_args(setup$times)
  attr(out, "newdata_orig") <- setup$newdata_orig %||% setup$baseline_data
  attr(out, "newdata_pred") <- newdata
  attr(out, "newdata_supplied") <- setup$newdata_supplied
  class(out) <- c("markov_sops", class(out))
  out
}

complete_comparison_sops_array_states <- function(
  sops_array,
  boot_ylevels,
  y_levels
) {
  boot_labels <- as_state_labels(boot_ylevels)
  target_labels <- as_state_labels(y_levels)
  if (identical(boot_labels, target_labels)) {
    return(sops_array)
  }

  full <- array(
    0,
    dim = c(dim(sops_array)[1], dim(sops_array)[2], length(target_labels))
  )
  for (i in seq_along(boot_labels)) {
    target <- match(boot_labels[i], target_labels)
    if (!is.na(target)) {
      full[,, target] <- sops_array[,, i]
    }
  }
  full
}

finalize_avg_comparison_matrix_inference <- function(
  object,
  draw_mat,
  cells,
  draw_ids,
  conf_level,
  conf_type,
  return_draws,
  metadata,
  summary_stats = NULL
) {
  stats <- summary_stats %||%
    summarize_sop_draw_matrix(
      draw_values = draw_mat,
      conf_level = conf_level,
      conf_type = conf_type,
      point_estimates = object$estimate
    )
  result <- as.data.frame(object)
  result$conf.low <- stats$conf.low
  result$conf.high <- stats$conf.high
  result$std.error <- stats$std.error
  result <- restore_sops_attrs(result, object)
  for (nm in names(metadata)) {
    if (!is.null(metadata[[nm]])) {
      attr(result, nm) <- metadata[[nm]]
    }
  }
  if (isTRUE(return_draws)) {
    attr(result, "draws") <- posterior_draw_matrix_to_df(
      draw_mat,
      cells,
      draw_ids
    )
  } else {
    attr(result, "draws") <- NULL
  }
  result
}

finalize_avg_comparison_draw_inference <- function(
  object,
  draws_df,
  conf_level,
  conf_type,
  return_draws,
  metadata
) {
  group_cols <- setdiff(names(draws_df), c("estimate", "draw_id"))
  ci <- compute_ci_from_draws(
    draws_df = draws_df,
    group_cols = group_cols,
    conf_level = conf_level,
    conf_type = conf_type,
    point_estimates = as.data.frame(object)
  )
  result <- merge_comparison_ci(as.data.frame(object), ci, group_cols)
  result <- restore_sops_attrs(result, object)
  for (nm in names(metadata)) {
    if (!is.null(metadata[[nm]])) {
      attr(result, nm) <- metadata[[nm]]
    }
  }
  if (isTRUE(return_draws)) {
    attr(result, "draws") <- draws_df
  } else {
    attr(result, "draws") <- NULL
  }
  result
}
