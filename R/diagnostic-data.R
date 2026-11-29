# Shared data helpers for model-based diagnostic plots.

plot_transition_model_setup <- function(
  model,
  newdata,
  variables,
  times,
  settings
) {
  validate_markov_model(model)
  if (missing(times) || is.null(times)) {
    mostr_abort("`times` must be supplied for model-based plots.")
  }
  time_var <- settings$time_var

  data_res <- resolve_markov_source_data(model, newdata)
  source_data <- data_res$source_data
  newdata_supplied <- data_res$newdata_supplied
  id_var <- markov_require_id_var(model, settings$id_var)

  if (!newdata_supplied) {
    validate_markov_id_var(id_var, source_data, "stored model data")
  }

  baseline_data <- if (newdata_supplied) {
    source_data
  } else {
    resolve_markov_prediction_data(
      source_data,
      id_var = id_var,
      time_var = time_var
    )
  }

  plot_validate_columns(baseline_data, settings$p_var, "`newdata`")
  if (!is.null(settings$p2_var)) {
    plot_validate_columns(baseline_data, settings$p2_var, "`newdata`")
  }

  if (!is.null(variables)) {
    missing_vars <- setdiff(names(variables), names(baseline_data))
    if (length(missing_vars) > 0) {
      mostr_abort(
        "Variables not in data: ",
        paste(missing_vars, collapse = ", ")
      )
    }
    grid <- do.call(
      expand.grid,
      c(variables, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    )
    baseline_data <- create_counterfactual_data(baseline_data, grid, variables)
  }

  baseline_data <- ensure_markov_rowid(baseline_data)

  time_res <- resolve_sop_times(
    model,
    baseline_data,
    times,
    time_var,
    default = "unique"
  )
  plot_times <- time_res$times
  time_info <- time_res$time_info
  recursion_times <- complete_plot_recursion_times(
    plot_times,
    time_info,
    model = model,
    time_var = time_var,
    gap_var = settings$gap_var,
    newdata_supplied = newdata_supplied
  )

  y_levels <- markov_model_ylevels(model, settings$y_levels)
  ylevel_names <- as_state_labels(y_levels)
  plot_indices <- match(as.character(plot_times), as.character(recursion_times))

  # The trace uses the patient-ID column and the state labels resolved here.
  list(
    data = baseline_data,
    times = recursion_times,
    plot_times = plot_times,
    plot_indices = plot_indices,
    y_levels = ylevel_names,
    settings = markov_settings_update(
      settings,
      id_var = id_var,
      y_levels = ylevel_names
    )
  )
}

plot_model_trace_summaries <- function(
  model,
  setup,
  facet_var,
  seed,
  n_draws,
  return_kernels,
  summarize_trace,
  summarize_draws
) {
  plot_validate_facets(setup$data, facet_var)

  if (!is_bayesian_markov_model(model)) {
    trace <- markov_transition_trace(
      object = model,
      data = setup$data,
      times = setup$times,
      settings = setup$settings,
      return_kernels = return_kernels
    )
    return(summarize_trace(trace, draw = FALSE))
  }

  draw_indices <- select_posterior_draws(model, n_draws = n_draws, seed = seed)
  chunks <- split_draw_indices(
    draw_indices,
    chunk_size = getOption("mostr.blrm_avg_chunk_size", 50L)
  )
  gamma_draws <- if (inherits(model, "blrm")) {
    cache_blrm_gamma_draws(
      model,
      draw_indices = draw_indices,
      include_re = FALSE
    )
  } else {
    NULL
  }
  summaries <- vector("list", length(chunks))
  for (i in seq_along(chunks)) {
    chunk <- chunks[[i]]
    trace <- markov_transition_trace(
      object = model,
      data = setup$data,
      times = setup$times,
      settings = setup$settings,
      return_kernels = return_kernels,
      .draw_indices = chunk,
      .n_draws_total = length(draw_indices),
      .gamma_draws = subset_cached_draw_matrix(gamma_draws, draw_indices, chunk)
    )
    summaries[[i]] <- summarize_trace(trace, draw = TRUE)
  }

  summarize_draws(bind_rows_fill(summaries))
}

plot_ordered_values <- function(x) {
  if (is.factor(x)) {
    values <- levels(x)
  } else {
    values <- unique(x)
  }
  if (is.numeric(values) || is.integer(values)) {
    return(sort(values))
  }
  labels <- as.character(values)
  numeric_labels <- suppressWarnings(as.numeric(labels))
  if (length(labels) > 0L && !anyNA(numeric_labels)) {
    return(labels[order(numeric_labels, seq_along(labels))])
  }
  if (is.factor(x)) {
    return(labels)
  }
  sort(labels)
}

plot_facet_groups <- function(data, facet_var) {
  if (is.null(facet_var)) {
    return(data.frame(.all = 1L))
  }
  unique(data[facet_var])
}

plot_group_subset <- function(data, group, facet_var) {
  if (is.null(facet_var)) {
    return(data)
  }
  keep <- rep(TRUE, nrow(data))
  for (var in facet_var) {
    values <- as.character(data[[var]])
    value <- as.character(group[[var]][1])
    # A missing value is its own stratum. Comparing with `==` gives NA for
    # those rows, and indexing with NA added an all-missing row to every other
    # stratum, so `keep` must be TRUE or FALSE.
    same <- if (is.na(value)) {
      is.na(values)
    } else {
      !is.na(values) & values == value
    }
    keep <- keep & same
  }
  data[keep, , drop = FALSE]
}

plot_generic_panel <- function(data, facet_var) {
  do.call(
    paste,
    c(
      lapply(facet_var, function(var) paste0(var, "=", data[[var]])),
      sep = ", "
    )
  )
}
