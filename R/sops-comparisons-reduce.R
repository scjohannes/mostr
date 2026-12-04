# Average comparison estimand reducers.

avg_comparison_from_avg_sops <- function(
  x,
  estimand,
  state_sets,
  comparison,
  time_map,
  baseline_time,
  target_times,
  time_unit,
  return_draws
) {
  if (estimand == "time_in_state" && !is.null(time_map)) {
    target_times <- comparison_real_time_target_times(
      x,
      time_map,
      target_times,
      baseline_time
    )
    x <- interpolate_sops(
      x,
      time_map = time_map,
      target_times = target_times,
      baseline_time = baseline_time
    )
  }

  variables <- attr(x, "avg_args")$variables
  by <- attr(x, "avg_args")$by
  real_time <- inherits(x, "markov_interpolated_sops")
  point <- reduce_avg_sop_metric_df(
    data = as.data.frame(x),
    estimand = estimand,
    state_sets = state_sets,
    variables = variables,
    by = by,
    comparison = comparison,
    value_col = "estimate",
    real_time = real_time,
    time_unit = time_unit
  )

  draws <- attr(x, "draws")

  if (!is.null(draws)) {
    value_col <- sop_draw_value_col(draws)
    draw_reduced <- reduce_avg_sop_metric_df(
      data = as.data.frame(draws),
      estimand = estimand,
      state_sets = state_sets,
      variables = variables,
      by = by,
      comparison = comparison,
      value_col = value_col,
      real_time = real_time,
      time_unit = time_unit
    )
    if (value_col != "estimate") {
      names(draw_reduced)[names(draw_reduced) == value_col] <- "estimate"
    }

    group_cols <- setdiff(
      names(draw_reduced),
      c("estimate", "draw_id", ".chain", ".iteration")
    )
    if (identical(attr(x, "method"), "posterior")) {
      point <- summarize_comparison_draws(
        draw_reduced,
        group_cols = group_cols,
        posterior_summary = attr(x, "posterior_summary") %||% "mean",
        conf_level = attr(x, "conf_level") %||% 0.95
      )
    } else {
      ci <- compute_ci_from_draws(
        draws_df = draw_reduced,
        group_cols = group_cols,
        conf_level = attr(x, "conf_level") %||% 0.95,
        conf_type = attr(x, "conf_type") %||% "perc",
        point_estimates = point
      )
      point <- merge_comparison_ci(point, ci, group_cols)
    }

    if (isTRUE(return_draws)) {
      attr(point, "draws") <- restore_observed_by_names(
        draw_reduced,
        variables
      )
    }
  }

  # A group of the compared variable's observed value takes that variable's
  # name; the contrasts have replaced the set values.
  restore_observed_by_names(point, variables)
}

# Default real-time grid: the observed starting-state time, when used, followed
# by the mapped visit times, so totals cover the whole baseline-to-last-visit
# period. Keep in sync with `delta_real_time_weights()`.
comparison_real_time_target_times <- function(
  x,
  time_map,
  target_times,
  baseline_time = NULL
) {
  if (!is.null(target_times)) {
    return(target_times)
  }
  time_map <- standardize_time_map(time_map)
  sort(unique(c(baseline_time, map_sop_time_values(x$time, time_map))))
}

reduce_avg_sop_metric_df <- function(
  data,
  estimand,
  state_sets,
  variables,
  by,
  comparison,
  value_col,
  real_time,
  time_unit
) {
  if (estimand == "sop") {
    out <- reduce_sop_comparison_df(
      data = data,
      state_sets = state_sets,
      variables = variables,
      by = by,
      comparison = comparison,
      value_col = value_col
    )
  } else if (estimand == "time_in_state") {
    out <- reduce_time_in_state_comparison_df(
      data = data,
      state_sets = state_sets,
      variables = variables,
      by = by,
      comparison = comparison,
      value_col = value_col,
      real_time = real_time
    )
  } else {
    mostr_abort("Unknown comparison estimand: ", estimand)
  }

  if (!is.null(time_unit)) {
    out$time_unit <- time_unit
  }
  out
}

reduce_sop_comparison_df <- function(
  data,
  state_sets,
  variables,
  by,
  comparison,
  value_col
) {
  varname <- names(variables)[1]
  draw_cols <- intersect(c("draw_id", ".chain", ".iteration"), names(data))
  pieces <- vector("list", length(state_sets))

  for (i in seq_along(state_sets)) {
    states <- state_sets[[i]]
    keep <- as.character(data$state) %in% as.character(states)
    work <- data[keep, , drop = FALSE]
    group_cols <- unique(c(draw_cols, "time", varname, by))
    agg <- aggregate_value(work, value_col, group_cols, sum)
    comp <- compare_counterfactual_levels(
      data = agg,
      value_col = value_col,
      key_cols = group_cols,
      variables = variables,
      comparison = comparison
    )
    comp$estimand <- "sop"
    comp$state_set <- names(state_sets)[i]
    pieces[[i]] <- comp
  }

  out <- bind_rows_fill(pieces)
  reorder_columns(
    out,
    c(
      "estimand",
      "time",
      "state_set",
      "term",
      "reference_level",
      "comparison_level",
      "contrast",
      "comparison",
      by,
      draw_cols,
      value_col
    )
  )
}

reduce_time_in_state_comparison_df <- function(
  data,
  state_sets,
  variables,
  by,
  comparison,
  value_col,
  real_time
) {
  varname <- names(variables)[1]
  draw_cols <- intersect(c("draw_id", ".chain", ".iteration"), names(data))
  pieces <- vector("list", length(state_sets))

  for (i in seq_along(state_sets)) {
    states <- state_sets[[i]]
    reduce_cols <- unique(c(draw_cols, varname, by))
    totals <- reduce_state_time_df(
      data,
      states,
      value_col,
      reduce_cols,
      real_time
    )

    comp <- compare_counterfactual_levels(
      data = totals,
      value_col = value_col,
      key_cols = reduce_cols,
      variables = variables,
      comparison = comparison
    )
    comp$estimand <- "time_in_state"
    comp$state_set <- names(state_sets)[i]
    pieces[[i]] <- comp
  }

  out <- bind_rows_fill(pieces)
  reorder_columns(
    out,
    c(
      "estimand",
      "state_set",
      "term",
      "reference_level",
      "comparison_level",
      "contrast",
      "comparison",
      by,
      draw_cols,
      value_col
    )
  )
}

reduce_state_time_df <- function(
  data,
  states,
  value_col,
  group_cols,
  real_time
) {
  keep <- as.character(data$state) %in% as.character(states)
  by_time <- aggregate_value(
    data[keep, , drop = FALSE],
    value_col,
    unique(c(group_cols, "time")),
    sum
  )
  if (isTRUE(real_time)) {
    aggregate_auc(by_time, value_col, group_cols)
  } else {
    aggregate_value(by_time, value_col, group_cols, sum)
  }
}

# Applies `fun` to `value_col` within the groups of `group_cols`. By default a
# row with a missing grouping value is omitted, as in `aggregate()`. With
# `keep_na_groups = TRUE`, a missing grouping value is an ordinary value that
# forms its own group (only rows with a missing `value_col` are omitted); the
# summaries of SOP tables use this for profile columns the model does not use.
aggregate_value <- function(
  data,
  value_col,
  group_cols,
  fun,
  keep_na_groups = FALSE
) {
  .datatable.aware <- TRUE
  data <- as.data.frame(data)
  if (nrow(data) == 0L) {
    mostr_abort("No rows are available for the requested state set.")
  }
  if (length(group_cols) == 0L) {
    out <- data.frame(.dummy = 1L)
    out[[value_col]] <- fun(data[[value_col]], na.rm = TRUE)
    out$.dummy <- NULL
    return(out)
  }

  # Fast base-R path for `sum` without NA groups: avoids repeated data.table
  # conversion overhead (~4-5 ms/call) when reducing small SOP tables across
  # multiple state sets in `avg_comparisons()` / `avg_state_time()`.
  if (mostr_use_fast_path() && identical(fun, sum) && !isTRUE(keep_na_groups)) {
    sub_df <- data[, c(group_cols, value_col), drop = FALSE]
    keep <- stats::complete.cases(sub_df)
    if (!any(keep)) {
      mostr_abort("no rows to aggregate")
    }
    sub_df <- sub_df[keep, , drop = FALSE]
    cols_key <- vector("list", length(group_cols))
    can_fast <- TRUE
    for (ci in seq_along(group_cols)) {
      v <- sub_df[[ci]]
      if (!is.null(dim(v)) || is.list(v)) {
        can_fast <- FALSE
        break
      }
      if (is.factor(v)) {
        cols_key[[ci]] <- unclass(v)
      } else if (is.integer(v) || is.logical(v) || is.double(v) || is.character(v)) {
        cols_key[[ci]] <- v
      } else {
        can_fast <- FALSE
        break
      }
    }
    if (can_fast) {
      ded <- cpp_dedup_profiles(cols_key)
      sums <- as.numeric(rowsum(
        as.double(sub_df[[value_col]]),
        ded$map,
        reorder = FALSE
      ))
      out <- sub_df[ded$first_idx, group_cols, drop = FALSE]
      out[[value_col]] <- sums
      rows <- do.call(order, lapply(out[rev(group_cols)], as.factor))
      out <- out[rows, , drop = FALSE]
      rownames(out) <- NULL
      return(out)
    }
  }

  work <- data.table::as.data.table(
    data[, c(group_cols, value_col), drop = FALSE]
  )
  # Match aggregate.formula: omit missing values and grouping keys, including
  # groups with no observed values. The first grouping column varies fastest.
  work <- if (isTRUE(keep_na_groups)) {
    work[!is.na(work[[value_col]])]
  } else {
    work[stats::complete.cases(work)]
  }
  if (nrow(work) == 0L) {
    mostr_abort("no rows to aggregate")
  }
  out <- work[,
    lapply(.SD, fun, na.rm = TRUE),
    by = group_cols,
    .SDcols = value_col
  ]
  out <- as.data.frame(out)
  rows <- do.call(order, lapply(out[rev(group_cols)], as.factor))
  out <- out[rows, , drop = FALSE]
  rownames(out) <- NULL
  out
}

aggregate_auc <- function(data, value_col, group_cols) {
  groups <- split(seq_len(nrow(data)), split_key(data, group_cols), drop = TRUE)
  pieces <- lapply(groups, function(idx) {
    group <- data[idx, , drop = FALSE]
    meta <- group[1, group_cols, drop = FALSE]
    meta[[value_col]] <- trapezoid_auc(group$time, group[[value_col]])
    meta
  })
  bind_rows_fill(pieces)
}

compare_counterfactual_levels <- function(
  data,
  value_col,
  key_cols,
  variables,
  comparison
) {
  varname <- names(variables)[1]
  values <- variables[[1]]
  ref <- values[1]
  levels <- values[-1]
  base_cols <- setdiff(key_cols, varname)
  use_dummy <- length(base_cols) == 0L

  work <- data
  if (use_dummy) {
    work$.dummy_key <- 1L
    base_cols <- ".dummy_key"
  }

  ref_rows <- as.character(work[[varname]]) == as.character(ref)
  ref_df <- work[ref_rows, c(base_cols, value_col), drop = FALSE]
  if (nrow(ref_df) == 0L) {
    mostr_abort(
      "Reference level `",
      as.character(ref),
      "` was not found in comparison data."
    )
  }
  names(ref_df)[names(ref_df) == value_col] <- ".reference"

  pieces <- lapply(levels, function(level) {
    hi_rows <- as.character(work[[varname]]) == as.character(level)
    hi_df <- work[hi_rows, c(base_cols, value_col), drop = FALSE]
    if (nrow(hi_df) == 0L) {
      mostr_abort(
        "Comparison level `",
        as.character(level),
        "` was not found in comparison data."
      )
    }
    names(hi_df)[names(hi_df) == value_col] <- ".comparison"

    merged <- merge(hi_df, ref_df, by = base_cols, all.x = TRUE, sort = FALSE)
    out <- merged[, base_cols, drop = FALSE]
    out$term <- varname
    out$reference_level <- ref
    out$comparison_level <- level
    out$contrast <- comparison_contrast_label(level, ref, comparison)
    out$comparison <- comparison
    out[[value_col]] <- comparison_value(
      hi = merged$.comparison,
      lo = merged$.reference,
      comparison = comparison
    )
    if (use_dummy) {
      out$.dummy_key <- NULL
    }
    out
  })

  bind_rows_fill(pieces)
}

comparison_contrast_label <- function(hi, lo, comparison) {
  operator <- switch(
    comparison,
    difference = " - ",
    ratio = " / ",
    mostr_abort("Unknown comparison: ", comparison)
  )
  paste0(as.character(hi), operator, as.character(lo))
}

comparison_value <- function(hi, lo, comparison) {
  if (comparison == "difference") {
    return(hi - lo)
  }
  if (comparison == "ratio") {
    # Plain R arithmetic, as in marginaleffects: x / 0 with x > 0 is Inf and
    # 0 / 0 is NaN. Setting these to NA would let the summary of the draws
    # drop them silently, so a percentile limit that should be Inf would come
    # out finite.
    return(hi / lo)
  }
  mostr_abort("Unknown comparison: ", comparison)
}

avg_comparison_time_benefit_point <- function(
  model,
  setup,
  include_re,
  n_draws,
  seed,
  posterior_summary,
  conf_level,
  return_draws,
  comparison,
  time_map,
  baseline_time,
  target_times,
  time_unit,
  ...
) {
  # The time-benefit rows carry their result in `estimate`, so a group column
  # of that name would collide with it on both paths.
  stop_by_names_estimate(setup$by)
  start_context <- markov_start_prediction_context(
    model = model,
    newdata_pred = setup$newdata_pred,
    settings = setup$settings,
    newdata_supplied = setup$newdata_supplied,
    base_newdata = setup$baseline_data
  )
  dots <- list(...)
  if (!is_bayesian_markov_model(model) && length(dots) == 0L) {
    fast_tb <- avg_time_benefit_point_factorized(
      model = model,
      setup = setup,
      comparison = comparison,
      time_map = time_map,
      baseline_time = baseline_time,
      target_times = target_times,
      time_unit = time_unit,
      start_context = start_context
    )
    if (!is.null(fast_tb)) {
      return(fast_tb)
    }
  }
  if (
    inherits(model, "bmostr_fit") &&
      mostr_use_fast_path() &&
      is.null(setup$settings$p2_var) &&
      is.null(time_map) &&
      all(names(dots) %in% ".re_mode")
  ) {
    fast_bmostr <- avg_comparison_time_benefit_bmostr_fast(
      model = model,
      setup = setup,
      include_re = include_re,
      re_mode = dots$.re_mode,
      n_draws = n_draws,
      seed = seed,
      posterior_summary = posterior_summary,
      conf_level = conf_level,
      return_draws = return_draws,
      comparison = comparison,
      time_unit = time_unit,
      start_context = start_context
    )
    if (!is.null(fast_bmostr)) {
      return(fast_bmostr)
    }
  }
  ind <- sops_impl(
    model = model,
    newdata = setup$newdata_pred,
    variables = NULL,
    times = setup$times,
    settings = setup$settings,
    include_re = include_re,
    n_draws = n_draws,
    seed = seed,
    posterior_summary = posterior_summary,
    conf_level = conf_level,
    return_draws = is_bayesian_markov_model(model) || isTRUE(return_draws),
    .start_context = start_context,
    ...
  )
  attr(ind, "newdata_supplied") <- setup$newdata_supplied

  # Each profile's time benefit, as in `comparisons()`, then the average over
  # the profiles.
  reducer <- profile_array_reducer(
    "comparison",
    list(estimand = "time_benefit", comparison = comparison, time_map = time_map)
  )
  tidy <- profile_tidy_reducer(
    ind,
    setup = setup,
    reducer = reducer,
    time_map = time_map,
    baseline_time = baseline_time,
    target_times = target_times
  )
  ind <- tidy$x
  average <- function(data, value_col) {
    average_time_benefit(
      tidy$reduce(data, value_col),
      setup = setup,
      weights = NULL,
      value_col = value_col
    )
  }
  point <- average(as.data.frame(ind), "estimate")
  if (!is.null(time_unit)) {
    point$time_unit <- time_unit
  }

  draws <- attr(ind, "draws")
  if (!is.null(draws)) {
    value_col <- sop_draw_value_col(draws)
    draws <- as.data.frame(draws)
    has_chain_cols <- all(c(".chain", ".iteration") %in% names(draws))
    draw_reduced <- bind_rows_fill(lapply(
      sort(unique(draws$draw_id)),
      function(draw_id) {
        sub_d <- draws[draws$draw_id == draw_id, , drop = FALSE]
        out <- average(sub_d, value_col)
        out$draw_id <- draw_id
        if (has_chain_cols) {
          out$.chain <- as.integer(sub_d$.chain[1L])
          out$.iteration <- as.integer(sub_d$.iteration[1L])
        }
        out
      }
    ))
    if (!is.null(time_unit)) {
      draw_reduced$time_unit <- time_unit
    }

    group_cols <- setdiff(
      names(draw_reduced),
      c("estimate", "draw_id", ".chain", ".iteration")
    )
    point <- summarize_comparison_draws(
      draw_reduced,
      group_cols = group_cols,
      posterior_summary = posterior_summary,
      conf_level = conf_level
    )
    if (isTRUE(return_draws)) {
      attr(point, "draws") <- draw_reduced
    }
  }

  setup <- copy_sops_attrs_to_setup(setup, ind)
  list(result = point, setup = setup)
}

# Fast chunked posterior reduction for `avg_comparisons(estimand = "time_benefit")`
# on `bmostr_fit`. Avoids materializing the full `[D * n_cf * n_each * T * K]`
# tidy draws table and scanning it per draw in R, instead reducing each draw
# chunk directly from `bmostr_predict_sops_draws()` with vectorized matrix math.
avg_comparison_time_benefit_bmostr_fast <- function(
  model,
  setup,
  include_re,
  re_mode,
  n_draws,
  seed,
  posterior_summary,
  conf_level,
  return_draws,
  comparison,
  time_unit,
  start_context
) {
  settings <- setup$settings
  if (!is.null(setup$by) && anyNA(setup$baseline_data[, setup$by, drop = FALSE])) {
    return(NULL)
  }
  re_mode <- re_mode %||% bmostr_resolve_re_mode(model, include_re, FALSE, list())
  time_res <- resolve_sop_times(
    model,
    setup$newdata_pred,
    setup$times,
    settings$time_var,
    default = "unique"
  )
  resolved_times <- time_res$times
  y_levels <- as_state_labels(settings$y_levels)
  n_times <- length(resolved_times)
  K <- length(y_levels)
  n_each <- setup$n_each
  n_cf <- setup$n_cf
  n_comp <- n_cf - 1L

  by_setup <- factorized_by_group_setup(
    setup$baseline_data,
    setup$variables,
    setup$by
  )
  n_by <- by_setup$n_by
  W_by <- matrix(0.0, nrow = n_each, ncol = n_by)
  by_counts <- tabulate(by_setup$u_to_by, nbins = n_by)
  if (any(by_counts == 0L)) {
    return(NULL)
  }
  W_by[cbind(seq_len(n_each), by_setup$u_to_by)] <- 1.0 / by_counts[by_setup$u_to_by]

  draw_indices <- select_posterior_draws(model, n_draws, seed)
  D_tot <- length(draw_indices)
  chunks <- split_draw_indices(
    draw_indices,
    chunk_size = posterior_chunk_size(
      nrow(setup$newdata_pred) * n_times * K,
      D_tot
    )
  )

  draw_mat <- matrix(NA_real_, nrow = D_tot, ncol = n_by * n_comp)
  row_cursor <- 1L
  for (chunk in chunks) {
    D_c <- length(chunk)
    arr <- bmostr_predict_sops_draws(
      model = model,
      newdata = setup$newdata_pred,
      times = resolved_times,
      settings = settings,
      draw_indices = chunk,
      re_mode = re_mode,
      cond_vars = character(0),
      start_context = start_context
    )
    # `setup$newdata_pred` stacks counterfactual scenarios outer and profiles
    # inner, so `[D_c, n_each * n_cf, n_times, K]` reshapes zero-copy to
    # `[D_c, n_each, n_cf, n_times, K]`.
    dim(arr) <- c(D_c, n_each, n_cf, n_times, K)
    n_rows_mat <- D_c * n_each * n_times
    R_mat <- matrix(arr[, , 1L, , , drop = FALSE], nrow = n_rows_mat, ncol = K)
    rows_out <- row_cursor:(row_cursor + D_c - 1L)
    for (c_i in seq_len(n_comp)) {
      C_mat <- matrix(
        arr[, , c_i + 1L, , , drop = FALSE],
        nrow = n_rows_mat,
        ncol = K
      )
      ben_vec <- ordinal_pairwise_benefit(R_mat, C_mat)
      dim(ben_vec) <- c(D_c * n_each, n_times)
      ben_prof <- rowSums(ben_vec, na.rm = TRUE)
      dim(ben_prof) <- c(D_c, n_each)
      cols_out <- ((c_i - 1L) * n_by + 1L):(c_i * n_by)
      draw_mat[rows_out, cols_out] <- ben_prof %*% W_by
    }
    row_cursor <- row_cursor + D_c
  }

  values <- setup$variables[[1L]]
  varname <- names(setup$variables)[1L]
  labels <- c(
    "estimand",
    "term",
    "reference_level",
    "comparison_level",
    "contrast",
    "comparison"
  )
  pieces <- vector("list", n_comp)
  for (c_i in seq_len(n_comp)) {
    level <- values[c_i + 1L]
    df <- if (is.null(setup$by)) {
      data.frame(estimand = "time_benefit", stringsAsFactors = FALSE)
    } else {
      out_c <- by_setup$by_meta
      out_c$estimand <- "time_benefit"
      out_c
    }
    df$term <- varname
    df$reference_level <- values[1L]
    df$comparison_level <- level
    df$contrast <- comparison_contrast_label(level, values[1L], comparison)
    df$comparison <- comparison
    pieces[[c_i]] <- df
  }
  cells <- reorder_columns(bind_rows_fill(pieces), c(labels, setup$by))
  if (!is.null(time_unit)) {
    cells$time_unit <- time_unit
  }

  draw_reduced <- posterior_draw_matrix_to_df(draw_mat, cells, draw_indices)
  group_cols <- setdiff(
    names(draw_reduced),
    c("estimate", "draw_id", ".chain", ".iteration")
  )
  point <- summarize_comparison_draws(
    draw_reduced,
    group_cols = group_cols,
    posterior_summary = posterior_summary,
    conf_level = conf_level
  )
  if (isTRUE(return_draws)) {
    attr(point, "draws") <- draw_reduced
  }

  setup$times <- resolved_times
  setup$call_args <- sops_call_args(
    resolved_times,
    include_re = include_re,
    re_mode = re_mode,
    n_draws = n_draws,
    seed = seed,
    posterior_summary = posterior_summary,
    conf_level = conf_level
  )
  setup$settings <- settings
  list(result = point, setup = setup)
}

copy_sops_attrs_to_setup <- function(setup, x) {
  call_args <- attr(x, "call_args")
  setup$times <- call_args$times %||% setup$times
  setup$call_args <- call_args %||% setup$call_args
  setup$settings <- markov_result_settings(x)
  setup
}

counterfactual_array_from_tidy <- function(data, value_col, setup) {
  states <- as_state_labels(setup$settings$y_levels)
  times <- setup$times
  n_states <- length(states)
  n_times <- length(times)
  arr <- array(
    NA_real_,
    dim = c(setup$n_cf, setup$n_each, n_times, n_states)
  )

  rowid <- data$rowid
  scenario <- ((rowid - 1L) %/% setup$n_each) + 1L
  profile <- ((rowid - 1L) %% setup$n_each) + 1L
  time_idx <- match(as.character(data$time), as.character(times))
  state_idx <- match(as.character(data$state), states)
  keep <- !is.na(scenario) &
    !is.na(profile) &
    !is.na(time_idx) &
    !is.na(state_idx)

  arr[cbind(
    scenario[keep],
    profile[keep],
    time_idx[keep],
    state_idx[keep]
  )] <- data[[value_col]][keep]

  arr
}

# The averaged time benefit, from each profile's time benefit. `profile_rows`
# has one row per profile and comparison level, the profiles of a level in one
# block of `setup$n_each` rows (`individual_comparisons_from_array()`). They
# are averaged over the profiles of each `setup$by` group, with `weights` if
# given.
average_time_benefit <- function(
  profile_rows,
  setup,
  weights,
  value_col = "estimate"
) {
  labels <- c(
    "estimand",
    "term",
    "reference_level",
    "comparison_level",
    "contrast",
    "comparison"
  )
  rows <- seq_len(nrow(profile_rows))
  pieces <- lapply(
    unname(split(rows, (rows - 1L) %/% setup$n_each)),
    function(level_rows) {
      summary <- average_profile_values(
        profile_value = profile_rows[[value_col]][level_rows],
        baseline = setup$baseline_data,
        by = setup$by,
        weights = weights
      )
      for (label in labels) {
        summary[[label]] <- profile_rows[[label]][level_rows[1L]]
      }
      summary
    }
  )
  reorder_columns(bind_rows_fill(pieces), c(labels, setup$by, "estimate"))
}

# [scenario, profile, time, state] -> [profile, time, state] for one scenario.
comparison_scenario <- function(sops_array, index) {
  array(sops_array[index, , , , drop = FALSE], dim = dim(sops_array)[-1L])
}

# Time benefit of `comparison` over `reference` for each profile. Both are
# [profile, time, state] arrays of state distributions.
time_benefit_profile_values <- function(reference, comparison, times, real_time) {
  benefit <- matrix(NA_real_, nrow = dim(reference)[1], ncol = dim(reference)[2])
  for (time_i in seq_len(dim(reference)[2])) {
    benefit[, time_i] <- ordinal_pairwise_benefit(
      matrix(reference[, time_i, , drop = FALSE], nrow = dim(reference)[1]),
      matrix(comparison[, time_i, , drop = FALSE], nrow = dim(comparison)[1])
    )
  }
  if (isTRUE(real_time)) {
    trapezoid_row_totals(benefit, times)
  } else {
    rowSums(benefit, na.rm = TRUE)
  }
}

# Trapezoidal integral of each row of `values` over the sorted `times`.
trapezoid_row_totals <- function(values, times) {
  widths <- diff(as.numeric(times))
  rowSums(
    (values[, -ncol(values), drop = FALSE] + values[, -1L, drop = FALSE]) *
      rep(widths / 2, each = nrow(values))
  )
}

ordinal_pairwise_benefit <- function(reference, comparison) {
  if (
    !is.matrix(reference) ||
      !is.matrix(comparison) ||
      !identical(dim(reference), dim(comparison))
  ) {
    mostr_abort(
      "Paired ordinal probability matrices must have identical dimensions."
    )
  }
  n <- nrow(reference)
  states <- ncol(reference)
  lower <- numeric(n)
  total <- rowSums(comparison)
  benefit <- numeric(n)
  for (state in seq_len(states)) {
    upper <- total - lower - comparison[, state]
    benefit <- benefit + reference[, state] * (lower - upper)
    lower <- lower + comparison[, state]
  }
  benefit
}

average_profile_values <- function(
  profile_value,
  baseline,
  by,
  weights = NULL
) {
  if (length(profile_value) != nrow(baseline)) {
    mostr_abort(
      "Profile-level comparison values are not aligned with baseline data."
    )
  }
  weights <- validate_sops_weights(weights, length(profile_value))
  work <- baseline[, by %||% character(), drop = FALSE]
  work$estimate <- profile_value
  if (!is.null(weights)) {
    work$.mostr_weight <- weights
  }

  if (is.null(by)) {
    estimate <- if (is.null(weights)) {
      mean(profile_value, na.rm = TRUE)
    } else {
      weighted_sop_mean(profile_value, weights)
    }
    return(data.frame(estimate = estimate))
  }

  aggregate_sops_estimates(
    work,
    group_cols = by,
    weight_col = if (is.null(weights)) NULL else ".mostr_weight"
  )
}

summarize_comparison_draws <- function(
  draws_df,
  group_cols,
  posterior_summary,
  conf_level,
  keep_na = FALSE
) {
  conf_level <- validate_conf_level(conf_level)
  alpha <- 1 - conf_level
  # Keep groups in the order they first appear, which follows the point
  # reduction, rather than the alphabetical order of `interaction()` levels.
  # `keep_na = TRUE` keeps a group whose grouping value is missing, such as a
  # profile column that is NA, instead of dropping its draws.
  key <- as.character(split_key(draws_df, group_cols, keep_na = keep_na))
  groups <- split(
    seq_len(nrow(draws_df)),
    factor(key, levels = unique(key))
  )
  out <- draws_df[vapply(groups, `[`, integer(1), 1L), group_cols, drop = FALSE]
  values <- lapply(groups, function(idx) draws_df$estimate[idx])
  out$estimate <- vapply(
    values,
    function(x) {
      switch(
        posterior_summary,
        mean = mean(x, na.rm = TRUE),
        median = stats::median(x, na.rm = TRUE)
      )
    },
    numeric(1)
  )
  out$conf.low <- vapply(
    values,
    stats::quantile,
    numeric(1),
    probs = alpha / 2,
    na.rm = TRUE
  )
  out$conf.high <- vapply(
    values,
    stats::quantile,
    numeric(1),
    probs = 1 - alpha / 2,
    na.rm = TRUE
  )
  out$std.error <- vapply(values, stats::sd, numeric(1), na.rm = TRUE)
  rownames(out) <- NULL
  out
}

merge_comparison_ci <- function(point, ci, group_cols) {
  keep_ci <- ci[,
    c(group_cols, "conf.low", "conf.high", "std.error"),
    drop = FALSE
  ]
  point$.comparison_order <- seq_len(nrow(point))
  out <- merge(point, keep_ci, by = group_cols, all.x = TRUE, sort = FALSE)
  out <- out[order(out$.comparison_order), , drop = FALSE]
  out$.comparison_order <- NULL
  rownames(out) <- NULL
  out
}
