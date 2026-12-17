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

    group_cols <- setdiff(names(draw_reduced), c("estimate", "draw_id"))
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
  draw_cols <- intersect("draw_id", names(data))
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
  draw_cols <- intersect("draw_id", names(data))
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

  # Fast path for sum without NA groups: O(N) native deduplication + rowsum().
  if (
    !isTRUE(mostr_option("use_r_engine")) &&
      identical(fun, sum) &&
      !isTRUE(keep_na_groups) &&
      can_dedup_df_columns(data, group_cols)
  ) {
    ok <- stats::complete.cases(data[, c(group_cols, value_col), drop = FALSE])
    if (!any(ok)) {
      mostr_abort("no rows to aggregate")
    }
    work_df <- if (all(ok)) data else data[ok, , drop = FALSE]
    dedup <- dedup_profiles_native(as.list(work_df[, group_cols, drop = FALSE]))
    # `dedup$map` numbers groups 1..U in first-appearance order, so
    # `rowsum(..., reorder = FALSE)` aligns 1-to-1 with `dedup$first_idx`.
    sums <- rowsum(
      as.numeric(work_df[[value_col]]),
      dedup$map,
      reorder = FALSE
    )[, 1L]
    out <- work_df[dedup$first_idx, group_cols, drop = FALSE]
    out[[value_col]] <- as.numeric(sums)
    rows <- do.call(order, lapply(out[rev(group_cols)], as.factor))
    out <- out[rows, , drop = FALSE]
    rownames(out) <- NULL
    return(out)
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
  data <- as.data.frame(data)
  if (length(group_cols) == 0L) {
    out <- data.frame(.dummy = 1L)
    out[[value_col]] <- trapezoid_auc(data$time, data[[value_col]])
    out$.dummy <- NULL
    return(out)
  }

  # Vectorized rectangular fast path when every group shares one sorted finite
  # numeric time grid (matching `aggregate_value(..., c(group_cols, "time"))`
  # where `time` varies slowest, or general uniform-grid tables).
  n_rows <- nrow(data)
  if (
    n_rows > 0L &&
      is.numeric(data$time) &&
      !anyNA(data$time) &&
      all(is.finite(data$time)) &&
      !anyNA(data[[value_col]]) &&
      !has_nested_columns(data[, group_cols, drop = FALSE])
  ) {
    time_num <- as.numeric(data$time)
    times <- sort(unique(time_num))
    n_times <- length(times)
    if (n_times >= 2L && n_rows %% n_times == 0L) {
      n_groups <- n_rows %/% n_times
      if (all(time_num == rep(times, each = n_groups))) {
        first_block <- seq_len(n_groups)
        same_blocks <- TRUE
        for (col in group_cols) {
          v <- data[[col]]
          if (!identical(v, rep(v[first_block], times = n_times))) {
            same_blocks <- FALSE
            break
          }
        }
        if (same_blocks) {
          values <- matrix(
            as.numeric(data[[value_col]]),
            nrow = n_groups,
            ncol = n_times
          )
          out <- data[first_block, group_cols, drop = FALSE]
          out[[value_col]] <- trapezoid_row_totals(values, times)
          rownames(out) <- NULL
          return(out)
        }
      }
      if (
        !isTRUE(mostr_option("use_r_engine")) &&
          can_dedup_df_columns(data, group_cols) &&
          all(stats::complete.cases(data[, group_cols, drop = FALSE]))
      ) {
        dedup <- dedup_profiles_native(as.list(data[, group_cols, drop = FALSE]))
        if (length(dedup$first_idx) == n_groups && all(dedup$counts == n_times)) {
          ord <- order(dedup$map, time_num, method = "radix")
          time_mat <- matrix(
            time_num[ord],
            nrow = n_groups,
            ncol = n_times,
            byrow = TRUE
          )
          expected <- matrix(
            times,
            nrow = n_groups,
            ncol = n_times,
            byrow = TRUE
          )
          if (all(time_mat == expected)) {
            values <- matrix(
              as.numeric(data[[value_col]][ord]),
              nrow = n_groups,
              ncol = n_times,
              byrow = TRUE
            )
            out <- data[dedup$first_idx, group_cols, drop = FALSE]
            out[[value_col]] <- trapezoid_row_totals(values, times)
            rows <- do.call(order, lapply(out[rev(group_cols)], as.factor))
            out <- out[rows, , drop = FALSE]
            rownames(out) <- NULL
            return(out)
          }
        }
      }
    }
  }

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
  stop_by_names_estimate(setup$by)

  # Vectorized matrix path for point (`orm`/`vglm`) and `borm` time_benefit:
  # deduplicates baseline profiles, reduces draws inside the chunk callback,
  # and avoids both `[D * N * T * K]` tidy frames and O(D^2) draw filtering.
  if (can_use_matrix_fast_path(model)) {
    tb_plan <- build_time_benefit_plan(
      model = model,
      setup = setup,
      comparison = comparison,
      time_map = time_map,
      baseline_time = baseline_time,
      target_times = target_times,
      time_unit = time_unit,
      include_re = include_re,
      deduplicate_baseline = TRUE
    )
    if (!is.null(tb_plan)) {
      if (is_borm_model(model)) {
        draw_indices <- select_posterior_draws(
          sops_model_fit(model),
          n_draws,
          seed
        )
        run_borm_tb <- function(plan) {
          predict_markov_sops_draws(
            model = model,
            newdata = plan$newdata_u_pred,
            times = plan$times,
            settings = setup$settings,
            draw_indices = draw_indices,
            include_re = include_re,
            draw_chunk_size = mostr_option("borm_avg_chunk_size"),
            chunk_reducer = function(arr, ids, pos) {
              reduce_time_benefit_chunk_matrix(arr, plan)
            }
          )
        }
        draw_res <- tryCatch(
          run_borm_tb(tb_plan),
          mostr_crossed_thresholds = function(e) {
            if (tb_plan$U_base < nrow(setup$baseline_data)) {
              full_plan <- build_time_benefit_plan(
                model = model,
                setup = setup,
                comparison = comparison,
                time_map = time_map,
                baseline_time = baseline_time,
                target_times = target_times,
                time_unit = time_unit,
                include_re = include_re,
                deduplicate_baseline = FALSE
              )
              return(run_borm_tb(full_plan))
            }
            mostr_abort(e)
          }
        )
        draw_values <- do.call(rbind, draw_res$chunks)
        stats <- summarize_posterior_draw_matrix(
          draw_values,
          posterior_summary = posterior_summary,
          conf_level = conf_level
        )
        point <- cbind(tb_plan$cells, stats)
        if (isTRUE(return_draws)) {
          attr(point, "draws") <- posterior_draw_matrix_to_df(
            draw_values,
            tb_plan$cells,
            draw_indices
          )
        }
        setup$times <- tb_plan$times
        setup$call_args <- sops_call_args(
          tb_plan$times,
          include_re = include_re,
          n_draws = n_draws,
          seed = seed,
          posterior_summary = posterior_summary,
          conf_level = conf_level
        )
        return(list(result = point, setup = setup))
      }

      sops_arr <- tryCatch(
        predict_markov_sops(
          model = model,
          newdata = tb_plan$newdata_u_pred,
          times = tb_plan$times,
          settings = setup$settings
        ),
        mostr_crossed_thresholds = function(e) {
          if (tb_plan$U_base < nrow(setup$baseline_data)) {
            return(predict_markov_sops(
              model = model,
              newdata = setup$newdata_pred,
              times = tb_plan$times,
              settings = setup$settings
            ))
          }
          mostr_abort(e)
        }
      )
      arr4 <- array(sops_arr, dim = c(1L, dim(sops_arr)))
      point <- tb_plan$cells
      point$estimate <- as.numeric(reduce_time_benefit_chunk_matrix(
        arr4,
        tb_plan
      ))
      setup$times <- tb_plan$times
      setup$call_args <- sops_call_args(tb_plan$times)
      return(list(result = point, setup = setup))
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
    return_draws = is_borm_model(model) || isTRUE(return_draws),
    ...
  )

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
    draw_ids <- sort(unique(draws$draw_id))
    draw_rows <- split(
      seq_len(nrow(draws)),
      factor(draws$draw_id, levels = draw_ids)
    )
    draw_reduced <- bind_rows_fill(lapply(
      seq_along(draw_ids),
      function(i) {
        out <- average(draws[draw_rows[[i]], , drop = FALSE], value_col)
        out$draw_id <- draw_ids[i]
        out
      }
    ))
    if (!is.null(time_unit)) {
      draw_reduced$time_unit <- time_unit
    }

    group_cols <- setdiff(names(draw_reduced), c("estimate", "draw_id"))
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

  if (
    !isTRUE(mostr_option("use_r_engine")) &&
      length(group_cols) > 0L &&
      nrow(draws_df) > 0L &&
      can_dedup_df_columns(draws_df, group_cols)
  ) {
    work <- if (isTRUE(keep_na)) {
      draws_df
    } else {
      draws_df[
        stats::complete.cases(draws_df[, group_cols, drop = FALSE]),
        ,
        drop = FALSE
      ]
    }
    if (nrow(work) > 0L) {
      dedup <- dedup_profiles_native(as.list(work[, group_cols, drop = FALSE]))
      n_groups <- length(dedup$first_idx)
      n_d <- dedup$counts[1L]
      if (n_groups > 0L && n_d > 0L && all(dedup$counts == n_d)) {
        ord <- order(dedup$map, method = "radix")
        mat <- matrix(as.double(work$estimate[ord]), nrow = n_d, ncol = n_groups)
        summary_mode <- if (identical(posterior_summary, "median")) 2L else 1L
        stats <- summarize_draw_matrix_native(
          draw_values = mat,
          alpha = alpha,
          is_perc = TRUE,
          summary_mode = summary_mode
        )
        out <- work[dedup$first_idx, group_cols, drop = FALSE]
        out$estimate <- as.numeric(stats$estimate)
        out$conf.low <- as.numeric(stats$conf.low)
        out$conf.high <- as.numeric(stats$conf.high)
        out$std.error <- as.numeric(stats$std.error)
        rownames(out) <- NULL
        return(out)
      }
    }
  }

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

# Whether direct matrix/chunked post-processing is enabled for `model`.
# Respects `options(mostr.use_r_engine = TRUE)` and checks for fitted
# parameters/draws so unit-test stand-in mocks still exercise `sops_impl()` /
# `avg_sops_impl()`.
can_use_matrix_fast_path <- function(model) {
  if (
    isTRUE(mostr_option("use_r_engine")) ||
      !inherits(model, "mostm") ||
      !model_supports_compiled_sops(model)
  ) {
    return(FALSE)
  }
  fit <- sops_model_fit(model)
  if (is_borm_model(model)) {
    bfit <- tryCatch(unwrap_borm_fit(fit), error = function(e) NULL)
    return(is.list(bfit) && is.matrix(bfit$draws) && nrow(bfit$draws) > 0L)
  }
  if (inherits(fit, "orm")) {
    return(!is.null(fit$coefficients) && !is.null(fit$non.slopes))
  }
  if (inherits(fit, "vglm")) {
    return(isS4(fit) && length(methods::slot(fit, "coefficients")) > 0L)
  }
  FALSE
}

# Shared setup for direct average-SOP matrix pathways (`avg_state_time()` and
# linear `avg_comparisons()` for `borm`), mirroring `avg_sops_impl()` checks
# without materializing `[D * G * T * K]` tidy data frames.
prepare_avg_sops_inputs <- function(
  model,
  newdata,
  variables,
  by,
  times,
  settings,
  include_re = FALSE,
  fn = "avg_sops()"
) {
  by <- resolve_sops_output_by(by)
  stop_by_names_set_variable(by, variables, fn)

  data_res <- resolve_markov_source_data(model, newdata, settings)
  newdata_orig <- data_res$source_data
  refit_data <- data_res$refit_data
  newdata_supplied <- data_res$newdata_supplied

  id_var <- markov_require_id_var(model, settings$id_var)
  if (is_borm_model(model) && isTRUE(include_re)) {
    validate_markov_id_var(id_var, newdata_orig, "newdata")
  }
  if (!is.null(refit_data)) {
    validate_markov_id_var(
      id_var,
      refit_data,
      "the refit data stored on the fitted model"
    )
  }
  if (!newdata_supplied) {
    validate_markov_id_var(id_var, newdata_orig, "stored model data")
  }

  missing_vars <- setdiff(names(variables), names(newdata_orig))
  if (length(missing_vars) > 0L) {
    mostr_abort("Variables not in data: ", paste(missing_vars, collapse = ", "))
  }

  baseline_data <- if (newdata_supplied) {
    newdata_orig
  } else {
    resolve_markov_prediction_data(
      newdata_orig,
      id_var = id_var,
      time_var = settings$time_var
    )
  }
  stop_missing_by_values(baseline_data, by, variables)
  baseline_data <- assign_markov_rowid(baseline_data)

  grid <- create_counterfactual_grid(variables)
  newdata_expanded <- create_counterfactual_data(
    baseline_data,
    grid,
    variables,
    by = by
  )
  warn_skipped_sop_visits(
    model,
    newdata_orig,
    times,
    settings,
    newdata_supplied
  )
  if (is.null(settings$y_levels)) {
    stop_no_fitted_states()
  }

  list(
    variables = variables,
    by = by,
    newdata_orig = newdata_orig,
    refit_data = refit_data,
    newdata_supplied = newdata_supplied,
    baseline_data = baseline_data,
    grid = grid,
    newdata_expanded = newdata_expanded
  )
}

# State labels allowed in `state_sets` (fitted states plus any admission-only
# starting states when real-time integration anchors at `baseline_time`),
# matching `summary_state_labels()` without requiring a materialized SOP table.
summary_state_labels_from_inputs <- function(
  settings,
  variables,
  baseline_data,
  time_map,
  baseline_time
) {
  fitted <- as_state_labels(settings$y_levels)
  if (is.null(time_map) || is.null(baseline_time)) {
    return(fitted)
  }
  p_var <- settings$p_var
  sources <- list()
  if (!is.null(p_var) && !is.null(variables) && p_var %in% names(variables)) {
    sources <- c(sources, list(variables[[p_var]]))
  }
  if (
    !is.null(p_var) &&
      !is.null(baseline_data) &&
      p_var %in% names(baseline_data)
  ) {
    sources <- c(sources, list(baseline_data[[p_var]]))
  }
  starts <- unique(unlist(
    lapply(sources, function(col) as_state_labels(col[!is.na(col)])),
    use.names = FALSE
  ))
  extra <- setdiff(starts, fitted)
  if (length(extra) == 0L) {
    return(fitted)
  }
  factor_source <- Filter(is.factor, sources)
  ordering <- if (length(factor_source)) levels(factor_source[[1L]]) else NULL
  insert_states_by_levels(fitted, extra, ordering)
}

# Precompute exact linear interpolation matrices and trapezoidal integration
# weights for real-time summaries (`time_map` with optional `baseline_time` and
# `target_times`). Returns `NULL` on duplicate mapped source times so callers
# fall back cleanly to the tidy interpolation path.
compile_real_time_integration_weights <- function(
  times,
  time_map,
  baseline_time,
  target_times
) {
  n_times <- length(times)
  if (is.null(time_map)) {
    return(list(
      real_time = FALSE,
      w_visit = rep(1, n_times),
      w_baseline = 0,
      follow_up = n_times,
      target_grid = NULL,
      L_visit = NULL,
      l_base = NULL,
      w_target = NULL
    ))
  }

  tm <- standardize_time_map(time_map)
  source_real <- map_sop_time_values(times, tm)
  use_baseline <- !is.null(baseline_time)
  if (use_baseline) {
    if (
      !is.numeric(baseline_time) ||
        length(baseline_time) != 1L ||
        is.na(baseline_time) ||
        !is.finite(baseline_time)
    ) {
      mostr_abort(
        "`baseline_time` must be a single finite numeric value or `NULL`."
      )
    }
    if (baseline_time >= min(source_real)) {
      mostr_abort(
        "`baseline_time` must be earlier than the earliest mapped SOP time."
      )
    }
  }
  if (anyDuplicated(source_real)) {
    return(NULL)
  }

  lower <- if (use_baseline) baseline_time else min(source_real)
  upper <- max(source_real)
  target_grid <- if (is.null(target_times)) {
    sort(unique(c(if (use_baseline) baseline_time else NULL, source_real)))
  } else {
    target_times
  }
  target_grid <- validate_sop_xout(target_grid, lower, upper)
  follow_up <- max(target_grid) - min(target_grid)

  node_times <- c(if (use_baseline) baseline_time else numeric(), source_real)
  ord_nodes <- order(node_times)
  sorted_nodes <- node_times[ord_nodes]
  n_nodes <- length(sorted_nodes)
  n_target <- length(target_grid)

  w_target <- numeric(n_target)
  if (n_target >= 2L) {
    dt <- diff(as.numeric(target_grid))
    w_target[-n_target] <- w_target[-n_target] + 0.5 * dt
    w_target[-1L] <- w_target[-1L] + 0.5 * dt
  }

  if (n_nodes == 1L) {
    L_sorted <- matrix(
      as.numeric(target_grid == sorted_nodes[1L]),
      nrow = 1L,
      ncol = n_target
    )
  } else {
    plan <- compile_linear_interpolation_plan(sorted_nodes, target_grid)
    if (is.null(plan)) {
      return(NULL)
    }
    L_sorted <- matrix(0, nrow = n_nodes, ncol = n_target)
    for (m in seq_len(n_target)) {
      if (isTRUE(plan$in_support[m])) {
        L_sorted[plan$left[m], m] <- L_sorted[plan$left[m], m] +
          (1 - plan$weight[m])
        L_sorted[plan$right[m], m] <- L_sorted[plan$right[m], m] +
          plan$weight[m]
      }
    }
  }

  L_nodes <- matrix(0, nrow = n_nodes, ncol = n_target)
  L_nodes[ord_nodes, ] <- L_sorted
  w_nodes <- as.numeric(L_nodes %*% w_target)

  if (use_baseline) {
    l_base <- L_nodes[1L, ]
    L_visit <- L_nodes[-1L, , drop = FALSE]
    w_baseline <- w_nodes[1L]
    w_visit <- w_nodes[-1L]
  } else {
    l_base <- numeric(n_target)
    L_visit <- L_nodes
    w_baseline <- 0
    w_visit <- w_nodes
  }

  list(
    real_time = TRUE,
    w_visit = w_visit,
    w_baseline = w_baseline,
    follow_up = follow_up,
    target_grid = target_grid,
    L_visit = L_visit,
    l_base = l_base,
    w_target = w_target
  )
}

# Compute `[G x S]` empirical (or counterfactual starting-state) anchor shares
# at `baseline_time` for each average-SOP group and state set.
compute_avg_baseline_anchor_matrix <- function(
  meta,
  state_sets,
  baseline_data,
  variables,
  by,
  p_var
) {
  n_groups <- max(1L, nrow(meta))
  n_sets <- length(state_sets)
  anchor_mat <- matrix(0, nrow = n_groups, ncol = n_sets)
  set_labels <- lapply(state_sets, as_state_labels)

  if (p_var %in% names(meta)) {
    start_g <- as.character(meta[[p_var]])
    for (s in seq_len(n_sets)) {
      anchor_mat[, s] <- as.numeric(start_g %in% set_labels[[s]])
    }
    return(anchor_mat)
  }

  if (!p_var %in% names(baseline_data)) {
    mostr_abort(
      "Previous-state variable `",
      p_var,
      "` not found in baseline data."
    )
  }
  base_df <- add_observed_by_columns(baseline_data, variables, by)
  filter_cols <- intersect(by %||% character(), names(meta))
  if (length(filter_cols) == 0L) {
    if (nrow(base_df) == 0L) {
      mostr_abort(
        "No baseline rows are available for an empirical baseline anchor."
      )
    }
    starts <- as.character(base_df[[p_var]])
    ok <- !is.na(starts)
    denom <- nrow(base_df)
    for (s in seq_len(n_sets)) {
      anchor_mat[, s] <- sum(ok & starts %in% set_labels[[s]]) / denom
    }
    return(anchor_mat)
  }

  for (g in seq_len(n_groups)) {
    keep <- rows_match_values(base_df, meta[g, filter_cols, drop = FALSE])
    base_g <- base_df[keep, , drop = FALSE]
    if (nrow(base_g) == 0L) {
      mostr_abort(
        "No baseline rows are available for an empirical baseline anchor."
      )
    }
    starts <- as.character(base_g[[p_var]])
    ok <- !is.na(starts)
    denom <- nrow(base_g)
    for (s in seq_len(n_sets)) {
      anchor_mat[g, s] <- sum(ok & starts %in% set_labels[[s]]) / denom
    }
  }
  anchor_mat
}

# Unified matrix-level reduction from `predict_avg_sops_draws_matrix()` output
# `[D x (G * T * K)]` (time fastest, state next, group slowest) directly to
# compact reduced draw matrices `[D x n_out]` for `avg_state_time()` and linear
# `avg_comparisons(estimand = "sop" | "time_in_state")`.
#
# Returns `list(draw_values, cells, follow_up)` or `NULL` when an edge case
# requires falling back to the tidy path.
reduce_avg_sops_draw_matrix <- function(
  draw_values,
  group_setup,
  times,
  y_levels,
  baseline_data,
  variables,
  by,
  settings,
  mode = c("avg_state_time", "comparison"),
  estimand = "time_in_state",
  state_sets,
  comparison = "difference",
  time_map = NULL,
  baseline_time = 0,
  target_times = NULL,
  time_unit = NULL
) {
  mode <- match.arg(mode)
  n_draws <- nrow(draw_values)
  n_groups <- group_setup$n_groups
  n_times <- length(times)
  y_labels <- as_state_labels(y_levels)
  n_states <- length(y_labels)
  n_sets <- length(state_sets)
  meta <- group_setup$metadata

  if (ncol(draw_values) != n_groups * n_times * n_states) {
    return(NULL)
  }

  use_real_time <- identical(estimand, "time_in_state") && !is.null(time_map)
  rt <- if (identical(estimand, "time_in_state")) {
    compile_real_time_integration_weights(
      times = times,
      time_map = if (use_real_time) time_map else NULL,
      baseline_time = baseline_time,
      target_times = target_times
    )
  } else {
    list(real_time = FALSE, w_visit = NULL, w_baseline = 0, follow_up = n_times)
  }
  if (is.null(rt)) {
    return(NULL)
  }

  if (identical(mode, "avg_state_time")) {
    # Build `[(T * K) x S]` linear operator and apply in one BLAS dgemm.
    W_tk <- matrix(0, nrow = n_times * n_states, ncol = n_sets)
    for (s in seq_len(n_sets)) {
      k_idx <- which(y_labels %in% as_state_labels(state_sets[[s]]))
      for (k in k_idx) {
        W_tk[(k - 1L) * n_times + seq_len(n_times), s] <- rt$w_visit
      }
    }

    A <- array(draw_values, dim = c(n_draws, n_times * n_states, n_groups))
    M_dg_tk <- matrix(
      aperm(A, c(1L, 3L, 2L)),
      nrow = n_draws * n_groups,
      ncol = n_times * n_states
    )
    M_dg_s <- M_dg_tk %*% W_tk

    group_cols <- names(meta)
    g_ord <- if (length(group_cols) > 0L) {
      do.call(order, lapply(meta[rev(group_cols)], as.factor))
    } else {
      seq_len(n_groups)
    }
    meta_ord <- meta[g_ord, , drop = FALSE]

    if (identical(g_ord, seq_len(n_groups))) {
      reduced <- matrix(M_dg_s, nrow = n_draws, ncol = n_groups * n_sets)
    } else {
      arr_dgs <- array(M_dg_s, dim = c(n_draws, n_groups, n_sets))
      reduced <- matrix(
        arr_dgs[, g_ord, , drop = FALSE],
        nrow = n_draws,
        ncol = n_groups * n_sets
      )
    }

    if (rt$w_baseline != 0) {
      anchor_mat <- compute_avg_baseline_anchor_matrix(
        meta = meta_ord,
        state_sets = state_sets,
        baseline_data = baseline_data,
        variables = variables,
        by = by,
        p_var = settings$p_var
      )
      offset_vec <- as.vector(rt$w_baseline * anchor_mat)
      if (any(offset_vec != 0)) {
        reduced <- reduced + rep(offset_vec, each = n_draws)
      }
    }

    n_out <- n_groups * n_sets
    out_cols <- list(state_set = rep(names(state_sets), each = n_groups))
    for (col in group_cols) {
      v <- meta_ord[[col]]
      out_cols[[col]] <- if (!is.null(dim(v))) {
        v[rep.int(seq_len(n_groups), times = n_sets), , drop = FALSE]
      } else {
        rep(v, times = n_sets)
      }
    }
    if (!is.null(time_unit)) {
      out_cols$time_unit <- rep(time_unit, n_out)
    }
    cells <- structure(
      out_cols,
      class = "data.frame",
      row.names = .set_row_names(n_out)
    )
    return(list(
      draw_values = reduced,
      cells = cells,
      follow_up = rt$follow_up
    ))
  }

  # Linear average comparisons (`estimand = "sop"` or `"time_in_state"`).
  varname <- names(variables)[1L]
  values <- variables[[1L]]
  ref <- values[1L]
  levels <- values[-1L]
  n_levels <- length(levels)
  by_cols <- intersect(by %||% character(), names(meta))

  # Align every `(by_stratum, var_level)` to its group index `1..n_groups`.
  if (length(by_cols) == 0L) {
    by_meta <- data.frame(.dummy = 1L)[, FALSE, drop = FALSE]
    n_by <- 1L
    var_chr <- as.character(meta[[varname]])
    g_ref <- match(as.character(ref), var_chr)
    g_hi <- matrix(match(as.character(levels), var_chr), nrow = 1L)
  } else {
    by_df <- meta[, by_cols, drop = FALSE]
    by_key <- do.call(paste, c(lapply(by_df, as.character), sep = "\r"))
    u_by_idx <- which(!duplicated(by_key))
    by_meta <- by_df[u_by_idx, , drop = FALSE]
    by_ord <- do.call(order, lapply(by_meta[rev(by_cols)], as.factor))
    by_meta <- by_meta[by_ord, , drop = FALSE]
    rownames(by_meta) <- NULL
    n_by <- nrow(by_meta)
    ordered_by_key <- do.call(
      paste,
      c(lapply(by_meta, as.character), sep = "\r")
    )
    meta_full_key <- paste(as.character(meta[[varname]]), by_key, sep = "\r")
    g_ref <- match(paste(as.character(ref), ordered_by_key, sep = "\r"), meta_full_key)
    g_hi <- matrix(NA_integer_, nrow = n_by, ncol = n_levels)
    for (li in seq_len(n_levels)) {
      g_hi[, li] <- match(
        paste(as.character(levels[li]), ordered_by_key, sep = "\r"),
        meta_full_key
      )
    }
  }
  if (anyNA(g_ref) || anyNA(g_hi)) {
    return(NULL)
  }

  if (identical(estimand, "sop")) {
    W_ks <- matrix(0, nrow = n_states, ncol = n_sets)
    for (s in seq_len(n_sets)) {
      k_idx <- which(y_labels %in% as_state_labels(state_sets[[s]]))
      W_ks[k_idx, s] <- 1
    }
    arr_dtkg <- array(draw_values, dim = c(n_draws, n_times, n_states, n_groups))
    M_dtg_k <- matrix(
      aperm(arr_dtkg, c(1L, 2L, 4L, 3L)),
      nrow = n_draws * n_times * n_groups,
      ncol = n_states
    )
    arr_dtgs <- array(M_dtg_k %*% W_ks, dim = c(n_draws, n_times, n_groups, n_sets))
    t_ord <- order(as.factor(times))
    times_ord <- times[t_ord]

    block_size <- n_times * n_by
    n_out <- n_sets * n_levels * block_size
    reduced <- matrix(NA_real_, nrow = n_draws, ncol = n_out)
    cursor <- 1L
    for (s in seq_len(n_sets)) {
      lo_mat <- matrix(
        arr_dtgs[, t_ord, g_ref, s, drop = FALSE],
        nrow = n_draws,
        ncol = block_size
      )
      for (li in seq_len(n_levels)) {
        hi_mat <- matrix(
          arr_dtgs[, t_ord, g_hi[, li], s, drop = FALSE],
          nrow = n_draws,
          ncol = block_size
        )
        reduced[, cursor:(cursor + block_size - 1L)] <- comparison_value(
          hi = hi_mat,
          lo = lo_mat,
          comparison = comparison
        )
        cursor <- cursor + block_size
      }
    }

    n_per_set <- n_levels * block_size
    contrast_labels <- vapply(
      levels,
      function(lv) comparison_contrast_label(lv, ref, comparison),
      character(1)
    )
    out_cols <- list(
      estimand = rep("sop", n_out),
      time = rep(times_ord, times = n_by * n_levels * n_sets),
      state_set = rep(names(state_sets), each = n_per_set),
      term = rep(varname, n_out),
      reference_level = rep(ref, n_out),
      comparison_level = rep(
        rep(levels, each = block_size),
        times = n_sets
      ),
      contrast = rep(
        rep(contrast_labels, each = block_size),
        times = n_sets
      ),
      comparison = rep(comparison, n_out)
    )
    by_idx <- rep(
      rep(seq_len(n_by), each = n_times),
      times = n_levels * n_sets
    )
    for (col in by_cols) {
      v <- by_meta[[col]]
      out_cols[[col]] <- if (!is.null(dim(v))) {
        v[by_idx, , drop = FALSE]
      } else {
        v[by_idx]
      }
    }
    if (!is.null(time_unit)) {
      out_cols$time_unit <- rep(time_unit, n_out)
    }
    cells <- structure(
      out_cols,
      class = "data.frame",
      row.names = .set_row_names(n_out)
    )
    cells <- restore_observed_by_names(cells, variables)
    return(list(draw_values = reduced, cells = cells, follow_up = rt$follow_up))
  }

  # `estimand == "time_in_state"`
  W_tk <- matrix(0, nrow = n_times * n_states, ncol = n_sets)
  for (s in seq_len(n_sets)) {
    k_idx <- which(y_labels %in% as_state_labels(state_sets[[s]]))
    for (k in k_idx) {
      W_tk[(k - 1L) * n_times + seq_len(n_times), s] <- rt$w_visit
    }
  }
  A <- array(draw_values, dim = c(n_draws, n_times * n_states, n_groups))
  M_dg_tk <- matrix(
    aperm(A, c(1L, 3L, 2L)),
    nrow = n_draws * n_groups,
    ncol = n_times * n_states
  )
  arr_dgs <- array(M_dg_tk %*% W_tk, dim = c(n_draws, n_groups, n_sets))

  if (rt$w_baseline != 0) {
    anchor_mat <- compute_avg_baseline_anchor_matrix(
      meta = meta,
      state_sets = state_sets,
      baseline_data = baseline_data,
      variables = variables,
      by = by,
      p_var = settings$p_var
    )
    offset_gs <- rt$w_baseline * anchor_mat
    if (any(offset_gs != 0)) {
      arr_dgs <- arr_dgs + rep(as.vector(offset_gs), each = n_draws)
    }
  }

  n_out <- n_sets * n_levels * n_by
  reduced <- matrix(NA_real_, nrow = n_draws, ncol = n_out)
  cursor <- 1L
  for (s in seq_len(n_sets)) {
    lo_mat <- matrix(arr_dgs[, g_ref, s, drop = FALSE], nrow = n_draws, ncol = n_by)
    for (li in seq_len(n_levels)) {
      hi_mat <- matrix(
        arr_dgs[, g_hi[, li], s, drop = FALSE],
        nrow = n_draws,
        ncol = n_by
      )
      reduced[, cursor:(cursor + n_by - 1L)] <- comparison_value(
        hi = hi_mat,
        lo = lo_mat,
        comparison = comparison
      )
      cursor <- cursor + n_by
    }
  }

  contrast_labels <- vapply(
    levels,
    function(lv) comparison_contrast_label(lv, ref, comparison),
    character(1)
  )
  out_cols <- list(
    estimand = rep("time_in_state", n_out),
    state_set = rep(names(state_sets), each = n_levels * n_by),
    term = rep(varname, n_out),
    reference_level = rep(ref, n_out),
    comparison_level = rep(rep(levels, each = n_by), times = n_sets),
    contrast = rep(rep(contrast_labels, each = n_by), times = n_sets),
    comparison = rep(comparison, n_out)
  )
  by_idx <- rep(seq_len(n_by), times = n_levels * n_sets)
  for (col in by_cols) {
    v <- by_meta[[col]]
    out_cols[[col]] <- if (!is.null(dim(v))) {
      v[by_idx, , drop = FALSE]
    } else {
      v[by_idx]
    }
  }
  if (!is.null(time_unit)) {
    out_cols$time_unit <- rep(time_unit, n_out)
  }
  cells <- structure(
    out_cols,
    class = "data.frame",
    row.names = .set_row_names(n_out)
  )
  cells <- restore_observed_by_names(cells, variables)
  list(draw_values = reduced, cells = cells, follow_up = rt$follow_up)
}

# Precomputed averaging weight matrix `[U_base x n_by]` for a `time_benefit`
# plan under optional per-participant `weights` (e.g. FWB draw weights).
time_benefit_weight_matrix <- function(tb_plan, weights = NULL) {
  if (is.null(weights)) {
    return(tb_plan$W_by)
  }
  weights <- validate_sops_weights(weights, length(tb_plan$base_map))
  u_w <- if (tb_plan$U_base == length(weights)) {
    as.double(weights)
  } else {
    as.numeric(rowsum(as.double(weights), tb_plan$base_map, reorder = TRUE)[, 1L])
  }
  if (tb_plan$n_by == 1L) {
    total <- sum(u_w)
    if (!is.finite(total) || total <= 0) {
      mostr_abort("Baseline weights must have a positive finite sum.")
    }
    return(matrix(u_w / total, nrow = tb_plan$U_base, ncol = 1L))
  }
  by_totals <- as.numeric(rowsum(u_w, tb_plan$u_by, reorder = TRUE)[, 1L])
  if (any(!is.finite(by_totals)) || any(by_totals <= 0)) {
    mostr_abort("Baseline weights within a `by` group must have a positive finite sum.")
  }
  W_by <- matrix(0, nrow = tb_plan$U_base, ncol = tb_plan$n_by)
  W_by[cbind(seq_len(tb_plan$U_base), tb_plan$u_by)] <- u_w / by_totals[tb_plan$u_by]
  W_by
}

# Precompute deduplicated baseline profiles, `by` averaging weights, real-time
# interpolation plan, and output cell metadata for vectorized `time_benefit`
# reduction across point, MVN, `borm`, and bootstrap/FWB pathways.
# Returns `NULL` on duplicate mapped source times or missing anchor states.
build_time_benefit_plan <- function(
  model,
  setup,
  comparison,
  time_map = NULL,
  baseline_time = 0,
  target_times = NULL,
  time_unit = NULL,
  include_re = FALSE,
  deduplicate_baseline = TRUE
) {
  resolved_times <- resolve_sop_times(
    model,
    setup$newdata_pred,
    setup$times,
    setup$settings$time_var,
    default = "unique"
  )$times
  rt <- compile_real_time_integration_weights(
    times = resolved_times,
    time_map = time_map,
    baseline_time = baseline_time,
    target_times = target_times
  )
  if (is.null(rt)) {
    return(NULL)
  }

  baseline <- setup$baseline_data
  by <- setup$by
  dedup <- if (
    isTRUE(deduplicate_baseline) && !isTRUE(mostr_option("use_r_engine"))
  ) {
    deduplicate_sop_profiles(
      model = model,
      data = baseline,
      settings = setup$settings,
      extra_keep_cols = by %||% character(),
      exclude_cols = setdiff(names(setup$variables), by %||% character()),
      include_re = is_borm_model(model) && isTRUE(include_re)
    )
  } else {
    NULL
  }

  if (!is.null(dedup) && dedup$n_unique < nrow(baseline)) {
    baseline_u <- baseline[dedup$first_idx, , drop = FALSE]
    U_base <- dedup$n_unique
    base_map <- dedup$map
    base_counts <- dedup$counts
    newdata_u_pred <- create_counterfactual_data(
      baseline_u,
      setup$grid,
      setup$variables
    )
  } else {
    baseline_u <- baseline
    U_base <- nrow(baseline_u)
    base_map <- seq_len(U_base)
    base_counts <- rep.int(1L, U_base)
    newdata_u_pred <- setup$newdata_pred
  }

  if (is.null(by)) {
    by_meta <- data.frame(.dummy = 1L)[, FALSE, drop = FALSE]
    n_by <- 1L
    u_by <- rep.int(1L, U_base)
    W_by <- matrix(
      as.double(base_counts) / sum(base_counts),
      nrow = U_base,
      ncol = 1L
    )
  } else {
    by_df <- baseline_u[, by, drop = FALSE]
    by_key <- do.call(paste, c(lapply(by_df, as.character), sep = "\r"))
    u_idx <- which(!duplicated(by_key))
    by_meta <- by_df[u_idx, , drop = FALSE]
    by_ord <- do.call(order, lapply(by_meta[rev(by)], as.factor))
    by_meta <- by_meta[by_ord, , drop = FALSE]
    rownames(by_meta) <- NULL
    n_by <- nrow(by_meta)
    ordered_by_key <- do.call(
      paste,
      c(lapply(by_meta, as.character), sep = "\r")
    )
    u_by <- match(by_key, ordered_by_key)
    by_totals <- as.numeric(rowsum(as.double(base_counts), u_by, reorder = TRUE)[, 1L])
    W_by <- matrix(0, nrow = U_base, ncol = n_by)
    W_by[cbind(seq_len(U_base), u_by)] <- as.double(base_counts) / by_totals[u_by]
  }

  y_labels <- as_state_labels(setup$settings$y_levels)
  n_all_states <- length(y_labels)
  fitted_pos <- seq_len(n_all_states)
  start_idx <- NULL
  if (isTRUE(rt$real_time) && !is.null(baseline_time)) {
    p_var <- setup$settings$p_var
    if (!p_var %in% names(newdata_u_pred)) {
      return(NULL)
    }
    anchor_states <- summary_state_labels_from_inputs(
      setup$settings,
      setup$variables,
      baseline_u,
      time_map,
      baseline_time
    )
    n_all_states <- length(anchor_states)
    fitted_pos <- match(y_labels, anchor_states)
    start_idx <- matrix(
      match(as_state_labels(newdata_u_pred[[p_var]]), anchor_states),
      nrow = U_base,
      ncol = setup$n_cf
    )
    if (anyNA(start_idx)) {
      return(NULL)
    }
  }

  varname <- names(setup$variables)[1L]
  values <- setup$variables[[1L]]
  ref <- values[1L]
  levels <- values[-1L]
  n_levels <- length(levels)
  n_out <- n_levels * n_by
  contrast_labels <- vapply(
    levels,
    function(lv) comparison_contrast_label(lv, ref, comparison),
    character(1)
  )
  out_cols <- list(
    estimand = rep("time_benefit", n_out),
    term = rep(varname, n_out),
    reference_level = rep(ref, n_out),
    comparison_level = rep(levels, each = n_by),
    contrast = rep(contrast_labels, each = n_by),
    comparison = rep(comparison, n_out)
  )
  if (!is.null(by)) {
    by_idx <- rep(seq_len(n_by), times = n_levels)
    for (col in by) {
      v <- by_meta[[col]]
      out_cols[[col]] <- if (!is.null(dim(v))) {
        v[by_idx, , drop = FALSE]
      } else {
        v[by_idx]
      }
    }
  }
  if (!is.null(time_unit)) {
    out_cols$time_unit <- rep(time_unit, n_out)
  }
  cells <- structure(
    out_cols,
    class = "data.frame",
    row.names = .set_row_names(n_out)
  )

  list(
    times = resolved_times,
    rt = rt,
    U_base = U_base,
    n_cf = setup$n_cf,
    n_levels = n_levels,
    base_map = base_map,
    u_by = u_by,
    n_by = n_by,
    W_by = W_by,
    newdata_u_pred = newdata_u_pred,
    fitted_pos = fitted_pos,
    n_all_states = n_all_states,
    start_idx = start_idx,
    cells = cells
  )
}

# Linearly interpolate one scenario's 4D SOP slice `[B, U, T, K]` (plus
# starting-state anchor at `baseline_time`, including baseline-only states) to
# `[B * U * T_target, K_all]` on `rt$target_grid`.
interpolate_scenario_sops_4d <- function(
  arr_b_u_t_k,
  rt,
  start_idx_sc,
  fitted_pos,
  n_all_states
) {
  dims <- dim(arr_b_u_t_k)
  B <- dims[1L]
  U <- dims[2L]
  T_n <- dims[3L]
  K <- dims[4L]
  T_target <- length(rt$target_grid)
  n_bu <- B * U

  out <- matrix(0, nrow = n_bu * T_target, ncol = n_all_states)
  for (k_fit in seq_len(K)) {
    P_k <- matrix(arr_b_u_t_k[, , , k_fit], nrow = n_bu, ncol = T_n)
    out[, fitted_pos[k_fit]] <- as.vector(P_k %*% rt$L_visit)
  }

  if (!is.null(start_idx_sc) && any(rt$l_base != 0)) {
    for (k0 in unique(start_idx_sc)) {
      idx_u <- which(start_idx_sc == k0)
      col_arr <- array(out[, k0], dim = c(B, U, T_target))
      col_arr[, idx_u, ] <- col_arr[, idx_u, ] +
        rep(rt$l_base, each = B * length(idx_u))
      out[, k0] <- as.vector(col_arr)
    }
  }
  out
}

# Vectorized per-profile `time_benefit` reduction for a 4D draw chunk
# `[B, U * n_cf, T, K]` (profile `u` fastest, scenario `sc` slowest).
# Returns `[B x (U * (n_cf - 1))]` (profile fastest, comparison level slowest).
reduce_time_benefit_profile_matrix <- function(
  arr4,
  U_base,
  n_cf,
  rt,
  start_idx = NULL,
  fitted_pos = NULL,
  n_all_states = NULL
) {
  dims <- dim(arr4)
  B <- dims[1L]
  T_n <- dims[3L]
  K <- dims[4L]
  arr5 <- arr4
  dim(arr5) <- c(B, U_base, n_cf, T_n, K)
  n_levels <- n_cf - 1L
  out <- matrix(NA_real_, nrow = B, ncol = U_base * n_levels)

  if (!isTRUE(rt$real_time)) {
    R_mat <- matrix(
      arr5[, , 1L, , , drop = FALSE],
      nrow = B * U_base * T_n,
      ncol = K
    )
    for (li in seq_len(n_levels)) {
      C_mat <- matrix(
        arr5[, , li + 1L, , , drop = FALSE],
        nrow = B * U_base * T_n,
        ncol = K
      )
      b_vec <- ordinal_pairwise_benefit(R_mat, C_mat)
      tot <- rowSums(matrix(b_vec, nrow = B * U_base, ncol = T_n), na.rm = TRUE)
      out[, ((li - 1L) * U_base + 1L):(li * U_base)] <- matrix(
        tot,
        nrow = B,
        ncol = U_base
      )
    }
    return(out)
  }

  T_target <- length(rt$target_grid)
  R_arr <- array(arr5[, , 1L, , , drop = FALSE], dim = c(B, U_base, T_n, K))
  R_interp <- interpolate_scenario_sops_4d(
    R_arr,
    rt = rt,
    start_idx_sc = if (!is.null(start_idx)) start_idx[, 1L] else NULL,
    fitted_pos = fitted_pos,
    n_all_states = n_all_states
  )
  for (li in seq_len(n_levels)) {
    C_arr <- array(
      arr5[, , li + 1L, , , drop = FALSE],
      dim = c(B, U_base, T_n, K)
    )
    C_interp <- interpolate_scenario_sops_4d(
      C_arr,
      rt = rt,
      start_idx_sc = if (!is.null(start_idx)) start_idx[, li + 1L] else NULL,
      fitted_pos = fitted_pos,
      n_all_states = n_all_states
    )
    b_vec <- ordinal_pairwise_benefit(R_interp, C_interp)
    tot <- as.numeric(
      matrix(b_vec, nrow = B * U_base, ncol = T_target) %*% rt$w_target
    )
    out[, ((li - 1L) * U_base + 1L):(li * U_base)] <- matrix(
      tot,
      nrow = B,
      ncol = U_base
    )
  }
  out
}

# Chunk reducer for `avg_comparisons(estimand = "time_benefit")`: reduces
# `[B, U_base * n_cf, T, K]` directly to `[B x (n_by * n_levels)]`.
reduce_time_benefit_chunk_matrix <- function(arr4, tb_plan, weights = NULL) {
  B <- dim(arr4)[1L]
  prof_mat <- reduce_time_benefit_profile_matrix(
    arr4 = arr4,
    U_base = tb_plan$U_base,
    n_cf = tb_plan$n_cf,
    rt = tb_plan$rt,
    start_idx = tb_plan$start_idx,
    fitted_pos = tb_plan$fitted_pos,
    n_all_states = tb_plan$n_all_states
  )
  W_by <- time_benefit_weight_matrix(tb_plan, weights)
  n_levels <- tb_plan$n_levels
  n_by <- tb_plan$n_by
  U_base <- tb_plan$U_base
  out <- matrix(NA_real_, nrow = B, ncol = n_levels * n_by)
  for (li in seq_len(n_levels)) {
    blk <- prof_mat[, ((li - 1L) * U_base + 1L):(li * U_base), drop = FALSE]
    out[, ((li - 1L) * n_by + 1L):(li * n_by)] <- blk %*% W_by
  }
  out
}

# Precomputed vectorized reduction plan for per-profile `state_time()` and
# `comparisons()` (`borm`, MVN, and FWB), eliminating per-draw tidy data frame
# construction and `interpolate_sops()`. Returns `NULL` on duplicate mapped
# source times so callers fall back cleanly.
build_profile_matrix_plan <- function(kind, setup, args, resolved_times) {
  n_each <- as.integer(setup$n_each)
  n_cf <- as.integer(setup$n_cf)
  n_pred <- n_each * n_cf
  y_labels <- as_state_labels(setup$settings$y_levels)
  n_states <- length(y_labels)
  n_times <- length(resolved_times)

  estimand <- if (identical(kind, "time")) "time_in_state" else args$estimand
  use_real_time <- !is.null(args$time_map) &&
    !(identical(kind, "comparison") && identical(estimand, "sop"))
  rt <- if (use_real_time) {
    compile_real_time_integration_weights(
      times = resolved_times,
      time_map = args$time_map,
      baseline_time = args$baseline_time,
      target_times = args$target_times
    )
  } else {
    list(
      real_time = FALSE,
      w_visit = rep(1, n_times),
      w_baseline = 0,
      follow_up = n_times
    )
  }
  if (is.null(rt)) {
    return(NULL)
  }

  if (identical(kind, "time")) {
    state_sets <- args$state_sets
    n_sets <- length(state_sets)
    W_tk <- matrix(0, nrow = n_times * n_states, ncol = n_sets)
    for (s in seq_len(n_sets)) {
      k_idx <- which(y_labels %in% as_state_labels(state_sets[[s]]))
      for (k in k_idx) {
        W_tk[(k - 1L) * n_times + seq_len(n_times), s] <- rt$w_visit
      }
    }
    baseline_offset <- NULL
    if (rt$w_baseline != 0) {
      p_var <- setup$settings$p_var
      if (!p_var %in% names(setup$newdata_pred)) {
        return(NULL)
      }
      starts <- as_state_labels(setup$newdata_pred[[p_var]])
      anchor_rs <- matrix(0, nrow = n_pred, ncol = n_sets)
      for (s in seq_len(n_sets)) {
        anchor_rs[, s] <- as.numeric(starts %in% as_state_labels(state_sets[[s]]))
      }
      baseline_offset <- as.vector(rt$w_baseline * anchor_rs)
    }

    n_out <- n_pred * n_sets
    out_cols <- list(rowid = rep(seq_len(n_pred), times = n_sets))
    if (length(setup$variables) > 0L) {
      out_cols$rowidcf <- rep(
        rep(seq_len(n_each), times = n_cf),
        times = n_sets
      )
    }
    out_cols$state_set <- rep(names(state_sets), each = n_pred)
    if (!is.null(args$time_unit)) {
      out_cols$time_unit <- rep(args$time_unit, n_out)
    }
    cells <- structure(
      out_cols,
      class = "data.frame",
      row.names = .set_row_names(n_out)
    )
    return(list(
      kind = "time",
      estimand = "time_in_state",
      n_each = n_each,
      n_cf = n_cf,
      n_times = n_times,
      n_states = n_states,
      n_sets = n_sets,
      W_tk = W_tk,
      baseline_offset = baseline_offset,
      cells = cells,
      times = resolved_times
    ))
  }

  varname <- names(setup$variables)[1L]
  values <- setup$variables[[1L]]
  ref <- values[1L]
  levels <- values[-1L]
  n_levels <- length(levels)
  contrast_labels <- vapply(
    levels,
    function(lv) comparison_contrast_label(lv, ref, args$comparison),
    character(1)
  )

  if (identical(estimand, "time_benefit")) {
    n_all_states <- n_states
    fitted_pos <- seq_len(n_states)
    start_idx <- NULL
    if (isTRUE(rt$real_time) && !is.null(args$baseline_time)) {
      p_var <- setup$settings$p_var
      if (!p_var %in% names(setup$newdata_pred)) {
        return(NULL)
      }
      anchor_states <- summary_state_labels_from_inputs(
        setup$settings,
        setup$variables,
        setup$baseline_data,
        args$time_map,
        args$baseline_time
      )
      n_all_states <- length(anchor_states)
      fitted_pos <- match(y_labels, anchor_states)
      start_idx <- matrix(
        match(as_state_labels(setup$newdata_pred[[p_var]]), anchor_states),
        nrow = n_each,
        ncol = n_cf
      )
      if (anyNA(start_idx)) {
        return(NULL)
      }
    }
    n_out <- n_each * n_levels
    out_cols <- list(
      rowid = rep(seq_len(n_each), times = n_levels),
      estimand = rep("time_benefit", n_out),
      term = rep(varname, n_out),
      reference_level = rep(ref, n_out),
      comparison_level = rep(levels, each = n_each),
      contrast = rep(contrast_labels, each = n_each),
      comparison = rep(args$comparison, n_out)
    )
    if (!is.null(args$time_unit)) {
      out_cols$time_unit <- rep(args$time_unit, n_out)
    }
    cells <- structure(
      out_cols,
      class = "data.frame",
      row.names = .set_row_names(n_out)
    )
    return(list(
      kind = "comparison",
      estimand = "time_benefit",
      comparison = args$comparison,
      n_each = n_each,
      n_cf = n_cf,
      n_levels = n_levels,
      n_times = n_times,
      n_states = n_states,
      rt = rt,
      fitted_pos = fitted_pos,
      n_all_states = n_all_states,
      start_idx = start_idx,
      cells = cells,
      times = resolved_times
    ))
  }

  state_sets <- args$state_sets
  n_sets <- length(state_sets)

  if (identical(estimand, "sop")) {
    W_ks <- matrix(0, nrow = n_states, ncol = n_sets)
    for (s in seq_len(n_sets)) {
      k_idx <- which(y_labels %in% as_state_labels(state_sets[[s]]))
      W_ks[k_idx, s] <- 1
    }
    block_size <- n_each * n_times
    n_out <- block_size * n_levels * n_sets
    out_cols <- list(
      rowid = rep(seq_len(n_each), times = n_times * n_levels * n_sets),
      estimand = rep("sop", n_out),
      time = rep(rep(resolved_times, each = n_each), times = n_levels * n_sets),
      state_set = rep(names(state_sets), each = block_size * n_levels),
      term = rep(varname, n_out),
      reference_level = rep(ref, n_out),
      comparison_level = rep(rep(levels, each = block_size), times = n_sets),
      contrast = rep(rep(contrast_labels, each = block_size), times = n_sets),
      comparison = rep(args$comparison, n_out)
    )
    if (!is.null(args$time_unit)) {
      out_cols$time_unit <- rep(args$time_unit, n_out)
    }
    cells <- structure(
      out_cols,
      class = "data.frame",
      row.names = .set_row_names(n_out)
    )
    return(list(
      kind = "comparison",
      estimand = "sop",
      comparison = args$comparison,
      n_each = n_each,
      n_cf = n_cf,
      n_levels = n_levels,
      n_times = n_times,
      n_states = n_states,
      n_sets = n_sets,
      W_ks = W_ks,
      cells = cells,
      times = resolved_times
    ))
  }

  # `kind == "comparison"`, `estimand == "time_in_state"`
  W_tk <- matrix(0, nrow = n_times * n_states, ncol = n_sets)
  for (s in seq_len(n_sets)) {
    k_idx <- which(y_labels %in% as_state_labels(state_sets[[s]]))
    for (k in k_idx) {
      W_tk[(k - 1L) * n_times + seq_len(n_times), s] <- rt$w_visit
    }
  }
  baseline_offset <- NULL
  if (rt$w_baseline != 0) {
    p_var <- setup$settings$p_var
    if (!p_var %in% names(setup$newdata_pred)) {
      return(NULL)
    }
    starts <- as_state_labels(setup$newdata_pred[[p_var]])
    anchor_rs <- matrix(0, nrow = n_pred, ncol = n_sets)
    for (s in seq_len(n_sets)) {
      anchor_rs[, s] <- as.numeric(starts %in% as_state_labels(state_sets[[s]]))
    }
    baseline_offset <- array(
      rt$w_baseline * anchor_rs,
      dim = c(n_each, n_cf, n_sets)
    )
  }
  n_out <- n_each * n_levels * n_sets
  out_cols <- list(
    rowid = rep(seq_len(n_each), times = n_levels * n_sets),
    estimand = rep("time_in_state", n_out),
    state_set = rep(names(state_sets), each = n_each * n_levels),
    term = rep(varname, n_out),
    reference_level = rep(ref, n_out),
    comparison_level = rep(rep(levels, each = n_each), times = n_sets),
    contrast = rep(rep(contrast_labels, each = n_each), times = n_sets),
    comparison = rep(args$comparison, n_out)
  )
  if (!is.null(args$time_unit)) {
    out_cols$time_unit <- rep(args$time_unit, n_out)
  }
  cells <- structure(
    out_cols,
    class = "data.frame",
    row.names = .set_row_names(n_out)
  )
  list(
    kind = "comparison",
    estimand = "time_in_state",
    comparison = args$comparison,
    n_each = n_each,
    n_cf = n_cf,
    n_levels = n_levels,
    n_times = n_times,
    n_states = n_states,
    n_sets = n_sets,
    W_tk = W_tk,
    baseline_offset = baseline_offset,
    cells = cells,
    times = resolved_times
  )
}

# Vectorized 4D draw-chunk reducer `[B, n_each * n_cf, T, K]` -> `[B x n_out]`
# for `state_time()` and `comparisons()`.
reduce_profile_sops_draw_array <- function(arr4, plan) {
  dims <- dim(arr4)
  B <- dims[1L]
  n_pred <- dims[2L]
  n_times <- dims[3L]
  n_states <- dims[4L]

  if (identical(plan$kind, "time")) {
    M <- matrix(arr4, nrow = B * n_pred, ncol = n_times * n_states) %*% plan$W_tk
    out <- matrix(M, nrow = B, ncol = n_pred * plan$n_sets)
    if (!is.null(plan$baseline_offset) && any(plan$baseline_offset != 0)) {
      out <- out + rep(plan$baseline_offset, each = B)
    }
    return(out)
  }

  if (identical(plan$estimand, "time_benefit")) {
    return(reduce_time_benefit_profile_matrix(
      arr4 = arr4,
      U_base = plan$n_each,
      n_cf = plan$n_cf,
      rt = plan$rt,
      start_idx = plan$start_idx,
      fitted_pos = plan$fitted_pos,
      n_all_states = plan$n_all_states
    ))
  }

  n_each <- plan$n_each
  n_cf <- plan$n_cf
  n_levels <- plan$n_levels
  n_sets <- plan$n_sets

  if (identical(plan$estimand, "sop")) {
    occ <- matrix(arr4, nrow = B * n_pred * n_times, ncol = n_states) %*%
      plan$W_ks
    arr_occ <- array(occ, dim = c(B, n_each, n_cf, n_times, n_sets))
    block_size <- n_each * n_times
    out <- matrix(NA_real_, nrow = B, ncol = block_size * n_levels * n_sets)
    cursor <- 1L
    for (s in seq_len(n_sets)) {
      lo_mat <- matrix(
        arr_occ[, , 1L, , s, drop = FALSE],
        nrow = B,
        ncol = block_size
      )
      for (li in seq_len(n_levels)) {
        hi_mat <- matrix(
          arr_occ[, , li + 1L, , s, drop = FALSE],
          nrow = B,
          ncol = block_size
        )
        out[, cursor:(cursor + block_size - 1L)] <- comparison_value(
          hi = hi_mat,
          lo = lo_mat,
          comparison = plan$comparison
        )
        cursor <- cursor + block_size
      }
    }
    return(out)
  }

  # `kind == "comparison"`, `estimand == "time_in_state"`
  M <- matrix(arr4, nrow = B * n_pred, ncol = n_times * n_states) %*% plan$W_tk
  arr_tot <- array(M, dim = c(B, n_each, n_cf, n_sets))
  if (!is.null(plan$baseline_offset) && any(plan$baseline_offset != 0)) {
    arr_tot <- arr_tot + rep(as.vector(plan$baseline_offset), each = B)
  }
  out <- matrix(NA_real_, nrow = B, ncol = n_each * n_levels * n_sets)
  cursor <- 1L
  for (s in seq_len(n_sets)) {
    lo_mat <- matrix(arr_tot[, , 1L, s, drop = FALSE], nrow = B, ncol = n_each)
    for (li in seq_len(n_levels)) {
      hi_mat <- matrix(
        arr_tot[, , li + 1L, s, drop = FALSE],
        nrow = B,
        ncol = n_each
      )
      out[, cursor:(cursor + n_each - 1L)] <- comparison_value(
        hi = hi_mat,
        lo = lo_mat,
        comparison = plan$comparison
      )
      cursor <- cursor + n_each
    }
  }
  out
}
