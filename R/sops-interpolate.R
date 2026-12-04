# SOP interpolation helpers.

standardize_time_map <- function(time_map) {
  if (is.null(time_map)) {
    mostr_abort("`time_map` must be supplied.")
  }

  if (is.data.frame(time_map)) {
    if (all(c("visit", "real_time") %in% names(time_map))) {
      visit <- time_map$visit
      real_time <- time_map$real_time
    } else if (all(c("visit", "time") %in% names(time_map))) {
      visit <- time_map$visit
      real_time <- time_map$time
    } else if (ncol(time_map) >= 2) {
      visit <- time_map[[1]]
      real_time <- time_map[[2]]
    } else {
      mostr_abort("`time_map` data frames must have at least two columns.")
    }
  } else if (is.atomic(time_map) && !is.null(names(time_map))) {
    visit <- names(time_map)
    real_time <- time_map
  } else {
    mostr_abort(
      "`time_map` must be a named numeric vector or a data frame with ",
      "visit and real-time columns."
    )
  }

  real_time <- suppressWarnings(as.numeric(real_time))
  visit <- as.character(visit)
  bad <- is.na(visit) |
    !nzchar(visit) |
    is.na(real_time) |
    !is.finite(real_time)
  if (any(bad)) {
    mostr_abort("`time_map` contains missing or non-finite visit/time values.")
  }
  if (anyDuplicated(visit)) {
    dup <- unique(visit[duplicated(visit)])
    mostr_abort(
      "`time_map` contains duplicate visit entries: ",
      paste(dup, collapse = ", ")
    )
  }

  data.frame(visit = visit, real_time = real_time, stringsAsFactors = FALSE)
}

map_sop_time_values <- function(times, time_map) {
  labels <- as.character(times)
  idx <- match(labels, time_map$visit)
  if (anyNA(idx)) {
    missing <- unique(labels[is.na(idx)])
    mostr_abort(
      "`time_map` is missing entries for visit value(s): ",
      paste(missing, collapse = ", ")
    )
  }
  time_map$real_time[idx]
}

validate_sop_xout <- function(target_times, lower, upper) {
  if (
    !is.numeric(target_times) ||
      anyNA(target_times) ||
      any(!is.finite(target_times))
  ) {
    mostr_abort("`target_times` must be a finite numeric vector.")
  }
  if (any(target_times < lower | target_times > upper)) {
    mostr_abort(
      "`target_times` must stay within the supported time range [",
      lower,
      ", ",
      upper,
      "]."
    )
  }
  sort(unique(target_times))
}

sop_measure_cols <- function(x) {
  intersect(
    c("estimate", "conf.low", "conf.high", "std.error", "draw"),
    names(x)
  )
}

# The test columns that `inferences(null = )` adds. They describe a row's
# estimate, so summaries must neither group by them nor carry them unchanged.
sop_test_cols <- function(x) {
  intersect(c("statistic", "p.value", "s.value"), names(x))
}

# A factor with one level per combination of `cols`. By default, a row with a
# missing value in any of `cols` gets a missing key, so `split()` drops it.
# With `keep_na = TRUE`, a missing value is an ordinary value: rows sharing it
# form their own group, after the groups with observed values. The summaries
# of SOP tables use this, because their grouping columns include every
# profile column, such as a note that the model does not use.
split_key <- function(data, cols, keep_na = FALSE) {
  if (length(cols) == 0) {
    return(rep("all", nrow(data)))
  }
  columns <- data[, cols, drop = FALSE]
  if (isTRUE(keep_na)) {
    columns <- lapply(columns, function(column) {
      addNA(as.factor(column), ifany = TRUE)
    })
  }
  do.call(interaction, c(columns, drop = TRUE, sep = "\r"))
}

coerce_state_like <- function(labels, prototype) {
  if (is.factor(prototype)) {
    return(factor(
      labels,
      levels = levels(prototype),
      ordered = is.ordered(prototype)
    ))
  }
  if (is.integer(prototype)) {
    return(as.integer(labels))
  }
  if (is.numeric(prototype)) {
    return(as.numeric(labels))
  }
  labels
}

rows_match_values <- function(data, values) {
  keep <- rep(TRUE, nrow(data))
  for (nm in names(values)) {
    keep <- keep & as.character(data[[nm]]) == as.character(values[[nm]])
  }
  keep
}

baseline_rows_for_anchor <- function(x) {
  settings <- markov_result_settings(x)
  id_var <- settings$id_var
  newdata_orig <- attr(x, "newdata_orig")
  if (is.null(newdata_orig)) {
    mostr_abort(
      "`baseline_time` requires SOP output with stored `newdata_orig` ",
      "attributes."
    )
  }

  if (isTRUE(attr(x, "newdata_supplied"))) {
    return(newdata_orig)
  }

  if (!is.null(id_var) && id_var %in% names(newdata_orig)) {
    return(resolve_markov_prediction_data(
      newdata_orig,
      id_var = id_var,
      time_var = settings$time_var
    ))
  }

  newdata_pred <- attr(x, "newdata_pred")
  if (!is.null(newdata_pred)) {
    return(newdata_pred)
  }
  newdata_orig
}

# The states of real-time summaries that start at `baseline_time`: the fitted
# states and every starting state that is not one of them. A starting state
# that never occurs as an outcome, such as an admission-only screening state,
# is not a fitted state, yet its patients occupy it at `baseline_time`.
# Without it the anchor sums to less than one there, and normalising the
# interpolated SOPs inflates every other state before the first visit
# (issue #50). Such a state is placed by the levels of the starting-state
# factor when they contain it, and otherwise after the fitted states.
# The starting states come from the previous-state column of `x` (one row per
# profile, or scenarios that set it), from the baseline rows stored with
# averaged SOPs, and from `baseline`, the baseline rows of a resample.
real_time_anchor_states <- function(x, baseline = NULL) {
  p_var <- markov_result_settings(x)$p_var
  fitted <- fitted_state_labels(x)
  sources <- list()
  if (!is.null(p_var) && p_var %in% names(x)) {
    sources <- c(sources, list(x[[p_var]]))
  }
  if (inherits(x, "markov_avg_sops") && !is.null(attr(x, "newdata_orig"))) {
    stored <- baseline_rows_for_anchor(x)
    if (!is.null(p_var) && p_var %in% names(stored)) {
      sources <- c(sources, list(stored[[p_var]]))
    }
  }
  if (!is.null(baseline) && !is.null(p_var) && p_var %in% names(baseline)) {
    sources <- c(sources, list(baseline[[p_var]]))
  }
  starts <- unique(unlist(
    lapply(sources, function(column) as_state_labels(column[!is.na(column)])),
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

fitted_state_labels <- function(x) {
  as_state_labels(markov_result_settings(x)$y_levels %||% unique(x$state))
}

# The states that `state_sets` may name in a summary of the SOPs `x`: the
# fitted states, and with real time that starts at `baseline_time` also the
# starting states that are not fitted (`real_time_anchor_states()`). Visit
# summaries, and real time without `baseline_time`, never contain those.
summary_state_labels <- function(x, time_map, baseline_time) {
  if (is.null(time_map) || is.null(baseline_time)) {
    return(fitted_state_labels(x))
  }
  real_time_anchor_states(x)
}

# `states` with each of `extra` inserted before the first state that follows
# it in `ordering`; states not in `ordering` go last.
insert_states_by_levels <- function(states, extra, ordering) {
  ranked <- extra[extra %in% ordering]
  ranked <- ranked[order(match(ranked, ordering))]
  for (state in ranked) {
    position <- match(state, ordering)
    later <- which(match(states, ordering) > position)
    states <- if (length(later)) {
      append(states, state, after = later[1L] - 1L)
    } else {
      c(states, state)
    }
  }
  c(states, extra[!extra %in% ordering])
}

# `column` able to hold every label of `states`: a factor gets the missing
# labels as levels, in the order of `states`, because `coerce_state_like()`
# would turn a label that is not a level into NA.
extend_state_column <- function(column, states) {
  if (!is.factor(column) || all(states %in% levels(column))) {
    return(column)
  }
  factor(
    as.character(column),
    levels = union(states, levels(column)),
    ordered = is.ordered(column)
  )
}

# `x` with rows of probability 0 for `extra` at every time of every series,
# and a `state` column that holds `states`, all states in order. The model
# never predicts a starting state that is not a fitted state, so nobody
# occupies it at a visit. The series are the combinations of the columns
# other than `state` and `value_cols`. The attributes of `x` are kept.
add_zero_state_rows <- function(x, extra, states, value_cols) {
  if (length(extra) == 0L || nrow(x) == 0L) {
    return(x)
  }
  kept <- attributes(x)
  work <- as.data.frame(x)
  work$state <- extend_state_column(work$state, states)
  id_cols <- setdiff(names(work), c("state", value_cols))
  first <- !duplicated(split_key(work, id_cols, keep_na = TRUE))
  template <- work[first, , drop = FALSE]
  for (column in value_cols) {
    template[[column]] <- 0
  }
  pieces <- lapply(extra, function(state) {
    rows <- template
    rows$state <- coerce_state_like(rep(state, nrow(rows)), work$state)
    rows
  })
  out <- bind_rows_fill(c(list(work), pieces))
  for (a in setdiff(names(kept), c("names", "row.names"))) {
    attr(out, a) <- kept[[a]]
  }
  out
}

state_distribution_anchor <- function(
  x,
  combos,
  group_cols,
  filter_cols,
  states,
  baseline_time,
  baseline,
  p_var,
  weights = NULL,
  model = NULL
) {
  weights <- validate_sops_weights(weights, nrow(baseline))
  n_out <- max(1L, nrow(combos)) * length(states)
  anchor <- x[rep(NA_integer_, n_out), , drop = FALSE]
  anchor$state <- extend_state_column(anchor$state, states)
  row <- 1L

  for (combo_i in seq_len(max(1L, nrow(combos)))) {
    combo <- if (length(group_cols) > 0) {
      combos[combo_i, group_cols, drop = FALSE]
    } else {
      data.frame()
    }

    baseline_i <- baseline
    use_filters <- intersect(filter_cols, names(combo))
    if (length(use_filters) > 0) {
      baseline_i <- baseline_i[
        rows_match_values(baseline_i, combo[use_filters]),
        ,
        drop = FALSE
      ]
    }
    if (nrow(baseline_i) == 0) {
      mostr_abort(
        "No baseline rows are available for an empirical baseline anchor."
      )
    }

    probs <- if (p_var %in% names(combo)) {
      # A scenario that sets the starting state starts every patient there.
      as.numeric(states == as.character(combo[[p_var]][1L]))
    } else {
      state_idx <- match(as.character(baseline_i[[p_var]]), states)
      weights_i <- if (is.null(weights)) {
        rep(1, nrow(baseline_i))
      } else {
        weights[rows_match_values(baseline, combo[use_filters])]
      }
      weight_total <- sum(weights_i)
      if (!is.finite(weight_total) || weight_total <= 0) {
        mostr_abort("Baseline-anchor weights must have a positive finite sum.")
      }
      miss_start <- is.na(baseline_i[[p_var]])
      anchor_model <- model %||% attr(x, "model")
      if (any(miss_start) && !is.null(anchor_model)) {
        settings_x <- markov_result_settings(x)
        newdata_supplied_x <- isTRUE(attr(x, "newdata_supplied"))
        w_miss <- if (
          !newdata_supplied_x &&
            !is.null(settings_x$id_var) &&
            settings_x$id_var %in% names(baseline_i)
        ) {
          markov_start_updated_weights(
            anchor_model,
            as.character(baseline_i[[settings_x$id_var]][miss_start])
          )
        } else {
          markov_start_prior_weights(anchor_model, baseline_i[miss_start, , drop = FALSE])
        }
        p0 <- matrix(0, nrow = nrow(baseline_i), ncol = length(states))
        known_pos <- which(!miss_start & !is.na(state_idx))
        if (length(known_pos)) {
          p0[cbind(known_pos, state_idx[known_pos])] <- 1
        }
        col_match <- match(colnames(w_miss), states)
        valid_col <- !is.na(col_match)
        p0[which(miss_start), col_match[valid_col]] <- w_miss[, valid_col, drop = FALSE]
        as.numeric(crossprod(p0, weights_i)) / weight_total
      } else {
        vapply(
          seq_along(states),
          function(state) sum(weights_i[state_idx == state], na.rm = TRUE),
          numeric(1)
        ) /
          weight_total
      }
    }
    rows <- row:(row + length(states) - 1L)

    for (nm in group_cols) {
      anchor[[nm]][rows] <- combo[[nm]][1]
    }
    anchor$state[rows] <- coerce_state_like(states, anchor$state)
    anchor$estimate[rows] <- probs
    if ("conf.low" %in% names(anchor)) {
      anchor$conf.low[rows] <- probs
    }
    if ("conf.high" %in% names(anchor)) {
      anchor$conf.high[rows] <- probs
    }
    if ("std.error" %in% names(anchor)) {
      anchor$std.error[rows] <- 0
    }
    if ("draw" %in% names(anchor)) {
      anchor$draw[rows] <- probs
    }
    anchor$.sop_real_time[rows] <- baseline_time
    row <- row + length(states)
  }

  anchor
}

# The starting-state distribution of averaged SOPs (`markov_avg_sops`): one
# per scenario of `variables`, taken from the baseline rows of each `by` group.
# `states` are the anchor's states (`real_time_anchor_states()`). By default
# they include the starting states of the stored baseline rows, so that the
# anchor of a resample whose `baseline` lacks a starting state that is not
# fitted still has that state's row, with share 0, as every other draw does.
empirical_baseline_anchor_from_data <- function(
  x,
  baseline,
  baseline_time,
  weights = NULL,
  states = NULL,
  model = NULL
) {
  p_var <- markov_result_settings(x)$p_var
  if (!p_var %in% names(baseline)) {
    mostr_abort(
      "Previous-state variable `",
      p_var,
      "` not found in baseline data."
    )
  }

  states <- states %||% real_time_anchor_states(x, baseline)
  avg_args <- attr(x, "avg_args")
  variables <- names(avg_args$variables %||% list())
  by <- avg_args$by %||% character()
  # Groups of an observed value use the observed copy, which profiles read
  # from the data still need.
  baseline <- add_observed_by_columns(baseline, avg_args$variables, by)
  group_cols <- unique(c(variables, by))
  combos <- if (length(group_cols) > 0) {
    unique(x[, group_cols, drop = FALSE])
  } else {
    data.frame(.dummy = 1L)
  }

  state_distribution_anchor(
    x = x,
    combos = combos,
    group_cols = group_cols,
    filter_cols = by,
    states = states,
    baseline_time = baseline_time,
    baseline = baseline,
    p_var = p_var,
    weights = weights,
    model = model
  )
}

# The anchor at `baseline_time` over `states`. For SOPs of one row per profile,
# the anchor has one row for each state already in `x`, so `x` must hold rows
# for every state in `states` (`add_zero_state_rows()`).
empirical_baseline_anchor <- function(x, baseline_time, states = NULL) {
  p_var <- markov_result_settings(x)$p_var
  if (!"state" %in% names(x)) {
    mostr_abort("SOP output must contain a `state` column.")
  }
  if (!"estimate" %in% names(x)) {
    mostr_abort("SOP output must contain an `estimate` column.")
  }

  if (inherits(x, "markov_avg_sops")) {
    if (!p_var %in% names(attr(x, "newdata_orig"))) {
      mostr_abort(
        "Previous-state variable `",
        p_var,
        "` not found in `newdata_orig`."
      )
    }
    baseline <- baseline_rows_for_anchor(x)
    return(empirical_baseline_anchor_from_data(
      x = x,
      baseline = baseline,
      baseline_time = baseline_time,
      states = states
    ))
  }

  # Per-profile SOPs keep each profile's starting state, which anchors that
  # profile's own SOPs.
  if (!p_var %in% names(x)) {
    mostr_abort(
      "Previous-state variable `",
      p_var,
      "` not found in SOP output."
    )
  }
  value_cols <- c(sop_measure_cols(x), sop_test_cols(x))
  meta_cols <- setdiff(names(x), c("time", value_cols, ".sop_real_time"))
  anchor_meta <- unique(x[, meta_cols, drop = FALSE])
  anchor <- x[rep(NA_integer_, nrow(anchor_meta)), , drop = FALSE]
  for (nm in meta_cols) {
    anchor[[nm]] <- anchor_meta[[nm]]
  }
  anchor$estimate <- as.numeric(
    as.character(anchor$state) == as.character(anchor[[p_var]])
  )
  miss_start <- is.na(anchor[[p_var]])
  if (any(miss_start)) {
    anchor_model <- attr(x, "model")
    if (
      !is.null(anchor_model) &&
        !is.null(markov_start_states_info(anchor_model))
    ) {
      settings_x <- markov_result_settings(x)
      newdata_supplied_x <- isTRUE(attr(x, "newdata_supplied"))
      miss_rows <- anchor[miss_start, , drop = FALSE]
      w_miss <- if (
        !newdata_supplied_x &&
          !is.null(settings_x$id_var) &&
          settings_x$id_var %in% names(miss_rows)
      ) {
        markov_start_updated_weights(
          anchor_model,
          as.character(miss_rows[[settings_x$id_var]])
        )
      } else {
        markov_start_prior_weights(anchor_model, miss_rows)
      }
      st_idx <- match(as.character(miss_rows$state), colnames(w_miss))
      est <- rep(0, nrow(miss_rows))
      ok <- !is.na(st_idx)
      if (any(ok)) {
        est[ok] <- w_miss[cbind(which(ok), st_idx[ok])]
      }
      anchor$estimate[miss_start] <- est
    }
  }
  if ("conf.low" %in% names(anchor)) {
    anchor$conf.low <- anchor$estimate
  }
  if ("conf.high" %in% names(anchor)) {
    anchor$conf.high <- anchor$estimate
  }
  if ("std.error" %in% names(anchor)) {
    anchor$std.error <- 0
  }
  if ("draw" %in% names(anchor)) {
    anchor$draw <- anchor$estimate
  }
  anchor$.sop_real_time <- baseline_time
  anchor
}

interpolate_numeric_column <- function(time, value, target_times) {
  ok <- !is.na(time) & !is.na(value)
  time <- time[ok]
  value <- value[ok]

  if (length(time) == 0) {
    return(rep(NA_real_, length(target_times)))
  }

  if (!anyDuplicated(time)) {
    order <- order(time)
    time <- time[order]
    value <- value[order]
    if (length(time) == 1L) {
      out <- rep(NA_real_, length(target_times))
      out[target_times == time] <- value
      return(out)
    }
    plan <- compile_linear_interpolation_plan(time, target_times)
    return(drop(apply_linear_interpolation_plan(
      matrix(value, nrow = 1L),
      plan
    )))
  }

  agg <- stats::aggregate(value ~ time, FUN = mean)
  agg <- agg[order(agg$time), , drop = FALSE]
  if (nrow(agg) == 1L) {
    out <- rep(NA_real_, length(target_times))
    out[target_times == agg$time] <- agg$value
    return(out)
  }

  stats::approx(
    x = agg$time,
    y = agg$value,
    xout = target_times,
    rule = 1,
    ties = "ordered"
  )$y
}

compile_linear_interpolation_plan <- function(source_times, target_times) {
  if (
    length(source_times) < 2L ||
      is.unsorted(source_times, strictly = TRUE) ||
      anyNA(source_times)
  ) {
    return(NULL)
  }
  in_support <-
    target_times >= source_times[1L] &
    target_times <= source_times[length(source_times)]
  left <- findInterval(target_times, source_times, all.inside = TRUE)
  right <- pmin.int(left + 1L, length(source_times))
  exact_last <- target_times == source_times[length(source_times)]
  left[exact_last] <- length(source_times)
  right[exact_last] <- length(source_times)
  denominator <- source_times[right] - source_times[left]
  weight <- numeric(length(target_times))
  interpolate <- right != left
  weight[interpolate] <-
    (target_times[interpolate] - source_times[left[interpolate]]) /
    denominator[interpolate]
  list(
    left = left,
    right = right,
    weight = weight,
    in_support = in_support
  )
}

apply_linear_interpolation_plan <- function(values, plan) {
  left <- values[, plan$left, drop = FALSE]
  right <- values[, plan$right, drop = FALSE]
  out <- sweep(left, 2L, 1 - plan$weight, "*") +
    sweep(right, 2L, plan$weight, "*")
  out[, !plan$in_support] <- NA_real_
  out
}

interpolate_sop_table_matrix <- function(
  work,
  group_cols,
  value_cols,
  target_times
) {
  if (
    nrow(work) == 0L ||
      anyNA(work$.sop_real_time) ||
      any(!is.finite(work$.sop_real_time)) ||
      anyNA(work[, value_cols, drop = FALSE])
  ) {
    return(NULL)
  }

  key <- split_key(work, group_cols, keep_na = TRUE)
  if (anyNA(key)) {
    return(NULL)
  }
  key <- droplevels(as.factor(key))
  group <- as.integer(key)
  n_groups <- nlevels(key)
  counts <- tabulate(group, nbins = n_groups)
  if (!length(counts) || any(counts != counts[1L])) {
    return(NULL)
  }

  rows <- order(group, work$.sop_real_time, method = "radix")
  n_source <- counts[1L]
  row_matrix <- matrix(rows, nrow = n_groups, ncol = n_source, byrow = TRUE)
  time_matrix <- matrix(
    work$.sop_real_time[row_matrix],
    nrow = n_groups,
    ncol = n_source
  )
  source_times <- time_matrix[1L, ]
  expected_times <- matrix(
    source_times,
    nrow = n_groups,
    ncol = n_source,
    byrow = TRUE
  )
  if (!all(time_matrix == expected_times) || anyDuplicated(source_times)) {
    return(NULL)
  }
  plan <- compile_linear_interpolation_plan(source_times, target_times)
  if (is.null(plan)) {
    return(NULL)
  }

  first_rows <- row_matrix[, 1L]
  metadata <- work[first_rows, group_cols, drop = FALSE]
  out <- metadata[
    rep(seq_len(n_groups), each = length(target_times)),
    ,
    drop = FALSE
  ]
  out$time <- rep(target_times, times = n_groups)
  for (column in value_cols) {
    values <- matrix(
      work[[column]][row_matrix],
      nrow = n_groups,
      ncol = n_source
    )
    interpolated <- apply_linear_interpolation_plan(values, plan)
    out[[column]] <- as.vector(t(interpolated))
  }
  rownames(out) <- NULL
  out
}

normalize_interpolated_sops <- function(x) {
  value_col <- if ("estimate" %in% names(x)) {
    "estimate"
  } else if ("draw" %in% names(x)) {
    "draw"
  } else {
    return(x)
  }

  key_cols <- setdiff(
    names(x),
    c("state", sop_measure_cols(x), sop_test_cols(x))
  )
  key <- split_key(x, key_cols, keep_na = TRUE)
  sums <- ave(x[[value_col]], key, FUN = function(z) sum(z, na.rm = TRUE))
  scale <- !is.na(sums) & sums > 0
  x[[value_col]][scale] <- x[[value_col]][scale] / sums[scale]
  x
}

warn_missing_interpolation_draws <- function(x) {
  if (!any(c("conf.low", "conf.high", "std.error") %in% names(x))) {
    return(invisible(NULL))
  }

  if (identical(attr(x, "method"), "posterior")) {
    warning(
      "`interpolate_sops()` found uncertainty columns but no stored posterior ",
      "draws. It will interpolate interval endpoints. For draw-level ",
      "interpolation, rerun `sops()` or `avg_sops()` with `return_draws = TRUE`.",
      call. = FALSE
    )
  } else {
    warning(
      "`interpolate_sops()` found uncertainty columns but no stored draws. ",
      "It will interpolate interval endpoints. For draw-level interpolation, ",
      "rerun `inferences(..., return_draws = TRUE)`.",
      call. = FALSE
    )
  }

  invisible(NULL)
}

sop_draw_value_col <- function(draws) {
  if ("estimate" %in% names(draws)) {
    return("estimate")
  }
  if ("draw" %in% names(draws)) {
    return("draw")
  }
  NULL
}

repeat_anchor_for_draws <- function(
  anchor,
  draws,
  value_col,
  baseline_anchor_draws = NULL
) {
  if (is.null(anchor) || !"draw_id" %in% names(draws)) {
    return(NULL)
  }

  if (!is.null(baseline_anchor_draws)) {
    draw_anchor <- as.data.frame(baseline_anchor_draws)
    draw_anchor$.sop_real_time <- unique(anchor$.sop_real_time)[1L]
    if (value_col != "estimate") {
      draw_anchor[[value_col]] <- draw_anchor$estimate
    }
    return(draw_anchor[,
      intersect(names(draw_anchor), c(names(draws), ".sop_real_time")),
      drop = FALSE
    ])
  }

  draw_ids <- sort(unique(draws$draw_id))
  has_chain_cols <- all(c(".chain", ".iteration") %in% names(draws))
  chain_lookup <- if (has_chain_cols) {
    first_idx <- match(draw_ids, draws$draw_id)
    list(
      chain = as.integer(draws$.chain[first_idx]),
      iteration = as.integer(draws$.iteration[first_idx])
    )
  } else {
    NULL
  }
  anchor_value <- anchor$estimate
  anchor <- anchor[,
    intersect(names(anchor), c(names(draws), ".sop_real_time")),
    drop = FALSE
  ]
  anchor[[value_col]] <- anchor_value
  draw_anchor <- bind_rows_fill(lapply(seq_along(draw_ids), function(i) {
    anchor_i <- anchor
    anchor_i$draw_id <- draw_ids[i]
    if (has_chain_cols) {
      anchor_i$.chain <- chain_lookup$chain[i]
      anchor_i$.iteration <- chain_lookup$iteration[i]
    }
    anchor_i
  }))

  weight_cols <- intersect("fwb_weight", names(draws))
  if (length(weight_cols) == 0L) {
    return(draw_anchor)
  }
  join_cols <- intersect(names(anchor), names(draws))
  join_cols <- setdiff(
    join_cols,
    c("time", "state", sop_measure_cols(draws), weight_cols, ".sop_real_time")
  )
  join_cols <- unique(c("draw_id", join_cols))
  weight_metadata <- unique(draws[, c(join_cols, weight_cols), drop = FALSE])
  left_join_preserve_order(draw_anchor, weight_metadata, by = join_cols)
}

combine_baseline_anchor_draws <- function(anchors, draw_ids) {
  has_anchor <- !vapply(anchors, is.null, logical(1))
  if (!any(has_anchor)) {
    return(NULL)
  }
  if (!all(has_anchor)) {
    mostr_abort("Baseline anchors are not aligned across successful draws.")
  }
  bind_rows_fill(lapply(seq_along(anchors), function(i) {
    anchor <- anchors[[i]]
    anchor$draw_id <- draw_ids[i]
    anchor
  }))
}

interpolate_sop_draws <- function(
  draws,
  time_map,
  target_times,
  anchor,
  normalize,
  baseline_anchor_draws = NULL,
  extra_states = character(),
  anchor_states = NULL
) {
  if (
    !is.data.frame(draws) ||
      !all(c("draw_id", "time", "state") %in% names(draws))
  ) {
    return(NULL)
  }
  value_col <- sop_draw_value_col(draws)
  if (is.null(value_col)) {
    return(NULL)
  }

  work <- as.data.frame(draws)
  work$.sop_real_time <- map_sop_time_values(work$time, time_map)
  # Each draw needs the same zero rows as the point estimate, or the series of
  # a starting state that is not fitted would end at `baseline_time`.
  work <- add_zero_state_rows(work, extra_states, anchor_states, value_col)
  draw_anchor <- repeat_anchor_for_draws(
    anchor,
    work,
    value_col,
    baseline_anchor_draws = baseline_anchor_draws
  )
  work <- bind_rows_fill(list(draw_anchor, work))

  weight_cols <- intersect("fwb_weight", names(work))
  group_cols <- setdiff(
    names(work),
    c("time", value_col, ".sop_real_time", weight_cols)
  )
  result <- interpolate_sop_table_matrix(
    work,
    group_cols,
    value_col,
    target_times
  )
  if (is.null(result)) {
    groups <- split(
      seq_len(nrow(work)),
      split_key(work, group_cols, keep_na = TRUE),
      drop = TRUE
    )
    pieces <- lapply(groups, function(idx) {
      group <- work[idx, , drop = FALSE]
      meta <- group[1, group_cols, drop = FALSE]
      out <- meta[rep(1L, length(target_times)), , drop = FALSE]
      out$time <- target_times
      out[[value_col]] <- interpolate_numeric_column(
        time = group$.sop_real_time,
        value = group[[value_col]],
        target_times = target_times
      )
      out
    })
    result <- bind_rows_fill(pieces)
  }
  if (length(weight_cols) > 0L) {
    weight_metadata <- unique(work[, c(group_cols, weight_cols), drop = FALSE])
    result <- left_join_preserve_order(result, weight_metadata, by = group_cols)
  }
  result <- result[, intersect(names(draws), names(result)), drop = FALSE]
  if (isTRUE(normalize)) {
    result <- normalize_interpolated_sops(result)
  }
  result
}

# Interval columns of interpolated SOPs from their interpolated draws. With
# `posterior_summary` (posterior draws), the estimate is replaced too, by the
# posterior mean or median of the interpolated draws, the same summary that
# `sops()` and `avg_sops()` give at the visits. Otherwise the estimate stays
# the interpolated point estimate and only the limits come from the draws.
interpolated_ci_from_draws <- function(
  draws,
  result,
  conf_level,
  conf_type,
  posterior_summary = NULL
) {
  value_col <- sop_draw_value_col(draws)
  if (is.null(value_col) || !"draw_id" %in% names(draws)) {
    return(result)
  }

  draws_for_ci <- draws
  if (value_col != "estimate") {
    draws_for_ci$estimate <- draws_for_ci[[value_col]]
  }
  weight_cols <- intersect("fwb_weight", names(draws))
  group_cols <- setdiff(
    names(draws),
    c(value_col, "draw_id", ".chain", ".iteration", weight_cols)
  )
  join_cols <- intersect(group_cols, names(result))
  if (!is.null(posterior_summary)) {
    summary <- summarize_comparison_draws(
      draws_for_ci,
      group_cols = join_cols,
      posterior_summary = posterior_summary,
      conf_level = conf_level,
      keep_na = TRUE
    )
    result$.sop_order <- seq_len(nrow(result))
    result_base <- result[,
      setdiff(
        names(result),
        c("estimate", "conf.low", "conf.high", "std.error")
      ),
      drop = FALSE
    ]
    out <- left_join_preserve_order(result_base, summary, by = join_cols)
    out <- out[order(out$.sop_order), , drop = FALSE]
    out$.sop_order <- NULL
    # Keep the column order of `result`.
    out <- out[,
      c(
        names(result)[names(result) %in% names(out)],
        setdiff(names(out), names(result))
      ),
      drop = FALSE
    ]
    rownames(out) <- NULL
    return(out)
  }
  point_estimates <- result[, c(join_cols, "estimate"), drop = FALSE]
  if (!all(group_cols %in% join_cols)) {
    point_estimates <- left_join_preserve_order(
      unique(draws[, group_cols, drop = FALSE]),
      point_estimates,
      by = join_cols
    )
  }
  ci <- compute_ci_from_draws(
    draws_df = draws_for_ci,
    group_cols = group_cols,
    conf_level = conf_level,
    conf_type = conf_type,
    point_estimates = point_estimates,
    keep_na_groups = TRUE
  )

  ci <- ci[, c(join_cols, "conf.low", "conf.high", "std.error"), drop = FALSE]

  result$.sop_order <- seq_len(nrow(result))
  result_base <- result[,
    setdiff(names(result), c("conf.low", "conf.high", "std.error")),
    drop = FALSE
  ]
  out <- left_join_preserve_order(result_base, ci, by = join_cols)
  out <- out[order(out$.sop_order), , drop = FALSE]
  out$.sop_order <- NULL
  rownames(out) <- NULL
  out
}

#' Interpolate SOPs from Visit Time to Real Time
#'
#' Maps visit-scale SOP output from [sops()] or [avg_sops()] to a real elapsed
#' time scale and linearly interpolates probabilities within patient, state,
#' draw, treatment, and strata groups.
#'
#' @param x A `markov_sops` or `markov_avg_sops` object.
#' @param time_map A named numeric vector mapping visit labels to real times, or
#'   a data frame with visit and real-time columns. Data frames may use columns
#'   `visit` and `real_time`, `visit` and `time`, or their first two columns.
#' @param target_times Optional numeric real-time grid. If `NULL`, uses the
#'   mapped visit times plus `baseline_time` when the baseline anchor is enabled.
#' @param baseline_time Real time of the observed baseline state. The default
#'   `0` adds a fixed anchor from the stored previous-state values. Set to `NULL`
#'   to disable baseline anchoring.
#' @param normalize Logical. If `TRUE`, divide the interpolated probabilities
#'   by their sum over the states within each time and group, so that they
#'   sum to one. Stored draws are normalized one draw at a time. For posterior
#'   SOPs of a `blrm` fit with stored draws, `estimate` is then the posterior
#'   mean or median of the interpolated, normalized draws. Posterior medians
#'   are never divided by their own sum, because medians of probabilities need
#'   not sum to one; without stored draws, they are interpolated but not
#'   normalized. Posterior means, and estimates of `orm` and `vglm` fits,
#'   already sum to one, so for them normalizing changes only rounding.
#'
#' @return An interpolated data frame with the same core columns as `x`, where
#'   `time` is on the real-time scale. If `x` has tests from
#'   `inferences(null = )`, `statistic`, `p.value`, and `s.value` test the
#'   interpolated estimates against the same null value.
#'
#' @details
#' The recommended workflow for irregular assessment schedules is:
#' 1. Recode assessment days to visit indices, for example day 3, 7, 14, and 28
#'    to visit `1:4`.
#' 2. Fit the Markov model with the visit index as a factor.
#' 3. Compute visit-scale SOPs with [sops()] or [avg_sops()].
#' 4. Use `interpolate_sops()` or `time_in_state(..., time_map = ...)` for
#'    real-day summaries.
#'
#' With RCT standardization from [avg_sops()], the empirical baseline anchor is
#' shared across treatment counterfactual groups. When `variables` in
#' [avg_sops()] sets the previous-state variable (for example `yprev`), every
#' patient starts in the set state, so the anchor for that scenario gives
#' probability 1 to that state and 0 to the others.
#'
#' A starting state that never occurs as an outcome, for example a screening
#' state that exists only at admission, is not one of the model's states, so
#' [sops()] and [avg_sops()] have no rows for it. With `baseline_time`,
#' `interpolate_sops()` adds a row for such a state: at `baseline_time` its
#' probability is the share of patients who start in it (for one profile, 1
#' if the profile starts there and 0 otherwise), and at every mapped visit it
#' is 0, because the model never predicts it after the first transition.
#' Between `baseline_time` and the first visit its probability falls along a
#' straight line. The state probabilities then sum to one at every time.
#' The state is placed among the other states by the order of the factor
#' levels of the starting-state column when they contain it, and after the
#' model's states otherwise. With `baseline_time = NULL`, no such row is added.
#'
#' If `x` contains stored simulation, bootstrap, or posterior draws, the draws
#' are interpolated too. Interval columns are then recomputed from the
#' interpolated draws. For posterior draws of a `blrm` fit, `estimate` is
#' recomputed too, as the posterior mean or median (as chosen by
#' `posterior_summary` in [sops()] or [avg_sops()]) of the interpolated draws,
#' so at the observed visits it equals the estimate in `x`. Coefficient-only draws treat the empirical baseline anchor
#' as fixed; empirical FWB and refit-bootstrap draws use the
#' corresponding draw-specific patient weights or resampled cohort.
#' Call [inferences()] before `interpolate_sops()`, not after: inference is
#' computed at the visits, so `inferences()` refuses interpolated SOPs.
#' If interval columns are present but stored draws are unavailable,
#' `interpolate_sops()` warns and falls back to interpolating interval endpoints.
#' Each numeric series is interpolated only within its own finite source-time
#' support. Targets before its first or after its last available value return
#' `NA`; the function never extrapolates a series from another group's wider
#' support.
#'
#' @examples
#' # 200 simulated patients assessed on days 3, 7, 14 and 28. States 1 and 2
#' # are outside hospital, states 3 to 7 in hospital, and state 8 is death.
#' visit_days <- c(3, 7, 14, 28)
#' trajectories <- sim_markov(
#'   "actt2",
#'   n_patients = 200,
#'   times = visit_days,
#'   seed = 1
#' )
#'
#' # Number the visits 1 to 4 and fit a separate effect for each visit
#' trajectories$visit <- factor(match(trajectories$time, visit_days))
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#' fit <- mostm(
#'   ordered(y) ~ yprev + visit + tx,
#'   data = model_data,
#'   id_var = "id",
#'   time_var = "visit",
#'   first_followup_time = "1",
#'   absorb = "8"
#' )
#'
#' # The day of each visit
#' day_of_visit <- c("1" = 3, "2" = 7, "3" = 14, "4" = 28)
#'
#' # SOPs at the four visits under control and under treatment, with
#' # intervals from 50 draws of the coefficients
#' visit_sops <- inferences(
#'   avg_sops(fit, variables = list(tx = c(0, 1)), times = factor(1:4)),
#'   method = "mvn",
#'   n_draws = 50,
#'   seed = 1
#' )
#'
#' # SOPs on every day from 0 to 28, joining the visits by straight lines.
#' # On day 0 every patient is in their starting state.
#' daily_sops <- interpolate_sops(
#'   visit_sops,
#'   time_map = day_of_visit,
#'   target_times = 0:28
#' )
#' daily_sops[daily_sops$state == "1" & daily_sops$tx == 0, ]
#'
#' @export
interpolate_sops <- function(
  x,
  time_map,
  target_times = NULL,
  baseline_time = 0,
  normalize = TRUE
) {
  if (!inherits(x, c("markov_sops", "markov_avg_sops"))) {
    mostr_abort("`x` must be a `markov_sops` or `markov_avg_sops` object.")
  }
  if (!all(c("time", "state") %in% names(x))) {
    mostr_abort("`x` must contain `time` and `state` columns.")
  }

  time_map <- standardize_time_map(time_map)
  real_time <- map_sop_time_values(x$time, time_map)
  mapped_range <- range(real_time)

  use_baseline <- !is.null(baseline_time)
  validate_interpolation_baseline_time(baseline_time, mapped_range[1L])

  lower <- if (use_baseline) baseline_time else mapped_range[1L]
  upper <- mapped_range[2L]
  if (is.null(target_times)) {
    target_times <- sort(unique(c(
      if (use_baseline) baseline_time else NULL,
      real_time
    )))
  }
  target_times <- validate_sop_xout(target_times, lower, upper)

  work <- x
  work$.sop_real_time <- real_time
  # The tests from `inferences(null = )` differ between rows, so they would
  # split every series into single rows. They are recomputed below from the
  # interpolated estimates instead of being interpolated.
  test_cols <- sop_test_cols(x)
  for (column in test_cols) {
    work[[column]] <- NULL
  }

  anchor <- NULL
  anchor_states <- NULL
  extra_states <- character()
  if (use_baseline) {
    # A starting state that is not a fitted state gets its share at
    # `baseline_time` and probability 0 at every visit, so that the
    # probabilities sum to one at every time (`real_time_anchor_states()`).
    anchor_states <- real_time_anchor_states(work)
    extra_states <- setdiff(anchor_states, fitted_state_labels(work))
    work <- add_zero_state_rows(
      work,
      extra_states,
      anchor_states,
      sop_measure_cols(work)
    )
    anchor <- empirical_baseline_anchor(work, baseline_time, anchor_states)
    work <- bind_rows_fill(list(anchor, work))
  } else {
    work <- as.data.frame(work)
  }

  value_cols <- sop_measure_cols(work)
  if (length(value_cols) == 0) {
    mostr_abort(
      "`x` must contain an `estimate` or `draw` column to interpolate."
    )
  }
  group_cols <- setdiff(names(work), c("time", value_cols, ".sop_real_time"))
  result <- interpolate_sop_table_matrix(
    work,
    group_cols,
    value_cols,
    target_times
  )
  if (is.null(result)) {
    groups <- split(
      seq_len(nrow(work)),
      split_key(work, group_cols, keep_na = TRUE),
      drop = TRUE
    )
    pieces <- lapply(groups, function(idx) {
      group <- work[idx, , drop = FALSE]
      meta <- group[1, group_cols, drop = FALSE]
      out <- meta[rep(1L, length(target_times)), , drop = FALSE]
      out$time <- target_times
      for (nm in value_cols) {
        out[[nm]] <- interpolate_numeric_column(
          time = group$.sop_real_time,
          value = group[[nm]],
          target_times = target_times
        )
      }
      out
    })
    result <- bind_rows_fill(pieces)
  }
  result <- result[, intersect(names(x), names(result)), drop = FALSE]

  draws <- attr(x, "draws")
  posterior <- identical(attr(x, "method"), "posterior")
  posterior_summary <- attr(x, "posterior_summary") %||% "mean"
  # Posterior estimates with stored draws are replaced below by the summary
  # of the interpolated (and, with `normalize`, renormalised) draws.
  # Posterior medians are never renormalised: medians of probabilities need
  # not sum to one, so dividing by their sum would move every median away
  # from the median of its own draws.
  if (
    isTRUE(normalize) &&
      !(posterior && (!is.null(draws) || posterior_summary == "median"))
  ) {
    result <- normalize_interpolated_sops(result)
  }

  if (is.null(draws)) {
    warn_missing_interpolation_draws(x)
  }
  interpolated_draws <- if (!is.null(draws)) {
    interpolate_sop_draws(
      draws = draws,
      time_map = time_map,
      target_times = target_times,
      anchor = anchor,
      normalize = normalize,
      baseline_anchor_draws = attr(x, "baseline_anchor_draws"),
      extra_states = extra_states,
      anchor_states = anchor_states
    )
  } else {
    NULL
  }
  if (!is.null(interpolated_draws)) {
    result <- interpolated_ci_from_draws(
      draws = interpolated_draws,
      result = result,
      conf_level = attr(x, "conf_level") %||% 0.95,
      conf_type = attr(x, "conf_type") %||% "perc",
      posterior_summary = if (posterior) posterior_summary else NULL
    )
  }

  for (a in names(attributes(x))) {
    if (!a %in% c("names", "row.names", "class")) {
      attr(result, a) <- attr(x, a)
    }
  }
  if (!is.null(interpolated_draws)) {
    attr(result, "draws") <- interpolated_draws
  }
  attr(result, "time_map") <- time_map
  attr(result, "baseline_time") <- if (use_baseline) baseline_time else NULL
  class(result) <- c("markov_interpolated_sops", class(x))
  # Test the interpolated estimates against the null that `x` was tested
  # against, using their interpolated or recomputed standard errors.
  if (length(test_cols) > 0L && !is.null(attr(x, "null"))) {
    result <- add_null_test(result, attr(x, "null"), warn = FALSE)
  }
  result
}

# Refuses a `baseline_time` that cannot anchor real-time summaries. Every
# real-time calculation with `time_map` calls this, including the compiled
# time-benefit path (`build_tb_rt_spec()`), so both paths give the same
# errors. Without it, the compiled path would integrate from a baseline at or
# after the first visit, return `NaN` for an infinite one, use only the first
# value of a longer vector, and fail on a character value inside arithmetic.
# `NULL` turns the baseline anchor off and is always accepted.
validate_interpolation_baseline_time <- function(baseline_time, first_mapped) {
  if (is.null(baseline_time)) {
    return(invisible(NULL))
  }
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
  if (baseline_time >= first_mapped) {
    mostr_abort(
      "`baseline_time` must be earlier than the earliest mapped SOP time."
    )
  }
  invisible(NULL)
}
