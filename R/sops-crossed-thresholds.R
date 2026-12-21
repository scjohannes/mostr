# Crossed cut-points in partial proportional-odds models.
#
# In a partial proportional-odds model some predictors have a separate effect
# at each cut-point (threshold), so for some covariate values the cut-points
# can cross. The cumulative probabilities P(Y >= k) then stop decreasing in k
# and the model gives a negative probability for a state. State occupancy
# probabilities (SOPs) are not defined there, so every route that turns linear
# predictors into state probabilities stops with a
# `mostr_crossed_thresholds` error instead of clipping and rescaling.
#
# Rounding alone makes a probability negative by a few multiples of 1e-16.
# Values down to `-mostr_const("crossed_threshold_tolerance")` are treated as
# rounding: they are set to zero and the row is rescaled, as before. The same
# tolerance is used by the analytical (delta-method) recursion in src/sops.cpp,
# and by the compiled kernels (`kCrossedTolerance`), which must stay equal to
# it.

# Stop when `probs` holds a probability below the tolerance.
#
# `probs` is a prediction matrix [row, state] or a posterior array
# [draw, row, state]. Prediction rows stack `n_profiles` profiles once per
# previous state (or pair of previous states), so row r belongs to profile
# (r - 1) %% n_profiles + 1. `rows` gives the stacked row number of each row of
# `probs` when only some rows were predicted. `time` is the visit's time label.
#
# Posterior draws can be predicted in chunks, and the first chunk that crosses
# stops the call. `n_draws` is then the call's number of draws (default: the
# draws in `probs`), and `partial = TRUE` says that `probs` holds only some of
# the visit's predictions (one chunk of second-order histories). Either way the
# number of crossing draws is reported as a lower bound.
check_crossed_thresholds <- function(
  probs,
  n_profiles,
  time,
  rows = NULL,
  n_draws = NULL,
  partial = FALSE
) {
  tolerance <- mostr_const("crossed_threshold_tolerance")
  crossed_cells <- !is.na(probs) & probs < -tolerance
  if (!any(crossed_cells)) {
    return(invisible(NULL))
  }
  dims <- dim(probs)
  draws <- NULL
  draws_lower_bound <- FALSE
  if (length(dims) == 3L) {
    crossed <- apply(crossed_cells, c(1L, 2L), any)
    draws <- sum(rowSums(crossed) > 0)
    n_draws <- as.integer(n_draws %||% dims[1L])
    draws_lower_bound <- isTRUE(partial) || n_draws > dims[1L]
    crossed_rows <- which(colSums(crossed) > 0)
    rows <- rows %||% seq_len(dims[2L])
  } else {
    n_draws <- NULL
    crossed_rows <- which(rowSums(crossed_cells) > 0)
    rows <- rows %||% seq_len(nrow(probs))
  }
  profiles <- unique((rows[crossed_rows] - 1L) %% n_profiles + 1L)
  stop_crossed_thresholds(
    profiles = length(profiles),
    n_profiles = n_profiles,
    time = time,
    minimum = min(probs[crossed_cells]),
    draws = draws,
    n_draws = n_draws,
    draws_lower_bound = draws_lower_bound
  )
}

# Stop when a compiled update kernel reported crossed cut-points. The kernels
# mark their output with the profiles (1-based) and the lowest probability.
check_native_crossed_thresholds <- function(out, n_profiles, time) {
  profiles <- attr(out, "crossed_profiles", exact = TRUE)
  if (is.null(profiles)) {
    return(out)
  }
  stop_crossed_thresholds(
    profiles = length(profiles),
    n_profiles = n_profiles,
    time = time %||% "unknown",
    minimum = attr(out, "minimum_probability", exact = TRUE)
  )
}

# Simulation and bootstrap loops turn a failed draw into a warning and drop it.
# Crossed cut-points must not be dropped silently: call this first in such an
# error handler so the error reaches the loop driver, which counts the draws.
rethrow_crossed_thresholds <- function(condition) {
  if (inherits(condition, "mostr_crossed_thresholds")) {
    mostr_abort(condition)
  }
  invisible(NULL)
}

# Run one draw of a simulation or bootstrap loop, recording crossed cut-points
# instead of stopping, so the driver can report how many draws are affected.
run_draw_recording_crossings <- function(fn, ...) {
  tryCatch(
    fn(...),
    mostr_crossed_thresholds = function(e) {
      structure(list(condition = e), class = "mostr_crossed_threshold_draw")
    }
  )
}

# Create an accumulator that tracks crossed cut-points across draw chunks and
# visits, uniformly for both Bayesian posterior draws (`unit = "posterior
# draws"`) and frequentist simulation draws (`unit = "simulation draws"`).
# Stored as a plain list so parallel draw-chunk workers can return chunk-level
# accumulators and merge them with `merge_crossed_draw_accumulators()`.
new_crossed_draw_accumulator <- function(
  n_draws,
  n_profiles,
  unit = c("simulation draws", "posterior draws", "bootstrap samples"),
  unit_one = NULL
) {
  unit <- match.arg(unit)
  n_draws <- as.integer(n_draws)
  n_profiles <- as.integer(n_profiles)
  if (length(n_draws) != 1L || is.na(n_draws) || n_draws < 0L) {
    mostr_abort("`n_draws` must be a non-negative integer.")
  }
  if (length(n_profiles) != 1L || is.na(n_profiles) || n_profiles < 1L) {
    mostr_abort("`n_profiles` must be a positive integer.")
  }
  if (is.null(unit_one)) {
    unit_one <- switch(
      unit,
      "simulation draws" = "draw",
      "posterior draws" = "posterior draw",
      "bootstrap samples" = "sample"
    )
  }
  structure(
    list(
      n_draws = n_draws,
      n_profiles = n_profiles,
      unit = unit,
      unit_one = unit_one,
      crossed_draws = logical(n_draws),
      first_by_draw = list(),
      first_visit = NULL,
      partial = FALSE
    ),
    class = "mostr_crossed_draw_accumulator"
  )
}

# Merge two crossing-visit records, keeping the earliest crossing visit and
# combining profile IDs and minimum probability when both belong to the same
# visit (for example across second-order pair chunks or draw chunks at one
# visit).
merge_crossing_visit_record <- function(existing, incoming) {
  if (is.null(existing)) {
    return(incoming)
  }
  if (is.null(incoming)) {
    return(existing)
  }
  same_visit <- if (
    !is.null(existing$visit_index) && !is.null(incoming$visit_index)
  ) {
    identical(existing$visit_index, incoming$visit_index)
  } else {
    identical(existing$time, incoming$time)
  }
  if (same_visit) {
    profile_ids <- sort(unique(c(existing$profile_ids, incoming$profile_ids)))
    existing$profile_ids <- profile_ids
    existing$profiles <- length(profile_ids)
    existing$minimum_probability <- min(
      existing$minimum_probability,
      incoming$minimum_probability
    )
    return(existing)
  }
  if (
    !is.null(existing$visit_index) &&
      !is.null(incoming$visit_index) &&
      incoming$visit_index < existing$visit_index
  ) {
    return(incoming)
  }
  existing
}

# Inspect one 3D chunk of transition probabilities `[chunk_draws, rows, states]`
# and record any draws whose cut-points cross below
# `-mostr_const("crossed_threshold_tolerance")`.
#
# `draw_indices` holds the 1-based positions within `1..accumulator$n_draws`
# (not raw Stan draw IDs) corresponding to the first dimension of `probs`.
# `visit_index` is an optional integer visit order (1, 2, ...) used to pick the
# earliest crossing visit when chunks are processed out of visit order.
accumulate_crossed_draw_indices <- function(
  accumulator,
  probs,
  draw_indices,
  time,
  rows = NULL,
  visit_index = NULL,
  partial = FALSE
) {
  if (!inherits(accumulator, "mostr_crossed_draw_accumulator")) {
    mostr_abort(
      "`accumulator` must be created with `new_crossed_draw_accumulator()`."
    )
  }
  dims <- dim(probs)
  if (length(dims) != 3L) {
    mostr_abort(
      "`probs` must be a 3D array [draws, rows, states] for chunked crossing checks."
    )
  }
  draw_indices <- as.integer(draw_indices)
  if (
    length(draw_indices) != dims[1L] ||
      anyNA(draw_indices) ||
      any(draw_indices < 1L | draw_indices > accumulator$n_draws)
  ) {
    mostr_abort(
      "`draw_indices` must hold one 1-based draw position in 1..",
      accumulator$n_draws,
      " per slice of `probs`."
    )
  }

  tolerance <- mostr_const("crossed_threshold_tolerance")
  crossed_cells <- !is.na(probs) & probs < -tolerance
  if (!any(crossed_cells)) {
    return(accumulator)
  }

  crossed_mat <- matrix(FALSE, nrow = dims[1L], ncol = dims[2L])
  for (s in seq_len(dims[3L])) {
    crossed_mat <- crossed_mat | crossed_cells[, , s]
  }
  n_profiles <- accumulator$n_profiles
  rows <- rows %||% seq_len(dims[2L])
  visit_idx <- if (is.null(visit_index)) NULL else as.integer(visit_index)

  local_crossed <- which(rowSums(crossed_mat) > 0L)
  for (b in local_crossed) {
    global_draw <- draw_indices[b]
    crossed_rows_b <- which(crossed_mat[b, ])
    profiles_b <- sort(unique((rows[crossed_rows_b] - 1L) %% n_profiles + 1L))
    probs_b <- probs[b, , , drop = FALSE]
    cells_b <- crossed_cells[b, , , drop = FALSE]
    rec <- list(
      visit_index = visit_idx,
      time = time,
      profile_ids = profiles_b,
      profiles = length(profiles_b),
      n_profiles = n_profiles,
      minimum_probability = min(probs_b[cells_b])
    )
    key <- as.character(global_draw)
    accumulator$first_by_draw[[key]] <- merge_crossing_visit_record(
      accumulator$first_by_draw[[key]],
      rec
    )
    accumulator$crossed_draws[global_draw] <- TRUE
  }

  crossed_rows_all <- which(colSums(crossed_mat) > 0L)
  profiles_all <- sort(unique(
    (rows[crossed_rows_all] - 1L) %% n_profiles + 1L
  ))
  visit_rec <- list(
    visit_index = visit_idx,
    time = time,
    profile_ids = profiles_all,
    profiles = length(profiles_all),
    n_profiles = n_profiles,
    minimum_probability = min(probs[crossed_cells])
  )
  accumulator$first_visit <- merge_crossing_visit_record(
    accumulator$first_visit,
    visit_rec
  )
  if (isTRUE(partial)) {
    accumulator$partial <- TRUE
  }
  accumulator
}

# Merge a list of chunk-level accumulators (for example from parallel draw
# chunks) into one accumulator covering all chunks.
merge_crossed_draw_accumulators <- function(accumulators) {
  if (!is.list(accumulators) || length(accumulators) == 0L) {
    mostr_abort("`accumulators` must be a non-empty list of accumulators.")
  }
  merged <- accumulators[[1L]]
  if (!inherits(merged, "mostr_crossed_draw_accumulator")) {
    mostr_abort(
      "Every element of `accumulators` must be a crossed-draw accumulator."
    )
  }
  for (idx in seq_along(accumulators)[-1L]) {
    acc <- accumulators[[idx]]
    if (!inherits(acc, "mostr_crossed_draw_accumulator")) {
      mostr_abort(
        "Every element of `accumulators` must be a crossed-draw accumulator."
      )
    }
    if (
      !identical(acc$n_draws, merged$n_draws) ||
        !identical(acc$n_profiles, merged$n_profiles) ||
        !identical(acc$unit, merged$unit)
    ) {
      mostr_abort("Cannot merge crossed-draw accumulators with mismatched specs.")
    }
    merged$crossed_draws <- merged$crossed_draws | acc$crossed_draws
    for (key in names(acc$first_by_draw)) {
      merged$first_by_draw[[key]] <- merge_crossing_visit_record(
        merged$first_by_draw[[key]],
        acc$first_by_draw[[key]]
      )
    }
    merged$first_visit <- merge_crossing_visit_record(
      merged$first_visit,
      acc$first_visit
    )
    merged$partial <- isTRUE(merged$partial) || isTRUE(acc$partial)
  }
  merged
}

# Raise a `mostr_crossed_thresholds` error when any draw in `accumulator`
# crossed cut-points, matching `stop_crossed_thresholds()` for `"posterior
# draws"` and `stop_crossed_threshold_draws()` for `"simulation draws"` and
# `"bootstrap samples"`. Pass `partial = TRUE` when stopping early before all
# draw chunks or second-order history chunks were inspected.
abort_if_crossed_draws <- function(accumulator, partial = NULL) {
  if (!inherits(accumulator, "mostr_crossed_draw_accumulator")) {
    mostr_abort(
      "`accumulator` must be created with `new_crossed_draw_accumulator()`."
    )
  }
  crossed <- which(accumulator$crossed_draws)
  if (length(crossed) == 0L) {
    return(invisible(accumulator))
  }
  is_partial <- if (is.null(partial)) {
    isTRUE(accumulator$partial)
  } else {
    isTRUE(partial)
  }

  if (identical(accumulator$unit, "posterior draws")) {
    visit <- accumulator$first_visit
    stop_crossed_thresholds(
      profiles = visit$profiles,
      n_profiles = accumulator$n_profiles,
      time = visit$time,
      minimum = visit$minimum_probability,
      draws = length(crossed),
      n_draws = accumulator$n_draws,
      draws_lower_bound = is_partial
    )
  }

  results <- vector("list", accumulator$n_draws)
  for (idx in crossed) {
    rec <- accumulator$first_by_draw[[as.character(idx)]]
    results[[idx]] <- structure(
      list(
        condition = list(
          profiles = rec$profiles,
          n_profiles = rec$n_profiles,
          time = rec$time,
          minimum_probability = rec$minimum_probability
        )
      ),
      class = "mostr_crossed_threshold_draw"
    )
  }
  stop_crossed_threshold_draws(
    results = results,
    unit = accumulator$unit,
    unit_one = accumulator$unit_one
  )
}

# Emit a classed warning when one or more MVN simulation draws produced crossed
# thresholds (intersecting linear predictors) and were dropped before
# summarizing the interval.
warn_crossed_threshold_draws <- function(n_crossed, n_total) {
  n_crossed <- as.integer(n_crossed)
  n_total <- as.integer(n_total)
  if (length(n_crossed) != 1L || is.na(n_crossed) || n_crossed <= 0L) {
    return(invisible(NULL))
  }
  pct <- sprintf("%.1f%%", 100 * n_crossed / max(1L, n_total))
  msg <- paste0(
    n_crossed,
    " of ",
    n_total,
    " simulation draws (",
    pct,
    ") had crossed thresholds (intersecting linear predictors) and were ",
    "dropped from the interval."
  )
  warning(
    warningCondition(
      msg,
      class = "mostr_warning_crossed_threshold_draws",
      call = NULL,
      n_crossed = n_crossed,
      n_total = n_total
    )
  )
  invisible(NULL)
}
