# Fitting when some states are not observed: reading the response and laying
# out the visits whose likelihood sums over paths.
#
# A visit's state is either observed exactly, known to lie in a range of
# states (`Ocens(lower, upper)`), or not observed at all (`NA`). A patient's
# likelihood is the product of ordinary transition probabilities, for visits
# whose state and previous state are both observed, and, for each run of
# visits where that is not so (a "stretch"), the sum over every sequence of
# states the patient could have passed through:
#
#   f = sum over (z_1, ..., z_T), z_t in range_t, of
#       P(z_1 | known previous state) * P(z_2 | z_1) * ... * P(z_T | z_{T-1})
#
# The sum is a product of transition matrices restricted to the ranges, so it
# is computed with one pass over the visits (`cpp_path_loglik()`,
# `cpp_mostr_path_fit()`, `cpp_mostr_nonpo_path_fit()`), never by listing
# paths. The functions here work out which rows form stretches and which
# design rows each step needs, and are engine-agnostic so both `engine = "mostr"`
# and `engine = "bmostr"` reuse them directly.

# The response of `formula` as a range of states for each row of `data`.
# Returns the state labels in model order and, for each row, the lowest and
# highest possible state (as positions in the labels). `lo == hi` is an
# observed state; both `NA` is a visit without any record of the state.
#
# mostr reads `Ocens()` directly from the formula AST without exporting an
# `Ocens()` function (avoiding masking `rms::Ocens` and keeping zero `rms`
# dependency). Infinite bounds (`-Inf`, `Inf`) map cleanly to the first and
# last states.
markov_state_ranges <- function(formula, data, env) {
  lhs <- formula[[2L]]
  n <- nrow(data)
  if (markov_is_ocens_call(lhs)) {
    if (length(lhs) != 3L) {
      mostr_abort(
        "A range of states is written `Ocens(lower, upper)`, with the lowest ",
        "and the highest state the patient can have been in."
      )
    }
    lower <- eval(lhs[[2L]], data, env)
    upper <- eval(lhs[[3L]], data, env)
    if (length(lower) != n || length(upper) != n) {
      mostr_abort(
        "Both arguments of `Ocens()` must have one value per row of `data`."
      )
    }
    labels <- markov_state_labels(lower, upper)
    lo <- markov_match_state(lower, labels, infinite = 1L)
    hi <- markov_match_state(upper, labels, infinite = length(labels))
    one_sided <- xor(is.na(lo), is.na(hi))
    if (any(one_sided)) {
      mostr_abort(
        "`Ocens()` has a missing bound on ",
        sum(one_sided),
        " row",
        if (sum(one_sided) > 1L) "s",
        " where the other bound is given. Use `-Inf` or `Inf` for an open ",
        "end, and `NA` in both bounds for a visit whose state is unknown."
      )
    }
    if (any(lo > hi, na.rm = TRUE)) {
      mostr_abort(
        "`Ocens(lower, upper)` needs `lower <= upper`; ",
        sum(lo > hi, na.rm = TRUE),
        " rows have the bounds the other way round."
      )
    }
    return(list(labels = labels, lo = lo, hi = hi, ocens = TRUE))
  }

  y <- eval(lhs, data, env)
  if (NCOL(y) != 1L || length(y) != n) {
    mostr_abort(
      "The response must be one state per row of `data`, for example ",
      "`ordered(y)`, or a range of states, `Ocens(lower, upper)`."
    )
  }
  labels <- markov_state_labels(y)
  position <- markov_match_state(y, labels)
  list(labels = labels, lo = position, hi = position, ocens = FALSE)
}

markov_is_ocens_call <- function(expr) {
  if (!is.call(expr)) {
    return(FALSE)
  }
  fun <- expr[[1L]]
  if (is.call(fun) && length(fun) == 3L && is.name(fun[[3L]])) {
    fun <- fun[[3L]]
  }
  is.name(fun) && identical(as.character(fun), "Ocens")
}

# The exactly observed states of each row, `NA` elsewhere.
markov_exact_states <- function(ranges) {
  exact <- !is.na(ranges$lo) & ranges$lo == ranges$hi
  state <- rep(NA_character_, length(ranges$lo))
  state[exact] <- ranges$labels[ranges$lo[exact]]
  state
}

# State labels in the order the engines use: the levels of a factor, else the
# sorted distinct values. Infinite bounds are not states.
markov_state_labels <- function(...) {
  values <- list(...)
  if (all(vapply(values, is.factor, logical(1)))) {
    level_sets <- lapply(values, levels)
    if (!all(vapply(level_sets, identical, logical(1), level_sets[[1L]]))) {
      mostr_abort(
        "The two bounds of `Ocens()` must be factors with the same levels."
      )
    }
    present <- unique(unlist(lapply(values, function(v) as.character(v))))
    return(level_sets[[1L]][level_sets[[1L]] %in% present])
  }
  if (any(vapply(values, is.factor, logical(1)))) {
    mostr_abort(
      "The two bounds of `Ocens()` must both be factors or both be numbers."
    )
  }
  all_values <- unlist(values, use.names = FALSE)
  if (is.numeric(all_values)) {
    all_values <- all_values[is.finite(all_values)]
  }
  as.character(sort(unique(all_values[!is.na(all_values)])))
}

markov_match_state <- function(values, labels, infinite = NA_integer_) {
  position <- match(as.character(values), labels)
  if (is.numeric(values) && !is.na(infinite)) {
    position[is.infinite(values)] <- infinite
  }
  position
}

# TRUE when some row's state or previous state is not observed, so that the
# fit has to sum over paths. `rows` are the rows `subset` keeps.
markov_has_unobserved_states <- function(ranges, previous, rows) {
  lo <- ranges$lo[rows]
  hi <- ranges$hi[rows]
  anyNA(lo) || any(lo != hi, na.rm = TRUE) || anyNA(previous[rows])
}

# Lay out the stretches of `data` and build their design rows.
#
# `ranges` comes from `markov_state_ranges()` for the same rows, `absorb` holds
# positions of the absorbing states, `weights` the row weights or NULL.
# `design` turns rows of `data` into design-matrix rows of the model (either a
# numeric matrix `X`, or `list(X_loc = ..., Z_npo = ...)` for `mostr_nonpo` /
# `bmostr`); without it only the layout is returned (`markov_path_layout()`),
# which tells whether any stretch is left.
markov_path_plan <- function(
  data,
  ranges,
  absorb,
  id_var,
  time_var,
  p_var,
  weights,
  design = NULL,
  additive = TRUE,
  cluster = NULL,
  start = NULL,
  start_weights = NULL
) {
  layout <- markov_path_layout(
    data = data,
    ranges = ranges,
    absorb = absorb,
    id_var = id_var,
    time_var = time_var,
    p_var = p_var,
    weights = weights,
    start = start
  )
  if (is.null(design)) {
    return(layout)
  }
  markov_path_plan_design(
    layout,
    design,
    additive = additive,
    cluster = cluster,
    start_weights = start_weights
  )
}

# Which rows form stretches, without any design rows. The fit needs this
# before the engine's fit (to know whether there is a stretch at all) and the
# design rows only after it (they come from the fitted model), so the two
# halves are separate and the layout is computed once per fit.
markov_path_layout <- function(
  data,
  ranges,
  absorb,
  id_var,
  time_var,
  p_var,
  weights,
  start = NULL
) {
  n <- nrow(data)
  labels <- ranges$labels
  n_states <- length(labels)
  lo <- ranges$lo
  hi <- ranges$hi

  previous_known <- !is.na(data[[p_var]])

  # Visits in time order within patient. Other time types keep the order of
  # the rows.
  time <- data[[time_var]]
  id <- as.character(data[[id_var]])
  ord <- if (is.numeric(time) || is.factor(time)) {
    order(match(id, unique(id)), time)
  } else {
    order(match(id, unique(id)))
  }
  s_id <- id[ord]
  same_patient <- c(FALSE, s_id[-1L] == s_id[-n])

  # A visit without any record of the state (`NA`, or `NA` in both bounds of
  # `Ocens()`) means one of two things. Between recorded visits (a later row
  # of the patient has a state or a range) it is one of the states that are
  # not absorbing: the patient is seen alive later, or the absorbing state is
  # recorded later on its own visit, so they were not absorbed during the
  # gap. After the patient's last recorded visit it says nothing, every state
  # is possible: the patient may have been lost to follow-up with the rows
  # left in the data, and taking them as "alive" would bias the fit towards
  # survival. Such rows are trimmed below as steps that allow every state, so
  # the fit is the same as without them. A user who knows that the patient
  # was alive at those visits gives the range with `Ocens()`.
  unrecorded <- is.na(lo)
  if (any(unrecorded)) {
    s_recorded <- !unrecorded[ord]
    patient_start <- !same_patient
    recorded_so_far <- cumsum(s_recorded)
    patient_total <- recorded_so_far[c(which(patient_start)[-1L] - 1L, n)]
    recorded_later <- patient_total[cumsum(patient_start)] - recorded_so_far > 0L
    between <- logical(n)
    between[ord] <- recorded_later
    between <- between & unrecorded
    lo[unrecorded] <- 1L
    hi[unrecorded] <- n_states
    if (any(between)) {
      possible <- setdiff(seq_len(n_states), absorb)
      if (!identical(possible, seq.int(possible[[1L]], possible[[length(possible)]]))) {
        mostr_abort(
          "A visit with a missing state between recorded visits can be in any ",
          "state that is not absorbing, and here those states are not next to ",
          "each other in the order of the states (",
          paste(labels[possible], collapse = ", "),
          "). Give the possible states of each such visit as a range with ",
          "`Ocens(lower, upper)`."
        )
      }
      lo[between] <- possible[[1L]]
      hi[between] <- possible[[length(possible)]]
    }
  }
  # An unrecorded visit is never "observed exactly", even when only one state
  # is left for it (two states, one absorbing): its row has no response for
  # the engine's fit and the next row's previous state is missing, so it
  # must be a step of a stretch.
  exact <- !unrecorded & lo == hi

  s_exact <- exact[ord]
  s_prev_known <- previous_known[ord]
  # A row continues a stretch when the visit before it, of the same patient,
  # has no exactly observed state.
  continues <- same_patient & c(FALSE, !s_exact[-n])

  # The previous state of a row must be missing exactly when the visit before
  # it is not observed exactly; anything else means the rows are not
  # consecutive visits or `p_var` was filled in some other way.
  filled <- continues & s_prev_known
  if (any(filled)) {
    mostr_abort(
      "`",
      p_var,
      "` is recorded on ",
      sum(filled),
      " row",
      if (sum(filled) > 1L) "s",
      " whose previous visit has no exactly observed state (first: `",
      id_var,
      "` = ",
      s_id[which(filled)[[1L]]],
      "). Set `",
      p_var,
      "` to `NA` on the row after each visit with a missing state or a ",
      "range of states: the model sums over the states the patient can have ",
      "been in, so a filled-in value, such as the last observed state, would ",
      "be wrong."
    )
  }
  dangling <- !continues & !s_prev_known & same_patient
  if (any(dangling)) {
    mostr_abort(
      "`",
      p_var,
      "` is missing on ",
      sum(dangling),
      " row",
      if (sum(dangling) > 1L) "s",
      " although the patient's previous row has an observed state (first: `",
      id_var,
      "` = ",
      s_id[which(dangling)[[1L]]],
      "). Each patient needs one row per visit, in time order, with `",
      p_var,
      "` equal to the state on the row before; add a row with a missing ",
      "state for every visit that was not observed, or use ",
      "`missing_states = \"drop\"` to leave out all rows with a missing value."
    )
  }

  # With `start` (positions of allowed starting states), a patient's first row
  # whose previous state is missing begins a mixed-start stretch even when its
  # own state is exact (a one-step stretch; the next row then has a recorded
  # previous state and stays an ordinary observed transition). Without `start`,
  # leading rows without a known previous state are orphan runs and dropped.
  mixed_start_row <- !is.null(start) & !same_patient & !s_prev_known
  in_stretch <- continues | !s_exact | mixed_start_row
  starts <- in_stretch & !continues
  run <- cumsum(starts)
  run[!in_stretch] <- 0L
  if (is.null(start)) {
    # A patient's first rows can't be used until a previous state is known:
    # the model has no distribution for a state without a previous state.
    orphan_runs <- run[starts & !s_prev_known]
    in_stretch[run %in% orphan_runs] <- FALSE
  }

  # Steps at the end of a stretch that allow every state say nothing: the
  # probabilities of all states sum to 1.
  uninformative <- in_stretch & lo[ord] == 1L & hi[ord] == n_states
  if (any(uninformative)) {
    last_informative <- tapply(
      seq_len(n)[in_stretch & !uninformative],
      run[in_stretch & !uninformative],
      max
    )
    cut_after <- last_informative[as.character(run)]
    cut_after[is.na(cut_after)] <- 0L
    in_stretch <- in_stretch & seq_len(n) <= cut_after
  }

  step_position <- which(in_stretch)
  step_data_row <- ord[step_position]
  n_steps <- length(step_position)
  step_run <- match(run[step_position], unique(run[step_position]))
  is_first <- !duplicated(step_run)

  if (any(!is.na(data[[p_var]][step_data_row[is_first]]) &
    is.na(match(as.character(data[[p_var]][step_data_row[is_first]]), labels)))) {
    mostr_abort(
      "`",
      p_var,
      "` holds values that are not states of the response."
    )
  }

  step_weight <- if (is.null(weights)) rep(1, n_steps) else weights[step_data_row]
  # Compared with the weight of the run's first step: one vectorised
  # comparison instead of a function call per run.
  if (n_steps && any(step_weight != step_weight[is_first][step_run])) {
    mostr_abort(
      "Row weights must be the same on all rows of a run of visits with ",
      "unobserved states, because the model has one likelihood term for ",
      "the whole run. Use one weight per patient."
    )
  }

  list(
    data = data,
    labels = labels,
    absorb = as.integer(absorb),
    start = if (!is.null(start)) as.integer(start),
    id_var = id_var,
    p_var = p_var,
    id = id,
    exact = exact,
    step_lo = lo[step_data_row],
    step_hi = hi[step_data_row],
    step_weight = step_weight,
    step_run = step_run,
    is_first = is_first,
    first_mixed = !previous_known[step_data_row[is_first]],
    step_data_rows = step_data_row,
    n_steps_total = n_steps
  )
}

# The design rows of the stretches laid out by `markov_path_layout()`, and
# the plan for `cpp_path_loglik()`, `cpp_mostr_path_fit()`,
# `cpp_mostr_nonpo_path_fit()`, and `bmostr`.
#
# `design` takes a data frame of expanded step rows and returns either:
# - a numeric matrix `X` (pure PO or `s()`-only models), or
# - `list(X_loc = <matrix>, Z_npo = <matrix>)` (models with `non_po` terms).
# When `Z_npo` has > 0 columns, distinct `Z_npo` rows are deduplicated into
# `plan$z_gap` with indices `plan$stretch_first_z_row` and `plan$step_z_rows`.
#
# `cluster`, when supplied (e.g. patient index for `mostr_nonpo` `J_cluster`
# or random-effect group for `bmostr`), prevents merging stretches from
# different clusters and stores `plan$stretch_cluster`.
markov_path_plan_design <- function(
  layout,
  design,
  additive = TRUE,
  cluster = NULL,
  start_weights = NULL
) {
  data <- layout$data
  labels <- layout$labels
  absorb <- layout$absorb
  n_states <- length(labels)
  p_var <- layout$p_var
  id <- layout$id
  step_lo <- layout$step_lo
  step_hi <- layout$step_hi
  step_run <- layout$step_run
  is_first <- layout$is_first
  step_data_row <- layout$step_data_rows
  n_steps <- layout$n_steps_total

  if (!n_steps) {
    plan <- markov_empty_path_plan(labels, absorb)
    if (!is.null(cluster)) {
      plan$stretch_cluster <- integer()
    }
    return(plan)
  }

  first_steps <- which(is_first)
  first_mixed <- layout$first_mixed %||% rep(FALSE, length(first_steps))
  has_mixed <- any(first_mixed)
  known_idx <- which(!first_mixed)
  mixed_idx <- which(first_mixed)
  known_first_steps <- first_steps[known_idx]
  mixed_first_steps <- first_steps[mixed_idx]

  mixed_weights <- NULL
  mixed_cand_step <- integer()
  mixed_cand_state <- integer()
  if (has_mixed) {
    mixed_ids <- id[step_data_row[mixed_first_steps]]
    mixed_weights <- markov_resolve_plan_start_weights(
      start_weights = start_weights,
      mixed_ids = mixed_ids,
      mixed_rows = step_data_row[mixed_first_steps],
      n_data = nrow(data),
      n_states = n_states
    )
    mixed_states_list <- lapply(
      seq_len(nrow(mixed_weights)),
      function(k) which(mixed_weights[k, ] > 0)
    )
    mixed_cand_step <- rep(mixed_first_steps, lengths(mixed_states_list))
    mixed_cand_state <- unlist(mixed_states_list, use.names = FALSE)
  }

  later <- which(!is_first)
  later_cand_step <- integer()
  later_cand_state <- integer()
  if (length(later)) {
    before_lo <- step_lo[later - 1L]
    before_hi <- step_hi[later - 1L]
    width <- before_hi - before_lo + 1L
    later_cand_step <- rep(later, width)
    later_cand_state <- sequence(width, from = before_lo)
    keep <- !later_cand_state %in% absorb
    later_cand_step <- later_cand_step[keep]
    later_cand_state <- later_cand_state[keep]
  }
  candidate_step <- c(mixed_cand_step, later_cand_step)
  candidate_state <- c(mixed_cand_state, later_cand_state)
  # Rows are taken column by column to avoid `[.data.frame` rowname overhead.
  take <- c(step_data_row[known_first_steps], step_data_row[candidate_step])
  expanded <- lapply(data, function(column) {
    if (is.null(dim(column))) column[take] else column[take, , drop = FALSE]
  })
  attr(expanded, "row.names") <- .set_row_names(length(take))
  class(expanded) <- "data.frame"
  if (length(candidate_step)) {
    rows <- length(known_first_steps) + seq_along(candidate_step)
    expanded[[p_var]][rows] <- markov_previous_state_values(
      labels[candidate_state],
      data[[p_var]]
    )
  }

  des_raw <- if (length(take)) design(expanded) else NULL
  x_all <- NULL
  z_all <- NULL
  if (is.list(des_raw) && !is.data.frame(des_raw)) {
    x_all <- des_raw$X_loc
    z_all <- des_raw$Z_npo
  } else {
    x_all <- des_raw
  }
  has_npo <- !is.null(z_all) && is.matrix(z_all) && ncol(z_all) > 0L

  bad_x <- if (!is.null(x_all) && anyNA(x_all)) {
    which(rowSums(is.na(x_all)) > 0)
  } else {
    integer()
  }
  bad_z <- if (has_npo && anyNA(z_all)) {
    which(rowSums(is.na(z_all)) > 0)
  } else {
    integer()
  }
  bad_rows <- unique(take[c(bad_x, bad_z)])
  if (length(bad_rows)) {
    mostr_abort(
      "A visit with an unobserved state needs every predictor of the model, ",
      "because the model predicts the transitions into and out of it. ",
      length(bad_rows),
      " such row",
      if (length(bad_rows) > 1L) "s have" else " has",
      " a missing predictor (first: `",
      layout$id_var,
      "` = ",
      id[bad_rows[[1L]]],
      "). Fill in the predictors, or remove the patient's rows from that ",
      "visit on."
    )
  }

  known_first_prev <- match(
    as.character(data[[p_var]][step_data_row[known_first_steps]]),
    labels
  )
  first_prev <- integer(length(first_steps))
  first_prev[known_idx] <- known_first_prev
  row_step <- c(known_first_steps, candidate_step)
  row_prev <- c(known_first_prev, candidate_state)
  split_design <- if (additive && !is.null(x_all) && ncol(x_all) > 0L) {
    markov_additive_design(x_all, row_step, row_prev, n_states)
  }

  first_row <- integer(length(first_steps))
  step_rows <- matrix(0L, n_steps, n_states)
  if (is.null(split_design)) {
    x_prev <- NULL
    design_row <- markov_distinct_rows(x_all)
    x_gap <- x_all[!duplicated(design_row), , drop = FALSE]
    if (length(known_idx)) {
      first_row[known_idx] <- design_row[seq_along(known_idx)]
    }
    if (length(candidate_step)) {
      step_rows[cbind(candidate_step, candidate_state)] <-
        design_row[length(known_idx) + seq_along(candidate_step)]
    }
    start_key <- first_row
  } else {
    x_prev <- split_design$prev
    base_row <- markov_distinct_rows(split_design$base)
    x_gap <- split_design$base[!duplicated(base_row), , drop = FALSE]
    step_base <- integer(n_steps)
    step_base[split_design$base_step] <- base_row
    if (length(known_idx)) {
      first_row[known_idx] <- step_base[known_first_steps]
    }
    if (length(candidate_step)) {
      step_rows[cbind(candidate_step, candidate_state)] <-
        step_base[candidate_step]
    }
    start_key <- (first_row - 1L) * n_states + first_prev
  }
  rownames(x_gap) <- NULL
  storage.mode(x_gap) <- "double"
  if (!is.null(x_prev)) {
    storage.mode(x_prev) <- "double"
  }

  # Optional Z_npo row deduplication for `non_po` models.
  z_gap <- NULL
  first_z_row <- integer()
  step_z_rows <- matrix(0L, 0L, 0L)
  if (has_npo) {
    z_row_idx <- markov_distinct_rows(z_all)
    z_gap <- unname(z_all[!duplicated(z_row_idx), , drop = FALSE])
    storage.mode(z_gap) <- "double"
    first_z_row <- integer(length(first_steps))
    step_z_rows <- matrix(0L, n_steps, n_states)
    if (length(known_idx)) {
      first_z_row[known_idx] <- z_row_idx[seq_along(known_idx)]
    }
    if (length(candidate_step)) {
      step_z_rows[cbind(candidate_step, candidate_state)] <-
        z_row_idx[length(known_idx) + seq_along(candidate_step)]
    }
  }

  distinct_sw <- NULL
  instance_sw <- integer(length(first_steps))
  if (has_mixed) {
    sw_group <- markov_distinct_rows(mixed_weights)
    distinct_sw <- unname(mixed_weights[!duplicated(sw_group), , drop = FALSE])
    storage.mode(distinct_sw) <- "double"
    instance_sw[mixed_idx] <- sw_group
    mixed_key_row <- integer(length(first_steps))
    mixed_key_row[known_idx] <- start_key[known_idx]
    first_pos_col <- apply(mixed_weights > 0, 1L, which.max)
    mixed_key_row[mixed_idx] <- step_rows[cbind(mixed_first_steps, first_pos_col)]
    start_key <- data.table::frankv(
      list(instance_sw, mixed_key_row),
      ties.method = "dense"
    )
  }
  if (has_npo) {
    start_key <- data.table::frankv(
      list(start_key, first_z_row),
      ties.method = "dense"
    )
  }
  first_cluster <- NULL
  if (!is.null(cluster)) {
    first_cluster <- as.integer(cluster[step_data_row[first_steps]])
    start_key <- data.table::frankv(
      list(start_key, first_cluster),
      ties.method = "dense"
    )
  }

  # Keep each distinct stretch once: same design rows (X and Z_npo), same ranges.
  instance_key <- as.character(start_key)
  shared <- start_key %in% start_key[duplicated(start_key)]
  if (any(shared)) {
    in_shared <- shared[step_run]
    step_key_parts <- c(
      list(step_lo[in_shared], step_hi[in_shared]),
      asplit(step_rows[in_shared, , drop = FALSE], 2L),
      if (has_npo) asplit(step_z_rows[in_shared, , drop = FALSE], 2L)
    )
    step_key <- do.call(paste, c(step_key_parts, list(sep = ",")))
    instance_key[shared] <- paste(
      start_key[shared],
      vapply(
        split(step_key, step_run[in_shared]),
        paste,
        character(1),
        collapse = "|"
      )
    )
  }
  stretch <- match(instance_key, unique(instance_key))
  representative <- which(!duplicated(stretch))
  instance_steps <- split(seq_len(n_steps), step_run)
  kept_steps <- unlist(instance_steps[representative], use.names = FALSE)
  n_per <- lengths(instance_steps[representative])
  instance_weight <- layout$step_weight[first_steps]

  plan <- list(
    labels = labels,
    absorb = as.integer(absorb),
    layout = if (is.null(x_prev)) "general" else "additive",
    x_gap = x_gap,
    x_prev = x_prev,
    z_gap = z_gap,
    stretch_first_row = as.integer(first_row[representative]),
    stretch_first_z_row = if (has_npo) as.integer(first_z_row[representative]) else integer(),
    stretch_first_prev = as.integer(first_prev[representative]),
    stretch_first_step = as.integer(cumsum(c(1L, n_per[-length(n_per)]))),
    stretch_n_steps = as.integer(n_per),
    stretch_weight = as.numeric(rowsum(instance_weight, stretch)[, 1L]),
    step_lo = as.integer(step_lo[kept_steps]),
    step_hi = as.integer(step_hi[kept_steps]),
    step_rows = step_rows[kept_steps, , drop = FALSE],
    step_z_rows = if (has_npo) step_z_rows[kept_steps, , drop = FALSE] else matrix(0L, 0L, 0L),
    start_weights = distinct_sw,
    stretch_start_weight = if (has_mixed) {
      as.integer(instance_sw[representative])
    } else {
      integer()
    },
    instances = data.frame(
      stretch = stretch,
      id = id[step_data_row[first_steps]],
      weight = instance_weight,
      mixed = first_mixed,
      stringsAsFactors = FALSE
    ),
    step_data_rows = step_data_row,
    kept_step_data_rows = as.integer(step_data_row[kept_steps]),
    n_steps_total = n_steps
  )
  if (!is.null(first_cluster)) {
    plan$stretch_cluster <- first_cluster[representative]
  }
  plan
}

# Resolve `start_weights` into an `m_mixed x n_states` matrix for the mixed
# stretches of `markov_path_plan_design()`. Accepts a length-K numeric vector
# (shared by all mixed stretches) or a K-column matrix keyed by patient ID
# (rownames) or aligned with `data`.
markov_resolve_plan_start_weights <- function(
  start_weights,
  mixed_ids,
  mixed_rows,
  n_data,
  n_states
) {
  n_mixed <- length(mixed_ids)
  if (is.null(start_weights)) {
    mostr_abort(
      "Internal error: `start_weights` is required for mixed-start stretches."
    )
  }
  if (is.matrix(start_weights)) {
    if (ncol(start_weights) != n_states) {
      mostr_abort("Internal error: `start_weights` must have one column per state.")
    }
    rn <- rownames(start_weights)
    out <- if (!is.null(rn)) {
      idx <- match(mixed_ids, rn)
      if (anyNA(idx)) {
        mostr_abort(
          "Internal error: missing starting-state weights for patient(s): ",
          paste(utils::head(mixed_ids[is.na(idx)], 5L), collapse = ", "),
          "."
        )
      }
      start_weights[idx, , drop = FALSE]
    } else if (nrow(start_weights) == n_data) {
      start_weights[mixed_rows, , drop = FALSE]
    } else if (nrow(start_weights) == 1L) {
      start_weights[rep(1L, n_mixed), , drop = FALSE]
    } else {
      mostr_abort("Internal error: `start_weights` cannot be aligned to mixed stretches.")
    }
  } else if (is.numeric(start_weights) && length(start_weights) == n_states) {
    out <- matrix(
      rep(as.numeric(start_weights), each = n_mixed),
      nrow = n_mixed,
      ncol = n_states
    )
  } else {
    mostr_abort(
      "Internal error: `start_weights` must be a length-K vector or K-column matrix."
    )
  }
  storage.mode(out) <- "double"
  out
}

# Whether the design rows `x` split exactly into a part that depends on the
# step only and a part that depends on the previous state only.
markov_additive_design <- function(x, row_step, row_prev, n_states) {
  first_of_step <- match(row_step, row_step)
  varies <- colSums(x != x[first_of_step, , drop = FALSE]) > 0
  if (!any(varies)) {
    return(NULL)
  }
  first_of_prev <- match(row_prev, row_prev)
  if (any(x[, varies, drop = FALSE] != x[first_of_prev, varies, drop = FALSE])) {
    return(NULL)
  }
  base_rows <- which(!duplicated(row_step))
  base <- x[base_rows, , drop = FALSE]
  base[, varies] <- 0
  prev <- matrix(0, n_states, ncol(x))
  prev_rows <- which(!duplicated(row_prev))
  prev[row_prev[prev_rows], varies] <- x[prev_rows, varies, drop = FALSE]
  list(base = unname(base), base_step = row_step[base_rows], prev = prev)
}

markov_empty_path_plan <- function(labels, absorb) {
  list(
    labels = labels,
    absorb = as.integer(absorb),
    layout = "general",
    x_gap = NULL,
    x_prev = NULL,
    z_gap = NULL,
    stretch_first_row = integer(),
    stretch_first_z_row = integer(),
    stretch_first_prev = integer(),
    stretch_first_step = integer(),
    stretch_n_steps = integer(),
    stretch_weight = numeric(),
    step_lo = integer(),
    step_hi = integer(),
    step_rows = matrix(0L, 0L, length(labels)),
    step_z_rows = matrix(0L, 0L, 0L),
    start_weights = NULL,
    stretch_start_weight = integer(),
    instances = data.frame(
      stretch = integer(),
      id = character(),
      weight = numeric(),
      mixed = logical(),
      stringsAsFactors = FALSE
    ),
    step_data_rows = integer(),
    kept_step_data_rows = integer(),
    n_steps_total = 0L
  )
}

# State labels as values of the previous-state column, which the model reads
# as a factor, a number or text.
markov_previous_state_values <- function(labels, prototype) {
  if (is.factor(prototype)) {
    missing_levels <- setdiff(labels, levels(prototype))
    if (length(missing_levels)) {
      mostr_abort(
        "The previous-state column has no level for the state",
        if (length(missing_levels) > 1L) "s " else " ",
        paste(missing_levels, collapse = ", "),
        ", which a patient can have been in at an unobserved visit."
      )
    }
    return(factor(
      labels,
      levels = levels(prototype),
      ordered = is.ordered(prototype)
    ))
  }
  if (is.numeric(prototype)) {
    return(as.numeric(labels))
  }
  labels
}

# For each row of the numeric matrix `x`, the number of the distinct row it
# equals, numbered in order of first appearance.
markov_distinct_rows <- function(x) {
  if (nrow(x) == 0L) {
    return(integer())
  }
  if (ncol(x) == 0L) {
    return(rep.int(1L, nrow(x)))
  }
  weights <- sqrt(seq_len(ncol(x)) + 0.5)
  key <- numeric(nrow(x))
  for (j in seq_len(ncol(x))) {
    key <- key + x[, j] * weights[[j]]
  }
  group <- match(key, unique(key))
  first <- which(!duplicated(group))
  if (!identical(unname(x[first[group], , drop = FALSE]), unname(x))) {
    rank <- data.table::frankv(
      data.table::as.data.table(x),
      ties.method = "dense"
    )
    group <- match(rank, unique(rank))
  }
  group
}
