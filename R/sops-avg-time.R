# Average time in states and inference through the average-SOP engines.

#' Calculate Average Total Time in States
#'
#' Estimates the average total time spent in each state over the requested
#' follow-up period, including time accumulated across repeated visits to a
#' state. With `variables = NULL`, averages over participants using their observed
#' starting states and covariates. Supply `variables` to calculate averages
#' under specified counterfactual scenarios. [state_time()] gives each
#' participant's time before averaging.
#'
#' @inheritParams avg_sops
#' @inheritParams avg_comparisons
#' @param variables Optional covariates to set before averaging: a named list
#'   of values, for example `list(tx = c(0, 1))` for average times under each
#'   treatment, or bare names such as `"tx"`, whose values are chosen as in
#'   [avg_sops()]. The default, `NULL`, uses each participant's observed
#'   covariates. The model's time column and its `gap_var` column cannot be
#'   set: they are set at each visit from `times`, and `time_map` gives the
#'   elapsed time of each visit.
#' @param by How to average, as in the marginaleffects package. `TRUE` (the
#'   default) averages over all profiles, and a character vector of column
#'   names averages within the groups those columns define, using each
#'   profile's observed values. A `by` column must have no missing values
#'   among the averaged profiles; drop or impute those participants first, in
#'   `newdata` or in the data given to [mostm()]. As in [avg_sops()], `by`
#'   cannot name a
#'   variable that `variables` also sets; copy the column first, for example
#'   `newdata$observed_tx <- newdata$tx`, and use `by = "observed_tx"`.
#'   `FALSE` or `NULL` does not average and returns the [state_time()] result,
#'   one total per profile, value of `variables`, and state set.
#' @param state_sets States to summarize. `NULL` returns every state separately.
#'   A vector pools its states into one total; a named list returns one total
#'   per named state set, for example
#'   `list(home = "1", hospital = c("2", "3"))`. Names must be unique. With
#'   `time_map` and `baseline_time`, the states also include any starting
#'   state that never occurs as an outcome; see Details.
#' @param times Required. The consecutive visits to include, in increasing
#'   order and each listed once, for example `times = 1:30`. Each value is one
#'   transition, so leaving out visits does not skip time; see the section
#'   "Choosing visits". To total time over only part of follow-up, request
#'   every visit and select the period with `time_map` and `target_times`.
#'   Numeric time variables use numeric values; factor-valued visit indices use
#'   fitted visit levels.
#' @param time_map Optional named numeric vector or data frame giving the
#'   elapsed time of each visit label, for example
#'   `c("1" = 3, "2" = 7, "3" = 14)` for visits on days 3, 7, and 14. Supplying
#'   it measures time on this elapsed-time scale instead of counting visits.
#' @param baseline_time Elapsed time at which participants are in their starting
#'   state, used only with `time_map`. The default `0` means that totals are
#'   counted from time 0, when each participant is in their starting state. Set it
#'   to `NULL` to count from the first mapped visit instead. Supplying a value
#'   without `time_map` is an error.
#' @param target_times Optional numeric vector of elapsed times, requiring
#'   `time_map`. Probabilities are linearly interpolated at these times and
#'   totals are the area under the resulting curve (trapezoidal rule), so the
#'   totals cover the period from the first to the last of these times. When
#'   omitted, the times are `baseline_time` followed by the mapped visit times,
#'   covering the whole period from the starting state to the last visit; with
#'   `baseline_time = NULL`, they are the mapped visit times only. Supply, for
#'   example, `target_times = 7:28` to total only days 7 to 28.
#' @param posterior_summary Summary of total-time posterior draws for `borm`:
#'   `"mean"` or `"median"`.
#' @param return_draws Logical. If `TRUE`, retain simulation or posterior
#'   time-total draws for [get_draws()]. Defaults to `FALSE`.
#'
#' @return A data frame of class `markov_avg_state_time`, with `state_set`, any
#'   counterfactual and grouping columns, and `estimate` (average total time).
#'   Rows follow the order of `state_sets`. If supplied, `time_unit` is
#'   included as a label; it does not rescale time. When `ci = TRUE` (the
#'   default for frequentist models) or for `borm`, `std.error`, `conf.low`, and
#'   `conf.high` are returned directly. For frequentist models, the default
#'   intervals reflect conditional variance (model coefficient uncertainty
#'   holding the averaged profiles fixed) and the object carries attributes
#'   `n_draws`, `n_successful`, and `n_crossed_draws`. Pass the result to
#'   [inferences()] to replace frequentist intervals with another method (such
#'   as unconditional variance via `method = "delta"`, `"bootstrap"`, or
#'   `"fwb"`).
#'
#' @details
#' Without `time_map`, each requested visit counts as one unit of time: the
#' total for a state is the sum of its occupancy probabilities over the
#' requested visits. For example, with `times = 1:30` and daily visits, the
#' total is the expected number of days spent in the state.
#'
#' With `time_map`, visits are placed on the elapsed-time scale. Occupancy
#' probabilities are joined by straight lines between the mapped times, and
#' the total is the area under that curve. By default the curve starts at
#' `baseline_time`, where each participant is in their observed starting state, so
#' the interval before the first visit is included. For example, with visits
#' on days 3, 7, 14, and 28 and `baseline_time = 0`, totals cover days 0 to 28.
#'
#' Some participants may start in a state that never occurs as an outcome, for
#' example a screening state that exists only at admission. The model does not
#' predict such a state, so it has no occupancy probabilities at the visits,
#' but participants spend the time from `baseline_time` to the first visit
#' partly in it. With `time_map` and `baseline_time`, such a state therefore
#' gets its own total: its probability is the share of participants who start in
#' it at `baseline_time` and 0 at every visit. For example, if a quarter of
#' the participants start in it and the first visit is on day 3, its total is
#' 0.25 times 3 / 2 = 0.375 days. `state_sets` may name it, and the totals of
#' all states add up to the whole period. Without `time_map`, or with
#' `baseline_time = NULL`, the totals cover the visits only and such a state
#' is not part of the results.
#'
#' The average gives every profile the same weight. Case weights given to
#' [mostm()] with `weights` are used only to fit the model, not in this
#' average, so the result is not the same as repeating each participant according
#' to their weight.
#'
#' For frequentist models, `ci = TRUE` (the default) computes
#' conditional-variance confidence intervals directly via multivariate-normal
#' coefficient simulation (`method = "mvn"`). Set `ci = FALSE` for point
#' estimates only, or pass the result to [inferences()] to replace them with
#' another method. Its methods differ in which sources of uncertainty they include:
#' * `method = "mvn"` (the default) draws model coefficients from their
#'   estimated multivariate normal distribution and keeps the participants, and
#'   therefore their starting states and covariates, fixed (conditional
#'   variance).
#' * `method = "delta"` provides deterministic analytical standard errors and
#'   symmetric normal (Wald) confidence intervals for first-order full
#'   proportional-odds frequentist models (without `by`). Its default
#'   `vcov = "unconditional"` accounts for both coefficient estimation and
#'   participant sampling (including observed starting states);
#'   `vcov = "conditional"` treats starting states and covariates as given.
#'   Supplied `newdata`, case weights, and counterfactual starting states
#'   require conditional variance.
#' * `method = "bootstrap"` and `method = "fwb"` (fractional weighted
#'   bootstrap) refit the model on resampled or re-weighted participants,
#'   accounting for both coefficient estimation and participant sampling
#'   (unconditional variance) when `newdata` is omitted. When `variables`
#'   sets the previous-state variable (a counterfactual starting state), only
#'   conditional variance (`method = "delta", vcov = "conditional"` or
#'   `method = "mvn"`) is supported.
#'
#' Each of these methods, and posterior summaries for `borm` models, first
#' converts every draw of occupancy probabilities into time totals and then
#' summarizes the totals, rather than adding up separately summarized
#' probabilities. Use [get_draws()] to inspect the draws when they have been
#' retained with `return_draws = TRUE`.
#'
#' @inheritSection sops Choosing visits
#' @inheritSection sops Settings taken from the fit
#'
#' @seealso [avg_sops()], [state_time()], [avg_comparisons()], [inferences()]
#' @examples
#' # 200 simulated participants followed for 14 days. States 1 and 2 are outside
#' # hospital, states 3 to 7 in hospital, and state 8, death, is absorbing.
#' trajectories <- sim_markov("actt2", n = 200, times = 1:14, seed = 1)
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#' fit <- mostm(
#'   ordered(y) ~ yprev + rms::rcs(time, 3) + tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8"
#' )
#'
#' # Expected number of days in each state over days 1 to 14, averaged over
#' # the fitted participants' own starting states and treatments, with default
#' # multivariate-normal intervals (20 draws here for speed; leave
#' # n_draws = NULL for the default 4096 draws in an analysis)
#' avg_state_time(fit, times = 1:14, n_draws = 20, seed = 1)
#'
#' # Days outside hospital and days in hospital, with all participants under
#' # control and then all under treatment
#' avg_state_time(
#'   fit,
#'   variables = list(tx = c(0, 1)),
#'   state_sets = list(home = c("1", "2"), hospital = as.character(3:7)),
#'   times = 1:14,
#'   time_unit = "days",
#'   n_draws = 20,
#'   seed = 1
#' )
#'
#' @export
avg_state_time <- function(
  model,
  newdata = NULL,
  variables = NULL,
  state_sets = NULL,
  by = TRUE,
  times,
  time_map = NULL,
  baseline_time = 0,
  target_times = NULL,
  time_unit = NULL,
  include_re = FALSE,
  ci = TRUE,
  n_draws = NULL,
  seed = NULL,
  posterior_summary = c("mean", "median"),
  conf_level = 0.95,
  conf_type = "auto",
  return_draws = FALSE,
  ...
) {
  check_unused_dots(...)
  stop_include_re_without_borm(model, include_re)
  validate_state_time_arguments(
    times,
    baseline_time = baseline_time,
    baseline_time_supplied = !missing(baseline_time),
    time_map = time_map,
    target_times = target_times,
    time_unit = time_unit,
    fn = "avg_state_time()"
  )
  posterior_summary <- match.arg(posterior_summary)
  by_choice <- resolve_by_choice(by)
  if (!by_choice$average) {
    # `baseline_time` is passed on only if supplied, because supplying it
    # without `time_map` is an error.
    return(do.call(
      state_time,
      c(
        list(
          model = model,
          newdata = newdata,
          variables = variables,
          state_sets = state_sets,
          by = FALSE,
          times = times,
          time_map = time_map,
          target_times = target_times,
          time_unit = time_unit,
          include_re = include_re,
          ci = ci,
          n_draws = n_draws,
          seed = seed,
          posterior_summary = posterior_summary,
          conf_level = conf_level,
          conf_type = conf_type,
          return_draws = return_draws
        ),
        if (!missing(baseline_time)) list(baseline_time = baseline_time),
        list(...)
      )
    ))
  }
  # From here on, `by` holds the grouping columns, or `NULL` to average over
  # all profiles.
  by <- by_choice$by
  validate_markov_model(model)
  ci_cfg <- validate_prediction_ci_args(
    model = model,
    ci = ci,
    n_draws = n_draws,
    conf_type = conf_type,
    seed = seed,
    return_draws = return_draws
  )
  n_draws <- ci_cfg$n_draws
  settings <- resolve_markov_settings(model)
  variables <- resolve_prediction_variables(
    variables,
    model,
    newdata,
    settings
  )
  stop_by_names_set_variable(by, variables, "avg_state_time()")
  reserved <- intersect(
    c(names(variables), by),
    c("state_set", if (!is.null(time_unit)) "time_unit")
  )
  if (length(reserved)) {
    mostr_abort(
      "Grouping or counterfactual variables use reserved output names: ",
      paste(reserved, collapse = ", "),
      ". Rename these variables."
    )
  }
  if (!is.null(state_sets)) {
    validate_avg_time_state_sets(state_sets)
  }
  extra_args <- list(...)
  conf_level <- validate_conf_level(conf_level)

  # Direct matrix reduction for `borm`: avoids materializing `[D * G * T * K]`
  # tidy SOP draw tables and running tidy `interpolate_sops()`.
  if (is_borm_model(model) && can_use_matrix_fast_path(model)) {
    prep <- prepare_avg_sops_inputs(
      model = model,
      newdata = newdata,
      variables = variables,
      by = by,
      times = times,
      settings = settings,
      include_re = include_re,
      fn = "avg_state_time()"
    )
    resolved_times <- resolve_sop_times(
      model,
      prep$newdata_expanded,
      times,
      settings$time_var,
      default = "unique"
    )$times
    rt <- compile_real_time_integration_weights(
      times = resolved_times,
      time_map = time_map,
      baseline_time = baseline_time,
      target_times = target_times
    )
    if (!is.null(rt)) {
      state_sets_norm <- normalize_comparison_state_sets(
        state_sets,
        summary_state_labels_from_inputs(
          settings,
          prep$variables,
          prep$baseline_data,
          time_map,
          baseline_time
        )
      )
      draw_indices <- select_posterior_draws(
        sops_model_fit(model),
        n_draws,
        seed
      )
      avg_res <- predict_avg_sops_draws_matrix(
        model = model,
        newdata_expanded = prep$newdata_expanded,
        grid = prep$grid,
        variables = prep$variables,
        by = prep$by,
        times = resolved_times,
        settings = settings,
        draw_indices = draw_indices,
        include_re = include_re,
        draw_chunk_size = mostr_option("borm_avg_chunk_size")
      )
      red <- reduce_avg_sops_draw_matrix(
        draw_values = avg_res$draw_values,
        group_setup = avg_res$group_setup,
        times = avg_res$times,
        y_levels = avg_res$y_levels,
        baseline_data = prep$baseline_data,
        variables = prep$variables,
        by = prep$by,
        settings = settings,
        mode = "avg_state_time",
        estimand = "time_in_state",
        state_sets = state_sets_norm,
        time_map = time_map,
        baseline_time = baseline_time,
        target_times = target_times,
        time_unit = time_unit
      )
      if (!is.null(red)) {
        stats <- summarize_posterior_draw_matrix(
          red$draw_values,
          posterior_summary = posterior_summary,
          conf_level = conf_level
        )
        result <- order_estimate_columns(cbind(red$cells, stats))
        args <- list(
          state_sets = state_sets_norm,
          time_map = time_map,
          baseline_time = baseline_time,
          target_times = target_times,
          time_unit = time_unit,
          include_re = include_re,
          n_draws = n_draws,
          seed = seed,
          posterior_summary = posterior_summary,
          extra_args = extra_args
        )
        draws_df <- if (isTRUE(return_draws)) {
          posterior_draw_matrix_to_df(red$draw_values, red$cells, draw_indices)
        } else {
          NULL
        }
        result <- set_sops_attrs(
          result,
          class_name = "markov_avg_state_time",
          model = model,
          call_args = sops_call_args(
            avg_res$times,
            include_re = include_re,
            n_draws = n_draws,
            seed = seed,
            posterior_summary = posterior_summary,
            conf_level = conf_level
          ),
          settings = settings,
          newdata_orig = prep$newdata_orig,
          avg_args = list(
            variables = prep$variables,
            by = prep$by,
            times = avg_res$times
          ),
          extra_attrs = list(
            method = "posterior",
            engine = "posterior",
            n_draws = length(draw_indices),
            draw_ids = draw_indices,
            conf_level = conf_level,
            posterior_summary = posterior_summary,
            draws = draws_df,
            newdata_pred = prep$newdata_expanded,
            refit_data = prep$refit_data,
            newdata_supplied = prep$newdata_supplied,
            follow_up = red$follow_up,
            time_args = args
          )
        )
        return(result)
      }
    }
    avg <- avg_comparison_replay_avg_sops(
      model = model,
      newdata = newdata,
      variables = variables,
      by = by,
      times = times,
      settings = settings,
      include_re = include_re,
      n_draws = n_draws,
      seed = seed,
      posterior_summary = posterior_summary,
      conf_level = conf_level,
      return_draws = TRUE,
      extra_args = extra_args,
      warn_skipped_visits = FALSE
    )
  } else {
    avg <- avg_comparison_replay_avg_sops(
      model = model,
      newdata = newdata,
      variables = variables,
      by = by,
      times = times,
      settings = settings,
      include_re = include_re,
      n_draws = n_draws,
      seed = seed,
      posterior_summary = posterior_summary,
      conf_level = conf_level,
      return_draws = is_borm_model(model),
      extra_args = extra_args
    )
  }
  state_sets <- normalize_comparison_state_sets(
    state_sets,
    summary_state_labels(avg, time_map, baseline_time)
  )
  args <- list(
    state_sets = state_sets,
    time_map = time_map,
    baseline_time = baseline_time,
    target_times = target_times,
    time_unit = time_unit,
    include_re = include_re,
    n_draws = n_draws,
    seed = seed,
    posterior_summary = posterior_summary,
    extra_args = extra_args
  )
  result <- avg_time_from_sops(avg, args, return_draws)
  result <- set_avg_time_attrs(result, avg, args)
  apply_default_mvn_ci(
    result = result,
    model = model,
    ci = ci_cfg$ci,
    n_draws = ci_cfg$n_draws,
    conf_level = conf_level,
    conf_type = ci_cfg$conf_type,
    null = NULL,
    seed = seed,
    return_draws = return_draws
  )
}

# Checks shared by `avg_state_time()` and `state_time()` that need no
# predictions. `baseline_time_supplied` says whether the caller passed
# `baseline_time`, whose default needs no `time_map`.
validate_state_time_arguments <- function(
  times,
  baseline_time,
  baseline_time_supplied,
  time_map,
  target_times,
  time_unit,
  fn
) {
  if (missing(times) || is.null(times)) {
    mostr_abort("`times` must be supplied to `", fn, "`.")
  }
  if (anyDuplicated(times)) {
    mostr_abort(
      "`times` must not contain duplicate visits; each visit is counted once."
    )
  }
  if (baseline_time_supplied && !is.null(baseline_time) && is.null(time_map)) {
    mostr_abort(
      "`baseline_time` requires `time_map`; without `time_map`, totals sum ",
      "occupancy probabilities at the requested visits."
    )
  }
  if (!is.null(target_times) && is.null(time_map)) {
    mostr_abort("`target_times` requires `time_map` for real-time integration.")
  }
  if (!is.null(target_times) && !length(target_times)) {
    mostr_abort("`target_times` must contain at least one time.")
  }
  if (
    !is.null(time_unit) &&
      (!is.character(time_unit) || length(time_unit) != 1L || is.na(time_unit))
  ) {
    mostr_abort(
      "`time_unit` must be a single non-missing character label or NULL."
    )
  }
  invisible(NULL)
}

# Structural `state_sets` checks that do not need the model's state levels, so
# they can run before predictions. Names mirror
# `normalize_comparison_state_sets()`, which also checks the states themselves.
validate_avg_time_state_sets <- function(state_sets) {
  sets <- if (is.list(state_sets)) state_sets else list(state_sets)
  labels <- names(sets)
  if (!is.list(state_sets) || is.null(labels)) {
    labels <- vapply(
      sets,
      function(states) state_set_label(as.character(states)),
      character(1)
    )
  }
  if (
    !length(sets) ||
      any(lengths(sets) == 0L) ||
      anyNA(unlist(sets, use.names = FALSE)) ||
      anyNA(labels) ||
      any(!nzchar(labels)) ||
      anyDuplicated(labels)
  ) {
    mostr_abort(
      "`state_sets` must contain nonempty state sets with unique, non-missing names."
    )
  }
  invisible(state_sets)
}

replay_avg_time_sops <- function(object, conf_level, return_draws = FALSE) {
  args <- attr(object, "time_args")
  avg_args <- attr(object, "avg_args")
  if (is.null(args) || is.null(avg_args)) {
    mostr_abort("Stored average-time arguments are required for inference.")
  }
  replay_result_avg_sops(object, args, conf_level, return_draws)
}

reduce_avg_time_df <- function(
  data,
  state_sets,
  group_cols,
  value_col,
  real_time
) {
  group_cols <- unique(c(intersect("draw_id", names(data)), group_cols))
  pieces <- lapply(names(state_sets), function(label) {
    out <- reduce_state_time_df(
      data,
      state_sets[[label]],
      value_col,
      group_cols,
      real_time
    )
    out$state_set <- label
    out
  })
  reorder_columns(bind_rows_fill(pieces), c("state_set", group_cols, value_col))
}

avg_time_from_sops <- function(avg, args, return_draws) {
  # The length of follow-up that the totals cover, which
  # `plot_time(scale = "proportion")` divides by: one unit per visit on the
  # visit scale, or the span of the real-time grid that the totals integrate
  # over. In every draw the state totals add up to it, but posterior medians
  # of the totals need not, so their sum is not a substitute.
  follow_up <- length(unique(avg$time))
  if (!is.null(args$time_map)) {
    grid <- comparison_real_time_target_times(
      avg,
      args$time_map,
      args$target_times,
      args$baseline_time
    )
    follow_up <- max(grid) - min(grid)
    avg <- interpolate_sops(
      avg,
      time_map = args$time_map,
      baseline_time = args$baseline_time,
      target_times = grid
    )
  }
  avg_args <- attr(avg, "avg_args")
  group_cols <- unique(c(names(avg_args$variables), avg_args$by))
  real_time <- !is.null(args$time_map)
  result <- reduce_avg_time_df(
    avg,
    args$state_sets,
    group_cols,
    "estimate",
    real_time
  )
  draws <- attr(avg, "draws")
  if (!is.null(draws)) {
    value_col <- sop_draw_value_col(draws)
    reduced <- reduce_avg_time_df(
      draws,
      args$state_sets,
      group_cols,
      value_col,
      real_time
    )
    names(reduced)[names(reduced) == value_col] <- "estimate"
    keys <- c("state_set", group_cols)
    if (identical(attr(avg, "method"), "posterior")) {
      summary <- summarize_comparison_draws(
        reduced,
        keys,
        args$posterior_summary,
        attr(avg, "conf_level")
      )
      # Keep the row order of the point reduction.
      result <- left_join_preserve_order(
        result[, keys, drop = FALSE],
        summary,
        by = keys
      )
    } else {
      ci <- compute_ci_from_draws(
        reduced,
        keys,
        conf_level = attr(avg, "conf_level"),
        conf_type = attr(avg, "conf_type"),
        point_estimates = result
      )
      result <- left_join_preserve_order(result, ci, by = keys)
    }
    if (!is.null(args$time_unit)) {
      reduced$time_unit <- args$time_unit
    }
    if (isTRUE(return_draws)) attr(result, "draws") <- reduced
  }
  if (!is.null(args$time_unit)) {
    result$time_unit <- args$time_unit
  }
  result <- order_estimate_columns(result)
  attr(result, "follow_up") <- follow_up
  result
}

set_avg_time_attrs <- function(result, avg, args) {
  for (name in setdiff(
    names(attributes(avg)),
    c(
      "names",
      "row.names",
      "class",
      "draws",
      "analytical",
      "baseline_anchor_draws"
    )
  )) {
    attr(result, name) <- attr(avg, name)
  }
  attr(result, "time_args") <- args
  class(result) <- c("markov_avg_state_time", "data.frame")
  result
}

inferences_avg_time <- function(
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
  args <- attr(object, "time_args")
  avg_args <- attr(object, "avg_args")
  model <- attr(object, "model")

  if (identical(method, "mvn")) {
    if (is.null(args) || is.null(avg_args)) {
      mostr_abort("Stored average-time arguments are required for inference.")
    }
    newdata_pred <- attr(object, "newdata_pred")
    newdata_orig <- attr(object, "newdata_orig")
    newdata_supplied <- isTRUE(attr(object, "newdata_supplied"))
    settings <- markov_result_settings(object)
    avg_replay <- NULL
    if (is.null(newdata_pred) || is.null(newdata_orig)) {
      avg_replay <- replay_avg_time_sops(object, conf_level)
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

    can_fast <- can_use_matrix_fast_path(model)
    rt <- if (can_fast) {
      compile_real_time_integration_weights(
        times = avg_args$times,
        time_map = args$time_map,
        baseline_time = args$baseline_time,
        target_times = args$target_times
      )
    } else {
      NULL
    }
    use_fast_reduce <- can_fast && !is.null(rt)

    group_cols <- unique(c(names(avg_args$variables), avg_args$by))
    key_cols <- setdiff(names(object), inference_columns())
    object_cells <- as.data.frame(object)[, key_cols, drop = FALSE]
    object_keys <- sop_draw_cell_key(object_cells, key_cols)

    idx_cache <- NULL
    cells_cache <- NULL
    follow_up_cache <- NULL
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
            mode = "avg_state_time",
            estimand = "time_in_state",
            state_sets = args$state_sets,
            time_map = args$time_map,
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
                follow_up_cache <<- red$follow_up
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
        # on the reduced time totals.
        n_batch <- nrow(avg_res$draw_values)
        ok_idx <- which(!avg_res$crossed_draws & !avg_res$failed_draws)
        if (length(ok_idx) == 0L) {
          return(matrix(NA_real_, nrow = n_batch, ncol = nrow(object)))
        }
        draws_df <- tidy_avg_sops_batch_draws(avg_res, ok_idx)
        real_time <- !is.null(args$time_map)
        if (real_time) {
          if (!interp_ready) {
            if (is.null(avg_replay)) {
              avg_replay <<- replay_avg_time_sops(object, conf_level)
            }
            interp_plan <<- prepare_sop_draw_interpolation(
              avg_replay,
              time_map = args$time_map,
              target_times = args$target_times,
              baseline_time = args$baseline_time
            )
            interp_ready <<- TRUE
          }
          follow_up_cache <<- interp_plan$follow_up
          draws_df <- interpolate_sop_draws(
            draws = draws_df,
            time_map = interp_plan$time_map,
            target_times = interp_plan$target_times,
            anchor = interp_plan$anchor,
            normalize = TRUE,
            extra_states = interp_plan$extra_states,
            anchor_states = interp_plan$anchor_states
          )
        } else {
          follow_up_cache <<- length(unique(avg_res$times))
        }
        reduced <- reduce_avg_time_df(
          draws_df,
          args$state_sets,
          group_cols,
          "estimate",
          real_time = real_time
        )
        if (!is.null(args$time_unit)) {
          reduced$time_unit <- args$time_unit
        }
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
    stats <- mvn_res$summary
    result <- object
    result$conf.low <- stats$conf.low
    result$conf.high <- stats$conf.high
    result$std.error <- stats$std.error
    result <- restore_sops_attrs(result, object)
    result <- attach_mvn_result_attrs(
      result,
      mvn_res,
      conf_level = conf_level,
      conf_type = conf_type
    )
    attr(result, "follow_up") <- follow_up_cache %||% attr(object, "follow_up")
    if (isTRUE(return_draws)) {
      attr(result, "draws") <- posterior_draw_matrix_to_df(
        mvn_res$draw_values,
        cells_cache %||% object_cells,
        mvn_res$draw_ids
      )
    }
    return(order_estimate_columns(result))
  }

  avg <- replay_avg_time_sops(object, conf_level)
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
  result <- avg_time_from_sops(avg, args, return_draws)
  set_avg_time_attrs(result, avg, args)
}
