# SOP comparisons for each prediction profile.

#' Comparisons From Markov State Occupancy Probabilities for Each Profile
#'
#' Computes a separate contrast for every prediction profile. Each profile, by
#' default each fitted participant's starting state and covariates, is predicted
#' once with the variable in `variables` set to each requested value. Every
#' later value is then compared with the first value for that same profile.
#' [avg_comparisons()] averages these contrasts over the profiles.
#'
#' @inheritParams avg_comparisons
#' @param newdata Optional data frame of prediction profiles. Each row is one
#'   profile with its own starting state and covariates, and receives its own
#'   comparisons. If `NULL`, uses the starting profiles stored by [mostm()],
#'   one per fitted participant.
#' @param variables The variable to compare: a bare name such as `"tx"`, or a
#'   named list giving its values, such as `list(tx = c(0, 1))`. Each profile
#'   is predicted with the variable set to each value, and the first value is
#'   the reference. See [avg_comparisons()] for the values a bare name selects
#'   and for a variable that the model doesn't use, whose comparisons are 0
#'   (1 for a ratio) with `NA` standard errors, tests and intervals. The
#'   model's time column and its `gap_var` column cannot be compared: they
#'   are set at each visit from `times`.
#' @param by `FALSE` (the default) or `NULL` returns one comparison per
#'   profile. `TRUE` averages the comparisons over all profiles, and a
#'   character vector of column names averages them within the groups those
#'   columns define. Both return the result of [avg_comparisons()] with the
#'   same arguments. A `by` column must have no missing values among the
#'   averaged profiles; drop or impute those participants first. Groups use each
#'   profile's observed values, so naming the
#'   compared variable, for example `by = "tx"`, gives the average effect among
#'   the untreated and among the treated. For
#'   `comparison = "ratio"`, that average is the ratio of the averaged
#'   summaries, not the average of the profiles' ratios.
#' @param return_draws Logical. If `TRUE`, store individual simulation or
#'   posterior draws of each comparison for extraction with [get_draws()].
#'   Defaults to `FALSE`.
#'
#' @return A data frame of class `markov_comparisons` with one row per profile,
#'   comparison level, state set, and (for `estimand = "sop"`) visit:
#'   \item{rowid}{Profile number: the row of `newdata`, or the position of the
#'     participant among the stored starting profiles.}
#'   \item{estimand}{`"sop"`, `"time_in_state"`, or `"time_benefit"`.}
#'   \item{time}{Visit, for `estimand = "sop"`.}
#'   \item{state_set}{Name of the state set. Not used for time benefit.}
#'   \item{term, reference_level, comparison_level}{The compared variable, its
#'     reference value, and the value compared with it.}
#'   \item{contrast, comparison}{A label such as `"1 - 0"`, and whether the
#'     contrast is a `"difference"` or a `"ratio"`.}
#'   \item{(profile columns)}{The profile's covariates and starting state as
#'     observed. The compared variable keeps the profile's observed value, so
#'     results can be summarized, for example, among treated participants.}
#'   \item{estimate}{The comparison for this profile.}
#'   \item{conf.low, conf.high, std.error}{When `ci = TRUE` (or for `borm`
#'     fits), simulation or posterior summaries of the comparison. With
#'     `conf_type = "wald"` and a non-`NULL` `null`, `statistic`, `p.value`, and
#'     `s.value` are also included.}
#'
#'   For frequentist models with `ci = TRUE`, the returned object also carries
#'   attributes `n_draws`, `n_successful`, and `n_crossed_draws`.
#'
#' @details
#' For one profile, write \eqn{S(A, t \mid z)} for the probability that the
#' profile occupies a state in the state set \eqn{A} at visit \eqn{t} when the
#' compared variable is set to \eqn{z}. With reference value \eqn{z_0} and
#' comparison value \eqn{z_1}, `estimand = "sop"` returns
#' \eqn{S(A, t \mid z_1) - S(A, t \mid z_0)}, or their ratio. Time in state
#' adds these probabilities over the requested visits; with `time_map`, it
#' integrates them over real time from `baseline_time`, starting from the
#' profile's starting state, or from the state set in `variables` when it sets
#' the previous state. Time benefit compares the profile's two state
#' distributions at each visit, as described in [avg_comparisons()].
#'
#' For differences and time benefit, the mean of these comparisons over the
#' profiles equals the [avg_comparisons()] estimate. For ratios it does not,
#' because [avg_comparisons()] divides averaged probabilities.
#'
#' For frequentist models, `ci = TRUE` (the default) computes
#' conditional-variance confidence intervals directly via multivariate-normal
#' coefficient simulation (`method = "mvn"`). Set `ci = FALSE` for point
#' estimates only, or pass the result to [inferences()] to replace them with
#' another method. Because each
#' profile's starting state and covariates are held as given, every method
#' reflects uncertainty in the model coefficients only (conditional variance):
#' `method = "mvn"` (the default) and `method = "fwb"` predict every profile
#' under each compared value within each coefficient draw or weighted refit,
#' and compute the comparisons within that draw before forming the intervals;
#' `method = "delta"` propagates analytical derivatives for differences in
#' SOPs or time in state from first-order full proportional-odds models. For
#' the stored profiles, FWB draws also
#' carry each participant's weight in that draw (`fwb_weight`); averaging a draw's
#' comparisons with these weights reproduces the [avg_comparisons()] draw. See
#' [get_draws()].
#' The ordinary resampling bootstrap (`method = "bootstrap"`) is not
#' available, because a resampled data set can lack outcome states that the
#' fixed profiles need.
#'
#' For `rmsb::borm()` models, each posterior draw gives a comparison for each
#' profile. The estimate and interval summarize those paired draws, so they
#' can differ from a comparison of [sops()] posterior summaries, especially
#' with `posterior_summary = "median"`.
#'
#' The result has one row per profile, visit (for SOPs), state set, and
#' comparison level, plus a column for each profile variable. Requesting fewer
#' `times`, fewer state sets, or fewer profiles reduces its size. For
#' frequentist MVN and Bayesian `borm` intervals with `return_draws = FALSE`
#' (the default), identical prediction profiles are deduplicated and processed
#' in chunks sized to `mostr.posterior_working_bytes` so memory stays bounded.
#' When `return_draws = TRUE`, or for `method = "fwb"`, every draw of every row
#' is kept in memory, so the call stops before drawing when `n_draws` times the
#' number of rows exceeds `mostr.max_sops_draw_cells` (50 million by default,
#' about 400 MB).
#'
#' @inheritSection sops Choosing visits
#' @inheritSection sops Settings taken from the fit
#'
#' @seealso [avg_comparisons()] for averaged comparisons, [sops()] for each
#'   profile's state occupancy probabilities.
#'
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
#' # The first visit of three participants, with different starting states
#' participants <- model_data[model_data$time == 1, ][1:3, ]
#'
#' # For each participant, treatment minus control in the probability of being
#' # outside hospital on each day, with default multivariate-normal intervals
#' # (20 draws here for speed; leave n_draws = NULL for the default 4096 draws
#' # in an analysis)
#' home_difference <- comparisons(
#'   fit,
#'   newdata = participants,
#'   variables = list(tx = c(0, 1)),
#'   state_sets = list(home = c("1", "2")),
#'   times = 1:14,
#'   n_draws = 20,
#'   seed = 1
#' )
#' home_difference[home_difference$time == 14, ]
#'
#' # The difference in expected days outside hospital over days 1 to 14
#' comparisons(
#'   fit,
#'   newdata = participants,
#'   variables = list(tx = c(0, 1)),
#'   estimand = "time_in_state",
#'   state_sets = list(home = c("1", "2")),
#'   times = 1:14,
#'   n_draws = 20,
#'   seed = 1
#' )
#'
#' # The same difference for every fitted participant, averaged within groups of
#' # participants with the same starting state
#' comparisons(
#'   fit,
#'   variables = list(tx = c(0, 1)),
#'   estimand = "time_in_state",
#'   state_sets = list(home = c("1", "2")),
#'   by = "yprev",
#'   times = 1:14,
#'   n_draws = 20,
#'   seed = 1
#' )
#'
#' @export
comparisons <- function(
  model,
  newdata = NULL,
  variables,
  estimand = c("sop", "time_in_state", "time_benefit"),
  state_sets = NULL,
  comparison = c("difference", "ratio"),
  by = FALSE,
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
  null = "auto",
  return_draws = FALSE,
  ...
) {
  check_unused_dots(...)
  stop_include_re_without_borm(model, include_re)
  extra_args <- list(...)
  estimand <- match.arg(estimand)
  comparison <- match.arg(comparison)
  posterior_summary <- match.arg(posterior_summary)
  by <- resolve_by_choice(by)
  validate_comparison_times(times, "comparisons()")
  conf_level <- validate_conf_level(conf_level)
  validate_markov_model(model)
  settings <- resolve_markov_settings(model)
  variables <- resolve_comparison_variables(
    variables,
    model = model,
    newdata = newdata,
    fn = "comparisons()",
    settings = settings
  )
  validate_avg_comparison_estimand(estimand, state_sets, comparison)

  if (by$average) {
    return(avg_comparisons(
      model = model,
      newdata = newdata,
      variables = variables,
      estimand = estimand,
      state_sets = state_sets,
      comparison = comparison,
      by = by$by %||% TRUE,
      times = times,
      time_map = time_map,
      baseline_time = baseline_time,
      target_times = target_times,
      time_unit = time_unit,
      include_re = include_re,
      ci = ci,
      n_draws = n_draws,
      seed = seed,
      posterior_summary = posterior_summary,
      conf_level = conf_level,
      conf_type = conf_type,
      null = null,
      return_draws = return_draws,
      ...
    ))
  }

  ci_cfg <- validate_prediction_ci_args(
    model = model,
    ci = ci,
    n_draws = n_draws,
    conf_type = conf_type,
    null = null,
    comparison = comparison,
    allow_null = TRUE,
    seed = seed,
    return_draws = return_draws
  )
  n_draws <- ci_cfg$n_draws

  setup <- comparison_setup(
    model = model,
    newdata = newdata,
    variables = variables,
    by = NULL,
    times = times,
    settings = settings,
    include_re = include_re
  )
  profile_cols <- comparison_profile_columns(
    setup$baseline_data,
    time_var = settings$time_var,
    estimand = estimand
  )
  # `sops()` below receives the counterfactual rows as supplied `newdata`, so
  # check `times` here against the original profiles.
  warn_skipped_sop_visits(
    model,
    setup$newdata_orig,
    times,
    settings,
    setup$newdata_supplied
  )

  # Direct matrix/chunked path: avoids materializing `[D * N * T * K]` tidy
  # SOP tables and running tidy `interpolate_sops()`.
  direct_done <- FALSE
  if (can_use_matrix_fast_path(model)) {
    if (is.null(setup$settings$y_levels)) {
      stop_no_fitted_states()
    }
    resolved_times <- resolve_sop_times(
      model,
      setup$newdata_pred,
      setup$times,
      setup$settings$time_var,
      default = "unique"
    )$times
    state_sets_norm <- if (estimand != "time_benefit") {
      normalize_comparison_state_sets(
        state_sets,
        summary_state_labels_from_inputs(
          setup$settings,
          setup$variables,
          setup$baseline_data,
          if (identical(estimand, "time_in_state")) time_map else NULL,
          baseline_time
        )
      )
    } else {
      NULL
    }
    plan <- build_profile_matrix_plan(
      kind = "comparison",
      setup = setup,
      args = list(
        estimand = estimand,
        state_sets = state_sets_norm,
        comparison = comparison,
        time_map = time_map,
        baseline_time = baseline_time,
        target_times = target_times,
        time_unit = time_unit
      ),
      resolved_times = resolved_times
    )
    if (!is.null(plan)) {
      state_sets <- state_sets_norm
      setup$times <- resolved_times
      if (is_borm_model(model)) {
        draw_indices <- select_posterior_draws(
          sops_model_fit(model),
          n_draws,
          seed
        )
        result <- borm_profile_chunked_summary(
          model = model,
          kind = "comparison",
          setup = setup,
          args = list(
            estimand = estimand,
            state_sets = state_sets_norm,
            comparison = comparison,
            time_map = time_map,
            baseline_time = baseline_time,
            target_times = target_times,
            time_unit = time_unit
          ),
          resolved_times = resolved_times,
          plan = plan,
          draw_indices = draw_indices,
          include_re = include_re,
          posterior_summary = posterior_summary,
          conf_level = conf_level,
          return_draws = return_draws
        )
        setup$call_args <- sops_call_args(
          resolved_times,
          include_re = include_re,
          n_draws = n_draws,
          seed = seed,
          posterior_summary = posterior_summary,
          conf_level = conf_level
        )
      } else {
        sops_arr <- predict_markov_sops(
          model = model,
          newdata = setup$newdata_pred,
          times = resolved_times,
          settings = setup$settings
        )
        arr4 <- array(sops_arr, dim = c(1L, dim(sops_arr)))
        result <- plan$cells
        result$estimate <- as.numeric(reduce_profile_sops_draw_array(arr4, plan))
        setup$call_args <- sops_call_args(resolved_times)
      }
      direct_done <- TRUE
    }
  }

  if (!direct_done) {
    # Posterior comparisons are summarized from paired draws, so `borm` SOP
    # draws are always needed here.
    ind <- muffle_skipped_sop_visits(sops_impl(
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
      return_draws = is_borm_model(model),
      ...
    ))
    setup <- copy_sops_attrs_to_setup(setup, ind)
    if (estimand != "time_benefit") {
      state_sets <- normalize_comparison_state_sets(
        state_sets,
        summary_state_labels(
          ind,
          if (identical(estimand, "time_in_state")) time_map,
          baseline_time
        )
      )
    }

    reducer <- profile_array_reducer(
      "comparison",
      list(
        estimand = estimand,
        state_sets = state_sets,
        comparison = comparison,
        time_map = time_map,
        time_unit = time_unit
      )
    )
    result <- profile_results_from_individual_sops(
      x = ind,
      setup = setup,
      reducer = reducer,
      time_map = time_map,
      baseline_time = baseline_time,
      target_times = target_times,
      posterior_summary = posterior_summary,
      conf_level = conf_level,
      return_draws = return_draws
    )
  }
  result <- add_profile_columns(
    result,
    data = setup$baseline_data,
    index = result$rowid,
    cols = profile_cols
  )

  result <- set_avg_comparison_attrs(
    result = result,
    model = model,
    setup = setup,
    estimand = estimand,
    state_sets = state_sets,
    comparison = comparison,
    include_re = include_re,
    n_draws = n_draws,
    seed = seed,
    posterior_summary = posterior_summary,
    conf_level = conf_level,
    time_map = time_map,
    baseline_time = baseline_time,
    target_times = target_times,
    time_unit = time_unit,
    extra_args = extra_args,
    class_name = "markov_comparisons"
  )
  apply_default_mvn_ci(
    result = result,
    model = model,
    ci = ci_cfg$ci,
    n_draws = ci_cfg$n_draws,
    conf_level = conf_level,
    conf_type = ci_cfg$conf_type,
    null = ci_cfg$null,
    seed = seed,
    return_draws = return_draws
  )
}

# Shared Bayesian `borm` per-profile draw runner for `state_time()` and
# `comparisons()`. Deduplicates identical baseline profiles (preserving the
# `cluster()` column when `include_re = TRUE`) and chunks profiles within
# `mostr.posterior_working_bytes` for both `return_draws = FALSE` and
# `return_draws = TRUE`. When `return_draws = TRUE`, enforces
# `mostr.max_sops_draw_cells` up front against the full expanded output size
# and attaches the tidy draw table.
borm_profile_chunked_summary <- function(
  model,
  kind,
  setup,
  args,
  resolved_times,
  plan,
  draw_indices,
  include_re,
  posterior_summary,
  conf_level,
  return_draws
) {
  n_requested <- length(draw_indices)
  n_out <- nrow(plan$cells)
  n_each <- as.integer(setup$n_each)

  if (n_each < 1L || n_out %% n_each != 0L) {
    mostr_abort(
      "Stored profile rows are not aligned with the comparison profiles."
    )
  }
  if (isTRUE(return_draws)) {
    validate_comparison_draw_cells(n_requested, n_out)
  }

  n_blocks <- n_out %/% n_each
  n_cf <- as.integer(setup$n_cf)
  n_times <- length(resolved_times)
  n_states <- length(setup$settings$y_levels)
  dp <- dedup_profile_rows(
    model = model,
    data = setup$baseline_data,
    settings = setup$settings,
    exclude_cols = names(setup$variables),
    include_re = include_re
  )
  profile_chunks <- build_profile_draw_chunks(
    n_profiles = dp$n_u,
    cells_per_profile = n_blocks,
    n_draws = n_requested
  )

  n_u_out <- dp$n_u * n_blocks
  est_u <- numeric(n_u_out)
  lo_u <- numeric(n_u_out)
  hi_u <- numeric(n_u_out)
  se_u <- numeric(n_u_out)
  draw_values_u <- if (isTRUE(return_draws)) {
    matrix(NA_real_, nrow = n_requested, ncol = n_u_out)
  } else {
    NULL
  }

  for (u_idx in profile_chunks) {
    n_chunk <- length(u_idx)
    chunk_setup <- setup
    chunk_setup$baseline_data <- dp$data_u[u_idx, , drop = FALSE]
    chunk_setup$n_each <- n_chunk
    pred_rows <- rep(dp$first_idx[u_idx], times = n_cf) +
      rep((seq_len(n_cf) - 1L) * n_each, each = n_chunk)
    chunk_pred <- setup$newdata_pred[pred_rows, , drop = FALSE]
    chunk_pred$rowid <- seq_len(nrow(chunk_pred))
    chunk_setup$newdata_pred <- chunk_pred
    chunk_plan <- build_profile_matrix_plan(
      kind = kind,
      setup = chunk_setup,
      args = args,
      resolved_times = resolved_times
    )
    stop_absorbing_start(chunk_pred, setup$settings, source = "rows")
    newdata_prep <- prepare_prediction_rows(model, chunk_pred, setup$settings)

    draw_res <- predict_markov_sops_draws(
      model = model,
      newdata = newdata_prep,
      times = resolved_times,
      settings = setup$settings,
      draw_indices = draw_indices,
      include_re = include_re,
      draw_chunk_size = mostr_option("borm_chunk_size") %||%
        posterior_chunk_size(
          nrow(newdata_prep) * n_times * n_states,
          n_requested
        ),
      rows_prepared = TRUE,
      chunk_reducer = function(arr, ids, pos) {
        reduce_profile_sops_draw_array(arr, chunk_plan)
      }
    )
    chunk_vals <- if (length(draw_res$chunks) == 1L) {
      draw_res$chunks[[1L]]
    } else {
      do.call(rbind, draw_res$chunks)
    }
    rm(draw_res)
    pos <- rep(u_idx, times = n_blocks) +
      rep((seq_len(n_blocks) - 1L) * dp$n_u, each = n_chunk)
    if (isTRUE(return_draws)) {
      draw_values_u[, pos] <- chunk_vals
    }
    st <- summarize_posterior_draw_matrix(
      chunk_vals,
      posterior_summary = posterior_summary,
      conf_level = conf_level
    )
    rm(chunk_vals)
    est_u[pos] <- st$estimate
    lo_u[pos] <- st$conf.low
    hi_u[pos] <- st$conf.high
    se_u[pos] <- st$std.error
  }

  full_idx <- rep(dp$map, times = n_blocks) +
    rep((seq_len(n_blocks) - 1L) * dp$n_u, each = n_each)
  stats <- data.frame(
    estimate = est_u[full_idx],
    conf.low = lo_u[full_idx],
    conf.high = hi_u[full_idx],
    std.error = se_u[full_idx]
  )
  result <- cbind(plan$cells, stats)
  if (isTRUE(return_draws)) {
    draw_values <- draw_values_u[, full_idx, drop = FALSE]
    rm(draw_values_u)
    attr(result, "draws") <- posterior_draw_matrix_to_df(
      draw_values,
      plan$cells,
      draw_indices
    )
  }
  result
}

comparison_profile_columns <- function(baseline_data, time_var, estimand) {
  reserved <- c(
    "estimand",
    "state_set",
    "term",
    "reference_level",
    "comparison_level",
    "contrast",
    "comparison",
    "time_unit",
    "draw_id",
    "draw",
    inference_columns()
  )
  if (identical(estimand, "sop")) {
    reserved <- c(reserved, "time")
  }
  validate_newdata_output_columns(
    baseline_data,
    time_var,
    reserved,
    "comparisons()"
  )
}

# Profile columns are copied into a result next to its own columns, so they
# must not reuse those (`reserved`) names. The profile's visit column is
# dropped: it holds the starting visit, not a prediction time. So are the
# row numbers and columns that mostr adds for its own bookkeeping
# (`markov_internal_column()`).
validate_newdata_output_columns <- function(data, time_var, reserved, fn) {
  profile_cols <- setdiff(names(data), c("rowid", "rowidcf", time_var))
  profile_cols <- profile_cols[!markov_internal_column(profile_cols)]
  clash <- intersect(profile_cols, reserved)
  if (length(clash) > 0L) {
    mostr_abort(
      "`",
      fn,
      "` uses the column name(s) ",
      paste0("`", clash, "`", collapse = ", "),
      " for its output, so the prediction profiles cannot contain them. ",
      "Rename these columns."
    )
  }
  profile_cols
}

# Adds `cols` of `data`, taking row `index[i]` for result row `i`.
add_profile_columns <- function(result, data, index, cols) {
  for (col in cols) {
    values <- data[[col]]
    result[[col]] <- if (is.matrix(values)) {
      values[index, , drop = FALSE]
    } else {
      values[index]
    }
  }
  result
}

# How a result with one row per profile is computed from a
# [scenario, profile, time, state] array of SOPs. `kind` is "comparison"
# (contrasts between scenarios, from `comparisons()`) or "time" (time in
# each state set under each scenario, from `state_time()`); `args` holds the
# stored estimand, state sets, comparison, `time_map`, and `time_unit`.
profile_array_reducer <- function(kind, args) {
  if (identical(kind, "time")) {
    real_time <- !is.null(args$time_map)
    reduce_array <- function(sops_array, setup, value_col = "estimate") {
      individual_times_from_array(
        sops_array = sops_array,
        setup = setup,
        state_sets = args$state_sets,
        real_time = real_time,
        value_col = value_col,
        time_unit = args$time_unit
      )
    }
  } else {
    # As in `avg_comparisons()`, `time_map` applies to time totals only.
    real_time <- !is.null(args$time_map) && !identical(args$estimand, "sop")
    reduce_array <- function(sops_array, setup, value_col = "estimate") {
      individual_comparisons_from_array(
        sops_array = sops_array,
        setup = setup,
        estimand = args$estimand,
        state_sets = args$state_sets,
        comparison = args$comparison,
        real_time = real_time,
        value_col = value_col,
        time_unit = args$time_unit
      )
    }
  }
  list(reduce_array = reduce_array, real_time = real_time)
}

# Prepares the reduction of the tidy SOPs `x` of every scenario and profile to
# one row per profile. Returns `x`, interpolated to real time when `reducer`
# works in real time, and a function that reduces its rows, or the rows of one
# of its draws, with the values in `value_col`.
profile_tidy_reducer <- function(
  x,
  setup,
  reducer,
  time_map,
  baseline_time,
  target_times
) {
  real_time <- reducer$real_time
  if (real_time) {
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
  reduce_setup <- setup
  # The array has one slice per state of `x`: with real time anchored at
  # `baseline_time`, these include the starting states that are not fitted,
  # which `interpolate_sops()` adds.
  reduce_setup$settings$y_levels <- if (real_time) {
    summary_state_labels(x, time_map, baseline_time)
  } else {
    markov_result_settings(x)$y_levels
  }
  if (real_time) {
    reduce_setup$times <- sort(unique(x$time))
  }

  reduce <- function(data, value_col) {
    reducer$reduce_array(
      counterfactual_array_from_tidy(
        data = data,
        value_col = value_col,
        setup = reduce_setup
      ),
      setup = reduce_setup,
      value_col = value_col
    )
  }
  list(x = x, reduce = reduce)
}

profile_results_from_individual_sops <- function(
  x,
  setup,
  reducer,
  time_map,
  baseline_time,
  target_times,
  posterior_summary,
  conf_level,
  return_draws
) {
  tidy <- profile_tidy_reducer(
    x,
    setup = setup,
    reducer = reducer,
    time_map = time_map,
    baseline_time = baseline_time,
    target_times = target_times
  )
  x <- tidy$x
  reduce <- tidy$reduce
  point <- reduce(as.data.frame(x), "estimate")

  draws <- attr(x, "draws")
  if (is.null(draws)) {
    return(point)
  }

  # Every draw reduces to the same rows in the same order as the point
  # estimate, so the draws can be summarized column by column.
  value_col <- sop_draw_value_col(draws)
  draw_ids <- unique(draws$draw_id)
  draw_rows <- split(
    seq_len(nrow(draws)),
    factor(draws$draw_id, levels = draw_ids)
  )
  draw_values <- matrix(NA_real_, nrow = length(draw_ids), ncol = nrow(point))
  for (i in seq_along(draw_ids)) {
    reduced <- reduce(draws[draw_rows[[i]], , drop = FALSE], value_col)
    draw_values[i, ] <- reduced[[value_col]]
  }
  cells <- point[, setdiff(names(point), "estimate"), drop = FALSE]
  result <- cbind(
    cells,
    summarize_posterior_draw_matrix(
      draw_values,
      posterior_summary = posterior_summary,
      conf_level = conf_level
    )
  )
  if (isTRUE(return_draws)) {
    attr(result, "draws") <- posterior_draw_matrix_to_df(
      draw_values,
      cells,
      draw_ids
    )
  }
  result
}

# `sops_array` is [scenario, profile, time, state], with the reference level
# of `setup$variables[[1]]` as the first scenario. Returns one row per profile,
# comparison level, state set, and (for SOPs) time, with the profile fastest.
individual_comparisons_from_array <- function(
  sops_array,
  setup,
  estimand,
  state_sets,
  comparison,
  real_time,
  value_col = "estimate",
  time_unit = NULL
) {
  values <- setup$variables[[1]]
  varname <- names(setup$variables)[1]
  times <- setup$times
  n_each <- dim(sops_array)[2]
  n_times <- dim(sops_array)[3]
  level_index <- seq.int(2L, length(values))

  rows <- function(estimate, level_idx, state_set = NULL, by_time = FALSE) {
    out <- data.frame(
      rowid = if (by_time) rep(seq_len(n_each), times = n_times) else
        seq_len(n_each)
    )
    out$estimand <- estimand
    if (by_time) {
      out$time <- rep(times, each = n_each)
    }
    if (!is.null(state_set)) {
      out$state_set <- state_set
    }
    out$term <- varname
    out$reference_level <- values[1]
    out$comparison_level <- values[level_idx]
    out$contrast <- comparison_contrast_label(
      values[level_idx],
      values[1],
      comparison
    )
    out$comparison <- comparison
    if (!is.null(time_unit)) {
      out$time_unit <- time_unit
    }
    out[[value_col]] <- estimate
    out
  }

  pieces <- list()
  if (identical(estimand, "time_benefit")) {
    reference <- comparison_scenario(sops_array, 1L)
    for (level_idx in level_index) {
      benefit <- time_benefit_profile_values(
        reference,
        comparison_scenario(sops_array, level_idx),
        times = times,
        real_time = real_time
      )
      pieces[[length(pieces) + 1L]] <- rows(benefit, level_idx)
    }
    return(bind_rows_fill(pieces))
  }

  state_labels <- as_state_labels(setup$settings$y_levels)
  for (set_i in seq_along(state_sets)) {
    occupancy <- state_set_occupancy(
      sops_array,
      match(as_state_labels(state_sets[[set_i]]), state_labels)
    )
    by_time <- identical(estimand, "sop")
    metric <- if (by_time) {
      occupancy
    } else {
      profile_time_totals(occupancy, times, real_time)
    }
    for (level_idx in level_index) {
      estimate <- comparison_value(
        hi = as.vector(scenario_slice(metric, level_idx)),
        lo = as.vector(scenario_slice(metric, 1L)),
        comparison = comparison
      )
      pieces[[length(pieces) + 1L]] <- rows(
        estimate,
        level_idx,
        state_set = names(state_sets)[set_i],
        by_time = by_time
      )
    }
  }
  bind_rows_fill(pieces)
}

# `sops_array` is [scenario, profile, time, state]. Returns each profile's
# time in each state set under each scenario: one row per state set,
# scenario, and profile, with the profile fastest. `rowid` numbers the
# scenario-profile pairs in the order of the stacked prediction data, and
# `rowidcf` gives the profile when `variables` set scenarios.
individual_times_from_array <- function(
  sops_array,
  setup,
  state_sets,
  real_time,
  value_col = "estimate",
  time_unit = NULL
) {
  n_cf <- dim(sops_array)[1]
  n_each <- dim(sops_array)[2]
  state_labels <- as_state_labels(setup$settings$y_levels)
  pieces <- vector("list", length(state_sets))
  for (set_i in seq_along(state_sets)) {
    totals <- profile_time_totals(
      state_set_occupancy(
        sops_array,
        match(as_state_labels(state_sets[[set_i]]), state_labels)
      ),
      setup$times,
      real_time
    )
    out <- data.frame(rowid = seq_len(n_cf * n_each))
    if (length(setup$variables) > 0L) {
      out$rowidcf <- rep(seq_len(n_each), times = n_cf)
    }
    out$state_set <- names(state_sets)[set_i]
    if (!is.null(time_unit)) {
      out$time_unit <- time_unit
    }
    out[[value_col]] <- as.vector(t(totals))
    pieces[[set_i]] <- out
  }
  bind_rows_fill(pieces)
}

scenario_slice <- function(x, index) {
  if (length(dim(x)) == 3L) {
    x[index, , , drop = FALSE]
  } else {
    x[index, , drop = FALSE]
  }
}

# Sum of the occupancy probabilities in one state set:
# [scenario, profile, time, state] -> [scenario, profile, time].
# `state_index` may contain `NA` for a baseline-only state absent from a
# profile chunk (nobody in that chunk starts in that state, so its occupancy
# probability in the chunk is identically 0 at every time; all state labels
# were already validated on the full cohort by `normalize_comparison_state_sets()`).
state_set_occupancy <- function(sops_array, state_index) {
  dims <- dim(sops_array)
  out <- array(0, dim = dims[seq_len(3L)])
  for (state in state_index[!is.na(state_index)]) {
    out <- out +
      array(sops_array[, , , state, drop = FALSE], dim = dims[seq_len(3L)])
  }
  out
}

# Time in a state set for each scenario and profile:
# [scenario, profile, time] -> [scenario, profile].
profile_time_totals <- function(occupancy, times, real_time) {
  dims <- dim(occupancy)
  flat <- matrix(occupancy, nrow = dims[1L] * dims[2L], ncol = dims[3L])
  totals <- if (isTRUE(real_time)) {
    trapezoid_row_totals(flat, times)
  } else {
    rowSums(flat)
  }
  matrix(totals, nrow = dims[1L], ncol = dims[2L])
}
