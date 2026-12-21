# Time in states for each prediction profile.

#' Time in States for Each Profile
#'
#' Estimates each prediction profile's expected total time in each state set
#' over the requested follow-up, including time accumulated across repeated
#' visits to a state. Profiles are, by default, the fitted participants' starting
#' states and covariates. With `variables`, each profile is predicted once
#' for every requested value. [avg_state_time()] averages these times over
#' the profiles.
#'
#' @inheritParams avg_state_time
#' @param newdata Optional data frame of prediction profiles. Each row is one
#'   profile with its own starting state and covariates. If `NULL`, uses the
#'   starting profiles stored by [mostm()], one per fitted participant.
#' @param variables Optional covariates to set: a named list of values, such
#'   as `list(tx = c(0, 1))`, or bare names, such as `"tx"`, whose values are
#'   chosen as in [avg_sops()]. Each profile is predicted once for every
#'   combination of the values. The default, `NULL`, uses each profile's own
#'   covariates. The model's time column and its `gap_var` column cannot be
#'   set: they are set at each visit from `times`, and `time_map` gives the
#'   elapsed time of each visit.
#' @param by `FALSE` (the default) or `NULL` returns one total per profile.
#'   `TRUE` averages over all profiles, and a character vector of column names
#'   averages within the groups those columns define; both return the result
#'   of [avg_state_time()] with the same arguments. A `by` column must have no
#'   missing values among the averaged profiles; drop or impute those participants
#'   first.
#' @param return_draws Logical. If `TRUE`, store individual simulation or
#'   posterior draws of each total for extraction with [get_draws()]. Defaults
#'   to `FALSE`.
#'
#' @return A data frame of class `markov_state_time` with one row per state
#'   set, value of `variables`, and profile:
#'   \item{rowid}{Row number of the prediction: the profile, or with
#'     `variables`, the profile and value combination.}
#'   \item{rowidcf}{With `variables`, the profile that the row predicts.}
#'   \item{state_set}{Name of the state set.}
#'   \item{(profile columns)}{The profile's covariates and starting state. The
#'     `variables` columns hold the value used for the row.}
#'   \item{estimate}{The profile's expected total time in the state set.}
#'   \item{conf.low, conf.high, std.error}{When `ci = TRUE` (or for `borm`
#'     fits), simulation or posterior uncertainty summaries of the total.}
#'   If supplied, `time_unit` is included as a label. For frequentist models
#'   with `ci = TRUE`, the returned object also carries attributes `n_draws`,
#'   `n_successful`, and `n_crossed_draws`.
#'
#' @details
#' Totals are calculated as in [avg_state_time()], for one profile at a time:
#' without `time_map`, the sum of the profile's occupancy probabilities over
#' the requested visits; with `time_map`, the area under those probabilities
#' on the elapsed-time scale, starting at `baseline_time` from the profile's
#' starting state, or from the state set in `variables` when it sets the
#' previous state. The mean of the totals over the profiles equals the
#' [avg_state_time()] estimate. A profile that starts in a state that never
#' occurs as an outcome spends the time from `baseline_time` to the first
#' visit partly in that state, which then has a total of its own, as
#' described in [avg_state_time()].
#'
#' For frequentist models, `ci = TRUE` (the default) adds conditional-variance
#' confidence intervals via multivariate-normal coefficient simulation
#' (`method = "mvn"`). Set `ci = FALSE` for point estimates only, or pass the
#' result to [inferences()] to replace them with analytical (`method = "delta"`)
#' or fractional weighted bootstrap (`method = "fwb"`) intervals. Because each
#' profile's starting state and covariates are held as given, every method
#' reflects uncertainty in the model coefficients only (conditional variance):
#' `method = "mvn"` (the default) and `method = "fwb"` compute every profile's
#' totals within each coefficient draw or weighted refit, while
#' `method = "delta"` propagates analytical derivatives for first-order full
#' proportional-odds models. For the stored profiles, FWB draws also carry each
#' participant's weight in that draw (`fwb_weight`); averaging a draw's totals with
#' these weights reproduces the [avg_state_time()] draw. See [get_draws()].
#' The ordinary resampling bootstrap (`method = "bootstrap"`) is not
#' available, because a resampled data set can lack outcome states that the
#' fixed profiles need.
#'
#' For `rmsb::borm()` models, each posterior draw gives every profile's
#' totals, and the estimate and interval summarize those draws.
#'
#' For frequentist MVN and Bayesian `borm` intervals with `return_draws = FALSE`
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
#' @seealso [avg_state_time()] for averaged times, [sops()] for each profile's
#'   state occupancy probabilities, [comparisons()] for each profile's
#'   comparisons.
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
#' # Each participant's expected days outside hospital over days 1 to 14 under
#' # control and under treatment, with default multivariate-normal intervals
#' # (20 draws here for speed; leave n_draws = NULL for the default 4096 draws
#' # in an analysis)
#' state_time(
#'   fit,
#'   newdata = participants,
#'   variables = list(tx = c(0, 1)),
#'   state_sets = list(home = c("1", "2")),
#'   times = 1:14,
#'   n_draws = 20,
#'   seed = 1
#' )
#'
#' @export
state_time <- function(
  model,
  newdata = NULL,
  variables = NULL,
  state_sets = NULL,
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
    fn = "state_time()"
  )
  posterior_summary <- match.arg(posterior_summary)
  conf_level <- validate_conf_level(conf_level)
  extra_args <- list(...)

  by_choice <- resolve_by_choice(by)
  if (by_choice$average) {
    # `baseline_time` is passed on only if supplied, because supplying it
    # without `time_map` is an error.
    return(do.call(
      avg_state_time,
      c(
        list(
          model = model,
          newdata = newdata,
          variables = variables,
          state_sets = state_sets,
          by = by_choice$by %||% TRUE,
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
        extra_args
      )
    ))
  }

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
  if (!is.null(state_sets)) {
    validate_avg_time_state_sets(state_sets)
  }
  setup <- comparison_setup(
    model = model,
    newdata = newdata,
    variables = variables,
    by = NULL,
    times = times,
    settings = settings,
    include_re = include_re
  )
  profile_cols <- validate_newdata_output_columns(
    setup$newdata_pred,
    time_var = settings$time_var,
    reserved = c(
      "state_set",
      if (!is.null(time_unit)) "time_unit",
      "draw_id",
      "draw",
      inference_columns()
    ),
    fn = "state_time()"
  )
  # `sops()` below receives the stacked prediction rows as supplied `newdata`,
  # so check `times` here against the original profiles.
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
    state_sets_norm <- normalize_comparison_state_sets(
      state_sets,
      summary_state_labels_from_inputs(
        setup$settings,
        setup$variables,
        setup$baseline_data,
        time_map,
        baseline_time
      )
    )
    plan <- build_profile_matrix_plan(
      kind = "time",
      setup = setup,
      args = list(
        state_sets = state_sets_norm,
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
          kind = "time",
          setup = setup,
          args = list(
            state_sets = state_sets_norm,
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
    # Posterior totals are summarized from each draw's totals, so `borm` SOP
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
    state_sets <- normalize_comparison_state_sets(
      state_sets,
      summary_state_labels(ind, time_map, baseline_time)
    )

    reducer <- profile_array_reducer(
      "time",
      list(state_sets = state_sets, time_map = time_map, time_unit = time_unit)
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
  # `rowid` numbers the stacked scenario-profile rows, so it indexes the
  # stacked prediction data, whose `variables` columns hold the values used.
  result <- add_profile_columns(
    result,
    data = setup$newdata_pred,
    index = result$rowid,
    cols = profile_cols
  )

  result <- set_avg_comparison_attrs(
    result = result,
    model = model,
    setup = setup,
    estimand = "time_in_state",
    state_sets = state_sets,
    comparison = NULL,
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
    class_name = "markov_state_time"
  )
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
