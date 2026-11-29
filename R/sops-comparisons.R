# Average SOP comparisons.

#' Average Comparisons From Markov State Occupancy Probabilities
#'
#' Computes average contrasts between counterfactual state occupancy summaries.
#' The first value in `variables[[1]]` is the reference level, and every later
#' value is compared to it. Reverse the order of values to reverse the contrast.
#'
#' @param model A fitted Markov transition model supported by [avg_sops()].
#' @param newdata Optional data frame of standardization profiles. See
#'   [avg_sops()].
#' @param variables The variable to compare: a bare name such as `"tx"`, or a
#'   named list giving its values, such as `list(tx = c(0, 1))`. The first
#'   value is the reference. A bare name compares every observed value with
#'   the first, as in the marginaleffects package: factor levels in level
#'   order, character values in sorted order, `FALSE` then `TRUE`, or `0` then
#'   `1` for a numeric variable coded 0/1. Other numeric variables need their
#'   values listed. The values are read from the data stored with the model,
#'   or from `newdata` for a model without stored data. The variable must be
#'   a column of the data. It may be a column that the model doesn't use, that
#'   is, one that appears nowhere in the model formula (not even inside a term
#'   such as `rms::rcs(age, 3)`) and is not the previous state. Setting such a
#'   column can't change any prediction, so the comparison is 0 for a
#'   difference and 1 for a ratio, with no uncertainty to report: its standard
#'   error, test and confidence interval from [inferences()], and the
#'   posterior interval of a `blrm` fit, are `NA`, as in the marginaleffects
#'   package. Check the spelling if this happens unexpectedly. The model's
#'   time column and its `gap_var` column cannot be compared: they are set at
#'   each visit from `times`.
#' @param estimand Character scalar. One of `"sop"`, `"time_in_state"`, or
#'   `"time_benefit"`.
#' @param state_sets State selection for `"sop"` and `"time_in_state"`. `NULL`
#'   returns one result per state. An atomic vector is treated as one lumped
#'   state set. A named list returns one result per named state set. For
#'   `"time_in_state"` with `time_map` and `baseline_time`, the states also
#'   include any starting state that never occurs as an outcome, as in
#'   [avg_state_time()].
#' @param comparison Character scalar. `"difference"` computes comparison level
#'   minus reference level. `"ratio"` computes comparison level divided by
#'   reference level. `"time_benefit"` only supports `"difference"`.
#' @param by How to average the comparisons of the individual profiles, as in
#'   the marginaleffects package. `TRUE` (the default) averages over all
#'   profiles. A character vector of column names averages within the groups
#'   those columns define, using each profile's values as observed. A `by`
#'   column must have no missing values among the averaged profiles, because
#'   a profile without a group would be left out of every average; drop or
#'   impute those patients first, in `newdata` or in the data given to
#'   [mostm()]. Naming the
#'   compared variable itself, for example `by = "tx"` with
#'   `variables = list(tx = c(0, 1))`, groups the patients by the treatment
#'   they actually received: the result has a `tx` column holding that
#'   observed value, and gives the average effect of treatment among the
#'   untreated (`tx = 0`) and among the treated (`tx = 1`). Each group's
#'   estimate equals the same call with `newdata` restricted to that group's
#'   profiles. For `comparison = "ratio"`, a group's result is the ratio of
#'   the group's averaged summaries. Intervals from [inferences()] with
#'   `method = "mvn"`, `"bootstrap"`, or `"fwb"` follow
#'   the same groups; analytical intervals (`method = "delta"`) are not
#'   available with `by`. `FALSE` or `NULL` does not average and returns the
#'   [comparisons()] result, one comparison per profile; analytical intervals
#'   for it use conditional variance only, and the ordinary bootstrap is not
#'   available.
#' @param times Required. The consecutive visits to include, in increasing
#'   order, for example `times = 1:30`. Each value is one transition, so
#'   leaving out visits does not skip time; see the section "Choosing visits"
#'   and [avg_sops()].
#' @param time_map Optional named numeric vector or data frame mapping visit
#'   labels to real elapsed times. Used by `"time_in_state"` and
#'   `"time_benefit"`.
#' @param baseline_time Real time at which patients are in their starting state,
#'   used with `time_map`. The default `0` means that real-time totals start
#'   from the starting state at time 0. Set to `NULL` to start at the first
#'   mapped visit instead. See [interpolate_sops()].
#' @param target_times Optional numeric grid of real times, used with
#'   `time_map`. Probabilities are linearly interpolated at these times, and
#'   totals are calculated with the trapezoidal rule over the grid. When
#'   omitted, the grid is `baseline_time` followed by the mapped visit times, so
#'   totals cover the whole period from the starting state to the last visit.
#'   With `baseline_time = NULL`, the omitted grid is the mapped visit times
#'   only.
#' @param time_unit Optional label stored in output.
#' @param include_re Logical. For `rmsb::blrm()` fits with `cluster()`, include
#'   the estimated random effects in posterior predictions. Only `blrm` fits
#'   have random effects, so `TRUE` gives an error for other fits. Each
#'   profile gets the estimated random effect of its value of the variable
#'   inside `cluster()` of the model formula, usually the patient ID, so
#'   `newdata` must contain that column, with values that were in the fitted
#'   data.
#' @param n_draws Integer number of posterior draws to sample for `blrm`, or
#'   `NULL` to use all stored draws.
#' @param seed Optional random seed for reproducible posterior draw sampling.
#' @param posterior_summary Summary used for `blrm` posterior comparison draws:
#'   `"mean"` or `"median"`.
#' @param conf_level Confidence level for `blrm` posterior intervals.
#' @param return_draws Logical. For `blrm`, store posterior comparison draws.
#'   Frequentist uncertainty draws are stored by [inferences()].
#' @param ... Additional arguments reserved for future extensions. The column
#'   names and states recorded by [mostm()] can't be given here; see the
#'   section "Settings taken from the fit".
#'
#' @return A data frame of class `markov_avg_comparisons`, or, with
#'   `by = FALSE`, of class `markov_comparisons`.
#'
#' @details
#' `estimand = "sop"` and `estimand = "time_in_state"` are computed from marginal
#' SOPs. `estimand = "time_benefit"` is computed before marginalization from
#' paired patient/profile-level counterfactual state distributions, because it
#' is nonlinear in the two state distributions.
#'
#' The average gives every profile the same weight. Case weights given to
#' [mostm()] with `weights` are used only to fit the model, not in this
#' average, so the result is not the same as repeating each patient according
#' to their weight.
#'
#' Frequentist uncertainty follows the existing package workflow:
#' `avg_comparisons(...) |> inferences(...)`. Bayesian `blrm` models use their
#' posterior SOP draws directly and therefore return uncertainty from
#' `avg_comparisons()`.
#'
#' For supported frequentist models, `inferences(method = "delta")` provides
#' analytical intervals for differences in SOPs or time in state. The default
#' `vcov = "unconditional"` accounts for coefficient estimation and sampling
#' the patients used in the averages. Use `vcov = "conditional"` to treat
#' those patients' starting states and covariates as given and account only
#' for coefficient estimation. User-supplied `newdata`, and models fitted with
#' case weights, require the conditional choice. See [inferences()] for model
#' restrictions.
#'
#' @inheritSection sops Choosing visits
#' @inheritSection sops Settings taken from the fit
#'
#' @seealso [comparisons()] for the comparison of each profile before
#'   averaging, [avg_sops()], [sops()], [inferences()], [mostr_options]
#'
#' @examples
#' # 200 simulated patients followed for 14 days. States 1 and 2 are outside
#' # hospital, states 3 to 7 in hospital, and state 8, death, is absorbing.
#' trajectories <- sim_markov("actt2", n_patients = 200, times = 1:14, seed = 1)
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#' fit <- mostm(
#'   ordered(y) ~ yprev + splines::ns(time, 3) + tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8"
#' )
#'
#' # Average effect of treatment on the expected days outside hospital and in
#' # hospital over days 1 to 14, with simulation confidence intervals
#' days_difference <- avg_comparisons(
#'   fit,
#'   variables = list(tx = c(0, 1)),
#'   estimand = "time_in_state",
#'   state_sets = list(home = c("1", "2"), hospital = as.character(3:7)),
#'   times = 1:14
#' )
#' inferences(days_difference, method = "mvn", n_draws = 50, seed = 1)
#'
#' # Effect on the probability of death on each day
#' death_difference <- avg_comparisons(
#'   fit,
#'   variables = list(tx = c(0, 1)),
#'   state_sets = list(dead = "8"),
#'   times = 1:14
#' )
#' inferences(death_difference, method = "mvn", n_draws = 50, seed = 1)
#'
#' # Time benefit: for each day, the probability that a state drawn from the
#' # treatment distribution is better than one drawn independently from the
#' # control distribution, minus the probability that it is worse, summed
#' # over days 1 to 14
#' avg_comparisons(
#'   fit,
#'   variables = list(tx = c(0, 1)),
#'   estimand = "time_benefit",
#'   times = 1:14
#' )
#'
#' @export
avg_comparisons <- function(
  model,
  newdata = NULL,
  variables,
  estimand = c("sop", "time_in_state", "time_benefit"),
  state_sets = NULL,
  comparison = c("difference", "ratio"),
  by = TRUE,
  times,
  time_map = NULL,
  baseline_time = 0,
  target_times = NULL,
  time_unit = NULL,
  include_re = FALSE,
  n_draws = 100L,
  seed = NULL,
  posterior_summary = c("mean", "median"),
  conf_level = 0.95,
  return_draws = FALSE,
  ...
) {
  stop_removed_fit_arguments(...)
  stop_include_re_without_blrm(model, include_re)
  include_re_supplied <- !missing(include_re)
  extra_args <- list(...)
  re_mode <- extra_args$.re_mode %||%
    bmostr_resolve_re_mode(model, include_re, include_re_supplied, extra_args)
  extra_args$re_mode <- NULL
  extra_args$.re_mode <- re_mode
  estimand <- match.arg(estimand)
  comparison <- match.arg(comparison)
  posterior_summary <- match.arg(posterior_summary)
  by_choice <- resolve_by_choice(by)

  validate_comparison_times(times, "avg_comparisons()")
  conf_level <- validate_conf_level(conf_level)
  validate_markov_model(model)
  settings <- resolve_markov_settings(model)
  variables <- resolve_comparison_variables(
    variables,
    model = model,
    newdata = newdata,
    fn = "avg_comparisons()",
    settings = settings
  )
  validate_avg_comparison_estimand(estimand, state_sets, comparison)

  if (!by_choice$average) {
    return(do.call(
      comparisons,
      c(
        list(
          model = model,
          newdata = newdata,
          variables = variables,
          estimand = estimand,
          state_sets = state_sets,
          comparison = comparison,
          by = FALSE,
          times = times,
          time_map = time_map,
          baseline_time = baseline_time,
          target_times = target_times,
          time_unit = time_unit,
          include_re = include_re,
          n_draws = n_draws,
          seed = seed,
          posterior_summary = posterior_summary,
          conf_level = conf_level,
          return_draws = return_draws
        ),
        extra_args
      )
    ))
  }
  # From here on, `by` holds the grouping columns, or `NULL` to average over
  # all profiles.
  by <- by_choice$by

  if (estimand == "time_benefit") {
    setup <- avg_comparison_setup(
      model = model,
      newdata = newdata,
      variables = variables,
      by = by,
      times = times,
      settings = settings,
      include_re = include_re
    )
    # The point estimate calls `sops()` on the counterfactual rows as supplied
    # `newdata`, so check `times` here against the original profiles.
    warn_skipped_sop_visits(
      model,
      setup$newdata_orig,
      times,
      settings,
      setup$newdata_supplied
    )
    tb <- muffle_skipped_sop_visits(do.call(
      avg_comparison_time_benefit_point,
      c(
        list(
          model = model,
          setup = setup,
          include_re = include_re,
          n_draws = n_draws,
          seed = seed,
          posterior_summary = posterior_summary,
          conf_level = conf_level,
          return_draws = return_draws,
          comparison = comparison,
          time_map = time_map,
          baseline_time = baseline_time,
          target_times = target_times,
          time_unit = time_unit
        ),
        extra_args
      )
    ))
    result <- tb$result
    setup <- tb$setup
  } else {
    # The averaged SOPs hold the set value in the compared variable's column,
    # so a group of its observed value uses an observed copy.
    avg <- avg_comparison_replay_avg_sops(
      model = model,
      newdata = newdata,
      variables = variables,
      by = observed_by(by, variables),
      times = times,
      settings = settings,
      include_re = include_re,
      n_draws = n_draws,
      seed = seed,
      posterior_summary = posterior_summary,
      conf_level = conf_level,
      return_draws = is_bayesian_markov_model(model) || isTRUE(return_draws),
      extra_args = extra_args
    )
    # `time_map` applies to time totals only; SOP contrasts stay at visits.
    state_sets <- normalize_comparison_state_sets(
      state_sets,
      summary_state_labels(
        avg,
        if (identical(estimand, "time_in_state")) time_map,
        baseline_time
      )
    )
    result <- avg_comparison_from_avg_sops(
      avg,
      estimand = estimand,
      state_sets = state_sets,
      comparison = comparison,
      time_map = time_map,
      baseline_time = baseline_time,
      target_times = target_times,
      time_unit = time_unit,
      return_draws = return_draws
    )
    setup <- avg_comparison_setup_from_sops(avg)
  }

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
    extra_args = extra_args
  )

  result
}
