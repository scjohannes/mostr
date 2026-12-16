#' Calculate State Occupancy Probabilities
#'
#' Computes participant-level state occupancy probabilities from a supported
#' Markov transition model using the compiled C++ recursion engines (or the
#' pure-R engine when `options(mostr.use_r_engine = TRUE)` is set).
#'
#' @param model A Markov transition model fitted by [mostm()]. Models
#'   fitted directly with rms, VGAM, or rmsb are not supported.
#' @param newdata A data frame containing one baseline prediction row per
#'   participant or profile.
#' @param times Required consecutive visits, in increasing order. The
#'   recursion takes one transition per value, so leaving out visits does not
#'   skip time; see [sops()]. Unlike [sops()], this function does not warn
#'   when `times` leaves out fitted visits.
#' @param include_re For `blrm` fits with `cluster()`, include the estimated
#'   random effects. Each row of `newdata` gets the estimated random effect of
#'   its value of the variable inside `cluster()` of the model formula,
#'   usually the participant ID column (`id_var` of [mostm()]); the value must be
#'   one that was in the fitted data. Only `blrm` fits have random effects, so
#'   `TRUE` gives an error for other fits.
#' @param n_draws Number of `blrm` posterior draws, or `NULL` for all draws.
#' @param seed Optional seed used when selecting posterior draws.
#' @param ... Additional arguments (currently unused).
#' @return An array of state probabilities. Frequentist fits return
#'   `[participant, time, state]`; Bayesian fits return
#'   `[draw, participant, time, state]`. The state dimension is named by the
#'   fitted states.
#' @inheritSection sops Settings taken from the fit
#' @examples
#' # 200 simulated participants followed for 14 days. States 1 and 2 are outside
#' # hospital, states 3 to 7 in hospital, and state 8, death, is absorbing.
#' trajectories <- sim_markov("actt2", n_participants = 200, times = 1:14, seed = 1)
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
#' # An array of probabilities: participant by day by state
#' probabilities <- soprob_markov(fit, newdata = participants, times = 1:14)
#' dim(probabilities)
#'
#' # Probability of each state on day 14 for each participant; each row sums to 1
#' round(probabilities[, "14", ], 3)
#' rowSums(probabilities[, "14", ])
#' @export
soprob_markov <- function(
  model,
  newdata,
  times = NULL,
  include_re = FALSE,
  n_draws = 100L,
  seed = NULL,
  ...
) {
  check_unused_dots(...)
  stop_include_re_without_blrm(model, include_re)
  settings <- resolve_markov_settings(model)
  if (is.null(settings$y_levels)) {
    stop_no_fitted_states()
  }
  validate_markov_model(model)
  predict_markov_sops(
    model = model,
    newdata = newdata,
    times = times,
    settings = settings,
    include_re = include_re,
    n_draws = n_draws,
    seed = seed,
    cppo_env = parent.frame()
  )
}

# Unwrap a `mostm` object (Option A1) or legacy `robcov_vglm` to its raw engine
# fit (`orm`, `vglm`, or `blrm`).
sops_model_fit <- function(model) {
  if (inherits(model, "mostm")) {
    return(model$fit)
  }
  if (inherits(model, "robcov_vglm")) {
    return(model$vglm_fit)
  }
  model
}

sops_model_engine <- function(model) {
  if (inherits(model, "mostm")) {
    return(model$engine)
  }
  fit <- sops_model_fit(model)
  if (inherits(fit, "blrm")) {
    return("blrm")
  }
  if (inherits(fit, "vglm")) {
    return("vglm")
  }
  if (inherits(fit, "orm")) {
    return("orm")
  }
  NULL
}

is_blrm_model <- function(model) {
  identical(sops_model_engine(model), "blrm")
}

# The SOP array for `newdata` under resolved `settings` (from
# `resolve_markov_settings()`). Package code calls this rather than
# `soprob_markov()`, because its settings are already resolved and bootstrap
# refits pass only the states present in their resample. The model is checked
# once by the public function that was called (`validate_markov_model()`), and
# the prediction rows are prepared once, here.
predict_markov_sops <- function(
  model,
  newdata,
  times,
  settings,
  include_re = FALSE,
  n_draws = 100L,
  seed = NULL,
  cppo_env = parent.frame(),
  ...
) {
  check_unused_dots(...)
  # The public SOP functions already refused absorbing starts among the user's
  # profiles; this also covers direct calls and `variables` that set the
  # previous state.
  stop_absorbing_start(newdata, settings, source = "rows")
  newdata <- prepare_prediction_rows(model, newdata, settings)

  # Universal pure-R route: triggered only by explicit opt-in
  # (`options(mostr.use_r_engine = TRUE)`) or a custom `mostm` subclass without
  # compiled SOP support. Standard `orm`/`vglm`/`blrm` fits never auto-fallback.
  if (
    isTRUE(mostr_option("use_r_engine")) ||
      !model_supports_compiled_sops(model)
  ) {
    return(soprob_markov_pure_r(
      model = model,
      newdata = newdata,
      times = times,
      settings = settings,
      include_re = include_re,
      n_draws = n_draws,
      seed = seed,
      cppo_env = cppo_env
    ))
  }

  # Track 2: Compiled multi-draw engine for Bayesian `blrm` fits.
  if (is_blrm_model(model)) {
    return(predict_markov_sops_draws(
      model = model,
      newdata = newdata,
      times = times,
      settings = settings,
      include_re = include_re,
      n_draws = n_draws,
      seed = seed,
      rows_prepared = TRUE,
      cppo_env = cppo_env
    ))
  }

  # Track 1: Compiled frequentist (`orm` / `vglm`) point and refit engine.
  # Uses a pre-built multi-visit plan within `mostr.execution_plan_max_bytes`,
  # and chunked/streamed C++ execution above it (never auto-falling back to R).
  validate_fast_previous_state_support(model, settings)
  fit <- sops_model_fit(model)
  Gamma <- model_gamma_matrix(fit)
  plan <- tryCatch(
    build_sop_plan(
      model = model,
      newdata = newdata,
      times = times,
      settings = settings,
      rows_prepared = TRUE,
      require_budget = TRUE
    ),
    mostr_execution_plan_too_large = function(e) NULL
  )
  if (!is.null(plan)) {
    resolved_times <- plan$times
    out <- run_sop_plan(plan, Gamma)
  } else {
    streamed <- if (is.null(settings$p2_var)) {
      run_sop_streamed_order1(
        model = model,
        newdata = newdata,
        times = times,
        settings = settings,
        Gamma = Gamma,
        rows_prepared = TRUE
      )
    } else {
      run_sop_streamed_order2(
        model = model,
        newdata = newdata,
        times = times,
        settings = settings,
        Gamma = Gamma,
        rows_prepared = TRUE
      )
    }
    resolved_times <- dimnames(streamed)[[2L]]
    out <- streamed
  }
  dimnames(out) <- list(
    rownames(newdata),
    resolved_times,
    as_state_labels(settings$y_levels)
  )
  out
}

# The rows the engines predict from, checked and with their previous states
# in the form the model reads them. Both are needed wherever prediction rows
# enter an engine: `predict_markov_sops()`, which every SOP route passes
# through, and `build_sop_plan()` when the inference paths call it directly on
# the rows of an earlier result.
prepare_prediction_rows <- function(model, data, settings) {
  stop_missing_predictors(model, data, settings)
  normalize_prediction_states(model, data, settings)
}
