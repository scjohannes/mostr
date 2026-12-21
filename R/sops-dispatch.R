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
#' @param include_re For `borm` fits with `cluster()`, include the estimated
#'   random effects. Each row of `newdata` gets the estimated random effect of
#'   its value of the variable inside `cluster()` of the model formula,
#'   usually the participant ID column (`id_var` of [mostm()]); the value must be
#'   one that was in the fitted data. Only `borm` fits have random effects, so
#'   `TRUE` gives an error for other fits.
#' @param n_draws Number of `borm` posterior draws. `NULL` (the default) uses
#'   all stored posterior draws; pass a positive whole number to subsample a
#'   large posterior (for example, more than 4,000 draws).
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
  n_draws = NULL,
  seed = NULL,
  ...
) {
  check_unused_dots(...)
  stop_include_re_without_borm(model, include_re)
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
    seed = seed
  )
}

# Unwrap a `mostm` object (Option A1) or legacy `robcov_vglm` to its raw engine
# fit (`orm`, `vglm`, or `borm`).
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
  if (inherits(fit, "borm")) {
    return("borm")
  }
  if (inherits(fit, "vglm")) {
    return("vglm")
  }
  if (inherits(fit, "orm")) {
    return("orm")
  }
  NULL
}

is_borm_model <- function(model) {
  identical(sops_model_engine(model), "borm")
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
  n_draws = NULL,
  seed = NULL,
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
  # compiled SOP support. Standard `orm`/`vglm`/`borm` fits never auto-fallback.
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
      seed = seed
    ))
  }

  # Track 2: Compiled multi-draw engine for Bayesian `borm` fits.
  if (is_borm_model(model)) {
    return(predict_markov_sops_draws(
      model = model,
      newdata = newdata,
      times = times,
      settings = settings,
      include_re = include_re,
      n_draws = n_draws,
      seed = seed,
      rows_prepared = TRUE
    ))
  }

  # Track 1: Compiled frequentist (`orm` / `vglm`) point and refit engine.
  # Deduplicates identical prediction profiles, routes first-order
  # split-eligible fits through `cpp_run_sop_split_draws()`, and uses the
  # pre-built multi-visit plan or streamed C++ kernels otherwise.
  validate_fast_previous_state_support(model, settings)
  fit <- sops_model_fit(model)
  Gamma <- model_gamma_matrix(fit)

  dedup <- deduplicate_sop_profiles(model, newdata, settings)
  if (!is.null(dedup) && dedup$n_unique < nrow(newdata)) {
    newdata_u <- newdata[dedup$first_idx, , drop = FALSE]
    res <- tryCatch(
      run_track1_frequentist_sops(
        model = model,
        newdata = newdata_u,
        times = times,
        settings = settings,
        Gamma = Gamma,
        allow_split = TRUE
      ),
      mostr_crossed_thresholds = function(e) {
        # Re-run on un-deduplicated rows so crossed-profile counts match
        # `nrow(newdata)` exactly.
        run_track1_frequentist_sops(
          model = model,
          newdata = newdata,
          times = times,
          settings = settings,
          Gamma = Gamma,
          allow_split = FALSE
        )
      }
    )
    out <- res$values[dedup$map, , , drop = FALSE]
    resolved_times <- res$times
  } else {
    res <- run_track1_frequentist_sops(
      model = model,
      newdata = newdata,
      times = times,
      settings = settings,
      Gamma = Gamma,
      allow_split = TRUE
    )
    out <- res$values
    resolved_times <- res$times
  }

  dimnames(out) <- list(
    rownames(newdata),
    resolved_times,
    as_state_labels(settings$y_levels)
  )
  out
}

# Execute Track 1 compiled frequentist SOP prediction on prepared `newdata`
# (split kernel first for 1st-order eligible fits, then prebuilt plan within
# `mostr.execution_plan_max_bytes`, then streamed C++ above it).
run_track1_frequentist_sops <- function(
  model,
  newdata,
  times,
  settings,
  Gamma,
  allow_split = TRUE
) {
  if (isTRUE(allow_split) && is.null(settings$p2_var)) {
    split_plan <- build_sop_split_plan(
      model = model,
      newdata_u = newdata,
      times = times,
      settings = settings,
      rows_prepared = TRUE,
      require_budget = TRUE
    )
    if (!is.null(split_plan)) {
      res <- run_sop_split_plan(
        split_plan = split_plan,
        model = model,
        Gamma = Gamma,
        n_threads = 1L
      )
      if (!any(res$has_na) && !any(res$crossed_draws)) {
        out <- array(
          res$values,
          dim = c(
            split_plan$U_chain,
            length(split_plan$times),
            split_plan$n_states
          )
        )
        return(list(values = out, times = split_plan$times))
      }
      # Crossed thresholds or NAs: fall through to non-split Track 1 for exact
      # profile counts and visit-level diagnostics.
    }
  }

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
    return(list(values = run_sop_plan(plan, Gamma), times = plan$times))
  }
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
  list(values = streamed, times = dimnames(streamed)[[2L]])
}

# Model predictor variables relevant for profile deduplication. For `borm`
# fits, keeps the `cluster()` column only when `include_re = TRUE` (unless it
# also appears in `sformula`/`zsformula`).
sop_dedup_model_variables <- function(model, settings, include_re = FALSE) {
  if (is_borm_model(model)) {
    fit <- unwrap_borm_fit(sops_model_fit(model))
    formulas <- Filter(Negate(is.null), list(fit$sformula, fit$zsformula))
    if (
      length(formulas) == 0L ||
        !all(vapply(formulas, inherits, logical(1), "formula"))
    ) {
      return(NULL)
    }
    vars <- tryCatch(
      unique(unlist(lapply(formulas, function(f) all.vars(f[[length(f)]])))),
      error = function(e) NULL
    )
    if (is.null(vars) || "." %in% vars) {
      return(NULL)
    }
    if (isTRUE(include_re)) {
      cluster_var <- borm_cluster_var(fit, settings$id_var)
      if (
        is.character(cluster_var) &&
          length(cluster_var) == 1L &&
          nzchar(cluster_var)
      ) {
        vars <- unique(c(vars, cluster_var))
      }
    }
    return(vars)
  }
  markov_model_variables(model)
}

# Deduplicate prediction profiles on model covariates + previous-state columns +
# `extra_keep_cols` minus `time_var`/`gap_var`/`exclude_cols` using the O(N)
# exact IEEE-754 kernel `dedup_profiles_native()`. Returns `NULL` when
# `options(mostr.use_r_engine = TRUE)` is set, `nrow(data) <= 1L`, model
# variables cannot be read, or any key column is non-atomic (matrix/list).
deduplicate_sop_profiles <- function(
  model,
  data,
  settings,
  extra_keep_cols = character(),
  exclude_cols = character(),
  include_re = FALSE
) {
  if (
    isTRUE(mostr_option("use_r_engine")) ||
      !is.data.frame(data) ||
      nrow(data) <= 1L
  ) {
    return(NULL)
  }
  model_vars <- sop_dedup_model_variables(
    model = model,
    settings = settings,
    include_re = include_re
  )
  if (is.null(model_vars)) {
    return(NULL)
  }

  key_cols <- unique(c(
    model_vars,
    settings$p_var,
    settings$p2_var,
    extra_keep_cols
  ))
  key_cols <- setdiff(
    key_cols,
    c(settings$time_var, settings$gap_var, exclude_cols)
  )
  key_cols <- intersect(key_cols, names(data))

  n_orig <- nrow(data)
  if (length(key_cols) == 0L) {
    return(list(
      first_idx = 1L,
      map = rep.int(1L, n_orig),
      counts = as.integer(n_orig),
      n_unique = 1L,
      n_orig = n_orig,
      key_cols = character()
    ))
  }

  cols <- vector("list", length(key_cols))
  for (i in seq_along(key_cols)) {
    col <- data[[key_cols[i]]]
    if (
      !is.null(dim(col)) ||
        !(typeof(col) %in% c("integer", "logical", "double", "character"))
    ) {
      return(NULL)
    }
    cols[[i]] <- col
  }

  res <- dedup_profiles_native(cols)
  list(
    first_idx = res$first_idx,
    map = res$map,
    counts = res$counts,
    n_unique = length(res$first_idx),
    n_orig = n_orig,
    key_cols = key_cols
  )
}

# Deduplicate prediction/baseline profiles for per-profile chunked draws (both
# frequentist MVN and Bayesian `borm`), returning unique rows `data_u`,
# representative indices `first_idx`, full-to-unique map `map`, and count `n_u`.
dedup_profile_rows <- function(
  model,
  data,
  settings,
  exclude_cols = character(),
  include_re = FALSE
) {
  n <- nrow(data)
  dedup <- deduplicate_sop_profiles(
    model = model,
    data = data,
    settings = settings,
    exclude_cols = exclude_cols,
    include_re = include_re
  )
  if (!is.null(dedup) && dedup$n_unique < n) {
    list(
      first_idx = dedup$first_idx,
      map = dedup$map,
      data_u = data[dedup$first_idx, , drop = FALSE],
      n_u = dedup$n_unique
    )
  } else {
    list(
      first_idx = seq_len(n),
      map = seq_len(n),
      data_u = data,
      n_u = n
    )
  }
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
