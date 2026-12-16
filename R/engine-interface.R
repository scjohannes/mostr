# Symmetrical model-engine S3 interface, dispatchers, and shared helpers.

# --- S3 Engine Generics ------------------------------------------------------
#
# Each internal generic dispatches through a package-scoped helper so that
# `UseMethod()` finds the unexported engine methods in the `mostr` namespace
# even when a caller invokes `mostr:::model_*()` from outside the package
# (for example, in tests against an installed build) without registering
# internal S3 methods in `NAMESPACE`.

model_design_matrix <- function(model, newdata, ...) {
  model_design_matrix_dispatch(model, newdata, ...)
}

model_design_matrix_dispatch <- function(model, newdata, ...) {
  UseMethod("model_design_matrix")
}

model_design_matrix.default <- function(model, newdata, ...) {
  mostr_abort(
    "model_design_matrix() does not support objects of class '",
    class(model)[1L],
    "'."
  )
}

model_gamma_matrix <- function(model, beta = NULL) {
  model_gamma_matrix_dispatch(model, beta = beta)
}

model_gamma_matrix_dispatch <- function(model, beta = NULL) {
  UseMethod("model_gamma_matrix")
}

model_gamma_matrix.default <- function(model, beta = NULL) {
  mostr_abort("get_effective_coefs only supports vglm and orm objects.")
}

model_predict_response <- function(model, newdata, ...) {
  model_predict_response_dispatch(model, newdata, ...)
}

model_predict_response_dispatch <- function(model, newdata, ...) {
  UseMethod("model_predict_response")
}

model_predict_response.default <- function(model, newdata, ...) {
  mostr_abort(
    "model_predict_response() does not support objects of class '",
    class(model)[1L],
    "'."
  )
}

model_factor_levels <- function(model, varname) {
  model_factor_levels_dispatch(model, varname)
}

model_factor_levels_dispatch <- function(model, varname) {
  UseMethod("model_factor_levels")
}

model_factor_levels.default <- function(model, varname) {
  NULL
}

model_ylevels <- function(model) {
  model_ylevels_dispatch(model)
}

model_ylevels_dispatch <- function(model) {
  UseMethod("model_ylevels")
}

model_ylevels.default <- function(model) {
  NULL
}

model_threshold_count <- function(model) {
  model_threshold_count_dispatch(model)
}

model_threshold_count_dispatch <- function(model) {
  UseMethod("model_threshold_count")
}

model_threshold_count.default <- function(model) {
  NULL
}

# --- Engine Dispatchers ------------------------------------------------------

engine_fit <- function(engine, setup, ...) {
  switch(
    engine,
    orm = mostm_fit_orm(setup, ...),
    vglm = mostm_fit_vglm(setup, ...),
    blrm = mostm_fit_blrm(setup, ...),
    mostr_abort("Unsupported Markov model engine: `", engine, "`.")
  )
}

engine_robcov <- function(engine, fit, cluster, type, cadjust) {
  switch(
    engine,
    orm = engine_robcov_orm(
      fit,
      cluster = cluster,
      type = type,
      cadjust = cadjust
    ),
    vglm = engine_robcov_vglm(
      fit,
      cluster = cluster,
      type = type,
      cadjust = cadjust
    ),
    blrm = fit,
    mostr_abort("Unsupported Markov model engine: `", engine, "`.")
  )
}

# --- Shared Engine Helpers ---------------------------------------------------

#' Validate Model for Markov Simulation
#'
#' Internal helper that checks whether a model is compatible with Markov
#' simulation. For vglm models, verifies that the family is cumulative with
#' reverse = TRUE.
#'
#' @param object A fitted model object
#' @return NULL (invisibly) if valid, otherwise throws an error
#' @keywords internal
validate_markov_model <- function(object) {
  # Unwrap robcov_vglm if needed
  model_chk <- if (inherits(object, "robcov_vglm")) {
    object$vglm_fit
  } else {
    object
  }

  expected_engine <- if (inherits(model_chk, "blrm")) {
    "blrm"
  } else if (inherits(model_chk, "vglm")) {
    "vglm"
  } else if (inherits(model_chk, "orm")) {
    "orm"
  } else {
    NULL
  }
  if (
    !is.null(expected_engine) &&
      !identical(markov_model_engine(object), expected_engine)
  ) {
    mostr_abort(
      "Model-based Markov workflows require fits created by `mostm()`. ",
      "Refit this model with `mostm(engine = \"",
      expected_engine,
      "\")`."
    )
  }

  if (inherits(model_chk, "blrm")) {
    return(validate_markov_model_blrm(model_chk))
  }
  if (inherits(model_chk, "vglm")) {
    return(validate_markov_model_vglm(model_chk))
  }
  if (inherits(model_chk, "orm")) {
    return(validate_markov_model_orm(model_chk))
  }

  invisible(NULL)
}

# Each column of `newdata` named in `fitted_levels` (a list of level vectors)
# as a factor with those levels, whatever its type: numbers and characters
# are matched to the levels by their labels. Values that are not fitted levels
# are refused, naming the column, because they would otherwise become missing
# values or an error from deep inside the engine. Missing values stay missing,
# for the refusals that name them later. An ordered factor stays ordered; the
# fitted contrasts are passed to model.matrix(), so a column that arrives
# plain gets the same design.
factors_with_fitted_levels <- function(newdata, fitted_levels, engine) {
  for (nm in intersect(names(fitted_levels), names(newdata))) {
    values <- newdata[[nm]]
    coerced <- factor(
      as.character(values),
      levels = as.character(fitted_levels[[nm]]),
      ordered = is.ordered(values)
    )
    bad <- is.na(coerced) & !is.na(values)
    if (any(bad)) {
      bad_values <- unique(as.character(values[bad]))
      mostr_abort(
        "Values in `",
        nm,
        "` are not among fitted ",
        engine,
        " levels: ",
        paste(utils::head(bad_values, 5), collapse = ", "),
        if (length(bad_values) > 5) " ..." else ""
      )
    }
    newdata[[nm]] <- coerced
  }

  newdata
}

add_rms_formula_helpers <- function(formula) {
  if (!inherits(formula, "formula")) {
    return(formula)
  }

  formula_env <- environment(formula)
  if (is.null(formula_env)) {
    formula_env <- parent.frame()
  }

  helper_env <- new.env(parent = formula_env)

  for (handler in rms_basis_registry()) {
    helper <- handler$helper
    if (!exists(helper, envir = formula_env, inherits = TRUE)) {
      assign(
        helper,
        utils::getFromNamespace(helper, "rms"),
        envir = helper_env
      )
    }
  }
  if (!exists("%ia%", envir = formula_env, inherits = TRUE)) {
    assign(
      "%ia%",
      utils::getFromNamespace("%ia%", "rms"),
      envir = helper_env
    )
  }

  environment(formula) <- helper_env
  formula
}

# --- Phase 2 -> 3 Compatibility Seam -----------------------------------------

#' Calculate Effective Coefficients for Fast Prediction
#'
#' Computes the "effective coefficients" matrix for a fitted ordinal model.
#' For `vglm` objects, this matrix combines the raw coefficients with the
#' constraint matrices. For `orm` objects, threshold coefficients are stored in
#' the intercept column and slope coefficients are replicated across
#' thresholds. In both cases this allows fast linear predictor calculation via
#' simple matrix multiplication with the "small" design matrix.
#'
#' @param model A fitted `vglm` or `orm` object, or the `robcov_vglm` object
#'   that `mostm(engine = "vglm")` returns.
#' @param beta Optional coefficient vector to use instead of `coef(model)`.
#'   This is used internally for simulation draws.
#'
#' @return A matrix \eqn{\Gamma} with dimensions \eqn{L \times q}, where
#'   \eqn{L} is the number of linear predictors (\eqn{K - 1} for an ordinal
#'   model with \eqn{K} states) and \eqn{q} is the number of columns in the
#'   small design matrix, including its intercept column.
#'
#' @details
#' Let \eqn{\beta} contain all model coefficients. For small-design column
#' \eqn{j = 1,\ldots,q}, let \eqn{C_j} be its \eqn{L \times p_j} constraint
#' matrix and \eqn{\beta_j} its block of \eqn{p_j} coefficients from \eqn{\beta}.
#' The complete coefficient count is \eqn{p = \sum_{j=1}^q p_j}.
#' The contribution to the column vector of linear predictors \eqn{\eta}
#' is \eqn{x_j C_j \beta_j}, where \eqn{x_j} is that design-column value.
#' This function calculates \eqn{\Gamma_j = C_j \beta_j} and places this
#' length-\eqn{L} vector in column \eqn{j} of \eqn{\Gamma}.
#' For `orm` models, only full
#' proportional odds models are supported, so each slope coefficient contributes
#' equally to every threshold-specific linear predictor.
#'
#' For a new observation with length-\eqn{q} design row \eqn{\mathbf{x}},
#' prediction is \eqn{\eta = \Gamma \mathbf{x}^\top}, where \eqn{\top}
#' denotes transpose. The dimensions are \eqn{(L \times q)(q \times 1)}.
#'
#' @examplesIf rlang::is_installed("rms")
#' trial <- sim_markov("actt2", n_patients = 40, times = 1:6, seed = 1)
#' markov_data <- prepare_markov_data(trial, absorb = 8)
#' fit <- rms::orm(y ~ time + tx + yprev, data = markov_data, x = TRUE, y = TRUE)
#'
#' effective <- get_effective_coefs(fit)
#' dim(effective)
#'
#' @export
get_effective_coefs <- function(model, beta = NULL) {
  model_gamma_matrix(model, beta = beta)
}

# --- Temporary Wave 2A Internal Aliases (swept in Wave 2B) -------------------

get_model_factor_levels <- model_factor_levels

orm_model_matrix <- function(model, newdata, include_intercept = FALSE) {
  if (!inherits(model, "orm")) {
    mostr_abort("orm_model_matrix() requires an orm model.")
  }
  model_design_matrix(model, newdata, include_intercept = include_intercept)
}

vglm_prediction_design <- function(
  model,
  newdata,
  terms = stats::delete.response(stats::terms(model))
) {
  model_design_matrix(model, newdata, terms = terms)
}

# --- Temporary Wave 2A Error Helper Copies (dropped in Wave 2B after merge) --

# Only `rmsb::blrm()` fits have random effects, so `include_re = TRUE` on any
# other fit would otherwise be ignored without notice. Every public function
# with an `include_re` argument calls this before doing any work.
stop_include_re_without_blrm <- function(model, include_re) {
  if (!isTRUE(include_re)) {
    return(invisible(NULL))
  }
  fit <- if (inherits(model, "robcov_vglm")) model$vglm_fit else model
  if (inherits(fit, "blrm")) {
    return(invisible(NULL))
  }
  engine <- markov_model_engine(model) %||% class(fit)[1]
  mostr_abort(
    "`include_re = TRUE` adds each patient's random effect to the ",
    "predictions, and only models fitted with `rmsb::blrm()` ",
    "(`mostm(engine = \"blrm\")`) have random effects. This model was fitted ",
    "with engine \"",
    engine,
    "\"; drop `include_re` or set it to FALSE."
  )
}

stop_unsupported_markov_link <- function(link = NULL) {
  message <- paste0(
    "Only cumulative-logit models are supported; ",
    "refit the model with a logit link."
  )
  mostr_abort(
    message,
    class = "mostr_unsupported_link",
    data = list(
      link = if (length(link)) as.character(link) else NA_character_
    )
  )
}
