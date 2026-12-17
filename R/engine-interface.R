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

model_design_matrix.mostm <- function(model, newdata, ...) {
  model_design_matrix(model$fit, newdata, ...)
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

model_gamma_matrix.mostm <- function(model, beta = NULL) {
  model_gamma_matrix(model$fit, beta = beta)
}

model_gamma_matrix.default <- function(model, beta = NULL) {
  mostr_abort(
    "model_gamma_matrix() only supports `mostm` (orm/vglm), `vglm`, and `orm` objects."
  )
}

model_predict_response <- function(model, newdata, ...) {
  model_predict_response_dispatch(model, newdata, ...)
}

model_predict_response_dispatch <- function(model, newdata, ...) {
  UseMethod("model_predict_response")
}

model_predict_response.mostm <- function(model, newdata, ...) {
  if (identical(model$engine, "blrm")) {
    dots <- list(...)
    if (is.null(dots$id_var)) {
      dots$id_var <- model$settings$id_var
    }
    if (
      is.null(dots$cppo_env) &&
        "cppo_env" %in% names(formals(predict_blrm_response_markov))
    ) {
      dots$cppo_env <- parent.frame(2L)
    }
    return(do.call(
      predict_blrm_response_markov,
      c(list(object = model$fit, newdata = newdata), dots)
    ))
  }
  model_predict_response(model$fit, newdata, ...)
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

model_factor_levels.mostm <- function(model, varname) {
  model_factor_levels(model$fit, varname)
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

model_ylevels.mostm <- function(model) {
  model$settings$y_levels %||% model_ylevels(model$fit)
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

model_threshold_count.mostm <- function(model) {
  model_threshold_count(model$fit)
}

model_threshold_count.default <- function(model) {
  NULL
}

# Whether `model` is supported by the compiled C++ SOP engines (Track 1 for
# frequentist `orm`/`vglm` fits and Track 2 for `blrm` and frequentist MVN).
# Custom `mostm` subclasses without compiled support fall through to the
# universal pure-R engine `soprob_markov_pure_r()`.
model_supports_compiled_sops <- function(model) {
  fit <- sops_model_fit(model)
  if (inherits(fit, "blrm") || inherits(fit, "orm")) {
    return(TRUE)
  }
  if (inherits(fit, "vglm") && methods::is(fit, "vglm")) {
    return(isTRUE(tryCatch(
      !is.null(methods::slot(fit, "constraints")),
      error = function(e) FALSE
    )))
  }
  FALSE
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
    blrm = list(robust = NULL, model = NULL, info = NULL),
    mostr_abort("Unsupported Markov model engine: `", engine, "`.")
  )
}

# --- Shared Engine Helpers ---------------------------------------------------

#' Validate Model for Markov Simulation
#'
#' Internal helper that checks whether a model is compatible with Markov
#' simulation. Validates the `mostm` wrapper and engine-specific constraints
#' (such as cumulative reverse = TRUE for vglm and logistic link for orm).
#'
#' @param object A fitted `mostm` object
#' @return NULL (invisibly) if valid, otherwise throws an error
#' @keywords internal
validate_markov_model <- function(object) {
  validate_mostm(object)

  switch(
    object$engine,
    blrm = validate_markov_model_blrm(object$fit),
    vglm = validate_markov_model_vglm(object$fit),
    orm = validate_markov_model_orm(object$fit),
    mostr_abort("Unsupported Markov model engine: `", object$engine, "`.")
  )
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
