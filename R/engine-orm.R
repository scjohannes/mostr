# ORM (rms::orm) engine implementation.

mostm_fit_orm <- function(setup, ...) {
  formula <- setup$formula
  data <- setup$data
  subset_rows <- setup$subset_rows
  fit_call <- quote(rms::orm(
    formula = formula,
    data = data,
    ...,
    x = TRUE,
    y = TRUE
  ))
  if (!is.null(setup$prior_weight_column)) {
    fit_call$weights <- as.name(setup$prior_weight_column)
  }
  if (!is.null(subset_rows)) {
    fit_call$subset <- quote(subset_rows)
  }
  # With weights, rms::orm() warns that its own bootstrap ignores them; see
  # suppress_orm_weights_warning() for why mostr hides that one warning.
  fit <- suppress_orm_weights_warning(eval(fit_call))
  # When its fitting algorithm fails, rms::orm() returns an object that holds
  # only `fail = TRUE` instead of stopping.
  if (isTRUE(fit$fail)) {
    stop_failed_orm_fit()
  }

  fit_frame <- markov_rms_model_frame(
    formula,
    data,
    setup$dots,
    subset = subset_rows,
    weight_column = setup$prior_weight_column,
    eval_env = setup$eval_env
  )
  list(fit = fit, fit_data = markov_align_model_data(data, fit_frame))
}

engine_robcov_orm <- function(fit, cluster, type, cadjust) {
  comp <- robcov_orm_components(
    fit,
    cluster = cluster,
    type = type,
    cadjust = cadjust
  )
  list(
    robust = comp$covariance,
    model = comp$model_vcov,
    info = list(
      type = comp$type,
      cadjust = comp$cadjust,
      adjustment_factor = comp$adjustment_factor,
      bread = comp$bread,
      bread_type = comp$bread_source,
      scores = comp$scores,
      influence_beta_obs = comp$influence_beta_obs,
      meat = comp$meat,
      cluster = comp$cluster,
      n = comp$n_represented,
      n_rows = comp$n_rows,
      n_clusters = comp$n_clusters,
      weighted = comp$weighted,
      penalty_gradient_removed = comp$penalty_gradient_removed,
      covariance_identity = comp$covariance,
      bread_diagnostics = NULL,
      convergence = NULL
    )
  )
}

validate_markov_model_orm <- function(model) {
  if (orm_has_random_effects(model)) {
    stop_unsupported_orm_random_effects()
  }
  family <- model$family
  if (
    is.null(family) ||
      length(family) != 1L ||
      !identical(tolower(as.character(family)), "logistic")
  ) {
    stop_unsupported_markov_link(family)
  }
  invisible(NULL)
}

coerce_orm_factors <- function(model, newdata) {
  if (inherits(model, "mostm_orm")) {
    model <- model$fit
  }
  design <- model$Design
  categorical <- design$name[design$assume.code %in% c(5L, 8L)]
  fitted_levels <- lapply(
    stats::setNames(nm = categorical),
    function(nm) as.character(design$parms[[nm]])
  )
  factors_with_fitted_levels(newdata, fitted_levels, "orm")
}

model_design_matrix.orm <- function(
  model,
  newdata,
  include_intercept = FALSE,
  ...
) {
  if (is.null(model$Design) || is.null(model$sformula)) {
    mostr_abort(
      "Fast orm prediction requires a model fitted by rms::orm() with ",
      "stored Design metadata."
    )
  }

  design <- model$Design
  newdata <- coerce_orm_factors(model, newdata)

  oldopts <- options(
    contrasts = c(factor = "contr.treatment", ordered = "contr.treatment"),
    Design.attr = design
  )
  on.exit(
    {
      options(contrasts = oldopts$contrasts)
      options(Design.attr = oldopts$Design.attr)
    },
    add = TRUE
  )

  formulano <- add_rms_formula_helpers(model$sformula)
  Terms <- stats::delete.response(
    stats::terms(formulano, specials = "strat")
  )
  attr(Terms, "intercept") <- 1L

  strata_terms <- attr(Terms, "specials")$strat
  Terms_ns <- if (length(strata_terms)) {
    Terms[-strata_terms]
  } else {
    Terms
  }

  mf <- stats::model.frame(Terms, newdata, na.action = stats::na.pass)
  X <- stats::model.matrix(Terms_ns, mf)[, -1L, drop = FALSE]

  expected_cols <- design$colnames
  if (length(expected_cols) != ncol(X)) {
    mostr_abort(
      "Could not reconstruct the orm design matrix. Expected ",
      length(expected_cols),
      " columns, got ",
      ncol(X),
      "."
    )
  }
  colnames(X) <- expected_cols

  if (include_intercept) {
    X <- cbind("(Intercept)" = 1, X)
  }

  X
}

model_gamma_matrix.orm <- function(model, beta = NULL) {
  if (is.null(beta)) {
    beta <- stats::coef(model)
  }

  if (is.null(model$non.slopes) || length(model$non.slopes) != 1L) {
    mostr_abort("Cannot determine the number of orm threshold coefficients.")
  }

  M <- model$non.slopes
  if (length(beta) < M) {
    mostr_abort(
      "Coefficient vector is shorter than the number of orm thresholds."
    )
  }

  if (length(beta) != length(stats::coef(model))) {
    mostr_abort(
      "Length of beta (",
      length(beta),
      ") does not match number of model coefficients (",
      length(stats::coef(model)),
      ")."
    )
  }

  if (!is.null(names(stats::coef(model)))) {
    names(beta) <- names(stats::coef(model))
  }

  intercepts <- beta[seq_len(M)]
  slopes <- beta[-seq_len(M)]
  slope_names <- names(stats::coef(model))[-seq_len(M)]

  Gamma <- matrix(
    rep(slopes, each = M),
    nrow = M,
    ncol = length(slopes),
    dimnames = list(
      paste0("eta", seq_len(M)),
      slope_names
    )
  )

  Gamma <- cbind("(Intercept)" = intercepts, Gamma)
  rownames(Gamma) <- paste0("eta", seq_len(M))
  Gamma
}

model_predict_response.orm <- function(model, newdata, ...) {
  predict_orm_response_markov(model, newdata)
}

predict_orm_response_markov <- function(object, newdata) {
  if (inherits(object, "mostm_orm")) {
    object <- object$fit
  }
  Gamma <- model_gamma_matrix(object)
  X <- model_design_matrix(object, newdata, include_intercept = TRUE)
  X <- X[, colnames(Gamma), drop = FALSE]
  probs <- lp_to_probs(tcrossprod(X, Gamma), nrow(Gamma))
  colnames(probs) <- as_state_labels(object$yunique)
  probs
}

model_factor_levels.orm <- function(model, varname) {
  design <- tryCatch(model$Design, error = function(e) NULL)
  # rms keeps other settings in `parms` too, such as the knots of
  # rcs(yprev, 4), which are not levels. Only categorical terms (the codes
  # that coerce_orm_factors() turns into factors) have levels.
  categorical <- design$name[design$assume.code %in% c(5L, 8L)]
  if (varname %in% categorical && !is.null(design$parms[[varname]])) {
    return(as.character(design$parms[[varname]]))
  }
  NULL
}

model_ylevels.orm <- function(model) {
  model$yunique
}

model_threshold_count.orm <- function(model) {
  if (is.null(model$non.slopes) || length(model$non.slopes) != 1L) {
    return(NULL)
  }
  as.integer(model$non.slopes)
}
