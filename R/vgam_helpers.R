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
  if (inherits(model, "robcov_vglm")) {
    model <- model$vglm_fit
  }
  if (inherits(model, "vglm")) {
    return(get_effective_coefs_vglm(model, beta = beta))
  }

  if (mostr_is_nonpo_fit(model)) {
    mostr_abort(
      "`get_effective_coefs()` applies to linear-threshold models (`mostr_fit` ",
      "without `s()`/`non_po`, `orm`, and `vglm`). Penalized / non-PO ",
      "`mostr_fit` models use a nonlinear log-spacing threshold parameterization; ",
      "use `coef(model)` and `predict(model, type = \"lp\")`."
    )
  }
  if (inherits(model, c("mostr_fit", "orm"))) {
    return(get_effective_coefs_orm(model, beta = beta))
  }

  mostr_abort("get_effective_coefs only supports mostr_fit, vglm, and orm objects.")
}

get_effective_coefs_vglm <- function(model, beta = NULL) {
  if (is.null(beta)) {
    beta <- coef(model)
  }

  C_list <- VGAM::constraints(model)

  M <- nrow(C_list[[1]])
  P <- length(C_list)
  term_names <- names(C_list)

  Gamma <- matrix(0, nrow = M, ncol = P)
  colnames(Gamma) <- term_names
  rownames(Gamma) <- paste0("eta", 1:M)

  # vglm stores coefficients in the order of the terms in constraints()
  current_idx <- 1

  for (j in seq_along(C_list)) {
    term <- term_names[j]
    C_j <- C_list[[j]] # Matrix [M x k]
    k <- ncol(C_j)
    beta_chunk <- beta[current_idx:(current_idx + k - 1)]

    # Effective coefficients of this term, C_j %*% beta_j: a vector of length M
    gamma_j <- C_j %*% beta_chunk
    Gamma[, term] <- as.vector(gamma_j)

    current_idx <- current_idx + k
  }

  if (current_idx - 1 != length(beta)) {
    warning(
      "Mismatch in coefficient consumption. ",
      "Expected ",
      length(beta),
      ", consumed ",
      current_idx - 1
    )
  }

  return(Gamma)
}

get_effective_coefs_orm <- function(model, beta = NULL) {
  if (is.null(beta)) {
    beta <- stats::coef(model)
  }

  if (is.null(model$non.slopes) || length(model$non.slopes) != 1) {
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
