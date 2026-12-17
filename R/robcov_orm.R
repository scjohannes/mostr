markov_sandwich_adjustment <- function(
  n,
  p,
  n_clusters,
  type = c("HC0", "HC1"),
  cadjust = FALSE
) {
  type <- match.arg(type)
  if (!is.logical(cadjust) || length(cadjust) != 1L || is.na(cadjust)) {
    mostr_abort("`cadjust` must be TRUE or FALSE.")
  }

  adjustment_factor <- 1
  if (type == "HC1") {
    if (n <= p) {
      mostr_abort(
        "`type = \"HC1\"` requires more observations than parameters."
      )
    }
    adjustment_factor <- adjustment_factor * ((n - 1) / (n - p))
  }
  if (cadjust) {
    adjustment_clusters <- n_clusters %||% n
    if (adjustment_clusters < 2L) {
      mostr_abort(
        "`cadjust = TRUE` requires at least two independent clusters."
      )
    }
    adjustment_factor <- adjustment_factor *
      (adjustment_clusters / (adjustment_clusters - 1))
  }

  adjustment_factor
}

markov_assemble_sandwich <- function(
  sandwich_scores, # scores summed within participants
  bread,
  n,
  p,
  n_clusters,
  type = c("HC0", "HC1"),
  cadjust = FALSE
) {
  type <- match.arg(type)
  adjustment_factor <- markov_sandwich_adjustment(
    n = n,
    p = p,
    n_clusters = n_clusters,
    type = type,
    cadjust = cadjust
  )
  # `sandwich_scores` (G x p) holds each participant's summed log-likelihood
  # gradient (score) for each parameter. Every column sums to 0 at the MLE.
  #
  # Interpreting a score contribution (holding all parameters at beta_hat):
  # If we nudge a parameter slightly upward, does this row's observed outcome
  # become more or less likely? A positive score means a slightly higher
  # parameter value increases that row's log-likelihood.
  #
  # The meat M = c * S'S estimates how much the total score varies and covaries
  # across samples:
  # - Diagonal (j, j): square each participant's score for parameter j and sum.
  #   With strong intra-participant correlation, a participant's daily scores tend to
  #   point in the same direction, so summing within participant before squaring
  #   gives a large number. With weak intra-participant correlation, daily scores
  #   partly cancel out toward 0 before squaring, giving a smaller number.
  # - Off-diagonal (j, k): multiply each participant's scores for parameters j and
  #   k (e.g. time and tx) and sum across all G participants.
  meat <- crossprod(sandwich_scores) * adjustment_factor

  # Bread B = I^-1 is the inverse of the observed information matrix, which
  # measures the curvature (steepness) of the log-likelihood peak:
  # - Steep peak -> large I -> small B: a participant's score barely moves beta_hat.
  # - Flat hill  -> small I -> large B: the same score moves beta_hat further.
  #
  # Why `sandwich_scores %*% bread` gives each participant's influence on beta_hat:
  # At the MLE all participant scores sum to 0. Dropping participant g leaves the
  # remaining participants' scores at -s_g. One Newton step back to a zero score
  # solves I * (beta_hat - beta_hat_(-g)) ~= s_g, giving:
  #   beta_hat - beta_hat_(-g) ~= I^-1 %*% s_g = B %*% s_g.
  #
  # With multiple parameters, multiplying row s_g by the full matrix B combines
  # participant g's direct pull on a parameter (e.g., s_alpha * Var(alpha)) with
  # spillover from every other parameter through their covariances (e.g.,
  # s_tx * Cov(alpha, tx)). That is why even a control participant with s_tx = 0
  # still influences beta_hat_tx via the intercepts.
  #
  # Result (G x p): one row per participant, one column per estimated coefficient.
  # - A positive entry +d means dropping that participant and refitting would lower
  #   that estimated coefficient by roughly d.
  # - Every column still sums to 0 (at the unpenalized MLE).
  transformed_scores <- sandwich_scores %*% bread

  # Because beta_hat - beta* ~= sum_g t_g over independent participants and each
  # t_g = B %*% s_g already scales like 1/G (just like (x_g - mean(x)) / G for
  # a sample mean, where Var(mean) = (G / (G - 1)) * sum(((x_g - xbar) / G)^2)),
  # squaring and summing `transformed_scores` gives Var(beta_hat) = B M B
  # directly, while staying numerically positive semidefinite.
  covariance <- crossprod(transformed_scores) * adjustment_factor
  covariance <- (covariance + t(covariance)) / 2 # Symmetrize rounding error.

  list(
    meat = meat,
    covariance = covariance,
    adjustment_factor = adjustment_factor
  )
}

# TRUE when the symmetric matrix `x` (a covariance, bread or information) is
# positive definite with room to spare for inversion. The orm and vglm robust
# covariances both use this rule, so that the two engines accept and refuse the
# same matrices.
markov_correlation_positive_definite <- function(x) {
  if (any(!is.finite(x))) {
    return(FALSE)
  }
  x <- x / 2 + t(x) / 2
  variances <- diag(x)
  # A positive definite matrix has positive diagonal entries. A zero or
  # negative one cannot be scaled to a correlation matrix (cov2cor() would
  # divide by its square root), and it already shows that the matrix is not
  # positive definite.
  if (!all(variances > 0)) {
    return(FALSE)
  }
  eigenvalues <- eigen(
    stats::cov2cor(x),
    symmetric = TRUE,
    only.values = TRUE
  )$values
  # The correlation matrix is checked so that covariate units do not matter: a
  # raw check refuses a well-conditioned covariance whose variances are all
  # about 1e-16. On the correlation scale the largest eigenvalue lies between 1
  # and p. Refuse when the smallest is at most p * 1e-10 times the largest:
  # inverting it would lose about 10 of 16 digits. On simulated trial fits the
  # ratio is 2e-4 to 3e-3 (measured Nov 2026), about 1e5 times above the
  # cut-off; only nearly duplicated covariates reach it.
  tolerance <- max(1, max(abs(eigenvalues))) *
    length(variances) *
    mostr_const("cor_pd_rel_tol")
  min(eigenvalues) > tolerance
}

validate_orm_case_weights <- function(model, n) {
  if (inherits(model, "mostm_orm")) {
    model <- model$fit
  }
  weights <- model$weights
  if (is.null(weights) || length(weights) == 0L) {
    return(rep(1, n))
  }
  if (!is.numeric(weights) || length(weights) != n) {
    mostr_abort(
      "Fitted orm case weights must be a numeric vector with one value per fitted row."
    )
  }
  if (any(!is.finite(weights)) || any(weights < 0)) {
    mostr_abort("Fitted orm case weights must be finite and nonnegative.")
  }
  as.numeric(weights)
}

validate_robcov_orm_fit <- function(fit) {
  if (!inherits(fit, "orm")) {
    mostr_abort("'fit' must be an orm object.")
  }
  if (isTRUE(fit$fail)) {
    stop_failed_orm_fit()
  }
  if (orm_has_random_effects(fit)) {
    stop_unsupported_orm_random_effects()
  }
  if (orm_has_censored_outcome(fit)) {
    mostr_abort(
      "`robcov_orm()` does not support censored (`Ocens()`) orm fits."
    )
  }
  if (!identical(fit$family, "logistic")) {
    mostr_abort(
      "`robcov_orm()` supports only ordinary ordinal logistic orm fits."
    )
  }
  if (is.null(fit$x) || is.null(fit$y)) {
    mostr_abort(
      "orm robust covariance requires `x = TRUE, y = TRUE` in the fitted model."
    )
  }
  if (orm_has_yde(fit) && is.null(fit$z)) {
    mostr_abort(
      "orm robust covariance with Y-dependent effects requires `x = TRUE, ",
      "y = TRUE` so that `fit$z` is stored in the fitted model."
    )
  }

  coefficients <- stats::coef(fit)
  if (
    !is.numeric(coefficients) ||
      !length(coefficients) ||
      is.null(names(coefficients)) ||
      anyNA(names(coefficients)) ||
      any(names(coefficients) == "") ||
      anyDuplicated(names(coefficients)) ||
      any(!is.finite(coefficients))
  ) {
    mostr_abort(
      "orm coefficients must be finite and have unique, non-missing names."
    )
  }
  coefficients
}

# TRUE when an orm fit maximized a penalized log-likelihood: it has a penalty
# matrix with a finite non-zero entry, or a non-zero `penalty`.
orm_fit_is_penalized <- function(fit) {
  penalty_matrix <- fit$penalty.matrix
  penalty <- unlist(fit$penalty, use.names = FALSE)
  (!is.null(penalty_matrix) &&
    length(penalty_matrix) > 0L &&
    any(is.finite(penalty_matrix) & penalty_matrix != 0)) ||
    (!is.null(penalty) &&
      length(penalty) > 0L &&
      any(is.finite(penalty) & penalty != 0))
}

# Gradient of the penalty 0.5 * beta' P beta at `coefficients`, as a named
# vector over all coefficients, or NULL for an unpenalized fit. rms stores P in
# `penalty.matrix`, already multiplied by the penalty, over the main
# linear-predictor slopes immediately following the M intercepts; intercepts
# and Y-dependent effect coefficients (`tau`) are unpenalized and have zero
# gradient.
orm_penalty_gradient <- function(fit, coefficients) {
  if (!orm_fit_is_penalized(fit)) {
    return(NULL)
  }
  penalty_matrix <- fit$penalty.matrix
  p <- length(coefficients)
  if (
    !is.matrix(penalty_matrix) ||
      nrow(penalty_matrix) != ncol(penalty_matrix) ||
      nrow(penalty_matrix) > p
  ) {
    mostr_abort(
      "The penalized orm fit's `penalty.matrix` must be a square matrix with ",
      "no more rows than there are coefficients."
    )
  }
  non_slopes <- fit$non.slopes
  if (
    is.null(non_slopes) ||
      length(non_slopes) != 1L ||
      !is.numeric(non_slopes) ||
      is.na(non_slopes) ||
      non_slopes < 0L ||
      non_slopes != as.integer(non_slopes)
  ) {
    mostr_abort(
      "Cannot determine the number of intercepts for the penalized orm fit."
    )
  }
  non_slopes <- as.integer(non_slopes)
  n_pen <- nrow(penalty_matrix)
  if (non_slopes + n_pen > p) {
    mostr_abort(
      "The penalized orm fit's `penalty.matrix` has more rows than ",
      "non-intercept coefficients."
    )
  }
  penalized_index <- non_slopes + seq_len(n_pen)
  gradient <- stats::setNames(numeric(p), names(coefficients))
  gradient[penalized_index] <- as.vector(
    penalty_matrix %*% coefficients[penalized_index]
  )
  gradient
}

orm_model_bread <- function(fit) {
  if (inherits(fit, "mostm_orm")) {
    fit <- fit$fit
  }
  coefficients <- stats::coef(fit)
  penalized <- orm_fit_is_penalized(fit)
  requested_penalty_variance <- fit$call$var.penalty
  requested_sandwich <- !is.null(requested_penalty_variance) &&
    identical(as.character(requested_penalty_variance)[1L], "sandwich")
  sandwich_penalty <- penalized &&
    (!is.null(fit$var.from.info.matrix) || requested_sandwich)

  if (sandwich_penalty && is.null(fit$var.from.info.matrix)) {
    mostr_abort(
      "The penalized orm fit used `var.penalty = \"sandwich\"` but does not ",
      "retain the required inverse-sensitivity matrix in ",
      "`var.from.info.matrix`."
    )
  }

  source <- "stats::vcov(fit, intercepts = \"all\")"
  if (sandwich_penalty) {
    bread <- fit$var.from.info.matrix
    # fit$var is already sandwiched; using it as bread would double-sandwich it.
    source <- "var.from.info.matrix"
  } else {
    bread <- fit$orig.var
    if (!is.null(bread)) {
      source <- "orig.var"
    } else {
      bread <- tryCatch(
        stats::vcov(fit, intercepts = "all"),
        error = function(e) NULL
      )
    }
  }
  if (is.null(bread)) {
    mostr_abort(
      "Could not obtain the full model-based covariance for the orm fit. ",
      "Refit with `x = TRUE, y = TRUE`."
    )
  }

  # Convert orm's covariance representation into a plain R matrix whose row and
  # column names match names(coef(fit)) (already plain when from stats::vcov).
  bread <- delta_normalize_orm_backend_matrix(bread, fit, names(coefficients))
  bread <- tryCatch(
    validate_coef_vcov(coefficients, bread, arg = "orm model bread"),
    error = function(error) {
      if (sandwich_penalty) {
        mostr_abort(
          "The penalized orm inverse-sensitivity matrix stored in ",
          "`var.from.info.matrix` is invalid: ",
          conditionMessage(error)
        )
      }
      mostr_abort(error)
    }
  )
  # Floating-point rounding error scales with entry magnitude; max(1, ...)
  # avoids dividing by 0 if the matrix were all zeros.
  symmetry_error <- max(abs(bread - t(bread))) / max(1, max(abs(bread)))
  if (
    !is.finite(symmetry_error) ||
      symmetry_error > mostr_const("matrix_symmetry_tol")
  ) {
    mostr_abort(
      if (sandwich_penalty) {
        "The penalized orm `var.from.info.matrix` is not numerically symmetric."
      } else {
        "`orm model bread` is not numerically symmetric."
      }
    )
  }
  if (!markov_correlation_positive_definite(bread)) {
    mostr_abort(
      if (sandwich_penalty) {
        "The penalized orm `var.from.info.matrix` must be positive definite."
      } else {
        "`orm model bread` must be positive definite."
      }
    )
  }

  list(bread = bread, source = source)
}

orm_robust_metadata <- function(model) {
  if (inherits(model, "mostm_orm")) {
    return(model$vcov$info)
  }
  attr(model, "markov_robust_covariance", exact = TRUE)
}

orm_stored_covariance_valid <- function(model, cluster = NULL) {
  if (inherits(model, "mostm_orm")) {
    if (is.null(model$vcov$robust) || is.null(model$vcov$info)) {
      return(FALSE)
    }
    if (!is.null(cluster) && !identical(cluster, model$vcov$info$cluster)) {
      return(FALSE)
    }
    return(TRUE)
  }
  metadata <- orm_robust_metadata(model)
  if (
    !inherits(model, "orm") ||
      is.null(metadata) ||
      !identical(metadata$backend, "orm") ||
      !identical(metadata$implementation, "mostr::robcov_orm") ||
      is.null(model$var) ||
      !identical(model$var, metadata$covariance_identity)
  ) {
    return(FALSE)
  }
  if (!is.null(cluster) && !identical(cluster, metadata$cluster)) {
    return(FALSE)
  }
  TRUE
}

robcov_orm_components <- function(
  fit,
  cluster = NULL,
  type = c("HC0", "HC1"),
  cadjust = NULL,
  compute_influence = TRUE
) {
  if (inherits(fit, "mostm_orm")) {
    fit <- fit$fit
  }
  coefficients <- validate_robcov_orm_fit(fit)
  type <- match.arg(type)
  if (
    !is.logical(compute_influence) ||
      length(compute_influence) != 1L ||
      is.na(compute_influence)
  ) {
    mostr_abort("`compute_influence` must be TRUE or FALSE.")
  }
  n <- nrow(fit$x)
  p <- length(coefficients)
  if (!identical(length(fit$y), n)) {
    mostr_abort(
      "Stored orm `x` and `y` components have inconsistent row counts."
    )
  }

  scores <- compute_scores_orm(fit)
  if (
    !is.matrix(scores) ||
      !identical(dim(scores), c(n, p)) ||
      !identical(colnames(scores), names(coefficients)) ||
      any(!is.finite(scores))
  ) {
    mostr_abort("Observation-level orm scores are incomplete or misaligned.")
  }
  weights <- validate_orm_case_weights(fit, n)
  weighted <- any(weights != 1)
  represented <- weights > 0
  n_represented <- sum(represented)
  if (n_represented == 0L) {
    mostr_abort(
      "orm robust covariance requires at least one positive-weight fitted row."
    )
  }

  if (!is.null(cluster)) {
    cluster <- align_cluster_orm(fit, cluster, n)
    if (anyNA(cluster)) {
      mostr_abort(
        "'cluster' contains missing values after alignment with the fitted data."
      )
    }
    represented_cluster <- cluster[represented]
    cluster_group <- as.factor(represented_cluster)
    sandwich_scores <- rowsum(
      scores[represented, , drop = FALSE],
      cluster_group,
      reorder = FALSE
    )
    n_clusters <- nrow(sandwich_scores)
    if (n_clusters < 2L) {
      mostr_abort(
        "Cluster-robust covariance requires at least two clusters represented ",
        "by positive-weight rows."
      )
    }
  } else {
    sandwich_scores <- scores[represented, , drop = FALSE]
    n_clusters <- NULL
  }
  # The scores are log-likelihood gradients. A penalized fit maximizes
  # loglik - 0.5 * beta' P beta, so at its estimate the scores sum to the
  # penalty gradient P beta rather than to zero, and leaving it in adds
  # (P beta)(P beta)' / G to the meat. Each sandwich unit (participant, or row
  # without a cluster) therefore gives up an equal share P beta / G of it;
  # zero-weight rows have zero scores, so the represented units still sum to
  # P beta. In simulated ACTT-2 fits with 250 participants, leaving the share in
  # inflated coefficient SEs by up to 1.6 times at penalty 10 and 2 times at
  # penalty 100; with it removed, the SEs were within 0.89 to 1.10 of the
  # Monte Carlo SD over 200 data sets (#49). The explicit gradient is
  # subtracted rather than the numerical column means, so that a fit that has
  # not converged is not silently centred. Unpenalized fits skip this step.
  penalty_gradient <- orm_penalty_gradient(fit, coefficients)
  if (!is.null(penalty_gradient)) {
    sandwich_scores <- sweep(
      sandwich_scores,
      2L,
      penalty_gradient / nrow(sandwich_scores)
    )
  }
  # By default a participant-clustered variance is multiplied by G / (G - 1), with
  # G the number of participants, as sandwich::vcovCL() does (`cadjust = TRUE`,
  # HC0 for models other than lm); rms::robcov() applies no factor. With HC0
  # this also makes the variance equal cov(influence) / G, the convention of
  # the unconditional variance. Without a cluster no factor is applied.
  if (is.null(cadjust)) {
    cadjust <- !is.null(cluster)
  }
  if (!is.logical(cadjust) || length(cadjust) != 1L || is.na(cadjust)) {
    mostr_abort("`cadjust` must be TRUE or FALSE.")
  }

  bread_result <- orm_model_bread(fit)
  model_vcov <- if (identical(bread_result$source, "var.from.info.matrix")) {
    raw_model_vcov <- tryCatch(
      stats::vcov(fit, intercepts = "all"),
      error = function(e) NULL
    )
    if (!is.null(raw_model_vcov)) {
      delta_normalize_orm_backend_matrix(
        raw_model_vcov,
        fit,
        names(coefficients)
      )
    } else {
      bread_result$bread
    }
  } else {
    bread_result$bread
  }

  influence_beta_obs <- if (isTRUE(compute_influence)) {
    out <- scores %*% bread_result$bread
    dimnames(out) <- list(rownames(scores), names(coefficients))
    out
  } else {
    NULL
  }

  assembled <- markov_assemble_sandwich(
    sandwich_scores = sandwich_scores,
    bread = bread_result$bread,
    n = n_represented,
    p = p,
    n_clusters = n_clusters,
    type = type,
    cadjust = cadjust
  )
  dimnames(assembled$meat) <- list(names(coefficients), names(coefficients))
  dimnames(assembled$covariance) <- list(
    names(coefficients),
    names(coefficients)
  )

  list(
    fit = fit,
    coefficients = coefficients,
    covariance = assembled$covariance,
    model_vcov = model_vcov,
    bread = bread_result$bread,
    bread_source = bread_result$source,
    scores = scores,
    influence_beta_obs = influence_beta_obs,
    meat = assembled$meat,
    cluster = cluster,
    type = type,
    cadjust = cadjust,
    adjustment_factor = assembled$adjustment_factor,
    n_rows = n,
    n_represented = n_represented,
    n_parameters = p,
    n_clusters = n_clusters,
    weighted = weighted,
    penalty_gradient_removed = !is.null(penalty_gradient)
  )
}

robcov_orm <- function(
  fit,
  cluster = NULL,
  type = c("HC0", "HC1"),
  cadjust = NULL
) {
  comp <- robcov_orm_components(
    fit,
    cluster = cluster,
    type = type,
    cadjust = cadjust,
    compute_influence = FALSE
  )

  result <- comp$fit
  result$orig.var <- comp$bread
  result$var <- comp$covariance
  result$clusterInfo <- list(
    name = if (is.null(comp$cluster)) NULL else "cluster",
    n = comp$n_clusters %||% comp$n_represented
  )
  attr(result, "markov_robust_covariance") <- list(
    implementation = "mostr::robcov_orm",
    backend = "orm",
    cluster = comp$cluster,
    type = comp$type,
    cadjust = comp$cadjust,
    adjustment_factor = comp$adjustment_factor,
    n_rows = comp$n_rows,
    n_represented_rows = comp$n_represented,
    n_parameters = comp$n_parameters,
    n_clusters = comp$n_clusters,
    bread_convention = comp$bread_source,
    weighted = comp$weighted,
    penalty_gradient_removed = comp$penalty_gradient_removed,
    covariance_identity = comp$covariance
  )
  result
}

compute_scores_orm <- function(model) {
  if (inherits(model, "mostm_orm")) {
    model <- model$fit
  }
  if (!inherits(model, "orm")) {
    mostr_abort("'model' must be an orm object.")
  }
  if (is.null(model$x) || is.null(model$y)) {
    mostr_abort(
      "orm score calculations require the model to be fitted with ",
      "`x = TRUE, y = TRUE`."
    )
  }

  has_yde <- orm_has_yde(model)
  if (has_yde && is.null(model$z)) {
    mostr_abort(
      "orm score calculations with Y-dependent effects require the model to ",
      "be fitted with `x = TRUE, y = TRUE` so that `model$z` is stored."
    )
  }

  beta <- stats::coef(model)
  if (is.null(model$non.slopes) || length(model$non.slopes) != 1L) {
    mostr_abort("Cannot determine the number of orm threshold coefficients.")
  }
  M <- as.integer(model$non.slopes)
  if (length(beta) < M) {
    mostr_abort(
      "Coefficient vector is shorter than the number of orm thresholds."
    )
  }

  X_mat <- as.matrix(model$x)
  n <- nrow(X_mat)
  alpha <- unname(beta[seq_len(M)])

  if (has_yde) {
    Z_mat <- as.matrix(model$z)
    if (!identical(nrow(Z_mat), n)) {
      mostr_abort(
        "Stored orm `x` and `z` components have inconsistent row counts."
      )
    }
    H <- orm_ytrans_cut_matrix(model)
    m_yde <- ncol(H)
    q <- as.integer(model$qyde)
    qm <- q * m_yde
    p_x <- length(beta) - M - qm
    if (p_x < 0L) {
      mostr_abort(
        "Coefficient vector length (",
        length(beta),
        ") is incompatible with ",
        M,
        " thresholds and ",
        qm,
        " Y-dependent effect coefficients."
      )
    }
    beta_x <- if (p_x > 0L) unname(beta[M + seq_len(p_x)]) else numeric(0)
    tau <- unname(beta[M + p_x + seq_len(qm)])
    # rms::orm.fit stores tau column-major over columns of H: outer(zname, ytransname).
    Tau <- matrix(tau, nrow = q, ncol = m_yde)
    Z_Tau <- Z_mat %*% Tau
  } else {
    p_x <- length(beta) - M
    beta_x <- if (p_x > 0L) unname(beta[M + seq_len(p_x)]) else numeric(0)
  }

  if (p_x > 0L) {
    x_names <- names(beta)[M + seq_len(p_x)]
    if (
      !is.null(colnames(X_mat)) &&
        !is.null(x_names) &&
        !identical(colnames(X_mat), x_names) &&
        all(x_names %in% colnames(X_mat))
    ) {
      X_mat <- X_mat[, x_names, drop = FALSE]
    }
    xb <- drop(X_mat %*% beta_x)
  } else {
    xb <- numeric(n)
  }

  y_levels <- as_state_labels(model$yunique)
  y_idx <- match(as_state_labels(model$y), y_levels)
  if (anyNA(y_idx)) {
    mostr_abort("Could not match orm response values to fitted outcome levels.")
  }

  d_eta <- matrix(0, nrow = n, ncol = M)
  row_sum <- numeric(n)

  # Derivatives of each row's log-likelihood with respect to eta, where
  # F = plogis and F(eta_k) = P(Y > state k). Only the one or two thresholds
  # bounding each row's observed state are evaluated, avoiding an n x M linear
  # predictor matrix and any n_mid x P gap allocation.
  # The textbook form F(eta)(1 - F(eta)) / P(Y = observed state) is not used:
  # when the observed state's probability is below .Machine$double.eps,
  # `1 - plogis(eta)` or `plogis(eta_{k-1}) - plogis(eta_k)` cancels to 0, and
  # the old floor on the probability turned the score of exactly these outlying
  # rows into 0 (issue #48). The forms below cancel the common factor
  # algebraically, use upper tails (`lower.tail = FALSE`) instead of
  # `1 - plogis()`, and take ratios of tail probabilities on the log scale so
  # that they stay exact even when both tails underflow.
  lowest <- which(y_idx == 1L)
  if (length(lowest) > 0L) {
    eta_low <- alpha[1L] + xb[lowest]
    if (has_yde) {
      eta_low <- eta_low + as.vector(Z_Tau[lowest, , drop = FALSE] %*% H[1L, ])
    }
    # Derivative of log P(Y = 1) = log(1 - F(eta_1)) with respect to eta_1 is
    # -F'(eta_1) / (1 - F(eta_1)) = -F(eta_1).
    d_lowest <- -stats::plogis(eta_low)
    d_eta[lowest, 1L] <- d_lowest
    row_sum[lowest] <- d_lowest
  }

  highest <- which(y_idx == M + 1L)
  if (length(highest) > 0L) {
    eta_high <- alpha[M] + xb[highest]
    if (has_yde) {
      eta_high <- eta_high + as.vector(Z_Tau[highest, , drop = FALSE] %*% H[M, ])
    }
    # Derivative of log P(Y = M + 1) = log F(eta_M) with respect to eta_M is
    # F'(eta_M) / F(eta_M) = 1 - F(eta_M) = F(-eta_M).
    d_highest <- stats::plogis(eta_high, lower.tail = FALSE)
    d_eta[highest, M] <- d_highest
    row_sum[highest] <- d_highest
  }

  middle <- which(y_idx > 1L & y_idx <= M)
  if (length(middle) > 0L) {
    k <- y_idx[middle]
    # Linear predictors at the upper and lower cut-points for each middle row.
    a <- alpha[k - 1L] + xb[middle]
    b <- alpha[k] + xb[middle]
    # eta_{k-1} - eta_k from the threshold and YDE differences rather than
    # a - b, which cancels xb identically and avoids losing precision when
    # |eta| is large.
    gap <- alpha[k - 1L] - alpha[k]
    if (has_yde) {
      H_upper <- H[k - 1L, , drop = FALSE]
      H_lower <- H[k, , drop = FALSE]
      Z_Tau_mid <- Z_Tau[middle, , drop = FALSE]
      a <- a + rowSums(Z_Tau_mid * H_upper)
      b <- b + rowSums(Z_Tau_mid * H_lower)
      gap <- gap + rowSums(Z_Tau_mid * (H_upper - H_lower))
    }
    # Crossed cut-points give the observed state a probability of zero or
    # less; its log-likelihood and score are then undefined.
    crossed <- !is.na(gap) & gap <= 0
    if (any(crossed)) {
      mostr_abort(
        "Cannot compute orm scores: the fitted cut-points cross for ",
        sum(crossed),
        " row(s), so their observed states have a fitted probability of ",
        "zero or less."
      )
    }
    # 1 - exp(b - a) = 1 - exp(-gap)
    one_minus_ratio <- -expm1(-gap)
    # With P(Y = k) = F(a) - F(b) = F(a) F(-b) (1 - exp(b - a)), the scores are
    # F(-a) / (F(-b) (1 - exp(b - a))) and -F(b) / (F(a) (1 - exp(b - a))).
    d_upper <- exp(
      stats::plogis(a, lower.tail = FALSE, log.p = TRUE) -
        stats::plogis(b, lower.tail = FALSE, log.p = TRUE)
    ) /
      one_minus_ratio
    d_lower <- -exp(
      stats::plogis(b, log.p = TRUE) - stats::plogis(a, log.p = TRUE)
    ) /
      one_minus_ratio
    n_dbl <- as.double(n)
    d_eta[middle + (k - 2L) * n_dbl] <- d_upper
    d_eta[middle + (k - 1L) * n_dbl] <- d_lower
    row_sum[middle] <- d_upper + d_lower
  }

  intercept_scores <- d_eta
  slope_scores <- X_mat * row_sum
  if (has_yde) {
    S_yde <- matrix(0, nrow = n, ncol = m_yde)
    if (length(lowest) > 0L) {
      S_yde[lowest, ] <- outer(d_lowest, H[1L, ])
    }
    if (length(highest) > 0L) {
      S_yde[highest, ] <- outer(d_highest, H[M, ])
    }
    if (length(middle) > 0L) {
      S_yde[middle, ] <- d_upper * H_upper + d_lower * H_lower
    }
    tau_scores <- matrix(0, nrow = n, ncol = qm)
    # Column-major layout matching `outer(zname, ytransname)` in rms::orm.fit().
    for (c_idx in seq_len(m_yde)) {
      cols <- (c_idx - 1L) * q + seq_len(q)
      tau_scores[, cols] <- Z_mat * S_yde[, c_idx]
    }
    scores <- cbind(intercept_scores, slope_scores, tau_scores)
  } else {
    scores <- cbind(intercept_scores, slope_scores)
  }
  weights <- validate_orm_case_weights(model, n)
  if (any(weights != 1)) {
    scores <- scores * weights
  }
  colnames(scores) <- names(beta)
  scores
}

align_cluster_orm <- function(model, cluster, n_scores) {
  if (inherits(cluster, "formula")) {
    mostr_abort("`cluster` for an orm fit must be a row-level vector.")
  }

  if (length(cluster) == n_scores) {
    return(cluster)
  }

  omitted <- na_action_omitted_rows(model$na.action)
  if (
    length(omitted) > 0L &&
      length(cluster) > n_scores &&
      max(omitted) <= length(cluster)
  ) {
    keep <- seq_along(cluster)[-omitted]
    if (length(keep) == n_scores) {
      return(cluster[keep])
    }
  }

  mostr_abort(
    "Length of `cluster` (",
    length(cluster),
    ") does not match the number of orm score rows (",
    n_scores,
    "). Supply the row-level participant ID vector used to fit the model."
  )
}
