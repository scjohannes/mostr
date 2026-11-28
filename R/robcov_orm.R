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
  sandwich_scores,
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
  meat <- crossprod(sandwich_scores) * adjustment_factor
  transformed_scores <- sandwich_scores %*% bread
  covariance <- crossprod(transformed_scores) * adjustment_factor
  covariance <- (covariance + t(covariance)) / 2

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
  tolerance <- max(1, max(abs(eigenvalues))) * length(variances) * 1e-10
  min(eigenvalues) > tolerance
}

orm_case_weights <- function(model, n) {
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

# Since rms 8.2-0, the "LM" algorithm relaxes its damping slowly (by 1.5 instead
# of 10 after each accepted step), so it often needs more than orm()'s default
# 30 iterations: suggest it only together with a larger `maxit`. Measured Nov
# 2026 on simulated ACTT-2 data: with `maxit = 100` LM converged in every case
# under rms 8.1-1 and 8.2-1, at most 98 iterations. Small data sets where a
# state never follows some previous state have no finite estimates, which is
# why merging rare states is suggested too.
stop_failed_orm_fit <- function() {
  mostr_abort(
    "`rms::orm()` could not fit the model: its fitting algorithm stopped ",
    "without finding the coefficient estimates. You can try another ",
    "algorithm with more iterations, `opt_method = \"LM\", maxit = 100`, ",
    "scale the covariates with `scale = TRUE`, or simplify the model, for ",
    "example by removing covariates that are nearly collinear or by merging ",
    "states that are rarely observed."
  )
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
# `penalty.matrix`, already multiplied by the penalty, over the non-intercept
# coefficients only; these come last in `coef(fit)`, so the intercept entries
# of the gradient are zero.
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
  penalized_index <- p - nrow(penalty_matrix) + seq_len(nrow(penalty_matrix))
  gradient <- stats::setNames(numeric(p), names(coefficients))
  gradient[penalized_index] <- as.vector(
    penalty_matrix %*% coefficients[penalized_index]
  )
  gradient
}

orm_fast_invert_info <- function(fit) {
  info <- fit$info.matrix
  if (
    !is.list(info) ||
      !all(c("a", "b", "ab") %in% names(info)) ||
      any(info$xname %in% c("log(sigma)", "sigma2"))
  ) {
    return(NULL)
  }
  a <- info$a
  ab <- info$ab
  b <- info$b
  if (!is.matrix(ab) || !is.matrix(b)) {
    return(NULL)
  }
  k <- nrow(ab)
  p <- ncol(ab)
  if (k == 1L) {
    a_diag <- if (is.list(a)) as.double(a$a[1L]) else as.double(a[1L, 1L])
    a_sub <- double()
  } else if (is.matrix(a) && nrow(a) == k && ncol(a) >= 2L) {
    a_diag <- as.double(a[, 1L])
    a_sub <- as.double(a[-k, 2L])
  } else {
    return(NULL)
  }
  sc <- info$scale
  has_scale <- is.list(sc) && length(sc$mean) == p && length(sc$sd) == p
  xbar <- if (has_scale) as.double(sc$mean) else double()
  xsd <- if (has_scale) as.double(sc$sd) else double()

  res <- cpp_mostr_invert_info(
    a_diag = a_diag,
    a_sub = a_sub,
    ab = ab,
    b = b,
    has_scale = has_scale,
    xbar = xbar,
    xsd = xsd
  )
  if (!isTRUE(res$ok)) {
    return(NULL)
  }
  inv <- res$inv
  nm <- c(info$iname, info$xname)
  if (length(nm) == ncol(inv)) {
    dimnames(inv) <- list(nm, nm)
  }
  inv
}

orm_model_bread <- function(fit) {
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
    source <- "var.from.info.matrix"
  } else {
    bread <- fit$orig.var
    if (!is.null(bread)) {
      source <- "orig.var"
    } else {
      bread <- orm_fast_invert_info(fit)
      if (is.null(bread)) {
        bread <- tryCatch(
          stats::vcov(fit, intercepts = "all"),
          error = function(e) NULL
        )
      }
    }
  }
  if (is.null(bread)) {
    mostr_abort(
      "Could not obtain the full model-based covariance for the orm fit. ",
      "Refit with `x = TRUE, y = TRUE`."
    )
  }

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
  symmetry_error <- max(abs(bread - t(bread))) / max(1, max(abs(bread)))
  if (!is.finite(symmetry_error) || symmetry_error > 1e-8) {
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
  attr(model, "markov_robust_covariance", exact = TRUE)
}

orm_stored_covariance_valid <- function(model, cluster = NULL) {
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

robcov_orm <- function(
  fit,
  cluster = NULL,
  type = c("HC0", "HC1"),
  cadjust = NULL
) {
  coefficients <- validate_robcov_orm_fit(fit)
  type <- match.arg(type)
  n <- nrow(fit$x)
  p <- length(coefficients)
  if (!identical(length(fit$y), n)) {
    mostr_abort(
      "Stored orm `x` and `y` components have inconsistent row counts."
    )
  }

  weights <- orm_case_weights(fit, n)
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
    if (is.factor(represented_cluster)) {
      represented_cluster <- droplevels(represented_cluster)
      n_clusters <- nlevels(represented_cluster)
      rep_int <- as.integer(represented_cluster)
    } else {
      u_clusters <- unique(represented_cluster)
      n_clusters <- length(u_clusters)
      rep_int <- match(represented_cluster, u_clusters)
    }
    if (n_clusters < 2L) {
      mostr_abort(
        "Cluster-robust covariance requires at least two clusters represented ",
        "by positive-weight rows."
      )
    }
    cluster_int <- integer(n)
    cluster_int[represented] <- rep_int
    sandwich_scores <- compute_scores_orm_native(
      fit,
      weights = if (weighted) weights else double(),
      cluster_int = cluster_int,
      n_clusters = n_clusters
    )
  } else {
    n_clusters <- NULL
    if (all(represented)) {
      sandwich_scores <- compute_scores_orm_native(
        fit,
        weights = if (weighted) weights else double(),
        cluster_int = integer(),
        n_clusters = 0L
      )
    } else {
      row_int <- integer(n)
      row_int[represented] <- seq_len(n_represented)
      sandwich_scores <- compute_scores_orm_native(
        fit,
        weights = if (weighted) weights else double(),
        cluster_int = row_int,
        n_clusters = n_represented
      )
    }
  }
  if (
    !is.matrix(sandwich_scores) ||
      ncol(sandwich_scores) != p ||
      !identical(colnames(sandwich_scores), names(coefficients)) ||
      any(!is.finite(sandwich_scores))
  ) {
    mostr_abort("Observation-level orm scores are incomplete or misaligned.")
  }
  # The scores are log-likelihood gradients. A penalized fit maximizes
  # loglik - 0.5 * beta' P beta, so at its estimate the scores sum to the
  # penalty gradient P beta rather than to zero, and leaving it in adds
  # (P beta)(P beta)' / G to the meat. Each sandwich unit (patient, or row
  # without a cluster) therefore gives up an equal share P beta / G of it;
  # zero-weight rows have zero scores, so the represented units still sum to
  # P beta. In simulated ACTT-2 fits with 250 patients, leaving the share in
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
  # By default a patient-clustered variance is multiplied by G / (G - 1), with
  # G the number of patients, as sandwich::vcovCL() does (`cadjust = TRUE`,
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

  result <- fit
  result$orig.var <- bread_result$bread
  result$var <- assembled$covariance
  result$clusterInfo <- list(
    name = if (is.null(cluster)) NULL else "cluster",
    n = n_clusters %||% n_represented
  )
  attr(result, "markov_robust_covariance") <- list(
    implementation = "mostr::robcov_orm",
    backend = "orm",
    cluster = cluster,
    type = type,
    cadjust = cadjust,
    adjustment_factor = assembled$adjustment_factor,
    n_rows = n,
    n_represented_rows = n_represented,
    n_parameters = p,
    n_clusters = n_clusters,
    bread_convention = bread_result$source,
    weighted = weighted,
    penalty_gradient_removed = !is.null(penalty_gradient),
    covariance_identity = assembled$covariance
  )
  result
}

# Fast C++ score and cluster-summed score calculation for proportional-odds orm
# models. Never materializes n x M `eta` or `d_eta` matrices while keeping exact
# tail-probability formulas for extreme outliers (issue #48).
compute_scores_orm_native <- function(
  model,
  weights = NULL,
  cluster_int = integer(),
  n_clusters = 0L
) {
  if (!inherits(model, c("mostr_fit", "orm"))) {
    mostr_abort("'model' must be a mostr_fit or orm object.")
  }
  if (is.null(model$x) || is.null(model$y)) {
    mostr_abort(
      "orm score calculations require the model to be fitted with ",
      "`x = TRUE, y = TRUE`."
    )
  }

  beta <- stats::coef(model)
  M <- model$non.slopes
  if (is.null(M) || length(M) != 1L || M < 1L || length(beta) < M) {
    mostr_abort("Cannot determine the number of orm threshold coefficients.")
  }
  M <- as.integer(M)
  coef_names <- names(beta)
  alpha <- as.double(beta[seq_len(M)])
  slope_names <- coef_names[-seq_len(M)]
  slopes <- as.double(beta[-seq_len(M)])

  X <- model$x
  if (!is.matrix(X) || storage.mode(X) != "double") {
    X <- as.matrix(X)
    storage.mode(X) <- "double"
  }
  if (
    length(slope_names) > 0L &&
      !identical(colnames(X), slope_names) &&
      all(slope_names %in% colnames(X))
  ) {
    X <- X[, slope_names, drop = FALSE]
  }
  n <- nrow(X)

  y_raw <- model$y
  y_unique <- model$yunique
  # Fast integer/factor matching without character coercion when types align.
  if (
    is.factor(y_raw) &&
      identical(as.character(levels(y_raw)), as.character(y_unique))
  ) {
    y_idx <- as.integer(y_raw)
  } else if (is.numeric(y_raw) && is.numeric(y_unique)) {
    y_idx <- match(y_raw, y_unique)
  } else {
    y_idx <- match(as_state_labels(y_raw), as_state_labels(y_unique))
  }
  if (length(y_idx) != n || anyNA(y_idx)) {
    mostr_abort("Could not match orm response values to fitted outcome levels.")
  }

  if (is.null(weights)) {
    w <- orm_case_weights(model, n)
    weights <- if (all(w == 1)) double() else as.double(w)
  }

  res <- cpp_mostr_scores(
    X = X,
    y_idx = as.integer(y_idx),
    alpha = alpha,
    beta = slopes,
    weights = as.double(weights),
    cluster_idx = as.integer(cluster_int),
    n_clusters = as.integer(n_clusters)
  )
  if (res$crossed_count > 0L) {
    mostr_abort(
      "Cannot compute orm scores: the fitted cut-points cross for ",
      res$crossed_count,
      " row(s), so their observed states have a fitted probability of ",
      "zero or less."
    )
  }
  scores <- res$scores
  colnames(scores) <- coef_names
  scores
}

compute_scores_orm <- function(model) {
  compute_scores_orm_native(
    model,
    weights = NULL,
    cluster_int = integer(),
    n_clusters = 0L
  )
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
    "). Supply the row-level patient ID vector used to fit the model."
  )
}
