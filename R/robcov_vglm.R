#' Robust (Sandwich) Covariance Matrix Estimation for vglm Objects
#'
#' Computes the Huber-White sandwich covariance matrix estimator for vglm
#' objects, optionally with cluster-robust standard errors. This provides
#' functionality for vglm models using the same HC1 and finite-cluster scalar
#' corrections as the package-owned ORM sandwich.
#'
#' @param model A fitted vglm object from the VGAM package.
#' @param cluster Optional vector of cluster identifiers. If provided, computes
#'   cluster-robust standard errors. Must have the same length as the fitted
#'   observations, or the same length as the original pre-NA data when the fitted
#'   model records omitted rows in `model@na.action`.
#' @param bread Character string selecting the sandwich bread. `"observed"`
#'   (the default) numerically differentiates the summed analytic scores.
#'   `"vglm"` uses the inverse final VGAM IRLS working information returned by
#'   `stats::vcov(fit)`.
#' @param type Character string selecting an HC correction. `"HC0"` applies no
#'   observation degrees-of-freedom correction. `"HC1"` multiplies the meat by
#'   \eqn{(m - 1) / (m - p)}, where \eqn{m} is the number of fitting rows and
#'   \eqn{p} is the number of coefficients.
#' @param cadjust Logical. Apply the cluster correction \eqn{n / (n - 1)},
#'   where \eqn{n} is the number of clusters? The
#'   default is `TRUE` when `cluster` is supplied and `FALSE` otherwise. When
#'   explicitly `TRUE` without `cluster`, each fitted row is treated as its own
#'   cluster for this scalar correction.
#' @param compute_influence Logical. Whether to compute and store the
#'   observation-level influence matrix `influence_beta_obs` (`scores %*% bread`).
#'   Defaults to `TRUE`; internal `mostm()` fits pass `FALSE` to avoid eager
#'   allocation.
#'
#' @return A list with class "robcov_vglm" containing all original model
#'   information plus robust covariance estimates:
#'
#'   **Model information (copied from original vglm fit):**
#'   \item{coefficients}{Model coefficients}
#'   \item{fitted.values}{Fitted values from the model}
#'   \item{residuals}{Model residuals}
#'   \item{family}{The VGAM family object}
#'   \item{predictors}{Linear predictors (eta)}
#'   \item{prior.weights}{Prior weights}
#'   \item{df.residual}{Residual degrees of freedom}
#'   \item{df.total}{Total degrees of freedom}
#'   \item{rank}{Model rank}
#'   \item{criterion}{Convergence criterion values}
#'   \item{constraints}{Constraint matrices}
#'   \item{control}{Control parameters}
#'   \item{extra}{Extra information from family}
#'   \item{misc}{Miscellaneous model info}
#'   \item{model}{Model frame (if available)}
#'   \item{x}{Design matrix (if available)}
#'   \item{y}{Response (if available)}
#'   \item{terms}{Model terms}
#'   \item{assign}{Assignment vector}
#'   \item{xlevels}{Factor levels}
#'   \item{na.action}{NA handling}
#'   \item{call}{Original model call}
#'   \item{original_call}{Call to robcov_vglm}
#'
#'   **Robust covariance estimates:**
#'   \item{var}{The robust variance-covariance matrix}
#'   \item{se}{Robust standard errors (sqrt of diagonal)}
#'   \item{z}{Z-statistics (coefficients / robust SE)}
#'   \item{pvalues}{Two-sided p-values based on z-statistics}
#'   \item{original_vcov}{The original model-based variance-covariance matrix}
#'   \item{original_se}{Original model-based standard errors}
#'
#'   **Sandwich components:**
#'   \item{scores}{Matrix of observation-level score contributions
#'     (\eqn{m \times p})}
#'   \item{influence_beta_obs}{Matrix of observation-level influence
#'     contributions for the coefficient vector \eqn{\beta}
#'     (\eqn{m \times p}), computed as the scores times the
#'     selected bread}
#'   \item{bread}{The selected covariance-scale bread}
#'   \item{bread_type}{The requested bread type}
#'   \item{meat}{The crossproduct of raw observation scores, or cluster-summed
#'     scores when `cluster` is supplied}
#'
#'   **Clustering information:**
#'   \item{cluster}{The cluster variable (if provided)}
#'   \item{n}{Number of observations}
#'   \item{n_clusters}{Number of clusters (if clustered)}
#'   \item{type}{The HC correction type}
#'   \item{cadjust}{Whether the cluster correction was applied}
#'   \item{adjustment_factor}{The combined HC and cluster scalar correction}
#'
#' @details
#' Let \eqn{\beta} be the vector of all \eqn{p} model coefficients and
#' \eqn{\hat\beta} its fitted value. Before optional scalar corrections,
#' the estimated coefficient covariance has the form:
#' \deqn{V_\beta = B^\top M B}
#' where \eqn{B} is the selected inverse total information (the sandwich
#' "bread") and \eqn{M} is the score crossproduct (the "meat").
#' Both are \eqn{p \times p} matrices, and \eqn{\top} denotes transpose.
#' The selected bread is symmetric, so this also equals \eqn{B M B}.
#' By default, \eqn{B} is the inverse observed information obtained from
#' the numerical Jacobian of the summed analytic scores. This keeps the meat and
#' bread tied to the same estimating equations and provides misspecification-
#' robust inference. Set `bread = "vglm"` to use VGAM's final fitted
#' working/Fisher information instead.
#'
#' Numerical differentiation operates on VGAM's effective VLM coefficients, so
#' proportional-odds, fully nonparallel, and custom partial-proportional-odds
#' constraint matrices use the same implementation. Perturbation steps are
#' reduced adaptively when a candidate produces invalid fitted values.
#'
#' For unclustered data, the meat matrix is:
#' \deqn{M = \sum_{r=1}^{m} \psi_r \psi_r^\top}
#' where \eqn{m} is the number of fitting rows and
#' \eqn{\psi_r = \partial\ell_r / \partial\beta} is the length-\eqn{p}
#' column score vector for row \eqn{r}, evaluated at \eqn{\hat\beta}.
#' Here \eqn{\ell_r} is that row's log likelihood.
#'
#' For clustered data, scores are summed within clusters before computing the
#' meat matrix:
#' \deqn{s_i = \sum_{r \in \mathcal{I}_i} \psi_r, \qquad
#'       M = \sum_{i=1}^{n} s_i s_i^\top}
#' where \eqn{i = 1,\ldots,n} indexes participants (or other independent clusters)
#' and \eqn{\mathcal{I}_i} contains the fitting-row indices for cluster \eqn{i}.
#'
#' The `type` and `cadjust` corrections are separate, matching the controls used
#' by `sandwich::meatCL()`. For clustered data, `cadjust = TRUE` multiplies the
#' meat by \eqn{n / (n - 1)}. `type = "HC1"` independently multiplies it by
#' \eqn{(m - 1) / (m - p)}. Set `cadjust = FALSE` and `type = "HC0"` for an unadjusted
#' sandwich.
#'
#' **Z-statistics and p-values**: The returned object includes z-statistics
#' computed as coefficients divided by robust standard errors, and two-sided
#' p-values from the standard normal distribution. This approximation is
#' asymptotic in the number of independent observations or clusters. With few
#' clusters, p-values may be anti-conservative.
#'
#' **Weights and aggregated responses**: Scores are computed at the fitted-row
#' level. With prior or frequency weights, or with aggregated ordinal count
#' responses, this treats each fitted row as the independent score contribution.
#' That can differ from a sandwich estimator computed after expanding data to
#' one row per independent individual.
#'
#' **Backend comparisons**: For equivalent models, results should be compared
#' after accounting for parameterization, cutpoint direction, response coding,
#' weights, bread choice, and missing-data handling.
#'
#' @examples
#' # 100 simulated participants followed for 10 days, one row per participant and day
#' trajectories <- sim_markov("actt2", n = 100, times = 1:10, seed = 1)
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#'
#' # A proportional-odds transition model fitted directly with VGAM
#' fit <- VGAM::vglm(
#'   ordered(y) ~ yprev + time + tx,
#'   family = VGAM::cumulative(parallel = TRUE, reverse = TRUE),
#'   data = model_data
#' )
#'
#' # Standard errors that allow for the correlation between the days of one
#' # participant, with the n / (n - 1) correction for 100 participants
#' robust <- robcov_vglm(fit, cluster = model_data$id)
#'
#' # Model-based and robust standard errors of the slopes
#' slopes <- c("time", "tx")
#' cbind(
#'   model = sqrt(diag(stats::vcov(fit)))[slopes],
#'   robust = robust$se[slopes]
#' )
#'
#' @noRd
robcov_vglm <- function(
  model,
  cluster = NULL,
  bread = c("observed", "vglm"),
  type = c("HC0", "HC1"),
  cadjust = NULL,
  compute_influence = TRUE
) {
  if (!inherits(model, "vglm")) {
    mostr_abort("`model` must be a vglm object.")
  }
  fit <- model

  bread_type <- match.arg(bread)
  type <- match.arg(type)
  # The default G / (G - 1) cluster correction follows sandwich::vcovCL(); see
  # the comment at the same default in robcov_orm().
  if (is.null(cadjust)) {
    cadjust <- !is.null(cluster)
  } else if (!is.logical(cadjust) || length(cadjust) != 1L || is.na(cadjust)) {
    mostr_abort("`cadjust` must be TRUE or FALSE.")
  }
  if (
    !is.logical(compute_influence) ||
      length(compute_influence) != 1L ||
      is.na(compute_influence)
  ) {
    mostr_abort("`compute_influence` must be TRUE or FALSE.")
  }

  n <- stats::nobs(fit, type = "lm")
  p <- length(stats::coef(fit))
  coefficients <- stats::coef(fit)

  if (
    is.null(names(coefficients)) ||
      anyNA(names(coefficients)) ||
      any(names(coefficients) == "") ||
      anyDuplicated(names(coefficients))
  ) {
    mostr_abort("vglm coefficients must have unique, non-missing names.")
  }
  if (any(!is.finite(coefficients))) {
    mostr_abort("vglm coefficients must all be finite.")
  }

  # Use VGAM's covariance-scale bread. For cumulative proportional-odds
  # models, VGAM's vcov() is based on final IRLS working/Fisher information,
  # which can differ slightly from observed-Hessian bread used by sandwich
  # methods for ordinal::clm() and MASS::polr().
  model_vcov <- stats::vcov(fit)
  validate_vglm_matrix(
    model_vcov,
    names(coefficients),
    "stats::vcov(fit)",
    positive_definite = TRUE
  )
  original_se <- sqrt(diag(model_vcov))
  names(original_se) <- names(coefficients)
  # The check above passed on the correlation scale, so the Cholesky factor
  # exists whatever the covariate units. solve() would refuse a covariate in
  # large units, because it tests the condition number of the raw matrix: with
  # one covariate multiplied by 1e6 (variance 4e-15 against about 2.5 for the
  # intercepts) its reciprocal condition number was 2e-18 although the
  # correlation matrix was well conditioned (measured Nov 2026).
  model_information <- chol2inv(chol(model_vcov))
  dimnames(model_information) <- dimnames(model_vcov)

  X_vlm <- stats::model.matrix(fit, type = "vlm")
  scores <- if ("X_vlm" %in% names(formals(compute_scores_vglm))) {
    compute_scores_vglm(fit, X_vlm = X_vlm)
  } else {
    compute_scores_vglm(fit)
  }

  if (nrow(scores) != n) {
    mostr_abort("Number of score rows does not match number of observations")
  }
  if (ncol(scores) != p) {
    mostr_abort("Number of score columns does not match number of parameters")
  }
  if (!identical(colnames(scores), names(coefficients))) {
    mostr_abort(
      "Score columns must exactly match vglm coefficient names and order."
    )
  }
  if (any(!is.finite(scores))) {
    mostr_abort("Observation-level vglm scores must all be finite.")
  }

  convergence <- validate_vglm_convergence(fit, scores, model_information)

  bread_result <- if (bread_type == "observed") {
    if ("X_vlm" %in% names(formals(compute_observed_bread_vglm))) {
      compute_observed_bread_vglm(fit, X_vlm = X_vlm)
    } else {
      compute_observed_bread_vglm(fit)
    }
  } else {
    list(
      bread = model_vcov,
      information = model_information,
      jacobian_asymmetry = NA_real_,
      min_information_eigenvalue = min(
        eigen(
          model_information,
          symmetric = TRUE,
          only.values = TRUE
        )$values
      )
    )
  }
  bread <- bread_result$bread
  validate_vglm_matrix(
    bread,
    names(coefficients),
    paste0("selected `", bread_type, "` bread"),
    positive_definite = TRUE
  )
  influence_beta_obs <- if (isTRUE(compute_influence)) {
    out <- scores %*% bread
    dimnames(out) <- list(
      rownames(scores),
      names(coefficients)
    )
    out
  } else {
    NULL
  }

  if (!is.null(cluster)) {
    cluster <- align_cluster_vglm(fit, cluster, n)

    if (anyNA(cluster)) {
      mostr_abort(
        "'cluster' contains missing values after alignment with the fitted ",
        "data."
      )
    }

    # Convert to factor and aggregate scores by cluster
    cluster_group <- as.factor(cluster)

    # Sum scores within clusters using efficient rowsum
    scores_clustered <- rowsum(scores, cluster_group, reorder = FALSE)

    # Count actual clusters present in data (not just factor levels)
    n_clusters <- nrow(scores_clustered)

    if (n_clusters < 2L) {
      mostr_abort("Cluster-robust covariance requires at least two clusters.")
    }
    if (n_clusters < 30L) {
      warning(
        "Cluster-robust p-values use normal z-tests; with fewer than 30 ",
        "clusters they may be anti-conservative.",
        call. = FALSE
      )
    }

    sandwich_scores <- scores_clustered
  } else {
    n_clusters <- NULL
    sandwich_scores <- scores
  }

  assembled <- markov_assemble_sandwich(
    sandwich_scores = sandwich_scores,
    bread = bread,
    n = n,
    p = p,
    n_clusters = n_clusters,
    type = type,
    cadjust = cadjust
  )
  adjustment_factor <- assembled$adjustment_factor
  meat <- assembled$meat
  dimnames(meat) <- list(names(coefficients), names(coefficients))
  validate_vglm_matrix(
    meat,
    names(coefficients),
    "sandwich meat",
    positive_semidefinite = TRUE
  )

  # The crossproduct form is algebraically equivalent for symmetric bread and
  # remains numerically positive semidefinite for ill-conditioned fits.
  robust_var <- assembled$covariance
  dimnames(robust_var) <- dimnames(model_vcov)
  validate_vglm_matrix(
    robust_var,
    names(coefficients),
    "robust covariance",
    positive_semidefinite = TRUE
  )

  robust_se <- sqrt(pmax(diag(robust_var), 0))
  names(robust_se) <- names(coefficients)

  z_stats <- coefficients / robust_se
  pvalues <- 2 * stats::pnorm(-abs(z_stats))
  names(z_stats) <- names(coefficients)
  names(pvalues) <- names(coefficients)

  # Optional slots may be absent.
  safe_slot <- function(obj, name) {
    tryCatch(methods::slot(obj, name), error = function(e) NULL)
  }

  result <- list(
    # Model coefficients and inference
    coefficients = coefficients,
    var = robust_var,
    se = robust_se,
    z = z_stats,
    pvalues = pvalues,

    # Original (model-based) variance
    original_vcov = model_vcov,
    original_se = original_se,

    # Sandwich components
    scores = scores,
    influence_beta_obs = influence_beta_obs,
    bread = bread,
    bread_type = bread_type,
    bread_diagnostics = list(
      jacobian_asymmetry = bread_result$jacobian_asymmetry,
      min_information_eigenvalue = bread_result$min_information_eigenvalue
    ),
    meat = meat,

    # Clustering information
    cluster = cluster,
    n = n,
    n_clusters = n_clusters,
    type = type,
    cadjust = cadjust,
    adjustment_factor = adjustment_factor,
    convergence = convergence,

    # Original vglm fit (for prediction)
    vglm_fit = fit,

    # Model information from vglm
    fitted.values = fit@fitted.values,
    residuals = fit@residuals,
    family = safe_slot(fit, "family"),
    predictors = safe_slot(fit, "predictors"),
    prior.weights = safe_slot(fit, "prior.weights"),
    df.residual = safe_slot(fit, "df.residual"),
    df.total = safe_slot(fit, "df.total"),
    rank = safe_slot(fit, "rank"),
    criterion = safe_slot(fit, "criterion"),
    constraints = safe_slot(fit, "constraints"),
    control = safe_slot(fit, "control"),
    extra = safe_slot(fit, "extra"),
    misc = safe_slot(fit, "misc"),
    model = safe_slot(fit, "model"),
    x = safe_slot(fit, "x"),
    y = safe_slot(fit, "y"),
    terms = safe_slot(fit, "terms"),
    assign = safe_slot(fit, "assign"),
    xlevels = safe_slot(fit, "xlevels"),
    na.action = safe_slot(fit, "na.action"),
    call = safe_slot(fit, "call"),
    original_call = match.call()
  )

  class(result) <- "robcov_vglm"
  attr(result, "markov_vglm") <- attr(fit, "markov_vglm", exact = TRUE)
  attr(result, "markov_split_assign") <- attr(
    fit,
    "markov_split_assign",
    exact = TRUE
  )
  return(result)
}


#' Compute Observation-Level Score Contributions for vglm
#'
#' Internal function to compute the score (gradient of log-likelihood)
#' contributions for each observation in a vglm model.
#'
#' @param fit A fitted vglm object.
#' @param X_vlm Optional precomputed VLM design matrix from
#'   `VGAM::model.matrix(fit, type = "vlm")`. If `NULL`, computed from `fit`.
#'
#' @return An \eqn{m \times p} matrix of score contributions, where \eqn{m}
#'   is the number of fitting rows and \eqn{p} is the number of coefficients.
#'
#' @details
#' Let \eqn{\beta} contain all model coefficients, with fitted value
#' \eqn{\hat\beta}. For fitting row \eqn{r}, the column score vector is:
#' \deqn{\psi_r = \frac{\partial \ell_r}{\partial\beta}
#'       = X_r^\top \frac{\partial \ell_r}{\partial \eta_r}}
#' where \eqn{\ell_r} is the row's log likelihood, \eqn{\eta_r} is its column
#' vector of \eqn{L} linear predictors, and \eqn{X_r} is the corresponding
#' \eqn{L \times p} block of the VLM model matrix. Derivatives are evaluated
#' at \eqn{\hat\beta}; \eqn{\top} denotes transpose.
#'
#' The VLM (vector linear model) structure in VGAM means that for an ordinal
#' model with \eqn{K} states, \eqn{L = K - 1} cutpoints give each observation
#' \eqn{L} rows in the design matrix. Multiplying the transposed design block
#' (\eqn{p \times L}) by the derivative vector (\eqn{L \times 1}) gives the
#' length-\eqn{p} score vector. Its transpose forms row \eqn{r} of the output.
#'
#' @keywords internal
compute_scores_vglm <- function(fit, X_vlm = NULL) {
  if (!inherits(fit, "vglm")) {
    mostr_abort("'fit' must be a vglm object")
  }

  # Get dimensions
  n <- stats::nobs(fit, type = "lm")
  M <- VGAM::npred(fit)
  p <- length(stats::coef(fit))

  # Get working weights with derivatives
  # wt_info$deriv is an n x M matrix containing d(log L)/d(eta_m) for each obs
  wt_info <- VGAM::weights(fit, type = "working", deriv.arg = TRUE)
  if (!is.list(wt_info) || is.null(wt_info$deriv)) {
    mostr_abort(
      "Could not extract d logLik / d eta from ",
      "VGAM::weights(..., deriv.arg = TRUE)."
    )
  }
  deriv_eta <- wt_info$deriv

  if (!is.matrix(deriv_eta)) {
    deriv_eta <- matrix(deriv_eta, nrow = n)
  }
  if (nrow(deriv_eta) != n || ncol(deriv_eta) != M) {
    mostr_abort(
      "Unexpected derivative dimensions: got [",
      nrow(deriv_eta),
      " x ",
      ncol(deriv_eta),
      "], expected [",
      n,
      " x ",
      M,
      "]."
    )
  }

  # Get the VLM model matrix (n*M x p)
  if (is.null(X_vlm)) {
    X_vlm <- stats::model.matrix(fit, type = "vlm")
  }

  if (nrow(X_vlm) != n * M || ncol(X_vlm) != p) {
    mostr_abort(
      "Unexpected VLM model matrix dimensions: got [",
      nrow(X_vlm),
      " x ",
      ncol(X_vlm),
      "], expected [",
      n * M,
      " x ",
      p,
      "]."
    )
  }
  if (!identical(colnames(X_vlm), names(stats::coef(fit)))) {
    mostr_abort(
      "VLM model-matrix columns must exactly match vglm coefficient names ",
      "and order."
    )
  }

  deriv_vec <- as.vector(t(deriv_eta))
  if (M == 1L) {
    scores <- X_vlm * deriv_vec
  } else if (all(is.finite(deriv_vec))) {
    # Ordinal cumulative models have at most two nonzero d ell / d eta entries
    # per observation; aggregating only the nonzero rows avoids multiplying and
    # summing the (M - 2) / M zero rows of X_vlm.
    nz <- which(deriv_vec != 0)
    if (length(nz) == 0L) {
      scores <- matrix(0, nrow = n, ncol = p)
    } else if (length(nz) < 0.6 * length(deriv_vec)) {
      scores <- matrix(0, nrow = n, ncol = p)
      nz_obs <- ((nz - 1L) %/% M) + 1L
      scores[unique(nz_obs), ] <- rowsum(
        X_vlm[nz, , drop = FALSE] * deriv_vec[nz],
        group = nz_obs,
        reorder = FALSE
      )
    } else {
      obs_index <- rep(seq_len(n), each = M)
      scores <- as.matrix(rowsum(
        X_vlm * deriv_vec,
        group = obs_index,
        reorder = FALSE
      ))
    }
  } else {
    obs_index <- rep(seq_len(n), each = M)
    scores <- as.matrix(rowsum(
      X_vlm * deriv_vec,
      group = obs_index,
      reorder = FALSE
    ))
  }

  colnames(scores) <- names(stats::coef(fit))
  lm_rownames <- tryCatch(
    rownames(stats::model.matrix(fit, type = "lm")),
    error = function(e) NULL
  )
  if (length(lm_rownames) == n) {
    rownames(scores) <- lm_rownames
  }
  return(scores)
}




validate_vglm_matrix <- function(
  x,
  coefficient_names,
  label,
  positive_definite = FALSE,
  positive_semidefinite = FALSE
) {
  p <- length(coefficient_names)
  if (!is.matrix(x) || !is.numeric(x) || !identical(dim(x), c(p, p))) {
    mostr_abort("`", label, "` must be a numeric [", p, " x ", p, "] matrix.")
  }
  if (
    !identical(rownames(x), coefficient_names) ||
      !identical(colnames(x), coefficient_names)
  ) {
    mostr_abort(
      "Rows and columns of `",
      label,
      "` must exactly match vglm coefficient names and order."
    )
  }
  if (any(!is.finite(x))) {
    mostr_abort("`", label, "` contains non-finite values.")
  }

  scale <- max(1, max(abs(x)))
  symmetry_error <- max(abs(x - t(x))) / scale
  if (
    !is.finite(symmetry_error) ||
      symmetry_error > mostr_const("matrix_symmetry_tol")
  ) {
    mostr_abort("`", label, "` is not numerically symmetric.")
  }

  # Covariances and breads, which are inverted downstream, use the rule shared
  # with orm.
  if (positive_definite && !markov_correlation_positive_definite(x)) {
    mostr_abort("`", label, "` is not numerically positive definite.")
  }
  if (positive_semidefinite) {
    eigenvalues <- eigen(
      (x + t(x)) / 2,
      symmetric = TRUE,
      only.values = TRUE
    )$values
    positive_semidefinite_tolerance <- sqrt(.Machine$double.eps) *
      max(1, max(abs(eigenvalues))) *
      p
    if (min(eigenvalues) < -positive_semidefinite_tolerance) {
      mostr_abort("`", label, "` is not numerically positive semidefinite.")
    }
  }

  invisible(x)
}


validate_vglm_convergence <- function(fit, scores, model_information) {
  iter <- tryCatch(fit@iter, error = function(e) NA_integer_)
  maxit <- tryCatch(fit@control$maxit, error = function(e) NA_integer_)
  if (
    length(iter) == 1L &&
      length(maxit) == 1L &&
      is.finite(iter) &&
      is.finite(maxit) &&
      iter >= maxit
  ) {
    mostr_abort(
      "The vglm fit reached its IRLS iteration limit without convergence. ",
      "Refit the model before computing a robust covariance."
    )
  }

  regularity <- tryCatch(fit@misc$RegCondOK, error = function(e) NULL)
  if (
    is.logical(regularity) && length(regularity) == 1L && !is.na(regularity)
  ) {
    if (!regularity) {
      mostr_abort(
        "VGAM reports that maximum-likelihood regularity conditions were ",
        "violated; robust covariance estimation is not reliable."
      )
    }
  }

  information_scale <- sqrt(pmax(diag(model_information), .Machine$double.eps))
  standardized_score <- colSums(scores) / information_scale
  score_norm <- max(abs(standardized_score))
  epsilon <- tryCatch(fit@control$epsilon, error = function(e) NULL)
  if (!is.numeric(epsilon) || length(epsilon) != 1L || !is.finite(epsilon)) {
    epsilon <- 1e-7
  }
  score_tolerance <- max(1e-3, sqrt(epsilon))
  if (!is.finite(score_norm) || score_norm > score_tolerance) {
    mostr_abort(
      "The standardized norm of the summed vglm scores is ",
      format(score_norm, digits = 4),
      ", exceeding the convergence tolerance ",
      format(score_tolerance, digits = 4),
      ". Refit the model before computing a robust covariance."
    )
  }

  list(
    iter = iter,
    maxit = maxit,
    standardized_score_norm = score_norm,
    score_tolerance = score_tolerance,
    regularity_ok = if (is.null(regularity)) NA else regularity
  )
}


vglm_score_evaluator <- function(fit) {
  n <- stats::nobs(fit, type = "lm")
  M <- VGAM::npred(fit)
  beta_hat <- stats::coef(fit)
  X_vlm <- stats::model.matrix(fit, type = "vlm")

  if (!identical(colnames(X_vlm), names(beta_hat))) {
    mostr_abort(
      "VLM model-matrix columns must exactly match vglm coefficient names ",
      "and order."
    )
  }

  fitted_linear_predictors <- matrix(
    drop(X_vlm %*% beta_hat),
    nrow = n,
    ncol = M,
    byrow = TRUE
  )
  predictor_offset <- fit@predictors - fitted_linear_predictors
  if (any(!is.finite(predictor_offset))) {
    mostr_abort("The fitted vglm predictor offset contains non-finite values.")
  }

  evaluate <- function(beta) {
    candidate <- fit
    eta <- matrix(
      drop(X_vlm %*% beta),
      nrow = n,
      ncol = M,
      byrow = TRUE
    ) +
      predictor_offset

    mu <- tryCatch(
      candidate@family@linkinv(eta = eta, extra = candidate@extra),
      error = function(e) NULL
    )
    if (is.null(mu) || any(!is.finite(mu))) {
      return(NULL)
    }

    valid_params <- candidate@family@validparams
    if (length(body(valid_params))) {
      params_ok <- tryCatch(
        isTRUE(valid_params(
          eta = eta,
          y = candidate@y,
          extra = candidate@extra
        )),
        error = function(e) FALSE
      )
      if (!params_ok) {
        return(NULL)
      }
    }

    valid_fitted <- candidate@family@validfitted
    if (length(body(valid_fitted))) {
      fitted_ok <- tryCatch(
        isTRUE(valid_fitted(mu = mu, y = candidate@y, extra = candidate@extra)),
        error = function(e) FALSE
      )
      if (!fitted_ok) {
        return(NULL)
      }
    }

    fitted_values <- mu
    fitted_template <- candidate@fitted.values
    if (is.null(dim(fitted_values))) {
      if (length(fitted_values) != length(fitted_template)) {
        return(NULL)
      }
      fitted_values <- matrix(
        fitted_values,
        nrow = nrow(fitted_template),
        ncol = ncol(fitted_template)
      )
    }
    if (!identical(dim(fitted_values), dim(fitted_template))) {
      return(NULL)
    }
    dimnames(fitted_values) <- dimnames(fitted_template)

    candidate@coefficients <- beta
    candidate@predictors <- eta
    candidate@fitted.values <- fitted_values
    derivatives <- tryCatch(
      VGAM::weights(
        candidate,
        type = "working",
        deriv.arg = TRUE
      )$deriv,
      error = function(e) NULL
    )
    if (is.null(derivatives)) {
      return(NULL)
    }
    if (!is.matrix(derivatives)) {
      derivatives <- matrix(derivatives, nrow = n)
    }
    if (
      !identical(dim(derivatives), c(n, M)) ||
        any(!is.finite(derivatives))
    ) {
      return(NULL)
    }

    scores <- rowsum(
      X_vlm * as.vector(t(derivatives)),
      group = rep(seq_len(n), each = M),
      reorder = FALSE
    )
    score_sum <- colSums(scores)
    names(score_sum) <- names(beta_hat)
    score_sum
  }

  list(evaluate = evaluate, beta = beta_hat, X_vlm = X_vlm)
}


# Exact observed information H_obs = -d^2 ell / (d beta d beta') for
# VGAM::cumulative(reverse = TRUE, link = "logitlink") fits, returning NULL
# for any other family, link, direction, or crossed-threshold configuration so
# compute_observed_bread_vglm() falls back to finite differences.
#
# With F = plogis, f = F(1 - F), and eta_j = logit P(Y >= j + 1) (j = 1..M):
# - State 1:   ell_1 = log(1 - F(eta_1))       => -d^2 ell_1 / d eta_1^2 = f(eta_1)
# - State M+1: ell_{M+1} = log F(eta_M)        => -d^2 ell_{M+1} / d eta_M^2 = f(eta_M)
# - Middle state k in 2..M (a = eta_{k-1} > b = eta_k, d = b - a < 0):
#   P(Y = k) = F(a) - F(b) = F(a) * F(-b) * (1 - exp(d)), so
#   ell_k = log F(a) + log F(-b) + log(-expm1(d)).
#   Differentiating twice gives the 2x2 negative Hessian on (a, b):
#     diag(f(a), f(b)) + u * (e_1 - e_2)(e_1 - e_2)'
#   where u = exp(d) / (1 - exp(d))^2 = (exp(d / 2) / (-expm1(d)))^2 > 0.
#
# Summing over rows i and state weights c_{i,k} = w_i * y_{i,k} yields a sum
# of two Gram matrices:
#   H_obs = sum_{i,j} (c_{i,j} + c_{i,j+1}) f(eta_{i,j}) x_{i,j} x_{i,j}'
#         + sum_{i,j<M} c_{i,j+1} u_{i,j} (x_{i,j} - x_{i,j+1})(x_{i,j} - x_{i,j+1})'.
# Computing (x_{i,j} - x_{i,j+1}) before scaling by sqrt(c * u) keeps the
# result symmetric PSD and avoids cancellation when adjacent thresholds are
# close (for proportional-odds slopes the difference is identically zero).
vglm_cumulative_logit_observed_information <- function(fit, X_vlm = NULL) {
  fam <- tryCatch(methods::slot(fit, "family"), error = function(e) NULL)
  if (is.null(fam) || !identical(fam@vfamily[1L], "cumulative")) {
    return(NULL)
  }
  if (!isTRUE(vglm_family_reverse(fam))) {
    return(NULL)
  }
  infos <- tryCatch(fam@infos(), error = function(e) NULL)
  if (isTRUE(infos$multipleResponses)) {
    return(NULL)
  }
  links <- unique(tolower(as.character(fit@misc$link)))
  if (length(links) != 1L || !identical(links, "logitlink")) {
    return(NULL)
  }

  n <- stats::nobs(fit, type = "lm")
  M <- VGAM::npred(fit)
  beta <- stats::coef(fit)
  p <- length(beta)

  eta <- tryCatch(methods::slot(fit, "predictors"), error = function(e) NULL)
  y <- tryCatch(methods::slot(fit, "y"), error = function(e) NULL)
  if (
    !is.matrix(eta) ||
      !is.numeric(eta) ||
      !identical(dim(eta), c(n, M)) ||
      any(!is.finite(eta)) ||
      !is.matrix(y) ||
      !is.numeric(y) ||
      !identical(dim(y), c(n, M + 1L)) ||
      any(!is.finite(y)) ||
      any(y < 0)
  ) {
    return(NULL)
  }

  pw <- tryCatch(methods::slot(fit, "prior.weights"), error = function(e) NULL)
  if (is.null(pw) || length(pw) == 0L) {
    row_weights <- rep(1, n)
  } else if (
    is.numeric(pw) &&
      (!is.matrix(pw) || ncol(pw) == 1L) &&
      length(pw) == n &&
      all(is.finite(pw)) &&
      all(pw >= 0)
  ) {
    row_weights <- as.numeric(pw)
  } else {
    return(NULL)
  }

  if (is.null(X_vlm)) {
    X_vlm <- stats::model.matrix(fit, type = "vlm")
  }
  if (
    !is.matrix(X_vlm) ||
      !identical(dim(X_vlm), c(n * M, p)) ||
      !identical(colnames(X_vlm), names(beta))
  ) {
    return(NULL)
  }

  cell_w <- y * row_weights
  eta_vec <- as.vector(t(eta))

  # Diagonal f(eta_{i,j}) weights: state j and state j+1 both touch eta_{i,j}.
  w_diag <- cell_w[, seq_len(M), drop = FALSE] +
    cell_w[, seq_len(M) + 1L, drop = FALSE]
  w_diag_vec <- as.vector(t(w_diag))
  nz_d <- which(w_diag_vec > 0)
  if (length(nz_d) > 0L) {
    eta_d <- eta_vec[nz_d]
    f_d <- stats::plogis(eta_d) * stats::plogis(eta_d, lower.tail = FALSE)
    sqrt_d <- sqrt(w_diag_vec[nz_d] * f_d)
    if (any(!is.finite(sqrt_d))) {
      return(NULL)
    }
    information <- crossprod(X_vlm[nz_d, , drop = FALSE] * sqrt_d)
  } else {
    information <- matrix(0, nrow = p, ncol = p)
  }

  # Adjacent-threshold coupling for middle states k = 2..M (pairs j = k-1, k).
  if (M >= 2L) {
    w_mid_t <- t(cell_w[, 2L:M, drop = FALSE])
    nz_pos <- which(w_mid_t > 0)
    if (length(nz_pos) > 0L) {
      m_mid <- M - 1L
      j_idx <- ((nz_pos - 1L) %% m_mid) + 1L
      i_idx <- ((nz_pos - 1L) %/% m_mid) + 1L
      idx_upper <- (i_idx - 1L) * M + j_idx
      idx_lower <- idx_upper + 1L
      d <- eta_vec[idx_lower] - eta_vec[idx_upper]
      if (any(!is.finite(d) | d >= 0)) {
        return(NULL)
      }
      sqrt_u <- sqrt(w_mid_t[nz_pos]) * exp(0.5 * d) / (-expm1(d))
      if (any(!is.finite(sqrt_u))) {
        return(NULL)
      }
      X_diff <- X_vlm[idx_upper, , drop = FALSE] -
        X_vlm[idx_lower, , drop = FALSE]
      information <- information + crossprod(X_diff * sqrt_u)
    }
  }

  information <- (information + t(information)) / 2
  dimnames(information) <- list(names(beta), names(beta))
  information
}


compute_observed_bread_vglm <- function(fit, X_vlm = NULL) {
  analytical_information <- vglm_cumulative_logit_observed_information(
    fit,
    X_vlm = X_vlm
  )
  if (!is.null(analytical_information)) {
    beta <- stats::coef(fit)
    information <- analytical_information
    jacobian_asymmetry <- 0
  } else {
    evaluator <- vglm_score_evaluator(fit)
    beta <- evaluator$beta
    p <- length(beta)
    jacobian <- matrix(
      NA_real_,
      nrow = p,
      ncol = p,
      dimnames = list(names(beta), names(beta))
    )

    # The step must follow the coefficient's units. The scores depend on beta
    # only through the linear predictors, and 1 / max|X_vlm[, j]| is the change
    # in beta_j that moves a linear predictor by at most 1, so it rescales with
    # beta_j when the covariate's units change. A unit-free floor such as
    # max(1, |beta_j|) does not: with age multiplied by 1e6 its coefficient was
    # about 1e-8, the step of 6e-6 moved the linear predictors by up to 500
    # (age up to 83e6), and the information came out not positive definite. For intercepts
    # and 0/1 columns the scale is 1, so their steps are as before. A zero
    # column has no scale; it gets 1, and the singular information it gives is
    # refused below.
    column_scale <- apply(abs(evaluator$X_vlm), 2L, max)
    unit_step <- ifelse(
      is.finite(column_scale) & column_scale > 0,
      1 / column_scale,
      1
    )
    initial_steps <- .Machine$double.eps^(1 / 3) * pmax(unit_step, abs(beta))
    max_step_reductions <- 12L

    for (j in seq_len(p)) {
      derivative <- NULL
      for (reduction in 0:max_step_reductions) {
        step <- initial_steps[j] / (2^reduction)
        beta_plus <- beta_minus <- beta
        beta_plus_half <- beta_minus_half <- beta
        beta_plus[j] <- beta_plus[j] + step
        beta_minus[j] <- beta_minus[j] - step
        beta_plus_half[j] <- beta_plus_half[j] + step / 2
        beta_minus_half[j] <- beta_minus_half[j] - step / 2

        score_plus <- evaluator$evaluate(beta_plus)
        score_minus <- evaluator$evaluate(beta_minus)
        score_plus_half <- evaluator$evaluate(beta_plus_half)
        score_minus_half <- evaluator$evaluate(beta_minus_half)
        candidates <- list(
          score_plus,
          score_minus,
          score_plus_half,
          score_minus_half
        )
        valid <- vapply(
          candidates,
          function(x) length(x) == p && all(is.finite(x)),
          logical(1)
        )
        if (all(valid)) {
          coarse <- (score_plus - score_minus) / (2 * step)
          fine <- (score_plus_half - score_minus_half) / step
          derivative <- (4 * fine - coarse) / 3
          break
        }
      }

      if (is.null(derivative) || any(!is.finite(derivative))) {
        mostr_abort(
          "Could not compute a valid central score derivative for coefficient `",
          names(beta)[j],
          "` after adaptive step reduction. The fitted model may be too close ",
          "to an invalid parameter boundary. Use `bread = \"vglm\"` only if ",
          "working-information inference is acceptable."
        )
      }
      jacobian[, j] <- derivative
    }

    # Each asymmetry J_ij - J_ji is measured against sqrt(|J_ii J_jj|), which
    # changes with the coefficients' units exactly as J_ij does, so the check
    # does not depend on covariate units; a scale of max(1, max|J|) would let
    # the asymmetry of a coefficient on a small scale pass unseen and would be
    # set by whichever coefficient has the largest units. A zero diagonal entry
    # gives no scale, and the information it implies is not positive definite,
    # so that case is left to the refusal below. On the vglm grid fits of the
    # tests the asymmetry is 2e-11 to 5e-11, also with age multiplied by 1e-9
    # or 1e9 (measured Nov 2026), over 1e5 times below the cut-off of 1e-5.
    diagonal_scale <- sqrt(abs(diag(jacobian)))
    jacobian_asymmetry <- if (all(diagonal_scale > 0)) {
      max(abs(jacobian - t(jacobian)) / outer(diagonal_scale, diagonal_scale))
    } else {
      NA_real_
    }
    if (
      !is.na(jacobian_asymmetry) &&
        (!is.finite(jacobian_asymmetry) ||
          jacobian_asymmetry > mostr_const("vglm_jacobian_asym_tol"))
    ) {
      mostr_abort(
        "The numerical score Jacobian is materially asymmetric (relative ",
        "asymmetry ",
        format(jacobian_asymmetry, digits = 4),
        "). Use `bread = \"vglm\"` only if working-information inference is ",
        "acceptable."
      )
    }

    information <- -(jacobian + t(jacobian)) / 2
    dimnames(information) <- list(names(beta), names(beta))
  }
  information_eigenvalues <- eigen(
    information,
    symmetric = TRUE,
    only.values = TRUE
  )$values
  # The information is inverted into the bread, so it must pass the same rule
  # as orm's bread.
  if (!markov_correlation_positive_definite(information)) {
    mostr_abort(
      "The observed vglm information is singular or not positive definite. ",
      "Use `bread = \"vglm\"` only if working-information inference is ",
      "acceptable."
    )
  }

  bread <- chol2inv(chol(information))
  dimnames(bread) <- list(names(beta), names(beta))
  list(
    bread = bread,
    information = information,
    jacobian_asymmetry = jacobian_asymmetry,
    min_information_eigenvalue = min(information_eigenvalues)
  )
}


align_cluster_vglm <- function(fit, cluster, n) {
  if (length(cluster) == n) {
    return(cluster)
  }

  na_action <- na_action_omitted_rows(tryCatch(
    methods::slot(fit, "na.action"),
    error = function(e) NULL
  ))

  if (
    length(na_action) > 0L &&
      max(na_action) <= length(cluster) &&
      length(cluster[-na_action]) == n
  ) {
    return(cluster[-na_action])
  }

  mostr_abort(
    "Length of 'cluster' must equal nobs(fit, type = \"lm\") = ",
    n,
    ", or must be the original pre-NA vector from which fit@na.action ",
    "can be removed."
  )
}


# Internal summary, print, coef, and vcov methods for `robcov_vglm` objects.
summary.robcov_vglm <- function(object, ...) {
  cat("Robust (Sandwich) Covariance Estimation for vglm\n")
  cat("================================================\n\n")

  # Model call
  if (!is.null(object$call)) {
    cat("Call:\n")
    print(object$call)
    cat("\n")
  }

  # Sample information
  cat("Number of observations:", object$n, "\n")
  cat("Bread:", object$bread_type, "\n")
  cat("HC type:", object$type, "\n")
  if (!is.null(object$n_clusters)) {
    cat("Number of clusters:", object$n_clusters, "\n")
  }
  if (isTRUE(object$cadjust)) {
    cat("Cluster adjustment: applied (n/(n-1))\n")
  }
  if (!isTRUE(all.equal(object$adjustment_factor, 1))) {
    cat(
      "Combined adjustment factor:",
      format(object$adjustment_factor, digits = 6),
      "\n"
    )
  }
  cat("\n")

  # Build coefficient table
  coef_table <- data.frame(
    Estimate = object$coefficients,
    `Std. Error` = object$se,
    `z value` = object$z,
    `Pr(>|z|)` = object$pvalues,
    check.names = FALSE
  )

  # Add significance stars
  signif_stars <- stats::symnum(
    object$pvalues,
    corr = FALSE,
    na = FALSE,
    cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
    symbols = c("***", "**", "*", ".", " ")
  )
  coef_table$` ` <- as.character(signif_stars)

  cat("Coefficients (Robust SE):\n")
  print(coef_table, digits = 4)
  cat("---\n")
  cat("Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n\n")

  # Model fit statistics if available
  if (!is.null(object$criterion)) {
    cat("Model fit:\n")
    for (nm in names(object$criterion)) {
      cat(sprintf("  %s: %s\n", nm, format(object$criterion[[nm]], digits = 4)))
    }
    cat("\n")
  }

  # Return coefficient table invisibly
  invisible(list(
    coefficients = coef_table,
    n = object$n,
    n_clusters = object$n_clusters,
    bread_type = object$bread_type,
    type = object$type,
    cadjust = object$cadjust,
    adjustment_factor = object$adjustment_factor
  ))
}


print.robcov_vglm <- function(x, ...) {
  cat("Robust (Sandwich) Covariance Estimation for vglm\n")
  cat("================================================\n\n")

  # Model call
  if (!is.null(x$call)) {
    cat("Call:\n")
    print(x$call)
    cat("\n")
  }

  # Sample information
  cat("Number of observations:", x$n, "\n")
  cat("Bread:", x$bread_type, "\n")
  cat("HC type:", x$type, "\n")
  if (!is.null(x$n_clusters)) {
    cat("Number of clusters:", x$n_clusters, "\n")
  }
  cat("\n")

  # Coefficients with robust SE
  cat("Coefficients:\n")
  coef_display <- rbind(
    Estimate = x$coefficients,
    `Robust SE` = x$se
  )
  print(coef_display, digits = 4)
  cat("\n")

  cat("(Use summary() for full coefficient table with z-values and p-values)\n")

  invisible(x)
}


coef.robcov_vglm <- function(object, ...) {
  object$coefficients
}


vcov.robcov_vglm <- function(object, ...) {
  object$var
}


#' Compare Standard Errors from orm and vglm
#'
#' Utility function to compare standard errors between `rms::orm()` and
#' `VGAM::vglm()` fits, including robust (sandwich) versions. This is useful
#' for validating that both approaches give similar results.
#'
#' @param orm_fit A fitted orm object from the rms package.
#' @param vglm_fit A fitted vglm object from the VGAM package. Should be fit
#'   with `cumulative(parallel = TRUE, reverse = TRUE)` to match orm's
#'   parameterization for ordinal outcomes, or `binomialff` for binary outcomes.
#'   For a fit from `mostm(engine = "vglm")`, which returns a `robcov_vglm`
#'   object, pass its `$vglm_fit` element, as in the example.
#' @param cluster Optional cluster variable for robust standard errors. Must
#'   have the same length as the number of observations in both models.
#'
#' @return A data frame comparing standard errors with columns:
#'   \item{parameter}{Parameter name (intercepts numbered, then regression
#'     coefficients)}
#'   \item{se_orm_model}{Model-based SE from orm}
#'   \item{se_vglm_model}{Model-based SE from vglm}
#'   \item{se_orm_robust}{Robust SE from orm}
#'   \item{se_vglm_robust}{Robust SE from vglm}
#'   \item{ratio_model}{Ratio of vglm to orm model-based SEs}
#'   \item{ratio_robust}{Ratio of vglm to orm robust SEs}
#'
#' @details
#' This function aligns parameters between the two model types:
#' - orm uses names like "y>=2", "y>=3", etc. for intercepts (or "Intercept"
#'   for binary outcomes)
#' - vglm uses names like "(Intercept):1", "(Intercept):2", etc.
#'
#' The comparison focuses on:
#' 1. Model-based standard errors (from the inverse Hessian)
#' 2. Robust (sandwich) standard errors
#'
#' Ratios close to 1.0 indicate good agreement. For equivalent cumulative-logit
#' likelihoods, the default observed-score robust standard errors should agree
#' closely after parameter alignment. Native model-based standard errors can
#' still differ because VGAM reports final IRLS working-information covariance.
#'
#' @examples
#' \dontrun{
#' library(rms)
#' library(VGAM)
#'
#' # Fit models
#' m_orm <- orm(y ~ x1 + x2, data = mydata, x = TRUE, y = TRUE)
#' m_vglm <- vglm(y ~ x1 + x2,
#'                family = cumulative(parallel = TRUE, reverse = TRUE),
#'                data = mydata)
#'
#' # Compare standard errors
#' comparison <- compare_se_orm_vglm(m_orm, m_vglm)
#' print(comparison)
#'
#' # With clustering
#' comparison_cl <- compare_se_orm_vglm(m_orm, m_vglm, cluster = mydata$id)
#'
#' # With fits from mostm(), pass the vglm fit stored in the robcov_vglm object
#' fit_orm <- mostm(y ~ yprev + time + tx, data = model_data, id_var = "id")
#' fit_vglm <- mostm(
#'   ordered(y) ~ yprev + time + tx,
#'   data = model_data,
#'   id_var = "id",
#'   engine = "vglm"
#' )
#' compare_se_orm_vglm(fit_orm, fit_vglm$vglm_fit, cluster = model_data$id)
#' }
#'
#' @importFrom stats vcov
#'
#' @noRd
compare_se_orm_vglm <- function(orm_fit, vglm_fit, cluster = NULL) {
  if (inherits(orm_fit, "mostm_orm")) {
    orm_fit <- orm_fit$fit
  }
  if (inherits(vglm_fit, "mostm_vglm")) {
    vglm_fit <- vglm_fit$fit
  }
  # Model-based SEs
  se_orm_model <- sqrt(diag(orm_model_bread(orm_fit)$bread))
  se_vglm_model <- sqrt(diag(stats::vcov(vglm_fit)))

  # Robust SEs
  if (!is.null(cluster)) {
    orm_robust <- robcov_orm(
      orm_fit,
      cluster = cluster,
      type = "HC0",
      cadjust = FALSE
    )
    se_orm_robust <- sqrt(diag(orm_robust$var))

    vglm_robust <- robcov_vglm(
      vglm_fit,
      cluster = cluster,
      type = "HC0",
      cadjust = FALSE
    )
    se_vglm_robust <- vglm_robust$se
  } else {
    orm_robust <- robcov_orm(orm_fit)
    se_orm_robust <- sqrt(diag(orm_robust$var))

    vglm_robust <- robcov_vglm(vglm_fit)
    se_vglm_robust <- vglm_robust$se
  }

  # Match parameter names (they differ between packages)
  # orm uses names like "y>=2" for ordinal or "Intercept" for binary
  # vglm uses "(Intercept):1" for ordinal or "(Intercept)" for binary

  # Count intercepts - handle both ordinal (y>=) and binary (Intercept) cases
  intercept_pattern_orm <- "^y>=|^Intercept$"
  intercept_pattern_vglm <- "\\(Intercept\\)"

  n_intercepts_orm <- length(grep(intercept_pattern_orm, names(se_orm_model)))
  n_intercepts_vglm <- length(grep(
    intercept_pattern_vglm,
    names(se_vglm_model)
  ))

  # Ensure same number of intercepts (sanity check)
  if (n_intercepts_orm != n_intercepts_vglm) {
    warning(
      "Number of intercepts differs between models: orm has ",
      n_intercepts_orm,
      ", vglm has ",
      n_intercepts_vglm
    )
  }

  # Extract regression coefficient indices
  reg_idx_orm <- grep(intercept_pattern_orm, names(se_orm_model), invert = TRUE)
  reg_idx_vglm <- grep(
    intercept_pattern_vglm,
    names(se_vglm_model),
    invert = TRUE
  )

  # Use the minimum number of intercepts to avoid mismatches
  n_intercepts <- min(n_intercepts_orm, n_intercepts_vglm)

  # Build comparison data frame
  comparison <- data.frame(
    parameter = c(
      paste0("Intercept_", seq_len(n_intercepts)),
      names(se_orm_model)[reg_idx_orm]
    ),
    se_orm_model = c(
      se_orm_model[seq_len(n_intercepts)],
      se_orm_model[reg_idx_orm]
    ),
    se_vglm_model = c(
      se_vglm_model[seq_len(n_intercepts)],
      se_vglm_model[reg_idx_vglm]
    ),
    se_orm_robust = c(
      se_orm_robust[seq_len(n_intercepts)],
      se_orm_robust[reg_idx_orm]
    ),
    se_vglm_robust = c(
      se_vglm_robust[seq_len(n_intercepts)],
      se_vglm_robust[reg_idx_vglm]
    )
  )

  comparison$ratio_model <- comparison$se_vglm_model / comparison$se_orm_model
  comparison$ratio_robust <- comparison$se_vglm_robust /
    comparison$se_orm_robust

  return(comparison)
}
