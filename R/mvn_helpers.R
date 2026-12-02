#' Set Coefficients for Model Objects
#'
#' Replaces the coefficients in a fitted model object. This is used for
#' simulation-based inference (MVN simulation) where we draw coefficient
#' vectors from a multivariate normal distribution and need to compute
#' predictions using each draw.
#'
#' @param model A fitted model object (e.g., `vglm`, `orm`, `lrm`).
#' @param new_coefs A numeric vector of coefficients to set. Must match
#'   the length and order of the original coefficients.
#'
#' @return The model object with updated coefficients.
#'
#' @details
#' This function creates a shallow copy of the model and replaces its
#' coefficients. The modified model can then be passed to `predict()` or
#' `soprob_markov()` to compute predictions under the simulated coefficients.
#'
#' **Supported model classes:**
#' \itemize{
#'   \item `orm`, `lrm`, `rms` (S3): Modifies `$coefficients`
#'   \item `vglm` (S4): Modifies `@coefficients` slot
#'   \item `robcov_vglm`: Modifies `$coefficients`
#' }
#'
#' **Note:** Prediction functions (`predict.orm`, `predict.vglm`) recompute
#' linear predictors from the design matrix and coefficients, so we only need
#' to replace the coefficients - not any stored linear predictors.
#'
#' @examplesIf rlang::is_installed("rms")
#' trial <- sim_markov("actt2", n_patients = 40, times = 1:6, seed = 1)
#' markov_data <- prepare_markov_data(trial, absorb = 8)
#' fit <- rms::orm(y ~ time + tx + yprev, data = markov_data, x = TRUE, y = TRUE)
#'
#' new_coefs <- coef(fit)
#' new_coefs["tx"] <- new_coefs["tx"] - 0.1
#' fit_shifted <- set_coef(fit, new_coefs)
#' coef(fit_shifted)["tx"]
#'
#' @seealso [get_vcov_robust()] for obtaining robust covariance matrices
#'
#' @export
set_coef <- function(model, new_coefs) {
  UseMethod("set_coef")
}


#' @rdname set_coef
#' @export
set_coef.default <- function(model, new_coefs) {
  # Default method for S3 objects with $coefficients
  if (is.null(model$coefficients)) {
    mostr_abort(
      "Model does not have a 'coefficients' element. ",
      "set_coef() may not support this model class: ",
      class(model)[1]
    )
  }

  if (length(new_coefs) != length(model$coefficients)) {
    mostr_abort(
      "Length of new_coefs (",
      length(new_coefs),
      ") does not match ",
      "number of model coefficients (",
      length(model$coefficients),
      ")"
    )
  }

  # Preserve names if they exist
  if (!is.null(names(model$coefficients))) {
    names(new_coefs) <- names(model$coefficients)
  }

  model$coefficients <- new_coefs
  model
}


#' @rdname set_coef
#' @export
set_coef.mostr_fit <- function(model, new_coefs) {
  if (mostr_is_nonpo_fit(model)) {
    theta_int <- mostr_nonpo_resolve_theta_internal(new_coefs, model)
    model$theta_internal <- theta_int
    model$coefficients <- mostr_nonpo_theta_to_public(
      theta_int,
      spec = model$nonpo_spec,
      ylevels = model$yunique
    )
    return(model)
  }
  set_coef.default(model, new_coefs)
}


#' @rdname set_coef
#' @export
set_coef.orm <- function(model, new_coefs) {
  set_coef.default(model, new_coefs)
}


#' @rdname set_coef
#' @export
set_coef.lrm <- function(model, new_coefs) {
  set_coef.default(model, new_coefs)
}


#' @rdname set_coef
#' @export
set_coef.rms <- function(model, new_coefs) {
  set_coef.default(model, new_coefs)
}


#' @rdname set_coef
#' @export
set_coef.robcov_vglm <- function(model, new_coefs) {
  # 1. Update the top-level coefficients (robcov structure)
  model <- set_coef.default(model, new_coefs)

  # 2. Update the internal vglm_fit coefficients if present
  # This ensures that predict(model$vglm_fit, ...) uses the new coefficients
  if (!is.null(model$vglm_fit)) {
    model$vglm_fit <- set_coef(model$vglm_fit, new_coefs)
  }

  model
}


#' @rdname set_coef
#' @export
set_coef.vglm <- function(model, new_coefs) {
  # S4 object - use @ for slot access
  if (length(new_coefs) != length(model@coefficients)) {
    mostr_abort(
      "Length of new_coefs (",
      length(new_coefs),
      ") does not match ",
      "number of model coefficients (",
      length(model@coefficients),
      ")"
    )
  }

  # Preserve names if they exist
  if (!is.null(names(model@coefficients))) {
    names(new_coefs) <- names(model@coefficients)
  }

  model@coefficients <- new_coefs
  model
}


#' Get Robust Variance-Covariance Matrix
#'
#' Extracts or computes a (cluster-)robust variance-covariance matrix for
#' use in simulation-based inference. This function provides a unified
#' interface for obtaining robust vcov from different model types.
#'
#' @param model A fitted `vglm`, `orm`, or `lrm` object, or a `robcov_vglm`
#'   object that already contains robust covariance. Model-based SOP workflows
#'   separately require that the model was fitted with [mostm()].
#' @param cluster Optional. Specifies how to compute cluster-robust standard
#'   errors:
#'   \itemize{
#'     \item `NULL`: Use robust (sandwich) vcov, but without clustering
#'     \item Formula (e.g., `~id`): Extract cluster variable from the model's
#'       original fitting data and compute cluster-robust vcov
#'     \item Character/numeric vector: Cluster variable values directly (must
#'       match the number of observations used to fit the model)
#'   }
#' @param data Data frame. Optional. If `cluster` is a formula and the cluster
#'   variable cannot be found in the model's original data, it will be extracted
#'   from this data frame. **Note:** For cluster-robust SEs, the cluster vector
#'   must have the same length as the model's fitting data, not prediction data.
#' @param bread Bread used when computing a VGLM sandwich, for a raw `vglm`
#'   model or a `robcov_vglm` object: `"observed"` or `"vglm"`. Supplying it
#'   for a `robcov_vglm` object recomputes the covariance.
#' @param type HC correction used when computing an ORM or VGLM sandwich:
#'   `"HC0"` or `"HC1"`.
#' @param cadjust Optional logical finite-cluster correction used when computing
#'   an ORM or VGLM sandwich. By default it is applied when `cluster` is
#'   supplied.
#'
#' @return A variance-covariance matrix.
#'
#' @details
#' This function handles several cases:
#'
#' **1. Pre-computed robust vcov (`robcov_vglm` object):**
#' If the model is already a `robcov_vglm` object (from [robcov_vglm()] or
#' `mostm(engine = "vglm")`) and none of `cluster`, `type`, `cadjust` and
#' `bread` is supplied, its stored robust vcov is returned unchanged. If any of
#' them is supplied, the covariance is recomputed with [robcov_vglm()] from
#' the underlying `vglm` fit, as described in the cases below.
#'
#' Without `cluster`, a `type` or `cadjust` override (or a `bread` override
#' for VGLM) treats every fitting row as independent, for ORM and VGLM models
#' alike: the stored
#' covariance from [mostm()] is clustered by patient, but the recomputed one
#' is not. To keep the patient clusters, also pass `cluster = ~id` (with your
#' patient-ID column).
#'
#' **2. No clustering requested:**
#' If `cluster = NULL`, returns the robust sandwich covariance. VGLM models use
#' [robcov_vglm()], while ORM models use the package-internal analytic-score
#' sandwich. A stored package-owned ORM covariance is reused only when its
#' provenance and covariance identity remain valid and no correction override
#' is requested.
#'
#' **3. Cluster formula:**
#' If `cluster` is a formula like `~id`, the function first tries to extract
#' the cluster variable from the model's original fitting data (by evaluating
#' the `data` argument from the model's call). This ensures the cluster vector
#' has the correct length for computing robust standard errors.
#'
#' **Important:** Cluster-robust standard errors are computed from the model's
#' score contributions, which have length equal to the number of observations
#' used to fit the model. The cluster variable must therefore match this length,
#' NOT the length of any new prediction data.
#'
#' ORM and VGLM HC1 and finite-cluster corrections use the same definitions.
#' `type = "HC1"` applies \eqn{(m - 1) / (m - p)}, where \eqn{m} is the
#' number of fitting rows (positive-weight rows for ORM) and \eqn{p} is the
#' number of coefficients. `cadjust = TRUE` independently applies
#' \eqn{n / (n - 1)}, where \eqn{n} is the number of clusters (or fitting rows
#' when no cluster is supplied). An explicit cluster or correction
#' request recomputes the ORM covariance; otherwise a valid covariance stored by
#' [mostm()] is returned unchanged.
#'
#' @examples
#' # 200 simulated patients followed for 14 days; state 8, death, is
#' # absorbing
#' trajectories <- sim_markov("actt2", n_patients = 200, times = 1:14, seed = 1)
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#' fit <- mostm(
#'   ordered(y) ~ yprev + splines::ns(time, 3) + tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8"
#' )
#'
#' # The robust covariance stored by mostm(), clustered by patient. The
#' # square roots of its diagonal entries are the robust standard errors.
#' robust <- get_vcov_robust(fit)
#' sqrt(diag(robust))[c("yprev2", "tx")]
#'
#' # Recomputed with the HC1 correction for the number of coefficients
#' robust_hc1 <- get_vcov_robust(fit, cluster = ~id, type = "HC1")
#' sqrt(diag(robust_hc1))[c("yprev2", "tx")]
#'
#' @seealso [mostm()], [robcov_vglm()], [set_coef()]
#'
#' @importFrom stats vcov
#' @export
get_vcov_robust <- function(
  model,
  cluster = NULL,
  data = NULL,
  bread = c("observed", "vglm"),
  type = c("HC0", "HC1"),
  cadjust = NULL
) {
  type_missing <- missing(type)
  cadjust_missing <- missing(cadjust)
  bread_missing <- missing(bread)
  type <- match.arg(type)
  # A `cluster` formula is read from the data `mostm()` stored on the model as
  # given, before a `robcov_vglm` is replaced by its vglm fit below.
  stored_data_model <- model

  # --- Case 1: Already a robcov_vglm object ---
  if (inherits(model, "robcov_vglm")) {
    if (is.null(cluster) && type_missing && cadjust_missing && bread_missing) {
      return(model$var)
    }
    # Any override recomputes the sandwich from the vglm fit. Returning the
    # stored covariance would silently ignore the requested cluster or
    # correction.
    model <- sop_delta_backend_model(model)
  }

  # --- Case 2: package-owned mostr_fit or orm robust covariance ---
  if (
    inherits(model, "mostr_fit") &&
      is.null(cluster) &&
      type_missing &&
      cadjust_missing &&
      mostr_stored_covariance_valid(model)
  ) {
    return(model$var)
  }
  if (
    inherits(model, "orm") &&
      is.null(cluster) &&
      type_missing &&
      cadjust_missing &&
      orm_stored_covariance_valid(model)
  ) {
    return(model$var)
  }

  # --- Case 2b: mostr_fit with unobserved states ---
  # Its covariance comes from patient-level path-likelihood scores
  # (`robcov_mostr_paths()`). Custom `cluster` is refused because patient
  # clustering is fixed by `id_var` in the path likelihood.
  if (inherits(model, "mostr_fit") && markov_is_path_fit(model)) {
    if (!is.null(cluster)) {
      stop_path_fit_cluster()
    }
    stored <- orm_robust_metadata(model)
    return(
      robcov_mostr_paths(
        model,
        cluster = stored$cluster,
        type = if (type_missing) stored$type %||% type else type,
        cadjust = if (cadjust_missing) stored$cadjust %||% TRUE else cadjust
      )$var
    )
  }

  # --- Case 3: No clustering requested ---
  if (is.null(cluster)) {
    if (inherits(model, "mostr_fit")) {
      return(
        robcov_mostr(
          model,
          cluster = NULL,
          type = type,
          cadjust = cadjust
        )$var
      )
    } else if (inherits(model, "vglm")) {
      return(
        robcov_vglm(
          model,
          cluster = NULL,
          bread = bread,
          type = type,
          cadjust = cadjust
        )$var
      )
    } else if (inherits(model, "orm")) {
      return(
        robcov_orm(
          model,
          cluster = NULL,
          type = type,
          cadjust = cadjust
        )$var
      )
    } else if (inherits(model, "lrm")) {
      return(rms::robcov(model)$var)
    }
    # Fallback for other models
    return(vcov(model))
  }

  # --- Case 4: Extract cluster variable from formula ---
  if (inherits(cluster, "formula")) {
    cluster_var <- all.vars(cluster)
    if (length(cluster_var) != 1) {
      mostr_abort(
        "cluster formula must specify exactly one variable (e.g., ~id). ",
        "Got: ",
        deparse(cluster)
      )
    }

    # Prefer the explicit `data` argument when supplied. Model calls often store
    # only a symbol such as `data`, and evaluating that symbol from a caller can
    # resolve to an unrelated object in interactive/test wrapper environments.
    model_data <- markov_model_data(stored_data_model)
    if (!is.null(model_data) && !cluster_var %in% names(model_data)) {
      model_data <- NULL
    }
    if (!is.null(data) && cluster_var %in% names(data)) {
      model_data <- data
    }

    if (is.null(model_data) && inherits(model, "vglm")) {
      # For S4 vglm objects, try to evaluate the data from the call
      if (!is.null(model@call$data)) {
        model_data <- tryCatch(
          eval(model@call$data, envir = parent.frame(2)),
          error = function(e) NULL
        )
      }
    } else if (is.null(model_data) && !is.null(model$call$data)) {
      # For S3 objects (orm, lrm), try to evaluate data from call
      model_data <- tryCatch(
        eval(model$call$data, envir = parent.frame(2)),
        error = function(e) NULL
      )
    }

    model_nobs <- tryCatch(
      if (inherits(model, "vglm")) {
        stats::nobs(model, type = "lm")
      } else {
        stats::nobs(model)
      },
      error = function(e) NULL
    )

    align_cluster <- function(cluster_values, source_data) {
      if (is.null(model_nobs) || length(cluster_values) == model_nobs) {
        return(cluster_values)
      }

      model_vars <- tryCatch(
        all.vars(stats::formula(model)),
        error = function(e) character(0)
      )
      model_vars <- intersect(model_vars, names(source_data))
      if (length(model_vars) == 0) {
        return(cluster_values)
      }

      keep <- stats::complete.cases(source_data[, model_vars, drop = FALSE])
      if (sum(keep) == model_nobs) {
        return(cluster_values[keep])
      }

      cluster_values
    }

    if (!is.null(model_data) && cluster_var %in% names(model_data)) {
      cluster <- align_cluster(model_data[[cluster_var]], model_data)
    } else {
      mostr_abort(
        "Cluster variable '",
        cluster_var,
        "' not found.\n",
        "Checked: model's original fitting data",
        if (!is.null(data)) " and user-provided 'data' argument" else "",
        ".\nEnsure the cluster variable exists in the data used to fit the model."
      )
    }
  }

  # --- Case 5: Compute robust vcov based on model class ---
  if (inherits(model, "mostr_fit")) {
    stored_metadata <- orm_robust_metadata(model)
    mostr_type <- if (type_missing) stored_metadata$type %||% type else type
    mostr_cadjust <- if (cadjust_missing) {
      stored_metadata$cadjust %||% cadjust
    } else {
      cadjust
    }
    robcov_result <- robcov_mostr(
      model,
      cluster = cluster,
      type = mostr_type,
      cadjust = mostr_cadjust
    )
    return(robcov_result$var)
  } else if (inherits(model, "vglm")) {
    # Use our robcov_vglm function
    robcov_result <- robcov_vglm(
      model,
      cluster = cluster,
      bread = bread,
      type = type,
      cadjust = cadjust
    )
    return(robcov_result$var)
  } else if (inherits(model, "orm")) {
    stored_metadata <- orm_robust_metadata(model)
    orm_type <- if (type_missing) stored_metadata$type %||% type else type
    orm_cadjust <- if (cadjust_missing) {
      stored_metadata$cadjust %||% cadjust
    } else {
      cadjust
    }
    robcov_result <- robcov_orm(
      model,
      cluster = cluster,
      type = orm_type,
      cadjust = orm_cadjust
    )
    return(robcov_result$var)
  } else if (inherits(model, "lrm")) {
    return(rms::robcov(model, cluster = cluster)$var)
  } else {
    mostr_abort(
      "Unsupported model class for robust vcov: ",
      class(model)[1],
      "\n",
      "Supported classes: mostr_fit, vglm, orm, lrm, robcov_vglm"
    )
  }
}

validate_coef_vcov <- function(beta, Sigma, arg = "vcov") {
  if (methods::is(Sigma, "Matrix")) {
    Sigma <- as.matrix(Sigma)
  }

  if (!is.matrix(Sigma)) {
    mostr_abort("`", arg, "` must be a matrix.")
  }

  if (length(beta) != nrow(Sigma) || length(beta) != ncol(Sigma)) {
    mostr_abort(
      "Dimension mismatch: coefficients (",
      length(beta),
      ") vs ",
      arg,
      " matrix (",
      nrow(Sigma),
      " x ",
      ncol(Sigma),
      "). For orm models, supply a complete raw-coefficient covariance, ",
      "preferably the package-owned covariance stored by `mostm()` or ",
      "an explicitly named full matrix."
    )
  }

  beta_names <- names(beta)
  Sigma_names <- rownames(Sigma)
  if (
    !is.null(beta_names) &&
      !is.null(Sigma_names) &&
      !identical(beta_names, Sigma_names)
  ) {
    mostr_abort(
      "Coefficient names do not match row names of `",
      arg,
      "`. Expected: ",
      paste(beta_names, collapse = ", "),
      "; got: ",
      paste(Sigma_names, collapse = ", "),
      "."
    )
  }

  Sigma_colnames <- colnames(Sigma)
  if (
    !is.null(beta_names) &&
      !is.null(Sigma_colnames) &&
      !identical(beta_names, Sigma_colnames)
  ) {
    mostr_abort(
      "Coefficient names do not match column names of `",
      arg,
      "`."
    )
  }

  Sigma
}


#' Extract Coefficients from Model Objects (Generic Helper)
#'
#' A helper function that extracts coefficients from various model types
#' in a consistent way.
#'
#' @param model A fitted model object.
#'
#' @return A named numeric vector of coefficients.
#'
#' @keywords internal
get_coef <- function(model) {
  if (inherits(model, "robcov_vglm")) {
    return(model$coefficients)
  }
  stats::coef(model)
}
