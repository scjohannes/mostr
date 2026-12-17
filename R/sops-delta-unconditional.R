# Participant-cluster covariance and unconditional delta-method helpers.

delta_validate_full_po_model <- function(model) {
  fit <- sop_delta_backend_model(model)

  if (inherits(fit, c("blrm", "borm"))) {
    mostr_abort(
      "Analytical unconditional inference supports only frequentist full ",
      "proportional-odds orm and vglm models; Bayesian models are not supported."
    )
  }
  if (!inherits(fit, c("orm", "vglm"))) {
    mostr_abort(
      "Analytical unconditional inference supports only full proportional-odds ",
      "orm and vglm models."
    )
  }

  if (inherits(fit, "orm") && orm_has_yde(fit)) {
    mostr_abort(
      "Analytical delta inference currently requires a full proportional-odds ",
      "model; `orm` fits with Y-dependent effects (`yde`) are not supported. ",
      "Use `method = \"mvn\"` or `method = \"bootstrap\"` instead."
    )
  }

  if (inherits(fit, "vglm")) {
    constraints <- VGAM::constraints(fit)
    constraint_names <- names(constraints)
    slope_index <- if (is.null(constraint_names)) {
      seq_along(constraints)[-1L]
    } else {
      which(constraint_names != "(Intercept)")
    }
    is_common_slope <- vapply(
      constraints[slope_index],
      function(constraint) {
        constraint <- as.matrix(constraint)
        ncol(constraint) == 1L &&
          all(is.finite(constraint)) &&
          max(abs(constraint[, 1L] - constraint[1L, 1L])) <= 1e-12
      },
      logical(1)
    )
    if (length(is_common_slope) && !all(is_common_slope)) {
      mostr_abort(
        "Analytical inference currently requires a full proportional-odds ",
        "vglm model (`parallel = TRUE`); partial or nonproportional-odds ",
        "constraints are not supported."
      )
    }
  }

  invisible(fit)
}

delta_validate_named_matrix <- function(
  value,
  names,
  label,
  positive_semidefinite = FALSE,
  positive_definite = FALSE
) {
  if (methods::is(value, "Matrix")) {
    value <- as.matrix(value)
  }
  q <- length(names)
  if (
    !is.matrix(value) || !is.numeric(value) || !identical(dim(value), c(q, q))
  ) {
    mostr_abort(
      "`",
      label,
      "` must be a numeric [",
      q,
      " x ",
      q,
      "] matrix with one row and column per raw model coefficient."
    )
  }
  row_names <- rownames(value)
  column_names <- colnames(value)
  valid_names <- function(x) {
    !is.null(x) &&
      length(x) == q &&
      !anyNA(x) &&
      !any(x == "") &&
      !anyDuplicated(x)
  }
  if (
    !valid_names(row_names) ||
      !valid_names(column_names) ||
      !setequal(row_names, names) ||
      !setequal(column_names, names)
  ) {
    mostr_abort(
      "Rows and columns of `",
      label,
      "` must be uniquely named and match the complete raw coefficient vector."
    )
  }
  value <- value[names, names, drop = FALSE]
  if (any(!is.finite(value))) {
    mostr_abort("`", label, "` contains non-finite values.")
  }

  # Measured against the largest entry, so with coefficients in very different
  # units the asymmetry of a small-variance coefficient's entries goes
  # unnoticed. It cannot refuse a matrix that is symmetric up to rounding,
  # whatever its units: the rounding error of entry (i, j) is a few machine
  # epsilons times sqrt(value[i, i] * value[j, j]), at most the largest entry.
  # The robust covariances and breads the package builds are symmetric up to
  # rounding; the check is there to catch a supplied `vcov` that is not a
  # covariance, and the symmetrised matrix that is used is checked for
  # definiteness below.
  scale <- max(abs(value))
  symmetry_error <- max(abs(value - t(value)))
  if (
    !is.finite(symmetry_error) ||
      symmetry_error > mostr_const("matrix_symmetry_tol") * scale
  ) {
    mostr_abort("`", label, "` is not numerically symmetric.")
  }
  value <- value / 2 + t(value) / 2

  # The bread is inverted (scaled by n) in the stacked influence function, so
  # it uses the correlation-scale rule shared with the orm and vglm robust
  # variance. The raw rule it replaces, smallest eigenvalue against
  # 100 * eps * q * largest, refused a well-conditioned bread when a covariate
  # was multiplied by 1e6: on the orm and vglm test-grid fits the smallest raw
  # eigenvalue came out as -1e-18 times the largest, below what eigen() can
  # resolve, while the correlation-scale ratio stayed 0.0028 (measured Nov
  # 2026).
  if (positive_definite && !markov_correlation_positive_definite(value)) {
    mostr_abort(
      "`",
      label,
      "` is not numerically positive definite."
    )
  }
  # Covariances that are only multiplied by Jacobians keep the raw rule. It
  # cannot refuse a matrix that is positive semidefinite up to rounding,
  # whatever the units: eigen() is accurate to a few eps times the largest
  # eigenvalue, far inside the tolerance of sqrt(eps) times the largest. It is
  # lenient instead: it cannot see a negative eigenvalue in the direction of a
  # coefficient with a small variance. The correlation rule would see it, but
  # a semidefinite matrix may have a zero variance (a coefficient held fixed),
  # which cov2cor() cannot scale. A negative variance that this lets through is
  # refused per estimate by delta_jacobian_variance(), whose tolerance scales
  # with each estimate. validate_vglm_matrix() uses a similar raw rule.
  if (positive_semidefinite) {
    eigenvalues <- eigen(value, symmetric = TRUE, only.values = TRUE)$values
    semidefinite_tolerance <- sqrt(.Machine$double.eps) *
      max(abs(eigenvalues))
    if (min(eigenvalues) < -semidefinite_tolerance) {
      mostr_abort(
        "`",
        label,
        "` is not numerically positive semidefinite."
      )
    }
  }

  value
}

delta_fitting_row_count <- function(model) {
  if (inherits(model, "mostm")) {
    scores <- model$vcov$info$scores
    if (is.matrix(scores)) {
      return(nrow(scores))
    }
  } else if (inherits(model, "robcov_vglm")) {
    if (!is.matrix(model$scores)) {
      mostr_abort(
        "The `robcov_vglm` object does not contain row-aligned score ",
        "contributions. Refit it with `robcov_vglm()`."
      )
    }
    return(nrow(model$scores))
  }

  fit <- sop_delta_backend_model(model)
  if (inherits(fit, "vglm")) {
    return(as.integer(stats::nobs(fit, type = "lm")))
  }
  if (inherits(fit, "orm")) {
    if (!is.null(fit$x)) {
      return(nrow(fit$x))
    }
    if (!is.null(fit$y)) {
      return(length(fit$y))
    }
    n <- tryCatch(stats::nobs(fit), error = function(e) NULL)
    if (!is.null(n) && length(n) == 1L && is.finite(n)) {
      return(as.integer(n))
    }
    mostr_abort(
      "Could not determine the fitted orm row count. Refit with ",
      "`x = TRUE, y = TRUE`."
    )
  }

  mostr_abort(
    "Analytical unconditional inference supports only full proportional-odds ",
    "orm and vglm models."
  )
}

delta_align_explicit_cluster <- function(model, cluster, n_rows) {
  fit <- sop_delta_backend_model(model)
  if (inherits(fit, "vglm")) {
    return(align_cluster_vglm(fit, cluster, n_rows))
  }
  align_cluster_orm(fit, cluster, n_rows)
}

delta_validate_cluster <- function(cluster, n_rows) {
  if (length(cluster) != n_rows) {
    mostr_abort(
      "The participant cluster vector has length ",
      length(cluster),
      ", but the fitted model has ",
      n_rows,
      " score rows."
    )
  }
  if (is.list(cluster) || is.data.frame(cluster) || is.matrix(cluster)) {
    mostr_abort(
      "`cluster` must be a one-dimensional participant ID vector."
    )
  }
  if (anyNA(cluster)) {
    mostr_abort(
      "The participant cluster vector contains missing values after alignment ",
      "with the fitted rows."
    )
  }
  cluster_character <- as.character(cluster)
  if (anyNA(cluster_character) || any(cluster_character == "")) {
    mostr_abort(
      "Participant cluster IDs must be non-missing and non-empty."
    )
  }
  ids <- unique(cluster_character)
  if (length(ids) < 2L) {
    mostr_abort(
      "Participant-cluster inference requires at least two independent participants."
    )
  }
  list(cluster = cluster, ids = ids)
}

# An explicit `cluster` must group the fitting rows exactly as the participant
# column stored by `mostm()` does: one label per participant and one participant per
# label. Labels may differ. Without a stored participant column there is nothing to
# compare with, and the explicit cluster is taken as given.
delta_check_participant_partition <- function(model, cluster, n_rows) {
  id_var <- markov_model_id_var(model)
  data <- markov_model_data(model)
  if (
    is.null(id_var) ||
      !is.data.frame(data) ||
      !id_var %in% names(data) ||
      nrow(data) != n_rows
  ) {
    return(invisible(NULL))
  }
  stored <- as.character(data[[id_var]])
  explicit <- as.character(cluster)
  explicit_code <- match(explicit, unique(explicit))
  stored_code <- match(stored, unique(stored))
  pairs <- unique(data.frame(explicit = explicit_code, stored = stored_code))
  participants_per_cluster <- tabulate(pairs$explicit)
  clusters_per_participant <- tabulate(pairs$stored)
  if (all(participants_per_cluster == 1L) && all(clusters_per_participant == 1L)) {
    return(invisible(NULL))
  }

  examples <- function(values) {
    values <- utils::head(values, 5L)
    paste0("`", values, "`", collapse = ", ")
  }
  problems <- character()
  if (any(participants_per_cluster > 1L)) {
    problems <- c(
      problems,
      paste0(
        "Some clusters hold several participants, as sites do or a vector in ",
        "another order would (for example clusters ",
        examples(unique(explicit)[participants_per_cluster > 1L]),
        ")."
      )
    )
  }
  if (any(clusters_per_participant > 1L)) {
    problems <- c(
      problems,
      paste0(
        "Some participants are split across clusters, as with one cluster per ",
        "row or a vector in another order (for example participants ",
        examples(unique(stored)[clusters_per_participant > 1L]),
        ")."
      )
    )
  }
  mostr_abort(
    "`cluster` does not group the fitting rows by participant, as the stored ",
    "participant column `",
    id_var,
    "` does. `cluster` must give the participant of each fitting row, in the ",
    "order the rows were fitted. ",
    paste(problems, collapse = " "),
    " Clusters other than participants are not supported."
  )
}

# Resolve the participant of each fitting row for analytical inference with
# conditional or unconditional variance. Explicit row-level IDs take
# precedence; fitting rows are never implicit clusters. The data stored by
# `mostm()` are the fitted rows in the order of the score rows, so an ID column
# is read from them as it is. The data frame the user fitted to is not looked
# up again: it may have been reordered, filtered or removed since the fit.
resolve_delta_cluster <- function(model, cluster = NULL) {
  delta_validate_full_po_model(model)
  n_rows <- delta_fitting_row_count(model)
  source <- NULL
  id_var <- NULL

  if (!is.null(cluster)) {
    if (inherits(cluster, "formula")) {
      cluster_vars <- all.vars(cluster)
      if (length(cluster_vars) != 1L) {
        mostr_abort(
          "A `cluster` formula must select exactly one participant ID column, ",
          "for example `~ id`."
        )
      }
      data <- markov_model_data(model)
      id_var <- cluster_vars[[1L]]
      if (is.null(data) || !is.data.frame(data) || !id_var %in% names(data)) {
        mostr_abort(
          "Explicit cluster formula `~ ",
          id_var,
          "` requires that column in the model's stored fitting data."
        )
      }
      cluster <- data[[id_var]]
      source <- "explicit_formula"
    } else {
      cluster <- delta_align_explicit_cluster(model, cluster, n_rows)
      source <- "explicit_vector"
    }
  } else {
    id_var <- markov_model_id_var(model)
    data <- markov_model_data(model)
    if (is.null(id_var) || !is.data.frame(data)) {
      mostr_abort(
        "Analytical standard errors need the participant of each fitting row, ",
        "but the model does not record its fitting data and participant-ID ",
        "column. Refit it with `mostm(..., id_var = ...)`, or give the ",
        "participant of each fitting row in `cluster`. Rows are never treated as ",
        "separate participants."
      )
    }
    if (!id_var %in% names(data)) {
      mostr_abort(
        "Stored participant ID column `",
        id_var,
        "` is absent from the stored fitting data."
      )
    }
    cluster <- data[[id_var]]
    source <- "stored_id_var"
  }

  checked <- delta_validate_cluster(cluster, n_rows)
  if (source != "stored_id_var") {
    # The variance below is labelled participant-clustered. A vector in another
    # order, sites or one cluster per row would sum the scores of different
    # participants or split one participant's correlated rows, and give wrong standard
    # errors without any warning.
    delta_check_participant_partition(model, checked$cluster, n_rows)
  }
  list(
    cluster = checked$cluster,
    ids = checked$ids,
    metadata = list(
      source = source,
      id_var = id_var,
      cluster_level = "participant",
      n_rows = n_rows,
      n_clusters = length(checked$ids)
    )
  )
}

delta_vglm_covariance_metadata <- function(robust, source) {
  list(
    source = source,
    covariance = "participant_cluster_robust",
    backend = "vglm",
    type = robust$type,
    cadjust = robust$cadjust,
    adjustment_factor = robust$adjustment_factor,
    bread_type = robust$bread_type,
    n_clusters = robust$n_clusters
  )
}

delta_orm_backend_aliases <- function(model, coefficient_names) {
  threshold_count <- as.integer(model$non.slopes %||% 0L)
  slope_count <- length(coefficient_names) - threshold_count
  if (
    threshold_count < 1L ||
      slope_count < 0L ||
      threshold_count + slope_count != length(coefficient_names)
  ) {
    return(list(coefficient_names))
  }

  threshold_names <- coefficient_names[seq_len(threshold_count)]
  design <- model$Design
  slope_aliases <- list(
    design$colnames,
    design$mmcolnames,
    colnames(model$x)
  )
  if (orm_has_yde(model)) {
    p_x <- ncol(model$x) %||% length(design$colnames)
    tau_start <- threshold_count + p_x + 1L
    tau_names <- if (tau_start <= length(coefficient_names)) {
      coefficient_names[tau_start:length(coefficient_names)]
    } else {
      character(0)
    }
    aliases <- c(
      list(coefficient_names),
      lapply(slope_aliases, function(value) {
        if (is.null(value) || length(value) != p_x) {
          return(NULL)
        }
        c(threshold_names, as.character(value), tau_names)
      })
    )
  } else {
    aliases <- c(
      list(coefficient_names),
      lapply(slope_aliases, function(value) {
        if (is.null(value) || length(value) != slope_count) {
          return(NULL)
        }
        c(threshold_names, as.character(value))
      })
    )
  }
  Filter(
    function(value) {
      length(value) == length(coefficient_names) &&
        !anyNA(value) &&
        !any(value == "") &&
        !anyDuplicated(value)
    },
    aliases
  )
}

# ORM covariance matrices are constructed in coefficient order, but penalized
# fits can lose dimnames and inline rms transforms can use model-matrix labels
# instead of the display labels in coef(). Normalize only matrices produced
# internally from this exact orm fit.
delta_normalize_orm_backend_matrix <- function(
  value,
  model,
  coefficient_names
) {
  if (methods::is(value, "Matrix")) {
    value <- as.matrix(value)
  }
  q <- length(coefficient_names)
  if (!is.matrix(value) || !identical(dim(value), c(q, q))) {
    return(value)
  }

  aliases <- delta_orm_backend_aliases(model, coefficient_names)
  normalize_axis <- function(axis_names) {
    if (is.null(axis_names)) {
      return(coefficient_names)
    }
    for (candidate in aliases) {
      index <- match(axis_names, candidate)
      if (!anyNA(index) && !anyDuplicated(index)) {
        return(coefficient_names[index])
      }
    }
    axis_names
  }

  rownames(value) <- normalize_axis(rownames(value))
  colnames(value) <- normalize_axis(colnames(value))
  value
}

# The case weights the model was fitted with (`mostm(weights = )`), or NULL.
# vglm fits store them as a one-column matrix, orm fits as a vector.
delta_fit_case_weights <- function(model) {
  fit <- sop_delta_backend_model(model)
  weights <- if (inherits(fit, "vglm")) {
    tryCatch(methods::slot(fit, "prior.weights"), error = function(e) NULL)
  } else {
    tryCatch(fit$weights, error = function(e) NULL)
  }
  if (is.null(weights) || length(weights) == 0L) {
    return(NULL)
  }
  as.numeric(weights)
}

# Unconditional variance has not been checked with case weights for any
# engine, so it is refused whenever a fitted row has a weight other than 1.
# This also covers the default `vcov = NULL` for averages.
delta_reject_weighted_unconditional <- function(model) {
  weights <- delta_fit_case_weights(model)
  if (is.null(weights) || all(is.finite(weights) & weights == 1)) {
    return(invisible(NULL))
  }

  mostr_abort(
    "Models fitted with case weights (`weights` in `mostm()`) do not support ",
    "unconditional variance, because its calculation has not been checked ",
    "with weights. Unconditional variance is the default for averages; pass ",
    "`vcov = \"conditional\"` to `inferences()` for conditional variance, ",
    "which accounts for coefficient estimation and treats the participants' ",
    "starting states and covariates as given."
  )
}

delta_reject_penalized_orm_unconditional <- function(model) {
  if (!orm_fit_is_penalized(sop_delta_backend_model(model))) {
    return(invisible(NULL))
  }

  mostr_abort(
    "Unconditional delta inference does not currently support penalized ",
    "orm likelihoods because the participant scores and sensitivity have not ",
    "been shown to incorporate the penalty consistently. Ordinary spline ",
    "transformations remain supported with `vcov = \"conditional\"`."
  )
}

# Resolve a complete raw-coefficient covariance, preferring an explicit matrix
# and otherwise using the backend's participant-cluster robust convention.
get_delta_cluster_vcov <- function(model, cluster = NULL, vcov = NULL) {
  delta_validate_full_po_model(model)
  beta <- sop_delta_raw_coef(model)

  if (!is.null(vcov)) {
    covariance <- delta_validate_named_matrix(
      vcov,
      names(beta),
      "vcov",
      positive_semidefinite = TRUE
    )
    return(list(
      vcov = covariance,
      metadata = list(
        source = "explicit",
        covariance = "user_supplied",
        backend = class(sop_delta_backend_model(model))[[1L]],
        type = NA_character_,
        cadjust = NA,
        adjustment_factor = NA_real_,
        bread_type = NA_character_,
        n_clusters = NA_integer_
      ),
      cluster_info = NULL
    ))
  }

  cluster_info <- resolve_delta_cluster(model, cluster = cluster)
  fit <- sop_delta_backend_model(model)
  is_mostm <- inherits(model, "mostm")
  stored_info <- if (is_mostm) model$vcov$info else NULL
  stored_vcov <- if (is_mostm) model$vcov$robust else NULL

  if (inherits(fit, "vglm")) {
    stored_cluster <- if (is_mostm) {
      stored_info$cluster
    } else if (inherits(model, "robcov_vglm")) {
      model$cluster
    } else {
      NULL
    }
    stored_var <- if (is_mostm) {
      stored_vcov
    } else if (inherits(model, "robcov_vglm")) {
      model$var
    } else {
      NULL
    }
    stored_cluster_matches <- !is.null(stored_cluster) &&
      identical(
        as.character(stored_cluster),
        as.character(cluster_info$cluster)
      )
    use_stored <- (is_mostm || inherits(model, "robcov_vglm")) &&
      is.null(cluster) &&
      !is.null(stored_var) &&
      stored_cluster_matches
    if (use_stored) {
      covariance <- delta_validate_named_matrix(
        stored_var,
        names(beta),
        "participant-cluster robust covariance",
        positive_semidefinite = TRUE
      )
      meta_src <- if (is_mostm) stored_info else model
      metadata <- delta_vglm_covariance_metadata(
        meta_src,
        "stored_robcov_vglm"
      )
    } else {
      meta_src <- if (is_mostm) {
        stored_info
      } else if (inherits(model, "robcov_vglm")) {
        model
      } else {
        NULL
      }
      robust <- robcov_vglm(
        fit,
        cluster = cluster_info$cluster,
        bread = meta_src$bread_type %||% "observed",
        type = meta_src$type %||% "HC0",
        cadjust = meta_src$cadjust %||% TRUE
      )
      covariance <- delta_validate_named_matrix(
        robust$var,
        names(beta),
        "participant-cluster robust covariance",
        positive_semidefinite = TRUE
      )
      metadata <- delta_vglm_covariance_metadata(
        robust,
        "computed_robcov_vglm"
      )
    }
  } else {
    stored_metadata <- if (is_mostm) {
      stored_info
    } else {
      orm_robust_metadata(model)
    }
    use_stored <- if (is_mostm) {
      stored_cluster_matches <- !is.null(stored_info$cluster) &&
        identical(
          as.character(stored_info$cluster),
          as.character(cluster_info$cluster)
        )
      identity_ok <- is.null(stored_info$covariance_identity) ||
        identical(stored_vcov, stored_info$covariance_identity)
      is.null(cluster) &&
        !is.null(stored_vcov) &&
        stored_cluster_matches &&
        identity_ok
    } else {
      is.null(cluster) &&
        orm_stored_covariance_valid(model, cluster_info$cluster)
    }
    if (use_stored) {
      backend_covariance <- delta_normalize_orm_backend_matrix(
        if (is_mostm) stored_vcov else model$var,
        fit,
        names(beta)
      )
      covariance <- delta_validate_named_matrix(
        backend_covariance,
        names(beta),
        "participant-cluster robust covariance",
        positive_semidefinite = TRUE
      )
      metadata <- list(
        source = "stored_markov_robcov_orm",
        covariance = "participant_cluster_robust",
        backend = "orm",
        type = stored_metadata$type,
        cadjust = stored_metadata$cadjust,
        adjustment_factor = stored_metadata$adjustment_factor,
        bread_type = stored_metadata$bread_type %||%
          stored_metadata$bread_convention,
        n_clusters = stored_metadata$n_clusters
      )
    } else {
      robust <- robcov_orm(
        fit,
        cluster = cluster_info$cluster,
        type = stored_metadata$type %||% "HC0",
        cadjust = stored_metadata$cadjust %||% TRUE
      )
      robust_var <- if (!is.null(robust$var)) robust$var else robust$robust
      robust_meta <- orm_robust_metadata(robust) %||% robust$info
      backend_covariance <- delta_normalize_orm_backend_matrix(
        robust_var,
        fit,
        names(beta)
      )
      covariance <- delta_validate_named_matrix(
        backend_covariance,
        names(beta),
        "participant-cluster robust covariance",
        positive_semidefinite = TRUE
      )
      metadata <- list(
        source = "computed_markov_robcov_orm",
        covariance = "participant_cluster_robust",
        backend = "orm",
        type = robust_meta$type,
        cadjust = robust_meta$cadjust,
        adjustment_factor = robust_meta$adjustment_factor,
        bread_type = robust_meta$bread_type %||%
          robust_meta$bread_convention,
        n_clusters = robust_meta$n_clusters
      )
    }
  }

  metadata$cluster_source <- cluster_info$metadata$source
  metadata$cluster_level <- "participant"
  list(
    vcov = covariance,
    metadata = metadata,
    cluster_info = cluster_info
  )
}

delta_validate_scores <- function(scores, coefficient_names, n_rows) {
  scores <- as.matrix(scores)
  if (
    !is.numeric(scores) ||
      !identical(dim(scores), c(n_rows, length(coefficient_names)))
  ) {
    mostr_abort(
      "Row score contributions must be a numeric [",
      n_rows,
      " x ",
      length(coefficient_names),
      "] matrix."
    )
  }
  score_names <- colnames(scores)
  if (
    is.null(score_names) ||
      anyNA(score_names) ||
      any(score_names == "") ||
      anyDuplicated(score_names) ||
      !setequal(score_names, coefficient_names)
  ) {
    mostr_abort(
      "Score columns must uniquely match the complete raw coefficient vector."
    )
  }
  scores <- scores[, coefficient_names, drop = FALSE]
  if (any(!is.finite(scores))) {
    mostr_abort("Row score contributions contain non-finite values.")
  }
  scores
}

# Aggregate raw likelihood scores by participant and construct inverse
# per-participant sensitivity for the stacked influence function.
get_delta_score_components <- function(model, cluster = NULL) {
  delta_validate_full_po_model(model)
  beta <- sop_delta_raw_coef(model)
  fit <- sop_delta_backend_model(model)
  delta_reject_weighted_unconditional(model)
  if (inherits(fit, "orm")) {
    delta_reject_penalized_orm_unconditional(fit)
  }
  cluster_info <- resolve_delta_cluster(model, cluster = cluster)
  n_rows <- cluster_info$metadata$n_rows

  stored_info <- if (inherits(model, "mostm")) model$vcov$info else NULL
  has_stored_sandwich <- !is.null(stored_info) &&
    is.matrix(stored_info$scores) &&
    is.matrix(stored_info$bread)

  if (has_stored_sandwich) {
    row_scores <- stored_info$scores
    bread <- if (inherits(fit, "orm")) {
      delta_normalize_orm_backend_matrix(
        stored_info$bread,
        fit,
        names(beta)
      )
    } else {
      stored_info$bread
    }
    bread_source <- if (inherits(fit, "vglm")) {
      paste0("robcov_vglm_", stored_info$bread_type %||% "observed")
    } else {
      "rms_inverse_total_information"
    }
    component_metadata <- list(
      bread_source = bread_source,
      backend_hc_type_ignored = stored_info$type %||% NA_character_,
      backend_cadjust_ignored = stored_info$cadjust %||% NA
    )
  } else if (inherits(model, "robcov_vglm")) {
    row_scores <- model$scores
    bread <- model$bread
    component_metadata <- list(
      bread_source = paste0("robcov_vglm_", model$bread_type %||% "observed"),
      backend_hc_type_ignored = model$type %||% NA_character_,
      backend_cadjust_ignored = model$cadjust %||% NA
    )
  } else if (inherits(fit, "vglm")) {
    row_scores <- compute_scores_vglm(fit)
    bread <- compute_observed_bread_vglm(fit)$bread
    component_metadata <- list(
      bread_source = "vglm_observed_information",
      backend_hc_type_ignored = NA_character_,
      backend_cadjust_ignored = NA
    )
  } else {
    row_scores <- compute_scores_orm(fit)
    bread <- delta_normalize_orm_backend_matrix(
      orm_model_bread(fit)$bread,
      fit,
      names(beta)
    )
    component_metadata <- list(
      bread_source = "rms_inverse_total_information",
      backend_hc_type_ignored = NA_character_,
      backend_cadjust_ignored = NA
    )
  }

  row_scores <- delta_validate_scores(row_scores, names(beta), n_rows)
  bread <- delta_validate_named_matrix(
    bread,
    names(beta),
    "model-based bread",
    positive_definite = TRUE
  )

  cluster_character <- as.character(cluster_info$cluster)
  cluster_factor <- factor(cluster_character, levels = cluster_info$ids)
  scores <- rowsum(row_scores, cluster_factor, reorder = FALSE)
  scores <- as.matrix(scores)
  rownames(scores) <- cluster_info$ids
  colnames(scores) <- names(beta)

  n <- nrow(scores)
  Ainv <- n * bread
  dimnames(Ainv) <- list(names(beta), names(beta))

  component_metadata$cluster_source <- cluster_info$metadata$source
  component_metadata$n_participants <- n
  list(
    ids = cluster_info$ids,
    scores = scores,
    Ainv = Ainv,
    n = n,
    metadata = component_metadata
  )
}

# Combine centered profile functionals and fitted-coefficient influence for the
# fitted-cohort unconditional target.
# `individual_values` is [participant, cell], `average_jacobian` [cell,
# coefficient] with the cells in the same order, `profile_ids` the participant of
# each row of `individual_values`, and `score_components` the result of
# `get_delta_score_components()`. The callers build all four, so their shapes
# and names are not checked again here.
delta_stacked_influence <- function(
  individual_values,
  average_jacobian,
  profile_ids,
  score_components
) {
  values <- as.matrix(individual_values)
  n <- nrow(values)
  # The variance below is a sample covariance over participants, which needs at
  # least two of them.
  if (n < 2L) {
    mostr_abort(
      "Stacked unconditional inference requires at least two profiles."
    )
  }

  # Each participant's row of values is added to that participant's scores, so both
  # must hold the same participants. A participant in only one of them would need a
  # made-up row in the other.
  profile_ids <- as.character(profile_ids)
  score_ids <- as.character(score_components$ids)
  unmatched_scores <- setdiff(score_ids, profile_ids)
  unmatched_profiles <- setdiff(profile_ids, score_ids)
  if (length(unmatched_scores)) {
    mostr_abort(
      "Likelihood-score participants are absent from the target profiles: ",
      paste(utils::head(unmatched_scores, 5L), collapse = ", "),
      if (length(unmatched_scores) > 5L) " ..." else "",
      ". Fitted-cohort unconditional inference requires every score participant to ",
      "appear exactly once in `profile_ids`."
    )
  }
  if (length(unmatched_profiles)) {
    mostr_abort(
      "Target-profile participants have no usable likelihood transition: ",
      paste(utils::head(unmatched_profiles, 5L), collapse = ", "),
      if (length(unmatched_profiles) > 5L) " ..." else "",
      ". Unconditional inference includes only fitted participants and does not ",
      "insert zero participant-score rows."
    )
  }

  # Scores in the participant order of the profiles; Jacobian and inverse
  # information in the coefficient order of the scores.
  scores <- as.matrix(score_components$scores)
  coefficient_names <- colnames(scores)
  aligned_scores <- scores[match(profile_ids, score_ids), , drop = FALSE]
  G <- as.matrix(average_jacobian)[, coefficient_names, drop = FALSE]
  Ainv <- score_components$Ainv[
    coefficient_names,
    coefficient_names,
    drop = FALSE
  ]

  estimate <- colMeans(values)
  profile_component <- sweep(values, 2L, estimate, "-")
  coefficient_influence <- aligned_scores %*% t(Ainv) %*% t(G)
  influence <- profile_component + coefficient_influence
  dimnames(influence) <- list(profile_ids, colnames(values))

  # Each estimate is an average over the n participants, so its variance is the
  # variance of the participants' influence values divided by n. The sample variance
  # divides by n - 1, as cov() does, which gives the same n / (n - 1) factor as
  # the default conditional variance (HC0 with `cadjust = TRUE`);
  # test-sops-delta-unconditional-identity.R relies on this. With
  # `cadjust = FALSE` only the conditional variance loses the factor. Centring
  # at the column means is harmless: summed scores are 0 at the fit (vglm stops
  # early, but that moves standard errors by less than 1e-11).
  #
  # Only the column variances are computed here. The full covariance has one
  # row and column per cell, so vcov() builds it on request from `influence`,
  # under the `mostr.delta_max_bytes` limit.
  centered_influence <- sweep(influence, 2L, colMeans(influence), "-")
  variance <- colSums(centered_influence^2) / (n - 1) / n

  list(
    influence = influence,
    std.error = sqrt(pmax(variance, 0)),
    metadata = c(
      list(
        source = "stacked_participant_influence",
        covariance_source = "stacked_participant_influence",
        target = "unconditional",
        cohort = "fitted_participants_with_starting_profiles",
        covariance_convention = "sample_covariance_of_influence_divided_by_n",
        finite_sample_method = "participant_level_sample_covariance",
        finite_sample_factor = n / (n - 1),
        n_participants = n,
        n_score_clusters = score_components$n
      ),
      score_components$metadata %||% list()
    )
  )
}
