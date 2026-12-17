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
  # Bootstrap refits use only the coefficients (`mostm()` skips stored
  # starting profiles and robust covariance), so rebuilding the rms model
  # frame to align `fit_data` is unnecessary work.
  if (markov_refit_coefficients_only()) {
    return(list(fit = fit, fit_data = NULL))
  }

  yde_formula <- if (!is.null(setup$dots$yde)) {
    eval(setup$dots$yde, setup$eval_env)
  }
  fit_frame <- markov_rms_model_frame(
    formula,
    data,
    setup$dots,
    subset = subset_rows,
    weight_column = setup$prior_weight_column,
    eval_env = setup$eval_env,
    secondary_formula = yde_formula
  )
  list(fit = fit, fit_data = markov_align_model_data(data, fit_frame))
}

engine_robcov_orm <- function(fit, cluster, type, cadjust) {
  comp <- robcov_orm_components(
    fit,
    cluster = cluster,
    type = type,
    cadjust = cadjust,
    compute_influence = FALSE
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

orm_yde_col_prefix <- function() {
  ".yde::"
}

orm_has_yde <- function(model) {
  if (inherits(model, "mostm")) {
    model <- model$fit
  }
  isTRUE((model$qyde %||% 0L) > 0L)
}

orm_has_censored_outcome <- function(model) {
  if (inherits(model, "mostm")) {
    model <- model$fit
  }
  sum(model$Ncens1 %||% 0L, na.rm = TRUE) > 0L ||
    is.matrix(model$y) ||
    inherits(model$y, "Ocens")
}

# Return the M x m cut-point basis matrix H = ytransmat[-1, , drop = FALSE] for
# an `orm` or `borm` fit with Y-dependent effects (`yde`/`ytrans`). Strips any
# S3 class (e.g. `rms`) before row subsetting and coerces vectors to 1-column
# numeric matrices. Works whether `ytransmat` is stored (`orm`) or must be
# evaluated from `ytrans(yunique)` (`borm`).
orm_ytrans_cut_matrix <- function(model) {
  if (inherits(model, "mostm")) {
    model <- model$fit
  }
  ytransmat <- model$ytransmat
  if (is.null(ytransmat)) {
    yunique <- model$yunique
    if (is.null(yunique) || length(yunique) < 2L) {
      mostr_abort(
        "Cannot compute Y-dependent effects: fitted model lacks `yunique`."
      )
    }
    ytrans <- model$ytrans
    if (identical(ytrans, "all")) {
      k_levels <- length(yunique)
      if (k_levels < 3L) {
        mostr_abort(
          "`ytrans = \"all\"` requires at least 3 distinct outcome levels."
        )
      }
      ytransmat <- matrix(0, nrow = k_levels, ncol = k_levels - 2L)
      ytransmat[cbind(3L:k_levels, seq_len(k_levels - 2L))] <- 1
      colnames(ytransmat) <- as.character(yunique[3L:k_levels])
    } else {
      if (is.character(ytrans)) {
        eval_env <- new.env(parent = asNamespace("rms"))
        ytrans <- eval(
          parse(text = paste(ytrans, collapse = "\n")),
          envir = eval_env
        )
      }
      if (!is.function(ytrans)) {
        mostr_abort(
          "Cannot compute Y-dependent effects: fitted model lacks `ytransmat` ",
          "and a callable `ytrans` function."
        )
      }
      ytransmat <- ytrans(yunique)
    }
  }
  oldClass(ytransmat) <- NULL
  if (!is.matrix(ytransmat)) {
    ytransmat <- matrix(as.numeric(ytransmat), ncol = 1L)
  }
  if (nrow(ytransmat) < 2L || ncol(ytransmat) < 1L) {
    mostr_abort(
      "Y-dependent effect transformation matrix must have at least 2 rows and ",
      "1 column."
    )
  }
  H <- ytransmat[-1L, , drop = FALSE]
  H <- matrix(
    as.numeric(H),
    nrow = nrow(H),
    ncol = ncol(H),
    dimnames = dimnames(H)
  )
  if (
    !is.null(model$non.slopes) &&
      length(model$non.slopes) == 1L &&
      nrow(H) != as.integer(model$non.slopes)
  ) {
    mostr_abort(
      "Y-dependent effect transformation matrix has ",
      nrow(H),
      " cut-point rows, expected ",
      as.integer(model$non.slopes),
      "."
    )
  }
  if (any(!is.finite(H))) {
    mostr_abort(
      "Y-dependent effect transformation matrix contains non-finite values."
    )
  }
  H
}

validate_markov_model_orm <- function(model) {
  if (orm_has_random_effects(model)) {
    stop_unsupported_orm_random_effects()
  }
  if (orm_has_censored_outcome(model)) {
    mostr_abort(
      "Censored outcomes (`Ocens()`) are not supported for Markov state ",
      "occupancy probabilities because discrete-time transitions require ",
      "observed outcome states."
    )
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

coerce_rms_design_factors <- function(design, newdata, engine = "orm") {
  categorical <- design$name[design$assume.code %in% c(5L, 8L)]
  fitted_levels <- lapply(
    stats::setNames(nm = categorical),
    function(nm) as.character(design$parms[[nm]])
  )
  factors_with_fitted_levels(newdata, fitted_levels, engine)
}

coerce_orm_factors <- function(model, newdata) {
  if (inherits(model, "mostm_orm")) {
    model <- model$fit
  }
  coerce_rms_design_factors(model$Design, newdata, "orm")
}

# Build the n x q Y-dependent effect design matrix Z using the stored
# `zDesign` metadata and `zsformula` via `options(Design.attr = model$zDesign)`,
# preserving spline knots and factor levels on single-visit prediction slices.
orm_z_design_matrix <- function(model, newdata) {
  if (inherits(model, "mostm")) {
    model <- model$fit
  }
  if (!orm_has_yde(model)) {
    return(matrix(numeric(0), nrow = nrow(newdata), ncol = 0L))
  }
  zdesign <- model$zDesign
  zsformula <- model$zsformula
  if (is.null(zdesign) || is.null(zsformula)) {
    mostr_abort(
      "Fast Y-dependent effect prediction requires stored `zDesign` and ",
      "`zsformula` metadata."
    )
  }

  engine <- if (inherits(model, "borm")) "borm" else "orm"
  newdata <- coerce_rms_design_factors(zdesign, newdata, engine = engine)

  oldopts <- options(
    contrasts = c(factor = "contr.treatment", ordered = "contr.treatment"),
    Design.attr = zdesign
  )
  on.exit(
    {
      options(contrasts = oldopts$contrasts)
      options(Design.attr = oldopts$Design.attr)
    },
    add = TRUE
  )

  formulano <- add_rms_formula_helpers(zsformula)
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
  Z <- stats::model.matrix(Terms_ns, mf)[, -1L, drop = FALSE]

  expected_cols <- zdesign$colnames
  if (length(expected_cols) != ncol(Z)) {
    mostr_abort(
      "Could not reconstruct the Y-dependent effect design matrix. Expected ",
      length(expected_cols),
      " columns, got ",
      ncol(Z),
      "."
    )
  }
  colnames(Z) <- expected_cols
  Z
}

model_design_matrix.orm <- function(
  model,
  newdata,
  include_intercept = FALSE,
  include_yde = include_intercept,
  ...
) {
  if (is.null(model$Design) || is.null(model$sformula)) {
    mostr_abort(
      "Fast orm prediction requires a model fitted by rms::orm() with ",
      "stored Design metadata."
    )
  }

  design <- model$Design
  newdata_x <- coerce_orm_factors(model, newdata)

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

  mf <- stats::model.frame(Terms, newdata_x, na.action = stats::na.pass)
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

  if (isTRUE(include_yde) && orm_has_yde(model)) {
    Z <- orm_z_design_matrix(model, newdata)
    colnames(Z) <- paste0(orm_yde_col_prefix(), colnames(Z))
    X <- cbind(X, Z)
  }

  X
}

# Build one rms design block (main or `yde`) along with its `Terms` object and
# per-column `assign` indices (excluding the intercept column).
rms_design_block_with_terms <- function(design, sformula, newdata, engine) {
  expected_cols <- design$colnames
  formulano <- add_rms_formula_helpers(sformula)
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

  if (length(expected_cols) == 0L) {
    return(list(
      X = matrix(
        numeric(0),
        nrow = nrow(newdata),
        ncol = 0L,
        dimnames = list(rownames(newdata), character(0))
      ),
      assign = integer(0),
      terms = Terms_ns
    ))
  }

  newdata_c <- coerce_rms_design_factors(design, newdata, engine = engine)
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

  mf <- stats::model.frame(Terms, newdata_c, na.action = stats::na.pass)
  mm <- stats::model.matrix(Terms_ns, mf)
  assign_raw <- attr(mm, "assign")
  X <- mm[, -1L, drop = FALSE]
  assign_vec <- if (length(assign_raw) == ncol(mm)) {
    as.integer(assign_raw[-1L])
  } else {
    NULL
  }

  if (length(expected_cols) != ncol(X)) {
    mostr_abort(
      "Could not reconstruct the `",
      engine,
      "` design matrix. Expected ",
      length(expected_cols),
      " columns, got ",
      ncol(X),
      "."
    )
  }
  colnames(X) <- expected_cols
  list(X = X, assign = assign_vec, terms = Terms_ns)
}

# Combine main-formula and optional `yde`-formula `terms` + `assign` metadata
# into one unified `factors` matrix so split-design classification treats both
# blocks uniformly.
combine_rms_design_terms <- function(
  terms_x,
  assign_x,
  terms_z = NULL,
  assign_z = NULL,
  has_intercept = TRUE
) {
  if (is.null(assign_x)) {
    return(NULL)
  }
  if (is.null(terms_z)) {
    return(list(
      terms = terms_x,
      assign = c(if (isTRUE(has_intercept)) 0L, as.integer(assign_x))
    ))
  }
  if (is.null(assign_z)) {
    return(NULL)
  }

  factors_x <- attr(terms_x, "factors")
  factors_z <- attr(terms_z, "factors")
  nx <- if (is.matrix(factors_x)) ncol(factors_x) else 0L
  nz <- if (is.matrix(factors_z)) ncol(factors_z) else 0L
  rn_x <- if (is.matrix(factors_x)) rownames(factors_x) else character()
  rn_z <- if (is.matrix(factors_z)) rownames(factors_z) else character()
  all_rn <- unique(c(rn_x, rn_z))
  cn_x <- if (is.matrix(factors_x)) colnames(factors_x) else character()
  cn_z <- if (is.matrix(factors_z)) {
    paste0(orm_yde_col_prefix(), colnames(factors_z))
  } else {
    character()
  }

  combined_factors <- matrix(
    0L,
    nrow = length(all_rn),
    ncol = nx + nz,
    dimnames = list(all_rn, c(cn_x, cn_z))
  )
  if (nx > 0L) {
    combined_factors[rn_x, seq_len(nx)] <- factors_x
  }
  if (nz > 0L) {
    combined_factors[rn_z, nx + seq_len(nz)] <- factors_z
  }

  terms_out <- terms_x
  attr(terms_out, "factors") <- combined_factors
  assign_out <- c(
    if (isTRUE(has_intercept)) 0L,
    as.integer(assign_x),
    as.integer(assign_z) + nx
  )
  list(terms = terms_out, assign = assign_out)
}

orm_design_with_terms <- function(
  model,
  newdata,
  include_intercept = TRUE,
  include_yde = include_intercept
) {
  if (inherits(model, "mostm")) {
    model <- model$fit
  }
  if (is.null(model$Design) || is.null(model$sformula)) {
    return(NULL)
  }
  has_yde <- isTRUE(include_yde) && orm_has_yde(model)
  if (has_yde && (is.null(model$zDesign) || is.null(model$zsformula))) {
    return(NULL)
  }

  main <- rms_design_block_with_terms(
    design = model$Design,
    sformula = model$sformula,
    newdata = newdata,
    engine = "orm"
  )
  X <- main$X
  if (isTRUE(include_intercept)) {
    X <- cbind("(Intercept)" = 1, X)
  }

  if (has_yde) {
    yde <- rms_design_block_with_terms(
      design = model$zDesign,
      sformula = model$zsformula,
      newdata = newdata,
      engine = "orm"
    )
    Z <- yde$X
    colnames(Z) <- paste0(orm_yde_col_prefix(), colnames(Z))
    npo_cols <- if (ncol(Z) > 0L) {
      seq.int(ncol(X) + 1L, ncol(X) + ncol(Z))
    } else {
      integer(0)
    }
    X <- cbind(X, Z)
    combined <- combine_rms_design_terms(
      terms_x = main$terms,
      assign_x = main$assign,
      terms_z = yde$terms,
      assign_z = yde$assign,
      has_intercept = include_intercept
    )
  } else {
    npo_cols <- integer(0)
    combined <- combine_rms_design_terms(
      terms_x = main$terms,
      assign_x = main$assign,
      has_intercept = include_intercept
    )
  }

  if (is.null(combined) || length(combined$assign) != ncol(X)) {
    return(NULL)
  }
  list(
    X = X,
    assign = combined$assign,
    terms = combined$terms,
    npo_cols = as.integer(npo_cols)
  )
}

model_gamma_matrix.orm <- function(model, beta = NULL) {
  coef_fit <- stats::coef(model)
  if (is.null(beta)) {
    beta <- coef_fit
  }

  if (is.null(model$non.slopes) || length(model$non.slopes) != 1L) {
    mostr_abort("Cannot determine the number of orm threshold coefficients.")
  }

  M <- as.integer(model$non.slopes)
  if (length(beta) < M) {
    mostr_abort(
      "Coefficient vector is shorter than the number of orm thresholds."
    )
  }

  if (length(beta) != length(coef_fit)) {
    mostr_abort(
      "Length of beta (",
      length(beta),
      ") does not match number of model coefficients (",
      length(coef_fit),
      ")."
    )
  }

  if (!is.null(names(coef_fit))) {
    names(beta) <- names(coef_fit)
  }

  intercepts <- beta[seq_len(M)]
  if (!orm_has_yde(model)) {
    slopes <- beta[-seq_len(M)]
    slope_names <- names(coef_fit)[-seq_len(M)]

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
    return(Gamma)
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

  beta_x <- if (p_x > 0L) beta[M + seq_len(p_x)] else numeric(0)
  x_names <- if (p_x > 0L) names(coef_fit)[M + seq_len(p_x)] else character(0)
  tau <- beta[M + p_x + seq_len(qm)]
  # rms::orm.fit stores tau column-major over columns of H: outer(zname, ytransname).
  Tau <- matrix(tau, nrow = q, ncol = m_yde)
  Gamma_z <- H %*% t(Tau)
  z_colnames <- model$zDesign$colnames %||% colnames(model$z)
  if (is.null(z_colnames) || length(z_colnames) != q) {
    z_colnames <- paste0("Z[", seq_len(q), "]")
  }
  colnames(Gamma_z) <- paste0(orm_yde_col_prefix(), z_colnames)

  Gamma_x <- if (p_x > 0L) {
    matrix(
      rep(beta_x, each = M),
      nrow = M,
      ncol = p_x,
      dimnames = list(paste0("eta", seq_len(M)), x_names)
    )
  } else {
    matrix(numeric(0), nrow = M, ncol = 0L)
  }

  Gamma <- cbind("(Intercept)" = intercepts, Gamma_x, Gamma_z)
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
  for (design in list(
    tryCatch(model$Design, error = function(e) NULL),
    tryCatch(model$zDesign, error = function(e) NULL)
  )) {
    if (is.null(design)) {
      next
    }
    # rms keeps other settings in `parms` too, such as the knots of
    # rcs(yprev, 4), which are not levels. Only categorical terms (the codes
    # that coerce_orm_factors() turns into factors) have levels.
    categorical <- design$name[design$assume.code %in% c(5L, 8L)]
    if (varname %in% categorical && !is.null(design$parms[[varname]])) {
      return(as.character(design$parms[[varname]]))
    }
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
