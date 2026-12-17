# VGLM (VGAM::vglm / robcov_vglm) engine implementation.

# Fit the vglm engine of mostm(). The model is built as in VGAM::vglm(), with
# two differences. A `constraints` list may name single columns of an inline
# registered rms basis term such as `rcs(time, 4)` or `lsp(time, 5)`
# (`"rcs(time, 4)time'"`), so each basis column can have its own constraint
# matrix in a partial proportional odds model; the fit then gives VGAM one
# assignment per basis column. Otherwise the fit uses VGAM's usual per-term
# assignment, because VGAM matches `parallel` formulas and `constraints` names
# against the assignment names, and a per-column assignment would silently
# ignore `parallel = FALSE ~ rcs(time, 4)` (#42). For the same reason a
# `parallel` formula naming a basis term whose single columns `constraints`
# names is refused rather than ignored. The returned fit always
# carries the per-column assignment, so prediction code sees the same object
# either way. The rms helpers `rcs()`, `lsp()`, and `%ia%` are available to
# the formula without `library(rms)`, so `time %ia% yprev` works as in rms.
#
# `setup` holds the arguments that mostm() has already resolved; the other
# formals are the VGAM::vglm() arguments a user may pass through mostm().
# `form2` and `xij` are refused by mostm() before this function runs (see
# mostm_check_vglm_xij()), so the fit never has the extra `Xm2` design.
# `na.action` stays a formal although `setup$dots` supplies it to the model
# frame: as a formal it is kept out of `...`, which goes on to
# VGAM::vglm.control() and VGAM::vglm.fit().
mostm_fit_vglm <- function(
  setup,
  family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
  na.action,
  etastart = NULL,
  mustart = NULL,
  coefstart = NULL,
  control = VGAM::vglm.control(...),
  model = FALSE,
  contrasts = NULL,
  constraints = NULL,
  extra = list(),
  qr.arg = TRUE,
  smart = TRUE,
  ...
) {
  data <- setup$data
  subset_rows <- setup$subset_rows
  function.name <- "vglm"

  formula <- add_rms_formula_helpers(setup$formula)

  setup_smart <- utils::getFromNamespace("setup.smart", "VGAM")
  get_smart_prediction <- utils::getFromNamespace(
    "get.smart.prediction",
    "VGAM"
  )
  wrapup_smart <- utils::getFromNamespace("wrapup.smart", "VGAM")
  eval_vcontrol <- make_vgam_vcontrol_eval()
  get_xlevels <- utils::getFromNamespace(".getXlevels", "stats")

  smart_open <- FALSE
  if (smart) {
    setup_smart("write")
    smart_open <- TRUE
    on.exit(
      {
        if (smart_open) {
          wrapup_smart()
        }
      },
      add = TRUE
    )
  }

  # The row selection and weights were evaluated by mostm(). `na.action`,
  # `etastart`, and `mustart` are added to the model frame as in VGAM::vglm().
  mf <- list(quote(stats::model.frame), formula = formula, data = data)
  if (!is.null(subset_rows)) {
    mf$subset <- subset_rows
  }
  if (!is.null(setup$prior_weight_column)) {
    mf$weights <- as.name(setup$prior_weight_column)
  }
  for (nm in c("na.action", "etastart", "mustart")) {
    if (!is.null(setup$dots[[nm]])) {
      mf[[nm]] <- setup$dots[[nm]]
    }
  }
  mf$drop.unused.levels <- TRUE
  mf <- eval(as.call(mf), setup$eval_env)
  fit_data <- markov_align_model_data(data, mf)

  # Take the starting values from the model frame, as stats::glm() does, so
  # that they keep only the rows left after `subset` and `na.action`. Passing
  # the supplied values on unchanged would give them more rows than the fit.
  # Without `etastart` or `mustart` the frame has no such column and both stay
  # `NULL`.
  etastart <- stats::model.extract(mf, "etastart")
  mustart <- stats::model.extract(mf, "mustart")

  mt <- attr(mf, "terms")
  if (terms_has_offset(mt) || !is.null(stats::model.offset(mf))) {
    stop_unsupported_offset()
  }

  xlev <- get_xlevels(mt, mf)
  y <- stats::model.response(mf, "any")
  x <- if (!stats::is.empty.model(mt)) {
    stats::model.matrix(mt, mf, contrasts)
  } else {
    matrix(, NROW(y), 0)
  }

  # VGAM's cm.VGAM() and process.constraints() match the term labels of a
  # `parallel` formula and the names of a `constraints` list against
  # names(attr(x, "assign")). With one entry per basis column,
  # `parallel = FALSE ~ rcs(time, 4)` matches nothing and silently fits a
  # proportional odds spline, and a `constraints` list naming the whole term
  # fails with "'constraints' is half-pie" (#42). So the fit uses VGAM's usual
  # per-term assignment unless `constraints` names a single basis column, which
  # only the split assignment can express.
  split_assign <- split_rms_basis_assign(x, mt)
  constraints_name_basis_columns <- is.list(constraints) &&
    any(names(constraints) %in% split_assign$basis_columns)
  attr(x, "assign") <- if (constraints_name_basis_columns) {
    split_assign$assign
  } else {
    split_assign$term_assign
  }
  attr(x, "orig.assign.lm") <- split_assign$orig_assign

  offset <- 0

  w <- stats::model.weights(mf)
  if (!length(w)) {
    w <- rep_len(1, nrow(mf))
  } else if (NCOL(w) == 1 && any(w < 0)) {
    mostr_abort("negative weights not allowed")
  }

  if (is.character(family)) {
    family <- get(family, envir = asNamespace("VGAM"), inherits = TRUE)
  }
  if (is.function(family)) {
    family <- family()
  }
  if (!inherits(family, "vglmff")) {
    mostr_abort("'family = ", family, "' is not a VGAM family function")
  }
  # VGAM's cm.VGAM() would match a `parallel` formula's basis term against the
  # per-column names, find nothing, and silently replace or keep the user's
  # column matrices against the formula's intent (#42).
  if (constraints_name_basis_columns) {
    named <- intersect(
      vglm_family_parallel_term_labels(family),
      split_assign$basis_terms
    )
    if (length(named)) {
      terms_text <- paste0("`", named, "`", collapse = ", ")
      mostr_abort(
        "`constraints` names single columns of the basis ",
        if (length(named) == 1L) "term " else "terms ",
        terms_text,
        ", and the family's `parallel` formula also names ",
        if (length(named) == 1L) "this term" else "these terms",
        ". A `parallel` formula treats a basis term as a whole, so it cannot be ",
        "combined with constraint matrices for its single columns. Give every ",
        "column of ",
        terms_text,
        " its constraint matrix in `constraints`, and use `parallel = FALSE` or a ",
        "`parallel` formula that does not name ",
        if (length(named) == 1L) "the term." else "these terms."
      )
    }
  }

  control <- eval_vcontrol(control, family, function.name, ...)
  if (length(methods::slot(family, "first"))) {
    eval(methods::slot(family, "first"))
  }

  fit <- VGAM::vglm.fit(
    x = x,
    y = y,
    w = w,
    offset = offset,
    etastart = etastart,
    mustart = mustart,
    coefstart = coefstart,
    family = family,
    control = control,
    constraints = constraints,
    extra = extra,
    qr.arg = qr.arg,
    Terms = mt,
    function.name = function.name,
    ...
  )

  # The returned fit carries the split assignment whichever one the fit used,
  # so `@assign`, `@x`, `@misc$orig.assign` and
  # VGAM::constraints(type = "term") list one entry per basis column. This is
  # safe because `fit$constraints` already holds one matrix per column of `x`,
  # and SOP prediction rebuilds the linear predictor from those matrices.
  attr(fit$x, "assign") <- split_assign$assign
  fit$misc$orig.assign <- split_assign$assign

  fit$misc$dataname <- setup$data_name
  if (smart) {
    fit$smart.prediction <- get_smart_prediction()
    wrapup_smart()
    smart_open <- FALSE
  }

  # mostm() replaces this call with its own.
  answer <- methods::new(
    Class = "vglm",
    assign = split_assign$assign,
    call = match.call(),
    coefficients = fit$coefficients,
    constraints = fit$constraints,
    criterion = fit$crit.list,
    df.residual = fit$df.residual,
    df.total = fit$df.total,
    dispersion = 1,
    effects = fit$effects,
    family = fit$family,
    misc = fit$misc,
    model = if (model) mf else data.frame(),
    R = fit$R,
    rank = fit$rank,
    residuals = as.matrix(fit$residuals),
    ResSS = fit$ResSS,
    smart.prediction = as.list(fit$smart.prediction),
    terms = list(terms = mt)
  )

  if (!smart) {
    answer@smart.prediction <- list(smart.arg = FALSE)
  }
  if (qr.arg) {
    class(fit$qr) <- "list"
    methods::slot(answer, "qr") <- fit$qr
  }
  if (length(attr(x, "contrasts"))) {
    methods::slot(answer, "contrasts") <- attr(x, "contrasts")
  }
  if (length(fit$fitted.values)) {
    methods::slot(answer, "fitted.values") <- as.matrix(fit$fitted.values)
  }
  methods::slot(answer, "na.action") <- if (
    length(aaa <- attr(mf, "na.action"))
  ) {
    list(aaa)
  } else {
    list()
  }
  methods::slot(answer, "offset") <- as.matrix(offset)
  if (length(fit$weights)) {
    methods::slot(answer, "weights") <- as.matrix(fit$weights)
  }
  methods::slot(answer, "x") <- fit$x
  answer@misc$formula <- formula
  if (length(xlev)) {
    methods::slot(answer, "xlevels") <- xlev
  }
  methods::slot(answer, "y") <- as.matrix(fit$y)
  methods::slot(answer, "control") <- fit$control
  methods::slot(answer, "extra") <- if (length(fit$extra)) {
    if (is.list(fit$extra)) {
      fit$extra
    } else {
      warning("'extra' is not a list, therefore placing 'extra' into a list")
      list(fit$extra)
    }
  } else {
    list()
  }
  methods::slot(answer, "iter") <- fit$iter
  methods::slot(answer, "post") <- fit$post
  fit$predictors <- as.matrix(fit$predictors)
  if (length(fit$misc$predictors.names) == ncol(fit$predictors)) {
    dimnames(fit$predictors) <- list(
      dimnames(fit$predictors)[[1]],
      fit$misc$predictors.names
    )
  }
  methods::slot(answer, "predictors") <- fit$predictors
  if (length(fit$prior.weights)) {
    methods::slot(answer, "prior.weights") <- as.matrix(fit$prior.weights)
  }

  attr(answer, "markov_vglm") <- TRUE
  attr(answer, "markov_split_assign") <- split_assign$has_basis

  list(fit = answer, fit_data = fit_data)
}

engine_robcov_vglm <- function(fit, cluster, type, cadjust) {
  rob <- robcov_vglm(
    fit,
    cluster = cluster,
    type = type,
    cadjust = cadjust,
    compute_influence = FALSE
  )
  list(
    robust = rob$var,
    model = rob$original_vcov,
    info = list(
      type = rob$type,
      cadjust = rob$cadjust,
      adjustment_factor = rob$adjustment_factor,
      bread = rob$bread,
      bread_type = rob$bread_type,
      scores = rob$scores,
      influence_beta_obs = rob$influence_beta_obs,
      meat = rob$meat,
      cluster = rob$cluster,
      n = rob$n,
      n_clusters = rob$n_clusters,
      bread_diagnostics = rob$bread_diagnostics,
      convergence = rob$convergence
    )
  )
}

validate_markov_model_vglm <- function(model) {
  fam <- model@family

  if (!grepl("cumulative", fam@vfamily[1], ignore.case = TRUE)) {
    mostr_abort(
      "For vglm models, only the cumulative family is supported.\n",
      "Current family: ",
      fam@vfamily[1],
      "\n",
      "Please refit your model with: family = cumulative(reverse = TRUE, ...)"
    )
  }

  link <- unique(as.character(model@misc$link))
  if (length(link) != 1L || !identical(tolower(link), "logitlink")) {
    stop_unsupported_markov_link(link)
  }

  # Read the reverse coding from the fitted family object. Its `infos`
  # function reports the value used at fit time, however the family was
  # supplied (inline call, local variable, or family object).
  reverse_param <- vglm_family_reverse(fam)

  # Reject fits whose reverse coding cannot be verified.
  if (is.null(reverse_param)) {
    mostr_abort(
      "Cannot determine 'reverse' parameter from the fitted vglm family.\n",
      "For safety, please refit with: family = cumulative(reverse = TRUE, ...)"
    )
  }

  if (!isTRUE(reverse_param)) {
    mostr_abort(
      "For vglm models, the cumulative family must use reverse = TRUE.\n",
      "Current setting: reverse = ",
      reverse_param,
      "\n",
      "Please refit your model with: family = cumulative(reverse = TRUE, ...)"
    )
  }

  invisible(NULL)
}

# Return the `reverse` setting of a fitted VGAM family, or NULL when the
# family does not report it as one non-missing logical value.
vglm_family_reverse <- function(family) {
  infos <- tryCatch(methods::slot(family, "infos"), error = function(e) NULL)
  if (!is.function(infos)) {
    return(NULL)
  }
  reverse <- tryCatch(infos()$reverse, error = function(e) NULL)
  if (!is.logical(reverse) || length(reverse) != 1L || is.na(reverse)) {
    return(NULL)
  }
  reverse
}

# Returns two VGAM assignments of the columns of `x`: `term_assign`, one entry
# per model term as VGAM::vglm() builds it, and `assign`, where each inline rms
# basis term is replaced by one entry per generated column, named by the column
# (`"rms::rcs(time, 4)time'"`). `basis_columns` lists the names that only the
# split assignment has, which is how mostm_fit_vglm() recognises a
# `constraints` list that names single basis columns.
split_rms_basis_assign <- function(x, terms) {
  attrassigndefault <- utils::getFromNamespace("attrassigndefault", "VGAM")
  orig_assign <- attr(x, "assign")
  term_assign <- attrassigndefault(x, terms)
  assign <- term_assign

  basis_terms <- names(assign)[vapply(
    names(assign),
    function(term) length(rms_basis_handlers_for_term(term)) > 0L,
    logical(1)
  )]

  for (term in basis_terms) {
    cols <- assign[[term]]
    pos <- match(term, names(assign))
    assign[term] <- NULL
    split_cols <- stats::setNames(as.list(cols), colnames(x)[cols])
    assign <- append(assign, split_cols, after = pos - 1)
  }

  list(
    assign = assign,
    term_assign = term_assign,
    basis_terms = basis_terms,
    basis_columns = setdiff(names(assign), names(term_assign)),
    orig_assign = orig_assign,
    has_basis = length(basis_terms) > 0L
  )
}

# Term labels of the `parallel` formulas in a VGAM family. Families such as
# VGAM::cumulative() substitute their `parallel` argument into the
# `cm.VGAM(..., bool = <parallel>)` calls of the family's `constraints` slot,
# either as a formula object or as an unevaluated `~` call. The walk collects
# the labels of every formula it finds there; a logical `parallel` adds none.
vglm_family_parallel_term_labels <- function(family) {
  walk <- function(node) {
    if (inherits(node, "formula")) {
      return(attr(stats::terms(node), "term.labels"))
    }
    if (is.call(node) && identical(node[[1]], as.name("~"))) {
      return(attr(stats::terms(stats::as.formula(node)), "term.labels"))
    }
    if (is.call(node) || is.expression(node) || is.list(node)) {
      return(unlist(lapply(as.list(node), walk), use.names = FALSE))
    }
    character()
  }
  unique(walk(methods::slot(family, "constraints")))
}

make_vgam_vcontrol_eval <- function() {
  expr <- utils::getFromNamespace("vcontrol.expression", "VGAM")
  eval(
    substitute(
      function(control, family, function.name, ...) {
        eval(EXPR)
        control
      },
      list(EXPR = expr)
    ),
    envir = asNamespace("VGAM")
  )
}

# VGAM adds the control settings of categorical families, such as
# VGAM::cumulative(), to those of VGAM::vglm.control().
vglm_categorical_control <- function() {
  tryCatch(
    utils::getFromNamespace("vglm.VGAMcategorical.control", "VGAM"),
    error = function(e) function() NULL
  )
}

# The prediction rows with each predictor that the vglm fit used as a factor
# turned into a factor with the fitted levels. stats::model.frame() with
# `xlev` leaves a numeric column numeric, so numbers such as
# `variables = list(txf = c(0, 1))` or the previous states of
# plot_transitions() made model.matrix() stop with "contrasts apply only to
# factors" (issue #44), while the orm engine accepts them. The fitted levels
# come from `model@xlevels`, which names the variables of the model frame:
# a term such as factor(tx) is listed as "factor(tx)", which no prediction
# column is named, so its column `tx` stays as given and is converted by the
# formula.
coerce_vglm_factors <- function(model, newdata) {
  if (inherits(model, "mostm_vglm")) {
    model <- model$fit
  }
  fitted_levels <- tryCatch(model@xlevels, error = function(e) NULL)
  factors_with_fitted_levels(newdata, fitted_levels, "vglm")
}

# The vglm design matrix of `newdata`, one row per row of `newdata`.
# stats::model.matrix() given a data frame builds its model frame with the
# default `na.action`, stats::na.omit(), which drops rows with a missing value
# without a word; the recursion then matched the remaining rows' probabilities
# to the wrong profiles. The frame is built with stats::na.pass() instead, and
# a missing value in the design is refused. The public routes refuse missing
# predictor values earlier, naming the column (`stop_missing_predictors()`);
# this keeps any other route from returning shifted probabilities.
model_design_matrix.vglm <- function(
  model,
  newdata,
  terms = stats::delete.response(stats::terms(model)),
  ...
) {
  newdata <- coerce_vglm_factors(model, newdata)
  frame <- stats::model.frame(
    terms,
    newdata,
    na.action = stats::na.pass,
    xlev = model@xlevels
  )
  X <- stats::model.matrix(
    terms,
    frame,
    contrasts.arg = if (length(model@contrasts)) model@contrasts else NULL
  )
  if (anyNA(X)) {
    columns <- colnames(X)[colSums(is.na(X)) > 0]
    mostr_abort(
      "The vglm design matrix has missing values in ",
      sum(rowSums(is.na(X)) > 0),
      " of the ",
      nrow(X),
      " prediction rows, in columns ",
      paste0("`", columns, "`", collapse = ", "),
      ". Supply prediction rows with a value of every column the model uses."
    )
  }
  X
}

model_design_matrix.robcov_vglm <- function(model, newdata, ...) {
  if (is.null(model$vglm_fit)) {
    mostr_abort(
      "robcov_vglm object does not contain the original vglm fit. ",
      "Please re-run robcov_vglm() with the latest version of the package."
    )
  }
  model_design_matrix(model$vglm_fit, newdata, ...)
}

# Build the vglm design matrix along with its terms, per-column `assign`, and
# true non-proportional-odds column indices determined strictly from
# `VGAM::constraints(fit)` (never from point-estimate equality).
vglm_design_with_terms <- function(model, newdata, col_names = NULL) {
  fit <- sops_model_fit(model)
  if (!inherits(fit, "vglm")) {
    return(NULL)
  }
  terms_obj <- stats::delete.response(stats::terms(fit))
  X <- model_design_matrix(fit, newdata, terms = terms_obj)
  assign_vec <- attr(X, "assign")
  if (is.null(assign_vec) || length(assign_vec) != ncol(X)) {
    return(NULL)
  }

  if (!is.null(col_names)) {
    perm <- match(col_names, colnames(X))
    if (anyNA(perm)) {
      return(NULL)
    }
    X <- X[, perm, drop = FALSE]
    assign_vec <- assign_vec[perm]
  }

  C_list <- VGAM::constraints(fit)
  if (!is.list(C_list) || length(C_list) == 0L) {
    return(NULL)
  }
  M <- nrow(C_list[[1L]])
  c_perm <- match(colnames(X), names(C_list))
  if (anyNA(c_perm)) {
    return(NULL)
  }
  C_ordered <- C_list[c_perm]

  npo_cols <- which(vapply(
    seq_along(C_ordered),
    function(j) {
      if (assign_vec[j] == 0L) {
        return(FALSE)
      }
      C_j <- C_ordered[[j]]
      !all(C_j == rep(C_j[1L, ], each = M))
    },
    logical(1)
  ))

  list(
    X = X,
    assign = as.integer(assign_vec),
    terms = terms_obj,
    npo_cols = as.integer(npo_cols)
  )
}

model_gamma_matrix.vglm <- function(model, beta = NULL) {
  if (is.null(beta)) {
    beta <- stats::coef(model)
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

  Gamma
}

model_gamma_matrix.robcov_vglm <- function(model, beta = NULL) {
  model_gamma_matrix(model$vglm_fit, beta = beta)
}

model_predict_response.vglm <- function(model, newdata, ...) {
  predict_vglm_response_markov(model, newdata)
}

model_predict_response.robcov_vglm <- function(model, newdata, ...) {
  if (is.null(model$vglm_fit)) {
    mostr_abort(
      "robcov_vglm object does not contain the original vglm fit. ",
      "Please re-run robcov_vglm() with the latest version of the package."
    )
  }
  predict_vglm_response_markov(model$vglm_fit, newdata)
}

predict_vglm_response_markov <- function(object, newdata) {
  if (inherits(object, "mostm_vglm")) {
    object <- object$fit
  }
  X <- model_design_matrix(object, newdata)
  attr(X, "assign") <- object@assign

  lm2vlm <- utils::getFromNamespace("lm2vlm.model.matrix", "VGAM")
  X_vlm <- lm2vlm(
    X,
    Hlist = object@constraints,
    M = object@misc$M,
    xij = object@control$xij,
    Xm2 = NULL
  )

  eta <- matrix(
    X_vlm %*% VGAM::coefvlm(object),
    nrow = nrow(X),
    ncol = object@misc$M,
    byrow = TRUE
  )

  object@family@linkinv(eta = eta, extra = object@extra)
}

model_factor_levels.vglm <- function(model, varname) {
  xlevels <- tryCatch(model@xlevels, error = function(e) NULL)
  if (!is.null(xlevels[[varname]])) {
    return(as.character(xlevels[[varname]]))
  }
  NULL
}

model_factor_levels.robcov_vglm <- function(model, varname) {
  if (!is.null(model$vglm_fit)) {
    return(model_factor_levels(model$vglm_fit, varname))
  }
  xlevels <- model$xlevels
  if (!is.null(xlevels[[varname]])) {
    return(as.character(xlevels[[varname]]))
  }
  NULL
}

model_ylevels.vglm <- function(model) {
  tryCatch(model@extra$colnames.y, error = function(e) NULL)
}

model_ylevels.robcov_vglm <- function(model) {
  model$extra$colnames.y %||%
    tryCatch(model$vglm_fit@extra$colnames.y, error = function(e) NULL)
}

model_threshold_count.vglm <- function(model) {
  M <- tryCatch(model@misc$M, error = function(e) NULL)
  if (!is.null(M) && length(M) == 1L) {
    return(as.integer(M))
  }
  tryCatch(as.integer(VGAM::npred(model)), error = function(e) NULL)
}

model_threshold_count.robcov_vglm <- function(model) {
  if (!is.null(model$vglm_fit)) {
    return(model_threshold_count(model$vglm_fit))
  }
  M <- model$misc$M
  if (!is.null(M) && length(M) == 1L) as.integer(M) else NULL
}
