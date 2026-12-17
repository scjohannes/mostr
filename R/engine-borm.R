# BORM (rmsb::borm) engine implementation.

mostm_fit_borm <- function(setup, ...) {
  formula <- setup$formula
  data <- setup$data
  subset_rows <- setup$subset_rows
  fit_call <- quote(rmsb::borm(
    formula = formula,
    data = data,
    ...,
    x = TRUE,
    y = TRUE
  ))
  if (!is.null(subset_rows)) {
    fit_call$subset <- quote(subset_rows)
  }
  fit <- eval(fit_call)

  yde_formula <- if (!is.null(setup$dots$yde)) {
    eval(setup$dots$yde, setup$eval_env)
  } else {
    NULL
  }
  fit_frame <- markov_rms_model_frame(
    formula,
    data,
    setup$dots,
    subset = subset_rows,
    eval_env = setup$eval_env,
    secondary_formula = if (inherits(yde_formula, "formula")) {
      yde_formula
    } else {
      NULL
    }
  )
  list(fit = fit, fit_data = markov_align_model_data(data, fit_frame))
}

unwrap_borm_fit <- function(model) {
  if (inherits(model, "mostm_borm")) model$fit else model
}

borm_has_yde <- function(model) {
  model <- unwrap_borm_fit(model)
  isTRUE((model$qyde %||% 0L) > 0L)
}

borm_has_mix_re <- function(model) {
  model <- unwrap_borm_fit(model)
  omega_cols <- colnames(model$omega %||% matrix(0, nrow = 0L, ncol = 0L))
  !is.null(model$clusterInfo$mix_rename) ||
    !is.null(model$clusterInfo$mix_re) ||
    !is.null(model$mix_rename) ||
    isTRUE(model$use_mre) ||
    "sigma2" %in% omega_cols
}

validate_markov_model_borm <- function(model) {
  model <- unwrap_borm_fit(model)
  family <- model$family
  if (
    is.null(family) ||
      length(family) != 1L ||
      !identical(tolower(as.character(family)), "logistic")
  ) {
    stop_unsupported_markov_link(family)
  }
  # rmsb::borm() always wraps `model$y` in a 2-column `Ocens` matrix even for
  # uncensored responses (with `y[, 1] == y[, 2]` and `Ncens1 == c(0, 0, 0)`).
  # Only fits with actual censoring counts or unequal bounds are censored.
  has_censored_y <- sum(model$Ncens1 %||% 0L) > 0L ||
    sum(model$Ncens2 %||% 0L) > 0L ||
    (is.matrix(model$y) &&
      ncol(model$y) >= 2L &&
      any(model$y[, 1L] != model$y[, 2L], na.rm = TRUE))
  if (has_censored_y) {
    stop_unsupported_ocens()
  }
  if (borm_has_mix_re(model)) {
    stop_unsupported_borm_mix_re()
  }
  if (!is.matrix(model$draws) || nrow(model$draws) < 1L) {
    mostr_abort(
      "`borm` model does not contain posterior draws. ",
      "Refit without `method = \"optimizing\"` or `standata = TRUE`."
    )
  }
  invisible(NULL)
}

# Resolve `model$ytrans` to a callable function.
# rmsb 2.0-0 stores `ytrans` as a deparsed character vector; rmsb 2.0-1 stores
# a self-contained function (`Hmisc::compactFunction`).
borm_ytrans_fn <- function(model) {
  model <- unwrap_borm_fit(model)
  yt <- model$ytrans
  if (is.function(yt)) {
    return(yt)
  }
  if (is.character(yt) && length(yt) >= 1L && !anyNA(yt) && any(nzchar(yt))) {
    fn <- tryCatch(
      eval(parse(text = yt), envir = globalenv()),
      error = function(e) NULL
    )
    if (is.function(fn)) {
      return(fn)
    }
  }
  mostr_abort(
    "`borm` model with `yde` does not store a usable `ytrans` function."
  )
}

# Evaluate `ytrans(yunique)` and return the M x m cut-point basis matrix H
# (dropping row 1, which corresponds to the unused baseline state y_1).
borm_ytrans_cut_matrix <- function(model) {
  model <- unwrap_borm_fit(model)
  ylevels <- model$yunique
  if (is.null(ylevels) || length(ylevels) < 2L) {
    mostr_abort("`borm` model must record at least two state levels in `yunique`.")
  }
  yt <- borm_ytrans_fn(model)
  mat <- yt(ylevels)
  oldClass(mat) <- NULL
  if (!is.matrix(mat)) {
    mat <- matrix(mat, ncol = 1L)
  }
  n_states <- length(ylevels)
  if (nrow(mat) != n_states || ncol(mat) < 1L) {
    mostr_abort(
      "`ytrans(yunique)` must return one row per state (",
      n_states,
      ") and at least one column, got ",
      nrow(mat),
      " x ",
      ncol(mat),
      "."
    )
  }
  H <- mat[-1L, , drop = FALSE]
  if (!is.numeric(H) && !is.logical(H)) {
    mostr_abort("`ytrans(yunique)` must return finite numeric values.")
  }
  storage.mode(H) <- "double"
  if (!all(is.finite(H))) {
    mostr_abort(
      "`ytrans(yunique)` must return finite numeric values for every modeled ",
      "cut-point."
    )
  }
  ns <- model$non.slopes
  if (
    !is.null(ns) &&
      length(ns) == 1L &&
      is.numeric(ns) &&
      !is.na(ns) &&
      nrow(H) != as.integer(ns)
  ) {
    mostr_abort(
      "`ytrans` cut-point rows (",
      nrow(H),
      ") do not match the number of `borm` thresholds (",
      as.integer(ns),
      ")."
    )
  }
  H
}

# Partition columns of `fit$draws` into threshold intercepts (`alpha_cols`),
# main-formula slopes (`beta_cols` / `beta_names`), and Y-dependent slopes
# (`tau_cols`). Works identically across rmsb 2.0-0 (`"yt"`) and 2.0-1 (`"g"`)
# tau naming conventions without hardcoding column-name suffixes.
borm_draw_blocks <- function(fit) {
  fit <- unwrap_borm_fit(fit)
  draws <- fit$draws
  if (!is.matrix(draws) || nrow(draws) < 1L || ncol(draws) < 1L) {
    mostr_abort("`borm` model does not contain posterior draws.")
  }
  ns <- as.integer(fit$non.slopes)
  if (length(ns) != 1L || is.na(ns) || ns < 1L || ns > ncol(draws)) {
    mostr_abort("Cannot determine the number of `borm` threshold coefficients.")
  }

  cn <- colnames(draws)
  alpha_cols <- seq_len(ns)
  has_yde <- borm_has_yde(fit)
  q <- if (has_yde) as.integer(fit$qyde) else 0L
  H <- if (has_yde) borm_ytrans_cut_matrix(fit) else NULL
  myde <- if (has_yde) ncol(H) else 0L
  n_tau <- q * myde

  design_cols <- fit$Design$colnames
  if (!is.null(design_cols)) {
    n_beta <- length(design_cols)
    expected_total <- ns + n_beta + n_tau
    if (expected_total != ncol(draws)) {
      mostr_abort(
        "`borm` posterior draw columns (",
        ncol(draws),
        ") do not match intercepts (",
        ns,
        ") + main slopes (",
        n_beta,
        ") + yde slopes (",
        n_tau,
        ")."
      )
    }
    beta_cols <- if (n_beta > 0L) seq.int(ns + 1L, ns + n_beta) else integer()
    if (!is.null(cn) && n_beta > 0L) {
      # Align by Design$colnames within the beta block if column order differs.
      block_names <- cn[beta_cols]
      if (!identical(block_names, design_cols)) {
        matched <- match(design_cols, block_names)
        if (anyNA(matched)) {
          missing_beta <- design_cols[is.na(matched)]
          mostr_abort(
            "Could not match `borm` Design columns to posterior draw columns. ",
            "Missing columns: ",
            paste(utils::head(missing_beta, 10L), collapse = ", "),
            if (length(missing_beta) > 10L) " ..." else "",
            "."
          )
        }
        beta_cols <- beta_cols[matched]
      }
    }
    beta_names <- design_cols
  } else {
    n_beta <- ncol(draws) - ns - n_tau
    if (n_beta < 0L) {
      mostr_abort(
        "`borm` posterior draw columns (",
        ncol(draws),
        ") are fewer than intercepts (",
        ns,
        ") + yde slopes (",
        n_tau,
        ")."
      )
    }
    beta_cols <- if (n_beta > 0L) seq.int(ns + 1L, ns + n_beta) else integer()
    beta_names <- if (!is.null(cn) && n_beta > 0L) {
      cn[beta_cols]
    } else {
      character()
    }
  }

  tau_cols <- if (n_tau > 0L) {
    seq.int(ns + length(beta_cols) + 1L, ncol(draws))
  } else {
    integer()
  }

  list(
    ns = ns,
    alpha_cols = alpha_cols,
    beta_cols = beta_cols,
    beta_names = beta_names,
    tau_cols = tau_cols,
    has_yde = has_yde,
    q = q,
    myde = myde,
    H = H
  )
}

# Build the M contraction matrices K_m = kronecker(H[m, ], I_q) so that
# `tau_chunk %*% K_m` computes the B x q effective Z slopes at threshold m.
yde_threshold_contractions <- function(H, q) {
  M <- nrow(H)
  eye_q <- diag(nrow = q)
  lapply(seq_len(M), function(m) kronecker(H[m, ], eye_q))
}

coerce_borm_factors <- function(design, newdata) {
  categorical <- design$name[design$assume.code %in% c(5L, 8L)]
  if (length(categorical) == 0L) {
    return(newdata)
  }
  fitted_levels <- lapply(
    stats::setNames(nm = categorical),
    function(nm) as.character(design$parms[[nm]])
  )
  factors_with_fitted_levels(newdata, fitted_levels, "borm")
}

model_design_matrix.borm <- function(model, newdata, second = FALSE, ...) {
  borm_design_matrix(model, newdata, second = second)
}

# Build main (`second = FALSE`) or `yde` (`second = TRUE`) design matrices for
# `borm` using `options(Design.attr = design)` + `sformula`/`zsformula` so
# spline knots and factor contrasts match the fit on single-visit slices.
# `rmsb:::bormYdeZ()` calls `rms::Design()` without `Design.attr` and would
# recompute knots or fail on a single-time prediction slice.
borm_design_matrix <- function(model, newdata, second = FALSE) {
  model <- unwrap_borm_fit(model)
  design <- if (second) model$zDesign else model$Design
  sformula <- if (second) model$zsformula else model$sformula

  if (is.null(design) || is.null(sformula)) {
    mostr_abort(
      "Fast `borm` prediction requires a model fitted by `rmsb::borm()` with ",
      if (second) {
        "stored `zDesign` and `zsformula` metadata."
      } else {
        "stored `Design` and `sformula` metadata."
      }
    )
  }

  expected_cols <- design$colnames
  if (length(expected_cols) == 0L) {
    return(matrix(
      numeric(0),
      nrow = nrow(newdata),
      ncol = 0L,
      dimnames = list(rownames(newdata), character(0))
    ))
  }

  newdata <- coerce_borm_factors(design, newdata)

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

  mf <- stats::model.frame(Terms, newdata, na.action = stats::na.pass)
  X <- stats::model.matrix(Terms_ns, mf)[, -1L, drop = FALSE]

  if (length(expected_cols) != ncol(X)) {
    mostr_abort(
      "Could not reconstruct the `borm` ",
      if (second) "`yde` " else "",
      "design matrix. Expected ",
      length(expected_cols),
      " columns, got ",
      ncol(X),
      "."
    )
  }
  colnames(X) <- expected_cols
  X
}

borm_design_with_terms <- function(model, newdata, beta_names = NULL) {
  fit <- unwrap_borm_fit(sops_model_fit(model))
  if (is.null(fit$Design) || is.null(fit$sformula)) {
    return(NULL)
  }
  has_yde <- borm_has_yde(fit)
  if (has_yde && (is.null(fit$zDesign) || is.null(fit$zsformula))) {
    return(NULL)
  }

  main <- rms_design_block_with_terms(
    design = fit$Design,
    sformula = fit$sformula,
    newdata = newdata,
    engine = "borm"
  )
  X <- main$X
  assign_x <- main$assign
  if (!is.null(beta_names) && length(beta_names) > 0L) {
    perm <- match(beta_names, colnames(X))
    if (anyNA(perm)) {
      return(NULL)
    }
    X <- X[, perm, drop = FALSE]
    assign_x <- assign_x[perm]
  }

  if (has_yde) {
    yde <- rms_design_block_with_terms(
      design = fit$zDesign,
      sformula = fit$zsformula,
      newdata = newdata,
      engine = "borm"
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
      assign_x = assign_x,
      terms_z = yde$terms,
      assign_z = yde$assign,
      has_intercept = FALSE
    )
  } else {
    npo_cols <- integer(0)
    combined <- combine_rms_design_terms(
      terms_x = main$terms,
      assign_x = assign_x,
      has_intercept = FALSE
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

select_posterior_draws <- function(model, n_draws = 100L, seed = NULL) {
  model <- unwrap_borm_fit(model)
  n_available <- nrow(model$draws)
  if (is.null(n_available) || n_available < 1L) {
    mostr_abort("`borm` model does not contain posterior draws.")
  }

  if (is.null(n_draws)) {
    n <- n_available
  } else {
    if (
      !is.numeric(n_draws) ||
        length(n_draws) != 1L ||
        is.na(n_draws) ||
        n_draws < 1
    ) {
      mostr_abort("`n_draws` must be a positive integer or NULL.")
    }
    n <- min(as.integer(n_draws), n_available)
  }

  if (n == n_available) {
    return(seq_len(n_available))
  }

  if (!is.null(seed)) {
    old_seed_exists <- exists(
      ".Random.seed",
      envir = .GlobalEnv,
      inherits = FALSE
    )
    old_seed <- if (old_seed_exists) {
      get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    } else {
      NULL
    }
    on.exit(
      {
        if (old_seed_exists) {
          assign(".Random.seed", old_seed, envir = .GlobalEnv)
        } else if (
          exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        ) {
          rm(".Random.seed", envir = .GlobalEnv)
        }
      },
      add = TRUE
    )
    set.seed(seed)
  }

  sample.int(n_available, n)
}

# The posterior draws of the random intercepts, one row per requested draw and
# one column per fitted cluster, with every column named by its cluster value
# (`name_borm_gamma_draws()`). `model$gamma_draws` stands in for the Stan fit
# in tests.
get_borm_gamma_draws <- function(model, draw_indices) {
  model <- unwrap_borm_fit(model)
  if (!is.null(model$gamma_draws)) {
    gamma <- name_borm_gamma_draws(model$gamma_draws, model)
    return(gamma[draw_indices, , drop = FALSE])
  }

  if (!requireNamespace("rmsb", quietly = TRUE)) {
    mostr_abort("Package 'rmsb' is required for `include_re = TRUE`.")
  }
  if (!requireNamespace("posterior", quietly = TRUE)) {
    mostr_abort("Package 'posterior' is required for `include_re = TRUE`.")
  }

  stan_fit <- rmsb::stanGet(model)
  gamma <- if (identical(model$backend, "stanli")) {
    # Forward-compatibility for rmsb >= 2.0-1's `stanli` backend without
    # declaring the non-CRAN `stanli` package in DESCRIPTION (which would
    # fail R CMD check).
    arr <- if (is.function(stan_fit$draws)) {
      stan_fit$draws(variables = "gamma")
    } else if (isNamespaceLoaded("stanli")) {
      getExportedValue("stanli", "as_draws_array")(stan_fit)
    } else if (is.array(stan_fit$draws) && length(dim(stan_fit$draws)) == 3L) {
      raw_arr <- stan_fit$draws
      warmup <- if (
        is.numeric(stan_fit$warmup_draws) &&
          length(stan_fit$warmup_draws) == 1L &&
          is.finite(stan_fit$warmup_draws)
      ) {
        as.integer(stan_fit$warmup_draws)
      } else {
        0L
      }
      if (warmup > 0L && warmup < dim(raw_arr)[1L]) {
        raw_arr <- raw_arr[seq.int(warmup + 1L, dim(raw_arr)[1L]), , , drop = FALSE]
      }
      raw_arr
    } else {
      mostr_abort(
        "Cannot extract random-effect draws for `backend = \"stanli\"`; ",
        "ensure the 'stanli' package is loaded and retry."
      )
    }
    mat <- posterior::as_draws_matrix(arr)
    mat[, grep("^gamma\\[", colnames(mat)), drop = FALSE]
  } else {
    tryCatch(
      {
        posterior::as_draws_matrix(stan_fit$draws(variables = "gamma"))
      },
      error = function(e) {
        mat <- as.matrix(stan_fit)
        mat[, grep("^gamma\\[", colnames(mat)), drop = FALSE]
      }
    )
  }

  if (ncol(gamma) == 0L) {
    mostr_abort(
      "No random-effect draws named `gamma` were found in the `borm` fit."
    )
  }

  # A plain matrix, so that the columns can be renamed to cluster values and
  # selected by name without the checks a `draws_matrix` makes on its
  # variable names.
  gamma <- matrix(
    as.vector(gamma),
    nrow = nrow(gamma),
    ncol = ncol(gamma),
    dimnames = list(NULL, colnames(gamma))
  )
  gamma <- name_borm_gamma_draws(gamma, model)
  gamma[draw_indices, , drop = FALSE]
}

# How rmsb::borm() numbered the clusters of the fitted data. It passes
# `as.integer(as.factor(cluster))` to Stan with `Nc`, the largest of these
# numbers, as the number of clusters. So cluster number `k` is the `k`-th
# factor level (`levels`), and Stan has draws for the numbers 1 to `n`. `n`
# is smaller than the number of levels when the cluster variable is a factor
# whose last levels do not occur in the fitted data.
borm_cluster_numbering <- function(model) {
  model <- unwrap_borm_fit(model)
  cluster <- model$clusterInfo$cluster
  if (is.null(cluster) || length(cluster) == 0L) {
    mostr_abort(
      "`include_re = TRUE` requires a `borm` model fitted with `cluster()` ",
      "and stored cluster information."
    )
  }
  cluster <- as.factor(cluster)
  list(levels = levels(cluster), n = max(as.integer(cluster), na.rm = TRUE))
}

# Names every column of the random-intercept draws by the cluster value it
# belongs to, so that prediction rows are matched to columns by that value
# only (`borm_random_effect_matrix()`).
#
# Stan names the draws `gamma[1]`, ..., `gamma[Nc]`, and `gamma[k]` belongs to
# the `k`-th factor level of the fitted cluster values, not to the cluster
# whose value is `k`. Matching participant IDs against the number in the brackets
# gave participants the draws of other participants without any message (#39):
# character IDs "1" to "10" sort as "1", "10", "2", ..., so `gamma[2]` is
# participant "10", and with numeric IDs 2 to 11 `gamma[2]` is participant 3.
#
# - Columns named as Stan names them are renamed through the number in the
#   brackets, not through their position.
# - Columns without names are taken to be in the order of the factor levels.
# - Columns with any other names are taken to be named by cluster value
#   already and are returned unchanged.
name_borm_gamma_draws <- function(gamma, model) {
  gamma_names <- colnames(gamma)
  stan_pattern <- "^gamma\\[([0-9]+)\\]$"
  stan_named <- !is.null(gamma_names) && all(grepl(stan_pattern, gamma_names))
  if (!is.null(gamma_names) && !stan_named) {
    return(gamma)
  }

  numbering <- borm_cluster_numbering(model)
  stan_index <- if (stan_named) {
    as.integer(sub(stan_pattern, "\\1", gamma_names))
  } else {
    seq_len(ncol(gamma))
  }
  # Every cluster number of the fit needs exactly one column. Anything else
  # means the draws and the stored cluster values come from different fits,
  # and naming the columns anyway would attach draws to the wrong clusters.
  if (!identical(sort(stan_index), seq_len(numbering$n))) {
    mostr_abort(
      "The `borm` fit has random-effect draws for ",
      ncol(gamma),
      if (ncol(gamma) == 1L) " cluster" else " clusters",
      if (stan_named) {
        paste0(
          " (`",
          paste(utils::head(gamma_names, 3L), collapse = "`, `"),
          if (length(gamma_names) > 3L) "`, ...)" else "`)"
        )
      },
      ", but the cluster values stored with the fit are numbered 1 to ",
      numbering$n,
      ", so the draws cannot be matched to clusters."
    )
  }
  colnames(gamma) <- numbering$levels[stan_index]
  gamma
}

cache_borm_gamma_draws <- function(model, draw_indices, include_re) {
  if (!isTRUE(include_re)) {
    return(NULL)
  }

  gamma <- get_borm_gamma_draws(model, draw_indices)
  rownames(gamma) <- as.character(draw_indices)
  gamma
}

subset_cached_draw_matrix <- function(x, all_draw_indices, draw_indices) {
  if (is.null(x)) {
    return(NULL)
  }

  idx <- match(draw_indices, all_draw_indices)
  if (anyNA(idx)) {
    mostr_abort(
      "Cached posterior draw matrix is missing requested draw indices."
    )
  }

  x[idx, , drop = FALSE]
}

# The column of the prediction rows that holds each row's cluster value: the
# variable inside `cluster()` of the fitted formula, which rmsb records as
# `clusterInfo$name`. It is usually the participant ID, but for a fit with, say,
# `cluster(site)` the random intercepts belong to sites, and looking them up
# by participant ID would give wrong intercepts or none. `id_var` is used only
# when the fit does not record the name.
borm_cluster_var <- function(model, id_var = NULL) {
  model <- unwrap_borm_fit(model)
  cluster_var <- model$clusterInfo$name
  if (
    is.character(cluster_var) &&
      length(cluster_var) == 1L &&
      !is.na(cluster_var) &&
      nzchar(cluster_var)
  ) {
    return(cluster_var)
  }
  id_var
}

# One column of random-intercept draws for each row of `newdata`: the draws
# of the cluster that the row belongs to. Rows are matched to draw columns by
# cluster value and column name only, never by Stan's cluster number; see
# `name_borm_gamma_draws()`.
borm_random_effect_matrix <- function(
  model,
  newdata,
  id_var,
  draw_indices,
  gamma_draws = NULL
) {
  model <- unwrap_borm_fit(model)
  cluster <- model$clusterInfo$cluster
  if (is.null(cluster) || length(cluster) == 0L) {
    mostr_abort(
      "`include_re = TRUE` requires a `borm` model fitted with `cluster()` ",
      "and stored cluster information."
    )
  }
  cluster_var <- borm_cluster_var(model, id_var)
  if (!cluster_var %in% names(newdata)) {
    mostr_abort(
      "`newdata` must contain `",
      cluster_var,
      "`, the variable in `cluster()` of the fitted model, when ",
      "`include_re = TRUE`: each row gets the random effect of its value of ",
      "that variable."
    )
  }

  cluster_values <- as.character(newdata[[cluster_var]])

  gamma <- gamma_draws %||% get_borm_gamma_draws(model, draw_indices)
  if (nrow(gamma) != length(draw_indices)) {
    mostr_abort(
      "Random-effect draw matrix does not match requested posterior draws."
    )
  }
  # Draws from `get_borm_gamma_draws()` are named already; this names a
  # matrix that a caller passed without names or with Stan's names.
  gamma <- name_borm_gamma_draws(gamma, model)

  gamma_index <- match(cluster_values, colnames(gamma))
  if (anyNA(gamma_index)) {
    missing_values <- unique(cluster_values[is.na(gamma_index)])
    mostr_abort(
      "`newdata` contains IDs not present in the fitted `borm` clusters: ",
      paste(utils::head(missing_values, 5L), collapse = ", "),
      if (length(missing_values) > 5L) " ..." else "",
      ". These are values of `",
      cluster_var,
      "`, the variable in `cluster()` of the fitted model; only clusters ",
      "that were in the fitted data have an estimated random effect."
    )
  }

  gamma[, gamma_index, drop = FALSE]
}

model_predict_response.borm <- function(model, newdata, ...) {
  predict_borm_response_markov(model, newdata, ...)
}

# Shared implementation for compiled (`use_native = TRUE`) and pure-R
# (`use_native = FALSE`) single-step `borm` transition probability prediction.
predict_borm_response_impl <- function(
  object,
  newdata,
  include_re = FALSE,
  id_var = NULL,
  draw_indices = NULL,
  gamma_draws = NULL,
  prediction_cache = NULL,
  use_native = TRUE
) {
  id_var_resolved <- id_var %||% markov_model_id_var(object)
  object <- unwrap_borm_fit(object)
  if (is.null(draw_indices)) {
    draw_indices <- seq_len(nrow(object$draws))
  }
  cache_index <- NULL
  if (!is.null(prediction_cache)) {
    prediction_cache$cursor <- prediction_cache$cursor + 1L
    cache_index <- prediction_cache$cursor
  }

  blocks <- borm_draw_blocks(object)
  draws <- object$draws[draw_indices, , drop = FALSE]
  ndraws <- nrow(draws)
  n_obs <- nrow(newdata)
  intercept_draws <- draws[, blocks$alpha_cols, drop = FALSE]

  if (length(blocks$beta_cols) == 0L) {
    xb <- matrix(0, nrow = ndraws, ncol = n_obs)
  } else {
    X <- if (
      !is.null(cache_index) && length(prediction_cache$X) >= cache_index
    ) {
      prediction_cache$X[[cache_index]]
    } else {
      value <- borm_design_matrix(object, newdata = newdata, second = FALSE)
      if (!is.null(cache_index)) {
        prediction_cache$X[[cache_index]] <- value
      }
      value
    }
    beta_draws <- draws[, blocks$beta_cols, drop = FALSE]
    if (length(blocks$beta_names) > 0L) {
      missing_beta <- setdiff(blocks$beta_names, colnames(X))
      if (length(missing_beta) > 0L) {
        mostr_abort(
          "Could not match `borm` posterior coefficients to prediction ",
          "design columns. Missing columns: ",
          paste(utils::head(missing_beta, 10L), collapse = ", "),
          if (length(missing_beta) > 10L) " ..." else "",
          "."
        )
      }
      X <- X[, blocks$beta_names, drop = FALSE]
    }
    xb <- tcrossprod(beta_draws, X)
  }

  u_draws <- matrix(0, nrow = ndraws, ncol = n_obs)
  if (include_re) {
    id_var <- markov_require_id_var(object, id_var_resolved)
    u_draws <- borm_random_effect_matrix(
      object,
      newdata,
      id_var,
      draw_indices,
      gamma_draws = gamma_draws
    )
  }

  base_eta <- xb + u_draws
  if (!blocks$has_yde) {
    out <- if (use_native) {
      borm_probabilities_native(base_eta, intercept_draws)
    } else {
      borm_probabilities_pure_r(base_eta, intercept_draws)
    }
  } else {
    Z <- if (
      !is.null(cache_index) && length(prediction_cache$Z) >= cache_index
    ) {
      prediction_cache$Z[[cache_index]]
    } else {
      value <- borm_design_matrix(object, newdata = newdata, second = TRUE)
      if (!is.null(cache_index)) {
        prediction_cache$Z[[cache_index]] <- value
      }
      value
    }
    if (ncol(Z) != blocks$q) {
      mostr_abort(
        "`borm` `yde` design matrix column count (",
        ncol(Z),
        ") does not match `qyde` (",
        blocks$q,
        ")."
      )
    }
    tau_draws <- draws[, blocks$tau_cols, drop = FALSE]
    if (blocks$myde == 1L) {
      zt <- tcrossprod(tau_draws, Z)
      h_scale <- blocks$H[, 1L]
      out <- if (use_native) {
        borm_probabilities_native(
          base_eta,
          intercept_draws,
          threshold_eta = zt,
          threshold_scale = h_scale
        )
      } else {
        borm_probabilities_pure_r(
          base_eta,
          intercept_draws,
          threshold_eta = zt,
          threshold_scale = h_scale
        )
      }
    } else {
      contractions <- yde_threshold_contractions(blocks$H, blocks$q)
      logits <- array(0, dim = c(ndraws, n_obs, blocks$ns))
      for (m in seq_len(blocks$ns)) {
        gamma_z_m <- tau_draws %*% contractions[[m]]
        logits[, , m] <- base_eta +
          intercept_draws[, m] +
          tcrossprod(gamma_z_m, Z)
      }
      out <- if (use_native) {
        logits_to_probs_draws_native(logits)
      } else {
        logits_to_probs_draws_pure_r(logits)
      }
    }
  }

  ylevels <- object$yunique
  ynam <- if (!is.null(object$yname)) {
    paste(object$yname, ylevels, sep = "=")
  } else {
    as_state_labels(ylevels)
  }
  dimnames(out) <- list(draw_indices, rownames(newdata), ynam)
  out
}

predict_borm_response_markov <- function(
  object,
  newdata,
  include_re = FALSE,
  id_var = NULL,
  draw_indices = NULL,
  gamma_draws = NULL,
  prediction_cache = NULL
) {
  predict_borm_response_impl(
    object = object,
    newdata = newdata,
    include_re = include_re,
    id_var = id_var,
    draw_indices = draw_indices,
    gamma_draws = gamma_draws,
    prediction_cache = prediction_cache,
    use_native = TRUE
  )
}

model_factor_levels.borm <- function(model, varname) {
  for (design in list(
    tryCatch(model$Design, error = function(e) NULL),
    tryCatch(model$zDesign, error = function(e) NULL)
  )) {
    if (is.null(design)) {
      next
    }
    # rms keeps other settings in `parms` too, such as the knots of
    # rcs(yprev, 4), which are not levels. Only categorical terms have levels.
    categorical <- design$name[design$assume.code %in% c(5L, 8L)]
    if (varname %in% categorical && !is.null(design$parms[[varname]])) {
      return(as.character(design$parms[[varname]]))
    }
  }
  NULL
}

model_ylevels.borm <- function(model) {
  model$yunique
}

model_threshold_count.borm <- function(model) {
  if (is.null(model$non.slopes) || length(model$non.slopes) != 1L) {
    return(NULL)
  }
  as.integer(model$non.slopes)
}
