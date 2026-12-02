# Native proportional-odds cumulative logit engine (`engine = "mostr"`,
# S3 class `"mostr_fit"`).
#
# Built directly on base R `stats::model.frame()` / `stats::model.matrix()` /
# `stats::terms()` (preserving `predvars`, `xlevels`, `contrasts`, `assign`,
# and `na.action`) and our compiled C++ Schur-Newton solver (`cpp_mostr_fit`),
# with zero dependency on `rms` or `Hmisc`.

stop_failed_mostr_fit <- function(detail = NULL) {
  mostr_abort(
    "The native \"mostr\" proportional-odds engine could not fit the model",
    if (!is.null(detail) && nzchar(detail)) paste0(": ", detail) else
      ": its fitting algorithm stopped without finding finite coefficient estimates",
    ". You can try scaling covariates with `scale = TRUE`, increasing `maxit` ",
    "(for example `maxit = 100`), or simplifying the model by removing nearly ",
    "collinear predictors or merging rarely observed states."
  )
}

# Recode response Y to 1-based integer indices 1..K without calling `rms`.
# Unused factor levels with zero observations are dropped while preserving
# level order so every retained state has positive count.
mostr_recode_y <- function(Y) {
  if (length(Y) == 0L || anyNA(Y)) {
    mostr_abort("The response variable must be non-empty and contain no missing values.")
  }
  if (is.factor(Y)) {
    codes <- as.integer(Y)
    all_levels <- levels(Y)
    freq_all <- tabulate(codes, nbins = length(all_levels))
    present <- freq_all > 0L
    if (!all(present)) {
      kept <- which(present)
      ylevels <- all_levels[kept]
      y_int <- match(codes, kept)
      freq <- freq_all[kept]
    } else {
      ylevels <- all_levels
      y_int <- codes
      freq <- freq_all
    }
    K <- length(ylevels)
    names(freq) <- ylevels
  } else if (is.numeric(Y)) {
    if (any(!is.finite(Y))) {
      mostr_abort("Numeric response values must be finite.")
    }
    y_work <- if (is.integer(Y) || all(Y == floor(Y))) {
      Y
    } else {
      signif(Y, 7L)
    }
    ylevels <- sort(unique(y_work))
    K <- length(ylevels)
    y_int <- match(y_work, ylevels)
    freq <- tabulate(y_int, nbins = K)
    names(freq) <- as.character(ylevels)
  } else {
    y_chr <- as.character(Y)
    ylevels <- sort(unique(y_chr))
    K <- length(ylevels)
    y_int <- match(y_chr, ylevels)
    freq <- tabulate(y_int, nbins = K)
    names(freq) <- ylevels
  }

  if (K < 2L) {
    mostr_abort("The response variable must have at least two observed states.")
  }
  whichmedian <- which(cumsum(freq) >= 0.5 * length(y_int))[1L]
  list(
    y_int = as.integer(y_int),
    ylevels = ylevels,
    freq = freq,
    mediany = ylevels[whichmedian],
    kmid = if (K == 2L) 1L else max(as.integer(whichmedian) - 1L, 1L)
  )
}

# Validate and construct the p x p ridge/quadratic penalty matrix for
# `engine = "mostr"`.
mostr_resolve_penalty <- function(penalty, penalty_matrix, p, x_names) {
  pen_supplied <- !is.null(penalty)
  penmat_supplied <- !is.null(penalty_matrix)
  if (!pen_supplied && !penmat_supplied) {
    return(list(
      penpres = FALSE,
      any_nonzero = FALSE,
      penalty = NULL,
      penalty_matrix = NULL
    ))
  }

  if (pen_supplied) {
    if (
      !is.numeric(penalty) ||
        !(length(penalty) == 1L || length(penalty) == p) ||
        any(!is.finite(penalty)) ||
        any(penalty < 0)
    ) {
      mostr_abort(
        "`penalty` must be a non-negative finite numeric scalar",
        if (p > 0L) paste0(" or length-", p, " vector"),
        "."
      )
    }
    penalty <- as.double(penalty)
  }

  if (penmat_supplied) {
    pm <- penalty_matrix
    if (methods::is(pm, "Matrix")) {
      pm <- as.matrix(pm)
    }
    if (!is.matrix(pm) || !is.numeric(pm) || nrow(pm) != p || ncol(pm) != p) {
      mostr_abort(
        "`penalty.matrix` must be a numeric [",
        p,
        " x ",
        p,
        "] matrix matching the ",
        p,
        " slope columns."
      )
    }
    if (any(!is.finite(pm))) {
      mostr_abort("`penalty.matrix` must contain only finite values.")
    }
    sym_err <- max(abs(pm - t(pm))) / max(1, max(abs(pm)))
    if (!is.finite(sym_err) || sym_err > 1e-8) {
      mostr_abort("`penalty.matrix` must be symmetric.")
    }
    pm <- 0.5 * (pm + t(pm))
    storage.mode(pm) <- "double"
    if (pen_supplied) {
      if (length(penalty) == 1L) {
        pm <- penalty * pm
      } else {
        d <- diag(sqrt(penalty), nrow = p, ncol = p)
        pm <- d %*% pm %*% d
      }
    }
  } else {
    pm <- if (p == 0L) {
      matrix(numeric(0), nrow = 0L, ncol = 0L)
    } else if (length(penalty) == 1L) {
      diag(penalty, nrow = p, ncol = p)
    } else {
      diag(penalty, nrow = p, ncol = p)
    }
    storage.mode(pm) <- "double"
  }

  if (p > 0L && length(x_names) == p) {
    dimnames(pm) <- list(x_names, x_names)
  }
  any_nonzero <- p > 0L && any(pm != 0)
  list(
    penpres = pen_supplied || penmat_supplied,
    any_nonzero = any_nonzero,
    penalty = if (pen_supplied) penalty else 1,
    penalty_matrix = pm
  )
}

# Exact closed-form MLE and observed tridiagonal information for an
# intercept-only proportional-odds model (p = 0).
mostr_solve_intercept_only <- function(y_int, k, weights) {
  n <- length(y_int)
  w <- if (length(weights) == 0L) rep(1, n) else as.double(weights)
  sumwty <- as.numeric(tapply(w, factor(y_int, levels = seq_len(k + 1L)), sum))
  sumwty[is.na(sumwty)] <- 0
  if (any(sumwty <= 0)) {
    return(list(fail = TRUE))
  }
  sumwt <- sum(sumwty)
  probs <- sumwty / sumwt
  cum_ge <- rev(cumsum(rev(probs)))[-1L]
  if (any(cum_ge <= 0 | cum_ge >= 1)) {
    return(list(fail = TRUE))
  }
  alpha <- stats::qlogis(cum_ge)
  dev <- -2 * sum(sumwty * log(probs))

  # Observed Fisher information of cumulative logit intercepts for multinomial
  # counts sumwty: tridiagonal matrix with
  #   I_{m,m} = sumwty[m] * g_m * (1 - g_m) / (p_m) ... exact form via
  #   d^2 (-log L) / d alpha_m d alpha_l:
  # For P(Y >= m+1) = F_m, p_1 = 1 - F_1, p_j = F_{j-1} - F_j, p_{k+1} = F_k.
  # At the MLE, E[info] = obs info = J^T diag(sumwt / p) J where J = d p / d alpha,
  # and J_{m, m} = -F_m (1 - F_m), J_{m+1, m} = +F_m (1 - F_m).
  fm <- cum_ge * (1 - cum_ge)
  a_diag <- numeric(k)
  a_sub <- if (k > 1L) numeric(k - 1L) else double()
  for (m in seq_len(k)) {
    a_diag[m] <- sumwt * fm[m]^2 * (1 / probs[m] + 1 / probs[m + 1L])
    if (m < k) {
      a_sub[m] <- -sumwt * fm[m] * fm[m + 1L] / probs[m + 1L]
    }
  }
  a_mat <- if (k == 1L) {
    matrix(a_diag, nrow = 1L, ncol = 1L)
  } else {
    cbind(a_diag, c(a_sub, 0))
  }
  info <- list(
    a = a_mat,
    b = matrix(numeric(0), nrow = 0L, ncol = 0L),
    ab = matrix(numeric(0), nrow = k, ncol = 0L)
  )
  vc <- if (k == 1L) {
    matrix(1 / a_diag[1L], nrow = 1L, ncol = 1L)
  } else {
    H <- diag(a_diag, nrow = k, ncol = k)
    for (m in seq_len(k - 1L)) {
      H[m, m + 1L] <- a_sub[m]
      H[m + 1L, m] <- a_sub[m]
    }
    solve(H)
  }
  list(
    fail = FALSE,
    coef = as.double(alpha),
    u = rep(0, k),
    deviance = as.double(dev),
    deviance_unpen = as.double(dev),
    dmax = 0,
    score = 0,
    iter = 0L,
    info = info,
    vcov = vc,
    lp = NULL
  )
}

# Core C++ proportional-odds solver interface for `engine = "mostr"`.
mostr_solve_core <- function(
  x,
  y_int,
  k,
  weights,
  penmat,
  initial = double(),
  maxit = 30L,
  eps = 5e-4,
  gradtol = 1e-3,
  abstol = 1e10,
  minstepsize = 0.01,
  maxetastep = 15,
  compute_info = TRUE,
  compute_vcov = compute_info,
  compute_lp = FALSE,
  kmid = 1L,
  scale_grad = FALSE,
  n_grad_scale = nrow(x),
  schur_cache = NULL,
  compress = mostr_use_fast_path() &&
    isTRUE(getOption("mostr.compress", TRUE)),
  solver = getOption("mostr.solver", "auto")
) {
  n <- nrow(x)
  p <- ncol(x)

  if (p == 0L) {
    return(mostr_solve_intercept_only(y_int = y_int, k = k, weights = weights))
  }

  x_fit <- x
  y_fit <- y_int
  w_fit <- weights
  was_compressed <- FALSE

  # Sufficient-statistics compression of duplicate (x_i, y_i) rows is exact
  # for log-likelihood, gradient, and Hessian (information matrix). Early-aborts
  # in < 0.2 ms when covariates are continuous without O(n) allocation.
  if (compress && n >= 256L && p > 0L) {
    comp <- cpp_mostr_compress_rows(
      X = x,
      y_idx = y_int,
      weights = weights,
      max_ratio = 0.65,
      probe_n = 2048L
    )
    if (isTRUE(comp$compressed)) {
      x_fit <- comp$x
      y_fit <- comp$y_idx
      w_fit <- comp$weights
      was_compressed <- TRUE
    }
  }

  mode_int <- switch(
    as.character(solver)[1L],
    auto = 0L,
    cpp_newton = 0L,
    schur_newton = 1L,
    ncg_froz = 2L,
    shamanskii = 3L,
    lbfgs_schur_h0 = 4L,
    0L
  )

  pm_cpp <- if (is.null(penmat)) {
    matrix(numeric(0), nrow = 0L, ncol = 0L)
  } else {
    penmat
  }
  has_cache <- !is.null(schur_cache) && isTRUE(schur_cache$ok)
  c_Daa <- if (has_cache) schur_cache$D_aa else double()
  c_Laa <- if (has_cache) schur_cache$L_aa else double()
  c_Z <- if (has_cache) {
    schur_cache$Z
  } else {
    matrix(numeric(0), nrow = 0L, ncol = 0L)
  }
  c_Ls <- if (has_cache) {
    schur_cache$Ls
  } else {
    matrix(numeric(0), nrow = 0L, ncol = 0L)
  }

  # Default strictly to 1 thread to prevent oversubscription inside parallel
  # `future` simulations unless the user explicitly opts in via
  # `options(mostr.threads = k)`, clamped by OpenMP environment caps.
  n_threads_fit <- mostr_resolve_threads(workers = NULL, use_option = TRUE)

  z <- cpp_mostr_fit(
    x = x_fit,
    y = as.integer(y_fit - 1L),
    K = as.integer(k + 1L),
    weights = as.double(w_fit),
    offset = double(),
    penalty_matrix = pm_cpp,
    initial = as.double(initial),
    maxit = as.integer(maxit),
    objtol = as.double(eps),
    gradtol = as.double(gradtol),
    paramtol = as.double(abstol),
    maxetastep = as.double(maxetastep),
    compute_vcov = isTRUE(compute_vcov),
    return_info = isTRUE(compute_info),
    compute_lp = isTRUE(compute_lp) && !was_compressed,
    kmid = as.integer(kmid),
    scale_grad = isTRUE(scale_grad),
    n_grad_scale = as.integer(n_grad_scale),
    solver_mode = as.integer(mode_int),
    cache_Daa = c_Daa,
    cache_Laa = c_Laa,
    cache_Z = c_Z,
    cache_Ls = c_Ls,
    n_threads = n_threads_fit
  )
  if (isTRUE(z$fail)) {
    return(list(fail = TRUE))
  }
  info <- NULL
  if (isTRUE(compute_info)) {
    info <- list(
      a = z$info_a,
      b = z$info_b,
      ab = z$info_ab
    )
  }
  dev_vec <- z$deviance
  list(
    fail = FALSE,
    coef = as.double(z$coefficients),
    u = as.double(z$u),
    deviance = as.double(dev_vec[length(dev_vec)]),
    deviance_unpen = as.double(z$deviance_unpen),
    dmax = as.double(z$dmax),
    score = as.double(z$score),
    iter = as.integer(z$iter),
    info = info,
    vcov = z$vcov,
    lp = z$lp
  )
}

# Exact radix-sort knot computation matching `Hmisc::rcspline.eval(x, nk = nk,
# knots.only = TRUE, fractied = 0.05)` with zero `rms`/`Hmisc` dependency.
mostr_fast_rcs_knots <- function(x, nk) {
  xx <- x[!is.na(x)]
  n <- length(xx)
  if (n < 6L || nk < 3L) {
    return(NULL)
  }
  xs <- sort.int(xx, method = "radix")
  if (n == 1L) {
    return(NULL)
  }
  is_new <- c(TRUE, xs[-1L] != xs[-n])
  starts <- which(is_new)
  xu <- xs[starts]
  nxu <- length(xu)
  if ((nxu - 2L) <= nk) {
    return(NULL)
  }
  counts <- diff(c(starts, n + 1L))
  f <- counts / n

  outer <- if (nk > 6L) 0.025 else if (nk > 3L) 0.05 else 0.1
  nke <- nk
  firstknot <- numeric(0)
  lastknot <- numeric(0)
  overrideFirst <- FALSE
  overrideLast <- FALSE
  fractied <- 0.05

  if (max(f[-c(1L, nxu)]) < fractied) {
    if (f[1L] >= fractied) {
      firstknot <- xu[2L]
      xs <- xs[xs > firstknot]
      nke <- nke - 1L
      overrideFirst <- TRUE
    }
    if (f[nxu] >= fractied) {
      lastknot <- xu[nxu - 1L]
      xs <- xs[xs < lastknot]
      nke <- nke - 1L
      overrideLast <- TRUE
    }
  }

  q_sorted <- function(v, probs) {
    nv <- length(v)
    if (nv == 0L) {
      return(rep(NA_real_, length(probs)))
    }
    idx <- 1 + (nv - 1) * probs
    lo <- floor(idx)
    hi <- ceiling(idx)
    qs <- v[lo]
    h <- idx - lo
    upd <- h > 0
    if (any(upd)) {
      qs[upd] <- (1 - h[upd]) * qs[upd] + h[upd] * v[hi[upd]]
    }
    qs
  }

  if (nke == 1L) {
    knots <- q_sorted(xs, 0.5)
  } else if (nxu <= nke) {
    knots <- xu
  } else {
    probs <- if (nke == 2L) {
      seq(0.5, 1 - outer, length.out = nke)
    } else {
      seq(outer, 1 - outer, length.out = nke)
    }
    knots <- q_sorted(xs, probs)
    if (length(unique(knots)) < min(nke, 3L)) {
      return(NULL)
    }
  }
  if (overrideFirst) {
    knots <- c(firstknot, knots)
  }
  if (overrideLast) {
    knots <- c(knots, lastknot)
  }
  knots <- sort(unique(knots))
  if (length(knots) != nk) {
    return(NULL)
  }
  unname(knots)
}

# Build term-label -> 1-based coefficient index map (in `coef(fit)`), matching
# `orm$assign` so dropped-level handling in `bootstrap_coef_positions()` works
# identically on `"mostr_fit"`.
mostr_build_term_assign <- function(Terms, col_assign, k) {
  term_labels <- attr(Terms, "term.labels")
  if (length(term_labels) == 0L) {
    return(stats::setNames(list(), character(0)))
  }
  out <- lapply(seq_along(term_labels), function(m) {
    as.integer(k + which(col_assign == m))
  })
  names(out) <- term_labels
  out
}

# Native proportional-odds cumulative logit fitter for `mostm(engine = "mostr")`.
mostm_fit_mostr <- function(
  setup,
  maxit = 30L,
  eps = 5e-4,
  gradtol = 1e-3,
  abstol = 1e10,
  minstepsize = 0.01,
  maxetastep = 15,
  scale = FALSE,
  initial = NULL,
  penalty = NULL,
  penalty.matrix = NULL,
  var.penalty = c("simple", "sandwich"),
  normwt = FALSE,
  na.action = stats::na.omit,
  linear.predictors = TRUE,
  ...,
  coefficients_only = FALSE,
  initial_override = NULL
) {
  formula <- setup$formula
  data <- setup$data
  subset_rows <- setup$subset_rows
  var_penalty <- match.arg(var.penalty)

  # Use treatment contrasts consistently for both unordered and ordered factors
  # so factor coefficients match `orm` and standard R treatment coding.
  old_contrasts <- options(
    contrasts = c(unordered = "contr.treatment", ordered = "contr.treatment")
  )
  on.exit(options(old_contrasts), add = TRUE)

  # 1. Subset `data` before `stats::model.frame()` so data-dependent basis
  #    terms (`splines::ns()`, `rms::rcs()`, `stats::poly()`) compute their
  #    knots strictly from the included rows (matching `rms::orm()` and
  #    bootstrap refits on `markov_refit_data`), rather than the full table.
  data_sub <- if (!is.null(subset_rows)) {
    data[mostm_subset_row_index(subset_rows, nrow(data)), , drop = FALSE]
  } else {
    data
  }
  mf_call <- list(
    quote(stats::model.frame),
    formula = formula,
    data = data_sub,
    na.action = na.action,
    drop.unused.levels = TRUE
  )
  if (!is.null(setup$prior_weight_column)) {
    mf_call$weights <- as.name(setup$prior_weight_column)
  }
  mf <- eval(as.call(mf_call), setup$eval_env)

  Terms <- attr(mf, "terms")
  if (terms_has_offset(Terms) || !is.null(stats::model.offset(mf))) {
    stop_unsupported_offset()
  }
  nact <- attr(mf, "na.action")
  Y <- stats::model.response(mf, "any")
  if (is.null(Y)) {
    mostr_abort("The model formula must have a response variable.")
  }
  if (NCOL(Y) > 1L) {
    mostr_abort(
      "`engine = \"mostr\"` requires a univariate ordinal response; matrix or ",
      "censored responses are not supported."
    )
  }
  weights <- stats::model.weights(mf)
  xlevels <- stats::.getXlevels(Terms, mf)

  mm <- stats::model.matrix(Terms, mf)
  mm_assign <- attr(mm, "assign")
  contrasts_attr <- attr(mm, "contrasts")

  has_intercept <- length(mm_assign) >= 1L && mm_assign[1L] == 0L
  if (has_intercept) {
    X_mat <- mm[, -1L, drop = FALSE]
    col_assign <- as.integer(mm_assign[-1L])
  } else {
    X_mat <- mm
    col_assign <- as.integer(mm_assign)
  }
  if (storage.mode(X_mat) != "double") {
    storage.mode(X_mat) <- "double"
  }
  xname <- colnames(X_mat) %||% character(0)
  n <- nrow(X_mat)
  p <- ncol(X_mat)
  if (n < 2L) {
    stop_failed_mostr_fit("fewer than two complete observations remain after removing missing values")
  }
  if (any(!is.finite(X_mat))) {
    stop_failed_mostr_fit("the design matrix contains non-finite values")
  }

  # Extract aligned `fit_data` directly from kept row indices without building
  # a second model frame.
  omitted <- na_action_omitted_rows(nact)
  if (length(omitted) == 0L && nrow(data_sub) == n) {
    fit_data <- data_sub
  } else {
    kept_idx <- seq_len(nrow(data_sub))
    if (length(omitted) > 0L) {
      kept_idx <- kept_idx[-omitted]
    }
    if (length(kept_idx) == n) {
      fit_data <- data_sub[kept_idx, , drop = FALSE]
    } else {
      fit_data <- markov_align_model_data(data_sub, mf)
    }
  }

  # 2. Penalty setup (native, zero `rms`).
  pen_info <- mostr_resolve_penalty(penalty, penalty.matrix, p, xname)
  penpres <- pen_info$penpres
  any_nonzero_pen <- pen_info$any_nonzero
  penalty_matrix <- pen_info$penalty_matrix

  # 3. Weights & scaling.
  wtpres <- length(weights) > 0L
  w_work <- if (wtpres) {
    w_num <- as.double(weights)
    if (isTRUE(normwt)) w_num * n / sum(w_num) else w_num
  } else {
    double()
  }

  scale_x <- isTRUE(scale)
  xbar <- NULL
  xsd <- NULL
  X_work <- X_mat
  penmat_work <- if (any_nonzero_pen) penalty_matrix else NULL
  if (p > 0L && !any_nonzero_pen) {
    # Unpenalized constant/all-zero columns (e.g., an absent factor level in a
    # bootstrap resample) are collinear with the intercepts and unidentifiable;
    # refusing them before the solver prevents LM damping from returning an
    # arbitrary zero slope.
    pos_idx <- if (wtpres) which(w_work > 0) else seq_len(n)
    if (length(pos_idx) < 2L) {
      stop_failed_mostr_fit("fewer than two observations have positive weight")
    }
    is_const <- vapply(
      seq_len(p),
      function(j) {
        col <- X_mat[pos_idx, j]
        all(col == col[1L])
      },
      logical(1)
    )
    if (any(is_const)) {
      stop_failed_mostr_fit(
        "a predictor column is constant (zero variance) and cannot be estimated"
      )
    }
  }
  if (scale_x && p > 0L) {
    xbar <- colMeans(X_mat)
    xc <- sweep(X_mat, 2L, xbar, "-")
    xsd <- sqrt(colSums(xc * xc) / (n - 1))
    if (any(!is.finite(xsd)) || any(xsd == 0)) {
      stop_failed_mostr_fit("a predictor column has zero variance and cannot be scaled")
    }
    X_work <- sweep(xc, 2L, xsd, "/")
    names(xbar) <- xname
    names(xsd) <- xname
    if (any_nonzero_pen) {
      penmat_work <- sweep(sweep(penalty_matrix, 1L, xsd, "/"), 2L, xsd, "/")
      storage.mode(penmat_work) <- "double"
    }
  }

  # 4. Recode Y and solve via native C++ Schur-Newton solver.
  rec <- mostr_recode_y(Y)
  y_int <- rec$y_int
  ylevels <- rec$ylevels
  k <- length(ylevels) - 1L
  kmid <- rec$kmid
  iname <- mostr_intercept_names(ylevels)
  coef_names <- c(iname, xname)
  yname <- all.vars(formula)[1L]

  init_vec <- initial_override %||%
    initial %||%
    (if (coefficients_only) markov_refit_initial_override() else NULL)
  if (!is.null(init_vec)) {
    init_vec <- as.double(init_vec)
    if (length(init_vec) != k + p) {
      init_vec <- double()
    } else if (scale_x && p > 0L) {
      b0 <- init_vec[-seq_len(k)]
      init_vec[seq_len(k)] <- init_vec[seq_len(k)] + sum(b0 * xbar)
      init_vec[-seq_len(k)] <- b0 * xsd
    }
  } else {
    init_vec <- double()
  }

  z <- mostr_solve_core(
    x = X_work,
    y_int = y_int,
    k = k,
    weights = w_work,
    penmat = penmat_work,
    initial = init_vec,
    maxit = as.integer(maxit),
    eps = as.double(eps),
    gradtol = as.double(gradtol),
    abstol = as.double(abstol),
    minstepsize = as.double(minstepsize),
    maxetastep = as.double(maxetastep),
    compute_info = !coefficients_only,
    compute_vcov = !coefficients_only && !scale_x,
    compute_lp = !coefficients_only && isTRUE(linear.predictors),
    kmid = kmid,
    scale_grad = scale_x,
    n_grad_scale = n
  )
  if (isTRUE(z$fail)) {
    stop_failed_mostr_fit()
  }

  kof <- z$coef
  info <- z$info
  v_orig <- z$vcov
  if (!is.null(v_orig)) {
    dimnames(v_orig) <- list(coef_names, coef_names)
  }
  if (scale_x && p > 0L) {
    betas <- kof[-seq_len(k)]
    kof[seq_len(k)] <- kof[seq_len(k)] - sum(betas * xbar / xsd)
    kof[-seq_len(k)] <- betas / xsd
    if (!is.null(info)) {
      info$scale <- list(mean = xbar, sd = xsd)
    }
  }
  names(kof) <- coef_names
  if (!is.null(info)) {
    info$iname <- iname
    info$xname <- xname
  }

  term_assign <- mostr_build_term_assign(Terms, col_assign, k)

  # 5. Fast bootstrap refit return (`coefficients_only = TRUE`).
  if (coefficients_only) {
    fit <- structure(
      list(
        call = NULL,
        formula = formula,
        terms = Terms,
        xlevels = xlevels,
        contrasts = contrasts_attr,
        assign = col_assign,
        term_assign = term_assign,
        na.action = nact,
        coefficients = kof,
        non.slopes = k,
        interceptRef = kmid,
        yunique = ylevels,
        freq = rec$freq,
        yname = yname,
        family = "logistic",
        var = NULL,
        orig.var = NULL,
        info.matrix = info,
        u = NULL,
        deviance = NULL,
        loglik = NULL,
        nobs = as.integer(n),
        df = as.integer(k + p),
        iter = as.integer(z$iter),
        fail = FALSE,
        linear.predictors = NULL,
        weights = if (wtpres) w_work,
        penalty = if (penpres) pen_info$penalty,
        penalty.matrix = if (any_nonzero_pen) penalty_matrix,
        var.from.info.matrix = NULL,
        effective.df.diagonal = NULL,
        xbar = if (scale_x && p > 0L) xbar,
        xsd = if (scale_x && p > 0L) xsd,
        x = X_mat,
        y = Y
      ),
      class = "mostr_fit"
    )
    return(list(fit = fit, fit_data = fit_data))
  }

  # 6. Full fit: deviance, loglik, model inverse information, and penalty info.
  sumwty <- if (wtpres) {
    vals <- as.numeric(tapply(w_work, factor(y_int, levels = seq_len(k + 1L)), sum))
    vals[is.na(vals)] <- 0
    vals
  } else {
    as.numeric(rec$freq)
  }
  sumwt <- sum(sumwty)
  pos_wty <- sumwty[sumwty > 0]
  llnull <- -2 * sum(pos_wty * log(pos_wty / sumwt))
  deviance <- c(intercepts = llnull, `intercepts+x` = z$deviance)
  loglik_val <- -0.5 * z$deviance

  fit_orig_var <- if (!is.null(v_orig)) {
    v_orig
  } else {
    orm_fast_invert_info(list(info.matrix = info))
  }
  if (!is.null(fit_orig_var)) {
    dimnames(fit_orig_var) <- list(coef_names, coef_names)
  }

  fit_var <- fit_orig_var
  var_from_info <- NULL
  eff_df_diag <- NULL
  if (penpres && !is.null(fit_orig_var)) {
    if (var_penalty == "sandwich") {
      var_from_info <- fit_orig_var
    }
    if (any_nonzero_pen && p > 0L) {
      b_idx <- (k + 1L):(k + p)
      V_bb <- fit_orig_var[b_idx, b_idx, drop = FALSE]
      dag <- c(rep(1, k), 1 - rowSums(penalty_matrix * V_bb))
      names(dag) <- coef_names
      eff_df_diag <- dag
      if (var_penalty == "sandwich") {
        V_col_b <- fit_orig_var[, b_idx, drop = FALSE]
        fit_var <- fit_orig_var - V_col_b %*% penalty_matrix %*% t(V_col_b)
        fit_var <- 0.5 * (fit_var + t(fit_var))
        dimnames(fit_var) <- list(coef_names, coef_names)
      }
    } else {
      eff_df_diag <- stats::setNames(rep(1, k + p), coef_names)
    }
  }

  lp <- if (isTRUE(linear.predictors)) {
    lp_val <- if (!is.null(z$lp)) {
      z$lp
    } else if (p > 0L) {
      as.vector(X_mat %*% kof[-seq_len(k)] + kof[kmid])
    } else {
      rep(kof[kmid], n)
    }
    names(lp_val) <- names(Y)
    if (k > 1L) {
      attr(lp_val, "intercepts") <- kmid
    }
    lp_val
  } else {
    NULL
  }

  fit <- structure(
    list(
      call = NULL,
      formula = formula,
      terms = Terms,
      xlevels = xlevels,
      contrasts = contrasts_attr,
      assign = col_assign,
      term_assign = term_assign,
      na.action = nact,
      coefficients = kof,
      non.slopes = k,
      interceptRef = kmid,
      yunique = ylevels,
      freq = rec$freq,
      yname = yname,
      family = "logistic",
      var = fit_var,
      orig.var = fit_orig_var,
      info.matrix = info,
      u = stats::setNames(z$u, coef_names),
      deviance = deviance,
      loglik = loglik_val,
      nobs = as.integer(n),
      df = as.integer(k + p),
      iter = as.integer(z$iter),
      fail = FALSE,
      linear.predictors = lp,
      weights = if (wtpres) w_work,
      penalty = if (penpres) pen_info$penalty,
      penalty.matrix = if (any_nonzero_pen) penalty_matrix,
      var.from.info.matrix = var_from_info,
      effective.df.diagonal = eff_df_diag,
      xbar = if (scale_x && p > 0L) xbar,
      xsd = if (scale_x && p > 0L) xsd,
      x = X_mat,
      y = Y
    ),
    class = "mostr_fit"
  )

  list(fit = fit, fit_data = fit_data)
}

# =============================================================================
# Prediction Design Builders for `"mostr_fit"` (Zero `rms` / `Design.attr`)
# =============================================================================

normalize_mostr_prediction_data <- function(model, newdata) {
  fitted_levels <- model$xlevels
  if (length(fitted_levels) == 0L) {
    return(newdata)
  }
  factors_with_fitted_levels(newdata, fitted_levels, "mostr")
}

mostr_model_matrix_with_terms <- function(
  model,
  newdata,
  include_intercept = TRUE
) {
  if (!inherits(model, "mostr_fit")) {
    mostr_abort("`mostr_model_matrix_with_terms()` requires a `mostr_fit` model.")
  }
  Terms <- stats::delete.response(stats::terms(model))
  newdata <- normalize_mostr_prediction_data(model, newdata)
  mf <- stats::model.frame(
    Terms,
    newdata,
    na.action = stats::na.pass,
    xlev = model$xlevels
  )
  mm <- stats::model.matrix(
    Terms,
    mf,
    contrasts.arg = if (length(model$contrasts)) model$contrasts else NULL
  )
  if (anyNA(mm)) {
    columns <- colnames(mm)[colSums(is.na(mm)) > 0]
    mostr_abort(
      "The design matrix has missing values in ",
      sum(rowSums(is.na(mm)) > 0),
      " of the ",
      nrow(mm),
      " prediction rows, in columns ",
      paste0("`", columns, "`", collapse = ", "),
      ". Supply prediction rows with a value of every column the model uses."
    )
  }
  mm_assign <- attr(mm, "assign")
  has_intercept <- length(mm_assign) >= 1L && mm_assign[1L] == 0L
  X_slopes <- if (has_intercept) mm[, -1L, drop = FALSE] else mm
  slope_assign <- if (has_intercept) as.integer(mm_assign[-1L]) else as.integer(mm_assign)

  expected_cols <- colnames(model$x) %||% character(0)
  if (!identical(colnames(X_slopes), expected_cols)) {
    if (length(expected_cols) == 0L && ncol(X_slopes) == 0L) {
      # Intercept-only model
    } else if (all(expected_cols %in% colnames(X_slopes))) {
      idx <- match(expected_cols, colnames(X_slopes))
      X_slopes <- X_slopes[, idx, drop = FALSE]
      slope_assign <- slope_assign[idx]
    } else {
      mostr_abort(
        "Could not reconstruct the `mostr_fit` design matrix. Missing columns: ",
        paste(setdiff(expected_cols, colnames(X_slopes)), collapse = ", "),
        "."
      )
    }
  }
  if (storage.mode(X_slopes) != "double") {
    storage.mode(X_slopes) <- "double"
  }
  if (include_intercept) {
    X_out <- cbind("(Intercept)" = 1, X_slopes)
    col_assign <- c(0L, slope_assign)
  } else {
    X_out <- X_slopes
    col_assign <- slope_assign
  }
  list(X = X_out, assign = col_assign, terms = Terms)
}

mostr_model_matrix <- function(model, newdata, include_intercept = TRUE) {
  mostr_model_matrix_with_terms(
    model,
    newdata,
    include_intercept = include_intercept
  )$X
}

predict_mostr_response_markov <- function(object, newdata) {
  if (mostr_is_nonpo_fit(object)) {
    return(mostr_nonpo_predict_probs(object, newdata = newdata))
  }
  Gamma <- get_effective_coefs(object)
  X <- mostr_model_matrix(object, newdata, include_intercept = TRUE)
  X <- X[, colnames(Gamma), drop = FALSE]
  probs <- lp_to_probs(X %*% t(Gamma), nrow(Gamma))
  colnames(probs) <- as_state_labels(object$yunique)
  probs
}

# =============================================================================
# Native Cluster-Robust Sandwich Covariance for `"mostr_fit"`
# =============================================================================

mostr_stored_covariance_valid <- function(model, cluster = NULL) {
  metadata <- orm_robust_metadata(model)
  if (
    !inherits(model, "mostr_fit") ||
      is.null(metadata) ||
      !identical(metadata$backend, "mostr") ||
      !identical(metadata$implementation, "mostr::robcov_mostr") ||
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

validate_robcov_mostr_fit <- function(fit) {
  if (!inherits(fit, "mostr_fit")) {
    mostr_abort("`fit` must be a `mostr_fit` object.")
  }
  if (isTRUE(fit$fail)) {
    stop_failed_mostr_fit()
  }
  if (!identical(fit$family, "logistic")) {
    mostr_abort(
      "`robcov_mostr()` supports only proportional-odds logistic `mostr_fit` objects."
    )
  }
  if (is.null(fit$x) || is.null(fit$y)) {
    mostr_abort("`mostr_fit` robust covariance requires stored `x` and `y`.")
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
      "`mostr_fit` coefficients must be finite and have unique, non-missing names."
    )
  }
  coefficients
}

mostr_model_bread <- function(fit) {
  coefficients <- stats::coef(fit)
  penalized <- orm_fit_is_penalized(fit)
  requested_penalty_variance <- fit$call$var.penalty
  requested_sandwich <- !is.null(requested_penalty_variance) &&
    identical(as.character(requested_penalty_variance)[1L], "sandwich")
  sandwich_penalty <- penalized &&
    (!is.null(fit$var.from.info.matrix) || requested_sandwich)

  if (sandwich_penalty && is.null(fit$var.from.info.matrix)) {
    mostr_abort(
      "The penalized `mostr_fit` used `var.penalty = \"sandwich\"` but does ",
      "not retain the inverse-sensitivity matrix in `var.from.info.matrix`."
    )
  }

  source <- "info.matrix"
  if (sandwich_penalty) {
    bread <- fit$var.from.info.matrix
    source <- "var.from.info.matrix"
  } else if (!is.null(fit$orig.var)) {
    bread <- fit$orig.var
    source <- "orig.var"
  } else {
    bread <- orm_fast_invert_info(fit)
  }
  if (is.null(bread)) {
    mostr_abort(
      "Could not obtain the model-based covariance for the `mostr_fit` object."
    )
  }
  dimnames(bread) <- list(names(coefficients), names(coefficients))
  bread <- validate_coef_vcov(coefficients, bread, arg = "mostr model bread")

  symmetry_error <- max(abs(bread - t(bread))) / max(1, max(abs(bread)))
  if (!is.finite(symmetry_error) || symmetry_error > 1e-8) {
    mostr_abort("`mostr model bread` is not numerically symmetric.")
  }
  if (!markov_correlation_positive_definite(bread)) {
    mostr_abort("`mostr model bread` must be positive definite.")
  }

  list(bread = bread, source = source)
}

robcov_mostr <- function(
  fit,
  cluster = NULL,
  type = c("HC0", "HC1"),
  cadjust = NULL
) {
  if (markov_is_path_fit(fit)) {
    return(robcov_mostr_paths(
      fit,
      cluster = cluster,
      type = type,
      cadjust = cadjust
    ))
  }
  coefficients <- validate_robcov_mostr_fit(fit)
  type <- match.arg(type)
  n <- nrow(fit$x)
  p <- length(coefficients)
  if (!identical(length(fit$y), n)) {
    mostr_abort(
      "Stored `mostr_fit` `x` and `y` components have inconsistent row counts."
    )
  }

  weights <- orm_case_weights(fit, n)
  weighted <- any(weights != 1)
  represented <- weights > 0
  n_represented <- sum(represented)
  if (n_represented == 0L) {
    mostr_abort(
      "Robust covariance requires at least one positive-weight fitted row."
    )
  }

  if (mostr_is_nonpo_fit(fit)) {
    n_clusters <- NULL
    if (!is.null(cluster)) {
      cluster <- align_cluster_orm(fit, cluster, n)
      if (anyNA(cluster)) {
        mostr_abort(
          "'cluster' contains missing values after alignment with the fitted data."
        )
      }
      represented_cluster <- cluster[represented]
      n_clusters <- length(unique(represented_cluster))
      if (n_clusters < 2L) {
        mostr_abort(
          "Cluster-robust covariance requires at least two clusters represented ",
          "by positive-weight rows."
        )
      }
    }
    if (is.null(cadjust)) {
      cadjust <- !is.null(cluster)
    }
    if (!is.logical(cadjust) || length(cadjust) != 1L || is.na(cadjust)) {
      mostr_abort("`cadjust` must be TRUE or FALSE.")
    }
    assembled <- mostr_nonpo_assemble_vcov(
      fit = fit,
      type = type,
      cadjust = cadjust,
      n_clusters = n_clusters,
      n_represented = n_represented,
      unconditional_vcov = isTRUE(fit$nonpo_fit_info$unconditional_vcov)
    )
    result <- fit
    result$var <- assembled$vcov
    result$var_internal <- assembled$vcov_internal
    result$clusterInfo <- list(
      name = if (is.null(cluster)) NULL else "cluster",
      n = n_clusters %||% n_represented
    )
    attr(result, "markov_robust_covariance") <- list(
      implementation = "mostr::robcov_mostr",
      backend = "mostr",
      cluster = cluster,
      type = type,
      cadjust = cadjust,
      adjustment_factor = assembled$adjustment_factor,
      n_rows = n,
      n_represented_rows = n_represented,
      n_parameters = p,
      n_clusters = n_clusters,
      bread_convention = "wood_hybrid_unconditional",
      weighted = weighted,
      penalty_gradient_removed = TRUE,
      covariance_identity = assembled$vcov
    )
    return(result)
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
    mostr_abort("Observation-level `mostr_fit` scores are incomplete or misaligned.")
  }

  penalty_gradient <- orm_penalty_gradient(fit, coefficients)
  if (!is.null(penalty_gradient)) {
    sandwich_scores <- sweep(
      sandwich_scores,
      2L,
      penalty_gradient / nrow(sandwich_scores)
    )
  }
  if (is.null(cadjust)) {
    cadjust <- !is.null(cluster)
  }
  if (!is.logical(cadjust) || length(cadjust) != 1L || is.na(cadjust)) {
    mostr_abort("`cadjust` must be TRUE or FALSE.")
  }

  bread_result <- mostr_model_bread(fit)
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
    implementation = "mostr::robcov_mostr",
    backend = "mostr",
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

# =============================================================================
# S3 Methods for `"mostr_fit"`
# =============================================================================

#' Methods for native `mostr_fit` models
#'
#' Standard R extractor, prediction, and summary methods for cumulative-logit
#' models fitted by [mostm()] with `engine = "mostr"`, including pure
#' proportional-odds models and models with penalized `s()` smooths or
#' `non_po` log-spacing terms.
#'
#' @param object,x,formula A `mostr_fit` object returned by
#'   `mostm(..., engine = "mostr")`.
#' @param newdata Optional data frame for [stats::predict()] or
#'   [stats::model.matrix()]. When `NULL`, uses the fitted design matrix.
#' @param type Type of prediction for `predict.mostr_fit()`:
#'   * `"lp"` (default): cumulative log-odds matrix with one column per
#'     threshold (`y >= state`).
#'   * `"fitted"`: cumulative probability matrix \eqn{P(Y \ge j)}.
#'   * `"fitted.ind"`: state probability matrix \eqn{P(Y = j)} with one column
#'     per fitted state.
#' @param digits Minimum number of significant digits to print.
#' @param signif.stars Logical; print significance stars in
#'   `print.summary.mostr_fit()`.
#' @param ... Additional arguments (currently ignored or forwarded to base
#'   methods).
#'
#' @return
#' * `coef()`: named numeric vector of fitted parameters: baseline
#'   cumulative-logit intercepts (`"Intercept"` for 2 states or
#'   `"y>=<state>"` for 3 or more states), location slopes (including any `s()`
#'   smooth basis coefficients), and, when `non_po` is supplied, `non_po`
#'   log-spacing shift coefficients.
#' * `vcov()`: covariance matrix on the same parameter scale as `coef()`
#'   (patient-clustered robust covariance when stored on the fit, including
#'   smoothing-parameter uncertainty for REML penalized fits, otherwise the
#'   model-based inverse information). When `s()` or `non_po` is used, the
#'   covariance of the baseline intercepts is propagated from the internal
#'   unconstrained log-spacing covariance by the exact Jacobian, while MVN
#'   simulation in [inferences()] continues to sample on the unconstrained
#'   log-spacing scale so thresholds never cross.
#' * `logLik()`: an object of class `"logLik"` with attributes `df` and `nobs`.
#' * `nobs()`: integer number of fitted rows.
#' * `terms()`, `formula()`: the model `terms` or `formula`.
#' * `model.frame()`, `model.matrix()`: the model frame or location design matrix.
#' * `predict()`: numeric matrix of cumulative log-odds, cumulative
#'   probabilities, or state probabilities.
#' * `summary()`: an object of class `"summary.mostr_fit"` with a coefficient
#'   table (`Estimate`, `Std. Error`, `z value`, `Pr(>|z|)`) and, when `s()` or
#'   `non_po` terms are present, a per-term effective-degrees-of-freedom and
#'   smoothing-parameter table.
#' * `print()`: returns `x` invisibly.
#'
#' @name mostr_fit-methods
#' @aliases mostr_fit
NULL

#' @rdname mostr_fit-methods
#' @export
coef.mostr_fit <- function(object, ...) {
  object$coefficients
}

#' @rdname mostr_fit-methods
#' @export
vcov.mostr_fit <- function(object, ...) {
  v <- object$var %||% object$orig.var %||% orm_fast_invert_info(object)
  if (is.null(v)) {
    mostr_abort("No covariance matrix is stored on this `mostr_fit` object.")
  }
  v
}

#' @rdname mostr_fit-methods
#' @export
logLik.mostr_fit <- function(object, ...) {
  val <- object$loglik
  if (is.null(val)) {
    mostr_abort("Log-likelihood is not available on this `mostr_fit` object.")
  }
  structure(
    as.numeric(val),
    df = as.integer(object$df),
    nobs = as.integer(object$nobs),
    class = "logLik"
  )
}

#' @rdname mostr_fit-methods
#' @export
nobs.mostr_fit <- function(object, ...) {
  as.integer(object$nobs %||% nrow(object$x))
}

#' @rdname mostr_fit-methods
#' @export
terms.mostr_fit <- function(x, ...) {
  x$terms
}

#' @rdname mostr_fit-methods
#' @export
formula.mostr_fit <- function(x, ...) {
  x$formula
}

#' @rdname mostr_fit-methods
#' @export
model.frame.mostr_fit <- function(formula, ...) {
  data <- markov_model_data(formula)
  if (is.data.frame(data) && !is.null(formula$terms)) {
    return(stats::model.frame(
      formula$terms,
      data = data,
      xlev = formula$xlevels,
      na.action = stats::na.pass
    ))
  }
  stats::model.frame.default(formula, ...)
}

#' @rdname mostr_fit-methods
#' @export
model.matrix.mostr_fit <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) {
    return(cbind("(Intercept)" = rep(1, nrow(object$x)), object$x))
  }
  if (mostr_is_nonpo_fit(object)) {
    X_loc <- mostr_nonpo_eval_design(object, newdata)$X_loc
    return(cbind("(Intercept)" = rep(1, nrow(X_loc)), X_loc))
  }
  mostr_model_matrix(object, newdata = newdata, include_intercept = TRUE)
}

#' @rdname mostr_fit-methods
#' @export
predict.mostr_fit <- function(
  object,
  newdata = NULL,
  type = c("lp", "fitted.ind", "fitted"),
  ...
) {
  type <- match.arg(type)
  if (mostr_is_nonpo_fit(object)) {
    eta <- mostr_nonpo_predict_eta(object, newdata = newdata)
    if (type == "lp") {
      return(eta)
    }
    if (type == "fitted") {
      return(stats::plogis(eta))
    }
    probs <- lp_to_probs(eta, ncol(eta))
    colnames(probs) <- as_state_labels(object$yunique)
    rownames(probs) <- rownames(eta)
    return(probs)
  }
  X <- if (is.null(newdata)) {
    cbind("(Intercept)" = rep(1, nrow(object$x)), object$x)
  } else {
    mostr_model_matrix(object, newdata = newdata, include_intercept = TRUE)
  }
  Gamma <- get_effective_coefs(object)
  X <- X[, colnames(Gamma), drop = FALSE]
  eta <- X %*% t(Gamma)
  M <- nrow(Gamma)
  colnames(eta) <- names(stats::coef(object))[seq_len(M)]
  rownames(eta) <- rownames(X)

  if (type == "lp") {
    return(eta)
  }
  if (type == "fitted") {
    return(stats::plogis(eta))
  }
  probs <- lp_to_probs(eta, M)
  colnames(probs) <- as_state_labels(object$yunique)
  rownames(probs) <- rownames(X)
  probs
}

mostr_print_smooth_table <- function(tbl, phi = NULL, digits = 3L) {
  if (!is.data.frame(tbl) || nrow(tbl) == 0L) {
    return(invisible(NULL))
  }
  cat("Smooth and non-PO terms:\n")
  disp <- data.frame(
    Part = tbl$part,
    Term = tbl$term,
    `edf / max_k` = sprintf("%.2f / %d", tbl$edf, tbl$max_k),
    sp = tbl$sp,
    Method = tbl$method,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  print(disp, row.names = FALSE, right = FALSE)
  if (!is.null(phi) && is.finite(phi)) {
    cat(sprintf("Quasi-REML clustering dispersion (phi): %.3f\n", phi))
  }
  cat("\n")
  invisible(NULL)
}

#' @rdname mostr_fit-methods
#' @export
print.mostr_fit <- function(
  x,
  digits = max(3L, getOption("digits") - 3L),
  ...
) {
  cat("\nMarkov Ordinal State Transition Model (engine = \"mostr\")\n\n")
  if (!is.null(x$call)) {
    cat("Call:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  }
  cat(
    "Observations:", x$nobs,
    " | States:", length(x$yunique),
    if (!is.null(x$clusterInfo$n)) paste0(" | Clusters: ", x$clusterInfo$n) else "",
    " | Log-likelihood:", format(x$loglik, digits = digits),
    if (mostr_is_nonpo_fit(x)) {
      paste0(
        " | Effective df: ",
        format(x$df, digits = digits),
        " | Iterations: ",
        x$iter,
        " (outer: ",
        x$iter_outer %||% 0L,
        ")"
      )
    } else {
      paste0(" | Iterations: ", x$iter)
    },
    "\n\n",
    sep = ""
  )
  if (mostr_is_nonpo_fit(x)) {
    mostr_print_smooth_table(x$smooth_summary, phi = x$phi, digits = digits)
  }
  cat("Coefficients:\n")
  print.default(format(stats::coef(x), digits = digits), print.gap = 2L, quote = FALSE)
  cat("\n")
  invisible(x)
}

#' @rdname mostr_fit-methods
#' @export
summary.mostr_fit <- function(object, ...) {
  beta <- stats::coef(object)
  V <- stats::vcov(object)
  se <- sqrt(pmax(0, diag(V)))
  z_val <- beta / se
  p_val <- 2 * stats::pnorm(-abs(z_val))
  coef_table <- cbind(
    Estimate = beta,
    `Std. Error` = se,
    `z value` = z_val,
    `Pr(>|z|)` = p_val
  )
  rownames(coef_table) <- names(beta)

  rob_meta <- orm_robust_metadata(object)
  structure(
    list(
      call = object$call,
      formula = object$formula,
      non_po = object$non_po,
      is_nonpo = mostr_is_nonpo_fit(object),
      smooth_summary = object$smooth_summary,
      phi = object$phi,
      unconditional_vcov = isTRUE(object$nonpo_fit_info$unconditional_vcov),
      iter_outer = object$iter_outer,
      coefficients = coef_table,
      nobs = object$nobs,
      n_states = length(object$yunique),
      yunique = object$yunique,
      freq = object$freq,
      non.slopes = object$non.slopes,
      loglik = object$loglik,
      deviance = object$deviance,
      df = object$df,
      iter = object$iter,
      robust = !is.null(rob_meta),
      robust_type = rob_meta$type,
      robust_cadjust = rob_meta$cadjust,
      n_clusters = rob_meta$n_clusters
    ),
    class = "summary.mostr_fit"
  )
}

#' @rdname mostr_fit-methods
#' @export
print.summary.mostr_fit <- function(
  x,
  digits = max(3L, getOption("digits") - 3L),
  signif.stars = getOption("show.signif.stars"),
  ...
) {
  cat("\nMarkov Ordinal State Transition Model (engine = \"mostr\")\n\n")
  if (!is.null(x$call)) {
    cat("Call:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  }
  cat(
    "Observations:", x$nobs,
    " | States:", x$n_states,
    if (!is.null(x$n_clusters)) paste0(" | Clusters: ", x$n_clusters) else "",
    " | Log-likelihood:", format(x$loglik, digits = digits),
    if (isTRUE(x$is_nonpo)) {
      paste0(
        " | Effective df: ",
        format(x$df, digits = digits),
        " | Iterations: ",
        x$iter,
        " (outer: ",
        x$iter_outer %||% 0L,
        ")"
      )
    } else {
      paste0(" | Iterations: ", x$iter)
    },
    "\n",
    sep = ""
  )
  if (isTRUE(x$robust)) {
    se_label <- if (isTRUE(x$is_nonpo)) {
      if (isTRUE(x$unconditional_vcov)) {
        "cluster-robust Wood-unconditional"
      } else {
        "cluster-robust Wood-hybrid"
      }
    } else {
      "cluster-robust"
    }
    cat(
      "Standard errors: ",
      se_label,
      " (",
      x$robust_type %||% "HC0",
      if (isTRUE(x$robust_cadjust)) ", cadjust = TRUE" else ", cadjust = FALSE",
      ")\n",
      sep = ""
    )
  } else {
    cat("Standard errors: model-based\n")
  }
  if (isTRUE(x$is_nonpo)) {
    cat("\n")
    mostr_print_smooth_table(x$smooth_summary, phi = x$phi, digits = digits)
  }
  cat("\nCoefficients:\n")
  stats::printCoefmat(
    x$coefficients,
    digits = digits,
    signif.stars = signif.stars,
    na.print = "NA",
    ...
  )
  cat("\n")
  invisible(x)
}
