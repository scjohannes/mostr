# Penalized splines `s()` and guaranteed non-crossing log-spacing partial
# proportional odds (`non_po = ~ ...`) for `engine = "mostr"`.
#
# `s()` is parsed strictly as a formula special from the AST and is NEVER
# exported, so `mostr` never masks `mgcv::s()` or `brms::s()`.
#
# Parameterization (matching `src/mostr_nonpo.cpp` and `src/sops_fast.cpp`):
#   theta = [alpha_mid (1), beta (p_loc), delta (G), gamma (p_npo)]
# where M = K - 1 thresholds, G = K - 2 >= 0 adjacent spacings, and `kmid` is
# the 1-based anchor threshold index in 1..M.
# For each observation i and spacing g = 1..G:
#   u_{i,g} = delta_g + sum_t sum_{r,b} Z_{t,ir} * W_{t,rb} * B_{t,gb}
#   Delta_{i,g} = exp(u_{i,g}) > 0
#   eta_{i, kmid} = alpha_mid + x_loc_i^T beta
#   eta_{i, m} = eta_{i, m+1} + Delta_{i, m}     (m < kmid)
#   eta_{i, m} = eta_{i, m-1} - Delta_{i, m-1}   (m > kmid)
# Because Delta_{i,g} > 0 identically, thresholds can never cross and predicted
# state probabilities are guaranteed non-negative everywhere, including under
# extreme extrapolation and MVN draws.

mostr_is_nonpo_fit <- function(model) {
  inherits(model, "mostr_fit") && isTRUE(model$is_nonpo)
}

# Canonical cumulative-logit intercept names matching pure-PO `mostr_fit` / `orm`:
# `"Intercept"` for binary outcomes (K = 2, M = 1) and `"y>=<label>"` for K >= 3.
mostr_intercept_names <- function(ylevels) {
  labs <- as_state_labels(ylevels)
  M <- length(labs) - 1L
  if (M == 1L) "Intercept" else paste0("y>=", labs[-1L])
}

mostr_nonpo_public_names <- function(spec, ylevels) {
  c(mostr_intercept_names(ylevels), spec$loc_names, spec$gamma_names)
}

mostr_nonpo_internal_names <- function(spec, ylevels) {
  labs <- as_state_labels(ylevels)
  anchor_name <- if (spec$M == 1L) {
    "Intercept"
  } else {
    paste0("y>=", labs[spec$kmid + 1L])
  }
  delta_names <- if (spec$G > 0L) paste0("log_gap_", seq_len(spec$G)) else character(0)
  c(anchor_name, spec$loc_names, delta_names, spec$gamma_names)
}

# Transform internal unconstrained `theta = [alpha_mid, beta, delta_1..G, gamma]`
# to public `[y>=2..y>=K, beta, gamma]` (or `["Intercept", beta]` for K = 2).
# Accepts either a length-P_tot numeric vector or a [P_tot x D] matrix.
mostr_nonpo_theta_to_public <- function(theta, spec, ylevels = NULL) {
  M <- spec$M
  G <- spec$G
  p_loc <- spec$p_loc
  p_npo <- spec$p_npo
  kmid <- spec$kmid
  P <- spec$P_tot

  if (is.matrix(theta)) {
    D <- ncol(theta)
    out <- matrix(0.0, nrow = P, ncol = D)
    out[kmid, ] <- as.double(theta[1L, ])
    if (G > 0L) {
      gaps <- exp(theta[1L + p_loc + seq_len(G), , drop = FALSE])
      if (kmid > 1L) {
        for (m in seq(kmid - 1L, 1L, by = -1L)) {
          out[m, ] <- out[m + 1L, ] + gaps[m, ]
        }
      }
      if (kmid < M) {
        for (m in seq(kmid + 1L, M, by = 1L)) {
          out[m, ] <- out[m - 1L, ] - gaps[m - 1L, ]
        }
      }
    }
    if (p_loc > 0L) {
      out[M + seq_len(p_loc), ] <- theta[1L + seq_len(p_loc), , drop = FALSE]
    }
    if (p_npo > 0L) {
      out[(M + p_loc + 1L):P, ] <- theta[(1L + p_loc + G + 1L):P, , drop = FALSE]
    }
    if (!is.null(ylevels)) {
      rownames(out) <- mostr_nonpo_public_names(spec, ylevels)
    }
    colnames(out) <- colnames(theta)
    return(out)
  }

  th <- as.double(theta)
  alpha <- numeric(M)
  alpha[kmid] <- th[1L]
  if (G > 0L) {
    gaps <- exp(th[1L + p_loc + seq_len(G)])
    if (kmid > 1L) {
      for (m in seq(kmid - 1L, 1L, by = -1L)) {
        alpha[m] <- alpha[m + 1L] + gaps[m]
      }
    }
    if (kmid < M) {
      for (m in seq(kmid + 1L, M, by = 1L)) {
        alpha[m] <- alpha[m - 1L] - gaps[m - 1L]
      }
    }
  }
  beta <- if (p_loc > 0L) th[1L + seq_len(p_loc)] else numeric(0)
  gamma <- if (p_npo > 0L) th[(1L + p_loc + G + 1L):P] else numeric(0)
  out <- c(alpha, beta, gamma)
  if (!is.null(ylevels)) {
    names(out) <- mostr_nonpo_public_names(spec, ylevels)
  }
  out
}

# Inverse map: public `[y>=2..y>=K, beta, gamma]` -> internal unconstrained
# `[alpha_mid, beta, delta_1..G, gamma]`. Refuses non-decreasing thresholds.
mostr_nonpo_public_to_theta <- function(theta_pub, spec, ylevels = NULL) {
  M <- spec$M
  G <- spec$G
  p_loc <- spec$p_loc
  p_npo <- spec$p_npo
  kmid <- spec$kmid
  P <- spec$P_tot

  th <- as.double(theta_pub)
  if (length(th) != P) {
    mostr_abort(
      "Length of coefficients (",
      length(th),
      ") does not match number of model parameters (",
      P,
      ")."
    )
  }
  alpha <- th[seq_len(M)]
  delta <- if (G > 0L) {
    gaps <- alpha[seq_len(G)] - alpha[seq_len(G) + 1L]
    if (any(!is.finite(gaps)) || any(gaps <= 0)) {
      mostr_abort(
        "Cumulative-logit intercepts must be strictly decreasing ",
        "(`y>=2 > y>=3 > ... > y>=K`) for non-PO / smooth `mostr_fit` models."
      )
    }
    log(gaps)
  } else {
    numeric(0)
  }
  alpha_mid <- alpha[kmid]
  beta <- if (p_loc > 0L) th[M + seq_len(p_loc)] else numeric(0)
  gamma <- if (p_npo > 0L) th[(M + p_loc + 1L):P] else numeric(0)
  out <- c(alpha_mid, beta, delta, gamma)
  if (!is.null(ylevels)) {
    names(out) <- mostr_nonpo_internal_names(spec, ylevels)
  }
  out
}

# Exact Jacobian J = d(theta_public) / d(theta_internal) [P_tot x P_tot].
mostr_nonpo_public_jacobian <- function(theta_int, spec, ylevels = NULL) {
  P <- spec$P_tot
  M <- spec$M
  G <- spec$G
  p_loc <- spec$p_loc
  p_npo <- spec$p_npo
  kmid <- spec$kmid

  J <- matrix(0.0, nrow = P, ncol = P)
  J[seq_len(M), 1L] <- 1.0
  if (G > 0L) {
    gaps <- exp(as.double(theta_int[1L + p_loc + seq_len(G)]))
    for (g in seq_len(G)) {
      col_g <- 1L + p_loc + g
      if (g < kmid) {
        J[seq_len(g), col_g] <- gaps[g]
      } else {
        J[(g + 1L):M, col_g] <- -gaps[g]
      }
    }
  }
  if (p_loc > 0L) {
    idx_loc <- seq_len(p_loc)
    J[cbind(M + idx_loc, 1L + idx_loc)] <- 1.0
  }
  if (p_npo > 0L) {
    idx_npo <- seq_len(p_npo)
    J[cbind(M + p_loc + idx_npo, 1L + p_loc + G + idx_npo)] <- 1.0
  }
  if (!is.null(ylevels)) {
    dimnames(J) <- list(
      mostr_nonpo_public_names(spec, ylevels),
      mostr_nonpo_internal_names(spec, ylevels)
    )
  }
  J
}

# Exact inverse Jacobian J^{-1} = d(theta_internal) / d(theta_public) [P_tot x P_tot].
mostr_nonpo_inv_jacobian <- function(theta_int, spec, ylevels = NULL) {
  P <- spec$P_tot
  M <- spec$M
  G <- spec$G
  p_loc <- spec$p_loc
  p_npo <- spec$p_npo
  kmid <- spec$kmid

  J_inv <- matrix(0.0, nrow = P, ncol = P)
  J_inv[1L, kmid] <- 1.0
  if (p_loc > 0L) {
    idx_loc <- seq_len(p_loc)
    J_inv[cbind(1L + idx_loc, M + idx_loc)] <- 1.0
  }
  if (G > 0L) {
    inv_gaps <- exp(-as.double(theta_int[1L + p_loc + seq_len(G)]))
    for (g in seq_len(G)) {
      row_g <- 1L + p_loc + g
      J_inv[row_g, g] <- inv_gaps[g]
      J_inv[row_g, g + 1L] <- -inv_gaps[g]
    }
  }
  if (p_npo > 0L) {
    idx_npo <- seq_len(p_npo)
    J_inv[cbind(1L + p_loc + G + idx_npo, M + p_loc + idx_npo)] <- 1.0
  }
  if (!is.null(ylevels)) {
    dimnames(J_inv) <- list(
      mostr_nonpo_internal_names(spec, ylevels),
      mostr_nonpo_public_names(spec, ylevels)
    )
  }
  J_inv
}

# Symmetrize and clip tiny negative round-off eigenvalues on a PSD covariance.
mostr_clip_psd_vcov <- function(V) {
  V <- 0.5 * (V + t(V))
  eig_v <- eigen(V, symmetric = TRUE)
  if (min(eig_v$values) < 0) {
    V <- eig_v$vectors %*% (pmax(eig_v$values, 0) * t(eig_v$vectors))
    V <- 0.5 * (V + t(V))
  }
  V
}

# Blockwise exact Jacobian covariance map: only the M threshold rows/columns
# transform (`J_aa`), while all slope, smooth, and non-PO entries are copied
# verbatim without dense BLAS multiplication so near-degenerate smooth
# eigenvalues suffer zero floating-point drift on public <-> internal roundtrips.
mostr_nonpo_vcov_block_map <- function(V, J_aa, src_int, dst_int, src_other, dst_other) {
  P <- nrow(V)
  out <- matrix(0.0, nrow = P, ncol = P)
  if (length(src_other) > 0L) {
    out[dst_other, dst_other] <- V[src_other, src_other, drop = FALSE]
    V_io <- J_aa %*% V[src_int, src_other, drop = FALSE]
    out[dst_int, dst_other] <- V_io
    out[dst_other, dst_int] <- t(V_io)
  }
  V_ii <- J_aa %*% V[src_int, src_int, drop = FALSE] %*% t(J_aa)
  out[dst_int, dst_int] <- 0.5 * (V_ii + t(V_ii))
  mostr_clip_psd_vcov(out)
}

mostr_nonpo_vcov_to_public <- function(V_int, theta_int, spec, ylevels = NULL) {
  M <- spec$M
  G <- spec$G
  p_loc <- spec$p_loc
  p_npo <- spec$p_npo
  kmid <- spec$kmid
  P <- spec$P_tot

  J_aa <- matrix(0.0, nrow = M, ncol = M)
  J_aa[, 1L] <- 1.0
  if (G > 0L) {
    gaps <- exp(as.double(theta_int[1L + p_loc + seq_len(G)]))
    for (g in seq_len(G)) {
      if (g < kmid) {
        J_aa[seq_len(g), 1L + g] <- gaps[g]
      } else {
        J_aa[(g + 1L):M, 1L + g] <- -gaps[g]
      }
    }
  }
  src_int <- c(1L, if (G > 0L) 1L + p_loc + seq_len(G) else integer(0))
  dst_int <- seq_len(M)
  src_other <- c(
    if (p_loc > 0L) 1L + seq_len(p_loc) else integer(0),
    if (p_npo > 0L) (1L + p_loc + G + 1L):P else integer(0)
  )
  dst_other <- if (length(src_other) > 0L) (M + 1L):P else integer(0)

  V_pub <- mostr_nonpo_vcov_block_map(V_int, J_aa, src_int, dst_int, src_other, dst_other)
  if (!is.null(ylevels)) {
    pub_names <- mostr_nonpo_public_names(spec, ylevels)
    dimnames(V_pub) <- list(pub_names, pub_names)
  }
  V_pub
}

mostr_nonpo_vcov_to_internal <- function(V_pub, theta_int, spec, ylevels = NULL) {
  M <- spec$M
  G <- spec$G
  p_loc <- spec$p_loc
  p_npo <- spec$p_npo
  kmid <- spec$kmid
  P <- spec$P_tot

  J_aa_inv <- matrix(0.0, nrow = M, ncol = M)
  J_aa_inv[1L, kmid] <- 1.0
  if (G > 0L) {
    inv_gaps <- exp(-as.double(theta_int[1L + p_loc + seq_len(G)]))
    for (g in seq_len(G)) {
      J_aa_inv[1L + g, g] <- inv_gaps[g]
      J_aa_inv[1L + g, g + 1L] <- -inv_gaps[g]
    }
  }
  src_int <- seq_len(M)
  dst_int <- c(1L, if (G > 0L) 1L + p_loc + seq_len(G) else integer(0))
  src_other <- if (p_loc + p_npo > 0L) (M + 1L):P else integer(0)
  dst_other <- c(
    if (p_loc > 0L) 1L + seq_len(p_loc) else integer(0),
    if (p_npo > 0L) (1L + p_loc + G + 1L):P else integer(0)
  )

  V_int <- mostr_nonpo_vcov_block_map(V_pub, J_aa_inv, src_int, dst_int, src_other, dst_other)
  if (!is.null(ylevels)) {
    int_names <- mostr_nonpo_internal_names(spec, ylevels)
    dimnames(V_int) <- list(int_names, int_names)
  }
  V_int
}

mostr_nonpo_internal_coef <- function(model) {
  if (!is.null(model$theta_internal)) {
    return(model$theta_internal)
  }
  mostr_nonpo_public_to_theta(
    stats::coef(model),
    spec = model$nonpo_spec,
    ylevels = model$yunique
  )
}

mostr_model_internal_coef <- function(model) {
  if (mostr_is_nonpo_fit(model)) {
    return(mostr_nonpo_internal_coef(model))
  }
  if (inherits(model, "bmostr_fit")) {
    return(apply(model$draws_theta, 2L, stats::median))
  }
  get_coef(model)
}

mostr_nonpo_internal_vcov <- function(model) {
  if (mostr_stored_covariance_valid(model) && !is.null(model$var_internal)) {
    return(model$var_internal)
  }
  V_pub <- get_vcov_robust(model)
  mostr_nonpo_vcov_to_internal(
    V_pub = V_pub,
    theta_int = mostr_nonpo_internal_coef(model),
    spec = model$nonpo_spec,
    ylevels = model$yunique
  )
}

# Resolve a user- or internal-supplied parameter vector to internal unconstrained
# `[alpha_mid, beta, delta_1..G, gamma]` layout for a non-PO `mostr_fit` or
# `bmostr_fit`.
mostr_nonpo_resolve_theta_internal <- function(theta, object) {
  spec <- object$nonpo_spec
  ylevels <- object$yunique
  int_names <- mostr_nonpo_internal_names(spec, ylevels)
  pub_names <- mostr_nonpo_public_names(spec, ylevels)
  if (length(theta) != spec$P_tot) {
    mostr_abort(
      "Length of new_coefs (",
      length(theta),
      ") does not match number of model coefficients (",
      spec$P_tot,
      ")"
    )
  }
  nms <- names(theta)
  if (spec$G == 0L) {
    if (!is.null(nms) && !identical(nms, pub_names)) {
      if (setequal(nms, pub_names)) {
        theta <- theta[pub_names]
      } else {
        mostr_abort(
          "Coefficient names do not match the model. Expected: ",
          paste(pub_names, collapse = ", "),
          "."
        )
      }
    }
    out <- as.double(theta)
    names(out) <- int_names
    return(out)
  }
  if (!is.null(nms)) {
    if (identical(nms, int_names)) {
      out <- as.double(theta)
      names(out) <- int_names
      return(out)
    }
    if (identical(nms, pub_names)) {
      return(mostr_nonpo_public_to_theta(theta, spec, ylevels = ylevels))
    }
    if (setequal(nms, pub_names)) {
      return(mostr_nonpo_public_to_theta(theta[pub_names], spec, ylevels = ylevels))
    }
    if (setequal(nms, int_names)) {
      out <- as.double(theta[int_names])
      names(out) <- int_names
      return(out)
    }
    mostr_abort(
      "Coefficient names do not match the model. Expected: ",
      paste(pub_names, collapse = ", "),
      "."
    )
  }
  # Unnamed vectors follow the public `coef(model)` ordering.
  mostr_nonpo_public_to_theta(theta, spec, ylevels = ylevels)
}

mostr_nonpo_edf_to_public <- function(edf_int, spec, ylevels) {
  M <- spec$M
  G <- spec$G
  p_loc <- spec$p_loc
  p_npo <- spec$p_npo
  P <- spec$P_tot
  edf_beta <- if (p_loc > 0L) edf_int[1L + seq_len(p_loc)] else numeric(0)
  edf_gamma <- if (p_npo > 0L) edf_int[(1L + p_loc + G + 1L):P] else numeric(0)
  # Intercepts (`alpha_mid` and `delta_1..G`) are never penalized, so each of
  # the M derived baseline thresholds carries 1 effective degree of freedom.
  stats::setNames(
    c(rep(1.0, M), edf_beta, edf_gamma),
    mostr_nonpo_public_names(spec, ylevels)
  )
}

# =============================================================================
# Formula AST Detection & Validation for `s()` and `non_po`
# =============================================================================

# Return all calls to `s(...)` (bare or namespace-qualified) on the RHS of a
# formula. Bare `s(...)` is the `mostr` formula special; qualified calls like
# `mgcv::s(...)` or `mostr::s(...)` are rejected with a clear message.
formula_smooth_special_calls <- function(formula) {
  if (!inherits(formula, "formula")) {
    return(list())
  }
  formula_rhs_calls(formula, "s")
}

formula_has_smooth_special <- function(formula) {
  length(formula_smooth_special_calls(formula)) > 0L
}

mostm_check_smooth_and_nonpo <- function(formula, non_po, engine) {
  s_calls <- formula_smooth_special_calls(formula)
  if (length(s_calls) > 0L) {
    if (!engine %in% c("mostr", "bmostr")) {
      alt <- if (engine == "vglm") "`splines::ns()`" else "`rms::rcs()`"
      mostr_abort(
        "Penalized smooth terms `s()` are only supported for ",
        "`engine = \"mostr\"` and `engine = \"bmostr\"`. For `engine = \"",
        engine,
        "\"`, use ",
        alt,
        " or switch to `engine = \"mostr\"` or `engine = \"bmostr\"`."
      )
    }
    qualified <- Filter(function(cl) !is.name(cl[[1L]]), s_calls)
    if (length(qualified) > 0L) {
      mostr_abort(
        "Write penalized smooth terms as bare `s(...)` without a package ",
        "prefix (found `",
        deparse1(qualified[[1L]]),
        "`)."
      )
    }
  }

  if (is.null(non_po)) {
    return(invisible(NULL))
  }

  if (!engine %in% c("mostr", "bmostr")) {
    advice <- switch(
      engine,
      orm = paste0(
        "`rms::orm()` fits only proportional-odds models; use ",
        "`engine = \"mostr\"` or `engine = \"bmostr\"` with `non_po = ~ ...`, ",
        "`engine = \"vglm\"` with ",
        "`family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ ...)`, ",
        "or `engine = \"blrm\"` with `ppo = ~ ...` and `cppo = ...`."
      ),
      vglm = paste0(
        "For `engine = \"vglm\"`, specify non-proportional-odds terms with ",
        "`family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ ...)` ",
        "or `constraints`."
      ),
      blrm = paste0(
        "For `engine = \"blrm\"`, specify partial proportional-odds terms ",
        "with `ppo = ~ ...` together with `cppo = ...`."
      )
    )
    mostr_abort(
      "`non_po` is only supported for `engine = \"mostr\"` and ",
      "`engine = \"bmostr\"`. ",
      advice
    )
  }

  if (!inherits(non_po, "formula") || length(non_po) != 2L) {
    mostr_abort(
      "`non_po` must be a one-sided formula, for example `non_po = ~ tx` or ",
      "`non_po = ~ tx + s(time)`."
    )
  }

  if (terms_has_offset(stats::terms(non_po, specials = "offset"))) {
    mostr_abort("Offsets are not supported in `non_po`.")
  }
  bad_re <- formula_rhs_calls(non_po, c("cluster", "mix_re", "strat"))
  if (length(bad_re) > 0L) {
    mostr_abort(
      "`",
      deparse1(bad_re[[1L]]),
      "` is not allowed inside `non_po`."
    )
  }
  npo_s_calls <- formula_smooth_special_calls(non_po)
  qualified_npo <- Filter(function(cl) !is.name(cl[[1L]]), npo_s_calls)
  if (length(qualified_npo) > 0L) {
    mostr_abort(
      "Write smooth terms in `non_po` as bare `s(...)` without a package ",
      "prefix (found `",
      deparse1(qualified_npo[[1L]]),
      "`)."
    )
  }

  rhs_vars <- if (length(formula) >= 3L) {
    all.vars(formula[[3L]])
  } else {
    character(0)
  }
  # A `k` or `sp` variable inside `s()` in `non_po` is a setting, not a column,
  # so it need not appear in `formula`.
  npo_vars <- mostr_data_vars(non_po[[2L]])
  missing_in_formula <- setdiff(npo_vars, rhs_vars)
  if (length(missing_in_formula) > 0L) {
    mostr_abort(
      "Every variable in `non_po` must also appear on the right-hand side of ",
      "`formula`. Not found in `formula`: ",
      paste0("`", missing_in_formula, "`", collapse = ", "),
      "."
    )
  }

  invisible(NULL)
}

# Parse a single `s(x, k = NULL, sp = NULL)` AST call.
mostr_parse_s_call <- function(call_expr, eval_env, where = "formula") {
  if (!is.call(call_expr) || !is.name(call_expr[[1L]]) || as.character(call_expr[[1L]]) != "s") {
    mostr_abort("Internal error: expected bare `s(...)` call.")
  }
  args <- as.list(call_expr)[-1L]
  if (length(args) < 1L) {
    mostr_abort("`s()` in `", where, "` requires a predictor variable, e.g. `s(time)`.")
  }
  arg_names <- names(args)
  if (is.null(arg_names)) {
    arg_names <- rep("", length(args))
  }
  allowed <- c("", "x", "k", "sp")
  unknown <- setdiff(arg_names, allowed)
  if (length(unknown) > 0L) {
    mostr_abort(
      "Unsupported argument",
      if (length(unknown) > 1L) "s" else "",
      " in `",
      deparse1(call_expr),
      "`: ",
      paste0("`", unknown, "`", collapse = ", "),
      ". `s()` accepts `(x, k = NULL, sp = NULL)`."
    )
  }

  # Match positional / named arguments cleanly.
  x_expr <- NULL
  k_expr <- NULL
  sp_expr <- NULL
  pos_idx <- which(arg_names == "")
  if ("x" %in% arg_names) {
    x_expr <- args[["x"]]
  } else if (length(pos_idx) >= 1L) {
    x_expr <- args[[pos_idx[1L]]]
    pos_idx <- pos_idx[-1L]
  }
  if (is.null(x_expr)) {
    mostr_abort("`s()` in `", where, "` requires a predictor variable `x`.")
  }
  if ("k" %in% arg_names) {
    k_expr <- args[["k"]]
  } else if (length(pos_idx) >= 1L) {
    k_expr <- args[[pos_idx[1L]]]
    pos_idx <- pos_idx[-1L]
  }
  if ("sp" %in% arg_names) {
    sp_expr <- args[["sp"]]
  } else if (length(pos_idx) >= 1L) {
    sp_expr <- args[[pos_idx[1L]]]
    pos_idx <- pos_idx[-1L]
  }
  if (length(pos_idx) > 0L) {
    mostr_abort(
      "Too many positional arguments in `",
      deparse1(call_expr),
      "`. `s()` accepts `(x, k = NULL, sp = NULL)`."
    )
  }

  k_val <- if (!is.null(k_expr)) eval(k_expr, envir = eval_env) else NULL
  sp_val <- if (!is.null(sp_expr)) eval(sp_expr, envir = eval_env) else NULL

  list(
    call = call_expr,
    label = deparse1(call_expr),
    x_expr = x_expr,
    x_label = deparse1(x_expr),
    k = k_val,
    sp = sp_val
  )
}

# Walk an expression tree and replace every unique bare `s(...)` call with a
# synthetic placeholder symbol (`prefix` + index), returning the rewritten
# expression and the list of unique `s(...)` calls in encounter order.
mostr_rewrite_s_calls <- function(expr, prefix = ".__mostr_s_") {
  calls <- list()
  keys <- character(0)
  placeholders <- character(0)

  walk <- function(node) {
    if (!is.call(node)) {
      return(node)
    }
    if (is.name(node[[1L]]) && identical(as.character(node[[1L]]), "s")) {
      key <- deparse1(node)
      hit <- match(key, keys)
      if (is.na(hit)) {
        idx <- length(keys) + 1L
        ph <- paste0(prefix, idx, "__")
        keys <<- c(keys, key)
        placeholders <<- c(placeholders, ph)
        calls[[idx]] <<- node
        return(as.name(ph))
      }
      return(as.name(placeholders[hit]))
    }
    for (i in seq_along(node)[-1L]) {
      node[[i]] <- walk(node[[i]])
    }
    node
  }

  rewritten <- walk(expr)
  list(
    expr = rewritten,
    calls = calls,
    keys = keys,
    placeholders = placeholders
  )
}

# Variables an expression reads from the data. Inside a bare `s(...)` only the
# predictor `x` (named, or the first positional argument) is data; `k` and `sp`
# are settings, often held in a variable of the caller's environment. Taking
# them as data columns made `s(time, k = kk)` fail in the model frame with
# "variable lengths differ (found for 'kk')".
mostr_data_vars <- function(expr) {
  if (inherits(expr, "formula")) {
    return(as.character(unique(unlist(lapply(as.list(expr)[-1L], mostr_data_vars)))))
  }
  if (!is.call(expr)) {
    return(all.vars(expr))
  }
  if (is.name(expr[[1L]]) && identical(as.character(expr[[1L]]), "s")) {
    args <- as.list(expr)[-1L]
    arg_names <- names(args) %||% rep("", length(args))
    x_expr <- if ("x" %in% arg_names) {
      args[["x"]]
    } else if (any(arg_names == "")) {
      args[[which(arg_names == "")[1L]]]
    } else {
      NULL
    }
    return(if (is.null(x_expr)) character(0) else all.vars(x_expr))
  }
  as.character(unique(unlist(lapply(as.list(expr)[-1L], mostr_data_vars))))
}

# =============================================================================
# Orthogonalized Natural Cubic Spline Basis (1D) & State-Axis Basis B_t
# =============================================================================

# Compute exact integrated squared second derivative matrix Omega for a natural
# cubic spline `splines::ns(x, knots = iknots, Boundary.knots = bknots)`.
# Because B_a(t) is cubic on each knot interval [t_j, t_{j+1}], B_a''(t) is
# linear on each interval and is recovered to machine precision from values at
# the interval's four equidistant points (0, 1/3, 2/3, 1).
mostr_ns_second_deriv_penalty <- function(iknots, bknots) {
  all_knots <- c(bknots[1L], iknots, bknots[2L])
  n_seg <- length(all_knots) - 1L
  df <- length(all_knots) - 1L
  Omega <- matrix(0, nrow = df, ncol = df)

  for (j in seq_len(n_seg)) {
    t0 <- all_knots[j]
    t3 <- all_knots[j + 1L]
    h <- t3 - t0
    if (h <= 0) {
      next
    }
    pts <- c(t0, t0 + h / 3, t0 + 2 * h / 3, t3)
    B <- unname(as.matrix(splines::ns(
      pts,
      knots = iknots,
      Boundary.knots = bknots,
      intercept = FALSE
    )))
    inv_h2 <- 1 / (h * h)
    a <- (18 * B[1L, ] - 45 * B[2L, ] + 36 * B[3L, ] - 9 * B[4L, ]) * inv_h2
    b <- (-9 * B[1L, ] + 36 * B[2L, ] - 45 * B[3L, ] + 18 * B[4L, ]) * inv_h2
    Omega <- Omega +
      (h / 6) * (2 * tcrossprod(a) + tcrossprod(a, b) + tcrossprod(b, a) + 2 * tcrossprod(b))
  }
  0.5 * (Omega + t(Omega))
}

# Choose `n_int` strictly increasing interior knots inside `(bknots[1], bknots[2])`.
# Prefers empirical quantiles of `x`, falling back to quantiles of `unique(x)`
# whenever ties cause duplicate or boundary-colliding knots.
mostr_choose_interior_knots <- function(x, n_int, bknots) {
  if (n_int <= 0L) {
    return(numeric(0))
  }
  probs <- seq(0, 1, length.out = n_int + 2L)[-c(1L, n_int + 2L)]
  cand <- unname(stats::quantile(x, probs = probs, names = FALSE, type = 7L))
  eps <- 1e-10 * max(1, bknots[2L] - bknots[1L])
  valid <- function(kn) {
    length(kn) == n_int &&
      all(is.finite(kn)) &&
      kn[1L] > bknots[1L] + eps &&
      kn[n_int] < bknots[2L] - eps &&
      all(diff(kn) > eps)
  }
  if (valid(cand)) {
    return(as.double(cand))
  }
  ux <- sort(unique(x))
  cand2 <- unname(stats::quantile(ux, probs = probs, names = FALSE, type = 7L))
  if (valid(cand2)) {
    return(as.double(cand2))
  }
  # Final fallback: evenly spaced strictly inside (bknots[1], bknots[2]).
  as.double(seq(bknots[1L], bknots[2L], length.out = n_int + 2L)[-c(1L, n_int + 2L)])
}

# Fit a 1D orthogonalized natural cubic spline basis:
#   - column 1 (`.lin`): centered and unit-SD linear `(x - x_mean) / x_sd`
#   - columns 2..(1 + m) (`.c1` .. `.cm`): `m = k_eff - 2` curved modes
#     orthogonal to `[1, x_lin]`, with exact identity roughness penalty `I_m`
#     and average column variance normalized to 1.
# When `n_cols_out == 1L` (used for `s(time, k = c(1, k_state))` in `non_po`),
# returns only the 1 centered/scaled linear column (`m = 0L`).
mostr_fit_smooth_1d <- function(
  x,
  label,
  x_label,
  k_basis,
  sp = NULL,
  linear_only = FALSE
) {
  if (is.factor(x) || is.character(x) || is.logical(x) || !is.numeric(x)) {
    mostr_abort(
      "`",
      label,
      "` fits a smooth spline across numeric values, so `",
      x_label,
      "` must be numeric with at least 3 distinct values. ",
      "Include binary or categorical variables directly without `s()`."
    )
  }
  x <- as.double(x)
  if (any(!is.finite(x))) {
    mostr_abort("`", x_label, "` in `", label, "` contains non-finite values.")
  }
  ux <- sort(unique(x))
  n_u <- length(ux)
  x_mean <- mean(x)
  x_sd <- stats::sd(x)
  if (!is.finite(x_sd) || x_sd <= 0) {
    mostr_abort("`", x_label, "` in `", label, "` is constant and cannot be smoothed.")
  }

  if (isTRUE(linear_only)) {
    x_lin <- (x - x_mean) / x_sd
    spec <- list(
      label = label,
      x_label = x_label,
      linear_only = TRUE,
      x_mean = x_mean,
      x_sd = x_sd,
      bknots = range(x),
      iknots = numeric(0),
      k_eff = 2L,
      m = 0L,
      T_mat = NULL,
      C_U = NULL,
      scale_c = 1,
      sp = sp,
      colnames = ".lin"
    )
    mat <- matrix(x_lin, ncol = 1L, dimnames = list(NULL, ".lin"))
    return(list(spec = spec, basis = mat))
  }

  if (n_u < 3L) {
    mostr_abort(
      "`",
      label,
      "` fits a smooth spline across numeric values, so `",
      x_label,
      "` must have at least 3 distinct values (found ",
      n_u,
      "). Include binary or 2-level variables directly without `s()`."
    )
  }

  k_eff <- min(as.integer(k_basis), n_u)
  if (k_eff < 3L) {
    k_eff <- 3L
  }
  df <- k_eff - 1L
  m <- k_eff - 2L
  bknots <- range(x)
  iknots <- mostr_choose_interior_knots(x, m, bknots)

  B_raw <- unname(as.matrix(splines::ns(
    x,
    knots = iknots,
    Boundary.knots = bknots,
    intercept = FALSE
  )))
  Omega <- mostr_ns_second_deriv_penalty(iknots, bknots)
  eig <- eigen(Omega, symmetric = TRUE)
  d_pos <- eig$values[seq_len(m)]
  V_pos <- eig$vectors[, seq_len(m), drop = FALSE]

  # Stabilize eigenvector signs deterministically (largest-magnitude entry > 0)
  # so basis columns are identical across BLAS implementations.
  for (j in seq_len(m)) {
    v <- V_pos[, j]
    pivot <- which.max(abs(v))
    if (v[pivot] < 0) {
      V_pos[, j] <- -v
    }
  }
  d_floor <- max(max(d_pos) * 1e-12, .Machine$double.eps)
  d_pos <- pmax(d_pos, d_floor)
  T_mat <- V_pos %*% diag(1 / sqrt(d_pos), nrow = m, ncol = m)

  x_lin <- (x - x_mean) / x_sd
  U_raw <- B_raw %*% T_mat
  A <- cbind(1, x_lin)
  C_U <- qr.solve(A, U_raw)
  U_orth <- U_raw - A %*% C_U

  col_vars <- apply(U_orth, 2L, stats::var)
  scale_c <- sqrt(mean(col_vars))
  if (!is.finite(scale_c) || scale_c <= 0) {
    scale_c <- 1
  }
  U_final <- U_orth / scale_c

  cn <- c(".lin", paste0(".c", seq_len(m)))
  mat <- cbind(x_lin, U_final)
  colnames(mat) <- cn

  spec <- list(
    label = label,
    x_label = x_label,
    linear_only = FALSE,
    x_mean = x_mean,
    x_sd = x_sd,
    bknots = as.double(bknots),
    iknots = as.double(iknots),
    k_eff = as.integer(k_eff),
    m = as.integer(m),
    T_mat = T_mat,
    C_U = C_U,
    scale_c = as.double(scale_c),
    sp = sp,
    colnames = cn
  )
  list(spec = spec, basis = mat)
}

mostr_eval_smooth_1d <- function(spec, x_new) {
  x_new <- as.double(x_new)
  x_lin <- (x_new - spec$x_mean) / spec$x_sd
  if (isTRUE(spec$linear_only) || spec$m == 0L) {
    return(matrix(x_lin, ncol = 1L, dimnames = list(NULL, spec$colnames)))
  }
  B_new <- unname(as.matrix(splines::ns(
    x_new,
    knots = spec$iknots,
    Boundary.knots = spec$bknots,
    intercept = FALSE
  )))
  U_new <- (B_new %*% spec$T_mat - cbind(1, x_lin) %*% spec$C_U) / spec$scale_c
  out <- cbind(x_lin, U_new)
  colnames(out) <- spec$colnames
  out
}

# Build the state-axis basis B_t [G x k_s] and normalized full-rank penalty
# S_state [k_s x k_s] (mean diagonal = 1, shrinking all the way to 0 = pure PO).
#   - k_state >= G: B_t = I_G (recovers smooth curves AND exact 1-2 threshold
#     steps with zero basis truncation error).
#   - k_state == 1: B_t = 1_G (exact 1-df location-scale tilt).
#   - 1 < k_state < G:
#       * k_state >= 4: cubic B-spline with intercept = TRUE on [0, 1]
#       * k_state %in% c(2, 3): smoothest k_state eigenfunctions of S_gap
mostr_build_state_basis <- function(G, k_state) {
  G <- as.integer(G)
  if (G < 1L) {
    mostr_abort("Internal error: state-axis basis requires G = K - 2 >= 1.")
  }
  k_s <- min(G, max(1L, as.integer(k_state)))

  # Base G x G ridge + 1st-difference penalty normalized to mean diagonal = 1.
  # Ridge 0.25 keeps the constant location-scale mode well-conditioned (~8x
  # cheaper than alternating jagged modes) while still shrinking to 0 under PO.
  if (G == 1L) {
    S_gap <- matrix(1, nrow = 1L, ncol = 1L)
  } else {
    D1 <- matrix(0, nrow = G - 1L, ncol = G)
    for (j in seq_len(G - 1L)) {
      D1[j, j] <- -1
      D1[j, j + 1L] <- 1
    }
    S_raw <- crossprod(D1) + diag(0.25, nrow = G, ncol = G)
    S_gap <- S_raw / mean(diag(S_raw))
  }

  if (k_s == G) {
    B_t <- diag(1, nrow = G, ncol = G)
    S_state <- S_gap
  } else if (k_s == 1L) {
    B_t <- matrix(1, nrow = G, ncol = 1L)
    S_state <- matrix(1, nrow = 1L, ncol = 1L)
  } else if (k_s >= 4L) {
    g_pos <- seq(0, 1, length.out = G)
    B_t <- unname(as.matrix(splines::bs(
      g_pos,
      df = k_s,
      degree = 3L,
      intercept = TRUE
    )))
    S_raw <- crossprod(B_t, S_gap %*% B_t)
    S_raw <- 0.5 * (S_raw + t(S_raw))
    S_state <- S_raw / mean(diag(S_raw))
  } else {
    # k_s in {2, 3}: smoothest k_s eigenfunctions of S_gap (constant, linear,
    # quadratic across threshold spacings).
    eig <- eigen(S_gap, symmetric = TRUE)
    pick <- seq(G, G - k_s + 1L)
    V <- eig$vectors[, pick, drop = FALSE]
    for (j in seq_len(k_s)) {
      v <- V[, j]
      # Make constant mode positive and higher modes start negative-to-positive.
      if (j == 1L) {
        if (sum(v) < 0) v <- -v
      } else {
        if (v[G] < v[1L]) v <- -v
      }
      V[, j] <- v
    }
    B_t <- V * sqrt(G)
    S_raw <- crossprod(B_t, S_gap %*% B_t)
    S_raw <- 0.5 * (S_raw + t(S_raw))
    S_state <- S_raw / mean(diag(S_raw))
  }

  storage.mode(B_t) <- "double"
  storage.mode(S_state) <- "double"
  list(B = B_t, S = S_state, k_state = as.integer(k_s))
}

# =============================================================================
# Unified Design & Penalty Builder for `formula` + `non_po`
# =============================================================================

# Validate a scalar or vector `sp` argument.
mostr_validate_sp_arg <- function(sp, label, max_len = 1L, allow_na = FALSE) {
  if (is.null(sp)) {
    return(NULL)
  }
  if (
    !is.numeric(sp) ||
      length(sp) < 1L ||
      length(sp) > max_len ||
      any(!is.na(sp) & (!is.finite(sp) | sp < 0)) ||
      (!allow_na && anyNA(sp))
  ) {
    mostr_abort(
      "`sp` in `",
      label,
      "` must be a non-negative finite numeric value",
      if (max_len > 1L) paste0(" (or length-", max_len, " vector)"),
      "."
    )
  }
  as.double(sp)
}

mostr_validate_k_arg <- function(k, label, min_val = 1L, max_len = 1L) {
  if (is.null(k)) {
    return(NULL)
  }
  if (
    !is.numeric(k) ||
      length(k) < 1L ||
      length(k) > max_len ||
      any(!is.finite(k)) ||
      any(k != as.integer(k)) ||
      any(k < min_val)
  ) {
    mostr_abort(
      "`k` in `",
      label,
      "` must be ",
      if (max_len == 1L) "a single integer" else paste0("1 or ", max_len, " integers"),
      " >= ",
      min_val,
      "."
    )
  }
  as.integer(k)
}

# Clean placeholder names (`.__mostr_s_1__`) back to readable `s(...)` labels.
mostr_restore_placeholder_names <- function(nms, placeholders, labels) {
  out <- nms
  for (i in seq_along(placeholders)) {
    out <- gsub(placeholders[i], labels[i], out, fixed = TRUE)
  }
  out
}

# Build the complete design specification (`loc_spec` + `npo_spec` + `S_list`)
# on complete-case fitting data `fit_data`.
mostr_build_nonpo_design <- function(
  formula,
  non_po,
  fit_data,
  K,
  kmid,
  eval_env,
  non_po_sp = NULL,
  penalty = NULL,
  penalty.matrix = NULL
) {
  n <- nrow(fit_data)
  M <- K - 1L
  G <- K - 2L

  if (!is.null(non_po) && G < 1L) {
    mostr_abort(
      "`non_po` requires at least 3 observed outcome states (2 thresholds). ",
      "A 2-state outcome has only one threshold, so proportional odds holds ",
      "automatically."
    )
  }

  # --- 1. Main `formula` (`X_loc` + location smooth penalties) ---
  rw_loc <- mostr_rewrite_s_calls(formula[[3L]], prefix = ".__mostr_s_")
  loc_formula_rhs <- stats::as.formula(
    call("~", rw_loc$expr),
    env = environment(formula) %||% eval_env
  )

  loc_eval_df <- fit_data
  loc_smooth_specs <- list()
  for (j in seq_along(rw_loc$calls)) {
    parsed <- mostr_parse_s_call(rw_loc$calls[[j]], eval_env, where = "formula")
    k_req <- mostr_validate_k_arg(parsed$k, parsed$label, min_val = 3L, max_len = 1L)
    sp_req <- mostr_validate_sp_arg(parsed$sp, parsed$label, max_len = 1L)
    x_vec <- eval(parsed$x_expr, envir = fit_data, enclos = eval_env)
    n_u <- if (is.numeric(x_vec) && !is.factor(x_vec)) {
      length(unique(x_vec[is.finite(x_vec)]))
    } else {
      0L
    }
    k_use <- if (is.null(k_req)) min(10L, max(3L, n_u)) else k_req
    fitted_s <- mostr_fit_smooth_1d(
      x = x_vec,
      label = parsed$label,
      x_label = parsed$x_label,
      k_basis = k_use,
      sp = sp_req,
      linear_only = FALSE
    )
    fitted_s$spec$placeholder <- rw_loc$placeholders[j]
    fitted_s$spec$x_expr <- parsed$x_expr
    loc_smooth_specs[[rw_loc$placeholders[j]]] <- fitted_s$spec
    loc_eval_df[[rw_loc$placeholders[j]]] <- fitted_s$basis
  }

  mf_loc <- stats::model.frame(
    loc_formula_rhs,
    data = loc_eval_df,
    na.action = stats::na.pass,
    drop.unused.levels = TRUE
  )
  Terms_loc <- attr(mf_loc, "terms")
  xlevels_loc <- stats::.getXlevels(Terms_loc, mf_loc)
  mm_loc <- stats::model.matrix(Terms_loc, mf_loc)
  mm_assign <- attr(mm_loc, "assign")
  contrasts_loc <- attr(mm_loc, "contrasts")
  has_int <- length(mm_assign) >= 1L && mm_assign[1L] == 0L
  X_loc <- if (has_int) mm_loc[, -1L, drop = FALSE] else mm_loc
  col_assign_loc <- if (has_int) as.integer(mm_assign[-1L]) else as.integer(mm_assign)
  storage.mode(X_loc) <- "double"
  p_loc <- ncol(X_loc)
  raw_loc_names <- colnames(X_loc) %||% character(0)
  loc_labels <- vapply(loc_smooth_specs, function(s) s$label, character(1))
  clean_loc_names <- mostr_restore_placeholder_names(
    raw_loc_names,
    rw_loc$placeholders,
    loc_labels
  )
  if (p_loc > 0L) {
    colnames(X_loc) <- clean_loc_names
  }
  if (any(!is.finite(X_loc))) {
    stop_failed_mostr_fit("the location design matrix contains non-finite values")
  }

  # Collect location penalty blocks from smooth main effects & interactions.
  factors_loc <- attr(Terms_loc, "factors")
  term_labels_loc <- attr(Terms_loc, "term.labels") %||% character(0)
  S_list <- list()
  sp_init <- double(0)
  sp_fixed_mask <- logical(0)
  smooth_meta <- list()

  add_penalty_block <- function(
    idx0,
    S_mat,
    sp_val,
    is_fixed,
    term_label,
    part,
    component,
    all_idx0 = idx0,
    max_k = length(all_idx0),
    k_state = NA_integer_,
    k_var = NA_integer_
  ) {
    storage.mode(S_mat) <- "double"
    S_list[[length(S_list) + 1L]] <<- list(
      idx = as.integer(idx0),
      S = S_mat
    )
    sp_init <<- c(sp_init, as.double(sp_val))
    sp_fixed_mask <<- c(sp_fixed_mask, isTRUE(is_fixed))
    smooth_meta[[length(smooth_meta) + 1L]] <<- list(
      sp_index = length(S_list),
      term_label = term_label,
      part = part,
      component = component,
      idx0 = as.integer(idx0),
      all_idx0 = as.integer(all_idx0),
      max_k = as.integer(max_k),
      k_state = as.integer(k_state),
      k_var = as.integer(k_var),
      fixed = isTRUE(is_fixed)
    )
  }

  if (length(term_labels_loc) > 0L && length(loc_smooth_specs) > 0L) {
    fac_rownames <- rownames(factors_loc)
    for (tm in seq_along(term_labels_loc)) {
      t_cols <- which(col_assign_loc == tm)
      if (length(t_cols) == 0L) {
        next
      }
      f_rows <- which(factors_loc[, tm] > 0L)
      row_nms <- fac_rownames[f_rows]
      s_hits <- intersect(row_nms, names(loc_smooth_specs))
      if (length(s_hits) == 0L) {
        next
      }
      clean_tm <- mostr_restore_placeholder_names(
        term_labels_loc[tm],
        rw_loc$placeholders,
        loc_labels
      )
      if (length(f_rows) == 1L && length(s_hits) == 1L) {
        # Main smooth `s(x)`: column 1 (.lin) unpenalized, columns 2..end (.c*)
        # penalized with exact identity penalty I_m (shrinking toward linear).
        sp_spec <- loc_smooth_specs[[s_hits[1L]]]
        if (length(t_cols) >= 2L) {
          pen_cols <- t_cols[-1L]
          # 0-based index into theta: theta[0] = alpha_mid, theta[1..p_loc] = beta
          idx0 <- as.integer(pen_cols)
          all_idx0 <- as.integer(t_cols)
          is_fix <- !is.null(sp_spec$sp)
          add_penalty_block(
            idx0 = idx0,
            S_mat = diag(1, nrow = length(idx0), ncol = length(idx0)),
            sp_val = if (is_fix) sp_spec$sp else 1.0,
            is_fixed = is_fix,
            term_label = clean_tm,
            part = "formula",
            component = "smooth",
            all_idx0 = all_idx0,
            max_k = length(all_idx0)
          )
        }
      } else {
        # Interaction involving `s(x)` (e.g., `tx:s(time)` or `grp:s(time)`):
        # penalize BOTH linear and curved interaction deviations toward 0 so the
        # interaction collapses cleanly to zero when absent.
        idx0 <- as.integer(t_cols)
        fixed_sps <- unlist(lapply(s_hits, function(h) loc_smooth_specs[[h]]$sp))
        is_fix <- length(fixed_sps) > 0L
        sp_val <- if (is_fix) fixed_sps[1L] else 1.0
        add_penalty_block(
          idx0 = idx0,
          S_mat = diag(1, nrow = length(idx0), ncol = length(idx0)),
          sp_val = sp_val,
          is_fixed = is_fix,
          term_label = clean_tm,
          part = "formula",
          component = "smooth_interaction",
          all_idx0 = idx0,
          max_k = length(idx0)
        )
      }
    }
  }

  # Optional user-supplied `penalty` / `penalty.matrix` on location slopes.
  pen_info <- mostr_resolve_penalty(penalty, penalty.matrix, p_loc, clean_loc_names)
  if (isTRUE(pen_info$any_nonzero) && p_loc > 0L) {
    add_penalty_block(
      idx0 = seq_len(p_loc),
      S_mat = pen_info$penalty_matrix,
      sp_val = 1.0,
      is_fixed = TRUE,
      term_label = "user_penalty",
      part = "formula",
      component = "user_penalty",
      all_idx0 = seq_len(p_loc),
      max_k = p_loc
    )
  }

  # --- 2. `non_po = ~ ...` (`Z_npo`, `term_B_list`, and non-PO penalties) ---
  if (!is.null(non_po_sp)) {
    non_po_sp <- mostr_validate_sp_arg(non_po_sp, "non_po_sp", max_len = 1L)
  }

  Z_npo <- matrix(numeric(0), nrow = n, ncol = 0L)
  storage.mode(Z_npo) <- "double"
  term_z_start <- integer(0)
  term_z_len <- integer(0)
  term_B_list <- list()
  npo_term_specs <- list()
  npo_s_specs <- list()
  npo_bare_scales <- list()
  Terms_npo <- NULL
  xlevels_npo <- list()
  contrasts_npo <- NULL
  rw_npo <- NULL
  gamma_names <- character(0)

  if (!is.null(non_po)) {
    rw_npo <- mostr_rewrite_s_calls(non_po[[2L]], prefix = ".__mostr_ns_")
    npo_formula_rhs <- stats::as.formula(
      call("~", rw_npo$expr),
      env = environment(non_po) %||% eval_env
    )
    npo_eval_df <- fit_data

    for (j in seq_along(rw_npo$calls)) {
      parsed <- mostr_parse_s_call(rw_npo$calls[[j]], eval_env, where = "non_po")
      ph <- rw_npo$placeholders[j]
      v <- eval(parsed$x_expr, envir = fit_data, enclos = eval_env)
      is_cont <- is.numeric(v) && !is.factor(v) &&
        length(unique(v[is.finite(v)])) >= 3L

      if (!is_cont) {
        # Binary or categorical inside `s(tx, k = 5)` in `non_po`: overrides
        # state-axis basis dimension `k_state`.
        if (!is.null(parsed$k) && length(parsed$k) > 1L) {
          mostr_abort(
            "`",
            parsed$label,
            "` in `non_po`: `",
            parsed$x_label,
            "` is binary or categorical, so `k` must be a single integer ",
            "(the maximum basis size across states, e.g. `s(",
            parsed$x_label,
            ", k = 5)`)."
          )
        }
        k_req <- mostr_validate_k_arg(parsed$k, parsed$label, min_val = 1L, max_len = 1L)
        sp_req <- mostr_validate_sp_arg(parsed$sp, parsed$label, max_len = 1L)
        k_state <- if (is.null(k_req)) min(G, 10L) else min(G, k_req)
        npo_s_specs[[ph]] <- list(
          placeholder = ph,
          label = parsed$label,
          x_label = parsed$x_label,
          x_expr = parsed$x_expr,
          is_cont = FALSE,
          k_var = NA_integer_,
          k_state = as.integer(k_state),
          sp_var = NULL,
          sp_state = sp_req,
          smooth_1d = NULL
        )
        npo_eval_df[[ph]] <- v
      } else {
        # Continuous numeric inside `s(time, k = ..., sp = ...)` in `non_po`:
        # 2D (variable x state) tensor smooth.
        n_u <- length(unique(v[is.finite(v)]))
        k_req <- mostr_validate_k_arg(parsed$k, parsed$label, min_val = 1L, max_len = 2L)
        if (is.null(k_req)) {
          k_var <- min(n_u - 1L, 5L)
          k_state <- min(G, 5L)
        } else if (length(k_req) == 1L) {
          k_var <- min(n_u - 1L, k_req[1L])
          k_state <- min(G, k_req[1L])
        } else {
          k_var <- min(n_u - 1L, k_req[1L])
          k_state <- min(G, k_req[2L])
        }
        sp_req <- mostr_validate_sp_arg(
          parsed$sp,
          parsed$label,
          max_len = 2L,
          allow_na = TRUE
        )
        if (is.null(sp_req)) {
          sp_var <- NULL
          sp_state <- NULL
        } else if (length(sp_req) == 1L) {
          if (k_var == 1L) {
            sp_var <- NULL
            sp_state <- if (is.na(sp_req)) NULL else sp_req
          } else {
            sp_var <- if (is.na(sp_req)) NULL else sp_req
            sp_state <- if (is.na(sp_req)) NULL else sp_req
          }
        } else {
          sp_var <- if (is.na(sp_req[1L])) NULL else sp_req[1L]
          sp_state <- if (is.na(sp_req[2L])) NULL else sp_req[2L]
        }

        fitted_1d <- mostr_fit_smooth_1d(
          x = v,
          label = parsed$label,
          x_label = parsed$x_label,
          k_basis = if (k_var == 1L) 2L else k_var + 1L,
          sp = sp_var,
          linear_only = (k_var == 1L)
        )
        npo_s_specs[[ph]] <- list(
          placeholder = ph,
          label = parsed$label,
          x_label = parsed$x_label,
          x_expr = parsed$x_expr,
          is_cont = TRUE,
          k_var = as.integer(ncol(fitted_1d$basis)),
          k_state = as.integer(k_state),
          sp_var = sp_var,
          sp_state = sp_state,
          smooth_1d = fitted_1d$spec
        )
        npo_eval_df[[ph]] <- fitted_1d$basis
      }
    }

    # Center and scale bare continuous (>2 unique values) numeric variables in
    # `non_po` so log-spacing Newton steps and REML `sp` are scale-invariant.
    bare_vars <- setdiff(all.vars(npo_formula_rhs), names(npo_s_specs))
    for (vnm in bare_vars) {
      if (vnm %in% names(npo_eval_df)) {
        v <- npo_eval_df[[vnm]]
        if (is.numeric(v) && !is.factor(v)) {
          ux <- unique(v[is.finite(v)])
          if (length(ux) >= 3L) {
            vm <- mean(v)
            vs <- stats::sd(v)
            if (is.finite(vs) && vs > 0) {
              npo_bare_scales[[vnm]] <- list(mean = vm, sd = vs)
              npo_eval_df[[vnm]] <- (v - vm) / vs
            }
          }
        }
      }
    }

    mf_npo <- stats::model.frame(
      npo_formula_rhs,
      data = npo_eval_df,
      na.action = stats::na.pass,
      drop.unused.levels = TRUE
    )
    Terms_npo <- attr(mf_npo, "terms")
    xlevels_npo <- stats::.getXlevels(Terms_npo, mf_npo)
    mm_npo <- stats::model.matrix(Terms_npo, mf_npo)
    mm_npo_assign <- attr(mm_npo, "assign")
    contrasts_npo <- attr(mm_npo, "contrasts")
    has_int_npo <- length(mm_npo_assign) >= 1L && mm_npo_assign[1L] == 0L
    Z_npo <- if (has_int_npo) mm_npo[, -1L, drop = FALSE] else mm_npo
    col_assign_npo <- if (has_int_npo) {
      as.integer(mm_npo_assign[-1L])
    } else {
      as.integer(mm_npo_assign)
    }
    storage.mode(Z_npo) <- "double"
    if (any(!is.finite(Z_npo))) {
      stop_failed_mostr_fit("the `non_po` design matrix contains non-finite values")
    }

    npo_labels <- vapply(npo_s_specs, function(s) s$label, character(1))
    raw_npo_names <- colnames(Z_npo) %||% character(0)
    clean_npo_names <- mostr_restore_placeholder_names(
      raw_npo_names,
      rw_npo$placeholders,
      npo_labels
    )
    if (ncol(Z_npo) > 0L) {
      colnames(Z_npo) <- clean_npo_names
    }

    factors_npo <- attr(Terms_npo, "factors")
    term_labels_npo <- attr(Terms_npo, "term.labels") %||% character(0)
    fac_npo_rownames <- if (!is.null(factors_npo)) rownames(factors_npo) else character(0)

    gamma_offset <- 0L
    for (tm in seq_along(term_labels_npo)) {
      z_cols <- which(col_assign_npo == tm)
      if (length(z_cols) == 0L) {
        next
      }
      # Ensure contiguous column block (true for standard R `model.matrix`).
      if (!identical(z_cols, seq(z_cols[1L], z_cols[length(z_cols)]))) {
        mostr_abort(
          "Internal error: non-contiguous design columns for `non_po` term `",
          term_labels_npo[tm],
          "`."
        )
      }
      q_t <- length(z_cols)
      f_rows <- which(factors_npo[, tm] > 0L)
      row_nms <- fac_npo_rownames[f_rows]
      s_hits <- intersect(row_nms, names(npo_s_specs))

      clean_tm <- mostr_restore_placeholder_names(
        term_labels_npo[tm],
        rw_npo$placeholders,
        npo_labels
      )

      # Resolve state-axis dimension k_state and covariate-axis smoothness.
      if (length(s_hits) == 0L) {
        k_state_req <- min(G, 10L)
        sp_state_req <- non_po_sp
        sp_var_req <- NULL
        has_var_smooth <- FALSE
        k_var_report <- q_t
      } else {
        ks_vals <- vapply(s_hits, function(h) npo_s_specs[[h]]$k_state, integer(1))
        k_state_req <- min(ks_vals)
        sp_st_vals <- unlist(lapply(s_hits, function(h) npo_s_specs[[h]]$sp_state))
        sp_state_req <- if (length(sp_st_vals) > 0L) sp_st_vals[1L] else non_po_sp
        sp_v_vals <- unlist(lapply(s_hits, function(h) npo_s_specs[[h]]$sp_var))
        sp_var_req <- if (length(sp_v_vals) > 0L) sp_v_vals[1L] else non_po_sp
        has_var_smooth <- any(vapply(
          s_hits,
          function(h) isTRUE(npo_s_specs[[h]]$is_cont) && npo_s_specs[[h]]$k_var >= 2L,
          logical(1)
        ))
        k_var_report <- q_t
      }

      st_basis <- mostr_build_state_basis(G, k_state_req)
      B_t <- st_basis$B
      S_state <- st_basis$S
      k_s <- st_basis$k_state

      term_z_start <- c(term_z_start, as.integer(z_cols[1L] - 1L))
      term_z_len <- c(term_z_len, as.integer(q_t))
      term_B_list[[length(term_B_list) + 1L]] <- B_t

      n_blk <- q_t * k_s
      # 0-based indices into theta: [alpha_mid (1), beta (p_loc), delta (G), gamma]
      idx0_t <- as.integer(1L + p_loc + G + gamma_offset + seq_len(n_blk) - 1L)

      # Parameter names in column-major order W_t(r, b) = gamma_t[r + b * q_t].
      z_cn <- clean_npo_names[z_cols]
      b_suffix <- if (k_s == G) paste0("g", seq_len(k_s)) else paste0("b", seq_len(k_s))
      g_nm <- as.vector(outer(z_cn, b_suffix, function(z, b) paste0("non_po:", z, ":", b)))
      gamma_names <- c(gamma_names, g_nm)

      # 1. State-axis penalty S_state (x) I_{q_t} (always full-rank, shrinks to
      #    exact pure PO = 0 when no non-PO exists).
      S_state_blk <- kronecker(S_state, diag(1, nrow = q_t, ncol = q_t))
      is_fix_st <- !is.null(sp_state_req)
      add_penalty_block(
        idx0 = idx0_t,
        S_mat = S_state_blk,
        sp_val = if (is_fix_st) sp_state_req else 1.0,
        is_fixed = is_fix_st,
        term_label = clean_tm,
        part = "non_po",
        component = if (has_var_smooth) "state" else "non_po",
        all_idx0 = idx0_t,
        max_k = n_blk,
        k_state = k_s,
        k_var = k_var_report
      )

      # 2. Covariate-axis roughness penalty I_{k_s} (x) S_var_comb when the
      #    covariate has curved smooth modes (k_var >= 2). Putting 0 on `.lin`
      #    and 1 on `.c*` lets sp_var -> Inf collapse curved non-PO cleanly to
      #    linear-in-time non-PO while `S_state_blk` shrinks the whole 2D term
      #    to 0 under pure PO.
      if (has_var_smooth) {
        is_curved <- grepl("\\.c[0-9]+($|:)", z_cn)
        if (any(is_curved)) {
          S_var_1d <- diag(as.double(is_curved), nrow = q_t, ncol = q_t)
          S_var_blk <- kronecker(diag(1, nrow = k_s, ncol = k_s), S_var_1d)
          is_fix_var <- !is.null(sp_var_req)
          add_penalty_block(
            idx0 = idx0_t,
            S_mat = S_var_blk,
            sp_val = if (is_fix_var) sp_var_req else 1.0,
            is_fixed = is_fix_var,
            term_label = clean_tm,
            part = "non_po",
            component = "smooth",
            all_idx0 = idx0_t,
            max_k = n_blk,
            k_state = k_s,
            k_var = k_var_report
          )
        }
      }

      npo_term_specs[[length(npo_term_specs) + 1L]] <- list(
        term_label = clean_tm,
        z_start = as.integer(z_cols[1L] - 1L),
        z_len = as.integer(q_t),
        k_state = as.integer(k_s),
        has_var_smooth = has_var_smooth,
        gamma_offset = as.integer(gamma_offset),
        n_params = as.integer(n_blk)
      )
      gamma_offset <- gamma_offset + n_blk
    }
  }

  p_npo <- length(gamma_names)
  list(
    X_loc = X_loc,
    Z_npo = Z_npo,
    p_loc = as.integer(p_loc),
    q_tot = as.integer(ncol(Z_npo)),
    K = as.integer(K),
    M = as.integer(M),
    G = as.integer(G),
    kmid = as.integer(kmid),
    p_npo = as.integer(p_npo),
    P_tot = as.integer(1L + p_loc + G + p_npo),
    loc_names = clean_loc_names,
    gamma_names = gamma_names,
    term_z_start = as.integer(term_z_start),
    term_z_len = as.integer(term_z_len),
    term_B_list = term_B_list,
    S_list = S_list,
    sp_init = as.double(sp_init),
    sp_fixed_mask = as.logical(sp_fixed_mask),
    smooth_meta = smooth_meta,
    npo_term_specs = npo_term_specs,
    loc_spec = list(
      terms = Terms_loc,
      xlevels = xlevels_loc,
      contrasts = contrasts_loc,
      col_assign = col_assign_loc,
      placeholders = rw_loc$placeholders,
      labels = loc_labels,
      smooth_specs = loc_smooth_specs,
      expected_cols = clean_loc_names
    ),
    npo_spec = if (!is.null(non_po)) {
      list(
        formula = non_po,
        terms = Terms_npo,
        xlevels = xlevels_npo,
        contrasts = contrasts_npo,
        placeholders = rw_npo$placeholders,
        labels = vapply(npo_s_specs, function(s) s$label, character(1)),
        s_specs = npo_s_specs,
        bare_scales = npo_bare_scales,
        expected_cols = colnames(Z_npo) %||% character(0)
      )
    } else {
      NULL
    },
    pen_info = pen_info
  )
}

# =============================================================================
# Prediction Design Matrix Evaluation on `newdata` (Exact Stored Basis!)
# =============================================================================

mostr_nonpo_eval_design <- function(model, newdata) {
  spec <- model$nonpo_spec
  if (is.null(spec)) {
    mostr_abort("Internal error: `nonpo_spec` missing on `mostr_fit`.")
  }
  eval_env <- environment(model$formula) %||% baseenv()

  # 1. Location design matrix `X_loc`.
  ls <- spec$loc_spec
  nd_loc <- newdata
  if (length(ls$xlevels) > 0L) {
    nd_loc <- factors_with_fitted_levels(nd_loc, ls$xlevels, "mostr")
  }
  for (ph in names(ls$smooth_specs)) {
    s1 <- ls$smooth_specs[[ph]]
    x_new <- eval(s1$x_expr, envir = newdata, enclos = eval_env)
    nd_loc[[ph]] <- mostr_eval_smooth_1d(s1, x_new)
  }
  mf_loc <- stats::model.frame(
    ls$terms,
    data = nd_loc,
    na.action = stats::na.pass,
    xlev = ls$xlevels
  )
  mm_loc <- stats::model.matrix(
    ls$terms,
    mf_loc,
    contrasts.arg = if (length(ls$contrasts)) ls$contrasts else NULL
  )
  if (anyNA(mm_loc)) {
    cols <- colnames(mm_loc)[colSums(is.na(mm_loc)) > 0]
    mostr_abort(
      "The design matrix has missing values in ",
      sum(rowSums(is.na(mm_loc)) > 0),
      " of the ",
      nrow(mm_loc),
      " prediction rows, in columns ",
      paste0("`", cols, "`", collapse = ", "),
      ". Supply prediction rows with a value of every column the model uses."
    )
  }
  mm_assign <- attr(mm_loc, "assign")
  has_int <- length(mm_assign) >= 1L && mm_assign[1L] == 0L
  X_loc <- if (has_int) mm_loc[, -1L, drop = FALSE] else mm_loc
  if (ncol(X_loc) > 0L) {
    colnames(X_loc) <- mostr_restore_placeholder_names(
      colnames(X_loc),
      ls$placeholders,
      ls$labels
    )
  }
  exp_loc <- ls$expected_cols
  if (length(exp_loc) > 0L) {
    if (!identical(colnames(X_loc), exp_loc)) {
      if (all(exp_loc %in% colnames(X_loc))) {
        X_loc <- X_loc[, exp_loc, drop = FALSE]
      } else {
        mostr_abort(
          "Could not reconstruct the `mostr_fit` location design matrix. ",
          "Missing columns: ",
          paste(setdiff(exp_loc, colnames(X_loc)), collapse = ", "),
          "."
        )
      }
    }
  }
  storage.mode(X_loc) <- "double"

  # 2. Non-PO design matrix `Z_npo`.
  ns <- spec$npo_spec
  if (is.null(ns)) {
    Z_npo <- matrix(numeric(0), nrow = nrow(newdata), ncol = 0L)
    storage.mode(Z_npo) <- "double"
    return(list(X_loc = X_loc, Z_npo = Z_npo))
  }

  nd_npo <- newdata
  if (length(ns$xlevels) > 0L) {
    # Map bare column names (skip placeholders populated below).
    xl_bare <- ns$xlevels[setdiff(names(ns$xlevels), names(ns$s_specs))]
    if (length(xl_bare) > 0L) {
      nd_npo <- factors_with_fitted_levels(nd_npo, xl_bare, "mostr")
    }
  }
  for (ph in names(ns$s_specs)) {
    sp_item <- ns$s_specs[[ph]]
    v_new <- eval(sp_item$x_expr, envir = newdata, enclos = eval_env)
    if (isTRUE(sp_item$is_cont)) {
      nd_npo[[ph]] <- mostr_eval_smooth_1d(sp_item$smooth_1d, v_new)
    } else {
      if (ph %in% names(ns$xlevels)) {
        v_new <- factor(as.character(v_new), levels = ns$xlevels[[ph]])
      }
      nd_npo[[ph]] <- v_new
    }
  }
  for (vnm in names(ns$bare_scales)) {
    sc <- ns$bare_scales[[vnm]]
    nd_npo[[vnm]] <- (as.double(nd_npo[[vnm]]) - sc$mean) / sc$sd
  }

  mf_npo <- stats::model.frame(
    ns$terms,
    data = nd_npo,
    na.action = stats::na.pass,
    xlev = ns$xlevels
  )
  mm_npo <- stats::model.matrix(
    ns$terms,
    mf_npo,
    contrasts.arg = if (length(ns$contrasts)) ns$contrasts else NULL
  )
  if (anyNA(mm_npo)) {
    cols <- colnames(mm_npo)[colSums(is.na(mm_npo)) > 0]
    mostr_abort(
      "The `non_po` design matrix has missing values in ",
      sum(rowSums(is.na(mm_npo)) > 0),
      " of the ",
      nrow(mm_npo),
      " prediction rows, in columns ",
      paste0("`", cols, "`", collapse = ", "),
      "."
    )
  }
  mm_assign_npo <- attr(mm_npo, "assign")
  has_int_npo <- length(mm_assign_npo) >= 1L && mm_assign_npo[1L] == 0L
  Z_npo <- if (has_int_npo) mm_npo[, -1L, drop = FALSE] else mm_npo
  if (ncol(Z_npo) > 0L) {
    colnames(Z_npo) <- mostr_restore_placeholder_names(
      colnames(Z_npo),
      ns$placeholders,
      ns$labels
    )
  }
  exp_npo <- ns$expected_cols
  if (length(exp_npo) > 0L) {
    if (!identical(colnames(Z_npo), exp_npo)) {
      if (all(exp_npo %in% colnames(Z_npo))) {
        Z_npo <- Z_npo[, exp_npo, drop = FALSE]
      } else {
        mostr_abort(
          "Could not reconstruct the `mostr_fit` `non_po` design matrix. ",
          "Missing columns: ",
          paste(setdiff(exp_npo, colnames(Z_npo)), collapse = ", "),
          "."
        )
      }
    }
  }
  storage.mode(Z_npo) <- "double"
  list(X_loc = X_loc, Z_npo = Z_npo)
}

# Pure-R exact cumulative log-odds & state probability evaluator for log-spacing
# non-PO `mostr_fit`. Guaranteed non-crossing for any finite `theta`.
mostr_nonpo_eval_eta <- function(spec, X_loc, Z_npo, theta) {
  n <- nrow(X_loc)
  p_loc <- spec$p_loc
  M <- spec$M
  G <- spec$G
  kmid <- spec$kmid

  alpha_mid <- theta[1L]
  eta_mid <- if (p_loc > 0L) {
    alpha_mid + as.vector(X_loc %*% theta[1L + seq_len(p_loc)])
  } else {
    rep(alpha_mid, n)
  }

  if (G == 0L) {
    return(matrix(eta_mid, nrow = n, ncol = 1L))
  }

  delta <- theta[1L + p_loc + seq_len(G)]
  U <- matrix(delta, nrow = n, ncol = G, byrow = TRUE)

  if (spec$p_npo > 0L && ncol(Z_npo) > 0L) {
    gamma <- theta[(1L + p_loc + G + 1L):spec$P_tot]
    M_all <- matrix(0, nrow = ncol(Z_npo), ncol = G)
    g_pos <- 0L
    for (t_idx in seq_along(spec$term_B_list)) {
      z0 <- spec$term_z_start[t_idx]
      q_t <- spec$term_z_len[t_idx]
      B_t <- spec$term_B_list[[t_idx]]
      k_s <- ncol(B_t)
      n_blk <- q_t * k_s
      W_t <- matrix(gamma[g_pos + seq_len(n_blk)], nrow = q_t, ncol = k_s)
      M_all[(z0 + 1L):(z0 + q_t), ] <- W_t %*% t(B_t)
      g_pos <- g_pos + n_blk
    }
    U <- U + Z_npo %*% M_all
  }

  # Match C++ overflow guard on log-spacings so extreme MVN draws never
  # produce exp(u) = Inf -> NaN.
  U <- pmin(pmax(U, -50), 50)
  Delta <- exp(U)

  eta <- matrix(0, nrow = n, ncol = M)
  eta[, kmid] <- eta_mid
  if (kmid > 1L) {
    for (m in seq(kmid - 1L, 1L, by = -1L)) {
      eta[, m] <- eta[, m + 1L] + Delta[, m]
    }
  }
  if (kmid < M) {
    for (m in seq(kmid + 1L, M, by = 1L)) {
      eta[, m] <- eta[, m - 1L] - Delta[, m - 1L]
    }
  }
  eta
}

mostr_nonpo_predict_eta <- function(object, newdata = NULL, theta = NULL) {
  spec <- object$nonpo_spec
  if (is.null(theta)) {
    theta_int <- if (inherits(object, "bmostr_fit")) {
      th_pub <- stats::coef(object, summary = "median")
      tryCatch(
        mostr_nonpo_public_to_theta(th_pub, spec, ylevels = object$yunique),
        error = function(e) apply(object$draws_theta, 2L, stats::median)
      )
    } else {
      mostr_nonpo_internal_coef(object)
    }
  } else {
    theta_int <- mostr_nonpo_resolve_theta_internal(theta, object)
  }
  if (is.null(newdata)) {
    X_loc <- object$x
    Z_npo <- object$z_npo
    rn <- rownames(X_loc)
  } else {
    des <- mostr_nonpo_eval_design(object, newdata)
    X_loc <- des$X_loc
    Z_npo <- des$Z_npo
    rn <- rownames(newdata)
  }
  eta <- mostr_nonpo_eval_eta(spec, X_loc, Z_npo, theta_int)
  colnames(eta) <- mostr_intercept_names(object$yunique)
  rownames(eta) <- rn
  eta
}

mostr_nonpo_predict_probs <- function(object, newdata = NULL, theta = NULL) {
  eta <- mostr_nonpo_predict_eta(object, newdata = newdata, theta = theta)
  probs <- lp_to_probs(eta, ncol(eta))
  colnames(probs) <- as_state_labels(object$yunique)
  rownames(probs) <- rownames(eta)
  probs
}

# =============================================================================
# Core Fitter: `mostm_fit_mostr_nonpo()`
# =============================================================================

# Assemble cluster-robust Wood (2016) hybrid + unconditional smoothing-parameter
# covariance for a penalized / non-PO `mostr_fit`.
mostr_nonpo_assemble_vcov <- function(
  fit,
  type = c("HC0", "HC1"),
  cadjust = NULL,
  n_clusters = NULL,
  n_represented = NULL,
  unconditional_vcov = TRUE
) {
  type <- match.arg(type)
  info <- fit$nonpo_fit_info
  if (is.null(info) || is.null(info$V_bayes)) {
    mostr_abort("No covariance components are stored on this `mostr_fit` object.")
  }
  V_b <- info$V_bayes
  J <- info$J_cluster
  P_mat <- info$H_pen - info$H_nll
  p <- nrow(V_b)
  theta_int <- mostr_nonpo_internal_coef(fit)
  int_names <- mostr_nonpo_internal_names(fit$nonpo_spec, fit$yunique)

  n_rep <- as.integer(n_represented %||% fit$nobs)
  n_cl <- if (!is.null(n_clusters)) as.integer(n_clusters) else info$n_clusters
  if (is.null(cadjust)) {
    cadjust <- !is.null(n_cl)
  }

  adj <- 1.0
  if (identical(type, "HC1")) {
    edf_tot <- sum(info$edf_diag %||% rep(1, p))
    denom <- n_rep - edf_tot
    if (is.finite(denom) && denom > 0) {
      adj <- adj * (n_rep - 1) / denom
    }
  }
  if (isTRUE(cadjust) && !is.null(n_cl) && n_cl > 1L) {
    adj <- adj * n_cl / (n_cl - 1)
  }

  # Hybrid Wood-sandwich identity:
  #   V_b + V_b (adj * J - H_nll) V_b = V_b (adj * J + P) V_b
  #                                    = adj * V_rob + (V_hyb - V_rob)
  # Use the C++ Gram-form V_rob and V_hyb directly when available so complete
  # separation (large V_b) never suffers catastrophic cancellation from
  # multiplying V_b %*% J %*% V_b in dense form.
  V_hyb <- if (
    !is.null(info$V_rob) &&
      !is.null(info$V_hyb) &&
      is.matrix(info$V_rob) &&
      is.matrix(info$V_hyb) &&
      nrow(info$V_rob) == p &&
      nrow(info$V_hyb) == p
  ) {
    if (adj >= 1.0) {
      info$V_hyb + (adj - 1.0) * info$V_rob
    } else {
      adj * info$V_rob + (info$V_hyb - info$V_rob)
    }
  } else if (!is.null(J) && nrow(J) == p) {
    V_b %*% (adj * J + P_mat) %*% V_b
  } else {
    V_b
  }
  if (isTRUE(unconditional_vcov) && !is.null(info$V_uncond_add) && nrow(info$V_uncond_add) == p) {
    V_hyb <- V_hyb + info$V_uncond_add
  }
  # Clip tiny negative round-off eigenvalues (e.g. -1e-17 on strongly shrunk
  # smooth modes) so `mvtnorm::rmvnorm()` never warns about numerical PSD.
  V_hyb <- mostr_clip_psd_vcov(V_hyb)
  dimnames(V_hyb) <- list(int_names, int_names)
  V_pub <- mostr_nonpo_vcov_to_public(
    V_int = V_hyb,
    theta_int = theta_int,
    spec = fit$nonpo_spec,
    ylevels = fit$yunique
  )
  list(
    vcov = V_pub,
    vcov_internal = V_hyb,
    adjustment_factor = adj,
    cadjust = isTRUE(cadjust),
    type = type
  )
}

mostm_fit_mostr_nonpo <- function(
  setup,
  non_po = NULL,
  id_var = NULL,
  maxit = 60L,
  eps = 5e-4,
  gradtol = 1e-6,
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
  non_po_sp = NULL,
  quasi_reml = TRUE,
  unconditional_vcov = TRUE,
  max_outer = 40L,
  reml_tol = 1e-6,
  ...,
  coefficients_only = FALSE,
  initial_override = NULL,
  spec_override = NULL,
  sp_override = NULL
) {
  formula <- setup$formula
  data <- setup$data
  subset_rows <- setup$subset_rows
  eval_env <- setup$eval_env

  old_contrasts <- options(
    contrasts = c(unordered = "contr.treatment", ordered = "contr.treatment")
  )
  on.exit(options(old_contrasts), add = TRUE)

  # 1. Subset data and drop incomplete rows across ALL variables in `formula`
  #    (and `non_po`, which is already a subset of `formula` RHS variables) plus
  #    prior weights.
  data_sub <- if (!is.null(subset_rows)) {
    data[mostm_subset_row_index(subset_rows, nrow(data)), , drop = FALSE]
  } else {
    data
  }

  # `k` and `sp` inside `s()` are settings, not columns (see `mostr_data_vars()`).
  all_needed_vars <- unique(c(
    mostr_data_vars(formula),
    if (!is.null(non_po)) mostr_data_vars(non_po) else character(0)
  ))
  # Build a plain model frame over the response and all referenced columns so
  # `na.action` drops incomplete rows consistently without calling `s()`.
  resp_expr <- formula[[2L]]
  rhs_plain_vars <- setdiff(all_needed_vars, all.vars(resp_expr))
  plain_rhs <- if (length(rhs_plain_vars) > 0L) {
    paste(sprintf("`%s`", rhs_plain_vars), collapse = " + ")
  } else {
    "1"
  }
  plain_fml <- stats::as.formula(
    paste(deparse1(resp_expr), "~", plain_rhs),
    env = environment(formula) %||% eval_env
  )
  mf_call <- list(
    quote(stats::model.frame),
    formula = plain_fml,
    data = data_sub,
    na.action = na.action,
    drop.unused.levels = TRUE
  )
  if (!is.null(setup$prior_weight_column)) {
    mf_call$weights <- as.name(setup$prior_weight_column)
  }
  mf_plain <- eval(as.call(mf_call), eval_env)
  nact <- attr(mf_plain, "na.action")
  Y <- stats::model.response(mf_plain, "any")
  if (is.null(Y)) {
    mostr_abort("The model formula must have a response variable.")
  }
  if (NCOL(Y) > 1L) {
    mostr_abort(
      "`engine = \"mostr\"` requires a univariate ordinal response; matrix or ",
      "censored responses are not supported."
    )
  }
  weights <- stats::model.weights(mf_plain)
  n <- length(Y)
  if (n < 2L) {
    stop_failed_mostr_fit("fewer than two complete observations remain after removing missing values")
  }

  omitted <- na_action_omitted_rows(nact)
  if (length(omitted) == 0L && nrow(data_sub) == n) {
    fit_data <- data_sub
  } else {
    kept_idx <- seq_len(nrow(data_sub))
    if (length(omitted) > 0L) {
      kept_idx <- kept_idx[-omitted]
    }
    fit_data <- if (length(kept_idx) == n) {
      data_sub[kept_idx, , drop = FALSE]
    } else {
      markov_align_model_data(data_sub, mf_plain)
    }
  }

  # 2. Recode Y and build design matrices & penalty blocks.
  rec <- mostr_recode_y(Y)
  y_int <- rec$y_int
  ylevels <- rec$ylevels
  K <- length(ylevels)
  M <- K - 1L
  G <- K - 2L
  yname <- all.vars(formula)[1L]

  wtpres <- length(weights) > 0L
  w_work <- if (wtpres) {
    w_num <- as.double(weights)
    if (isTRUE(normwt)) w_num * n / sum(w_num) else w_num
  } else {
    double()
  }

  # Reuse the original fitted basis during bootstrap/FWB refits when all K
  # states remain present (`spec_override`), keeping parameter columns and
  # eigenvector orientations 100% aligned across draws.
  if (isTRUE(coefficients_only)) {
    if (is.null(spec_override)) {
      spec_override <- markov_refit_nonpo_spec_override()
    }
    if (is.null(sp_override)) {
      sp_override <- markov_refit_nonpo_sp_override()
    }
  }
  use_override <- !is.null(spec_override) && identical(as.integer(spec_override$K), as.integer(K))
  if (use_override) {
    dummy_model <- list(formula = formula, nonpo_spec = spec_override)
    des <- mostr_nonpo_eval_design(dummy_model, fit_data)
    X_loc <- des$X_loc
    Z_npo <- des$Z_npo
    design <- spec_override
    design$X_loc <- X_loc
    design$Z_npo <- Z_npo
    if (!is.null(sp_override) && length(sp_override) == length(design$sp_init)) {
      design$sp_init <- as.double(sp_override)
      design$sp_fixed_mask <- rep(TRUE, length(sp_override))
    }
  } else {
    design <- mostr_build_nonpo_design(
      formula = formula,
      non_po = non_po,
      fit_data = fit_data,
      K = K,
      kmid = rec$kmid,
      eval_env = eval_env,
      non_po_sp = non_po_sp,
      penalty = penalty,
      penalty.matrix = penalty.matrix
    )
    X_loc <- design$X_loc
    Z_npo <- design$Z_npo
  }
  # The anchor threshold comes from the design. A refit with `spec_override`
  # keeps the full fit's anchor even when the resample's median state (and so
  # `rec$kmid`) differs; solving with one anchor and reading the parameters
  # with another would move every intercept by one threshold gap and put the
  # non_po slopes on the wrong threshold.
  kmid <- as.integer(design$kmid)

  # Patient cluster IDs (0-based) for quasi-REML dispersion & clustered scores.
  pat_id_0 <- integer(0)
  n_clusters <- NULL
  if (!is.null(id_var) && id_var %in% names(fit_data)) {
    pid_chr <- as.character(fit_data[[id_var]])
    u_pids <- unique(pid_chr)
    if (length(u_pids) >= 2L && length(u_pids) < n) {
      pat_id_0 <- as.integer(match(pid_chr, u_pids) - 1L)
      n_clusters <- length(u_pids)
    } else if (length(u_pids) >= 2L) {
      pat_id_0 <- as.integer(match(pid_chr, u_pids) - 1L)
      n_clusters <- length(u_pids)
    }
  }

  # Parameter names: internal unconstrained `(alpha_mid, beta, log_gap_1..G, gamma)`
  # for C++ solver/MVN, and public `(y>=2..y>=K, beta, gamma)` for coef/vcov/summary.
  int_names <- mostr_nonpo_internal_names(design, ylevels)
  pub_names <- mostr_nonpo_public_names(design, ylevels)

  init_vec <- initial_override %||%
    initial %||%
    (if (coefficients_only) markov_refit_initial_override() else NULL)
  if (!is.null(init_vec)) {
    if (length(init_vec) == design$P_tot && all(is.finite(init_vec))) {
      init_nms <- names(init_vec)
      if (design$G > 0L && !is.null(init_nms) && identical(init_nms, pub_names)) {
        init_vec <- tryCatch(
          as.double(mostr_nonpo_public_to_theta(init_vec, design, ylevels = ylevels)),
          error = function(e) double()
        )
      } else {
        init_vec <- as.double(init_vec)
      }
    } else {
      init_vec <- double()
    }
  } else {
    init_vec <- double()
  }

  n_threads_fit <- mostr_resolve_threads(workers = NULL, use_option = TRUE)

  z <- cpp_mostr_nonpo_fit(
    X_loc = X_loc,
    Z_npo = Z_npo,
    y = as.integer(y_int - 1L),
    K = as.integer(K),
    kmid = as.integer(kmid),
    weights = as.double(w_work),
    pat_id = pat_id_0,
    term_z_start = design$term_z_start,
    term_z_len = design$term_z_len,
    term_B_list = design$term_B_list,
    S_list = design$S_list,
    sp_init = design$sp_init,
    sp_fixed_mask = design$sp_fixed_mask,
    use_quasi_reml = isTRUE(quasi_reml),
    theta_init = init_vec,
    maxit = as.integer(maxit),
    gtol = as.double(gradtol),
    max_outer = as.integer(max_outer),
    reml_tol = as.double(reml_tol),
    compute_vcov = !coefficients_only,
    compute_uncond_vcov = !coefficients_only && isTRUE(unconditional_vcov),
    n_threads = n_threads_fit
  )

  if (isTRUE(z$fail) || any(!is.finite(z$theta))) {
    stop_failed_mostr_fit("the penalized non-PO solver did not reach a finite solution")
  }
  if (!isTRUE(z$converged) && !coefficients_only) {
    warning(
      "The `engine = \"mostr\"` penalized/non-PO solver reached the iteration ",
      "limit without meeting the convergence tolerance. Try increasing ",
      "`maxit` or `max_outer`, or simplifying `non_po`.",
      call. = FALSE
    )
  }

  theta_int <- as.double(z$theta)
  names(theta_int) <- int_names

  # Store lightweight spec (without duplicate training X_loc / Z_npo).
  nonpo_spec <- design
  nonpo_spec$X_loc <- NULL
  nonpo_spec$Z_npo <- NULL

  kof <- mostr_nonpo_theta_to_public(theta_int, nonpo_spec, ylevels = ylevels)

  # Per-term EDF & smoothing summary table (computed on internal indices).
  edf_diag <- as.double(z$edf_diag)
  if (length(edf_diag) == length(theta_int)) {
    names(edf_diag) <- int_names
  }
  edf_diag_pub <- if (length(edf_diag) == length(theta_int)) {
    mostr_nonpo_edf_to_public(edf_diag, nonpo_spec, ylevels)
  } else {
    edf_diag
  }
  sp_final <- as.double(z$sp)
  term_summary <- mostr_build_smooth_summary_table(
    smooth_meta = design$smooth_meta,
    sp_final = sp_final,
    edf_diag = edf_diag
  )

  # Build terms object representing all formula variables (for downstream
  # predictor inspection such as `all.vars(stats::terms(model))`).
  Terms_full <- attr(mf_plain, "terms")
  xlevels_all <- unique_named_list(design$loc_spec$xlevels, design$npo_spec$xlevels)

  if (coefficients_only) {
    fit <- structure(
      list(
        call = NULL,
        formula = formula,
        non_po = non_po,
        terms = Terms_full,
        xlevels = xlevels_all,
        contrasts = design$loc_spec$contrasts,
        assign = design$loc_spec$col_assign,
        na.action = nact,
        coefficients = kof,
        theta_internal = theta_int,
        non.slopes = as.integer(M),
        interceptRef = as.integer(kmid),
        yunique = ylevels,
        freq = rec$freq,
        yname = yname,
        family = "logistic",
        is_nonpo = TRUE,
        nonpo_spec = nonpo_spec,
        sp = sp_final,
        phi = as.double(z$phi),
        smooth_summary = term_summary,
        var = NULL,
        orig.var = NULL,
        var_internal = NULL,
        orig.var_internal = NULL,
        deviance = NULL,
        loglik = as.double(z$ll),
        nobs = as.integer(n),
        df = as.double(sum(edf_diag)),
        iter = as.integer(z$iter_inner),
        iter_outer = as.integer(z$iter_outer),
        fail = FALSE,
        weights = if (wtpres) w_work,
        x = X_loc,
        z_npo = Z_npo,
        y = Y
      ),
      class = "mostr_fit"
    )
    return(list(fit = fit, fit_data = fit_data))
  }

  sumwty <- if (wtpres) {
    vals <- as.numeric(tapply(w_work, factor(y_int, levels = seq_len(K)), sum))
    vals[is.na(vals)] <- 0
    vals
  } else {
    as.numeric(rec$freq)
  }
  sumwt <- sum(sumwty)
  pos_wty <- sumwty[sumwty > 0]
  llnull <- -2 * sum(pos_wty * log(pos_wty / sumwt))
  deviance <- c(intercepts = llnull, `intercepts+x` = -2 * as.double(z$ll))

  V_bayes_int <- z$V_bayes
  V_bayes_pub <- NULL
  if (is.matrix(V_bayes_int) && nrow(V_bayes_int) == length(theta_int)) {
    dimnames(V_bayes_int) <- list(int_names, int_names)
    V_bayes_pub <- mostr_nonpo_vcov_to_public(
      V_int = V_bayes_int,
      theta_int = theta_int,
      spec = nonpo_spec,
      ylevels = ylevels
    )
  }

  fit_info <- list(
    H_nll = z$H_nll,
    H_pen = z$H_pen,
    J_cluster = z$J_cluster,
    V_bayes = V_bayes_int,
    V_rob = z$V_rob,
    V_hyb = z$V_hyb,
    V_uncond_add = z$V_uncond_add,
    edf_diag = edf_diag,
    sp = sp_final,
    phi = as.double(z$phi),
    reml = as.double(z$reml %||% NA_real_),
    n_clusters = n_clusters,
    unconditional_vcov = isTRUE(unconditional_vcov),
    quasi_reml = isTRUE(quasi_reml),
    maxit = as.integer(maxit),
    gtol = as.double(gradtol),
    max_outer = as.integer(max_outer),
    reml_tol = as.double(reml_tol)
  )

  lp <- if (isTRUE(linear.predictors)) {
    eta_mat <- mostr_nonpo_eval_eta(nonpo_spec, X_loc, Z_npo, theta_int)
    lp_val <- as.vector(eta_mat[, kmid])
    names(lp_val) <- names(Y)
    if (M > 1L) {
      attr(lp_val, "intercepts") <- kmid
    }
    lp_val
  } else {
    NULL
  }

  J_inv <- mostr_nonpo_inv_jacobian(theta_int, nonpo_spec, ylevels = ylevels)
  u_pub <- stats::setNames(
    as.double(crossprod(J_inv, as.double(z$grad))),
    pub_names
  )

  fit <- structure(
    list(
      call = NULL,
      formula = formula,
      non_po = non_po,
      terms = Terms_full,
      xlevels = xlevels_all,
      contrasts = design$loc_spec$contrasts,
      assign = design$loc_spec$col_assign,
      na.action = nact,
      coefficients = kof,
      theta_internal = theta_int,
      non.slopes = as.integer(M),
      interceptRef = as.integer(kmid),
      yunique = ylevels,
      freq = rec$freq,
      yname = yname,
      family = "logistic",
      is_nonpo = TRUE,
      nonpo_spec = nonpo_spec,
      nonpo_fit_info = fit_info,
      sp = sp_final,
      phi = as.double(z$phi),
      smooth_summary = term_summary,
      effective.df.diagonal = edf_diag_pub,
      var = V_bayes_pub,
      orig.var = V_bayes_pub,
      var_internal = V_bayes_int,
      orig.var_internal = V_bayes_int,
      u = u_pub,
      deviance = deviance,
      loglik = as.double(z$ll),
      nobs = as.integer(n),
      df = as.double(sum(edf_diag)),
      iter = as.integer(z$iter_inner),
      iter_outer = as.integer(z$iter_outer),
      fail = FALSE,
      linear.predictors = lp,
      weights = if (wtpres) w_work,
      x = X_loc,
      z_npo = Z_npo,
      y = Y
    ),
    class = "mostr_fit"
  )

  list(fit = fit, fit_data = fit_data)
}

unique_named_list <- function(a, b) {
  out <- a %||% list()
  if (length(b) > 0L) {
    for (nm in names(b)) {
      if (!nm %in% names(out)) {
        out[[nm]] <- b[[nm]]
      }
    }
  }
  out
}

# Build a user-facing data frame summarizing smooth & non-PO terms:
# `part`, `term`, `edf`, `max_k`, `sp`, `source` ("REML" or "fixed").
mostr_build_smooth_summary_table <- function(smooth_meta, sp_final, edf_diag) {
  if (length(smooth_meta) == 0L) {
    return(data.frame(
      part = character(0),
      term = character(0),
      edf = numeric(0),
      max_k = integer(0),
      sp = character(0),
      method = character(0),
      stringsAsFactors = FALSE
    ))
  }
  # Group penalty blocks belonging to the same (part, term_label) (e.g., 2D
  # non-PO `s(time)` has both state and smooth `sp`).
  keys <- vapply(
    smooth_meta,
    function(m) paste0(m$part, "::", m$term_label),
    character(1)
  )
  u_keys <- unique(keys)
  rows <- lapply(u_keys, function(ky) {
    blks <- smooth_meta[keys == ky]
    b1 <- blks[[1L]]
    all_idx1 <- sort(unique(unlist(lapply(blks, function(b) b$all_idx0 + 1L))))
    edf_val <- if (length(edf_diag) >= max(all_idx1)) {
      sum(edf_diag[all_idx1])
    } else {
      NA_real_
    }
    sp_vals <- vapply(blks, function(b) sp_final[b$sp_index], numeric(1))
    fixed_flags <- vapply(blks, function(b) isTRUE(b$fixed), logical(1))
    sp_txt <- paste(
      vapply(sp_vals, function(v) formatC(v, digits = 3L, format = "g"), character(1)),
      collapse = ", "
    )
    meth_txt <- if (all(fixed_flags)) {
      "fixed"
    } else if (!any(fixed_flags)) {
      "REML"
    } else {
      "mixed"
    }
    data.frame(
      part = b1$part,
      term = b1$term_label,
      edf = as.double(edf_val),
      max_k = as.integer(b1$max_k),
      sp = sp_txt,
      method = meth_txt,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# =============================================================================
# Compiled Non-PO SOP Plan & Fast Batch Execution (`cpp_run_sop_nonpo_batch`)
# =============================================================================

# Compile pre-evaluated location & non-PO design matrices for first-order
# `mostr_is_nonpo_fit()` models across `U` deduplicated profiles and `T` times.
compile_sop_nonpo_plan <- function(
  model,
  newdata_u,
  times,
  settings,
  profile_counts = rep.int(1L, nrow(newdata_u)),
  rows_prepared = FALSE,
  mix_spec = NULL
) {
  if (!(mostr_is_nonpo_fit(model) || inherits(model, "bmostr_fit")) || !is.null(settings$p2_var)) {
    return(NULL)
  }
  if (!is.null(mix_spec)) {
    newdata_u <- mix_spec$newdata_u_safe
  }
  if (!isTRUE(rows_prepared)) {
    newdata_u <- prepare_prediction_rows(model, newdata_u, settings)
  }
  time_res <- resolve_sop_times(
    model,
    newdata_u,
    times,
    settings$time_var,
    default = "fast"
  )
  resolved_times <- time_res$times
  time_info <- time_res$time_info

  U <- nrow(newdata_u)
  T_len <- length(resolved_times)
  ylevel_names <- as_state_labels(settings$y_levels)
  K <- length(ylevel_names)
  absorb_idx <- which(ylevel_names %in% as_state_labels(settings$absorb))
  non_absorb_idx <- setdiff(seq_len(K), absorb_idx)
  O <- length(non_absorb_idx)
  spec <- model$nonpo_spec

  # Preflight memory check against `execution_plan_max_bytes()`.
  n_cols_tot <- spec$p_loc + spec$q_tot
  plan_bytes <- as.double(U + max(0L, T_len - 1L) * O * U) * n_cols_tot * 8
  if (plan_bytes > execution_plan_max_bytes()) {
    return(NULL)
  }

  # Visit 1 (`U` rows).
  d1 <- assign_sop_visit(
    newdata_u,
    settings = settings,
    times = resolved_times,
    index = 1L,
    time_info = time_info
  )
  des1 <- mostr_nonpo_eval_design(model, d1)

  # Optional zero-expansion t = 0 mix design for missing-start profiles.
  miss_u_idx <- integer()
  X_loc_init_mix <- matrix(numeric(0), nrow = 0L, ncol = 0L)
  Z_npo_init_mix <- matrix(numeric(0), nrow = 0L, ncol = 0L)
  start_state_idx <- integer()
  if (!is.null(mix_spec)) {
    mix_rows <- if (isTRUE(rows_prepared)) {
      mix_spec$mix_rows_base
    } else {
      prepare_prediction_rows(model, mix_spec$mix_rows_base, settings)
    }
    d1_mix <- assign_sop_visit(
      mix_rows,
      settings = settings,
      times = resolved_times,
      index = 1L,
      time_info = time_info
    )
    des1_mix <- mostr_nonpo_eval_design(model, d1_mix)
    miss_u_idx <- as.integer(mix_spec$miss_u_idx)
    X_loc_init_mix <- des1_mix$X_loc
    Z_npo_init_mix <- des1_mix$Z_npo
    start_state_idx <- as.integer(mix_spec$start_state_idx)
  }

  # Visits 2..T (`O * U` rows per visit, origin outer, profile inner).
  X_loc_trans <- vector("list", max(0L, T_len - 1L))
  Z_npo_trans <- vector("list", max(0L, T_len - 1L))
  if (T_len >= 2L) {
    p_var <- settings$p_var
    edata_base <- newdata_u[rep(seq_len(U), times = O), , drop = FALSE]
    edata_base[[p_var]] <- make_previous_state_column(
      states = ylevel_names[non_absorb_idx],
      prototype = newdata_u[[p_var]],
      n = U,
      p_var = p_var
    )
    for (it in 2L:T_len) {
      edata_t <- assign_sop_visit(
        edata_base,
        settings = settings,
        times = resolved_times,
        index = it,
        time_info = time_info
      )
      des_t <- mostr_nonpo_eval_design(model, edata_t)
      X_loc_trans[[it - 1L]] <- des_t$X_loc
      Z_npo_trans[[it - 1L]] <- des_t$Z_npo
    }
  }

  list(
    X_loc_init = des1$X_loc,
    Z_npo_init = des1$Z_npo,
    X_loc_trans = X_loc_trans,
    Z_npo_trans = Z_npo_trans,
    miss_u_idx = miss_u_idx,
    X_loc_init_mix = X_loc_init_mix,
    Z_npo_init_mix = Z_npo_init_mix,
    start_state_idx = start_state_idx,
    term_z_start = spec$term_z_start,
    term_z_len = spec$term_z_len,
    term_B_list = spec$term_B_list,
    U = as.integer(U),
    T = as.integer(T_len),
    K = as.integer(K),
    M = as.integer(K - 1L),
    kmid = as.integer(spec$kmid),
    times = resolved_times,
    y_levels = ylevel_names,
    non_absorb_idx = as.integer(non_absorb_idx),
    absorb_idx = as.integer(absorb_idx),
    profile_counts = as.integer(profile_counts),
    plan_bytes = plan_bytes
  )
}

# Run compiled C++ non-PO SOP batch engine.
run_sop_nonpo_batch <- function(
  plan,
  theta_draws,
  output_mode = 1L,
  n_groups = 1L,
  row_group = integer(),
  row_weights = matrix(numeric(0), nrow = 0L, ncol = 0L),
  n_cf = 0L,
  tb_rt = list(),
  skip_draws = rep(FALSE, ncol(theta_draws)),
  miss_u_idx = plan$miss_u_idx %||% integer(),
  X_loc_init_mix = plan$X_loc_init_mix %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
  Z_npo_init_mix = plan$Z_npo_init_mix %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
  p0_weights = matrix(numeric(0), nrow = 0L, ncol = 0L),
  start_state_idx = plan$start_state_idx %||% integer(),
  n_threads = 1L
) {
  if (!is.matrix(theta_draws)) {
    theta_draws <- matrix(as.double(theta_draws), ncol = 1L)
  }
  storage.mode(theta_draws) <- "double"
  storage.mode(row_weights) <- "double"
  storage.mode(X_loc_init_mix) <- "double"
  storage.mode(Z_npo_init_mix) <- "double"
  storage.mode(p0_weights) <- "double"

  cpp_run_sop_nonpo_batch(
    X_loc_init = plan$X_loc_init,
    Z_npo_init = plan$Z_npo_init,
    X_loc_trans = plan$X_loc_trans,
    Z_npo_trans = plan$Z_npo_trans,
    theta_draws = theta_draws,
    term_z_start = plan$term_z_start,
    term_z_len = plan$term_z_len,
    term_B_list = plan$term_B_list,
    K = plan$K,
    kmid = plan$kmid,
    skip_draws = as.logical(skip_draws),
    non_absorb = plan$non_absorb_idx,
    absorb = plan$absorb_idx,
    n_times = plan$T,
    profile_counts = plan$profile_counts,
    output_mode = as.integer(output_mode),
    n_groups = as.integer(n_groups),
    row_group = as.integer(row_group),
    row_weights = row_weights,
    n_cf = as.integer(n_cf),
    tb_rt = tb_rt,
    miss_u_idx = as.integer(miss_u_idx),
    X_loc_init_mix = X_loc_init_mix,
    Z_npo_init_mix = Z_npo_init_mix,
    p0_weights = p0_weights,
    start_state_idx = as.integer(start_state_idx),
    n_threads = as.integer(n_threads)
  )
}

# =============================================================================
# Fast Batched C++ Bootstrap / FWB Context & Refitter for Non-PO `mostr_fit`
# =============================================================================

mostr_nonpo_build_bootstrap_context <- function(model, refit_data, id_var) {
  if (!mostr_is_nonpo_fit(model)) {
    return(NULL)
  }
  fit_data <- markov_model_data(model)
  if (
    !is.data.frame(fit_data) ||
      !id_var %in% names(fit_data) ||
      nrow(fit_data) != nrow(model$x)
  ) {
    return(NULL)
  }

  X_loc <- model$x
  Z_npo <- model$z_npo
  storage.mode(X_loc) <- "double"
  storage.mode(Z_npo) <- "double"
  n <- nrow(X_loc)
  rec <- mostr_recode_y(model$y)
  K <- length(rec$ylevels)
  spec <- model$nonpo_spec
  if (!identical(as.integer(K), as.integer(spec$K))) {
    return(NULL)
  }

  theta_init <- as.double(mostr_nonpo_internal_coef(model))
  coef_names <- names(stats::coef(model))
  if (length(theta_init) != spec$P_tot || any(!is.finite(theta_init))) {
    return(NULL)
  }

  orig_w <- orm_case_weights(model, n)
  has_orig_w <- any(orig_w != 1)
  pat_ids <- unique(as.character(refit_data[[id_var]]))
  n_pat <- length(pat_ids)
  row_pat_idx <- match(as.character(fit_data[[id_var]]), pat_ids)
  if (anyNA(row_pat_idx)) {
    return(NULL)
  }

  # Categorical predictors whose levels must all appear for X_loc/Z_npo columns
  # to remain identifiable (otherwise fall back to R refit).
  xlevels <- model$xlevels %||% list()
  factor_checks <- list()
  for (nm in names(xlevels)) {
    levs <- as.character(xlevels[[nm]])
    if (length(levs) < 2L) {
      next
    }
    col_vals <- if (nm %in% names(fit_data)) {
      fit_data[[nm]]
    } else {
      tryCatch(
        eval(str2lang(nm), envir = fit_data, enclos = environment(model$formula) %||% baseenv()),
        error = function(e) NULL
      )
    }
    if (is.null(col_vals) || length(col_vals) != n) {
      next
    }
    idx <- match(as.character(col_vals), levs)
    if (!anyNA(idx)) {
      factor_checks[[nm]] <- list(idx = idx, nlev = length(levs))
    }
  }

  # Patient-by-state presence matrix [n_pat x K] and patient-by-factor-level
  # presence matrix for fast O(n_pat * B) support checks.
  pat_state_present <- matrix(0, nrow = n_pat, ncol = K)
  pat_state_present[cbind(row_pat_idx, rec$y_int)] <- 1

  pat_fac_mats <- lapply(factor_checks, function(chk) {
    mat <- matrix(0, nrow = n_pat, ncol = chk$nlev)
    mat[cbind(row_pat_idx, chk$idx)] <- 1
    mat
  })

  fit_info <- model$nonpo_fit_info %||% list()
  refit_args <- markov_model_refit_args(model) %||% list()

  list(
    model = model,
    spec = spec,
    X_loc = X_loc,
    Z_npo = Z_npo,
    y_int = as.integer(rec$y_int),
    ylevels = rec$ylevels,
    K = as.integer(K),
    kmid = as.integer(spec$kmid),
    n = as.integer(n),
    orig_w = if (has_orig_w) as.double(orig_w) else double(),
    orig_w_full = as.double(orig_w),
    pat_ids = pat_ids,
    n_pat = as.integer(n_pat),
    row_pat_idx = as.integer(row_pat_idx),
    pat_state_present = pat_state_present,
    pat_fac_mats = pat_fac_mats,
    theta_init = theta_init,
    coef_names = coef_names,
    sp = as.double(model$sp),
    sp_fixed_mask = as.logical(spec$sp_fixed_mask),
    use_quasi_reml = isTRUE(fit_info$quasi_reml %||% TRUE),
    normwt = isTRUE(refit_args[["normwt"]]),
    maxit = as.integer(fit_info$maxit %||% 60L),
    gtol = as.double(fit_info$gtol %||% 1e-6),
    max_outer = as.integer(fit_info$max_outer %||% 40L),
    reml_tol = as.double(fit_info$reml_tol %||% 1e-6)
  )
}

mostr_nonpo_bootstrap_refit_batch <- function(
  ctx,
  method = c("bootstrap", "fwb"),
  pat_matrix,
  n_threads = 1L,
  refit_sp = isTRUE(getOption("mostr.bootstrap_refit_sp", FALSE))
) {
  method <- match.arg(method)
  B <- ncol(pat_matrix)
  pat_w <- as.matrix(pat_matrix)
  storage.mode(pat_w) <- "double"
  # An ordinary bootstrap draw holds k independent copies of a patient drawn k
  # times; quasi-REML must score them as k clusters, not one cluster of weight
  # k (which inflates the dispersion and over-smooths the draw). Taken before
  # the `normwt` rescaling below, which changes `pat_w` but not the counts.
  # FWB weights are genuine weights on one patient each.
  pat_copies <- if (identical(method, "bootstrap")) {
    pat_w
  } else {
    matrix(0, nrow = 0L, ncol = 0L)
  }

  # Check outcome-state and factor-level support on ordinary bootstrap draws
  # (FWB has strictly positive weights on every patient, so all levels stay).
  skip_draws <- rep(FALSE, B)
  if (identical(method, "bootstrap")) {
    pos_pat <- (pat_w > 0) * 1.0
    state_ok <- colSums(crossprod(ctx$pat_state_present, pos_pat) > 0) == ctx$K
    skip_draws <- !state_ok
    for (fm in ctx$pat_fac_mats) {
      fac_ok <- colSums(crossprod(fm, pos_pat) > 0) == ncol(fm)
      skip_draws <- skip_draws | !fac_ok
    }
  }

  # Match `normwt = TRUE` pre-scaling when prior weights + FWB/boot weights
  # are normalized to sum to n.
  if (isTRUE(ctx$normwt)) {
    row_w_base <- ctx$orig_w_full
    pat_row_w_sum <- as.numeric(tapply(
      row_w_base,
      factor(ctx$row_pat_idx, levels = seq_len(ctx$n_pat)),
      sum
    ))
    pat_row_w_sum[is.na(pat_row_w_sum)] <- 0
    tot_w <- drop(crossprod(pat_row_w_sum, pat_w))
    n_rows_eff <- if (identical(method, "bootstrap")) {
      pat_row_cnt <- as.numeric(tabulate(ctx$row_pat_idx, nbins = ctx$n_pat))
      drop(crossprod(pat_row_cnt, pat_w))
    } else {
      rep(as.double(ctx$n), B)
    }
    good <- tot_w > 0
    if (any(good)) {
      pat_w[, good] <- sweep(pat_w[, good, drop = FALSE], 2L, n_rows_eff[good] / tot_w[good], "*")
    }
  }

  sp_mask <- if (isTRUE(refit_sp)) {
    ctx$sp_fixed_mask
  } else {
    rep(TRUE, length(ctx$sp))
  }

  res <- cpp_mostr_nonpo_bootstrap_batch(
    X_loc = ctx$X_loc,
    Z_npo = ctx$Z_npo,
    y = as.integer(ctx$y_int - 1L),
    K = ctx$K,
    kmid = ctx$kmid,
    orig_weights = ctx$orig_w,
    row_pat_idx = as.integer(ctx$row_pat_idx - 1L),
    pat_weights = pat_w,
    pat_copies = pat_copies,
    skip_draws = as.logical(skip_draws),
    term_z_start = ctx$spec$term_z_start,
    term_z_len = ctx$spec$term_z_len,
    term_B_list = ctx$spec$term_B_list,
    S_list = ctx$spec$S_list,
    sp_init = ctx$sp,
    sp_fixed_mask = sp_mask,
    use_quasi_reml = ctx$use_quasi_reml,
    refit_sp = isTRUE(refit_sp),
    theta_init = ctx$theta_init,
    maxit = ctx$maxit,
    gtol = ctx$gtol,
    max_outer = ctx$max_outer,
    reml_tol = ctx$reml_tol,
    n_threads = as.integer(n_threads)
  )

  list(
    theta_mat = res$theta_mat,
    sp_mat = res$sp_mat,
    converged = as.logical(res$converged),
    status = as.integer(res$status)
  )
}
