# Fast batched C++ bootstrap and FWB refit paths for `engine = "mostr"`
# (`mostr_fit` objects), with zero `rms` or `model$Design` dependency.
#
# Reuses the already-built design matrix `model$x` and response `model$y`,
# warm-starts the strictly concave proportional-odds solver from `coef(model)`,
# and batches all B bootstrap/FWB draws into a single compiled C++ OpenMP call
# (`cpp_mostr_bootstrap_batch`) with:
#   - pre-grouped state slices and pre-compressed sufficient-statistics buckets
#     for discrete models,
#   - per-thread zero-allocation scratch workspaces and thread-safe pure C++
#     linear algebra (cached-Schur Shamanskii / L-BFGS with automatic fallback
#     to centered/scaled exact Schur-Newton),
#   - exact in-place C++ knot & basis recomputation for BOTH `splines::ns(x, df)`
#     (`basis_type = 1L`) and `rms::rcs(x, nk)` (`basis_type = 0L`) including
#     dependent 2-way / 3-way interaction columns on ordinary bootstrap draws,
#   - exact per-draw fallback signaling when outcome/factor support drops or
#     knot edge cases occur.

mostr_can_fast_bootstrap <- function(model) {
  if (!mostr_use_fast_path()) {
    return(FALSE)
  }
  if (!isTRUE(getOption("mostr.fast_bootstrap", TRUE))) {
    return(FALSE)
  }
  if (markov_is_path_fit(model) || !is.null(markov_start_states_info(model))) {
    return(FALSE)
  }
  inherits(model, "mostr_fit") &&
    !mostr_is_nonpo_fit(model) &&
    identical(model$family, "logistic") &&
    !is.null(model$x) &&
    !is.null(model$y) &&
    !is.null(model$terms)
}

mostr_can_fast_nonpo_bootstrap <- function(model) {
  if (!mostr_use_fast_path()) {
    return(FALSE)
  }
  if (!isTRUE(getOption("mostr.fast_bootstrap", TRUE))) {
    return(FALSE)
  }
  if (markov_is_path_fit(model) || !is.null(markov_start_states_info(model))) {
    return(FALSE)
  }
  mostr_is_nonpo_fit(model) &&
    identical(model$family, "logistic") &&
    !is.null(model$x) &&
    !is.null(model$z_npo) &&
    !is.null(model$y) &&
    !is.null(model$nonpo_spec)
}

# Extract base function name (stripping `pkg::` or `pkg:::`) from a call head.
mostr_call_fname <- function(expr) {
  if (!is.call(expr)) {
    return("")
  }
  fun <- expr[[1L]]
  if (
    is.call(fun) &&
      length(fun) == 3L &&
      is.name(fun[[1L]]) &&
      as.character(fun[[1L]]) %in% c("::", ":::")
  ) {
    as.character(fun[[3L]])
  } else if (is.name(fun)) {
    as.character(fun)
  } else {
    ""
  }
}

# Inspect a model formula RHS for spline/polynomial basis calls (`ns`, `rcs`,
# `bs`, `poly`) to classify fixed (resample-invariant) vs dynamic terms and
# flag expressions that must fall back to full R refits on ordinary bootstrap.
mostr_inspect_formula_splines <- function(formula) {
  fixed_vars <- character(0)
  unsupported <- FALSE
  env <- environment(formula) %||% parent.frame()

  walk <- function(expr) {
    if (!is.call(expr)) {
      return(invisible(NULL))
    }
    fname <- mostr_call_fname(expr)
    if (identical(fname, "ns")) {
      mc <- tryCatch(
        match.call(splines::ns, expr),
        error = function(e) NULL
      )
      if (is.null(mc) || is.null(mc$x) || !is.name(mc$x)) {
        unsupported <<- TRUE
        return(invisible(NULL))
      }
      var_nm <- as.character(mc$x)
      int_val <- if (!is.null(mc$intercept)) {
        tryCatch(eval(mc$intercept, envir = env), error = function(e) TRUE)
      } else {
        FALSE
      }
      if (isTRUE(int_val)) {
        unsupported <<- TRUE
        return(invisible(NULL))
      }
      has_df <- !is.null(mc$df)
      has_knots <- !is.null(mc$knots)
      has_bknots <- !is.null(mc$Boundary.knots)
      if (has_knots && has_bknots) {
        fixed_vars <<- union(fixed_vars, var_nm)
      } else if (has_df && !has_knots && !has_bknots) {
        df_val <- tryCatch(eval(mc$df, envir = env), error = function(e) NULL)
        if (
          !is.numeric(df_val) ||
            length(df_val) != 1L ||
            !is.finite(df_val) ||
            df_val < 1 ||
            df_val != as.integer(df_val)
        ) {
          unsupported <<- TRUE
        }
      } else {
        unsupported <<- TRUE
      }
      return(invisible(NULL))
    }

    if (identical(fname, "rcs")) {
      if (length(expr) < 2L || !is.name(expr[[2L]])) {
        unsupported <<- TRUE
        return(invisible(NULL))
      }
      var_nm <- as.character(expr[[2L]])
      if (length(expr) >= 3L) {
        parms_val <- tryCatch(
          eval(expr[[3L]], envir = env),
          error = function(e) NULL
        )
        if (is.numeric(parms_val) && length(parms_val) >= 3L) {
          fixed_vars <<- union(fixed_vars, var_nm)
        } else if (
          !is.numeric(parms_val) ||
            length(parms_val) != 1L ||
            !is.finite(parms_val) ||
            parms_val < 3 ||
            parms_val != as.integer(parms_val)
        ) {
          unsupported <<- TRUE
        }
      }
      return(invisible(NULL))
    }

    if (identical(fname, "bs")) {
      mc <- tryCatch(
        match.call(splines::bs, expr),
        error = function(e) NULL
      )
      if (is.null(mc) || is.null(mc$knots) || is.null(mc$Boundary.knots)) {
        unsupported <<- TRUE
      }
      return(invisible(NULL))
    }

    if (identical(fname, "poly")) {
      mc <- tryCatch(
        match.call(stats::poly, expr),
        error = function(e) NULL
      )
      raw_val <- if (!is.null(mc) && !is.null(mc$raw)) {
        tryCatch(eval(mc$raw, envir = env), error = function(e) FALSE)
      } else {
        FALSE
      }
      if (!isTRUE(raw_val)) {
        unsupported <<- TRUE
      }
      return(invisible(NULL))
    }

    for (i in seq_along(expr)[-1L]) {
      walk(expr[[i]])
    }
    invisible(NULL)
  }

  if (inherits(formula, "formula") && length(formula) >= 2L) {
    walk(formula[[length(formula)]])
  }
  list(fixed_vars = fixed_vars, unsupported = unsupported)
}

# Inspect `attr(model$terms, "predvars")` to extract fitted `ns()` and `rcs()`
# spline metadata without relying on `rms` or `model$Design`.
mostr_extract_predvar_splines <- function(model) {
  Terms <- model$terms
  if (is.null(Terms)) {
    return(list())
  }
  predvars <- attr(Terms, "predvars")
  factors_mat <- attr(Terms, "factors")
  if (is.null(predvars) || is.null(factors_mat) || !is.matrix(factors_mat)) {
    return(list())
  }
  pv_list <- as.list(predvars)[-1L]
  if (length(pv_list) != nrow(factors_mat)) {
    return(list())
  }
  row_names <- rownames(factors_mat)
  response_idx <- attr(Terms, "response") %||% 0L

  out <- list()
  for (v_i in seq_along(pv_list)) {
    if (identical(v_i, as.integer(response_idx))) {
      next
    }
    pv <- pv_list[[v_i]]
    if (!is.call(pv)) {
      next
    }
    fname <- mostr_call_fname(pv)
    if (identical(fname, "ns")) {
      mc <- tryCatch(match.call(splines::ns, pv), error = function(e) NULL)
      if (is.null(mc) || is.null(mc$x) || !is.name(mc$x)) {
        next
      }
      var_nm <- as.character(mc$x)
      bknots <- tryCatch(
        as.double(eval(mc$Boundary.knots)),
        error = function(e) NULL
      )
      knots_int <- if (!is.null(mc$knots)) {
        tryCatch(as.double(eval(mc$knots)), error = function(e) NULL)
      } else {
        numeric(0)
      }
      int_flag <- if (!is.null(mc$intercept)) {
        isTRUE(tryCatch(eval(mc$intercept), error = function(e) TRUE))
      } else {
        FALSE
      }
      if (
        is.null(bknots) ||
          length(bknots) != 2L ||
          is.null(knots_int) ||
          any(!is.finite(bknots)) ||
          any(!is.finite(knots_int))
      ) {
        next
      }
      orig_knots <- as.double(c(bknots[1L], knots_int, bknots[2L]))
      out[[var_nm]] <- list(
        name = var_nm,
        factor_row = as.integer(v_i),
        row_label = row_names[v_i],
        basis_type = 1L,
        nk = as.integer(length(orig_knots)),
        orig_knots = orig_knots,
        intercept = int_flag
      )
    } else if (identical(fname, "rcs")) {
      if (length(pv) < 3L || !is.name(pv[[2L]])) {
        next
      }
      var_nm <- as.character(pv[[2L]])
      knots_val <- tryCatch(as.double(eval(pv[[3L]])), error = function(e) NULL)
      if (is.null(knots_val) || length(knots_val) < 3L || any(!is.finite(knots_val))) {
        next
      }
      out[[var_nm]] <- list(
        name = var_nm,
        factor_row = as.integer(v_i),
        row_label = row_names[v_i],
        basis_type = 0L,
        nk = as.integer(length(knots_val)),
        orig_knots = as.double(knots_val),
        intercept = FALSE
      )
    }
  }
  out
}

# Evaluate Harrell `rcspline.eval(..., norm = 2, type = "ordinary")` nonlinear
# basis columns (length nk - 2) in pure R for self-verification.
mostr_eval_rcs_nonlin_basis <- function(x, knots) {
  nk <- length(knots)
  n_nl <- nk - 2L
  knot1 <- knots[1L]
  knotnk <- knots[nk]
  knotnk1 <- knots[nk - 1L]
  kd <- (knotnk - knot1)^(2 / 3)
  inv_kd <- 1 / kd
  inv_gap <- 1 / (knotnk - knotnk1)
  c_nk <- pmax((x - knotnk) * inv_kd, 0)^3
  c_nk1 <- pmax((x - knotnk1) * inv_kd, 0)^3
  out <- matrix(0, nrow = length(x), ncol = n_nl)
  for (j in seq_len(n_nl)) {
    c_j <- pmax((x - knots[j]) * inv_kd, 0)^3
    out[, j] <- c_j +
      ((knotnk1 - knots[j]) * c_nk - (knotnk - knots[j]) * c_nk1) * inv_gap
  }
  out
}

# Evaluate base R `splines::ns()` basis columns from packed knots
# `c(Boundary.knots[1], interior_knots, Boundary.knots[2])`.
mostr_eval_ns_basis <- function(x, knots) {
  nk <- length(knots)
  bknots <- c(knots[1L], knots[nk])
  iknots <- if (nk > 2L) knots[2L:(nk - 1L)] else numeric(0)
  mat <- splines::ns(
    x,
    knots = iknots,
    Boundary.knots = bknots,
    intercept = FALSE
  )
  unname(as.matrix(mat))
}

# Build sparse patient -> (sorted unique value index, row count) CSR table for
# fast O(n_pat) exact weighted spline knot computation across B draws.
mostr_build_spline_pat_csr <- function(vals, row_pat_idx, n_pat) {
  keep <- !is.na(vals)
  v <- as.double(vals[keep])
  g <- as.integer(row_pat_idx[keep])
  u_vals <- sort(unique(v))
  u_idx <- match(v, u_vals) - 1L # 0-based

  if (length(g) == 0L) {
    return(list(
      u_vals = u_vals,
      pat_ptr = integer(n_pat + 1L),
      pat_u_idx = integer(0),
      pat_u_cnt = integer(0)
    ))
  }

  o <- order(g, u_idx)
  gs <- g[o]
  us <- u_idx[o]
  n_k <- length(gs)
  is_new <- c(TRUE, (gs[-1L] != gs[-n_k]) | (us[-1L] != us[-n_k]))
  starts <- which(is_new)
  cnts <- diff(c(starts, n_k + 1L))
  g_u <- gs[starts]
  u_u <- us[starts]

  per_pat <- tabulate(g_u, nbins = n_pat)
  pat_ptr <- c(0L, cumsum(per_pat))
  list(
    u_vals = u_vals,
    pat_ptr = as.integer(pat_ptr),
    pat_u_idx = as.integer(u_u),
    pat_u_cnt = as.integer(cnts)
  )
}

# Build a reusable context for fast `mostr_fit` bootstrap / FWB refits.
mostr_build_bootstrap_context <- function(model, refit_data, id_var) {
  fit_data <- markov_model_data(model)
  if (
    !inherits(model, "mostr_fit") ||
      !is.data.frame(fit_data) ||
      !id_var %in% names(fit_data) ||
      nrow(fit_data) != nrow(model$x)
  ) {
    return(NULL)
  }

  X <- model$x
  if (!is.matrix(X) || storage.mode(X) != "double") {
    X <- as.matrix(X)
    storage.mode(X) <- "double"
  }
  n <- nrow(X)
  p <- ncol(X)
  if (n < 3L || p < 1L) {
    return(NULL)
  }

  rec <- mostr_recode_y(model$y)
  K <- length(rec$ylevels)
  k <- K - 1L
  if (k < 1L) {
    return(NULL)
  }

  coef_init <- as.double(stats::coef(model))
  coef_names <- names(stats::coef(model))
  if (length(coef_init) != k + p || any(!is.finite(coef_init))) {
    return(NULL)
  }

  orig_w <- orm_case_weights(model, n)
  pat_ids <- unique(as.character(refit_data[[id_var]]))
  n_pat <- length(pat_ids)
  row_pat_idx <- match(as.character(fit_data[[id_var]]), pat_ids)
  if (anyNA(row_pat_idx)) {
    return(NULL)
  }
  refit_pat_idx <- match(as.character(refit_data[[id_var]]), pat_ids)
  if (anyNA(refit_pat_idx)) {
    return(NULL)
  }
  pat_row_counts <- as.integer(tabulate(row_pat_idx, nbins = n_pat))

  # Categorical predictors whose levels must all appear for X columns to match.
  # Covers both column factors (`yprev`) and inline factor calls (`factor(tx)`).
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
      return(NULL)
    }
    idx <- match(as.character(col_vals), levs)
    if (!anyNA(idx)) {
      factor_checks[[nm]] <- list(idx = idx, nlev = length(levs))
    }
  }

  # Pre-pack patient-level factor-level CSR for O(n_pat) support check in C++.
  total_fac_levels <- 0L
  pat_fac_g <- integer(0)
  pat_fac_l <- integer(0)
  for (chk in factor_checks) {
    pair_g <- row_pat_idx
    pair_l <- total_fac_levels + chk$idx - 1L
    key <- pair_g + (n_pat + 1L) * pair_l
    keep <- !duplicated(key)
    pat_fac_g <- c(pat_fac_g, pair_g[keep])
    pat_fac_l <- c(pat_fac_l, pair_l[keep])
    total_fac_levels <- total_fac_levels + chk$nlev
  }
  if (total_fac_levels > 0L && length(pat_fac_g) > 0L) {
    fo <- order(pat_fac_g, pat_fac_l)
    pat_fac_g <- pat_fac_g[fo]
    pat_fac_l <- as.integer(pat_fac_l[fo])
    pat_fac_ptr <- as.integer(c(0L, cumsum(tabulate(pat_fac_g, nbins = n_pat))))
  } else {
    pat_fac_ptr <- integer(n_pat + 1L)
    pat_fac_l <- integer(0)
  }

  # Dynamic spline terms (`splines::ns` and `rms::rcs`): extract knots from
  # `attr(model$terms, "predvars")`, self-verify basis columns against `model$x`,
  # and map dependent 2-way / 3-way interaction columns purely via `terms` + `assign`.
  formula_obj <- stats::formula(model)
  f_spl <- mostr_inspect_formula_splines(formula_obj)
  boot_rcs_unsupported <- isTRUE(f_spl$unsupported) || isTRUE(getOption("rcspc"))
  fractied <- getOption("fractied", 0.05)
  if (!is.numeric(fractied) || length(fractied) != 1L || !is.finite(fractied)) {
    fractied <- 0.05
  }

  Terms <- model$terms
  factors_mat <- attr(Terms, "factors")
  col_assign <- as.integer(model$assign)
  x_colnames <- colnames(X) %||% character(p)
  pv_splines <- mostr_extract_predvar_splines(model)

  rcs_specs <- list()
  dynamic_factor_rows <- integer(0)
  dynamic_basis_cols <- integer(0)
  factor_row_to_spec <- list()

  find_main_term <- function(f_row) {
    if (is.null(factors_mat) || !is.matrix(factors_mat)) {
      return(0L)
    }
    hits <- which(
      factors_mat[f_row, ] > 0L &
        colSums(factors_mat > 0L) == 1L
    )
    if (length(hits) == 1L) as.integer(hits) else 0L
  }

  for (var_nm in names(pv_splines)) {
    if (var_nm %in% f_spl$fixed_vars) {
      next
    }
    sp_pv <- pv_splines[[var_nm]]
    if (isTRUE(sp_pv$intercept)) {
      boot_rcs_unsupported <- TRUE
      next
    }
    if (
      !var_nm %in% names(fit_data) ||
        !var_nm %in% names(refit_data) ||
        !is.numeric(fit_data[[var_nm]]) ||
        !is.numeric(refit_data[[var_nm]])
    ) {
      boot_rcs_unsupported <- TRUE
      next
    }

    vals_fit <- as.double(fit_data[[var_nm]])
    vals_refit <- as.double(refit_data[[var_nm]])
    orig_knots <- sp_pv$orig_knots
    nk <- sp_pv$nk
    basis_type <- sp_pv$basis_type

    main_tm <- find_main_term(sp_pv$factor_row)
    updatable <- FALSE
    lin_col <- 0L
    nonlin_cols <- integer(0)

    if (main_tm >= 1L && !anyNA(vals_fit)) {
      t_cols <- which(col_assign == main_tm)
      if (basis_type == 1L) {
        # `splines::ns(x, df)`: nk = df + 1, ALL df columns are updated.
        df_expected <- nk - 1L
        if (length(t_cols) == df_expected && all(t_cols >= 1L & t_cols <= p)) {
          expected_ns <- mostr_eval_ns_basis(vals_fit, orig_knots)
          if (
            ncol(expected_ns) == df_expected &&
              max(abs(X[, t_cols, drop = FALSE] - expected_ns)) <= 1e-10
          ) {
            updatable <- TRUE
            lin_col <- 0L
            nonlin_cols <- as.integer(t_cols)
          }
        }
      } else {
        # `rms::rcs(x, nk)`: col 1 is linear x, cols 2..(nk-1) are nonlinear.
        if (length(t_cols) == nk - 1L && all(t_cols >= 1L & t_cols <= p)) {
          lc <- t_cols[1L]
          nl_cols <- t_cols[-1L]
          expected_nl <- mostr_eval_rcs_nonlin_basis(vals_fit, orig_knots)
          if (
            max(abs(X[, lc] - vals_fit)) <= 1e-12 &&
              max(abs(X[, nl_cols, drop = FALSE] - expected_nl)) <= 1e-10
          ) {
            updatable <- TRUE
            lin_col <- as.integer(lc)
            nonlin_cols <- as.integer(nl_cols)
          }
        }
      }
    }

    csr <- mostr_build_spline_pat_csr(vals_refit, refit_pat_idx, n_pat)
    rcs_specs[[var_nm]] <- list(
      name = var_nm,
      factor_row = sp_pv$factor_row,
      basis_type = as.integer(basis_type),
      nk = as.integer(nk),
      updatable = updatable,
      fractied = as.double(fractied),
      u_vals = csr$u_vals,
      pat_ptr = csr$pat_ptr,
      pat_u_idx = csr$pat_u_idx,
      pat_u_cnt = csr$pat_u_cnt,
      orig_knots = as.double(orig_knots),
      lin_col = as.integer(lin_col),
      nonlin_cols = as.integer(nonlin_cols),
      x_vals = vals_fit
    )
    dynamic_factor_rows <- c(dynamic_factor_rows, sp_pv$factor_row)
    factor_row_to_spec[[as.character(sp_pv$factor_row)]] <- var_nm
    if (updatable) {
      dynamic_basis_cols <- c(dynamic_basis_cols, nonlin_cols)
    }
  }

  # Map interaction columns involving any dynamic spline term and self-verify
  # every column as an exact product of its parent main-effect columns in X.
  ia_target <- integer(0)
  ia_p1 <- integer(0)
  ia_p2 <- integer(0)
  ia_p3 <- integer(0)
  if (
    !is.null(factors_mat) &&
      is.matrix(factors_mat) &&
      length(dynamic_factor_rows) > 0L
  ) {
    n_terms <- ncol(factors_mat)
    for (tm in seq_len(n_terms)) {
      f_rows <- which(factors_mat[, tm] > 0L)
      if (length(f_rows) < 2L) {
        next
      }
      involved <- intersect(f_rows, dynamic_factor_rows)
      if (length(involved) == 0L) {
        next
      }

      ia_ok <- FALSE
      ia_cols <- which(col_assign == tm)
      if (length(f_rows) %in% c(2L, 3L) && length(ia_cols) >= 1L) {
        parent_tms <- vapply(f_rows, find_main_term, integer(1))
        if (all(parent_tms >= 1L)) {
          parent_cols <- lapply(parent_tms, function(pt) which(col_assign == pt))
          parent_names <- lapply(parent_cols, function(pc) x_colnames[pc])
          if (all(vapply(parent_cols, function(pc) length(pc) >= 1L, logical(1)))) {
            ia_ok <- TRUE
            for (col_c in ia_cols) {
              parts <- strsplit(x_colnames[col_c], ":", fixed = TRUE)[[1L]]
              p_idx <- integer(length(f_rows))
              matched_by_name <- length(parts) == length(f_rows)
              if (matched_by_name) {
                for (pi in seq_along(f_rows)) {
                  hit <- match(parts[pi], parent_names[[pi]])
                  if (is.na(hit)) {
                    matched_by_name <- FALSE
                    break
                  }
                  p_idx[pi] <- parent_cols[[pi]][hit]
                }
              }
              if (!matched_by_name) {
                # Fallback: search unique parent product matching X[, col_c].
                target_v <- X[, col_c]
                tol_v <- 1e-10 * max(1, max(abs(target_v)))
                combos <- expand.grid(parent_cols, KEEP.OUT.ATTRS = FALSE)
                hits <- integer(0)
                for (ci in seq_len(nrow(combos))) {
                  cand <- X[, combos[ci, 1L]] * X[, combos[ci, 2L]]
                  if (length(f_rows) == 3L) {
                    cand <- cand * X[, combos[ci, 3L]]
                  }
                  if (max(abs(target_v - cand)) <= tol_v) {
                    hits <- c(hits, ci)
                  }
                }
                if (length(hits) == 1L) {
                  p_idx <- as.integer(unlist(combos[hits[1L], ], use.names = FALSE))
                } else {
                  ia_ok <- FALSE
                  break
                }
              } else {
                prod_v <- X[, p_idx[1L]] * X[, p_idx[2L]]
                if (length(p_idx) == 3L) {
                  prod_v <- prod_v * X[, p_idx[3L]]
                }
                if (max(abs(X[, col_c] - prod_v)) > 1e-10 * max(1, max(abs(X[, col_c])))) {
                  ia_ok <- FALSE
                  break
                }
              }
              if (any(p_idx %in% dynamic_basis_cols)) {
                ia_target <- c(ia_target, as.integer(col_c))
                ia_p1 <- c(ia_p1, as.integer(p_idx[1L]))
                ia_p2 <- c(ia_p2, as.integer(p_idx[2L]))
                ia_p3 <- c(ia_p3, if (length(p_idx) == 3L) as.integer(p_idx[3L]) else 0L)
              }
            }
          }
        }
      }

      if (!ia_ok) {
        for (fr in involved) {
          rnm <- factor_row_to_spec[[as.character(fr)]]
          if (!is.null(rnm) && rnm %in% names(rcs_specs)) {
            rcs_specs[[rnm]]$updatable <- FALSE
          }
        }
      }
    }
  }

  refit_args <- markov_model_refit_args(model) %||% list()
  scale_x <- isTRUE(refit_args[["scale"]])
  normwt <- isTRUE(refit_args[["normwt"]])
  pen_supplied <- !is.null(refit_args[["penalty"]]) ||
    !is.null(refit_args[["penalty.matrix"]])
  is_penalized <- orm_fit_is_penalized(model)
  penmat <- if (is_penalized) model$penalty.matrix else NULL

  # Pre-scaled working matrix and initial vector for FWB (exact X invariance).
  X_fwb <- X
  penmat_fwb <- penmat
  init_fwb <- coef_init
  xbar <- model$xbar
  xsd <- model$xsd
  if (scale_x && !is.null(xbar) && !is.null(xsd) && length(xbar) == p) {
    X_fwb <- sweep(sweep(X, 2L, xbar, "-"), 2L, xsd, "/")
    if (!is.null(penmat)) {
      penmat_fwb <- sweep(sweep(penmat, 1L, xsd, "/"), 2L, xsd, "/")
      storage.mode(penmat_fwb) <- "double"
    }
    b0 <- coef_init[-seq_len(k)]
    init_fwb[seq_len(k)] <- coef_init[seq_len(k)] + sum(b0 * xbar)
    init_fwb[-seq_len(k)] <- b0 * xsd
  }

  # Precompute sufficient-statistics compression buckets ONCE on the original
  # design matrix for both FWB and ordinary bootstrap.
  comp_info <- NULL
  if (
    isTRUE(getOption("mostr.compress", TRUE)) &&
      n >= 256L &&
      p > 0L
  ) {
    comp <- cpp_mostr_compress_rows(
      X = X_fwb,
      y_idx = rec$y_int,
      weights = double(),
      max_ratio = 0.65,
      probe_n = 2048L
    )
    if (isTRUE(comp$compressed)) {
      comp_info <- list(
        X = comp$x,
        y_idx = comp$y_idx,
        row_bucket = comp$row_bucket,
        n_unique = comp$n_unique
      )
      # Attach bucket-level raw x values for any updatable `ns()` or `rcs()`
      # terms so compressed discrete models update spline columns in-place
      # without falling back when knots shift across resamples.
      if (!scale_x && length(rcs_specs) > 0L) {
        rb <- as.integer(comp$row_bucket)
        for (rnm in names(rcs_specs)) {
          sp <- rcs_specs[[rnm]]
          if (!isTRUE(sp$updatable)) {
            next
          }
          if (sp$basis_type == 0L && sp$lin_col >= 1L && sp$lin_col <= p) {
            rcs_specs[[rnm]]$x_vals_comp <- as.double(comp$x[, sp$lin_col])
          } else if (!anyNA(sp$x_vals)) {
            x_bucket <- numeric(comp$n_unique)
            x_bucket[rb] <- sp$x_vals
            if (all(x_bucket[rb] == sp$x_vals)) {
              rcs_specs[[rnm]]$x_vals_comp <- as.double(x_bucket)
            }
          }
        }
      }
    }
  }

  # Factor original fit's info.matrix ONCE into reusable Schur factors.
  schur_cache <- NULL
  info_m <- model$info.matrix
  if (
    is.list(info_m) &&
      !is.null(info_m$a) &&
      !is.null(info_m$ab) &&
      !is.null(info_m$b)
  ) {
    a_m <- as.matrix(info_m$a)
    a_diag <- as.double(a_m[, 1L])
    a_sub <- if (k > 1L && ncol(a_m) >= 2L) {
      as.double(a_m[seq_len(k - 1L), 2L])
    } else {
      double()
    }
    ab_m <- as.matrix(info_m$ab)
    b_m <- as.matrix(info_m$b)
    storage.mode(ab_m) <- "double"
    storage.mode(b_m) <- "double"
    if (
      length(a_diag) == k &&
        nrow(ab_m) == k &&
        ncol(ab_m) == p &&
        nrow(b_m) == p &&
        ncol(b_m) == p
    ) {
      sc <- cpp_mostr_factor_schur_cache(a_diag, a_sub, ab_m, b_m)
      if (isTRUE(sc$ok)) {
        schur_cache <- sc
      }
    }
  }

  list(
    model = model,
    X = X,
    X_fwb = X_fwb,
    comp_info = comp_info,
    schur_cache = schur_cache,
    y_int = rec$y_int,
    ylevels = rec$ylevels,
    K = K,
    k = k,
    n = n,
    p = p,
    orig_w = orig_w,
    pat_ids = pat_ids,
    n_pat = n_pat,
    row_pat_idx = as.integer(row_pat_idx),
    pat_row_counts = pat_row_counts,
    pat_fac_ptr = pat_fac_ptr,
    pat_fac_lvl = pat_fac_l,
    total_fac_levels = as.integer(total_fac_levels),
    coef_init = coef_init,
    init_fwb = init_fwb,
    coef_names = coef_names,
    factor_checks = factor_checks,
    rcs_specs = rcs_specs,
    ia_target = as.integer(ia_target),
    ia_p1 = as.integer(ia_p1),
    ia_p2 = as.integer(ia_p2),
    ia_p3 = as.integer(ia_p3),
    boot_rcs_unsupported = boot_rcs_unsupported,
    scale_x = scale_x,
    xbar = xbar,
    xsd = xsd,
    normwt = normwt,
    pen_supplied = pen_supplied,
    is_penalized = is_penalized,
    penmat = penmat,
    penmat_fwb = penmat_fwb,
    maxit = as.integer(refit_args[["maxit"]] %||% 30L),
    eps = as.double(refit_args[["eps"]] %||% 5e-4),
    gradtol = as.double(refit_args[["gradtol"]] %||% 1e-3),
    abstol = as.double(refit_args[["abstol"]] %||% 1e10),
    minstepsize = as.double(refit_args[["minstepsize"]] %||% 0.01),
    maxetastep = as.double(refit_args[["maxetastep"]] %||% 15)
  )
}

# Batched multi-draw `mostr_fit` bootstrap / FWB refit kernel.
mostr_bootstrap_refit_batch <- function(
  ctx,
  method = c("bootstrap", "fwb"),
  pat_weights,
  n_threads = 1L,
  solver_mode = NULL
) {
  method <- match.arg(method)
  is_boot <- identical(method, "bootstrap")

  if (!is.matrix(pat_weights)) {
    pat_weights <- as.matrix(pat_weights)
  }
  n_boot <- ncol(pat_weights)
  nv <- ctx$k + ctx$p

  if (n_boot == 0L) {
    empty_mat <- matrix(numeric(0), nrow = nv, ncol = 0L)
    rownames(empty_mat) <- ctx$coef_names
    return(list(
      coef_mat = empty_mat,
      fallback = logical(0),
      draw_knots = NULL
    ))
  }

  if (nrow(pat_weights) != ctx$n_pat) {
    mostr_abort("`pat_weights` must have nrow equal to `ctx$n_pat`.")
  }

  # Penalized or scaled ordinary bootstrap or unsupported basis terms fall back
  # cleanly to R refits.
  if (
    is_boot &&
      (isTRUE(ctx$is_penalized) ||
        isTRUE(ctx$scale_x) ||
        isTRUE(ctx$boot_rcs_unsupported))
  ) {
    na_mat <- matrix(NA_real_, nrow = nv, ncol = n_boot)
    rownames(na_mat) <- ctx$coef_names
    return(list(
      coef_mat = na_mat,
      fallback = rep(TRUE, n_boot),
      draw_knots = NULL
    ))
  }

  if (storage.mode(pat_weights) != "double") {
    storage.mode(pat_weights) <- "double"
  }

  use_comp <- !is.null(ctx$comp_info)
  if (use_comp) {
    x_in <- ctx$comp_info$X
    y_in <- as.integer(ctx$comp_info$y_idx - 1L)
    rb_in <- as.integer(ctx$comp_info$row_bucket)
  } else {
    x_in <- if (is_boot) ctx$X else ctx$X_fwb
    y_in <- as.integer(ctx$y_int - 1L)
    rb_in <- integer(0)
  }

  pm_in <- if (is_boot || is.null(ctx$penmat_fwb)) {
    matrix(numeric(0), nrow = 0L, ncol = 0L)
  } else {
    ctx$penmat_fwb
  }
  init_in <- if (is_boot) ctx$coef_init else ctx$init_fwb

  has_cache <- !is.null(ctx$schur_cache) && isTRUE(ctx$schur_cache$ok)
  c_Daa <- if (has_cache) ctx$schur_cache$D_aa else double()
  c_Laa <- if (has_cache) ctx$schur_cache$L_aa else double()
  c_Z <- if (has_cache) {
    ctx$schur_cache$Z
  } else {
    matrix(numeric(0), nrow = 0L, ncol = 0L)
  }
  c_Ls <- if (has_cache) {
    ctx$schur_cache$Ls
  } else {
    matrix(numeric(0), nrow = 0L, ncol = 0L)
  }

  scale_fwb <- !is_boot &&
    isTRUE(ctx$scale_x) &&
    !is.null(ctx$xbar) &&
    !is.null(ctx$xsd)
  xbar_in <- if (scale_fwb) as.double(ctx$xbar) else double()
  xsd_in <- if (scale_fwb) as.double(ctx$xsd) else double()

  rcs_in <- if (is_boot && length(ctx$rcs_specs) > 0L) {
    lapply(unname(ctx$rcs_specs), function(sp) {
      if (use_comp) {
        if (!is.null(sp$x_vals_comp)) {
          sp$x_vals <- sp$x_vals_comp
        } else {
          sp$updatable <- FALSE
        }
      }
      sp
    })
  } else {
    list()
  }
  ia_t <- if (is_boot) ctx$ia_target else integer(0)
  ia_1 <- if (is_boot) ctx$ia_p1 else integer(0)
  ia_2 <- if (is_boot) ctx$ia_p2 else integer(0)
  ia_3 <- if (is_boot) ctx$ia_p3 else integer(0)

  if (is.null(solver_mode)) {
    solver_mode <- getOption("mostr.boot_solver", 0L)
  }
  if (
    is.null(n_threads) ||
      length(n_threads) != 1L ||
      is.na(n_threads) ||
      n_threads <= 1L
  ) {
    n_threads <- 1L
  } else {
    n_threads <- mostr_resolve_threads(workers = n_threads)
  }

  res <- cpp_mostr_bootstrap_batch(
    x = x_in,
    y = y_in,
    K = as.integer(ctx$K),
    orig_w = as.double(ctx$orig_w),
    row_pat_idx = as.integer(ctx$row_pat_idx),
    n_pat = as.integer(ctx$n_pat),
    use_comp = use_comp,
    row_bucket = rb_in,
    n_orig_rows = as.integer(ctx$n),
    pat_weights = pat_weights,
    is_boot = is_boot,
    normwt = isTRUE(ctx$normwt),
    penalty_matrix = pm_in,
    coef_init = as.double(init_in),
    scale_x = scale_fwb,
    xbar = xbar_in,
    xsd = xsd_in,
    cache_Daa = c_Daa,
    cache_Laa = c_Laa,
    cache_Z = c_Z,
    cache_Ls = c_Ls,
    pat_row_counts = as.integer(ctx$pat_row_counts),
    pat_fac_ptr = as.integer(ctx$pat_fac_ptr),
    pat_fac_lvl = as.integer(ctx$pat_fac_lvl),
    n_fac_lvls = as.integer(ctx$total_fac_levels),
    rcs_specs_r = rcs_in,
    ia_target = as.integer(ia_t),
    ia_p1 = as.integer(ia_1),
    ia_p2 = as.integer(ia_2),
    ia_p3 = as.integer(ia_3),
    maxit = as.integer(ctx$maxit),
    objtol = as.double(ctx$eps),
    gradtol = as.double(ctx$gradtol),
    paramtol = as.double(ctx$abstol),
    maxetastep = as.double(ctx$maxetastep),
    solver_mode = as.integer(solver_mode),
    n_threads = as.integer(n_threads)
  )

  coef_mat <- res$coef_mat
  rownames(coef_mat) <- ctx$coef_names

  draw_knots <- NULL
  if (is_boot && length(ctx$rcs_specs) > 0L && any(res$rcs_shifted)) {
    shifted_idx <- which(res$rcs_shifted)
    draw_knots <- res$knots_list[shifted_idx]
    names(draw_knots) <- names(ctx$rcs_specs)[shifted_idx]
  }

  list(
    coef_mat = coef_mat,
    fallback = res$fallback,
    draw_knots = draw_knots
  )
}

# Build a lightweight `mostr_fit` object from fast refit coefficients,
# preserving every field needed for prediction without robust covariance or
# starting rows.
mostr_wrap_fast_refit <- function(ctx, kof, weights, iter) {
  names(kof) <- ctx$coef_names
  m <- ctx$model
  m$coefficients <- kof
  m$var <- NULL
  m$orig.var <- NULL
  m$linear.predictors <- NULL
  m$u <- NULL
  m$info.matrix <- NULL
  m$iter <- as.integer(iter)
  m$weights <- weights
  m$clusterInfo <- NULL
  attr(m, "markov_robust_covariance") <- NULL
  attr(m, "markov_starting_profile_data") <- NULL
  attr(m, "markov_starting_profile_metadata") <- NULL
  m
}

# Fast single-draw FWB refit on exact invariant design matrix `ctx$X_fwb` +
# warm start. Returns a refitted `mostr_fit` object, or NULL to signal fallback.
mostr_fast_fwb_refit <- function(ctx, fwb_weights) {
  if (is.null(ctx)) {
    return(NULL)
  }
  idx <- match(ctx$pat_ids, as.character(fwb_weights$original_id))
  if (anyNA(idx)) {
    return(NULL)
  }
  pat_w <- as.double(fwb_weights$fwb_weight[idx])
  if (any(!is.finite(pat_w)) || any(pat_w < 0)) {
    return(NULL)
  }
  w_row <- ctx$orig_w * pat_w[ctx$row_pat_idx]
  w_work <- if (ctx$normwt) w_row * ctx$n / sum(w_row) else w_row

  if (!is.null(ctx$comp_info)) {
    w_u <- cpp_mostr_aggregate_weights(
      ctx$comp_info$row_bucket,
      as.double(w_work),
      ctx$comp_info$n_unique
    )
    x_solve <- ctx$comp_info$X
    y_solve <- ctx$comp_info$y_idx
    w_solve <- w_u
  } else {
    x_solve <- ctx$X_fwb
    y_solve <- ctx$y_int
    w_solve <- w_work
  }

  z <- mostr_solve_core(
    x = x_solve,
    y_int = y_solve,
    k = ctx$k,
    weights = w_solve,
    penmat = ctx$penmat_fwb,
    initial = ctx$init_fwb,
    maxit = ctx$maxit,
    eps = ctx$eps,
    gradtol = ctx$gradtol,
    abstol = ctx$abstol,
    minstepsize = ctx$minstepsize,
    maxetastep = ctx$maxetastep,
    compute_info = FALSE,
    compute_vcov = FALSE,
    scale_grad = ctx$scale_x,
    n_grad_scale = ctx$n,
    schur_cache = ctx$schur_cache,
    compress = FALSE
  )
  if (isTRUE(z$fail)) {
    return(NULL)
  }
  kof <- z$coef
  if (ctx$scale_x && ctx$p > 0L) {
    betas <- kof[-seq_len(ctx$k)]
    kof[seq_len(ctx$k)] <- kof[seq_len(ctx$k)] - sum(betas * ctx$xbar / ctx$xsd)
    kof[-seq_len(ctx$k)] <- betas / ctx$xsd
  }
  mostr_wrap_fast_refit(ctx, kof, w_work, z$iter)
}
