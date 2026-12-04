# Profile deduplication and factorized SOP execution plans.
#
# Avoids rebuilding large [n_pat * n_origins * (n_times - 1)] model matrices
# in R by:
# 1. Bit-exact O(N) C++ deduplication of identical covariate/starting-state
#    profiles (`deduplicate_sop_profiles()`).
# 2. Decomposing first-order transition design columns into patient-invariant
#    (time/gap/yprev), origin-invariant static (baseline covariates), bilinear
#    products (base * time, base * yprev), and general fallback blocks
#    (`compile_sop_factorized_plan()`).
# 3. Running both single point estimates (D = 1) and batched bootstrap/FWB
#    draws (D = B, with optional per-draw weights and shifted rcs() knots) in
#    one L1-resident vectorized C++ kernel (`cpp_run_sop_factorized_batch()`).

# Bit-exact deduplication of `data` on the model's used baseline variables plus
# `extra_keep_cols` (excluding `time_var` and `gap_var`, which are set at every
# visit). Returns NULL when deduplication cannot be safely applied (unknown
# formula variables or non-atomic columns).
deduplicate_sop_profiles <- function(
  model,
  data,
  settings,
  extra_keep_cols = character(),
  exclude_cols = character(),
  start_context = NULL
) {
  if (!mostr_use_fast_path()) {
    return(NULL)
  }
  if (!is.data.frame(data) || nrow(data) <= 1L) {
    return(NULL)
  }
  used <- markov_model_variables(model)
  if (is.null(used)) {
    return(NULL)
  }
  key_cols <- unique(c(
    setdiff(used, exclude_cols),
    setdiff(c(settings$p_var, settings$p2_var), exclude_cols),
    extra_keep_cols
  ))
  key_cols <- setdiff(key_cols, c(settings$time_var, settings$gap_var))
  key_cols <- intersect(key_cols, names(data))

  start_key <- markov_start_dedup_key(
    model = model,
    data = data,
    settings = settings,
    start_context = start_context
  )

  if (length(key_cols) == 0L && is.null(start_key)) {
    n <- nrow(data)
    return(list(
      first_idx = 1L,
      map = rep.int(1L, n),
      counts = as.integer(n),
      n_unique = 1L,
      n_orig = n,
      key_cols = character()
    ))
  }

  cols <- vector("list", length(key_cols) + as.integer(!is.null(start_key)))
  for (i in seq_along(key_cols)) {
    v <- data[[key_cols[i]]]
    if (!is.null(dim(v)) || is.list(v)) {
      return(NULL)
    }
    if (is.factor(v)) {
      cols[[i]] <- unclass(v)
    } else if (is.integer(v) || is.logical(v) || is.double(v) || is.character(v)) {
      cols[[i]] <- v
    } else {
      return(NULL)
    }
  }
  if (!is.null(start_key)) {
    cols[[length(key_cols) + 1L]] <- as.integer(start_key)
  }

  res <- cpp_dedup_profiles(cols)
  list(
    first_idx = res$first_idx,
    map = res$map,
    counts = res$counts,
    n_unique = length(res$first_idx),
    n_orig = nrow(data),
    key_cols = key_cols
  )
}

# Reconstruct orm design matrix along with its term `assign` vector and
# non-strata `Terms_ns` object so columns can be classified by term variables.
orm_model_matrix_with_terms <- function(model, newdata, include_intercept = TRUE) {
  if (!inherits(model, "orm") || is.null(model$Design) || is.null(model$sformula)) {
    return(NULL)
  }
  design <- model$Design
  newdata <- normalize_orm_prediction_data(model, newdata)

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
  if (length(strata_terms) > 0L) {
    return(NULL)
  }

  mf <- stats::model.frame(Terms, newdata, na.action = stats::na.pass)
  mm <- stats::model.matrix(Terms, mf)
  mm_assign <- attr(mm, "assign")
  X <- mm[, -1L, drop = FALSE]
  col_assign <- mm_assign[-1L]

  expected_cols <- design$colnames
  if (length(expected_cols) != ncol(X) || length(col_assign) != ncol(X)) {
    return(NULL)
  }
  colnames(X) <- expected_cols
  if (include_intercept) {
    X <- cbind("(Intercept)" = 1, X)
    col_assign <- c(0L, col_assign)
  }
  list(X = X, assign = col_assign, terms = Terms)
}

# Reconstruct vglm design matrix along with its term `assign` vector and `Terms`.
vglm_model_matrix_with_terms <- function(model, newdata) {
  terms_obj <- stats::delete.response(stats::terms(model))
  newdata <- normalize_vglm_prediction_data(model, newdata)
  frame <- stats::model.frame(
    terms_obj,
    newdata,
    na.action = stats::na.pass,
    xlev = model@xlevels
  )
  X <- stats::model.matrix(
    terms_obj,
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
  col_assign <- attr(X, "assign")
  if (is.null(col_assign) || length(col_assign) != ncol(X)) {
    return(NULL)
  }
  list(X = X, assign = col_assign, terms = terms_obj)
}

# Split effective coefficient matrix Gamma [M x P] into intercept cutpoints,
# PO columns (constant slope across thresholds), and non-PO columns.
split_gamma_po_npo <- function(Gamma, col_names, X_init) {
  intercept <- grep("Intercept", col_names, fixed = TRUE)
  if (length(intercept) != 1L || any(X_init[, intercept] != 1)) {
    return(NULL)
  }
  slopes <- setdiff(seq_along(col_names), intercept)
  is_po <- vapply(
    slopes,
    function(j) all(Gamma[, j] == Gamma[1L, j]),
    logical(1)
  )
  po_cols <- slopes[is_po]
  npo_cols <- slopes[!is_po]
  list(
    intercept = intercept,
    po_cols = po_cols,
    npo_cols = npo_cols
  )
}

# Extract (cutpoints [M x 1], po_coefs [n_po x 1], npo_coefs [M*n_npo x 1])
# from a single Gamma [M x P] matrix aligned to `plan$col_names`.
gamma_to_factorized_coefs <- function(Gamma, plan) {
  Gamma <- Gamma[, plan$col_names, drop = FALSE]
  M <- nrow(Gamma)
  cutpoints <- matrix(as.double(Gamma[, plan$intercept]), nrow = M, ncol = 1L)
  po_coefs <- if (length(plan$po_cols) > 0L) {
    matrix(as.double(Gamma[1L, plan$po_cols]), nrow = length(plan$po_cols), ncol = 1L)
  } else {
    matrix(numeric(0), nrow = 0L, ncol = 1L)
  }
  npo_coefs <- if (length(plan$npo_cols) > 0L) {
    matrix(as.double(Gamma[, plan$npo_cols]), nrow = M * length(plan$npo_cols), ncol = 1L)
  } else {
    matrix(numeric(0), nrow = 0L, ncol = 1L)
  }
  list(cutpoints = cutpoints, po_coefs = po_coefs, npo_coefs = npo_coefs)
}

# Extract (cutpoints [M x D], po_coefs [n_po x D], npo_coefs [0 x D]) from an
# ORM batched coefficient matrix `coef_mat` [(M + P_slope) x D].
orm_coef_mat_to_factorized <- function(coef_mat, plan, model) {
  M <- plan$M
  D <- ncol(coef_mat)
  cutpoints <- coef_mat[seq_len(M), , drop = FALSE]
  storage.mode(cutpoints) <- "double"
  slope_names <- names(stats::coef(model))[-seq_len(M)]
  po_names <- plan$col_names[plan$po_cols]
  idx <- match(po_names, slope_names)
  if (anyNA(idx)) {
    return(NULL)
  }
  po_coefs <- if (length(idx) > 0L) {
    m <- coef_mat[M + idx, , drop = FALSE]
    storage.mode(m) <- "double"
    m
  } else {
    matrix(numeric(0), nrow = 0L, ncol = D)
  }
  npo_coefs <- matrix(numeric(0), nrow = 0L, ncol = D)
  list(cutpoints = cutpoints, po_coefs = po_coefs, npo_coefs = npo_coefs)
}

# Build a compact factorized first-order SOP execution plan for `model` on
# (typically deduplicated) `newdata_u` [U rows]. Returns NULL if the formula
# has features requiring the general stacked plan (e.g., second-order p2_var,
# strata, or non-bilinear 3-way base*time*yprev interactions).
compile_sop_factorized_plan <- function(
  model,
  newdata_u,
  times,
  settings,
  profile_counts = NULL,
  rows_prepared = FALSE,
  mix_spec = NULL
) {
  if (!mostr_use_fast_path()) {
    return(NULL)
  }
  if (!is.null(settings$p2_var)) {
    return(NULL)
  }
  if (inherits(model, "robcov_vglm")) {
    model <- model$vglm_fit
  }
  is_mostr <- inherits(model, "mostr_fit") && !mostr_is_nonpo_fit(model)
  is_orm <- inherits(model, "orm") && !inherits(model, "blrm")
  is_vglm <- inherits(model, "vglm") && methods::is(model, "vglm")
  if (!is_mostr && !is_orm && !is_vglm) {
    return(NULL)
  }
  if (!is.null(mix_spec)) {
    newdata_u <- mix_spec$newdata_u_safe
  }
  if (!rows_prepared) {
    newdata_u <- prepare_prediction_rows(model, newdata_u, settings)
  }

  Gamma <- get_effective_coefs(model)
  validate_sop_threshold_count(Gamma, settings$y_levels)
  time_res <- resolve_sop_times(
    model,
    newdata_u,
    times,
    settings$time_var,
    default = "fast"
  )
  times <- time_res$times
  time_info <- time_res$time_info

  U <- nrow(newdata_u)
  n_times <- length(times)
  ylevel_names <- as_state_labels(settings$y_levels)
  n_states <- length(ylevel_names)
  M <- n_states - 1L
  absorb_idx <- which(ylevel_names %in% as_state_labels(settings$absorb))
  non_absorb_idx <- setdiff(seq_len(n_states), absorb_idx)
  O <- length(non_absorb_idx)
  p_var <- settings$p_var

  if (!p_var %in% names(newdata_u)) {
    mostr_abort("Previous-state variable `", p_var, "` not found in `newdata`.")
  }

  if (is.null(profile_counts)) {
    profile_counts <- rep.int(1L, U)
  } else {
    profile_counts <- as.integer(profile_counts)
  }

  eval_design_meta <- function(df) {
    res <- if (is_mostr) {
      mostr_model_matrix_with_terms(model, df, include_intercept = TRUE)
    } else if (is_orm) {
      orm_model_matrix_with_terms(model, df, include_intercept = TRUE)
    } else {
      vglm_model_matrix_with_terms(model, df)
    }
    if (is.null(res)) return(NULL)
    col_map <- match(colnames(Gamma), colnames(res$X))
    if (anyNA(col_map)) return(NULL)
    X <- res$X[, col_map, drop = FALSE]
    storage.mode(X) <- "double"
    list(X = X, assign = res$assign[col_map], terms = res$terms)
  }

  eval_design <- function(df) {
    X <- if (is_mostr) {
      mostr_model_matrix(model, df, include_intercept = TRUE)
    } else if (is_orm) {
      orm_model_matrix(model, df, include_intercept = TRUE)
    } else {
      vglm_prediction_design(model, df, stats::delete.response(stats::terms(model)))
    }
    col_map <- match(colnames(Gamma), colnames(X))
    if (anyNA(col_map)) {
      mostr_abort("Design matrix columns missing from the prediction design.")
    }
    X <- X[, col_map, drop = FALSE]
    storage.mode(X) <- "double"
    X
  }

  visit_rows <- function(df, index) {
    assign_sop_visit(
      df,
      settings = settings,
      times = times,
      index = index,
      time_info = time_info
    )
  }

  # 1. Build X_init ONCE (U rows) + extract term structure.
  init_meta <- eval_design_meta(visit_rows(newdata_u, 1L))
  if (is.null(init_meta)) {
    return(NULL)
  }
  X_init <- init_meta$X
  col_names <- colnames(X_init)
  col_assign <- init_meta$assign
  Terms <- init_meta$terms

  split_g <- split_gamma_po_npo(Gamma, col_names, X_init)
  if (is.null(split_g)) {
    return(NULL)
  }
  intercept <- split_g$intercept
  po_cols <- split_g$po_cols
  npo_cols <- split_g$npo_cols
  n_po <- length(po_cols)
  n_npo <- length(npo_cols)

  X_init_po <- if (n_po > 0L) X_init[, po_cols, drop = FALSE] else matrix(numeric(0), nrow = U, ncol = 0L)
  X_init_npo <- if (n_npo > 0L) X_init[, npo_cols, drop = FALSE] else matrix(numeric(0), nrow = U, ncol = 0L)

  miss_u_idx <- integer()
  X_init_po_mix <- matrix(numeric(0), nrow = 0L, ncol = 0L)
  X_init_npo_mix <- matrix(numeric(0), nrow = 0L, ncol = 0L)
  start_state_idx <- integer()
  if (!is.null(mix_spec)) {
    mix_rows <- if (isTRUE(rows_prepared)) {
      mix_spec$mix_rows_base
    } else {
      prepare_prediction_rows(model, mix_spec$mix_rows_base, settings)
    }
    X_init_mix <- eval_design(visit_rows(mix_rows, 1L))
    U_mix <- nrow(X_init_mix)
    miss_u_idx <- as.integer(mix_spec$miss_u_idx)
    X_init_po_mix <- if (n_po > 0L) {
      X_init_mix[, po_cols, drop = FALSE]
    } else {
      matrix(numeric(0), nrow = U_mix, ncol = 0L)
    }
    X_init_npo_mix <- if (n_npo > 0L) {
      X_init_mix[, npo_cols, drop = FALSE]
    } else {
      matrix(numeric(0), nrow = U_mix, ncol = 0L)
    }
    start_state_idx <- as.integer(mix_spec$start_state_idx)
  }

  # Map each full-X column index to its 1-based position in po_cols or npo_cols.
  po_pos <- stats::setNames(seq_len(n_po), as.character(po_cols))
  npo_pos <- stats::setNames(seq_len(n_npo), as.character(npo_cols))

  # 2. Classify every formula term by variable dependency.
  factors_mat <- attr(Terms, "factors")
  term_labels <- attr(Terms, "term.labels")
  n_terms <- length(term_labels)
  time_vars <- c(settings$time_var, settings$gap_var)
  prev_vars <- c(p_var)

  term_uses_time <- logical(n_terms)
  term_uses_prev <- logical(n_terms)
  term_uses_base <- logical(n_terms)
  term_factor_rows <- vector("list", n_terms)

  if (n_terms > 0L) {
    if (is.null(factors_mat) || ncol(factors_mat) != n_terms) {
      return(NULL)
    }
    factor_row_vars <- lapply(rownames(factors_mat), function(nm) {
      tryCatch(all.vars(str2lang(nm)), error = function(e) character())
    })
    for (m in seq_len(n_terms)) {
      f_rows <- which(factors_mat[, m] > 0L)
      term_factor_rows[[m]] <- f_rows
      rv <- unique(unlist(factor_row_vars[f_rows], use.names = FALSE))
      if (length(rv) == 0L || any(!rv %in% names(newdata_u))) {
        return(NULL)
      }
      term_uses_time[m] <- any(rv %in% time_vars)
      term_uses_prev[m] <- any(rv %in% prev_vars)
      term_uses_base[m] <- any(!rv %in% c(time_vars, prev_vars))
    }
  }

  # Classify slope columns.
  slope_cols <- c(po_cols, npo_cols)
  col_kind <- stats::setNames(character(length(col_names)), col_names)
  for (j in slope_cols) {
    tm <- col_assign[j]
    if (is.na(tm) || tm < 1L || tm > n_terms) {
      return(NULL)
    }
    ub <- term_uses_base[tm]
    ut <- term_uses_time[tm]
    up <- term_uses_prev[tm]
    if (!ub) {
      col_kind[j] <- if (ut && !up) "pat_time" else if (!ut && up) "pat_prev" else "pat_both"
    } else if (!ut && !up) {
      col_kind[j] <- "stat"
    } else if (ut && !up) {
      col_kind[j] <- "vis"
    } else if (!ut && up) {
      col_kind[j] <- "bp"
    } else {
      col_kind[j] <- "gen3"
    }
  }

  # 3-way base * time * prev interactions fall back cleanly to stacked plan.
  if (any(col_kind == "gen3")) {
    return(NULL)
  }

  pat_cols <- which(col_kind %in% c("pat_time", "pat_prev", "pat_both"))
  stat_cols <- which(col_kind == "stat")
  vis_cols <- which(col_kind == "vis")
  bp_cols <- which(col_kind == "bp")

  pat_po_cols <- intersect(pat_cols, po_cols)
  pat_npo_cols <- intersect(pat_cols, npo_cols)
  stat_po_cols <- intersect(stat_cols, po_cols)
  stat_npo_cols <- intersect(stat_cols, npo_cols)

  n_trans <- max(0L, n_times - 1L)

  # 3. Build patient-invariant block X_pat ONCE on only (T - 1) * O dummy rows!
  # Vectorized construction avoids `do.call(rbind, ...)` overhead (~16 ms on 27 dfs).
  if (n_trans > 0L && O > 0L && (length(pat_cols) > 0L || length(vis_cols) > 0L || length(bp_cols) > 0L)) {
    base1 <- newdata_u[1L, , drop = FALSE]
    dyn_df <- base1[rep.int(1L, n_trans * O), , drop = FALSE]
    t_vals <- times[seq.int(2L, n_times)]
    dyn_df[[settings$time_var]] <- if (isTRUE(time_info$is_factor)) {
      factor(
        rep(as.character(t_vals), each = O),
        levels = time_info$levels,
        ordered = isTRUE(time_info$ordered)
      )
    } else {
      rep(t_vals, each = O)
    }
    if (!is.null(settings$gap_var)) {
      gap_vals <- times[seq.int(2L, n_times)] - times[seq_len(n_trans)]
      dyn_df[[settings$gap_var]] <- rep(gap_vals, each = O)
    }
    prev_seq <- make_previous_state_column(
      states = ylevel_names[non_absorb_idx],
      prototype = newdata_u[[p_var]],
      n = 1L,
      p_var = p_var
    )
    dyn_df[[p_var]] <- rep(prev_seq, times = n_trans)
    rownames(dyn_df) <- NULL
    X_dyn_full <- eval_design(dyn_df)
  } else {
    X_dyn_full <- matrix(numeric(0), nrow = n_trans * O, ncol = length(col_names))
    colnames(X_dyn_full) <- col_names
  }

  X_pat_po <- if (length(pat_po_cols) > 0L && n_trans > 0L && O > 0L) {
    X_dyn_full[, pat_po_cols, drop = FALSE]
  } else {
    matrix(numeric(0), nrow = n_trans * O, ncol = 0L)
  }
  X_pat_npo <- if (length(pat_npo_cols) > 0L && n_trans > 0L && O > 0L) {
    X_dyn_full[, pat_npo_cols, drop = FALSE]
  } else {
    matrix(numeric(0), nrow = n_trans * O, ncol = 0L)
  }

  # 4. Extract origin-invariant static block directly from X_init (0 model.matrix calls!).
  X_stat_po <- if (length(stat_po_cols) > 0L) {
    X_init[, stat_po_cols, drop = FALSE]
  } else {
    matrix(numeric(0), nrow = U, ncol = 0L)
  }
  X_stat_npo <- if (length(stat_npo_cols) > 0L) {
    X_init[, stat_npo_cols, drop = FALSE]
  } else {
    matrix(numeric(0), nrow = U, ncol = 0L)
  }

  # 5. Detect exact bilinear decompositions for PO vis (base * time) and bp (base * prev)
  #    columns, verifying numerically on both X_init and a tiny multi-profile/visit/origin probe!
  bvis_coef_idx <- integer()
  bvis_stat_idx <- integer()
  bvis_time_idx <- integer()
  bprev_coef_idx <- integer()
  bprev_stat_idx <- integer()
  bprev_prev_idx <- integer()

  # Candidate pure-time and pure-prev columns in X_dyn_full.
  time_only_cols <- which(col_kind == "pat_time")
  prev_only_cols <- which(col_kind == "pat_prev")

  X_time <- if (length(time_only_cols) > 0L && n_trans > 0L && O > 0L) {
    # Pure time columns are identical across origins o = 1..O -> take o = 1 for each tv.
    X_dyn_full[(seq_len(n_trans) - 1L) * O + 1L, time_only_cols, drop = FALSE]
  } else {
    matrix(numeric(0), nrow = n_trans, ncol = 0L)
  }
  X_prev <- if (length(prev_only_cols) > 0L && n_trans > 0L && O > 0L) {
    # Pure prev columns are identical across visits tv = 1..n_trans -> take tv = 1.
    X_dyn_full[seq_len(O), prev_only_cols, drop = FALSE]
  } else {
    matrix(numeric(0), nrow = O, ncol = 0L)
  }

  rem_vis_cols <- vis_cols
  rem_bp_cols <- bp_cols

  need_probe <- (n_trans > 0L && O > 0L) && (
    (length(intersect(vis_cols, po_cols)) > 0L && length(stat_po_cols) > 0L && length(time_only_cols) > 0L) ||
    (length(intersect(bp_cols, po_cols)) > 0L && length(stat_po_cols) > 0L && length(prev_only_cols) > 0L)
  )

  if (need_probe) {
    # Diverse probe covering the peak of every static, time, and prev basis
    # column so no interaction column can vanish identically on the probe while
    # being nonzero elsewhere (e.g. `tx = 0` on sampled rows or `rcs(time)`
    # nonlinear columns that are 0 before inner knots).
    p_u <- c(1L, min(2L, U), U)
    if (ncol(X_stat_po) > 0L) {
      for (sc_i in seq_len(ncol(X_stat_po))) {
        v <- X_stat_po[, sc_i]
        p_u <- c(p_u, which.max(abs(v)), which.min(v), which.max(v))
      }
    }
    p_u <- unique(p_u[p_u >= 1L & p_u <= U])

    p_tv <- c(1L, n_trans)
    if (ncol(X_time) > 0L) {
      for (tc_i in seq_len(ncol(X_time))) {
        v <- X_time[, tc_i]
        nz <- which(abs(v) > 0)
        p_tv <- c(p_tv, which.max(abs(v)), if (length(nz) > 0L) nz[1L] else 1L)
      }
    }
    p_tv <- unique(p_tv[p_tv >= 1L & p_tv <= n_trans])

    p_o <- c(1L, O)
    if (ncol(X_prev) > 0L) {
      for (pc_i in seq_len(ncol(X_prev))) {
        v <- X_prev[, pc_i]
        p_o <- c(p_o, which.max(abs(v)))
      }
    }
    p_o <- unique(p_o[p_o >= 1L & p_o <= O])

    n_pu <- length(p_u)
    n_ptv <- length(p_tv)
    n_po <- length(p_o)
    probe_df <- newdata_u[rep(p_u, times = n_ptv * n_po), , drop = FALSE]
    pt_vals <- times[p_tv + 1L]
    probe_df[[settings$time_var]] <- if (isTRUE(time_info$is_factor)) {
      factor(
        rep(as.character(pt_vals), each = n_po * n_pu),
        levels = time_info$levels,
        ordered = isTRUE(time_info$ordered)
      )
    } else {
      rep(pt_vals, each = n_po * n_pu)
    }
    if (!is.null(settings$gap_var)) {
      pg_vals <- times[p_tv + 1L] - times[p_tv]
      probe_df[[settings$gap_var]] <- rep(pg_vals, each = n_po * n_pu)
    }
    probe_prev <- make_previous_state_column(
      states = ylevel_names[non_absorb_idx[p_o]],
      prototype = newdata_u[[p_var]],
      n = n_pu,
      p_var = p_var
    )
    probe_df[[p_var]] <- rep(probe_prev, times = n_ptv)
    rownames(probe_df) <- NULL
    X_probe <- eval_design(probe_df)

    # Map factor rows to their main-effect term columns.
    find_main_cols <- function(f_rows) {
      hit <- integer()
      for (m in seq_len(n_terms)) {
        if (length(term_factor_rows[[m]]) == length(f_rows) &&
            all(term_factor_rows[[m]] %in% f_rows)) {
          hit <- which(col_assign == m)
          break
        }
      }
      hit
    }

    match_bilinear_term <- function(term_cols, stat_cands, dyn_cands) {
      if (length(stat_cands) == 0L || length(dyn_cands) == 0L) {
        return(NULL)
      }
      matched_s <- integer(length(term_cols))
      matched_d <- integer(length(term_cols))
      for (idx in seq_along(term_cols)) {
        cc <- term_cols[idx]
        target_init <- X_init[, cc]
        target_probe <- X_probe[, cc]
        tol_init <- 1e-12 * max(1, max(abs(target_init)))
        tol_probe <- 1e-12 * max(1, max(abs(target_probe)))
        hits_s <- integer()
        hits_d <- integer()
        for (sc in stat_cands) {
          for (dc in dyn_cands) {
            if (max(abs(target_probe - X_probe[, sc] * X_probe[, dc])) <= tol_probe &&
                max(abs(target_init - X_init[, sc] * X_init[, dc])) <= tol_init) {
              hits_s <- c(hits_s, sc)
              hits_d <- c(hits_d, dc)
            }
          }
        }
        if (length(hits_s) == 0L) {
          return(NULL)
        }
        if (length(hits_s) > 1L) {
          # Ambiguous match is only safe when the matched static column is
          # identically 0 across all U profiles (making the interaction 0).
          all_zero_stat <- vapply(
            hits_s,
            function(sc) max(abs(X_init[, sc])) == 0,
            logical(1)
          )
          if (!all(all_zero_stat)) {
            return(NULL)
          }
        }
        matched_s[idx] <- hits_s[1L]
        matched_d[idx] <- hits_d[1L]
      }
      list(stat_col = matched_s, dyn_col = matched_d)
    }

    # Try matching each PO vis interaction term as stat * time.
    vis_po_terms <- unique(col_assign[intersect(vis_cols, po_cols)])
    matched_vis <- integer()
    for (tm in vis_po_terms) {
      t_cols <- intersect(which(col_assign == tm), po_cols)
      f_rows <- term_factor_rows[[tm]]
      if (length(f_rows) != 2L) next
      f_is_time <- vapply(f_rows, function(fr) {
        rv <- all.vars(str2lang(rownames(factors_mat)[fr]))
        any(rv %in% time_vars) && !any(!rv %in% time_vars)
      }, logical(1))
      f_is_base <- vapply(f_rows, function(fr) {
        rv <- all.vars(str2lang(rownames(factors_mat)[fr]))
        length(rv) > 0L && !any(rv %in% c(time_vars, prev_vars))
      }, logical(1))
      if (sum(f_is_time) != 1L || sum(f_is_base) != 1L) next
      s_cands <- intersect(find_main_cols(f_rows[f_is_base]), stat_po_cols)
      t_cands <- intersect(find_main_cols(f_rows[f_is_time]), time_only_cols)
      mb <- match_bilinear_term(t_cols, s_cands, t_cands)
      if (!is.null(mb)) {
        bvis_coef_idx <- c(bvis_coef_idx, unname(po_pos[as.character(t_cols)]))
        bvis_stat_idx <- c(bvis_stat_idx, match(mb$stat_col, stat_po_cols))
        bvis_time_idx <- c(bvis_time_idx, match(mb$dyn_col, time_only_cols))
        matched_vis <- c(matched_vis, t_cols)
      }
    }
    rem_vis_cols <- setdiff(vis_cols, matched_vis)

    # Try matching each PO bp interaction term as stat * prev.
    bp_po_terms <- unique(col_assign[intersect(bp_cols, po_cols)])
    matched_bp <- integer()
    for (tm in bp_po_terms) {
      t_cols <- intersect(which(col_assign == tm), po_cols)
      f_rows <- term_factor_rows[[tm]]
      if (length(f_rows) != 2L) next
      f_is_prev <- vapply(f_rows, function(fr) {
        rv <- all.vars(str2lang(rownames(factors_mat)[fr]))
        any(rv %in% prev_vars) && !any(!rv %in% prev_vars)
      }, logical(1))
      f_is_base <- vapply(f_rows, function(fr) {
        rv <- all.vars(str2lang(rownames(factors_mat)[fr]))
        length(rv) > 0L && !any(rv %in% c(time_vars, prev_vars))
      }, logical(1))
      if (sum(f_is_prev) != 1L || sum(f_is_base) != 1L) next
      s_cands <- intersect(find_main_cols(f_rows[f_is_base]), stat_po_cols)
      p_cands <- intersect(find_main_cols(f_rows[f_is_prev]), prev_only_cols)
      mb <- match_bilinear_term(t_cols, s_cands, p_cands)
      if (!is.null(mb)) {
        bprev_coef_idx <- c(bprev_coef_idx, unname(po_pos[as.character(t_cols)]))
        bprev_stat_idx <- c(bprev_stat_idx, match(mb$stat_col, stat_po_cols))
        bprev_prev_idx <- c(bprev_prev_idx, match(mb$dyn_col, prev_only_cols))
        matched_bp <- c(matched_bp, t_cols)
      }
    }
    rem_bp_cols <- setdiff(bp_cols, matched_bp)
  }

  # 6. Build any remaining non-bilinear vis columns [(T - 1) * U] (only U rows/visit!).
  vis_po_cols <- intersect(rem_vis_cols, po_cols)
  vis_npo_cols <- intersect(rem_vis_cols, npo_cols)
  if (length(rem_vis_cols) > 0L && n_trans > 0L && O > 0L) {
    vis_list <- vector("list", n_trans)
    base_fixed_p <- newdata_u
    base_fixed_p[[p_var]] <- make_previous_state_column(
      states = ylevel_names[non_absorb_idx[1L]],
      prototype = newdata_u[[p_var]],
      n = U,
      p_var = p_var
    )
    for (tv in seq_len(n_trans)) {
      vis_list[[tv]] <- eval_design(visit_rows(base_fixed_p, tv + 1L))
    }
    X_vis_full <- do.call(rbind, vis_list)
    X_vis_po <- if (length(vis_po_cols) > 0L) X_vis_full[, vis_po_cols, drop = FALSE] else matrix(numeric(0), nrow = n_trans * U, ncol = 0L)
    X_vis_npo <- if (length(vis_npo_cols) > 0L) X_vis_full[, vis_npo_cols, drop = FALSE] else matrix(numeric(0), nrow = n_trans * U, ncol = 0L)
  } else {
    X_vis_po <- matrix(numeric(0), nrow = n_trans * U, ncol = 0L)
    X_vis_npo <- matrix(numeric(0), nrow = n_trans * U, ncol = 0L)
  }

  # 7. Build any remaining non-bilinear bp columns [U * O] (evaluated ONCE, not x T!).
  bp_po_cols <- intersect(rem_bp_cols, po_cols)
  bp_npo_cols <- intersect(rem_bp_cols, npo_cols)
  if (length(rem_bp_cols) > 0L && n_trans > 0L && O > 0L) {
    d_t2 <- visit_rows(newdata_u, 2L)
    d_uo <- d_t2[rep(seq_len(U), times = O), , drop = FALSE]
    d_uo[[p_var]] <- make_previous_state_column(
      states = ylevel_names[non_absorb_idx],
      prototype = newdata_u[[p_var]],
      n = U,
      p_var = p_var
    )
    X_bp_full <- eval_design(d_uo)
    X_bp_po <- if (length(bp_po_cols) > 0L) X_bp_full[, bp_po_cols, drop = FALSE] else matrix(numeric(0), nrow = U * O, ncol = 0L)
    X_bp_npo <- if (length(bp_npo_cols) > 0L) X_bp_full[, bp_npo_cols, drop = FALSE] else matrix(numeric(0), nrow = U * O, ncol = 0L)
  } else {
    X_bp_po <- matrix(numeric(0), nrow = U * O, ncol = 0L)
    X_bp_npo <- matrix(numeric(0), nrow = U * O, ncol = 0L)
  }

  structure(
    list(
      U = U,
      T = n_times,
      M = M,
      K = n_states,
      O = O,
      times = times,
      y_levels = ylevel_names,
      absorb = as_state_labels(settings$absorb),
      non_absorb_idx = as.integer(non_absorb_idx),
      absorb_idx = as.integer(absorb_idx),
      col_names = col_names,
      col_assign = col_assign,
      Terms = Terms,
      intercept = intercept,
      po_cols = po_cols,
      npo_cols = npo_cols,
      pat_po_cols = pat_po_cols,
      pat_npo_cols = pat_npo_cols,
      stat_po_cols = stat_po_cols,
      stat_npo_cols = stat_npo_cols,
      time_only_cols = time_only_cols,
      prev_only_cols = prev_only_cols,
      vis_po_cols = vis_po_cols,
      vis_npo_cols = vis_npo_cols,
      bp_po_cols = bp_po_cols,
      bp_npo_cols = bp_npo_cols,
      pat_po_coef_idx = as.integer(unname(po_pos[as.character(pat_po_cols)])),
      pat_npo_coef_idx = as.integer(unname(npo_pos[as.character(pat_npo_cols)])),
      stat_po_coef_idx = as.integer(unname(po_pos[as.character(stat_po_cols)])),
      stat_npo_coef_idx = as.integer(unname(npo_pos[as.character(stat_npo_cols)])),
      vis_po_coef_idx = as.integer(unname(po_pos[as.character(vis_po_cols)])),
      vis_npo_coef_idx = as.integer(unname(npo_pos[as.character(vis_npo_cols)])),
      bp_po_coef_idx = as.integer(unname(po_pos[as.character(bp_po_cols)])),
      bp_npo_coef_idx = as.integer(unname(npo_pos[as.character(bp_npo_cols)])),
      bvis_coef_idx = as.integer(bvis_coef_idx),
      bvis_stat_idx = as.integer(bvis_stat_idx),
      bvis_time_idx = as.integer(bvis_time_idx),
      bprev_coef_idx = as.integer(bprev_coef_idx),
      bprev_stat_idx = as.integer(bprev_stat_idx),
      bprev_prev_idx = as.integer(bprev_prev_idx),
      X_init_po = X_init_po,
      X_init_npo = X_init_npo,
      miss_u_idx = miss_u_idx,
      X_init_po_mix = X_init_po_mix,
      X_init_npo_mix = X_init_npo_mix,
      start_state_idx = start_state_idx,
      X_pat_po = X_pat_po,
      X_pat_npo = X_pat_npo,
      X_stat_po = X_stat_po,
      X_stat_npo = X_stat_npo,
      X_time = X_time,
      X_prev = X_prev,
      X_vis_po = X_vis_po,
      X_vis_npo = X_vis_npo,
      X_bp_po = X_bp_po,
      X_bp_npo = X_bp_npo,
      profile_counts = profile_counts,
      n_profiles_orig = sum(profile_counts)
    ),
    class = "markov_sop_factorized_plan"
  )
}

# Build C++ shifted-rcs() update specs for ordinary bootstrap draws where
# resampled knots differ from the fitted knots (`draw_knots` from Track B).
# Any draw with an unsupported shifted-knot interaction is marked in `fallback`
# so the caller runs the exact R fallback draw.
build_factorized_rcs_updates <- function(
  plan,
  model,
  newdata_u,
  settings,
  draw_knots,
  fallback
) {
  if (
    is.null(draw_knots) ||
      length(draw_knots) == 0L ||
      !inherits(model, c("mostr_fit", "orm"))
  ) {
    return(list(stat = list(), time = list(), fallback = fallback))
  }

  is_mostr <- inherits(model, "mostr_fit") && !mostr_is_nonpo_fit(model)
  pv_splines <- if (is_mostr) mostr_extract_predvar_splines(model) else list()
  design <- if (!is_mostr) model$Design else NULL
  if (!is_mostr && (is.null(design) || is.null(design$name) || is.null(design$assume.code))) {
    return(list(stat = list(), time = list(), fallback = rep(TRUE, length(fallback))))
  }

  D <- length(fallback)
  po_names <- plan$col_names[plan$po_cols]
  stat_names <- plan$col_names[plan$stat_po_cols]
  pat_names <- plan$col_names[plan$pat_po_cols]
  time_names <- plan$col_names[plan$time_only_cols]

  stat_updates <- list()
  time_updates <- list()
  factors_mat <- attr(plan$Terms, "factors")

  eval_rcs_ref <- function(x, knots) {
    mostr_eval_rcs_nonlin_basis(x, knots)
  }

  for (var_nm in names(draw_knots)) {
    km <- draw_knots[[var_nm]]
    if (is.null(km) || !is.matrix(km) || ncol(km) != D || nrow(km) < 2L) {
      next
    }

    if (is_mostr) {
      sp_pv <- pv_splines[[var_nm]]
      if (is.null(sp_pv) || length(sp_pv$orig_knots) != nrow(km)) {
        fallback[] <- TRUE
        next
      }
      basis_type <- as.integer(sp_pv$basis_type)
      orig_knots <- sp_pv$orig_knots
      nk <- nrow(km)
      row_match <- match(sp_pv$row_label, rownames(factors_mat))
      if (is.na(row_match)) {
        fallback[] <- TRUE
        next
      }
      main_tm <- which(
        factors_mat[row_match, ] > 0L &
          colSums(factors_mat > 0L) == 1L
      )
      if (length(main_tm) != 1L) {
        fallback[] <- TRUE
        next
      }
      main_cols <- which(plan$col_assign == main_tm)
      if (basis_type == 1L) {
        n_nl <- nk - 1L
        if (length(main_cols) != n_nl) {
          fallback[] <- TRUE
          next
        }
        lin_name <- character(0)
        nl_names <- plan$col_names[main_cols]
        eval_basis_ref <- mostr_eval_ns_basis
        bad_d <- apply(km, 2L, function(k) {
          any(!is.finite(k)) || any(diff(k) <= 0)
        })
      } else {
        if (nk < 3L || length(main_cols) != nk - 1L) {
          fallback[] <- TRUE
          next
        }
        n_nl <- nk - 2L
        lin_name <- plan$col_names[main_cols[1L]]
        nl_names <- plan$col_names[main_cols[-1L]]
        eval_basis_ref <- eval_rcs_ref
        bad_d <- apply(km, 2L, function(k) {
          any(!is.finite(k)) || k[nk] <= k[1L] || k[nk] <= k[nk - 1L]
        })
      }
    } else {
      basis_type <- 0L
      if (nrow(km) < 3L) {
        next
      }
      fi <- which(design$name == var_nm)
      if (length(fi) != 1L || design$assume.code[fi] != 4L) {
        fallback[] <- TRUE
        next
      }
      orig_knots <- design$parms[[var_nm]]
      if (!is.null(attr(orig_knots, "pcparms")) || length(orig_knots) != nrow(km)) {
        fallback[] <- TRUE
        next
      }
      nk <- nrow(km)
      n_nl <- nk - 2L
      lin_name <- var_nm
      nl_names <- paste0(var_nm, vapply(seq_len(n_nl), function(j) paste(rep("'", j), collapse = ""), character(1)))
      eval_basis_ref <- eval_rcs_ref
      bad_d <- apply(km, 2L, function(k) {
        any(!is.finite(k)) || k[nk] <= k[1L] || k[nk] <= k[nk - 1L]
      })
    }

    fallback <- fallback | bad_d

    # Identify all formula terms involving `var_nm`.
    involves_row <- vapply(rownames(factors_mat), function(rn) {
      var_nm %in% all.vars(str2lang(rn))
    }, logical(1))
    terms_with_var <- which(colSums(factors_mat[involves_row, , drop = FALSE]) > 0L)
    cols_with_var <- which(plan$col_assign %in% terms_with_var)

    is_time_var <- identical(var_nm, settings$time_var)
    if (is_time_var) {
      if (!is.numeric(plan$times)) {
        fallback[] <- TRUE
        next
      }
      init_nl_idx <- match(nl_names, po_names)
      pat_nl_idx <- match(nl_names, pat_names)
      time_nl_idx <- match(nl_names, time_names)
      if (anyNA(init_nl_idx)) {
        fallback[] <- TRUE
        next
      }
      # Verify basis formula against fitted X_init at t=0.
      ref0 <- eval_basis_ref(as.double(plan$times[1L]), orig_knots)
      if (max(abs(plan$X_init_po[1L, init_nl_idx] - as.double(ref0))) > 1e-10) {
        fallback[] <- TRUE
        next
      }
      po_init_targets <- as.integer(init_nl_idx)
      po_pat_targets <- as.integer(ifelse(is.na(pat_nl_idx), 0L, pat_nl_idx))
      time_col_targets <- as.integer(ifelse(is.na(time_nl_idx), 0L, time_nl_idx))
      basis_targets <- seq_len(n_nl)
      mult_targets <- rep.int(0L, n_nl)

      # Support bilinear static * spline(time) interactions:
      # t = 1..T-1 is updated via time_col_targets -> X_time -> eff_vis;
      # t = 0 X_init interaction columns are updated via mult_stat_idx!
      base_cols <- plan$po_cols[match(c(lin_name, nl_names), po_names)]
      extra_cols <- setdiff(cols_with_var, base_cols)
      supported_extra <- TRUE
      for (ec in extra_cols) {
        pc_pos <- match(ec, plan$po_cols)
        if (is.na(pc_pos)) {
          supported_extra <- FALSE
          break
        }
        bvis_hit <- which(plan$bvis_coef_idx == pc_pos)
        if (length(bvis_hit) != 1L) {
          supported_extra <- FALSE
          break
        }
        t_col <- plan$bvis_time_idx[bvis_hit]
        s_col <- plan$bvis_stat_idx[bvis_hit]
        t_orig_name <- time_names[t_col]
        if (length(lin_name) == 1L && identical(t_orig_name, lin_name)) {
          # Linear base * time term of rcs(): unaffected by knot shifts!
          next
        }
        j_hit <- match(t_orig_name, nl_names)
        if (is.na(j_hit)) {
          supported_extra <- FALSE
          break
        }
        target_init <- plan$X_init_po[, pc_pos]
        pred_init <- plan$X_stat_po[, s_col] * ref0[1L, j_hit]
        if (max(abs(target_init - pred_init)) > 1e-10 * max(1, max(abs(target_init)))) {
          supported_extra <- FALSE
          break
        }
        po_init_targets <- c(po_init_targets, as.integer(pc_pos))
        po_pat_targets <- c(po_pat_targets, 0L)
        time_col_targets <- c(time_col_targets, 0L)
        basis_targets <- c(basis_targets, as.integer(j_hit))
        mult_targets <- c(mult_targets, as.integer(s_col))
      }
      if (!supported_extra) {
        shifted <- !fallback & apply(km, 2L, function(k) max(abs(k - orig_knots)) > 1e-12)
        fallback <- fallback | shifted
        next
      }
      storage.mode(km) <- "double"
      time_updates[[length(time_updates) + 1L]] <- list(
        basis_type = as.integer(basis_type),
        times_val = as.double(plan$times),
        knots = km,
        po_init_idx = po_init_targets,
        po_pat_idx = po_pat_targets,
        time_col_idx = time_col_targets,
        basis_j = basis_targets,
        mult_stat_idx = mult_targets
      )
    } else {
      # Static baseline spline(var_nm) (e.g., age or tx * spline(age)).
      if (!var_nm %in% names(newdata_u) || !is.numeric(newdata_u[[var_nm]])) {
        fallback[] <- TRUE
        next
      }
      x_vals <- as.double(newdata_u[[var_nm]])
      init_nl_idx <- match(nl_names, po_names)
      stat_nl_idx <- match(nl_names, stat_names)
      if (anyNA(init_nl_idx) || anyNA(stat_nl_idx)) {
        fallback[] <- TRUE
        next
      }
      ref_mat <- eval_basis_ref(x_vals, orig_knots)
      if (max(abs(plan$X_stat_po[, stat_nl_idx, drop = FALSE] - ref_mat)) > 1e-10 * max(1, max(abs(ref_mat)))) {
        fallback[] <- TRUE
        next
      }

      base_cols <- plan$po_cols[match(c(lin_name, nl_names), po_names)]
      extra_cols <- setdiff(cols_with_var, base_cols)
      po_init_targets <- as.integer(init_nl_idx)
      po_stat_targets <- as.integer(stat_nl_idx)
      basis_targets <- seq_len(n_nl)
      mult_targets <- rep.int(0L, n_nl)

      supported_extra <- TRUE
      for (ec in extra_cols) {
        if (!ec %in% plan$stat_po_cols) {
          supported_extra <- FALSE
          break
        }
        sc_pos <- match(ec, plan$stat_po_cols)
        pc_pos <- match(ec, plan$po_cols)
        target_vec <- plan$X_stat_po[, sc_pos]
        tol <- 1e-10 * max(1, max(abs(target_vec)))
        other_stat <- setdiff(seq_len(ncol(plan$X_stat_po)), c(stat_nl_idx, sc_pos))
        if (basis_type == 0L) {
          is_linear_int <- FALSE
          for (os in other_stat) {
            if (max(abs(target_vec - x_vals * plan$X_stat_po[, os])) <= tol) {
              is_linear_int <- TRUE
              break
            }
          }
          if (is_linear_int) next
        }
        found_j <- FALSE
        for (j in seq_len(n_nl)) {
          for (os in other_stat) {
            if (max(abs(target_vec - ref_mat[, j] * plan$X_stat_po[, os])) <= tol) {
              po_init_targets <- c(po_init_targets, as.integer(pc_pos))
              po_stat_targets <- c(po_stat_targets, as.integer(sc_pos))
              basis_targets <- c(basis_targets, as.integer(j))
              mult_targets <- c(mult_targets, as.integer(os))
              found_j <- TRUE
              break
            }
          }
          if (found_j) break
        }
        if (!found_j) {
          supported_extra <- FALSE
          break
        }
      }

      if (!supported_extra) {
        shifted <- !fallback & apply(km, 2L, function(k) max(abs(k - orig_knots)) > 1e-12)
        fallback <- fallback | shifted
        next
      }

      storage.mode(km) <- "double"
      stat_updates[[length(stat_updates) + 1L]] <- list(
        basis_type = as.integer(basis_type),
        x = x_vals,
        knots = km,
        po_init_idx = po_init_targets,
        po_stat_idx = po_stat_targets,
        basis_j = basis_targets,
        mult_stat_idx = mult_targets
      )
    }
  }

  list(stat = stat_updates, time = time_updates, fallback = fallback)
}

# Build real-time interpolation & trapezoidal weight spec for C++ time_benefit.
build_tb_rt_spec <- function(
  times,
  y_levels,
  newdata_u_cf,
  settings,
  time_map,
  baseline_time,
  target_times
) {
  if (is.null(time_map)) {
    return(list())
  }
  tm <- standardize_time_map(time_map)
  mapped_visits <- map_sop_time_values(times, tm)
  # The same refusals as `interpolate_sops()` on the reference path; this
  # function runs before that check would.
  validate_interpolation_baseline_time(baseline_time, min(mapped_visits))
  t_grid <- if (is.null(target_times)) {
    sort(unique(c(baseline_time, mapped_visits)))
  } else {
    lower <- min(c(baseline_time, mapped_visits))
    upper <- max(c(baseline_time, mapped_visits))
    validate_sop_xout(target_times, lower, upper)
  }

  if (!is.null(baseline_time)) {
    source_times <- c(as.numeric(baseline_time), mapped_visits)
    src_visit <- c(0L, seq_along(times))
  } else {
    source_times <- mapped_visits
    src_visit <- seq_along(times)
  }
  ord <- order(source_times)
  source_times <- source_times[ord]
  src_visit <- src_visit[ord]
  if (anyDuplicated(source_times)) {
    return(NULL)
  }
  interp_plan <- compile_linear_interpolation_plan(source_times, t_grid)
  if (is.null(interp_plan) || !all(interp_plan$in_support)) {
    return(NULL)
  }

  # Trapezoidal integration weights over sorted t_grid.
  n_tgt <- length(t_grid)
  trap_w <- numeric(n_tgt)
  if (n_tgt >= 2L) {
    widths <- diff(t_grid)
    trap_w[seq_len(n_tgt - 1L)] <- trap_w[seq_len(n_tgt - 1L)] + widths / 2
    trap_w[seq.int(2L, n_tgt)] <- trap_w[seq.int(2L, n_tgt)] + widths / 2
  }

  fitted <- as_state_labels(y_levels)
  p_var <- settings$p_var
  if (!is.null(baseline_time)) {
    starts <- as_state_labels(newdata_u_cf[[p_var]])
    extra <- setdiff(unique(starts[!is.na(starts)]), fitted)
    ordering <- if (is.factor(newdata_u_cf[[p_var]])) levels(newdata_u_cf[[p_var]]) else NULL
    all_states <- if (length(extra) > 0L) {
      insert_states_by_levels(fitted, extra, ordering)
    } else {
      fitted
    }
    start_state <- match(starts, all_states)
    start_state[is.na(start_state)] <- 0L
  } else {
    all_states <- fitted
    start_state <- integer(nrow(newdata_u_cf))
  }
  fitted_pos <- match(fitted, all_states)

  list(
    k_all = length(all_states),
    interp_left = as.integer(interp_plan$left),
    interp_right = as.integer(interp_plan$right),
    interp_weight = as.double(interp_plan$weight),
    trap_weight = as.double(trap_w),
    src_visit = as.integer(src_visit),
    fitted_pos = as.integer(fitted_pos),
    start_state = as.integer(start_state)
  )
}

# Check single-draw (point estimate) error and crossed-threshold diagnostics
# returned by `cpp_run_sop_factorized_batch()`.
check_factorized_point_status <- function(res, plan) {
  if (res$error_code[1L] != 0L) {
    v <- res$error_visit[1L]
    ctx <- if (v == 1L) "the first SOP time point" else paste0("SOP time point ", v)
    mostr_abort("Invalid transition probabilities during ", ctx, ".")
  }
  if (res$cross_visit[1L] > 0L) {
    stop_crossed_thresholds(
      profiles = res$cross_profiles[1L],
      n_profiles = plan$n_profiles_orig,
      time = plan$times[res$cross_visit[1L]],
      minimum = res$cross_min_prob[1L]
    )
  }
  invisible(NULL)
}

# Execute a compiled factorized plan for a single point estimate (D = 1).
run_sop_factorized_point <- function(
  plan,
  Gamma,
  output_mode = 1L,
  n_groups = 1L,
  row_group = integer(),
  row_weights = matrix(numeric(0), nrow = 0L, ncol = 0L),
  n_cf = 0L,
  tb_rt = list(),
  miss_u_idx = plan$miss_u_idx %||% integer(),
  X_init_po_mix = plan$X_init_po_mix %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
  X_init_npo_mix = plan$X_init_npo_mix %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
  p0_weights = matrix(numeric(0), nrow = 0L, ncol = 0L),
  start_state_idx = plan$start_state_idx %||% integer()
) {
  coefs <- gamma_to_factorized_coefs(Gamma, plan)
  storage.mode(X_init_po_mix) <- "double"
  storage.mode(X_init_npo_mix) <- "double"
  storage.mode(p0_weights) <- "double"
  res <- cpp_run_sop_factorized_batch(
    X_init_po = plan$X_init_po,
    X_init_npo = plan$X_init_npo,
    X_pat_po = plan$X_pat_po,
    X_pat_npo = plan$X_pat_npo,
    X_stat_po = plan$X_stat_po,
    X_stat_npo = plan$X_stat_npo,
    X_time = plan$X_time,
    X_prev = plan$X_prev,
    bvis_coef_idx = plan$bvis_coef_idx,
    bvis_stat_idx = plan$bvis_stat_idx,
    bvis_time_idx = plan$bvis_time_idx,
    bprev_coef_idx = plan$bprev_coef_idx,
    bprev_stat_idx = plan$bprev_stat_idx,
    bprev_prev_idx = plan$bprev_prev_idx,
    X_vis_po = plan$X_vis_po,
    X_vis_npo = plan$X_vis_npo,
    X_bp_po = plan$X_bp_po,
    X_bp_npo = plan$X_bp_npo,
    pat_po_coef_idx = plan$pat_po_coef_idx,
    pat_npo_coef_idx = plan$pat_npo_coef_idx,
    stat_po_coef_idx = plan$stat_po_coef_idx,
    stat_npo_coef_idx = plan$stat_npo_coef_idx,
    vis_po_coef_idx = plan$vis_po_coef_idx,
    vis_npo_coef_idx = plan$vis_npo_coef_idx,
    bp_po_coef_idx = plan$bp_po_coef_idx,
    bp_npo_coef_idx = plan$bp_npo_coef_idx,
    cutpoints = coefs$cutpoints,
    po_coefs = coefs$po_coefs,
    npo_coefs = coefs$npo_coefs,
    skip_draws = FALSE,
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
    rcs_stat_updates = list(),
    rcs_time_updates = list(),
    miss_u_idx = as.integer(miss_u_idx),
    X_init_po_mix = X_init_po_mix,
    X_init_npo_mix = X_init_npo_mix,
    p0_weights = p0_weights,
    start_state_idx = as.integer(start_state_idx),
    n_threads = mostr_resolve_threads(use_option = TRUE)
  )
  check_factorized_point_status(res, plan)
  res$values
}

# Build canonical `by`-group indexing for baseline profiles `baseline_u` [U_base rows].
# Matches `aggregate_sops_estimates()` factor ordering so row order is identical.
factorized_by_group_setup <- function(baseline_u, variables, by) {
  U_base <- nrow(baseline_u)
  if (is.null(by)) {
    return(list(
      n_by = 1L,
      u_to_by = rep.int(1L, U_base),
      by_meta = data.frame(row.names = 1L),
      baseline_u = baseline_u
    ))
  }
  baseline_u <- add_observed_by_columns(baseline_u, variables, by)
  validate_sops_by(by, baseline_u, data_arg = "prediction data")
  key <- split_key(baseline_u, by, keep_na = FALSE)
  if (anyNA(key)) {
    mostr_abort("Missing values in grouping variable(s).")
  }
  key_fac <- droplevels(as.factor(key))
  raw_grp <- as.integer(key_fac)
  n_by <- nlevels(key_fac)
  first_u <- match(seq_len(n_by), raw_grp)
  by_meta <- baseline_u[first_u, by, drop = FALSE]
  rownames(by_meta) <- NULL
  ord <- do.call(order, lapply(by_meta[rev(by)], as.factor))
  by_meta <- by_meta[ord, , drop = FALSE]
  rownames(by_meta) <- NULL
  inv_ord <- integer(n_by)
  inv_ord[ord] <- seq_len(n_by)
  u_to_by <- inv_ord[raw_grp]
  list(
    n_by = n_by,
    u_to_by = as.integer(u_to_by),
    by_meta = by_meta,
    baseline_u = baseline_u
  )
}

# Format grouped SOP matrix values [1 x (G * T * K)] (layout g + G*(t + T*k)
# with g = (cf - 1) * n_by + g_by) into the exact data.frame produced by
# `marginalize_sops_array()`.
format_grouped_sops_point_df <- function(
  vals_vec,
  grid,
  by_meta,
  times,
  y_levels,
  variables,
  by
) {
  n_cf <- nrow(grid)
  n_by <- nrow(by_meta)
  G <- n_cf * n_by
  n_times <- length(times)
  n_states <- length(y_levels)
  arr <- array(as.double(vals_vec), dim = c(G, n_times, n_states))

  if (is.null(by)) {
    result_list <- vector("list", n_cf)
    for (cf_i in seq_len(n_cf)) {
      df <- expand.grid(time = times, state = y_levels)
      df$estimate <- as.vector(arr[cf_i, , ])
      for (v in names(grid)) {
        df[[v]] <- grid[cf_i, v]
      }
      result_list[[cf_i]] <- df
    }
    return(bind_rows_fill(result_list))
  }

  # With `by`: layout matches `aggregate_sops_estimates()` on
  # group_cols = unique(c("time", "state", names(variables), by)).
  # Construct [time x state x g_by x cf] with time fastest.
  n_cells <- G * n_times * n_states
  # Reorder arr [G, T, K] -> [T, K, G] so time varies fastest, then state, then group.
  est_vec <- as.vector(aperm(arr, c(2L, 3L, 1L)))
  out <- data.frame(
    time = rep(times, times = n_states * G),
    state = rep(rep(y_levels, each = n_times), times = G),
    stringsAsFactors = FALSE
  )
  g_idx <- rep(seq_len(G), each = n_times * n_states)
  cf_idx <- ((g_idx - 1L) %/% n_by) + 1L
  by_idx <- ((g_idx - 1L) %% n_by) + 1L
  for (v in names(grid)) {
    out[[v]] <- grid[[v]][cf_idx]
  }
  for (bcol in by) {
    out[[bcol]] <- by_meta[[bcol]][by_idx]
  }
  out$estimate <- est_vec

  group_cols <- unique(c("time", "state", names(variables), by))
  out <- out[, c(group_cols, "estimate"), drop = FALSE]
  rows <- do.call(order, lapply(out[rev(group_cols)], as.factor))
  out <- out[rows, , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Fast deduplicated + factorized point estimate for `avg_sops_impl()` and
# per-draw bootstrap/FWB marginalization (with optional per-patient `weights`).
# Returns NULL to fall back cleanly to the general path when not applicable.
avg_sops_point_factorized <- function(
  model,
  baseline_data,
  newdata_expanded,
  grid,
  variables,
  by,
  times,
  settings,
  weights = NULL,
  start_context = NULL
) {
  if (!mostr_use_fast_path()) {
    return(NULL)
  }
  if (!is.null(settings$p2_var)) {
    return(NULL)
  }
  if (!is.null(weights)) {
    if (
      !is.numeric(weights) ||
        length(weights) != nrow(baseline_data) ||
        any(!is.finite(weights)) ||
        any(weights < 0)
    ) {
      return(NULL)
    }
  }
  model_fast <- if (inherits(model, "robcov_vglm")) model$vglm_fit else model
  vglm_fast <- inherits(model_fast, "vglm") &&
    methods::is(model_fast, "vglm") &&
    isTRUE(tryCatch(!is.null(methods::slot(model_fast, "constraints")), error = function(e) FALSE))
  mostr_fast <- inherits(model_fast, "mostr_fit")
  orm_fast <- inherits(model_fast, "orm") && !inherits(model_fast, "blrm")
  if (!mostr_fast && !orm_fast && !vglm_fast) {
    return(NULL)
  }

  # Same validation order as predict_markov_sops().
  stop_absorbing_start(newdata_expanded, settings, source = "rows")
  base_with_obs <- add_observed_by_columns(baseline_data, variables, by)
  # Columns overwritten by `variables` don't affect counterfactual predictions
  # (unless referenced in `by`, which uses separate observed copies).
  dedup_base <- deduplicate_sop_profiles(
    model_fast,
    base_with_obs,
    settings,
    extra_keep_cols = unique(c(by, settings$p_var)),
    exclude_cols = setdiff(names(variables), unique(c(by, settings$p_var))),
    start_context = start_context
  )
  if (is.null(dedup_base)) {
    return(NULL)
  }

  baseline_u <- base_with_obs[dedup_base$first_idx, , drop = FALSE]
  by_setup <- factorized_by_group_setup(baseline_u, variables, by)
  U_base <- nrow(baseline_u)
  n_cf <- nrow(grid)
  n_by <- by_setup$n_by
  G <- n_cf * n_by

  # Stack counterfactual scenarios over unique baseline profiles only.
  newdata_u_cf <- create_counterfactual_data(
    by_setup$baseline_u,
    grid,
    variables,
    by = by
  )
  newdata_u_cf <- prepare_prediction_rows(model_fast, newdata_u_cf, settings)
  validate_fast_previous_state_support(model_fast, settings)

  orig_row_idx <- as.integer(unlist(
    lapply(seq_len(n_cf), function(cf_i) {
      (cf_i - 1L) * nrow(baseline_data) + dedup_base$first_idx
    }),
    use.names = FALSE
  ))
  mix_spec <- markov_prepare_mixed_start_u(
    model = model,
    newdata_u = newdata_u_cf,
    settings = settings,
    start_context = start_context,
    orig_row_idx = orig_row_idx
  )
  p0_weights <- markov_resolve_mixed_p0_weights(
    model = model,
    mix_spec = mix_spec,
    theta_draws = matrix(as.double(mostr_model_internal_coef(model_fast)), ncol = 1L),
    n_threads = 1L
  )

  # Normalized fixed weights per unique (cf, baseline_u) row.
  if (is.null(weights)) {
    by_totals <- as.numeric(tabulate(
      rep(by_setup$u_to_by, times = dedup_base$counts),
      nbins = n_by
    ))
    w_base <- dedup_base$counts / by_totals[by_setup$u_to_by]
  } else {
    w_mat <- cpp_aggregate_group_weights(
      pat_to_u = as.integer(dedup_base$map),
      u_to_group = as.integer(by_setup$u_to_by),
      pat_weights = matrix(
        as.double(weights),
        nrow = nrow(baseline_data),
        ncol = 1L
      ),
      n_u = as.integer(U_base),
      n_groups = as.integer(n_by),
      n_threads = 1L
    )
    w_base <- as.double(w_mat[, 1L])
    # Fall back if any `by` group received zero total weight.
    grp_sums <- as.numeric(rowsum(w_base, by_setup$u_to_by, reorder = FALSE))
    if (any(!is.finite(w_base)) || any(grp_sums <= 0)) {
      return(NULL)
    }
  }
  row_weights <- matrix(rep(w_base, times = n_cf), nrow = n_cf * U_base, ncol = 1L)
  row_group <- as.integer(unlist(lapply(seq_len(n_cf), function(cf_i) {
    (cf_i - 1L) * n_by + by_setup$u_to_by
  }), use.names = FALSE))
  prof_counts <- rep.int(as.integer(dedup_base$counts), times = n_cf)

  if (mostr_is_nonpo_fit(model_fast)) {
    plan_npo <- compile_sop_nonpo_plan(
      model = model_fast,
      newdata_u = newdata_u_cf,
      times = times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE,
      mix_spec = mix_spec
    )
    if (is.null(plan_npo)) {
      return(NULL)
    }
    res <- run_sop_nonpo_batch(
      plan = plan_npo,
      theta_draws = matrix(as.double(mostr_model_internal_coef(model_fast)), ncol = 1L),
      output_mode = 0L,
      n_groups = G,
      row_group = row_group,
      row_weights = row_weights,
      p0_weights = p0_weights,
      n_threads = 1L
    )
    if (any(res$error_code != 0L)) {
      return(NULL)
    }
    return(format_grouped_sops_point_df(
      vals_vec = as.double(res$values),
      grid = grid,
      by_meta = by_setup$by_meta,
      times = plan_npo$times,
      y_levels = settings$y_levels,
      variables = variables,
      by = by
    ))
  }

  plan <- compile_sop_factorized_plan(
    model = model_fast,
    newdata_u = newdata_u_cf,
    times = times,
    settings = settings,
    profile_counts = prof_counts,
    rows_prepared = TRUE,
    mix_spec = mix_spec
  )
  if (is.null(plan)) {
    return(NULL)
  }

  vals <- run_sop_factorized_point(
    plan = plan,
    Gamma = get_effective_coefs(model_fast),
    output_mode = 0L,
    n_groups = G,
    row_group = row_group,
    row_weights = row_weights,
    p0_weights = p0_weights
  )

  format_grouped_sops_point_df(
    vals_vec = vals,
    grid = grid,
    by_meta = by_setup$by_meta,
    times = plan$times,
    y_levels = settings$y_levels,
    variables = variables,
    by = by
  )
}

# Fast deduplicated + factorized point estimate for `avg_comparisons(estimand = "time_benefit")`
# and per-draw bootstrap/FWB time-benefit evaluation (with optional `weights`).
avg_time_benefit_point_factorized <- function(
  model,
  setup,
  comparison,
  time_map,
  baseline_time,
  target_times,
  time_unit,
  weights = NULL,
  start_context = NULL
) {
  if (!mostr_use_fast_path()) {
    return(NULL)
  }
  settings <- setup$settings
  if (!is.null(settings$p2_var)) {
    return(NULL)
  }
  if (!is.null(weights)) {
    if (
      !is.numeric(weights) ||
        length(weights) != nrow(setup$baseline_data) ||
        any(!is.finite(weights)) ||
        any(weights < 0)
    ) {
      return(NULL)
    }
  }
  model_fast <- if (inherits(model, "robcov_vglm")) model$vglm_fit else model
  vglm_fast <- inherits(model_fast, "vglm") &&
    methods::is(model_fast, "vglm") &&
    isTRUE(tryCatch(!is.null(methods::slot(model_fast, "constraints")), error = function(e) FALSE))
  mostr_fast <- inherits(model_fast, "mostr_fit")
  orm_fast <- inherits(model_fast, "orm") && !inherits(model_fast, "blrm")
  if (!mostr_fast && !orm_fast && !vglm_fast) {
    return(NULL)
  }

  time_res <- resolve_sop_times(
    model_fast,
    setup$newdata_pred,
    setup$times,
    settings$time_var,
    default = "unique"
  )
  resolved_times <- time_res$times

  stop_absorbing_start(setup$newdata_pred, settings, source = "rows")
  baseline_data <- setup$baseline_data
  dedup_base <- deduplicate_sop_profiles(
    model_fast,
    baseline_data,
    settings,
    extra_keep_cols = unique(c(setup$by, settings$p_var)),
    exclude_cols = setdiff(names(setup$variables), unique(c(setup$by, settings$p_var))),
    start_context = start_context
  )
  if (is.null(dedup_base)) {
    return(NULL)
  }

  baseline_u <- baseline_data[dedup_base$first_idx, , drop = FALSE]
  by_setup <- factorized_by_group_setup(baseline_u, setup$variables, setup$by)
  U_base <- nrow(baseline_u)
  n_cf <- setup$n_cf
  n_by <- by_setup$n_by

  newdata_u_cf <- create_counterfactual_data(
    by_setup$baseline_u,
    setup$grid,
    setup$variables
  )
  newdata_u_cf <- prepare_prediction_rows(model_fast, newdata_u_cf, settings)
  validate_fast_previous_state_support(model_fast, settings)

  tb_rt <- if (!is.null(time_map)) {
    build_tb_rt_spec(
      times = resolved_times,
      y_levels = settings$y_levels,
      newdata_u_cf = newdata_u_cf,
      settings = settings,
      time_map = time_map,
      baseline_time = baseline_time,
      target_times = target_times
    )
  } else {
    list()
  }
  if (is.null(tb_rt)) {
    return(NULL)
  }

  orig_row_idx <- as.integer(unlist(
    lapply(seq_len(n_cf), function(cf_i) {
      (cf_i - 1L) * nrow(baseline_data) + dedup_base$first_idx
    }),
    use.names = FALSE
  ))
  mix_spec <- markov_prepare_mixed_start_u(
    model = model,
    newdata_u = newdata_u_cf,
    settings = settings,
    start_context = start_context,
    orig_row_idx = orig_row_idx
  )
  p0_weights <- markov_resolve_mixed_p0_weights(
    model = model,
    mix_spec = mix_spec,
    theta_draws = matrix(as.double(mostr_model_internal_coef(model_fast)), ncol = 1L),
    n_threads = 1L
  )

  if (is.null(weights)) {
    by_totals <- as.numeric(tabulate(
      rep(by_setup$u_to_by, times = dedup_base$counts),
      nbins = n_by
    ))
    w_base <- dedup_base$counts / by_totals[by_setup$u_to_by]
  } else {
    w_mat <- cpp_aggregate_group_weights(
      pat_to_u = as.integer(dedup_base$map),
      u_to_group = as.integer(by_setup$u_to_by),
      pat_weights = matrix(
        as.double(weights),
        nrow = nrow(baseline_data),
        ncol = 1L
      ),
      n_u = as.integer(U_base),
      n_groups = as.integer(n_by),
      n_threads = 1L
    )
    w_base <- as.double(w_mat[, 1L])
    grp_sums <- as.numeric(rowsum(w_base, by_setup$u_to_by, reorder = FALSE))
    if (any(!is.finite(w_base)) || any(grp_sums <= 0)) {
      return(NULL)
    }
  }
  row_weights <- matrix(w_base, nrow = U_base, ncol = 1L)
  prof_counts <- rep.int(as.integer(dedup_base$counts), times = n_cf)

  if (mostr_is_nonpo_fit(model_fast)) {
    plan_npo <- compile_sop_nonpo_plan(
      model = model_fast,
      newdata_u = newdata_u_cf,
      times = resolved_times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE,
      mix_spec = mix_spec
    )
    if (is.null(plan_npo)) {
      return(NULL)
    }
    res <- run_sop_nonpo_batch(
      plan = plan_npo,
      theta_draws = matrix(as.double(mostr_model_internal_coef(model_fast)), ncol = 1L),
      output_mode = 2L,
      n_groups = n_by,
      row_group = by_setup$u_to_by,
      row_weights = row_weights,
      n_cf = n_cf,
      tb_rt = tb_rt,
      p0_weights = p0_weights,
      n_threads = 1L
    )
    if (any(res$error_code != 0L)) {
      return(NULL)
    }
    vals <- as.double(res$values)
    plan <- plan_npo
  } else {
    plan <- compile_sop_factorized_plan(
      model = model_fast,
      newdata_u = newdata_u_cf,
      times = resolved_times,
      settings = settings,
      profile_counts = prof_counts,
      rows_prepared = TRUE,
      mix_spec = mix_spec
    )
    if (is.null(plan)) {
      return(NULL)
    }

    vals <- run_sop_factorized_point(
      plan = plan,
      Gamma = get_effective_coefs(model_fast),
      output_mode = 2L,
      n_groups = n_by,
      row_group = by_setup$u_to_by,
      row_weights = row_weights,
      n_cf = n_cf,
      tb_rt = tb_rt,
      p0_weights = p0_weights
    )
  }

  # Format [1 x (n_by * n_comp)] (col = g + n_by * c) to match average_time_benefit().
  values <- setup$variables[[1L]]
  varname <- names(setup$variables)[1L]
  n_comp <- n_cf - 1L
  val_mat <- matrix(as.double(vals), nrow = n_by, ncol = n_comp)

  pieces <- vector("list", n_comp)
  for (c_i in seq_len(n_comp)) {
    level <- values[c_i + 1L]
    df <- if (is.null(setup$by)) {
      data.frame(estimate = val_mat[, c_i])
    } else {
      out_c <- by_setup$by_meta
      out_c$estimate <- val_mat[, c_i]
      out_c
    }
    df$estimand <- "time_benefit"
    df$term <- varname
    df$reference_level <- values[1L]
    df$comparison_level <- level
    df$contrast <- comparison_contrast_label(level, values[1L], comparison)
    df$comparison <- comparison
    pieces[[c_i]] <- df
  }
  labels <- c(
    "estimand",
    "term",
    "reference_level",
    "comparison_level",
    "contrast",
    "comparison"
  )
  point <- reorder_columns(bind_rows_fill(pieces), c(labels, setup$by, "estimate"))
  if (!is.null(time_unit)) {
    point$time_unit <- time_unit
  }
  rownames(point) <- NULL

  setup$times <- plan$times
  setup$call_args <- sops_call_args(plan$times)
  list(result = point, setup = setup)
}
