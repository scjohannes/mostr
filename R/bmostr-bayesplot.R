# `bayesplot` and `posterior` compatibility for `bmostr_fit` models and
# draw-bearing `mostr` summary/comparison outputs.
#
# Both `posterior` and `bayesplot` remain in `Suggests`; their S3 methods are
# registered lazily via R >= 3.6 `@exportS3Method pkg::generic`.

# =============================================================================
# Internal Helpers for `bmostr_fit` Draw Arrays & NUTS Diagnostics
# =============================================================================

bmostr_require_posterior <- function() {
  if (!requireNamespace("posterior", quietly = TRUE)) {
    mostr_abort(
      "Package 'posterior' is required for `as_draws*()` methods. ",
      "Install it with `install.packages(\"posterior\")`."
    )
  }
  invisible(NULL)
}

# Reconstruct baseline cumulative-logit thresholds `Intercept[y>=<label>]`
# deterministically from `alpha_mid` and `exp(delta[1..G])` using `kmid`,
# matching the exact log-spacing parameterization in `mostr_nonpo_eval_eta()`.
bmostr_derived_thresholds <- function(draws_theta, yunique, p_loc, M, G, kmid) {
  n_draws <- nrow(draws_theta)
  ylevels <- as_state_labels(yunique)
  alpha <- matrix(0.0, nrow = n_draws, ncol = M)
  alpha[, kmid] <- as.double(draws_theta[, 1L])
  if (G > 0L) {
    delta <- draws_theta[, 1L + p_loc + seq_len(G), drop = FALSE]
    gaps <- exp(delta)
    if (kmid > 1L) {
      for (m in seq(kmid - 1L, 1L, by = -1L)) {
        alpha[, m] <- alpha[, m + 1L] + gaps[, m]
      }
    }
    if (kmid < M) {
      for (m in seq(kmid + 1L, M, by = 1L)) {
        alpha[, m] <- alpha[, m - 1L] - gaps[, m - 1L]
      }
    }
  }
  colnames(alpha) <- paste0("Intercept[y>=", ylevels[-1L], "]")
  alpha
}

# Transform internal unconstrained `draws_theta` `[alpha_mid, beta, delta, gamma]`
# draw-by-draw into the public `[y>=2..y>=K, beta, gamma]` matrix (or
# `["Intercept", beta]` for K = 2) for `coef()`, `vcov()`, `print()`, `summary()`.
bmostr_public_draws_theta_mat <- function(draws_theta, yunique, p_loc, M, G, kmid) {
  alpha <- bmostr_derived_thresholds(
    draws_theta = draws_theta,
    yunique = yunique,
    p_loc = p_loc,
    M = M,
    G = G,
    kmid = kmid
  )
  colnames(alpha) <- mostr_intercept_names(yunique)
  p_npo <- max(0L, ncol(draws_theta) - 1L - p_loc - G)
  blocks <- list(alpha)
  if (p_loc > 0L) {
    blocks[[length(blocks) + 1L]] <- draws_theta[, 1L + seq_len(p_loc), drop = FALSE]
  }
  if (p_npo > 0L) {
    g_idx <- (1L + p_loc + G + 1L):ncol(draws_theta)
    blocks[[length(blocks) + 1L]] <- draws_theta[, g_idx, drop = FALSE]
  }
  out <- do.call(cbind, blocks)
  storage.mode(out) <- "double"
  out
}

bmostr_public_draws_theta <- function(object) {
  draws_theta <- object$draws_theta
  if (!is.matrix(draws_theta) || nrow(draws_theta) == 0L || ncol(draws_theta) == 0L) {
    mostr_abort("This `bmostr_fit` object does not contain posterior draws.")
  }
  M <- as.integer(object$non.slopes %||% (length(object$yunique) - 1L))
  G <- max(0L, M - 1L)
  kmid <- as.integer(object$kmid %||% object$interceptRef %||% max(1L, ceiling(M / 2)))
  p_loc <- as.integer(
    if (!is.null(object$nonpo_spec$p_loc)) {
      object$nonpo_spec$p_loc
    } else {
      ncol(draws_theta) - 1L - G
    }
  )
  bmostr_public_draws_theta_mat(
    draws_theta = draws_theta,
    yunique = object$yunique,
    p_loc = p_loc,
    M = M,
    G = G,
    kmid = kmid
  )
}

# Format `draws_hyper` column names from internal `"<prefix>:<label>"` form to
# clean bracketed names (`sds[s(time)]`, `sd_non_po[tx]`, `sd[center:(Intercept)]`).
bmostr_format_hyper_names <- function(hyper_names) {
  sub("^([^:]+):(.*)$", "\\1[\\2]", as.character(hyper_names))
}

# Format random-effect level columns as `r_<group>[<level>]` for intercepts
# and `r_<group>:<coef>[<level>]` for random slopes.
bmostr_format_re_names <- function(re_label, levels) {
  if (endsWith(re_label, ":(Intercept)")) {
    grp <- sub(":\\(Intercept\\)$", "", re_label)
    paste0("r_", grp, "[", levels, "]")
  } else {
    paste0("r_", re_label, "[", levels, "]")
  }
}

# Assemble the complete 3D `[iteration, chain, parameter]` draw array for a
# `bmostr_fit`, including derived baseline thresholds, `alpha_mid`, fixed and
# spline slopes, `delta[1..G]`, non-PO coefficients, hyperparameters, and
# random effects, with zero duplicate parameter names.
bmostr_extract_draws_array <- function(x) {
  if (!inherits(x, "bmostr_fit")) {
    mostr_abort("Expected a `bmostr_fit` object.")
  }
  draws_theta <- x$draws_theta
  if (!is.matrix(draws_theta) || nrow(draws_theta) == 0L || ncol(draws_theta) == 0L) {
    mostr_abort("This `bmostr_fit` object does not contain posterior draws.")
  }

  n_draws <- nrow(draws_theta)
  M <- as.integer(x$non.slopes %||% (length(x$yunique) - 1L))
  G <- max(0L, M - 1L)
  kmid <- as.integer(x$kmid %||% x$interceptRef %||% max(1L, ceiling(M / 2)))
  p_loc <- as.integer(
    if (!is.null(x$nonpo_spec$p_loc)) {
      x$nonpo_spec$p_loc
    } else {
      ncol(draws_theta) - 1L - G
    }
  )
  p_npo <- max(0L, ncol(draws_theta) - 1L - p_loc - G)
  theta_cn <- colnames(draws_theta) %||% paste0("theta_", seq_len(ncol(draws_theta)))

  blocks <- list()

  # 1. Derived baseline thresholds `Intercept[y>=<label>]`.
  blocks[[length(blocks) + 1L]] <- bmostr_derived_thresholds(
    draws_theta = draws_theta,
    yunique = x$yunique,
    p_loc = p_loc,
    M = M,
    G = G,
    kmid = kmid
  )

  # 2. Anchor intercept `alpha_mid`.
  blocks[[length(blocks) + 1L]] <- matrix(
    as.double(draws_theta[, 1L]),
    nrow = n_draws,
    ncol = 1L,
    dimnames = list(NULL, "alpha_mid")
  )

  # 3. Fixed and spline location slopes (exact `coef(x)` names).
  if (p_loc > 0L) {
    loc_idx <- 1L + seq_len(p_loc)
    loc_mat <- draws_theta[, loc_idx, drop = FALSE]
    storage.mode(loc_mat) <- "double"
    colnames(loc_mat) <- theta_cn[loc_idx]
    blocks[[length(blocks) + 1L]] <- loc_mat
  }

  # 4. Baseline log-spacings `delta[1..G]`.
  if (G > 0L) {
    d_idx <- 1L + p_loc + seq_len(G)
    d_mat <- draws_theta[, d_idx, drop = FALSE]
    storage.mode(d_mat) <- "double"
    colnames(d_mat) <- paste0("delta[", seq_len(G), "]")
    blocks[[length(blocks) + 1L]] <- d_mat
  }

  # 5. Non-PO coefficients (exact `coef(x)` names).
  if (p_npo > 0L) {
    g_idx <- (1L + p_loc + G + 1L):ncol(draws_theta)
    g_mat <- draws_theta[, g_idx, drop = FALSE]
    storage.mode(g_mat) <- "double"
    colnames(g_mat) <- theta_cn[g_idx]
    blocks[[length(blocks) + 1L]] <- g_mat
  }

  # 6. Hyperparameter SDs (`sds[...]`, `sd_non_po[...]`, `sd[...]`).
  if (is.matrix(x$draws_hyper) && ncol(x$draws_hyper) > 0L) {
    h_mat <- x$draws_hyper
    storage.mode(h_mat) <- "double"
    colnames(h_mat) <- bmostr_format_hyper_names(colnames(h_mat))
    blocks[[length(blocks) + 1L]] <- h_mat
  }

  # 7. Group-level random effects (`r_<group>[<level>]` / `r_<group>:<coef>[<level>]`).
  if (is.list(x$draws_re) && length(x$draws_re) > 0L) {
    for (re_lbl in names(x$draws_re)) {
      r_mat <- x$draws_re[[re_lbl]]
      if (is.matrix(r_mat) && ncol(r_mat) > 0L) {
        storage.mode(r_mat) <- "double"
        levs <- colnames(r_mat) %||% as.character(seq_len(ncol(r_mat)))
        colnames(r_mat) <- bmostr_format_re_names(re_lbl, levs)
        blocks[[length(blocks) + 1L]] <- r_mat
      }
    }
  }

  # 8. Joint starting-state parameters (`pi_start[...]`, `Intercept_start[...]`,
  #    `b_start[...]`; `sds_start[...]` is already included via block 6).
  if (is.list(x$draws_start)) {
    st_mat <- bmostr_assemble_start_summary_mat(x$draws_start)
    if (is.matrix(st_mat) && ncol(st_mat) > 0L) {
      blocks[[length(blocks) + 1L]] <- st_mat
    }
  }

  full_mat <- do.call(cbind, blocks)
  var_names <- colnames(full_mat)
  if (anyDuplicated(var_names)) {
    var_names <- make.unique(var_names, sep = "_")
    colnames(full_mat) <- var_names
  }

  n_chains <- as.integer(x$diagnostics$chains %||% 1L)
  n_iter <- as.integer(x$diagnostics$iter_sampling %||% n_draws)
  if (
    !is.finite(n_chains) ||
      n_chains < 1L ||
      !is.finite(n_iter) ||
      n_iter < 1L ||
      n_chains * n_iter != n_draws
  ) {
    if (is.finite(n_chains) && n_chains >= 1L && (n_draws %% n_chains == 0L)) {
      n_iter <- as.integer(n_draws / n_chains)
    } else {
      n_chains <- 1L
      n_iter <- n_draws
    }
  }

  # `draws_theta` stacks chain 1 iterations 1..n_iter, chain 2 iterations
  # 1..n_iter, etc. (matching R's column-major flattening of `[iter, chain, var]`).
  array(
    as.double(full_mat),
    dim = c(n_iter, n_chains, ncol(full_mat)),
    dimnames = list(
      iterations = NULL,
      chains = paste0("chain:", seq_len(n_chains)),
      parameters = var_names
    )
  )
}

# Convert per-chain NUTS sampler parameter matrices into the exact 4-column
# data frame expected by `bayesplot` (`Chain` integer, `Iteration` integer,
# `Parameter` factor, `Value` numeric).
bmostr_sampler_params_to_df <- function(sp, pars = NULL) {
  if (!is.list(sp) || length(sp) == 0L || !all(vapply(sp, is.matrix, logical(1)))) {
    mostr_abort("Stored NUTS sampler parameters must be a non-empty list of matrices.")
  }
  dims <- lapply(sp, dim)
  if (length(unique(dims)) != 1L || dims[[1L]][1L] == 0L || dims[[1L]][2L] == 0L) {
    mostr_abort("Stored NUTS sampler parameter matrices have inconsistent or empty dimensions.")
  }
  col_list <- lapply(sp, colnames)
  if (is.null(col_list[[1L]]) || length(unique(col_list)) != 1L) {
    mostr_abort("Stored NUTS sampler parameter matrices must share identical column names.")
  }

  p_names <- col_list[[1L]]
  if (!is.null(pars)) {
    pars <- as.character(pars)
    missing_pars <- setdiff(pars, p_names)
    if (length(missing_pars) > 0L) {
      mostr_abort(
        "Unknown NUTS sampler parameter(s): ",
        paste0("`", missing_pars, "`", collapse = ", "),
        ". Available parameters: ",
        paste0("`", p_names, "`", collapse = ", "),
        "."
      )
    }
    sp <- lapply(sp, function(m) m[, pars, drop = FALSE])
    p_names <- pars
  }

  n_ch <- length(sp)
  n_it <- nrow(sp[[1L]])
  n_p <- length(p_names)
  vals <- unlist(lapply(sp, as.double), use.names = FALSE)

  # `bayesplot::mcmc_nuts_acceptance()` and `mcmc_nuts_stepsize()` require
  # `Chain` to be integer (matching `bayesplot:::nuts_params.list()`).
  data.frame(
    Chain = rep(seq_len(n_ch), each = n_it * n_p),
    Iteration = rep(rep(seq_len(n_it), times = n_p), times = n_ch),
    Parameter = factor(
      rep(rep(p_names, each = n_it), times = n_ch),
      levels = p_names
    ),
    Value = vals,
    stringsAsFactors = FALSE
  )
}

# =============================================================================
# S3 Methods for `bmostr_fit`
# =============================================================================

#' @rdname bmostr_fit-methods
#' @export
as.array.bmostr_fit <- function(x, ...) {
  bmostr_extract_draws_array(x)
}

#' @rdname bmostr_fit-methods
#' @export
as.matrix.bmostr_fit <- function(x, ...) {
  arr <- bmostr_extract_draws_array(x)
  dims <- dim(arr)
  matrix(
    as.double(arr),
    nrow = dims[1L] * dims[2L],
    ncol = dims[3L],
    dimnames = list(NULL, dimnames(arr)[[3L]])
  )
}

#' @rdname bmostr_fit-methods
#' @exportS3Method posterior::as_draws_array
as_draws_array.bmostr_fit <- function(x, ...) {
  bmostr_require_posterior()
  posterior::as_draws_array(bmostr_extract_draws_array(x), ...)
}

#' @rdname bmostr_fit-methods
#' @exportS3Method posterior::as_draws_matrix
as_draws_matrix.bmostr_fit <- function(x, ...) {
  bmostr_require_posterior()
  posterior::as_draws_matrix(as.matrix.bmostr_fit(x), ...)
}

#' @rdname bmostr_fit-methods
#' @exportS3Method posterior::as_draws_df
as_draws_df.bmostr_fit <- function(x, ...) {
  bmostr_require_posterior()
  posterior::as_draws_df(as_draws_array.bmostr_fit(x), ...)
}

#' @rdname bmostr_fit-methods
#' @exportS3Method posterior::as_draws
as_draws.bmostr_fit <- function(x, ...) {
  as_draws_array.bmostr_fit(x, ...)
}

#' @rdname bmostr_fit-methods
#' @exportS3Method bayesplot::nuts_params
nuts_params.bmostr_fit <- function(object, pars = NULL, ...) {
  sp <- object$diagnostics$sampler_params
  if (is.null(sp) || !is.list(sp) || length(sp) == 0L) {
    mostr_abort(
      "No NUTS sampler diagnostics are stored on this `bmostr_fit` object. ",
      "Refit the model with `mostm(..., engine = \"bmostr\")` to retain per-iteration sampler parameters."
    )
  }
  bmostr_sampler_params_to_df(sp, pars = pars)
}

#' @rdname bmostr_fit-methods
#' @exportS3Method bayesplot::log_posterior
log_posterior.bmostr_fit <- function(object, ...) {
  lp <- object$diagnostics$lp
  if (is.null(lp) || !is.matrix(lp) || nrow(lp) == 0L || ncol(lp) == 0L) {
    mostr_abort(
      "No log-posterior (`lp__`) draws are stored on this `bmostr_fit` object. ",
      "Refit the model with `mostm(..., engine = \"bmostr\")` to retain log-posterior values."
    )
  }
  n_it <- nrow(lp)
  n_ch <- ncol(lp)
  data.frame(
    Chain = rep(seq_len(n_ch), each = n_it),
    Iteration = rep(seq_len(n_it), times = n_ch),
    Value = as.double(lp),
    stringsAsFactors = FALSE
  )
}

# =============================================================================
# Internal Helpers for Downstream `mostr` Output Draws
# =============================================================================

# Deterministic composite row key across `cols` that handles NA and factor/char
# differences safely without relying on matching factor level tables.
mostr_row_key <- function(df, cols) {
  if (length(cols) == 0L) {
    return(rep("all", nrow(df)))
  }
  parts <- lapply(cols, function(col) {
    v <- df[[col]]
    ch <- as.character(v)
    ch[is.na(v)] <- "\037NA\037"
    ch
  })
  do.call(paste, c(parts, list(sep = "\r")))
}

# Format one row's context qualifier list `c("diagnosis=A", "t=28")` onto `base`.
mostr_attach_label_quals <- function(base, qual_list) {
  n <- length(base)
  if (length(qual_list) == 0L) {
    return(base)
  }
  qual_str <- do.call(paste, c(qual_list, list(sep = ", ")))
  paste0(base, " [", qual_str, "]")
}

# Construct readable, concise, guaranteed-unique parameter names for any
# `mostr` summary or comparison output table.
mostr_output_var_names <- function(x) {
  meta <- as.data.frame(x)
  n <- nrow(meta)
  if (n == 0L) {
    return(character(0))
  }
  drop_cols <- c(
    inference_columns(),
    "draw",
    "draw_id",
    ".chain",
    ".iteration",
    "fwb_weight",
    "time_unit"
  )
  cls <- class(x)[1L]
  is_individual <- cls %in% c("markov_sops", "markov_state_time", "markov_comparisons")

  if (cls %in% c("markov_avg_comparisons", "markov_comparisons")) {
    base <- if (all(c("term", "contrast") %in% names(meta))) {
      paste0(as.character(meta$term), "=", as.character(meta$contrast))
    } else {
      paste0("row", seq_len(n))
    }
    quals <- list()
    if (is_individual && "rowid" %in% names(meta)) {
      quals[[length(quals) + 1L]] <- paste0("rowid=", as.character(meta$rowid))
    }
    if ("state_set" %in% names(meta)) {
      quals[[length(quals) + 1L]] <- paste0("state=", as.character(meta$state_set))
    }
    if (!is_individual) {
      skip_cmp <- c(
        drop_cols,
        "estimand",
        "term",
        "reference_level",
        "comparison_level",
        "contrast",
        "comparison",
        "state_set",
        "time",
        "rowid",
        "rowidcf"
      )
      extra_cols <- setdiff(names(meta), skip_cmp)
      for (col in extra_cols) {
        quals[[length(quals) + 1L]] <- paste0(col, "=", as.character(meta[[col]]))
      }
    }
    if ("time" %in% names(meta)) {
      quals[[length(quals) + 1L]] <- paste0("t=", as.character(meta$time))
    }
    labels <- mostr_attach_label_quals(base, quals)
  } else if (cls %in% c("markov_avg_state_time", "markov_state_time")) {
    base <- if ("state_set" %in% names(meta)) {
      paste0("state=", as.character(meta$state_set))
    } else {
      paste0("row", seq_len(n))
    }
    quals <- list()
    if (is_individual) {
      if ("rowid" %in% names(meta)) {
        quals[[length(quals) + 1L]] <- paste0("rowid=", as.character(meta$rowid))
      }
      var_cols <- intersect(names(attr(x, "avg_args")$variables %||% list()), names(meta))
      for (col in var_cols) {
        quals[[length(quals) + 1L]] <- paste0(col, "=", as.character(meta[[col]]))
      }
    } else {
      extra_cols <- setdiff(names(meta), c(drop_cols, "state_set"))
      for (col in extra_cols) {
        quals[[length(quals) + 1L]] <- paste0(col, "=", as.character(meta[[col]]))
      }
    }
    labels <- mostr_attach_label_quals(base, quals)
  } else if (cls %in% c("markov_avg_sops", "markov_sops")) {
    base <- if ("state" %in% names(meta)) {
      paste0("state=", as.character(meta$state))
    } else {
      paste0("row", seq_len(n))
    }
    quals <- list()
    if (is_individual) {
      if ("rowid" %in% names(meta)) {
        quals[[length(quals) + 1L]] <- paste0("rowid=", as.character(meta$rowid))
      }
      var_cols <- intersect(names(attr(x, "avg_args")$variables %||% list()), names(meta))
      for (col in var_cols) {
        quals[[length(quals) + 1L]] <- paste0(col, "=", as.character(meta[[col]]))
      }
    } else {
      extra_cols <- setdiff(names(meta), c(drop_cols, "state", "time"))
      for (col in extra_cols) {
        quals[[length(quals) + 1L]] <- paste0(col, "=", as.character(meta[[col]]))
      }
    }
    if ("time" %in% names(meta)) {
      quals[[length(quals) + 1L]] <- paste0("t=", as.character(meta$time))
    }
    labels <- mostr_attach_label_quals(base, quals)
  } else {
    labels <- paste0("row", seq_len(n))
  }

  if (anyDuplicated(labels)) {
    labels <- make.unique(labels, sep = "_")
  }
  labels
}

# Convert any draw-bearing `mostr` summary or comparison object to a 3D
# `[iteration, chain, parameter]` numeric array. Preserves balanced multi-chain
# structure when `.chain` and `.iteration` are present (e.g., `bmostr_fit`
# results), and emits a 1-chain `[n_draws, 1, parameter]` array otherwise
# (`blrm`, MVN, bootstrap, FWB).
mostr_output_draws_array <- function(x) {
  draws <- attr(x, "draws", exact = TRUE)
  if (is.null(draws) || !is.data.frame(draws) || nrow(draws) == 0L) {
    mostr_abort(
      "No stored draws found on this `",
      class(x)[1L],
      "` object. Re-run with `return_draws = TRUE` ",
      "(or `inferences(..., return_draws = TRUE)` for frequentist models)."
    )
  }
  value_col <- sop_draw_value_col(draws)
  if (is.null(value_col) || !"draw_id" %in% names(draws)) {
    mostr_abort(
      "Stored draws on this `",
      class(x)[1L],
      "` object are missing required `draw_id` or value columns."
    )
  }

  meta <- as.data.frame(x)
  n_vars <- nrow(meta)
  var_names <- mostr_output_var_names(x)

  common_cols <- intersect(names(draws), names(meta))
  keys <- setdiff(
    common_cols,
    c(inference_columns(), "draw", "draw_id", ".chain", ".iteration", "fwb_weight")
  )
  if (length(keys) == 0L && n_vars == 1L) {
    var_idx <- rep.int(1L, nrow(draws))
  } else {
    meta_key <- mostr_row_key(meta, keys)
    draw_key <- mostr_row_key(draws, keys)
    var_idx <- match(draw_key, meta_key)
    if (anyNA(var_idx)) {
      mostr_abort(
        "Could not align stored draws to result rows for this `",
        class(x)[1L],
        "` object."
      )
    }
  }

  vals <- as.double(draws[[value_col]])

  # Use balanced multi-chain `[iteration, chain, parameter]` layout whenever
  # `.chain` and `.iteration` are present and balanced across all chains.
  use_multichain <- FALSE
  if (all(c(".chain", ".iteration") %in% names(draws))) {
    ch_all <- suppressWarnings(as.integer(draws$.chain))
    it_all <- suppressWarnings(as.integer(draws$.iteration))
    if (!anyNA(ch_all) && !anyNA(it_all) && all(ch_all >= 1L) && all(it_all >= 1L)) {
      u_chains <- sort(unique(ch_all))
      n_ch <- length(u_chains)
      it_per_ch <- lapply(u_chains, function(ch) sort(unique(it_all[ch_all == ch])))
      it_lens <- lengths(it_per_ch)
      if (n_ch >= 1L && length(unique(it_lens)) == 1L && it_lens[1L] >= 1L) {
        n_it <- it_lens[1L]
        # Verify each (chain, iteration, var) occurs at most once.
        ch_rank <- match(ch_all, u_chains)
        it_rank <- integer(length(it_all))
        for (ci in seq_len(n_ch)) {
          hit <- which(ch_rank == ci)
          it_rank[hit] <- match(it_all[hit], it_per_ch[[ci]])
        }
        flat_slot <- it_rank + n_it * (ch_rank - 1L) + (n_it * n_ch) * (var_idx - 1L)
        if (!anyDuplicated(flat_slot)) {
          arr <- array(
            NA_real_,
            dim = c(n_it, n_ch, n_vars),
            dimnames = list(
              iterations = NULL,
              chains = paste0("chain:", seq_len(n_ch)),
              parameters = var_names
            )
          )
          arr[flat_slot] <- vals
          use_multichain <- TRUE
        }
      }
    }
  }

  if (!use_multichain) {
    u_draws <- unique(draws$draw_id)
    if (is.numeric(u_draws) || is.integer(u_draws)) {
      u_draws <- sort(u_draws)
    }
    n_d <- length(u_draws)
    d_rank <- match(draws$draw_id, u_draws)
    arr <- array(
      NA_real_,
      dim = c(n_d, 1L, n_vars),
      dimnames = list(
        iterations = NULL,
        chains = "chain:1",
        parameters = var_names
      )
    )
    flat_slot <- d_rank + n_d * (var_idx - 1L)
    arr[flat_slot] <- vals
  }

  arr
}

mostr_output_draws_matrix <- function(x) {
  arr <- mostr_output_draws_array(x)
  dims <- dim(arr)
  matrix(
    as.double(arr),
    nrow = dims[1L] * dims[2L],
    ncol = dims[3L],
    dimnames = list(NULL, dimnames(arr)[[3L]])
  )
}

mostr_output_as_draws_array <- function(x, ...) {
  bmostr_require_posterior()
  posterior::as_draws_array(mostr_output_draws_array(x), ...)
}

mostr_output_as_draws_matrix <- function(x, ...) {
  bmostr_require_posterior()
  posterior::as_draws_matrix(mostr_output_draws_matrix(x), ...)
}

mostr_output_as_draws_df <- function(x, ...) {
  bmostr_require_posterior()
  posterior::as_draws_df(mostr_output_as_draws_array(x), ...)
}

# =============================================================================
# S3 Methods for Downstream `mostr` Output Classes
# =============================================================================

# --- markov_avg_sops ---

#' @rdname get_draws
#' @export
as.array.markov_avg_sops <- function(x, ...) mostr_output_draws_array(x)

#' @rdname get_draws
#' @export
as.matrix.markov_avg_sops <- function(x, ...) mostr_output_draws_matrix(x)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_array
as_draws_array.markov_avg_sops <- function(x, ...) mostr_output_as_draws_array(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_matrix
as_draws_matrix.markov_avg_sops <- function(x, ...) mostr_output_as_draws_matrix(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_df
as_draws_df.markov_avg_sops <- function(x, ...) mostr_output_as_draws_df(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws
as_draws.markov_avg_sops <- function(x, ...) mostr_output_as_draws_array(x, ...)

# --- markov_avg_state_time ---

#' @rdname get_draws
#' @export
as.array.markov_avg_state_time <- function(x, ...) mostr_output_draws_array(x)

#' @rdname get_draws
#' @export
as.matrix.markov_avg_state_time <- function(x, ...) mostr_output_draws_matrix(x)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_array
as_draws_array.markov_avg_state_time <- function(x, ...) mostr_output_as_draws_array(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_matrix
as_draws_matrix.markov_avg_state_time <- function(x, ...) mostr_output_as_draws_matrix(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_df
as_draws_df.markov_avg_state_time <- function(x, ...) mostr_output_as_draws_df(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws
as_draws.markov_avg_state_time <- function(x, ...) mostr_output_as_draws_array(x, ...)

# --- markov_avg_comparisons ---

#' @rdname get_draws
#' @export
as.array.markov_avg_comparisons <- function(x, ...) mostr_output_draws_array(x)

#' @rdname get_draws
#' @export
as.matrix.markov_avg_comparisons <- function(x, ...) mostr_output_draws_matrix(x)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_array
as_draws_array.markov_avg_comparisons <- function(x, ...) mostr_output_as_draws_array(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_matrix
as_draws_matrix.markov_avg_comparisons <- function(x, ...) mostr_output_as_draws_matrix(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_df
as_draws_df.markov_avg_comparisons <- function(x, ...) mostr_output_as_draws_df(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws
as_draws.markov_avg_comparisons <- function(x, ...) mostr_output_as_draws_array(x, ...)

# --- markov_sops ---

#' @rdname get_draws
#' @export
as.array.markov_sops <- function(x, ...) mostr_output_draws_array(x)

#' @rdname get_draws
#' @export
as.matrix.markov_sops <- function(x, ...) mostr_output_draws_matrix(x)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_array
as_draws_array.markov_sops <- function(x, ...) mostr_output_as_draws_array(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_matrix
as_draws_matrix.markov_sops <- function(x, ...) mostr_output_as_draws_matrix(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_df
as_draws_df.markov_sops <- function(x, ...) mostr_output_as_draws_df(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws
as_draws.markov_sops <- function(x, ...) mostr_output_as_draws_array(x, ...)

# --- markov_state_time ---

#' @rdname get_draws
#' @export
as.array.markov_state_time <- function(x, ...) mostr_output_draws_array(x)

#' @rdname get_draws
#' @export
as.matrix.markov_state_time <- function(x, ...) mostr_output_draws_matrix(x)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_array
as_draws_array.markov_state_time <- function(x, ...) mostr_output_as_draws_array(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_matrix
as_draws_matrix.markov_state_time <- function(x, ...) mostr_output_as_draws_matrix(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_df
as_draws_df.markov_state_time <- function(x, ...) mostr_output_as_draws_df(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws
as_draws.markov_state_time <- function(x, ...) mostr_output_as_draws_array(x, ...)

# --- markov_comparisons ---

#' @rdname get_draws
#' @export
as.array.markov_comparisons <- function(x, ...) mostr_output_draws_array(x)

#' @rdname get_draws
#' @export
as.matrix.markov_comparisons <- function(x, ...) mostr_output_draws_matrix(x)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_array
as_draws_array.markov_comparisons <- function(x, ...) mostr_output_as_draws_array(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_matrix
as_draws_matrix.markov_comparisons <- function(x, ...) mostr_output_as_draws_matrix(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws_df
as_draws_df.markov_comparisons <- function(x, ...) mostr_output_as_draws_df(x, ...)

#' @rdname get_draws
#' @exportS3Method posterior::as_draws
as_draws.markov_comparisons <- function(x, ...) mostr_output_as_draws_array(x, ...)
