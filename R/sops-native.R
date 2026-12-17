# The update kernels mark their output when the cut-points cross for a
# profile; `time` labels the visit in the resulting error.
markov_update_logits_native <- function(
  previous,
  logits,
  non_absorb,
  absorb,
  time = NULL
) {
  out <- cpp_markov_update_logits(previous, logits, non_absorb, absorb)
  check_native_crossed_thresholds(out, nrow(previous), time)
}

markov_update_po_native <- function(
  previous,
  scalar_predictor,
  cutpoints,
  non_absorb,
  absorb,
  time = NULL
) {
  out <- cpp_markov_update_po(
    previous,
    scalar_predictor,
    cutpoints,
    non_absorb,
    absorb
  )
  check_native_crossed_thresholds(out, nrow(previous), time)
}

reduce_sops_draw_array <- function(
  probs,
  groups,
  group_count,
  n_threads = mostr_resolve_threads(use_option = TRUE)
) {
  dims <- dim(probs)
  if (length(dims) != 4L || length(groups) != dims[2]) {
    mostr_abort("Posterior SOP array and grouping index are not aligned.")
  }
  if (isTRUE(mostr_option("use_r_engine"))) {
    return(reduce_sops_draw_array_pure_r(
      probs,
      as.integer(groups),
      as.integer(group_count)
    ))
  }
  values <- if (is.double(probs)) probs else as.numeric(probs)
  cpp_reduce_sops_draws(
    values,
    dims[1],
    dims[2],
    dims[3],
    dims[4],
    as.integer(groups),
    as.integer(group_count),
    as.integer(n_threads)
  )
}

reduce_sops_draw_array_pure_r <- function(probs, groups, group_count) {
  dims <- dim(probs)
  nd <- dims[1L]
  n_times <- dims[3L]
  n_states <- dims[4L]
  out <- array(0, dim = c(nd, group_count, n_times, n_states))
  for (g in seq_len(group_count)) {
    idx <- which(groups == g)
    if (length(idx) == 0L) {
      next
    }
    acc <- array(0, dim = c(nd, n_times, n_states))
    for (i in idx) {
      acc <- acc + array(probs[, i, , , drop = FALSE], dim = c(nd, n_times, n_states))
    }
    out[, g, , ] <- acc / length(idx)
  }
  out
}

markov_update_draws_native <- function(
  previous,
  transition,
  non_absorb,
  absorb,
  n_threads = mostr_resolve_threads(use_option = TRUE)
) {
  dims <- dim(previous)
  previous_values <- if (is.double(previous)) previous else as.numeric(previous)
  transition_values <- if (is.double(transition)) {
    transition
  } else {
    as.numeric(transition)
  }
  cpp_markov_update_draws(
    previous_values,
    transition_values,
    dims[1],
    dims[2],
    dims[3],
    as.integer(non_absorb),
    as.integer(absorb),
    as.integer(n_threads)
  )
}

markov_update_second_order_native <- function(
  previous,
  transition,
  older,
  current,
  absorb
) {
  dims <- dim(previous)
  cpp_markov_update_second_order(
    previous,
    transition,
    dims[1L],
    dims[2L],
    as.integer(older),
    as.integer(current),
    as.integer(absorb)
  )
}

# Rows whose cut-points cross keep their raw probabilities, negative values
# included, for check_crossed_thresholds() to report.
borm_probabilities_native <- function(
  base_eta,
  intercepts,
  threshold_eta = numeric(),
  threshold_scale = numeric(),
  n_threads = mostr_resolve_threads(use_option = TRUE)
) {
  cpp_blrm_probabilities(
    base_eta,
    intercepts,
    threshold_eta,
    threshold_scale,
    nrow(base_eta),
    ncol(base_eta),
    ncol(intercepts),
    as.integer(n_threads)
  )
}

markov_update_second_order_po_native <- function(
  previous,
  scalar_predictor,
  cutpoints,
  older,
  current,
  absorb,
  time = NULL
) {
  dims <- dim(previous)
  out <- cpp_markov_update_second_order_po(
    previous,
    scalar_predictor,
    cutpoints,
    dims[1L],
    dims[2L],
    as.integer(older),
    as.integer(current),
    as.integer(absorb)
  )
  check_native_crossed_thresholds(out, dims[1L], time)
}

# Rows whose cut-points cross keep their raw probabilities, negative values
# included, for check_crossed_thresholds() to report.
logits_to_probs_draws_native <- function(
  logits,
  draws = NULL,
  observations = NULL,
  thresholds = NULL,
  n_threads = mostr_resolve_threads(use_option = TRUE)
) {
  dims <- dim(logits)
  if (is.null(draws) || is.null(observations) || is.null(thresholds)) {
    if (length(dims) != 3L) {
      mostr_abort(
        "Draw logit array must have dimensions [draws, observations, thresholds]."
      )
    }
    draws <- draws %||% dims[1L]
    observations <- observations %||% dims[2L]
    thresholds <- thresholds %||% dims[3L]
  }
  values <- if (is.double(logits)) logits else as.numeric(logits)
  n_threads <- as.integer(n_threads)
  if (n_threads <= 1L) {
    return(cpp_logits_to_probs_draws(
      values,
      as.integer(draws),
      as.integer(observations),
      as.integer(thresholds)
    ))
  }
  cpp_logits_to_probs_draws_mt(
    values,
    as.integer(draws),
    as.integer(observations),
    as.integer(thresholds),
    n_threads
  )
}

markov_update_second_order_draws_native <- function(
  previous,
  transition,
  older,
  current,
  absorb,
  n_threads = mostr_resolve_threads(use_option = TRUE)
) {
  dims <- dim(previous)
  if (length(dims) != 4L || dims[3L] != dims[4L]) {
    mostr_abort(
      "Second-order draw state array must have dimensions [draws, observations, states, states]."
    )
  }
  previous_values <- if (is.double(previous)) previous else as.numeric(previous)
  transition_values <- if (is.double(transition)) {
    transition
  } else {
    as.numeric(transition)
  }
  cpp_markov_update_second_order_draws(
    previous_values,
    transition_values,
    as.integer(dims[1L]),
    as.integer(dims[2L]),
    as.integer(dims[3L]),
    as.integer(older),
    as.integer(current),
    as.integer(absorb),
    as.integer(n_threads)
  )
}

# Exact IEEE-754 profile deduplication. Bypasses C++ when
# `options(mostr.use_r_engine = TRUE)` is active.
dedup_profiles_native <- function(cols) {
  if (!is.list(cols) || length(cols) == 0L) {
    mostr_abort("Profile deduplication requires a non-empty list of columns.")
  }
  if (isTRUE(mostr_option("use_r_engine"))) {
    return(dedup_profiles_pure_r(cols))
  }
  cpp_dedup_profiles(cols)
}

dedup_profiles_pure_r <- function(cols) {
  n_rows <- length(cols[[1L]])
  for (col in cols) {
    if (length(col) != n_rows) {
      mostr_abort("Profile deduplication columns must have identical lengths.")
    }
  }
  if (n_rows == 0L) {
    return(list(
      first_idx = integer(),
      map = integer(),
      counts = integer()
    ))
  }
  encoded <- lapply(cols, function(col) {
    if (is.factor(col) || is.integer(col) || is.logical(col)) {
      iv <- as.integer(col)
      ifelse(is.na(iv), "NA", as.character(iv))
    } else if (is.double(col)) {
      out <- character(n_rows)
      is_nan <- is.nan(col)
      is_na <- is.na(col) & !is_nan
      valid <- !is_na & !is_nan
      if (any(valid)) {
        v <- col[valid]
        v[v == 0] <- 0
        out[valid] <- sprintf("%a", v)
      }
      out[is_na] <- "NA"
      out[is_nan] <- "NaN"
      out
    } else if (is.character(col)) {
      ifelse(is.na(col), "\001NA", paste0("S:", col))
    } else {
      mostr_abort("Unsupported column type in profile deduplication.")
    }
  })
  key <- if (length(encoded) == 1L) {
    encoded[[1L]]
  } else {
    do.call(paste, c(encoded, list(sep = "\002")))
  }
  first_idx <- which(!duplicated(key))
  map <- match(key, key[first_idx])
  counts <- tabulate(map, nbins = length(first_idx))
  list(
    first_idx = as.integer(first_idx),
    map = as.integer(map),
    counts = as.integer(counts)
  )
}

# Column-major [D x n_cols] draw matrix summarizer. Bypasses C++ when
# `options(mostr.use_r_engine = TRUE)` is active.
summarize_draw_matrix_native <- function(
  draw_values,
  alpha,
  is_perc = TRUE,
  critical = stats::qnorm(1 - alpha / 2),
  point_estimates = numeric(),
  n_threads = mostr_resolve_threads(use_option = TRUE),
  summary_mode = 0L
) {
  if (!is.matrix(draw_values)) {
    mostr_abort("`draw_values` must be a numeric matrix [draws, cells].")
  }
  summary_mode <- as.integer(summary_mode)
  if (length(summary_mode) != 1L || is.na(summary_mode) || !(summary_mode %in% 0:2)) {
    mostr_abort("`summary_mode` must be 0, 1, or 2.")
  }
  if (isTRUE(mostr_option("use_r_engine"))) {
    return(summarize_draw_matrix_pure_r(
      draw_values = draw_values,
      alpha = as.double(alpha),
      is_perc = isTRUE(is_perc),
      critical = as.double(critical),
      point_estimates = as.double(point_estimates),
      summary_mode = summary_mode
    ))
  }
  if (!is.double(draw_values)) {
    storage.mode(draw_values) <- "double"
  }
  cpp_summarize_draw_matrix(
    draw_values,
    as.double(alpha),
    isTRUE(is_perc),
    as.double(critical),
    as.double(point_estimates),
    as.integer(n_threads),
    summary_mode
  )
}

summarize_draw_matrix_pure_r <- function(
  draw_values,
  alpha,
  is_perc,
  critical,
  point_estimates,
  summary_mode
) {
  n_cols <- ncol(draw_values)
  if (!is_perc && length(point_estimates) != n_cols) {
    mostr_abort("Point estimates length does not match draw matrix columns.")
  }
  estimate <- if (summary_mode == 0L) numeric() else numeric(n_cols)
  conf_low <- numeric(n_cols)
  conf_high <- numeric(n_cols)
  std_error <- numeric(n_cols)
  n_nan <- integer(n_cols)
  p_lo <- alpha / 2
  p_hi <- 1 - p_lo

  for (j in seq_len(n_cols)) {
    x <- draw_values[, j]
    n_nan[j] <- sum(is.nan(x))
    kept <- x[!is.na(x)]
    has_inf <- any(is.infinite(kept))
    se <- if (has_inf || length(kept) < 2L) NA_real_ else stats::sd(kept)
    std_error[j] <- se

    if (summary_mode == 1L) {
      estimate[j] <- if (length(kept) == 0L) NaN else mean(kept)
    } else if (summary_mode == 2L) {
      estimate[j] <- if (length(kept) == 0L) {
        NA_real_
      } else {
        unname(stats::quantile(kept, 0.5, type = 7, names = FALSE))
      }
    }

    if (is_perc) {
      if (length(kept) == 0L) {
        conf_low[j] <- NA_real_
        conf_high[j] <- NA_real_
      } else {
        qs <- unname(stats::quantile(kept, c(p_lo, p_hi), type = 7, names = FALSE))
        conf_low[j] <- qs[1L]
        conf_high[j] <- qs[2L]
      }
    } else {
      center <- point_estimates[j]
      if ((is.na(se) && !is.nan(se)) || (is.na(center) && !is.nan(center))) {
        conf_low[j] <- NA_real_
        conf_high[j] <- NA_real_
      } else if (is.nan(se) || is.nan(center)) {
        conf_low[j] <- NaN
        conf_high[j] <- NaN
      } else {
        conf_low[j] <- center - critical * se
        conf_high[j] <- center + critical * se
      }
    }
  }

  list(
    estimate = estimate,
    conf.low = conf_low,
    conf.high = conf_high,
    std.error = std_error,
    n_nan = n_nan
  )
}

# Unified first-order split-design SOP kernel wrapper. Callers must route to
# the pure-R engine when `options(mostr.use_r_engine = TRUE)` is set; this
# wrapper asserts that invariant so no C++ kernel is called under pure-R mode.
#
# Matrix row layouts:
# - `X_pat_po` / `X_pat_npo`: origin `o` fastest within transition `tv`
#   (row `o + O * (tv - 1)`, 1-based, for `o = 1..O`, `tv = 1..(n_times - 1)`).
# - `X_vis_po` / `X_vis_npo`: transition `tv` fastest within chain `c`
#   (row `tv + (n_times - 1) * (c - 1)`, 1-based, for `tv = 1..(n_times - 1)`,
#   `c = 1..U_chain`).
# - `npo_coefs`: `[(M * p_npo) x D]` with threshold `m` fastest (`m + M * (j - 1)`).
run_sop_split_draws_native <- function(
  X_init_po,
  X_init_npo,
  X_pat_po,
  X_pat_npo,
  X_stat_po,
  X_stat_npo,
  X_vis_po,
  X_vis_npo,
  pat_po_idx,
  pat_npo_idx,
  stat_po_idx,
  stat_npo_idx,
  vis_po_idx,
  vis_npo_idx,
  cutpoints,
  po_coefs,
  npo_coefs,
  re_offset_init = matrix(numeric(), nrow = 0L, ncol = 0L),
  re_offset_chain = matrix(numeric(), nrow = 0L, ncol = 0L),
  non_absorb,
  absorb,
  n_times,
  init_to_chain = integer(),
  init_weights = numeric(),
  n_groups = 0L,
  chain_group = integer(),
  chain_weights = numeric(),
  n_threads = mostr_resolve_threads(use_option = TRUE)
) {
  if (isTRUE(mostr_option("use_r_engine"))) {
    mostr_abort(
      "Native split-design SOP kernel cannot run when `options(mostr.use_r_engine = TRUE)` is set."
    )
  }
  as_dbl_mat <- function(x) {
    if (!is.double(x)) {
      storage.mode(x) <- "double"
    }
    x
  }
  cpp_run_sop_split_draws(
    as_dbl_mat(X_init_po),
    as_dbl_mat(X_init_npo),
    as_dbl_mat(X_pat_po),
    as_dbl_mat(X_pat_npo),
    as_dbl_mat(X_stat_po),
    as_dbl_mat(X_stat_npo),
    as_dbl_mat(X_vis_po),
    as_dbl_mat(X_vis_npo),
    as.integer(pat_po_idx),
    as.integer(pat_npo_idx),
    as.integer(stat_po_idx),
    as.integer(stat_npo_idx),
    as.integer(vis_po_idx),
    as.integer(vis_npo_idx),
    as_dbl_mat(cutpoints),
    as_dbl_mat(po_coefs),
    as_dbl_mat(npo_coefs),
    as_dbl_mat(re_offset_init),
    as_dbl_mat(re_offset_chain),
    as.integer(non_absorb),
    as.integer(absorb),
    as.integer(n_times),
    as.integer(init_to_chain),
    as.double(init_weights),
    as.integer(n_groups),
    as.integer(chain_group),
    as.double(chain_weights),
    as.integer(n_threads)
  )
}
