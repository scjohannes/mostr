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

reduce_sops_draw_array <- function(probs, groups, group_count) {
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
    as.integer(group_count)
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
  absorb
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
    as.integer(absorb)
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
blrm_probabilities_native <- function(
  base_eta,
  intercepts,
  threshold_eta = numeric(),
  threshold_scale = numeric()
) {
  cpp_blrm_probabilities(
    base_eta,
    intercepts,
    threshold_eta,
    threshold_scale,
    nrow(base_eta),
    ncol(base_eta),
    ncol(intercepts)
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
  thresholds = NULL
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
  cpp_logits_to_probs_draws(
    values,
    as.integer(draws),
    as.integer(observations),
    as.integer(thresholds)
  )
}

markov_update_second_order_draws_native <- function(
  previous,
  transition,
  older,
  current,
  absorb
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
    as.integer(absorb)
  )
}
