# Internal transition traces for model-based diagnostic plots.

markov_transition_trace <- function(
  object,
  data,
  times = NULL,
  settings,
  return_kernels = FALSE,
  newdata_supplied = TRUE,
  ...
) {
  dots <- list(...)
  unknown_dots <- setdiff(
    names(dots),
    c(".draw_indices", ".gamma_draws", ".n_draws_total")
  )
  if (length(unknown_dots) > 0) {
    mostr_abort("Unused arguments: ", paste(unknown_dots, collapse = ", "))
  }
  draw_indices <- dots$.draw_indices
  gamma_draws_arg <- dots$.gamma_draws
  # A caller that traces posterior draws in chunks passes the call's number of
  # draws, which the crossed cut-point error reports.
  n_draws_total <- dots$.n_draws_total

  cl <- if (inherits(object, "mostr_fit")) {
    "mostr_fit"
  } else if (inherits(object, "bmostr_fit")) {
    "bmostr_fit"
  } else if (inherits(object, "blrm")) {
    "blrm"
  } else if (inherits(object, "robcov_vglm")) {
    "robcov_vglm"
  } else if (inherits(object, "orm")) {
    "orm"
  } else if (inherits(object, "vglm")) {
    "vglm"
  } else {
    class(object)[1]
  }
  ftypes <- c(
    mostr_fit = "mostr",
    bmostr_fit = "bmostr",
    orm = "rms",
    blrm = "rmsb",
    vglm = "vglm",
    robcov_vglm = "robcov"
  )
  ftype <- ftypes[cl]

  if (is.na(ftype)) {
    mostr_abort("Object class not supported")
  }

  p_var <- settings$p_var
  p2_var <- settings$p2_var
  if (!p_var %in% names(data)) {
    mostr_abort("Previous-state variable `", p_var, "` not found in `data`.")
  }
  if (!is.null(p2_var) && !p2_var %in% names(data)) {
    mostr_abort(
      "Second previous-state variable `",
      p2_var,
      "` not found in `data`."
    )
  }

  time_res <- resolve_sop_times(
    object,
    data,
    times,
    settings$time_var,
    default = "unique"
  )
  times <- time_res$times
  time_info <- time_res$time_info

  # A patient's random effect persists across visits. Integrating it out of
  # each one-step kernel separately (`re_mode = "marginal"` in
  # `predict_bmostr_response_markov()`) and chaining those kernels redrew it
  # at every visit, which understated serial correlations and moved the
  # occupancy probabilities after the first visit. The rows therefore carry
  # fixed values of the effect (`trace_expand_re_nodes()`), each row is
  # traced conditionally on its value, and the summaries average over rows.
  re_nodes <- ftype == "bmostr" && trace_has_re_nodes(object)
  if (re_nodes && !".markov_re_node" %in% names(data)) {
    mostr_abort(
      "Internal error: rows traced for a `bmostr` fit with random effects ",
      "need fixed random-effect values from `trace_expand_re_nodes()`."
    )
  }

  prd <- switch(
    ftype,
    mostr = function(obj, d) predict_mostr_response_markov(obj, d),
    bmostr = function(obj, d) {
      if (re_nodes) {
        return(trace_predict_bmostr_at_re_nodes(obj, d, draw_indices))
      }
      predict_bmostr_response_markov(
        obj,
        d,
        draw_indices = draw_indices,
        re_mode = "marginal"
      )
    },
    rms = function(obj, d) predict_orm_response_markov(obj, d),
    vglm = function(obj, d) predict_vglm_response_markov(obj, d),
    rmsb = function(obj, d) {
      predict_blrm_response_markov(
        obj,
        d,
        include_re = FALSE,
        id_var = settings$id_var,
        draw_indices = draw_indices,
        gamma_draws = gamma_draws_arg
      )
    },
    robcov = function(obj, d) {
      if (is.null(obj$vglm_fit)) {
        mostr_abort(
          "robcov_vglm object does not contain the original vglm fit. ",
          "Please re-run robcov_vglm() with the latest version of the package."
        )
      }
      predict_vglm_response_markov(obj$vglm_fit, d)
    }
  )

  n_pat <- nrow(data)
  n_times <- length(times)
  ylevel_names <- as_state_labels(settings$y_levels)
  absorb_names <- as_state_labels(settings$absorb)
  n_states <- length(ylevel_names)
  absorb_idx <- which(ylevel_names %in% absorb_names)
  nd <- if (
    (ftype == "rmsb" && length(object$draws)) ||
      (ftype == "bmostr" && length(object$draws_theta))
  ) {
    length(draw_indices)
  } else {
    0L
  }

  # Every array has the posterior draws as its first dimension. A fit without
  # draws is traced as a single draw, and `markov_transition_trace_result()`
  # drops that dimension at the end.
  n_layers <- max(nd, 1L)
  trace_array <- function(n_state_dims) {
    array(
      0,
      dim = c(n_layers, n_pat, n_times, rep(n_states, n_state_dims)),
      dimnames = c(
        list(if (nd > 0) draw_indices, rownames(data), times),
        rep(list(ylevel_names), n_state_dims)
      )
    )
  }
  # [draw, patient, time, state]
  P <- trace_array(1L)
  # [draw, patient, time, previous state, state]
  transitions <- trace_array(2L)
  # As `transitions`; a second-order model has the state before the previous
  # one in front of the previous state.
  kernels <- if (isTRUE(return_kernels)) {
    trace_array(if (is.null(p2_var)) 2L else 3L)
  }

  data <- assign_sop_visit(
    data,
    settings = settings,
    times = times,
    index = 1L,
    time_info = time_info
  )

  # Stored starting profiles of a fit with `start_states` can have an unknown
  # starting state. Those rows are traced from each possible starting state
  # and mixed with the starting-state weights below, as `sops()` does.
  miss_start <- is.na(data[[p_var]])
  prev_idx <- rep(NA_integer_, n_pat)
  prev_idx[!miss_start] <- match_state_indices(
    data[[p_var]][!miss_start],
    ylevel_names,
    p_var
  )
  predict_rows <- !miss_start & !prev_idx %in% absorb_idx

  if (any(miss_start)) {
    if (!is.null(p2_var)) {
      mostr_abort(
        "Model-based plots of a second-order model need known starting ",
        "states. Supply `newdata` whose `", p_var, "` and `", p2_var,
        "` have no missing values."
      )
    }
    mixed <- trace_mix_start_states(
      P = P,
      transitions = transitions,
      object = object,
      data = data,
      miss_rows = which(miss_start),
      prd = prd,
      nd = nd,
      draw_indices = draw_indices,
      ylevel_names = ylevel_names,
      absorb_idx = absorb_idx,
      settings = settings,
      newdata_supplied = newdata_supplied,
      first_time = times[1L],
      n_draws_total = n_draws_total
    )
    P <- mixed$P
    transitions <- mixed$transitions
  }

  if (any(predict_rows)) {
    p_t1 <- prd(object, data[predict_rows, , drop = FALSE])
    check_transition_probabilities(p_t1, "the first transition time point")
    check_crossed_thresholds(
      p_t1,
      n_pat,
      times[1L],
      rows = which(predict_rows),
      n_draws = n_draws_total
    )
    p_t1 <- trace_draw_layers(p_t1, nd)
    P[, predict_rows, 1, ] <- p_t1
    rows <- which(predict_rows)
    for (pos in seq_along(rows)) {
      row <- rows[pos]
      transitions[, row, 1L, prev_idx[row], ] <- p_t1[, pos, ]
    }
  }
  # A patient who starts in an absorbing state stays there.
  for (row in which(!predict_rows & !miss_start)) {
    state <- prev_idx[row]
    P[, row, 1L, state] <- 1
    transitions[, row, 1L, state, state] <- 1
  }

  trace_later_visits <- if (is.null(p2_var)) {
    markov_transition_trace_first_order
  } else {
    markov_transition_trace_second_order
  }
  trace_later_visits(
    P = P,
    transitions = transitions,
    kernels = kernels,
    object = object,
    data = data,
    prd = prd,
    nd = nd,
    times = times,
    ylevel_names = ylevel_names,
    absorb_names = absorb_names,
    settings = settings,
    time_info = time_info,
    n_draws_total = n_draws_total
  )
}

# Predicted probabilities as [draw, row, state]: a fit without posterior draws
# (`nd` of 0) returns [row, state], which becomes one draw.
trace_draw_layers <- function(probs, nd) {
  if (nd > 0) {
    return(probs)
  }
  array(probs, dim = c(1L, dim(probs)))
}

# The trace as its callers read it: with the draws as first dimension for a
# fit with posterior draws, and without that dimension otherwise.
markov_transition_trace_result <- function(P, transitions, kernels, nd) {
  drop_layer <- function(x) {
    if (nd > 0 || is.null(x)) {
      return(x)
    }
    array(x, dim = dim(x)[-1L], dimnames = dimnames(x)[-1L])
  }
  list(
    sops = drop_layer(P),
    transitions = drop_layer(transitions),
    kernels = drop_layer(kernels)
  )
}

markov_transition_trace_first_order <- function(
  P,
  transitions,
  kernels,
  object,
  data,
  prd,
  nd,
  times,
  ylevel_names,
  absorb_names,
  settings,
  time_info,
  n_draws_total = NULL
) {
  p_var <- settings$p_var
  n_pat <- nrow(data)
  n_times <- length(times)
  n_states <- length(ylevel_names)
  absorb_idx <- which(ylevel_names %in% absorb_names)
  non_absorb_idx <- setdiff(seq_len(n_states), absorb_idx)
  yna <- ylevel_names[non_absorb_idx]

  if (n_times < 2) {
    return(markov_transition_trace_result(P, transitions, kernels, nd))
  }

  edata_base <- data[rep(seq_len(n_pat), times = length(yna)), , drop = FALSE]
  edata_base[[p_var]] <- make_previous_state_column(
    states = yna,
    prototype = data[[p_var]],
    n = n_pat,
    p_var = p_var
  )

  for (it in 2:n_times) {
    edata_base <- assign_sop_visit(
      edata_base,
      settings = settings,
      times = times,
      index = it,
      time_info = time_info
    )

    trans_probs <- prd(object, edata_base)
    check_transition_probabilities(
      trans_probs,
      paste0("transition time point ", it)
    )
    check_crossed_thresholds(
      trans_probs,
      n_pat,
      times[it],
      n_draws = n_draws_total
    )
    trans_probs <- trace_draw_layers(trans_probs, nd)

    # [draw, patient, previous state, state]
    transition_current <- array(
      0,
      dim = c(dim(P)[1L], n_pat, n_states, n_states)
    )
    for (i in seq_along(yna)) {
      prev_state_name <- yna[i]
      prev_state_idx <- match(prev_state_name, ylevel_names)
      prob_prev <- P[,, it - 1, prev_state_name]
      row_indices <- ((i - 1) * n_pat + 1):(i * n_pat)
      probs_transition <- trans_probs[, row_indices, , drop = FALSE]
      if (!is.null(kernels)) {
        kernels[,, it, prev_state_idx, ] <- probs_transition
      }
      for (k in seq_len(n_states)) {
        transition_current[,, prev_state_idx, k] <-
          probs_transition[,, k] * prob_prev
      }
    }
    for (a_state in absorb_idx) {
      transition_current[,, a_state, a_state] <- P[,, it - 1, a_state]
      if (!is.null(kernels)) {
        kernels[,, it, a_state, a_state] <- 1
      }
    }
    transitions[,, it, , ] <- transition_current
    P[,, it, ] <- apply(transition_current, c(1, 2, 4), sum)
  }

  markov_transition_trace_result(P, transitions, kernels, nd)
}

markov_transition_trace_second_order <- function(
  P,
  transitions,
  kernels,
  object,
  data,
  prd,
  nd,
  times,
  ylevel_names,
  absorb_names,
  settings,
  time_info,
  n_draws_total = NULL
) {
  p_var <- settings$p_var
  p2_var <- settings$p2_var
  n_pat <- nrow(data)
  n_times <- length(times)
  n_states <- length(ylevel_names)
  absorb_idx <- which(ylevel_names %in% absorb_names)
  non_absorb_idx <- setdiff(seq_len(n_states), absorb_idx)

  if (n_times < 2) {
    return(markov_transition_trace_result(P, transitions, kernels, nd))
  }

  # [draw, patient, state before the previous one, previous state]
  joint_dim <- c(dim(P)[1L], n_pat, n_states, n_states)
  joint_prev <- array(transitions[,, 1, , ], dim = joint_dim)

  pair_grid <- expand.grid(
    h = seq_len(n_states),
    j = seq_len(n_states),
    KEEP.OUT.ATTRS = FALSE
  )
  n_pairs <- nrow(pair_grid)
  predictable_pair <- pair_grid$h %in%
    non_absorb_idx &
    pair_grid$j %in% non_absorb_idx
  block_rows <- lapply(seq_len(n_pairs), function(i) {
    ((i - 1) * n_pat + 1):(i * n_pat)
  })

  edata_base <- data[rep(seq_len(n_pat), times = n_pairs), , drop = FALSE]
  edata_base[[p2_var]] <- make_previous_state_column(
    states = ylevel_names[pair_grid$h],
    prototype = data[[p2_var]],
    n = n_pat,
    p_var = p2_var
  )
  edata_base[[p_var]] <- make_previous_state_column(
    states = ylevel_names[pair_grid$j],
    prototype = data[[p_var]],
    n = n_pat,
    p_var = p_var
  )

  for (it in 2:n_times) {
    edata_base <- assign_sop_visit(
      edata_base,
      settings = settings,
      times = times,
      index = it,
      time_info = time_info
    )

    predict_rows <- unlist(block_rows[predictable_pair], use.names = FALSE)
    trans_probs <- prd(object, edata_base[predict_rows, , drop = FALSE])
    check_transition_probabilities(
      trans_probs,
      paste0("second-order transition time point ", it)
    )
    check_crossed_thresholds(
      trans_probs,
      n_pat,
      times[it],
      rows = predict_rows,
      n_draws = n_draws_total
    )
    trans_probs <- trace_draw_layers(trans_probs, nd)
    cursor <- 1L

    joint_current <- array(0, dim = joint_dim)
    for (pair_i in seq_len(n_pairs)) {
      h <- pair_grid$h[pair_i]
      j <- pair_grid$j[pair_i]
      if (j %in% absorb_idx) {
        joint_current[,, j, j] <- joint_current[,, j, j] +
          joint_prev[,, h, j]
        if (!is.null(kernels)) {
          kernels[,, it, h, j, j] <- 1
        }
      } else if (predictable_pair[pair_i]) {
        rows <- cursor:(cursor + n_pat - 1L)
        prob_prev <- joint_prev[,, h, j]
        transition <- trans_probs[, rows, , drop = FALSE]
        if (!is.null(kernels)) {
          kernels[,, it, h, j, ] <- transition
        }
        if (any(prob_prev > 0)) {
          for (l in seq_len(n_states)) {
            joint_current[,, j, l] <- joint_current[,, j, l] +
              transition[,, l] * prob_prev
          }
        }
        cursor <- cursor + n_pat
      }
    }
    transitions[,, it, , ] <- joint_current
    P[,, it, ] <- apply(joint_current, c(1, 2, 4), sum)
    joint_prev <- joint_current
  }

  markov_transition_trace_result(P, transitions, kernels, nd)
}

# First visit of rows whose starting state is unknown (`miss_rows`): each row
# is traced from every state in the fit's `start_states`, and the occupancy
# probabilities and first transitions are mixed with the starting-state
# weights. These weights follow `sops()`: for the stored cohort they are
# updated by each patient's follow-up, for supplied `newdata` they come from
# the starting-state model alone. A `bmostr` fit with random effects is traced
# with the effect integrated out as for `re_mode = "marginal"`, where
# `sops()` also uses the starting-state model alone. The first-order kernels
# after the first visit do not depend on the starting state, so mixing the
# first visit is exact for every later summary.
trace_mix_start_states <- function(
  P,
  transitions,
  object,
  data,
  miss_rows,
  prd,
  nd,
  draw_indices,
  ylevel_names,
  absorb_idx,
  settings,
  newdata_supplied,
  first_time,
  n_draws_total = NULL
) {
  p_var <- settings$p_var
  n_miss <- length(miss_rows)
  n_layers <- dim(P)[1L]
  n_states <- length(ylevel_names)
  miss_data <- data[miss_rows, , drop = FALSE]
  info <- markov_start_states_info(object)
  if (is.null(info)) {
    mostr_abort(
      "The starting state in `", p_var, "` is missing for ", n_miss,
      " row", if (n_miss > 1L) "s", " and the model was fitted without ",
      "`start_states`. Supply `newdata` with known starting states, or refit ",
      "with `start_states`."
    )
  }
  start_labels <- as_state_labels(info$start_states)
  start_idx <- match(start_labels, ylevel_names)
  n_start <- length(start_labels)

  # weights[layer, row, starting state]
  weights <- if (inherits(object, "bmostr_fit")) {
    w <- bmostr_resolve_mixed_p0_weights(
      model = object,
      miss_rows_df = miss_data,
      draw_indices = draw_indices,
      mode = if (isTRUE(newdata_supplied)) "prior" else "updated",
      re_mode = if (trace_has_re_nodes(object)) "marginal" else "fitted",
      id_var = settings$id_var
    )
    # `w` is [starting state (inner) x row (outer), draw].
    aperm(array(w, dim = c(n_start, n_miss, length(draw_indices))), c(3L, 2L, 1L))
  } else {
    context <- markov_start_prediction_context(
      object,
      miss_data,
      settings,
      newdata_supplied = newdata_supplied
    )
    w <- markov_context_start_weights(object, context)
    array(w[, start_labels, drop = FALSE], dim = c(1L, n_miss, n_start))
  }
  if (dim(weights)[1L] != n_layers) {
    mostr_abort("Internal error: starting-state weights do not match the draws.")
  }

  for (s in seq_len(n_start)) {
    state <- start_idx[s]
    w_s <- weights[, , s]
    if (state %in% absorb_idx) {
      P[, miss_rows, 1L, state] <- P[, miss_rows, 1L, state] + w_s
      transitions[, miss_rows, 1L, state, state] <- w_s
      next
    }
    rows_s <- miss_data
    rows_s[[p_var]] <- markov_previous_state_values(
      rep(start_labels[s], n_miss),
      data[[p_var]]
    )
    p_s <- prd(object, rows_s)
    check_transition_probabilities(p_s, "the first transition time point")
    check_crossed_thresholds(
      p_s,
      nrow(data),
      first_time,
      rows = miss_rows,
      n_draws = n_draws_total
    )
    # [layer, row, state]; `w_s` ([layer, row]) recycles over the states.
    mass <- trace_draw_layers(p_s, nd) * as.vector(w_s)
    P[, miss_rows, 1L, ] <- P[, miss_rows, 1L, , drop = FALSE] +
      array(mass, dim = c(n_layers, n_miss, 1L, n_states))
    transitions[, miss_rows, 1L, state, ] <- mass
  }

  list(P = P, transitions = transitions)
}

# Random effects of a `bmostr` fit that the diagnostic traces hold fixed along
# each trajectory.
trace_has_re_nodes <- function(model) {
  inherits(model, "bmostr_fit") &&
    isTRUE(model$re_spec$has_re) &&
    length(model$re_spec$terms) > 0L
}

# Number of fixed values of each random effect per patient. Every patient's
# row is traced once per value, so time and memory grow in proportion. With
# 15 values the occupancy probabilities differed from the Gauss-Hermite
# integration of `avg_sops(re_mode = "marginal")` by at most 0.0012 (0.0006
# with 31 values) for a random-intercept standard deviation of 1.5 on the
# fixture of `test-diagnostic-trace-start-re.R`, 40 posterior draws.
trace_re_node_count <- function() {
  n <- getOption("mostr.plot_re_nodes", 15L)
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 2) {
    mostr_abort("`options(mostr.plot_re_nodes)` must be a single number of at least 2.")
  }
  as.integer(n)
}

# Equal-weight values of a standard normal effect: the mean of the effect
# within each of `n` equal-probability intervals. The summaries average over
# rows with equal weight, so the values must have equal weight too
# (Gauss-Hermite nodes do not). Interval means were about four times as
# accurate as interval midpoints rescaled to variance 1 on the fixture
# described at `trace_re_node_count()`.
trace_re_base_nodes <- function(n) {
  bounds <- stats::qnorm(seq(0, 1, length.out = n + 1L))
  n * (stats::dnorm(bounds[-(n + 1L)]) - stats::dnorm(bounds[-1L]))
}

# A reordering of `base` that is nearly uncorrelated with each vector in
# `used`, so that independent random effects (for example a random slope next
# to the random intercepts) get nearly independent values.
trace_re_node_permutation <- function(base, used) {
  n <- length(base)
  gcd <- function(a, b) if (b == 0) a else gcd(b, a %% b)
  steps <- Filter(function(m) gcd(m, n) == 1L, seq_len(n - 1L)[-1L])
  if (!length(steps)) {
    return(rev(seq_len(n)))
  }
  best <- NULL
  best_cor <- Inf
  for (m in steps) {
    perm <- ((seq_len(n) - 1L) * m) %% n + 1L
    worst <- max(vapply(used, function(v) abs(sum(base[perm] * v)) / n, numeric(1)))
    if (worst < best_cor - 1e-12) {
      best <- perm
      best_cor <- worst
    }
  }
  best
}

# Repeat every row once per fixed random-effect value for a `bmostr` fit with
# random effects; other fits are returned unchanged. All intercept terms (for
# example `(1 | center / id)`) are constant over a trajectory, so their sum is
# one normal effect and shares column `.markov_re_z0`; each slope term `r`
# gets its own column `.markov_re_z<r>`. `.markov_re_node` numbers the copy.
trace_expand_re_nodes <- function(model, data, n_nodes = trace_re_node_count()) {
  if (!trace_has_re_nodes(model)) {
    return(data)
  }
  n <- nrow(data)
  base <- trace_re_base_nodes(n_nodes)
  node <- rep(seq_len(n_nodes), each = n)
  out <- data[rep(seq_len(n), times = n_nodes), , drop = FALSE]
  rownames(out) <- paste0(rownames(data)[rep(seq_len(n), times = n_nodes)], ".re", node)
  out$.markov_re_node <- node
  out$.markov_re_z0 <- base[node]
  used <- list(base)
  for (r in trace_re_slope_terms(model)) {
    z_r <- base[trace_re_node_permutation(base, used)]
    used <- c(used, list(z_r))
    out[[paste0(".markov_re_z", r)]] <- z_r[node]
  }
  out
}

trace_re_slope_terms <- function(model) {
  which(!vapply(
    model$re_spec$terms,
    function(tm) isTRUE(tm$is_intercept),
    logical(1)
  ))
}

# One-step transition probabilities `[draw, row, state]` of a `bmostr` fit
# given each row's fixed random-effect values (`trace_expand_re_nodes()`):
# the effect of draw d is the row's standard normal value times the draw's
# random-effect standard deviation. As under `re_mode = "marginal"`, fitted
# group-level effects are not used.
trace_predict_bmostr_at_re_nodes <- function(object, newdata, draw_indices) {
  if (is.null(draw_indices)) {
    draw_indices <- seq_len(nrow(object$draws_theta))
  }
  D <- length(draw_indices)
  n_obs <- nrow(newdata)
  spec <- object$nonpo_spec
  terms <- object$re_spec$terms
  des <- mostr_nonpo_eval_design(object, newdata)
  theta_sub <- object$draws_theta[draw_indices, , drop = FALSE]
  sd_sub <- object$draws_re_sd[draw_indices, , drop = FALSE]

  shift <- matrix(0.0, nrow = D, ncol = n_obs)
  slope_terms <- trace_re_slope_terms(object)
  intercept_terms <- setdiff(seq_along(terms), slope_terms)
  if (length(intercept_terms) > 0L) {
    sd_int <- sqrt(rowSums(sd_sub[, intercept_terms, drop = FALSE]^2))
    shift <- shift + outer(sd_int, newdata$.markov_re_z0)
  }
  for (r in slope_terms) {
    slope <- bmostr_eval_re_slope(terms[[r]], newdata)
    z_r <- newdata[[paste0(".markov_re_z", r)]]
    shift <- shift + outer(as.double(sd_sub[, r]), z_r * slope)
  }

  out <- array(
    0.0,
    dim = c(D, n_obs, spec$K),
    dimnames = list(draw_indices, rownames(newdata), as_state_labels(object$yunique))
  )
  for (d in seq_len(D)) {
    eta <- mostr_nonpo_eval_eta(spec, des$X_loc, des$Z_npo, as.double(theta_sub[d, ]))
    out[d, , ] <- lp_to_probs(sweep(eta, 1L, shift[d, ], "+"), spec$M)
  }
  out
}
