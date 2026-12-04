# Fitting when some states are not observed: maximum likelihood and REML
# path-likelihood fitting for `engine = "mostr"` (pure PO, penalized splines
# `s()`, and guaranteed non-crossing `non_po = ~ ...`), plus patient-clustered
# covariance and shared setup helpers.

# Arguments of `mostm()` that the path likelihood cannot be combined with.
mostm_check_path_fit_args <- function(engine, dots, p2_var) {
  refuse <- function(what, ...) {
    mostr_abort(
      what,
      " can't be combined with unobserved states (a missing state, a missing ",
      "previous state, or a range of states given with `Ocens()`): ",
      ...,
      " Use `missing_states = \"drop\"` to fit only the visits whose state ",
      "and previous state are both observed."
    )
  }
  if (!is.null(p2_var)) {
    refuse(
      "A second-order model (`p2_var`)",
      "the sum over the states at unobserved visits is implemented for ",
      "models in which the next state depends on the previous state only."
    )
  }
  invisible(NULL)
}

stop_path_fit_cluster <- function() {
  mostr_abort(
    "Custom `cluster` is not supported for fits with unobserved states: ",
    "patient-clustered standard errors are computed directly from the ",
    "path-likelihood scores grouped by `id_var`."
  )
}

# The formula and data for an engine fit to exactly observed states. With
# `Ocens()` the engine never sees ranges directly: the response becomes a
# column holding the exactly observed states and `NA` elsewhere.
markov_observed_transition_setup <- function(setup, ranges) {
  if (ranges$ocens) {
    exact <- !is.na(ranges$lo) & ranges$lo == ranges$hi
    state <- rep(NA_character_, nrow(setup$data))
    state[exact] <- ranges$labels[ranges$lo[exact]]
    setup$data$.markov_state <- factor(
      state,
      levels = ranges$labels[ranges$labels %in% state],
      ordered = TRUE
    )
    setup$formula[[2L]] <- quote(.markov_state)
  }
  setup
}

# The rows the engine's set-up fit uses when there are stretches, and the
# previous states it reads (carrying forward the last known state ONLY to
# build design columns, knots, factor levels, and starting values; filled-in
# previous states never enter the path likelihood).
markov_setup_rows <- function(data, ranges, rows, id_var, time_var, p_var) {
  n <- nrow(data)
  previous <- data[[p_var]]
  recorded <- !is.na(previous)
  if (length(rows)) {
    time <- data[[time_var]][rows]
    id <- as.character(data[[id_var]][rows])
    ord <- if (is.numeric(time) || is.factor(time)) {
      order(match(id, unique(id)), time)
    } else {
      order(match(id, unique(id)))
    }
    sorted <- rows[ord]
    m <- length(sorted)
    s_id <- id[ord]
    patient_start <- c(TRUE, s_id[-1L] != s_id[-m])
    last_known <- cummax(ifelse(recorded[sorted], seq_len(m), 0L))
    first_of_patient <- cummax(ifelse(patient_start, seq_len(m), 0L))
    fill <- !recorded[sorted] & last_known >= first_of_patient & last_known > 0L
    previous[sorted[fill]] <- previous[sorted[last_known[fill]]]
  }
  in_rows <- logical(n)
  in_rows[rows] <- TRUE
  exact <- !is.na(ranges$lo) & ranges$lo == ranges$hi
  list(
    previous = previous,
    recorded = recorded,
    use = in_rows & exact & !is.na(previous)
  )
}

# Build the set-up fit inputs (`markov_setup_rows()`) aligned with `subset`.
markov_path_setup <- function(setup, ranges, path) {
  subset_index <- mostm_subset_row_index(setup$subset_rows, nrow(setup$data))
  rows <- markov_setup_rows(
    setup$data,
    ranges,
    subset_index,
    path$id_var,
    path$time_var,
    path$p_var
  )
  out <- markov_observed_transition_setup(setup, ranges)
  out$data[[path$p_var]] <- rows$previous
  # The position of each row in `data`, carried through the set-up fit's row
  # selection (`subset`, `na.action`) so `markov_setup_recorded_rows()` can
  # tell genuine transitions from filled-in previous states. Row names can't
  # do this: subsetting a tibble or data.table renumbers them 1..m, which
  # silently paired each fitted row with the wrong row of `data`.
  out$data[[markov_setup_row_column]] <- seq_len(nrow(out$data))
  out$subset_rows <- rows$use
  list(
    setup = out,
    recorded = rows$recorded,
    use = rows$use,
    previous = rows$previous,
    subset_index = subset_index
  )
}

# Stop before the set-up fit when a state is never observed exactly in the
# set-up rows or when a factor previous state needed in stretches is absent.
mostm_check_setup_states <- function(ranges, set_up, layout, p_var) {
  use <- set_up$use
  present <- ranges$labels[sort(unique(ranges$lo[use]))]
  markov_check_observed_states(present, ranges$labels)
  in_formula <- p_var %in% all.vars(set_up$setup$formula[[3L]])
  if (!in_formula || (!is.factor(set_up$previous) && !is.character(set_up$previous))) {
    return(invisible(NULL))
  }
  later <- which(!layout$is_first)
  candidates <- sequence(
    layout$step_hi[later - 1L] - layout$step_lo[later - 1L] + 1L,
    from = layout$step_lo[later - 1L]
  )
  before_first <- as.character(set_up$previous[
    set_up$subset_index[layout$step_data_rows[layout$is_first]]
  ])
  needed <- unique(c(
    before_first[!is.na(before_first)],
    layout$labels[setdiff(candidates, layout$absorb)],
    if (!is.null(layout$start)) layout$labels[layout$start]
  ))
  absent <- setdiff(needed, as.character(set_up$previous[use]))
  if (length(absent)) {
    mostr_abort(
      "The state",
      if (length(absent) > 1L) "s " else " ",
      paste(absent, collapse = ", "),
      if (length(absent) > 1L) " are" else " is",
      " never the previous state (`",
      p_var,
      "`) of a visit with an exactly observed state, although the model ",
      "needs ",
      if (length(absent) > 1L) "their effects" else "its effect",
      " for visits with unobserved states, so the model can't be set up. ",
      "Merge rarely observed states."
    )
  }
  invisible(NULL)
}

markov_check_observed_states <- function(fitted_labels, labels) {
  if (identical(as.character(fitted_labels), labels)) {
    return(invisible(NULL))
  }
  absent <- setdiff(labels, fitted_labels)
  mostr_abort(
    "The state",
    if (length(absent) > 1L) "s " else " ",
    paste(absent, collapse = ", "),
    if (length(absent) > 1L) " are" else " is",
    " never observed exactly at a visit after the patient's first known ",
    "state, so the model can't be set up. Every state must be observed ",
    "exactly at least once; a range given with `Ocens()` does not count. ",
    "Merge rarely observed states, or check the bounds given to `Ocens()`."
  )
}

markov_setup_row_column <- ".markov_setup_row"

# Which rows of the set-up fit are genuine fully observed transitions (not
# filled-in previous states that end stretches). `fit_data` carries each row's
# position in the set-up data in `markov_setup_row_column`.
markov_setup_recorded_rows <- function(fit_data, recorded, n_fitted) {
  row <- fit_data[[markov_setup_row_column]]
  if (
    is.null(row) ||
      length(row) != n_fitted ||
      anyNA(row) ||
      any(row < 1L | row > length(recorded))
  ) {
    mostr_abort(
      "Internal error: the rows of the set-up fit for unobserved states ",
      "can't be matched to the rows of `data`."
    )
  }
  recorded[row]
}

# The set-up fit's rows `keep`, without the row-position bookkeeping column,
# so the stored model data has the user's columns only.
markov_setup_fit_data <- function(fit_data, keep) {
  fit_data <- fit_data[keep, , drop = FALSE]
  fit_data[[markov_setup_row_column]] <- NULL
  fit_data
}

# Restrict a `mostr_fit` (pure PO or non-PO) to its fully observed transition
# rows `keep` (which may have 0 rows under sparse / irregular visit schedules).
markov_mostr_keep_rows <- function(fit, keep) {
  n <- length(keep)
  fit$x <- fit$x[keep, , drop = FALSE]
  if (!is.null(fit$z_npo) && is.matrix(fit$z_npo)) {
    fit$z_npo <- fit$z_npo[keep, , drop = FALSE]
  }
  fit$y <- fit$y[keep]
  if (length(fit$weights) == n) {
    fit$weights <- fit$weights[keep]
  }
  if (length(fit$linear.predictors) == n) {
    fit$linear.predictors <- fit$linear.predictors[keep]
  }
  states <- as.character(fit$yunique)
  fit$freq <- stats::setNames(
    as.integer(table(factor(as.character(fit$y), levels = states))),
    states
  )
  fit
}

# Score of each patient: the observed transitions plus the patient's stretches,
# each stretch's score counted with the patient's weight.
markov_path_patient_scores <- function(result, plan, patient_ids) {
  scores <- result$obs_group_scores
  if (nrow(plan$instances)) {
    stretch_scores <- result$stretch_scores[plan$instances$stretch, , drop = FALSE] *
      plan$instances$weight
    # A patient of weight 0 adds nothing, also when the stretch is impossible
    # and its score NaN.
    stretch_scores[plan$instances$weight == 0, ] <- 0
    patient <- match(plan$instances$id, patient_ids)
    summed <- rowsum(stretch_scores, patient)
    rows <- as.integer(rownames(summed))
    scores[rows, ] <- scores[rows, , drop = FALSE] + summed
  }
  scores
}

# Marginal no-effects starting vector (intercepts from state frequencies with
# 0.5 smoothing, zero slopes) for two-start path optimization.
markov_path_marginal_theta <- function(states, n_states, n_slopes) {
  counts <- tabulate(states[!is.na(states)], nbins = n_states) + 0.5
  at_least <- rev(cumsum(rev(counts / sum(counts))))[-1L]
  c(stats::qlogis(at_least), numeric(n_slopes))
}

# What the path fit has seen, for downstream prediction validation even when
# 0 fully observed transitions exist (`nrow(fit$x) == 0`).
markov_path_support <- function(data, set_up, layout, p_var) {
  later <- which(!layout$is_first)
  inside <- sequence(
    layout$step_hi[later - 1L] - layout$step_lo[later - 1L] + 1L,
    from = layout$step_lo[later - 1L]
  )
  stretch_rows <- set_up$subset_index[layout$step_data_rows]
  before_stretch <- set_up$previous[stretch_rows[layout$is_first]]
  previous_states <- unique(c(
    as_state_labels(set_up$previous[set_up$use]),
    as_state_labels(before_stretch),
    layout$labels[setdiff(inside, layout$absorb)],
    if (!is.null(layout$start)) layout$labels[layout$start]
  ))
  previous_states <- previous_states[!is.na(previous_states)]
  rows <- union(which(set_up$use), stretch_rows)
  factor_columns <- setdiff(names(data)[vapply(data, is.factor, logical(1))], p_var)
  factors <- lapply(
    stats::setNames(factor_columns, factor_columns),
    function(column) {
      values <- data[[column]][rows]
      unique(as.character(values[!is.na(values)]))
    }
  )
  factors[[p_var]] <- previous_states
  list(previous_states = previous_states, factors = factors)
}

markov_path_fit_info <- function(model) {
  attr(model, "markov_path_fit", exact = TRUE)
}

markov_is_path_fit <- function(model) {
  !is.null(markov_path_fit_info(model))
}

# The fully observed transitions as the C++ path kernel needs them, with
# patients numbered in the order of `patient_ids`.
markov_path_observed <- function(x, y, labels, weights, ids, patient_ids) {
  x <- unname(as.matrix(x))
  storage.mode(x) <- "double"
  n_obs <- nrow(x)
  list(
    x = x,
    y = if (n_obs > 0L) match(as.character(y), labels) else integer(),
    weight = if (n_obs == 0L) {
      numeric()
    } else if (is.null(weights) || !length(weights)) {
      rep(1, n_obs)
    } else {
      as.numeric(weights)
    },
    group = if (n_obs > 0L) match(as.character(ids), patient_ids) else integer(),
    n_groups = as.integer(length(patient_ids))
  )
}

mostm_path_layout <- function(setup, ranges, path) {
  rows <- mostm_subset_row_index(setup$subset_rows, nrow(setup$data))
  data <- setup$data[rows, , drop = FALSE]
  # An absorbing state that no row reaches is not among `ranges$labels`, as in
  # a bootstrap resample without any patient who died. No visit can be in it,
  # so it is dropped, as the complete-data fit ignores it; an NA position
  # would make the compiled path likelihood refuse the whole refit.
  absorb <- match(as_state_labels(path$absorb), ranges$labels)
  absorb <- absorb[!is.na(absorb)]
  markov_path_layout(
    data = data,
    ranges = list(
      labels = ranges$labels,
      lo = ranges$lo[rows],
      hi = ranges$hi[rows]
    ),
    absorb = absorb,
    id_var = path$id_var,
    time_var = path$time_var,
    p_var = path$p_var,
    weights = if (!is.null(setup$prior_weight_column)) {
      data[[setup$prior_weight_column]]
    },
    start = path$start_states
  )
}

# Pure-PO path likelihood fitter for `engine = "mostr"` (uses Stage 1's
# in-C++ damped Newton optimizer `cpp_mostr_path_fit()` with two-start
# protection against boundary stationary points).
mostm_fit_mostr_paths <- function(
  setup,
  ranges,
  path,
  ...,
  coefficients_only = FALSE
) {
  layout <- mostm_path_layout(setup, ranges, path)
  if (!layout$n_steps_total) {
    return(mostm_fit_mostr(
      markov_observed_transition_setup(setup, ranges),
      ...,
      coefficients_only = coefficients_only
    ))
  }
  set_up <- markov_path_setup(setup, ranges, path)
  mostm_check_setup_states(ranges, set_up, layout, path$p_var)

  dots <- list(...)
  # Fit set-up rows to obtain exact design structure, knots, xlevels, penalty
  # matrix, and warm starting values. Retry with scaling & higher maxit if the
  # set-up fit alone struggles on sparse data.
  fitted <- tryCatch(
    mostm_fit_mostr(set_up$setup, ..., coefficients_only = TRUE),
    mostr_error = function(e) {
      if (any(c("scale", "maxit") %in% names(dots))) {
        mostr_abort(e)
      }
      do.call(
        mostm_fit_mostr,
        c(
          list(set_up$setup, coefficients_only = TRUE),
          utils::modifyList(dots, list(scale = TRUE, maxit = 100L))
        )
      )
    }
  )
  start <- fitted$fit
  labels <- ranges$labels
  markov_check_observed_states(as.character(start$yunique), labels)

  keep <- markov_setup_recorded_rows(
    fitted$fit_data,
    set_up$recorded,
    nrow(start$x)
  )
  fit_data <- markov_setup_fit_data(fitted$fit_data, keep)

  plan <- markov_path_plan_design(
    layout,
    function(rows) mostr_model_matrix(start, rows, include_intercept = FALSE),
    start_weights = path$start_info$patient_weights
  )
  p_slopes <- ncol(start$x)
  if (is.null(plan$x_gap)) {
    plan$x_gap <- matrix(numeric(0), nrow = 0L, ncol = p_slopes)
  }
  plan$x_gap <- unname(plan$x_gap)
  storage.mode(plan$x_gap) <- "double"
  if (!is.null(plan$x_prev)) {
    storage.mode(plan$x_prev) <- "double"
  }

  theta_start <- stats::coef(start)
  names_theta <- names(theta_start)
  n_int <- length(labels) - 1L
  fit <- markov_mostr_keep_rows(start, keep)

  # Restore original un-normalized weights on observed rows before applying any
  # unified `normwt = TRUE` scaling across observed rows + stretches.
  obs_weights <- if (!is.null(setup$prior_weight_column) && nrow(fit_data) > 0L) {
    as.double(fit_data[[setup$prior_weight_column]])
  } else {
    NULL
  }

  fit_ids <- if (nrow(fit_data) > 0L) {
    as.character(fit_data[[path$id_var]])
  } else {
    character()
  }
  patient_ids <- unique(c(fit_ids, plan$instances$id))
  observed <- markov_path_observed(
    fit$x,
    fit$y,
    labels,
    obs_weights,
    fit_ids,
    patient_ids
  )

  # If `normwt = TRUE` with case weights, normalize across all likelihood terms
  # (observed transitions + stretch instances) so total weight equals term count.
  if (isTRUE(dots$normwt) && !is.null(setup$prior_weight_column)) {
    n_terms_pos <- sum(observed$weight > 0) + sum(plan$instances$weight > 0)
    tot_w <- sum(observed$weight) + sum(plan$instances$weight)
    if (tot_w > 0 && n_terms_pos > 0L) {
      w_scale <- n_terms_pos / tot_w
      observed$weight <- observed$weight * w_scale
      plan$stretch_weight <- plan$stretch_weight * w_scale
      plan$instances$weight <- plan$instances$weight * w_scale
      if (length(fit$weights) == nrow(fit$x)) {
        fit$weights <- observed$weight
      }
    }
  } else if (!is.null(obs_weights)) {
    fit$weights <- observed$weight
  }

  penmat_cpp <- if (!is.null(start$penalty.matrix) && p_slopes > 0L) {
    pm <- as.matrix(start$penalty.matrix)
    storage.mode(pm) <- "double"
    pm
  } else {
    matrix(numeric(0), nrow = 0L, ncol = 0L)
  }

  x_prev_cpp <- plan$x_prev %||% matrix(numeric(0), nrow = 0L, ncol = p_slopes)
  sw_cpp <- plan$start_weights %||% matrix(numeric(0), nrow = 0L, ncol = length(labels))
  ssw_cpp <- plan$stretch_start_weight %||% integer()
  n_threads <- mostr_resolve_threads(workers = NULL, use_option = TRUE)
  maxit_path <- max(as.integer(dots$maxit %||% 60L), 60L)
  tol_path <- 1e-10

  theta1 <- unname(as.double(theta_start))
  theta2 <- markov_path_marginal_theta(
    ranges$lo[set_up$use],
    length(labels),
    p_slopes
  )

  # Reference diagonal curvature at marginal no-effects start to detect
  # runaway boundary stationary points (where a parameter loses curvature).
  ref_eval <- cpp_path_loglik(
    alpha = theta2[seq_len(n_int)],
    beta = if (p_slopes > 0L) theta2[-seq_len(n_int)] else numeric(0),
    x_obs = observed$x,
    y_obs = observed$y,
    w_obs = observed$weight,
    group_obs = observed$group,
    n_groups = observed$n_groups,
    x_gap = plan$x_gap,
    x_prev = x_prev_cpp,
    absorb = plan$absorb,
    stretch_first_row = plan$stretch_first_row,
    stretch_first_prev = plan$stretch_first_prev %||% integer(),
    stretch_first_step = plan$stretch_first_step,
    stretch_n_steps = plan$stretch_n_steps,
    stretch_weight = plan$stretch_weight,
    step_lo = plan$step_lo,
    step_hi = plan$step_hi,
    step_rows = plan$step_rows,
    cluster_shift = double(),
    obs_cluster = integer(),
    stretch_cluster = integer(),
    start_weights = sw_cpp,
    stretch_start_weight = ssw_cpp,
    order = 2L,
    n_threads = n_threads
  )
  pen_diag <- if (nrow(penmat_cpp) > 0L) diag(penmat_cpp) else numeric(p_slopes)
  ref_diag <- if (is.finite(ref_eval$loglik) && is.matrix(ref_eval$hessian)) {
    pmax(diag(-ref_eval$hessian) + c(numeric(n_int), pen_diag), 0)
  } else {
    NULL
  }

  run_one_start <- function(th_init) {
    cpp_mostr_path_fit(
      theta_init = as.double(th_init),
      thresholds = as.integer(n_int),
      x_obs = observed$x,
      y_obs = observed$y,
      w_obs = observed$weight,
      group_obs = observed$group,
      n_groups = observed$n_groups,
      x_gap = plan$x_gap,
      x_prev = x_prev_cpp,
      absorb = plan$absorb,
      stretch_first_row = plan$stretch_first_row,
      stretch_first_prev = plan$stretch_first_prev %||% integer(),
      stretch_first_step = plan$stretch_first_step,
      stretch_n_steps = plan$stretch_n_steps,
      stretch_weight = plan$stretch_weight,
      step_lo = plan$step_lo,
      step_hi = plan$step_hi,
      step_rows = plan$step_rows,
      start_weights = sw_cpp,
      stretch_start_weight = ssw_cpp,
      penalty_matrix = penmat_cpp,
      maxit = maxit_path,
      tol = tol_path,
      n_threads = n_threads
    )
  }

  is_proper <- function(sol) {
    if (is.null(sol) || !isTRUE(sol$converged)) {
      return(FALSE)
    }
    info_m <- sol$information
    all(is.finite(sol$theta)) &&
      is.finite(sol$penalized_loglik) &&
      all(is.finite(info_m)) &&
      (is.null(ref_diag) || all(diag(info_m) > 1e-6 * ref_diag)) &&
      markov_correlation_positive_definite(info_m)
  }

  sol1 <- run_one_start(theta1)
  sol2 <- run_one_start(theta2)

  if (!is.finite(sol1$penalized_loglik) && !is.finite(sol2$penalized_loglik)) {
    mostr_abort(
      "The likelihood with unobserved states is not finite at the starting ",
      "values, the estimates from the fully observed transitions."
    )
  }

  # If neither Newton start produced a proper interior solution (for example,
  # if Newton stalled on a non-convex region or converged only to an improper
  # boundary stationary point), polish with exact-gradient BFGS in an
  # unconstrained log-gap cutpoint parameterization and finish with Newton.
  run_bfgs_fallback <- function(th_init) {
    if (!all(is.finite(th_init))) {
      return(NULL)
    }
    if (n_int >= 2L && any(diff(th_init[seq_len(n_int)]) >= 0)) {
      return(NULL)
    }
    has_pen <- nrow(penmat_cpp) > 0L && p_slopes > 0L
    u_to_theta <- function(u) {
      if (n_int == 1L) {
        return(u)
      }
      gaps <- exp(pmin(u[2:n_int], 30))
      alpha <- c(u[1L], u[1L] - cumsum(gaps))
      if (p_slopes > 0L) c(alpha, u[-seq_len(n_int)]) else alpha
    }
    theta_to_u <- function(th) {
      if (n_int == 1L) {
        return(th)
      }
      gaps <- -diff(th[seq_len(n_int)])
      c(th[1L], log(pmax(gaps, 1e-12)), if (p_slopes > 0L) th[-seq_len(n_int)])
    }
    eval_path <- function(th, ord) {
      cpp_path_loglik(
        alpha = th[seq_len(n_int)],
        beta = if (p_slopes > 0L) th[-seq_len(n_int)] else numeric(0),
        x_obs = observed$x,
        y_obs = observed$y,
        w_obs = observed$weight,
        group_obs = observed$group,
        n_groups = observed$n_groups,
        x_gap = plan$x_gap,
        x_prev = x_prev_cpp,
        absorb = plan$absorb,
        stretch_first_row = plan$stretch_first_row,
        stretch_first_prev = plan$stretch_first_prev %||% integer(),
        stretch_first_step = plan$stretch_first_step,
        stretch_n_steps = plan$stretch_n_steps,
        stretch_weight = plan$stretch_weight,
        step_lo = plan$step_lo,
        step_hi = plan$step_hi,
        step_rows = plan$step_rows,
        cluster_shift = double(),
        obs_cluster = integer(),
        stretch_cluster = integer(),
        start_weights = sw_cpp,
        stretch_start_weight = ssw_cpp,
        order = ord,
        n_threads = n_threads
      )
    }
    fn_neg <- function(u) {
      th <- u_to_theta(u)
      if (!all(is.finite(th))) return(1e30)
      ev <- eval_path(th, 0L)
      val <- ev$loglik
      if (!is.finite(val)) return(1e30)
      if (has_pen) {
        b <- th[-seq_len(n_int)]
        val <- val - 0.5 * as.numeric(crossprod(b, penmat_cpp %*% b))
      }
      -val
    }
    gr_neg <- function(u) {
      th <- u_to_theta(u)
      if (!all(is.finite(th))) return(rep(0, length(u)))
      ev <- eval_path(th, 1L)
      sc <- ev$score
      if (!is.finite(ev$loglik) || !all(is.finite(sc))) {
        return(rep(0, length(u)))
      }
      if (has_pen) {
        b <- th[-seq_len(n_int)]
        sc[-seq_len(n_int)] <- sc[-seq_len(n_int)] - as.numeric(penmat_cpp %*% b)
      }
      g_th <- -sc
      if (n_int == 1L) {
        return(g_th)
      }
      gaps <- exp(pmin(u[2:n_int], 30))
      g_u <- numeric(length(u))
      g_u[1L] <- sum(g_th[seq_len(n_int)])
      for (m_idx in 2:n_int) {
        g_u[m_idx] <- -gaps[m_idx - 1L] * sum(g_th[m_idx:n_int])
      }
      if (p_slopes > 0L) {
        g_u[-seq_len(n_int)] <- g_th[-seq_len(n_int)]
      }
      g_u
    }
    opt <- tryCatch(
      stats::optim(
        par = theta_to_u(th_init),
        fn = fn_neg,
        gr = gr_neg,
        method = "BFGS",
        control = list(maxit = 200L, reltol = 1e-13)
      ),
      error = function(e) NULL
    )
    if (is.null(opt) || !all(is.finite(opt$par))) {
      return(NULL)
    }
    th_bfgs <- u_to_theta(opt$par)
    if (!all(is.finite(th_bfgs))) {
      return(NULL)
    }
    run_one_start(th_bfgs)
  }

  candidates <- list(sol1, sol2)
  if (!is_proper(sol1) && !is_proper(sol2)) {
    for (th_fb in list(theta1, theta2)) {
      sol_fb <- run_bfgs_fallback(th_fb)
      if (!is.null(sol_fb)) {
        candidates[[length(candidates) + 1L]] <- sol_fb
        if (is_proper(sol_fb)) {
          break
        }
      }
    }
  }

  best <- candidates[[1L]]
  for (cand in candidates[-1L]) {
    if (
      is_proper(cand) &&
        (!is_proper(best) || cand$penalized_loglik > best$penalized_loglik)
    ) {
      best <- cand
    } else if (
      !is_proper(best) && !isTRUE(best$converged) && isTRUE(cand$converged)
    ) {
      best <- cand
    }
  }

  if (!isTRUE(best$converged)) {
    mostr_abort(
      "The fit with unobserved states did not converge. Some coefficients ",
      "may have no finite estimate, for example because a transition never ",
      "occurs in the data: simplify the model or merge rarely observed ",
      "states."
    )
  }

  information <- best$information
  dimnames(information) <- list(names_theta, names_theta)
  scores <- markov_path_patient_scores(best, plan, patient_ids)
  dimnames(scores) <- list(patient_ids, names_theta)

  n_likelihood_terms <- as.integer(
    sum(observed$weight > 0) + sum(plan$instances$weight > 0)
  )

  fit$coefficients <- stats::setNames(as.double(best$theta), names_theta)
  fit$u <- stats::setNames(as.double(best$score), names_theta)
  fit$iter <- as.integer(best$iterations)
  fit$loglik <- as.double(best$loglik)
  fit$deviance <- c(
    intercepts = NA_real_,
    `intercepts+x` = -2 * as.double(best$loglik)
  )
  fit$nobs <- n_likelihood_terms
  fit$df <- as.integer(length(names_theta))
  fit$info.matrix <- NULL
  fit$linear.predictors <- if (nrow(observed$x) > 0L) {
    lp_val <- fit$coefficients[[fit$interceptRef]] +
      if (p_slopes > 0L) {
        as.numeric(observed$x %*% best$theta[-seq_len(n_int)])
      } else {
        numeric(nrow(observed$x))
      }
    names(lp_val) <- rownames(fit_data)
    if (n_int > 1L) attr(lp_val, "intercepts") <- fit$interceptRef
    lp_val
  } else {
    numeric(0)
  }

  if (!coefficients_only) {
    bread <- tryCatch(solve(information), error = function(e) NULL)
    if (!is.null(bread) && all(is.finite(bread))) {
      bread <- 0.5 * (bread + t(bread))
      dimnames(bread) <- list(names_theta, names_theta)
      fit$orig.var <- bread
      fit$var <- bread
    }
  }

  start_info <- path$start_info
  if (!is.null(start_info)) {
    start_info$mixed_plan <- markov_build_mixed_start_plan(plan)
  }

  attr(fit, "markov_path_fit") <- list(
    ids = patient_ids,
    scores = scores,
    information = information,
    loglik = as.double(best$loglik),
    penalized_loglik = as.double(best$penalized_loglik),
    iterations = as.integer(best$iterations),
    n_observed_transitions = as.integer(nrow(observed$x)),
    n_stretches = as.integer(nrow(plan$instances)),
    n_distinct_stretches = as.integer(length(plan$stretch_n_steps)),
    n_unobserved_visits = as.integer(plan$n_steps_total),
    n_likelihood_terms = n_likelihood_terms,
    support = markov_path_support(setup$data, set_up, layout, path$p_var),
    weighted = any(observed$weight != 1) || any(plan$instances$weight != 1),
    start_states = if (!is.null(start_info)) start_info$start_states,
    start_states_info = start_info
  )

  list(
    fit = fit,
    fit_data = fit_data,
    fitted_ids = patient_ids,
    start_info = start_info
  )
}

# Penalized-spline `s()` and/or guaranteed non-crossing `non_po = ~ ...` path
# fitter for `engine = "mostr"`, powered by Stage 1's `cpp_mostr_nonpo_path_fit()`.
mostm_fit_mostr_nonpo_paths <- function(
  setup,
  ranges,
  path,
  non_po = NULL,
  id_var = NULL,
  maxit = 60L,
  gradtol = 1e-6,
  normwt = FALSE,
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
  layout <- mostm_path_layout(setup, ranges, path)
  if (!layout$n_steps_total) {
    return(mostm_fit_mostr_nonpo(
      markov_observed_transition_setup(setup, ranges),
      non_po = non_po,
      id_var = id_var,
      maxit = maxit,
      gradtol = gradtol,
      normwt = normwt,
      linear.predictors = linear.predictors,
      non_po_sp = non_po_sp,
      quasi_reml = quasi_reml,
      unconditional_vcov = unconditional_vcov,
      max_outer = max_outer,
      reml_tol = reml_tol,
      ...,
      coefficients_only = coefficients_only,
      initial_override = initial_override,
      spec_override = spec_override,
      sp_override = sp_override
    ))
  }

  set_up <- markov_path_setup(setup, ranges, path)
  mostm_check_setup_states(ranges, set_up, layout, path$p_var)

  # Set-up fit gives spline knots, orthogonalized bases, `nonpo_spec`, and warm
  # starting parameters (`coefficients_only = TRUE` skips unnecessary vcov).
  fitted <- mostm_fit_mostr_nonpo(
    set_up$setup,
    non_po = non_po,
    id_var = id_var,
    maxit = maxit,
    gradtol = gradtol,
    normwt = FALSE,
    linear.predictors = FALSE,
    non_po_sp = non_po_sp,
    quasi_reml = quasi_reml,
    unconditional_vcov = FALSE,
    max_outer = max_outer,
    reml_tol = reml_tol,
    ...,
    coefficients_only = TRUE,
    initial_override = initial_override,
    spec_override = spec_override,
    sp_override = sp_override
  )
  start <- fitted$fit
  labels <- ranges$labels
  markov_check_observed_states(as.character(start$yunique), labels)

  keep <- markov_setup_recorded_rows(
    fitted$fit_data,
    set_up$recorded,
    nrow(start$x)
  )
  fit_data <- markov_setup_fit_data(fitted$fit_data, keep)
  fit <- markov_mostr_keep_rows(start, keep)

  fit_ids <- if (nrow(fit_data) > 0L) {
    as.character(fit_data[[path$id_var]])
  } else {
    character()
  }
  stretch_ids_first <- layout$id[layout$step_data_rows[layout$is_first]]
  patient_ids <- unique(c(fit_ids, stretch_ids_first))
  # Pass 1-based patient index as `cluster` so stretches of different patients
  # are never merged before `cpp_mostr_nonpo_path_fit()` computes exact
  # patient-clustered `J_cluster` and quasi-REML dispersion.
  pat_cluster <- match(layout$id, patient_ids)

  plan <- markov_path_plan_design(
    layout,
    function(rows) mostr_nonpo_eval_design(start, rows),
    additive = TRUE,
    cluster = pat_cluster,
    start_weights = path$start_info$patient_weights
  )

  spec <- start$nonpo_spec
  K <- as.integer(spec$K)
  M <- as.integer(spec$M)
  G <- as.integer(spec$G)
  kmid <- as.integer(spec$kmid)
  p_loc <- as.integer(spec$p_loc)
  has_npo_cols <- spec$q_tot > 0L && spec$p_npo > 0L && G > 0L

  if (is.null(plan$x_gap)) {
    plan$x_gap <- matrix(numeric(0), nrow = 0L, ncol = p_loc)
  }
  plan$x_gap <- unname(plan$x_gap)
  storage.mode(plan$x_gap) <- "double"
  if (!is.null(plan$x_prev)) {
    storage.mode(plan$x_prev) <- "double"
  }

  n_obs <- nrow(fit$x)
  X_loc_obs <- unname(as.matrix(fit$x))
  storage.mode(X_loc_obs) <- "double"
  Z_npo_obs <- if (has_npo_cols) {
    zm <- unname(as.matrix(fit$z_npo))
    storage.mode(zm) <- "double"
    zm
  } else {
    matrix(numeric(0), nrow = n_obs, ncol = 0L)
  }
  y_obs_0 <- if (n_obs > 0L) {
    as.integer(match(as.character(fit$y), labels) - 1L)
  } else {
    integer(0)
  }
  w_obs <- if (n_obs == 0L) {
    numeric(0)
  } else if (!is.null(setup$prior_weight_column)) {
    as.double(fit_data[[setup$prior_weight_column]])
  } else {
    rep(1.0, n_obs)
  }
  pat_id_0 <- if (n_obs > 0L) {
    as.integer(match(fit_ids, patient_ids) - 1L)
  } else {
    integer(0)
  }

  if (isTRUE(normwt) && !is.null(setup$prior_weight_column)) {
    n_terms_pos <- sum(w_obs > 0) + sum(plan$instances$weight > 0)
    tot_w <- sum(w_obs) + sum(plan$instances$weight)
    if (tot_w > 0 && n_terms_pos > 0L) {
      w_scale <- n_terms_pos / tot_w
      w_obs <- w_obs * w_scale
      plan$stretch_weight <- plan$stretch_weight * w_scale
      plan$instances$weight <- plan$instances$weight * w_scale
    }
  }
  fit$weights <- if (!is.null(setup$prior_weight_column)) w_obs else NULL

  path_data <- list(
    x_gap = plan$x_gap,
    x_prev = plan$x_prev %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
    z_gap = if (has_npo_cols) unname(plan$z_gap) else matrix(numeric(0), nrow = 0L, ncol = 0L),
    absorb = as.integer(plan$absorb),
    stretch_first_row = as.integer(plan$stretch_first_row),
    stretch_first_z_row = if (has_npo_cols) as.integer(plan$stretch_first_z_row) else integer(),
    stretch_first_prev = as.integer(plan$stretch_first_prev %||% integer()),
    stretch_first_step = as.integer(plan$stretch_first_step),
    stretch_n_steps = as.integer(plan$stretch_n_steps),
    stretch_weight = as.double(plan$stretch_weight),
    stretch_pat_id = as.integer(plan$stretch_cluster - 1L),
    n_pat_total = as.integer(length(patient_ids)),
    step_lo = as.integer(plan$step_lo),
    step_hi = as.integer(plan$step_hi),
    step_rows = plan$step_rows,
    step_z_rows = if (has_npo_cols) plan$step_z_rows else matrix(0L, nrow = 0L, ncol = 0L),
    start_weights = plan$start_weights %||% matrix(numeric(0), nrow = 0L, ncol = 0L),
    stretch_start_weight = plan$stretch_start_weight %||% integer()
  )

  sp_init_use <- as.double(spec$sp_init)
  sp_fixed_use <- as.logical(spec$sp_fixed_mask)
  if (isTRUE(coefficients_only) && is.null(sp_override)) {
    sp_override <- markov_refit_nonpo_sp_override()
  }
  if (!is.null(sp_override) && length(sp_override) == length(sp_init_use)) {
    sp_init_use <- as.double(sp_override)
    sp_fixed_use <- rep(TRUE, length(sp_init_use))
  } else if (length(start$sp) == length(sp_init_use) && all(is.finite(start$sp))) {
    # Warm-start non-fixed smoothing parameters from the set-up fit.
    sp_init_use[!sp_fixed_use] <- as.double(start$sp[!sp_fixed_use])
  }

  n_threads <- mostr_resolve_threads(workers = NULL, use_option = TRUE)
  theta_warm <- unname(as.double(mostr_nonpo_internal_coef(start)))

  run_nonpo_fit <- function(th_init) {
    cpp_mostr_nonpo_path_fit(
      X_loc = X_loc_obs,
      Z_npo = Z_npo_obs,
      y = y_obs_0,
      K = K,
      kmid = kmid,
      weights = w_obs,
      pat_id = pat_id_0,
      term_z_start = spec$term_z_start,
      term_z_len = spec$term_z_len,
      term_B_list = spec$term_B_list,
      S_list = spec$S_list,
      sp_init = sp_init_use,
      sp_fixed_mask = sp_fixed_use,
      use_quasi_reml = isTRUE(quasi_reml),
      theta_init = as.double(th_init),
      maxit = as.integer(maxit),
      gtol = as.double(gradtol),
      max_outer = as.integer(max_outer),
      reml_tol = as.double(reml_tol),
      compute_vcov = !coefficients_only,
      compute_uncond_vcov = !coefficients_only && isTRUE(unconditional_vcov),
      path_data = path_data,
      n_threads = n_threads
    )
  }

  z <- run_nonpo_fit(theta_warm)

  # Two-start safeguard when observed transitions are sparse (< 50% of steps)
  # or if the warm start failed.
  sparse_obs <- n_obs < 0.5 * (n_obs + plan$n_steps_total)
  if (sparse_obs || isTRUE(z$fail) || !isTRUE(z$converged)) {
    z2 <- run_nonpo_fit(double())
    z1_ok <- !isTRUE(z$fail) && isTRUE(z$converged) && all(is.finite(z$theta))
    z2_ok <- !isTRUE(z2$fail) && isTRUE(z2$converged) && all(is.finite(z2$theta))
    if (z2_ok && !z1_ok) {
      z <- z2
    } else if (z1_ok && z2_ok) {
      all_fixed <- length(sp_fixed_use) == 0L || all(sp_fixed_use)
      crit1 <- if (all_fixed) z$nll_pen else (z$reml %||% z$nll_pen)
      crit2 <- if (all_fixed) z2$nll_pen else (z2$reml %||% z2$nll_pen)
      if (is.finite(crit2) && (!is.finite(crit1) || crit2 < crit1 - 1e-8)) {
        z <- z2
      }
    }
  }

  if (isTRUE(z$fail) || any(!is.finite(z$theta))) {
    stop_failed_mostr_fit("the penalized non-PO path solver did not reach a finite solution")
  }
  if (!isTRUE(z$converged) && !coefficients_only) {
    warning(
      "The `engine = \"mostr\"` penalized/non-PO path solver reached the iteration ",
      "limit without meeting the convergence tolerance. Try increasing ",
      "`maxit` or `max_outer`, or simplifying `non_po`.",
      call. = FALSE
    )
  }

  int_names <- mostr_nonpo_internal_names(spec, labels)
  pub_names <- mostr_nonpo_public_names(spec, labels)
  theta_int <- as.double(z$theta)
  names(theta_int) <- int_names
  kof <- mostr_nonpo_theta_to_public(theta_int, spec, ylevels = labels)

  edf_diag <- as.double(z$edf_diag)
  if (length(edf_diag) == length(theta_int)) {
    names(edf_diag) <- int_names
  }
  edf_diag_pub <- if (length(edf_diag) == length(theta_int)) {
    mostr_nonpo_edf_to_public(edf_diag, spec, labels)
  } else {
    edf_diag
  }
  sp_final <- as.double(z$sp)
  term_summary <- mostr_build_smooth_summary_table(
    smooth_meta = spec$smooth_meta,
    sp_final = sp_final,
    edf_diag = edf_diag
  )

  n_likelihood_terms <- as.integer(
    sum(w_obs > 0) + sum(plan$instances$weight > 0)
  )

  J_inv <- mostr_nonpo_inv_jacobian(theta_int, spec, ylevels = labels)
  u_pub <- stats::setNames(
    as.double(crossprod(J_inv, as.double(z$grad))),
    pub_names
  )

  fit$coefficients <- kof
  fit$theta_internal <- theta_int
  fit$sp <- sp_final
  fit$phi <- as.double(z$phi)
  fit$smooth_summary <- term_summary
  fit$effective.df.diagonal <- edf_diag_pub
  fit$loglik <- as.double(z$ll)
  fit$deviance <- c(
    intercepts = NA_real_,
    `intercepts+x` = -2 * as.double(z$ll)
  )
  fit$nobs <- n_likelihood_terms
  fit$df <- as.double(sum(edf_diag))
  fit$iter <- as.integer(z$iter_inner)
  fit$iter_outer <- as.integer(z$iter_outer)
  fit$u <- u_pub

  if (!coefficients_only) {
    V_bayes_int <- z$V_bayes
    V_bayes_pub <- NULL
    if (is.matrix(V_bayes_int) && nrow(V_bayes_int) == length(theta_int)) {
      dimnames(V_bayes_int) <- list(int_names, int_names)
      V_bayes_pub <- mostr_nonpo_vcov_to_public(
        V_int = V_bayes_int,
        theta_int = theta_int,
        spec = spec,
        ylevels = labels
      )
    }
    fit$var <- V_bayes_pub
    fit$orig.var <- V_bayes_pub
    fit$var_internal <- V_bayes_int
    fit$orig.var_internal <- V_bayes_int
    fit$nonpo_fit_info <- list(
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
      n_clusters = as.integer(length(patient_ids)),
      unconditional_vcov = isTRUE(unconditional_vcov),
      quasi_reml = isTRUE(quasi_reml),
      maxit = as.integer(maxit),
      gtol = as.double(gradtol),
      max_outer = as.integer(max_outer),
      reml_tol = as.double(reml_tol)
    )
    fit$linear.predictors <- if (isTRUE(linear.predictors) && n_obs > 0L) {
      eta_mat <- mostr_nonpo_eval_eta(spec, X_loc_obs, Z_npo_obs, theta_int)
      lp_val <- as.vector(eta_mat[, kmid])
      names(lp_val) <- rownames(fit_data)
      if (M > 1L) attr(lp_val, "intercepts") <- kmid
      lp_val
    } else if (isTRUE(linear.predictors)) {
      numeric(0)
    } else {
      NULL
    }
  }

  start_info <- path$start_info
  if (!is.null(start_info)) {
    start_info$mixed_plan <- markov_build_mixed_start_plan(plan)
  }

  attr(fit, "markov_path_fit") <- list(
    ids = patient_ids,
    scores = NULL,
    information = z$H_pen,
    loglik = as.double(z$ll),
    iterations = as.integer(z$iter_inner),
    n_observed_transitions = as.integer(n_obs),
    n_stretches = as.integer(nrow(plan$instances)),
    n_distinct_stretches = as.integer(length(plan$stretch_n_steps)),
    n_unobserved_visits = as.integer(plan$n_steps_total),
    n_likelihood_terms = n_likelihood_terms,
    support = markov_path_support(setup$data, set_up, layout, path$p_var),
    weighted = any(w_obs != 1) || any(plan$instances$weight != 1),
    start_states = if (!is.null(start_info)) start_info$start_states,
    start_states_info = start_info
  )

  list(
    fit = fit,
    fit_data = fit_data,
    fitted_ids = patient_ids,
    start_info = start_info
  )
}

# Patient-clustered covariance for a `mostr_fit` path fit (both pure PO and
# `s()` / `non_po`), working cleanly even when `nrow(fit$x) == 0`.
robcov_mostr_paths <- function(
  fit,
  cluster = NULL,
  type = c("HC0", "HC1"),
  cadjust = NULL
) {
  type <- match.arg(type)
  info <- markov_path_fit_info(fit)
  if (is.null(info)) {
    mostr_abort("Internal error: `robcov_mostr_paths()` requires a path fit.")
  }
  coefficients <- stats::coef(fit)
  p <- length(coefficients)
  n_clusters <- length(info$ids)
  if (n_clusters < 2L) {
    mostr_abort(
      "Cluster-robust covariance requires at least two patients."
    )
  }
  if (is.null(cadjust)) {
    cadjust <- TRUE
  }
  if (!is.logical(cadjust) || length(cadjust) != 1L || is.na(cadjust)) {
    mostr_abort("`cadjust` must be TRUE or FALSE.")
  }

  if (mostr_is_nonpo_fit(fit)) {
    assembled <- mostr_nonpo_assemble_vcov(
      fit = fit,
      type = type,
      cadjust = cadjust,
      n_clusters = n_clusters,
      n_represented = info$n_likelihood_terms,
      unconditional_vcov = isTRUE(fit$nonpo_fit_info$unconditional_vcov)
    )
    result <- fit
    result$var <- assembled$vcov
    result$var_internal <- assembled$vcov_internal
    result$clusterInfo <- list(name = "cluster", n = n_clusters)
    attr(result, "markov_robust_covariance") <- list(
      implementation = "mostr::robcov_mostr",
      backend = "mostr",
      cluster = cluster,
      type = type,
      cadjust = cadjust,
      adjustment_factor = assembled$adjustment_factor,
      n_rows = nrow(fit$x),
      n_represented_rows = info$n_likelihood_terms,
      n_parameters = p,
      n_clusters = n_clusters,
      bread_convention = "wood_hybrid_unconditional_path",
      weighted = isTRUE(info$weighted),
      penalty_gradient_removed = TRUE,
      covariance_identity = assembled$vcov
    )
    return(result)
  }

  information <- info$information
  bread <- tryCatch(solve(information), error = function(e) NULL)
  if (is.null(bread) || !markov_correlation_positive_definite(bread)) {
    mostr_abort(
      "The information matrix of the fit with unobserved states can't be ",
      "inverted, so standard errors are not available. Simplify the model, ",
      "for example by removing predictors that are nearly collinear or by ",
      "merging rarely observed states."
    )
  }
  bread <- 0.5 * (bread + t(bread))
  dimnames(bread) <- list(names(coefficients), names(coefficients))

  sandwich_scores <- info$scores
  penalty_gradient <- orm_penalty_gradient(fit, coefficients)
  if (!is.null(penalty_gradient)) {
    sandwich_scores <- sweep(
      sandwich_scores,
      2L,
      penalty_gradient / nrow(sandwich_scores)
    )
  }

  assembled <- markov_assemble_sandwich(
    sandwich_scores = sandwich_scores,
    bread = bread,
    n = info$n_likelihood_terms,
    p = p,
    n_clusters = n_clusters,
    type = type,
    cadjust = cadjust
  )
  dimnames(assembled$covariance) <- dimnames(bread)

  fit$orig.var <- bread
  fit$var <- assembled$covariance
  fit$clusterInfo <- list(name = "cluster", n = n_clusters)
  attr(fit, "markov_robust_covariance") <- list(
    implementation = "mostr::robcov_mostr",
    backend = "mostr",
    cluster = cluster,
    type = type,
    cadjust = cadjust,
    adjustment_factor = assembled$adjustment_factor,
    n_rows = nrow(fit$x),
    n_represented_rows = info$n_likelihood_terms,
    n_parameters = p,
    n_clusters = n_clusters,
    bread_convention = "inverse observed information of the path likelihood",
    weighted = isTRUE(info$weighted),
    penalty_gradient_removed = !is.null(penalty_gradient),
    covariance_identity = assembled$covariance
  )
  fit
}
