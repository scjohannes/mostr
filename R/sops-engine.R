# SOP Markov recursion engines.

#' Calculate State Occupancy Probabilities for Markov Models
#'
#' Estimates state occupancy probabilities over time by iterating a transition
#' matrix derived from a model fitted by `mostm()`.
#' Time terms of the formula, such as splines of time, are evaluated from the
#' time column at each visit.
#'
#' @param model A model fitted by `mostm()`.
#' @param newdata A data frame containing the baseline covariates for the prediction.
#'   Rows represent unique participants. Columns must contain baseline covariates and
#'   initial values for time-varying variables.
#' @param times Visit-scale time points to iterate over. For numeric time
#'   variables this is a numeric vector. For factor-valued visit indices,
#'   values are matched to the fitted factor levels; if `NULL`, all fitted
#'   visit levels are used.
#' @param settings The resolved settings of the call
#'   (`resolve_markov_settings()`), holding:
#'   `y_levels`, the outcome levels in fitted order; `absorb`, the absorbing
#'   states; `time_var` and `p_var`, the time and previous-state columns;
#'   `p2_var`, the column with the state two visits back (`NULL` uses
#'   first-order recursion, otherwise second-order recursion with histories
#'   `(p2_var, p_var)`); `gap_var`, the column with the time since the previous
#'   visit; and `id_var`, the participant ID column.
#' @param include_re Logical. For `rmsb::blrm()` fits with `cluster()`, include
#'   fitted random-effect draws in posterior predictions. This does not
#'   integrate over the random-effects distribution; it uses the fitted effect
#'   of each row's value of the variable inside `cluster()`
#'   (`blrm_cluster_var()`), which must be a value that was in the fitted data.
#' @param n_draws Integer number of posterior draws to sample for `blrm`, or
#'   `NULL` to use all stored draws. Defaults to 100.
#' @param seed Optional random seed for reproducible `blrm` draw sampling.
#' @param ... Reserved for internal use.
#'
#' @details
#'
#' Let \eqn{i = 1,\ldots,n} index participants and \eqn{t = 1,\ldots,d} index
#' follow-up visits. The outcome \eqn{Y_{it}} takes one of \eqn{K} states,
#' numbered \eqn{1,\ldots,K}, and \eqn{\mathcal{A}} is the set of absorbing
#' states. The covariate row \eqn{\mathbf{x}_{it}} contains treatment, time,
#' and other predictors. Write \eqn{\mathbf{x}_{i,1:t}} for the sequence of
#' these rows through visit \eqn{t}.
#'
#' For first-order models, the SOP and transition probability are
#' \deqn{S_{it}(l) = \Pr(Y_{it}=l \mid \mathbf{x}_{i,1:t}, Y_{i0}), \qquad
#'       T_{it}(l \mid k) = \Pr(Y_{it}=l \mid Y_{i,t-1}=k, \mathbf{x}_{it}).}
#' Here \eqn{Y_{i0}} is the observed starting state, \eqn{k} is the previous
#' state, and \eqn{l} is the current state. Starting with probability one in
#' \eqn{Y_{i0}}, the update is
#' \deqn{S_{it}(l) = \sum_{k \notin \mathcal{A}}
#'       S_{i,t-1}(k) T_{it}(l \mid k)
#'       + \mathbb{1}\{l \in \mathcal{A}\} S_{i,t-1}(l).}
#' The indicator \eqn{\mathbb{1}\{\cdot\}} is one when its condition holds
#' and zero otherwise. The last term retains probability already in an
#' absorbing state, exactly once.
#'
#' Predictions are batched over all participants and non-absorbing previous states.
#' With \eqn{K} total states, the first-order expansion has
#' \eqn{n(K - |\mathcal{A}|)} rows. Each previous state contributes a block
#' of \eqn{n} rows, one per participant.
#'
#' With `p2_var`, the recursion instead tracks the joint probability
#' \eqn{J_{it}(k,l)} of the previous and current states, conditional on the
#' covariates and both supplied starting states \eqn{Y_{i,-1},Y_{i0}}.
#' It uses \eqn{T_{it}(l \mid h,k)}, where \eqn{h} is the state two visits
#' earlier, and sums \eqn{J_{it}(k,l)} over \eqn{k} to obtain \eqn{S_{it}(l)}.
#'
#' @return
#' An array of state probabilities.
#' \itemize{
#'   \item **Frequentist fit:** An array of dimension \code{[n_participants x n_times x n_states]}.
#'   \item **Bayesian fit:** An array of dimension \code{[n_draws x n_participants x n_times x n_states]}.
#' }
#'
#' @noRd
soprob_markov_r_engine <- function(
  model,
  newdata,
  times = NULL,
  settings,
  include_re = FALSE,
  n_draws = 100L,
  seed = NULL,
  ...
) {
  dots <- list(...)
  unknown_dots <- setdiff(
    names(dots),
    c(".draw_indices", ".gamma_draws", ".prediction_cache", ".n_draws_total")
  )
  if (length(unknown_dots) > 0) {
    mostr_abort("Unused arguments: ", paste(unknown_dots, collapse = ", "))
  }
  soprob_markov_engine_core(
    model = model,
    newdata = newdata,
    times = times,
    settings = settings,
    include_re = include_re,
    n_draws = n_draws,
    seed = seed,
    draw_indices = dots$.draw_indices,
    gamma_draws = dots$.gamma_draws,
    prediction_cache = dots$.prediction_cache,
    n_draws_total = dots$.n_draws_total,
    cppo_env = parent.frame(),
    pure_r = FALSE
  )
}

# Universal step-by-step pure-R Markov SOP recursion.
#
# Calls zero compiled C++ kernels (`cpp_*` / `*_native`), so it serves both as
# the independent pure-R oracle under `options(mostr.use_r_engine = TRUE)` and
# as the universal fallback for custom `mostm` subclasses without compiled SOP
# support. Handles first-order, second-order, frequentist (`orm`, `vglm`, and
# custom backends), and Bayesian (`blrm` PO, cPPO, random effects, or any custom
# 3D `model_predict_response()` backend), enforcing the same crossed-threshold
# tolerance as the compiled path.
soprob_markov_pure_r <- function(
  model,
  newdata,
  times = NULL,
  settings,
  include_re = FALSE,
  n_draws = 100L,
  seed = NULL,
  draw_indices = NULL,
  gamma_draws = NULL,
  prediction_cache = NULL,
  n_draws_total = NULL,
  cppo_env = parent.frame(),
  ...
) {
  dots <- list(...)
  unknown_dots <- setdiff(
    names(dots),
    c(".draw_indices", ".gamma_draws", ".prediction_cache", ".n_draws_total")
  )
  if (length(unknown_dots) > 0) {
    mostr_abort("Unused arguments: ", paste(unknown_dots, collapse = ", "))
  }
  soprob_markov_engine_core(
    model = model,
    newdata = newdata,
    times = times,
    settings = settings,
    include_re = include_re,
    n_draws = n_draws,
    seed = seed,
    draw_indices = draw_indices %||% dots$.draw_indices,
    gamma_draws = gamma_draws %||% dots$.gamma_draws,
    prediction_cache = prediction_cache %||% dots$.prediction_cache,
    n_draws_total = n_draws_total %||% dots$.n_draws_total,
    cppo_env = cppo_env,
    pure_r = TRUE
  )
}

soprob_markov_engine_core <- function(
  model,
  newdata,
  times = NULL,
  settings,
  include_re = FALSE,
  n_draws = 100L,
  seed = NULL,
  draw_indices = NULL,
  gamma_draws = NULL,
  prediction_cache = NULL,
  n_draws_total = NULL,
  cppo_env = parent.frame(),
  pure_r = TRUE
) {
  object <- model
  data <- newdata
  y_levels <- settings$y_levels
  p_var <- settings$p_var
  p2_var <- settings$p2_var
  prediction_cache_arg <- if (is.null(p2_var)) prediction_cache else NULL

  fit <- sops_model_fit(object)
  engine <- sops_model_engine(object)
  ftype <- if (identical(engine, "blrm")) {
    "rmsb"
  } else if (identical(engine, "orm")) {
    "rms"
  } else if (identical(engine, "vglm")) {
    "vglm"
  } else {
    "custom"
  }

  # The fit's cut-points must match `y_levels`, as on the compiled path: with
  # fewer fitted states than `y_levels`, the probabilities of the first visit
  # would be recycled across the states and sum to more than 1, with no error.
  threshold_count <- fitted_threshold_count(object) %||%
    model_threshold_count(object)
  if (!is.null(threshold_count)) {
    validate_sop_state_count(threshold_count, y_levels)
  }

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

  if (ftype == "rmsb") {
    draw_indices <- draw_indices %||%
      select_posterior_draws(fit, n_draws, seed)
  }

  # Define prediction function. In pure-R mode, `blrm` uses the pure-R
  # probability calculation instead of `blrm_probabilities_native()` so zero C++
  # kernels are invoked.
  prd <- if (ftype == "rmsb" && isTRUE(pure_r)) {
    function(obj, d) {
      predict_blrm_response_pure_r(
        sops_model_fit(obj),
        d,
        include_re = include_re,
        id_var = settings$id_var,
        draw_indices = draw_indices,
        gamma_draws = gamma_draws,
        prediction_cache = prediction_cache_arg,
        cppo_env = cppo_env
      )
    }
  } else if (ftype == "rmsb") {
    function(obj, d) {
      model_predict_response(
        sops_model_fit(obj),
        d,
        include_re = include_re,
        id_var = settings$id_var,
        draw_indices = draw_indices,
        gamma_draws = gamma_draws,
        prediction_cache = prediction_cache_arg,
        cppo_env = cppo_env
      )
    }
  } else if (isTRUE(pure_r)) {
    function(obj, d) model_predict_response(obj, d)
  } else {
    function(obj, d) model_predict_response(sops_model_fit(obj), d)
  }

  # Prepare dimensions
  n_pat <- nrow(data)
  n_times <- length(times)
  state_partition <- partition_absorbing_states(y_levels, settings$absorb)
  ylevel_names <- state_partition$y_labels
  absorb_names <- state_partition$absorb_labels
  n_states <- length(ylevel_names)
  absorb_idx <- state_partition$absorb_idx
  non_absorb_idx <- state_partition$non_absorb_idx
  yna <- state_partition$non_absorb_labels # Non-absorbing states
  n_yna <- length(yna)

  # --- 2. Time 1 Initialization (Start) ---
  data <- assign_sop_visit(
    data,
    settings = settings,
    times = times,
    index = 1L,
    time_info = time_info
  )

  # Predict probabilities at T1: [n_pat x n_states] or [nd x n_pat x n_states]
  p_t1 <- prd(object, data)
  check_no_na_values(p_t1, "the first SOP time point")
  check_crossed_thresholds(p_t1, n_pat, times[1L], n_draws = n_draws_total)
  if (isTRUE(pure_r)) {
    p_t1 <- clip_rounding_negatives(p_t1)
  }

  # Determine draw count (supports `blrm` and custom 3D response backends).
  if (ftype == "rmsb" && length(fit$draws)) {
    nd <- length(draw_indices)
    draw_dimnames <- draw_indices
  } else if (length(dim(p_t1)) == 3L) {
    nd <- dim(p_t1)[1L]
    draw_dimnames <- dimnames(p_t1)[[1L]] %||% seq_len(nd)
  } else {
    nd <- 0L
    draw_dimnames <- NULL
  }

  # Initialize Output Array
  if (nd == 0L) {
    P <- array(
      0,
      dim = c(n_pat, n_times, n_states),
      dimnames = list(rownames(data), times, ylevel_names)
    )
    P[, 1, ] <- p_t1
  } else {
    P <- array(
      0,
      dim = c(nd, n_pat, n_times, n_states),
      dimnames = list(draw_dimnames, rownames(data), times, ylevel_names)
    )
    P[, , 1, ] <- p_t1
  }

  if (!is.null(p2_var)) {
    return(soprob_markov_second_order_run(
      P = P,
      object = object,
      data = data,
      prd = prd,
      nd = nd,
      times = times,
      ylevel_names = ylevel_names,
      absorb_names = absorb_names,
      settings = settings,
      time_info = time_info,
      n_draws_total = n_draws_total,
      pure_r = pure_r
    ))
  }

  if (n_times < 2L) {
    return(P)
  }

  # --- 3. Prepare Expansion Data for Transitions ---
  # Long dataframe where every participant is repeated once per non-absorbing
  # previous state: Participant 1..N (State 1), Participant 1..N (State 2), ...
  edata_base <- data[rep(seq_len(n_pat), times = n_yna), , drop = FALSE]
  edata_base[[p_var]] <- make_previous_state_column(
    states = yna,
    prototype = data[[p_var]],
    n = n_pat,
    p_var = p_var
  )

  # --- 4. Iterate Through Time (Vectorized over Participants) ---
  for (it in 2:n_times) {
    edata_base <- assign_sop_visit(
      edata_base,
      settings = settings,
      times = times,
      index = it,
      time_info = time_info
    )

    trans_probs <- prd(object, edata_base)
    check_no_na_values(trans_probs, paste0("SOP time point ", it))
    check_crossed_thresholds(
      trans_probs,
      n_pat,
      times[it],
      n_draws = n_draws_total
    )
    if (isTRUE(pure_r)) {
      trans_probs <- clip_rounding_negatives(trans_probs)
    }

    # --- 5. The Update Step (Markov) ---
    # S_it(l) sums S_i,t-1(k) * T_it(l | k) over previous states k.
    if (nd == 0L) {
      p_current <- matrix(0, nrow = n_pat, ncol = n_states)
      colnames(p_current) <- ylevel_names

      for (i in seq_along(yna)) {
        prev_state_name <- yna[i]
        prob_prev <- P[, it - 1, prev_state_name]
        row_indices <- ((i - 1L) * n_pat + 1L):(i * n_pat)
        probs_transition <- trans_probs[row_indices, , drop = FALSE]
        p_current <- p_current + (probs_transition * prob_prev)
      }

      if (length(absorb_idx) > 0L) {
        for (a_state in absorb_idx) {
          p_current[, a_state] <- p_current[, a_state] + P[, it - 1, a_state]
        }
      }

      P[, it, ] <- p_current
    } else {
      previous <- P[, , it - 1, , drop = FALSE]
      previous <- array(previous, dim = c(nd, n_pat, n_states))
      p_current <- if (isTRUE(pure_r)) {
        markov_update_draws_pure_r(
          previous,
          trans_probs,
          non_absorb_idx,
          absorb_idx
        )
      } else {
        markov_update_draws_native(
          previous,
          trans_probs,
          non_absorb_idx,
          absorb_idx
        )
      }
      P[, , it, ] <- p_current
    }
  }

  P
}

# Pure-R counterpart to `cpp_blrm_probabilities()`.
#
# Converts posterior base linear predictors `[draws, obs]`, threshold
# intercepts `[draws, thresholds]`, and optional constrained partial
# proportional-odds terms into category probabilities `[draws, obs, states]`.
# Rows with crossed cut-points (any probability below
# `-mostr_const("crossed_threshold_tolerance")`) retain their raw negative
# entries so `check_crossed_thresholds()` reports them; non-crossed rows clip
# tiny rounding negatives to zero and rescale to unit mass.
blrm_probabilities_pure_r <- function(
  base_eta,
  intercepts,
  threshold_eta = numeric(),
  threshold_scale = numeric()
) {
  ndraws <- nrow(base_eta)
  n_obs <- ncol(base_eta)
  n_thresh <- ncol(intercepts)
  n_states <- n_thresh + 1L
  if (ndraws == 0L || n_obs == 0L) {
    return(array(0, dim = c(ndraws, n_obs, n_states)))
  }

  partial <- length(threshold_eta) > 0L || length(threshold_scale) > 0L
  if (
    partial &&
      (length(threshold_eta) != ndraws * n_obs ||
        length(threshold_scale) != n_thresh)
  ) {
    mostr_abort("BLRM partial-PO dimensions do not match the posterior plan.")
  }

  tol <- mostr_const("crossed_threshold_tolerance")
  cum_probs <- array(0, dim = c(ndraws, n_obs, n_thresh))
  for (k in seq_len(n_thresh)) {
    # Column-major recycling adds each draw's k-th intercept across all obs.
    eta_k <- base_eta + intercepts[, k]
    if (partial) {
      eta_k <- eta_k + threshold_scale[k] * threshold_eta
    }
    cum_probs[, , k] <- stats::plogis(eta_k)
  }

  out <- array(0, dim = c(ndraws, n_obs, n_states))
  out[, , 1L] <- 1 - cum_probs[, , 1L]
  if (n_thresh > 1L) {
    for (s in 2:n_thresh) {
      out[, , s] <- cum_probs[, , s - 1L] - cum_probs[, , s]
    }
  }
  out[, , n_states] <- cum_probs[, , n_thresh]

  raw_out <- out
  crossed_cell <- !is.na(out) & out < -tol
  crossed_row <- matrix(FALSE, nrow = ndraws, ncol = n_obs)
  for (s in seq_len(n_states)) {
    crossed_row <- crossed_row | crossed_cell[, , s]
  }

  rounding <- !is.na(out) & out < 0 & out >= -tol
  out[rounding] <- 0

  totals <- matrix(0, nrow = ndraws, ncol = n_obs)
  for (s in seq_len(n_states)) {
    totals <- totals + out[, , s]
  }

  non_crossed <- !crossed_row
  invalid <- non_crossed & !is.na(totals) & (!is.finite(totals) | totals <= 0)
  if (any(invalid)) {
    mostr_abort("BLRM prediction produced invalid probability mass.")
  }

  rescale <- non_crossed & is.finite(totals) & totals > 0
  has_crossed <- any(crossed_row)
  for (s in seq_len(n_states)) {
    slice <- matrix(out[, , s], nrow = ndraws, ncol = n_obs)
    slice[rescale] <- slice[rescale] / totals[rescale]
    if (has_crossed) {
      raw_slice <- matrix(raw_out[, , s], nrow = ndraws, ncol = n_obs)
      slice[crossed_row] <- raw_slice[crossed_row]
    }
    out[, , s] <- slice
  }

  out
}

# Pure-R `blrm` transition probability prediction (calls zero C++ kernels).
# Mirrors `predict_blrm_response_markov()` in `R/engine-blrm.R` while routing
# cumulative-logit conversion through `blrm_probabilities_pure_r()`.
predict_blrm_response_pure_r <- function(
  object,
  newdata,
  include_re = FALSE,
  id_var = NULL,
  draw_indices = NULL,
  gamma_draws = NULL,
  prediction_cache = NULL,
  cppo_env = parent.frame()
) {
  id_var_resolved <- id_var %||% markov_model_id_var(object)
  object <- unwrap_blrm_fit(object)
  if (is.null(draw_indices)) {
    draw_indices <- seq_len(nrow(object$draws))
  }
  cache_index <- NULL
  if (!is.null(prediction_cache)) {
    prediction_cache$cursor <- prediction_cache$cursor + 1L
    cache_index <- prediction_cache$cursor
  }
  X <- if (
    !is.null(cache_index) && length(prediction_cache$X) >= cache_index
  ) {
    prediction_cache$X[[cache_index]]
  } else {
    value <- blrm_design_matrix(object, newdata = newdata, second = FALSE)
    if (!is.null(cache_index)) {
      prediction_cache$X[[cache_index]] <- value
    }
    value
  }

  draws <- object$draws[draw_indices, , drop = FALSE]
  ndraws <- nrow(draws)
  ns <- object$non.slopes
  cn <- colnames(draws)
  tauinfo <- object$tauInfo
  tau_names <- if (!is.null(tauinfo) && length(tauinfo$name) > 0L) {
    tauinfo$name
  } else {
    character()
  }

  intercept_draws <- draws[, seq_len(ns), drop = FALSE]
  beta_names <- setdiff(cn, c(cn[seq_len(ns)], tau_names))
  if (length(beta_names) == 0L) {
    xb <- matrix(0, nrow = ndraws, ncol = nrow(newdata))
  } else {
    beta_draws <- draws[, beta_names, drop = FALSE]
    missing_beta <- setdiff(beta_names, colnames(X))
    if (length(missing_beta) > 0L) {
      mostr_abort(
        "Could not match `blrm` posterior coefficients to prediction ",
        "design columns. Missing columns: ",
        paste(utils::head(missing_beta, 10), collapse = ", "),
        if (length(missing_beta) > 10L) " ..." else "",
        "."
      )
    }
    X <- X[, beta_names, drop = FALSE]
    xb <- tcrossprod(beta_draws, X)
  }

  pppo <- object$pppo %||% 0L
  has_npo <- pppo > 0
  if (has_npo) {
    cppo <- resolve_blrm_cppo(object$cppo, envir = cppo_env)
    Z <- if (
      !is.null(cache_index) && length(prediction_cache$Z) >= cache_index
    ) {
      prediction_cache$Z[[cache_index]]
    } else {
      value <- blrm_design_matrix(object, newdata = newdata, second = TRUE)
      if (!is.null(cache_index)) {
        prediction_cache$Z[[cache_index]] <- value
      }
      value
    }
    tau_draws <- draws[, tau_names, drop = FALSE]
    zt <- tcrossprod(tau_draws, Z)
    cppos <- blrm_cppo_scores(cppo, object$ylevels)
  }

  u_draws <- matrix(0, nrow = ndraws, ncol = nrow(newdata))
  if (include_re) {
    id_var <- markov_require_id_var(object, id_var_resolved)
    u_draws <- blrm_random_effect_matrix(
      object,
      newdata,
      id_var,
      draw_indices,
      gamma_draws = gamma_draws
    )
  }

  ynam <- if (!is.null(object$yname)) {
    paste(object$yname, object$ylevels, sep = "=")
  } else {
    as_state_labels(object$ylevels)
  }
  base_eta <- xb + u_draws
  out <- blrm_probabilities_pure_r(
    base_eta,
    intercept_draws,
    threshold_eta = if (has_npo) zt else numeric(),
    threshold_scale = if (has_npo) cppos else numeric()
  )
  dimnames(out) <- list(draw_indices, rownames(newdata), ynam)
  out
}

# Clip negative rounding artifacts in [-crossed_threshold_tolerance, 0) to zero
# and rescale affected rows to unit mass, matching the compiled kernels.
# Real crossed cut-points (< -tolerance) are rejected earlier by
# `check_crossed_thresholds()`.
clip_rounding_negatives <- function(probs) {
  tol <- mostr_const("crossed_threshold_tolerance")
  rounding <- !is.na(probs) & probs < 0 & probs >= -tol
  if (!any(rounding)) {
    return(probs)
  }
  probs[rounding] <- 0
  dims <- dim(probs)
  if (length(dims) == 2L) {
    totals <- rowSums(probs, na.rm = TRUE)
    valid <- is.finite(totals) & totals > 0
    probs[valid, ] <- probs[valid, , drop = FALSE] / totals[valid]
    return(probs)
  }
  if (length(dims) == 3L) {
    totals <- matrix(0, nrow = dims[1L], ncol = dims[2L])
    for (s in seq_len(dims[3L])) {
      totals <- totals + probs[, , s]
    }
    valid <- is.finite(totals) & totals > 0
    for (s in seq_len(dims[3L])) {
      slice <- matrix(probs[, , s], nrow = dims[1L], ncol = dims[2L])
      slice[valid] <- slice[valid] / totals[valid]
      probs[, , s] <- slice
    }
  }
  probs
}

# Pure-R first-order Markov transition update for 3D draw arrays
# `[draws, participants, states]`.
markov_update_draws_pure_r <- function(
  previous,
  trans_probs,
  non_absorb_idx,
  absorb_idx
) {
  dims <- dim(previous)
  nd <- dims[1L]
  n_pat <- dims[2L]
  n_states <- dims[3L]
  p_current <- array(0, dim = c(nd, n_pat, n_states))

  for (i in seq_along(non_absorb_idx)) {
    origin <- non_absorb_idx[i]
    row_indices <- (i - 1L) * n_pat + seq_len(n_pat)
    # Column-major recycling multiplies [nd, n_pat, n_states] by the
    # [nd * n_pat] origin weights identically across all target states.
    prob_prev <- as.numeric(previous[, , origin, drop = FALSE])
    p_current <- p_current +
      trans_probs[, row_indices, , drop = FALSE] * prob_prev
  }

  for (a_state in absorb_idx) {
    p_current[, , a_state] <- p_current[, , a_state, drop = FALSE] +
      previous[, , a_state, drop = FALSE]
  }

  p_current
}

# Pure-R second-order Markov transition update for 3D frequentist joint state
# arrays `[participants, older_state, current_state]`.
markov_update_second_order_pure_r <- function(
  previous,
  transition,
  older,
  current,
  absorb
) {
  dims <- dim(previous)
  n_pat <- dims[1L]
  n_states <- dims[2L]
  out <- array(0, dim = dims)

  for (pair_pos in seq_along(older)) {
    h <- older[pair_pos]
    j <- current[pair_pos]
    rows <- (pair_pos - 1L) * n_pat + seq_len(n_pat)
    prob_prev <- previous[, h, j]
    contrib <- transition[rows, , drop = FALSE] * prob_prev
    out[, j, ] <- matrix(out[, j, ], nrow = n_pat, ncol = n_states) + contrib
  }

  for (a_state in absorb) {
    carry <- matrix(previous[, , a_state], nrow = n_pat, ncol = n_states)
    out[, a_state, a_state] <- out[, a_state, a_state] + rowSums(carry)
  }

  out
}

# The number of cut-points (threshold coefficients) of a fitted model, or NULL
# when the object does not record it. A `vglm` fit has one row per cut-point
# in each constraint matrix (as in `model_gamma_matrix()`); `orm` and `blrm`
# fits store their number of intercepts, one per cut-point, in `non.slopes`.
# A `blrm` partial proportional odds fit adds `tau` coefficients, not
# intercepts, so `non.slopes` still counts its cut-points.
fitted_threshold_count <- function(model) {
  fit <- sops_model_fit(model)
  if (inherits(fit, "vglm")) {
    constraint_list <- tryCatch(VGAM::constraints(fit), error = function(e) {
      NULL
    })
    if (length(constraint_list) == 0L) {
      return(NULL)
    }
    return(nrow(constraint_list[[1L]]))
  }
  if (inherits(fit, c("orm", "blrm"))) {
    count <- fit$non.slopes
    if (length(count) == 1L && is.numeric(count) && !is.na(count)) {
      return(as.integer(count))
    }
  }
  NULL
}

check_no_na_values <- function(probs, context) {
  if (!anyNA(probs)) {
    return(invisible(NULL))
  }

  mostr_abort(
    "Model prediction returned missing transition probabilities during ",
    context,
    ". This often happens when the SOP recursion asks for transitions from ",
    "a state level that is not represented in the fitted transition model. ",
    "If that level is absorbing, name it in `mostm(absorb = )` and refit; ",
    "otherwise check that ",
    "the states and factor levels in `data` are those of the fitted model."
  )
}

soprob_markov_second_order_run <- function(
  P,
  object,
  data,
  prd,
  nd,
  times,
  ylevel_names,
  absorb_names,
  settings,
  time_info,
  n_draws_total = NULL,
  pure_r = FALSE
) {
  p_var <- settings$p_var
  p2_var <- settings$p2_var
  n_pat <- nrow(data)
  n_times <- length(times)
  n_states <- length(ylevel_names)
  state_partition <- partition_absorbing_states(ylevel_names, absorb_names)
  absorb_idx <- state_partition$absorb_idx
  non_absorb_idx <- state_partition$non_absorb_idx
  # SOP calls refuse starting rows in an absorbing state before predicting
  # (`stop_absorbing_start()`), so every participant's first visit is predicted
  # from a non-absorbing history.
  prev_idx <- match_state_indices(data[[p_var]], ylevel_names, p_var)

  if (nd == 0L) {
    joint_prev <- array(
      0,
      dim = c(n_pat, n_states, n_states),
      dimnames = list(rownames(data), ylevel_names, ylevel_names)
    )
    for (i in seq_len(n_pat)) {
      joint_prev[i, prev_idx[i], ] <- P[i, 1, ]
    }
  } else {
    joint_prev <- array(
      0,
      dim = c(nd, n_pat, n_states, n_states),
      dimnames = list(
        dimnames(P)[[1]],
        rownames(data),
        ylevel_names,
        ylevel_names
      )
    )
    for (i in seq_len(n_pat)) {
      joint_prev[, i, prev_idx[i], ] <- P[, i, 1, ]
    }
  }

  if (n_times < 2L) {
    return(P)
  }

  pair_grid <- expand.grid(
    h = seq_len(n_states),
    j = seq_len(n_states),
    KEEP.OUT.ATTRS = FALSE
  )
  n_pairs <- nrow(pair_grid)
  predictable_pair <- pair_grid$h %in%
    non_absorb_idx &
    pair_grid$j %in% non_absorb_idx
  # Pairs per chunk count only the transition probabilities (3 arrays of draws x
  # profiles x states), not each pair's expanded data and design, so peak use is
  # about 6x the budget. Nov 2026, 100k profiles and 6 states: 1 pair per chunk
  # took 26 s and 0.43 GB, 18 pairs (the 256 MiB default until then) 29 s and
  # 1.6 GB, all pairs 31 s and 2.2 GB. Smaller chunks cost no time, so the
  # default is 32 MiB (2 pairs there). See dev/decisions.md.
  budget <- mostr_option("second_order_working_bytes")
  draw_factor <- max(1L, nd)
  bytes_per_pair <- max(1, draw_factor * n_pat * n_states * 8 * 3)
  pair_chunk_size <- max(1L, min(n_pairs, floor(budget / bytes_per_pair)))

  for (it in 2:n_times) {
    data_time <- assign_sop_visit(
      data,
      settings = settings,
      times = times,
      index = it,
      time_info = time_info
    )

    if (nd == 0L) {
      active <- which(
        predictable_pair &
          vapply(
            seq_len(n_pairs),
            function(pair_i) {
              any(joint_prev[, pair_grid$h[pair_i], pair_grid$j[pair_i]] != 0)
            },
            logical(1)
          )
      )
      chunks <- split(active, ceiling(seq_along(active) / pair_chunk_size))
      joint_current <- array(0, dim = c(n_pat, n_states, n_states))
      for (chunk in chunks) {
        edata <- data_time[
          rep(seq_len(n_pat), times = length(chunk)),
          ,
          drop = FALSE
        ]
        edata[[p2_var]] <- make_previous_state_column(
          states = ylevel_names[pair_grid$h[chunk]],
          prototype = data[[p2_var]],
          n = n_pat,
          p_var = p2_var
        )
        edata[[p_var]] <- make_previous_state_column(
          states = ylevel_names[pair_grid$j[chunk]],
          prototype = data[[p_var]],
          n = n_pat,
          p_var = p_var
        )
        trans_probs <- prd(object, edata)
        check_no_na_values(
          trans_probs,
          paste0("second-order SOP time point ", it)
        )
        check_crossed_thresholds(trans_probs, n_pat, times[it])
        if (isTRUE(pure_r)) {
          trans_probs <- clip_rounding_negatives(trans_probs)
          contribution <- markov_update_second_order_pure_r(
            joint_prev,
            trans_probs,
            pair_grid$h[chunk],
            pair_grid$j[chunk],
            integer()
          )
        } else {
          contribution <- markov_update_second_order_native(
            joint_prev,
            trans_probs,
            pair_grid$h[chunk],
            pair_grid$j[chunk],
            integer()
          )
        }
        joint_current <- joint_current + contribution
      }
      if (length(absorb_idx) > 0L) {
        absorb_contribution <- if (isTRUE(pure_r)) {
          markov_update_second_order_pure_r(
            joint_prev,
            matrix(numeric(), nrow = 0L, ncol = n_states),
            integer(),
            integer(),
            absorb_idx
          )
        } else {
          markov_update_second_order_native(
            joint_prev,
            matrix(numeric(), nrow = 0L, ncol = n_states),
            integer(),
            integer(),
            absorb_idx
          )
        }
        joint_current <- joint_current + absorb_contribution
      }
      P[, it, ] <- apply(joint_current, c(1, 3), sum)
      joint_prev <- joint_current
    } else {
      joint_current <- array(0, dim = c(nd, n_pat, n_states, n_states))
      for (pair_i in which(pair_grid$j %in% absorb_idx)) {
        h <- pair_grid$h[pair_i]
        j <- pair_grid$j[pair_i]
        if (any(joint_prev[, , h, j] != 0)) {
          joint_current[, , j, j] <- matrix(
            joint_current[, , j, j],
            nrow = nd,
            ncol = n_pat
          ) +
            matrix(joint_prev[, , h, j], nrow = nd, ncol = n_pat)
        }
      }
      active <- which(
        predictable_pair &
          vapply(
            seq_len(n_pairs),
            function(pair_i) {
              any(
                joint_prev[, , pair_grid$h[pair_i], pair_grid$j[pair_i]] != 0
              )
            },
            logical(1)
          )
      )
      chunks <- split(active, ceiling(seq_along(active) / pair_chunk_size))
      for (chunk in chunks) {
        edata <- data_time[
          rep(seq_len(n_pat), times = length(chunk)),
          ,
          drop = FALSE
        ]
        edata[[p2_var]] <- make_previous_state_column(
          states = ylevel_names[pair_grid$h[chunk]],
          prototype = data[[p2_var]],
          n = n_pat,
          p_var = p2_var
        )
        edata[[p_var]] <- make_previous_state_column(
          states = ylevel_names[pair_grid$j[chunk]],
          prototype = data[[p_var]],
          n = n_pat,
          p_var = p_var
        )
        trans_probs <- prd(object, edata)
        check_no_na_values(
          trans_probs,
          paste0("second-order SOP time point ", it)
        )
        check_crossed_thresholds(
          trans_probs,
          n_pat,
          times[it],
          n_draws = n_draws_total,
          partial = length(chunks) > 1L
        )
        if (isTRUE(pure_r)) {
          trans_probs <- clip_rounding_negatives(trans_probs)
        }
        for (chunk_pos in seq_along(chunk)) {
          pair_i <- chunk[chunk_pos]
          h <- pair_grid$h[pair_i]
          j <- pair_grid$j[pair_i]
          rows <- (chunk_pos - 1L) * n_pat + seq_len(n_pat)
          prob_prev <- matrix(joint_prev[, , h, j], nrow = nd, ncol = n_pat)
          transition <- trans_probs[, rows, , drop = FALSE]
          for (l in seq_len(n_states)) {
            joint_current[, , j, l] <- matrix(
              joint_current[, , j, l],
              nrow = nd,
              ncol = n_pat
            ) +
              matrix(transition[, , l], nrow = nd, ncol = n_pat) * prob_prev
          }
        }
      }
      P[, , it, ] <- apply(joint_current, c(1, 2, 4), sum)
      joint_prev <- joint_current
    }
  }

  P
}
