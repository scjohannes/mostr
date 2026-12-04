# SOP Markov recursion engines.

#' Calculate State Occupancy Probabilities for Markov Models
#'
#' Estimates state occupancy probabilities over time by iterating a transition
#' matrix derived from a model fitted by `mostm()`.
#' Time terms of the formula, such as splines of time, are evaluated from the
#' time column at each visit.
#'
#' @param model A model fitted by `mostm()`: an `orm` fit, a `blrm` fit, or
#'   the `robcov_vglm` object of the vglm engine (or the `vglm` fit inside it).
#' @param newdata A data frame containing the baseline covariates for the prediction.
#'   Rows represent unique patients. Columns must contain baseline covariates and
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
#'   visit; and `id_var`, the patient ID column.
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
#' Let \eqn{i = 1,\ldots,n} index patients and \eqn{t = 1,\ldots,d} index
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
#' Predictions are batched over all patients and non-absorbing previous states.
#' With \eqn{K} total states, the first-order expansion has
#' \eqn{n(K - |\mathcal{A}|)} rows. Each previous state contributes a block
#' of \eqn{n} rows, one per patient.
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
#'   \item **Frequentist fit:** An array of dimension \code{[n_patients x n_times x n_states]}.
#'   \item **Bayesian fit:** An array of dimension \code{[n_draws x n_patients x n_times x n_states]}.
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
  object <- model
  data <- newdata
  y_levels <- settings$y_levels
  p_var <- settings$p_var
  p2_var <- settings$p2_var
  # --- 1. Initial Checks & Setup ---
  # the dots originally come from helper which have extracted draws etc from bayesian fits
  # called in sops() and avg_sops()
  dots <- list(...)
  #? we can probably whitelist earlier and throw warning earlier?
  unknown_dots <- setdiff(
    names(dots),
    c(".draw_indices", ".gamma_draws", ".prediction_cache", ".n_draws_total") # this is the white-list
  )
  if (length(unknown_dots) > 0) {
    mostr_abort("Unused arguments: ", paste(unknown_dots, collapse = ", "))
  }
  draw_indices_arg <- dots$.draw_indices
  gamma_draws_arg <- dots$.gamma_draws
  # A caller that predicts posterior draws in chunks passes the call's number
  # of draws, which the crossed cut-point error reports.
  n_draws_total <- dots$.n_draws_total

  # Johannes: The prediction cache stores design matrices across batches of Bayesian posterior draws because
  # different chunks process the same patient rows and visit schedules. This allows the engine to
  # reuse previously built matrices rather than building them repeatedly.
  #* where does it come from? Initialized in sops and avg_sops() through sops_impl which calls sops_blrm() for example
  #* sops() -> sops_impl() -> sops_blrm() -> predict_markov_sops() -> soprob_markov_engine()

  prediction_cache_arg <- if (is.null(p2_var)) dots$.prediction_cache else NULL

  ftype <- if (inherits(object, "blrm")) {
    "rmsb"
  } else if (inherits(object, "robcov_vglm")) {
    "robcov" #! slighty stange name for robust vglm (orm is also robust)
  } else if (inherits(object, "orm")) {
    "rms"
  } else {
    "vglm"
  }

  # The fit's cut-points must match `y_levels`, as on the compiled path
  # (`markov_msm_build()`): with fewer fitted states than `y_levels`, the
  # probabilities of the first visit would be recycled across the states and
  # sum to more than 1, with no error.
  threshold_count <- fitted_threshold_count(object)
  if (!is.null(threshold_count)) {
    validate_sop_state_count(threshold_count, y_levels) #* checks that number of categories is intercepts + 1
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
  times <- time_res$times # vector to iterate over
  time_info <- time_res$time_info # three element list (is_factor, levels, ordered)

  draw_indices <- NULL
  if (ftype == "rmsb") {
    draw_indices <- draw_indices_arg %||% # with no specific draws supplied sample posterior draws on the fly.
      select_posterior_draws(object, n_draws, seed)
  }

  # Define prediction function
  prd <- switch(
    ftype,
    rms = function(obj, d) predict_orm_response_markov(obj, d),
    vglm = function(obj, d) predict_vglm_response_markov(obj, d),
    rmsb = function(obj, d) {
      predict_blrm_response_markov(
        obj,
        d,
        include_re = include_re,
        id_var = settings$id_var,
        draw_indices = draw_indices,
        gamma_draws = gamma_draws_arg,
        prediction_cache = prediction_cache_arg
      )
    },
    robcov = function(obj, d) predict_vglm_response_markov(obj$vglm_fit, d)
  )

  # Prepare dimensions
  n_pat <- nrow(data)
  n_times <- length(times)
  ylevel_names <- as_state_labels(y_levels)
  absorb_names <- as_state_labels(settings$absorb)
  n_states <- length(ylevel_names)
  absorb_idx <- which(ylevel_names %in% absorb_names)
  non_absorb_idx <- setdiff(seq_len(n_states), absorb_idx)
  yna <- ylevel_names[non_absorb_idx] # Non-absorbing states
  n_yna <- length(yna)

  # Check Bayesian draws
  nd <- if (ftype == "rmsb" && length(object$draws)) length(draw_indices) else 0

  # Initialize Output Array
  # Structure: [Patients, Time, States]
  if (nd == 0) {
    P <- array(
      0,
      dim = c(n_pat, n_times, n_states),
      dimnames = list(rownames(data), times, ylevel_names)
    )
  } else {
    P <- array(
      0,
      dim = c(nd, n_pat, n_times, n_states),
      dimnames = list(draw_indices, rownames(data), times, ylevel_names)
    )
  }

  # --- 2. Time 1 Initialization (Start) ---
  # Update time variables for T1
  # Johannes: sets every row to times[index]
  # if is_factor --> wraps that values as a factor with the models exact levels and ordered flag,
  # otherwise assigns times[index] directly
  #* one row per patient with times and gap set to the baseline value
  data <- assign_sop_visit(
    data,
    settings = settings, # contains time_var
    times = times,
    index = 1L,
    time_info = time_info # info about factor
  )

  # Predict probabilities at T1
  p_t1 <- prd(object, data) # Returns [n_pat x n_states] or [nd x n_pat x n_states]
  check_transition_probabilities(p_t1, "the first SOP time point") # just checks for NAs
  check_crossed_thresholds(p_t1, n_pat, times[1L], n_draws = n_draws_total)

  if (nd == 0) {
    P[, 1, ] <- p_t1
  } else {
    P[,, 1, ] <- p_t1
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
      n_draws_total = n_draws_total
    ))
  }

  if (n_times < 2) {
    return(P)
  }

  # --- 3. Prepare Expansion Data for Transitions ---
  # We create a long dataframe where every patient is repeated for every possible PREVIOUS state.
  # Order: Patient 1 (State A), Patient 2 (State A)... Patient 1 (State B)...
  # This ordering is crucial for the vectorized update logic later.
  #* stacks patients K times, where K is the number of levels of our y
  edata_base <- data[rep(1:n_pat, times = n_yna), , drop = FALSE]

  # Assign the previous state variable
  # We repeat each state n_pat times

  edata_base[[p_var]] <- make_previous_state_column(
    states = yna,
    prototype = data[[p_var]],
    n = n_pat,
    p_var = p_var
  )

  # --- 4. Iterate Through Time (Vectorized over Patients) ---
  for (it in 2:n_times) {
    edata_base <- assign_sop_visit(
      edata_base,
      settings = settings,
      times = times,
      index = it,
      time_info = time_info
    )

    # Get Transition Probabilities
    # This returns matrix: [ (n_pat * n_yna) x n_states ]
    # Rows 1:N are transitions from State 1, Rows N+1:2N from State 2, etc.
    trans_probs <- prd(object, edata_base)
    check_transition_probabilities(trans_probs, paste0("SOP time point ", it))
    check_crossed_thresholds(
      trans_probs,
      n_pat,
      times[it],
      n_draws = n_draws_total
    )

    # --- 5. The Update Step (Markov) ---
    # S_it(l) sums S_i,t-1(k) * T_it(l | k) over previous states k.

    if (nd == 0) {
      # Initialize current time probabilities with 0
      p_current <- matrix(0, nrow = n_pat, ncol = n_states)
      colnames(p_current) <- ylevel_names

      # Add contribution from Non-Absorbing Previous States
      for (i in seq_along(yna)) {
        prev_state_name <- yna[i]

        # Extract prob of being in this previous state for all patients
        # Vector of length n_pat
        prob_prev <- P[, it - 1, prev_state_name]

        # Extract transition probs GIVEN this previous state
        # Rows correspond to the block for this state in edata_base
        row_indices <- ((i - 1) * n_pat + 1):(i * n_pat)
        probs_transition <- trans_probs[row_indices, ]

        # Weighted sum: multiply column-wise by the probability of being in prev state
        p_current <- p_current + (probs_transition * prob_prev)
      }

      # Add contribution from Absorbing States (if any)
      # Absorbing states transition to themselves with Prob 1
      if (length(absorb_idx) > 0) {
        for (a_state in absorb_idx) {
          # If you were in absorb state at t-1, you are in absorb state at t
          p_current[, a_state] <- p_current[, a_state] + P[, it - 1, a_state]
        }
      }

      P[, it, ] <- p_current
    } else {
      # trans_probs is [draw x (patient * previous state) x state].
      previous <- P[,, it - 1, , drop = FALSE]
      previous <- array(previous, dim = c(nd, n_pat, n_states))
      p_current <- markov_update_draws_native(
        previous,
        trans_probs,
        non_absorb_idx,
        absorb_idx
      )
      P[,, it, ] <- p_current
    }
  }

  return(P)
}

# The number of cut-points (threshold coefficients) of a fitted model, or NULL
# when the object does not record it. A `vglm` fit has one row per cut-point
# in each constraint matrix (as in `get_effective_coefs()`); `orm` and `blrm`
# fits store their number of intercepts, one per cut-point, in `non.slopes`.
# A `blrm` partial proportional odds fit adds `tau` coefficients, not
# intercepts, so `non.slopes` still counts its cut-points.
fitted_threshold_count <- function(model) {
  if (inherits(model, "robcov_vglm")) {
    model <- model$vglm_fit
  }
  if (inherits(model, "vglm")) {
    constraint_list <- tryCatch(VGAM::constraints(model), error = function(e) {
      NULL
    })
    if (length(constraint_list) == 0L) {
      #* empty constraint list --> can't verify how many intercepts. Genuine vglm fit always hast at least one matrix there
      return(NULL)
    }
    return(nrow(constraint_list[[1L]]))
  }
  if (inherits(model, c("orm", "blrm"))) {
    count <- model$non.slopes
    if (length(count) == 1L && is.numeric(count) && !is.na(count)) {
      return(as.integer(count))
    }
  }
  NULL
}

match_state_indices <- function(values, ylevel_names, varname) {
  idx <- match(as.character(values), ylevel_names)
  if (anyNA(idx)) {
    bad <- unique(as.character(values[is.na(idx)]))
    mostr_abort(
      "Values in `",
      varname,
      "` are not states of the fitted model: ",
      paste(utils::head(bad, 5), collapse = ", "),
      if (length(bad) > 5) " ..." else ""
    )
  }
  idx
}

check_transition_probabilities <- function(probs, context) {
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
  n_draws_total = NULL
) {
  p_var <- settings$p_var
  p2_var <- settings$p2_var
  n_pat <- nrow(data)
  n_times <- length(times)
  n_states <- length(ylevel_names)
  absorb_idx <- which(ylevel_names %in% absorb_names)
  non_absorb_idx <- setdiff(seq_len(n_states), absorb_idx)
  # SOP calls refuse starting rows in an absorbing state before predicting
  # (`stop_absorbing_start()`), so every patient's first visit is predicted
  # from a non-absorbing history.
  prev_idx <- match_state_indices(data[[p_var]], ylevel_names, p_var)

  if (nd == 0) {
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

  if (n_times < 2) {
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
  budget <- getOption("mostr.second_order_working_bytes", 32 * 1024^2)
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

    if (nd == 0) {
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
        check_transition_probabilities(
          trans_probs,
          paste0("second-order SOP time point ", it)
        )
        check_crossed_thresholds(trans_probs, n_pat, times[it])
        contribution <- markov_update_second_order_native(
          joint_prev,
          trans_probs,
          pair_grid$h[chunk],
          pair_grid$j[chunk],
          integer()
        )
        joint_current <- joint_current + contribution
      }
      if (length(absorb_idx) > 0L) {
        joint_current <- joint_current +
          markov_update_second_order_native(
            joint_prev,
            matrix(numeric(), nrow = 0L, ncol = n_states),
            integer(),
            integer(),
            absorb_idx
          )
      }
      P[, it, ] <- apply(joint_current, c(1, 3), sum)
      joint_prev <- joint_current
    } else {
      joint_current <- array(0, dim = c(nd, n_pat, n_states, n_states))
      for (pair_i in which(pair_grid$j %in% absorb_idx)) {
        h <- pair_grid$h[pair_i]
        j <- pair_grid$j[pair_i]
        if (any(joint_prev[,, h, j] != 0)) {
          joint_current[,, j, j] <- joint_current[,, j, j] +
            joint_prev[,, h, j]
        }
      }
      active <- which(
        predictable_pair &
          vapply(
            seq_len(n_pairs),
            function(pair_i) {
              any(joint_prev[,, pair_grid$h[pair_i], pair_grid$j[pair_i]] != 0)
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
        check_transition_probabilities(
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
        for (chunk_pos in seq_along(chunk)) {
          pair_i <- chunk[chunk_pos]
          h <- pair_grid$h[pair_i]
          j <- pair_grid$j[pair_i]
          rows <- (chunk_pos - 1L) * n_pat + seq_len(n_pat)
          prob_prev <- joint_prev[,, h, j]
          transition <- trans_probs[, rows, , drop = FALSE]
          for (l in seq_len(n_states)) {
            joint_current[,, j, l] <- joint_current[,, j, l] +
              transition[,, l] * prob_prev
          }
        }
      }
      P[,, it, ] <- apply(joint_current, c(1, 2, 4), sum)
      joint_prev <- joint_current
    }
  }

  P
}
