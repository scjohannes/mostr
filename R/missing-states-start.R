# Unknown starting states (`start_states` and `start_formula` in `mostm()`):
# validation, zero-`rms` auto-REML starting-state weights, batched C++ updated
# prediction weights v_ij(theta), and zero-expansion / fallback prediction
# helpers.

# Validate `start_states` and `start_formula` against the data, model settings
# and engine. Returns NULL when `start_states` is NULL, else a validated list
# with `labels` (model state labels), `start_labels` (allowed starting state
# labels in model order), `start_pos` (their 1-based positions), `formula`
# (`start_formula`), `has_covariates`, and `vars` (covariate names).
validate_mostm_start_states <- function(
  start_states,
  start_formula,
  start_formula_supplied,
  engine,
  missing_states,
  ranges,
  data,
  fitted_rows,
  absorb,
  id_var,
  time_var,
  p_var,
  coefficients_only = FALSE
) {
  if (is.null(start_states)) {
    if (isTRUE(start_formula_supplied)) {
      if (!engine %in% c("mostr", "bmostr")) {
        mostr_abort(
          "`start_formula` is available only for `engine = \"mostr\"` and ",
          "`engine = \"bmostr\"`, not `engine = \"",
          engine,
          "\"`."
        )
      }
      mostr_abort(
        "`start_formula` can only be used together with `start_states`."
      )
    }
    return(NULL)
  }

  if (!engine %in% c("mostr", "bmostr")) {
    mostr_abort(
      "`start_states` is available only for `engine = \"mostr\"` and ",
      "`engine = \"bmostr\"`, not `engine = \"",
      engine,
      "\"`."
    )
  }
  if (identical(missing_states, "drop")) {
    mostr_abort(
      "`start_states` can't be combined with `missing_states = \"drop\"`: ",
      "dropping missing values discards every row with a missing previous ",
      "state. Use `missing_states = \"average\"` (the default)."
    )
  }
  if (is.null(ranges) || !length(ranges$labels)) {
    mostr_abort(
      "`start_states` needs a readable response with at least two states."
    )
  }

  labels <- ranges$labels
  start_labels <- as_state_labels(start_states)
  if (
    !length(start_labels) ||
      anyNA(start_labels) ||
      any(!nzchar(start_labels))
  ) {
    mostr_abort(
      "`start_states` must be a non-empty vector of state labels with no ",
      "missing values."
    )
  }
  start_labels <- unique(start_labels)

  # Bootstrap refits reuse the fit's `start_states`; a resample can drop a rare
  # state from the response, so absent states are dropped from `start_states`
  # during coefficient-only refits (just as `absorb` drops absent states).
  if (coefficients_only) {
    start_labels <- intersect(start_labels, labels)
  } else {
    unknown <- setdiff(start_labels, labels)
    if (length(unknown)) {
      mostr_abort(
        "`start_states` names ",
        paste(unknown, collapse = ", "),
        if (length(unknown) == 1L) ", which is not a state" else ", which are not states",
        " of the response (the states are ",
        paste(labels, collapse = ", "),
        ")."
      )
    }
  }
  # Keep model state order.
  start_pos <- sort(match(start_labels, labels))
  start_labels <- labels[start_pos]

  absorb_labels <- as_state_labels(absorb)
  bad_absorb <- intersect(start_labels, absorb_labels)
  if (length(bad_absorb)) {
    mostr_abort(
      "`start_states` cannot include an absorbing state (",
      paste(bad_absorb, collapse = ", "),
      "): a patient cannot start in a state they can never leave."
    )
  }

  # Validate `start_formula`.
  if (!inherits(start_formula, "formula") || length(start_formula) != 2L) {
    mostr_abort(
      "`start_formula` must be a one-sided formula, such as `~ 1` or ",
      "`~ age + site`."
    )
  }
  if (terms_has_offset(stats::terms(start_formula, specials = "offset"))) {
    mostr_abort("Offsets are not supported in `start_formula`.")
  }
  mostm_check_random_effects(start_formula, engine = "mostr")
  mostm_check_strata(start_formula, engine = "mostr")
  mostm_check_smooth_and_nonpo(start_formula, non_po = NULL, engine = "mostr")

  vars <- all.vars(start_formula)
  missing_cols <- setdiff(vars, names(data))
  if (length(missing_cols)) {
    mostr_abort(
      "Variable",
      if (length(missing_cols) > 1L) "s " else " ",
      paste0("`", missing_cols, "`", collapse = ", "),
      " in `start_formula` ",
      if (length(missing_cols) > 1L) "are" else "is",
      " not in `data`."
    )
  }

  # Check recorded starting states and `start_formula` covariates on the
  # patients' rows in `fitted_rows`, ordered by time within patient as in
  # `markov_path_layout()`.
  sub_data <- data[fitted_rows, , drop = FALSE]
  first_info <- markov_patient_first_rows(sub_data, id_var, time_var)
  first_prev <- sub_data[[p_var]][first_info$first_row]
  recorded <- !is.na(first_prev)
  recorded_labels <- as_state_labels(first_prev[recorded])
  outside <- setdiff(unique(recorded_labels), start_labels)
  if (length(outside)) {
    mostr_abort(
      "Recorded starting state",
      if (length(outside) > 1L) "s " else " ",
      paste(outside, collapse = ", "),
      if (length(outside) > 1L) " lie" else " lies",
      " outside `start_states` (",
      paste(start_labels, collapse = ", "),
      "). Include every state patients can start in."
    )
  }

  # Every covariate in `start_formula` must be known on each patient's first
  # row and must not vary within a patient (it precedes the first visit).
  if (length(vars)) {
    first_rows_df <- sub_data[first_info$first_row, vars, drop = FALSE]
    for (v in vars) {
      if (anyNA(first_rows_df[[v]])) {
        bad_ids <- first_info$ids[is.na(first_rows_df[[v]])]
        mostr_abort(
          "The `start_formula` covariate `",
          v,
          "` is missing on the first row of ",
          length(bad_ids),
          if (length(bad_ids) == 1L) " patient" else " patients",
          " (first: `",
          id_var,
          "` = ",
          bad_ids[[1L]],
          "). Starting-state covariates must be known for every patient."
        )
      }
      vals <- sub_data[[v]]
      first_val_per_row <- vals[first_info$first_row][first_info$row_patient]
      differs <- (is.na(vals) != is.na(first_val_per_row)) |
        (!is.na(vals) & as.character(vals) != as.character(first_val_per_row))
      if (any(differs)) {
        bad_ids <- unique(first_info$ids[first_info$row_patient[differs]])
        mostr_abort(
          "The `start_formula` covariate `",
          v,
          "` varies within ",
          length(bad_ids),
          if (length(bad_ids) == 1L) " patient" else " patients",
          " (first: `",
          id_var,
          "` = ",
          bad_ids[[1L]],
          "). `start_formula` may use only baseline covariates known before ",
          "the first visit."
        )
      }
    }
  }

  rw_chk <- mostr_rewrite_s_calls(start_formula[[2L]], prefix = ".__mostr_st_")
  terms_chk <- stats::terms(stats::as.formula(call("~", rw_chk$expr)))
  has_covariates <- length(attr(terms_chk, "term.labels")) > 0L

  list(
    labels = labels,
    start_labels = start_labels,
    start_pos = start_pos,
    formula = start_formula,
    has_covariates = has_covariates,
    vars = vars
  )
}

# Patient-level first rows in time order, matching `markov_path_layout()`.
markov_patient_first_rows <- function(data, id_var, time_var) {
  n <- nrow(data)
  id <- as.character(data[[id_var]])
  time <- data[[time_var]]
  ord <- if (is.numeric(time) || is.factor(time)) {
    order(match(id, unique(id)), time)
  } else {
    order(match(id, unique(id)))
  }
  s_id <- id[ord]
  first_pos <- which(c(TRUE, s_id[-1L] != s_id[-n]))
  ids <- s_id[first_pos]
  list(
    ids = ids,
    first_row = ord[first_pos],
    row_patient = match(id, ids)
  )
}

# Fit the starting-state weight distribution from the patients with a recorded
# starting state (first row per patient in time order within `fitted_rows`).
#
# Zero `rms` dependency:
# - `start_formula = ~ 1`: closed-form Dirichlet(0.5) posterior mean inside
#   `start_states`, 0 outside.
# - `start_formula = ~ covariates` (including `s()`, splines, factors,
#   interactions): case-weighted proportional-odds cumulative-logit model
#   fitted via native C++ REML (`cpp_mostr_nonpo_fit()`), where any `s()` terms
#   get their standard REML smooth penalty blocks and all parametric /
#   unpenalized covariate columns share one SD-standardized REML ridge penalty
#   block (zero penalty on intercepts `alpha_mid` / `delta`).
markov_fit_start_weights <- function(
  spec,
  data,
  fitted_rows,
  id_var,
  time_var,
  p_var,
  prior_weight_column = NULL
) {
  sub_data <- data[fitted_rows, , drop = FALSE]
  labels <- spec$labels
  n_states <- length(labels)
  start_pos <- spec$start_pos
  start_labels <- spec$start_labels

  first_info <- markov_patient_first_rows(sub_data, id_var, time_var)
  first_df <- sub_data[first_info$first_row, , drop = FALSE]
  ids <- first_info$ids
  s0_chr <- as_state_labels(first_df[[p_var]])
  recorded <- !is.na(s0_chr)
  pat_w <- if (!is.null(prior_weight_column)) {
    as.numeric(first_df[[prior_weight_column]])
  } else {
    rep(1, nrow(first_df))
  }

  has_recorded <- recorded & pat_w > 0
  if (!any(has_recorded)) {
    mostr_abort(
      "No patient has a recorded starting state (`",
      p_var,
      "` on their first row) in `start_states` (",
      paste(start_labels, collapse = ", "),
      "), so starting-state weights cannot be estimated."
    )
  }

  miss_idx <- which(!recorded)
  miss_ids <- ids[miss_idx]

  if (!spec$has_covariates) {
    counts <- numeric(n_states)
    for (j in start_pos) {
      counts[j] <- sum(pat_w[recorded & s0_chr == labels[j]]) + 0.5
    }
    w_vec <- stats::setNames(counts / sum(counts), labels)
    model <- list(
      type = "frequency",
      weights = w_vec,
      labels = labels,
      start_states = start_labels
    )
    patient_weights <- if (length(miss_ids)) {
      matrix(
        rep(as.numeric(w_vec), each = length(miss_ids)),
        nrow = length(miss_ids),
        ncol = n_states,
        dimnames = list(miss_ids, labels)
      )
    } else {
      matrix(numeric(0), 0L, n_states, dimnames = list(character(), labels))
    }
  } else {
    rec_df <- first_df[has_recorded, , drop = FALSE]
    w_rec <- if (!is.null(prior_weight_column)) {
      as.double(pat_w[has_recorded])
    } else {
      double()
    }
    if (length(miss_idx)) {
      miss_df <- first_df[miss_idx, , drop = FALSE]
      for (v in spec$vars) {
        if (is.factor(rec_df[[v]]) || is.character(rec_df[[v]])) {
          seen_vals <- unique(as.character(rec_df[[v]]))
          needed_vals <- unique(as.character(miss_df[[v]]))
          unseen <- setdiff(needed_vals, seen_vals)
          if (length(unseen)) {
            mostr_abort(
              "The `start_formula` covariate `",
              v,
              "` has level",
              if (length(unseen) > 1L) "s " else " ",
              paste(unseen, collapse = ", "),
              " only among patients with a missing starting state, so ",
              "starting-state weights cannot be estimated for ",
              if (length(unseen) > 1L) "those levels." else "that level."
            )
          }
        }
      }
    }
    rec_states <- s0_chr[has_recorded]
    obs_levels <- start_labels[start_labels %in% rec_states]
    if (length(obs_levels) < 2L) {
      mostr_abort(
        "The starting-state model (`start_formula`) needs at least two ",
        "different recorded starting states; only state ",
        obs_levels[[1L]],
        " is recorded. Use `start_formula = ~ 1` instead."
      )
    }

    old_contrasts <- options(
      contrasts = c(unordered = "contr.treatment", ordered = "contr.treatment")
    )
    on.exit(options(old_contrasts), add = TRUE)

    rec_df$.markov_start_state <- factor(
      rec_states,
      levels = obs_levels,
      ordered = TRUE
    )
    start_fml <- stats::update(spec$formula, .markov_start_state ~ .)
    eval_env <- environment(spec$formula) %||% parent.frame()
    rec_y <- mostr_recode_y(rec_df$.markov_start_state)
    K_obs <- length(rec_y$ylevels)
    kmid_obs <- rec_y$kmid

    design <- tryCatch(
      mostr_build_nonpo_design(
        formula = start_fml,
        non_po = NULL,
        fit_data = rec_df,
        K = K_obs,
        kmid = kmid_obs,
        eval_env = eval_env
      ),
      error = function(e) {
        mostr_abort(
          "The starting-state model (`start_formula = ",
          deparse1(spec$formula),
          "`) could not be constructed: ",
          conditionMessage(e)
        )
      }
    )

    X_loc <- design$X_loc
    p_loc <- design$p_loc
    S_list <- design$S_list
    sp_init <- design$sp_init
    sp_fixed_mask <- design$sp_fixed_mask

    # Add one shared REML ridge penalty block across all parametric /
    # unpenalized covariate columns standardized by column SD (zero penalty on
    # intercepts `alpha_mid` / `delta`). Any `s()` terms keep their own
    # standard REML smooth penalty blocks.
    if (p_loc > 0L) {
      penalized_idx0 <- unique(unlist(lapply(S_list, function(b) b$idx)))
      unpen_idx0 <- setdiff(seq_len(p_loc), penalized_idx0)
      if (length(unpen_idx0) > 0L) {
        col_sds <- vapply(
          unpen_idx0,
          function(j) {
            s <- stats::sd(X_loc[, j])
            if (!is.finite(s) || s < 1e-8) 1.0 else as.double(s)
          },
          numeric(1)
        )
        S_par <- diag(1 / (col_sds * col_sds), nrow = length(unpen_idx0), ncol = length(unpen_idx0))
        storage.mode(S_par) <- "double"
        S_list[[length(S_list) + 1L]] <- list(
          idx = as.integer(unpen_idx0),
          S = S_par
        )
        sp_init <- c(sp_init, 1.0)
        sp_fixed_mask <- c(sp_fixed_mask, FALSE)
      }
    }

    n_threads_fit <- mostr_resolve_threads(workers = NULL, use_option = TRUE)
    z <- cpp_mostr_nonpo_fit(
      X_loc = X_loc,
      Z_npo = design$Z_npo,
      y = as.integer(rec_y$y_int - 1L),
      K = as.integer(K_obs),
      kmid = as.integer(kmid_obs),
      weights = w_rec,
      pat_id = integer(0),
      term_z_start = design$term_z_start,
      term_z_len = design$term_z_len,
      term_B_list = design$term_B_list,
      S_list = S_list,
      sp_init = as.double(sp_init),
      sp_fixed_mask = as.logical(sp_fixed_mask),
      use_quasi_reml = FALSE,
      theta_init = double(),
      maxit = 60L,
      gtol = 1e-6,
      max_outer = 40L,
      reml_tol = 1e-6,
      compute_vcov = FALSE,
      compute_uncond_vcov = FALSE,
      n_threads = n_threads_fit
    )

    if (isTRUE(z$fail) || any(!is.finite(z$theta))) {
      mostr_abort(
        "The starting-state model (`start_formula = ",
        deparse1(spec$formula),
        "`) did not converge. Simplify `start_formula` or use `~ 1`."
      )
    }

    nonpo_spec <- design
    nonpo_spec$X_loc <- NULL
    nonpo_spec$Z_npo <- NULL

    start_fit <- list(
      formula = start_fml,
      nonpo_spec = nonpo_spec,
      coefficients = as.double(z$theta),
      yunique = rec_y$ylevels,
      sp = as.double(z$sp),
      edf = as.double(sum(z$edf_diag %||% rep(1, length(z$theta))))
    )

    model <- list(
      type = "mostr_reml",
      fit = start_fit,
      formula = spec$formula,
      vars = spec$vars,
      obs_levels = obs_levels,
      labels = labels,
      start_states = start_labels,
      sp = as.double(z$sp),
      effective_df = start_fit$edf
    )
    patient_weights <- if (length(miss_ids)) {
      mat <- markov_predict_start_weights(model, first_df[miss_idx, , drop = FALSE])
      rownames(mat) <- miss_ids
      mat
    } else {
      matrix(numeric(0), 0L, n_states, dimnames = list(character(), labels))
    }
  }

  list(
    start_states = start_labels,
    start_pos = start_pos,
    start_formula = spec$formula,
    model = model,
    patient_weights = patient_weights,
    mixed_plan = NULL
  )
}

# Predict K-column starting-state weight matrix from a stored start-weight
# model (`type = "frequency"` or `type = "mostr_reml"`) for rows of `newdata`.
markov_predict_start_weights <- function(start_model, newdata) {
  labels <- start_model$labels
  n_states <- length(labels)
  n <- nrow(newdata)
  if (!n) {
    return(matrix(numeric(0), 0L, n_states, dimnames = list(NULL, labels)))
  }
  if (identical(start_model$type, "frequency")) {
    out <- matrix(
      rep(as.numeric(start_model$weights), each = n),
      nrow = n,
      ncol = n_states,
      dimnames = list(NULL, labels)
    )
    return(out)
  }
  if (identical(start_model$type, "bmostr_joint")) {
    n_dr <- nrow(start_model$draws_start$pi_start)
    w_dr <- bmostr_predict_start_weights_draws_core(
      start_model = start_model,
      draws_start = start_model$draws_start,
      newdata = newdata,
      draw_indices = seq_len(n_dr)
    )
    S_st <- as.integer(start_model$S_start)
    w_mean_s <- matrix(rowMeans(w_dr), nrow = n, ncol = S_st, byrow = TRUE)
    out <- matrix(0, nrow = n, ncol = n_states, dimnames = list(NULL, labels))
    out[, start_model$start_pos] <- w_mean_s
    return(out)
  }

  missing_cols <- setdiff(start_model$vars, names(newdata))
  if (length(missing_cols)) {
    mostr_abort(
      "Rows with a missing starting state need the covariates of ",
      "`start_formula` (",
      paste0("`", missing_cols, "`", collapse = ", "),
      ") to compute starting-state weights."
    )
  }
  for (v in start_model$vars) {
    if (anyNA(newdata[[v]])) {
      mostr_abort(
        "The `start_formula` covariate `",
        v,
        "` is missing on ",
        sum(is.na(newdata[[v]])),
        " row",
        if (sum(is.na(newdata[[v]])) > 1L) "s",
        " with a missing starting state."
      )
    }
  }

  fit <- start_model$fit
  obs_levels <- start_model$obs_levels
  des <- mostr_nonpo_eval_design(fit, newdata)
  eta <- mostr_nonpo_eval_eta(
    spec = fit$nonpo_spec,
    X_loc = des$X_loc,
    Z_npo = des$Z_npo,
    theta = fit$coefficients
  )
  probs <- lp_to_probs(eta, ncol(eta))
  if (any(!is.finite(probs)) || any(probs < -1e-12)) {
    mostr_abort(
      "The starting-state model produced invalid probabilities on `newdata`."
    )
  }
  probs[probs < 0] <- 0
  probs <- probs / rowSums(probs)

  out <- matrix(0, nrow = n, ncol = n_states, dimnames = list(NULL, labels))
  col_pos <- match(obs_levels, labels)
  out[, col_pos] <- probs
  out
}

# Build a compact evaluation plan from `plan` so that
# `markov_start_updated_weights_batch()` can compute record-updated starting
# weights v_{ij}(theta) for all mixed-start patients across D draws in one
# batched OpenMP C++ call (`cpp_path_start_weights_batch()`).
markov_build_mixed_start_plan <- function(plan) {
  if (
    is.null(plan) ||
      is.null(plan$start_weights) ||
      !length(plan$stretch_start_weight) ||
      !any(plan$stretch_start_weight > 0L)
  ) {
    return(NULL)
  }
  mixed_stretches <- which(plan$stretch_start_weight > 0L)
  has_npo <- !is.null(plan$z_gap) && is.matrix(plan$z_gap) && ncol(plan$z_gap) > 0L

  keep_steps <- integer()
  new_first_step <- integer(length(mixed_stretches))
  new_n_steps <- integer(length(mixed_stretches))
  cursor <- 1L
  for (i in seq_along(mixed_stretches)) {
    s <- mixed_stretches[i]
    n_s <- plan$stretch_n_steps[s]
    idx <- plan$stretch_first_step[s] + seq_len(n_s) - 1L
    keep_steps <- c(keep_steps, idx)
    new_first_step[i] <- cursor
    new_n_steps[i] <- n_s
    cursor <- cursor + n_s
  }

  step_lo <- plan$step_lo[keep_steps]
  step_hi <- plan$step_hi[keep_steps]
  step_rows <- plan$step_rows[keep_steps, , drop = FALSE]

  used_gap <- sort(unique(as.integer(step_rows[step_rows > 0L])))
  gap_map <- integer(nrow(plan$x_gap))
  gap_map[used_gap] <- seq_along(used_gap)
  x_gap <- unname(plan$x_gap[used_gap, , drop = FALSE])
  storage.mode(x_gap) <- "double"
  nz <- step_rows > 0L
  step_rows[nz] <- as.integer(gap_map[step_rows[nz]])

  x_prev <- plan$x_prev
  if (!is.null(x_prev)) {
    x_prev <- unname(x_prev)
    storage.mode(x_prev) <- "double"
  }

  z_gap <- NULL
  step_z_rows <- matrix(0L, 0L, 0L)
  if (has_npo) {
    step_z_rows <- plan$step_z_rows[keep_steps, , drop = FALSE]
    used_z <- sort(unique(as.integer(step_z_rows[step_z_rows > 0L])))
    z_map <- integer(nrow(plan$z_gap))
    z_map[used_z] <- seq_along(used_z)
    z_gap <- unname(plan$z_gap[used_z, , drop = FALSE])
    storage.mode(z_gap) <- "double"
    nz_z <- step_z_rows > 0L
    step_z_rows[nz_z] <- as.integer(z_map[step_z_rows[nz_z]])
  }

  mixed_inst <- plan$instances[plan$instances$mixed, , drop = FALSE]
  patient_stretch <- stats::setNames(
    match(mixed_inst$stretch, mixed_stretches),
    as.character(mixed_inst$id)
  )

  list(
    labels = plan$labels,
    absorb = as.integer(plan$absorb),
    n_mixed = length(mixed_stretches),
    x_gap = x_gap,
    x_prev = x_prev,
    z_gap = z_gap,
    mixed_first_step = as.integer(new_first_step),
    mixed_n_steps = as.integer(new_n_steps),
    step_lo = as.integer(step_lo),
    step_hi = as.integer(step_hi),
    step_rows = step_rows,
    step_z_rows = step_z_rows,
    patient_stretch = patient_stretch
  )
}

# Read stored starting-state metadata from a fitted model.
markov_start_states_info <- function(model) {
  markov_model_metadata_attr(model, "markov_start_states") %||%
    markov_path_fit_info(model)$start_states_info
}

# Prior starting-state weights w_ij for `newdata` (no updating by follow-up).
markov_start_prior_weights <- function(model, newdata) {
  info <- markov_start_states_info(model)
  if (is.null(info)) {
    mostr_abort(
      "Missing starting state (`p_var`): refit the model with `start_states` ",
      "to predict for patients whose starting state is unknown."
    )
  }
  markov_predict_start_weights(info$model, newdata)
}

# Look up stored prior weights [n_pat x K] for `patient_ids`.
markov_stored_prior_weights_for_ids <- function(info, patient_ids) {
  labels <- info$model$labels
  n_states <- length(labels)
  n_pat <- length(patient_ids)
  w_mat <- matrix(0, nrow = n_pat, ncol = n_states, dimnames = list(patient_ids, labels))
  pw <- info$patient_weights
  matched <- if (!is.null(pw) && nrow(pw) > 0L) {
    match(patient_ids, rownames(pw))
  } else {
    rep(NA_integer_, n_pat)
  }
  found <- !is.na(matched)
  if (any(found)) {
    w_mat[found, ] <- pw[matched[found], , drop = FALSE]
  }
  if (any(!found)) {
    if (identical(info$model$type, "frequency")) {
      w_mat[!found, ] <- matrix(
        rep(as.numeric(info$model$weights), each = sum(!found)),
        nrow = sum(!found),
        ncol = n_states
      )
    } else {
      mostr_abort(
        "Internal error: missing stored starting-state weights for patient(s): ",
        paste(utils::head(patient_ids[!found], 5L), collapse = ", "),
        "."
      )
    }
  }
  w_mat
}

# Batched record-updated starting-state weights
#   v_{u,s}(theta^{(d)}) = w_{u,s} L_{u,s}(theta^{(d)}) / sum_l w_{u,l} L_{u,l}(theta^{(d)})
# Returns a `[S * length(patient_ids) x D]` double matrix (state s = 1..S inner,
# patient u = 1..U_miss outer), matching `cpp_run_sop_*_batch(p0_weights)`.
markov_start_updated_weights_batch <- function(
  model,
  patient_ids,
  theta_draws,
  re_offsets = NULL,
  w_prior_mat = NULL,
  n_threads = 1L
) {
  info <- markov_start_states_info(model)
  if (is.null(info)) {
    mostr_abort("Missing starting state: refit the model with `start_states`.")
  }
  patient_ids <- as.character(patient_ids)
  U_miss <- length(patient_ids)
  start_pos <- as.integer(info$start_pos)
  S <- length(start_pos)

  if (!is.matrix(theta_draws)) {
    theta_draws <- matrix(as.double(theta_draws), ncol = 1L)
  }
  storage.mode(theta_draws) <- "double"
  D <- ncol(theta_draws)

  if (U_miss == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = D))
  }

  if (is.null(w_prior_mat)) {
    w_mat <- markov_stored_prior_weights_for_ids(info, patient_ids)
    # Pack [U_miss x S] into [S * U_miss x 1] (state s inner, patient u outer).
    w_prior_mat <- matrix(as.double(t(w_mat[, start_pos, drop = FALSE])), nrow = S * U_miss, ncol = 1L)
  } else {
    w_prior_mat <- as.matrix(w_prior_mat)
    storage.mode(w_prior_mat) <- "double"
  }

  mp <- info$mixed_plan
  if (is.null(mp)) {
    # All missing-start stretches were trimmed away; return normalized prior.
    n_wcol <- ncol(w_prior_mat)
    for (u in seq_len(U_miss)) {
      idx <- (u - 1L) * S + seq_len(S)
      s_tot <- colSums(w_prior_mat[idx, , drop = FALSE])
      ok <- is.finite(s_tot) & s_tot > 0
      if (any(ok)) {
        w_prior_mat[idx, ok] <- sweep(w_prior_mat[idx, ok, drop = FALSE], 2L, s_tot[ok], "/")
      }
    }
    if (n_wcol == 1L && D > 1L) {
      return(w_prior_mat[, rep.int(1L, D), drop = FALSE])
    }
    return(w_prior_mat)
  }

  stretch_idx <- unname(mp$patient_stretch[patient_ids])
  has_stretch <- !is.na(stretch_idx)
  fstep <- rep.int(1L, U_miss)
  nstep <- rep.int(0L, U_miss)
  if (any(has_stretch)) {
    fstep[has_stretch] <- mp$mixed_first_step[stretch_idx[has_stretch]]
    nstep[has_stretch] <- mp$mixed_n_steps[stretch_idx[has_stretch]]
  }

  is_nonpo <- mostr_is_nonpo_fit(model) || inherits(model, "bmostr_fit")
  labels <- info$model$labels
  K <- length(labels)
  if (is_nonpo) {
    spec <- model$nonpo_spec
    kmid <- as.integer(spec$kmid)
    term_z_start <- as.integer(spec$term_z_start)
    term_z_len <- as.integer(spec$term_z_len)
    term_B_list <- spec$term_B_list
    z_npo_gap <- if (!is.null(mp$z_gap) && ncol(mp$z_gap) > 0L) {
      mp$z_gap
    } else {
      matrix(numeric(0), 0L, 0L)
    }
    step_z_rows <- if (!is.null(mp$z_gap) && ncol(mp$z_gap) > 0L) {
      mp$step_z_rows
    } else {
      matrix(0L, 0L, 0L)
    }
    p_loc <- as.integer(spec$p_loc)
  } else {
    kmid <- 1L
    term_z_start <- integer()
    term_z_len <- integer()
    term_B_list <- list()
    z_npo_gap <- matrix(numeric(0), 0L, 0L)
    step_z_rows <- matrix(0L, 0L, 0L)
    p_loc <- as.integer(nrow(theta_draws) - (K - 1L))
  }

  x_prev <- if (!is.null(mp$x_prev)) {
    mp$x_prev
  } else {
    matrix(numeric(0), 0L, 0L)
  }
  re_mat <- if (!is.null(re_offsets)) {
    m <- as.matrix(re_offsets)
    storage.mode(m) <- "double"
    m
  } else {
    matrix(numeric(0), 0L, 0L)
  }

  cpp_path_start_weights_batch(
    theta_draws = theta_draws,
    is_nonpo = is_nonpo,
    K = as.integer(K),
    kmid = as.integer(kmid),
    term_z_start = term_z_start,
    term_z_len = term_z_len,
    term_B_list = term_B_list,
    x_gap = mp$x_gap,
    x_prev = x_prev,
    z_npo_gap = z_npo_gap,
    absorb = as.integer(mp$absorb),
    start_state_idx = start_pos,
    stretch_first_step = as.integer(fstep),
    stretch_n_steps = as.integer(nstep),
    step_lo = as.integer(mp$step_lo),
    step_hi = as.integer(mp$step_hi),
    step_rows = mp$step_rows,
    step_z_rows = step_z_rows,
    w_prior_mat = w_prior_mat,
    re_offsets = re_mat,
    n_threads = as.integer(n_threads)
  )
}

# Updated starting-state weights [length(patient_ids) x K] for a single
# coefficient vector `theta` (defaults to the fit's coefficients).
markov_start_updated_weights <- function(
  model,
  patient_ids,
  theta = NULL,
  gamma = NULL
) {
  info <- markov_start_states_info(model)
  if (is.null(info)) {
    mostr_abort("Missing starting state: refit the model with `start_states`.")
  }
  patient_ids <- as.character(patient_ids)
  labels <- info$model$labels
  n_states <- length(labels)
  n_pat <- length(patient_ids)
  if (!n_pat) {
    return(matrix(numeric(0), 0L, n_states, dimnames = list(character(), labels)))
  }
  if (is.null(theta)) {
    theta <- mostr_model_internal_coef(model)
  }
  theta_mat <- matrix(as.double(unname(theta)), ncol = 1L)
  v_compact <- markov_start_updated_weights_batch(
    model = model,
    patient_ids = patient_ids,
    theta_draws = theta_mat,
    re_offsets = if (!is.null(gamma)) matrix(as.double(gamma), nrow = n_pat, ncol = 1L),
    n_threads = 1L
  )
  start_pos <- as.integer(info$start_pos)
  S <- length(start_pos)
  out <- matrix(0, nrow = n_pat, ncol = n_states, dimnames = list(patient_ids, labels))
  out[, start_pos] <- matrix(v_compact[, 1L], nrow = n_pat, ncol = S, byrow = TRUE)
  out
}

# Build context for a prediction data frame `newdata_pred` that may contain rows
# with missing `p_var`. Returns NULL when every row has a known starting state
# (zero overhead on existing paths).
markov_start_prediction_context <- function(
  model,
  newdata_pred,
  settings,
  newdata_supplied = TRUE,
  base_newdata = NULL
) {
  p_var <- settings$p_var
  if (
    !is.data.frame(newdata_pred) ||
      !nrow(newdata_pred) ||
      !p_var %in% names(newdata_pred) ||
      !anyNA(newdata_pred[[p_var]])
  ) {
    return(NULL)
  }

  info <- markov_start_states_info(model)
  if (is.null(info)) {
    mostr_abort(
      "Missing starting state in `",
      p_var,
      "`: refit the model with `start_states` to predict for patients whose ",
      "starting state is unknown."
    )
  }

  start_labels <- info$start_states
  n_start <- length(start_labels)
  n_orig <- nrow(newdata_pred)
  is_missing <- is.na(newdata_pred[[p_var]])
  missing_rows <- which(is_missing)
  known_rows <- which(!is_missing)

  id_var <- settings$id_var
  mode <- if (!isTRUE(newdata_supplied)) "updated" else "prior"
  patient_ids <- NULL
  prior_weights <- NULL

  if (identical(mode, "updated")) {
    if (is.null(id_var) || !id_var %in% names(newdata_pred)) {
      mostr_abort(
        "Internal error: patient ID column `",
        id_var,
        "` is needed to look up updated starting-state weights."
      )
    }
    patient_ids <- as.character(newdata_pred[[id_var]][missing_rows])
  } else {
    src <- if (!is.null(base_newdata) && is.data.frame(base_newdata)) {
      base_newdata
    } else {
      newdata_pred
    }
    if (nrow(src) == n_orig) {
      src_miss <- src[missing_rows, , drop = FALSE]
      prior_weights <- markov_predict_start_weights(info$model, src_miss)
    } else if (nrow(src) > 0L && n_orig %% nrow(src) == 0L) {
      n_base <- nrow(src)
      orig_idx <- ((missing_rows - 1L) %% n_base) + 1L
      uniq_orig <- unique(orig_idx)
      w_uniq <- markov_predict_start_weights(
        info$model,
        src[uniq_orig, , drop = FALSE]
      )
      prior_weights <- w_uniq[match(orig_idx, uniq_orig), , drop = FALSE]
    } else {
      src_miss <- newdata_pred[missing_rows, , drop = FALSE]
      prior_weights <- markov_predict_start_weights(info$model, src_miss)
    }
  }

  list(
    mode = mode,
    n_orig = n_orig,
    known_rows = known_rows,
    missing_rows = missing_rows,
    n_start = n_start,
    start_labels = start_labels,
    patient_ids = patient_ids,
    prior_weights = prior_weights,
    orig_rownames = rownames(newdata_pred)
  )
}

# Build expanded rows (known rows first, then `n_start` concrete rows per
# missing-start row) for R-engine fallback paths.
markov_expand_start_rows <- function(newdata_pred, context, p_var) {
  take <- c(context$known_rows, rep(context$missing_rows, each = context$n_start))
  expanded <- newdata_pred[take, , drop = FALSE]
  rownames(expanded) <- NULL
  fill_idx <- length(context$known_rows) +
    seq_len(length(context$missing_rows) * context$n_start)
  fill_states <- rep(context$start_labels, times = length(context$missing_rows))
  expanded[[p_var]][fill_idx] <- markov_previous_state_values(
    fill_states,
    newdata_pred[[p_var]]
  )
  expanded
}

# Compute the `length(context$missing_rows) x n_start` weight matrix for one
# coefficient vector `theta`.
markov_context_start_weights <- function(model, context, theta = NULL, gamma = NULL) {
  if (identical(context$mode, "prior")) {
    return(context$prior_weights[, context$start_labels, drop = FALSE])
  }
  uniq_ids <- unique(context$patient_ids)
  v_uniq <- markov_start_updated_weights(
    model,
    uniq_ids,
    theta = theta,
    gamma = gamma
  )
  v_uniq[match(context$patient_ids, uniq_ids), context$start_labels, drop = FALSE]
}

# Collapse an expanded SOP array (`[N_exp, T, K]`) back to `[N_orig, T, K]`
# by taking the weighted mix over `start_states` for each missing-start row.
markov_collapse_start_sops <- function(
  arr,
  model,
  context,
  theta = NULL
) {
  n_orig <- context$n_orig
  known_rows <- context$known_rows
  missing_rows <- context$missing_rows
  n_known <- length(known_rows)
  n_miss <- length(missing_rows)
  n_start <- context$n_start

  w_miss <- markov_context_start_weights(model, context, theta = theta)
  n_t <- dim(arr)[2L]
  n_k <- dim(arr)[3L]
  out <- array(0, dim = c(n_orig, n_t, n_k))
  if (n_known > 0L) {
    out[known_rows, , ] <- arr[seq_len(n_known), , , drop = FALSE]
  }
  if (n_miss > 0L) {
    miss_slice <- arr[n_known + seq_len(n_miss * n_start), , , drop = FALSE]
    for (s in seq_len(n_start)) {
      idx <- seq.int(s, n_miss * n_start, by = n_start)
      w_s <- w_miss[, s]
      out[missing_rows, , ] <- out[missing_rows, , , drop = FALSE] +
        miss_slice[idx, , , drop = FALSE] * w_s
    }
  }
  dn <- dimnames(arr)
  dimnames(out) <- list(context$orig_rownames, dn[[2L]], dn[[3L]])
  out
}

# Build a synthetic integer deduplication key for `deduplicate_sop_profiles()`
# when `data` contains missing starting states (`anyNA(data[[p_var]])`).
# Known-start rows receive key 0L so they deduplicate maximally; missing-start
# rows receive matching keys only when they share both their prior starting
# weights and (for `mode = "updated"`) their leading follow-up stretch.
markov_start_dedup_key <- function(model, data, settings, start_context = NULL) {
  p_var <- settings$p_var
  if (
    !is.data.frame(data) ||
      !nrow(data) ||
      !p_var %in% names(data) ||
      !anyNA(data[[p_var]])
  ) {
    return(NULL)
  }
  info <- markov_start_states_info(model)
  if (is.null(info)) {
    return(NULL)
  }
  n <- nrow(data)
  key <- integer(n)
  miss <- which(is.na(data[[p_var]]))
  if (!length(miss)) {
    return(NULL)
  }
  mode <- if (!is.null(start_context)) start_context$mode else "prior"
  if (identical(mode, "updated")) {
    id_var <- settings$id_var
    if (is.null(id_var) || !id_var %in% names(data)) {
      key[miss] <- seq_along(miss)
      return(key)
    }
    miss_ids <- as.character(data[[id_var]][miss])
    w_miss <- markov_stored_prior_weights_for_ids(info, miss_ids)
    pw_grp <- markov_distinct_rows(w_miss)
    mp <- info$mixed_plan
    st_grp <- if (!is.null(mp)) {
      s_idx <- unname(mp$patient_stretch[miss_ids])
      s_idx[is.na(s_idx)] <- 0L
      as.integer(s_idx)
    } else {
      integer(length(miss))
    }
    key[miss] <- data.table::frankv(list(pw_grp, st_grp), ties.method = "dense")
  } else {
    if (
      !is.null(start_context) &&
        !is.null(start_context$prior_weights) &&
        nrow(start_context$prior_weights) == length(miss)
    ) {
      w_miss <- start_context$prior_weights
    } else if (
      !is.null(start_context) &&
        !is.null(start_context$prior_weights) &&
        length(start_context$missing_rows) > 0L &&
        nrow(data) > 0L &&
        start_context$n_orig %% nrow(data) == 0L
    ) {
      # `data` is the first block of `n_cf` counterfactual blocks in `newdata_pred`.
      in_blk1 <- start_context$missing_rows <= nrow(data)
      w_miss <- start_context$prior_weights[in_blk1, , drop = FALSE]
    } else {
      w_miss <- markov_predict_start_weights(info$model, data[miss, , drop = FALSE])
    }
    key[miss] <- markov_distinct_rows(w_miss)
  }
  key
}

# Build zero-expansion `t = 0` mixed-start inputs for `cpp_run_sop_nonpo_batch()`
# and `cpp_run_sop_factorized_batch()` on deduplicated rows `newdata_u` [U rows].
#
# `orig_row_idx` (length U) maps each row of `newdata_u` back to its row index
# in `start_context`'s `newdata_pred` (defaults to `seq_len(nrow(newdata_u))`).
#
# Returns NULL when no row of `newdata_u` has a missing starting state; else:
# - `newdata_u_safe`: `newdata_u` with `NA` `p_var` temporarily replaced by
#   `start_labels[1L]` so standard `X_init` evaluation succeeds cleanly
# - `miss_u_idx`: 1-based indices in `1..U` with missing `p_var`
# - `mix_rows_base`: `[S * U_miss]` data frame (before visit-1 time assignment)
# - `start_state_idx`: 1-based indices in `1..K` for `start_states`
# - `start_labels`: character labels of `start_states`
# - `mode`: `"prior"` or `"updated"`
# - `p0_prior`: `[S * U_miss x 1]` prior weight matrix (when `mode == "prior"`)
# - `miss_ids`: character IDs of length `U_miss` (when `mode == "updated"`)
markov_prepare_mixed_start_u <- function(
  model,
  newdata_u,
  settings,
  start_context = NULL,
  orig_row_idx = NULL
) {
  p_var <- settings$p_var
  if (
    !is.data.frame(newdata_u) ||
      !nrow(newdata_u) ||
      !p_var %in% names(newdata_u) ||
      !anyNA(newdata_u[[p_var]])
  ) {
    return(NULL)
  }
  info <- markov_start_states_info(model)
  if (is.null(info)) {
    mostr_abort(
      "Missing starting state in `",
      p_var,
      "`: refit the model with `start_states` to predict for patients whose ",
      "starting state is unknown."
    )
  }

  y_levels <- as_state_labels(settings$y_levels)
  start_labels <- info$start_states
  start_state_idx <- as.integer(match(start_labels, y_levels))
  if (anyNA(start_state_idx)) {
    mostr_abort("Internal error: `start_states` not aligned with model states.")
  }
  S <- length(start_state_idx)
  miss_u_idx <- which(is.na(newdata_u[[p_var]]))
  U_miss <- length(miss_u_idx)

  # Build `newdata_u_safe` with dummy valid starting state for missing rows
  # (C++ overwrites `p_cur[u, :]` at t = 0 using `X_*_init_mix` + `p0_weights`).
  newdata_u_safe <- newdata_u
  newdata_u_safe[[p_var]][miss_u_idx] <- markov_previous_state_values(
    rep(start_labels[1L], U_miss),
    newdata_u[[p_var]]
  )

  # Build `[S * U_miss]` rows for t = 0 mix evaluation (state s inner, u outer).
  mix_rows_base <- newdata_u[rep(miss_u_idx, each = S), , drop = FALSE]
  rownames(mix_rows_base) <- NULL
  mix_rows_base[[p_var]] <- markov_previous_state_values(
    rep(start_labels, times = U_miss),
    newdata_u[[p_var]]
  )

  mode <- if (!is.null(start_context)) start_context$mode else "prior"
  p0_prior <- NULL
  miss_ids <- NULL
  if (identical(mode, "updated")) {
    id_var <- settings$id_var
    if (is.null(id_var) || !id_var %in% names(newdata_u)) {
      mostr_abort(
        "Internal error: patient ID column `",
        id_var,
        "` is needed to look up updated starting-state weights."
      )
    }
    miss_ids <- as.character(newdata_u[[id_var]][miss_u_idx])
  } else {
    if (!is.null(start_context) && !is.null(start_context$prior_weights)) {
      row_in_orig <- if (!is.null(orig_row_idx)) {
        orig_row_idx[miss_u_idx]
      } else {
        miss_u_idx
      }
      pos <- match(row_in_orig, start_context$missing_rows)
      if (!anyNA(pos)) {
        w_miss <- start_context$prior_weights[pos, start_labels, drop = FALSE]
      } else {
        w_miss <- markov_predict_start_weights(
          info$model,
          newdata_u[miss_u_idx, , drop = FALSE]
        )[, start_labels, drop = FALSE]
      }
    } else {
      w_miss <- markov_predict_start_weights(
        info$model,
        newdata_u[miss_u_idx, , drop = FALSE]
      )[, start_labels, drop = FALSE]
    }
    p0_prior <- matrix(as.double(t(w_miss)), nrow = S * U_miss, ncol = 1L)
  }

  list(
    newdata_u_safe = newdata_u_safe,
    miss_u_idx = as.integer(miss_u_idx),
    mix_rows_base = mix_rows_base,
    start_state_idx = start_state_idx,
    start_labels = start_labels,
    S = as.integer(S),
    U_miss = as.integer(U_miss),
    mode = mode,
    p0_prior = p0_prior,
    miss_ids = miss_ids
  )
}

# Compute `[S * U_miss x 1]` (prior) or `[S * U_miss x D]` (updated) `p0_weights`
# matrix for a `mix_spec` created by `markov_prepare_mixed_start_u()`.
markov_resolve_mixed_p0_weights <- function(
  model,
  mix_spec,
  theta_draws,
  n_threads = 1L
) {
  if (is.null(mix_spec)) {
    return(matrix(numeric(0), nrow = 0L, ncol = 0L))
  }
  if (identical(mix_spec$mode, "prior")) {
    return(mix_spec$p0_prior)
  }
  uniq_ids <- unique(mix_spec$miss_ids)
  v_uniq <- markov_start_updated_weights_batch(
    model = model,
    patient_ids = uniq_ids,
    theta_draws = theta_draws,
    n_threads = n_threads
  )
  S <- mix_spec$S
  if (length(uniq_ids) == length(mix_spec$miss_ids) &&
      identical(uniq_ids, mix_spec$miss_ids)) {
    return(v_uniq)
  }
  id_map <- match(mix_spec$miss_ids, uniq_ids)
  row_idx <- as.integer(unlist(
    lapply(id_map, function(iu) (iu - 1L) * S + seq_len(S)),
    use.names = FALSE
  ))
  v_uniq[row_idx, , drop = FALSE]
}

# Stop in analytical delta inference when any profile in the prediction cohort
# has a missing starting state.
delta_reject_missing_starts <- function(object) {
  settings <- markov_result_settings(object)
  p_var <- settings$p_var
  newdata_pred <- attr(object, "newdata_pred", exact = TRUE) %||%
    attr(object, "newdata_orig", exact = TRUE)
  if (
    is.data.frame(newdata_pred) &&
      !is.null(p_var) &&
      p_var %in% names(newdata_pred) &&
      anyNA(newdata_pred[[p_var]])
  ) {
    mostr_abort(
      "Analytical delta inference (`method = \"delta\"`) is not supported ",
      "when the prediction cohort includes patients with a missing starting ",
      "state (`",
      p_var,
      "` is `NA`). Use `method = \"mvn\"`, `method = \"bootstrap\"`, or ",
      "`method = \"fwb\"` instead."
    )
  }
  invisible(NULL)
}
