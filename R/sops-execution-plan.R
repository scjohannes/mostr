# Internal execution plans and chunked Track 1 C++ engines for frequentist SOPs.

# `y_levels` must name one state more than the fit has cut-points
# (`n_thresholds`). Otherwise the probabilities of a visit would be recycled
# over the wrong number of states without an error.
validate_sop_state_count <- function(n_thresholds, y_levels) {
  expected <- length(y_levels) - 1L
  actual <- as.integer(n_thresholds)
  if (!identical(actual, expected)) {
    mostr_abort(
      "`y_levels` defines ",
      length(y_levels),
      " states, but the fitted model defines ",
      actual + 1L,
      " states through ",
      actual,
      " threshold coefficients."
    )
  }
  invisible(NULL)
}

# Caps the retained designs of all visits: (profiles + (visits - 1) x profiles x
# non-absorbing states) x columns x 8 bytes. Above it, Track 1 switches to
# chunked/streamed C++ execution (building one visit/chunk at a time) and delta
# inference stops. 256 MiB was a choice, not a measurement.
execution_plan_max_bytes <- function() {
  mostr_option("execution_plan_max_bytes")
}

preflight_execution_plan_designs <- function(
  n_pat,
  n_times,
  rows_per_transition,
  n_cols,
  require_budget = TRUE
) {
  initial_cells <- as.double(n_pat) * as.double(n_cols)
  transition_cells <-
    as.double(max(n_times - 1L, 0L)) *
    as.double(rows_per_transition) *
    as.double(n_cols)
  design_bytes <- (initial_cells + transition_cells) * 8
  workspace_bytes <- execution_plan_max_bytes()
  if (
    isTRUE(require_budget) &&
      (!is.finite(design_bytes) || design_bytes > workspace_bytes)
  ) {
    stop_execution_plan_too_large(design_bytes, workspace_bytes)
  }
  list(
    design_bytes = design_bytes,
    workspace_bytes = workspace_bytes
  )
}

bounded_chunk_size <- function(budget_bytes, bytes_per_unit, max_units) {
  max_units <- as.integer(max_units)
  if (max_units <= 1L) {
    return(max(1L, max_units))
  }
  unit_bytes <- max(1, as.double(bytes_per_unit))
  raw <- floor(as.double(budget_bytes) / unit_bytes)
  if (!is.finite(raw) || raw >= max_units) {
    return(max_units)
  }
  max(1L, as.integer(raw))
}

# Shared setup for frequentist (`orm` / `vglm`) compiled SOP plans, streamed
# Track 1 runs, and Track 2 MVN draw runs. Validates the model, resolves visits
# and state partitions, computes the design-memory footprint, and returns
# design-matrix builders without allocating all visits up front.
sop_plan_setup <- function(
  model,
  newdata,
  times = NULL,
  settings,
  rows_prepared = FALSE
) {
  if (!rows_prepared) {
    newdata <- prepare_prediction_rows(model, newdata, settings)
  }
  fit <- sops_model_fit(model)
  is_orm <- inherits(fit, "orm") &&
    !inherits(fit, "borm") &&
    !inherits(fit, "blrm")
  is_vglm <- inherits(fit, "vglm")
  if (!is_orm && !is_vglm) {
    mostr_abort("build_sop_plan() supports only vglm and orm models.")
  }

  Gamma <- model_gamma_matrix(fit)
  validate_sop_state_count(nrow(Gamma), settings$y_levels)
  time_res <- resolve_sop_times(
    model,
    newdata,
    times,
    settings$time_var,
    default = "fast"
  )
  times <- time_res$times

  n_pat <- nrow(newdata)
  state_partition <- partition_absorbing_states(
    settings$y_levels,
    settings$absorb
  )
  ylevel_names <- state_partition$y_labels
  absorb_idx <- state_partition$absorb_idx
  non_absorb_idx <- state_partition$non_absorb_idx

  # One row per combination of previous states, as state indices; with two
  # columns the state two visits back changes fastest.
  state_vars <- c(settings$p2_var, settings$p_var)
  previous_states <- expand.grid(
    rep(list(non_absorb_idx), length(state_vars)),
    KEEP.OUT.ATTRS = FALSE
  )
  names(previous_states) <- state_vars

  missing_vars <- setdiff(state_vars, names(newdata))
  if (length(missing_vars) > 0L) {
    mostr_abort(
      "Previous-state variable ",
      paste0("`", missing_vars, "`", collapse = ", "),
      " not found in `newdata`."
    )
  }

  col_names <- colnames(Gamma)
  # The design matrix columns used by the effective coefficient matrix. For
  # inline transforms such as rms::rcs(), model.matrix() uses the fitted terms
  # object's predvars, including stored knot locations.
  terms <- if (!is_orm) stats::delete.response(stats::terms(fit))

  design <- function(data) {
    X <- if (is_orm) {
      model_design_matrix(fit, data, include_intercept = TRUE)
    } else {
      model_design_matrix(fit, data, terms = terms)
    }
    missing_cols <- setdiff(col_names, colnames(X))
    if (length(missing_cols) > 0L) {
      mostr_abort(
        "Design matrix columns missing from the prediction design: ",
        paste(missing_cols, collapse = ", ")
      )
    }
    X[, col_names, drop = FALSE]
  }

  visit_rows <- function(index, rows = NULL) {
    base <- if (is.null(rows)) newdata else newdata[rows, , drop = FALSE]
    assign_sop_visit(
      base,
      settings = settings,
      times = times,
      index = index,
      time_info = time_res$time_info
    )
  }

  # Participant rows once per combination in `combinations` (rows of
  # `previous_states`), with the previous-state columns set to it.
  with_previous_states <- function(data, combinations) {
    n_rows <- nrow(data)
    if (length(combinations) > 1L) {
      data <- data[
        rep(seq_len(n_rows), times = length(combinations)),
        ,
        drop = FALSE
      ]
    }
    for (column in state_vars) {
      data[[column]] <- make_previous_state_column(
        states = ylevel_names[previous_states[[column]][combinations]],
        prototype = newdata[[column]],
        n = n_rows,
        p_var = column
      )
    }
    data
  }

  # Build the stacked design matrix for a visit and a subset of previous-state
  # combinations, batching up to `mostr.max_batched_design_rows` rows at a time.
  # Measured Nov 2026 (orm, 11 design columns, Ryzen AI 9 HX 370): building in
  # one piece is faster only below about 25k rows; from 50k it is 1.3 to 1.9
  # times slower with up to 1.8 times the peak memory (at 2e6, 8.6 s and
  # 0.93 GB against 5.2 s and 0.51 GB). See dev/decisions.md.
  build_transition_design <- function(
    data_visit,
    combinations = seq_len(nrow(previous_states))
  ) {
    n_rows <- nrow(data_visit)
    in_one_piece <- n_rows * length(combinations) <=
      mostr_option("max_batched_design_rows")
    if (in_one_piece || length(combinations) <= 1L) {
      return(design(with_previous_states(data_visit, combinations)))
    }
    do.call(
      rbind,
      lapply(combinations, function(comb) {
        design(with_previous_states(data_visit, comb))
      })
    )
  }

  list(
    fit = fit,
    is_orm = is_orm,
    Gamma = Gamma,
    col_names = col_names,
    times = times,
    time_info = time_res$time_info,
    newdata = newdata,
    n_pat = n_pat,
    y_levels = ylevel_names,
    n_states = length(ylevel_names),
    M = length(ylevel_names) - 1L,
    absorb_idx = absorb_idx,
    non_absorb_idx = non_absorb_idx,
    second_order = !is.null(settings$p2_var),
    state_vars = state_vars,
    previous_states = previous_states,
    design = design,
    visit_rows = visit_rows,
    with_previous_states = with_previous_states,
    build_transition_design = build_transition_design
  )
}

# Build a precomputed frequentist SOP plan: the prediction designs of every
# visit, built once, with the columns and states named in `settings`
# (`resolve_markov_settings()`). `run_sop_plan_order1()` and
# `run_sop_plan_order2()` execute it for any coefficients. When
# `require_budget = TRUE` (the default, required by analytical delta inference),
# designs exceeding `mostr.execution_plan_max_bytes` abort with
# `mostr_execution_plan_too_large`.
build_sop_plan <- function(
  model,
  newdata,
  times,
  settings,
  rows_prepared = FALSE,
  require_budget = TRUE
) {
  setup <- sop_plan_setup(
    model = model,
    newdata = newdata,
    times = times,
    settings = settings,
    rows_prepared = rows_prepared
  )
  budget <- preflight_execution_plan_designs(
    n_pat = setup$n_pat,
    n_times = length(setup$times),
    rows_per_transition = setup$n_pat * nrow(setup$previous_states),
    n_cols = length(setup$col_names),
    require_budget = require_budget
  )

  X_init <- setup$design(setup$visit_rows(1L))
  X_transition <- vector("list", length(setup$times))
  for (index in seq_along(setup$times)[-1L]) {
    data_visit <- setup$visit_rows(index)
    X_transition[[index]] <- setup$build_transition_design(data_visit)
  }

  components <- list(
    X_init = X_init,
    X_transition = X_transition,
    times = setup$times,
    previous_states = setup$previous_states,
    n_pat = setup$n_pat,
    n_states = setup$n_states,
    M = setup$M,
    y_levels = setup$y_levels,
    col_names = colnames(X_init),
    transition_layout = "stacked",
    transition_origins = setup$non_absorb_idx,
    workspace_bytes = budget$workspace_bytes,
    design_bytes = budget$design_bytes
  )

  if (setup$second_order) {
    # What the second-order recursion reads besides the designs: each
    # participant's starting state and, for each block of a later visit's
    # design, the state two visits back (`older`) and one visit back (`current`).
    components <- c(
      components,
      list(
        previous = match_state_indices(
          setup$newdata[[settings$p_var]],
          setup$y_levels,
          settings$p_var
        ),
        older = setup$previous_states[[settings$p2_var]],
        current = setup$previous_states[[settings$p_var]],
        absorb = setup$absorb_idx,
        non_absorb = setup$non_absorb_idx
      )
    )
  }

  structure(
    list(
      model_class = class(setup$fit)[1L],
      link = "logit",
      recursion_order = if (setup$second_order) 2L else 1L,
      times = setup$times,
      y_levels = setup$y_levels,
      absorb = as_state_labels(settings$absorb),
      workspace_bytes = budget$workspace_bytes,
      design_bytes = budget$design_bytes,
      components = components
    ),
    class = "markov_sop_exec_plan"
  )
}

run_sop_plan <- function(plan, Gamma) {
  if (!inherits(plan, "markov_sop_exec_plan")) {
    mostr_abort("Invalid or unsupported SOP execution plan.")
  }
  if (identical(plan$recursion_order, 2L)) {
    return(run_sop_plan_order2(plan, Gamma))
  }
  run_sop_plan_order1(plan, Gamma)
}

run_sop_plan_order1 <- function(plan, Gamma) {
  if (
    !inherits(plan, "markov_sop_exec_plan") ||
      !identical(plan$recursion_order, 1L)
  ) {
    mostr_abort("Invalid or unsupported first-order SOP execution plan.")
  }
  components <- plan$components
  X_init <- components$X_init
  X_transition <- components$X_transition
  n_pat <- components$n_pat
  n_states <- components$n_states
  M <- components$M
  y_levels <- components$y_levels
  col_names <- components$col_names
  times <- plan$times
  n_times <- length(times)

  Gamma <- Gamma[, col_names, drop = FALSE]
  state_partition <- partition_absorbing_states(y_levels, plan$absorb)
  absorb_idx <- as.integer(state_partition$absorb_idx)
  non_absorb_idx <- as.integer(state_partition$non_absorb_idx)

  po <- markov_po_structure(Gamma, col_names, X_init)
  initial <- if (is.null(po)) {
    lp_to_probs(tcrossprod(X_init, Gamma), M)
  } else {
    scalar <- drop(X_init %*% po$beta)
    lp_to_probs(outer(scalar, po$cutpoints, "+"), M)
  }
  check_no_na_values(initial, "the first SOP time point")
  check_crossed_thresholds(initial, n_pat, times[1L])

  P_out <- array(0, dim = c(n_pat, n_times, n_states))
  P_out[, 1L, ] <- initial
  previous <- initial

  if (n_times >= 2L) {
    for (t_idx in 2:n_times) {
      X_visit <- X_transition[[t_idx]]
      if (is.null(po)) {
        logits <- tcrossprod(X_visit, Gamma)
        check_no_na_values(logits, paste0("SOP time point ", t_idx))
        previous <- markov_update_logits_native(
          previous,
          logits,
          non_absorb_idx,
          absorb_idx,
          time = times[t_idx]
        )
      } else {
        scalar <- drop(X_visit %*% po$beta)
        check_no_na_values(scalar, paste0("SOP time point ", t_idx))
        previous <- markov_update_po_native(
          previous,
          scalar,
          po$cutpoints,
          non_absorb_idx,
          absorb_idx,
          time = times[t_idx]
        )
      }
      P_out[, t_idx, ] <- previous
    }
  }
  dimnames(P_out) <- list(NULL, times, y_levels)
  P_out
}

run_sop_plan_order2 <- function(plan, Gamma) {
  if (
    !inherits(plan, "markov_sop_exec_plan") ||
      !identical(plan$recursion_order, 2L)
  ) {
    mostr_abort("Invalid or unsupported second-order SOP execution plan.")
  }
  components <- plan$components
  Gamma <- Gamma[, components$col_names, drop = FALSE]
  po <- markov_po_structure(Gamma, components$col_names, components$X_init)
  probabilities <- function(X) {
    if (is.null(po)) {
      return(lp_to_probs(tcrossprod(X, Gamma), nrow(Gamma)))
    }
    lp_to_probs(
      outer(drop(X %*% po$beta), po$cutpoints, "+"),
      length(po$cutpoints)
    )
  }
  initial <- probabilities(components$X_init)
  check_no_na_values(initial, "the first SOP time point")
  check_crossed_thresholds(initial, components$n_pat, plan$times[1L])

  output <- array(
    0,
    dim = c(components$n_pat, length(plan$times), components$n_states)
  )
  output[, 1L, ] <- initial
  joint <- array(
    0,
    dim = c(components$n_pat, components$n_states, components$n_states)
  )
  # SOP calls refuse starting rows in an absorbing state before predicting
  # (`stop_absorbing_start()`), so every participant's first visit is predicted
  # from a non-absorbing history.
  for (participant in seq_len(components$n_pat)) {
    joint[participant, components$previous[participant], ] <-
      initial[participant, ]
  }
  if (length(plan$times) >= 2L) {
    for (visit in 2:length(plan$times)) {
      if (is.null(po)) {
        transition <- probabilities(components$X_transition[[visit]])
        check_crossed_thresholds(
          transition,
          components$n_pat,
          plan$times[visit]
        )
        joint <- markov_update_second_order_native(
          joint,
          transition,
          components$older,
          components$current,
          components$absorb
        )
      } else {
        scalar <- drop(components$X_transition[[visit]] %*% po$beta)
        joint <- markov_update_second_order_po_native(
          joint,
          scalar,
          po$cutpoints,
          components$older,
          components$current,
          components$absorb,
          time = plan$times[visit]
        )
      }
      output[, visit, ] <- marginalize_second_order_joint(joint)
    }
  }
  dimnames(output) <- list(NULL, plan$times, plan$y_levels)
  output
}

# Marginalize [n_pat, older, current] over `older` -> [n_pat, current] without
# dropping dimensions when n_pat == 1.
marginalize_second_order_joint <- function(joint) {
  dims <- dim(joint)
  n_pat <- dims[1L]
  n_states <- dims[3L]
  out <- matrix(0, nrow = n_pat, ncol = n_states)
  for (h in seq_len(dims[2L])) {
    out <- out + matrix(joint[, h, ], nrow = n_pat, ncol = n_states)
  }
  out
}

# Compute visit-1 probabilities in profile chunks bounded by `workspace_bytes`,
# detecting PO structure from the design matrices so streamed Track 1 matches
# `run_sop_plan_order1()` and `run_sop_plan_order2()` identically.
streamed_visit1_probabilities <- function(setup, Gamma, workspace_bytes) {
  n_pat <- setup$n_pat
  n_cols <- length(setup$col_names)
  M <- setup$M
  n_states <- setup$n_states
  chunk_size <- bounded_chunk_size(workspace_bytes, n_cols * 8, n_pat)
  chunks <- split(seq_len(n_pat), ceiling(seq_len(n_pat) / chunk_size))

  initial <- matrix(0, nrow = n_pat, ncol = n_states)
  po <- NULL
  po_checked <- FALSE
  for (idx in chunks) {
    X_chunk <- setup$design(setup$visit_rows(1L, rows = idx))
    if (!po_checked) {
      po <- markov_po_structure(Gamma, setup$col_names, X_chunk)
      po_checked <- TRUE
    } else if (!is.null(po) && any(X_chunk[, po$intercept] != 1)) {
      po <- NULL
    }
    initial[idx, ] <- if (is.null(po)) {
      lp_to_probs(tcrossprod(X_chunk, Gamma), M)
    } else {
      scalar <- drop(X_chunk %*% po$beta)
      lp_to_probs(outer(scalar, po$cutpoints, "+"), M)
    }
  }
  check_no_na_values(initial, "the first SOP time point")
  check_crossed_thresholds(initial, n_pat, setup$times[1L])
  list(initial = initial, po = po)
}

# Chunked/streamed C++ Track 1 for first-order `orm`/`vglm` fits whose full
# multi-visit design exceeds `mostr.execution_plan_max_bytes`. Builds one visit
# (and profile chunk) at a time and runs the exact same C++ update kernels,
# keeping crossed-threshold reporting identical to `run_sop_plan_order1()`.
run_sop_streamed_order1 <- function(
  model,
  newdata,
  times,
  settings,
  Gamma = NULL,
  rows_prepared = FALSE
) {
  setup <- sop_plan_setup(
    model = model,
    newdata = newdata,
    times = times,
    settings = settings,
    rows_prepared = rows_prepared
  )
  if (setup$second_order) {
    mostr_abort("run_sop_streamed_order1() supports first-order models only.")
  }
  Gamma <- (Gamma %||% setup$Gamma)[, setup$col_names, drop = FALSE]
  workspace_bytes <- execution_plan_max_bytes()
  n_pat <- setup$n_pat
  n_times <- length(setup$times)
  n_states <- setup$n_states
  non_absorb_idx <- as.integer(setup$non_absorb_idx)
  absorb_idx <- as.integer(setup$absorb_idx)

  v1 <- streamed_visit1_probabilities(setup, Gamma, workspace_bytes)
  initial <- v1$initial
  po <- v1$po

  P_out <- array(0, dim = c(n_pat, n_times, n_states))
  P_out[, 1L, ] <- initial
  previous <- initial

  if (n_times >= 2L) {
    bytes_per_profile <- as.double(max(1L, length(non_absorb_idx))) *
      as.double(length(setup$col_names)) *
      8
    prof_chunk_size <- bounded_chunk_size(
      workspace_bytes,
      bytes_per_profile,
      n_pat
    )
    prof_chunks <- split(
      seq_len(n_pat),
      ceiling(seq_len(n_pat) / prof_chunk_size)
    )

    for (t_idx in 2:n_times) {
      next_previous <- matrix(0, nrow = n_pat, ncol = n_states)
      crossed_profiles <- integer()
      min_prob <- Inf

      for (idx in prof_chunks) {
        data_chunk <- setup$visit_rows(t_idx, rows = idx)
        X_chunk <- setup$build_transition_design(data_chunk)
        prev_chunk <- previous[idx, , drop = FALSE]
        if (is.null(po)) {
          logits <- tcrossprod(X_chunk, Gamma)
          check_no_na_values(logits, paste0("SOP time point ", t_idx))
          out_chunk <- cpp_markov_update_logits(
            prev_chunk,
            logits,
            non_absorb_idx,
            absorb_idx
          )
        } else {
          scalar <- drop(X_chunk %*% po$beta)
          check_no_na_values(scalar, paste0("SOP time point ", t_idx))
          out_chunk <- cpp_markov_update_po(
            prev_chunk,
            scalar,
            po$cutpoints,
            non_absorb_idx,
            absorb_idx
          )
        }
        chunk_crossed <- attr(out_chunk, "crossed_profiles", exact = TRUE)
        if (!is.null(chunk_crossed)) {
          crossed_profiles <- c(crossed_profiles, idx[chunk_crossed])
          min_prob <- min(
            min_prob,
            attr(out_chunk, "minimum_probability", exact = TRUE)
          )
        }
        next_previous[idx, ] <- out_chunk
      }

      if (length(crossed_profiles) > 0L) {
        stop_crossed_thresholds(
          profiles = length(unique(crossed_profiles)),
          n_profiles = n_pat,
          time = setup$times[t_idx],
          minimum = min_prob
        )
      }
      previous <- next_previous
      P_out[, t_idx, ] <- previous
    }
  }

  dimnames(P_out) <- list(NULL, setup$times, setup$y_levels)
  P_out
}

# Chunked/streamed C++ Track 1 for second-order `orm`/`vglm` fits whose full
# multi-visit design exceeds `mostr.execution_plan_max_bytes`. Streams one visit
# and state-pair (and profile) chunk at a time using the exact same C++ kernels
# as `run_sop_plan_order2()`.
run_sop_streamed_order2 <- function(
  model,
  newdata,
  times,
  settings,
  Gamma = NULL,
  rows_prepared = FALSE
) {
  setup <- sop_plan_setup(
    model = model,
    newdata = newdata,
    times = times,
    settings = settings,
    rows_prepared = rows_prepared
  )
  if (!setup$second_order) {
    mostr_abort("run_sop_streamed_order2() supports second-order models only.")
  }
  Gamma <- (Gamma %||% setup$Gamma)[, setup$col_names, drop = FALSE]
  workspace_bytes <- execution_plan_max_bytes()
  working_bytes <- min(
    workspace_bytes,
    mostr_option("second_order_working_bytes")
  )
  n_pat <- setup$n_pat
  n_times <- length(setup$times)
  n_states <- setup$n_states
  M <- setup$M
  absorb_idx <- as.integer(setup$absorb_idx)
  older <- as.integer(setup$previous_states[[settings$p2_var]])
  current <- as.integer(setup$previous_states[[settings$p_var]])
  n_pairs <- length(older)

  prev_idx <- match_state_indices(
    setup$newdata[[settings$p_var]],
    setup$y_levels,
    settings$p_var
  )

  v1 <- streamed_visit1_probabilities(setup, Gamma, workspace_bytes)
  initial <- v1$initial
  po <- v1$po

  output <- array(0, dim = c(n_pat, n_times, n_states))
  output[, 1L, ] <- initial
  joint <- array(0, dim = c(n_pat, n_states, n_states))
  for (participant in seq_len(n_pat)) {
    joint[participant, prev_idx[participant], ] <- initial[participant, ]
  }

  if (n_times >= 2L) {
    n_cols <- length(setup$col_names)
    bytes_per_profile_pair <- max(
      as.double(n_cols) * 8,
      as.double(n_states) * 8 * 3
    )
    bytes_per_full_pair <- as.double(n_pat) * bytes_per_profile_pair
    if (bytes_per_full_pair <= working_bytes) {
      prof_chunks <- list(seq_len(n_pat))
      pair_chunk_size <- bounded_chunk_size(
        working_bytes,
        bytes_per_full_pair,
        n_pairs
      )
    } else {
      prof_chunk_size <- bounded_chunk_size(
        working_bytes,
        bytes_per_profile_pair,
        n_pat
      )
      prof_chunks <- split(
        seq_len(n_pat),
        ceiling(seq_len(n_pat) / prof_chunk_size)
      )
      pair_chunk_size <- 1L
    }
    pair_chunks <- split(
      seq_len(n_pairs),
      ceiling(seq_len(n_pairs) / pair_chunk_size)
    )
    tol <- mostr_const("crossed_threshold_tolerance")

    for (visit in 2:n_times) {
      joint_next <- array(0, dim = c(n_pat, n_states, n_states))
      crossed_profiles <- integer()
      min_prob <- Inf

      for (idx in prof_chunks) {
        data_chunk <- setup$visit_rows(visit, rows = idx)
        joint_sub <- joint[idx, , , drop = FALSE]
        sub_n <- length(idx)
        sub_acc <- array(0, dim = c(sub_n, n_states, n_states))

        for (p_idx in pair_chunks) {
          X_chunk <- setup$build_transition_design(
            data_chunk,
            combinations = p_idx
          )
          if (is.null(po)) {
            logits <- tcrossprod(X_chunk, Gamma)
            check_no_na_values(
              logits,
              paste0("second-order SOP time point ", visit)
            )
            transition <- lp_to_probs(logits, M)
            crossed_cells <- !is.na(transition) & transition < -tol
            if (any(crossed_cells)) {
              crossed_rows <- which(rowSums(crossed_cells) > 0L)
              local_profs <- unique((crossed_rows - 1L) %% sub_n + 1L)
              crossed_profiles <- c(crossed_profiles, idx[local_profs])
              min_prob <- min(min_prob, min(transition[crossed_cells]))
            }
            sub_acc <- sub_acc +
              markov_update_second_order_native(
                joint_sub,
                transition,
                older[p_idx],
                current[p_idx],
                integer()
              )
          } else {
            scalar <- drop(X_chunk %*% po$beta)
            check_no_na_values(
              scalar,
              paste0("second-order SOP time point ", visit)
            )
            contrib <- cpp_markov_update_second_order_po(
              joint_sub,
              scalar,
              po$cutpoints,
              sub_n,
              n_states,
              as.integer(older[p_idx]),
              as.integer(current[p_idx]),
              integer()
            )
            chunk_crossed <- attr(contrib, "crossed_profiles", exact = TRUE)
            if (!is.null(chunk_crossed)) {
              crossed_profiles <- c(crossed_profiles, idx[chunk_crossed])
              min_prob <- min(
                min_prob,
                attr(contrib, "minimum_probability", exact = TRUE)
              )
            }
            sub_acc <- sub_acc + contrib
          }
        }
        joint_next[idx, , ] <- sub_acc
      }

      if (length(crossed_profiles) > 0L) {
        stop_crossed_thresholds(
          profiles = length(unique(crossed_profiles)),
          n_profiles = n_pat,
          time = setup$times[visit],
          minimum = min_prob
        )
      }

      if (length(absorb_idx) > 0L) {
        joint_next <- joint_next +
          markov_update_second_order_native(
            joint,
            matrix(numeric(), nrow = 0L, ncol = n_states),
            integer(),
            integer(),
            absorb_idx
          )
      }

      joint <- joint_next
      output[, visit, ] <- marginalize_second_order_joint(joint)
    }
  }

  dimnames(output) <- list(NULL, setup$times, setup$y_levels)
  output
}

# Detect proportional-odds structure in an effective coefficient matrix `Gamma`
# aligned with `col_names` and design matrix `X_init`: one unit-column
# intercept and equal slopes across every threshold.
markov_po_structure <- function(Gamma, col_names, X_init) {
  intercept <- grep("Intercept", col_names, fixed = TRUE)
  if (length(intercept) != 1L || any(X_init[, intercept] != 1)) {
    return(NULL)
  }
  slopes <- setdiff(seq_along(col_names), intercept)
  if (
    length(slopes) &&
      any(vapply(
        slopes,
        function(j) !all(Gamma[, j] == Gamma[1L, j]),
        logical(1)
      ))
  ) {
    return(NULL)
  }
  beta <- Gamma[1L, ]
  beta[intercept] <- 0
  list(
    beta = beta,
    cutpoints = as.numeric(Gamma[, intercept]),
    intercept = intercept
  )
}

#' Convert Cumulative Log-Odds to Probabilities (Internal)
#'
#' Converts a matrix of cumulative log-odds to category probabilities.
#' Negative values from rounding (down to `-mostr_const("crossed_threshold_tolerance")`)
#' are set to zero and the row is rescaled. Lower values mean that the
#' cut-points of a partial proportional-odds model cross; they are kept so that
#' the caller reports them with `check_crossed_thresholds()`.
#'
#' @param eta Matrix with one row per prediction and one column per ordinal
#'   threshold.
#' @param M Number of thresholds (one less than the number of categories)
#' @return Matrix with one row per prediction and one column per outcome state.
#'
#' @keywords internal
lp_to_probs <- function(eta, M) {
  cum_probs <- stats::plogis(eta) # [N x M]
  n_rows <- nrow(eta)
  probs <- matrix(0, nrow = n_rows, ncol = M + 1)

  probs[, 1] <- 1 - cum_probs[, 1]

  if (M > 1) {
    probs[, 2:M] <- cum_probs[, 1:(M - 1)] - cum_probs[, 2:M]
  }

  probs[, M + 1] <- cum_probs[, M]
  rounding <- !is.na(probs) &
    probs < 0 &
    probs >= -mostr_const("crossed_threshold_tolerance")
  probs[rounding] <- 0

  normalize_probability_rows(probs)
}

normalize_probability_rows <- function(probs) {
  totals <- rowSums(probs, na.rm = TRUE)
  valid <- is.finite(totals) & totals > 0
  probs[valid, ] <- probs[valid, , drop = FALSE] / totals[valid]
  probs
}
