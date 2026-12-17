# Track 2: Unified multi-draw SOP engine for Bayesian `borm` posterior draws
# and frequentist MVN simulation draws (Order 1 & Order 2, PO, cPPO, and PPO).

# Extract one draw's [n_pat, n_times, n_states] slice from a 4D draw array
# [draws, n_pat, n_times, n_states] without dropping length-1 dimensions.
slice_draw_3d <- function(arr, b) {
  dims <- dim(arr)
  out <- array(arr[b, , , , drop = FALSE], dim = dims[2:4])
  dn <- dimnames(arr)
  if (!is.null(dn)) {
    dimnames(out) <- dn[2:4]
  }
  out
}

# Marginalize 4D second-order joint state array [draws, n_pat, older, current]
# over `older` -> [draws, n_pat, current] without dropping length-1 dimensions.
marginalize_second_order_draws <- function(joint) {
  dims <- dim(joint)
  nd <- dims[1L]
  n_pat <- dims[2L]
  n_states <- dims[4L]
  out <- array(0, dim = c(nd, n_pat, n_states))
  for (h in seq_len(dims[3L])) {
    out <- out +
      array(joint[, , h, , drop = FALSE], dim = c(nd, n_pat, n_states))
  }
  out
}

# Map a frequentist coefficient-draw chunk `[B, n_coef]` to PO `(intercepts,
# slopes)` or general PPO per-threshold `[B, P]` matrices aligned with
# `col_names`.
build_mvn_coef_mapper <- function(fit, is_orm, col_names, X_init) {
  if (is_orm) {
    M <- as.integer(fit$non.slopes)
    intercept <- grep("Intercept", col_names, fixed = TRUE)
    if (orm_has_yde(fit)) {
      H <- orm_ytrans_cut_matrix(fit)
      myde <- ncol(H)
      q <- as.integer(fit$qyde)
      p_x <- if (!is.null(fit$x)) ncol(fit$x) else length(fit$Design$colnames)
      prefix <- orm_yde_col_prefix()
      z_cols <- which(startsWith(col_names, prefix))
      x_cols <- setdiff(seq_along(col_names), c(intercept, z_cols))
      if (
        length(intercept) != 1L ||
          length(x_cols) != p_x ||
          length(z_cols) != q
      ) {
        mostr_abort(
          "Could not align `orm` `yde` coefficients with prediction design ",
          "columns."
        )
      }
      contractions <- yde_threshold_contractions(H, q)
      expected_coef <- M + p_x + q * myde
      return(list(
        po = FALSE,
        M = M,
        map_chunk = function(beta_chunk) {
          if (ncol(beta_chunk) != expected_coef) {
            mostr_abort(
              "Simulated `orm` coefficient draws (",
              ncol(beta_chunk),
              ") do not match expected parameter count (",
              expected_coef,
              ")."
            )
          }
          B <- nrow(beta_chunk)
          P <- length(col_names)
          x_slopes <- if (p_x > 0L) {
            beta_chunk[, M + seq_len(p_x), drop = FALSE]
          } else {
            NULL
          }
          tau_chunk <- beta_chunk[,
            seq.int(M + p_x + 1L, expected_coef),
            drop = FALSE
          ]
          lapply(seq_len(M), function(m) {
            mat <- matrix(0, nrow = B, ncol = P)
            mat[, intercept] <- beta_chunk[, m]
            if (p_x > 0L) {
              mat[, x_cols] <- x_slopes
            }
            mat[, z_cols] <- tau_chunk %*% contractions[[m]]
            mat
          })
        }
      ))
    }
    is_po <- length(intercept) == 1L && all(X_init[, intercept] == 1)
    slope_cols <- setdiff(seq_along(col_names), intercept)
    if (is_po) {
      return(list(
        po = TRUE,
        M = M,
        intercept = intercept,
        slope_cols = slope_cols,
        map_chunk = function(beta_chunk) {
          list(
            intercepts = beta_chunk[, seq_len(M), drop = FALSE],
            slopes = if (length(slope_cols) > 0L) {
              beta_chunk[, -seq_len(M), drop = FALSE]
            } else {
              matrix(0, nrow = nrow(beta_chunk), ncol = 0L)
            }
          )
        }
      ))
    }
    return(list(
      po = FALSE,
      M = M,
      map_chunk = function(beta_chunk) {
        B <- nrow(beta_chunk)
        P <- length(col_names)
        slopes <- if (P > 1L) {
          beta_chunk[, -seq_len(M), drop = FALSE]
        } else {
          matrix(0, nrow = B, ncol = 0L)
        }
        lapply(seq_len(M), function(m) {
          mat <- matrix(0, nrow = B, ncol = P)
          mat[, intercept] <- beta_chunk[, m]
          if (length(slope_cols) > 0L) {
            mat[, slope_cols] <- slopes
          }
          mat
        })
      }
    ))
  }

  # vglm: effective coefficients per term j are C_j %*% beta_j.
  C_list <- VGAM::constraints(fit)
  M <- nrow(C_list[[1L]])
  P <- length(C_list)
  term_names <- names(C_list)
  coef_slices <- vector("list", P)
  cursor <- 1L
  for (j in seq_len(P)) {
    k <- ncol(C_list[[j]])
    coef_slices[[j]] <- cursor:(cursor + k - 1L)
    cursor <- cursor + k
  }
  perm <- match(col_names, term_names)
  if (anyNA(perm)) {
    mostr_abort(
      "Could not align `vglm` constraint terms with prediction design columns."
    )
  }
  C_ordered <- C_list[perm]
  slices_ordered <- coef_slices[perm]

  intercept <- grep("Intercept", col_names, fixed = TRUE)
  slope_cols <- setdiff(seq_len(P), intercept)
  is_po <- length(intercept) == 1L &&
    all(X_init[, intercept] == 1) &&
    all(vapply(
      slope_cols,
      function(j) {
        C_j <- C_ordered[[j]]
        all(C_j == rep(C_j[1L, ], each = M))
      },
      logical(1)
    ))

  if (is_po) {
    C_int_t <- t(C_ordered[[intercept]])
    int_slice <- slices_ordered[[intercept]]
    slope_c1 <- lapply(slope_cols, function(j) C_ordered[[j]][1L, ])
    slope_slices <- slices_ordered[slope_cols]
    return(list(
      po = TRUE,
      M = M,
      intercept = intercept,
      slope_cols = slope_cols,
      map_chunk = function(beta_chunk) {
        B <- nrow(beta_chunk)
        intercepts <- beta_chunk[, int_slice, drop = FALSE] %*% C_int_t
        slopes <- matrix(0, nrow = B, ncol = length(slope_cols))
        for (idx in seq_along(slope_cols)) {
          slopes[, idx] <- drop(
            beta_chunk[, slope_slices[[idx]], drop = FALSE] %*% slope_c1[[idx]]
          )
        }
        list(intercepts = intercepts, slopes = slopes)
      }
    ))
  }

  C_t_list <- lapply(C_ordered, t)
  list(
    po = FALSE,
    M = M,
    map_chunk = function(beta_chunk) {
      B <- nrow(beta_chunk)
      gamma_by_thresh <- replicate(
        M,
        matrix(0, nrow = B, ncol = P),
        simplify = FALSE
      )
      for (j in seq_len(P)) {
        gamma_j <- beta_chunk[, slices_ordered[[j]], drop = FALSE] %*%
          C_t_list[[j]]
        for (m in seq_len(M)) {
          gamma_by_thresh[[m]][, j] <- gamma_j[, m]
        }
      }
      gamma_by_thresh
    }
  )
}

# Convert one design matrix `X` [n_obs, P] and mapped MVN draw chunk into
# transition probabilities `[B, n_obs, M + 1]` via compiled C++ kernels.
mvn_chunk_probabilities <- function(X, mapped, mapper) {
  if (isTRUE(mapper$po)) {
    B <- nrow(mapped$intercepts)
    base_eta <- if (length(mapper$slope_cols) == 0L) {
      matrix(0, nrow = B, ncol = nrow(X))
    } else {
      X_slopes <- X[, mapper$slope_cols, drop = FALSE]
      tcrossprod(mapped$slopes, X_slopes)
    }
    return(borm_probabilities_native(base_eta, mapped$intercepts))
  }
  M <- mapper$M
  B <- nrow(mapped[[1L]])
  n_obs <- nrow(X)
  logits <- array(0, dim = c(B, n_obs, M))
  for (m in seq_len(M)) {
    logits[, , m] <- tcrossprod(mapped[[m]], X)
  }
  logits_to_probs_draws_native(logits)
}

# Unified Track 2 multi-draw SOP engine for both Bayesian `borm` posterior
# draws and frequentist (`orm`/`vglm` PO & PPO) MVN simulation draws.
#
# When `mostr_option("use_r_engine")` is TRUE or `!model_supports_compiled_sops(model)`,
# routes through `soprob_markov_pure_r()` so zero C++ kernels are called.
#
# When `chunk_reducer` is NULL, returns a 4D array `[draws, n_pat, n_times, n_states]`.
# When `chunk_reducer` is supplied (`function(chunk_arr, chunk_ids, chunk_pos)`),
# returns `list(chunks = <list>, draw_ids = <integer>, n_successful = <integer>, times = <resolved_times>)`.
predict_markov_sops_draws <- function(
  model,
  newdata,
  times,
  settings,
  beta_draws = NULL,
  draw_indices = NULL,
  include_re = FALSE,
  n_draws = 100L,
  seed = NULL,
  draw_chunk_size = NULL,
  workers = NULL,
  rows_prepared = FALSE,
  chunk_reducer = NULL
) {
  if (!rows_prepared) {
    stop_absorbing_start(newdata, settings, source = "rows")
    newdata <- prepare_prediction_rows(model, newdata, settings)
  }

  is_borm <- is_borm_model(model)
  use_pure_r <- isTRUE(mostr_option("use_r_engine")) ||
    !model_supports_compiled_sops(model)

  if (is_borm) {
    return(predict_borm_sops_draws(
      model = model,
      newdata = newdata,
      times = times,
      settings = settings,
      draw_indices = draw_indices,
      include_re = include_re,
      n_draws = n_draws,
      seed = seed,
      draw_chunk_size = draw_chunk_size,
      chunk_reducer = chunk_reducer,
      use_pure_r = use_pure_r
    ))
  }

  if (is.null(beta_draws) || !is.matrix(beta_draws) || nrow(beta_draws) < 1L) {
    mostr_abort("`beta_draws` must be a non-empty coefficient draw matrix.")
  }

  if (use_pure_r) {
    return(predict_mvn_sops_draws_pure_r(
      model = model,
      newdata = newdata,
      times = times,
      settings = settings,
      beta_draws = beta_draws,
      draw_chunk_size = draw_chunk_size,
      workers = workers,
      chunk_reducer = chunk_reducer
    ))
  }

  predict_mvn_sops_draws_native(
    model = model,
    newdata = newdata,
    times = times,
    settings = settings,
    beta_draws = beta_draws,
    draw_chunk_size = draw_chunk_size,
    workers = workers,
    chunk_reducer = chunk_reducer
  )
}

# Run chunk callback sequentially or across parallel callr workers when
# `workers > 1 && n_chunks > 1`.
run_draw_chunks <- function(
  n_chunks,
  chunk_fn,
  workers = NULL,
  packages = c("rms", "VGAM", "stats", "mostr")
) {
  use_parallel <- !is.null(workers) && workers > 1 && n_chunks > 1L
  if (!use_parallel) {
    return(lapply(seq_len(n_chunks), chunk_fn))
  }
  if (!requireNamespace("furrr", quietly = TRUE)) {
    mostr_abort("Package 'furrr' is required for parallel processing")
  }
  old_plan <- future::plan(future.callr::callr, workers = workers)
  on.exit(future::plan(old_plan), add = TRUE)
  furrr::future_map(
    seq_len(n_chunks),
    chunk_fn,
    .options = furrr::furrr_options(
      seed = FALSE,
      globals = FALSE,
      packages = packages
    ),
    .progress = FALSE
  )
}

resolve_draw_chunk_positions <- function(
  n_total_draws,
  n_pat,
  n_times,
  n_states,
  draw_chunk_size = NULL,
  workers = NULL
) {
  chunk_size <- if (!is.null(draw_chunk_size)) {
    max(1L, as.integer(draw_chunk_size))
  } else {
    posterior_chunk_size(n_pat * n_times * n_states, n_total_draws)
  }
  if (!is.null(workers) && workers > 1 && n_total_draws > 1L) {
    parallel_size <- max(1L, as.integer(ceiling(n_total_draws / workers)))
    chunk_size <- min(chunk_size, parallel_size)
  }
  split(
    seq_len(n_total_draws),
    ceiling(seq_len(n_total_draws) / chunk_size)
  )
}

# --- Track 2: Bayesian `borm` posterior draws --------------------------------

predict_borm_sops_draws <- function(
  model,
  newdata,
  times,
  settings,
  draw_indices = NULL,
  include_re = FALSE,
  n_draws = 100L,
  seed = NULL,
  draw_chunk_size = NULL,
  chunk_reducer = NULL,
  use_pure_r = FALSE
) {
  fit <- unwrap_borm_fit(sops_model_fit(model))
  y_levels <- settings$y_levels
  p_var <- settings$p_var
  p2_var <- settings$p2_var

  threshold_count <- fitted_threshold_count(model) %||%
    model_threshold_count(model)
  if (!is.null(threshold_count)) {
    validate_sop_state_count(threshold_count, y_levels)
  }
  if (!p_var %in% names(newdata)) {
    mostr_abort("Previous-state variable `", p_var, "` not found in `data`.")
  }
  if (!is.null(p2_var) && !p2_var %in% names(newdata)) {
    mostr_abort(
      "Second previous-state variable `",
      p2_var,
      "` not found in `data`."
    )
  }

  time_res <- resolve_sop_times(
    model,
    newdata,
    times,
    settings$time_var,
    default = "unique"
  )
  times <- time_res$times
  time_info <- time_res$time_info

  n_pat <- nrow(newdata)
  n_times <- length(times)
  state_partition <- partition_absorbing_states(y_levels, settings$absorb)
  ylevel_names <- state_partition$y_labels
  n_states <- length(ylevel_names)
  absorb_idx <- as.integer(state_partition$absorb_idx)
  non_absorb_idx <- as.integer(state_partition$non_absorb_idx)
  yna <- state_partition$non_absorb_labels
  n_yna <- length(yna)

  draw_ids <- draw_indices %||% select_posterior_draws(fit, n_draws, seed)
  n_total_draws <- length(draw_ids)

  pos_chunks <- resolve_draw_chunk_positions(
    n_total_draws = n_total_draws,
    n_pat = n_pat,
    n_times = n_times,
    n_states = n_states,
    draw_chunk_size = draw_chunk_size
  )
  gamma_draws <- cache_borm_gamma_draws(fit, draw_ids, include_re)

  if (isTRUE(use_pure_r)) {
    prediction_cache <- if (is.null(p2_var)) {
      cache <- new.env(parent = emptyenv())
      cache$cursor <- 0L
      cache$X <- list()
      cache$Z <- list()
      cache
    } else {
      NULL
    }
    chunk_results <- vector("list", length(pos_chunks))
    for (ci in seq_along(pos_chunks)) {
      pos <- pos_chunks[[ci]]
      chunk_ids <- draw_ids[pos]
      if (!is.null(prediction_cache)) {
        prediction_cache$cursor <- 0L
      }
      arr <- soprob_markov_pure_r(
        model = model,
        newdata = newdata,
        times = times,
        settings = settings,
        include_re = include_re,
        n_draws = NULL,
        draw_indices = chunk_ids,
        gamma_draws = subset_cached_draw_matrix(gamma_draws, draw_ids, chunk_ids),
        prediction_cache = prediction_cache,
        n_draws_total = n_total_draws
      )
      chunk_results[[ci]] <- if (is.null(chunk_reducer)) {
        arr
      } else {
        chunk_reducer(arr, chunk_ids, pos)
      }
    }
    if (!is.null(chunk_reducer)) {
      return(list(
        chunks = chunk_results,
        draw_ids = draw_ids,
        n_successful = n_total_draws,
        times = times
      ))
    }
    return(assemble_4d_chunks(
      chunk_results,
      pos_chunks,
      n_total_draws,
      n_pat,
      n_times,
      n_states,
      list(draw_ids, rownames(newdata), times, ylevel_names)
    ))
  }

  # --- Compiled C++ Track 2 for `borm` (PO, 1-col & multi-col yde, Order 1 & 2) ---
  blocks <- borm_draw_blocks(fit)
  ns <- blocks$ns
  has_yde <- blocks$has_yde
  q <- blocks$q
  myde <- blocks$myde
  H <- blocks$H
  beta_cols <- blocks$beta_cols
  beta_names <- blocks$beta_names
  tau_cols <- blocks$tau_cols
  h_scale_1col <- if (has_yde && myde == 1L) H[, 1L] else numeric()
  contractions <- if (has_yde && myde > 1L) {
    yde_threshold_contractions(H, q)
  } else {
    NULL
  }

  u_draws_all <- if (isTRUE(include_re)) {
    id_var <- markov_require_id_var(fit, settings$id_var)
    borm_random_effect_matrix(
      fit,
      newdata,
      id_var,
      draw_ids,
      gamma_draws = gamma_draws
    )
  } else {
    NULL
  }

  all_draws <- fit$draws[draw_ids, , drop = FALSE]
  intercept_all <- all_draws[, blocks$alpha_cols, drop = FALSE]
  beta_all <- if (length(beta_cols) > 0L) {
    all_draws[, beta_cols, drop = FALSE]
  } else {
    NULL
  }
  tau_all <- if (has_yde) {
    all_draws[, tau_cols, drop = FALSE]
  } else {
    NULL
  }

  build_borm_X <- function(data_sub) {
    if (length(beta_cols) == 0L) {
      return(NULL)
    }
    X <- borm_design_matrix(fit, newdata = data_sub, second = FALSE)
    if (length(beta_names) > 0L) {
      missing_beta <- setdiff(beta_names, colnames(X))
      if (length(missing_beta) > 0L) {
        mostr_abort(
          "Could not match `borm` posterior coefficients to prediction ",
          "design columns. Missing columns: ",
          paste(utils::head(missing_beta, 10L), collapse = ", "),
          if (length(missing_beta) > 10L) " ..." else "",
          "."
        )
      }
      X <- X[, beta_names, drop = FALSE]
    }
    X
  }

  build_borm_Z <- function(data_sub) {
    if (!has_yde) {
      return(NULL)
    }
    Z <- borm_design_matrix(fit, newdata = data_sub, second = TRUE)
    if (ncol(Z) != q) {
      mostr_abort(
        "`borm` `yde` design matrix column count (",
        ncol(Z),
        ") does not match `qyde` (",
        q,
        ")."
      )
    }
    Z
  }

  borm_chunk_probs <- function(X, Z, pos, n_blocks, n_obs) {
    B <- length(pos)
    xb <- if (is.null(beta_all)) {
      matrix(0, nrow = B, ncol = n_obs)
    } else {
      tcrossprod(beta_all[pos, , drop = FALSE], X)
    }
    base_eta <- if (is.null(u_draws_all)) {
      xb
    } else if (n_blocks == 1L) {
      xb + u_draws_all[pos, , drop = FALSE]
    } else {
      xb + u_draws_all[pos, rep(seq_len(n_pat), times = n_blocks), drop = FALSE]
    }
    intercepts_chunk <- intercept_all[pos, , drop = FALSE]
    if (!has_yde) {
      return(borm_probabilities_native(
        base_eta = base_eta,
        intercepts = intercepts_chunk
      ))
    }
    tau_chunk <- tau_all[pos, , drop = FALSE]
    if (myde == 1L) {
      zt <- tcrossprod(tau_chunk, Z)
      return(borm_probabilities_native(
        base_eta = base_eta,
        intercepts = intercepts_chunk,
        threshold_eta = zt,
        threshold_scale = h_scale_1col
      ))
    }
    logits <- array(0, dim = c(B, n_obs, ns))
    for (m in seq_len(ns)) {
      gamma_z_m <- tau_chunk %*% contractions[[m]]
      logits[, , m] <- base_eta +
        intercepts_chunk[, m] +
        tcrossprod(gamma_z_m, Z)
    }
    logits_to_probs_draws_native(logits)
  }

  data_t1 <- assign_sop_visit(
    newdata,
    settings = settings,
    times = times,
    index = 1L,
    time_info = time_info
  )
  X_t1 <- build_borm_X(data_t1)
  Z_t1 <- build_borm_Z(data_t1)

  # Pre-build or cache 1st-order visit designs when total design bytes fit in
  # `mostr.execution_plan_max_bytes`; otherwise build one visit at a time.
  cache_order1 <- is.null(p2_var) && n_times >= 2L
  X_visits <- NULL
  Z_visits <- NULL
  edata_base <- NULL
  if (is.null(p2_var) && n_times >= 2L) {
    n_design_cols <- length(beta_cols) + if (has_yde) q else 0L
    est_bytes <- as.double(n_times - 1L) *
      as.double(n_pat * n_yna) *
      as.double(max(1L, n_design_cols)) *
      8
    cache_order1 <- is.finite(est_bytes) &&
      est_bytes <= execution_plan_max_bytes()
    edata_base <- data_t1[rep(seq_len(n_pat), times = n_yna), , drop = FALSE]
    edata_base[[p_var]] <- make_previous_state_column(
      states = yna,
      prototype = data_t1[[p_var]],
      n = n_pat,
      p_var = p_var
    )
    if (cache_order1) {
      X_visits <- if (length(beta_cols) > 0L) vector("list", n_times) else NULL
      Z_visits <- if (has_yde) vector("list", n_times) else NULL
      for (it in 2:n_times) {
        edata_it <- assign_sop_visit(
          edata_base,
          settings = settings,
          times = times,
          index = it,
          time_info = time_info
        )
        if (!is.null(X_visits)) {
          X_visits[[it]] <- build_borm_X(edata_it)
        }
        if (!is.null(Z_visits)) {
          Z_visits[[it]] <- build_borm_Z(edata_it)
        }
      }
    }
  }

  # Second-order setup.
  if (!is.null(p2_var)) {
    prev_idx <- match_state_indices(data_t1[[p_var]], ylevel_names, p_var)
    pair_grid <- expand.grid(
      h = seq_len(n_states),
      j = seq_len(n_states),
      KEEP.OUT.ATTRS = FALSE
    )
    n_pairs <- nrow(pair_grid)
    predictable_pair <- pair_grid$h %in%
      non_absorb_idx &
      pair_grid$j %in% non_absorb_idx
    budget_2nd <- mostr_option("second_order_working_bytes")
  }

  chunk_results <- vector("list", length(pos_chunks))
  multi_chunk <- length(pos_chunks) > 1L

  for (ci in seq_along(pos_chunks)) {
    pos <- pos_chunks[[ci]]
    chunk_ids <- draw_ids[pos]
    B <- length(pos)
    acc <- new_crossed_draw_accumulator(
      n_draws = n_total_draws,
      n_profiles = n_pat,
      unit = "posterior draws"
    )

    p_t1 <- borm_chunk_probs(X_t1, Z_t1, pos, n_blocks = 1L, n_obs = n_pat)
    check_no_na_values(p_t1, "the first SOP time point")
    acc <- accumulate_crossed_draw_indices(
      acc,
      p_t1,
      draw_indices = pos,
      time = times[1L],
      visit_index = 1L,
      partial = multi_chunk
    )
    if (any(acc$crossed_draws)) {
      abort_if_crossed_draws(acc, partial = multi_chunk)
    }

    P_chunk <- array(
      0,
      dim = c(B, n_pat, n_times, n_states),
      dimnames = list(chunk_ids, rownames(newdata), times, ylevel_names)
    )
    P_chunk[, , 1L, ] <- p_t1

    if (n_times >= 2L && is.null(p2_var)) {
      prev <- p_t1
      for (it in 2:n_times) {
        if (cache_order1) {
          X_it <- if (!is.null(X_visits)) X_visits[[it]] else NULL
          Z_it <- if (!is.null(Z_visits)) Z_visits[[it]] else NULL
        } else {
          edata_it <- assign_sop_visit(
            edata_base,
            settings = settings,
            times = times,
            index = it,
            time_info = time_info
          )
          X_it <- build_borm_X(edata_it)
          Z_it <- build_borm_Z(edata_it)
        }
        trans_probs <- borm_chunk_probs(
          X_it,
          Z_it,
          pos,
          n_blocks = n_yna,
          n_obs = n_pat * n_yna
        )
        check_no_na_values(trans_probs, paste0("SOP time point ", it))
        acc <- accumulate_crossed_draw_indices(
          acc,
          trans_probs,
          draw_indices = pos,
          time = times[it],
          visit_index = it,
          partial = multi_chunk
        )
        if (any(acc$crossed_draws)) {
          abort_if_crossed_draws(acc, partial = multi_chunk)
        }
        prev <- markov_update_draws_native(
          prev,
          trans_probs,
          non_absorb_idx,
          absorb_idx
        )
        P_chunk[, , it, ] <- prev
      }
    } else if (n_times >= 2L && !is.null(p2_var)) {
      joint_prev <- array(0, dim = c(B, n_pat, n_states, n_states))
      for (i in seq_len(n_pat)) {
        joint_prev[, i, prev_idx[i], ] <- p_t1[, i, ]
      }
      bytes_per_pair <- max(1, as.double(B) * as.double(n_pat) * as.double(n_states) * 8 * 3)
      pair_chunk_size <- bounded_chunk_size(budget_2nd, bytes_per_pair, n_pairs)

      for (it in 2:n_times) {
        data_time <- assign_sop_visit(
          data_t1,
          settings = settings,
          times = times,
          index = it,
          time_info = time_info
        )
        joint_current <- array(0, dim = c(B, n_pat, n_states, n_states))
        if (length(absorb_idx) > 0L) {
          joint_current <- joint_current +
            markov_update_second_order_draws_native(
              joint_prev,
              numeric(),
              integer(),
              integer(),
              absorb_idx
            )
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
        p_chunks <- split(
          active,
          ceiling(seq_along(active) / pair_chunk_size)
        )
        is_partial <- multi_chunk || length(p_chunks) > 1L

        for (p_chunk in p_chunks) {
          n_p <- length(p_chunk)
          edata <- data_time[rep(seq_len(n_pat), times = n_p), , drop = FALSE]
          edata[[p2_var]] <- make_previous_state_column(
            states = ylevel_names[pair_grid$h[p_chunk]],
            prototype = data_t1[[p2_var]],
            n = n_pat,
            p_var = p2_var
          )
          edata[[p_var]] <- make_previous_state_column(
            states = ylevel_names[pair_grid$j[p_chunk]],
            prototype = data_t1[[p_var]],
            n = n_pat,
            p_var = p_var
          )
          X_p <- build_borm_X(edata)
          Z_p <- build_borm_Z(edata)
          trans_probs <- borm_chunk_probs(
            X_p,
            Z_p,
            pos,
            n_blocks = n_p,
            n_obs = n_pat * n_p
          )
          check_no_na_values(
            trans_probs,
            paste0("second-order SOP time point ", it)
          )
          acc <- accumulate_crossed_draw_indices(
            acc,
            trans_probs,
            draw_indices = pos,
            time = times[it],
            visit_index = it,
            partial = is_partial
          )
          if (any(acc$crossed_draws)) {
            abort_if_crossed_draws(acc, partial = is_partial)
          }
          joint_current <- joint_current +
            markov_update_second_order_draws_native(
              joint_prev,
              trans_probs,
              pair_grid$h[p_chunk],
              pair_grid$j[p_chunk],
              integer()
            )
        }
        P_chunk[, , it, ] <- marginalize_second_order_draws(joint_current)
        joint_prev <- joint_current
      }
    }

    chunk_results[[ci]] <- if (is.null(chunk_reducer)) {
      P_chunk
    } else {
      chunk_reducer(P_chunk, chunk_ids, pos)
    }
  }

  if (!is.null(chunk_reducer)) {
    return(list(
      chunks = chunk_results,
      draw_ids = draw_ids,
      n_successful = n_total_draws,
      times = times
    ))
  }
  assemble_4d_chunks(
    chunk_results,
    pos_chunks,
    n_total_draws,
    n_pat,
    n_times,
    n_states,
    list(draw_ids, rownames(newdata), times, ylevel_names)
  )
}

# --- Track 2: Compiled C++ Frequentist MVN Draws (`orm` / `vglm`) ------------

predict_mvn_sops_draws_native <- function(
  model,
  newdata,
  times,
  settings,
  beta_draws,
  draw_chunk_size = NULL,
  workers = NULL,
  chunk_reducer = NULL
) {
  validate_fast_previous_state_support(model, settings)
  setup <- sop_plan_setup(
    model = model,
    newdata = newdata,
    times = times,
    settings = settings,
    rows_prepared = TRUE
  )
  n_total_draws <- nrow(beta_draws)
  draw_ids <- seq_len(n_total_draws)
  n_pat <- setup$n_pat
  n_times <- length(setup$times)
  n_states <- setup$n_states
  non_absorb_idx <- as.integer(setup$non_absorb_idx)
  absorb_idx <- as.integer(setup$absorb_idx)
  second_order <- setup$second_order

  pos_chunks <- resolve_draw_chunk_positions(
    n_total_draws = n_total_draws,
    n_pat = n_pat,
    n_times = n_times,
    n_states = n_states,
    draw_chunk_size = draw_chunk_size,
    workers = workers
  )

  X_init <- setup$design(setup$visit_rows(1L))
  mapper <- build_mvn_coef_mapper(
    fit = setup$fit,
    is_orm = setup$is_orm,
    col_names = setup$col_names,
    X_init = X_init
  )

  budget <- preflight_execution_plan_designs(
    n_pat = n_pat,
    n_times = n_times,
    rows_per_transition = n_pat * nrow(setup$previous_states),
    n_cols = length(setup$col_names),
    require_budget = FALSE
  )
  prebuild_designs <- is.finite(budget$design_bytes) &&
    budget$design_bytes <= budget$workspace_bytes

  X_transition <- NULL
  if (prebuild_designs && n_times >= 2L) {
    X_transition <- vector("list", n_times)
    for (it in 2:n_times) {
      X_transition[[it]] <- setup$build_transition_design(setup$visit_rows(it))
    }
  }

  prev_idx <- if (second_order) {
    match_state_indices(
      setup$newdata[[settings$p_var]],
      setup$y_levels,
      settings$p_var
    )
  } else {
    NULL
  }
  older <- if (second_order) {
    as.integer(setup$previous_states[[settings$p2_var]])
  } else {
    NULL
  }
  current <- if (second_order) {
    as.integer(setup$previous_states[[settings$p_var]])
  } else {
    NULL
  }
  budget_2nd <- if (second_order) {
    min(budget$workspace_bytes, mostr_option("second_order_working_bytes"))
  } else {
    NULL
  }

  run_chunk <- function(ci) {
    pos <- pos_chunks[[ci]]
    chunk_ids <- draw_ids[pos]
    B <- length(pos)
    mapped <- mapper$map_chunk(beta_draws[pos, , drop = FALSE])
    acc <- new_crossed_draw_accumulator(
      n_draws = n_total_draws,
      n_profiles = n_pat,
      unit = "simulation draws"
    )

    p_t1 <- mvn_chunk_probabilities(X_init, mapped, mapper)
    check_no_na_values(p_t1, "the first SOP time point")
    acc <- accumulate_crossed_draw_indices(
      acc,
      p_t1,
      draw_indices = pos,
      time = setup$times[1L],
      visit_index = 1L
    )

    P_chunk <- array(
      0,
      dim = c(B, n_pat, n_times, n_states),
      dimnames = list(chunk_ids, rownames(newdata), setup$times, setup$y_levels)
    )
    P_chunk[, , 1L, ] <- p_t1

    if (n_times >= 2L && !second_order) {
      prev <- p_t1
      for (it in 2:n_times) {
        X_it <- if (!is.null(X_transition)) {
          X_transition[[it]]
        } else {
          setup$build_transition_design(setup$visit_rows(it))
        }
        trans_probs <- mvn_chunk_probabilities(X_it, mapped, mapper)
        check_no_na_values(trans_probs, paste0("SOP time point ", it))
        acc <- accumulate_crossed_draw_indices(
          acc,
          trans_probs,
          draw_indices = pos,
          time = setup$times[it],
          visit_index = it
        )
        prev <- markov_update_draws_native(
          prev,
          trans_probs,
          non_absorb_idx,
          absorb_idx
        )
        P_chunk[, , it, ] <- prev
      }
    } else if (n_times >= 2L && second_order) {
      joint_prev <- array(0, dim = c(B, n_pat, n_states, n_states))
      for (i in seq_len(n_pat)) {
        joint_prev[, i, prev_idx[i], ] <- p_t1[, i, ]
      }
      n_pairs <- length(older)
      bytes_per_pair <- max(
        1,
        as.double(B) * as.double(n_pat) * as.double(n_states) * 8 * 3
      )
      pair_chunk_size <- bounded_chunk_size(budget_2nd, bytes_per_pair, n_pairs)
      pair_chunks <- split(
        seq_len(n_pairs),
        ceiling(seq_len(n_pairs) / pair_chunk_size)
      )

      for (it in 2:n_times) {
        if (!is.null(X_transition) && length(pair_chunks) == 1L) {
          trans_probs <- mvn_chunk_probabilities(
            X_transition[[it]],
            mapped,
            mapper
          )
          check_no_na_values(
            trans_probs,
            paste0("second-order SOP time point ", it)
          )
          acc <- accumulate_crossed_draw_indices(
            acc,
            trans_probs,
            draw_indices = pos,
            time = setup$times[it],
            visit_index = it
          )
          joint_current <- markov_update_second_order_draws_native(
            joint_prev,
            trans_probs,
            older,
            current,
            absorb_idx
          )
        } else {
          data_visit <- if (is.null(X_transition)) {
            setup$visit_rows(it)
          } else {
            NULL
          }
          joint_current <- array(0, dim = c(B, n_pat, n_states, n_states))
          if (length(absorb_idx) > 0L) {
            joint_current <- joint_current +
              markov_update_second_order_draws_native(
                joint_prev,
                numeric(),
                integer(),
                integer(),
                absorb_idx
              )
          }
          for (p_idx in pair_chunks) {
            X_p <- if (!is.null(X_transition)) {
              row_blocks <- unlist(
                lapply(p_idx, function(k) (k - 1L) * n_pat + seq_len(n_pat)),
                use.names = FALSE
              )
              X_transition[[it]][row_blocks, , drop = FALSE]
            } else {
              setup$build_transition_design(data_visit, combinations = p_idx)
            }
            trans_probs <- mvn_chunk_probabilities(X_p, mapped, mapper)
            check_no_na_values(
              trans_probs,
              paste0("second-order SOP time point ", it)
            )
            acc <- accumulate_crossed_draw_indices(
              acc,
              trans_probs,
              draw_indices = pos,
              time = setup$times[it],
              visit_index = it
            )
            joint_current <- joint_current +
              markov_update_second_order_draws_native(
                joint_prev,
                trans_probs,
                older[p_idx],
                current[p_idx],
                integer()
              )
          }
        }
        P_chunk[, , it, ] <- marginalize_second_order_draws(joint_current)
        joint_prev <- joint_current
      }
    }

    if (any(acc$crossed_draws)) {
      return(list(value = NULL, accumulator = acc))
    }
    value <- if (is.null(chunk_reducer)) {
      P_chunk
    } else {
      chunk_reducer(P_chunk, chunk_ids, pos)
    }
    list(value = value, accumulator = acc)
  }

  chunk_outputs <- run_draw_chunks(
    n_chunks = length(pos_chunks),
    chunk_fn = run_chunk,
    workers = workers
  )

  merged_acc <- merge_crossed_draw_accumulators(
    lapply(chunk_outputs, `[[`, "accumulator")
  )
  abort_if_crossed_draws(merged_acc)

  chunk_values <- lapply(chunk_outputs, `[[`, "value")
  if (!is.null(chunk_reducer)) {
    return(list(
      chunks = chunk_values,
      draw_ids = draw_ids,
      n_successful = n_total_draws,
      times = setup$times
    ))
  }
  assemble_4d_chunks(
    chunk_values,
    pos_chunks,
    n_total_draws,
    n_pat,
    n_times,
    n_states,
    list(draw_ids, rownames(newdata), setup$times, setup$y_levels)
  )
}

# --- Track 2: Pure-R Frequentist MVN Draws (`use_r_engine = TRUE` or custom) -

predict_mvn_sops_draws_pure_r <- function(
  model,
  newdata,
  times,
  settings,
  beta_draws,
  draw_chunk_size = NULL,
  workers = NULL,
  chunk_reducer = NULL
) {
  n_total_draws <- nrow(beta_draws)
  draw_ids <- seq_len(n_total_draws)
  n_pat <- nrow(newdata)
  time_res <- resolve_sop_times(
    model,
    newdata,
    times,
    settings$time_var,
    default = "unique"
  )
  resolved_times <- time_res$times
  n_times <- length(resolved_times)
  ylevel_names <- as_state_labels(settings$y_levels)
  n_states <- length(ylevel_names)

  pos_chunks <- resolve_draw_chunk_positions(
    n_total_draws = n_total_draws,
    n_pat = n_pat,
    n_times = n_times,
    n_states = n_states,
    draw_chunk_size = draw_chunk_size,
    workers = workers
  )

  run_chunk <- function(ci) {
    pos <- pos_chunks[[ci]]
    per_draw <- vector("list", length(pos))
    crossed_list <- vector("list", length(pos))
    ok_local <- integer()

    for (k in seq_along(pos)) {
      d <- pos[k]
      res <- run_draw_recording_crossings(function() {
        tryCatch(
          {
            model_d <- set_coef(model, beta_draws[d, ])
            soprob_markov_pure_r(
              model = model_d,
              newdata = newdata,
              times = resolved_times,
              settings = settings
            )
          },
          error = function(e) {
            rethrow_crossed_thresholds(e)
            warning(
              "soprob_markov failed in draw ",
              d,
              ": ",
              conditionMessage(e),
              call. = FALSE
            )
            NULL
          }
        )
      })
      if (inherits(res, "mostr_crossed_threshold_draw")) {
        crossed_list[[k]] <- res
      } else if (!is.null(res)) {
        per_draw[[k]] <- res
        ok_local <- c(ok_local, k)
      }
    }

    if (any(vapply(crossed_list, Negate(is.null), logical(1)))) {
      return(list(
        value = NULL,
        ok_ids = integer(),
        crossed = crossed_list,
        pos = pos
      ))
    }
    if (length(ok_local) == 0L) {
      return(list(
        value = NULL,
        ok_ids = integer(),
        crossed = crossed_list,
        pos = pos
      ))
    }

    ok_pos <- pos[ok_local]
    ok_ids <- draw_ids[ok_pos]
    arr <- array(
      0,
      dim = c(length(ok_local), n_pat, n_times, n_states),
      dimnames = list(ok_ids, rownames(newdata), resolved_times, ylevel_names)
    )
    for (idx in seq_along(ok_local)) {
      arr[idx, , , ] <- per_draw[[ok_local[idx]]]
    }
    value <- if (is.null(chunk_reducer)) {
      arr
    } else {
      chunk_reducer(arr, ok_ids, ok_pos)
    }
    list(value = value, ok_ids = ok_ids, crossed = crossed_list, pos = pos)
  }

  chunk_outputs <- run_draw_chunks(
    n_chunks = length(pos_chunks),
    chunk_fn = run_chunk,
    workers = workers
  )

  # Report crossed cut-points across all draws if any draw crossed.
  all_crossed <- vector("list", n_total_draws)
  for (out in chunk_outputs) {
    for (k in seq_along(out$pos)) {
      if (!is.null(out$crossed[[k]])) {
        all_crossed[[out$pos[k]]] <- out$crossed[[k]]
      }
    }
  }
  stop_crossed_threshold_draws(all_crossed, "simulation draws", "draw")

  ok_ids <- unlist(lapply(chunk_outputs, `[[`, "ok_ids"), use.names = FALSE)
  if (length(ok_ids) == 0L) {
    mostr_abort("All simulation draws failed.")
  }

  non_null_chunks <- Filter(
    Negate(is.null),
    lapply(chunk_outputs, `[[`, "value")
  )
  if (!is.null(chunk_reducer)) {
    return(list(
      chunks = non_null_chunks,
      draw_ids = ok_ids,
      n_successful = length(ok_ids),
      times = resolved_times
    ))
  }

  out_arr <- array(
    0,
    dim = c(length(ok_ids), n_pat, n_times, n_states),
    dimnames = list(ok_ids, rownames(newdata), resolved_times, ylevel_names)
  )
  cursor <- 1L
  for (chunk_arr in non_null_chunks) {
    n_c <- dim(chunk_arr)[1L]
    out_arr[cursor:(cursor + n_c - 1L), , , ] <- chunk_arr
    cursor <- cursor + n_c
  }
  out_arr
}

assemble_4d_chunks <- function(
  chunk_arrays,
  pos_chunks,
  n_total_draws,
  n_pat,
  n_times,
  n_states,
  dimnames_list
) {
  if (length(chunk_arrays) == 1L) {
    out <- chunk_arrays[[1L]]
    dimnames(out) <- dimnames_list
    return(out)
  }
  out <- array(
    0,
    dim = c(n_total_draws, n_pat, n_times, n_states),
    dimnames = dimnames_list
  )
  for (ci in seq_along(pos_chunks)) {
    out[pos_chunks[[ci]], , , ] <- chunk_arrays[[ci]]
  }
  out
}
