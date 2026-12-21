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
      expected_coef <- M + p_x + q * myde
      return(list(
        po = FALSE,
        kind = "orm_yde",
        M = M,
        intercept = intercept,
        x_cols = x_cols,
        z_cols = z_cols,
        H = H,
        myde = myde,
        q = q,
        h_scale_1col = if (myde == 1L) H[, 1L] else numeric(),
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
          list(
            intercepts = beta_chunk[, seq_len(M), drop = FALSE],
            x_slopes = if (p_x > 0L) {
              beta_chunk[, M + seq_len(p_x), drop = FALSE]
            } else {
              NULL
            },
            tau = beta_chunk[,
              seq.int(M + p_x + 1L, expected_coef),
              drop = FALSE
            ]
          )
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
mvn_chunk_probabilities <- function(
  X,
  mapped,
  mapper,
  n_threads = mostr_resolve_threads(use_option = TRUE)
) {
  if (isTRUE(mapper$po)) {
    B <- nrow(mapped$intercepts)
    base_eta <- if (length(mapper$slope_cols) == 0L) {
      matrix(0, nrow = B, ncol = nrow(X))
    } else {
      X_slopes <- X[, mapper$slope_cols, drop = FALSE]
      tcrossprod(mapped$slopes, X_slopes)
    }
    return(borm_probabilities_native(
      base_eta,
      mapped$intercepts,
      n_threads = n_threads
    ))
  }
  if (identical(mapper$kind, "orm_yde")) {
    B <- nrow(mapped$intercepts)
    n_obs <- nrow(X)
    M <- mapper$M
    base_eta <- if (is.null(mapped$x_slopes)) {
      matrix(0, nrow = B, ncol = n_obs)
    } else {
      tcrossprod(mapped$x_slopes, X[, mapper$x_cols, drop = FALSE])
    }
    Z <- X[, mapper$z_cols, drop = FALSE]
    if (mapper$myde == 1L) {
      zt <- tcrossprod(mapped$tau, Z)
      return(borm_probabilities_native(
        base_eta = base_eta,
        intercepts = mapped$intercepts,
        threshold_eta = zt,
        threshold_scale = mapper$h_scale_1col,
        n_threads = n_threads
      ))
    }
    q <- mapper$q
    myde <- mapper$myde
    H <- mapper$H
    zt_list <- lapply(seq_len(myde), function(r) {
      tau_r <- mapped$tau[, (r - 1L) * q + seq_len(q), drop = FALSE]
      tcrossprod(tau_r, Z)
    })
    logits <- array(0, dim = c(B, n_obs, M))
    for (m in seq_len(M)) {
      eta_m <- base_eta + mapped$intercepts[, m]
      for (r in seq_len(myde)) {
        h_mr <- H[m, r]
        if (h_mr != 0) {
          eta_m <- eta_m + h_mr * zt_list[[r]]
        }
      }
      logits[, , m] <- eta_m
    }
    return(logits_to_probs_draws_native(logits, n_threads = n_threads))
  }
  M <- mapper$M
  B <- nrow(mapped[[1L]])
  n_obs <- nrow(X)
  logits <- array(0, dim = c(B, n_obs, M))
  for (m in seq_len(M)) {
    logits[, , m] <- tcrossprod(mapped[[m]], X)
  }
  logits_to_probs_draws_native(logits, n_threads = n_threads)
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
  n_draws = NULL,
  seed = NULL,
  draw_chunk_size = NULL,
  workers = NULL,
  rows_prepared = FALSE,
  chunk_reducer = NULL,
  drop_crossed = FALSE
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
      workers = workers,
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
      chunk_reducer = chunk_reducer,
      drop_crossed = drop_crossed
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
    chunk_reducer = chunk_reducer,
    drop_crossed = drop_crossed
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
  n_draws = NULL,
  seed = NULL,
  draw_chunk_size = NULL,
  workers = NULL,
  chunk_reducer = NULL,
  use_pure_r = FALSE,
  allow_split = TRUE,
  allow_dedup = TRUE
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
  n_threads <- mostr_resolve_threads(
    workers = workers,
    use_option = is.null(workers)
  )
  dedup <- if (isTRUE(allow_dedup)) {
    deduplicate_sop_profiles(
      model = model,
      data = newdata,
      settings = settings,
      include_re = include_re
    )
  } else {
    NULL
  }
  is_reduced <- !is.null(dedup) && dedup$n_unique < n_pat
  newdata_u <- if (is_reduced) {
    newdata[dedup$first_idx, , drop = FALSE]
  } else {
    newdata
  }
  n_pat_run <- nrow(newdata_u)

  # Fast path: unified 1st-order split-design C++ kernel.
  if (isTRUE(allow_split) && is.null(p2_var)) {
    split_plan <- build_sop_split_plan(
      model = model,
      newdata_u = newdata_u,
      times = times,
      settings = settings,
      rows_prepared = TRUE,
      require_budget = TRUE
    )
    if (!is.null(split_plan)) {
      re_all <- if (isTRUE(include_re)) {
        id_var <- markov_require_id_var(fit, settings$id_var)
        t(borm_random_effect_matrix(
          fit,
          newdata_u,
          id_var,
          draw_ids,
          gamma_draws = gamma_draws
        ))
      } else {
        NULL
      }
      split_failed <- FALSE
      chunk_results <- vector("list", length(pos_chunks))
      for (ci in seq_along(pos_chunks)) {
        pos <- pos_chunks[[ci]]
        chunk_ids <- draw_ids[pos]
        re_chunk <- if (is.null(re_all)) {
          matrix(numeric(), nrow = 0L, ncol = 0L)
        } else {
          re_all[, pos, drop = FALSE]
        }
        res <- run_sop_split_plan(
          split_plan = split_plan,
          model = model,
          draw_indices = chunk_ids,
          re_offset_init = re_chunk,
          re_offset_chain = re_chunk,
          n_threads = n_threads
        )
        if (any(res$has_na) || any(res$crossed_draws)) {
          split_failed <- TRUE
          break
        }
        P_chunk <- if (is_reduced) {
          res$values[, dedup$map, , , drop = FALSE]
        } else {
          res$values
        }
        dimnames(P_chunk) <- list(
          chunk_ids,
          rownames(newdata),
          split_plan$times,
          ylevel_names
        )
        chunk_results[[ci]] <- if (is.null(chunk_reducer)) {
          P_chunk
        } else {
          chunk_reducer(P_chunk, chunk_ids, pos)
        }
      }
      if (!split_failed) {
        if (!is.null(chunk_reducer)) {
          return(list(
            chunks = chunk_results,
            draw_ids = draw_ids,
            n_successful = n_total_draws,
            times = split_plan$times
          ))
        }
        return(assemble_4d_chunks(
          chunk_results,
          pos_chunks,
          n_total_draws,
          n_pat,
          n_times,
          n_states,
          list(draw_ids, rownames(newdata), split_plan$times, ylevel_names)
        ))
      }
      # Crossed thresholds or NAs: re-run non-split on full `newdata` for exact
      # profile counts, chunked lower-bound reporting, and NA visit context.
      return(predict_borm_sops_draws(
        model = model,
        newdata = newdata,
        times = times,
        settings = settings,
        draw_indices = draw_ids,
        include_re = include_re,
        n_draws = n_draws,
        seed = seed,
        draw_chunk_size = draw_chunk_size,
        workers = workers,
        chunk_reducer = chunk_reducer,
        use_pure_r = FALSE,
        allow_split = FALSE,
        allow_dedup = FALSE
      ))
    }
  }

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

  u_draws_all <- if (isTRUE(include_re)) {
    id_var <- markov_require_id_var(fit, settings$id_var)
    borm_random_effect_matrix(
      fit,
      newdata_u,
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
      xb + u_draws_all[pos, rep(seq_len(n_pat_run), times = n_blocks), drop = FALSE]
    }
    intercepts_chunk <- intercept_all[pos, , drop = FALSE]
    if (!has_yde) {
      return(borm_probabilities_native(
        base_eta = base_eta,
        intercepts = intercepts_chunk,
        n_threads = n_threads
      ))
    }
    tau_chunk <- tau_all[pos, , drop = FALSE]
    if (myde == 1L) {
      zt <- tcrossprod(tau_chunk, Z)
      return(borm_probabilities_native(
        base_eta = base_eta,
        intercepts = intercepts_chunk,
        threshold_eta = zt,
        threshold_scale = h_scale_1col,
        n_threads = n_threads
      ))
    }
    zt_list <- lapply(seq_len(myde), function(r) {
      tau_r <- tau_chunk[, (r - 1L) * q + seq_len(q), drop = FALSE]
      tcrossprod(tau_r, Z)
    })
    logits <- array(0, dim = c(B, n_obs, ns))
    for (m in seq_len(ns)) {
      eta_m <- base_eta + intercepts_chunk[, m]
      for (r in seq_len(myde)) {
        h_mr <- H[m, r]
        if (h_mr != 0) {
          eta_m <- eta_m + h_mr * zt_list[[r]]
        }
      }
      logits[, , m] <- eta_m
    }
    logits_to_probs_draws_native(logits, n_threads = n_threads)
  }

  data_t1 <- assign_sop_visit(
    newdata_u,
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
      as.double(n_pat_run * n_yna) *
      as.double(max(1L, n_design_cols)) *
      8
    cache_order1 <- is.finite(est_bytes) &&
      est_bytes <= execution_plan_max_bytes()
    edata_base <- data_t1[rep(seq_len(n_pat_run), times = n_yna), , drop = FALSE]
    edata_base[[p_var]] <- make_previous_state_column(
      states = yna,
      prototype = data_t1[[p_var]],
      n = n_pat_run,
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

  run_non_split_borm <- function() {
    chunk_results <- vector("list", length(pos_chunks))
    multi_chunk <- length(pos_chunks) > 1L

    for (ci in seq_along(pos_chunks)) {
      pos <- pos_chunks[[ci]]
      chunk_ids <- draw_ids[pos]
      B <- length(pos)
      acc <- new_crossed_draw_accumulator(
        n_draws = n_total_draws,
        n_profiles = n_pat_run,
        unit = "posterior draws"
      )

      p_t1 <- borm_chunk_probs(X_t1, Z_t1, pos, n_blocks = 1L, n_obs = n_pat_run)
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

      P_chunk_u <- array(0, dim = c(B, n_pat_run, n_times, n_states))
      P_chunk_u[, , 1L, ] <- p_t1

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
            n_obs = n_pat_run * n_yna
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
            absorb_idx,
            n_threads = n_threads
          )
          P_chunk_u[, , it, ] <- prev
        }
      } else if (n_times >= 2L && !is.null(p2_var)) {
        joint_prev <- array(0, dim = c(B, n_pat_run, n_states, n_states))
        for (i in seq_len(n_pat_run)) {
          joint_prev[, i, prev_idx[i], ] <- p_t1[, i, ]
        }
        bytes_per_pair <- max(
          1,
          as.double(B) * as.double(n_pat_run) * as.double(n_states) * 8 * 3
        )
        pair_chunk_size <- bounded_chunk_size(budget_2nd, bytes_per_pair, n_pairs)

        for (it in 2:n_times) {
          data_time <- assign_sop_visit(
            data_t1,
            settings = settings,
            times = times,
            index = it,
            time_info = time_info
          )
          joint_current <- array(0, dim = c(B, n_pat_run, n_states, n_states))
          if (length(absorb_idx) > 0L) {
            joint_current <- joint_current +
              markov_update_second_order_draws_native(
                joint_prev,
                numeric(),
                integer(),
                integer(),
                absorb_idx,
                n_threads = n_threads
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
            edata <- data_time[rep(seq_len(n_pat_run), times = n_p), , drop = FALSE]
            edata[[p2_var]] <- make_previous_state_column(
              states = ylevel_names[pair_grid$h[p_chunk]],
              prototype = data_t1[[p2_var]],
              n = n_pat_run,
              p_var = p2_var
            )
            edata[[p_var]] <- make_previous_state_column(
              states = ylevel_names[pair_grid$j[p_chunk]],
              prototype = data_t1[[p_var]],
              n = n_pat_run,
              p_var = p_var
            )
            X_p <- build_borm_X(edata)
            Z_p <- build_borm_Z(edata)
            trans_probs <- borm_chunk_probs(
              X_p,
              Z_p,
              pos,
              n_blocks = n_p,
              n_obs = n_pat_run * n_p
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
                integer(),
                n_threads = n_threads
              )
          }
          P_chunk_u[, , it, ] <- marginalize_second_order_draws(joint_current)
          joint_prev <- joint_current
        }
      }

      P_chunk <- if (is_reduced) {
        P_chunk_u[, dedup$map, , , drop = FALSE]
      } else {
        P_chunk_u
      }
      dimnames(P_chunk) <- list(
        chunk_ids,
        rownames(newdata),
        times,
        ylevel_names
      )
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

  if (is_reduced) {
    tryCatch(
      run_non_split_borm(),
      mostr_crossed_thresholds = function(e) {
        predict_borm_sops_draws(
          model = model,
          newdata = newdata,
          times = times,
          settings = settings,
          draw_indices = draw_ids,
          include_re = include_re,
          n_draws = n_draws,
          seed = seed,
          draw_chunk_size = draw_chunk_size,
          workers = workers,
          chunk_reducer = chunk_reducer,
          use_pure_r = FALSE,
          allow_split = FALSE,
          allow_dedup = FALSE
        )
      }
    )
  } else {
    run_non_split_borm()
  }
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
  chunk_reducer = NULL,
  allow_split = TRUE,
  allow_dedup = TRUE,
  drop_crossed = FALSE
) {
  validate_fast_previous_state_support(model, settings)
  n_threads <- mostr_resolve_threads(
    workers = workers,
    use_option = is.null(workers)
  )
  n_pat_orig <- nrow(newdata)
  dedup <- if (isTRUE(allow_dedup)) {
    deduplicate_sop_profiles(model = model, data = newdata, settings = settings)
  } else {
    NULL
  }
  is_reduced <- !is.null(dedup) && dedup$n_unique < n_pat_orig
  newdata_u <- if (is_reduced) {
    newdata[dedup$first_idx, , drop = FALSE]
  } else {
    newdata
  }

  n_total_draws <- nrow(beta_draws)
  draw_ids <- seq_len(n_total_draws)

  # Fast path: unified 1st-order split-design C++ kernel with OpenMP across draws.
  if (isTRUE(allow_split) && is.null(settings$p2_var)) {
    split_plan <- build_sop_split_plan(
      model = model,
      newdata_u = newdata_u,
      times = times,
      settings = settings,
      rows_prepared = TRUE,
      require_budget = TRUE
    )
    if (!is.null(split_plan)) {
      n_times_s <- length(split_plan$times)
      n_states_s <- split_plan$n_states
      pos_chunks <- resolve_draw_chunk_positions(
        n_total_draws = n_total_draws,
        n_pat = n_pat_orig,
        n_times = n_times_s,
        n_states = n_states_s,
        draw_chunk_size = draw_chunk_size
      )
      split_failed <- FALSE
      crossed_flags <- logical(n_total_draws)
      chunk_values <- vector("list", length(pos_chunks))
      for (ci in seq_along(pos_chunks)) {
        pos <- pos_chunks[[ci]]
        chunk_ids <- draw_ids[pos]
        res <- run_sop_split_plan(
          split_plan = split_plan,
          model = model,
          beta_draws = beta_draws[pos, , drop = FALSE],
          n_threads = n_threads
        )
        if (any(res$has_na) || (!isTRUE(drop_crossed) && any(res$crossed_draws))) {
          split_failed <- TRUE
          break
        }
        if (isTRUE(drop_crossed) && any(res$crossed_draws)) {
          crossed_flags[pos] <- as.logical(res$crossed_draws)
          res$values[res$crossed_draws, , , ] <- NA_real_
        }
        P_chunk <- if (is_reduced) {
          res$values[, dedup$map, , , drop = FALSE]
        } else {
          res$values
        }
        dimnames(P_chunk) <- list(
          chunk_ids,
          rownames(newdata),
          split_plan$times,
          split_plan$y_levels
        )
        chunk_values[[ci]] <- if (is.null(chunk_reducer)) {
          P_chunk
        } else {
          chunk_reducer(P_chunk, chunk_ids, pos)
        }
      }
      if (!split_failed) {
        if (!is.null(chunk_reducer)) {
          return(list(
            chunks = chunk_values,
            draw_ids = draw_ids,
            n_successful = sum(!crossed_flags),
            crossed_draws = crossed_flags,
            times = split_plan$times
          ))
        }
        out_arr <- assemble_4d_chunks(
          chunk_values,
          pos_chunks,
          n_total_draws,
          n_pat_orig,
          n_times_s,
          n_states_s,
          list(draw_ids, rownames(newdata), split_plan$times, split_plan$y_levels)
        )
        if (isTRUE(drop_crossed)) {
          attr(out_arr, "crossed_draws") <- crossed_flags
        }
        return(out_arr)
      }
      return(predict_mvn_sops_draws_native(
        model = model,
        newdata = newdata,
        times = times,
        settings = settings,
        beta_draws = beta_draws,
        draw_chunk_size = draw_chunk_size,
        workers = workers,
        chunk_reducer = chunk_reducer,
        allow_split = FALSE,
        allow_dedup = FALSE,
        drop_crossed = drop_crossed
      ))
    }
  }

  setup <- sop_plan_setup(
    model = model,
    newdata = newdata_u,
    times = times,
    settings = settings,
    rows_prepared = TRUE
  )
  n_pat <- setup$n_pat
  n_times <- length(setup$times)
  n_states <- setup$n_states
  non_absorb_idx <- as.integer(setup$non_absorb_idx)
  absorb_idx <- as.integer(setup$absorb_idx)
  second_order <- setup$second_order

  # Chunk by memory only; OpenMP parallelizes across draws inside each chunk
  # without spawning `future.callr::callr` R processes.
  pos_chunks <- resolve_draw_chunk_positions(
    n_total_draws = n_total_draws,
    n_pat = n_pat_orig,
    n_times = n_times,
    n_states = n_states,
    draw_chunk_size = draw_chunk_size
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

    p_t1 <- mvn_chunk_probabilities(
      X_init,
      mapped,
      mapper,
      n_threads = n_threads
    )
    check_no_na_values(p_t1, "the first SOP time point")
    acc <- accumulate_crossed_draw_indices(
      acc,
      p_t1,
      draw_indices = pos,
      time = setup$times[1L],
      visit_index = 1L
    )

    P_chunk_u <- array(0, dim = c(B, n_pat, n_times, n_states))
    P_chunk_u[, , 1L, ] <- p_t1

    if (n_times >= 2L && !second_order) {
      prev <- p_t1
      for (it in 2:n_times) {
        X_it <- if (!is.null(X_transition)) {
          X_transition[[it]]
        } else {
          setup$build_transition_design(setup$visit_rows(it))
        }
        trans_probs <- mvn_chunk_probabilities(
          X_it,
          mapped,
          mapper,
          n_threads = n_threads
        )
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
          absorb_idx,
          n_threads = n_threads
        )
        P_chunk_u[, , it, ] <- prev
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
            mapper,
            n_threads = n_threads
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
            absorb_idx,
            n_threads = n_threads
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
                absorb_idx,
                n_threads = n_threads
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
            trans_probs <- mvn_chunk_probabilities(
              X_p,
              mapped,
              mapper,
              n_threads = n_threads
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
            joint_current <- joint_current +
              markov_update_second_order_draws_native(
                joint_prev,
                trans_probs,
                older[p_idx],
                current[p_idx],
                integer(),
                n_threads = n_threads
              )
          }
        }
        P_chunk_u[, , it, ] <- marginalize_second_order_draws(joint_current)
        joint_prev <- joint_current
      }
    }

    if (any(acc$crossed_draws) && !isTRUE(drop_crossed)) {
      return(list(value = NULL, accumulator = acc))
    }
    if (isTRUE(drop_crossed) && any(acc$crossed_draws[pos])) {
      P_chunk_u[acc$crossed_draws[pos], , , ] <- NA_real_
    }
    P_chunk <- if (is_reduced) {
      P_chunk_u[, dedup$map, , , drop = FALSE]
    } else {
      P_chunk_u
    }
    dimnames(P_chunk) <- list(
      chunk_ids,
      rownames(newdata),
      setup$times,
      setup$y_levels
    )
    value <- if (is.null(chunk_reducer)) {
      P_chunk
    } else {
      chunk_reducer(P_chunk, chunk_ids, pos)
    }
    list(value = value, accumulator = acc)
  }

  chunk_outputs <- lapply(seq_along(pos_chunks), run_chunk)

  merged_acc <- merge_crossed_draw_accumulators(
    lapply(chunk_outputs, `[[`, "accumulator")
  )
  if (any(merged_acc$crossed_draws) && !isTRUE(drop_crossed)) {
    if (is_reduced) {
      return(predict_mvn_sops_draws_native(
        model = model,
        newdata = newdata,
        times = times,
        settings = settings,
        beta_draws = beta_draws,
        draw_chunk_size = draw_chunk_size,
        workers = workers,
        chunk_reducer = chunk_reducer,
        allow_split = FALSE,
        allow_dedup = FALSE
      ))
    }
    abort_if_crossed_draws(merged_acc)
  }

  chunk_values <- lapply(chunk_outputs, `[[`, "value")
  if (!is.null(chunk_reducer)) {
    return(list(
      chunks = chunk_values,
      draw_ids = draw_ids,
      n_successful = sum(!merged_acc$crossed_draws),
      crossed_draws = merged_acc$crossed_draws,
      times = setup$times
    ))
  }
  out_arr <- assemble_4d_chunks(
    chunk_values,
    pos_chunks,
    n_total_draws,
    n_pat_orig,
    n_times,
    n_states,
    list(draw_ids, rownames(newdata), setup$times, setup$y_levels)
  )
  if (isTRUE(drop_crossed)) {
    attr(out_arr, "crossed_draws") <- merged_acc$crossed_draws
  }
  out_arr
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
  chunk_reducer = NULL,
  drop_crossed = FALSE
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

    if (!isTRUE(drop_crossed) && any(vapply(crossed_list, Negate(is.null), logical(1)))) {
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

  # Report crossed cut-points across all draws if any draw crossed (unless
  # caller requested dropping crossed MVN draws).
  all_crossed <- vector("list", n_total_draws)
  crossed_flags <- logical(n_total_draws)
  for (out in chunk_outputs) {
    for (k in seq_along(out$pos)) {
      if (!is.null(out$crossed[[k]])) {
        all_crossed[[out$pos[k]]] <- out$crossed[[k]]
        crossed_flags[out$pos[k]] <- TRUE
      }
    }
  }
  if (!isTRUE(drop_crossed)) {
    stop_crossed_threshold_draws(all_crossed, "simulation draws", "draw")
  }

  ok_ids <- unlist(lapply(chunk_outputs, `[[`, "ok_ids"), use.names = FALSE)
  if (length(ok_ids) == 0L && (!isTRUE(drop_crossed) || !any(crossed_flags))) {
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
      crossed_draws = crossed_flags,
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
  if (isTRUE(drop_crossed)) {
    attr(out_arr, "crossed_draws") <- crossed_flags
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

# --- Post-Visit-1 Starting-State Collapse & Grouped Average Draw Matrix ------

# Collapse visit-1 probabilities `[B, U_init, K]` across starting states into
# `[B, U_chain, K]` chains using weights summing to 1 per chain.
collapse_visit1_order1 <- function(
  p_t1_init,
  init_to_chain,
  init_weights,
  U_chain
) {
  dims <- dim(p_t1_init)
  B <- dims[1L]
  U_init <- dims[2L]
  K <- dims[3L]
  mat <- matrix(aperm(p_t1_init, c(2L, 1L, 3L)), nrow = U_init) * init_weights
  collapsed <- rowsum(mat, init_to_chain, reorder = TRUE)
  aperm(array(collapsed, dim = c(U_chain, B, K)), c(2L, 1L, 3L))
}

# Collapse visit-1 probabilities `[B, U_init, K]` and starting states `prev_idx`
# into second-order joint state tensor `[B, U_chain, K, K]`.
collapse_visit1_order2 <- function(
  p_t1_init,
  prev_idx,
  init_to_chain,
  init_weights,
  U_chain
) {
  dims <- dim(p_t1_init)
  B <- dims[1L]
  K <- dims[3L]
  joint <- array(0, dim = c(B, U_chain, K, K))
  for (h in unique(prev_idx)) {
    u_h <- which(prev_idx == h)
    sub <- p_t1_init[, u_h, , drop = FALSE]
    mat_h <- matrix(aperm(sub, c(2L, 1L, 3L)), nrow = length(u_h)) *
      init_weights[u_h]
    c_h <- init_to_chain[u_h]
    sum_h <- rowsum(mat_h, c_h, reorder = TRUE)
    chains_h <- as.integer(rownames(sum_h))
    joint[, chains_h, h, ] <- aperm(
      array(sum_h, dim = c(length(chains_h), B, K)),
      c(2L, 1L, 3L)
    )
  }
  joint
}

# Weighted reduction `[B, U_chain, T, K]` -> `[B x (T * K * G)]` with time
# fastest, state next, group slowest (matching `posterior_group_cells()`).
reduce_chain_draw_array_weighted <- function(
  P_chunk,
  chain_group,
  chain_weights,
  n_groups
) {
  dims <- dim(P_chunk)
  B <- dims[1L]
  U_chain <- dims[2L]
  T_len <- dims[3L]
  K <- dims[4L]
  mat <- matrix(aperm(P_chunk, c(2L, 1L, 3L, 4L)), nrow = U_chain) *
    chain_weights
  grouped <- rowsum(mat, chain_group, reorder = TRUE)
  if (nrow(grouped) < n_groups) {
    full <- matrix(0, nrow = n_groups, ncol = ncol(grouped))
    full[as.integer(rownames(grouped)), ] <- grouped
    grouped <- full
  }
  arr <- aperm(
    array(grouped, dim = c(n_groups, B, T_len, K)),
    c(2L, 3L, 4L, 1L)
  )
  matrix(as.numeric(arr), nrow = B)
}

# Build initial-profile deduplication and post-visit-1 starting-state collapse
# metadata for linear averages (`avg_sops()`, `avg_state_time()`, linear
# `avg_comparisons()`). Returns `NULL` when deduplication cannot be verified.
build_avg_collapse_plan <- function(
  model,
  prediction_data,
  groups,
  n_groups,
  settings,
  group_cols = character(),
  include_re = FALSE,
  row_weights = NULL
) {
  n_rows <- nrow(prediction_data)
  if (n_rows < 1L || isTRUE(mostr_option("use_r_engine"))) {
    return(NULL)
  }
  if (n_rows == 1L) {
    w1 <- if (is.null(row_weights)) 1 else as.double(row_weights[1L])
    return(list(
      U_init = 1L,
      U_chain = 1L,
      do_collapse = FALSE,
      newdata_init = prediction_data,
      newdata_chain = prediction_data,
      init_to_chain = 1L,
      init_weights = 1,
      chain_first_init = 1L,
      chain_group = as.integer(groups[1L]),
      chain_weights = if (w1 > 0) 1 else 0
    ))
  }

  dedup_init <- deduplicate_sop_profiles(
    model = model,
    data = prediction_data,
    settings = settings,
    extra_keep_cols = group_cols,
    include_re = include_re
  )
  if (is.null(dedup_init)) {
    return(NULL)
  }

  U_init <- dedup_init$n_unique
  newdata_init <- prediction_data[dedup_init$first_idx, , drop = FALSE]
  init_group <- as.integer(groups[dedup_init$first_idx])
  init_w_total <- if (is.null(row_weights)) {
    as.double(dedup_init$counts)
  } else {
    as.numeric(rowsum(as.double(row_weights), dedup_init$map, reorder = TRUE))
  }

  # Never collapse across a starting-state column that defines output groups
  # (for example `variables = list(yprev = c("1", "2"))` or `by = "yprev"`).
  chain_exclude <- setdiff(c(settings$p_var, settings$p2_var), group_cols)
  if (U_init == 1L || length(chain_exclude) == 0L) {
    U_chain <- U_init
    init_to_chain <- seq_len(U_init)
    chain_first_init <- seq_len(U_init)
    newdata_chain <- newdata_init
    chain_w_total <- init_w_total
  } else {
    dedup_chain <- deduplicate_sop_profiles(
      model = model,
      data = newdata_init,
      settings = settings,
      extra_keep_cols = group_cols,
      exclude_cols = chain_exclude,
      include_re = include_re
    )
    if (is.null(dedup_chain)) {
      U_chain <- U_init
      init_to_chain <- seq_len(U_init)
      chain_first_init <- seq_len(U_init)
      newdata_chain <- newdata_init
      chain_w_total <- init_w_total
    } else {
      U_chain <- dedup_chain$n_unique
      init_to_chain <- as.integer(dedup_chain$map)
      chain_first_init <- as.integer(dedup_chain$first_idx)
      newdata_chain <- newdata_init[chain_first_init, , drop = FALSE]
      chain_w_total <- as.numeric(rowsum(
        init_w_total,
        init_to_chain,
        reorder = TRUE
      ))
    }
  }

  denom_init <- chain_w_total[init_to_chain]
  init_weights <- ifelse(denom_init > 0, init_w_total / denom_init, 0)

  chain_group <- init_group[chain_first_init]
  group_w_total <- numeric(n_groups)
  grp_sums <- rowsum(chain_w_total, chain_group, reorder = TRUE)
  group_w_total[as.integer(rownames(grp_sums))] <- as.numeric(grp_sums)
  denom_chain <- group_w_total[chain_group]
  chain_weights <- ifelse(denom_chain > 0, chain_w_total / denom_chain, 0)

  list(
    U_init = U_init,
    U_chain = U_chain,
    do_collapse = U_chain < U_init,
    newdata_init = newdata_init,
    newdata_chain = newdata_chain,
    init_to_chain = init_to_chain,
    init_weights = init_weights,
    chain_first_init = chain_first_init,
    chain_group = as.integer(chain_group),
    chain_weights = as.double(chain_weights)
  )
}

# Single-draw mapper from an effective `[M x P]` Gamma matrix for Track 1
# collapsed non-split average predictions.
gamma_1draw_mapper <- function(Gamma, col_names, X_init) {
  Gamma <- Gamma[, col_names, drop = FALSE]
  M <- nrow(Gamma)
  po <- markov_po_structure(Gamma, col_names, X_init)
  if (!is.null(po)) {
    slope_cols <- setdiff(seq_along(col_names), po$intercept)
    return(list(
      po = TRUE,
      M = M,
      intercept = po$intercept,
      slope_cols = slope_cols,
      mapped = list(
        intercepts = matrix(po$cutpoints, nrow = 1L, ncol = M),
        slopes = matrix(po$beta[slope_cols], nrow = 1L, ncol = length(slope_cols))
      )
    ))
  }
  list(
    po = FALSE,
    M = M,
    mapped = lapply(seq_len(M), function(m) {
      matrix(Gamma[m, ], nrow = 1L, ncol = ncol(Gamma))
    })
  )
}

# Non-split post-visit-1 collapsed frequentist average engine (Order 1
# `base * yprev` and Order 2, supporting both point `D = 1` and MVN `D >= 1`).
run_collapsed_freq_avg_draws <- function(
  model,
  collapse,
  resolved_times,
  settings,
  group_setup,
  beta_draws = NULL,
  Gamma = NULL,
  draw_chunk_size = NULL,
  n_threads = 1L,
  drop_crossed = FALSE
) {
  validate_fast_previous_state_support(model, settings)
  is_point <- is.null(beta_draws)
  setup_init <- sop_plan_setup(
    model = model,
    newdata = collapse$newdata_init,
    times = resolved_times,
    settings = settings,
    rows_prepared = TRUE
  )
  setup_chain <- if (collapse$do_collapse) {
    sop_plan_setup(
      model = model,
      newdata = collapse$newdata_chain,
      times = resolved_times,
      settings = settings,
      rows_prepared = TRUE
    )
  } else {
    setup_init
  }

  n_total_draws <- if (is_point) 1L else nrow(beta_draws)
  draw_ids <- seq_len(n_total_draws)
  U_chain <- collapse$U_chain
  n_times <- length(setup_init$times)
  n_states <- setup_init$n_states
  non_absorb_idx <- as.integer(setup_init$non_absorb_idx)
  absorb_idx <- as.integer(setup_init$absorb_idx)
  second_order <- setup_init$second_order

  pos_chunks <- resolve_draw_chunk_positions(
    n_total_draws = n_total_draws,
    n_pat = U_chain,
    n_times = n_times,
    n_states = n_states,
    draw_chunk_size = draw_chunk_size
  )

  X_init <- setup_init$design(setup_init$visit_rows(1L))
  if (is_point) {
    Gamma_mat <- Gamma %||% setup_init$Gamma
    gmap <- gamma_1draw_mapper(Gamma_mat, setup_init$col_names, X_init)
    mapper <- gmap
  } else {
    mapper <- build_mvn_coef_mapper(
      fit = setup_init$fit,
      is_orm = setup_init$is_orm,
      col_names = setup_init$col_names,
      X_init = X_init
    )
  }

  budget <- preflight_execution_plan_designs(
    n_pat = U_chain,
    n_times = n_times,
    rows_per_transition = U_chain * nrow(setup_chain$previous_states),
    n_cols = length(setup_chain$col_names),
    require_budget = FALSE
  )
  prebuild_designs <- is.finite(budget$design_bytes) &&
    budget$design_bytes <= budget$workspace_bytes

  X_transition <- NULL
  if (prebuild_designs && n_times >= 2L) {
    X_transition <- vector("list", n_times)
    for (it in 2:n_times) {
      X_transition[[it]] <- setup_chain$build_transition_design(
        setup_chain$visit_rows(it)
      )
    }
  }

  prev_idx <- if (second_order) {
    match_state_indices(
      collapse$newdata_init[[settings$p_var]],
      setup_init$y_levels,
      settings$p_var
    )
  } else {
    NULL
  }
  older <- if (second_order) {
    as.integer(setup_chain$previous_states[[settings$p2_var]])
  } else {
    NULL
  }
  current <- if (second_order) {
    as.integer(setup_chain$previous_states[[settings$p_var]])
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
    B <- length(pos)
    mapped <- if (is_point) {
      mapper$mapped
    } else {
      mapper$map_chunk(beta_draws[pos, , drop = FALSE])
    }
    acc <- new_crossed_draw_accumulator(
      n_draws = n_total_draws,
      n_profiles = max(collapse$U_init, U_chain),
      unit = "simulation draws"
    )

    p_t1_init <- mvn_chunk_probabilities(
      X_init,
      mapped,
      mapper,
      n_threads = n_threads
    )
    check_no_na_values(p_t1_init, "the first SOP time point")
    acc <- accumulate_crossed_draw_indices(
      acc,
      p_t1_init,
      draw_indices = pos,
      time = setup_init$times[1L],
      visit_index = 1L
    )

    P_chunk <- array(0, dim = c(B, U_chain, n_times, n_states))
    if (!second_order) {
      p_t1_chain <- if (collapse$do_collapse) {
        collapse_visit1_order1(
          p_t1_init,
          collapse$init_to_chain,
          collapse$init_weights,
          U_chain
        )
      } else {
        p_t1_init
      }
      P_chunk[, , 1L, ] <- p_t1_chain

      if (n_times >= 2L) {
        prev <- p_t1_chain
        for (it in 2:n_times) {
          X_it <- if (!is.null(X_transition)) {
            X_transition[[it]]
          } else {
            setup_chain$build_transition_design(setup_chain$visit_rows(it))
          }
          trans_probs <- mvn_chunk_probabilities(
            X_it,
            mapped,
            mapper,
            n_threads = n_threads
          )
          check_no_na_values(trans_probs, paste0("SOP time point ", it))
          acc <- accumulate_crossed_draw_indices(
            acc,
            trans_probs,
            draw_indices = pos,
            time = setup_init$times[it],
            visit_index = it
          )
          prev <- markov_update_draws_native(
            prev,
            trans_probs,
            non_absorb_idx,
            absorb_idx,
            n_threads = n_threads
          )
          P_chunk[, , it, ] <- prev
        }
      }
    } else {
      joint_prev <- collapse_visit1_order2(
        p_t1_init,
        prev_idx,
        collapse$init_to_chain,
        collapse$init_weights,
        U_chain
      )
      P_chunk[, , 1L, ] <- marginalize_second_order_draws(joint_prev)

      if (n_times >= 2L) {
        n_pairs <- length(older)
        bytes_per_pair <- max(
          1,
          as.double(B) * as.double(U_chain) * as.double(n_states) * 8 * 3
        )
        pair_chunk_size <- bounded_chunk_size(
          budget_2nd,
          bytes_per_pair,
          n_pairs
        )
        pair_chunks <- split(
          seq_len(n_pairs),
          ceiling(seq_len(n_pairs) / pair_chunk_size)
        )

        for (it in 2:n_times) {
          if (!is.null(X_transition) && length(pair_chunks) == 1L) {
            trans_probs <- mvn_chunk_probabilities(
              X_transition[[it]],
              mapped,
              mapper,
              n_threads = n_threads
            )
            check_no_na_values(
              trans_probs,
              paste0("second-order SOP time point ", it)
            )
            acc <- accumulate_crossed_draw_indices(
              acc,
              trans_probs,
              draw_indices = pos,
              time = setup_init$times[it],
              visit_index = it
            )
            joint_current <- markov_update_second_order_draws_native(
              joint_prev,
              trans_probs,
              older,
              current,
              absorb_idx,
              n_threads = n_threads
            )
          } else {
            data_visit <- if (is.null(X_transition)) {
              setup_chain$visit_rows(it)
            } else {
              NULL
            }
            joint_current <- array(0, dim = c(B, U_chain, n_states, n_states))
            if (length(absorb_idx) > 0L) {
              joint_current <- joint_current +
                markov_update_second_order_draws_native(
                  joint_prev,
                  numeric(),
                  integer(),
                  integer(),
                  absorb_idx,
                  n_threads = n_threads
                )
            }
            for (p_idx in pair_chunks) {
              X_p <- if (!is.null(X_transition)) {
                row_blocks <- unlist(
                  lapply(p_idx, function(k) (k - 1L) * U_chain + seq_len(U_chain)),
                  use.names = FALSE
                )
                X_transition[[it]][row_blocks, , drop = FALSE]
              } else {
                setup_chain$build_transition_design(
                  data_visit,
                  combinations = p_idx
                )
              }
              trans_probs <- mvn_chunk_probabilities(
                X_p,
                mapped,
                mapper,
                n_threads = n_threads
              )
              check_no_na_values(
                trans_probs,
                paste0("second-order SOP time point ", it)
              )
              acc <- accumulate_crossed_draw_indices(
                acc,
                trans_probs,
                draw_indices = pos,
                time = setup_init$times[it],
                visit_index = it
              )
              joint_current <- joint_current +
                markov_update_second_order_draws_native(
                  joint_prev,
                  trans_probs,
                  older[p_idx],
                  current[p_idx],
                  integer(),
                  n_threads = n_threads
                )
            }
          }
          P_chunk[, , it, ] <- marginalize_second_order_draws(joint_current)
          joint_prev <- joint_current
        }
      }
    }

    if (any(acc$crossed_draws) && !isTRUE(drop_crossed)) {
      return(list(value = NULL, accumulator = acc))
    }
    if (isTRUE(drop_crossed) && any(acc$crossed_draws[pos])) {
      P_chunk[acc$crossed_draws[pos], , , ] <- NA_real_
    }
    value <- reduce_chain_draw_array_weighted(
      P_chunk,
      collapse$chain_group,
      collapse$chain_weights,
      group_setup$n_groups
    )
    list(value = value, accumulator = acc)
  }

  chunk_outputs <- lapply(seq_along(pos_chunks), run_chunk)
  merged_acc <- merge_crossed_draw_accumulators(
    lapply(chunk_outputs, `[[`, "accumulator")
  )
  if (any(merged_acc$crossed_draws) && !isTRUE(drop_crossed)) {
    abort_if_crossed_draws(merged_acc)
  }
  chunk_values <- lapply(chunk_outputs, `[[`, "value")
  draw_values <- if (length(chunk_values) == 1L) {
    chunk_values[[1L]]
  } else {
    do.call(rbind, chunk_values)
  }
  rownames(draw_values) <- draw_ids
  list(
    draw_values = draw_values,
    times = setup_init$times,
    draw_ids = draw_ids,
    crossed_draws = merged_acc$crossed_draws
  )
}

# Non-split post-visit-1 collapsed `borm` average engine (Order 1 `base * yprev`
# and Order 2).
run_collapsed_borm_avg_draws <- function(
  model,
  collapse,
  resolved_times,
  time_info,
  settings,
  group_setup,
  draw_ids,
  include_re = FALSE,
  draw_chunk_size = NULL,
  n_threads = 1L
) {
  fit <- unwrap_borm_fit(sops_model_fit(model))
  y_levels <- settings$y_levels
  p_var <- settings$p_var
  p2_var <- settings$p2_var
  n_times <- length(resolved_times)
  state_partition <- partition_absorbing_states(y_levels, settings$absorb)
  ylevel_names <- state_partition$y_labels
  n_states <- length(ylevel_names)
  absorb_idx <- as.integer(state_partition$absorb_idx)
  non_absorb_idx <- as.integer(state_partition$non_absorb_idx)
  yna <- state_partition$non_absorb_labels
  n_yna <- length(yna)

  U_init <- collapse$U_init
  U_chain <- collapse$U_chain
  n_total_draws <- length(draw_ids)

  pos_chunks <- resolve_draw_chunk_positions(
    n_total_draws = n_total_draws,
    n_pat = U_chain,
    n_times = n_times,
    n_states = n_states,
    draw_chunk_size = draw_chunk_size
  )
  gamma_draws <- cache_borm_gamma_draws(fit, draw_ids, include_re)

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

  u_init_all <- if (isTRUE(include_re)) {
    id_var <- markov_require_id_var(fit, settings$id_var)
    borm_random_effect_matrix(
      fit,
      collapse$newdata_init,
      id_var,
      draw_ids,
      gamma_draws = gamma_draws
    )
  } else {
    NULL
  }
  u_chain_all <- if (is.null(u_init_all)) {
    NULL
  } else {
    u_init_all[, collapse$chain_first_init, drop = FALSE]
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
      X <- X[, beta_names, drop = FALSE]
    }
    X
  }
  build_borm_Z <- function(data_sub) {
    if (!has_yde) {
      return(NULL)
    }
    borm_design_matrix(fit, newdata = data_sub, second = TRUE)
  }

  borm_probs <- function(X, Z, pos, u_mat, n_blocks, n_obs, n_base) {
    B <- length(pos)
    xb <- if (is.null(beta_all)) {
      matrix(0, nrow = B, ncol = n_obs)
    } else {
      tcrossprod(beta_all[pos, , drop = FALSE], X)
    }
    base_eta <- if (is.null(u_mat)) {
      xb
    } else if (n_blocks == 1L) {
      xb + u_mat[pos, , drop = FALSE]
    } else {
      xb + u_mat[pos, rep(seq_len(n_base), times = n_blocks), drop = FALSE]
    }
    intercepts_chunk <- intercept_all[pos, , drop = FALSE]
    if (!has_yde) {
      return(borm_probabilities_native(
        base_eta = base_eta,
        intercepts = intercepts_chunk,
        n_threads = n_threads
      ))
    }
    tau_chunk <- tau_all[pos, , drop = FALSE]
    if (myde == 1L) {
      zt <- tcrossprod(tau_chunk, Z)
      return(borm_probabilities_native(
        base_eta = base_eta,
        intercepts = intercepts_chunk,
        threshold_eta = zt,
        threshold_scale = h_scale_1col,
        n_threads = n_threads
      ))
    }
    zt_list <- lapply(seq_len(myde), function(r) {
      tau_r <- tau_chunk[, (r - 1L) * q + seq_len(q), drop = FALSE]
      tcrossprod(tau_r, Z)
    })
    logits <- array(0, dim = c(B, n_obs, ns))
    for (m in seq_len(ns)) {
      eta_m <- base_eta + intercepts_chunk[, m]
      for (r in seq_len(myde)) {
        h_mr <- H[m, r]
        if (h_mr != 0) {
          eta_m <- eta_m + h_mr * zt_list[[r]]
        }
      }
      logits[, , m] <- eta_m
    }
    logits_to_probs_draws_native(logits, n_threads = n_threads)
  }

  data_init_t1 <- assign_sop_visit(
    collapse$newdata_init,
    settings = settings,
    times = resolved_times,
    index = 1L,
    time_info = time_info
  )
  X_t1 <- build_borm_X(data_init_t1)
  Z_t1 <- build_borm_Z(data_init_t1)

  data_chain_t1 <- assign_sop_visit(
    collapse$newdata_chain,
    settings = settings,
    times = resolved_times,
    index = 1L,
    time_info = time_info
  )

  cache_order1 <- is.null(p2_var) && n_times >= 2L
  X_visits <- NULL
  Z_visits <- NULL
  edata_base <- NULL
  if (is.null(p2_var) && n_times >= 2L) {
    n_design_cols <- length(beta_cols) + if (has_yde) q else 0L
    est_bytes <- as.double(n_times - 1L) *
      as.double(U_chain * n_yna) *
      as.double(max(1L, n_design_cols)) *
      8
    cache_order1 <- is.finite(est_bytes) &&
      est_bytes <= execution_plan_max_bytes()
    edata_base <- data_chain_t1[rep(seq_len(U_chain), times = n_yna), , drop = FALSE]
    edata_base[[p_var]] <- make_previous_state_column(
      states = yna,
      prototype = data_chain_t1[[p_var]],
      n = U_chain,
      p_var = p_var
    )
    if (cache_order1) {
      X_visits <- if (length(beta_cols) > 0L) vector("list", n_times) else NULL
      Z_visits <- if (has_yde) vector("list", n_times) else NULL
      for (it in 2:n_times) {
        edata_it <- assign_sop_visit(
          edata_base,
          settings = settings,
          times = resolved_times,
          index = it,
          time_info = time_info
        )
        if (!is.null(X_visits)) X_visits[[it]] <- build_borm_X(edata_it)
        if (!is.null(Z_visits)) Z_visits[[it]] <- build_borm_Z(edata_it)
      }
    }
  }

  if (!is.null(p2_var)) {
    prev_idx <- match_state_indices(data_init_t1[[p_var]], ylevel_names, p_var)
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
    B <- length(pos)
    acc <- new_crossed_draw_accumulator(
      n_draws = n_total_draws,
      n_profiles = max(U_init, U_chain),
      unit = "posterior draws"
    )

    p_t1_init <- borm_probs(
      X_t1,
      Z_t1,
      pos,
      u_init_all,
      n_blocks = 1L,
      n_obs = U_init,
      n_base = U_init
    )
    check_no_na_values(p_t1_init, "the first SOP time point")
    acc <- accumulate_crossed_draw_indices(
      acc,
      p_t1_init,
      draw_indices = pos,
      time = resolved_times[1L],
      visit_index = 1L,
      partial = multi_chunk
    )
    if (any(acc$crossed_draws)) {
      abort_if_crossed_draws(acc, partial = multi_chunk)
    }

    P_chunk <- array(0, dim = c(B, U_chain, n_times, n_states))
    if (is.null(p2_var)) {
      p_t1_chain <- if (collapse$do_collapse) {
        collapse_visit1_order1(
          p_t1_init,
          collapse$init_to_chain,
          collapse$init_weights,
          U_chain
        )
      } else {
        p_t1_init
      }
      P_chunk[, , 1L, ] <- p_t1_chain
      if (n_times >= 2L) {
        prev <- p_t1_chain
        for (it in 2:n_times) {
          if (cache_order1) {
            X_it <- if (!is.null(X_visits)) X_visits[[it]] else NULL
            Z_it <- if (!is.null(Z_visits)) Z_visits[[it]] else NULL
          } else {
            edata_it <- assign_sop_visit(
              edata_base,
              settings = settings,
              times = resolved_times,
              index = it,
              time_info = time_info
            )
            X_it <- build_borm_X(edata_it)
            Z_it <- build_borm_Z(edata_it)
          }
          trans_probs <- borm_probs(
            X_it,
            Z_it,
            pos,
            u_chain_all,
            n_blocks = n_yna,
            n_obs = U_chain * n_yna,
            n_base = U_chain
          )
          check_no_na_values(trans_probs, paste0("SOP time point ", it))
          acc <- accumulate_crossed_draw_indices(
            acc,
            trans_probs,
            draw_indices = pos,
            time = resolved_times[it],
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
            absorb_idx,
            n_threads = n_threads
          )
          P_chunk[, , it, ] <- prev
        }
      }
    } else {
      joint_prev <- collapse_visit1_order2(
        p_t1_init,
        prev_idx,
        collapse$init_to_chain,
        collapse$init_weights,
        U_chain
      )
      P_chunk[, , 1L, ] <- marginalize_second_order_draws(joint_prev)
      if (n_times >= 2L) {
        bytes_per_pair <- max(
          1,
          as.double(B) * as.double(U_chain) * as.double(n_states) * 8 * 3
        )
        pair_chunk_size <- bounded_chunk_size(
          budget_2nd,
          bytes_per_pair,
          n_pairs
        )
        for (it in 2:n_times) {
          data_time <- assign_sop_visit(
            data_chain_t1,
            settings = settings,
            times = resolved_times,
            index = it,
            time_info = time_info
          )
          joint_current <- array(0, dim = c(B, U_chain, n_states, n_states))
          if (length(absorb_idx) > 0L) {
            joint_current <- joint_current +
              markov_update_second_order_draws_native(
                joint_prev,
                numeric(),
                integer(),
                integer(),
                absorb_idx,
                n_threads = n_threads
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
            edata <- data_time[rep(seq_len(U_chain), times = n_p), , drop = FALSE]
            edata[[p2_var]] <- make_previous_state_column(
              states = ylevel_names[pair_grid$h[p_chunk]],
              prototype = data_chain_t1[[p2_var]],
              n = U_chain,
              p_var = p2_var
            )
            edata[[p_var]] <- make_previous_state_column(
              states = ylevel_names[pair_grid$j[p_chunk]],
              prototype = data_chain_t1[[p_var]],
              n = U_chain,
              p_var = p_var
            )
            X_p <- build_borm_X(edata)
            Z_p <- build_borm_Z(edata)
            trans_probs <- borm_probs(
              X_p,
              Z_p,
              pos,
              u_chain_all,
              n_blocks = n_p,
              n_obs = U_chain * n_p,
              n_base = U_chain
            )
            check_no_na_values(
              trans_probs,
              paste0("second-order SOP time point ", it)
            )
            acc <- accumulate_crossed_draw_indices(
              acc,
              trans_probs,
              draw_indices = pos,
              time = resolved_times[it],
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
                integer(),
                n_threads = n_threads
              )
          }
          P_chunk[, , it, ] <- marginalize_second_order_draws(joint_current)
          joint_prev <- joint_current
        }
      }
    }
    chunk_results[[ci]] <- reduce_chain_draw_array_weighted(
      P_chunk,
      collapse$chain_group,
      collapse$chain_weights,
      group_setup$n_groups
    )
  }

  draw_values <- if (length(chunk_results) == 1L) {
    chunk_results[[1L]]
  } else {
    do.call(rbind, chunk_results)
  }
  rownames(draw_values) <- draw_ids
  list(
    draw_values = draw_values,
    times = resolved_times,
    draw_ids = draw_ids
  )
}

# Shared internal entrypoint for linear average SOP predictions (point `D = 1`,
# frequentist MVN `D >= 1`, and Bayesian `borm` `D >= 1`). Uses post-visit-1
# starting-state collapse and direct grouped C++ output (`cpp_run_sop_split_draws`
# for 1st-order split-eligible models; collapsed non-split recursion for
# `base * yprev` and Order 2).
#
# Returns `list(draw_values, group_setup, times, y_levels, draw_ids, n_successful)`
# where `draw_values` is a `[D x (G * T * K)]` numeric matrix ordered with time
# fastest, state next, and group slowest (matching
# `posterior_group_cells(group_setup$metadata, times, y_levels)`).
predict_avg_sops_draws_matrix <- function(
  model,
  newdata_expanded,
  grid,
  variables,
  by,
  times,
  settings,
  beta_draws = NULL,
  draw_indices = NULL,
  include_re = FALSE,
  workers = NULL,
  Gamma = NULL,
  n_draws = NULL,
  seed = NULL,
  draw_chunk_size = NULL,
  weights = NULL,
  drop_crossed = FALSE
) {
  y_levels <- settings$y_levels
  time_res <- resolve_sop_times(
    model,
    newdata_expanded,
    times,
    settings$time_var,
    default = "unique"
  )
  resolved_times <- time_res$times
  time_info <- time_res$time_info

  validate_by_columns(by, newdata_expanded, data_arg = "expanded prediction data")
  n_cf <- nrow(grid)
  if (n_cf < 1L || nrow(newdata_expanded) %% n_cf != 0L) {
    mostr_abort("Prediction data is not aligned with counterfactual grid.")
  }
  n_each <- nrow(newdata_expanded) / n_cf
  group_cols <- unique(c(names(variables), by))
  group_setup <- if (is.null(by)) {
    list(
      rows = seq_len(nrow(newdata_expanded)),
      groups = rep(seq_len(n_cf), each = n_each),
      n_groups = n_cf,
      metadata = grid[, names(variables), drop = FALSE]
    )
  } else {
    posterior_group_setup(newdata_expanded, group_cols)
  }

  prediction_data <- newdata_expanded[group_setup$rows, , drop = FALSE]
  row_weights <- if (is.null(weights)) {
    NULL
  } else {
    as.double(weights[group_setup$rows])
  }
  stop_absorbing_start(prediction_data, settings, source = "rows")
  prediction_data <- prepare_prediction_rows(model, prediction_data, settings)

  is_borm <- is_borm_model(model)
  is_point <- !is_borm && is.null(beta_draws)
  use_pure_r <- isTRUE(mostr_option("use_r_engine")) ||
    !model_supports_compiled_sops(model)
  n_threads <- mostr_resolve_threads(
    workers = workers,
    use_option = is.null(workers)
  )

  fit <- sops_model_fit(model)
  draw_ids <- if (is_borm) {
    draw_indices %||% select_posterior_draws(unwrap_borm_fit(fit), n_draws, seed)
  } else if (is_point) {
    1L
  } else {
    if (!is.matrix(beta_draws) || nrow(beta_draws) < 1L) {
      mostr_abort("`beta_draws` must be a non-empty coefficient draw matrix.")
    }
    seq_len(nrow(beta_draws))
  }

  reduce_4d_to_matrix <- function(arr) {
    if (is.null(row_weights)) {
      reduced <- reduce_sops_draw_array(
        arr,
        group_setup$groups,
        group_setup$n_groups,
        n_threads = if (use_pure_r) 1L else n_threads
      )
      reduced <- aperm(reduced, c(1L, 3L, 4L, 2L))
      return(matrix(as.numeric(reduced), nrow = dim(arr)[1L]))
    }
    group_totals <- numeric(group_setup$n_groups)
    grp_sums <- rowsum(row_weights, group_setup$groups, reorder = TRUE)
    group_totals[as.integer(rownames(grp_sums))] <- as.numeric(grp_sums)
    denom <- group_totals[group_setup$groups]
    norm_w <- ifelse(denom > 0, row_weights / denom, 0)
    reduce_chain_draw_array_weighted(
      arr,
      group_setup$groups,
      norm_w,
      group_setup$n_groups
    )
  }

  run_uncollapsed_fallback <- function(allow_split = FALSE, allow_dedup = FALSE) {
    if (is_point) {
      if (use_pure_r) {
        arr3 <- soprob_markov_pure_r(
          model = model,
          newdata = prediction_data,
          times = resolved_times,
          settings = settings
        )
        arr4 <- array(arr3, dim = c(1L, dim(arr3)))
      } else {
        Gamma_mat <- Gamma %||% model_gamma_matrix(fit)
        res1 <- run_track1_frequentist_sops(
          model = model,
          newdata = prediction_data,
          times = resolved_times,
          settings = settings,
          Gamma = Gamma_mat,
          allow_split = allow_split
        )
        arr4 <- array(res1$values, dim = c(1L, dim(res1$values)))
      }
      dv <- reduce_4d_to_matrix(arr4)
      rownames(dv) <- 1L
      return(list(
        draw_values = dv,
        group_setup = group_setup,
        times = resolved_times,
        y_levels = y_levels,
        draw_ids = 1L,
        n_successful = 1L,
        crossed_draws = FALSE,
        failed_draws = FALSE
      ))
    }

    chunk_reducer <- function(arr, chunk_ids, chunk_pos) {
      reduce_4d_to_matrix(arr)
    }
    draw_res <- if (is_borm) {
      predict_borm_sops_draws(
        model = model,
        newdata = prediction_data,
        times = resolved_times,
        settings = settings,
        draw_indices = draw_ids,
        include_re = include_re,
        n_draws = n_draws,
        seed = seed,
        draw_chunk_size = draw_chunk_size %||%
          mostr_option("borm_avg_chunk_size") %||%
          posterior_chunk_size(
            nrow(prediction_data) * length(resolved_times) * length(y_levels),
            length(draw_ids)
          ),
        workers = workers,
        chunk_reducer = chunk_reducer,
        use_pure_r = use_pure_r,
        allow_split = allow_split,
        allow_dedup = allow_dedup
      )
    } else if (use_pure_r) {
      predict_mvn_sops_draws_pure_r(
        model = model,
        newdata = prediction_data,
        times = resolved_times,
        settings = settings,
        beta_draws = beta_draws,
        draw_chunk_size = draw_chunk_size,
        workers = workers,
        chunk_reducer = chunk_reducer,
        drop_crossed = drop_crossed
      )
    } else {
      predict_mvn_sops_draws_native(
        model = model,
        newdata = prediction_data,
        times = resolved_times,
        settings = settings,
        beta_draws = beta_draws,
        draw_chunk_size = draw_chunk_size,
        workers = workers,
        chunk_reducer = chunk_reducer,
        allow_split = allow_split,
        allow_dedup = allow_dedup,
        drop_crossed = drop_crossed
      )
    }
    n_cells_out <- group_setup$n_groups * length(draw_res$times) * length(y_levels)
    if (isTRUE(drop_crossed) && !is_borm && !is_point) {
      n_tot <- nrow(beta_draws)
      unpacked <- unpack_mvn_draw_chunks(draw_res, n_tot, n_cells_out)
      dv <- unpacked$draw_values
      rownames(dv) <- seq_len(n_tot)
      return(list(
        draw_values = dv,
        group_setup = group_setup,
        times = draw_res$times,
        y_levels = y_levels,
        draw_ids = seq_len(n_tot),
        n_successful = sum(!unpacked$crossed & !unpacked$failed),
        crossed_draws = unpacked$crossed,
        failed_draws = unpacked$failed
      ))
    }
    dv <- do.call(rbind, draw_res$chunks)
    rownames(dv) <- draw_res$draw_ids
    n_out_draws <- length(draw_res$draw_ids)
    list(
      draw_values = dv,
      group_setup = group_setup,
      times = draw_res$times,
      y_levels = y_levels,
      draw_ids = draw_res$draw_ids,
      n_successful = draw_res$n_successful,
      crossed_draws = draw_res$crossed_draws %||% rep(FALSE, n_out_draws),
      failed_draws = rep(FALSE, n_out_draws)
    )
  }

  if (use_pure_r) {
    return(run_uncollapsed_fallback(allow_split = FALSE, allow_dedup = FALSE))
  }

  collapse <- build_avg_collapse_plan(
    model = model,
    prediction_data = prediction_data,
    groups = group_setup$groups,
    n_groups = group_setup$n_groups,
    settings = settings,
    group_cols = group_cols,
    include_re = is_borm && isTRUE(include_re),
    row_weights = row_weights
  )
  if (is.null(collapse)) {
    return(run_uncollapsed_fallback(allow_split = FALSE, allow_dedup = FALSE))
  }

  # Path A: 1st-order split-design kernel with post-visit-1 collapse and direct
  # grouped output `[D, G, T, K]` in C++.
  if (is.null(settings$p2_var)) {
    split_plan <- build_sop_split_plan(
      model = model,
      newdata_u = collapse$newdata_init,
      times = resolved_times,
      settings = settings,
      init_to_chain = if (collapse$do_collapse) {
        collapse$init_to_chain
      } else {
        integer()
      },
      init_weights = if (collapse$do_collapse) {
        collapse$init_weights
      } else {
        numeric()
      },
      newdata_chain = collapse$newdata_chain,
      rows_prepared = TRUE,
      require_budget = TRUE
    )
    if (!is.null(split_plan)) {
      n_total_draws <- length(draw_ids)
      eff_chunk_size <- if (is_point) {
        1L
      } else if (is_borm) {
        draw_chunk_size %||% mostr_option("borm_avg_chunk_size")
      } else {
        draw_chunk_size
      }
      pos_chunks <- if (
        !is.null(eff_chunk_size) && eff_chunk_size < n_total_draws
      ) {
        split(
          seq_len(n_total_draws),
          ceiling(seq_len(n_total_draws) / max(1L, as.integer(eff_chunk_size)))
        )
      } else {
        list(seq_len(n_total_draws))
      }

      re_init_all <- NULL
      re_chain_all <- NULL
      if (is_borm && isTRUE(include_re)) {
        borm_fit <- unwrap_borm_fit(fit)
        id_var <- markov_require_id_var(borm_fit, settings$id_var)
        gamma_draws <- cache_borm_gamma_draws(borm_fit, draw_ids, TRUE)
        re_init_all <- t(borm_random_effect_matrix(
          borm_fit,
          collapse$newdata_init,
          id_var,
          draw_ids,
          gamma_draws = gamma_draws
        ))
        re_chain_all <- if (collapse$do_collapse) {
          re_init_all[collapse$chain_first_init, , drop = FALSE]
        } else {
          re_init_all
        }
      }

      split_failed <- FALSE
      crossed_flags <- logical(n_total_draws)
      chunk_mats <- vector("list", length(pos_chunks))
      for (ci in seq_along(pos_chunks)) {
        pos <- pos_chunks[[ci]]
        re_i <- if (is.null(re_init_all)) {
          matrix(numeric(), nrow = 0L, ncol = 0L)
        } else {
          re_init_all[, pos, drop = FALSE]
        }
        re_c <- if (is.null(re_chain_all)) {
          matrix(numeric(), nrow = 0L, ncol = 0L)
        } else {
          re_chain_all[, pos, drop = FALSE]
        }
        res <- run_sop_split_plan(
          split_plan = split_plan,
          model = model,
          Gamma = if (is_point) Gamma else NULL,
          beta_draws = if (!is_borm && !is_point) {
            beta_draws[pos, , drop = FALSE]
          } else {
            NULL
          },
          draw_indices = if (is_borm) draw_ids[pos] else NULL,
          re_offset_init = re_i,
          re_offset_chain = re_c,
          n_groups = group_setup$n_groups,
          chain_group = collapse$chain_group,
          chain_weights = collapse$chain_weights,
          n_threads = if (is_point) 1L else n_threads
        )
        if (
          any(res$has_na) ||
            (!(isTRUE(drop_crossed) && !is_borm && !is_point) &&
              any(res$crossed_draws))
        ) {
          split_failed <- TRUE
          break
        }
        arr_perm <- aperm(res$values, c(1L, 3L, 4L, 2L))
        mat_ci <- matrix(as.numeric(arr_perm), nrow = length(pos))
        if (isTRUE(drop_crossed) && !is_borm && !is_point && any(res$crossed_draws)) {
          crossed_flags[pos] <- as.logical(res$crossed_draws)
          mat_ci[res$crossed_draws, ] <- NA_real_
        }
        chunk_mats[[ci]] <- mat_ci
      }
      if (!split_failed) {
        dv <- if (length(chunk_mats) == 1L) {
          chunk_mats[[1L]]
        } else {
          do.call(rbind, chunk_mats)
        }
        rownames(dv) <- draw_ids
        return(list(
          draw_values = dv,
          group_setup = group_setup,
          times = split_plan$times,
          y_levels = y_levels,
          draw_ids = draw_ids,
          n_successful = sum(!crossed_flags),
          crossed_draws = crossed_flags,
          failed_draws = rep(FALSE, n_total_draws)
        ))
      }
      return(run_uncollapsed_fallback(allow_split = FALSE, allow_dedup = FALSE))
    }
  }

  # Path B: Non-split post-visit-1 collapse (Order 1 `base * yprev` or Order 2).
  if (collapse$do_collapse || collapse$U_init < nrow(prediction_data)) {
    res <- tryCatch(
      if (is_borm) {
        run_collapsed_borm_avg_draws(
          model = model,
          collapse = collapse,
          resolved_times = resolved_times,
          time_info = time_info,
          settings = settings,
          group_setup = group_setup,
          draw_ids = draw_ids,
          include_re = include_re,
          draw_chunk_size = draw_chunk_size %||%
            mostr_option("borm_avg_chunk_size"),
          n_threads = n_threads
        )
      } else {
        run_collapsed_freq_avg_draws(
          model = model,
          collapse = collapse,
          resolved_times = resolved_times,
          settings = settings,
          group_setup = group_setup,
          beta_draws = beta_draws,
          Gamma = Gamma,
          draw_chunk_size = draw_chunk_size,
          n_threads = if (is_point) 1L else n_threads,
          drop_crossed = isTRUE(drop_crossed) && !is_point
        )
      },
      mostr_crossed_thresholds = function(e) NULL
    )
    if (!is.null(res)) {
      crossed_out <- res$crossed_draws %||% rep(FALSE, length(res$draw_ids))
      return(list(
        draw_values = res$draw_values,
        group_setup = group_setup,
        times = res$times,
        y_levels = y_levels,
        draw_ids = res$draw_ids,
        n_successful = sum(!crossed_out),
        crossed_draws = crossed_out,
        failed_draws = rep(FALSE, length(res$draw_ids))
      ))
    }
  }

  # Path C: Uncollapsed compiled fallback (also used on crossed-threshold retry).
  run_uncollapsed_fallback(allow_split = FALSE, allow_dedup = FALSE)
}
