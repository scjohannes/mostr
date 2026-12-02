# Coefficient bootstrap summaries.

#' Bootstrap confidence intervals for model coefficients
#'
#' Resamples patients with replacement, refits the model to each resample, and
#' returns the refitted coefficients (intercepts and slopes). Percentiles of
#' each column give bootstrap confidence intervals for that coefficient.
#'
#' @param model A model fitted with [mostm()] and the `"orm"` or `"vglm"`
#'   engine. [mostm()] stores the data used for fitting, and the bootstrap
#'   resamples patients from those stored data.
#' @param n_draws Number of bootstrap refits, as `n_draws` in [inferences()].
#' @param workers Number of parallel workers/threads. If `NULL` (default) or `1`,
#'   runs strictly single-threaded (`1` thread, no OpenMP threads or background
#'   processes spawned), so calling `bootstrap_model_coefs()` inside parallel
#'   `future` simulations will not oversubscribe CPU cores. If `> 1`, fast
#'   `"orm"` refits run in parallel with up to `workers` C++ OpenMP threads
#'   (capped by `OMP_NUM_THREADS` and `OMP_THREAD_LIMIT`), while other engines
#'   run in separate R processes started by `future.callr` (each forced
#'   single-threaded).
#' @param use_coefstart Logical. If `TRUE`, each refit starts from the
#'   original model coefficients, which can speed up convergence. Only models
#'   fitted with `engine = "vglm"` accept starting coefficients, so `TRUE` with
#'   an `orm` model is an error. Starting values, including a `coefstart`
#'   passed to [mostm()], are used only when a resample contains every outcome
#'   state; a refit with starting values that fails is retried once without
#'   them. Default is `FALSE`.
#'
#' @return A data frame with one row per bootstrap sample:
#'   \itemize{
#'     \item boot_id: Bootstrap iteration number
#'     \item One column per model coefficient (intercepts and slopes). Failed
#'       refits give missing values.
#'   }
#'
#' @details
#' Patients, not rows, are resampled, so every resampled patient keeps all of
#' their visits and the within-patient correlation is preserved. A patient
#' drawn more than once enters the refit as separate patients. The refit uses
#' the same fitting rows as the original model: rows excluded by `subset` stay
#' excluded, and fitting weights stay attached to their rows.
#'
#' For each bootstrap iteration:
#' \enumerate{
#'   \item Draws patients with replacement from the stored data
#'   \item When a state is absent from the resample, removes it from the
#'     factor levels of the response column (the variable on the left of the
#'     model formula) and of \code{yprev}. The other states keep their labels;
#'     they are not renumbered. States are matched by their labels, so numbers
#'     and text labels such as \code{"home"} work alike. Other factor columns
#'     are covariates and are left as they are.
#'   \item Refits the model by calling [mostm()] again with the original
#'     engine and arguments, and extracts its coefficients
#' }
#'
#' When a state is missing from a resample, the refit has fewer intercepts than
#' the original model. Coefficients named after a state, such as the
#' intercept \code{y>=2} of an \code{"orm"} fit or the previous-state
#' coefficient \code{yprev=2}, are then \code{NA} in that row. The intercepts of
#' a \code{"vglm"} fit are numbered (\code{(Intercept):1}, \code{(Intercept):2},
#' ...) in order of the states present, so in that row they belong to other
#' cut-points than in the rows with every state.
#'
#' The coefficients of a factor previous state compare each state with the
#' first one, the reference level: \code{yprev=3} is the effect of having been
#' in state 3 rather than state 1 at the previous visit, and the intercepts
#' belong to a patient whose previous state is state 1. A resample can hold no
#' row whose previous state is the reference level. Its refit would then
#' compare with the next level instead, so \code{yprev=3} would mean state 3
#' rather than state 2, under the same name. In such a row the intercepts and
#' the previous-state coefficients are therefore \code{NA}, the other
#' coefficients (for example those of time and treatment) are kept, and a
#' warning gives the number of rows affected.
#'
#' A model fitted with explicit \code{constraints} (\code{engine = "vglm"})
#' is refused before any refit when some resample lacks an outcome state: its
#' constraint matrices have one row per cut-point of the full model and do
#' not fit a refit with fewer cut-points. Merge rarely observed states, or
#' give partial proportional odds through \code{family}, for example
#' \code{VGAM::cumulative(parallel = FALSE ~ tx)}, which builds the matrices
#' for each refit.
#'
#' The refits do not use an rms `datadist`: a `datadist` you have set with
#' `options(datadist = ...)` is ignored during the refits and left as it is.
#'
#' With `workers = NULL` (the default) or `workers = 1`, refits run strictly
#' single-threaded so parallel simulation loops using `future` do not
#' oversubscribe cores. With `workers > 1`, fast `"orm"` refits parallelize
#' directly across draws with C++ OpenMP threads (respecting `OMP_NUM_THREADS`
#' and `OMP_THREAD_LIMIT`); other engines run in separate R processes started
#' by the `future.callr` package.
#'
#' \strong{Previous-state type:} \code{yprev} may be a factor for categorical
#' previous-state effects or numeric for linear/spline effects. Refits keep
#' the column type and the state numbers used to fit the original model.
#'
#' @keywords bootstrap coefficients confidence intervals
#'
#' @importFrom stats update coef
#'
#' @examples
#' # 200 simulated patients followed for 14 days; state 8, death, is
#' # absorbing
#' trajectories <- sim_markov("actt2", n_patients = 200, times = 1:14, seed = 1)
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#' fit <- mostm(
#'   ordered(y) ~ yprev + splines::ns(time, 3) + tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8"
#' )
#'
#' # Resample the patients stored on the fit and refit the model 10 times;
#' # use 1000 or more refits in an analysis
#' set.seed(1)
#' boot_coefs <- bootstrap_model_coefs(fit, n_draws = 10)
#' dim(boot_coefs)
#'
#' # Percentile intervals for the treatment effect (log odds ratio)
#' stats::quantile(boot_coefs$tx, c(0.025, 0.975), na.rm = TRUE)
#'
#' @export

bootstrap_model_coefs <- function(
  model,
  n_draws,
  workers = NULL,
  use_coefstart = FALSE
) {

  # Check model class
  if (!inherits(model, c("mostr_fit", "orm", "vglm", "robcov_vglm"))) {
    mostr_abort(
      "model must be a mostr_fit, orm (rms package), or vglm (VGAM package) object."
    )
  }
  check_use_coefstart(use_coefstart, model)

  data <- markov_model_refit_data(model)
  if (is.null(data)) {
    mostr_abort(
      "The model has no stored data to resample. Fit it with `mostm()`."
    )
  }

  id_var <- markov_require_id_var(model)
  if (!id_var %in% names(data)) {
    mostr_abort("id_var '", id_var, "' not found in the stored model data")
  }

  # The state columns whose factor levels lose a state that a resample lacks:
  # the response and the previous-state columns the fit records (`p_var`, and
  # `p2_var` for a second-order fit). Other factor columns are covariates,
  # whose levels are not states. A numeric previous state keeps its values for
  # linear/spline previous-state models.
  settings <- markov_model_settings(model)
  factor_cols <- bootstrap_state_columns(
    model,
    data,
    settings$p_var,
    settings$p2_var
  )

  response_col <- bootstrap_response_column(model)
  # The factor previous-state columns and their reference levels: the first
  # level that the stored data hold, which the full fit compares with.
  previous_cols <- intersect(c(settings$p_var, settings$p2_var), names(data))
  previous_cols <- previous_cols[vapply(
    previous_cols,
    function(col) is.factor(data[[col]]),
    logical(1)
  )]
  reference_levels <- vapply(
    previous_cols,
    function(col) observed_state_labels(data, col)[1L],
    character(1)
  )

  # Fast batched C++ path for `mostr_fit` coefficient bootstrap: generate exact same
  # `sample.int()` patient multiplicities without per-draw `ave()`/`paste()`/
  # `data.frame()` overhead, solve all B draws in ONE C++ call (strictly 1T
  # when `workers` is NULL/1, or `min(workers, omp_cap)` OpenMP threads when
  # `workers > 1`), and fall back draw-by-draw to `analysis_fn` only when
  # support drops or a draw does not converge.
  n_threads <- mostr_resolve_threads(workers = workers)
  worker_parallel <- !is.null(workers) && workers > 1
  is_nonpo_fast <- mostr_can_fast_nonpo_bootstrap(model)
  mostr_ctx <- if (is_nonpo_fast) {
    mostr_nonpo_build_bootstrap_context(model, data, id_var)
  } else if (mostr_can_fast_bootstrap(model)) {
    mostr_build_bootstrap_context(model, data, id_var)
  } else {
    NULL
  }

  # Define analysis function
  analysis_fn <- function(boot_data) {
    if (worker_parallel) {
      old_th <- options(mostr.threads = 1L)
      on.exit(options(old_th), add = TRUE)
    }
    # A patient drawn more than once enters the refit as separate patients.
    if (!is.null(boot_data$new_id)) {
      boot_data[[id_var]] <- boot_data$new_id
    }

    # Relevel factors and refit model
    boot_result <- bootstrap_analysis_wrapper(
      boot_data = boot_data,
      model = model,
      factor_cols = factor_cols,
      original_data = data,
      use_coefstart = use_coefstart,
      response_col = response_col
    )

    m_boot <- boot_result$model

    if (is.null(m_boot)) {
      return(NULL)
    }
    coefs <- coef(m_boot)

    # A resample without the reference level of a factor previous-state
    # column refits that column against another level. Its coefficients,
    # and the intercepts (which belong to a patient in the reference level),
    # then estimate other quantities than the same-named coefficients of the
    # full fit, so they are set to NA. Coefficients of other terms keep their
    # meaning and are kept. Only a column present in the refit data can lack
    # a level; a refit result without data has nothing to check.
    lacks_reference <- previous_cols[vapply(
      previous_cols,
      function(col) {
        col %in% names(boot_result$data) &&
          !reference_levels[[col]] %in% as_state_labels(boot_result$data[[col]])
      },
      logical(1)
    )]
    if (length(lacks_reference) > 0L) {
      na_positions <- unique(unlist(lapply(
        lacks_reference,
        function(col) bootstrap_coef_positions(m_boot, col)
      )))
      coefs[na_positions] <- NA_real_
      return(structure(as.list(coefs), lacks_reference = TRUE))
    }
    as.list(coefs)
  }

  if (!is.null(mostr_ctx)) {
    boot_mat <- bootstrap_sample_matrix(
      data = data,
      id_var = id_var,
      n_boot = n_draws
    )
    batch <- if (is_nonpo_fast) {
      res_npo <- mostr_nonpo_bootstrap_refit_batch(
        ctx = mostr_ctx,
        method = "bootstrap",
        pat_matrix = boot_mat$pat_mult,
        n_threads = n_threads
      )
      list(
        coef_mat = mostr_nonpo_theta_to_public(
          res_npo$theta_mat,
          spec = mostr_ctx$spec,
          ylevels = mostr_ctx$ylevels
        ),
        fallback = (res_npo$status != 0L) | !res_npo$converged
      )
    } else {
      mostr_bootstrap_refit_batch(
        ctx = mostr_ctx,
        method = "bootstrap",
        pat_weights = boot_mat$pat_mult,
        n_threads = n_threads
      )
    }

    # Draws lacking the reference level of a factor previous-state column must
    # run through `analysis_fn` to set the affected coefficients to NA and emit
    # the `lacks_reference` warning (even if that column is not in the formula).
    if (length(previous_cols) > 0L) {
      data_pat_idx <- match(as.character(data[[id_var]]), mostr_ctx$pat_ids)
      for (col in previous_cols) {
        ref_pats <- unique(data_pat_idx[
          as_state_labels(data[[col]]) == reference_levels[[col]]
        ])
        ref_pats <- ref_pats[!is.na(ref_pats)]
        lacks_ref <- if (length(ref_pats) == 0L) {
          rep(TRUE, n_draws)
        } else {
          colSums(boot_mat$pat_mult[ref_pats, , drop = FALSE]) == 0L
        }
        if (any(lacks_ref)) {
          batch$fallback[lacks_ref] <- TRUE
        }
      }
    }

    if (!any(batch$fallback)) {
      result <- data.frame(boot_id = seq_len(n_draws), check.names = FALSE)
      cnames <- mostr_ctx$coef_names
      for (j in seq_along(cnames)) {
        result[[cnames[j]]] <- as.double(batch$coef_mat[j, ])
      }
      return(result)
    }

    row_plan <- bootstrap_row_plan(data, id_var)
    bs_coefs_list <- vector("list", n_draws)
    cnames <- mostr_ctx$coef_names
    fb_idx <- which(batch$fallback)
    ok_idx <- which(!batch$fallback)
    for (b in ok_idx) {
      v <- batch$coef_mat[, b]
      names(v) <- cnames
      bs_coefs_list[[b]] <- as.list(v)
    }
    for (b in fb_idx) {
      b_ids <- if (!is.null(boot_mat$boot_ids)) {
        boot_mat$boot_ids[[b]]
      } else {
        bootstrap_id_table_from_pos(
          boot_mat$unique_ids,
          boot_mat$sampled_pos[, b],
          b
        )
      }
      boot_data <- materialize_bootstrap_sample_indexed(
        b_ids,
        data,
        id_var,
        row_plan
      )
      bs_coefs_list[[b]] <- run_draw_recording_failure(function() {
        run_draw_recording_crossings(analysis_fn, boot_data)
      })
    }
    stop_crossed_threshold_draws(bs_coefs_list, "bootstrap samples", "sample")
    bs_coefs_list <- collect_failed_draws(bs_coefs_list)
  } else {
    # Generate bootstrap ID samples using fast helper (memory-efficient JIT approach)
    boot_ids <- fast_group_bootstrap(
      data = data,
      id_var = id_var,
      n_boot = n_draws
    )
    check_bootstrap_constraint_outcomes(
      boot_ids,
      refit_data = data,
      id_var = id_var,
      response_col = response_col,
      model = model,
      fwb = FALSE
    )

    # Apply analysis function to bootstrap samples with JIT materialization
    bs_coefs_list <- apply_to_bootstrap(
      boot_samples = boot_ids,
      analysis_fn = analysis_fn,
      data = data,
      id_var = id_var,
      workers = workers,
      packages = bootstrap_worker_packages(model),
      globals = c(
        "model",
        "factor_cols",
        "id_var"
      )
    )
  }

  n_lacking <- sum(vapply(
    bs_coefs_list,
    function(x) isTRUE(attr(x, "lacks_reference")),
    logical(1)
  ))
  if (n_lacking > 0L) {
    warning(
      "In ",
      n_lacking,
      " of the ",
      n_draws,
      " resamples, no patient was observed after being in the reference ",
      "(first) level of the previous state (",
      paste0(
        "`",
        previous_cols,
        "` = ",
        reference_levels,
        collapse = " or "
      ),
      "). The refits of those resamples compare the previous states with ",
      "another level, so their intercepts and previous-state coefficients ",
      "would mean something different from those in the other rows; they ",
      "are NA. The ",
      "other coefficients of those rows are kept.",
      call. = FALSE
    )
  }

  # Convert to a data frame with boot_id and one column per coefficient.
  result <- named_list_to_wide(bs_coefs_list, id = seq_len(n_draws))

  return(result)
}

# The positions in `coef(fit)` of the intercepts and of the coefficients of
# every term that involves the column `column` (its main effect and its
# interactions), read from the fit's own term information rather than from
# coefficient names. `rms` fits list each term's coefficient positions in
# `$assign`, after the `non.slopes` intercepts. `vglm` fits map each term to
# model matrix columns in `@assign`, and each column to as many coefficients
# as its constraint matrix has columns.
bootstrap_coef_positions <- function(fit, column) {
  fit <- bootstrap_refit_model(fit)
  term_factors <- attr(stats::terms(fit), "factors")
  involves <- vapply(
    rownames(term_factors),
    function(variable) column %in% all.vars(str2lang(variable)),
    logical(1)
  )
  terms_with_column <- colnames(term_factors)[
    colSums(term_factors[involves, , drop = FALSE]) > 0
  ]

  if (inherits(fit, "vglm")) {
    constraint_list <- VGAM::constraints(fit)
    widths <- vapply(constraint_list, ncol, integer(1))
    ends <- cumsum(widths)
    positions <- lapply(seq_along(widths), function(j) {
      seq.int(ends[j] - widths[j] + 1L, length.out = widths[j])
    })
    names(positions) <- names(constraint_list)
    model_columns <- unlist(fit@assign[terms_with_column], use.names = FALSE)
    return(c(
      positions[["(Intercept)"]],
      unlist(positions[model_columns], use.names = FALSE)
    ))
  }

  if (mostr_is_nonpo_fit(fit)) {
    spec <- fit$nonpo_spec
    # Public `coef(fit)` layout is `[y>=2..y>=K (M), beta (p_loc), gamma (p_npo)]`.
    pos <- seq_len(spec$M)
    tf_loc <- attr(spec$loc_spec$terms, "factors")
    if (is.matrix(tf_loc) && nrow(tf_loc) > 0L) {
      inv_loc <- vapply(
        rownames(tf_loc),
        function(v) {
          if (v %in% names(spec$loc_spec$smooth_specs)) {
            column %in% all.vars(spec$loc_spec$smooth_specs[[v]]$x_expr)
          } else {
            column %in% all.vars(str2lang(v))
          }
        },
        logical(1)
      )
      loc_tm <- which(colSums(tf_loc[inv_loc, , drop = FALSE]) > 0L)
      if (length(loc_tm) > 0L) {
        pos <- c(pos, spec$M + which(spec$loc_spec$col_assign %in% loc_tm))
      }
    }
    if (!is.null(spec$npo_spec)) {
      tf_npo <- attr(spec$npo_spec$terms, "factors")
      if (is.matrix(tf_npo) && nrow(tf_npo) > 0L) {
        inv_npo <- vapply(
          rownames(tf_npo),
          function(v) {
            if (v %in% names(spec$npo_spec$s_specs)) {
              column %in% all.vars(spec$npo_spec$s_specs[[v]]$x_expr)
            } else {
              column %in% all.vars(str2lang(v))
            }
          },
          logical(1)
        )
        npo_tm <- which(colSums(tf_npo[inv_npo, , drop = FALSE]) > 0L)
        for (ti in npo_tm) {
          if (ti <= length(spec$npo_term_specs)) {
            ts <- spec$npo_term_specs[[ti]]
            pos <- c(
              pos,
              spec$M + spec$p_loc + ts$gamma_offset + seq_len(ts$n_params)
            )
          }
        }
      }
    }
    return(sort(unique(as.integer(pos))))
  }

  if (inherits(fit, "mostr_fit")) {
    return(c(
      seq_len(fit$non.slopes),
      unlist(fit$term_assign[terms_with_column], use.names = FALSE)
    ))
  }

  c(
    seq_len(fit$non.slopes),
    unlist(fit$assign[terms_with_column], use.names = FALSE)
  )
}
