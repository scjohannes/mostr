#' Fast Group Bootstrap ID Sampler
#'
#' Generates bootstrap samples by resampling group IDs (e.g., participant IDs) with
#' replacement. Returns only the sampled IDs, not the full data, for memory
#' efficiency. This is much faster and more memory-efficient than
#' rsample::group_bootstraps() for datasets with many groups.
#'
#' @param data A data frame containing the participant data
#' @param id_var Character string specifying the name of the ID variable for
#'   group bootstrap (default "id")
#' @param n_boot Number of bootstrap samples to generate
#'
#' @return A list of length \code{n_boot}, where each element is a data frame
#'   (ID lookup table) with columns:
#'   \itemize{
#'     \item original_id: The sampled group ID from the original data
#'     \item new_id: Unique identifier for resampled groups (e.g., "1_1", "1_2")
#'     \item boot_id: Bootstrap iteration number
#'   }
#'
#' @details
#' The ID lookup tables are later joined with the original data on-demand using
#' \code{\link{materialize_bootstrap_sample_indexed}}, so each parallel worker
#' only materializes the data it needs for analysis.
#'
#' The new_id column ensures that if a group is sampled multiple times in
#' the same bootstrap iteration, each instance gets a unique identifier
#' (e.g., "1_1", "1_2"), which is necessary for refitting models that expect
#' unique group identifiers.
#'
#' This approach is dramatically faster than rsample::group_bootstraps() for
#' datasets with many groups or unbalanced group sizes, because rsample uses
#' an inefficient "oversampling then trimming" strategy. See GitHub issue
#' tidymodels/rsample#357 for details.
#'
#' @importFrom stats ave
#' @noRd

fast_group_bootstrap <- function(data, id_var = "id", n_boot) {
  # Input validation
  if (!id_var %in% names(data)) {
    mostr_abort("id_var '", id_var, "' not found in data")
  }

  # Get unique group IDs
  unique_ids <- unique(data[[id_var]])
  unique_id_chars <- as.character(unique_ids)
  n_groups <- length(unique_ids)

  # Generate bootstrap ID samples (IDs only, not full data)
  bootstrap_id_samples <- vector("list", n_boot)

  for (i in seq_len(n_boot)) {
    # Sample group positions with replacement. Indexing by position keeps the
    # random stream of sample(unique_ids, ...) and also works for a single
    # numeric ID, which sample() would treat as 1:id.
    sampled_pos <- sample.int(n_groups, size = n_groups, replace = TRUE)

    # Number repeated draws of the same group 1, 2, ... by counting integer
    # positions. Stable radix order groups equal positions in original draw
    # order, so `sequence(tabulate(...))` gives the exact per-group occurrence
    # counts without `stats::ave()` and works identically for factor, character,
    # and integer IDs.
    ord <- order(sampled_pos, method = "radix")
    counts <- tabulate(sampled_pos, nbins = n_groups)
    occurrence <- integer(n_groups)
    occurrence[ord] <- sequence(counts)

    bootstrap_id_samples[[i]] <- structure(
      list(
        original_id = unique_ids[sampled_pos],
        new_id = paste(unique_id_chars[sampled_pos], occurrence, sep = "_"),
        boot_id = rep.int(i, n_groups)
      ),
      class = "data.frame",
      row.names = .set_row_names(n_groups)
    )
  }

  return(bootstrap_id_samples)
}


bootstrap_row_plan <- function(data, id_var) {
  ids <- as.character(data[[id_var]])
  unique_ids <- unique(ids)
  group <- match(ids, unique_ids)
  list(
    ids = unique_ids,
    rows = split(seq_len(nrow(data)), group, drop = TRUE)
  )
}

#' Materialize Bootstrap Sample from ID Lookup
#'
#' Joins bootstrap ID lookup table with the original data to create a full
#' bootstrap dataset. This is used internally by bootstrap functions to
#' materialize data on-demand for memory efficiency.
#'
#' @param boot_ids A data frame with columns: original_id, new_id, boot_id
#'   (output from \code{\link{fast_group_bootstrap}})
#' @param data The original data frame
#' @param id_var Name of the grouping variable in data (e.g., "id")
#' @param row_plan The rows of each group in `data`, from
#'   `bootstrap_row_plan(data, id_var)`. It is computed once and reused for
#'   every bootstrap sample.
#'
#' @return A data frame containing the bootstrap sample with columns from
#'   the original data plus new_id and boot_id
#'
#' @details
#' Each row of `boot_ids` is expanded to all rows of its group in `data`,
#' preserving the sampling order. A group sampled several times appears once
#' per draw, each copy with its own `new_id`.
#'
#' @noRd
materialize_bootstrap_sample_indexed <- function(
  boot_ids,
  data,
  id_var,
  row_plan
) {
  required <- c("original_id", "new_id", "boot_id")
  if (!all(required %in% names(boot_ids))) {
    mostr_abort(
      "`boot_ids` must contain original_id, new_id, and boot_id columns."
    )
  }

  group <- match(as.character(boot_ids$original_id), row_plan$ids)
  row_blocks <- row_plan$rows[group]
  if (anyNA(group)) {
    row_blocks[is.na(group)] <- list(NA_integer_)
  }
  counts <- lengths(row_blocks)
  data_rows <- unlist(row_blocks, use.names = FALSE)
  boot_rows <- rep.int(seq_len(nrow(boot_ids)), counts)

  boot_ids_renamed <- boot_ids
  names(boot_ids_renamed)[names(boot_ids_renamed) == "original_id"] <- id_var
  right_cols <- setdiff(names(data), id_var)
  # Direct column-wise indexing avoids converting `data` to a data.table on
  # every draw, avoids `[.data.frame` character rowname allocation, and keeps
  # tibble inputs and matrix/list columns intact without mutating `data`.
  out_cols <- c(
    lapply(as.list(boot_ids_renamed), function(col) {
      if (!is.null(dim(col))) {
        col[boot_rows, , drop = FALSE]
      } else {
        col[boot_rows]
      }
    }),
    lapply(as.list(data)[right_cols], function(col) {
      if (!is.null(dim(col))) {
        col[data_rows, , drop = FALSE]
      } else {
        col[data_rows]
      }
    })
  )
  structure(
    out_cols,
    class = "data.frame",
    row.names = .set_row_names(length(boot_rows))
  )
}

generate_fwb_bootstrap_weights <- function(
  data,
  id_var = "id",
  n_boot,
  weight_dist = "exponential"
) {
  if (!id_var %in% names(data)) {
    mostr_abort("id_var '", id_var, "' not found in data")
  }

  weight_dist <- match.arg(weight_dist, choices = "exponential")
  cluster_ids <- unique(data[[id_var]])
  n_clusters <- length(cluster_ids)
  fwb_samples <- vector("list", n_boot)

  for (i in seq_len(n_boot)) {
    raw_weights <- stats::rexp(n_clusters, rate = 1)
    weight_mean <- mean(raw_weights)
    if (!is.finite(weight_mean) || weight_mean <= 0) {
      mostr_abort("Invalid fractional bootstrap weights generated.")
    }

    fwb_samples[[i]] <- data.frame(
      original_id = cluster_ids,
      fwb_weight = raw_weights / weight_mean,
      boot_id = i
    )
  }

  fwb_samples
}

materialize_fwb_bootstrap_sample <- function(fwb_weights, data, id_var) {
  if (!all(c("original_id", "fwb_weight", "boot_id") %in% names(fwb_weights))) {
    mostr_abort(
      "`fwb_weights` must contain original_id, fwb_weight, and boot_id columns."
    )
  }

  idx <- match(
    as.character(data[[id_var]]),
    as.character(fwb_weights$original_id)
  )
  if (anyNA(idx)) {
    missing_ids <- unique(as.character(data[[id_var]])[is.na(idx)])
    mostr_abort(
      "Some data IDs were not found in the fractional bootstrap weights: ",
      paste(utils::head(missing_ids, 5), collapse = ", "),
      if (length(missing_ids) > 5) " ..." else "",
      "."
    )
  }

  boot_data <- data
  boot_data$fwb_weight <- fwb_weights$fwb_weight[idx]
  boot_data$boot_id <- fwb_weights$boot_id[idx]
  boot_data
}

fwb_baseline_weights <- function(fwb_weights, baseline_data, id_var) {
  if (!id_var %in% names(baseline_data)) {
    mostr_abort("ID variable '", id_var, "' not found in baseline data.")
  }

  idx <- match(
    as.character(baseline_data[[id_var]]),
    as.character(fwb_weights$original_id)
  )
  if (anyNA(idx)) {
    missing_ids <- unique(as.character(baseline_data[[id_var]])[is.na(idx)])
    mostr_abort(
      "Some baseline IDs were not found in the fractional bootstrap weights: ",
      paste(utils::head(missing_ids, 5), collapse = ", "),
      if (length(missing_ids) > 5) " ..." else "",
      "."
    )
  }

  fwb_weights$fwb_weight[idx]
}


#' Apply Function to Bootstrap Samples with Parallelization
#'
#' Helper function to apply an analysis function to bootstrap samples with
#' optional parallel processing. Handles just-in-time materialization of
#' bootstrap data for memory efficiency.
#'
#' @param boot_samples List of bootstrap ID lookups from
#'   \code{\link{fast_group_bootstrap}}. Each element should be a data frame
#'   with columns: original_id, new_id, boot_id.
#' @param analysis_fn Function to apply to each bootstrap sample. Should accept
#'   a data frame and return a result (can be any type).
#' @param data The original data frame (before bootstrap sampling). This will
#'   be joined with boot_samples on each worker to materialize the data.
#' @param id_var Name of the grouping variable in data (e.g., "id")
#' @param workers Number of workers for parallel processing. If NULL (default)
#'   or 1, sequential processing is used. If > 1, uses parallel processing with
#'   future.callr::callr strategy.
#' @param packages Character vector of packages needed by \code{analysis_fn}.
#'   Default is c("rms", "VGAM", "Hmisc", "stats", "dplyr")
#' @param globals Character vector of global variables/functions needed by
#'   \code{analysis_fn}. These will be exported to each worker.
#'
#' @return A list of length \code{length(boot_samples)} containing the results
#'   from applying \code{analysis_fn} to each bootstrap sample.
#'
#' @details
#' This function implements a memory-efficient just-in-time bootstrap approach:
#' \enumerate{
#'   \item Bootstrap ID lookups are distributed to workers (minimal memory)
#'   \item Each worker receives a copy of the original data
#'   \item Worker materializes bootstrap data by joining IDs with original data
#'   \item Worker runs analysis and returns only the result
#'   \item Full bootstrap datasets are never stored in memory simultaneously
#' }
#'
#' If \code{workers} is NULL or 1, uses sequential processing with \code{lapply()}.
#' If \code{workers > 1}, uses future.callr::callr strategy for parallel
#' processing, which provides isolated R processes for each worker.
#'
#' @importFrom furrr future_map furrr_options
#' @importFrom future plan
#' @importFrom future.callr callr
#' @noRd

bootstrap_worker_packages <- function(model) {
  fit_model <- bootstrap_refit_model(model)
  engine_packages <- if (inherits(fit_model, c("mostm_orm", "orm"))) {
    c("rms", "Hmisc", "stats")
  } else if (inherits(fit_model, c("mostm_vglm", "vglm"))) {
    c("VGAM", "stats")
  } else {
    c("rms", "VGAM", "Hmisc", "stats")
  }
  unique(c(engine_packages, bootstrap_formula_packages(fit_model)))
}

# Packages whose functions the model formula calls by bare name, such as rms
# for `rcs(time, 4)` or splines for `ns(time, 3)`. A parallel worker is a fresh
# R process that attaches only the packages it is given, so without these every
# refit failed with 'could not find function "..."' and the call stopped with
# "All bootstrap iterations failed". The functions are looked up where the
# formula is evaluated, its environment, as the refit does.
bootstrap_formula_packages <- function(model) {
  if (is.null(model)) {
    return(character(0))
  }
  fit_model <- tryCatch(bootstrap_refit_model(model), error = function(e) model)
  formula <- tryCatch(
    markov_model_refit_args(fit_model)[["formula"]] %||%
      stats::formula(fit_model),
    error = function(e) NULL
  )
  if (!inherits(formula, "formula")) {
    return(character(0))
  }
  env <- environment(formula) %||% globalenv()
  fun_names <- unique(all.names(formula, functions = TRUE))
  fun_names <- setdiff(fun_names, all.vars(formula))
  packages <- character(0)
  for (fn in fun_names) {
    f <- get0(fn, envir = env, mode = "function")
    fenv <- if (is.function(f)) environment(f)
    if (is.environment(fenv) && isNamespace(fenv)) {
      packages <- c(packages, getNamespaceName(fenv))
    }
  }
  # base is always attached, and the workers load mostr itself through the
  # functions they run.
  setdiff(unique(unname(packages)), c("base", "mostr"))
}

# Strip heavy covariance diagnostic matrices (`scores`, `meat`,
# `influence_beta_obs`) before serializing a fitted model to parallel bootstrap
# workers. Bootstrap refits run coefficients-only and prediction never reads
# these observation-level matrices, so dropping them avoids shipping N x p
# matrices to every worker process.
strip_bootstrap_worker_model <- function(model) {
  if (inherits(model, "mostm") && is.list(model$vcov) && is.list(model$vcov$info)) {
    model$vcov$info$scores <- NULL
    model$vcov$info$meat <- NULL
    model$vcov$info$influence_beta_obs <- NULL
    return(model)
  }
  if (inherits(model, "robcov_vglm") && is.list(model)) {
    model$scores <- NULL
    model$meat <- NULL
    model$influence_beta_obs <- NULL
    return(model)
  }
  model
}

bootstrap_closure_model <- function(analysis_fn) {
  if (!is.function(analysis_fn)) {
    return(NULL)
  }
  env <- environment(analysis_fn)
  if (!is.environment(env) || !exists("model", envir = env, inherits = FALSE)) {
    return(NULL)
  }
  model <- get("model", envir = env, inherits = FALSE)
  if (!inherits(model, c("mostm", "orm", "vglm", "robcov_vglm"))) {
    return(NULL)
  }
  model
}

apply_to_bootstrap <- function(
  boot_samples,
  analysis_fn,
  data,
  id_var,
  workers = NULL,
  packages = c("rms", "VGAM", "Hmisc", "stats"),
  globals = character(0)
) {

  # Determine whether to parallelize based on workers
  use_parallel <- !is.null(workers) && workers > 1
  row_plan <- bootstrap_row_plan(data, id_var)
  materialize_indexed <- materialize_bootstrap_sample_indexed
  record_crossings <- run_draw_recording_crossings
  record_failure <- run_draw_recording_failure

  # Wrapper function that materializes data then runs analysis
  wrapper_fn <- function(boot_ids) {
    if (use_parallel) {
      # Prevent parallel R workers from oversubscribing OpenMP threads.
      old_threads <- options(mostr.threads = 1L)
      on.exit(options(old_threads), add = TRUE)
    }
    # Materialize bootstrap sample from ID lookup
    boot_data <- materialize_indexed(
      boot_ids,
      data,
      id_var,
      row_plan
    )

    # Run user's analysis function. Samples whose cut-points cross are
    # counted and reported together below, and so are failed samples.
    record_failure(function() record_crossings(analysis_fn, boot_data))
  }

  # Apply function to bootstrap samples
  if (use_parallel) {
    closure_model <- bootstrap_closure_model(analysis_fn)
    worker_packages <- unique(c(
      packages,
      bootstrap_formula_packages(closure_model)
    ))
    if (!is.null(closure_model)) {
      env <- environment(analysis_fn)
      if (!bindingIsLocked("model", env)) {
        stripped_model <- strip_bootstrap_worker_model(closure_model)
        assign("model", stripped_model, envir = env)
        on.exit(assign("model", closure_model, envir = env), add = TRUE)
      }
    }
    # `plan(new)` returns the user's whole plan; `plan()` alone returns only
    # its outer level, and restoring from that dropped any nested levels.
    old_plan <- plan(callr, workers = workers)
    on.exit(plan(old_plan), add = TRUE)

    results <- furrr::future_map(
      boot_samples,
      wrapper_fn,
      .options = furrr::furrr_options(
        packages = worker_packages,
        globals = c(
          globals,
          "use_parallel",
          "data",
          "id_var",
          "analysis_fn",
          "row_plan",
          "materialize_indexed",
          "record_crossings",
          "record_failure"
        )
      )
    )
  } else {
    results <- lapply(boot_samples, wrapper_fn)
  }
  stop_crossed_threshold_draws(results, "bootstrap samples", "sample")

  return(collect_failed_draws(results))
}

apply_to_fwb_bootstrap <- function(
  fwb_samples,
  analysis_fn,
  data,
  id_var,
  workers = NULL,
  packages = c("rms", "VGAM", "Hmisc", "stats"),
  globals = character(0)
) {
  use_parallel <- !is.null(workers) && workers > 1
  materialize_fwb <- materialize_fwb_bootstrap_sample
  record_crossings <- run_draw_recording_crossings
  record_failure <- run_draw_recording_failure

  wrapper_fn <- function(fwb_weights) {
    if (use_parallel) {
      # Prevent parallel R workers from oversubscribing OpenMP threads.
      old_threads <- options(mostr.threads = 1L)
      on.exit(options(old_threads), add = TRUE)
    }
    boot_data <- materialize_fwb(fwb_weights, data, id_var)
    record_failure(function() {
      record_crossings(analysis_fn, boot_data, fwb_weights)
    })
  }

  if (use_parallel) {
    closure_model <- bootstrap_closure_model(analysis_fn)
    worker_packages <- unique(c(
      packages,
      bootstrap_formula_packages(closure_model)
    ))
    if (!is.null(closure_model)) {
      env <- environment(analysis_fn)
      if (!bindingIsLocked("model", env)) {
        stripped_model <- strip_bootstrap_worker_model(closure_model)
        assign("model", stripped_model, envir = env)
        on.exit(assign("model", closure_model, envir = env), add = TRUE)
      }
    }
    # `plan(new)` returns the user's whole plan; `plan()` alone returns only
    # its outer level, and restoring from that dropped any nested levels.
    old_plan <- plan(callr, workers = workers)
    on.exit(plan(old_plan), add = TRUE)

    results <- furrr::future_map(
      fwb_samples,
      wrapper_fn,
      .options = furrr::furrr_options(
        packages = worker_packages,
        globals = c(
          globals,
          "use_parallel",
          "data",
          "id_var",
          "analysis_fn",
          "materialize_fwb",
          "record_crossings",
          "record_failure"
        )
      )
    )
  } else {
    results <- lapply(fwb_samples, wrapper_fn)
  }
  stop_crossed_threshold_draws(results, "bootstrap samples", "sample")

  collect_failed_draws(results)
}

# A bootstrap draw fails when its analysis returns NULL, after a warning that
# says why (for example "Bootstrap model fitting failed: ..."). This runs one
# draw (`run()`, without arguments) and, if it fails, returns a
# `mostr_failed_draw` marker holding the message of the draw's last warning,
# so that `keep_successful_draws()` can report the reason. The warnings
# themselves still reach the user.
run_draw_recording_failure <- function(run) {
  reason <- NULL
  result <- withCallingHandlers(
    run(),
    warning = function(w) {
      reason <<- conditionMessage(w)
    }
  )
  if (is.null(result)) {
    return(structure(list(reason = reason), class = "mostr_failed_draw"))
  }
  result
}

# Turns the failure markers of `run_draw_recording_failure()` back into NULL
# results and keeps their reasons in the "failure_reasons" attribute (NA for
# a successful draw or an unknown reason).
collect_failed_draws <- function(results) {
  failed <- vapply(results, inherits, logical(1), what = "mostr_failed_draw")
  reasons <- rep(NA_character_, length(results))
  reasons[failed] <- vapply(
    results[failed],
    function(marker) marker$reason %||% NA_character_,
    character(1)
  )
  results[failed] <- list(NULL)
  attr(results, "failure_reasons") <- reasons
  results
}

# The successful draws of a bootstrap loop. Each failed draw has already
# warned on its own; this adds one warning that says how many draws failed,
# since the intervals then rest on fewer draws, and the first reason. When
# every draw failed, it stops.
keep_successful_draws <- function(results) {
  n_draws <- length(results)
  failed <- which(vapply(results, is.null, logical(1)))
  reasons <- attr(results, "failure_reasons")
  first_reason <- if (length(failed) > 0L && length(reasons) == n_draws) {
    reasons[failed[1L]]
  } else {
    NA_character_
  }
  first_text <- if (length(failed) > 0L) {
    paste0(
      " The first failure (draw ",
      failed[1L],
      ")",
      if (is.na(first_reason)) "." else paste0(": ", first_reason)
    )
  }
  if (length(failed) == n_draws) {
    mostr_abort("All bootstrap iterations failed.", first_text)
  }
  if (length(failed) > 0L) {
    n_left <- n_draws - length(failed)
    warning(
      length(failed),
      " of the ",
      n_draws,
      " bootstrap draws failed and ",
      if (length(failed) == 1L) "was" else "were",
      " left out, so the confidence intervals rest on the other ",
      n_left,
      if (n_left == 1L) " draw." else " draws.",
      first_text,
      call. = FALSE
    )
  }
  results[setdiff(seq_len(n_draws), failed)]
}


#' Bootstrap Analysis Wrapper
#'
#' Common bootstrap analysis steps used across multiple bootstrap functions.
#' Drops states absent from the sample and refits the model.
#'
#' @param boot_data Bootstrap sample data frame
#' @param model Original fitted model to update with bootstrap data
#' @param factor_cols Character vector of the state columns (e.g.,
#'   c("y", "yprev"))
#' @param original_data Original data frame before bootstrap sampling
#' @param y_levels Original outcome state labels (e.g., 1:6)
#' @param absorb Absorbing state label(s)
#' @param use_coefstart Logical indicating whether to use starting coefficients
#'   from the original model when refitting (only for vglm models). Starting
#'   values (these or a `coefstart` stored with the fit) are used only when
#'   no state column of the sample lost a level; a failed refit with starting
#'   values is retried once without them.
#' @param fit_weights Optional non-negative row weights for the bootstrap fit.
#' @param response_col The response column, whose states are the refit's
#'   outcome states; by default the response of the model formula.
#'
#' @return A list with components:
#'   \itemize{
#'     \item model: Refitted model on bootstrap data (or NULL if fitting failed)
#'     \item data: Bootstrap data, each factor state column without the levels
#'       it does not hold
#'     \item ylevels: The original labels of the outcome states present (or
#'       NULL if `y_levels` was not provided)
#'     \item absorb: The labels of the absorbing states present (or NULL)
#'     \item missing_states: Character vector of the labels of the outcome
#'       states that the sample's response lacks
#'   }
#'
#' @details
#' This function wraps common bootstrap operations:
#' 1. Drop from each factor state column the levels it does not hold in the
#'    sample, keeping the original labels (`drop_absent_states()`). The
#'    refit's outcome states are those of the response column.
#' 2. Refit the model on the bootstrap data, with the rms `datadist` option
#'    unset (see `use_coefstart` for starting values)
#'
#' @seealso `drop_absent_states()`, `fast_group_bootstrap()`,
#'   `apply_to_bootstrap()`
#'
#' @noRd
bootstrap_analysis_wrapper <- function(
  boot_data,
  model,
  factor_cols,
  original_data,
  y_levels = NULL,
  absorb = NULL,
  use_coefstart = FALSE,
  fit_weights = NULL,
  response_col = bootstrap_response_column(model)
) {
  fit_model <- bootstrap_refit_model(model)

  prior_weight_column <- markov_model_prior_weight_column(fit_model)
  if (!is.null(prior_weight_column)) {
    # Fail early rather than refitting without the stored row weights.
    bootstrap_prior_weights(boot_data, prior_weight_column)
  }

  if (!is.null(fit_weights)) {
    if (
      !is.numeric(fit_weights) ||
        length(fit_weights) != nrow(boot_data) ||
        any(!is.finite(fit_weights)) ||
        any(fit_weights < 0)
    ) {
      mostr_abort("`fit_weights` must be non-negative finite row weights.")
    }

    original_weights <- bootstrap_original_fit_weights(fit_model, boot_data)
    boot_data$.mostr_fit_weight <- original_weights * fit_weights
  }

  # A sample can lack a state as an outcome or as a previous state. Its
  # refit's outcome states are those of the response, and each previous-state
  # column keeps the states it holds, all under their original labels.
  present <- drop_absent_states(
    data = boot_data,
    factor_cols = factor_cols,
    response_col = response_col,
    original_data = original_data,
    y_levels = y_levels,
    absorb = absorb
  )

  boot_data <- present$data
  boot_ylevels <- present$ylevels
  boot_absorb <- present$absorb
  missing_states <- present$missing_levels

  # rms fitting functions read the user's `datadist` option, and stop when it
  # names an object that does not exist. The coefficients do not depend on it,
  # so refits run with the option unset; it is restored on exit.
  old_options <- options(datadist = NULL)
  on.exit(options(old_options), add = TRUE)

  # Starting coefficients, whether the original fit's (`use_coefstart`) or a
  # `coefstart` stored with the fit, only match a sample whose state columns
  # keep every level: a missing outcome state removes an intercept, a missing
  # previous-state level a slope. Such samples are refitted without any
  # starting values. Other refits with starting values are retried once
  # without them if they fail, e.g. when a covariate level is absent.
  coefstart <- NULL
  if (use_coefstart && inherits(fit_model, c("mostm_vglm", "vglm"))) {
    coefstart <- stats::coef(fit_model)
  }
  uses_coefstart <- length(missing_states) == 0 &&
    !isTRUE(present$levels_dropped) &&
    (!is.null(coefstart) ||
      !is.null(bootstrap_model_call(fit_model)$coefstart))
  refit <- function(with_coefstart) {
    update_bootstrap_model(
      fit_model,
      boot_data,
      fit_weights = fit_weights,
      coefstart = if (with_coefstart) coefstart else NULL,
      drop_coefstart = !with_coefstart
    )
  }

  m_boot <- tryCatch(
    if (uses_coefstart) {
      tryCatch(refit(TRUE), error = function(e) refit(FALSE))
    } else {
      refit(FALSE)
    },
    error = function(e) {
      warning("Bootstrap model fitting failed: ", e$message)
      return(NULL)
    }
  )

  return(list(
    model = m_boot,
    data = boot_data,
    ylevels = boot_ylevels,
    absorb = boot_absorb,
    missing_states = missing_states
  ))
}

# `use_coefstart = TRUE` starts each refit from the original coefficients.
# Only `vglm` refits take starting coefficients, and only the refit methods
# refit, so anywhere else the argument would silently do nothing; it is an
# error instead. `method = NULL` skips the method check for internal refit
# callers.
check_use_coefstart <- function(use_coefstart, model, method = NULL) {
  if (
    !is.logical(use_coefstart) ||
      length(use_coefstart) != 1L ||
      is.na(use_coefstart)
  ) {
    mostr_abort("`use_coefstart` must be `TRUE` or `FALSE`.")
  }
  if (!use_coefstart) {
    return(invisible(NULL))
  }
  if (!is.null(method) && !method %in% c("bootstrap", "fwb")) {
    mostr_abort(
      "`use_coefstart` applies only to `method = \"bootstrap\"` and ",
      "`method = \"fwb\"`, which refit the model; `method = \"",
      method,
      "\"` does not refit it. Use `use_coefstart = FALSE`, the default."
    )
  }
  if (!is.null(model) && !inherits(model, c("mostm_vglm", "vglm", "robcov_vglm"))) {
    engine <- markov_model_engine(model) %||% class(model)[1L]
    mostr_abort(
      "`use_coefstart` can be `TRUE` only for models fitted with ",
      "`engine = \"vglm\"`, because only vglm refits start from the ",
      "original coefficients; this model was fitted with `engine = \"",
      engine,
      "\"`. Use `use_coefstart = FALSE`, the default."
    )
  }
  invisible(NULL)
}

bootstrap_refit_model <- function(model) {
  if (inherits(model, "mostm")) {
    return(model)
  }
  if (inherits(model, "robcov_vglm")) {
    if (is.null(model$vglm_fit)) {
      mostr_abort(
        "The supplied robcov_vglm object does not contain the original vglm fit."
      )
    }
    return(model$vglm_fit)
  }

  model
}

# The data column holding the fitted model's response, for example `state` in
# `ordered(state) ~ yprev + time`. A bootstrap refit drops a state that its
# resample lacks from the levels of this column and of the previous-state
# columns.
# Every `mostm()` fit has a readable formula; `"y"` is used only for objects
# without one, such as the stand-in models of the package tests.
bootstrap_response_column <- function(model) {
  model_chk <- if (inherits(model, "mostm")) {
    model$fit
  } else if (inherits(model, "robcov_vglm")) {
    model$vglm_fit
  } else {
    model
  }
  formula <- tryCatch(
    if (isS4(model_chk)) {
      stats::formula(model_chk)
    } else {
      model_chk$sformula %||% stats::formula(model_chk)
    },
    error = function(e) NULL
  )
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    return("y")
  }
  response <- all.vars(formula[[2L]])
  if (length(response) != 1L) {
    return("y")
  }
  response
}

# The state columns of a bootstrap refit: the response and the previous-state
# columns that are present in the refit data.
bootstrap_state_columns <- function(model, refit_data, p_var, p2_var = NULL) {
  intersect(
    c(bootstrap_response_column(model), p_var, p2_var),
    names(refit_data)
  )
}

# Which of `states` each resample of `boot_ids` holds in the columns `cols` of
# `refit_data`: a logical matrix with one row per resample and one column per
# state. Participants are matched through `id_var` and the resamples'
# `original_id`, so the check runs on the sampled IDs before any refit.
bootstrap_state_presence <- function(boot_ids, refit_data, id_var, cols, states) {
  states <- as_state_labels(states)
  cols <- intersect(cols, names(refit_data))
  ids <- as.character(refit_data[[id_var]])
  participants <- unique(ids)
  # One row per participant: does the participant hold the state in any of `cols`?
  holds <- matrix(FALSE, nrow = length(participants), ncol = length(states))
  row_participant <- match(ids, participants)
  for (col in cols) {
    state_idx <- match(as_state_labels(refit_data[[col]]), states)
    keep <- !is.na(state_idx)
    holds[cbind(row_participant[keep], state_idx[keep])] <- TRUE
  }
  out <- matrix(
    FALSE,
    nrow = length(boot_ids),
    ncol = length(states),
    dimnames = list(NULL, states)
  )
  for (b in seq_along(boot_ids)) {
    sampled <- match(unique(as.character(boot_ids[[b]]$original_id)), participants)
    sampled <- sampled[!is.na(sampled)]
    out[b, ] <- colSums(holds[sampled, , drop = FALSE]) > 0
  }
  out
}

# "state 2 in 1 of the 2 resamples; state 3 in ..." for the named counts of
# resamples `counts` out of `n_boot`.
bootstrap_count_text <- function(counts, n_boot) {
  paste0(
    "state ",
    names(counts),
    " in ",
    counts,
    " of the ",
    n_boot,
    " resamples",
    collapse = "; "
  )
}

# Whether the model was fitted with an explicit `constraints` argument
# (`engine = "vglm"`), as recorded in the stored `mostm()` arguments or call.
bootstrap_has_explicit_constraints <- function(model) {
  fit_model <- bootstrap_refit_model(model)
  !is.null(markov_model_refit_args(model)[["constraints"]]) ||
    !is.null(markov_model_refit_args(fit_model)[["constraints"]]) ||
    "constraints" %in% names(bootstrap_model_call(fit_model))
}

# Constraint matrices passed to `vglm()` have one row per cut-point of the
# full fit. The refit of an ordinary bootstrap resample that lacks an outcome
# state has fewer cut-points, so the matrices no longer fit it and the refit
# fails, leaving out exactly the draws without that state. Such resamples are
# refused before any refit. Without explicit `constraints` (for example with
# `parallel = FALSE ~ tx` in the family) VGAM builds the matrices for each
# refit, and nothing is refused. `fwb = TRUE` names `method = "fwb"` as the
# way out for `inferences()`.
check_bootstrap_constraint_outcomes <- function(
  boot_ids,
  refit_data,
  id_var,
  response_col,
  model,
  fwb = TRUE
) {
  if (!bootstrap_has_explicit_constraints(model)) {
    return(invisible(NULL))
  }
  states <- observed_state_labels(refit_data, response_col)
  present <- bootstrap_state_presence(
    boot_ids,
    refit_data = refit_data,
    id_var = id_var,
    cols = response_col,
    states = states
  )
  counts <- colSums(!present)
  names(counts) <- states
  counts <- counts[counts > 0L]
  if (length(counts) == 0L) {
    return(invisible(NULL))
  }
  mostr_abort(
    "The model was fitted with explicit `constraints`, and the ordinary ",
    "bootstrap drew resamples in which no participant moves into an outcome ",
    "state: ",
    bootstrap_count_text(counts, length(boot_ids)),
    ". The constraint matrices have one row per cut-point of the full model, ",
    "so they don't fit the refit of such a resample, which has fewer ",
    "cut-points. ",
    if (fwb) {
      "Use `method = \"fwb\"`, which keeps every participant in every refit."
    } else {
      paste0(
        "Merge rarely observed states, or fit the model without explicit ",
        "`constraints` (for example with `parallel = FALSE ~ tx` in the ",
        "family), so that VGAM builds the constraint matrices for each refit."
      )
    }
  )
}

bootstrap_original_fit_weights <- function(model, data) {
  # `mostm()` fits store their row weights as a column of the refit data, so
  # resampled rows carry their own weights. Unweighted fits have unit weights.
  prior_weight_column <- markov_model_prior_weight_column(model)
  if (is.null(prior_weight_column)) {
    return(rep(1, nrow(data)))
  }
  bootstrap_prior_weights(data, prior_weight_column)
}

bootstrap_prior_weights <- function(data, column) {
  if (!column %in% names(data)) {
    mostr_abort(
      "The bootstrap data do not contain the model's row weights (column `",
      column,
      "`). Resample the refit data stored on the fitted model."
    )
  }
  weights <- data[[column]]
  if (!is.numeric(weights) || any(!is.finite(weights)) || any(weights < 0)) {
    mostr_abort(
      "Original model weights must be non-negative finite row weights."
    )
  }
  weights
}

update_bootstrap_model <- function(
  model,
  boot_data,
  fit_weights = NULL,
  coefstart = NULL,
  drop_coefstart = FALSE
) {
  refit_args <- markov_model_refit_args(model)

  # The stored call is the `mostm()` call, so the refit calls `mostm()` with
  # the original engine.
  refit_call <- bootstrap_model_call(model)
  refit_call$data <- quote(boot_data)

  # Stored refit data already exclude the rows removed by `subset`, and
  # starting values are aligned with the original rows, so neither applies to
  # resampled data.
  refit_call$subset <- NULL
  refit_call$etastart <- NULL
  refit_call$mustart <- NULL

  # Row weights come from columns of the resampled data: FWB refits use the
  # original weights times the random weights; ordinary refits use the
  # weights `mostm()` stored with each row.
  prior_weight_column <- markov_model_prior_weight_column(model)
  if (!is.null(fit_weights)) {
    refit_call$weights <- quote(.mostr_fit_weight)
  } else if (!is.null(prior_weight_column)) {
    refit_call$weights <- as.name(prior_weight_column)
  }

  # Starting coefficients supplied for this refit replace a stored
  # `coefstart`; `drop_coefstart` removes the stored one as well.
  if (!is.null(coefstart)) {
    refit_call$coefstart <- quote(coefstart)
  } else if (drop_coefstart) {
    refit_call$coefstart <- NULL
  }

  # `mostm()` stores its argument values from fit time. Inline them so the
  # refit does not re-evaluate expressions that may refer to variables local
  # to the user's fitting frame or changed after fitting.
  inlined <- intersect(names(refit_args), setdiff(names(refit_call), ""))
  inlined <- setdiff(inlined, c("data", "weights"))
  if (!is.null(coefstart)) {
    inlined <- setdiff(inlined, "coefstart")
  }
  for (nm in inlined) {
    refit_call[nm] <- list(refit_args[[nm]])
  }

  # Refits need only the coefficients, so `mostm()` skips the
  # participant-clustered covariance and the starting profiles.
  suppress_expected_refit_warnings(
    model,
    markov_with_coefficients_only_refit(eval(refit_call))
  )
}

bootstrap_model_call <- function(model) {
  if (inherits(model, "mostm")) {
    return(model$call)
  }
  if (isS4(model)) {
    return(tryCatch(methods::slot(model, "call"), error = function(e) NULL))
  }
  model$call
}

# While `refit_coefficients_only` is TRUE, `mostm()` fits only the
# coefficients: it skips the participant-clustered covariance, the starting
# profiles, and the duplicate-visit warning.
markov_refit_coefficients_only <- function() {
  isTRUE(mostr_state("refit_coefficients_only"))
}

markov_with_coefficients_only_refit <- function(expr) {
  with_mostr_state("refit_coefficients_only", TRUE, expr)
}

# A refit of an orm model runs `rms::orm()` again, so it hides the same
# warning as the original fit in `mostm()`.
suppress_expected_refit_warnings <- function(model, expr) {
  if (!inherits(model, c("mostm_orm", "orm"))) {
    return(expr)
  }
  suppress_orm_weights_warning(expr)
}

# Whenever it is given weights, `rms::orm()` warns "currently weights are
# ignored in model validation and bootstrapping orm fits". The warning is
# about rms's own `validate()` and `bootcov()`, which mostr never calls;
# mostr's bootstrap and fractional weighted bootstrap refit with each row's
# weight, so the warning would tell users that their weights are lost when
# they are not. Only this exact message is muffled, so every other warning
# from the fit, such as one about convergence, still reaches the user.
suppress_orm_weights_warning <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      if (
        grepl(
          "currently weights are ignored in model validation and bootstrapping orm fits",
          conditionMessage(w),
          fixed = TRUE
        )
      ) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

# =============================================================================
# DIRECT FWB REFITTING (rms::orm.fit / VGAM::vglm.fit)
# =============================================================================

# Pre-extract fixed design matrices, likelihood-row-to-participant index maps,
# solver settings, and lightweight model templates so fractional weighted
# bootstrap (FWB) draws can call `rms::orm.fit()` or `VGAM::vglm.fit()`
# directly without rebuilding `model.frame()`, `model.matrix()`, `rms::Design()`,
# `rms::Penalty.matrix()`, or `VGAM:::lm2vlm.model.matrix()` on every draw.
#
# In FWB every participant receives a strictly positive random weight, so the
# set of fitted likelihood rows (`$data$fit`), factor levels, spline knots
# (`rms::rcs()`, `splines::ns()`, `stats::poly()`), and unweighted penalty
# matrices (`rms::Penalty.matrix()`) never change across draws. Returns `NULL`
# whenever the fit or `refit_data` is not eligible so callers fall back cleanly
# to `update_bootstrap_model()`.
prepare_fwb_refitter <- function(
  model,
  refit_data = NULL,
  use_coefstart = FALSE
) {
  if (!inherits(model, "mostm")) {
    return(NULL)
  }
  engine <- markov_model_engine(model)
  if (!engine %in% c("orm", "vglm")) {
    return(NULL)
  }

  fit_data <- markov_model_data(model)
  if (!is.data.frame(fit_data) || nrow(fit_data) < 1L) {
    return(NULL)
  }

  id_var <- markov_model_id_var(model)
  if (
    !is.character(id_var) ||
      length(id_var) != 1L ||
      is.na(id_var) ||
      !id_var %in% names(fit_data)
  ) {
    return(NULL)
  }

  stored_refit <- markov_model_refit_data(model)
  if (is.null(refit_data)) {
    refit_data <- stored_refit
  }
  if (!is.data.frame(refit_data) || !id_var %in% names(refit_data)) {
    return(NULL)
  }

  prior_weight_column <- markov_model_prior_weight_column(model)
  if (is.data.frame(stored_refit) && !identical(refit_data, stored_refit)) {
    # If the caller supplied a modified or subsetted `refit_data` whose rows or
    # stored prior weights differ from the model's stored refit data, fall back
    # to `update_bootstrap_model()` rather than reusing the original design.
    if (!identical(nrow(refit_data), nrow(stored_refit))) {
      return(NULL)
    }
    if (
      !is.null(prior_weight_column) &&
        (!prior_weight_column %in% names(refit_data) ||
          !identical(
            refit_data[[prior_weight_column]],
            stored_refit[[prior_weight_column]]
          ))
    ) {
      return(NULL)
    }
  }

  # Map each likelihood row in `$data$fit` to its participant index in
  # `unique(refit_data[[id_var]])`, matching the exact cluster order produced
  # by `generate_fwb_bootstrap_weights(refit_data, id_var)`. Keeping
  # `orig_id_raw` allows an O(n_clusters) `identical()` fast-path per draw.
  orig_id_raw <- unique(refit_data[[id_var]])
  unique_ids <- as.character(orig_id_raw)
  if (
    length(unique_ids) < 1L ||
      anyNA(unique_ids) ||
      anyDuplicated(unique_ids) > 0L
  ) {
    return(NULL)
  }
  fit_row_id_idx <- match(as.character(fit_data[[id_var]]), unique_ids)
  if (anyNA(fit_row_id_idx)) {
    return(NULL)
  }

  prior_weights <- NULL
  if (!is.null(prior_weight_column)) {
    if (
      !prior_weight_column %in% names(fit_data) ||
        !prior_weight_column %in% names(refit_data)
    ) {
      return(NULL)
    }
    pw <- fit_data[[prior_weight_column]]
    # Fits with zero prior weights (allowed for `orm`) fall back cleanly to
    # `update_bootstrap_model()` so zero-weight handling stays identical.
    if (
      !is.numeric(pw) ||
        length(pw) != nrow(fit_data) ||
        any(!is.finite(pw)) ||
        any(pw <= 0)
    ) {
      return(NULL)
    }
    prior_weights <- as.numeric(pw)
  }

  if (identical(engine, "orm")) {
    return(prepare_fwb_refitter_orm(
      model = model,
      fit_data = fit_data,
      id_var = id_var,
      orig_id_raw = orig_id_raw,
      unique_ids = unique_ids,
      fit_row_id_idx = fit_row_id_idx,
      prior_weights = prior_weights
    ))
  }

  prepare_fwb_refitter_vglm(
    model = model,
    fit_data = fit_data,
    id_var = id_var,
    orig_id_raw = orig_id_raw,
    unique_ids = unique_ids,
    fit_row_id_idx = fit_row_id_idx,
    prior_weights = prior_weights,
    use_coefstart = isTRUE(use_coefstart)
  )
}

prepare_fwb_refitter_orm <- function(
  model,
  fit_data,
  id_var,
  orig_id_raw,
  unique_ids,
  fit_row_id_idx,
  prior_weights
) {
  fit <- model$fit
  if (
    !inherits(fit, "orm") ||
      inherits(fit, "borm") ||
      isTRUE(fit$fail) ||
      orm_has_random_effects(fit) ||
      !is.null(fit$clusterInfo) ||
      orm_has_censored_outcome(fit)
  ) {
    return(NULL)
  }

  X <- fit$x
  y <- fit$y
  n_fit <- nrow(fit_data)
  if (
    !is.matrix(X) ||
      !is.numeric(X) ||
      nrow(X) != n_fit ||
      nrow(X) < 3L ||
      ncol(X) < 1L ||
      is.null(y) ||
      is.matrix(y) ||
      length(y) != n_fit
  ) {
    return(NULL)
  }

  if (
    is.null(fit$Design) ||
      !inherits(fit$sformula, "formula") ||
      !is.character(fit$family) ||
      length(fit$family) != 1L ||
      is.na(fit$family) ||
      is.null(fit$non.slopes) ||
      length(fit$non.slopes) != 1L ||
      !is.finite(fit$non.slopes)
  ) {
    return(NULL)
  }

  refit_args <- markov_model_refit_args(model) %||% list()
  if (
    !is.null(refit_args[["offset"]]) ||
      (!is.null(fit$offset) && any(fit$offset != 0)) ||
      (!is.null(fit$terms) && terms_has_offset(fit$terms))
  ) {
    return(NULL)
  }
  if (
    !is.null(refit_args[["method"]]) &&
      !identical(refit_args[["method"]], "orm.fit")
  ) {
    return(NULL)
  }

  coef_fit <- stats::coef(fit)
  if (!is.numeric(coef_fit) || length(coef_fit) < 1L || any(!is.finite(coef_fit))) {
    return(NULL)
  }

  has_yde <- orm_has_yde(fit)
  Z <- NULL
  ytrans <- NULL
  if (has_yde) {
    Z <- fit$z
    qyde <- as.integer(fit$qyde)
    ytrans <- refit_args[["ytrans"]] %||% fit$ytrans
    if (
      !is.matrix(Z) ||
        !is.numeric(Z) ||
        nrow(Z) != n_fit ||
        ncol(Z) != qyde ||
        (!is.function(ytrans) && !identical(ytrans, "all")) ||
        is.null(fit$zDesign) ||
        !inherits(fit$zsformula, "formula") ||
        is.null(fit$ytransmat)
    ) {
      return(NULL)
    }
  }

  penalty_matrix <- fit$penalty.matrix
  if (!is.null(penalty_matrix)) {
    if (
      !is.matrix(penalty_matrix) ||
        !is.numeric(penalty_matrix) ||
        !identical(dim(penalty_matrix), c(ncol(X), ncol(X)))
    ) {
      return(NULL)
    }
  }

  # `compstats = FALSE` skips post-fit concordance, Gini, and rank-correlation
  # summaries without changing the fitted coefficients. Do not pass `initial =
  # coef(fit)`: in rms 8.3.0, `orm.fit(initial = ...)` fails on `scale = TRUE`
  # and `yde` fits (because `initial` is not scaled and `ormfit()` hits a
  # singular Hessian with YDE) and drifts ~1e-12 on PO fits, whereas default
  # initialization matches `rms::orm()` bit-for-bit (`0.000e+00`).
  orm_args <- list(
    x = X,
    y = y,
    family = fit$family,
    compstats = FALSE
  )
  if (has_yde) {
    orm_args$Z <- Z
    orm_args$ytrans <- ytrans
  }
  if (!is.null(penalty_matrix)) {
    orm_args$penalty.matrix <- penalty_matrix
  }

  solver_arg_names <- c(
    "opt_method",
    "maxit",
    "eps",
    "gradtol",
    "abstol",
    "minstepsize",
    "maxetastep",
    "tol",
    "trace",
    "normwt",
    "scale",
    "inclpen",
    "y.precision",
    "initial"
  )
  for (nm in solver_arg_names) {
    if (!is.null(refit_args[[nm]])) {
      orm_args[[nm]] <- refit_args[[nm]]
    }
  }
  if (is.null(orm_args[["scale"]]) && !is.null(fit$xbar)) {
    orm_args$scale <- TRUE
  }

  # Build a lightweight `orm` + `mostm_orm` template once so each draw only
  # swaps fitted scalars/vectors while keeping Design, sformula, zDesign,
  # zsformula, ytransmat, and qyde intact for SOP prediction.
  fit_template <- fit
  for (drop_field in c(
    "x",
    "y",
    "z",
    "weights",
    "linear.predictors",
    "u",
    "lpe",
    "info.matrix",
    "mscore",
    "var",
    "stats",
    "model",
    "na.action"
  )) {
    fit_template[[drop_field]] <- NULL
  }
  fit_template$fail <- FALSE

  model_template <- new_mostm(
    fit = fit_template,
    engine = "orm",
    settings = model$settings,
    call = model$call,
    vcov = list(robust = NULL, model = NULL, info = NULL),
    data = list(
      fit = NULL,
      refit = NULL,
      starting_profiles = NULL,
      starting_profile_metadata = NULL,
      refit_args = NULL,
      prior_weight_column = markov_model_prior_weight_column(model)
    )
  )

  structure(
    list(
      engine = "orm",
      id_var = id_var,
      orig_id_raw = orig_id_raw,
      unique_ids = unique_ids,
      fit_row_id_idx = fit_row_id_idx,
      prior_weights = prior_weights,
      orm_args = orm_args,
      has_yde = has_yde,
      n_coef = length(coef_fit),
      coef_names = names(coef_fit),
      non_slopes = as.integer(fit$non.slopes),
      yunique_labels = as_state_labels(fit$yunique),
      fit_template = fit_template,
      model_template = model_template
    ),
    class = c("mostr_fwb_refitter_orm", "mostr_fwb_refitter")
  )
}

prepare_fwb_refitter_vglm <- function(
  model,
  fit_data,
  id_var,
  orig_id_raw,
  unique_ids,
  fit_row_id_idx,
  prior_weights,
  use_coefstart = FALSE
) {
  fit <- model$fit
  if (!inherits(fit, "vglm") || !methods::is(fit, "vglm")) {
    return(NULL)
  }

  x_raw <- tryCatch(methods::slot(fit, "x"), error = function(e) NULL)
  y_mat <- tryCatch(methods::slot(fit, "y"), error = function(e) NULL)
  n_fit <- nrow(fit_data)
  if (
    !is.matrix(x_raw) ||
      !is.numeric(x_raw) ||
      nrow(x_raw) != n_fit ||
      nrow(x_raw) < 1L ||
      ncol(x_raw) < 1L
  ) {
    return(NULL)
  }
  # `VGAM:::process.categorical.data.VGAM` accepts a 0/1 indicator matrix
  # identically to an ordered factor response; reject non-binary or multi-count
  # matrices so any unusual response encoding falls back safely.
  if (
    !is.matrix(y_mat) ||
      !is.numeric(y_mat) ||
      nrow(y_mat) != n_fit ||
      ncol(y_mat) < 2L ||
      is.null(colnames(y_mat)) ||
      any(!y_mat %in% c(0, 1)) ||
      any(rowSums(y_mat) != 1)
  ) {
    return(NULL)
  }

  family <- tryCatch(methods::slot(fit, "family"), error = function(e) NULL)
  control <- tryCatch(methods::slot(fit, "control"), error = function(e) NULL)
  constraints_fitted <- tryCatch(
    methods::slot(fit, "constraints"),
    error = function(e) NULL
  )
  terms_slot <- tryCatch(methods::slot(fit, "terms"), error = function(e) NULL)
  terms_obj <- if (is.list(terms_slot)) terms_slot$terms else NULL
  offset_slot <- tryCatch(methods::slot(fit, "offset"), error = function(e) NULL)
  xm2_slot <- tryCatch(methods::slot(fit, "Xm2"), error = function(e) NULL)
  ym2_slot <- tryCatch(methods::slot(fit, "Ym2"), error = function(e) NULL)
  misc_slot <- tryCatch(methods::slot(fit, "misc"), error = function(e) NULL)

  if (
    !inherits(family, "vglmff") ||
      !identical(tolower(as.character(family@vfamily[1L])), "cumulative") ||
      !is.list(control) ||
      !is.null(control$xij) ||
      length(xm2_slot) > 0L ||
      length(ym2_slot) > 0L ||
      (length(offset_slot) > 0L && any(offset_slot != 0)) ||
      isTRUE(misc_slot$nonparametric) ||
      !inherits(terms_obj, "terms") ||
      !is.list(constraints_fitted) ||
      length(constraints_fitted) != ncol(x_raw)
  ) {
    return(NULL)
  }

  M <- suppressWarnings(as.integer(misc_slot$M))
  if (length(M) != 1L || is.na(M) || M < 1L || M != ncol(y_mat) - 1L) {
    return(NULL)
  }

  model_coef <- tryCatch(stats::coef(fit), error = function(e) NULL)
  if (
    !is.numeric(model_coef) ||
      length(model_coef) < 1L ||
      any(!is.finite(model_coef))
  ) {
    return(NULL)
  }

  orig_assign <- attr(x_raw, "orig.assign.lm")
  if (is.null(orig_assign) || length(orig_assign) != ncol(x_raw)) {
    return(NULL)
  }

  # `mostm_fit_vglm()` overwrites `attr(fit@x, "assign")` with the per-column
  # split assignment after fitting, whereas `VGAM::cm.VGAM()` matches `parallel`
  # formulas and term-level `constraints` against `term_assign` (unless
  # `constraints` explicitly names single basis columns). Restore the exact
  # fit-time `assign` attribute before passing `x_fit` to `VGAM::vglm.fit()`.
  x_tmp <- x_raw
  attr(x_tmp, "assign") <- orig_assign
  split_assign <- tryCatch(
    split_rms_basis_assign(x_tmp, terms_obj),
    error = function(e) NULL
  )
  if (is.null(split_assign)) {
    return(NULL)
  }

  refit_args <- markov_model_refit_args(model) %||% list()
  constraints_arg <- refit_args[["constraints"]]
  constraints_name_basis_columns <- is.list(constraints_arg) &&
    any(names(constraints_arg) %in% split_assign$basis_columns)

  x_fit <- x_raw
  attr(x_fit, "assign") <- if (constraints_name_basis_columns) {
    split_assign$assign
  } else {
    split_assign$term_assign
  }

  # Pre-expand the VLM design matrix once and pass via `X.vlm.arg` when within
  # 32 MiB; avoids rebuilding `lm2vlm.model.matrix()` (~35% of `vglm.fit()`
  # time) on every draw while capping serialization overhead for parallel
  # workers on very large datasets.
  X_vlm <- NULL
  xvlm_bytes <- as.double(nrow(x_fit)) *
    as.double(M) *
    as.double(length(model_coef)) *
    8
  if (is.finite(xvlm_bytes) && xvlm_bytes <= 32 * 1024^2) {
    lm2vlm <- utils::getFromNamespace("lm2vlm.model.matrix", "VGAM")
    X_vlm <- tryCatch(
      lm2vlm(
        x_fit,
        Hlist = constraints_fitted,
        xij = control$xij,
        Xm2 = NULL
      ),
      error = function(e) NULL
    )
    if (
      !is.matrix(X_vlm) ||
        !identical(nrow(X_vlm), nrow(x_fit) * M) ||
        !identical(ncol(X_vlm), length(model_coef))
    ) {
      X_vlm <- NULL
    }
  }

  control_fit <- control
  control_fit$save.weights <- FALSE

  # Build a lightweight S4 `vglm` template once (keeping terms, xlevels,
  # contrasts, assign, constraints, family, extra, misc, and smart.prediction
  # while stripping observation-level matrices).
  fit_template <- fit
  empty_mat <- matrix(numeric(0), 0L, 0L)
  methods::slot(fit_template, "x") <- empty_mat
  methods::slot(fit_template, "y") <- empty_mat
  methods::slot(fit_template, "qr") <- list()
  methods::slot(fit_template, "residuals") <- empty_mat
  methods::slot(fit_template, "fitted.values") <- empty_mat
  methods::slot(fit_template, "predictors") <- empty_mat
  methods::slot(fit_template, "weights") <- empty_mat
  methods::slot(fit_template, "prior.weights") <- empty_mat
  methods::slot(fit_template, "effects") <- numeric(0)
  methods::slot(fit_template, "model") <- data.frame()
  methods::slot(fit_template, "R") <- empty_mat

  model_template <- new_mostm(
    fit = fit_template,
    engine = "vglm",
    settings = model$settings,
    call = model$call,
    vcov = list(robust = NULL, model = NULL, info = NULL),
    data = list(
      fit = NULL,
      refit = NULL,
      starting_profiles = NULL,
      starting_profile_metadata = NULL,
      refit_args = NULL,
      prior_weight_column = markov_model_prior_weight_column(model)
    )
  )

  structure(
    list(
      engine = "vglm",
      id_var = id_var,
      orig_id_raw = orig_id_raw,
      unique_ids = unique_ids,
      fit_row_id_idx = fit_row_id_idx,
      prior_weights = prior_weights,
      x = x_fit,
      y = y_mat,
      X_vlm = X_vlm,
      family = family,
      control = control_fit,
      constraints = constraints_arg,
      extra = refit_args[["extra"]] %||% list(),
      terms = terms_obj,
      use_coefstart = isTRUE(use_coefstart),
      model_coef = model_coef,
      stored_coefstart = refit_args[["coefstart"]],
      n_coef = length(model_coef),
      coef_names = names(model_coef),
      constraint_names = names(constraints_fitted),
      M = M,
      fit_template = fit_template,
      model_template = model_template
    ),
    class = c("mostr_fwb_refitter_vglm", "mostr_fwb_refitter")
  )
}

# Resolve fitted-row weights `prior_weights * fwb_weights[fit_row_id_idx]` from
# either a data frame (`original_id`, `fwb_weight`) or a participant weight
# vector (named by ID or aligned with `refitter$unique_ids`). Returns `NULL`
# when any weight is missing, non-finite, or `<= 0` so callers fall back
# cleanly to `update_bootstrap_model()`.
fwb_resolve_row_weights <- function(refitter, fwb_weights) {
  n_clusters <- length(refitter$unique_ids)
  w_cluster <- NULL

  if (
    is.data.frame(fwb_weights) &&
      all(c("original_id", "fwb_weight") %in% names(fwb_weights))
  ) {
    if (identical(fwb_weights$original_id, refitter$orig_id_raw)) {
      w_cluster <- fwb_weights$fwb_weight
    } else {
      pos <- match(refitter$unique_ids, as.character(fwb_weights$original_id))
      if (anyNA(pos)) {
        return(NULL)
      }
      w_cluster <- fwb_weights$fwb_weight[pos]
    }
  } else if (is.numeric(fwb_weights)) {
    wnames <- names(fwb_weights)
    if (!is.null(wnames)) {
      if (identical(wnames, refitter$unique_ids)) {
        w_cluster <- unname(fwb_weights)
      } else {
        pos <- match(refitter$unique_ids, wnames)
        if (anyNA(pos)) {
          return(NULL)
        }
        w_cluster <- unname(fwb_weights[pos])
      }
    } else if (length(fwb_weights) == n_clusters) {
      w_cluster <- fwb_weights
    } else {
      return(NULL)
    }
  } else {
    return(NULL)
  }

  if (!is.numeric(w_cluster) || length(w_cluster) != n_clusters) {
    return(NULL)
  }

  row_w <- as.numeric(w_cluster[refitter$fit_row_id_idx])
  if (!is.null(refitter$prior_weights)) {
    row_w <- refitter$prior_weights * row_w
  }
  if (any(!is.finite(row_w)) || any(row_w <= 0)) {
    return(NULL)
  }
  row_w
}

run_fwb_refit_orm <- function(refitter, row_w) {
  args <- refitter$orm_args
  args$weights <- row_w
  raw <- do.call(rms::orm.fit, args)
  if (isTRUE(raw$fail)) {
    stop_failed_orm_fit()
  }

  coefs <- raw$coefficients
  if (
    !is.numeric(coefs) ||
      length(coefs) != refitter$n_coef ||
      any(!is.finite(coefs)) ||
      !identical(names(coefs), refitter$coef_names) ||
      !identical(as.integer(raw$non.slopes), refitter$non_slopes) ||
      !identical(as_state_labels(raw$yunique), refitter$yunique_labels)
  ) {
    return(NULL)
  }

  fit_out <- refitter$fit_template
  fit_out$coefficients <- coefs
  fit_out$non.slopes <- raw$non.slopes
  fit_out$yunique <- raw$yunique
  fit_out$interceptRef <- raw$interceptRef
  fit_out$deviance <- raw$deviance
  fit_out$iter <- raw$iter
  fit_out$freq <- raw$freq
  fit_out$fail <- FALSE
  if (isTRUE(refitter$has_yde)) {
    fit_out$qyde <- raw$qyde
    fit_out$ytransmat <- raw$ytransmat
  }

  out <- refitter$model_template
  out$fit <- fit_out
  out
}

run_fwb_refit_vglm <- function(refitter, row_w, coefstart = NULL) {
  raw <- VGAM::vglm.fit(
    x = refitter$x,
    y = refitter$y,
    w = row_w,
    X.vlm.arg = refitter$X_vlm,
    offset = 0,
    etastart = NULL,
    mustart = NULL,
    coefstart = coefstart,
    family = refitter$family,
    control = refitter$control,
    qr.arg = FALSE,
    constraints = refitter$constraints,
    extra = refitter$extra,
    Terms = refitter$terms,
    function.name = "vglm"
  )

  coefs <- raw$coefficients
  if (
    !is.numeric(coefs) ||
      length(coefs) != refitter$n_coef ||
      any(!is.finite(coefs)) ||
      !identical(names(coefs), refitter$coef_names) ||
      !is.list(raw$constraints) ||
      !identical(names(raw$constraints), refitter$constraint_names) ||
      !identical(as.integer(raw$misc$M), refitter$M)
  ) {
    return(NULL)
  }

  fit_out <- refitter$fit_template
  methods::slot(fit_out, "coefficients") <- coefs
  methods::slot(fit_out, "constraints") <- raw$constraints
  methods::slot(fit_out, "iter") <- raw$iter
  methods::slot(fit_out, "rank") <- raw$rank
  methods::slot(fit_out, "criterion") <- raw$crit.list
  if (!is.null(raw$extra$colnames.y)) {
    fit_out@extra$colnames.y <- raw$extra$colnames.y
  }
  fit_out@misc$M <- raw$misc$M

  out <- refitter$model_template
  out$fit <- fit_out
  out
}

run_fwb_refit_fallback <- function(
  model,
  fwb_weights,
  boot_data = NULL,
  fit_weights = NULL,
  coefstart = NULL,
  drop_coefstart = FALSE,
  refitter = NULL
) {
  fit_model <- bootstrap_refit_model(model)
  if (is.null(boot_data)) {
    refit_src <- markov_model_refit_data(fit_model)
    id_var <- markov_model_id_var(fit_model)
    if (is.null(refit_src) || is.null(id_var)) {
      mostr_abort(
        "Cannot fall back to `update_bootstrap_model()`: `boot_data` was not ",
        "supplied and the model has no stored refit data."
      )
    }
    fw_df <- fwb_weights
    if (!is.data.frame(fw_df) && is.numeric(fw_df) && !is.null(refitter)) {
      orig_ids <- if (!is.null(names(fw_df))) {
        names(fw_df)
      } else {
        refitter$orig_id_raw
      }
      fw_df <- data.frame(
        original_id = orig_ids,
        fwb_weight = as.numeric(fw_df),
        boot_id = 1L
      )
    }
    boot_data <- materialize_fwb_bootstrap_sample(fw_df, refit_src, id_var)
    if (is.null(fit_weights)) {
      fit_weights <- boot_data$fwb_weight
    }
  }

  if (!is.null(fit_weights) && !".mostr_fit_weight" %in% names(boot_data)) {
    original_weights <- bootstrap_original_fit_weights(fit_model, boot_data)
    boot_data$.mostr_fit_weight <- original_weights * fit_weights
  }

  old_options <- options(datadist = NULL)
  on.exit(options(old_options), add = TRUE)

  update_bootstrap_model(
    fit_model,
    boot_data,
    fit_weights = fit_weights,
    coefstart = coefstart,
    drop_coefstart = drop_coefstart
  )
}

# Run one FWB model refit via the precomputed direct refitter (`rms::orm.fit()`
# or `VGAM::vglm.fit()`), falling back cleanly to `update_bootstrap_model()`
# whenever `refitter` is `NULL`, weights are non-positive/non-finite, or an
# unexpected structural mismatch occurs.
run_fwb_refit <- function(
  refitter,
  fwb_weights,
  model,
  boot_data = NULL,
  fit_weights = NULL,
  coefstart = NULL,
  drop_coefstart = FALSE
) {
  if (is.null(refitter) || !inherits(refitter, "mostr_fwb_refitter")) {
    return(run_fwb_refit_fallback(
      model = model,
      fwb_weights = fwb_weights,
      boot_data = boot_data,
      fit_weights = fit_weights,
      coefstart = coefstart,
      drop_coefstart = drop_coefstart,
      refitter = NULL
    ))
  }

  row_w <- fwb_resolve_row_weights(refitter, fwb_weights)
  if (is.null(row_w)) {
    return(run_fwb_refit_fallback(
      model = model,
      fwb_weights = fwb_weights,
      boot_data = boot_data,
      fit_weights = fit_weights,
      coefstart = coefstart,
      drop_coefstart = drop_coefstart,
      refitter = refitter
    ))
  }

  out <- if (identical(refitter$engine, "orm")) {
    run_fwb_refit_orm(refitter, row_w)
  } else if (identical(refitter$engine, "vglm")) {
    effective_coefstart <- if (isTRUE(drop_coefstart)) {
      NULL
    } else if (!is.null(coefstart)) {
      coefstart
    } else if (isTRUE(refitter$use_coefstart)) {
      refitter$model_coef
    } else {
      refitter$stored_coefstart
    }
    run_fwb_refit_vglm(refitter, row_w, coefstart = effective_coefstart)
  } else {
    NULL
  }

  if (is.null(out)) {
    return(run_fwb_refit_fallback(
      model = model,
      fwb_weights = fwb_weights,
      boot_data = boot_data,
      fit_weights = fit_weights,
      coefstart = coefstart,
      drop_coefstart = drop_coefstart,
      refitter = refitter
    ))
  }

  out
}
