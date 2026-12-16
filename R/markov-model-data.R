# Markov model data metadata helpers.
#
# `mostm()` attaches three data frames to a fitted model (all three keep every
# column of the post-`subset` input data and only patients with at least one
# fitted row):
#
# - `markov_data` (`markov_model_data()`): only the rows that entered the
#   likelihood (after `subset` and `na.omit`), in fitted order. Kept strictly
#   1-to-1 with the model's score matrix so patient-clustered sandwich and
#   unconditional variance calculations align row-for-row.
# - `markov_refit_data` (`markov_model_refit_data()`): all post-`subset` rows
#   of the fitted patients, including rows dropped by `na.omit` during fitting
#   (for example, a patient with `y = NA` on day 1 whose `yprev` and baseline
#   covariates on day 1 are observed and whose later days were fitted). Needed
#   so `markov_starting_profile_data` and bootstrap/FWB draws can both refit
#   the model (dropping the `y = NA` row again) and still extract that
#   patient's day-1 starting profile for standardization. Without it, such a
#   patient would vanish from bootstrap standardization cohorts even though
#   they were in the point estimate.
# - `markov_starting_profile_data`: one row per fitted patient taken from
#   `markov_refit_data` at `first_followup_time` (without
#   `.mostr_prior_weight`), used as default `newdata`.

# Rebuild the rows used by an rms fit. `subset` is the already evaluated row
# selection and `weight_column` names the stored row-weight column of `data`.
markov_rms_model_frame <- function(
  formula,
  data,
  dots,
  subset = NULL,
  weight_column = NULL,
  eval_env = parent.frame()
) {
  na_action <- if (!is.null(dots$na.action)) {
    eval(dots$na.action, eval_env)
  } else {
    # na.delete is the orm default na.action
    utils::getFromNamespace("na.delete", "Hmisc")
  }
  args <- list(formula = formula, data = data)
  if (!is.null(subset)) {
    args$subset <- subset
  }
  if (!is.null(weight_column)) {
    args$weights <- as.name(weight_column)
  }
  args$na.action <- na_action
  args$drop.unused.levels <- TRUE
  eval(as.call(c(list(quote(stats::model.frame)), args)))
}

validate_markov_id_var <- function(id_var, data, data_arg = "data") {
  if (!is.character(id_var) || length(id_var) != 1 || is.na(id_var)) {
    mostr_abort("`id_var` must be a character giving a single column name.")
  }
  if (!id_var %in% names(data)) {
    mostr_abort("ID variable '", id_var, "' not found in ", data_arg, ".")
  }
  id_var
}

stop_missing_mostm_id_var <- function() {
  mostr_abort(
    "`mostm()` needs `id_var`, the name of the column in `data` that ",
    "identifies patients, for example `id_var = \"id\"`. Standard errors that ",
    "allow for correlation between the transitions of one patient, the ",
    "stored starting row of each patient, and the bootstrap all need to know ",
    "which rows belong to the same patient."
  )
}

warn_duplicate_markov_id_time <- function(data, id_var, time_var = "time") {
  key <- data[c(id_var, time_var)]
  if (anyDuplicated(key) == 0L) {
    return(invisible(NULL))
  }

  # Report row indices (not ID values) so the warning stays privacy-safe.
  dup_rows <- which(duplicated(key))
  shown_rows <- paste(utils::head(dup_rows, 5L), collapse = ", ")
  row_summary <- if (length(dup_rows) > 5L) {
    paste0(shown_rows, ", ... (", length(dup_rows), " total)")
  } else {
    shown_rows
  }

  warning(
    "mostm() received data with duplicate `",
    id_var,
    "` x `",
    time_var,
    "` combinations (duplicate row(s): ",
    row_summary,
    "). This is usually accidental in Markov transition data; ",
    "automatic SOP prediction from stored data will use one prediction row ",
    "per `",
    id_var,
    "`.",
    call. = FALSE
  )

  invisible(NULL)
}

# Capture the values of the arguments a user passed to `mostm()`.
# Bootstrap and FWB refits reuse these values instead of re-evaluating the
# stored call's argument expressions, which may refer to variables that exist
# only in the user's fitting frame or that changed after fitting. Arguments
# evaluated inside `data` (or replaced at refit time) are not captured.
markov_capture_refit_args <- function(call, env, formal_names, ...) {
  skip <- c("data", "subset", "weights", "etastart", "mustart", "offset")
  call_names <- setdiff(names(call)[-1L], "")
  out <- list()

  for (nm in intersect(call_names, setdiff(formal_names, c("...", skip)))) {
    out[nm] <- list(get(nm, envir = env, inherits = FALSE))
  }

  # Treat dot arguments separately, because they are not in formal_names.
  dot_names <- ...names()
  for (i in seq_len(...length())) {
    nm <- dot_names[[i]]
    if (is.null(nm) || is.na(nm) || !nzchar(nm) || nm %in% skip) {
      next
    }
    out[nm] <- list(...elt(i))
  }

  out
}

# Name of the column in which `mostm()` stores row weights. Stored refit
# data carry this column, so bootstrap resampling keeps each row's weight.
markov_prior_weight_column <- function() {
  ".mostr_prior_weight"
}

# Evaluate a row-weight expression once, with the data and enclosing
# environment the engine would use, and validate the result.
markov_eval_prior_weights <- function(expr, data, eval_env) {
  weights <- eval(expr, data, eval_env)
  if (is.null(weights)) {
    return(NULL)
  }
  if (is.data.frame(weights)) {
    weights <- as.matrix(weights)
  }
  if (is.matrix(weights) && ncol(weights) == 1L) {
    weights <- weights[, 1L]
  }
  n_weights <- if (is.matrix(weights)) nrow(weights) else length(weights)
  if (!is.numeric(weights) || n_weights != nrow(data)) {
    mostr_abort(
      "`weights` must be numeric with one value per row of `data`."
    )
  }
  if (any(!is.finite(weights))) {
    mostr_abort("`weights` must be finite.")
  }
  if (any(weights < 0)) {
    mostr_abort("negative weights not allowed")
  }
  weights
}

markov_attach_model_data <- function(
  model,
  data,
  id_var = NULL,
  refit_data = NULL,
  starting_profile_data = NULL,
  starting_profile_metadata = NULL,
  refit_args = NULL,
  prior_weight_column = NULL
) {
  if (!is.null(refit_args)) {
    attr(model, "markov_refit_args") <- refit_args
  }
  if (!is.null(prior_weight_column)) {
    attr(model, "markov_prior_weight_column") <- prior_weight_column
  }
  if (!is.null(data)) {
    attr(model, "markov_data") <- data
  }
  if (!is.null(id_var)) {
    attr(model, "markov_id_var") <- id_var
  }
  if (!is.null(refit_data)) {
    attr(model, "markov_refit_data") <- refit_data
  }
  if (!is.null(starting_profile_data)) {
    attr(model, "markov_starting_profile_data") <- starting_profile_data
  }
  if (!is.null(starting_profile_metadata)) {
    attr(model, "markov_starting_profile_metadata") <-
      starting_profile_metadata
  }
  model
}

# Provenance: `mostm()` records the engine that fitted a model. The SOP and
# inference workflows accept only models with this record.
markov_engines <- function() {
  c("orm", "vglm", "blrm")
}

markov_set_engine <- function(model, engine) {
  if (
    !is.character(engine) ||
      length(engine) != 1L ||
      is.na(engine) ||
      !engine %in% markov_engines()
  ) {
    mostr_abort("Internal Markov model engine provenance is invalid.")
  }
  attr(model, "markov_engine") <- engine
  model
}

markov_model_engine <- function(model) {
  engine <- attr(model, "markov_engine", exact = TRUE)
  if (inherits(model, "robcov_vglm") && !is.null(model$vglm_fit)) {
    inner <- attr(model$vglm_fit, "markov_engine", exact = TRUE)
    if (!is.null(engine) && !is.null(inner) && !identical(engine, inner)) {
      return(NULL)
    }
    engine <- engine %||% inner
  }
  if (
    !is.character(engine) ||
      length(engine) != 1L ||
      is.na(engine) ||
      !engine %in% markov_engines()
  ) {
    return(NULL)
  }
  engine
}

# Names of the data columns on the right-hand side of the fitted model's
# formula, including those inside terms such as `rms::rcs(age, 3)`, `poly()`,
# interactions and a blrm `cluster(id)`, and those of a blrm partial proportional
# odds formula (`ppo`). They come from the stored formula, never from the
# coefficients. `NULL` when the variables cannot be read from the object, for
# example a formula with `.`, so that callers can leave such models alone.
markov_model_variables <- function(model) {
  model_chk <- if (inherits(model, "robcov_vglm")) model$vglm_fit else model
  formulas <- tryCatch(
    if (isS4(model_chk)) {
      list(stats::formula(model_chk))
    } else {
      list(
        model_chk$sformula %||% stats::formula(model_chk),
        model_chk$zsformula
      )
    },
    error = function(e) NULL
  )
  formulas <- Filter(Negate(is.null), formulas)
  if (
    length(formulas) == 0L ||
      !inherits(formulas[[1L]], "formula") ||
      !all(vapply(formulas, inherits, logical(1), "formula"))
  ) {
    return(NULL)
  }
  # An object that only looks like a fit, such as a robcov_vglm without its
  # vglm fit, can give an empty formula, whose right-hand side can't be read.
  variables <- tryCatch(
    unique(unlist(lapply(formulas, function(formula) {
      all.vars(formula[[length(formula)]])
    }))),
    error = function(e) NULL
  )
  if (is.null(variables) || "." %in% variables) {
    return(NULL)
  }
  # rmsb::blrm() keeps `cluster(id)` out of its stored formula. The random
  # effect of each prediction row is looked up by that column, which need not
  # be the patient ID (`blrm_cluster_var()`).
  cluster <- if (inherits(model_chk, "blrm")) model_chk$clusterInfo$name
  unique(c(variables, if (is.character(cluster)) cluster))
}

# A model derived from `source`, such as a refit or the inner vglm fit, keeps
# its engine record and, when the derived model has none of its own, its
# settings.
markov_inherit_engine <- function(model, source) {
  engine <- markov_model_engine(source)
  if (is.null(engine)) {
    return(model)
  }
  settings <- markov_model_metadata_attr(source, "markov_settings")
  if (
    inherits(settings, "markov_settings") &&
      is.null(attr(model, "markov_settings", exact = TRUE))
  ) {
    model <- markov_set_settings(model, settings)
  }
  markov_set_engine(model, engine)
}

markov_model_data <- function(model) {
  markov_model_metadata_attr(model, "markov_data")
}

# The states that occur as the previous state in the data the model was fitted
# to, as labels, or NULL when the fit does not carry those data. An absorbing
# state never occurs there: a patient in it has no further transition, so the
# model has no linear predictor for it as a previous state.
markov_fitted_previous_states <- function(model, p_var) {
  model_data <- markov_model_data(model)
  if (is.null(model_data) || !p_var %in% names(model_data)) {
    return(NULL)
  }
  values <- model_data[[p_var]]
  unique(as_state_labels(values[!is.na(values)]))
}

markov_model_id_var <- function(model, id_var = NULL) {
  id_var %||% markov_model_metadata_attr(model, "markov_id_var")
}

# The patient-ID column: `id_var` when given, otherwise the column named in the
# `mostm()` call. Every `mostm()` fit records one, so a model without it was
# not made by `mostm()` or lost its metadata; no column is guessed.
markov_require_id_var <- function(model, id_var = NULL) {
  id_var <- markov_model_id_var(model, id_var)
  if (is.null(id_var)) {
    mostr_abort(
      "The model does not record which column of its data identifies ",
      "patients. Refit it with `mostm(..., id_var = ...)`."
    )
  }
  id_var
}

# What `mostm()` recorded on the fit under `name`. A `robcov_vglm` fit may
# carry the record on the vglm fit inside it, so every reader of fit metadata
# goes through here.
markov_model_metadata_attr <- function(model, name) {
  value <- attr(model, name, exact = TRUE)
  if (!is.null(value)) {
    return(value)
  }

  if (inherits(model, "robcov_vglm") && !is.null(model$vglm_fit)) {
    return(attr(model$vglm_fit, name, exact = TRUE))
  }

  NULL
}

markov_model_refit_args <- function(model) {
  markov_model_metadata_attr(model, "markov_refit_args")
}

markov_model_prior_weight_column <- function(model) {
  markov_model_metadata_attr(model, "markov_prior_weight_column")
}

# Returns `markov_refit_data` (all post-`subset` rows of fitted patients,
# including unfitted `na.omit` rows such as a day-1 `y = NA` row needed for
# bootstrap starting profiles), falling back to `markov_data`. See file header.
markov_model_refit_data <- function(model) {
  markov_model_metadata_attr(model, "markov_refit_data") %||%
    markov_model_data(model)
}

markov_model_starting_profile_metadata <- function(model) {
  markov_model_metadata_attr(model, "markov_starting_profile_metadata")
}

markov_format_patient_ids <- function(ids, limit = 5L) {
  ids <- unique(as.character(ids))
  paste0(
    paste(utils::head(ids, limit), collapse = ", "),
    if (length(ids) > limit) " ..." else ""
  )
}

markov_validate_starting_profiles <- function(
  model,
  required_variables = NULL
) {
  profiles <- markov_model_metadata_attr(model, "markov_starting_profile_data")
  metadata <- markov_model_starting_profile_metadata(model)
  if (is.null(profiles) || is.null(metadata)) {
    mostr_abort(
      "Provide newdata: the model has no stored starting row for each ",
      "patient. Fits made by `mostm()` store these rows."
    )
  }

  id_var <- metadata$id_var
  fitted_ids <- as.character(metadata$fitted_ids)
  if (
    is.null(id_var) ||
      !id_var %in% names(profiles) ||
      anyNA(fitted_ids) ||
      any(fitted_ids == "") ||
      anyDuplicated(fitted_ids)
  ) {
    mostr_abort("Stored starting-profile patient metadata is invalid.")
  }

  profile_ids <- as.character(profiles[[id_var]])
  missing_ids <- setdiff(fitted_ids, profile_ids)
  if (length(missing_ids)) {
    mostr_abort(
      "Fitted patient(s) lack a row at the designated starting visit `",
      as.character(metadata$first_followup_time),
      "`: ",
      markov_format_patient_ids(missing_ids),
      ". A later likelihood row is not substituted for the starting profile."
    )
  }

  duplicated_ids <- unique(profile_ids[
    duplicated(profile_ids) |
      duplicated(profile_ids, fromLast = TRUE)
  ])
  if (length(duplicated_ids)) {
    mostr_abort(
      "Fitted patient(s) have multiple rows at the designated starting visit ",
      "`",
      as.character(metadata$first_followup_time),
      "`: ",
      markov_format_patient_ids(duplicated_ids),
      ". Exactly one starting profile is required per fitted patient."
    )
  }

  required <- unique(c(metadata$required_variables, required_variables))
  missing_variables <- setdiff(required, names(profiles))
  if (length(missing_variables)) {
    mostr_abort(
      "Stored starting profiles are missing required prediction variables: ",
      paste(missing_variables, collapse = ", "),
      "."
    )
  }
  incomplete <- !stats::complete.cases(profiles[, required, drop = FALSE])
  if (any(incomplete)) {
    mostr_abort(
      "Fitted patient(s) have incomplete starting-profile predictors: ",
      markov_format_patient_ids(profile_ids[incomplete]),
      ". The transition response is not required, but ID, modeled predictors, ",
      "time metadata, and the previous state must be complete."
    )
  }

  fitting_data <- markov_model_data(model)
  factor_predictors <- intersect(
    metadata$predictor_variables %||% character(),
    names(profiles)[vapply(profiles, is.factor, logical(1))]
  )
  for (variable in factor_predictors) {
    if (is.null(fitting_data) || !variable %in% names(fitting_data)) {
      next
    }
    supported <- unique(as.character(fitting_data[[variable]]))
    unsupported <- !as.character(profiles[[variable]]) %in% supported
    if (any(unsupported)) {
      mostr_abort(
        "Fitted patient(s) have unsupported factor value(s) for starting ",
        "predictor `",
        variable,
        "`: ",
        markov_format_patient_ids(profile_ids[unsupported]),
        "."
      )
    }
  }

  unexpected_ids <- setdiff(profile_ids, fitted_ids)
  if (length(unexpected_ids)) {
    mostr_abort(
      "Stored starting profiles contain patient(s) with no usable likelihood ",
      "transition: ",
      markov_format_patient_ids(unexpected_ids),
      "."
    )
  }

  profiles <- profiles[match(fitted_ids, profile_ids), , drop = FALSE]
  rownames(profiles) <- NULL
  profiles
}

markov_subset_source_data <- function(data, subset) {
  if (is.null(subset)) {
    return(list(data = data, rows = seq_len(nrow(data))))
  }

  rows <- seq_len(nrow(data))[subset]
  rows <- rows[!is.na(rows)]
  list(data = data[rows, , drop = FALSE], rows = rows)
}


markov_first_followup_time <- function(time, first_followup_time) {
  if (is.numeric(time)) {
    scheduled <- time[!is.na(time)]
    if (!length(scheduled)) {
      mostr_abort(
        "The numeric time variable has no non-missing scheduled values."
      )
    }
    if (any(!is.finite(scheduled))) {
      mostr_abort("The numeric time variable must contain only finite values.")
    }
    if (any(scheduled < 1)) {
      mostr_abort(
        "The numeric time variable contains a value below 1; follow-up time ",
        "must begin at 1 or later."
      )
    }

    if (is.null(first_followup_time)) {
      if (!1 %in% scheduled) {
        mostr_abort(
          "The default `first_followup_time = 1` is not observed in the ",
          "numeric time variable. Try setting `first_followup_time` explicitly."
        )
      }
      return(1)
    }
    if (
      !is.numeric(first_followup_time) ||
        length(first_followup_time) != 1L ||
        is.na(first_followup_time) ||
        !is.finite(first_followup_time)
    ) {
      mostr_abort(
        "For numeric time, `first_followup_time` must be one finite numeric ",
        "value."
      )
    }
    if (!first_followup_time %in% scheduled) {
      mostr_abort(
        "`first_followup_time = ",
        as.character(first_followup_time),
        "` is not observed in the numeric time variable."
      )
    }
    earliest <- min(scheduled)
    if (!identical(as.numeric(first_followup_time), as.numeric(earliest))) {
      mostr_abort(
        "For numeric time, `first_followup_time` must equal the earliest ",
        "observed scheduled time (`",
        as.character(earliest),
        "`)."
      )
    }
    return(first_followup_time)
  }

  if (!is.factor(time) && !is.character(time)) {
    mostr_abort(
      "The time variable must be numeric, factor, or character."
    )
  }
  if (is.null(first_followup_time)) {
    mostr_abort(
      "Factor and character time require an explicit `first_followup_time`."
    )
  }
  if (length(first_followup_time) != 1L || is.na(first_followup_time)) {
    mostr_abort(
      "`first_followup_time` must contain one non-missing value."
    )
  }

  resolved <- as.character(first_followup_time)
  observed <- unique(as.character(time[!is.na(time)]))
  if (!resolved %in% observed) {
    mostr_abort(
      "`first_followup_time = ",
      resolved,
      "` is not observed in the factor or character time variable."
    )
  }
  resolved
}

markov_prepare_stored_data <- function(
  data,
  formula,
  subset,
  fit_data,
  id_var,
  time_var,
  first_followup_time,
  starting_profiles = TRUE
) {
  source <- markov_subset_source_data(data, subset)
  refit_data <- source$data
  if (!starting_profiles) {
    return(list(
      refit_data = refit_data,
      starting_profile_data = NULL,
      starting_profile_metadata = NULL
    ))
  }
  scheduled_start <- markov_first_followup_time(
    refit_data[[time_var]],
    first_followup_time
  )

  fitted_ids <- unique(as.character(fit_data[[id_var]]))
  if (anyNA(fitted_ids) || any(fitted_ids == "")) {
    mostr_abort("Fitted patient IDs must be non-missing and non-empty.")
  }
  # The fitted cohort is the patients with at least one row in the fit. A
  # patient whose every row the engine dropped (a model variable is missing on
  # each) is left out of the stored data as well, so that bootstrap resamples,
  # and the cohort each draw standardises over, hold the same patients as the
  # point estimate. Bootstrap refits are unchanged: the engine dropped these
  # rows anyway. Patients excluded by `subset` were removed above and are not
  # counted as dropped.
  in_fit <- as.character(refit_data[[id_var]]) %in% fitted_ids
  dropped_ids <- unique(as.character(refit_data[[id_var]][!in_fit]))
  refit_data <- refit_data[in_fit, , drop = FALSE]
  source_rows <- source$rows[in_fit]
  at_start <- as.character(refit_data[[time_var]]) %in%
    as.character(scheduled_start)
  starting_profile_data <- refit_data[at_start, , drop = FALSE]
  # Stored row weights are fitting metadata, not prediction variables.
  starting_profile_data[[markov_prior_weight_column()]] <- NULL
  # A bookkeeping column, so it starts with `.markov_`; see
  # `markov_internal_column()`.
  starting_profile_data$.markov_source_row <- source_rows[at_start]

  predictor_terms <- stats::delete.response(stats::terms(formula, data = data))
  predictor_variables <- all.vars(predictor_terms)
  required <- unique(c(
    id_var,
    predictor_variables,
    time_var
  ))

  list(
    refit_data = refit_data,
    dropped_ids = dropped_ids,
    starting_profile_data = starting_profile_data,
    starting_profile_metadata = list(
      id_var = id_var,
      first_followup_time = scheduled_start,
      required_variables = required,
      predictor_variables = predictor_variables,
      fitted_ids = fitted_ids
    )
  )
}

# Columns that mostr adds to the stored starting profiles for its own
# bookkeeping start with `.markov_`, such as `.markov_source_row` (the row of
# the source data each profile came from). They are not patient variables, so
# no result shows them, whichever function or inference method made it.
# Results match profiles to patients through the ID column and `rowid`, not
# through these columns.
markov_internal_column <- function(names) {
  startsWith(names, ".markov_")
}

drop_markov_internal_columns <- function(data) {
  for (col in names(data)[markov_internal_column(names(data))]) {
    data[[col]] <- NULL
  }
  data
}

# The rows of `data` that a fit used, in fitted order. `frame` is the model
# frame built from `data` when the model was fitted, whose row names are those
# of the rows left after `subset` and `na.action`. A fitted model is not
# accepted: `stats::model.frame()` on a model evaluates the `data` of its call
# again, and by then the user may have changed that data frame.
markov_align_model_data <- function(data, frame) {
  if (!is.data.frame(data)) {
    return(NULL)
  }
  if (!is.data.frame(frame)) {
    mostr_abort(
      "Internal error: `markov_align_model_data()` needs the model frame of ",
      "the fit, not the fitted model."
    )
  }

  rn <- rownames(frame)
  if (length(rn) > 0 && all(rn %in% rownames(data))) {
    return(data[rn, , drop = FALSE])
  }
  data
}

# The data that SOP calls start from: the supplied `newdata`, or the starting
# profiles stored by `mostm()`. With `settings$absorb`, profiles that start in
# an absorbing state are refused here, before anything is predicted, so the
# error counts the user's profiles rather than the stacked prediction rows.
# Without `settings` (bare variable names look up values) nothing is checked.
resolve_markov_source_data <- function(model, newdata, settings = NULL) {
  time_var <- settings$time_var
  newdata_supplied <- !is.null(newdata)
  refit_data <- markov_model_refit_data(model)
  source_data <- if (newdata_supplied) {
    newdata
  } else {
    markov_validate_starting_profiles(
      model,
      required_variables = c(time_var, settings$p_var)
    )
  }

  if (!is.data.frame(source_data)) {
    mostr_abort("`newdata` must be a data frame.")
  }
  if (!is.null(settings)) {
    stop_absorbing_start(
      source_data,
      settings,
      source = if (newdata_supplied) "newdata" else "stored"
    )
  }

  list(
    source_data = source_data,
    refit_data = refit_data,
    newdata_supplied = newdata_supplied
  )
}

resolve_markov_prediction_data <- function(
  data,
  id_var,
  time_var,
  data_label = "newdata"
) {
  if (is.null(id_var) || !id_var %in% names(data)) {
    return(data)
  }

  id <- data[[id_var]]
  if (!anyDuplicated(id)) {
    return(data)
  }

  if (time_var %in% names(data)) {
    work <- data.table::data.table(
      group = factor(id),
      time = data[[time_var]],
      row = seq_along(id)
    )
    data.table::setorderv(work, c("group", "time"), na.last = TRUE)
    baseline_idx <- work$row[!is.na(work$group) & !duplicated(work$group)]
    return(data[baseline_idx, , drop = FALSE])
  }

  warning(
    data_label,
    " contains repeated IDs but no `",
    time_var,
    "` column; using the first row per ID as the prediction row.",
    call. = FALSE
  )
  data[!duplicated(id), , drop = FALSE]
}

# Each patient's starting row in a bootstrap or FWB draw: their row at
# `first_followup_time`, matched as `markov_prepare_stored_data()` matches it,
# so that every draw starts each patient where the point estimate does. Taking
# the earliest row by sorting time, as `resolve_markov_prediction_data()`
# does, starts from the wrong visit when time is character (alphabetical
# order puts "Week 10" before "Week 2") or a factor whose levels are not in
# visit order or include a visit before `first_followup_time`, such as a
# screening visit kept in the stored refit data but dropped from the fit
# (issue #47).
#
# Patients come out in the level order of `factor(id)`, the order that
# sorting by ID gave before; draws for numeric time are therefore unchanged,
# since there the earliest row is the row at `first_followup_time`.
markov_bootstrap_starting_rows <- function(
  data,
  id_var,
  time_var,
  first_followup_time
) {
  if (is.null(first_followup_time) || length(first_followup_time) != 1L) {
    mostr_abort(
      "Internal error: the model stores no `first_followup_time` to pick ",
      "each resampled patient's starting row."
    )
  }
  id <- data[[id_var]]
  at_start <- as.character(data[[time_var]]) %in%
    as.character(first_followup_time)
  at_start_ids <- as.character(id[at_start])
  all_ids <- unique(as.character(id))
  # The stored refit data hold only fitted patients, and the point estimate
  # has checked that each has exactly one row at `first_followup_time`, so a
  # miss here means a resample was built from other data.
  missing_ids <- setdiff(all_ids, at_start_ids)
  duplicated_ids <- unique(at_start_ids[duplicated(at_start_ids)])
  if (length(missing_ids) || length(duplicated_ids)) {
    mostr_abort(
      "Internal error: each resampled patient needs exactly one row at ",
      "`first_followup_time = ",
      as.character(first_followup_time),
      "`. ",
      if (length(missing_ids)) {
        paste0("No row: ", markov_format_patient_ids(missing_ids), ". ")
      },
      if (length(duplicated_ids)) {
        paste0(
          "Several rows: ",
          markov_format_patient_ids(duplicated_ids),
          "."
        )
      }
    )
  }
  rows <- which(at_start)
  # The old sort kept the data order when every patient had one row.
  if (anyDuplicated(id)) {
    rows <- rows[order(as.integer(factor(id))[rows])]
  }
  data[rows, , drop = FALSE]
}

ensure_markov_rowid <- function(data) {
  data$rowid <- seq_len(nrow(data))
  data
}
