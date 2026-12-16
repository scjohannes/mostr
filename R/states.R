# Consolidated Markov state label, coercion, and absorbing-state helpers.
#
# Wave 2A moves state helpers from `R/sops-backends.R` and
# `R/markov-model-data.R` here and adds `partition_absorbing_states()`.
# Remaining state helpers in `R/markov-data.R`, `R/markov-settings.R`,
# `R/sops-dispatch.R`, and `R/sops-engine.R` will move here in Wave 2B.

as_state_labels <- function(x) {
  as.character(x)
}

# Partition fitted outcome states into absorbing and non-absorbing index sets.
partition_absorbing_states <- function(y_levels, absorb = NULL) {
  y_labels <- as_state_labels(y_levels)
  absorb_labels <- if (is.null(absorb)) {
    character()
  } else {
    as_state_labels(absorb)
  }
  absorb_idx <- which(y_labels %in% absorb_labels)
  non_absorb_idx <- setdiff(seq_along(y_labels), absorb_idx)
  list(
    y_labels = y_labels,
    absorb_labels = absorb_labels,
    absorb_idx = as.integer(absorb_idx),
    non_absorb_idx = as.integer(non_absorb_idx),
    non_absorb_labels = y_labels[non_absorb_idx]
  )
}

coerce_previous_state_values <- function(values, prototype, p_var) {
  labels <- as_state_labels(values)

  if (is.factor(prototype)) {
    return(factor(
      labels,
      levels = levels(prototype),
      ordered = is.ordered(prototype)
    ))
  }

  if (is.integer(prototype)) {
    out <- suppressWarnings(as.integer(labels))
    if (anyNA(out) && any(!is.na(labels))) {
      mostr_abort(
        "The fitted states must be integer-compatible when the ",
        "previous-state column `",
        p_var,
        "` holds integers."
      )
    }
    return(out)
  }

  if (is.numeric(prototype)) {
    out <- suppressWarnings(as.numeric(labels))
    if (anyNA(out) && any(!is.na(labels))) {
      mostr_abort(
        "The fitted states must be numeric-compatible when the ",
        "previous-state column `",
        p_var,
        "` holds numbers."
      )
    }
    return(out)
  }

  if (is.character(prototype)) {
    return(labels)
  }

  labels
}

# `values` of the previous-state column `column` (`p_var`, or `p2_var` for the
# state two visits back) in the form the model reads them, whatever their own
# type or factor levels. The recursion builds the previous states of later
# visits with the type and levels of the starting rows' column
# (`make_previous_state_column()`), so a factor holding only the profiles' own
# states turned every other state into NA: orm then stopped with an error
# about missing transition probabilities, vglm with a dimension error from
# src/sops.cpp. A column the model reads as a factor gets its fitted levels in
# fitted order; one it reads as a number gets numbers; with neither recorded
# (a fit without its metadata) a factor gets the fitted states as levels.
# Values that are not fitted states are refused, naming the column, because
# vglm would otherwise stop in stats::model.frame() ("factor yprev has new
# levels 9") and blrm would predict from a state the model never saw.
# Missing values are left for stop_missing_predictors().
fitted_state_values <- function(model, values, column, states) {
  labels <- as_state_labels(values)
  fitted <- markov_model_refit_data(model)[[column]]
  levels <- model_factor_levels(model, column) %||%
    (if (is.factor(fitted)) levels(fitted))
  allowed <- levels %||% as_state_labels(states)
  unknown <- !is.na(values) & !labels %in% allowed
  if (any(unknown)) {
    shown <- unique(labels[unknown])
    mostr_abort(
      "`",
      column,
      "` holds ",
      paste(utils::head(shown, 5L), collapse = ", "),
      if (length(shown) > 5L) ", ...",
      " in ",
      sum(unknown),
      " of the ",
      length(values),
      " prediction rows, which ",
      if (length(shown) == 1L) "is not a state" else "are not states",
      " the model can predict from. The states of `",
      column,
      "` in the fitted model are ",
      paste(allowed, collapse = ", "),
      "."
    )
  }
  if (!is.null(levels)) {
    return(factor(
      labels,
      levels = levels,
      ordered = is.ordered(if (is.null(fitted)) values else fitted)
    ))
  }
  if (is.numeric(fitted) && !is.numeric(values)) {
    return(if (is.integer(fitted)) as.integer(labels) else as.numeric(labels))
  }
  if (is.null(fitted) && is.factor(values)) {
    return(factor(labels, levels = allowed, ordered = is.ordered(values)))
  }
  values
}

# The prediction rows with their previous-state columns in the form the model
# reads them (`fitted_state_values()`).
normalize_prediction_states <- function(model, data, settings) {
  for (column in c(settings$p_var, settings$p2_var)) {
    if (column %in% names(data)) {
      data[[column]] <- fitted_state_values(
        model,
        data[[column]],
        column,
        settings$y_levels
      )
    }
  }
  data
}

make_previous_state_column <- function(states, prototype, n, p_var) {
  values <- coerce_previous_state_values(states, prototype, p_var)
  rep(values, each = n)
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
