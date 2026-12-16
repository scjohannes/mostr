# Consolidated Markov state label, coercion, and absorbing-state helpers.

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

# A factor of state labels whose levels keep the given state order; plain
# `factor()` would sort text labels such as "home", "ward", "dead".
state_factor <- function(states) {
  labels <- as_state_labels(states)
  factor(labels, levels = unique(labels))
}

# The state labels of the columns `cols` of `data`, in state order: factor
# levels in level order, and the sorted values of numeric or character
# columns. Numeric columns are sorted together, so that `y` and `yprev`
# holding different numbers still give the numbers in order.
state_column_labels <- function(data, cols) {
  cols <- intersect(cols, names(data))
  if (is.null(data) || length(cols) == 0L) {
    return(character(0))
  }
  columns <- lapply(cols, function(col) data[[col]])
  observed <- function(x) unique(x[!is.na(x)])
  if (all(vapply(columns, is.numeric, logical(1)))) {
    return(as_state_labels(sort(unique(unlist(lapply(columns, observed))))))
  }
  unique(unlist(lapply(columns, function(x) {
    if (is.factor(x)) levels(x) else as_state_labels(sort(observed(x)))
  })))
}

# State labels sorted as numbers when they all are numbers, otherwise as text.
state_column_labels_sorted <- function(labels) {
  numbers <- suppressWarnings(as.numeric(labels))
  if (!anyNA(numbers)) {
    return(labels[order(numbers)])
  }
  sort(labels)
}

# The state labels that column `col` of `data` holds, in state order (factor
# level order; sorted values for numeric and character columns). Unlike
# `state_column_labels()`, it leaves out factor levels that no row holds.
observed_state_labels <- function(data, col) {
  if (is.null(data) || !col %in% names(data)) {
    return(character(0))
  }
  values <- data[[col]]
  held <- as_state_labels(unique(values[!is.na(values)]))
  ordered_labels <- state_column_labels(data, col)
  ordered_labels[ordered_labels %in% held]
}

#' Drop States Absent From a Bootstrap Resample
#'
#' A bootstrap resample can lack a state as an outcome, as a previous state,
#' or both. Its refit then has no outcome category, or no previous-state
#' level, for that state. This function finds the outcome states absent from
#' the response of `data` and removes, from each factor state column, the
#' levels that column does not hold. The states keep their original labels;
#' they are never renumbered.
#'
#' @param data A data frame containing the data to refit.
#' @param factor_cols Character vector of the column names holding states: the
#'   response and the previous-state columns. These may be factor, character
#'   or numeric state columns.
#' @param response_col The name of the response column, whose states are the
#'   refit's outcome states. It is treated as a state column even when it is
#'   not in `factor_cols`.
#' @param original_data Optional data frame containing the original data before
#'   subsetting. Used to determine which outcome states exist in the full data.
#' @param y_levels Optional vector of the original outcome state labels in
#'   state order (e.g., 1:6 or `c("home", "ward", "dead")`). If provided, the
#'   labels of the outcome states present are returned.
#' @param absorb Optional label(s) of the absorbing state(s). If provided, the
#'   labels of those present as outcomes are returned.
#'
#' @return A list with components:
#'   - data: The data frame, each factor state column without the levels it
#'     does not hold
#'   - ylevels: The labels of the outcome states present, in state order (if
#'     `y_levels` was provided), or NULL
#'   - absorb: The labels of the absorbing states present (if `absorb` was
#'     provided), or NULL
#'   - missing_levels: Character vector of the absent outcome state labels
#'   - levels_dropped: TRUE when some factor state column lost a level that
#'     it holds in `original_data` (or any level, without `original_data`),
#'     so that the refit has fewer coefficients than the original fit
#'
#' @details
#' States are matched by their labels (`as.character()` of the values), never
#' by converting labels to numbers, so letter labels such as `"a"`, `"b"`,
#' `"c"` work as numbers do. The outcome states of the original fit are
#' `y_levels`, followed by any further labels that the response of the
#' original data holds, in their own order (factor level order; sorted values
#' for numeric and character columns). An outcome state is present when the
#' response of `data` holds it. A state that only the previous-state columns
#' hold is a starting state, not an outcome state of the refit, just as in a
#' fit to the full data. The refit still predicts from it as a previous state
#' and gives it probability 0 as an outcome, its maximum-likelihood value in
#' that resample.
#'
#' Each factor state column keeps only the levels it holds in `data`, in their
#' original order; an ordered factor stays ordered. The response loses the
#' absent outcome states, and each previous-state column loses its own empty
#' levels. The refit needs no empty levels, and `rms::orm()` cannot fit with
#' one. Numeric and character columns are left unchanged, so a numeric
#' previous state keeps its numbers and a term such as `rcs(yprev, 3)` sees
#' the same scale as in the original fit. Because the labels are kept, the
#' refit's states, previous-state levels and coefficient names match the
#' original fit's, and supplied prediction profiles need no translation.
#'
#' When no factor state column has an empty level, `data` is returned
#' unchanged.
#'
#' @noRd
drop_absent_states <- function(
  data,
  factor_cols = c("y", "yprev"),
  response_col = "y",
  original_data = NULL,
  y_levels = NULL,
  absorb = NULL
) {
  if (!response_col %in% names(data)) {
    mostr_abort(
      "The bootstrap data do not contain the response column `",
      response_col,
      "`."
    )
  }

  # The outcome states of the original fit in state order: `y_levels` first,
  # then any other labels that the response of the original data (or, without
  # either, of `data` itself) holds. Labels held only by a previous-state
  # column are starting states, not outcome states, as in a fit to the full
  # data.
  label_source <- original_data %||% (if (is.null(y_levels)) data)
  original_levels <- union(
    as_state_labels(y_levels),
    observed_state_labels(label_source, response_col)
  )

  # Outcome labels present in the resample, kept in state order. A label
  # unknown to the original data is kept after the known ones.
  present <- observed_state_labels(data, response_col)
  states_present <- c(
    original_levels[original_levels %in% present],
    setdiff(present, original_levels)
  )
  missing_levels <- setdiff(original_levels, states_present)

  # Each factor state column loses the levels it does not hold: the response
  # its absent outcome states, a previous-state column the states that no
  # patient of the resample is observed after. `droplevels()` keeps the level
  # order and whether the factor is ordered. Other columns keep their values:
  # a numeric previous state must keep its scale.
  # `levels_dropped` records whether a column lost a level that the original
  # data hold, so that the refit has fewer coefficients than the original fit
  # (and the original coefficients can't start it). A level that was empty
  # in the original data as well changes nothing.
  levels_dropped <- FALSE
  for (col in intersect(union(response_col, factor_cols), names(data))) {
    values <- data[[col]]
    if (!is.factor(values)) {
      next
    }
    lost <- setdiff(levels(values), as_state_labels(unique(values)))
    if (length(lost) > 0L) {
      data[[col]] <- droplevels(values)
      if (is.null(original_data) ||
        any(lost %in% observed_state_labels(original_data, col))) {
        levels_dropped <- TRUE
      }
    }
  }

  if (length(missing_levels) == 0) {
    return(list(
      data = data,
      ylevels = y_levels,
      absorb = absorb,
      missing_levels = character(0),
      levels_dropped = levels_dropped
    ))
  }

  new_ylevels <- if (!is.null(y_levels)) states_present else NULL

  # The absorbing states present keep their labels.
  new_absorb <- if (!is.null(absorb)) {
    absorb_labels <- as_state_labels(absorb)
    absorb_present <- absorb_labels[absorb_labels %in% states_present]
    absorb_missing <- setdiff(absorb_labels, states_present)
    if (length(absorb_present) > 0) {
      if (length(absorb_missing) > 0) {
        warning(
          "Absorbing state(s) ",
          paste(absorb_missing, collapse = ", "),
          " not present in data and were dropped."
        )
      }
      absorb_present
    } else {
      warning(
        "Absorbing state(s) ",
        paste(absorb, collapse = ", "),
        " not present in data. Set to NULL."
      )
      NULL
    }
  } else {
    NULL
  }

  return(list(
    data = data,
    ylevels = new_ylevels,
    absorb = new_absorb,
    missing_levels = as.character(missing_levels),
    levels_dropped = levels_dropped
  ))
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

validate_fast_previous_state_support <- function(model, settings) {
  p_var <- settings$p_var
  model_data <- markov_model_data(model)
  if (
    is.null(model_data) ||
      !p_var %in% names(model_data) ||
      !is.factor(model_data[[p_var]])
  ) {
    return(invisible(NULL))
  }
  observed <- markov_fitted_previous_states(model, p_var)
  unsupported <- setdiff(as_state_labels(settings$y_levels), observed)
  unsupported <- setdiff(unsupported, as_state_labels(settings$absorb))
  if (length(unsupported) > 0L) {
    mostr_abort(
      "Model prediction requires transitions from state level(s) not ",
      "represented in the fitted transition data: ",
      paste(unsupported, collapse = ", "),
      ". No fitted row has such a state as its previous state. If it is ",
      "absorbing, such as death, name it in `mostm(absorb = )` and refit."
    )
  }
  invisible(NULL)
}
