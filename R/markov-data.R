#' Prepare Markov Data for Proportional Odds Modeling
#'
#' Prepares longitudinal Markov trajectory data for proportional odds regression
#' by removing the rows after an absorbing state and converting the state
#' columns to appropriate types. The result can be fitted with [mostm()] and
#' any of its engines.
#'
#' @param data A data frame containing Markov trajectory data, with a column
#'   for the current state (`y_var`) and one for the previous state (`p_var`).
#' @param absorb Required. The absorbing state or states, such as death, that
#'   a participant never leaves. Rows whose previous state is one of them are
#'   removed. Give one state (`absorb = 6`), several (`absorb = c(1, 6)` for
#'   both discharge home and death), or `NULL` to keep every row when the data
#'   have no absorbing state. There is no default because the absorbing states
#'   depend on the data: a default of `6` would silently remove rows from data
#'   in which state 6 is not death. Give the same states to
#'   `mostm(absorb = )`.
#' @param ordered_response Logical. Should the current state be converted to an
#'   ordered factor? (default: TRUE). Required for vglm, not required for orm.
#' @param factor_previous Logical. Should the previous state be converted to a
#'   factor? Defaults to TRUE for categorical previous-state effects. Set to
#'   FALSE when modeling the previous state linearly or with nonlinear numeric
#'   terms such as `rms::rcs(yprev, 6)`.
#' @param y_var Name of the column with the current state (default `"y"`).
#' @param p_var Name of the column with the previous state (default
#'   `"yprev"`), as in [mostm()].
#'
#' @return `data` with the rows after an absorbing state removed and the
#'   `y_var` and `p_var` columns converted as requested.
#'
#' @details
#' This is a convenience function that performs standard data preparation for
#' proportional odds models on Markov data:
#' - Removes rows where participants were in an absorbing state at the previous time
#' - Converts current state to ordered factor (for cumulative models)
#' - Converts previous state to factor by default (for categorical transition
#'   effects)
#' - Can preserve previous state as numeric for linear or spline transition
#'   effects
#'
#' **Engines**: The `"vglm"` engine of [mostm()] needs an ordered response,
#' which `ordered_response = TRUE` provides (or write `ordered(y)` in the
#' formula). The `"orm"` and `"blrm"` engines also accept an integer response.
#'
#' **Multiple absorbing states**: When modeling scenarios with multiple absorbing
#' states (e.g., discharge home and death), specify them as a vector. For example,
#' `absorb = c(1, 6)` will remove all transitions from either state 1
#' (home) or state 6 (death).
#'
#' @examples
#' # 200 simulated participants followed for 14 days. States 1 and 2 are outside
#' # hospital, states 3 to 7 in hospital, and state 8 is death. sim_markov()
#' # keeps the rows after death, with state 8 on every later day.
#' trajectories <- sim_markov("actt2", n_participants = 200, times = 1:14, seed = 1)
#'
#' # Death is absorbing: remove the rows that start in state 8
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#' c(before = nrow(trajectories), after = nrow(model_data))
#' str(model_data)
#'
#' # Fit a transition model to the prepared data
#' fit <- mostm(
#'   y ~ yprev + rms::rcs(time, 3) + tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8"
#' )
#'
#' # Keep the previous state numeric, for one linear previous-state effect
#' # instead of one coefficient per state
#' numeric_data <- prepare_markov_data(
#'   trajectories,
#'   absorb = 8,
#'   factor_previous = FALSE
#' )
#' fit_linear <- mostm(
#'   y ~ yprev + rms::rcs(time, 3) + tx,
#'   data = numeric_data,
#'   id_var = "id",
#'   absorb = "8"
#' )
#'
#' # Several absorbing states: also treat leaving hospital (states 1 and 2)
#' # as final, as in an analysis of time to discharge
#' discharge_data <- prepare_markov_data(trajectories, absorb = c(1, 2, 8))
#' nrow(discharge_data)
#'
#' @export
prepare_markov_data <- function(
  data,
  absorb,
  ordered_response = TRUE,
  factor_previous = TRUE,
  y_var = "y",
  p_var = "yprev"
) {
  if (missing(absorb)) {
    mostr_abort(
      "`absorb` is required: give the absorbing state(s), such as ",
      "`absorb = 6` for death, or `absorb = NULL` to keep every row."
    )
  }
  # A missing previous-state column would make every row look non-absorbing
  # (`NULL %in% absorb` is empty) and drop them all, so check the names first.
  missing_cols <- setdiff(c(y_var, p_var), names(data))
  if (length(missing_cols) > 0) {
    mostr_abort(
      "Columns not in `data`: ",
      paste0("`", missing_cols, "`", collapse = ", "),
      ". Name the state columns with `y_var` and `p_var`."
    )
  }

  if (!is.null(absorb)) {
    data <- data[!data[[p_var]] %in% absorb, , drop = FALSE]
  }

  if (factor_previous) {
    data[[p_var]] <- factor(data[[p_var]])
  }

  if (ordered_response) {
    data[[y_var]] <- ordered(data[[y_var]])
  }

  data
}
