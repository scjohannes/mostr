# Transition heatmaps.

#' Plot Empirical or Model-Based Transition Proportions
#'
#' `plot_transitions()` creates heatmaps of population transition proportions
#' from observed trajectory data or from transition probabilities implied by a
#' fitted Markov model. Model-based plots are population averaged over the
#' supplied or stored participant profiles. When `comparison = "difference"`,
#' counterfactual transition summaries are computed for the levels in
#' `variables`, and the heatmap shows the difference in transition proportions
#' relative to the first level.
#'
#' @details
#' Minimum inputs depend on the object type. For trajectory data, `object` must
#' contain the current time, current state, and previous-state columns named by
#' `time_var`, `y_var`, and `p_var`. For model-based plots, pass a fitted
#' Markov model and `times`; use `newdata` for explicit prediction profiles. The
#' column names and states default to those of the fit, and the absorbing
#' states are those given to [mostm()]. Difference plots also require
#' `comparison = "difference"` and `variables = list(var = c(reference,
#' comparison))`.
#'
#' @section Visits of a model-based plot:
#' For a fitted model, the plot computes the probabilities one visit at a
#' time from each participant's starting state, as [sops()] does. So it needs
#' every visit from the start to the last value of `times`. Visits that
#' `times` leaves out are filled in from the visits in the data the model
#' was fitted to, and only the requested times are shown. With daily visits,
#' `times = c(1, 7, 14)` runs all 14 daily transitions and shows days 1, 7
#' and 14. With weekly visits on days 7, 14, 21 and 28, `times = c(7, 28)`
#' runs the four weekly transitions. Factor time works the same way, with
#' its levels as the visits, in level order.
#'
#' When `newdata` is omitted, the stored starting profiles start at the
#' first follow-up visit (`first_followup_time` of [mostm()]). A supplied
#' `newdata` starts at the first requested time, so its rows must hold each
#' participant's state before that visit. Some requests are refused:
#'
#' * A time between two fitted visits, such as 3.5 with daily visits. It
#'   would add a transition that the model was not fitted for.
#' * A time before the first follow-up visit when `newdata` is omitted.
#'
#' Times after the last fitted visit are run as requested.
#'
#' A model fitted with `gap_var` takes each requested time as a visit and
#' the time since the previous one as its gap, as in [sops()], so nothing is
#' filled in. Character time labels such as `"day 2"` say nothing about
#' their order, so the requested times are run in the order given: list
#' every visit, in order.
#'
#' @param x A trajectory data frame or a fitted Markov model.
#' @param newdata Optional data frame of prediction profiles for model-based
#'   plots. If `NULL`, models fitted with [mostm()] use their stored data and
#'   extract
#'   one prediction row per ID.
#' @param variables Optional named list with one counterfactual variable. For
#'   `comparison = "difference"`, at least two values are required and the
#'   first value is the reference. The variable cannot be the model's time
#'   column or its `gap_var` column (the time since the previous visit): the
#'   plot sets both at each visit from `times`, so a value given here would
#'   have no effect. Choose the visits with `times` instead. The previous-state
#'   column is allowed; its values set the state each participant starts from.
#' @param times Optional current-time values to plot. Required for model-based
#'   plots, where visits that `times` leaves out are filled in from the
#'   fit's visits; see "Visits of a model-based plot".
#' @param y_levels The states in order. For a fitted model, `NULL` (the
#'   default) uses the states of the model; a supplied vector must hold the
#'   same states in the same order, otherwise it is an error. For trajectory
#'   data, `NULL` uses the states found in the `y_var` and `p_var` columns,
#'   in numeric order when they are numbers.
#' @param comparison `"none"` for transition proportions or `"difference"` for
#'   counterfactual differences in transition proportions.
#' @param time_var Name of the time column. For a fitted model, `NULL` (the
#'   default) uses the `time_var` given to [mostm()]; a different name is an
#'   error. For trajectory data, `NULL` means `"time"`.
#' @param y_var Character name of the current-state column in trajectory data.
#' @param p_var Name of the previous-state column. For a fitted model, `NULL`
#'   (the default) uses the `p_var` given to [mostm()], `"yprev"` unless set
#'   there; a different name is an error. For trajectory data, `NULL` means
#'   `"yprev"`.
#' @param p2_var Name of the column with the state two visits back, for
#'   model-based plots. `NULL` (the default) uses the `p2_var` given to
#'   [mostm()]: a model fitted with `p2_var` is plotted with a second-order
#'   recursion, and one fitted without it with a first-order recursion. A
#'   different name is an error, so to plot a second-order model, give
#'   `p2_var` to [mostm()]. Not used for trajectory data.
#' @param id_var Name of the participant ID column, used to take one starting row
#'   per participant from the data stored on a fitted model. `NULL` (the default)
#'   uses the `id_var` given to [mostm()]; a different name is an error. Not
#'   used for trajectory data.
#' @param facet_var Optional observed grouping variable. The plot always facets
#'   by time; `facet_var` adds grouping to the time panels. In model-based
#'   plots, profiles with a missing value form their own group.
#' @param seed Optional random seed for `borm` posterior draw selection.
#' @param n_draws Number of posterior draws to sample for `borm`. `NULL` (the
#'   default) uses all stored posterior draws; pass a positive whole number to
#'   subsample a large posterior (for example, more than 4,000 draws).
#' @param show_values Logical. If `TRUE`, print rounded values in each tile.
#' @param digits Number of digits used for tile labels. Defaults to 2 for
#'   proportions and 3 for differences.
#' @param fill_limits Optional fill-scale limits. Difference plots use symmetric
#'   limits around zero when this is `NULL`.
#'
#' @return A ggplot object.
#'
#' @examples
#' # 200 simulated participants followed for 14 days. States 1 and 2 are outside
#' # hospital, states 3 to 7 in hospital, and state 8, death, is absorbing.
#' trajectories <- sim_markov("actt2", n = 200, times = 1:14, seed = 1)
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#' fit <- mostm(
#'   ordered(y) ~ yprev + rms::rcs(time, 3) + tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8"
#' )
#'
#' # Observed share of participants moving from each state to each state, on the
#' # first three days
#' plot_transitions(model_data[model_data$time <= 3, ])
#'
#' # Treatment minus control in the transition probabilities from the model
#' # on days 1 to 3, averaged over the fitted participants
#' plot_transitions(
#'   fit,
#'   times = 1:3,
#'   variables = list(tx = c(0, 1)),
#'   comparison = "difference"
#' )
#'
#' @export
plot_transitions <- function(
  x,
  newdata = NULL,
  variables = NULL,
  times = NULL,
  y_levels = NULL,
  comparison = c("none", "difference"),
  time_var = NULL,
  y_var = "y",
  p_var = NULL,
  p2_var = NULL,
  id_var = NULL,
  facet_var = NULL,
  seed = NULL,
  n_draws = NULL,
  show_values = TRUE,
  digits = NULL,
  fill_limits = NULL
) {
  object <- x
  comparison <- match.arg(comparison)
  if (
    !is.logical(show_values) || length(show_values) != 1L || is.na(show_values)
  ) {
    mostr_abort("`show_values` must be TRUE or FALSE.")
  }
  if (!is.null(digits)) {
    plot_validate_scalar(digits, "digits", lower = 0)
    digits <- floor(digits)
  }
  if (is.null(digits)) {
    digits <- if (identical(comparison, "difference")) 3L else 2L
  }

  if (markov_supported_model(object)) {
    settings <- plot_markov_settings(
      object,
      id_var = id_var,
      time_var = time_var,
      p_var = p_var,
      p2_var = p2_var,
      y_levels = y_levels
    )
    data <- plot_transitions_model_data(
      model = object,
      newdata = newdata,
      variables = variables,
      times = times,
      comparison = comparison,
      settings = settings,
      facet_var = facet_var,
      seed = seed,
      n_draws = n_draws
    )
  } else {
    if (!is.data.frame(object)) {
      mostr_abort("`object` must be a data frame or a supported Markov model.")
    }
    if (!is.null(newdata)) {
      mostr_abort("`newdata` is only used for model-based plots.")
    }
    if (!is.null(variables)) {
      mostr_abort("`variables` is only used for model-based plots.")
    }
    if (!identical(comparison, "none")) {
      mostr_abort(
        "`comparison = \"difference\"` requires a fitted Markov model."
      )
    }
    # Trajectory data use only the time and previous-state columns and the
    # state levels; the other settings are ignored.
    settings <- plot_markov_settings(
      object,
      time_var = time_var,
      p_var = p_var,
      y_levels = y_levels
    )
    data <- plot_transitions_empirical_data(
      data = object,
      times = times,
      settings = settings,
      y_var = y_var,
      facet_var = facet_var
    )
  }

  plot_transitions_heatmap(
    data = data,
    comparison = comparison,
    show_values = show_values,
    digits = digits,
    fill_limits = fill_limits
  )
}

plot_transitions_heatmap <- function(
  data,
  comparison,
  show_values,
  digits,
  fill_limits
) {
  data$.label <- plot_value_label(data$estimate, digits)
  p <- ggplot2::ggplot(data) +
    ggplot2::aes(
      x = .data$previous_state,
      y = .data$state,
      fill = .data$estimate
    ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.25) +
    ggplot2::facet_wrap(ggplot2::vars(.data$.panel)) +
    ggplot2::labs(
      x = "Previous State",
      y = "Current State",
      fill = if (identical(comparison, "difference")) {
        "Difference in transition proportion"
      } else {
        "Transition proportion"
      }
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      aspect.ratio = 1
    )

  if (show_values) {
    p <- p +
      ggplot2::geom_text(
        ggplot2::aes(label = .data$.label),
        color = "black",
        size = 2.5
      )
  }

  if (identical(comparison, "difference")) {
    if (is.null(fill_limits)) {
      max_abs <- max(abs(data$estimate), na.rm = TRUE)
      if (!is.finite(max_abs) || max_abs == 0) {
        max_abs <- 1
      }
      fill_limits <- c(-max_abs, max_abs)
    }
    return(
      p +
        ggplot2::scale_fill_gradient2(
          low = "#d73027",
          mid = "white",
          high = "#2c7bb6",
          midpoint = 0,
          limits = fill_limits,
          na.value = "grey90"
        )
    )
  }

  p +
    ggplot2::scale_fill_viridis_c(
      limits = fill_limits,
      na.value = "grey90"
    )
}
