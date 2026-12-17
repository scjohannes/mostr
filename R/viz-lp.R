# Linear-predictor contrast plots.

#' Plot Treatment Differences in the Linear Predictor
#'
#' `plot_lp_difference()` evaluates a fitted ordinal Markov model at one participant
#' profile and plots differences in the model linear predictor between
#' counterfactual levels of one variable over time. The plot is conditional on
#' the supplied profile and faceted by previous state.
#'
#' @details
#' `plot_lp_difference()` is model-based only. At minimum, supply `model`, a
#' one-row `newdata`, `variables`, and `times`. `newdata` should contain the
#' model covariates for the participant or scenario being plotted; `times` and
#' `previous_states` define the plotting grid.
#'
#' The time column, the previous-state column and the states are those of the
#' fitted model: the `time_var` and `p_var` given to [mostm()], and the states
#' of the response in fitted order.
#'
#' @param model A fitted Markov model returned by [mostm()].
#' @param newdata One-row data frame containing the covariate profile.
#' @param variables Named list with one variable and at least two values. The
#'   first value is the reference. The variable cannot be the model's time
#'   column, its `gap_var` column (the time since the previous visit), or its
#'   previous-state column: the plot sets the first two at each visit from
#'   `times` and the previous state in each panel, so a value given here
#'   would have no effect. Choose the visits with `times` and the previous
#'   states with `previous_states`.
#' @param times Time values at which to evaluate the linear predictor.
#' @param previous_states Optional previous-state values to facet by. Defaults
#'   to the fitted states that occur as the previous state in the data the
#'   model was fitted to, which leaves out absorbing states. A supplied state
#'   that never occurs there is an error, because the model has no linear
#'   predictor for it.
#' @param line_width Line width for the plotted contrasts.
#'
#' @return A ggplot object.
#'
#' @examples
#' # 200 simulated participants followed for 14 days; state 8, death, is
#' # absorbing
#' trajectories <- sim_markov("actt2", n = 200, times = 1:14, seed = 1)
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#'
#' # A model in which the treatment effect changes linearly with time
#' fit <- mostm(
#'   ordered(y) ~ yprev + time * tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8"
#' )
#'
#' # Treatment minus control in the log odds of a worse state on each day,
#' # with one panel per previous state
#' plot_lp_difference(
#'   fit,
#'   newdata = data.frame(tx = 0),
#'   variables = list(tx = c(0, 1)),
#'   times = 1:14
#' )
#'
#' @export
plot_lp_difference <- function(
  model,
  newdata,
  variables,
  times,
  previous_states = NULL,
  line_width = 0.7
) {
  if (!markov_supported_model(model)) {
    mostr_abort("`model` must be a fitted model created by `mostm()`.")
  }
  validate_markov_model(model)
  if (!is.data.frame(newdata) || nrow(newdata) != 1L) {
    mostr_abort("`newdata` must be a one-row data frame.")
  }
  if (missing(times) || is.null(times)) {
    mostr_abort("`times` must be supplied.")
  }
  variables <- validate_avg_comparison_variables(variables)
  variable <- names(variables)[1]
  settings <- resolve_markov_settings(model)
  # The grid sets the time and `gap_var` columns at each visit, which
  # overwrote a value given in `variables` and failed with "replacement has
  # 1 row, data has 0".
  stop_visit_columns_in_variables(variables, settings, plot = TRUE)
  # `plot_lp_grid()` sets the previous-state column to the state of each
  # panel after applying `variables`, so a value given for it had no effect.
  if (variable %in% settings$p_var) {
    mostr_abort(
      "`variables` cannot set `",
      variable,
      "`, the model's previous-state column: the plot has one panel per ",
      "previous state and sets this column in each, so a value given in ",
      "`variables` would have no effect. Choose the previous states with ",
      "`previous_states`."
    )
  }
  if (!variable %in% names(newdata)) {
    mostr_abort("Variables not in newdata: ", variable)
  }
  plot_validate_scalar(line_width, "line_width", lower = 0)
  time_var <- settings$time_var

  y_levels <- markov_model_ylevels(model, settings$y_levels)
  previous_states <- plot_lp_previous_states(
    model,
    previous_states = previous_states,
    y_levels = y_levels,
    settings = settings
  )

  # The grid sets `variable`, the previous state and the visit time, so only
  # the profile's other predictors need values.
  stop_missing_predictors(
    model,
    newdata,
    settings,
    set_columns = c(variable, settings$p_var),
    data_arg = "newdata"
  )
  data <- plot_lp_grid(
    model = model,
    profile = newdata,
    variables = variables,
    times = times,
    previous_states = previous_states,
    settings = settings
  )
  data <- normalize_prediction_states(model, data, settings)
  eta <- markov_linear_predictor_matrix(model, data)
  lp_data <- plot_lp_difference_data(
    data = data,
    eta = eta,
    variable = variable,
    values = variables[[1]],
    time_var = time_var,
    p_var = settings$p_var
  )

  p <- ggplot2::ggplot(lp_data) +
    ggplot2::aes(
      x = .data[[time_var]],
      y = .data$estimate,
      color = .data$threshold,
      group = interaction(.data$threshold, .data$contrast)
    ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    ggplot2::geom_line(linewidth = line_width) +
    ggplot2::facet_wrap(ggplot2::vars(.data$previous_state)) +
    ggplot2::labs(
      x = "Time",
      y = "Difference in linear predictor",
      color = "Threshold"
    ) +
    ggplot2::theme_bw()

  if (length(unique(lp_data$contrast)) > 1L) {
    p <- p +
      ggplot2::aes(linetype = .data$contrast) +
      ggplot2::labs(linetype = "Contrast")
  }

  p + ggplot2::scale_color_viridis_d()
}

# The previous states to facet by. A state that never occurs as the previous
# state in the fitted data, such as an absorbing state, has no linear
# predictor: with a factor previous-state column its grid rows get a missing
# previous state, which `vglm` drops from the model matrix (so the predictors
# no longer line up with the grid) and `orm` turns into missing lines. Such
# states are left out of the default and refused when requested.
plot_lp_previous_states <- function(
  model,
  previous_states,
  y_levels,
  settings
) {
  p_var <- settings$p_var
  ylevel_names <- as_state_labels(y_levels)
  fitted <- markov_fitted_previous_states(model, p_var)
  if (is.null(previous_states)) {
    out <- setdiff(ylevel_names, as_state_labels(settings$absorb))
    return(intersect(out, fitted))
  }
  unfitted <- setdiff(as_state_labels(previous_states), fitted)
  if (length(unfitted) > 0L) {
    mostr_abort(
      "`previous_states` includes state(s) that never occur in `",
      p_var,
      "` in the data the model was fitted to: ",
      paste(unfitted, collapse = ", "),
      ". The model has no linear predictor for a previous state it was ",
      "not fitted on; an absorbing state, which a participant never leaves, is ",
      "never a previous state. Use only: ",
      paste(intersect(ylevel_names, fitted), collapse = ", "),
      "."
    )
  }
  previous_states
}

plot_lp_grid <- function(
  model,
  profile,
  variables,
  times,
  previous_states,
  settings
) {
  variable <- names(variables)[1]
  p_var <- settings$p_var
  time_res <- resolve_sop_times(
    model,
    profile,
    times,
    settings$time_var,
    default = "unique"
  )
  times <- time_res$times
  time_info <- time_res$time_info

  rows <- vector(
    "list",
    length(previous_states) * length(times) * length(variables[[1]])
  )
  cursor <- 1L
  for (prev in previous_states) {
    for (i in seq_along(times)) {
      for (j in seq_along(variables[[1]])) {
        value <- variables[[1]][j]
        row <- profile
        row[[variable]] <- value
        row[[p_var]] <- plot_lp_previous_state(
          value = prev,
          model = model,
          profile = profile,
          p_var = p_var,
          states = previous_states
        )
        row <- assign_sop_visit(
          row,
          settings = settings,
          times = times,
          index = i,
          time_info = time_info
        )
        row$previous_state <- as.character(prev)
        rows[[cursor]] <- row
        cursor <- cursor + 1L
      }
    }
  }

  out <- bind_rows_fill(rows)
  rownames(out) <- NULL
  out
}

# `states` are the plotted previous states, the levels of a factor column
# when the fit records neither levels nor a type for it.
plot_lp_previous_state <- function(value, model, profile, p_var, states) {
  if (p_var %in% names(profile)) {
    # The type and levels the model reads, from an empty copy of the
    # profile's column: a factor with only the profile's own state would make
    # every other previous state NA. The profile's value itself is replaced,
    # so it is not checked.
    prototype <- fitted_state_values(
      model,
      profile[[p_var]][0L],
      p_var,
      states
    )
    return(coerce_previous_state_values(value, prototype, p_var))
  }

  model_levels <- model_factor_levels(model, p_var)
  if (!is.null(model_levels)) {
    return(factor(as.character(value), levels = model_levels))
  }

  value
}

markov_linear_predictor_matrix <- function(model, newdata) {
  fit <- if (inherits(model, "mostm")) {
    model$fit
  } else if (inherits(model, "robcov_vglm")) {
    if (is.null(model$vglm_fit)) {
      mostr_abort(
        "robcov_vglm object does not contain the original vglm fit. ",
        "Please re-run robcov_vglm() with the latest version of the package."
      )
    }
    model$vglm_fit
  } else {
    model
  }
  if (inherits(fit, "vglm")) {
    return(markov_vglm_link_matrix(fit, newdata))
  }
  if (inherits(fit, "borm")) {
    return(plot_borm_lp_median_matrix(fit, newdata))
  }
  if (inherits(fit, "orm")) {
    gamma <- model_gamma_matrix(fit)
    x <- model_design_matrix(fit, newdata, include_intercept = TRUE)
    x <- x[, colnames(gamma), drop = FALSE]
    out <- tcrossprod(x, gamma)
    colnames(out) <- rownames(gamma) %||% paste0("eta", seq_len(ncol(out)))
    return(out)
  }

  mostr_abort("Unsupported model class.")
}

# Compute posterior-median threshold linear predictors for `borm` using the
# knot-preserving `borm_design_matrix()` path (supports PO, 1-col & multi-col
# `yde`/`ytrans`, and `ytrans = "all"` without calling `rmsb:::bormYdeZ()`).
plot_borm_lp_median_matrix <- function(model, newdata) {
  y_levels <- markov_model_ylevels(model)
  fit <- unwrap_borm_fit(model)
  n_thresholds <- length(y_levels) - 1L
  if (n_thresholds < 1L) {
    mostr_abort(
      "`borm` linear predictor plots require at least two state levels."
    )
  }

  blocks <- borm_draw_blocks(fit)
  draws <- fit$draws
  ndraws <- nrow(draws)
  n_obs <- nrow(newdata)
  intercepts <- draws[, blocks$alpha_cols, drop = FALSE]

  xb <- if (length(blocks$beta_cols) == 0L) {
    matrix(0, nrow = ndraws, ncol = n_obs)
  } else {
    X <- borm_design_matrix(fit, newdata = newdata, second = FALSE)
    if (length(blocks$beta_names) > 0L) {
      X <- X[, blocks$beta_names, drop = FALSE]
    }
    tcrossprod(draws[, blocks$beta_cols, drop = FALSE], X)
  }

  if (blocks$has_yde) {
    Z <- borm_design_matrix(fit, newdata = newdata, second = TRUE)
    tau <- draws[, blocks$tau_cols, drop = FALSE]
    contractions <- yde_threshold_contractions(blocks$H, blocks$q)
  }

  out <- matrix(0, nrow = n_obs, ncol = blocks$ns)
  for (m in seq_len(blocks$ns)) {
    eta_m <- xb + intercepts[, m]
    if (blocks$has_yde) {
      eta_m <- eta_m + tcrossprod(tau %*% contractions[[m]], Z)
    }
    out[, m] <- apply(eta_m, 2L, stats::median)
  }
  colnames(out) <- paste0("eta", seq_len(ncol(out)))
  rownames(out) <- rownames(newdata)
  out
}

markov_vglm_link_matrix <- function(model, newdata) {
  if (
    !isTRUE(attr(model, "markov_vglm")) &&
      !isTRUE(attr(model, "markov_split_assign"))
  ) {
    out <- VGAM::predict(model, newdata, type = "link")
    return(as.matrix(out))
  }

  x <- model_design_matrix(model, newdata)
  attr(x, "assign") <- model@assign

  lm2vlm <- utils::getFromNamespace("lm2vlm.model.matrix", "VGAM")
  x_vlm <- lm2vlm(
    x,
    Hlist = model@constraints,
    M = model@misc$M,
    xij = model@control$xij,
    Xm2 = NULL
  )
  eta <- matrix(
    x_vlm %*% VGAM::coefvlm(model),
    nrow = nrow(x),
    ncol = model@misc$M,
    byrow = TRUE
  )
  colnames(eta) <- paste0("eta", seq_len(ncol(eta)))
  eta
}

plot_lp_difference_data <- function(
  data,
  eta,
  variable,
  values,
  time_var,
  p_var
) {
  eta <- as.matrix(eta)
  if (is.null(colnames(eta))) {
    colnames(eta) <- paste0("eta", seq_len(ncol(eta)))
  }
  # A model matrix drops grid rows with a missing value. The predictors would
  # then be recycled onto the wrong rows, so this refuses instead.
  if (nrow(eta) != nrow(data)) {
    mostr_abort(
      "The model returned linear predictors for ",
      nrow(eta),
      " of the ",
      nrow(data),
      " plotted rows, which happens when a row has a missing value, for ",
      "example a value that is not a level of a factor column of `profile`. ",
      "Check that `profile` has no missing values and that its factor ",
      "columns have every level the model was fitted with."
    )
  }

  long <- data[rep(seq_len(nrow(data)), times = ncol(eta)), , drop = FALSE]
  long$threshold <- rep(colnames(eta), each = nrow(data))
  long$lp <- as.vector(eta)
  rownames(long) <- NULL

  reference <- as.character(values[1])
  comparisons <- as.character(values[-1])
  keys <- c(time_var, p_var, "previous_state", "threshold")
  reference_data <- long[as.character(long[[variable]]) == reference, ]

  out <- vector("list", length(comparisons))
  for (i in seq_along(comparisons)) {
    comparison <- comparisons[i]
    comparison_data <- long[
      as.character(long[[variable]]) == comparison,
      ,
      drop = FALSE
    ]
    merged <- merge(
      comparison_data,
      reference_data,
      by = keys,
      suffixes = c(".comparison", ".reference"),
      sort = FALSE
    )
    merged$estimate <- merged$lp.comparison - merged$lp.reference
    merged$variable <- variable
    merged$reference_level <- reference
    merged$comparison_level <- comparison
    merged$contrast <- paste0(comparison, " - ", reference)
    out[[i]] <- merged[
      c(
        keys,
        "estimate",
        "variable",
        "reference_level",
        "comparison_level",
        "contrast"
      )
    ]
  }

  out <- bind_rows_fill(out)
  out$previous_state <- factor(
    out$previous_state,
    levels = unique(data$previous_state)
  )
  out
}
